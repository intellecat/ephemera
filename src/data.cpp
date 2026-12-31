#include "data.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "../include/ephemeris/ephemeris.h"
#include "internal.h"

namespace eph {

static_assert(sizeof(vsop87d::Term) == 16 && offsetof(vsop87d::Term, b) == 4 &&
                  offsetof(vsop87d::Term, c) == 8,
              "vsop87d::Term layout");
static_assert(sizeof(elp::MainTerm) == 40 && offsetof(elp::MainTerm, amp) == 32 &&
                  offsetof(elp::MainTerm, packed) == 36,
              "elp::MainTerm layout");
static_assert(sizeof(elp::PertTerm) == 16 && offsetof(elp::PertTerm, amp) == 8 &&
                  offsetof(elp::PertTerm, packed) == 12,
              "elp::PertTerm layout");
static_assert(sizeof(corr::Harmonic) == 16, "corr::Harmonic layout");

namespace {

constexpr int kMaxFiles = 64;

struct File {
    const unsigned char* p;
    uint64_t size;
    bool owned;
    eph_data_file info;
    char description[192];
};

File g_files[kMaxFiles];
int g_nfiles = 0;
Data g_data;
int g_generation = 1;

uint32_t crc32(const unsigned char* p, uint64_t n, uint32_t crc = 0) {
    static uint32_t table[256];
    if (!table[1])
        for (uint32_t i = 0; i < 256; ++i) {
            uint32_t c = i;
            for (int k = 0; k < 8; ++k) c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
            table[i] = c;
        }
    uint32_t c = crc ^ 0xFFFFFFFFu;
    for (uint64_t i = 0; i < n; ++i) c = table[(c ^ p[i]) & 0xFF] ^ (c >> 8);
    return c ^ 0xFFFFFFFFu;
}

template <typename T>
T get(const unsigned char* p, uint64_t off) {
    T v;
    std::memcpy(&v, p + off, sizeof(T));
    return v;
}

struct Reader {
    const unsigned char* p;
    uint64_t size, pos;

    bool take(uint64_t n, const unsigned char** out) {
        if (n > size - pos) return false;
        *out = p + pos;
        pos += n;
        return true;
    }
    bool align8() {
        const uint64_t pad = (8 - (pos & 7)) & 7;
        if (pad > size - pos) return false;
        pos += pad;
        return true;
    }
    template <typename T>
    bool read(T& v) {
        const unsigned char* q;
        if (!take(sizeof(T), &q)) return false;
        std::memcpy(&v, q, sizeof(T));
        return true;
    }
    template <typename T>
    bool array(uint64_t n, const T** out) {
        const unsigned char* q;
        if (n > (size - pos) / sizeof(T) || !take(n * sizeof(T), &q))
            return false;
        *out = reinterpret_cast<const T*>(q);
        return true;
    }
};

bool parse_vsop(Reader r, SeriesSet& s, int planet) {
    uint32_t n[4];
    for (uint32_t& x : n)
        if (!r.read(x)) return false;
    vsop87d::Series(&series)[3][6] = s.vsop_series[planet];
    VsopExtra(&extra)[3][6] = s.vsop_extra[planet];
    std::memset(extra, 0, sizeof(extra));
    uint32_t count[3][6];
    for (int c = 0; c < 3; ++c) {
        if (n[c] > 6) return false;
        for (uint32_t a = 0; a < n[c]; ++a) {
            uint32_t pad;
            if (!r.read(series[c][a].poly) || !r.read(count[c][a]) ||
                !r.read(pad))
                return false;
        }
    }
    for (int c = 0; c < 3; ++c)
        for (uint32_t a = 0; a < n[c]; ++a) {
            if (!r.array(count[c][a], &series[c][a].terms)) return false;
            series[c][a].count = (int)count[c][a];
        }
    s.vsop[planet] = {series[0], (int)n[0], series[1], (int)n[1], series[2],
                      (int)n[2]};
    s.vsop_ok[planet] = true;
    return true;
}

bool parse_vsop_compact(Reader r, SeriesSet& s, int planet) {
    uint32_t n[4];
    for (uint32_t& x : n)
        if (!r.read(x)) return false;
    vsop87d::Series(&series)[3][6] = s.vsop_series[planet];
    VsopExtra(&extra)[3][6] = s.vsop_extra[planet];
    std::memset(extra, 0, sizeof(extra));
    uint32_t nwide[3][6], nmed[3][6], nsmall[3][6];
    for (int c = 0; c < 3; ++c) {
        if (n[c] > 6) return false;
        for (uint32_t a = 0; a < n[c]; ++a) {
            uint32_t pad;
            if (!r.read(series[c][a].poly) || !r.read(nwide[c][a]) ||
                !r.read(nmed[c][a]) || !r.read(nsmall[c][a]) || !r.read(pad))
                return false;
        }
    }
    for (int c = 0; c < 3; ++c)
        for (uint32_t a = 0; a < n[c]; ++a) {
            if (!r.align8()) return false;
            if (!r.array(nwide[c][a], &series[c][a].terms)) return false;
            series[c][a].count = (int)nwide[c][a];
            if (!r.array(nsmall[c][a], &extra[c][a].small)) return false;
            extra[c][a].nsmall = (int)nsmall[c][a];
            if (!r.array(nmed[c][a], &extra[c][a].med_a) ||
                !r.array(nmed[c][a], &extra[c][a].med_c) ||
                !r.array(nmed[c][a], &extra[c][a].med_b))
                return false;
            extra[c][a].nmed = (int)nmed[c][a];
        }
    s.vsop[planet] = {series[0], (int)n[0], series[1], (int)n[1], series[2],
                      (int)n[2]};
    s.vsop_ok[planet] = true;
    return true;
}

bool parse_elp(Reader r, SeriesSet& s) {
    uint32_t n[6];
    for (uint32_t& x : n)
        if (!r.read(x)) return false;
    for (int iv = 0; iv < 3; ++iv) {
        elp::Coord& c = s.elp[iv];
        if (!r.array(n[2 * iv], &c.main) || !r.array(n[2 * iv + 1], &c.pert))
            return false;
        c.nmain = (int)n[2 * iv];
        c.npert = (int)n[2 * iv + 1];
    }
    s.elp_ok = true;
    s.elp_compact_ok = false;
    return true;
}

bool parse_elp_compact(Reader r, SeriesSet& s) {
    uint32_t n[9], pad;
    for (uint32_t& x : n)
        if (!r.read(x)) return false;
    if (!r.read(pad)) return false;
    for (int iv = 0; iv < 3; ++iv) {
        ElpCompactCoord& c = s.elp_compact[iv];
        const uint32_t nmain = n[3 * iv];
        const uint32_t nwide = n[3 * iv + 1];
        const uint32_t nsmall = n[3 * iv + 2];
        if (!r.array(nwide, &c.pert_wide) || !r.array(nmain, &c.main) ||
            !r.array(nsmall, &c.pert_small))
            return false;
        for (uint32_t k = 0; k < nmain; ++k) {
            const ElpMainCompact& m = c.main[k];
            if (m.d < -15 || m.d > 15 || m.lp < -7 || m.lp > 7 ||
                m.l < -11 || m.l > 11 || m.f < -9 || m.f > 9)
                return false;
        }
        c.nmain = (int)nmain;
        c.npert_wide = (int)nwide;
        c.npert_small = (int)nsmall;
    }
    s.elp_ok = true;
    s.elp_compact_ok = true;
    return true;
}

template <typename Body>
bool parse_chebyshev(Reader r, Body& b) {
    uint32_t nseg, ncoef;
    if (!r.read(nseg) || !r.read(ncoef) || nseg < 1 || ncoef < 1 ||
        ncoef > 64 || !r.array(nseg + 1ull, &b.t) ||
        !r.array(nseg * 3ull * ncoef, &b.c))
        return false;
    for (uint32_t i = 0; i < nseg; ++i)
        if (!(b.t[i + 1] > b.t[i])) return false;
    b.nseg = (int)nseg;
    b.ncoef = (int)ncoef;
    return true;
}

bool parse_cheb_compact(Reader r, PackedCheb& b) {
    uint32_t nseg, ncoef, segbits, pad;
    if (!r.read(nseg) || !r.read(ncoef) || !r.read(segbits) || !r.read(pad) ||
        !r.read(b.t0) || !r.read(b.t_unit) || !r.read(b.quantum))
        return false;
    if (nseg < 1 || ncoef < 1 || ncoef > 32 || !std::isfinite(b.t0) ||
        !std::isfinite(b.t_unit) || !std::isfinite(b.quantum) ||
        !(b.t_unit > 0.0) || !(b.quantum > 0.0))
        return false;
    if (!r.array(nseg + 1ull, &b.t_off) || !r.array(3ull * ncoef, &b.bits))
        return false;
    if (b.t_off[0] != 0) return false;
    for (uint32_t i = 0; i < nseg; ++i)
        if (!(b.t_off[i + 1] > b.t_off[i])) return false;
    int64_t sum = 0;
    for (uint32_t k = 0; k < 3 * ncoef; ++k) {
        if (b.bits[k] > 56) return false;
        sum += b.bits[k];
    }
    if (sum != (int64_t)segbits) return false;
    const uint64_t nbytes = ((uint64_t)nseg * segbits + 7) / 8 + 8;
    if (!r.take(nbytes, &b.data)) return false;
    b.nseg = (int)nseg;
    b.ncoef = (int)ncoef;
    b.segbits = (int64_t)segbits;
    return true;
}

bool parse_correction(Reader r, Data& d, int body) {
    corr::Series& s = d.corr[body];
    uint32_t n0, nh, nharm, pad;
    if (!r.read(s.tmin) || !r.read(s.tmax) || !r.read(n0) || !r.read(nh) ||
        !r.read(nharm) || !r.read(pad) || n0 < 1 || n0 > 1000 || nh > 100 ||
        nharm > 100 || (nharm > 0 && nh < 1) || !(s.tmax > s.tmin) ||
        !r.array(nharm, &s.harm) ||
        !r.array(3ull * (n0 + 2ull * nharm * nh), &s.coef))
        return false;
    s.n0 = (int)n0;
    s.nh = (int)nh;
    s.nharm = (int)nharm;
    d.corr_ok[body] = true;
    return true;
}

bool parse_stars(Reader r, Data& d) {
    uint32_t n, pool;
    const StarRecord* stars;
    const char* strings;
    if (!r.read(n) || !r.read(pool) || n > 100000 || !r.array(n, &stars) ||
        !r.array(pool, &strings) || pool == 0 || strings[pool - 1] != '\0')
        return false;
    for (uint32_t i = 0; i < n; ++i)
        if (stars[i].name >= pool || stars[i].designation >= pool) return false;
    d.stars = stars;
    d.stars_compact = nullptr;
    d.nstars = (int)n;
    d.star_strings = strings;
    d.star_strings_size = pool;
    return true;
}

bool parse_stars_compact(Reader r, Data& d) {
    uint32_t n, pool;
    const StarCompact* stars;
    const char* strings;
    if (!r.read(n) || !r.read(pool) || n > 100000 || !r.array(n, &stars) ||
        !r.array(pool, &strings) || pool == 0 || strings[pool - 1] != '\0')
        return false;
    for (uint32_t i = 0; i < n; ++i)
        if (stars[i].name >= pool || stars[i].designation >= pool) return false;
    d.stars = nullptr;
    d.stars_compact = stars;
    d.nstars = (int)n;
    d.star_strings = strings;
    d.star_strings_size = pool;
    return true;
}

/* Minor planets: see MinorRecord.  Bounds and ordering are checked here
 * so that evaluation needs no checks. */
bool parse_minor(Reader r, Data& d) {
    uint32_t n, pool;
    const MinorRecord* rec;
    const char* strings;
    if (d.nminor_sets >= kMaxMinorSets || !r.read(n) || !r.read(pool) ||
        n > 1000000 || !r.array(n, &rec) || !r.array(pool, &strings) ||
        pool == 0 || strings[pool - 1] != '\0')
        return false;
    for (uint32_t i = 0; i < n; ++i) {
        const MinorRecord& m = rec[i];
        if (m.name >= pool || m.nseg < 1 || m.nseg > 10000000 || m.ncoef < 1 ||
            m.ncoef > 64 || m.data_off % 8 != 0)
            return false;
        const uint64_t need = 8ull * (m.nseg + 1) + 24ull * m.nseg +
                              12ull * m.nseg * (m.ncoef - 1);
        if (m.data_off > r.size || need > r.size - m.data_off) return false;
        const double* t = reinterpret_cast<const double*>(r.p + m.data_off);
        for (uint32_t k = 0; k < m.nseg; ++k)
            if (!(t[k + 1] > t[k])) return false;
    }
    d.minor[d.nminor_sets++] = {rec, (int)n, strings, pool, r.p};
    d.nminor += (int)n;
    return true;
}

bool apply(const unsigned char* p, uint64_t size, Data& d) {
    const uint32_t ver = size >= 16 ? get<uint32_t>(p, 4) : 0;
    if (size < 16 || std::memcmp(p, "EPHD", 4) != 0 || (ver != 2 && ver != 3) ||
        get<uint32_t>(p, 12) != crc32(p + 16, size - 16))
        return false;
    const uint32_t n = get<uint32_t>(p, 8);
    if (n > 256 || 16 + 24ull * n > size) return false;
    int recognised = 0;
    for (uint32_t i = 0; i < n; ++i) {
        const uint64_t h = 16 + 24ull * i;
        const uint32_t type = get<uint32_t>(p, h), id = get<uint32_t>(p, h + 4);
        const uint64_t off = get<uint64_t>(p, h + 8), len = get<uint64_t>(p, h + 16);
        if (off % 8 != 0 || off > size || len > size - off) return false;
        const Reader r = {p + off, len, 0};
        const uint32_t role = id >> 8, sub = id & 0xFF;
        bool ok = true;
        bool known = true;
        switch (type) {
            case kSectionVsop:
                ok = role <= kBase && sub < 8 && parse_vsop(r, d.set[role], sub);
                if (ok && role == kBase) {
                    d.base_section[sub] = p + off;
                    d.base_size[sub] = len;
                }
                break;
            case kSectionVsopCompact:
                ok = role <= kBase && sub < 8 && parse_vsop_compact(r, d.set[role], sub);
                if (ok && role == kBase) {
                    d.base_section[sub] = p + off;
                    d.base_size[sub] = len;
                }
                break;
            case kSectionElp:
                ok = role <= kBase && sub == 0 && parse_elp(r, d.set[role]);
                if (ok && role == kBase) {
                    d.base_section[8] = p + off;
                    d.base_size[8] = len;
                }
                break;
            case kSectionElpCompact:
                ok = role <= kBase && sub == 0 && parse_elp_compact(r, d.set[role]);
                if (ok && role == kBase) {
                    d.base_section[8] = p + off;
                    d.base_size[8] = len;
                }
                break;
            case kSectionPluto:
                ok = d.pluto_ok = parse_chebyshev(r, d.pluto);
                if (ok) d.pluto_packed_ok = false;
                break;
            case kSectionCorrection:
                ok = (id < 8 || id == 10) && parse_correction(r, d, id);
                break;
            case kSectionAsteroid:
                ok = id < kAsteroids &&
                     (d.asteroid_ok[id] = parse_chebyshev(r, d.asteroid[id]));
                if (ok) d.asteroid_packed_ok[id] = false;
                break;
            case kSectionChebCompact:
                if (id == 255) {
                    ok = d.pluto_packed_ok = parse_cheb_compact(r, d.pluto_packed);
                    if (ok) d.pluto_ok = false;
                } else if (id < kAsteroids) {
                    ok = d.asteroid_packed_ok[id] =
                        parse_cheb_compact(r, d.asteroid_packed[id]);
                    if (ok) d.asteroid_ok[id] = false;
                } else {
                    ok = false;
                }
                break;
            case kSectionStars:
                ok = parse_stars(r, d);
                break;
            case kSectionStarsCompact:
                ok = parse_stars_compact(r, d);
                break;
            case kSectionMinor:
                ok = parse_minor(r, d);
                break;
            case kSectionTable:
                ok = d.ntables < kMaxTables;
                if (ok) d.tables[d.ntables++] = {p + off, len};
                break;
            case kSectionInfo:
            default:
                known = false;
                break;
        }
        if (!ok) return false;
        if (known) ++recognised;
    }
    return recognised > 0;
}

bool rebuild() {
    g_data = Data();
    for (int i = 0; i < g_nfiles; ++i) {
        apply(g_files[i].p, g_files[i].size, g_data);
    }
    ++g_generation;
    uint32_t crc = 0;
    for (int i = 0; i < 9; ++i)
        if (g_data.base_section[i])
            crc = crc32(g_data.base_section[i], g_data.base_size[i], crc);
    g_data.base_crc = crc;
    return tables_attach();
}

void remove_file(int i) {
    if (g_files[i].owned) std::free(const_cast<unsigned char*>(g_files[i].p));
    for (int k = i + 1; k < g_nfiles; ++k) g_files[k - 1] = g_files[k];
    --g_nfiles;
}

/* What a file holds, for eph_data_file_info: d has this file's data only. */
void describe(File& f, const Data& d) {
    f.info = eph_data_file();
    f.info.size = (double)f.size;
    double t0 = -INFINITY, t1 = INFINITY; /* the dates all its bodies cover */
    auto cover = [&](double a, double b) {
        t0 = std::fmax(t0, a);
        t1 = std::fmin(t1, b);
    };
    auto cover_packed = [&](const PackedCheb& c) {
        cover(c.t0, c.t0 + c.t_unit * c.t_off[c.nseg]);
    };
    if (d.nstars > 0) f.info.contents |= EPH_DATA_STARS;
    for (int s = 0; s < d.nminor_sets; ++s) {
        f.info.contents |= EPH_DATA_MINOR;
        for (int i = 0; i < d.minor[s].count; ++i) {
            const MinorRecord& m = d.minor[s].rec[i];
            cover(get<double>(d.minor[s].base, m.data_off),
                  get<double>(d.minor[s].base, m.data_off + 8ull * m.nseg));
        }
    }
    for (int i = 0; i < kAsteroids; ++i) {
        if (!d.asteroid_ok[i] && !d.asteroid_packed_ok[i]) continue;
        f.info.contents |= EPH_DATA_ASTEROIDS;
        if (d.asteroid_packed_ok[i])
            cover_packed(d.asteroid_packed[i]);
        else
            cover(d.asteroid[i].t[0], d.asteroid[i].t[d.asteroid[i].nseg]);
    }
    bool series = d.pluto_ok || d.pluto_packed_ok;
    for (int role = 0; role < 2; ++role) {
        series = series || d.set[role].elp_ok;
        for (bool ok : d.set[role].vsop_ok) series = series || ok;
    }
    if (series) {
        /* The dates the series was fitted to, whatever comes with it. */
        f.info.contents |= EPH_DATA_SERIES;
        t0 = -INFINITY;
        t1 = INFINITY;
        if (d.pluto_packed_ok) cover_packed(d.pluto_packed);
        if (d.pluto_ok) cover(d.pluto.t[0], d.pluto.t[d.pluto.nseg]);
    }
    if (d.ntables > 0) {
        f.info.contents |= EPH_DATA_TABLES;
        t0 = -INFINITY;
        t1 = INFINITY;
        for (int i = 0; i < d.ntables; ++i)
            if (d.tables[i].size >= 28)
                cover(get<double>(d.tables[i].p, 12), get<double>(d.tables[i].p, 20));
    }
    if (std::isfinite(t0) && std::isfinite(t1)) {
        f.info.jd_begin = t0;
        f.info.jd_end = t1;
    }
    /* The text section, printable ASCII. */
    size_t len = 0;
    const uint32_t n = get<uint32_t>(f.p, 8);
    for (uint32_t i = 0; i < n && len == 0; ++i) {
        const uint64_t h = 16 + 24ull * i;
        if (get<uint32_t>(f.p, h) != kSectionInfo) continue;
        const uint64_t off = get<uint64_t>(f.p, h + 8), size = get<uint64_t>(f.p, h + 16);
        while (len < size && len + 1 < sizeof(f.description) && f.p[off + len]) {
            const unsigned char c = f.p[off + len];
            f.description[len++] = c >= 32 && c < 127 ? (char)c : '?';
        }
    }
    f.description[len] = '\0';
}

}  // namespace

const Data& data() { return g_data; }

int data_generation() { return g_generation; }

}  // namespace eph

using namespace eph;

namespace {

int add_file(const unsigned char* p, uint64_t size, bool owned) {
    Data scratch = Data();
    if (g_nfiles == kMaxFiles || !apply(p, size, scratch)) {
        if (owned) std::free(const_cast<unsigned char*>(p));
        return -1;
    }
    File& f = g_files[g_nfiles++];
    f.p = p;
    f.size = size;
    f.owned = owned;
    describe(f, scratch);
    if (!rebuild()) {
        remove_file(g_nfiles - 1);
        rebuild();
        return -1;
    }
    return 0;
}

bool little_endian() {
    const uint32_t one = 1;
    unsigned char b;
    std::memcpy(&b, &one, 1);
    return b == 1;
}

}  // namespace

extern "C" int eph_load_data(const void* buffer, size_t size) {
    if (!buffer || !little_endian()) return -1;
    unsigned char* p = static_cast<unsigned char*>(std::malloc(size ? size : 1));
    if (!p) return -1;
    std::memcpy(p, buffer, size);
    return add_file(p, size, true);
}

extern "C" int eph_load_static(const void* buffer, size_t size) {
    if (!buffer || !little_endian() || reinterpret_cast<uintptr_t>(buffer) % 8)
        return -1;
    return add_file(static_cast<const unsigned char*>(buffer), size, false);
}

extern "C" int eph_load_embedded(void) {
    const unsigned char* p;
    size_t n;
    if (!embedded_data(p, n)) return -1;
    return eph_load_static(p, n);
}

extern "C" int eph_load_file(const char* path) {
#ifdef EPHEMERIS_NO_FILE_IO
    (void)path;
    return -1;
#else
    FILE* f = std::fopen(path, "rb");
    if (!f) return -1;
    int rc = -1;
    if (std::fseek(f, 0, SEEK_END) == 0) {
        const long size = std::ftell(f);
        std::fseek(f, 0, SEEK_SET);
        void* buf = size > 0 ? std::malloc(size) : nullptr;
        if (buf && std::fread(buf, 1, size, f) == (size_t)size)
            rc = eph_load_data(buf, (size_t)size);
        std::free(buf);
    }
    std::fclose(f);
    return rc;
#endif
}

extern "C" void eph_unload_data(void) {
    while (g_nfiles > 0) remove_file(g_nfiles - 1);
    rebuild();
}

extern "C" int eph_data_file_count(void) { return g_nfiles; }

extern "C" int eph_data_file_info(int index, eph_data_file* out) {
    if (!out || index < 0 || index >= g_nfiles) return -1;
    *out = g_files[index].info;
    return 0;
}

extern "C" const char* eph_data_file_description(int index) {
    return index >= 0 && index < g_nfiles ? g_files[index].description : nullptr;
}

namespace eph {
bool tables_loaded() { return g_data.ntables > 0; }
}  // namespace eph

/* The result structs' reserved tails must end them exactly, so that fields
 * added in 1.x fit without changing the sizes. */
#include <cstddef>
#define EPH_RESERVED_ENDS(T) \
    static_assert(offsetof(T, reserved) + sizeof(((T*)nullptr)->reserved) == sizeof(T), \
                  #T " must end with its reserved tail")
EPH_RESERVED_ENDS(eph_horizontal);
EPH_RESERVED_ENDS(eph_angles);
EPH_RESERVED_ENDS(eph_phenomena);
EPH_RESERVED_ENDS(eph_solar_eclipse);
EPH_RESERVED_ENDS(eph_local_eclipse_state);
EPH_RESERVED_ENDS(eph_local_solar_eclipse);
EPH_RESERVED_ENDS(eph_lunar_eclipse);
EPH_RESERVED_ENDS(eph_orbit);
EPH_RESERVED_ENDS(eph_occultation);
EPH_RESERVED_ENDS(eph_local_occultation);
EPH_RESERVED_ENDS(eph_data_file);

/* And their sizes are fixed for 1.x.  The values hold wherever a double in a
 * struct is 8-byte aligned (64-bit platforms, 32-bit ARM, WebAssembly);
 * 32-bit x86 packs doubles at 4 bytes and is covered by the checks above. */
struct DoubleAlignProbe {
    char c;
    double d;
};
constexpr bool kDoubleAligned8 = offsetof(DoubleAlignProbe, d) == 8;
#define EPH_SIZE_IS(T, n) \
    static_assert(!kDoubleAligned8 || sizeof(T) == (n), #T " changed size: an ABI break in 1.x")
EPH_SIZE_IS(eph_horizontal, 88);
EPH_SIZE_IS(eph_angles, 128);
EPH_SIZE_IS(eph_phenomena, 104);
EPH_SIZE_IS(eph_solar_eclipse, 176);
EPH_SIZE_IS(eph_local_eclipse_state, 104);
EPH_SIZE_IS(eph_local_solar_eclipse, 176);
EPH_SIZE_IS(eph_lunar_eclipse, 160);
EPH_SIZE_IS(eph_orbit, 488);
EPH_SIZE_IS(eph_occultation, 112);
EPH_SIZE_IS(eph_local_occultation, 152);
EPH_SIZE_IS(eph_data_file, 96);
static_assert(sizeof(eph_position) == 48 && sizeof(eph_observer) == 24,
              "eph_position and eph_observer are fixed");
