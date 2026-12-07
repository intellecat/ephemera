#include "internal.h"

#include <cstdint>
#include <cstring>

#include "../include/ephemeris/ephemeris.h"
#include "data.h"

namespace eph {

/*
 * Residual tables: sections of the DE440 data files (data/de440/ files,
 * written by tools/pack_ephemeris.py).
 */

namespace {

constexpr int kMaxCoef = 32;
constexpr long kHeader = 36, kRecord = 160;

struct Entry {
    int body;
    bool base;
    int nseg, ncoef;
    double start, length, quantum;
    const unsigned char* data;
    const unsigned char* bits; /* points directly into section: [3][32] */
    int64_t segbits;
};

struct Table {
    double jd0, jd1; /* advertised range */
    Entry entries[16];
    int n;
};

Table g_tables[kMaxTables];
int g_ntables = 0;

template <typename T>
T load_at(const unsigned char* p, long off) {
    T v;
    std::memcpy(&v, p + off, sizeof(T));
    return v;
}

/* The entry for body in the most recent table covering jd. */
const Entry* find_entry(int body, double jd) {
    for (int t = g_ntables - 1; t >= 0; --t) {
        const Table& tb = g_tables[t];
        if (!(jd >= tb.jd0 && jd <= tb.jd1)) continue;
        for (int i = 0; i < tb.n; ++i)
            if (tb.entries[i].body == body) return &tb.entries[i];
    }
    return nullptr;
}

bool parse(const unsigned char* t, uint64_t size, Table& tb) {
    if (size < kHeader || std::memcmp(t, "EPHP", 4) != 0) return false;
    const uint32_t version = load_at<uint32_t>(t, 4);
    const uint32_t n = load_at<uint32_t>(t, 8);
    if (version != 4 || n > 16 || (uint64_t)(kHeader + n * kRecord) > size)
        return false;
    tb.jd0 = load_at<double>(t, 12);
    tb.jd1 = load_at<double>(t, 20);
    if (!(tb.jd1 > tb.jd0)) return false;
    const Data& d = data();
    const SeriesSet& base = d.set[kBase];
    const bool base_matches = load_at<uint32_t>(t, 28) == d.base_crc;
    for (uint32_t i = 0; i < n; ++i) {
        const long r = kHeader + i * kRecord;
        Entry& e = tb.entries[i];
        e.body = load_at<uint32_t>(t, r);
        e.base = load_at<uint32_t>(t, r + 4) != 0;
        e.nseg = load_at<uint32_t>(t, r + 8);
        e.ncoef = load_at<uint32_t>(t, r + 12);
        e.start = load_at<double>(t, r + 24);
        e.length = load_at<double>(t, r + 32);
        e.quantum = load_at<double>(t, r + 40);
        const uint64_t off = load_at<uint64_t>(t, r + 48);
        e.segbits = load_at<uint32_t>(t, r + 56);
        e.bits = t + r + 64;
        if (e.ncoef < 1 || e.ncoef > kMaxCoef) return false;
        int64_t sum = 0;
        for (int c = 0; c < 3; ++c)
            for (int k = 0; k < e.ncoef; ++k) {
                const unsigned char w = e.bits[c * kMaxCoef + k];
                if (w > 56) return false;
                sum += w;
            }
        if (e.body < 0 || e.body >= EPH_BODY_COUNT || e.nseg < 1 ||
            !(e.length > 0.0) || sum != e.segbits ||
            off + ((uint64_t)e.nseg * e.segbits + 7) / 8 + 8 > size)
            return false;
        e.data = t + off;
        if (e.base && !(base_matches &&
                        (e.body == EPH_MOON ? base.elp_ok
                         : e.body <= EPH_NEPTUNE && e.body != EPH_EARTH
                             ? base.vsop_ok[e.body]
                             : false)))
            return false;
        if (!(e.start <= tb.jd0 && e.start + e.nseg * e.length >= tb.jd1))
            return false;
    }
    tb.n = n;
    return true;
}

}  // namespace

/* Signed integer of `width` bits at bit offset `pos` (LSB-first stream). */
int64_t read_signed_bits(const unsigned char* p, int64_t pos, int width) {
    if (width == 0) return 0;
    const uint64_t w = load_at<uint64_t>(p, pos >> 3) >> (pos & 7);
    const int shift = 64 - width;
    return (int64_t)(w << shift) >> shift;
}

bool tables_attach() {
    const Data& d = data();
    g_ntables = 0;
    for (int i = 0; i < d.ntables; ++i) {
        if (!parse(d.tables[i].p, d.tables[i].size, g_tables[i])) {
            g_ntables = 0;
            return false;
        }
    }
    g_ntables = d.ntables;
    return true;
}

bool compressed_residual(int body, double jd, Vec3& p, Vec3& v, Vec3& a,
                         bool& base) {
    const Entry* e = find_entry(body, jd);
    if (!e) return false;
    const double x = (jd - e->start) / e->length;
    if (!(x >= 0.0 && x <= e->nseg)) return false;
    const int i = (x >= e->nseg) ? e->nseg - 1 : (int)x;
    const double u = 2.0 * (x - i) - 1.0;
    const double du = 2.0 / e->length; /* du/dt */
    const double du2 = du * du;

    double out[3][3];
    int64_t pos = i * e->segbits;
    const int n = e->ncoef;
    const double q = e->quantum;
    for (int c = 0; c < 3; ++c) {
        double cc[kMaxCoef];
        const unsigned char* bw = e->bits + c * kMaxCoef;
        for (int k = 0; k < n; ++k) {
            const int w = bw[k];
            cc[k] = read_signed_bits(e->data, pos, w) * q;
            pos += w;
        }
        double d1, d2;
        out[c][0] = chebyshev_eval_pva(cc, n, u, d1, d2);
        out[c][1] = d1 * du;
        out[c][2] = d2 * du2;
    }
    p = {out[0][0], out[1][0], out[2][0]};
    v = {out[0][1], out[1][1], out[2][1]};
    a = {out[0][2], out[1][2], out[2][2]};
    base = e->base;
    return true;
}

bool compressed_covers(double jd) {
    for (int t = 0; t < g_ntables; ++t)
        if (jd >= g_tables[t].jd0 && jd <= g_tables[t].jd1) return true;
    return false;
}

}  // namespace eph
