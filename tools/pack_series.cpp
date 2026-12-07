/* Pack the series coefficients (the data/ coefficient tables) into a data file.
 *
 *   pack_series series    OUT VSOP ELP   theory: VSOP87D, ELP2000-82B, Pluto
 *                                         and the DE440 corrections
 *   pack_series series+chiron OUT VSOP ELP   the same plus Chiron
 *   pack_series base      OUT VSOP ELP   base series of a residual table
 *   pack_series asteroids OUT            Ceres, Pallas, Juno, Vesta, Chiron
 *   pack_series chiron    OUT            Chiron only
 *   pack_series stars     OUT            the fixed-star catalogue
 */
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "../include/ephemeris/ephemeris.h"
#include "asteroid_data.h"
#include "corr_data.h"
#include "data.h"
#include "elp_data.h"
#include "pluto_data.h"
#include "stars_data.h"
#include "vsop87d_data.h"

using namespace eph;

namespace {

const double kTmaxDays = 237400.0; /* 2650 - J2000: fitted range is 1550-2650 */
const double kPi = 3.14159265358979323846;
const double kTwoPi = 2.0 * kPi;
const double kDeg = kPi / 180.0;

struct Section {
    uint32_t type, id;
    std::vector<unsigned char> bytes;

    template <typename T>
    void put(const T& v) {
        const unsigned char* p = reinterpret_cast<const unsigned char*>(&v);
        bytes.insert(bytes.end(), p, p + sizeof(T));
    }
    void put_bytes(const void* p, size_t n) {
        const unsigned char* q = static_cast<const unsigned char*>(p);
        bytes.insert(bytes.end(), q, q + n);
    }
    void align8() {
        while (bytes.size() % 8) bytes.push_back(0);
    }
};

std::vector<Section> g_sections;
long g_kept = 0, g_total = 0;

/* Encode/decode custom 16-bit float (1 sign + 6 exp bias 48 + 9 mantissa). */
bool pack_f16(float x, uint16_t& out) {
    if (x == 0.0f) {
        out = 0;
        return true;
    }
    uint32_t u;
    std::memcpy(&u, &x, sizeof(u));
    const uint32_t sign = (u >> 31) & 1u;
    int exp = static_cast<int>((u >> 23) & 0xFFu) - 127 + 48;
    uint32_t mant = (u >> 14) & 0x1FFu;
    if ((u >> 13) & 1u) {
        if (++mant == 512u) {
            mant = 0;
            ++exp;
        }
    }
    if (exp <= 0 || exp >= 63) return false;
    out = static_cast<uint16_t>((sign << 15) | (static_cast<uint32_t>(exp) << 9) |
                                mant);
    return true;
}

float unpack_f16_local(uint16_t h) {
    if ((h & 0x7FFFu) == 0) return 0.0f;
    const uint32_t u =
        (static_cast<uint32_t>(h & 0x8000u) << 16) |
        (static_cast<uint32_t>(((h >> 9) & 0x3Fu) + (127u - 48u)) << 23) |
        (static_cast<uint32_t>(h & 0x01FFu) << 14);
    float f;
    std::memcpy(&f, &u, sizeof(f));
    return f;
}

/* Legacy VSOP87D section (used for DE440 table base series). */
void add_vsop_legacy(int planet, double thr, uint32_t role) {
    static const double kAxis[8] = {0.387, 0.723, 1.0,   1.524,
                                    5.203, 9.537, 19.19, 30.07};
    const vsop87d::Body& b = vsop87d::bodies[planet];
    const vsop87d::Series* src[3] = {b.l, b.b, b.r};
    const uint32_t n[3] = {(uint32_t)b.nl, (uint32_t)b.nb, (uint32_t)b.nr};
    std::vector<vsop87d::Term> kept[3][6];
    for (int c = 0; c < 3; ++c) {
        const double t = (c == 2) ? thr * kAxis[planet] : thr;
        for (uint32_t a = 0; a < n[c]; ++a) {
            const double f = std::pow(kTmaxDays / 365250.0, (double)a);
            for (int i = 0; i < src[c][a].count; ++i) {
                ++g_total;
                if (std::fabs(src[c][a].terms[i].a) * f >= t) {
                    kept[c][a].push_back(src[c][a].terms[i]);
                    ++g_kept;
                }
            }
        }
    }
    Section s{kSectionVsop, (uint32_t)planet | role << 8, {}};
    s.put(n[0]);
    s.put(n[1]);
    s.put(n[2]);
    s.put(uint32_t(0));
    for (int c = 0; c < 3; ++c)
        for (uint32_t a = 0; a < n[c]; ++a) {
            s.put(src[c][a].poly);
            s.put((uint32_t)kept[c][a].size());
            s.put(uint32_t(0));
        }
    for (int c = 0; c < 3; ++c)
        for (uint32_t a = 0; a < n[c]; ++a)
            s.put_bytes(kept[c][a].data(),
                        kept[c][a].size() * sizeof(vsop87d::Term));
    g_sections.push_back(std::move(s));
}

/* Compact VSOP87D section: splits terms into wide (16 B), med (10 B SoA),
 * and small (8 B) with per-term error < 1e-10 rad (~0.00002"). */
void add_vsop_compact(int planet, double thr, uint32_t role) {
    static const double kAxis[8] = {0.387, 0.723, 1.0,   1.524,
                                    5.203, 9.537, 19.19, 30.07};
    const double tmax_m = kTmaxDays / 365250.0;
    const vsop87d::Body& b = vsop87d::bodies[planet];
    const vsop87d::Series* src[3] = {b.l, b.b, b.r};
    const uint32_t n[3] = {(uint32_t)b.nl, (uint32_t)b.nb, (uint32_t)b.nr};

    std::vector<vsop87d::Term> wide[3][6];
    std::vector<SmallVsopTerm> small[3][6];
    std::vector<float> med_a[3][6], med_c[3][6];
    std::vector<uint16_t> med_b[3][6];

    for (int c = 0; c < 3; ++c) {
        const double scale = (c == 2) ? kAxis[planet] : 1.0;
        const double t_thr = thr * scale;
        for (uint32_t a = 0; a < n[c]; ++a) {
            const double f = std::pow(tmax_m, (double)a);
            for (int i = 0; i < src[c][a].count; ++i) {
                ++g_total;
                const vsop87d::Term& term = src[c][a].terms[i];
                if (std::fabs(term.a) * f < t_thr) continue;
                ++g_kept;

                const float cf = static_cast<float>(term.c);
                const double efreq = std::fabs(term.a) * f *
                                     std::fabs(term.c - static_cast<double>(cf)) *
                                     tmax_m / scale;
                const uint16_t b16 =
                    static_cast<uint16_t>((term.b + 0x8000u) >> 16);
                const int32_t db = static_cast<int32_t>(
                    term.b - (static_cast<uint32_t>(b16) << 16));
                const double eb16 =
                    std::fabs(term.a) * f *
                    (std::fabs(static_cast<double>(db)) / 4294967296.0 * kTwoPi) /
                    scale;
                uint16_t a16 = 0;
                const bool ok16 = pack_f16(term.a, a16);
                const double ea16 =
                    ok16 ? std::fabs(term.a - unpack_f16_local(a16)) * f / scale
                         : 1.0;

                if (ok16 && (efreq + eb16 + ea16) < 1.0e-10) {
                    small[c][a].push_back({cf, a16, b16});
                } else if ((efreq + eb16) < 1.0e-10) {
                    med_a[c][a].push_back(term.a);
                    med_c[c][a].push_back(cf);
                    med_b[c][a].push_back(b16);
                } else {
                    wide[c][a].push_back(term);
                }
            }
        }
    }

    Section s{kSectionVsopCompact, (uint32_t)planet | role << 8, {}};
    s.put(n[0]);
    s.put(n[1]);
    s.put(n[2]);
    s.put(uint32_t(0));
    for (int c = 0; c < 3; ++c)
        for (uint32_t a = 0; a < n[c]; ++a) {
            s.put(src[c][a].poly);
            s.put((uint32_t)wide[c][a].size());
            s.put((uint32_t)med_a[c][a].size());
            s.put((uint32_t)small[c][a].size());
            s.put(uint32_t(0));
        }
    for (int c = 0; c < 3; ++c)
        for (uint32_t a = 0; a < n[c]; ++a) {
            s.align8();
            s.put_bytes(wide[c][a].data(),
                        wide[c][a].size() * sizeof(vsop87d::Term));
            s.put_bytes(small[c][a].data(),
                        small[c][a].size() * sizeof(SmallVsopTerm));
            s.put_bytes(med_a[c][a].data(), med_a[c][a].size() * sizeof(float));
            s.put_bytes(med_c[c][a].data(), med_c[c][a].size() * sizeof(float));
            s.put_bytes(med_b[c][a].data(), med_b[c][a].size() * sizeof(uint16_t));
        }
    g_sections.push_back(std::move(s));
}

/* Legacy ELP2000-82B section (used for DE440 table base series). */
void add_elp_legacy(double thr, uint32_t role) {
    const double arcsec = kPi / 648000.0;
    const double t[3] = {thr / arcsec, thr / arcsec, thr * 385000.0};
    const double tm = kTmaxDays / 36525.0;
    std::vector<elp::MainTerm> main[3];
    std::vector<elp::PertTerm> pert[3];
    for (int iv = 0; iv < 3; ++iv) {
        const elp::Coord& c = elp::coords[iv];
        for (int k = 0; k < c.nmain; ++k, ++g_total)
            if (std::fabs(c.main[k].amp) >= t[iv]) {
                main[iv].push_back(c.main[k]);
                ++g_kept;
            }
        for (int k = 0; k < c.npert; ++k, ++g_total) {
            const double f = std::pow(tm, (double)(c.pert[k].packed >> 30));
            if (std::fabs(c.pert[k].amp) * f >= t[iv]) {
                pert[iv].push_back(c.pert[k]);
                ++g_kept;
            }
        }
    }
    Section s{kSectionElp, role << 8, {}};
    for (int iv = 0; iv < 3; ++iv) {
        s.put((uint32_t)main[iv].size());
        s.put((uint32_t)pert[iv].size());
    }
    for (int iv = 0; iv < 3; ++iv) {
        s.put_bytes(main[iv].data(), main[iv].size() * sizeof(elp::MainTerm));
        s.put_bytes(pert[iv].data(), pert[iv].size() * sizeof(elp::PertTerm));
    }
    g_sections.push_back(std::move(s));
}

/* Invert a 4x4 matrix (Gaussian elimination with partial pivoting). */
void invert4(const double A[4][4], double inv[4][4]) {
    double M[4][8];
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) {
            M[r][c] = A[r][c];
            M[r][c + 4] = (r == c) ? 1.0 : 0.0;
        }
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        for (int r = col + 1; r < 4; ++r)
            if (std::fabs(M[r][col]) > std::fabs(M[piv][col])) piv = r;
        for (int j = 0; j < 8; ++j) std::swap(M[col][j], M[piv][j]);
        const double d = M[col][col];
        for (int j = 0; j < 8; ++j) M[col][j] /= d;
        for (int r = 0; r < 4; ++r) {
            if (r == col) continue;
            const double f = M[r][col];
            for (int j = 0; j < 8; ++j) M[r][j] -= f * M[col][j];
        }
    }
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) inv[r][c] = M[r][c + 4];
}

/* Compact ELP2000-82B section: main terms as exact 4-int8 Delaunay
 * multipliers (8 B vs 40 B), perturbation terms as wide (16 B) + small (8 B). */
bool add_elp_compact(double thr, uint32_t role) {
    const double rad = 648000.0 / kPi;
    const double arcsec = kPi / 648000.0;
    const double t_thr[3] = {thr / arcsec, thr / arcsec, thr * 385000.0};
    const double scale[3] = {rad, rad, 385000.0};
    const double tm = kTmaxDays / 36525.0;

    const double w0[5] = {(218.0 + 18.0 / 60.0 + 59.95571 / 3600.0) * kDeg,
                          1732559343.73604 / rad, -5.8883 / rad,
                          0.6604e-2 / rad, -0.3169e-4 / rad};
    const double w1[5] = {(83.0 + 21.0 / 60.0 + 11.67475 / 3600.0) * kDeg,
                          14643420.2632 / rad, -38.2776 / rad,
                          -0.45047e-1 / rad, 0.21301e-3 / rad};
    const double w2[5] = {(125.0 + 2.0 / 60.0 + 40.39816 / 3600.0) * kDeg,
                          -6967919.3622 / rad, 6.3622 / rad,
                          0.7625e-2 / rad, -0.3586e-4 / rad};
    const double ea[5] = {(100.0 + 27.0 / 60.0 + 59.22059 / 3600.0) * kDeg,
                          129597742.2758 / rad, -0.0202 / rad,
                          0.9e-5 / rad, 0.15e-6 / rad};
    const double pe[5] = {(102.0 + 56.0 / 60.0 + 14.42753 / 3600.0) * kDeg,
                          1161.2283 / rad, 0.5327 / rad,
                          -0.138e-3 / rad, 0.0};
    double del[4][5];
    for (int k = 0; k < 5; ++k) {
        del[0][k] = w0[k] - ea[k];
        del[1][k] = ea[k] - pe[k];
        del[2][k] = w0[k] - w1[k];
        del[3][k] = w0[k] - w2[k];
    }
    del[0][0] += kPi;

    double A[4][4], Ainv[4][4];
    for (int k = 0; k < 4; ++k)
        for (int i = 0; i < 4; ++i) A[k][i] = del[i][k + 1];
    invert4(A, Ainv);

    std::vector<ElpMainCompact> main[3];
    std::vector<elp::PertTerm> pwide[3];
    std::vector<ElpPertSmall> psmall[3];

    for (int iv = 0; iv < 3; ++iv) {
        const elp::Coord& c = elp::coords[iv];
        for (int k = 0; k < c.nmain; ++k, ++g_total) {
            const elp::MainTerm& m = c.main[k];
            if (std::fabs(m.amp) < t_thr[iv]) continue;
            ++g_kept;
            const double rhs[4] = {m.ph1, m.ph2, m.ph3, m.ph4};
            int ilu[4];
            for (int r = 0; r < 4; ++r) {
                double x = 0.0;
                for (int j = 0; j < 4; ++j) x += Ainv[r][j] * rhs[j];
                ilu[r] = static_cast<int>(std::llround(x));
                if (std::fabs(x - ilu[r]) > 1e-6) {
                    std::fprintf(stderr, "ELP main recovery failed\n");
                    return false;
                }
            }
            /* Verify reconstructed phase matches table. */
            double ph0_rec = ilu[0] * del[0][0] + ilu[1] * del[1][0] +
                             ilu[2] * del[2][0] + ilu[3] * del[3][0] +
                             (iv == 2 ? kPi * 0.5 : 0.0);
            double ph0_q = (m.packed & 0x3FFFFFFFu) * (kTwoPi / 1073741824.0);
            double d0 = std::fmod(ph0_rec - ph0_q + kPi, kTwoPi);
            if (d0 < 0.0) d0 += kTwoPi;
            d0 -= kPi;
            if (std::fabs(d0) > 1e-7) {
                std::fprintf(stderr, "ELP ph0 mismatch: %g\n", d0);
                return false;
            }
            main[iv].push_back({m.amp, (int8_t)ilu[0], (int8_t)ilu[1],
                                (int8_t)ilu[2], (int8_t)ilu[3]});
        }
        for (int k = 0; k < c.npert; ++k, ++g_total) {
            const elp::PertTerm& pt = c.pert[k];
            const uint32_t tpow = pt.packed >> 30;
            const double f = std::pow(tm, (double)tpow);
            if (std::fabs(pt.amp) * f < t_thr[iv]) continue;
            ++g_kept;

            const float ph1f = static_cast<float>(pt.ph1);
            const double efreq = std::fabs(pt.amp) * f *
                                 std::fabs(pt.ph1 - static_cast<double>(ph1f)) *
                                 tm / scale[iv];
            const uint32_t b30 = pt.packed & 0x3FFFFFFFu;
            const uint32_t b14 = ((b30 + (1u << 15)) >> 16) & 0x3FFFu;
            int32_t db = static_cast<int32_t>(b30) - static_cast<int32_t>(b14 << 16);
            if (db > (1 << 29)) db -= (1 << 30);
            if (db < -(1 << 29)) db += (1 << 30);
            const double eb14 =
                std::fabs(pt.amp) * f *
                (std::fabs((double)db) / 1073741824.0 * kTwoPi) / scale[iv];
            uint16_t a16 = 0;
            const bool ok16 = pack_f16(pt.amp, a16);
            const double ea16 =
                ok16 ? std::fabs(pt.amp - unpack_f16_local(a16)) * f / scale[iv]
                     : 1.0;

            if (ok16 && (efreq + eb14 + ea16) < 1.0e-10) {
                const uint16_t p16 = static_cast<uint16_t>((tpow << 14) | b14);
                psmall[iv].push_back({ph1f, a16, p16});
            } else {
                pwide[iv].push_back(pt);
            }
        }
    }

    Section s{kSectionElpCompact, role << 8, {}};
    for (int iv = 0; iv < 3; ++iv) {
        s.put((uint32_t)main[iv].size());
        s.put((uint32_t)pwide[iv].size());
        s.put((uint32_t)psmall[iv].size());
    }
    s.put(uint32_t(0));
    for (int iv = 0; iv < 3; ++iv) {
        s.put_bytes(pwide[iv].data(), pwide[iv].size() * sizeof(elp::PertTerm));
        s.put_bytes(main[iv].data(), main[iv].size() * sizeof(ElpMainCompact));
        s.put_bytes(psmall[iv].data(), psmall[iv].size() * sizeof(ElpPertSmall));
    }
    g_sections.push_back(std::move(s));
    return true;
}

/* Bit-packed Chebyshev intervals (Pluto, asteroids). */
template <typename Body>
bool add_chebyshev_compact(uint32_t id, const Body& b, double quantum) {
    const double t0 = b.t[0];
    double t_unit = 10.0;
    auto fits = [&](double unit) {
        for (int i = 0; i <= b.nseg; ++i) {
            const double u = (b.t[i] - t0) / unit;
            const long long r = std::llround(u);
            if (r < 0 || r > 65535 || std::fabs(u - (double)r) > 1e-9)
                return false;
        }
        return true;
    };
    if (!fits(t_unit)) {
        t_unit = 1.0;
        if (!fits(t_unit)) {
            std::fprintf(stderr, "cheb knots do not fit uint16 offsets\n");
            return false;
        }
    }
    std::vector<uint16_t> t_off(b.nseg + 1);
    for (int i = 0; i <= b.nseg; ++i)
        t_off[i] = static_cast<uint16_t>(std::llround((b.t[i] - t0) / t_unit));

    const int nseg = b.nseg, ncoef = b.ncoef;
    std::vector<int64_t> qvals((size_t)nseg * 3 * ncoef);
    std::vector<uint8_t> bits(3 * ncoef, 0);
    for (int seg = 0; seg < nseg; ++seg) {
        for (int c = 0; c < 3; ++c) {
            for (int k = 0; k < ncoef; ++k) {
                const size_t idx = ((size_t)seg * 3 + c) * ncoef + k;
                const int64_t qv = std::llround((double)b.c[idx] / quantum);
                qvals[idx] = qv;
                if (qv != 0) {
                    const uint64_t mag = qv < 0 ? (uint64_t)(-qv) : (uint64_t)qv;
                    int w = 2;
                    uint64_t v = mag;
                    while (v >>= 1) ++w;
                    /* For exact -2^(w-2) two's complement needs w-1 bits; +2 is safe. */
                    if (w > 56) {
                        std::fprintf(stderr, "cheb bit width %d > 56\n", w);
                        return false;
                    }
                    if (w > bits[c * ncoef + k]) bits[c * ncoef + k] = (uint8_t)w;
                }
            }
        }
    }
    uint32_t segbits = 0;
    for (uint8_t w : bits) segbits += w;

    std::vector<unsigned char> stream;
    uint64_t acc = 0;
    int nacc = 0;
    for (int seg = 0; seg < nseg; ++seg) {
        for (int c = 0; c < 3; ++c) {
            for (int k = 0; k < ncoef; ++k) {
                const int w = bits[c * ncoef + k];
                if (w == 0) continue;
                const size_t idx = ((size_t)seg * 3 + c) * ncoef + k;
                const uint64_t mask = (w == 64) ? ~uint64_t(0) : ((uint64_t(1) << w) - 1);
                const uint64_t val = static_cast<uint64_t>(qvals[idx]) & mask;
                /* Push in <= 56-bit chunks safely into 64-bit accumulator. */
                acc |= val << nacc;
                nacc += w;
                while (nacc >= 8) {
                    stream.push_back(static_cast<unsigned char>(acc & 0xFFu));
                    acc >>= 8;
                    nacc -= 8;
                }
            }
        }
    }
    if (nacc > 0) stream.push_back(static_cast<unsigned char>(acc & 0xFFu));
    for (int i = 0; i < 8; ++i) stream.push_back(0);

    Section s{kSectionChebCompact, id, {}};
    s.put((uint32_t)nseg);
    s.put((uint32_t)ncoef);
    s.put(segbits);
    s.put(uint32_t(0));
    s.put(t0);
    s.put(t_unit);
    s.put(quantum);
    s.put_bytes(t_off.data(), t_off.size() * sizeof(uint16_t));
    s.put_bytes(bits.data(), bits.size());
    s.put_bytes(stream.data(), stream.size());
    g_sections.push_back(std::move(s));
    return true;
}

void add_correction(uint32_t body, const corr::Series& c) {
    Section s{kSectionCorrection, body, {}};
    s.put(c.tmin);
    s.put(c.tmax);
    s.put((uint32_t)c.n0);
    s.put((uint32_t)c.nh);
    s.put((uint32_t)c.nharm);
    s.put(uint32_t(0));
    s.put_bytes(c.harm, c.nharm * sizeof(corr::Harmonic));
    s.put_bytes(c.coef, 3 * (c.n0 + 2 * c.nharm * c.nh) * sizeof(float));
    g_sections.push_back(std::move(s));
}

constexpr double kPlutoQuantum = 4.0e-8;
constexpr double kAsteroidQuantum[kAsteroids] = {
    3.0e-9, /* Ceres  */
    2.5e-9, /* Pallas */
    2.0e-9, /* Juno   */
    2.5e-9, /* Vesta  */
    1.5e-8, /* Chiron */
};

bool add_asteroids() {
    for (uint32_t i = 0; i < kAsteroids; ++i)
        if (!add_chebyshev_compact(i, ast::bodies[i], kAsteroidQuantum[i]))
            return false;
    return true;
}

bool add_stars() {
    std::string pool(1, '\0');
    bool overflow = false;
    auto intern = [&](const char* text) -> uint16_t {
        if (!*text) return 0;
        if (pool.size() > 65535) {
            overflow = true;
            return 0;
        }
        const uint16_t at = (uint16_t)pool.size();
        pool += text;
        pool += '\0';
        return at;
    };
    std::vector<StarCompact> records;
    for (int i = 0; i < stars::count; ++i) {
        const stars::Star& s = stars::catalogue[i];
        double ra = std::fmod(s.ra, kTwoPi);
        if (ra < 0.0) ra += kTwoPi;
        const uint32_t ra_q = static_cast<uint32_t>(
            std::llround(ra * (4294967296.0 / kTwoPi)) & 0xFFFFFFFFu);
        const int32_t dec_q = static_cast<int32_t>(
            std::llround(s.dec * (2147483647.0 / (kPi * 0.5))));
        const int16_t vmag_m =
            static_cast<int16_t>(std::llround(s.vmag * 1000.0));
        records.push_back({ra_q, dec_q, s.pm_ra, s.pm_dec, s.parallax, s.rv,
                           s.hip, vmag_m, intern(s.name), intern(s.designation),
                           0});
    }
    if (overflow || pool.size() > 65535) {
        std::fprintf(stderr, "stars string pool overflow (%zu > 65535)\n",
                     pool.size());
        return false;
    }
    Section s{kSectionStarsCompact, 0, {}};
    s.put((uint32_t)records.size());
    s.put((uint32_t)pool.size());
    s.put_bytes(records.data(), records.size() * sizeof(StarCompact));
    s.put_bytes(pool.data(), pool.size());
    g_sections.push_back(std::move(s));
    return true;
}

void add_info(const std::string& text) {
    Section s{kSectionInfo, 0, {}};
    s.put_bytes(text.data(), text.size());
    g_sections.push_back(std::move(s));
}

bool write(const char* path) {
    std::vector<unsigned char> out;
    auto put32 = [&](uint32_t v) {
        for (int i = 0; i < 4; ++i) out.push_back((v >> (8 * i)) & 0xFF);
    };
    auto put64 = [&](uint64_t v) {
        for (int i = 0; i < 8; ++i) out.push_back((v >> (8 * i)) & 0xFF);
    };
    uint32_t version = 2;
    for (const Section& s : g_sections)
        if (s.type >= kSectionVsopCompact) version = 3;
    out.insert(out.end(), {'E', 'P', 'H', 'D'});
    put32(version);
    put32((uint32_t)g_sections.size());
    put32(0);
    uint64_t off = 16 + 24 * g_sections.size();
    for (const Section& s : g_sections) {
        off = (off + 7) & ~uint64_t(7);
        put32(s.type);
        put32(s.id);
        put64(off);
        put64(s.bytes.size());
        off += s.bytes.size();
    }
    for (const Section& s : g_sections) {
        while (out.size() % 8) out.push_back(0);
        out.insert(out.end(), s.bytes.begin(), s.bytes.end());
    }
    uint32_t crc = 0xFFFFFFFFu;
    for (size_t i = 16; i < out.size(); ++i) {
        crc ^= out[i];
        for (int k = 0; k < 8; ++k) crc = (crc & 1) ? 0xEDB88320u ^ (crc >> 1) : crc >> 1;
    }
    crc ^= 0xFFFFFFFFu;
    for (int i = 0; i < 4; ++i) out[12 + i] = (crc >> (8 * i)) & 0xFF;
    FILE* f = std::fopen(path, "wb");
    if (!f) return false;
    const bool ok = std::fwrite(out.data(), 1, out.size(), f) == out.size();
    return std::fclose(f) == 0 && ok;
}

bool parse_thresholds(const char* arg, double t[8]) {
    std::string s = arg;
    int n = 0;
    size_t pos = 0;
    while (n < 8) {
        const size_t c = s.find(',', pos);
        t[n++] = std::atof(s.substr(pos, c - pos).c_str());
        if (c == std::string::npos) break;
        pos = c + 1;
    }
    if (n != 1 && n != 8) return false;
    for (int i = n; i < 8; ++i) t[i] = t[0];
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    const uint32_t one = 1;
    if (*reinterpret_cast<const unsigned char*>(&one) != 1) {
        std::fprintf(stderr, "pack_series: needs a little-endian host\n");
        return 1;
    }
    const std::string mode = argc > 2 ? argv[1] : "";
    double vsop[8];
    const uint32_t chiron = EPH_CHIRON - EPH_CERES;
    if (mode == "asteroids" && argc == 3) {
        add_info("asteroids: Ceres, Pallas, Juno, Vesta, Chiron (fit to JPL Horizons)");
        if (!add_asteroids()) return 1;
    } else if (mode == "stars" && argc == 3) {
        add_info("fixed stars: IAU-named Hipparcos stars (new reduction), "
                 "SIMBAD radial velocities, Sgr A*");
        if (!add_stars()) return 1;
    } else if (mode == "chiron" && argc == 3) {
        add_info("Chiron (fit to JPL Horizons)");
        if (!add_chebyshev_compact(chiron, ast::bodies[chiron],
                                   kAsteroidQuantum[chiron]))
            return 1;
    } else if ((mode == "series" || mode == "series+chiron" || mode == "base") &&
               argc == 5 && parse_thresholds(argv[3], vsop)) {
        const bool theory = (mode != "base");
        const double elp = std::atof(argv[4]);
        add_info(std::string(theory ? "series" : "table base") + ": VSOP87D " +
                 argv[3] + ", ELP2000-82B " + argv[4]);
        for (int p = 0; p < 8; ++p)
            if (vsop[p] >= 0.0) {
                if (theory)
                    add_vsop_compact(p, vsop[p], kTheory);
                else
                    add_vsop_legacy(p, vsop[p], kBase);
            }
        if (elp >= 0.0) {
            if (theory) {
                if (!add_elp_compact(elp, kTheory)) return 1;
            } else {
                add_elp_legacy(elp, kBase);
            }
        }
        if (theory) {
            if (!add_chebyshev_compact(255, pluto_fit::body, kPlutoQuantum))
                return 1;
            const corr::Series* c[8] = {&corr::mercury, &corr::venus,
                                        &corr::earth,   &corr::mars,
                                        &corr::jupiter, &corr::saturn,
                                        &corr::uranus,  &corr::neptune};
            for (uint32_t p = 0; p < 8; ++p) add_correction(p, *c[p]);
            add_correction(10, corr::moon);
        }
        if (mode == "series+chiron")
            if (!add_chebyshev_compact(chiron, ast::bodies[chiron],
                                       kAsteroidQuantum[chiron]))
                return 1;
    } else {
        std::fprintf(stderr,
                     "usage: pack_series series|series+chiron|base OUT VSOP ELP\n"
                     "       pack_series asteroids|chiron|stars OUT\n");
        return 1;
    }
    if (!write(argv[2])) {
        std::fprintf(stderr, "pack_series: cannot write %s\n", argv[2]);
        return 1;
    }
    if (g_total)
        std::fprintf(stderr, "%s: %ld of %ld series terms\n", argv[2], g_kept,
                     g_total);
    return 0;
}
