#include "internal.h"

#include <cstdint>
#include <cstring>

#include "../include/ephemeris/ephemeris.h"
#include "data.h"

namespace eph {

/*
 * Residual tables: sections of the DE440 and DE441 data files (written by
 * tools/pack_ephemeris.py).  Format 4 stores three Cartesian channels per
 * body.  Format 5 (the DE441 files) adds a representation per body, with up
 * to 12 parameters per file:
 *   0  Cartesian, as format 4;
 *   1  the Moon in its rotating mean orbital plane: channels du (argument of
 *      latitude minus u0 + u_rate t), beta (latitude above the plane) and
 *      r k; parameters t_ref, node, node rate, inclination, u0, u_rate, k;
 *   2  a Kepler ellipse plus a Cartesian residual: parameters t_ref, L0, n,
 *      varpi0, varpi rate, e, i, node0, node rate, a (as kepler_position in
 *      the packer).
 * Angles radians, rates per day, distances AU, t = jd - t_ref.
 */

namespace {

constexpr int kMaxCoef = 32;
constexpr long kHeader = 36, kRecord4 = 160, kRecord5 = 256;
enum { kCartesian = 0, kMoonPlane = 1, kKepler = 2 };

struct Entry {
    int body;
    bool base;
    int rep;
    int nseg, ncoef;
    double start, length, quantum;
    double par[12];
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
    const long kRecord = version == 5 ? kRecord5 : kRecord4;
    if ((version != 4 && version != 5) || n > 16 ||
        (uint64_t)(kHeader + n * kRecord) > size)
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
        const uint32_t flags = load_at<uint32_t>(t, r + 4);
        e.base = (flags & 0xff) != 0;
        e.rep = (int)(flags >> 8);
        for (int k = 0; k < 12; ++k)
            e.par[k] = version == 5 ? load_at<double>(t, r + 160 + 8 * k) : 0.0;
        if ((version == 4 && flags > 1) || e.rep > kKepler || (e.rep && e.base) ||
            (e.rep == kMoonPlane && (e.body != EPH_MOON || !(e.par[6] > 0.0))) ||
            (e.rep == kKepler && (e.body == EPH_MOON || e.body == EPH_EARTH ||
                                  !(e.par[5] >= 0.0 && e.par[5] < 0.9) || !(e.par[9] > 0.0))))
            return false;
        for (double x : e.par)
            if (!std::isfinite(x)) return false;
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

Vec3 add(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }

/* Representation 1: the channels (du, beta, r k with their first and second
 * derivatives per day) to the Moon's state in the ecliptic of date: the
 * plane's coordinates, rotated by A(t) = R3(-node(t)) R1(-i). */
void moon_plane_state(const double* P, double jd, const double ch[3][3], Vec3& p, Vec3& v,
                      Vec3& a) {
    const double t = jd - P[0];
    const double u = P[4] + P[5] * t + ch[0][0], u1 = P[5] + ch[0][1], u2 = ch[0][2];
    const double k = P[6];
    State s;
    spherical_to_state(u, u1, u2, ch[1][0], ch[1][1], ch[1][2], ch[2][0] / k,
                       ch[2][1] / k, ch[2][2] / k, s);
    const double om = P[1] + P[2] * t, w = P[2];
    const double c = std::cos(om), sn = std::sin(om), ci = std::cos(P[3]),
                 si = std::sin(P[3]);
    /* A, dA/dnode and d2A/dnode2 (rows). */
    const double A[3][3] = {{c, -sn * ci, sn * si}, {sn, c * ci, -c * si}, {0, si, ci}};
    const double D[3][3] = {{-sn, -c * ci, c * si}, {c, -sn * ci, sn * si}, {0, 0, 0}};
    const double D2[3][3] = {{-c, sn * ci, -sn * si}, {-sn, -c * ci, c * si}, {0, 0, 0}};
    auto mul = [](const double M[3][3], const Vec3& x) {
        return Vec3{M[0][0] * x.x + M[0][1] * x.y + M[0][2] * x.z,
                    M[1][0] * x.x + M[1][1] * x.y + M[1][2] * x.z,
                    M[2][0] * x.x + M[2][1] * x.y + M[2][2] * x.z};
    };
    const Vec3 Dp = mul(D, s.p), Dv = mul(D, s.v), D2p = mul(D2, s.p);
    p = mul(A, s.p);
    v = add(mul(A, s.v), Vec3{w * Dp.x, w * Dp.y, w * Dp.z});
    a = add(mul(A, s.a), Vec3{2 * w * Dv.x + w * w * D2p.x, 2 * w * Dv.y + w * w * D2p.y,
                              2 * w * Dv.z + w * w * D2p.z});
}

/* Representation 2: the Kepler ellipse's position (as kepler_position in
 * tools/pack_ephemeris.py). */
Vec3 kepler_position(const double* P, double jd) {
    const double t = jd - P[0];
    const double e = P[5], om = P[7] + P[8] * t, varpi = P[3] + P[4] * t;
    const double M = P[1] + P[2] * t - varpi;
    double E = M;
    for (int i = 0; i < 30; ++i) {
        const double dE = (E - e * std::sin(E) - M) / (1.0 - e * std::cos(E));
        E -= dE;
        if (std::fabs(dE) < 1e-15) break;
    }
    const double xo = P[9] * (std::cos(E) - e), yo = P[9] * std::sqrt(1.0 - e * e) * std::sin(E);
    const double w = varpi - om, cw = std::cos(w), sw = std::sin(w);
    const double co = std::cos(om), so = std::sin(om), ci = std::cos(P[6]), si = std::sin(P[6]);
    const double x1 = cw * xo - sw * yo, y1 = sw * xo + cw * yo;
    return {co * x1 - so * ci * y1, so * x1 + co * ci * y1, si * y1};
}

/* Its velocity and acceleration by 5-point differences: the ellipse is
 * smooth, and h = 0.02 day keeps both errors far below the tables'. */
void kepler_state(const double* P, double jd, Vec3& p, Vec3& v, Vec3& a) {
    const double h = 0.02;
    const Vec3 m2 = kepler_position(P, jd - 2 * h), m1 = kepler_position(P, jd - h);
    const Vec3 p1 = kepler_position(P, jd + h), p2 = kepler_position(P, jd + 2 * h);
    p = kepler_position(P, jd);
    auto d1 = [&](double a2, double a1, double b1, double b2) {
        return (a2 - 8 * a1 + 8 * b1 - b2) / (12 * h);
    };
    auto d2 = [&](double a2, double a1, double c0, double b1, double b2) {
        return (-a2 + 16 * a1 - 30 * c0 + 16 * b1 - b2) / (12 * h * h);
    };
    v = {d1(m2.x, m1.x, p1.x, p2.x), d1(m2.y, m1.y, p1.y, p2.y), d1(m2.z, m1.z, p1.z, p2.z)};
    a = {d2(m2.x, m1.x, p.x, p1.x, p2.x), d2(m2.y, m1.y, p.y, p1.y, p2.y),
         d2(m2.z, m1.z, p.z, p1.z, p2.z)};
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
    if (e->rep == kMoonPlane) {
        moon_plane_state(e->par, jd, out, p, v, a);
    } else if (e->rep == kKepler) {
        Vec3 kp, kv, ka;
        kepler_state(e->par, jd, kp, kv, ka);
        p = add(p, kp);
        v = add(v, kv);
        a = add(a, ka);
    }
    base = e->base;
    return true;
}

bool compressed_covers(double jd) {
    for (int t = 0; t < g_ntables; ++t)
        if (jd >= g_tables[t].jd0 && jd <= g_tables[t].jd1) return true;
    return false;
}

}  // namespace eph
