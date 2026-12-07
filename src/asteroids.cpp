#include "internal.h"

#include "data.h"

namespace eph {

namespace {

int find_segment(const double* t, int nseg, double anchor) {
    int lo = 0, hi = nseg - 1;
    while (lo < hi) {
        const int mid = (lo + hi + 1) / 2;
        if (anchor < t[mid])
            hi = mid - 1;
        else
            lo = mid;
    }
    return lo;
}

int find_packed_segment(const PackedCheb& b, double anchor) {
    const double off = (anchor - b.t0) / b.t_unit;
    int lo = 0, hi = b.nseg - 1;
    while (lo < hi) {
        const int mid = (lo + hi + 1) / 2;
        if (off < b.t_off[mid])
            hi = mid - 1;
        else
            lo = mid;
    }
    return lo;
}

bool eval_packed_state(const PackedCheb& b, double jd_tt, double anchor,
                       State& s) {
    const double t_end = b.t0 + b.t_off[b.nseg] * b.t_unit;
    if (anchor < b.t0 || anchor > t_end) return false;
    const int lo = find_packed_segment(b, anchor);
    const double t0 = b.t0 + b.t_off[lo] * b.t_unit;
    const double t1 = b.t0 + b.t_off[lo + 1] * b.t_unit;
    const double u = (2.0 * jd_tt - (t0 + t1)) / (t1 - t0);
    const double du = 2.0 / (t1 - t0);
    const double du2 = du * du;

    int64_t pos = static_cast<int64_t>(lo) * b.segbits;
    const int n = b.ncoef;
    const double q = b.quantum;
    double p[3], v[3], a[3];
    for (int c = 0; c < 3; ++c) {
        double cc[32];
        const uint8_t* bw = b.bits + c * n;
        for (int k = 0; k < n; ++k) {
            const int w = bw[k];
            cc[k] = read_signed_bits(b.data, pos, w) * q;
            pos += w;
        }
        double d1, d2;
        p[c] = chebyshev_eval_pva(cc, n, u, d1, d2);
        v[c] = d1 * du;
        a[c] = d2 * du2;
    }
    s.p = {p[0], p[1], p[2]};
    s.v = {v[0], v[1], v[2]};
    s.a = {a[0], a[1], a[2]};
    return true;
}

}  // namespace

bool chebyshev_body(const double* t, const float* c, int nseg, int ncoef,
                    double jd_tt, double anchor, Vec3& v) {
    if (anchor < t[0] || anchor > t[nseg]) return false;
    const int lo = find_segment(t, nseg, anchor);
    const double t0 = t[lo], t1 = t[lo + 1];
    const double u = (2.0 * jd_tt - (t0 + t1)) / (t1 - t0);
    double d1, d2;
    double out[3];
    for (int k = 0; k < 3; ++k)
        out[k] = chebyshev_eval_pva(c + (lo * 3 + k) * ncoef, ncoef, u, d1, d2);
    v = {out[0], out[1], out[2]};
    return true;
}

bool chebyshev_body_state(const double* t, const float* c, int nseg, int ncoef,
                          double jd_tt, State& s) {
    if (jd_tt < t[0] || jd_tt > t[nseg]) return false;
    const int lo = find_segment(t, nseg, jd_tt);
    const double t0 = t[lo], t1 = t[lo + 1];
    const double u = (2.0 * jd_tt - (t0 + t1)) / (t1 - t0);
    const double du = 2.0 / (t1 - t0);
    const double du2 = du * du;
    double p[3], v[3], a[3];
    for (int k = 0; k < 3; ++k) {
        double d1, d2;
        p[k] = chebyshev_eval_pva(c + (lo * 3 + k) * ncoef, ncoef, u, d1, d2);
        v[k] = d1 * du;
        a[k] = d2 * du2;
    }
    s.p = {p[0], p[1], p[2]};
    s.v = {v[0], v[1], v[2]};
    s.a = {a[0], a[1], a[2]};
    return true;
}

bool packed_cheb_eval(const PackedCheb& b, double jd_tt, double anchor,
                      State& s) {
    return eval_packed_state(b, jd_tt, anchor, s);
}

bool asteroid_heliocentric(int idx, double jd_tt, double anchor, Vec3& v) {
    if (idx < 0 || idx >= kAsteroids) return false;
    const Data& d = data();
    if (d.asteroid_packed_ok[idx]) {
        State s;
        if (!eval_packed_state(d.asteroid_packed[idx], jd_tt, anchor, s))
            return false;
        v = s.p;
        return true;
    }
    if (!d.asteroid_ok[idx]) return false;
    const ast::Body& b = d.asteroid[idx];
    return chebyshev_body(b.t, b.c, b.nseg, b.ncoef, jd_tt, anchor, v);
}

bool asteroid_heliocentric_state(int idx, double jd_tt, State& s) {
    if (idx < 0 || idx >= kAsteroids) return false;
    const Data& d = data();
    if (d.asteroid_packed_ok[idx])
        return eval_packed_state(d.asteroid_packed[idx], jd_tt, jd_tt, s);
    if (!d.asteroid_ok[idx]) return false;
    const ast::Body& b = d.asteroid[idx];
    return chebyshev_body_state(b.t, b.c, b.nseg, b.ncoef, jd_tt, s);
}

}  // namespace eph
