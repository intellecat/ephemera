#include "internal.h"

#include "data.h"

namespace eph {

namespace {

constexpr double kBScale32 = TWO_PI / 4294967296.0;
constexpr double kBScale16 = TWO_PI / 65536.0;

/* Sum A*cos(B + C*T) and its 1st/2nd derivatives w.r.t. T in one pass. */
void series_sum_pva(const vsop87d::Series& s, const VsopExtra& ex, double T,
                    double& v0, double& v1, double& v2) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0;
    const vsop87d::Term* t = s.terms;
#ifdef __OPTIMIZE_SIZE__
    for (int i = 0; i < s.count; ++i, ++t) {
        double sn, cs;
        fast_sincos(t->b * kBScale32 + t->c * T, sn, cs);
        const double a = t->a, w = t->c, ac = a * cs;
        s0 += ac;
        s1 -= (a * w) * sn;
        s2 -= (ac * w) * w;
    }
    for (int i = 0; i < ex.nmed; ++i) {
        const double w = static_cast<double>(ex.med_c[i]);
        double sn, cs;
        fast_sincos(ex.med_b[i] * kBScale16 + w * T, sn, cs);
        const double a = ex.med_a[i], ac = a * cs;
        s0 += ac;
        s1 -= (a * w) * sn;
        s2 -= (ac * w) * w;
    }
    const SmallVsopTerm* sm = ex.small;
    for (int i = 0; i < ex.nsmall; ++i, ++sm) {
        const double w = static_cast<double>(sm->c);
        double sn, cs;
        fast_sincos(sm->b16 * kBScale16 + w * T, sn, cs);
        const double a = unpack_f16(sm->a16), ac = a * cs;
        s0 += ac;
        s1 -= (a * w) * sn;
        s2 -= (ac * w) * w;
    }
#else
    const bool fast = std::fabs(T) < 25.0; /* |c*T| < 9.2e6 < 1e7 for +-25,000 yr */
    if (fast) {
        for (int i = 0; i < s.count; ++i, ++t) {
            double sn, cs;
            fast_sincos_unchecked(t->b * kBScale32 + t->c * T, sn, cs);
            const double a = t->a;
            const double w = t->c;
            const double ac = a * cs;
            s0 += ac;
            s1 -= (a * w) * sn;
            s2 -= (ac * w) * w;
        }
        for (int i = 0; i < ex.nmed; ++i) {
            const double w = static_cast<double>(ex.med_c[i]);
            double sn, cs;
            fast_sincos_unchecked(ex.med_b[i] * kBScale16 + w * T, sn, cs);
            const double a = ex.med_a[i];
            const double ac = a * cs;
            s0 += ac;
            s1 -= (a * w) * sn;
            s2 -= (ac * w) * w;
        }
        const SmallVsopTerm* sm = ex.small;
        for (int i = 0; i < ex.nsmall; ++i, ++sm) {
            const double w = static_cast<double>(sm->c);
            double sn, cs;
            fast_sincos_unchecked(sm->b16 * kBScale16 + w * T, sn, cs);
            const double a = unpack_f16(sm->a16);
            const double ac = a * cs;
            s0 += ac;
            s1 -= (a * w) * sn;
            s2 -= (ac * w) * w;
        }
    } else {
        for (int i = 0; i < s.count; ++i, ++t) {
            const double arg = t->b * kBScale32 + t->c * T;
            const double sn = std::sin(arg), cs = std::cos(arg);
            const double a = t->a, w = t->c, ac = a * cs;
            s0 += ac;
            s1 -= (a * w) * sn;
            s2 -= (ac * w) * w;
        }
        for (int i = 0; i < ex.nmed; ++i) {
            const double w = static_cast<double>(ex.med_c[i]);
            const double arg = ex.med_b[i] * kBScale16 + w * T;
            const double sn = std::sin(arg), cs = std::cos(arg);
            const double a = ex.med_a[i], ac = a * cs;
            s0 += ac;
            s1 -= (a * w) * sn;
            s2 -= (ac * w) * w;
        }
        const SmallVsopTerm* sm = ex.small;
        for (int i = 0; i < ex.nsmall; ++i, ++sm) {
            const double w = static_cast<double>(sm->c);
            const double arg = sm->b16 * kBScale16 + w * T;
            const double sn = std::sin(arg), cs = std::cos(arg);
            const double a = unpack_f16(sm->a16), ac = a * cs;
            s0 += ac;
            s1 -= (a * w) * sn;
            s2 -= (ac * w) * w;
        }
    }
#endif
    v0 = s.poly + s0;
    v1 = s1;
    v2 = s2;
}

void eval_coordinate_pva(const vsop87d::Series* arr, const VsopExtra* ex, int n,
                         double T, double& v, double& dv, double& d2v) {
    v = dv = d2v = 0.0;
    for (int alpha = n - 1; alpha >= 0; --alpha) {
        double s0, s1, s2;
        series_sum_pva(arr[alpha], ex[alpha], T, s0, s1, s2);
        d2v = d2v * T + 2.0 * dv + s2;
        dv = dv * T + v + s1;
        v = v * T + s0;
    }
    constexpr double kInvM = 1.0 / DAYS_PER_MILLENNIUM;
    dv *= kInvM;
    d2v *= kInvM * kInvM;
}

bool eval_body(int role, int planet, double jd_tt, double& lon, double& lat,
               double& r) {
    const SeriesSet& s = data().set[role];
    if (planet < 0 || planet > 7 || !s.vsop_ok[planet]) return false;
    const vsop87d::Body& body = s.vsop[planet];
    const double T = (jd_tt - J2000) / DAYS_PER_MILLENNIUM;
    double d1, d2;
    eval_coordinate_pva(body.l, s.vsop_extra[planet][0], body.nl, T, lon, d1, d2);
    eval_coordinate_pva(body.b, s.vsop_extra[planet][1], body.nb, T, lat, d1, d2);
    eval_coordinate_pva(body.r, s.vsop_extra[planet][2], body.nr, T, r, d1, d2);
    return true;
}

bool eval_body_state(int role, int planet, double jd_tt, bool corr, State& out) {
    const SeriesSet& s = data().set[role];
    if (planet < 0 || planet > 7 || !s.vsop_ok[planet]) return false;
    const vsop87d::Body& body = s.vsop[planet];
    const double T = (jd_tt - J2000) / DAYS_PER_MILLENNIUM;
    double l, l1, l2, b, b1, b2, r, r1, r2;
    eval_coordinate_pva(body.l, s.vsop_extra[planet][0], body.nl, T, l, l1, l2);
    eval_coordinate_pva(body.b, s.vsop_extra[planet][1], body.nb, T, b, b1, b2);
    eval_coordinate_pva(body.r, s.vsop_extra[planet][2], body.nr, T, r, r1, r2);
    if (corr) apply_correction_pva(planet, jd_tt, l, l1, l2, b, b1, b2, r, r1, r2);
    spherical_to_state(l, l1, l2, b, b1, b2, r, r1, r2, out);
    return true;
}

}  // namespace

bool vsop87_heliocentric(int planet, double jd_tt, double& lon, double& lat,
                         double& r) {
    if (!eval_body(kTheory, planet, jd_tt, lon, lat, r)) return false;
    apply_correction(planet, jd_tt, lon, lat, r);
    lon = normalize(lon);
    return true;
}

bool vsop87_heliocentric_state(int planet, double jd_tt, State& s) {
    return eval_body_state(kTheory, planet, jd_tt, true, s);
}

bool vsop87_base(int planet, double jd_tt, double& lon, double& lat,
                 double& r) {
    return eval_body(kBase, planet, jd_tt, lon, lat, r);
}

bool vsop87_base_state(int planet, double jd_tt, State& s) {
    return eval_body_state(kBase, planet, jd_tt, false, s);
}

}  // namespace eph
