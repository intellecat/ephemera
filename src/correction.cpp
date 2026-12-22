#include "internal.h"

#include "data.h"

namespace eph {

namespace {

/* Analytical 0th, 1st and 2nd time derivatives (per day) of the DE440
 * correction inside its fitted window (u in [-1, 1]). */
void eval_pva(const corr::Series& s, double T, double u, double du, double o0[3],
              double o1[3], double o2[3]) {
    const double du2 = du * du;
    const int stride = s.n0 + 2 * s.nharm * s.nh;
    for (int c = 0; c < 3; ++c) {
        double d1, d2;
        o0[c] = chebyshev_eval_pva(s.coef + c * stride, s.n0, u, d1, d2);
        o1[c] = d1 * du;
        o2[c] = d2 * du2;
    }
    for (int k = 0; k < s.nharm; ++k) {
        const double th = s.harm[k].phase + s.harm[k].rate * T;
        const double w = s.harm[k].rate / DAYS_PER_CENTURY;
        const double w2 = w * w;
        const double st = std::sin(th), ct = std::cos(th);
        for (int c = 0; c < 3; ++c) {
            const float* a = s.coef + c * stride + s.n0 + 2 * k * s.nh;
            double ad1, ad2, bd1, bd2;
            const double a0 = chebyshev_eval_pva(a, s.nh, u, ad1, ad2);
            const double b0 = chebyshev_eval_pva(a + s.nh, s.nh, u, bd1, bd2);
            const double a1 = ad1 * du, a2 = ad2 * du2;
            const double b1 = bd1 * du, b2 = bd2 * du2;
            o0[c] += a0 * ct + b0 * st;
            o1[c] += (a1 + w * b0) * ct + (b1 - w * a0) * st;
            o2[c] += (a2 + 2.0 * w * b1 - w2 * a0) * ct +
                     (b2 - 2.0 * w * a1 - w2 * b0) * st;
        }
    }
}

/* Centuries over which the correction fades out beyond its window. */
constexpr double kFadeCenturies = 1.0;

/* The correction and its 1st and 2nd time derivatives (per day).  Outside
 * the fitted window the planets' corrections are not extrapolated: their
 * harmonics nearly cancel inside the window and beat to many degrees outside
 * it (Uranus: 10 deg ten years out), so their value at the window's edge
 * fades smoothly to zero over a century, leaving the series alone.  The
 * Moon's (fade = false) stays bounded (17-46") and mostly a steady offset
 * from ELP, so it keeps its edge amplitudes with the harmonics running. */
void apply_pva(const corr::Series& s, double jd_tt, bool fade, double& lon, double& lon1,
               double& lon2, double& lat, double& lat1, double& lat2, double& r,
               double& r1, double& r2) {
    const double T = (jd_tt - J2000) / DAYS_PER_CENTURY;
    double o0[3], o1[3], o2[3];
    if (!fade) {
        double u = (2.0 * T - (s.tmin + s.tmax)) / (s.tmax - s.tmin);
        double du = 2.0 / ((s.tmax - s.tmin) * DAYS_PER_CENTURY);
        if (u < -1.0 || u > 1.0) {
            u = u < -1.0 ? -1.0 : 1.0;
            du = 0.0;
        }
        eval_pva(s, T, u, du, o0, o1, o2);
    } else if (T >= s.tmin && T <= s.tmax) {
        const double u = (2.0 * T - (s.tmin + s.tmax)) / (s.tmax - s.tmin);
        eval_pva(s, T, u, 2.0 / ((s.tmax - s.tmin) * DAYS_PER_CENTURY), o0, o1, o2);
    } else if (T > s.tmin - kFadeCenturies && T < s.tmax + kFadeCenturies) {
        const bool before = T < s.tmin;
        const double edge = before ? s.tmin : s.tmax;
        eval_pva(s, edge, before ? -1.0 : 1.0, 0.0, o0, o1, o2);
        /* g(x) = 1 - smoothstep(x), x = centuries beyond the edge / fade. */
        const double x = std::fabs(T - edge) / kFadeCenturies;
        const double g = 1.0 - x * x * (3.0 - 2.0 * x);
        const double dxdt = (before ? -1.0 : 1.0) / (kFadeCenturies * DAYS_PER_CENTURY);
        const double g1 = -6.0 * x * (1.0 - x) * dxdt, g2 = -6.0 * (1.0 - 2.0 * x) * dxdt * dxdt;
        for (int c = 0; c < 3; ++c) {
            o1[c] = o0[c] * g1;
            o2[c] = o0[c] * g2;
            o0[c] *= g;
        }
    } else {
        return;
    }
    lon += o0[0];
    lon1 += o1[0];
    lon2 += o2[0];
    lat += o0[1];
    lat1 += o1[1];
    lat2 += o2[1];
    r += o0[2];
    r1 += o1[2];
    r2 += o2[2];
}

}  // namespace

void apply_correction(int planet, double jd_tt, double& lon, double& lat,
                      double& r) {
    double z = 0.0;
    apply_correction_pva(planet, jd_tt, lon, z, z, lat, z, z, r, z, z);
}

void apply_correction_pva(int planet, double jd_tt, double& lon, double& lon1,
                          double& lon2, double& lat, double& lat1, double& lat2,
                          double& r, double& r1, double& r2) {
    if (planet >= 0 && planet < 8 && data().corr_ok[planet])
        apply_pva(data().corr[planet], jd_tt, true, lon, lon1, lon2, lat, lat1, lat2,
                  r, r1, r2);
}

void apply_moon_correction(double jd_tt, double& lon, double& lat, double& r) {
    double z = 0.0;
    apply_moon_correction_pva(jd_tt, lon, z, z, lat, z, z, r, z, z);
}

void apply_moon_correction_pva(double jd_tt, double& lon, double& lon1,
                               double& lon2, double& lat, double& lat1,
                               double& lat2, double& r, double& r1, double& r2) {
    if (data().corr_ok[10])
        apply_pva(data().corr[10], jd_tt, false, lon, lon1, lon2, lat, lat1, lat2, r,
                  r1, r2);
}

}  // namespace eph
