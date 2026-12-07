#include "internal.h"

#include "data.h"

namespace eph {

namespace {

/* Analytical 0th, 1st and 2nd time derivatives (per day) of the DE440
 * correction.  The amplitudes are clamped to the fitted window; outside it
 * du/dt = 0 while the harmonics keep running. */
void apply_pva(const corr::Series& s, double jd_tt, double& lon, double& lon1,
               double& lon2, double& lat, double& lat1, double& lat2, double& r,
               double& r1, double& r2) {
    const double T = (jd_tt - J2000) / DAYS_PER_CENTURY;
    double u = (2.0 * T - (s.tmin + s.tmax)) / (s.tmax - s.tmin);
    double du = 2.0 / ((s.tmax - s.tmin) * DAYS_PER_CENTURY);
    if (u < -1.0) {
        u = -1.0;
        du = 0.0;
    } else if (u > 1.0) {
        u = 1.0;
        du = 0.0;
    }
    const double du2 = du * du;
    double o0[3], o1[3], o2[3];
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
        apply_pva(data().corr[planet], jd_tt, lon, lon1, lon2, lat, lat1, lat2,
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
        apply_pva(data().corr[10], jd_tt, lon, lon1, lon2, lat, lat1, lat2, r,
                  r1, r2);
}

}  // namespace eph
