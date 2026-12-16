#include "internal.h"

#include <cmath>

#include "../include/ephemeris/ephemeris.h"

/*
 * Atmospheric refraction, horizontal coordinates (azimuth/altitude), and
 * rise/set/transit calculations for Solar System bodies and fixed stars.
 */

namespace {

constexpr double kSunRadiusKm = 695700.0;
constexpr double kMoonRadiusKm = 1737.4;

double year_of(double jd) { return 2000.0 + (jd - eph::J2000) / 365.25; }

/* Wrap angle to [-pi, +pi). */
double wrap_pm_pi(double x) {
    return eph::normalize(x + eph::PI) - eph::PI;
}

/* Saemundsson (1986) refraction in arcminutes at altitude h_deg >= -1.5,
 * shifted by +0.0019279' so R(90 deg) = 0 identically. */
double saemundsson_arcmin(double h_deg, double pressure_hpa, double temp_c) {
    const double P = (pressure_hpa > 0.0) ? pressure_hpa : 1013.25;
    const double T = (temp_c > -200.0) ? temp_c : 10.0;
    const double arg = (h_deg + 10.3 / (h_deg + 5.11)) * eph::DEG;
    const double r = (1.02 / std::tan(arg) + 0.0019279) * (P / 1010.0) *
                     (283.0 / (273.0 + T));
    return r > 0.0 ? r : 0.0;
}

double body_semidiameter(eph_body body, double dist_au) {
    if (dist_au <= 0.0) return 0.0;
    double r_km = 0.0;
    if (body == EPH_SUN) r_km = kSunRadiusKm;
    else if (body == EPH_MOON) r_km = kMoonRadiusKm;
    else return 0.0;
    const double ratio = r_km / (dist_au * eph::AU_KM);
    return (ratio < 1.0) ? std::asin(ratio) : 0.0;
}

/* Illinois (modified regula falsi) root finder on [a, b] where f(a), f(b)
 * have opposite signs. */
template <typename F>
bool refine_root(F&& f, double a, double fa, double b, double fb, double& out) {
    int side = 0;
    for (int i = 0; i < 80 && std::fabs(b - a) > 1e-7; ++i) {
        const double denom = fa - fb;
        const double c = (denom != 0.0) ? (fa * b - fb * a) / denom
                                        : 0.5 * (a + b);
        double fc;
        if (!f(c, fc)) return false;
        if (fc == 0.0) {
            out = c;
            return true;
        }
        if ((fc < 0.0) == (fb < 0.0)) {
            b = c;
            fb = fc;
            if (side == -1) fa *= 0.5;
            side = -1;
        } else {
            a = c;
            fa = fc;
            if (side == 1) fb *= 0.5;
            side = 1;
        }
    }
    out = 0.5 * (a + b);
    return true;
}

/* Scan forward from jd_ut for a rise/set/transit event using callback
 * eval_eq(t_ut, ra, dec, dist_au, semidiam). */
template <typename EvalEq>
int solve_rise_set(EvalEq&& eval_eq, eph_rise_event event, double jd_ut,
                   const eph_observer* observer, int flags, double horizon_alt,
                   double pressure_hpa, double temp_c, double span_days,
                   double* jd_out) {
    if (!observer || !jd_out) return -1;
    if (!(observer->latitude >= -eph::PI / 2.0 && observer->latitude <= eph::PI / 2.0) ||
        !std::isfinite(observer->longitude) || !std::isfinite(jd_ut))
        return -1;
    if (event < EPH_RISE || event > EPH_LOWER_TRANSIT) return -1;

    const bool transit =
        (event == EPH_UPPER_TRANSIT || event == EPH_LOWER_TRANSIT);
    const bool rising = (event == EPH_RISE);
    const bool no_ref = (flags & EPH_RISE_NO_REFRACTION) != 0;
    const int disc_mode = flags & 3;

    auto eval_f = [&](double t, double& val) -> bool {
        double ra, dec, dist, sd;
        if (!eval_eq(t, ra, dec, dist, sd)) return false;
        if (transit) {
            const double lst = eph_sidereal_time(t) + observer->longitude;
            const double shift = (event == EPH_LOWER_TRANSIT) ? eph::PI : 0.0;
            val = wrap_pm_pi(lst - ra + shift);
            return true;
        }
        double az, alt;
        eph_equatorial_to_horizontal(ra, dec, t, observer, &az, &alt);
        if (disc_mode == EPH_RISE_DISC_UPPER) alt += sd;
        else if (disc_mode == EPH_RISE_DISC_LOWER) alt -= sd;
        if (!no_ref) alt += eph_refraction(alt, pressure_hpa, temp_c);
        val = alt - horizon_alt;
        return true;
    };

    const double step = 1.0 / 24.0; /* 1 hour */
    const int nsteps = (int)std::ceil(span_days / step);
    double t0 = jd_ut;
    double f0;
    if (!eval_f(t0, f0)) return -1;

    auto match = [&](double fa, double fb) -> bool {
        if (transit) {
            /* Upward zero crossing of wrapped hour angle (avoid +/-pi jump). */
            return fa <= 0.0 && fb > 0.0 && (fb - fa) < eph::PI;
        }
        return rising ? (fa <= 0.0 && fb > 0.0) : (fa >= 0.0 && fb < 0.0);
    };

    for (int i = 0; i < nsteps; ++i) {
        const double t1 = jd_ut + (i + 1) * step;
        double f1;
        if (!eval_f(t1, f1)) return -1;
        if (match(f0, f1)) {
            return refine_root(eval_f, t0, f0, t1, f1, *jd_out) ? 0 : -1;
        }
        /* Near-horizon grazing check (e.g. polar summer/winter): subdivide
         * 1-hour step into 6x 10-minute sub-steps when close to 0. */
        if (!transit && (std::fabs(f0) < 0.025 || std::fabs(f1) < 0.025)) {
            double sa = t0, sfa = f0;
            for (int k = 1; k <= 6; ++k) {
                const double sb = t0 + (t1 - t0) * (k / 6.0);
                double sfb;
                if (!eval_f(sb, sfb)) return -1;
                if (match(sfa, sfb)) {
                    return refine_root(eval_f, sa, sfa, sb, sfb, *jd_out) ? 0
                                                                          : -1;
                }
                sa = sb;
                sfa = sfb;
            }
        }
        t0 = t1;
        f0 = f1;
    }
    return 1; /* no event in search window (circumpolar / never rises) */
}

}  // namespace

extern "C" {

double eph_refraction(double true_altitude, double pressure_hpa, double temp_c) {
    const double h_deg = true_altitude / eph::DEG;
    if (h_deg <= -5.0) return 0.0;
    if (h_deg >= -1.5) {
        return saemundsson_arcmin(h_deg, pressure_hpa, temp_c) * (eph::DEG / 60.0);
    }
    /* Smooth linear taper from -1.5 deg to -5.0 deg: avoids the pole at -5.11
     * while keeping (h + R(h)) strictly increasing everywhere. */
    const double r_edge = saemundsson_arcmin(-1.5, pressure_hpa, temp_c);
    const double frac = (h_deg + 5.0) / 3.5;
    return r_edge * frac * (eph::DEG / 60.0);
}

void eph_equatorial_to_horizontal(double ra, double dec, double jd_ut,
                                  const eph_observer* observer,
                                  double* azimuth, double* altitude) {
    if (!observer) return;
    const double lst = eph_sidereal_time(jd_ut) + observer->longitude;
    const double H = lst - ra;
    const double sH = std::sin(H), cH = std::cos(H);
    const double sd = std::sin(dec), cd = std::cos(dec);
    const double sp = std::sin(observer->latitude);
    const double cp = std::cos(observer->latitude);
    const double sin_alt = sp * sd + cp * cd * cH;
    if (altitude) {
        *altitude = std::asin(std::fmax(-1.0, std::fmin(1.0, sin_alt)));
    }
    if (azimuth) {
        const double east = -cd * sH;
        const double north = sd * cp - cd * sp * cH;
        *azimuth = eph::normalize(std::atan2(east, north));
    }
}

int eph_horizontal_tt(eph_body body, double jd_tt, double jd_ut,
                      const eph_observer* observer, double pressure_hpa,
                      double temp_c, eph_horizontal* out) {
    if (!observer || !out) return -1;
    double ra, dec, dist;
    if (!eph::topocentric_equatorial_nospeed(body, jd_tt, jd_ut,
                                             observer->longitude,
                                             observer->latitude,
                                             observer->elevation,
                                             ra, dec, dist))
        return -1;
    eph_equatorial_to_horizontal(ra, dec, jd_ut, observer, &out->azimuth,
                                 &out->altitude);
    out->apparent_altitude =
        out->altitude + eph_refraction(out->altitude, pressure_hpa, temp_c);
    return 0;
}

int eph_horizontal_ut(eph_body body, double jd_ut, double year,
                      const eph_observer* observer, double pressure_hpa,
                      double temp_c, eph_horizontal* out) {
    return eph_horizontal_tt(body, eph_ut_to_tt(jd_ut, year), jd_ut, observer,
                             pressure_hpa, temp_c, out);
}

int eph_star_horizontal_ut(int star_index, double jd_ut, double year,
                           const eph_observer* observer, double pressure_hpa,
                           double temp_c, eph_horizontal* out) {
    if (!observer || !out) return -1;
    const double jd_tt = eph_ut_to_tt(jd_ut, year);
    eph_position pos;
    if (eph_star_position_apparent_tt(star_index, jd_tt, &pos) != 0) return -1;
    double ra, dec;
    eph_ecliptic_to_equatorial(pos.longitude, pos.latitude, jd_tt, &ra, &dec);
    eph_equatorial_to_horizontal(ra, dec, jd_ut, observer, &out->azimuth,
                                 &out->altitude);
    out->apparent_altitude =
        out->altitude + eph_refraction(out->altitude, pressure_hpa, temp_c);
    return 0;
}

int eph_rise_set_ut(eph_body body, eph_rise_event event, double jd_ut,
                    const eph_observer* observer, int flags,
                    double horizon_alt, double pressure_hpa, double temp_c,
                    double* jd_out) {
    auto eval = [&](double t_ut, double& ra, double& dec, double& dist,
                    double& sd) -> bool {
        const double t_tt = eph_ut_to_tt(t_ut, year_of(t_ut));
        if (!eph::topocentric_equatorial_nospeed(body, t_tt, t_ut,
                                                 observer->longitude,
                                                 observer->latitude,
                                                 observer->elevation,
                                                 ra, dec, dist))
            return false;
        sd = body_semidiameter(body, dist);
        return true;
    };
    const double span = (body == EPH_MOON) ? 1.5 : 1.25;
    return solve_rise_set(eval, event, jd_ut, observer, flags, horizon_alt,
                          pressure_hpa, temp_c, span, jd_out);
}

int eph_star_rise_set_ut(int star_index, eph_rise_event event, double jd_ut,
                         const eph_observer* observer, int flags,
                         double horizon_alt, double pressure_hpa, double temp_c,
                         double* jd_out) {
    /* A star's apparent RA/Dec changes by < 0.05" over a day: compute once at
     * the midpoint of the search window. */
    const double jd_tt = eph_ut_to_tt(jd_ut + 0.5, year_of(jd_ut + 0.5));
    eph_position pos;
    if (eph_star_position_apparent_tt(star_index, jd_tt, &pos) != 0) return -1;
    double s_ra, s_dec;
    eph_ecliptic_to_equatorial(pos.longitude, pos.latitude, jd_tt, &s_ra,
                               &s_dec);
    auto eval = [&](double /*t_ut*/, double& ra, double& dec, double& dist,
                    double& sd) -> bool {
        ra = s_ra;
        dec = s_dec;
        dist = 0.0;
        sd = 0.0;
        return true;
    };
    return solve_rise_set(eval, event, jd_ut, observer, flags, horizon_alt,
                          pressure_hpa, temp_c, 1.1, jd_out);
}

}  // extern "C"
