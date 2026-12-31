#include "internal.h"

#include "../include/ephemeris/ephemeris.h"

/* Event searches: longitude crossings (returns, ingresses), node passages
 * and stations.  Each steps through time until a quantity changes sign,
 * then refines the bracket by false position (Illinois variant). */

namespace {

/* Step (days) short enough that no two sign changes fit in one, even
 * around a planet's station. */
double search_step(int body) {
    switch (body) {
        case EPH_MOON: return 0.5;
        case EPH_TRUE_NODE: return 0.25;
        case EPH_OSCU_LILITH: return 0.1;
        case EPH_MEAN_NODE:
        case EPH_MEAN_LILITH: return 5.0;
        default: return 1.0;
    }
}

/* Upper bounds (degrees/day, with margin) on how fast the apparent
 * geocentric longitude can change: far from a target, the search may step
 * as far as the body could possibly move. */
double max_longitude_rate(int body) {
    double h, g, radius, q;
    if (eph::is_minor(body) && eph::minor_info(body, h, g, radius, q)) {
        /* From the closest approach to the Earth: up to ~40 km/s over a
         * distance of at least q - 1 AU (near-Earth objects: 0.02 AU). */
        const double near = std::fmax(q - 1.0, 0.02);
        return std::fmin(0.023 / near / eph::DEG, 120.0);
    }
    switch (body) {
        case EPH_SUN: return 1.1;
        case EPH_MOON: return 16.0;
        case EPH_MERCURY: return 2.5;
        case EPH_VENUS: return 1.4;
        case EPH_MARS: return 0.9;
        case EPH_JUPITER: return 0.3;
        case EPH_SATURN: return 0.15;
        case EPH_URANUS: return 0.08;
        case EPH_NEPTUNE:
        case EPH_PLUTO: return 0.05;
        case EPH_CHIRON: return 0.2;
        case EPH_MEAN_NODE: return 0.06;
        case EPH_TRUE_NODE: return 0.6;
        case EPH_MEAN_LILITH: return 0.15;
        case EPH_OSCU_LILITH: return 20.0;
        case EPH_CUPIDO: case EPH_HADES: case EPH_ZEUS: case EPH_KRONOS:
        case EPH_APOLLON: case EPH_ADMETOS: case EPH_VULKANUS: case EPH_POSEIDON:
            return 0.03; /* the Earth's parallax dominates */
        default: return 2.0; /* asteroids */
    }
}

/* The same for the heliocentric longitude. */
double max_heliocentric_rate(int body) {
    double h, g, radius, q;
    if (eph::is_minor(body) && eph::minor_info(body, h, g, radius, q))
        /* At perihelion: ~ sqrt(2 GM / q) / q (radians/day). */
        return std::fmin(0.0243 / (q * std::sqrt(q)) / eph::DEG, 30.0);
    switch (body) {
        case EPH_MERCURY: return 6.5;
        case EPH_VENUS: return 1.7;
        case EPH_MARS: return 0.7;
        case EPH_JUPITER: return 0.1;
        case EPH_SATURN: return 0.04;
        case EPH_URANUS: return 0.015;
        case EPH_NEPTUNE:
        case EPH_PLUTO: return 0.01;
        case EPH_CHIRON: return 0.05;
        case EPH_CUPIDO: case EPH_HADES: case EPH_ZEUS: case EPH_KRONOS:
        case EPH_APOLLON: case EPH_ADMETOS: case EPH_VULKANUS: case EPH_POSEIDON:
            return 0.001;
        default: return 0.5; /* asteroids */
    }
}

/* Signed angle a - b in (-pi, pi]. */
double wrap(double a) { return eph::normalize(a + eph::PI) - eph::PI; }

/* First zero of f after (direction +1) or before (-1) jd within max_days.
 * Non-template implementation avoids duplicating the solver per caller. */
bool find_zero_fn(bool (*f)(double, double&, void*), void* ctx, double jd,
                  int direction, double max_days, double step, double max_rate,
                  bool angular, double& found) {
    if (direction != 1 && direction != -1) return false;
    if (!(max_days > 0.0)) return false;
    double t0 = jd, v0;
    if (!f(t0, v0, ctx)) return false;
    /* A zero exactly at the start does not count. */
    if (v0 == 0.0) {
        t0 = jd + direction * 1e-6;
        if (!f(t0, v0, ctx)) return false;
    }
    for (double s = 0.0;;) {
        s += max_rate > 0.0 ? std::fmax(step, std::fabs(v0) / max_rate) : step;
        const double t1 = jd + direction * std::fmin(s, max_days);
        double v1;
        if (!f(t1, v1, ctx)) return false;
        const bool sign_change = (v0 < 0.0) != (v1 < 0.0) || v1 == 0.0;
        if (sign_change && !(angular && std::fabs(v1 - v0) > eph::PI)) {
            /* Refine [t0, t1] (false position, Illinois). */
            double a = t0, fa = v0, b = t1, fb = v1;
            int side = 0;
            for (int i = 0; i < 100 && std::fabs(b - a) > 1e-9; ++i) {
                const double c = (fa * b - fb * a) / (fa - fb);
                double fc;
                if (!f(c, fc, ctx)) return false;
                if (fc == 0.0) {
                    a = b = c;
                    break;
                }
                if ((fc < 0.0) == (fb < 0.0)) {
                    b = c;
                    fb = fc;
                    if (side == -1) fa /= 2;
                    side = -1;
                } else {
                    a = c;
                    fa = fc;
                    if (side == 1) fb /= 2;
                    side = 1;
                }
            }
            found = (a + b) / 2;
            return true;
        }
        if (s >= max_days) return false;
        t0 = t1;
        v0 = v1;
    }
}

template <typename F>
bool find_zero(F f, double jd, int direction, double max_days, double step,
               double max_rate, bool angular, double& found) {
    auto thunk = [](double t, double& v, void* p) -> bool {
        return (*static_cast<F*>(p))(t, v);
    };
    return find_zero_fn(thunk, &f, jd, direction, max_days, step, max_rate,
                        angular, found);
}

/* The sidereal crossings: the ayanamsa is evaluated at each trial time,
 * so one root finding gives the exact moment.  ayan(t) is NaN when it
 * cannot be evaluated (a star-based system without the stars).  The ayanamsa
 * is counted from the mean equinox: apparent longitudes carry the nutation,
 * which is removed; heliocentric ones are free of it. */
template <typename A>
int sidereal_crossing(int body, double longitude, bool helio, A ayan, double jd_tt,
                      int direction, double max_days, double* jd_out) {
    if (!jd_out) return -1;
    auto f = [&](double t, double& v) {
        double lon, dpsi = 0.0;
        if (helio) {
            if (eph_heliocentric_tt(body, t, &lon, nullptr, nullptr) != 0) return false;
        } else {
            double lat, dist, deps;
            if (!eph::position_apparent_nospeed_tt(body, t, lon, lat, dist))
                return false;
            eph::nutation(t, dpsi, deps);
        }
        const double a = ayan(t);
        if (std::isnan(a)) return false;
        v = wrap(lon - dpsi - a - longitude);
        return true;
    };
    /* The ayanamsa moves ~1.4e-4 deg/day: the rate bounds still hold. */
    const double rate = helio ? max_heliocentric_rate(body) : max_longitude_rate(body);
    return find_zero(f, jd_tt, direction, max_days, helio ? 1.0 : search_step(body),
                     rate * eph::DEG, true, *jd_out)
               ? 0
               : -1;
}

}  // namespace

extern "C" {

int eph_longitude_crossing(int body, double longitude, double jd_tt,
                           int direction, double max_days, double* jd_out) {
    if (!jd_out) return -1;
    auto f = [&](double t, double& v) {
        double lon, lat, dist;
        if (!eph::position_apparent_nospeed_tt(body, t, lon, lat, dist))
            return false;
        v = wrap(lon - longitude);
        return true;
    };
    return find_zero(f, jd_tt, direction, max_days, search_step(body),
                     max_longitude_rate(body) * eph::DEG, true, *jd_out)
               ? 0
               : -1;
}

int eph_longitude_crossing_ut(int body, double longitude, double jd_ut,
                              int direction, double max_days, double* jd_out) {
    if (!jd_out) return -1;
    double tt;
    if (eph_longitude_crossing(body, longitude, eph_ut_to_tt(jd_ut),
                               direction, max_days, &tt) != 0)
        return -1;
    *jd_out = eph_tt_to_ut(tt);
    return 0;
}

int eph_heliocentric_crossing(int body, double longitude, double jd_tt,
                              int direction, double max_days, double* jd_out) {
    if (!jd_out) return -1;
    auto f = [&](double t, double& v) {
        double lon;
        if (eph_heliocentric_tt(body, t, &lon, nullptr, nullptr) != 0) return false;
        v = wrap(lon - longitude);
        return true;
    };
    return find_zero(f, jd_tt, direction, max_days, 1.0,
                     max_heliocentric_rate(body) * eph::DEG, true, *jd_out)
               ? 0
               : -1;
}

int eph_longitude_crossing_sidereal(int body, double longitude,
                                    int system, double jd_tt,
                                    int direction, double max_days, double* jd_out) {
    return sidereal_crossing(body, longitude, false,
                             [system](double t) { return eph_ayanamsa(system, t); }, jd_tt,
                             direction, max_days, jd_out);
}

int eph_longitude_crossing_sidereal_custom(int body, double longitude,
                                           double jd_t0, double value_t0, double jd_tt,
                                           int direction, double max_days, double* jd_out) {
    return sidereal_crossing(
        body, longitude, false,
        [=](double t) { return eph_ayanamsa_custom(jd_t0, value_t0, t); }, jd_tt, direction,
        max_days, jd_out);
}

int eph_heliocentric_crossing_sidereal(int body, double longitude,
                                       int system, double jd_tt,
                                       int direction, double max_days, double* jd_out) {
    return sidereal_crossing(body, longitude, true,
                             [system](double t) { return eph_ayanamsa(system, t); }, jd_tt,
                             direction, max_days, jd_out);
}

int eph_heliocentric_crossing_sidereal_custom(int body, double longitude,
                                              double jd_t0, double value_t0, double jd_tt,
                                              int direction, double max_days,
                                              double* jd_out) {
    return sidereal_crossing(
        body, longitude, true,
        [=](double t) { return eph_ayanamsa_custom(jd_t0, value_t0, t); }, jd_tt, direction,
        max_days, jd_out);
}

int eph_node_crossing(int body, double jd_tt, int direction,
                      double max_days, double* jd_out, double* longitude) {
    if (!jd_out) return -1;
    auto f = [&](double t, double& v) {
        double lon, lat, dist;
        if (!eph::position_apparent_nospeed_tt(body, t, lon, lat, dist))
            return false;
        v = lat;
        return true;
    };
    /* Latitude rates: the Moon ~1.2 deg/day, the bodies far less. */
    const double rate = (body == EPH_MOON ? 1.5 : 1.0) * eph::DEG;
    if (!find_zero(f, jd_tt, direction, max_days, search_step(body), rate, false,
                   *jd_out))
        return -1;
    eph_position p;
    if (eph_position_apparent_tt(body, *jd_out, &p) != 0) return -1;
    if (longitude) *longitude = p.longitude;
    /* 1: ascending node (latitude increasing), 2: descending. */
    return p.latitude_speed >= 0.0 ? 1 : 2;
}

int eph_station(int body, double jd_tt, int direction, double max_days,
                double* jd_out) {
    if (!jd_out) return -1;
    auto f = [&](double t, double& v) {
        eph_position p;
        if (eph_position_apparent_tt(body, t, &p) != 0) return false;
        v = p.longitude_speed;
        return true;
    };
    if (!find_zero(f, jd_tt, direction, max_days, search_step(body), 0.0, false,
                   *jd_out))
        return -1;
    /* 1: turns retrograde, 2: turns direct. */
    eph_position after;
    if (eph_position_apparent_tt(body, *jd_out + 0.01, &after) != 0) return -1;
    return after.longitude_speed < 0.0 ? 1 : 2;
}

/* The UT forms: UT in, and the event found back in UT. */
#define EPH_UT_SEARCH(call)                       \
    if (!jd_out) return -1;                       \
    const double jd_tt = eph_ut_to_tt(jd_ut);     \
    double tt;                                    \
    const int rc = call;                          \
    if (rc >= 0) *jd_out = eph_tt_to_ut(tt);      \
    return rc

int eph_heliocentric_crossing_ut(int body, double longitude, double jd_ut,
                                 int direction, double max_days, double* jd_out) {
    EPH_UT_SEARCH(eph_heliocentric_crossing(body, longitude, jd_tt, direction, max_days, &tt));
}

int eph_longitude_crossing_sidereal_ut(int body, double longitude,
                                       int system, double jd_ut,
                                       int direction, double max_days, double* jd_out) {
    EPH_UT_SEARCH(eph_longitude_crossing_sidereal(body, longitude, system, jd_tt, direction,
                                                  max_days, &tt));
}

int eph_longitude_crossing_sidereal_custom_ut(int body, double longitude,
                                              double jd_t0, double value_t0, double jd_ut,
                                              int direction, double max_days,
                                              double* jd_out) {
    EPH_UT_SEARCH(eph_longitude_crossing_sidereal_custom(body, longitude, jd_t0, value_t0, jd_tt,
                                                         direction, max_days, &tt));
}

int eph_heliocentric_crossing_sidereal_ut(int body, double longitude,
                                          int system, double jd_ut,
                                          int direction, double max_days, double* jd_out) {
    EPH_UT_SEARCH(eph_heliocentric_crossing_sidereal(body, longitude, system, jd_tt, direction,
                                                     max_days, &tt));
}

int eph_heliocentric_crossing_sidereal_custom_ut(int body, double longitude,
                                                 double jd_t0, double value_t0, double jd_ut,
                                                 int direction, double max_days,
                                                 double* jd_out) {
    EPH_UT_SEARCH(eph_heliocentric_crossing_sidereal_custom(body, longitude, jd_t0, value_t0,
                                                            jd_tt, direction, max_days, &tt));
}

int eph_node_crossing_ut(int body, double jd_ut, int direction,
                         double max_days, double* jd_out, double* longitude) {
    EPH_UT_SEARCH(eph_node_crossing(body, jd_tt, direction, max_days, &tt, longitude));
}

int eph_station_ut(int body, double jd_ut, int direction, double max_days,
                   double* jd_out) {
    EPH_UT_SEARCH(eph_station(body, jd_tt, direction, max_days, &tt));
}

#undef EPH_UT_SEARCH

}  // extern "C"
