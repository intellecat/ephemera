#include "internal.h"

#include "../include/ephemeris/ephemeris.h"
#include "data.h"

namespace eph {

/* Body states computed by this thread (for the tests' work budgets). */
uint64_t& work_counter() {
    thread_local uint64_t n = 0;
    return n;
}
namespace {

bool planet_heliocentric(int planet, double jd, Vec3& out) {
    double l, b, r;
    if (!vsop87_heliocentric(planet, jd, l, b, r)) return false;
    out = spherical_to_cartesian(l, b, r);
    return true;
}

bool state(int body, double jd, bool table, State& s);

bool body_heliocentric(int body, double jd, Vec3& out, double anchor) {
    /* A loaded DE440/DE441 table covering the date gives the planets and
     * Pluto, as for the geocentric positions; the series are the fallback
     * (and away from 1550-2650 they are not corrected to DE440). */
    if (body >= EPH_MERCURY && body <= EPH_PLUTO && tables_loaded() && compressed_covers(jd)) {
        State s;
        if (state(body, jd, true, s)) {
            out = s.p;
            return true;
        }
    }
    if (body == EPH_PLUTO) {
        double l, b, r;
        if (!pluto_heliocentric_j2000(jd, anchor, l, b, r)) return false;
        out = precess_j2000_to_date_vec(jd, spherical_to_cartesian(l, b, r));
        return true;
    }
    if (body >= EPH_CERES && body <= EPH_CHIRON) {
        Vec3 v;
        if (!asteroid_heliocentric((int)body - EPH_CERES, jd, anchor, v))
            return false;
        out = precess_j2000_to_date_vec(jd, v);
        return true;
    }
    if (is_minor(body)) {
        Vec3 v;
        if (!minor_heliocentric(body, jd, v)) return false;
        out = precess_j2000_to_date_vec(jd, v);
        return true;
    }
    return planet_heliocentric(static_cast<int>(body), jd, out);
}

Vec3 normalize_vec(const Vec3& v) {
    const double n = length(v);
    return (n > 0.0) ? Vec3{v.x / n, v.y / n, v.z / n} : v;
}

Vec3 add(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }

Vec3 scale(const Vec3& v, double k) { return {v.x * k, v.y * k, v.z * k}; }

double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

double angle_diff(double a, double b) { return normalize(a - b + PI) - PI; }

/* Analytical state (position, velocity, acceleration) in IAU-1976 ecliptic
 * of date from the series/Chebyshev fits. */
bool source_state(int body, double jd, State& s) {
    if (body == EPH_SUN) {
        s = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
        return true;
    }
    if (body == EPH_MOON) return moon_state(jd, s);
    if (body == EPH_PLUTO) {
        State j;
        if (!pluto_heliocentric_j2000_state(jd, j)) return false;
        precess_j2000_to_date_state(jd, j, s);
        return true;
    }
    if (body >= EPH_CERES && body <= EPH_CHIRON) {
        State j;
        if (!asteroid_heliocentric_state((int)body - EPH_CERES, jd, j))
            return false;
        precess_j2000_to_date_state(jd, j, s);
        return true;
    }
    if (is_minor(body)) {
        State j;
        if (!minor_heliocentric_state(body, jd, j)) return false;
        precess_j2000_to_date_state(jd, j, s);
        return true;
    }
    return vsop87_heliocentric_state(static_cast<int>(body), jd, s);
}

/* Analytical state of the truncated base series under a DE440 table. */
bool base_state(int body, double jd, State& s) {
    if (body == EPH_MOON) {
        State j;
        if (!elp_base_j2000_state(jd, j)) return false;
        precess_j2000_to_date_state(jd, j, s);
        return true;
    }
    return vsop87_base_state(static_cast<int>(body), jd, s);
}

/* Moon/Earth mass ratio + 1 (DE440). */
constexpr double kEarthMoonRatio1 = 82.3005682214972154;

bool state(int body, double jd, bool table, State& s);

/* The Earth and the Moon are needed for every body at the same instant;
 * keep the last ones (per thread, keyed on the loaded data). */
struct Cache {
    double jd = -1.0;
    int generation = -1;
    bool table = false;
    State s;
};
thread_local Cache g_earth, g_moon;

bool cached_state(int body, double jd, bool table, State& s) {
    Cache& c = (body == EPH_EARTH) ? g_earth : g_moon;
    const int gen = data_generation();
    if (c.jd == jd && c.generation == gen && c.table == table) {
        s = c.s;
        return true;
    }
    if (!state(body, jd, table, s)) return false;
    c.jd = jd;
    c.generation = gen;
    c.table = table;
    c.s = s;
    return true;
}

bool state(int body, double jd, bool table, State& s) {
    ++work_counter();
    if (table && body != EPH_SUN) {
        bool has_base;
        Vec3 p, v, a;
        if (!compressed_residual((int)body, jd, p, v, a, has_base))
            return false;
        s = {p, v, a};
        if (has_base) {
            State b;
            if (!base_state(body, jd, b)) return false;
            s = {add(s.p, b.p), add(s.v, b.v), add(s.a, b.a)};
        }
        if (body == EPH_EARTH) {
            /* The table holds the Earth-Moon barycentre. */
            State m;
            if (!cached_state(EPH_MOON, jd, true, m)) return false;
            const double k = 1.0 / kEarthMoonRatio1;
            s = {s.p - scale(m.p, k), s.v - scale(m.v, k), s.a - scale(m.a, k)};
        }
        return true;
    }
    return source_state(body, jd, s);
}

/* Position and velocity at jd - tau from the expansion about jd; the
 * neglected third-order term is < 1e-10 AU for the light-times involved. */
void retard(const State& s, double tau, Vec3& p, Vec3& v) {
    p = add(s.p - scale(s.v, tau), scale(s.a, 0.5 * tau * tau));
    v = s.v - scale(s.a, tau);
}

/* General precession in longitude, IAU 1976, radians per day. */
constexpr double kPrecessionRate = 5029.0966 * ARCSEC / DAYS_PER_CENTURY;

/* Geometric geocentric position and velocity, optionally retarded for
 * light-time.  The Moon's source is already geocentric. */
void geocentric(int body, const State& b, const State& e,
                bool light_time, Vec3& g, Vec3& gv) {
    const bool geo = (body == EPH_MOON);
    const Vec3 e0 = geo ? Vec3{0.0, 0.0, 0.0} : e.p;
    const Vec3 e1 = geo ? Vec3{0.0, 0.0, 0.0} : e.v;
    Vec3 p = b.p, v = b.v;
    g = p - e0;
    if (light_time) {
        for (int i = 0; i < 3; ++i) {
            const double tau = length(g) / AU_PER_LIGHT_DAY;
            retard(b, tau, p, v);
            /* The retarded position is in the ecliptic of date t - tau;
             * precess it to the observer's date t (0.03" for Pluto). */
            const double ang = kPrecessionRate * tau;
            const double sn = std::sin(ang), cs = std::cos(ang);
            p = {cs * p.x - sn * p.y, sn * p.x + cs * p.y, p.z};
            v = {cs * v.x - sn * v.y, sn * v.x + cs * v.y, v.z};
            g = p - e0;
        }
        /* d(tau)/dt = u.(dg/dt)/c with dg/dt = v (1 - dtau/dt) - e1. */
        const Vec3 u = normalize_vec(g);
        const double tau_dot =
            dot(u, v - e1) / (AU_PER_LIGHT_DAY + dot(u, v));
        gv = scale(v, 1.0 - tau_dot) - e1;
    } else {
        gv = v - e1;
    }
}

enum class Kind { Geometric, Apparent };

/* Unit apparent/geometric direction in the IAU-1976 ecliptic of date. */
Vec3 reduce_vec(int body, bool apparent, const Vec3& g, const Vec3& e,
                const Vec3& ev) {
    const double gm_dist = length(g);
    Vec3 u = (gm_dist > 0.0) ? scale(g, 1.0 / gm_dist) : g;
    if (apparent) {
        if (body != EPH_SUN) {
            const double em = length(e);
            const Vec3 bvec = add(e, g);
            const double bm = length(bvec);
            if (em > 0.0 && bm > 0.0) {
                u = deflect_sun(u, scale(bvec, 1.0 / bm), scale(e, 1.0 / em),
                                em, gm_dist / bm);
            }
        }
        if (body != EPH_MOON)
            u = normalize_vec(add(u, scale(ev, 1.0 / AU_PER_LIGHT_DAY)));
    }
    return u;
}

/* Geocentric vector -> ecliptic longitude/latitude of date (IAU-2006). */
void reduce(int body, double jd, bool apparent, const Vec3& g,
            const Vec3& e, const Vec3& ev, double& lon, double& lat) {
    const Vec3 u = reduce_vec(body, apparent, g, e, ev);
    double r;
    cartesian_to_spherical(frame_1976_to_2006(jd, u), lon, lat, r);
    if (apparent) {
        double dpsi, deps;
        nutation(jd, dpsi, deps);
        lon = normalize(lon + dpsi);
    }
}

Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

/* Longitude and latitude, and their rates, of the direction u (rate ud),
 * both in the IAU-2006 ecliptic of date. */
void direction(const Vec3& u, const Vec3& ud, eph_position* out) {
    double r;
    cartesian_to_spherical(u, out->longitude, out->latitude, r);
    const double rho2 = u.x * u.x + u.y * u.y;
    out->longitude_speed = (u.x * ud.y - u.y * ud.x) / rho2;
    out->latitude_speed = (ud.z * rho2 - u.z * (u.x * ud.x + u.y * ud.y)) /
                          (r * r * std::sqrt(rho2));
    out->distance = 0.0;
    out->distance_speed = 0.0;
}

/*
 * Lunar nodes and apogee ("Black Moon Lilith"), geocentric, ecliptic of
 * date; apparent positions add nutation.
 */
bool moon_osculating_state(double jd, State& s) {
    const bool table = tables_loaded() && compressed_covers(jd);
    if (cached_state(EPH_MOON, jd, table, s)) return true;
    return table && cached_state(EPH_MOON, jd, false, s);
}

bool lunar_point(int body, double jd, bool apparent, bool need_speeds,
                 eph_position* out) {
    const double T = (jd - J2000) / DAYS_PER_CENTURY;
    if (body == EPH_MEAN_NODE || body == EPH_MEAN_LILITH) {
        const double node =
            (125.0445479 + T * (-1934.1362891 + T * (0.0020754 +
                                T * (1.0 / 467441.0 - T / 60616000.0)))) * DEG;
        const double node_rate =
            (-1934.1362891 + T * (2 * 0.0020754 + T * (3.0 / 467441.0 -
                                  T * 4.0 / 60616000.0))) * DEG / DAYS_PER_CENTURY;
        if (body == EPH_MEAN_NODE) {
            out->longitude = normalize(node);
            out->latitude = 0.0;
            out->longitude_speed = node_rate;
            out->latitude_speed = 0.0;
            out->distance = out->distance_speed = 0.0;
        } else {
            const double perigee =
                (83.3532465 + T * (4069.0137287 + T * (-0.0103200 +
                                   T * (-1.0 / 80053.0 + T / 18999000.0)))) * DEG;
            const double perigee_rate =
                (4069.0137287 + T * (-2 * 0.0103200 + T * (-3.0 / 80053.0 +
                                     T * 4.0 / 18999000.0))) * DEG / DAYS_PER_CENTURY;
            const double inc = 5.1453964 * DEG;
            const double w = perigee + PI - node, wd = perigee_rate - node_rate;
            const double sw = std::sin(w), cw = std::cos(w);
            const double si = std::sin(inc), ci = std::cos(inc);
            const double sn = std::sin(node), c = std::cos(node);
            const Vec3 q = {cw, sw * ci, sw * si};
            const Vec3 qd = {-sw * wd, cw * ci * wd, cw * si * wd};
            const Vec3 a = {c * q.x - sn * q.y, sn * q.x + c * q.y, q.z};
            const Vec3 ad = {c * qd.x - sn * qd.y - node_rate * a.y,
                             sn * qd.x + c * qd.y + node_rate * a.x, qd.z};
            double r;
            cartesian_to_spherical(a, out->longitude, out->latitude, r);
            out->longitude_speed = (a.x * ad.y - a.y * ad.x) / (a.x * a.x + a.y * a.y);
            out->latitude_speed = ad.z / std::cos(out->latitude);
            out->distance = out->distance_speed = 0.0;
        }
    } else {
        State m;
        if (!moon_osculating_state(jd, m)) return false;
        const Vec3 zv = {-m.v.y, m.v.x, 0.0};
        const Vec3 v = m.v - Vec3{-kPrecessionRate * m.p.y, kPrecessionRate * m.p.x, 0.0};
        const Vec3 acc = m.a - scale(zv, 2.0 * kPrecessionRate);
        m.v = v;
        m.a = acc;
        const Vec3 h0 = cross(m.p, m.v), hd0 = cross(m.p, m.a);
        if (body == EPH_TRUE_NODE) {
            const Vec3 h = frame_1976_to_2006(jd, h0);
            const Vec3 hd = frame_1976_to_2006(jd, hd0);
            direction({-h.y, h.x, 0.0}, {-hd.y, hd.x, 0.0}, out);
            out->latitude = out->latitude_speed = 0.0;
        } else {
            const double mu = 403503.235502 * 86400.0 * 86400.0 /
                              (AU_KM * AU_KM * AU_KM);
            const double r = length(m.p);
            const double rd = dot(m.p, m.v) / r;
            const Vec3 e = add(scale(cross(m.v, h0), 1.0 / mu), scale(m.p, -1.0 / r));
            const Vec3 ed = add(scale(add(cross(m.a, h0), cross(m.v, hd0)), 1.0 / mu),
                                add(scale(m.v, -1.0 / r), scale(m.p, rd / (r * r))));
            direction(frame_1976_to_2006(jd, scale(e, -1.0)),
                      frame_1976_to_2006(jd, scale(ed, -1.0)), out);
        }
        out->longitude_speed += kPrecessionRate;
    }
    if (apparent) {
        double dpsi, deps, dpsi_dot;
        nutation_with_rate(jd, dpsi, deps, dpsi_dot);
        out->longitude = normalize(out->longitude + dpsi);
        if (need_speeds) out->longitude_speed += dpsi_dot;
    }
    return true;
}

bool compute(int body, double jd_tt, Kind kind, bool need_speeds,
             eph_position* out) {
    if (body < 0 || (body >= EPH_BODY_COUNT && !is_minor(body)) ||
        body == EPH_EARTH)
        return false;
    if (body >= EPH_MEAN_NODE && body <= EPH_OSCU_LILITH)
        return lunar_point(body, jd_tt, kind == Kind::Apparent, need_speeds, out);
    if (is_uranian(body)) {
        const bool app = (kind == Kind::Apparent);
        if (!uranian_position(body, jd_tt, app, out->longitude, out->latitude,
                              out->distance))
            return false;
        if (!need_speeds) {
            out->longitude_speed = out->latitude_speed = out->distance_speed =
                0.0;
            return true;
        }
        double l1, b1, r1, l2, b2, r2;
        const double h = 0.5;
        if (!uranian_position(body, jd_tt - h, app, l1, b1, r1) ||
            !uranian_position(body, jd_tt + h, app, l2, b2, r2))
            return false;
        out->longitude_speed = angle_diff(l2, l1) / (2.0 * h);
        out->latitude_speed = (b2 - b1) / (2.0 * h);
        out->distance_speed = (r2 - r1) / (2.0 * h);
        return true;
    }
    const bool apparent = (kind == Kind::Apparent);
    const bool light_time = apparent && body != EPH_SUN;

    const bool table = tables_loaded() && compressed_covers(jd_tt);
    State e, b;
    if (!cached_state(EPH_EARTH, jd_tt, table, e) &&
        !(table && cached_state(EPH_EARTH, jd_tt, false, e)))
        return false;
    auto body_state = [&](bool t) {
        return body == EPH_MOON ? cached_state(body, jd_tt, t, b)
                                : state(body, jd_tt, t, b);
    };
    if (!body_state(table) && !(table && body_state(false))) return false;

    Vec3 g, gv;
    geocentric(body, b, e, light_time, g, gv);
    const Vec3 u0 = reduce_vec(body, apparent, g, e.p, e.v);
    out->distance = length(g);

    double dpsi = 0.0, deps = 0.0, dpsi_dot = 0.0;
    if (apparent) nutation_with_rate(jd_tt, dpsi, deps, dpsi_dot);

    if (!need_speeds) {
        double r;
        cartesian_to_spherical(frame_1976_to_2006(jd_tt, u0), out->longitude,
                               out->latitude, r);
        if (apparent) out->longitude = normalize(out->longitude + dpsi);
        out->longitude_speed = out->latitude_speed = out->distance_speed = 0.0;
        return true;
    }

    Mat3 R, Rd;
    frame_1976_to_2006_mats(jd_tt, R, Rd);
    const double d = 1e-3;
    const Vec3 u1 = reduce_vec(body, apparent, g - scale(gv, d),
                               e.p - scale(e.v, d), e.v - scale(e.a, d));
    const Vec3 u2 = reduce_vec(body, apparent, add(g, scale(gv, d)),
                               add(e.p, scale(e.v, d)), add(e.v, scale(e.a, d)));
    const Vec3 ud = scale(u2 - u1, 0.5 / d);
    const Vec3 v0 = mat_vec(R, u0);
    const Vec3 vd = add(mat_vec(R, ud), mat_vec(Rd, u0));
    double r;
    cartesian_to_spherical(v0, out->longitude, out->latitude, r);
    const double rho2 = v0.x * v0.x + v0.y * v0.y;
    if (rho2 > 0.0) {
        out->longitude_speed = (v0.x * vd.y - v0.y * vd.x) / rho2;
        out->latitude_speed =
            (vd.z * rho2 - v0.z * (v0.x * vd.x + v0.y * vd.y)) /
            (r * r * std::sqrt(rho2));
    } else {
        out->longitude_speed = out->latitude_speed = 0.0;
    }
    if (apparent) {
        out->longitude = normalize(out->longitude + dpsi);
        out->longitude_speed += dpsi_dot;
    }
    out->distance_speed = dot(normalize_vec(g), gv);
    return true;
}

/* Diurnal parallax: geocentric apparent RA/Dec -> topocentric. */
void topocentric_correct(double ra, double dec, double dist_au, double jd_ut,
                         const eph_observer* obs, double* ra2, double* dec2,
                         double* dist2) {
    const double phi = obs->latitude;
    const double u = std::atan(0.99664719 * std::tan(phi));
    const double su = std::sin(u), cu = std::cos(u);
    const double sp = std::sin(phi), cp = std::cos(phi);
    const double rs = 0.99664719 * su + obs->elevation / 6378140.0 * sp;
    const double rc = cu + obs->elevation / 6378140.0 * cp;
    const double sinpi = 6378.14 / (dist_au * AU_KM);
    const double theta = gast_degrees(jd_ut) * DEG + obs->longitude;
    const double H = theta - ra;
    const double sH = std::sin(H), cH = std::cos(H);
    const double sd = std::sin(dec), cd = std::cos(dec);
    const double sra = std::sin(ra), cra = std::cos(ra);
    const double sth = std::sin(theta), cth = std::cos(theta);
    const double da = std::atan2(-rc * sinpi * sH, cd - rc * sinpi * cH);
    *ra2 = ra + da;
    *dec2 = std::atan2((sd - rs * sinpi) * std::cos(da), cd - rc * sinpi * cH);

    const double re = 6378.14 / AU_KM;
    const double xo = rc * re * cth, yo = rc * re * sth, zo = rs * re;
    const double xb = dist_au * cd * cra;
    const double yb = dist_au * cd * sra;
    const double zb = dist_au * sd;
    const double dx = xb - xo, dy = yb - yo, dz = zb - zo;
    *dist2 = std::sqrt(dx * dx + dy * dy + dz * dz);
}

void topocentric_from_geocentric(double glon, double glat, double gdist,
                                 double jd_tt, double jd_ut,
                                 const eph_observer* obs, double* lon,
                                 double* lat, double* dist) {
    double ra, dec, ra2, dec2;
    ecliptic_to_equatorial(glon, glat, jd_tt, &ra, &dec);
    topocentric_correct(ra, dec, gdist, jd_ut, obs, &ra2, &dec2, dist);
    equatorial_to_ecliptic(ra2, dec2, jd_tt, lon, lat);
}

}  // namespace

bool earth_heliocentric_full_state(double jd_tt, State& e) {
    const bool table = tables_loaded() && compressed_covers(jd_tt);
    return cached_state(EPH_EARTH, jd_tt, table, e) ||
           (table && cached_state(EPH_EARTH, jd_tt, false, e));
}

bool earth_heliocentric_state(double jd_tt, Vec3& p, Vec3& v) {
    State e;
    if (!earth_heliocentric_full_state(jd_tt, e)) return false;
    p = e.p;
    v = e.v;
    return true;
}

/* Relativistic light deflection by the Sun for a body at finite or infinite
 * distance.  Outside the Sun's disc this is the exact general-relativistic
 * deflection; inside the disc (when the body lies behind the Sun) the
 * denominator is floored at its solar-limb value so the deflection fades
 * smoothly to zero at the Sun's centre instead of diverging. */
Vec3 deflect_sun(const Vec3& p, const Vec3& q, const Vec3& e_hat,
                 double earth_sun_au, double d_over_rb) {
    if (earth_sun_au <= 0.0) return p;
    const double q_dot_e = dot(q, e_hat);
    double denom;
    if (q_dot_e < 0.0) {
        /* 1 + q.e = |q x e|^2 / (1 - q.e): avoids cancellation near -1. */
        const Vec3 qxe = cross(q, e_hat);
        denom = dot(qxe, qxe) / (1.0 - q_dot_e);
        if (dot(e_hat, p) < 0.0) {
            /* Behind the Sun: floor denom at the Sun's limb (b = R_sun).
             * By the law of sines, sin(alpha_limb) = (d / r_b) * (R_sun / r_e). */
            constexpr double kSunRadiusAU = 695700.0 / 149597870.7;
            const double sin_limb = d_over_rb * (kSunRadiusAU / earth_sun_au);
            const double denom_limb = (sin_limb * sin_limb) / (1.0 - q_dot_e);
            if (denom < denom_limb) denom = denom_limb;
        }
    } else {
        denom = 1.0 + q_dot_e;
    }
    if (denom < 1e-12) return p;

    constexpr double gm = 1.32712440018e20; /* m^3/s^2 */
    constexpr double c = 2.99792458e8;      /* m/s     */
    constexpr double k2GMc2AU = 2.0 * gm / (c * c * 1.495978707e11);
    const double f = k2GMc2AU / (earth_sun_au * denom);
    const double pq = dot(p, q), ep = dot(e_hat, p);
    return normalize_vec(Vec3{p.x + f * (pq * e_hat.x - ep * q.x),
                              p.y + f * (pq * e_hat.y - ep * q.y),
                              p.z + f * (pq * e_hat.z - ep * q.z)});
}

void reduce_direction(double jd_tt, bool apparent, const Vec3& g, const Vec3& e,
                      const Vec3& ev, double& lon, double& lat) {
    reduce(EPH_MERCURY, jd_tt, apparent, g, e, ev, lon, lat);
}

Vec3 ecliptic_j2000_to_date(double jd_tt, const Vec3& v) {
    return precess_j2000_to_date_vec(jd_tt, v);
}

bool position_apparent_nospeed_tt(int body, double jd_tt, double& lon,
                                  double& lat, double& dist) {
    eph_position p;
    if (!compute(static_cast<int>(body), jd_tt, Kind::Apparent, false, &p))
        return false;
    lon = p.longitude;
    lat = p.latitude;
    dist = p.distance;
    return true;
}

bool position_geometric_nospeed_tt(int body, double jd_tt, double& lon,
                                   double& lat, double& dist) {
    eph_position p;
    if (!compute(static_cast<int>(body), jd_tt, Kind::Geometric, false, &p))
        return false;
    lon = p.longitude;
    lat = p.latitude;
    dist = p.distance;
    return true;
}

bool topocentric_equatorial_nospeed(int body, double jd_tt, double jd_ut,
                                    double lon_obs, double lat_obs,
                                    double elev_obs, double& ra, double& dec,
                                    double& dist_au) {
    double lon, lat, dist;
    if (!position_apparent_nospeed_tt(body, jd_tt, lon, lat, dist))
        return false;
    ecliptic_to_equatorial(lon, lat, jd_tt, &ra, &dec);
    if (body >= EPH_MEAN_NODE && body <= EPH_OSCU_LILITH) {
        dist_au = 0.0;
        return true;
    }
    if (dist <= 0.0) {
        dist_au = dist;
        return true;
    }
    const eph_observer obs = {lon_obs, lat_obs, elev_obs};
    double ra2, dec2, d2;
    topocentric_correct(ra, dec, dist, jd_ut, &obs, &ra2, &dec2, &d2);
    ra = normalize(ra2);
    dec = dec2;
    dist_au = d2;
    return true;
}

extern "C" {

int eph_position_tt(int body, double jd_tt, eph_position* out) {
    if (!out) return -1;
    return compute(body, jd_tt, Kind::Geometric, true, out) ? 0 : -1;
}

int eph_position_apparent_tt(int body, double jd_tt, eph_position* out) {
    if (!out) return -1;
    return compute(body, jd_tt, Kind::Apparent, true, out) ? 0 : -1;
}

int eph_position_ut(int body, double jd_ut,
                    eph_position* out) {
    return eph_position_tt(body, eph_ut_to_tt(jd_ut), out);
}

int eph_position_apparent_ut(int body, double jd_ut,
                             eph_position* out) {
    return eph_position_apparent_tt(body, eph_ut_to_tt(jd_ut), out);
}

int eph_heliocentric_tt(int body, double jd_tt, double* lon, double* lat,
                        double* distance) {
    const bool planet = (body >= EPH_MERCURY && body <= EPH_PLUTO);
    const bool asteroid =
        (body >= EPH_CERES && body <= EPH_CHIRON) || is_minor(body);
    if (!planet && !asteroid && !is_uranian(body)) return -1;
    Vec3 h;
    if (is_uranian(body) ? !uranian_heliocentric(body, jd_tt, h)
                         : !body_heliocentric(body, jd_tt, h, jd_tt))
        return -1;
    const Vec3 v = frame_1976_to_2006(jd_tt, h);
    double r;
    double l, b;
    cartesian_to_spherical(v, l, b, r);
    if (lon) *lon = l;
    if (lat) *lat = b;
    if (distance) *distance = r;
    return 0;
}

int eph_heliocentric_ut(int body, double jd_ut, double* lon, double* lat,
                        double* distance) {
    return eph_heliocentric_tt(body, eph_ut_to_tt(jd_ut), lon, lat, distance);
}

int eph_position_topocentric_tt(int body, double jd_tt, double jd_ut,
                                const eph_observer* observer,
                                eph_position* out) {
    if (!observer || !out) return -1;
    eph_position g;
    if (eph_position_apparent_tt(body, jd_tt, &g) != 0) return -1;
    if (body >= EPH_MEAN_NODE && body <= EPH_OSCU_LILITH) {
        *out = g;
        return 0;
    }
    topocentric_from_geocentric(g.longitude, g.latitude, g.distance, jd_tt,
                                jd_ut, observer, &out->longitude,
                                &out->latitude, &out->distance);
    /* Propagate the geocentric apparent position along its known speeds
     * over a short step so the body series is only evaluated once. */
    const double dt = 1e-4;
    double l1, b1, d1, l2, b2, d2;
    topocentric_from_geocentric(g.longitude - g.longitude_speed * dt,
                                g.latitude - g.latitude_speed * dt,
                                g.distance - g.distance_speed * dt, jd_tt - dt,
                                jd_ut - dt, observer, &l1, &b1, &d1);
    topocentric_from_geocentric(g.longitude + g.longitude_speed * dt,
                                g.latitude + g.latitude_speed * dt,
                                g.distance + g.distance_speed * dt, jd_tt + dt,
                                jd_ut + dt, observer, &l2, &b2, &d2);
    out->longitude_speed = angle_diff(l2, l1) / (2.0 * dt);
    out->latitude_speed = (b2 - b1) / (2.0 * dt);
    out->distance_speed = (d2 - d1) / (2.0 * dt);
    return 0;
}

int eph_position_topocentric_ut(int body, double jd_ut,
                                const eph_observer* observer,
                                eph_position* out) {
    return eph_position_topocentric_tt(body, eph_ut_to_tt(jd_ut), jd_ut,
                                       observer, out);
}

}  // extern "C"

}  // namespace eph
