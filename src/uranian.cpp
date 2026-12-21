#include "internal.h"

#include "../include/ephemeris/ephemeris.h"

/* The Hamburg school's hypothetical "Uranian" points: Cupido, Hades, Zeus
 * and Kronos (A. Witte, 1923-24), Apollon, Admetos, Vulkanus and Poseidon
 * (F. Sieggrun, 1927 and 1934).  Their orbits are James Neely's elements,
 * fitted to the Witte and Sieggrun ephemerides themselves ("Orbital
 * elements for the transneptunian planets", Matrix VII, 1980, Table I),
 * which they reproduce within 0.035 deg (Kronos 0.025 deg): Keplerian
 * orbits in the ecliptic and mean equinox of date, the node moving with
 * the precession (1.3960 deg per Julian century), T in Julian centuries
 * from JD 2415020.0; Cupido and Hades inclined (Witte's values), the
 * others in the ecliptic.  The points are then seen from the Earth like a
 * body. */

namespace eph {

namespace {

struct Uranian {
    double a;      /* AU                                                  */
    double e;
    double i;      /* inclination, degrees                                */
    double omega;  /* argument of perihelion, degrees                     */
    double node;   /* longitude of the ascending node at T = 0, degrees   */
    double m0;     /* mean anomaly at T = 0, degrees                      */
    double n;      /* mean motion, degrees per Julian century             */
};

const Uranian kUranian[8] = {
    {40.99837, 0.00460, 1.0833, 171.4333, 129.8325, 163.7409, 137.13640}, /* Cupido   */
    {50.66744, 0.00245, 1.0500, 148.1796, 161.3339, 27.6496, 99.81803},   /* Hades    */
    {59.21436, 0.00120, 0.0, 299.0440, 0.0, 165.1232, 79.00633},          /* Zeus     */
    {64.81690, 0.00305, 0.0, 208.8801, 0.0, 169.0193, 68.98746},          /* Kronos   */
    {70.29949, 0.0, 0.0, 138.0533, 0.0, 0.0, 61.0765},                    /* Apollon  */
    {73.62765, 0.0, 0.0, 351.3350, 0.0, 0.0, 56.98245},                   /* Admetos  */
    {77.25568, 0.0, 0.0, 55.8983, 0.0, 0.0, 53.015987},                   /* Vulkanus */
    {83.66907, 0.0, 0.0, 165.5163, 0.0, 0.0, 47.03868},                   /* Poseidon */
};
constexpr double kPrecession = 1.3960; /* degrees per Julian century, as Neely */

}  // namespace

bool is_uranian(int body) { return body >= EPH_CUPIDO && body <= EPH_POSEIDON; }

/* Heliocentric position (AU), ecliptic and equinox of date. */
bool uranian_heliocentric(int body, double jd_tt, Vec3& v) {
    if (!is_uranian(body)) return false;
    const Uranian& u = kUranian[body - EPH_CUPIDO];
    const double T = (jd_tt - 2415020.0) / DAYS_PER_CENTURY;
    const double node = (u.node + kPrecession * T) * DEG;
    const double M = (u.m0 + u.n * T) * DEG;
    /* Kepler's equation (e < 0.005: three iterations reach 1e-15). */
    double E = M;
    for (int k = 0; k < 3; ++k) E = M + u.e * std::sin(E);
    const double nu = 2.0 * std::atan2(std::sqrt(1.0 + u.e) * std::sin(E / 2),
                                       std::sqrt(1.0 - u.e) * std::cos(E / 2));
    const double r = u.a * (1.0 - u.e * std::cos(E));
    const double arg = u.omega * DEG + nu; /* argument of latitude */
    const double ci = std::cos(u.i * DEG), si = std::sin(u.i * DEG);
    const double lon = node + std::atan2(ci * std::sin(arg), std::cos(arg));
    const double lat = std::asin(si * std::sin(arg));
    v = spherical_to_cartesian(normalize(lon), lat, r);
    return true;
}

/* Geocentric position: geometric, or apparent (aberration with the Earth's
 * velocity and nutation, as for the stars; the light-time, ~6 h, moves
 * them by < 0.1"). */
bool uranian_position(int body, double jd_tt, bool apparent, double& lon, double& lat,
                      double& dist) {
    Vec3 h, e, ev;
    if (!uranian_heliocentric(body, jd_tt, h) || !earth_heliocentric_state(jd_tt, e, ev))
        return false;
    const Vec3 g = {h.x - e.x, h.y - e.y, h.z - e.z};
    dist = length(g);
    if (apparent) {
        reduce_direction(jd_tt, true, g, e, ev, lon, lat);
    } else {
        cartesian_to_spherical(frame_1976_to_2006(jd_tt, g), lon, lat, dist);
    }
    return true;
}

}  // namespace eph
