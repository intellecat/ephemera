#include "internal.h"

#include "../include/ephemeris/ephemeris.h"

namespace {

double true_obliquity(double jd_tt) {
    double dpsi, deps;
    eph::nutation(jd_tt, dpsi, deps);
    return eph::mean_obliquity(jd_tt) + deps;
}

/* Ecliptic longitude of the point with right ascension ra. */
double ra_to_ecliptic(double ra, double eps) {
    return eph::normalize(std::atan2(std::sin(ra),
                                     std::cos(ra) * std::cos(eps)));
}

/* Declination of the ecliptic point at longitude lon. */
double ecliptic_declination(double lon, double eps) {
    return std::asin(std::sin(eps) * std::sin(lon));
}

/* The ecliptic point on the great circle through the north and south
 * points of the horizon that meets the equator at right ascension ra and
 * has pole height pole (the "oblique ascension" construction behind the
 * Ascendant, Regiomontanus, Campanus and Topocentric cusps).  Of the two
 * (opposite) intersections, the one in the eastern half of that circle:
 * right ascension between ramc and ramc + 180 degrees. */
double oblique_cusp(double ra, double pole, double eps, double ramc) {
    double lon = std::atan2(std::sin(ra), std::cos(ra) * std::cos(eps) -
                                              std::sin(eps) * std::tan(pole));
    const double alpha = std::atan2(std::sin(lon) * std::cos(eps), std::cos(lon));
    if (std::sin(alpha - ramc) < 0.0) lon += eph::PI;
    return eph::normalize(lon);
}

/* The Ascendant when the sidereal time (RAMC) is ramc. */
double ascendant(double ramc, double phi, double eps) {
    return oblique_cusp(ramc + eph::PI / 2, phi, eps, ramc);
}

/* True if a..g run around the ecliptic in one direction, each step less
 * than 180 degrees (sign +1 forwards, -1 backwards). */
bool ordered(const double* c, int n, int sign) {
    for (int i = 0; i + 1 < n; ++i) {
        const double step = eph::normalize(sign * (c[i + 1] - c[i]));
        if (step >= eph::PI) return false;
    }
    return true;
}

/* Diurnal semi-arc (radians of right ascension) of a point of declination
 * dec, or a negative value if it never rises or never sets. */
double semi_arc(double dec, double phi) {
    const double x = -std::tan(phi) * std::tan(dec);
    return (x <= -1.0 || x >= 1.0) ? -1.0 : std::acos(x);
}

/* Fill cusps 4..9 from 10..3 (each opposite) and set 1 and 10. */
void complete(double asc, double mc, double c11, double c12, double c2,
              double c3, double cusps[12]) {
    const double c[6] = {asc, c2, c3, mc, c11, c12}; /* houses 1,2,3,10,11,12 */
    const int idx[6] = {0, 1, 2, 9, 10, 11};
    for (int i = 0; i < 6; ++i) {
        cusps[idx[i]] = eph::normalize(c[i]);
        cusps[(idx[i] + 6) % 12] = eph::normalize(c[i] + eph::PI);
    }
}

/* Placidus: each intermediate cusp is the ecliptic point whose hour angle
 * is the given fraction of its own semi-arc: diurnal, from the meridian
 * (11: 1/3, 12: 2/3), or nocturnal, from the horizon (2: 1/3, 3: 2/3);
 * solved by iteration.  False where a cusp is circumpolar. */
bool placidus_cusp(double ramc, double phi, double eps, double frac,
                   bool above, double& lon) {
    lon = ra_to_ecliptic(ramc + (above ? frac : 1.0 + frac) * eph::PI / 2, eps);
    for (int i = 0; i < 100; ++i) {
        const double dsa = semi_arc(ecliptic_declination(lon, eps), phi);
        if (dsa < 0.0) return false;
        const double ra = above ? ramc + frac * dsa
                                : ramc + eph::PI - (1.0 - frac) * (eph::PI - dsa);
        const double next = ra_to_ecliptic(ra, eps);
        const double step = eph::normalize(next - lon + eph::PI) - eph::PI;
        lon = next;
        if (std::fabs(step) < 1e-12) return true;
    }
    return false;
}

/* Inside the polar circles the cusps of the great-circle systems can run
 * backwards around the ecliptic; the MC is then the opposite meridian
 * point, so that houses 10, 11, 12, 1, 2, 3, 4 stay in order. */
double consistent_mc(double mc, double asc, const double c[4]) {
    double seq[7] = {mc, c[0], c[1], asc, c[2], c[3], mc + eph::PI};
    if (ordered(seq, 7, +1)) return mc;
    seq[0] = mc + eph::PI;
    seq[6] = mc;
    return ordered(seq, 7, -1) ? eph::normalize(mc + eph::PI) : mc;
}

void compute_asc_mc(double ramc, double phi, double eps, double& lam_asc,
                    double& lam_mc) {
    const double ce = std::cos(eps), se = std::sin(eps);
    lam_mc = ra_to_ecliptic(ramc, eps);
    lam_asc = eph::normalize(
        std::atan2(std::cos(ramc), -(std::sin(ramc) * ce + std::tan(phi) * se)));
    if (eph::normalize(lam_asc - lam_mc) > eph::PI)
        lam_asc = eph::normalize(lam_asc + eph::PI);
}

/* ---- Vectors for the 1.2 systems: equatorial unit vectors of date. ---- */

struct V {
    double x, y, z;
};
V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V operator*(double k, V a) { return {k * a.x, k * a.y, k * a.z}; }
double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V cross(V a, V b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
V unit(V a) { return (1.0 / std::sqrt(dot(a, a))) * a; }

V ecliptic_point(double lon, double eps) {
    return {std::cos(lon), std::sin(lon) * std::cos(eps), std::sin(lon) * std::sin(eps)};
}
double longitude_of(V v, double eps) {
    return eph::normalize(
        std::atan2(v.y * std::cos(eps) + v.z * std::sin(eps), v.x));
}
double right_ascension(V v) { return std::atan2(v.y, v.x); }

/* The observer's zenith, north point and east point. */
struct Horizon {
    V zenith, north, east, pole; /* pole: of the ecliptic */
};
Horizon horizon_frame(double ramc, double phi, double eps) {
    const double cp = std::cos(phi), sp = std::sin(phi);
    Horizon h;
    h.zenith = {cp * std::cos(ramc), cp * std::sin(ramc), sp};
    h.north = {-sp * std::cos(ramc), -sp * std::sin(ramc), cp};
    h.east = cross(h.north, h.zenith);
    h.pole = {0.0, -std::sin(eps), std::cos(eps)};
    return h;
}

/* Where the great circle with normal n meets the ecliptic: of the two
 * opposite points, the one on the side of `toward` after removing the
 * component along `axis` (the circle's half through `toward`). */
double ecliptic_crossing(V n, V axis, V toward, const Horizon& h, double eps) {
    V x = unit(cross(n, h.pole));
    const V t = toward + (-dot(toward, axis)) * axis;
    if (dot(x + (-dot(x, axis)) * axis, t) < 0.0) x = -1.0 * x;
    return longitude_of(x, eps);
}

/* APC and Sunshine: the parallel of declination dec, its diurnal and
 * nocturnal semi-arcs each trisected (a semi-arc is 0 or 180 degrees where
 * the parallel never rises or never sets); each point projected onto the
 * ecliptic along the half great circle from the north to the south point
 * of the horizon through it.  Cusps 11, 12, 2, 3 are not opposite 5, 6, 8,
 * 9, so all twelve are computed. */
void semi_arc_houses(double dec, double ramc, double phi, double eps, double cusps[12]) {
    const Horizon h = horizon_frame(ramc, phi, eps);
    const double x = -std::tan(phi) * std::tan(dec);
    const double sa = x <= -1.0 ? eph::PI : x >= 1.0 ? 0.0 : std::acos(x);
    const double na = eph::PI - sa;
    /* Hour angle (west positive) of each cusp's point, houses 1..12. */
    const double hour[12] = {-sa,          -sa - na / 3, -sa - 2 * na / 3, -eph::PI,
                             sa + 2 * na / 3, sa + na / 3, sa,              2 * sa / 3,
                             sa / 3,       0.0,          -sa / 3,          -2 * sa / 3};
    for (int i = 0; i < 12; ++i) {
        const double ra = ramc - hour[i];
        const V q = {std::cos(dec) * std::cos(ra), std::cos(dec) * std::sin(ra), std::sin(dec)};
        cusps[i] = ecliptic_crossing(cross(h.north, q), h.north, q, h, eps);
    }
}

/* Pullen's systems: house sizes in the quadrant MC..Asc (q degrees) and in
 * Asc..IC (180 - q), 10/11/12 = a b a and 7/8/9 (= 1/2/3) = c d c. */
void sized_houses(double asc, double mc, double a, double b, double c, double d,
                  double cusps[12]) {
    const double c11 = mc + a, c12 = c11 + b, c2 = asc + c, c3 = c2 + d;
    complete(asc, mc, c11, c12, c2, c3, cusps);
}

}  // namespace

extern "C" {

int eph_asc_mc(double jd_ut, const eph_observer* obs, double* asc,
               double* mc) {
    if (!obs) return -1;
    const double eps = true_obliquity(eph_ut_to_tt(jd_ut));
    const double ramc = eph::normalize(eph::gast_degrees(jd_ut) * eph::DEG +
                                       obs->longitude);
    double lam_asc, lam_mc;
    compute_asc_mc(ramc, obs->latitude, eps, lam_asc, lam_mc);
    if (asc) *asc = lam_asc;
    if (mc) *mc = lam_mc;
    return 0;
}

int eph_houses(double jd_ut, const eph_observer* obs, int sys,
               double cusps[12]) {
    if (!obs || !cusps) return -1;
    const double eps = true_obliquity(eph_ut_to_tt(jd_ut));
    const double ramc = eph::normalize(eph::gast_degrees(jd_ut) * eph::DEG +
                                       obs->longitude);
    const double phi = obs->latitude;
    double asc, mc;
    compute_asc_mc(ramc, phi, eps, asc, mc);
    const double third = eph::PI / 6; /* 30 degrees */

    /* Placidus and Koch are undefined inside the polar circles. */
    const bool polar = std::fabs(phi) >= eph::PI / 2 - eps;
    switch (sys) {
        case EPH_HOUSES_PLACIDUS: {
            double c11, c12, c2, c3;
            if (polar || !placidus_cusp(ramc, phi, eps, 1.0 / 3, true, c11) ||
                !placidus_cusp(ramc, phi, eps, 2.0 / 3, true, c12) ||
                !placidus_cusp(ramc, phi, eps, 1.0 / 3, false, c2) ||
                !placidus_cusp(ramc, phi, eps, 2.0 / 3, false, c3)) {
                eph_houses(jd_ut, obs, EPH_HOUSES_PORPHYRY, cusps);
                return 1;
            }
            complete(asc, mc, c11, c12, c2, c3, cusps);
            break;
        }
        case EPH_HOUSES_KOCH: {
            /* Trisect the time the MC degree takes to rise to the
             * meridian: cusps 11, 12, 2, 3 are the Ascendants at those
             * times (and the MC is the Ascendant when it rose). */
            const double dsa = semi_arc(ecliptic_declination(mc, eps), phi);
            if (polar || dsa < 0.0) {
                eph_houses(jd_ut, obs, EPH_HOUSES_PORPHYRY, cusps);
                return 1;
            }
            complete(asc, mc, ascendant(ramc - 2 * dsa / 3, phi, eps),
                     ascendant(ramc - dsa / 3, phi, eps),
                     ascendant(ramc + dsa / 3, phi, eps),
                     ascendant(ramc + 2 * dsa / 3, phi, eps), cusps);
            break;
        }
        case EPH_HOUSES_REGIOMONTANUS:
        case EPH_HOUSES_CAMPANUS: {
            /* Regiomontanus divides the equator, Campanus the prime
             * vertical, in 30 degree steps from the meridian; both cusps
             * lie on great circles through the north and south points. */
            double c[4];
            const int step[4] = {1, 2, 4, 5}; /* houses 11, 12, 2, 3 */
            for (int i = 0; i < 4; ++i) {
                double h = step[i] * third; /* from the meridian, eastwards */
                if (sys == EPH_HOUSES_CAMPANUS)
                    h = std::atan2(std::sin(h) * std::cos(phi), std::cos(h));
                const double pole = std::atan(std::tan(phi) * std::sin(h));
                c[i] = oblique_cusp(ramc + h, pole, eps, ramc);
            }
            complete(asc, consistent_mc(mc, asc, c), c[0], c[1], c[2], c[3], cusps);
            break;
        }
        case EPH_HOUSES_ALCABITIUS: {
            /* Trisect the Ascendant's diurnal and nocturnal semi-arcs in
             * right ascension. */
            const double dsa = semi_arc(ecliptic_declination(asc, eps), phi);
            if (dsa < 0.0) {
                eph_houses(jd_ut, obs, EPH_HOUSES_PORPHYRY, cusps);
                return 1;
            }
            const double nsa = eph::PI - dsa;
            complete(asc, mc, ra_to_ecliptic(ramc + dsa / 3, eps),
                     ra_to_ecliptic(ramc + 2 * dsa / 3, eps),
                     ra_to_ecliptic(ramc + eph::PI - 2 * nsa / 3, eps),
                     ra_to_ecliptic(ramc + eph::PI - nsa / 3, eps), cusps);
            break;
        }
        case EPH_HOUSES_TOPOCENTRIC: {
            /* Polich-Page: 30 degree steps of the equator with pole heights
             * tan P = tan(phi) * k / 3 (k = 1, 2 for houses 11, 12 and 3,
             * 2).  Inside the polar circles, where the system has no
             * accepted form, the cusps follow the same rule as
             * Regiomontanus (other software may differ there). */
            const double t = std::tan(phi);
            const double c[4] = {
                oblique_cusp(ramc + third, std::atan(t / 3), eps, ramc),
                oblique_cusp(ramc + 2 * third, std::atan(2 * t / 3), eps, ramc),
                oblique_cusp(ramc + 4 * third, std::atan(2 * t / 3), eps, ramc),
                oblique_cusp(ramc + 5 * third, std::atan(t / 3), eps, ramc)};
            complete(asc, consistent_mc(mc, asc, c), c[0], c[1], c[2], c[3], cusps);
            break;
        }
        case EPH_HOUSES_VEHLOW:
            for (int i = 0; i < 12; ++i)
                cusps[i] = eph::normalize(asc + (i - 0.5) * third);
            break;
        case EPH_HOUSES_EQUAL_MC:
            for (int i = 0; i < 12; ++i)
                cusps[i] = eph::normalize(mc + (i + 3) * third);
            break;
        case EPH_HOUSES_EQUAL_ARIES:
            for (int i = 0; i < 12; ++i) cusps[i] = i * third;
            break;
        case EPH_HOUSES_MERIDIAN:
            /* Equal 30 degree steps of right ascension from the RAMC. */
            for (int i = 0; i < 12; ++i)
                cusps[i] = ra_to_ecliptic(ramc + (i + 3) * third, eps);
            break;
        case EPH_HOUSES_MORINUS:
            /* The same equator points, projected onto the ecliptic along
             * circles through the ecliptic poles. */
            for (int i = 0; i < 12; ++i) {
                const double ra = ramc + (i + 3) * third;
                cusps[i] = eph::normalize(
                    std::atan2(std::sin(ra) * std::cos(eps), std::cos(ra)));
            }
            break;
        case EPH_HOUSES_WHOLE_SIGN: {
            const double start = std::floor(asc / (30.0 * eph::DEG)) *
                                 30.0 * eph::DEG;
            for (int i = 0; i < 12; ++i)
                cusps[i] = eph::normalize(start + i * 30.0 * eph::DEG);
            break;
        }
        case EPH_HOUSES_EQUAL: {
            for (int i = 0; i < 12; ++i)
                cusps[i] = eph::normalize(asc + i * 30.0 * eph::DEG);
            break;
        }
        case EPH_HOUSES_PORPHYRY: {
            const double ic = eph::normalize(mc + eph::PI);
            const double d1 = eph::normalize(asc - mc);   /* MC -> Asc  */
            const double d2 = eph::normalize(ic - asc);   /* Asc -> IC  */
            cusps[9] = mc;                                /* 10 = MC    */
            cusps[0] = asc;                               /* 1  = Asc   */
            cusps[3] = ic;                                /* 4  = IC    */
            cusps[6] = eph::normalize(asc + eph::PI);     /* 7  = Desc  */
            for (int i = 1; i <= 2; ++i) {
                cusps[9 + i] = eph::normalize(mc + d1 * i / 3.0);   /* 11,12 */
                cusps[i] = eph::normalize(asc + d2 * i / 3.0);      /* 2,3   */
                cusps[(9 + i + 6) % 12] = eph::normalize(cusps[9 + i] + eph::PI);
                cusps[(i + 6) % 12] = eph::normalize(cusps[i] + eph::PI);
            }
            break;
        }
        case EPH_HOUSES_SRIPATI: {
            /* Each cusp is the midpoint of the Porphyry cusps before it and
             * at it. */
            double p[12];
            eph_houses(jd_ut, obs, EPH_HOUSES_PORPHYRY, p);
            for (int i = 0; i < 12; ++i) {
                const double prev = p[(i + 11) % 12];
                cusps[i] = eph::normalize(prev + eph::normalize(p[i] - prev) / 2);
            }
            break;
        }
        case EPH_HOUSES_CARTER: {
            const double ra = right_ascension(ecliptic_point(asc, eps));
            for (int i = 0; i < 12; ++i) cusps[i] = ra_to_ecliptic(ra + i * third, eps);
            break;
        }
        case EPH_HOUSES_KRUSINSKI: {
            /* 30 degree steps from the Ascendant towards the zenith (cusp
             * 10) on their great circle, projected along hour circles. */
            const Horizon h = horizon_frame(ramc, phi, eps);
            const V a = ecliptic_point(asc, eps);
            for (int i = 0; i < 12; ++i) {
                const double t = -i * third;
                cusps[i] = ra_to_ecliptic(
                    right_ascension(std::cos(t) * a + std::sin(t) * h.zenith), eps);
            }
            break;
        }
        case EPH_HOUSES_HORIZON: {
            /* Vertical circles in 30 degree steps of azimuth: cusp 1 due
             * east, cusp 10 towards the equator (south in the northern
             * hemisphere).  Where that puts cusp 10 on the IC (in the
             * tropics, when the MC culminates beyond the zenith), opposite
             * cusps exchange, so that cusp 10 is on the MC. */
            const Horizon h = horizon_frame(ramc, phi, eps);
            const double s = phi >= 0.0 ? -1.0 : 1.0;
            double c[12];
            for (int i = 0; i < 12; ++i) {
                const double az = eph::PI / 2 + s * i * third; /* from north */
                const V dir = std::cos(az) * h.north + std::sin(az) * h.east;
                c[i] = ecliptic_crossing(cross(h.zenith, dir), h.zenith, dir, h, eps);
            }
            const bool swap = std::fabs(eph::normalize(c[9] - mc + eph::PI) - eph::PI) > eph::PI / 2;
            for (int i = 0; i < 12; ++i) cusps[i] = c[swap ? (i + 6) % 12 : i];
            break;
        }
        case EPH_HOUSES_APC:
            semi_arc_houses(ecliptic_declination(asc, eps), ramc, phi, eps, cusps);
            break;
        case EPH_HOUSES_SUNSHINE: {
            eph_position sun;
            if (eph_position_apparent_tt(EPH_SUN, eph_ut_to_tt(jd_ut), &sun) != 0) return -1;
            double ra, dec;
            eph_ecliptic_to_equatorial(sun.longitude, sun.latitude, eph_ut_to_tt(jd_ut), &ra, &dec);
            /* Undefined (as Makransky's construction) where the Sun does
             * not rise or does not set that day. */
            if (semi_arc(dec, phi) < 0.0) {
                eph_houses(jd_ut, obs, EPH_HOUSES_PORPHYRY, cusps);
                return 1;
            }
            semi_arc_houses(dec, ramc, phi, eps, cusps);
            break;
        }
        case EPH_HOUSES_PULLEN_SD:
        case EPH_HOUSES_PULLEN_SR: {
            const double q = eph::normalize(asc - mc) / eph::DEG; /* MC..Asc */
            double a, b, c, d;
            if (sys == EPH_HOUSES_PULLEN_SD) {
                /* Sizes x+n, x, x+n and x+3n, x+4n, x+3n: the deviations
                 * from 30 degrees follow a sine wave. */
                const double n = (90.0 - q) / 4, x = (q - 2 * n) / 3;
                a = x + n; b = x; c = x + 3 * n; d = x + 4 * n;
                /* A quadrant under 30 degrees would make house 11 (or 2)
                 * negative: it is 0 instead, the quadrant halved. */
                if (b < 0.0) { a = q / 2; b = 0.0; }
                if (d < 0.0) { c = (180.0 - q) / 2; d = 0.0; }
            } else {
                /* Sizes r x, x, r x and r^3 x, r^4 x, r^3 x, with
                 * q r^3 (2 + r) = (180 - q)(1 + 2 r): one positive root,
                 * bracketed and bisected. */
                auto f = [q](double r) {
                    return q * r * r * r * (2 + r) - (180 - q) * (1 + 2 * r);
                };
                double lo = 0.0, hi = 1.0;
                while (f(hi) < 0.0 && hi < 1e12) hi *= 2;
                for (int i = 0; i < 200 && hi - lo > 1e-15 * hi; ++i) {
                    const double mid = 0.5 * (lo + hi);
                    (f(mid) < 0.0 ? lo : hi) = mid;
                }
                const double r = 0.5 * (lo + hi);
                const double x = q / (1 + 2 * r);
                a = r * x; b = x; c = r * r * r * x; d = r * c;
            }
            sized_houses(asc, mc, a * eph::DEG, b * eph::DEG, c * eph::DEG, d * eph::DEG, cusps);
            break;
        }
        default:
            return -1;
    }
    return 0;
}

int eph_house_angles(double jd_ut, const eph_observer* obs, eph_angles* out) {
    if (!obs || !out) return -1;
    std::memset(out, 0, sizeof *out); /* reserved fields stay zero */
    const double eps = true_obliquity(eph_ut_to_tt(jd_ut));
    const double ramc = eph::normalize(eph::gast_degrees(jd_ut) * eph::DEG +
                                       obs->longitude);
    const double phi = obs->latitude;
    double asc, mc;
    compute_asc_mc(ramc, phi, eps, asc, mc);
    const double ce = std::cos(eps), se = std::sin(eps);
    out->ascendant = asc;
    out->mc = mc;
    out->armc = ramc;

    /* Vertex: the ecliptic meets the prime vertical (whose plane is normal
     * to the north point of the horizon) in the west. */
    const double cd = std::cos(eph::PI / 2 - phi), sd = std::sin(eph::PI / 2 - phi);
    const double n[3] = {cd * std::cos(ramc + eph::PI), cd * std::sin(ramc + eph::PI), sd};
    const double pole[3] = {0.0, -se, ce}; /* ecliptic pole, equatorial */
    double v[3] = {pole[1] * n[2] - pole[2] * n[1], pole[2] * n[0] - pole[0] * n[2],
                   pole[0] * n[1] - pole[1] * n[0]};
    if (v[0] * std::cos(ramc - eph::PI / 2) + v[1] * std::sin(ramc - eph::PI / 2) < 0.0)
        for (double& x : v) x = -x;
    out->vertex = eph::normalize(std::atan2(v[1] * ce + v[2] * se, v[0]));

    out->equatorial_ascendant = ra_to_ecliptic(ramc + eph::PI / 2, eps);
    /* Koch's co-ascendant is the Ascendant for the opposite latitude and
     * the polar ascendant its opposite point; Munkasey's co-ascendant uses
     * the co-latitude (the raw oblique-ascension solution). */
    out->co_ascendant_koch = ascendant(ramc, -phi, eps);
    out->polar_ascendant = eph::normalize(out->co_ascendant_koch + eph::PI);
    const double ra = ramc + eph::PI / 2;
    out->co_ascendant_munkasey = eph::normalize(std::atan2(
        std::sin(ra), std::cos(ra) * ce - se * std::tan(eph::PI / 2 - phi)));
    return 0;
}

double eph_house_position(const double cusps[12], double longitude) {
    for (int i = 0; i < 12; ++i) {
        const double width = eph::normalize(cusps[(i + 1) % 12] - cusps[i]);
        const double into = eph::normalize(longitude - cusps[i]);
        if (into < width) return i + 1 + into / width;
    }
    return 1.0; /* not reached for valid cusps */
}

}  // extern "C"
