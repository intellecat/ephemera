#include "internal.h"

#include "../include/ephemeris/ephemeris.h"

#include <cstdint>

namespace eph {

Vec3 spherical_to_cartesian(double lon, double lat, double r) {
    const double cl = std::cos(lat);
    return {r * cl * std::cos(lon), r * cl * std::sin(lon), r * std::sin(lat)};
}

void cartesian_to_spherical(const Vec3& v, double& lon, double& lat, double& r) {
    r = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    lon = normalize(std::atan2(v.y, v.x));
    lat = (r > 0.0) ? std::asin(v.z / r) : 0.0;
}

double obliquity_iau1980(double jd_tt) {
    const double T = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double seconds =
        84381.448 + T * (-46.8150 + T * (-0.00059 + T * 0.001813));
    return seconds * ARCSEC;
}


namespace {

/* Compact exact-integer IAU 2000B nutation term (28 bytes vs 72 bytes). */
struct NutTerm {
    int32_t ps, pst, pc, ec; /* dpsi: (ps + pst*T) sin + pc cos; deps: (ec + ect*T) cos + es sin */
    int16_t ect, es;
    int8_t l, lp, f, d, om;  /* multipliers of the Delaunay arguments */
};

/* IAU 2000B luni-solar nutation, 77 terms, in 0.1 microarcsec: the
 * coefficients of McCarthy & Luzum (2003) as tabulated in ERFA nut00b.c. */
const NutTerm kNutation[] = {
    {-172064161, -174666, 33386, 92052331, 9086, 15377, 0, 0, 0, 0, 1},
    {-13170906, -1675, -13696, 5730336, -3015, -4587, 0, 0, 2, -2, 2},
    {-2276413, -234, 2796, 978459, -485, 1374, 0, 0, 2, 0, 2},
    {2074554, 207, -698, -897492, 470, -291, 0, 0, 0, 0, 2},
    {1475877, -3633, 11817, 73871, -184, -1924, 0, 1, 0, 0, 0},
    {-516821, 1226, -524, 224386, -677, -174, 0, 1, 2, -2, 2},
    {711159, 73, -872, -6750, 0, 358, 1, 0, 0, 0, 0},
    {-387298, -367, 380, 200728, 18, 318, 0, 0, 2, 0, 1},
    {-301461, -36, 816, 129025, -63, 367, 1, 0, 2, 0, 2},
    {215829, -494, 111, -95929, 299, 132, 0, -1, 2, -2, 2},
    {128227, 137, 181, -68982, -9, 39, 0, 0, 2, -2, 1},
    {123457, 11, 19, -53311, 32, -4, -1, 0, 2, 0, 2},
    {156994, 10, -168, -1235, 0, 82, -1, 0, 0, 2, 0},
    {63110, 63, 27, -33228, 0, -9, 1, 0, 0, 0, 1},
    {-57976, -63, -189, 31429, 0, -75, -1, 0, 0, 0, 1},
    {-59641, -11, 149, 25543, -11, 66, -1, 0, 2, 2, 2},
    {-51613, -42, 129, 26366, 0, 78, 1, 0, 2, 0, 1},
    {45893, 50, 31, -24236, -10, 20, -2, 0, 2, 0, 1},
    {63384, 11, -150, -1220, 0, 29, 0, 0, 0, 2, 0},
    {-38571, -1, 158, 16452, -11, 68, 0, 0, 2, 2, 2},
    {32481, 0, 0, -13870, 0, 0, 0, -2, 2, -2, 2},
    {-47722, 0, -18, 477, 0, -25, -2, 0, 0, 2, 0},
    {-31046, -1, 131, 13238, -11, 59, 2, 0, 2, 0, 2},
    {28593, 0, -1, -12338, 10, -3, 1, 0, 2, -2, 2},
    {20441, 21, 10, -10758, 0, -3, -1, 0, 2, 0, 1},
    {29243, 0, -74, -609, 0, 13, 2, 0, 0, 0, 0},
    {25887, 0, -66, -550, 0, 11, 0, 0, 2, 0, 0},
    {-14053, -25, 79, 8551, -2, -45, 0, 1, 0, 0, 1},
    {15164, 10, 11, -8001, 0, -1, -1, 0, 0, 2, 1},
    {-15794, 72, -16, 6850, -42, -5, 0, 2, 2, -2, 2},
    {21783, 0, 13, -167, 0, 13, 0, 0, -2, 2, 0},
    {-12873, -10, -37, 6953, 0, -14, 1, 0, 0, -2, 1},
    {-12654, 11, 63, 6415, 0, 26, 0, -1, 0, 0, 1},
    {-10204, 0, 25, 5222, 0, 15, -1, 0, 2, 2, 1},
    {16707, -85, -10, 168, -1, 10, 0, 2, 0, 0, 0},
    {-7691, 0, 44, 3268, 0, 19, 1, 0, 2, 2, 2},
    {-11024, 0, -14, 104, 0, 2, -2, 0, 2, 0, 0},
    {7566, -21, -11, -3250, 0, -5, 0, 1, 2, 0, 2},
    {-6637, -11, 25, 3353, 0, 14, 0, 0, 2, 2, 1},
    {-7141, 21, 8, 3070, 0, 4, 0, -1, 2, 0, 2},
    {-6302, -11, 2, 3272, 0, 4, 0, 0, 0, 2, 1},
    {5800, 10, 2, -3045, 0, -1, 1, 0, 2, -2, 1},
    {6443, 0, -7, -2768, 0, -4, 2, 0, 2, -2, 2},
    {-5774, -11, -15, 3041, 0, -5, -2, 0, 0, 2, 1},
    {-5350, 0, 21, 2695, 0, 12, 2, 0, 2, 0, 1},
    {-4752, -11, -3, 2719, 0, -3, 0, -1, 2, -2, 1},
    {-4940, -11, -21, 2720, 0, -9, 0, 0, 0, -2, 1},
    {7350, 0, -8, -51, 0, 4, -1, -1, 0, 2, 0},
    {4065, 0, 6, -2206, 0, 1, 2, 0, 0, -2, 1},
    {6579, 0, -24, -199, 0, 2, 1, 0, 0, 2, 0},
    {3579, 0, 5, -1900, 0, 1, 0, 1, 2, -2, 1},
    {4725, 0, -6, -41, 0, 3, 1, -1, 0, 0, 0},
    {-3075, 0, -2, 1313, 0, -1, -2, 0, 2, 0, 2},
    {-2904, 0, 15, 1233, 0, 7, 3, 0, 2, 0, 2},
    {4348, 0, -10, -81, 0, 2, 0, -1, 0, 2, 0},
    {-2878, 0, 8, 1232, 0, 4, 1, -1, 2, 0, 2},
    {-4230, 0, 5, -20, 0, -2, 0, 0, 0, 1, 0},
    {-2819, 0, 7, 1207, 0, 3, -1, -1, 2, 2, 2},
    {-4056, 0, 5, 40, 0, -2, -1, 0, 2, 0, 0},
    {-2647, 0, 11, 1129, 0, 5, 0, -1, 2, 2, 2},
    {-2294, 0, -10, 1266, 0, -4, -2, 0, 0, 0, 1},
    {2481, 0, -7, -1062, 0, -3, 1, 1, 2, 0, 2},
    {2179, 0, -2, -1129, 0, -2, 2, 0, 0, 0, 1},
    {3276, 0, 1, -9, 0, 0, -1, 1, 0, 1, 0},
    {-3389, 0, 5, 35, 0, -2, 1, 1, 0, 0, 0},
    {3339, 0, -13, -107, 0, 1, 1, 0, 2, 0, 0},
    {-1987, 0, -6, 1073, 0, -2, -1, 0, 2, -2, 1},
    {-1981, 0, 0, 854, 0, 0, 1, 0, 0, 0, 2},
    {4026, 0, -353, -553, 0, -139, -1, 0, 0, 1, 0},
    {1660, 0, -5, -710, 0, -2, 0, 0, 2, 1, 2},
    {-1521, 0, 9, 647, 0, 4, -1, 0, 2, 4, 2},
    {1314, 0, 0, -700, 0, 0, -1, 1, 0, 1, 1},
    {-1283, 0, 0, 672, 0, 0, 0, -2, 2, -2, 1},
    {-1331, 0, 8, 663, 0, 4, 1, 0, 2, 2, 1},
    {1383, 0, -2, -594, 0, -2, -2, 0, 2, 2, 2},
    {1405, 0, 4, -610, 0, 2, -1, 0, 0, 0, 2},
    {1290, 0, 0, -556, 0, 0, 1, 1, 2, -2, 2},
};

struct CS {
    double c, s;
};

inline CS cs_mul(CS a, CS b) {
    return {a.c * b.c - a.s * b.s, a.s * b.c + a.c * b.s};
}

inline void cs_table(double angle, CS* tab, int max_k) {
    tab[0] = {1.0, 0.0};
    tab[1] = {std::cos(angle), std::sin(angle)};
    for (int k = 2; k <= max_k; ++k) tab[k] = cs_mul(tab[k - 1], tab[1]);
}

inline void cs_combine(CS& acc, const CS* tab, int m) {
    if (m == 0) return;
    const CS e = tab[m > 0 ? m : -m];
    const double es = (m > 0) ? e.s : -e.s;
    const double nc = acc.c * e.c - acc.s * es;
    const double ns = acc.s * e.c + acc.c * es;
    acc = {nc, ns};
}

struct NutCache {
    bool valid = false;
    double jd = 0.0;
    double dpsi = 0.0, deps = 0.0, dpsi_dot = 0.0, deps_dot = 0.0;
};
thread_local NutCache g_nut;

Mat3 mul(const Mat3& a, const Mat3& b) {
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) r.m[i][j] += a.m[i][k] * b.m[k][j];
    return r;
}

/* Frame rotations, ERFA convention (positive angle rotates the axes). */
Mat3 rot1(double a) {
    const double c = std::cos(a), s = std::sin(a);
    return {{{1, 0, 0}, {0, c, s}, {0, -s, c}}};
}
Mat3 rot2(double a) {
    const double c = std::cos(a), s = std::sin(a);
    return {{{c, 0, -s}, {0, 1, 0}, {s, 0, c}}};
}
Mat3 rot3(double a) {
    const double c = std::cos(a), s = std::sin(a);
    return {{{c, s, 0}, {-s, c, 0}, {0, 0, 1}}};
}

Mat3 transpose(const Mat3& a) {
    Mat3 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r.m[i][j] = a.m[j][i];
    return r;
}

Mat3 compute_ecl76(double jd_tt) {
    const double t = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double zeta = (2306.2181 + (0.30188 + 0.017998 * t) * t) * t * ARCSEC;
    const double z = (2306.2181 + (1.09468 + 0.018203 * t) * t) * t * ARCSEC;
    const double theta =
        (2004.3109 + (-0.42665 - 0.041833 * t) * t) * t * ARCSEC;
    const Mat3 p76 = mul(rot3(-z), mul(rot2(theta), rot3(-zeta)));
    return mul(rot1(obliquity_iau1980(jd_tt)), p76);
}

/* rot1(-obliquity_iau1980(J2000)): ecliptic J2000 -> equatorial J2000. */
constexpr Mat3 kInvE0 = {{{1.0, 0.0, 0.0},
                          {0.0, 0.91748206206918181, -0.39777715593191365},
                          {0.0, 0.39777715593191365, 0.91748206206918181}}};

Mat3 compute_j2000_to_date(double jd_tt) {
    return mul(compute_ecl76(jd_tt), kInvE0);
}

}  // namespace

/* ---- Long-term precession ------------------------------------------------
 * The IAU 2006 polynomials are fitted to a few centuries around J2000; over
 * millennia they drift (the ecliptic of date by 12" at 3000 BC, 0.4 deg at
 * 13,000 BC).  Outside 1550-2650 they give way to Vondrak, Capitaine &
 * Wallace (2011, A&A 534, A22; erratum 2012, A&A 541, C1), fitted to
 * +-200,000 years and within a few mas of IAU 2006 near J2000.  Inside
 * 1550-2650 (the DE440 tables) only IAU 2006 is used, unchanged; over the
 * century beyond each end the two are blended smoothly (they differ there
 * by < 15 mas), so positions and speeds stay continuous. */
namespace {

constexpr double kModernFrom = 2287185.5; /* 1550-01-01 TT (Gregorian) */
constexpr double kModernTo = 2688952.5;   /* 2650-01-01 TT (Gregorian) */

/* Weight of the long-term model: 0 inside 1550-2650 (and for NaN), rising
 * smoothly to 1 a century outside. */
double long_term_weight(double jd_tt) {
    double x;
    if (jd_tt < kModernFrom)
        x = (kModernFrom - jd_tt) / DAYS_PER_CENTURY;
    else if (jd_tt > kModernTo)
        x = (jd_tt - kModernTo) / DAYS_PER_CENTURY;
    else
        return 0.0;
    return x >= 1.0 ? 1.0 : x * x * (3.0 - 2.0 * x);
}

/* Vondrak et al. (2011), Tables 1 and 2: periods (centuries) and cosine and
 * sine amplitudes (arcsec) of P_A, Q_A (ecliptic pole) and X_A, Y_A
 * (equator pole), and their polynomials in centuries since J2000. */
struct LtTerm {
    double period, c1, c2, s1, s2;
};
constexpr LtTerm kEclTerms[] = {
    {708.15, -5486.751211, -684.661560, 667.666730, -5523.863691},
    {2309.00, -17.127623, 2446.283880, -2354.886252, -549.747450},
    {1620.00, -617.517403, 399.671049, -428.152441, -310.998056},
    {492.20, 413.442940, -356.652376, 376.202861, 421.535876},
    {1183.00, 78.614193, -186.387003, 184.778874, -36.776172},
    {622.00, -180.732815, -316.800070, 335.321713, -145.278396},
    {882.00, -87.676083, 198.296701, -185.138669, -34.744450},
    {547.00, 46.140315, 101.135679, -120.972830, 22.885731}};
constexpr double kEclPoly[2][4] = {
    {5851.607687, -0.1189000, -0.00028913, 0.000000101},
    {-1600.886300, 1.1689818, -0.00000020, -0.000000437}};
constexpr LtTerm kEquTerms[] = {
    {256.75, -819.940624, 75004.344875, 81491.287984, 1558.515853},
    {708.15, -8444.676815, 624.033993, 787.163481, 7774.939698},
    {274.20, 2600.009459, 1251.136893, 1251.296102, -2219.534038},
    {241.45, 2755.175630, -1102.212834, -1257.950837, -2523.969396},
    {2309.00, -167.659835, -2660.664980, -2966.799730, 247.850422},
    {492.20, 871.855056, 699.291817, 639.744522, -846.485643},
    {396.10, 44.769698, 153.167220, 131.600209, -1393.124055},
    {288.90, -512.313065, -950.865637, -445.040117, 368.526116},
    {231.10, -819.415595, 499.754645, 584.522874, 749.045012},
    {1610.00, -538.071099, -145.188210, -89.756563, 444.704518},
    {620.00, -189.793622, 558.116553, 524.429630, 235.934465},
    {157.87, -402.922932, -23.923029, -13.549067, 374.049623},
    {220.30, 179.516345, -165.405086, -210.157124, -171.330180},
    {1200.00, -9.814756, 9.344131, -44.919798, -22.899655}};
constexpr double kEquPoly[2][4] = {
    {5453.282155, 0.4252841, -0.00037173, -0.000000152},
    {-73750.930350, -0.7675452, -0.00018725, 0.000000231}};

/* The two series (radians) at t Julian centuries since J2000. */
template <size_t N>
void lt_series(const LtTerm (&terms)[N], const double (&poly)[2][4], double t,
               double& a, double& b) {
    a = b = 0.0;
    for (const LtTerm& k : terms) {
        const double w = 2.0 * PI * t / k.period;
        const double c = std::cos(w), s = std::sin(w);
        a += c * k.c1 + s * k.s1;
        b += c * k.c2 + s * k.s2;
    }
    double tn = 1.0;
    for (int i = 0; i < 4; ++i, tn *= t) {
        a += poly[0][i] * tn;
        b += poly[1][i] * tn;
    }
    a *= ARCSEC;
    b *= ARCSEC;
}

/* Poles of the mean ecliptic and equator of date, J2000 mean equator. */
Vec3 lt_ecliptic_pole(double t) {
    double p, q;
    lt_series(kEclTerms, kEclPoly, t, p, q);
    const double w = std::sqrt(std::fmax(0.0, 1.0 - p * p - q * q));
    const double e0 = 84381.406 * ARCSEC, s = std::sin(e0), c = std::cos(e0);
    return {p, -q * c - w * s, -q * s + w * c};
}
Vec3 lt_equator_pole(double t) {
    double x, y;
    lt_series(kEquTerms, kEquPoly, t, x, y);
    return {x, y, std::sqrt(std::fmax(0.0, 1.0 - x * x - y * y))};
}

Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
Vec3 unit(const Vec3& v) {
    const double r = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    if (!(r > 0.0)) return {0.0, 0.0, 0.0};
    return {v.x / r, v.y / r, v.z / r};
}

double lt_centuries(double jd_tt) { return (jd_tt - J2000) / DAYS_PER_CENTURY; }

/* GCRS -> mean ecliptic and equinox of date: rows the equinox, the
 * ecliptic's 90-degree point and pole, times the frame bias (IERS
 * Conventions 2010, eqs. 5.21 and 5.33), like the IAU 2006 matrix. */
Mat3 lt_ecliptic_matrix(double jd_tt) {
    const double t = lt_centuries(jd_tt);
    const Vec3 z = lt_ecliptic_pole(t);
    const Vec3 x = unit(cross(lt_equator_pole(t), z));
    const Vec3 y = cross(z, x);
    const double dx = -0.016617 * ARCSEC, de = -0.0068192 * ARCSEC,
                 dr = -0.0146 * ARCSEC;
    const Vec3 r[3] = {x, y, z};
    Mat3 m;
    for (int i = 0; i < 3; ++i) {
        m.m[i][0] = r[i].x - r[i].y * dr + r[i].z * dx;
        m.m[i][1] = r[i].x * dr + r[i].y + r[i].z * de;
        m.m[i][2] = -r[i].x * dx - r[i].y * de + r[i].z;
    }
    return m;
}

/* Mean obliquity: the angle between the two poles. */
double lt_obliquity(double jd_tt) {
    const double t = lt_centuries(jd_tt);
    const Vec3 p = lt_equator_pole(t), z = lt_ecliptic_pole(t);
    const Vec3 c = cross(p, z);
    return std::atan2(std::sqrt(c.x * c.x + c.y * c.y + c.z * c.z),
                      p.x * z.x + p.y * z.y + p.z * z.z);
}

/* General precession in longitude: how far the node of the ecliptic of date
 * on the J2000 ecliptic moved in longitude (built from the IAU 2006 matrices,
 * this gives the IAU 2006 p_A polynomial to within 14 micro-arcsec).  The
 * angle is unwrapped against the mean rate, which it stays within a few
 * degrees of over +-200,000 years. */
double lt_general_precession(double jd_tt) {
    /* Not a function-local static: its thread-safe initialisation would need
     * the C++ runtime, which C and WebAssembly callers don't link. */
    const Mat3 e0 = lt_ecliptic_matrix(J2000), e = lt_ecliptic_matrix(jd_tt);
    const Vec3 pole0 = {e0.m[2][0], e0.m[2][1], e0.m[2][2]};
    const Vec3 pole = {e.m[2][0], e.m[2][1], e.m[2][2]};
    const Vec3 n = unit(cross(pole0, pole));
    const double mean = 5028.796195 * lt_centuries(jd_tt) * ARCSEC;
    if (n.x == 0.0 && n.y == 0.0 && n.z == 0.0) return mean; /* the poles coincide */
    const Vec3 a = mat_vec(e, n), b = mat_vec(e0, n);
    return mean + std::remainder(std::atan2(a.y, a.x) - std::atan2(b.y, b.x) - mean,
                                 2.0 * PI);
}

}  // namespace

double mean_obliquity(double jd_tt) {
    const double T = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double seconds =
        84381.406 +
        T * (-46.836769 +
             T * (-0.0001831 +
                  T * (0.00200340 + T * (-0.000000576 - T * 0.0000000434))));
    const double w = long_term_weight(jd_tt);
    if (w == 0.0) return seconds * ARCSEC;
    if (w == 1.0) return lt_obliquity(jd_tt);
    return seconds * ARCSEC + w * (lt_obliquity(jd_tt) - seconds * ARCSEC);
}

/* General precession in longitude since J2000 (IAU 2006 p_A), radians. */
double general_precession(double jd_tt) {
    const double w = long_term_weight(jd_tt);
    if (w == 1.0) return lt_general_precession(jd_tt);
    const double T = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double p =
        T * (5028.796195 +
             T * (1.1054348 +
                  T * (0.00007964 + T * (-0.000023857 - T * 0.0000000383)))) *
        ARCSEC;
    if (w == 0.0) return p;
    return p + w * (lt_general_precession(jd_tt) - p);
}

namespace {

Mat3 compute_frame_76_to_06(double jd_tt, const Mat3& ecl76) {
    const double w = long_term_weight(jd_tt);
    if (w == 1.0) return mul(lt_ecliptic_matrix(jd_tt), transpose(ecl76));
    const double t = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double gamb =
        (-0.052928 +
         t * (10.556378 +
              t * (0.4932044 +
                   t * (-0.00031238 + t * (-0.000002788 + t * 0.0000000260))))) *
        ARCSEC;
    const double phib =
        (84381.412819 +
         t * (-46.811016 +
              t * (0.0511268 +
                   t * (0.00053289 + t * (-0.000000440 - t * 0.0000000176))))) *
        ARCSEC;
    const double psib =
        (-0.041775 +
         t * (5038.481484 +
              t * (1.5584175 +
                   t * (-0.00018522 + t * (-0.000026452 - t * 0.0000000148))))) *
        ARCSEC;
    Mat3 ecl06 = mul(rot3(-psib), mul(rot1(phib), rot3(gamb)));
    if (w != 0.0) {
        const Mat3 lt = lt_ecliptic_matrix(jd_tt);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                ecl06.m[i][j] += w * (lt.m[i][j] - ecl06.m[i][j]);
    }
    return mul(ecl06, transpose(ecl76));
}

struct FrameCache {
    bool valid = false;
    double jd = 0.0;
    bool has_76_06 = false;
    bool has_76_06_d = false;
    bool has_j2000 = false;
    bool has_j2000_d = false;
    Mat3 ecl76;
    Mat3 r76_06, rd76_06;
    Mat3 j2000, j2000_d, j2000_dd;
};
thread_local FrameCache g_frame;

FrameCache& frame_for(double jd_tt) {
    if (!g_frame.valid || g_frame.jd != jd_tt) {
        g_frame.valid = true;
        g_frame.jd = jd_tt;
        g_frame.has_76_06 = false;
        g_frame.has_76_06_d = false;
        g_frame.has_j2000 = false;
        g_frame.has_j2000_d = false;
        g_frame.ecl76 = compute_ecl76(jd_tt);
    }
    return g_frame;
}

}  // namespace

/* IAU 2000B nutation (and daily rate of dpsi): within ~1 mas of IAU 2000A
 * over 1995-2050 and a few mas over 1850-2150.  All 77 terms are combined
 * from the 5 base Delaunay angles by angle-addition (5 sincos calls). */
void nutation_with_rates(double jd_tt, double& dpsi, double& deps,
                         double& dpsi_dot, double& deps_dot) {
    if (g_nut.valid && g_nut.jd == jd_tt) {
        dpsi = g_nut.dpsi;
        deps = g_nut.deps;
        dpsi_dot = g_nut.dpsi_dot;
        deps_dot = g_nut.deps_dot;
        return;
    }
    const double T = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double turn = 1296000.0; /* arcsec */

    /* Delaunay arguments with their full polynomials (Simon et al. 1994,
     * IERS Conventions 2003 eq. 5.43).  IAU 2000B keeps only the linear
     * terms, which is enough near 2000 but not far from it: the node's
     * 7.5" T^2 alone put the nutation 1.4" off at 3000 BC and 7.8" at
     * 12,000 BC (against IAU 2000A).  Near 2000 the difference is below
     * 0.0001". */
    auto arg = [&](double c0, double c1, double c2, double c3, double c4, double& rate) {
        rate = (c1 + T * (2.0 * c2 + T * (3.0 * c3 + T * 4.0 * c4))) * ARCSEC / DAYS_PER_CENTURY;
        return std::fmod(c0 + T * (c1 + T * (c2 + T * (c3 + T * c4))), turn) * ARCSEC;
    };
    double l_rate, lp_rate, f_rate, d_rate, om_rate;
    const double l = arg(485868.249036, 1717915923.2178, 31.8792, 0.051635, -0.00024470, l_rate);
    const double lp = arg(1287104.79305, 129596581.0481, -0.5532, 0.000136, -0.00001149, lp_rate);
    const double f = arg(335779.526232, 1739527262.8478, -12.7512, -0.001037, 0.00000417, f_rate);
    const double d = arg(1072260.70369, 1602961601.2090, -6.3706, 0.006593, -0.00003169, d_rate);
    const double om = arg(450160.398036, -6962890.5431, 7.4722, 0.007702, -0.00005939, om_rate);

    CS tl[4], tlp[3], tf[3], td[5], tom[3];
    cs_table(l, tl, 3);
    cs_table(lp, tlp, 2);
    cs_table(f, tf, 2);
    cs_table(d, td, 4);
    cs_table(om, tom, 2);

    double dp = 0.0, de = 0.0, dp_dot = 0.0, de_dot = 0.0;
    for (int i = (int)(sizeof kNutation / sizeof kNutation[0]) - 1; i >= 0; --i) {
        const NutTerm& t = kNutation[i];
        CS cs = {1.0, 0.0};
        cs_combine(cs, tl, t.l);
        cs_combine(cs, tlp, t.lp);
        cs_combine(cs, tf, t.f);
        cs_combine(cs, td, t.d);
        cs_combine(cs, tom, t.om);
        const double ps = t.ps + t.pst * T;
        const double ec = t.ec + t.ect * T;
        dp += ps * cs.s + t.pc * cs.c;
        de += ec * cs.c + t.es * cs.s;
        const double rate = t.l * l_rate + t.lp * lp_rate + t.f * f_rate +
                            t.d * d_rate + t.om * om_rate;
        dp_dot += (t.pst / DAYS_PER_CENTURY) * cs.s +
                  rate * (ps * cs.c - t.pc * cs.s);
        de_dot += (t.ect / DAYS_PER_CENTURY) * cs.c +
                  rate * (-ec * cs.s + t.es * cs.c);
    }
    dpsi = dp * 1e-7 * ARCSEC - 0.135e-3 * ARCSEC;
    deps = de * 1e-7 * ARCSEC + 0.388e-3 * ARCSEC;
    dpsi_dot = dp_dot * 1e-7 * ARCSEC;
    deps_dot = de_dot * 1e-7 * ARCSEC;
    g_nut = {true, jd_tt, dpsi, deps, dpsi_dot, deps_dot};
}

void nutation_with_rate(double jd_tt, double& dpsi, double& deps,
                        double& dpsi_dot) {
    double deps_dot;
    nutation_with_rates(jd_tt, dpsi, deps, dpsi_dot, deps_dot);
}

double true_obliquity(double jd_tt) {
    double dpsi, deps;
    nutation(jd_tt, dpsi, deps);
    return mean_obliquity(jd_tt) + deps;
}

void nutation(double jd_tt, double& dpsi, double& deps) {
    double dpsi_dot;
    nutation_with_rate(jd_tt, dpsi, deps, dpsi_dot);
}

void precess_ecliptic_j2000_to_date(double jd_tt, double& lon, double& lat) {
    const Vec3 v = precess_j2000_to_date_vec(jd_tt, spherical_to_cartesian(lon, lat, 1.0));
    lon = normalize(std::atan2(v.y, v.x));
    lat = std::asin(v.z);
}

Vec3 precess_j2000_to_date_vec(double jd_tt, const Vec3& v) {
    FrameCache& fc = frame_for(jd_tt);
    if (!fc.has_j2000) {
        fc.j2000 = mul(fc.ecl76, kInvE0);
        fc.has_j2000 = true;
    }
    return mat_vec(fc.j2000, v);
}

void precess_j2000_to_date_state(double jd_tt, const State& in, State& out) {
    FrameCache& fc = frame_for(jd_tt);
    if (!fc.has_j2000) {
        fc.j2000 = mul(fc.ecl76, kInvE0);
        fc.has_j2000 = true;
    }
    if (!fc.has_j2000_d) {
        const double H = 1.0;
        const Mat3 mm = compute_j2000_to_date(jd_tt - H);
        const Mat3 mp = compute_j2000_to_date(jd_tt + H);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                fc.j2000_d.m[i][j] = (mp.m[i][j] - mm.m[i][j]) * (0.5 / H);
                fc.j2000_dd.m[i][j] =
                    (mp.m[i][j] + mm.m[i][j] - 2.0 * fc.j2000.m[i][j]) / (H * H);
            }
        fc.has_j2000_d = true;
    }
    const Vec3 mp = mat_vec(fc.j2000, in.p);
    const Vec3 mv = mat_vec(fc.j2000, in.v);
    const Vec3 ma = mat_vec(fc.j2000, in.a);
    const Vec3 dp = mat_vec(fc.j2000_d, in.p);
    const Vec3 dv = mat_vec(fc.j2000_d, in.v);
    const Vec3 ddp = mat_vec(fc.j2000_dd, in.p);
    out.p = mp;
    out.v = {mv.x + dp.x, mv.y + dp.y, mv.z + dp.z};
    out.a = {ma.x + 2.0 * dv.x + ddp.x, ma.y + 2.0 * dv.y + ddp.y,
             ma.z + 2.0 * dv.z + ddp.z};
}

void ecliptic_to_equatorial(double lon, double lat, double jd_tt, double* ra,
                            double* dec) {
    double dpsi, deps;
    nutation(jd_tt, dpsi, deps);
    const double eps = mean_obliquity(jd_tt) + deps;
    const double ce = std::cos(eps), se = std::sin(eps);
    const double sl = std::sin(lon), cl = std::cos(lon);
    const double sb = std::sin(lat), cb = std::cos(lat);
    const double x = cb * cl;
    const double y = ce * cb * sl - se * sb;
    const double z = se * cb * sl + ce * sb;
    *ra = normalize(std::atan2(y, x));
    *dec = std::asin(std::fmax(-1.0, std::fmin(1.0, z)));
}

void ecliptic_to_equatorial_speed(double lon, double lat, double lon_speed,
                                  double lat_speed, double jd_tt, double* ra,
                                  double* dec, double* ra_speed,
                                  double* dec_speed) {
    double dpsi, deps, dpsi_dot, deps_dot;
    nutation_with_rates(jd_tt, dpsi, deps, dpsi_dot, deps_dot);
    const double T = (jd_tt - J2000) / DAYS_PER_CENTURY;
    double eps_mean_dot =
        (-46.836769 +
         T * (-2.0 * 0.0001831 +
              T * (3.0 * 0.00200340 +
                   T * (-4.0 * 0.000000576 - 5.0 * 0.0000000434 * T)))) *
        ARCSEC / DAYS_PER_CENTURY;
    if (long_term_weight(jd_tt) != 0.0 || long_term_weight(jd_tt - 1.0) != 0.0 ||
        long_term_weight(jd_tt + 1.0) != 0.0)
        eps_mean_dot = (mean_obliquity(jd_tt + 1.0) - mean_obliquity(jd_tt - 1.0)) * 0.5;
    const double eps = mean_obliquity(jd_tt) + deps;
    const double eps_dot = eps_mean_dot + deps_dot;

    const double ce = std::cos(eps), se = std::sin(eps);
    const double sl = std::sin(lon), cl = std::cos(lon);
    const double sb = std::sin(lat), cb = std::cos(lat);

    const double xe = cb * cl, ye = cb * sl, ze = sb;
    const double x = xe;
    const double y = ce * ye - se * ze;
    const double z = se * ye + ce * ze;

    if (ra) *ra = normalize(std::atan2(y, x));
    if (dec) *dec = std::asin(std::fmax(-1.0, std::fmin(1.0, z)));

    if (ra_speed || dec_speed) {
        const double xed = -sb * cl * lat_speed - cb * sl * lon_speed;
        const double yed = -sb * sl * lat_speed + cb * cl * lon_speed;
        const double zed = cb * lat_speed;
        const double xd = xed;
        const double yd = ce * yed - se * zed - z * eps_dot;
        const double zd = se * yed + ce * zed + y * eps_dot;
        const double rho2 = x * x + y * y;
        if (rho2 > 0.0) {
            if (ra_speed) *ra_speed = (x * yd - y * xd) / rho2;
            if (dec_speed) *dec_speed = zd / std::sqrt(rho2);
        } else {
            if (ra_speed) *ra_speed = 0.0;
            if (dec_speed) *dec_speed = 0.0;
        }
    }
}

void equatorial_to_ecliptic(double ra, double dec, double jd_tt, double* lon,
                            double* lat) {
    double dpsi, deps;
    nutation(jd_tt, dpsi, deps);
    const double eps = mean_obliquity(jd_tt) + deps;
    const double ce = std::cos(eps), se = std::sin(eps);
    const double cd = std::cos(dec);
    const double x = cd * std::cos(ra);
    const double y = cd * std::sin(ra);
    const double z = std::sin(dec);
    const double yl = y * ce + z * se;
    const double zl = -y * se + z * ce;
    *lon = normalize(std::atan2(yl, x));
    *lat = std::asin(zl);
}

/*
 * IAU-1976 mean ecliptic of date -> IAU-2006 mean ecliptic of date.
 */
void frame_1976_to_2006_mats(double jd_tt, Mat3& r, Mat3& rd) {
    FrameCache& fc = frame_for(jd_tt);
    if (!fc.has_76_06) {
        fc.r76_06 = compute_frame_76_to_06(jd_tt, fc.ecl76);
        fc.has_76_06 = true;
    }
    if (!fc.has_76_06_d) {
        const double H = 1.0;
        const Mat3 rm = compute_frame_76_to_06(jd_tt - H, compute_ecl76(jd_tt - H));
        const Mat3 rp = compute_frame_76_to_06(jd_tt + H, compute_ecl76(jd_tt + H));
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                fc.rd76_06.m[i][j] = (rp.m[i][j] - rm.m[i][j]) * (0.5 / H);
        fc.has_76_06_d = true;
    }
    r = fc.r76_06;
    rd = fc.rd76_06;
}

Vec3 frame_1976_to_2006(double jd_tt, const Vec3& v) {
    FrameCache& fc = frame_for(jd_tt);
    if (!fc.has_76_06) {
        fc.r76_06 = compute_frame_76_to_06(jd_tt, fc.ecl76);
        fc.has_76_06 = true;
    }
    return mat_vec(fc.r76_06, v);
}

/* IAU 2006 GMST: the Earth rotation angle (from UT) plus the accumulated
 * precession in right ascension (Capitaine et al. 2003, in TT).  Outside
 * 1550-2650 the polynomial is kept.  Against the sidereal time consistent
 * with Vondrak's precession (ERFA's long-term matrix and the CIO locator
 * integrated along its pole) it is within 0.5" over AD 0-3000, 12" at
 * 3000 BC and AD 6000, 4' at 12,000 BC and 1 deg at AD 16,000: far below
 * Delta-T's uncertainty at those dates (hours). */
double gmst_degrees(double jd_ut) {
    const double d = jd_ut - J2000;
    const double era = 0.7790572732640 + 0.00273781191135448 * d +
                       (d - std::floor(d)) + std::floor(d);
    const double t = (eph_ut_to_tt(jd_ut) - J2000) / DAYS_PER_CENTURY;
    const double p = 0.014506 +
                     t * (4612.156534 +
                          t * (1.3915817 +
                               t * (-0.00000044 +
                                    t * (-0.000029956 - t * 0.0000000368))));
    return std::fmod(era, 1.0) * 360.0 + p / 3600.0;
}

double gast_degrees(double jd_ut) {
    const double jd_tt = eph_ut_to_tt(jd_ut);
    double dpsi, deps;
    nutation(jd_tt, dpsi, deps);
    const double ee = dpsi * std::cos(mean_obliquity(jd_tt) + deps);
    return gmst_degrees(jd_ut) + ee / DEG;
}

}  // namespace eph
