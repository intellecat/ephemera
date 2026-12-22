#ifndef EPH_INTERNAL_H
#define EPH_INTERNAL_H

#include <cmath>
#include <cstdint>
#include <cstring>

namespace eph {

constexpr double PI = 3.14159265358979323846;
constexpr double TWO_PI = 2.0 * PI;
constexpr double DEG = PI / 180.0;
constexpr double ARCSEC = DEG / 3600.0;

constexpr double J2000 = 2451545.0;

/* Fractional year of a Julian day (selects Delta-T): within 0.01 year of the
 * calendar year over 1550-2650. */
inline double year_of(double jd) { return 2000.0 + (jd - J2000) / 365.25; }
constexpr double DAYS_PER_CENTURY = 36525.0;
constexpr double DAYS_PER_MILLENNIUM = 365250.0;

constexpr double AU_KM = 149597870.7;
constexpr double AU_PER_LIGHT_DAY = 173.1446326846693; /* c in AU/day */

struct Vec3 {
    double x, y, z;
};

inline Vec3 operator-(const Vec3& a, const Vec3& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

inline double length(const Vec3& v) {
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

/* Reduce an angle to [0, 2pi). */
inline double normalize(double a) {
    a = std::fmod(a, TWO_PI);
    if (a < 0.0) a += TWO_PI;
    return a;
}

/* Branchless full-precision simultaneous sin/cos (< 1 ULP for |x| < 1e7,
 * Cody-Waite 3-part pi/2 reduction + degree 15/16 Taylor polynomials). */
inline void fast_sincos_unchecked(double x, double& s, double& c) {
    constexpr double kInvPio2 = 0.636619772367581343075535053490057448;
    constexpr double kP1 = 1.57079637050628662109375; /* 0x1.921fb6p+0 */
    constexpr double kP2 = -4.371138828673792886547744274139404296875e-8;
    constexpr double kP3 = -1.71512449944288288573222962272621353766e-15;
    const double dn = std::rint(x * kInvPio2);
    const int64_t q = static_cast<int64_t>(dn);
    const double r = ((x - dn * kP1) - dn * kP2) - dn * kP3;
    const double z = r * r;
    const double sp =
        -1.66666666666666657e-01 +
        z * (8.33333333333333322e-03 +
             z * (-1.98412698412698413e-04 +
                  z * (2.75573192239858925e-06 +
                       z * (-2.50521083854417202e-08 +
                            z * (1.60590438368216133e-10 -
                                 z * 7.64716373181981641e-13)))));
    const double cp =
        4.16666666666666644e-02 +
        z * (-1.38888888888888894e-03 +
             z * (2.48015873015873016e-05 +
                  z * (-2.75573192239858883e-07 +
                       z * (2.08767569878681002e-09 +
                            z * (-1.14707455977297245e-11 +
                                 z * 4.77947733238738529e-14)))));
    const double sr = r + r * z * sp;
    const double cr = 1.0 - 0.5 * z + z * z * cp;
    const double s0 = (q & 1) ? cr : sr;
    const double c0 = (q & 1) ? -sr : cr;
    s = (q & 2) ? -s0 : s0;
    c = (q & 2) ? -c0 : c0;
}

inline void fast_sincos(double x, double& s, double& c) {
    if (!(std::fabs(x) < 1.0e7)) {
        s = std::sin(x);
        c = std::cos(x);
        return;
    }
    fast_sincos_unchecked(x, s, c);
}

struct Mat3 {
    double m[3][3];
};

inline Vec3 mat_vec(const Mat3& r, const Vec3& v) {
    return {r.m[0][0] * v.x + r.m[0][1] * v.y + r.m[0][2] * v.z,
            r.m[1][0] * v.x + r.m[1][1] * v.y + r.m[1][2] * v.z,
            r.m[2][0] * v.x + r.m[2][1] * v.y + r.m[2][2] * v.z};
}

struct State {
    Vec3 p, v, a;
};

/* Simultaneous Clenshaw evaluation of sum_{k=0}^{n-1} c[k] T_k(u) and its
 * first two derivatives with respect to u. */
template <typename Real>
inline double chebyshev_eval_pva(const Real* c, int n, double u, double& d1,
                                 double& d2) {
    double b1 = 0.0, b2 = 0.0;
    double d1_1 = 0.0, d1_2 = 0.0;
    double d2_1 = 0.0, d2_2 = 0.0;
    const double u2 = 2.0 * u;
    for (int k = n - 1; k > 0; --k) {
        const double b0 = u2 * b1 - b2 + static_cast<double>(c[k]);
        const double p1 = 2.0 * b1 + u2 * d1_1 - d1_2;
        const double p2 = 4.0 * d1_1 + u2 * d2_1 - d2_2;
        b2 = b1;
        b1 = b0;
        d1_2 = d1_1;
        d1_1 = p1;
        d2_2 = d2_1;
        d2_1 = p2;
    }
    d1 = b1 + u * d1_1 - d1_2;
    d2 = 2.0 * d1_1 + u * d2_1 - d2_2;
    return u * b1 - b2 + static_cast<double>(c[0]);
}

/* Convert spherical (lon, lat, r) and their 1st/2nd time derivatives into
 * Cartesian position, velocity and acceleration. */
inline void spherical_to_state(double l, double l1, double l2, double b,
                               double b1, double b2, double r, double r1,
                               double r2, State& s) {
    const double sb = std::sin(b), cb = std::cos(b);
    const double sl = std::sin(l), cl = std::cos(l);
    const double rho = r * cb;
    const double rho1 = r1 * cb - r * sb * b1;
    const double rho2 = (r2 - r * b1 * b1) * cb - (2.0 * r1 * b1 + r * b2) * sb;
    const double z = r * sb;
    const double z1 = r1 * sb + r * cb * b1;
    const double z2 = (r2 - r * b1 * b1) * sb + (2.0 * r1 * b1 + r * b2) * cb;
    s.p = {rho * cl, rho * sl, z};
    s.v = {rho1 * cl - rho * sl * l1, rho1 * sl + rho * cl * l1, z1};
    const double a_rad = rho2 - rho * l1 * l1;
    const double a_tan = 2.0 * rho1 * l1 + rho * l2;
    s.a = {a_rad * cl - a_tan * sl, a_rad * sl + a_tan * cl, z2};
}

/* Convert Cartesian state to spherical (lon, lat, r) and 1st/2nd derivatives. */
inline void state_to_spherical(const State& s, double& l, double& l1,
                               double& l2, double& b, double& b1, double& b2,
                               double& r, double& r1, double& r2) {
    const double x = s.p.x, y = s.p.y, z = s.p.z;
    const double vx = s.v.x, vy = s.v.y, vz = s.v.z;
    const double ax = s.a.x, ay = s.a.y, az = s.a.z;
    const double rho2 = x * x + y * y;
    const double rho = std::sqrt(rho2);
    const double r2_sq = rho2 + z * z;
    r = std::sqrt(r2_sq);
    r1 = (x * vx + y * vy + z * vz) / r;
    r2 = (vx * vx + vy * vy + vz * vz + x * ax + y * ay + z * az - r1 * r1) / r;
    l = std::atan2(y, x);
    l1 = (x * vy - y * vx) / rho2;
    l2 = ((x * ay - y * ax) - 2.0 * l1 * (x * vx + y * vy)) / rho2;
    b = std::atan2(z, rho);
    const double rho1 = (x * vx + y * vy) / rho;
    b1 = (vz - z * r1 / r) / rho;
    b2 = (az - (vz * r1 + z * r2) / r + z * r1 * r1 / r2_sq - rho1 * b1) / rho;
}

/* The series below come from loaded data files (src/data.cpp); each
 * returns false when its data is not loaded. */

/* VSOP87D heliocentric spherical coordinates, mean ecliptic of date, with
 * the DE440 correction. */
bool vsop87_heliocentric(int planet, double jd_tt, double& lon, double& lat,
                         double& r);
bool vsop87_heliocentric_state(int planet, double jd_tt, State& s);

/* The truncated VSOP87D series under the residual table (no correction). */
bool vsop87_base(int planet, double jd_tt, double& lon, double& lat,
                 double& r);
bool vsop87_base_state(int planet, double jd_tt, State& s);

/* Small fitted DE440 corrections (Mercury..Neptune, Earth); src/correction.cpp. */
void apply_correction(int planet, double jd_tt, double& lon, double& lat,
                      double& r);
void apply_correction_pva(int planet, double jd_tt, double& lon, double& lon1,
                          double& lon2, double& lat, double& lat1, double& lat2,
                          double& r, double& r1, double& r2);

/* DE440 correction for the Moon (geocentric of date, AU); src/correction.cpp. */
void apply_moon_correction(double jd_tt, double& lon, double& lat, double& r);
void apply_moon_correction_pva(double jd_tt, double& lon, double& lon1,
                               double& lon2, double& lat, double& lat1,
                               double& lat2, double& r, double& r1, double& r2);

/* Optional residual table (src/compressed.cpp): DE440 minus the base
 * series, IAU-1976 ecliptic of date (AU), heliocentric for the planets and
 * the Earth, geocentric for the Moon, with its velocity and acceleration
 * (per day).  `base` tells whether the truncated series must be
 * added.  compressed_covers: the advertised date range. */
bool compressed_residual(int body, double jd, Vec3& p, Vec3& v, Vec3& a,
                         bool& base);
bool compressed_covers(double jd);

/* Body states computed by this thread: a deterministic measure of work,
 * for the tests' budgets (src/ephemeris.cpp). */
uint64_t& work_counter();

/* Frame helpers (src/frames.cpp). */
Vec3 spherical_to_cartesian(double lon, double lat, double r);
void cartesian_to_spherical(const Vec3& v, double& lon, double& lat, double& r);
void precess_ecliptic_j2000_to_date(double jd_tt, double& lon, double& lat);
double obliquity_iau1980(double jd_tt); /* native frame of the series */
double mean_obliquity(double jd_tt);    /* IAU 2006 (long-term outside
                                           1550-2650), output frame    */
double general_precession(double jd_tt); /* p_A since J2000, likewise  */
double true_obliquity(double jd_tt);    /* mean obliquity + deps        */
void nutation(double jd_tt, double& dpsi, double& deps);
void nutation_with_rate(double jd_tt, double& dpsi, double& deps,
                        double& dpsi_dot);
void nutation_with_rates(double jd_tt, double& dpsi, double& deps,
                         double& dpsi_dot, double& deps_dot);
void ecliptic_to_equatorial(double lon, double lat, double jd_tt, double* ra,
                            double* dec);
void ecliptic_to_equatorial_speed(double lon, double lat, double lon_speed,
                                  double lat_speed, double jd_tt, double* ra,
                                  double* dec, double* ra_speed,
                                  double* dec_speed);
void equatorial_to_ecliptic(double ra, double dec, double jd_tt, double* lon,
                            double* lat);

/* Greenwich mean / apparent sidereal time in degrees, from UT. */
double gmst_degrees(double jd_ut);
double gast_degrees(double jd_ut);

/* Rotate a vector from the series' native IAU-1976 mean ecliptic of date
 * to the IAU-2006 mean ecliptic of date used for all output. */
Vec3 frame_1976_to_2006(double jd_tt, const Vec3& v);
void frame_1976_to_2006_mats(double jd_tt, Mat3& r, Mat3& rd);

/* Rotate J2000 mean ecliptic (IAU-1980 obliquity) state to mean ecliptic
 * of date (IAU-1976). */
Vec3 precess_j2000_to_date_vec(double jd_tt, const Vec3& v);
void precess_j2000_to_date_state(double jd_tt, const State& in, State& out);

/* ELP2000-82B geocentric rectangular, J2000 ecliptic, km (src/elp.cpp):
 * the theory, and the truncated base under the residual table. */
bool elp_moon_j2000(double jd_tt, double& x, double& y, double& z);
bool elp_base_j2000(double jd_tt, double& x, double& y, double& z);
bool elp_moon_j2000_state(double jd_tt, State& s_au);
bool elp_base_j2000_state(double jd_tt, State& s_au);

/* Lunar position, geocentric mean ecliptic of date (src/moon.cpp). */
bool moon_position(double jd_tt, double& lon, double& lat, double& dist_au);
bool moon_state(double jd_tt, State& s);

/* Pluto heliocentric J2000 ecliptic (src/pluto.cpp). */
bool pluto_heliocentric_j2000(double jd_tt, double anchor, double& lon,
                              double& lat, double& r);
bool pluto_heliocentric_j2000_state(double jd_tt, State& s);

/* Chebyshev intervals t[0..nseg] with ncoef coefficients per coordinate
 * (asteroids, Pluto), evaluated at jd_tt in the interval containing anchor
 * (so finite differences around anchor do not straddle the small step
 * between intervals): false if anchor is outside them.
 * src/asteroids.cpp. */
bool chebyshev_body(const double* t, const float* c, int nseg, int ncoef,
                    double jd_tt, double anchor, Vec3& v);
bool chebyshev_body_state(const double* t, const float* c, int nseg, int ncoef,
                          double jd_tt, State& s);

/* Asteroids: heliocentric J2000 ecliptic rectangular (AU), idx 0..4
 * (Ceres, Pallas, Juno, Vesta, Chiron).  src/asteroids.cpp. */
bool asteroid_heliocentric(int idx, double jd_tt, double anchor, Vec3& v);
bool asteroid_heliocentric_state(int idx, double jd_tt, State& s);

/* Shared bit-stream reader for quantized Chebyshev bodies (src/compressed.cpp). */
int64_t read_signed_bits(const unsigned char* p, int64_t pos, int width);

/* Decode custom 16-bit float (1 sign + 6 exp bias 48 + 9 mantissa), branchless. */
inline float unpack_f16(uint16_t h) {
    const uint32_t mask = (h & 0x7FFFu) ? ~uint32_t(0) : uint32_t(0);
    const uint32_t u =
        mask & ((static_cast<uint32_t>(h & 0x8000u) << 16) |
                (static_cast<uint32_t>(((h >> 9) & 0x3Fu) + (127u - 48u)) << 23) |
                (static_cast<uint32_t>(h & 0x01FFu) << 14));
    float f;
    std::memcpy(&f, &u, sizeof(f));
    return f;
}

/* For the fixed stars (src/ephemeris.cpp): the Earth's heliocentric
 * position and velocity in the IAU-1976 ecliptic of date; a geocentric
 * vector of that frame reduced to IAU-2006 ecliptic longitude/latitude of
 * date (apparent: light deflection by the Sun, aberration with the Earth
 * velocity ev, nutation); and the mean ecliptic J2000 -> of date rotation
 * of the series. */
bool earth_heliocentric_state(double jd_tt, Vec3& p, Vec3& v);
bool earth_heliocentric_full_state(double jd_tt, State& e);
Vec3 deflect_sun(const Vec3& p, const Vec3& q, const Vec3& e_hat,
                 double earth_sun_au, double d_over_rb);
void reduce_direction(double jd_tt, bool apparent, const Vec3& g, const Vec3& e,
                      const Vec3& ev, double& lon, double& lat);
Vec3 ecliptic_j2000_to_date(double jd_tt, const Vec3& v);
bool position_apparent_nospeed_tt(int body, double jd_tt, double& lon,
                                  double& lat, double& dist);
bool position_geometric_nospeed_tt(int body, double jd_tt, double& lon,
                                   double& lat, double& dist);
bool topocentric_equatorial_nospeed(int body, double jd_tt, double jd_ut,
                                    double lon_obs, double lat_obs,
                                    double elev_obs, double& ra, double& dec,
                                    double& dist_au);
/* Apparent ecliptic longitude of a catalogue star (by Hipparcos number,
 * 0 for Galactic Center) without nutation, or NaN.  src/stars.cpp. */
double star_longitude_no_nutation(unsigned hip, double jd_tt);

/* Minor planets (src/minor.cpp): a loaded body id; the heliocentric
 * ecliptic-J2000 position/state (AU); H, G, radius (km), perihelion (AU). */
bool is_minor(int body);
bool minor_heliocentric(int body, double jd, Vec3& v);
bool minor_heliocentric_state(int body, double jd, State& s);
bool minor_info(int body, double& h, double& g, double& radius, double& q);

/* The Uranian points (src/uranian.cpp): heliocentric ecliptic of date
 * (AU), and geocentric positions. */
bool is_uranian(int body);
bool uranian_heliocentric(int body, double jd_tt, Vec3& v);
bool uranian_position(int body, double jd_tt, bool apparent, double& lon,
                      double& lat, double& dist);

}  // namespace eph

#endif
