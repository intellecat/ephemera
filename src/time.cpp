#include "internal.h"

#include "../include/ephemeris/ephemeris.h"
#include "../data/delta_t_data.h"

namespace {

/* Espenak & Meeus' long-term extrapolation of Delta-T (seconds), used
 * after the yearly table (offset there to join it). */
double delta_t_polynomial(double y) {
    const double u = (y - 1820.0) / 100.0;
    return -20.0 + 32.0 * u * u;
}

/* Before the yearly table: Stephenson, Morrison & Hohenkerk's splines and
 * long-term parabola (data/delta_t_data.h). */
double delta_t_splines(double y) {
    using namespace eph::delta_t;
    if (y < kSplines[0].x0) {
        const double u = (y - 1825.0) / 100.0;
        return -320.0 + 32.5 * u * u;
    }
    int i = 0;
    while (i + 1 < kSplineCount && y >= kSplines[i].x1) ++i;
    const Spline& s = kSplines[i];
    const double u = (y - s.x0) / (s.x1 - s.x0);
    return s.a0 + u * (s.a1 + u * (s.a2 + u * s.a3));
}

/* Delta-T: yearly table (IERS observations, Stephenson et al. 2016) with
 * linear interpolation; before it the splines; after it Espenak & Meeus'
 * parabola, offset to join the table continuously. */
double delta_t_seconds(double y) {
    using namespace eph::delta_t;
    if (std::isnan(y)) return y; /* would index the table out of range */
    if (y < kFirstYear) return delta_t_splines(y);
    if (y >= kLastYear)
        return delta_t_polynomial(y) + kTable[kLastYear - kFirstYear] * 0.01 -
               delta_t_polynomial(kLastYear);
    const int i = static_cast<int>(std::floor(y)) - kFirstYear;
    const double f = y - std::floor(y);
    return (kTable[i] + f * (kTable[i + 1] - kTable[i])) * 0.01;
}

}  // namespace

extern "C" {

double eph_julian_date(int year, int month, double day) {
    if (month <= 2) {
        year -= 1;
        month += 12;
    }
    const bool gregorian =
        (year > 1582) || (year == 1582 && (month > 10 || (month == 10 && day >= 15.0)));
    const long A = year / 100;
    const long B = gregorian ? 2 - A + A / 4 : 0;
    return std::floor(365.25 * (year + 4716)) +
           std::floor(30.6001 * (month + 1)) + day + B - 1524.5;
}

void eph_calendar_date(double jd, int* year, int* month, double* day) {
    if (!(std::fabs(jd) < 1e11)) { /* NaN, infinite, or a year beyond int */
        if (year) *year = 0;
        if (month) *month = 0;
        if (day) *day = std::nan("");
        return;
    }
    const double z0 = jd + 0.5;
    double Z = std::floor(z0);
    const double F = z0 - Z;
    double A;
    if (Z < 2299161.0) {
        A = Z;
    } else {
        const double alpha = std::floor((Z - 1867216.25) / 36524.25);
        A = Z + 1.0 + alpha - std::floor(alpha / 4.0);
    }
    const double B = A + 1524.0;
    const double C = std::floor((B - 122.1) / 365.25);
    const double D = std::floor(365.25 * C);
    const double E = std::floor((B - D) / 30.6001);
    const int m = static_cast<int>(E < 14.0 ? E - 1.0 : E - 13.0);
    if (day) *day = B - D - std::floor(30.6001 * E) + F;
    if (month) *month = m;
    if (year) *year = static_cast<int>(m > 2 ? C - 4716.0 : C - 4715.0);
}

double eph_delta_t(double year) { return delta_t_seconds(year); }

double eph_tdb_minus_tt(double jd_tt) {
    /* Fairhead & Bretagnon (1990), as in USNO Circular 179; T in Julian
     * centuries from J2000.  Dominant terms, good to about 1 microsecond. */
    const double T = (jd_tt - 2451545.0) / 36525.0;
    return 0.001657 * std::sin(628.3076 * T + 6.2401) +
           0.000022 * std::sin(575.3385 * T + 4.2970) +
           0.000014 * std::sin(1256.6152 * T + 6.1969) +
           0.000005 * std::sin(606.9777 * T + 4.0212) +
           0.000005 * std::sin(52.9691 * T + 0.4444) +
           0.000002 * std::sin(21.3299 * T + 5.5431) +
           0.000010 * T * std::sin(628.3076 * T + 4.2490);
}

double eph_ut_to_tt(double jd_ut) {
    return jd_ut + delta_t_seconds(eph::year_of(jd_ut)) / 86400.0;
}

double eph_tt_to_ut(double jd_tt) {
    return jd_tt - delta_t_seconds(eph::year_of(jd_tt)) / 86400.0;
}

double eph_mean_obliquity(double jd_tt) { return eph::mean_obliquity(jd_tt); }

double eph_true_obliquity(double jd_tt) { return eph::true_obliquity(jd_tt); }

void eph_nutation(double jd_tt, double* dpsi, double* deps) {
    eph::nutation(jd_tt, *dpsi, *deps);
}

void eph_ecliptic_to_equatorial(double lon, double lat, double jd_tt,
                                double* ra, double* dec) {
    eph::ecliptic_to_equatorial(lon, lat, jd_tt, ra, dec);
}

void eph_ecliptic_to_equatorial_speed(double lon, double lat,
                                      double lon_speed, double lat_speed,
                                      double jd_tt, double* ra, double* dec,
                                      double* ra_speed, double* dec_speed) {
    eph::ecliptic_to_equatorial_speed(lon, lat, lon_speed, lat_speed, jd_tt,
                                      ra, dec, ra_speed, dec_speed);
}

const char* eph_body_name(int body) {
    if (body >= EPH_MINOR_BASE) {
        const char* name = eph_minor_name(body - EPH_MINOR_BASE);
        return name ? name : "?";
    }
    switch (body) {
        case EPH_MERCURY: return "Mercury";
        case EPH_VENUS:   return "Venus";
        case EPH_EARTH:   return "Earth";
        case EPH_MARS:    return "Mars";
        case EPH_JUPITER: return "Jupiter";
        case EPH_SATURN:  return "Saturn";
        case EPH_URANUS:  return "Uranus";
        case EPH_NEPTUNE: return "Neptune";
        case EPH_PLUTO:   return "Pluto";
        case EPH_SUN:     return "Sun";
        case EPH_MOON:    return "Moon";
        case EPH_CERES:   return "Ceres";
        case EPH_PALLAS:  return "Pallas";
        case EPH_JUNO:    return "Juno";
        case EPH_VESTA:   return "Vesta";
        case EPH_CHIRON:  return "Chiron";
        case EPH_MEAN_NODE:   return "Mean Node";
        case EPH_TRUE_NODE:   return "True Node";
        case EPH_MEAN_LILITH: return "Mean Lilith";
        case EPH_OSCU_LILITH: return "Osc. Lilith";
        case EPH_CUPIDO:      return "Cupido";
        case EPH_HADES:       return "Hades";
        case EPH_ZEUS:        return "Zeus";
        case EPH_KRONOS:      return "Kronos";
        case EPH_APOLLON:     return "Apollon";
        case EPH_ADMETOS:     return "Admetos";
        case EPH_VULKANUS:    return "Vulkanus";
        case EPH_POSEIDON:    return "Poseidon";
        default:          return "?";
    }
}

}  // extern "C"
