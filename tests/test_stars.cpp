/* Fixed stars and the star-based ayanamsas.
 * Usage: test_stars <series data file> <star data file> */
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <cstring>

#include "ephemeris/ephemeris.h"
#include "load_data.h"
#include "stars_ref.h"

static const double R2D = 180.0 / 3.14159265358979323846;
static int g_fails = 0;

static void check(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        g_fails++;
    }
}

int main(int argc, char** argv) {
    check(eph_star_count() == 0 && eph_star_find("Regulus") == -1,
          "no stars before loading");
    if (!load_data_args(argc, argv)) return 1;

    /* Lookup. */
    const int regulus = eph_star_find("Regulus");
    check(regulus >= 0 && eph_star_find("regulus") == regulus &&
              eph_star_find("alf Leo") == regulus &&
              eph_star_find("Alpha Leo") == regulus &&
              eph_star_find("HIP 49669") == regulus &&
              std::strcmp(eph_star_designation(regulus), "alf Leo") == 0,
          "lookup by name, designation, HIP");
    check(eph_star_find("Asellus Australis") == eph_star_find("del Cnc"),
          "two-word names");
    check(eph_star_find("No Such Star") == -1 && eph_star_name(-1) == nullptr &&
              eph_star_find("HIP 4294999645") == -1 &&
              eph_star_find("HIP 99999999999999999") == -1,
          "unknown star and overflowing HIP");
    check(std::fabs(eph_star_magnitude(regulus) - 1.36) < 0.01, "magnitude");

    /* Apparent positions vs ERFA's space motion + Skyfield/DE440. */
    double worst = 0.0;
    for (const StarRef& r : kStarRef) {
        eph_position p;
        if (eph_star_position_apparent_tt(eph_star_find(r.name), r.jd_tt, &p) != 0) {
            std::printf("FAIL: %s\n", r.name);
            g_fails++;
            continue;
        }
        const double dl = std::remainder(p.longitude * R2D - r.lon, 360.0) *
                          std::cos(r.lat / R2D);
        worst = std::fmax(worst, std::hypot(dl, p.latitude * R2D - r.lat) * 3600.0);
    }
    std::printf("stars vs ERFA + Skyfield: max %.4f\"\n", worst);
    check(worst < 0.05, "star positions");

    /* Star-based ayanamsas (1600, 1900, 2000, 2050, 2500) from their
     * definitions: the star's apparent longitude (ERFA + Skyfield/DE440)
     * minus nutation minus its defined sidereal longitude. */
    double worst_ayan = 0.0;
    for (int m = 0; m < 7; ++m)
        for (int k = 0; k < 5; ++k) {
            const eph_ayanamsa_system s =
                (eph_ayanamsa_system)(EPH_AYANAMSA_TRUE_CITRA + m);
            const double d = std::fabs(eph_ayanamsa(s, kStarAyanamsaDates[k]) * R2D -
                                       kStarAyanamsaRef[m][k]) * 3600.0;
            worst_ayan = std::fmax(worst_ayan, d);
            if (d > 0.05) {
                std::printf("FAIL: %s off by %.3f\"\n", eph_ayanamsa_name(s), d);
                g_fails++;
            }
        }
    std::printf("star-based ayanamsas: max %.4f\"\n", worst_ayan);

    /* True Citra puts Spica at sidereal 180 degrees: when the Sun or the Moon
     * reaches that point it has the star's longitude, whatever the nutation
     * (dates over one 18.6-year cycle of it). */
    double worst_conj = 0.0;
    const int spica = eph_star_find("HIP 65474");
    for (int k = 0; k < 20; ++k)
        for (int body : {EPH_SUN, EPH_MOON}) {
            double t;
            eph_position b, s;
            if (eph_longitude_crossing_sidereal(body, 180.0 / R2D, EPH_AYANAMSA_TRUE_CITRA,
                                                2451545.0 + 365.0 * k, 1, 400, &t) != 0 ||
                eph_position_apparent_tt(body, t, &b) != 0 ||
                eph_star_position_apparent_tt(spica, t, &s) != 0) {
                check(false, "conjunction with Spica found");
                continue;
            }
            worst_conj = std::fmax(worst_conj, std::fabs(std::remainder(
                             (b.longitude - s.longitude) * R2D, 360.0)) * 3600.0);
        }
    std::printf("Sun and Moon at Spica, True Citra 180: max %.4f\"\n", worst_conj);
    check(worst_conj < 0.01, "sidereal 180 of True Citra is Spica");
    eph_unload_data();
    check(std::isnan(eph_ayanamsa(EPH_AYANAMSA_TRUE_CITRA, 2451545.0)),
          "star-based ayanamsa without data is NaN");

    if (g_fails == 0) std::printf("All star checks passed.\n");
    return g_fails == 0 ? 0 : 1;
}
