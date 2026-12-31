/* Event searches.  Usage: test_search <series data file> */
#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "ephemeris/ephemeris.h"
#include "load_data.h"

static const double D2R = 3.14159265358979323846 / 180.0;
static int g_fails = 0;

static void check(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        g_fails++;
    }
}

static double wrap(double a) { return std::remainder(a, 2 * 3.14159265358979323846); }

int main(int argc, char** argv) {
    if (!load_data_args(argc, argv)) return 1;
    eph_position p;

    /* Solar and lunar crossings (TT) vs JPL DE440 with Skyfield
     * (tools/make_search_reference.py). */
    const struct {
        double jd, lon, sun, moon;
    } ref[] = {
    {2461756.230099, 103.254195, 2461957.231758161, 2461782.119385233},
    {2455078.703751, 279.912270, 2455196.971830348, 2455101.262528104},
    {2457901.865740, 329.536843, 2458167.762648552, 2457919.892697950},
    {2461509.841230, 330.565546, 2461821.204449217, 2461526.208840692},
    {2440664.693362, 157.409280, 2440829.737409717, 2440666.556949975},
    {2452123.608174, 23.455511, 2452378.076380586, 2452131.735376221},
    {2440140.651267, 299.023717, 2440240.776474946, 2440157.584987245},
    {2464582.556107, 282.459547, 2464695.788852571, 2464609.616260689},
    };
    double worst_sun = 0.0, worst_moon = 0.0;
    for (const auto& r : ref) {
        double t;
        check(eph_longitude_crossing(EPH_SUN, r.lon * D2R, r.jd, 1, 400, &t) == 0,
              "solar crossing found");
        worst_sun = std::fmax(worst_sun, std::fabs(t - r.sun) * 86400.0);
        check(eph_longitude_crossing(EPH_MOON, r.lon * D2R, r.jd, 1, 40, &t) == 0,
              "lunar crossing found");
        worst_moon = std::fmax(worst_moon, std::fabs(t - r.moon) * 86400.0);
    }
    std::printf("Crossings vs DE440: Sun %.3f s, Moon %.3f s\n", worst_sun, worst_moon);
    /* Measured with eph-full.bin: 0.13 s and 0.015 s (~0.005" and 0.008"). */
    check(worst_sun < 0.3 && worst_moon < 0.05, "crossing times");

    /* Every found event is one, and searching back from just after it finds
     * it again. */
    for (int k = 0; k < 20; ++k) {
        const double jd = 2440000.0 + 1234.567 * k;
        const double target = (17.0 * k) * D2R;
        for (eph_body b : {EPH_SUN, EPH_MOON, EPH_MARS, EPH_JUPITER, EPH_TRUE_NODE}) {
            double t, back;
            if (eph_longitude_crossing(b, target, jd, 1, 7000, &t) != 0) {
                check(false, "crossing found");
                continue;
            }
            eph_position_apparent_tt(b, t, &p);
            check(t > jd && std::fabs(wrap(p.longitude - target)) < 1e-9,
                  "longitude at crossing");
            check(eph_longitude_crossing(b, target, t + 0.5, -1, 1.0, &back) == 0 &&
                      std::fabs(back - t) < 1e-6,
                  "backward search");
        }
        double t, lon;
        const int node = eph_node_crossing(EPH_MOON, jd, 1, 40, &t, &lon);
        eph_position_apparent_tt(EPH_MOON, t, &p);
        check(node >= 1 && std::fabs(p.latitude) < 1e-10 &&
                  (node == 1) == (p.latitude_speed > 0),
              "node crossing");
        const int st = eph_station(EPH_MERCURY, jd, 1, 200, &t);
        eph_position_apparent_tt(EPH_MERCURY, t, &p);
        eph_position after;
        eph_position_apparent_tt(EPH_MERCURY, t + 1.0, &after);
        check(st >= 1 && std::fabs(p.longitude_speed) < 1e-9 &&
                  (st == 1) == (after.longitude_speed < 0),
              "station");
    }

    /* Heliocentric crossing: Mars' heliocentric longitude. */
    {
        double t, lon;
        check(eph_heliocentric_crossing(EPH_MARS, 1.0, 2451545.0, 1, 700, &t) == 0 &&
                  eph_heliocentric_tt(EPH_MARS, t, &lon, nullptr, nullptr) == 0 &&
                  std::fabs(wrap(lon - 1.0)) < 1e-9,
              "heliocentric crossing");
    }

    /* No event in the window, bad arguments. */
    double t;
    check(eph_longitude_crossing(EPH_SUN, 0.0, 2451545.0, 1, 10, &t) == -1,
          "no crossing in 10 days");
    check(eph_longitude_crossing(EPH_SUN, 0.0, 2451545.0, 0, 400, &t) == -1,
          "direction 0 rejected");

    /* UT variant: the TT result shifted by Delta-T. */
    {
        double ut, tt;
        eph_longitude_crossing_ut(EPH_SUN, 0.0, 2460000.5, 1, 400, &ut);
        eph_longitude_crossing(EPH_SUN, 0.0, eph_ut_to_tt(2460000.5), 1, 400, &tt);
        check(std::fabs((tt - ut) * 86400.0 - eph_delta_t(2024.2)) < 0.5, "UT crossing");
    }

    /* Sidereal returns (Lahiri; natal 1990-06-15 14:30 New York = 18:30
     * UT): at the result, the longitude minus the nutation and the ayanamsa
     * then equals the natal sidereal longitude. */
    {
        auto offset = [](double t) {
            double dpsi, deps;
            eph_nutation(t, &dpsi, &deps);
            return eph_ayanamsa(EPH_AYANAMSA_LAHIRI, t) + dpsi;
        };
        const double natal = eph_ut_to_tt(eph_julian_date(1990, 6, 15.0 + 18.5 / 24));
        double worst = 0.0;
        const struct {
            eph_body body;
            double after, max_days;
        } cases[] = {{EPH_SUN, 300, 400}, {EPH_MOON, 20, 40}, {EPH_SATURN, 9000, 3000},
                     {EPH_JUPITER, 4000, 1000}};
        for (const auto& c : cases) {
            eph_position p0, p1;
            eph_position_apparent_tt(c.body, natal, &p0);
            const double sid = p0.longitude - offset(natal);
            double t;
            if (eph_longitude_crossing_sidereal(c.body, sid, EPH_AYANAMSA_LAHIRI,
                                                natal + c.after, 1, c.max_days, &t) != 0) {
                check(false, "sidereal return found");
                continue;
            }
            eph_position_apparent_tt(c.body, t, &p1);
            const double d = wrap(p1.longitude - offset(t) - sid);
            worst = std::fmax(worst, std::fabs(d) / D2R * 3600);
        }
        /* The custom form with Lahiri's own value matches, and the
         * heliocentric form finds Saturn's sidereal heliocentric return. */
        double t1, t2, th;
        eph_position p0;
        eph_position_apparent_tt(EPH_SUN, natal, &p0);
        const double a0 = eph_ayanamsa(EPH_AYANAMSA_LAHIRI, natal);
        eph_longitude_crossing_sidereal(EPH_SUN, p0.longitude - offset(natal), EPH_AYANAMSA_LAHIRI,
                                        natal + 300, 1, 400, &t1);
        eph_longitude_crossing_sidereal_custom(EPH_SUN, p0.longitude - offset(natal), natal, a0,
                                               natal + 300, 1, 400, &t2);
        double hl;
        eph_heliocentric_tt(EPH_SATURN, natal, &hl, nullptr, nullptr);
        const int rh = eph_heliocentric_crossing_sidereal(
            EPH_SATURN, hl - a0, EPH_AYANAMSA_LAHIRI, natal + 9000, 1, 3000, &th);
        double hl2;
        eph_heliocentric_tt(EPH_SATURN, th, &hl2, nullptr, nullptr);
        std::printf("Sidereal returns: worst %.5f\"\n", worst);
        check(worst < 0.01, "sidereal returns hit the natal sidereal longitude");
        check(std::fabs(t1 - t2) < 1e-6, "custom ayanamsa = system");
        check(rh == 0 && std::fabs(wrap(hl2 - eph_ayanamsa(EPH_AYANAMSA_LAHIRI, th) - (hl - a0))) <
                             0.01 / 3600 * D2R,
              "heliocentric sidereal return");
    }

    /* The UT forms: the TT event, in UT. */
    {
        const double ut = eph_julian_date(2026, 3, 1), tt = eph_ut_to_tt(ut);
        const double t0 = eph_julian_date(1900, 1, 1), v0 = 22.5 * D2R;
        double a, b, la, lb;
        auto same = [&](int ra, int rb, const char* what) {
            check(ra == rb && ra >= 0 && std::fabs(eph_tt_to_ut(a) - b) < 1e-8, what);
        };
        for (int dir : {1, -1}) {
            int ra = eph_station(EPH_MERCURY, tt, dir, 200, &a);
            same(ra, eph_station_ut(EPH_MERCURY, ut, dir, 200, &b), "eph_station_ut");
            ra = eph_node_crossing(EPH_MOON, tt, dir, 40, &a, &la);
            same(ra, eph_node_crossing_ut(EPH_MOON, ut, dir, 40, &b, &lb), "eph_node_crossing_ut");
            check(std::fabs(wrap(la - lb)) < 1e-9, "eph_node_crossing_ut longitude");
            ra = eph_heliocentric_crossing(EPH_MARS, 1.0, tt, dir, 800, &a);
            same(ra, eph_heliocentric_crossing_ut(EPH_MARS, 1.0, ut, dir, 800, &b),
                 "eph_heliocentric_crossing_ut");
            ra = eph_longitude_crossing_sidereal(EPH_SUN, 1.0, 0, tt, dir, 400, &a);
            same(ra, eph_longitude_crossing_sidereal_ut(EPH_SUN, 1.0, 0, ut, dir, 400, &b),
                 "eph_longitude_crossing_sidereal_ut");
            ra = eph_longitude_crossing_sidereal_custom(EPH_SUN, 1.0, t0, v0, tt, dir, 400, &a);
            same(ra, eph_longitude_crossing_sidereal_custom_ut(EPH_SUN, 1.0, t0, v0, ut, dir, 400, &b),
                 "eph_longitude_crossing_sidereal_custom_ut");
            ra = eph_heliocentric_crossing_sidereal(EPH_MARS, 1.0, 0, tt, dir, 800, &a);
            same(ra, eph_heliocentric_crossing_sidereal_ut(EPH_MARS, 1.0, 0, ut, dir, 800, &b),
                 "eph_heliocentric_crossing_sidereal_ut");
            ra = eph_heliocentric_crossing_sidereal_custom(EPH_MARS, 1.0, t0, v0, tt, dir, 800, &a);
            same(ra, eph_heliocentric_crossing_sidereal_custom_ut(EPH_MARS, 1.0, t0, v0, ut, dir, 800, &b),
                 "eph_heliocentric_crossing_sidereal_custom_ut");
        }
        b = 7.0;
        check(eph_station_ut(EPH_SUN, ut, 1, 200, &b) == -1 && b == 7.0 &&
                  eph_station_ut(EPH_MERCURY, ut, 1, 200, nullptr) == -1,
              "eph_station_ut without a result");
        eph_heliocentric_tt(EPH_MARS, tt, &a, nullptr, nullptr);
        eph_heliocentric_ut(EPH_MARS, ut, &b, nullptr, nullptr);
        check(a == b, "eph_heliocentric_ut");
    }

    if (g_fails == 0) std::printf("All search checks passed.\n");
    return g_fails == 0 ? 0 : 1;
}
