/* Tests for 0.6.0 frame conveniences, atmospheric refraction, horizontal
 * coordinates (azimuth/altitude), and rise/set/transit calculations. */
#include <cmath>
#include <cstdio>

#include "ephemeris/ephemeris.h"
#include "load_data.h"

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg = kPi / 180.0;
int failures = 0;

void check(bool cond, const char* msg) {
    if (!cond) {
        std::printf("FAIL: %s\n", msg);
        ++failures;
    }
}

double wrap_pm_pi(double x) {
    x = std::fmod(x + kPi, 2.0 * kPi);
    if (x < 0.0) x += 2.0 * kPi;
    return x - kPi;
}

}  // namespace

int main(int argc, char** argv) {
    if (!load_data_args(argc, argv)) return 1;

    /* 1. True obliquity = mean obliquity + deps. */
    {
        const double jd = eph_julian_date(2026, 6, 21.5);
        double dpsi = 0.0, deps = 0.0;
        eph_nutation(jd, &dpsi, &deps);
        const double te = eph_true_obliquity(jd);
        const double me = eph_mean_obliquity(jd);
        check(std::fabs(te - (me + deps)) < 1e-14,
              "eph_true_obliquity == mean_obliquity + deps");
    }

    /* 2. Equatorial coordinates with daily speeds vs central finite difference. */
    {
        const double jd = eph_julian_date(2026, 3, 15.0);
        const eph_body bodies[] = {EPH_SUN, EPH_MOON, EPH_MERCURY, EPH_MARS,
                                   EPH_JUPITER, EPH_PLUTO};
        for (eph_body b : bodies) {
            eph_position p, pm, pp;
            const double h = 1e-3;
            check(eph_position_apparent_tt(b, jd, &p) == 0 &&
                      eph_position_apparent_tt(b, jd - h, &pm) == 0 &&
                      eph_position_apparent_tt(b, jd + h, &pp) == 0,
                  "positions for equatorial speed check");
            double ra, dec, ra_s, dec_s;
            eph_ecliptic_to_equatorial_speed(p.longitude, p.latitude,
                                             p.longitude_speed, p.latitude_speed,
                                             jd, &ra, &dec, &ra_s, &dec_s);
            double ra0, dec0, ra1, dec1, ra2, dec2;
            eph_ecliptic_to_equatorial(p.longitude, p.latitude, jd, &ra0, &dec0);
            eph_ecliptic_to_equatorial(pm.longitude, pm.latitude, jd - h, &ra1, &dec1);
            eph_ecliptic_to_equatorial(pp.longitude, pp.latitude, jd + h, &ra2, &dec2);
            const double num_ra_s = wrap_pm_pi(ra2 - ra1) / (2.0 * h);
            const double num_dec_s = (dec2 - dec1) / (2.0 * h);
            const double as = 180.0 / kPi * 3600.0;
            check(std::fabs(ra - ra0) < 1e-12 && std::fabs(dec - dec0) < 1e-12,
                  "equatorial_speed matches ecliptic_to_equatorial position");
            check(std::fabs(ra_s - num_ra_s) * as < 0.05 &&
                      std::fabs(dec_s - num_dec_s) * as < 0.05,
                  "equatorial daily speeds match numerical derivative within 0.05\"/d");
        }
    }

    /* 3. Atmospheric refraction properties. */
    {
        const double r90 = eph_refraction(90.0 * kDeg, 0.0, 10.0);
        const double r45 = eph_refraction(45.0 * kDeg, 0.0, 10.0) / kDeg * 60.0;
        const double r0 = eph_refraction(0.0, 0.0, 10.0) / kDeg * 60.0;
        const double rm057 = eph_refraction(-0.57 * kDeg, 0.0, 10.0) / kDeg * 60.0;
        const double rm10 = eph_refraction(-10.0 * kDeg, 0.0, 10.0);
        check(std::fabs(r90) < 1e-7, "refraction at zenith ~0");
        check(r45 > 0.9 && r45 < 1.1, "refraction at 45 deg ~1.0'");
        check(r0 > 28.0 && r0 < 30.5, "refraction at true alt 0 deg ~29'");
        check(rm057 > 33.5 && rm057 < 35.5, "refraction at apparent horizon ~34'");
        check(rm10 == 0.0, "refraction well below horizon is 0");
        /* Strict monotonicity of h + R(h) across the horizon region. */
        double prev = -100.0;
        for (int i = -60; i <= 900; ++i) {
            const double h = (i * 0.1) * kDeg;
            const double app = h + eph_refraction(h, 0.0, 10.0);
            check(app > prev, "apparent altitude strictly increasing");
            prev = app;
        }
    }

    /* 4. Horizontal coordinates & rise/set/transit self-consistency. */
    {
        /* Greenwich, 2026-06-21 (summer solstice):
         * Sunrise ~03:43 UT, transit ~12:02 UT (Az 180 deg, Alt ~62 deg),
         * Sunset ~20:21 UT. */
        const eph_observer greenwich = {0.0, 51.4769 * kDeg, 0.0};
        const double jd0 = eph_julian_date(2026, 6, 21.0);
        double t_rise = 0, t_set = 0, t_up = 0, t_lo = 0, t_civ = 0;
        check(eph_rise_set_ut(EPH_SUN, EPH_RISE, jd0, &greenwich,
                              EPH_RISE_DISC_UPPER, 0.0, 0.0, 10.0, &t_rise) == 0,
              "Sun rise found");
        check(eph_rise_set_ut(EPH_SUN, EPH_UPPER_TRANSIT, jd0, &greenwich,
                              0, 0.0, 0.0, 10.0, &t_up) == 0,
              "Sun upper transit found");
        check(eph_rise_set_ut(EPH_SUN, EPH_SET, jd0, &greenwich,
                              EPH_RISE_DISC_UPPER, 0.0, 0.0, 10.0, &t_set) == 0,
              "Sun set found");
        check(eph_rise_set_ut(EPH_SUN, EPH_LOWER_TRANSIT, jd0, &greenwich,
                              0, 0.0, 0.0, 10.0, &t_lo) == 0,
              "Sun lower transit found");
        check(eph_rise_set_ut(EPH_SUN, EPH_RISE, jd0, &greenwich,
                              EPH_RISE_DISC_CENTER, -6.0 * kDeg, 0.0, 10.0,
                              &t_civ) == 0,
              "Civil dawn found");
        const double hr_rise = (t_rise - jd0) * 24.0;
        const double hr_up = (t_up - jd0) * 24.0;
        const double hr_set = (t_set - jd0) * 24.0;
        const double hr_civ = (t_civ - jd0) * 24.0;
        check(hr_civ > 2.5 && hr_civ < hr_rise, "civil dawn precedes sunrise");
        check(hr_rise > 3.5 && hr_rise < 4.0, "Greenwich solstice sunrise ~03:43 UT");
        check(hr_up > 11.9 && hr_up < 12.2, "Greenwich solstice transit ~12:02 UT");
        check(hr_set > 20.1 && hr_set < 20.6, "Greenwich solstice sunset ~20:21 UT");

        /* Check Sun altitude & azimuth at rise, transit, set. */
        eph_horizontal h_rise, h_up, h_set;
        check(eph_horizontal_ut(EPH_SUN, t_rise, 2026.47, &greenwich, 0, 10, &h_rise) == 0 &&
                  eph_horizontal_ut(EPH_SUN, t_up, 2026.47, &greenwich, 0, 10, &h_up) == 0 &&
                  eph_horizontal_ut(EPH_SUN, t_set, 2026.47, &greenwich, 0, 10, &h_set) == 0,
              "eph_horizontal_ut succeeds");
        /* At upper-limb sunrise, refraction is evaluated at the limb altitude
         * (alt + sd) + R(alt + sd) == 0, so Sun center true altitude is ~-0.836 deg
         * (almanac standard -0.833 deg), NOT -0.90 deg. */
        check(std::fabs(h_rise.altitude / kDeg + 0.836) < 0.015,
              "Sun true center altitude at upper-limb rise matches almanac (~-0.836 deg)");
        check(std::fabs(h_set.altitude / kDeg + 0.836) < 0.015,
              "Sun true center altitude at upper-limb set matches almanac (~-0.836 deg)");
        check(h_rise.azimuth / kDeg > 40.0 && h_rise.azimuth / kDeg < 55.0,
              "Sun solstice rise azimuth in NE");
        check(std::fabs(h_up.azimuth / kDeg - 180.0) < 0.05 &&
                  h_up.altitude / kDeg > 61.5 && h_up.altitude / kDeg < 62.5,
              "Sun at transit due South at ~62 deg");
        check(h_set.azimuth / kDeg > 305.0 && h_set.azimuth / kDeg < 320.0,
              "Sun solstice set azimuth in NW");

        /* Moon & Jupiter rise/set on 2026-06-21 at Greenwich. */
        double mr = 0, ms = 0, jr = 0;
        check(eph_rise_set_ut(EPH_MOON, EPH_RISE, jd0, &greenwich,
                              EPH_RISE_DISC_UPPER, 0.0, 0.0, 10.0, &mr) == 0 &&
                  eph_rise_set_ut(EPH_MOON, EPH_SET, jd0, &greenwich,
                                  EPH_RISE_DISC_UPPER, 0.0, 0.0, 10.0, &ms) == 0 &&
                  eph_rise_set_ut(EPH_JUPITER, EPH_RISE, jd0, &greenwich,
                                  EPH_RISE_DISC_CENTER, 0.0, 0.0, 10.0, &jr) == 0,
              "Moon and Jupiter rise/set found");

        /* Polar day (midnight Sun at Tromso 69.65 N on 2026-06-21): no sunrise/sunset! */
        const eph_observer tromso = {18.9553 * kDeg, 69.6492 * kDeg, 0.0};
        double tr = 0;
        check(eph_rise_set_ut(EPH_SUN, EPH_RISE, jd0, &tromso,
                              EPH_RISE_DISC_UPPER, 0.0, 0.0, 10.0, &tr) == 1,
              "Tromso midnight Sun returns 1 (circumpolar)");

        /* Star horizontal & rise/set (Sirius, if stars file loaded). */
        const int sirius = eph_star_find("Sirius");
        if (sirius >= 0) {
            eph_horizontal hs;
            double sr = 0;
            check(eph_star_horizontal_ut(sirius, jd0, 2026.47, &greenwich, 0, 10, &hs) == 0 &&
                      eph_star_rise_set_ut(sirius, EPH_RISE, jd0, &greenwich,
                                           EPH_RISE_DISC_CENTER, 0.0, 0.0, 10.0, &sr) == 0,
                  "Sirius horizontal & rise found");
            const int polaris = eph_star_find("Polaris");
            if (polaris >= 0) {
                check(eph_star_rise_set_ut(polaris, EPH_RISE, jd0, &greenwich,
                                           EPH_RISE_DISC_CENTER, 0.0, 0.0, 10.0, &sr) == 1,
                      "Polaris at Greenwich is circumpolar (returns 1)");
            }
        }
    }

    /* Bad arguments return -1, not "no event" (1). */
    {
        const double nan = std::nan("");
        double t = 0.0;
        eph_observer bad = {0.0, nan, 0.0};
        eph_observer good = {0.0, 0.9, 0.0};
        check(eph_rise_set_ut(EPH_SUN, EPH_RISE, 2461042.0, &bad, 0, 0.0, 0.0, 10.0, &t) == -1,
              "rise/set with a NaN latitude is -1");
        bad = {nan, 0.9, 0.0};
        check(eph_rise_set_ut(EPH_SUN, EPH_RISE, 2461042.0, &bad, 0, 0.0, 0.0, 10.0, &t) == -1,
              "rise/set with a NaN longitude is -1");
        check(eph_rise_set_ut(EPH_SUN, EPH_RISE, nan, &good, 0, 0.0, 0.0, 10.0, &t) == -1,
              "rise/set at a NaN date is -1");
    }

    if (failures == 0) std::printf("All horizon & rise/set checks passed.\n");
    return failures ? 1 : 0;
}
