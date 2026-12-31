// Hostile inputs: NaN, infinite and huge dates, the poles, invalid latitudes,
// bad body/event/flag values and null pointers.  Nothing may crash or read out
// of bounds; run under AddressSanitizer + UBSan (make sanitize).
#include <cmath>
#include <cstdio>
#include <limits>
#include <initializer_list>
#include "ephemeris/ephemeris.h"
int main(int argc, char** argv) {
    for (int i = 1; i < argc; i++) eph_load_file(argv[i]);
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = INFINITY;
    double jds[] = {2451545.0, nan, inf, -inf, 0.0, -1e7, 1e9, 2378496.5, 2817152.5, 1e300};
    double lats[] = {0, 1.5707963267948966, -1.5707963267948966, 1.5707963, nan, 2.0, -inf};
    double lons[] = {0, 3.14159, -3.14159, 100.0, nan, inf};
    double alts[] = {0, -0.10471975511965977, -0.2, 1.5, -1.6, nan, inf};
    long calls = 0; volatile double sink = 0;
    for (double jd : jds) for (double lat : lats) for (double lon : lons) {
        eph_observer o = {lon, lat, (calls % 3) ? 0.0 : 9000.0};
        double out = 0; eph_horizontal h;
        for (int b : {9, 10, 0, 15, 17, 20, 1000, -1, 999999}) for (int ev = -1; ev <= 4; ev++) for (double ha : alts) for (int fl : {0, 1, 2, 4, 5, 7, -1}) {
            if ((calls++ & 15) != 0 && !(b == 9 || b == 10)) continue;
            sink += eph_rise_set_ut(b, ev, jd, &o, fl, ha, (calls & 1) ? 0.0 : -5.0, (calls & 2) ? -300.0 : 40.0, &out) + out;
        }
        for (int b : {9, 10, 5, -3, 50000}) { sink += eph_horizontal_ut(b, jd, &o, 1013.25, 10, &h) + h.altitude; sink += eph_horizontal_tt(b, jd, jd, &o, nan, nan, &h); }
        for (int s : {0, 100, 410, 411, -1, 1 << 30}) { sink += eph_star_horizontal_ut(s, jd, &o, 0, 10, &h); for (int ev = 0; ev < 4; ev++) sink += eph_star_rise_set_ut(s, ev, jd, &o, 0, 0, 0, 10, &out); }
        sink += eph_refraction(lat, lon, jd) + eph_refraction(alts[calls % 7], 0, 10);
        double az, al; eph_equatorial_to_horizontal(lon, lat, jd, &o, &az, &al); sink += az + al;
        eph_equatorial_to_horizontal(lon, lat, jd, nullptr, &az, &al); eph_equatorial_to_horizontal(lon, lat, jd, &o, nullptr, nullptr);
        if (lon == 0) {
            eph_solar_eclipse se; eph_local_solar_eclipse le; eph_local_eclipse_state st; eph_lunar_eclipse lu; double la, lo, w;
            for (int dir : {1, -1, 0, 7}) {
                sink += eph_solar_eclipse_next_ut(jd, dir, &se) + eph_lunar_eclipse_next_ut(jd, dir, &lu);
                sink += eph_solar_eclipse_local_ut(jd, &o, dir, 0, &le) + eph_solar_eclipse_local_ut(jd, &o, dir, 1, &le) + eph_solar_eclipse_local(jd, &o, dir, 3, &le);
            }
            eph_occultation oc; eph_local_occultation ol;
            for (int b : {1, 4, 9, 10, 11, 15, -1, 999999}) for (double days : {40.0, 7300.0, HUGE_VAL, nan, -1.0}) {
                if (days > 1e4 && b != 4) continue;
                sink += eph_occultation_next_ut(b, jd, 1, days, &oc) + eph_star_occultation_next_ut(b, jd, -1, days, &oc);
                sink += eph_occultation_local_ut(b, jd, &o, -1, days, 0, &ol) + eph_star_occultation_local_ut(b, jd, &o, 1, days, 1, &ol);
            }
            sink += eph_solar_eclipse_where_ut(jd, &la, &lo, &w) + eph_solar_eclipse_where(jd, &la, &lo, nullptr) + eph_solar_eclipse_how_ut(jd, &o, &st);
            for (int b : {0, 5, 9, 10, 15, 1000, -1, 999999}) for (double days : {40.0, nan, -1.0}) {
                sink += eph_station_ut(b, jd, 1, days, &la) + eph_node_crossing_ut(b, jd, -1, days, &la, nullptr);
                sink += eph_heliocentric_crossing_ut(b, lon, jd, 1, days, &la) + eph_heliocentric_ut(b, jd, &la, &lo, &w);
            }
            double ra, dec, dra, ddec; eph_ecliptic_to_equatorial_speed(lon, lat, 0.01, 0.001, jd, &ra, &dec, &dra, &ddec); sink += eph_true_obliquity(jd);
        }
    }
    printf("All hostile-input checks passed (%ld combinations).\n", calls);
    return 0;
}
