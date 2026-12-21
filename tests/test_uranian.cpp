/* The Uranian points against Witte's printed ephemeris (as reproduced in
 * Neely's Table II, Matrix VII, 1980: the positions of the annual solar
 * conjunctions, where heliocentric and geocentric longitude coincide, in
 * the ecliptic of date), Neely's computed latitudes for the inclined
 * Hades and Cupido; the geocentric positions are the heliocentric ones seen
 * from the Earth, and they work with the searches like the bodies. */
#include <cmath>
#include <cstdio>
#include <string_view>

#include "ephemeris/ephemeris.h"
#include "load_data.h"

namespace {

const double R2D = 180.0 / M_PI;
int fails = 0;

void check(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        fails++;
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (!load_data_args(argc, argv)) return 1;
    for (int k = 0; k < 8; ++k) {
        static const char* kNames[8] = {"Cupido", "Hades", "Zeus", "Kronos",
                                        "Apollon", "Admetos", "Vulkanus", "Poseidon"};
        check(std::string_view(eph_body_name((eph_body)(EPH_CUPIDO + k))) == kNames[k], "name");
    }
    /* Witte's ephemeris: body, JD of the conjunction, printed position (to
     * 1'), and Neely's latitude where the orbit is inclined (else 99).
     * Neely's fit: within 0.035 deg; the printed values are rounded to 1'. */
    static const struct {
        int body;
        double jd, lon, lat;
    } kWitte[] = {
        {EPH_KRONOS, 2217866.83, 358 + 8 / 60.0, 99},   /* 1360: 28 Pisces 08    */
        {EPH_KRONOS, 2269102.45, 96 + 23 / 60.0, 99},   /* 1500: 06 Cancer 23    */
        {EPH_KRONOS, 2305700.12, 167 + 1 / 60.0, 99},   /* 1600: 17 Virgo 01     */
        {EPH_KRONOS, 2342295.69, 237 + 57 / 60.0, 99},  /* 1700: 27 Scorpio 57   */
        {EPH_KRONOS, 2378523.48, 307 + 54 / 60.0, 99},  /* 1800: 07 Aquarius 54  */
        {EPH_KRONOS, 2415117.97, 18 + 10 / 60.0, 99},   /* 1900: 18 Aries 10     */
        {EPH_KRONOS, 2433416.08, 53 + 12 / 60.0, 99},   /* 1950: 23 Taurus 12    */
        {EPH_CUPIDO, 2214282.34, 64 + 4 / 60.0, -0.92}, /* 1350: 04 Gemini 04    */
        {EPH_CUPIDO, 2415209.08, 105 + 54 / 60.0, -0.44}, /* 1900: 15 Cancer 54  */
        {EPH_CUPIDO, 2429876.20, 161 + 1 / 60.0, 0.55}, /* 1940: 11 Virgo 01     */
        {EPH_HADES, 2214362.84, 141.02, -0.23},         /* 1350 (decimal column) */
        {EPH_HADES, 2218025.71, 151.12, -0.05},         /* 1360                  */
        {EPH_HADES, 2415076.99, 337.45, 0.07},          /* 1900                  */
        {EPH_HADES, 2429727.67, 18.18, -0.62},          /* 1940                  */
        {EPH_HADES, 2435588.18, 34.45, -0.83},          /* 1956                  */
    };
    for (const auto& w : kWitte) {
        double lon, lat, r;
        if (eph_heliocentric_tt(w.body, w.jd, &lon, &lat, &r) != 0) {
            check(false, "heliocentric");
            continue;
        }
        const double dl = std::remainder(lon * R2D - w.lon, 360.0);
        if (std::fabs(dl) > 0.035 + 0.5 / 60) {
            std::printf("%s at JD %.2f: %.4f vs Witte's %.4f\n", eph_body_name((eph_body)w.body),
                        w.jd, lon * R2D, w.lon);
            check(false, "longitude vs Witte's ephemeris");
        }
        if (w.lat != 99 && std::fabs(lat * R2D - w.lat) > 0.006) {
            std::printf("%s at JD %.2f: latitude %.3f vs Neely's %.2f\n",
                        eph_body_name((eph_body)w.body), w.jd, lat * R2D, w.lat);
            check(false, "latitude vs Neely's table");
        }
    }
    /* Geocentric = heliocentric - Earth (geometric). */
    for (int k = 0; k < 8; ++k) {
        const eph_body b = (eph_body)(EPH_CUPIDO + k);
        const double jd = 2461323.5;
        eph_position g, sun;
        double lon, lat, r;
        if (eph_position_tt(b, jd, &g) != 0 || eph_position_tt(EPH_SUN, jd, &sun) != 0 ||
            eph_heliocentric_tt(b, jd, &lon, &lat, &r) != 0) {
            check(false, "geocentric position");
            continue;
        }
        const double hx = r * std::cos(lat) * std::cos(lon), hy = r * std::cos(lat) * std::sin(lon),
                     hz = r * std::sin(lat);
        const double sx = sun.distance * std::cos(sun.latitude) * std::cos(sun.longitude),
                     sy = sun.distance * std::cos(sun.latitude) * std::sin(sun.longitude),
                     sz = sun.distance * std::sin(sun.latitude);
        const double gx = hx + sx, gy = hy + sy, gz = hz + sz;
        const double dl = std::remainder(std::atan2(gy, gx) - g.longitude, 2 * M_PI) * R2D * 3600;
        const double db = (std::asin(gz / std::sqrt(gx * gx + gy * gy + gz * gz)) - g.latitude) *
                          R2D * 3600;
        check(std::fabs(dl) < 0.01 && std::fabs(db) < 0.01, "geocentric = heliocentric - Earth");
        /* Apparent = geometric + aberration (< 21") + nutation (< 18"). */
        eph_position a;
        eph_position_apparent_tt(b, jd, &a);
        check(std::fabs(std::remainder(a.longitude - g.longitude, 2 * M_PI)) * R2D * 3600 < 40,
              "apparent vs geometric");
    }
    /* Searches: Cupido stations twice a year, from the Earth's motion. */
    double t1, t2;
    const int s1 = eph_station(EPH_CUPIDO, 2461323.5, 1, 400, &t1);
    const int s2 = eph_station(EPH_CUPIDO, t1 + 1, 1, 400, &t2);
    check(s1 > 0 && s2 > 0 && s1 != s2 && t2 - t1 > 100 && t2 - t1 < 260, "Cupido stations");
    double tc;
    check(eph_longitude_crossing(EPH_KRONOS, 0.0, 2461323.5, 1, 365.25 * 400, &tc) == 0,
          "Kronos reaches 0 Aries");

    if (fails == 0) std::printf("All Uranian checks passed.\n");
    return fails == 0 ? 0 : 1;
}
