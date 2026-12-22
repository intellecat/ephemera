/* Long-term precession and Delta-T (outside 1550-2650), against ERFA and
 * Skyfield (tests/long_term_ref.h), and continuity where the models meet.
 *
 * The frame check is white-box (src/internal.h): no public function
 * rotates a fixed vector into the ecliptic of date.  The rest uses the
 * public API.
 *
 * Usage: test_long_term data/eph-full.bin [data/de441/de441-m2000.bin
 *        data/de441/de441-m1000.bin]  (the DE441 files add the eclipse checks) */
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
#include <initializer_list>

#include "../src/internal.h"
#include "ephemeris/ephemeris.h"
#include "long_term_ref.h"

static int failures = 0;
static void check(bool ok, const char* what, double year, double value) {
    if (!ok) {
        std::printf("FAIL: %s at %g: %g\n", what, year, value);
        ++failures;
    }
}

static const double MAS = eph::ARCSEC / 1000.0;
static double year_of(double jd) { return 2000.0 + (jd - eph::J2000) / 365.25; }

/* The ICRF axes in the ecliptic of date, through the library's chain:
 * ecliptic J2000 (IAU 1980 obliquity, the data's frame) -> IAU 1976
 * ecliptic of date -> IAU 2006 / long-term ecliptic of date. */
static void frame_axes(double jd, double axes[3][3]) {
    const double e0 = 84381.448 * eph::ARCSEC, c = std::cos(e0), s = std::sin(e0);
    const eph::Vec3 u[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int i = 0; i < 3; ++i) {
        const eph::Vec3 v = {u[i].x, c * u[i].y + s * u[i].z, -s * u[i].y + c * u[i].z};
        const eph::Vec3 w =
            eph::frame_1976_to_2006(jd, eph::precess_j2000_to_date_vec(jd, v));
        axes[i][0] = w.x;
        axes[i][1] = w.y;
        axes[i][2] = w.z;
    }
}

int main(int argc, char** argv) {
    /* 1. Frame, obliquity and general precession: 0.05 mas (the models
     * agree to < 0.001 mas; the margin covers rounding in the chain). */
    for (const FrameRef& r : kFrameRef) {
        const double y = year_of(r.jd_tt);
        double axes[3][3];
        frame_axes(r.jd_tt, axes);
        double worst = 0.0;
        for (int i = 0; i < 3; ++i) {
            const double* a = axes[i];
            const double* b = r.axes[i];
            const double cx = a[1] * b[2] - a[2] * b[1], cy = a[2] * b[0] - a[0] * b[2],
                         cz = a[0] * b[1] - a[1] * b[0];
            worst = std::fmax(worst, std::sqrt(cx * cx + cy * cy + cz * cz));
        }
        check(worst < 0.05 * MAS, "ecliptic of date (mas)", y, worst / MAS);
        const double de = eph_mean_obliquity(r.jd_tt) - r.obliquity;
        check(std::fabs(de) < 0.05 * MAS, "mean obliquity (mas)", y, de / MAS);
        /* p_A through the public API: a zero ayanamsa at J2000, carried. */
        const double dp = std::remainder(
            eph_ayanamsa_custom(eph::J2000, 0.0, r.jd_tt) - r.precession, 2.0 * eph::PI);
        check(std::fabs(dp) < 0.05 * MAS, "general precession (mas)", y, dp / MAS);
    }

    /* 2. Delta-T before 1620: Skyfield's splines and parabola, 1 ms. */
    for (const DeltaTRef& r : kDeltaTRef)
        check(std::fabs(eph_delta_t(r.year) - r.seconds) < 0.001, "Delta-T (s)", r.year,
              eph_delta_t(r.year) - r.seconds);
    /* And it joins the yearly table at 1620 (stored to 0.01 s). */
    check(std::fabs(eph_delta_t(1620.0 - 1e-9) - eph_delta_t(1620.0)) < 0.02,
          "Delta-T step at 1620 (s)", 1620.0,
          eph_delta_t(1620.0 - 1e-9) - eph_delta_t(1620.0));

    /* 3. The blends: obliquity and precession move smoothly where the long-term
     * model starts (1550, 2650) and where it takes over (1450, 2750). */
    const double edges[] = {2287185.5, 2287185.5 - 36525.0, 2688952.5, 2688952.5 + 36525.0};
    for (double b : edges) {
        const double h = 1e-3;
        for (int k = 0; k < 2; ++k) {
            double (*f)(double) =
                k == 0 ? eph_mean_obliquity
                       : [](double jd) { return eph_ayanamsa_custom(eph::J2000, 0.0, jd); };
            const double left = (f(b) - f(b - h)) / h, right = (f(b + h) - f(b)) / h;
            /* Across 2e-7 days, beyond the expected motion. */
            const double jump = std::fabs(f(b + 1e-7) - f(b - 1e-7) - (left + right) * 1e-7);
            check(jump < 1e-6 * MAS, k ? "precession step (mas)" : "obliquity step (mas)",
                  year_of(b), jump / MAS);
            check(std::fabs(left - right) < 1e-3 * MAS,
                  k ? "precession rate step (mas/day)" : "obliquity rate step (mas/day)",
                  year_of(b), (left - right) / MAS);
        }
    }

    /* 4. Equatorial speeds (the obliquity rate) through the blends and at
     * the ends of DE441's span: a point fixed on the ecliptic of date, and
     * a moving one, against numerical derivatives (1e-5"/day). */
    const double eq_points[] = {2287185.5, 2287185.5 - 36525.0 * 0.5, 2287185.5 - 36525.0,
                                2688952.5, 2688952.5 + 36525.0 * 0.5, 2688952.5 + 36525.0,
                                eph::J2000 - 15000.0 * 365.25, eph::J2000 + 15000.0 * 365.25};
    for (double p : eq_points) {
        for (double ls : {0.0, 0.017}) { /* radians/day: still, and about the Sun's rate */
            const double lon0 = 1.1, lat0 = 0.05, bs = ls * 0.1, h = 0.01;
            double ra, dec, ras, decs, ra_m, dec_m, ra_p, dec_p;
            eph_ecliptic_to_equatorial_speed(lon0, lat0, ls, bs, p, &ra, &dec, &ras, &decs);
            eph_ecliptic_to_equatorial(lon0 - ls * h, lat0 - bs * h, p - h, &ra_m, &dec_m);
            eph_ecliptic_to_equatorial(lon0 + ls * h, lat0 + bs * h, p + h, &ra_p, &dec_p);
            const double nra = std::remainder(ra_p - ra_m, 2.0 * eph::PI) / (2.0 * h);
            const double ndec = (dec_p - dec_m) / (2.0 * h);
            check(std::fabs(nra - ras) < 1e-5 * eph::ARCSEC, "RA speed vs derivative (\"/day)",
                  year_of(p), (nra - ras) / eph::ARCSEC);
            check(std::fabs(ndec - decs) < 1e-5 * eph::ARCSEC,
                  "Dec speed vs derivative (\"/day)", year_of(p), (ndec - decs) / eph::ARCSEC);
        }
    }

    /* 5. The general precession has no turn jumps over +-200,000 years: each
     * 997-year step is within 10 degrees of the mean rate's. */
    {
        const double step = 997.0 * 365.25;
        double prev = eph_ayanamsa_custom(eph::J2000, 0.0, eph::J2000 - 200000.0 * 365.25);
        for (double jd = eph::J2000 - 200000.0 * 365.25 + step; jd < eph::J2000 + 200000.0 * 365.25;
             jd += step) {
            const double cur = eph_ayanamsa_custom(eph::J2000, 0.0, jd);
            const double expected = 5028.796195 * eph::ARCSEC * step / eph::DAYS_PER_CENTURY;
            check(std::fabs(cur - prev - expected) < 10.0 * eph::DEG,
                  "general precession step (deg)", year_of(jd), (cur - prev - expected) / eph::DEG);
            prev = cur;
        }
    }

    /* 6. Positions and speeds through the blends (series data): the speed
     * matches the numerical derivative to 0.01"/day and nothing jumps. */
    if (argc < 2) {
        std::printf("usage: test_long_term data/eph-full.bin [DE441 files]\n");
        return 1;
    }
    for (int i = 1; i < argc; ++i)
        if (eph_load_file(argv[i]) != 0) {
            std::printf("cannot load %s\n", argv[i]);
            return 1;
        }
    const double points[] = {2287185.5, 2287185.5 - 36525.0 * 0.5, 2287185.5 - 36525.0,
                             2688952.5, 2688952.5 + 36525.0 * 0.5, 2688952.5 + 36525.0,
                             eph::J2000 - 5000.0 * 365.25};
    for (double p : points) {
        for (int body : {EPH_SUN, EPH_MOON, EPH_MERCURY, EPH_VENUS, EPH_MARS, EPH_JUPITER,
                         EPH_SATURN, EPH_URANUS, EPH_NEPTUNE}) {
            for (double dt = -1.0; dt <= 1.0; dt += 0.5) {
                const double jd = p + dt, h = 0.01;
                eph_position a, m, q;
                if (eph_position_apparent_tt(body, jd, &a) ||
                    eph_position_apparent_tt(body, jd - h, &m) ||
                    eph_position_apparent_tt(body, jd + h, &q)) {
                    check(false, "position", year_of(jd), body);
                    continue;
                }
                const double num =
                    std::remainder(q.longitude - m.longitude, 2.0 * eph::PI) / (2.0 * h);
                check(std::fabs(num - a.longitude_speed) < 0.01 * eph::ARCSEC,
                      "longitude speed vs derivative (\"/day)", year_of(jd),
                      (num - a.longitude_speed) / eph::ARCSEC);
            }
        }
    }

    /* 7. Ancient eclipses from the DE441 tables, against NASA's Five
     * Millennium Canon (TD; its older lunar theory differs from DE441 by
     * up to ~6 minutes at 2000 BC): the search finds the grazing ones,
     * and saros numbers are NASA's, negative before about 1900 BC. */
    int ancient = 0;
    if (argc > 2) {
        struct Ref {
            bool lunar;
            double jd;
            int saros;
            double gamma;
        };
        const Ref refs[] = {
            {false, 1507900.311690, 57, 0.3201},   /* Thales, 28 May 585 BC: total */
            {false, 991765.055509, -13, -1.467},   /* 22 Apr 1997 BC */
            {false, 1504445.410660, 71, 1.5457},   /* 12 Dec 595 BC: grazing */
            {false, 993182.325104, 27, 1.4907},    /* 9 Mar 1993 BC: grazing */
            {true, 1503928.600220, 68, 1.4981},    /* 14 Jul 596 BC: grazing penumbral */
        };
        for (const Ref& r : refs) {
            double max, gamma;
            int saros;
            if (r.lunar) {
                eph_lunar_eclipse e;
                const int rc = eph_lunar_eclipse_next(r.jd - 1.0, 1, &e);
                max = rc ? 0 : e.maximum, gamma = e.gamma, saros = e.saros;
            } else {
                eph_solar_eclipse e;
                const int rc = eph_solar_eclipse_next(r.jd - 1.0, 1, &e);
                max = rc ? 0 : e.maximum, gamma = e.gamma, saros = e.saros;
            }
            check(std::fabs(max - r.jd) < 400.0 / 86400.0, "ancient eclipse found (s)", year_of(r.jd),
                  (max - r.jd) * 86400.0);
            check(saros == r.saros, "ancient eclipse saros", year_of(r.jd), saros);
            check(std::fabs(gamma - r.gamma) < 0.005, "ancient eclipse gamma", year_of(r.jd), gamma);
            ++ancient;
        }
    }

    /* 8. Outside 1550-2650: heliocentric positions come from the DE441 tables
     * (they came from the uncorrected series: Uranus 17 deg off, Pluto
     * missing), and the series alone degrade gradually (the DE440
     * corrections, extrapolated, put Uranus 10 deg off ten years out).
     * References: DE441 in Vondrak's ecliptic of date (ERFA). */
    if (argc > 2) {
        struct Ref {
            int body;
            bool helio;
            double jd, lon_deg, tol_arcsec;
        };
        const Ref refs[] = {
            {EPH_URANUS, true, 1538310.425, 3.362488, 0.1},     /* 500 BC, DE441 table  */
            {EPH_PLUTO, true, 1282489.325, 236.360862, 0.1},    /* 1200 BC, DE441 table */
            {EPH_URANUS, false, 2268993.05, 327.446524, 30.0},  /* 1500, series only    */
            {EPH_URANUS, false, 2707439.15, 82.741693, 30.0},   /* 2700, series only    */
            {EPH_SATURN, false, 2232541.1, 276.504199, 30.0},   /* 1400, series only    */
        };
        for (const Ref& r : refs) {
            double lon = NAN;
            if (r.helio) {
                double l, b, d;
                if (eph_heliocentric_tt(r.body, r.jd, &l, &b, &d) == 0) lon = l;
            } else {
                eph_position p;
                if (eph_position_tt(r.body, r.jd, &p) == 0) lon = p.longitude;
            }
            const double d = std::remainder(lon * 180.0 / eph::PI - r.lon_deg, 360.0) * 3600.0;
            check(std::fabs(d) < r.tol_arcsec, r.helio ? "heliocentric from the tables (\")"
                                                     : "series outside 1550-2650 (\")",
                  year_of(r.jd), d);
        }
    }

    /* 9. The DE441 tables (format 5: the Moon in its orbital plane, Mercury
     * minus a Kepler ellipse) reproduce DE441 to 0.002" and 0.01"/day:
     * geometric positions, Vondrak's ecliptic of date (ERFA), the speed from
     * DE441's own velocity.  2000-1000 BC, random dates. */
    if (argc > 3) {
        struct Ref {
            int body;
            double jd, lon_deg, lat_deg, speed_deg;
        };
        const Ref refs[] = {
            {EPH_MOON, 1056164.387, 40.182886050, -0.121398047, 12.848259223},
            {EPH_MOON, 1224196.528, 101.250844684, 3.355471260, 14.574794677},
            {EPH_MOON, 1161265.439, 341.063018352, -4.979918831, 14.430387666},
            {EPH_MERCURY, 1125992.388, 172.237354691, 2.430176264, 0.953982324},
            {EPH_MERCURY, 1120312.127, 331.614085488, -2.329327389, 0.626829378},
            {EPH_MERCURY, 1279093.887, 245.225331668, -1.030908359, 1.558354118},
            {EPH_SUN, 1320876.290, 40.470218278, 0.000200528, 0.951742219},
            {EPH_SUN, 1055587.867, 281.275240558, 0.000006048, 1.002239770},
            {EPH_SUN, 1228888.394, 91.066079052, -0.000021392, 0.961368023},
            {EPH_MARS, 1099675.438, 36.807471498, -0.796239934, -0.080601573},
            {EPH_MARS, 1343409.826, 294.857925614, -1.098055901, 0.783746025},
            {EPH_MARS, 1326236.922, 292.376573845, -1.103808867, 0.784149154},
        };
        for (const Ref& r : refs) {
            eph_position p;
            const bool ok = eph_position_tt(r.body, r.jd, &p) == 0;
            const double k = 180.0 / eph::PI * 3600.0;
            const double dl = ok ? std::remainder(p.longitude * k - r.lon_deg * 3600.0, 1296000.0) : NAN;
            const double db = ok ? p.latitude * k - r.lat_deg * 3600.0 : NAN;
            const double ds = ok ? p.longitude_speed * k - r.speed_deg * 3600.0 : NAN;
            check(std::hypot(dl * std::cos(r.lat_deg * eph::PI / 180.0), db) < 0.002,
                  "DE441 table position (\")", year_of(r.jd), std::hypot(dl, db));
            check(std::fabs(ds) < 0.01, "DE441 table speed (\"/day)", year_of(r.jd), ds);
        }
    }

    /* 10. Work budgets: body states computed (deterministic, unlike time) by
     * eclipse searches near 2000, far from it and from hostile dates, about
     * 25% above today's.  1.1.0-rc.2 refined every lunation before
     * screening it and needed 1.6-1.8x these (5x the time on long searches). */
    {
        uint64_t& w = eph::work_counter();
        auto per_eclipse = [&](double from, double to, bool lunar_too) {
            w = 0;
            int n = 0;
            for (double jd = from;;) {
                eph_solar_eclipse e;
                if (eph_solar_eclipse_next(jd, 1, &e) || e.maximum > to) break;
                jd = e.maximum + 1;
                ++n;
            }
            for (double jd = from; lunar_too;) {
                eph_lunar_eclipse e;
                if (eph_lunar_eclipse_next(jd, 1, &e) || e.maximum > to) break;
                jd = e.maximum + 1;
                ++n;
            }
            return n ? (double)w / n : 1e9;
        };
        const double modern = per_eclipse(2415020.5, 2488070.5, true);   /* 1900-2100 */
        const double ancient = per_eclipse(eph::J2000 - 4000 * 365.25,   /* 2000 BC   */
                                           eph::J2000 - 3800 * 365.25, false);
        w = 0;
        eph_solar_eclipse se;
        eph_lunar_eclipse le;
        for (double jd : {1e7, -5e6, 3e7}) {
            eph_solar_eclipse_next(jd, 1, &se);
            eph_lunar_eclipse_next(jd, -1, &le);
        }
        const double hostile = (double)w;
        std::printf("work: %.0f states per eclipse 1900-2100, %.0f at 2000 BC, %.0f for hostile dates\n",
                    modern, ancient, hostile);
        check(modern < 95, "work per eclipse, 1900-2100", 2000, modern);
        check(ancient < 102, "work per eclipse, 2000 BC", -2000, ancient);
        check(hostile < 81000, "work for hostile dates", 0, hostile);
    }

    /* 11. Damaged format 5 records are rejected (with a valid CRC, so the
     * table checks are what catch them): an unknown representation, the
     * orbital plane on a body other than the Moon, a non-finite or
     * impossible parameter.  Last: a rejected load unloads everything. */
    if (argc > 2) {
        std::vector<unsigned char> f;
        if (FILE* fp = std::fopen(argv[2], "rb")) {
            int c;
            while ((c = std::fgetc(fp)) != EOF) f.push_back((unsigned char)c);
            std::fclose(fp);
        }
        auto u32 = [&](const std::vector<unsigned char>& b, size_t o) {
            uint32_t v;
            std::memcpy(&v, &b[o], 4);
            return v;
        };
        /* The table section (type 6) and its Moon and Mercury records. */
        size_t table = 0;
        for (uint32_t i = 0; f.size() > 16 && i < u32(f, 8); ++i)
            if (u32(f, 16 + 24 * i) == 6) {
                uint64_t off;
                std::memcpy(&off, &f[16 + 24 * i + 8], 8);
                table = (size_t)off;
            }
        check(table && u32(f, table + 4) == 5, "DE441 file has a format 5 table", 0, 0);
        size_t moon = 0, mercury = 0;
        for (uint32_t i = 0; table && i < u32(f, table + 8); ++i) {
            const size_t r = table + 36 + 256 * i;
            if (u32(f, r) == EPH_MOON) moon = r;
            if (u32(f, r) == EPH_MERCURY) mercury = r;
        }
        auto loads = [&](std::vector<unsigned char> b) {
            uint32_t crc = 0xFFFFFFFFu;
            for (size_t i = 16; i < b.size(); ++i) {
                crc ^= b[i];
                for (int k = 0; k < 8; ++k) crc = (crc & 1) ? 0xEDB88320u ^ (crc >> 1) : crc >> 1;
            }
            crc ^= 0xFFFFFFFFu;
            std::memcpy(&b[12], &crc, 4);
            const bool ok = eph_load_data(b.data(), b.size()) == 0;
            eph_unload_data();
            return ok;
        };
        auto with = [&](size_t at, const void* v, size_t n) {
            std::vector<unsigned char> b = f;
            std::memcpy(&b[at], v, n);
            return b;
        };
        const uint32_t rep3 = 3u << 8, plane_on_mercury = 1u << 8;
        const double nan = NAN, e_bad = 0.95, k_bad = -1.0;
        check(moon && mercury && loads(f), "the DE441 file itself loads", 0, 0);
        check(!loads(with(moon + 4, &rep3, 4)), "unknown representation rejected", 0, 0);
        check(!loads(with(mercury + 4, &plane_on_mercury, 4)), "orbital plane on Mercury rejected", 0, 0);
        check(!loads(with(moon + 160 + 8 * 6, &k_bad, 8)), "Moon distance scale <= 0 rejected", 0, 0);
        check(!loads(with(moon + 160 + 8 * 3, &nan, 8)), "non-finite plane parameter rejected", 0, 0);
        check(!loads(with(mercury + 160 + 8 * 5, &e_bad, 8)), "eccentricity 0.95 rejected", 0, 0);
        check(!loads(with(mercury + 160 + 8 * 9, &nan, 8)), "non-finite Kepler parameter rejected", 0, 0);
    }

    if (failures) {
        std::printf("%d long-term checks failed.\n", failures);
        return 1;
    }
    std::printf("All long-term checks passed (%zu frames, %zu Delta-T values, %d ancient eclipses).\n",
                sizeof kFrameRef / sizeof kFrameRef[0], sizeof kDeltaTRef / sizeof kDeltaTRef[0], ancient);
    return 0;
}
