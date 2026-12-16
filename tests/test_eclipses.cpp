/* Eclipses against NASA's Five Millennium Canon 1901-2100 (types,
 * greatest eclipse, gamma, magnitudes, lunar phase durations;
 * tests/eclipse_nasa_ref.h) and circumstances computed from JPL DE440
 * without Besselian elements (contacts, local circumstances;
 * tests/eclipse_ref.h, tools/make_eclipse_reference.py). */
#include <cmath>
#include <cstdio>
#include <cstring>

#include "eclipse_nasa_ref.h"
#include "eclipse_ref.h"
#include "ephemeris/ephemeris.h"
#include "load_data.h"

namespace {

const double kDeg = M_PI / 180.0;
int failures = 0;
double worst[32];
const char* names[32];

/* Track the worst difference of a quantity; fail beyond `limit`. */
void check(double jd, int slot, const char* name, double ours, double ref,
           double limit, double scale = 1.0) {
    if (ref == 0.0 && ours == 0.0) return;
    names[slot] = name;
    const double d = (ref == 0.0 || ours == 0.0) ? 1e9 : std::fabs(ours - ref) * scale;
    if (d > worst[slot]) worst[slot] = d;
    if (d > limit) {
        ++failures;
        if (failures < 20)
            std::printf("FAIL %s at %.5f: %.6f vs %.6f\n", name, jd, ours, ref);
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (!load_data_args(argc, argv)) return 1;
    const double sec = 86400.0;

    for (const NasaSolar& r : kNasaSolar) {
        eph_solar_eclipse e;
        if (eph_solar_eclipse_next(r.max - 5, 1, &e) != 0) {
            std::printf("FAIL: no solar eclipse after %.1f\n", r.max - 5);
            return 1;
        }
        if (e.type != r.type || e.saros != r.saros) {
            ++failures;
            std::printf("FAIL NASA solar at %.5f: type %d saros %d vs %d %d\n", r.max,
                        e.type, e.saros, r.type, r.saros);
        }
        check(r.max, 16, "NASA solar maximum (s)", e.maximum, r.max, 10, sec);
        check(r.max, 17, "NASA solar gamma", e.gamma, r.gamma, 0.0006);
        check(r.max, 18, "NASA solar magnitude", e.magnitude, r.mag, 0.0006);
    }
    for (const NasaLunar& r : kNasaLunar) {
        eph_lunar_eclipse e;
        if (eph_lunar_eclipse_next(r.max - 5, 1, &e) != 0) {
            std::printf("FAIL: no lunar eclipse after %.1f\n", r.max - 5);
            return 1;
        }
        if (e.type != r.type || e.saros != r.saros) {
            ++failures;
            std::printf("FAIL NASA lunar at %.5f: type %d saros %d vs %d %d\n", r.max,
                        e.type, e.saros, r.type, r.saros);
        }
        check(r.max, 19, "NASA lunar maximum (s)", e.maximum, r.max, 30, sec);
        check(r.max, 20, "NASA lunar gamma", e.gamma, r.gamma, 0.001);
        check(r.max, 21, "NASA lunar magnitudes", e.penumbral_magnitude, r.pmag, 0.005);
        check(r.max, 21, "NASA lunar magnitudes", e.umbral_magnitude, r.umag, 0.005);
        const double min = 1440.0;
        check(r.max, 22, "NASA lunar durations (min)",
              e.penumbral_end - e.penumbral_begin, r.pen / min, 1.0, min);
        if (r.par > 0)
            check(r.max, 22, "NASA lunar durations (min)",
                  e.partial_end - e.partial_begin, r.par / min, 1.0, min);
        if (r.total > 0)
            check(r.max, 22, "NASA lunar durations (min)",
                  e.total_end - e.total_begin, r.total / min, 1.0, min);
    }

    /* Backward searches find the same eclipses; the axis point at
     * greatest eclipse is where the eclipse is greatest. */
    for (size_t i = 0; i < sizeof kNasaSolar / sizeof *kNasaSolar; i += 10) {
        const NasaSolar& r = kNasaSolar[i];
        eph_solar_eclipse e;
        eph_lunar_eclipse l;
        if (eph_solar_eclipse_next(r.max + 5, -1, &e) != 0 ||
            eph_lunar_eclipse_next(kNasaLunar[i].max + 5, -1, &l) != 0)
            return 1;
        check(r.max, 24, "backward search (s)", e.maximum, r.max, 10, sec);
        check(r.max, 24, "backward search (s)", l.maximum, kNasaLunar[i].max, 30, sec);
        double lat, lon;
        if (!(e.type & EPH_ECLIPSE_NONCENTRAL) && e.type != EPH_ECLIPSE_PARTIAL) {
            if (eph_solar_eclipse_where(e.maximum, &lat, &lon, NULL) != 0) {
                ++failures;
                std::printf("FAIL where at %.5f\n", r.max);
            }
            check(r.max, 25, "where (deg)", lat, e.latitude, 1e-6, 1 / kDeg);
            check(r.max, 25, "where (deg)", lon, e.longitude, 1e-6, 1 / kDeg);
        }
    }

    /* Contact durations from NASA's eclipse figures (Espenak): 2024 Apr 8
     * P1-P4 5h10m06.8s, U1-U4 3h16m44.7s; 2025 Sep 21 P1-P4 4h24m01.5s. */
    {
        eph_solar_eclipse a, b;
        if (eph_solar_eclipse_next(2460400.0, 1, &a) != 0 ||
            eph_solar_eclipse_next(2460930.0, 1, &b) != 0)
            return 1;
        check(a.maximum, 23, "NASA figure durations (s)", a.partial_end - a.partial_begin,
              18606.8 / sec, 3, sec);
        check(a.maximum, 23, "NASA figure durations (s)", a.central_end - a.central_begin,
              11804.7 / sec, 3, sec);
        check(b.maximum, 23, "NASA figure durations (s)", b.partial_end - b.partial_begin,
              15841.5 / sec, 3, sec);
    }

    /* Global contacts from DE440, found by minimising over the Earth's
     * surface (tests/eclipse_ref.h): within 0.3 s, or 2 s where the shadow
     * only grazes the Earth and a contact moves by seconds for 1e-6 Earth
     * radii. */
    for (const GlobalRef& r : kGlobal) {
        eph_solar_eclipse e;
        if (eph_solar_eclipse_next(r.global_max - 1, 1, &e) != 0) {
            std::printf("FAIL: no solar eclipse after %.1f\n", r.global_max - 1);
            return 1;
        }
        const bool grazing = std::fabs(e.gamma) > 1.4;
        const bool noncentral = e.type & EPH_ECLIPSE_NONCENTRAL;
        const int p = grazing ? 4 : 1, u = noncentral ? 5 : 2;
        check(r.global_max, p, grazing ? "global P1/P4, grazing (s)" : "global P1/P4 (s)",
              e.partial_begin, r.begin, grazing ? 2.0 : 0.3, sec);
        check(r.global_max, p, grazing ? "global P1/P4, grazing (s)" : "global P1/P4 (s)",
              e.partial_end, r.end, grazing ? 2.0 : 0.3, sec);
        const char* un = noncentral ? "global U1/U4, non-central (s)" : "global U1/U4 (s)";
        check(r.global_max, u, un, e.central_begin, r.central_begin, noncentral ? 2.0 : 0.3,
              sec);
        check(r.global_max, u, un, e.central_end, r.central_end, noncentral ? 2.0 : 0.3, sec);
        check(r.global_max, 3, "global centre line (s)", e.center_line_begin,
              r.center_begin, 0.3, sec);
        check(r.global_max, 3, "global centre line (s)", e.center_line_end, r.center_end,
              0.3, sec);
    }

    /* Lunar contacts from DE440 with the same shadow (Danjon's rule). */
    for (const LunarRef& r : kLunar) {
        eph_lunar_eclipse e;
        if (eph_lunar_eclipse_next(r.nasa_max - 1, 1, &e) != 0) {
            std::printf("FAIL: no lunar eclipse after %.1f\n", r.nasa_max - 1);
            return 1;
        }
        check(r.max, 7, "lunar maximum (s)", e.maximum, r.max, 0.1, sec);
        check(r.max, 8, "lunar contacts (s)", e.penumbral_begin, r.pen_begin, 1.0, sec);
        check(r.max, 8, "lunar contacts (s)", e.penumbral_end, r.pen_end, 1.0, sec);
        check(r.max, 8, "lunar contacts (s)", e.partial_begin, r.par_begin, 1.0, sec);
        check(r.max, 8, "lunar contacts (s)", e.partial_end, r.par_end, 1.0, sec);
        check(r.max, 8, "lunar contacts (s)", e.total_begin, r.tot_begin, 1.0, sec);
        check(r.max, 8, "lunar contacts (s)", e.total_end, r.tot_end, 1.0, sec);
    }

    /* Local circumstances from DE440 topocentric positions. */
    for (const LocalRef& r : kLocal) {
        const eph_observer o = {kPlaces[r.place][0] * kDeg, kPlaces[r.place][1] * kDeg,
                                kPlaces[r.place][2]};
        eph_local_solar_eclipse e;
        if (eph_solar_eclipse_local(r.global_max - 1, &o, 1, EPH_ECLIPSE_VISIBLE_ONLY, &e) != 0) {
            std::printf("FAIL: no local eclipse after %.1f\n", r.global_max - 1);
            return 1;
        }
        const int type = r.c2 == 0.0    ? EPH_ECLIPSE_PARTIAL
                         : r.mag >= 1.0 ? EPH_ECLIPSE_TOTAL
                                        : EPH_ECLIPSE_ANNULAR;
        if (e.type != type) {
            ++failures;
            std::printf("FAIL local type at %.5f: %d vs %d\n", r.max, e.type, type);
        }
        /* The maximum is flat for a partial eclipse: definitions that
         * differ by 1e-4 (plane vs angles) move it by seconds. */
        check(r.max, type == EPH_ECLIPSE_PARTIAL ? 10 : 11,
              type == EPH_ECLIPSE_PARTIAL ? "local maximum, partial (s)"
                                          : "local maximum, central (s)",
              e.maximum, r.max, type == EPH_ECLIPSE_PARTIAL ? 6.0 : 0.5, sec);
        check(r.max, 12, "local contacts (s)", e.first_contact, r.c1, 0.5, sec);
        check(r.max, 12, "local contacts (s)", e.second_contact, r.c2, 0.5, sec);
        check(r.max, 12, "local contacts (s)", e.third_contact, r.c3, 0.5, sec);
        check(r.max, 12, "local contacts (s)", e.fourth_contact, r.c4, 0.5, sec);
        /* At the reference's maximum: the Besselian magnitude and
         * obscuration mix the two lunar radii (as NASA's), ~3e-4 and 1e-3. */
        eph_local_eclipse_state st;
        if (eph_solar_eclipse_how(r.max, &o, &st) != 0) return 1;
        check(r.max, 13, "local magnitude", st.magnitude, r.mag, 0.0005);
        check(r.max, 14, "local obscuration", st.obscuration, r.obscuration, 0.002);
        check(r.max, 15, "local Sun altitude (deg)", st.altitude, r.altitude * kDeg, 0.002,
              1 / kDeg);
    }

    /* 0.6.0 eclipse features: Saros member numbers, path width (km),
     * local horizon visibility / sunrise-sunset / azimuth, UT wrappers. */
    {
        /* Solar Saros 136 member 38 (2027-08-02 total eclipse) and core diameter */
        eph_solar_eclipse se;
        const double jd_2027 = eph_julian_date(2027, 8, 1.0);
        if (eph_solar_eclipse_next(jd_2027, 1, &se) != 0 ||
            se.saros != 136 || se.saros_member != 38 ||
            !(se.core_diameter_km > 245.0 && se.core_diameter_km < 265.0)) {
            ++failures;
            std::printf("FAIL 2027-08-02 saros=%d member=%d width=%.1f km\n",
                        se.saros, se.saros_member, se.core_diameter_km);
        }
        double wlat = 0, wlon = 0, wkm = 0;
        if (eph_solar_eclipse_where(se.maximum, &wlat, &wlon, &wkm) != 0 ||
            std::fabs(wkm - se.core_diameter_km) > 1e-6) {
            ++failures;
            std::printf("FAIL where_ex width %.3f vs %.3f\n", wkm, se.core_diameter_km);
        }
        /* Solar Saros 139 member 30 (2024-04-08 total eclipse) */
        const double jd_2024 = eph_julian_date(2024, 4, 1.0);
        if (eph_solar_eclipse_next(jd_2024, 1, &se) != 0 ||
            se.saros != 139 || se.saros_member != 30 ||
            !(se.core_diameter_km > 180.0 && se.core_diameter_km < 195.0)) {
            ++failures;
            std::printf("FAIL 2024-04-08 saros=%d member=%d width=%.1f km\n",
                        se.saros, se.saros_member, se.core_diameter_km);
        }
        /* Lunar Saros 133 member 27 (2026-03-03 total lunar eclipse) */
        eph_lunar_eclipse le;
        if (eph_lunar_eclipse_next(eph_julian_date(2026, 3, 1.0), 1, &le) != 0 ||
            le.saros != 133 || le.saros_member != 27) {
            ++failures;
            std::printf("FAIL 2026-03-03 lunar saros=%d member=%d\n",
                        le.saros, le.saros_member);
        }
        /* Local solar eclipse: skip wholly below-horizon by default, include
         * with EPH_ECLIPSE_INCLUDE_BELOW_HORIZON; check azimuth & sunset. */
        /* 2026-08-12 total eclipse: visible at sunset from Madrid (40.42 N, 3.70 W),
         * wholly below horizon at Tokyo (35.68 N, 139.69 E). */
        const eph_observer madrid = {-3.7038 * kDeg, 40.4168 * kDeg, 0.0};
        const eph_observer tokyo = {139.6917 * kDeg, 35.6895 * kDeg, 0.0};
        const double jd_2026 = eph_julian_date(2026, 8, 1.0);
        eph_local_solar_eclipse loc_mad, loc_tok_vis, loc_tok_all;
        if (eph_solar_eclipse_local(jd_2026, &madrid, 1, EPH_ECLIPSE_VISIBLE_ONLY, &loc_mad) != 0 ||
            loc_mad.saros != 126 || loc_mad.saros_member != 48 ||
            !loc_mad.partial_visible || !loc_mad.max_visible ||
            loc_mad.sunset <= 0.0 ||
            !(loc_mad.azimuth > 260.0 * kDeg && loc_mad.azimuth < 310.0 * kDeg)) {
            ++failures;
            std::printf("FAIL Madrid 2026-08-12: saros=%d/%d vis=%d/%d sunset=%.5f az=%.1f\n",
                        loc_mad.saros, loc_mad.saros_member,
                        loc_mad.partial_visible, loc_mad.max_visible,
                        loc_mad.sunset, loc_mad.azimuth / kDeg);
        }
        /* Default local search from Tokyo must skip below-horizon eclipses. */
        if (eph_solar_eclipse_local(jd_2026, &tokyo, 1, EPH_ECLIPSE_VISIBLE_ONLY, &loc_tok_vis) != 0 ||
            !loc_tok_vis.partial_visible) {
            ++failures;
            std::printf("FAIL Tokyo default local search returned invisible eclipse\n");
        }
        /* Verify include-below-horizon option works and flags stay consistent. */
        if (eph_solar_eclipse_local(jd_2026, &tokyo, 1,
                                       EPH_ECLIPSE_INCLUDE_BELOW_HORIZON,
                                       &loc_tok_all) != 0) {
            ++failures;
            std::printf("FAIL Tokyo include-below-horizon search failed\n");
        }
        /* UT wrapper round-trip check (same eclipses: 2024-04-08, 2026-08-12, 2026-03-03). */
        eph_solar_eclipse se_ut;
        eph_local_solar_eclipse loc_ut;
        eph_lunar_eclipse le_ut;
        if (eph_solar_eclipse_next_ut(jd_2024, 1, &se_ut) != 0 ||
            se_ut.saros != se.saros || se_ut.saros_member != se.saros_member ||
            std::fabs(se_ut.maximum - eph_tt_to_ut(se.maximum)) > 1e-5 ||
            eph_solar_eclipse_local_ut(jd_2026, &madrid, 1,
                                       EPH_ECLIPSE_VISIBLE_ONLY, &loc_ut) != 0 ||
            std::fabs(loc_ut.maximum - eph_tt_to_ut(loc_mad.maximum)) > 1e-5 ||
            eph_lunar_eclipse_next_ut(eph_julian_date(2026, 3, 1.0), 1, &le_ut) != 0 ||
            std::fabs(le_ut.maximum - eph_tt_to_ut(le.maximum)) > 1e-5) {
            ++failures;
            std::printf("FAIL UT eclipse wrappers mismatch\n");
        }
        /* Sao Paulo, 1980-08-10: annularity occurs below the horizon while
         * partial eclipse is visible before sunset -> downgraded to partial,
         * second/third contacts cleared, max_visible == 0, sunset > 0. */
        const eph_observer sao_paulo = {-46.6333 * kDeg, -23.5505 * kDeg, 0.0};
        eph_local_solar_eclipse loc_sp;
        if (eph_solar_eclipse_local(eph_julian_date(1980, 8, 1.0), &sao_paulo, 1, EPH_ECLIPSE_VISIBLE_ONLY, &loc_sp) != 0 ||
            loc_sp.type != EPH_ECLIPSE_PARTIAL ||
            loc_sp.second_contact != 0.0 || loc_sp.third_contact != 0.0 ||
            !loc_sp.partial_visible || loc_sp.max_visible ||
            !(loc_sp.sunset > loc_sp.first_contact && loc_sp.sunset < loc_sp.fourth_contact)) {
            ++failures;
            std::printf("FAIL Sao Paulo 1980-08-10: type=%d c2=%.5f c3=%.5f vis=%d/%d sunset=%.5f\n",
                        loc_sp.type, loc_sp.second_contact, loc_sp.third_contact,
                        loc_sp.partial_visible, loc_sp.max_visible, loc_sp.sunset);
        }
        /* Sunrise during eclipse: 2021-06-10 at New York City (40.71 N, 74.01 W)
         * — the eclipse is already in progress at sunrise (max_visible == 1). */
        const eph_observer nyc = {-74.0060 * kDeg, 40.7128 * kDeg, 0.0};
        const double jd_2021 = eph_julian_date(2021, 6, 1.0);
        eph_local_solar_eclipse loc_nyc;
        double nyc_rise_ut = 0.0;
        if (eph_solar_eclipse_local(jd_2021, &nyc, 1, EPH_ECLIPSE_VISIBLE_ONLY, &loc_nyc) != 0 ||
            loc_nyc.saros != 147 || !loc_nyc.partial_visible || !loc_nyc.max_visible ||
            !(loc_nyc.sunrise > loc_nyc.first_contact && loc_nyc.sunrise < loc_nyc.fourth_contact) ||
            eph_rise_set_ut(EPH_SUN, EPH_RISE,
                            eph_tt_to_ut(loc_nyc.first_contact), &nyc,
                            EPH_RISE_DISC_UPPER, 0.0, 0.0, 10.0, &nyc_rise_ut) != 0 ||
            std::fabs(eph_tt_to_ut(loc_nyc.sunrise) - nyc_rise_ut) * 86400.0 > 0.5) {
            ++failures;
            std::printf("FAIL NYC 2021-06-10 sunrise: saros=%d vis=%d/%d sunrise=%.5f rise=%.5f\n",
                        loc_nyc.saros, loc_nyc.partial_visible, loc_nyc.max_visible,
                        loc_nyc.sunrise, nyc_rise_ut);
        }
        /* Polar winter eclipse: 2011-01-04 at Tromso (69.65 N, 18.96 E) happens
         * wholly below the horizon during polar night; default skips it,
         * EPH_ECLIPSE_INCLUDE_BELOW_HORIZON returns it with partial_visible == 0. */
        const eph_observer tromso = {18.9553 * kDeg, 69.6492 * kDeg, 0.0};
        const double jd_2011 = eph_julian_date(2011, 1, 1.0);
        eph_local_solar_eclipse loc_tr_all, loc_tr_vis;
        if (eph_solar_eclipse_local(jd_2011, &tromso, 1,
                                       EPH_ECLIPSE_INCLUDE_BELOW_HORIZON, &loc_tr_all) != 0 ||
            loc_tr_all.saros != 151 || loc_tr_all.partial_visible || loc_tr_all.max_visible ||
            eph_solar_eclipse_local(jd_2011, &tromso, 1, EPH_ECLIPSE_VISIBLE_ONLY, &loc_tr_vis) != 0 ||
            !loc_tr_vis.partial_visible || loc_tr_vis.maximum <= loc_tr_all.maximum) {
            ++failures;
            std::printf("FAIL Tromso 2011-01-04 polar: all(saros=%d vis=%d) vis(saros=%d vis=%d)\n",
                        loc_tr_all.saros, loc_tr_all.partial_visible,
                        loc_tr_vis.saros, loc_tr_vis.partial_visible);
        }
    }

    for (int i = 0; i < 32; ++i)
        if (names[i]) std::printf("  %-28s worst %.4f\n", names[i], worst[i]);
    /* 1.0: result structs end in a zero-filled reserved tail, even when the
     * memory held garbage before the call. */
    {
        auto zero = [](const double* r) {
            for (int k = 0; k < 8; ++k) if (r[k] != 0.0) return false;
            return true;
        };
        eph_solar_eclipse se;
        eph_lunar_eclipse le;
        eph_local_solar_eclipse lo;
        eph_local_eclipse_state st;
        std::memset(&se, 0xAB, sizeof se);
        std::memset(&le, 0xAB, sizeof le);
        std::memset(&lo, 0xAB, sizeof lo);
        std::memset(&st, 0xAB, sizeof st);
        const eph_observer madrid = {-3.7038 * kDeg, 40.4168 * kDeg, 0.0};
        const double jd = 2461252.5; /* 2026-08-01 */
        if (eph_solar_eclipse_next(jd, 1, &se) != 0 || !zero(se.reserved) ||
            eph_lunar_eclipse_next(jd, 1, &le) != 0 || !zero(le.reserved) ||
            eph_solar_eclipse_local(jd, &madrid, 1, EPH_ECLIPSE_VISIBLE_ONLY, &lo) != 0 ||
            !zero(lo.reserved) ||
            eph_solar_eclipse_how(lo.maximum, &madrid, &st) != 0 || !zero(st.reserved)) {
            std::printf("FAIL: reserved fields not zero\n");
            ++failures;
        }
    }

    std::printf("%s (%zu + %zu solar, %zu + %zu lunar, %zu local eclipses).\n",
                failures ? "Eclipse checks FAILED" : "All eclipse checks passed",
                sizeof kNasaSolar / sizeof *kNasaSolar, sizeof kGlobal / sizeof *kGlobal,
                sizeof kNasaLunar / sizeof *kNasaLunar, sizeof kLunar / sizeof *kLunar,
                sizeof kLocal / sizeof *kLocal);
    return failures ? 1 : 0;
}
