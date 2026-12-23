/* Lunar occultations against circumstances computed from JPL DE440 without
 * Besselian elements (tests/occultation_ref.h,
 * tools/make_occultation_reference.py), and the searches against themselves:
 * forward and backward, seen from a place and anywhere.
 *
 *     test_occultations LIMIT_SECONDS data files... */
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#include "ephemeris/ephemeris.h"
#include "load_data.h"
#include "occultation_ref.h"

namespace {

const double kDeg = M_PI / 180.0;
int failures = 0;

void expect(bool ok, const char* what, double jd = 0.0) {
    if (ok) return;
    if (++failures < 30) std::printf("FAIL %s (%.5f)\n", what, jd);
}

int next(int body, const char* star, double jd, int dir, double days, eph_occultation* o) {
    return *star ? eph_star_occultation_next_ut(eph_star_find(star), jd, dir, days, o)
                 : eph_occultation_next_ut(body, jd, dir, days, o);
}

int local(int body, const char* star, double jd, const eph_observer& at, int dir, double days,
          int flags, eph_local_occultation* o) {
    return *star ? eph_star_occultation_local_ut(eph_star_find(star), jd, &at, dir, days, flags, o)
                 : eph_occultation_local_ut(body, jd, &at, dir, days, flags, o);
}

double seconds(double ut, double ref_tt) { return std::fabs(ut - eph_tt_to_ut(ref_tt)) * 86400.0; }

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3 || !load_data_args(argc - 1, argv + 1)) return 1;
    const double limit = std::atof(argv[1]);
    double worst_global = 0.0, worst_local = 0.0;

    for (const GlobalOcc& r : kGlobalOcc) {
        eph_occultation o;
        std::memset(&o, 0xAB, sizeof o);
        if (next(r.body, r.star, eph_tt_to_ut(r.start), 1, 7300, &o) != 0) {
            expect(false, "global: not found", r.start);
            continue;
        }
        for (double v : o.reserved) expect(v == 0.0, "reserved not zero", r.start);
        const double d = std::fmax(seconds(o.begin, r.begin), seconds(o.end, r.end));
        worst_global = std::fmax(worst_global, d);
        expect(d < 3 * limit && seconds(o.maximum, r.max) < 3 * limit, "global contacts", r.max);
        /* At the maximum it is seen from the place given. */
        if (std::fabs(o.gamma) < 0.99) {
            const eph_observer at = {o.longitude, o.latitude, 0.0};
            eph_local_occultation l;
            expect(local(r.body, r.star, o.maximum - 0.2, at, 1, 1, 0, &l) == 0 &&
                       l.type == EPH_ECLIPSE_TOTAL && l.first_contact < o.maximum &&
                       l.fourth_contact > o.maximum && l.first_contact >= o.begin &&
                       l.fourth_contact <= o.end,
                   "central place", r.max);
        }
    }

    for (const LocalOcc& r : kLocalOcc) {
        const eph_observer at = {r.lon * kDeg, r.lat * kDeg, 0.0};
        eph_local_occultation o;
        std::memset(&o, 0xAB, sizeof o);
        if (local(r.body, r.star, eph_tt_to_ut(r.global_max) - 0.3, at, 1, 1, 0, &o) != 0) {
            expect(false, "local: not found", r.max);
            continue;
        }
        for (double v : o.reserved) expect(v == 0.0, "reserved not zero", r.max);
        const double ours[4] = {o.first_contact, o.second_contact, o.third_contact, o.fourth_contact};
        const double ref[4] = {r.c1, r.c2, r.c3, r.c4};
        for (int i = 0; i < 4; ++i) {
            const double d = seconds(ours[i], ref[i]);
            worst_local = std::fmax(worst_local, d);
            expect(d < limit, "local contact", ref[i]);
        }
        expect(o.type == EPH_ECLIPSE_TOTAL && o.magnitude == 1.0, "local type", r.max);
        expect(o.begin_visible || o.end_visible, "local visibility", r.max);
        /* The body's place is that of eph_horizontal_ut. */
        eph_horizontal h;
        if (!*r.star && eph_horizontal_ut(r.body, o.maximum, &at, 0.0, 10.0, &h) == 0)
            expect(std::fabs(h.altitude - o.altitude) < 1e-4 * kDeg * 10 &&
                       std::fabs(std::remainder(h.azimuth - o.azimuth, 2 * M_PI)) < 0.01 * kDeg,
                   "altitude and azimuth", r.max);
    }

    /* The same list forwards and backwards; the visible ones are among those
     * below the horizon too, and each lies within a global one. */
    const double a = 2450000.5, z = 2457000.5;
    const eph_observer london = {-0.1278 * kDeg, 51.5074 * kDeg, 0.0};
    const struct { int body; const char* star; } kBoth[] = {
        {EPH_VENUS, ""}, {EPH_SATURN, ""}, {-1, "Aldebaran"}, {-1, "Spica"}};
    for (const auto& b : kBoth) {
        std::vector<eph_occultation> all;
        std::vector<double> back, seen, seen_back, below;
        eph_occultation o;
        eph_local_occultation l;
        for (double t = a; next(b.body, b.star, t, 1, z - t, &o) == 0; t = o.maximum + 1e-6)
            all.push_back(o);
        for (double t = z; next(b.body, b.star, t, -1, t - a, &o) == 0; t = o.maximum - 1e-6)
            back.push_back(o.maximum);
        for (double t = a; local(b.body, b.star, t, london, 1, z - t, 0, &l) == 0; t = l.maximum + 1e-6) {
            seen.push_back(l.maximum);
            bool inside = false;
            for (const auto& g : all) inside |= l.first_contact >= g.begin && l.fourth_contact <= g.end;
            expect(inside, "local without a global one", l.maximum);
        }
        for (double t = z; local(b.body, b.star, t, london, -1, t - a, 0, &l) == 0; t = l.maximum - 1e-6)
            seen_back.push_back(l.maximum);
        for (double t = a; local(b.body, b.star, t, london, 1, z - t,
                                 EPH_ECLIPSE_INCLUDE_BELOW_HORIZON, &l) == 0; t = l.maximum + 1e-6)
            below.push_back(l.maximum);
        expect(all.size() > 5 && all.size() == back.size(), "backward list", all.size());
        expect(!seen.empty() && seen.size() == seen_back.size() && below.size() > seen.size(),
               "local lists", seen.size());
        if (all.size() == back.size())
            for (size_t i = 0; i < all.size(); ++i)
                expect(std::fabs(all[i].maximum - back[all.size() - 1 - i]) < 1e-6, "backward", back[i]);
    }

    /* Across the edge of the path (Jupiter, 2004-12-07): total, then a graze
     * that covers less and less of the disc, then nothing. */
    {
        const double jd = 2453346.0;
        eph_occultation g;
        eph_local_occultation e;
        expect(eph_occultation_next_ut(EPH_JUPITER, jd, 1, 3, &g) == 0, "graze: global", jd);
        int total = 0, partial = 0, none = 0;
        double last = 1.0;
        const double away = g.latitude > 0 ? -1.0 : 1.0; /* from the central line over the equator */
        for (double step = 0.0; step < 60.0; step += 0.02) {
            const eph_observer at = {g.longitude, g.latitude + away * step * kDeg, 0.0};
            const int rc = eph_occultation_local_ut(EPH_JUPITER, jd, &at, 1, 3,
                                                    EPH_ECLIPSE_INCLUDE_BELOW_HORIZON, &e);
            if (rc == 1) { ++none; break; }
            expect(rc == 0, "graze: rc", step);
            if (e.type == EPH_ECLIPSE_TOTAL) {
                ++total;
                expect(!partial && e.magnitude == 1.0 && e.first_contact < e.second_contact &&
                           e.second_contact < e.maximum && e.maximum < e.third_contact &&
                           e.third_contact < e.fourth_contact, "graze: total", step);
            } else {
                ++partial;
                expect(e.type == EPH_ECLIPSE_PARTIAL && e.magnitude > 0.0 && e.magnitude < last &&
                           e.second_contact == 0.0 && e.third_contact == 0.0 &&
                           e.first_contact < e.maximum && e.maximum < e.fourth_contact,
                       "graze: partial", step);
                last = e.magnitude;
            }
        }
        expect(total > 10 && partial > 5 && none == 1 && last < 0.2, "graze: phases", partial);
    }

    /* None: the time runs out, or the star is far from the Moon's path. */
    eph_occultation o;
    eph_local_occultation l;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    expect(next(-1, "Sirius", a, 1, 1e6, &o) == 1 && o.maximum == 0.0, "Sirius");
    expect(next(EPH_JUPITER, "", kGlobalOcc[12].start, 1, 0.01, &o) == 1, "max_days");
    expect(next(EPH_SUN, "", a, 1, 100, &o) == -1 && next(EPH_MOON, "", a, 1, 100, &o) == -1 &&
               next(EPH_EARTH, "", a, 1, 100, &o) == -1 && next(EPH_TRUE_NODE, "", a, 1, 100, &o) == -1,
           "bodies refused");
    expect(next(EPH_VENUS, "", a, 0, 100, &o) == -1 && next(EPH_VENUS, "", a, 1, -1, &o) == -1 &&
               next(EPH_VENUS, "", a, 1, nan, &o) == -1 && next(EPH_VENUS, "", nan, 1, 100, &o) == -1 &&
               eph_star_occultation_next_ut(-1, a, 1, 100, &o) == -1 &&
               eph_star_occultation_next_ut(eph_star_count(), a, 1, 100, &o) == -1 &&
               eph_occultation_next_ut(EPH_VENUS, a, 1, 100, nullptr) == -1 &&
               eph_occultation_local_ut(EPH_VENUS, a, nullptr, 1, 100, 0, &l) == -1,
           "arguments refused");

    std::printf("%s (%zu global, worst %.3f s; %zu local, worst %.3f s).\n",
                failures ? "Occultation checks FAILED" : "All occultation checks passed",
                sizeof kGlobalOcc / sizeof *kGlobalOcc, worst_global,
                sizeof kLocalOcc / sizeof *kLocalOcc, worst_local);
    return failures ? 1 : 0;
}
