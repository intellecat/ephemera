// Queries from 8 threads at once after loading must match single-threaded
// results bit for bit (STABILITY.md: queries are thread-safe).  Run under
// ThreadSanitizer too (make tsan).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>
#include <atomic>
#include "ephemeris/ephemeris.h"
static const int N = 400;
struct Out { double v[64]; int n; };
static void work(int k, double jd, Out& o) {
    o.n = 0;
    auto put = [&](double x) { if (o.n < 64) o.v[o.n++] = x; };
    eph_position p; eph_observer ob = {0.2 + k * 0.001, 0.9 - k * 0.002, 50};
    for (int b = 0; b < EPH_BODY_COUNT; b += 3) { put(eph_position_apparent_tt(b, jd, &p)); put(p.longitude); put(p.longitude_speed); }
    int ns = eph_star_count(); if (ns) { put(eph_star_position_apparent_tt(k % ns, jd, &p)); put(p.longitude); }
    if (eph_minor_count()) { put(eph_position_apparent_tt((EPH_MINOR_BASE + k % eph_minor_count()), jd, &p)); put(p.latitude); }
    put(eph_position_topocentric_tt(EPH_MOON, jd, jd, &ob, &p)); put(p.longitude);
    double c[12]; put(eph_houses(jd, &ob, (k % 14), c)); put(c[3]);
    double r; put(eph_rise_set_ut(k % 2 ? EPH_SUN : EPH_MOON, (k % 4), jd, &ob, 0, 0, 0, 10, &r)); put(r);
    eph_horizontal h; put(eph_horizontal_ut(EPH_MARS, jd, &ob, 0, 10, &h)); put(h.apparent_altitude);
    put(eph_ayanamsa(EPH_AYANAMSA_TRUE_CITRA, jd));
    if (k % 5 == 0) { eph_solar_eclipse se; put(eph_solar_eclipse_next(jd, 1, &se)); put(se.maximum);
        eph_local_solar_eclipse le; put(eph_solar_eclipse_local(jd, &ob, 1, EPH_ECLIPSE_VISIBLE_ONLY, &le)); put(le.first_contact);
        eph_lunar_eclipse lu; put(eph_lunar_eclipse_next(jd, -1, &lu)); put(lu.maximum);
        eph_local_occultation oc; put(eph_occultation_local_ut(EPH_JUPITER, jd, &ob, 1, 4000, 0, &oc)); put(oc.first_contact);
        put(eph_longitude_crossing(EPH_SUN, 1.0, jd, 1, 400, &r)); put(r);
        put(eph_station(EPH_MERCURY, jd, 1, 200, &r)); put(r);
        eph_orbit orb; put(eph_orbit_tt(EPH_MARS, jd, EPH_ORBIT_OSCULATING, &orb)); put(orb.perihelion); }
    double e; put(eph_equation_of_time(jd, &e)); put(e); put(eph_sidereal_time(jd));
}
int main(int argc, char** argv) {
    for (int i = 1; i < argc; i++) if (eph_load_file(argv[i])) { printf("load %s failed\n", argv[i]); return 2; }
    std::vector<double> jds(N); for (int k = 0; k < N; k++) jds[k] = 2451545.0 + (k * 7919 % 36500) + k * 0.37;
    std::vector<Out> ref(N); for (int k = 0; k < N; k++) work(k, jds[k], ref[k]);
    std::atomic<int> bad{0};
    std::vector<std::thread> th;
    for (int t = 0; t < 8; t++) th.emplace_back([&, t] {
        Out o;
        for (int rep = 0; rep < 2; rep++)
            for (int i = 0; i < N; i++) { int k = (i * 37 + t * 101 + rep * 13) % N; work(k, jds[k], o);
                if (o.n != ref[k].n || std::memcmp(o.v, ref[k].v, sizeof(double) * o.n) != 0) bad++; }
    });
    for (auto& x : th) x.join();
    if (bad) printf("FAIL: %d of %d batches differ\n", bad.load(), 8 * 2 * N);
    else printf("All thread checks passed (%d batches).\n", 8 * 2 * N);
    return bad ? 1 : 0;
}
