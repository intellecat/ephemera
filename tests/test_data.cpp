/* Data files: the core without data, loading from memory and files,
 * rejection of damaged files, and the accuracy of each series level.
 * Usage: test_data <data directory> */
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <algorithm>
#include <cstdlib>
#include <string>
#include <vector>

#include "ephemeris/ephemeris.h"
#include "reference_data.h"

static const double R2D = 180.0 / 3.14159265358979323846;
static int g_fails = 0;

static void check(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        g_fails++;
    }
}

static std::vector<unsigned char> read_file(const std::string& path) {
    std::vector<unsigned char> buf;
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return buf;
    int c;
    while ((c = std::fgetc(f)) != EOF) buf.push_back((unsigned char)c);
    std::fclose(f);
    return buf;
}

static double wrap180(double d) {
    d = std::fmod(d + 180.0, 360.0);
    return (d < 0.0 ? d + 360.0 : d) - 180.0;
}

/* Max apparent error (arcsec) over the reference samples, per body. */
static void max_errors(double err[EPH_BODY_COUNT]) {
    for (int i = 0; i < EPH_BODY_COUNT; ++i) err[i] = 0.0;
    for (const RefSample& r : kRefSamples) {
        eph_position a;
        if (eph_position_apparent_tt((eph_body)r.body, r.tt_jd, &a) != 0) {
            err[r.body] = 1e9;
            continue;
        }
        const double e = std::fmax(
            std::fabs(wrap180(a.longitude * R2D - r.app_lon)),
            std::fabs(a.latitude * R2D - r.app_lat)) * 3600.0;
        err[r.body] = std::fmax(err[r.body], e);
    }
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::printf("usage: %s <data directory>\n", argv[0]);
        return 1;
    }
    const std::string dir = std::string(argv[1]) + "/";
    eph_position p;

    /* A build with EPHEMERIS_EMBED_DATA works without any load call;
     * eph_load_embedded() reloads it after an unload. */
    const bool embedded = eph_position_tt(EPH_SUN, 2451545.0, &p) == 0;
    std::printf("embedded data: %s\n", embedded ? "yes" : "no");
    eph_unload_data();
    check(eph_load_embedded() == (embedded ? 0 : -1), "eph_load_embedded");
    if (embedded) {
        check(eph_position_apparent_tt(EPH_MOON, 2451545.0, &p) == 0,
              "embedded data reloads");
        eph_unload_data();
    }

    /* The core alone: no positions, but time and houses work. */
    check(eph_position_tt(EPH_SUN, 2451545.0, &p) != 0, "position without data");
    check(std::fabs(eph_julian_date(2000, 1, 1.5) - 2451545.0) < 1e-9,
          "julian date without data");
    double cusps[12];
    eph_observer obs = {0.1, 0.9, 0.0};
    check(eph_houses(2451545.0, &obs, EPH_HOUSES_EQUAL, cusps) == 0,
          "houses without data");

    /* Damaged files are rejected and leave nothing loaded. */
    const std::vector<unsigned char> full = read_file(dir + "eph-full.bin");
    check(!full.empty(), "read eph-full.bin");
    for (size_t n : {size_t(0), size_t(15), size_t(100), full.size() / 2,
                     full.size() - 1}) {
        check(eph_load_data(full.data(), n) != 0, "truncated file rejected");
    }
    std::vector<unsigned char> bad = full;
    std::srand(1);
    for (int k = 0; k < 200 && !bad.empty(); ++k) {
        bad = full;
        for (int j = 0; j < 4; ++j) bad[16 + std::rand() % 400] = (unsigned char)std::rand();
        if (eph_load_data(bad.data(), bad.size()) == 0) eph_unload_data();
    }
    check(eph_position_tt(EPH_SUN, 2451545.0, &p) != 0, "nothing left loaded");

    /* Valid-CRC compact Chebyshev sections with non-finite headers rejected. */
    {
        auto make_cheb_file = [](double t0, double t_unit, double quantum) {
            std::vector<unsigned char> sec;
            auto put32 = [&](uint32_t v) {
                for (int i = 0; i < 4; ++i)
                    sec.push_back((unsigned char)((v >> (8 * i)) & 0xFF));
            };
            auto putf64 = [&](double d) {
                uint64_t u;
                std::memcpy(&u, &d, 8);
                for (int i = 0; i < 8; ++i)
                    sec.push_back((unsigned char)((u >> (8 * i)) & 0xFF));
            };
            put32(1); /* nseg */
            put32(1); /* ncoef */
            put32(0); /* segbits */
            put32(0); /* pad */
            putf64(t0);
            putf64(t_unit);
            putf64(quantum);
            sec.insert(sec.end(), {0, 0, 1, 0, 0, 0, 0}); /* t_off[2], bits[3] */
            sec.insert(sec.end(), 8, 0);                  /* tail pad */

            std::vector<unsigned char> f = {'E', 'P', 'H', 'D'};
            auto f32 = [&](uint32_t v) {
                for (int i = 0; i < 4; ++i)
                    f.push_back((unsigned char)((v >> (8 * i)) & 0xFF));
            };
            auto f64 = [&](uint64_t v) {
                for (int i = 0; i < 8; ++i)
                    f.push_back((unsigned char)((v >> (8 * i)) & 0xFF));
            };
            f32(3);
            f32(1);
            f32(0);
            f32(12); /* kSectionChebCompact */
            f32(255);
            f64(40);
            f64(sec.size());
            f.insert(f.end(), sec.begin(), sec.end());
            uint32_t crc = 0xFFFFFFFFu;
            for (size_t i = 16; i < f.size(); ++i) {
                crc ^= f[i];
                for (int k = 0; k < 8; ++k)
                    crc = (crc & 1) ? 0xEDB88320u ^ (crc >> 1) : crc >> 1;
            }
            crc ^= 0xFFFFFFFFu;
            for (int i = 0; i < 4; ++i)
                f[12 + i] = (unsigned char)((crc >> (8 * i)) & 0xFF);
            return f;
        };
        const auto bad_nan = make_cheb_file(std::nan(""), 1.0, 1e-8);
        const auto bad_inf_t = make_cheb_file(2451545.0, HUGE_VAL, 1e-8);
        const auto bad_inf_q = make_cheb_file(2451545.0, 1.0, HUGE_VAL);
        check(eph_load_data(bad_nan.data(), bad_nan.size()) != 0 &&
                  eph_load_data(bad_inf_t.data(), bad_inf_t.size()) != 0 &&
                  eph_load_data(bad_inf_q.data(), bad_inf_q.size()) != 0,
              "non-finite compact Chebyshev headers rejected");

        /* Valid-CRC file with only an unrecognised section type (e.g. future
         * format) or an unknown container version must be rejected. */
        auto make_unknown_sec = [](uint32_t ver, uint32_t sec_type) {
            std::vector<unsigned char> f = {'E', 'P', 'H', 'D'};
            auto f32 = [&](uint32_t v) {
                for (int i = 0; i < 4; ++i)
                    f.push_back((unsigned char)((v >> (8 * i)) & 0xFF));
            };
            auto f64 = [&](uint64_t v) {
                for (int i = 0; i < 8; ++i)
                    f.push_back((unsigned char)((v >> (8 * i)) & 0xFF));
            };
            f32(ver);
            f32(1);
            f32(0);
            f32(sec_type);
            f32(0);
            f64(40);
            f64(8);
            f.insert(f.end(), 8, 0);
            uint32_t crc = 0xFFFFFFFFu;
            for (size_t i = 16; i < f.size(); ++i) {
                crc ^= f[i];
                for (int k = 0; k < 8; ++k)
                    crc = (crc & 1) ? 0xEDB88320u ^ (crc >> 1) : crc >> 1;
            }
            crc ^= 0xFFFFFFFFu;
            for (int i = 0; i < 4; ++i)
                f[12 + i] = (unsigned char)((crc >> (8 * i)) & 0xFF);
            return f;
        };
        const auto only_unknown = make_unknown_sec(3, 99);
        const auto only_info = make_unknown_sec(3, 7);
        const auto future_ver = make_unknown_sec(4, 12);
        check(eph_load_data(only_unknown.data(), only_unknown.size()) != 0 &&
                  eph_load_data(only_info.data(), only_info.size()) != 0 &&
                  eph_load_data(future_ver.data(), future_ver.size()) != 0,
              "unrecognised-only sections and unknown container versions rejected");
        check(full.size() >= 8 && full[4] == 3 && full[5] == 0,
              "compact series files carry container version 3");
    }

    /* In place: needs 8-byte alignment. */
    std::vector<double> aligned((full.size() + 15) / 8);
    unsigned char* a = reinterpret_cast<unsigned char*>(aligned.data());
    std::copy(full.begin(), full.end(), a);
    check(eph_load_static(a + 1, full.size()) != 0, "misaligned static data");
    check(eph_load_static(a, full.size()) == 0, "static data");
    check(eph_position_tt(EPH_SUN, 2451545.0, &p) == 0, "position from static");
    eph_unload_data();

    /* From memory, then unload. */
    check(eph_load_data(full.data(), full.size()) == 0, "load from memory");
    check(eph_position_tt(EPH_SUN, 2451545.0, &p) == 0, "position after load");
    check(eph_position_tt(EPH_CERES, 2451545.0, &p) != 0,
          "no asteroids without their file");
    eph_unload_data();
    check(eph_position_tt(EPH_SUN, 2451545.0, &p) != 0, "unload");

    /* A DE440 table alone covers its century and nothing else; several
     * load side by side. */
    const std::string t2000 = dir + "de440/de440-2000.bin";
    const std::string t1900 = dir + "de440/de440-1900.bin";
    check(eph_load_file(t2000.c_str()) == 0, "load de440-2000.bin");
    check(eph_position_tt(EPH_MOON, 2451545.0, &p) == 0, "table inside range");
    check(eph_position_tt(EPH_MOON, 2433282.5, &p) != 0, "table outside range");
    check(eph_load_file(t1900.c_str()) == 0, "load de440-1900.bin");
    check(eph_position_tt(EPH_MOON, 2433282.5, &p) == 0, "second table");
    check(eph_position_tt(EPH_MOON, 2451545.0, &p) == 0, "first table still");
    check(eph_position_tt(EPH_MOON, 2300000.0, &p) != 0, "outside both");
    eph_unload_data();

    /* Up to 64 files and 64 tables load together (DE440 and DE441 side by
     * side); the 65th is refused and the 64 stay usable. */
    {
        int loaded = 0;
        while (loaded < 70 && eph_load_file(t2000.c_str()) == 0) ++loaded;
        check(loaded == 64, "64 files and tables, then refused");
        check(eph_position_tt(EPH_MOON, 2451545.0, &p) == 0, "usable when full");
        eph_unload_data();
    }

    /* Chiron three ways: in a series file, alone next to one, and with the
     * other minor bodies -- the same data each time. */
    {
        const double jd = 2451545.0;
        eph_position a, b, c;
        check(eph_load_file((dir + "eph-1as.bin").c_str()) == 0 &&
                  eph_position_tt(EPH_CHIRON, jd, &a) != 0,
              "eph-1as.bin has no Chiron");
        eph_unload_data();
        check(eph_load_file((dir + "eph-1as-chiron.bin").c_str()) == 0 &&
                  eph_position_tt(EPH_CHIRON, jd, &a) == 0 &&
                  eph_position_tt(EPH_CERES, jd, &p) != 0,
              "eph-1as-chiron.bin: Chiron, no Ceres");
        eph_unload_data();
        check(eph_load_file((dir + "eph-1as.bin").c_str()) == 0 &&
                  eph_load_file((dir + "eph-chiron.bin").c_str()) == 0 &&
                  eph_position_tt(EPH_CHIRON, jd, &b) == 0,
              "eph-1as.bin + eph-chiron.bin");
        eph_unload_data();
        check(eph_load_file((dir + "eph-1as.bin").c_str()) == 0 &&
                  eph_load_file((dir + "eph-asteroids.bin").c_str()) == 0 &&
                  eph_position_tt(EPH_CHIRON, jd, &c) == 0,
              "eph-1as.bin + eph-asteroids.bin");
        eph_unload_data();
        check(a.longitude == b.longitude && b.longitude == c.longitude &&
                  a.latitude == c.latitude,
              "Chiron identical in all three");
    }

    /* Each series level within its accuracy (max over the reference,
     * arcsec; the Moon is ~0.45" at the 1850/2140 ends at every level). */
    struct {
        const char* file;
        double planets, moon;
    } levels[] = {{"eph-full.bin", 0.15, 0.5},
                  {"eph-01as.bin", 0.2, 0.6},
                  {"eph-1as.bin", 1.0, 1.0}};
    for (const auto& l : levels) {
        if (eph_load_file((dir + l.file).c_str()) != 0) {
            std::printf("FAIL: cannot load %s\n", l.file);
            g_fails++;
            continue;
        }
        double err[EPH_BODY_COUNT];
        max_errors(err);
        double worst = 0.0;
        for (int b = 0; b < EPH_BODY_COUNT; ++b) {
            if (b == EPH_MOON || b == EPH_EARTH) continue;
            worst = std::fmax(worst, err[b]);
        }
        std::printf("%-14s max %.3f\" (planets, Sun, Pluto)  %.3f\" (Moon)\n",
                    l.file, worst, err[EPH_MOON]);
        check(worst <= l.planets && err[EPH_MOON] <= l.moon, l.file);
        eph_unload_data();
    }

    /* What is loaded: contents, dates, size and description, in load order. */
    {
        const struct {
            const char* file;
            int contents;
            double begin, end;
            const char* text;
        } files[] = {
            {"eph-1as-chiron.bin", EPH_DATA_SERIES | EPH_DATA_ASTEROIDS, 2287185.5, 2688955.5, "series: VSOP87D"},
            {"eph-chiron.bin", EPH_DATA_ASTEROIDS, 2305447.5, 2634157.5, "Chiron"},
            {"eph-asteroids.bin", EPH_DATA_ASTEROIDS, 2305447.5, 2634157.5, "asteroids: Ceres"},
            {"eph-stars.bin", EPH_DATA_STARS, 0, 0, "fixed stars"},
            {"eph-minor.bin", EPH_DATA_MINOR, 2415020.5, 2488070.5, "Minor planets: 180 bodies"},
            {"de440/de440-1900.bin", EPH_DATA_TABLES, 2415020.5, 2451544.5, "DE440 table 1900-2000, 0.002\""},
            {"de441/de441-m1000.bin", EPH_DATA_TABLES, 1355817.5, 1721059.5, "DE441 table -1000-0"},
        };
        const int n = (int)(sizeof(files) / sizeof(files[0]));
        eph_data_file f;
        check(eph_data_file_count() == 0 && eph_data_file_info(0, &f) == -1 &&
                  !eph_data_file_description(0),
              "no files");
        for (const auto& x : files) check(eph_load_file((dir + x.file).c_str()) == 0, x.file);
        check(eph_load_data("garbage, not a data file", 24) == -1 && eph_data_file_count() == n,
              "a rejected file is not listed");
        for (int i = 0; i < n; ++i) {
            const char* text = eph_data_file_description(i);
            const bool found = eph_data_file_info(i, &f) == 0 && text;
            const double size = (double)read_file(dir + files[i].file).size();
            if (!found || f.contents != files[i].contents || std::fabs(f.jd_begin - files[i].begin) > 1.0 ||
                std::fabs(f.jd_end - files[i].end) > 1.0 || f.size != size ||
                std::strncmp(text, files[i].text, std::strlen(files[i].text)) != 0) {
                std::printf("FAIL: %s: %d, %.1f-%.1f, %.0f bytes, %s\n", files[i].file, f.contents,
                            f.jd_begin, f.jd_end, f.size, text ? text : "NULL");
                g_fails++;
            }
        }
        check(eph_data_file_info(-1, &f) == -1 && eph_data_file_info(n, &f) == -1 &&
                  eph_data_file_info(0, nullptr) == -1 && !eph_data_file_description(n),
              "bad indices");
        eph_unload_data();
        check(eph_data_file_count() == 0, "unloaded");
    }

    if (g_fails == 0) std::printf("\nAll data checks passed.\n");
    return g_fails == 0 ? 0 : 1;
}
