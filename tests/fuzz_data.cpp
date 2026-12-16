// Fuzzes the data loader: mutates valid data files (fixing up the CRC so the
// damage reaches the parsers), loads them and evaluates every body, star and
// minor planet.  Usage: fuzz_data <iterations> <seed> <file>...  Run under
// AddressSanitizer + UBSan (make sanitize).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <cmath>
#include "ephemeris/ephemeris.h"
static uint32_t crc32z(const unsigned char* p, size_t n) {
    static uint32_t t[256]; static bool init = false;
    if (!init) { for (uint32_t i = 0; i < 256; i++) { uint32_t c = i; for (int k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320u ^ (c >> 1) : c >> 1; t[i] = c; } init = true; }
    uint32_t c = 0xFFFFFFFFu; for (size_t i = 0; i < n; i++) c = t[(c ^ p[i]) & 0xFF] ^ (c >> 8); return c ^ 0xFFFFFFFFu;
}
static uint64_t rng = 88172645463325252ull;
static uint64_t rnd() { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
int main(int argc, char** argv) {
    int iters = atoi(argv[1]); rng += atoi(argv[2]);
    std::vector<std::vector<unsigned char>> files;
    for (int i = 3; i < argc; i++) { FILE* f = fopen(argv[i], "rb"); if (!f) return 2; fseek(f, 0, SEEK_END); long n = ftell(f); fseek(f, 0, SEEK_SET); std::vector<unsigned char> b(n); if (fread(b.data(), 1, n, f) != (size_t)n) return 2; fclose(f); files.push_back(b); }
    long loaded = 0, rejected = 0;
    for (int it = 0; it < iters; it++) {
        eph_unload_data();
        for (auto& orig : files) {
            std::vector<unsigned char> b = orig;
            uint32_t nsec; memcpy(&nsec, &b[8], 4);
            int nm = 1 + rnd() % 4;
            for (int m = 0; m < nm; m++) {
                int mode = rnd() % 6;
                size_t pos;
                if (mode == 0) pos = 16 + rnd() % (24 * nsec);              // section table
                else if (mode <= 3) {                                        // near a section start (headers)
                    uint32_t s = rnd() % nsec; uint64_t off; memcpy(&off, &b[16 + 24 * s + 8], 8);
                    pos = off + rnd() % 96; if (pos >= b.size()) pos = b.size() - 1;
                } else pos = 16 + rnd() % (b.size() - 16);                   // anywhere
                int kind = rnd() % 5;
                if (kind == 0) b[pos] ^= 1u << (rnd() % 8);
                else if (kind == 1) b[pos] = rnd();
                else if (kind == 2) { for (int k = 0; k < 4 && pos + k < b.size(); k++) b[pos + k] = 0xFF; }
                else if (kind == 3) { for (int k = 0; k < 8 && pos + k < b.size(); k++) b[pos + k] = 0; }
                else { uint32_t v = rnd() % 3 ? (uint32_t)(rnd() % 70000) : 0x7FFFFFFFu; if (pos + 4 <= b.size()) memcpy(&b[pos & ~3ull], &v, 4); }
            }
            if (rnd() % 16 == 0) b.resize(16 + rnd() % (b.size() - 16));     // truncation
            uint32_t c = crc32z(&b[16], b.size() - 16); memcpy(&b[12], &c, 4);
            if (eph_load_data(b.data(), b.size()) == 0) loaded++; else rejected++;
        }
        volatile double sink = 0;
        for (int d = 0; d < 3; d++) {
            double jd = 2451545.0 + ((double)(rnd() % 2000000) / 1000000.0 - 1.0) * 250000.0;
            if (rnd() % 10 == 0) jd = (rnd() % 2) ? 1e9 : -1e7;
            eph_position p;
            for (int body = 0; body < EPH_BODY_COUNT; body++) { if (!eph_position_apparent_tt(body, jd, &p)) sink += p.longitude; double a, bb, cc; if (!eph_heliocentric_tt(body, jd, &a, &bb, &cc)) sink += a; }
            int ns = eph_star_count();
            for (int k = 0; k < 6 && ns > 0; k++) { int i = rnd() % ns; if (!eph_star_position_apparent_tt(i, jd, &p)) sink += p.latitude; const char* nm = eph_star_name(i); if (nm) { sink += strlen(nm); sink += eph_star_find(nm); } const char* de = eph_star_designation(i); if (de) sink += strlen(de); sink += eph_star_magnitude(i); }
            sink += eph_star_find("HIP 49669") + eph_star_find("alf Leo") + eph_star_find("HIP 99999999999999999999");
            sink += eph_ayanamsa(EPH_AYANAMSA_TRUE_CITRA, jd);
            int nmn = eph_minor_count();
            for (int k = 0; k < 4 && nmn > 0; k++) { int i = rnd() % nmn; if (!eph_position_apparent_tt((EPH_MINOR_BASE + i), jd, &p)) sink += p.distance; const char* nm = eph_minor_name(i); if (nm) sink += eph_minor_find(nm); }
        }
    }
    printf("ok: %ld loaded, %ld rejected\n", loaded, rejected);
    return 0;
}
