#ifndef EPH_DATA_H
#define EPH_DATA_H

/* Series and tables loaded from data files (src/data.cpp).
 *
 * The coefficient structures are those of the data/ headers; their arrays
 * point into the loaded file buffers.  Each set is null/zero when no
 * loaded file provides it. */

#include <cstddef>
#include <cstdint>

#include "../data/asteroid_data.h"
#include "../data/corr_data.h"
#include "../data/elp_data.h"
#include "../data/pluto_data.h"
#include "../data/vsop87d_data.h"

namespace eph {

/* Container format (little-endian):
 *   0  "EPHD", u32 version (2: legacy sections 1..9, 3: includes compact 10..13),
 *      u32 section count, u32 CRC-32 (zlib) of everything from byte 16 on
 *  16  sections: u32 type, u32 id, u64 offset, u64 size  (24 bytes each)
 * Section payloads start at 8-byte aligned offsets. */
enum SectionType {
    kSectionVsop = 1,         /* id: planet | role << 8   */
    kSectionElp = 2,          /* id: role << 8            */
    kSectionPluto = 3,        /* Pluto fit                */
    kSectionCorrection = 4,   /* id: planet, or 10 (Moon) */
    kSectionAsteroid = 5,     /* id: 0..4 (Ceres..Chiron) */
    kSectionTable = 6,        /* DE440 residual table     */
    kSectionInfo = 7,         /* free text                */
    kSectionStars = 8,         /* fixed-star catalogue     */
    kSectionMinor = 9,         /* minor planets            */
    kSectionVsopCompact = 10,  /* compact VSOP87D          */
    kSectionElpCompact = 11,   /* compact ELP2000-82B      */
    kSectionChebCompact = 12,  /* bit-packed Chebyshev (id 0..4 ast, 255 Pluto) */
    kSectionStarsCompact = 13, /* compact fixed-star catalogue */
};

/* Series role: the theory used for analytical positions, or the truncated
 * base under a residual table. */
enum Role { kTheory = 0, kBase = 1 };

/* Compact VSOP87D small term (8 bytes). */
struct SmallVsopTerm {
    float c;
    uint16_t a16; /* 1-6-9 custom float (bias 48) */
    uint16_t b16; /* 16-bit phase in [0, 2pi) */
};
static_assert(sizeof(SmallVsopTerm) == 8, "SmallVsopTerm layout");

/* Extra compact terms alongside a vsop87d::Series. */
struct VsopExtra {
    const SmallVsopTerm* small;
    int nsmall;
    const float* med_a;
    const float* med_c;
    const uint16_t* med_b;
    int nmed;
};

/* Compact ELP2000-82B main-problem term: exact Delaunay multipliers (8 bytes). */
struct ElpMainCompact {
    float amp;
    int8_t d, lp, l, f;
};
static_assert(sizeof(ElpMainCompact) == 8, "ElpMainCompact layout");

/* Compact ELP2000-82B small perturbation term (8 bytes). */
struct ElpPertSmall {
    float ph1;
    uint16_t amp16;    /* 1-6-9 custom float (bias 48) */
    uint16_t packed16; /* top 2 bits: tpow, low 14 bits: phase */
};
static_assert(sizeof(ElpPertSmall) == 8, "ElpPertSmall layout");

struct ElpCompactCoord {
    const ElpMainCompact* main;
    int nmain;
    const elp::PertTerm* pert_wide;
    int npert_wide;
    const ElpPertSmall* pert_small;
    int npert_small;
};

/* Bit-packed Chebyshev intervals (Pluto, asteroids). */
struct PackedCheb {
    int nseg, ncoef;
    double t0, t_unit, quantum;
    int64_t segbits;
    const uint8_t* bits;       /* [3 * ncoef] */
    const uint16_t* t_off;     /* [nseg + 1] in t_unit days from t0 */
    const unsigned char* data; /* LSB-first bit stream + 8 bytes pad */
};

struct SeriesSet {
    bool vsop_ok[8];
    vsop87d::Body vsop[8];
    vsop87d::Series vsop_series[8][3][6];
    VsopExtra vsop_extra[8][3][6];
    bool elp_ok;
    bool elp_compact_ok;
    elp::Coord elp[3];
    ElpCompactCoord elp_compact[3];
};

/* Up to 64 tables and 64 files: the DE440 centuries (12), DE441's
 * millennia outside them (31 over its whole span) and the series, star,
 * asteroid and minor-planet files together. */
constexpr int kMaxTables = 64;

/* Legacy fixed star record (48 bytes). */
struct StarRecord {
    double ra, dec;
    float pm_ra, pm_dec, parallax, rv, vmag;
    uint32_t hip, name, designation;
};
static_assert(sizeof(StarRecord) == 48, "StarRecord layout");

/* Compact fixed star record (36 bytes). */
struct StarCompact {
    uint32_t ra_q;  /* [0, 2pi) in 2pi / 2^32 */
    int32_t dec_q;  /* [-pi/2, pi/2] in (pi/2) / (2^31 - 1) */
    float pm_ra, pm_dec, parallax, rv;
    uint32_t hip;
    int16_t vmag_milli; /* V magnitude * 1000 */
    uint16_t name, designation;
    uint16_t pad;
};
static_assert(sizeof(StarCompact) == 36, "StarCompact layout");

constexpr int kAsteroids = 5; /* Ceres, Pallas, Juno, Vesta, Chiron */

/* Minor-planet section: u32 count, u32 string pool size, `count` records,
 * the string pool (padded to 8 bytes), then each body's data at its
 * data_off (from the section start, 8-aligned): f64 t[nseg + 1] (piece
 * boundaries, TT), f64 c0[nseg][3] (constant terms), f32
 * c[nseg][3][ncoef - 1] (the other Chebyshev coefficients) of the
 * heliocentric ecliptic-J2000 position (AU). */
struct MinorRecord {
    uint32_t number, name; /* asteroid number, name offset in the pool */
    float h, g, radius, q; /* H, G, mean radius (km, 0: unknown), perihelion (AU) */
    uint32_t nseg, ncoef;
    uint64_t data_off, reserved;
};
static_assert(sizeof(MinorRecord) == 48, "MinorRecord layout");
constexpr int kMaxMinorSets = 8;

struct Data {
    SeriesSet set[2]; /* indexed by Role */
    bool pluto_ok;
    bool pluto_packed_ok;
    pluto_fit::Body pluto;
    PackedCheb pluto_packed;
    bool corr_ok[11];
    corr::Series corr[11];
    bool asteroid_ok[kAsteroids];
    bool asteroid_packed_ok[kAsteroids];
    ast::Body asteroid[kAsteroids];
    PackedCheb asteroid_packed[kAsteroids];
    struct {
        const unsigned char* p;
        uint64_t size;
    } tables[kMaxTables];
    /* Minor-planet sections in load order; bodies are numbered across
     * them. */
    struct {
        const MinorRecord* rec;
        int count;
        const char* pool;
        uint32_t pool_size;
        const unsigned char* base; /* section start */
    } minor[kMaxMinorSets];
    int nminor_sets;
    int nminor;
    const StarRecord* stars;
    const StarCompact* stars_compact;
    int nstars;
    const char* star_strings;
    uint64_t star_strings_size;
    int ntables;
    const unsigned char* base_section[9]; /* VSOP Mercury..Neptune, ELP */
    uint64_t base_size[9];
    uint32_t base_crc;
};

/* The current data (rebuilt on every load/unload). */
const Data& data();

/* Changes on every load/unload. */
int data_generation();
/* Whether a DE440 table file is loaded. */
bool tables_loaded();

/* The data file compiled into the library, if any (src/embedded_none.cpp
 * or one generated by tools/embed.cmake).  False when there is none. */
bool embedded_data(const unsigned char*& p, size_t& size);

/* Residual tables (src/compressed.cpp): parse the tables in data(). */
bool tables_attach();

}  // namespace eph

#endif
