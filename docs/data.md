# Data files

[README](../README.md) · [Guide](guide.md) · [Accuracy](accuracy.md) · [Data files](data.md) · [Methods](methods.md)

## Data files

| File                         | Size   | brotli | Contents                                      |
|------------------------------|--------|--------|-----------------------------------------------|
| `data/eph-1as.bin`           | 83 KB  | 68 KB  | series truncated to ~0.5″ (4,719 terms)       |
| `data/eph-01as.bin`          | 160 KB | 124 KB | series truncated to ~0.2″ (14,176 terms)      |
| `data/eph-full.bin`          | 323 KB | 238 KB | the full series (34,530 terms)                |
| `data/eph-*-chiron.bin`      | +26 KB | +25 KB | each level above with Chiron (1600–2500)      |
| `data/eph-chiron.bin`        | 26 KB  | 25 KB  | Chiron alone, to add to any series file       |
| `data/eph-asteroids.bin`     | 254 KB | 254 KB | Ceres, Pallas, Juno, Vesta, Chiron, 1600–2500 |
| `data/eph-stars.bin`         | 21 KB  | 16 KB  | 410 named stars and the Galactic Center       |
| `data/de440/de440-YEAR.bin`  | ~488 KB each | ~473 KB | pure-Chebyshev DE440 for YEAR..YEAR+100, ~0.002″ |

Chiron comes three ways with the same data: inside a series file
(`eph-1as-chiron.bin`), as its own file next to one (`eph-chiron.bin`),
or with the other minor bodies (`eph-asteroids.bin`).

The series files cover 1550–2650 (Pluto and the corrections) and work,
less accurately, outside it.  Load one series file, plus the asteroids if
you need them.  The series files include Pluto and the DE440 corrections;
truncation drops the VSOP87/ELP terms whose amplitude (times T^α at
1550/2650) is below a per-planet threshold chosen so the level holds over
1550–2650 (see `LEVEL_*` in the `Makefile`).

Several files can be loaded at once; a later file overrides what an
earlier one provides.  Each file is a small container (`src/data.h`):
typed sections used in place after loading, with a CRC-32, so a damaged
or mismatched file is rejected rather than giving wrong positions.

**DE440 tables.**  `data/de440/` holds one file per century (1550–1600,
1600–1700, …, 2600–2650; 5.3 MB in all, also published on npm as
`@astrologer/ephemera-de440`): load the ones you need, side by side.
Each (table format 4) stores **pure Chebyshev polynomials** fitted directly to JPL DE440 in
fixed-length segments with one absolute quantization step per body and a fixed
bit width per coefficient — zero VSOP87D or ELP2000-82B terms are evaluated when
a DE440 table covers the requested date, making DE440 evaluation 6–10× faster
than the analytical series.  Each body is fitted to 0.002″ (seen from the Earth
at its closest) and its speed to 0.01″/day; the Earth comes from the barycentre
and the Moon.  For dates no loaded table covers, a series file is used if one is
loaded.
Regenerate with `python3 tools/pack_ephemeris.py` (needs numpy + skyfield
+ pyerfa, the DE440 kernel, and `make && make tools`; `--target` sets the
accuracy, `--chunk` the years per file).

**DE441 tables.**  JPL DE441 outside 1550–2650 at the precision of the
DE440 tables, one file per millennium (3.5–3.9 MB), named after the
astronomical start year with `m` for minus: `de441-m3000.bin` covers
3001 BC – 2001 BC, `de441-1000.bin` 1000–1550, `de441-2650.bin` 2650–3000.
`data/de441/` holds 3000 BC – AD 3000 (six files, 17.7 MB, also on npm as
`@astrologer/ephemera-de441`); the 30 files for 13,000 BC – AD 17,000
(107 MB) are attached to the GitHub release.  They are table format 5,
which stores two bodies differently (below) and is read from library
1.1.0-rc.4 on.

Measured through the library against DE441 itself (positions on 12,000
random dates, speeds against DE441's velocities on 120,000): every body
within 0.0017″ and 0.0085″/day, the Moon's distance within 9 m and its
rate within 90 m/day.  The reference frame is ERFA's Vondrák precession;
in the century where ours blends it into IAU 2006 (1450–1550 and
2650–2750) the two models differ by up to 0.009″, and so do we from
either.  Where the tables meet DE440 the Moon steps by 0.34″ at 1550 (the
two ephemerides differ by that much there) and every other body by less
than 0.07″.  Regenerate with

    python3 tools/pack_ephemeris.py --kernel de441.bsp --prefix de441 --format 5 \
        --start -13000 --end 1550 --chunk 1000 --speed-target 0.02 --jobs 7 --out build/de441
    python3 tools/pack_ephemeris.py --kernel de441.bsp --prefix de441 --format 5 \
        --start 2650 --end 17000 --chunk 1000 --speed-target 0.02 --jobs 5 --out build/de441

(1 h 40 min on 12 cores; each job needs up to 5 GB).  `--speed-target 0.02`
bounds the jump of the derivative where segments meet, and so holds the
speeds to 0.01″/day.

**Table format 5.**  A table record (256 bytes instead of 160) adds a
representation per body and 12 parameters:

- *Cartesian* (most bodies), as format 4.
- *The Moon in its rotating mean orbital plane.*  The plane's node moves
  linearly and its inclination is fixed, both fitted to the millennium;
  the channels are the argument of latitude minus a linear mean one, the
  latitude above the plane (each to 0.002″), and the distance (to 50 m).
  The Moon's three Cartesian coordinates each swing by its whole orbit;
  these channels vary by a few degrees, so they take fewer bits (the
  Moon is 2.4 MB per millennium instead of 3.4 MB).
- *A Kepler ellipse plus a Cartesian residual* (Mercury): mean elements
  with linearly moving perihelion and node, fitted to the millennium; the
  residual is 0.00004 AU instead of 0.47 AU (0.58 MB instead of 1.2 MB).

The rest is format 4: Chebyshev segments, quantized coefficients with a
bit width per coefficient.  A file per millennium of DE441 is 3.6 MB in
format 5 and 5.5 MB in format 4, at the same precision.
The format is our own, built from public-domain JPL data, so no
third-party license applies.

## Compact encoding

The coefficient tables use a quantized layout to keep the files small
without measurable loss:

* **VSOP87D** — the secular (`C == 0`) terms are folded into an exact
  `double` polynomial (their amplitudes reach ~10⁴ rad/millennium and must
  not be float32); periodic terms are split into three amplitude tiers:
  wide (`{float, uint32, double}`, 16 bytes/term), medium SoA
  (`float` amplitude & frequency + `uint16` phase, 10 bytes/term), and
  small (`custom 16-bit float` amplitude + `uint16` phase + `float`
  frequency, 8 bytes/term).
* **ELP2000-82B** — main-problem terms store only a `float` amplitude and
  4 signed `int8` Delaunay multipliers (`D, l', l, F`) — 48 → 8 bytes/term,
  evaluated via precomputed angle-addition tables with zero per-term trig
  calls.  Perturbation terms are split into wide (16 bytes/term) and small
  (8 bytes/term) tiers.
* **Pluto and asteroids** — uniformly quantized, bit-packed Chebyshev
  coefficients (LSB-first stream with per-coefficient bit widths) and
  `uint16` knot offsets.
* **Fixed stars** — quantized 32-bit RA/Dec and milli-magnitude records
  (36 bytes/star) plus a compact string pool.

## Coefficient provenance and regeneration

The VSOP87D tables are downloaded from IMCCE (Observatoire de Paris) and
written to `data/vsop87d_data.cpp`; ELP2000-82B, Pluto, the DE440
corrections and the asteroid fits have their own generators in `tools/`
(the DE440 fits use the full `de440.bsp` kernel, 1550–2650, which is a
development download and never shipped).
These generated sources are not compiled into the library:
`tools/pack_series.cpp` packs them into the data files.

```sh
python3 tools/gen_vsop87.py        # downloads data/vsop87d/* and regenerates the tables
make tools && make data            # rebuilds data/eph-*.bin
```

The test reference file `tests/reference_data.h` is generated once from a
JPL DE440s kernel with Skyfield (reduced with ERFA/IAU-2006); the kernel is **not** part of the library
and is never shipped.  See `tools/make_reference.py` and
`tools/gen_reference.py` if you want to regenerate it.

## Layout

```
include/ephemeris/ephemeris.h   public C API
src/                            VSOP87, ELP2000 Moon, Pluto, asteroids,
                                DE440 corrections, data loader, DE440
                                table, frames, time, houses, searches,
                                phenomena, stars, eclipses
data/*_data.{h,cpp}             generated coefficient tables (sources of
                                the data files; only delta_t is compiled in)
data/*.bin                      data files
tools/                          coefficient, fit, data-file and reference
                                generators
tests/                          tests and their reference data (DE440,
                                ERFA, NASA, Indian Astronomical Ephemeris)
bindings/js/                    npm package @astrologer/ephemera
examples/positions.c            CLI that prints a chart
```
