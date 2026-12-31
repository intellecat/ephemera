# Data files

[README](../README.md) · [Guide](guide.md) · [Accuracy](accuracy.md) · [Data files](data.md) · [Methods](methods.md)

## Getting the files

Every package has planetary data for 1550–2650 built in, to about 0.5″.  You
need another file only for more precision, other dates, or more bodies:

| You want | File | Address |
|---|---|---|
| 1550–2650, to 0.005″ | `de440-YEAR.bin`, one per century: 1550, 1600, 1700 … 2600 | `https://cdn.jsdelivr.net/npm/@astrologer/ephemera-de440@1.3.0/data/` |
| 3000 BC – AD 3000 | `de441-m3000`, `-m2000`, `-m1000`, `-0`, `-1000` (to 1550), `-2650` (to 3000) `.bin` | `https://cdn.jsdelivr.net/npm/@astrologer/ephemera-de441@1.3.0/data/` |
| 13,000 BC – AD 17,000 | `de441-m13000.bin` … `de441-m4000.bin`, `de441-3000.bin` … `de441-16000.bin`, one per 1,000 years | `https://github.com/intellecat/ephemera/releases/download/1.3.0/` |
| Named stars; Ceres to Vesta | `eph-stars.bin`, `eph-asteroids.bin` | `https://cdn.jsdelivr.net/npm/@astrologer/ephemera@1.3.0/data/` |
| 180 minor planets; numbers 1–1000 | `eph-minor.bin`, `eph-minor-1000.bin` | `https://cdn.jsdelivr.net/gh/intellecat/ephemera@1.3.0/data/` |

A file is named after its first year; `m` means minus, and year 0 is 1 BC, so
`de441-m1000.bin` covers 1001 BC to 1 BC.  Web pages can load the CDN
addresses directly, but not the GitHub release files: copy those to your own
server.  In an app, ship the file or download it once and keep it.
In Python, [`download`](#downloading-from-python) does all this.

Load a file once at start-up, next to whatever is already loaded.  This gives
the Moon on 1 January 101 BC, at 44.7835° (the C API uses radians):

**JavaScript** (for these two ranges the npm packages
[`ephemera-de440`](../bindings/js-de440) and
[`ephemera-de441`](../bindings/js-de441) pick the files for you)

```js
import { createEphemera, Body } from '@astrologer/ephemera';

const eph = await createEphemera();
const url = 'https://cdn.jsdelivr.net/npm/@astrologer/ephemera-de441@1.3.0/data/de441-m1000.bin';
const ok = eph.loadData(new Uint8Array(await (await fetch(url)).arrayBuffer()));
if (!ok) throw new Error('not a valid data file');

const moon = eph.position(Body.Moon, eph.julianDate(-100, 1, 1));
```

**Python**

```python
import ephemera as eph

eph.download("de441", -200, 0)      # or load_data() with a path or bytes

moon = eph.position(eph.Body.MOON, eph.julian_date(-100, 1, 1))
```

**Swift**

```swift
import Ephemera
import Foundation

// A file in the app bundle, or downloaded earlier.
let file = URL(fileURLWithPath: "de441-m1000.bin")
guard Ephemera.loadData(contentsOf: file) else { fatalError("not a valid data file") }

let moon = Ephemera.position(.moon, jdUT: Ephemera.julianDate(-100, 1, 1))!
```

**Kotlin**

```kotlin
import io.github.intellecat.ephemera.*
import java.io.File

// Or loadData(bytes), e.g. assets.open("de441-m1000.bin").readBytes() on Android.
check(Ephemera.loadData(File("de441-m1000.bin"))) { "not a valid data file" }

val moon = Ephemera.position(Body.MOON, Ephemera.julianDate(-100, 1, 1.0))!!
```

**C**

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

int main(void) {
    eph_position moon;
    if (eph_load_file("de441-m1000.bin") != 0) return 1;
    if (eph_position_apparent_ut(EPH_MOON, eph_julian_date(-100, 1, 1), &moon) != 0) return 1;
    printf("%.4f\n", moon.longitude * 180 / 3.14159265358979);
    return 0;
}
```

Loading fails on a damaged or incomplete file, so check the result.  The C
library has no data built in: also load `data/eph-1as.bin` for dates your
table does not cover.

### Downloading from Python

`download` (pyephemera 1.4) fetches the files, checks their SHA-256, keeps them in
a cache folder and loads them.  Call it at start-up: it does not fetch a file
again, or load it twice.

```python
import ephemera as eph

eph.download("de440", 1900, 2100)   # 1550-2650; without years, all of it (5.5 MB)
eph.download("de441", -800, 100)    # the other dates; 3.7 MB per 1,000 years
eph.download("minor")               # 180 minor planets; "minor-1000": numbers 1-1000
```

Years are astronomical, and the last one is not included.  `load=False` only fills
the cache, e.g. while building a container image.  The folder is `cache_dir=`, else the
`EPHEMERA_CACHE` environment variable, else the user's cache folder
(`~/.cache/ephemera` on Linux).  It raises `OSError` if a file cannot be fetched and
`ValueError` if none covers the years.

### What is loaded

`dataFiles()` (Python `data_files()`; since 1.4) lists the files loaded, the
built-in one first: what each holds, its dates (TT), size and description.  Include
it in bug reports.

```js
import { createEphemera } from '@astrologer/ephemera';

const eph = await createEphemera({ data: ['stars'] });
for (const f of eph.dataFiles())
  console.log(f.contents, f.jdBegin, f.jdEnd, f.size, f.description);
```

`contents` adds up 1 (series), 2 (DE440 or DE441 tables), 4 (Chiron and
asteroids), 8 (minor planets) and 16 (stars): the constants `DataContents`.  In C:

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

int main(void) {
    eph_data_file f;
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;
    for (int i = 0; eph_data_file_info(i, &f) == 0; ++i)
        printf("%d %.1f %.1f %.0f %s\n", f.contents, f.jd_begin, f.jd_end, f.size,
               eph_data_file_description(i));
    return 0;
}
```

## The files

| File                         | Size   | brotli | Contents                                      |
|------------------------------|--------|--------|-----------------------------------------------|
| `data/eph-1as.bin`           | 83 KB  | 68 KB  | series truncated to ~0.5″ (4,719 terms)       |
| `data/eph-01as.bin`          | 160 KB | 123 KB | series truncated to ~0.2″ (14,176 terms)      |
| `data/eph-full.bin`          | 323 KB | 238 KB | the full series (34,530 terms)                |
| `data/eph-*-chiron.bin`      | +26 KB | +25 KB | each level above with Chiron (1600–2500)      |
| `data/eph-chiron.bin`        | 26 KB  | 25 KB  | Chiron alone, to add to any series file       |
| `data/eph-asteroids.bin`     | 254 KB | 254 KB | Ceres, Pallas, Juno, Vesta, Chiron, 1600–2500 |
| `data/eph-stars.bin`         | 21 KB  | 16 KB  | 410 named stars and the Galactic Center       |
| `data/de440/de440-YEAR.bin`  | ~500 KB each | ~485 KB | pure-Chebyshev DE440 for YEAR..YEAR+100, ~0.002″ |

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
1600–1700, …, 2600–2650; 5.5 MB in all, also published on npm as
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
DE440 tables, one file per millennium (3.6–4.0 MB), named after the
astronomical start year with `m` for minus: `de441-m3000.bin` covers
3001 BC – 2001 BC, `de441-1000.bin` 1000–1550, `de441-2650.bin` 2650–3000.
`data/de441/` holds 3000 BC – AD 3000 (six files, 17.7 MB, also on npm as
`@astrologer/ephemera-de441`); the 30 files for 13,000 BC – AD 17,000
(107 MB) are attached to the GitHub release.  They are table format 5,
which stores two bodies differently (below) and is read from library
1.1 on.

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
