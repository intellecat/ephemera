<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo/lockup-horizontal-dark.svg">
    <img alt="Ephemera" src="assets/logo/lockup-horizontal-light.svg" width="460">
  </picture>

  <h3>A pocket-sized, MIT-licensed Swiss Ephemeris (<code>sweph</code>) alternative — with NASA JPL DE440 precision.</h3>

  <p>
    Planetary positions, 14 house systems, 42 ayanamsas, solar &amp; lunar eclipses, rise/set/twilight,<br>
    411 fixed stars, and 1,000+ asteroids — in a dependency-free C library and a <strong>53 KB</strong> WebAssembly core.
  </p>

  <p>
    <a href="https://www.npmjs.com/package/@astrologer/ephemera"><img src="https://img.shields.io/npm/v/@astrologer/ephemera?color=cb3837" alt="npm"></a>
    <a href="https://pypi.org/project/pyephemera/"><img src="https://img.shields.io/pypi/v/pyephemera?color=3775a9" alt="PyPI"></a>
    <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="license: MIT"></a>
    <img src="https://img.shields.io/badge/dependencies-0-brightgreen" alt="dependencies: 0">
    <img src="https://img.shields.io/badge/wasm%20core-53%20KB%20brotli-informational" alt="wasm core: 53 KB">
    <a href="STABILITY.md"><img src="https://img.shields.io/badge/stability-1.x%20SemVer-success" alt="1.x SemVer"></a>
  </p>

  <p>
    <a href="https://ephemera.astrologer.com.br"><strong>Live Interactive Demo</strong></a> ·
    <a href="docs/guide.md">Guide</a> ·
    <a href="docs/accuracy.md">Accuracy</a> ·
    <a href="docs/data.md">Data Files</a> ·
    <a href="STABILITY.md">Stability</a> ·
    <a href="https://www.npmjs.com/package/@astrologer/ephemera-de440">DE440 Tables</a>
  </p>
</div>

```js
import { createEphemera, Body } from '@astrologer/ephemera';

const eph = await createEphemera();       // planetary data built in
const jd = eph.julianDate(2026, 1, 1.5);  // 1 Jan 2026, 12:00 UT
eph.position(Body.Moon, jd);              // { longitude: 74.23, latitude: 5.05, longitudeSpeed: 15.04, … }
```

## Why Ephemera

- **Tiny.** A 53 KB WebAssembly core, plus 83 KB of data for all the
  planets to ~0.5″. Swiss Ephemeris needs about 2 MB of data files for full
  precision over 600 years.
- **Accurate.** Within 0.03″ (0.002″ median) of NASA JPL's DE440 over 1550–2650 with the
  high-precision tables, and within 0.6″ with the smallest data file.
- **Fast.** Pure-Chebyshev DE440 tables evaluate in ~2 µs per position in WebAssembly
  (~200,000 Moon positions in 0.42 s) — about 2.7× faster than Swiss Ephemeris WASM.
- **MIT licensed.** Use it in closed-source and commercial apps, with no
  AGPL obligations and no licence fee.
- **Runs anywhere.** C and C++, Python, Swift (iOS, macOS), Kotlin and
  Java (Android), WebAssembly, Node and browsers, from one codebase with no
  dependencies and no runtime imports.
- **Complete for astrology.** 14 house systems, 42 ayanamsas, nodes and
  Lilith, Uranian points, fixed stars, eclipses, returns, stations and
  1,000+ asteroids.
- **Independently verified.** Every feature is tested against JPL, NASA's
  eclipse canon, India's official ephemeris or an independent
  implementation. See [accuracy](docs/accuracy.md).

## Compared with Swiss Ephemeris (`swisseph` / `sweph`)

|  | Ephemera | Swiss Ephemeris |
|---|---|---|
| Licence | **MIT** | AGPL or paid commercial licence |
| WebAssembly core | **131 KB (53 KB brotli)** | 425 KB (174 KB brotli), `@swisseph/browser` |
| Data for ~0.5″ planets and Moon | **83 KB, 1550–2650** | Moshier mode needs no files, but is up to 3.2″ off for the Moon and 2.5″ for Pluto (1850–2140) |
| High-precision data | 0.03″ max, 0.002″ median: 5.3 MB for 1550–2650 (~488 KB/century, `@astrologer/ephemera-de440`) | about 2 MB per 600 years (1800–2400) |
| WASM speed (DE440) | **~2 µs / position** (~200k Moon calls in 0.42 s) | ~5.5 µs / position (~1.1 s) |
| Date range | 1550–2650 (DE440) and **13,000 BC – AD 17,000 (DE441) at 0.002″: 107 MB** (17.7 MB on npm for 3000 BC – AD 3000) | 13,000 BC – AD 17,000 at 0.002″: 118 MB |
| Long-term precession | **Vondrák et al. (2011), within 0.001 mas of ERFA** | its own model: 6″ from ERFA's at 2000 BC, 36″ at 11,000 BC |
| Sidereal time (houses, rise/set) far from 2000 | **within 0.5″ over AD 0–3000, 12″ at 3000 BC** | 5′ off at AD 0, 40′ at 3000 BC |
| Eclipses | **all 1,721 of NASA's canon (2000 BC – AD 2800) found** | skips some central eclipses after AD 12,000 |
| True lunar node, 3000 BC – AD 1000 | **0.1″ from DE441** | 71″ |
| Osculating Lilith, 3000 BC – AD 1000 | 1.2″ (0.19″ median) | **0.8″ (0.13″ median)** |
| House systems | 14 | **~25** |
| Asteroids | 1,083 pre-built (1900–2100) | **any numbered asteroid** from its own files |
| Verification | tested against JPL, NASA, IAE and ERFA in this repository, and compared function by function with Swiss Ephemeris over 13,000 BC – AD 17,000 | long track record in astrology software |

**How we compared** (December 2026, Ephemera 1.1.0-rc.3, and rc.4 for the
rows its DE441 tables and nutation changed, against Swiss Ephemeris 2.10.04
with its full `.se1` files): 1,500 random dates over
13,000 BC – AD 17,000 at random places, about 60 quantities (positions,
houses, sidereal time, ayanamsas, stars, eclipses, crossings, rise and set),
with Swiss Ephemeris given our ΔT so that UT results compare like for like.
Each disagreement was settled against an independent reference: JPL DE441
(via Skyfield), ERFA's long-term precession with the CIO locator integrated
along its pole, and NASA's Five Millennium Canon.  The rows above are where
one library was measurably closer to the reference; elsewhere the two agree
within the differences of frame and ΔT model.  Swiss Ephemeris was used as a
test oracle only: none of its code or data is in Ephemera.

Far from 2000 both libraries are much finer than what limits accuracy
there: ΔT, uncertain by minutes before about 500 BC and by hours at
10,000 BC.  Ephemera follows the current standards for it (Stephenson,
Morrison & Hohenkerk, 2021 update) and for the frame (Vondrák et al. 2011).

## Quick start

**JavaScript or TypeScript** (Node 20.16+, Bun, Deno, browsers, Vite, Webpack, esbuild):

```sh
npm install @astrologer/ephemera                    # built-in 1" planetary data
npm install @astrologer/ephemera-de440              # optional 0.002" JPL DE440 tables
npm install @astrologer/ephemera-de441              # optional DE441, 3000 BC - AD 3000
```

```js
import { createEphemera, Body, HouseSystem, Ayanamsa } from '@astrologer/ephemera';

const eph = await createEphemera();                                   // or createEphemeraSync() on Node/Bun/Deno
const jd = eph.julianDate(2026, 1, 1.5);                              // UT
const sun = eph.position(Body.Sun, jd);                               // degrees, AU, per day
const cusps = eph.houses(jd, -0.1278, 51.5074, HouseSystem.Placidus); // London
const lahiri = eph.ayanamsa(Ayanamsa.Lahiri, eph.utToTt(jd));         // sidereal = tropical − ayanamsa
const eclipse = eph.solarEclipseUT(jd);                               // the next solar eclipse (UT)
```

**Python** (3.9+; wheels for Linux, macOS and Windows):

```sh
pip install pyephemera
```

```python
import ephemera as eph

jd = eph.julian_date(2026, 1, 1.5)                                    # UT
moon = eph.position(eph.Body.MOON, jd)                                # degrees, AU, per day
cusps = eph.houses(jd, -0.1278, 51.5074, eph.HouseSystem.PLACIDUS)    # London
```

**Swift** (iOS, macOS, Linux via Swift Package Manager — see [bindings/swift](bindings/swift)):

```swift
.package(url: "https://github.com/intellecat/ephemera", from: "1.0.2")
```

**Kotlin & Java** (Android & JVM via JitPack — see [bindings/kotlin](bindings/kotlin)):

```kotlin
implementation("com.github.intellecat:ephemera:1.0.2")
```

**C** (any C or C++ compiler; build with CMake or `make`):

```c
#include "ephemeris/ephemeris.h"

eph_load_file("data/eph-1as.bin");                    /* once, at start-up */
double jd = eph_julian_date(2026, 1, 1.5);            /* UT */
eph_position moon;
eph_position_apparent_ut(EPH_MOON, jd, &moon);         /* radians, AU, per day */
```

## Features

| Positions | Astrology | Astronomy | Time |
|---|---|---|---|
| ✅ Sun, Moon, planets, Pluto | ✅ 14 house systems | ✅ Solar eclipses (global, local, path width, horizon) | ✅ UTC with leap seconds, ΔT |
| ✅ Geocentric, topocentric, heliocentric | ✅ Vertex, co-ascendants, polar ascendant | ✅ Lunar eclipses with saros & member | ✅ Sidereal time (IAU 2006) |
| ✅ Ceres, Pallas, Juno, Vesta, Chiron | ✅ 42 ayanamsas and custom ones | ✅ Rise, set, transit & refraction | ✅ Equation of time |
| ✅ 1,083 more asteroids, centaurs, TNOs | ✅ Mean and true node, Lilith | ✅ Azimuth & altitude (bodies & stars) | ✅ Nutation, mean & true obliquity |
| ✅ Speeds, retrograde motion | ✅ Uranian points (Hamburg School) | ✅ Phase, elongation, magnitude, 411 stars | ✅ Ecliptic ↔ equatorial (+ speeds) |
| ✅ Apparent places (light-time, aberration) | ✅ Returns, ingresses, stations, sidereal returns | ✅ Planetary orbits, nodes & apsides | ✅ Midpoints, sign/degree split |

All features are covered in the [guide](docs/guide.md).

## Pick your data

Load one planetary file; everything else is optional.

| File | Size | Accuracy | Covers |
|---|---|---|---|
| `eph-1as.bin` (built into the npm default) | 83 KB | ~0.5″ | planets, Sun, Moon, Pluto, 1550–2650 |
| `eph-01as.bin` | 160 KB | ~0.2″ | the same |
| `eph-full.bin` | 323 KB | ~0.15″ | the same |
| `de440/de440-YEAR.bin` (`@astrologer/ephemera-de440`) | ~488 KB per century | 0.03″ (0.002″ median) | pure-Chebyshev DE440, per century |
| `de441/de441-YEAR.bin` (`@astrologer/ephemera-de441`) | ~3.6 MB per millennium | 0.002″ (0.0002″ median) | DE441 outside 1550–2650: 3000 BC – AD 3000 on npm, 13,000 BC – AD 17,000 in the release |
| `eph-chiron.bin`, `eph-asteroids.bin` | 26 KB, 254 KB | 0.02″ | Chiron; Ceres to Vesta and Chiron, 1600–2500 |
| `eph-stars.bin` | 21 KB | 0.015″ | 411 named stars |
| `eph-minor.bin`, `eph-minor-1000.bin` | 5.7 MB, 17 MB | 0.25″ | 180 popular minor planets; numbered 1–1000, 1900–2100 |

Details are in [data files](docs/data.md).

## Build

```sh
make -j && make test            # or: cmake -S . -B build && cmake --build build && ctest --test-dir build
make wasm && make npm           # WebAssembly modules and the npm package (needs zig and node)
make python-test                # the Python package: builds a wheel and tests it
make sanitize                   # the tests, hostile inputs and fuzzing under ASan + UBSan
```

## Documentation

- [Guide](docs/guide.md): building, the C and JS APIs, and every feature.
- [Accuracy](docs/accuracy.md): what each feature is tested against, and
  the full error tables.
- [Data files](docs/data.md): contents, formats and how to regenerate them.
- [Methods](docs/methods.md): theories, references and data sources.
- [Stability](STABILITY.md): what 1.x keeps stable (API, ABI, data files,
  results, threads) and what a release may change.
- [Security](SECURITY.md): how to report a problem privately.
- [Changelog](CHANGELOG.md), with a migration table from 0.6.

## License

MIT, see [LICENSE](LICENSE). Use it anywhere, open or closed source,
commercial or not; keep the copyright notice. The library is built from
public data: JPL DE440 and Horizons, NASA's eclipse catalogues, VSOP87 and
ELP2000-82B, and Hipparcos. Details are in [methods](docs/methods.md#data-sources).
No third-party code is included.
