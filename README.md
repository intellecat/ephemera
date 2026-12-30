<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo/lockup-horizontal-dark.svg">
    <img alt="Ephemera" src="assets/logo/lockup-horizontal-light.svg" width="460">
  </picture>

  <h3>A pocket-sized, MIT-licensed Swiss Ephemeris (<code>sweph</code>) alternative — with NASA JPL DE440 precision.</h3>

  <p>
    Planetary positions, 22 house systems, 42 ayanamsas, solar &amp; lunar eclipses, rise/set/twilight,<br>
    411 fixed stars, and 1,000+ asteroids — in a dependency-free C library and a <strong>58 KB</strong> WebAssembly core.
  </p>

  <p>
    <a href="https://www.npmjs.com/package/@astrologer/ephemera"><img src="https://img.shields.io/npm/v/@astrologer/ephemera?color=cb3837" alt="npm"></a>
    <a href="https://pypi.org/project/pyephemera/"><img src="https://img.shields.io/pypi/v/pyephemera?color=3775a9" alt="PyPI"></a>
    <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="license: MIT"></a>
    <img src="https://img.shields.io/badge/dependencies-0-brightgreen" alt="dependencies: 0">
    <img src="https://img.shields.io/badge/wasm%20core-58%20KB%20brotli-informational" alt="wasm core: 58 KB">
    <a href="STABILITY.md"><img src="https://img.shields.io/badge/stability-1.x%20SemVer-success" alt="1.x SemVer"></a>
  </p>

  <p>
    <a href="https://ephemera.astrologer.com.br"><strong>Live Interactive Demo</strong></a> ·
    <a href="https://ephemera.astrologer.com.br/docs/getting-started/">Docs</a> ·
    <a href="https://ephemera.astrologer.com.br/docs/from-swiss-ephemeris/">From Swiss Ephemeris</a> ·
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

- **Tiny.** A 58 KB WebAssembly core, plus 83 KB of data for all the
  planets to ~0.5″. Swiss Ephemeris needs about 2 MB of data files for full
  precision over 600 years.
- **Accurate.** Within 0.005″ of NASA JPL's DE440 over 1550–2650 with the
  high-precision tables, and to about 0.6″ with the smallest data file.
- **Fast.** Pure-Chebyshev DE440 tables evaluate in ~2 µs per position in WebAssembly
  (~200,000 Moon positions in 0.42 s) — about 2.7× faster than Swiss Ephemeris WASM.
- **MIT licensed.** Use it in closed-source and commercial apps, with no
  AGPL obligations and no licence fee.
- **Runs anywhere.** C and C++, Python, Swift (iOS, macOS), Kotlin and
  Java (Android), WebAssembly, Node and browsers, from one codebase with no
  dependencies and no runtime imports.
- **Complete for astrology.** 22 house systems, 42 ayanamsas, nodes and
  Lilith, Uranian points, fixed stars, eclipses, occultations, returns, stations and
  1,000+ asteroids.
- **Independently verified.** Every feature is tested against JPL, NASA's
  eclipse canon, India's official ephemeris or an independent
  implementation. See [accuracy](docs/accuracy.md).

## Compared with Swiss Ephemeris (`swisseph` / `sweph`)

|  | Ephemera | Swiss Ephemeris |
|---|---|---|
| Licence | **MIT** | AGPL or paid commercial licence |
| WebAssembly core | **145 KB (58 KB brotli)** | 425 KB (174 KB brotli), `@swisseph/browser` |
| Data for ~0.5″ planets and Moon | **83 KB, 1550–2650** | none (Moshier mode), but up to 3.2″ off |
| High-precision data, 1550–2650 | 0.002″: 5.5 MB (`@astrologer/ephemera-de440`) | about 2 MB per 600 years |
| WASM speed (DE440) | **~2 µs / position** | ~5.5 µs / position |
| 13,000 BC – AD 17,000 at 0.002″ | **112 MB** (npm: 3000 BC – AD 3000, 17.7 MB) | 118 MB |
| Sidereal time at AD 0 / 3000 BC | **0.4″ / 10″** | 5′ / 40′ |
| Eclipses far from 2000 | **all of NASA's canon found** | skips some after AD 12,000 |
| True node, 3000 BC – AD 1000 | **0.1″** | 71″ |
| House systems | 22 | 24 (adds Gauquelin sectors) |
| Asteroids | 1,083 pre-built (1900–2100) | **any numbered asteroid** |

Errors are against JPL DE440/DE441, NASA's eclipse canon and ERFA; how we
measured, and more rows, in [accuracy](docs/accuracy.md#compared-with-swiss-ephemeris).

## Quick start

Moving from `swisseph` or `pyswisseph`? The API is different:
[Coming from Swiss Ephemeris](https://ephemera.astrologer.com.br/docs/from-swiss-ephemeris/) maps every
function, flag and number. Common tasks,
copy-ready: [recipes](docs/recipes.md). For AI coding agents: [llms.txt](https://ephemera.astrologer.com.br/llms.txt).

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
const lahiri = eph.ayanamsa(Ayanamsa.Lahiri, eph.utToTt(jd));         // subtract, with the nutation, for sidereal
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
.package(url: "https://github.com/intellecat/ephemera", from: "1.3.0")
```

**Kotlin & Java** (Android & JVM via JitPack — see [bindings/kotlin](bindings/kotlin)):

```kotlin
implementation("com.github.intellecat:ephemera:1.3.0")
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

| | |
|---|---|
| **Positions** | Sun, Moon, planets and Pluto: geocentric, topocentric or heliocentric, apparent places, speeds and retrogrades. Ceres, Pallas, Juno, Vesta, Chiron and 1,083 more asteroids, centaurs and TNOs |
| **Astrology** | 22 house systems, the Vertex and co-ascendants, 42 ayanamsas and custom ones, nodes and Lilith, Uranian points, returns, ingresses and stations, midpoints |
| **Eclipses** | Solar (global, local, path width, horizon) and lunar, with saros numbers |
| **Occultations** | The Moon hiding a planet, asteroid or star: anywhere, or from a place with contact times |
| **Sky** | Rise, set and transit with refraction, azimuth and altitude, phase, elongation and magnitude, 411 named stars, planetary orbits, nodes and apsides |
| **Time and frames** | UTC with leap seconds, ΔT, sidereal time, equation of time, nutation and obliquity, ecliptic ↔ equatorial |

All features are covered in the [guide](docs/guide.md).

## Pick your data

Load one planetary file; everything else is optional.

| File | Size | Accuracy | Covers |
|---|---|---|---|
| `eph-1as.bin` (built into the npm default) | 83 KB | ~0.5″ | planets, Sun, Moon, Pluto, 1550–2650 |
| `eph-01as.bin` | 160 KB | ~0.2″ | the same |
| `eph-full.bin` | 323 KB | ~0.15″ | the same |
| `de440/de440-YEAR.bin` (`@astrologer/ephemera-de440`) | ~500 KB per century | 0.002″ (0.0002″ median) | pure-Chebyshev DE440, per century |
| `de441/de441-YEAR.bin` (`@astrologer/ephemera-de441`) | ~3.6 MB per millennium | 0.002″ (0.0002″ median) | DE441 outside 1550–2650: 3000 BC – AD 3000 on npm, 13,000 BC – AD 17,000 in the release |
| `eph-chiron.bin`, `eph-asteroids.bin` | 26 KB, 254 KB | 0.02″ | Chiron; Ceres to Vesta and Chiron, 1600–2500 |
| `eph-stars.bin` | 21 KB | 0.015″ | 411 named stars |
| `eph-minor.bin`, `eph-minor-1000.bin` | 5.7 MB, 17 MB | 0.25″ | 180 popular minor planets; numbered 1–1000, 1900–2100 |

Where to download each file and how to load it in your language: [getting the files](docs/data.md#getting-the-files).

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
