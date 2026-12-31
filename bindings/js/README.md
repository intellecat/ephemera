<div align="center">
  <img alt="Ephemera" src="https://raw.githubusercontent.com/intellecat/ephemera/main/assets/logo/lockup-horizontal-light.svg" width="420">

  <h3>The MIT-licensed Swiss Ephemeris (<code>sweph</code>) alternative — with NASA JPL DE440 precision.</h3>

  <p>
    Natal charts, planetary positions, 22 house systems, 42 tropical &amp; Vedic ayanamsas, solar &amp; lunar eclipses,<br>
    rise/set/twilight, 411 fixed stars, and 1,000+ asteroids — in a <strong>59 KB</strong> WebAssembly core with <strong>zero dependencies</strong>.
  </p>

  <p>
    <a href="https://www.npmjs.com/package/@astrologer/ephemera"><img src="https://img.shields.io/npm/v/@astrologer/ephemera?color=cb3837" alt="npm version"></a>
    <a href="https://github.com/intellecat/ephemera/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="MIT License"></a>
    <img src="https://img.shields.io/badge/dependencies-0-brightgreen" alt="Zero Dependencies">
    <img src="https://img.shields.io/badge/wasm%20core-59%20KB%20brotli-informational" alt="59 KB brotli WASM">
    <a href="https://github.com/intellecat/ephemera/blob/main/STABILITY.md"><img src="https://img.shields.io/badge/stability-1.x%20SemVer-success" alt="1.x SemVer Stable"></a>
  </p>

  <p>
    <a href="https://ephemera.astrologer.com.br"><strong>Live Interactive Demo</strong></a> ·
    <a href="https://github.com/intellecat/ephemera/blob/main/docs/guide.md">Full Guide</a> ·
    <a href="https://github.com/intellecat/ephemera/blob/main/docs/accuracy.md">Accuracy Report</a> ·
    <a href="https://www.npmjs.com/package/@astrologer/ephemera-de440">DE440 Tables</a> ·
    <a href="https://github.com/intellecat/ephemera">GitHub</a>
  </p>
</div>

---

## Install

```sh
npm install @astrologer/ephemera
```

Want full **0.002″ NASA JPL DE440** precision (pure Chebyshev, 6–10× faster)? Add the companion data package:

```sh
npm install @astrologer/ephemera @astrologer/ephemera-de440
```

## Quick Start

Works out of the box in **Node 20.16+**, **Bun**, **Deno**, **browsers**, **Vite**, **Webpack**, and **esbuild** — no native compilation, no WASI runtime, no external files required.

```js
import { createEphemera, Body, HouseSystem, Ayanamsa } from '@astrologer/ephemera';

const eph = await createEphemera();                     // 1" planetary data built in
const { jdUt, jdTt } = eph.utcToJd(2026, 6, 21, 12, 0, 0);

const sun  = eph.position(Body.Sun, jdUt);              // 90.1428° (0°08' Cancer), +0.9544°/day
const moon = eph.position(Body.Moon, jdUt);             // 175.22° (25°13' Virgo), +12.94°/day
const { cusps, fallback } = eph.housesInfo(jdUt, -0.1278, 51.5074, HouseSystem.Placidus);
                                                        // Asc 179.70°, MC 89.61°, fallback: false
const lahiri = eph.ayanamsa(Ayanamsa.Lahiri, jdTt);     // 24.2269° (sidereal = tropical − lahiri)
```

Need synchronous initialization on the server (Node 20.16+, Bun, Deno)? Drop `await`:

```js
import { createEphemeraSync, Body } from '@astrologer/ephemera';

const eph = createEphemeraSync();
const moon = eph.position(Body.Moon, eph.julianDate(2026, 6, 21.5));
```

> **Conventions:** Angles are in **degrees**, distances in **AU**, speeds in **deg/day**, and times in **Julian days** (UT or TT as each method name specifies). Calls that find nothing return `null`.

## Ephemera vs Swiss Ephemeris (`swisseph` / `sweph`)

Built as a drop-in, **MIT-licensed alternative to Swiss Ephemeris** for commercial web, mobile, and server apps — no AGPL copyleft, no commercial licensing fees, and no native C/C++ build toolchain required:

| | **Ephemera** | **Swiss Ephemeris** (`@swisseph/browser`) |
|---|---|---|
| **License** | **MIT** (free for commercial & closed-source apps) | AGPL or paid commercial license |
| **WASM core (brotli)** | **59 KB** (`0` runtime imports) | 174 KB |
| **Built-in data (1550–2650)** | **83 KB** (~0.5″ planets, Sun, Moon, Pluto) | Moshier mode (up to 3.2″ Moon, 2.5″ Pluto error) |
| **High-precision DE440** | **within 0.005″**, ~500 KB/century (`@astrologer/ephemera-de440`) | ~2 MB per 600 years (`.se1`) |
| **WASM speed (DE440)** | **~2 µs / position** (~200k Moon calls in 0.42 s) | ~5.5 µs / position (~1.1 s) |
| **13,000 BC – AD 17,000 at 0.002″** | **112 MB** (`@astrologer/ephemera-de441`: 3000 BC – AD 3000, 17.7 MB) | 118 MB |
| **Far from 2000** | **sidereal time 10″ at 3000 BC; all of NASA's eclipses found** | 40′; skips some after AD 12,000 |
| **House systems** | 22 | 24 (adds Gauquelin sectors) |
| **Verification** | Tested against JPL, NASA, ERFA & IAE | Long track record in astrology software |

The API is different: [Coming from Swiss Ephemeris](https://ephemera.astrologer.com.br/docs/from-swiss-ephemeris/) maps every function, flag and number. For AI coding agents: [llms.txt](https://ephemera.astrologer.com.br/llms.txt).

How we measured, and where Swiss Ephemeris is ahead: [accuracy](https://github.com/intellecat/ephemera/blob/main/docs/accuracy.md#compared-with-swiss-ephemeris).

## Recipes

### 1. Full JPL DE440 Precision (0.002″, 6–10× faster)

Load only the centuries your app needs from [`@astrologer/ephemera-de440`](https://www.npmjs.com/package/@astrologer/ephemera-de440) (100% pure JPL DE440 Chebyshev tables — zero VSOP87/ELP terms):

```js
import { createEphemera, Body } from '@astrologer/ephemera';
import { loadDe440 } from '@astrologer/ephemera-de440';

// Use module: '1as-chiron' if you also want automatic fallback outside 1900–2100
const eph = await createEphemera({ module: 'core', data: ['asteroids', 'stars'] });
await loadDe440(eph, { from: 1900, to: 2100 });         // loads 1900 + 2000 (~1 MB)

const moon = eph.position(Body.Moon, eph.julianDate(2026, 6, 21.5));
```

### 2. Rise, Set, Twilight & Local Sky Coordinates

```js
import { createEphemera, Body, RiseEvent, RiseFlag } from '@astrologer/ephemera';

const eph = await createEphemera();
const jd0 = eph.julianDate(2026, 6, 21.0);              // 2026-06-21 00:00 UT

// London (51.5074°N, 0.1278°W): upper-limb sunrise & civil dawn (-6°)
const sunrise = eph.riseSet(Body.Sun, RiseEvent.Rise, jd0, -0.1278, 51.5074); // 03:43 UT
const dawn = eph.riseSet(Body.Sun, RiseEvent.Rise, jd0, -0.1278, 51.5074, 0, {
  flags: RiseFlag.DiscCenter | RiseFlag.NoRefraction,
  horizonAlt: -6,                                       // -12° nautical, -18° astronomical
});                                                     // 02:55 UT

// Topocentric azimuth (clockwise from N), true altitude & refracted apparent altitude
const sky = eph.horizontal(Body.Sun, jd0 + 0.5, -0.1278, 51.5074);
                                                        // { azimuth: 178.9, altitude: 61.9, apparentAltitude: 61.9 }
```

### 3. Solar & Lunar Eclipses (Global, Local & Path Width)

```js
const jdUt = eph.julianDate(2026, 8, 1.0);

// Next global solar eclipse (UT in & out)
const ecl = eph.solarEclipseUT(jdUt);
// { type: Total, saros: 126, sarosMember: 48, coreDiameterKm: 129.5, maximum: 2026-08-12 17:45 UT, ... }

// Local circumstances in Madrid (skips wholly below-horizon eclipses by default)
const local = eph.solarEclipseLocalUT(jdUt, -3.7038, 40.4168);
// { obscuration: 1.0, magnitude: 0.999, sunset: 19:16 UT, partialVisible: true, maxVisible: true, ... }

const lunar = eph.lunarEclipseUT(jdUt);
```

> Pass `{ includeBelowHorizon: true }` to `solarEclipseLocal` / `solarEclipseLocalUT` to include eclipses wholly below the horizon. When `maxVisible` is `false` and `partialVisible` is `true`, `maximum` and `magnitude`/`obscuration` still report the geometric maximum — call `solarEclipseHowUT()` at `sunrise` or `sunset` for the maximum visible phase.

### 4. Returns, Ingresses, Stations & Fixed Stars

```js
const eph = await createEphemera({ data: ['stars'] });
const jd = eph.julianDate(2026, 6, 21.5);

// Retrograde stations, tropical ingresses & exact sidereal returns
const station  = eph.stationUT(Body.Mercury, jd);
const equinox  = eph.longitudeCrossing(Body.Sun, 0, jd);
const sidereal = eph.longitudeCrossing(Body.Sun, 0, jd, 1, 400, { ayanamsa: Ayanamsa.Lahiri });

// 411 IAU-named fixed stars (Hipparcos space motion + aberration + nutation)
const regulus = eph.starPosition(eph.starFind('Regulus'), jd); // 150.20° (0°12' Virgo)
```

## Pick Your Module & Data

`createEphemera({ module, data })` (or `createEphemeraSync`) selects a WASM module and stacks any combination of data packs:

| `module` | Size (brotli) | Built-in data |
|---|---|---|
| `'1as'` *(default)* | **127 KB** | ~0.5″ planets, Sun, Moon, Pluto (1550–2650) |
| `'1as-chiron'` | **152 KB** | the same + Chiron |
| `'core'` | **59 KB** | none — pair with `data` or `@astrologer/ephemera-de440` |
| `'lite'` | **48 KB** | none; omits eclipses, occultations & fixed stars |

**Packaged `data` names:** `'1as'`, `'01as'` (~0.2″), `'chiron'`, `'1as-chiron'`, `'01as-chiron'`, `'asteroids'` (Ceres, Pallas, Juno, Vesta, Chiron; 1600–2500), `'stars'` (411 named stars + Galactic Center). Raw `Uint8Array` buffers work in `data` or `eph.loadData(bytes)`.

**1,083 Minor Planets (optional):** download `eph-minor.bin` (180 popular asteroids, centaurs & TNOs, 5.7 MB) or `eph-minor-1000.bin` (numbered 1–1000, 17 MB) from [`data/`](https://github.com/intellecat/ephemera/tree/main/data), pass the bytes to `loadData`, and look up bodies with `eph.minorBody('Eros')` (or `'433'`, `'433 Eros'`).

## API Overview

| Category | Methods |
|---|---|
| **Setup & data** | `createEphemera`, `createEphemeraSync`, `fromWasm`, `fromWasmSync`, `loadData`, `unloadData`, `loadEmbedded`, `dataFiles`, `version`, `VERSION` |
| **Time & frames** | `julianDate`, `calendarDate`, `utcToJd`, `deltaT`, `utToTt`, `ttToUt`, `tdbMinusTt`, `siderealTime`, `equationOfTime`, `meanObliquity`, `trueObliquity`, `nutation`, `eclipticToEquatorial`, `eclipticToEquatorialSpeed` |
| **Positions & orbits** | `position`, `positionTT`, `heliocentric[UT]`, `topocentric`, `phenomena[UT]`, `orbit[UT]`, `bodyName` |
| **Houses & zodiac** | `ascMc`, `houses`, `housesInfo`, `houseAngles`, `housePosition`, `ayanamsa`, `ayanamsaCustom`, `ayanamsaLahiri`, `ayanamsaName` |
| **Horizon & rise/set** | `refraction`, `equatorialToHorizontal`, `horizontal`, `starHorizontal`, `riseSet`, `starRiseSet` |
| **Eclipses** | `solarEclipse[UT]`, `solarEclipseLocal[UT]`, `solarEclipseWhere[UT]`, `solarEclipseHow[UT]`, `lunarEclipse[UT]` |
| **Occultations** | `occultation`, `occultationLocal`, `starOccultation`, `starOccultationLocal` |
| **Event searches** | `longitudeCrossing`, `heliocentricCrossing[UT]`, `nodeCrossing[UT]`, `station[UT]` |
| **Stars & minor planets** | `starFind`, `starCount`, `starName`, `starDesignation`, `starMagnitude`, `starPosition`, `minorBody`, `minorCount`, `minorList` |
| **Utilities** | `midpoint`, `splitLongitude` |

<details>
<summary><strong>Supported Bodies (28 + 1,083 Minor Planets), House Systems (14) &amp; Ayanamsas (42)</strong></summary>

- **Bodies (`Body`):** `Sun`, `Moon`, `Mercury`, `Venus`, `Earth`, `Mars`, `Jupiter`, `Saturn`, `Uranus`, `Neptune`, `Pluto`, `Ceres`, `Pallas`, `Juno`, `Vesta`, `Chiron`, `MeanNode`, `TrueNode`, `MeanLilith`, `OscuLilith`, plus Hamburg School Uranian points (`Cupido`, `Hades`, `Zeus`, `Kronos`, `Apollon`, `Admetos`, `Vulkanus`, `Poseidon`) and any loaded minor planet via `minorBody()`.
- **House Systems (`HouseSystem`):** `WholeSign`, `Equal`, `Porphyry`, `Placidus`, `Koch`, `Regiomontanus`, `Campanus`, `Alcabitius`, `Topocentric`, `Vehlow`, `EqualMC`, `EqualAries`, `Meridian`, `Morinus`, `Carter`, `Horizon`, `Krusinski`, `APC`, `Sripati`, `PullenSD`, `PullenSR`, `Sunshine` — plus `houseAngles()` (Ascendant, MC, ARMC, Vertex, Equatorial Ascendant, Koch/Munkasey Co-Ascendants, Polar Ascendant) and polar-safe fallback reporting in `housesInfo()`.
- **Ayanamsas (`Ayanamsa`):** `Lahiri` (plus `Lahiri1940`, `LahiriVp285`, `LahiriIcrc`), `FaganBradley`, `Raman`, `Krishnamurti` (KP + Senthilathiban), `Yukteshwar`, `DeLuce`, `UshaShashi`, `DjwhalKhul`, `JnBhasin`, Babylonian (`Kugler1–3`, `Huber`, `EtaPiscium`, `Aldebaran`, `Britton`), `Hipparchos`, `Sassanian`, `J2000`/`J1900`/`B1950`, `Suryasiddhanta` & `Aryabhata` variants, `VettiusValens`, `Skydram`, `GalacticEquatorFiorenza`, 7 star-anchored systems (`TrueCitra`, `TrueRevati`, `TruePushya`, `TrueMula`, `GalacticCenter`, `GalacticCenterBrand`, `GalacticCenterCochrane`), plus `ayanamsaCustom()`.

</details>

Complete TypeScript declarations ship in `index.d.ts`.

## Runtimes & Browser Bundlers

Tested automatically in CI across Node, native browser ESM, Vite 5–8, Webpack 5, and esbuild:

| Environment | How to use |
|---|---|
| **Node 20.16+ / Bun / Deno** | Zero config — async & sync (`createEphemera`, `createEphemeraSync`, `loadDe440`, `loadDe440Sync`) |
| **Native browser ESM** | Zero config — serve the package directory (`demo.html` included) |
| **Vite 8 & Webpack 5** | Zero config — dev & production builds, including subpath `base` / `publicPath` |
| **Vite 5–7** | Production works out of the box; for `vite dev`, add `optimizeDeps.exclude` (below) |
| **esbuild** | Use explicit asset imports with `--loader:.wasm=file --loader:.bin=file` (below) |

<details>
<summary><strong>Vite 5–7 dev config &amp; esbuild explicit asset example</strong></summary>

**Vite 5–7 `vite.config.js`:**
```js
export default {
  optimizeDeps: {
    exclude: ['@astrologer/ephemera', '@astrologer/ephemera-de440'],
  },
};
```

**esbuild (or custom CDN / Vite `?url`):**
```js
import { fromWasm } from '@astrologer/ephemera';
import wasmUrl from '@astrologer/ephemera/wasm/ephemeris.wasm';
import dataUrl from '@astrologer/ephemera-de440/data/de440-2000.bin';

const bytes = async (url) => {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`Cannot fetch ${url}: ${res.status}`);
  return new Uint8Array(await res.arrayBuffer());
};

const eph = await fromWasm(await bytes(wasmUrl));
if (!eph.loadData(await bytes(dataUrl))) throw new Error('Invalid DE440 data');
```

</details>

## Other Platforms

The same MIT-licensed C core also ships natively for:

- **Python:** `pip install pyephemera` ([bindings/python](https://github.com/intellecat/ephemera/tree/main/bindings/python))
- **Swift (iOS / macOS):** Swift Package Manager ([bindings/swift](https://github.com/intellecat/ephemera/tree/main/bindings/swift))
- **Kotlin / Java (Android & JVM):** JitPack AAR ([bindings/kotlin](https://github.com/intellecat/ephemera/tree/main/bindings/kotlin))
- **C / C++:** CMake & Make ([include/ephemeris/ephemeris.h](https://github.com/intellecat/ephemera/blob/main/include/ephemeris/ephemeris.h))

## License & Provenance

**MIT License** — use it freely in open-source, commercial, or closed-source products; keep the copyright notice ([LICENSE](https://github.com/intellecat/ephemera/blob/main/LICENSE)).
Built from public-domain NASA/JPL DE440 & Horizons, NASA Eclipse Canon, IMCCE VSOP87D / ELP2000-82B, and ESA Hipparcos data. No third-party source code is included.

[Stability Policy](https://github.com/intellecat/ephemera/blob/main/STABILITY.md) · [Security Policy](https://github.com/intellecat/ephemera/blob/main/SECURITY.md) · [Changelog](https://github.com/intellecat/ephemera/blob/main/CHANGELOG.md) · [Methods & Sources](https://github.com/intellecat/ephemera/blob/main/docs/methods.md)
