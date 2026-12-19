<p align="center"><img alt="Ephemera" src="https://raw.githubusercontent.com/intellecat/ephemera/main/assets/logo/lockup-horizontal-light.svg" width="420"></p>

# @astrologer/ephemera

**A pocket-sized, MIT-licensed ephemeris for astrology and astronomy.**
JPL-grade planetary positions, houses, ayanamsas, eclipses, rise/set, fixed stars and
1,000+ asteroids, in a 50 KB WebAssembly core with no dependencies. It
works in Node 20.16+, browsers and bundlers.

- **Tiny:** 50 KB core plus 83 KB of planetary data, built in by default.
- **Accurate:** within 0.6″ of NASA JPL's DE440 over 1550–2650, or 0.03″
  with the high-precision tables.
- **MIT licensed:** use it in closed-source and commercial apps.
- **Complete for astrology:** 14 house systems, 42 ayanamsas, nodes and
  Lilith, Uranian points, eclipses, returns and stations, sidereal
  returns, planetary nodes and apsides, and 411 fixed stars.
- **Independently verified** against JPL, NASA's eclipse canon and
  India's official ephemeris. See the
  [accuracy page](https://github.com/intellecat/ephemera/blob/main/docs/accuracy.md).

```js
import { createEphemera, Body, HouseSystem, Ayanamsa } from '@astrologer/ephemera';

const eph = await createEphemera();                 // 1" data built in
const jd = eph.julianDate(2026, 1, 1.5);           // UT
const moon = eph.position(Body.Moon, jd);          // degrees, AU, per day
const cusps = eph.houses(jd, -0.1278, 51.5074, HouseSystem.Placidus);
const lahiri = eph.ayanamsa(Ayanamsa.Lahiri, eph.utToTt(jd));
```

Angles are in degrees and times are Julian days, UT or TT as each method's
name says.  Besides positions, houses (`housesInfo` also reports the polar
fallback to Porphyry), ayanamsas, searches, eclipses and stars (`starCount`,
`starName`, ...), there are:

- **Horizon, refraction and rise/set:** `refraction`, `equatorialToHorizontal`,
  `horizontal`, `starHorizontal`, `riseSet` and `starRiseSet` with `RiseEvent`
  (`Rise`, `Set`, `UpperTransit`, `LowerTransit`) and `RiseFlag` (`DiscUpper`,
  `DiscCenter`, `DiscLower`, `NoRefraction`, plus `horizonAlt` for twilight:
  `-6`/`-12`/`-18` with `flags: RiseFlag.DiscCenter | RiseFlag.NoRefraction`).
- **Eclipses (TT and UT):** `solarEclipse`/`solarEclipseUT`,
  `solarEclipseLocal`/`solarEclipseLocalUT` (skips wholly below-horizon eclipses
  by default; pass `includeBelowHorizon: true` to include them; returns
  `sarosMember`, `azimuth`, `sunrise`, `sunset`, `partialVisible`, `maxVisible`),
  `solarEclipseWhere`/`solarEclipseWhereUT` (includes `coreDiameterKm`),
  `solarEclipseHow`/`solarEclipseHowUT`, and `lunarEclipse`/`lunarEclipseUT`.
  When `maxVisible` is `false` and `partialVisible` is `true`, `maximum` and
  `magnitude`/`obscuration` still describe the geometric maximum; call
  `solarEclipseHow` (or `solarEclipseHowUT`) at `sunrise` or `sunset` for the
  maximum visible phase.
- **Time and frame helpers:** `utcToJd`, `calendarDate`, `ttToUt`,
  `siderealTime`, `equationOfTime`, `nutation`, `trueObliquity`,
  `eclipticToEquatorial`, `eclipticToEquatorialSpeed`, `heliocentric`,
  `midpoint` and `splitLongitude`.
- **Synchronous startup:** `createEphemeraSync({ module, data })` (Node/Deno)
  and `fromWasmSync(bytes)`.

For sidereal returns and ingresses pass `{ ayanamsa: Ayanamsa.Lahiri }` (or a
custom `{ jdT0, valueAtT0 }`) to `longitudeCrossing` or `heliocentricCrossing`.
`index.d.ts` documents them all.

## Modules and data

`createEphemera({ module, data })` (or `createEphemeraSync({ module, data })`)
picks a WebAssembly module and adds data files from the package:

| `module` | Size (brotli) | Data built in |
|---|---|---|
| `'1as'` (default) | 117 KB | 1" series, 1550–2650 |
| `'1as-chiron'` | 142 KB | the same plus Chiron |
| `'core'` | 50 KB | none: pass `data` |
| `'lite'` | 42 KB | none; no eclipses or fixed stars |

The `data` names are `'1as'`, `'01as'` (~0.2"), `'chiron'`,
`'1as-chiron'`, `'01as-chiron'`, `'asteroids'` (Ceres–Vesta and Chiron)
and `'stars'`.  Raw bytes work too, e.g. the pure-Chebyshev DE440 tables
(~0.002", ~488 KB per century) from **`@astrologer/ephemera-de440`** or the
repository's `data/de440/`:

```js
import { createEphemeraSync } from '@astrologer/ephemera';
import { loadDe440Sync } from '@astrologer/ephemera-de440';

const eph = createEphemeraSync({ module: 'core' });
loadDe440Sync(eph, { from: 1900, to: 2100 });
```

### Minor planets

More asteroids, centaurs and TNOs (1900–2100, ~0.5″) come in two optional
files from the repository, not in this package:

- `eph-minor.bin`, 180 popular bodies, 5.7 MB;
- `eph-minor-1000.bin`, numbered 1–1000, 17 MB.

```js
const url = 'https://raw.githubusercontent.com/intellecat/ephemera/main/data/eph-minor.bin';
const minor = new Uint8Array(await (await fetch(url)).arrayBuffer());
const eph = await createEphemera({ data: [minor] });
const eros = eph.minorBody('Eros');          // or '433', '433 Eros'
const pos = eph.position(eros, jd);
```

In a browser without a bundler, serve the package directory and
`createEphemera()` fetches the files next to `index.mjs`.  `demo.html` is a small
example page.

### Browser bundlers

With Vite 8 and Webpack 5, the normal asynchronous `createEphemera()` and
`loadDe440()` APIs work without custom asset configuration. Only the selected
module and data are fetched at runtime (a bundler may emit additional assets).
Vite 5–7 production builds also support these URLs, but their development
dependency optimizer relocates them without rewriting the asset paths. For
these versions, add this to `vite.config.js`:

```js
export default {
  optimizeDeps: {
    exclude: ['@astrologer/ephemera', '@astrologer/ephemera-de440'],
  },
};
```

Bundlers that do not process `new URL(..., import.meta.url)` asset references,
such as esbuild without an asset plugin, need explicit asset imports. For
esbuild, use `--loader:.wasm=file --loader:.bin=file`, and load the emitted URL
as bytes:

```js
import { fromWasm } from '@astrologer/ephemera';
import wasmUrl from '@astrologer/ephemera/wasm/ephemeris.wasm';
import dataUrl from '@astrologer/ephemera-de440/data/de440-2000.bin';
const bytes = async (url) => {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Cannot fetch ${url}: ${response.status}`);
  return new Uint8Array(await response.arrayBuffer());
};
const eph = await fromWasm(await bytes(wasmUrl));
if (!eph.loadData(await bytes(dataUrl))) throw new Error('Invalid DE440 data');
```

The explicit example loads only the 2000–2100 data chunk. Import additional
century chunks as required. Vite users can also use the `?url` suffix for
explicit imports. Node and Deno file loading and synchronous APIs are
unchanged.

## More

The C library, the accuracy figures, the methods and the references are
in the main repository: https://github.com/intellecat/ephemera.
License: MIT.
