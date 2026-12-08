<p align="center"><img alt="Ephemera" src="https://raw.githubusercontent.com/intellecat/ephemera/main/assets/logo/lockup-horizontal-light.svg" width="420"></p>

# @astrologer/ephemera-de440

Pure-Chebyshev **NASA JPL DE440** century tables (`1550–2650`) for [`@astrologer/ephemera`](https://www.npmjs.com/package/@astrologer/ephemera). MIT licensed, zero dependencies.

- **JPL accuracy:** ~0.002″ median (0.004″ max over 1850–2140; 0.03″ max over 1550–2650).
- **Fast:** pure Chebyshev polynomials with zero VSOP87D or ELP2000-82B evaluation — roughly **6–10× faster** than Ephemera's analytical series (~2 µs per body position in WebAssembly, ~27 ms synchronous startup for four centuries).
- **Pay only for the centuries you need:** 12 self-contained files (~488 KB per full century, 243 KB for the 1550 and 2600 half-centuries; 5.3 MB total).

## Install

```sh
npm install @astrologer/ephemera @astrologer/ephemera-de440
```

## Quick start

### Async (Node, Deno, browsers)

```js
import { createEphemera, Body } from '@astrologer/ephemera';
import { loadDe440 } from '@astrologer/ephemera-de440';

const eph = await createEphemera({ module: 'core' });
await loadDe440(eph, { from: 1900, to: 2100 }); // loads 1900 + 2000 (~975 KB)

const jd = eph.julianDate(2026, 6, 21.5);
const moon = eph.position(Body.Moon, jd);
```

### Synchronous (Node ≥ 20.16 / 22.3, Deno)

```js
import { createEphemeraSync, Body } from '@astrologer/ephemera';
import { loadDe440Sync } from '@astrologer/ephemera-de440';

const eph = createEphemeraSync({ module: 'core' });
loadDe440Sync(eph, { from: 1900, to: 2100 });

const jd = eph.julianDate(2026, 6, 21.5);
const moon = eph.position(Body.Moon, jd);
```

## What's covered & fallback behavior

Each DE440 table provides **Sun, Moon, Mercury, Venus, Earth, Mars, Jupiter, Saturn, Uranus, Neptune, and Pluto** (which also powers eclipses, lunar true node / osculating Lilith, phenomena, and fixed-star aberration).

- **Combining with Chiron, asteroids, or fixed stars:** pass them when creating Ephemera, then load DE440:
  ```js
  const eph = createEphemeraSync({ module: 'core', data: ['asteroids', 'stars'] });
  loadDe440Sync(eph, { from: 1900, to: 2100 });
  ```
- **Dates outside your loaded DE440 centuries:**
  - With `module: 'core'` (no analytical series loaded), `position()` returns `null` outside the loaded centuries.
  - With `module: '1as'` or `module: '1as-chiron'` (or `data: ['01as']`), DE440 automatically overrides the loaded centuries and falls back seamlessly to the analytical series for dates outside them:
    ```js
    const eph = createEphemeraSync({ module: '1as-chiron', data: ['stars'] });
    loadDe440Sync(eph, { from: 1900, to: 2100 }); // 0.002" in 1900–2100, ~0.5" outside
    ```

## Century chunks

`{ from, to }` uses a **half-open range `[from, to)`** — `to` is exclusive:
- `{ from: 1900, to: 2100 }` loads `[1900, 2000]` (covers `1900-01-01` through `2099-12-31`).
- To include dates in the year `2100` itself, pass `{ from: 1900, to: 2101 }` or `{ centuries: [1900, 2000, 2100] }`.
- Omitting options loads all 12 files (`1550–2650`, 5.3 MB).

| Century key | File | Span | Raw size |
|---|---|---|---|
| `1550` | `data/de440-1550.bin` | 1550–1600 | 243 KB |
| `1600` .. `2500` (10 files) | `data/de440-YEAR.bin` | `YEAR`–`YEAR+100` | ~488 KB each (~473 KB brotli) |
| `2600` | `data/de440-2600.bin` | 2600–2650 | 243 KB |

All 12 files have continuous boundaries across century edges (`1900`, `2000`, `2100`, etc.) with no position jumps.

## API

```ts
import {
  CENTURIES,
  centuriesForRange,
  readDe440,
  readDe440Sync,
  loadDe440,
  loadDe440Sync,
} from '@astrologer/ephemera-de440';
```

- **`CENTURIES`** — frozen array `[1550, 1600, 1700, 1800, 1900, 2000, 2100, 2200, 2300, 2400, 2500, 2600]`.
- **`centuriesForRange(fromYear = 1550, toYear = 2650)`** — returns the `De440Century[]` chunks overlapping `[fromYear, toYear)`.
- **`readDe440(century)`** — `Promise<Uint8Array>` for one century file (reads from disk in Node/Deno, `fetch()` in browsers).
- **`readDe440Sync(century)`** — synchronous `Uint8Array` (Node ≥ 20.16 / 22.3 or Deno).
- **`loadDe440(eph, { from?, to?, centuries? })`** — asynchronously reads and loads the selected chunks into `eph` via `eph.loadData(bytes)`; returns the loaded `De440Century[]`. Passing `centuries` overrides `from`/`to`.
- **`loadDe440Sync(eph, { from?, to?, centuries? })`** — synchronous equivalent of `loadDe440`.

## Browsers, bundlers, and older Node

- **Browsers & bundlers (Vite, Rollup, webpack, esbuild):** the package exports `./data/*`, so you can import individual binary files as asset URLs or serve them from your CDN and pass the bytes to `eph.loadData`:
  ```js
  import de440_2000 from '@astrologer/ephemera-de440/data/de440-2000.bin?url';

  const bytes = new Uint8Array(await (await fetch(de440_2000)).arrayBuffer());
  eph.loadData(bytes);
  ```
- **Node 18 – 20.15 (before `process.getBuiltinModule`):** use async `loadDe440(eph, ...)` (works on Node 18+), or load synchronously with `node:fs`:
  ```js
  import { readFileSync } from 'node:fs';
  import { createRequire } from 'node:module';

  const require = createRequire(import.meta.url);
  for (const y of [1900, 2000]) {
    eph.loadData(new Uint8Array(readFileSync(require.resolve(`@astrologer/ephemera-de440/data/de440-${y}.bin`))));
  }
  ```

## C, Python, Swift, and Kotlin

The exact same binary files live in [`data/de440/`](https://github.com/intellecat/ephemera/tree/main/data/de440) in the main repository and load directly with `eph_load_file()`, `ephemera.load_data()`, or `Ephemera.loadData()`.

## More

- Main repository & full guide: https://github.com/intellecat/ephemera
- Accuracy benchmarks: https://github.com/intellecat/ephemera/blob/main/docs/accuracy.md
- Binary format & regeneration: https://github.com/intellecat/ephemera/blob/main/docs/data.md

License: MIT. Built from public-domain NASA JPL DE440 data.
