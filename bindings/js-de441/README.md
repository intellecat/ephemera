<p align="center"><img alt="Ephemera" src="https://raw.githubusercontent.com/intellecat/ephemera/main/assets/logo/lockup-horizontal-light.svg" width="420"></p>

# @astrologer/ephemera-de441

**NASA JPL DE441** tables for **3000 BC – AD 3000** for [`@astrologer/ephemera`](https://www.npmjs.com/package/@astrologer/ephemera) 1.1 or later: the Sun, Moon, planets and Pluto for dates outside the 1550–2650 range of [`@astrologer/ephemera-de440`](https://www.npmjs.com/package/@astrologer/ephemera-de440). MIT licensed, zero dependencies.

- **Accurate:** within 0.002″ of DE441, as the DE440 tables are of DE440.
- **Six files, 17.7 MB:** 3.6 MB per millennium (`-3000`, `-2000`, `-1000`, `0`), plus 1000–1550 (2.0 MB) and 2650–3000 (1.2 MB). Load only the ones you need.
- **Fast:** Chebyshev polynomials, like the DE440 tables.

## Install

```sh
npm install @astrologer/ephemera @astrologer/ephemera-de441
```

## Quick start

Years are **astronomical**: `0` is 1 BC, `-500` is 501 BC.

```js
import { createEphemera, Body } from '@astrologer/ephemera';
import { loadDe441 } from '@astrologer/ephemera-de441';

const eph = await createEphemera({ module: 'core' });
await loadDe441(eph, { from: -800, to: -300 });   // loads -1000..0 (3.6 MB)

const jd = eph.julianDate(-584, 5, 28);           // Thales' eclipse, 585 BC
const moon = eph.position(Body.Moon, jd);
```

Synchronously (Node ≥ 20.16 / 22.3, Deno):

```js
import { createEphemeraSync } from '@astrologer/ephemera';
import { loadDe441Sync } from '@astrologer/ephemera-de441';

const eph = createEphemeraSync({ module: 'core' });
loadDe441Sync(eph, { from: -800, to: -300 });
```

### With DE440 for 1550–2650

This package has no files inside 1550–2650. Load `@astrologer/ephemera-de440`
for that range (0.002″), or rely on the core's built-in series (0.5″):

```js
import { createEphemera } from '@astrologer/ephemera';
import { loadDe440 } from '@astrologer/ephemera-de440';
import { loadDe441 } from '@astrologer/ephemera-de441';

const eph = await createEphemera();
await loadDe441(eph);   // 3000 BC – 1550 and 2650 – AD 3000
await loadDe440(eph);   // 1550 – 2650
```

The files meet exactly at 1550-01-01 and 2650-01-01 (TT). At 1550 the Moon
steps by 0.34″: DE440 and DE441 themselves differ by that much there (DE441
leaves out the lunar core–mantle damping, so its Moon slowly drifts from
DE440's away from the present). Every other body steps by less than 0.07″.

## What else limits accuracy in the past

- **ΔT.** Times in UT need ΔT, which is known to seconds only back to about
  1600. Before about 500 BC it is uncertain by minutes, which moves the Moon
  by arcminutes and the Ascendant by about a degree in UT-based results.
  Positions for a TT date are not affected.
- **Asteroids and stars.** The asteroids cover 1900–2100 (Chiron 1600–2500).
  Star proper motions are linear, which is fine for a few thousand years.

## Full span: 13,000 BC – AD 17,000

The same tables for DE441's whole span (30 files, 107 MB) are attached to the
[GitHub release](https://github.com/intellecat/ephemera/releases). Load any
of them with `eph.loadData(bytes)`, in any binding. They are named after
their start year: `de441-m13000.bin` starts in 13,001 BC, `de441-16000.bin`
in AD 16,000. Web pages cannot fetch them from GitHub: host a copy, or use a
CDN for the files of this package. Addresses and examples:
[getting the files](https://github.com/intellecat/ephemera/blob/main/docs/data.md#getting-the-files).

## API

```ts
MILLENNIA: readonly (-3000 | -2000 | -1000 | 0 | 1000 | 2650)[]
millenniaForRange(fromYear?, toYear?): De441Start[]   // files covering [from, to)
loadDe441(eph, { from?, to?, millennia? }): Promise<De441Start[]>
loadDe441Sync(eph, { from?, to?, millennia? }): De441Start[]
readDe441(start): Promise<Uint8Array>
readDe441Sync(start): Uint8Array
```

`loadDe441` throws for a core older than 1.1, which cannot read these
tables (table format 5).

## Licence

MIT. The tables are derived from JPL DE441 (public domain), by
`tools/pack_ephemeris.py` in the [Ephemera repository](https://github.com/intellecat/ephemera).
