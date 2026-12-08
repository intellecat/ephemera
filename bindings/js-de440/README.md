# @astrologer/ephemera-de440

Pure-Chebyshev JPL DE440 century tables (`1550–2650`, ~`0.002″` accuracy, zero VSOP87/ELP coefficients) for [`@astrologer/ephemera`](https://www.npmjs.com/package/@astrologer/ephemera). MIT licensed.

Each full century (`1600..2500`) is ~500 KB (`1550–1600` and `2600–2650` are ~250 KB each; ~5.5 MB total for all 1,100 years).

## Usage

```js
import { createEphemera, Body } from '@astrologer/ephemera';
import { loadDe440 } from '@astrologer/ephemera-de440';

const eph = await createEphemera({ module: 'core' });
await loadDe440(eph, { from: 1900, to: 2100 }); // loads 1900 + 2000 (~1 MB)

const jd = eph.julianDate(2026, 6, 21.5);
console.log(eph.position(Body.Moon, jd));
```

Or synchronously in Node:

```js
import { createEphemeraSync, Body } from '@astrologer/ephemera';
import { loadDe440Sync } from '@astrologer/ephemera-de440';

const eph = createEphemeraSync({ module: 'core' });
loadDe440Sync(eph, { from: 1900, to: 2100 });
```
