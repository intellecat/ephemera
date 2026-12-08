// Smoke test of the staged @astrologer/ephemera-de440 package.
// Usage: node tests/test_npm_de440.mjs <ephemera dir> <de440 dir>
import { pathToFileURL } from 'url';
import { join, resolve } from 'path';

const ephDir = resolve(process.argv[2]);
const deDir = resolve(process.argv[3]);
const { createEphemera, createEphemeraSync, Body } =
  await import(pathToFileURL(join(ephDir, 'index.mjs')).href);
const { CENTURIES, centuriesForRange, loadDe440, loadDe440Sync } =
  await import(pathToFileURL(join(deDir, 'index.mjs')).href);

let fails = 0;
const check = (ok, what) => { if (!ok) { console.log('FAIL:', what); fails++; } };

check(CENTURIES.length === 12, '12 century chunks');
check(centuriesForRange(1900, 2100).join(',') === '1900,2000', 'centuriesForRange(1900, 2100)');

const eph = await createEphemera({ module: 'core' });
const loaded = await loadDe440(eph, { from: 1900, to: 2100 });
check(loaded.length === 2, 'loaded 2 centuries async');
const jd = eph.julianDate(2026, 6, 21.5);
const m = eph.position(Body.Moon, jd);
const p = eph.position(Body.Pluto, jd);
check(m !== null && p !== null, 'Moon & Pluto from pure DE440 async');
check(eph.position(Body.Moon, eph.julianDate(1850, 1, 1.0)) === null, 'unloaded century returns null');

const ephSync = createEphemeraSync({ module: 'core' });
loadDe440Sync(ephSync, { centuries: [2000] });
const m2 = ephSync.position(Body.Moon, jd);
check(m2 !== null && Math.abs(m2.longitude - m.longitude) < 1e-12, 'loadDe440Sync matches async');

if (fails === 0) console.log('All npm-de440 package checks passed.');
process.exit(fails === 0 ? 0 : 1);
