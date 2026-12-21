// Test of the staged @astrologer/ephemera-de441 package: file selection, the
// core version check, and geometric longitudes against JPL DE441 rotated to
// the ecliptic of date with ERFA's long-term precession (Vondrak et al. 2011).
// Usage: node tests/test_npm_de441.mjs <ephemera dir> <de441 dir>
import { pathToFileURL } from 'url';
import { join, resolve } from 'path';

const ephDir = resolve(process.argv[2]);
const deDir = resolve(process.argv[3]);
const { createEphemera, createEphemeraSync, Body } =
  await import(pathToFileURL(join(ephDir, 'index.mjs')).href);
const { MILLENNIA, millenniaForRange, loadDe441, loadDe441Sync } =
  await import(pathToFileURL(join(deDir, 'index.mjs')).href);

let fails = 0;
const check = (ok, what) => { if (!ok) { console.log('FAIL:', what); fails++; } };

check(MILLENNIA.join(',') === '-3000,-2000,-1000,0,1000,2650', 'six files');
check(millenniaForRange(-800, -300).join(',') === '-1000', 'millenniaForRange(-800, -300)');
check(millenniaForRange(-500, 2026).join(',') === '-1000,0,1000', 'up to 1550 only');
check(millenniaForRange(1600, 2600).length === 0, 'none inside DE440');
check(millenniaForRange(2000, 2700).join(',') === '2650', 'after 2650');

// The tables need a core with the long-term precession (1.1).
const eph = await createEphemera({ module: 'core' });
const [major, minor] = eph.version().split('.').map(Number);
const modern = major > 1 || (major === 1 && minor >= 1);
let target = eph;
if (!modern) {
  let threw = false;
  try { await loadDe441(eph, { from: -500, to: -400 }); } catch { threw = true; }
  check(threw, `refuses core ${eph.version()}`);
  // Until this branch's core reports 1.1: the same core under a 1.1 label.
  target = { loadData: (b) => eph.loadData(b), version: () => '1.1.0' };
}
const loaded = await loadDe441(target);
check(loaded.length === 6, 'loads all six files by default');

// [jd TT, Moon, Mars, Pluto]: geometric longitude of date, degrees.
const ref = [
  [808013.0, 184.64847087, 108.94969942, 67.75699114],    // 2501 BC
  [1538633.75, 23.06051884, 51.06016664, 151.35969860],   // 501 BC
  [2159658.25, 88.18136170, 24.96533247, 118.85921786],   // AD 1200
  [2743878.5, 114.93589975, 157.11801665, 357.99848569],  // AD 2800
];
const tol = 0.1 / 3600;  // the tables' 0.1" target
for (const [jd, ...lons] of ref) {
  [Body.Moon, Body.Mars, Body.Pluto].forEach((b, i) => {
    const p = eph.positionTT(b, jd, { apparent: false });
    const d = p === null ? Infinity : Math.abs(((p.longitude - lons[i] + 540) % 360) - 180);
    check(d < tol, `body ${b} at JD ${jd}: ${(d * 3600).toFixed(4)}" off`);
  });
}
check(eph.positionTT(Body.Moon, 2451545.0) === null, 'nothing inside 1550-2650 from DE441 alone');

const ephSync = createEphemeraSync({ module: 'core' });
const syncTarget = modern ? ephSync : { loadData: (b) => ephSync.loadData(b), version: () => '1.1.0' };
check(loadDe441Sync(syncTarget, { millennia: [-1000] }).join(',') === '-1000', 'loadDe441Sync');
const a = eph.positionTT(Body.Moon, 1538633.75), b = ephSync.positionTT(Body.Moon, 1538633.75);
check(b !== null && Math.abs(a.longitude - b.longitude) < 1e-12, 'sync matches async');

if (fails === 0) console.log('All npm-de441 package checks passed.');
process.exit(fails === 0 ? 0 : 1);
