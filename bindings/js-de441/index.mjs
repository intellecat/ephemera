// @astrologer/ephemera-de441 -- JPL DE441 millennium tables for 3000 BC -
// AD 3000 outside DE440's 1550-2650 (0.002" accuracy), for
// @astrologer/ephemera >= 1.1.0-rc.4 (format 5 tables, long-term precession).
//
// Years are astronomical: 0 is 1 BC, -500 is 501 BC.
//
//   import { createEphemera } from '@astrologer/ephemera';
//   import { loadDe441 } from '@astrologer/ephemera-de441';
//   const eph = await createEphemera({ module: 'core' });
//   await loadDe441(eph, { from: -800, to: -300 });  // loads -1000..0

/** Start years of the files: -3000 is 3001 BC to 2001 BC, ... */
export const MILLENNIA = Object.freeze([-3000, -2000, -1000, 0, 1000, 2650]);

function chunkEnd(startYear) {
  return startYear === 1000 ? 1550 : startYear === 2650 ? 3000 : startYear + 1000;
}

/** The files covering [fromYear, toYear); 1550-2650 is DE440's and has none. */
export function millenniaForRange(fromYear = -3000, toYear = 3000) {
  return MILLENNIA.filter((y) => chunkEnd(y) > fromYear && y < toYear);
}

// Literal asset URLs also work when development dependencies are prebundled.
const ASSETS = {
  [-3000]: () => new URL('./data/de441-m3000.bin', import.meta.url),
  [-2000]: () => new URL('./data/de441-m2000.bin', import.meta.url),
  [-1000]: () => new URL('./data/de441-m1000.bin', import.meta.url),
  0: () => new URL('./data/de441-0.bin', import.meta.url),
  1000: () => new URL('./data/de441-1000.bin', import.meta.url),
  2650: () => new URL('./data/de441-2650.bin', import.meta.url),
};

function assetUrl(start) {
  if (!MILLENNIA.includes(start)) throw new Error(`unknown DE441 file start year "${start}"`);
  return ASSETS[start]();
}

/* The tables are table format 5 (the Moon in its orbital plane, Mercury
 * minus a Kepler ellipse), read from @astrologer/ephemera 1.1.0-rc.4 on, and
 * they need its long-term precession. */
function checkCore(eph) {
  const v = typeof eph.version === 'function' ? eph.version() : '';
  const m = /^(\d+)\.(\d+)\.(\d+)(?:-rc\.(\d+))?/.exec(v);
  const key = m ? [Number(m[1]), Number(m[2]), Number(m[3]),
                   m[4] === undefined ? Infinity : Number(m[4])] : null;
  const min = [1, 1, 0, 4];
  let ok = !!key && !/-(?!rc\.)/.test(v);
  for (let i = 0; ok && i < 4; ++i) {
    if (key[i] !== min[i]) { ok = key[i] > min[i]; break; }
  }
  if (!ok)
    throw new Error(`@astrologer/ephemera-de441 needs @astrologer/ephemera >= 1.1.0-rc.4 (this core is ${v || 'unknown'})`);
}

export async function readDe441(start) {
  const url = assetUrl(start);
  if (url.protocol === 'file:') {
    // Resolve filesystem access at runtime, not as a browser-bundle dependency.
    if (typeof globalThis.Deno?.readFile === 'function')
      return new Uint8Array(await globalThis.Deno.readFile(url));
    const fs = globalThis.process?.getBuiltinModule?.('node:fs');
    if (fs) return new Uint8Array(await fs.promises.readFile(url));
    throw new Error('reading file URLs requires Node >= 20.16, Bun or Deno');
  }
  const response = await fetch(url);
  if (!response.ok) throw new Error(`cannot fetch ${url}: ${response.status}`);
  return new Uint8Array(await response.arrayBuffer());
}

export function readDe441Sync(start) {
  const url = assetUrl(start);
  if (url.protocol !== 'file:')
    throw new Error('readDe441Sync requires a file: runtime (use readDe441 in browsers)');
  let readFileSync;
  if (typeof process !== 'undefined' && typeof process.getBuiltinModule === 'function') {
    readFileSync = process.getBuiltinModule('node:fs').readFileSync;
  } else if (typeof globalThis.Deno?.readFileSync === 'function') {
    readFileSync = globalThis.Deno.readFileSync;
  } else {
    throw new Error('readDe441Sync requires Node >= 20.16 / 22.3 or Deno');
  }
  return new Uint8Array(readFileSync(url));
}

export async function loadDe441(eph, { from = -3000, to = 3000, millennia } = {}) {
  checkCore(eph);
  const list = millennia ?? millenniaForRange(from, to);
  const chunks = await Promise.all(list.map((y) => readDe441(y)));
  for (let i = 0; i < list.length; i++) {
    if (!eph.loadData(chunks[i]))
      throw new Error(`cannot load DE441 table from ${list[i]}`);
  }
  return list;
}

export function loadDe441Sync(eph, { from = -3000, to = 3000, millennia } = {}) {
  checkCore(eph);
  const list = millennia ?? millenniaForRange(from, to);
  for (const y of list) {
    if (!eph.loadData(readDe441Sync(y)))
      throw new Error(`cannot load DE441 table from ${y}`);
  }
  return list;
}
