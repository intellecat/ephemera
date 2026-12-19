// @astrologer/ephemera-de440 -- pure-Chebyshev JPL DE440 century tables
// (1550-2650, ~0.002" accuracy, zero VSOP87/ELP coefficients).
//
//   import { createEphemera } from '@astrologer/ephemera';
//   import { loadDe440 } from '@astrologer/ephemera-de440';
//   const eph = await createEphemera({ module: 'core' });
//   await loadDe440(eph, { from: 1900, to: 2100 });

export const CENTURIES = Object.freeze([
  1550, 1600, 1700, 1800, 1900, 2000, 2100, 2200, 2300, 2400, 2500, 2600,
]);

function chunkEnd(startYear) {
  return startYear === 1550 ? 1600 : startYear === 2600 ? 2650 : startYear + 100;
}

export function centuriesForRange(fromYear = 1550, toYear = 2650) {
  return CENTURIES.filter((y) => chunkEnd(y) > fromYear && y < toYear);
}

// Literal asset URLs also work when development dependencies are prebundled.
const ASSETS = {
  1550: () => new URL('./data/de440-1550.bin', import.meta.url),
  1600: () => new URL('./data/de440-1600.bin', import.meta.url),
  1700: () => new URL('./data/de440-1700.bin', import.meta.url),
  1800: () => new URL('./data/de440-1800.bin', import.meta.url),
  1900: () => new URL('./data/de440-1900.bin', import.meta.url),
  2000: () => new URL('./data/de440-2000.bin', import.meta.url),
  2100: () => new URL('./data/de440-2100.bin', import.meta.url),
  2200: () => new URL('./data/de440-2200.bin', import.meta.url),
  2300: () => new URL('./data/de440-2300.bin', import.meta.url),
  2400: () => new URL('./data/de440-2400.bin', import.meta.url),
  2500: () => new URL('./data/de440-2500.bin', import.meta.url),
  2600: () => new URL('./data/de440-2600.bin', import.meta.url),
};

function assetUrl(century) {
  if (!CENTURIES.includes(century)) throw new Error(`unknown DE440 century "${century}"`);
  return ASSETS[century]();
}

export async function readDe440(century) {
  const url = assetUrl(century);
  if (url.protocol === 'file:') {
    // Resolve filesystem access at runtime, not as a browser-bundle dependency.
    // Node >=20.16, Bun and Deno can read file URLs directly.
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

export function readDe440Sync(century) {
  const url = assetUrl(century);
  if (url.protocol !== 'file:')
    throw new Error('readDe440Sync requires a file: runtime (use readDe440 in browsers)');
  let readFileSync;
  if (typeof process !== 'undefined' && typeof process.getBuiltinModule === 'function') {
    readFileSync = process.getBuiltinModule('node:fs').readFileSync;
  } else if (typeof globalThis.Deno?.readFileSync === 'function') {
    readFileSync = globalThis.Deno.readFileSync;
  } else {
    throw new Error('readDe440Sync requires Node >= 20.16 / 22.3 or Deno');
  }
  return new Uint8Array(readFileSync(url));
}

export async function loadDe440(eph, { from = 1550, to = 2650, centuries } = {}) {
  const list = centuries ?? centuriesForRange(from, to);
  const chunks = await Promise.all(list.map((c) => readDe440(c)));
  for (let i = 0; i < list.length; i++) {
    if (!eph.loadData(chunks[i]))
      throw new Error(`cannot load DE440 table for ${list[i]}`);
  }
  return list;
}

export function loadDe440Sync(eph, { from = 1550, to = 2650, centuries } = {}) {
  const list = centuries ?? centuriesForRange(from, to);
  for (const c of list) {
    if (!eph.loadData(readDe440Sync(c)))
      throw new Error(`cannot load DE440 table for ${c}`);
  }
  return list;
}
