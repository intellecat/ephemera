// @astrologer/ephemera -- entry point.  Re-exports the wrapper and adds
// createEphemera(), which finds the packaged .wasm modules and data files
// next to this file (Node: read from disk; browsers and bundlers: fetched).
//
//   import { createEphemera, Body } from '@astrologer/ephemera';
//   const eph = await createEphemera();                      // 1" data built in
//   const eph = await createEphemera({ data: ['stars'] });   // + fixed stars
//   const eph = await createEphemera({ module: 'core', data: ['01as', 'chiron'] });

import { fromWasm, fromWasmSync } from './ephemeris.mjs';

export * from './ephemeris.mjs';

// Keep literal URLs visible to bundlers so each packaged asset is emitted.
// Resolve lazily: selecting one module only fetches that module.
const MODULES = {
  '1as': () => new URL('./wasm/ephemeris-1as.wasm', import.meta.url),
  '1as-chiron': () => new URL('./wasm/ephemeris-1as-chiron.wasm', import.meta.url),
  core: () => new URL('./wasm/ephemeris.wasm', import.meta.url),
  lite: () => new URL('./wasm/ephemeris-lite.wasm', import.meta.url),
};
const DATA = {
  '1as': () => new URL('./data/eph-1as.bin', import.meta.url),
  '01as': () => new URL('./data/eph-01as.bin', import.meta.url),
  chiron: () => new URL('./data/eph-chiron.bin', import.meta.url),
  '1as-chiron': () => new URL('./data/eph-1as-chiron.bin', import.meta.url),
  '01as-chiron': () => new URL('./data/eph-01as-chiron.bin', import.meta.url),
  asteroids: () => new URL('./data/eph-asteroids.bin', import.meta.url),
  stars: () => new URL('./data/eph-stars.bin', import.meta.url),
};
function moduleUrl(name) {
  if (!Object.hasOwn(MODULES, name)) throw new Error(`unknown module "${name}"`);
  return MODULES[name]();
}
function customDataUrl(name) {
  const relativePath = './data/eph-' + name + '.bin';
  const base = import.meta.url;
  return new URL(relativePath, base);
}
function dataUrl(name) {
  // Preserve custom package-local files in unbundled runtimes. Bundlers
  // can only emit the known assets above; pass custom data as raw bytes.
  return Object.hasOwn(DATA, name) ? DATA[name]() : customDataUrl(name);
}

async function readAsset(url) {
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

export async function createEphemera({ module = '1as', data = [] } = {}) {
  const url = moduleUrl(module);
  const eph = await fromWasm(await readAsset(url));
  for (const d of data) {
    const bytes = typeof d === 'string' ? await readAsset(dataUrl(d)) : d;
    if (!eph.loadData(bytes)) throw new Error(`cannot load data ${typeof d === 'string' ? d : ''}`);
  }
  return eph;
}

// Synchronous version of createEphemera for Node / server runtimes (reads the
// packaged .wasm and data files synchronously from disk).
export function createEphemeraSync({ module = '1as', data = [] } = {}) {
  const url = moduleUrl(module);
  let readFileSync;
  if (typeof process !== 'undefined' && typeof process.getBuiltinModule === 'function') {
    readFileSync = process.getBuiltinModule('node:fs').readFileSync;
  } else if (typeof globalThis.Deno?.readFileSync === 'function') {
    readFileSync = globalThis.Deno.readFileSync;
  } else {
    throw new Error('createEphemeraSync requires Node >= 20.16 / 22.3 or Deno (use fromWasmSync or createEphemera instead)');
  }
  const readSync = (url) => {
    if (url.protocol !== 'file:')
      throw new Error('createEphemeraSync requires a file: runtime (use createEphemera or fromWasmSync in browsers)');
    return new Uint8Array(readFileSync(url));
  };
  const eph = fromWasmSync(readSync(url));
  for (const d of data) {
    const bytes = typeof d === 'string' ? readSync(dataUrl(d)) : d;
    if (!eph.loadData(bytes)) throw new Error(`cannot load data ${typeof d === 'string' ? d : ''}`);
  }
  return eph;
}
