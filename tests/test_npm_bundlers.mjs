// End-to-end client checks for staged npm packages; no runtime dependencies added.
// Usage: node tests/test_npm_bundlers.mjs build/npm build/npm-de440
import { execFileSync, spawn } from 'node:child_process';
import { cpSync, mkdtempSync, mkdirSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { createRequire } from 'node:module';
import assert from 'node:assert/strict';

const packages = process.argv.slice(2).map(p => resolve(p));
assert.equal(packages.length, 2, 'pass the two staged package directories');
const dir = mkdtempSync(join(tmpdir(), 'ephemera-bundlers-'));
const write = (path, content) => writeFileSync(join(dir, path), content);
const cmd = (name, args) => execFileSync(name, args, { cwd: dir, stdio: 'inherit' });
const bin = name => join(dir, 'node_modules/.bin', name);
const base = '/ephemera-test/';
// The page fetches exactly these distinct files, and no others: the four modules,
// eph-01as.bin and eph-stars.bin, and the 1900 and 2000 DE440 chunks (8); the
// esbuild page, one module and two chunks (3).  Bundlers emit every packaged
// file, so this checks that only the selected ones are fetched.
const FETCHED = 8, FETCHED_EXPLICIT = 3;
const html = entry => '<!doctype html><body>RUNNING<script type="module" src="' + entry + '"></script></body>';
let browser;
try {
  write('package.json', JSON.stringify({ private: true, type: 'module' }));
  cmd('npm', ['install', '--ignore-scripts', '--install-links', '--save-exact', ...packages,
    'vite@8.4.4', 'vite5@npm:vite@5.4.21', 'vite6@npm:vite@6.4.6', 'vite7@npm:vite@7.3.8', 'webpack@5.114.1', 'webpack-cli@7.3.3', 'esbuild@0.28.2', 'playwright@1.66.1']);
  const entry = `
import { Body, createEphemera } from '@astrologer/ephemera';
import { loadDe440 } from '@astrologer/ephemera-de440';
(async () => {
  try {
    for (const module of ['1as', '1as-chiron', 'core', 'lite']) {
      const e = await createEphemera({ module, data: module === 'core' || module === 'lite' ? ['01as'] : [] });
      if (!Number.isFinite(e.position(Body.Sun, e.julianDate(2026, 1, 1.5))?.longitude)) throw Error(module);
    }
    const e = await createEphemera({ module: 'core', data: ['stars'] });
    if (e.starFind('Regulus') < 0) throw Error('stars');
    const loaded = await loadDe440(e, { from: 1900, to: 2100 });
    if (String(loaded) !== '1900,2000') throw Error('century selection');
    for (const year of [1950, 2026]) {
      if (!Number.isFinite(e.position(Body.Moon, e.julianDate(year, 6, 21.5))?.longitude)) throw Error('Moon ' + year);
    }
    document.body.textContent = 'PASS';
  } catch (e) { document.body.textContent = 'FAIL: ' + e; }
})();
`;
  write('index.html', html('/main.js'));
  write('main.js', entry);
  mkdirSync(join(dir, 'native/npm'), { recursive: true });
  cpSync(packages[0], join(dir, 'native/npm/ephemera'), { recursive: true });
  cpSync(packages[1], join(dir, 'native/npm/ephemera-de440'), { recursive: true });
  write('native/index.html', html('./main.js'));
  write('native/main.js', entry
    .replace("'@astrologer/ephemera'", "'./npm/ephemera/index.mjs'")
    .replace("'@astrologer/ephemera-de440'", "'./npm/ephemera-de440/index.mjs'"));
  cmd(bin('vite'), ['build', '--base', base]);
  write('legacy-vite.config.mjs', "export default { optimizeDeps: { exclude: ['@astrologer/ephemera', '@astrologer/ephemera-de440'] } };");
  const legacyVite = version => join(dir, 'node_modules', 'vite' + version, 'bin/vite.js');
  for (const v of [5, 6, 7])
    cmd(process.execPath, [legacyVite(v), 'build', '--base', base, '--outDir', 'dist-vite' + v]);
  write('webpack.config.cjs', `module.exports={mode:'production',entry:'./main.js',
    output:{path:require('path').resolve(__dirname,'dist-webpack'),filename:'main.js',publicPath:'${base}'},target:'web'};`);
  cmd(bin('webpack'), ['--config', 'webpack.config.cjs']);
  write('dist-webpack/index.html', html(base + 'main.js'));
  // esbuild does not collect new URL assets itself. Validate its explicit asset/bytes API.
  write('explicit.js', `
import { Body, fromWasm } from '@astrologer/ephemera';
import wasm from '@astrologer/ephemera/wasm/ephemeris.wasm';
import d1900 from '@astrologer/ephemera-de440/data/de440-1900.bin';
import d2000 from '@astrologer/ephemera-de440/data/de440-2000.bin';
(async () => {
  try {
    const bytes = async url => new Uint8Array(await (await fetch(url)).arrayBuffer());
    const e = await fromWasm(await bytes(wasm));
    for (const url of [d1900,d2000]) if (!e.loadData(await bytes(url))) throw Error('data');
    for (const year of [1950,2026]) if (!Number.isFinite(e.position(Body.Moon,e.julianDate(year,6,21.5))?.longitude)) throw Error('Moon');
    document.body.textContent='PASS';
  } catch(e) { document.body.textContent='FAIL: '+e; }
})();
`);
  cmd(bin('esbuild'), ['explicit.js','--bundle','--format=esm','--loader:.wasm=file','--loader:.bin=file','--outdir=dist-esbuild','--public-path='+base]);
  write('dist-esbuild/index.html', html(base + 'explicit.js'));

  const require = createRequire(join(dir, 'package.json'));
  const { chromium } = require('playwright');
  const executablePath = process.env.EPHEMERA_CHROMIUM;
  if (!executablePath) cmd(bin('playwright'), ['install', 'chromium', '--only-shell']);
  browser = await chromium.launch({ ...(executablePath ? { executablePath } : {}) });
  for (const [name, args, cli] of [
    ['native ESM', ['preview','--outDir','native']],
    ['Vite dev', ['--force']],
    ['Vite production', ['preview']],
    ...[5,6,7].flatMap(v => [
      ['Vite ' + v + ' dev (exclude)', ['--force','--config','legacy-vite.config.mjs'], legacyVite(v)],
      ['Vite ' + v + ' production', ['preview','--outDir','dist-vite' + v], legacyVite(v)]
    ]),
    ['Webpack production', ['preview','--outDir','dist-webpack']],
    ['esbuild explicit assets', ['preview','--outDir','dist-esbuild']]
  ]) {
    const expected = name.startsWith('esbuild') ? FETCHED_EXPLICIT : FETCHED;
    const server = spawn(cli ? process.execPath : bin('vite'), [...(cli ? [cli] : []), ...args, '--base', base, '--host','127.0.0.1','--port','4179','--strictPort'], { cwd: dir, stdio: 'ignore' });
    try {
      const url = 'http://127.0.0.1:4179' + base;
      let ready = false;
      for (let i=0; i<100; i++) {
        try { if ((await fetch(url)).ok) { ready=true; break; } } catch {}
        await new Promise(r => setTimeout(r, 100));
      }
      assert(ready, name + ': dev/preview server failed');
      const page = await browser.newPage();
      const assets = new Map(); // URL without query -> status
      page.on('response', response => {
        const url = response.url().split('?')[0];
        if (/\.(wasm|bin)$/.test(url)) assets.set(url, response.status());
      });
      try {
        await page.goto(url);
        await page.waitForFunction(() => /^(PASS|FAIL)/.test(document.body.textContent), {}, { timeout: 30000 });
        assert.equal(await page.locator('body').innerText(), 'PASS', name);
        assert([...assets.values()].every(s => s === 200), name + ': failed asset requests');
        assert.equal(assets.size, expected, name + ': fetched ' + [...assets.keys()].join(', '));
        console.log(name + ': PASS');
      } finally { await page.close(); }
    } finally {
      if (server.exitCode === null) {
        const exited = new Promise(r => server.once('exit', r));
        server.kill();
        await exited;
      }
    }
  }
} finally {
  await browser?.close();
  rmSync(dir, { recursive: true, force: true });
}
