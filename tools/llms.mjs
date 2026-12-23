// llms.txt for AI coding agents: docs/llms.txt with the API filled in from the
// type declarations.  Published on the site and inside the npm and Python
// packages (node tools/llms.mjs > FILE); needs no npm packages.
import { readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const ROOT = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const read = (p) => readFileSync(join(ROOT, p), 'utf8');
const { HouseSystem, Ayanamsa } = await import(pathToFileURL(join(ROOT, 'bindings/js/ephemeris.mjs')));

export function llmsTxt() {
  const dts = read('bindings/js/index.d.ts');
  const from = dts.indexOf('interface Ephemeris');
  const methods = dts.slice(dts.indexOf('{', from) + 1, dts.indexOf('\n}', from)).replace(/\/\*\*[\s\S]*?\*\//g, '')
    .split(/;\n(?=\s*\w+\(|\s*$|\s*\n)/).map((m) => m.replace(/\/\/.*$/gm, '').replace(/\s+/g, ' ').trim().replace(/;$/, '')).filter((m) => /^\w+\(/.test(m));
  const text = read('docs/llms.txt').replace('@@API@@', '```ts\n' + methods.join(';\n') + ';\n```')
    .replace('@@HOUSES@@', Object.keys(HouseSystem).join(' ')).replace('@@AYANAMSAS@@', Object.keys(Ayanamsa).join(' '));
  if (methods.length < 60 || text.includes('@@')) throw new Error('llms.txt: cannot read the API');
  return text;
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) process.stdout.write(llmsTxt());
