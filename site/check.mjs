// Checks the built site: links and anchors within it, titles, descriptions
// and canonical addresses.
import { existsSync, readdirSync, readFileSync, statSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const OUT = resolve(dirname(fileURLToPath(import.meta.url)), '../build/site');
const files = readdirSync(OUT, { recursive: true }).map(String).filter((f) => f.endsWith('.html'));
const ids = (f) => new Set([...readFileSync(f, 'utf8').matchAll(/\sid="([^"]+)"/g)].map((m) => m[1]));
const fails = [], seen = new Map();
let links = 0;
for (const f of files) {
  const html = readFileSync(join(OUT, f), 'utf8');
  const here = '/' + f.replace(/index\.html$/, '');
  for (const [, to] of html.matchAll(/\s(?:href|src)="([^"]+)"/g)) {
    const url = new URL(to.replace(/&amp;/g, '&'), 'https://ephemera.astrologer.com.br' + here);
    if (url.host !== 'ephemera.astrologer.com.br') continue;
    links++;
    let file = join(OUT, decodeURIComponent(url.pathname));
    if (existsSync(file) && statSync(file).isDirectory()) file = join(file, 'index.html');
    if (!existsSync(file)) fails.push(`${here}: broken link ${to}`);
    else if (url.hash && file.endsWith('.html') && url.hash !== '#' && !ids(file).has(decodeURIComponent(url.hash.slice(1)))) fails.push(`${here}: no anchor ${to}`);
  }
  if (f === '404.html' || f === join('docs', 'index.html')) continue;
  const title = html.match(/<title>(.*?)<\/title>/)?.[1] ?? '';
  const description = html.match(/<meta name="description" content="(.*?)"/)?.[1] ?? '';
  if (!html.includes(`<link rel="canonical" href="https://ephemera.astrologer.com.br${here}">`)) fails.push(`${here}: canonical address`);
  if (title.length < 20 || title.length > 75) fails.push(`${here}: title of ${title.length} characters`);
  if (description.length < 70 || description.length > 165) fails.push(`${here}: description of ${description.length} characters`);
  if ((html.match(/<h1[ >]/g) ?? []).length !== 1) fails.push(`${here}: needs exactly one h1`);
  for (const t of [title, description]) { if (seen.has(t)) fails.push(`${here}: same title or description as ${seen.get(t)}`); seen.set(t, here); }
}
for (const x of fails) console.log('FAIL', x);
if (fails.length) process.exit(1);
console.log(`${files.length} pages, ${links} internal links: all good.`);
