// Builds the website into dist/: the homepage (home/), this branch's pages
// (pages/*.md) and the library's documentation (docs/*.md on main), llms.txt,
// sitemap.xml and robots.txt.  EPHEMERA is a checkout of main (default: main/).
//   npm ci && npm run build && npm run check
import { cpSync, existsSync, mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { Marked } from 'marked';

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = resolve(process.env.EPHEMERA ?? join(HERE, 'main'));
const OUT = join(HERE, 'dist');
const { llmsTxt } = await import(pathToFileURL(join(ROOT, 'tools/llms.mjs')));
const SITE = 'https://ephemera.astrologer.com.br';
const REPO = 'https://github.com/intellecat/ephemera';
const read = (p) => readFileSync(join(ROOT, p), 'utf8');
// A page of this branch, or one of the library's docs.
const own = (slug) => existsSync(join(HERE, 'pages', slug + '.md'));
const source = (slug) => (own(slug) ? readFileSync(join(HERE, 'pages', slug + '.md'), 'utf8') : read(`docs/${slug}.md`))
  .replace(/^\[README\]\(\.\.\/README\.md\).*\n+/m, '');

// The docs, in sidebar order.  title and description are what search
// engines show; keep them under about 60 and 155 characters.
const PAGES = [
  { slug: 'getting-started', nav: 'Getting started', title: 'Getting started: compute a birth chart in five languages',
    description: 'Install Ephemera and calculate planets, houses and eclipses in JavaScript, Python, Swift, Kotlin or C. MIT-licensed, with planetary data built in.' },
  { slug: 'from-swiss-ephemeris', nav: 'Coming from Swiss Ephemeris', title: 'Migrate from Swiss Ephemeris (swisseph, sweph, pyswisseph)',
    description: 'An MIT-licensed Swiss Ephemeris alternative: every swe_ function, flag, planet, house system and ayanamsa mapped to Ephemera, with the same chart in both.' },
  { slug: 'recipes', nav: 'Recipes', title: 'Recipes: birth chart, transits, eclipses, sunrise',
    description: 'Copy-ready programs in JavaScript, Python, Swift, Kotlin and C: birth and sidereal charts, transits, returns, eclipses, sunrise, twilight and retrogrades.' },
  { slug: 'guide', nav: 'Guide', title: 'Guide: positions, houses, ayanamsas, eclipses, stars',
    description: 'How to use every Ephemera feature: positions, 22 house systems, 42 ayanamsas, eclipses, occultations, returns, rise and set, fixed stars and minor planets.' },
  { slug: 'data', nav: 'Data files', title: 'Ephemeris data files: JPL DE440 and DE441 downloads',
    description: 'Compact JPL DE440 and DE441 ephemeris files for 13,000 BC to AD 17,000: which file covers which dates, download addresses and how to load them.' },
  { slug: 'accuracy', nav: 'Accuracy', title: 'Accuracy against JPL DE440, NASA and Swiss Ephemeris',
    description: 'What each Ephemera feature is checked against, with the measured errors: planets within 0.005 arcseconds of JPL DE440, and a comparison with Swiss Ephemeris.' },
  { slug: 'methods', nav: 'Methods', title: 'Methods and data sources',
    description: 'The theories, constants and public data behind Ephemera: JPL DE440 and DE441, VSOP87D, ELP2000-82B, IAU 2006 precession and IAU 2000 nutation.' },
];

const esc = (s) => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
// GitHub's heading anchors, so that links work the same in both places.
const slugify = (s) => s.trim().toLowerCase().replace(/<[^>]+>|[`*]/g, '').replace(/[^\p{L}\p{N}\s_-]/gu, '').replace(/\s/g, '-');

function href(target) {
  if (/^(https?:|mailto:|#)/.test(target)) return target.startsWith(SITE) ? target.slice(SITE.length) || '/' : target;
  const [path, hash] = target.split('#');
  const h = hash ? '#' + hash : '';
  const page = PAGES.find((p) => path === p.slug + '.md');
  if (page) return `/docs/${page.slug}/${h}`;
  return `${REPO}/${path.endsWith('/') || !/\.\w+$/.test(path) ? 'tree' : 'blob'}/main/${join('docs', path)}${h}`;
}

function render(md) {
  const toc = [], seen = {};
  const marked = new Marked({ gfm: true, renderer: {
    heading({ tokens, depth }) {
      const html = this.parser.parseInline(tokens);
      const text = html.replace(/<[^>]+>/g, '').replace(/&amp;/g, '&').replace(/&quot;/g, '"').replace(/&#39;/g, "'").replace(/&lt;/g, '<').replace(/&gt;/g, '>');
      let id = slugify(text);
      if (seen[id] !== undefined) id += '-' + ++seen[id]; else seen[id] = 0;
      if (depth === 1) return `<h1>${html}</h1>\n`;
      if (depth === 2) toc.push({ id, html });
      return `<h${depth} id="${id}"><a class="anchor" href="#${id}">${html}</a></h${depth}>\n`;
    },
    link({ href: to, tokens }) { return `<a href="${esc(href(to))}">${this.parser.parseInline(tokens)}</a>`; },
    code({ text, lang }) { return `<pre tabindex="0"><code${lang ? ` class="language-${esc(lang)}"` : ''}>${esc(text)}</code></pre>\n`; },
    table(token) {
      const cell = (c, tag) => `<${tag}${c.align ? ` style="text-align:${c.align}"` : ''}>${this.parser.parseInline(c.tokens)}</${tag}>`;
      return `<div class="table"><table><thead><tr>${token.header.map((c) => cell(c, 'th')).join('')}</tr></thead><tbody>${
        token.rows.map((r) => `<tr>${r.map((c) => cell(c, 'td')).join('')}</tr>`).join('\n')}</tbody></table></div>\n`;
    },
  } });
  return { html: marked.parse(md), toc };
}

const home = readFileSync(join(HERE, 'home/index.html'), 'utf8');
const brand = home.match(/<a class="brand"[\s\S]*?<\/a>/)[0].replace('href="#"', 'href="/"');
const themeButton = home.match(/<button id="theme-toggle"[\s\S]*?<\/button>/)[0];
const github = home.match(/<a class="nav-pill"[\s\S]*?<\/a>/)[0];
const FONTS = home.match(/<link rel="preconnect"[\s\S]*?rel="stylesheet">/)[0];

function page({ path, title, description, body, jsonLd }) {
  const url = SITE + path;
  return `<!doctype html>
<html lang="en" data-theme="dark">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${esc(title)}</title>
<meta name="description" content="${esc(description)}">
<link rel="canonical" href="${url}">
<link rel="icon" type="image/png" sizes="32x32" href="/favicon-32.png">
<link rel="apple-touch-icon" href="/apple-touch-icon.png">
<meta property="og:type" content="article">
<meta property="og:site_name" content="Ephemera">
<meta property="og:url" content="${url}">
<meta property="og:title" content="${esc(title)}">
<meta property="og:description" content="${esc(description)}">
<meta property="og:image" content="${SITE}/social-preview.png">
<meta name="twitter:card" content="summary_large_image">
${FONTS}
<link rel="stylesheet" href="/style.css">
<link rel="stylesheet" href="/docs.css">
${jsonLd ? `<script type="application/ld+json">${JSON.stringify(jsonLd).replace(/</g, '\\u003c')}</script>` : ''}
<script>try{document.documentElement.dataset.theme=localStorage.theme||'dark'}catch{}</script>
</head>
<body>
<header class="nav"><div class="container nav-inner">${brand}
<nav class="nav-links" aria-label="Primary"><a href="/docs/getting-started/">Docs</a><a href="/docs/from-swiss-ephemeris/">From Swiss Ephemeris</a><a href="/#explorer">Explorer</a></nav>
<div class="nav-actions">${themeButton}${github}</div></div></header>
${body}
<footer class="footer"><div class="container footer-inner"><div><strong>Ephemera</strong> · MIT License</div>
<div class="footer-links"><a href="/">Home</a><a href="/llms.txt">llms.txt</a><a href="${REPO}/blob/main/STABILITY.md">Stability</a><a href="${REPO}/blob/main/CHANGELOG.md">Changelog</a></div></div></footer>
<script src="/docs.js" defer></script>
</body>
</html>
`;
}

rmSync(OUT, { recursive: true, force: true });
mkdirSync(OUT, { recursive: true });
cpSync(join(HERE, 'home'), OUT, { recursive: true });
for (const f of ['docs.css', 'docs.js']) cpSync(join(HERE, f), join(OUT, f));
writeFileSync(join(OUT, '.nojekyll'), '');

// The homepage runs the published library.
const lib = join(HERE, 'node_modules/@astrologer/ephemera');
for (const f of ['index.mjs', 'ephemeris.mjs', 'wasm/ephemeris-1as-chiron.wasm', 'data/eph-stars.bin'])
  cpSync(join(lib, f), join(OUT, 'ephemera', f));

const nav = (slug) => `<nav class="side" aria-label="Documentation">${PAGES.map((p) =>
  `<a href="/docs/${p.slug}/"${p.slug === slug ? ' aria-current="page"' : ''}>${p.nav}</a>`).join('')}</nav>`;

for (const [i, p] of PAGES.entries()) {
  const { html, toc } = render(source(p.slug));
  const path = `/docs/${p.slug}/`;
  const next = PAGES[i + 1];
  const body = `<div class="container docs">${nav(p.slug)}
<main class="prose"><details class="toc"><summary>On this page</summary>${toc.map((t) => `<a href="#${t.id}">${t.html.replace(/<\/?a[^>]*>/g, '')}</a>`).join('')}</details>
${html}
<p class="page-foot"><a href="${REPO}/edit/${own(p.slug) ? 'site/pages' : 'main/docs'}/${p.slug}.md">Edit this page</a>${next ? `<a href="/docs/${next.slug}/">Next: ${next.nav} →</a>` : ''}</p>
</main></div>`;
  mkdirSync(join(OUT, path), { recursive: true });
  writeFileSync(join(OUT, path, 'index.html'), page({ path, title: `${p.title} | Ephemera`, description: p.description, body, jsonLd: {
    '@context': 'https://schema.org', '@graph': [
      { '@type': 'TechArticle', headline: p.title, description: p.description, url: SITE + path, inLanguage: 'en', isPartOf: { '@type': 'WebSite', name: 'Ephemera', url: SITE + '/' } },
      { '@type': 'BreadcrumbList', itemListElement: [['Ephemera', '/'], [p.nav, path]].map(([name, to], n) => ({ '@type': 'ListItem', position: n + 1, name, item: SITE + to })) },
    ] } }));
}
// /docs/ itself goes to the first page.
writeFileSync(join(OUT, 'docs/index.html'), `<!doctype html><meta charset="utf-8"><title>Ephemera docs</title><link rel="canonical" href="${SITE}/docs/getting-started/"><meta http-equiv="refresh" content="0; url=/docs/getting-started/"><a href="/docs/getting-started/">Ephemera docs</a>\n`);
writeFileSync(join(OUT, '404.html'), page({ path: '/404.html', title: 'Page not found | Ephemera', description: 'This page does not exist.',
  body: `<div class="container docs">${nav()}<main class="prose"><h1>Page not found</h1><p>This page does not exist. The documentation starts at <a href="/docs/getting-started/">Getting started</a>.</p></main></div>` }).replace(/<link rel="canonical".*\n/, '<meta name="robots" content="noindex">\n'));

const llms = llmsTxt(), dts = read('bindings/js/index.d.ts');
writeFileSync(join(OUT, 'llms.txt'), llms);
writeFileSync(join(OUT, 'llms-full.txt'), [llms, ...PAGES.map((p) => source(p.slug)),
  '# TypeScript declarations\n\n```ts\n' + dts + '```\n'].join('\n\n---\n\n'));

const urls = ['/', ...PAGES.map((p) => `/docs/${p.slug}/`)];
writeFileSync(join(OUT, 'sitemap.xml'), `<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n${
  urls.map((u) => `  <url><loc>${SITE}${u}</loc></url>`).join('\n')}\n</urlset>\n`);
writeFileSync(join(OUT, 'robots.txt'), `User-agent: *\nAllow: /\n\nSitemap: ${SITE}/sitemap.xml\n`);
console.log(`Built ${urls.length} pages and llms.txt in ${OUT}`);
