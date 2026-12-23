// The JavaScript and Python code samples of the homepage (app.js on the
// gh-pages branch) run as written, with the packages built from this tree.
//   node site_samples.mjs APP_JS js|py WORKDIR INTERPRETER
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const [, , app, lang, dir, interpreter] = process.argv;
const src = readFileSync(app, 'utf8');
const from = src.indexOf('const CODE_TEMPLATES');
const templates = new Function(src.slice(from, src.indexOf('\n};', from) + 3) + ' return CODE_TEMPLATES;')();
let run = 0, failed = 0;
for (const [name, byLang] of Object.entries(templates)) {
  const file = join(dir, `site_${name}.${lang === 'js' ? 'mjs' : 'py'}`);
  writeFileSync(file, byLang[lang]);
  run++;
  try { execFileSync(interpreter, [file], { stdio: 'pipe', timeout: 120000 }); }
  catch (e) { failed++; console.log(`FAIL homepage sample "${name}" (${lang}):\n${e.stderr}`); }
}
if (run === 0 || failed) { console.log(`${failed} of ${run} homepage samples failed (${lang})`); process.exit(1); }
console.log(`All ${run} homepage samples run (${lang}).`);
