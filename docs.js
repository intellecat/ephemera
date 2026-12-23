// Theme toggle, copy buttons and language tabs for the documentation pages.
const root = document.documentElement;
document.getElementById('theme-toggle')?.addEventListener('click', () => {
  root.dataset.theme = root.dataset.theme === 'dark' ? 'light' : 'dark';
  try { localStorage.theme = root.dataset.theme; } catch { /* storage unavailable */ }
});
for (const pre of document.querySelectorAll('.prose pre')) {
  const b = document.createElement('button');
  b.type = 'button'; b.className = 'copy-mini'; b.textContent = 'Copy';
  b.addEventListener('click', async () => {
    await navigator.clipboard.writeText(pre.querySelector('code').textContent);
    b.textContent = 'Copied'; setTimeout(() => { b.textContent = 'Copy'; }, 1200);
  });
  const box = document.createElement('div');
  box.className = 'code'; pre.replaceWith(box); box.append(pre, b);
}

// "**Python**" followed by a code block, for several languages in a row,
// becomes a set of tabs.  The choice is kept for every set and page.
const LANGS = ['JavaScript', 'Python', 'Swift', 'Kotlin', 'C'];
const label = (el) => (el?.tagName === 'P' && el.firstChild?.nodeName === 'STRONG' && el.nextElementSibling?.classList.contains('code')
  && LANGS.includes(el.firstChild.textContent) ? el.firstChild.textContent : null);
const sets = [];
function choose(lang) {
  for (const set of sets) {
    const pick = set.some((t) => t.lang === lang) ? lang : set[0].lang;
    for (const t of set) {
      t.tab.setAttribute('aria-selected', t.lang === pick); t.tab.tabIndex = t.lang === pick ? 0 : -1; t.panel.hidden = t.lang !== pick;
    }
  }
}
for (const first of [...document.querySelectorAll('.prose > p')]) {
  if (!first.isConnected || !label(first)) continue;
  const items = [];
  for (let p = first; label(p);) { const code = p.nextElementSibling; items.push([p, code]); p = code.nextElementSibling; }
  if (items.length < 2) continue;
  const box = document.createElement('div'), bar = document.createElement('div');
  box.className = 'tabs'; bar.className = 'tab-bar'; bar.setAttribute('role', 'tablist'); bar.setAttribute('aria-label', 'Language');
  first.before(box); box.append(bar);
  sets.push(items.map(([p, code]) => {
    const lang = label(p), tab = document.createElement('button'), panel = document.createElement('div');
    tab.type = 'button'; tab.textContent = lang; tab.setAttribute('role', 'tab'); panel.setAttribute('role', 'tabpanel'); panel.setAttribute('aria-label', lang);
    const note = p.childNodes.length > 1; if (note) { p.firstChild.remove(); panel.append(p); } else p.remove();
    panel.append(code); bar.append(tab); box.append(panel);
    tab.addEventListener('click', () => {
      const top = box.getBoundingClientRect().top;
      choose(lang); try { localStorage.lang = lang; } catch { /* storage unavailable */ }
      scrollBy({ top: box.getBoundingClientRect().top - top, behavior: 'instant' });  // other sets changed height
    });
    tab.addEventListener('keydown', (e) => {
      const step = { ArrowRight: 1, ArrowLeft: -1 }[e.key]; if (!step) return;
      const all = [...bar.children], next = all[(all.indexOf(tab) + step + all.length) % all.length]; next.focus(); next.click();
    });
    return { lang, tab, panel };
  }));
}
let saved; try { saved = localStorage.lang; } catch { /* storage unavailable */ }
choose(saved);
