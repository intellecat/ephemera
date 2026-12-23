// Theme toggle and copy buttons for the documentation pages.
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
