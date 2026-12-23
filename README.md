# The Ephemera website

Source of https://ephemera.astrologer.com.br.  This branch has the homepage
(`home/`), the pages that belong to the site only (`pages/`) and the build; the
rest of the documentation comes from `docs/` on `main`.

```sh
git worktree add main main        # or: export EPHEMERA=/path/to/a/checkout/of/main
npm ci && npm run build && npm run check
python3 -m http.server -d dist
```

`.github/workflows/site.yml` builds, checks and publishes it to `gh-pages` on a
push here; a change to the docs on `main` does the same.
