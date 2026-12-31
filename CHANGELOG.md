# Changelog

All notable changes to Ephemera are documented here.

## 1.4.0

All packages.  Additions only: existing results and the data files are unchanged.

### Added

- **UT versions of the TT-only functions**: `eph_station_ut`,
  `eph_node_crossing_ut`, `eph_heliocentric_ut`, `eph_heliocentric_crossing_ut`
  and the sidereal searches (`..._sidereal_ut`, `..._sidereal_custom_ut`).  In the
  bindings also `phenomena` and `orbit`: `stationUT` in JavaScript, `station_ut`
  in Python, `stationUt` in Kotlin, and `station(_:jdUT:)` in Swift.
- **What is loaded**: `eph_data_file_count`, `eph_data_file_info` and
  `eph_data_file_description` list the data files with their contents, dates and
  size; `dataFiles()` in the bindings (`data_files()` in Python).
- **Python: `download()`** fetches the DE440, DE441 and minor-planet files for the
  years asked, checks them (SHA-256), keeps them in a cache folder and loads them.

### Documentation

- Ayanamsas, nutation and obliquities take TT, but a UT date does as well: within
  0.0004″ from 1600 to 2150.

## 1.3.1 (npm and Python packages only)

The same code and data as 1.3.0; the C library, Swift and Kotlin stay at
1.3.0.  npm and PyPI show the README of the last release, so this one corrects
the pages: the core's size (58 KB), the DE440 tables' (5.5 MB), the DE441
tables' accuracy (0.002″), and the occultations in the feature lists.

## 1.3.0

All packages.  Additions only: existing results and the data files are unchanged.
The macOS Python wheels are now built on Linux.

### Added

- **Lunar occultations** of planets and named stars: the next one anywhere
  (`eph_occultation_next_ut`, `eph_star_occultation_next_ut`) or seen from a
  place, with the contacts (`eph_occultation_local_ut`,
  `eph_star_occultation_local_ut`).  In the bindings `occultation`,
  `occultationLocal`, `starOccultation`, `starOccultationLocal`.  Contacts
  agree with JPL DE440 within 0.06 s for a circular limb.

### Documentation

- [Recipes](docs/recipes.md): complete programs for everyday
  tasks (birth and sidereal charts, transits, eclipses, sunrise, retrogrades)
  in five languages; CI checks that they print the output shown.

### Tests

- The eclipse reference uses the Moon's distance in the observer's frame, and
  its tool reads the current ΔT table.  Contacts with the DE440 tables agree
  within 0.1 s; the 0.3 s documented before was for the full series.
  Eclipse results are unchanged.

## 1.2.2

All packages.  1.2.1 was a Python-only release; the DE440 and DE441 tables
are unchanged.

### Fixed

- **Sidereal searches remove the nutation** (`eph_longitude_crossing_sidereal`
  and `_custom`; `longitudeCrossing` with an `ayanamsa`), as Swiss Ephemeris
  does.  Ayanamsas are counted from the mean equinox, so the nutation left in
  made the sidereal zodiac wobble by up to 19″: sidereal solar returns and
  ingresses move by up to 8 minutes, lunar ones by up to 40 seconds, and slow
  planets by hours.  **For a return, compute the natal sidereal longitude the
  same way:** longitude − ayanamsa − nutation in longitude.  Heliocentric
  searches never had nutation and are unchanged.

### Documentation

- A site at https://ephemera.astrologer.com.br/docs/, with
  [Coming from Swiss Ephemeris](https://ephemera.astrologer.com.br/docs/from-swiss-ephemeris/) and
  [Getting started](docs/getting-started.md).  `llms.txt`, the API on one page
  for AI coding agents, also ships in the npm and Python packages.
- The sidereal longitude is the apparent longitude minus the
  ayanamsa **and the nutation in longitude** (up to 19″), as in Swiss
  Ephemeris.  The nutation was missing from the examples.

## 1.2.1 (Python package only)

The C library and the other packages stay at 1.2.0.

### Fixed

- **`house_angles()` raised a `TypeError`** in every 1.x release so far.

### Tests

- The JavaScript, Python, Swift and Kotlin bindings now make the same 339
  calls in CI and every returned field is compared (`tests/bindings`).  A
  public function without a test there fails CI, and the homepage's
  JavaScript and Python samples are run.

## 1.2.0

### Added

- **Eight house systems** (22 in all): Carter's poli-equatorial, Horizon
  (azimuthal), Krusinski–Pisa–Goelzer, APC (Knegt), Sripati, Pullen's
  sinusoidal delta and sinusoidal ratio, and Makransky's Sunshine.  Checked
  against an independent implementation of their published definitions
  (`tools/make_houses_reference.py`, 0.017″) and against Swiss Ephemeris
  (10⁻⁶° at all latitudes).  Sunshine needs a data file for the Sun and is
  undefined where the Sun does not rise or set (Porphyry, return code 1).
  New values in `eph_house_system` and in each binding's `HouseSystem`;
  the existing values are unchanged.

### Changed

- STABILITY.md: enums may gain cases in a minor release; in Swift and
  Kotlin, switch over them with a `default` (or `else`) branch.
- The WebAssembly core is 139 KB (56 KB brotli; the house systems add
  0.9 KB).
- `@astrologer/ephemera-de440` and `-de441` are 1.2.0 with unchanged
  tables.

## 1.1.0

Dates far from 2000.  Since 1.0.2 (details under the release candidates
below):

- **DE441 tables** for 13,000 BC – AD 17,000 at the precision of the DE440
  tables (0.002″): 107 MB in 30 files attached to the GitHub release, and
  3000 BC – AD 3000 on npm as `@astrologer/ephemera-de441` (17.7 MB).  With
  the DE440 tables, the whole span takes 112 MB (Swiss Ephemeris: 118 MB).
- **Long-term precession** (Vondrák et al. 2011) outside 1550–2650, **ΔT**
  from Stephenson, Morrison & Hohenkerk before 1620, sidereal time at TT,
  and nutation that holds far from 2000.
- **Eclipses** found over DE441's whole span, with NASA's saros numbers.
- **Uranian points** from James Neely's elements (Kronos was 36′ off).
- **Fixes:** the series no longer extrapolate their corrections outside
  1550–2650 (Uranus was 10° off ten years out); heliocentric positions use
  the tables; BC dates in Swift and Kotlin; Python `datetime` before 1582.

Inside 1550–2650 geometric positions are unchanged; apparent ones move
towards IAU 2000A nutation, by up to 0.0001″ near 2000 and 0.03″ at 2650.
The DE441 tables need this release (`loadDe441` refuses an older core).

### Changes since 1.1.0-rc.3

- **The DE441 tables are now as precise as the DE440 tables**: within
  0.002″ of DE441 (median 0.0002″) and 0.01″/day in speed, instead of
  0.1″.  To keep them small they are a new table format, 5, which stores
  the Moon in its rotating mean orbital plane and Mercury relative to a
  fitted Kepler ellipse.  The 30 files for 13,000 BC – AD 17,000 take
  107 MB (Swiss Ephemeris: 118 MB at the same precision); the npm package
  `@astrologer/ephemera-de441` holds 17.7 MB (was 13.9 MB).  Format 5 is read
  from this release on: `loadDe441` refuses an older core, and the package's
  peer range is `^1.1.0`.  The DE440 tables are unchanged.
- STABILITY.md: a 1.x library reads every data file published up to its
  own release (files published later may need a later 1.x).
- `@astrologer/ephemera-de440`'s peer range is `^0.6.0 || ^1.0.0` again.

### Fixed (since rc.3)

- **Nutation drifted far from 2000**: IAU 2000B's Delaunay arguments are
  linear in time, which put the nutation 1.4″ off at 3000 BC and 7.8″ at
  12,000 BC (against IAU 2000A).  The arguments now carry their full
  polynomials (IERS Conventions 2003): within 0.01″ of IAU 2000A over
  13,000 BC – AD 17,000; the change is below 0.0001″ near 2000, 0.014″ at
  1550 and 0.03″ at 2650.  Apparent
  positions, the true node, osculating Lilith and sidereal time far from
  2000 improve with it: the true node over 3000 BC – AD 1000 is within
  0.11″ of DE441 (was 1.4″), osculating Lilith within 1.2″ (median 0.19″;
  was 55″ with the 0.1″ tables).
- `tools/pack_ephemeris.py`: the speed check now bounds the jump of the
  derivative where segments meet.  A high-degree fit could match every
  sample and still swing at a segment's ends (the Moon's speed was up to
  0.018″/day off in format 4 at 0.002″).

### Notes (since rc.3)

- One of NASA's 496 lunar eclipses over 2000 BC – AD 2800 is penumbral here
  and partial in NASA's canon: 15 May 519 BC, where the Moon grazes the
  umbra (umbral magnitude −0.0002 against NASA's +0.0004).

## 1.1.0-rc.3

### Fixed

- **Eclipse searches were slower in rc.2** for dates where they run through
  many lunations: rc.2 located the true new or full moon of every lunation
  before screening it (5x slower on the hostile-input test).  Meeus'
  estimate now screens first, with a margin that grows with the distance
  from 2000 (as its error does, to 0.15 at 12,900 BC) up to the end of
  DE441; only the lunations it passes are refined.  The results are those
  of rc.2 (the same 71,212 solar and 72,121 lunar eclipses over
  13,000 BC – AD 17,000 as an unscreened search, all of NASA's canon for
  2000 BC – AD 2800), at rc.1's speed.
- **Heliocentric positions ignored the DE440 and DE441 tables**: they always
  came from the series, so outside 1550–2650 they were uncorrected (Uranus
  17° off at AD 1000) and Pluto had none.  A loaded table covering the date
  now gives them, like the geocentric positions (within 0.1" of DE441).
- **The series data outside 1550–2650** (`eph-1as`, `eph-01as`, `eph-full`
  and the npm default module): the DE440 corrections were extrapolated
  beyond their window, where their harmonics beat to many degrees (Uranus
  10° at 1540 and 34° at 2700, Saturn 22').  The planets' corrections now
  fade out over a century, leaving the series: Uranus within 3" at 1500 and
  20" at AD 1000.  This also removes a 0.76" step at 1550-01-01 and speed
  spikes at 1550 and 2650.  Inside 1550–2650 nothing changes.
- **Swift `julianDates(Date)` and Kotlin `julianDates(epochMillis)`** read
  the year without its era, so an instant in 585 BC became AD 585.  BC years
  are now astronomical (0 is 1 BC).
- **Python `utc_to_jd(datetime)`** before 15 October 1582 was 10 days late:
  a `datetime` is proleptic Gregorian, the library's calendar Julian before
  1582.  The datetime is now converted to the library's calendar.

## 1.1.0-rc.2

### Fixed

- **Eclipse searches far from 2000.**  The search screened each lunation
  with Meeus' estimate, whose time drifts from DE441 by hours away from
  2000 (a day at 12,000 BC) and whose gamma used only the linear terms of
  the mean arguments (0.24 off at 2000 BC).  Grazing eclipses before about
  500 BC were missed, and before about 6000 BC or after about AD 10,000 the
  search could fail.  The estimate now keeps Meeus' T² to T⁴ terms and is
  moved to the true new or full moon of the loaded data before screening.
  Checked against all 1,721 eclipses of NASA's Five Millennium Canon for
  2000 BC – AD 2800 (all found), and over 13,000 BC – AD 17,000 against an
  unscreened search (71,212 solar and 72,121 lunar eclipses, identical).
  Results over 1550–2650 move by at most 0.09 s.
- **Uranian points: James Neely's elements** (*Matrix* VII, 1980), fitted to
  Witte's and Sieggrün's ephemerides, replace P. Schlyter's 1994 fit.  Kronos
  was 0.6° (about 35′) behind Witte's printed positions and the other
  software that uses Neely's elements; now within 1′ of Witte's ephemeris.
  Hades' latitude had the wrong sign (Schlyter's node is the descending
  one).  The others move by up to 8′ (Cupido 8′, Hades 7′, Zeus 3.5′,
  Admetos and Vulkanus 2.5′, Apollon and Poseidon under 1′ over 1600–2600).
  Reported by Sidera.
- **Saros numbers before about 1900 BC** (and far in the future) were
  wrapped into 1–223 (210 for NASA's series −13); they now follow NASA's
  numbering, negative for the oldest series.  `saros_member` stays 0
  outside series 0–180.

## 1.1.0-rc.1

Groundwork for dates far outside 1550–2650 (the DE441 tables come next).

### Changed results

- **ΔT before 1620** now follows Stephenson, Morrison & Hohenkerk (2016):
  Morrison et al.'s splines (2021 update) from 720 BC and their long-term
  parabola before that, instead of Espenak & Meeus (2006).  UT-based results
  before 1620 move: by up to 60 s of ΔT over 1550–1620 (the Moon by up to
  36″), 1–3 minutes over AD 500–1550, and more further back (17 minutes at
  3000 BC).  From 1620 on ΔT is unchanged.
- **Sidereal time** evaluates its precession term, nutation and obliquity at
  TT (it used UT), as IAU 2006 specifies; houses use the obliquity at TT
  too.  Results move by ~0.0001″ today and up to 0.008″ where ΔT is large.

### Added

- **Long-term precession and obliquity** outside 1550–2650: Vondrák,
  Capitaine & Wallace (2011), valid for ±200,000 years, replaces the IAU 2006
  polynomials there (which drift by 12″ at 3000 BC and 0.4° at 13,000 BC),
  for the ecliptic of date, the obliquity and its rate, and the ayanamsas.
  The two are blended over the century beyond each end; inside 1550–2650
  every TT-based result is unchanged to the last digit.
- Up to 64 data files and 64 DE440-style tables can be loaded at once (was 32).
- `tests/test_long_term.cpp`: the frame, obliquity and general precession
  against ERFA (13,000 BC – AD 17,000), ΔT against Skyfield, and continuity
  through the blends.

- **DE441 tables** for 13,000 BC – AD 17,000 outside 1550–2650: one file per
  millennium at 0.1″ (within 0.09″ of DE441, median 0.005–0.023″).  The
  3000 BC – AD 3000 files are in `data/de441/` and on npm as
  `@astrologer/ephemera-de441` (`loadDe441`, 13.9 MB); all 30 files (83 MB)
  are attached to the GitHub release.  See [docs/data.md](docs/data.md).
- `@astrologer/ephemera-de440` 1.1.0-rc.1: the same tables, with a peer range
  that also accepts the 1.1 release candidates.
- `tools/pack_ephemeris.py`: `--prefix`, BC file names, kernels whose bodies
  come in several segments (DE441), one BLAS thread per worker (a century
  packs in about a minute, not 19), and each file written as it is done.

### Sizes

- The WebAssembly core is 131 KB (53 KB brotli); the coefficient tables
  add 1.8 KB brotli.

## 1.0.2

### Documentation

- Redesigned the `@astrologer/ephemera` npm README (`bindings/js/README.md`) with verified quick-start examples, side-by-side Swiss Ephemeris (`sweph`) comparison, feature recipes, API summary, collapsible body/house/ayanamsa reference, and bundler guide.
- Updated the root `README.md` with the live interactive demo link, pure-Chebyshev DE440 speed benchmark, and inline SwiftPM / JitPack install snippets.
- Updated package descriptions, `homepage` URLs (`https://ephemera.astrologer.com.br`), and search keywords for `@astrologer/ephemera`, `@astrologer/ephemera-de440`, and `pyephemera`.

## 1.0.1

### Fixed

- **Browser bundler compatibility (`@astrologer/ephemera`, `@astrologer/ephemera-de440`).**
  - Replaced dynamic `new URL(\`...\`, import.meta.url)` expressions with lazy maps of literal asset URLs so Vite 5–8 and Webpack 5 statically detect and emit `.wasm` and `.bin` assets (including subpath deployments) while still fetching only the selected module and data at runtime.
  - Replaced `await import('node:fs/promises')` with runtime `process.getBuiltinModule('node:fs')` / `Deno.readFile` lookups so Webpack 5 browser builds succeed without Node polyfills.
  - Added browser bundler documentation (Vite 5–8, Webpack 5, esbuild) and an end-to-end Playwright/Chromium bundler test suite (`tests/test_npm_bundlers.mjs`) in CI.

## 1.0.0

The first stable release.  From here the C API and ABI, the binding APIs and
the data-file format are stable for all of 1.x: see
[STABILITY.md](STABILITY.md) for what is guaranteed, including how numeric
results may change, and [SECURITY.md](SECURITY.md) for reporting problems.

Changes since 1.0.0-rc.1 (the breaking changes from 0.6, with a migration
table, are listed under 1.0.0-rc.1 below):

- Each result struct's size is pinned by a compile-time check wherever doubles
  are 8-byte aligned in structs, so a 1.x change that would alter it fails to
  build.
- `eph_calendar_date` accepts NULL for any output pointer.
- `@astrologer/ephemera-de440` is 1.0.0 like the other packages; its peer
  dependency is `@astrologer/ephemera ^0.6.0 || ^1.0.0`.

Checked on a copy of a live astrology site migrated from 0.6.0: one call
changed (`utToTt` without `year`), the production build passed, and 28,198
computed values matched 0.6.0 to 1e-7.

## 1.0.0-rc.2 (`@astrologer/ephemera-de440` only)

- Its peer dependency, `@astrologer/ephemera >= 0.6.0`, did not match
  prereleases, so `npm install` refused it beside `@astrologer/ephemera@1.0.0-rc.1`.
  It is now `^0.6.0 || ^1.0.0-0`.  The other packages stay at 1.0.0-rc.1.

## 1.0.0-rc.1

The first release candidate for 1.0.  From 1.0 the C API and ABI, the
binding APIs and the data-file format are stable for all of 1.x (see
STABILITY.md).  This release makes the breaking changes that 1.0 needs.

### Migrating from 0.6

| 0.6 | 1.0 |
| --- | --- |
| `eph_ut_to_tt(jd_ut, year)`, `eph_tt_to_ut(jd_tt, year)` | `eph_ut_to_tt(jd_ut)`, `eph_tt_to_ut(jd_tt)`: Delta-T at the date |
| `eph_position_ut`, `eph_position_apparent_ut`, `eph_position_topocentric_ut`, `eph_horizontal_ut`, `eph_star_horizontal_ut`, `eph_phenomena_ut`, `eph_orbit_ut`, `eph_star_position_apparent_ut` with `double year` | the same without `year` |
| `eph_solar_eclipse_where(jd, &lat, &lon)` / `eph_solar_eclipse_where_ex(jd, &lat, &lon, &km)` | `eph_solar_eclipse_where(jd, &lat, &lon, &km)` (`km` may be `NULL`) |
| `eph_solar_eclipse_local(jd, &obs, dir, &out)` / `eph_solar_eclipse_local_ex(jd, &obs, dir, flags, &out)` | `eph_solar_eclipse_local(jd, &obs, dir, flags, &out)` (`EPH_ECLIPSE_VISIBLE_ONLY` = 0 keeps the default) |
| `eph_load_compressed(path)` | `eph_load_file(path)` |
| `eph_unload_compressed()` | `eph_unload_data()` |
| `eph_compressed_available()` | removed |
| JS `utToTt(jd, year)`, `ttToUt(jd, year)` and the `year` option of `position`, `topocentric`, `horizontal`, `starHorizontal`, `starPosition` | the same without `year` (likewise in Python, Swift and Kotlin) |
| JS `load()`, `createEphemeris()` | `createEphemera()`, `fromWasm()` |

### Changed

- **Integer parameters.** Body, house system, ayanamsa, orbit method and
  rise-event parameters are `int` (the enums remain as named constants).
  Minor-planet ids from 1000 up were undefined behaviour as `eph_body`
  values; C++ callers no longer need a cast for `EPH_MINOR_BASE + i`.  Same
  calling convention: no ABI change for these.
- **Result structs end in `double reserved[8]`**, zero-filled, so 1.x can add
  fields without new functions: `eph_horizontal`, `eph_angles`,
  `eph_phenomena`, `eph_solar_eclipse`, `eph_local_eclipse_state`,
  `eph_local_solar_eclipse`, `eph_lunar_eclipse`, `eph_orbit`.  C callers
  must recompile.
- npm packages need Node 20.16 or later (Node 18 is past its end of life;
  the synchronous loaders need 20.16).  `@astrologer/ephemera-de440` is
  1.0.0-rc.1 too.

### Added

- `eph_version()`, `eph_version_number()` and the `EPH_VERSION_MAJOR`,
  `_MINOR`, `_PATCH`, `_STRING` and `_NUMBER` macros; `VERSION` and
  `eph.version()` in JS, `native_version()` in Python, `Ephemera.version` in
  Swift and `Ephemera.version()` in Kotlin.

## 0.6.2

### Fixed

- **A NaN date no longer crashes the native library.** A NaN year (from a NaN
  date passed to any UT function, or `eph_delta_t(NaN)`) fell through the
  Delta-T table's range checks and read far outside the table: a segmentation
  fault in Python, Swift, Kotlin and C (0.6.1 and earlier; WebAssembly returned
  NaN).  NaN in now gives NaN out.
- `eph_calendar_date` and `eph_split_longitude` handle NaN, infinite and
  out-of-range input (year 0, month 0, day NaN; sign/degrees/minutes 0,
  seconds NaN) instead of an undefined integer conversion.
- `eph_rise_set_ut` / `eph_star_rise_set_ut` return -1 (bad arguments) for a
  NaN latitude, longitude or date instead of 1 (no event); the bindings return
  `null` / `None` / `nil` as before.

### Documentation

- Twilight: pass `EPH_RISE_DISC_CENTER | EPH_RISE_NO_REFRACTION` with
  `horizon_alt` -6/-12/-18 deg (header, JS typings and all bindings).  The
  default flags (upper limb + refraction) give dawn 1.5-3 minutes early, more
  at high latitudes.
- `@astrologer/ephemera-de440` declares `@astrologer/ephemera >= 0.6.0` as a
  peer dependency (its tables need the 0.6 loader).

## 0.6.0

### Behavior change

- **Local solar eclipse search skips wholly below-horizon eclipses by default.**
  `eph_solar_eclipse_local` (and `solarEclipseLocal` / `solar_eclipse_local` across
  all bindings) now skips eclipses where the Sun's upper limb remains below the
  refracted horizon for the entire eclipse. Note that Ephemera uses the Sun's
  **upper limb** (matching standard sunrise/sunset), whereas Swiss Ephemeris uses
  the lower limb, so Ephemera returns brief horizon-grazing eclipses that Swiss
  Ephemeris skips. Pass `EPH_ECLIPSE_INCLUDE_BELOW_HORIZON` to
  `eph_solar_eclipse_local_ex` (or `includeBelowHorizon: true` /
  `include_below_horizon=True`) to restore the 0.5 behavior that also returns
  wholly below-horizon eclipses.
- **Strict horizon clipping for central phases & hidden maximum.** When a local
  solar eclipse's totality or annularity occurs entirely below the refracted
  horizon (for example São Paulo, 1980-08-10), `second_contact` and
  `third_contact` are reported as `0` and `type` is downgraded to
  `EPH_ECLIPSE_PARTIAL` if partial phases are visible. `maximum`, `magnitude`,
  `obscuration`, `altitude`, and `azimuth` still describe the geometric instant
  of greatest eclipse even when `max_visible == 0`; callers wanting the maximum
  *visible* magnitude/obscuration should evaluate `eph_solar_eclipse_how`
  (`solarEclipseHow` / `solarEclipseHowUT`) at `sunrise` or `sunset`.

### Added

- **Pure-Chebyshev DE440 tables (~6–10× faster).** Replaced the hybrid
  VSOP87/ELP + residual DE440 tables in `data/de440/` with pure Chebyshev
  polynomials fitted directly to JPL DE440 (~488 KB per century, 5.3 MB for
  1550–2650, `0.002″` accuracy, zero VSOP87/ELP evaluation). A full chart drops
  to ~25 µs in C, and 200,000 Moon positions run in ~0.42 s in Node WebAssembly
  (down from ~4.1 s).
- **New npm package `@astrologer/ephemera-de440`.** Ships all 12 pure-Chebyshev
  DE440 tables (1550–2650) with async and sync helpers (`loadDe440`,
  `loadDe440Sync`, `readDe440`, `readDe440Sync`, `centuriesForRange`).
- **Synchronous WebAssembly constructors.** `fromWasmSync(bytes)` and
  `createEphemeraSync({ module, data })` in `@astrologer/ephemera` for synchronous
  Node/Deno/bundler initialization without top-level `await`.
- **Atmospheric refraction, horizontal coordinates, and rise/set/transit.**
  - `eph_refraction` (Sæmundsson 1986 with smooth below-horizon taper)
  - `eph_equatorial_to_horizontal`, `eph_horizontal_ut`, `eph_horizontal_tt`,
    `eph_star_horizontal_ut` (azimuth clockwise from north, geometric altitude,
    and apparent refracted altitude)
  - `eph_rise_set_ut`, `eph_star_rise_set_ut` (rise, set, upper/lower meridian
    transit, upper/center/lower disc limb, optional twilight `horizon_alt`,
    optional refraction toggle)
- **Eclipse upgrades.**
  - `saros_member` (1-based member index within the Saros series, solar and lunar,
    verified across NASA's Five Millennium Canon)
  - `core_diameter_km` on `eph_solar_eclipse` and `eph_solar_eclipse_where_ex`
    (umbra/antumbra diameter perpendicular to the shadow axis, matching Swiss
    Ephemeris)
  - `azimuth`, `sunrise`, `sunset`, `partial_visible`, and `max_visible` on
    `eph_local_solar_eclipse` (`azimuth` also on `eph_local_eclipse_state`)
  - UT-in / UT-out eclipse wrappers (`eph_solar_eclipse_next_ut`,
    `eph_solar_eclipse_where_ut`, `eph_solar_eclipse_how_ut`,
    `eph_solar_eclipse_local_ut`, `eph_lunar_eclipse_next_ut`)
- **Frame conveniences.** `eph_true_obliquity` and
  `eph_ecliptic_to_equatorial_speed` (analytical RA/Dec daily motion including
  obliquity rate).
- Full API parity across C, JavaScript/TypeScript, Python (`pyephemera`), Swift,
  and Kotlin/Java.

## 0.5.1

### Fixed

- **Relativistic solar light deflection inside the Sun's disc.** Smoothly tapers
  the gravitational deflection inside the solar disc (`eph::deflect_sun`),
  preventing ~1.5″–22″ position jumps and speed spikes during superior
  conjunctions behind the Sun (e.g., Jupiter 1949-01-01, Mars 1919-05-09,
  Mercury 2079-05-08).
