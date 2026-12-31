# Guide

[README](../README.md) · [Guide](guide.md) · [Accuracy](accuracy.md) · [Data files](data.md) · [Methods](methods.md)

How to build Ephemera and use each feature. Angles are radians, distances are AU, and time is Julian Date (TT or UT) in the C API; the JS wrapper uses degrees.

## Building

With CMake:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build            # run the DE440s validation
./build/ephcliapp 2026 1 1 12     # year month day [UT hours]
```

Or with the convenience Makefile:

```sh
make -j && make test
./build/ephcliapp 2000 1 1.5
```

Link against `libephemeris.a` and include `ephemeris/ephemeris.h`.  The
public API is plain C, so it can be used from C or C++.  The CLI loads
`data/eph-full.bin`, `data/eph-asteroids.bin` and the DE440 tables in
`data/de440/` from the current directory, or the files listed in
`$EPH_DATA` (`:`-separated).

The data files are generated from the coefficient tables in `data/` (see
[Coefficient provenance](data.md#coefficient-provenance-and-regeneration)):

```sh
make tools && make data     # or cmake -DEPHEMERIS_BUILD_TOOLS=ON
```

**Built-in data.**  To get a library that works without any data file,
compile one in; it is loaded (in place, without a copy) when the program
starts:

```sh
cmake -S . -B build-1as -DEPHEMERIS_EMBED_DATA=data/eph-1as.bin
make EMBED=data/eph-1as.bin BUILD=build-1as      # Makefile equivalent
```

Other files can still be loaded on top (e.g. the asteroids or the DE440
table), and `eph_load_embedded()` reloads the built-in data after
`eph_unload_data()`.

## WebAssembly

```sh
make wasm          # needs zig, or WASM_CXX="clang++ --target=wasm32-wasi --sysroot=..."
make wasm-test     # compares the modules with the native library (needs node)
```

builds modules that need **no imports** (no WASI, no Emscripten
runtime: `WebAssembly.instantiate(bytes, {})` is enough):

| Module                                 | Size   | brotli | Data built in               |
|----------------------------------------|--------|--------|-----------------------------|
| `build/wasm/ephemeris.wasm`            | 145 KB | 58 KB  | none: load a file           |
| `build/wasm/ephemeris-lite.wasm`       | 114 KB | 47 KB  | none; no eclipses, occultations or stars |
| `build/wasm/ephemeris-1as.wasm`        | 228 KB | 126 KB | `eph-1as.bin`               |
| `build/wasm/ephemeris-1as-chiron.wasm` | 254 KB | 152 KB | `eph-1as-chiron.bin`        |

They ship as the npm package **`@astrologer/ephemera`** (`bindings/js/`:
the wrapper `ephemeris.mjs`, `createEphemera()`, TypeScript types and a
demo page; angles in degrees):

```sh
make npm           # stages the package in build/npm (wasm modules, data files)
make npm-test      # smoke-tests it with node and shows the tarball size (1.2 MB)
```

```js
import { createEphemera, Body } from '@astrologer/ephemera';
const eph = await createEphemera();                            // 1" data built in
const jd = eph.julianDate(2026, 1, 1.5);            // UT
const moon = eph.position(Body.Moon, jd);           // { longitude, latitude, ..., longitudeSpeed }
const { asc, mc } = eph.ascMc(jd, -0.1278, 51.5074); // observer lon, lat (degrees)
```

The lite core leaves out eclipses and fixed stars: those functions stay
but return -1 (null in the wrapper).  Native builds do the same with
`make NO_ECLIPSES=1 NO_STARS=1` or CMake's `-DEPHEMERIS_ECLIPSES=OFF
-DEPHEMERIS_STARS=OFF`.

With the core module, pass data files: `createEphemera({ module: 'core', data:
['01as', 'stars'] })`, or raw bytes such as a DE440 table; any module can take
more data the same way (or with `eph.loadData(bytes)`).  For synchronous startup
in Node/Deno or with pre-fetched WebAssembly bytes, use
`createEphemeraSync({ module, data })` or `fromWasmSync(bytes)`.

### High-precision DE440 tables (`@astrologer/ephemera-de440`)

For JPL DE440 precision (within 0.005″, 6–10× faster than the analytical
series), install the companion data package **`@astrologer/ephemera-de440`**
(`bindings/js-de440/`), which ships all 12 pure-Chebyshev century files
(`1550–2650`, ~500 KB per full century, 5.5 MB total):

```sh
npm install @astrologer/ephemera @astrologer/ephemera-de440
```

```js
import { createEphemeraSync, Body } from '@astrologer/ephemera';
import { loadDe440Sync } from '@astrologer/ephemera-de440';

// Load only the centuries you need; `to` is exclusive (1900 + 2000 here).
// Add `module: '1as-chiron'` if you also want fallback outside 1900–2100.
const eph = createEphemeraSync({ module: 'core', data: ['asteroids', 'stars'] });
loadDe440Sync(eph, { from: 1900, to: 2100 });
const moon = eph.position(Body.Moon, eph.julianDate(2026, 6, 21.5));
```

Async callers (including browsers) use `await loadDe440(eph, { from, to })` or
`readDe440(century)`, and bundlers can import individual tables via the
`@astrologer/ephemera-de440/data/de440-YEAR.bin` subpath export.  C, Python,
Swift and Kotlin load the exact same binary files from `data/de440/`.  See
`bindings/js-de440/README.md` for the full API (`CENTURIES`,
`centuriesForRange`, `readDe440[Sync]`, `loadDe440[Sync]`).

## Python

The Python package **`pyephemera`** (`bindings/python/`) wraps the same
library through ctypes, with the 1" series and Chiron built in and the
other data files in the package.  Angles are degrees and the names follow
the JavaScript API in snake_case; calls that find nothing return `None`:

```sh
pip install pyephemera
make python-test   # or build it here: stages build/python, builds a wheel and tests it
```

```python
import ephemera as eph

jd = eph.julian_date(2026, 1, 1.5)                    # UT
moon = eph.position(eph.Body.MOON, jd)                # degrees, AU, per day
cusps = eph.houses(jd, -0.1278, 51.5074, eph.HouseSystem.PLACIDUS)
eph.load_package_data("stars", "asteroids")           # packaged data files
eph.load_data("data/de440/de440-2000.bin")            # or any file, by path or bytes
```

`utc_to_jd` also takes a `datetime` (an aware one is converted to UTC).
The loaded data is shared by the whole process.  Release wheels for Linux,
macOS and Windows are built by `.github/workflows/python.yml`.

## Swift and Kotlin

**Swift** (iOS, macOS, tvOS, watchOS, visionOS, Linux): the repository is a
Swift package (`Package.swift`; the API in `bindings/swift`).  Add
`https://github.com/intellecat/ephemera` in Xcode or `Package.swift`; the
C++ library compiles from `src/` and the 1" series with Chiron is bundled:

```swift
import Ephemera

let jd = Ephemera.julianDate(2026, 1, 1.5)
let moon = Ephemera.position(.moon, jdUT: jd)!
let cusps = Ephemera.houses(jdUT: jd, longitude: -0.1278, latitude: 51.5074, system: .placidus)
```

**Kotlin and Java** (Android 5.0+, and the desktop JVM): `bindings/kotlin` is
an Android library with JNI glue and the API in
`io.github.intellecat.ephemera`; `./gradlew assembleRelease` there builds the
AAR for arm64-v8a, armeabi-v7a, x86_64 and x86:

```kotlin
val jd = Ephemera.julianDate(2026, 1, 1.5)
val moon = Ephemera.position(Body.MOON, jd)!!
val cusps = Ephemera.houses(jd, -0.1278, 51.5074, HouseSystem.PLACIDUS)
```

Both follow the JavaScript API (degrees, nil/null when nothing is found);
`make swift-test` and `make kotlin-test` run their checks.

## Using the API

```c
#include "ephemeris/ephemeris.h"

eph_load_file("data/eph-1as.bin");               /* once, at start-up   */

double jd_ut = eph_julian_date(1992, 4, 12.0);   /* 1992-04-12 00:00 UT */

eph_position moon;
eph_position_apparent_ut(EPH_MOON, jd_ut, &moon);

printf("Moon ecliptic longitude: %.6f deg\n", moon.longitude * 180.0 / M_PI);
printf("Moon daily motion:       %.6f deg/day\n",
       moon.longitude_speed * 180.0 / M_PI);
```

In a browser, fetch the file and pass the bytes to
`eph_load_data(ptr, size)` (the buffer is copied).  Position functions
return -1 for a body whose data is not loaded; time, nutation, sidereal
time, Asc/MC and houses need no data.

`eph_position_tt` / `eph_position_apparent_tt` take Terrestrial Time
directly.  The `_ut` variants apply ΔT.  Every position carries its own
longitude/latitude/distance and their time derivatives (negative longitude
speed means retrograde).

For real equatorial coordinates (and their daily speeds):

```c
double ra, dec, ra_speed, dec_speed;
eph_ecliptic_to_equatorial(moon.longitude, moon.latitude, jd_tt, &ra, &dec);
eph_ecliptic_to_equatorial_speed(moon.longitude, moon.latitude,
                                 moon.longitude_speed, moon.latitude_speed,
                                 jd_tt, &ra, &dec, &ra_speed, &dec_speed);
double eps = eph_true_obliquity(jd_tt);  /* mean obliquity + nutation in obliquity */
```

Heliocentric coordinates are available for the planets and Pluto via
`eph_heliocentric_tt`.

For an observer at a specific location, apply diurnal parallax:

```c
eph_observer obs = { lon_rad, lat_rad, elevation_m };  /* east-positive */
eph_position p;
eph_position_topocentric_ut(EPH_MOON, jd_ut, &obs, &p);
```

Validated to ~0.3" vs Skyfield/DE440s (1987-2005).  Uses apparent
sidereal time.  The Moon's ~1 degree parallax is the dominant effect.  Refraction is not applied to topocentric ecliptic positions (it affects altitude,
not the ecliptic longitude used in charts).  For local sky coordinates, atmospheric
refraction and rise/set/transit times, use the horizon functions:

```c
eph_horizontal h;
eph_horizontal_ut(EPH_MOON, jd_ut, &obs, 0.0, 10.0, &h);
/* h.azimuth (clockwise from north), h.altitude (geometric), h.apparent_altitude */

double jd_rise;
int rc = eph_rise_set_ut(EPH_SUN, EPH_RISE, jd_ut, &obs, EPH_RISE_DISC_UPPER,
                         0.0, 0.0, 10.0, &jd_rise);
/* rc == 0: found; rc == 1: circumpolar / never rises; rc < 0: error.
 * Pass horizon_alt = -6*DEG_TO_RAD (with EPH_RISE_DISC_CENTER | EPH_RISE_NO_REFRACTION)
 * for civil twilight, or EPH_UPPER_TRANSIT / EPH_LOWER_TRANSIT for meridian crossings. */
```

`eph_refraction(true_alt, pressure_hpa, temp_c)` uses Sæmundsson's (1986) formula
with a smooth taper below −1.5° (`pressure_hpa = 0` defaults to 1013.25 hPa).
For limb rise/set (`EPH_RISE_DISC_UPPER` / `EPH_RISE_DISC_LOWER`), refraction is
evaluated at the limb altitude so upper-limb sunrise occurs near the standard
−0.833° Sun-centre altitude.  In JavaScript/TypeScript use `RiseEvent`
(`Rise`, `Set`, `UpperTransit`, `LowerTransit`) and `RiseFlag` (`DiscUpper`,
`DiscCenter`, `DiscLower`, `NoRefraction`) with `riseSet` / `starRiseSet`.
`eph_equatorial_to_horizontal`, `eph_horizontal_tt`, `eph_star_horizontal_ut` and
`eph_star_rise_set_ut` cover fixed stars and arbitrary RA/Dec coordinates.

## Conventions

* Outputs are referred to the **ecliptic and equinox of date** in the
  IAU-2006 frame, which is the tropical frame used in astrology.  Outside
  1550–2650 the precession and obliquity follow Vondrák et al. (2011),
  valid for ±200,000 years (IAU 2006 drifts by 12" at 3000 BC and 0.4° at
  13,000 BC); the two are blended over the century beyond each end.  The
  `_apparent_` functions additionally apply light-time (iterated), solar
  light deflection, annual aberration and nutation in longitude.
* The Moon uses the mean-equinox-of-date series; nutation is applied for
  apparent positions.
* The `_ut` functions convert UT to TT with ΔT taken at the date itself
  (`eph_ut_to_tt`); there is no year argument.  ΔT is observed up to the last IERS
  data and a forecast after it (a few seconds off within a decade, tens
  of seconds by 2100); each second of ΔT error moves the Moon ~0.5" in
  UT-based positions.  Re-run `tools/gen_delta_t.py`
  occasionally to pick up new IERS data.  Before 1620 ΔT follows
  Stephenson, Morrison & Hohenkerk's splines (from 720 BC) and long-term
  parabola.  ΔT itself is uncertain by minutes before about 500 BC and by
  hours at 10,000 BC, so UT-based positions, houses and event times there
  are approximate whatever the ephemeris; TT-based positions are not
  affected.
* Most functions with a TT date have a `_ut` form.  The ayanamsas, the nutation,
  the obliquities and `eph_ecliptic_to_equatorial` have none because they need
  none: a UT date changes them by less than 0.0004" from 1600 to 2150 (0.2" in 3000 BC).

## Sidereal zodiac and houses

```c
double ayan = eph_ayanamsa(EPH_AYANAMSA_LAHIRI, jd_tt); /* sidereal = apparent longitude - ayan - nutation in longitude */
double asc, mc;
eph_asc_mc(jd_ut, &obs, &asc, &mc);
double cusps[12];
eph_houses(jd_ut, &obs, EPH_HOUSES_PORPHYRY, cusps);
```

House systems: Whole Sign, Equal (from the Ascendant, the MC or 0°
Aries), Vehlow, Porphyry, Placidus, Koch, Regiomontanus, Campanus,
Alcabitius, Topocentric (Polich–Page), Meridian (axial rotation),
Morinus, and since 1.2 Carter's poli-equatorial, Horizon (azimuthal),
Krusinski–Pisa–Goelzer, APC (Knegt), Sripati, Pullen's sinusoidal delta
and sinusoidal ratio, and Makransky's Sunshine, from their published
definitions; only Sunshine needs a data file (for the Sun).
`eph_house_angles` adds the Vertex, the equatorial Ascendant (East
point), Koch's and Munkasey's co-Ascendants and the polar Ascendant.  They
match an independent geometric implementation (ERFA sidereal time and
IAU 2000A nutation; `tools/make_houses_reference.py`) to 0.017" for
1900–2030 at latitudes up to ±65° and in the polar cases, and Asc/MC use
the IAU 2006 sidereal time.  Placidus and Koch are undefined inside the
polar circles (|latitude| > 90° − obliquity), Sunshine wherever the Sun
does not rise or set that day: `eph_houses` then returns Porphyry cusps
and 1.  The 1.2 systems also match Swiss Ephemeris (2.10, used as a test
oracle) to 10⁻⁶° at all latitudes given the same sidereal time,
obliquity and Sun; for Sunshine its "I" variant, while its "i" variant
picks the other ecliptic intersection for a cusp or two between 60° and
66°, where a house circle grazes the ecliptic.  In the Horizon system
cusp 1 is due east and cusp 10 on the MC; Pullen's sinusoidal delta gives
a house of 0° where a quadrant is under 30°.  There the great-circle systems (Regiomontanus,
Campanus, Topocentric) may run backwards around the ecliptic, the MC
taking the opposite meridian point so the houses stay in order (as Swiss
Ephemeris does; for Topocentric, which has no accepted polar form, other
software may differ).  `eph_house_position(cusps, longitude)` gives the
house of a longitude as 1.0–12.999 (by longitude only).

Ayanamsas: 35 systems (`eph_ayanamsa`, names from `eph_ayanamsa_name`) --
Lahiri (and its 1940, VP285 and ICRC variants), Fagan/Bradley, Raman,
Krishnamurti (and Senthilathiban), Sri Yukteshwar, De Luce, Usha/Shashi,
Djwhal Khul, J.N. Bhasin, the Babylonian ones (Kugler 1-3, Huber, Eta
Piscium, Aldebaran, Britton), Hipparchos, Sassanian, Suryasiddhanta and
Aryabhata (true and mean Sun, SS Revati/Citra, Aryabhata 522), Vettius
Valens, Skydram, Fiorenza's galactic equator and J2000/J1900/B1950, and
seven star-based ones (see Fixed stars) -- plus user-defined ones
(`eph_ayanamsa_custom`).  Each is its defining value
carried by the IAU-2006 general precession (exactly ERFA's `p06e`;
Vondrák et al. 2011 outside 1550–2650).  The
J2000 values are the common realisations used in astrological software:
J2000, J1900 and B1950 match their definitions within 0.001".  Lahiri
matches the official tables of the *Indian Astronomical Ephemeris*
(Positional Astronomy Centre, IMD) within their 0.1" rounding: the 2026
edition to 0.05" (the 2019 edition, which still used the IAU 1976
precession rate, to 0.12").  Fagan/Bradley is 0.41" from its literal 1950
definition carried by IAU 2006 precession.  (Earlier versions of this
library used 23°51'11.6" for Lahiri at J2000; the official value is
23°51'25.53".)

## Lunar nodes and Lilith

`EPH_MEAN_NODE`, `EPH_TRUE_NODE`, `EPH_MEAN_LILITH` and `EPH_OSCU_LILITH`
work with the position functions like the bodies (geocentric ecliptic of
date, distance 0, no parallax; the apparent functions add nutation):

* **Mean node, mean Lilith** (mean lunar apogee): the ELP2000-82B
  polynomials as given by Meeus (*Astronomical Algorithms*, ch. 47); the
  mean apogee lies on the inclined mean orbit, so it has a latitude.  No
  data file is needed.  They agree with the full ELP2000-82B mean
  elements (IAU 2006 precession) to 0.12" / 0.54".
* **True node, osculating Lilith**: from the osculating orbit of the
  Moon's position and velocity (inertial, G(M_Earth + M_Moon) of DE440),
  with speeds from its acceleration.  Against the same elements of the
  DE440 Moon (1850–2140, max):

  | Data file    | true node | osculating Lilith |
  |--------------|-----------|-------------------|
  | DE440 tables | 0.15″     | 1.9″              |
  | full series  | 0.53″     | 2.0″              |
  | 0.1″ file    | 1.6″      | 4.8″              |
  | 1″ file      | 3.2″      | 17″               |

  The node magnifies the Moon's latitude error ~11x and the apogee its
  velocity error ~20x.  (Swiss Ephemeris' Moshier mode is 37" / 233" off.)

## Event searches and time

* `eph_longitude_crossing(_ut)`: when a body reaches a longitude --
  solar and lunar returns, ingresses, transits to natal points (retrograde
  loops are followed).  `eph_heliocentric_crossing` does the same for the
  heliocentric longitude.
* `eph_longitude_crossing_sidereal` (and `_custom`, and the heliocentric
  forms) give sidereal returns and ingresses: the sidereal longitude, the
  apparent longitude minus the ayanamsa and the nutation in longitude *at the
  crossing*, reaches the target.  For a return, compute the natal sidereal
  longitude the same way.  (Before 1.2.2 the nutation was not removed: solar
  returns move by up to 8 minutes, lunar ones by up to 40 seconds.)
* `eph_node_crossing`: when a body crosses the ecliptic (the Moon's node
  passages); `eph_station`: when a planet turns retrograde or direct.
* Each has a `_ut` form with UT in and out.
* Results are refined to ~1e-8 day; with the full series, solar and lunar
  crossings agree with JPL DE440 (via Skyfield) within 0.13 s / 0.02 s.
* `eph_phenomena_tt/_ut`: phase angle, illuminated fraction, elongation,
  apparent diameter and visual magnitude (Mallama & Hilton 2018 for the
  planets, Allen for the Moon to phase angle ~150°, the H-G system for the
  minor bodies); against DE440 with Skyfield's Mallama & Hilton
  magnitudes: within 0.05" in angle and 0.002 mag for the planets.  The
  Moon's magnitude formula is fitted to phase angles below about 150°;
  nearer new Moon it is an extrapolation (as in other software, which can
  differ by several magnitudes there).
* `eph_utc_to_jd` (leap seconds; exact TT from 1972), `eph_sidereal_time`
  (IAU 2006), `eph_equation_of_time`, `eph_midpoint` and
  `eph_split_longitude`.

## Eclipses

Solar and lunar eclipses from the Sun and Moon positions, so any data file
works (no extra data):

```c
eph_solar_eclipse e;
eph_solar_eclipse_next(jd_tt, +1, &e);   /* -1: previous */
/* e.type: EPH_ECLIPSE_TOTAL / ANNULAR / HYBRID / PARTIAL (+ NONCENTRAL),
 * e.maximum, e.gamma, e.magnitude, e.saros, where greatest eclipse is
 * seen, and when the penumbra, umbra and axis touch the Earth. */
```

* `eph_solar_eclipse_next`: global circumstances, from Besselian elements
  computed from the apparent positions (Explanatory Supplement, 1992),
  with the Earth's flattening and NASA's lunar radii (k = 0.272488
  penumbra, 0.272281 umbra). Includes `saros`, `saros_member` (1-based index in
  the series), and `core_diameter_km` (umbra/antumbra diameter perpendicular to
  the shadow axis).
* `eph_solar_eclipse_local`: the next solar eclipse
  seen from a place: contacts, magnitude, obscuration, Sun altitude and azimuth,
  `saros`/`saros_member`, `sunrise`/`sunset` when they fall during the eclipse,
  and `partial_visible`/`max_visible` flags (`partialVisible`/`maxVisible` in JS).
  **From 0.6.0**, eclipses whose Sun upper limb stays wholly below the refracted
  horizon are skipped by default (note: Swiss Ephemeris uses the lower limb, so
  Ephemera includes brief horizon-grazing eclipses that Swiss skips); pass
  `EPH_ECLIPSE_INCLUDE_BELOW_HORIZON` as its `flags` (or
  `includeBelowHorizon: true` in bindings) to include them. When `max_visible` is
  false and `partial_visible` is true, `maximum`, `magnitude`, `obscuration`,
  `altitude`, and `azimuth` still report the geometric instant of greatest
  eclipse — call `eph_solar_eclipse_how` (`solarEclipseHow` / `solarEclipseHowUT`)
  at `sunrise` or `sunset` for the maximum visible phase. `eph_solar_eclipse_where`
  returns the point under the shadow axis and, unless `width_km` is NULL, the
  core shadow's diameter there.
* `eph_lunar_eclipse_next`: total, partial and penumbral eclipses, with
  `saros`/`saros_member`, umbral and penumbral magnitudes and contacts; the shadow
  is enlarged for the atmosphere by Danjon's rule.
* Every eclipse function also has a UT-in / UT-out wrapper (`eph_solar_eclipse_next_ut`,
  `eph_solar_eclipse_local_ut`, `eph_solar_eclipse_where_ut`,
  `eph_solar_eclipse_how_ut`, `eph_lunar_eclipse_next_ut`; in JS:
  `solarEclipseUT`, `solarEclipseLocalUT`, `solarEclipseWhereUT`,
  `solarEclipseHowUT`, `lunarEclipseUT`).

Against NASA's *Five Millennium Canon* for all 909 eclipses of 1901–2100,
types and saros series agree everywhere. Gamma and magnitudes agree within
0.0002, the greatest eclipse within 0.6 s (lunar 3 s), and lunar phase
durations within 0.5 min.  Against a brute-force reference from DE440
(Skyfield; `tools/make_eclipse_reference.py`), contacts agree within 0.1 s
with the DE440 tables and 0.6 s with the full series (1 s and 2 s where the
shadow only grazes the Earth), local magnitudes within 0.0003 and obscuration
within 0.002. With the 1″ file the only change is 1986 Oct 3, a hybrid of
magnitude 1.0000 that becomes annular.  A search takes ~2.5 ms with the full
series and ~0.6 ms with the 1″ file.

## Occultations

When the Moon hides a planet or a named star, from 1.3.  UT in and out:

```c
eph_occultation o;                        /* from anywhere on the Earth */
eph_occultation_next_ut(EPH_VENUS, jd_ut, +1, 7300, &o);
/* o.maximum, o.begin, o.end, and where it is central */

eph_local_occultation l;                  /* seen from a place */
eph_star_occultation_local_ut(eph_star_find("Regulus"), jd_ut, &london,
                              +1, 7300, EPH_ECLIPSE_VISIBLE_ONLY, &l);
/* l.first_contact .. l.fourth_contact: disappearance and reappearance */
```

* The fourth argument is how many days to search: a star is hidden every
  month for a year or more, then not for years.  The functions return 1 when
  there is none in that time (null in the bindings, whose default is 7,300 days).
  Only stars within 6.6° of the ecliptic are ever hidden: Aldebaran, Regulus,
  Spica and Antares among the bright ones.
* A planet takes seconds to a few minutes to disappear: from first to second contact, and
  back from third to fourth.  For a star the two are the same instant.
  A planet that is only grazed gives `EPH_ECLIPSE_PARTIAL`, without second
  and third contacts.
* Occultations with the body below the horizon throughout are skipped unless
  you pass `EPH_ECLIPSE_INCLUDE_BELOW_HORIZON` (`includeBelowHorizon` in the
  bindings).  Daylight ones are returned: `sun_altitude` tells.
  `begin_visible` and `end_visible` tell whether the body is up at first and
  at fourth contact.
* Planets, Pluto and minor bodies, not the Sun (use the eclipse functions).
* In the bindings: `occultation`, `occultationLocal`, `starOccultation` and
  `starOccultationLocal`.

The Moon's limb is a circle of its mean radius (k = 0.2725076) and planets are
spheres.  Mountains and valleys on the real limb shift a contact by a second
or two, and more near a graze.

## Fixed stars

`data/eph-stars.bin` (21 KB) holds the 410 stars with IAU-approved names
that have a Hipparcos number, plus the Galactic Center (Sgr A*):
positions, proper motions and parallaxes from the Hipparcos new reduction
(van Leeuwen 2007), radial velocities from SIMBAD, names from the IAU
Working Group on Star Names; built by `tools/make_stars.py`.

```c
int i = eph_star_find("Regulus");        /* or "alf Leo", "HIP 49669" */
eph_position p;
eph_star_position_apparent_ut(i, jd_ut, &p);
```

Positions follow the stars' space motion (with parallax and radial
velocity, as ERFA's `pmsafe`) and then the same reduction as the planets
(aberration with the Earth's barycentric velocity); they agree with ERFA +
Skyfield/DE440 within 0.015" over 1600–2500.  The star-based ayanamsas
(True Citra, True Revati, True Pushya, True Mula, Galactic Center at 0°
Sagittarius, Gil Brand's and Cochrane's) use this file and agree with
the same definitions computed with ERFA + DE440 within 0.03".

## Minor planets

Two optional data files add numbered asteroids, centaurs and
trans-Neptunian objects over 1900–2100. Load them like any other data
file; they are not in the npm package. Download them from the
repository (`data/`):

| File | Bodies | Size |
|---|---|---|
| `eph-minor.bin` | 180: the classic numbered asteroids 5–100 (Astraea, Hebe, Hygiea, Psyche, Urania, Pandora, Sappho, …), near-Earth objects (Eros, Lilith 1181, Amor, Icarus, Apollo, Toro, Phaethon, Apophis, Bennu, Ryugu, …), centaurs (Chiron, Pholus, Nessus, Chariklo, Asbolus, …), TNOs (Eris, Sedna, Makemake, Haumea, Quaoar, Orcus, Varuna, Ixion, Gonggong, …) and other named favourites | 5.7 MB |
| `eph-minor-1000.bin` | all numbered asteroids 1–1000 | 17.2 MB |

```c
eph_load_file("data/eph-minor.bin");
int i = eph_minor_find("Eros");            /* or "433", "433 Eros" */
eph_position p;
eph_position_apparent_ut(EPH_MINOR_BASE + i, jd_ut, &p);
```

Body `EPH_MINOR_BASE + index` works with the position, heliocentric,
search, phenomena (H, G and diameter from the JPL Small-Body Database)
and orbit functions. In JS, `eph.minorBody("Eros")` returns that id;
`minorList()` lists what is loaded.

How the files are made (`tools/make_minor_planets.py`):

1. Each body starts from its osculating elements in the JPL Small-Body
   Database.
2. It is integrated over the span with the Sun, planets, Moon and Pluto
   from DE440, the 16 massive asteroids of JPL's own ephemerides, and the
   Sun's relativistic term.
3. Every body is checked against JPL Horizons. Bodies that miss, which
   are near-Earth objects with close approaches, are integrated again
   from Horizons states every 10, 2 or ½ years.
4. The positions are stored as Chebyshev pieces, accurate to 0.5″ as seen
   from the closest the Earth can get.

Against Horizons the apparent positions agree within 0.25″ (55 test
positions). The exception is Hermes (69230): its Horizons ephemeris is
consistent with itself only to ~2×10⁻⁵ AU around its long-lost years.
Apophis is chaotic after its 2029 Earth flyby, so Horizons must be
queried with dates on one side of its orbit epoch at a time; the tools
do this.

## Uranian points

`EPH_CUPIDO`, `EPH_HADES`, `EPH_ZEUS`, `EPH_KRONOS`, `EPH_APOLLON`,
`EPH_ADMETOS`, `EPH_VULKANUS` and `EPH_POSEIDON` are the Hamburg School's
hypothetical points.  Cupido to Kronos were defined by Alfred Witte
(1923–24) and the other four by Friedrich Sieggrün (1927, 1934).  They
work with all the position, heliocentric and search functions.

Their orbits are James Neely's elements ("Orbital elements for the
transneptunian planets", *Matrix* VII, 1980, Table I), fitted to the
Witte and Sieggrün ephemerides themselves: Keplerian orbits in the
ecliptic and mean equinox of date, with the node moving by the precession
(1.3960° per Julian century).  Cupido and Hades are inclined (Witte's
values: 1.0833° and 1.0500°); the others lie in the ecliptic, and
Sieggrün's four move uniformly.  Neely reproduces the printed ephemerides
within 0.035° (Kronos and Zeus 0.025°, Apollon, Admetos and Poseidon
0.005°).  These are the elements most astrological software uses (Swiss
Ephemeris among them); our positions agree with it within 0.7′ over
1600–2600.

The tests compare the heliocentric longitudes with Witte's printed
positions (as reproduced in Neely's Table II: Kronos, Cupido and Hades from
1350 to 1956) and the latitudes of Cupido and Hades with Neely's.
Geocentric positions add the Earth's position and the same aberration and
nutation as the stars.

Until 1.1 the library used P. Schlyter's 1994 fit of the same ephemerides,
which put Kronos 0.6° behind Witte's positions and gave Hades' latitude
the wrong sign (its node was the descending one); the other points
moved by up to 8′ (Cupido) when the elements changed.

## Planetary nodes and apsides

`eph_orbit_tt` gives a body's heliocentric orbit in the mean ecliptic and
equinox of date: semi-major axis, eccentricity, inclination, the
longitudes of the ascending node and of perihelion, and four points on
the orbit (ascending and descending node, perihelion, aphelion), each
heliocentric and geocentric, with speeds:

* `EPH_ORBIT_MEAN`: the secular mean elements of Simon et al. (1994) as
  tabulated by Meeus (*Astronomical Algorithms*, Table 31.A), for
  Mercury to Neptune.  They reproduce Meeus' worked example 31.a exactly.
* `EPH_ORBIT_OSCULATING`: from the position and velocity, for the planets
  except the Earth, plus Pluto and the minor bodies.  With the DE440 tables
  loaded, the elements and points agree with DE440 (Skyfield's osculating
  elements) within 0.8".  With the series alone they agree within 0.5" for
  Mercury to Saturn, but only 1" for Uranus, 3" for Neptune and 11" for
  Pluto, because osculating elements magnify the series' small errors.

The geocentric points are geometric, with nutation added so they compare
with the apparent positions.
