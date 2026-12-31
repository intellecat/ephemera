# Getting started

[README](../README.md) · [Guide](guide.md) · [Accuracy](accuracy.md) · [Data files](data.md) · [Methods](methods.md)

Install Ephemera and compute a chart in JavaScript, Python, Swift, Kotlin or
C.  Planetary data for 1550–2650 is built into the packages, so there is
nothing else to download.  Moving from `swisseph`?  Start with
[Coming from Swiss Ephemeris](https://ephemera.astrologer.com.br/docs/from-swiss-ephemeris/).

## Your first chart

Each example prints the Moon's longitude (74.2252°), the Ascendant (25.5363°)
and the date of the next solar eclipse for London, 1 January 2026, 12:00 UT.

### JavaScript and TypeScript

```sh
npm install @astrologer/ephemera
```

```js
import { createEphemera, Body, HouseSystem } from '@astrologer/ephemera';

const eph = await createEphemera();
const jd = eph.julianDate(2026, 1, 1.5);          // 1 January, 12:00 UT

const moon = eph.position(Body.Moon, jd);         // longitude, latitude, distance, speeds
const cusps = eph.houses(jd, -0.1278, 51.5074, HouseSystem.Placidus);   // longitude first
const eclipse = eph.solarEclipseUT(jd);

console.log(moon.longitude.toFixed(4), cusps[0].toFixed(4), eph.calendarDate(eclipse.maximum));
```

Works in Node 20.16+, Bun, Deno and browsers, and with Vite, Webpack and esbuild.

### Python

```sh
pip install pyephemera
```

```python
import ephemera as eph

jd = eph.julian_date(2026, 1, 1.5)                # 1 January, 12:00 UT

moon = eph.position(eph.Body.MOON, jd)            # longitude, latitude, distance, speeds
cusps = eph.houses(jd, -0.1278, 51.5074, eph.HouseSystem.PLACIDUS)      # longitude first
eclipse = eph.solar_eclipse_ut(jd)

print(round(moon.longitude, 4), round(cusps[0], 4), eph.calendar_date(eclipse.maximum))
```

The package is `pyephemera`; the module is `ephemera`.

### Swift

Add `https://github.com/intellecat/ephemera` in Xcode, or to `Package.swift`:

```text
.package(url: "https://github.com/intellecat/ephemera", from: "1.4.0")
```

```swift
import Ephemera

let jd = Ephemera.julianDate(2026, 1, 1.5)        // 1 January, 12:00 UT

let moon = Ephemera.position(.moon, jdUT: jd)!    // longitude, latitude, distance, speeds
let cusps = Ephemera.houses(jdUT: jd, longitude: -0.1278, latitude: 51.5074, system: .placidus)!
let eclipse = Ephemera.solarEclipseUT(jdUT: jd)!

print(moon.longitude, cusps[0], Ephemera.calendarDate(eclipse.maximum))
```

### Kotlin and Java

Add the JitPack repository (`https://jitpack.io`) and the dependency:

```text
implementation("com.github.intellecat:ephemera:1.4.0")
```

```kotlin
import io.github.intellecat.ephemera.*

val jd = Ephemera.julianDate(2026, 1, 1.5)        // 1 January, 12:00 UT

val moon = Ephemera.position(Body.MOON, jd)!!     // longitude, latitude, distance, speeds
val cusps = Ephemera.houses(jd, -0.1278, 51.5074, HouseSystem.PLACIDUS)!!   // longitude first
val eclipse = Ephemera.solarEclipseUt(jd)!!

println("${moon.longitude} ${cusps[0]} ${Ephemera.calendarDate(eclipse.maximum)}")
```

### C and C++

```sh
git clone https://github.com/intellecat/ephemera.git
cd ephemera && make
```

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

#define DEG (180.0 / 3.14159265358979323846)      /* the C API uses radians */

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;     /* once, at start-up */
    double jd = eph_julian_date(2026, 1, 1.5);                /* 1 January, 12:00 UT */

    eph_position moon;
    eph_observer london = {-0.1278 / DEG, 51.5074 / DEG, 0};  /* longitude first */
    double cusps[12];
    eph_solar_eclipse eclipse;
    eph_position_apparent_ut(EPH_MOON, jd, &moon);
    eph_houses(jd, &london, EPH_HOUSES_PLACIDUS, cusps);
    eph_solar_eclipse_next_ut(jd, +1, &eclipse);

    int y, m;
    double d;
    eph_calendar_date(eclipse.maximum, &y, &m, &d);
    printf("%.4f %.4f %d-%d-%.2f\n", moon.longitude * DEG, cusps[0] * DEG, y, m, d);
    return 0;
}
```

Compile with `cc chart.c -Iinclude build/libephemeris.a -lstdc++ -lm`.

## Five things to know

1. **Degrees and AU**, except in C, which uses radians.  Longitude is
   east-positive and comes before latitude.
2. **Times are Julian days.**  Positions, houses and rise/set take UT.
   Functions documented with a TT argument (`phenomena`, `station`, `orbit`) have a
   UT version: `stationUT`, `station_ut`, `stationUt`, or `station(_:jdUT:)` in
   Swift.  `ayanamsa` and `nutation` do as well with UT.
3. **From local time**, convert to UTC first, then use `utcToJd`; it handles leap
   seconds and returns both UT and TT.
4. **No result means `null`, `None` or `nil`** (a non-zero return in C): a body
   without data for that date, or an event that does not happen.
5. **Sidereal** longitudes are `longitude − ayanamsa − nutation in longitude`; see
   the [example](https://ephemera.astrologer.com.br/docs/from-swiss-ephemeris/#the-same-chart-in-both).

## Next

- [Recipes](recipes.md): birth and sidereal charts, transits, eclipses, sunrise
- [Guide](guide.md): every feature, with conventions and units
- [Getting the files](data.md#getting-the-files): more precision, other
  dates, stars and asteroids
- [Accuracy](accuracy.md): what each feature is checked against
- [`llms.txt`](https://ephemera.astrologer.com.br/llms.txt): the API on one
  page, for AI coding agents
