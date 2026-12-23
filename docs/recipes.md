# Recipes

[README](../README.md) · [Guide](guide.md) · [Accuracy](accuracy.md) · [Data files](data.md) · [Methods](methods.md)

Complete programs for everyday tasks, in JavaScript, Python, Swift, Kotlin and C.
Each one runs as it is and prints the output shown.  They need only the data
built into the packages; the C programs load `data/eph-1as.bin` from the
repository.  To install, see [getting started](getting-started.md).

## Birth chart from a local time

Convert the local time to UTC with your platform's own time zone data, then to a
Julian day.  Born in London on 15 June 1990 at 14:30, which is 13:30 UTC.

```text
Sun 84.19 house 9
Moon 346.19 house 5
Mercury 65.80 house 8
Ascendant 191.24
```

**JavaScript**

```js
import { createEphemera, Body, HouseSystem } from '@astrologer/ephemera';

const eph = await createEphemera();
const lon = -0.1278, lat = 51.5074;                       // east and north are positive

const t = new Date('1990-06-15T14:30:00+01:00');          // with the UTC offset of that day
const { jdUt } = eph.utcToJd(t.getUTCFullYear(), t.getUTCMonth() + 1, t.getUTCDate(),
                             t.getUTCHours(), t.getUTCMinutes(), t.getUTCSeconds());

const { cusps, fallback } = eph.housesInfo(jdUt, lon, lat, HouseSystem.Placidus);
for (const body of [Body.Sun, Body.Moon, Body.Mercury]) {
  const p = eph.position(body, jdUt);
  console.log(eph.bodyName(body), p.longitude.toFixed(2), 'house', Math.floor(eph.housePosition(cusps, p.longitude)));
}
console.log('Ascendant', eph.houseAngles(jdUt, lon, lat).ascendant.toFixed(2));
if (fallback) console.log('Placidus is undefined here: these are Porphyry houses');
```

**Python**

```python
from datetime import datetime
from zoneinfo import ZoneInfo
import ephemera as eph

lon, lat = -0.1278, 51.5074                               # east and north are positive

t = datetime(1990, 6, 15, 14, 30, tzinfo=ZoneInfo("Europe/London"))
jd = eph.utc_to_jd(t).jd_ut

cusps, fallback = eph.houses_info(jd, lon, lat, eph.HouseSystem.PLACIDUS)
for body in (eph.Body.SUN, eph.Body.MOON, eph.Body.MERCURY):
    p = eph.position(body, jd)
    print(eph.body_name(body), f"{p.longitude:.2f}", "house", int(eph.house_position(cusps, p.longitude)))
print("Ascendant", f"{eph.house_angles(jd, lon, lat).ascendant:.2f}")
if fallback:
    print("Placidus is undefined here: these are Porphyry houses")
```

**Swift**

```swift
import Ephemera
import Foundation

let lon = -0.1278, lat = 51.5074                          // east and north are positive

var local = DateComponents(year: 1990, month: 6, day: 15, hour: 14, minute: 30)
local.timeZone = TimeZone(identifier: "Europe/London")
let birth = Calendar(identifier: .gregorian).date(from: local)!
let jd = Ephemera.julianDates(birth).ut

let houses = Ephemera.housesInfo(jdUT: jd, longitude: lon, latitude: lat, system: .placidus)!
for body in [Ephemera.Body.sun, .moon, .mercury] {
    let p = Ephemera.position(body, jdUT: jd)!
    let house = Int(Ephemera.housePosition(cusps: houses.cusps, longitude: p.longitude))
    print(Ephemera.name(of: body), String(format: "%.2f", p.longitude), "house", house)
}
print("Ascendant", String(format: "%.2f", Ephemera.houseAngles(jdUT: jd, longitude: lon, latitude: lat).ascendant))
if houses.fallback { print("Placidus is undefined here: these are Porphyry houses") }
```

**Kotlin**

```kotlin
import io.github.intellecat.ephemera.*
import java.time.LocalDateTime
import java.time.ZoneId

val lon = -0.1278                                         // east and north are positive
val lat = 51.5074

val birth = LocalDateTime.of(1990, 6, 15, 14, 30).atZone(ZoneId.of("Europe/London"))
val jd = Ephemera.julianDates(birth.toInstant().toEpochMilli()).ut

val houses = Ephemera.housesInfo(jd, lon, lat, HouseSystem.PLACIDUS)!!
for (body in listOf(Body.SUN, Body.MOON, Body.MERCURY)) {
    val p = Ephemera.position(body, jd)!!
    val house = Ephemera.housePosition(houses.cusps, p.longitude).toInt()
    println("${Ephemera.bodyName(body)} ${"%.2f".format(p.longitude)} house $house")
}
println("Ascendant ${"%.2f".format(Ephemera.houseAngles(jd, lon, lat).ascendant)}")
if (houses.fallback) println("Placidus is undefined here: these are Porphyry houses")
```

**C**

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

#define DEG (180.0 / 3.14159265358979323846)      /* the C API uses radians */

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;
    eph_observer london = {-0.1278 / DEG, 51.5074 / DEG, 0};  /* east and north are positive */

    double jd_tt, jd;
    eph_utc_to_jd(1990, 6, 15, 13, 30, 0.0, &jd_tt, &jd);     /* C has no time zones: pass UTC */

    double cusps[12];
    int fallback = eph_houses(jd, &london, EPH_HOUSES_PLACIDUS, cusps);
    const int bodies[] = {EPH_SUN, EPH_MOON, EPH_MERCURY};
    for (int i = 0; i < 3; ++i) {
        eph_position p;
        if (eph_position_apparent_ut(bodies[i], jd, &p) != 0) return 1;
        printf("%s %.2f house %d\n", eph_body_name(bodies[i]), p.longitude * DEG,
               (int)eph_house_position(cusps, p.longitude));
    }
    eph_angles a;
    eph_house_angles(jd, &london, &a);
    printf("Ascendant %.2f\n", a.ascendant * DEG);
    if (fallback == 1) printf("Placidus is undefined here: these are Porphyry houses\n");
    return 0;
}
```

A negative `longitudeSpeed` means the body is retrograde.  Very old birth times
need care: check that your time zone data covers the year.

## Sidereal (Vedic) chart

Subtract the ayanamsa and the nutation in longitude from each tropical longitude,
cusp or angle.  Lahiri, for New Delhi on 1 January 2026 at 12:00 UT.

```text
Moon Taurus 20.00
Ascendant Gemini 16.58
```

**JavaScript**

```js
import { createEphemera, Body, Ayanamsa } from '@astrologer/ephemera';

const eph = await createEphemera();
const signs = 'Aries Taurus Gemini Cancer Leo Virgo Libra Scorpio Sagittarius Capricorn Aquarius Pisces'.split(' ');
const jd = eph.julianDate(2026, 1, 1.5);

const tt = eph.utToTt(jd);
const offset = eph.ayanamsa(Ayanamsa.Lahiri, tt) + eph.nutation(tt).longitude;
const sidereal = (longitude) => (longitude - offset + 360) % 360;

const show = (name, x) => console.log(name, signs[Math.floor(x / 30)], (x % 30).toFixed(2));
show('Moon', sidereal(eph.position(Body.Moon, jd).longitude));
show('Ascendant', sidereal(eph.houseAngles(jd, 77.209, 28.6139).ascendant));
```

**Python**

```python
import ephemera as eph

signs = "Aries Taurus Gemini Cancer Leo Virgo Libra Scorpio Sagittarius Capricorn Aquarius Pisces".split()
jd = eph.julian_date(2026, 1, 1.5)

tt = eph.ut_to_tt(jd)
offset = eph.ayanamsa(eph.Ayanamsa.LAHIRI, tt) + eph.nutation(tt).longitude

for name, longitude in (("Moon", eph.position(eph.Body.MOON, jd).longitude),
                        ("Ascendant", eph.house_angles(jd, 77.209, 28.6139).ascendant)):
    x = (longitude - offset) % 360
    print(name, signs[int(x // 30)], f"{x % 30:.2f}")
```

**Swift**

```swift
import Ephemera
import Foundation

let signs = ["Aries", "Taurus", "Gemini", "Cancer", "Leo", "Virgo", "Libra", "Scorpio",
             "Sagittarius", "Capricorn", "Aquarius", "Pisces"]
let jd = Ephemera.julianDate(2026, 1, 1.5)

let tt = Ephemera.utToTT(jd)
let offset = Ephemera.ayanamsa(.lahiri, jdTT: tt) + Ephemera.nutation(tt).longitude

let moon = Ephemera.position(.moon, jdUT: jd)!.longitude
let ascendant = Ephemera.houseAngles(jdUT: jd, longitude: 77.209, latitude: 28.6139).ascendant
for (name, longitude) in [("Moon", moon), ("Ascendant", ascendant)] {
    let x = (longitude - offset + 360).truncatingRemainder(dividingBy: 360)
    print(name, signs[Int(x / 30)], String(format: "%.2f", x.truncatingRemainder(dividingBy: 30)))
}
```

**Kotlin**

```kotlin
import io.github.intellecat.ephemera.*

val signs = "Aries Taurus Gemini Cancer Leo Virgo Libra Scorpio Sagittarius Capricorn Aquarius Pisces".split(" ")
val jd = Ephemera.julianDate(2026, 1, 1.5)

val tt = Ephemera.utToTt(jd)
val offset = Ephemera.ayanamsa(Ayanamsa.LAHIRI, tt) + Ephemera.nutation(tt).longitude

val moon = Ephemera.position(Body.MOON, jd)!!.longitude
val ascendant = Ephemera.houseAngles(jd, 77.209, 28.6139).ascendant
for ((name, longitude) in listOf("Moon" to moon, "Ascendant" to ascendant)) {
    val x = (longitude - offset + 360) % 360
    println("$name ${signs[(x / 30).toInt()]} ${"%.2f".format(x % 30)}")
}
```

**C**

```c
#include <math.h>
#include <stdio.h>
#include "ephemeris/ephemeris.h"

#define DEG (180.0 / 3.14159265358979323846)      /* the C API uses radians */

static void show(const char* name, double longitude, double offset) {
    static const char* signs[] = {"Aries", "Taurus", "Gemini", "Cancer", "Leo", "Virgo", "Libra",
                                  "Scorpio", "Sagittarius", "Capricorn", "Aquarius", "Pisces"};
    double x = fmod((longitude - offset) * DEG + 360.0, 360.0);
    printf("%s %s %.2f\n", name, signs[(int)(x / 30)], fmod(x, 30));
}

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;
    double jd = eph_julian_date(2026, 1, 1.5), tt = eph_ut_to_tt(jd), dpsi, deps;
    eph_nutation(tt, &dpsi, &deps);
    double offset = eph_ayanamsa(EPH_AYANAMSA_LAHIRI, tt) + dpsi;

    eph_position moon;
    eph_observer delhi = {77.209 / DEG, 28.6139 / DEG, 0};
    eph_angles a;
    eph_position_apparent_ut(EPH_MOON, jd, &moon);
    eph_house_angles(jd, &delhi, &a);
    show("Moon", moon.longitude, offset);
    show("Ascendant", a.ascendant, offset);
    return 0;
}
```

Without the nutation the result is up to 19″ off.  The star-based ayanamsas, such
as True Citra, need the stars file: see [data files](data.md).

## Transits and returns

Search for each date a planet reaches a given longitude.  Around a retrograde it
crosses the same point up to three times, so repeat from just after each hit:
here, Saturn over a natal Sun at 80° (20° Gemini) between 2030 and 2033.

```text
2031-08-06 direct
2031-12-06 retrograde
2032-04-24 direct
```

**JavaScript**

```js
import { createEphemera, Body } from '@astrologer/ephemera';

const eph = await createEphemera();
const isoDate = (jd) => new Date((jd - 2440587.5) * 86400000).toISOString().slice(0, 10);

let jd = eph.julianDate(2030, 1, 1);
const end = eph.julianDate(2033, 1, 1);
for (;;) {
  const hit = eph.longitudeCrossing(Body.Saturn, 80, jd, 1, end - jd);   // forwards, at most this many days
  if (hit === null) break;
  console.log(isoDate(hit), eph.position(Body.Saturn, hit).longitudeSpeed < 0 ? 'retrograde' : 'direct');
  jd = hit + 1;
}
```

**Python**

```python
from datetime import datetime, timedelta, timezone
import ephemera as eph

def utc(jd):
    return datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(days=jd - 2440587.5)

jd, end = eph.julian_date(2030, 1, 1), eph.julian_date(2033, 1, 1)
while True:
    hit = eph.longitude_crossing(eph.Body.SATURN, 80, jd, max_days=end - jd)
    if hit is None:
        break
    print(utc(hit).date(), "retrograde" if eph.position(eph.Body.SATURN, hit).retrograde else "direct")
    jd = hit + 1
```

**Swift**

```swift
import Ephemera
import Foundation

let iso = ISO8601DateFormatter()
iso.formatOptions = [.withFullDate]

var jd = Ephemera.julianDate(2030, 1, 1)
let end = Ephemera.julianDate(2033, 1, 1)
while let hit = Ephemera.longitudeCrossing(.saturn, longitude: 80, jdUT: jd, maxDays: end - jd) {
    let date = Date(timeIntervalSince1970: (hit - 2440587.5) * 86400)
    print(iso.string(from: date), Ephemera.position(.saturn, jdUT: hit)!.isRetrograde ? "retrograde" : "direct")
    jd = hit + 1
}
```

**Kotlin**

```kotlin
import io.github.intellecat.ephemera.*
import java.time.Instant

var jd = Ephemera.julianDate(2030, 1, 1.0)
val end = Ephemera.julianDate(2033, 1, 1.0)
while (true) {
    val hit = Ephemera.longitudeCrossing(Body.SATURN, 80.0, jd, maxDays = end - jd) ?: break
    val date = Instant.ofEpochMilli(((hit - 2440587.5) * 86400000).toLong()).toString().take(10)
    println("$date ${if (Ephemera.position(Body.SATURN, hit)!!.isRetrograde) "retrograde" else "direct"}")
    jd = hit + 1
}
```

**C**

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

#define DEG (180.0 / 3.14159265358979323846)      /* the C API uses radians */

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;
    double jd = eph_julian_date(2030, 1, 1), hit;
    const double end = eph_julian_date(2033, 1, 1);
    while (eph_longitude_crossing_ut(EPH_SATURN, 80.0 / DEG, jd, +1, end - jd, &hit) == 0) {
        int y, m;
        double d;
        eph_position p;
        eph_calendar_date(hit, &y, &m, &d);
        eph_position_apparent_ut(EPH_SATURN, hit, &p);
        printf("%d-%02d-%02d %s\n", y, m, (int)d, p.longitude_speed < 0 ? "retrograde" : "direct");
        jd = hit + 1;
    }
    return 0;
}
```

For an aspect, add the angle: Saturn square that Sun is at 80 + 90 and
80 − 90 (modulo 360).  For a solar or lunar return, search for the body's own
natal longitude.  For a sidereal return pass the ayanamsa to the search, with a
natal longitude made sidereal as [above](#sidereal-vedic-chart).

## The next eclipse, and whether you can see it

The global search finds the next solar eclipse anywhere.  The local one finds the
next that can be seen from a place: London, from 1 March 2026.

```text
World 2026-08-12T17:45 total saros 126
London 2026-08-12T18:13 91.3% covered Sun 10.3 high
```

**JavaScript**

```js
import { createEphemera, EclipseType } from '@astrologer/ephemera';

const eph = await createEphemera();
const minute = (jd) => new Date((jd - 2440587.5) * 86400000).toISOString().slice(0, 16);
const start = eph.julianDate(2026, 3, 1);

const world = eph.solarEclipseUT(start);
console.log('World', minute(world.maximum), world.type & EclipseType.Total ? 'total' : 'not total', 'saros', world.saros);

const here = eph.solarEclipseLocalUT(start, -0.1278, 51.5074);
console.log('London', minute(here.maximum), `${(here.obscuration * 100).toFixed(1)}% covered`, `Sun ${here.altitude.toFixed(1)} high`);
```

**Python**

```python
from datetime import datetime, timedelta, timezone
import ephemera as eph

def minute(jd):
    return (datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(days=jd - 2440587.5)).strftime("%Y-%m-%dT%H:%M")

start = eph.julian_date(2026, 3, 1)

world = eph.solar_eclipse_ut(start)
print("World", minute(world.maximum), "total" if world.type & eph.EclipseType.TOTAL else "not total", "saros", world.saros)

here = eph.solar_eclipse_local_ut(start, -0.1278, 51.5074)
print("London", minute(here.maximum), f"{here.obscuration * 100:.1f}% covered", f"Sun {here.altitude:.1f} high")
```

**Swift**

```swift
import Ephemera
import Foundation

func minute(_ jd: Double) -> String {
    String(ISO8601DateFormatter().string(from: Date(timeIntervalSince1970: (jd - 2440587.5) * 86400)).prefix(16))
}
let start = Ephemera.julianDate(2026, 3, 1)

let world = Ephemera.solarEclipseUT(jdUT: start)!
print("World", minute(world.maximum), world.type.contains(.total) ? "total" : "not total", "saros", world.saros)

let here = Ephemera.solarEclipseLocalUT(jdUT: start, longitude: -0.1278, latitude: 51.5074)!
print("London", minute(here.maximum), String(format: "%.1f%% covered Sun %.1f high", here.obscuration * 100, here.altitude))
```

**Kotlin**

```kotlin
import io.github.intellecat.ephemera.*
import java.time.Instant

fun minute(jd: Double) = Instant.ofEpochMilli(((jd - 2440587.5) * 86400000).toLong()).toString().take(16)
val start = Ephemera.julianDate(2026, 3, 1.0)

val world = Ephemera.solarEclipseUt(start)!!
val kind = if (world.type and EclipseType.TOTAL != 0) "total" else "not total"
println("World ${minute(world.maximum)} $kind saros ${world.saros}")

val here = Ephemera.solarEclipseLocalUt(start, -0.1278, 51.5074)!!
println("London ${minute(here.maximum)} ${"%.1f%% covered Sun %.1f high".format(here.obscuration * 100, here.altitude)}")
```

**C**

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

#define DEG (180.0 / 3.14159265358979323846)      /* the C API uses radians */

static void when(const char* place, double jd) {
    int y, m;
    double d;
    eph_calendar_date(jd, &y, &m, &d);
    int minutes = (int)((d - (int)d) * 1440);
    printf("%s %d-%02d-%02dT%02d:%02d ", place, y, m, (int)d, minutes / 60, minutes % 60);
}

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;
    double start = eph_julian_date(2026, 3, 1);

    eph_solar_eclipse world;
    if (eph_solar_eclipse_next_ut(start, +1, &world) != 0) return 1;
    when("World", world.maximum);
    printf("%s saros %d\n", world.type & EPH_ECLIPSE_TOTAL ? "total" : "not total", world.saros);

    eph_observer london = {-0.1278 / DEG, 51.5074 / DEG, 0};
    eph_local_solar_eclipse here;
    if (eph_solar_eclipse_local_ut(start, &london, +1, EPH_ECLIPSE_VISIBLE_ONLY, &here) != 0) return 1;
    when("London", here.maximum);
    printf("%.1f%% covered Sun %.1f high\n", here.obscuration * 100, here.altitude * DEG);
    return 0;
}
```

`type` is a set of flags: test it with `&`, for example `EclipseType.Total`.
`lunarEclipseUT` finds lunar eclipses; one is visible wherever the Moon is above
the horizon, which `horizontal(Body.Moon, …)` tells you.

## Sunrise, sunset and twilight

Each search finds the next event after the given time.  Start from local midnight
to get the events of that day: London, 21 June 2026, in UT.

```text
Civil dawn 02:55
Sunrise 03:43
Sunset 20:21
```

**JavaScript**

```js
import { createEphemera, Body, RiseEvent, RiseFlag } from '@astrologer/ephemera';

const eph = await createEphemera();
const lon = -0.1278, lat = 51.5074;
const minute = (jd) => (jd === null ? 'none' : new Date((jd - 2440587.5) * 86400000).toISOString().slice(11, 16));
const midnight = eph.julianDate(2026, 6, 21) - 1 / 24;    // 00:00 in London is 23:00 UT

const twilight = { flags: RiseFlag.DiscCenter | RiseFlag.NoRefraction, horizonAlt: -6 };
console.log('Civil dawn', minute(eph.riseSet(Body.Sun, RiseEvent.Rise, midnight, lon, lat, 0, twilight)));
console.log('Sunrise', minute(eph.riseSet(Body.Sun, RiseEvent.Rise, midnight, lon, lat)));
console.log('Sunset', minute(eph.riseSet(Body.Sun, RiseEvent.Set, midnight, lon, lat)));
```

**Python**

```python
from datetime import datetime, timedelta, timezone
import ephemera as eph

def minute(jd):
    return "none" if jd is None else (datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(days=jd - 2440587.5)).strftime("%H:%M")

lon, lat = -0.1278, 51.5074
midnight = eph.julian_date(2026, 6, 21) - 1 / 24          # 00:00 in London is 23:00 UT

twilight = eph.RiseFlag.DISC_CENTER | eph.RiseFlag.NO_REFRACTION
print("Civil dawn", minute(eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, midnight, lon, lat, flags=twilight, horizon_alt=-6)))
print("Sunrise", minute(eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, midnight, lon, lat)))
print("Sunset", minute(eph.rise_set(eph.Body.SUN, eph.RiseEvent.SET, midnight, lon, lat)))
```

**Swift**

```swift
import Ephemera
import Foundation

func minute(_ jd: Double?) -> String {
    guard let jd else { return "none" }
    let text = ISO8601DateFormatter().string(from: Date(timeIntervalSince1970: (jd - 2440587.5) * 86400))
    return String(text.dropFirst(11).prefix(5))
}
let lon = -0.1278, lat = 51.5074
let midnight = Ephemera.julianDate(2026, 6, 21) - 1.0 / 24  // 00:00 in London is 23:00 UT

print("Civil dawn", minute(Ephemera.riseSet(.sun, event: .rise, jdUT: midnight, longitude: lon, latitude: lat,
                                            flags: [.discCenter, .noRefraction], horizonAlt: -6)))
print("Sunrise", minute(Ephemera.riseSet(.sun, event: .rise, jdUT: midnight, longitude: lon, latitude: lat)))
print("Sunset", minute(Ephemera.riseSet(.sun, event: .set, jdUT: midnight, longitude: lon, latitude: lat)))
```

**Kotlin**

```kotlin
import io.github.intellecat.ephemera.*
import java.time.Instant

fun minute(jd: Double?) =
    if (jd == null) "none" else Instant.ofEpochMilli(((jd - 2440587.5) * 86400000).toLong()).toString().substring(11, 16)

val lon = -0.1278
val lat = 51.5074
val midnight = Ephemera.julianDate(2026, 6, 21.0) - 1.0 / 24  // 00:00 in London is 23:00 UT

val twilight = RiseFlag.DISC_CENTER or RiseFlag.NO_REFRACTION
println("Civil dawn ${minute(Ephemera.riseSet(Body.SUN, RiseEvent.RISE, midnight, lon, lat, flags = twilight, horizonAlt = -6.0))}")
println("Sunrise ${minute(Ephemera.riseSet(Body.SUN, RiseEvent.RISE, midnight, lon, lat))}")
println("Sunset ${minute(Ephemera.riseSet(Body.SUN, RiseEvent.SET, midnight, lon, lat))}")
```

**C**

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

#define DEG (180.0 / 3.14159265358979323846)      /* the C API uses radians */

static void show(const char* name, int event, int flags, double altitude) {
    eph_observer london = {-0.1278 / DEG, 51.5074 / DEG, 0};
    double midnight = eph_julian_date(2026, 6, 21) - 1.0 / 24, jd;  /* 00:00 in London is 23:00 UT */
    if (eph_rise_set_ut(EPH_SUN, event, midnight, &london, flags, altitude / DEG, 0, 10, &jd) != 0) {
        printf("%s none\n", name);
        return;
    }
    int y, m;
    double d;
    eph_calendar_date(jd, &y, &m, &d);
    int minutes = (int)((d - (int)d) * 1440);
    printf("%s %02d:%02d\n", name, minutes / 60, minutes % 60);
}

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;
    show("Civil dawn", EPH_RISE, EPH_RISE_DISC_CENTER | EPH_RISE_NO_REFRACTION, -6);
    show("Sunrise", EPH_RISE, EPH_RISE_DISC_UPPER, 0);
    show("Sunset", EPH_SET, EPH_RISE_DISC_UPPER, 0);
    return 0;
}
```

The result is `null` (`None`, `nil`, 1 in C) where the Sun does not rise or set
that day.  Twilight is the Sun's centre at −6° (civil), −12° (nautical) or −18°
(astronomical), without refraction.  Any planet works, and `starRiseSet` does the
same for stars.

## Retrograde periods

`station` finds the next time a planet turns.  It takes and returns TT, so convert
both ways: Mercury in 2026.

```text
2026-02-26 turns retrograde
2026-03-20 turns direct
2026-06-29 turns retrograde
2026-07-23 turns direct
2026-10-24 turns retrograde
2026-11-13 turns direct
```

**JavaScript**

```js
import { createEphemera, Body } from '@astrologer/ephemera';

const eph = await createEphemera();
const isoDate = (jd) => new Date((jd - 2440587.5) * 86400000).toISOString().slice(0, 10);

let tt = eph.utToTt(eph.julianDate(2026, 1, 1));
const end = eph.utToTt(eph.julianDate(2027, 1, 1));
for (let s; (s = eph.station(Body.Mercury, tt)) && s.jd < end; tt = s.jd + 1)
  console.log(isoDate(eph.ttToUt(s.jd)), 'turns', s.turns);
```

**Python**

```python
from datetime import datetime, timedelta, timezone
import ephemera as eph

tt, end = eph.ut_to_tt(eph.julian_date(2026, 1, 1)), eph.ut_to_tt(eph.julian_date(2027, 1, 1))
while (s := eph.station(eph.Body.MERCURY, tt)) and s.jd < end:
    date = datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(days=eph.tt_to_ut(s.jd) - 2440587.5)
    print(date.date(), "turns", s.turns)
    tt = s.jd + 1
```

**Swift**

```swift
import Ephemera
import Foundation

let iso = ISO8601DateFormatter()
iso.formatOptions = [.withFullDate]

var tt = Ephemera.utToTT(Ephemera.julianDate(2026, 1, 1))
let end = Ephemera.utToTT(Ephemera.julianDate(2027, 1, 1))
while let s = Ephemera.station(.mercury, jdTT: tt), s.jd < end {
    let date = Date(timeIntervalSince1970: (Ephemera.ttToUT(s.jd) - 2440587.5) * 86400)
    print(iso.string(from: date), "turns", s.turnsRetrograde ? "retrograde" : "direct")
    tt = s.jd + 1
}
```

**Kotlin**

```kotlin
import io.github.intellecat.ephemera.*
import java.time.Instant

var tt = Ephemera.utToTt(Ephemera.julianDate(2026, 1, 1.0))
val end = Ephemera.utToTt(Ephemera.julianDate(2027, 1, 1.0))
while (true) {
    val s = Ephemera.station(Body.MERCURY, tt)?.takeIf { it.jd < end } ?: break
    val date = Instant.ofEpochMilli(((Ephemera.ttToUt(s.jd) - 2440587.5) * 86400000).toLong()).toString().take(10)
    println("$date turns ${if (s.turnsRetrograde) "retrograde" else "direct"}")
    tt = s.jd + 1
}
```

**C**

```c
#include <stdio.h>
#include "ephemeris/ephemeris.h"

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;
    double tt = eph_ut_to_tt(eph_julian_date(2026, 1, 1)), jd;
    const double end = eph_ut_to_tt(eph_julian_date(2027, 1, 1));
    int turns;
    while ((turns = eph_station(EPH_MERCURY, tt, +1, end - tt, &jd)) > 0) {
        int y, m;
        double d;
        eph_calendar_date(eph_tt_to_ut(jd), &y, &m, &d);
        printf("%d-%02d-%02d turns %s\n", y, m, (int)d, turns == 1 ? "retrograde" : "direct");
        tt = jd + 1;
    }
    return 0;
}
```
