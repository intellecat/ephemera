# Coming from Swiss Ephemeris

Ephemera is an MIT-licensed alternative to Swiss Ephemeris (`swisseph`,
`sweph`, `pyswisseph`).  It covers the same ground, but it is a new library
with its own API, not a drop-in replacement.  This page maps each `swe_`
function, flag and number to its counterpart, and lists the differences that
give a wrong chart without an error.

Planet positions agree with Swiss Ephemeris to about 0.002″ when you load the
[DE440 tables](data.md#getting-the-files), and to about 0.5″ with the data
built into the packages.

## Check these first

These mistakes run without an error and give wrong results:

1. **The numbers are different.** Planet `0` is the Sun in Swiss Ephemeris and
   Mercury here.  Ayanamsa `1` is Lahiri there and Fagan/Bradley here.  Never
   carry a stored number over: use the names, and convert saved data with the
   tables below.
2. **Longitude comes before latitude**, everywhere.  `swe_houses(jd, lat, lon, …)`
   becomes `houses(jd, lon, lat, …)`.
3. **Sidereal positions: subtract the nutation too.**
   `sidereal = longitude − ayanamsa − nutation in longitude` matches
   `SEFLG_SIDEREAL`.  Without the last term you are up to 19″ off.  Do the same
   for cusps and angles to match `swe_houses_ex` with that flag.
4. **UT and TT.** Positions and houses take UT, like the `_ut` functions.
   `phenomena`, `station`, `orbit`, `node_crossing` and the eclipse functions take
   TT, but each has a version for UT with `ut` in its name (`station_ut`; from
   1.4).  `ayanamsa` and `nutation` do as well with UT: within 0.0004″.
5. **Azimuth is measured from north**, clockwise.  `swe_azalt` measures from the
   south: add 180°.
6. **C uses radians.** The JavaScript, Python, Swift and Kotlin APIs use
   degrees; the C API uses radians throughout.
7. **There is no global state** for sidereal mode or observer: no
   `set_sid_mode`, no `set_topo`.  Pass the ayanamsa or the place to each call.
   Loaded data files are shared by the whole process.
8. **Cusps start at index 0** for house 1 in every language.  In C,
   `swe_houses` leaves index 0 unused; `pyswisseph` already starts at 0.
9. **A missing result is `null`, `None` or `nil`** (a non-zero return in C), not
   an exception and not a silent switch to a less precise model.
10. **Dates before 15 October 1582 are Julian calendar dates**, in both
    directions.  `swe_julday` takes the calendar as an argument, and
    `pyswisseph` assumes Gregorian unless told otherwise: the same old date is
    then 10 days apart in 1500.

## The same chart in both

The Sun, Moon and Mars, Placidus cusps and Lahiri sidereal longitudes for
London, 1 January 2026, 12:00 UT.

**Before** (Python, `pyswisseph`):

```python
import swisseph as swe

swe.set_ephe_path("/path/to/ephe")
jd = swe.julday(2026, 1, 1, 12.0)
flags = swe.FLG_SWIEPH | swe.FLG_SPEED

for planet in (swe.SUN, swe.MOON, swe.MARS):
    xx, _ = swe.calc_ut(jd, planet, flags)
    print(swe.get_planet_name(planet), xx[0], xx[3])        # longitude, speed

cusps, ascmc = swe.houses(jd, 51.5074, -0.1278, b"P")       # lat, lon
print("Asc", ascmc[0], "MC", ascmc[1], "2nd", cusps[1])

swe.set_sid_mode(swe.SIDM_LAHIRI)
print("sidereal Moon", swe.calc_ut(jd, swe.MOON, flags | swe.FLG_SIDEREAL)[0][0])
```

**After**, in Python:

```python
import ephemera as eph

jd = eph.julian_date(2026, 1, 1.5)                          # the hour is part of the day

for body in (eph.Body.SUN, eph.Body.MOON, eph.Body.MARS):
    p = eph.position(body, jd)
    print(eph.body_name(body), p.longitude, p.longitude_speed)

cusps = eph.houses(jd, -0.1278, 51.5074, eph.HouseSystem.PLACIDUS)  # lon, lat
angles = eph.house_angles(jd, -0.1278, 51.5074)
print("Asc", angles.ascendant, "MC", angles.mc, "2nd", cusps[1])

tt = eph.ut_to_tt(jd)
offset = eph.ayanamsa(eph.Ayanamsa.LAHIRI, tt) + eph.nutation(tt).longitude
print("sidereal Moon", (eph.position(eph.Body.MOON, jd).longitude - offset) % 360)
```

in JavaScript:

```js
import { createEphemera, Body, HouseSystem, Ayanamsa } from '@astrologer/ephemera';

const eph = await createEphemera();
const jd = eph.julianDate(2026, 1, 1.5);                    // the hour is part of the day

for (const body of [Body.Sun, Body.Moon, Body.Mars]) {
  const p = eph.position(body, jd);
  console.log(eph.bodyName(body), p.longitude, p.longitudeSpeed);
}

const cusps = eph.houses(jd, -0.1278, 51.5074, HouseSystem.Placidus);  // lon, lat
const angles = eph.houseAngles(jd, -0.1278, 51.5074);
console.log('Asc', angles.ascendant, 'MC', angles.mc, '2nd', cusps[1]);

const tt = eph.utToTt(jd);
const offset = eph.ayanamsa(Ayanamsa.Lahiri, tt) + eph.nutation(tt).longitude;
console.log('sidereal Moon', (eph.position(Body.Moon, jd).longitude - offset + 360) % 360);
```

and in C:

```c
#include <math.h>
#include <stdio.h>
#include "ephemeris/ephemeris.h"

#define DEG (180.0 / 3.14159265358979323846)

int main(void) {
    if (eph_load_file("data/eph-1as.bin") != 0) return 1;     /* once, at start-up */
    double jd = eph_julian_date(2026, 1, 1.5);                /* the hour is part of the day */

    const int bodies[] = {EPH_SUN, EPH_MOON, EPH_MARS};
    eph_position p;
    for (int i = 0; i < 3; ++i) {
        eph_position_apparent_ut(bodies[i], jd, &p);
        printf("%s %f %f\n", eph_body_name(bodies[i]), p.longitude * DEG, p.longitude_speed * DEG);
    }

    eph_observer london = {-0.1278 / DEG, 51.5074 / DEG, 0};  /* lon, lat, metres */
    double cusps[12];                                         /* cusps[0] is house 1 */
    eph_angles a;
    eph_houses(jd, &london, EPH_HOUSES_PLACIDUS, cusps);
    eph_house_angles(jd, &london, &a);
    printf("Asc %f MC %f 2nd %f\n", a.ascendant * DEG, a.mc * DEG, cusps[1] * DEG);

    double tt = eph_ut_to_tt(jd), dpsi, deps;
    eph_nutation(tt, &dpsi, &deps);
    eph_position_apparent_ut(EPH_MOON, jd, &p);
    double sidereal = (p.longitude - eph_ayanamsa(EPH_AYANAMSA_LAHIRI, tt) - dpsi) * DEG;
    printf("sidereal Moon %f\n", fmod(sidereal + 360.0, 360.0));
    return 0;
}
```

## Functions

Python names are the JavaScript names in snake_case (`housesInfo` is
`houses_info`).  Swift and Kotlin use the JavaScript names, with labelled
arguments in Swift.  In C the prefix is `eph_`.

| Swiss Ephemeris | JavaScript | C | Notes |
|---|---|---|---|
| `swe_set_ephe_path` | `loadData(bytes)` | `eph_load_file` | Load the files you want by name; Python's `download` fetches them.  See [data files](data.md) |
| `swe_close` | `unloadData()` | `eph_unload_data` | Rarely needed |
| `swe_calc_ut` | `position(body, jdUt)` | `eph_position_apparent_ut` | Always returns speeds |
| `swe_calc` | `positionTT(body, jdTt)` | `eph_position_apparent_tt` | |
| `swe_calc_ut` + `SEFLG_TOPOCTR` | `topocentric(body, jdUt, lon, lat, metres)` | `eph_position_topocentric_ut` | Replaces `swe_set_topo` |
| `swe_calc_ut` + `SEFLG_EQUATORIAL` | `eclipticToEquatorial(lon, lat, jdTt)` | `eph_ecliptic_to_equatorial` | Right ascension in degrees |
| `swe_calc_ut` + `SEFLG_HELCTR` | `heliocentric(body, jdTt)` | `eph_heliocentric_tt` | Geometric, mean equinox: `SEFLG_TRUEPOS \| SEFLG_NONUT` |
| `swe_houses`, `swe_houses_ex` | `houses`, `housesInfo` | `eph_houses` | `housesInfo` also tells you if a polar fallback was used |
| `ascmc[]` | `houseAngles` | `eph_house_angles` | Named: `ascendant`, `mc`, `armc`, `vertex`, … |
| `swe_house_pos` | `housePosition(cusps, longitude)` | `eph_house_position` | By longitude between the cusps; Swiss Ephemeris divides the house's space, so fractions differ |
| `swe_set_sid_mode` + `swe_get_ayanamsa_ut` | `ayanamsa(system, jdTt)` | `eph_ayanamsa` | No mode to set; TT, or UT within 0.0004″ |
| `SE_SIDM_USER` | `ayanamsaCustom(jdT0, value, jdTt)` | `eph_ayanamsa_custom` | |
| `swe_julday` | `julianDate(year, month, day)` | `eph_julian_date` | `day` carries the hour: 1.5 is noon |
| `swe_revjul` | `calendarDate(jd)` | `eph_calendar_date` | |
| `swe_utc_to_jd` | `utcToJd(…)` | `eph_utc_to_jd` | Returns TT and UT |
| `swe_deltat` | `utToTt(jd) − jd` | `eph_ut_to_tt` | In days; `deltaT(year)` gives seconds |
| `swe_sidtime` | `siderealTime(jdUt)` | `eph_sidereal_time` | Degrees, not hours |
| `swe_time_equ` | `equationOfTime(jdUt)` | `eph_equation_of_time` | Minutes in JavaScript and Python, days in C |
| `swe_rise_trans` | `riseSet(body, event, jdUt, lon, lat, metres)` | `eph_rise_set_ut` | `starRiseSet` for stars |
| `swe_azalt` | `horizontal(body, jdUt, lon, lat, metres)` | `eph_horizontal_ut` | Azimuth from north |
| `swe_refrac` | `refraction(altitude)` | `eph_refraction` | Returns the refraction to add |
| `swe_pheno_ut` | `phenomenaUT(body, jdUt)` | `eph_phenomena_ut` | Named fields |
| `swe_solcross_ut`, `swe_mooncross_ut` | `longitudeCrossing(body, lon, jdUt)` | `eph_longitude_crossing_ut` | Any body, forwards or backwards |
| `swe_helio_cross` | `heliocentricCrossing`, `heliocentricCrossingUT` | `eph_heliocentric_crossing`, `…_ut` | Geometric |
| `swe_mooncross_node` | `nodeCrossing(body, jdTt)`, `nodeCrossingUT(body, jdUt)` | `eph_node_crossing`, `…_ut` | |
| – | `stationUT(body, jdUt)` | `eph_station_ut` | Next retrograde or direct station |
| `swe_sol_eclipse_when_glob` | `solarEclipseUT(jdUt)` | `eph_solar_eclipse_next_ut` | Named fields instead of `tret[]` |
| `swe_sol_eclipse_when_loc` | `solarEclipseLocalUT(jdUt, lon, lat)` | `eph_solar_eclipse_local_ut` | |
| `swe_sol_eclipse_where`, `_how` | `solarEclipseWhereUT`, `solarEclipseHowUT` | `eph_solar_eclipse_where_ut`, `_how_ut` | |
| `swe_lun_eclipse_when` | `lunarEclipseUT(jdUt)` | `eph_lunar_eclipse_next_ut` | |
| `swe_lun_occult_when_glob` | `occultation(body, jdUt)`, `starOccultation(star, jdUt)` | `eph_occultation_next_ut`, `eph_star_occultation_next_ut` | From 1.3; `null` if none within `maxDays` |
| `swe_lun_occult_when_loc` | `occultationLocal(body, jdUt, lon, lat)`, `starOccultationLocal(…)` | `eph_occultation_local_ut`, `eph_star_occultation_local_ut` | From 1.3; daylight ones included, see `sunAltitude` |
| `swe_fixstar2_ut` | `starPosition(starFind(name), jdUt)` | `eph_star_position_apparent_ut` | 411 named stars; load `eph-stars.bin` |
| `swe_nod_aps_ut`, `swe_get_orbital_elements` | `orbitUT(body, jdUt, method)` | `eph_orbit_ut` | Elements in the ecliptic of date, longitude of perihelion |
| `swe_get_planet_name`, `swe_get_ayanamsa_name` | `bodyName`, `ayanamsaName` | `eph_body_name`, `eph_ayanamsa_name` | |
| `swe_split_deg` | `splitLongitude(longitude)` | `eph_split_longitude` | Sign, degrees, minutes, seconds |
| `swe_deg_midp` | `midpoint(a, b)` | `eph_midpoint` | |

**Not available:** `swe_gauquelin_sector`, `swe_lun_occult_where`,
heliacal events (`swe_heliacal_*`, `swe_vis_limit_mag`), planetary moons,
planetocentric positions (`swe_calc_pctr`), `swe_houses_armc`, fictitious bodies
other than the eight Uranian points, and asteroids outside the
[supplied files](data.md#getting-the-files).

## Flags

| Swiss Ephemeris | Ephemera |
|---|---|
| `SEFLG_SWIEPH`, `SEFLG_JPLEPH`, `SEFLG_MOSEPH` | None: the files you load decide |
| `SEFLG_SPEED` | None: speeds always come with the position |
| `SEFLG_SIDEREAL` | Subtract `ayanamsa` and the nutation in longitude yourself, as above |
| `SEFLG_TOPOCTR` | `topocentric` |
| `SEFLG_EQUATORIAL` | `eclipticToEquatorial` |
| `SEFLG_HELCTR` | `heliocentric` |
| `SEFLG_TRUEPOS \| SEFLG_NONUT \| SEFLG_NOABERR \| SEFLG_NOGDEFL` | `position(body, jd, { apparent: false })`; `eph_position_ut` in C |
| `SEFLG_J2000`, `SEFLG_ICRS`, `SEFLG_BARYCTR`, `SEFLG_XYZ` | Not available |

## Planets and points

| Swiss Ephemeris | Number there | Ephemera | Number here |
|---|---|---|---|
| `SE_SUN` | 0 | `Sun` | 9 |
| `SE_MOON` | 1 | `Moon` | 10 |
| `SE_MERCURY` | 2 | `Mercury` | 0 |
| `SE_VENUS` | 3 | `Venus` | 1 |
| `SE_MARS` | 4 | `Mars` | 3 |
| `SE_JUPITER` | 5 | `Jupiter` | 4 |
| `SE_SATURN` | 6 | `Saturn` | 5 |
| `SE_URANUS` | 7 | `Uranus` | 6 |
| `SE_NEPTUNE` | 8 | `Neptune` | 7 |
| `SE_PLUTO` | 9 | `Pluto` | 8 |
| `SE_MEAN_NODE` | 10 | `MeanNode` | 16 |
| `SE_TRUE_NODE` | 11 | `TrueNode` | 17 |
| `SE_MEAN_APOG` | 12 | `MeanLilith` | 18 |
| `SE_OSCU_APOG` | 13 | `OscuLilith` | 19 |
| `SE_EARTH` | 14 | `Earth` (heliocentric only) | 2 |
| `SE_CHIRON` | 15 | `Chiron` | 15 |
| `SE_CERES` … `SE_VESTA` | 17–20 | `Ceres`, `Pallas`, `Juno`, `Vesta` | 11–14 |
| `SE_CUPIDO` … `SE_POSEIDON` | 40–47 | `Cupido` … `Poseidon` | 20–27 |
| `SE_AST_OFFSET + n` | 10000 + n | `minorBody('Eros')` or `minorBody('433')` | from 1000 |

The names above are JavaScript's (`Body.MeanNode`).  C has `EPH_MEAN_NODE`,
Python and Kotlin `Body.MEAN_NODE`, Swift `.meanNode`.

The nodes, Lilith and Chiron agree to 0.4″.  The Uranian points
differ by 3–12″ in longitude and up to 1′ in latitude, because Ephemera
follows James Neely's published elements (see the
[guide](guide.md#uranian-points)).

## House systems

At the same place and time all of these agree with Swiss Ephemeris to 0.01″.

| Letter | Ephemera | Letter | Ephemera |
|---|---|---|---|
| `P` | `Placidus` | `X` | `Meridian` |
| `K` | `Koch` | `M` | `Morinus` |
| `O` | `Porphyry` | `F` | `Carter` |
| `R` | `Regiomontanus` | `H` | `Horizon` |
| `C` | `Campanus` | `U` | `Krusinski` |
| `B` | `Alcabitius` | `Y` | `APC` |
| `T` | `Topocentric` | `S` | `Sripati` |
| `W` | `WholeSign` | `L` | `PullenSD` |
| `A`, `E` | `Equal` | `Q` | `PullenSR` |
| `V` | `Vehlow` | `I`, `i` | `Sunshine` |
| `D` | `EqualMC` | `G` | Not available |
| `N` | `EqualAries` | | |

Inside the polar circles Placidus and Koch are undefined in both libraries.
Ephemera returns Porphyry cusps and sets `fallback` in `housesInfo`; in C
`eph_houses` returns 1.

## Ayanamsas

| `SE_SIDM_` | Number there | Ephemera | Number here |
|---|---|---|---|
| `FAGAN_BRADLEY` | 0 | `FaganBradley` | 1 |
| `LAHIRI` | 1 | `Lahiri` | 0 |
| `DELUCE` | 2 | `DeLuce` | 5 |
| `RAMAN` | 3 | `Raman` | 2 |
| `USHASHASHI` | 4 | `UshaShashi` | 6 |
| `KRISHNAMURTI` | 5 | `Krishnamurti` | 3 |
| `DJWHAL_KHUL` | 6 | `DjwhalKhul` | 7 |
| `YUKTESHWAR` | 7 | `Yukteshwar` | 4 |
| `JN_BHASIN` | 8 | `JnBhasin` | 8 |
| `BABYL_KUGLER1` | 9 | `BabylonianKugler1` | 9 |
| `BABYL_KUGLER2` | 10 | `BabylonianKugler2` | 10 |
| `BABYL_KUGLER3` | 11 | `BabylonianKugler3` | 11 |
| `BABYL_HUBER` | 12 | `BabylonianHuber` | 12 |
| `BABYL_ETPSC` | 13 | `BabylonianEtaPiscium` | 13 |
| `ALDEBARAN_15TAU` | 14 | `BabylonianAldebaran` | 14 |
| `HIPPARCHOS` | 15 | `Hipparchos` | 15 |
| `SASSANIAN` | 16 | `Sassanian` | 16 |
| `GALCENT_0SAG` | 17 | `GalacticCenter` | 39 |
| `J2000` | 18 | `J2000` | 17 |
| `J1900` | 19 | `J1900` | 18 |
| `B1950` | 20 | `B1950` | 19 |
| `SURYASIDDHANTA` | 21 | `Suryasiddhanta` | 20 |
| `SURYASIDDHANTA_MSUN` | 22 | `SuryasiddhantaMeanSun` | 21 |
| `ARYABHATA` | 23 | `Aryabhata` | 22 |
| `ARYABHATA_MSUN` | 24 | `AryabhataMeanSun` | 23 |
| `SS_REVATI` | 25 | `SsRevati` | 24 |
| `SS_CITRA` | 26 | `SsCitra` | 25 |
| `TRUE_CITRA` | 27 | `TrueCitra` | 35 |
| `TRUE_REVATI` | 28 | `TrueRevati` | 36 |
| `TRUE_PUSHYA` | 29 | `TruePushya` | 37 |
| `GALCENT_RGILBRAND` | 30 | `GalacticCenterBrand` | 40 |
| `GALALIGN_MARDYKS` | 34 | `Skydram` | 26 |
| `TRUE_MULA` | 35 | `TrueMula` | 38 |
| `ARYABHATA_522` | 37 | `Aryabhata522` | 27 |
| `BABYL_BRITTON` | 38 | `BabylonianBritton` | 28 |
| `GALCENT_COCHRANE` | 40 | `GalacticCenterCochrane` | 41 |
| `GALEQU_FIORENZA` | 41 | `GalacticEquatorFiorenza` | 29 |
| `VALENS_MOON` | 42 | `VettiusValens` | 30 |
| `LAHIRI_1940` | 43 | `Lahiri1940` | 31 |
| `LAHIRI_VP285` | 44 | `LahiriVp285` | 32 |
| `KRISHNAMURTI_VP291` | 45 | `KrishnamurtiSenthilathiban` | 33 |
| `LAHIRI_ICRC` | 46 | `LahiriIcrc` | 34 |

Not available: `GALEQU_IAU1958` (31), `GALEQU_TRUE` (32), `GALEQU_MULA` (33),
`GALCENT_MULA_WILHELM` (36) and `TRUE_SHEORAN` (39).  Any of them can be
approximated with `ayanamsaCustom`.  The `True…` and `GalacticCenter…` systems need
`eph-stars.bin`.

## Small differences to expect

- **Rise and set** differ by about a second, eclipse maxima by a few seconds.
- **UT dates in the future** differ slightly, because each library predicts ΔT
  its own way: up to 2.4″ for the Moon by 2100.
- **`swe_mooncross_node_ut`** returns its time in TT although its name says UT
  (version 2.10.03), so it differs from ours by ΔT, 69 seconds in 2026.
- **Sidereal searches** (`longitudeCrossing` with an ayanamsa) agree within a
  second since 1.2.2.  Earlier versions left the nutation in, and sidereal solar
  returns could be 8 minutes off.  For a return, compute the natal sidereal
  longitude with the nutation removed too.
- **Outside 1550–2650** load the [DE441 tables](data.md#getting-the-files).
  Without them positions come from a less precise series, and Pluto returns
  nothing.  Far from the present the two libraries also differ in ΔT and
  precession: see [accuracy](accuracy.md#compared-with-swiss-ephemeris).

## Licence

Ephemera is MIT-licensed: closed-source and commercial use is free, with no
AGPL terms.  It contains no Swiss Ephemeris code or data.
