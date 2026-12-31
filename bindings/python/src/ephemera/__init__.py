"""Ephemera: a pocket-sized, MIT-licensed ephemeris for astrology and astronomy.

    import ephemera as eph

    jd = eph.julian_date(2026, 1, 1.5)               # 1 Jan 2026, 12:00 UT
    moon = eph.position(eph.Body.MOON, jd)           # degrees, AU, per day
    cusps = eph.houses(jd, -0.1278, 51.5074, eph.HouseSystem.PLACIDUS)
    lahiri = eph.ayanamsa(eph.Ayanamsa.LAHIRI, jd)

The 1" planetary series with Chiron (1550-2650) is built in.  More data
files come with the package (``load_package_data('stars')``) or are
downloaded (``download('de440', 1900, 2100)``).

Angles are degrees, distances AU, times Julian days (UT or TT as named);
calls that find nothing return None.  The data loaded is shared by the
whole process: load files before computing from several threads.
"""

from __future__ import annotations

import datetime as _dt
import math
import os
from ctypes import byref, c_double, c_int
from dataclasses import dataclass
from enum import IntEnum, IntFlag
from typing import List, NamedTuple, Optional, Set, Union

from . import _native as _n
from ._native import lib as _lib

__version__ = "1.4.0"

DEG = 180.0 / math.pi
_RAD = math.pi / 180.0
MINOR_BASE = 1000
"""Body id of the first loaded minor planet (``minor_body`` gives the id)."""


class Body(IntEnum):
    MERCURY = 0
    VENUS = 1
    EARTH = 2
    MARS = 3
    JUPITER = 4
    SATURN = 5
    URANUS = 6
    NEPTUNE = 7
    PLUTO = 8
    SUN = 9
    MOON = 10
    CERES = 11
    PALLAS = 12
    JUNO = 13
    VESTA = 14
    CHIRON = 15
    MEAN_NODE = 16
    TRUE_NODE = 17
    MEAN_LILITH = 18
    OSCU_LILITH = 19
    # The Hamburg school's Uranian points (Witte, Sieggrün).
    CUPIDO = 20
    HADES = 21
    ZEUS = 22
    KRONOS = 23
    APOLLON = 24
    ADMETOS = 25
    VULKANUS = 26
    POSEIDON = 27


class Ayanamsa(IntEnum):
    LAHIRI = 0
    FAGAN_BRADLEY = 1
    RAMAN = 2
    KRISHNAMURTI = 3
    YUKTESHWAR = 4
    DE_LUCE = 5
    USHA_SHASHI = 6
    DJWHAL_KHUL = 7
    JN_BHASIN = 8
    BABYLONIAN_KUGLER1 = 9
    BABYLONIAN_KUGLER2 = 10
    BABYLONIAN_KUGLER3 = 11
    BABYLONIAN_HUBER = 12
    BABYLONIAN_ETA_PISCIUM = 13
    BABYLONIAN_ALDEBARAN = 14
    HIPPARCHOS = 15
    SASSANIAN = 16
    J2000 = 17
    J1900 = 18
    B1950 = 19
    SURYASIDDHANTA = 20
    SURYASIDDHANTA_MEAN_SUN = 21
    ARYABHATA = 22
    ARYABHATA_MEAN_SUN = 23
    SS_REVATI = 24
    SS_CITRA = 25
    SKYDRAM = 26
    ARYABHATA_522 = 27
    BABYLONIAN_BRITTON = 28
    GALACTIC_EQUATOR_FIORENZA = 29
    VETTIUS_VALENS = 30
    LAHIRI_1940 = 31
    LAHIRI_VP285 = 32
    KRISHNAMURTI_SENTHILATHIBAN = 33
    LAHIRI_ICRC = 34
    # Star-based (need the stars: load_package_data('stars')).
    TRUE_CITRA = 35
    TRUE_REVATI = 36
    TRUE_PUSHYA = 37
    TRUE_MULA = 38
    GALACTIC_CENTER = 39
    GALACTIC_CENTER_BRAND = 40
    GALACTIC_CENTER_COCHRANE = 41


class HouseSystem(IntEnum):
    WHOLE_SIGN = 0
    EQUAL = 1
    PORPHYRY = 2
    PLACIDUS = 3
    KOCH = 4
    REGIOMONTANUS = 5
    CAMPANUS = 6
    ALCABITIUS = 7
    TOPOCENTRIC = 8
    VEHLOW = 9
    EQUAL_MC = 10
    EQUAL_ARIES = 11
    MERIDIAN = 12
    MORINUS = 13
    CARTER = 14
    HORIZON = 15
    KRUSINSKI = 16
    APC = 17
    SRIPATI = 18
    PULLEN_SD = 19
    PULLEN_SR = 20
    SUNSHINE = 21


class OrbitMethod(IntEnum):
    MEAN = 0
    """Secular mean elements (Simon et al. 1994 / Meeus ch. 31): Mercury..Neptune."""
    OSCULATING = 1
    """From the position and velocity: the planets but the Earth, Pluto, minor bodies."""


class DataContents(IntFlag):
    SERIES = 1
    TABLES = 2
    ASTEROIDS = 4
    MINOR = 8
    STARS = 16


class EclipseType(IntFlag):
    TOTAL = 1
    ANNULAR = 2
    HYBRID = 4
    PARTIAL = 8
    PENUMBRAL = 16
    NON_CENTRAL = 32


class RiseEvent(IntEnum):
    RISE = 0
    SET = 1
    UPPER_TRANSIT = 2
    LOWER_TRANSIT = 3


class RiseFlag(IntFlag):
    DISC_UPPER = 0
    DISC_CENTER = 1
    DISC_LOWER = 2
    NO_REFRACTION = 4


# ---- results ---------------------------------------------------------------


@dataclass(frozen=True)
class Position:
    longitude: float
    latitude: float
    distance: float
    longitude_speed: float
    latitude_speed: float
    distance_speed: float

    @property
    def retrograde(self) -> bool:
        return self.longitude_speed < 0


class CalendarDate(NamedTuple):
    year: int
    month: int
    day: float  # with the fraction of the day


class JulianDates(NamedTuple):
    jd_tt: float
    jd_ut: float


class Nutation(NamedTuple):
    longitude: float
    obliquity: float


class Equatorial(NamedTuple):
    right_ascension: float
    declination: float


class EquatorialSpeed(NamedTuple):
    right_ascension: float
    declination: float
    right_ascension_speed: float
    declination_speed: float


class Horizontal(NamedTuple):
    azimuth: float
    altitude: float
    apparent_altitude: float


class Heliocentric(NamedTuple):
    longitude: float
    latitude: float
    distance: float


class AscMc(NamedTuple):
    asc: float
    mc: float


class HousesInfo(NamedTuple):
    cusps: List[float]
    fallback: bool  # the system is undefined here (polar): Porphyry was used


@dataclass(frozen=True)
class HouseAngles:
    ascendant: float
    mc: float
    armc: float
    vertex: float
    equatorial_ascendant: float
    co_ascendant_koch: float
    co_ascendant_munkasey: float
    polar_ascendant: float


@dataclass(frozen=True)
class Phenomena:
    phase_angle: float
    phase: float  # illuminated fraction, 0..1
    elongation: float
    diameter: float
    magnitude: float


class CustomAyanamsa(NamedTuple):
    """A user-defined ayanamsa: its value (degrees) at a TT Julian day."""
    jd_t0: float
    value_at_t0: float


class NodeCrossing(NamedTuple):
    jd: float
    node: str  # 'ascending' or 'descending'
    longitude: float


class Station(NamedTuple):
    jd: float
    turns: str  # 'retrograde' or 'direct'


@dataclass(frozen=True)
class OrbitPoints:
    ascending_node: Position
    descending_node: Position
    perihelion: Position
    aphelion: Position


@dataclass(frozen=True)
class Orbit:
    """A heliocentric orbit, mean ecliptic and equinox of date."""
    semi_major_axis: float
    eccentricity: float
    inclination: float
    node: float
    perihelion: float
    heliocentric: OrbitPoints
    geocentric: OrbitPoints


@dataclass(frozen=True)
class SolarEclipse:
    """Times are TT Julian days (or UT for *_ut); 0 marks a phase that does not occur."""
    type: EclipseType
    maximum: float
    gamma: float
    magnitude: float
    latitude: float
    longitude: float
    saros: int
    saros_member: int
    partial_begin: float
    partial_end: float
    central_begin: float
    central_end: float
    center_line_begin: float
    center_line_end: float
    core_diameter_km: float


@dataclass(frozen=True)
class LocalSolarEclipse:
    type: EclipseType
    maximum: float
    first_contact: float
    second_contact: float
    third_contact: float
    fourth_contact: float
    magnitude: float
    obscuration: float
    altitude: float  # true Sun altitude at maximum, degrees
    azimuth: float   # Sun azimuth clockwise from north at maximum, degrees
    saros: int
    saros_member: int
    sunrise: float
    sunset: float
    partial_visible: bool
    max_visible: bool


@dataclass(frozen=True)
class LocalEclipseState:
    type: EclipseType  # 0: none
    magnitude: float
    obscuration: float
    altitude: float
    azimuth: float


@dataclass(frozen=True)
class LunarEclipse:
    type: EclipseType
    maximum: float
    gamma: float
    umbral_magnitude: float
    penumbral_magnitude: float
    saros: int
    saros_member: int
    penumbral_begin: float
    penumbral_end: float
    partial_begin: float
    partial_end: float
    total_begin: float
    total_end: float


@dataclass(frozen=True)
class Occultation:
    """The Moon hides a planet or a star, seen from anywhere; UT."""
    maximum: float     # the Moon's shadow axis nearest the Earth's centre
    begin: float       # first and last contact anywhere on the Earth
    end: float
    latitude: float    # where it is central, or nearest to it
    longitude: float
    gamma: float       # axis distance from the Earth's centre, Earth radii


@dataclass(frozen=True)
class LocalOccultation:
    """An occultation seen from a place; UT."""
    type: EclipseType      # TOTAL, or PARTIAL when a planet is only grazed
    maximum: float
    first_contact: float   # the disappearance begins (planets) ...
    second_contact: float  # ... and is complete; the same for a star
    third_contact: float   # the reappearance begins ...
    fourth_contact: float  # ... and is complete
    magnitude: float       # fraction of the planet's diameter covered
    altitude: float        # of the body at maximum
    azimuth: float
    sun_altitude: float    # at maximum: above 0 it is daylight
    begin_visible: bool    # the body is above the horizon at first contact ...
    end_visible: bool      # ... and at fourth contact


class GeoPoint(NamedTuple):
    latitude: float
    longitude: float
    core_diameter_km: float = 0.0


class DataFile(NamedTuple):
    """A loaded data file.  ``jd_begin`` and ``jd_end`` (TT) are the dates it
    covers, 0 for stars; a series (the built-in data) is less accurate outside
    them, and the other files give nothing outside."""
    contents: DataContents
    jd_begin: float
    jd_end: float
    size: int  # bytes
    description: str


class MinorPlanet(NamedTuple):
    body: int
    number: int
    name: str


class SplitLongitude(NamedTuple):
    sign: int  # 0 = Aries .. 11 = Pisces
    degrees: int
    minutes: int
    seconds: float


# ---- helpers -----------------------------------------------------------------



def _position(p: _n.Position) -> Position:
    return Position(p.longitude * DEG, p.latitude * DEG, p.distance,
                    p.longitude_speed * DEG, p.latitude_speed * DEG, p.distance_speed)


def _observer(lon: float, lat: float, elevation: float = 0.0) -> _n.Observer:
    return _n.Observer(lon * _RAD, lat * _RAD, elevation)


def _str(b: Optional[bytes]) -> str:
    return b.decode("utf-8") if b else ""


def native_version() -> str:
    """The native library's version, e.g. "1.0.0" (__version__ is this package's)."""
    return _str(_lib.eph_version())


# ---- data files -------------------------------------------------------------

PACKAGE_DATA = ("1as", "1as-chiron", "01as", "01as-chiron", "chiron", "asteroids", "stars")
"""Data files shipped in the package (data/eph-<name>.bin)."""


def data_path(name: str) -> str:
    """Path of a packaged data file, e.g. ``data_path('stars')``."""
    if name not in PACKAGE_DATA:
        raise ValueError(f"unknown data file {name!r}; packaged: {', '.join(PACKAGE_DATA)}")
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", f"eph-{name}.bin")


def load_data(source: Union[bytes, bytearray, memoryview, str, os.PathLike]) -> bool:
    """Load a data file from its bytes or a path; False if it is rejected.
    Later files override what earlier ones provide."""
    if isinstance(source, (bytes, bytearray, memoryview)):
        data = bytes(source)
        return _lib.eph_load_data(data, len(data)) == 0  # the library copies it
    return _lib.eph_load_file(os.fsencode(source)) == 0


def load_package_data(*names: str) -> None:
    """Load packaged data files: '01as', 'chiron', 'asteroids', 'stars', ..."""
    for name in names:
        if not load_data(data_path(name)):
            raise ValueError(f"cannot load data file {name!r}")


def unload_data() -> None:
    """Unload every data file (the built-in data too; see load_embedded)."""
    _lib.eph_unload_data()
    _downloads_loaded.clear()


def load_embedded() -> bool:
    """Reload the built-in data (the 1" series with Chiron)."""
    return _lib.eph_load_embedded() == 0


def data_files() -> List[DataFile]:
    """The data files loaded, built-in data included, in load order: what each
    holds, the dates it covers, its size and description."""
    out, f = [], _n.DataFile()
    for i in range(_lib.eph_data_file_count()):
        _lib.eph_data_file_info(i, byref(f))
        out.append(DataFile(DataContents(f.contents), f.jd_begin, f.jd_end, int(f.size),
                            _str(_lib.eph_data_file_description(i))))
    return out


_downloads_loaded: Set[str] = set()


def download(data: str, from_year: Optional[int] = None, to_year: Optional[int] = None, *,
             load: bool = True, cache_dir: Union[None, str, os.PathLike] = None) -> List[str]:
    """Download data files, keep them in a cache folder and load them.

    ``data`` is 'de440' (1550-2650), 'de441' (-13000 to 17000 outside it),
    'minor' (180 minor planets) or 'minor-1000' (numbers 1-1000).  For the
    first two, only the files covering ``from_year`` up to the start of
    ``to_year`` are fetched, 0.5 MB per century of DE440 and 3.7 MB per
    millennium of DE441; years are astronomical (0 is 1 BC).

        download('de440', 1900, 2100)

    Files already in the cache are checked and not fetched again; files
    already loaded by this function are not loaded twice.  ``load=False`` only
    fills the cache.  The folder is ``cache_dir``, else the EPHEMERA_CACHE
    environment variable, else the user's cache folder.  Returns the paths;
    raises ValueError for unknown data or years without files, and OSError if
    a file cannot be fetched."""
    from . import _download
    paths = _download.fetch(data, from_year, to_year, cache_dir)
    if load:
        for path in paths:
            name = os.path.basename(path)
            if name in _downloads_loaded:
                continue
            if not load_data(path):
                raise OSError(f"cannot load {path}")
            _downloads_loaded.add(name)
    return paths


# ---- time --------------------------------------------------------------------


def julian_date(year: int, month: int, day: float) -> float:
    """Julian day of a calendar date (Gregorian; Julian before 1582-10-15);
    ``day`` carries the fraction of the day (1.5 = noon)."""
    return _lib.eph_julian_date(year, month, day)


def calendar_date(jd: float) -> CalendarDate:
    y, m, d = c_int(), c_int(), c_double()
    _lib.eph_calendar_date(jd, byref(y), byref(m), byref(d))
    return CalendarDate(y.value, m.value, d.value)


def delta_t(year: float) -> float:
    """TT - UT, seconds."""
    return _lib.eph_delta_t(year)


def ut_to_tt(jd_ut: float) -> float:
    """UT to TT, Delta-T taken at the date."""
    return _lib.eph_ut_to_tt(jd_ut)


def tt_to_ut(jd_tt: float) -> float:
    return _lib.eph_tt_to_ut(jd_tt)


def utc_to_jd(year: Union[int, _dt.datetime], month: int = 1, day: int = 1, hour: int = 0,
              minute: int = 0, second: float = 0.0) -> Optional[JulianDates]:
    """Civil UTC (leap seconds from 1972) to TT and UT Julian days; None for an
    invalid date.  Also takes a datetime: an aware one is converted to UTC, a
    naive one is taken as UTC.  (Year, month and day are in the library's
    calendar, Julian before 15 October 1582; a datetime is proleptic Gregorian
    and is converted to it.)"""
    if isinstance(year, _dt.datetime):
        t = year
        if t.tzinfo is not None:
            t = t.astimezone(_dt.timezone.utc)
        # The datetime's day in the library's calendar (they differ before 1582).
        c = calendar_date(t.toordinal() + 1721424.5)
        year, month, day, hour, minute = c.year, c.month, int(round(c.day)), t.hour, t.minute
        second = t.second + t.microsecond / 1e6
    tt, ut = c_double(), c_double()
    if _lib.eph_utc_to_jd(year, month, day, hour, minute, second, byref(tt), byref(ut)) != 0:
        return None
    return JulianDates(tt.value, ut.value)


def tdb_minus_tt(jd_tt: float) -> float:
    """TDB - TT, seconds."""
    return _lib.eph_tdb_minus_tt(jd_tt)


def sidereal_time(jd_ut: float) -> float:
    """Greenwich apparent sidereal time (IAU 2006), degrees."""
    return _lib.eph_sidereal_time(jd_ut) * DEG


def equation_of_time(jd_ut: float) -> Optional[float]:
    """Apparent minus mean solar time, minutes; None without the Sun's data."""
    e = c_double()
    return e.value * 1440.0 if _lib.eph_equation_of_time(jd_ut, byref(e)) == 0 else None


# ---- frames ----------------------------------------------------------------


def mean_obliquity(jd_tt: float) -> float:
    """Mean obliquity of the ecliptic (IAU 2006), degrees."""
    return _lib.eph_mean_obliquity(jd_tt) * DEG


def true_obliquity(jd_tt: float) -> float:
    """True obliquity of the ecliptic (mean + nutation), degrees."""
    return _lib.eph_true_obliquity(jd_tt) * DEG


def nutation(jd_tt: float) -> Nutation:
    """Nutation in longitude and obliquity (IAU 2000B), degrees."""
    dpsi, deps = c_double(), c_double()
    _lib.eph_nutation(jd_tt, byref(dpsi), byref(deps))
    return Nutation(dpsi.value * DEG, deps.value * DEG)


def ecliptic_to_equatorial(lon: float, lat: float, jd_tt: float) -> Equatorial:
    """Apparent ecliptic to equatorial coordinates (true obliquity), degrees."""
    ra, dec = c_double(), c_double()
    _lib.eph_ecliptic_to_equatorial(lon * _RAD, lat * _RAD, jd_tt, byref(ra), byref(dec))
    return Equatorial(ra.value * DEG, dec.value * DEG)


def ecliptic_to_equatorial_speed(lon: float, lat: float, lon_speed: float,
                                 lat_speed: float, jd_tt: float) -> EquatorialSpeed:
    """Apparent ecliptic + daily speeds to equatorial RA/Dec + daily speeds (deg, deg/day)."""
    ra, dec, ras, decs = c_double(), c_double(), c_double(), c_double()
    _lib.eph_ecliptic_to_equatorial_speed(
        lon * _RAD, lat * _RAD, lon_speed * _RAD, lat_speed * _RAD, jd_tt,
        byref(ra), byref(dec), byref(ras), byref(decs))
    return EquatorialSpeed(ra.value * DEG, dec.value * DEG, ras.value * DEG, decs.value * DEG)


def refraction(true_altitude: float, pressure_hpa: float = 1013.25, temp_c: float = 10.0) -> float:
    """Atmospheric refraction (degrees) to add to true altitude (Saemundsson 1986)."""
    return _lib.eph_refraction(true_altitude * _RAD, pressure_hpa, temp_c) * DEG


def equatorial_to_horizontal(ra: float, dec: float, jd_ut: float,
                             lon: float, lat: float) -> tuple[float, float]:
    """Equatorial RA/Dec to horizontal (azimuth, true_altitude) in degrees."""
    az, alt = c_double(), c_double()
    obs = _observer(lon, lat)
    _lib.eph_equatorial_to_horizontal(ra * _RAD, dec * _RAD, jd_ut, byref(obs), byref(az), byref(alt))
    return (az.value * DEG, alt.value * DEG)


def horizontal(body: int, jd_ut: float, lon: float, lat: float, elevation: float = 0.0,
               pressure_hpa: float = 1013.25, temp_c: float = 10.0) -> Optional[Horizontal]:
    """Topocentric horizontal coordinates (azimuth, altitude, apparent_altitude), degrees."""
    out = _n.Horizontal()
    obs = _observer(lon, lat, elevation)
    rc = _lib.eph_horizontal_ut(body, jd_ut,
                                byref(obs), pressure_hpa, temp_c, byref(out))
    return Horizontal(out.azimuth * DEG, out.altitude * DEG, out.apparent_altitude * DEG) if rc == 0 else None


def star_horizontal(index: int, jd_ut: float, lon: float, lat: float, elevation: float = 0.0,
                    pressure_hpa: float = 1013.25, temp_c: float = 10.0) -> Optional[Horizontal]:
    """Horizontal coordinates of a catalogue star (azimuth, altitude, apparent_altitude), degrees."""
    out = _n.Horizontal()
    obs = _observer(lon, lat, elevation)
    rc = _lib.eph_star_horizontal_ut(index, jd_ut,
                                     byref(obs), pressure_hpa, temp_c, byref(out))
    return Horizontal(out.azimuth * DEG, out.altitude * DEG, out.apparent_altitude * DEG) if rc == 0 else None


def rise_set(body: int, event: int, jd_ut: float, lon: float, lat: float, elevation: float = 0.0,
             flags: int = RiseFlag.DISC_UPPER, horizon_alt: float = 0.0,
             pressure_hpa: float = 1013.25, temp_c: float = 10.0) -> Optional[float]:
    """Next rise, set, or transit after jd_ut (UT in and out); None if circumpolar/never rises.

    For twilight pass horizon_alt=-6/-12/-18 with
    flags=RiseFlag.DISC_CENTER | RiseFlag.NO_REFRACTION (the definitions use the
    Sun's centre, geometric; the default upper limb + refraction gives dawn
    minutes early)."""
    out = c_double()
    obs = _observer(lon, lat, elevation)
    rc = _lib.eph_rise_set_ut(body, int(event), jd_ut, byref(obs), int(flags),
                              horizon_alt * _RAD, pressure_hpa, temp_c, byref(out))
    return out.value if rc == 0 else None


def star_rise_set(index: int, event: int, jd_ut: float, lon: float, lat: float, elevation: float = 0.0,
                  flags: int = RiseFlag.DISC_CENTER, horizon_alt: float = 0.0,
                  pressure_hpa: float = 1013.25, temp_c: float = 10.0) -> Optional[float]:
    """Next rise, set, or transit of a catalogue star after jd_ut (UT in and out)."""
    out = c_double()
    obs = _observer(lon, lat, elevation)
    rc = _lib.eph_star_rise_set_ut(index, int(event), jd_ut, byref(obs), int(flags),
                                   horizon_alt * _RAD, pressure_hpa, temp_c, byref(out))
    return out.value if rc == 0 else None


# ---- positions ---------------------------------------------------------------


def position(body: int, jd_ut: float, apparent: bool = True) -> Optional[Position]:
    """Geocentric ecliptic position of date for a UT Julian day, apparent by
    default; None without data."""
    out = _n.Position()
    fn = _lib.eph_position_apparent_ut if apparent else _lib.eph_position_ut
    rc = fn(body, jd_ut, byref(out))
    return _position(out) if rc == 0 else None


def position_tt(body: int, jd_tt: float, apparent: bool = True) -> Optional[Position]:
    out = _n.Position()
    fn = _lib.eph_position_apparent_tt if apparent else _lib.eph_position_tt
    return _position(out) if fn(body, jd_tt, byref(out)) == 0 else None


def _heliocentric(fn, body: int, jd: float) -> Optional[Heliocentric]:
    lon, lat, dist = c_double(), c_double(), c_double()
    if fn(body, jd, byref(lon), byref(lat), byref(dist)) != 0:
        return None
    return Heliocentric(lon.value * DEG, lat.value * DEG, dist.value)


def heliocentric(body: int, jd_tt: float) -> Optional[Heliocentric]:
    """Heliocentric ecliptic of date; None for the Sun, the Moon or without data."""
    return _heliocentric(_lib.eph_heliocentric_tt, body, jd_tt)


def heliocentric_ut(body: int, jd_ut: float) -> Optional[Heliocentric]:
    """heliocentric() for a UT date."""
    return _heliocentric(_lib.eph_heliocentric_ut, body, jd_ut)


def body_name(body: int) -> str:
    """'Sun', 'Moon', ... (minor planets: their names)."""
    if body >= MINOR_BASE:
        return minor_name(body)
    return _str(_lib.eph_body_name(body))


def topocentric(body: int, jd_ut: float, lon: float, lat: float, elevation: float = 0.0) -> Optional[Position]:
    """Apparent position seen from a place (east longitude, latitude in degrees,
    elevation in metres)."""
    out = _n.Position()
    obs = _observer(lon, lat, elevation)
    rc = _lib.eph_position_topocentric_ut(body, jd_ut,
                                          byref(obs), byref(out))
    return _position(out) if rc == 0 else None


# ---- houses ------------------------------------------------------------------


def asc_mc(jd_ut: float, lon: float, lat: float) -> AscMc:
    asc, mc = c_double(), c_double()
    obs = _observer(lon, lat)
    _lib.eph_asc_mc(jd_ut, byref(obs), byref(asc), byref(mc))
    return AscMc(asc.value * DEG, mc.value * DEG)


def houses_info(jd_ut: float, lon: float, lat: float,
                system: int = HouseSystem.PORPHYRY) -> Optional[HousesInfo]:
    """The twelve cusps, and whether the system is undefined at this latitude
    (Placidus, Koch, Alcabitius inside the polar circles: Porphyry is used)."""
    cusps = (c_double * 12)()
    obs = _observer(lon, lat)
    rc = _lib.eph_houses(jd_ut, byref(obs), system, cusps)
    if rc < 0:
        return None
    return HousesInfo([c * DEG for c in cusps], rc == 1)


def houses(jd_ut: float, lon: float, lat: float,
           system: int = HouseSystem.PORPHYRY) -> Optional[List[float]]:
    """Twelve cusps (degrees); None on bad arguments."""
    info = houses_info(jd_ut, lon, lat, system)
    return info.cusps if info else None


def house_angles(jd_ut: float, lon: float, lat: float) -> HouseAngles:
    """Ascendant, MC, ARMC, Vertex, equatorial Ascendant, co-Ascendants and
    polar Ascendant, degrees."""
    out = _n.Angles()
    obs = _observer(lon, lat)
    _lib.eph_house_angles(jd_ut, byref(obs), byref(out))
    return HouseAngles(*(getattr(out, f) * DEG for f in HouseAngles.__dataclass_fields__))


def house_position(cusps: List[float], lon: float) -> float:
    """House 1.0 .. 12.999 of a longitude, given cusps from houses()."""
    arr = (c_double * 12)(*(c * _RAD for c in cusps))
    return _lib.eph_house_position(arr, lon * _RAD)


# ---- phenomena -----------------------------------------------------------------


def _phenomena(fn, body: int, jd: float) -> Optional[Phenomena]:
    out = _n.Phenomena()
    if fn(body, jd, byref(out)) != 0:
        return None
    return Phenomena(out.phase_angle * DEG, out.phase, out.elongation * DEG,
                     out.diameter * DEG, out.magnitude)


def phenomena(body: int, jd_tt: float) -> Optional[Phenomena]:
    """Phase angle, illuminated fraction, elongation, apparent diameter
    (degrees) and visual magnitude; None without data."""
    return _phenomena(_lib.eph_phenomena_tt, body, jd_tt)


def phenomena_ut(body: int, jd_ut: float) -> Optional[Phenomena]:
    """phenomena() for a UT date."""
    return _phenomena(_lib.eph_phenomena_ut, body, jd_ut)


# ---- searches --------------------------------------------------------------------

AyanamsaOption = Union[int, CustomAyanamsa]


def _crossing(name: str, ut: str, body: int, lon: float, jd: float, direction: int, max_days: float,
              ayanamsa: Optional[AyanamsaOption]) -> Optional[float]:
    out = c_double()
    if ayanamsa is None:
        rc = getattr(_lib, name + ut)(body, lon * _RAD, jd, direction, max_days, byref(out))
    elif isinstance(ayanamsa, CustomAyanamsa):
        rc = getattr(_lib, name + "_sidereal_custom" + ut)(
            body, lon * _RAD, ayanamsa.jd_t0, ayanamsa.value_at_t0 * _RAD, jd, direction,
            max_days, byref(out))
    else:
        rc = getattr(_lib, name + "_sidereal" + ut)(body, lon * _RAD, int(ayanamsa), jd, direction,
                                                    max_days, byref(out))
    return out.value if rc == 0 else None


def longitude_crossing(body: int, lon: float, jd_ut: float, direction: int = 1,
                       max_days: float = 400, ayanamsa: Optional[AyanamsaOption] = None
                       ) -> Optional[float]:
    """When the apparent longitude reaches ``lon`` (returns, ingresses); UT in
    and out, None if not within max_days.  With ``ayanamsa`` (an Ayanamsa or a
    CustomAyanamsa) the longitude is sidereal: minus the ayanamsa and
    the nutation at the crossing (sidereal returns and ingresses)."""
    return _crossing("eph_longitude_crossing", "_ut", body, lon, jd_ut, direction, max_days, ayanamsa)


def heliocentric_crossing(body: int, lon: float, jd_tt: float, direction: int = 1,
                          max_days: float = 40000, ayanamsa: Optional[AyanamsaOption] = None
                          ) -> Optional[float]:
    """When the heliocentric longitude reaches ``lon``; TT in and out."""
    return _crossing("eph_heliocentric_crossing", "", body, lon, jd_tt, direction, max_days, ayanamsa)


def heliocentric_crossing_ut(body: int, lon: float, jd_ut: float, direction: int = 1,
                             max_days: float = 40000, ayanamsa: Optional[AyanamsaOption] = None
                             ) -> Optional[float]:
    """heliocentric_crossing() with UT in and out."""
    return _crossing("eph_heliocentric_crossing", "_ut", body, lon, jd_ut, direction, max_days, ayanamsa)


def _node_crossing(fn, body: int, jd0: float, direction: int, max_days: float) -> Optional[NodeCrossing]:
    jd, lon = c_double(), c_double()
    rc = fn(body, jd0, direction, max_days, byref(jd), byref(lon))
    if rc < 1:
        return None
    return NodeCrossing(jd.value, "ascending" if rc == 1 else "descending", lon.value * DEG)


def node_crossing(body: int, jd_tt: float, direction: int = 1,
                  max_days: float = 40) -> Optional[NodeCrossing]:
    """When the body crosses the ecliptic; TT in and out."""
    return _node_crossing(_lib.eph_node_crossing, body, jd_tt, direction, max_days)


def node_crossing_ut(body: int, jd_ut: float, direction: int = 1,
                     max_days: float = 40) -> Optional[NodeCrossing]:
    """node_crossing() with UT in and out."""
    return _node_crossing(_lib.eph_node_crossing_ut, body, jd_ut, direction, max_days)


def _station(fn, body: int, jd0: float, direction: int, max_days: float) -> Optional[Station]:
    jd = c_double()
    rc = fn(body, jd0, direction, max_days, byref(jd))
    if rc < 1:
        return None
    return Station(jd.value, "retrograde" if rc == 1 else "direct")


def station(body: int, jd_tt: float, direction: int = 1,
            max_days: float = 800) -> Optional[Station]:
    """When the body turns retrograde or direct; TT in and out."""
    return _station(_lib.eph_station, body, jd_tt, direction, max_days)


def station_ut(body: int, jd_ut: float, direction: int = 1,
               max_days: float = 800) -> Optional[Station]:
    """station() with UT in and out."""
    return _station(_lib.eph_station_ut, body, jd_ut, direction, max_days)


# ---- planetary nodes and apsides --------------------------------------------------


def _orbit(fn, body: int, jd: float, method: int) -> Optional[Orbit]:
    out = _n.Orbit()
    if fn(body, jd, method, byref(out)) != 0:
        return None

    def points(arr) -> OrbitPoints:
        return OrbitPoints(*(_position(arr[i]) for i in range(4)))

    return Orbit(out.semi_major_axis, out.eccentricity, out.inclination * DEG, out.node * DEG,
                 out.perihelion * DEG, points(out.heliocentric), points(out.geocentric))


def orbit(body: int, jd_tt: float, method: int = OrbitMethod.MEAN) -> Optional[Orbit]:
    """The orbit's elements (degrees, AU) and its nodes, perihelion and
    aphelion, heliocentric and geocentric; None if unsupported or without data."""
    return _orbit(_lib.eph_orbit_tt, body, jd_tt, method)


def orbit_ut(body: int, jd_ut: float, method: int = OrbitMethod.MEAN) -> Optional[Orbit]:
    """orbit() for a UT date."""
    return _orbit(_lib.eph_orbit_ut, body, jd_ut, method)


# ---- eclipses ------------------------------------------------------------------------


def _solar_eclipse(o: _n.SolarEclipse) -> SolarEclipse:
    return SolarEclipse(EclipseType(o.type), o.maximum, o.gamma, o.magnitude, o.latitude * DEG,
                        o.longitude * DEG, o.saros, o.saros_member, o.partial_begin, o.partial_end,
                        o.central_begin, o.central_end, o.center_line_begin, o.center_line_end,
                        o.core_diameter_km)


def _local_solar_eclipse(o: _n.LocalSolarEclipse) -> LocalSolarEclipse:
    return LocalSolarEclipse(EclipseType(o.type), o.maximum, o.first_contact, o.second_contact,
                             o.third_contact, o.fourth_contact, o.magnitude, o.obscuration,
                             o.altitude * DEG, o.azimuth * DEG, o.saros, o.saros_member,
                             o.sunrise, o.sunset, bool(o.partial_visible), bool(o.max_visible))


def _lunar_eclipse(o: _n.LunarEclipse) -> LunarEclipse:
    return LunarEclipse(EclipseType(o.type), o.maximum, o.gamma, o.umbral_magnitude,
                        o.penumbral_magnitude, o.saros, o.saros_member, o.penumbral_begin,
                        o.penumbral_end, o.partial_begin, o.partial_end, o.total_begin, o.total_end)


def solar_eclipse(jd_tt: float, direction: int = 1) -> Optional[SolarEclipse]:
    """The next (or previous, direction -1) solar eclipse anywhere; TT."""
    o = _n.SolarEclipse()
    if _lib.eph_solar_eclipse_next(jd_tt, direction, byref(o)) != 0:
        return None
    return _solar_eclipse(o)


def solar_eclipse_ut(jd_ut: float, direction: int = 1) -> Optional[SolarEclipse]:
    """The next (or previous) solar eclipse anywhere; UT in and out."""
    o = _n.SolarEclipse()
    if _lib.eph_solar_eclipse_next_ut(jd_ut, direction, byref(o)) != 0:
        return None
    return _solar_eclipse(o)


def solar_eclipse_local(jd_tt: float, lon: float, lat: float, elevation: float = 0.0,
                        direction: int = 1,
                        include_below_horizon: bool = False) -> Optional[LocalSolarEclipse]:
    """The next solar eclipse seen from a place (skips wholly below-horizon
    eclipses by default)."""
    o = _n.LocalSolarEclipse()
    obs = _observer(lon, lat, elevation)
    flags = 1 if include_below_horizon else 0
    if _lib.eph_solar_eclipse_local(jd_tt, byref(obs), direction, flags, byref(o)) != 0:
        return None
    return _local_solar_eclipse(o)


def solar_eclipse_local_ut(jd_ut: float, lon: float, lat: float, elevation: float = 0.0,
                           direction: int = 1,
                           include_below_horizon: bool = False) -> Optional[LocalSolarEclipse]:
    """The next solar eclipse seen from a place; UT in and out."""
    o = _n.LocalSolarEclipse()
    obs = _observer(lon, lat, elevation)
    flags = 1 if include_below_horizon else 0
    if _lib.eph_solar_eclipse_local_ut(jd_ut, byref(obs), direction, flags, byref(o)) != 0:
        return None
    return _local_solar_eclipse(o)


def solar_eclipse_where(jd_tt: float) -> Optional[GeoPoint]:
    """Where the shadow axis meets the Earth (plus core_diameter_km); None if it misses."""
    lat, lon, wkm = c_double(), c_double(), c_double()
    if _lib.eph_solar_eclipse_where(jd_tt, byref(lat), byref(lon), byref(wkm)) != 0:
        return None
    return GeoPoint(lat.value * DEG, lon.value * DEG, wkm.value)


def solar_eclipse_where_ut(jd_ut: float) -> Optional[GeoPoint]:
    """Where the shadow axis meets the Earth at a UT instant; None if it misses."""
    lat, lon, wkm = c_double(), c_double(), c_double()
    if _lib.eph_solar_eclipse_where_ut(jd_ut, byref(lat), byref(lon), byref(wkm)) != 0:
        return None
    return GeoPoint(lat.value * DEG, lon.value * DEG, wkm.value)


def solar_eclipse_how(jd_tt: float, lon: float, lat: float,
                      elevation: float = 0.0) -> Optional[LocalEclipseState]:
    """The solar eclipse seen from a place at an instant (type 0: none)."""
    o = _n.LocalEclipseState()
    obs = _observer(lon, lat, elevation)
    if _lib.eph_solar_eclipse_how(jd_tt, byref(obs), byref(o)) != 0:
        return None
    return LocalEclipseState(EclipseType(o.type), o.magnitude, o.obscuration,
                             o.altitude * DEG, o.azimuth * DEG)


def solar_eclipse_how_ut(jd_ut: float, lon: float, lat: float,
                         elevation: float = 0.0) -> Optional[LocalEclipseState]:
    """The solar eclipse seen from a place at a UT instant (type 0: none)."""
    o = _n.LocalEclipseState()
    obs = _observer(lon, lat, elevation)
    if _lib.eph_solar_eclipse_how_ut(jd_ut, byref(obs), byref(o)) != 0:
        return None
    return LocalEclipseState(EclipseType(o.type), o.magnitude, o.obscuration,
                             o.altitude * DEG, o.azimuth * DEG)


def lunar_eclipse(jd_tt: float, direction: int = 1) -> Optional[LunarEclipse]:
    """The next (or previous) lunar eclipse, penumbral ones included; TT."""
    o = _n.LunarEclipse()
    if _lib.eph_lunar_eclipse_next(jd_tt, direction, byref(o)) != 0:
        return None
    return _lunar_eclipse(o)


def lunar_eclipse_ut(jd_ut: float, direction: int = 1) -> Optional[LunarEclipse]:
    """The next (or previous) lunar eclipse; UT in and out."""
    o = _n.LunarEclipse()
    if _lib.eph_lunar_eclipse_next_ut(jd_ut, direction, byref(o)) != 0:
        return None
    return _lunar_eclipse(o)


# ---- occultations -------------------------------------------------------------------


def _occultation(rc: int, o: _n.Occultation) -> Optional[Occultation]:
    if rc != 0:
        return None
    return Occultation(o.maximum, o.begin, o.end, o.latitude * DEG, o.longitude * DEG, o.gamma)


def _local_occultation(rc: int, o: _n.LocalOccultation) -> Optional[LocalOccultation]:
    if rc != 0:
        return None
    return LocalOccultation(EclipseType(o.type), o.maximum, o.first_contact, o.second_contact,
                            o.third_contact, o.fourth_contact, o.magnitude, o.altitude * DEG,
                            o.azimuth * DEG, o.sun_altitude * DEG, bool(o.begin_visible),
                            bool(o.end_visible))


def occultation(body: int, jd_ut: float, direction: int = 1,
                max_days: float = 7300.0) -> Optional[Occultation]:
    """The next (or previous, direction -1) time the Moon hides a planet from
    somewhere on the Earth; UT in and out.  None if not within max_days."""
    o = _n.Occultation()
    return _occultation(_lib.eph_occultation_next_ut(body, jd_ut, direction, max_days, byref(o)), o)


def star_occultation(index: int, jd_ut: float, direction: int = 1,
                     max_days: float = 7300.0) -> Optional[Occultation]:
    """The same for a star (index from star_find)."""
    o = _n.Occultation()
    return _occultation(_lib.eph_star_occultation_next_ut(index, jd_ut, direction, max_days, byref(o)), o)


def occultation_local(body: int, jd_ut: float, lon: float, lat: float, elevation: float = 0.0,
                      direction: int = 1, max_days: float = 7300.0,
                      include_below_horizon: bool = False) -> Optional[LocalOccultation]:
    """The next time the Moon hides a planet, seen from a place, with the
    contacts (skips those below the horizon by default); UT in and out."""
    o = _n.LocalOccultation()
    obs = _observer(lon, lat, elevation)
    return _local_occultation(_lib.eph_occultation_local_ut(
        body, jd_ut, byref(obs), direction, max_days, 1 if include_below_horizon else 0, byref(o)), o)


def star_occultation_local(index: int, jd_ut: float, lon: float, lat: float, elevation: float = 0.0,
                           direction: int = 1, max_days: float = 7300.0,
                           include_below_horizon: bool = False) -> Optional[LocalOccultation]:
    """The same for a star (index from star_find)."""
    o = _n.LocalOccultation()
    obs = _observer(lon, lat, elevation)
    return _local_occultation(_lib.eph_star_occultation_local_ut(
        index, jd_ut, byref(obs), direction, max_days, 1 if include_below_horizon else 0, byref(o)), o)


# ---- minor planets ------------------------------------------------------------------


def minor_body(name: Union[str, int]) -> Optional[int]:
    """The body id of a loaded minor planet: 433, "433", "Eros" or "433 Eros";
    None if none is loaded.  Works with position(), searches, phenomena(),
    orbit() and heliocentric()."""
    i = _lib.eph_minor_find(str(name).encode("utf-8"))
    return None if i < 0 else MINOR_BASE + i


def minor_count() -> int:
    return _lib.eph_minor_count()


def minor_name(body: int) -> str:
    return _str(_lib.eph_minor_name(body - MINOR_BASE))


def minor_list() -> List[MinorPlanet]:
    return [MinorPlanet(MINOR_BASE + i, _lib.eph_minor_number(i), _str(_lib.eph_minor_name(i)))
            for i in range(_lib.eph_minor_count())]


# ---- fixed stars ------------------------------------------------------------------


def star_find(name: str) -> Optional[int]:
    """Star index by name ("Regulus"), designation ("alf Leo") or "HIP 49669";
    None if unknown (or the stars are not loaded)."""
    i = _lib.eph_star_find(name.encode("utf-8"))
    return None if i < 0 else i


def star_count() -> int:
    """Stars loaded (0 without eph-stars.bin); indices 0 .. count - 1."""
    return _lib.eph_star_count()


def star_name(index: int) -> str:
    return _str(_lib.eph_star_name(index))


def star_designation(index: int) -> str:
    return _str(_lib.eph_star_designation(index))


def star_magnitude(index: int) -> float:
    return _lib.eph_star_magnitude(index)


def star_position(index: int, jd_ut: float) -> Optional[Position]:
    out = _n.Position()
    rc = _lib.eph_star_position_apparent_ut(index, jd_ut,
                                            byref(out))
    return _position(out) if rc == 0 else None


# ---- ayanamsas --------------------------------------------------------------------


def ayanamsa(system: int, jd_tt: float) -> float:
    """Ayanamsa in degrees: sidereal = apparent longitude - ayanamsa - nutation."""
    return _lib.eph_ayanamsa(system, jd_tt) * DEG


def ayanamsa_custom(jd_t0: float, value_at_t0: float, jd_tt: float) -> float:
    """A user-defined ayanamsa (degrees at jd_t0) carried by the precession."""
    return _lib.eph_ayanamsa_custom(jd_t0, value_at_t0 * _RAD, jd_tt) * DEG


def ayanamsa_lahiri(jd_tt: float) -> float:
    return _lib.eph_ayanamsa_lahiri(jd_tt) * DEG


def ayanamsa_name(system: int) -> str:
    """'Lahiri', 'Fagan/Bradley', ..."""
    return _str(_lib.eph_ayanamsa_name(system))


# ---- utilities ---------------------------------------------------------------------


def midpoint(a: float, b: float) -> float:
    """Midpoint of the shorter arc between two longitudes, degrees."""
    return _lib.eph_midpoint(a * _RAD, b * _RAD) * DEG


def split_longitude(lon: float) -> SplitLongitude:
    """Zodiac sign (0 = Aries .. 11) and the position within it."""
    sign, deg, minute, sec = c_int(), c_int(), c_int(), c_double()
    _lib.eph_split_longitude(lon * _RAD, byref(sign), byref(deg), byref(minute), byref(sec))
    return SplitLongitude(sign.value, deg.value, minute.value, sec.value)

