"""Smoke tests of the Python package (make python-test).  Reference values
come from the C library's tests and the npm package's."""

import datetime as dt
import math

import pytest

import ephemera as eph

JD = eph.julian_date(2026, 1, 1.5)  # 1 Jan 2026, 12:00 UT
LONDON = (-0.1278, 51.5074)


@pytest.fixture(autouse=True)
def built_in_data():
    """Each test starts with only the built-in data loaded."""
    eph.unload_data()
    assert eph.load_embedded()
    yield


def test_time():
    assert JD == 2461042.0
    assert eph.calendar_date(JD) == (2026, 1, 1.5)
    tt, ut = eph.utc_to_jd(2026, 1, 1, 12)
    assert abs((tt - ut) * 86400 - eph.delta_t(2026.0)) < 1.0
    aware = dt.datetime(2026, 1, 1, 13, tzinfo=dt.timezone(dt.timedelta(hours=1)))
    assert eph.utc_to_jd(aware) == eph.utc_to_jd(2026, 1, 1, 12)
    assert eph.utc_to_jd(2026, 2, 30) is None


def test_built_in_positions():
    moon = eph.position(eph.Body.MOON, JD)
    assert abs(moon.longitude - 74.2252) < 1e-3  # the C library, eph-1as.bin
    assert 11 < moon.longitude_speed < 16
    for body in (eph.Body.SUN, eph.Body.MERCURY, eph.Body.PLUTO, eph.Body.CHIRON,
                 eph.Body.TRUE_NODE, eph.Body.MEAN_LILITH, eph.Body.CUPIDO):
        assert eph.position(body, JD) is not None, body
    assert eph.position(eph.Body.CERES, JD) is None  # needs eph-asteroids.bin
    assert eph.heliocentric(eph.Body.EARTH, eph.ut_to_tt(JD)).distance == pytest.approx(0.983, abs=0.001)
    assert eph.body_name(eph.Body.MOON) == "Moon"


def test_houses_and_ayanamsa():
    cusps = eph.houses(JD, *LONDON, eph.HouseSystem.PLACIDUS)
    assert len(cusps) == 12
    assert cusps[0] == pytest.approx(25.536294120621903, abs=1e-9)  # the npm package
    assert cusps[9] == pytest.approx(280.13710146293863, abs=1e-9)
    assert eph.asc_mc(JD, *LONDON).asc == pytest.approx(cusps[0], abs=1e-9)
    assert eph.houses_info(JD, 18.96, 69.65, eph.HouseSystem.PLACIDUS) is not None
    assert eph.house_position(cusps, cusps[0] + 1e-9) == pytest.approx(1.0, abs=1e-6)
    assert eph.ayanamsa(eph.Ayanamsa.LAHIRI, 2451545.0) == pytest.approx(23.857092325, abs=1e-6)
    assert eph.ayanamsa_name(eph.Ayanamsa.FAGAN_BRADLEY) == "Fagan/Bradley"


def test_searches_and_eclipses():
    sun = eph.position(eph.Body.SUN, JD).longitude
    ret = eph.longitude_crossing(eph.Body.SUN, sun, JD + 10)
    assert 365 < ret - JD < 366
    sidereal = eph.longitude_crossing(eph.Body.SUN, 0.0, JD, ayanamsa=eph.Ayanamsa.LAHIRI)
    assert sidereal is not None
    assert eph.station(eph.Body.MERCURY, eph.ut_to_tt(JD)).turns in ("retrograde", "direct")
    eclipse = eph.solar_eclipse(2460400.0)
    assert eclipse.saros == 139 and eclipse.saros_member == 30 and eclipse.type & eph.EclipseType.TOTAL
    assert 180 < eclipse.core_diameter_km < 195
    where = eph.solar_eclipse_where(eclipse.maximum)
    assert where is not None and abs(where.core_diameter_km - eclipse.core_diameter_km) < 1e-6
    loc = eph.solar_eclipse_local_ut(eph.julian_date(2026, 8, 1.0), -3.7038, 40.4168)
    assert loc is not None and loc.saros == 126 and loc.saros_member == 48
    assert loc.partial_visible and loc.max_visible and loc.sunset > 0 and 260 < loc.azimuth < 310
    le = eph.lunar_eclipse_ut(eph.julian_date(2026, 3, 1.0))
    assert le is not None and le.saros == 133 and le.saros_member == 27
    orbit = eph.orbit(eph.Body.MARS, eph.ut_to_tt(JD))
    assert orbit.semi_major_axis == pytest.approx(1.5237, abs=1e-3)


def test_horizon_and_rise_set():
    assert eph.true_obliquity(2451545.0) == pytest.approx(
        eph.mean_obliquity(2451545.0) + eph.nutation(2451545.0).obliquity, abs=1e-12)
    m = eph.position_tt(eph.Body.MOON, 2461041.5)
    eq = eph.ecliptic_to_equatorial_speed(m.longitude, m.latitude, m.longitude_speed, m.latitude_speed, 2461041.5)
    assert abs(eq.right_ascension_speed) > 5
    assert 0.45 < eph.refraction(0.0) < 0.52
    jd_sol = eph.julian_date(2026, 6, 21.0)
    hz = eph.horizontal(eph.Body.SUN, jd_sol + 0.5, 0.0, 51.4769)
    assert hz is not None and hz.altitude > 60 and hz.apparent_altitude > hz.altitude and 175 < hz.azimuth < 185
    rise = eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, jd_sol, 0.0, 51.4769)
    assert rise is not None and 3.5 < (rise - jd_sol) * 24 < 4.0
    assert eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, jd_sol, 18.9553, 69.6492) is None


def test_package_data():
    assert eph.star_count() == 0 and eph.star_find("Regulus") is None
    eph.load_package_data("stars", "asteroids")
    assert eph.position(eph.Body.CERES, JD) is not None
    n = eph.star_count()
    assert n == 411
    assert all(eph.star_find(eph.star_name(i)) == i for i in range(n))
    reg = eph.star_find("Regulus")
    assert eph.star_designation(reg) == "alf Leo"
    assert abs(eph.star_magnitude(reg) - 1.4) < 0.1
    assert eph.star_position(reg, JD).longitude == pytest.approx(150.1, abs=0.2)
    with pytest.raises(ValueError):
        eph.data_path("nope")


def test_utilities():
    assert eph.midpoint(350, 10) == pytest.approx(0.0, abs=1e-9) or eph.midpoint(350, 10) == pytest.approx(360.0)
    s = eph.split_longitude(123.5)
    assert (s.sign, s.degrees, s.minutes) == (4, 3, 30)
    assert math.isfinite(eph.sidereal_time(JD))


def test_nan_input_does_not_crash():
    """A NaN date used to segfault the interpreter (0.6.1 and earlier)."""
    nan = float("nan")
    assert math.isnan(eph.delta_t(nan))
    assert math.isnan(eph.ut_to_tt(nan))
    eph.position(eph.Body.SUN, nan)  # NaN in, NaN out: must not crash
    y, m, d = eph.calendar_date(nan)
    assert (y, m) == (0, 0) and math.isnan(d)
    assert eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, JD, 0.0, nan) is None
    assert eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, nan, 0.0, 51.5) is None


def test_version():
    # The package may be a patch release ahead of the library (1.2.1 around 1.2.0).
    assert eph.native_version().split(".")[:2] == eph.__version__.split(".")[:2]
    assert eph.__version__.startswith("1.")


def test_utc_to_jd_datetime_before_1582():
    # A datetime is proleptic Gregorian; the library's calendar is Julian before 1582.
    import datetime as dt
    for d in (dt.datetime(1500, 3, 1, 12), dt.datetime(1582, 10, 15), dt.datetime(2026, 1, 1, 12)):
        jd = d.toordinal() + 1721424.5 + (d.hour * 3600 + d.minute * 60 + d.second) / 86400
        assert eph.utc_to_jd(d).jd_ut == pytest.approx(jd, abs=1e-6)


def test_house_angles():
    # Failed with a TypeError from 1.0.0 to 1.2.0 (the struct's reserved fields).
    a = eph.house_angles(JD, *LONDON)
    am = eph.asc_mc(JD, *LONDON)
    assert a.ascendant == pytest.approx(am.asc, abs=1e-9)
    assert a.mc == pytest.approx(am.mc, abs=1e-9)
    assert a.armc == pytest.approx((eph.sidereal_time(JD) + LONDON[0]) % 360, abs=1e-6)
    assert a.polar_ascendant == pytest.approx((a.co_ascendant_koch + 180) % 360, abs=1e-9)


def test_functions_without_other_tests():
    """Each call runs and agrees with a related one."""
    tt = eph.ut_to_tt(JD)
    assert eph.tt_to_ut(tt) == pytest.approx(JD, abs=1e-8)
    assert abs(eph.tdb_minus_tt(tt)) < 0.002
    assert -20 < eph.equation_of_time(JD) < 20
    sun = eph.position(eph.Body.SUN, JD)
    ra, dec = eph.ecliptic_to_equatorial(sun.longitude, sun.latitude, tt)
    assert dec == pytest.approx(-23.0, abs=0.2)
    az, alt = eph.equatorial_to_horizontal(ra, dec, JD, *LONDON)
    hz = eph.horizontal(eph.Body.SUN, JD, *LONDON)
    assert (az, alt) == (pytest.approx(hz.azimuth, abs=0.01), pytest.approx(hz.altitude, abs=0.01))
    moon, topo = eph.position(eph.Body.MOON, JD), eph.topocentric(eph.Body.MOON, JD, *LONDON)
    assert 0 < abs(moon.longitude - topo.longitude) + abs(moon.latitude - topo.latitude) < 2
    assert 0 <= eph.phenomena(eph.Body.MOON, tt).phase <= 1
    mars = eph.heliocentric_crossing(eph.Body.MARS, 0.0, tt)
    lon = eph.heliocentric(eph.Body.MARS, mars).longitude
    assert (lon + 180) % 360 - 180 == pytest.approx(0.0, abs=1e-5)
    node = eph.node_crossing(eph.Body.MOON, tt)
    assert node is not None
    assert eph.ayanamsa_lahiri(tt) == eph.ayanamsa(eph.Ayanamsa.LAHIRI, tt)
    assert eph.ayanamsa_custom(tt, 24.0, tt) == pytest.approx(24.0, abs=1e-9)

    # The total solar eclipse of 12 August 2026, in TT and UT.
    start = eph.julian_date(2026, 8, 1.0)
    e_ut, e_tt = eph.solar_eclipse_ut(start), eph.solar_eclipse(eph.ut_to_tt(start))
    assert eph.tt_to_ut(e_tt.maximum) == pytest.approx(e_ut.maximum, abs=1e-6)
    where = eph.solar_eclipse_where_ut(e_ut.maximum)
    assert where.latitude == pytest.approx(e_ut.latitude, abs=0.01)
    madrid = (-3.7038, 40.4168)
    assert eph.solar_eclipse_local(eph.ut_to_tt(start), *madrid) is not None
    how_ut = eph.solar_eclipse_how_ut(e_ut.maximum, e_ut.longitude, e_ut.latitude)
    how = eph.solar_eclipse_how(e_tt.maximum, e_ut.longitude, e_ut.latitude)
    assert how_ut.magnitude > 1
    assert how.magnitude == pytest.approx(how_ut.magnitude, abs=1e-3)
    m = eph.julian_date(2026, 3, 1.0)
    assert eph.tt_to_ut(eph.lunar_eclipse(eph.ut_to_tt(m)).maximum) == pytest.approx(
        eph.lunar_eclipse_ut(m).maximum, abs=1e-6)

    eph.load_package_data("stars")
    i = eph.star_find("Regulus")
    assert eph.star_horizontal(i, JD, *LONDON) is not None
    rise = eph.star_rise_set(i, eph.RiseEvent.RISE, JD, *LONDON)
    assert JD < rise < JD + 1.1
    assert eph.minor_count() == 0 and eph.minor_list() == []
    assert not eph.minor_name(1000)
    assert eph.minor_body("Eros") is None
    assert eph.load_data(b"not a data file") is False
