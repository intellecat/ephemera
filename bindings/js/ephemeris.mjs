// ephemeris.mjs -- JavaScript wrapper for the ephemeris*.wasm modules
// (make wasm).  Works in browsers and Node; the module needs no imports.
//
//   import { fromWasm, Body } from './ephemeris.mjs';
//   const eph = await fromWasm(await (await fetch('ephemeris.wasm')).arrayBuffer());
//
// Most code uses createEphemera() from the package entry point instead,
// which finds the packaged modules and data files itself.
//   eph.loadData(new Uint8Array(await (await fetch('eph-1as.bin')).arrayBuffer()));
//   const jd = eph.julianDate(2026, 1, 1.5);
//   const moon = eph.position(Body.Moon, jd);   // degrees, AU, per day
//
// With ephemeris-1as.wasm the 1" data is built in and loadData is optional.
// ephemeris-lite.wasm leaves out eclipses and fixed stars (those calls
// return null / -1).
// Angles are in degrees here (the C API uses radians).

export const Body = Object.freeze({
  Mercury: 0, Venus: 1, Earth: 2, Mars: 3, Jupiter: 4, Saturn: 5, Uranus: 6,
  Neptune: 7, Pluto: 8, Sun: 9, Moon: 10, Ceres: 11, Pallas: 12, Juno: 13,
  Vesta: 14, Chiron: 15, MeanNode: 16, TrueNode: 17, MeanLilith: 18,
  OscuLilith: 19,
  // The Hamburg school's Uranian points (Witte, Sieggrün).
  Cupido: 20, Hades: 21, Zeus: 22, Kronos: 23, Apollon: 24, Admetos: 25,
  Vulkanus: 26, Poseidon: 27,
});

export const Ayanamsa = Object.freeze({
  Lahiri: 0,
  FaganBradley: 1,
  Raman: 2,
  Krishnamurti: 3,
  Yukteshwar: 4,
  DeLuce: 5,
  UshaShashi: 6,
  DjwhalKhul: 7,
  JnBhasin: 8,
  BabylonianKugler1: 9,
  BabylonianKugler2: 10,
  BabylonianKugler3: 11,
  BabylonianHuber: 12,
  BabylonianEtaPiscium: 13,
  BabylonianAldebaran: 14,
  Hipparchos: 15,
  Sassanian: 16,
  J2000: 17,
  J1900: 18,
  B1950: 19,
  Suryasiddhanta: 20,
  SuryasiddhantaMeanSun: 21,
  Aryabhata: 22,
  AryabhataMeanSun: 23,
  SsRevati: 24,
  SsCitra: 25,
  Skydram: 26,
  Aryabhata522: 27,
  BabylonianBritton: 28,
  GalacticEquatorFiorenza: 29,
  VettiusValens: 30,
  Lahiri1940: 31,
  LahiriVp285: 32,
  KrishnamurtiSenthilathiban: 33,
  LahiriIcrc: 34,
  TrueCitra: 35, TrueRevati: 36, TruePushya: 37, TrueMula: 38,
  GalacticCenter: 39, GalacticCenterBrand: 40, GalacticCenterCochrane: 41,
});

export const HouseSystem = Object.freeze({
  WholeSign: 0, Equal: 1, Porphyry: 2, Placidus: 3, Koch: 4, Regiomontanus: 5,
  Campanus: 6, Alcabitius: 7, Topocentric: 8, Vehlow: 9, EqualMC: 10,
  EqualAries: 11, Meridian: 12, Morinus: 13, Carter: 14, Horizon: 15,
  Krusinski: 16, APC: 17, Sripati: 18, PullenSD: 19, PullenSR: 20, Sunshine: 21,
});

export const OrbitMethod = Object.freeze({ Mean: 0, Osculating: 1 });

export const EclipseType = Object.freeze({
  Total: 1, Annular: 2, Hybrid: 4, Partial: 8, Penumbral: 16, NonCentral: 32,
});

/** What a data file holds (flags): see dataFiles(). */
export const DataContents = Object.freeze({
  Series: 1, Tables: 2, Asteroids: 4, Minor: 8, Stars: 16,
});

export const RiseEvent = Object.freeze({
  Rise: 0, Set: 1, UpperTransit: 2, LowerTransit: 3,
});

export const RiseFlag = Object.freeze({
  DiscUpper: 0, DiscCenter: 1, DiscLower: 2, NoRefraction: 4,
});

/** This wrapper's version (the WebAssembly module reports its own: eph.version()). */
export const VERSION = '1.4.0';

const DEG = 180 / Math.PI;
const MINOR_BASE = 1000; // EPH_MINOR_BASE

function wrapInstance(instance) {
  const e = instance.exports;
  if (e._initialize) e._initialize(); // runs constructors: loads built-in data

  // [0..487] result structs (the largest, eph_orbit, is 488 B with its
  // reserved tail), [488..511] eph_observer (24 B).
  const OBS = 488;
  const scratch = e.malloc(OBS + 24);
  const obsPtr = scratch + OBS;
  const f64 = (ptr, n) => new Float64Array(e.memory.buffer, ptr, n);
  const i32 = (ptr, n) => new Int32Array(e.memory.buffer, ptr, n);
  const encoder = new TextEncoder();
  const decoder = new TextDecoder();

  const writeObserver = (lonDeg, latDeg, elevationM = 0) => {
    const view = f64(obsPtr, 3);
    view[0] = lonDeg / DEG;
    view[1] = latDeg / DEG;
    view[2] = elevationM;
    return obsPtr;
  };

  // A NUL-terminated string in wasm memory ('' for NULL).
  const cString = (ptr) => {
    if (!ptr) return '';
    const bytes = new Uint8Array(e.memory.buffer, ptr);
    let end = 0;
    while (bytes[end] !== 0) end++;
    return decoder.decode(bytes.subarray(0, end));
  };

  const withCString = (str, fn) => {
    const bytes = encoder.encode(str + '\0');
    if (bytes.length <= OBS) {
      new Uint8Array(e.memory.buffer, scratch, bytes.length).set(bytes);
      return fn(scratch);
    }
    const p = e.malloc(bytes.length);
    new Uint8Array(e.memory.buffer, p, bytes.length).set(bytes);
    const out = fn(p);
    e.free(p);
    return out;
  };

  const readPosition = (rc) => {
    if (rc !== 0) return null; // no data loaded for this body or date
    const [lon, lat, dist, vlon, vlat, vdist] = f64(scratch, 6);
    return {
      longitude: lon * DEG, latitude: lat * DEG, distance: dist,
      longitudeSpeed: vlon * DEG, latitudeSpeed: vlat * DEG, distanceSpeed: vdist,
    };
  };

  function readHeliocentric(rc) {
    if (rc !== 0) return null;
    const [lon, lat, distance] = f64(scratch, 3);
    return { longitude: lon * DEG, latitude: lat * DEG, distance };
  }
  function readPhenomena(rc) {
    if (rc !== 0) return null;
    const [phaseAngle, phase, elongation, diameter, magnitude] = f64(scratch, 5);
    return { phaseAngle: phaseAngle * DEG, phase, elongation: elongation * DEG,
             diameter: diameter * DEG, magnitude };
  }
  function readOrbit(rc) {
    if (rc !== 0) return null;
    const [semiMajorAxis, eccentricity, inclination, node, perihelion] = f64(scratch, 5);
    const point = (offset) => {
      const [lon, lat, dist, vlon, vlat, vdist] = f64(scratch + offset, 6);
      return { longitude: lon * DEG, latitude: lat * DEG, distance: dist,
               longitudeSpeed: vlon * DEG, latitudeSpeed: vlat * DEG, distanceSpeed: vdist };
    };
    const set = (base) => ({
      ascendingNode: point(base), descendingNode: point(base + 48),
      perihelion: point(base + 96), aphelion: point(base + 144),
    });
    return {
      semiMajorAxis, eccentricity, inclination: inclination * DEG, node: node * DEG,
      perihelion: perihelion * DEG, heliocentric: set(40), geocentric: set(232),
    };
  }
  function readNodeCrossing(rc) {
    if (rc < 1) return null;
    const [jd, lon] = f64(scratch, 2);
    return { jd, node: rc === 1 ? 'ascending' : 'descending', longitude: lon * DEG };
  }
  function readStation(rc) {
    return rc < 1 ? null : { jd: f64(scratch, 1)[0], turns: rc === 1 ? 'retrograde' : 'direct' };
  }
  // The longitude searches: tropical, or sidereal with an ayanamsa system or
  // a custom one; ut is '' or '_ut'.
  function crossing(name, ut, body, lonDeg, jd, direction, maxDays, ayanamsa) {
    const rc = ayanamsa === undefined
      ? e[name + ut](body, lonDeg / DEG, jd, direction, maxDays, scratch)
      : typeof ayanamsa === 'number'
        ? e[`${name}_sidereal${ut}`](body, lonDeg / DEG, ayanamsa, jd, direction, maxDays, scratch)
        : e[`${name}_sidereal_custom${ut}`](body, lonDeg / DEG, ayanamsa.jdT0,
            ayanamsa.valueAtT0 / DEG, jd, direction, maxDays, scratch);
    return rc === 0 ? f64(scratch, 1)[0] : null;
  }

  const readSolarEclipse = (rc) => {
    if (rc !== 0) return null;
    const type = i32(scratch, 1)[0];
    const [saros, sarosMember] = i32(scratch + 48, 2);
    const [maximum, gamma, magnitude, lat, lon] = f64(scratch + 8, 5);
    const [partialBegin, partialEnd, centralBegin, centralEnd, centerLineBegin,
           centerLineEnd, coreDiameterKm] = f64(scratch + 56, 7);
    return {
      type, maximum, gamma, magnitude, latitude: lat * DEG, longitude: lon * DEG,
      saros, sarosMember, partialBegin, partialEnd, centralBegin, centralEnd,
      centerLineBegin, centerLineEnd, coreDiameterKm,
    };
  };

  const readLocalSolarEclipse = (rc) => {
    if (rc !== 0) return null;
    const type = i32(scratch, 1)[0];
    const [saros, sarosMember] = i32(scratch + 72, 2);
    const [maximum, firstContact, secondContact, thirdContact, fourthContact,
           magnitude, obscuration, altitude] = f64(scratch + 8, 8);
    const [azimuth, sunrise, sunset] = f64(scratch + 80, 3);
    const [partialVis, maxVis] = i32(scratch + 104, 2);
    return {
      type, maximum, firstContact, secondContact, thirdContact, fourthContact,
      magnitude, obscuration, altitude: altitude * DEG, azimuth: azimuth * DEG,
      saros, sarosMember, sunrise, sunset,
      partialVisible: partialVis !== 0, maxVisible: maxVis !== 0,
    };
  };

  const readLunarEclipse = (rc) => {
    if (rc !== 0) return null;
    const type = i32(scratch, 1)[0];
    const [saros, sarosMember] = i32(scratch + 40, 2);
    const [maximum, gamma, umbralMagnitude, penumbralMagnitude] = f64(scratch + 8, 4);
    const [penumbralBegin, penumbralEnd, partialBegin, partialEnd, totalBegin,
           totalEnd] = f64(scratch + 48, 6);
    return {
      type, maximum, gamma, umbralMagnitude, penumbralMagnitude, saros, sarosMember,
      penumbralBegin, penumbralEnd, partialBegin, partialEnd, totalBegin, totalEnd,
    };
  };

  const readOccultation = (rc) => {
    if (rc !== 0) return null;
    const [maximum, begin, end, latitude, longitude, gamma] = f64(scratch, 6);
    return { maximum, begin, end, latitude: latitude * DEG, longitude: longitude * DEG, gamma };
  };

  const readLocalOccultation = (rc) => {
    if (rc !== 0) return null;
    const type = i32(scratch, 1)[0];
    const [maximum, firstContact, secondContact, thirdContact, fourthContact, magnitude,
           altitude, azimuth, sunAltitude] = f64(scratch + 8, 9);
    const [beginVisible, endVisible] = i32(scratch + 80, 2);
    return {
      type, maximum, firstContact, secondContact, thirdContact, fourthContact, magnitude,
      altitude: altitude * DEG, azimuth: azimuth * DEG, sunAltitude: sunAltitude * DEG,
      beginVisible: beginVisible !== 0, endVisible: endVisible !== 0,
    };
  };

  return {
    // Load a data file (Uint8Array); returns true on success.
    loadData(bytes) {
      const p = e.malloc(bytes.length);
      new Uint8Array(e.memory.buffer, p, bytes.length).set(bytes);
      const rc = e.eph_load_data(p, bytes.length); // copies
      e.free(p);
      return rc === 0;
    },
    unloadData: () => e.eph_unload_data(),
    loadEmbedded: () => e.eph_load_embedded() === 0,
    // The files loaded, built-in data included: { contents (DataContents
    // flags), jdBegin, jdEnd (TT; 0 for stars), size (bytes), description }.
    dataFiles() {
      const n = e.eph_data_file_count(), out = [];
      for (let i = 0; i < n; i++) {
        e.eph_data_file_info(i, scratch);
        const [jdBegin, jdEnd, size] = f64(scratch + 8, 3);
        out.push({ contents: i32(scratch, 1)[0], jdBegin, jdEnd, size,
                   description: cString(e.eph_data_file_description(i)) });
      }
      return out;
    },

    julianDate: (year, month, day) => e.eph_julian_date(year, month, day),
    deltaT: (year) => e.eph_delta_t(year),
    // UT <-> TT, Delta-T taken at the date.
    utToTt: (jdUt) => e.eph_ut_to_tt(jdUt),
    ttToUt: (jdTt) => e.eph_tt_to_ut(jdTt),
    // { year, month, day } with the fraction of the day in day.
    calendarDate(jd) {
      e.eph_calendar_date(jd, scratch, scratch + 4, scratch + 8);
      const [year, month] = i32(scratch, 2);
      return { year, month, day: f64(scratch + 8, 1)[0] };
    },
    // Civil UTC (leap seconds from 1972) to { jdTt, jdUt }; null if invalid.
    utcToJd(year, month, day, hour = 0, minute = 0, second = 0) {
      if (e.eph_utc_to_jd(year, month, day, hour, minute, second, scratch, scratch + 8) !== 0)
        return null;
      const [jdTt, jdUt] = f64(scratch, 2);
      return { jdTt, jdUt };
    },
    tdbMinusTt: (jdTt) => e.eph_tdb_minus_tt(jdTt), // seconds
    // Greenwich apparent sidereal time (IAU 2006), degrees.
    siderealTime: (jdUt) => e.eph_sidereal_time(jdUt) * DEG,
    // Equation of time (apparent - mean solar time), minutes; null without data.
    equationOfTime(jdUt) {
      return e.eph_equation_of_time(jdUt, scratch) === 0 ? f64(scratch, 1)[0] * 1440 : null;
    },
    // Mean and true obliquity (IAU 2006) and nutation (IAU 2000B), degrees.
    meanObliquity: (jdTt) => e.eph_mean_obliquity(jdTt) * DEG,
    trueObliquity: (jdTt) => e.eph_true_obliquity(jdTt) * DEG,
    nutation(jdTt) {
      e.eph_nutation(jdTt, scratch, scratch + 8);
      const [dpsi, deps] = f64(scratch, 2);
      return { longitude: dpsi * DEG, obliquity: deps * DEG };
    },
    // Apparent ecliptic -> equatorial (true obliquity), degrees: declination
    // for parallels, right ascension.
    eclipticToEquatorial(lonDeg, latDeg, jdTt) {
      e.eph_ecliptic_to_equatorial(lonDeg / DEG, latDeg / DEG, jdTt, scratch, scratch + 8);
      const [ra, dec] = f64(scratch, 2);
      return { rightAscension: ra * DEG, declination: dec * DEG };
    },
    // Apparent ecliptic + daily speeds -> equatorial RA/Dec + daily speeds (deg, deg/day).
    eclipticToEquatorialSpeed(lonDeg, latDeg, lonSpeedDeg, latSpeedDeg, jdTt) {
      e.eph_ecliptic_to_equatorial_speed(
        lonDeg / DEG, latDeg / DEG, lonSpeedDeg / DEG, latSpeedDeg / DEG, jdTt,
        scratch, scratch + 8, scratch + 16, scratch + 24,
      );
      const [ra, dec, raSpeed, decSpeed] = f64(scratch, 4);
      return {
        rightAscension: ra * DEG, declination: dec * DEG,
        rightAscensionSpeed: raSpeed * DEG, declinationSpeed: decSpeed * DEG,
      };
    },
    // Atmospheric refraction (degrees) to add to true altitude (Saemundsson 1986).
    refraction(trueAltDeg, { pressureHpa = 1013.25, tempC = 10 } = {}) {
      return e.eph_refraction(trueAltDeg / DEG, pressureHpa, tempC) * DEG;
    },
    // Equatorial RA/Dec -> horizontal { azimuth, altitude } (degrees, Az clockwise from N).
    equatorialToHorizontal(raDeg, decDeg, jdUt, lonDeg, latDeg) {
      const obs = writeObserver(lonDeg, latDeg);
      e.eph_equatorial_to_horizontal(raDeg / DEG, decDeg / DEG, jdUt, obs, scratch, scratch + 8);
      const [azimuth, altitude] = f64(scratch, 2);
      return { azimuth: azimuth * DEG, altitude: altitude * DEG };
    },
    // Topocentric horizontal coordinates { azimuth, altitude, apparentAltitude } (degrees).
    horizontal(body, jdUt, lonDeg, latDeg, elevationM = 0,
               { pressureHpa = 1013.25, tempC = 10 } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      if (e.eph_horizontal_ut(body, jdUt, obs, pressureHpa, tempC, scratch) !== 0) return null;
      const [azimuth, altitude, apparentAltitude] = f64(scratch, 3);
      return { azimuth: azimuth * DEG, altitude: altitude * DEG,
               apparentAltitude: apparentAltitude * DEG };
    },
    starHorizontal(index, jdUt, lonDeg, latDeg, elevationM = 0,
                   { pressureHpa = 1013.25, tempC = 10 } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      if (e.eph_star_horizontal_ut(index, jdUt, obs, pressureHpa, tempC, scratch) !== 0)
        return null;
      const [azimuth, altitude, apparentAltitude] = f64(scratch, 3);
      return { azimuth: azimuth * DEG, altitude: altitude * DEG,
               apparentAltitude: apparentAltitude * DEG };
    },
    // Next rise, set, or transit after jdUt (UT in and out; null if circumpolar/never rises).
    riseSet(body, event, jdUt, lonDeg, latDeg, elevationM = 0,
            { flags = 0, horizonAlt = 0, pressureHpa = 1013.25, tempC = 10 } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      return e.eph_rise_set_ut(body, event, jdUt, obs, flags, horizonAlt / DEG,
                               pressureHpa, tempC, scratch) === 0
        ? f64(scratch, 1)[0] : null;
    },
    starRiseSet(index, event, jdUt, lonDeg, latDeg, elevationM = 0,
                { flags = 0, horizonAlt = 0, pressureHpa = 1013.25, tempC = 10 } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      return e.eph_star_rise_set_ut(index, event, jdUt, obs, flags, horizonAlt / DEG,
                                    pressureHpa, tempC, scratch) === 0
        ? f64(scratch, 1)[0] : null;
    },

    // Apparent geocentric position for a UT Julian date (null if no data).
    position(body, jdUt, { apparent = true } = {}) {
      const fn = apparent ? e.eph_position_apparent_ut : e.eph_position_ut;
      return readPosition(fn(body, jdUt, scratch));
    },
    positionTT(body, jdTt, { apparent = true } = {}) {
      const fn = apparent ? e.eph_position_apparent_tt : e.eph_position_tt;
      return readPosition(fn(body, jdTt, scratch));
    },
    // Heliocentric ecliptic of date { longitude, latitude, distance }; null
    // for the Sun and Moon or without data.
    heliocentric(body, jdTt) {
      return readHeliocentric(e.eph_heliocentric_tt(body, jdTt, scratch, scratch + 8, scratch + 16));
    },
    heliocentricUT(body, jdUt) {
      return readHeliocentric(e.eph_heliocentric_ut(body, jdUt, scratch, scratch + 8, scratch + 16));
    },
    bodyName: (body) => cString(e.eph_body_name(body)),
    topocentric(body, jdUt, lonDeg, latDeg, elevationM = 0) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      return readPosition(e.eph_position_topocentric_ut(body, jdUt, obs, scratch));
    },

    ascMc(jdUt, lonDeg, latDeg) {
      const obs = writeObserver(lonDeg, latDeg);
      e.eph_asc_mc(jdUt, obs, scratch, scratch + 8);
      const [asc, mc] = f64(scratch, 2);
      return { asc: asc * DEG, mc: mc * DEG };
    },
    houses(jdUt, lonDeg, latDeg, system = HouseSystem.Porphyry) {
      const obs = writeObserver(lonDeg, latDeg);
      const rc = e.eph_houses(jdUt, obs, system, scratch);
      // rc 1: the system is undefined there (polar); Porphyry cusps.
      return rc >= 0 ? Array.from(f64(scratch, 12), (c) => c * DEG) : null;
    },
    // houses() plus fallback: true where the system is undefined (Placidus,
    // Koch, Alcabitius inside the polar circles) and Porphyry was used.
    housesInfo(jdUt, lonDeg, latDeg, system = HouseSystem.Porphyry) {
      const obs = writeObserver(lonDeg, latDeg);
      const rc = e.eph_houses(jdUt, obs, system, scratch);
      return rc >= 0
        ? { cusps: Array.from(f64(scratch, 12), (c) => c * DEG), fallback: rc === 1 } : null;
    },
    // Asc, MC, ARMC, Vertex, equatorial Ascendant, co-Ascendants, polar
    // Ascendant (degrees).
    houseAngles(jdUt, lonDeg, latDeg) {
      const obs = writeObserver(lonDeg, latDeg);
      e.eph_house_angles(jdUt, obs, scratch);
      const [ascendant, mc, armc, vertex, equatorialAscendant, coAscendantKoch,
             coAscendantMunkasey, polarAscendant] = Array.from(f64(scratch, 8), (x) => x * DEG);
      return { ascendant, mc, armc, vertex, equatorialAscendant, coAscendantKoch,
               coAscendantMunkasey, polarAscendant };
    },
    // House (1.0 .. 12.999) of an ecliptic longitude, cusps from houses().
    housePosition(cusps, lonDeg) {
      const view = f64(scratch, 12);
      for (let i = 0; i < 12; i++) view[i] = cusps[i] / DEG;
      return e.eph_house_position(scratch, lonDeg / DEG);
    },
    // { phaseAngle, phase (0..1), elongation, diameter (degrees), magnitude }.
    phenomena: (body, jdTt) => readPhenomena(e.eph_phenomena_tt(body, jdTt, scratch)),
    phenomenaUT: (body, jdUt) => readPhenomena(e.eph_phenomena_ut(body, jdUt, scratch)),
    // Event searches (UT in and out; null if none within maxDays).
    // With { ayanamsa } the longitude is sidereal: the ayanamsa (an Ayanamsa
    // system, or { jdT0, valueAtT0 } in degrees for a custom one) is taken at
    // the crossing itself, for sidereal returns and ingresses.
    longitudeCrossing(body, lonDeg, jdUt, direction = 1, maxDays = 400, { ayanamsa } = {}) {
      return crossing('eph_longitude_crossing', '_ut', body, lonDeg, jdUt, direction, maxDays, ayanamsa);
    },
    // Planetary nodes and apsides: the orbit's elements (degrees, AU) and its
    // ascending/descending nodes, perihelion and aphelion as points, each
    // heliocentric and geocentric.  null if unsupported or without data.
    orbit: (body, jdTt, method = OrbitMethod.Mean) =>
      readOrbit(e.eph_orbit_tt(body, jdTt, method, scratch)),
    orbitUT: (body, jdUt, method = OrbitMethod.Mean) =>
      readOrbit(e.eph_orbit_ut(body, jdUt, method, scratch)),
    // Heliocentric longitude crossing (TT in and out, or UT for heliocentricCrossingUT).
    heliocentricCrossing(body, lonDeg, jdTt, direction = 1, maxDays = 40000, { ayanamsa } = {}) {
      return crossing('eph_heliocentric_crossing', '', body, lonDeg, jdTt, direction, maxDays, ayanamsa);
    },
    heliocentricCrossingUT(body, lonDeg, jdUt, direction = 1, maxDays = 40000, { ayanamsa } = {}) {
      return crossing('eph_heliocentric_crossing', '_ut', body, lonDeg, jdUt, direction, maxDays, ayanamsa);
    },
    // TT in and out (UT for nodeCrossingUT): { jd, node: 'ascending' | 'descending', longitude }.
    nodeCrossing(body, jdTt, direction = 1, maxDays = 40) {
      return readNodeCrossing(e.eph_node_crossing(body, jdTt, direction, maxDays, scratch, scratch + 8));
    },
    nodeCrossingUT(body, jdUt, direction = 1, maxDays = 40) {
      return readNodeCrossing(e.eph_node_crossing_ut(body, jdUt, direction, maxDays, scratch, scratch + 8));
    },
    // TT in and out (UT for stationUT): { jd, turns: 'retrograde' | 'direct' }.
    station(body, jdTt, direction = 1, maxDays = 800) {
      return readStation(e.eph_station(body, jdTt, direction, maxDays, scratch));
    },
    stationUT(body, jdUt, direction = 1, maxDays = 800) {
      return readStation(e.eph_station_ut(body, jdUt, direction, maxDays, scratch));
    },
    // Eclipses (TT Julian days in and out, or UT for *UT variants; 0 marks a
    // phase that does not occur; null if not found).  type: EclipseType flags.
    solarEclipse(jdTt, direction = 1) {
      return readSolarEclipse(e.eph_solar_eclipse_next(jdTt, direction, scratch));
    },
    solarEclipseUT(jdUt, direction = 1) {
      return readSolarEclipse(e.eph_solar_eclipse_next_ut(jdUt, direction, scratch));
    },
    // The next/previous solar eclipse seen from a place (skips wholly
    // below-horizon eclipses by default; pass { includeBelowHorizon: true }
    // to include them).
    solarEclipseLocal(jdTt, lonDeg, latDeg, elevationM = 0, direction = 1,
                      { includeBelowHorizon = false } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      const flags = includeBelowHorizon ? 1 : 0;
      return readLocalSolarEclipse(e.eph_solar_eclipse_local(jdTt, obs, direction, flags, scratch));
    },
    solarEclipseLocalUT(jdUt, lonDeg, latDeg, elevationM = 0, direction = 1,
                        { includeBelowHorizon = false } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      const flags = includeBelowHorizon ? 1 : 0;
      return readLocalSolarEclipse(e.eph_solar_eclipse_local_ut(jdUt, obs, direction, flags, scratch));
    },
    // Where the shadow axis meets the Earth at jdTt: { latitude, longitude,
    // coreDiameterKm }, or null if it misses.
    solarEclipseWhere(jdTt) {
      if (e.eph_solar_eclipse_where(jdTt, scratch, scratch + 8, scratch + 16) !== 0)
        return null;
      const [lat, lon, coreDiameterKm] = f64(scratch, 3);
      return { latitude: lat * DEG, longitude: lon * DEG, coreDiameterKm };
    },
    solarEclipseWhereUT(jdUt) {
      if (e.eph_solar_eclipse_where_ut(jdUt, scratch, scratch + 8, scratch + 16) !== 0)
        return null;
      const [lat, lon, coreDiameterKm] = f64(scratch, 3);
      return { latitude: lat * DEG, longitude: lon * DEG, coreDiameterKm };
    },
    // The eclipse seen from a place at an instant: { type (0: none),
    // magnitude, obscuration, altitude, azimuth }.
    solarEclipseHow(jdTt, lonDeg, latDeg, elevationM = 0) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      if (e.eph_solar_eclipse_how(jdTt, obs, scratch) !== 0) return null;
      const type = i32(scratch, 1)[0];
      const [magnitude, obscuration, altitude, azimuth] = f64(scratch + 8, 4);
      return { type, magnitude, obscuration, altitude: altitude * DEG, azimuth: azimuth * DEG };
    },
    solarEclipseHowUT(jdUt, lonDeg, latDeg, elevationM = 0) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      if (e.eph_solar_eclipse_how_ut(jdUt, obs, scratch) !== 0) return null;
      const type = i32(scratch, 1)[0];
      const [magnitude, obscuration, altitude, azimuth] = f64(scratch + 8, 4);
      return { type, magnitude, obscuration, altitude: altitude * DEG, azimuth: azimuth * DEG };
    },
    lunarEclipse(jdTt, direction = 1) {
      return readLunarEclipse(e.eph_lunar_eclipse_next(jdTt, direction, scratch));
    },
    lunarEclipseUT(jdUt, direction = 1) {
      return readLunarEclipse(e.eph_lunar_eclipse_next_ut(jdUt, direction, scratch));
    },
    // When the Moon hides a planet, or a star (starFind's index); UT in and
    // out; null if it does not within maxDays.
    occultation(body, jdUt, direction = 1, maxDays = 7300) {
      return readOccultation(e.eph_occultation_next_ut(body, jdUt, direction, maxDays, scratch));
    },
    starOccultation(index, jdUt, direction = 1, maxDays = 7300) {
      return readOccultation(e.eph_star_occultation_next_ut(index, jdUt, direction, maxDays, scratch));
    },
    // Seen from a place, with the contacts.
    occultationLocal(body, jdUt, lonDeg, latDeg, elevationM = 0, direction = 1, maxDays = 7300,
                     { includeBelowHorizon = false } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      return readLocalOccultation(e.eph_occultation_local_ut(
        body, jdUt, obs, direction, maxDays, includeBelowHorizon ? 1 : 0, scratch));
    },
    starOccultationLocal(index, jdUt, lonDeg, latDeg, elevationM = 0, direction = 1, maxDays = 7300,
                         { includeBelowHorizon = false } = {}) {
      const obs = writeObserver(lonDeg, latDeg, elevationM);
      return readLocalOccultation(e.eph_star_occultation_local_ut(
        index, jdUt, obs, direction, maxDays, includeBelowHorizon ? 1 : 0, scratch));
    },
    // Minor planets (load a minor-planet file such as eph-minor.bin): the
    // body id for "433", "Eros" or "433 Eros" (usable with position(),
    // searches, phenomena, orbit()), or null.
    minorBody(name) {
      const i = withCString(name, (p) => e.eph_minor_find(p));
      return i < 0 ? null : MINOR_BASE + i;
    },
    minorCount: () => e.eph_minor_count(),
    // { body, number, name } of each loaded minor planet.
    minorList() {
      const n = e.eph_minor_count(), out = [];
      for (let i = 0; i < n; i++)
        out.push({ body: MINOR_BASE + i, number: e.eph_minor_number(i),
                   name: cString(e.eph_minor_name(i)) });
      return out;
    },
    // Fixed stars (load eph-stars.bin): index by name, "alf Leo" or "HIP n".
    starFind(name) {
      return withCString(name, (p) => e.eph_star_find(p));
    },
    // Listing the catalogue: indices 0 .. starCount() - 1.
    starCount: () => e.eph_star_count(),
    starName: (index) => cString(e.eph_star_name(index)),               // "Regulus"
    starDesignation: (index) => cString(e.eph_star_designation(index)), // "alf Leo" or ""
    starMagnitude: (index) => e.eph_star_magnitude(index),              // V
    starPosition(index, jdUt) {
      return readPosition(e.eph_star_position_apparent_ut(index, jdUt, scratch));
    },
    ayanamsa: (system, jdTt) => e.eph_ayanamsa(system, jdTt) * DEG,
    ayanamsaCustom: (jdT0, valueDegT0, jdTt) =>
      e.eph_ayanamsa_custom(jdT0, valueDegT0 / DEG, jdTt) * DEG,
    ayanamsaLahiri: (jdTt) => e.eph_ayanamsa_lahiri(jdTt) * DEG,
    ayanamsaName: (system) => cString(e.eph_ayanamsa_name(system)),
    // The linked library's version, e.g. "1.0.0".
    version: () => cString(e.eph_version()),

    // Utilities (degrees).
    midpoint: (aDeg, bDeg) => e.eph_midpoint(aDeg / DEG, bDeg / DEG) * DEG,
    // { sign (0 = Aries .. 11), degrees, minutes, seconds } within the sign.
    splitLongitude(lonDeg) {
      e.eph_split_longitude(lonDeg / DEG, scratch, scratch + 4, scratch + 8, scratch + 16);
      const [sign, degrees, minutes] = i32(scratch, 3);
      return { sign, degrees, minutes, seconds: f64(scratch + 16, 1)[0] };
    },
  };
}

// source: an ArrayBuffer / typed array with the .wasm bytes, or a
// WebAssembly.Module.
export async function fromWasm(source) {
  const result = await WebAssembly.instantiate(source, {});
  return wrapInstance(result.instance ?? result);
}

// Synchronous version of fromWasm (Node, Workers, or a pre-compiled
// WebAssembly.Module; browsers may disallow compiling > 4 KB synchronously
// on the main thread).
export function fromWasmSync(source) {
  const mod = source instanceof WebAssembly.Module
    ? source : new WebAssembly.Module(source);
  return wrapInstance(new WebAssembly.Instance(mod, {}));
}
