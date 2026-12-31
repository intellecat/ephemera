// Types for @astrologer/ephemera.  Angles in degrees, distances in AU,
// times as Julian days (UT or TT as named).

/** This wrapper's version, e.g. "1.0.0" (eph.version() gives the WebAssembly module's). */
export declare const VERSION: string;

export declare const Body: {
  readonly Mercury: 0;
  readonly Venus: 1;
  readonly Earth: 2;
  readonly Mars: 3;
  readonly Jupiter: 4;
  readonly Saturn: 5;
  readonly Uranus: 6;
  readonly Neptune: 7;
  readonly Pluto: 8;
  readonly Sun: 9;
  readonly Moon: 10;
  readonly Ceres: 11;
  readonly Pallas: 12;
  readonly Juno: 13;
  readonly Vesta: 14;
  readonly Chiron: 15;
  readonly MeanNode: 16;
  readonly TrueNode: 17;
  readonly MeanLilith: 18;
  readonly OscuLilith: 19;
  readonly Cupido: 20;
  readonly Hades: 21;
  readonly Zeus: 22;
  readonly Kronos: 23;
  readonly Apollon: 24;
  readonly Admetos: 25;
  readonly Vulkanus: 26;
  readonly Poseidon: 27;
};
export type Body = (typeof Body)[keyof typeof Body] | number; // or a minor-planet id

export declare const Ayanamsa: {
  readonly Lahiri: 0;
  readonly FaganBradley: 1;
  readonly Raman: 2;
  readonly Krishnamurti: 3;
  readonly Yukteshwar: 4;
  readonly DeLuce: 5;
  readonly UshaShashi: 6;
  readonly DjwhalKhul: 7;
  readonly JnBhasin: 8;
  readonly BabylonianKugler1: 9;
  readonly BabylonianKugler2: 10;
  readonly BabylonianKugler3: 11;
  readonly BabylonianHuber: 12;
  readonly BabylonianEtaPiscium: 13;
  readonly BabylonianAldebaran: 14;
  readonly Hipparchos: 15;
  readonly Sassanian: 16;
  readonly J2000: 17;
  readonly J1900: 18;
  readonly B1950: 19;
  readonly Suryasiddhanta: 20;
  readonly SuryasiddhantaMeanSun: 21;
  readonly Aryabhata: 22;
  readonly AryabhataMeanSun: 23;
  readonly SsRevati: 24;
  readonly SsCitra: 25;
  readonly Skydram: 26;
  readonly Aryabhata522: 27;
  readonly BabylonianBritton: 28;
  readonly GalacticEquatorFiorenza: 29;
  readonly VettiusValens: 30;
  readonly Lahiri1940: 31;
  readonly LahiriVp285: 32;
  readonly KrishnamurtiSenthilathiban: 33;
  readonly LahiriIcrc: 34;
  readonly TrueCitra: 35;
  readonly TrueRevati: 36;
  readonly TruePushya: 37;
  readonly TrueMula: 38;
  readonly GalacticCenter: 39;
  readonly GalacticCenterBrand: 40;
  readonly GalacticCenterCochrane: 41;
};
export type Ayanamsa = (typeof Ayanamsa)[keyof typeof Ayanamsa];

export declare const HouseSystem: {
  readonly WholeSign: 0;
  readonly Equal: 1;
  readonly Porphyry: 2;
  readonly Placidus: 3;
  readonly Koch: 4;
  readonly Regiomontanus: 5;
  readonly Campanus: 6;
  readonly Alcabitius: 7;
  readonly Topocentric: 8;
  readonly Vehlow: 9;
  readonly EqualMC: 10;
  readonly EqualAries: 11;
  readonly Meridian: 12;
  readonly Morinus: 13;
  /** Carter's poli-equatorial: equal steps of right ascension from the Ascendant's. */
  readonly Carter: 14;
  /** Azimuthal: equal steps of azimuth from the east point. */
  readonly Horizon: 15;
  /** Krusinski-Pisa-Goelzer. */
  readonly Krusinski: 16;
  /** Knegt's APC: the Ascendant's parallel, its semi-arcs trisected. */
  readonly APC: 17;
  /** Midpoints of the Porphyry cusps. */
  readonly Sripati: 18;
  /** Pullen sinusoidal delta ("Neo-Porphyry"). */
  readonly PullenSD: 19;
  /** Pullen sinusoidal ratio. */
  readonly PullenSR: 20;
  /** Makransky's Sunshine houses: needs a data file; undefined where the Sun does not rise or set. */
  readonly Sunshine: 21;
};
export type HouseSystem = (typeof HouseSystem)[keyof typeof HouseSystem];

export declare const EclipseType: {
  readonly Total: 1;
  readonly Annular: 2;
  readonly Hybrid: 4;
  readonly Partial: 8;
  readonly Penumbral: 16;
  readonly NonCentral: 32;
};
export type EclipseType = (typeof EclipseType)[keyof typeof EclipseType];

/** What a data file holds (flags). */
export declare const DataContents: {
  /** The analytical series: planets, Moon, Pluto. */
  readonly Series: 1;
  /** DE440 or DE441 tables. */
  readonly Tables: 2;
  /** Chiron, or Ceres to Vesta and Chiron. */
  readonly Asteroids: 4;
  /** Minor planets. */
  readonly Minor: 8;
  readonly Stars: 16;
};

export declare const RiseEvent: {
  readonly Rise: 0;
  readonly Set: 1;
  readonly UpperTransit: 2;
  readonly LowerTransit: 3;
};
export type RiseEvent = (typeof RiseEvent)[keyof typeof RiseEvent];

export declare const RiseFlag: {
  readonly DiscUpper: 0;
  readonly DiscCenter: 1;
  readonly DiscLower: 2;
  readonly NoRefraction: 4;
};
export type RiseFlag = (typeof RiseFlag)[keyof typeof RiseFlag];

export declare const OrbitMethod: {
  /** Secular mean elements (Simon et al. 1994 / Meeus ch. 31): Mercury..Neptune. */
  readonly Mean: 0;
  /** From the position and velocity: planets but the Earth, Pluto, minor bodies. */
  readonly Osculating: 1;
};
export type OrbitMethod = (typeof OrbitMethod)[keyof typeof OrbitMethod];

export interface OrbitPoints {
  ascendingNode: Position;
  descendingNode: Position;
  perihelion: Position;
  aphelion: Position;
}

/** A heliocentric orbit, mean ecliptic and equinox of date. */
export interface Orbit {
  semiMajorAxis: number;
  eccentricity: number;
  inclination: number;
  /** Longitude of the ascending node. */
  node: number;
  /** Longitude of perihelion. */
  perihelion: number;
  heliocentric: OrbitPoints;
  /** Geometric, with nutation in longitude (like the apparent positions). */
  geocentric: OrbitPoints;
}

/** An ayanamsa system, or a custom one: its value (degrees) at a TT Julian
 *  day, carried by the IAU 2006 precession. */
export type AyanamsaOption = Ayanamsa | { jdT0: number; valueAtT0: number };

export interface Position {
  longitude: number;
  latitude: number;
  distance: number;
  longitudeSpeed: number;
  latitudeSpeed: number;
  distanceSpeed: number;
}

export interface HouseAngles {
  ascendant: number;
  mc: number;
  armc: number;
  vertex: number;
  equatorialAscendant: number;
  coAscendantKoch: number;
  coAscendantMunkasey: number;
  polarAscendant: number;
}

export interface Phenomena {
  phaseAngle: number;
  /** Illuminated fraction, 0..1. */
  phase: number;
  elongation: number;
  diameter: number;
  magnitude: number;
}

export interface Horizontal {
  /** Clockwise from north, degrees [0, 360). */
  azimuth: number;
  /** True (airless) topocentric altitude, degrees. */
  altitude: number;
  /** Refracted altitude, degrees. */
  apparentAltitude: number;
}

export interface RiseSetOptions {
  /** Bitwise combination of RiseFlag (default: DiscUpper + refraction). */
  flags?: number;
  /** Target altitude in degrees: 0 for the horizon.  For civil/nautical/
   *  astronomical twilight use -6/-12/-18 with
   *  flags: RiseFlag.DiscCenter | RiseFlag.NoRefraction (the default upper
   *  limb + refraction gives dawn minutes early). */
  horizonAlt?: number;
  pressureHpa?: number;
  tempC?: number;
}

/** Times are TT Julian days (or UT for *UT methods); 0 marks a phase that does not occur. */
export interface SolarEclipse {
  /** EclipseType flags. */
  type: number;
  maximum: number;
  gamma: number;
  magnitude: number;
  latitude: number;
  longitude: number;
  saros: number;
  /** 1-based member index within the Saros series (0 if outside 0..180). */
  sarosMember: number;
  partialBegin: number;
  partialEnd: number;
  centralBegin: number;
  centralEnd: number;
  centerLineBegin: number;
  centerLineEnd: number;
  /** Core shadow diameter at greatest eclipse, km (0 if non-central or partial). */
  coreDiameterKm: number;
}

/**
 * Local solar eclipse circumstances (TT, or UT for `solarEclipseLocalUT`).
 * `maximum`, `magnitude`, `obscuration`, `altitude`, and `azimuth` always
 * describe the geometric instant of greatest eclipse; when `maxVisible` is
 * false and `partialVisible` is true, call `solarEclipseHow` (or
 * `solarEclipseHowUT`) at `sunrise` or `sunset` for the maximum visible state.
 */
export interface LocalSolarEclipse {
  type: number;
  maximum: number;
  firstContact: number;
  secondContact: number;
  thirdContact: number;
  fourthContact: number;
  magnitude: number;
  obscuration: number;
  /** True Sun altitude at maximum, degrees. */
  altitude: number;
  /** Sun azimuth clockwise from north at maximum, degrees. */
  azimuth: number;
  saros: number;
  /** 1-based member index within the Saros series. */
  sarosMember: number;
  /** Sunrise between first and fourth contact (0 if none). */
  sunrise: number;
  /** Sunset between first and fourth contact (0 if none). */
  sunset: number;
  /** True if any phase of the eclipse occurs above the horizon. */
  partialVisible: boolean;
  /** True if maximum eclipse occurs above the horizon. */
  maxVisible: boolean;
}

export interface LunarEclipse {
  type: number;
  maximum: number;
  gamma: number;
  umbralMagnitude: number;
  penumbralMagnitude: number;
  saros: number;
  /** 1-based member index within the Saros series. */
  sarosMember: number;
  penumbralBegin: number;
  penumbralEnd: number;
  partialBegin: number;
  partialEnd: number;
  totalBegin: number;
  totalEnd: number;
}

/** The Moon hides a planet or a star, seen from anywhere; UT. */
export interface Occultation {
  /** The Moon's shadow axis nearest the Earth's centre. */
  maximum: number;
  /** First and last contact anywhere on the Earth. */
  begin: number;
  end: number;
  /** Where it is central, or nearest to it, degrees. */
  latitude: number;
  longitude: number;
  /** Axis distance from the Earth's centre, Earth radii (negative: south). */
  gamma: number;
}

/** An occultation seen from a place; UT, degrees. */
export interface LocalOccultation {
  /** EclipseType.Total, or Partial when a planet is only grazed. */
  type: number;
  maximum: number;
  /** The disappearance begins and is complete (the same for a star), ... */
  firstContact: number;
  secondContact: number;
  /** ... the reappearance begins and is complete; 0 when partial. */
  thirdContact: number;
  fourthContact: number;
  /** Fraction of the planet's diameter covered. */
  magnitude: number;
  /** The body's true altitude and azimuth at maximum. */
  altitude: number;
  azimuth: number;
  /** The Sun's altitude at maximum: above 0 it is daylight. */
  sunAltitude: number;
  /** Whether the body is above the horizon at first and at fourth contact. */
  beginVisible: boolean;
  endVisible: boolean;
}

/** A loaded data file. */
export interface DataFile {
  /** DataContents flags. */
  contents: number;
  /** The dates covered, TT; 0 for stars.  A series (the built-in data) is less
   *  accurate outside them; the other files give nothing outside. */
  jdBegin: number;
  jdEnd: number;
  /** Bytes. */
  size: number;
  /** The file's own description, e.g. `DE440 table 1900-2000, 0.002"`. */
  description: string;
}

export interface Ephemeris {
  /** Load a data file's bytes; false if rejected. */
  loadData(bytes: Uint8Array): boolean;
  unloadData(): void;
  /** Reload the built-in data (false for modules without any). */
  loadEmbedded(): boolean;
  /** The data files loaded, built-in data included, in load order. */
  dataFiles(): DataFile[];

  julianDate(year: number, month: number, day: number): number;
  deltaT(year: number): number;
  /** UT to TT and back, Delta-T taken at the date. */
  utToTt(jdUt: number): number;
  ttToUt(jdTt: number): number;
  /** Inverse of julianDate; `day` carries the fraction of the day. */
  calendarDate(jd: number): { year: number; month: number; day: number };
  /** Civil UTC (leap seconds from 1972) to TT and UT; null for an invalid date. */
  utcToJd(year: number, month: number, day: number, hour?: number, minute?: number,
          second?: number): { jdTt: number; jdUt: number } | null;
  /** TDB - TT, seconds. */
  tdbMinusTt(jdTt: number): number;
  /** Greenwich apparent sidereal time (IAU 2006), degrees. */
  siderealTime(jdUt: number): number;
  /** Apparent minus mean solar time, minutes; null without the Sun's data. */
  equationOfTime(jdUt: number): number | null;
  /** Mean obliquity of the ecliptic (IAU 2006), degrees. */
  meanObliquity(jdTt: number): number;
  /** True obliquity of the ecliptic (mean + nutation), degrees. */
  trueObliquity(jdTt: number): number;
  /** Nutation in longitude and obliquity (IAU 2000B), degrees. */
  nutation(jdTt: number): { longitude: number; obliquity: number };
  /** Apparent ecliptic to equatorial coordinates (true obliquity), degrees. */
  eclipticToEquatorial(lon: number, lat: number, jdTt: number):
    { rightAscension: number; declination: number };
  /** Apparent ecliptic + daily speeds to equatorial RA/Dec + daily speeds (deg, deg/day). */
  eclipticToEquatorialSpeed(lon: number, lat: number, lonSpeed: number, latSpeed: number,
                            jdTt: number): {
    rightAscension: number;
    declination: number;
    rightAscensionSpeed: number;
    declinationSpeed: number;
  };
  /** Atmospheric refraction (degrees) to add to true altitude (Saemundsson 1986). */
  refraction(trueAltDeg: number, options?: { pressureHpa?: number; tempC?: number }): number;
  /** Equatorial RA/Dec to horizontal azimuth (clockwise from N) & true altitude, degrees. */
  equatorialToHorizontal(ra: number, dec: number, jdUt: number, lon: number, lat: number):
    { azimuth: number; altitude: number };
  /** Topocentric horizontal coordinates with refraction; null without data. */
  horizontal(body: Body, jdUt: number, lon: number, lat: number, elevationM?: number,
             options?: { pressureHpa?: number; tempC?: number }): Horizontal | null;
  starHorizontal(index: number, jdUt: number, lon: number, lat: number, elevationM?: number,
                 options?: { pressureHpa?: number; tempC?: number }): Horizontal | null;
  /** Next rise, set, or transit after jdUt (UT in and out); null if circumpolar or never rises. */
  riseSet(body: Body, event: RiseEvent, jdUt: number, lon: number, lat: number,
          elevationM?: number, options?: RiseSetOptions): number | null;
  starRiseSet(index: number, event: RiseEvent, jdUt: number, lon: number, lat: number,
              elevationM?: number, options?: RiseSetOptions): number | null;

  /** Geocentric position, apparent by default; null without data. */
  position(body: Body, jdUt: number, options?: { apparent?: boolean }): Position | null;
  positionTT(body: Body, jdTt: number, options?: { apparent?: boolean }): Position | null;
  /** Heliocentric ecliptic of date; null for the Sun, the Moon or without data. */
  heliocentric(body: Body, jdTt: number):
    { longitude: number; latitude: number; distance: number } | null;
  heliocentricUT(body: Body, jdUt: number):
    { longitude: number; latitude: number; distance: number } | null;
  /** "Sun", "Moon", ... */
  bodyName(body: Body): string;
  topocentric(body: Body, jdUt: number, lon: number, lat: number, elevationM?: number): Position | null;

  ascMc(jdUt: number, lon: number, lat: number): { asc: number; mc: number };
  /** Twelve cusps; null on error. */
  houses(jdUt: number, lon: number, lat: number, system?: HouseSystem): number[] | null;
  /** houses() plus `fallback`: true where the system is undefined (Placidus,
   *  Koch, Alcabitius inside the polar circles) and Porphyry was used. */
  housesInfo(jdUt: number, lon: number, lat: number, system?: HouseSystem):
    { cusps: number[]; fallback: boolean } | null;
  houseAngles(jdUt: number, lon: number, lat: number): HouseAngles;
  /** House 1.0 .. 12.999 of a longitude, given cusps from houses(). */
  housePosition(cusps: number[], lon: number): number;

  phenomena(body: Body, jdTt: number): Phenomena | null;
  phenomenaUT(body: Body, jdUt: number): Phenomena | null;

  /** UT in and out; null if not found within maxDays.  With `ayanamsa`
   *  the longitude is sidereal: minus the ayanamsa and the nutation at the crossing
   *  (sidereal returns, ingresses). */
  longitudeCrossing(body: Body, lon: number, jdUt: number, direction?: 1 | -1,
                    maxDays?: number, options?: { ayanamsa?: AyanamsaOption }): number | null;
  /** Planetary nodes and apsides; null if unsupported or without data. */
  orbit(body: Body, jdTt: number, method?: OrbitMethod): Orbit | null;
  orbitUT(body: Body, jdUt: number, method?: OrbitMethod): Orbit | null;
  /** Heliocentric longitude crossing; TT in and out. */
  heliocentricCrossing(body: Body, lon: number, jdTt: number, direction?: 1 | -1,
                       maxDays?: number, options?: { ayanamsa?: AyanamsaOption }): number | null;
  /** UT in and out. */
  heliocentricCrossingUT(body: Body, lon: number, jdUt: number, direction?: 1 | -1,
                         maxDays?: number, options?: { ayanamsa?: AyanamsaOption }): number | null;
  /** TT in and out. */
  nodeCrossing(body: Body, jdTt: number, direction?: 1 | -1, maxDays?: number):
    { jd: number; node: 'ascending' | 'descending'; longitude: number } | null;
  /** UT in and out. */
  nodeCrossingUT(body: Body, jdUt: number, direction?: 1 | -1, maxDays?: number):
    { jd: number; node: 'ascending' | 'descending'; longitude: number } | null;
  /** TT in and out. */
  station(body: Body, jdTt: number, direction?: 1 | -1, maxDays?: number):
    { jd: number; turns: 'retrograde' | 'direct' } | null;
  /** UT in and out. */
  stationUT(body: Body, jdUt: number, direction?: 1 | -1, maxDays?: number):
    { jd: number; turns: 'retrograde' | 'direct' } | null;

  solarEclipse(jdTt: number, direction?: 1 | -1): SolarEclipse | null;
  solarEclipseUT(jdUt: number, direction?: 1 | -1): SolarEclipse | null;
  /** Next/previous solar eclipse seen from a place (skips wholly below-horizon
   *  eclipses by default). */
  solarEclipseLocal(jdTt: number, lon: number, lat: number, elevationM?: number,
                    direction?: 1 | -1, options?: { includeBelowHorizon?: boolean }): LocalSolarEclipse | null;
  solarEclipseLocalUT(jdUt: number, lon: number, lat: number, elevationM?: number,
                      direction?: 1 | -1, options?: { includeBelowHorizon?: boolean }): LocalSolarEclipse | null;
  /** Where the shadow axis meets the Earth; null if it misses. */
  solarEclipseWhere(jdTt: number): { latitude: number; longitude: number; coreDiameterKm: number } | null;
  solarEclipseWhereUT(jdUt: number): { latitude: number; longitude: number; coreDiameterKm: number } | null;
  /** The solar eclipse seen from a place at an instant (type 0: none). */
  solarEclipseHow(jdTt: number, lon: number, lat: number, elevationM?: number):
    { type: number; magnitude: number; obscuration: number; altitude: number; azimuth: number } | null;
  solarEclipseHowUT(jdUt: number, lon: number, lat: number, elevationM?: number):
    { type: number; magnitude: number; obscuration: number; altitude: number; azimuth: number } | null;
  lunarEclipse(jdTt: number, direction?: 1 | -1): LunarEclipse | null;
  lunarEclipseUT(jdUt: number, direction?: 1 | -1): LunarEclipse | null;

  /** The next/previous time the Moon hides a planet from somewhere on the
   *  Earth; null if none within maxDays (default 7300).  UT. */
  occultation(body: Body, jdUt: number, direction?: 1 | -1, maxDays?: number): Occultation | null;
  /** The same for a star (index from starFind). */
  starOccultation(index: number, jdUt: number, direction?: 1 | -1, maxDays?: number): Occultation | null;
  /** Seen from a place, with the contacts (skips those below the horizon by default). */
  occultationLocal(body: Body, jdUt: number, lon: number, lat: number, elevationM?: number,
                   direction?: 1 | -1, maxDays?: number,
                   options?: { includeBelowHorizon?: boolean }): LocalOccultation | null;
  starOccultationLocal(index: number, jdUt: number, lon: number, lat: number, elevationM?: number,
                       direction?: 1 | -1, maxDays?: number,
                       options?: { includeBelowHorizon?: boolean }): LocalOccultation | null;

  /** Star index by name, "alf Leo" or "HIP 49669"; -1 if unknown. */
  starFind(name: string): number;
  /** The body id of a loaded minor planet: "433", "Eros" or "433 Eros";
   *  null if none is loaded.  Works with position(), searches, phenomena(),
   *  orbit() and heliocentric(). */
  minorBody(name: string): number | null;
  minorCount(): number;
  minorList(): { body: number; number: number; name: string }[];
  /** Number of stars loaded (0 without eph-stars.bin); indices 0 .. count - 1. */
  starCount(): number;
  /** IAU name, e.g. "Regulus". */
  starName(index: number): string;
  /** Bayer designation, e.g. "alf Leo", or "". */
  starDesignation(index: number): string;
  /** V magnitude. */
  starMagnitude(index: number): number;
  starPosition(index: number, jdUt: number): Position | null;

  ayanamsa(system: Ayanamsa, jdTt: number): number;
  ayanamsaCustom(jdT0: number, valueAtT0: number, jdTt: number): number;
  ayanamsaLahiri(jdTt: number): number;
  /** "Lahiri", "Fagan/Bradley", ... */
  ayanamsaName(system: Ayanamsa): string;
  /** The linked library's version, e.g. "1.0.0". */
  version(): string;

  /** Midpoint of the shorter arc between two longitudes, degrees. */
  midpoint(a: number, b: number): number;
  /** Zodiac sign (0 = Aries .. 11) and the position within it. */
  splitLongitude(lon: number): { sign: number; degrees: number; minutes: number; seconds: number };
}

/** Create an ephemeris from a packaged WebAssembly module and data files
 *  (Node: read from the package; browsers and bundlers: fetched). */
export declare function createEphemera(options?: {
  module?: ModuleName;
  data?: (DataName | Uint8Array)[];
}): Promise<Ephemeris>;

/** Synchronous version of createEphemera for Node / server runtimes. */
export declare function createEphemeraSync(options?: {
  module?: ModuleName;
  data?: (DataName | Uint8Array)[];
}): Ephemeris;

/** Create an ephemeris from .wasm bytes (or a compiled module) you load
 *  yourself. */
export declare function fromWasm(
  source: BufferSource | WebAssembly.Module): Promise<Ephemeris>;

/** Synchronous version of fromWasm (Node, Workers, or a pre-compiled
 *  WebAssembly.Module). */
export declare function fromWasmSync(
  source: BufferSource | WebAssembly.Module): Ephemeris;

export type ModuleName = '1as' | '1as-chiron' | 'core' | 'lite';
/** Packaged data files (data/eph-<name>.bin). */
export type DataName =
  | '1as' | '1as-chiron' | '01as' | '01as-chiron' | 'chiron' | 'asteroids' | 'stars';
