// Smoke test of the staged npm package (make npm-test).
// Usage: node tests/test_npm.mjs <package dir>
import { pathToFileURL } from 'url';
import { join, resolve } from 'path';
import { readFileSync } from 'fs';

const dir = resolve(process.argv[2]);
const { createEphemera, createEphemeraSync, fromWasmSync, VERSION, Body, DataContents, HouseSystem,
        Ayanamsa, RiseEvent, RiseFlag } =
  await import(pathToFileURL(join(dir, 'index.mjs')).href);
let fails = 0;
const check = (ok, what) => { if (!ok) { console.log('FAIL:', what); fails++; } };

const eph = await createEphemera();
check(VERSION === JSON.parse(readFileSync(join(dir, 'package.json'), 'utf8')).version, 'VERSION matches package.json');
const jd = eph.julianDate(2026, 1, 1.5);
check(eph.position(Body.Moon, jd) !== null, 'default module: Moon');
// A release of the npm packages alone leaves the module's patch number behind.
const minor = (v) => v.split('.').slice(0, 2).join('.');
check(minor(eph.version()) === minor(VERSION), `module version ${eph.version()} ~ ${VERSION}`);
check(eph.houses(jd, -0.1278, 51.5074, HouseSystem.Placidus)?.length === 12, 'houses');
check(Math.abs(eph.ayanamsa(Ayanamsa.Lahiri, 2451545.0) - 23.857092325) < 1e-6, 'Lahiri');

for (const module of ['1as-chiron', 'core', 'lite']) {
  const e = await createEphemera({ module, data: module === 'core' ? ['01as', 'chiron', 'stars'] : [] });
  check(e.position(Body.Sun, jd) !== null || module === 'lite', `${module}: Sun`);
}
const core = await createEphemera({ module: 'core', data: ['01as', 'chiron', 'stars', 'asteroids'] });
check(core.position(Body.Chiron, jd) !== null && core.position(Body.Ceres, jd) !== null,
      'core + data: Chiron, Ceres');
check(core.starFind('Regulus') >= 0, 'core + stars: Regulus');
{
  const n = core.starCount();
  const reg = core.starFind('Regulus');
  let roundTrip = true;
  for (let i = 0; i < n; i++) if (core.starFind(core.starName(i)) !== i) roundTrip = false;
  check(n === 411 && roundTrip && core.starName(reg) === 'Regulus' &&
        core.starDesignation(reg) === 'alf Leo' && Math.abs(core.starMagnitude(reg) - 1.4) < 0.1,
        `star listing (${n} stars)`);
}
check(core.solarEclipse(2460400.0)?.saros === 139, 'core: eclipse');
{
  /* 0.6.0 features: sync constructors, conveniences, horizon/rise-set, eclipses. */
  const sync = createEphemeraSync({ module: '1as', data: ['stars'] });
  check(typeof fromWasmSync === 'function', 'fromWasmSync exported');
  check(Math.abs(sync.position(Body.Moon, jd).longitude - eph.position(Body.Moon, jd).longitude) < 1e-12,
        'createEphemeraSync matches async');
  const nut = sync.nutation(2451545.0);
  check(Math.abs(sync.trueObliquity(2451545.0) - (sync.meanObliquity(2451545.0) + nut.obliquity)) < 1e-12,
        'trueObliquity');
  const m = sync.positionTT(Body.Moon, 2461041.5);
  const eq = sync.eclipticToEquatorialSpeed(m.longitude, m.latitude, m.longitudeSpeed, m.latitudeSpeed, 2461041.5);
  check(Number.isFinite(eq.rightAscensionSpeed) && Math.abs(eq.rightAscensionSpeed) > 5,
        'eclipticToEquatorialSpeed');
  check(sync.refraction(0) > 0.45 && sync.refraction(0) < 0.52, 'refraction at 0 deg');
  const hz = sync.horizontal(Body.Sun, sync.julianDate(2026, 6, 21.5), 0, 51.4769);
  check(hz && hz.altitude > 60 && hz.apparentAltitude > hz.altitude && hz.azimuth > 175 && hz.azimuth < 185,
        'horizontal Sun at Greenwich noon');
  const rise = sync.riseSet(Body.Sun, RiseEvent.Rise, sync.julianDate(2026, 6, 21.0), 0, 51.4769, 0,
                            { flags: RiseFlag.DiscUpper });
  check(rise !== null && (rise - sync.julianDate(2026, 6, 21.0)) * 24 > 3.5 &&
        (rise - sync.julianDate(2026, 6, 21.0)) * 24 < 4.0, 'riseSet Sun Greenwich solstice');
  const sirius = sync.starFind('Sirius');
  check(sync.starHorizontal(sirius, jd, 0, 51.4769) !== null &&
        sync.starRiseSet(sirius, RiseEvent.Rise, jd, 0, 51.4769) !== null,
        'starHorizontal & starRiseSet');
  const se = sync.solarEclipse(sync.julianDate(2027, 8, 1.0));
  check(se && se.saros === 136 && se.sarosMember === 38 && se.coreDiameterKm > 245 && se.coreDiameterKm < 265,
        'solarEclipse sarosMember & coreDiameterKm');
  const wh = sync.solarEclipseWhere(se.maximum);
  check(wh && Math.abs(wh.coreDiameterKm - se.coreDiameterKm) < 1e-6, 'solarEclipseWhere coreDiameterKm');
  const loc = sync.solarEclipseLocal(sync.julianDate(2026, 8, 1.0), -3.7038, 40.4168);
  check(loc && loc.saros === 126 && loc.sarosMember === 48 && loc.partialVisible && loc.maxVisible &&
        loc.sunset > 0 && loc.azimuth > 260 && loc.azimuth < 310, 'solarEclipseLocal horizon fields');
  const locUt = sync.solarEclipseLocalUT(sync.julianDate(2026, 8, 1.0), -3.7038, 40.4168);
  check(locUt && Math.abs(locUt.maximum - sync.ttToUt(loc.maximum)) < 1e-5, 'solarEclipseLocalUT');
  const le = sync.lunarEclipseUT(sync.julianDate(2026, 3, 1.0));
  check(le && le.saros === 133 && le.sarosMember === 27, 'lunarEclipseUT sarosMember');
}

// What is loaded, and the UT searches against the TT ones.
{
  const e = await createEphemera({ module: 'core', data: ['1as-chiron', 'stars'] });
  const [series, stars, ...more] = e.dataFiles();
  check(more.length === 0 && series.contents === (DataContents.Series | DataContents.Asteroids) &&
        Math.abs(series.jdBegin - e.julianDate(1550, 1, 1)) < 400 && series.size > 100000 &&
        series.description.startsWith('series: VSOP87D') &&
        stars.contents === DataContents.Stars && stars.jdBegin === 0, 'dataFiles');
  e.unloadData();
  check(e.dataFiles().length === 0, 'dataFiles after unloadData');
  const tt = eph.station(Body.Mercury, eph.utToTt(jd)), ut = eph.stationUT(Body.Mercury, jd);
  check(tt && ut && tt.turns === ut.turns && Math.abs(eph.ttToUt(tt.jd) - ut.jd) < 1e-8, 'stationUT');
}

// NaN input: NaN out, no trap (native builds used to crash on it).
check(Number.isNaN(eph.deltaT(NaN)), 'deltaT(NaN)');
eph.position(Body.Sun, NaN);
check(eph.riseSet(Body.Sun, 0, jd, 0, NaN) === null && eph.riseSet(Body.Sun, 0, NaN, 0, 51.5) === null,
      'riseSet with NaN latitude or date is null');

let threw = false;
try { await createEphemera({ module: 'nope' }); } catch { threw = true; }
check(threw, 'unknown module rejected');

if (fails === 0) console.log('All npm package checks passed.');
process.exit(fails === 0 ? 0 : 1);
