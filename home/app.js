async function loadEphemeraModule() {
  for (const path of ['./ephemera/index.mjs', '../build/npm/index.mjs']) {
    try {
      return await import(path);
    } catch {
      // try fallback
    }
  }
  throw new Error('Could not load Ephemera WASM module.');
}

const SIGNS = [
  { abbr: 'Ari', glyph: '♈\uFE0E' }, { abbr: 'Tau', glyph: '♉\uFE0E' },
  { abbr: 'Gem', glyph: '♊\uFE0E' }, { abbr: 'Can', glyph: '♋\uFE0E' },
  { abbr: 'Leo', glyph: '♌\uFE0E' }, { abbr: 'Vir', glyph: '♍\uFE0E' },
  { abbr: 'Lib', glyph: '♎\uFE0E' }, { abbr: 'Sco', glyph: '♏\uFE0E' },
  { abbr: 'Sag', glyph: '♐\uFE0E' }, { abbr: 'Cap', glyph: '♑\uFE0E' },
  { abbr: 'Aqu', glyph: '♒\uFE0E' }, { abbr: 'Pis', glyph: '♓\uFE0E' },
];

const BODY_META = [
  { key: 'Sun', label: 'Sun', glyph: '☉\uFE0E' },
  { key: 'Moon', label: 'Moon', glyph: '☽\uFE0E' },
  { key: 'Mercury', label: 'Mercury', glyph: '☿\uFE0E' },
  { key: 'Venus', label: 'Venus', glyph: '♀\uFE0E' },
  { key: 'Mars', label: 'Mars', glyph: '♂\uFE0E' },
  { key: 'Jupiter', label: 'Jupiter', glyph: '♃\uFE0E' },
  { key: 'Saturn', label: 'Saturn', glyph: '♄\uFE0E' },
  { key: 'Uranus', label: 'Uranus', glyph: '♅\uFE0E' },
  { key: 'Neptune', label: 'Neptune', glyph: '♆\uFE0E' },
  { key: 'Pluto', label: 'Pluto', glyph: '♇\uFE0E' },
  { key: 'Chiron', label: 'Chiron', glyph: '⚷\uFE0E' },
  { key: 'TrueNode', label: 'True Node', glyph: '☊\uFE0E' },
  { key: 'MeanLilith', label: 'Mean Lilith', glyph: '⚸\uFE0E' },
];

const ACCURACY_DATA = {
  '1as': { maxScale: 0.65, rows: [['Mercury',0.48],['Venus',0.57],['Mars',0.56],['Jupiter',0.36],['Saturn',0.47],['Uranus',0.48],['Neptune',0.46],['Pluto',0.03],['Sun',0.11],['Moon',0.62]] },
  '01as': { maxScale: 0.25, rows: [['Mercury',0.09],['Venus',0.11],['Mars',0.13],['Jupiter',0.11],['Saturn',0.05],['Uranus',0.07],['Neptune',0.04],['Pluto',0.03],['Sun',0.02],['Moon',0.21]] },
  'full': { maxScale: 0.2, rows: [['Mercury',0.03],['Venus',0.04],['Mars',0.13],['Jupiter',0.09],['Saturn',0.04],['Uranus',0.03],['Neptune',0.01],['Pluto',0.03],['Sun',0.02],['Moon',0.16]] },
  'de440': { maxScale: 0.005, rows: [['Mercury',0.004],['Venus',0.004],['Mars',0.004],['Jupiter',0.004],['Saturn',0.004],['Uranus',0.004],['Neptune',0.004],['Pluto',0.004],['Sun',0.004],['Moon',0.004]] },
};

const norm360 = (a) => ((a % 360) + 360) % 360;
const escHtml = (s) => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
const r2 = (n, d = 4) => Number(n.toFixed(d));

function formatZodiac(lon) {
  const n = norm360(lon);
  const s = SIGNS[Math.floor(n / 30)];
  const d = Math.floor(n % 30);
  const rem = (n % 1) * 60;
  const m = Math.floor(rem);
  const sec = Math.floor((rem % 1) * 60);
  return `${String(d).padStart(2, '0')}°${String(m).padStart(2, '0')}'${String(sec).padStart(2, '0')}" ${s.glyph} ${s.abbr}`;
}

function formatZodiacShort(lon) {
  const n = norm360(lon);
  const s = SIGNS[Math.floor(n / 30)];
  return `${Math.floor(n % 30)}°${String(Math.floor((n % 1) * 60)).padStart(2, '0')}' ${s.abbr}`;
}

function formatRA(deg) {
  const hrs = norm360(deg) / 15;
  const h = Math.floor(hrs);
  const m = Math.floor((hrs - h) * 60);
  return `${String(h).padStart(2, '0')}h ${String(m).padStart(2, '0')}m`;
}

function formatDec(deg) {
  const sign = deg >= 0 ? '+' : '-';
  const a = Math.abs(deg);
  const d = Math.floor(a);
  const m = Math.floor((a - d) * 60);
  return `${sign}${String(d).padStart(2, '0')}°${String(m).padStart(2, '0')}'`;
}

function formatUtc(eph, jd) {
  const c = eph.calendarDate(jd);
  const day = Math.floor(c.day);
  const frac = (c.day - day) * 24;
  const hh = Math.floor(frac);
  const mm = Math.floor((frac - hh) * 60);
  const p = (v) => String(v).padStart(2, '0');
  return `${c.year}-${p(c.month)}-${p(day)} ${p(hh)}:${p(mm)} UT`;
}

function formatHM(eph, jd) {
  if (!jd) return '—';
  const c = eph.calendarDate(jd);
  const frac = (c.day - Math.floor(c.day)) * 24;
  const hh = Math.floor(frac);
  const mm = Math.floor((frac - hh) * 60);
  return `${String(hh).padStart(2, '0')}:${String(mm).padStart(2, '0')}`;
}

function jdNow(eph) {
  const now = new Date();
  const day = now.getUTCDate() + (now.getUTCHours() + (now.getUTCMinutes() + now.getUTCSeconds() / 60) / 60) / 24;
  return {
    jd: eph.julianDate(now.getUTCFullYear(), now.getUTCMonth() + 1, day),
    year: now.getUTCFullYear(),
    month: now.getUTCMonth() + 1,
    day,
  };
}

// ============================================================================
// LIGHTWEIGHT SYNTAX HIGHLIGHTER (Tokenizes comments, strings, keywords, nums)
// ============================================================================
const KEYWORDS = new Set([
  'import', 'from', 'const', 'let', 'val', 'var', 'await', 'async', 'as', 'def',
  'return', 'double', 'int', 'void', 'true', 'false', 'null', 'None', '#include',
]);

function highlightLine(line) {
  // Split trailing comment first
  const cmIdx = line.search(/(\/\/|\/\*|\s#\s)/);
  let code = line, comment = '';
  if (cmIdx >= 0 && !line.trimStart().startsWith('#include')) {
    code = line.slice(0, cmIdx);
    comment = line.slice(cmIdx);
  }
  let out = '';
  const re = /('[^']*'|"[^"]*"|\b\d+(?:\.\d+)?\b|\b[A-Z][A-Za-z0-9_]*\b|#include|\b[a-z_][a-zA-Z0-9_]*\b(?=\s*\()|\b[a-z_][a-zA-Z0-9_]*\b)/g;
  let last = 0;
  let m;
  while ((m = re.exec(code)) !== null) {
    out += escHtml(code.slice(last, m.index));
    const tok = m[0];
    if (tok[0] === "'" || tok[0] === '"') {
      out += `<span class="tok-str">${escHtml(tok)}</span>`;
    } else if (/^\d/.test(tok)) {
      out += `<span class="tok-num">${tok}</span>`;
    } else if (KEYWORDS.has(tok)) {
      out += `<span class="tok-kw">${escHtml(tok)}</span>`;
    } else if (/^[A-Z]/.test(tok)) {
      out += `<span class="tok-type">${escHtml(tok)}</span>`;
    } else if (code[m.index + tok.length] === '(') {
      out += `<span class="tok-fn">${escHtml(tok)}</span>`;
    } else {
      out += escHtml(tok);
    }
    last = re.lastIndex;
  }
  out += escHtml(code.slice(last));
  if (comment) out += `<span class="tok-cm">${escHtml(comment)}</span>`;
  return out;
}

function renderCode(el, src) {
  const lines = src.trim().split('\n');
  el.innerHTML = lines.map((ln, idx) =>
    `<span class="code-line"><span class="ln">${idx + 1}</span>${highlightLine(ln)}</span>`
  ).join('');
}

function highlightJson(obj) {
  const raw = JSON.stringify(obj, null, 2);
  return escHtml(raw).replace(
    /("[^"]*?")(\s*:)|("[^"]*?")|\b(-?\d+(?:\.\d+)?)\b|\b(true|false|null)\b/g,
    (match, key, colon, str, num, bool) => {
      if (key) return `<span class="tok-key">${key}</span>${colon}`;
      if (str) return `<span class="tok-str">${str}</span>`;
      if (num) return `<span class="tok-num">${num}</span>`;
      if (bool) return `<span class="tok-kw">${bool}</span>`;
      return match;
    }
  );
}

function wireCopy(btnId, getText) {
  const btn = document.getElementById(btnId);
  if (!btn) return;
  btn.addEventListener('click', async () => {
    try {
      await navigator.clipboard.writeText(getText());
      const prev = btn.textContent;
      btn.textContent = 'Copied';
      setTimeout(() => { btn.textContent = prev; }, 1200);
    } catch {
      // clipboard unavailable
    }
  });
}

// Theme toggle (icon swaps via CSS [data-theme])
const themeBtn = document.getElementById('theme-toggle');
let theme = 'dark';
themeBtn.addEventListener('click', () => {
  theme = theme === 'dark' ? 'light' : 'dark';
  document.documentElement.setAttribute('data-theme', theme);
});

// Bento cursor spotlight
document.getElementById('bento-grid').addEventListener('pointermove', (ev) => {
  const card = ev.target.closest('.bento-card');
  if (!card) return;
  const r = card.getBoundingClientRect();
  card.style.setProperty('--mx', `${ev.clientX - r.left}px`);
  card.style.setProperty('--my', `${ev.clientY - r.top}px`);
});

// Accuracy tier bars (renders immediately)
function renderAccuracy(tier) {
  const spec = ACCURACY_DATA[tier];
  document.getElementById('acc-bars').innerHTML = spec.rows.map(([body, val]) => {
    const pct = Math.max(4, Math.min(100, (val / spec.maxScale) * 100));
    return `
      <div class="acc-row">
        <span>${body}</span>
        <div class="acc-track"><div class="acc-fill" style="width:${pct.toFixed(1)}%"></div></div>
        <span class="mono" style="text-align:right;color:var(--ink-2)">${val < 0.01 ? val.toFixed(3) : val.toFixed(2)}″</span>
      </div>`;
  }).join('');
}

document.getElementById('tier-tabs').addEventListener('click', (ev) => {
  const btn = ev.target.closest('.tier-pill');
  if (!btn) return;
  document.querySelectorAll('.tier-pill').forEach((b) => b.classList.remove('active'));
  btn.classList.add('active');
  renderAccuracy(btn.dataset.tier);
});
renderAccuracy('1as');
wireCopy('copy-hero', () => document.getElementById('hero-cmd').textContent);

// ============================================================================
// SDK SCENARIO TEMPLATES (5 scenarios x 5 languages)
// ============================================================================
const FILENAMES = {
  js: { positions: 'positions.ts', houses: 'houses.ts', eclipse: 'eclipse.ts', stars: 'stars.ts', events: 'events.ts' },
  py: { positions: 'positions.py', houses: 'houses.py', eclipse: 'eclipse.py', stars: 'stars.py', events: 'events.py' },
  swift: { positions: 'Positions.swift', houses: 'Houses.swift', eclipse: 'Eclipse.swift', stars: 'Stars.swift', events: 'Events.swift' },
  kotlin: { positions: 'Positions.kt', houses: 'Houses.kt', eclipse: 'Eclipse.kt', stars: 'Stars.kt', events: 'Events.kt' },
  c: { positions: 'positions.c', houses: 'houses.c', eclipse: 'eclipse.c', stars: 'stars.c', events: 'events.c' },
};

const CODE_TEMPLATES = {
  positions: {
    js: `import { createEphemera, Body } from '@astrologer/ephemera';

const eph = await createEphemera({ module: '1as-chiron' });
const jd = eph.julianDate(2026, 12, 7.5);
const jdTt = eph.utToTt(jd);

const moon = eph.position(Body.Moon, jd);
const eq = eph.eclipticToEquatorial(
  moon.longitude, moon.latitude, jdTt
);
const phen = eph.phenomena(Body.Moon, jdTt);`,
    py: `import ephemera as eph

jd = eph.julian_date(2026, 12, 7.5)
jd_tt = eph.ut_to_tt(jd)

moon = eph.position(eph.Body.MOON, jd)
ra, dec = eph.ecliptic_to_equatorial(moon.longitude, moon.latitude, jd_tt)
phen = eph.phenomena(eph.Body.MOON, jd_tt)`,
    swift: `import Ephemera

let jd = Ephemera.julianDate(2026, 12, 7.5)
let moon = Ephemera.position(.moon, jdUT: jd)!
let eq = Ephemera.eclipticToEquatorial(
    longitude: moon.longitude, latitude: moon.latitude, jdTT: Ephemera.utToTT(jd)
)`,
    kotlin: `import io.github.intellecat.ephemera.*

val jd = Ephemera.julianDate(2026, 12, 7.5)
val moon = Ephemera.position(Body.MOON, jd)!!
val eq = Ephemera.eclipticToEquatorial(moon.longitude, moon.latitude, Ephemera.utToTt(jd))`,
    c: `#include "ephemeris/ephemeris.h"

eph_load_file("data/eph-1as-chiron.bin");
double jd = eph_julian_date(2026, 12, 7.5);
eph_position moon;
eph_position_apparent_ut(EPH_MOON, jd, &moon);`,
  },
  houses: {
    js: `import { createEphemera, HouseSystem, Ayanamsa } from '@astrologer/ephemera';

const eph = await createEphemera();
const jd = eph.julianDate(2026, 12, 7.5);

// London (51.5074°N, 0.1278°W) — Placidus + Lahiri ayanamsa
const houses = eph.housesInfo(jd, -0.1278, 51.5074, HouseSystem.Placidus);
const angles = eph.houseAngles(jd, -0.1278, 51.5074);
const lahiri = eph.ayanamsa(Ayanamsa.Lahiri, eph.utToTt(jd));`,
    py: `import ephemera as eph

jd = eph.julian_date(2026, 12, 7.5)
cusps, fallback = eph.houses_info(
    jd, -0.1278, 51.5074, eph.HouseSystem.PLACIDUS
)
angles = eph.house_angles(jd, -0.1278, 51.5074)
lahiri = eph.ayanamsa(eph.Ayanamsa.LAHIRI, eph.ut_to_tt(jd))`,
    swift: `import Ephemera

let jd = Ephemera.julianDate(2026, 12, 7.5)
let houses = Ephemera.housesInfo(
    jdUT: jd, longitude: -0.1278, latitude: 51.5074, system: .placidus
)
let lahiri = Ephemera.ayanamsa(.lahiri, jdTT: Ephemera.utToTT(jd))`,
    kotlin: `import io.github.intellecat.ephemera.*

val jd = Ephemera.julianDate(2026, 12, 7.5)
val houses = Ephemera.housesInfo(jd, -0.1278, 51.5074, HouseSystem.PLACIDUS)
val lahiri = Ephemera.ayanamsa(Ayanamsa.LAHIRI, Ephemera.utToTt(jd))`,
    c: `#include "ephemeris/ephemeris.h"

eph_observer london = { -0.1278 * M_PI/180, 51.5074 * M_PI/180, 0 };
double cusps[12];
int fallback = eph_houses(jd, &london, EPH_HOUSES_PLACIDUS, cusps);
double lahiri = eph_ayanamsa(EPH_AYANAMSA_LAHIRI, eph_ut_to_tt(jd));`,
  },
  eclipse: {
    js: `import { createEphemera } from '@astrologer/ephemera';

const eph = await createEphemera();
const jdUt = eph.julianDate(2026, 8, 1);

// Next global & local solar eclipse (UT, Saros member & width)
const ecl = eph.solarEclipseUT(jdUt, +1);
const local = eph.solarEclipseLocalUT(
  ecl.maximum - 0.5, ecl.longitude, ecl.latitude
);`,
    py: `import ephemera as eph

jd_ut = eph.julian_date(2026, 8, 1)
ecl = eph.solar_eclipse_ut(jd_ut, direction=+1)
local = eph.solar_eclipse_local_ut(
    ecl.maximum - 0.5, ecl.longitude, ecl.latitude
)`,
    swift: `import Ephemera

let jdUT = Ephemera.julianDate(2026, 8, 1)
let ecl = Ephemera.solarEclipseUT(jdUT: jdUT, direction: 1)!
let local = Ephemera.solarEclipseLocalUT(
    jdUT: ecl.maximum - 0.5, longitude: ecl.longitude, latitude: ecl.latitude
)`,
    kotlin: `import io.github.intellecat.ephemera.*

val jdUt = Ephemera.julianDate(2026, 8, 1.0)
val ecl = Ephemera.solarEclipseUt(jdUt, direction = 1)!!
val local = Ephemera.solarEclipseLocalUt(
    ecl.maximum - 0.5, ecl.longitude, ecl.latitude
)`,
    c: `#include "ephemeris/ephemeris.h"

eph_solar_eclipse e;
eph_solar_eclipse_next_ut(jd_ut, +1, &e);
eph_local_solar_eclipse loc;
eph_solar_eclipse_local_ut(e.maximum - 0.5, &obs, +1, EPH_ECLIPSE_VISIBLE_ONLY, &loc);`,
  },
  stars: {
    js: `import { createEphemera, Ayanamsa } from '@astrologer/ephemera';

const eph = await createEphemera({ data: ['stars'] });
const jd = eph.julianDate(2026, 12, 7.5);

// Hipparcos space motion + aberration + nutation (411 stars)
const regulus = eph.starPosition(eph.starFind('Regulus'), jd);
const spica   = eph.starPosition(eph.starFind('HIP 65474'), jd);
const citra   = eph.ayanamsa(Ayanamsa.TrueCitra, eph.utToTt(jd));`,
    py: `import ephemera as eph
eph.load_package_data("stars")

jd = eph.julian_date(2026, 12, 7.5)
regulus = eph.star_position(eph.star_find("Regulus"), jd)
spica   = eph.star_position(eph.star_find("HIP 65474"), jd)
citra   = eph.ayanamsa(eph.Ayanamsa.TRUE_CITRA, eph.ut_to_tt(jd))`,
    swift: `import Ephemera

let jd = Ephemera.julianDate(2026, 12, 7.5)
let regulus = Ephemera.starPosition(Ephemera.starFind("Regulus")!, jdUT: jd)
let spica   = Ephemera.starPosition(Ephemera.starFind("HIP 65474")!, jdUT: jd)`,
    kotlin: `import io.github.intellecat.ephemera.*

val jd = Ephemera.julianDate(2026, 12, 7.5)
val regulus = Ephemera.starPosition(Ephemera.starFind("Regulus")!!, jd)
val spica   = Ephemera.starPosition(Ephemera.starFind("HIP 65474")!!, jd)`,
    c: `#include "ephemeris/ephemeris.h"

eph_load_file("data/eph-stars.bin");
eph_position regulus;
eph_star_position_apparent_ut(eph_star_find("Regulus"), jd, &regulus);`,
  },
  events: {
    js: `import { createEphemera, Body, Ayanamsa, RiseEvent } from '@astrologer/ephemera';

const eph = await createEphemera();
const jd = eph.julianDate(2026, 12, 7.5);

// Exact event search (refined to ~1e-8 day) + rise/set
const mercuryStation = eph.station(Body.Mercury, eph.utToTt(jd));
const nextIngress    = eph.longitudeCrossing(Body.Sun, 270, jd);
const londonSunrise  = eph.riseSet(Body.Sun, RiseEvent.Rise, jd, -0.1278, 51.5074);`,
    py: `import ephemera as eph

jd = eph.julian_date(2026, 12, 7.5)
station = eph.station(eph.Body.MERCURY, eph.ut_to_tt(jd))
ingress = eph.longitude_crossing(eph.Body.SUN, 270.0, jd)
sunrise = eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, jd, -0.1278, 51.5074)`,
    swift: `import Ephemera

let jd = Ephemera.julianDate(2026, 12, 7.5)
let station = Ephemera.station(.mercury, jdTT: Ephemera.utToTT(jd))
let sunrise = Ephemera.riseSet(.sun, event: .rise, jdUT: jd, longitude: -0.1278, latitude: 51.5074)`,
    kotlin: `import io.github.intellecat.ephemera.*

val jd = Ephemera.julianDate(2026, 12, 7.5)
val station = Ephemera.station(Body.MERCURY, Ephemera.utToTt(jd))
val sunrise = Ephemera.riseSet(Body.SUN, RiseEvent.RISE, jd, -0.1278, 51.5074)`,
    c: `#include "ephemeris/ephemeris.h"

double jd_station, jd_rise;
int dir = eph_station(EPH_MERCURY, eph_ut_to_tt(jd), +1, 200, &jd_station);
eph_rise_set_ut(EPH_SUN, EPH_RISE, jd, &london, EPH_RISE_DISC_UPPER, 0, 0, 10, &jd_rise);`,
  },
};

// ============================================================================
// MAIN WASM BOOTSTRAP
// ============================================================================
async function main() {
  const { createEphemera, Body, HouseSystem, Ayanamsa, EclipseType, RiseEvent } = await loadEphemeraModule();
  const eph = await createEphemera({ module: '1as-chiron', data: ['stars'] });
  const sdkVerEl = document.getElementById('sdk-ver');
  if (sdkVerEl && typeof eph.version === 'function') sdkVerEl.textContent = `(v${eph.version()})`;

  function eclTypeLabel(type) {
    if (type & EclipseType.Hybrid) return 'Hybrid';
    if (type & EclipseType.Total) return 'Total';
    if (type & EclipseType.Annular) return 'Annular';
    if (type & EclipseType.Partial) return 'Partial';
    if (type & EclipseType.Penumbral) return 'Penumbral';
    return 'None';
  }

  // ==========================================================================
  // 1. HERO LIVE SDK SHOWCASE
  // ==========================================================================
  const sdkCodeEl = document.getElementById('sdk-code');
  const sdkOutEl = document.getElementById('sdk-out');
  const sdkExtraEl = document.getElementById('sdk-extra');
  const sdkFileEl = document.getElementById('sdk-filename');
  const sdkMsEl = document.getElementById('sdk-ms');
  const sdkEpochEl = document.getElementById('sdk-epoch');

  let activeScen = 'positions';
  let activeLang = 'js';
  let currentCodeRaw = '';

  function evalScenario() {
    const now = jdNow(eph);
    const jd = now.jd;
    const jdTt = eph.utToTt(jd);

    currentCodeRaw = CODE_TEMPLATES[activeScen][activeLang];
    sdkFileEl.textContent = FILENAMES[activeLang][activeScen];
    renderCode(sdkCodeEl, currentCodeRaw);
    sdkExtraEl.innerHTML = '';

    const t0 = performance.now();
    let payload;

    if (activeScen === 'positions') {
      const moon = eph.position(Body.Moon, jd);
      const eq = eph.eclipticToEquatorial(moon.longitude, moon.latitude, jdTt);
      const phen = eph.phenomena(Body.Moon, jdTt);
      const sun = eph.position(Body.Sun, jd);
      payload = {
        moon: {
          zodiac: formatZodiacShort(moon.longitude),
          longitude: r2(moon.longitude, 4),
          latitude: r2(moon.latitude, 4),
          distanceAU: r2(moon.distance, 6),
          speedDegPerDay: r2(moon.longitudeSpeed, 4),
          ra: formatRA(eq.rightAscension),
          dec: formatDec(eq.declination),
          illuminated: `${(phen.phase * 100).toFixed(1)}%`,
          magnitude: r2(phen.magnitude, 2),
        },
        sun: {
          zodiac: formatZodiacShort(sun.longitude),
          longitude: r2(sun.longitude, 4),
          speedDegPerDay: r2(sun.longitudeSpeed, 4),
        },
      };
      sdkEpochEl.textContent = formatUtc(eph, jd);
    } else if (activeScen === 'houses') {
      const h = eph.housesInfo(jd, -0.1278, 51.5074, HouseSystem.Placidus);
      const ang = eph.houseAngles(jd, -0.1278, 51.5074);
      const lahiri = eph.ayanamsa(Ayanamsa.Lahiri, jdTt);
      payload = {
        observer: 'London (51.51°N, 0.13°W)',
        system: 'Placidus',
        fallback: h.fallback,
        angles: {
          ascendant: formatZodiacShort(ang.ascendant),
          mc: formatZodiacShort(ang.mc),
          vertex: formatZodiacShort(ang.vertex),
        },
        lahiriAyanamsa: `${lahiri.toFixed(4)}°`,
        cusps: h.cusps.slice(0, 6).map((c, i) => `H${i + 1} ${formatZodiacShort(c)}`),
      };
      sdkEpochEl.textContent = formatUtc(eph, jd);
    } else if (activeScen === 'eclipse') {
      const ecl = eph.solarEclipseUT(eph.julianDate(2026, 8, 1), 1);
      const loc = eph.solarEclipseLocalUT(ecl.maximum - 0.5, ecl.longitude, ecl.latitude, 0, 1);
      payload = {
        type: eclTypeLabel(ecl.type),
        saros: `${ecl.saros} (member ${ecl.sarosMember})`,
        maximumUT: formatUtc(eph, ecl.maximum),
        greatestPoint: `${ecl.latitude.toFixed(2)}°N, ${Math.abs(ecl.longitude).toFixed(2)}°W`,
        coreDiameterKm: r2(ecl.coreDiameterKm, 1),
        magnitude: r2(ecl.magnitude, 4),
        localObscuration: `${(loc.obscuration * 100).toFixed(1)}%`,
        sunAltAzDeg: `${r2(loc.altitude, 1)}° / ${r2(loc.azimuth, 1)}°`,
      };
      const span = ecl.partialEnd - ecl.partialBegin;
      const leftPct = span > 0 && ecl.centralBegin ? ((ecl.centralBegin - ecl.partialBegin) / span) * 100 : 40;
      const widthPct = span > 0 && ecl.centralEnd ? ((ecl.centralEnd - ecl.centralBegin) / span) * 100 : 20;
      sdkExtraEl.innerHTML = `
        <div class="ecl-timeline">
          <div class="ecl-tl-head">
            <span>Umbral Contact Timeline (UT)</span>
            <span style="color:#e0b45c">Saros ${ecl.saros} · #${ecl.sarosMember}</span>
          </div>
          <div class="ecl-tl-bar">
            <div class="ecl-tl-central" style="left:${leftPct.toFixed(1)}%;width:${widthPct.toFixed(1)}%"></div>
          </div>
          <div class="ecl-tl-times">
            <span>P1 ${formatHM(eph, ecl.partialBegin)}</span>
            <span>U1 ${formatHM(eph, ecl.centralBegin)}</span>
            <span style="color:#fafafa">Max ${formatHM(eph, ecl.maximum)}</span>
            <span>U4 ${formatHM(eph, ecl.centralEnd)}</span>
            <span>P4 ${formatHM(eph, ecl.partialEnd)}</span>
          </div>
        </div>`;
      sdkEpochEl.textContent = '2026-08-12 (Total · Spain / Iceland)';
    } else if (activeScen === 'stars') {
      const idxR = eph.starFind('Regulus');
      const idxS = eph.starFind('HIP 65474');
      const idxG = eph.starFind('Galactic Center');
      const reg = eph.starPosition(idxR, jd);
      const spi = eph.starPosition(idxS, jd);
      const gc = eph.starPosition(idxG, jd);
      const citra = eph.ayanamsa(Ayanamsa.TrueCitra, jdTt);
      payload = {
        catalogueCount: eph.starCount(),
        Regulus: {
          designation: eph.starDesignation(idxR),
          longitude: formatZodiacShort(reg.longitude),
          vmag: r2(eph.starMagnitude(idxR), 2),
        },
        Spica: {
          designation: eph.starDesignation(idxS),
          longitude: formatZodiacShort(spi.longitude),
          vmag: r2(eph.starMagnitude(idxS), 2),
        },
        GalacticCenter: {
          longitude: formatZodiacShort(gc.longitude),
        },
        trueCitraAyanamsa: `${citra.toFixed(4)}°`,
      };
      sdkEpochEl.textContent = formatUtc(eph, jd);
    } else {
      const st = eph.station(Body.Mercury, jdTt, 1, 200);
      const sunNow = eph.position(Body.Sun, jd).longitude;
      const nextCardinal = (Math.floor(sunNow / 90) + 1) * 90 % 360;
      const ing = eph.longitudeCrossing(Body.Sun, nextCardinal, jd, 1, 120);
      const rise = eph.riseSet(Body.Sun, RiseEvent.Rise, jd, -0.1278, 51.5074);
      const cardinalNames = { 0: '0° Aries (Equinox)', 90: '0° Cancer (Solstice)', 180: '0° Libra (Equinox)', 270: '0° Capricorn (Solstice)' };
      payload = {
        nextMercuryStation: {
          turns: st.turns,
          dateUT: formatUtc(eph, eph.ttToUt(st.jd)),
        },
        nextSolarSeason: {
          point: cardinalNames[nextCardinal],
          dateUT: formatUtc(eph, ing),
        },
        nextLondonSunrise: {
          dateUT: rise ? formatUtc(eph, rise) : '—',
        },
      };
      sdkEpochEl.textContent = formatUtc(eph, jd);
    }

    const ms = performance.now() - t0;
    sdkMsEl.textContent = `${ms.toFixed(2)} ms`;
    sdkOutEl.innerHTML = highlightJson(payload);
  }

  document.getElementById('sdk-scenarios').addEventListener('click', (ev) => {
    const btn = ev.target.closest('.scen-btn');
    if (!btn) return;
    document.querySelectorAll('.scen-btn').forEach((b) => b.classList.remove('active'));
    btn.classList.add('active');
    activeScen = btn.dataset.scen;
    evalScenario();
  });

  document.getElementById('sdk-langs').addEventListener('click', (ev) => {
    const btn = ev.target.closest('.sdk-lang');
    if (!btn) return;
    document.querySelectorAll('.sdk-lang').forEach((b) => b.classList.remove('active'));
    btn.classList.add('active');
    activeLang = btn.dataset.lang;
    evalScenario();
  });

  document.getElementById('sdk-refresh').addEventListener('click', evalScenario);
  wireCopy('copy-sdk', () => currentCodeRaw);

  // ==========================================================================
  // 2. BENTO: LIVE 1,000-CHART BENCHMARK
  // ==========================================================================
  const benchBtn = document.getElementById('run-bench');
  const benchTotal = document.getElementById('bench-total');
  const benchEach = document.getElementById('bench-each');
  const benchRate = document.getElementById('bench-rate');

  function runBenchmark() {
    benchBtn.disabled = true;
    benchBtn.textContent = 'Running 1,000 charts…';
    setTimeout(() => {
      const bodies = [
        Body.Sun, Body.Moon, Body.Mercury, Body.Venus, Body.Mars,
        Body.Jupiter, Body.Saturn, Body.Uranus, Body.Neptune, Body.Pluto,
        Body.MeanNode, Body.TrueNode, Body.MeanLilith, Body.OscuLilith,
      ];
      for (let i = 0; i < 20; i++) {
        const jd = 2451545.0 + i * 7.3;
        for (const b of bodies) eph.positionTT(b, jd);
        eph.houses(jd, -0.1278, 51.5074, HouseSystem.Placidus);
      }
      const N = 1000;
      let sink = 0;
      const t0 = performance.now();
      for (let i = 0; i < N; i++) {
        const jd = 2415020.5 + i * 37.13;
        for (const b of bodies) {
          const p = eph.positionTT(b, jd);
          sink += p.longitude + p.longitudeSpeed;
        }
        sink += eph.houses(jd, -0.1278, 51.5074, HouseSystem.Placidus)[0];
      }
      const total = performance.now() - t0;
      void sink;
      benchTotal.textContent = `${total.toFixed(1)} ms`;
      benchEach.textContent = `${(total / N).toFixed(3)} ms`;
      benchRate.textContent = `${Math.round((N / total) * 1000).toLocaleString()}/s`;
      benchBtn.disabled = false;
      benchBtn.textContent = 'Run Again (1,000 Charts)';
    }, 20);
  }
  benchBtn.addEventListener('click', runBenchmark);

  // ==========================================================================
  // 3. BENTO: LIVE UPCOMING CELESTIAL EVENTS
  // ==========================================================================
  function renderLiveEvents() {
    const now = jdNow(eph);
    const jd = now.jd;
    const jdTt = eph.utToTt(jd);

    const sol = eph.solarEclipseUT(jd, 1);
    const lun = eph.lunarEclipseUT(jd, 1);
    const stM = eph.station(Body.Mercury, jdTt, 1, 200);
    const sunLon = eph.position(Body.Sun, jd).longitude;
    const nextSign = (Math.floor(sunLon / 30) + 1) * 30 % 360;
    const ing = eph.longitudeCrossing(Body.Sun, nextSign, jd, 1, 45);
    const signName = SIGNS[Math.floor(nextSign / 30)].abbr;
    const rise = eph.riseSet(Body.Sun, RiseEvent.Rise, jd, -0.1278, 51.5074);

    const events = [
      { tag: 'Solar Eclipse', label: `${eclTypeLabel(sol.type)} · Saros ${sol.saros} #${sol.sarosMember}`, time: formatUtc(eph, sol.maximum) },
      { tag: 'Lunar Eclipse', label: `${eclTypeLabel(lun.type)} · Saros ${lun.saros} #${lun.sarosMember}`, time: formatUtc(eph, lun.maximum) },
      { tag: 'Station', label: `Mercury turns ${stM.turns}`, time: formatUtc(eph, eph.ttToUt(stM.jd)) },
      { tag: 'Ingress', label: `Sun enters 0° ${signName}`, time: formatUtc(eph, ing) },
      ...(rise ? [{ tag: 'Sunrise', label: 'London (51.51°N · upper limb)', time: formatUtc(eph, rise) }] : []),
    ];

    document.getElementById('live-events').innerHTML = events.map((e) => `
      <div class="event-row">
        <div class="event-left">
          <span class="event-tag">${e.tag}</span>
          <span>${e.label}</span>
        </div>
        <span class="event-time">${e.time}</span>
      </div>`).join('');
  }

  // ==========================================================================
  // 4. BENTO: POLAR-SAFE HOUSES MINI LAB
  // ==========================================================================
  function renderPolarLab(loc) {
    const now = jdNow(eph);
    const jdTt = eph.utToTt(now.jd);
    const [lon, lat, label] = loc === 'svalbard'
      ? [15.6355, 78.2232, 'Longyearbyen, Svalbard (78.22°N)']
      : [-0.1278, 51.5074, 'London, UK (51.51°N)'];
    const h = eph.housesInfo(now.jd, lon, lat, HouseSystem.Placidus);
    const lahiri = eph.ayanamsa(Ayanamsa.Lahiri, jdTt);
    const citra = eph.ayanamsa(Ayanamsa.TrueCitra, jdTt);
    const status = h.fallback
      ? `<span class="pill-warn">fallback: true (Porphyry)</span>`
      : `<span class="pill-ok">fallback: false (Placidus)</span>`;
    document.getElementById('polar-readout').innerHTML =
      `<div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;flex-wrap:wrap;gap:6px">` +
      `<strong style="color:var(--ink)">${label}</strong>${status}</div>` +
      `<div>ASC <strong style="color:var(--ink)">${formatZodiacShort(h.cusps[0])}</strong> · ` +
      `MC <strong style="color:var(--ink)">${formatZodiacShort(h.cusps[9])}</strong> · ` +
      `H2 <strong style="color:var(--ink)">${formatZodiacShort(h.cusps[1])}</strong></div>` +
      `<div style="margin-top:4px;color:var(--ink-3)">Lahiri ${lahiri.toFixed(4)}° · True Citra (Spica) ${citra.toFixed(4)}°</div>`;
  }

  document.getElementById('polar-toggle').addEventListener('click', (ev) => {
    const btn = ev.target.closest('button');
    if (!btn) return;
    document.querySelectorAll('#polar-toggle button').forEach((b) => b.classList.remove('active'));
    btn.classList.add('active');
    renderPolarLab(btn.dataset.loc);
  });

  // ==========================================================================
  // 5. INTERACTIVE EPHEMERIS EXPLORER TABLE
  // ==========================================================================
  const exDt = document.getElementById('ex-dt');
  const exCity = document.getElementById('ex-city');
  const exZodiac = document.getElementById('ex-zodiac');
  const exHouses = document.getElementById('ex-houses');
  const exAngles = document.getElementById('ex-angles');
  const exTime = document.getElementById('ex-time');
  const exRows = document.getElementById('ex-rows');

  function renderExplorer() {
    const dt = new Date(exDt.value + 'Z');
    if (Number.isNaN(dt.getTime())) return;
    const t0 = performance.now();
    const year = dt.getUTCFullYear();
    const month = dt.getUTCMonth() + 1;
    const dayFloat = dt.getUTCDate() + (dt.getUTCHours() + dt.getUTCMinutes() / 60) / 24;
    const jd = eph.julianDate(year, month, dayFloat);
    const jdTt = eph.utToTt(jd);
    const [lon, lat] = exCity.value.split(',').map(Number);
    const ayanId = parseInt(exZodiac.value, 10);
    const houseId = parseInt(exHouses.value, 10);

    const ayanVal = ayanId >= 0 ? eph.ayanamsa(ayanId, jdTt) : 0;
    const hInfo = eph.housesInfo(jd, lon, lat, houseId);
    const angles = eph.houseAngles(jd, lon, lat);
    const cuspsAdj = hInfo.cusps.map((c) => norm360(c - ayanVal));

    const rowsHtml = BODY_META.map((m) => {
      const b = Body[m.key];
      const p = eph.positionTT(b, jdTt);
      if (!p) return '';
      const eq = eph.eclipticToEquatorial(p.longitude, p.latitude, jdTt);
      const lonAdj = norm360(p.longitude - ayanVal);
      const houseNum = Math.floor(eph.housePosition(cuspsAdj, lonAdj));
      const phen = (b <= Body.Chiron && b !== Body.Earth) ? eph.phenomena(b, jdTt) : null;
      const rx = p.longitudeSpeed < 0 && m.key !== 'TrueNode' ? `<span class="rx">Rx</span>` : '';
      return `
        <tr>
          <td><span class="sym">${m.glyph}</span>${m.label}</td>
          <td class="mono">${formatZodiac(lonAdj)}</td>
          <td class="num mono">${p.latitude >= 0 ? '+' : ''}${p.latitude.toFixed(2)}°</td>
          <td class="num mono" style="color:var(--ink-2)">${formatRA(eq.rightAscension)}</td>
          <td class="num mono" style="color:var(--ink-2)">${formatDec(eq.declination)}</td>
          <td class="num mono">${p.longitudeSpeed.toFixed(3)}°${rx}</td>
          <td class="num mono">${houseNum}</td>
          <td class="num mono" style="color:var(--ink-3)">${phen && Number.isFinite(phen.magnitude) ? phen.magnitude.toFixed(1) : '—'}</td>
        </tr>`;
    }).join('');

    const ms = performance.now() - t0;
    exTime.textContent = `Computed in ${ms.toFixed(2)} ms`;
    exAngles.innerHTML = [
      `<div><span>ASC</span><strong>${formatZodiacShort(angles.ascendant - ayanVal)}</strong></div>`,
      `<div><span>MC</span><strong>${formatZodiacShort(angles.mc - ayanVal)}</strong></div>`,
      `<div><span>VERTEX</span><strong>${formatZodiacShort(angles.vertex - ayanVal)}</strong></div>`,
      ayanId >= 0 ? `<div><span>AYANAMSA</span><strong>${ayanVal.toFixed(4)}°</strong></div>` : '',
      hInfo.fallback ? `<span class="pill-warn">Polar fallback → Porphyry</span>` : '',
    ].join('');
    exRows.innerHTML = rowsHtml;
  }

  for (const el of [exDt, exCity, exZodiac, exHouses]) {
    el.addEventListener('change', renderExplorer);
  }

  // Initial renders + run initial 1,000-chart benchmark? Keep benchmark user-triggered or auto-run?
  // Run everything immediately; let user click "Run 1,000 Charts Live" (plus show baseline on click).
  evalScenario();
  renderLiveEvents();
  renderPolarLab('london');
  renderExplorer();
}

main().catch((err) => {
  console.error(err);
  document.getElementById('sdk-out').textContent = err.message;
});
