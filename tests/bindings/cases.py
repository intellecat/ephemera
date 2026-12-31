#!/usr/bin/env python3
"""One list of API calls, run through every language binding.

    cases.py emit js|py|swift|kotlin   print a program that makes the calls and
                                       prints each returned field, "label.field value"
    cases.py check LANG OUTPUT         compare its output with expected.txt
    cases.py coverage                  every public function of every binding is
                                       in the list, or in EXEMPT with a reason
    cases.py record OUTPUT             rewrite expected.txt from a program's output

`make bindings-test` runs all of it.  The numbers themselves are checked by the
C tests; this checks that no binding drops, swaps or mis-scales a value.  When
results change on purpose, `record` the Python output and review the diff: the
other three languages must then agree with it."""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
EXPECTED = os.path.join(HERE, "expected.txt")

# ---- The calls ------------------------------------------------------------
# c(label, function, arguments): each argument is (Swift label, value, kind);
# kinds: B body, H house system, Y ayanamsa, M orbit method, E rise event,
# S string, I integer, C the list of cusps, 0 a double.
# raw(label, js=, py=, swift=, kotlin=): calls whose shape differs.
C = []


def c(label, name, *args):
    C.append((label, name, args))


U, T = 2461042.0, 2461042.0008      # 2026-01-01 12h UT, and as TT (any TT will do)
UA, TA = 2268923.5, 2268923.503     # 1499-12-23, outside the built-in 1550-2650
ECLIPSE = 2461265.25                # during the eclipse of 2026-08-12
LON, LAT = -3.7038, 40.4168         # Madrid
MADRID = (("longitude", LON, 0), ("latitude", LAT, 0))
SVALBARD = (("longitude", 15.6355, 0), ("latitude", 78.2232, 0))
HIGH = ("elevation", 667.0, 0)

for t, ut_, tt_ in (("mod", U, T), ("anc", UA, TA)):
    ut, tt = ("jdUT", ut_, 0), ("jdTT", tt_, 0)
    c(t + ".dT", "ttToUt", tt)
    c(t + ".utt", "utToTt", ("_", ut_, 0))
    for label, name, x in (("cal", "calendarDate", ut_), ("st", "siderealTime", ut_), ("eot", "equationOfTime", ut_),
                           ("tdb", "tdbMinusTt", tt_), ("mob", "meanObliquity", tt_), ("tob", "trueObliquity", tt_),
                           ("nut", "nutation", tt_)):
        c(t + "." + label, name, ("_", x, 0))
    c(t + ".ecl2eq", "eclipticToEquatorial", ("longitude", 123.4, 0), ("latitude", 4.5, 0), tt)
    c(t + ".ecl2eqs", "eclipticToEquatorialSpeed", ("longitude", 123.4, 0), ("latitude", 4.5, 0),
      ("longitudeSpeed", 13.1, 0), ("latitudeSpeed", -0.7, 0), tt)
    c(t + ".eq2h", "equatorialToHorizontal", ("rightAscension", 111.0, 0), ("declination", 22.0, 0), ut, *MADRID)

    for b in ("Sun", "Moon", "Mercury", "Pluto", "TrueNode", "OscuLilith", "Cupido"):
        c(f"{t}.pos{b}", "position", ("_", b, "B"), ut)
        c(f"{t}.ptt{b}", "positionTT", ("_", b, "B"), tt)
    for b in ("Moon", "Mars"):
        body = ("_", b, "B")
        c(f"{t}.topo{b}", "topocentric", body, ut, *MADRID, HIGH)
        c(f"{t}.phen{b}", "phenomena", body, tt)
        c(f"{t}.phenu{b}", "phenomenaUT", body, ut)
        c(f"{t}.hor{b}", "horizontal", body, ut, *MADRID, HIGH)
        for e in ("rise", "set", "upperTransit", "lowerTransit"):
            c(f"{t}.rs{b}{e}", "riseSet", body, ("event", e, "E"), ut, *MADRID)
        c(f"{t}.node{b}", "nodeCrossing", body, tt, ("direction", 1, "I"), ("maxDays", 800.0, 0))
        c(f"{t}.unode{b}", "nodeCrossingUT", body, ut, ("direction", 1, "I"), ("maxDays", 800.0, 0))
        c(f"{t}.lc{b}", "longitudeCrossing", body, ("longitude", 100.0, 0), ut, ("direction", -1, "I"), ("maxDays", 900.0, 0))
    mars = ("_", "Mars", "B")
    c(t + ".helio", "heliocentric", mars, tt)
    c(t + ".hc", "heliocentricCrossing", mars, ("longitude", 10.0, 0), tt)
    c(t + ".station", "station", ("_", "Mercury", "B"), tt)
    c(t + ".heliou", "heliocentricUT", mars, ut)
    c(t + ".hcu", "heliocentricCrossingUT", mars, ("longitude", 10.0, 0), ut)
    c(t + ".ustation", "stationUT", ("_", "Mercury", "B"), ut)
    for m in ("mean", "osculating"):
        c(f"{t}.orbit{m}", "orbit", mars, tt, ("method", m, "M"))
        c(f"{t}.orbitu{m}", "orbitUT", mars, ut, ("method", m, "M"))

    for i in range(22):
        c(f"{t}.h{i}", "housesInfo", ut, *MADRID, ("system", i, "H"))
        c(f"{t}.hp{i}", "housesInfo", ut, *SVALBARD, ("system", i, "H"))
    c(t + ".houses", "houses", ut, *MADRID, ("system", 3, "H"))
    c(t + ".ang", "houseAngles", ut, *MADRID)
    c(t + ".angp", "houseAngles", ut, *SVALBARD)
    c(t + ".ascmc", "ascMc", ut, *MADRID)
    for i in range(42):
        c(f"{t}.ay{i}", "ayanamsa", ("_", i, "Y"), tt)
    c(t + ".ayc", "ayanamsaCustom", ("jdT0", 2415020.0, 0), ("valueAtT0", 22.5, 0), tt)

    star = ("_", 100, "I")
    c(t + ".star", "starPosition", star, ut)
    c(t + ".starh", "starHorizontal", star, ut, *MADRID)
    c(t + ".starrs", "starRiseSet", star, ("event", "rise", "E"), ut, *MADRID)

    for d in (1, -1):
        way = ("direction", d, "I")
        c(f"{t}.se{d}", "solarEclipse", tt, way)
        c(f"{t}.seu{d}", "solarEclipseUT", ut, way)
        c(f"{t}.sel{d}", "solarEclipseLocal", tt, *MADRID, HIGH, way)
        c(f"{t}.selu{d}", "solarEclipseLocalUT", ut, *MADRID, HIGH, way)
        c(f"{t}.le{d}", "lunarEclipse", tt, way)
        c(f"{t}.leu{d}", "lunarEclipseUT", ut, way)
        for name, what in (("occultation", ("_", "Venus", "B")), ("starOccultation", ("_", 19, "I"))):  # 19: Aldebaran
            c(f"{t}.{name}{d}", name, what, ut, way, ("maxDays", 9000.0, 0))
            c(f"{t}.{name}Local{d}", name + "Local", what, ut, *MADRID, HIGH, way, ("maxDays", 9000.0, 0))

c("where", "solarEclipseWhere", ("jdTT", ECLIPSE, 0))
c("whereu", "solarEclipseWhereUT", ("jdUT", ECLIPSE, 0))
c("how", "solarEclipseHow", ("jdTT", ECLIPSE, 0), *MADRID)
c("howu", "solarEclipseHowUT", ("jdUT", ECLIPSE, 0), *MADRID)
c("deltaT", "deltaT", ("_", 1900.0, 0))
c("jd", "julianDate", ("_", -584, "I"), ("_", 5, "I"), ("_", 28.25, 0))
c("utc", "utcToJd", *[("_", v, "I") for v in (1990, 6, 15, 14, 30)], ("_", 12.5, 0))
c("refr", "refraction", ("trueAltitude", 1.5, 0))
c("mid", "midpoint", ("_", 350.0, 0), ("_", 30.0, 0))
c("split", "splitLongitude", ("_", 123.456, 0))
c("hpos", "housePosition", ("cusps", "cusps", "C"), ("longitude", 200.0, 0))
c("minor", "minorBody", ("_", "Eros", "S"))
c("minorL", "minorList")
c("files", "dataFiles")
for name in ("starMagnitude", "starName", "starDesignation"):
    c(name, name, ("_", 100, "I"))
c("starFind", "starFind", ("_", "Regulus", "S"))


RAW = []


def raw(label, **k):
    RAW.append((label, k))


for ay, k in (("sys", dict(js="0", py="e.Ayanamsa.LAHIRI", swift=".system(.lahiri)", kotlin="AyanamsaOption.System(Ayanamsa.LAHIRI)")),
              ("cus", dict(js="{jdT0: 2415020.0, valueAtT0: 22.5}", py="e.CustomAyanamsa(2415020.0, 22.5)",
                           swift=".custom(jdT0: 2415020.0, valueAtT0: 22.5)", kotlin="AyanamsaOption.Custom(2415020.0, 22.5)"))):
    raw("sid.lc" + ay, js=f"longitudeCrossing(Body.Sun, 100.0, {U}, 1, 400, {{ayanamsa: {k['js']}}})",
        py=f"longitude_crossing(e.Body.SUN, 100.0, {U}, ayanamsa={k['py']})",
        swift=f"longitudeCrossing(.sun, longitude: 100.0, jdUT: {U}, ayanamsa: {k['swift']})",
        kotlin=f"longitudeCrossing(Body.SUN, 100.0, {U}, ayanamsa = {k['kotlin']})")
    raw("sid.hc" + ay, js=f"heliocentricCrossing(Body.Mars, 100.0, {T}, 1, 40000, {{ayanamsa: {k['js']}}})",
        py=f"heliocentric_crossing(e.Body.MARS, 100.0, {T}, ayanamsa={k['py']})",
        swift=f"heliocentricCrossing(.mars, longitude: 100.0, jdTT: {T}, ayanamsa: {k['swift']})",
        kotlin=f"heliocentricCrossing(Body.MARS, 100.0, {T}, ayanamsa = {k['kotlin']})")
    raw("sid.hcu" + ay, js=f"heliocentricCrossingUT(Body.Mars, 100.0, {U}, 1, 40000, {{ayanamsa: {k['js']}}})",
        py=f"heliocentric_crossing_ut(e.Body.MARS, 100.0, {U}, ayanamsa={k['py']})",
        swift=f"heliocentricCrossing(.mars, longitude: 100.0, jdUT: {U}, ayanamsa: {k['swift']})",
        kotlin=f"heliocentricCrossingUt(Body.MARS, 100.0, {U}, ayanamsa = {k['kotlin']})")
raw("geo.pos", js=f"position(Body.Moon, {U}, {{apparent: false}})", py=f"position(e.Body.MOON, {U}, apparent=False)",
    swift=f"position(.moon, jdUT: {U}, apparent: false)", kotlin=f"position(Body.MOON, {U}, false)")
raw("geo.ptt", js=f"positionTT(Body.Moon, {T}, {{apparent: false}})", py=f"position_tt(e.Body.MOON, {T}, apparent=False)",
    swift=f"position(.moon, jdTT: {T}, apparent: false)", kotlin=f"positionTt(Body.MOON, {T}, false)")
raw("below.sel", js=f"solarEclipseLocalUT({U}, {LON}, {LAT}, 0, 1, {{includeBelowHorizon: true}})",
    py=f"solar_eclipse_local_ut({U}, {LON}, {LAT}, include_below_horizon=True)",
    swift=f"solarEclipseLocalUT(jdUT: {U}, longitude: {LON}, latitude: {LAT}, includeBelowHorizon: true)",
    kotlin=f"solarEclipseLocalUt({U}, {LON}, {LAT}, includeBelowHorizon = true)")
raw("name.body", js="bodyName(Body.TrueNode)", py="body_name(e.Body.TRUE_NODE)", swift="name(of: Ephemera.Body.trueNode)", kotlin="bodyName(Body.TRUE_NODE)")
raw("below.occ", js=f"occultationLocal(Body.Saturn, {U}, {LON}, {LAT}, 0, 1, 7300, {{includeBelowHorizon: true}})",
    py=f"occultation_local(e.Body.SATURN, {U}, {LON}, {LAT}, include_below_horizon=True)",
    swift=f"occultationLocal(.saturn, jdUT: {U}, longitude: {LON}, latitude: {LAT}, includeBelowHorizon: true)",
    kotlin=f"occultationLocal(Body.SATURN, {U}, {LON}, {LAT}, includeBelowHorizon = true)")
raw("occ.none", js=f"starOccultation(e.starFind('Sirius'), {U})", py=f"star_occultation(e.star_find('Sirius'), {U})",
    swift=f"starOccultation(Ephemera.starFind(\"Sirius\")!, jdUT: {U})", kotlin=f"starOccultation(Ephemera.starFind(\"Sirius\")!!, {U})")
raw("name.ayan", js="ayanamsaName(5)", py="ayanamsa_name(5)", swift="name(of: Ephemera.Ayanamsa(rawValue: 5)!)", kotlin="ayanamsaName(Ayanamsa.values()[5])")
raw("n.stars", js="starCount()", py="star_count()", swift="starCount", kotlin="starCount()")
raw("n.minor", js="minorCount()", py="minor_count()", swift="minorCount", kotlin="minorCount()")
raw("version", js="version()", py="native_version()", swift="version", kotlin="version()")

# Public functions not in the list, and why.
EXEMPT = {
    "loadData": "loads the data for these calls", "loadPackageData": "loads the data for these calls",
    "loadEmbedded": "each binding's own tests", "download": "Python's own tests", "unloadData": "each binding's own tests", "dataPath": "Python's own tests",
    "julianDates": "platform dates: the Swift and Kotlin tests", "minorName": "Python only: minorList gives the names",
    "ayanamsaLahiri": "JS and Python shorthand for ayanamsa(0): their own tests", "points": "a local function, not API",
}

CUSPS = "10.0, 40.0, 70.0, 100.0, 130.0, 160.0, 190.0, 220.0, 250.0, 280.0, 310.0, 340.0"
SWIFT = {"ttToUt": "ttToUT", "utToTt": "utToTT", "tdbMinusTt": "tdbMinusTT", "utcToJd": "utcToJD", "positionTT": "position", "ascMc": "ascMC",
         # Swift tells the scales apart by the label, jdTT: or jdUT:.
         "phenomenaUT": "phenomena", "nodeCrossingUT": "nodeCrossing", "heliocentricUT": "heliocentric",
         "heliocentricCrossingUT": "heliocentricCrossing", "stationUT": "station", "orbitUT": "orbit"}


def snake(s):
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", s.replace("TT", "Tt").replace("UT", "Ut")).lower()


def literal(lang, v, kind):
    cap, low = str(v)[:1].upper() + str(v)[1:], str(v)[:1].lower() + str(v)[1:]
    if kind in ("B", "E", "M"):
        t = {"B": "Body", "E": "RiseEvent", "M": "OrbitMethod"}[kind]
        return {"js": f"{t}.{cap}", "py": f"e.{t}.{snake(v).upper()}", "swift": "." + low, "kotlin": f"{t}.{snake(v).upper()}"}[lang]
    if kind in ("H", "Y"):
        t = {"H": "HouseSystem", "Y": "Ayanamsa"}[kind]
        return {"js": str(v), "py": str(v), "swift": f"Ephemera.{t}(rawValue: {v})!", "kotlin": f"{t}.values()[{v}]"}[lang]
    return f'"{v}"' if kind == "S" else str(v)


def calls(lang):
    """(label, expression after the module or object) for each call."""
    out = []
    for label, name, args in C:
        a = [f"{lab}: {literal(lang, v, k)}" if lang == "swift" and lab != "_" and name != "ttToUt" else literal(lang, v, k)
             for lab, v, k in args]
        fn = {"js": name, "py": snake(name), "swift": SWIFT.get(name, name), "kotlin": name.replace("TT", "Tt").replace("UT", "Ut")}[lang]
        out.append((label, f"{fn}({', '.join(a)})"))
    return out + [(label, k[lang]) for label, k in RAW]


# Each program takes the paths of eph-stars.bin and eph-minor.bin.  A call that
# throws prints "label ERROR ..." where the language can catch it.
PROGRAM = {
"js": ("""import { readFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
const [, , pkg, ...files] = process.argv;
const { createEphemera, Body, RiseEvent, OrbitMethod } = await import(pathToFileURL(pkg + '/index.mjs'));
const e = await createEphemera({ module: '1as-chiron' });
for (const f of files) if (!e.loadData(readFileSync(f))) throw new Error(f);
const cusps = [%s];
function put(k, v) {
  if (v === null || v === undefined) console.log(k, 'nil');
  else if (typeof v === 'object') for (const [a, b] of Object.entries(v)) put(k + '.' + a, b);
  else console.log(k, v);
}
function run(k, f) { let v; try { v = f(); } catch (x) { console.log(k, 'ERROR', x.message); return; } put(k, v); }
""" % CUSPS, "run('%s', () => e.%s);", ""),
"py": ("""import dataclasses, enum, sys
import ephemera as e
for f in sys.argv[1:]:
    assert e.load_data(f), f
cusps = [%s]
def put(k, v):
    if v is None: print(k, 'nil')
    elif dataclasses.is_dataclass(v): [put(k + '.' + f.name, getattr(v, f.name)) for f in dataclasses.fields(v)]
    elif hasattr(v, '_asdict'): [put(k + '.' + a, b) for a, b in v._asdict().items()]
    elif isinstance(v, (list, tuple)): [put(k + '.' + str(i), b) for i, b in enumerate(v)]
    else: print(k, int(v) if isinstance(v, (enum.IntEnum, enum.IntFlag)) else v)
def run(k, f):
    try: v = f()
    except Exception as x: print(k, 'ERROR', repr(x)); return
    put(k, v)
""" % CUSPS, "run('%s', lambda: e.%s)", ""),
"swift": ("""import Foundation
import Ephemera
func put(_ k: String, _ v: Any) {
  let m = Mirror(reflecting: v)
  if m.displayStyle == .optional { if let c = m.children.first { put(k, c.value) } else { print(k, "nil") }; return }
  if let t = v as? Ephemera.EclipseType { print(k, t.rawValue); return }
  if let t = v as? Ephemera.DataContents { print(k, t.rawValue); return }
  if let t = v as? Ephemera.Body { print(k, t.rawValue); return }
  if m.children.isEmpty && m.displayStyle != .collection { print(k, v); return }
  for (i, c) in m.children.enumerated() { put(k + "." + (m.displayStyle == .collection ? String(i) : (c.label ?? String(i))), c.value) }
}
for f in CommandLine.arguments.dropFirst() { precondition(Ephemera.loadData(contentsOf: URL(fileURLWithPath: f)), f) }
let cusps: [Double] = [%s]
""" % CUSPS, 'put("%s", Ephemera.%s as Any)', ""),
"kotlin": ("""import io.github.intellecat.ephemera.*
import java.io.File
fun put(k: String, v: Any?) { when {
  v == null -> println("$k nil")
  v is Body -> println("$k ${v.id}")
  v is List<*> -> v.forEachIndexed { i, x -> put("$k.$i", x) }
  v::class.java.name.startsWith("io.github") -> for (f in v::class.java.declaredFields) {
    if (!java.lang.reflect.Modifier.isStatic(f.modifiers)) { f.isAccessible = true; put("$k.${f.name}", f.get(v)) } }
  else -> println("$k $v") } }
fun run(k: String, f: () -> Any?) { val v = try { f() } catch (x: Exception) { println("$k ERROR $x"); return }; put(k, v) }
val cusps: List<Double> = listOf(%s)
""" % CUSPS, 'run("%s") { Ephemera.%s }', None),
}


def emit(lang):
    head, line, _ = PROGRAM[lang]
    lines = [line % (label, expr) for label, expr in calls(lang)]
    print(head)
    if lang != "kotlin":
        print("\n".join(lines))
        return
    parts = [lines[i:i + 50] for i in range(0, len(lines), 50)]  # the JVM limits a method's size
    for i, p in enumerate(parts):
        print("fun part%d() {\n  %s\n}" % (i, "\n  ".join(p)))
    print("fun main(args: Array<String>) {\n  for (f in args) check(Ephemera.loadData(File(f))) { f }\n  %s\n}"
          % "\n  ".join("part%d()" % i for i in range(len(parts))))


# ---- Comparing ------------------------------------------------------------
def fields(path):
    """The output as {field: value}, with the names the languages choose
    differently made the same."""
    d = {}
    for raw_line in open(path, encoding="utf-8"):
        k, _, v = raw_line.rstrip("\r\n").partition(" ")
        k = k.replace("_", "").lower()
        for a, b in (("eq2h.0", "eq2h.azimuth"), ("eq2h.1", "eq2h.altitude"), ("utc.jdtt", "utc.tt"), ("utc.jdut", "utc.ut")):
            if k.endswith(a):
                k = k[:-len(a)] + b
        if re.search(r"node(mars|moon)\.node$", k):
            k, v = k[:-4] + "ascending", str(v == "ascending")
        if k.endswith("station.turns"):
            k, v = k + "retrograde", str(v == "retrograde")
        if k.endswith("eq2h.apparentaltitude"):  # Kotlin only
            continue
        v = {"true": "1", "false": "0"}.get(v.lower(), v)
        try:
            v = float(v)
        except ValueError:
            pass
        d[k] = v
    return d


def tolerance(k, x):
    if re.search(r"\.selu?-?1\.|^below", k):
        # A local eclipse's maximum is flat: its time follows the processor's
        # rounding to ~0.03 s, and the Sun's azimuth and altitude follow it.
        return 0.1 / 86400 if x > 1e6 else 5e-4
    if abs(x) > 1e6:
        return 0.02 / 86400  # Julian days: an event is found to about 10 ms
    if re.search(r"\.(se|sel|le|seu|selu|leu|rs|lc|station|starrs|occultation|staroccultation)|^(sid|below)", k):
        return 1e-4  # follows the event's time
    if re.search("orbitu?osculating", k):
        return 1e-6  # the perihelion's direction magnifies the compiler's rounding
    return 1e-8


def check(lang, path):
    want, got = fields(EXPECTED), fields(path)
    want["version"] = re.search(r'EPH_VERSION_STRING "(.*?)"', open(os.path.join(ROOT, "include/ephemeris/ephemeris.h")).read()).group(1)
    bad = ["%s: missing" % k for k in want if k not in got] + ["%s: not expected (%s)" % (k, got[k]) for k in got if k not in want]
    for k in want.keys() & got.keys():
        a, b = want[k], got[k]
        same = abs(a - b) <= tolerance(k, a) if isinstance(a, float) and isinstance(b, float) and a == a else str(a) == str(b)
        if not same:
            bad.append("%s: %s, expected %s" % (k, b, a))
    for x in sorted(bad)[:40]:
        print("FAIL %s: %s" % (lang, x))
    if bad:
        sys.exit("%s binding: %d of %d fields wrong" % (lang, len(bad), len(want)))
    print("%s binding: %d fields from %d calls match." % (lang, len(want), len(calls(lang))))


def coverage():
    def read(p):
        return open(os.path.join(ROOT, p), encoding="utf-8").read()
    js = read("bindings/js/index.d.ts")
    public = {
        "js": re.findall(r"^  (\w+)\(", js[js.index("interface Ephemeris"):], re.M),
        "py": re.findall(r"^def ([a-z]\w+)\(", read("bindings/python/src/ephemera/__init__.py"), re.M),
        "swift": re.findall(r"public static (?:func|var) (\w+)", read("bindings/swift/Sources/Ephemera/Ephemera.swift")),
        "kotlin": re.findall(r"^\s*(?:@\w+ )*fun (\w+)", read("bindings/kotlin/src/main/kotlin/io/github/intellecat/ephemera/Ephemera.kt"), re.M),
    }
    exempt, bad = {snake(x) for x in EXEMPT}, 0
    for lang, names in public.items():
        called = {snake(re.match(r"\w+", expr).group()) for _, expr in calls(lang)}
        missing = sorted({n for n in names if snake(n) not in called | exempt})
        assert len(names) > 40, "cannot read the %s API" % lang
        for n in missing:
            print("FAIL %s: %s() is not in tests/bindings/cases.py" % (lang, n))
        bad += len(missing)
        print("%s: %d public functions" % (lang, len(set(names))))
    if bad:
        sys.exit("%d public functions have no binding test" % bad)


def record(path):
    with open(EXPECTED, "w") as f:
        for k, v in fields(path).items():
            if k != "version":
                f.write("%s %s\n" % (k, ("%.12g" % v if abs(v) < 1e6 else "%.10f" % v) if isinstance(v, float) else v))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["emit"] and len(a) == 2 and a[1] in PROGRAM:
        emit(a[1])
    elif a[:1] == ["check"] and len(a) == 3:
        check(a[1], a[2])
    elif a == ["coverage"]:
        coverage()
    elif a[:1] == ["record"] and len(a) == 2:
        record(a[1])
    else:
        sys.exit(__doc__)
