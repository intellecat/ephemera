#!/usr/bin/env python3
"""Regenerate tests/occultation_ref.h (development only): contacts of lunar
occultations of the planets and of four stars from JPL DE440 through Skyfield,
without Besselian elements:

  * local: topocentric apparent places from a point of the WGS84 ellipsoid;
    contacts where the separation equals the sum (1st/4th) or the difference
    (2nd/3rd) of the semidiameters;
  * global: the first and last instants when any point of the ellipsoid sees
    the body touch the Moon, found by minimising over the surface.

Moon radius k = 0.2725076 Earth equatorial radii, planet radii as in
src/phenomena.cpp, stars from data/stars_data.cpp, UT from the library's
Delta-T table.  Each occultation is the first after a date, found here from
the geocentric places, not by the library.  Needs skyfield, numpy, scipy:

    python3 tools/make_occultation_reference.py [path/to/de440.bsp]
"""
import math
import os
import re
import sys

import numpy as np
from scipy.optimize import minimize
from skyfield.api import Star, wgs84

from make_eclipse_reference import (A_KM, F, ROOT, Sky, apparent_km, delta_t,
                                    golden, rest_km, root)

MOON_KM = 0.2725076 * A_KM
PLANETS = [("MERCURY", "mercury", 2439.4), ("VENUS", "venus", 6051.8),
           ("MARS", "mars barycenter", 3389.5), ("JUPITER", "jupiter barycenter", 69911.0),
           ("SATURN", "saturn barycenter", 58232.0), ("URANUS", "uranus barycenter", 25362.0),
           ("NEPTUNE", "neptune barycenter", 24622.0)]
STARS = ["Aldebaran", "Regulus", "Spica", "Antares"]
STARTS = [2437700.5, 2444300.5, 2451000.5, 2457400.5]  # 1962, 1980, 1998, 2016
FAR = 1e18  # km: a star, without parallax


def catalogue():
    text = open(os.path.join(ROOT, "data", "stars_data.cpp")).read()
    row = (r'\{"([^"]+)", "[^"]*", \d+, [-\d.]+f, ([-\d.]+), ([-\d.]+), ([-\d.]+)f, '
           r'([-\d.]+)f, ([-\d.]+)f, ([-\d.]+)f\}')
    out = {}
    for m in re.findall(row, text):
        ra, dec, pmr, pmd, plx, rv = map(float, m[1:])
        out[m[0]] = Star(ra_hours=math.degrees(ra) / 15, dec_degrees=math.degrees(dec),
                         ra_mas_per_year=pmr, dec_mas_per_year=pmd, parallax_mas=plx,
                         radial_km_per_s=rv, epoch=2451545.0)
    return out


class Occultations(Sky):
    def vectors(self, target, radius, jd):
        """Body and Moon (km), true equator of date."""
        t = self.ts.tt_jd(jd)
        e = self.earth.at(t)
        if radius > 0:
            b = apparent_km(e, target)
        else:
            b = e.observe(target).apparent().position.km
            b = b / np.linalg.norm(b) * FAR
        return t.M @ b, t.M @ apparent_km(e, self.moon)

    def surface_gap(self, target, radius, jd):
        """Least separation - (sum of the semidiameters) over the ellipsoid."""
        b, m = self.vectors(target, radius, jd)

        def gap(z):
            c = 1 / math.sqrt(1 - F * (2 - F) * math.sin(z[0]) ** 2)
            p = A_KM * c * np.array([math.cos(z[0]) * math.cos(z[1]),
                                     math.cos(z[0]) * math.sin(z[1]),
                                     (1 - F) ** 2 * math.sin(z[0])])
            vb, vm = b - p, m - p
            nb, nm = np.linalg.norm(vb), np.linalg.norm(vm)
            sep = 2 * math.asin(np.linalg.norm(vb / nb - vm / nm) / 2)
            return (sep - math.asin(radius / nb) - math.asin(MOON_KM / nm)) * 1e3
        start = min(((la, lo) for la in (-1.2, -0.5, 0.5, 1.2) for lo in np.arange(0, 6.2, 0.5)),
                    key=gap)
        return minimize(gap, start, method="Nelder-Mead",
                        options=dict(xatol=1e-8, fatol=1e-13, maxiter=4000)).fun

    def global_next(self, target, radius, start):
        """First and last contact on the Earth of the first occultation
        whose maximum follows `start` (TT)."""
        jds = start + np.arange(0, 7300, 0.125)
        t = self.ts.tt_jd(jds)
        e = self.earth.at(t)
        sep = e.observe(target).apparent().separation_from(
            e.observe(self.moon).apparent()).degrees
        for i in range(1, len(jds) - 1):
            if sep[i] > 3 or sep[i] > sep[i - 1] or sep[i] > sep[i + 1]:
                continue

            def axis(x):  # the shadow axis' distance from the Earth's centre
                b, m = self.vectors(target, radius, x)
                u = (b - m) / np.linalg.norm(b - m)
                return np.linalg.norm(np.cross(m, u))
            top = golden(axis, jds[i] - 0.2, jds[i] + 0.2)
            gap = lambda x: self.surface_gap(target, radius, x)
            if top > start and gap(top) < 0:
                return top, root(gap, top - 0.24, top), root(gap, top, top + 0.24)
        raise SystemExit("no occultation found")

    def seen_local(self, target, radius, lon, lat, top):
        """Contacts (TT) from a place, or None; the body must be well up."""
        ts = self.load.timescale(delta_t=delta_t(top))
        obs = self.earth + wgs84.latlon(lat, lon)

        def gap(x, sign=1):
            o = obs.at(ts.tt_jd(x))
            b, m = o.observe(target), o.observe(self.moon)
            r = math.asin(radius / rest_km(o, b)) if radius > 0 else 0.0
            return (b.apparent().separation_from(m.apparent()).radians -
                    math.asin(MOON_KM / rest_km(o, m)) - sign * r)
        mid = golden(gap, top - 0.2, top + 0.2)
        if gap(mid, -1) > -2e-4:
            return None
        if obs.at(ts.tt_jd(mid)).observe(target).apparent().altaz()[0].degrees < 10:
            return None
        c = [root(lambda x: gap(x, s), *span) for s, span in
             ((1, (mid - 0.1, mid)), (-1, (mid - 0.1, mid)),
              (-1, (mid, mid + 0.1)), (1, (mid, mid + 0.1)))]
        return (mid, *c)


def main():
    sky = Occultations(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "de440.bsp"))
    stars = catalogue()
    rng = np.random.default_rng(7)
    rows, local = [], []
    for name, target, radius in ([(n, sky.eph[t], r) for n, t, r in PLANETS] +
                                 [(n, stars[n], 0.0) for n in STARS]):
        body = f'EPH_{name}, ""' if radius > 0 else f'-1, "{name}"'
        for start in STARTS:
            top, begin, end = sky.global_next(target, radius, start)
            rows.append((body, start, top, begin, end))
            for _ in range(400):  # a place that sees it
                lon, lat = float(rng.uniform(-180, 180)), float(rng.uniform(-70, 70))
                seen = sky.seen_local(target, radius, lon, lat, top)
                if seen:
                    local.append((body, lon, lat, top) + seen)
                    break
        print(name, len(rows), len(local), file=sys.stderr)
    with open(os.path.join(ROOT, "tests", "occultation_ref.h"), "w") as f:
        f.write("/* Generated by tools/make_occultation_reference.py from JPL DE440\n"
                " * (Skyfield): lunar occultations computed from apparent places, TT. */\n"
                "#pragma once\n\n"
                "/* The first occultation after `start`: a body, or a star by name. */\n"
                "struct GlobalOcc { int body; const char* star; double start, max, begin, end; };\n"
                "static const GlobalOcc kGlobalOcc[] = {\n")
        for r in rows:
            f.write("    {%s, %.1f, %.8f, %.8f, %.8f},\n" % r)
        f.write("};\n\n/* Seen from a place (degrees): the global maximum, the local one and\n"
                " * the contacts. */\nstruct LocalOcc { int body; const char* star; double lon, lat, "
                "global_max, max, c1, c2, c3, c4; };\nstatic const LocalOcc kLocalOcc[] = {\n")
        for r in local:
            f.write("    {%s, %.6f, %.6f, %.8f, %.8f, %.8f, %.8f, %.8f, %.8f},\n" % r)
        f.write("};\n")
    print(len(rows), "global,", len(local), "local")


if __name__ == "__main__":
    main()
