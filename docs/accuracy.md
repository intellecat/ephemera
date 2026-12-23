# Accuracy

[README](../README.md) · [Guide](guide.md) · [Accuracy](accuracy.md) · [Data files](data.md) · [Methods](methods.md)

Every figure here comes from a test or tool in this repository; see also the per-feature figures in the [guide](guide.md).

## At a glance

| What | Checked against | Agreement |
|---|---|---|
| Planets, Sun, Moon (1550–2650) | JPL DE440 | 0.002″ (DE440 tables, geometric), 0.005″ (apparent); 0.16″ (full series), 0.6″ (83 KB file) |
| Planets, Sun, Moon (13,000 BC – AD 17,000) | JPL DE441 | 0.002″ (DE441 tables, geometric), speeds 0.01″/day |
| Houses (22 systems) and angles | independent geometric implementation with ERFA | 0.017″ |
| Ayanamsas | IAU 2006 precession (ERFA); *Indian Astronomical Ephemeris* (Lahiri) | exact; 0.05″ |
| Lunar nodes, Lilith | ELP2000-82B mean elements; DE440 osculating orbit | 0.12″ / 0.54″ (mean); 0.15″ / 1.9″ (true, DE440 tables) |
| Fixed stars (411) | ERFA + DE440 | 0.015″ |
| Eclipses (909, 1901–2100) | NASA *Five Millennium Canon* | types and saros exact; gamma, magnitude 0.0002; maximum 0.6 s |
| Eclipse contacts | brute-force DE440 reference | 0.1 s (1 s for grazing eclipses); 0.6 s (2 s) with the full series |
| Occultation contacts (planets, stars) | brute-force DE440 reference, circular limb | 0.06 s; 0.4 s with the full series |
| Returns, ingresses | JPL DE440 | Sun 0.13 s, Moon 0.02 s |
| Phenomena (phase, magnitude) | DE440 + Mallama & Hilton 2018 | 0.05″, 0.002 mag |
| Planetary nodes and apsides | VSOP87 secular terms; DE440 osculating elements | exact; 0.8″ |
| Minor planets (1,083) | JPL Horizons | 0.25″ |
| Hand-entered constants | IERS, JPL SBDB, DE440 constants, VSOP87 (`tools/audit_constants.py`) | all match |


## Planets, Sun and Moon

Maximum error in apparent geocentric ecliptic longitude/latitude against
JPL DE440 on 3000 random dates in **1550–2650**, for each data file
(`tools/check_accuracy.py`).  The reference is DE440 via Skyfield in the
IAU-2006/2000A ecliptic of date -- the frame Swiss Ephemeris and Horizons
report:

| Body    | full series | 0.1″ file | 1″ file | DE440 tables |
|---------|-------------|-----------|---------|--------------|
| Mercury | 0.03″       | 0.09″     | 0.48″   | 0.004″       |
| Venus   | 0.04″       | 0.11″     | 0.57″   | 0.004″       |
| Mars    | 0.13″       | 0.13″     | 0.56″   | 0.004″       |
| Jupiter | 0.09″       | 0.11″     | 0.36″   | 0.004″       |
| Saturn  | 0.04″       | 0.05″     | 0.47″   | 0.004″       |
| Uranus  | 0.03″       | 0.07″     | 0.48″   | 0.004″       |
| Neptune | 0.01″       | 0.04″     | 0.46″   | 0.004″       |
| Pluto   | 0.03″       | 0.03″     | 0.03″   | 0.004″       |
| Sun     | 0.02″       | 0.02″     | 0.11″   | 0.004″       |
| Moon    | 0.16″       | 0.21″     | 0.62″   | 0.004″       |
| median  | 0.002–0.03″ | 0.004–0.04″ | 0.007–0.11″ | 0.0008″  |

(Maximum of two runs with different dates, rounded up.)  Over 12,000 dates
the DE440 tables stay within 0.005″ across the whole range, up to the edge
of the Sun's disc; before 1.1 the nutation model took them to 0.03″ near
1550 and 2650.  Planets behind the disc are left out: they cannot be seen,
and there the reference bends their light as if the Sun were a point (by up
to 20″) while Ephemera fades the bending to zero at the centre.  The 1″
file is comparable to Swiss Ephemeris' Moshier mode in size and better
for the Moon and the outer planets (Moshier, 1850–2140: Moon 3.2",
Neptune 2.1", Pluto 2.5" max).  Outside 1550–2650 positions come from the
series alone and degrade gradually (Pluto has no data there): against
DE441, the planets are within 4" at 1500, 16" at 2700 and 21" at AD 1000
and AD 3000 (Uranus and Neptune 42" at AD 0; Jupiter, Saturn and Neptune
2–6' at 3000 BC), the Moon within 15" at 1500 and 2' at AD 1000; load the
DE441 tables there.  The frame
there follows the long-term precession of Vondrák et al. (2011), checked
against ERFA to < 0.001 mas from 13,000 BC to AD 17,000.

### Where the remaining error comes from

* **Planets and Moon.**  VSOP87D and ELP2000-82B are fitted to DE200/
  LE200.  Against DE440 they drift slowly (Uranus/Neptune by ~10" over
  1550–2650) and, because their orbital elements' rates differ slightly,
  periodically with growing amplitude (the Moon by 49", Mars by 2.6").
  `tools/fit_correction.py` fits both: a Chebyshev polynomial in time plus
  slowly varying amplitudes of each body's fundamental arguments
  (harmonics of a planet's mean longitude; 20 combinations of the Moon's
  Delaunay arguments).  The corrections leave 0.01–0.07" heliocentric and
  0.16" for the Moon.  Outside 1550–2650 the planets' corrections fade out
  over a century (extrapolated, their harmonics would beat to degrees:
  Uranus 10° ten years out, as in versions before 1.1); the Moon's keeps its
  edge amplitudes.  The Moon's apparent
  place applies light-time (~0.7") and nutation but no annual aberration,
  matching the reference to ~0.001".
* **Frame.**  The series are evaluated in their native IAU-1976 frame and
  rotated to the IAU-2006 ecliptic of date (`frame_1976_to_2006`, checked
  against ERFA to <0.001 mas; Vondrák et al. 2011 outside 1550–2650).  Without it longitudes drift by 0.3"/century
  and the ecliptic is tilted by 0.04".  Nutation is IAU 2000B's 77 terms
  with the full polynomials of their arguments, within 2 mas of IAU 2000A
  over AD 0–3000, 4 mas at 3000 BC and 9 mas at 13,000 BC and AD 17,000
  (IAU 2000B's linear arguments drift to 1.4" at 3000 BC; IAU 1980 was off
  by up to 18 mas over 1850–2140).
* **Apparent place.**  Iterated light-time, relativistic light deflection
  by the Sun (finite-distance form: up to ~1.7" at the solar limb for a body
  behind the Sun, ~0 for one in front of it; inside the unobservable solar disc
  deflection is smoothly faded to zero at the centre, keeping positions
  continuous while differing from Swiss Ephemeris by up to ~4" inside the disc
  with a small ~10"/day speed step at the limb), first-order annual aberration
  and nutation.
  The Moon uses light-time without the annual-aberration term (the two
  cancel to first order for a body moving with the Earth).
  `eph_tdb_minus_tt()` is provided for callers that want the TDB timescale
  used by the dynamical theories.

### The DE440 and DE441 tables themselves

How faithfully the tables reproduce the kernel, apart from the apparent-place
model: geometric positions through the library against the kernel in the
same frame.  The DE440 tables are within 0.0017″ of DE440 (median
0.00024″, 6,000 dates over 1550–2650).  The DE441 tables are within
0.0017″ of DE441 (median 0.0002″, 12,000 dates over 13,000 BC – AD 17,000),
speeds within 0.0085″/day (120,000 dates, against DE441's own velocities),
the Moon's distance within 9 m.  In 1450–1550 and 2650–2750 the frame
blends Vondrák's precession into IAU 2006 and differs from either by up to
0.009″, the amount the two models differ by there.  Details and the commands
in [data files](data.md).

## Compared with Swiss Ephemeris

Ephemera 1.1 against Swiss Ephemeris 2.10.04 with its full `.se1` files,
December 2026: 1,500 random dates over 13,000 BC – AD 17,000 at random
places, about 60 quantities (positions, houses, sidereal time, ayanamsas,
stars, eclipses, crossings, rise and set), with Swiss Ephemeris given our
ΔT so that UT results compare like for like.  Where the two disagreed, an
independent reference decided: JPL DE441 (via Skyfield), ERFA's long-term
precession with the CIO locator integrated along its pole, and NASA's Five
Millennium Canon.  Swiss Ephemeris was a test oracle only: none of its code
or data is in Ephemera.  Elsewhere the two agree within the differences of
frame and ΔT model.

| | Ephemera | Swiss Ephemeris | Reference |
|---|---|---|---|
| Data for 13,000 BC – AD 17,000 at 0.002″ | 112 MB (107 MB DE441 + 5.5 MB DE440) | 118 MB | |
| Long-term precession | Vondrák et al. 2011: within 0.001 mas | 6″ off at 2000 BC, 36″ at 11,000 BC | ERFA |
| Sidereal time | 0.38″ at AD 0, 10.5″ at 3000 BC, 0.06″ at AD 3000 | 323″, 2,404″, 133″ | ERFA, CIO locator integrated |
| Eclipses | all 1,225 solar and 496 lunar of 2000 BC – AD 2800 found, saros exact | misses central eclipses at AD 12,339, 13,506 and 14,814 | NASA canon |
| True node, 3000 BC – AD 1000 | 0.11″ max, 0.02″ median | 71″ max, 5.4″ median | DE441 osculating orbit |
| Osculating Lilith, 3000 BC – AD 1000 | 1.2″ max, 0.19″ median | 0.8″ max, 0.13″ median | DE441 osculating orbit |
| Osculating Lilith, 1900–2100 | 1.8″ max, 0.015″ median | 0.6″ max, 0.11″ median | DE441 osculating orbit |

Far from 2000 both libraries are much finer than what limits accuracy
there: ΔT, uncertain by minutes before about 500 BC and by hours at
10,000 BC.  Ephemera follows the current standards for it (Stephenson,
Morrison & Hohenkerk, 2021 update) and for the frame (Vondrák et al. 2011).

## Performance

With the pure-Chebyshev DE440 tables, each body evaluates a compact Chebyshev
polynomial directly (no VSOP87/ELP trigonometric series), and the Earth, Moon,
frame rotations and nutation are cached per date and thread.  With the analytical
series files, each body's series is evaluated in a single pass with analytical
first and second derivatives (position, velocity and acceleration together).
A full chart (14 bodies with speeds, Asc/MC, houses) takes, on one core of a
modern desktop/laptop CPU, ~0.025 ms with the DE440 tables (~0.42 s for 200,000
Moon positions in Node WebAssembly), ~0.05 ms with the 1″ file, ~0.10 ms with
the 0.1″ file, and ~0.20 ms with the full series.
