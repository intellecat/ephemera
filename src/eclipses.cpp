#include "internal.h"

#include <cstdint>

#include "../include/ephemeris/ephemeris.h"

/*
 * Solar and lunar eclipses from the Sun and Moon positions (any data file
 * with the Earth and the Moon), following the Explanatory Supplement to
 * the Astronomical Almanac (1992, ch. 8).
 *
 * Solar eclipses use Besselian elements computed directly from the
 * apparent geocentric positions: the shadow axis runs from the Moon away
 * from the Sun; the fundamental plane passes through the Earth's centre
 * perpendicular to it; (x, y) is where the axis crosses it, l1 and l2 the
 * penumbral and umbral radii there, all in Earth equatorial radii.  The
 * Earth's flattening is handled by scaling y (y1 = y / rho1).
 *
 * Lunar eclipses compare the Moon with the Earth's shadow at the Moon's
 * distance, enlarged for the atmosphere by Danjon's rule (the Earth's
 * radius by 1/85).
 *
 * The searches skip lunations far from a node (Meeus, Astronomical
 * Algorithms, ch. 54), then sample the Sun and Moon once around each
 * candidate and interpolate them (Chebyshev) for the many evaluations the
 * contacts need.
 *
 * Lunar occultations of planets and stars are the same geometry with the
 * body in place of the Sun: its radius for a planet, a point at infinity for
 * a star.  Their searches step through the Moon's conjunctions with the body.
 *
 * All times are TT (Julian days), but UT for the occultations.
 *
 * Built with EPHEMERIS_NO_ECLIPSES, the functions are stubs returning -1.
 */

#ifndef EPHEMERIS_NO_ECLIPSES

namespace {

constexpr double kEarthRadiusKm = 6378.137;
constexpr double kFlattening = 1.0 / 298.257223563;
constexpr double kE2 = kFlattening * (2.0 - kFlattening); /* e^2 */
constexpr double kSunRadiusKm = 696000.0;
/* Moon radius / Earth radius (NASA's eclipse canon): for the penumbra; for the umbra the
 * smaller value through the limb valleys (as NASA's eclipse canon). */
constexpr double kMoonK = 0.272488;
constexpr double kMoonK2 = 0.2722810;
constexpr double kSynodicMonth = 29.530588861;
/* For occultations the mean limb (IAU 1982). */
constexpr double kMoonLimbK = 0.2725076;
/* A star's distance, in Earth radii: far enough to have no parallax. */
constexpr double kStarDistance = 1e12;

/* Apparent geocentric equatorial vector (true equator of date), in Earth
 * equatorial radii. */
bool equatorial(int body, double jd_tt, eph::Vec3& v) {
    double lon, lat, dist;
    if (!eph::position_apparent_nospeed_tt(body, jd_tt, lon, lat, dist))
        return false;
    double dpsi, deps;
    eph::nutation(jd_tt, dpsi, deps);
    const double eps = eph::mean_obliquity(jd_tt) + deps;
    const double ce = std::cos(eps), se = std::sin(eps);
    const double sl = std::sin(lon), cl = std::cos(lon);
    const double sb = std::sin(lat), cb = std::cos(lat);
    const double r = dist * eph::AU_KM / kEarthRadiusKm;
    v = {r * cb * cl, r * (ce * cb * sl - se * sb), r * (se * cb * sl + ce * sb)};
    return true;
}

/* The Sun and Moon vectors over [a, b] as Chebyshev series: degree 8 over
 * a day interpolates the Moon to ~1e-10 Earth radii. */
constexpr int kDegree = 8;
constexpr double kHalfWindow = 0.5;

/* What casts the shadow: a body, or a star by its index. */
struct Source {
    int body = EPH_SUN;
    int star = -1;
    double radius = kSunRadiusKm / kEarthRadiusKm; /* Earth radii */
    double k1 = kMoonK, k2 = kMoonK2;              /* the Moon's, outer and inner cone */
};

bool source_vector(const Source& src, double jd_tt, eph::Vec3& v) {
    if (src.star < 0) return equatorial(src.body, jd_tt, v);
    eph_position p;
    if (eph_star_position_apparent_tt(src.star, jd_tt, &p) != 0) return false;
    double ra, dec;
    eph_ecliptic_to_equatorial(p.longitude, p.latitude, jd_tt, &ra, &dec);
    v = {kStarDistance * std::cos(dec) * std::cos(ra), kStarDistance * std::cos(dec) * std::sin(ra),
         kStarDistance * std::sin(dec)};
    return true;
}

struct Track {
    double a = 0.0, b = 0.0;
    Source src;
    double c[6][kDegree + 1];
};

/* Samples tr.src and the Moon. */
bool make_track(double a, double b, Track& tr) {
    const int n = kDegree + 1;
    double f[n][6];
    for (int k = 0; k < n; ++k) {
        const double x = std::cos(eph::PI * (k + 0.5) / n);
        const double t = (a + b) / 2 + x * (b - a) / 2;
        eph::Vec3 s, m;
        if (!source_vector(tr.src, t, s) || !equatorial(EPH_MOON, t, m)) return false;
        const double v[6] = {s.x, s.y, s.z, m.x, m.y, m.z};
        for (int i = 0; i < 6; ++i) f[k][i] = v[i];
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int k = 0; k < n; ++k) sum += f[k][i] * std::cos(eph::PI * j * (k + 0.5) / n);
            tr.c[i][j] = (j == 0 ? 1.0 : 2.0) * sum / n;
        }
    tr.a = a;
    tr.b = b;
    return true;
}

/* The Sun or other source (s) and the Moon (m) at t: from the track when it
 * covers t; without a track, the Sun. */
bool vectors(const Track* tr, double t, eph::Vec3& s, eph::Vec3& m) {
    if (!tr || !(t >= tr->a && t <= tr->b))
        return (tr ? source_vector(tr->src, t, s) : equatorial(EPH_SUN, t, s)) &&
               equatorial(EPH_MOON, t, m);
    const double x = (2 * t - tr->a - tr->b) / (tr->b - tr->a);
    double v[6];
    for (int i = 0; i < 6; ++i) { /* Clenshaw */
        double b1 = 0.0, b2 = 0.0;
        for (int j = kDegree; j >= 1; --j) {
            const double b0 = 2 * x * b1 - b2 + tr->c[i][j];
            b2 = b1;
            b1 = b0;
        }
        v[i] = x * b1 - b2 + tr->c[i][0];
    }
    s = {v[0], v[1], v[2]};
    m = {v[3], v[4], v[5]};
    return true;
}

double dot(const eph::Vec3& a, const eph::Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

/* ---- solar: Besselian elements ------------------------------------------ */

struct Bessel {
    double x, y, z;      /* Moon on the fundamental plane frame       */
    double d, mu;        /* declination, Greenwich hour angle of axis */
    double l1, l2;       /* penumbral, umbral radius on the plane     */
    double tan1, tan2;   /* cone half-angle tangents                  */
    double rho1, d1;     /* flattening: y1 = y / rho1, auxiliary decl. */
    double gl;           /* |Sun - Moon| in Earth radii               */
    double sun_sd;       /* Sun angular semidiameter (radians)        */
};

bool bessel(const Track* tr, double jd_tt, Bessel& b) {
    eph::Vec3 s, m;
    if (!vectors(tr, jd_tt, s, m)) return false;
    const eph::Vec3 g = s - m;
    const double gl = eph::length(g);
    const eph::Vec3 u = {g.x / gl, g.y / gl, g.z / gl};
    b.d = std::asin(u.z);
    const double a = std::atan2(u.y, u.x);
    const eph::Vec3 i = {-std::sin(a), std::cos(a), 0.0};
    const eph::Vec3 j = {-std::sin(b.d) * std::cos(a), -std::sin(b.d) * std::sin(a),
                         std::cos(b.d)};
    b.x = dot(m, i);
    b.y = dot(m, j);
    b.z = dot(m, u);
    const double jd_ut = eph_tt_to_ut(jd_tt);
    b.mu = eph::normalize(eph_sidereal_time(jd_ut) - a);
    static constexpr Source kSun;
    const Source& src = tr ? tr->src : kSun;
    const double rs = src.radius;
    b.gl = gl;
    b.sun_sd = rs / (gl + b.z);
    const double sin1 = (rs + src.k1) / gl, sin2 = (rs - src.k2) / gl;
    b.tan1 = sin1 / std::sqrt(1.0 - sin1 * sin1);
    b.tan2 = sin2 / std::sqrt(1.0 - sin2 * sin2);
    b.l1 = b.z * b.tan1 + src.k1 / std::sqrt(1.0 - sin1 * sin1);
    b.l2 = b.z * b.tan2 - src.k2 / std::sqrt(1.0 - sin2 * sin2);
    b.rho1 = std::sqrt(1.0 - kE2 * std::cos(b.d) * std::cos(b.d));
    b.d1 = std::atan2(std::sin(b.d) / b.rho1,
                      std::sqrt(1.0 - kE2) * std::cos(b.d) / b.rho1);
    return true;
}

/* Distance of the shadow axis from the Earth's centre (flattened units). */
double gamma_of(const Bessel& b) { return std::hypot(b.x, b.y / b.rho1); }

/* Signed distance (Earth radii; negative inside) from the shadow axis to
 * the Earth's outline on the fundamental plane, the ellipse x = cos t,
 * y = rho1 sin t; `t` returns the nearest point's parameter. */
double outline_distance(const Bessel& b, double* t_out = nullptr) {
    const double r = b.rho1;
    double t = std::atan2(b.y / r, b.x);
    for (int i = 0; i < 6; ++i) { /* Newton on (P - E(t)) . E'(t) = 0 */
        const double c = std::cos(t), s = std::sin(t);
        const double g = -(b.x - c) * s + (b.y - r * s) * r * c;
        const double dg = -s * s - c * (b.x - c) - r * r * c * c - r * s * (b.y - r * s);
        t -= g / dg;
    }
    if (t_out) *t_out = t;
    const double d = std::hypot(b.x - std::cos(t), b.y - r * std::sin(t));
    return gamma_of(b) < 1.0 ? -d : d;
}

/* The distance on the fundamental plane at which a shadow cone of radius r
 * there and half-angle f (tan f = tanf) touches the Earth: the cone's
 * surface is tilted, so it reaches the limb when (d - r) cos f = 1, i.e.
 * d - 1 = r + sec f - 1 (1e-5 Earth radii: 0.1 s, seconds when the shadow
 * grazes). */
double touch_radius(double r, double tanf) { return r + std::sqrt(1.0 + tanf * tanf) - 1.0; }

/* The observer in the fundamental frame: xi, eta, zeta (Earth radii). */
void observer_frame(const Bessel& b, const eph_observer& o, double& xi, double& eta,
                    double& zeta) {
    const double sp = std::sin(o.latitude), cp = std::cos(o.latitude);
    const double h = o.elevation / 1000.0 / kEarthRadiusKm;
    const double C = 1.0 / std::sqrt(1.0 - kE2 * sp * sp);
    const double rs = (C * (1.0 - kE2) + h) * sp;
    const double rc = (C + h) * cp;
    const double H = b.mu + o.longitude;
    const double sd = std::sin(b.d), cd = std::cos(b.d);
    const double sH = std::sin(H), cH = std::cos(H);
    xi = rc * sH;
    eta = rs * cd - rc * cH * sd;
    zeta = rs * sd + rc * cH * cd;
}

/* ---- root finding and minimisation -------------------------------------- */

/* Zero of f in [a, b] where f(a), f(b) differ in sign (false position,
 * Illinois); non-template core avoids duplicating the solver per lambda. */
bool root_fn(bool (*f)(double, double&, void*), void* ctx, double a, double b,
             double& t) {
    double fa, fb;
    if (!f(a, fa, ctx) || !f(b, fb, ctx) || (fa < 0) == (fb < 0)) return false;
    int side = 0;
    for (int i = 0; i < 100 && std::fabs(b - a) > 1e-9; ++i) {
        const double c = (fa * b - fb * a) / (fa - fb);
        double fc;
        if (!f(c, fc, ctx)) return false;
        if (fc == 0.0) {
            a = b = c;
            break;
        }
        if ((fc < 0) == (fb < 0)) {
            b = c;
            fb = fc;
            if (side == -1) fa /= 2;
            side = -1;
        } else {
            a = c;
            fa = fc;
            if (side == 1) fb /= 2;
            side = 1;
        }
    }
    t = (a + b) / 2;
    return true;
}

template <typename F>
bool root(F f, double a, double b, double& t) {
    auto thunk = [](double x, double& v, void* p) -> bool {
        return (*static_cast<F*>(p))(x, v);
    };
    return root_fn(thunk, &f, a, b, t);
}

/* Minimum of f in [a, b] (golden section, to ~1e-8 day). */
bool minimum_fn(bool (*f)(double, double&, void*), void* ctx, double a,
                double b, double& t, double& value) {
    const double g = (std::sqrt(5.0) - 1.0) / 2.0;
    double c = b - g * (b - a), d = a + g * (b - a), fc, fd;
    if (!f(c, fc, ctx) || !f(d, fd, ctx)) return false;
    while (b - a > 1e-8) {
        if (fc < fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            if (!f(c, fc, ctx)) return false;
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            if (!f(d, fd, ctx)) return false;
        }
    }
    t = (a + b) / 2;
    return f(t, value, ctx);
}

template <typename F>
bool minimum(F f, double a, double b, double& t, double& value) {
    auto thunk = [](double x, double& v, void* p) -> bool {
        return (*static_cast<F*>(p))(x, v);
    };
    return minimum_fn(thunk, &f, a, b, t, value);
}

/* Meeus (Astronomical Algorithms, ch. 54): for lunation k (k = 0: the
 * new moon of 2000-01-06; full moons at k + 0.5) the approximate time of
 * maximum (minutes) and gamma (~0.01), with u for the shadow radii.  The
 * mean arguments keep their T^2..T^4 terms (ch. 49): without them gamma is
 * off by 0.24 at 2000 BC and grazing eclipses fail the screen below. */
struct Estimate {
    double jde, gamma, u;
};

Estimate estimate(double k, bool lunar) {
    const double d = eph::DEG, T = k / 1236.85;
    const double E = 1.0 - 0.002516 * T - 0.0000074 * T * T;
    const double T2 = T * T, T3 = T2 * T, T4 = T3 * T;
    const double M = (2.5534 + 29.10535670 * k - 0.0000014 * T2 - 0.00000011 * T3) * d;
    const double Mp = (201.5643 + 385.81693528 * k + 0.0107582 * T2 + 0.00001238 * T3 -
                       0.000000058 * T4) * d;
    const double F = (160.7108 + 390.67050284 * k - 0.0016118 * T2 - 0.00000227 * T3 +
                      0.000000011 * T4) * d;
    const double O = (124.7746 - 1.56375588 * k + 0.0020672 * T2 + 0.00000215 * T3) * d;
    const double F1 = F - 0.02665 * d * std::sin(O);
    const double A1 = (299.77 + 0.107408 * k) * d;
    double jde = 2451550.09766 + kSynodicMonth * k + 0.00015437 * T * T;
    jde += lunar ? -0.4065 * std::sin(Mp) + 0.1727 * E * std::sin(M)
                 : -0.4075 * std::sin(Mp) + 0.1721 * E * std::sin(M);
    jde += 0.0161 * std::sin(2 * Mp) - 0.0097 * std::sin(2 * F1) +
           0.0073 * E * std::sin(Mp - M) - 0.0050 * E * std::sin(Mp + M) -
           0.0023 * std::sin(Mp - 2 * F1) + 0.0021 * E * std::sin(2 * M) +
           0.0012 * std::sin(Mp + 2 * F1) + 0.0006 * E * std::sin(2 * Mp + M) -
           0.0004 * std::sin(3 * Mp) - 0.0003 * E * std::sin(M + 2 * F1) +
           0.0003 * std::sin(A1) - 0.0002 * E * std::sin(M - 2 * F1) -
           0.0002 * E * std::sin(2 * Mp - M) - 0.0002 * std::sin(O);
    const double P = 0.2070 * E * std::sin(M) + 0.0024 * E * std::sin(2 * M) -
                     0.0392 * std::sin(Mp) + 0.0116 * std::sin(2 * Mp) -
                     0.0073 * E * std::sin(Mp + M) + 0.0067 * E * std::sin(Mp - M) +
                     0.0118 * std::sin(2 * F1);
    const double Q = 5.2207 - 0.0048 * E * std::cos(M) + 0.0020 * E * std::cos(2 * M) -
                     0.3299 * std::cos(Mp) - 0.0060 * E * std::cos(Mp + M) +
                     0.0041 * E * std::cos(Mp - M);
    const double W = std::fabs(std::cos(F1));
    const double gamma = (P * std::cos(F1) + Q * std::sin(F1)) * (1.0 - 0.0048 * W);
    const double u = 0.0059 + 0.0046 * E * std::cos(M) - 0.0182 * std::cos(Mp) +
                     0.0004 * std::cos(2 * Mp) - 0.0005 * std::cos(M + Mp);
    return {jde, gamma, u};
}

/* The estimate moved to the true geometric new (full) moon of the loaded
 * data, with gamma from the Moon's latitude there (in Earth radii).  Meeus'
 * time drifts from DE441 by hours far from 2000 (a day at 12,000 BC), more
 * than the +-0.2 day the search allows; this holds at any date. */
bool syzygy(Estimate& e, bool lunar) {
    double t = e.jde;
    eph_position s, m;
    for (int i = 0; i < 8; ++i) {
        if (eph_position_tt(EPH_SUN, t, &s) || eph_position_tt(EPH_MOON, t, &m)) return false;
        const double el = std::remainder(m.longitude - s.longitude - (lunar ? eph::PI : 0.0),
                                         2.0 * eph::PI);
        const double dt = el / (m.longitude_speed - s.longitude_speed);
        t -= dt;
        if (std::fabs(dt) < 1e-6) break;
    }
    if (eph_position_tt(EPH_MOON, t, &m)) return false;
    e.jde = t;
    e.gamma = std::sin(m.latitude) * m.distance / (6378.137 / eph::AU_KM);
    return true;
}

/* Whether lunation k may have an eclipse (Meeus' limits with a margin). */
bool possible(const Estimate& e, bool lunar) {
    return std::fabs(e.gamma) < (lunar ? 1.5573 : 1.5433) + e.u + 0.05;
}

/* The same screen on Meeus' estimate alone, before syzygy() (which costs
 * a few positions): its gamma is within 0.01 of the truth near 2000 and
 * 0.15 at 12,900 BC (DE441), so the margin grows with the distance, up to
 * the end of DE441 (beyond it no data is meaningful, and an unbounded
 * margin would refine every lunation of an absurd date). */
bool maybe_possible(const Estimate& e, double k, bool lunar) {
    const double T = std::fmin(std::fabs(k / 1236.85 / 150.0), 1.3); /* 15,000 years = 1 */
    return std::fabs(e.gamma) < (lunar ? 1.5573 : 1.5433) + e.u + 0.10 + 0.25 * T * T;
}

/* The lunations to try, from just before (or after) jd. */
double first_lunation(double jd, int direction, bool lunar) {
    const double half = lunar ? 0.5 : 0.0;
    return std::floor((jd - 2451550.09766) / kSynodicMonth - half) + half - direction;
}

/* Saros series: consecutive lunations step 38 series (mod 223).  The
 * residue names one series per 223: of r - 446 .. r + 446, the one alive at
 * lunation n, NASA's numbering (negative before about 1900 BC).  A series
 * starts about 1.76 (solar) / 1.67 (lunar) saros cycles after the one
 * before and lives about 70-85 cycles, so the others are ~7,000 years off. */
int saros(double k, bool lunar) {
    const long n = (long)std::floor(k);
    long r = ((lunar ? 124 : 112) + 38 * n) % 223;
    if (r <= 0) r += 223;
    const double q = std::floor(n / 223.0);  /* saros cycle of this eclipse */
    long best = r;
    double best_off = 1e300;
    for (long s = r - 446; s <= r + 446; s += 223) {
        const double q0 = lunar ? -255.7 + 1.670 * s : -275.0 + 1.761 * s;
        const double off = std::fabs(q - q0 - 38.0);  /* from mid-life */
        if (off < best_off) {
            best_off = off;
            best = s;
        }
    }
    return (int)best;
}

/* Starting lunation quotient floor(n0 / 223) for Saros series 0..180 from
 * NASA's Five Millennium Catalog (Espenak & Meeus; public domain).  Since
 * every eclipse in a series shares the same n mod 223, member number is
 * floor(n / 223) - q0[s] + 1 across -2955..+3000+. */
static const int16_t kSolarSarosQ0[181] = {
    -275, -271, -270, -267, -263, -262, -260, -255, -254, -254, -248, -250, -259, -252, -253,
    -253, -248, -246, -245, -241, -238, -238, -232, -230, -230, -224, -223, -222, -217, -216,
    -225, -212, -220, -221, -218, -215, -215, -211, -207, -207, -203, -199, -199, -195, -192,
    -191, -187, -184, -185, -181, -178, -189, -188, -182, -183, -181, -176, -176, -173, -169,
    -168, -165, -161, -160, -158, -153, -153, -151, -146, -152, -157, -149, -152, -150, -146,
    -145, -143, -138, -137, -135, -130, -129, -128, -123, -121, -121, -115, -116, -125, -110,
    -119, -120, -116, -113, -112, -109, -106, -105, -101,  -98,  -97,  -93,  -91,  -90,  -85,
     -84,  -86,  -81,  -81,  -88,  -86,  -82,  -81,  -79,  -75,  -75,  -71,  -67,  -67,  -64,
     -60,  -59,  -56,  -52,  -53,  -53,  -46,  -56,  -57,  -50,  -51,  -49,  -44,  -44,  -42,
     -38,  -36,  -34,  -30,  -28,  -28,  -22,  -21,  -22,  -15,  -21,  -26,  -21,  -20,  -19,
     -15,  -13,  -11,   -8,   -5,   -4,    0,    3,    3,    7,   10,    9,   14,   15,    5,
       8,   12,   11,   13,   18,   19,   21,   26,   26,   29,   33,   33,   36,   40,   40,
      42,
};

static const int16_t kLunarSarosQ0[181] = {
       0, -254, -251, -254, -258, -248, -257, -255, -250, -250, -248, -243, -242, -240, -235,
    -234, -232, -227, -227, -224, -219, -220, -218, -213, -224, -224, -218, -218, -217, -212,
    -211, -210, -204, -204, -201, -196, -196, -194, -189, -188, -187, -182, -182, -193, -178,
    -186, -187, -182, -180, -179, -174, -173, -171, -166, -164, -163, -159, -157, -156, -151,
    -150, -155, -146, -151, -155, -152, -149, -148, -144, -141, -140, -138, -133, -132, -130,
    -126, -126, -122, -118, -119, -117, -113, -123, -122, -117, -117, -116, -110, -109, -108,
    -103, -101, -100,  -95,  -94,  -92,  -87,  -87,  -87,  -81,  -87,  -91,  -86,  -85,  -85,
     -80,  -78,  -78,  -73,  -71,  -70,  -65,  -64,  -62,  -58,  -56,  -56,  -51,  -50,  -60,
     -56,  -53,  -55,  -51,  -47,  -47,  -43,  -41,  -39,  -36,  -33,  -32,  -29,  -25,  -25,
     -22,  -18,  -25,  -27,  -19,  -23,  -22,  -17,  -16,  -14,  -10,   -9,   -7,   -2,   -1,
       0,    5,    5,    7,   13,   11,    3,   16,    8,    8,   13,   14,   16,   20,   22,
      22,   27,   30,   30,   35,   36,   37,   42,   43,   35,   43,   41,   39,   42,   45,
      45,
};

int saros_member(double k, int s, bool lunar) {
    if (s < (lunar ? 1 : 0) || s > 180) return 0;
    const long n = (long)std::floor(k);
    const long q = n >= 0 ? n / 223 : -((-n + 222) / 223);
    const int m = (int)(q - (lunar ? kLunarSarosQ0[s] : kSolarSarosQ0[s]) + 1);
    return m > 0 ? m : 0;
}

/* Overlap of two discs (radii r1 = Sun, r2 = Moon, centre distance c) as
 * a fraction of the first disc's area. */
double obscuration(double r1, double r2, double c) {
    if (c >= r1 + r2) return 0.0;
    if (c <= std::fabs(r1 - r2)) return r2 >= r1 ? 1.0 : (r2 * r2) / (r1 * r1);
    const double a1 = std::acos((c * c + r1 * r1 - r2 * r2) / (2 * c * r1));
    const double a2 = std::acos((c * c + r2 * r2 - r1 * r1) / (2 * c * r2));
    const double area = r1 * r1 * (a1 - std::sin(2 * a1) / 2) +
                        r2 * r2 * (a2 - std::sin(2 * a2) / 2);
    return area / (eph::PI * r1 * r1);
}

/* Geodetic latitude / east longitude of the point where the shadow axis
 * meets the Earth at Besselian state b; false if it misses. */
bool axis_point(const Bessel& b, double& lat, double& lon) {
    const double y1 = b.y / b.rho1;
    const double q = 1.0 - b.x * b.x - y1 * y1;
    if (q < 0.0) return false;
    const double z1 = std::sqrt(q);
    const double phi1 = std::asin(y1 * std::cos(b.d1) + z1 * std::sin(b.d1));
    lat = std::atan(std::tan(phi1) / std::sqrt(1.0 - kE2));
    const double H = std::atan2(b.x, z1 * std::cos(b.d1) - y1 * std::sin(b.d1));
    lon = eph::normalize(H - b.mu + eph::PI) - eph::PI;
    return true;
}

/* Local circumstances of a solar eclipse at time t: the distance of the
 * observer from the axis and the shadow radii there (Earth radii), and
 * the Sun's true altitude, azimuth, and apparent semidiameter (radians). */
struct LocalState {
    double delta, L1, L2, altitude, azimuth, sun_sd;
};

/* Fraction of the Sun's diameter covered; inside the umbra or antumbra
 * the ratio of the apparent diameters, Moon / Sun. */
double local_magnitude(const LocalState& s) {
    if (s.delta <= std::fabs(s.L2)) return (s.L1 - s.L2) / (s.L1 + s.L2);
    return std::fmax(0.0, (s.L1 - s.delta) / (s.L1 + s.L2));
}

bool local_state(const Track* tr, double t, const eph_observer& o, LocalState& s) {
    Bessel b;
    if (!bessel(tr, t, b)) return false;
    const double sp = std::sin(o.latitude), cp = std::cos(o.latitude);
    const double h = o.elevation / 1000.0 / kEarthRadiusKm;
    const double C = 1.0 / std::sqrt(1.0 - kE2 * sp * sp);
    const double rs = (C * (1.0 - kE2) + h) * sp;
    const double rc = (C + h) * cp;
    const double H = b.mu + o.longitude;
    const double sd = std::sin(b.d), cd = std::cos(b.d);
    const double sH = std::sin(H), cH = std::cos(H);
    const double xi = rc * sH;
    const double eta = rs * cd - rc * cH * sd;
    const double zeta = rs * sd + rc * cH * cd;
    const double dx = b.x - xi, dy = b.y - eta;
    s.delta = std::hypot(dx, dy);
    s.L1 = b.l1 - zeta * b.tan1;
    s.L2 = b.l2 - zeta * b.tan2;
    /* Topocentric altitude & azimuth of the Sun: in the (i, j, u) basis the
     * observer-to-Sun vector is (b.x - xi, b.y - eta, b.gl + b.z - zeta). */
    const double inv_sz = 1.0 / (b.gl + b.z - zeta);
    const double zx = cp * sH;
    const double zy = sp * cd - cp * cH * sd;
    const double zu = sp * sd + cp * cH * cd;
    const double sin_alt = zu + (zx * dx + zy * dy) * inv_sz;
    s.altitude = std::asin(std::fmax(-1.0, std::fmin(1.0, sin_alt)));
    const double east = -cd * sH + (cH * dx + sd * sH * dy) * inv_sz;
    const double north = sd * cp - cd * sp * cH +
                         (-sp * sH * dx + (cp * cd + sp * sd * cH) * dy) * inv_sz;
    double az = std::atan2(east, north);
    if (az < 0.0) az += eph::TWO_PI;
    s.azimuth = az;
    s.sun_sd = b.sun_sd;
    return true;
}

/* Unified horizon visibility margin (radians): >= 0 when the Sun's refracted
 * upper limb is above the horizon (refraction evaluated at the limb altitude,
 * matching standard upper-limb sunrise/sunset). */
double horizon_margin(const LocalState& s) {
    const double limb = s.altitude + s.sun_sd;
    return limb + eph_refraction(limb, 0.0, 10.0);
}

/* Core shadow diameter (km) at the point where the shadow axis meets Earth. */
double core_width_km(const Bessel& b, double lat, double lon) {
    const eph_observer o = {lon, lat, 0.0};
    double xi, eta, zeta;
    observer_frame(b, o, xi, eta, zeta);
    const double L2 = b.l2 - zeta * b.tan2;
    return 2.0 * std::fabs(L2) * kEarthRadiusKm;
}

/* ---- lunar ------------------------------------------------------------- */

struct Shadow {
    double sep;        /* Moon centre from the shadow axis (radians) */
    double penumbra;   /* penumbral radius (radians)                 */
    double umbra;      /* umbral radius                              */
    double moon;       /* Moon's angular radius                      */
    double parallax;   /* Moon's equatorial horizontal parallax      */
    double north;      /* sign: Moon north (+1) or south of the axis */
};

bool shadow(const Track* tr, double jd_tt, Shadow& s) {
    eph::Vec3 vs, vm;
    if (!vectors(tr, jd_tt, vs, vm)) return false;
    const double dm = eph::length(vm), ds = eph::length(vs); /* Earth radii */
    const eph::Vec3 um = {vm.x / dm, vm.y / dm, vm.z / dm};
    const eph::Vec3 us = {vs.x / ds, vs.y / ds, vs.z / ds};
    s.sep = std::acos(std::fmax(-1.0, std::fmin(1.0, -dot(um, us))));
    s.parallax = std::asin(1.0 / dm);
    const double pi_s = std::asin(1.0 / ds);
    const double rs = std::asin(kSunRadiusKm / kEarthRadiusKm / ds);
    s.moon = std::asin(kMoonK / dm);
    /* Danjon: the Earth's radius enlarged by 1/85 for the atmosphere;
     * the shadow is also flattened like the Earth (at the Moon's
     * latitude, ~ the mean radius). */
    const double pm = s.parallax * (1.0 + 1.0 / 85.0) * (1.0 - kFlattening / 2.0);
    s.umbra = pm + pi_s - rs;
    s.penumbra = pm + pi_s + rs;
    /* North of the axis: the Moon's ecliptic latitude above the
     * antisolar point's (ecliptic pole of date, to a few arcseconds). */
    const double e = 23.4393 * eph::DEG;
    s.north = (um.y + us.y) * -std::sin(e) + (um.z + us.z) * std::cos(e) >= 0.0 ? 1.0 : -1.0;
    return true;
}

/* The next/previous solar eclipse after jd; `tr` keeps the Sun and Moon
 * around it for the local circumstances. */
bool solar_next(double jd_tt, int direction, eph_solar_eclipse* out, Track& tr) {
    double k = first_lunation(jd_tt, direction, false);
    for (int n = 0; n < 2500; ++n, k += direction) { /* ~200 years */
        Estimate est = estimate(k, false);
        if (!maybe_possible(est, k, false)) continue;
        if (!syzygy(est, false)) return false;
        if (!possible(est, false)) continue;
        const double jde = est.jde;
        if (!make_track(jde - kHalfWindow, jde + kHalfWindow, tr)) return false;
        const Track* t = &tr;
        /* Greatest eclipse: the axis nearest the Earth's centre (as NASA's
         * canon). */
        auto g = [&](double x, double& v) {
            Bessel b;
            if (!bessel(t, x, b)) return false;
            v = std::hypot(b.x, b.y);
            return true;
        };
        double tmax, gmin;
        if (!minimum(g, jde - 0.2, jde + 0.2, tmax, gmin)) return false;
        if ((direction > 0 && tmax <= jd_tt) || (direction < 0 && tmax >= jd_tt))
            continue;
        Bessel b;
        bessel(t, tmax, b);
        const double dmin = outline_distance(b);
        if (dmin > touch_radius(b.l1, b.tan1)) continue; /* the penumbra misses */

        out->maximum = tmax;
        out->gamma = (b.y >= 0 ? 1.0 : -1.0) * std::hypot(b.x, b.y);
        out->saros = saros(k, false);
        out->saros_member = saros_member(k, out->saros, false);
        /* Contacts: the penumbra (partial), the umbra or antumbra
         * (central) and the axis (center line) touch the Earth. */
        auto contact = [&](int which) {
            return [&, which](double x, double& v) {
                Bessel e;
                if (!bessel(t, x, e)) return false;
                const double r = which == 0   ? touch_radius(e.l1, e.tan1)
                                 : which == 1 ? touch_radius(std::fabs(e.l2), e.tan2)
                                              : 0.0;
                v = outline_distance(e) - r;
                return true;
            };
        };
        double c;
        out->partial_begin = root(contact(0), tmax - 0.3, tmax, c) ? c : 0.0;
        out->partial_end = root(contact(0), tmax, tmax + 0.3, c) ? c : 0.0;
        const bool central = dmin < 0.0;
        const bool umbral = dmin < touch_radius(std::fabs(b.l2), b.tan2);
        out->central_begin = out->central_end = 0.0;
        out->center_line_begin = out->center_line_end = 0.0;
        if (umbral) {
            if (root(contact(1), tmax - 0.3, tmax, c)) out->central_begin = c;
            if (root(contact(1), tmax, tmax + 0.3, c)) out->central_end = c;
        }
        if (central) {
            if (root(contact(2), tmax - 0.3, tmax, c)) out->center_line_begin = c;
            if (root(contact(2), tmax, tmax + 0.3, c)) out->center_line_end = c;
        }

        /* Where greatest eclipse is seen: the axis point, or for a
         * non-central eclipse the point of the limb nearest the axis. */
        double lat, lon;
        if (!axis_point(b, lat, lon)) {
            double p;
            outline_distance(b, &p);
            Bessel e = b;
            e.x = std::cos(p) * (1.0 - 1e-9);
            e.y = b.rho1 * std::sin(p) * (1.0 - 1e-9);
            axis_point(e, lat, lon);
        }
        const eph_observer place = {lon, lat, 0.0};
        LocalState ls;
        local_state(t, tmax, place, ls);

        /* Type: the umbral radius L2 < 0 there means total; hybrid when its
         * sign differs at the ends of the central line, where zeta = 0. */
        out->type = EPH_ECLIPSE_PARTIAL;
        if (umbral) {
            const double L2 = central ? ls.L2 : b.l2;
            out->type = L2 < 0.0 ? EPH_ECLIPSE_TOTAL : EPH_ECLIPSE_ANNULAR;
            if (central && out->center_line_begin > 0 && out->center_line_end > 0) {
                Bessel e1, e2;
                bessel(t, out->center_line_begin, e1);
                bessel(t, out->center_line_end, e2);
                if ((e1.l2 < 0) != (L2 < 0) || (e2.l2 < 0) != (L2 < 0))
                    out->type = EPH_ECLIPSE_HYBRID;
            }
            if (!central) out->type |= EPH_ECLIPSE_NONCENTRAL;
        }
        out->latitude = lat;
        out->longitude = lon;
        /* NASA's convention: for a non-central eclipse, the fraction of
         * the diameter covered even inside the umbra or antumbra. */
        out->magnitude = central ? local_magnitude(ls)
                                 : (ls.L1 - ls.delta) / (ls.L1 + ls.L2);
        out->core_diameter_km = central ? (2.0 * std::fabs(ls.L2) * kEarthRadiusKm)
                                        : 0.0;
        return true;
    }
    return false;
}

void local_eclipse_state(const LocalState& s, eph_local_eclipse_state* out) {
    out->magnitude = local_magnitude(s);
    /* Disc radii in the plane: L1 = Sun + Moon, L2 = Sun - Moon. */
    const double rs = (s.L1 + s.L2) / 2, rm = (s.L1 - s.L2) / 2;
    out->obscuration = obscuration(rs, rm, s.delta);
    out->altitude = s.altitude;
    out->azimuth = s.azimuth;
    out->type = s.delta >= s.L1 ? 0
                : s.delta < std::fabs(s.L2)
                    ? (s.L2 < 0 ? EPH_ECLIPSE_TOTAL : EPH_ECLIPSE_ANNULAR)
                    : EPH_ECLIPSE_PARTIAL;
}

double tt_to_ut_if(double t) {
    return t > 0.0 ? eph_tt_to_ut(t) : 0.0;
}

/* ---- occultations ------------------------------------------------------- */

/* The bodies the Moon can hide; the Sun has the eclipse functions. */
bool occultation_source(int body, int star, Source& src) {
    src.k1 = src.k2 = kMoonLimbK;
    src.radius = 0.0;
    if (star >= 0) {
        src.star = star;
        return star < eph_star_count();
    }
    src.body = body;
    return eph::is_minor(body) ||
           (body >= 0 && body <= EPH_CHIRON && body != EPH_EARTH && body != EPH_SUN && body != EPH_MOON);
}

bool ecliptic_place(const Source& src, double jd_tt, double& lon, double& lat) {
    if (src.star >= 0) {
        eph_position p;
        if (eph_star_position_apparent_tt(src.star, jd_tt, &p) != 0) return false;
        lon = p.longitude;
        lat = p.latitude;
        return true;
    }
    double dist;
    return eph::position_apparent_nospeed_tt(src.body, jd_tt, lon, lat, dist);
}

/* Steps through the Moon's conjunctions in longitude with the source. */
struct Conjunctions {
    double t;
    int direction;
    bool first = true;

    /* The next one where the Moon passes near enough to hide the source from
     * some place, with `tr` around it: 0, 1 past `limit`, -1 without data. */
    int next(double limit, Track& tr) {
        for (;;) {
            if (!first) t += direction * 20.0; /* they are 27-30 days apart */
            double lm, bm, dist, ls, bs;
            for (int i = 0; i < 12; ++i) {
                if (!eph::position_apparent_nospeed_tt(EPH_MOON, t, lm, bm, dist) ||
                    !ecliptic_place(tr.src, t, ls, bs))
                    return -1;
                double d = eph::normalize(ls - lm);        /* the Moon's way to go, forwards */
                if (i == 0) {
                    if (direction < 0) d -= eph::TWO_PI;
                } else if (d > eph::PI) {
                    d -= eph::TWO_PI;
                }
                const double step = d / 0.23;              /* its mean motion, radians/day */
                t += step;
                if (std::fabs(step) < 1e-4) break;
            }
            first = false;
            if ((t - limit) * direction > 0.5) return 1;
            /* The horizontal parallax and the radii add up to 1.33 degrees. */
            if (std::fabs(bm - bs) > 1.6 * eph::DEG) {
                /* A star this far from the ecliptic is never reached. */
                if (tr.src.star >= 0 && std::fabs(bs) > 7.0 * eph::DEG) return 1;
                continue;
            }
            if (tr.src.star < 0) {
                eph_phenomena p;
                double lon, lat, d_au;
                if (eph_phenomena_tt(tr.src.body, t, &p) != 0 ||
                    !eph::position_apparent_nospeed_tt(tr.src.body, t, lon, lat, d_au))
                    return -1;
                tr.src.radius = std::sin(p.diameter / 2) * d_au * eph::AU_KM / kEarthRadiusKm;
            }
            return make_track(t - kHalfWindow, t + kHalfWindow, tr) ? 0 : -1;
        }
    }
};

int occultation_next(int body, int star, double jd_ut, int direction, double max_days,
                     eph_occultation* out) {
    if (!std::isfinite(jd_ut) || !out || (direction != 1 && direction != -1) || !(max_days > 0.0)) return -1;
    std::memset(out, 0, sizeof *out); /* reserved fields stay zero */
    Track tr;
    if (!occultation_source(body, star, tr.src)) return -1;
    const Track* t = &tr;
    const double jd_tt = eph_ut_to_tt(jd_ut), limit = jd_tt + direction * max_days;
    Conjunctions conj{jd_tt - direction * 0.5, direction};
    for (;;) {
        const int rc = conj.next(limit, tr);
        if (rc != 0) return rc;
        auto g = [&](double x, double& v) {
            Bessel b;
            if (!bessel(t, x, b)) return false;
            v = std::hypot(b.x, b.y);
            return true;
        };
        double tmax, gmin;
        if (!minimum(g, conj.t - 0.25, conj.t + 0.25, tmax, gmin)) return -1;
        if ((tmax - jd_tt) * direction <= 0.0) continue;
        if ((tmax - limit) * direction > 0.0) return 1;
        Bessel b;
        bessel(t, tmax, b);
        if (outline_distance(b) > touch_radius(b.l1, b.tan1)) continue;
        auto touch = [&](double x, double& v) {
            Bessel e;
            if (!bessel(t, x, e)) return false;
            v = outline_distance(e) - touch_radius(e.l1, e.tan1);
            return true;
        };
        double c;
        out->maximum = eph_tt_to_ut(tmax);
        out->begin = root(touch, tmax - 0.24, tmax, c) ? eph_tt_to_ut(c) : 0.0;
        out->end = root(touch, tmax, tmax + 0.24, c) ? eph_tt_to_ut(c) : 0.0;
        out->gamma = (b.y >= 0 ? 1.0 : -1.0) * gmin;
        if (!axis_point(b, out->latitude, out->longitude)) {
            double p;
            outline_distance(b, &p);
            b.x = std::cos(p) * (1.0 - 1e-9);
            b.y = b.rho1 * std::sin(p) * (1.0 - 1e-9);
            axis_point(b, out->latitude, out->longitude);
        }
        return 0;
    }
}

int occultation_local(int body, int star, double jd_ut, const eph_observer* observer, int direction,
                      double max_days, int flags, eph_local_occultation* out) {
    if (!std::isfinite(jd_ut) || !out || !observer || (direction != 1 && direction != -1) || !(max_days > 0.0)) return -1;
    std::memset(out, 0, sizeof *out); /* reserved fields stay zero */
    Track tr;
    if (!occultation_source(body, star, tr.src)) return -1;
    const Track* t = &tr;
    const eph_observer& o = *observer;
    const double jd_tt = eph_ut_to_tt(jd_ut), limit = jd_tt + direction * max_days;
    Conjunctions conj{jd_tt - direction * 0.5, direction};
    for (;;) {
        const int rc = conj.next(limit, tr);
        if (rc != 0) return rc;
        auto outer = [&](double x, double& v) {
            LocalState s;
            if (!local_state(t, x, o, s)) return false;
            v = s.delta - s.L1;
            return true;
        };
        auto inner = [&](double x, double& v) {
            LocalState s;
            if (!local_state(t, x, o, s)) return false;
            v = s.delta - std::fabs(s.L2);
            return true;
        };
        double tmax, vmin;
        if (!minimum(outer, conj.t - 0.3, conj.t + 0.3, tmax, vmin)) return -1;
        if (vmin >= 0.0) continue;
        if ((tmax - jd_tt) * direction <= 0.0) continue;
        if ((tmax - limit) * direction > 0.0) return 1;
        double c1, c2 = 0.0, c3 = 0.0, c4;
        if (!root(outer, tmax - 0.15, tmax, c1) || !root(outer, tmax, tmax + 0.15, c4)) return -1;
        LocalState s, s1, s4;
        if (!local_state(t, tmax, o, s) || !local_state(t, c1, o, s1) || !local_state(t, c4, o, s4))
            return -1;
        const bool up1 = horizon_margin(s1) >= 0.0, up4 = horizon_margin(s4) >= 0.0;
        if (!up1 && !up4 && horizon_margin(s) < 0.0 && !(flags & EPH_ECLIPSE_INCLUDE_BELOW_HORIZON))
            continue;
        const bool total = star >= 0 || (s.L2 < 0.0 && s.delta < -s.L2);
        if (star >= 0) {
            c2 = c1;
            c3 = c4;
        } else if (total) {
            if (!root(inner, c1, tmax, c2) || !root(inner, tmax, c4, c3)) return -1;
        }
        out->type = total ? EPH_ECLIPSE_TOTAL : EPH_ECLIPSE_PARTIAL;
        out->maximum = eph_tt_to_ut(tmax);
        out->first_contact = eph_tt_to_ut(c1);
        out->second_contact = tt_to_ut_if(c2);
        out->third_contact = tt_to_ut_if(c3);
        out->fourth_contact = eph_tt_to_ut(c4);
        /* L1 + L2 is the body's diameter there. */
        out->magnitude = total ? 1.0 : (s.L1 - s.delta) / (s.L1 + s.L2);
        out->altitude = s.altitude;
        out->azimuth = s.azimuth;
        eph_horizontal sun;
        if (eph_horizontal_ut(EPH_SUN, out->maximum, observer, 0.0, 10.0, &sun) != 0) return -1;
        out->sun_altitude = sun.altitude;
        out->begin_visible = up1;
        out->end_visible = up4;
        return 0;
    }
}

}  // namespace

extern "C" {

int eph_solar_eclipse_next(double jd_tt, int direction, eph_solar_eclipse* out) {
    if (!out || (direction != 1 && direction != -1)) return -1;
    std::memset(out, 0, sizeof *out); /* reserved fields stay zero */
    Track tr;
    return solar_next(jd_tt, direction, out, tr) ? 0 : -1;
}

int eph_solar_eclipse_where(double jd_tt, double* latitude, double* longitude,
                               double* width_km) {
    Bessel b;
    if (!bessel(nullptr, jd_tt, b)) return -1;
    double lat, lon;
    if (!axis_point(b, lat, lon)) return 1; /* the axis misses the Earth */
    if (latitude) *latitude = lat;
    if (longitude) *longitude = lon;
    if (width_km) *width_km = core_width_km(b, lat, lon);
    return 0;
}

int eph_solar_eclipse_how(double jd_tt, const eph_observer* observer,
                          eph_local_eclipse_state* out) {
    if (!observer || !out) return -1;
    std::memset(out, 0, sizeof *out); /* reserved fields stay zero */
    LocalState s;
    if (!local_state(nullptr, jd_tt, *observer, s)) return -1;
    local_eclipse_state(s, out);
    return 0;
}

int eph_solar_eclipse_local(double jd_tt, const eph_observer* observer,
                               int direction, int flags,
                               eph_local_solar_eclipse* out) {
    if (!observer || !out || (direction != 1 && direction != -1)) return -1;
    std::memset(out, 0, sizeof *out); /* reserved fields stay zero */
    const bool include_below = (flags & EPH_ECLIPSE_INCLUDE_BELOW_HORIZON) != 0;
    double t = jd_tt;
    Track tr;
    const Track* trp = &tr;
    for (int n = 0; n < 200; ++n) { /* global eclipses: ~85 years */
        eph_solar_eclipse g;
        if (!solar_next(t, direction, &g, tr)) return -1;
        t = g.maximum;
        const eph_observer& o = *observer;
        auto dist = [&](double x, double& v) {
            LocalState s;
            if (!local_state(trp, x, o, s)) return false;
            v = s.delta - s.L1;
            return true;
        };
        double tmax, vmin;
        if (!minimum(dist, g.maximum - 0.2, g.maximum + 0.2, tmax, vmin)) return -1;
        if (vmin >= 0.0) continue; /* not seen from here */
        LocalState s;
        local_state(trp, tmax, o, s);
        const double max_hm = horizon_margin(s);

        double c;
        const double c1 = root(dist, tmax - 0.25, tmax, c) ? c : 0.0;
        const double c4 = root(dist, tmax, tmax + 0.25, c) ? c : 0.0;

        /* Scan [c1, c4] for sunrise / sunset using the unified horizon rule. */
        double sunrise = 0.0, sunset = 0.0;
        bool any_vis = (max_hm >= 0.0);
        if (c1 > 0.0 && c4 > c1) {
            auto hm_fn = [&](double x, double& v) {
                LocalState z;
                if (!local_state(trp, x, o, z)) return false;
                v = horizon_margin(z);
                return true;
            };
            const int nsteps = 24;
            double ta = c1, ha = 0.0;
            if (!hm_fn(ta, ha)) return -1;
            if (ha >= 0.0) any_vis = true;
            for (int i = 1; i <= nsteps; ++i) {
                const double tb = c1 + (c4 - c1) * ((double)i / nsteps);
                double hb = 0.0;
                if (!hm_fn(tb, hb)) return -1;
                if (hb >= 0.0) any_vis = true;
                if (ha < 0.0 && hb >= 0.0 && sunrise == 0.0) {
                    if (root(hm_fn, ta, tb, c)) sunrise = c;
                    any_vis = true;
                } else if (ha >= 0.0 && hb < 0.0 && sunset == 0.0) {
                    if (root(hm_fn, ta, tb, c)) sunset = c;
                    any_vis = true;
                }
                ta = tb;
                ha = hb;
            }
        }

        if (!include_below && !any_vis) continue;

        auto inner = [&](double x, double& v) {
            LocalState z;
            if (!local_state(trp, x, o, z)) return false;
            v = z.delta - std::fabs(z.L2);
            return true;
        };
        double c2 = 0.0, c3 = 0.0;
        if (s.delta < std::fabs(s.L2)) {
            c2 = root(inner, tmax - 0.05, tmax, c) ? c : 0.0;
            c3 = root(inner, tmax, tmax + 0.05, c) ? c : 0.0;
        }
        eph_local_eclipse_state st;
        local_eclipse_state(s, &st);
        int type = st.type;
        /* If central phase occurs wholly below the horizon (while partial is
         * visible), do not report a visible totality/annularity duration. */
        if (c2 > 0.0 && c3 > 0.0 && !include_below) {
            LocalState s2, s3;
            local_state(trp, c2, o, s2);
            local_state(trp, c3, o, s3);
            if (max_hm < 0.0 && horizon_margin(s2) < 0.0 &&
                horizon_margin(s3) < 0.0) {
                c2 = c3 = 0.0;
                type = EPH_ECLIPSE_PARTIAL;
            }
        }
        out->type = type;
        out->maximum = tmax;
        out->first_contact = c1;
        out->second_contact = c2;
        out->third_contact = c3;
        out->fourth_contact = c4;
        out->magnitude = st.magnitude;
        out->obscuration = st.obscuration;
        out->altitude = st.altitude;
        out->azimuth = st.azimuth;
        out->saros = g.saros;
        out->saros_member = g.saros_member;
        out->sunrise = sunrise;
        out->sunset = sunset;
        out->partial_visible = any_vis ? 1 : 0;
        out->max_visible = (max_hm >= 0.0) ? 1 : 0;
        return 0;
    }
    return -1;
}

int eph_lunar_eclipse_next(double jd_tt, int direction, eph_lunar_eclipse* out) {
    if (!out || (direction != 1 && direction != -1)) return -1;
    std::memset(out, 0, sizeof *out); /* reserved fields stay zero */
    double k = first_lunation(jd_tt, direction, true);
    Track tr;
    const Track* t = &tr;
    for (int n = 0; n < 2500; ++n, k += direction) {
        Estimate est = estimate(k, true);
        if (!maybe_possible(est, k, true)) continue;
        if (!syzygy(est, true)) return -1;
        if (!possible(est, true)) continue;
        const double jde = est.jde;
        if (!make_track(jde - kHalfWindow, jde + kHalfWindow, tr)) return -1;
        auto sep = [&](double x, double& v) {
            Shadow s;
            if (!shadow(t, x, s)) return false;
            v = s.sep;
            return true;
        };
        double tmax, dmin;
        if (!minimum(sep, jde - 0.2, jde + 0.2, tmax, dmin)) return -1;
        if ((direction > 0 && tmax <= jd_tt) || (direction < 0 && tmax >= jd_tt))
            continue;
        Shadow s;
        shadow(t, tmax, s);
        if (dmin >= s.penumbra + s.moon) continue;

        out->maximum = tmax;
        out->saros = saros(k, true);
        out->saros_member = saros_member(k, out->saros, true);
        out->gamma = s.north * dmin / s.parallax;
        out->umbral_magnitude = (s.umbra + s.moon - dmin) / (2 * s.moon);
        out->penumbral_magnitude = (s.penumbra + s.moon - dmin) / (2 * s.moon);
        out->type = out->umbral_magnitude >= 1.0   ? EPH_ECLIPSE_TOTAL
                    : out->umbral_magnitude > 0.0 ? EPH_ECLIPSE_PARTIAL
                                                  : EPH_ECLIPSE_PENUMBRAL;
        auto contact = [&](int which) {
            return [&, which](double x, double& v) {
                Shadow z;
                if (!shadow(t, x, z)) return false;
                const double r = which == 0   ? z.penumbra + z.moon
                                 : which == 1 ? z.umbra + z.moon
                                              : z.umbra - z.moon;
                v = z.sep - r;
                return true;
            };
        };
        double c;
        double* begin[3] = {&out->penumbral_begin, &out->partial_begin, &out->total_begin};
        double* end[3] = {&out->penumbral_end, &out->partial_end, &out->total_end};
        for (int i = 0; i < 3; ++i) {
            *begin[i] = root(contact(i), tmax - 0.3, tmax, c) ? c : 0.0;
            *end[i] = root(contact(i), tmax, tmax + 0.3, c) ? c : 0.0;
        }
        return 0;
    }
    return -1;
}

int eph_solar_eclipse_next_ut(double jd_ut, int direction, eph_solar_eclipse* out) {
    if (eph_solar_eclipse_next(eph_ut_to_tt(jd_ut), direction, out) != 0)
        return -1;
    out->maximum = tt_to_ut_if(out->maximum);
    out->partial_begin = tt_to_ut_if(out->partial_begin);
    out->partial_end = tt_to_ut_if(out->partial_end);
    out->central_begin = tt_to_ut_if(out->central_begin);
    out->central_end = tt_to_ut_if(out->central_end);
    out->center_line_begin = tt_to_ut_if(out->center_line_begin);
    out->center_line_end = tt_to_ut_if(out->center_line_end);
    return 0;
}

int eph_solar_eclipse_where_ut(double jd_ut, double* latitude, double* longitude,
                               double* width_km) {
    return eph_solar_eclipse_where(eph_ut_to_tt(jd_ut),
                                      latitude, longitude, width_km);
}

int eph_solar_eclipse_how_ut(double jd_ut, const eph_observer* observer,
                             eph_local_eclipse_state* out) {
    return eph_solar_eclipse_how(eph_ut_to_tt(jd_ut), observer, out);
}

int eph_solar_eclipse_local_ut(double jd_ut, const eph_observer* observer,
                               int direction, int flags,
                               eph_local_solar_eclipse* out) {
    if (eph_solar_eclipse_local(eph_ut_to_tt(jd_ut),
                                   observer, direction, flags, out) != 0)
        return -1;
    out->maximum = tt_to_ut_if(out->maximum);
    out->first_contact = tt_to_ut_if(out->first_contact);
    out->second_contact = tt_to_ut_if(out->second_contact);
    out->third_contact = tt_to_ut_if(out->third_contact);
    out->fourth_contact = tt_to_ut_if(out->fourth_contact);
    out->sunrise = tt_to_ut_if(out->sunrise);
    out->sunset = tt_to_ut_if(out->sunset);
    return 0;
}

int eph_lunar_eclipse_next_ut(double jd_ut, int direction, eph_lunar_eclipse* out) {
    if (eph_lunar_eclipse_next(eph_ut_to_tt(jd_ut), direction, out) != 0)
        return -1;
    out->maximum = tt_to_ut_if(out->maximum);
    out->penumbral_begin = tt_to_ut_if(out->penumbral_begin);
    out->penumbral_end = tt_to_ut_if(out->penumbral_end);
    out->partial_begin = tt_to_ut_if(out->partial_begin);
    out->partial_end = tt_to_ut_if(out->partial_end);
    out->total_begin = tt_to_ut_if(out->total_begin);
    out->total_end = tt_to_ut_if(out->total_end);
    return 0;
}

int eph_occultation_next_ut(int body, double jd_ut, int direction, double max_days,
                            eph_occultation* out) {
    return occultation_next(body, -1, jd_ut, direction, max_days, out);
}

int eph_star_occultation_next_ut(int star_index, double jd_ut, int direction, double max_days,
                                 eph_occultation* out) {
    return star_index < 0 ? -1 : occultation_next(-1, star_index, jd_ut, direction, max_days, out);
}

int eph_occultation_local_ut(int body, double jd_ut, const eph_observer* observer, int direction,
                             double max_days, int flags, eph_local_occultation* out) {
    return occultation_local(body, -1, jd_ut, observer, direction, max_days, flags, out);
}

int eph_star_occultation_local_ut(int star_index, double jd_ut, const eph_observer* observer,
                                  int direction, double max_days, int flags,
                                  eph_local_occultation* out) {
    return star_index < 0 ? -1
                          : occultation_local(-1, star_index, jd_ut, observer, direction, max_days,
                                              flags, out);
}

}  // extern "C"

#else /* EPHEMERIS_NO_ECLIPSES */

extern "C" {

int eph_solar_eclipse_next(double, int, eph_solar_eclipse*) { return -1; }
int eph_solar_eclipse_where(double, double*, double*, double*) { return -1; }
int eph_solar_eclipse_how(double, const eph_observer*, eph_local_eclipse_state*) {
    return -1;
}
int eph_solar_eclipse_local(double, const eph_observer*, int, int,
                               eph_local_solar_eclipse*) {
    return -1;
}
int eph_lunar_eclipse_next(double, int, eph_lunar_eclipse*) { return -1; }
int eph_solar_eclipse_next_ut(double, int, eph_solar_eclipse*) { return -1; }
int eph_solar_eclipse_where_ut(double, double*, double*, double*) { return -1; }
int eph_solar_eclipse_how_ut(double, const eph_observer*, eph_local_eclipse_state*) {
    return -1;
}
int eph_solar_eclipse_local_ut(double, const eph_observer*, int, int,
                               eph_local_solar_eclipse*) {
    return -1;
}
int eph_lunar_eclipse_next_ut(double, int, eph_lunar_eclipse*) { return -1; }
int eph_occultation_next_ut(int, double, int, double, eph_occultation*) { return -1; }
int eph_star_occultation_next_ut(int, double, int, double, eph_occultation*) { return -1; }
int eph_occultation_local_ut(int, double, const eph_observer*, int, double, int,
                             eph_local_occultation*) {
    return -1;
}
int eph_star_occultation_local_ut(int, double, const eph_observer*, int, double, int,
                                  eph_local_occultation*) {
    return -1;
}

}  // extern "C"

#endif /* EPHEMERIS_NO_ECLIPSES */
