#include "internal.h"

#include <cstring>

#include "../include/ephemeris/ephemeris.h"
#include "data.h"

/* Fixed stars from the catalogue in a data file (data/eph-stars.bin, made
 * by tools/make_stars.py and pack_series): space motion from the J2000.0
 * epoch, annual parallax, light deflection by the Sun, aberration with the
 * Earth's barycentric velocity, precession and nutation.
 *
 * Built with EPHEMERIS_NO_STARS, the functions are stubs that report no
 * stars (the star-based ayanamsas then return NaN). */

#ifndef EPHEMERIS_NO_STARS

namespace eph {

namespace {

constexpr double kMasPerYearToRadPerDay = ARCSEC / 1000.0 / 365.25;
constexpr double kAuPerParsec = 206264.80624709636;

bool get_star(int index, StarRecord& out) {
    const Data& d = data();
    if (index < 0 || index >= d.nstars) return false;
    if (d.stars_compact) {
        const StarCompact& sc = d.stars_compact[index];
        out.ra = sc.ra_q * (TWO_PI / 4294967296.0);
        out.dec = sc.dec_q * ((PI * 0.5) / 2147483647.0);
        out.pm_ra = sc.pm_ra;
        out.pm_dec = sc.pm_dec;
        out.parallax = sc.parallax;
        out.rv = sc.rv;
        out.vmag = sc.vmag_milli * 0.001f;
        out.hip = sc.hip;
        out.name = sc.name;
        out.designation = sc.designation;
        return true;
    }
    if (d.stars) {
        out = d.stars[index];
        return true;
    }
    return false;
}

Vec3 add(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Vec3 scale(const Vec3& v, double k) { return {v.x * k, v.y * k, v.z * k}; }
double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec3 normalize_vec(const Vec3& v) {
    const double n = length(v);
    return (n > 0.0) ? Vec3{v.x / n, v.y / n, v.z / n} : v;
}

/* The Sun's velocity about the solar-system barycentre (AU/day, mean
 * ecliptic J2000) from Keplerian orbits of the four giant planets. */
Vec3 sun_barycentric_velocity(double jd) {
    struct Orbit {
        double a, e, i, l, w, o;
        double da, de, di, dl, dw, dO;
        double mass;
    };
    static const Orbit kOrbits[4] = {
        {5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983,
         100.47390909, -0.00011607, -0.00013253, -0.00183714, 3034.74612775,
         0.21252668, 0.20469106, 1.0 / 1047.348644},
        {9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831,
         113.66242448, -0.00125060, -0.00050991, 0.00193609, 1222.49362201,
         -0.41897216, -0.28867794, 1.0 / 3497.9018},
        {19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630,
         74.01692503, -0.00196176, -0.00004397, -0.00242939, 428.48202785,
         0.40805281, 0.04240589, 1.0 / 22902.944},
        {30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227,
         131.78422574, 0.00026291, 0.00005105, 0.00035372, 218.45945325,
         -0.32241464, -0.00508664, 1.0 / 19412.26},
    };
    const double k = 0.01720209895;
    const double T = (jd - J2000) / DAYS_PER_CENTURY;
    Vec3 v = {0.0, 0.0, 0.0};
    double total = 1.0;
    for (const Orbit& o : kOrbits) {
        const double a = o.a + o.da * T, e = o.e + o.de * T;
        const double inc = (o.i + o.di * T) * DEG;
        const double w = (o.w + o.dw * T) * DEG, node = (o.o + o.dO * T) * DEG;
        const double M = std::fmod((o.l + o.dl * T) * DEG - w, TWO_PI);
        double E = M;
        for (int n = 0; n < 6; ++n) E = M + e * std::sin(E);
        const double sE = std::sin(E), cE = std::cos(E);
        const double edot = k / (a * std::sqrt(a)) / (1.0 - e * cE);
        const double xd = -a * sE * edot;
        const double yd = a * std::sqrt(1.0 - e * e) * cE * edot;
        const double sw = std::sin(w - node), cw = std::cos(w - node);
        const double sn = std::sin(node), cn = std::cos(node);
        const double si = std::sin(inc), ci = std::cos(inc);
        v.x -= o.mass * ((cw * cn - sw * sn * ci) * xd - (sw * cn + cw * sn * ci) * yd);
        v.y -= o.mass * ((cw * sn + sw * cn * ci) * xd - (sw * sn - cw * cn * ci) * yd);
        v.z -= o.mass * (sw * si * xd + cw * si * yd);
        total += o.mass;
    }
    return {v.x / total, v.y / total, v.z / total};
}

/* ICRS (equatorial) -> mean ecliptic J2000 with the IAU-1980 obliquity. */
Vec3 icrs_to_ecliptic(const Vec3& v) {
    constexpr double c = 0.91748206206918181;
    constexpr double s = 0.39777715593191365;
    return {v.x, c * v.y + s * v.z, -s * v.y + c * v.z};
}

/* Cached per-date quantities shared across all stars at the same jd_tt. */
struct StarDateCache {
    double jd = -1.0;
    int generation = -1;
    State earth;
    Vec3 ev, ea; /* Earth barycentric velocity and acceleration (date frame) */
    Mat3 R, Rd;
    double dpsi, deps, dpsi_dot;
};
thread_local StarDateCache g_star_date;

bool star_date_context(double jd_tt, const StarDateCache*& out) {
    const int gen = data_generation();
    if (g_star_date.jd == jd_tt && g_star_date.generation == gen) {
        out = &g_star_date;
        return true;
    }
    State e;
    if (!earth_heliocentric_full_state(jd_tt, e)) return false;
    const Vec3 sv0 = sun_barycentric_velocity(jd_tt);
    const double h = 0.5;
    const Vec3 svm = sun_barycentric_velocity(jd_tt - h);
    const Vec3 svp = sun_barycentric_velocity(jd_tt + h);
    const State sv_j2000 = {sv0, scale(svp - svm, 0.5 / h), {0.0, 0.0, 0.0}};
    State sv_date;
    precess_j2000_to_date_state(jd_tt, sv_j2000, sv_date);
    g_star_date.jd = jd_tt;
    g_star_date.generation = gen;
    g_star_date.earth = e;
    g_star_date.ev = add(e.v, sv_date.p);
    g_star_date.ea = add(e.a, sv_date.v);
    frame_1976_to_2006_mats(jd_tt, g_star_date.R, g_star_date.Rd);
    nutation_with_rate(jd_tt, g_star_date.dpsi, g_star_date.deps,
                       g_star_date.dpsi_dot);
    out = &g_star_date;
    return true;
}

Vec3 deflect_star(const Vec3& p, const Vec3& q, const Vec3& e, double earth_sun_au) {
    const double denom = 1.0 + dot(q, e);
    if (denom < 1e-9) return p;
    constexpr double gm = 1.32712440018e20;
    constexpr double c = 2.99792458e8;
    constexpr double k2GMc2AU = 2.0 * gm / (c * c * 1.495978707e11);
    const double f = k2GMc2AU / (earth_sun_au * denom);
    const double pq = dot(p, q), ep = dot(e, p);
    return normalize_vec(Vec3{p.x + f * (pq * e.x - ep * q.x),
                              p.y + f * (pq * e.y - ep * q.y),
                              p.z + f * (pq * e.z - ep * q.z)});
}

Vec3 reduce_star_vec(bool apparent, const Vec3& g, const Vec3& e, const Vec3& ev) {
    Vec3 u = normalize_vec(g);
    if (apparent) {
        const double em = length(e);
        u = deflect_star(u, normalize_vec(add(e, g)), scale(e, 1.0 / em), em);
        u = normalize_vec(add(u, scale(ev, 1.0 / AU_PER_LIGHT_DAY)));
    }
    return u;
}

bool eval_star(const StarRecord& sr, double jd_tt, bool apparent,
               bool need_speeds, bool apply_nutation, eph_position* out) {
    if (!out) return false;
    const StarRecord* s = &sr;
    const StarDateCache* ctx = nullptr;
    if (!star_date_context(jd_tt, ctx)) return false;

    const double sa = std::sin(s->ra), ca = std::cos(s->ra);
    const double sd = std::sin(s->dec), cd = std::cos(s->dec);
    const Vec3 u = {cd * ca, cd * sa, sd};
    const Vec3 ea = {-sa, ca, 0.0}, ed = {-sd * ca, -sd * sa, cd};

    const bool far = !(s->parallax > 0.0f);
    const double t = jd_tt - J2000;
    const double ma_dot = s->pm_ra * kMasPerYearToRadPerDay;
    const double md_dot = s->pm_dec * kMasPerYearToRadPerDay;
    const double ma = ma_dot * t;
    const double md = md_dot * t;
    const double d = far ? 1.0 : kAuPerParsec * 1000.0 / s->parallax;
    const double rad_dot = far ? 0.0 : s->rv * 86400.0 / AU_KM;
    const double radial = rad_dot * t;

    const Vec3 p_icrs = {d * (u.x + ma * ea.x + md * ed.x) + radial * u.x,
                         d * (u.y + ma * ea.y + md * ed.y) + radial * u.y,
                         d * (u.z + ma * ea.z + md * ed.z) + radial * u.z};
    const Vec3 v_icrs = {d * (ma_dot * ea.x + md_dot * ed.x) + rad_dot * u.x,
                         d * (ma_dot * ea.y + md_dot * ed.y) + rad_dot * u.y,
                         d * (ma_dot * ea.z + md_dot * ed.z) + rad_dot * u.z};

    const State j2000 = {icrs_to_ecliptic(p_icrs), icrs_to_ecliptic(v_icrs),
                         {0.0, 0.0, 0.0}};
    State date;
    precess_j2000_to_date_state(jd_tt, j2000, date);

    const Vec3 g = far ? date.p : date.p - ctx->earth.p;
    const Vec3 gv = far ? date.v : date.v - ctx->earth.v;
    out->distance = far ? 0.0 : length(g);

    const Vec3 u0 = reduce_star_vec(apparent, g, ctx->earth.p, ctx->ev);
    const Vec3 v0 = mat_vec(ctx->R, u0);
    double r;
    cartesian_to_spherical(v0, out->longitude, out->latitude, r);
    if (apparent && apply_nutation)
        out->longitude = normalize(out->longitude + ctx->dpsi);

    if (!need_speeds) {
        out->longitude_speed = out->latitude_speed = out->distance_speed = 0.0;
        return true;
    }

    const double step = 1e-3;
    const Vec3 u1 = reduce_star_vec(apparent, g - scale(gv, step),
                                    ctx->earth.p - scale(ctx->earth.v, step),
                                    ctx->ev - scale(ctx->ea, step));
    const Vec3 u2 = reduce_star_vec(apparent, add(g, scale(gv, step)),
                                    add(ctx->earth.p, scale(ctx->earth.v, step)),
                                    add(ctx->ev, scale(ctx->ea, step)));
    const Vec3 ud = scale(u2 - u1, 0.5 / step);
    const Vec3 vd = add(mat_vec(ctx->R, ud), mat_vec(ctx->Rd, u0));
    const double rho2 = v0.x * v0.x + v0.y * v0.y;
    if (rho2 > 0.0) {
        out->longitude_speed = (v0.x * vd.y - v0.y * vd.x) / rho2;
        out->latitude_speed =
            (vd.z * rho2 - v0.z * (v0.x * vd.x + v0.y * vd.y)) /
            (r * r * std::sqrt(rho2));
    } else {
        out->longitude_speed = out->latitude_speed = 0.0;
    }
    if (apparent && apply_nutation) out->longitude_speed += ctx->dpsi_dot;
    out->distance_speed = far ? 0.0 : dot(normalize_vec(g), gv);
    return true;
}

inline unsigned char ascii_lower(unsigned char c) {
    return (c >= 'A' && c <= 'Z') ? (unsigned char)(c + ('a' - 'A')) : c;
}

/* Case-insensitive comparison, treating runs of spaces as one. */
bool same(const char* a, const char* b) {
    while (*a && *b) {
        if (*a == ' ' && *b == ' ') {
            while (*a == ' ') ++a;
            while (*b == ' ') ++b;
            continue;
        }
        if (ascii_lower((unsigned char)*a) != ascii_lower((unsigned char)*b))
            return false;
        ++a;
        ++b;
    }
    return *a == *b;
}

/* "alpha Tau" -> "alf Tau" (the catalogue's three-letter Greek forms). */
const char* bayer_abbreviation(const char* word, size_t len) {
    static const char* kGreek[][2] = {
        {"alpha", "alf"}, {"beta", "bet"},   {"gamma", "gam"},   {"delta", "del"},
        {"epsilon", "eps"}, {"zeta", "zet"}, {"eta", "eta"},     {"theta", "tet"},
        {"iota", "iot"},  {"kappa", "kap"},  {"lambda", "lam"},  {"mu", "mu"},
        {"nu", "nu"},     {"xi", "ksi"},     {"omicron", "omi"}, {"pi", "pi"},
        {"rho", "rho"},   {"sigma", "sig"},  {"tau", "tau"},     {"upsilon", "ups"},
        {"phi", "phi"},   {"chi", "chi"},    {"psi", "psi"},     {"omega", "ome"}};
    for (auto& g : kGreek)
        if (std::strlen(g[0]) == len) {
            size_t i = 0;
            while (i < len && ascii_lower((unsigned char)word[i]) == (unsigned char)g[0][i])
                ++i;
            if (i == len) return g[1];
        }
    return nullptr;
}

unsigned parse_uint(const char* s) {
    while (*s == ' ') ++s;
    unsigned v = 0;
    while (*s >= '0' && *s <= '9') {
        if (v > 100000000u) return 0;
        v = v * 10u + (unsigned)(*s - '0');
        ++s;
    }
    return v;
}

}  // namespace

double star_longitude_no_nutation(unsigned hip, double jd_tt) {
    const Data& d = data();
    if (!d.stars && !d.stars_compact) return std::nan("");
    StarRecord sr;
    int index = -1;
    for (int i = 0; i < d.nstars; ++i) {
        if (!get_star(i, sr)) break;
        if (hip ? (sr.hip == hip)
                : same("Galactic Center", d.star_strings + sr.name)) {
            index = i;
            break;
        }
    }
    eph_position p;
    if (index < 0 || !eval_star(sr, jd_tt, true, false, false, &p))
        return std::nan("");
    return p.longitude;
}

}  // namespace eph

using namespace eph;

extern "C" {

int eph_star_count(void) { return data().nstars; }

int eph_star_find(const char* name) {
    const Data& d = data();
    if (!name || (!d.stars && !d.stars_compact)) return -1;
    while (*name == ' ') ++name;
    /* "HIP 21421" */
    if ((name[0] == 'H' || name[0] == 'h') && (name[1] == 'I' || name[1] == 'i') &&
        (name[2] == 'P' || name[2] == 'p')) {
        const unsigned hip = parse_uint(name + 3);
        StarRecord sr;
        for (int i = 0; i < d.nstars; ++i)
            if (get_star(i, sr) && hip > 0 && sr.hip == hip) return i;
        return -1;
    }
    /* "alpha Tau" -> "alf Tau" */
    char alt[64] = "";
    const char* space = std::strchr(name, ' ');
    if (space) {
        const char* ab = bayer_abbreviation(name, (size_t)(space - name));
        if (ab && std::strlen(ab) + std::strlen(space) < sizeof alt) {
            std::strcpy(alt, ab);
            std::strcat(alt, space);
        }
    }
    StarRecord sr;
    for (int i = 0; i < d.nstars; ++i) {
        if (!get_star(i, sr)) break;
        const char* n = d.star_strings + sr.name;
        const char* des = d.star_strings + sr.designation;
        if (same(name, n) || (*des && (same(name, des) || (*alt && same(alt, des)))))
            return i;
    }
    return -1;
}

const char* eph_star_name(int index) {
    StarRecord sr;
    return get_star(index, sr) ? data().star_strings + sr.name : nullptr;
}

const char* eph_star_designation(int index) {
    StarRecord sr;
    return get_star(index, sr) ? data().star_strings + sr.designation : nullptr;
}

double eph_star_magnitude(int index) {
    StarRecord sr;
    return get_star(index, sr) ? sr.vmag : std::nan("");
}

int eph_star_position_tt(int index, double jd_tt, eph_position* out) {
    StarRecord sr;
    return (get_star(index, sr) && eval_star(sr, jd_tt, false, true, true, out)) ? 0 : -1;
}

int eph_star_position_apparent_tt(int index, double jd_tt, eph_position* out) {
    StarRecord sr;
    return (get_star(index, sr) && eval_star(sr, jd_tt, true, true, true, out)) ? 0 : -1;
}

int eph_star_position_apparent_ut(int index, double jd_ut, double year,
                                  eph_position* out) {
    return eph_star_position_apparent_tt(index, eph_ut_to_tt(jd_ut, year), out);
}

}  // extern "C"

#else /* EPHEMERIS_NO_STARS */

namespace eph {
double star_longitude_no_nutation(unsigned, double) { return std::nan(""); }
}  // namespace eph

extern "C" {

int eph_star_count(void) { return 0; }
int eph_star_find(const char*) { return -1; }
const char* eph_star_name(int) { return nullptr; }
const char* eph_star_designation(int) { return nullptr; }
double eph_star_magnitude(int) { return std::nan(""); }
int eph_star_position_tt(int, double, eph_position*) { return -1; }
int eph_star_position_apparent_tt(int, double, eph_position*) { return -1; }
int eph_star_position_apparent_ut(int, double, double, eph_position*) { return -1; }

}  // extern "C"

#endif /* EPHEMERIS_NO_STARS */
