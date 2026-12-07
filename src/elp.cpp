#include "internal.h"

#include "data.h"

namespace eph {

namespace {

struct CS {
    double c, s;
};

inline CS cs_mul(CS a, CS b) {
    return {a.c * b.c - a.s * b.s, a.s * b.c + a.c * b.s};
}

inline void cs_table(double angle, CS* tab, int max_k) {
    tab[0] = {1.0, 0.0};
    tab[1] = {std::cos(angle), std::sin(angle)};
    for (int k = 2; k <= max_k; ++k) tab[k] = cs_mul(tab[k - 1], tab[1]);
}

inline void cs_combine(CS& acc, const CS* tab, int m) {
    if (m == 0) return;
    const CS e = tab[m > 0 ? m : -m];
    const double es = (m > 0) ? e.s : -e.s;
    const double nc = acc.c * e.c - acc.s * es;
    const double ns = acc.s * e.c + acc.c * es;
    acc = {nc, ns};
}

/* ELP2000-85 -> J2000 inertial ecliptic rotation matrix at t (Julian centuries). */
Mat3 elp_rotation(double t) {
    const double t2 = t * t, t3 = t2 * t, t4 = t3 * t;
    constexpr double p1 = 0.10180391e-4, p2 = 0.47020439e-6,
                     p3 = -0.5417367e-9, p4 = -0.2507948e-11, p5 = 0.463486e-14;
    constexpr double q1 = -0.113469002e-3, q2 = 0.12372674e-6,
                     q3 = 0.1265417e-8, q4 = -0.1371808e-11, q5 = -0.320334e-14;
    double pw = (p1 + p2 * t + p3 * t2 + p4 * t3 + p5 * t4) * t;
    double qw = (q1 + q2 * t + q3 * t2 + q4 * t3 + q5 * t4) * t;
    const double ra = 2.0 * std::sqrt(1.0 - pw * pw - qw * qw);
    const double pwqw = 2.0 * pw * qw;
    const double pw2 = 1.0 - 2.0 * pw * pw;
    const double qw2 = 1.0 - 2.0 * qw * qw;
    pw *= ra;
    qw *= ra;
    return {{{pw2, pwqw, pw}, {pwqw, qw2, -qw}, {-pw, qw, pw2 + qw2 - 1.0}}};
}

/* Finish ELP coordinate transform from summed spherical series (r0, r1, r2)
 * to J2000 rectangular state (AU, AU/day, AU/day^2). */
void finalize_state(double t, const double r0[3], const double r1[3],
                    const double r2[3], State& out_au) {
    const double t2 = t * t, t3 = t2 * t, t4 = t3 * t;
    constexpr double rad = 648000.0 / PI;
    constexpr double inv_rad = 1.0 / rad;
    constexpr double a0 = 384747.9806448954;
    constexpr double ath = 384747.9806743165;
    constexpr double dist_scale = (a0 / ath) / AU_KM;
    constexpr double inv_c = 1.0 / DAYS_PER_CENTURY;
    constexpr double inv_c2 = inv_c * inv_c;

    constexpr double w10 = (218.0 + 18.0 / 60.0 + 59.95571 / 3600.0) * DEG;
    constexpr double w11 = 1732559343.73604 / rad;
    constexpr double w12 = -5.8883 / rad;
    constexpr double w13 = 0.6604e-2 / rad;
    constexpr double w14 = -0.3169e-4 / rad;

    const double lon = r0[0] * inv_rad + w10 + w11 * t + w12 * t2 + w13 * t3 + w14 * t4;
    const double lon1 = (r1[0] * inv_rad + w11 + 2.0 * w12 * t + 3.0 * w13 * t2 + 4.0 * w14 * t3) * inv_c;
    const double lon2 = (r2[0] * inv_rad + 2.0 * w12 + 6.0 * w13 * t + 12.0 * w14 * t2) * inv_c2;

    const double lat = r0[1] * inv_rad;
    const double lat1 = r1[1] * inv_rad * inv_c;
    const double lat2 = r2[1] * inv_rad * inv_c2;

    const double dist = r0[2] * dist_scale;
    const double dist1 = r1[2] * dist_scale * inv_c;
    const double dist2 = r2[2] * dist_scale * inv_c2;

    State local;
    spherical_to_state(lon, lon1, lon2, lat, lat1, lat2, dist, dist1, dist2, local);

    const double h = 1e-4;
    const Mat3 R = elp_rotation(t);
    const Mat3 Rm = elp_rotation(t - h);
    const Mat3 Rp = elp_rotation(t + h);
    Mat3 Rd, Rdd;
    const double dscale1 = (0.5 / h) * inv_c;
    const double dscale2 = (1.0 / (h * h)) * inv_c2;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            Rd.m[i][j] = (Rp.m[i][j] - Rm.m[i][j]) * dscale1;
            Rdd.m[i][j] = (Rp.m[i][j] + Rm.m[i][j] - 2.0 * R.m[i][j]) * dscale2;
        }
    const Vec3 rp = mat_vec(R, local.p);
    const Vec3 rv = mat_vec(R, local.v);
    const Vec3 ra = mat_vec(R, local.a);
    const Vec3 dp = mat_vec(Rd, local.p);
    const Vec3 dv = mat_vec(Rd, local.v);
    const Vec3 ddp = mat_vec(Rdd, local.p);
    out_au.p = rp;
    out_au.v = {rv.x + dp.x, rv.y + dp.y, rv.z + dp.z};
    out_au.a = {ra.x + 2.0 * dv.x + ddp.x, ra.y + 2.0 * dv.y + ddp.y,
                ra.z + 2.0 * dv.z + ddp.z};
}

void eval_pert_wide(const elp::PertTerm* pert, int npert, double t, double t2,
                    double& s0, double& s1, double& s2) {
    constexpr double pscale = TWO_PI / 1073741824.0;
    constexpr unsigned int pmask = 0x3FFFFFFFu;
    const bool fast = std::fabs(t) < 200.0; /* |ph1*t| < 8.5e6 < 1e7 for +-20,000 yr */
    for (int n = 0; n < npert; ++n) {
        const elp::PertTerm& term = pert[n];
        const double ph0 = (term.packed & pmask) * pscale;
        const int tpow = term.packed >> 30;
        const double w = term.ph1;
        double sn, cs;
        if (fast)
            fast_sincos_unchecked(ph0 + w * t, sn, cs);
        else
            fast_sincos(ph0 + w * t, sn, cs);
        const double a = term.amp;
        if (tpow == 0) {
            s0 += a * sn;
            s1 += a * w * cs;
            s2 -= a * (w * w) * sn;
        } else if (tpow == 1) {
            s0 += a * t * sn;
            s1 += a * (sn + t * w * cs);
            s2 += a * (2.0 * w * cs - t * w * w * sn);
        } else {
            s0 += a * t2 * sn;
            s1 += a * (2.0 * t * sn + t2 * w * cs);
            s2 += a * ((2.0 - t2 * w * w) * sn + 4.0 * t * w * cs);
        }
    }
}

void eval_legacy_state(const elp::Coord* coords, double jd_tt, State& out_au) {
    const double t = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double t2 = t * t, t3 = t2 * t, t4 = t3 * t;
    constexpr double pscale = TWO_PI / 1073741824.0;
    constexpr unsigned int pmask = 0x3FFFFFFFu;

    double r0[3], r1[3], r2[3];
    for (int iv = 0; iv < 3; ++iv) {
        const elp::Coord& c = coords[iv];
        double s0 = 0.0, s1 = 0.0, s2 = 0.0;
        for (int n = 0; n < c.nmain; ++n) {
            const elp::MainTerm& term = c.main[n];
            const double ph0 = (term.packed & pmask) * pscale;
            const double ph = ph0 + term.ph1 * t + term.ph2 * t2 +
                              term.ph3 * t3 + term.ph4 * t4;
            const double ph_d1 = term.ph1 + 2.0 * term.ph2 * t +
                                 3.0 * term.ph3 * t2 + 4.0 * term.ph4 * t3;
            const double ph_d2 = 2.0 * term.ph2 + 6.0 * term.ph3 * t +
                                 12.0 * term.ph4 * t2;
            const double sn = std::sin(ph), cs = std::cos(ph);
            const double a = term.amp;
            s0 += a * sn;
            s1 += a * ph_d1 * cs;
            s2 += a * (ph_d2 * cs - ph_d1 * ph_d1 * sn);
        }
        eval_pert_wide(c.pert, c.npert, t, t2, s0, s1, s2);
        r0[iv] = s0;
        r1[iv] = s1;
        r2[iv] = s2;
    }
    finalize_state(t, r0, r1, r2, out_au);
}

/* Compact ELP2000-82B evaluator: all main-problem terms are evaluated with
 * ZERO per-term trig calls using 4 precomputed angle-addition tables of the
 * Delaunay arguments (D, l', l, F). */
void eval_compact_state(const ElpCompactCoord* coords, double jd_tt,
                        State& out_au) {
    const double t = (jd_tt - J2000) / DAYS_PER_CENTURY;
    const double t2 = t * t, t3 = t2 * t, t4 = t3 * t;

    constexpr double rad = 648000.0 / PI;
    constexpr double w0[5] = {(218.0 + 18.0 / 60.0 + 59.95571 / 3600.0) * DEG,
                              1732559343.73604 / rad, -5.8883 / rad,
                              0.6604e-2 / rad, -0.3169e-4 / rad};
    constexpr double w1[5] = {(83.0 + 21.0 / 60.0 + 11.67475 / 3600.0) * DEG,
                              14643420.2632 / rad, -38.2776 / rad,
                              -0.45047e-1 / rad, 0.21301e-3 / rad};
    constexpr double w2[5] = {(125.0 + 2.0 / 60.0 + 40.39816 / 3600.0) * DEG,
                              -6967919.3622 / rad, 6.3622 / rad,
                              0.7625e-2 / rad, -0.3586e-4 / rad};
    constexpr double ea[5] = {(100.0 + 27.0 / 60.0 + 59.22059 / 3600.0) * DEG,
                              129597742.2758 / rad, -0.0202 / rad,
                              0.9e-5 / rad, 0.15e-6 / rad};
    constexpr double pe[5] = {(102.0 + 56.0 / 60.0 + 14.42753 / 3600.0) * DEG,
                              1161.2283 / rad, 0.5327 / rad,
                              -0.138e-3 / rad, 0.0};

    double del0[4], del1[4], del2[4];
    double poly[4][5];
    for (int k = 0; k < 5; ++k) {
        poly[0][k] = w0[k] - ea[k]; /* D */
        poly[1][k] = ea[k] - pe[k]; /* l' (Sun M) */
        poly[2][k] = w0[k] - w1[k]; /* l (Moon M) */
        poly[3][k] = w0[k] - w2[k]; /* F */
    }
    poly[0][0] += PI;
    for (int i = 0; i < 4; ++i) {
        del0[i] = poly[i][0] + poly[i][1] * t + poly[i][2] * t2 +
                  poly[i][3] * t3 + poly[i][4] * t4;
        del1[i] = poly[i][1] + 2.0 * poly[i][2] * t + 3.0 * poly[i][3] * t2 +
                  4.0 * poly[i][4] * t3;
        del2[i] = 2.0 * poly[i][2] + 6.0 * poly[i][3] * t + 12.0 * poly[i][4] * t2;
    }

    CS tD[16], tLp[8], tL[12], tF[10];
    cs_table(del0[0], tD, 15);
    cs_table(del0[1], tLp, 7);
    cs_table(del0[2], tL, 11);
    cs_table(del0[3], tF, 9);

    constexpr double pscale14 = TWO_PI / 16384.0;

    double r0[3], r1[3], r2[3];
    for (int iv = 0; iv < 3; ++iv) {
        const ElpCompactCoord& c = coords[iv];
        double s0 = 0.0, s1 = 0.0, s2 = 0.0;
        const ElpMainCompact* mp = c.main;
        if (iv < 2) {
            for (int n = 0; n < c.nmain; ++n, ++mp) {
                CS cs = {1.0, 0.0};
                cs_combine(cs, tD, mp->d);
                cs_combine(cs, tLp, mp->lp);
                cs_combine(cs, tL, mp->l);
                cs_combine(cs, tF, mp->f);
                const double ph1 = mp->d * del1[0] + mp->lp * del1[1] +
                                   mp->l * del1[2] + mp->f * del1[3];
                const double ph2 = mp->d * del2[0] + mp->lp * del2[1] +
                                   mp->l * del2[2] + mp->f * del2[3];
                const double a = mp->amp;
                s0 += a * cs.s;
                s1 += a * ph1 * cs.c;
                s2 += a * (ph2 * cs.c - ph1 * ph1 * cs.s);
            }
        } else {
            /* Distance terms have +pi/2 phase offset: sin(phi + pi/2) = cos(phi). */
            for (int n = 0; n < c.nmain; ++n, ++mp) {
                CS cs = {1.0, 0.0};
                cs_combine(cs, tD, mp->d);
                cs_combine(cs, tLp, mp->lp);
                cs_combine(cs, tL, mp->l);
                cs_combine(cs, tF, mp->f);
                const double ph1 = mp->d * del1[0] + mp->lp * del1[1] +
                                   mp->l * del1[2] + mp->f * del1[3];
                const double ph2 = mp->d * del2[0] + mp->lp * del2[1] +
                                   mp->l * del2[2] + mp->f * del2[3];
                const double a = mp->amp;
                s0 += a * cs.c;
                s1 -= a * ph1 * cs.s;
                s2 -= a * (ph2 * cs.s + ph1 * ph1 * cs.c);
            }
        }
        eval_pert_wide(c.pert_wide, c.npert_wide, t, t2, s0, s1, s2);
        const ElpPertSmall* ps = c.pert_small;
        const bool fast = std::fabs(t) < 200.0; /* |ph1*t| < 8.5e6 < 1e7 for +-20,000 yr */
        for (int n = 0; n < c.npert_small; ++n, ++ps) {
            const double ph0 = (ps->packed16 & 0x3FFFu) * pscale14;
            const int tpow = ps->packed16 >> 14;
            const double w = static_cast<double>(ps->ph1);
            double sn, cs;
            if (fast)
                fast_sincos_unchecked(ph0 + w * t, sn, cs);
            else
                fast_sincos(ph0 + w * t, sn, cs);
            const double a = unpack_f16(ps->amp16);
            if (tpow == 0) {
                s0 += a * sn;
                s1 += a * w * cs;
                s2 -= a * (w * w) * sn;
            } else if (tpow == 1) {
                s0 += a * t * sn;
                s1 += a * (sn + t * w * cs);
                s2 += a * (2.0 * w * cs - t * w * w * sn);
            } else {
                s0 += a * t2 * sn;
                s1 += a * (2.0 * t * sn + t2 * w * cs);
                s2 += a * ((2.0 - t2 * w * w) * sn + 4.0 * t * w * cs);
            }
        }
        r0[iv] = s0;
        r1[iv] = s1;
        r2[iv] = s2;
    }
    finalize_state(t, r0, r1, r2, out_au);
}

bool eval_role_state(int role, double jd_tt, State& s_au) {
    const SeriesSet& s = data().set[role];
    if (!s.elp_ok) return false;
    if (s.elp_compact_ok)
        eval_compact_state(s.elp_compact, jd_tt, s_au);
    else
        eval_legacy_state(s.elp, jd_tt, s_au);
    return true;
}

}  // namespace

bool elp_moon_j2000_state(double jd_tt, State& s_au) {
    return eval_role_state(kTheory, jd_tt, s_au);
}

bool elp_base_j2000_state(double jd_tt, State& s_au) {
    return eval_role_state(kBase, jd_tt, s_au);
}

bool elp_moon_j2000(double jd_tt, double& x, double& y, double& z) {
    State s;
    if (!elp_moon_j2000_state(jd_tt, s)) return false;
    x = s.p.x * AU_KM;
    y = s.p.y * AU_KM;
    z = s.p.z * AU_KM;
    return true;
}

bool elp_base_j2000(double jd_tt, double& x, double& y, double& z) {
    State s;
    if (!elp_base_j2000_state(jd_tt, s)) return false;
    x = s.p.x * AU_KM;
    y = s.p.y * AU_KM;
    z = s.p.z * AU_KM;
    return true;
}

}  // namespace eph
