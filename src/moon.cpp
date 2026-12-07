#include "internal.h"

namespace eph {

/*
 * Geocentric lunar position and state from the ELP2000-82B theory,
 * precessed to the mean ecliptic and equinox of date (IAU 1976) with
 * the DE440 lunar correction.
 */
bool moon_state(double jd_tt, State& s) {
    State j2000;
    if (!elp_moon_j2000_state(jd_tt, j2000)) return false;
    State date;
    precess_j2000_to_date_state(jd_tt, j2000, date);

    double l, l1, l2, b, b1, b2, r, r1, r2;
    state_to_spherical(date, l, l1, l2, b, b1, b2, r, r1, r2);
    apply_moon_correction_pva(jd_tt, l, l1, l2, b, b1, b2, r, r1, r2);
    spherical_to_state(l, l1, l2, b, b1, b2, r, r1, r2, s);
    return true;
}

bool moon_position(double jd_tt, double& lon, double& lat, double& dist_au) {
    double x, y, z;
    if (!elp_moon_j2000(jd_tt, x, y, z)) return false;

    const Vec3 v = precess_j2000_to_date_vec(jd_tt, {x / AU_KM, y / AU_KM, z / AU_KM});
    double l, b, dist;
    cartesian_to_spherical(v, l, b, dist);
    apply_moon_correction(jd_tt, l, b, dist);

    lon = normalize(l);
    lat = b;
    dist_au = dist;
    return true;
}

}  // namespace eph
