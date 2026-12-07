#include "internal.h"

#include "data.h"

namespace eph {

bool packed_cheb_eval(const PackedCheb& b, double jd_tt, double anchor,
                      State& s);

bool pluto_heliocentric_j2000(double jd_tt, double anchor, double& lon,
                              double& lat, double& r) {
    const Data& d = data();
    Vec3 v;
    if (d.pluto_packed_ok) {
        State s;
        if (!packed_cheb_eval(d.pluto_packed, jd_tt, anchor, s)) return false;
        v = s.p;
    } else if (!d.pluto_ok || !chebyshev_body(d.pluto.t, d.pluto.c, d.pluto.nseg,
                                              d.pluto.ncoef, jd_tt, anchor, v)) {
        return false;
    }
    cartesian_to_spherical(v, lon, lat, r);
    return true;
}

bool pluto_heliocentric_j2000_state(double jd_tt, State& s) {
    const Data& d = data();
    if (d.pluto_packed_ok)
        return packed_cheb_eval(d.pluto_packed, jd_tt, jd_tt, s);
    return d.pluto_ok &&
           chebyshev_body_state(d.pluto.t, d.pluto.c, d.pluto.nseg,
                                d.pluto.ncoef, jd_tt, s);
}

}  // namespace eph
