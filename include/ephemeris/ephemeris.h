/*
 * ephemeris.h -- lightweight analytical ephemeris engine.
 *
 * Positions of the Sun, Moon, Pluto, the eight planets and
 * Ceres/Pallas/Juno/Vesta/Chiron using the VSOP87D planetary theory (Bretagnon &
 * Francou 1988), the ELP2000-82B lunar theory and compact series fitted to
 * JPL data, with small DE440 corrections.  The series coefficients are
 * not compiled in: load a data file first (see "data files" below).
 * Time, nutation, frames, sidereal time and houses need no data.
 *
 * Conventions:
 *   - Angles are radians on output.
 *   - Ecliptic coordinates are heliocentric/geocentric, referred to the
 *     mean ecliptic and equinox of date (i.e. tropical), IAU 2006 frame.
 *   - Distances are astronomical units (the Moon too, for consistency;
 *     1 AU = 149597870.7 km).
 *   - Time arguments are Julian dates.  Functions suffixed _tt take
 *     Terrestrial Time; functions suffixed _ut take Universal Time and
 *     apply the Delta-T correction internally.
 *   - Result structs end in `reserved`, zero-filled: later 1.x releases may
 *     add fields there, so offsets and sizes never change within 1.x.
 *   - All time in this library is astronomical (no calendars), so the
 *     Julian date you pass for a calendar instant should be the JD of the
 *     UT or TT instant you mean.
 */
#ifndef EPHEMERIS_H
#define EPHEMERIS_H

#include <stddef.h>

/* Library version (semantic versioning).  eph_version() and
 * eph_version_number() give the version of the library actually linked, to
 * compare with these, the version of this header. */
#define EPH_VERSION_MAJOR 1
#define EPH_VERSION_MINOR 3
#define EPH_VERSION_PATCH 0
#define EPH_VERSION_STRING "1.3.0"
#define EPH_VERSION_NUMBER \
    (EPH_VERSION_MAJOR * 10000 + EPH_VERSION_MINOR * 100 + EPH_VERSION_PATCH)

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    EPH_MERCURY = 0,
    EPH_VENUS,
    EPH_EARTH,
    EPH_MARS,
    EPH_JUPITER,
    EPH_SATURN,
    EPH_URANUS,
    EPH_NEPTUNE,
    EPH_PLUTO,
    EPH_SUN,
    EPH_MOON,
    EPH_CERES,
    EPH_PALLAS,
    EPH_JUNO,
    EPH_VESTA,
    EPH_CHIRON,
    /* Lunar points (directions, distance 0; apparent adds nutation): */
    EPH_MEAN_NODE,   /* mean ascending node (no data file needed)          */
    EPH_TRUE_NODE,   /* osculating ascending node (needs the Moon's data)  */
    EPH_MEAN_LILITH, /* mean lunar apogee, Black Moon (no data needed)     */
    EPH_OSCU_LILITH, /* osculating lunar apogee (needs the Moon's data)    */
    /* The Hamburg school's hypothetical (Uranian) points: J. Neely's
     * elements (1980), fitted to Witte's and Sieggrun's ephemerides;
     * positions need the Earth's data. */
    EPH_CUPIDO,
    EPH_HADES,
    EPH_ZEUS,
    EPH_KRONOS,
    EPH_APOLLON,
    EPH_ADMETOS,
    EPH_VULKANUS,
    EPH_POSEIDON,
    EPH_BODY_COUNT,
    /* Minor planets from a loaded minor-planet file: EPH_MINOR_BASE + the
     * index from eph_minor_find (see "minor planets" below). */
    EPH_MINOR_BASE = 1000
} eph_body;

typedef struct {
    double longitude;      /* geocentric ecliptic longitude, radians [0,2pi) */
    double latitude;       /* geocentric ecliptic latitude, radians          */
    double distance;       /* geocentric distance, AU                         */
    double longitude_speed;/* d(longitude)/dt, radians/day                    */
    double latitude_speed; /* d(latitude)/dt, radians/day                     */
    double distance_speed; /* d(distance)/dt, AU/day                          */
} eph_position;

/* The linked library's version: "1.0.0", and 10000 * major + 100 *
 * minor + patch. */
const char* eph_version(void);
int eph_version_number(void);

/* ---- time ---------------------------------------------------------- */

/* Julian date from a Gregorian (or Julian before 1582-10-15) calendar date.
 * `day` carries the fractional part of the day (e.g. 1.5 = noon). */
double eph_julian_date(int year, int month, double day);

/* Inverse of eph_julian_date.  Gregorian calendar for jd >= 2299160.5.
 * A NaN, infinite or out-of-range jd gives year 0, month 0 and day NaN.
 * Any output pointer may be NULL. */
void eph_calendar_date(double jd, int* year, int* month, double* day);

/* Delta-T = TT - UT in seconds: a yearly table for 1620-2150 (IERS
 * observations, Stephenson, Morrison & Hohenkerk 2016 and their forecast);
 * before 1620 their splines (Morrison et al. 2021, from 720 BC) and
 * long-term parabola; after 2150 Espenak & Meeus' extrapolation. */
double eph_delta_t(double year);

/* TDB - TT in seconds (Fairhead & Bretagnon periodic series, ~1 us).
 * Dynamical theories such as VSOP87/ELP2000 are functions of TDB. */
double eph_tdb_minus_tt(double jd_tt);

/* Convert between Universal Time and Terrestrial Time (Delta-T taken at the
 * date itself).  Every _ut function in this header converts the same way. */
double eph_ut_to_tt(double jd_ut);
double eph_tt_to_ut(double jd_tt);

/* Civil UTC to TT and UT1 Julian dates.  From 1972 TT is exact (leap
 * second table; TT = TAI + 32.184 s) and UT1 comes from Delta-T (within
 * ~0.1 s); before 1972 UTC is taken as UT.  Returns -1 for an invalid date.
 * Either output pointer may be NULL. */
int eph_utc_to_jd(int year, int month, int day, int hour, int minute,
                  double second, double* jd_tt, double* jd_ut);

/* Greenwich apparent sidereal time (radians), IAU 2006.  Local sidereal
 * time = this + east longitude. */
double eph_sidereal_time(double jd_ut);

/* Equation of time (days): apparent minus mean solar time.  Local apparent
 * time = local mean time + e.  Needs the Sun's data; returns -1 without. */
int eph_equation_of_time(double jd_ut, double* e_days);

/* ---- reference frames ---------------------------------------------- *
 * These, and the ayanamsas, change so slowly that a UT date does as well:
 * within 0.0004" from 1600 to 2150 (0.2" in 3000 BC, where TT and UT differ
 * by most of a day). */

/* Mean obliquity of the ecliptic (radians), IAU 2006. */
double eph_mean_obliquity(double jd_tt);

/* True obliquity of the ecliptic (radians): mean obliquity + nutation deps. */
double eph_true_obliquity(double jd_tt);

/* Nutation in longitude and obliquity (radians): IAU 2000B's 77 terms with
 * the full polynomials of their arguments (within 0.01" of IAU 2000A over
 * 13,000 BC - AD 17,000). */
void eph_nutation(double jd_tt, double* dpsi, double* deps);

/* Convert apparent (true-equinox-of-date) ecliptic coordinates, such as
 * those returned by eph_position_apparent_tt, to equatorial RA/Dec using
 * the true obliquity. */
void eph_ecliptic_to_equatorial(double lon, double lat, double jd_tt,
                                double* ra, double* dec);

/* Convert apparent ecliptic coordinates and daily motions (radians, rad/day)
 * to equatorial RA/Dec and daily motions (radians, rad/day).  Any output
 * pointer may be NULL. */
void eph_ecliptic_to_equatorial_speed(double lon, double lat,
                                      double lon_speed, double lat_speed,
                                      double jd_tt, double* ra, double* dec,
                                      double* ra_speed, double* dec_speed);

/* ---- positions ----------------------------------------------------- */

/* Geometric geocentric position (no light-time, aberration or nutation),
 * mean ecliptic and equinox of date. */
int eph_position_tt(int body, double jd_tt, eph_position* out);

/* Apparent geocentric position: light-time + annual aberration + nutation. */
int eph_position_apparent_tt(int body, double jd_tt, eph_position* out);

/* UT wrappers. */
int eph_position_ut(int body, double jd_ut, eph_position* out);
int eph_position_apparent_ut(int body, double jd_ut,
                             eph_position* out);

/* Heliocentric ecliptic-of-date position.  Fails for Sun and Moon. */
int eph_heliocentric_tt(int body, double jd_tt,
                        double* lon, double* lat, double* distance);
int eph_heliocentric_ut(int body, double jd_ut,
                        double* lon, double* lat, double* distance);

/* ---- topocentric (observer) positions ------------------------------- */

typedef struct {
    double longitude; /* geographic, radians, east positive */
    double latitude;  /* geodetic, radians */
    double elevation; /* metres above the reference ellipsoid */
} eph_observer;

/* Apparent topocentric position (geocentric apparent place with diurnal
 * parallax applied).  The UT is needed for the sidereal time.  Atmospheric refraction is not
 * applied (it affects altitude, not the ecliptic longitude used in charts). */
int eph_position_topocentric_ut(int body, double jd_ut,
                                const eph_observer* observer,
                                eph_position* out);

/* As above with an explicit TT for the ephemeris and UT for sidereal time. */
int eph_position_topocentric_tt(int body, double jd_tt, double jd_ut,
                                const eph_observer* observer,
                                eph_position* out);

/* ---- horizontal coordinates, refraction and rise/set ----------------- */

/* Atmospheric refraction (radians) to add to true (airless) altitude to get
 * apparent altitude (Saemundsson 1986).  pressure_hpa <= 0 uses standard
 * sea-level pressure (1013.25 hPa); temp_c is in degrees Celsius (standard 10). */
double eph_refraction(double true_altitude, double pressure_hpa, double temp_c);

/* Convert equatorial RA/Dec (radians) to horizontal azimuth and true altitude
 * (radians) for an observer at jd_ut.  Azimuth is clockwise from north
 * (0 = N, pi/2 = E, pi = S, 3pi/2 = W). */
void eph_equatorial_to_horizontal(double ra, double dec, double jd_ut,
                                  const eph_observer* observer,
                                  double* azimuth, double* altitude);

typedef struct {
    double azimuth;           /* radians, clockwise from north [0, 2pi) */
    double altitude;          /* true (airless) topocentric altitude, rad */
    double apparent_altitude; /* refracted altitude, radians             */
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_horizontal;

/* Horizontal coordinates of a body (with diurnal parallax and refraction).
 * pressure_hpa <= 0 uses 1013.25 hPa.  Returns 0, or -1 without data. */
int eph_horizontal_ut(int body, double jd_ut,
                      const eph_observer* observer,
                      double pressure_hpa, double temp_c,
                      eph_horizontal* out);
int eph_horizontal_tt(int body, double jd_tt, double jd_ut,
                      const eph_observer* observer,
                      double pressure_hpa, double temp_c,
                      eph_horizontal* out);
int eph_star_horizontal_ut(int star_index, double jd_ut,
                           const eph_observer* observer,
                           double pressure_hpa, double temp_c,
                           eph_horizontal* out);

typedef enum {
    EPH_RISE = 0,
    EPH_SET,
    EPH_UPPER_TRANSIT,
    EPH_LOWER_TRANSIT
} eph_rise_event;

enum {
    EPH_RISE_DISC_UPPER    = 0, /* upper limb + refraction (default) */
    EPH_RISE_DISC_CENTER   = 1, /* disc centre + refraction          */
    EPH_RISE_DISC_LOWER    = 2, /* lower limb + refraction           */
    EPH_RISE_NO_REFRACTION = 4  /* geometric (airless) horizon       */
};

/* Next rise, set, upper transit or lower transit after jd_ut (UT Julian day).
 * horizon_alt is the target altitude in radians: 0 for the horizon.  For
 * civil, nautical or astronomical twilight pass -6, -12 or -18 deg WITH
 * flags EPH_RISE_DISC_CENTER | EPH_RISE_NO_REFRACTION (the definitions use
 * the Sun's centre, geometric); the default flags (upper limb + refraction)
 * would give dawn minutes early.  pressure_hpa <= 0 uses 1013.25 hPa.
 * Returns 0 on success (writing UT Julian day to *jd_out), 1 if the event
 * does not occur in the search window (e.g. circumpolar or never rises),
 * or -1 on bad arguments (including a NaN date or observer) or missing data. */
int eph_rise_set_ut(int body, int event, double jd_ut,
                    const eph_observer* observer, int flags,
                    double horizon_alt, double pressure_hpa, double temp_c,
                    double* jd_out);
int eph_star_rise_set_ut(int star_index, int event, double jd_ut,
                         const eph_observer* observer, int flags,
                         double horizon_alt, double pressure_hpa,
                         double temp_c, double* jd_out);

/* ---- sidereal zodiac and houses ------------------------------------ */

typedef enum {
    EPH_AYANAMSA_LAHIRI = 0,
    EPH_AYANAMSA_FAGAN_BRADLEY,
    EPH_AYANAMSA_RAMAN,
    EPH_AYANAMSA_KRISHNAMURTI,
    EPH_AYANAMSA_YUKTESHWAR,
    EPH_AYANAMSA_DE_LUCE,
    EPH_AYANAMSA_USHA_SHASHI,
    EPH_AYANAMSA_DJWHAL_KHUL,
    EPH_AYANAMSA_JN_BHASIN,
    EPH_AYANAMSA_BABYLONIAN_KUGLER1,
    EPH_AYANAMSA_BABYLONIAN_KUGLER2,
    EPH_AYANAMSA_BABYLONIAN_KUGLER3,
    EPH_AYANAMSA_BABYLONIAN_HUBER,
    EPH_AYANAMSA_BABYLONIAN_ETA_PISCIUM,
    EPH_AYANAMSA_BABYLONIAN_ALDEBARAN,
    EPH_AYANAMSA_HIPPARCHOS,
    EPH_AYANAMSA_SASSANIAN,
    EPH_AYANAMSA_J2000,
    EPH_AYANAMSA_J1900,
    EPH_AYANAMSA_B1950,
    EPH_AYANAMSA_SURYASIDDHANTA,
    EPH_AYANAMSA_SURYASIDDHANTA_MEAN_SUN,
    EPH_AYANAMSA_ARYABHATA,
    EPH_AYANAMSA_ARYABHATA_MEAN_SUN,
    EPH_AYANAMSA_SS_REVATI,
    EPH_AYANAMSA_SS_CITRA,
    EPH_AYANAMSA_SKYDRAM,
    EPH_AYANAMSA_ARYABHATA_522,
    EPH_AYANAMSA_BABYLONIAN_BRITTON,
    EPH_AYANAMSA_GALACTIC_EQUATOR_FIORENZA,
    EPH_AYANAMSA_VETTIUS_VALENS,
    EPH_AYANAMSA_LAHIRI_1940,
    EPH_AYANAMSA_LAHIRI_VP285,
    EPH_AYANAMSA_KRISHNAMURTI_SENTHILATHIBAN,
    EPH_AYANAMSA_LAHIRI_ICRC,
    /* Star-based (need data/eph-stars.bin and the Earth's data): */
    EPH_AYANAMSA_TRUE_CITRA,      /* Spica at 180 deg                 */
    EPH_AYANAMSA_TRUE_REVATI,     /* zeta Piscium at 359 deg 50'      */
    EPH_AYANAMSA_TRUE_PUSHYA,     /* delta Cancri at 106 deg          */
    EPH_AYANAMSA_TRUE_MULA,       /* lambda Scorpii at 240 deg        */
    EPH_AYANAMSA_GALACTIC_CENTER, /* Galactic Center at 0 Sagittarius */
    EPH_AYANAMSA_GALACTIC_CENTER_BRAND,
    EPH_AYANAMSA_GALACTIC_CENTER_COCHRANE, /* at 0 Capricorn          */
    EPH_AYANAMSA_COUNT
} eph_ayanamsa_system;

/* Mean ayanamsa (radians), from the mean equinox: the sidereal longitude is
 * the apparent longitude - ayanamsa - nutation in longitude (eph_nutation).
 * NaN for an unknown system.  Needs no data file.  Each system is its
 * defining value carried by the IAU-2006 general precession.  The star-based
 * systems put a star at a fixed sidereal longitude (its apparent position
 * without nutation); they return NaN without the star and Earth data. */
double eph_ayanamsa(int system, double jd_tt);

/* Display name of a system ("Lahiri", ...), or NULL. */
const char* eph_ayanamsa_name(int system);

/* A user-defined ayanamsa: value_t0 (radians) at jd_t0, carried by the
 * general precession to jd_tt. */
double eph_ayanamsa_custom(double jd_t0, double value_t0, double jd_tt);

/* eph_ayanamsa(EPH_AYANAMSA_LAHIRI, jd_tt). */
double eph_ayanamsa_lahiri(double jd_tt);

/* Ascendant and Midheaven ecliptic longitudes (radians, tropical). */
int eph_asc_mc(double jd_ut, const eph_observer* observer, double* asc,
               double* mc);

typedef enum {
    EPH_HOUSES_WHOLE_SIGN = 0,
    EPH_HOUSES_EQUAL,
    EPH_HOUSES_PORPHYRY,
    EPH_HOUSES_PLACIDUS,
    EPH_HOUSES_KOCH,
    EPH_HOUSES_REGIOMONTANUS,
    EPH_HOUSES_CAMPANUS,
    EPH_HOUSES_ALCABITIUS,
    EPH_HOUSES_TOPOCENTRIC, /* Polich-Page */
    EPH_HOUSES_VEHLOW,      /* equal, Ascendant in the middle of house 1   */
    EPH_HOUSES_EQUAL_MC,    /* equal from the MC (house 10)                */
    EPH_HOUSES_EQUAL_ARIES, /* equal from 0 Aries                          */
    EPH_HOUSES_MERIDIAN,    /* axial rotation: equal steps of RA from RAMC */
    EPH_HOUSES_MORINUS,     /* equator steps, projected through the
                               ecliptic poles                              */
    /* Since 1.2: */
    EPH_HOUSES_CARTER,      /* poli-equatorial: equal steps of right
                               ascension from the Ascendant's              */
    EPH_HOUSES_HORIZON,     /* azimuthal: equal steps of azimuth from the
                               east point (cusp 1), through the zenith      */
    EPH_HOUSES_KRUSINSKI,   /* Krusinski-Pisa-Goelzer: the great circle
                               through the Ascendant and the zenith in 30
                               degree steps, through the celestial poles   */
    EPH_HOUSES_APC,         /* Knegt: the Ascendant's parallel of
                               declination, its semi-arcs trisected        */
    EPH_HOUSES_SRIPATI,     /* midpoints of the Porphyry cusps             */
    EPH_HOUSES_PULLEN_SD,   /* Pullen sinusoidal delta ("Neo-Porphyry")    */
    EPH_HOUSES_PULLEN_SR,   /* Pullen sinusoidal ratio                     */
    EPH_HOUSES_SUNSHINE     /* Makransky: the Sun's semi-arcs trisected;
                               needs the Sun (a data file); undefined where
                               the Sun does not rise or set                */
} eph_house_system;

/* House cusps 1..12 as ecliptic longitudes (radians, tropical).  Returns
 * 0; -1 on bad arguments, or for Sunshine without a data file covering the
 * date; or 1 where the system is undefined, with Porphyry's cusps: Placidus,
 * Koch and Alcabitius near the poles (when a needed point never rises or
 * sets), Sunshine where the Sun does not rise or set.  Needs no data file,
 * except Sunshine. */
int eph_houses(double jd_ut, const eph_observer* observer,
               int system, double cusps[12]);

/* The chart's angles and sensitive points (ecliptic longitudes, radians,
 * except armc).  Needs no data file. */
typedef struct {
    double ascendant;
    double mc;
    double armc;                  /* right ascension of the MC (sidereal time) */
    double vertex;                /* ecliptic x prime vertical, in the west    */
    double equatorial_ascendant;  /* "East point": ecliptic point at RA RAMC+90 */
    double co_ascendant_koch;     /* W. Koch                                   */
    double co_ascendant_munkasey; /* M. Munkasey                               */
    double polar_ascendant;       /* M. Munkasey                               */
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_angles;

int eph_house_angles(double jd_ut, const eph_observer* observer,
                     eph_angles* out);

/* House position of an ecliptic longitude (radians) in the given cusps:
 * 1.0 at the start of house 1 up to 12.999..., linear in longitude within
 * each house.  (Swiss Ephemeris' swe_house_pos also uses the latitude for
 * some systems; this uses the longitude only.) */
double eph_house_position(const double cusps[12], double longitude);

const char* eph_body_name(int body);

/* ---- phenomena ------------------------------------------------------- */

typedef struct {
    double phase_angle; /* Sun-body-Earth angle, radians                     */
    double phase;       /* illuminated fraction of the disc, 0..1            */
    double elongation;  /* angle from the Sun as seen from the Earth, radians */
    double diameter;    /* apparent diameter, radians (mean radius)           */
    double magnitude;   /* visual magnitude (Mallama & Hilton 2018 for the
                           planets, H-G system for the minor bodies)         */
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_phenomena;

/* Apparent phenomena of the Sun, Moon, planets, Pluto and minor bodies
 * (not the lunar points).  Returns -1 without the needed data. */
int eph_phenomena_tt(int body, double jd_tt, eph_phenomena* out);
int eph_phenomena_ut(int body, double jd_ut, eph_phenomena* out);

/* ---- eclipses -------------------------------------------------------- *
 * From the apparent Sun and Moon (any data file with them).  Times are TT
 * Julian days; 0 marks a phase that does not occur.  `direction` is +1
 * (next) or -1 (previous); the searches return 0, or -1 without data. */

enum {
    EPH_ECLIPSE_TOTAL           = 1,
    EPH_ECLIPSE_ANNULAR         = 2,
    EPH_ECLIPSE_HYBRID          = 4,   /* annular-total                         */
    EPH_ECLIPSE_PARTIAL         = 8,
    EPH_ECLIPSE_PENUMBRAL       = 16,  /* lunar only                            */
    EPH_ECLIPSE_NONCENTRAL      = 32   /* with TOTAL/ANNULAR: axis misses Earth */
};

enum {
    EPH_ECLIPSE_VISIBLE_ONLY          = 0, /* default: skip wholly below-horizon */
    EPH_ECLIPSE_INCLUDE_BELOW_HORIZON = 1  /* include wholly below-horizon       */
};

typedef struct {
    int type;                  /* EPH_ECLIPSE_* flags                       */
    double maximum;            /* greatest eclipse (axis nearest Earth)     */
    double gamma;              /* axis distance from Earth's centre, Earth
                                  radii (negative: south)                   */
    double magnitude;          /* at greatest eclipse                       */
    double latitude, longitude;/* where greatest eclipse is seen, radians   */
    int saros;
    int saros_member;          /* 1-based member index within Saros series  */
    double partial_begin, partial_end;          /* penumbra on the Earth   */
    double central_begin, central_end;          /* umbra/antumbra on Earth */
    double center_line_begin, center_line_end;  /* axis on the Earth       */
    double core_diameter_km;   /* core shadow diameter at max (km; 0 if non-central) */
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_solar_eclipse;

typedef struct {
    int type;           /* as seen at this place and time (0: none)        */
    double magnitude;   /* fraction of the Sun's diameter covered          */
    double obscuration; /* fraction of the Sun's disc area covered         */
    double altitude;    /* true Sun altitude, radians                      */
    double azimuth;     /* Sun azimuth clockwise from north, radians       */
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_local_eclipse_state;

/* Local solar eclipse circumstances.  `maximum`, `magnitude`, `obscuration`,
 * `altitude` and `azimuth` always describe the geometric instant of greatest
 * eclipse; when `max_visible == 0` and `partial_visible == 1`, call
 * `eph_solar_eclipse_how` at `sunrise` or `sunset` for the maximum visible
 * magnitude and obscuration. */
typedef struct {
    int type;           /* TOTAL, ANNULAR or PARTIAL                       */
    double maximum;
    double first_contact, second_contact, third_contact, fourth_contact;
    double magnitude, obscuration, altitude; /* at geometric maximum       */
    int saros;
    int saros_member;   /* 1-based member index within Saros series        */
    double azimuth;     /* Sun azimuth at geometric maximum, radians       */
    double sunrise;     /* sunrise between C1 and C4, or 0                 */
    double sunset;      /* sunset between C1 and C4, or 0                  */
    int partial_visible;/* 1 if any phase is above the horizon, else 0     */
    int max_visible;    /* 1 if maximum is above the horizon, else 0       */
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_local_solar_eclipse;

typedef struct {
    int type;                    /* TOTAL, PARTIAL or PENUMBRAL           */
    double maximum;
    double gamma;                /* Moon from the shadow axis, Earth radii */
    double umbral_magnitude, penumbral_magnitude;
    int saros;
    int saros_member;            /* 1-based member index within Saros     */
    double penumbral_begin, penumbral_end;
    double partial_begin, partial_end;
    double total_begin, total_end;
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_lunar_eclipse;

/* The next/previous solar eclipse anywhere on the Earth. */
int eph_solar_eclipse_next(double jd_tt, int direction, eph_solar_eclipse* out);
/* Where the shadow axis meets the Earth at jd_tt: 0, or 1 if it misses.
 * Also writes the core shadow's diameter (km) there to *width_km unless it
 * is NULL. */
int eph_solar_eclipse_where(double jd_tt, double* latitude, double* longitude,
                            double* width_km);
/* The eclipse as seen from a place at jd_tt. */
int eph_solar_eclipse_how(double jd_tt, const eph_observer* observer,
                          eph_local_eclipse_state* out);
/* The next/previous solar eclipse seen from a place.  flags:
 * EPH_ECLIPSE_VISIBLE_ONLY (0) skips eclipses wholly below the horizon;
 * EPH_ECLIPSE_INCLUDE_BELOW_HORIZON returns them too. */
int eph_solar_eclipse_local(double jd_tt, const eph_observer* observer,
                            int direction, int flags,
                            eph_local_solar_eclipse* out);
/* The next/previous lunar eclipse (penumbral ones included). */
int eph_lunar_eclipse_next(double jd_tt, int direction, eph_lunar_eclipse* out);

/* UT-in / UT-out eclipse wrappers (input and non-zero output times are UT). */
int eph_solar_eclipse_next_ut(double jd_ut, int direction, eph_solar_eclipse* out);
int eph_solar_eclipse_where_ut(double jd_ut, double* latitude, double* longitude,
                               double* width_km);
int eph_solar_eclipse_how_ut(double jd_ut, const eph_observer* observer,
                             eph_local_eclipse_state* out);
int eph_solar_eclipse_local_ut(double jd_ut, const eph_observer* observer,
                               int direction, int flags,
                               eph_local_solar_eclipse* out);
int eph_lunar_eclipse_next_ut(double jd_ut, int direction, eph_lunar_eclipse* out);

/* ---- occultations ---------------------------------------------------- *
 * When the Moon hides a planet (Mercury to Pluto, an asteroid or a minor
 * planet) or a named star.  Times are UT in and out.  The search goes
 * forward (direction +1) or backward (-1) for at most max_days: a planet is
 * hidden from somewhere several times a year or not for years, and a star in
 * runs of months 9 or 18.6 years apart; stars more than 6.7 degrees from the
 * ecliptic never are.  Returns 0, 1 if there is none in that time, or -1 on
 * bad arguments or without data.  The Moon's limb is a circle: its mountains
 * and valleys shift the contacts by a second or two, more near a graze. */
typedef struct {
    double maximum;             /* the Moon's shadow axis nearest the Earth's centre */
    double begin, end;          /* first and last contact anywhere on the Earth      */
    double latitude, longitude; /* where it is central, or nearest to it, radians    */
    double gamma;               /* axis distance from the centre, Earth radii        */
    double reserved[8];         /* zero; room for fields added in 1.x */
} eph_occultation;

typedef struct {
    int type;                   /* EPH_ECLIPSE_TOTAL, or PARTIAL (a planet grazed)   */
    double maximum;             /* deepest behind the limb                           */
    double first_contact;       /* the disappearance begins (planets), ...           */
    double second_contact;      /* ... is complete; the same for a star              */
    double third_contact;       /* the reappearance begins, ...                      */
    double fourth_contact;      /* ... is complete                                   */
    double magnitude;           /* fraction of the body's diameter covered           */
    double altitude, azimuth;   /* of the body at maximum, radians                   */
    double sun_altitude;        /* at maximum: above 0 it is daylight                */
    int begin_visible;          /* 1 if the body is above the horizon at first ...   */
    int end_visible;            /* ... and at fourth contact                         */
    double reserved[8];         /* zero; room for fields added in 1.x */
} eph_local_occultation;

int eph_occultation_next_ut(int body, double jd_ut, int direction, double max_days,
                            eph_occultation* out);
int eph_star_occultation_next_ut(int star_index, double jd_ut, int direction, double max_days,
                                 eph_occultation* out);
/* Seen from a place.  flags: EPH_ECLIPSE_VISIBLE_ONLY (0) skips those with
 * the body below the horizon throughout; EPH_ECLIPSE_INCLUDE_BELOW_HORIZON
 * returns them too.  Daylight is not a reason to skip: see sun_altitude. */
int eph_occultation_local_ut(int body, double jd_ut, const eph_observer* observer, int direction,
                             double max_days, int flags, eph_local_occultation* out);
int eph_star_occultation_local_ut(int star_index, double jd_ut, const eph_observer* observer,
                                  int direction, double max_days, int flags,
                                  eph_local_occultation* out);

/* ---- event searches -------------------------------------------------- *
 * Search forward (direction +1) or backward (-1) from a date for at most
 * max_days.  Return -1 if there is no event in that window or a position
 * cannot be computed.  Times are TT unless the name ends in _ut; results
 * are good to ~1e-8 day of the positions. */

/* When the body's apparent geocentric longitude reaches `longitude`
 * (radians): returns (Sun: solar return), ingresses, transits to a point.
 * Returns 0.  Retrograde loops are followed (the first crossing is found);
 * a target the body only touches at a station is not a crossing. */
int eph_longitude_crossing(int body, double longitude, double jd_tt,
                           int direction, double max_days, double* jd_out);
int eph_longitude_crossing_ut(int body, double longitude, double jd_ut,
                              int direction, double max_days, double* jd_out);

/* The same for the heliocentric longitude (planets, Pluto, asteroids). */
int eph_heliocentric_crossing(int body, double longitude, double jd_tt,
                              int direction, double max_days, double* jd_out);
int eph_heliocentric_crossing_ut(int body, double longitude, double jd_ut,
                                 int direction, double max_days, double* jd_out);

/* Sidereal versions: when the sidereal longitude (the apparent longitude minus
 * the nutation in longitude and the ayanamsa *at that moment*; heliocentric:
 * minus the ayanamsa) reaches `longitude`.  For a return, compute the natal
 * sidereal longitude the same way.  Before 1.2.2 the nutation was not removed.  `system` is an eph_ayanamsa_system;
 * the _custom forms take a user-defined ayanamsa as eph_ayanamsa_custom
 * (value_t0 at jd_t0).  Times are TT, or UT in and out for the _ut forms
 * (jd_t0 may be either: a minute changes the ayanamsa by 0.0001"). */
int eph_longitude_crossing_sidereal(int body, double longitude,
                                    int system, double jd_tt,
                                    int direction, double max_days, double* jd_out);
int eph_longitude_crossing_sidereal_custom(int body, double longitude,
                                           double jd_t0, double value_t0, double jd_tt,
                                           int direction, double max_days, double* jd_out);
int eph_heliocentric_crossing_sidereal(int body, double longitude,
                                       int system, double jd_tt,
                                       int direction, double max_days, double* jd_out);
int eph_heliocentric_crossing_sidereal_custom(int body, double longitude,
                                              double jd_t0, double value_t0, double jd_tt,
                                              int direction, double max_days,
                                              double* jd_out);
int eph_longitude_crossing_sidereal_ut(int body, double longitude,
                                       int system, double jd_ut,
                                       int direction, double max_days, double* jd_out);
int eph_longitude_crossing_sidereal_custom_ut(int body, double longitude,
                                              double jd_t0, double value_t0, double jd_ut,
                                              int direction, double max_days,
                                              double* jd_out);
int eph_heliocentric_crossing_sidereal_ut(int body, double longitude,
                                          int system, double jd_ut,
                                          int direction, double max_days, double* jd_out);
int eph_heliocentric_crossing_sidereal_custom_ut(int body, double longitude,
                                                 double jd_t0, double value_t0, double jd_ut,
                                                 int direction, double max_days,
                                                 double* jd_out);

/* When the body crosses the ecliptic (latitude 0), e.g. the Moon at its
 * node.  Returns 1 at the ascending node, 2 at the descending node; the
 * longitude there is stored if `longitude` is not NULL. */
int eph_node_crossing(int body, double jd_tt, int direction,
                      double max_days, double* jd_out, double* longitude);
int eph_node_crossing_ut(int body, double jd_ut, int direction,
                         double max_days, double* jd_out, double* longitude);

/* When the body's longitude speed changes sign.  Returns 1 if it turns
 * retrograde, 2 if it turns direct. */
int eph_station(int body, double jd_tt, int direction, double max_days,
                double* jd_out);
int eph_station_ut(int body, double jd_ut, int direction, double max_days,
                   double* jd_out);

/* ---- minor planets ------------------------------------------------------ *
 * A minor-planet data file (data/eph-minor*.bin, loaded like any other)
 * adds numbered asteroids, centaurs and trans-Neptunian objects.  Body
 * EPH_MINOR_BASE + index works with the position, heliocentric, search,
 * phenomena and orbit functions; indices run over all loaded files. */
int eph_minor_count(void);
/* Index of a body by number ("433"), name ("Eros", any case) or both
 * ("433 Eros"); -1 if none is loaded. */
int eph_minor_find(const char* name);
int eph_minor_number(int index);       /* 0 if no such index  */
const char* eph_minor_name(int index); /* NULL if no such index */

/* ---- planetary nodes and apsides --------------------------------------- *
 * A body's orbit around the Sun, referred to the mean ecliptic and equinox
 * of date: its elements and four points on it, the ascending and
 * descending nodes, perihelion and aphelion.  Each point is given
 * heliocentric and geocentric (geometric, with nutation added to the
 * longitude like the apparent positions; speeds per day). */

typedef enum {
    EPH_ORBIT_MEAN = 0,       /* secular mean elements (Simon et al. 1994, as
                                 in Meeus ch. 31): Mercury..Neptune      */
    EPH_ORBIT_OSCULATING = 1  /* from the position and velocity: the planets
                                 but the Earth, Pluto and the minor bodies */
} eph_orbit_method;

enum {
    EPH_ASCENDING_NODE = 0,
    EPH_DESCENDING_NODE = 1,
    EPH_PERIHELION = 2,
    EPH_APHELION = 3
};

typedef struct {
    double semi_major_axis;   /* AU                                      */
    double eccentricity;
    double inclination;       /* to the ecliptic of date, radians        */
    double node;              /* longitude of the ascending node         */
    double perihelion;        /* longitude of perihelion (node + argument) */
    eph_position heliocentric[4]; /* indexed by EPH_ASCENDING_NODE ...   */
    eph_position geocentric[4];
    double reserved[8];  /* zero; room for fields added in 1.x */
} eph_orbit;

/* Returns 0, or -1 for an unsupported body/method or without the data. */
int eph_orbit_tt(int body, double jd_tt, int method, eph_orbit* out);
int eph_orbit_ut(int body, double jd_ut, int method,
                 eph_orbit* out);

/* ---- utilities -------------------------------------------------------- */

/* Midpoint (radians) of the shorter arc between two longitudes. */
double eph_midpoint(double a, double b);

/* Split a longitude (radians) into zodiac sign (0 = Aries .. 11), degrees,
 * minutes and seconds within the sign.  Any output pointer may be NULL.
 * A NaN or infinite longitude gives 0, 0, 0 and NaN seconds. */
void eph_split_longitude(double longitude, int* sign, int* degrees,
                         int* minutes, double* seconds);

/* ---- fixed stars ----------------------------------------------------- *
 * Needs data/eph-stars.bin (the IAU-named Hipparcos stars and the
 * Galactic Center) and the Earth from a series file or DE440 table.
 * Stars are numbered 0 .. eph_star_count() - 1. */
int eph_star_count(void);

/* Index of a star by IAU name ("Regulus"), Bayer designation ("alf Leo",
 * "alpha Leo") or Hipparcos number ("HIP 49669"); case-insensitive.
 * -1 if not found. */
int eph_star_find(const char* name);

const char* eph_star_name(int index);        /* IAU name                 */
const char* eph_star_designation(int index); /* e.g. "alf Leo", or ""    */
double eph_star_magnitude(int index);        /* V                        */

/* Geocentric ecliptic position of date: astrometric (proper motion,
 * parallax, precession) or apparent (also light deflection, aberration
 * and nutation).  Distance in AU (0 without a parallax). */
int eph_star_position_tt(int index, double jd_tt, eph_position* out);
int eph_star_position_apparent_tt(int index, double jd_tt, eph_position* out);
int eph_star_position_apparent_ut(int index, double jd_ut,
                                  eph_position* out);

/* ---- data files ------------------------------------------------------ *
 * Positions need series data from a file made by tools/pack_series or
 * tools/pack_ephemeris.py.  Pick one series level (fitted over 1550-2650):
 *   data/eph-1as.bin    ~0.5" (truncated series)
 *   data/eph-01as.bin   ~0.2" (truncated series)
 *   data/eph-full.bin   the full series (~0.1")
 * (each also as eph-*-chiron.bin, with Chiron), and optionally add
 * data/eph-chiron.bin (Chiron) or data/eph-asteroids.bin (Ceres, Pallas,
 * Juno, Vesta, Chiron; 1600-2500) and/or DE440 tables data/de440/de440-YEAR.bin (one century
 * each, ~0.002"; self-contained: they work without a series file).
 * Several files can be loaded; a later file overrides what an earlier one
 * provides.  Position functions return -1 for bodies with no data loaded.
 * Loading is not thread-safe: load before computing from other threads. */

/* Load a data file from memory (the buffer is copied) or from a path.
 * Returns 0 on success, -1 if the data is invalid. */
int eph_load_data(const void* data, size_t size);
int eph_load_file(const char* path);

/* Load a data file used in place, without a copy: the buffer must be
 * 8-byte aligned and stay valid and unchanged until it is unloaded (e.g. a
 * static array or a memory-mapped file). */
int eph_load_static(const void* data, size_t size);

/* Builds with EPHEMERIS_EMBED_DATA carry a data file (e.g. eph-1as.bin)
 * that is loaded when the program starts; this loads it again after
 * eph_unload_data().  Returns -1 if the library has none. */
int eph_load_embedded(void);

/* Unload all data files. */
void eph_unload_data(void);

/* The files loaded, in load order (0 .. count - 1), built-in data included. */
typedef enum {
    EPH_DATA_SERIES = 1,    /* the analytical series: planets, Moon, Pluto  */
    EPH_DATA_TABLES = 2,    /* DE440 or DE441 tables                        */
    EPH_DATA_ASTEROIDS = 4, /* Chiron, or Ceres to Vesta and Chiron         */
    EPH_DATA_MINOR = 8,     /* minor planets (EPH_MINOR_BASE + index)       */
    EPH_DATA_STARS = 16     /* named stars                                  */
} eph_data_contents;

typedef struct {
    int contents;            /* EPH_DATA_* flags                                 */
    double jd_begin, jd_end; /* dates covered, TT; 0 for stars.  A series is
                              * fitted to these and less accurate outside; the
                              * other files give nothing outside               */
    double size;             /* bytes                                            */
    double reserved[8];      /* zero; room for fields added in 1.x */
} eph_data_file;

int eph_data_file_count(void);
/* Returns 0, or -1 if there is no such file. */
int eph_data_file_info(int index, eph_data_file* out);
/* The file's own description, e.g. "DE440 table 1900-2000, 0.002\"" (ASCII, ""
 * if it has none); NULL if there is no such file.  Valid until the next load
 * or unload. */
const char* eph_data_file_description(int index);


#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* EPHEMERIS_H */
