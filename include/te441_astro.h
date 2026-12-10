/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

/*
 * te441_astro.h
 * =============
 * Optional pure-C17 astronomical companion library for TE441.
 *
 * Provides zero-dependency, zero-maintenance mathematical utilities valid
 * across TE441's full 30,000-year span (JED -3027215.5 to 7930192.5):
 *   1. Time & Calendar   : Gregorian/Julian/Historical calendar <-> JD/MJD
 *                          (exact for negative JDs), TAI <-> TT, and
 *                          analytical TT <-> TDB.
 *   2. Coordinate Frames : 3x3 matrix ops, Cartesian <-> Spherical, J2000
 *                          Ecliptic & Galactic, Vondrak et al. (2011/2012)
 *                          long-term precession (+/-200,000 yr), Nutation
 *                          matrix, and DE441 Lunar PA / ME / selenographic.
 *   3. Sky Place         : Iterative light-time, solar gravitational light
 *                          deflection, special-relativistic annual aberration,
 *                          geocentric astrometric/apparent place, angular
 *                          separation, and phase/elongation/illumination.
 *   4. Astrodynamics     : State vector (r, v) <-> osculating Keplerian
 *                          elements (elliptic, parabolic, hyperbolic).
 *
 * Conventions:
 *   - All angles are in RADIANS unless explicitly noted.
 *   - All distances are in km, velocities in km/s, GM in km^3/s^2.
 *   - All 3x3 matrices are row-major acting on column vectors: out = M * in.
 *   - Calendar years use astronomical numbering (year 0 = 1 BC, -1 = 2 BC).
 *   - Error codes reuse TeStatus (TE_OK, TE_ERR_INVALID, ...) from te441.h.
 *
 * Deliberately out of scope (requires external/empirical IERS data):
 *   UTC leap seconds, UT1 / Delta-T, polar motion, topocentric Alt/Az, and
 *   atmospheric refraction.
 */

#ifndef TE441_ASTRO_H
#define TE441_ASTRO_H

#include "te441.h"
#include "de441_constants.h"

#ifndef TE441_ASTRO_API
#  if defined(_WIN32) || defined(__CYGWIN__)
#    if defined(TE441_ASTRO_BUILDING_DLL)
#      define TE441_ASTRO_API __declspec(dllexport)
#    elif defined(TE441_ASTRO_SHARED)
#      define TE441_ASTRO_API __declspec(dllimport)
#    else
#      define TE441_ASTRO_API
#    endif
#  elif defined(__GNUC__) && __GNUC__ >= 4
#    if defined(TE441_ASTRO_BUILDING_DLL)
#      define TE441_ASTRO_API __attribute__((visibility("default")))
#    else
#      define TE441_ASTRO_API
#    endif
#  else
#    define TE441_ASTRO_API
#  endif
#endif

/* Pure math & epoch constants (physical constants live in de441_constants.h) */
#define TE_ASTRO_PI              3.14159265358979323846264338327950288
#define TE_ASTRO_TWOPI           6.28318530717958647692528676655900577
#define TE_ASTRO_HALF_PI         1.57079632679489661923132169163975144
#define TE_ASTRO_DEG2RAD         (TE_ASTRO_PI / 180.0)
#define TE_ASTRO_RAD2DEG         (180.0 / TE_ASTRO_PI)
#define TE_ASTRO_ARCSEC2RAD      (TE_ASTRO_PI / 648000.0)
#define TE_ASTRO_RAD2ARCSEC      (648000.0 / TE_ASTRO_PI)
#define TE_ASTRO_MJD_OFFSET      2400000.5
#define TE_ASTRO_J2000_JD        2451545.0
#define TE_ASTRO_SECONDS_PER_DAY 86400.0
#define TE_ASTRO_TAI_TT_SEC      32.184

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * 1. Time & Calendar
 * ========================================================================= */

typedef enum {
    TE_ASTRO_CAL_GREGORIAN  = 0, /* Proleptic Gregorian (ISO 8601 / ERFA) */
    TE_ASTRO_CAL_JULIAN     = 1, /* Proleptic Julian (all dates) */
    TE_ASTRO_CAL_HISTORICAL = 2  /* Julian <= 1582-10-04, Gregorian >= 1582-10-15 */
} TeAstroCalendar;

typedef struct {
    int    year;  /* Astronomical year: 0 = 1 BC, -1 = 2 BC, 2000 = AD 2000 */
    int    month; /* 1..12 */
    int    day;   /* 1..31 */
    int    hour;  /* 0..23 */
    int    min;   /* 0..59 */
    double sec;   /* [0.0, 60.0) */
} TeAstroDateTime;

/*
 * Convert calendar date/time (scale-agnostic: TDB, TT, or TAI) to Julian Date.
 * Exact for all positive and negative JDs across TE441's 30,000-year span.
 * Returns TE_OK on success, or TE_ERR_INVALID for invalid date/time/calendar
 * (including the skipped dates 1582-10-05..14 under TE_ASTRO_CAL_HISTORICAL).
 */
TE441_ASTRO_API int te_astro_cal_to_jd(const TeAstroDateTime *dt,
                                       TeAstroCalendar cal,
                                       double *jd_out);

/*
 * Convert Julian Date (positive or negative) to calendar date/time.
 * Returns TE_OK on success, or TE_ERR_INVALID for non-finite JD or bad args.
 */
TE441_ASTRO_API int te_astro_jd_to_cal(double jd,
                                       TeAstroCalendar cal,
                                       TeAstroDateTime *dt_out);

/* Modified Julian Date conversions: MJD = JD - 2400000.5 */
TE441_ASTRO_API double te_astro_jd_to_mjd(double jd);
TE441_ASTRO_API double te_astro_mjd_to_jd(double mjd);

/* Exact TAI <-> TT conversions (TT = TAI + 32.184 s) */
TE441_ASTRO_API double te_astro_tai_to_tt(double jd_tai);
TE441_ASTRO_API double te_astro_tt_to_tai(double jd_tt);

/*
 * Analytical TDB - TT offset in seconds (pure-periodic Fairhead & Bretagnon
 * series: < 5 us near J2000, bounded and drift-free across all 30,000 years).
 */
TE441_ASTRO_API double te_astro_tdb_minus_tt_sec(double jd_tt);

/* Analytical TT <-> TDB Julian Date conversions */
TE441_ASTRO_API double te_astro_tt_to_tdb(double jd_tt);
TE441_ASTRO_API double te_astro_tdb_to_tt(double jd_tdb);

/* =========================================================================
 * 2. Coordinate Frames, Precession (Vondrak 2011), Nutation & Lunar Frames
 * ========================================================================= */

typedef struct {
    double lon_rad;   /* Longitude or Right Ascension in [0, 2*pi) (rad) */
    double lat_rad;   /* Latitude or Declination in [-pi/2, pi/2] (rad) */
    double r;         /* Radial distance (same length units as pos) */
    double dlon_rads; /* d(lon)/dt (rad/s); 0 if vel was NULL */
    double dlat_rads; /* d(lat)/dt (rad/s); 0 if vel was NULL */
    double dr_s;      /* dr/dt (same velocity units as vel); 0 if vel was NULL */
} TeAstroSpherical;

/* Alias-safe 3x3 row-major matrix operations */
TE441_ASTRO_API void te_astro_mat3_mul_vec(const double m[3][3],
                                           const double v[3],
                                           double out[3]);
TE441_ASTRO_API void te_astro_mat3_tmul_vec(const double m[3][3],
                                            const double v[3],
                                            double out[3]);
TE441_ASTRO_API void te_astro_mat3_mul(const double a[3][3],
                                       const double b[3][3],
                                       double out[3][3]);

/*
 * Cartesian <-> Spherical conversions (pass NULL for vel if rates are not
 * needed). Returns TE_OK or TE_ERR_INVALID.
 */
TE441_ASTRO_API int te_astro_cart_to_sph(const double pos[3],
                                         const double vel[3],
                                         TeAstroSpherical *out);
TE441_ASTRO_API int te_astro_sph_to_cart(const TeAstroSpherical *sph,
                                         double pos[3],
                                         double vel[3]);

/* Fixed J2000 frame rotations from ICRF */
TE441_ASTRO_API void te_astro_icrf_to_j2000_ecl_matrix(double mat[3][3]);
TE441_ASTRO_API void te_astro_icrf_to_galactic_matrix(double mat[3][3]);

/*
 * Vondrak, Capitaine & Wallace (2011) + Corrigendum (2012) long-term
 * precession (A&A 534 A22 & 541 C1), valid over +/-200,000 years around J2000:
 *   - te_astro_obliquity_mean()        : Mean obliquity of date eps_A (rad)
 *   - te_astro_precession_equ_matrix() : ICRF -> Mean Equator & Equinox of Date
 *                                        (includes ICRS frame bias)
 *   - te_astro_precession_ecl_matrix() : ICRF -> Mean Ecliptic & Equinox of Date
 *                                        (includes ICRS frame bias)
 */
TE441_ASTRO_API double te_astro_obliquity_mean(double jed);
TE441_ASTRO_API void te_astro_precession_equ_matrix(double jed, double mat[3][3]);
TE441_ASTRO_API void te_astro_precession_ecl_matrix(double jed, double mat[3][3]);

/*
 * Build Mean-of-Date -> True-of-Date nutation matrix from (dpsi, deps) and
 * mean obliquity eps_mean (all in radians).
 */
TE441_ASTRO_API void te_astro_nutation_matrix(double dpsi_rad,
                                              double deps_rad,
                                              double eps_mean_rad,
                                              double mat[3][3]);

/*
 * Build combined ICRF -> True Equator & Equinox of Date matrix using
 * Vondrak 2011 precession + te_eval_nutation(eph, jed).
 * Note: DE441 nutations follow IAU 1980 while Vondrak 2011 aligns with IAU
 * 2006 (~0.04" frame bias already included in Vondrak 2011).
 */
TE441_ASTRO_API int te_astro_icrf_to_true_equ_matrix(TeEph *eph,
                                                     double jed,
                                                     double mat[3][3]);

/*
 * DE441 Lunar Principal Axes (PA) & Mean Earth / Polar Axis (ME) transforms:
 *   - te_astro_libration_to_pa_matrix() : ICRF -> Lunar PA from 3-1-3 Euler
 *                                         angles { phi, theta, psi } (rad)
 *   - te_astro_pa_to_me_matrix()        : Fixed DE441 Lunar PA -> Lunar ME
 *                                         (Park et al. 2021)
 *   - te_astro_selenographic_to_me()    : Selenographic (lat, lon, alt_km)
 *                                         over sphere radius_km -> Lunar ME
 *   - te_astro_me_to_selenographic()    : Lunar ME -> (lat, lon, alt_km)
 *                                         (typical radius_km: 1737.4 IAU mean
 *                                          or DE441_CONST_AM = 1738.0)
 */
TE441_ASTRO_API void te_astro_libration_to_pa_matrix(const double libr_rad[3],
                                                     double mat[3][3]);
TE441_ASTRO_API void te_astro_pa_to_me_matrix(double mat[3][3]);
TE441_ASTRO_API int te_astro_selenographic_to_me(double lat_rad,
                                                 double lon_rad,
                                                 double alt_km,
                                                 double radius_km,
                                                 double pos_me_km[3]);
TE441_ASTRO_API int te_astro_me_to_selenographic(const double pos_me_km[3],
                                                 double radius_km,
                                                 double *lat_rad,
                                                 double *lon_rad,
                                                 double *alt_km);

/* =========================================================================
 * 3. Light-Time, Geocentric Apparent Place & Sky Geometry
 * ========================================================================= */

typedef enum {
    TE_ASTRO_FRAME_ICRF     = 0, /* Astrometric ICRF J2000 RA/Dec (light-time only) */
    TE_ASTRO_FRAME_MEAN_EQU = 1, /* Apparent Mean Equator & Equinox of Date */
    TE_ASTRO_FRAME_TRUE_EQU = 2, /* Apparent True Equator & Equinox of Date */
    TE_ASTRO_FRAME_MEAN_ECL = 3, /* Apparent Mean Ecliptic & Equinox of Date */
    TE_ASTRO_FRAME_TRUE_ECL = 4  /* Apparent True Ecliptic & Equinox of Date */
} TeAstroFrame;

typedef struct {
    double lon_rad;     /* RA or Ecliptic longitude in [0, 2*pi) (rad) */
    double lat_rad;     /* Dec or Ecliptic latitude in [-pi/2, pi/2] (rad) */
    double dist_km;     /* Light-time corrected geometric distance (km) */
    double lt_sec;      /* One-way light time (seconds) */
    double dir_unit[3]; /* Unit direction vector in the requested frame */
} TeAstroPlace;

typedef struct {
    double phase_rad;        /* Sun-Target-Observer phase angle in [0, pi] (rad) */
    double elongation_rad;   /* Sun-Observer-Target elongation in [0, pi] (rad) */
    double illuminated_frac; /* Illuminated fraction (1 + cos(phase)) / 2 in [0, 1] */
} TeAstroPhase;

/*
 * Iteratively compute light-time corrected relative position
 * pos_km = r_target(jed - lt) - r_observer(jed) in ICRF (km), and optional
 * one-way light time lt_sec (pass NULL if not needed).
 */
TE441_ASTRO_API int te_astro_light_time(TeEph *eph,
                                        TeBodyId target,
                                        TeBodyId observer,
                                        double jed,
                                        double pos_km[3],
                                        double *lt_sec);

/*
 * General-relativistic solar gravitational light deflection.
 * target_from_obs_km: light-time corrected vector from observer to target (km).
 * obs_from_sun_km   : vector from Sun to observer (km).
 * gms_km3s2         : solar GM in km^3/s^2 (pass <= 0 to use DE441 default).
 * out_unit          : deflected unit direction vector (alias-safe).
 */
TE441_ASTRO_API int te_astro_light_deflection(const double target_from_obs_km[3],
                                              const double obs_from_sun_km[3],
                                              double gms_km3s2,
                                              double out_unit[3]);

/*
 * Special-relativistic annual aberration.
 * dir_unit        : unit direction vector toward target (ICRF).
 * obs_vel_ssb_kms : observer SSB velocity in ICRF (km/s).
 * out_unit        : aberrated unit direction vector (alias-safe).
 */
TE441_ASTRO_API int te_astro_aberration(const double dir_unit[3],
                                        const double obs_vel_ssb_kms[3],
                                        double out_unit[3]);

/*
 * Compute geocentric astrometric (TE_ASTRO_FRAME_ICRF) or full apparent
 * place (MEAN_EQU, TRUE_EQU, MEAN_ECL, TRUE_ECL) of target at jed (TDB).
 */
TE441_ASTRO_API int te_astro_geocentric_place(TeEph *eph,
                                              TeBodyId target,
                                              double jed,
                                              TeAstroFrame frame,
                                              TeAstroPlace *out);

/* Numerically stable angular separation between two non-zero 3D vectors (rad) */
TE441_ASTRO_API int te_astro_angular_sep(const double a[3],
                                         const double b[3],
                                         double *sep_rad);

/*
 * Compute phase angle, solar elongation, and illuminated fraction from:
 *   target_from_obs_km : vector from observer to target (km)
 *   target_from_sun_km : vector from Sun to target (km)
 */
TE441_ASTRO_API int te_astro_phase_geometry(const double target_from_obs_km[3],
                                            const double target_from_sun_km[3],
                                            TeAstroPhase *out);

/* =========================================================================
 * 4. Osculating Keplerian Elements
 * ========================================================================= */

typedef struct {
    double a_km;          /* Semi-major axis (km); >0 elliptic, <0 hyperbolic, HUGE_VAL parabolic */
    double q_km;          /* Periapsis distance (km); always finite > 0 */
    double e;             /* Eccentricity (>= 0) */
    double inc_rad;       /* Inclination in [0, pi] (rad) */
    double raan_rad;      /* Longitude of ascending node Omega in [0, 2*pi) (rad) */
    double argp_rad;      /* Argument of periapsis omega in [0, 2*pi) (rad) */
    double nu_rad;        /* True anomaly in [0, 2*pi) (rad) */
    double mean_anom_rad; /* Mean anomaly (rad; Barker's D for parabolic, H-based for hyperbolic) */
} TeAstroKepler;

/*
 * Convert a DE441 GM constant from AU^3/day^2 to km^3/s^2.
 * Pass au_km <= 0.0 to use TE441_DE441_AU_KM.
 */
TE441_ASTRO_API double te_astro_gm_from_au3day2(double gm_au3day2, double au_km);

/*
 * Convert Cartesian state (pos_km, vel_kms) and gravitational parameter
 * gm_km3s2 (> 0) to osculating Keplerian elements.
 */
TE441_ASTRO_API int te_astro_rv_to_kepler(const double pos_km[3],
                                          const double vel_kms[3],
                                          double gm_km3s2,
                                          TeAstroKepler *out);

/*
 * Convert osculating Keplerian elements (using q_km, e, inc_rad, raan_rad,
 * argp_rad, nu_rad) and gm_km3s2 (> 0) back to Cartesian (pos_km, vel_kms).
 * Pass NULL for vel_kms if only position is needed.
 */
TE441_ASTRO_API int te_astro_kepler_to_rv(const TeAstroKepler *elem,
                                          double gm_km3s2,
                                          double pos_km[3],
                                          double vel_kms[3]);

#ifdef __cplusplus
}
#endif

#endif /* TE441_ASTRO_H */
