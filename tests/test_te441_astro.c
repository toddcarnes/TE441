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
 * test_te441_astro.c
 * ==================
 * Self-contained CTest verification suite for te441_astro (static & shared).
 * Zero external library dependencies; cross-checks against published reference
 * vectors (Vondrak et al. 2011/2012 & ERFA t_erfa_c.c, Meeus, Vallado, IAU
 * standard constants, and live TE441p.bin planetary ephemeris states).
 */

#include "te441_astro.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_failures = 0;

#define CHECK(cond, msg)                                                      \
    do {                                                                      \
        if (!(cond)) {                                                        \
            fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); \
            g_failures++;                                                     \
        }                                                                     \
    } while (0)

#define CHECK_NEAR(actual, expected, tol, msg)                                \
    do {                                                                      \
        double _a = (actual);                                                 \
        double _e = (expected);                                               \
        double _t = (tol);                                                    \
        if (!isfinite(_a) || fabs(_a - _e) > _t) {                            \
            fprintf(stderr, "FAIL [%s:%d]: %s (got %.15g, exp %.15g, diff %.3e > %.3e)\n", \
                    __FILE__, __LINE__, (msg), _a, _e, fabs(_a - _e), _t);    \
            g_failures++;                                                     \
        }                                                                     \
    } while (0)

static double mat3_det(const double m[3][3])
{
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
         - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
         + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

static double mat3_ortho_err(const double m[3][3])
{
    double max_err = 0.0;
    int i, j;
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            double dot = m[0][i] * m[0][j] + m[1][i] * m[1][j] + m[2][i] * m[2][j];
            double err = fabs(dot - ((i == j) ? 1.0 : 0.0));
            if (err > max_err) {
                max_err = err;
            }
        }
    }
    return max_err;
}

static double vec3_dist(const double a[3], const double b[3])
{
    double dx = a[0] - b[0];
    double dy = a[1] - b[1];
    double dz = a[2] - b[2];
    return sqrt(dx * dx + dy * dy + dz * dz);
}

/* =========================================================================
 * 1. Time & Calendar Tests
 * ========================================================================= */

static void test_time_and_calendar(void)
{
    TeAstroDateTime dt, dt_rt;
    double jd, jd_rt;
    int i;

    printf("Testing Time & Calendar...\n");

    /* J2000.0 = 2000-01-01 12:00:00 Gregorian & Historical */
    dt = (TeAstroDateTime){ 2000, 1, 1, 12, 0, 0.0 };
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_GREGORIAN, &jd) == TE_OK, "J2000 Greg");
    CHECK_NEAR(jd, 2451545.0, 1.0e-12, "J2000.0 JD");
    CHECK_NEAR(te_astro_jd_to_mjd(jd), 51544.5, 1.0e-12, "J2000.0 MJD");
    CHECK_NEAR(te_astro_mjd_to_jd(51544.5), 2451545.0, 1.0e-12, "MJD -> JD");

    /* Gregorian reform boundary: 1582-10-04 (Julian) -> 1582-10-15 (Gregorian) */
    dt = (TeAstroDateTime){ 1582, 10, 4, 0, 0, 0.0 };
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_HISTORICAL, &jd) == TE_OK, "1582-10-04 Hist");
    CHECK_NEAR(jd, 2299159.5, 1.0e-12, "1582-10-04 JD");

    dt = (TeAstroDateTime){ 1582, 10, 15, 0, 0, 0.0 };
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_HISTORICAL, &jd) == TE_OK, "1582-10-15 Hist");
    CHECK_NEAR(jd, 2299160.5, 1.0e-12, "1582-10-15 JD");

    /* Skipped dates must fail under TE_ASTRO_CAL_HISTORICAL */
    dt = (TeAstroDateTime){ 1582, 10, 10, 12, 0, 0.0 };
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_HISTORICAL, &jd) == TE_ERR_INVALID, "1582-10-10 rejected");

    /* Leap year rules: 1900 is not leap in Gregorian, is leap in Julian */
    dt = (TeAstroDateTime){ 1900, 2, 29, 0, 0, 0.0 };
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_GREGORIAN, &jd) == TE_ERR_INVALID, "1900-02-29 Greg invalid");
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_JULIAN, &jd) == TE_OK, "1900-02-29 Jul valid");

    /* Astronomical year 0 = 1 BC */
    dt = (TeAstroDateTime){ 0, 1, 1, 12, 0, 0.0 };
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_JULIAN, &jd) == TE_OK, "Year 0 Julian");
    CHECK_NEAR(jd, 1721058.0, 1.0e-12, "Year 0 Julian JD");
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_GREGORIAN, &jd) == TE_OK, "Year 0 Gregorian");
    CHECK_NEAR(jd, 1721060.0, 1.0e-12, "Year 0 Gregorian JD");

    /* JD = 0.0 -> -4712-01-01 12:00:00 Julian */
    dt = (TeAstroDateTime){ -4712, 1, 1, 12, 0, 0.0 };
    CHECK(te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_JULIAN, &jd) == TE_OK, "-4712-01-01 Julian");
    CHECK_NEAR(jd, 0.0, 1.0e-12, "JD = 0.0");

    /* Negative JD: -0.75 -> -4713-12-31 18:00:00 Julian */
    CHECK(te_astro_jd_to_cal(-0.75, TE_ASTRO_CAL_JULIAN, &dt_rt) == TE_OK, "JD -0.75 to cal");
    CHECK(dt_rt.year == -4713 && dt_rt.month == 12 && dt_rt.day == 31 &&
          dt_rt.hour == 18 && dt_rt.min == 0, "JD -0.75 date fields");
    CHECK_NEAR(dt_rt.sec, 0.0, 1.0e-9, "JD -0.75 sec");

    /* Full 30,000-year round-trip across [-3027215.5, 7930192.5] for all 3 calendars */
    for (i = 0; i <= 500; ++i) {
        double test_jd = DE441_T_START + ((DE441_T_END - DE441_T_START) * (double)i) / 500.0 + 0.137;
        int c;
        for (c = 0; c < 3; ++c) {
            TeAstroCalendar cal = (TeAstroCalendar)c;
            CHECK(te_astro_jd_to_cal(test_jd, cal, &dt_rt) == TE_OK, "30kyr jd_to_cal");
            CHECK(te_astro_cal_to_jd(&dt_rt, cal, &jd_rt) == TE_OK, "30kyr cal_to_jd");
            CHECK_NEAR(jd_rt, test_jd, 1.0e-8, "30kyr cal round-trip");
        }
    }

    /* TAI <-> TT (at JD ~ 2.45e6, 1 ULP of double is ~4e-5 s) */
    CHECK_NEAR(te_astro_tt_to_tai(te_astro_tai_to_tt(2451545.0)), 2451545.0, 1.0e-12, "TAI <-> TT round-trip");
    CHECK_NEAR((te_astro_tai_to_tt(2451545.0) - 2451545.0) * 86400.0, 32.184, 1.0e-4, "TT - TAI = 32.184 s");

    /* TT <-> TDB: near J2000 & bounded over 30,000 years */
    CHECK_NEAR(te_astro_tdb_minus_tt_sec(2451545.0), -0.000099, 1.0e-5, "TDB-TT at J2000.0");
    CHECK_NEAR(te_astro_tdb_minus_tt_sec(2451636.0), 0.001655, 3.0e-5, "TDB-TT near April 2000");

    for (i = 0; i <= 300; ++i) {
        double t_tt = DE441_T_START + ((DE441_T_END - DE441_T_START) * (double)i) / 300.0;
        double dt_s = te_astro_tdb_minus_tt_sec(t_tt);
        double t_tdb = te_astro_tt_to_tdb(t_tt);
        double t_back = te_astro_tdb_to_tt(t_tdb);
        CHECK(fabs(dt_s) < 0.0025, "TDB-TT bounded < 2.5 ms over 30,000 yr");
        CHECK_NEAR(t_back, t_tt, 1.0e-9, "TT <-> TDB round-trip");
    }
}

/* =========================================================================
 * 2. Frames, Vondrak 2011 Precession, Nutation & Lunar PA/ME Tests
 * ========================================================================= */

static void test_frames_and_precession(TeEph *eph)
{
    double mat[3][3], mat2[3][3];
    int i;

    printf("Testing Frames, Vondrak 2011 Precession, Nutation & Lunar PA/ME...\n");

    /*
     * Gold-standard ERFA/SOFA t_ltpb reference elements at epj = 1666.666
     * (Vondrak, Capitaine & Wallace 2011/2012, ICRF -> Mean Equator of Date),
     * plus J2000.0 ICRS frame bias verification (dx0, dy0, dra0).
     */
    {
        const double jed_1666 = TE_ASTRO_J2000_JD + (1666.666 - 2000.0) * 365.25;
        te_astro_precession_equ_matrix(jed_1666, mat);
        CHECK_NEAR(mat[0][0],  0.9967044167723271851,   1.0e-12, "Vondrak 2011 ltpb(1666.666)[0][0]");
        CHECK_NEAR(mat[0][1],  0.7437794731203340345e-1, 1.0e-12, "Vondrak 2011 ltpb(1666.666)[0][1]");
        CHECK(mat3_ortho_err(mat) < 1.0e-13, "Vondrak 2011 ltpb(1666.666) orthogonal");
        CHECK_NEAR(mat3_det(mat), 1.0, 1.0e-13, "Vondrak 2011 ltpb(1666.666) det=+1");

        /* At J2000.0, ICRF -> Mean Equator reduces to IAU 2006 frame bias */
        te_astro_precession_equ_matrix(TE_ASTRO_J2000_JD, mat);
        CHECK_NEAR(mat[0][1] * TE_ASTRO_RAD2ARCSEC, -0.01460,   1.0e-3, "J2000 bias dra0");
        CHECK_NEAR(mat[0][2] * TE_ASTRO_RAD2ARCSEC,  0.0166170, 1.0e-3, "J2000 bias -dx0");
        CHECK_NEAR(mat[1][2] * TE_ASTRO_RAD2ARCSEC,  0.0068192, 1.0e-3, "J2000 bias -dy0");
    }

    /* Mean obliquity at J2000.0 matches IAU 2006 (84381.406") */
    CHECK_NEAR(te_astro_obliquity_mean(TE_ASTRO_J2000_JD) * TE_ASTRO_RAD2ARCSEC,
               84381.406, 1.0e-3, "Obliquity at J2000.0");

    /* 30,000-year orthogonality & physical obliquity bounds */
    for (i = 0; i <= 200; ++i) {
        double jed = DE441_T_START + ((DE441_T_END - DE441_T_START) * (double)i) / 200.0;
        double eps_deg = te_astro_obliquity_mean(jed) * TE_ASTRO_RAD2DEG;
        CHECK(eps_deg > 21.5 && eps_deg < 25.0, "30kyr obliquity in physical bounds");

        te_astro_precession_equ_matrix(jed, mat);
        CHECK(mat3_ortho_err(mat) < 1.0e-13, "30kyr equ precession orthogonal");
        CHECK_NEAR(mat3_det(mat), 1.0, 1.0e-13, "30kyr equ precession det=+1");

        te_astro_precession_ecl_matrix(jed, mat2);
        CHECK(mat3_ortho_err(mat2) < 1.0e-13, "30kyr ecl precession orthogonal");
        CHECK_NEAR(mat3_det(mat2), 1.0, 1.0e-13, "30kyr ecl precession det=+1");
    }

    /* Fixed J2000 Ecliptic & Galactic matrices */
    te_astro_icrf_to_j2000_ecl_matrix(mat);
    CHECK(mat3_ortho_err(mat) < 1.0e-14, "J2000 ecliptic orthogonal");
    CHECK_NEAR(mat3_det(mat), 1.0, 1.0e-14, "J2000 ecliptic det=+1");

    te_astro_icrf_to_galactic_matrix(mat);
    CHECK(mat3_ortho_err(mat) < 1.0e-14, "Galactic matrix orthogonal");
    CHECK_NEAR(mat3_det(mat), 1.0, 1.0e-14, "Galactic matrix det=+1");
    {
        /* IAU/Hipparcos North Galactic Pole: RA=192.85948 deg, Dec=+27.12825 deg */
        double ngp_ra  = 192.85948 * TE_ASTRO_DEG2RAD;
        double ngp_dec =  27.12825 * TE_ASTRO_DEG2RAD;
        double ngp_icrf[3] = {
            cos(ngp_dec) * cos(ngp_ra),
            cos(ngp_dec) * sin(ngp_ra),
            sin(ngp_dec)
        };
        double ngp_gal[3];
        te_astro_mat3_mul_vec(mat, ngp_icrf, ngp_gal);
        CHECK_NEAR(ngp_gal[0], 0.0, 1.0e-5, "NGP gal X=0");
        CHECK_NEAR(ngp_gal[1], 0.0, 1.0e-5, "NGP gal Y=0");
        CHECK_NEAR(ngp_gal[2], 1.0, 1.0e-5, "NGP gal Z=1");
    }

    /* Cartesian <-> Spherical round-trip (position + velocity) */
    {
        double p0[3] = { -1.23e8, 8.76e7, -4.56e7 };
        double v0[3] = { -18.5, -22.3, 4.1 };
        double p1[3], v1[3];
        TeAstroSpherical sph;
        CHECK(te_astro_cart_to_sph(p0, v0, &sph) == TE_OK, "cart_to_sph");
        CHECK(te_astro_sph_to_cart(&sph, p1, v1) == TE_OK, "sph_to_cart");
        CHECK_NEAR(vec3_dist(p0, p1), 0.0, 1.0e-6, "cart<->sph pos round-trip");
        CHECK_NEAR(vec3_dist(v0, v1), 0.0, 1.0e-12, "cart<->sph vel round-trip");
    }

    /* Nutation matrix & combined ICRF -> True Equator */
    {
        double eps0 = te_astro_obliquity_mean(TE_ASTRO_J2000_JD);
        te_astro_nutation_matrix(0.0, 0.0, eps0, mat);
        CHECK_NEAR(mat[0][0], 1.0, 1.0e-15, "Zero nutation = I");
        CHECK_NEAR(mat[1][1], 1.0, 1.0e-15, "Zero nutation = I");
        CHECK_NEAR(mat[2][2], 1.0, 1.0e-15, "Zero nutation = I");

        CHECK(te_astro_icrf_to_true_equ_matrix(eph, TE_ASTRO_J2000_JD, mat) == TE_OK,
              "icrf_to_true_equ_matrix");
        CHECK(mat3_ortho_err(mat) < 1.0e-13, "True equ matrix orthogonal");
        CHECK_NEAR(mat3_det(mat), 1.0, 1.0e-13, "True equ matrix det=+1");
    }

    /* Lunar PA, ME & Selenographic round-trip */
    {
        double libr[3], m_pa[3][3], m_me[3][3];
        double lat = 0.674 * TE_ASTRO_DEG2RAD;   /* Apollo 11 Tranquility Base */
        double lon = 23.473 * TE_ASTRO_DEG2RAD;
        double alt = -1.9;
        double r_moon = 1737.4;
        double pos_me[3], lat2, lon2, alt2;
        double x_pa[3] = { 1.0, 0.0, 0.0 }, x_me[3], sep;

        CHECK(te_eval_libration(eph, TE_ASTRO_J2000_JD, libr, NULL) == TE_OK, "eval libration");
        te_astro_libration_to_pa_matrix(libr, m_pa);
        CHECK(mat3_ortho_err(m_pa) < 1.0e-14, "Lunar PA matrix orthogonal");
        CHECK_NEAR(mat3_det(m_pa), 1.0, 1.0e-14, "Lunar PA matrix det=+1");

        te_astro_pa_to_me_matrix(m_me);
        CHECK(mat3_ortho_err(m_me) < 1.0e-14, "Lunar PA->ME matrix orthogonal");
        CHECK_NEAR(mat3_det(m_me), 1.0, 1.0e-14, "Lunar PA->ME matrix det=+1");

        /* Check PA->ME X-axis angular offset (~sqrt(67.573^2 + 78.580^2) = 103.64") */
        te_astro_mat3_mul_vec(m_me, x_pa, x_me);
        CHECK(te_astro_angular_sep(x_pa, x_me, &sep) == TE_OK, "PA->ME sep");
        CHECK_NEAR(sep * TE_ASTRO_RAD2ARCSEC, 103.638, 0.05, "PA->ME X-axis offset ~103.64\"");

        CHECK(te_astro_selenographic_to_me(lat, lon, alt, r_moon, pos_me) == TE_OK, "seleno->ME");
        CHECK(te_astro_me_to_selenographic(pos_me, r_moon, &lat2, &lon2, &alt2) == TE_OK, "ME->seleno");
        CHECK_NEAR(lat2, lat, 1.0e-12, "seleno lat round-trip");
        CHECK_NEAR(lon2, lon, 1.0e-12, "seleno lon round-trip");
        CHECK_NEAR(alt2, alt, 1.0e-11, "seleno alt round-trip");
    }
}

/* =========================================================================
 * 3. Light-Time, Geocentric Apparent Place & Sky Geometry Tests
 * ========================================================================= */

static void test_place_and_geometry(TeEph *eph)
{
    TeAstroPlace place_icrf, place_true, place_ecl;
    double pos_lt[3], lt_sec;

    printf("Testing Light-Time, Geocentric Apparent Place & Sky Geometry...\n");

    /* Sun at J2000.0 (2000-01-01 12:00 TDB) */
    CHECK(te_astro_light_time(eph, TE_BODY_SUN, TE_BODY_EARTH_SSB,
                              TE_ASTRO_J2000_JD, pos_lt, &lt_sec) == TE_OK, "Sun light_time");
    CHECK_NEAR(lt_sec, 490.67, 0.1, "Sun J2000 light-time ~490.67 s");

    /* Sun geocentric apparent ecliptic longitude at J2000.0: ~280.369 deg, lat ~0 */
    CHECK(te_astro_geocentric_place(eph, TE_BODY_SUN, TE_ASTRO_J2000_JD,
                                    TE_ASTRO_FRAME_TRUE_ECL, &place_ecl) == TE_OK,
          "Sun TRUE_ECL");
    CHECK_NEAR(place_ecl.lon_rad * TE_ASTRO_RAD2DEG, 280.369, 0.01, "Sun J2000 ecl lon");
    CHECK_NEAR(place_ecl.lat_rad * TE_ASTRO_RAD2ARCSEC, 0.0, 2.0, "Sun J2000 ecl lat ~0");

    /* Mars at J2000.0: astrometric ICRF vs apparent TRUE_EQU */
    CHECK(te_astro_geocentric_place(eph, TE_BODY_MARS, TE_ASTRO_J2000_JD,
                                    TE_ASTRO_FRAME_ICRF, &place_icrf) == TE_OK,
          "Mars ICRF");
    CHECK(te_astro_geocentric_place(eph, TE_BODY_MARS, TE_ASTRO_J2000_JD,
                                    TE_ASTRO_FRAME_TRUE_EQU, &place_true) == TE_OK,
          "Mars TRUE_EQU");
    /* DE441 J2000.0 Mars geocentric astrometric RA = 330.524 deg, Dec = -13.181 deg */
    CHECK_NEAR(place_icrf.lon_rad * TE_ASTRO_RAD2DEG, 330.524, 0.01, "Mars J2000 ICRF RA");
    CHECK_NEAR(place_icrf.lat_rad * TE_ASTRO_RAD2DEG, -13.181, 0.01, "Mars J2000 ICRF Dec");
    CHECK(place_icrf.lt_sec > 900.0 && place_icrf.lt_sec < 960.0, "Mars J2000 light-time");
    /* True apparent RA differs from astrometric by ~10"-30" (aberration + nutation) */
    {
        double sep;
        CHECK(te_astro_angular_sep(place_icrf.dir_unit, place_true.dir_unit, &sep) == TE_OK, "Mars sep");
        CHECK(sep * TE_ASTRO_RAD2ARCSEC > 5.0 && sep * TE_ASTRO_RAD2ARCSEC < 40.0,
              "Mars ICRF vs TRUE_EQU offset");
    }

    /* Annual aberration sanity check: perpendicular velocity of 29.785 km/s -> ~20.4955" */
    {
        double dir[3] = { 0.0, 0.0, 1.0 };
        double vel[3] = { 29.7847, 0.0, 0.0 };
        double ab[3], sep;
        CHECK(te_astro_aberration(dir, vel, ab) == TE_OK, "aberration");
        CHECK(te_astro_angular_sep(dir, ab, &sep) == TE_OK, "aberration sep");
        CHECK_NEAR(sep * TE_ASTRO_RAD2ARCSEC, 20.4955, 0.005, "Annual aberration constant ~20.4955\"");
        CHECK(ab[0] > 0.0, "Aberration tilts toward observer velocity");
    }

    /* Solar gravitational light deflection at the solar limb (~1.75") */
    {
        double r_au = TE441_DE441_AU_KM;
        double r_sun_limb = 695700.0; /* km */
        /* Distant star just grazing the solar limb in +Y direction */
        double star_from_obs[3] = { -1.0e15, 1.0e15 * (r_sun_limb / r_au), 0.0 };
        double obs_from_sun[3]  = { r_au, 0.0, 0.0 };
        double defl[3], sep;
        CHECK(te_astro_light_deflection(star_from_obs, obs_from_sun, 0.0, defl) == TE_OK,
              "light deflection");
        CHECK(te_astro_angular_sep(star_from_obs, defl, &sep) == TE_OK, "deflection sep");
        CHECK_NEAR(sep * TE_ASTRO_RAD2ARCSEC, 1.751, 0.01, "Solar limb deflection ~1.75\"");
        CHECK(defl[1] > (r_sun_limb / r_au), "Deflection pushes away from Sun");
    }

    /* Numerically stable angular separation at 1e-9 rad */
    {
        double a[3] = { 1.0, 0.0, 0.0 };
        double b[3] = { 1.0, 1.0e-9, 0.0 };
        double sep;
        CHECK(te_astro_angular_sep(a, b, &sep) == TE_OK, "tiny angular_sep");
        CHECK_NEAR(sep, 1.0e-9, 1.0e-15, "tiny angular_sep precision");
    }

    /* Phase geometry: Full, Quarter, New */
    {
        TeAstroPhase ph;
        /* Full: observer between Sun and target -> target_from_obs || target_from_sun */
        double t_obs_full[3] = { 1.0, 0.0, 0.0 };
        double t_sun_full[3] = { 2.0, 0.0, 0.0 };
        CHECK(te_astro_phase_geometry(t_obs_full, t_sun_full, &ph) == TE_OK, "Full phase");
        CHECK_NEAR(ph.phase_rad, 0.0, 1.0e-12, "Full phase = 0");
        CHECK_NEAR(ph.elongation_rad, TE_ASTRO_PI, 1.0e-12, "Full elong = pi");
        CHECK_NEAR(ph.illuminated_frac, 1.0, 1.0e-12, "Full illum = 1");

        /* New: target between Sun and observer */
        double t_obs_new[3] = { -1.0, 0.0, 0.0 };
        double t_sun_new[3] = {  1.0, 0.0, 0.0 };
        CHECK(te_astro_phase_geometry(t_obs_new, t_sun_new, &ph) == TE_OK, "New phase");
        CHECK_NEAR(ph.phase_rad, TE_ASTRO_PI, 1.0e-12, "New phase = pi");
        CHECK_NEAR(ph.elongation_rad, 0.0, 1.0e-12, "New elong = 0");
        CHECK_NEAR(ph.illuminated_frac, 0.0, 1.0e-12, "New illum = 0");
    }
}

/* =========================================================================
 * 4. Osculating Keplerian Elements Tests
 * ========================================================================= */

static void test_kepler_roundtrip_case(const char *label,
                                       const double r0[3],
                                       const double v0[3],
                                       double gm)
{
    TeAstroKepler k;
    double r1[3], v1[3];
    double r_norm = sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
    double v_norm = sqrt(v0[0] * v0[0] + v0[1] * v0[1] + v0[2] * v0[2]);

    CHECK(te_astro_rv_to_kepler(r0, v0, gm, &k) == TE_OK, label);
    CHECK(te_astro_kepler_to_rv(&k, gm, r1, v1) == TE_OK, label);
    CHECK_NEAR(vec3_dist(r0, r1) / r_norm, 0.0, 1.0e-10, label);
    CHECK_NEAR(vec3_dist(v0, v1) / v_norm, 0.0, 1.0e-10, label);
}

static void test_keplerian_elements(TeEph *eph)
{
    printf("Testing Osculating Keplerian Elements...\n");

    /* Vallado Algorithm 9 textbook example */
    {
        const double mu = 398600.4418;
        const double r[3] = { 6524.834, 6862.875, 6448.296 };
        const double v[3] = { 4.901327, 5.533756, -1.976341 };
        TeAstroKepler k;
        CHECK(te_astro_rv_to_kepler(r, v, mu, &k) == TE_OK, "Vallado rv_to_kepler");
        CHECK_NEAR(k.a_km, 36127.343, 0.05, "Vallado a_km");
        CHECK_NEAR(k.e, 0.832853, 1.0e-5, "Vallado e");
        CHECK_NEAR(k.inc_rad * TE_ASTRO_RAD2DEG, 87.870, 0.005, "Vallado inc");
        CHECK_NEAR(k.raan_rad * TE_ASTRO_RAD2DEG, 227.898, 0.005, "Vallado raan");
        CHECK_NEAR(k.argp_rad * TE_ASTRO_RAD2DEG, 53.385, 0.005, "Vallado argp");
        CHECK_NEAR(k.nu_rad * TE_ASTRO_RAD2DEG, 92.335, 0.005, "Vallado nu");
        test_kepler_roundtrip_case("Vallado round-trip", r, v, mu);
    }

    /* Special conic cases: circular, equatorial, retrograde, parabolic, hyperbolic */
    {
        const double mu = 398600.4418;
        const double r_circ = 7000.0;
        const double v_circ = sqrt(mu / r_circ);
        const double v_esc  = sqrt(2.0 * mu / r_circ);

        const double r_ce[3] = { r_circ, 0.0, 0.0 };
        const double v_ce[3] = { 0.0, v_circ, 0.0 };
        test_kepler_roundtrip_case("Circular equatorial prograde", r_ce, v_ce, mu);

        const double v_cer[3] = { 0.0, -v_circ, 0.0 };
        test_kepler_roundtrip_case("Circular equatorial retrograde", r_ce, v_cer, mu);

        const double v_ci[3] = { 0.0, v_circ * 0.6, v_circ * 0.8 };
        test_kepler_roundtrip_case("Circular inclined", r_ce, v_ci, mu);

        const double v_ee[3] = { 1.2, v_circ * 1.15, 0.0 };
        test_kepler_roundtrip_case("Elliptic equatorial", r_ce, v_ee, mu);

        const double v_para[3] = { 0.0, v_esc * 0.8, v_esc * 0.6 };
        test_kepler_roundtrip_case("Parabolic e=1", r_ce, v_para, mu);

        const double v_hyp[3] = { 2.0, v_esc * 1.2, 3.0 };
        test_kepler_roundtrip_case("Hyperbolic e>1", r_ce, v_hyp, mu);
    }

    /* Live planetary orbits from TE441p.bin using te_astro_gm_from_au3day2() */
    {
        double gms = te_astro_gm_from_au3day2(DE441_CONST_GMS, TE441_DE441_AU_KM);
        double pos[3], vel[3];
        TeAstroKepler k;

        CHECK_NEAR(gms, 1.32712440041e11, 1.0e5, "DE441 GMS in km^3/s^2");

        CHECK(te_eval_relative(eph, TE_BODY_EARTH_SSB, TE_BODY_SUN,
                               TE_ASTRO_J2000_JD, pos, vel) == TE_OK, "Earth helio state");
        CHECK(te_astro_rv_to_kepler(pos, vel, gms, &k) == TE_OK, "Earth Kepler");
        CHECK_NEAR(k.a_km / TE441_DE441_AU_KM, 1.000, 0.002, "Earth a ~ 1.0 AU");
        CHECK_NEAR(k.e, 0.0167, 0.001, "Earth e ~ 0.0167");
        test_kepler_roundtrip_case("Earth TE441p round-trip", pos, vel, gms);

        CHECK(te_eval_relative(eph, TE_BODY_MARS, TE_BODY_SUN,
                               TE_ASTRO_J2000_JD, pos, vel) == TE_OK, "Mars helio state");
        CHECK(te_astro_rv_to_kepler(pos, vel, gms, &k) == TE_OK, "Mars Kepler");
        CHECK_NEAR(k.a_km / TE441_DE441_AU_KM, 1.5237, 0.002, "Mars a ~ 1.524 AU");
        CHECK_NEAR(k.e, 0.0934, 0.001, "Mars e ~ 0.0934");
        test_kepler_roundtrip_case("Mars TE441p round-trip", pos, vel, gms);
    }
}

/* =========================================================================
 * 5. Official NASA/JPL Horizons Independent Reference Verification
 * =========================================================================
 * Reference values queried directly from NASA/JPL Horizons REST API
 * (https://ssd.jpl.nasa.gov/api/horizons.api), observer center 500@399
 * (geocentric), TIME_TYPE='TT', QUANTITIES='1,2,21,23,24,31':
 *   - R.A./DEC (ICRF)  -> TE_ASTRO_FRAME_ICRF
 *   - R.A./DEC (a-app) -> TE_ASTRO_FRAME_TRUE_EQU
 *   - ObsEcLon/Lat     -> TE_ASTRO_FRAME_TRUE_ECL
 *   - 1-way_down_LT    -> lt_sec (minutes * 60)
 *   - S-O-T, S-T-O     -> te_astro_phase_geometry (elongation, phase)
 */

typedef struct {
    const char *label;
    TeBodyId    body;
    double      jd_tt;
    double      icrf_ra_deg;
    double      icrf_dec_deg;
    double      app_ra_deg;
    double      app_dec_deg;
    double      lt_min;
    double      sot_deg;      /* Solar elongation (0 for Sun) */
    double      sto_deg;      /* Phase angle (0 for Sun) */
    double      ecl_lon_deg;
    double      ecl_lat_deg;
} HorizonsRef;

static double wrap_deg_diff(double a_deg, double b_deg)
{
    double d = a_deg - b_deg;
    while (d > 180.0)  { d -= 360.0; }
    while (d < -180.0) { d += 360.0; }
    return d;
}

static void test_jpl_horizons_reference(TeEph *eph, const char *eph_label, int is_de441)
{
    static const HorizonsRef k_refs[] = {
        /* Sun (10) — 3000 BC, 1600, 2000, 2025, 2200 */
        { "Sun 3000BC", TE_BODY_SUN,  625673.5, 329.05450, -13.03088, 256.43090, -23.42587,  8.23689414,   0.0000,   0.0000, 257.5680729, -0.0002575 },
        { "Sun 1600",   TE_BODY_SUN, 2305447.5, 286.89793, -22.57993, 280.86555, -23.11581,  8.17664441,   0.0000,   0.0000, 279.9838431,  0.0000238 },
        { "Sun 2000",   TE_BODY_SUN, 2451545.0, 281.28816, -23.03331, 281.27755, -23.03249,  8.17808654,   0.0000,   0.0000, 280.3681519,  0.0002381 },
        { "Sun 2025",   TE_BODY_SUN, 2460676.5, 281.38700, -23.02343, 281.75921, -22.99827,  8.17829889,   0.0000,   0.0000, 280.8127836, -0.0001656 },
        { "Sun 2200",   TE_BODY_SUN, 2524593.5, 278.20024, -23.19993, 281.22918, -23.01013,  8.17892860,   0.0000,   0.0000, 280.3254951, -0.0002162 },
        /* Moon (301) — 1600, 2000, 2025, 2200 */
        { "Moon 1600",  TE_BODY_MOON_SSB, 2305447.5, 112.24352,  23.34681, 106.21096,  24.08041,  0.02129891, 175.0079,   4.9794, 104.7710513,  1.4171802 },
        { "Moon 2000",  TE_BODY_MOON_SSB, 2451545.0, 222.45031, -10.90064, 222.44359, -10.89791,  0.02237184,  57.2043, 122.6637, 223.3148557,  5.1708744 },
        { "Moon 2025",  TE_BODY_MOON_SSB, 2460676.5, 296.29344, -25.92161, 296.66864, -25.86276,  0.02122286,  13.8647, 166.0997, 293.9028307, -4.6102594 },
        { "Moon 2200",  TE_BODY_MOON_SSB, 2524593.5,  93.89691,  19.07050,  96.85210,  18.96369,  0.02247898, 174.2499,   5.7342,  96.4968722, -4.2931389 },
        /* Mars (4) — 3000 BC, 1600, 2000, 2025, 2200 */
        { "Mars 3000BC",TE_BODY_MARS,  625673.5,  30.80644,  12.45266, 326.44995, -14.21683, 13.96872381,  66.3231,  35.2809, 323.8907339, -0.3562701 },
        { "Mars 1600",  TE_BODY_MARS, 2305447.5, 146.71874,  17.45618, 141.17330,  19.25526,  6.20927001, 142.3342,  21.5063, 137.4846682,  3.8128507 },
        { "Mars 2000",  TE_BODY_MARS, 2451545.0, 330.52405, -13.18071, 330.51625, -13.18269, 15.38335137,  47.6037,  31.4633, 327.9627159, -1.0677844 },
        { "Mars 2025",  TE_BODY_MARS, 2460676.5, 124.74954,  23.62429, 125.12601,  23.54514,  5.46179404, 158.5510,  12.8876, 121.9181720,  3.9145941 },
        { "Mars 2200",  TE_BODY_MARS, 2524593.5, 153.80215,  14.50699, 156.48853,  13.49364,  7.01057114, 126.9597,  28.7210, 153.2879626,  3.4397087 },
        /* Jupiter barycenter (5) — 3000 BC, 1600, 2000, 2025, 2200 */
        { "Jup 3000BC", TE_BODY_JUPITER,  625673.5, 245.78657, -20.76396, 179.04476,   1.94027, 45.12002096,  79.2337,  10.5198, 178.3375804,  1.3833587 },
        { "Jup 1600",   TE_BODY_JUPITER, 2305447.5, 149.04863,  13.60530, 143.61773,  15.45755, 37.94762259, 139.0734,   6.9266, 140.9014503,  0.9472505 },
        { "Jup 2000",   TE_BODY_JUPITER, 2451545.0,  23.86981,   8.59589,  23.86781,   8.59425, 38.43304574, 104.8812,  11.0305,  25.2530433, -1.2621906 },
        { "Jup 2025",   TE_BODY_JUPITER, 2460676.5,  71.50402,  21.74081,  71.88232,  21.78739, 34.85335257, 152.3967,   5.1375,  73.2155326, -0.6015698 },
        { "Jup 2200",   TE_BODY_JUPITER, 2524593.5, 333.94188, -11.86921, 336.59879, -10.85767, 45.74794034,  54.0319,   9.1843, 334.3507841, -1.0247038 },
        /* Saturn barycenter (6) — 1600, 2000, 2025, 2200 */
        { "Sat 1600",   TE_BODY_SATURN, 2305447.5, 211.59283, -10.23475, 206.29982,  -8.28648, 83.21994226,  72.6150,   5.5179, 207.3851833,  2.4414696 },
        { "Sat 2000",   TE_BODY_SATURN, 2451545.0,  38.76603,  12.61628,  38.76542,  12.61477, 71.96302419, 119.9974,   5.3163,  40.3956640, -2.4448600 },
        { "Sat 2025",   TE_BODY_SATURN, 2460676.5, 346.19337,  -8.05033, 346.51633,  -7.91678, 83.37801514,  63.7281,   5.2540, 344.5239971, -1.9775648 },
        { "Sat 2200",   TE_BODY_SATURN, 2524593.5, 328.01263, -14.40896, 330.71609, -13.45068, 86.95920340,  47.7428,   4.2520, 328.0527913, -1.4006567 }
    };

    size_t i;
    double max_icrf_as = 0.0, max_app_modern_as = 0.0, max_ecl_modern_as = 0.0;

    printf("Testing against 23 official NASA/JPL Horizons rows (%s)...\n", eph_label);

    for (i = 0; i < sizeof(k_refs) / sizeof(k_refs[0]); ++i) {
        const HorizonsRef *ref = &k_refs[i];
        double jed_tdb = te_astro_tt_to_tdb(ref->jd_tt);
        TeAstroPlace p_icrf, p_app, p_ecl;
        int is_deep = (ref->jd_tt < 1000000.0); /* 3000 BC: IAU76/2000 vs Vondrak 2011 */
        /*
         * Horizons prints RA/Dec to 0.00001 deg (~0.036").
         * For DE441.eph: ICRF matches within ~0.15", modern apparent/ecliptic
         * within ~1.0" (small IAU 1980 vs IAU 2000A nutation difference).
         * For TE441p.bin: analytical Poisson series adds < 4" max.
         * At 3000 BC, Horizons's polynomial precession vs Vondrak 2011 differs
         * by ~10"-60" while ICRF astrometric positions remain exact!
         */
        double icrf_tol_as = is_de441 ? 0.5 : 8.0;
        double app_tol_as  = is_deep ? 120.0 : (is_de441 ? 2.0 : 8.0);
        double lt_tol_sec  = is_de441 ? 0.02 : 0.5;
        double dra_as, ddec_as, err_as;

        CHECK(te_astro_geocentric_place(eph, ref->body, jed_tdb, TE_ASTRO_FRAME_ICRF, &p_icrf) == TE_OK, ref->label);
        CHECK(te_astro_geocentric_place(eph, ref->body, jed_tdb, TE_ASTRO_FRAME_TRUE_EQU, &p_app) == TE_OK, ref->label);
        CHECK(te_astro_geocentric_place(eph, ref->body, jed_tdb, TE_ASTRO_FRAME_TRUE_ECL, &p_ecl) == TE_OK, ref->label);

        /* 1. Astrometric ICRF RA & Dec */
        dra_as  = fabs(wrap_deg_diff(p_icrf.lon_rad * TE_ASTRO_RAD2DEG, ref->icrf_ra_deg)) * 3600.0 * cos(ref->icrf_dec_deg * TE_ASTRO_DEG2RAD);
        ddec_as = fabs(p_icrf.lat_rad * TE_ASTRO_RAD2DEG - ref->icrf_dec_deg) * 3600.0;
        err_as  = sqrt(dra_as * dra_as + ddec_as * ddec_as);
        if (err_as > max_icrf_as) { max_icrf_as = err_as; }
        CHECK_NEAR(err_as, 0.0, icrf_tol_as, ref->label);

        /* 2. Apparent True Equator & Equinox of Date RA & Dec */
        dra_as  = fabs(wrap_deg_diff(p_app.lon_rad * TE_ASTRO_RAD2DEG, ref->app_ra_deg)) * 3600.0 * cos(ref->app_dec_deg * TE_ASTRO_DEG2RAD);
        ddec_as = fabs(p_app.lat_rad * TE_ASTRO_RAD2DEG - ref->app_dec_deg) * 3600.0;
        err_as  = sqrt(dra_as * dra_as + ddec_as * ddec_as);
        if (!is_deep && err_as > max_app_modern_as) { max_app_modern_as = err_as; }
        CHECK_NEAR(err_as, 0.0, app_tol_as, ref->label);

        /* 3. Apparent True Ecliptic & Equinox of Date Lon & Lat */
        dra_as  = fabs(wrap_deg_diff(p_ecl.lon_rad * TE_ASTRO_RAD2DEG, ref->ecl_lon_deg)) * 3600.0 * cos(ref->ecl_lat_deg * TE_ASTRO_DEG2RAD);
        ddec_as = fabs(p_ecl.lat_rad * TE_ASTRO_RAD2DEG - ref->ecl_lat_deg) * 3600.0;
        err_as  = sqrt(dra_as * dra_as + ddec_as * ddec_as);
        if (!is_deep && err_as > max_ecl_modern_as) { max_ecl_modern_as = err_as; }
        CHECK_NEAR(err_as, 0.0, app_tol_as, ref->label);

        /* 4. One-way light-time */
        CHECK_NEAR(p_icrf.lt_sec, ref->lt_min * 60.0, lt_tol_sec, ref->label);

        /* 5. Phase angle (S-T-O) & solar elongation (S-O-T) for non-Sun targets */
        if (ref->body != TE_BODY_SUN) {
            double pos_lt[3], r_earth[3], r_sun[3], r_targ_sun[3];
            double lt_s;
            TeAstroPhase ph;
            CHECK(te_astro_light_time(eph, ref->body, TE_BODY_EARTH_SSB, jed_tdb, pos_lt, &lt_s) == TE_OK, ref->label);
            CHECK(te_eval_body(eph, TE_BODY_EARTH_SSB, jed_tdb, r_earth, NULL) == TE_OK, ref->label);
            CHECK(te_eval_body(eph, TE_BODY_SUN, jed_tdb, r_sun, NULL) == TE_OK, ref->label);
            /* Target-from-Sun at emission time = (Earth - Sun) + (Target(t-lt) - Earth(t)) */
            r_targ_sun[0] = (r_earth[0] - r_sun[0]) + pos_lt[0];
            r_targ_sun[1] = (r_earth[1] - r_sun[1]) + pos_lt[1];
            r_targ_sun[2] = (r_earth[2] - r_sun[2]) + pos_lt[2];
            CHECK(te_astro_phase_geometry(pos_lt, r_targ_sun, &ph) == TE_OK, ref->label);
            CHECK_NEAR(ph.elongation_rad * TE_ASTRO_RAD2DEG, ref->sot_deg, 0.02, ref->label);
            CHECK_NEAR(ph.phase_rad * TE_ASTRO_RAD2DEG, ref->sto_deg, 0.02, ref->label);
        }
    }

    printf("  [%s] Max Horizons residuals (1600-2200): ICRF=%.3f\", AppEqu=%.3f\", TrueEcl=%.3f\"\n",
           eph_label, max_icrf_as, max_app_modern_as, max_ecl_modern_as);
}

int main(int argc, char **argv)
{
    const char *repo_dir = (argc > 1) ? argv[1] : ".";
    char path[1024];
    TeEph eph, de441;
    int rc;

    snprintf(path, sizeof(path), "%s/data/TE441p.bin", repo_dir);
    rc = te_open(path, TE_LOAD_AUTO, &eph);
    if (rc != TE_OK) {
        fprintf(stderr, "Failed to open %s: %s\n", path, te_status_name(rc));
        return 1;
    }

    test_time_and_calendar();
    test_frames_and_precession(&eph);
    test_place_and_geometry(&eph);
    test_keplerian_elements(&eph);
    test_jpl_horizons_reference(&eph, "TE441p.bin", 0);

    te_close(&eph);

    /* When TE441c.bin is present locally, verify tight sub-arcsecond Horizons agreement */
    snprintf(path, sizeof(path), "%s/data/TE441c.bin", repo_dir);
    if (te_open(path, TE_LOAD_STREAM, &de441) == TE_OK) {
        test_jpl_horizons_reference(&de441, "TE441c.bin", 1);
        te_close(&de441);
    }

    /* When official DE441.eph is present locally, verify tight sub-arcsecond Horizons agreement */
    snprintf(path, sizeof(path), "%s/DE441.eph", repo_dir);
    if (te_open(path, TE_LOAD_STREAM, &de441) == TE_OK) {
        test_jpl_horizons_reference(&de441, "DE441.eph", 1);
        te_close(&de441);
    }

    if (g_failures > 0) {
        fprintf(stderr, "\nte441_astro test suite FAILED with %d failure(s).\n", g_failures);
        return 1;
    }
    printf("\nAll te441_astro verification tests PASSED!\n");
    return 0;
}
