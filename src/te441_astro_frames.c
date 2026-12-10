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
 * te441_astro_frames.c
 * ====================
 * 3x3 rotation matrices, Cartesian <-> Spherical conversions, fixed J2000
 * Ecliptic/Galactic frames, Vondrak et al. (2011/2012) long-term precession
 * (+/-200,000 yr), Earth nutation matrix, and DE441 Lunar PA / ME /
 * selenographic coordinate transforms.
 */

#include "te441_astro.h"

#include <math.h>
#include <stddef.h>

/* =========================================================================
 * Internal helpers
 * ========================================================================= */

/* Standard right-handed frame rotation matrices R_x, R_y, R_z */
static void rot_x(double angle_rad, double m[3][3])
{
    double c = cos(angle_rad);
    double s = sin(angle_rad);
    m[0][0] = 1.0; m[0][1] =  0.0; m[0][2] = 0.0;
    m[1][0] = 0.0; m[1][1] =    c; m[1][2] =   s;
    m[2][0] = 0.0; m[2][1] =   -s; m[2][2] =   c;
}

static void rot_y(double angle_rad, double m[3][3])
{
    double c = cos(angle_rad);
    double s = sin(angle_rad);
    m[0][0] =   c; m[0][1] = 0.0; m[0][2] =  -s;
    m[1][0] = 0.0; m[1][1] = 1.0; m[1][2] = 0.0;
    m[2][0] =   s; m[2][1] = 0.0; m[2][2] =   c;
}

static void rot_z(double angle_rad, double m[3][3])
{
    double c = cos(angle_rad);
    double s = sin(angle_rad);
    m[0][0] =   c; m[0][1] =   s; m[0][2] = 0.0;
    m[1][0] =  -s; m[1][1] =   c; m[1][2] = 0.0;
    m[2][0] = 0.0; m[2][1] = 0.0; m[2][2] = 1.0;
}

static void vec3_cross(const double a[3], const double b[3], double out[3])
{
    double x = a[1] * b[2] - a[2] * b[1];
    double y = a[2] * b[0] - a[0] * b[2];
    double z = a[0] * b[1] - a[1] * b[0];
    out[0] = x;
    out[1] = y;
    out[2] = z;
}

static double vec3_dot(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static double vec3_norm(const double v[3])
{
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

/* IAU 2006 / Vondrak 2011 ICRS -> J2000 Mean Equator frame bias matrix */
static void icrs_frame_bias_matrix(double b[3][3])
{
    /* Frame bias angles (arcseconds): dx0, dy0, dra0 */
    const double dx0  = -0.0166170 * TE_ASTRO_ARCSEC2RAD;
    const double dy0  = -0.0068192 * TE_ASTRO_ARCSEC2RAD;
    const double dra0 = -0.01460   * TE_ASTRO_ARCSEC2RAD;
    double rx[3][3], ry[3][3], rz[3][3], tmp[3][3];

    rot_z(dra0, rz);
    rot_y(dx0, ry);
    rot_x(-dy0, rx);
    te_astro_mat3_mul(ry, rz, tmp);
    te_astro_mat3_mul(rx, tmp, b);
}

/* =========================================================================
 * 3x3 Matrix operations
 * ========================================================================= */

void te_astro_mat3_mul_vec(const double m[3][3], const double v[3], double out[3])
{
    double x = m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2];
    double y = m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2];
    double z = m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2];
    out[0] = x;
    out[1] = y;
    out[2] = z;
}

void te_astro_mat3_tmul_vec(const double m[3][3], const double v[3], double out[3])
{
    double x = m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2];
    double y = m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2];
    double z = m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2];
    out[0] = x;
    out[1] = y;
    out[2] = z;
}

void te_astro_mat3_mul(const double a[3][3], const double b[3][3], double out[3][3])
{
    double tmp[3][3];
    int i, j;
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            tmp[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            out[i][j] = tmp[i][j];
        }
    }
}

/* =========================================================================
 * Cartesian <-> Spherical
 * ========================================================================= */

int te_astro_cart_to_sph(const double pos[3], const double vel[3], TeAstroSpherical *out)
{
    double x, y, z, rho2, rho, r2, r, lon;

    if (!pos || !out) {
        return TE_ERR_INVALID;
    }
    x = pos[0];
    y = pos[1];
    z = pos[2];
    if (!isfinite(x) || !isfinite(y) || !isfinite(z)) {
        return TE_ERR_INVALID;
    }

    rho2 = x * x + y * y;
    r2   = rho2 + z * z;
    r    = sqrt(r2);
    rho  = sqrt(rho2);

    lon = (rho > 0.0) ? atan2(y, x) : 0.0;
    if (lon < 0.0) {
        lon += TE_ASTRO_TWOPI;
    }

    out->lon_rad   = lon;
    out->lat_rad   = (r > 0.0) ? atan2(z, rho) : 0.0;
    out->r         = r;
    out->dlon_rads = 0.0;
    out->dlat_rads = 0.0;
    out->dr_s      = 0.0;

    if (vel) {
        double vx = vel[0], vy = vel[1], vz = vel[2];
        if (!isfinite(vx) || !isfinite(vy) || !isfinite(vz)) {
            return TE_ERR_INVALID;
        }
        if (r > 0.0) {
            out->dr_s = (x * vx + y * vy + z * vz) / r;
        }
        if (rho2 > 0.0) {
            out->dlon_rads = (x * vy - y * vx) / rho2;
            if (r2 > 0.0) {
                out->dlat_rads = (rho2 * vz - z * (x * vx + y * vy)) / (r2 * rho);
            }
        }
    }
    return TE_OK;
}

int te_astro_sph_to_cart(const TeAstroSpherical *sph, double pos[3], double vel[3])
{
    double clat, slat, clon, slon;

    if (!sph || !pos) {
        return TE_ERR_INVALID;
    }
    if (!isfinite(sph->lon_rad) || !isfinite(sph->lat_rad) || !isfinite(sph->r) ||
        sph->r < 0.0) {
        return TE_ERR_INVALID;
    }

    clat = cos(sph->lat_rad);
    slat = sin(sph->lat_rad);
    clon = cos(sph->lon_rad);
    slon = sin(sph->lon_rad);

    pos[0] = sph->r * clat * clon;
    pos[1] = sph->r * clat * slon;
    pos[2] = sph->r * slat;

    if (vel) {
        double dr = sph->dr_s;
        double dl = sph->dlon_rads;
        double db = sph->dlat_rads;
        double r  = sph->r;
        if (!isfinite(dr) || !isfinite(dl) || !isfinite(db)) {
            return TE_ERR_INVALID;
        }
        vel[0] = dr * clat * clon - r * slat * clon * db - r * clat * slon * dl;
        vel[1] = dr * clat * slon - r * slat * slon * db + r * clat * clon * dl;
        vel[2] = dr * slat        + r * clat * db;
    }
    return TE_OK;
}

/* =========================================================================
 * Fixed J2000 Ecliptic & Galactic frames
 * ========================================================================= */

void te_astro_icrf_to_j2000_ecl_matrix(double mat[3][3])
{
    /* IAU 2006 J2000.0 mean obliquity (84381.406") + ICRS frame bias */
    const double eps0 = 84381.406 * TE_ASTRO_ARCSEC2RAD;
    double rx[3][3], bias[3][3];

    icrs_frame_bias_matrix(bias);
    rot_x(eps0, rx);
    te_astro_mat3_mul(rx, bias, mat);
}

void te_astro_icrf_to_galactic_matrix(double mat[3][3])
{
    /* Standard Hipparcos / IAU 1958 ICRS -> Galactic rotation matrix */
    mat[0][0] = -0.054875560416215368492398900454;
    mat[0][1] = -0.873437090234885048760383168409;
    mat[0][2] = -0.483835015548713226831774175116;

    mat[1][0] =  0.494109427875583673525222371358;
    mat[1][1] = -0.444829629960011178146614061616;
    mat[1][2] =  0.746982244497218890527388004556;

    mat[2][0] = -0.867666149019004701181616534570;
    mat[2][1] = -0.198076373431201528180486091412;
    mat[2][2] =  0.455983776175066922272100478348;
}

/* =========================================================================
 * Vondrak, Capitaine & Wallace (2011) + Corrigendum (2012)
 * Long-Term Precession (A&A 534, A22 & A&A 541, C1), valid +/-200,000 yr
 * ========================================================================= */

/* Ecliptic pole unit vector in J2000.0 mean equator & equinox frame */
static void vondrak_ecliptic_pole(double t_centuries, double vec[3])
{
    static const double k_pqpol[2][4] = {
        {  5851.607687, -0.1189000, -0.00028913,  0.000000101 }, /* P_A */
        { -1600.886300,  1.1689818, -0.00000020, -0.000000437 }  /* Q_A */
    };
    static const double k_pqper[8][5] = {
        /* Period(cy),    P_cos,         Q_cos,         P_sin,         Q_sin */
        {  708.15, -5486.751211,  -684.661560,   667.666730, -5523.863691 },
        { 2309.00,   -17.127623,  2446.283880, -2354.886252,  -549.747450 },
        { 1620.00,  -617.517403,   399.671049,  -428.152441,  -310.998056 },
        {  492.20,   413.442940,  -356.652376,   376.202861,   421.535876 },
        { 1183.00,    78.614193,  -186.387003,   184.778874,   -36.776172 },
        {  622.00,  -180.732815,  -316.800070,   335.321713,  -145.278396 },
        {  882.00,   -87.676083,   198.296701,  -185.138669,   -34.744450 },
        {  547.00,    46.140315,   101.135679,  -120.972830,    22.885731 }
    };
    /* Obliquity of the ecliptic at J2000.0 (IAU 2006) */
    const double eps0 = 84381.406 * TE_ASTRO_ARCSEC2RAD;
    double p, q, z, w, s, c;
    int i;

    p = ((k_pqpol[0][3] * t_centuries + k_pqpol[0][2]) * t_centuries + k_pqpol[0][1]) * t_centuries + k_pqpol[0][0];
    q = ((k_pqpol[1][3] * t_centuries + k_pqpol[1][2]) * t_centuries + k_pqpol[1][1]) * t_centuries + k_pqpol[1][0];

    for (i = 0; i < 8; ++i) {
        double arg = TE_ASTRO_TWOPI * t_centuries / k_pqper[i][0];
        s = sin(arg);
        c = cos(arg);
        p += k_pqper[i][1] * c + k_pqper[i][3] * s;
        q += k_pqper[i][2] * c + k_pqper[i][4] * s;
    }

    p *= TE_ASTRO_ARCSEC2RAD;
    q *= TE_ASTRO_ARCSEC2RAD;

    w = 1.0 - p * p - q * q;
    z = (w > 0.0) ? sqrt(w) : 0.0;

    s = sin(eps0);
    c = cos(eps0);
    vec[0] = p;
    vec[1] = -q * c - z * s;
    vec[2] = -q * s + z * c;
}

/* Equator pole unit vector in J2000.0 mean equator & equinox frame */
static void vondrak_equator_pole(double t_centuries, double vec[3])
{
    static const double k_xypol[2][4] = {
        {   5453.282155,  0.4252841, -0.00037173, -0.000000152 }, /* X_A */
        { -73750.930350, -0.7675452, -0.00018725,  0.000000231 }  /* Y_A */
    };
    static const double k_xyper[14][5] = {
        /* Period(cy),    X_cos,         Y_cos,         X_sin,         Y_sin */
        {  256.75,  -819.940624,  75004.344875,  81491.287984,  1558.515853 },
        {  708.15, -8444.676815,    624.033993,    787.163481,  7774.939698 },
        {  274.20,  2600.009459,   1251.136893,   1251.296102, -2219.534038 },
        {  241.45,  2755.175630,  -1102.212834,  -1257.950837, -2523.969396 },
        { 2309.00,  -167.659835,  -2660.664980,  -2966.799730,   247.850422 },
        {  492.20,   871.855056,    699.291817,    639.744522,  -846.485643 },
        {  396.10,    44.769698,    153.167220,    131.600209, -1393.124055 },
        {  288.90,  -512.313065,   -950.865637,   -445.040117,   368.526116 },
        {  231.10,  -819.415595,    499.754645,    584.522874,   749.045012 },
        { 1610.00,  -538.071099,   -145.188210,    -89.756563,   444.704518 },
        {  620.00,  -189.793622,    558.116553,    524.429630,   235.934465 },
        {  157.87,  -402.922932,    -23.923029,    -13.549067,   374.049623 },
        {  220.30,   179.516345,   -165.405086,   -210.157124,  -171.330180 },
        { 1200.00,    -9.814756,      9.344131,    -44.919798,   -22.899655 }
    };
    double x, y, w;
    int i;

    x = ((k_xypol[0][3] * t_centuries + k_xypol[0][2]) * t_centuries + k_xypol[0][1]) * t_centuries + k_xypol[0][0];
    y = ((k_xypol[1][3] * t_centuries + k_xypol[1][2]) * t_centuries + k_xypol[1][1]) * t_centuries + k_xypol[1][0];

    for (i = 0; i < 14; ++i) {
        double arg = TE_ASTRO_TWOPI * t_centuries / k_xyper[i][0];
        double s = sin(arg);
        double c = cos(arg);
        x += k_xyper[i][1] * c + k_xyper[i][3] * s;
        y += k_xyper[i][2] * c + k_xyper[i][4] * s;
    }

    x *= TE_ASTRO_ARCSEC2RAD;
    y *= TE_ASTRO_ARCSEC2RAD;

    w = 1.0 - x * x - y * y;
    vec[0] = x;
    vec[1] = y;
    vec[2] = (w > 0.0) ? sqrt(w) : 0.0;
}

double te_astro_obliquity_mean(double jed)
{
    double t = (jed - TE_ASTRO_J2000_JD) / 36525.0;
    double pecl[3], pequ[3], eqx[3];

    vondrak_ecliptic_pole(t, pecl);
    vondrak_equator_pole(t, pequ);
    vec3_cross(pequ, pecl, eqx);
    return atan2(vec3_norm(eqx), vec3_dot(pequ, pecl));
}

void te_astro_precession_equ_matrix(double jed, double mat[3][3])
{
    double t = (jed - TE_ASTRO_J2000_JD) / 36525.0;
    double pecl[3], pequ[3], eqx[3], y_axis[3];
    double norm;
    double p[3][3], bias[3][3];
    int i;

    vondrak_ecliptic_pole(t, pecl);
    vondrak_equator_pole(t, pequ);

    /* Mean equinox of date x = normalize(pequ x pecl) */
    vec3_cross(pequ, pecl, eqx);
    norm = vec3_norm(eqx);
    if (norm > 0.0) {
        eqx[0] /= norm;
        eqx[1] /= norm;
        eqx[2] /= norm;
    }
    vec3_cross(pequ, eqx, y_axis);

    for (i = 0; i < 3; ++i) {
        p[0][i] = eqx[i];
        p[1][i] = y_axis[i];
        p[2][i] = pequ[i];
    }

    icrs_frame_bias_matrix(bias);
    te_astro_mat3_mul(p, bias, mat);
}

void te_astro_precession_ecl_matrix(double jed, double mat[3][3])
{
    double t = (jed - TE_ASTRO_J2000_JD) / 36525.0;
    double pecl[3], pequ[3], eqx[3], y_axis[3];
    double norm;
    double p[3][3], bias[3][3];
    int i;

    vondrak_ecliptic_pole(t, pecl);
    vondrak_equator_pole(t, pequ);

    /* Mean equinox of date x = normalize(pequ x pecl) */
    vec3_cross(pequ, pecl, eqx);
    norm = vec3_norm(eqx);
    if (norm > 0.0) {
        eqx[0] /= norm;
        eqx[1] /= norm;
        eqx[2] /= norm;
    }
    vec3_cross(pecl, eqx, y_axis);

    for (i = 0; i < 3; ++i) {
        p[0][i] = eqx[i];
        p[1][i] = y_axis[i];
        p[2][i] = pecl[i];
    }

    icrs_frame_bias_matrix(bias);
    te_astro_mat3_mul(p, bias, mat);
}

/* =========================================================================
 * Nutation Matrix
 * ========================================================================= */

void te_astro_nutation_matrix(double dpsi_rad,
                              double deps_rad,
                              double eps_mean_rad,
                              double mat[3][3])
{
    double r1[3][3], r2[3][3], r3[3][3], tmp[3][3];

    rot_x(eps_mean_rad, r1);
    rot_z(-dpsi_rad, r2);
    rot_x(-(eps_mean_rad + deps_rad), r3);
    te_astro_mat3_mul(r2, r1, tmp);
    te_astro_mat3_mul(r3, tmp, mat);
}

int te_astro_icrf_to_true_equ_matrix(TeEph *eph, double jed, double mat[3][3])
{
    double nut_rad[2];
    double eps_mean;
    double p[3][3], n[3][3];
    int rc;

    if (!eph || !mat) {
        return TE_ERR_INVALID;
    }
    rc = te_eval_nutation(eph, jed, nut_rad, NULL);
    if (rc != TE_OK) {
        return rc;
    }

    eps_mean = te_astro_obliquity_mean(jed);
    te_astro_precession_equ_matrix(jed, p);
    te_astro_nutation_matrix(nut_rad[0], nut_rad[1], eps_mean, n);
    te_astro_mat3_mul(n, p, mat);
    return TE_OK;
}

/* =========================================================================
 * DE441 Lunar Principal Axes (PA), Mean Earth (ME) & Selenographic
 * ========================================================================= */

void te_astro_libration_to_pa_matrix(const double libr_rad[3], double mat[3][3])
{
    /* 3-1-3 Euler sequence: M(ICRF -> PA) = R_z(psi) * R_x(theta) * R_z(phi) */
    double rz1[3][3], rx[3][3], rz2[3][3], tmp[3][3];

    rot_z(libr_rad[0], rz1);
    rot_x(libr_rad[1], rx);
    rot_z(libr_rad[2], rz2);
    te_astro_mat3_mul(rx, rz1, tmp);
    te_astro_mat3_mul(rz2, tmp, mat);
}

void te_astro_pa_to_me_matrix(double mat[3][3])
{
    /*
     * Park et al. (2021) DE440/DE441 constant PA -> ME frame rotation:
     *   r_ME = R_x(-0.285") * R_y(-78.580") * R_z(-67.573") * r_PA
     */
    const double ax = -0.285  * TE_ASTRO_ARCSEC2RAD;
    const double ay = -78.580 * TE_ASTRO_ARCSEC2RAD;
    const double az = -67.573 * TE_ASTRO_ARCSEC2RAD;
    double rx[3][3], ry[3][3], rz[3][3], tmp[3][3];

    rot_z(az, rz);
    rot_y(ay, ry);
    rot_x(ax, rx);
    te_astro_mat3_mul(ry, rz, tmp);
    te_astro_mat3_mul(rx, tmp, mat);
}

int te_astro_selenographic_to_me(double lat_rad,
                                 double lon_rad,
                                 double alt_km,
                                 double radius_km,
                                 double pos_me_km[3])
{
    double r, clat;

    if (!pos_me_km || !isfinite(lat_rad) || !isfinite(lon_rad) ||
        !isfinite(alt_km) || !isfinite(radius_km) || radius_km <= 0.0) {
        return TE_ERR_INVALID;
    }

    r = radius_km + alt_km;
    if (r < 0.0) {
        return TE_ERR_INVALID;
    }

    clat = cos(lat_rad);
    pos_me_km[0] = r * clat * cos(lon_rad);
    pos_me_km[1] = r * clat * sin(lon_rad);
    pos_me_km[2] = r * sin(lat_rad);
    return TE_OK;
}

int te_astro_me_to_selenographic(const double pos_me_km[3],
                                 double radius_km,
                                 double *lat_rad,
                                 double *lon_rad,
                                 double *alt_km)
{
    double x, y, z, rho, r;

    if (!pos_me_km || !isfinite(radius_km) || radius_km <= 0.0) {
        return TE_ERR_INVALID;
    }
    x = pos_me_km[0];
    y = pos_me_km[1];
    z = pos_me_km[2];
    if (!isfinite(x) || !isfinite(y) || !isfinite(z)) {
        return TE_ERR_INVALID;
    }

    rho = sqrt(x * x + y * y);
    r   = sqrt(rho * rho + z * z);

    if (lat_rad) {
        *lat_rad = (r > 0.0) ? atan2(z, rho) : 0.0;
    }
    if (lon_rad) {
        /* Selenographic east longitude in [-pi, pi] */
        *lon_rad = (rho > 0.0) ? atan2(y, x) : 0.0;
    }
    if (alt_km) {
        *alt_km = r - radius_km;
    }
    return TE_OK;
}
