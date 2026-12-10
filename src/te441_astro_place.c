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
 * te441_astro_place.c
 * ===================
 * Iterative light-time correction, general-relativistic solar light
 * deflection, special-relativistic annual aberration, geocentric astrometric
 * and apparent place, angular separation, and phase/elongation geometry.
 */

#include "te441_astro.h"

#include <math.h>
#include <stddef.h>

static double vec3_dot(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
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

static double vec3_norm(const double v[3])
{
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

static int vec3_is_finite(const double v[3])
{
    return isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]);
}

static int is_trajectory_body(TeBodyId id)
{
    return (id >= TE_BODY_MERCURY && id <= TE_BODY_SUN) ||
           (id >= TE_BODY_EARTH_SSB && id <= TE_BODY_SSB);
}

static double get_clight_kms(const TeEph *eph)
{
    double clight = DE441_CONST_CLIGHT;
    if (eph && te_const_find(eph, "CLIGHT", &clight) == TE_OK &&
        isfinite(clight) && clight > 0.0) {
        return clight;
    }
    return DE441_CONST_CLIGHT;
}

static double get_gms_km3s2(const TeEph *eph)
{
    double gms_au3d2 = DE441_CONST_GMS;
    double au_km = (eph && eph->info.au_km > 0.0) ? eph->info.au_km : TE441_DE441_AU_KM;
    if (eph && te_const_find(eph, "GMS", &gms_au3d2) != TE_OK) {
        gms_au3d2 = DE441_CONST_GMS;
    }
    return te_astro_gm_from_au3day2(gms_au3d2, au_km);
}

int te_astro_light_time(TeEph *eph,
                        TeBodyId target,
                        TeBodyId observer,
                        double jed,
                        double pos_km[3],
                        double *lt_sec)
{
    double clight_kms;
    double r_obs[3], r_targ[3], diff[3];
    double lt_s = 0.0;
    double prev_lt_s;
    int iter, rc;

    if (!eph || !pos_km || !isfinite(jed)) {
        return TE_ERR_INVALID;
    }
    if (!is_trajectory_body(target) || !is_trajectory_body(observer)) {
        return TE_ERR_INVALID;
    }
    if (target == TE_BODY_MOON_GEO || observer == TE_BODY_MOON_GEO) {
        return TE_ERR_INVALID;
    }

    if (target == observer) {
        pos_km[0] = 0.0;
        pos_km[1] = 0.0;
        pos_km[2] = 0.0;
        if (lt_sec) {
            *lt_sec = 0.0;
        }
        return TE_OK;
    }

    clight_kms = get_clight_kms(eph);

    if (te_has_body(eph, observer) && te_has_body(eph, target)) {
        rc = te_eval_body(eph, observer, jed, r_obs, NULL);
        if (rc != TE_OK) {
            return rc;
        }
        for (iter = 0; iter < 8; ++iter) {
            double t_emit = jed - (lt_s / TE_ASTRO_SECONDS_PER_DAY);
            rc = te_eval_body(eph, target, t_emit, r_targ, NULL);
            if (rc != TE_OK) {
                return rc;
            }
            diff[0] = r_targ[0] - r_obs[0];
            diff[1] = r_targ[1] - r_obs[1];
            diff[2] = r_targ[2] - r_obs[2];
            prev_lt_s = lt_s;
            lt_s = vec3_norm(diff) / clight_kms;
            if (fabs(lt_s - prev_lt_s) <= 1.0e-9) {
                break;
            }
        }
    } else {
        /* Fallback for standalone moon.bin / moon_poisson.bin (Earth <-> Moon) */
        for (iter = 0; iter < 8; ++iter) {
            double t_emit = jed - (lt_s / TE_ASTRO_SECONDS_PER_DAY);
            rc = te_eval_relative(eph, target, observer, t_emit, diff, NULL);
            if (rc != TE_OK) {
                return rc;
            }
            prev_lt_s = lt_s;
            lt_s = vec3_norm(diff) / clight_kms;
            if (fabs(lt_s - prev_lt_s) <= 1.0e-9) {
                break;
            }
        }
    }

    pos_km[0] = diff[0];
    pos_km[1] = diff[1];
    pos_km[2] = diff[2];
    if (lt_sec) {
        *lt_sec = lt_s;
    }
    return TE_OK;
}

int te_astro_light_deflection(const double target_from_obs_km[3],
                              const double obs_from_sun_km[3],
                              double gms_km3s2,
                              double out_unit[3])
{
    double p_norm, e_norm, q_norm;
    double p_hat[3], e_hat[3], q_vec[3], q_hat[3];
    double p_dot_q, e_dot_p, q_dot_e, denom, fac, rs_km;
    double res[3], res_norm;
    int i;

    if (!target_from_obs_km || !obs_from_sun_km || !out_unit) {
        return TE_ERR_INVALID;
    }
    if (!vec3_is_finite(target_from_obs_km) || !vec3_is_finite(obs_from_sun_km)) {
        return TE_ERR_INVALID;
    }

    p_norm = vec3_norm(target_from_obs_km);
    if (p_norm <= 0.0) {
        return TE_ERR_INVALID;
    }
    for (i = 0; i < 3; ++i) {
        p_hat[i] = target_from_obs_km[i] / p_norm;
    }

    if (gms_km3s2 <= 0.0) {
        gms_km3s2 = te_astro_gm_from_au3day2(DE441_CONST_GMS, TE441_DE441_AU_KM);
    }

    e_norm = vec3_norm(obs_from_sun_km);
    for (i = 0; i < 3; ++i) {
        q_vec[i] = obs_from_sun_km[i] + target_from_obs_km[i];
    }
    q_norm = vec3_norm(q_vec);

    /* Skip deflection if target or observer is effectively at the Sun */
    if (e_norm < 1.0e3 || q_norm < 1.0e3) {
        out_unit[0] = p_hat[0];
        out_unit[1] = p_hat[1];
        out_unit[2] = p_hat[2];
        return TE_OK;
    }

    for (i = 0; i < 3; ++i) {
        e_hat[i] = obs_from_sun_km[i] / e_norm;
        q_hat[i] = q_vec[i] / q_norm;
    }

    p_dot_q = vec3_dot(p_hat, q_hat);
    e_dot_p = vec3_dot(e_hat, p_hat);
    q_dot_e = vec3_dot(q_hat, e_hat);

    /* Guard against zero denominator when target is directly behind the Sun */
    denom = 1.0 + q_dot_e;
    if (denom < 1.0e-5) {
        denom = 1.0e-5;
    }

    rs_km = 2.0 * gms_km3s2 / (DE441_CONST_CLIGHT * DE441_CONST_CLIGHT);
    fac = rs_km / (e_norm * denom);

    for (i = 0; i < 3; ++i) {
        res[i] = p_hat[i] + fac * (p_dot_q * e_hat[i] - e_dot_p * q_hat[i]);
    }
    res_norm = vec3_norm(res);
    out_unit[0] = res[0] / res_norm;
    out_unit[1] = res[1] / res_norm;
    out_unit[2] = res[2] / res_norm;
    return TE_OK;
}

int te_astro_aberration(const double dir_unit[3],
                        const double obs_vel_ssb_kms[3],
                        double out_unit[3])
{
    double p_norm, beta[3], b2, inv_gamma, p_dot_b, w, res[3], res_norm;
    int i;

    if (!dir_unit || !obs_vel_ssb_kms || !out_unit) {
        return TE_ERR_INVALID;
    }
    if (!vec3_is_finite(dir_unit) || !vec3_is_finite(obs_vel_ssb_kms)) {
        return TE_ERR_INVALID;
    }

    p_norm = vec3_norm(dir_unit);
    if (p_norm <= 0.0) {
        return TE_ERR_INVALID;
    }

    for (i = 0; i < 3; ++i) {
        beta[i] = obs_vel_ssb_kms[i] / DE441_CONST_CLIGHT;
    }
    b2 = vec3_dot(beta, beta);
    if (b2 >= 1.0) {
        return TE_ERR_INVALID;
    }
    inv_gamma = sqrt(1.0 - b2);

    p_dot_b = (dir_unit[0] * beta[0] + dir_unit[1] * beta[1] + dir_unit[2] * beta[2]) / p_norm;
    w = 1.0 + p_dot_b / (1.0 + inv_gamma);

    for (i = 0; i < 3; ++i) {
        res[i] = inv_gamma * (dir_unit[i] / p_norm) + w * beta[i];
    }
    res_norm = vec3_norm(res);
    out_unit[0] = res[0] / res_norm;
    out_unit[1] = res[1] / res_norm;
    out_unit[2] = res[2] / res_norm;
    return TE_OK;
}

int te_astro_geocentric_place(TeEph *eph,
                              TeBodyId target,
                              double jed,
                              TeAstroFrame frame,
                              TeAstroPlace *out)
{
    double pos_lt[3], lt_sec, dist_km;
    double dir[3];
    TeAstroSpherical sph;
    int rc;

    if (!eph || !out || !isfinite(jed)) {
        return TE_ERR_INVALID;
    }
    if (target == TE_BODY_EARTH_SSB || target == TE_BODY_MOON_GEO ||
        target == TE_BODY_NUTATION || target == TE_BODY_LIBRATION) {
        return TE_ERR_INVALID;
    }
    if (frame < TE_ASTRO_FRAME_ICRF || frame > TE_ASTRO_FRAME_TRUE_ECL) {
        return TE_ERR_INVALID;
    }

    rc = te_astro_light_time(eph, target, TE_BODY_EARTH_SSB, jed, pos_lt, &lt_sec);
    if (rc != TE_OK) {
        return rc;
    }

    dist_km = vec3_norm(pos_lt);
    if (dist_km <= 0.0) {
        return TE_ERR_INVALID;
    }
    dir[0] = pos_lt[0] / dist_km;
    dir[1] = pos_lt[1] / dist_km;
    dir[2] = pos_lt[2] / dist_km;

    if (frame != TE_ASTRO_FRAME_ICRF) {
        double r_earth[3], v_earth[3], r_sun[3], earth_from_sun[3];
        double mat[3][3];
        double gms_km3s2;

        rc = te_eval_body(eph, TE_BODY_EARTH_SSB, jed, r_earth, v_earth);
        if (rc != TE_OK) {
            return rc;
        }
        rc = te_eval_body(eph, TE_BODY_SUN, jed, r_sun, NULL);
        if (rc != TE_OK) {
            return rc;
        }
        earth_from_sun[0] = r_earth[0] - r_sun[0];
        earth_from_sun[1] = r_earth[1] - r_sun[1];
        earth_from_sun[2] = r_earth[2] - r_sun[2];

        gms_km3s2 = get_gms_km3s2(eph);
        rc = te_astro_light_deflection(pos_lt, earth_from_sun, gms_km3s2, dir);
        if (rc != TE_OK) {
            return rc;
        }
        rc = te_astro_aberration(dir, v_earth, dir);
        if (rc != TE_OK) {
            return rc;
        }

        switch (frame) {
        case TE_ASTRO_FRAME_MEAN_EQU:
            te_astro_precession_equ_matrix(jed, mat);
            te_astro_mat3_mul_vec(mat, dir, dir);
            break;
        case TE_ASTRO_FRAME_TRUE_EQU:
            rc = te_astro_icrf_to_true_equ_matrix(eph, jed, mat);
            if (rc != TE_OK) {
                return rc;
            }
            te_astro_mat3_mul_vec(mat, dir, dir);
            break;
        case TE_ASTRO_FRAME_MEAN_ECL:
            te_astro_precession_ecl_matrix(jed, mat);
            te_astro_mat3_mul_vec(mat, dir, dir);
            break;
        case TE_ASTRO_FRAME_TRUE_ECL: {
            double nut_rad[2];
            double c, s, x, y;
            rc = te_eval_nutation(eph, jed, nut_rad, NULL);
            if (rc != TE_OK) {
                return rc;
            }
            te_astro_precession_ecl_matrix(jed, mat);
            te_astro_mat3_mul_vec(mat, dir, dir);
            /* Rotate mean equinox of date -> true equinox of date: R_z(-dpsi) */
            c = cos(-nut_rad[0]);
            s = sin(-nut_rad[0]);
            x = c * dir[0] + s * dir[1];
            y = -s * dir[0] + c * dir[1];
            dir[0] = x;
            dir[1] = y;
            break;
        }
        default:
            return TE_ERR_INVALID;
        }
    }

    rc = te_astro_cart_to_sph(dir, NULL, &sph);
    if (rc != TE_OK) {
        return rc;
    }

    out->lon_rad     = sph.lon_rad;
    out->lat_rad     = sph.lat_rad;
    out->dist_km     = dist_km;
    out->lt_sec      = lt_sec;
    out->dir_unit[0] = dir[0];
    out->dir_unit[1] = dir[1];
    out->dir_unit[2] = dir[2];
    return TE_OK;
}

int te_astro_angular_sep(const double a[3], const double b[3], double *sep_rad)
{
    double na, nb, cross[3];

    if (!a || !b || !sep_rad) {
        return TE_ERR_INVALID;
    }
    if (!vec3_is_finite(a) || !vec3_is_finite(b)) {
        return TE_ERR_INVALID;
    }
    na = vec3_norm(a);
    nb = vec3_norm(b);
    if (na <= 0.0 || nb <= 0.0) {
        return TE_ERR_INVALID;
    }

    vec3_cross(a, b, cross);
    *sep_rad = atan2(vec3_norm(cross), vec3_dot(a, b));
    return TE_OK;
}

int te_astro_phase_geometry(const double target_from_obs_km[3],
                            const double target_from_sun_km[3],
                            TeAstroPhase *out)
{
    double sun_from_obs[3];
    double phase_rad, elong_rad;
    int rc;

    if (!target_from_obs_km || !target_from_sun_km || !out) {
        return TE_ERR_INVALID;
    }

    rc = te_astro_angular_sep(target_from_obs_km, target_from_sun_km, &phase_rad);
    if (rc != TE_OK) {
        return rc;
    }

    /* Vector from observer to Sun = (target - obs) - (target - sun) */
    sun_from_obs[0] = target_from_obs_km[0] - target_from_sun_km[0];
    sun_from_obs[1] = target_from_obs_km[1] - target_from_sun_km[1];
    sun_from_obs[2] = target_from_obs_km[2] - target_from_sun_km[2];

    rc = te_astro_angular_sep(target_from_obs_km, sun_from_obs, &elong_rad);
    if (rc != TE_OK) {
        return rc;
    }

    out->phase_rad        = phase_rad;
    out->elongation_rad   = elong_rad;
    out->illuminated_frac = 0.5 * (1.0 + cos(phase_rad));
    return TE_OK;
}
