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
 * te441_astro_orbit.c
 * ===================
 * Osculating Keplerian elements <-> Cartesian state vectors (pos_km, vel_kms)
 * across elliptic, circular, equatorial, parabolic, and hyperbolic orbits,
 * plus DE441 GM unit conversion (AU^3/day^2 -> km^3/s^2).
 */

#include "te441_astro.h"

#include <math.h>
#include <stddef.h>

static double clamp_unit(double x)
{
    if (x > 1.0) {
        return 1.0;
    }
    if (x < -1.0) {
        return -1.0;
    }
    return x;
}

static double wrap_twopi(double angle)
{
    double r = fmod(angle, TE_ASTRO_TWOPI);
    if (r < 0.0) {
        r += TE_ASTRO_TWOPI;
    }
    return r;
}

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

double te_astro_gm_from_au3day2(double gm_au3day2, double au_km)
{
    double au = (au_km > 0.0) ? au_km : TE441_DE441_AU_KM;
    double au3 = au * au * au;
    double day2 = TE_ASTRO_SECONDS_PER_DAY * TE_ASTRO_SECONDS_PER_DAY;
    return gm_au3day2 * (au3 / day2);
}

int te_astro_rv_to_kepler(const double pos_km[3],
                          const double vel_kms[3],
                          double gm_km3s2,
                          TeAstroKepler *out)
{
    const double eps = 1.0e-10;
    double r, v2, rv, h_vec[3], h, n_vec[3], n;
    double e_vec[3], e, p, q, a;
    double inc, raan, argp, nu, mean_anom;
    int is_equatorial, is_circular;
    int i;

    if (!pos_km || !vel_kms || !out || !isfinite(gm_km3s2) || gm_km3s2 <= 0.0) {
        return TE_ERR_INVALID;
    }
    if (!isfinite(pos_km[0]) || !isfinite(pos_km[1]) || !isfinite(pos_km[2]) ||
        !isfinite(vel_kms[0]) || !isfinite(vel_kms[1]) || !isfinite(vel_kms[2])) {
        return TE_ERR_INVALID;
    }

    r  = vec3_norm(pos_km);
    v2 = vec3_dot(vel_kms, vel_kms);
    rv = vec3_dot(pos_km, vel_kms);
    if (r <= 0.0) {
        return TE_ERR_INVALID;
    }

    vec3_cross(pos_km, vel_kms, h_vec);
    h = vec3_norm(h_vec);
    if (h <= 0.0) {
        /* Degenerate rectilinear trajectory */
        return TE_ERR_INVALID;
    }

    /* Node vector n = k_hat x h = (-h_y, h_x, 0) */
    n_vec[0] = -h_vec[1];
    n_vec[1] =  h_vec[0];
    n_vec[2] =  0.0;
    n = sqrt(n_vec[0] * n_vec[0] + n_vec[1] * n_vec[1]);

    /* Eccentricity vector e = ((v^2 - mu/r) r - (r.v) v) / mu */
    for (i = 0; i < 3; ++i) {
        e_vec[i] = ((v2 - gm_km3s2 / r) * pos_km[i] - rv * vel_kms[i]) / gm_km3s2;
    }
    e = vec3_norm(e_vec);

    p = (h * h) / gm_km3s2;
    q = p / (1.0 + e);

    if (fabs(1.0 - e) <= eps) {
        a = HUGE_VAL;
    } else {
        a = p / (1.0 - e * e);
    }

    inc = acos(clamp_unit(h_vec[2] / h));

    is_equatorial = (n <= eps * h);
    is_circular   = (e <= eps);

    if (!is_equatorial && !is_circular) {
        raan = wrap_twopi(atan2(n_vec[1], n_vec[0]));
        argp = acos(clamp_unit(vec3_dot(n_vec, e_vec) / (n * e)));
        if (e_vec[2] < 0.0) {
            argp = TE_ASTRO_TWOPI - argp;
        }
        nu = acos(clamp_unit(vec3_dot(e_vec, pos_km) / (e * r)));
        if (rv < 0.0) {
            nu = TE_ASTRO_TWOPI - nu;
        }
    } else if (!is_equatorial && is_circular) {
        raan = wrap_twopi(atan2(n_vec[1], n_vec[0]));
        argp = 0.0;
        nu   = acos(clamp_unit(vec3_dot(n_vec, pos_km) / (n * r)));
        if (pos_km[2] < 0.0) {
            nu = TE_ASTRO_TWOPI - nu;
        }
    } else if (is_equatorial && !is_circular) {
        raan = 0.0;
        argp = wrap_twopi((h_vec[2] >= 0.0)
                          ? atan2(e_vec[1], e_vec[0])
                          : atan2(-e_vec[1], e_vec[0]));
        nu = acos(clamp_unit(vec3_dot(e_vec, pos_km) / (e * r)));
        if (rv < 0.0) {
            nu = TE_ASTRO_TWOPI - nu;
        }
    } else {
        /* Circular equatorial */
        raan = 0.0;
        argp = 0.0;
        nu   = wrap_twopi((h_vec[2] >= 0.0)
                          ? atan2(pos_km[1], pos_km[0])
                          : atan2(-pos_km[1], pos_km[0]));
    }

    /* Mean anomaly (elliptic, parabolic Barker D, or hyperbolic) */
    if (e < 1.0 - eps) {
        double half_nu = 0.5 * nu;
        double E = 2.0 * atan2(sqrt(1.0 - e) * sin(half_nu),
                               sqrt(1.0 + e) * cos(half_nu));
        mean_anom = wrap_twopi(E - e * sin(E));
    } else if (e <= 1.0 + eps) {
        double nu_signed = (nu > TE_ASTRO_PI) ? (nu - TE_ASTRO_TWOPI) : nu;
        double D = tan(0.5 * nu_signed);
        mean_anom = D + (D * D * D) / 3.0;
    } else {
        double nu_signed = (nu > TE_ASTRO_PI) ? (nu - TE_ASTRO_TWOPI) : nu;
        double tanh_half_H = sqrt((e - 1.0) / (e + 1.0)) * tan(0.5 * nu_signed);
        double H = 2.0 * atanh(clamp_unit(tanh_half_H));
        mean_anom = e * sinh(H) - H;
    }

    out->a_km          = a;
    out->q_km          = q;
    out->e             = e;
    out->inc_rad       = inc;
    out->raan_rad      = raan;
    out->argp_rad      = argp;
    out->nu_rad        = wrap_twopi(nu);
    out->mean_anom_rad = mean_anom;
    return TE_OK;
}

int te_astro_kepler_to_rv(const TeAstroKepler *elem,
                          double gm_km3s2,
                          double pos_km[3],
                          double vel_kms[3])
{
    double p, denom, r_mag, cnu, snu;
    double r_p, r_q;
    double cO, sO, ci, si, cw, sw;
    double P[3], Q[3];
    int i;

    if (!elem || !pos_km || !isfinite(gm_km3s2) || gm_km3s2 <= 0.0) {
        return TE_ERR_INVALID;
    }
    if (!isfinite(elem->q_km) || elem->q_km <= 0.0 ||
        !isfinite(elem->e) || elem->e < 0.0 ||
        !isfinite(elem->inc_rad) || !isfinite(elem->raan_rad) ||
        !isfinite(elem->argp_rad) || !isfinite(elem->nu_rad)) {
        return TE_ERR_INVALID;
    }

    p   = elem->q_km * (1.0 + elem->e);
    cnu = cos(elem->nu_rad);
    snu = sin(elem->nu_rad);
    denom = 1.0 + elem->e * cnu;
    if (denom <= 0.0) {
        /* True anomaly beyond hyperbolic asymptote */
        return TE_ERR_INVALID;
    }

    r_mag = p / denom;
    r_p   = r_mag * cnu;
    r_q   = r_mag * snu;

    cO = cos(elem->raan_rad);
    sO = sin(elem->raan_rad);
    ci = cos(elem->inc_rad);
    si = sin(elem->inc_rad);
    cw = cos(elem->argp_rad);
    sw = sin(elem->argp_rad);

    /* Perifocal unit basis vectors P and Q expressed in inertial frame */
    P[0] =  cO * cw - sO * sw * ci;
    P[1] =  sO * cw + cO * sw * ci;
    P[2] =  sw * si;

    Q[0] = -cO * sw - sO * cw * ci;
    Q[1] = -sO * sw + cO * cw * ci;
    Q[2] =  cw * si;

    for (i = 0; i < 3; ++i) {
        pos_km[i] = r_p * P[i] + r_q * Q[i];
    }

    if (vel_kms) {
        double v_fac = sqrt(gm_km3s2 / p);
        double v_p = -v_fac * snu;
        double v_q =  v_fac * (elem->e + cnu);
        for (i = 0; i < 3; ++i) {
            vel_kms[i] = v_p * P[i] + v_q * Q[i];
        }
    }
    return TE_OK;
}
