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
 * build_moon_poisson.c
 * ====================
 * Standalone C17 builder that fits the Geocentric Moon (DE441 ipt[9], ICRF
 * J2000.0) across the exact full JPL DE441 span (JED -3027215.5 to 7930192.5)
 * using an ELP2000/MPP02-inspired nonlinear-Delaunay + planetary Poisson
 * spherical series in the instantaneous mean ecliptic of date ("MOONPOIS",
 * 64-byte header + 7 degree-6 polynomials for D, l, l', F, W1, q_E, p_E):
 *
 *   1. Extracts EMB's secular orbital plane (q_E(tau), p_E(tau)) relative to
 *      J2000.0 ecliptic so the Moon's spherical coordinates (lon, lat, r) are
 *      represented in the instantaneous mean ecliptic of date—eliminating
 *      ~9,000" of moving-ecliptic cross-terms over 30,000 years!
 *   2. Extracts exact 30,000-yr unwrapped Delaunay arguments D, l, l', F, W1
 *      directly from DE441.eph in that ecliptic-of-date frame.
 *   3. Fits collinearity-free Main-Problem Delaunay + Earth-J2 (including
 *      lunisolar precession) + planetary perturbations on M = 220,000
 *      alias-free jittered epochs, prunes negligible terms, and verifies
 *      directly against DE441.eph across 50,000 off-grid epochs.
 *
 * Usage:
 *   build_moon_poisson [de441.eph] [out_moon_poisson.bin]
 */

#if !defined(_WIN32)
  #ifndef _POSIX_C_SOURCE
    #define _POSIX_C_SOURCE 200809L
  #endif
  #ifndef _FILE_OFFSET_BITS
    #define _FILE_OFFSET_BITS 64
  #endif
#endif

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "gen_math.h"
#include "gen_mkdir.h"
#include "te441.h"
#include "te441_format.h"

#ifdef _OPENMP
  #include <omp.h>
#endif

#ifndef M_PI
  #define M_PI 3.14159265358979323846264338327950288
#endif

#define SEC_PER_DAY       86400.0
#define JULIAN_YEAR       365.25
#define SEC_PER_JYR       (JULIAN_YEAR * SEC_PER_DAY)
#define TWO_PI            (2.0 * M_PI)
#define RAD_TO_DEG        (180.0 / M_PI)
#define DEG_TO_RAD        (M_PI / 180.0)
#define RAD_TO_ARCSEC     (206264.806247096355)

#define MU_EARTH_MOON     403503.2355022598
#define MU_SUN            1.3271244004193938e11
#define MU_EMB_HELIO      (MU_SUN * (1.0 + 3.040432648022642e-6))

#define ARG_POLY_DEG      12     /* Degree-12 polynomials in tau for D, l, l', F, W1, q_E, p_E */
#define N_ARG_POLYS       7      /* 0:D, 1:l, 2:l', 3:F, 4:W1, 5:q_E, 6:p_E */
#define SEC_POLY_DEG      6      /* Degree-6 secular polynomial in tau for d_lon, lat, r */
#define N_FIT_SAMPLES     220000 /* Jittered (alias-free!) epochs across full 30,000 yr */
#define VERIFY_EPOCHS     50000
#define RIDGE_ALPHA       1e-4
#define PRUNE_THRESH_AS   0.020  /* Keep terms with >= 0.020" (~0.037 km) impact */
#define MAX_TERMS         3000

typedef ArgPoisHdr   MoonPoissonHeader;
typedef MoonLibrTerm MoonPoissonTerm;

/* Rotate a 3D vector from ICRF equatorial to J2000.0 mean ecliptic coordinates. */
static void icrf_to_eclip(const double in[3], double out[3]) {
    for (int i = 0; i < 3; ++i) {
        out[i] = GM_ICRF_TO_J2000_ECLIP[i][0] * in[0]
               + GM_ICRF_TO_J2000_ECLIP[i][1] * in[1]
               + GM_ICRF_TO_J2000_ECLIP[i][2] * in[2];
    }
}

/* Orthonormal equinoctial triad (f_vec, g_vec, w_vec) of the instantaneous
 * mean ecliptic of date, expressed in J2000.0 mean ecliptic coordinates. */
static void eclip_date_triad(double q, double p,
                             double f_vec[3], double g_vec[3], double w_vec[3]) {
    double inv_s2 = 1.0 / (1.0 + q * q + p * p);
    f_vec[0] = (1.0 + q * q - p * p) * inv_s2;
    f_vec[1] = (2.0 * q * p)         * inv_s2;
    f_vec[2] = (-2.0 * p)            * inv_s2;

    g_vec[0] = (2.0 * q * p)         * inv_s2;
    g_vec[1] = (1.0 - q * q + p * p) * inv_s2;
    g_vec[2] = (2.0 * q)             * inv_s2;

    w_vec[0] = (2.0 * p)             * inv_s2;
    w_vec[1] = (-2.0 * q)            * inv_s2;
    w_vec[2] = (1.0 - q * q - p * p) * inv_s2;
}

/* Project a J2000 mean ecliptic vector into the moving ecliptic-of-date frame. */
static void j2000_eclip_to_date(const double v_j2000[3], double q, double p, double v_date[3]) {
    double f_vec[3], g_vec[3], w_vec[3];
    eclip_date_triad(q, p, f_vec, g_vec, w_vec);
    v_date[0] = v_j2000[0]*f_vec[0] + v_j2000[1]*f_vec[1] + v_j2000[2]*f_vec[2];
    v_date[1] = v_j2000[0]*g_vec[0] + v_j2000[1]*g_vec[1] + v_j2000[2]*g_vec[2];
    v_date[2] = v_j2000[0]*w_vec[0] + v_j2000[1]*w_vec[1] + v_j2000[2]*w_vec[2];
}

/* Fit degree-deg polynomial in orthogonal Chebyshev basis T_0..T_deg(tau)
 * (condition number ~1.4 even at deg=12), then convert to exact monomials. */
static int fit_poly_1d(int n, const double *tau, const double *y, int deg, double *out_c) {
    int m = deg + 1;
    if (n < 2 || deg < 1 || m > 20 || !tau || !y || !out_c)
        return -1;
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, y0 = 0.0, y1 = 0.0;
    for (int i = 0; i < n; ++i) {
        double u = tau[i], v = y[i];
        s0 += 1.0; s1 += u; s2 += u * u;
        y0 += v;   y1 += u * v;
    }
    double det = s0 * s2 - s1 * s1;
    if (fabs(det) < 1e-18 || !isfinite(det))
        return -1;
    double c0 = (y0 * s2 - y1 * s1) / det;
    double c1 = (s0 * y1 - s1 * y0) / det;

    double ATA[20 * 20] = {0};
    double ATb[20]      = {0};
    double c_cheb[20]   = {0};
    for (int i = 0; i < n; ++i) {
        double u = tau[i];
        double r = y[i] - (c0 + c1 * u);
        double T[20];
        T[0] = 1.0;
        if (m > 1) T[1] = u;
        for (int p = 2; p < m; ++p) T[p] = 2.0 * u * T[p - 1] - T[p - 2];
        for (int a = 0; a < m; ++a) {
            ATb[a] += T[a] * r;
            for (int b = 0; b <= a; ++b) ATA[a * m + b] += T[a] * T[b];
        }
    }
    if (gm_cholesky_factor(m, ATA) != 0)
        return -1;
    gm_cholesky_solve(m, ATA, ATb, c_cheb);

    /* Convert Chebyshev basis T_p(u) -> monomial basis u^k */
    double T_prev[20] = {0}, T_curr[20] = {0}, T_next[20] = {0};
    for (int k = 0; k < m; ++k) out_c[k] = 0.0;
    T_prev[0] = 1.0;
    out_c[0] += c_cheb[0];
    if (m > 1) {
        T_curr[1] = 1.0;
        out_c[1] += c_cheb[1];
    }
    for (int p = 2; p < m; ++p) {
        for (int k = 0; k < m; ++k) T_next[k] = -T_prev[k];
        for (int k = 1; k < m; ++k) T_next[k] += 2.0 * T_curr[k - 1];
        for (int k = 0; k < m; ++k) {
            out_c[k]  += c_cheb[p] * T_next[k];
            T_prev[k]  = T_curr[k];
            T_curr[k]  = T_next[k];
        }
    }
    out_c[0] += c0;
    out_c[1] += c1;
    return 0;
}

/* Evaluate a secular polynomial in tau and optional analytical derivative d/dt_yr. */
static double eval_poly(const double *c, int deg, double tau, double inv_half, double *deriv_yr) {
    double val = 0.0, dv = 0.0;
    double tp = 1.0, tp_prev = 0.0;
    for (int p = 0; p <= deg; ++p) {
        val += c[p] * tp;
        if (deriv_yr && p > 0) dv += c[p] * (double)p * tp_prev * inv_half;
        tp_prev = tp;
        tp *= tau;
    }
    if (deriv_yr) *deriv_yr = dv;
    return val;
}

/* Wrap an angle in radians into (-pi, pi]. */
static double wrap_rad_pi(double a) {
    double r = fmod(a + M_PI, TWO_PI);
    if (r < 0.0) r += TWO_PI;
    return r - M_PI;
}

typedef struct {
    MoonPoissonTerm list[MAX_TERMS];
    int count;
    double arg_rate[5]; /* Linear rates (cy/yr) of D, l, l', F, W1 */
    double min_df;
} TermBasis;

/* Compute the approximate linear frequency (cycles/yr) of a Delaunay multi-index term. */
static double term_approx_freq(const TermBasis *tb, const MoonPoissonTerm *t) {
    return (double)t->iD  * tb->arg_rate[0]
         + (double)t->il  * tb->arg_rate[1]
         + (double)t->ilp * tb->arg_rate[2]
         + (double)t->iF  * tb->arg_rate[3]
         + (double)t->iW  * tb->arg_rate[4]
         + t->extra_freq_cy_yr;
}

/* Add a candidate periodic term/frequency if within band limits and Rayleigh-separated from existing lines. */
static void add_term(TermBasis *tb, int iD, int il, int ilp, int iF, int iW,
                     double extra_f, uint8_t deg) {
    int sign = 0;
    if (iD != 0) sign = (iD > 0) ? 1 : -1;
    else if (il != 0) sign = (il > 0) ? 1 : -1;
    else if (ilp != 0) sign = (ilp > 0) ? 1 : -1;
    else if (iF != 0) sign = (iF > 0) ? 1 : -1;
    else if (iW != 0) sign = (iW > 0) ? 1 : -1;
    else if (fabs(extra_f) > 1e-12) sign = (extra_f > 0.0) ? 1 : -1;
    else return;

    iD *= sign; il *= sign; ilp *= sign; iF *= sign; iW *= sign; extra_f *= (double)sign;

    MoonPoissonTerm cand;
    cand.iD = (int8_t)iD; cand.il = (int8_t)il; cand.ilp = (int8_t)ilp;
    cand.iF = (int8_t)iF; cand.iW = (int8_t)iW;
    cand.deg = deg; cand.reserved = 0u;
    cand.extra_freq_cy_yr = extra_f;

    double f_c = fabs(term_approx_freq(tb, &cand));
    if (f_c < 1.0 / 12000.0) return;

    /* STRICT unconditional frequency deduplication: NEVER allow two nearly
     * identical frequencies into the normal matrix! */
    for (int i = 0; i < tb->count; ++i) {
        double fi = fabs(term_approx_freq(tb, &tb->list[i]));
        if (fabs(f_c - fi) < tb->min_df) {
            /* If exact same argument, upgrade degree; otherwise reject collision */
            if (tb->list[i].iD == cand.iD && tb->list[i].il == cand.il &&
                tb->list[i].ilp == cand.ilp && tb->list[i].iF == cand.iF &&
                tb->list[i].iW == cand.iW &&
                fabs(tb->list[i].extra_freq_cy_yr - cand.extra_freq_cy_yr) < 1e-10) {
                if (deg > tb->list[i].deg) tb->list[i].deg = deg;
            }
            return;
        }
    }
    if (tb->count >= MAX_TERMS) return;
    tb->list[tb->count++] = cand;
}

/* Populate the theoretical synodic, resonance, and secular perturbation candidate basis. */
static void build_moon_basis(TermBasis *tb,
                             double f_V, double f_E, double f_M, double f_J, double f_S) {
    tb->count  = 0;
    tb->min_df = 1.0 / 32000.0; /* ~0.94 cycles over 30,000 yr: resolves W1+p_A vs D+l' (1.44 cycles)! */

    /* 1. Earth J2 oblateness & lunisolar precession (p_A ~ 50.29"/yr = 3.880e-5 cy/yr)
     *    Keep deg=3 on primaries (and deg=2 on D+l' / D+l'-F) so the 1.44-cycle pair stays well-separated. */
    double f_prec = 50.28796 / 1296000.0;
    add_term(tb, 0, 0, 0, -1, 1, f_prec, 3u);       /* Omega_equinox_of_date (~7" lon, ~8" lat) */
    add_term(tb, 0, 0, 0,  0, 1, f_prec, 3u);       /* W1_of_date (~8" lat!) */
    add_term(tb, 0, 0, 0, -2, 2, 2.0 * f_prec, 2u); /* 2*Omega_of_date */
    add_term(tb, 0, 1, 0, -1, 1, f_prec, 2u);       /* l + Omega_of_date */
    add_term(tb, 0,-1, 0, -1, 1, f_prec, 2u);       /* -l + Omega_of_date */
    add_term(tb, 0, 1, 0,  0, 1, f_prec, 2u);       /* W1_of_date + l */
    add_term(tb, 0,-1, 0,  0, 1, f_prec, 2u);       /* W1_of_date - l */
    add_term(tb, 2, 0, 0,  0,-1,-f_prec, 2u);       /* 2D - W1_of_date */
    add_term(tb, 0, 0, 0,  2,-1,-f_prec, 2u);       /* 2F - W1_of_date */
    add_term(tb, 2,-1, 0, -1, 1, f_prec, 1u);       /* 2D - l + Omega_of_date */
    add_term(tb, 2,-1, 0,  1,-1,-f_prec, 1u);       /* 2D - l - Omega_of_date */
    add_term(tb, 2, 0, 0, -1, 1, f_prec, 1u);       /* 2D + Omega_of_date */
    add_term(tb, 2, 0, 0,  1,-1,-f_prec, 1u);       /* 2D - Omega_of_date */
    add_term(tb, 0, 0, 0,  1, 1, f_prec, 1u);       /* F + W1_of_date */

    /* 2. High-priority ELP2000 Main-Problem terms (deg=5 on giants & e'(t) terms) */
    add_term(tb, 0,  1,  0, 0, 0, 0.0, 5u); /* l (22639") */
    add_term(tb, 2, -1,  0, 0, 0, 0.0, 5u); /* 2D-l (4586") */
    add_term(tb, 2,  0,  0, 0, 0, 0.0, 5u); /* 2D (2370") */
    add_term(tb, 0,  2,  0, 0, 0, 0.0, 4u); /* 2l (769") */
    add_term(tb, 0,  0,  1, 0, 0, 0.0, 5u); /* l' (-668", proportional to e'(t)) */
    add_term(tb, 0,  0,  0, 2, 0, 0.0, 4u); /* 2F (-412") */
    add_term(tb, 0,  0,  0, 1, 0, 0.0, 5u); /* F (18461" lat) */
    add_term(tb, 0,  1,  0, 1, 0, 0.0, 4u); /* l+F (1010" lat) */
    add_term(tb, 0,  1,  0,-1, 0, 0.0, 4u); /* l-F (999" lat) */
    add_term(tb, 2,  0,  0,-1, 0, 0.0, 4u); /* 2D-F (623" lat) */
    add_term(tb, 2, -2,  0, 0, 0, 0.0, 4u); /* 2D-2l (212") */
    add_term(tb, 2, -1, -1, 0, 0, 0.0, 5u); /* 2D-l-l' (206", e'(t)) */
    add_term(tb, 2,  1,  0, 0, 0, 0.0, 4u); /* 2D+l (192") */
    add_term(tb, 2,  0, -1, 0, 0, 0.0, 5u); /* 2D-l' (165", e'(t)) */
    add_term(tb, 0,  1, -1, 0, 0, 0.0, 5u); /* l-l' (148", e'(t)) */
    add_term(tb, 1,  0,  0, 0, 0, 0.0, 4u); /* D (-125") */
    add_term(tb, 0,  1,  1, 0, 0, 0.0, 5u); /* l+l' (-110", e'(t)) */
    add_term(tb, 2,  0,  0,-2, 0, 0.0, 3u); /* 2D-2F (-55") */
    add_term(tb, 0,  0,  2, 0, 0, 0.0, 4u); /* 2l' (e'^2) */
    add_term(tb, 2, -1,  1, 0, 0, 0.0, 4u); /* 2D-l+l' */
    add_term(tb, 2,  0,  1, 0, 0, 0.0, 4u); /* 2D+l' */
    add_term(tb, 2, -1, -2, 0, 0, 0.0, 4u); /* 2D-l-2l' (e'^2) */
    add_term(tb, 2,  0, -2, 0, 0, 0.0, 4u); /* 2D-2l' (e'^2) */
    add_term(tb, 0,  1, -2, 0, 0, 0.0, 4u); /* l-2l' (e'^2) */
    add_term(tb, 0,  1,  2, 0, 0, 0.0, 4u); /* l+2l' (e'^2) */
    add_term(tb, 0,  0,  1, 1, 0, 0.0, 4u); /* F+l' */
    add_term(tb, 0,  0, -1, 1, 0, 0.0, 4u); /* F-l' */
    add_term(tb, 2,  0, -1,-1, 0, 0.0, 4u); /* 2D-l'-F */
    add_term(tb, 2, -1, -1, 1, 0, 0.0, 3u); /* 2D-l-l'+F */
    add_term(tb, 2, -1, -1,-1, 0, 0.0, 3u); /* 2D-l-l'-F */
    add_term(tb, 4, -2, -1, 0, 0, 0.0, 3u); /* 4D-2l-l' */
    add_term(tb, 4, -1, -1, 0, 0, 0.0, 3u); /* 4D-l-l' */
    add_term(tb, 2, -2, -1, 0, 0, 0.0, 3u); /* 2D-2l-l' */
    add_term(tb, 1,  0,  1, 0, 0, 0.0, 2u); /* D+l' (18", deg=2 to avoid beating W1+p_A) */
    add_term(tb, 1,  0,  1,-1, 0, 0.0, 2u); /* D+l'-F (deg=2 to avoid beating Omega+p_A) */
    add_term(tb, 4, -2, -2, 0, 0, 0.0, 2u); /* 4D-2l-2l' */
    add_term(tb, 2, -1, -3, 0, 0, 0.0, 2u); /* 2D-l-3l' */

    /* Complete ELP2000 Main-Problem Delaunay grid up to order 7 */
    for (int iD = -6; iD <= 6; ++iD) {
        for (int il = -5; il <= 5; ++il) {
            for (int ilp = -3; ilp <= 3; ++ilp) {
                for (int iF = -4; iF <= 4; ++iF) {
                    int ord = abs(iD) + abs(il) + abs(ilp) + abs(iF);
                    if (ord == 0 || ord > 7) continue;
                    if (ord == 6 && (abs(ilp) > 3 || abs(iF) > 3)) continue;
                    if (ord == 7 && (abs(ilp) > 2 || abs(iF) > 3 || (abs(iD) % 2 != 0 && abs(ilp) > 1))) continue;
                    uint8_t deg = 0u;
                    if (ord <= 2)      deg = 3u;
                    else if (ord <= 4) deg = 1u;
                    else               deg = 0u;
                    if (abs(ilp) >= 1 && ord <= 5 && deg < 2u) deg = 2u;
                    /* Do not upgrade D+l' or D+l'-F above deg=2 */
                    if (abs(iD) == 1 && il == 0 && iD == ilp && abs(iF) <= 1) deg = 2u;
                    add_term(tb, iD, il, ilp, iF, 0, 0.0, deg);
                }
            }
        }
    }

    /* Extra order 8-9 high-D/high-l Main Problem terms (6D-3l, 6D-2l+F, 4D-2l-2l', etc.) */
    for (int iD = -8; iD <= 8; iD += 2) {
        for (int il = -4; il <= 4; ++il) {
            for (int ilp = -2; ilp <= 2; ++ilp) {
                for (int iF = -2; iF <= 2; ++iF) {
                    int ord = abs(iD) + abs(il) + abs(ilp) + abs(iF);
                    if (ord < 8 || ord > 9) continue;
                    if (ord == 9 && abs(ilp) > 1) continue;
                    add_term(tb, iD, il, ilp, iF, 0, 0.0, 0u);
                }
            }
        }
    }

    /* 3. Venus Great Inequality VGI = 18*V - 16*E - l (T=273 yr, ~14.3") and ALL
     *    exact nonlinear phase-modulation sidebands (theta +/- VGI)! */
    double f_VGI = 18.0 * f_V - 16.0 * f_E;
    add_term(tb, 0, -1, 0, 0, 0, f_VGI, 6u);        /* VGI = -l + (18V-16E) */
    add_term(tb, 0, -2, 0, 0, 0, 2.0 * f_VGI, 3u);  /* 2*VGI */
    add_term(tb, 0,  0, 0, 0, 0, f_VGI, 4u);        /* l + VGI = (18V-16E) [~0.7"!] */
    add_term(tb, 0,  2, 0, 0, 0,-f_VGI, 4u);        /* l - VGI = 2l - (18V-16E) [~0.6"!] */
    add_term(tb, 0,  1, 0, 0, 0, f_VGI, 2u);        /* 2l + VGI */
    add_term(tb, 0,  3, 0, 0, 0,-f_VGI, 2u);        /* 2l - VGI */
    add_term(tb, 2, -2, 0, 0, 0, f_VGI, 3u);        /* (2D-l) + VGI [~0.25"!] */
    add_term(tb, 2,  0, 0, 0, 0,-f_VGI, 3u);        /* (2D-l) - VGI [~0.25"!] */
    add_term(tb, 2, -1, 0, 0, 0, f_VGI, 3u);        /* 2D + VGI */
    add_term(tb, 2,  1, 0, 0, 0,-f_VGI, 3u);        /* 2D - VGI */
    add_term(tb, 0, -1, 0, 1, 0, f_VGI, 4u);        /* F + VGI [~0.30" lat!] */
    add_term(tb, 0,  1, 0, 1, 0,-f_VGI, 4u);        /* F - VGI [~0.29" lat!] */
    add_term(tb, 0,  0, 0, 1, 0, f_VGI, 2u);        /* (l+F) + VGI */
    add_term(tb, 0,  2, 0, 1, 0,-f_VGI, 2u);        /* (l+F) - VGI */
    add_term(tb, 0,  0, 0,-1, 0, f_VGI, 2u);        /* (l-F) + VGI */
    add_term(tb, 0,  2, 0,-1, 0,-f_VGI, 2u);        /* (l-F) - VGI */
    add_term(tb, 2, -1, 0,-1, 0, f_VGI, 2u);        /* (2D-F) + VGI */
    add_term(tb, 2,  1, 0,-1, 0,-f_VGI, 2u);        /* (2D-F) - VGI */
    add_term(tb, 0, -1, 1, 0, 0, f_VGI, 2u);        /* l' + VGI */
    add_term(tb, 0,  1, 1, 0, 0,-f_VGI, 2u);        /* l' - VGI */

    /* Venus-Earth 8V - 13E (~241.5 yr), Earth-Mars-Jupiter 4E-8M+3J (~1783 yr), 2J-5S (~883 yr) */
    double f_8V_13E = 8.0 * f_V - 13.0 * f_E;
    add_term(tb, 0,  0, 0, 0, 0, f_8V_13E, 3u);
    add_term(tb, 0,  1, 0, 0, 0, f_8V_13E, 1u);
    add_term(tb, 0, -1, 0, 0, 0, f_8V_13E, 1u);
    add_term(tb, 0,  0, 0, 1, 0, f_8V_13E, 1u);
    add_term(tb, 0,  0, 0,-1, 0, f_8V_13E, 1u);

    double f_EMJ = fabs(4.0 * f_E - 8.0 * f_M + 3.0 * f_J);
    add_term(tb, 0,  0, 0, 0, 0, f_EMJ, 2u);
    add_term(tb, 0,  1, 0, 0, 0, f_EMJ, 1u);
    add_term(tb, 0, -1, 0, 0, 0, f_EMJ, 1u);

    double f_JS = fabs(5.0 * f_S - 2.0 * f_J);
    add_term(tb, 0,  0, 0, 0, 0, f_JS, 2u);
    add_term(tb, 0,  1, 0, 0, 0, f_JS, 1u);
    add_term(tb, 0, -1, 0, 0, 0, f_JS, 1u);

    /* 4. Direct & indirect planetary perturbations (Venus, Jupiter, Mars, Saturn) */
    for (int kv = 1; kv <= 6; ++kv) {
        for (int ke = -8; ke <= 4; ++ke) {
            if (abs(kv) + abs(ke) > 10) continue;
            double fp = kv * f_V + ke * f_E;
            add_term(tb, 0, 0, 0, 0, 0, fp, 1u);
            if (kv <= 4 && abs(ke) <= 5) {
                add_term(tb, 0,  1, 0, 0, 0, fp, 0u);
                add_term(tb, 0, -1, 0, 0, 0, fp, 0u);
                add_term(tb, 2,  0, 0, 0, 0, fp, 0u);
                add_term(tb, -2, 0, 0, 0, 0, fp, 0u);
                add_term(tb, 2, -1, 0, 0, 0, fp, 0u);
                add_term(tb, -2, 1, 0, 0, 0, fp, 0u);
                add_term(tb, 0,  0, 0, 1, 0, fp, 0u);
                add_term(tb, 0,  0, 0,-1, 0, fp, 0u);
            }
        }
    }
    for (int kj = 1; kj <= 4; ++kj) {
        for (int ke = -4; ke <= 4; ++ke) {
            double fp = kj * f_J + ke * f_E;
            add_term(tb, 0, 0, 0, 0, 0, fp, 1u);
            if (kj <= 3 && abs(ke) <= 3) {
                add_term(tb, 0,  1, 0, 0, 0, fp, 0u);
                add_term(tb, 0, -1, 0, 0, 0, fp, 0u);
                add_term(tb, 2,  0, 0, 0, 0, fp, 0u);
                add_term(tb, -2, 0, 0, 0, 0, fp, 0u);
                add_term(tb, 2, -1, 0, 0, 0, fp, 0u);
                add_term(tb, -2, 1, 0, 0, 0, fp, 0u);
                add_term(tb, 0,  0, 0, 1, 0, fp, 0u);
                add_term(tb, 0,  0, 0,-1, 0, fp, 0u);
            }
        }
    }
    for (int km = 1; km <= 4; ++km) {
        for (int ke = -3; ke <= 3; ++ke) {
            double fp = km * f_M + ke * f_E;
            add_term(tb, 0, 0, 0, 0, 0, fp, 1u);
            if (km <= 2 && abs(ke) <= 2) {
                add_term(tb, 0,  1, 0, 0, 0, fp, 0u);
                add_term(tb, 0, -1, 0, 0, 0, fp, 0u);
                add_term(tb, 2, -1, 0, 0, 0, fp, 0u);
                add_term(tb, -2, 1, 0, 0, 0, fp, 0u);
            }
        }
    }
    for (int ks = 1; ks <= 2; ++ks) {
        for (int ke = -2; ke <= 2; ++ke) {
            add_term(tb, 0, 0, 0, 0, 0, ks * f_S + ke * f_E, 0u);
        }
    }

    /* Key planetary-perigee & planetary-node long-period terms */
    add_term(tb, 0, -2, 0, 0, 2, 2.0 * f_E - 2.0 * f_J, 1u);
    add_term(tb, 0,  2, 0, 0,-2, 2.0 * f_E - 2.0 * f_J, 1u);
    add_term(tb, 0, -1, 0, 0, 1, f_E - 2.0 * f_J, 1u);
    add_term(tb, 0,  1, 0, 0,-1, f_E - 2.0 * f_J, 1u);
    add_term(tb, 0, -1, 0, 0, 1, 2.0 * f_V - 3.0 * f_E, 1u);
    add_term(tb, 0,  1, 0, 0,-1, 2.0 * f_V - 3.0 * f_E, 1u);
    add_term(tb, 0, -1, 0, 0, 1, 3.0 * f_V - 5.0 * f_E, 1u);
    add_term(tb, 0,  1, 0, 0,-1, 3.0 * f_V - 5.0 * f_E, 1u);
    add_term(tb, 0, -2, 0, 0, 2, 3.0 * f_V - 5.0 * f_E, 1u);
    add_term(tb, 0,  0, 0,-2, 2, 2.0 * f_E - 2.0 * f_J, 1u);
    add_term(tb, 0,  0, 0,-1, 1, f_V - f_E, 0u);
    add_term(tb, 0,  0, 0, 1,-1, f_V - f_E, 0u);
    add_term(tb, 0,  0, 0,-1, 1, f_E - f_J, 0u);
    add_term(tb, 0,  0, 0, 1,-1, f_E - f_J, 0u);
    add_term(tb, 0,  0, 0,-1, 1, 2.0 * (f_E - f_J), 0u);
    add_term(tb, 0,  0, 0, 1,-1, 2.0 * (f_E - f_J), 0u);
    add_term(tb, 0,  0, 0, 0, 0, f_J, 1u);
    add_term(tb, 0,  0, 0, 0, 0, 2.0 * f_J, 1u);
    add_term(tb, 0,  0, 0, 0, 0, f_S, 1u);
    add_term(tb, 0,  0, 0, 0, 0, f_V, 1u);
    add_term(tb, 0,  0, 0, 0, 0, f_M, 1u);
}

/* Assemble and solve the ridge-regularized multi-target normal equations (X^T X + alpha*I) C = X^T Y. */
static int fit_moon_cholesky(int n_samples, int sample_stride,
                             const double *t_yr, const double *tau,
                             double *arg_vals[5], double *targets[3],
                             const TermBasis *tb, int poly_deg,
                             int *out_n_cols, double **out_coeffs_flat) {
    int n_cols = poly_deg + 1;
    for (int i = 0; i < tb->count; ++i) n_cols += 2 * ((int)tb->list[i].deg + 1);

    /* Subsample indices if sample_stride > 1 */
    int n_use = (n_samples + sample_stride - 1) / sample_stride;
    int *t_col_start = (int *)malloc((size_t)(tb->count + 1) * sizeof(int));
    double *ATA = (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
    double *ATb = (double *)calloc(3u * (size_t)n_cols, sizeof(double));
    double *coeffs_flat = (double *)calloc(3u * (size_t)n_cols, sizeof(double));
    const int CHUNK = 4096;
    double *col_blk = (double *)malloc((size_t)n_cols * (size_t)CHUNK * sizeof(double));
    double *y_blk   = (double *)malloc(3u * (size_t)CHUNK * sizeof(double));
    double *t_blk   = (double *)malloc((size_t)CHUNK * sizeof(double));
    double *u_blk   = (double *)malloc((size_t)CHUNK * sizeof(double));
    double *a_blk   = (double *)malloc(5u * (size_t)CHUNK * sizeof(double));
    if (!t_col_start || !ATA || !ATb || !coeffs_flat || !col_blk || !y_blk || !t_blk || !u_blk || !a_blk) {
        free(t_col_start); free(ATA); free(ATb); free(coeffs_flat);
        free(col_blk); free(y_blk); free(t_blk); free(u_blk); free(a_blk);
        return -1;
    }
    int cur = poly_deg + 1;
    for (int f = 0; f < tb->count; ++f) {
        t_col_start[f] = cur;
        cur += 2 * ((int)tb->list[f].deg + 1);
    }

    for (int off = 0; off < n_use; off += CHUNK) {
        int m_blk = n_use - off;
        if (m_blk > CHUNK) m_blk = CHUNK;

        for (int k = 0; k < m_blk; ++k) {
            int idx = (off + k) * sample_stride;
            t_blk[k] = t_yr[idx];
            u_blk[k] = tau[idx];
            for (int a = 0; a < 5; ++a) a_blk[(size_t)a * CHUNK + k] = arg_vals[a][idx];
            for (int e = 0; e < 3; ++e) y_blk[(size_t)e * CHUNK + k] = targets[e][idx];
        }

        for (int p = 0; p <= poly_deg; ++p) {
            double *dst = &col_blk[(size_t)p * CHUNK];
            if (p == 0) {
                for (int k = 0; k < m_blk; ++k) dst[k] = 1.0;
            } else {
                const double *prev = &col_blk[(size_t)(p - 1) * CHUNK];
                for (int k = 0; k < m_blk; ++k) dst[k] = prev[k] * u_blk[k];
            }
        }

        int f_idx;
        #pragma omp parallel for schedule(static)
        for (f_idx = 0; f_idx < tb->count; ++f_idx) {
            const MoonPoissonTerm *trm = &tb->list[f_idx];
            double iD  = (double)trm->iD;
            double il  = (double)trm->il;
            double ilp = (double)trm->ilp;
            double iF  = (double)trm->iF;
            double iW  = (double)trm->iW;
            double w_ex = TWO_PI * trm->extra_freq_cy_yr;
            int base_c = t_col_start[f_idx];
            uint8_t deg = trm->deg;

            double *c0 = &col_blk[(size_t)base_c * CHUNK];
            double *s0 = &col_blk[(size_t)(base_c + 1) * CHUNK];
            const double *aD  = &a_blk[0 * CHUNK];
            const double *al  = &a_blk[1 * CHUNK];
            const double *alp = &a_blk[2 * CHUNK];
            const double *aF  = &a_blk[3 * CHUNK];
            const double *aW  = &a_blk[4 * CHUNK];

            for (int k = 0; k < m_blk; ++k) {
                double ang = iD * aD[k] + il * al[k] + ilp * alp[k] + iF * aF[k] + iW * aW[k]
                           + w_ex * t_blk[k];
                c0[k] = cos(ang);
                s0[k] = sin(ang);
            }
            for (uint8_t m = 1; m <= deg; ++m) {
                const double *pc = &col_blk[(size_t)(base_c + 2 * (int)(m - 1)) * CHUNK];
                const double *ps = &col_blk[(size_t)(base_c + 2 * (int)(m - 1) + 1) * CHUNK];
                double *nc = &col_blk[(size_t)(base_c + 2 * (int)m) * CHUNK];
                double *ns = &col_blk[(size_t)(base_c + 2 * (int)m + 1) * CHUNK];
                for (int k = 0; k < m_blk; ++k) {
                    nc[k] = pc[k] * u_blk[k];
                    ns[k] = ps[k] * u_blk[k];
                }
            }
        }

        int r_idx;
        #pragma omp parallel for schedule(dynamic, 16)
        for (r_idx = 0; r_idx < n_cols; ++r_idx) {
            const double *vr = &col_blk[(size_t)r_idx * CHUNK];
            for (int e = 0; e < 3; ++e) {
                const double *ye = &y_blk[(size_t)e * CHUNK];
                double s = 0.0;
                for (int k = 0; k < m_blk; ++k) s += vr[k] * ye[k];
                ATb[(size_t)e * (size_t)n_cols + (size_t)r_idx] += s;
            }
            double *ar = &ATA[(size_t)r_idx * (size_t)n_cols];
            int c = 0;
            for (; c + 3 <= r_idx; c += 4) {
                const double *v0 = &col_blk[(size_t)(c + 0) * CHUNK];
                const double *v1 = &col_blk[(size_t)(c + 1) * CHUNK];
                const double *v2 = &col_blk[(size_t)(c + 2) * CHUNK];
                const double *v3 = &col_blk[(size_t)(c + 3) * CHUNK];
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                for (int k = 0; k < m_blk; ++k) {
                    double rv = vr[k];
                    s0 += rv * v0[k];
                    s1 += rv * v1[k];
                    s2 += rv * v2[k];
                    s3 += rv * v3[k];
                }
                ar[c + 0] += s0;
                ar[c + 1] += s1;
                ar[c + 2] += s2;
                ar[c + 3] += s3;
            }
            for (; c <= r_idx; ++c) {
                const double *vc = &col_blk[(size_t)c * CHUNK];
                double s = 0.0;
                for (int k = 0; k < m_blk; ++k) s += vr[k] * vc[k];
                ar[c] += s;
            }
        }
    }

    free(t_col_start);
    free(col_blk); free(y_blk); free(t_blk); free(u_blk); free(a_blk);

    for (int r = poly_deg + 1; r < n_cols; ++r) {
        ATA[(size_t)r * (size_t)n_cols + (size_t)r] += RIDGE_ALPHA;
    }

    int rc = gm_cholesky_factor(n_cols, ATA);
    if (rc == 0) {
        for (int e = 0; e < 3; ++e) {
            gm_cholesky_solve(n_cols, ATA,
                              &ATb[(size_t)e * (size_t)n_cols],
                              &coeffs_flat[(size_t)e * (size_t)n_cols]);
        }
    }
    free(ATA);
    free(ATb);
    if (rc != 0) {
        free(coeffs_flat);
        return -1;
    }
    *out_n_cols = n_cols;
    *out_coeffs_flat = coeffs_flat;
    return 0;
}

/* Evaluate current model residuals across all training samples for spectral peak hunting. */
static void eval_fit_residual(int n_samples, int stride,
                              const double *t_yr, const double *tau,
                              double *arg_vals[5], double *targets[3],
                              const TermBasis *tb, int poly_deg,
                              int n_cols, const double *coeffs,
                              double *res_out[3]) {
    int n_use = (n_samples + stride - 1) / stride;
    int k_idx;
    #pragma omp parallel for schedule(static)
    for (k_idx = 0; k_idx < n_use; ++k_idx) {
        int i = k_idx * stride;
        double ty = t_yr[i], u = tau[i];
        double a0 = arg_vals[0][i], a1 = arg_vals[1][i], a2 = arg_vals[2][i],
               a3 = arg_vals[3][i], a4 = arg_vals[4][i];
        double sph[3] = { 0.0, 0.0, 0.0 };
        double tp = 1.0;
        for (int p = 0; p <= poly_deg; ++p) {
            for (int e = 0; e < 3; ++e) sph[e] += coeffs[(size_t)e * n_cols + p] * tp;
            tp *= u;
        }
        int col = poly_deg + 1;
        for (int f = 0; f < tb->count; ++f) {
            const MoonPoissonTerm *trm = &tb->list[f];
            double ang = (double)trm->iD*a0 + (double)trm->il*a1 + (double)trm->ilp*a2
                       + (double)trm->iF*a3 + (double)trm->iW*a4 + TWO_PI * trm->extra_freq_cy_yr * ty;
            double c = cos(ang), s = sin(ang), mp = 1.0;
            for (uint8_t m = 0; m <= trm->deg; ++m) {
                double tc = mp * c, ts = mp * s;
                for (int e = 0; e < 3; ++e) {
                    const double *row = &coeffs[(size_t)e * n_cols + col];
                    sph[e] += row[0] * tc + row[1] * ts;
                }
                col += 2;
                mp *= u;
            }
        }
        res_out[0][k_idx] = (targets[0][i] - sph[0]) * RAD_TO_ARCSEC;
        res_out[1][k_idx] = (targets[1][i] - sph[1]) * RAD_TO_ARCSEC;
        res_out[2][k_idx] = (targets[2][i] - sph[2]) * (RAD_TO_ARCSEC / 384400.0);
    }
}

typedef struct { double amp; double freq; } SlowPeak;
/* qsort comparator ordering candidate spectral peaks by descending amplitude. */
static int cmp_slow_peak(const void *a, const void *b) {
    double da = ((const SlowPeak *)a)->amp, db = ((const SlowPeak *)b)->amp;
    return (da < db) ? 1 : (da > db ? -1 : 0);
}

/* Alias-free slow-band periodogram on the jittered samples (T = 10,000 yr down to 12.5 yr)
 * plus automatic addition of significant planetary/secular beats and their +/-l, +/-F sidebands. */
static int hunt_slow_peaks(int n_samples, int stride, const double *t_yr,
                           double *res_as[3], double span_yr, TermBasis *tb) {
    int n_use = (n_samples + stride - 1) / stride;
    int n_grid = 2400; /* k = 3 .. 2402 -> f = 0.00010 .. 0.08007 cy/yr (T = 10,000 .. 12.5 yr) */
    double *amps = (double *)calloc((size_t)n_grid, sizeof(double));
    if (!amps) return -1;
    double df = 1.0 / span_yr;
    double inv_n = 2.0 / (double)n_use;

    int gi;
    #pragma omp parallel for schedule(static)
    for (gi = 0; gi < n_grid; ++gi) {
        double w = TWO_PI * ((double)(gi + 3) * df);
        double c0 = 0.0, s0 = 0.0, c1 = 0.0, s1 = 0.0;
        for (int k = 0; k < n_use; ++k) {
            double ang = w * t_yr[k * stride];
            double ca = cos(ang), sa = sin(ang);
            double r0 = res_as[0][k], r1 = res_as[1][k];
            c0 += r0 * ca; s0 += r0 * sa;
            c1 += r1 * ca; s1 += r1 * sa;
        }
        double a0 = hypot(c0, s0) * inv_n;
        double a1 = hypot(c1, s1) * inv_n;
        amps[gi] = hypot(a0, a1);
    }

    SlowPeak pks[256];
    int np = 0;
    for (gi = 1; gi < n_grid - 1; ++gi) {
        if (amps[gi] >= amps[gi - 1] && amps[gi] >= amps[gi + 1] && amps[gi] >= 0.05) {
            if (np < 256) {
                pks[np].amp  = amps[gi];
                pks[np].freq = (double)(gi + 3) * df;
                np++;
            }
        }
    }
    free(amps);
    qsort(pks, (size_t)np, sizeof(SlowPeak), cmp_slow_peak);

    int before = tb->count;
    int added_peaks = 0;
    for (int i = 0; i < np && added_peaks < 35; ++i) {
        double f = pks[i].freq;
        uint8_t deg = (pks[i].amp >= 0.25) ? 2u : ((pks[i].amp >= 0.12) ? 1u : 0u);
        int prev_cnt = tb->count;
        add_term(tb, 0, 0, 0, 0, 0, f, deg);
        if (tb->count > prev_cnt) {
            added_peaks++;
            if (pks[i].amp >= 0.15) {
                add_term(tb, 0,  1, 0, 0, 0,  f, 0u);
                add_term(tb, 0, -1, 0, 0, 0,  f, 0u);
                add_term(tb, 0,  0, 0, 1, 0,  f, 0u);
                add_term(tb, 0,  0, 0,-1, 0,  f, 0u);
            }
        }
    }
    return tb->count - before;
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/moon_poisson.bin";

    int exit_code = 1;
    TeEph eph = {0};
    double *ec_tau = NULL, *ec_q = NULL, *ec_p = NULL;
    double *at_tau = NULL, *u_W1 = NULL, *u_varpi = NULL, *u_Omega = NULL, *u_LE = NULL, *u_vpE = NULL;
    double *t_yr = NULL, *tau = NULL, *coeffs_flat = NULL;
    double *arg_vals[5] = {NULL, NULL, NULL, NULL, NULL};
    double *targets[3] = {NULL, NULL, NULL};

    if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
        fprintf(stderr, "Failed to open %s via te441\n", eph_path);
        goto cleanup;
    }

    double t_start   = eph.info.t_start;
    double t_end     = eph.info.t_end;
    double t_mid     = 0.5 * (t_start + t_end);
    double t_half_yr = 0.5 * (t_end - t_start) / JULIAN_YEAR;
    const double granule = 32.0;
    int64_t n_recs   = (int64_t)llround((t_end - t_start) / granule);
    int64_t max_rec  = n_recs - 1;
    int ap_stride    = ARG_POLY_DEG + 1;

    /* STEP 1A: Extract EMB's smooth secular orbital plane (q_E(tau), p_E(tau)) */
    printf("Step 1A: Extracting Earth mean ecliptic of date (q_E, p_E) across 30,000 yr...\n");
    int n_ec = (int)((n_recs + 9) / 10);
    ec_tau = (double *)malloc((size_t)n_ec * sizeof(double));
    ec_q   = (double *)malloc((size_t)n_ec * sizeof(double));
    ec_p   = (double *)malloc((size_t)n_ec * sizeof(double));
    if (!ec_tau || !ec_q || !ec_p) {
        fprintf(stderr, "ERROR: out of memory in Step 1A\n");
        goto cleanup;
    }
    for (int i = 0; i < n_ec; ++i) {
        int64_t r = (int64_t)i * 10;
        if (r > max_rec) r = max_rec;
        double jed = t_start + (double)r * granule + 14.0;
        if (jed > t_end) jed = t_end;
        double rh[3], vh[3], re[3], vhe[3];
        if (te_eval_relative(&eph, TE_BODY_EMB, TE_BODY_SUN, jed, rh, vh) != 0) {
            fprintf(stderr, "ERROR: te_eval_relative failed in Step 1A at JED %.2f\n", jed);
            goto cleanup;
        }
        icrf_to_eclip(rh, re);
        icrf_to_eclip(vh, vhe);
        double hv[3] = {
            re[1]*vhe[2] - re[2]*vhe[1],
            re[2]*vhe[0] - re[0]*vhe[2],
            re[0]*vhe[1] - re[1]*vhe[0]
        };
        double hm = sqrt(hv[0]*hv[0] + hv[1]*hv[1] + hv[2]*hv[2]);
        double hh[3] = { hv[0]/hm, hv[1]/hm, hv[2]/hm };
        ec_tau[i] = ((jed - t_mid) / JULIAN_YEAR) / t_half_yr;
        ec_q[i]   = -hh[1] / (1.0 + hh[2]);
        ec_p[i]   =  hh[0] / (1.0 + hh[2]);
    }
    double p_qE[20], p_pE[20];
    if (fit_poly_1d(n_ec, ec_tau, ec_q, ARG_POLY_DEG, p_qE) != 0 ||
        fit_poly_1d(n_ec, ec_tau, ec_p, ARG_POLY_DEG, p_pE) != 0) {
        fprintf(stderr, "ERROR: fit_poly_1d failed in Step 1A\n");
        goto cleanup;
    }
    free(ec_tau); ec_tau = NULL;
    free(ec_q);   ec_q = NULL;
    free(ec_p);   ec_p = NULL;

    /* STEP 1B: Stream DE441 sequentially in the ecliptic-of-date frame */
    printf("Step 1B: Extracting exact 30,000-yr Delaunay arguments in ecliptic of date...\n");
    int n_arg_pts = (int)n_recs;
    at_tau  = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    u_W1    = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    u_varpi = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    u_Omega = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    u_LE    = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    u_vpE   = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    if (!at_tau || !u_W1 || !u_varpi || !u_Omega || !u_LE || !u_vpE) {
        fprintf(stderr, "ERROR: out of memory in Step 1B\n");
        goto cleanup;
    }

    double prev_lonM = 0.0, off_lonM = 0.0;
    double prev_vpM  = 0.0, off_vpM  = 0.0;
    double prev_omM  = 0.0, off_omM  = 0.0;
    double prev_LE   = 0.0, off_LE   = 0.0;
    double prev_vpE  = 0.0, off_vpE  = 0.0;
    int first_lon = 1;

    for (int64_t r = 0; r < n_recs; ++r) {
        double rec_t0 = t_start + (double)r * granule;
        double jed_mid = rec_t0 + 14.0;
        if (jed_mid > t_end) jed_mid = t_end;
        double tau_mid = ((jed_mid - t_mid) / JULIAN_YEAR) / t_half_yr;
        double qE = eval_poly(p_qE, ARG_POLY_DEG, tau_mid, 1.0 / t_half_yr, NULL);
        double pE = eval_poly(p_pE, ARG_POLY_DEG, tau_mid, 1.0 / t_half_yr, NULL);

        double sum_ex = 0.0, sum_ey = 0.0, sum_hx = 0.0, sum_hy = 0.0, mid_lonM = 0.0;
        for (int s = 0; s < 8; ++s) {
            double jed_s = rec_t0 + ((double)s + 0.5) * 4.0;
            if (jed_s > t_end) jed_s = t_end;
            double pm[3], vm[3], rm_j[3], vm_j[3], rm[3], vme[3];
            if (te_eval_body(&eph, TE_BODY_MOON_GEO, jed_s, pm, vm) != 0) {
                fprintf(stderr, "ERROR: te_eval_body(MOON_GEO) failed at JED %.2f\n", jed_s);
                goto cleanup;
            }
            icrf_to_eclip(pm, rm_j); icrf_to_eclip(vm, vm_j);
            j2000_eclip_to_date(rm_j, qE, pE, rm);
            j2000_eclip_to_date(vm_j, qE, pE, vme);

            double lon = atan2(rm[1], rm[0]);
            if (first_lon) { prev_lonM = lon; first_lon = 0; }
            else {
                double dl = lon - prev_lonM;
                if (dl > M_PI) off_lonM -= TWO_PI; else if (dl < -M_PI) off_lonM += TWO_PI;
                prev_lonM = lon;
            }
            if (s == 3) mid_lonM = lon + off_lonM;

            double r_mag = sqrt(rm[0]*rm[0] + rm[1]*rm[1] + rm[2]*rm[2]);
            double hv[3] = {
                rm[1]*vme[2] - rm[2]*vme[1],
                rm[2]*vme[0] - rm[0]*vme[2],
                rm[0]*vme[1] - rm[1]*vme[0]
            };
            double h_mag = sqrt(hv[0]*hv[0] + hv[1]*hv[1] + hv[2]*hv[2]);
            sum_hx += hv[0] / h_mag;
            sum_hy += hv[1] / h_mag;

            double vxh[3] = {
                vme[1]*hv[2] - vme[2]*hv[1],
                vme[2]*hv[0] - vme[0]*hv[2],
                vme[0]*hv[1] - vme[1]*hv[0]
            };
            sum_ex += vxh[0] / MU_EARTH_MOON - rm[0] / r_mag;
            sum_ey += vxh[1] / MU_EARTH_MOON - rm[1] / r_mag;
        }

        at_tau[r] = tau_mid;
        u_W1[r]   = mid_lonM;

        double vpM = atan2(sum_ey, sum_ex);
        double omM = atan2(sum_hx, -sum_hy);
        if (r > 0) {
            double dv = vpM - prev_vpM;
            if (dv > M_PI) off_vpM -= TWO_PI; else if (dv < -M_PI) off_vpM += TWO_PI;
            double dom = omM - prev_omM;
            if (dom > M_PI) off_omM -= TWO_PI; else if (dom < -M_PI) off_omM += TWO_PI;
        }
        prev_vpM = vpM; prev_omM = omM;
        u_varpi[r] = vpM + off_vpM;
        u_Omega[r] = omM + off_omM;

        double rh[3], vh[3], re_j[3], vh_j[3], re[3], vhe[3];
        if (te_eval_relative(&eph, TE_BODY_EMB, TE_BODY_SUN, jed_mid, rh, vh) != 0) {
            fprintf(stderr, "ERROR: te_eval_relative(EMB, SUN) failed at JED %.2f\n", jed_mid);
            goto cleanup;
        }
        icrf_to_eclip(rh, re_j); icrf_to_eclip(vh, vh_j);
        j2000_eclip_to_date(re_j, qE, pE, re);
        j2000_eclip_to_date(vh_j, qE, pE, vhe);
        double le = atan2(re[1], re[0]);
        double rmE = sqrt(re[0]*re[0] + re[1]*re[1] + re[2]*re[2]);
        double hvE[3] = {
            re[1]*vhe[2] - re[2]*vhe[1],
            re[2]*vhe[0] - re[0]*vhe[2],
            re[0]*vhe[1] - re[1]*vhe[0]
        };
        double vxhE[3] = {
            vhe[1]*hvE[2] - vhe[2]*hvE[1],
            vhe[2]*hvE[0] - vhe[0]*hvE[2],
            vhe[0]*hvE[1] - vhe[1]*hvE[0]
        };
        double vpE = atan2(vxhE[1] / MU_EMB_HELIO - re[1] / rmE,
                           vxhE[0] / MU_EMB_HELIO - re[0] / rmE);
        if (r > 0) {
            double dle = le - prev_LE;
            if (dle > M_PI) off_LE -= TWO_PI; else if (dle < -M_PI) off_LE += TWO_PI;
            double dve = vpE - prev_vpE;
            if (dve > M_PI) off_vpE -= TWO_PI; else if (dve < -M_PI) off_vpE += TWO_PI;
        }
        prev_LE = le; prev_vpE = vpE;
        u_LE[r]  = le + off_LE;
        u_vpE[r] = vpE + off_vpE;
    }

    double p_W1[20], p_vpM[20], p_omM[20], p_LE[20], p_vpE[20];
    if (fit_poly_1d(n_arg_pts, at_tau, u_W1,    ARG_POLY_DEG, p_W1) != 0 ||
        fit_poly_1d(n_arg_pts, at_tau, u_varpi, ARG_POLY_DEG, p_vpM) != 0 ||
        fit_poly_1d(n_arg_pts, at_tau, u_Omega, ARG_POLY_DEG, p_omM) != 0 ||
        fit_poly_1d(n_arg_pts, at_tau, u_LE,    ARG_POLY_DEG, p_LE) != 0 ||
        fit_poly_1d(n_arg_pts, at_tau, u_vpE,   ARG_POLY_DEG, p_vpE) != 0) {
        fprintf(stderr, "ERROR: fit_poly_1d failed in Step 1B\n");
        goto cleanup;
    }

    free(at_tau); at_tau = NULL;
    free(u_W1); u_W1 = NULL;
    free(u_varpi); u_varpi = NULL;
    free(u_Omega); u_Omega = NULL;
    free(u_LE); u_LE = NULL;
    free(u_vpE); u_vpE = NULL;

    double arg_poly[N_ARG_POLYS * (ARG_POLY_DEG + 1)];
    for (int p = 0; p <= ARG_POLY_DEG; ++p) {
        arg_poly[0 * ap_stride + p] = p_W1[p] - p_LE[p] - ((p == 0) ? M_PI : 0.0);
        arg_poly[1 * ap_stride + p] = p_W1[p] - p_vpM[p];
        arg_poly[2 * ap_stride + p] = p_LE[p] - p_vpE[p];
        arg_poly[3 * ap_stride + p] = p_W1[p] - p_omM[p];
        arg_poly[4 * ap_stride + p] = p_W1[p];
        arg_poly[5 * ap_stride + p] = p_qE[p];
        arg_poly[6 * ap_stride + p] = p_pE[p];
    }

    double tau_j2000 = ((2451545.0 - t_mid) / JULIAN_YEAR) / t_half_yr;
    double d_rates[5];
    for (int a = 0; a < 5; ++a) {
        eval_poly(&arg_poly[a * ap_stride], ARG_POLY_DEG, tau_j2000, 1.0 / t_half_yr, &d_rates[a]);
        d_rates[a] /= TWO_PI;
    }
    printf("Extracted DE441 ecliptic-of-date periods at J2000.0 (days):\n");
    printf("  T_D=%.6f  T_l=%.6f  T_lp=%.4f  T_F=%.6f  T_W1=%.6f\n",
           JULIAN_YEAR / d_rates[0], JULIAN_YEAR / d_rates[1], JULIAN_YEAR / d_rates[2],
           JULIAN_YEAR / d_rates[3], JULIAN_YEAR / d_rates[4]);

    double f_V = 0.0, f_E = 0.0, f_M = 0.0, f_J = 0.0, f_S = 0.0;
    if (gm_measure_mean_motion(&eph, TE_BODY_VENUS,   1, GM_MU_SUN, 150001, &f_V) != 0 ||
        gm_measure_mean_motion(&eph, TE_BODY_EMB,     1, GM_MU_SUN, 100001, &f_E) != 0 ||
        gm_measure_mean_motion(&eph, TE_BODY_MARS,    1, GM_MU_SUN,  60001, &f_M) != 0 ||
        gm_measure_mean_motion(&eph, TE_BODY_JUPITER, 1, GM_MU_SUN,  15001, &f_J) != 0 ||
        gm_measure_mean_motion(&eph, TE_BODY_SATURN,  1, GM_MU_SUN,  15001, &f_S) != 0) {
        fprintf(stderr, "ERROR: failed measuring planetary mean motions\n");
        goto cleanup;
    }

    /* STEP 2: Sample M = 220,000 alias-free jittered Moon states */
    printf("\nStep 2: Sampling %d alias-free jittered Moon states in ecliptic of date...\n", N_FIT_SAMPLES);
    t_yr = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    tau  = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int a = 0; a < 5; ++a) arg_vals[a] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int e = 0; e < 3; ++e) targets[e] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    if (!t_yr || !tau || !arg_vals[0] || !arg_vals[1] || !arg_vals[2] ||
        !arg_vals[3] || !arg_vals[4] || !targets[0] || !targets[1] || !targets[2]) {
        fprintf(stderr, "ERROR: out of memory in Step 2\n");
        goto cleanup;
    }

    double span = t_end - t_start;
    uint64_t rng = 0x9E3779B97F4A7C15ULL;

    for (int i = 0; i < N_FIT_SAMPLES; ++i) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        double u = (double)((rng >> 11) & 0x1FFFFFFFFFFFFFULL) * (1.0 / 9007199254740992.0);
        double jed;
        if (i == 0)                      jed = t_start;
        else if (i == N_FIT_SAMPLES - 1) jed = t_end;
        else                             jed = t_start + (((double)i + u) / (double)N_FIT_SAMPLES) * span;

        t_yr[i] = (jed - t_mid) / JULIAN_YEAR;
        tau[i]  = t_yr[i] / t_half_yr;

        for (int a = 0; a < 5; ++a) {
            arg_vals[a][i] = eval_poly(&arg_poly[a * ap_stride], ARG_POLY_DEG, tau[i], 1.0 / t_half_yr, NULL);
        }
        double qE = eval_poly(&arg_poly[5 * ap_stride], ARG_POLY_DEG, tau[i], 1.0 / t_half_yr, NULL);
        double pE = eval_poly(&arg_poly[6 * ap_stride], ARG_POLY_DEG, tau[i], 1.0 / t_half_yr, NULL);

        double pm[3], rm_j[3], rm[3];
        if (te_eval_body(&eph, TE_BODY_MOON_GEO, jed, pm, NULL) != 0) {
            fprintf(stderr, "ERROR: te_eval_body(MOON_GEO) failed in Step 2 at JED %.2f\n", jed);
            goto cleanup;
        }
        icrf_to_eclip(pm, rm_j);
        j2000_eclip_to_date(rm_j, qE, pE, rm);

        double r_mag = sqrt(rm[0]*rm[0] + rm[1]*rm[1] + rm[2]*rm[2]);
        double lon   = atan2(rm[1], rm[0]);
        double lat   = asin(rm[2] / r_mag);

        targets[0][i] = wrap_rad_pi(lon - arg_vals[4][i]);
        targets[1][i] = lat;
        targets[2][i] = r_mag;
    }

    /* STEP 3: Collinearity-free Delaunay + J2 + Planetary Fit -> Prune -> Pass 2 */
    TermBasis tb;
    for (int a = 0; a < 5; ++a) tb.arg_rate[a] = d_rates[a];
    build_moon_basis(&tb, f_V, f_E, f_M, f_J, f_S);

    int n_cols = 0;
    int est_cols = SEC_POLY_DEG + 1;
    for (int i = 0; i < tb.count; ++i) est_cols += 2 * ((int)tb.list[i].deg + 1);
    printf("Pass 1 (collinearity-free basis): %d candidate terms (%d cols, M=%d)...\n",
           tb.count, est_cols, N_FIT_SAMPLES / 5);
    if (fit_moon_cholesky(N_FIT_SAMPLES, 5, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG,
                          &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Pass 1 Cholesky failed\n"); goto cleanup;
    }

    TermBasis pruned = tb;
    pruned.count = 0;
    {
        int col = SEC_POLY_DEG + 1;
        for (int f = 0; f < tb.count; ++f) {
            uint8_t deg = tb.list[f].deg;
            int best_deg = -1;
            for (uint8_t m = 0; m <= deg; ++m) {
                double c_lon = hypot(coeffs_flat[(size_t)0 * n_cols + col], coeffs_flat[(size_t)0 * n_cols + col + 1]) * RAD_TO_ARCSEC;
                double c_lat = hypot(coeffs_flat[(size_t)1 * n_cols + col], coeffs_flat[(size_t)1 * n_cols + col + 1]) * RAD_TO_ARCSEC;
                double c_r   = hypot(coeffs_flat[(size_t)2 * n_cols + col], coeffs_flat[(size_t)2 * n_cols + col + 1]) * (RAD_TO_ARCSEC / 384400.0);
                double imp   = sqrt(c_lon*c_lon + c_lat*c_lat + c_r*c_r);
                if (imp >= PRUNE_THRESH_AS) best_deg = (int)m;
                col += 2;
            }
            if (best_deg >= 0) {
                pruned.list[pruned.count] = tb.list[f];
                pruned.list[pruned.count].deg = (uint8_t)best_deg;
                pruned.count++;
            }
        }
    }
    {
        int n_use = (N_FIT_SAMPLES + 5 - 1) / 5;
        double *res_as[3] = {NULL, NULL, NULL};
        for (int e = 0; e < 3; ++e) res_as[e] = (double *)malloc((size_t)n_use * sizeof(double));
        if (!res_as[0] || !res_as[1] || !res_as[2]) {
            for (int e = 0; e < 3; ++e) free(res_as[e]);
            fprintf(stderr, "ERROR: out of memory allocating residual buffers\n");
            goto cleanup;
        }
        eval_fit_residual(N_FIT_SAMPLES, 5, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG,
                          n_cols, coeffs_flat, res_as);
        double r0 = 0.0, r1 = 0.0, r2 = 0.0;
        for (int k = 0; k < n_use; ++k) {
            r0 += res_as[0][k]*res_as[0][k];
            r1 += res_as[1][k]*res_as[1][k];
            r2 += res_as[2][k]*res_as[2][k];
        }
        printf("Pass 1 fit RMS: d_lon=%.3f\" d_lat=%.3f\" d_r=%.3f\"\n",
               sqrt(r0/n_use), sqrt(r1/n_use), sqrt(r2/n_use));

        int added = hunt_slow_peaks(N_FIT_SAMPLES, 5, t_yr, res_as, 2.0 * t_half_yr, &pruned);
        for (int e = 0; e < 3; ++e) free(res_as[e]);
        if (added < 0) {
            fprintf(stderr, "ERROR: slow-band peak hunter failed\n");
            goto cleanup;
        }
        printf("Slow-band alias-free peak hunter added %d new terms (total %d).\n", added, pruned.count);
    }

    free(coeffs_flat); coeffs_flat = NULL;
    tb = pruned;

    printf("Pass 2 (pruned >= %.3f\" + hunted peaks): %d terms (M=%d)...\n",
           PRUNE_THRESH_AS, tb.count, N_FIT_SAMPLES);
    if (fit_moon_cholesky(N_FIT_SAMPLES, 1, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG,
                          &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Pass 2 Cholesky failed\n"); goto cleanup;
    }
    printf("Pass 2 solved: %d terms -> %d cols (POLY_DEG=%d, Ridge=%.1e)\n",
           tb.count, n_cols, SEC_POLY_DEG, RIDGE_ALPHA);

    /* STEP 4: Write standalone moon_poisson.bin */
    MoonPoissonHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "MOONPOIS", 8);
    hdr.version      = 1u;
    hdr.arg_poly_deg = ARG_POLY_DEG;
    hdr.poly_deg     = SEC_POLY_DEG;
    hdr.n_terms      = (uint32_t)tb.count;
    hdr.n_cols       = (uint32_t)n_cols;
    hdr.reserved     = 0u;
    hdr.t_start      = t_start;
    hdr.t_end        = t_end;
    hdr.t_mid        = t_mid;
    hdr.t_half_yr    = t_half_yr;

    if (te_ensure_parent_dirs(out_path) != 0) {
        fprintf(stderr, "ERROR: failed creating parent directories for %s\n", out_path);
        goto cleanup;
    }
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("Failed to open output file"); goto cleanup; }
    int wok = (fwrite(&hdr, sizeof(hdr), 1, out) == 1 &&
               fwrite(arg_poly, sizeof(double), (size_t)N_ARG_POLYS * (size_t)ap_stride, out) == (size_t)N_ARG_POLYS * (size_t)ap_stride &&
               fwrite(tb.list, sizeof(MoonPoissonTerm), (size_t)tb.count, out) == (size_t)tb.count &&
               fwrite(coeffs_flat, sizeof(double), 3u * (size_t)n_cols, out) == 3u * (size_t)n_cols);
    if (fclose(out) != 0) wok = 0;
    if (!wok) { fprintf(stderr, "ERROR: write failed\n"); goto cleanup; }

    size_t total_bytes = sizeof(hdr)
                       + (size_t)N_ARG_POLYS * (size_t)ap_stride * sizeof(double)
                       + (size_t)tb.count * sizeof(MoonPoissonTerm)
                       + 3u * (size_t)n_cols * sizeof(double);
    printf("\nWrote %s (%zu bytes, %.2f KB)\n", out_path, total_bytes, (double)total_bytes / 1024.0);

    /* STEP 5: Direct 50,000-epoch off-grid verification vs. DE441.eph via te441 */
    double rms_km = 0, max_km = 0, rms_as = 0, max_as = 0, rms_v = 0, max_v = 0, worst_jed = t_start;
    if (gm_verify_body_vs_eph(&eph, out_path, TE_BODY_MOON_GEO, VERIFY_EPOCHS,
                              &rms_km, &max_km, &rms_as, &max_as,
                              &rms_v, &max_v, &worst_jed) != 0) {
        fprintf(stderr, "ERROR: verification failed for %s\n", out_path);
        goto cleanup;
    }
    printf("\nOff-grid verification (%d epochs vs %s via te441):\n", VERIFY_EPOCHS, eph_path);
    printf("  3D Position Error : RMS = %10.3f km    | Max = %10.3f km (at JED %.2f)\n",
           rms_km, max_km, worst_jed);
    printf("  Angular Error     : RMS = %10.3f\"     | Max = %10.3f\"\n", rms_as, max_as);
    printf("  3D Velocity Error : RMS =  %.3e km/s | Max =  %.3e km/s\n", rms_v, max_v);

    exit_code = 0;
cleanup:
    te_close(&eph);
    free(ec_tau); free(ec_q); free(ec_p);
    free(at_tau); free(u_W1); free(u_varpi); free(u_Omega); free(u_LE); free(u_vpE);
    free(t_yr); free(tau); free(coeffs_flat);
    for (int a = 0; a < 5; ++a) free(arg_vals[a]);
    for (int e = 0; e < 3; ++e) free(targets[e]);
    return exit_code;
}
