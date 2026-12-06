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
 * build_uranus_poisson.c
 * ======================
 * Standalone C17 builder that fits Uranus System Barycenter (DE441 ipt[6],
 * SSB ICRF) across the exact full JPL DE441 span (JED -3027215.5 to 7930192.5)
 * using an equinoctial time-polynomial Poisson series ("URANPOIS", 56-byte
 * header), prunes negligible terms in a second pass, and independently
 * verifies position, angular, and analytical velocity errors across 50,000
 * epochs against DE441.eph.
 *
 * Usage:
 *   build_uranus_poisson [de441.eph] [out_uranus_poisson.bin]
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
#include "gen_mkdir.h"

#ifndef M_PI
  #define M_PI 3.14159265358979323846264338327950288
#endif

#define REC_DOUBLES      1018
#define REC_BYTES        (REC_DOUBLES * (int64_t)sizeof(double))
#define DE_NEPTUNE_INDEX 7
#define DE_URANUS_INDEX  6
#define DE_SATURN_INDEX  5
#define DE_JUPITER_INDEX 4

#define AU_KM            149597870.7
#define SEC_PER_DAY      86400.0
#define JULIAN_YEAR      365.25
#define SEC_PER_JYR      (JULIAN_YEAR * SEC_PER_DAY)
#define TWO_PI           (2.0 * M_PI)
#define RAD_TO_DEG       (180.0 / M_PI)
#define DEG_TO_RAD       (M_PI / 180.0)
#define MU_SSB           (1.3271244004193938e11 * (1.0 + 1.3419e-3))

#define N_SAMPLES        30001 /* dt ~ 1.00 yr, Nyquist ~ 2.00 yr (< 5*J = 2.37 yr) */
#define VERIFY_EPOCHS    50000
#define POLY_DEG         5     /* Quintic secular polynomial across 30,000 yr */
#define SLOW_PERIOD_YR   2000.0
#define MAX_PERIOD_YR    25000.0
#define RIDGE_ALPHA      1e-4
#define PRUNE_THRESH_KM  150.0 /* Drop frequencies with < 150 km (~0.011") peak impact */
#define MAX_FREQS        1400

static const double ICRF_TO_J2000_ECLIP[3][3] = {
    {  9.9999999999999423e-01, -7.0782797441991980e-08,  8.0561489389971497e-08 },
    {  3.2896444238031943e-08,  9.1748212991456968e-01,  3.9777699944494449e-01 },
    { -1.0206949565339592e-07, -3.9777699944493955e-01,  9.1748212991456679e-01 }
};

typedef struct {
    char     magic[8];  /* "URANPOIS" */
    uint32_t version;   /* 1 */
    uint32_t poly_deg;
    uint32_t n_freqs;
    uint32_t n_cols;
    double   t_start;
    double   t_end;
    double   t_mid;
    double   t_half_yr;
} UranusPoissonHeader;

typedef struct {
    double   freq_cy_yr;
    uint32_t deg;
    uint32_t reserved;
} UranusPoissonFreq;

_Static_assert(sizeof(UranusPoissonHeader) == 56, "UranusPoissonHeader must be 56 bytes");
_Static_assert(sizeof(UranusPoissonFreq) == 16, "UranusPoissonFreq must be 16 bytes");

/* Portable 64-bit file seek required for multi-GB JPL DE441.eph. */
static int seek64(FILE *fp, int64_t offset, int origin) {
#if defined(_WIN32)
    return _fseeki64(fp, offset, origin);
#else
    return fseeko(fp, (off_t)offset, origin);
#endif
}

/* Evaluate one body or series from an already-loaded 32-day JPL DE441 record. */
static void eval_de441_body(const double *rec, const int32_t ipt[3], double granule,
                            double dt, double pos[3], double vel[3]) {
    int offset = ipt[0] - 1;
    int ncoeff = ipt[1];
    int nsub   = ipt[2];

    double sub_len = granule / (double)nsub;
    int    sub_idx = (int)floor(dt / sub_len);
    if (sub_idx < 0) sub_idx = 0;
    if (sub_idx >= nsub) sub_idx = nsub - 1;

    double x = (2.0 * (dt - sub_idx * sub_len) / sub_len) - 1.0;
    if (x < -1.0) x = -1.0;
    if (x >  1.0) x =  1.0;

    double vel_scale = 2.0 / (sub_len * SEC_PER_DAY);
    double two_x     = 2.0 * x;
    int    base      = offset + sub_idx * 3 * ncoeff;

    for (int axis = 0; axis < 3; ++axis) {
        const double *c = &rec[base + axis * ncoeff];
        double t0 = 1.0, t1 = x;
        double d0 = 0.0, d1 = 1.0;
        double p  = c[0] * t0 + c[1] * t1;
        double v  = c[1] * d1;
        for (int k = 2; k < ncoeff; ++k) {
            double tk = two_x * t1 - t0;
            double dk = 2.0 * t1 + two_x * d1 - d0;
            p += c[k] * tk;
            v += c[k] * dk;
            t0 = t1; t1 = tk;
            d0 = d1; d1 = dk;
        }
        pos[axis] = p;
        if (vel) vel[axis] = v * vel_scale;
    }
}

/* Convert ICRF Cartesian (r, v) to J2000 ecliptic non-singular equinoctial elements (a, lam, k, h, q, p). */
static void state_to_equinoctial(const double r_icrf[3], const double v_icrf[3],
                                 double *a_au, double *lam_rad,
                                 double *k_eq, double *h_eq,
                                 double *q_eq, double *p_eq) {
    double r[3], v[3];
    for (int i = 0; i < 3; ++i) {
        r[i] = ICRF_TO_J2000_ECLIP[i][0] * r_icrf[0]
             + ICRF_TO_J2000_ECLIP[i][1] * r_icrf[1]
             + ICRF_TO_J2000_ECLIP[i][2] * r_icrf[2];
        v[i] = ICRF_TO_J2000_ECLIP[i][0] * v_icrf[0]
             + ICRF_TO_J2000_ECLIP[i][1] * v_icrf[1]
             + ICRF_TO_J2000_ECLIP[i][2] * v_icrf[2];
    }

    double r_mag = sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
    double v2    = v[0]*v[0] + v[1]*v[1] + v[2]*v[2];

    double hv[3] = {
        r[1]*v[2] - r[2]*v[1],
        r[2]*v[0] - r[0]*v[2],
        r[0]*v[1] - r[1]*v[0]
    };
    double h_mag = sqrt(hv[0]*hv[0] + hv[1]*hv[1] + hv[2]*hv[2]);
    double h_hat[3] = { hv[0]/h_mag, hv[1]/h_mag, hv[2]/h_mag };

    double denom_h = 1.0 + h_hat[2];
    double q = -h_hat[1] / denom_h;
    double p =  h_hat[0] / denom_h;

    double s2 = 1.0 + q*q + p*p;
    double inv_s2 = 1.0 / s2;
    double f_vec[3] = { (1.0 + q*q - p*p) * inv_s2, (2.0 * q * p) * inv_s2, (-2.0 * p) * inv_s2 };
    double g_vec[3] = { (2.0 * q * p) * inv_s2, (1.0 - q*q + p*p) * inv_s2, ( 2.0 * q) * inv_s2 };

    double vxh[3] = {
        v[1]*hv[2] - v[2]*hv[1],
        v[2]*hv[0] - v[0]*hv[2],
        v[0]*hv[1] - v[1]*hv[0]
    };
    double ev[3] = {
        vxh[0] / MU_SSB - r[0] / r_mag,
        vxh[1] / MU_SSB - r[1] / r_mag,
        vxh[2] / MU_SSB - r[2] / r_mag
    };
    double k = ev[0]*f_vec[0] + ev[1]*f_vec[1] + ev[2]*f_vec[2];
    double h = ev[0]*g_vec[0] + ev[1]*g_vec[1] + ev[2]*g_vec[2];

    double a_km = -MU_SSB / (v2 - 2.0 * MU_SSB / r_mag);

    double X1 = r[0]*f_vec[0] + r[1]*f_vec[1] + r[2]*f_vec[2];
    double Y1 = r[0]*g_vec[0] + r[1]*g_vec[1] + r[2]*g_vec[2];

    double s_e = sqrt(1.0 - k*k - h*h);
    double b   = 1.0 / (1.0 + s_e);
    double cF  = k + ((1.0 - k*k*b) * X1 - h*k*b * Y1) / (a_km * s_e);
    double sF  = h + ((1.0 - h*h*b) * Y1 - h*k*b * X1) / (a_km * s_e);
    double F   = atan2(sF, cF);
    double lam = fmod(F - k * sin(F) + h * cos(F), TWO_PI);
    if (lam < 0.0) lam += TWO_PI;

    *a_au    = a_km / AU_KM;
    *lam_rad = lam;
    *k_eq    = k;
    *h_eq    = h;
    *q_eq    = q;
    *p_eq    = p;
}

/* In-place dense lower-triangular Cholesky factorization (A = L * L^T) of the normal matrix. */
static int cholesky_factor(int n, double *A) {
    for (int j = 0; j < n; ++j) {
        double sum = A[(size_t)j * (size_t)n + (size_t)j];
        for (int k = 0; k < j; ++k) {
            double v = A[(size_t)j * (size_t)n + (size_t)k];
            sum -= v * v;
        }
        if (sum <= 0.0) return -1;
        double diag = sqrt(sum);
        A[(size_t)j * (size_t)n + (size_t)j] = diag;
        double inv_diag = 1.0 / diag;
        for (int i = j + 1; i < n; ++i) {
            double s = A[(size_t)i * (size_t)n + (size_t)j];
            for (int k = 0; k < j; ++k) {
                s -= A[(size_t)i * (size_t)n + (size_t)k] *
                     A[(size_t)j * (size_t)n + (size_t)k];
            }
            A[(size_t)i * (size_t)n + (size_t)j] = s * inv_diag;
        }
    }
    return 0;
}

/* Solve L * L^T * x = b via forward and backward triangular substitution. */
static void cholesky_solve(int n, const double *L, const double *b, double *x) {
    for (int i = 0; i < n; ++i) {
        double s = b[i];
        for (int k = 0; k < i; ++k) s -= L[(size_t)i * (size_t)n + (size_t)k] * x[k];
        x[i] = s / L[(size_t)i * (size_t)n + (size_t)i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (int k = i + 1; k < n; ++k) s -= L[(size_t)k * (size_t)n + (size_t)i] * x[k];
        x[i] = s / L[(size_t)i * (size_t)n + (size_t)i];
    }
}

/* Measure empirical mean orbital frequency (cycles/yr) by unwrapping ecliptic longitude over 30,000 yr. */
static double measure_mean_motion(FILE *fp, const double ss[3], const int32_t ipt[3],
                                  int64_t max_rec) {
    const int ns = 15001; /* dt = 2.0 yr, safely below T_J / 2 = 5.93 yr */
    double t_start = ss[0], t_end = ss[1], t_mid = 0.5 * (t_start + t_end);
    int64_t cached = -1;
    double rec[REC_DOUBLES];
    double prev_lam = 0.0, unwrap_off = 0.0;
    double st = 0.0, st2 = 0.0, sy = 0.0, sty = 0.0;

    for (int i = 0; i < ns; ++i) {
        double jed = t_start + ((double)i / (double)(ns - 1)) * (t_end - t_start);
        double ty  = (jed - t_mid) / JULIAN_YEAR;
        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached) {
            seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET);
            fread(rec, sizeof(double), REC_DOUBLES, fp);
            cached = rec_idx;
        }
        double pos[3], vel[3];
        eval_de441_body(rec, ipt, ss[2], jed - rec[0], pos, vel);
        double a, lam, k, h, q, p;
        state_to_equinoctial(pos, vel, &a, &lam, &k, &h, &q, &p);
        if (i > 0) {
            double dl = lam - prev_lam;
            if (dl > M_PI)       unwrap_off -= TWO_PI;
            else if (dl < -M_PI) unwrap_off += TWO_PI;
        }
        prev_lam = lam;
        double cy = (lam + unwrap_off) / TWO_PI;
        st += ty; st2 += ty * ty; sy += cy; sty += ty * cy;
    }
    return (ns * sty - st * sy) / (ns * st2 - st * st);
}

typedef struct {
    UranusPoissonFreq list[MAX_FREQS];
    int count;
    double f_min;
    double f_max;
    double f_slow_thresh;
    double min_df;
} FreqBasis;

/* Add a candidate periodic term/frequency if within band limits and Rayleigh-separated from existing lines. */
static void add_cand(FreqBasis *fb, double f, uint32_t deg_override) {
    if (f < 0.0) f = -f;
    if (f < fb->f_min || f >= fb->f_max) return;
    for (int i = 0; i < fb->count; ++i) {
        if (fabs(f - fb->list[i].freq_cy_yr) < fb->min_df) return;
    }
    if (fb->count >= MAX_FREQS) return;
    uint32_t deg = deg_override;
    if (deg == 99u) {
        deg = (f >= fb->f_slow_thresh) ? 1u : 0u;
    }
    fb->list[fb->count].freq_cy_yr = f;
    fb->list[fb->count].deg        = deg;
    fb->list[fb->count].reserved   = 0u;
    fb->count++;
}

/* Populate the theoretical synodic, resonance, and secular perturbation candidate basis. */
static void build_uranus_basis(FreqBasis *fb, double f_J, double f_S, double f_U, double f_N,
                               double f_nyq, double min_df) {
    fb->count         = 0;
    fb->f_min         = 1.0 / MAX_PERIOD_YR;
    fb->f_max         = 0.92 * f_nyq;
    fb->f_slow_thresh = 1.0 / SLOW_PERIOD_YR;
    fb->min_df        = min_df;

    double f_2N_U = fabs(2.0 * f_N - f_U);       /* Uranus-Neptune 2:1 (~4,234 yr) */
    double f_S_3U = fabs(f_S - 3.0 * f_U);       /* Saturn-Uranus 3:1 (~569 yr) */
    double f_GI   = fabs(5.0 * f_S - 2.0 * f_J); /* Jupiter-Saturn Great Inequality (~883 yr) */
    double f_g6   = 1.0 / 45876.0;               /* Saturn perihelion secular mode g_6 */
    double f_s6   = 1.0 / 49200.0;               /* Saturn node secular mode s_6 */

    /* 1. High-priority primaries & near-resonances with high Poisson degree */
    add_cand(fb, f_2N_U, 4u);
    add_cand(fb, 2.0 * f_2N_U, 3u);
    add_cand(fb, 3.0 * f_2N_U, 3u);
    add_cand(fb, 4.0 * f_2N_U, 2u);
    add_cand(fb, 5.0 * f_2N_U, 2u);

    add_cand(fb, f_S_3U, 3u);
    add_cand(fb, 2.0 * f_S_3U, 2u);
    add_cand(fb, 3.0 * f_S_3U, 2u);

    add_cand(fb, f_GI, 3u);
    add_cand(fb, 2.0 * f_GI, 2u);

    add_cand(fb, f_U, 3u);
    add_cand(fb, 2.0 * f_U, 2u);
    add_cand(fb, 3.0 * f_U, 2u);
    add_cand(fb, f_S, 3u);
    add_cand(fb, 2.0 * f_S, 2u);
    add_cand(fb, f_J, 3u);
    add_cand(fb, 2.0 * f_J, 2u);
    add_cand(fb, f_N, 3u);

    add_cand(fb, fabs(f_U - f_N), 3u);
    add_cand(fb, fabs(2.0 * (f_U - f_N)), 2u);
    add_cand(fb, fabs(3.0 * (f_U - f_N)), 2u);
    add_cand(fb, fabs(f_S - f_U), 3u);
    add_cand(fb, fabs(2.0 * (f_S - f_U)), 2u);
    add_cand(fb, fabs(f_S - 2.0 * f_U), 3u);
    add_cand(fb, fabs(f_J - f_U), 2u);

    /* 1b. Secular g_6 / s_6 sidebands on 2*N - U, S - 3*U, and GI */
    for (int m = 1; m <= 4; ++m) {
        add_cand(fb, m * f_2N_U + f_g6, 1u);
        add_cand(fb, m * f_2N_U - f_g6, 1u);
        add_cand(fb, m * f_2N_U + 2.0 * f_g6, 0u);
        add_cand(fb, m * f_2N_U - 2.0 * f_g6, 0u);
        add_cand(fb, m * f_2N_U + f_s6, 0u);
        add_cand(fb, m * f_2N_U - f_s6, 0u);
    }
    for (int m = 1; m <= 3; ++m) {
        add_cand(fb, m * f_S_3U + f_g6, 1u);
        add_cand(fb, m * f_S_3U - f_g6, 1u);
        add_cand(fb, m * f_S_3U + 2.0 * f_g6, 0u);
        add_cand(fb, m * f_S_3U - 2.0 * f_g6, 0u);
        add_cand(fb, m * f_S_3U + f_s6, 0u);
        add_cand(fb, m * f_S_3U - f_s6, 0u);
    }
    /* Secular g_6 / 2*g_6 sidebands on the Saturn-Uranus resonant/synodic family */
    const double su_fams[] = {
        fabs(f_S - f_U),
        fabs(f_S - 2.0 * f_U),
        fabs(2.0 * f_S - 2.0 * f_U),
        fabs(2.0 * f_S - 3.0 * f_U),
        fabs(2.0 * f_S - 4.0 * f_U),
        fabs(2.0 * f_S - 5.0 * f_U),
        fabs(2.0 * f_S - 6.0 * f_U),
        fabs(3.0 * f_S - 3.0 * f_U),
        fabs(3.0 * f_S - 4.0 * f_U),
        fabs(3.0 * f_S - 5.0 * f_U),
        fabs(f_J - 2.0 * f_S),
        fabs(f_J - 2.0 * f_S + f_U),
        fabs(f_J - 2.0 * f_S - f_U)
    };
    for (size_t s = 0; s < sizeof(su_fams) / sizeof(su_fams[0]); ++s) {
        add_cand(fb, su_fams[s], 2u);
        add_cand(fb, su_fams[s] + f_g6, 1u);
        add_cand(fb, su_fams[s] - f_g6, 1u);
        add_cand(fb, su_fams[s] + 2.0 * f_g6, 1u);
        add_cand(fb, su_fams[s] - 2.0 * f_g6, 1u);
        add_cand(fb, su_fams[s] + f_s6, 0u);
        add_cand(fb, su_fams[s] - f_s6, 0u);
    }
    add_cand(fb, f_GI + f_g6, 1u);
    add_cand(fb, f_GI - f_g6, 1u);
    add_cand(fb, f_GI + 2.0 * f_g6, 0u);
    add_cand(fb, f_GI - 2.0 * f_g6, 0u);

    /* 2. Harmonics & sidebands of 2*N - U and S - 3*U */
    for (int m = 1; m <= 10; ++m) add_cand(fb, m * f_2N_U, 1u);
    for (int m = 1; m <= 6; ++m)  add_cand(fb, m * f_S_3U, 1u);
    for (int m = -4; m <= 4; ++m) {
        if (m == 0) continue;
        add_cand(fb, f_U + m * f_2N_U, 1u);
        add_cand(fb, 2.0 * f_U + m * f_2N_U, 99u);
        add_cand(fb, f_N + m * f_2N_U, 99u);
        add_cand(fb, f_S + m * f_2N_U, 99u);
        add_cand(fb, f_J + m * f_2N_U, 99u);
        add_cand(fb, f_S_3U + m * f_2N_U, 1u);
        add_cand(fb, f_GI + m * f_2N_U, 99u);
    }
    for (int m = -3; m <= 3; ++m) {
        if (m == 0) continue;
        add_cand(fb, f_U + m * f_S_3U, 1u);
        add_cand(fb, f_S + m * f_S_3U, 99u);
        add_cand(fb, f_J + m * f_S_3U, 99u);
        add_cand(fb, f_N + m * f_S_3U, 99u);
    }

    /* 3. Uranus-Neptune synodic harmonics & grid */
    for (int m = 1; m <= 10; ++m) {
        add_cand(fb, m * fabs(f_U - f_N), 1u);
        add_cand(fb, m * fabs(f_U - f_N) + f_U, 99u);
        add_cand(fb, m * fabs(f_U - f_N) - f_U, 99u);
    }
    for (int ku = 0; ku <= 6; ++ku) {
        for (int kn = -8; kn <= 8; ++kn) {
            if (ku == 0 && kn == 0) continue;
            add_cand(fb, ku * f_U + kn * f_N, 99u);
        }
    }

    /* 4. Saturn-Uranus synodic harmonics & grid */
    for (int m = 1; m <= 8; ++m) {
        add_cand(fb, m * fabs(f_S - f_U), 1u);
        add_cand(fb, m * fabs(f_S - f_U) + f_U, 99u);
        add_cand(fb, m * fabs(f_S - f_U) - f_U, 99u);
    }
    for (int ks = 1; ks <= 4; ++ks) {
        for (int ku = -8; ku <= 5; ++ku)
            add_cand(fb, ks * f_S + ku * f_U, 99u);
    }

    /* 5. Jupiter-Uranus synodic grid */
    for (int kj = 1; kj <= 4; ++kj) {
        for (int ku = -5; ku <= 4; ++ku)
            add_cand(fb, kj * f_J + ku * f_U, 99u);
    }

    /* 6. Giant-planet mutual inequalities (J-S, J-N, S-N) + U sidebands */
    for (int kj = 1; kj <= 3; ++kj) {
        for (int ks = -6; ks <= 2; ++ks) {
            if (ks == 0) continue;
            double f = kj * f_J + ks * f_S;
            add_cand(fb, f, 99u);
            add_cand(fb, f + f_U, 99u);
            add_cand(fb, f - f_U, 99u);
        }
    }
    for (int ks = 1; ks <= 2; ++ks) {
        for (int kn = -3; kn <= 2; ++kn) {
            if (kn == 0) continue;
            double f = ks * f_S + kn * f_N;
            add_cand(fb, f, 99u);
            add_cand(fb, f + f_U, 99u);
            add_cand(fb, f - f_U, 99u);
        }
    }

    /* 7. 3-body S-U-N and J-S-U combinations */
    for (int ks = -1; ks <= 1; ++ks) {
        for (int ku = -4; ku <= 4; ++ku) {
            for (int kn = -3; kn <= 3; ++kn) {
                if (ks == 0 || ku == 0 || kn == 0) continue;
                add_cand(fb, ks * f_S + ku * f_U + kn * f_N, 99u);
            }
        }
    }
    for (int kj = -1; kj <= 1; ++kj) {
        for (int ks = -3; ks <= 3; ++ks) {
            for (int ku = -3; ku <= 3; ++ku) {
                if (kj == 0 || ks == 0 || ku == 0) continue;
                add_cand(fb, kj * f_J + ks * f_S + ku * f_U, 99u);
            }
        }
    }
}

/* In-place Cooley-Tukey radix-2 FFT for empirical residual spectral analysis. */
static void fft_radix2(int n, double *re, double *im) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = -TWO_PI / (double)len;
        double wr_step = cos(ang), wi_step = sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            int half = len >> 1;
            for (int j = 0; j < half; ++j) {
                int u = i + j, v = u + half;
                double vr = re[v]*wr - im[v]*wi;
                double vi = re[v]*wi + im[v]*wr;
                re[v] = re[u] - vr; im[v] = im[u] - vi;
                re[u] += vr;        im[u] += vi;
                double nwr = wr*wr_step - wi*wi_step;
                wi = wr*wi_step + wi*wr_step;
                wr = nwr;
            }
        }
    }
}

/* Evaluate continuous Hann-windowed DFT power at arbitrary frequency for sub-bin NAFF refinement. */
static double hann_proj_power(int n, double t0, double dt, const double *wsig, double f_cy_yr) {
    double w = TWO_PI * f_cy_yr;
    double c = cos(w * t0), s = sin(w * t0);
    double dc = cos(w * dt), ds = sin(w * dt);
    double sr = 0.0, si = 0.0;
    for (int i = 0; i < n; ++i) {
        double v = wsig[i];
        sr += v * c;
        si += v * s;
        double nc = c * dc - s * ds;
        s = s * dc + c * ds;
        c = nc;
    }
    return sr * sr + si * si;
}

/* Discover dominant unmodeled residual spectral lines via FFT + golden-section NAFF refinement. */
static void add_residual_naff_freqs(FreqBasis *fb, int n_samples, const double *t_yr,
                                    const double *res_in, int n_add, uint32_t deg_assign) {
    const int n_fft = 16384; /* dt ~ 1.83 yr */
    double *re   = (double *)malloc((size_t)n_fft * sizeof(double));
    double *im   = (double *)malloc((size_t)n_fft * sizeof(double));
    double *sig  = (double *)malloc((size_t)n_fft * sizeof(double));
    double *wsig = (double *)malloc((size_t)n_fft * sizeof(double));
    double *hann = (double *)malloc((size_t)n_fft * sizeof(double));

    double t0 = t_yr[0];
    double dt = (t_yr[n_samples - 1] - t_yr[0]) / (double)(n_fft - 1);
    for (int i = 0; i < n_fft; ++i) {
        double pos = ((double)i / (double)(n_fft - 1)) * (double)(n_samples - 1);
        int idx = (int)floor(pos);
        if (idx >= n_samples - 1) idx = n_samples - 2;
        double frac = pos - (double)idx;
        sig[i]  = res_in[idx] * (1.0 - frac) + res_in[idx + 1] * frac;
        hann[i] = 0.5 * (1.0 - cos(TWO_PI * (double)i / (double)(n_fft - 1)));
    }

    double df_fft = 1.0 / ((double)n_fft * dt);
    int b_min = (int)ceil(fb->f_min / df_fft);
    if (b_min < 1) b_min = 1;
    int b_max = (int)floor(fb->f_max / df_fft);
    if (b_max >= n_fft / 2) b_max = n_fft / 2 - 1;

    for (int k = 0; k < n_add; ++k) {
        for (int i = 0; i < n_fft; ++i) {
            wsig[i] = sig[i] * hann[i];
            re[i] = wsig[i];
            im[i] = 0.0;
        }
        fft_radix2(n_fft, re, im);

        int best_b = -1;
        double best_p = -1.0;
        for (int b = b_min; b <= b_max; ++b) {
            double f = (double)b * df_fft;
            int close = 0;
            for (int j = 0; j < fb->count; ++j) {
                if (fabs(f - fb->list[j].freq_cy_yr) < fb->min_df) { close = 1; break; }
            }
            if (close) continue;
            double p = re[b]*re[b] + im[b]*im[b];
            if (p > best_p) { best_p = p; best_b = b; }
        }
        if (best_b < 0 || best_p <= 0.0) break;

        double lo = ((double)best_b - 1.2) * df_fft;
        double hi = ((double)best_b + 1.2) * df_fft;
        if (lo < fb->f_min) lo = fb->f_min;
        if (hi > fb->f_max) hi = fb->f_max;
        for (int j = 0; j < fb->count; ++j) {
            double fj = fb->list[j].freq_cy_yr;
            if (fj < best_b * df_fft && fj + fb->min_df > lo) lo = fj + fb->min_df;
            if (fj > best_b * df_fft && fj - fb->min_df < hi) hi = fj - fb->min_df;
        }
        double f_opt = (double)best_b * df_fft;
        if (hi > lo) {
            const double inv_phi = 0.6180339887498949;
            double cp = hi - inv_phi * (hi - lo), dp = lo + inv_phi * (hi - lo);
            double fc = hann_proj_power(n_fft, t0, dt, wsig, cp);
            double fd = hann_proj_power(n_fft, t0, dt, wsig, dp);
            for (int it = 0; it < 22; ++it) {
                if (fc > fd) {
                    hi = dp; dp = cp; fd = fc;
                    cp = hi - inv_phi * (hi - lo);
                    fc = hann_proj_power(n_fft, t0, dt, wsig, cp);
                } else {
                    lo = cp; cp = dp; fc = fd;
                    dp = lo + inv_phi * (hi - lo);
                    fd = hann_proj_power(n_fft, t0, dt, wsig, dp);
                }
            }
            f_opt = 0.5 * (lo + hi);
        }

        double w = TWO_PI * f_opt;
        double c = cos(w * t0), s = sin(w * t0), dc = cos(w * dt), ds = sin(w * dt);
        double cc = 0.0, ss = 0.0, cs = 0.0, yc = 0.0, ys = 0.0;
        for (int i = 0; i < n_fft; ++i) {
            cc += c*c; ss += s*s; cs += c*s; yc += sig[i]*c; ys += sig[i]*s;
            double nc = c*dc - s*ds; s = s*dc + c*ds; c = nc;
        }
        double det = cc*ss - cs*cs;
        if (det > 1e-12) {
            double ak = (yc*ss - ys*cs) / det, bk = (cc*ys - cs*yc) / det;
            c = cos(w * t0); s = sin(w * t0);
            for (int i = 0; i < n_fft; ++i) {
                sig[i] -= ak*c + bk*s;
                double nc = c*dc - s*ds; s = s*dc + c*ds; c = nc;
            }
        }
        add_cand(fb, f_opt, deg_assign);
    }

    free(re); free(im); free(sig); free(wsig); free(hann);
}

/* Assemble and solve the ridge-regularized multi-target normal equations (X^T X + alpha*I) C = X^T Y. */
static int fit_basis_cholesky(int n_samples, const double *t_yr, const double *tau,
                              double *elem[6], const FreqBasis *fb, int poly_deg,
                              int *out_n_cols, double **out_coeffs_flat) {
    int n_cols = poly_deg + 1;
    for (int i = 0; i < fb->count; ++i) n_cols += 2 * ((int)fb->list[i].deg + 1);

    double *A = (double *)malloc((size_t)n_samples * (size_t)n_cols * sizeof(double));
    if (!A) return -1;

    for (int i = 0; i < n_samples; ++i) {
        double *row = &A[(size_t)i * (size_t)n_cols];
        double tp = 1.0;
        for (int p = 0; p <= poly_deg; ++p) { row[p] = tp; tp *= tau[i]; }
        int col = poly_deg + 1;
        for (int f = 0; f < fb->count; ++f) {
            double ang = TWO_PI * fb->list[f].freq_cy_yr * t_yr[i];
            double ca = cos(ang), sa = sin(ang), mp = 1.0;
            for (uint32_t m = 0; m <= fb->list[f].deg; ++m) {
                row[col++] = mp * ca;
                row[col++] = mp * sa;
                mp *= tau[i];
            }
        }
    }

    double *ATA = (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
    double *ATb[6];
    double *coeffs_flat = (double *)calloc(6u * (size_t)n_cols, sizeof(double));
    for (int e = 0; e < 6; ++e) ATb[e] = (double *)calloc((size_t)n_cols, sizeof(double));

    for (int i = 0; i < n_samples; ++i) {
        const double *row = &A[(size_t)i * (size_t)n_cols];
        for (int e = 0; e < 6; ++e) {
            double ye = elem[e][i];
            for (int r = 0; r < n_cols; ++r) ATb[e][r] += row[r] * ye;
        }
        for (int r = 0; r < n_cols; ++r) {
            double vr = row[r];
            double *ar = &ATA[(size_t)r * (size_t)n_cols];
            for (int c = 0; c <= r; ++c) ar[c] += vr * row[c];
        }
    }
    free(A);

    for (int r = poly_deg + 1; r < n_cols; ++r) {
        ATA[(size_t)r * (size_t)n_cols + (size_t)r] += RIDGE_ALPHA;
    }

    int rc = cholesky_factor(n_cols, ATA);
    if (rc == 0) {
        for (int e = 0; e < 6; ++e) {
            cholesky_solve(n_cols, ATA, ATb[e], &coeffs_flat[(size_t)e * (size_t)n_cols]);
        }
    }
    free(ATA);
    for (int e = 0; e < 6; ++e) free(ATb[e]);
    if (rc != 0) {
        free(coeffs_flat);
        return -1;
    }
    *out_n_cols = n_cols;
    *out_coeffs_flat = coeffs_flat;
    return 0;
}

/* Independent in-builder evaluator reconstructing states and exact analytical rates for verification. */
static void eval_poisson_state(const UranusPoissonHeader *h,
                               const UranusPoissonFreq *freqs,
                               const double *coeffs,
                               double jed, double pos_km[3], double vel_kms[3]) {
    double t_yr     = (jed - h->t_mid) / JULIAN_YEAR;
    double inv_half = 1.0 / h->t_half_yr;
    double tau      = t_yr * inv_half;
    uint32_t n_cols = h->n_cols;

    double elem[6]  = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    double delem[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };

    double t_pow = 1.0, t_prev = 0.0;
    for (uint32_t p = 0; p <= h->poly_deg; ++p) {
        double dp_dt = (p > 0) ? ((double)p * t_prev * inv_half) : 0.0;
        for (int e = 0; e < 6; ++e) {
            double cv = coeffs[(size_t)e * n_cols + p];
            elem[e] += cv * t_pow;
            if (vel_kms && p > 0) delem[e] += cv * dp_dt;
        }
        t_prev = t_pow;
        t_pow *= tau;
    }

    uint32_t col = h->poly_deg + 1;
    for (uint32_t i = 0; i < h->n_freqs; ++i) {
        double w   = TWO_PI * freqs[i].freq_cy_yr;
        double ang = w * t_yr;
        double c   = cos(ang), s = sin(ang);
        uint32_t deg = freqs[i].deg;
        double mp = 1.0, m_prev = 0.0;
        for (uint32_t m = 0; m <= deg; ++m) {
            double tc = mp * c, ts = mp * s;
            if (vel_kms) {
                double dm_dt = (m > 0) ? ((double)m * m_prev * inv_half) : 0.0;
                double dtc = dm_dt * c - w * ts;
                double dts = dm_dt * s + w * tc;
                for (int e = 0; e < 6; ++e) {
                    const double *row = &coeffs[(size_t)e * n_cols + col];
                    elem[e]  += row[0] * tc  + row[1] * ts;
                    delem[e] += row[0] * dtc + row[1] * dts;
                }
            } else {
                for (int e = 0; e < 6; ++e) {
                    const double *row = &coeffs[(size_t)e * n_cols + col];
                    elem[e] += row[0] * tc + row[1] * ts;
                }
            }
            col += 2;
            m_prev = mp;
            mp *= tau;
        }
    }

    double a_km = elem[0] * AU_KM;
    double lam  = elem[1] * DEG_TO_RAD;
    double k_eq = elem[2], h_eq = elem[3], q_eq = elem[4], p_eq = elem[5];

    double lam_mod = fmod(lam, TWO_PI);
    if (lam_mod < 0.0) lam_mod += TWO_PI;

    double F = lam_mod + k_eq * sin(lam_mod) - h_eq * cos(lam_mod);
    for (int it = 0; it < 8; ++it) {
        double sF = sin(F), cF = cos(F);
        F -= (F - k_eq * sF + h_eq * cF - lam_mod) / (1.0 - k_eq * cF - h_eq * sF);
    }

    double sF = sin(F), cF = cos(F);
    double s_e = sqrt(1.0 - k_eq * k_eq - h_eq * h_eq);
    double b   = 1.0 / (1.0 + s_e);
    double hkb = h_eq * k_eq * b;

    double uX = (1.0 - h_eq * h_eq * b) * cF + hkb * sF - k_eq;
    double uY = (1.0 - k_eq * k_eq * b) * sF + hkb * cF - h_eq;
    double X1 = a_km * uX;
    double Y1 = a_km * uY;

    double s2 = 1.0 + q_eq * q_eq + p_eq * p_eq;
    double inv_s2 = 1.0 / s2;
    double f_vec[3] = { (1.0 + q_eq*q_eq - p_eq*p_eq)*inv_s2, (2.0*q_eq*p_eq)*inv_s2, (-2.0*p_eq)*inv_s2 };
    double g_vec[3] = { (2.0*q_eq*p_eq)*inv_s2, (1.0 - q_eq*q_eq + p_eq*p_eq)*inv_s2, ( 2.0*q_eq)*inv_s2 };

    double rx = X1 * f_vec[0] + Y1 * g_vec[0];
    double ry = X1 * f_vec[1] + Y1 * g_vec[1];
    double rz = X1 * f_vec[2] + Y1 * g_vec[2];

    pos_km[0] = rx * ICRF_TO_J2000_ECLIP[0][0] + ry * ICRF_TO_J2000_ECLIP[1][0] + rz * ICRF_TO_J2000_ECLIP[2][0];
    pos_km[1] = rx * ICRF_TO_J2000_ECLIP[0][1] + ry * ICRF_TO_J2000_ECLIP[1][1] + rz * ICRF_TO_J2000_ECLIP[2][1];
    pos_km[2] = rx * ICRF_TO_J2000_ECLIP[0][2] + ry * ICRF_TO_J2000_ECLIP[1][2] + rz * ICRF_TO_J2000_ECLIP[2][2];

    if (vel_kms) {
        double da_km = delem[0] * AU_KM, dlam = delem[1] * DEG_TO_RAD;
        double dk = delem[2], dh = delem[3], dq = delem[4], dp = delem[5];
        double dF   = (dlam + dk * sF - dh * cF) / (1.0 - k_eq * cF - h_eq * sF);
        double ds_e = -(k_eq * dk + h_eq * dh) / s_e;
        double db   = -b * b * ds_e;
        double dhkb = (dh * k_eq + h_eq * dk) * b + h_eq * k_eq * db;

        double duX = -(2.0*h_eq*dh*b + h_eq*h_eq*db)*cF - (1.0 - h_eq*h_eq*b)*sF*dF
                     + dhkb*sF + hkb*cF*dF - dk;
        double duY = -(2.0*k_eq*dk*b + k_eq*k_eq*db)*sF + (1.0 - k_eq*k_eq*b)*cF*dF
                     + dhkb*cF - hkb*sF*dF - dh;
        double dX1 = da_km * uX + a_km * duX;
        double dY1 = da_km * uY + a_km * duY;

        double ds2 = 2.0 * (q_eq * dq + p_eq * dp);
        double df_vec[3] = {
            (2.0*(q_eq*dq - p_eq*dp) - f_vec[0]*ds2)*inv_s2,
            (2.0*(dq*p_eq + q_eq*dp) - f_vec[1]*ds2)*inv_s2,
            (-2.0*dp                 - f_vec[2]*ds2)*inv_s2
        };
        double dg_vec[3] = {
            (2.0*(dq*p_eq + q_eq*dp) - g_vec[0]*ds2)*inv_s2,
            (2.0*(p_eq*dp - q_eq*dq) - g_vec[1]*ds2)*inv_s2,
            ( 2.0*dq                 - g_vec[2]*ds2)*inv_s2
        };
        double vx = dX1*f_vec[0] + X1*df_vec[0] + dY1*g_vec[0] + Y1*dg_vec[0];
        double vy = dX1*f_vec[1] + X1*df_vec[1] + dY1*g_vec[1] + Y1*dg_vec[1];
        double vz = dX1*f_vec[2] + X1*df_vec[2] + dY1*g_vec[2] + Y1*dg_vec[2];
        double inv_sec = 1.0 / SEC_PER_JYR;
        vel_kms[0] = (vx * ICRF_TO_J2000_ECLIP[0][0] + vy * ICRF_TO_J2000_ECLIP[1][0] + vz * ICRF_TO_J2000_ECLIP[2][0]) * inv_sec;
        vel_kms[1] = (vx * ICRF_TO_J2000_ECLIP[0][1] + vy * ICRF_TO_J2000_ECLIP[1][1] + vz * ICRF_TO_J2000_ECLIP[2][1]) * inv_sec;
        vel_kms[2] = (vx * ICRF_TO_J2000_ECLIP[0][2] + vy * ICRF_TO_J2000_ECLIP[1][2] + vz * ICRF_TO_J2000_ECLIP[2][2]) * inv_sec;
    }
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/uranus_poisson.bin";

    FILE *fp = fopen(eph_path, "rb");
    if (!fp) {
        perror("Failed to open DE441 ephemeris");
        return 1;
    }

    double ss[3];
    int32_t ipt[12][3];
    if (seek64(fp, 2652, SEEK_SET) != 0 ||
        fread(ss, sizeof(double), 3, fp) != 3 ||
        seek64(fp, 20, SEEK_CUR) != 0 ||
        fread(ipt, sizeof(int32_t), 36, fp) != 36) {
        fprintf(stderr, "Failed to read DE441 header\n");
        fclose(fp);
        return 1;
    }

    double t_start   = ss[0];
    double t_end     = ss[1];
    double t_mid     = 0.5 * (t_start + t_end);
    double t_half_yr = 0.5 * (t_end - t_start) / JULIAN_YEAR;
    int64_t max_rec  = (int64_t)llround((t_end - t_start) / ss[2]) - 1;

    double f_J = measure_mean_motion(fp, ss, ipt[DE_JUPITER_INDEX], max_rec);
    double f_S = measure_mean_motion(fp, ss, ipt[DE_SATURN_INDEX],  max_rec);
    double f_U = measure_mean_motion(fp, ss, ipt[DE_URANUS_INDEX],  max_rec);
    double f_N = measure_mean_motion(fp, ss, ipt[DE_NEPTUNE_INDEX], max_rec);
    printf("Measured DE441 30-kyr periods: T_J=%.5f, T_S=%.5f, T_U=%.5f, T_N=%.5f yr\n",
           1.0/f_J, 1.0/f_S, 1.0/f_U, 1.0/f_N);

    int64_t cached = -1;
    double rec[REC_DOUBLES];
    double *t_yr = (double *)malloc(N_SAMPLES * sizeof(double));
    double *tau  = (double *)malloc(N_SAMPLES * sizeof(double));
    double *elem[6];
    for (int e = 0; e < 6; ++e) elem[e] = (double *)malloc(N_SAMPLES * sizeof(double));

    double prev_lam = 0.0, unwrap_off = 0.0;
    printf("Sampling %d Uranus states across [%.2f, %.2f]...\n", N_SAMPLES, t_start, t_end);
    for (int i = 0; i < N_SAMPLES; ++i) {
        double jed = t_start + ((double)i / (double)(N_SAMPLES - 1)) * (t_end - t_start);
        t_yr[i] = (jed - t_mid) / JULIAN_YEAR;
        tau[i]  = t_yr[i] / t_half_yr;

        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached) {
            seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET);
            fread(rec, sizeof(double), REC_DOUBLES, fp);
            cached = rec_idx;
        }
        double pos[3], vel[3];
        eval_de441_body(rec, ipt[DE_URANUS_INDEX], ss[2], jed - rec[0], pos, vel);
        double a_au, lam_rad, k_eq, h_eq, q_eq, p_eq;
        state_to_equinoctial(pos, vel, &a_au, &lam_rad, &k_eq, &h_eq, &q_eq, &p_eq);
        if (i > 0) {
            double dl = lam_rad - prev_lam;
            if (dl > M_PI)       unwrap_off -= TWO_PI;
            else if (dl < -M_PI) unwrap_off += TWO_PI;
        }
        prev_lam = lam_rad;

        elem[0][i] = a_au;
        elem[1][i] = (lam_rad + unwrap_off) * RAD_TO_DEG;
        elem[2][i] = k_eq;
        elem[3][i] = h_eq;
        elem[4][i] = q_eq;
        elem[5][i] = p_eq;
    }

    double dt_yr  = (t_end - t_start) / ((double)(N_SAMPLES - 1) * JULIAN_YEAR);
    double f_nyq  = 0.5 / dt_yr;
    double df_bin = 1.0 / ((double)N_SAMPLES * dt_yr);

    FreqBasis fb;
    build_uranus_basis(&fb, f_J, f_S, f_U, f_N, f_nyq, 0.5 * df_bin);

    int n_cols = 0;
    double *coeffs_flat = NULL;
    printf("Pass 1 (theoretical basis): %d candidate frequencies...\n", fb.count);
    if (fit_basis_cholesky(N_SAMPLES, t_yr, tau, elem, &fb, POLY_DEG, &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Pass 1 Cholesky failed\n");
        fclose(fp);
        return 1;
    }

    double *res_a   = (double *)malloc(N_SAMPLES * sizeof(double));
    double *res_lam = (double *)malloc(N_SAMPLES * sizeof(double));
    double *res_k   = (double *)malloc(N_SAMPLES * sizeof(double));
    double *res_h   = (double *)malloc(N_SAMPLES * sizeof(double));
    const int naff_rounds[2][4] = {
        { 10, 40, 20, 20 },
        { 10, 45, 25, 25 }
    };
    for (int rnd = 0; rnd < 2; ++rnd) {
        for (int i = 0; i < N_SAMPLES; ++i) {
            double fit_v[4] = { 0.0, 0.0, 0.0, 0.0 };
            double tp = 1.0;
            for (int p = 0; p <= POLY_DEG; ++p) {
                for (int e = 0; e < 4; ++e) fit_v[e] += coeffs_flat[(size_t)e * n_cols + p] * tp;
                tp *= tau[i];
            }
            int col_i = POLY_DEG + 1;
            for (int f = 0; f < fb.count; ++f) {
                double ang = TWO_PI * fb.list[f].freq_cy_yr * t_yr[i];
                double ca = cos(ang), sa = sin(ang), mp = 1.0;
                for (uint32_t d = 0; d <= fb.list[f].deg; ++d) {
                    for (int e = 0; e < 4; ++e) {
                        fit_v[e] += coeffs_flat[(size_t)e * n_cols + col_i] * mp * ca
                                  + coeffs_flat[(size_t)e * n_cols + col_i + 1] * mp * sa;
                    }
                    col_i += 2;
                    mp *= tau[i];
                }
            }
            res_a[i]   = elem[0][i] - fit_v[0];
            res_lam[i] = elem[1][i] - fit_v[1];
            res_k[i]   = elem[2][i] - fit_v[2];
            res_h[i]   = elem[3][i] - fit_v[3];
        }
        int prev_cnt = fb.count;
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_lam, naff_rounds[rnd][1], 1u);
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_k,   naff_rounds[rnd][2], 1u);
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_h,   naff_rounds[rnd][3], 1u);
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_a,   naff_rounds[rnd][0], 1u);
        free(coeffs_flat);
        coeffs_flat = NULL;

        printf("Pass 1%c (+%d empirical NAFF freqs -> %d total)...\n",
               'b' + rnd, fb.count - prev_cnt, fb.count);
        if (fit_basis_cholesky(N_SAMPLES, t_yr, tau, elem, &fb, POLY_DEG, &n_cols, &coeffs_flat) != 0) {
            fprintf(stderr, "Pass 1%c Cholesky failed\n", 'b' + rnd);
            fclose(fp);
            return 1;
        }
    }
    free(res_a); free(res_lam); free(res_k); free(res_h);

    const double a_ref_km = 19.19 * AU_KM;
    FreqBasis pruned = fb;
    pruned.count = 0;

    int col = POLY_DEG + 1;
    for (int f = 0; f < fb.count; ++f) {
        uint32_t deg = fb.list[f].deg;
        int best_deg = -1;
        for (uint32_t m = 0; m <= deg; ++m) {
            double c_a   = hypot(coeffs_flat[(size_t)0 * n_cols + col], coeffs_flat[(size_t)0 * n_cols + col + 1]) * AU_KM;
            double c_lam = hypot(coeffs_flat[(size_t)1 * n_cols + col], coeffs_flat[(size_t)1 * n_cols + col + 1]) * DEG_TO_RAD * a_ref_km;
            double c_k   = hypot(coeffs_flat[(size_t)2 * n_cols + col], coeffs_flat[(size_t)2 * n_cols + col + 1]) * a_ref_km;
            double c_h   = hypot(coeffs_flat[(size_t)3 * n_cols + col], coeffs_flat[(size_t)3 * n_cols + col + 1]) * a_ref_km;
            double c_q   = hypot(coeffs_flat[(size_t)4 * n_cols + col], coeffs_flat[(size_t)4 * n_cols + col + 1]) * 2.0 * a_ref_km;
            double c_p   = hypot(coeffs_flat[(size_t)5 * n_cols + col], coeffs_flat[(size_t)5 * n_cols + col + 1]) * 2.0 * a_ref_km;
            double impact_km = sqrt(c_a*c_a + c_lam*c_lam + c_k*c_k + c_h*c_h + c_q*c_q + c_p*c_p);
            if (impact_km >= PRUNE_THRESH_KM) best_deg = (int)m;
            col += 2;
        }
        if (best_deg >= 0) {
            pruned.list[pruned.count] = fb.list[f];
            pruned.list[pruned.count].deg = (uint32_t)best_deg;
            pruned.count++;
        }
    }
    free(coeffs_flat);
    coeffs_flat = NULL;
    fb = pruned;

    if (fit_basis_cholesky(N_SAMPLES, t_yr, tau, elem, &fb, POLY_DEG, &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Pass 2 Cholesky failed\n");
        fclose(fp);
        return 1;
    }
    printf("Pass 2 (pruned >= %.0f km): %d frequencies -> %d columns (POLY_DEG=%d, Ridge=%.1e)\n",
           PRUNE_THRESH_KM, fb.count, n_cols, POLY_DEG, RIDGE_ALPHA);

    UranusPoissonHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "URANPOIS", 8);
    hdr.version   = 1u;
    hdr.poly_deg  = POLY_DEG;
    hdr.n_freqs   = (uint32_t)fb.count;
    hdr.n_cols    = (uint32_t)n_cols;
    hdr.t_start   = t_start;
    hdr.t_end     = t_end;
    hdr.t_mid     = t_mid;
    hdr.t_half_yr = t_half_yr;

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("Failed to open output file"); fclose(fp); return 1; }
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(fb.list, sizeof(UranusPoissonFreq), (size_t)fb.count, out);
    fwrite(coeffs_flat, sizeof(double), 6u * (size_t)n_cols, out);
    fclose(out);

    size_t total_bytes = sizeof(hdr) + (size_t)fb.count * sizeof(UranusPoissonFreq)
                       + 6u * (size_t)n_cols * sizeof(double);
    printf("Wrote %s (%zu bytes, %.2f KB)\n", out_path, total_bytes, (double)total_bytes / 1024.0);

    /* Independent 50,000-epoch off-grid verification against DE441.eph */
    double sum_p2 = 0.0, max_p = 0.0, sum_a2 = 0.0, max_a = 0.0;
    double sum_v2 = 0.0, max_v = 0.0, worst_jed = t_start;
    cached = -1;

    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed = t_start + ((double)i / (double)(VERIFY_EPOCHS - 1)) * (t_end - t_start);
        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached) {
            seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET);
            fread(rec, sizeof(double), REC_DOUBLES, fp);
            cached = rec_idx;
        }
        double rp[3], rv[3], fp_v[3], fv[3];
        eval_de441_body(rec, ipt[DE_URANUS_INDEX], ss[2], jed - rec[0], rp, rv);
        eval_poisson_state(&hdr, fb.list, coeffs_flat, jed, fp_v, fv);

        double dp2 = 0.0, dv2 = 0.0;
        for (int a = 0; a < 3; ++a) {
            double dp = fp_v[a] - rp[a];
            double dv = fv[a] - rv[a];
            dp2 += dp * dp;
            dv2 += dv * dv;
        }
        double dp = sqrt(dp2), dv = sqrt(dv2);
        sum_p2 += dp2; if (dp > max_p) { max_p = dp; worst_jed = jed; }
        sum_v2 += dv2; if (dv > max_v) max_v = dv;

        double cx  = rp[1]*fp_v[2] - rp[2]*fp_v[1];
        double cy  = rp[2]*fp_v[0] - rp[0]*fp_v[2];
        double cz  = rp[0]*fp_v[1] - rp[1]*fp_v[0];
        double dot = rp[0]*fp_v[0] + rp[1]*fp_v[1] + rp[2]*fp_v[2];
        double ang = atan2(sqrt(cx*cx + cy*cy + cz*cz), dot) * RAD_TO_DEG * 3600.0;
        sum_a2 += ang * ang; if (ang > max_a) max_a = ang;
    }

    fclose(fp);
    printf("\nOff-grid verification (%d epochs vs %s):\n", VERIFY_EPOCHS, eph_path);
    printf("  3D Position Error : RMS = %10.1f km    | Max = %10.1f km (at JED %.2f)\n",
           sqrt(sum_p2 / VERIFY_EPOCHS), max_p, worst_jed);
    printf("  Angular Error     : RMS = %10.3f\"     | Max = %10.3f\"\n",
           sqrt(sum_a2 / VERIFY_EPOCHS), max_a);
    printf("  3D Velocity Error : RMS =  %.3e km/s | Max =  %.3e km/s\n",
           sqrt(sum_v2 / VERIFY_EPOCHS), max_v);

    free(t_yr); free(tau); free(coeffs_flat);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    return 0;
}
