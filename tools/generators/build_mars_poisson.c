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
 * build_mars_poisson.c
 * ====================
 * Standalone C17 builder that fits Mars (DE441 ipt[3], SSB ICRF) across the
 * exact full JPL DE441 span (JED -3027215.5 to 7930192.5) by decomposing:
 *
 *   r_Mars_SSB(t) = r_Mars_helio(t) + r_Sun_SSB(t)
 *
 * where:
 *   1. r_Mars_helio(t) = r_Mars_SSB - r_Sun_SSB is fit with a hybrid
 *      theoretical + two-round empirical NAFF equinoctial time-polynomial
 *      Poisson series (capturing Mars-Earth, Mars-Jupiter, Mars-Venus,
 *      Mars-Saturn, and 3-body perturbations cleanly without Sun SSB reflex
 *      mixing).
 *   2. r_Sun_SSB(t) is fit with an embedded Cartesian ICRF time-polynomial
 *      Poisson series (capturing giant- and inner-planet solar reflex to
 *      tens of km across 30,000 years).
 *
 * Both tables are packaged into a single standalone binary ("MARSPOIS",
 * 72-byte header) and independently verified directly against DE441.eph
 * across 50,000 off-grid epochs for position, angular, and exact analytical
 * velocity accuracy.
 *
 * Usage:
 *   build_mars_poisson [de441.eph] [out_mars_poisson.bin]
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

#ifdef _OPENMP
  #include <omp.h>
#endif

#ifndef M_PI
  #define M_PI 3.14159265358979323846264338327950288
#endif

#define REC_DOUBLES       1018
#define REC_BYTES         (REC_DOUBLES * (int64_t)sizeof(double))
#define DE_VENUS_INDEX    1
#define DE_EMB_INDEX      2
#define DE_MARS_INDEX     3
#define DE_JUPITER_INDEX  4
#define DE_SATURN_INDEX   5
#define DE_URANUS_INDEX   6
#define DE_NEPTUNE_INDEX  7
#define DE_SUN_INDEX      10

#define AU_KM             149597870.7
#define SEC_PER_DAY       86400.0
#define JULIAN_YEAR       365.25
#define SEC_PER_JYR       (JULIAN_YEAR * SEC_PER_DAY)
#define TWO_PI            (2.0 * M_PI)
#define RAD_TO_DEG        (180.0 / M_PI)
#define DEG_TO_RAD        (M_PI / 180.0)

/* Heliocentric gravitational parameter for Mars: G*(M_sun + M_mars) */
#define MU_SUN            1.3271244004193938e11
#define MU_MARS_HELIO     (MU_SUN * (1.0 + 3.2271560e-7))
#define MU_SSB            (MU_SUN * (1.0 + 1.3419e-3))

#define N_SAMPLES         180001 /* dt ~ 0.167 yr (60.9 d), Nyquist ~ 3.00 cy/yr */
#define N_SUN_SAMPLES     120001 /* dt ~ 0.250 yr (91.3 d), Nyquist ~ 2.00 cy/yr (> f_V=1.625) */
#define VERIFY_EPOCHS     50000
#define POLY_DEG          6
#define SUN_POLY_DEG      4
#define SLOW_PERIOD_YR    2000.0
#define MAX_PERIOD_YR     12000.0
#define RIDGE_ALPHA       1e-4
#define PRUNE_THRESH_KM   15.0   /* Drop Mars freqs with < 15 km (~0.014" at 1.52 AU) impact */
#define SUN_PRUNE_KM      8.0    /* Drop Sun SSB freqs with < 8 km (~0.007" at 1.52 AU) impact */
#define MAX_FREQS         1400

static const double ICRF_TO_J2000_ECLIP[3][3] = {
    {  9.9999999999999423e-01, -7.0782797441991980e-08,  8.0561489389971497e-08 },
    {  3.2896444238031943e-08,  9.1748212991456968e-01,  3.9777699944494449e-01 },
    { -1.0206949565339592e-07, -3.9777699944493955e-01,  9.1748212991456679e-01 }
};

typedef struct {
    char     magic[8];      /* "MARSPOIS" */
    uint32_t version;       /* 1 */
    uint32_t poly_deg;      /* Mars equinoctial secular poly degree */
    uint32_t n_freqs;       /* Mars equinoctial shared frequencies */
    uint32_t n_cols;        /* Mars equinoctial columns per element */
    uint32_t sun_poly_deg;  /* Embedded Sun SSB poly degree */
    uint32_t n_sun_freqs;   /* Embedded Sun SSB shared frequencies */
    uint32_t n_sun_cols;    /* Embedded Sun SSB columns per axis */
    uint32_t reserved;      /* 0 */
    double   t_start;
    double   t_end;
    double   t_mid;
    double   t_half_yr;
} MarsPoissonHeader;

typedef struct {
    double   freq_cy_yr;
    uint32_t deg;
    uint32_t reserved;
} MarsPoissonFreq;

_Static_assert(sizeof(MarsPoissonHeader) == 72, "MarsPoissonHeader must be 72 bytes");
_Static_assert(sizeof(MarsPoissonFreq) == 16, "MarsPoissonFreq must be 16 bytes");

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
static void state_to_equinoctial(const double r_icrf[3], const double v_icrf[3], double mu,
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
        vxh[0] / mu - r[0] / r_mag,
        vxh[1] / mu - r[1] / r_mag,
        vxh[2] / mu - r[2] / r_mag
    };
    double k = ev[0]*f_vec[0] + ev[1]*f_vec[1] + ev[2]*f_vec[2];
    double h = ev[0]*g_vec[0] + ev[1]*g_vec[1] + ev[2]*g_vec[2];

    double a_km = -mu / (v2 - 2.0 * mu / r_mag);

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
static double measure_mean_motion_helio(FILE *fp, const double ss[3],
                                        const int32_t ipt_body[3],
                                        const int32_t ipt_sun[3],
                                        int64_t max_rec, double mu, int ns) {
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
        double pb[3], vb[3], ps[3], vs[3], r[3], v[3];
        eval_de441_body(rec, ipt_body, ss[2], jed - rec[0], pb, vb);
        eval_de441_body(rec, ipt_sun,  ss[2], jed - rec[0], ps, vs);
        for (int a = 0; a < 3; ++a) { r[a] = pb[a] - ps[a]; v[a] = vb[a] - vs[a]; }
        double a_au, lam, k, h, q, p;
        state_to_equinoctial(r, v, mu, &a_au, &lam, &k, &h, &q, &p);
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
    MarsPoissonFreq list[MAX_FREQS];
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
static void build_sun_ssb_basis(FreqBasis *fb,
                                double f_V, double f_E, double f_M,
                                double f_J, double f_S, double f_U, double f_N,
                                double f_nyq, double min_df) {
    fb->count         = 0;
    fb->f_min         = 1.0 / MAX_PERIOD_YR;
    fb->f_max         = 0.92 * f_nyq;
    fb->f_slow_thresh = 1.0 / SLOW_PERIOD_YR;
    fb->min_df        = min_df;

    double f_GI = fabs(5.0 * f_S - 2.0 * f_J);
    double f_g6 = 1.0 / 45876.0;
    double f_s6 = 1.0 / 49200.0;

    /* Primary planetary reflex frequencies */
    add_cand(fb, f_J, 4u);
    add_cand(fb, 2.0 * f_J, 3u);
    add_cand(fb, 3.0 * f_J, 2u);
    add_cand(fb, f_S, 4u);
    add_cand(fb, 2.0 * f_S, 3u);
    add_cand(fb, 3.0 * f_S, 2u);
    add_cand(fb, f_U, 3u);
    add_cand(fb, 2.0 * f_U, 2u);
    add_cand(fb, f_N, 3u);
    add_cand(fb, 2.0 * f_N, 2u);
    add_cand(fb, f_E, 3u);
    add_cand(fb, 2.0 * f_E, 1u);
    add_cand(fb, f_V, 2u);
    add_cand(fb, f_M, 2u);

    /* Secular g6/s6 sidebands on Jupiter & Saturn */
    add_cand(fb, f_J + f_g6, 1u); add_cand(fb, f_J - f_g6, 1u);
    add_cand(fb, f_S + f_g6, 1u); add_cand(fb, f_S - f_g6, 1u);
    add_cand(fb, f_J + f_s6, 1u); add_cand(fb, f_J - f_s6, 1u);
    add_cand(fb, f_S + f_s6, 1u); add_cand(fb, f_S - f_s6, 1u);

    /* Great Inequality sidebands on Jupiter & Saturn */
    for (int m = -4; m <= 4; ++m) {
        if (m == 0) continue;
        add_cand(fb, f_J + m * f_GI, 2u);
        add_cand(fb, 2.0 * f_J + m * f_GI, 1u);
        add_cand(fb, f_S + m * f_GI, 2u);
        add_cand(fb, 2.0 * f_S + m * f_GI, 1u);
    }

    /* J-S, S-U, U-N, J-U combinations */
    for (int kj = -3; kj <= 4; ++kj) {
        for (int ks = -5; ks <= 5; ++ks) {
            if (kj == 0 && ks == 0) continue;
            add_cand(fb, kj * f_J + ks * f_S, 99u);
        }
    }
    for (int ks = -2; ks <= 3; ++ks) {
        for (int ku = -3; ku <= 3; ++ku) {
            if (ks == 0 && ku == 0) continue;
            add_cand(fb, ks * f_S + ku * f_U, 99u);
        }
    }
    for (int ku = -2; ku <= 2; ++ku) {
        for (int kn = -2; kn <= 2; ++kn) {
            if (ku == 0 && kn == 0) continue;
            add_cand(fb, ku * f_U + kn * f_N, 99u);
        }
    }
    for (int kj = 1; kj <= 2; ++kj) {
        for (int ku = -2; ku <= 2; ++ku) add_cand(fb, kj * f_J + ku * f_U, 99u);
        for (int kn = -2; kn <= 2; ++kn) add_cand(fb, kj * f_J + kn * f_N, 99u);
    }
}

/* Populate the theoretical synodic, resonance, and secular perturbation candidate basis. */
static void build_mars_helio_basis(FreqBasis *fb,
                                   double f_V, double f_E, double f_M,
                                   double f_J, double f_S, double f_U,
                                   double f_nyq, double min_df) {
    fb->count         = 0;
    fb->f_min         = 1.0 / MAX_PERIOD_YR;
    fb->f_max         = 0.92 * f_nyq;
    fb->f_slow_thresh = 1.0 / SLOW_PERIOD_YR;
    fb->min_df        = min_df;

    /* Key Mars near-resonances */
    double f_MEJ_GI  = fabs(4.0 * f_E - 8.0 * f_M + 3.0 * f_J); /* ~1,783 yr Mars-Earth-Jupiter Great Inequality */
    double f_15M_8E  = fabs(15.0 * f_M - 8.0 * f_E);            /* ~40.4 yr (15M-8E) / 79 yr synodic */
    double f_2M_E    = fabs(2.0 * f_M - f_E);                   /* ~15.79 yr */
    double f_V_3M    = fabs(f_V - 3.0 * f_M);                   /* ~33.3 yr */
    double f_E_2M_J  = fabs(f_E - 2.0 * f_M + f_J);             /* ~47.8 yr */
    double f_2E_4M_J = fabs(2.0 * f_E - 4.0 * f_M + f_J);       /* ~23.6 yr */
    double f_3E_6M_2J= fabs(3.0 * f_E - 6.0 * f_M + 2.0 * f_J); /* ~15.9 yr */
    double f_GI      = fabs(5.0 * f_S - 2.0 * f_J);             /* ~883 yr */

    /* 1. High-priority primaries & key near-resonances */
    add_cand(fb, f_MEJ_GI, 4u);
    add_cand(fb, 2.0 * f_MEJ_GI, 3u);
    add_cand(fb, 3.0 * f_MEJ_GI, 2u);
    add_cand(fb, f_15M_8E, 3u);
    add_cand(fb, 2.0 * f_15M_8E, 2u);
    add_cand(fb, f_2M_E, 3u);
    add_cand(fb, 2.0 * f_2M_E, 2u);
    add_cand(fb, f_V_3M, 3u);
    add_cand(fb, f_E_2M_J, 3u);
    add_cand(fb, 2.0 * f_E_2M_J, 2u);
    add_cand(fb, f_2E_4M_J, 3u);
    add_cand(fb, f_3E_6M_2J, 2u);
    add_cand(fb, f_GI, 3u);

    add_cand(fb, f_M, 3u);
    add_cand(fb, 2.0 * f_M, 2u);
    add_cand(fb, 3.0 * f_M, 2u);
    add_cand(fb, 4.0 * f_M, 1u);
    add_cand(fb, f_E, 2u);
    add_cand(fb, 2.0 * f_E, 2u);
    add_cand(fb, f_J, 3u);
    add_cand(fb, 2.0 * f_J, 2u);
    add_cand(fb, 3.0 * f_J, 2u);
    add_cand(fb, f_V, 2u);
    add_cand(fb, f_S, 2u);

    /* Sidebands of the 1,783-yr Mars-Earth-Jupiter inequality on primary resonances */
    const double slow_fams[] = {
        f_15M_8E, f_2M_E, f_V_3M, f_E_2M_J, f_2E_4M_J,
        fabs(f_M - f_J), fabs(f_M - 2.0 * f_J), fabs(2.0 * f_M - 3.0 * f_J),
        fabs(f_E - f_M), fabs(3.0 * f_M - 2.0 * f_E), fabs(f_V - f_M), f_M
    };
    for (size_t i = 0; i < sizeof(slow_fams) / sizeof(slow_fams[0]); ++i) {
        add_cand(fb, slow_fams[i], 2u);
        add_cand(fb, slow_fams[i] + f_MEJ_GI, 1u);
        add_cand(fb, slow_fams[i] - f_MEJ_GI, 1u);
    }

    /* 2. Mars-Earth synodic grid */
    for (int km = -8; km <= 9; ++km) {
        for (int ke = -5; ke <= 5; ++ke) {
            if (km == 0 && ke == 0) continue;
            if (abs(km) + abs(ke) > 12) continue;
            add_cand(fb, km * f_M + ke * f_E, 99u);
        }
    }

    /* 3. Mars-Jupiter synodic grid */
    for (int km = 0; km <= 6; ++km) {
        for (int kj = -8; kj <= 6; ++kj) {
            if (km == 0 && kj == 0) continue;
            add_cand(fb, km * f_M + kj * f_J, 99u);
        }
    }

    /* 4. Mars-Venus synodic grid */
    for (int km = -5; km <= 6; ++km) {
        for (int kv = -3; kv <= 3; ++kv) {
            if (km == 0 && kv == 0) continue;
            if (abs(km) + abs(kv) > 8) continue;
            add_cand(fb, km * f_M + kv * f_V, 99u);
        }
    }

    /* 5. Mars-Saturn & Mars-Uranus synodic grids */
    for (int km = 0; km <= 3; ++km) {
        for (int ks = -4; ks <= 4; ++ks) {
            if (km == 0 && ks == 0) continue;
            add_cand(fb, km * f_M + ks * f_S, 99u);
        }
        for (int ku = -2; ku <= 2; ++ku) {
            if (km == 0 && ku == 0) continue;
            add_cand(fb, km * f_M + ku * f_U, 99u);
        }
    }

    /* 6. Key 3-body combinations (Mars-Earth-Jupiter, Mars-Venus-Earth, Mars-Jupiter-Saturn) */
    for (int km = -3; km <= 3; ++km) {
        for (int ke = -2; ke <= 2; ++ke) {
            for (int kj = -2; kj <= 2; ++kj) {
                if (km == 0 || ke == 0 || kj == 0) continue;
                if (abs(km) + abs(ke) + abs(kj) > 6) continue;
                add_cand(fb, km * f_M + ke * f_E + kj * f_J, 99u);
            }
        }
    }
    for (int km = -3; km <= 3; ++km) {
        for (int kv = -1; kv <= 1; ++kv) {
            for (int ke = -2; ke <= 2; ++ke) {
                if (km == 0 || kv == 0 || ke == 0) continue;
                add_cand(fb, km * f_M + kv * f_V + ke * f_E, 99u);
            }
        }
    }
    for (int km = -2; km <= 2; ++km) {
        for (int kj = -2; kj <= 2; ++kj) {
            for (int ks = -2; ks <= 2; ++ks) {
                if (km == 0 || kj == 0 || ks == 0) continue;
                add_cand(fb, km * f_M + kj * f_J + ks * f_S, 99u);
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
                                    const double *res_in, int n_add, uint32_t deg_assign,
                                    int n_fft) {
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
            for (int it = 0; it < 20; ++it) {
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

/* Column-major A[col][sample] makes ATA[r][c] = dot(A[r], A[c]) trivially parallel
 * and cache-friendly with OpenMP across rows r! */
static int fit_basis_cholesky(int n_samples, const double *t_yr, const double *tau,
                              int n_targets, double *targets[], const FreqBasis *fb, int poly_deg,
                              int *out_n_cols, double **out_coeffs_flat) {
    int n_cols = poly_deg + 1;
    for (int i = 0; i < fb->count; ++i) n_cols += 2 * ((int)fb->list[i].deg + 1);

    /* Column-major design matrix: col_data[c * n_samples + i] */
    double *col_data = (double *)malloc((size_t)n_cols * (size_t)n_samples * sizeof(double));
    if (!col_data) return -1;

    /* Fill polynomial columns */
    for (int p = 0; p <= poly_deg; ++p) {
        double *dst = &col_data[(size_t)p * (size_t)n_samples];
        if (p == 0) {
            for (int i = 0; i < n_samples; ++i) dst[i] = 1.0;
        } else {
            const double *prev = &col_data[(size_t)(p - 1) * (size_t)n_samples];
            for (int i = 0; i < n_samples; ++i) dst[i] = prev[i] * tau[i];
        }
    }

    /* Fill periodic/Poisson columns in parallel across frequencies */
    int *f_col_start = (int *)malloc((size_t)(fb->count + 1) * sizeof(int));
    int cur = poly_deg + 1;
    for (int f = 0; f < fb->count; ++f) {
        f_col_start[f] = cur;
        cur += 2 * ((int)fb->list[f].deg + 1);
    }

    int f_idx;
    #pragma omp parallel for schedule(static)
    for (f_idx = 0; f_idx < fb->count; ++f_idx) {
        double w = TWO_PI * fb->list[f_idx].freq_cy_yr;
        int base_c = f_col_start[f_idx];
        uint32_t deg = fb->list[f_idx].deg;
        double *c0 = &col_data[(size_t)base_c * (size_t)n_samples];
        double *s0 = &col_data[(size_t)(base_c + 1) * (size_t)n_samples];
        for (int i = 0; i < n_samples; ++i) {
            double ang = w * t_yr[i];
            c0[i] = cos(ang);
            s0[i] = sin(ang);
        }
        for (uint32_t m = 1; m <= deg; ++m) {
            const double *pc = &col_data[(size_t)(base_c + 2 * (int)(m - 1)) * (size_t)n_samples];
            const double *ps = &col_data[(size_t)(base_c + 2 * (int)(m - 1) + 1) * (size_t)n_samples];
            double *nc = &col_data[(size_t)(base_c + 2 * (int)m) * (size_t)n_samples];
            double *ns = &col_data[(size_t)(base_c + 2 * (int)m + 1) * (size_t)n_samples];
            for (int i = 0; i < n_samples; ++i) {
                nc[i] = pc[i] * tau[i];
                ns[i] = ps[i] * tau[i];
            }
        }
    }
    free(f_col_start);

    double *ATA = (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
    double *ATb = (double *)calloc((size_t)n_targets * (size_t)n_cols, sizeof(double));
    double *coeffs_flat = (double *)calloc((size_t)n_targets * (size_t)n_cols, sizeof(double));
    if (!ATA || !ATb || !coeffs_flat) {
        free(col_data); free(ATA); free(ATb); free(coeffs_flat);
        return -1;
    }

    /* Parallel normal-equation accumulation: each row r is completely independent */
    int r_idx;
    #pragma omp parallel for schedule(dynamic, 8)
    for (r_idx = 0; r_idx < n_cols; ++r_idx) {
        const double *vr = &col_data[(size_t)r_idx * (size_t)n_samples];
        for (int e = 0; e < n_targets; ++e) {
            const double *ye = targets[e];
            double s = 0.0;
            for (int i = 0; i < n_samples; ++i) s += vr[i] * ye[i];
            ATb[(size_t)e * (size_t)n_cols + (size_t)r_idx] = s;
        }
        double *ar = &ATA[(size_t)r_idx * (size_t)n_cols];
        for (int c = 0; c <= r_idx; ++c) {
            const double *vc = &col_data[(size_t)c * (size_t)n_samples];
            double s = 0.0;
            for (int i = 0; i < n_samples; ++i) s += vr[i] * vc[i];
            ar[c] = s;
        }
    }
    free(col_data);

    for (int r = poly_deg + 1; r < n_cols; ++r) {
        ATA[(size_t)r * (size_t)n_cols + (size_t)r] += RIDGE_ALPHA;
    }

    int rc = cholesky_factor(n_cols, ATA);
    if (rc == 0) {
        for (int e = 0; e < n_targets; ++e) {
            cholesky_solve(n_cols, ATA,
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

/* Independent in-builder evaluator reconstructing states and exact analytical rates for verification. */
static void eval_poisson_state(const MarsPoissonHeader *h,
                               const MarsPoissonFreq *freqs,
                               const double *coeffs,
                               const MarsPoissonFreq *sun_freqs,
                               const double *sun_coeffs,
                               double jed, double pos_km[3], double vel_kms[3]) {
    double t_yr     = (jed - h->t_mid) / JULIAN_YEAR;
    double inv_half = 1.0 / h->t_half_yr;
    double tau      = t_yr * inv_half;

    /* ---- Part A: Mars heliocentric equinoctial Poisson ---- */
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

    double inv_sec = 1.0 / SEC_PER_JYR;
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
        vel_kms[0] = (vx * ICRF_TO_J2000_ECLIP[0][0] + vy * ICRF_TO_J2000_ECLIP[1][0] + vz * ICRF_TO_J2000_ECLIP[2][0]) * inv_sec;
        vel_kms[1] = (vx * ICRF_TO_J2000_ECLIP[0][1] + vy * ICRF_TO_J2000_ECLIP[1][1] + vz * ICRF_TO_J2000_ECLIP[2][1]) * inv_sec;
        vel_kms[2] = (vx * ICRF_TO_J2000_ECLIP[0][2] + vy * ICRF_TO_J2000_ECLIP[1][2] + vz * ICRF_TO_J2000_ECLIP[2][2]) * inv_sec;
    }

    /* ---- Part B: Add embedded Sun SSB ICRF Cartesian Poisson offset ---- */
    uint32_t s_cols = h->n_sun_cols;
    double sp[3] = { 0.0, 0.0, 0.0 };
    double sv[3] = { 0.0, 0.0, 0.0 };

    t_pow = 1.0; t_prev = 0.0;
    for (uint32_t p = 0; p <= h->sun_poly_deg; ++p) {
        double dp_dt = (p > 0) ? ((double)p * t_prev * inv_half) : 0.0;
        for (int a = 0; a < 3; ++a) {
            double cv = sun_coeffs[(size_t)a * s_cols + p];
            sp[a] += cv * t_pow;
            if (vel_kms && p > 0) sv[a] += cv * dp_dt;
        }
        t_prev = t_pow;
        t_pow *= tau;
    }

    col = h->sun_poly_deg + 1;
    for (uint32_t i = 0; i < h->n_sun_freqs; ++i) {
        double w   = TWO_PI * sun_freqs[i].freq_cy_yr;
        double ang = w * t_yr;
        double c   = cos(ang), s = sin(ang);
        uint32_t deg = sun_freqs[i].deg;
        double mp = 1.0, m_prev = 0.0;
        for (uint32_t m = 0; m <= deg; ++m) {
            double tc = mp * c, ts = mp * s;
            if (vel_kms) {
                double dm_dt = (m > 0) ? ((double)m * m_prev * inv_half) : 0.0;
                double dtc = dm_dt * c - w * ts;
                double dts = dm_dt * s + w * tc;
                for (int a = 0; a < 3; ++a) {
                    const double *row = &sun_coeffs[(size_t)a * s_cols + col];
                    sp[a] += row[0] * tc  + row[1] * ts;
                    sv[a] += row[0] * dtc + row[1] * dts;
                }
            } else {
                for (int a = 0; a < 3; ++a) {
                    const double *row = &sun_coeffs[(size_t)a * s_cols + col];
                    sp[a] += row[0] * tc + row[1] * ts;
                }
            }
            col += 2;
            m_prev = mp;
            mp *= tau;
        }
    }

    for (int a = 0; a < 3; ++a) {
        pos_km[a] += sp[a];
        if (vel_kms) vel_kms[a] += sv[a] * inv_sec;
    }
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/mars_poisson.bin";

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

    /* Measure 30-kyr heliocentric mean motions (dense enough to prevent aliasing Venus 0.615 yr) */
    double f_V = measure_mean_motion_helio(fp, ss, ipt[DE_VENUS_INDEX],   ipt[DE_SUN_INDEX], max_rec, MU_SUN, 150001);
    double f_E = measure_mean_motion_helio(fp, ss, ipt[DE_EMB_INDEX],     ipt[DE_SUN_INDEX], max_rec, MU_SUN, 100001);
    double f_M = measure_mean_motion_helio(fp, ss, ipt[DE_MARS_INDEX],    ipt[DE_SUN_INDEX], max_rec, MU_MARS_HELIO, 60001);
    double f_J = measure_mean_motion_helio(fp, ss, ipt[DE_JUPITER_INDEX], ipt[DE_SUN_INDEX], max_rec, MU_SUN, 15001);
    double f_S = measure_mean_motion_helio(fp, ss, ipt[DE_SATURN_INDEX],  ipt[DE_SUN_INDEX], max_rec, MU_SUN, 15001);
    double f_U = measure_mean_motion_helio(fp, ss, ipt[DE_URANUS_INDEX],  ipt[DE_SUN_INDEX], max_rec, MU_SUN, 15001);
    double f_N = measure_mean_motion_helio(fp, ss, ipt[DE_NEPTUNE_INDEX], ipt[DE_SUN_INDEX], max_rec, MU_SUN, 15001);
    printf("Measured DE441 30-kyr periods (yr):\n");
    printf("  T_V=%.6f  T_E=%.6f  T_M=%.6f  T_J=%.5f  T_S=%.5f  T_U=%.5f  T_N=%.5f\n",
           1.0/f_V, 1.0/f_E, 1.0/f_M, 1.0/f_J, 1.0/f_S, 1.0/f_U, 1.0/f_N);

    /* ================================================================
     * STEP 1: Fit embedded Sun SSB ICRF Cartesian Poisson model
     * ================================================================ */
    int64_t cached = -1;
    double rec[REC_DOUBLES];
    double *st_yr = (double *)malloc(N_SUN_SAMPLES * sizeof(double));
    double *stau  = (double *)malloc(N_SUN_SAMPLES * sizeof(double));
    double *sun_xyz[3];
    for (int a = 0; a < 3; ++a) sun_xyz[a] = (double *)malloc(N_SUN_SAMPLES * sizeof(double));

    printf("\nSampling %d Sun SSB states across [%.2f, %.2f]...\n", N_SUN_SAMPLES, t_start, t_end);
    for (int i = 0; i < N_SUN_SAMPLES; ++i) {
        double jed = t_start + ((double)i / (double)(N_SUN_SAMPLES - 1)) * (t_end - t_start);
        st_yr[i] = (jed - t_mid) / JULIAN_YEAR;
        stau[i]  = st_yr[i] / t_half_yr;
        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached) {
            seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET);
            fread(rec, sizeof(double), REC_DOUBLES, fp);
            cached = rec_idx;
        }
        double ps[3];
        eval_de441_body(rec, ipt[DE_SUN_INDEX], ss[2], jed - rec[0], ps, NULL);
        sun_xyz[0][i] = ps[0];
        sun_xyz[1][i] = ps[1];
        sun_xyz[2][i] = ps[2];
    }

    double sdt_yr  = (t_end - t_start) / ((double)(N_SUN_SAMPLES - 1) * JULIAN_YEAR);
    double sf_nyq  = 0.5 / sdt_yr;
    double sdf_bin = 1.0 / ((double)N_SUN_SAMPLES * sdt_yr);

    FreqBasis sun_fb;
    build_sun_ssb_basis(&sun_fb, f_V, f_E, f_M, f_J, f_S, f_U, f_N, sf_nyq, 0.5 * sdf_bin);

    int n_sun_cols = 0;
    double *sun_coeffs = NULL;
    printf("Sun Pass 1 (theoretical): %d candidate frequencies...\n", sun_fb.count);
    if (fit_basis_cholesky(N_SUN_SAMPLES, st_yr, stau, 3, sun_xyz, &sun_fb, SUN_POLY_DEG,
                           &n_sun_cols, &sun_coeffs) != 0) {
        fprintf(stderr, "Sun Pass 1 Cholesky failed\n");
        fclose(fp);
        return 1;
    }

    /* Two rounds of NAFF on Sun SSB X, Y residuals */
    double *sres[2];
    sres[0] = (double *)malloc(N_SUN_SAMPLES * sizeof(double));
    sres[1] = (double *)malloc(N_SUN_SAMPLES * sizeof(double));
    const int sun_naff[2][2] = { { 30, 20 }, { 30, 20 } };
    for (int srnd = 0; srnd < 2; ++srnd) {
        int si;
        #pragma omp parallel for schedule(static)
        for (si = 0; si < N_SUN_SAMPLES; ++si) {
            double fv[2] = { 0.0, 0.0 };
            double tp = 1.0;
            for (int p = 0; p <= SUN_POLY_DEG; ++p) {
                fv[0] += sun_coeffs[(size_t)0 * n_sun_cols + p] * tp;
                fv[1] += sun_coeffs[(size_t)1 * n_sun_cols + p] * tp;
                tp *= stau[si];
            }
            int ci = SUN_POLY_DEG + 1;
            for (int f = 0; f < sun_fb.count; ++f) {
                double ang = TWO_PI * sun_fb.list[f].freq_cy_yr * st_yr[si];
                double ca = cos(ang), sa = sin(ang), mp = 1.0;
                for (uint32_t d = 0; d <= sun_fb.list[f].deg; ++d) {
                    fv[0] += sun_coeffs[(size_t)0 * n_sun_cols + ci] * mp * ca
                           + sun_coeffs[(size_t)0 * n_sun_cols + ci + 1] * mp * sa;
                    fv[1] += sun_coeffs[(size_t)1 * n_sun_cols + ci] * mp * ca
                           + sun_coeffs[(size_t)1 * n_sun_cols + ci + 1] * mp * sa;
                    ci += 2;
                    mp *= stau[si];
                }
            }
            sres[0][si] = sun_xyz[0][si] - fv[0];
            sres[1][si] = sun_xyz[1][si] - fv[1];
        }
        int prev_sc = sun_fb.count;
        add_residual_naff_freqs(&sun_fb, N_SUN_SAMPLES, st_yr, sres[0], sun_naff[srnd][0], 1u, 131072);
        add_residual_naff_freqs(&sun_fb, N_SUN_SAMPLES, st_yr, sres[1], sun_naff[srnd][1], 1u, 131072);
        free(sun_coeffs); sun_coeffs = NULL;
        printf("Sun Pass 1%c (+%d NAFF freqs -> %d total)...\n",
               'b' + srnd, sun_fb.count - prev_sc, sun_fb.count);
        if (fit_basis_cholesky(N_SUN_SAMPLES, st_yr, stau, 3, sun_xyz, &sun_fb, SUN_POLY_DEG,
                               &n_sun_cols, &sun_coeffs) != 0) {
            fprintf(stderr, "Sun Pass 1%c Cholesky failed\n", 'b' + srnd);
            fclose(fp);
            return 1;
        }
    }
    free(sres[0]); free(sres[1]);

    /* Prune Sun SSB frequencies < SUN_PRUNE_KM */
    FreqBasis sun_pruned = sun_fb;
    sun_pruned.count = 0;
    {
        int col = SUN_POLY_DEG + 1;
        for (int f = 0; f < sun_fb.count; ++f) {
            uint32_t deg = sun_fb.list[f].deg;
            int best_deg = -1;
            for (uint32_t m = 0; m <= deg; ++m) {
                double cx = hypot(sun_coeffs[(size_t)0 * n_sun_cols + col], sun_coeffs[(size_t)0 * n_sun_cols + col + 1]);
                double cy = hypot(sun_coeffs[(size_t)1 * n_sun_cols + col], sun_coeffs[(size_t)1 * n_sun_cols + col + 1]);
                double cz = hypot(sun_coeffs[(size_t)2 * n_sun_cols + col], sun_coeffs[(size_t)2 * n_sun_cols + col + 1]);
                double imp = sqrt(cx*cx + cy*cy + cz*cz);
                if (imp >= SUN_PRUNE_KM) best_deg = (int)m;
                col += 2;
            }
            if (best_deg >= 0) {
                sun_pruned.list[sun_pruned.count] = sun_fb.list[f];
                sun_pruned.list[sun_pruned.count].deg = (uint32_t)best_deg;
                sun_pruned.count++;
            }
        }
    }
    free(sun_coeffs); sun_coeffs = NULL;
    sun_fb = sun_pruned;
    if (fit_basis_cholesky(N_SUN_SAMPLES, st_yr, stau, 3, sun_xyz, &sun_fb, SUN_POLY_DEG,
                           &n_sun_cols, &sun_coeffs) != 0) {
        fprintf(stderr, "Sun Pass 2 Cholesky failed\n");
        fclose(fp);
        return 1;
    }
    printf("Sun Pass 2 (pruned >= %.0f km): %d freqs -> %d cols (%.2f KB)\n",
           SUN_PRUNE_KM, sun_fb.count, n_sun_cols,
           (double)((size_t)sun_fb.count * sizeof(MarsPoissonFreq) + 3u * (size_t)n_sun_cols * sizeof(double)) / 1024.0);

    free(st_yr); free(stau);
    for (int a = 0; a < 3; ++a) free(sun_xyz[a]);

    /* ================================================================
     * STEP 2: Fit Mars heliocentric equinoctial Poisson model
     * ================================================================ */
    double *t_yr = (double *)malloc(N_SAMPLES * sizeof(double));
    double *tau  = (double *)malloc(N_SAMPLES * sizeof(double));
    double *elem[6];
    for (int e = 0; e < 6; ++e) elem[e] = (double *)malloc(N_SAMPLES * sizeof(double));

    cached = -1;
    double prev_lam = 0.0, unwrap_off = 0.0;
    printf("\nSampling %d Mars heliocentric states across [%.2f, %.2f]...\n", N_SAMPLES, t_start, t_end);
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
        double pm[3], vm[3], ps[3], vs[3], r_h[3], v_h[3];
        eval_de441_body(rec, ipt[DE_MARS_INDEX], ss[2], jed - rec[0], pm, vm);
        eval_de441_body(rec, ipt[DE_SUN_INDEX],  ss[2], jed - rec[0], ps, vs);
        for (int a = 0; a < 3; ++a) { r_h[a] = pm[a] - ps[a]; v_h[a] = vm[a] - vs[a]; }

        double a_au, lam_rad, k_eq, h_eq, q_eq, p_eq;
        state_to_equinoctial(r_h, v_h, MU_MARS_HELIO, &a_au, &lam_rad, &k_eq, &h_eq, &q_eq, &p_eq);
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

    /* Detrend the ~5.74M deg linear ramp in elem[1] (lam_deg) BEFORE Cholesky
     * so elem[1] has O(0.02 deg) magnitude and zero conditioning loss! */
    double lam_c0 = 0.0, lam_c1 = 0.0;
    {
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, y0 = 0.0, y1 = 0.0;
        for (int i = 0; i < N_SAMPLES; ++i) {
            double u = tau[i], y = elem[1][i];
            s0 += 1.0; s1 += u; s2 += u * u;
            y0 += y;   y1 += u * y;
        }
        double det = s0 * s2 - s1 * s1;
        lam_c0 = (y0 * s2 - y1 * s1) / det;
        lam_c1 = (s0 * y1 - s1 * y0) / det;
        for (int i = 0; i < N_SAMPLES; ++i) {
            elem[1][i] -= (lam_c0 + lam_c1 * tau[i]);
        }
        printf("Detrended Mars lam: c0 = %.6f deg, c1 = %.6f deg (15,000 yr ramp)\n", lam_c0, lam_c1);
    }

    double dt_yr  = (t_end - t_start) / ((double)(N_SAMPLES - 1) * JULIAN_YEAR);
    double f_nyq  = 0.5 / dt_yr;
    double df_bin = 1.0 / ((double)N_SAMPLES * dt_yr);

    FreqBasis fb;
    build_mars_helio_basis(&fb, f_V, f_E, f_M, f_J, f_S, f_U, f_nyq, 0.5 * df_bin);

    int n_cols = 0;
    double *coeffs_flat = NULL;
    printf("Mars Pass 1 (theoretical basis): %d candidate frequencies...\n", fb.count);
    if (fit_basis_cholesky(N_SAMPLES, t_yr, tau, 6, elem, &fb, POLY_DEG, &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Mars Pass 1 Cholesky failed\n");
        fclose(fp);
        return 1;
    }

    double *res_a   = (double *)malloc(N_SAMPLES * sizeof(double));
    double *res_lam = (double *)malloc(N_SAMPLES * sizeof(double));
    double *res_k   = (double *)malloc(N_SAMPLES * sizeof(double));
    double *res_h   = (double *)malloc(N_SAMPLES * sizeof(double));

    const int naff_rounds[2][4] = {
        { 10, 45, 25, 25 },
        { 15, 50, 25, 25 }
    };
    for (int rnd = 0; rnd < 2; ++rnd) {
        int i_res;
        #pragma omp parallel for schedule(static)
        for (i_res = 0; i_res < N_SAMPLES; ++i_res) {
            double fit_v[4] = { 0.0, 0.0, 0.0, 0.0 };
            double tp = 1.0;
            for (int p = 0; p <= POLY_DEG; ++p) {
                for (int e = 0; e < 4; ++e) fit_v[e] += coeffs_flat[(size_t)e * n_cols + p] * tp;
                tp *= tau[i_res];
            }
            int col_i = POLY_DEG + 1;
            for (int f = 0; f < fb.count; ++f) {
                double ang = TWO_PI * fb.list[f].freq_cy_yr * t_yr[i_res];
                double ca = cos(ang), sa = sin(ang), mp = 1.0;
                for (uint32_t d = 0; d <= fb.list[f].deg; ++d) {
                    for (int e = 0; e < 4; ++e) {
                        fit_v[e] += coeffs_flat[(size_t)e * n_cols + col_i] * mp * ca
                                  + coeffs_flat[(size_t)e * n_cols + col_i + 1] * mp * sa;
                    }
                    col_i += 2;
                    mp *= tau[i_res];
                }
            }
            res_a[i_res]   = elem[0][i_res] - fit_v[0];
            res_lam[i_res] = elem[1][i_res] - fit_v[1];
            res_k[i_res]   = elem[2][i_res] - fit_v[2];
            res_h[i_res]   = elem[3][i_res] - fit_v[3];
        }
        int prev_cnt = fb.count;
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_lam, naff_rounds[rnd][1], 1u, 131072);
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_k,   naff_rounds[rnd][2], 1u, 131072);
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_h,   naff_rounds[rnd][3], 1u, 131072);
        add_residual_naff_freqs(&fb, N_SAMPLES, t_yr, res_a,   naff_rounds[rnd][0], 1u, 131072);
        free(coeffs_flat);
        coeffs_flat = NULL;

        printf("Mars Pass 1%c (+%d empirical NAFF freqs -> %d total)...\n",
               'b' + rnd, fb.count - prev_cnt, fb.count);
        if (fit_basis_cholesky(N_SAMPLES, t_yr, tau, 6, elem, &fb, POLY_DEG, &n_cols, &coeffs_flat) != 0) {
            fprintf(stderr, "Mars Pass 1%c Cholesky failed\n", 'b' + rnd);
            fclose(fp);
            return 1;
        }
    }
    free(res_a); free(res_lam); free(res_k); free(res_h);

    const double a_ref_km = 1.5237 * AU_KM;
    FreqBasis pruned = fb;
    pruned.count = 0;
    {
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
    }
    free(coeffs_flat);
    coeffs_flat = NULL;
    fb = pruned;

    if (fit_basis_cholesky(N_SAMPLES, t_yr, tau, 6, elem, &fb, POLY_DEG, &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Mars Pass 2 Cholesky failed\n");
        fclose(fp);
        return 1;
    }
    /* Restore the exact linear mean-longitude ramp into tau^0 and tau^1 of elem[1] */
    coeffs_flat[(size_t)1 * (size_t)n_cols + 0] += lam_c0;
    coeffs_flat[(size_t)1 * (size_t)n_cols + 1] += lam_c1;
    printf("Mars Pass 2 (pruned >= %.0f km): %d freqs -> %d cols (POLY_DEG=%d, Ridge=%.1e)\n",
           PRUNE_THRESH_KM, fb.count, n_cols, POLY_DEG, RIDGE_ALPHA);

    /* ================================================================
     * STEP 3: Write standalone mars_poisson.bin
     * ================================================================ */
    MarsPoissonHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "MARSPOIS", 8);
    hdr.version      = 1u;
    hdr.poly_deg     = POLY_DEG;
    hdr.n_freqs      = (uint32_t)fb.count;
    hdr.n_cols       = (uint32_t)n_cols;
    hdr.sun_poly_deg = SUN_POLY_DEG;
    hdr.n_sun_freqs  = (uint32_t)sun_fb.count;
    hdr.n_sun_cols   = (uint32_t)n_sun_cols;
    hdr.reserved     = 0u;
    hdr.t_start      = t_start;
    hdr.t_end        = t_end;
    hdr.t_mid        = t_mid;
    hdr.t_half_yr    = t_half_yr;

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("Failed to open output file"); fclose(fp); return 1; }
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(fb.list, sizeof(MarsPoissonFreq), (size_t)fb.count, out);
    fwrite(coeffs_flat, sizeof(double), 6u * (size_t)n_cols, out);
    fwrite(sun_fb.list, sizeof(MarsPoissonFreq), (size_t)sun_fb.count, out);
    fwrite(sun_coeffs, sizeof(double), 3u * (size_t)n_sun_cols, out);
    fclose(out);

    size_t total_bytes = sizeof(hdr)
                       + (size_t)fb.count * sizeof(MarsPoissonFreq)
                       + 6u * (size_t)n_cols * sizeof(double)
                       + (size_t)sun_fb.count * sizeof(MarsPoissonFreq)
                       + 3u * (size_t)n_sun_cols * sizeof(double);
    printf("\nWrote %s (%zu bytes, %.2f KB)\n", out_path, total_bytes, (double)total_bytes / 1024.0);

    /* ================================================================
     * STEP 4: Direct 50,000-epoch off-grid verification vs. DE441.eph
     * ================================================================ */
    double sum_p2 = 0.0, max_p = 0.0, sum_a2 = 0.0, max_a = 0.0;
    double sum_v2 = 0.0, max_v = 0.0, worst_jed = t_start;
    cached = -1;

    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed;
        if (i == 0)                     jed = t_start;
        else if (i == VERIFY_EPOCHS - 1) jed = t_end;
        else                            jed = t_start + (((double)i + 0.3719) / (double)VERIFY_EPOCHS) * (t_end - t_start);

        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached) {
            seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET);
            fread(rec, sizeof(double), REC_DOUBLES, fp);
            cached = rec_idx;
        }
        double rp[3], rv[3], fp_v[3], fv[3];
        eval_de441_body(rec, ipt[DE_MARS_INDEX], ss[2], jed - rec[0], rp, rv);
        eval_poisson_state(&hdr, fb.list, coeffs_flat, sun_fb.list, sun_coeffs, jed, fp_v, fv);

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

    free(t_yr); free(tau); free(coeffs_flat); free(sun_coeffs);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    return 0;
}
