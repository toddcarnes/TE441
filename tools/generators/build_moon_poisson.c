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
#define DE_MOON_INDEX     9
#define DE_SUN_INDEX      10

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

static const double ICRF_TO_J2000_ECLIP[3][3] = {
    {  9.9999999999999423e-01, -7.0782797441991980e-08,  8.0561489389971497e-08 },
    {  3.2896444238031943e-08,  9.1748212991456968e-01,  3.9777699944494449e-01 },
    { -1.0206949565339592e-07, -3.9777699944493955e-01,  9.1748212991456679e-01 }
};

typedef struct {
    char     magic[8];      /* "MOONPOIS" */
    uint32_t version;       /* 1 */
    uint32_t arg_poly_deg;  /* Polynomial degree of D, l, l', F, W1, q_E, p_E (6) */
    uint32_t poly_deg;      /* Secular polynomial degree of d_lon, lat, r (6) */
    uint32_t n_terms;       /* Number of trigonometric/Poisson terms */
    uint32_t n_cols;        /* Design matrix columns per spherical coord */
    uint32_t reserved;      /* 0 (explicit 8-byte alignment) */
    double   t_start;
    double   t_end;
    double   t_mid;
    double   t_half_yr;
} MoonPoissonHeader;

typedef struct {
    int8_t   iD;
    int8_t   il;
    int8_t   ilp;
    int8_t   iF;
    int8_t   iW;
    uint8_t  deg;
    uint16_t reserved;
    double   extra_freq_cy_yr;
} MoonPoissonTerm;

_Static_assert(sizeof(MoonPoissonHeader) == 64, "MoonPoissonHeader must be 64 bytes");
_Static_assert(sizeof(MoonPoissonTerm) == 16, "MoonPoissonTerm must be 16 bytes");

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

/* Rotate a 3D vector from ICRF equatorial to J2000.0 mean ecliptic coordinates. */
static void icrf_to_eclip(const double in[3], double out[3]) {
    for (int i = 0; i < 3; ++i) {
        out[i] = ICRF_TO_J2000_ECLIP[i][0] * in[0]
               + ICRF_TO_J2000_ECLIP[i][1] * in[1]
               + ICRF_TO_J2000_ECLIP[i][2] * in[2];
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
        int i;
        #pragma omp parallel for schedule(static) if (n - j > 128)
        for (i = j + 1; i < n; ++i) {
            double s = A[(size_t)i * (size_t)n + (size_t)j];
            const double *row_i = &A[(size_t)i * (size_t)n];
            const double *row_j = &A[(size_t)j * (size_t)n];
            for (int k = 0; k < j; ++k) {
                s -= row_i[k] * row_j[k];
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

/* Fit degree-deg polynomial in orthogonal Chebyshev basis T_0..T_deg(tau)
 * (condition number ~1.4 even at deg=12), then convert to exact monomials. */
static void fit_poly_1d(int n, const double *tau, const double *y, int deg, double *out_c) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, y0 = 0.0, y1 = 0.0;
    for (int i = 0; i < n; ++i) {
        double u = tau[i], v = y[i];
        s0 += 1.0; s1 += u; s2 += u * u;
        y0 += v;   y1 += u * v;
    }
    double det = s0 * s2 - s1 * s1;
    double c0 = (y0 * s2 - y1 * s1) / det;
    double c1 = (s0 * y1 - s1 * y0) / det;

    int m = deg + 1;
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
    cholesky_factor(m, ATA);
    cholesky_solve(m, ATA, ATb, c_cheb);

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

/* Measure empirical mean orbital frequency (cycles/yr) by unwrapping ecliptic longitude over 30,000 yr. */
static double measure_planet_freq(FILE *fp, const double ss[3],
                                  const int32_t ipt_body[3], const int32_t ipt_sun[3],
                                  int64_t max_rec, int ns) {
    double t_start = ss[0], t_end = ss[1], t_mid = 0.5 * (t_start + t_end);
    int64_t cached = -1;
    double rec[REC_DOUBLES];
    double prev = 0.0, off = 0.0;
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
        double pb[3], ps[3], rh[3], re[3];
        eval_de441_body(rec, ipt_body, ss[2], jed - rec[0], pb, NULL);
        eval_de441_body(rec, ipt_sun,  ss[2], jed - rec[0], ps, NULL);
        for (int a = 0; a < 3; ++a) rh[a] = pb[a] - ps[a];
        icrf_to_eclip(rh, re);
        double lon = atan2(re[1], re[0]);
        if (i > 0) {
            double dl = lon - prev;
            if (dl > M_PI) off -= TWO_PI;
            else if (dl < -M_PI) off += TWO_PI;
        }
        prev = lon;
        double cy = (lon + off) / TWO_PI;
        st += ty; st2 += ty * ty; sy += cy; sty += ty * cy;
    }
    return (ns * sty - st * sy) / (ns * st2 - st * st);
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
    int cur = poly_deg + 1;
    for (int f = 0; f < tb->count; ++f) {
        t_col_start[f] = cur;
        cur += 2 * ((int)tb->list[f].deg + 1);
    }

    double *ATA = (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
    double *ATb = (double *)calloc(3u * (size_t)n_cols, sizeof(double));
    double *coeffs_flat = (double *)calloc(3u * (size_t)n_cols, sizeof(double));
    const int CHUNK = 4096;
    double *col_blk = (double *)malloc((size_t)n_cols * (size_t)CHUNK * sizeof(double));
    double *y_blk   = (double *)malloc(3u * (size_t)CHUNK * sizeof(double));
    double *t_blk   = (double *)malloc((size_t)CHUNK * sizeof(double));
    double *u_blk   = (double *)malloc((size_t)CHUNK * sizeof(double));
    double *a_blk   = (double *)malloc(5u * (size_t)CHUNK * sizeof(double));
    if (!ATA || !ATb || !coeffs_flat || !col_blk || !y_blk || !t_blk || !u_blk || !a_blk) {
        free(t_col_start); free(ATA); free(ATb); free(coeffs_flat);
        free(col_blk); free(y_blk); free(t_blk); free(u_blk); free(a_blk);
        return -1;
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

    int rc = cholesky_factor(n_cols, ATA);
    if (rc == 0) {
        for (int e = 0; e < 3; ++e) {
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

/* Independent in-builder evaluator reconstructing states and exact analytical rates for verification. */
static void eval_moon_poisson_state(const MoonPoissonHeader *h,
                                    const double *arg_poly, /* [7 * (arg_poly_deg + 1)] */
                                    const MoonPoissonTerm *terms,
                                    const double *coeffs,
                                    double jed, double pos_km[3], double vel_kms[3]) {
    double t_yr     = (jed - h->t_mid) / JULIAN_YEAR;
    double inv_half = 1.0 / h->t_half_yr;
    double tau      = t_yr * inv_half;
    double inv_sec  = 1.0 / SEC_PER_JYR;

    int ap_stride = (int)h->arg_poly_deg + 1;
    double args[N_ARG_POLYS], dargs[N_ARG_POLYS]; /* 0:D, 1:l, 2:l', 3:F, 4:W1, 5:q_E, 6:p_E */
    for (int a = 0; a < N_ARG_POLYS; ++a) {
        args[a] = eval_poly(&arg_poly[(size_t)a * (size_t)ap_stride], (int)h->arg_poly_deg,
                            tau, inv_half, vel_kms ? &dargs[a] : NULL);
    }

    uint32_t n_cols = h->n_cols;
    double sph[3]  = { 0.0, 0.0, 0.0 }; /* d_lon_rad, lat_rad, r_km in ecliptic of date */
    double dsph[3] = { 0.0, 0.0, 0.0 };

    double t_pow = 1.0, t_prev = 0.0;
    for (uint32_t p = 0; p <= h->poly_deg; ++p) {
        double dp_dt = (p > 0) ? ((double)p * t_prev * inv_half) : 0.0;
        for (int e = 0; e < 3; ++e) {
            double cv = coeffs[(size_t)e * n_cols + p];
            sph[e] += cv * t_pow;
            if (vel_kms && p > 0) dsph[e] += cv * dp_dt;
        }
        t_prev = t_pow;
        t_pow *= tau;
    }

    uint32_t col = h->poly_deg + 1;
    for (uint32_t i = 0; i < h->n_terms; ++i) {
        const MoonPoissonTerm *trm = &terms[i];
        double ang = (double)trm->iD  * args[0]
                   + (double)trm->il  * args[1]
                   + (double)trm->ilp * args[2]
                   + (double)trm->iF  * args[3]
                   + (double)trm->iW  * args[4]
                   + TWO_PI * trm->extra_freq_cy_yr * t_yr;
        double c = cos(ang), s = sin(ang);
        double dang = 0.0;
        if (vel_kms) {
            dang = (double)trm->iD  * dargs[0]
                 + (double)trm->il  * dargs[1]
                 + (double)trm->ilp * dargs[2]
                 + (double)trm->iF  * dargs[3]
                 + (double)trm->iW  * dargs[4]
                 + TWO_PI * trm->extra_freq_cy_yr;
        }
        double mp = 1.0, m_prev = 0.0;
        for (uint32_t m = 0; m <= trm->deg; ++m) {
            double tc = mp * c, ts = mp * s;
            if (vel_kms) {
                double dm_dt = (m > 0) ? ((double)m * m_prev * inv_half) : 0.0;
                double dtc = dm_dt * c - dang * ts;
                double dts = dm_dt * s + dang * tc;
                for (int e = 0; e < 3; ++e) {
                    const double *row = &coeffs[(size_t)e * n_cols + col];
                    sph[e]  += row[0] * tc  + row[1] * ts;
                    dsph[e] += row[0] * dtc + row[1] * dts;
                }
            } else {
                for (int e = 0; e < 3; ++e) {
                    const double *row = &coeffs[(size_t)e * n_cols + col];
                    sph[e] += row[0] * tc + row[1] * ts;
                }
            }
            col += 2;
            m_prev = mp;
            mp *= tau;
        }
    }

    /* Spherical ecliptic of date -> Cartesian ecliptic of date */
    double lon = args[4] + sph[0];
    double lat = sph[1];
    double r   = sph[2];
    double cB = cos(lat), sB = sin(lat), cL = cos(lon), sL = sin(lon);

    double xd = r * cB * cL;
    double yd = r * cB * sL;
    double zd = r * sB;

    /* Rotate ecliptic of date -> J2000.0 mean ecliptic via (q_E, p_E) triad */
    double qE = args[5], pE = args[6];
    double f_vec[3], g_vec[3], w_vec[3];
    eclip_date_triad(qE, pE, f_vec, g_vec, w_vec);

    double rx = xd * f_vec[0] + yd * g_vec[0] + zd * w_vec[0];
    double ry = xd * f_vec[1] + yd * g_vec[1] + zd * w_vec[1];
    double rz = xd * f_vec[2] + yd * g_vec[2] + zd * w_vec[2];

    /* J2000.0 mean ecliptic -> native Geocentric ICRF equatorial */
    pos_km[0] = rx * ICRF_TO_J2000_ECLIP[0][0] + ry * ICRF_TO_J2000_ECLIP[1][0] + rz * ICRF_TO_J2000_ECLIP[2][0];
    pos_km[1] = rx * ICRF_TO_J2000_ECLIP[0][1] + ry * ICRF_TO_J2000_ECLIP[1][1] + rz * ICRF_TO_J2000_ECLIP[2][1];
    pos_km[2] = rx * ICRF_TO_J2000_ECLIP[0][2] + ry * ICRF_TO_J2000_ECLIP[1][2] + rz * ICRF_TO_J2000_ECLIP[2][2];

    if (vel_kms) {
        double dlon = dargs[4] + dsph[0];
        double dlat = dsph[1];
        double dr   = dsph[2];
        double vxd = dr * cB * cL - r * sB * cL * dlat - r * cB * sL * dlon;
        double vyd = dr * cB * sL - r * sB * sL * dlat + r * cB * cL * dlon;
        double vzd = dr * sB      + r * cB * dlat;

        double dqE = dargs[5], dpE = dargs[6];
        double inv_s2 = 1.0 / (1.0 + qE * qE + pE * pE);
        double ds2    = 2.0 * (qE * dqE + pE * dpE);
        double df_vec[3] = {
            (2.0 * (qE * dqE - pE * dpE) - f_vec[0] * ds2) * inv_s2,
            (2.0 * (dqE * pE + qE * dpE) - f_vec[1] * ds2) * inv_s2,
            (-2.0 * dpE                  - f_vec[2] * ds2) * inv_s2
        };
        double dg_vec[3] = {
            (2.0 * (dqE * pE + qE * dpE) - g_vec[0] * ds2) * inv_s2,
            (2.0 * (pE * dpE - qE * dqE) - g_vec[1] * ds2) * inv_s2,
            ( 2.0 * dqE                  - g_vec[2] * ds2) * inv_s2
        };
        double dw_vec[3] = {
            ( 2.0 * dpE                  - w_vec[0] * ds2) * inv_s2,
            (-2.0 * dqE                  - w_vec[1] * ds2) * inv_s2,
            (-ds2                        - w_vec[2] * ds2) * inv_s2
        };

        double vx = vxd*f_vec[0] + xd*df_vec[0] + vyd*g_vec[0] + yd*dg_vec[0] + vzd*w_vec[0] + zd*dw_vec[0];
        double vy = vxd*f_vec[1] + xd*df_vec[1] + vyd*g_vec[1] + yd*dg_vec[1] + vzd*w_vec[1] + zd*dw_vec[1];
        double vz = vxd*f_vec[2] + xd*df_vec[2] + vyd*g_vec[2] + yd*dg_vec[2] + vzd*w_vec[2] + zd*dw_vec[2];

        vel_kms[0] = (vx * ICRF_TO_J2000_ECLIP[0][0] + vy * ICRF_TO_J2000_ECLIP[1][0] + vz * ICRF_TO_J2000_ECLIP[2][0]) * inv_sec;
        vel_kms[1] = (vx * ICRF_TO_J2000_ECLIP[0][1] + vy * ICRF_TO_J2000_ECLIP[1][1] + vz * ICRF_TO_J2000_ECLIP[2][1]) * inv_sec;
        vel_kms[2] = (vx * ICRF_TO_J2000_ECLIP[0][2] + vy * ICRF_TO_J2000_ECLIP[1][2] + vz * ICRF_TO_J2000_ECLIP[2][2]) * inv_sec;
    }
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/moon_poisson.bin";

    FILE *fp = fopen(eph_path, "rb");
    if (!fp) { perror("Failed to open DE441 ephemeris"); return 1; }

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
    int64_t n_recs   = (int64_t)llround((t_end - t_start) / ss[2]);
    int64_t max_rec  = n_recs - 1;
    int ap_stride    = ARG_POLY_DEG + 1;

    /* =====================================================================
     * STEP 1A: Extract EMB's smooth secular orbital plane (q_E(tau), p_E(tau))
     *          relative to J2000.0 ecliptic (1 sample per 10 records ~ 34k pts)
     * ===================================================================== */
    printf("Step 1A: Extracting Earth mean ecliptic of date (q_E, p_E) across 30,000 yr...\n");
    int n_ec = (int)((n_recs + 9) / 10);
    double *ec_tau = (double *)malloc((size_t)n_ec * sizeof(double));
    double *ec_q   = (double *)malloc((size_t)n_ec * sizeof(double));
    double *ec_p   = (double *)malloc((size_t)n_ec * sizeof(double));
    double rec[REC_DOUBLES];
    for (int i = 0; i < n_ec; ++i) {
        int64_t r = (int64_t)i * 10;
        if (r > max_rec) r = max_rec;
        seek64(fp, (2 + r) * REC_BYTES, SEEK_SET);
        fread(rec, sizeof(double), REC_DOUBLES, fp);
        double pe[3], ve[3], ps[3], vs[3], rh[3], vh[3], re[3], vhe[3];
        eval_de441_body(rec, ipt[DE_EMB_INDEX], ss[2], 14.0, pe, ve);
        eval_de441_body(rec, ipt[DE_SUN_INDEX], ss[2], 14.0, ps, vs);
        for (int a = 0; a < 3; ++a) { rh[a] = pe[a] - ps[a]; vh[a] = ve[a] - vs[a]; }
        icrf_to_eclip(rh, re);
        icrf_to_eclip(vh, vhe);
        double hv[3] = {
            re[1]*vhe[2] - re[2]*vhe[1],
            re[2]*vhe[0] - re[0]*vhe[2],
            re[0]*vhe[1] - re[1]*vhe[0]
        };
        double hm = sqrt(hv[0]*hv[0] + hv[1]*hv[1] + hv[2]*hv[2]);
        double hh[3] = { hv[0]/hm, hv[1]/hm, hv[2]/hm };
        ec_tau[i] = (((rec[0] + 14.0) - t_mid) / JULIAN_YEAR) / t_half_yr;
        ec_q[i]   = -hh[1] / (1.0 + hh[2]);
        ec_p[i]   =  hh[0] / (1.0 + hh[2]);
    }
    double p_qE[20], p_pE[20];
    fit_poly_1d(n_ec, ec_tau, ec_q, ARG_POLY_DEG, p_qE);
    fit_poly_1d(n_ec, ec_tau, ec_p, ARG_POLY_DEG, p_pE);
    free(ec_tau); free(ec_q); free(ec_p);

    /* =====================================================================
     * STEP 1B: Stream DE441.eph sequentially in the ecliptic-of-date frame
     *          to extract exact unwrapped W1, varpi_M, Omega_M, L_E, varpi_E
     * ===================================================================== */
    printf("Step 1B: Extracting exact 30,000-yr Delaunay arguments in ecliptic of date...\n");
    int n_arg_pts = (int)n_recs;
    double *at_tau  = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    double *u_W1    = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    double *u_varpi = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    double *u_Omega = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    double *u_LE    = (double *)malloc((size_t)n_arg_pts * sizeof(double));
    double *u_vpE   = (double *)malloc((size_t)n_arg_pts * sizeof(double));

    seek64(fp, 2 * REC_BYTES, SEEK_SET);
    double prev_lonM = 0.0, off_lonM = 0.0;
    double prev_vpM  = 0.0, off_vpM  = 0.0;
    double prev_omM  = 0.0, off_omM  = 0.0;
    double prev_LE   = 0.0, off_LE   = 0.0;
    double prev_vpE  = 0.0, off_vpE  = 0.0;
    int first_lon = 1;

    for (int64_t r = 0; r < n_recs; ++r) {
        if (fread(rec, sizeof(double), REC_DOUBLES, fp) != REC_DOUBLES) return 1;
        double jed_mid = rec[0] + 14.0;
        double tau_mid = ((jed_mid - t_mid) / JULIAN_YEAR) / t_half_yr;
        double qE = eval_poly(p_qE, ARG_POLY_DEG, tau_mid, 1.0 / t_half_yr, NULL);
        double pE = eval_poly(p_pE, ARG_POLY_DEG, tau_mid, 1.0 / t_half_yr, NULL);

        double sum_ex = 0.0, sum_ey = 0.0, sum_hx = 0.0, sum_hy = 0.0, mid_lonM = 0.0;
        for (int s = 0; s < 8; ++s) {
            double dt = ((double)s + 0.5) * 4.0;
            double pm[3], vm[3], rm_j[3], vm_j[3], rm[3], vme[3];
            eval_de441_body(rec, ipt[DE_MOON_INDEX], ss[2], dt, pm, vm);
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

        double pe[3], ve[3], ps[3], vs[3], rh[3], vh[3], re_j[3], vh_j[3], re[3], vhe[3];
        eval_de441_body(rec, ipt[DE_EMB_INDEX], ss[2], 14.0, pe, ve);
        eval_de441_body(rec, ipt[DE_SUN_INDEX], ss[2], 14.0, ps, vs);
        for (int a = 0; a < 3; ++a) { rh[a] = pe[a] - ps[a]; vh[a] = ve[a] - vs[a]; }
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
    fit_poly_1d(n_arg_pts, at_tau, u_W1,    ARG_POLY_DEG, p_W1);
    fit_poly_1d(n_arg_pts, at_tau, u_varpi, ARG_POLY_DEG, p_vpM);
    fit_poly_1d(n_arg_pts, at_tau, u_Omega, ARG_POLY_DEG, p_omM);
    fit_poly_1d(n_arg_pts, at_tau, u_LE,    ARG_POLY_DEG, p_LE);
    fit_poly_1d(n_arg_pts, at_tau, u_vpE,   ARG_POLY_DEG, p_vpE);

    free(at_tau); free(u_W1); free(u_varpi); free(u_Omega); free(u_LE); free(u_vpE);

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

    double f_V = measure_planet_freq(fp, ss, ipt[DE_VENUS_INDEX],   ipt[DE_SUN_INDEX], max_rec, 150001);
    double f_E = measure_planet_freq(fp, ss, ipt[DE_EMB_INDEX],     ipt[DE_SUN_INDEX], max_rec, 100001);
    double f_M = measure_planet_freq(fp, ss, ipt[DE_MARS_INDEX],    ipt[DE_SUN_INDEX], max_rec, 60001);
    double f_J = measure_planet_freq(fp, ss, ipt[DE_JUPITER_INDEX], ipt[DE_SUN_INDEX], max_rec, 15001);
    double f_S = measure_planet_freq(fp, ss, ipt[DE_SATURN_INDEX],  ipt[DE_SUN_INDEX], max_rec, 15001);

    /* =====================================================================
     * STEP 2: Sample M = 220,000 alias-free jittered Moon states in ecliptic of date
     * ===================================================================== */
    printf("\nStep 2: Sampling %d alias-free jittered Moon states in ecliptic of date...\n", N_FIT_SAMPLES);
    double *t_yr = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    double *tau  = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    double *arg_vals[5];
    for (int a = 0; a < 5; ++a) arg_vals[a] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    double *targets[3];
    for (int e = 0; e < 3; ++e) targets[e] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));

    int64_t cached = -1;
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

        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached) {
            seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET);
            fread(rec, sizeof(double), REC_DOUBLES, fp);
            cached = rec_idx;
        }
        double pm[3], rm_j[3], rm[3];
        eval_de441_body(rec, ipt[DE_MOON_INDEX], ss[2], jed - rec[0], pm, NULL);
        icrf_to_eclip(pm, rm_j);
        j2000_eclip_to_date(rm_j, qE, pE, rm);

        double r_mag = sqrt(rm[0]*rm[0] + rm[1]*rm[1] + rm[2]*rm[2]);
        double lon   = atan2(rm[1], rm[0]);
        double lat   = asin(rm[2] / r_mag);

        targets[0][i] = wrap_rad_pi(lon - arg_vals[4][i]);
        targets[1][i] = lat;
        targets[2][i] = r_mag;
    }

    /* =====================================================================
     * STEP 3: Collinearity-free Delaunay + J2 + Planetary Fit -> Prune -> Pass 2
     * ===================================================================== */
    TermBasis tb;
    for (int a = 0; a < 5; ++a) tb.arg_rate[a] = d_rates[a];
    build_moon_basis(&tb, f_V, f_E, f_M, f_J, f_S);

    int n_cols = 0;
    double *coeffs_flat = NULL;
    int est_cols = SEC_POLY_DEG + 1;
    for (int i = 0; i < tb.count; ++i) est_cols += 2 * ((int)tb.list[i].deg + 1);
    printf("Pass 1 (collinearity-free basis): %d candidate terms (%d cols, M=%d)...\n",
           tb.count, est_cols, N_FIT_SAMPLES / 5);
    if (fit_moon_cholesky(N_FIT_SAMPLES, 5, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG,
                          &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Pass 1 Cholesky failed\n"); fclose(fp); return 1;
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
    /* Hunt residual slow-band secular/planetary beats (alias-free on jittered samples!) */
    {
        int n_use = (N_FIT_SAMPLES + 5 - 1) / 5;
        double *res_as[3];
        for (int e = 0; e < 3; ++e) res_as[e] = (double *)malloc((size_t)n_use * sizeof(double));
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
        printf("Slow-band alias-free peak hunter added %d new terms (total %d).\n", added, pruned.count);
        for (int e = 0; e < 3; ++e) free(res_as[e]);
    }

    free(coeffs_flat); coeffs_flat = NULL;
    tb = pruned;

    printf("Pass 2 (pruned >= %.3f\" + hunted peaks): %d terms (M=%d)...\n",
           PRUNE_THRESH_AS, tb.count, N_FIT_SAMPLES);
    if (fit_moon_cholesky(N_FIT_SAMPLES, 1, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG,
                          &n_cols, &coeffs_flat) != 0) {
        fprintf(stderr, "Pass 2 Cholesky failed\n"); fclose(fp); return 1;
    }
    printf("Pass 2 solved: %d terms -> %d cols (POLY_DEG=%d, Ridge=%.1e)\n",
           tb.count, n_cols, SEC_POLY_DEG, RIDGE_ALPHA);

    /* =====================================================================
     * STEP 4: Write standalone moon_poisson.bin
     * ===================================================================== */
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

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("Failed to open output file"); fclose(fp); return 1; }
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(arg_poly, sizeof(double), (size_t)N_ARG_POLYS * (size_t)ap_stride, out);
    fwrite(tb.list, sizeof(MoonPoissonTerm), (size_t)tb.count, out);
    fwrite(coeffs_flat, sizeof(double), 3u * (size_t)n_cols, out);
    fclose(out);

    size_t total_bytes = sizeof(hdr)
                       + (size_t)N_ARG_POLYS * (size_t)ap_stride * sizeof(double)
                       + (size_t)tb.count * sizeof(MoonPoissonTerm)
                       + 3u * (size_t)n_cols * sizeof(double);
    printf("\nWrote %s (%zu bytes, %.2f KB)\n", out_path, total_bytes, (double)total_bytes / 1024.0);

    /* =====================================================================
     * STEP 5: Direct 50,000-epoch off-grid verification vs. DE441.eph
     * ===================================================================== */
    double sum_p2 = 0.0, max_p = 0.0, sum_a2 = 0.0, max_a = 0.0;
    double sum_v2 = 0.0, max_v = 0.0, worst_jed = t_start;
    double dec_a2[10] = {0}; int dec_n[10] = {0};
    cached = -1;

    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed;
        if (i == 0)                      jed = t_start;
        else if (i == VERIFY_EPOCHS - 1) jed = t_end;
        else                             jed = t_start + (((double)i + 0.3719) / (double)VERIFY_EPOCHS) * span;

        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached) {
            seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET);
            fread(rec, sizeof(double), REC_DOUBLES, fp);
            cached = rec_idx;
        }
        double rp[3], rv[3], fp_v[3], fv[3];
        eval_de441_body(rec, ipt[DE_MOON_INDEX], ss[2], jed - rec[0], rp, rv);
        eval_moon_poisson_state(&hdr, arg_poly, tb.list, coeffs_flat, jed, fp_v, fv);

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
        double ang = atan2(sqrt(cx*cx + cy*cy + cz*cz), dot) * RAD_TO_ARCSEC;
        sum_a2 += ang * ang; if (ang > max_a) max_a = ang;

        int b = (int)((jed - t_start) / span * 10.0);
        if (b >= 10) b = 9;
        dec_a2[b] += ang * ang; dec_n[b]++;
    }

    fclose(fp);
    printf("\nOff-grid verification (%d epochs vs %s):\n", VERIFY_EPOCHS, eph_path);
    printf("  3D Position Error : RMS = %10.3f km    | Max = %10.3f km (at JED %.2f)\n",
           sqrt(sum_p2 / VERIFY_EPOCHS), max_p, worst_jed);
    printf("  Angular Error     : RMS = %10.3f\"     | Max = %10.3f\"\n",
           sqrt(sum_a2 / VERIFY_EPOCHS), max_a);
    printf("  3D Velocity Error : RMS =  %.3e km/s | Max =  %.3e km/s\n",
           sqrt(sum_v2 / VERIFY_EPOCHS), max_v);
    printf("  Angular RMS by time decile (0=-13000y .. 9=+17000y):\n   ");
    for (int b = 0; b < 10; ++b) printf(" %d:%.2f\"", b, sqrt(dec_a2[b] / dec_n[b]));
    printf("\n");

    free(t_yr); free(tau); free(coeffs_flat);
    for (int a = 0; a < 5; ++a) free(arg_vals[a]);
    for (int e = 0; e < 3; ++e) free(targets[e]);
    return 0;
}
