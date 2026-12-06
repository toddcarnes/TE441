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
 * build_libration_poisson.c
 * =========================
 * Standalone C17 builder that fits DE441.eph lpt (ipt[12], Lunar Physical
 * Librations: phi, theta, psi Euler angles in rad) across the full 30,000-yr
 * DE441 span using an analytical nonlinear-Delaunay + free-libration +
 * planetary Poisson series ("LIBRPOIS", 64-byte header + 6 degree-12
 * polynomials: D, l, l', F, W1, psi_poly).
 *
 * Reuses the exact 5 nonlinear degree-12 Delaunay arguments from moon_poisson.bin
 * (already extracted from DE441.eph!) plus a Chebyshev-orthogonal degree-12
 * trend polynomial for the continuously unwrapped lunar rotation angle psi(t),
 * followed by Pass 1 fit -> alias-free periodogram peak hunter (automatically
 * capturing free physical librations at ~2.89 yr, ~74.6 yr, ~24.2 yr, plus
 * planetary/secular beats!) -> Pass 2 refit & 50k direct DE441 verification.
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

/* Portable 64-bit file seek required for multi-GB JPL DE441.eph. */
static int seek64(FILE *fp, int64_t off, int origin) {
#if defined(_WIN32)
    return _fseeki64(fp, off, origin);
#else
    return fseeko(fp, (off_t)off, origin);
#endif
}

#ifdef _OPENMP
  #include <omp.h>
#endif

#ifndef M_PI
  #define M_PI 3.14159265358979323846264338327950288
#endif

#define REC_DOUBLES     1018
#define REC_BYTES       (REC_DOUBLES * (int64_t)sizeof(double))
#define DE_VENUS_INDEX  1
#define DE_EMB_INDEX    2
#define DE_MARS_INDEX   3
#define DE_JUPITER_INDEX 4
#define DE_SATURN_INDEX 5
#define DE_SUN_INDEX    10
#define SEC_PER_DAY     86400.0
#define JULIAN_YEAR     365.25
#define SEC_PER_JYR     (JULIAN_YEAR * SEC_PER_DAY)
#define TWO_PI          (2.0 * M_PI)
#define RAD_TO_ARCSEC   206264.806247096355

#define ARG_POLY_DEG    12     /* Degree-12 polys for D, l, l', F, W1, psi_mean */
#define N_ARG_POLYS     6      /* 0:D, 1:l, 2:l', 3:F, 4:W1, 5:psi_mean */
#define SEC_POLY_DEG    6
#define N_FIT_SAMPLES   160000
#define VERIFY_EPOCHS   50000
#define RIDGE_ALPHA     1e-4
#define PRUNE_THRESH_AS 0.020
#define MAX_TERMS       2400

typedef struct {
    char     magic[8];      /* "LIBRPOIS" */
    uint32_t version;       /* 1 */
    uint32_t arg_poly_deg;  /* 12 */
    uint32_t poly_deg;      /* 6 */
    uint32_t n_terms;
    uint32_t n_cols;
    uint32_t reserved;      /* 0 */
    double   t_start;
    double   t_end;
    double   t_mid;
    double   t_half_yr;
} LibrPoissonHeader;

typedef struct {
    int8_t   iD;
    int8_t   il;
    int8_t   ilp;
    int8_t   iF;
    int8_t   iW;
    uint8_t  deg;
    uint16_t reserved;
    double   extra_freq_cy_yr;
} LibrPoissonTerm;

_Static_assert(sizeof(LibrPoissonHeader) == 64, "LibrPoissonHeader must be 64 bytes");
_Static_assert(sizeof(LibrPoissonTerm) == 16, "LibrPoissonTerm must be 16 bytes");

/* Read moon_poisson.bin header to reuse its exact DE441 degree-12 (D, l, l', F, W1) */
typedef struct {
    char     magic[8];
    uint32_t version, arg_poly_deg, poly_deg, n_terms, n_cols, reserved;
    double   t_start, t_end, t_mid, t_half_yr;
} MoonPoisHdr;

static const double ICRF_TO_J2000_ECLIP[3][3] = {
    {  9.9999999999999423e-01, -7.0782797441991980e-08,  8.0561489389971497e-08 },
    {  3.2896444238031943e-08,  9.1748212991456968e-01,  3.9777699944494449e-01 },
    { -1.0206949565339592e-07, -3.9777699944493955e-01,  9.1748212991456679e-01 }
};

/* Evaluate one body or series from an already-loaded 32-day JPL DE441 record. */
static void eval_de441_comp(const double *rec, const int32_t ipt[3], int ncomp, double granule,
                            double dt, double *val, double *rate) {
    int offset = ipt[0] - 1, ncoeff = ipt[1], nsub = ipt[2];
    double sub_len = granule / (double)nsub;
    int sub_idx = (int)floor(dt / sub_len);
    if (sub_idx < 0) sub_idx = 0;
    if (sub_idx >= nsub) sub_idx = nsub - 1;
    double x = (2.0 * (dt - sub_idx * sub_len) / sub_len) - 1.0;
    if (x < -1.0) x = -1.0;
    if (x > 1.0) x = 1.0;
    double vscale = 2.0 / (sub_len * SEC_PER_DAY), two_x = 2.0 * x;
    int base = offset + sub_idx * ncomp * ncoeff;
    for (int a = 0; a < ncomp; ++a) {
        const double *c = &rec[base + a * ncoeff];
        double t0 = 1.0, t1 = x, d0 = 0.0, d1 = 1.0;
        double p = c[0] + c[1] * x, v = c[1];
        for (int k = 2; k < ncoeff; ++k) {
            double tk = two_x * t1 - t0;
            double dk = 2.0 * t1 + two_x * d1 - d0;
            p += c[k] * tk; v += c[k] * dk;
            t0 = t1; t1 = tk; d0 = d1; d1 = dk;
        }
        val[a] = p;
        if (rate) rate[a] = v * vscale;
    }
}

/* In-place dense lower-triangular Cholesky factorization (A = L * L^T) of the normal matrix. */
static int cholesky_factor(int n, double *A) {
    for (int j = 0; j < n; ++j) {
        double sum = A[(size_t)j * n + j];
        for (int k = 0; k < j; ++k) { double v = A[(size_t)j * n + k]; sum -= v * v; }
        if (sum <= 0.0) return -1;
        double diag = sqrt(sum), inv_d = 1.0 / diag;
        A[(size_t)j * n + j] = diag;
        int i;
        #pragma omp parallel for schedule(static) if (n - j > 128)
        for (i = j + 1; i < n; ++i) {
            double s = A[(size_t)i * n + j];
            const double *ri = &A[(size_t)i * n], *rj = &A[(size_t)j * n];
            for (int k = 0; k < j; ++k) s -= ri[k] * rj[k];
            A[(size_t)i * n + j] = s * inv_d;
        }
    }
    return 0;
}

/* Solve L * L^T * x = b via forward and backward triangular substitution. */
static void cholesky_solve(int n, const double *L, const double *b, double *x) {
    for (int i = 0; i < n; ++i) {
        double s = b[i];
        for (int k = 0; k < i; ++k) s -= L[(size_t)i * n + k] * x[k];
        x[i] = s / L[(size_t)i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (int k = i + 1; k < n; ++k) s -= L[(size_t)k * n + i] * x[k];
        x[i] = s / L[(size_t)i * n + i];
    }
}

/* Fit a 1D secular polynomial in normalized time tau via least squares (Chebyshev-orthogonalized). */
static void fit_poly_1d_cheb(int n, const double *tau, const double *y, int deg, double *out_c) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, y0 = 0.0, y1 = 0.0;
    for (int i = 0; i < n; ++i) {
        double u = tau[i], v = y[i];
        s0 += 1.0; s1 += u; s2 += u * u; y0 += v; y1 += u * v;
    }
    double det = s0 * s2 - s1 * s1;
    double c0 = (y0 * s2 - y1 * s1) / det, c1 = (s0 * y1 - s1 * y0) / det;
    int m = deg + 1;
    double ATA[20 * 20] = {0}, ATb[20] = {0}, c_cheb[20] = {0};
    for (int i = 0; i < n; ++i) {
        double u = tau[i], r = y[i] - (c0 + c1 * u), T[20];
        T[0] = 1.0; if (m > 1) T[1] = u;
        for (int p = 2; p < m; ++p) T[p] = 2.0 * u * T[p - 1] - T[p - 2];
        for (int a = 0; a < m; ++a) {
            ATb[a] += T[a] * r;
            for (int b = 0; b <= a; ++b) ATA[a * m + b] += T[a] * T[b];
        }
    }
    cholesky_factor(m, ATA);
    cholesky_solve(m, ATA, ATb, c_cheb);

    double Tp[20] = {0}, Tc[20] = {0}, Tn[20] = {0};
    for (int k = 0; k < m; ++k) out_c[k] = 0.0;
    Tp[0] = 1.0; out_c[0] += c_cheb[0];
    if (m > 1) { Tc[1] = 1.0; out_c[1] += c_cheb[1]; }
    for (int p = 2; p < m; ++p) {
        for (int k = 0; k < m; ++k) Tn[k] = -Tp[k];
        for (int k = 1; k < m; ++k) Tn[k] += 2.0 * Tc[k - 1];
        for (int k = 0; k < m; ++k) { out_c[k] += c_cheb[p] * Tn[k]; Tp[k] = Tc[k]; Tc[k] = Tn[k]; }
    }
    out_c[0] += c0; out_c[1] += c1;
}

/* Evaluate a secular polynomial in tau and optional analytical derivative d/dt_yr. */
static double eval_poly(const double *c, int deg, double tau, double inv_half, double *deriv_yr) {
    double val = 0.0, dv = 0.0, tp = 1.0, tp_prev = 0.0;
    for (int p = 0; p <= deg; ++p) {
        val += c[p] * tp;
        if (deriv_yr && p > 0) dv += c[p] * (double)p * tp_prev * inv_half;
        tp_prev = tp; tp *= tau;
    }
    if (deriv_yr) *deriv_yr = dv;
    return val;
}

/* Measure empirical mean orbital frequency (cycles/yr) by unwrapping ecliptic longitude over 30,000 yr. */
static double measure_planet_freq(FILE *fp, const double ss[3],
                                  const int32_t ipt_b[3], const int32_t ipt_s[3],
                                  int64_t max_rec, int ns) {
    double t_start = ss[0], t_end = ss[1], t_mid = 0.5 * (t_start + t_end);
    int64_t cached = -1; double rec[REC_DOUBLES];
    double prev = 0.0, off = 0.0, st = 0.0, st2 = 0.0, sy = 0.0, sty = 0.0;
    for (int i = 0; i < ns; ++i) {
        double jed = t_start + ((double)i / (double)(ns - 1)) * (t_end - t_start);
        double ty = (jed - t_mid) / JULIAN_YEAR;
        int64_t r = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (r < 0) r = 0;
        if (r > max_rec) r = max_rec;
        if (r != cached) { seek64(fp, (2 + r) * REC_BYTES, SEEK_SET); fread(rec, sizeof(double), REC_DOUBLES, fp); cached = r; }
        double pb[3], ps[3], rh[3], re[3];
        eval_de441_comp(rec, ipt_b, 3, ss[2], jed - rec[0], pb, NULL);
        eval_de441_comp(rec, ipt_s, 3, ss[2], jed - rec[0], ps, NULL);
        for (int a = 0; a < 3; ++a) rh[a] = pb[a] - ps[a];
        for (int a = 0; a < 3; ++a)
            re[a] = ICRF_TO_J2000_ECLIP[a][0]*rh[0] + ICRF_TO_J2000_ECLIP[a][1]*rh[1] + ICRF_TO_J2000_ECLIP[a][2]*rh[2];
        double lon = atan2(re[1], re[0]);
        if (i > 0) { double dl = lon - prev; if (dl > M_PI) off -= TWO_PI; else if (dl < -M_PI) off += TWO_PI; }
        prev = lon;
        double cy = (lon + off) / TWO_PI;
        st += ty; st2 += ty * ty; sy += cy; sty += ty * cy;
    }
    return (ns * sty - st * sy) / (ns * st2 - st * st);
}

typedef struct {
    LibrPoissonTerm list[MAX_TERMS];
    int count;
    double arg_rate[5];
    double min_df;
} TermBasis;

/* Compute the approximate linear frequency (cycles/yr) of a Delaunay multi-index term. */
static double term_freq(const TermBasis *tb, const LibrPoissonTerm *t) {
    return (double)t->iD*tb->arg_rate[0] + (double)t->il*tb->arg_rate[1]
         + (double)t->ilp*tb->arg_rate[2] + (double)t->iF*tb->arg_rate[3]
         + (double)t->iW*tb->arg_rate[4] + t->extra_freq_cy_yr;
}

/* Add a candidate periodic term/frequency if within band limits and Rayleigh-separated from existing lines. */
static void add_term(TermBasis *tb, int iD, int il, int ilp, int iF, int iW, double ex, uint8_t deg) {
    int sign = 0;
    if (iD != 0) sign = (iD > 0) ? 1 : -1;
    else if (il != 0) sign = (il > 0) ? 1 : -1;
    else if (ilp != 0) sign = (ilp > 0) ? 1 : -1;
    else if (iF != 0) sign = (iF > 0) ? 1 : -1;
    else if (iW != 0) sign = (iW > 0) ? 1 : -1;
    else if (fabs(ex) > 1e-12) sign = (ex > 0.0) ? 1 : -1;
    else return;
    iD *= sign; il *= sign; ilp *= sign; iF *= sign; iW *= sign; ex *= (double)sign;

    LibrPoissonTerm cand = { (int8_t)iD, (int8_t)il, (int8_t)ilp, (int8_t)iF, (int8_t)iW, deg, 0u, ex };
    double f_c = fabs(term_freq(tb, &cand));
    if (f_c < 1.0 / 12000.0) return;

    for (int i = 0; i < tb->count; ++i) {
        double fi = fabs(term_freq(tb, &tb->list[i]));
        if (fabs(f_c - fi) < tb->min_df) {
            if (tb->list[i].iD == cand.iD && tb->list[i].il == cand.il &&
                tb->list[i].ilp == cand.ilp && tb->list[i].iF == cand.iF &&
                tb->list[i].iW == cand.iW && fabs(tb->list[i].extra_freq_cy_yr - cand.extra_freq_cy_yr) < 1e-10) {
                if (deg > tb->list[i].deg) tb->list[i].deg = deg;
            }
            return;
        }
    }
    if (tb->count >= MAX_TERMS) return;
    tb->list[tb->count++] = cand;
}

/* Assemble and solve the ridge-regularized multi-target normal equations (X^T X + alpha*I) C = X^T Y. */
static int fit_libr_cholesky(int n_samples, int stride,
                             const double *t_yr, const double *tau,
                             double *arg_vals[5], double *targets[3],
                             const TermBasis *tb, int poly_deg,
                             int *out_n_cols, double **out_coeffs) {
    int n_cols = poly_deg + 1;
    for (int i = 0; i < tb->count; ++i) n_cols += 2 * ((int)tb->list[i].deg + 1);
    int n_use = (n_samples + stride - 1) / stride;
    int *starts = (int *)malloc((size_t)(tb->count + 1) * sizeof(int));
    int cur = poly_deg + 1;
    for (int f = 0; f < tb->count; ++f) { starts[f] = cur; cur += 2 * ((int)tb->list[f].deg + 1); }

    double *ATA = (double *)calloc((size_t)n_cols * n_cols, sizeof(double));
    double *ATb = (double *)calloc(3u * n_cols, sizeof(double));
    double *coeffs = (double *)calloc(3u * n_cols, sizeof(double));
    const int CHUNK = 4096;
    double *col_blk = (double *)malloc((size_t)n_cols * CHUNK * sizeof(double));
    double *y_blk   = (double *)malloc(3u * CHUNK * sizeof(double));
    double *t_blk   = (double *)malloc(CHUNK * sizeof(double));
    double *u_blk   = (double *)malloc(CHUNK * sizeof(double));
    double *a_blk   = (double *)malloc(5u * CHUNK * sizeof(double));
    if (!ATA || !ATb || !coeffs || !col_blk || !y_blk || !t_blk || !u_blk || !a_blk) return -1;

    for (int off = 0; off < n_use; off += CHUNK) {
        int m_blk = n_use - off; if (m_blk > CHUNK) m_blk = CHUNK;
        for (int k = 0; k < m_blk; ++k) {
            int idx = (off + k) * stride;
            t_blk[k] = t_yr[idx]; u_blk[k] = tau[idx];
            for (int a = 0; a < 5; ++a) a_blk[(size_t)a * CHUNK + k] = arg_vals[a][idx];
            for (int e = 0; e < 3; ++e) y_blk[(size_t)e * CHUNK + k] = targets[e][idx];
        }
        for (int p = 0; p <= poly_deg; ++p) {
            double *dst = &col_blk[(size_t)p * CHUNK];
            if (p == 0) for (int k = 0; k < m_blk; ++k) dst[k] = 1.0;
            else { const double *pr = &col_blk[(size_t)(p-1) * CHUNK]; for (int k = 0; k < m_blk; ++k) dst[k] = pr[k] * u_blk[k]; }
        }
        int fi;
        #pragma omp parallel for schedule(static)
        for (fi = 0; fi < tb->count; ++fi) {
            const LibrPoissonTerm *trm = &tb->list[fi];
            double iD = trm->iD, il = trm->il, ilp = trm->ilp, iF = trm->iF, iW = trm->iW;
            double w_ex = TWO_PI * trm->extra_freq_cy_yr;
            int bc = starts[fi];
            double *c0 = &col_blk[(size_t)bc * CHUNK], *s0 = &col_blk[(size_t)(bc+1) * CHUNK];
            for (int k = 0; k < m_blk; ++k) {
                double ang = iD*a_blk[0*CHUNK+k] + il*a_blk[1*CHUNK+k] + ilp*a_blk[2*CHUNK+k]
                           + iF*a_blk[3*CHUNK+k] + iW*a_blk[4*CHUNK+k] + w_ex*t_blk[k];
                c0[k] = cos(ang); s0[k] = sin(ang);
            }
            for (uint8_t m = 1; m <= trm->deg; ++m) {
                const double *pc = &col_blk[(size_t)(bc+2*(m-1))*CHUNK], *ps = &col_blk[(size_t)(bc+2*(m-1)+1)*CHUNK];
                double *nc = &col_blk[(size_t)(bc+2*m)*CHUNK], *ns = &col_blk[(size_t)(bc+2*m+1)*CHUNK];
                for (int k = 0; k < m_blk; ++k) { nc[k] = pc[k] * u_blk[k]; ns[k] = ps[k] * u_blk[k]; }
            }
        }
        int ri;
        #pragma omp parallel for schedule(dynamic, 16)
        for (ri = 0; ri < n_cols; ++ri) {
            const double *vr = &col_blk[(size_t)ri * CHUNK];
            for (int e = 0; e < 3; ++e) {
                const double *ye = &y_blk[(size_t)e * CHUNK];
                double s = 0.0; for (int k = 0; k < m_blk; ++k) s += vr[k] * ye[k];
                ATb[(size_t)e * n_cols + ri] += s;
            }
            double *ar = &ATA[(size_t)ri * n_cols];
            int c = 0;
            for (; c + 3 <= ri; c += 4) {
                const double *v0 = &col_blk[(size_t)(c+0)*CHUNK], *v1 = &col_blk[(size_t)(c+1)*CHUNK];
                const double *v2 = &col_blk[(size_t)(c+2)*CHUNK], *v3 = &col_blk[(size_t)(c+3)*CHUNK];
                double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
                for (int k = 0; k < m_blk; ++k) {
                    double rv = vr[k]; s0 += rv*v0[k]; s1 += rv*v1[k]; s2 += rv*v2[k]; s3 += rv*v3[k];
                }
                ar[c+0] += s0; ar[c+1] += s1; ar[c+2] += s2; ar[c+3] += s3;
            }
            for (; c <= ri; ++c) {
                const double *vc = &col_blk[(size_t)c * CHUNK];
                double s = 0.0; for (int k = 0; k < m_blk; ++k) s += vr[k] * vc[k];
                ar[c] += s;
            }
        }
    }
    free(starts); free(col_blk); free(y_blk); free(t_blk); free(u_blk); free(a_blk);

    for (int r = poly_deg + 1; r < n_cols; ++r) ATA[(size_t)r * n_cols + r] += RIDGE_ALPHA;
    int rc = cholesky_factor(n_cols, ATA);
    if (rc == 0) {
        for (int e = 0; e < 3; ++e) cholesky_solve(n_cols, ATA, &ATb[(size_t)e*n_cols], &coeffs[(size_t)e*n_cols]);
    }
    free(ATA); free(ATb);
    if (rc != 0) { free(coeffs); return -1; }
    *out_n_cols = n_cols; *out_coeffs = coeffs;
    return 0;
}

typedef struct { double amp; double freq; } Peak;
/* qsort comparator ordering candidate spectral peaks by descending amplitude. */
static int cmp_peak(const void *a, const void *b) {
    double da = ((const Peak *)a)->amp, db = ((const Peak *)b)->amp;
    return (da < db) ? 1 : (da > db ? -1 : 0);
}

/* Compute least-squares sin/cos amplitude of a probe frequency against the current residual vector. */
static double eval_band_amp(int n_use, int step, int stride, const double *t_yr, const double *aW,
                            double *res[3], int use_W, double f_cy_yr) {
    double w = TWO_PI * f_cy_yr;
    int cnt = (n_use + step - 1) / step;
    double inv_n = 2.0 / (double)cnt;
    double c0=0, s0=0, c1=0, s1=0, c2=0, s2=0;
    for (int k = 0; k < n_use; k += step) {
        int idx = k * stride;
        double ang = w * t_yr[idx] + (use_W ? aW[idx] : 0.0);
        double ca = cos(ang), sa = sin(ang);
        c0 += res[0][k]*ca; s0 += res[0][k]*sa;
        c1 += res[1][k]*ca; s1 += res[1][k]*sa;
        c2 += res[2][k]*ca; s2 += res[2][k]*sa;
    }
    double a0 = hypot(c0, s0)*inv_n, a1 = hypot(c1, s1)*inv_n, a2 = hypot(c2, s2)*inv_n;
    return sqrt(a0*a0 + a1*a1 + a2*a2);
}

/* Continuous golden-section search refining a discrete spectral peak frequency to sub-bin precision. */
static double refine_peak_freq(int n_use, int stride, const double *t_yr, const double *aW,
                               double *res[3], int use_W, double f_init, double df) {
    double a = f_init - df, b = f_init + df;
    const double gr = 0.6180339887498949;
    double c = b - gr * (b - a), d = a + gr * (b - a);
    double fc = eval_band_amp(n_use, 1, stride, t_yr, aW, res, use_W, c);
    double fd = eval_band_amp(n_use, 1, stride, t_yr, aW, res, use_W, d);
    for (int it = 0; it < 18; ++it) {
        if (fc > fd) {
            b = d; d = c; fd = fc;
            c = b - gr * (b - a);
            fc = eval_band_amp(n_use, 1, stride, t_yr, aW, res, use_W, c);
        } else {
            a = c; c = d; fc = fd;
            d = a + gr * (b - a);
            fd = eval_band_amp(n_use, 1, stride, t_yr, aW, res, use_W, d);
        }
    }
    return 0.5 * (a + b);
}

/* Scan residual spectra for unmodeled slow/free-mode beats and append refined frequencies to the basis. */
static int hunt_peaks(int n_samples, int stride, const double *t_yr, const double *tau,
                      double *arg_vals[5], double *targets[3],
                      const TermBasis *tb_fit, int poly_deg, int n_cols, const double *coeffs,
                      double span_yr, TermBasis *tb_out) {
    int n_use = (n_samples + stride - 1) / stride;
    double *res[3];
    for (int e = 0; e < 3; ++e) res[e] = (double *)malloc((size_t)n_use * sizeof(double));
    int ki;
    #pragma omp parallel for schedule(static)
    for (ki = 0; ki < n_use; ++ki) {
        int i = ki * stride;
        double ty = t_yr[i], u = tau[i];
        double a0 = arg_vals[0][i], a1 = arg_vals[1][i], a2 = arg_vals[2][i], a3 = arg_vals[3][i], a4 = arg_vals[4][i];
        double v[3] = {0, 0, 0}, tp = 1.0;
        for (int p = 0; p <= poly_deg; ++p) {
            for (int e = 0; e < 3; ++e) v[e] += coeffs[(size_t)e * n_cols + p] * tp;
            tp *= u;
        }
        int col = poly_deg + 1;
        for (int f = 0; f < tb_fit->count; ++f) {
            const LibrPoissonTerm *trm = &tb_fit->list[f];
            double ang = trm->iD*a0 + trm->il*a1 + trm->ilp*a2 + trm->iF*a3 + trm->iW*a4 + TWO_PI*trm->extra_freq_cy_yr*ty;
            double c = cos(ang), s = sin(ang), mp = 1.0;
            for (uint8_t m = 0; m <= trm->deg; ++m) {
                double tc = mp*c, ts = mp*s;
                for (int e = 0; e < 3; ++e) {
                    const double *row = &coeffs[(size_t)e * n_cols + col];
                    v[e] += row[0]*tc + row[1]*ts;
                }
                col += 2; mp *= u;
            }
        }
        for (int e = 0; e < 3; ++e) res[e][ki] = (targets[e][i] - v[e]) * RAD_TO_ARCSEC;
    }

    double r0 = 0, r1 = 0, r2 = 0;
    for (int k = 0; k < n_use; ++k) { r0 += res[0][k]*res[0][k]; r1 += res[1][k]*res[1][k]; r2 += res[2][k]*res[2][k]; }
    printf("Pass 1 fit RMS: phi=%.3f\" theta=%.3f\" psi=%.3f\" (3D=%.3f\")\n",
           sqrt(r0/n_use), sqrt(r1/n_use), sqrt(r2/n_use), sqrt((r0+r1+r2)/n_use));

    int before = tb_out->count;
    double df = 1.0 / span_yr;

    /* BAND B (NONLINEAR W1(t) + 2*pi*df*t, df in [-1.0, +1.0] cy/yr):
     * Captures lunar Chandler free wobble (W1 +/- 0.0134 cy/yr) & polar modes phase-locked to W1(t)! */
    {
        /* Scan Band-B in [-0.40, +0.40] cy/yr with step=1 (NO 0.667 cy/yr sampling alias!) */
        int half_g = 12000; /* +/- 0.40 cy/yr */
        int n_grid = 2 * half_g + 1;
        double *amps = (double *)calloc((size_t)n_grid, sizeof(double));
        int gi;
        #pragma omp parallel for schedule(static)
        for (gi = 0; gi < n_grid; ++gi) {
            double f_off = (double)(gi - half_g) * df;
            amps[gi] = eval_band_amp(n_use, 1, stride, t_yr, arg_vals[4], res, 1, f_off);
        }
        Peak *pks = (Peak *)malloc((size_t)n_grid * sizeof(Peak));
        int np = 0;
        for (gi = 1; gi < n_grid - 1; ++gi) {
            if (amps[gi] >= amps[gi-1] && amps[gi] >= amps[gi+1] && amps[gi] >= 0.08) {
                pks[np].amp = amps[gi]; pks[np].freq = (double)(gi - half_g) * df; np++;
            }
        }
        free(amps);
        qsort(pks, (size_t)np, sizeof(Peak), cmp_peak);
        printf("Top Band-B (W1 + df) peaks (total %d local maxima >= 0.08\"):\n", np);
        int added = 0;
        for (int i = 0; i < np && added < 35; ++i) {
            double f_ref = refine_peak_freq(n_use, stride, t_yr, arg_vals[4], res, 1, pks[i].freq, df);
            double a_ref = eval_band_amp(n_use, 1, stride, t_yr, arg_vals[4], res, 1, f_ref);
            if (i < 12) {
                printf("  B#%2d: amp=%7.3f\"  W1 %+.7f cy/yr (|T_body|=%.3f yr)\n",
                       i+1, a_ref, f_ref, (fabs(f_ref) > 1e-6) ? 1.0/fabs(f_ref) : 0.0);
            }
            uint8_t deg = (a_ref >= 1.0) ? 5u : ((a_ref >= 0.25) ? 3u : 1u);
            int prev = tb_out->count;
            add_term(tb_out, 0, 0, 0, 0, 1, f_ref, deg);
            if (tb_out->count > prev) {
                added++;
                if (a_ref >= 0.40) {
                    add_term(tb_out, 0, 0, 0, -1, 2, f_ref, 3u); /* W1 + f_ref + Omega */
                    add_term(tb_out, 0, 0, 0,  1, 0, f_ref, 3u); /* W1 + f_ref - Omega */
                    add_term(tb_out, 0, 0, 0, -2, 3, f_ref, 2u); /* W1 + f_ref + 2*Omega */
                    add_term(tb_out, 0, 0, 0,  2,-1, f_ref, 2u); /* W1 + f_ref - 2*Omega */
                    add_term(tb_out, 0, 1, 0,  0, 1, f_ref, 1u); /* W1 + f_ref + l */
                    add_term(tb_out, 0,-1, 0,  0, 1, f_ref, 1u); /* W1 + f_ref - l */
                }
            }
        }
        free(pks);
    }

    /* BAND A (Linear slow & mid-band 0.0001 .. 0.50 cy/yr with step=1 -> ZERO sampling alias!):
     * Captures free longitude libration (~0.345 cy/yr, 2.89 yr), free pole precession, & planetary beats! */
    {
        int n_grid = 15000; /* k = 3 .. 15002 -> f = 0.0001 .. 0.500 cy/yr */
        double *amps = (double *)calloc((size_t)n_grid, sizeof(double));
        int gi;
        #pragma omp parallel for schedule(static)
        for (gi = 0; gi < n_grid; ++gi) {
            double f = (double)(gi + 3) * df;
            amps[gi] = eval_band_amp(n_use, 1, stride, t_yr, arg_vals[4], res, 0, f);
        }
        Peak *pks = (Peak *)malloc((size_t)n_grid * sizeof(Peak));
        int np = 0;
        for (gi = 1; gi < n_grid - 1; ++gi) {
            if (amps[gi] >= amps[gi-1] && amps[gi] >= amps[gi+1] && amps[gi] >= 0.06) {
                pks[np].amp = amps[gi]; pks[np].freq = (double)(gi + 3) * df; np++;
            }
        }
        free(amps);
        qsort(pks, (size_t)np, sizeof(Peak), cmp_peak);
        printf("Top Band-A (0.0001..1.0 cy/yr) peaks (total %d local maxima >= 0.06\"):\n", np);
        int added = 0;
        for (int i = 0; i < np && added < 55; ++i) {
            double f_ref = refine_peak_freq(n_use, stride, t_yr, arg_vals[4], res, 0, pks[i].freq, df);
            double a_ref = eval_band_amp(n_use, 1, stride, t_yr, arg_vals[4], res, 0, f_ref);
            if (i < 12) {
                printf("  A#%2d: amp=%7.3f\"  f=%.7f cy/yr (T=%.3f yr)\n", i+1, a_ref, f_ref, 1.0/f_ref);
            }
            uint8_t deg = (a_ref >= 1.0) ? 4u : ((a_ref >= 0.25) ? 2u : 1u);
            int prev = tb_out->count;
            add_term(tb_out, 0, 0, 0, 0, 0, f_ref, deg);
            if (tb_out->count > prev) {
                added++;
                if (a_ref >= 0.30) {
                    add_term(tb_out, 0, 0, 0, -1, 1,  f_ref, 1u);
                    add_term(tb_out, 0, 0, 0,  1,-1,  f_ref, 1u);
                    add_term(tb_out, 0, 1, 0,  0, 0,  f_ref, 0u);
                    add_term(tb_out, 0,-1, 0,  0, 0,  f_ref, 0u);
                }
            }
        }
        free(pks);
    }

    for (int e = 0; e < 3; ++e) free(res[e]);
    return tb_out->count - before;
}

/* Independent in-builder evaluator reconstructing states and exact analytical rates for verification. */
static void eval_libr_poisson(const LibrPoissonHeader *h, const double *arg_poly,
                              const LibrPoissonTerm *terms, const double *coeffs,
                              double jed, double val[3], double rate[3]) {
    double t_yr = (jed - h->t_mid) / JULIAN_YEAR;
    double inv_half = 1.0 / h->t_half_yr, tau = t_yr * inv_half, inv_sec = 1.0 / SEC_PER_JYR;
    int ap_stride = (int)h->arg_poly_deg + 1;
    double args[N_ARG_POLYS], dargs[N_ARG_POLYS];
    for (int a = 0; a < N_ARG_POLYS; ++a) {
        args[a] = eval_poly(&arg_poly[(size_t)a * ap_stride], (int)h->arg_poly_deg,
                            tau, inv_half, rate ? &dargs[a] : NULL);
    }
    uint32_t nc = h->n_cols;
    double v[3] = {0, 0, 0}, dv[3] = {0, 0, 0};
    double tp = 1.0, tp_prev = 0.0;
    for (uint32_t p = 0; p <= h->poly_deg; ++p) {
        double dp = (p > 0) ? ((double)p * tp_prev * inv_half) : 0.0;
        for (int e = 0; e < 3; ++e) {
            double cv = coeffs[(size_t)e * nc + p];
            v[e] += cv * tp; if (rate && p > 0) dv[e] += cv * dp;
        }
        tp_prev = tp; tp *= tau;
    }
    uint32_t col = h->poly_deg + 1;
    for (uint32_t i = 0; i < h->n_terms; ++i) {
        const LibrPoissonTerm *trm = &terms[i];
        double ang = trm->iD*args[0] + trm->il*args[1] + trm->ilp*args[2] + trm->iF*args[3] + trm->iW*args[4]
                   + TWO_PI * trm->extra_freq_cy_yr * t_yr;
        double c = cos(ang), s = sin(ang), dang = 0.0;
        if (rate) {
            dang = trm->iD*dargs[0] + trm->il*dargs[1] + trm->ilp*dargs[2] + trm->iF*dargs[3] + trm->iW*dargs[4]
                 + TWO_PI * trm->extra_freq_cy_yr;
        }
        double mp = 1.0, mp_prev = 0.0;
        for (uint32_t m = 0; m <= trm->deg; ++m) {
            double tc = mp * c, ts = mp * s;
            if (rate) {
                double dm = (m > 0) ? ((double)m * mp_prev * inv_half) : 0.0;
                double dtc = dm*c - dang*ts, dts = dm*s + dang*tc;
                for (int e = 0; e < 3; ++e) {
                    const double *row = &coeffs[(size_t)e * nc + col];
                    v[e] += row[0]*tc + row[1]*ts; dv[e] += row[0]*dtc + row[1]*dts;
                }
            } else {
                for (int e = 0; e < 3; ++e) {
                    const double *row = &coeffs[(size_t)e * nc + col];
                    v[e] += row[0]*tc + row[1]*ts;
                }
            }
            col += 2; mp_prev = mp; mp *= tau;
        }
    }
    val[0] = v[0]; val[1] = v[1]; val[2] = args[5] + v[2];
    if (rate) {
        rate[0] = dv[0] * inv_sec;
        rate[1] = dv[1] * inv_sec;
        rate[2] = (dargs[5] + dv[2]) * inv_sec;
    }
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *eph_path  = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path  = (argc > 2) ? argv[2] : "data/Poisson/libration_poisson.bin";
    const char *moon_path = (argc > 3) ? argv[3] : "data/Poisson/moon_poisson.bin";

    /* 1. Read exact DE441 degree-12 (D, l, l', F, W1) polynomials from moon_poisson.bin */
    double arg_poly[N_ARG_POLYS * (ARG_POLY_DEG + 1)];
    int ap_stride = ARG_POLY_DEG + 1;
    {
        FILE *mf = fopen(moon_path, "rb");
        if (!mf) { perror("open moon_poisson.bin"); return 1; }
        MoonPoisHdr mh;
        fread(&mh, sizeof(mh), 1, mf);
        if (mh.arg_poly_deg != ARG_POLY_DEG) { fprintf(stderr, "arg_poly_deg mismatch\n"); fclose(mf); return 1; }
        fread(arg_poly, sizeof(double), 5u * (size_t)ap_stride, mf);
        fclose(mf);
    }

    FILE *fp = fopen(eph_path, "rb");
    if (!fp) { perror("open DE441.eph"); return 1; }
    double ss[3]; int32_t ipt[12][3], lpt[3];
    seek64(fp, 2652, SEEK_SET); fread(ss, sizeof(double), 3, fp);
    seek64(fp, 2696, SEEK_SET); fread(ipt, sizeof(int32_t), 36, fp);
    seek64(fp, 2844, SEEK_SET); fread(lpt, sizeof(int32_t), 3, fp);

    double t_start = ss[0], t_end = ss[1], t_mid = 0.5*(t_start + t_end);
    double t_half_yr = 0.5*(t_end - t_start) / JULIAN_YEAR, span = t_end - t_start;
    int64_t n_recs = (int64_t)llround(span / ss[2]), max_rec = n_recs - 1;

    /* 2. Fit smooth degree-12 Chebyshev-orthogonal trend polynomial to unwrapped psi(t) */
    printf("Step 1: Extracting smooth degree-%d trend for unwrapped psi(t)...\n", ARG_POLY_DEG);
    int n_psi = 30000;
    double *ptau = (double *)malloc((size_t)n_psi * sizeof(double));
    double *pval = (double *)malloc((size_t)n_psi * sizeof(double));
    double rec[REC_DOUBLES]; int64_t cached = -1;
    for (int i = 0; i < n_psi; ++i) {
        double jed = t_start + ((double)i / (double)(n_psi - 1)) * span;
        int64_t r = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (r < 0) r = 0;
        if (r > max_rec) r = max_rec;
        if (r != cached) { seek64(fp, (2 + r) * REC_BYTES, SEEK_SET); fread(rec, sizeof(double), REC_DOUBLES, fp); cached = r; }
        double lv[3]; eval_de441_comp(rec, lpt, 3, ss[2], jed - rec[0], lv, NULL);
        ptau[i] = ((jed - t_mid) / JULIAN_YEAR) / t_half_yr;
        pval[i] = lv[2];
    }
    fit_poly_1d_cheb(n_psi, ptau, pval, ARG_POLY_DEG, &arg_poly[5 * ap_stride]);
    free(ptau); free(pval);

    /* Measure planetary frequencies for VGI and planetary beats */
    double f_V = measure_planet_freq(fp, ss, ipt[DE_VENUS_INDEX],   ipt[DE_SUN_INDEX], max_rec, 150001);
    double f_E = measure_planet_freq(fp, ss, ipt[DE_EMB_INDEX],     ipt[DE_SUN_INDEX], max_rec, 100001);
    double f_J = measure_planet_freq(fp, ss, ipt[DE_JUPITER_INDEX], ipt[DE_SUN_INDEX], max_rec, 15001);

    /* 3. Sample N_FIT_SAMPLES alias-free jittered libration states */
    printf("Step 2: Sampling %d alias-free jittered libration states...\n", N_FIT_SAMPLES);
    double *t_yr = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    double *tau  = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    double *arg_vals[5], *targets[3];
    for (int a = 0; a < 5; ++a) arg_vals[a] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int e = 0; e < 3; ++e) targets[e]  = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    uint64_t rng = 0x517CC1B727220A95ULL;
    cached = -1;
    for (int i = 0; i < N_FIT_SAMPLES; ++i) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        double u = (double)((rng >> 11) & 0x1FFFFFFFFFFFFFULL) * (1.0 / 9007199254740992.0);
        double jed = (i == 0) ? t_start : ((i == N_FIT_SAMPLES - 1) ? t_end :
                     t_start + (((double)i + u) / (double)N_FIT_SAMPLES) * span);
        t_yr[i] = (jed - t_mid) / JULIAN_YEAR;
        tau[i]  = t_yr[i] / t_half_yr;
        for (int a = 0; a < 5; ++a) arg_vals[a][i] = eval_poly(&arg_poly[a * ap_stride], ARG_POLY_DEG, tau[i], 1.0/t_half_yr, NULL);
        double psi_tr = eval_poly(&arg_poly[5 * ap_stride], ARG_POLY_DEG, tau[i], 1.0/t_half_yr, NULL);

        int64_t r = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (r < 0) r = 0;
        if (r > max_rec) r = max_rec;
        if (r != cached) { seek64(fp, (2 + r) * REC_BYTES, SEEK_SET); fread(rec, sizeof(double), REC_DOUBLES, fp); cached = r; }
        double lv[3]; eval_de441_comp(rec, lpt, 3, ss[2], jed - rec[0], lv, NULL);
        targets[0][i] = lv[0];
        targets[1][i] = lv[1];
        targets[2][i] = lv[2] - psi_tr;
    }

    /* 4. Build collinearity-free Cassini + Delaunay + planetary basis */
    TermBasis tb; tb.count = 0; tb.min_df = 1.0 / 32000.0;
    for (int a = 0; a < 5; ++a) {
        eval_poly(&arg_poly[a * ap_stride], ARG_POLY_DEG, 0.0, 1.0/t_half_yr, &tb.arg_rate[a]);
        tb.arg_rate[a] /= TWO_PI;
    }

    /* Primary Cassini / nodal harmonics (Omega = W1 - F, huge ~20,000" in phi & psi, ~7,200" in theta!)
     * Note: phi, theta are in FIXED ICRF equator, so Omega (sidereal!) is the exact primary frequency! */
    for (int k = 1; k <= 5; ++k) add_term(&tb, 0, 0, 0, -k, k, 0.0, (k <= 3) ? 6u : 4u); /* k * Omega */
    /* Cross terms of Omega with l, 2F, 2D, l' */
    for (int k = -3; k <= 3; ++k) {
        if (k == 0) continue;
        add_term(&tb, 0,  1, 0, -k, k, 0.0, 3u); /* l + k*Omega */
        add_term(&tb, 0, -1, 0, -k, k, 0.0, 3u); /* -l + k*Omega */
        add_term(&tb, 0,  0, 1, -k, k, 0.0, 3u); /* l' + k*Omega */
        add_term(&tb, 0,  0,-1, -k, k, 0.0, 3u); /* -l' + k*Omega */
        add_term(&tb, 2,  0, 0, -k, k, 0.0, 3u); /* 2D + k*Omega */
        add_term(&tb, 2, -1, 0, -k, k, 0.0, 3u); /* 2D-l + k*Omega */
        add_term(&tb, 0,  0, 0, 2-k, k, 0.0, 3u); /* 2F + k*Omega */
        add_term(&tb, 0,  0, 0, 1-k, k, 0.0, 3u); /* F + k*Omega */
        add_term(&tb, 2,  0, 0,-2-k, k, 0.0, 3u); /* 2D-2F + k*Omega */
        add_term(&tb, 2, -2, 0, -k, k, 0.0, 2u); /* 2D-2l + k*Omega */
        add_term(&tb, 0,  2, 0, -k, k, 0.0, 2u); /* 2l + k*Omega */
        add_term(&tb, 0,  2, 0,-2-k, k, 0.0, 3u); /* 2l-2F + k*Omega (3-yr perigee-node beat!) */
        add_term(&tb, 0,  1, 0,-1-k, k, 0.0, 2u); /* l-F + k*Omega */
        add_term(&tb, 0,  1, 0, 1-k, k, 0.0, 2u); /* l+F + k*Omega */
        add_term(&tb, 0, -1, 0,  -k, 2+k, 0.0, 3u); /* 2*W1 - l + k*Omega (~3.7"!) */
        add_term(&tb, 0,  1, 0,  -k, 2+k, 0.0, 2u); /* 2*W1 + l + k*Omega */
        add_term(&tb, 0,  0, 0,  -k, 1+k, 0.0, 3u); /* W1 + k*Omega */
        add_term(&tb, 0, -1, 0,  -k, 1+k, 0.0, 2u); /* W1 - l + k*Omega */
        add_term(&tb, 0,  1, 0,  -k, 1+k, 0.0, 2u); /* W1 + l + k*Omega */
        add_term(&tb, 0,  0, 1,  -k, 1+k, 0.0, 2u); /* W1 + l' + k*Omega */
        add_term(&tb, 0,  0,-1,  -k, 1+k, 0.0, 2u); /* W1 - l' + k*Omega */
        add_term(&tb, 2,  0, 0,  -k, 1+k, 0.0, 2u); /* W1 + 2D + k*Omega */
        add_term(&tb,-2,  0, 0,  -k, 1+k, 0.0, 2u); /* W1 - 2D + k*Omega */
        add_term(&tb, 2, -1, 0,  -k, 1+k, 0.0, 2u); /* W1 + 2D-l + k*Omega */
        add_term(&tb,-2,  1, 0,  -k, 1+k, 0.0, 2u); /* W1 - 2D+l + k*Omega */
    }
    add_term(&tb, 0, -1, 0, 0, 2, 0.0, 4u); /* 2*W1 - l (13.4815 cy/yr, ~3.7"!) */
    add_term(&tb, 0,  1, 0, 0, 2, 0.0, 2u); /* 2*W1 + l */
    add_term(&tb, 0, -2, 0, 0, 3, 0.0, 2u); /* 3*W1 - 2l */
    add_term(&tb, 0,  0, 0, 0, 2, 0.0, 3u); /* 2*W1 */
    add_term(&tb, 0,  0, 0, 0, 1, 0.0, 3u); /* W1 */
    /* Earth J2 lunisolar precession sidebands on Omega */
    double f_prec = 50.28796 / 1296000.0;
    add_term(&tb, 0, 0, 0, -1, 1,  f_prec, 3u);
    add_term(&tb, 0, 0, 0, -2, 2, 2.0*f_prec, 2u);
    add_term(&tb, 0, 0, 0,  0, 1,  f_prec, 2u);

    /* Main-Problem Delaunay grid (D, l, l', F) up to order 6 (incl. physical libration in longitude & node!) */
    add_term(&tb, 0,  1,  0,  0, 0, 0.0, 5u); /* l (91" in psi) */
    add_term(&tb, 0,  0,  1,  0, 0, 0.0, 5u); /* l' (91" in psi, e'(t)!) */
    add_term(&tb, 2, -2,  0,  0, 0, 0.0, 4u); /* 2D-2l */
    add_term(&tb, 0,  2,  0, -2, 0, 0.0, 4u); /* 2l-2F (3-yr resonance!) */
    add_term(&tb, 2, -1,  0,  0, 0, 0.0, 4u); /* 2D-l */
    add_term(&tb, 2,  0,  0,  0, 0, 0.0, 4u); /* 2D */
    add_term(&tb, 0,  0,  0,  2, 0, 0.0, 4u); /* 2F */
    add_term(&tb, 0,  0,  0,  1, 0, 0.0, 4u); /* F */
    add_term(&tb, 2,  0,  0, -2, 0, 0.0, 4u); /* 2D-2F */
    for (int iD = -4; iD <= 4; ++iD) {
        for (int il = -4; il <= 4; ++il) {
            for (int ilp = -2; ilp <= 2; ++ilp) {
                for (int iF = -4; iF <= 4; ++iF) {
                    int ord = abs(iD) + abs(il) + abs(ilp) + abs(iF);
                    if (ord == 0 || ord > 6) continue;
                    if (ord >= 5 && (abs(ilp) > 1 || abs(iF) > 2)) continue;
                    uint8_t deg = (ord <= 2) ? 3u : ((ord <= 4) ? 1u : 0u);
                    if (abs(ilp) >= 1 && ord <= 4 && deg < 2u) deg = 2u;
                    add_term(&tb, iD, il, ilp, iF, 0, 0.0, deg);
                }
            }
        }
    }

    /* Venus Great Inequality & key Venus/Jupiter planetary resonances in lunar librations */
    double f_VGI = 18.0 * f_V - 16.0 * f_E;
    add_term(&tb, 0, -1, 0, 0, 0, f_VGI, 5u);
    add_term(&tb, 0,  0, 0, 0, 0, f_VGI, 2u);
    add_term(&tb, 0,  2, 0, 0, 0,-f_VGI, 2u);
    add_term(&tb, 0, -1, 0,-1, 1, f_VGI, 2u);
    add_term(&tb, 0, -1, 0, 1,-1, f_VGI, 2u);
    add_term(&tb, 0,  0, 0, 0, 0, 2.0*f_V - 3.0*f_E, 2u);
    add_term(&tb, 0,  0, 0, 0, 0, 8.0*f_V - 13.0*f_E, 2u);
    add_term(&tb, 0,  0, 0, 0, 0, f_V - f_E, 1u);
    add_term(&tb, 0,  0, 0, 0, 0, 2.0*(f_V - f_E), 1u);
    add_term(&tb, 0,  0, 0, 0, 0, f_J, 1u);
    add_term(&tb, 0,  0, 0, 0, 0, 2.0*f_J, 1u);
    add_term(&tb, 0,  0, 0, 0, 0, f_E - f_J, 1u);
    add_term(&tb, 0,  0, 0, 0, 0, 2.0*(f_E - f_J), 1u);

    /* Note: let the two-band nonlinear peak hunter find exact DE441 free libration frequencies! */

    int n_cols = 0; double *coeffs = NULL;
    int est_cols = SEC_POLY_DEG + 1;
    for (int i = 0; i < tb.count; ++i) est_cols += 2 * ((int)tb.list[i].deg + 1);
    printf("Pass 1: %d candidate terms (%d cols, M=%d)...\n", tb.count, est_cols, N_FIT_SAMPLES / 4);
    if (fit_libr_cholesky(N_FIT_SAMPLES, 4, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG, &n_cols, &coeffs) != 0) {
        fprintf(stderr, "Pass 1 failed\n"); return 1;
    }

    /* Prune Pass 1 */
    TermBasis pruned = tb; pruned.count = 0;
    {
        int col = SEC_POLY_DEG + 1;
        for (int f = 0; f < tb.count; ++f) {
            int best_d = -1;
            for (uint8_t m = 0; m <= tb.list[f].deg; ++m) {
                double a0 = hypot(coeffs[0*n_cols+col], coeffs[0*n_cols+col+1]) * RAD_TO_ARCSEC;
                double a1 = hypot(coeffs[1*n_cols+col], coeffs[1*n_cols+col+1]) * RAD_TO_ARCSEC;
                double a2 = hypot(coeffs[2*n_cols+col], coeffs[2*n_cols+col+1]) * RAD_TO_ARCSEC;
                if (sqrt(a0*a0 + a1*a1 + a2*a2) >= PRUNE_THRESH_AS) best_d = (int)m;
                col += 2;
            }
            if (best_d >= 0) { pruned.list[pruned.count] = tb.list[f]; pruned.list[pruned.count].deg = (uint8_t)best_d; pruned.count++; }
        }
    }

    /* Hunt residual peaks (free librations + slow planetary/secular beats!) */
    int added = hunt_peaks(N_FIT_SAMPLES, 4, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG, n_cols, coeffs, 2.0*t_half_yr, &pruned);
    printf("Peak hunter added %d new terms (total %d).\n", added, pruned.count);
    free(coeffs); coeffs = NULL;
    tb = pruned;

    printf("Pass 2: %d terms (M=%d)...\n", tb.count, N_FIT_SAMPLES / 2);
    if (fit_libr_cholesky(N_FIT_SAMPLES, 2, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG, &n_cols, &coeffs) != 0) {
        fprintf(stderr, "Pass 2 failed\n"); return 1;
    }

    /* Final prune after Pass 2 (now that the 23" wobble/libration noise floor is gone!) */
    TermBasis final_tb = tb; final_tb.count = 0;
    {
        int col = SEC_POLY_DEG + 1;
        for (int f = 0; f < tb.count; ++f) {
            int best_d = -1;
            for (uint8_t m = 0; m <= tb.list[f].deg; ++m) {
                double a0 = hypot(coeffs[0*n_cols+col], coeffs[0*n_cols+col+1]) * RAD_TO_ARCSEC;
                double a1 = hypot(coeffs[1*n_cols+col], coeffs[1*n_cols+col+1]) * RAD_TO_ARCSEC;
                double a2 = hypot(coeffs[2*n_cols+col], coeffs[2*n_cols+col+1]) * RAD_TO_ARCSEC;
                if (sqrt(a0*a0 + a1*a1 + a2*a2) >= PRUNE_THRESH_AS) best_d = (int)m;
                col += 2;
            }
            if (best_d >= 0) {
                final_tb.list[final_tb.count] = tb.list[f];
                final_tb.list[final_tb.count].deg = (uint8_t)best_d;
                final_tb.count++;
            }
        }
    }
    free(coeffs); coeffs = NULL;
    tb = final_tb;

    printf("Pass 3 (final clean refit >= %.3f\"): %d terms (M=%d)...\n",
           PRUNE_THRESH_AS, tb.count, N_FIT_SAMPLES);
    if (fit_libr_cholesky(N_FIT_SAMPLES, 1, t_yr, tau, arg_vals, targets, &tb, SEC_POLY_DEG, &n_cols, &coeffs) != 0) {
        fprintf(stderr, "Pass 3 failed\n"); return 1;
    }
    printf("Pass 3 solved: %d terms -> %d cols\n", tb.count, n_cols);

    LibrPoissonHeader hdr; memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "LIBRPOIS", 8);
    hdr.version = 1u; hdr.arg_poly_deg = ARG_POLY_DEG; hdr.poly_deg = SEC_POLY_DEG;
    hdr.n_terms = (uint32_t)tb.count; hdr.n_cols = (uint32_t)n_cols;
    hdr.t_start = t_start; hdr.t_end = t_end; hdr.t_mid = t_mid; hdr.t_half_yr = t_half_yr;

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("open out"); return 1; }
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(arg_poly, sizeof(double), (size_t)N_ARG_POLYS * (size_t)ap_stride, out);
    fwrite(tb.list, sizeof(LibrPoissonTerm), (size_t)tb.count, out);
    fwrite(coeffs, sizeof(double), 3u * (size_t)n_cols, out);
    fclose(out);

    size_t total_b = sizeof(hdr) + (size_t)N_ARG_POLYS*ap_stride*sizeof(double)
                   + (size_t)tb.count*sizeof(LibrPoissonTerm) + 3u*(size_t)n_cols*sizeof(double);
    printf("\nWrote %s (%zu bytes, %.2f KB)\n", out_path, total_b, (double)total_b / 1024.0);

    /* Direct 50,000-epoch verification vs DE441.eph */
    double s0=0, s1=0, s2=0, st2=0, max_e=0, worst_jed=t_start, sr2=0, max_r=0;
    double dec2[10] = {0}; int decn[10] = {0};
    cached = -1;
    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed = (i == 0) ? t_start : ((i == VERIFY_EPOCHS - 1) ? t_end :
                     t_start + (((double)i + 0.3719) / (double)VERIFY_EPOCHS) * span);
        int64_t r = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (r < 0) r = 0;
        if (r > max_rec) r = max_rec;
        if (r != cached) { seek64(fp, (2 + r) * REC_BYTES, SEEK_SET); fread(rec, sizeof(double), REC_DOUBLES, fp); cached = r; }
        double rv[3], rr[3], fv[3], fr[3];
        eval_de441_comp(rec, lpt, 3, ss[2], jed - rec[0], rv, rr);
        eval_libr_poisson(&hdr, arg_poly, tb.list, coeffs, jed, fv, fr);
        double e0 = (fv[0]-rv[0])*RAD_TO_ARCSEC, e1 = (fv[1]-rv[1])*RAD_TO_ARCSEC, e2 = (fv[2]-rv[2])*RAD_TO_ARCSEC;
        double e = sqrt(e0*e0 + e1*e1 + e2*e2);
        double dr = sqrt((fr[0]-rr[0])*(fr[0]-rr[0]) + (fr[1]-rr[1])*(fr[1]-rr[1]) + (fr[2]-rr[2])*(fr[2]-rr[2])) * RAD_TO_ARCSEC;
        s0 += e0*e0; s1 += e1*e1; s2 += e2*e2; st2 += e*e; sr2 += dr*dr;
        if (e > max_e) { max_e = e; worst_jed = jed; }
        if (dr > max_r) max_r = dr;
        int b = (int)((jed - t_start) / span * 10.0); if (b >= 10) b = 9;
        dec2[b] += e*e; decn[b]++;
    }
    printf("50,000-epoch verification vs DE441.eph:\n");
    printf("  Combined Euler Error : RMS = %.4f\" | Max = %.4f\" (at JED %.2f)\n",
           sqrt(st2/VERIFY_EPOCHS), max_e, worst_jed);
    printf("  Per-angle RMS        : phi=%.4f\"  theta=%.4f\"  psi=%.4f\"\n",
           sqrt(s0/VERIFY_EPOCHS), sqrt(s1/VERIFY_EPOCHS), sqrt(s2/VERIFY_EPOCHS));
    printf("  Combined Rate Error  : RMS = %.3e \"/s | Max = %.3e \"/s\n",
           sqrt(sr2/VERIFY_EPOCHS), max_r);
    printf("  RMS by time decile   :");
    for (int b = 0; b < 10; ++b) printf(" %d:%.2f\"", b, sqrt(dec2[b]/decn[b]));
    printf("\n");

    free(t_yr); free(tau); free(coeffs);
    for (int a = 0; a < 5; ++a) free(arg_vals[a]);
    for (int e = 0; e < 3; ++e) free(targets[e]);
    fclose(fp);
    return 0;
}
