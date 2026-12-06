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
 * build_nutation_poisson.c
 * ========================
 * Standalone C17 builder that fits DE441.eph ipt[11] (Earth Nutations:
 * dpsi, deps in rad) across the full 30,000-year span using an analytical
 * Delaunay Poisson series ("NUT_POIS", 64-byte header + 5 degree-3 IAU 1980
 * fundamental argument polynomials l, l', F, D, Omega in normalized tau).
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
#define DE_NUT_INDEX    11
#define SEC_PER_DAY     86400.0
#define JULIAN_YEAR     365.25
#define SEC_PER_JYR     (JULIAN_YEAR * SEC_PER_DAY)
#define TWO_PI          (2.0 * M_PI)
#define RAD_TO_ARCSEC   206264.806247096355
#define ARCSEC_TO_RAD   (M_PI / (180.0 * 3600.0))

#define ARG_POLY_DEG    3      /* Exact cubic IAU 1980 Delaunay arguments */
#define N_ARG_POLYS     5      /* 0:l, 1:l', 2:F, 3:D, 4:Omega */
#define SEC_POLY_DEG    4
#define N_FIT_SAMPLES   80000
#define VERIFY_EPOCHS   50000
#define RIDGE_ALPHA     1e-10
#define PRUNE_THRESH_AS 0.00030 /* 0.30 mas -> ultra-compact ~5-8 KB! */
#define MAX_TERMS       1600

typedef struct {
    char     magic[8];      /* "NUT_POIS" */
    uint32_t version;       /* 1 */
    uint32_t arg_poly_deg;  /* 3 */
    uint32_t poly_deg;      /* Secular polynomial degree (4) */
    uint32_t n_terms;
    uint32_t n_cols;
    uint32_t reserved;      /* 0 */
    double   t_start;
    double   t_end;
    double   t_mid;
    double   t_half_yr;
} NutPoissonHeader;

typedef struct {
    int8_t   il;
    int8_t   ilp;
    int8_t   iF;
    int8_t   iD;
    int8_t   iOm;
    uint8_t  deg;
    uint16_t reserved;
} NutPoissonTerm;

_Static_assert(sizeof(NutPoissonHeader) == 64, "NutPoissonHeader must be 64 bytes");
_Static_assert(sizeof(NutPoissonTerm) == 8, "NutPoissonTerm must be 8 bytes");

typedef struct {
    FILE   *fp;
    double  ss[3];
    int32_t ipt[3];
    int64_t max_rec;
    int64_t cached;
    double  rec[REC_DOUBLES];
} De441Nut;

/* Fetch the cached 32-day DE441 record and evaluate the target via Chebyshev recurrence. */
static int de441_nut_eval(De441Nut *d, double jed, double val[2], double rate[2]) {
    int64_t r = (int64_t)floor((jed - d->ss[0]) / d->ss[2]);
    if (r < 0) r = 0;
    if (r > d->max_rec) r = d->max_rec;
    if (r != d->cached) {
        if (seek64(d->fp, (2 + r) * REC_BYTES, SEEK_SET) != 0 ||
            fread(d->rec, sizeof(double), REC_DOUBLES, d->fp) != REC_DOUBLES) return -1;
        d->cached = r;
    }
    int offset = d->ipt[0] - 1, ncoeff = d->ipt[1], nsub = d->ipt[2];
    double dt = jed - d->rec[0], sub_len = d->ss[2] / (double)nsub;
    int sub_idx = (int)floor(dt / sub_len);
    if (sub_idx < 0) sub_idx = 0;
    if (sub_idx >= nsub) sub_idx = nsub - 1;
    double x = (2.0 * (dt - sub_idx * sub_len) / sub_len) - 1.0;
    if (x < -1.0) x = -1.0;
    if (x > 1.0) x = 1.0;
    double vscale = 2.0 / (sub_len * SEC_PER_DAY), two_x = 2.0 * x;
    int base = offset + sub_idx * 2 * ncoeff;
    for (int a = 0; a < 2; ++a) {
        const double *c = &d->rec[base + a * ncoeff];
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
    return 0;
}

/* In-place dense lower-triangular Cholesky factorization (A = L * L^T) of the normal matrix. */
static int cholesky_factor(int n, double *A) {
    for (int j = 0; j < n; ++j) {
        double sum = A[(size_t)j * n + j];
        for (int k = 0; k < j; ++k) { double v = A[(size_t)j * n + k]; sum -= v * v; }
        if (sum <= 0.0) return -1;
        double diag = sqrt(sum), inv_d = 1.0 / diag;
        A[(size_t)j * n + j] = diag;
        for (int i = j + 1; i < n; ++i) {
            double s = A[(size_t)i * n + j];
            for (int k = 0; k < j; ++k) s -= A[(size_t)i * n + k] * A[(size_t)j * n + k];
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

/* Convert cubic polynomial in T = (jed - 2451545.0)/36525.0 (arcsec)
 * to exact cubic polynomial in tau = (jed - t_mid)/(365.25*t_half_yr) (radians). */
static void convert_T_poly_to_tau(const double cT_as[4], double t_mid, double t_half_yr, double out_rad[4]) {
    /* T = a + b * tau, where a = (t_mid - 2451545.0)/36525.0, b = t_half_yr / 100.0 */
    double a = (t_mid - 2451545.0) / 36525.0;
    double b = t_half_yr / 100.0;
    double c0 = cT_as[0], c1 = cT_as[1], c2 = cT_as[2], c3 = cT_as[3];
    out_rad[0] = (c0 + c1*a + c2*a*a + c3*a*a*a) * ARCSEC_TO_RAD;
    out_rad[1] = (c1*b + 2.0*c2*a*b + 3.0*c3*a*a*b) * ARCSEC_TO_RAD;
    out_rad[2] = (c2*b*b + 3.0*c3*a*b*b) * ARCSEC_TO_RAD;
    out_rad[3] = (c3*b*b*b) * ARCSEC_TO_RAD;
}

/* Evaluate a secular polynomial in tau and optional analytical derivative d/dt_yr. */
static double eval_poly3(const double c[4], double tau, double inv_half, double *deriv_yr) {
    double v = c[0] + tau * (c[1] + tau * (c[2] + tau * c[3]));
    if (deriv_yr) *deriv_yr = (c[1] + tau * (2.0 * c[2] + 3.0 * c[3] * tau)) * inv_half;
    return v;
}

/* Add a candidate periodic term/frequency if within band limits and Rayleigh-separated from existing lines. */
static void add_nut_term(NutPoissonTerm *list, int *count, const double rates[5],
                         int il, int ilp, int iF, int iD, int iOm, uint8_t deg) {
    int sign = 0;
    if (il != 0) sign = (il > 0) ? 1 : -1;
    else if (ilp != 0) sign = (ilp > 0) ? 1 : -1;
    else if (iF != 0) sign = (iF > 0) ? 1 : -1;
    else if (iD != 0) sign = (iD > 0) ? 1 : -1;
    else if (iOm != 0) sign = (iOm > 0) ? 1 : -1;
    else return;
    il *= sign; ilp *= sign; iF *= sign; iD *= sign; iOm *= sign;

    double f = fabs(il*rates[0] + ilp*rates[1] + iF*rates[2] + iD*rates[3] + iOm*rates[4]);
    if (f < 1.0 / 12000.0) return;

    for (int i = 0; i < *count; ++i) {
        if (list[i].il == il && list[i].ilp == ilp && list[i].iF == iF &&
            list[i].iD == iD && list[i].iOm == iOm) {
            if (deg > list[i].deg) list[i].deg = deg;
            return;
        }
        double fi = fabs(list[i].il*rates[0] + list[i].ilp*rates[1] + list[i].iF*rates[2] +
                         list[i].iD*rates[3] + list[i].iOm*rates[4]);
        if (fabs(f - fi) < 1.0 / 25000.0) return;
    }
    if (*count >= MAX_TERMS) return;
    list[*count].il = (int8_t)il; list[*count].ilp = (int8_t)ilp;
    list[*count].iF = (int8_t)iF; list[*count].iD  = (int8_t)iD;
    list[*count].iOm = (int8_t)iOm; list[*count].deg = deg; list[*count].reserved = 0u;
    (*count)++;
}

/* Assemble and solve the ridge-regularized multi-target normal equations (X^T X + alpha*I) C = X^T Y. */
static int fit_nut(int n_samples, const double *tau, double *arg_vals[5], double *targets[2],
                   const NutPoissonTerm *terms, int n_terms, int poly_deg,
                   int *out_n_cols, double **out_coeffs) {
    int n_cols = poly_deg + 1;
    for (int i = 0; i < n_terms; ++i) n_cols += 2 * ((int)terms[i].deg + 1);

    double *col_data = (double *)malloc((size_t)n_cols * (size_t)n_samples * sizeof(double));
    double *ATA = (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
    double *ATb = (double *)calloc(2u * (size_t)n_cols, sizeof(double));
    double *coeffs = (double *)calloc(2u * (size_t)n_cols, sizeof(double));
    if (!col_data || !ATA || !ATb || !coeffs) return -1;

    for (int p = 0; p <= poly_deg; ++p) {
        double *dst = &col_data[(size_t)p * n_samples];
        if (p == 0) for (int i = 0; i < n_samples; ++i) dst[i] = 1.0;
        else { const double *pr = &col_data[(size_t)(p-1) * n_samples]; for (int i = 0; i < n_samples; ++i) dst[i] = pr[i] * tau[i]; }
    }
    int *starts = (int *)malloc((size_t)n_terms * sizeof(int));
    int cur = poly_deg + 1;
    for (int f = 0; f < n_terms; ++f) { starts[f] = cur; cur += 2 * ((int)terms[f].deg + 1); }

    int fi;
    #pragma omp parallel for schedule(static)
    for (fi = 0; fi < n_terms; ++fi) {
        const NutPoissonTerm *t = &terms[fi];
        int bc = starts[fi];
        double *c0 = &col_data[(size_t)bc * n_samples];
        double *s0 = &col_data[(size_t)(bc + 1) * n_samples];
        for (int i = 0; i < n_samples; ++i) {
            double ang = t->il*arg_vals[0][i] + t->ilp*arg_vals[1][i] + t->iF*arg_vals[2][i]
                       + t->iD*arg_vals[3][i] + t->iOm*arg_vals[4][i];
            c0[i] = cos(ang); s0[i] = sin(ang);
        }
        for (uint8_t m = 1; m <= t->deg; ++m) {
            const double *pc = &col_data[(size_t)(bc + 2*(m-1)) * n_samples];
            const double *ps = &col_data[(size_t)(bc + 2*(m-1) + 1) * n_samples];
            double *nc = &col_data[(size_t)(bc + 2*m) * n_samples];
            double *ns = &col_data[(size_t)(bc + 2*m + 1) * n_samples];
            for (int i = 0; i < n_samples; ++i) { nc[i] = pc[i] * tau[i]; ns[i] = ps[i] * tau[i]; }
        }
    }
    free(starts);

    int ri;
    #pragma omp parallel for schedule(dynamic, 8)
    for (ri = 0; ri < n_cols; ++ri) {
        const double *vr = &col_data[(size_t)ri * n_samples];
        for (int e = 0; e < 2; ++e) {
            double s = 0.0; const double *ye = targets[e];
            for (int i = 0; i < n_samples; ++i) s += vr[i] * ye[i];
            ATb[(size_t)e * n_cols + ri] = s;
        }
        double *ar = &ATA[(size_t)ri * n_cols];
        for (int c = 0; c <= ri; ++c) {
            const double *vc = &col_data[(size_t)c * n_samples];
            double s = 0.0;
            for (int i = 0; i < n_samples; ++i) s += vr[i] * vc[i];
            ar[c] = s;
        }
    }
    free(col_data);
    for (int r = poly_deg + 1; r < n_cols; ++r) ATA[(size_t)r * n_cols + r] += RIDGE_ALPHA;
    int rc = cholesky_factor(n_cols, ATA);
    if (rc == 0) {
        for (int e = 0; e < 2; ++e) cholesky_solve(n_cols, ATA, &ATb[(size_t)e*n_cols], &coeffs[(size_t)e*n_cols]);
    }
    free(ATA); free(ATb);
    if (rc != 0) { free(coeffs); return -1; }
    *out_n_cols = n_cols; *out_coeffs = coeffs;
    return 0;
}

/* Independent in-builder evaluator reconstructing states and exact analytical rates for verification. */
static void eval_nut_poisson(const NutPoissonHeader *h, const double *arg_poly,
                             const NutPoissonTerm *terms, const double *coeffs,
                             double jed, double val[2], double rate[2]) {
    double t_yr = (jed - h->t_mid) / JULIAN_YEAR;
    double inv_half = 1.0 / h->t_half_yr, tau = t_yr * inv_half;
    double inv_sec = 1.0 / SEC_PER_JYR;
    double args[5], dargs[5];
    for (int a = 0; a < 5; ++a) args[a] = eval_poly3(&arg_poly[a * 4], tau, inv_half, rate ? &dargs[a] : NULL);

    uint32_t nc = h->n_cols;
    val[0] = val[1] = 0.0;
    double dr[2] = { 0.0, 0.0 };
    double tp = 1.0, tp_prev = 0.0;
    for (uint32_t p = 0; p <= h->poly_deg; ++p) {
        double dp = (p > 0) ? ((double)p * tp_prev * inv_half) : 0.0;
        for (int e = 0; e < 2; ++e) {
            double cv = coeffs[(size_t)e * nc + p];
            val[e] += cv * tp;
            if (rate && p > 0) dr[e] += cv * dp;
        }
        tp_prev = tp; tp *= tau;
    }
    uint32_t col = h->poly_deg + 1;
    for (uint32_t i = 0; i < h->n_terms; ++i) {
        const NutPoissonTerm *t = &terms[i];
        double ang = t->il*args[0] + t->ilp*args[1] + t->iF*args[2] + t->iD*args[3] + t->iOm*args[4];
        double c = cos(ang), s = sin(ang), dang = 0.0;
        if (rate) dang = t->il*dargs[0] + t->ilp*dargs[1] + t->iF*dargs[2] + t->iD*dargs[3] + t->iOm*dargs[4];
        double mp = 1.0, mp_prev = 0.0;
        for (uint32_t m = 0; m <= t->deg; ++m) {
            double tc = mp * c, ts = mp * s;
            if (rate) {
                double dm = (m > 0) ? ((double)m * mp_prev * inv_half) : 0.0;
                double dtc = dm * c - dang * ts, dts = dm * s + dang * tc;
                for (int e = 0; e < 2; ++e) {
                    const double *row = &coeffs[(size_t)e * nc + col];
                    val[e] += row[0]*tc + row[1]*ts;
                    dr[e]  += row[0]*dtc + row[1]*dts;
                }
            } else {
                for (int e = 0; e < 2; ++e) {
                    const double *row = &coeffs[(size_t)e * nc + col];
                    val[e] += row[0]*tc + row[1]*ts;
                }
            }
            col += 2; mp_prev = mp; mp *= tau;
        }
    }
    if (rate) { rate[0] = dr[0] * inv_sec; rate[1] = dr[1] * inv_sec; }
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/nutation_poisson.bin";

    De441Nut d; memset(&d, 0, sizeof(d)); d.cached = -1;
    d.fp = fopen(eph_path, "rb");
    if (!d.fp) { perror("open"); return 1; }
    int32_t ipt_all[12][3];
    seek64(d.fp, 2652, SEEK_SET); fread(d.ss, sizeof(double), 3, d.fp);
    seek64(d.fp, 20, SEEK_CUR);   fread(ipt_all, sizeof(int32_t), 36, d.fp);
    memcpy(d.ipt, ipt_all[DE_NUT_INDEX], 12);
    d.max_rec = (int64_t)llround((d.ss[1] - d.ss[0]) / d.ss[2]) - 1;

    double t_start = d.ss[0], t_end = d.ss[1], t_mid = 0.5*(t_start + t_end);
    double t_half_yr = 0.5*(t_end - t_start) / JULIAN_YEAR, span = t_end - t_start;

    /* Exact IAU 1980 fundamental arguments (Seidelmann 1982, arcsec in T Julian centuries from J2000.0) */
    const double iau80_T[5][4] = {
        {  485866.733,  1717915922.633,  31.310,  0.064 }, /* l  */
        { 1287099.804,   129596581.224,  -0.577, -0.012 }, /* l' */
        {  335778.877,  1739527263.137, -13.257,  0.011 }, /* F  */
        { 1072261.307,  1602961601.328,  -6.891,  0.019 }, /* D  */
        {  450160.280,    -6962890.539,   7.455,  0.008 }  /* Om */
    };
    double arg_poly[N_ARG_POLYS * 4];
    double rates[5];
    for (int a = 0; a < 5; ++a) {
        convert_T_poly_to_tau(iau80_T[a], t_mid, t_half_yr, &arg_poly[a * 4]);
        eval_poly3(&arg_poly[a * 4], 0.0, 1.0 / t_half_yr, &rates[a]);
        rates[a] /= TWO_PI;
    }

    /* Sample N_FIT_SAMPLES alias-free jittered epochs across full 30,000 yr */
    double *tau = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    double *arg_vals[5], *targets[2];
    for (int a = 0; a < 5; ++a) arg_vals[a] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int e = 0; e < 2; ++e) targets[e] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    uint64_t rng = 0x123456789ABCDEFULL;
    for (int i = 0; i < N_FIT_SAMPLES; ++i) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        double u = (double)((rng >> 11) & 0x1FFFFFFFFFFFFFULL) * (1.0 / 9007199254740992.0);
        double jed = (i == 0) ? t_start : ((i == N_FIT_SAMPLES - 1) ? t_end :
                     t_start + (((double)i + u) / (double)N_FIT_SAMPLES) * span);
        tau[i] = ((jed - t_mid) / JULIAN_YEAR) / t_half_yr;
        for (int a = 0; a < 5; ++a) arg_vals[a][i] = eval_poly3(&arg_poly[a * 4], tau[i], 1.0 / t_half_yr, NULL);
        double nv[2];
        de441_nut_eval(&d, jed, nv, NULL);
        targets[0][i] = nv[0]; targets[1][i] = nv[1];
    }

    /* Build complete IAU 1980 Delaunay candidate grid (ordered by total order so
     * all iOm=0,1,2 primary terms come first, including 2F-2D+2Om, 2F+2Om, 2Om!) */
    NutPoissonTerm terms[MAX_TERMS];
    int n_terms = 0;
    for (int target_ord = 1; target_ord <= 8; ++target_ord) {
        for (int iOm = 0; iOm <= 2; ++iOm) {
            for (int iF = -2; iF <= 4; iF += 2) {
                for (int iD = -4; iD <= 4; ++iD) {
                    if ((abs(iD) % 2 != 0) && (abs(iD) > 1 || iF < 0 || iF > 2)) continue;
                    for (int il = -3; il <= 3; ++il) {
                        for (int ilp = -2; ilp <= 2; ++ilp) {
                            int ord = abs(il) + abs(ilp) + abs(iF) + abs(iD) + abs(iOm);
                            if (ord != target_ord) continue;
                            if (abs(il) + abs(ilp) > 3) continue;
                            if (target_ord >= 7 && abs(iD) % 2 != 0) continue;
                            uint8_t deg = (ord <= 5) ? 1u : 0u;
                            /* Give deg=3 to top primary terms to absorb any T^2/T^3 argument drift over 30 kyr */
                            if (ord <= 2 || (iF == 2 && iD == -2 && iOm == 2 && il == 0 && ilp == 0) ||
                                (iF == 2 && iD == 0 && iOm == 2 && il == 0 && ilp == 0) ||
                                (iF == 2 && iD == -2 && iOm == 1 && il == 0 && ilp == 0) ||
                                (iF == 2 && iD == 0 && iOm == 1 && il == 0 && ilp == 0)) {
                                deg = 3u;
                            }
                            add_nut_term(terms, &n_terms, rates, il, ilp, iF, iD, iOm, deg);
                        }
                    }
                }
            }
        }
    }
    printf("Pass 1: %d candidate Delaunay nutation terms...\n", n_terms);
    int n_cols = 0; double *coeffs = NULL;
    if (fit_nut(N_FIT_SAMPLES, tau, arg_vals, targets, terms, n_terms, SEC_POLY_DEG, &n_cols, &coeffs) != 0) {
        fprintf(stderr, "Pass 1 failed\n"); return 1;
    }

    /* Prune negligible terms (< 0.05 mas) */
    NutPoissonTerm pruned[MAX_TERMS];
    int n_pruned = 0;
    int col = SEC_POLY_DEG + 1;
    for (int f = 0; f < n_terms; ++f) {
        int best_d = -1;
        for (uint8_t m = 0; m <= terms[f].deg; ++m) {
            double a0 = hypot(coeffs[0*n_cols + col], coeffs[0*n_cols + col + 1]) * RAD_TO_ARCSEC;
            double a1 = hypot(coeffs[1*n_cols + col], coeffs[1*n_cols + col + 1]) * RAD_TO_ARCSEC;
            if (hypot(a0, a1) >= PRUNE_THRESH_AS) best_d = (int)m;
            col += 2;
        }
        if (best_d >= 0) {
            pruned[n_pruned] = terms[f];
            pruned[n_pruned].deg = (uint8_t)best_d;
            n_pruned++;
        }
    }
    free(coeffs); coeffs = NULL;
    if (fit_nut(N_FIT_SAMPLES, tau, arg_vals, targets, pruned, n_pruned, SEC_POLY_DEG, &n_cols, &coeffs) != 0) {
        fprintf(stderr, "Pass 2 failed\n"); return 1;
    }
    printf("Pass 2 (pruned >= %.5f\"): %d terms -> %d cols\n", PRUNE_THRESH_AS, n_pruned, n_cols);

    NutPoissonHeader hdr; memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "NUT_POIS", 8);
    hdr.version = 1u; hdr.arg_poly_deg = ARG_POLY_DEG; hdr.poly_deg = SEC_POLY_DEG;
    hdr.n_terms = (uint32_t)n_pruned; hdr.n_cols = (uint32_t)n_cols;
    hdr.t_start = t_start; hdr.t_end = t_end; hdr.t_mid = t_mid; hdr.t_half_yr = t_half_yr;

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("open out"); return 1; }
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(arg_poly, sizeof(double), N_ARG_POLYS * 4, out);
    fwrite(pruned, sizeof(NutPoissonTerm), (size_t)n_pruned, out);
    fwrite(coeffs, sizeof(double), 2u * (size_t)n_cols, out);
    fclose(out);

    size_t total_b = sizeof(hdr) + N_ARG_POLYS*4*sizeof(double) + (size_t)n_pruned*sizeof(NutPoissonTerm) + 2u*(size_t)n_cols*sizeof(double);
    printf("Wrote %s (%zu bytes, %.2f KB)\n", out_path, total_b, (double)total_b / 1024.0);

    /* Direct 50,000-epoch verification vs DE441.eph */
    double sum_e2 = 0.0, max_e = 0.0, worst_jed = t_start;
    double sum_r2 = 0.0, max_r = 0.0;
    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed = (i == 0) ? t_start : ((i == VERIFY_EPOCHS - 1) ? t_end :
                     t_start + (((double)i + 0.3719) / (double)VERIFY_EPOCHS) * span);
        double rv[2], rr[2], fv[2], fr[2];
        de441_nut_eval(&d, jed, rv, rr);
        eval_nut_poisson(&hdr, arg_poly, pruned, coeffs, jed, fv, fr);
        double e = hypot(fv[0] - rv[0], fv[1] - rv[1]) * RAD_TO_ARCSEC;
        double r = hypot(fr[0] - rr[0], fr[1] - rr[1]) * RAD_TO_ARCSEC;
        sum_e2 += e * e; if (e > max_e) { max_e = e; worst_jed = jed; }
        sum_r2 += r * r; if (r > max_r) max_r = r;
    }
    printf("50,000-epoch verification vs DE441.eph:\n");
    printf("  Nutation Error : RMS = %.6f\" (%.4f mas) | Max = %.6f\" (%.4f mas) at JED %.2f\n",
           sqrt(sum_e2 / VERIFY_EPOCHS), sqrt(sum_e2 / VERIFY_EPOCHS) * 1000.0,
           max_e, max_e * 1000.0, worst_jed);
    printf("  Rate Error     : RMS = %.3e \"/s | Max = %.3e \"/s\n",
           sqrt(sum_r2 / VERIFY_EPOCHS), max_r);

    free(tau); free(coeffs);
    for (int a = 0; a < 5; ++a) free(arg_vals[a]);
    for (int e = 0; e < 2; ++e) free(targets[e]);
    fclose(d.fp);
    return 0;
}
