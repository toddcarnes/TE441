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
static void add_nut_term(NutPoisTerm *list, int *count, const double rates[5],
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
                   const NutPoisTerm *terms, int n_terms, int poly_deg,
                   int *out_n_cols, double **out_coeffs) {
    int n_cols = poly_deg + 1;
    for (int i = 0; i < n_terms; ++i) n_cols += 2 * ((int)terms[i].deg + 1);

    double *col_data = (double *)malloc((size_t)n_cols * (size_t)n_samples * sizeof(double));
    double *ATA = (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
    double *ATb = (double *)calloc(2u * (size_t)n_cols, sizeof(double));
    double *coeffs = (double *)calloc(2u * (size_t)n_cols, sizeof(double));
    int *starts = (n_terms > 0) ? (int *)malloc((size_t)n_terms * sizeof(int)) : NULL;
    if (!col_data || !ATA || !ATb || !coeffs || (n_terms > 0 && !starts)) {
        free(col_data); free(ATA); free(ATb); free(coeffs); free(starts);
        return -1;
    }

    for (int p = 0; p <= poly_deg; ++p) {
        double *dst = &col_data[(size_t)p * n_samples];
        if (p == 0) for (int i = 0; i < n_samples; ++i) dst[i] = 1.0;
        else { const double *pr = &col_data[(size_t)(p-1) * n_samples]; for (int i = 0; i < n_samples; ++i) dst[i] = pr[i] * tau[i]; }
    }
    int cur = poly_deg + 1;
    for (int f = 0; f < n_terms; ++f) { starts[f] = cur; cur += 2 * ((int)terms[f].deg + 1); }

    int fi;
    #pragma omp parallel for schedule(static)
    for (fi = 0; fi < n_terms; ++fi) {
        const NutPoisTerm *t = &terms[fi];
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
    int rc = gm_cholesky_factor(n_cols, ATA);
    if (rc == 0) {
        for (int e = 0; e < 2; ++e) gm_cholesky_solve(n_cols, ATA, &ATb[(size_t)e*n_cols], &coeffs[(size_t)e*n_cols]);
    }
    free(ATA); free(ATb);
    if (rc != 0) { free(coeffs); return -1; }
    *out_n_cols = n_cols; *out_coeffs = coeffs;
    return 0;
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/nutation_poisson.bin";

    int exit_code = 1;
    TeEph eph = {0};
    TeEph gen = {0};
    double *tau = NULL;
    double *arg_vals[5] = {NULL, NULL, NULL, NULL, NULL};
    double *targets[2] = {NULL, NULL};
    double *coeffs = NULL;

    if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
        fprintf(stderr, "ERROR: failed to open %s\n", eph_path);
        goto cleanup;
    }

    double t_start = eph.info.t_start, t_end = eph.info.t_end, t_mid = 0.5*(t_start + t_end);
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
    tau = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int a = 0; a < 5; ++a) arg_vals[a] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int e = 0; e < 2; ++e) targets[e] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    if (!tau || !arg_vals[0] || !arg_vals[1] || !arg_vals[2] || !arg_vals[3] ||
        !arg_vals[4] || !targets[0] || !targets[1]) {
        fprintf(stderr, "ERROR: out of memory allocating nutation sample buffers\n");
        goto cleanup;
    }
    uint64_t rng = 0x123456789ABCDEFULL;
    for (int i = 0; i < N_FIT_SAMPLES; ++i) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        double u = (double)((rng >> 11) & 0x1FFFFFFFFFFFFFULL) * (1.0 / 9007199254740992.0);
        double jed = (i == 0) ? t_start : ((i == N_FIT_SAMPLES - 1) ? t_end :
                     t_start + (((double)i + u) / (double)N_FIT_SAMPLES) * span);
        tau[i] = ((jed - t_mid) / JULIAN_YEAR) / t_half_yr;
        for (int a = 0; a < 5; ++a) arg_vals[a][i] = eval_poly3(&arg_poly[a * 4], tau[i], 1.0 / t_half_yr, NULL);
        double nv[2];
        if (te_eval_nutation(&eph, jed, nv, NULL) != 0) {
            fprintf(stderr, "ERROR: te_eval_nutation failed at sample %d (JED %.2f)\n", i, jed);
            goto cleanup;
        }
        targets[0][i] = nv[0]; targets[1][i] = nv[1];
    }

    /* Build complete IAU 1980 Delaunay candidate grid */
    NutPoisTerm terms[MAX_TERMS];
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
    int n_cols = 0;
    if (fit_nut(N_FIT_SAMPLES, tau, arg_vals, targets, terms, n_terms, SEC_POLY_DEG, &n_cols, &coeffs) != 0) {
        fprintf(stderr, "Pass 1 failed\n"); goto cleanup;
    }

    /* Prune negligible terms */
    NutPoisTerm pruned[MAX_TERMS];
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
        fprintf(stderr, "Pass 2 failed\n"); goto cleanup;
    }
    printf("Pass 2 (pruned >= %.5f\"): %d terms -> %d cols\n", PRUNE_THRESH_AS, n_pruned, n_cols);

    ArgPoisHdr hdr; memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "NUT_POIS", 8);
    hdr.version = 1u; hdr.arg_poly_deg = ARG_POLY_DEG; hdr.poly_deg = SEC_POLY_DEG;
    hdr.n_terms = (uint32_t)n_pruned; hdr.n_cols = (uint32_t)n_cols;
    hdr.t_start = t_start; hdr.t_end = t_end; hdr.t_mid = t_mid; hdr.t_half_yr = t_half_yr;

    if (te_ensure_parent_dirs(out_path) != 0) {
        fprintf(stderr, "ERROR: failed creating parent directories for %s\n", out_path);
        goto cleanup;
    }
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("open out"); goto cleanup; }
    int wok = (fwrite(&hdr, sizeof(hdr), 1, out) == 1 &&
               fwrite(arg_poly, sizeof(double), N_ARG_POLYS * 4, out) == N_ARG_POLYS * 4 &&
               fwrite(pruned, sizeof(NutPoisTerm), (size_t)n_pruned, out) == (size_t)n_pruned &&
               fwrite(coeffs, sizeof(double), 2u * (size_t)n_cols, out) == 2u * (size_t)n_cols);
    if (fclose(out) != 0) wok = 0;
    if (!wok) { fprintf(stderr, "ERROR: write failed\n"); goto cleanup; }

    size_t total_b = sizeof(hdr) + N_ARG_POLYS*4*sizeof(double) + (size_t)n_pruned*sizeof(NutPoisTerm) + 2u*(size_t)n_cols*sizeof(double);
    printf("Wrote %s (%zu bytes, %.2f KB)\n", out_path, total_b, (double)total_b / 1024.0);

    /* Direct 50,000-epoch verification via te441 against DE441.eph */
    if (te_open(out_path, TE_LOAD_MEMORY, &gen) != 0) {
        fprintf(stderr, "ERROR: te_open failed on %s\n", out_path);
        goto cleanup;
    }
    double sum_e2 = 0.0, max_e = 0.0, worst_jed = t_start;
    double sum_r2 = 0.0, max_r = 0.0;
    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed = (i == 0) ? t_start : ((i == VERIFY_EPOCHS - 1) ? t_end :
                     t_start + (((double)i + 0.3719) / (double)VERIFY_EPOCHS) * span);
        double rv[2], rr[2], fv[2], fr[2];
        if (te_eval_nutation(&eph, jed, rv, rr) != 0 ||
            te_eval_nutation(&gen, jed, fv, fr) != 0) {
            fprintf(stderr, "ERROR: nutation verify eval failed at JED %.2f\n", jed);
            goto cleanup;
        }
        double e = hypot(fv[0] - rv[0], fv[1] - rv[1]) * RAD_TO_ARCSEC;
        double r = hypot(fr[0] - rr[0], fr[1] - rr[1]) * RAD_TO_ARCSEC;
        sum_e2 += e * e; if (e > max_e) { max_e = e; worst_jed = jed; }
        sum_r2 += r * r; if (r > max_r) max_r = r;
    }
    printf("50,000-epoch verification vs DE441.eph (via te441):\n");
    printf("  Nutation Error : RMS = %.6f\" (%.4f mas) | Max = %.6f\" (%.4f mas) at JED %.2f\n",
           sqrt(sum_e2 / VERIFY_EPOCHS), sqrt(sum_e2 / VERIFY_EPOCHS) * 1000.0,
           max_e, max_e * 1000.0, worst_jed);
    printf("  Rate Error     : RMS = %.3e \"/s | Max = %.3e \"/s\n",
           sqrt(sum_r2 / VERIFY_EPOCHS), max_r);

    exit_code = 0;
cleanup:
    te_close(&gen);
    te_close(&eph);
    free(tau); free(coeffs);
    for (int a = 0; a < 5; ++a) free(arg_vals[a]);
    for (int e = 0; e < 2; ++e) free(targets[e]);
    return exit_code;
}
