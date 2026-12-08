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

#define ARG_POLY_DEG    12     /* Degree-12 polys for D, l, l', F, W1, psi_mean */
#define N_ARG_POLYS     6      /* 0:D, 1:l, 2:l', 3:F, 4:W1, 5:psi_mean */
#define SEC_POLY_DEG    6
#define N_FIT_SAMPLES   160000
#define VERIFY_EPOCHS   50000
#define RIDGE_ALPHA     1e-4
#define PRUNE_THRESH_AS 0.020
#define MAX_TERMS       2400

typedef ArgPoisHdr   LibrPoissonHeader;
typedef MoonLibrTerm LibrPoissonTerm;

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
                      const GmDelaunayBasis *tb_fit, int poly_deg, int n_cols, const double *coeffs,
                      double span_yr, GmDelaunayBasis *tb_out) {
    int n_use = (n_samples + stride - 1) / stride;
    double *res[3] = {NULL, NULL, NULL};
    for (int e = 0; e < 3; ++e) res[e] = (double *)malloc((size_t)n_use * sizeof(double));
    if (!res[0] || !res[1] || !res[2]) {
        for (int e = 0; e < 3; ++e) free(res[e]);
        return -1;
    }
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
        Peak *pks = (Peak *)malloc((size_t)n_grid * sizeof(Peak));
        if (!amps || !pks) {
            free(amps); free(pks);
            for (int e = 0; e < 3; ++e) free(res[e]);
            return -1;
        }
        int gi;
        #pragma omp parallel for schedule(static)
        for (gi = 0; gi < n_grid; ++gi) {
            double f_off = (double)(gi - half_g) * df;
            amps[gi] = eval_band_amp(n_use, 1, stride, t_yr, arg_vals[4], res, 1, f_off);
        }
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
            gm_delaunay_basis_add(tb_out, 0, 0, 0, 0, 1, f_ref, deg);
            if (tb_out->count > prev) {
                added++;
                if (a_ref >= 0.40) {
                    gm_delaunay_basis_add(tb_out, 0, 0, 0, -1, 2, f_ref, 3u); /* W1 + f_ref + Omega */
                    gm_delaunay_basis_add(tb_out, 0, 0, 0,  1, 0, f_ref, 3u); /* W1 + f_ref - Omega */
                    gm_delaunay_basis_add(tb_out, 0, 0, 0, -2, 3, f_ref, 2u); /* W1 + f_ref + 2*Omega */
                    gm_delaunay_basis_add(tb_out, 0, 0, 0,  2,-1, f_ref, 2u); /* W1 + f_ref - 2*Omega */
                    gm_delaunay_basis_add(tb_out, 0, 1, 0,  0, 1, f_ref, 1u); /* W1 + f_ref + l */
                    gm_delaunay_basis_add(tb_out, 0,-1, 0,  0, 1, f_ref, 1u); /* W1 + f_ref - l */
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
        Peak *pks = (Peak *)malloc((size_t)n_grid * sizeof(Peak));
        if (!amps || !pks) {
            free(amps); free(pks);
            for (int e = 0; e < 3; ++e) free(res[e]);
            return -1;
        }
        int gi;
        #pragma omp parallel for schedule(static)
        for (gi = 0; gi < n_grid; ++gi) {
            double f = (double)(gi + 3) * df;
            amps[gi] = eval_band_amp(n_use, 1, stride, t_yr, arg_vals[4], res, 0, f);
        }
        int np = 0;
        for (gi = 1; gi < n_grid - 1; ++gi) {
            if (amps[gi] >= amps[gi-1] && amps[gi] >= amps[gi+1] && amps[gi] >= 0.06) {
                pks[np].amp = amps[gi]; pks[np].freq = (double)(gi + 3) * df; np++;
            }
        }
        free(amps);
        qsort(pks, (size_t)np, sizeof(Peak), cmp_peak);
        printf("Top Band-A (0.0001..0.500 cy/yr) peaks (total %d local maxima >= 0.06\"):\n", np);
        int added = 0;
        for (int i = 0; i < np && added < 55; ++i) {
            double f_ref = refine_peak_freq(n_use, stride, t_yr, arg_vals[4], res, 0, pks[i].freq, df);
            double a_ref = eval_band_amp(n_use, 1, stride, t_yr, arg_vals[4], res, 0, f_ref);
            if (i < 12) {
                printf("  A#%2d: amp=%7.3f\"  f=%.7f cy/yr (T=%.3f yr)\n", i+1, a_ref, f_ref, 1.0/f_ref);
            }
            uint8_t deg = (a_ref >= 1.0) ? 4u : ((a_ref >= 0.25) ? 2u : 1u);
            int prev = tb_out->count;
            gm_delaunay_basis_add(tb_out, 0, 0, 0, 0, 0, f_ref, deg);
            if (tb_out->count > prev) {
                added++;
                if (a_ref >= 0.30) {
                    gm_delaunay_basis_add(tb_out, 0, 0, 0, -1, 1,  f_ref, 1u);
                    gm_delaunay_basis_add(tb_out, 0, 0, 0,  1,-1,  f_ref, 1u);
                    gm_delaunay_basis_add(tb_out, 0, 1, 0,  0, 0,  f_ref, 0u);
                    gm_delaunay_basis_add(tb_out, 0,-1, 0,  0, 0,  f_ref, 0u);
                }
            }
        }
        free(pks);
    }

    for (int e = 0; e < 3; ++e) free(res[e]);
    return tb_out->count - before;
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *eph_path  = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path  = (argc > 2) ? argv[2] : "data/Poisson/libration_poisson.bin";
    const char *moon_path = (argc > 3) ? argv[3] : "data/Poisson/moon_poisson.bin";

    int exit_code = 1;
    TeEph eph = {0};
    TeEph gen = {0};
    double *ptau = NULL, *pval = NULL;
    double *t_yr = NULL, *tau = NULL, *coeffs = NULL;
    double *arg_vals[5] = {NULL, NULL, NULL, NULL, NULL};
    double *targets[3] = {NULL, NULL, NULL};
    GmDelaunayBasis tb = {0}, pruned = {0}, final_tb = {0};

    if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
        fprintf(stderr, "ERROR: failed to open %s\n", eph_path);
        goto cleanup;
    }

    double t_start = eph.info.t_start, t_end = eph.info.t_end, t_mid = 0.5*(t_start + t_end);
    double t_half_yr = 0.5*(t_end - t_start) / JULIAN_YEAR, span = t_end - t_start;

    /* 1. Read exact DE441 degree-12 (D, l, l', F, W1) polynomials from moon_poisson.bin */
    double arg_poly[N_ARG_POLYS * (ARG_POLY_DEG + 1)];
    int ap_stride = ARG_POLY_DEG + 1;
    {
        FILE *mf = fopen(moon_path, "rb");
        if (!mf) { perror("open moon_poisson.bin"); goto cleanup; }
        ArgPoisHdr mh;
        if (fread(&mh, sizeof(mh), 1, mf) != 1 || memcmp(mh.magic, "MOONPOIS", 8) != 0 ||
            mh.arg_poly_deg != ARG_POLY_DEG ||
            mh.t_start != t_start || mh.t_end != t_end ||
            fread(arg_poly, sizeof(double), 5u * (size_t)ap_stride, mf) != 5u * (size_t)ap_stride) {
            fprintf(stderr, "Failed to read matching moon_poisson.bin header/polys\n");
            fclose(mf); goto cleanup;
        }
        fclose(mf);
    }

    /* 2. Fit smooth degree-12 Chebyshev-orthogonal trend polynomial to unwrapped psi(t) */
    printf("Step 1: Extracting smooth degree-%d trend for unwrapped psi(t)...\n", ARG_POLY_DEG);
    int n_psi = 30000;
    ptau = (double *)malloc((size_t)n_psi * sizeof(double));
    pval = (double *)malloc((size_t)n_psi * sizeof(double));
    if (!ptau || !pval) {
        fprintf(stderr, "ERROR: out of memory in Step 1\n");
        goto cleanup;
    }
    for (int i = 0; i < n_psi; ++i) {
        double jed = t_start + ((double)i / (double)(n_psi - 1)) * span;
        double lv[3];
        if (te_eval_libration(&eph, jed, lv, NULL) != 0) {
            fprintf(stderr, "ERROR: te_eval_libration failed in Step 1 at JED %.2f\n", jed);
            goto cleanup;
        }
        ptau[i] = ((jed - t_mid) / JULIAN_YEAR) / t_half_yr;
        pval[i] = lv[2];
    }
    if (gm_fit_poly_1d_cheb(n_psi, ptau, pval, ARG_POLY_DEG, &arg_poly[5 * ap_stride]) != 0) {
        fprintf(stderr, "ERROR: fit_poly_1d_cheb failed in Step 1\n");
        goto cleanup;
    }
    free(ptau); ptau = NULL;
    free(pval); pval = NULL;

    /* Measure planetary frequencies for VGI and planetary beats */
    double f_V = 0.0, f_E = 0.0, f_J = 0.0;
    if (gm_measure_mean_motion(&eph, TE_BODY_VENUS,   1, GM_MU_SUN, 150001, &f_V) != 0 ||
        gm_measure_mean_motion(&eph, TE_BODY_EMB,     1, GM_MU_SUN, 100001, &f_E) != 0 ||
        gm_measure_mean_motion(&eph, TE_BODY_JUPITER, 1, GM_MU_SUN,  15001, &f_J) != 0) {
        fprintf(stderr, "ERROR: failed measuring planetary mean motions\n");
        goto cleanup;
    }

    /* 3. Sample N_FIT_SAMPLES alias-free jittered libration states */
    printf("Step 2: Sampling %d alias-free jittered libration states...\n", N_FIT_SAMPLES);
    t_yr = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    tau  = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int a = 0; a < 5; ++a) arg_vals[a] = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    for (int e = 0; e < 3; ++e) targets[e]  = (double *)malloc(N_FIT_SAMPLES * sizeof(double));
    if (!t_yr || !tau || !arg_vals[0] || !arg_vals[1] || !arg_vals[2] ||
        !arg_vals[3] || !arg_vals[4] || !targets[0] || !targets[1] || !targets[2]) {
        fprintf(stderr, "ERROR: out of memory in Step 2\n");
        goto cleanup;
    }
    uint64_t rng = 0x517CC1B727220A95ULL;
    for (int i = 0; i < N_FIT_SAMPLES; ++i) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        double u = (double)((rng >> 11) & 0x1FFFFFFFFFFFFFULL) * (1.0 / 9007199254740992.0);
        double jed = (i == 0) ? t_start : ((i == N_FIT_SAMPLES - 1) ? t_end :
                     t_start + (((double)i + u) / (double)N_FIT_SAMPLES) * span);
        t_yr[i] = (jed - t_mid) / JULIAN_YEAR;
        tau[i]  = t_yr[i] / t_half_yr;
        for (int a = 0; a < 5; ++a) arg_vals[a][i] = gm_eval_poly(&arg_poly[a * ap_stride], ARG_POLY_DEG, tau[i], 1.0/t_half_yr, NULL);
        double psi_tr = gm_eval_poly(&arg_poly[5 * ap_stride], ARG_POLY_DEG, tau[i], 1.0/t_half_yr, NULL);

        double lv[3];
        if (te_eval_libration(&eph, jed, lv, NULL) != 0) {
            fprintf(stderr, "ERROR: te_eval_libration failed in Step 2 at JED %.2f\n", jed);
            goto cleanup;
        }
        targets[0][i] = lv[0];
        targets[1][i] = lv[1];
        targets[2][i] = lv[2] - psi_tr;
    }

    /* 4. Build collinearity-free Cassini + Delaunay + planetary basis */
    double d_rates[5];
    for (int a = 0; a < 5; ++a) {
        gm_eval_poly(&arg_poly[a * ap_stride], ARG_POLY_DEG, 0.0, 1.0/t_half_yr, &d_rates[a]);
        d_rates[a] /= TWO_PI;
    }
    if (gm_delaunay_basis_init(&tb, MAX_TERMS, d_rates, 1.0 / 32000.0) != 0 ||
        gm_delaunay_basis_init(&pruned, MAX_TERMS, d_rates, 1.0 / 32000.0) != 0 ||
        gm_delaunay_basis_init(&final_tb, MAX_TERMS, d_rates, 1.0 / 32000.0) != 0) {
        fprintf(stderr, "ERROR: out of memory allocating Libration Delaunay basis\n");
        goto cleanup;
    }

    /* Primary Cassini / nodal harmonics (Omega = W1 - F, huge ~20,000" in phi & psi, ~7,200" in theta!)
     * Note: phi, theta are in FIXED ICRF equator, so Omega (sidereal!) is the exact primary frequency! */
    for (int k = 1; k <= 5; ++k) gm_delaunay_basis_add(&tb, 0, 0, 0, -k, k, 0.0, (k <= 3) ? 6u : 4u); /* k * Omega */
    /* Cross terms of Omega with l, 2F, 2D, l' */
    for (int k = -3; k <= 3; ++k) {
        if (k == 0) continue;
        gm_delaunay_basis_add(&tb, 0,  1, 0, -k, k, 0.0, 3u); /* l + k*Omega */
        gm_delaunay_basis_add(&tb, 0, -1, 0, -k, k, 0.0, 3u); /* -l + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  0, 1, -k, k, 0.0, 3u); /* l' + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  0,-1, -k, k, 0.0, 3u); /* -l' + k*Omega */
        gm_delaunay_basis_add(&tb, 2,  0, 0, -k, k, 0.0, 3u); /* 2D + k*Omega */
        gm_delaunay_basis_add(&tb, 2, -1, 0, -k, k, 0.0, 3u); /* 2D-l + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  0, 0, 2-k, k, 0.0, 3u); /* 2F + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  0, 0, 1-k, k, 0.0, 3u); /* F + k*Omega */
        gm_delaunay_basis_add(&tb, 2,  0, 0,-2-k, k, 0.0, 3u); /* 2D-2F + k*Omega */
        gm_delaunay_basis_add(&tb, 2, -2, 0, -k, k, 0.0, 2u); /* 2D-2l + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  2, 0, -k, k, 0.0, 2u); /* 2l + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  2, 0,-2-k, k, 0.0, 3u); /* 2l-2F + k*Omega (3-yr perigee-node beat!) */
        gm_delaunay_basis_add(&tb, 0,  1, 0,-1-k, k, 0.0, 2u); /* l-F + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  1, 0, 1-k, k, 0.0, 2u); /* l+F + k*Omega */
        gm_delaunay_basis_add(&tb, 0, -1, 0,  -k, 2+k, 0.0, 3u); /* 2*W1 - l + k*Omega (~3.7"!) */
        gm_delaunay_basis_add(&tb, 0,  1, 0,  -k, 2+k, 0.0, 2u); /* 2*W1 + l + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  0, 0,  -k, 1+k, 0.0, 3u); /* W1 + k*Omega */
        gm_delaunay_basis_add(&tb, 0, -1, 0,  -k, 1+k, 0.0, 2u); /* W1 - l + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  1, 0,  -k, 1+k, 0.0, 2u); /* W1 + l + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  0, 1,  -k, 1+k, 0.0, 2u); /* W1 + l' + k*Omega */
        gm_delaunay_basis_add(&tb, 0,  0,-1,  -k, 1+k, 0.0, 2u); /* W1 - l' + k*Omega */
        gm_delaunay_basis_add(&tb, 2,  0, 0,  -k, 1+k, 0.0, 2u); /* W1 + 2D + k*Omega */
        gm_delaunay_basis_add(&tb,-2,  0, 0,  -k, 1+k, 0.0, 2u); /* W1 - 2D + k*Omega */
        gm_delaunay_basis_add(&tb, 2, -1, 0,  -k, 1+k, 0.0, 2u); /* W1 + 2D-l + k*Omega */
        gm_delaunay_basis_add(&tb,-2,  1, 0,  -k, 1+k, 0.0, 2u); /* W1 - 2D+l + k*Omega */
    }
    gm_delaunay_basis_add(&tb, 0, -1, 0, 0, 2, 0.0, 4u); /* 2*W1 - l (13.4815 cy/yr, ~3.7"!) */
    gm_delaunay_basis_add(&tb, 0,  1, 0, 0, 2, 0.0, 2u); /* 2*W1 + l */
    gm_delaunay_basis_add(&tb, 0, -2, 0, 0, 3, 0.0, 2u); /* 3*W1 - 2l */
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 2, 0.0, 3u); /* 2*W1 */
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 1, 0.0, 3u); /* W1 */
    /* Earth J2 lunisolar precession sidebands on Omega */
    double f_prec = 50.28796 / 1296000.0;
    gm_delaunay_basis_add(&tb, 0, 0, 0, -1, 1,  f_prec, 3u);
    gm_delaunay_basis_add(&tb, 0, 0, 0, -2, 2, 2.0*f_prec, 2u);
    gm_delaunay_basis_add(&tb, 0, 0, 0,  0, 1,  f_prec, 2u);

    /* Main-Problem Delaunay grid (D, l, l', F) up to order 6 (incl. physical libration in longitude & node!) */
    gm_delaunay_basis_add(&tb, 0,  1,  0,  0, 0, 0.0, 5u); /* l (91" in psi) */
    gm_delaunay_basis_add(&tb, 0,  0,  1,  0, 0, 0.0, 5u); /* l' (91" in psi, e'(t)!) */
    gm_delaunay_basis_add(&tb, 2, -2,  0,  0, 0, 0.0, 4u); /* 2D-2l */
    gm_delaunay_basis_add(&tb, 0,  2,  0, -2, 0, 0.0, 4u); /* 2l-2F (3-yr resonance!) */
    gm_delaunay_basis_add(&tb, 2, -1,  0,  0, 0, 0.0, 4u); /* 2D-l */
    gm_delaunay_basis_add(&tb, 2,  0,  0,  0, 0, 0.0, 4u); /* 2D */
    gm_delaunay_basis_add(&tb, 0,  0,  0,  2, 0, 0.0, 4u); /* 2F */
    gm_delaunay_basis_add(&tb, 0,  0,  0,  1, 0, 0.0, 4u); /* F */
    gm_delaunay_basis_add(&tb, 2,  0,  0, -2, 0, 0.0, 4u); /* 2D-2F */
    for (int iD = -4; iD <= 4; ++iD) {
        for (int il = -4; il <= 4; ++il) {
            for (int ilp = -2; ilp <= 2; ++ilp) {
                for (int iF = -4; iF <= 4; ++iF) {
                    int ord = abs(iD) + abs(il) + abs(ilp) + abs(iF);
                    if (ord == 0 || ord > 6) continue;
                    if (ord >= 5 && (abs(ilp) > 1 || abs(iF) > 2)) continue;
                    uint8_t deg = (ord <= 2) ? 3u : ((ord <= 4) ? 1u : 0u);
                    if (abs(ilp) >= 1 && ord <= 4 && deg < 2u) deg = 2u;
                    gm_delaunay_basis_add(&tb, iD, il, ilp, iF, 0, 0.0, deg);
                }
            }
        }
    }

    /* Venus Great Inequality & key Venus/Jupiter planetary resonances in lunar librations */
    double f_VGI = 18.0 * f_V - 16.0 * f_E;
    gm_delaunay_basis_add(&tb, 0, -1, 0, 0, 0, f_VGI, 5u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, f_VGI, 2u);
    gm_delaunay_basis_add(&tb, 0,  2, 0, 0, 0,-f_VGI, 2u);
    gm_delaunay_basis_add(&tb, 0, -1, 0,-1, 1, f_VGI, 2u);
    gm_delaunay_basis_add(&tb, 0, -1, 0, 1,-1, f_VGI, 2u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, 2.0*f_V - 3.0*f_E, 2u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, 8.0*f_V - 13.0*f_E, 2u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, f_V - f_E, 1u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, 2.0*(f_V - f_E), 1u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, f_J, 1u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, 2.0*f_J, 1u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, f_E - f_J, 1u);
    gm_delaunay_basis_add(&tb, 0,  0, 0, 0, 0, 2.0*(f_E - f_J), 1u);

    /* Note: let the two-band nonlinear peak hunter find exact DE441 free libration frequencies! */

    int n_cols = 0;
    int est_cols = SEC_POLY_DEG + 1;
    for (int i = 0; i < tb.count; ++i) est_cols += 2 * ((int)tb.list[i].deg + 1);
    printf("Pass 1: %d candidate terms (%d cols, M=%d)...\n", tb.count, est_cols, N_FIT_SAMPLES / 4);
    if (gm_fit_delaunay_cholesky(N_FIT_SAMPLES, 4, t_yr, tau, arg_vals, targets,
                                 &tb, SEC_POLY_DEG, RIDGE_ALPHA, &n_cols,
                                 &coeffs) != 0) {
        fprintf(stderr, "Pass 1 failed\n"); goto cleanup;
    }

    /* Prune Pass 1 */
    pruned.count = 0;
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
    if (added < 0) {
        fprintf(stderr, "ERROR: peak hunter failed\n");
        goto cleanup;
    }
    printf("Peak hunter added %d new terms (total %d).\n", added, pruned.count);
    free(coeffs); coeffs = NULL;
    {
        GmDelaunayBasis tmp = tb;
        tb = pruned;
        pruned = tmp;
    }

    printf("Pass 2: %d terms (M=%d)...\n", tb.count, N_FIT_SAMPLES / 2);
    if (gm_fit_delaunay_cholesky(N_FIT_SAMPLES, 2, t_yr, tau, arg_vals, targets,
                                 &tb, SEC_POLY_DEG, RIDGE_ALPHA, &n_cols,
                                 &coeffs) != 0) {
        fprintf(stderr, "Pass 2 failed\n"); goto cleanup;
    }

    /* Final prune after Pass 2 (now that the 23" wobble/libration noise floor is gone!) */
    final_tb.count = 0;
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
    {
        GmDelaunayBasis tmp = tb;
        tb = final_tb;
        final_tb = tmp;
    }

    printf("Pass 3 (final clean refit >= %.3f\"): %d terms (M=%d)...\n",
           PRUNE_THRESH_AS, tb.count, N_FIT_SAMPLES);
    if (gm_fit_delaunay_cholesky(N_FIT_SAMPLES, 1, t_yr, tau, arg_vals, targets,
                                 &tb, SEC_POLY_DEG, RIDGE_ALPHA, &n_cols,
                                 &coeffs) != 0) {
        fprintf(stderr, "Pass 3 failed\n"); goto cleanup;
    }
    printf("Pass 3 solved: %d terms -> %d cols\n", tb.count, n_cols);

    LibrPoissonHeader hdr; memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "LIBRPOIS", 8);
    hdr.version = 1u; hdr.arg_poly_deg = ARG_POLY_DEG; hdr.poly_deg = SEC_POLY_DEG;
    hdr.n_terms = (uint32_t)tb.count; hdr.n_cols = (uint32_t)n_cols;
    hdr.t_start = t_start; hdr.t_end = t_end; hdr.t_mid = t_mid; hdr.t_half_yr = t_half_yr;

    if (te_ensure_parent_dirs(out_path) != 0) {
        fprintf(stderr, "ERROR: failed creating parent directories for %s\n", out_path);
        goto cleanup;
    }
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("open out"); goto cleanup; }
    int wok = (fwrite(&hdr, sizeof(hdr), 1, out) == 1 &&
               fwrite(arg_poly, sizeof(double), (size_t)N_ARG_POLYS * (size_t)ap_stride, out) == (size_t)N_ARG_POLYS * (size_t)ap_stride &&
               fwrite(tb.list, sizeof(LibrPoissonTerm), (size_t)tb.count, out) == (size_t)tb.count &&
               fwrite(coeffs, sizeof(double), 3u * (size_t)n_cols, out) == 3u * (size_t)n_cols);
    if (fclose(out) != 0) wok = 0;
    if (!wok) {
        fprintf(stderr, "ERROR: write failed for %s\n", out_path);
        goto cleanup;
    }

    size_t total_b = sizeof(hdr) + (size_t)N_ARG_POLYS*ap_stride*sizeof(double)
                   + (size_t)tb.count*sizeof(LibrPoissonTerm) + 3u*(size_t)n_cols*sizeof(double);
    printf("\nWrote %s (%zu bytes, %.2f KB)\n", out_path, total_b, (double)total_b / 1024.0);

    /* Direct 50,000-epoch verification vs DE441.eph via te441 */
    if (te_open(out_path, TE_LOAD_MEMORY, &gen) != 0) {
        fprintf(stderr, "ERROR: te_open failed on %s\n", out_path);
        goto cleanup;
    }
    double s0=0, s1=0, s2=0, st2=0, max_e=0, worst_jed=t_start, sr2=0, max_r=0;
    double dec2[10] = {0}; int decn[10] = {0};
    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed = (i == 0) ? t_start : ((i == VERIFY_EPOCHS - 1) ? t_end :
                     t_start + (((double)i + 0.3719) / (double)VERIFY_EPOCHS) * span);
        double rv[3], rr[3], fv[3], fr[3];
        if (te_eval_libration(&eph, jed, rv, rr) != 0 ||
            te_eval_libration(&gen, jed, fv, fr) != 0) {
            fprintf(stderr, "ERROR: libration verify eval failed at JED %.2f\n", jed);
            goto cleanup;
        }
        double e0 = (fv[0]-rv[0])*RAD_TO_ARCSEC, e1 = (fv[1]-rv[1])*RAD_TO_ARCSEC, e2 = (fv[2]-rv[2])*RAD_TO_ARCSEC;
        double e = sqrt(e0*e0 + e1*e1 + e2*e2);
        double dr = sqrt((fr[0]-rr[0])*(fr[0]-rr[0]) + (fr[1]-rr[1])*(fr[1]-rr[1]) + (fr[2]-rr[2])*(fr[2]-rr[2])) * RAD_TO_ARCSEC;
        s0 += e0*e0; s1 += e1*e1; s2 += e2*e2; st2 += e*e; sr2 += dr*dr;
        if (e > max_e) { max_e = e; worst_jed = jed; }
        if (dr > max_r) max_r = dr;
        int b = (int)((jed - t_start) / span * 10.0);
        if (b < 0) b = 0;
        if (b >= 10) b = 9;
        dec2[b] += e*e; decn[b]++;
    }
    printf("50,000-epoch verification vs DE441.eph (via te441):\n");
    printf("  Combined Euler Error : RMS = %.4f\" | Max = %.4f\" (at JED %.2f)\n",
           sqrt(st2/VERIFY_EPOCHS), max_e, worst_jed);
    printf("  Per-angle RMS        : phi=%.4f\"  theta=%.4f\"  psi=%.4f\"\n",
           sqrt(s0/VERIFY_EPOCHS), sqrt(s1/VERIFY_EPOCHS), sqrt(s2/VERIFY_EPOCHS));
    printf("  Combined Rate Error  : RMS = %.3e \"/s | Max = %.3e \"/s\n",
           sqrt(sr2/VERIFY_EPOCHS), max_r);
    printf("  RMS by time decile   :");
    for (int b = 0; b < 10; ++b)
        printf(" %d:%.2f\"", b, (decn[b] > 0) ? sqrt(dec2[b]/decn[b]) : 0.0);
    printf("\n");

    exit_code = 0;
cleanup:
    gm_delaunay_basis_free(&tb);
    gm_delaunay_basis_free(&pruned);
    gm_delaunay_basis_free(&final_tb);
    te_close(&gen);
    te_close(&eph);
    free(ptau); free(pval);
    free(t_yr); free(tau); free(coeffs);
    for (int a = 0; a < 5; ++a) free(arg_vals[a]);
    for (int e = 0; e < 3; ++e) free(targets[e]);
    return exit_code;
}
