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
 * gen_sun_poisson.c
 * =================
 * Generates a compact, unaliased analytical Poisson/harmonic ephemeris for the
 * Sun's Solar System Barycentric (SSB) ICRF trajectory (sun_poisson.bin)
 * directly from JPL DE441.
 *
 * Method:
 *   - Samples DE441 uniformly at N_FFT = 131,072 (2^17) epochs across the full
 *     ~30,000-year span (dt ~ 83.6 days, Nyquist period ~ 167.2 days / 0.458 yr),
 *     eliminating Nyquist aliasing across all outer-planet, Earth, and Venus
 *     frequencies.
 *   - Iteratively extracts fundamental frequencies per axis via Hann-windowed
 *     radix-2 FFT peak finding + continuous golden-section NAFF refinement,
 *     with Rayleigh frequency-separation guards to prevent ill-conditioning.
 *   - Solves simultaneous linear least squares for (c0, c1, cos_k, sin_k) at
 *     every step, followed by a joint frequency-relaxation pass.
 *   - Independently verifies the written binary off-grid against DE441 across
 *     50,000 epochs (position and analytical velocity).
 *
 * Usage:
 *   gen_sun_poisson [de441.eph] [out.bin] [n_terms]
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

#ifndef M_PI
  #define M_PI 3.14159265358979323846264338327950288
#endif

#define SEC_PER_DAY     86400.0
#define JULIAN_YEAR     365.25
#define N_FFT           131072 /* 2^17: dt ~ 83.6 d, Nyquist ~ 167.2 d */
#define DEFAULT_N_TERMS 64
#define VERIFY_EPOCHS   50000

/* Hann-windowed Fourier power at arbitrary frequency w (rad/day) */
static double hann_power(int n, double t0, double dt, const double *w_res, double w) {
    double c = cos(w * t0), s = sin(w * t0);
    double dc = cos(w * dt), ds = sin(w * dt);
    double sr = 0.0, si = 0.0;
    for (int i = 0; i < n; ++i) {
        double v = w_res[i];
        sr += v * c;
        si += v * s;
        double nc = c * dc - s * ds;
        s = s * dc + c * ds;
        c = nc;
    }
    return sr * sr + si * si;
}

/* Solve a symmetric linear least-squares normal system via Gaussian elimination with pivoting. */
static int solve_linear_system(int m, const double *ATA, const double *ATb,
                               double *x, double reg) {
    double *aug = (double *)calloc((size_t)m * (size_t)(m + 1), sizeof(double));
    if (!aug) return -1;

    for (int r = 0; r < m; ++r) {
        for (int c = 0; c < m; ++c) {
            double val = ATA[(size_t)r * (size_t)m + (size_t)c];
            if (r == c) val += reg;
            aug[(size_t)r * (size_t)(m + 1) + (size_t)c] = val;
        }
        aug[(size_t)r * (size_t)(m + 1) + (size_t)m] = ATb[r];
    }

    for (int col = 0; col < m; ++col) {
        int piv = col;
        double best = fabs(aug[(size_t)col * (size_t)(m + 1) + (size_t)col]);
        for (int r = col + 1; r < m; ++r) {
            double v = fabs(aug[(size_t)r * (size_t)(m + 1) + (size_t)col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-24) {
            free(aug);
            return -1;
        }
        if (piv != col) {
            for (int c = col; c <= m; ++c) {
                double tmp = aug[(size_t)col * (size_t)(m + 1) + (size_t)c];
                aug[(size_t)col * (size_t)(m + 1) + (size_t)c] =
                    aug[(size_t)piv * (size_t)(m + 1) + (size_t)c];
                aug[(size_t)piv * (size_t)(m + 1) + (size_t)c] = tmp;
            }
        }
        double diag = aug[(size_t)col * (size_t)(m + 1) + (size_t)col];
        for (int c = col; c <= m; ++c) {
            aug[(size_t)col * (size_t)(m + 1) + (size_t)c] /= diag;
        }
        for (int r = 0; r < m; ++r) {
            if (r == col) continue;
            double f = aug[(size_t)r * (size_t)(m + 1) + (size_t)col];
            if (f == 0.0) continue;
            for (int c = col; c <= m; ++c) {
                aug[(size_t)r * (size_t)(m + 1) + (size_t)c] -=
                    f * aug[(size_t)col * (size_t)(m + 1) + (size_t)c];
            }
        }
    }

    for (int r = 0; r < m; ++r) {
        x[r] = aug[(size_t)r * (size_t)(m + 1) + (size_t)m];
    }
    free(aug);
    return 0;
}

/* Assemble and solve the ridge-regularized multi-target normal equations (X^T X + alpha*I) C = X^T Y. */
static int fit_least_squares(int n, const double *tau, const double *y,
                             int n_terms, const double *omega,
                             double *c0, double *c1, double *ak, double *bk) {
    int m = 2 + 2 * n_terms;
    double *ATA = (double *)calloc((size_t)m * (size_t)m, sizeof(double));
    double *ATb = (double *)calloc((size_t)m, sizeof(double));
    double *sol = (double *)calloc((size_t)m, sizeof(double));
    double *row = (double *)malloc((size_t)m * sizeof(double));
    double *cc  = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *ss  = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *dc  = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *ds  = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    if (!ATA || !ATb || !sol || !row || (n_terms > 0 && (!cc || !ss || !dc || !ds))) {
        free(ATA); free(ATb); free(sol); free(row);
        free(cc); free(ss); free(dc); free(ds);
        return -1;
    }

    double dt    = tau[1] - tau[0];
    double inv_t = 1.0 / (0.5 * (tau[n - 1] - tau[0]));
    for (int k = 0; k < n_terms; ++k) {
        cc[k] = cos(omega[k] * tau[0]);
        ss[k] = sin(omega[k] * tau[0]);
        dc[k] = cos(omega[k] * dt);
        ds[k] = sin(omega[k] * dt);
    }

    for (int i = 0; i < n; ++i) {
        row[0] = 1.0;
        row[1] = tau[i] * inv_t;
        for (int k = 0; k < n_terms; ++k) {
            row[2 + 2 * k]     = cc[k];
            row[2 + 2 * k + 1] = ss[k];
            double nc = cc[k] * dc[k] - ss[k] * ds[k];
            ss[k] = ss[k] * dc[k] + cc[k] * ds[k];
            cc[k] = nc;
        }
        double yi = y[i];
        for (int r = 0; r < m; ++r) {
            double vr = row[r];
            ATb[r] += vr * yi;
            double *ar = &ATA[(size_t)r * (size_t)m];
            for (int c = r; c < m; ++c) {
                ar[c] += vr * row[c];
            }
        }
    }

    for (int r = 0; r < m; ++r) {
        for (int c = 0; c < r; ++c) {
            ATA[(size_t)r * (size_t)m + (size_t)c] =
                ATA[(size_t)c * (size_t)m + (size_t)r];
        }
    }

    int rc = solve_linear_system(m, ATA, ATb, sol, 1e-10);
    if (rc == 0) {
        *c0 = sol[0];
        *c1 = sol[1] * inv_t;
        for (int k = 0; k < n_terms; ++k) {
            ak[k] = sol[2 + 2 * k];
            bk[k] = sol[2 + 2 * k + 1];
        }
    }

    free(ATA); free(ATb); free(sol); free(row);
    free(cc); free(ss); free(dc); free(ds);
    return rc;
}

/* Evaluate current model residuals across all training samples for spectral peak hunting. */
static int compute_residual(int n, const double *tau, const double *y,
                            int n_terms, const double *omega,
                            double c0, double c1,
                            const double *ak, const double *bk,
                            double *res) {
    double dt = tau[1] - tau[0];
    double *cc = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *ss = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *dc = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *ds = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    if (n_terms > 0 && (!cc || !ss || !dc || !ds)) {
        free(cc); free(ss); free(dc); free(ds);
        return -3;
    }
    for (int j = 0; j < n_terms; ++j) {
        cc[j] = cos(omega[j] * tau[0]);
        ss[j] = sin(omega[j] * tau[0]);
        dc[j] = cos(omega[j] * dt);
        ds[j] = sin(omega[j] * dt);
    }
    for (int i = 0; i < n; ++i) {
        double pred = c0 + c1 * tau[i];
        for (int j = 0; j < n_terms; ++j) {
            pred += ak[j] * cc[j] + bk[j] * ss[j];
            double nc = cc[j] * dc[j] - ss[j] * ds[j];
            ss[j] = ss[j] * dc[j] + cc[j] * ds[j];
            cc[j] = nc;
        }
        res[i] = y[i] - pred;
    }
    free(cc); free(ss); free(dc); free(ds);
    return 0;
}

/* Continuous golden-section search refining a discrete spectral peak frequency to sub-bin precision. */
static double golden_refine_freq(int n, double t0, double dt, const double *w_sig,
                                 double center_w, double half_span,
                                 double w_min, double w_max,
                                 int n_existing, const double *existing,
                                 int skip_idx, double min_sep) {
    double lo = center_w - half_span;
    double hi = center_w + half_span;
    if (lo < w_min) lo = w_min;
    if (hi > w_max) hi = w_max;
    for (int j = 0; j < n_existing; ++j) {
        if (j == skip_idx) continue;
        if (existing[j] < center_w && existing[j] + min_sep > lo) lo = existing[j] + min_sep;
        if (existing[j] > center_w && existing[j] - min_sep < hi) hi = existing[j] - min_sep;
    }
    if (hi <= lo) return center_w;

    const double inv_phi = 0.6180339887498949;
    double c_pt = hi - inv_phi * (hi - lo);
    double d_pt = lo + inv_phi * (hi - lo);
    double fc   = hann_power(n, t0, dt, w_sig, c_pt);
    double fd   = hann_power(n, t0, dt, w_sig, d_pt);
    for (int it = 0; it < 28; ++it) {
        if (fc > fd) {
            hi = d_pt; d_pt = c_pt; fd = fc;
            c_pt = hi - inv_phi * (hi - lo);
            fc   = hann_power(n, t0, dt, w_sig, c_pt);
        } else {
            lo = c_pt; c_pt = d_pt; fc = fd;
            d_pt = lo + inv_phi * (hi - lo);
            fd   = hann_power(n, t0, dt, w_sig, d_pt);
        }
    }
    return 0.5 * (lo + hi);
}

/* Iteratively extract harmonics per Cartesian axis via FFT + NAFF + joint least-squares relaxation. */
static int extract_axis_model(int n, const double *tau, const double *y,
                              const double *hann, int n_terms,
                              double *omega, double *c0, double *c1,
                              double *ak, double *bk) {
    int rc = -1;
    double *re    = (double *)malloc((size_t)n * sizeof(double));
    double *im    = (double *)malloc((size_t)n * sizeof(double));
    double *res   = (double *)malloc((size_t)n * sizeof(double));
    double *w_res = (double *)malloc((size_t)n * sizeof(double));
    if (!re || !im || !res || !w_res) {
        rc = -3;
        goto cleanup;
    }

    double dt      = tau[1] - tau[0];
    double dw_bin  = 2.0 * M_PI / ((double)n * dt);
    double min_sep = 0.72 * dw_bin; /* Prevents collinear normal-equation blow-up */
    double w_min   = 0.45 * dw_bin; /* Period <= ~66,700 yr (captures g5-g6 ~54 kyr) */
    double w_max   = 2.0 * M_PI / (0.55 * JULIAN_YEAR); /* Down to 0.55 yr (< Venus 0.615 yr, well below Nyquist 0.458 yr) */

    int bin_min = (int)ceil(w_min / dw_bin);
    if (bin_min < 1) bin_min = 1;
    int bin_max = (int)floor(w_max / dw_bin);
    if (bin_max >= n / 2) bin_max = n / 2 - 1;

    /* Remove initial linear trend */
    if (fit_least_squares(n, tau, y, 0, omega, c0, c1, ak, bk) != 0)
        goto cleanup;
    for (int i = 0; i < n; ++i) res[i] = y[i] - ((*c0) + (*c1) * tau[i]);

    for (int k = 0; k < n_terms; ++k) {
        for (int i = 0; i < n; ++i) {
            w_res[i] = res[i] * hann[i];
            re[i]    = w_res[i];
            im[i]    = 0.0;
        }
        if (gm_fft_radix2(n, re, im) != 0)
            goto cleanup;

        int best_bin = bin_min;
        double best_p = -1.0;
        for (int b = bin_min; b <= bin_max; ++b) {
            double wb = (double)b * dw_bin;
            int too_close = 0;
            for (int j = 0; j < k; ++j) {
                if (fabs(wb - omega[j]) < min_sep) { too_close = 1; break; }
            }
            if (too_close) continue;
            double p = re[b] * re[b] + im[b] * im[b];
            if (p > best_p) {
                best_p   = p;
                best_bin = b;
            }
        }

        omega[k] = golden_refine_freq(n, tau[0], dt, w_res,
                                      (double)best_bin * dw_bin, 1.25 * dw_bin,
                                      w_min, w_max, k, omega, -1, min_sep);

        if (fit_least_squares(n, tau, y, k + 1, omega, c0, c1, ak, bk) != 0 ||
            compute_residual(n, tau, y, k + 1, omega, *c0, *c1, ak, bk, res) != 0)
            goto cleanup;
    }

    /* Joint unweighted frequency relaxation passes (Gauss-Seidel): re-center
     * each frequency on the unweighted single-term residual to minimize L2/Max
     * error across the full span including endpoints */
    for (int pass = 0; pass < 2; ++pass) {
        for (int k = 0; k < n_terms; ++k) {
            double c = cos(omega[k] * tau[0]), s = sin(omega[k] * tau[0]);
            double dc = cos(omega[k] * dt),    ds = sin(omega[k] * dt);
            for (int i = 0; i < n; ++i) {
                w_res[i] = res[i] + ak[k] * c + bk[k] * s;
                double nc = c * dc - s * ds;
                s = s * dc + c * ds;
                c = nc;
            }
            double w_new = golden_refine_freq(n, tau[0], dt, w_res,
                                              omega[k], 0.35 * dw_bin,
                                              w_min, w_max, n_terms, omega, k, min_sep);
            /* Re-estimate (ak[k], bk[k]) and update residual in-place */
            double c2 = cos(w_new * tau[0]), s2 = sin(w_new * tau[0]);
            double dc2 = cos(w_new * dt),    ds2 = sin(w_new * dt);
            double cc_sum = 0.0, ss_sum = 0.0, cs_sum = 0.0, yc = 0.0, ys = 0.0;
            for (int i = 0; i < n; ++i) {
                double v = w_res[i];
                cc_sum += c2 * c2; ss_sum += s2 * s2; cs_sum += c2 * s2;
                yc += v * c2;      ys += v * s2;
                double nc = c2 * dc2 - s2 * ds2;
                s2 = s2 * dc2 + c2 * ds2;
                c2 = nc;
            }
            double det = cc_sum * ss_sum - cs_sum * cs_sum;
            if (det > 1e-12) {
                omega[k] = w_new;
                ak[k] = (yc * ss_sum - ys * cs_sum) / det;
                bk[k] = (cc_sum * ys - cs_sum * yc) / det;
                c2 = cos(w_new * tau[0]); s2 = sin(w_new * tau[0]);
                for (int i = 0; i < n; ++i) {
                    res[i] = w_res[i] - (ak[k] * c2 + bk[k] * s2);
                    double nc = c2 * dc2 - s2 * ds2;
                    s2 = s2 * dc2 + c2 * ds2;
                    c2 = nc;
                }
            }
        }
        if (fit_least_squares(n, tau, y, n_terms, omega, c0, c1, ak, bk) != 0 ||
            compute_residual(n, tau, y, n_terms, omega, *c0, *c1, ak, bk, res) != 0)
            goto cleanup;
    }

    rc = 0;
cleanup:
    free(re); free(im); free(res); free(w_res);
    return rc;
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/sun_poisson.bin";
    int n_terms          = DEFAULT_N_TERMS;
    if (argc > 3) {
        char *endptr = NULL;
        errno = 0;
        long val = strtol(argv[3], &endptr, 10);
        if (endptr == argv[3] || *endptr != '\0' || errno == ERANGE || val < 1 || val > 256) {
            fprintf(stderr, "Usage: gen_sun_poisson [de441.eph] [out.bin] [n_terms (1..256)]\n");
            return 1;
        }
        n_terms = (int)val;
    }

    int exit_code = 1;
    TeEph eph = {0};
    double *tau = NULL;
    double *hann = NULL;
    double *xyz[3] = {NULL, NULL, NULL};
    double *all_omega[3] = {NULL, NULL, NULL};
    double *all_ak[3] = {NULL, NULL, NULL};
    double *all_bk[3] = {NULL, NULL, NULL};

    if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
        fprintf(stderr, "Failed to open %s via te441\n", eph_path);
        goto cleanup;
    }

    tau  = (double *)malloc((size_t)N_FFT * sizeof(double));
    hann = (double *)malloc((size_t)N_FFT * sizeof(double));
    for (int a = 0; a < 3; ++a)
        xyz[a] = (double *)malloc((size_t)N_FFT * sizeof(double));
    if (!tau || !hann || !xyz[0] || !xyz[1] || !xyz[2]) {
        fprintf(stderr, "ERROR: out of memory allocating sample buffers\n");
        goto cleanup;
    }

    double t_start = eph.info.t_start;
    double t_end   = eph.info.t_end;
    double t_ref   = 2451545.0; /* J2000.0 */
    double dt      = (t_end - t_start) / (double)(N_FFT - 1);

    printf("Sampling %d epochs from %s (dt = %.2f d, Nyquist = %.2f d)...\n",
           N_FFT, eph_path, dt, 2.0 * dt);

    for (int i = 0; i < N_FFT; ++i) {
        double jed = t_start + (double)i * dt;
        tau[i]  = jed - t_ref;
        hann[i] = 0.5 * (1.0 - cos(2.0 * M_PI * (double)i / (double)(N_FFT - 1)));

        double pos[3];
        if (te_eval_body(&eph, TE_BODY_SUN, jed, pos, NULL) != 0) {
            fprintf(stderr, "DE441 read error at sample %d\n", i);
            goto cleanup;
        }
        xyz[0][i] = pos[0];
        xyz[1][i] = pos[1];
        xyz[2][i] = pos[2];
    }

    double all_c0[3] = { 0.0, 0.0, 0.0 };
    double all_c1[3] = { 0.0, 0.0, 0.0 };
    const char axis_names[3] = { 'X', 'Y', 'Z' };

    for (int a = 0; a < 3; ++a) {
        all_omega[a] = (double *)calloc((size_t)n_terms, sizeof(double));
        all_ak[a]    = (double *)calloc((size_t)n_terms, sizeof(double));
        all_bk[a]    = (double *)calloc((size_t)n_terms, sizeof(double));
        if (!all_omega[a] || !all_ak[a] || !all_bk[a]) {
            fprintf(stderr, "ERROR: out of memory allocating axis %c model\n", axis_names[a]);
            goto cleanup;
        }

        if (extract_axis_model(N_FFT, tau, xyz[a], hann, n_terms,
                               all_omega[a], &all_c0[a], &all_c1[a],
                               all_ak[a], all_bk[a]) != 0) {
            fprintf(stderr, "ERROR: harmonic extraction failed for axis %c\n", axis_names[a]);
            goto cleanup;
        }

        double max_amp = 0.0;
        for (int k = 0; k < n_terms; ++k) {
            double amp = hypot(all_ak[a][k], all_bk[a][k]);
            if (amp > max_amp) max_amp = amp;
        }
        printf("Fitted Axis %c (%d terms): c0=%.1f km, max_amp=%.1f km, top T=%.4f, %.4f, %.4f, %.4f yr\n",
               axis_names[a], n_terms, all_c0[a], max_amp,
               2.0 * M_PI / all_omega[a][0] / JULIAN_YEAR,
               (n_terms > 1) ? (2.0 * M_PI / all_omega[a][1] / JULIAN_YEAR) : 0.0,
               (n_terms > 2) ? (2.0 * M_PI / all_omega[a][2] / JULIAN_YEAR) : 0.0,
               (n_terms > 3) ? (2.0 * M_PI / all_omega[a][3] / JULIAN_YEAR) : 0.0);
    }

    /* Write binary file */
    if (te_ensure_parent_dirs(out_path) != 0) {
        fprintf(stderr, "ERROR: failed creating parent directories for %s\n", out_path);
        goto cleanup;
    }
    FILE *out = fopen(out_path, "wb");
    if (!out) {
        perror("Failed to open output binary");
        goto cleanup;
    }

    SunPoisHdr hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "SUN_POIS", 8);
    hdr.version    = 1u;
    hdr.n_terms    = (uint32_t)n_terms;
    hdr.t_start    = t_start;
    hdr.t_end      = t_end;
    hdr.t_ref      = t_ref;
    hdr.time_scale = SEC_PER_DAY;
    int wok = (fwrite(&hdr, sizeof(hdr), 1, out) == 1);

    for (int a = 0; a < 3 && wok; ++a) {
        double meta[2] = { all_c0[a], all_c1[a] };
        wok = (fwrite(meta, sizeof(double), 2, out) == 2 &&
               fwrite(all_omega[a], sizeof(double), (size_t)n_terms, out) == (size_t)n_terms &&
               fwrite(all_ak[a], sizeof(double), (size_t)n_terms, out) == (size_t)n_terms &&
               fwrite(all_bk[a], sizeof(double), (size_t)n_terms, out) == (size_t)n_terms);
    }
    if (fclose(out) != 0) wok = 0;
    if (!wok) {
        fprintf(stderr, "ERROR: write failed for %s\n", out_path);
        goto cleanup;
    }

    size_t file_bytes = sizeof(SunPoisHdr) +
                        3u * (2u + 3u * (size_t)n_terms) * sizeof(double);
    printf("Wrote %s (%zu bytes, %.2f KB)\n",
           out_path, file_bytes, (double)file_bytes / 1024.0);

    double rms_km = 0, max_km = 0, rms_as = 0, max_as = 0, rms_v = 0, max_v = 0, wj = 0;
    if (gm_verify_body_vs_eph(&eph, out_path, TE_BODY_SUN, VERIFY_EPOCHS,
                              &rms_km, &max_km, &rms_as, &max_as,
                              &rms_v, &max_v, &wj) != 0) {
        fprintf(stderr, "ERROR: verification failed for %s\n", out_path);
        goto cleanup;
    }

    printf("\nOff-grid verification (%d epochs vs %s via te441):\n", VERIFY_EPOCHS, eph_path);
    printf("  3D Position    : RMS = %8.1f km | Max = %8.1f km (at JED %.2f)\n",
           rms_km, max_km, wj);
    printf("  3D Velocity    : RMS = %.3e km/s | Max = %.3e km/s\n",
           rms_v, max_v);

    exit_code = 0;
cleanup:
    te_close(&eph);
    for (int a = 0; a < 3; ++a) {
        free(xyz[a]);
        free(all_omega[a]);
        free(all_ak[a]);
        free(all_bk[a]);
    }
    free(tau);
    free(hann);
    return exit_code;
}
