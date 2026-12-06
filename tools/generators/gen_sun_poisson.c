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
  #define _FILE_OFFSET_BITS 64
#endif

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
  #include <direct.h>
#else
  #include <sys/stat.h>
  #include <sys/types.h>
#endif

#ifndef M_PI
  #define M_PI 3.14159265358979323846264338327950288
#endif

#define REC_DOUBLES     1018
#define REC_BYTES       (REC_DOUBLES * (int64_t)sizeof(double))
#define DE_SUN_INDEX    10
#define SEC_PER_DAY     86400.0
#define JULIAN_YEAR     365.25
#define N_FFT           131072 /* 2^17: dt ~ 83.6 d, Nyquist ~ 167.2 d */
#define DEFAULT_N_TERMS 64
#define VERIFY_EPOCHS   50000

typedef struct {
    char     magic[8];     /* "SUN_POIS" */
    uint32_t version;      /* 1 */
    uint32_t n_terms;      /* Harmonics per axis */
    uint32_t reserved;     /* 0 */
    uint32_t reserved2;    /* Explicit 8-byte alignment padding (0) */
    double   t_start;      /* Start JED (TDB) */
    double   t_end;        /* End JED (TDB) */
    double   t_ref;        /* Reference epoch JED (TDB) */
    double   time_scale;   /* Seconds per tau unit (86400.0 for days) */
} SunPoissonHeader;

_Static_assert(sizeof(SunPoissonHeader) == 56, "SunPoissonHeader must be 56 bytes");

/* Portable 64-bit file seek required for multi-GB JPL DE441.eph. */
static int seek64(FILE *fp, int64_t offset, int origin) {
#if defined(_WIN32)
    return _fseeki64(fp, offset, origin);
#else
    return fseeko(fp, (off_t)offset, origin);
#endif
}

/* Recursively create parent directories of the output path if missing. */
static void ensure_parent_dir(const char *path) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "%s", path);
    for (size_t i = strlen(buf); i > 0; --i) {
        if (buf[i - 1] == '/' || buf[i - 1] == '\\') {
            buf[i - 1] = '\0';
            if (buf[0] != '\0') {
#if defined(_WIN32)
                _mkdir(buf);
#else
                mkdir(buf, 0775);
#endif
            }
            break;
        }
    }
}

/* Evaluate one body or series from an already-loaded 32-day JPL DE441 record. */
static void eval_de441_sun(const double *rec, const int32_t ipt[3],
                           double granule, double jed,
                           double pos[3], double vel[3]) {
    int offset = ipt[0] - 1;
    int ncoeff = ipt[1];
    int nsub   = ipt[2];

    double dt      = jed - rec[0];
    double sub_len = granule / (double)nsub;
    int    sub_idx = (int)floor(dt / sub_len);
    if (sub_idx < 0) sub_idx = 0;
    if (sub_idx >= nsub) sub_idx = nsub - 1;

    double x         = (2.0 * (dt - sub_idx * sub_len) / sub_len) - 1.0;
    double vel_scale = 2.0 / (sub_len * SEC_PER_DAY);
    double two_x     = 2.0 * x;
    int    base      = offset + sub_idx * 3 * ncoeff;

    for (int axis = 0; axis < 3; ++axis) {
        const double *c = &rec[base + axis * ncoeff];
        double t0 = 1.0, t1 = x;
        double d0 = 0.0, d1 = 1.0;
        double p  = c[0] * t0 + ((ncoeff > 1) ? (c[1] * t1) : 0.0);
        double v  = (ncoeff > 1) ? (c[1] * d1) : 0.0;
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
        double ang = -2.0 * M_PI / (double)len;
        double wlen_r = cos(ang), wlen_i = sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            int half = len >> 1;
            for (int j = 0; j < half; ++j) {
                int u = i + j, v = u + half;
                double vr = re[v] * wr - im[v] * wi;
                double vi = re[v] * wi + im[v] * wr;
                re[v] = re[u] - vr; im[v] = im[u] - vi;
                re[u] += vr;        im[u] += vi;
                double nwr = wr * wlen_r - wi * wlen_i;
                wi = wr * wlen_i + wi * wlen_r;
                wr = nwr;
            }
        }
    }
}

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
static void compute_residual(int n, const double *tau, const double *y,
                             int n_terms, const double *omega,
                             double c0, double c1,
                             const double *ak, const double *bk,
                             double *res) {
    double dt = tau[1] - tau[0];
    double *cc = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *ss = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *dc = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
    double *ds = (n_terms > 0) ? (double *)malloc((size_t)n_terms * sizeof(double)) : NULL;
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
static void extract_axis_model(int n, const double *tau, const double *y,
                               const double *hann, int n_terms,
                               double *omega, double *c0, double *c1,
                               double *ak, double *bk) {
    double *re    = (double *)malloc((size_t)n * sizeof(double));
    double *im    = (double *)malloc((size_t)n * sizeof(double));
    double *res   = (double *)malloc((size_t)n * sizeof(double));
    double *w_res = (double *)malloc((size_t)n * sizeof(double));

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
    fit_least_squares(n, tau, y, 0, omega, c0, c1, ak, bk);
    for (int i = 0; i < n; ++i) res[i] = y[i] - ((*c0) + (*c1) * tau[i]);

    for (int k = 0; k < n_terms; ++k) {
        for (int i = 0; i < n; ++i) {
            w_res[i] = res[i] * hann[i];
            re[i]    = w_res[i];
            im[i]    = 0.0;
        }
        fft_radix2(n, re, im);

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

        fit_least_squares(n, tau, y, k + 1, omega, c0, c1, ak, bk);
        compute_residual(n, tau, y, k + 1, omega, *c0, *c1, ak, bk, res);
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
        fit_least_squares(n, tau, y, n_terms, omega, c0, c1, ak, bk);
        compute_residual(n, tau, y, n_terms, omega, *c0, *c1, ak, bk, res);
    }

    free(re); free(im); free(res); free(w_res);
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Poisson/sun_poisson.bin";
    int n_terms          = (argc > 3) ? atoi(argv[3]) : DEFAULT_N_TERMS;

    if (n_terms < 1 || n_terms > 256) {
        fprintf(stderr, "Usage: gen_sun_poisson [de441.eph] [out.bin] [n_terms (1..256)]\n");
        return 1;
    }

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

    int64_t max_rec    = (int64_t)llround((ss[1] - ss[0]) / ss[2]) - 1;
    int64_t cached_idx = -1;
    double  rec[REC_DOUBLES];

    double *tau  = (double *)malloc((size_t)N_FFT * sizeof(double));
    double *hann = (double *)malloc((size_t)N_FFT * sizeof(double));
    double *xyz[3];
    for (int a = 0; a < 3; ++a) {
        xyz[a] = (double *)malloc((size_t)N_FFT * sizeof(double));
    }

    double t_start = ss[0];
    double t_end   = ss[1];
    double t_ref   = 2451545.0; /* J2000.0 */
    double dt      = (t_end - t_start) / (double)(N_FFT - 1);

    printf("Sampling %d epochs from %s (dt = %.2f d, Nyquist = %.2f d)...\n",
           N_FFT, eph_path, dt, 2.0 * dt);

    for (int i = 0; i < N_FFT; ++i) {
        double jed = t_start + (double)i * dt;
        tau[i]  = jed - t_ref;
        hann[i] = 0.5 * (1.0 - cos(2.0 * M_PI * (double)i / (double)(N_FFT - 1)));

        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;

        if (rec_idx != cached_idx) {
            if (seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET) != 0 ||
                fread(rec, sizeof(double), REC_DOUBLES, fp) != REC_DOUBLES) {
                fprintf(stderr, "DE441 read error at sample %d\n", i);
                fclose(fp);
                return 1;
            }
            cached_idx = rec_idx;
        }

        double pos[3];
        eval_de441_sun(rec, ipt[DE_SUN_INDEX], ss[2], jed, pos, NULL);
        xyz[0][i] = pos[0];
        xyz[1][i] = pos[1];
        xyz[2][i] = pos[2];
    }

    double *all_omega[3], *all_ak[3], *all_bk[3];
    double all_c0[3] = { 0.0, 0.0, 0.0 };
    double all_c1[3] = { 0.0, 0.0, 0.0 };
    const char axis_names[3] = { 'X', 'Y', 'Z' };

    for (int a = 0; a < 3; ++a) {
        all_omega[a] = (double *)calloc((size_t)n_terms, sizeof(double));
        all_ak[a]    = (double *)calloc((size_t)n_terms, sizeof(double));
        all_bk[a]    = (double *)calloc((size_t)n_terms, sizeof(double));

        extract_axis_model(N_FFT, tau, xyz[a], hann, n_terms,
                           all_omega[a], &all_c0[a], &all_c1[a],
                           all_ak[a], all_bk[a]);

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
    ensure_parent_dir(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) {
        perror("Failed to open output binary");
        fclose(fp);
        return 1;
    }

    SunPoissonHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "SUN_POIS", 8);
    hdr.version    = 1u;
    hdr.n_terms    = (uint32_t)n_terms;
    hdr.reserved   = 0u;
    hdr.reserved2  = 0u;
    hdr.t_start    = t_start;
    hdr.t_end      = t_end;
    hdr.t_ref      = t_ref;
    hdr.time_scale = SEC_PER_DAY;
    fwrite(&hdr, sizeof(hdr), 1, out);

    for (int a = 0; a < 3; ++a) {
        double meta[2] = { all_c0[a], all_c1[a] };
        fwrite(meta, sizeof(double), 2, out);
        fwrite(all_omega[a], sizeof(double), (size_t)n_terms, out);
        fwrite(all_ak[a], sizeof(double), (size_t)n_terms, out);
        fwrite(all_bk[a], sizeof(double), (size_t)n_terms, out);
    }
    fclose(out);

    size_t file_bytes = sizeof(SunPoissonHeader) +
                        3u * (2u + 3u * (size_t)n_terms) * sizeof(double);
    printf("Wrote %s (%zu bytes, %.2f KB)\n",
           out_path, file_bytes, (double)file_bytes / 1024.0);

    /* Independent off-grid verification across VERIFY_EPOCHS evenly spaced epochs */
    double sq_axis[3] = { 0.0, 0.0, 0.0 };
    double mx_axis[3] = { 0.0, 0.0, 0.0 };
    double sq_pos3 = 0.0, mx_pos3 = 0.0;
    double sq_vel3 = 0.0, mx_vel3 = 0.0;
    double worst_jed = t_start;
    cached_idx = -1;

    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double frac = (double)i / (double)(VERIFY_EPOCHS - 1);
        double jed  = t_start + frac * (t_end - t_start);
        double t    = jed - t_ref;

        int64_t rec_idx = (int64_t)floor((jed - ss[0]) / ss[2]);
        if (rec_idx < 0) rec_idx = 0;
        if (rec_idx > max_rec) rec_idx = max_rec;
        if (rec_idx != cached_idx) {
            if (seek64(fp, (2 + rec_idx) * REC_BYTES, SEEK_SET) != 0 ||
                fread(rec, sizeof(double), REC_DOUBLES, fp) != REC_DOUBLES) {
                fprintf(stderr, "DE441 verification read error at %d\n", i);
                fclose(fp);
                return 1;
            }
            cached_idx = rec_idx;
        }

        double ref_p[3], ref_v[3];
        eval_de441_sun(rec, ipt[DE_SUN_INDEX], ss[2], jed, ref_p, ref_v);

        double dp2 = 0.0, dv2 = 0.0;
        for (int a = 0; a < 3; ++a) {
            double p = all_c0[a] + all_c1[a] * t;
            double v = all_c1[a];
            for (int k = 0; k < n_terms; ++k) {
                double w  = all_omega[a][k];
                double ph = w * t;
                double c  = cos(ph);
                double s  = sin(ph);
                double ak = all_ak[a][k];
                double bk = all_bk[a][k];
                p += ak * c + bk * s;
                v += w * (-ak * s + bk * c);
            }
            v /= SEC_PER_DAY;
            double ep = fabs(p - ref_p[a]);
            double ev = fabs(v - ref_v[a]);
            sq_axis[a] += ep * ep;
            if (ep > mx_axis[a]) mx_axis[a] = ep;
            dp2 += ep * ep;
            dv2 += ev * ev;
        }
        sq_pos3 += dp2;
        sq_vel3 += dv2;
        double dp = sqrt(dp2);
        double dv = sqrt(dv2);
        if (dp > mx_pos3) { mx_pos3 = dp; worst_jed = jed; }
        if (dv > mx_vel3) mx_vel3 = dv;
    }

    fclose(fp);

    printf("\nOff-grid verification (%d epochs vs %s):\n", VERIFY_EPOCHS, eph_path);
    for (int a = 0; a < 3; ++a) {
        printf("  Axis %c         : RMS = %8.1f km | Max = %8.1f km\n",
               axis_names[a], sqrt(sq_axis[a] / VERIFY_EPOCHS), mx_axis[a]);
    }
    printf("  3D Position    : RMS = %8.1f km | Max = %8.1f km (at JED %.2f)\n",
           sqrt(sq_pos3 / VERIFY_EPOCHS), mx_pos3, worst_jed);
    printf("  3D Velocity    : RMS = %.3e km/s | Max = %.3e km/s\n",
           sqrt(sq_vel3 / VERIFY_EPOCHS), mx_vel3);

    for (int a = 0; a < 3; ++a) {
        free(xyz[a]);
        free(all_omega[a]);
        free(all_ak[a]);
        free(all_bk[a]);
    }
    free(tau);
    free(hann);
    return 0;
}
