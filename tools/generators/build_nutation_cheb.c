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
 * build_nutation_cheb.c
 * =====================
 * Standalone C17 builder that benchmarks (block_days, n_coeff) against
 * DE441.eph ipt[11] (Earth Nutations: dpsi, deps in rad) across the full
 * 30,000-year span to find the smallest file achieving < 0.0005" (0.5 mas)
 * Max error, generates data/Chebyshev/nutation.bin ("NUT_CHEB"), and
 * verifies directly against DE441.eph across 50,000 off-grid epochs.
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

#ifndef M_PI
  #define M_PI 3.14159265358979323846264338327950288
#endif

#define REC_DOUBLES     1018
#define REC_BYTES       (REC_DOUBLES * (int64_t)sizeof(double))
#define DE_NUT_INDEX    11
#define SEC_PER_DAY     86400.0
#define RAD_TO_ARCSEC   206264.806247096355
#define SWEEP_EPOCHS    20000
#define VERIFY_EPOCHS   50000
#define TARGET_MAX_AS   0.00040 /* Strict 0.40 mas sweep margin for < 0.50 mas on 50k */
#define MAX_COEFF       32

typedef struct {
    char     magic[8];   /* "NUT_CHEB" */
    uint32_t version;    /* 1 */
    uint32_t n_blocks;
    uint32_t n_coeff;
    uint32_t reserved;   /* 0 */
    double   t_start;
    double   t_end;
    double   block_days;
} NutChebHeader;

_Static_assert(sizeof(NutChebHeader) == 48, "NutChebHeader must be 48 bytes");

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
    double dt = jed - d->rec[0];
    double sub_len = d->ss[2] / (double)nsub;
    int sub_idx = (int)floor(dt / sub_len);
    if (sub_idx < 0) sub_idx = 0;
    if (sub_idx >= nsub) sub_idx = nsub - 1;
    double x = (2.0 * (dt - sub_idx * sub_len) / sub_len) - 1.0;
    if (x < -1.0) x = -1.0;
    if (x > 1.0) x = 1.0;
    double vscale = 2.0 / (sub_len * SEC_PER_DAY);
    double two_x = 2.0 * x;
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

/* Project one time segment of DE441 onto n_coeff Chebyshev polynomials via Gauss-Chebyshev DCT. */
static void fit_block_cheb(De441Nut *d, double t0, double t1, int n_coeff, double *out_2nc) {
    double fvals[2][MAX_COEFF];
    double half = 0.5 * (t1 - t0), mid = 0.5 * (t0 + t1);
    for (int j = 0; j < n_coeff; ++j) {
        double x = cos(M_PI * ((double)j + 0.5) / (double)n_coeff);
        double jed = mid + half * x;
        double v[2];
        de441_nut_eval(d, jed, v, NULL);
        fvals[0][j] = v[0];
        fvals[1][j] = v[1];
    }
    double scale = 2.0 / (double)n_coeff;
    for (int a = 0; a < 2; ++a) {
        for (int k = 0; k < n_coeff; ++k) {
            double sum = 0.0;
            for (int j = 0; j < n_coeff; ++j) {
                sum += fvals[a][j] * cos(M_PI * (double)k * ((double)j + 0.5) / (double)n_coeff);
            }
            out_2nc[a * n_coeff + k] = (k == 0) ? (0.5 * scale * sum) : (scale * sum);
        }
    }
}

/* Evaluate the fitted Chebyshev table (position/angle and optional scaled rate) at jed. */
static void eval_block_cheb(const double *c_2nc, int n_coeff, double t0, double t1,
                            double jed, double val[2], double rate[2]) {
    double span = t1 - t0;
    double x = (2.0 * (jed - t0) / span) - 1.0;
    if (x < -1.0) x = -1.0;
    if (x > 1.0) x = 1.0;
    double two_x = 2.0 * x;
    double vscale = 2.0 / (span * SEC_PER_DAY);
    for (int a = 0; a < 2; ++a) {
        const double *c = &c_2nc[a * n_coeff];
        double t0v = 1.0, t1v = x, d0 = 0.0, d1 = 1.0;
        double p = c[0] + c[1] * x, v = c[1];
        for (int k = 2; k < n_coeff; ++k) {
            double tk = two_x * t1v - t0v;
            double dk = 2.0 * t1v + two_x * d1 - d0;
            p += c[k] * tk; v += c[k] * dk;
            t0v = t1v; t1v = tk; d0 = d1; d1 = dk;
        }
        val[a] = p;
        if (rate) rate[a] = v * vscale;
    }
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Chebyshev/nutation.bin";

    De441Nut d;
    memset(&d, 0, sizeof(d));
    d.cached = -1;
    d.fp = fopen(eph_path, "rb");
    if (!d.fp) { perror("open DE441.eph"); return 1; }
    int32_t ipt_all[12][3];
    seek64(d.fp, 2652, SEEK_SET);
    fread(d.ss, sizeof(double), 3, d.fp);
    seek64(d.fp, 20, SEEK_CUR);
    fread(ipt_all, sizeof(int32_t), 36, d.fp);
    memcpy(d.ipt, ipt_all[DE_NUT_INDEX], 12);
    d.max_rec = (int64_t)llround((d.ss[1] - d.ss[0]) / d.ss[2]) - 1;

    double t_start = d.ss[0], t_end = d.ss[1], span = t_end - t_start;

    /* Step 1: Benchmark sweep across block_days and n_coeff */
    const double block_cands[] = { 16.0, 24.0, 32.0, 48.0, 64.0, 96.0, 128.0 };
    double best_bd = 0.0;
    int best_nc = 0;
    size_t best_bytes = (size_t)-1;

    printf("Sweeping Nutation Chebyshev (target Max < %.4f\" on %d epochs)...\n",
           TARGET_MAX_AS, SWEEP_EPOCHS);
    for (size_t bi = 0; bi < sizeof(block_cands)/sizeof(block_cands[0]); ++bi) {
        double bd = block_cands[bi];
        uint32_t nb = (uint32_t)ceil(span / bd);
        for (int nc = 8; nc <= 30; nc += 2) {
            size_t sz = sizeof(NutChebHeader) + (size_t)nb * 2u * (size_t)nc * sizeof(double);
            if (sz >= best_bytes) continue;
            double max_as = 0.0;
            int64_t last_blk = -1;
            double cblk[2 * MAX_COEFF];
            double bt0 = 0.0, bt1 = 0.0;
            for (int i = 0; i < SWEEP_EPOCHS; ++i) {
                double jed = t_start + (((double)i + 0.3719) / (double)SWEEP_EPOCHS) * span;
                int64_t blk = (int64_t)floor((jed - t_start) / bd);
                if (blk < 0) blk = 0;
                if (blk >= (int64_t)nb) blk = (int64_t)nb - 1;
                if (blk != last_blk) {
                    bt0 = t_start + (double)blk * bd;
                    bt1 = bt0 + bd; if (bt1 > t_end) bt1 = t_end;
                    fit_block_cheb(&d, bt0, bt1, nc, cblk);
                    last_blk = blk;
                }
                double rv[2], fv[2];
                de441_nut_eval(&d, jed, rv, NULL);
                eval_block_cheb(cblk, nc, bt0, bt1, jed, fv, NULL);
                double err = hypot(fv[0] - rv[0], fv[1] - rv[1]) * RAD_TO_ARCSEC;
                if (err > max_as) max_as = err;
            }
            if (max_as < TARGET_MAX_AS) {
                /* Try nc - 1 for even smaller size */
                for (int nc_try = nc - 1; nc_try <= nc; ++nc_try) {
                    if (nc_try < 6) continue;
                    size_t sz2 = sizeof(NutChebHeader) + (size_t)nb * 2u * (size_t)nc_try * sizeof(double);
                    if (sz2 >= best_bytes) continue;
                    double max2 = 0.0;
                    last_blk = -1;
                    for (int i = 0; i < SWEEP_EPOCHS; ++i) {
                        double jed = t_start + (((double)i + 0.3719) / (double)SWEEP_EPOCHS) * span;
                        int64_t blk = (int64_t)floor((jed - t_start) / bd);
                        if (blk < 0) blk = 0;
                        if (blk >= (int64_t)nb) blk = (int64_t)nb - 1;
                        if (blk != last_blk) {
                            bt0 = t_start + (double)blk * bd;
                            bt1 = bt0 + bd; if (bt1 > t_end) bt1 = t_end;
                            fit_block_cheb(&d, bt0, bt1, nc_try, cblk);
                            last_blk = blk;
                        }
                        double rv[2], fv[2];
                        de441_nut_eval(&d, jed, rv, NULL);
                        eval_block_cheb(cblk, nc_try, bt0, bt1, jed, fv, NULL);
                        double err = hypot(fv[0] - rv[0], fv[1] - rv[1]) * RAD_TO_ARCSEC;
                        if (err > max2) max2 = err;
                    }
                    if (max2 < TARGET_MAX_AS && sz2 < best_bytes) {
                        best_bytes = sz2; best_bd = bd; best_nc = nc_try;
                        printf("  NEW BEST: bd=%5.1f d, nc=%2d -> %7.2f MB, sweep Max=%.6f\"\n",
                               bd, nc_try, (double)sz2 / (1024.0 * 1024.0), max2);
                    }
                }
                break;
            }
        }
    }

    if (best_nc == 0) {
        fprintf(stderr, "No configuration met target!\n");
        fclose(d.fp); return 1;
    }

    /* Step 2: Build full nutation.bin */
    uint32_t n_blocks = (uint32_t)ceil(span / best_bd);
    printf("\nBuilding %s: %u blocks x %.1f d, n_coeff=%d (%.2f MB)...\n",
           out_path, n_blocks, best_bd, best_nc, (double)best_bytes / (1024.0 * 1024.0));

    double *all_c = (double *)malloc((size_t)n_blocks * 2u * (size_t)best_nc * sizeof(double));
    if (!all_c) { fprintf(stderr, "OOM\n"); fclose(d.fp); return 1; }
    for (uint32_t b = 0; b < n_blocks; ++b) {
        double bt0 = t_start + (double)b * best_bd;
        double bt1 = bt0 + best_bd;
        if (bt1 > t_end) bt1 = t_end;
        fit_block_cheb(&d, bt0, bt1, best_nc, &all_c[(size_t)b * 2u * (size_t)best_nc]);
    }

    NutChebHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "NUT_CHEB", 8);
    hdr.version    = 1u;
    hdr.n_blocks   = n_blocks;
    hdr.n_coeff    = (uint32_t)best_nc;
    hdr.reserved   = 0u;
    hdr.t_start    = t_start;
    hdr.t_end      = t_end;
    hdr.block_days = best_bd;

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("open out"); free(all_c); fclose(d.fp); return 1; }
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(all_c, sizeof(double), (size_t)n_blocks * 2u * (size_t)best_nc, out);
    fclose(out);

    /* Step 3: Direct 50,000-epoch off-grid verification vs DE441.eph */
    double sum_e2 = 0.0, max_e = 0.0, worst_jed = t_start;
    double sum_r2 = 0.0, max_r = 0.0;
    for (int i = 0; i < VERIFY_EPOCHS; ++i) {
        double jed = (i == 0) ? t_start : ((i == VERIFY_EPOCHS - 1) ? t_end :
                     t_start + (((double)i + 0.3719) / (double)VERIFY_EPOCHS) * span);
        uint32_t b = (uint32_t)floor((jed - t_start) / best_bd);
        if (b >= n_blocks) b = n_blocks - 1;
        double bt0 = t_start + (double)b * best_bd;
        double bt1 = bt0 + best_bd; if (bt1 > t_end) bt1 = t_end;
        double rv[2], rr[2], fv[2], fr[2];
        de441_nut_eval(&d, jed, rv, rr);
        eval_block_cheb(&all_c[(size_t)b * 2u * (size_t)best_nc], best_nc, bt0, bt1, jed, fv, fr);
        double e = hypot(fv[0] - rv[0], fv[1] - rv[1]) * RAD_TO_ARCSEC;
        double r = hypot(fr[0] - rr[0], fr[1] - rr[1]) * RAD_TO_ARCSEC;
        sum_e2 += e * e; if (e > max_e) { max_e = e; worst_jed = jed; }
        sum_r2 += r * r; if (r > max_r) max_r = r;
    }

    printf("Wrote %s (%zu bytes, %.2f MB)\n", out_path, best_bytes, (double)best_bytes / (1024.0 * 1024.0));
    printf("50,000-epoch verification vs DE441.eph:\n");
    printf("  Nutation Error : RMS = %.6f\" (%.4f mas) | Max = %.6f\" (%.4f mas) at JED %.2f\n",
           sqrt(sum_e2 / VERIFY_EPOCHS), sqrt(sum_e2 / VERIFY_EPOCHS) * 1000.0,
           max_e, max_e * 1000.0, worst_jed);
    printf("  Rate Error     : RMS = %.3e \"/s | Max = %.3e \"/s\n",
           sqrt(sum_r2 / VERIFY_EPOCHS), max_r);

    free(all_c);
    fclose(d.fp);
    return 0;
}
