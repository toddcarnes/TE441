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
 * build_sun_cheb.c
 * ================
 * Standalone C17 builder that sweeps segmented Chebyshev configurations
 * (block_days, n_coeff) for the Sun's Solar System Barycentric (SSB) ICRF
 * position (km) against de441.eph, reports size vs. accuracy, and writes the
 * smallest sub-km sun.bin file.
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

#define REC_DOUBLES       1018
#define REC_BYTES         (REC_DOUBLES * (int64_t)sizeof(double))
#define DE_SUN_INDEX      10
#define TARGET_MAX_ERR_KM 1.0
#define MAX_COEFF         64

typedef struct {
    uint32_t n_coeff;
    double   block_days;
} FitCandidate;

static const FitCandidate CANDIDATES[] = {
    { 12,  64.0 },
    { 14,  96.0 },
    { 14, 128.0 },
    { 15, 128.0 },
    { 15, 160.0 },
    { 16, 128.0 },
    { 16, 160.0 },
    { 16, 192.0 },
    { 17, 160.0 },
    { 17, 192.0 },
    { 17, 224.0 },
    { 18, 192.0 },
    { 18, 224.0 },
    { 18, 256.0 },
    { 19, 224.0 },
    { 19, 256.0 },
    { 19, 288.0 },
    { 19, 320.0 },
    { 20, 256.0 },
    { 20, 288.0 },
    { 20, 320.0 },
};

typedef struct {
    char     magic[8];   /* "SUN_CHEB" */
    uint32_t version;    /* 1 */
    uint32_t n_blocks;   /* Number of Chebyshev time blocks */
    uint32_t n_coeff;    /* Number of Chebyshev coefficients per axis */
    uint32_t reserved;   /* 0 */
    double   t_start;    /* Start JED (TDB) */
    double   t_end;      /* End JED (TDB) */
    double   block_days; /* Duration of each block in days */
} SunChebHeader;

typedef struct {
    FILE    *fp;
    double   ss[3];
    int32_t  ipt[12][3];
    int64_t  max_rec;
    int64_t  cached_idx;
    double   rec[REC_DOUBLES];
} De441Reader;

/* Portable 64-bit file seek required for multi-GB JPL DE441.eph. */
static int seek64(FILE *fp, int64_t offset, int origin) {
#if defined(_WIN32)
    return _fseeki64(fp, offset, origin);
#else
    return fseeko(fp, (off_t)offset, origin);
#endif
}

/* Open JPL DE441.eph and parse Record 0 span (ss[3]) and body ipt[] pointer. */
static int de441_open(De441Reader *r, const char *path) {
    memset(r, 0, sizeof(*r));
    r->cached_idx = -1;

    r->fp = fopen(path, "rb");
    if (!r->fp) {
        perror("Failed to open DE441 file");
        return -1;
    }

    if (seek64(r->fp, 2652, SEEK_SET) != 0 ||
        fread(r->ss, sizeof(double), 3, r->fp) != 3 ||
        seek64(r->fp, 20, SEEK_CUR) != 0 ||
        fread(r->ipt, sizeof(int32_t), 36, r->fp) != 36) {
        fprintf(stderr, "Failed to read DE441 header\n");
        fclose(r->fp);
        return -1;
    }

    if (r->ss[2] <= 0.0 || r->ss[1] <= r->ss[0]) {
        fprintf(stderr, "Invalid DE441 time span\n");
        fclose(r->fp);
        return -1;
    }

    if (r->ipt[DE_SUN_INDEX][0] < 3 ||
        r->ipt[DE_SUN_INDEX][1] < 1 ||
        r->ipt[DE_SUN_INDEX][2] < 1) {
        fprintf(stderr, "Invalid DE441 Sun IPT parameters (%d, %d, %d)\n",
                r->ipt[DE_SUN_INDEX][0],
                r->ipt[DE_SUN_INDEX][1],
                r->ipt[DE_SUN_INDEX][2]);
        fclose(r->fp);
        return -1;
    }

    r->max_rec = (int64_t)llround((r->ss[1] - r->ss[0]) / r->ss[2]) - 1;
    return 0;
}

/* Close the open JPL DE441 file handle and clear reader state. */
static void de441_close(De441Reader *r) {
    if (!r) return;
    if (r->fp) {
        fclose(r->fp);
        r->fp = NULL;
    }
}

/* Fetch the cached 32-day DE441 record and evaluate the target via Chebyshev recurrence. */
static int de441_sun_pos_km(De441Reader *r, double jed, double pos_km[3]) {
    int64_t rec_idx = (int64_t)floor((jed - r->ss[0]) / r->ss[2]);
    if (rec_idx < 0) rec_idx = 0;
    if (rec_idx > r->max_rec) rec_idx = r->max_rec;

    if (rec_idx != r->cached_idx) {
        if (seek64(r->fp, (2 + rec_idx) * REC_BYTES, SEEK_SET) != 0 ||
            fread(r->rec, sizeof(double), REC_DOUBLES, r->fp) != REC_DOUBLES) {
            return -1;
        }
        r->cached_idx = rec_idx;
    }

    int offset = r->ipt[DE_SUN_INDEX][0] - 1;
    int ncoeff = r->ipt[DE_SUN_INDEX][1];
    int nsub   = r->ipt[DE_SUN_INDEX][2];

    double dt      = jed - r->rec[0];
    double sub_len = r->ss[2] / (double)nsub;
    int    sub_idx = (int)floor(dt / sub_len);
    if (sub_idx < 0) sub_idx = 0;
    if (sub_idx >= nsub) sub_idx = nsub - 1;

    double x = (2.0 * (dt - sub_idx * sub_len) / sub_len) - 1.0;
    if (x < -1.0) x = -1.0;
    if (x >  1.0) x =  1.0;

    double two_x = 2.0 * x;
    int base = offset + sub_idx * 3 * ncoeff;

    for (int axis = 0; axis < 3; ++axis) {
        const double *c = &r->rec[base + axis * ncoeff];
        double t0 = 1.0, t1 = x;
        double p = c[0] * t0 + ((ncoeff > 1) ? (c[1] * t1) : 0.0);
        for (int k = 2; k < ncoeff; ++k) {
            double tk = two_x * t1 - t0;
            p += c[k] * tk;
            t0 = t1;
            t1 = tk;
        }
        pos_km[axis] = p;
    }

    return 0;
}

/* Evaluate a 1D Chebyshev series of n terms at normalized coordinate x in [-1, 1]. */
static double cheb_eval_1d(const double *c, uint32_t n, double x) {
    if (n == 0) return 0.0;
    if (n == 1) return c[0];
    double b_k2 = 0.0;
    double b_k1 = 0.0;
    double two_x = 2.0 * x;
    for (uint32_t k = n - 1; k >= 1; --k) {
        double b_k = c[k] + two_x * b_k1 - b_k2;
        b_k2 = b_k1;
        b_k1 = b_k;
    }
    return c[0] + x * b_k1 - b_k2;
}

/* Project one time segment of DE441 onto n_coeff Chebyshev polynomials via Gauss-Chebyshev DCT. */
static int fit_cheb_block(De441Reader *r, double t0, double block_days,
                          uint32_t n_coeff, double out_xyz[3][MAX_COEFF]) {
    double nodes[MAX_COEFF];
    double dct[MAX_COEFF][MAX_COEFF];
    double samples[3][MAX_COEFF];

    for (uint32_t j = 0; j < n_coeff; ++j) {
        double theta = M_PI * ((double)j + 0.5) / (double)n_coeff;
        nodes[j] = cos(theta);
        for (uint32_t k = 0; k < n_coeff; ++k) {
            dct[k][j] = cos((double)k * theta);
        }

        double jed = t0 + 0.5 * (nodes[j] + 1.0) * block_days;
        if (jed < r->ss[0]) jed = r->ss[0];
        if (jed > r->ss[1]) jed = r->ss[1];

        double p[3] = { 0.0, 0.0, 0.0 };
        if (de441_sun_pos_km(r, jed, p) != 0) return -1;
        samples[0][j] = p[0];
        samples[1][j] = p[1];
        samples[2][j] = p[2];
    }

    double scale = 2.0 / (double)n_coeff;
    for (int axis = 0; axis < 3; ++axis) {
        for (uint32_t k = 0; k < n_coeff; ++k) {
            double sum = 0.0;
            for (uint32_t j = 0; j < n_coeff; ++j) {
                sum += samples[axis][j] * dct[k][j];
            }
            out_xyz[axis][k] = (k == 0) ? (0.5 * scale * sum) : (scale * sum);
        }
    }
    return 0;
}

/* Build the full 30,000-year segmented Chebyshev coefficient table across all blocks. */
static double *build_fit_table(De441Reader *r, double block_days, uint32_t n_coeff,
                               uint32_t *out_n_blocks) {
    double total_days = r->ss[1] - r->ss[0];
    uint32_t n_blocks = (uint32_t)ceil(total_days / block_days);
    if (n_blocks < 1) n_blocks = 1;

    size_t total_coeffs = (size_t)n_blocks * 3 * (size_t)n_coeff;
    double *coeffs = (double *)malloc(total_coeffs * sizeof(double));
    if (!coeffs) return NULL;

    for (uint32_t b = 0; b < n_blocks; ++b) {
        double t0 = r->ss[0] + (double)b * block_days;
        double cur_days = block_days;
        if (t0 + cur_days > r->ss[1]) {
            cur_days = r->ss[1] - t0;
        }

        double axis_c[3][MAX_COEFF];
        if (fit_cheb_block(r, t0, cur_days, n_coeff, axis_c) != 0) {
            free(coeffs);
            return NULL;
        }

        size_t base = (size_t)b * 3 * (size_t)n_coeff;
        for (int axis = 0; axis < 3; ++axis) {
            memcpy(&coeffs[base + (size_t)axis * (size_t)n_coeff],
                   axis_c[axis],
                   (size_t)n_coeff * sizeof(double));
        }
    }

    *out_n_blocks = n_blocks;
    return coeffs;
}

/* Independently verify the fitted Chebyshev table against DE441.eph over off-grid epochs. */
static int measure_fit_error(De441Reader *r, const double *coeffs,
                             uint32_t n_blocks, double block_days, uint32_t n_coeff,
                             uint32_t n_check, double *out_rms_km, double *out_max_km) {
    double total_days = r->ss[1] - r->ss[0];
    double max_err_km = 0.0;
    double sum_sq_err = 0.0;
    uint32_t valid_samples = 0;

    for (uint32_t i = 0; i < n_check; ++i) {
        double frac = (n_check > 1) ? ((double)i / (double)(n_check - 1)) : 0.0;
        double jed = r->ss[0] + frac * total_days;

        double ref_pos[3];
        if (de441_sun_pos_km(r, jed, ref_pos) != 0) return -1;

        uint32_t b = (uint32_t)floor((jed - r->ss[0]) / block_days);
        if (b >= n_blocks) b = n_blocks - 1;
        double t0 = r->ss[0] + (double)b * block_days;
        double cur_days = block_days;
        if (t0 + cur_days > r->ss[1]) cur_days = r->ss[1] - t0;
        double x = 2.0 * (jed - t0) / cur_days - 1.0;
        if (x < -1.0) x = -1.0;
        if (x >  1.0) x =  1.0;

        size_t base = (size_t)b * 3 * (size_t)n_coeff;
        double dx = cheb_eval_1d(&coeffs[base + 0 * (size_t)n_coeff], n_coeff, x) - ref_pos[0];
        double dy = cheb_eval_1d(&coeffs[base + 1 * (size_t)n_coeff], n_coeff, x) - ref_pos[1];
        double dz = cheb_eval_1d(&coeffs[base + 2 * (size_t)n_coeff], n_coeff, x) - ref_pos[2];

        double err_km = sqrt(dx * dx + dy * dy + dz * dz);
        if (err_km > max_err_km) max_err_km = err_km;
        sum_sq_err += err_km * err_km;
        ++valid_samples;
    }

    *out_rms_km = (valid_samples > 0) ? sqrt(sum_sq_err / (double)valid_samples) : -1.0;
    *out_max_km = max_err_km;
    return 0;
}

/* Write the 48-byte SUN_CHEB header and Chebyshev coefficient table to disk. */
static int write_sun_bin(const char *out_path, De441Reader *r, const double *coeffs,
                         uint32_t n_blocks, uint32_t n_coeff, double block_days) {
    SunChebHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "SUN_CHEB", 8);
    hdr.version    = 1;
    hdr.n_blocks   = n_blocks;
    hdr.n_coeff    = n_coeff;
    hdr.reserved   = 0;
    hdr.t_start    = r->ss[0];
    hdr.t_end      = r->ss[1];
    hdr.block_days = block_days;

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) {
        fprintf(stderr, "Error: cannot open %s for writing\n", out_path);
        return -1;
    }

    size_t total_coeffs = (size_t)n_blocks * 3 * (size_t)n_coeff;
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(coeffs, sizeof(double), total_coeffs, out);
    fclose(out);

    printf("Wrote %s (%.2f MB) with block_days=%.2f, n_coeff=%u, n_blocks=%u\n",
           out_path,
           (double)(sizeof(hdr) + total_coeffs * sizeof(double)) / (1024.0 * 1024.0),
           block_days, n_coeff, n_blocks);
    return 0;
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Chebyshev/sun.bin";

    De441Reader r;
    if (de441_open(&r, eph_path) != 0) {
        return 1;
    }

    const uint32_t n_check = 20000;
    const size_t n_cand = sizeof(CANDIDATES) / sizeof(CANDIDATES[0]);

    double *best_coeffs = NULL;
    uint32_t best_blocks = 0;
    uint32_t best_coeff = 0;
    double best_days = 0.0;
    double best_size_mb = 1e30;

    printf("Sweeping Sun Chebyshev candidates against %.2f .. %.2f:\n",
           r.ss[0], r.ss[1]);
    printf("  %6s  %8s  %8s  %9s  %12s  %12s  %s\n",
           "n_coeff", "days", "blocks", "size_MB", "RMS_km", "MAX_km", "status");

    for (size_t i = 0; i < n_cand; ++i) {
        uint32_t nc = CANDIDATES[i].n_coeff;
        double bd   = CANDIDATES[i].block_days;
        uint32_t nb = 0;

        double *c = build_fit_table(&r, bd, nc, &nb);
        if (!c) {
            fprintf(stderr, "Error: fitting or allocation failed for n_coeff=%u, days=%.1f\n", nc, bd);
            continue;
        }

        double rms = 0.0, max_e = 0.0;
        if (measure_fit_error(&r, c, nb, bd, nc, n_check, &rms, &max_e) != 0) {
            fprintf(stderr, "Error: sample evaluation failed for n_coeff=%u, days=%.1f\n", nc, bd);
            free(c);
            continue;
        }

        double size_mb = (double)(sizeof(SunChebHeader) +
                                  (size_t)nb * 3 * (size_t)nc * sizeof(double)) /
                         (1024.0 * 1024.0);

        int sub_km = (max_e < TARGET_MAX_ERR_KM);
        printf("  %7u  %8.1f  %8u  %9.2f  %12.6f  %12.6f  %s\n",
               nc, bd, nb, size_mb, rms, max_e, sub_km ? "SUB-KM OK" : "TOO LARGE");

        if (sub_km && size_mb < best_size_mb) {
            free(best_coeffs);
            best_coeffs  = c;
            best_blocks  = nb;
            best_coeff   = nc;
            best_days    = bd;
            best_size_mb = size_mb;
        } else {
            free(c);
        }
    }

    if (best_coeffs) {
        write_sun_bin(out_path, &r, best_coeffs, best_blocks, best_coeff, best_days);
        free(best_coeffs);
    } else {
        fprintf(stderr, "No candidate met < %.3f km max error.\n", TARGET_MAX_ERR_KM);
    }

    de441_close(&r);
    return best_coeffs ? 0 : 1;
}