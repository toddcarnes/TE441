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
 * build_moon_cheb.c
 * =================
 * Standalone C17 builder that sweeps segmented Chebyshev configurations
 * (block_days, n_coeff) for the Moon (DE441 ipt[9], Geocentric ICRF J2000.0)
 * against DE441.eph, reports size vs. accuracy, writes the smallest < 1.0 km
 * max-error moon.bin, and independently verifies it across 50,000 off-grid
 * epochs vs. DE441.eph.
 *
 * Usage:
 *   build_moon_cheb [de441.eph] [out_moon.bin]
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
#define DE_MOON_INDEX     9
#define SEC_PER_DAY       86400.0
#define TARGET_MAX_ERR_KM 0.85 /* Margin on 20k sweep to guarantee < 1.0 km on 50k */
#define MAX_COEFF         36
#define VERIFY_EPOCHS     50000

typedef struct {
    uint32_t n_coeff;
    double   block_days;
} FitCandidate;

/* Sweep sparser n_coeff/days ratios (0.60..0.90) for true minimum size strictly < 0.85 km Max */
static const FitCandidate CANDIDATES[] = {
    { 11, 12.0 },
    { 12, 14.0 },
    { 13, 16.0 },
    { 14, 16.0 },
    { 15, 18.0 },
    { 16, 20.0 },
    { 17, 22.0 },
    { 18, 24.0 },
    { 19, 24.0 },
    { 20, 26.0 },
    { 20, 28.0 },
    { 21, 28.0 },
    { 22, 28.0 },
    { 22, 32.0 },
    { 23, 32.0 },
    { 24, 32.0 },
    { 25, 32.0 },
    { 26, 32.0 },
    { 26, 36.0 },
    { 28, 36.0 },
    { 28, 40.0 },
    { 30, 40.0 },
    { 32, 44.0 }
};

typedef struct {
    char     magic[8];   /* "MOONCHEB" */
    uint32_t version;    /* 1 */
    uint32_t n_blocks;
    uint32_t n_coeff;
    uint32_t reserved;   /* 0 */
    double   t_start;
    double   t_end;
    double   block_days;
} MoonChebHeader;

_Static_assert(sizeof(MoonChebHeader) == 48, "MoonChebHeader must be 48 bytes");

typedef struct {
    FILE    *fp;
    double   ss[3];
    double   emrat;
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
    int32_t ncon = 0;
    double au = 0.0;
    if (seek64(r->fp, 2652, SEEK_SET) != 0 ||
        fread(r->ss, sizeof(double), 3, r->fp) != 3 ||
        fread(&ncon, sizeof(int32_t), 1, r->fp) != 1 ||
        fread(&au, sizeof(double), 1, r->fp) != 1 ||
        fread(&r->emrat, sizeof(double), 1, r->fp) != 1 ||
        fread(r->ipt, sizeof(int32_t), 36, r->fp) != 36) {
        fprintf(stderr, "Failed to read DE441 header\n");
        fclose(r->fp);
        return -1;
    }
    r->max_rec = (int64_t)llround((r->ss[1] - r->ss[0]) / r->ss[2]) - 1;
    return 0;
}

/* Close the open JPL DE441 file handle and clear reader state. */
static void de441_close(De441Reader *r) {
    if (r && r->fp) {
        fclose(r->fp);
        r->fp = NULL;
    }
}

/* Fetch the cached 32-day DE441 record and evaluate the target via Chebyshev recurrence. */
static int de441_moon_state(De441Reader *r, double jed, double pos[3], double vel[3]) {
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

    int offset = r->ipt[DE_MOON_INDEX][0] - 1;
    int ncoeff = r->ipt[DE_MOON_INDEX][1];
    int nsub   = r->ipt[DE_MOON_INDEX][2];

    double dt      = jed - r->rec[0];
    double sub_len = r->ss[2] / (double)nsub;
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
        const double *c = &r->rec[base + axis * ncoeff];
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
    return 0;
}

/* Build the full 30,000-year segmented Chebyshev coefficient table across all blocks. */
static double *build_fit_table(De441Reader *r, double block_days, uint32_t n_coeff,
                               uint32_t *out_n_blocks) {
    double total_days = r->ss[1] - r->ss[0];
    uint32_t n_blocks = (uint32_t)ceil(total_days / block_days);
    if (n_blocks < 1) n_blocks = 1;

    size_t total_coeffs = (size_t)n_blocks * 3u * (size_t)n_coeff;
    double *coeffs = (double *)malloc(total_coeffs * sizeof(double));
    if (!coeffs) return NULL;

    double dct[MAX_COEFF][MAX_COEFF];
    double nodes[MAX_COEFF];
    for (uint32_t j = 0; j < n_coeff; ++j) {
        uint32_t jj = n_coeff - 1u - j;
        double theta = M_PI * ((double)jj + 0.5) / (double)n_coeff;
        nodes[j] = cos(theta);
        for (uint32_t k = 0; k < n_coeff; ++k) {
            dct[k][j] = cos((double)k * theta);
        }
    }
    double scale = 2.0 / (double)n_coeff;

    for (uint32_t b = 0; b < n_blocks; ++b) {
        double t0       = r->ss[0] + (double)b * block_days;
        double cur_days = block_days;
        if (t0 + cur_days > r->ss[1]) cur_days = r->ss[1] - t0;

        double samples[3][MAX_COEFF];
        for (uint32_t j = 0; j < n_coeff; ++j) {
            double jed = t0 + 0.5 * (nodes[j] + 1.0) * cur_days;
            if (jed < r->ss[0]) jed = r->ss[0];
            if (jed > r->ss[1]) jed = r->ss[1];
            double p[3];
            if (de441_moon_state(r, jed, p, NULL) != 0) {
                free(coeffs);
                return NULL;
            }
            samples[0][j] = p[0];
            samples[1][j] = p[1];
            samples[2][j] = p[2];
        }

        size_t base = (size_t)b * 3u * (size_t)n_coeff;
        for (int axis = 0; axis < 3; ++axis) {
            double *out_c = &coeffs[base + (size_t)axis * (size_t)n_coeff];
            for (uint32_t k = 0; k < n_coeff; ++k) {
                double sum = 0.0;
                for (uint32_t j = 0; j < n_coeff; ++j) {
                    sum += samples[axis][j] * dct[k][j];
                }
                out_c[k] = (k == 0) ? (0.5 * scale * sum) : (scale * sum);
            }
        }
    }

    *out_n_blocks = n_blocks;
    return coeffs;
}

/* Evaluate the fitted Chebyshev table (position/angle and optional scaled rate) at jed. */
static void eval_fit(const double *coeffs, double t_start, double t_end,
                     uint32_t n_blocks, double block_days, uint32_t n_coeff,
                     double jed, double pos[3], double vel[3]) {
    uint32_t b = (uint32_t)floor((jed - t_start) / block_days);
    if (b >= n_blocks) b = n_blocks - 1u;

    double t0       = t_start + (double)b * block_days;
    double cur_days = block_days;
    if (t0 + cur_days > t_end) cur_days = t_end - t0;

    double x = 2.0 * (jed - t0) / cur_days - 1.0;
    if (x < -1.0) x = -1.0;
    if (x >  1.0) x =  1.0;

    double two_x     = 2.0 * x;
    double vel_scale = 2.0 / (cur_days * SEC_PER_DAY);
    size_t base      = (size_t)b * 3u * (size_t)n_coeff;

    for (int axis = 0; axis < 3; ++axis) {
        const double *c = &coeffs[base + (size_t)axis * (size_t)n_coeff];
        double t0_p = 1.0, t1_p = x;
        double d0_p = 0.0, d1_p = 1.0;
        double p = c[0] * t0_p + c[1] * t1_p;
        double v = c[1] * d1_p;
        for (uint32_t k = 2; k < n_coeff; ++k) {
            double tk = two_x * t1_p - t0_p;
            double dk = 2.0 * t1_p + two_x * d1_p - d0_p;
            p += c[k] * tk;
            v += c[k] * dk;
            t0_p = t1_p; t1_p = tk;
            d0_p = d1_p; d1_p = dk;
        }
        pos[axis] = p;
        if (vel) vel[axis] = v * vel_scale;
    }
}

/* Independently verify the fitted Chebyshev table against DE441.eph over off-grid epochs. */
static int verify_fit(De441Reader *r, const double *coeffs,
                      uint32_t n_blocks, double block_days, uint32_t n_coeff,
                      uint32_t n_check,
                      double *rms_km, double *max_km,
                      double *rms_arcsec, double *max_arcsec,
                      double *rms_vel, double *max_vel,
                      double *worst_jed) {
    double total_days = r->ss[1] - r->ss[0];
    double sum_p2 = 0.0, mx_p = 0.0;
    double sum_a2 = 0.0, mx_a = 0.0;
    double sum_v2 = 0.0, mx_v = 0.0;
    double wj = r->ss[0];

    for (uint32_t i = 0; i < n_check; ++i) {
        double jed;
        if (i == 0)                 jed = r->ss[0];
        else if (i == n_check - 1u) jed = r->ss[1];
        else                        jed = r->ss[0] + (((double)i + 0.3719) / (double)n_check) * total_days;

        double rp[3], rv[3], fp[3], fv[3];
        if (de441_moon_state(r, jed, rp, rv) != 0) return -1;
        eval_fit(coeffs, r->ss[0], r->ss[1], n_blocks, block_days, n_coeff, jed, fp, fv);

        double dp2 = 0.0, dv2 = 0.0;
        for (int a = 0; a < 3; ++a) {
            double dp = fp[a] - rp[a];
            double dv = fv[a] - rv[a];
            dp2 += dp * dp;
            dv2 += dv * dv;
        }
        double dp = sqrt(dp2), dv = sqrt(dv2);
        sum_p2 += dp2; if (dp > mx_p) { mx_p = dp; wj = jed; }
        sum_v2 += dv2; if (dv > mx_v) mx_v = dv;

        double cx  = rp[1]*fp[2] - rp[2]*fp[1];
        double cy  = rp[2]*fp[0] - rp[0]*fp[2];
        double cz  = rp[0]*fp[1] - rp[1]*fp[0];
        double ang = atan2(sqrt(cx*cx + cy*cy + cz*cz),
                           rp[0]*fp[0] + rp[1]*fp[1] + rp[2]*fp[2]) * 206264.80624709636;
        sum_a2 += ang * ang;
        if (ang > mx_a) mx_a = ang;
    }

    *rms_km     = sqrt(sum_p2 / (double)n_check);
    *max_km     = mx_p;
    *rms_arcsec = sqrt(sum_a2 / (double)n_check);
    *max_arcsec = mx_a;
    *rms_vel    = sqrt(sum_v2 / (double)n_check);
    *max_vel    = mx_v;
    *worst_jed  = wj;
    return 0;
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *out_path = (argc > 2) ? argv[2] : "data/Chebyshev/moon.bin";

    De441Reader r;
    if (de441_open(&r, eph_path) != 0) return 1;

    printf("DE441 Moon ipt[9]: offset=%d, ncoeff=%d, nsub=%d (EMRAT=%.16f)\n",
           r.ipt[DE_MOON_INDEX][0], r.ipt[DE_MOON_INDEX][1], r.ipt[DE_MOON_INDEX][2], r.emrat);
    printf("Sweeping Geocentric Moon Chebyshev candidates against [%.2f, %.2f]:\n", r.ss[0], r.ss[1]);
    printf("  %7s  %8s  %8s  %9s  %10s  %10s  %s\n",
           "n_coeff", "days", "blocks", "size_MB", "RMS_km", "MAX_km", "status");

    const size_t n_cand = sizeof(CANDIDATES) / sizeof(CANDIDATES[0]);
    double *best_coeffs = NULL;
    uint32_t best_blocks = 0, best_coeff = 0;
    double best_days = 0.0, best_size_mb = 1e30;

    for (size_t i = 0; i < n_cand; ++i) {
        uint32_t nc = CANDIDATES[i].n_coeff;
        double   bd = CANDIDATES[i].block_days;
        uint32_t nb = 0;

        double *c = build_fit_table(&r, bd, nc, &nb);
        if (!c) continue;

        double rms_km = 0.0, max_km = 0.0, rms_as = 0.0, max_as = 0.0, rms_v = 0.0, max_v = 0.0, wj = 0.0;
        if (verify_fit(&r, c, nb, bd, nc, 20000, &rms_km, &max_km, &rms_as, &max_as, &rms_v, &max_v, &wj) != 0) {
            free(c);
            continue;
        }

        double size_mb = (double)(sizeof(MoonChebHeader) + (size_t)nb * 3u * (size_t)nc * sizeof(double)) / (1024.0 * 1024.0);
        int ok = (max_km < TARGET_MAX_ERR_KM);
        printf("  %7u  %8.1f  %8u  %9.2f  %10.5f  %10.5f  %s\n",
               nc, bd, nb, size_mb, rms_km, max_km, ok ? "SUB-KM OK" : "TOO LARGE");

        if (ok && size_mb < best_size_mb) {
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

    if (!best_coeffs) {
        fprintf(stderr, "No candidate achieved < %.3f km max error.\n", TARGET_MAX_ERR_KM);
        de441_close(&r);
        return 1;
    }

    MoonChebHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "MOONCHEB", 8);
    hdr.version    = 1u;
    hdr.n_blocks   = best_blocks;
    hdr.n_coeff    = best_coeff;
    hdr.reserved   = 0u;
    hdr.t_start    = r.ss[0];
    hdr.t_end      = r.ss[1];
    hdr.block_days = best_days;

    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) {
        perror("Failed to open output file");
        free(best_coeffs);
        de441_close(&r);
        return 1;
    }
    size_t total_coeffs = (size_t)best_blocks * 3u * (size_t)best_coeff;
    fwrite(&hdr, sizeof(hdr), 1, out);
    fwrite(best_coeffs, sizeof(double), total_coeffs, out);
    fclose(out);

    size_t total_bytes = sizeof(hdr) + total_coeffs * sizeof(double);
    printf("\nWrote %s (%zu bytes, %.2f MB): %u blocks x %.1f d, n_coeff=%u (deg %u)\n",
           out_path, total_bytes, (double)total_bytes / (1024.0 * 1024.0),
           best_blocks, best_days, best_coeff, best_coeff - 1u);

    double rms_km = 0.0, max_km = 0.0, rms_as = 0.0, max_as = 0.0, rms_v = 0.0, max_v = 0.0, wj = 0.0;
    verify_fit(&r, best_coeffs, best_blocks, best_days, best_coeff, VERIFY_EPOCHS,
               &rms_km, &max_km, &rms_as, &max_as, &rms_v, &max_v, &wj);
    printf("\nVerified %u epochs vs %s:\n", VERIFY_EPOCHS, eph_path);
    printf("  Position Error : RMS = %.6f km    | Max = %.6f km (at JED %.2f)\n", rms_km, max_km, wj);
    printf("  Angular Error  : RMS = %.6f\"     | Max = %.6f\"\n", rms_as, max_as);
    printf("  Velocity Error : RMS = %.3e km/s | Max = %.3e km/s\n", rms_v, max_v);

    free(best_coeffs);
    de441_close(&r);
    return 0;
}
