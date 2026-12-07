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
 * pack_te441.c
 * ============
 * Portable ISO C17 packer that combines all 13 standalone Chebyshev binaries +
 * 645 DE441 constants into <data_dir>/TE441c.bin ("TE441C\0\0"), and all 13
 * standalone Poisson binaries + 645 DE441 constants into <data_dir>/TE441p.bin
 * ("TE441P\0\0").
 *
 * Usage:
 *   pack_te441 [de441.eph] [data_dir]
 */

#if !defined(_WIN32)
  #ifndef _POSIX_C_SOURCE
    #define _POSIX_C_SOURCE 200809L
  #endif
  #ifndef _FILE_OFFSET_BITS
    #define _FILE_OFFSET_BITS 64
  #endif
#endif

#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "te441.h"
#include "te441_format.h"
#include "generators/gen_mkdir.h"

#define REC_DOUBLES 1018
#define REC_BYTES   (REC_DOUBLES * (int64_t)sizeof(double))

static void trim_right(char *s) {
    size_t n = strlen(s);
    while (n > 0 && isspace((unsigned char)s[n - 1])) s[--n] = '\0';
}

static int pack_one_bundle(int is_cheb_bundle, const char *data_dir, const char *out_name,
                           const double ss[3], double au_km, double emrat,
                           const TeConstEntry *consts, uint32_t n_consts) {
    char out_path[512];
    int out_n = snprintf(out_path, sizeof(out_path), "%s/%s", data_dir, out_name);
    if (out_n < 0 || (size_t)out_n >= sizeof(out_path)) {
        fprintf(stderr, "ERROR: output path too long for %s\n", out_name);
        return -1;
    }
    te_ensure_parent_dirs(out_path);
    uint64_t pos = 0;
    if (te_pack_bundle_files(is_cheb_bundle, data_dir, out_path, ss[0], ss[1],
                             au_km, emrat, consts, n_consts, &pos) != 0)
        return -1;
    printf("Packed %s (%llu bytes, %.2f MB / %.2f KB; %u entries, %u constants)\n",
           out_path, (unsigned long long)pos, (double)pos / (1024.0 * 1024.0),
           (double)pos / 1024.0, (unsigned)TE_N_SLOTS, (unsigned)n_consts);
    return 0;
}

int main(int argc, char **argv) {
    const char *eph_path = (argc > 1) ? argv[1] : "DE441.eph";
    const char *data_dir = (argc > 2) ? argv[2] : "data";

    /* Read JPL DE441.eph Records 0-1 to extract span, AU, EMRAT, and all 645
     * exact dynamical constants (first 400 names at byte 252, remainder at 2856). */
    FILE *fp = fopen(eph_path, "rb");
    if (!fp) { perror("open DE441.eph"); return 1; }
    unsigned char rec0[REC_BYTES];
    double cvals[REC_DOUBLES];
    if (fread(rec0, 1, REC_BYTES, fp) != REC_BYTES ||
        fread(cvals, sizeof(double), REC_DOUBLES, fp) != REC_DOUBLES) {
        fprintf(stderr, "Failed to read DE441 header\n");
        fclose(fp); return 1;
    }
    fclose(fp);

    double ss[3], au_km, emrat;
    int32_t ncon;
    memcpy(ss,     rec0 + 2652, 24);
    memcpy(&ncon,  rec0 + 2676, 4);
    memcpy(&au_km, rec0 + 2680, 8);
    memcpy(&emrat, rec0 + 2688, 8);

    if (ncon <= 0 || ncon > REC_DOUBLES) {
        fprintf(stderr, "ERROR: unexpected ncon=%d in %s\n", ncon, eph_path);
        return 1;
    }

    TeConstEntry *consts = (TeConstEntry *)calloc((size_t)ncon, sizeof(TeConstEntry));
    if (!consts) {
        fprintf(stderr, "ERROR: out of memory allocating %d constants\n", ncon);
        return 1;
    }
    for (int i = 0; i < ncon; ++i) {
        char nm[7];
        if (i < 400) memcpy(nm, rec0 + 252 + i * 6, 6);
        else         memcpy(nm, rec0 + 2856 + (i - 400) * 6, 6);
        nm[6] = '\0';
        trim_right(nm);
        memcpy(consts[i].name, nm, strlen(nm) + 1);
        consts[i].value = cvals[i];
    }

    int rc = 0;
    if (pack_one_bundle(1, data_dir, "TE441c.bin", ss, au_km, emrat, consts, (uint32_t)ncon) != 0) rc = 1;
    if (pack_one_bundle(0, data_dir, "TE441p.bin", ss, au_km, emrat, consts, (uint32_t)ncon) != 0) rc = 1;

    free(consts);
    return rc;
}
