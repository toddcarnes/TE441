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

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "te441.h"
#include "te441_format.h"
#include "generators/gen_mkdir.h"

static int pack_one_bundle(int is_cheb_bundle, const char *data_dir, const char *out_name,
                           double t_start, double t_end, double au_km, double emrat,
                           const TeConstEntry *consts, uint32_t n_consts) {
    char out_path[512];
    int out_n = snprintf(out_path, sizeof(out_path), "%s/%s", data_dir, out_name);
    if (out_n < 0 || (size_t)out_n >= sizeof(out_path)) {
        fprintf(stderr, "ERROR: output path too long for %s\n", out_name);
        return -1;
    }
    if (te_ensure_parent_dirs(out_path) != 0) {
        fprintf(stderr, "ERROR: failed creating parent directories for %s\n", out_path);
        return -1;
    }
    uint64_t pos = 0;
    if (te_pack_bundle_files(is_cheb_bundle, data_dir, out_path, t_start, t_end,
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

    /* Open DE441.eph (or any compatible DE4xx / TE441 bundle) via te441 to
     * extract span, AU, EMRAT, and all dynamical constants dynamically. */
    TeEph eph = {0};
    if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
        fprintf(stderr, "ERROR: failed to open %s via te441\n", eph_path);
        return 1;
    }

    size_t ncon = te_const_count(&eph);
    if (ncon == 0) {
        fprintf(stderr, "ERROR: no embedded constants found in %s\n", eph_path);
        te_close(&eph);
        return 1;
    }

    TeConstEntry *consts = (TeConstEntry *)calloc(ncon, sizeof(TeConstEntry));
    if (!consts) {
        fprintf(stderr, "ERROR: out of memory allocating %zu constants\n", ncon);
        te_close(&eph);
        return 1;
    }
    for (size_t i = 0; i < ncon; ++i) {
        const TeConstEntry *ce = te_const_at(&eph, i);
        if (ce) consts[i] = *ce;
    }

    int rc = 0;
    if (pack_one_bundle(1, data_dir, "TE441c.bin", eph.info.t_start, eph.info.t_end,
                        eph.info.au_km, eph.info.emrat, consts, (uint32_t)ncon) != 0) rc = 1;
    if (pack_one_bundle(0, data_dir, "TE441p.bin", eph.info.t_start, eph.info.t_end,
                        eph.info.au_km, eph.info.emrat, consts, (uint32_t)ncon) != 0) rc = 1;

    free(consts);
    te_close(&eph);
    return rc;
}
