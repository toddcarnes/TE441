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
#include "generators/gen_mkdir.h"

#define REC_DOUBLES 1018
#define REC_BYTES   (REC_DOUBLES * (int64_t)sizeof(double))
#define N_SLOTS     13

typedef enum {
    TE_FMT_CHEB_3D    = 1,
    TE_FMT_CHEB_2D    = 2,
    TE_FMT_POIS_OUTER = 3,
    TE_FMT_POIS_INNER = 4,
    TE_FMT_POIS_SUN   = 5,
    TE_FMT_POIS_MOON  = 6,
    TE_FMT_POIS_NUT   = 7,
    TE_FMT_POIS_LIBR  = 8
} TeFormatKind;

_Static_assert(sizeof(TeContainerHeader) == 64, "TeContainerHeader must be 64 bytes");
_Static_assert(sizeof(TeTocEntry) == 32, "TeTocEntry must be 32 bytes");
_Static_assert(sizeof(TeConstEntry) == 16, "TeConstEntry must be 16 bytes");

typedef struct {
    uint32_t    body_id;
    uint32_t    format_kind;
    char        magic[9];
    const char *rel_path;
} PackSpec;

static int seek64(FILE *fp, int64_t off, int origin) {
#if defined(_WIN32)
    return _fseeki64(fp, off, origin);
#else
    return fseeko(fp, (off_t)off, origin);
#endif
}

static int64_t tell64(FILE *fp) {
#if defined(_WIN32)
    return _ftelli64(fp);
#else
    return (int64_t)ftello(fp);
#endif
}

static void trim_right(char *s) {
    size_t n = strlen(s);
    while (n > 0 && isspace((unsigned char)s[n - 1])) s[--n] = '\0';
}

/* Round `v` up to the next 8-byte boundary so embedded doubles stay aligned. */
static uint64_t align8(uint64_t v) {
    return (v + 7ULL) & ~7ULL;
}

/*
 * Assemble one combined TE441 container (`TE441c.bin` or `TE441p.bin`):
 *   [ 64 B TeContainerHeader ]
 *   [ 13 * 32 B TeTocEntry ]
 *   [ n_consts * 16 B TeConstEntry ]
 *   [ 0..7 B zero padding to 8-byte alignment ]
 *   [ 13 verbatim standalone .bin payloads, each 8-byte aligned ]
 *
 * Pass 1 validates every input file's 8-byte magic and computes TOC offsets.
 * Pass 2 writes the header, TOC, constants table, and streams each payload in
 * 4 MB chunks so packing the ~670 MB Chebyshev bundle uses minimal RAM.
 */
static int pack_bundle(const char *data_dir, const char *out_name, const char bundle_magic[8],
                       const PackSpec specs[N_SLOTS],
                       const double ss[3], double au_km, double emrat,
                       const TeConstEntry *consts, uint32_t n_consts) {
    TeTocEntry toc[N_SLOTS];
    memset(toc, 0, sizeof(toc));

    uint64_t const_off = sizeof(TeContainerHeader) + (uint64_t)N_SLOTS * sizeof(TeTocEntry);
    uint64_t cur_off   = align8(const_off + (uint64_t)n_consts * sizeof(TeConstEntry));
    char full_path[512];

    for (int i = 0; i < N_SLOTS; ++i) {
        int n = snprintf(full_path, sizeof(full_path), "%s/%s", data_dir, specs[i].rel_path);
        if (n < 0 || (size_t)n >= sizeof(full_path)) {
            fprintf(stderr, "ERROR: path too long for %s\n", specs[i].rel_path);
            return -1;
        }
        FILE *in = fopen(full_path, "rb");
        if (!in) { fprintf(stderr, "ERROR: cannot open %s\n", full_path); return -1; }
        char magic[8];
        if (fread(magic, 1, 8, in) != 8 || memcmp(magic, specs[i].magic, 8) != 0) {
            fprintf(stderr, "ERROR: magic mismatch in %s\n", full_path);
            fclose(in); return -1;
        }
        if (seek64(in, 0, SEEK_END) != 0) {
            fprintf(stderr, "ERROR: seek failed in %s\n", full_path);
            fclose(in); return -1;
        }
        int64_t sz = tell64(in);
        fclose(in);
        if (sz <= 0) { fprintf(stderr, "ERROR: invalid size in %s\n", full_path); return -1; }

        toc[i].body_id     = specs[i].body_id;
        toc[i].format_kind = specs[i].format_kind;
        memcpy(toc[i].payload_magic, magic, 8);
        toc[i].byte_offset = cur_off;
        toc[i].byte_size   = (uint64_t)sz;
        cur_off = align8(cur_off + (uint64_t)sz);
    }

    TeContainerHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, bundle_magic, 8);
    hdr.version      = 1u;
    hdr.flags        = 1u;
    hdr.n_entries    = (uint32_t)N_SLOTS;
    hdr.n_constants  = n_consts;
    hdr.const_offset = const_off;
    hdr.t_start      = ss[0];
    hdr.t_end        = ss[1];
    hdr.au_km        = au_km;
    hdr.emrat        = emrat;

    char out_path[512];
    int out_n = snprintf(out_path, sizeof(out_path), "%s/%s", data_dir, out_name);
    if (out_n < 0 || (size_t)out_n >= sizeof(out_path)) {
        fprintf(stderr, "ERROR: output path too long for %s\n", out_name);
        return -1;
    }
    te_ensure_parent_dirs(out_path);
    FILE *out = fopen(out_path, "wb");
    if (!out) { perror("open output bundle"); return -1; }

    if (fwrite(&hdr, sizeof(hdr), 1, out) != 1 ||
        fwrite(toc, sizeof(TeTocEntry), N_SLOTS, out) != N_SLOTS ||
        fwrite(consts, sizeof(TeConstEntry), n_consts, out) != n_consts) {
        fprintf(stderr, "ERROR: failed writing header/TOC/constants to %s\n", out_path);
        fclose(out); return -1;
    }

    int64_t pos_i = tell64(out);
    if (pos_i < 0) { fclose(out); return -1; }
    uint64_t pos = (uint64_t)pos_i;
    const size_t BUF_SZ = 4u * 1024u * 1024u;
    unsigned char *buf = (unsigned char *)malloc(BUF_SZ);
    if (!buf) { fclose(out); return -1; }

    for (int i = 0; i < N_SLOTS; ++i) {
        while (pos < toc[i].byte_offset) {
            if (fputc(0, out) == EOF) {
                fprintf(stderr, "ERROR: padding write failed for %s\n", out_path);
                free(buf); fclose(out); return -1;
            }
            pos++;
        }
        snprintf(full_path, sizeof(full_path), "%s/%s", data_dir, specs[i].rel_path);
        FILE *in = fopen(full_path, "rb");
        if (!in) { free(buf); fclose(out); return -1; }
        uint64_t rem = toc[i].byte_size;
        while (rem > 0) {
            size_t chunk = (rem > BUF_SZ) ? BUF_SZ : (size_t)rem;
            if (fread(buf, 1, chunk, in) != chunk || fwrite(buf, 1, chunk, out) != chunk) {
                fprintf(stderr, "ERROR: copy failed for %s\n", full_path);
                fclose(in); free(buf); fclose(out); return -1;
            }
            rem -= chunk;
            pos += chunk;
        }
        fclose(in);
    }

    free(buf);
    if (fclose(out) != 0) {
        perror("close output bundle");
        return -1;
    }
    printf("Packed %s (%llu bytes, %.2f MB / %.2f KB; %u entries, %u constants)\n",
           out_path, (unsigned long long)pos, (double)pos / (1024.0 * 1024.0),
           (double)pos / 1024.0, (unsigned)N_SLOTS, (unsigned)n_consts);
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

    const PackSpec cheb_specs[N_SLOTS] = {
        {  0u, TE_FMT_CHEB_3D, "MERCCHEB", "Chebyshev/mercury.bin"   },
        {  1u, TE_FMT_CHEB_3D, "VENUCHEB", "Chebyshev/venus.bin"     },
        {  2u, TE_FMT_CHEB_3D, "EMB_CHEB", "Chebyshev/emb.bin"       },
        {  3u, TE_FMT_CHEB_3D, "MARSCHEB", "Chebyshev/mars.bin"      },
        {  4u, TE_FMT_CHEB_3D, "JUPTCHEB", "Chebyshev/jupiter.bin"   },
        {  5u, TE_FMT_CHEB_3D, "SATRCHEB", "Chebyshev/saturn.bin"    },
        {  6u, TE_FMT_CHEB_3D, "URANCHEB", "Chebyshev/uranus.bin"    },
        {  7u, TE_FMT_CHEB_3D, "NEPTCHEB", "Chebyshev/neptune.bin"   },
        {  8u, TE_FMT_CHEB_3D, "PLUTCHEB", "Chebyshev/pluto.bin"     },
        {  9u, TE_FMT_CHEB_3D, "MOONCHEB", "Chebyshev/moon.bin"      },
        { 10u, TE_FMT_CHEB_3D, "SUN_CHEB", "Chebyshev/sun.bin"       },
        { 11u, TE_FMT_CHEB_2D, "NUT_CHEB", "Chebyshev/nutation.bin"  },
        { 12u, TE_FMT_CHEB_3D, "LIBRCHEB", "Chebyshev/libration.bin" }
    };

    const PackSpec pois_specs[N_SLOTS] = {
        {  0u, TE_FMT_POIS_INNER, "MERCPOIS", "Poisson/mercury_poisson.bin"   },
        {  1u, TE_FMT_POIS_INNER, "VENUPOIS", "Poisson/venus_poisson.bin"     },
        {  2u, TE_FMT_POIS_INNER, "EMB_POIS", "Poisson/emb_poisson.bin"       },
        {  3u, TE_FMT_POIS_INNER, "MARSPOIS", "Poisson/mars_poisson.bin"      },
        {  4u, TE_FMT_POIS_OUTER, "JUPTPOIS", "Poisson/jupiter_poisson.bin"   },
        {  5u, TE_FMT_POIS_OUTER, "SATRPOIS", "Poisson/saturn_poisson.bin"    },
        {  6u, TE_FMT_POIS_OUTER, "URANPOIS", "Poisson/uranus_poisson.bin"    },
        {  7u, TE_FMT_POIS_OUTER, "NEPTPOIS", "Poisson/neptune_poisson.bin"   },
        {  8u, TE_FMT_POIS_OUTER, "PLUTPOIS", "Poisson/pluto_poisson.bin"     },
        {  9u, TE_FMT_POIS_MOON,  "MOONPOIS", "Poisson/moon_poisson.bin"      },
        { 10u, TE_FMT_POIS_SUN,   "SUN_POIS", "Poisson/sun_poisson.bin"       },
        { 11u, TE_FMT_POIS_NUT,   "NUT_POIS", "Poisson/nutation_poisson.bin"  },
        { 12u, TE_FMT_POIS_LIBR,  "LIBRPOIS", "Poisson/libration_poisson.bin" }
    };

    const char magic_c[8] = { 'T','E','4','4','1','C','\0','\0' };
    const char magic_p[8] = { 'T','E','4','4','1','P','\0','\0' };

    int rc = 0;
    if (pack_bundle(data_dir, "TE441c.bin", magic_c, cheb_specs, ss, au_km, emrat, consts, (uint32_t)ncon) != 0) rc = 1;
    if (pack_bundle(data_dir, "TE441p.bin", magic_p, pois_specs, ss, au_km, emrat, consts, (uint32_t)ncon) != 0) rc = 1;

    free(consts);
    return rc;
}
