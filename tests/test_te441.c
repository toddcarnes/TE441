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
 * test_te441.c
 * ============
 * Portable ISO C17 CTest verification suite for the te441 universal reader
 * and de441_constants library.
 *
 * Always runs (CI & any fresh clone, using committed data/TE441p.bin):
 *   1. API guard checks, NaN/domain bounds, and PLEPH/NAIF ID converters.
 *   2. Bit-exact parity of all 645 constants between de441_constants and TE441p.bin.
 *   3. Evaluation of all 15 targets + te_eval_relative() at endpoints & J2000.0.
 *   4. Analytical-vs-finite-difference velocity/rate checks across all formats.
 *
 * Automatically runs when present locally (e.g. developer machine with full data):
 *   5. Bit-exact constant parity vs. DE441.eph and TE441c.bin (645/645).
 *   6. Bit-exact parity across all 26 standalone .bin files vs. TE441c/TE441p.
 *   7. Direct 5,000-epoch accuracy verification of TE441c & TE441p vs. DE441.eph.
 */

#include "de441_constants.h"
#include "te441.h"
#include "te441_format.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define SEC_PER_DAY   86400.0
#define RAD_TO_ARCSEC 206264.806247096355

static int fail_count = 0;

/* Record an assertion failure and continue so all failures are reported. */
static void check(int cond, const char *msg) {
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        fail_count++;
    }
}

static int file_exists(const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    fclose(fp);
    return 1;
}

static void join_path(char *out, size_t cap, const char *base, const char *rel) {
    snprintf(out, cap, "%s/%s", base, rel);
}

/* Return the 3D Euclidean distance between two vectors (km or rad). */
static double vec3_dist(const double a[3], const double b[3]) {
    double d0 = a[0] - b[0], d1 = a[1] - b[1], d2 = a[2] - b[2];
    return sqrt(d0 * d0 + d1 * d1 + d2 * d2);
}

static int vec3_finite(const double v[3]) {
    return isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]);
}

/* Compute the angle (in arcseconds) between two 3D direction vectors via
 * atan2(||a x b||, a . b), which stays numerically accurate down to sub-mas. */
static double ang_err_as(const double r_ref[3], const double r_est[3]) {
    double cx = r_ref[1] * r_est[2] - r_ref[2] * r_est[1];
    double cy = r_ref[2] * r_est[0] - r_ref[0] * r_est[2];
    double cz = r_ref[0] * r_est[1] - r_ref[1] * r_est[0];
    double cross = sqrt(cx * cx + cy * cy + cz * cz);
    double dot = r_ref[0] * r_est[0] + r_ref[1] * r_est[1] + r_ref[2] * r_est[2];
    return atan2(cross, dot) * RAD_TO_ARCSEC;
}

static unsigned char *read_entire_file(const char *path, size_t *out_len) {
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long sz = ftell(fp);
    if (sz <= 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    unsigned char *buf = (unsigned char *)malloc((size_t)sz);
    if (!buf) { fclose(fp); return NULL; }
    if (fread(buf, 1, (size_t)sz, fp) != (size_t)sz) { free(buf); fclose(fp); return NULL; }
    fclose(fp);
    *out_len = (size_t)sz;
    return buf;
}

/* Negative tests for malformed/corrupt container, payload, and JPL headers
 * via te_open_memory() (zero temp files). */
static void test_malformed_inputs(const char *valid_tep_path) {
    TeEph bad = {0};

    /* Read valid TE441p header + TOC as a template */
    FILE *fp = fopen(valid_tep_path, "rb");
    if (!fp) { check(0, "open TE441p for malformed test template"); return; }
    TeContainerHeader hdr;
    TeTocEntry toc[13];
    int ok_read = (fread(&hdr, sizeof(hdr), 1, fp) == 1 &&
                   fread(toc, sizeof(TeTocEntry), 13, fp) == 13);
    fclose(fp);
    check(ok_read, "read TE441p template header/TOC");
    if (!ok_read) return;

    /* 1. Overflow in const_offset + n_constants * 16 */
    {
        unsigned char buf[sizeof(TeContainerHeader) + 13 * sizeof(TeTocEntry)];
        TeContainerHeader h = hdr;
        h.const_offset = UINT64_MAX - 8ULL;
        h.n_constants = 10u;
        memcpy(buf, &h, sizeof(h));
        memcpy(buf + sizeof(h), toc, sizeof(toc));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) < 0,
              "reject const_offset uint64 overflow");
        te_close(&bad);
    }

    /* 2. Overflow in toc[0].byte_offset + byte_size */
    {
        unsigned char buf[sizeof(TeContainerHeader) + 13 * sizeof(TeTocEntry)];
        TeContainerHeader h = hdr;
        TeTocEntry t[13];
        memcpy(t, toc, sizeof(t));
        h.flags = 0u;
        h.n_constants = 0u;
        h.const_offset = 0u;
        t[0].byte_offset = UINT64_MAX - 16ULL;
        t[0].byte_size = 64ULL;
        memcpy(buf, &h, sizeof(h));
        memcpy(buf + sizeof(h), t, sizeof(t));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) < 0,
              "reject toc offset+size uint64 overflow");
        te_close(&bad);
    }

    /* 3. Duplicate body_id in TOC */
    {
        unsigned char buf[sizeof(TeContainerHeader) + 2 * sizeof(TeTocEntry) + 128];
        memset(buf, 0, sizeof(buf));
        TeContainerHeader h = hdr;
        h.flags = 0u;
        h.n_constants = 0u;
        h.const_offset = 0u;
        h.n_entries = 2u;
        TeTocEntry t[2];
        t[0] = toc[10]; /* SUN_POIS */
        t[0].byte_offset = sizeof(TeContainerHeader) + 2 * sizeof(TeTocEntry);
        t[0].byte_size = 128u;
        t[1] = t[0];    /* duplicate body_id = 10 */
        memcpy(buf, &h, sizeof(h));
        memcpy(buf + sizeof(h), t, sizeof(t));
        /* Minimal valid 0-term SUN_POIS payload (56 + 3*16 = 104 bytes) */
        unsigned char sun_p[sizeof(SunPoisHdr) + 3 * 2 * sizeof(double)];
        memset(sun_p, 0, sizeof(sun_p));
        SunPoisHdr sh;
        memset(&sh, 0, sizeof(sh));
        memcpy(sh.magic, "SUN_POIS", 8);
        sh.version = 1u;
        sh.time_scale = 1.0;
        memcpy(sun_p, &sh, sizeof(sh));
        memcpy(buf + t[0].byte_offset, sun_p, sizeof(sun_p));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) < 0,
              "reject duplicate body_id in TOC");
        te_close(&bad);
    }

    /* 4. Truncated Poisson payload (byte_size too small for n_terms) */
    {
        unsigned char sun_p[sizeof(SunPoisHdr) + 3 * 2 * sizeof(double)];
        memset(sun_p, 0, sizeof(sun_p));
        SunPoisHdr sh;
        memset(&sh, 0, sizeof(sh));
        memcpy(sh.magic, "SUN_POIS", 8);
        sh.version = 1u;
        sh.n_terms = 500u;
        sh.time_scale = 1.0;
        memcpy(sun_p, &sh, sizeof(sh));
        check(te_open_memory(sun_p, sizeof(sun_p), TE_LOAD_AUTO, &bad) < 0,
              "reject truncated SUN_POIS");
        te_close(&bad);
    }

    /* 5. Non-null-terminated constant name in bundle is safely terminated */
    {
        unsigned char buf[sizeof(TeContainerHeader) + sizeof(TeTocEntry) + sizeof(TeConstEntry) + 104];
        memset(buf, 0, sizeof(buf));
        TeContainerHeader h = hdr;
        h.flags = 1u;
        h.n_entries = 1u;
        h.n_constants = 1u;
        h.const_offset = sizeof(TeContainerHeader) + sizeof(TeTocEntry);
        TeTocEntry t = toc[10];
        t.byte_offset = h.const_offset + sizeof(TeConstEntry);
        t.byte_size = 104u;
        TeConstEntry c;
        memcpy(c.name, "ABCDEFGH", 8); /* intentionally no NUL byte */
        c.value = 42.0;
        unsigned char sun_p[sizeof(SunPoisHdr) + 3 * 2 * sizeof(double)];
        memset(sun_p, 0, sizeof(sun_p));
        SunPoisHdr sh;
        memset(&sh, 0, sizeof(sh));
        memcpy(sh.magic, "SUN_POIS", 8);
        sh.version = 1u;
        sh.time_scale = 1.0;
        memcpy(sun_p, &sh, sizeof(sh));
        memcpy(buf, &h, sizeof(h));
        memcpy(buf + sizeof(h), &t, sizeof(t));
        memcpy(buf + h.const_offset, &c, sizeof(c));
        memcpy(buf + t.byte_offset, sun_p, sizeof(sun_p));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) == 0,
              "open bundle with 8-char const name");
        if (bad.impl) {
            const TeConstEntry *ce = te_const_at(&bad, 0);
            check(ce != NULL && ce->name[7] == '\0' && strcmp(ce->name, "ABCDEFG") == 0,
                  "non-NUL const name safely terminated");
            double v = 0.0;
            check(te_const_find(&bad, "ABCDEFG", &v) == 0 && v == 42.0,
                  "find safely terminated const");
        }
        te_close(&bad);
    }

    /* 6. Mismatched payload type inside TE441P (Chebyshev magic inside Poisson bundle) */
    {
        unsigned char buf[sizeof(TeContainerHeader) + sizeof(TeTocEntry) + 128];
        memset(buf, 0, sizeof(buf));
        TeContainerHeader h = hdr;
        h.flags = 0u;
        h.n_entries = 1u;
        h.n_constants = 0u;
        h.const_offset = 0u;
        TeTocEntry t = {0};
        t.body_id = TE_BODY_SUN;
        t.format_kind = TE_FMT_CHEB_3D;
        memcpy(t.payload_magic, "SUN_CHEB", 8);
        t.byte_offset = sizeof(TeContainerHeader) + sizeof(TeTocEntry);
        t.byte_size = 128u;
        memcpy(buf, &h, sizeof(h));
        memcpy(buf + sizeof(h), &t, sizeof(t));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) < 0,
              "reject Chebyshev payload in TE441P bundle");
        te_close(&bad);
    }

    /* 7. JPL DE header with overflowing ipt[0] multiplication */
    {
        unsigned char jpl_buf[2 * 4096];
        memset(jpl_buf, 0, sizeof(jpl_buf));
        memcpy(jpl_buf, "JPL Planetary Ephemeris DE441", 29);
        double ss[3] = { 2451545.0, 2451577.0, 32.0 };
        int32_t ncon = 1, denum = 441;
        double au = 149597870.7, emrat = 81.3;
        int32_t ipt[12][3] = {0};
        ipt[0][0] = 3;
        ipt[0][1] = 65536;
        ipt[0][2] = 65536; /* 3 * 65536 * 65536 overflows uint32_t */
        memcpy(jpl_buf + 2652, ss, 24);
        memcpy(jpl_buf + 2676, &ncon, 4);
        memcpy(jpl_buf + 2680, &au, 8);
        memcpy(jpl_buf + 2688, &emrat, 8);
        memcpy(jpl_buf + 2696, ipt, sizeof(ipt));
        memcpy(jpl_buf + 2840, &denum, 4);
        check(te_open_memory(jpl_buf, sizeof(jpl_buf), TE_LOAD_AUTO, &bad) < 0,
              "reject overflowing JPL ipt multiplication");
        te_close(&bad);
    }

    /* 8. te_status_name() coverage */
    check(strcmp(te_status_name(TE_OK), "OK") == 0, "te_status_name(TE_OK)");
    check(te_status_name(TE_ERR_INVALID)[0] != '\0', "te_status_name(TE_ERR_INVALID)");
    check(te_status_name(TE_ERR_FORMAT)[0] != '\0', "te_status_name(TE_ERR_FORMAT)");
    check(te_status_name(TE_ERR_NOMEM)[0] != '\0', "te_status_name(TE_ERR_NOMEM)");
    check(te_status_name(TE_ERR_IO)[0] != '\0', "te_status_name(TE_ERR_IO)");
    check(strcmp(te_status_name(-99), "Unknown error") == 0, "te_status_name(unknown)");

    /* 9. Invalid TeLoadMode, zero-sized TOC entry, truncated bundle (-4), au_km <= 0, flags/const_offset */
    {
        unsigned char buf[sizeof(TeContainerHeader) + sizeof(TeTocEntry) + 128];
        memset(buf, 0, sizeof(buf));
        TeContainerHeader h = hdr;
        h.flags = 0u;
        h.n_entries = 1u;
        h.n_constants = 0u;
        h.const_offset = 0u;
        TeTocEntry t = toc[10];
        t.byte_offset = sizeof(TeContainerHeader) + sizeof(TeTocEntry);
        t.byte_size = 0u; /* zero-sized TOC entry must be rejected */
        memcpy(buf, &h, sizeof(h));
        memcpy(buf + sizeof(h), &t, sizeof(t));
        check(te_open_memory(buf, sizeof(buf), (TeLoadMode)99, &bad) == TE_ERR_INVALID,
              "reject invalid TeLoadMode");
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) == TE_ERR_FORMAT,
              "reject zero-sized TOC entry");

        /* Truncated bundle TOC slice -> TE_ERR_IO */
        t.byte_size = 99999u;
        memcpy(buf + sizeof(h), &t, sizeof(t));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) == TE_ERR_IO,
              "truncated TOC slice returns TE_ERR_IO");

        /* au_km <= 0 -> TE_ERR_FORMAT */
        t.byte_size = 128u;
        h.au_km = 0.0;
        memcpy(buf, &h, sizeof(h));
        memcpy(buf + sizeof(h), &t, sizeof(t));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) == TE_ERR_FORMAT,
              "reject bundle au_km <= 0");

        /* flags & 1 with n_constants > 0 and const_offset == 0 -> TE_ERR_FORMAT */
        h.au_km = TE441_DE441_AU_KM;
        h.flags = 1u;
        h.n_constants = 1u;
        h.const_offset = 0u;
        memcpy(buf, &h, sizeof(h));
        check(te_open_memory(buf, sizeof(buf), TE_LOAD_AUTO, &bad) == TE_ERR_FORMAT,
              "reject flags=1 with const_offset=0");
        te_close(&bad);
    }

    /* 10. NaN coefficient in equinoctial Poisson is rejected (does not return NaN) */
    {
        unsigned char jup_p[sizeof(OuterPoisHdr) + 6 * sizeof(double)];
        memset(jup_p, 0, sizeof(jup_p));
        OuterPoisHdr oh;
        memset(&oh, 0, sizeof(oh));
        memcpy(oh.magic, "JUPTPOIS", 8);
        oh.version = 1u;
        oh.poly_deg = 0u;
        oh.n_freqs = 0u;
        oh.n_cols = 1u;
        oh.t_start = 2451545.0;
        oh.t_end = 2451555.0;
        oh.t_mid = 2451550.0;
        oh.t_half_yr = 1.0;
        double coeffs[6] = { 5.2, 0.0, strtod("NAN", NULL), 0.0, 0.0, 0.0 };
        memcpy(jup_p, &oh, sizeof(oh));
        memcpy(jup_p + sizeof(oh), coeffs, sizeof(coeffs));
        check(te_open_memory(jup_p, sizeof(jup_p), TE_LOAD_AUTO, &bad) == TE_OK,
              "open synthetic JUPTPOIS with NaN k_eq");
        double p[3];
        check(te_eval_body(&bad, TE_BODY_JUPITER, 2451550.0, p, NULL) == TE_ERR_INVALID,
              "reject NaN eccentricity in equinoctial Poisson");
        te_close(&bad);
    }

    /* 11. te_eval_relative: unmounted target==center fails; SSB==SSB & standalone moon fast path work */
    {
        unsigned char moon_c[sizeof(ChebPayloadHdr) + 3 * 2 * sizeof(double)];
        memset(moon_c, 0, sizeof(moon_c));
        ChebPayloadHdr mh;
        memset(&mh, 0, sizeof(mh));
        memcpy(mh.magic, "MOONCHEB", 8);
        mh.version = 1u;
        mh.n_blocks = 1u;
        mh.n_coeff = 2u;
        mh.t_start = 2451545.0;
        mh.t_end = 2451555.0;
        mh.block_days = 10.0;
        double mc[6] = { 100.0, 0.0, 200.0, 0.0, 300.0, 0.0 };
        memcpy(moon_c, &mh, sizeof(mh));
        memcpy(moon_c + sizeof(mh), mc, sizeof(mc));
        check(te_open_memory(moon_c, sizeof(moon_c), TE_LOAD_AUTO, &bad) == TE_OK,
              "open standalone MOONCHEB for relative tests");
        double p[3];
        check(te_eval_relative(&bad, TE_BODY_MARS, TE_BODY_MARS, 2451550.0, p, NULL) == TE_ERR_INVALID,
              "relative unmounted target==center rejected");
        check(te_eval_relative(&bad, TE_BODY_SSB, TE_BODY_SSB, 2451550.0, p, NULL) == TE_OK &&
              p[0] == 0.0 && p[1] == 0.0 && p[2] == 0.0,
              "relative SSB==SSB allowed");
        check(te_eval_relative(&bad, TE_BODY_MOON_SSB, TE_BODY_EARTH_SSB, 2451550.0, p, NULL) == TE_OK &&
              fabs(p[0] - 100.0) < 1e-12,
              "relative MOON_SSB-EARTH_SSB works on standalone MOONCHEB");
        te_close(&bad);
    }

    /* 12. te_eval_nutation respects container span & te_pack_bundle_memory rejects bad metadata */
    {
        unsigned char nut_c[sizeof(ChebPayloadHdr) + 2 * 2 * sizeof(double)];
        memset(nut_c, 0, sizeof(nut_c));
        ChebPayloadHdr nh;
        memset(&nh, 0, sizeof(nh));
        memcpy(nh.magic, "NUT_CHEB", 8);
        nh.version = 1u;
        nh.n_blocks = 1u;
        nh.n_coeff = 2u;
        nh.t_start = 2451500.0;
        nh.t_end = 2451600.0;
        nh.block_days = 100.0;
        memcpy(nut_c, &nh, sizeof(nh));

        const TePackMemPayload item = { TE_BODY_NUTATION, nut_c, sizeof(nut_c) };
        unsigned char *bun = NULL;
        size_t bun_sz = 0;
        TeConstEntry dummy_c = { "AU", TE441_DE441_AU_KM };
        check(te_pack_bundle_memory(1, &item, 1, 2451545.0, 2451555.0,
                                    0.0, TE441_DE441_EMRAT, NULL, 0u,
                                    &bun, &bun_sz) == TE_ERR_INVALID,
              "pack_bundle_memory rejects au_km <= 0");
        check(te_pack_bundle_memory(1, &item, 1, 2451545.0, 2451555.0,
                                    TE441_DE441_AU_KM, TE441_DE441_EMRAT,
                                    &dummy_c, 5000u, &bun, &bun_sz) == TE_ERR_INVALID,
              "pack_bundle_memory rejects n_consts > 4096");
        /* Valid narrower container span [2451545, 2451555] than slot [2451500, 2451600] */
        check(te_pack_bundle_memory(1, &item, 1, 2451545.0, 2451555.0,
                                    TE441_DE441_AU_KM, TE441_DE441_EMRAT,
                                    NULL, 0u, &bun, &bun_sz) == TE_OK && bun != NULL,
              "pack_bundle_memory narrow container span");
        if (bun) {
            check(te_open_memory(bun, bun_sz, TE_LOAD_AUTO, &bad) == TE_OK,
                  "open narrow-span NUT_CHEB bundle");
            double nv[2];
            check(te_eval_nutation(&bad, 2451520.0, nv, NULL) == TE_ERR_INVALID,
                  "te_eval_nutation rejects epoch outside container span");
            check(te_eval_nutation(&bad, 2451550.0, nv, NULL) == TE_OK,
                  "te_eval_nutation accepts epoch inside container span");
            te_close(&bad);
            free(bun);
        }
    }

    /* 13. Under-covered Chebyshev payload (n_blocks * block_days < t_end - t_start) */
    {
        unsigned char bad_cheb[sizeof(ChebPayloadHdr) + 3 * 2 * sizeof(double)];
        memset(bad_cheb, 0, sizeof(bad_cheb));
        ChebPayloadHdr ch;
        memset(&ch, 0, sizeof(ch));
        memcpy(ch.magic, "MARSCHEB", 8);
        ch.version = 1u;
        ch.n_blocks = 1u;
        ch.n_coeff = 2u;
        ch.t_start = 2451545.0;
        ch.t_end = 2451645.0;  /* 100-day span */
        ch.block_days = 10.0;  /* only 10 days covered */
        memcpy(bad_cheb, &ch, sizeof(ch));
        check(te_open_memory(bad_cheb, sizeof(bad_cheb), TE_LOAD_AUTO, &bad) == TE_ERR_FORMAT,
              "reject under-covered Chebyshev n_blocks * block_days < span");
        te_close(&bad);
    }
}

/* Hermetic in-memory tests exercising te_open_memory() across all formats
 * (TE441P, SINGLE_POIS, SINGLE_CHEB 3D/2D, TE441C, and JPL_DE) in both
 * TE_LOAD_MEMORY and TE_LOAD_STREAM modes, with zero external fixtures. */
static void test_memory_and_synthetic_formats(const char *valid_tep_path, TeEph *tep_disk) {
    TeEph e = {0};
    unsigned char tiny[16] = {0};
    check(te_open_memory(NULL, 100, TE_LOAD_AUTO, &e) < 0, "open_memory(NULL buf)");
    check(te_open_memory(tiny, sizeof(tiny), TE_LOAD_AUTO, &e) < 0, "open_memory(too small)");
    check(te_open_memory(tiny, sizeof(tiny), TE_LOAD_AUTO, NULL) < 0, "open_memory(NULL eph)");

    /* 1. Full TE441p.bin loaded via te_open_memory(), safe after freeing input buffer */
    size_t tep_len = 0;
    unsigned char *tep_buf = read_entire_file(valid_tep_path, &tep_len);
    check(tep_buf != NULL && tep_len > sizeof(TeContainerHeader), "read TE441p into RAM");
    if (tep_buf) {
        TeEph tep_mem = {0};
        check(te_open_memory(tep_buf, tep_len, TE_LOAD_AUTO, &tep_mem) == 0,
              "open TE441p via te_open_memory");
        /* Extract standalone SUN_POIS slice before freeing tep_buf */
        TeTocEntry toc[13];
        memcpy(toc, tep_buf + sizeof(TeContainerHeader), sizeof(toc));
        unsigned char *sun_slice = (unsigned char *)malloc((size_t)toc[10].byte_size);
        if (sun_slice)
            memcpy(sun_slice, tep_buf + toc[10].byte_offset, (size_t)toc[10].byte_size);
        free(tep_buf); /* Poisson is copied into internal RAM; safe to free immediately */

        check(tep_mem.info.kind == TE_FILE_TE441P && tep_mem.info.in_memory == 1,
              "TE441p mem kind & in_memory");
        check(te_const_count(&tep_mem) == 645u, "TE441p mem 645 constants");
        for (int b = 0; b <= 15; ++b) {
            if (b == TE_BODY_NUTATION || b == TE_BODY_LIBRATION) continue;
            double p1[3], v1[3], p2[3], v2[3];
            int r1 = te_eval_body(tep_disk, (TeBodyId)b, 2451545.0, p1, v1);
            int r2 = te_eval_body(&tep_mem, (TeBodyId)b, 2451545.0, p2, v2);
            check(r1 == 0 && r2 == 0 && memcmp(p1, p2, sizeof(p1)) == 0 &&
                  memcmp(v1, v2, sizeof(v1)) == 0,
                  "TE441p mem vs disk bit-exact parity");
        }
        te_close(&tep_mem);

        /* 2. Standalone Poisson payload (TE_FILE_SINGLE_POIS) via te_open_memory */
        if (sun_slice) {
            TeEph sun_single = {0};
            check(te_open_memory(sun_slice, (size_t)toc[10].byte_size, TE_LOAD_AUTO, &sun_single) == 0,
                  "open standalone SUN_POIS via te_open_memory");
            check(sun_single.info.kind == TE_FILE_SINGLE_POIS &&
                  te_has_body(&sun_single, TE_BODY_SUN) &&
                  !te_has_body(&sun_single, TE_BODY_MARS),
                  "standalone SUN_POIS metadata");
            double p1[3], v1[3], p2[3], v2[3];
            check(te_eval_body(tep_disk, TE_BODY_SUN, 2451545.0, p1, v1) == 0 &&
                  te_eval_body(&sun_single, TE_BODY_SUN, 2451545.0, p2, v2) == 0 &&
                  memcmp(p1, p2, sizeof(p1)) == 0 && memcmp(v1, v2, sizeof(v1)) == 0,
                  "standalone SUN_POIS bit-exact parity");
            te_close(&sun_single);
            free(sun_slice);
        }
    }

    /* 3. Synthetic 3D Chebyshev (MARSCHEB) & 2D Chebyshev (NUT_CHEB) in RAM & STREAM */
    unsigned char mars_cheb[sizeof(ChebPayloadHdr) + 2 * 3 * 4 * sizeof(double)];
    {
        memset(mars_cheb, 0, sizeof(mars_cheb));
        ChebPayloadHdr mh;
        memset(&mh, 0, sizeof(mh));
        memcpy(mh.magic, "MARSCHEB", 8);
        mh.version = 1u;
        mh.n_blocks = 2u;
        mh.n_coeff = 4u;
        mh.t_start = 2451545.0;
        mh.t_end = 2451565.0;
        mh.block_days = 10.0;
        memcpy(mars_cheb, &mh, sizeof(mh));
        /* Block 0: [2451545, 2451555], Block 1: [2451555, 2451565]
         * Axis a uses T0(x)=1, T1(x)=x, T2(x)=2x^2-1, T3(x)=4x^3-3x */
        double c[2 * 3 * 4] = {
            100.0, 10.0, 2.0, 0.5,   200.0, -5.0, 1.0, 0.25,   300.0, 3.0, -1.5, 0.1,
            110.0, 12.0, 1.0, 0.2,   210.0, -4.0, 0.5, 0.15,   310.0, 2.0, -0.5, 0.05
        };
        memcpy(mars_cheb + sizeof(mh), c, sizeof(c));

        const TeLoadMode modes[2] = { TE_LOAD_MEMORY, TE_LOAD_STREAM };
        for (int m = 0; m < 2; ++m) {
            TeEph ch = {0};
            check(te_open_memory(mars_cheb, sizeof(mars_cheb), modes[m], &ch) == 0,
                  "open synthetic MARSCHEB");
            check(ch.info.kind == TE_FILE_SINGLE_CHEB &&
                  ch.info.in_memory == (modes[m] == TE_LOAD_MEMORY ? 1 : 0),
                  "synthetic MARSCHEB kind & mode");
            /* At jed = 2451552.5 in block 0 -> x = 0.5:
             * T0=1, T1=0.5, T2=-0.5, T3=-1.0 -> axis0 = 100 + 5 - 1 - 0.5 = 103.5 */
            double p[3], v[3], pp[3], pm[3];
            double jed = 2451552.5, dt = 1e-4;
            check(te_eval_body(&ch, TE_BODY_MARS, jed, p, v) == 0, "eval synthetic MARSCHEB");
            check(fabs(p[0] - 103.5) < 1e-12, "synthetic MARSCHEB exact T0..T3 value");
            check(te_eval_body(&ch, TE_BODY_MARS, jed + dt, pp, NULL) == 0 &&
                  te_eval_body(&ch, TE_BODY_MARS, jed - dt, pm, NULL) == 0,
                  "eval synthetic MARSCHEB FD neighbors");
            double fd[3];
            for (int a = 0; a < 3; ++a) fd[a] = (pp[a] - pm[a]) / (2.0 * dt * SEC_PER_DAY);
            check(vec3_dist(v, fd) < 1e-10, "synthetic MARSCHEB analytical vs FD velocity");
            /* Also evaluate block 1 to exercise streaming cache miss */
            check(te_eval_body(&ch, TE_BODY_MARS, 2451560.0, p, v) == 0 &&
                  fabs(p[0] - (110.0 - 1.0)) < 1e-12,
                  "synthetic MARSCHEB block 1 at x=0");
            te_close(&ch);
        }
    }

    unsigned char nut_cheb[sizeof(ChebPayloadHdr) + 1 * 2 * 3 * sizeof(double)];
    {
        memset(nut_cheb, 0, sizeof(nut_cheb));
        ChebPayloadHdr nh;
        memset(&nh, 0, sizeof(nh));
        memcpy(nh.magic, "NUT_CHEB", 8);
        nh.version = 1u;
        nh.n_blocks = 1u;
        nh.n_coeff = 3u;
        nh.t_start = 2451545.0;
        nh.t_end = 2451565.0;
        nh.block_days = 20.0;
        memcpy(nut_cheb, &nh, sizeof(nh));
        double c[2 * 3] = { 0.001, 0.0002, 0.0001,  -0.002, 0.0003, -0.0001 };
        memcpy(nut_cheb + sizeof(nh), c, sizeof(c));

        TeEph nc = {0};
        check(te_open_memory(nut_cheb, sizeof(nut_cheb), TE_LOAD_STREAM, &nc) == 0,
              "open synthetic NUT_CHEB stream");
        double nval[2], nrate[2];
        /* At midpoint x = 0: T0=1, T1=0, T2=-1 -> dpsi = 0.0009, deps = -0.0019 */
        check(te_eval_nutation(&nc, 2451555.0, nval, nrate) == 0 &&
              fabs(nval[0] - 0.0009) < 1e-15 && fabs(nval[1] - (-0.0019)) < 1e-15,
              "synthetic NUT_CHEB exact midpoint value");
        te_close(&nc);
    }

    /* 4. Round-trip te_pack_bundle_memory() -> te_open_memory() for TE441C */
    {
        const TePackMemPayload items[2] = {
            { TE_BODY_MARS,     mars_cheb, sizeof(mars_cheb) },
            { TE_BODY_NUTATION, nut_cheb,  sizeof(nut_cheb)  }
        };
        const TeConstEntry c = { "AU", TE441_DE441_AU_KM };
        unsigned char *bun = NULL;
        size_t total = 0;
        check(te_pack_bundle_memory(1, items, 2, 2451545.0, 2451565.0,
                                    TE441_DE441_AU_KM, TE441_DE441_EMRAT,
                                    &c, 1u, &bun, &total) == 0 && bun != NULL,
              "te_pack_bundle_memory TE441C");
        if (bun) {
            const TeLoadMode modes[2] = { TE_LOAD_STREAM, TE_LOAD_MEMORY };
            for (int m = 0; m < 2; ++m) {
                TeEph bc = {0};
                double p[3], nval[2], au_v = 0.0;
                check(te_open_memory(bun, total, modes[m], &bc) == 0,
                      "open packed TE441C bundle");
                check(bc.info.kind == TE_FILE_TE441C &&
                      bc.info.in_memory == (modes[m] == TE_LOAD_MEMORY ? 1 : 0) &&
                      te_const_find(&bc, "AU", &au_v) == 0 && au_v == TE441_DE441_AU_KM,
                      "packed TE441C metadata & constant");
                check(te_eval_body(&bc, TE_BODY_MARS, 2451552.5, p, NULL) == 0 &&
                      fabs(p[0] - 103.5) < 1e-12,
                      "packed TE441C Mars eval");
                check(te_eval_nutation(&bc, 2451555.0, nval, NULL) == 0 &&
                      fabs(nval[0] - 0.0009) < 1e-15,
                      "packed TE441C Nutation eval");
                te_close(&bc);
            }
            free(bun);
        }
    }

    /* 5. Minimal valid synthetic JPL DE binary file in memory (512-double records) */
    {
        const uint32_t rec_d = 512u;
        const size_t rec_b = (size_t)rec_d * sizeof(double); /* 4096 bytes */
        unsigned char *jpl = (unsigned char *)calloc(3, rec_b);
        check(jpl != NULL, "alloc synthetic JPL DE");
        if (jpl) {
            memcpy(jpl, "JPL Planetary Ephemeris DE441", 29);
            memcpy(jpl + 252 + 0 * 6, "AU    ", 6);
            memcpy(jpl + 252 + 1 * 6, "EMRAT ", 6);
            double ss[3] = { 2451545.0, 2451577.0, 32.0 };
            int32_t ncon = 2, denum = 441;
            double au = TE441_DE441_AU_KM, emrat = TE441_DE441_EMRAT;
            int32_t ipt[12][3] = {0};
            int32_t lpt[3] = { 23, 4, 1 }; /* Libration at 1-based double 23 */
            ipt[0][0] = 3;   ipt[0][1] = 4; ipt[0][2] = 1; /* Mercury: 12 doubles */
            ipt[11][0] = 15; ipt[11][1] = 4; ipt[11][2] = 1; /* Nutation: 8 doubles */
            ipt[1][0] = 501; ipt[1][1] = 4; ipt[1][2] = 1; /* Venus: sets rec_doubles = 512 */
            memcpy(jpl + 2652, ss, 24);
            memcpy(jpl + 2676, &ncon, 4);
            memcpy(jpl + 2680, &au, 8);
            memcpy(jpl + 2688, &emrat, 8);
            memcpy(jpl + 2696, ipt, sizeof(ipt));
            memcpy(jpl + 2840, &denum, 4);
            memcpy(jpl + 2844, lpt, sizeof(lpt));

            /* Record 1: constant values */
            double *rec1 = (double *)(jpl + rec_b);
            rec1[0] = au;
            rec1[1] = emrat;

            /* Record 2: data block [2451545, 2451577] */
            double *rec2 = (double *)(jpl + 2 * rec_b);
            rec2[0] = 2451545.0;
            rec2[1] = 2451577.0;
            /* Mercury at idx 2: axis0 = 500 + 20*T1(x) */
            rec2[2] = 500.0; rec2[3] = 20.0;
            /* Nutation at idx 14: dpsi = 0.01, deps = -0.02 */
            rec2[14] = 0.01; rec2[18] = -0.02;
            /* Libration at idx 22: phi = 0.1, theta = 0.2, psi = 0.3 */
            rec2[22] = 0.1; rec2[26] = 0.2; rec2[30] = 0.3;

            TeEph j = {0};
            double p[3], v[3], nv[2], lv[3], au_v = 0.0;
            check(te_open_memory(jpl, 3 * rec_b, TE_LOAD_AUTO, &j) == 0,
                  "open synthetic JPL DE via te_open_memory");
            check(j.info.kind == TE_FILE_JPL_DE && j.info.jpl_denum == 441 &&
                  te_const_find(&j, "AU", &au_v) == 0 && au_v == au,
                  "synthetic JPL DE metadata & constants");
            /* At midpoint jed = 2451561.0 (x = 0): pos[0] = 500, vel[0] = 20 * 2 / (32 * 86400) */
            check(te_eval_body(&j, TE_BODY_MERCURY, 2451561.0, p, v) == 0 &&
                  fabs(p[0] - 500.0) < 1e-12 &&
                  fabs(v[0] - (20.0 * 2.0 / (32.0 * SEC_PER_DAY))) < 1e-15,
                  "synthetic JPL DE Mercury pos & vel");
            check(te_eval_nutation(&j, 2451561.0, nv, NULL) == 0 &&
                  fabs(nv[0] - 0.01) < 1e-15 && fabs(nv[1] - (-0.02)) < 1e-15,
                  "synthetic JPL DE Nutation");
            check(te_eval_libration(&j, 2451561.0, lv, NULL) == 0 &&
                  fabs(lv[0] - 0.1) < 1e-15 && fabs(lv[1] - 0.2) < 1e-15 &&
                  fabs(lv[2] - 0.3) < 1e-15,
                  "synthetic JPL DE Libration");
            te_close(&j);
            free(jpl);
        }
    }

    /* 6. Minimal 357-double (2856-byte) synthetic JPL DE binary file in memory */
    {
        const uint32_t rec_d = 357u;
        const size_t rec_b = (size_t)rec_d * sizeof(double); /* 2856 bytes */
        unsigned char *jpl = (unsigned char *)calloc(3, rec_b);
        check(jpl != NULL, "alloc minimal 357-double JPL DE");
        if (jpl) {
            memcpy(jpl, "JPL Planetary Ephemeris DE441", 29);
            memcpy(jpl + 252, "AU    ", 6);
            double ss[3] = { 2451545.0, 2451577.0, 32.0 };
            int32_t ncon = 1, denum = 441;
            double au = TE441_DE441_AU_KM, emrat = TE441_DE441_EMRAT;
            int32_t ipt[12][3] = {0};
            ipt[0][0] = 346; ipt[0][1] = 4; ipt[0][2] = 1; /* ends at 345 + 12 = 357 */
            memcpy(jpl + 2652, ss, 24);
            memcpy(jpl + 2676, &ncon, 4);
            memcpy(jpl + 2680, &au, 8);
            memcpy(jpl + 2688, &emrat, 8);
            memcpy(jpl + 2696, ipt, sizeof(ipt));
            memcpy(jpl + 2840, &denum, 4);
            double *rec1 = (double *)(jpl + rec_b);
            rec1[0] = au;
            double *rec2 = (double *)(jpl + 2 * rec_b);
            rec2[0] = 2451545.0;
            rec2[1] = 2451577.0;
            rec2[345] = 123.0;
            TeEph j = {0};
            double p[3];
            check(te_open_memory(jpl, 3 * rec_b, TE_LOAD_AUTO, &j) == TE_OK,
                  "open minimal 357-double JPL DE");
            check(te_eval_body(&j, TE_BODY_MERCURY, 2451561.0, p, NULL) == TE_OK &&
                  fabs(p[0] - 123.0) < 1e-12,
                  "eval minimal 357-double JPL DE");
            te_close(&j);
            free(jpl);
        }
    }
}

int main(int argc, char **argv) {
    const char *root = (argc > 1) ? argv[1] : ".";
    char p_tep[512], p_tec[512], p_de[512];
    join_path(p_tep, sizeof(p_tep), root, "data/TE441p.bin");
    join_path(p_tec, sizeof(p_tec), root, "data/TE441c.bin");
    join_path(p_de,  sizeof(p_de),  root, "DE441.eph");

    TeEph tep = {0};
    double pos[3], vel[3], pos2[3], vel2[3];
    const double nan_val = strtod("NAN", NULL);

    /* ---- 1. Guard & converter tests ---- */
    check(te_open(NULL, TE_LOAD_AUTO, &tep) < 0, "open(NULL path)");
    check(te_open(p_tep, TE_LOAD_AUTO, NULL) < 0, "open(NULL eph)");
    check(te_open("nonexistent_ephemeris_file.bin", TE_LOAD_AUTO, &tep) < 0, "open(missing)");
    check(te_eval_body(&tep, TE_BODY_MARS, 2451545.0, pos, vel) < 0, "eval(zeroed)");
    te_close(NULL);
    te_close(&tep);

    check(te_body_from_pleph(1)  == TE_BODY_MERCURY,   "pleph 1->Mercury");
    check(te_body_from_pleph(3)  == TE_BODY_EARTH_SSB, "pleph 3->Earth SSB");
    check(te_body_from_pleph(10) == TE_BODY_MOON_SSB,  "pleph 10->Moon SSB");
    check(te_body_from_pleph(11) == TE_BODY_SUN,       "pleph 11->Sun");
    check(te_body_from_pleph(12) == TE_BODY_SSB,       "pleph 12->SSB");
    check(te_body_from_pleph(13) == TE_BODY_EMB,       "pleph 13->EMB");
    check(te_body_from_pleph(14) == TE_BODY_NUTATION,  "pleph 14->Nutation");
    check(te_body_from_pleph(15) == TE_BODY_LIBRATION, "pleph 15->Libration");
    check(te_body_from_pleph(0) < 0 && te_body_from_pleph(16) < 0, "pleph invalid");

    check(te_body_from_naif(0)   == TE_BODY_SSB,       "naif 0->SSB");
    check(te_body_from_naif(3)   == TE_BODY_EMB,       "naif 3->EMB");
    check(te_body_from_naif(399) == TE_BODY_EARTH_SSB, "naif 399->Earth SSB");
    check(te_body_from_naif(301) == TE_BODY_MOON_SSB,  "naif 301->Moon SSB");
    check(te_body_from_naif(499) == TE_BODY_MARS,      "naif 499->Mars");
    check(te_body_from_naif(10)  == TE_BODY_SUN,       "naif 10->Sun");
    check(te_body_from_naif(9999) < 0, "naif invalid");

    /* ---- 2. Open committed TE441p.bin & verify 645 constants bit-exact ---- */
    check(te_open(p_tep, TE_LOAD_AUTO, &tep) == 0, "open data/TE441p.bin");
    if (fail_count > 0) return 1;
    check(tep.info.kind == TE_FILE_TE441P && tep.info.in_memory == 1, "TE441p kind & RAM");
    check(te_const_count(&tep) == de441_const_count() && de441_const_count() == 645u, "645 constants count");

    for (size_t i = 0; i < de441_const_count(); ++i) {
        const De441Constant *dc = de441_const_at(i);
        const TeConstEntry  *tc = te_const_at(&tep, i);
        if (!dc || !tc || strcmp(dc->name, tc->name) != 0 || memcmp(&dc->value, &tc->value, 8) != 0) {
            fprintf(stderr, "FAIL: constant mismatch at index %zu\n", i);
            fail_count++;
            break;
        }
    }
    double emrat_v = 0.0;
    check(te_const_find(&tep, "EMRAT", &emrat_v) == 0 && emrat_v == DE441_EMRAT, "find EMRAT");
    check(de441_const_find("NOPE99", &emrat_v) < 0 && te_const_find(&tep, "NOPE99", &emrat_v) < 0, "find missing");

    /* ---- 3. Domain, NaN, endpoint, and relative-state checks on TE441p.bin ---- */
    check(te_eval_body(&tep, TE_BODY_MARS, nan_val, pos, vel) < 0, "NaN guard");
    check(te_eval_body(&tep, TE_BODY_MARS, tep.info.t_start - 0.1, pos, vel) < 0, "below t_start guard");
    check(te_eval_body(&tep, TE_BODY_MARS, tep.info.t_end + 0.1, pos, vel) < 0, "above t_end guard");
    check(te_eval_body(&tep, TE_BODY_NUTATION, 2451545.0, pos, vel) < 0, "eval_body rejects NUTATION");
    check(te_eval_relative(&tep, TE_BODY_MOON_GEO, TE_BODY_EARTH_SSB, 2451545.0, pos, vel) < 0,
          "eval_relative rejects MOON_GEO");

    const double test_jeds[3] = { tep.info.t_start, 2451545.0, tep.info.t_end };
    for (int t = 0; t < 3; ++t) {
        for (int b = 0; b <= 15; ++b) {
            TeBodyId id = (TeBodyId)b;
            check(te_has_body(&tep, id) == 1, "TE441p has all bodies");
            if (id == TE_BODY_NUTATION) {
                double n[2], r[2];
                check(te_eval_nutation(&tep, test_jeds[t], n, r) == 0 && isfinite(n[0]) && isfinite(r[0]), "nut eval");
            } else if (id == TE_BODY_LIBRATION) {
                double e[3], r[3];
                check(te_eval_libration(&tep, test_jeds[t], e, r) == 0 && vec3_finite(e) && vec3_finite(r), "libr eval");
            } else {
                check(te_eval_body(&tep, id, test_jeds[t], pos, vel) == 0 && vec3_finite(pos) && vec3_finite(vel), "body eval");
            }
        }
    }

    /* Lossless Moon_SSB - Earth_SSB == Moon_Geo fast path & relative-state paths */
    check(te_eval_body(&tep, TE_BODY_MOON_GEO, 2451545.0, pos, vel) == 0, "moon geo");
    check(te_eval_relative(&tep, TE_BODY_MOON_SSB, TE_BODY_EARTH_SSB, 2451545.0, pos2, vel2) == 0, "moon rel");
    check(memcmp(pos, pos2, 24) == 0 && memcmp(vel, vel2, 24) == 0, "relative Moon_SSB-Earth_SSB lossless");

    check(te_eval_relative(&tep, TE_BODY_EARTH_SSB, TE_BODY_MOON_SSB, 2451545.0, pos2, vel2) == 0, "earth rel moon");
    check(pos2[0] == -pos[0] && pos2[1] == -pos[1] && pos2[2] == -pos[2] &&
          vel2[0] == -vel[0] && vel2[1] == -vel[1] && vel2[2] == -vel[2],
          "relative Earth_SSB-Moon_SSB negated fast path");

    check(te_eval_relative(&tep, TE_BODY_MARS, TE_BODY_MARS, 2451545.0, pos2, vel2) == 0, "same target==center");
    check(pos2[0] == 0.0 && pos2[1] == 0.0 && pos2[2] == 0.0 &&
          vel2[0] == 0.0 && vel2[1] == 0.0 && vel2[2] == 0.0,
          "relative target==center is zero");

    {
        double pm[3], vm[3], pe[3], ve[3], pr[3], vr[3];
        check(te_eval_body(&tep, TE_BODY_MARS, 2451545.0, pm, vm) == 0, "mars ssb");
        check(te_eval_body(&tep, TE_BODY_EARTH_SSB, 2451545.0, pe, ve) == 0, "earth ssb");
        check(te_eval_relative(&tep, TE_BODY_MARS, TE_BODY_EARTH_SSB, 2451545.0, pr, vr) == 0, "mars rel earth");
        check(pr[0] == pm[0] - pe[0] && pr[1] == pm[1] - pe[1] && pr[2] == pm[2] - pe[2] &&
              vr[0] == vm[0] - ve[0] && vr[1] == vm[1] - ve[1] && vr[2] == vm[2] - ve[2],
              "relative Mars-Earth matches subtraction");
    }

    /* Malformed/corrupt file negative tests */
    test_malformed_inputs(p_tep);

    /* ---- 4. Analytical vs central finite-difference derivative checks ----
     * Verifies exact chain-rule velocities/rates across all 6 distinct Poisson
     * evaluator implementations: inner equinoctial + Sun reflex (Mercury),
     * outer equinoctial (Jupiter), Sun Cartesian harmonics (Sun), ecliptic-of-date
     * Moon Delaunay (Moon), IAU 1980 Nutation, and Lunar Physical Librations. */
    {
        const struct { TeBodyId id; double dt; double tol; } fd_bodies[] = {
            { TE_BODY_MERCURY,  1.0 / 64.0,  5e-5 }, /* inner equinoctial + sun reflex */
            { TE_BODY_JUPITER,  1.0 / 8.0,   1e-6 }, /* outer equinoctial */
            { TE_BODY_SUN,      1.0 / 8.0,   1e-7 }, /* sun harmonic */
            { TE_BODY_MOON_GEO, 1.0 / 256.0, 1e-5 }  /* moon ecliptic-of-date Delaunay */
        };
        for (size_t k = 0; k < sizeof(fd_bodies) / sizeof(fd_bodies[0]); ++k) {
            double jed = 2451545.0, dt = fd_bodies[k].dt;
            double va[3], pp[3], pm[3], vfd[3];
            te_eval_body(&tep, fd_bodies[k].id, jed, pos, va);
            te_eval_body(&tep, fd_bodies[k].id, jed + dt, pp, NULL);
            te_eval_body(&tep, fd_bodies[k].id, jed - dt, pm, NULL);
            for (int a = 0; a < 3; ++a) vfd[a] = (pp[a] - pm[a]) / (2.0 * dt * SEC_PER_DAY);
            double dv = vec3_dist(va, vfd);
            if (!(dv < fd_bodies[k].tol)) {
                fprintf(stderr, "FAIL: %s FD vel diff = %.3e km/s (tol %.3e)\n",
                        te_body_name(fd_bodies[k].id), dv, fd_bodies[k].tol);
                fail_count++;
            }
        }
        /* Nutation & Libration FD checks */
        {
            double dt = 1.0 / 64.0, n0[2], ra[2], np[2], nm[2];
            te_eval_nutation(&tep, 2451545.0, n0, ra);
            te_eval_nutation(&tep, 2451545.0 + dt, np, NULL);
            te_eval_nutation(&tep, 2451545.0 - dt, nm, NULL);
            double d0 = (np[0] - nm[0]) / (2.0 * dt * SEC_PER_DAY);
            double d1 = (np[1] - nm[1]) / (2.0 * dt * SEC_PER_DAY);
            check(hypot(ra[0] - d0, ra[1] - d1) * RAD_TO_ARCSEC < 1e-9, "nutation analytical vs FD rate");
        }
        {
            double dt = 1.0 / 256.0, e0[3], ra[3], ep[3], em[3], fd[3];
            te_eval_libration(&tep, 2451545.0, e0, ra);
            te_eval_libration(&tep, 2451545.0 + dt, ep, NULL);
            te_eval_libration(&tep, 2451545.0 - dt, em, NULL);
            for (int a = 0; a < 3; ++a) fd[a] = (ep[a] - em[a]) / (2.0 * dt * SEC_PER_DAY);
            check(vec3_dist(ra, fd) * RAD_TO_ARCSEC < 1e-6, "libration analytical vs FD rate");
        }
    }
    test_memory_and_synthetic_formats(p_tep, &tep);
    printf("Core CI suite (TE441p.bin + te_open_memory + all synthetic formats + guards + FD checks): OK\n");

    /* ---- 5. Optional extended verification when DE441.eph and/or TE441c.bin exist locally ---- */
    int has_de  = file_exists(p_de);
    int has_tec = file_exists(p_tec);
    if (has_de && has_tec) {
        TeEph jpl = {0}, tec = {0};
        check(te_open(p_de,  TE_LOAD_AUTO,   &jpl) == 0 && jpl.info.kind == TE_FILE_JPL_DE, "open DE441.eph");
        check(te_open(p_tec, TE_LOAD_STREAM, &tec) == 0 && tec.info.kind == TE_FILE_TE441C, "open TE441c.bin");
        if (fail_count == 0) {
            /* Constants parity */
            for (size_t i = 0; i < 645; ++i) {
                const TeConstEntry *ej = te_const_at(&jpl, i);
                const TeConstEntry *ec = te_const_at(&tec, i);
                const TeConstEntry *ep = te_const_at(&tep, i);
                if (!ej || !ec || !ep ||
                    memcmp(&ej->value, &ec->value, 8) != 0 || memcmp(&ej->value, &ep->value, 8) != 0) {
                    fprintf(stderr, "FAIL: DE441 constant parity at %zu\n", i);
                    fail_count++;
                    break;
                }
            }

            /* Direct 5,000-epoch verification vs DE441.eph across all 15 targets */
            const int N = 5000;
            double t0 = jpl.info.t_start, span = jpl.info.t_end - jpl.info.t_start;
            for (int b = 0; b <= 14; ++b) {
                TeBodyId id = (TeBodyId)b;
                if (id == TE_BODY_NUTATION) {
                    double cm = 0.0, ps2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double jed = (i == 0) ? t0 : ((i == N - 1) ? jpl.info.t_end : t0 + (((double)i + 0.3719) / N) * span);
                        double r[2], c[2], po[2];
                        check(te_eval_nutation(&jpl, jed, r, NULL) == 0, "jpl nut eval");
                        check(te_eval_nutation(&tec, jed, c, NULL) == 0, "tec nut eval");
                        check(te_eval_nutation(&tep, jed, po, NULL) == 0, "tep nut eval");
                        double ce = hypot(c[0] - r[0], c[1] - r[1]) * RAD_TO_ARCSEC;
                        double pe = hypot(po[0] - r[0], po[1] - r[1]) * RAD_TO_ARCSEC;
                        if (ce > cm) cm = ce;
                        ps2 += pe * pe;
                    }
                    check(cm < 0.0005, "TE441c nutation < 0.5 mas vs DE441");
                    check(sqrt(ps2 / N) < 0.01, "TE441p nutation < 10 mas vs DE441");
                } else if (id == TE_BODY_LIBRATION) {
                    double cm = 0.0, ps2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double jed = (i == 0) ? t0 : ((i == N - 1) ? jpl.info.t_end : t0 + (((double)i + 0.3719) / N) * span);
                        double r[3], c[3], po[3];
                        check(te_eval_libration(&jpl, jed, r, NULL) == 0, "jpl libr eval");
                        check(te_eval_libration(&tec, jed, c, NULL) == 0, "tec libr eval");
                        check(te_eval_libration(&tep, jed, po, NULL) == 0, "tep libr eval");
                        double ce = vec3_dist(c, r) * RAD_TO_ARCSEC;
                        double pe = vec3_dist(po, r) * RAD_TO_ARCSEC;
                        if (ce > cm) cm = ce;
                        ps2 += pe * pe;
                    }
                    check(cm < 0.01, "TE441c libration < 10 mas vs DE441");
                    check(sqrt(ps2 / N) < 1.0, "TE441p libration < 1.0\" vs DE441");
                } else {
                    double cm = 0.0, pa2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double jed = (i == 0) ? t0 : ((i == N - 1) ? jpl.info.t_end : t0 + (((double)i + 0.3719) / N) * span);
                        double rp[3], cp[3], pp[3];
                        check(te_eval_body(&jpl, id, jed, rp, NULL) == 0, "jpl body eval");
                        check(te_eval_body(&tec, id, jed, cp, NULL) == 0, "tec body eval");
                        check(te_eval_body(&tep, id, jed, pp, NULL) == 0, "tep body eval");
                        double ce = vec3_dist(cp, rp);
                        if (ce > cm) cm = ce;
                        if (id != TE_BODY_SUN) {
                            double pa = ang_err_as(rp, pp);
                            pa2 += pa * pa;
                        }
                    }
                    check(cm < ((id == TE_BODY_MOON_SSB) ? 1.6 : 1.0), "TE441c max 3D error vs DE441");
                    if (id != TE_BODY_SUN) check(sqrt(pa2 / N) < 1.0, "TE441p angular RMS < 1.0\" vs DE441");
                }
            }
            printf("Extended local suite (DE441.eph + TE441c.bin + TE441p.bin, 5000 epochs x 15 targets): OK\n");
        }

        /* ---- 6. Optional standalone per-body .bin parity vs TE441c / TE441p ---- */
        {
            int checked_single = 0;
            for (int i = 0; i < TE_N_SLOTS; ++i) {
                TeBodyId id = (TeBodyId)i;
                const TeCatalogEntry *ce_c = te_catalog_for_body(id, 1);
                const TeCatalogEntry *ce_p = te_catalog_for_body(id, 0);
                char pc[512], pp[512];
                snprintf(pc, sizeof(pc), "%s/data/%s", root, ce_c->rel_path);
                snprintf(pp, sizeof(pp), "%s/data/%s", root, ce_p->rel_path);
                if (file_exists(pc)) {
                    TeEph sc = {0};
                    check(te_open(pc, TE_LOAD_STREAM, &sc) == 0 && sc.info.kind == TE_FILE_SINGLE_CHEB,
                          "open standalone Chebyshev");
                    if (id == TE_BODY_NUTATION) {
                        double a[2], ra[2], b[2], rb[2];
                        check(te_eval_nutation(&sc, 2451545.0, a, ra) == 0 &&
                              te_eval_nutation(&tec, 2451545.0, b, rb) == 0 &&
                              memcmp(a, b, 16) == 0 && memcmp(ra, rb, 16) == 0,
                              "standalone Chebyshev nutation bit-exact parity");
                    } else if (id == TE_BODY_LIBRATION) {
                        double a[3], ra[3], b[3], rb[3];
                        check(te_eval_libration(&sc, 2451545.0, a, ra) == 0 &&
                              te_eval_libration(&tec, 2451545.0, b, rb) == 0 &&
                              memcmp(a, b, 24) == 0 && memcmp(ra, rb, 24) == 0,
                              "standalone Chebyshev libration bit-exact parity");
                    } else {
                        double a[3], ra[3], b[3], rb[3];
                        check(te_eval_body(&sc, id, 2451545.0, a, ra) == 0 &&
                              te_eval_body(&tec, id, 2451545.0, b, rb) == 0 &&
                              memcmp(a, b, 24) == 0 && memcmp(ra, rb, 24) == 0,
                              "standalone Chebyshev body bit-exact parity");
                    }
                    /* Verify TE_LOAD_MEMORY vs TE_LOAD_STREAM parity on small standalone Chebyshev (Pluto) */
                    if (id == TE_BODY_PLUTO) {
                        TeEph scm = {0};
                        double a[3], ra[3], b[3], rb[3];
                        check(te_open(pc, TE_LOAD_MEMORY, &scm) == 0 && scm.info.in_memory == 1,
                              "open standalone Pluto in RAM");
                        check(te_eval_body(&sc, id, 2451545.0, a, ra) == 0 &&
                              te_eval_body(&scm, id, 2451545.0, b, rb) == 0 &&
                              memcmp(a, b, 24) == 0 && memcmp(ra, rb, 24) == 0,
                              "Chebyshev STREAM vs MEMORY bit-exact parity");
                        te_close(&scm);
                    }
                    te_close(&sc);
                    checked_single++;
                }
                if (file_exists(pp)) {
                    TeEph sp = {0};
                    check(te_open(pp, TE_LOAD_AUTO, &sp) == 0 && sp.info.kind == TE_FILE_SINGLE_POIS,
                          "open standalone Poisson");
                    if (id == TE_BODY_NUTATION) {
                        double a[2], ra[2], b[2], rb[2];
                        check(te_eval_nutation(&sp, 2451545.0, a, ra) == 0 &&
                              te_eval_nutation(&tep, 2451545.0, b, rb) == 0 &&
                              memcmp(a, b, 16) == 0 && memcmp(ra, rb, 16) == 0,
                              "standalone Poisson nutation bit-exact parity");
                    } else if (id == TE_BODY_LIBRATION) {
                        double a[3], ra[3], b[3], rb[3];
                        check(te_eval_libration(&sp, 2451545.0, a, ra) == 0 &&
                              te_eval_libration(&tep, 2451545.0, b, rb) == 0 &&
                              memcmp(a, b, 24) == 0 && memcmp(ra, rb, 24) == 0,
                              "standalone Poisson libration bit-exact parity");
                    } else {
                        double a[3], ra[3], b[3], rb[3];
                        check(te_eval_body(&sp, id, 2451545.0, a, ra) == 0 &&
                              te_eval_body(&tep, id, 2451545.0, b, rb) == 0 &&
                              memcmp(a, b, 24) == 0 && memcmp(ra, rb, 24) == 0,
                              "standalone Poisson body bit-exact parity");
                    }
                    te_close(&sp);
                    checked_single++;
                }
            }
            if (checked_single > 0) {
                printf("Standalone single-body parity suite (%d files vs bundles): OK\n", checked_single);
            }
        }
        te_close(&jpl);
        te_close(&tec);
    } else {
        printf("Note: DE441.eph / TE441c.bin not present locally; skipped extended direct-DE441 check.\n");
    }

    te_close(&tep);
    check(te_eval_body(&tep, TE_BODY_MARS, 2451545.0, pos, vel) < 0, "eval after close");

    if (fail_count == 0) {
        printf("ALL TESTS PASSED.\n");
        return 0;
    }
    fprintf(stderr, "%d TEST(S) FAILED.\n", fail_count);
    return 1;
}
