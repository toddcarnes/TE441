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
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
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
 * te441.c
 * =======
 * Universal standalone ISO C17 reader supporting TE441c.bin, TE441p.bin,
 * all 26 standalone per-body Chebyshev/Poisson .bin files, and official
 * JPL binary ephemeris files (DE441.eph and compatible DE4xx).
 */

#if !defined(_WIN32)
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#ifndef _FILE_OFFSET_BITS
#define _FILE_OFFSET_BITS 64
#endif
#endif

#include "te441.h"

#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__BYTE_ORDER__) && defined(__ORDER_LITTLE_ENDIAN__) &&             \
    (__BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__)
#error "te441.c requires a little-endian host (binary payloads are little-endian)"
#endif

_Static_assert(sizeof(TeContainerHeader) == 64,
               "TeContainerHeader must be 64 bytes");
_Static_assert(sizeof(TeTocEntry) == 32, "TeTocEntry must be 32 bytes");
_Static_assert(sizeof(TeConstEntry) == 16, "TeConstEntry must be 16 bytes");

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

#define TE_N_SLOTS 13
#define TE_AUTO_RAM_LIMIT                                                      \
  (64ULL * 1024ULL * 1024ULL) /* 64 MB threshold for TE_LOAD_AUTO */
#define SEC_PER_DAY 86400.0
#define DAYS_PER_JYR 365.25
#define SEC_PER_JYR (DAYS_PER_JYR * SEC_PER_DAY)
#define TWO_PI (2.0 * M_PI)
#define DEG_TO_RAD (M_PI / 180.0)

/*
 * Precomputed IAU 2006 ICRF -> J2000.0 Mean Ecliptic orthogonal rotation matrix
 * (obliquity eps0 = 84381.406" and frame bias). Evaluators that work in the
 * J2000 mean ecliptic frame transform back to ICRF via the transpose of this
 * matrix.
 */
static const double ICRF_TO_J2000_ECLIP[3][3] = {
    {9.9999999999999423e-01, -7.0782797441991980e-08, 8.0561489389971497e-08},
    {3.2896444238031943e-08, 9.1748212991456968e-01, 3.9777699944494449e-01},
    {-1.0206949565339592e-07, -3.9777699944493955e-01, 9.1748212991456679e-01}};

/* Internal payload format tags matching the TOC `format_kind` field */
typedef enum {
  TE_FMT_NONE = 0,
  TE_FMT_CHEB_3D = 1,    /* Segmented 3-component Chebyshev (planets, Moon, Sun, Libration) */
  TE_FMT_CHEB_2D = 2,    /* Segmented 2-component Chebyshev (Earth Nutation dpsi, deps) */
  TE_FMT_POIS_OUTER = 3, /* SSB equinoctial Poisson series (Jupiter..Pluto) */
  TE_FMT_POIS_INNER = 4, /* Heliocentric equinoctial Poisson + Sun reflex (Mercury..Mars) */
  TE_FMT_POIS_SUN = 5,   /* 3-axis Cartesian harmonic series (Sun SSB) */
  TE_FMT_POIS_MOON = 6,  /* Ecliptic-of-date nonlinear Delaunay Poisson (Moon Geo) */
  TE_FMT_POIS_NUT = 7,   /* IAU 1980 Delaunay Poisson (Earth Nutation) */
  TE_FMT_POIS_LIBR = 8   /* Nonlinear Delaunay + free-mode Poisson (Lunar Libration) */
} TeFormatKind;

/* ---- On-disk standalone payload headers & term records (little-endian) ---- */

/* Header for all 13 Chebyshev payloads (48 bytes). Followed immediately by
 * `n_blocks * n_comp * n_coeff` IEEE-754 doubles. */
typedef struct {
  char magic[8];
  uint32_t version, n_blocks, n_coeff, reserved;
  double t_start, t_end, block_days;
} ChebPayloadHdr;

/* Header for outer-planet SSB equinoctial Poisson payloads (56 bytes).
 * Followed by EquinPoisFreq[n_freqs] and double[6][n_cols] for (a,lam,k,h,q,p). */
typedef struct {
  char magic[8];
  uint32_t version, poly_deg, n_freqs, n_cols;
  double t_start, t_end, t_mid, t_half_yr;
} OuterPoisHdr;

/* Header for inner-planet heliocentric equinoctial Poisson + Sun reflex
 * payloads (72 bytes). Followed by planet freqs/coeffs, then Sun reflex
 * EquinPoisFreq[n_sun_freqs] and double[3][n_sun_cols] in ICRF km. */
typedef struct {
  char magic[8];
  uint32_t version, poly_deg, n_freqs, n_cols;
  uint32_t sun_poly_deg, n_sun_freqs, n_sun_cols, reserved;
  double t_start, t_end, t_mid, t_half_yr;
} InnerPoisHdr;

/* Single periodic line in an equinoctial or Sun-reflex Poisson series.
 * Contributes 2 * (deg + 1) design columns: tau^m * cos(w*t), tau^m * sin(w*t). */
typedef struct {
  double freq_cy_yr;
  uint32_t deg, reserved;
} EquinPoisFreq;

/* Header for the Sun SSB 3-axis Cartesian harmonic payload (56 bytes).
 * Followed by 3 axes, each storing {c0, c1}, omega[n_terms], cos[n_terms], sin[n_terms]. */
typedef struct {
  char magic[8];
  uint32_t version, n_terms, reserved, reserved2;
  double t_start, t_end, t_ref, time_scale;
} SunPoisHdr;

/* Shared header for argument-polynomial Poisson payloads: Moon (7 arg polys),
 * Nutation (5 arg polys), and Lunar Libration (6 arg polys) (64 bytes). */
typedef struct {
  char magic[8];
  uint32_t version, arg_poly_deg, poly_deg, n_terms, n_cols, reserved;
  double t_start, t_end, t_mid, t_half_yr;
} ArgPoisHdr;

/* Periodic term for Moon & Libration Poisson: integer multipliers of nonlinear
 * Delaunay arguments (D, l, l', F, W1) plus an optional linear frequency offset
 * (e.g., planetary Venus Great Inequality sidebands or lunar Chandler wobble). */
typedef struct {
  int8_t iD, il, ilp, iF, iW;
  uint8_t deg;
  uint16_t reserved;
  double extra_freq_cy_yr;
} MoonLibrTerm;

/* Periodic term for Earth Nutation Poisson: integer multipliers of the 5
 * IAU 1980 Delaunay arguments (l, l', F, D, Omega). */
typedef struct {
  int8_t il, ilp, iF, iD, iOm;
  uint8_t deg;
  uint16_t reserved;
} NutPoisTerm;

_Static_assert(sizeof(ChebPayloadHdr) == 48, "ChebPayloadHdr must be 48 bytes");
_Static_assert(sizeof(OuterPoisHdr) == 56, "OuterPoisHdr must be 56 bytes");
_Static_assert(sizeof(InnerPoisHdr) == 72, "InnerPoisHdr must be 72 bytes");
_Static_assert(sizeof(EquinPoisFreq) == 16, "EquinPoisFreq must be 16 bytes");
_Static_assert(sizeof(SunPoisHdr) == 56, "SunPoisHdr must be 56 bytes");
_Static_assert(sizeof(ArgPoisHdr) == 64, "ArgPoisHdr must be 64 bytes");
_Static_assert(sizeof(MoonLibrTerm) == 16, "MoonLibrTerm must be 16 bytes");
_Static_assert(sizeof(NutPoisTerm) == 8, "NutPoisTerm must be 8 bytes");

/* ---- In-memory slot representation ---- */
typedef struct {
  TeFormatKind fmt;
  int n_comp; /* 2 for nutation, 3 otherwise */
  double t_start, t_end;

  /* Chebyshev payload (RAM or streaming block cache) */
  uint32_t n_blocks, n_coeff;
  double block_days;
  uint64_t cheb_data_off; /* File offset to first coefficient double */
  double *cheb_ram;       /* Non-NULL if preloaded in RAM */
  double *cheb_cache;     /* [n_comp * n_coeff] single-block stream cache */
  int64_t cheb_cached_blk;

  /* Equinoctial outer/inner Poisson */
  uint32_t poly_deg, n_freqs, n_cols;
  uint32_t sun_poly_deg, n_sun_freqs, n_sun_cols;
  double t_mid, t_half_yr;
  EquinPoisFreq *freqs;
  double *coeffs;
  EquinPoisFreq *sun_freqs;
  double *sun_coeffs;

  /* Sun harmonic Poisson */
  uint32_t sun_n_terms;
  double sun_t_ref, sun_time_scale;
  double sun_c0[3], sun_c1[3];
  double *sun_omega[3], *sun_cos[3], *sun_sin[3];

  /* Argument-polynomial Poisson (Moon, Nutation, Libration) */
  uint32_t arg_poly_deg, n_arg_polys, n_terms;
  double *arg_poly;
  MoonLibrTerm *ml_terms;
  NutPoisTerm *nut_terms;
} TeSlot;

/* ---- Internal byte-source seam (FILE* streaming & memory-buffer adapters) ---- */
typedef struct TeByteSource {
  int (*read_at)(struct TeByteSource *src, uint64_t offset, void *dst,
                 size_t len);
  void (*close)(struct TeByteSource *src);
  uint64_t size;
  FILE *fp;
  const uint8_t *mem;
} TeByteSource;

typedef struct TeEphInternal {
  TeByteSource src; /* Kept alive when streaming Chebyshev or JPL DE */
  int has_src;
  TeConstEntry *consts;
  uint32_t n_consts;

  /* Native slots 0..12 */
  TeSlot slots[TE_N_SLOTS];

  /* Official JPL DE binary backend */
  int is_jpl;
  double jpl_ss[3];
  int32_t jpl_ipt[TE_N_SLOTS][3]; /* 0..11 + lpt at [12] */
  uint32_t jpl_rec_doubles;
  int64_t jpl_max_rec;
  int64_t jpl_cached_rec;
  double *jpl_rec_buf;
} TeEphInternal;

/* ---- Portable 64-bit file I/O & safety helpers ---- */

/* Guard malloc size multiplication against integer overflow on 32/64-bit hosts */
static int alloc_overflows(size_t count, size_t elem_size) {
  return elem_size != 0u && count > SIZE_MAX / elem_size;
}

/* 64-bit file seek required for multi-GB JPL DE441.eph (~2.79 GB) */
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

static int file_source_read_at(TeByteSource *src, uint64_t offset, void *dst,
                               size_t len) {
  if (!src || !src->fp || offset > src->size || len > src->size - offset)
    return -4;
  if (len == 0)
    return 0;
  if (seek64(src->fp, (int64_t)offset, SEEK_SET) != 0)
    return -4;
  return (fread(dst, 1, len, src->fp) == len) ? 0 : -4;
}

static void file_source_close(TeByteSource *src) {
  if (src && src->fp) {
    fclose(src->fp);
    src->fp = NULL;
  }
}

static int mem_source_read_at(TeByteSource *src, uint64_t offset, void *dst,
                              size_t len) {
  if (!src || !src->mem || offset > src->size || len > src->size - offset)
    return -4;
  if (len > 0)
    memcpy(dst, src->mem + offset, len);
  return 0;
}

static void mem_source_close(TeByteSource *src) {
  if (src)
    src->mem = NULL;
}

static int bs_read_at(TeByteSource *src, uint64_t offset, void *dst,
                      size_t len) {
  if (!src || !src->read_at)
    return -4;
  return src->read_at(src, offset, dst, len);
}

static int bs_read_seq(TeByteSource *src, uint64_t *cur, void *dst,
                       size_t len) {
  if (bs_read_at(src, *cur, dst, len) != 0)
    return -4;
  *cur += (uint64_t)len;
  return 0;
}

static void bs_close(TeByteSource *src) {
  if (src && src->close) {
    src->close(src);
    src->close = NULL;
    src->read_at = NULL;
  }
}

/* Strip trailing ASCII whitespace from fixed-width JPL constant names */
static void trim_right(char *s) {
  size_t n = strlen(s);
  while (n > 0 && isspace((unsigned char)s[n - 1]))
    s[--n] = '\0';
}

/*
 * Standalone magic lookup table mapping all 26 individual Chebyshev/Poisson
 * 8-byte file magics to their native DE441 slot (0..12) and payload format.
 * Each 8-byte magic follows `<4-char body, _-padded> + <CHEB|POIS>`.
 */
typedef struct {
  char magic[9];
  TeBodyId body_id;
  TeFormatKind fmt;
  int is_cheb;
} MagicEntry;

static const MagicEntry STANDALONE_MAGICS[] = {
    {"MERCCHEB", TE_BODY_MERCURY, TE_FMT_CHEB_3D, 1},
    {"VENUCHEB", TE_BODY_VENUS, TE_FMT_CHEB_3D, 1},
    {"EMB_CHEB", TE_BODY_EMB, TE_FMT_CHEB_3D, 1},
    {"MARSCHEB", TE_BODY_MARS, TE_FMT_CHEB_3D, 1},
    {"JUPTCHEB", TE_BODY_JUPITER, TE_FMT_CHEB_3D, 1},
    {"SATRCHEB", TE_BODY_SATURN, TE_FMT_CHEB_3D, 1},
    {"URANCHEB", TE_BODY_URANUS, TE_FMT_CHEB_3D, 1},
    {"NEPTCHEB", TE_BODY_NEPTUNE, TE_FMT_CHEB_3D, 1},
    {"PLUTCHEB", TE_BODY_PLUTO, TE_FMT_CHEB_3D, 1},
    {"MOONCHEB", TE_BODY_MOON_GEO, TE_FMT_CHEB_3D, 1},
    {"SUN_CHEB", TE_BODY_SUN, TE_FMT_CHEB_3D, 1},
    {"NUT_CHEB", TE_BODY_NUTATION, TE_FMT_CHEB_2D, 1},
    {"LIBRCHEB", TE_BODY_LIBRATION, TE_FMT_CHEB_3D, 1},

    {"MERCPOIS", TE_BODY_MERCURY, TE_FMT_POIS_INNER, 0},
    {"VENUPOIS", TE_BODY_VENUS, TE_FMT_POIS_INNER, 0},
    {"EMB_POIS", TE_BODY_EMB, TE_FMT_POIS_INNER, 0},
    {"MARSPOIS", TE_BODY_MARS, TE_FMT_POIS_INNER, 0},
    {"JUPTPOIS", TE_BODY_JUPITER, TE_FMT_POIS_OUTER, 0},
    {"SATRPOIS", TE_BODY_SATURN, TE_FMT_POIS_OUTER, 0},
    {"URANPOIS", TE_BODY_URANUS, TE_FMT_POIS_OUTER, 0},
    {"NEPTPOIS", TE_BODY_NEPTUNE, TE_FMT_POIS_OUTER, 0},
    {"PLUTPOIS", TE_BODY_PLUTO, TE_FMT_POIS_OUTER, 0},
    {"MOONPOIS", TE_BODY_MOON_GEO, TE_FMT_POIS_MOON, 0},
    {"SUN_POIS", TE_BODY_SUN, TE_FMT_POIS_SUN, 0},
    {"NUT_POIS", TE_BODY_NUTATION, TE_FMT_POIS_NUT, 0},
    {"LIBRPOIS", TE_BODY_LIBRATION, TE_FMT_POIS_LIBR, 0}};

static const MagicEntry *find_standalone_magic(const char magic[8]) {
  size_t n = sizeof(STANDALONE_MAGICS) / sizeof(STANDALONE_MAGICS[0]);
  for (size_t i = 0; i < n; ++i) {
    if (memcmp(magic, STANDALONE_MAGICS[i].magic, 8) == 0)
      return &STANDALONE_MAGICS[i];
  }
  return NULL;
}

/* Release all heap buffers owned by one mounted slot and reset to zero */
static void free_slot(TeSlot *s) {
  free(s->cheb_ram);
  free(s->cheb_cache);
  free(s->freqs);
  free(s->coeffs);
  free(s->sun_freqs);
  free(s->sun_coeffs);
  for (int a = 0; a < 3; ++a) {
    free(s->sun_omega[a]);
    free(s->sun_cos[a]);
    free(s->sun_sin[a]);
  }
  free(s->arg_poly);
  free(s->ml_terms);
  free(s->nut_terms);
  memset(s, 0, sizeof(*s));
}

/*
 * Verify that the sum of polynomial columns (poly_deg + 1) plus 2*(deg + 1)
 * columns per periodic frequency matches the header's `n_cols` count exactly,
 * preventing out-of-bounds reads on malformed/truncated files.
 */
static int validate_freq_cols(uint32_t poly_deg, uint32_t n_freqs,
                              uint32_t n_cols, const EquinPoisFreq *freqs) {
  uint64_t expected = (uint64_t)poly_deg + 1u;
  if (expected > (uint64_t)n_cols)
    return -1;
  for (uint32_t i = 0; i < n_freqs; ++i) {
    uint64_t tc = 2u * ((uint64_t)freqs[i].deg + 1u);
    if (tc > (uint64_t)n_cols - expected)
      return -1;
    expected += tc;
  }
  return (expected == (uint64_t)n_cols) ? 0 : -1;
}

/*
 * Load one native payload (Chebyshev or Poisson) from `fp` starting at
 * `byte_offset` into slot `s`.
 *   - For standalone files, `byte_offset` is 0 and `byte_size` is the file size.
 *   - For combined TE441c/TE441p bundles, `byte_offset`/`byte_size` come from
 *     the container TOC entry.
 *   - Poisson payloads are tiny and always loaded into RAM; Chebyshev payloads
 *     are either preloaded (`load_cheb_in_ram != 0`) or allocate a single-block
 *     streaming cache (`per_blk` doubles).
 */
static int load_native_slot(TeByteSource *src, uint64_t byte_offset,
                            uint64_t byte_size, const MagicEntry *me,
                            int load_cheb_in_ram, TeSlot *s) {
  memset(s, 0, sizeof(*s));
  s->cheb_cached_blk = -1;
  uint64_t cur = byte_offset;

  if (me->fmt == TE_FMT_CHEB_3D || me->fmt == TE_FMT_CHEB_2D) {
    ChebPayloadHdr h;
    if (bs_read_seq(src, &cur, &h, sizeof(h)) != 0)
      return -4;
    if (memcmp(h.magic, me->magic, 8) != 0 || h.version != 1u ||
        h.n_blocks == 0u || h.n_coeff == 0u || !isfinite(h.t_start) ||
        !isfinite(h.t_end) || !isfinite(h.block_days) || h.t_end < h.t_start ||
        h.block_days <= 0.0) {
      return -2;
    }
    int nc = (me->fmt == TE_FMT_CHEB_2D) ? 2 : 3;
    size_t per_blk = (size_t)nc * (size_t)h.n_coeff;
    if (alloc_overflows((size_t)h.n_blocks, per_blk) ||
        alloc_overflows((size_t)h.n_blocks * per_blk, sizeof(double)))
      return -3;
    uint64_t need_bytes = (uint64_t)sizeof(h) + (uint64_t)h.n_blocks *
                                                    (uint64_t)per_blk *
                                                    sizeof(double);
    if (byte_size > 0 && need_bytes > byte_size)
      return -4;

    s->fmt = me->fmt;
    s->n_comp = nc;
    s->t_start = h.t_start;
    s->t_end = h.t_end;
    s->n_blocks = h.n_blocks;
    s->n_coeff = h.n_coeff;
    s->block_days = h.block_days;
    s->cheb_data_off = byte_offset + sizeof(h);

    if (load_cheb_in_ram) {
      size_t total_d = (size_t)h.n_blocks * per_blk;
      s->cheb_ram = (double *)malloc(total_d * sizeof(double));
      if (!s->cheb_ram)
        return -3;
      if (bs_read_seq(src, &cur, s->cheb_ram, total_d * sizeof(double)) != 0)
        return -4;
    } else {
      s->cheb_cache = (double *)malloc(per_blk * sizeof(double));
      if (!s->cheb_cache)
        return -3;
    }
    return 0;
  }

  if (me->fmt == TE_FMT_POIS_OUTER) {
    OuterPoisHdr h;
    if (bs_read_seq(src, &cur, &h, sizeof(h)) != 0)
      return -4;
    if (memcmp(h.magic, me->magic, 8) != 0 || h.version != 1u ||
        h.n_cols == 0u || !isfinite(h.t_start) || !isfinite(h.t_end) ||
        !isfinite(h.t_mid) || !isfinite(h.t_half_yr) || h.t_end < h.t_start ||
        h.t_half_yr <= 0.0)
      return -2;
    if (alloc_overflows((size_t)h.n_freqs, sizeof(EquinPoisFreq)) ||
        alloc_overflows((size_t)h.n_cols, 6u * sizeof(double)))
      return -3;
    uint64_t need_bytes = (uint64_t)sizeof(h) +
                          (uint64_t)h.n_freqs * sizeof(EquinPoisFreq) +
                          6ULL * (uint64_t)h.n_cols * sizeof(double);
    if (byte_size > 0 && need_bytes > byte_size)
      return -4;
    if (h.n_freqs > 0) {
      s->freqs =
          (EquinPoisFreq *)malloc((size_t)h.n_freqs * sizeof(EquinPoisFreq));
      if (!s->freqs)
        return -3;
    }
    size_t nc_tot = 6u * (size_t)h.n_cols;
    s->coeffs = (double *)malloc(nc_tot * sizeof(double));
    if (!s->coeffs)
      return -3;
    if ((h.n_freqs > 0 &&
         bs_read_seq(src, &cur, s->freqs,
                     (size_t)h.n_freqs * sizeof(EquinPoisFreq)) != 0) ||
        bs_read_seq(src, &cur, s->coeffs, nc_tot * sizeof(double)) != 0)
      return -4;
    if (validate_freq_cols(h.poly_deg, h.n_freqs, h.n_cols, s->freqs) != 0)
      return -2;

    s->fmt = me->fmt;
    s->n_comp = 3;
    s->t_start = h.t_start;
    s->t_end = h.t_end;
    s->t_mid = h.t_mid;
    s->t_half_yr = h.t_half_yr;
    s->poly_deg = h.poly_deg;
    s->n_freqs = h.n_freqs;
    s->n_cols = h.n_cols;
    return 0;
  }

  if (me->fmt == TE_FMT_POIS_INNER) {
    InnerPoisHdr h;
    if (bs_read_seq(src, &cur, &h, sizeof(h)) != 0)
      return -4;
    if (memcmp(h.magic, me->magic, 8) != 0 || h.version != 1u ||
        h.n_cols == 0u || h.n_sun_cols == 0u || !isfinite(h.t_start) ||
        !isfinite(h.t_end) || !isfinite(h.t_mid) || !isfinite(h.t_half_yr) ||
        h.t_end < h.t_start || h.t_half_yr <= 0.0)
      return -2;
    if (alloc_overflows((size_t)h.n_freqs, sizeof(EquinPoisFreq)) ||
        alloc_overflows((size_t)h.n_cols, 6u * sizeof(double)) ||
        alloc_overflows((size_t)h.n_sun_freqs, sizeof(EquinPoisFreq)) ||
        alloc_overflows((size_t)h.n_sun_cols, 3u * sizeof(double)))
      return -3;
    uint64_t need_bytes =
        (uint64_t)sizeof(h) + (uint64_t)h.n_freqs * sizeof(EquinPoisFreq) +
        6ULL * (uint64_t)h.n_cols * sizeof(double) +
        (uint64_t)h.n_sun_freqs * sizeof(EquinPoisFreq) +
        3ULL * (uint64_t)h.n_sun_cols * sizeof(double);
    if (byte_size > 0 && need_bytes > byte_size)
      return -4;
    if (h.n_freqs > 0) {
      s->freqs =
          (EquinPoisFreq *)malloc((size_t)h.n_freqs * sizeof(EquinPoisFreq));
      if (!s->freqs)
        return -3;
    }
    size_t nc_tot = 6u * (size_t)h.n_cols;
    s->coeffs = (double *)malloc(nc_tot * sizeof(double));
    if (!s->coeffs)
      return -3;
    if (h.n_sun_freqs > 0) {
      s->sun_freqs = (EquinPoisFreq *)malloc((size_t)h.n_sun_freqs *
                                             sizeof(EquinPoisFreq));
      if (!s->sun_freqs)
        return -3;
    }
    size_t nsc_tot = 3u * (size_t)h.n_sun_cols;
    s->sun_coeffs = (double *)malloc(nsc_tot * sizeof(double));
    if (!s->sun_coeffs)
      return -3;
    if ((h.n_freqs > 0 &&
         bs_read_seq(src, &cur, s->freqs,
                     (size_t)h.n_freqs * sizeof(EquinPoisFreq)) != 0) ||
        bs_read_seq(src, &cur, s->coeffs, nc_tot * sizeof(double)) != 0 ||
        (h.n_sun_freqs > 0 &&
         bs_read_seq(src, &cur, s->sun_freqs,
                     (size_t)h.n_sun_freqs * sizeof(EquinPoisFreq)) != 0) ||
        bs_read_seq(src, &cur, s->sun_coeffs, nsc_tot * sizeof(double)) != 0)
      return -4;
    if (validate_freq_cols(h.poly_deg, h.n_freqs, h.n_cols, s->freqs) != 0 ||
        validate_freq_cols(h.sun_poly_deg, h.n_sun_freqs, h.n_sun_cols,
                           s->sun_freqs) != 0)
      return -2;

    s->fmt = me->fmt;
    s->n_comp = 3;
    s->t_start = h.t_start;
    s->t_end = h.t_end;
    s->t_mid = h.t_mid;
    s->t_half_yr = h.t_half_yr;
    s->poly_deg = h.poly_deg;
    s->n_freqs = h.n_freqs;
    s->n_cols = h.n_cols;
    s->sun_poly_deg = h.sun_poly_deg;
    s->n_sun_freqs = h.n_sun_freqs;
    s->n_sun_cols = h.n_sun_cols;
    return 0;
  }

  if (me->fmt == TE_FMT_POIS_SUN) {
    SunPoisHdr h;
    if (bs_read_seq(src, &cur, &h, sizeof(h)) != 0)
      return -4;
    if (memcmp(h.magic, me->magic, 8) != 0 || h.version != 1u ||
        !isfinite(h.t_start) || !isfinite(h.t_end) || !isfinite(h.t_ref) ||
        !isfinite(h.time_scale) || h.t_end < h.t_start || h.time_scale <= 0.0)
      return -2;
    uint32_t n = h.n_terms;
    if (alloc_overflows((size_t)n, sizeof(double)))
      return -3;
    uint64_t need_bytes =
        (uint64_t)sizeof(h) + 3ULL * (2ULL + 3ULL * (uint64_t)n) * sizeof(double);
    if (byte_size > 0 && need_bytes > byte_size)
      return -4;
    for (int a = 0; a < 3; ++a) {
      double meta[2];
      if (bs_read_seq(src, &cur, meta, sizeof(meta)) != 0)
        return -4;
      s->sun_c0[a] = meta[0];
      s->sun_c1[a] = meta[1];
      if (n > 0) {
        s->sun_omega[a] = (double *)malloc((size_t)n * sizeof(double));
        s->sun_cos[a] = (double *)malloc((size_t)n * sizeof(double));
        s->sun_sin[a] = (double *)malloc((size_t)n * sizeof(double));
        if (!s->sun_omega[a] || !s->sun_cos[a] || !s->sun_sin[a])
          return -3;
        if (bs_read_seq(src, &cur, s->sun_omega[a], (size_t)n * sizeof(double)) !=
                0 ||
            bs_read_seq(src, &cur, s->sun_cos[a], (size_t)n * sizeof(double)) !=
                0 ||
            bs_read_seq(src, &cur, s->sun_sin[a], (size_t)n * sizeof(double)) !=
                0)
          return -4;
      }
    }
    s->fmt = me->fmt;
    s->n_comp = 3;
    s->t_start = h.t_start;
    s->t_end = h.t_end;
    s->sun_n_terms = n;
    s->sun_t_ref = h.t_ref;
    s->sun_time_scale = h.time_scale;
    return 0;
  }

  if (me->fmt == TE_FMT_POIS_MOON || me->fmt == TE_FMT_POIS_NUT ||
      me->fmt == TE_FMT_POIS_LIBR) {
    ArgPoisHdr h;
    if (bs_read_seq(src, &cur, &h, sizeof(h)) != 0)
      return -4;
    if (memcmp(h.magic, me->magic, 8) != 0 || h.version != 1u ||
        h.arg_poly_deg > 32u || h.n_cols == 0u || !isfinite(h.t_start) ||
        !isfinite(h.t_end) || !isfinite(h.t_mid) || !isfinite(h.t_half_yr) ||
        h.t_end < h.t_start || h.t_half_yr <= 0.0)
      return -2;

    uint32_t n_ap = (me->fmt == TE_FMT_POIS_MOON)
                        ? 7u
                        : ((me->fmt == TE_FMT_POIS_LIBR) ? 6u : 5u);
    int n_comp = (me->fmt == TE_FMT_POIS_NUT) ? 2 : 3;
    size_t ap_cnt = (size_t)n_ap * ((size_t)h.arg_poly_deg + 1u);
    if (alloc_overflows((size_t)h.n_cols, (size_t)n_comp * sizeof(double)))
      return -3;
    size_t c_cnt = (size_t)n_comp * (size_t)h.n_cols;
    uint64_t term_sz =
        (me->fmt == TE_FMT_POIS_NUT) ? sizeof(NutPoisTerm) : sizeof(MoonLibrTerm);
    uint64_t need_bytes = (uint64_t)sizeof(h) +
                          (uint64_t)ap_cnt * sizeof(double) +
                          (uint64_t)h.n_terms * term_sz +
                          (uint64_t)c_cnt * sizeof(double);
    if (byte_size > 0 && need_bytes > byte_size)
      return -4;

    s->arg_poly = (double *)malloc(ap_cnt * sizeof(double));
    if (!s->arg_poly)
      return -3;
    if (bs_read_seq(src, &cur, s->arg_poly, ap_cnt * sizeof(double)) != 0)
      return -4;

    uint64_t expected = (uint64_t)h.poly_deg + 1u;
    if (expected > (uint64_t)h.n_cols)
      return -2;

    if (me->fmt == TE_FMT_POIS_NUT) {
      if (alloc_overflows((size_t)h.n_terms, sizeof(NutPoisTerm)))
        return -3;
      if (h.n_terms > 0) {
        s->nut_terms =
            (NutPoisTerm *)malloc((size_t)h.n_terms * sizeof(NutPoisTerm));
        if (!s->nut_terms)
          return -3;
        if (bs_read_seq(src, &cur, s->nut_terms,
                        (size_t)h.n_terms * sizeof(NutPoisTerm)) != 0)
          return -4;
        for (uint32_t i = 0; i < h.n_terms; ++i) {
          uint64_t tc = 2u * ((uint64_t)s->nut_terms[i].deg + 1u);
          if (tc > (uint64_t)h.n_cols - expected)
            return -2;
          expected += tc;
        }
      }
    } else {
      if (alloc_overflows((size_t)h.n_terms, sizeof(MoonLibrTerm)))
        return -3;
      if (h.n_terms > 0) {
        s->ml_terms =
            (MoonLibrTerm *)malloc((size_t)h.n_terms * sizeof(MoonLibrTerm));
        if (!s->ml_terms)
          return -3;
        if (bs_read_seq(src, &cur, s->ml_terms,
                        (size_t)h.n_terms * sizeof(MoonLibrTerm)) != 0)
          return -4;
        for (uint32_t i = 0; i < h.n_terms; ++i) {
          uint64_t tc = 2u * ((uint64_t)s->ml_terms[i].deg + 1u);
          if (tc > (uint64_t)h.n_cols - expected)
            return -2;
          expected += tc;
        }
      }
    }
    if (expected != (uint64_t)h.n_cols)
      return -2;

    s->coeffs = (double *)malloc(c_cnt * sizeof(double));
    if (!s->coeffs)
      return -3;
    if (bs_read_seq(src, &cur, s->coeffs, c_cnt * sizeof(double)) != 0)
      return -4;

    s->fmt = me->fmt;
    s->n_comp = n_comp;
    s->t_start = h.t_start;
    s->t_end = h.t_end;
    s->t_mid = h.t_mid;
    s->t_half_yr = h.t_half_yr;
    s->arg_poly_deg = h.arg_poly_deg;
    s->n_arg_polys = n_ap;
    s->poly_deg = h.poly_deg;
    s->n_terms = h.n_terms;
    s->n_cols = h.n_cols;
    return 0;
  }

  return -2;
}

/*
 * Detect and mount an official JPL binary ephemeris (DE441.eph / DE4xx).
 *
 * JPL binary files consist of fixed-length records of `rec_doubles` doubles:
 *   - Record 0: 3x84-byte title lines, first 400 6-char constant names at byte
 *     252, span `ss[3]` (t_start, t_end, granule_days) at 2652, `ncon` at 2676,
 *     `AU` at 2680, `EMRAT` at 2688, `ipt[0..11][3]` at 2696, `denum` at 2840,
 *     `lpt` (`ipt[12]`, Lunar Librations) at 2844, and overflow constant names
 *     (400..ncon-1) starting at byte 2856.
 *   - Record 1: IEEE-754 double values for all `ncon` constants.
 *   - Records 2..(2 + n_recs - 1): Chebyshev data blocks covering `ss[2]` days.
 */
static int try_open_jpl_de(TeByteSource *src, TeEph *eph) {
  if (src->size < 2ULL * 4096ULL)
    return -2;

  /* Read initial header portion (4096 bytes covers ttl, cnam[0..399], ss, ncon,
   * au, emrat, ipt, denum, lpt) */
  unsigned char hdr[4096];
  if (bs_read_at(src, 0ULL, hdr, sizeof(hdr)) != 0)
    return -4;

  /* Sanity checks for JPL DE binary header */
  if (memcmp(hdr, "JPL Planetary Ephemeris DE", 26) != 0)
    return -2;

  double ss[3], au_km, emrat;
  int32_t ncon, denum, ipt12[12][3], lpt[3];
  memcpy(ss, hdr + 2652, 24);
  memcpy(&ncon, hdr + 2676, 4);
  memcpy(&au_km, hdr + 2680, 8);
  memcpy(&emrat, hdr + 2688, 8);
  memcpy(ipt12, hdr + 2696, 144);
  memcpy(&denum, hdr + 2840, 4);
  memcpy(lpt, hdr + 2844, 12);

  if (!isfinite(ss[0]) || !isfinite(ss[1]) || !isfinite(ss[2]) ||
      ss[1] <= ss[0] || ss[2] <= 0.0 || !isfinite(au_km) || au_km < 1e8 ||
      !isfinite(emrat) || emrat < 50.0 || emrat > 100.0 || ncon <= 0 ||
      ncon > 2000 || denum < 100 || denum > 9999) {
    return -2;
  }

  /* Deduce record length (in doubles) from highest pointer in ipt[0..11] and
   * lpt */
  uint32_t rec_doubles = 2u;
  for (int i = 0; i < 12; ++i) {
    if (ipt12[i][0] > 0 && ipt12[i][1] > 0 && ipt12[i][2] > 0) {
      uint64_t ncomp = (i == 11) ? 2ULL : 3ULL;
      uint64_t end_d = (uint64_t)(ipt12[i][0] - 1) +
                       ncomp * (uint64_t)ipt12[i][1] * (uint64_t)ipt12[i][2];
      if (end_d > 4096ULL)
        return -2;
      if ((uint32_t)end_d > rec_doubles)
        rec_doubles = (uint32_t)end_d;
    }
  }
  if (lpt[0] > 0 && lpt[1] > 0 && lpt[2] > 0) {
    uint64_t end_d = (uint64_t)(lpt[0] - 1) +
                     3ULL * (uint64_t)lpt[1] * (uint64_t)lpt[2];
    if (end_d > 4096ULL)
      return -2;
    if ((uint32_t)end_d > rec_doubles)
      rec_doubles = (uint32_t)end_d;
  }
  if (rec_doubles < 100u || rec_doubles > 4096u ||
      (uint32_t)ncon > rec_doubles)
    return -2;

  uint64_t rec_bytes = (uint64_t)rec_doubles * (uint64_t)sizeof(double);
  double n_recs_d = (ss[1] - ss[0]) / ss[2];
  if (!isfinite(n_recs_d) || n_recs_d < 1.0 || n_recs_d > 1e12)
    return -2;
  int64_t n_recs = (int64_t)llround(n_recs_d);
  if (n_recs <= 0 || (uint64_t)n_recs > (UINT64_MAX / rec_bytes) - 2ULL ||
      src->size < (2ULL + (uint64_t)n_recs) * rec_bytes)
    return -4;

  /* Read full Record 0 + Record 1 to extract all ncon exact constants */
  unsigned char *rec0 = (unsigned char *)malloc((size_t)rec_bytes);
  double *cvals = (double *)malloc((size_t)rec_doubles * sizeof(double));
  if (!rec0 || !cvals) {
    free(rec0);
    free(cvals);
    return -3;
  }

  if (bs_read_at(src, 0ULL, rec0, (size_t)rec_bytes) != 0 ||
      bs_read_at(src, rec_bytes, cvals, (size_t)rec_bytes) != 0) {
    free(rec0);
    free(cvals);
    return -4;
  }

  TeEphInternal *im = eph->impl;
  im->consts = (TeConstEntry *)calloc((size_t)ncon, sizeof(TeConstEntry));
  im->jpl_rec_buf = (double *)malloc((size_t)rec_doubles * sizeof(double));
  if (!im->consts || !im->jpl_rec_buf) {
    free(rec0);
    free(cvals);
    return -3;
  }

  for (int i = 0; i < ncon && (uint32_t)i < rec_doubles; ++i) {
    size_t name_off =
        (i < 400) ? (252u + (size_t)i * 6u) : (2856u + (size_t)(i - 400) * 6u);
    if (name_off + 6u <= (size_t)rec_bytes) {
      char nm[7];
      memcpy(nm, rec0 + name_off, 6);
      nm[6] = '\0';
      trim_right(nm);
      memcpy(im->consts[i].name, nm, strlen(nm) + 1);
      im->consts[i].value = cvals[i];
    }
  }
  free(rec0);
  free(cvals);

  im->is_jpl = 1;
  im->n_consts = (uint32_t)ncon;
  im->jpl_rec_doubles = rec_doubles;
  im->jpl_max_rec = n_recs - 1;
  im->jpl_cached_rec = -1;
  memcpy(im->jpl_ss, ss, sizeof(ss));
  uint32_t mask = 0u;
  for (int i = 0; i < 12; ++i) {
    memcpy(im->jpl_ipt[i], ipt12[i], 12);
    if (ipt12[i][0] > 0 && ipt12[i][1] > 0 && ipt12[i][2] > 0)
      mask |= (1u << (unsigned)i);
  }
  memcpy(im->jpl_ipt[12], lpt, 12);
  if (lpt[0] > 0 && lpt[1] > 0 && lpt[2] > 0)
    mask |= (1u << 12u);

  eph->info.kind = TE_FILE_JPL_DE;
  eph->info.in_memory = 0;
  eph->info.body_mask = mask;
  eph->info.n_constants = (uint32_t)ncon;
  eph->info.jpl_denum = denum;
  eph->info.t_start = ss[0];
  eph->info.t_end = ss[1];
  eph->info.au_km = au_km;
  eph->info.emrat = emrat;
  im->src = *src;
  im->has_src = 1;
  memset(src, 0, sizeof(*src));
  return 0;
}

/*
 * ============================================================================
 * Public Lifecycle & Inspection API
 * ============================================================================
 * `open_from_source()` auto-detects the format from any TeByteSource adapter:
 *   1. Combined container ("TE441C\0\0" or "TE441P\0\0")
 *   2. Any of the 26 standalone Chebyshev or Poisson per-body `.bin` files
 *   3. Official JPL binary ephemeris ("JPL Planetary Ephemeris DE...")
 * Takes ownership of `*src` and closes it on error or when fully preloaded.
 */
static int open_from_source(TeByteSource *src, TeLoadMode mode, TeEph *eph) {
  if (src->size < 48ULL) {
    bs_close(src);
    return -2;
  }

  char magic[8];
  if (bs_read_at(src, 0ULL, magic, 8u) != 0) {
    bs_close(src);
    return -4;
  }

  eph->impl = (TeEphInternal *)calloc(1, sizeof(TeEphInternal));
  if (!eph->impl) {
    bs_close(src);
    return -3;
  }
  eph->impl->jpl_cached_rec = -1;

  /* Case 1: Combined TE441c / TE441p bundle */
  const char magic_c[8] = {'T', 'E', '4', '4', '1', 'C', '\0', '\0'};
  const char magic_p[8] = {'T', 'E', '4', '4', '1', 'P', '\0', '\0'};
  if (memcmp(magic, magic_c, 8) == 0 || memcmp(magic, magic_p, 8) == 0) {
    int is_cheb_bundle = (memcmp(magic, magic_c, 8) == 0);
    TeContainerHeader ch;
    if (bs_read_at(src, 0ULL, &ch, sizeof(ch)) != 0) {
      te_close(eph);
      bs_close(src);
      return -4;
    }
    if (ch.version != 1u || ch.n_entries == 0u || ch.n_entries > TE_N_SLOTS ||
        !isfinite(ch.t_start) || !isfinite(ch.t_end) || ch.t_end < ch.t_start ||
        !isfinite(ch.au_km) || !isfinite(ch.emrat) || ch.emrat <= 0.0) {
      te_close(eph);
      bs_close(src);
      return -2;
    }

    TeTocEntry toc[TE_N_SLOTS];
    if (bs_read_at(src, sizeof(ch), toc,
                   (size_t)ch.n_entries * sizeof(TeTocEntry)) != 0) {
      te_close(eph);
      bs_close(src);
      return -4;
    }

    /* Load embedded DE441 constants table if present */
    if ((ch.flags & 1u) && ch.n_constants > 0u && ch.const_offset > 0u) {
      uint64_t const_bytes = (uint64_t)ch.n_constants * sizeof(TeConstEntry);
      if (ch.n_constants > 4096u || ch.const_offset > src->size ||
          const_bytes > src->size - ch.const_offset) {
        te_close(eph);
        bs_close(src);
        return -2;
      }
      eph->impl->consts =
          (TeConstEntry *)malloc((size_t)ch.n_constants * sizeof(TeConstEntry));
      if (!eph->impl->consts) {
        te_close(eph);
        bs_close(src);
        return -3;
      }
      if (bs_read_at(src, ch.const_offset, eph->impl->consts,
                     (size_t)const_bytes) != 0) {
        te_close(eph);
        bs_close(src);
        return -4;
      }
      for (uint32_t i = 0; i < ch.n_constants; ++i)
        eph->impl->consts[i].name[7] = '\0';
      eph->impl->n_consts = ch.n_constants;
    }

    int load_cheb_in_ram =
        (mode == TE_LOAD_MEMORY) ||
        (mode == TE_LOAD_AUTO && src->size <= TE_AUTO_RAM_LIMIT);
    int needs_src = 0;
    uint32_t mask = 0u;

    for (uint32_t i = 0; i < ch.n_entries; ++i) {
      if (toc[i].body_id >= TE_N_SLOTS ||
          (mask & (1u << toc[i].body_id)) != 0u ||
          toc[i].byte_offset > src->size ||
          toc[i].byte_size > src->size - toc[i].byte_offset) {
        te_close(eph);
        bs_close(src);
        return -2;
      }
      const MagicEntry *me = find_standalone_magic(toc[i].payload_magic);
      if (!me || (uint32_t)me->body_id != toc[i].body_id ||
          toc[i].format_kind != (uint32_t)me->fmt ||
          (me->is_cheb != 0) != (is_cheb_bundle != 0)) {
        te_close(eph);
        bs_close(src);
        return -2;
      }
      int rc =
          load_native_slot(src, toc[i].byte_offset, toc[i].byte_size, me,
                           load_cheb_in_ram, &eph->impl->slots[toc[i].body_id]);
      if (rc != 0) {
        te_close(eph);
        bs_close(src);
        return rc;
      }
      mask |= (1u << toc[i].body_id);
      if (me->is_cheb && !load_cheb_in_ram)
        needs_src = 1;
    }

    eph->info.kind = is_cheb_bundle ? TE_FILE_TE441C : TE_FILE_TE441P;
    eph->info.in_memory = needs_src ? 0 : 1;
    eph->info.body_mask = mask;
    eph->info.n_constants = eph->impl->n_consts;
    eph->info.jpl_denum = 441;
    eph->info.t_start = ch.t_start;
    eph->info.t_end = ch.t_end;
    eph->info.au_km = ch.au_km;
    eph->info.emrat = ch.emrat;

    if (needs_src) {
      eph->impl->src = *src;
      eph->impl->has_src = 1;
      memset(src, 0, sizeof(*src));
    } else {
      bs_close(src);
    }
    return 0;
  }

  /* Case 2: Any of the 26 standalone per-body Chebyshev or Poisson .bin files
   */
  const MagicEntry *me = find_standalone_magic(magic);
  if (me) {
    int load_cheb_in_ram =
        (mode == TE_LOAD_MEMORY) ||
        (mode == TE_LOAD_AUTO && src->size <= TE_AUTO_RAM_LIMIT);
    int rc = load_native_slot(src, 0ULL, src->size, me, load_cheb_in_ram,
                              &eph->impl->slots[me->body_id]);
    if (rc != 0) {
      te_close(eph);
      bs_close(src);
      return rc;
    }

    int needs_src = (me->is_cheb && !load_cheb_in_ram);
    eph->info.kind = me->is_cheb ? TE_FILE_SINGLE_CHEB : TE_FILE_SINGLE_POIS;
    eph->info.in_memory = needs_src ? 0 : 1;
    eph->info.body_mask = (1u << (unsigned)me->body_id);
    eph->info.n_constants = 0u;
    eph->info.jpl_denum = 441;
    eph->info.t_start = eph->impl->slots[me->body_id].t_start;
    eph->info.t_end = eph->impl->slots[me->body_id].t_end;
    eph->info.au_km = TE441_DE441_AU_KM;
    eph->info.emrat = TE441_DE441_EMRAT;

    if (needs_src) {
      eph->impl->src = *src;
      eph->impl->has_src = 1;
      memset(src, 0, sizeof(*src));
    } else {
      bs_close(src);
    }
    return 0;
  }

  /* Case 3: Official JPL binary ephemeris (DE441.eph / DE4xx) */
  int rc = try_open_jpl_de(src, eph);
  if (rc != 0) {
    te_close(eph);
    bs_close(src);
    return rc;
  }
  return 0;
}

int te_open(const char *path, TeLoadMode mode, TeEph *eph) {
  if (!path || !eph)
    return -1;
  memset(eph, 0, sizeof(*eph));

  FILE *fp = fopen(path, "rb");
  if (!fp)
    return -1;

  if (seek64(fp, 0, SEEK_END) != 0) {
    fclose(fp);
    return -4;
  }
  int64_t file_size = tell64(fp);
  if (file_size < 0) {
    fclose(fp);
    return -4;
  }

  TeByteSource src;
  memset(&src, 0, sizeof(src));
  src.read_at = file_source_read_at;
  src.close = file_source_close;
  src.size = (uint64_t)file_size;
  src.fp = fp;
  return open_from_source(&src, mode, eph);
}

int te_open_memory(const void *buf, size_t size, TeLoadMode mode, TeEph *eph) {
  if (!buf || !eph)
    return -1;
  memset(eph, 0, sizeof(*eph));

  TeByteSource src;
  memset(&src, 0, sizeof(src));
  src.read_at = mem_source_read_at;
  src.close = mem_source_close;
  src.size = (uint64_t)size;
  src.mem = (const uint8_t *)buf;
  return open_from_source(&src, mode, eph);
}

void te_close(TeEph *eph) {
  if (!eph)
    return;
  if (eph->impl) {
    if (eph->impl->has_src)
      bs_close(&eph->impl->src);
    free(eph->impl->consts);
    free(eph->impl->jpl_rec_buf);
    for (int i = 0; i < TE_N_SLOTS; ++i)
      free_slot(&eph->impl->slots[i]);
    free(eph->impl);
  }
  memset(eph, 0, sizeof(*eph));
}

int te_has_body(const TeEph *eph, TeBodyId body_id) {
  if (!eph || !eph->impl)
    return 0;
  if ((int)body_id >= 0 && (int)body_id < TE_N_SLOTS) {
    return (eph->info.body_mask & (1u << (unsigned)body_id)) ? 1 : 0;
  }
  if (body_id == TE_BODY_EARTH_SSB || body_id == TE_BODY_MOON_SSB) {
    uint32_t need =
        (1u << (unsigned)TE_BODY_EMB) | (1u << (unsigned)TE_BODY_MOON_GEO);
    return ((eph->info.body_mask & need) == need) ? 1 : 0;
  }
  if (body_id == TE_BODY_SSB)
    return 1;
  return 0;
}

/*
 * ============================================================================
 * Native Payload Evaluators (Chebyshev & Poisson)
 * ============================================================================
 */

/*
 * Evaluate an `n_comp`-component Chebyshev polynomial of `nc` terms over
 * `[t0, t1]` (JED) using the standard forward recurrence:
 *   T_0(x) = 1,  T_1(x) = x,  T_k(x) = 2x T_{k-1}(x) - T_{k-2}(x)
 *   T'_0(x) = 0, T'_1(x) = 1, T'_k(x) = 2 T_{k-1}(x) + 2x T'_{k-1}(x) - T'_{k-2}(x)
 * where x = 2*(jed - t0)/(t1 - t0) - 1 in [-1, 1]. Derivatives are scaled by
 * dx/dt = 2 / ((t1 - t0) * 86400) to convert to per-second units (km/s or rad/s).
 */
static void eval_cheb_poly(const double *block_c, int n_comp, uint32_t nc,
                           double t0, double t1, double jed, double *val,
                           double *rate) {
  double span = t1 - t0;
  double x = (2.0 * (jed - t0) / span) - 1.0;
  if (x < -1.0)
    x = -1.0;
  if (x > 1.0)
    x = 1.0;
  double two_x = 2.0 * x;
  double vscale = 2.0 / (span * SEC_PER_DAY);

  for (int a = 0; a < n_comp; ++a) {
    const double *c = &block_c[(size_t)a * (size_t)nc];
    double tp = 1.0, tc = x, dp = 0.0, dc = 1.0;
    double p = c[0] + ((nc > 1u) ? (c[1] * x) : 0.0);
    double v = (nc > 1u) ? c[1] : 0.0;
    for (uint32_t k = 2u; k < nc; ++k) {
      double tk = two_x * tc - tp;
      double dk = 2.0 * tc + two_x * dc - dp;
      p += c[k] * tk;
      v += c[k] * dk;
      tp = tc;
      tc = tk;
      dp = dc;
      dc = dk;
    }
    val[a] = p;
    if (rate)
      rate[a] = v * vscale;
  }
}

/*
 * Locate the Chebyshev segment containing `jed`, fetch its coefficients from
 * RAM or the per-slot 1-block disk cache, and evaluate position/rate.
 */
static int eval_slot_cheb(TeEphInternal *im, TeSlot *s, double jed, double *val,
                          double *rate) {
  if (!(jed >= s->t_start && jed <= s->t_end))
    return -1;

  double idx_d = floor((jed - s->t_start) / s->block_days);
  uint32_t blk = (idx_d < 0.0) ? 0u : (uint32_t)idx_d;
  if (blk >= s->n_blocks)
    blk = s->n_blocks - 1u;

  double t0 = s->t_start + (double)blk * s->block_days;
  double t1 = t0 + s->block_days;
  if (t1 > s->t_end)
    t1 = s->t_end;
  if (t1 <= t0)
    return -1;

  size_t per_blk = (size_t)s->n_comp * (size_t)s->n_coeff;
  const double *c_ptr = NULL;

  if (s->cheb_ram) {
    c_ptr = &s->cheb_ram[(size_t)blk * per_blk];
  } else {
    if (!im->has_src || !s->cheb_cache)
      return -4;
    if ((int64_t)blk != s->cheb_cached_blk) {
      uint64_t off =
          s->cheb_data_off + (uint64_t)blk * (uint64_t)per_blk * sizeof(double);
      if (bs_read_at(&im->src, off, s->cheb_cache, per_blk * sizeof(double)) !=
          0) {
        return -4;
      }
      s->cheb_cached_blk = (int64_t)blk;
    }
    c_ptr = s->cheb_cache;
  }

  eval_cheb_poly(c_ptr, s->n_comp, s->n_coeff, t0, t1, jed, val, rate);
  return 0;
}

/* Rotate a 3-vector from J2000.0 mean ecliptic to ICRF via R^T and scale. */
static void rot_eclip_to_icrf(double rx, double ry, double rz, double scale,
                              double out[3]) {
  out[0] = (rx * ICRF_TO_J2000_ECLIP[0][0] + ry * ICRF_TO_J2000_ECLIP[1][0] +
            rz * ICRF_TO_J2000_ECLIP[2][0]) *
           scale;
  out[1] = (rx * ICRF_TO_J2000_ECLIP[0][1] + ry * ICRF_TO_J2000_ECLIP[1][1] +
            rz * ICRF_TO_J2000_ECLIP[2][1]) *
           scale;
  out[2] = (rx * ICRF_TO_J2000_ECLIP[0][2] + ry * ICRF_TO_J2000_ECLIP[1][2] +
            rz * ICRF_TO_J2000_ECLIP[2][2]) *
           scale;
}

/* Evaluate `n_polys` polynomials of degree `deg` in normalized time `tau`
 * (stride `stride`), with optional derivatives d/dt_yr into `dvals`. */
static void eval_poly_set(const double *coeffs, uint32_t n_polys, size_t stride,
                          uint32_t deg, double tau, double inv_half,
                          double *vals, double *dvals) {
  double tp = 1.0, tp_prev = 0.0;
  for (uint32_t p = 0; p <= deg; ++p) {
    double dp = (p > 0) ? ((double)p * tp_prev * inv_half) : 0.0;
    for (uint32_t a = 0; a < n_polys; ++a) {
      double cv = coeffs[(size_t)a * stride + p];
      vals[a] += cv * tp;
      if (dvals && p > 0)
        dvals[a] += cv * dp;
    }
    tp_prev = tp;
    tp *= tau;
  }
}

/*
 * Evaluate an equinoctial Poisson series for planets (outer SSB or inner
 * heliocentric + Sun reflex):
 *   1. Sum secular polynomial + Poisson terms in normalized time
 *      tau = (jed - t_mid) / (365.25 * t_half_yr) to obtain equinoctial elements
 *      (a [AU], lambda [deg], k = e*cos(varpi), h = e*sin(varpi),
 *       q = tan(i/2)*cos(Omega), p = tan(i/2)*sin(Omega)) and their exact
 *      time derivatives d/dt_yr.
 *   2. Solve the equinoctial Kepler equation F - k*sin(F) + h*cos(F) = lambda
 *      via 8 Newton-Raphson iterations to machine precision.
 *   3. Project onto the orbital-plane basis vectors (f_vec, g_vec) in J2000
 *      mean ecliptic coordinates, then rotate to ICRF via ICRF_TO_J2000_ECLIP^T.
 *   4. Differentiate steps 2-3 analytically for exact velocity (km/s).
 *   5. For inner planets (add_sun_reflex != 0), add the embedded Cartesian ICRF
 *      Sun-reflex Poisson series to shift from heliocentric to SSB coordinates.
 */
static int eval_equinoctial_poisson(const TeSlot *s, double jed,
                                    int add_sun_reflex, double pos_km[3],
                                    double vel_kms[3]) {
  if (!(jed >= s->t_start && jed <= s->t_end))
    return -1;

  double t_yr = (jed - s->t_mid) / DAYS_PER_JYR;
  double inv_half = 1.0 / s->t_half_yr;
  double tau = t_yr * inv_half;
  double inv_sec = 1.0 / SEC_PER_JYR;
  uint32_t n_cols = s->n_cols;

  double elem[6] = {0, 0, 0, 0, 0, 0};
  double delem[6] = {0, 0, 0, 0, 0, 0};

  eval_poly_set(s->coeffs, 6u, n_cols, s->poly_deg, tau, inv_half, elem,
                vel_kms ? delem : NULL);

  uint32_t col = s->poly_deg + 1u;
  for (uint32_t i = 0; i < s->n_freqs; ++i) {
    double w = TWO_PI * s->freqs[i].freq_cy_yr;
    double ang = w * t_yr;
    double c = cos(ang), s_v = sin(ang);
    uint32_t deg = s->freqs[i].deg;
    double mp = 1.0, mp_prev = 0.0;
    for (uint32_t m = 0; m <= deg; ++m) {
      double tc = mp * c, ts = mp * s_v;
      if (vel_kms) {
        double dm = (m > 0) ? ((double)m * mp_prev * inv_half) : 0.0;
        double dtc = dm * c - w * ts, dts = dm * s_v + w * tc;
        for (int e = 0; e < 6; ++e) {
          const double *row = &s->coeffs[(size_t)e * n_cols + col];
          elem[e] += row[0] * tc + row[1] * ts;
          delem[e] += row[0] * dtc + row[1] * dts;
        }
      } else {
        for (int e = 0; e < 6; ++e) {
          const double *row = &s->coeffs[(size_t)e * n_cols + col];
          elem[e] += row[0] * tc + row[1] * ts;
        }
      }
      col += 2u;
      mp_prev = mp;
      mp *= tau;
    }
  }

  /* Step 2: Convert equinoctial elements to J2000 mean ecliptic Cartesian */
  double a_km = elem[0] * TE441_DE441_AU_KM;
  double lam = elem[1] * DEG_TO_RAD;
  double k_eq = elem[2], h_eq = elem[3], q_eq = elem[4], p_eq = elem[5];
  double one_m_e2 = 1.0 - k_eq * k_eq - h_eq * h_eq;
  if (one_m_e2 <= 0.0)
    return -1;

  /* Reduce mean longitude to [0, 2*pi) before Newton-Raphson for precision */
  double lam_mod = fmod(lam, TWO_PI);
  if (lam_mod < 0.0)
    lam_mod += TWO_PI;

  /* Solve equinoctial Kepler equation: F - k*sin(F) + h*cos(F) = lam_mod */
  double F = lam_mod + k_eq * sin(lam_mod) - h_eq * cos(lam_mod);
  for (int it = 0; it < 8; ++it) {
    double sF = sin(F), cF = cos(F);
    F -= (F - k_eq * sF + h_eq * cF - lam_mod) / (1.0 - k_eq * cF - h_eq * sF);
  }

  /* Orbital-plane coordinates (X1, Y1) and equinoctial frame basis (f, g) */
  double sF = sin(F), cF = cos(F);
  double s_e = sqrt(one_m_e2), b = 1.0 / (1.0 + s_e), hkb = h_eq * k_eq * b;
  double uX = (1.0 - h_eq * h_eq * b) * cF + hkb * sF - k_eq;
  double uY = (1.0 - k_eq * k_eq * b) * sF + hkb * cF - h_eq;
  double X1 = a_km * uX, Y1 = a_km * uY;

  double inv_s2 = 1.0 / (1.0 + q_eq * q_eq + p_eq * p_eq);
  double f_vec[3] = {(1.0 + q_eq * q_eq - p_eq * p_eq) * inv_s2,
                     (2.0 * q_eq * p_eq) * inv_s2, (-2.0 * p_eq) * inv_s2};
  double g_vec[3] = {(2.0 * q_eq * p_eq) * inv_s2,
                     (1.0 - q_eq * q_eq + p_eq * p_eq) * inv_s2,
                     (2.0 * q_eq) * inv_s2};
  double rx = X1 * f_vec[0] + Y1 * g_vec[0];
  double ry = X1 * f_vec[1] + Y1 * g_vec[1];
  double rz = X1 * f_vec[2] + Y1 * g_vec[2];

  /* Step 3: Rotate J2000 mean ecliptic -> ICRF via R^T */
  rot_eclip_to_icrf(rx, ry, rz, 1.0, pos_km);

  /* Step 4: Exact analytical chain-rule velocity (km/yr -> km/s) */
  if (vel_kms) {
    double da_km = delem[0] * TE441_DE441_AU_KM, dlam = delem[1] * DEG_TO_RAD;
    double dk = delem[2], dh = delem[3], dq = delem[4], dp = delem[5];
    double dF = (dlam + dk * sF - dh * cF) / (1.0 - k_eq * cF - h_eq * sF);
    double ds_e = -(k_eq * dk + h_eq * dh) / s_e;
    double db = -b * b * ds_e;
    double dhkb = (dh * k_eq + h_eq * dk) * b + h_eq * k_eq * db;
    double duX = -(2.0 * h_eq * dh * b + h_eq * h_eq * db) * cF -
                 (1.0 - h_eq * h_eq * b) * sF * dF + dhkb * sF + hkb * cF * dF -
                 dk;
    double duY = -(2.0 * k_eq * dk * b + k_eq * k_eq * db) * sF +
                 (1.0 - k_eq * k_eq * b) * cF * dF + dhkb * cF - hkb * sF * dF -
                 dh;
    double dX1 = da_km * uX + a_km * duX;
    double dY1 = da_km * uY + a_km * duY;
    double ds2 = 2.0 * (q_eq * dq + p_eq * dp);
    double df_vec[3] = {
        (2.0 * (q_eq * dq - p_eq * dp) - f_vec[0] * ds2) * inv_s2,
        (2.0 * (dq * p_eq + q_eq * dp) - f_vec[1] * ds2) * inv_s2,
        (-2.0 * dp - f_vec[2] * ds2) * inv_s2};
    double dg_vec[3] = {
        (2.0 * (dq * p_eq + q_eq * dp) - g_vec[0] * ds2) * inv_s2,
        (2.0 * (p_eq * dp - q_eq * dq) - g_vec[1] * ds2) * inv_s2,
        (2.0 * dq - g_vec[2] * ds2) * inv_s2};
    double vx =
        dX1 * f_vec[0] + X1 * df_vec[0] + dY1 * g_vec[0] + Y1 * dg_vec[0];
    double vy =
        dX1 * f_vec[1] + X1 * df_vec[1] + dY1 * g_vec[1] + Y1 * dg_vec[1];
    double vz =
        dX1 * f_vec[2] + X1 * df_vec[2] + dY1 * g_vec[2] + Y1 * dg_vec[2];
    rot_eclip_to_icrf(vx, vy, vz, inv_sec, vel_kms);
  }

  /* Step 5: Add embedded SSB Sun-reflex position & velocity for inner planets */
  if (add_sun_reflex) {
    uint32_t sc = s->n_sun_cols;
    double sp[3] = {0, 0, 0}, sv[3] = {0, 0, 0};
    eval_poly_set(s->sun_coeffs, 3u, sc, s->sun_poly_deg, tau, inv_half, sp,
                  vel_kms ? sv : NULL);
    col = s->sun_poly_deg + 1u;
    for (uint32_t i = 0; i < s->n_sun_freqs; ++i) {
      double w = TWO_PI * s->sun_freqs[i].freq_cy_yr;
      double ang = w * t_yr, c = cos(ang), s_v = sin(ang);
      uint32_t deg = s->sun_freqs[i].deg;
      double mp = 1.0, mp_prev = 0.0;
      for (uint32_t m = 0; m <= deg; ++m) {
        double tc = mp * c, ts = mp * s_v;
        if (vel_kms) {
          double dm = (m > 0) ? ((double)m * mp_prev * inv_half) : 0.0;
          double dtc = dm * c - w * ts, dts = dm * s_v + w * tc;
          for (int a = 0; a < 3; ++a) {
            const double *row = &s->sun_coeffs[(size_t)a * sc + col];
            sp[a] += row[0] * tc + row[1] * ts;
            sv[a] += row[0] * dtc + row[1] * dts;
          }
        } else {
          for (int a = 0; a < 3; ++a) {
            const double *row = &s->sun_coeffs[(size_t)a * sc + col];
            sp[a] += row[0] * tc + row[1] * ts;
          }
        }
        col += 2u;
        mp_prev = mp;
        mp *= tau;
      }
    }
    for (int a = 0; a < 3; ++a) {
      pos_km[a] += sp[a];
      if (vel_kms)
        vel_kms[a] += sv[a] * inv_sec;
    }
  }
  return 0;
}

/*
 * Evaluate the Sun SSB Cartesian harmonic model:
 *   x_a(tau) = c0 + c1*tau + sum_k [ cos_k * cos(w_k*tau) + sin_k * sin(w_k*tau) ]
 * where tau = jed - t_ref (days) and velocity scales by 1 / time_scale (86400 s/d).
 */
static int eval_sun_poisson(const TeSlot *s, double jed, double pos_km[3],
                            double vel_kms[3]) {
  if (!(jed >= s->t_start && jed <= s->t_end))
    return -1;
  double tau = jed - s->sun_t_ref;
  double inv_scale = 1.0 / s->sun_time_scale;
  uint32_t n = s->sun_n_terms;
  for (int a = 0; a < 3; ++a) {
    double p = s->sun_c0[a] + s->sun_c1[a] * tau;
    double v_tau = s->sun_c1[a];
    for (uint32_t k = 0; k < n; ++k) {
      double w = s->sun_omega[a][k];
      double ang = w * tau, c = cos(ang), s_v = sin(ang);
      double cc = s->sun_cos[a][k], sc = s->sun_sin[a][k];
      p += cc * c + sc * s_v;
      if (vel_kms)
        v_tau += w * (-cc * s_v + sc * c);
    }
    pos_km[a] = p;
    if (vel_kms)
      vel_kms[a] = v_tau * inv_scale;
  }
  return 0;
}

/*
 * Evaluate the Geocentric Moon Poisson series in the moving ecliptic-of-date
 * frame:
 *   1. Evaluate 7 degree-12 argument polynomials in normalized time tau:
 *      args[0..4] = nonlinear Delaunay angles (D, l, l', F, W1) [rad],
 *      args[5..6] = Earth's instantaneous ecliptic orientation (q_E, p_E).
 *   2. Sum secular + Poisson terms for spherical residuals (dlon, lat, r [km]),
 *      giving ecliptic-of-date spherical coordinates (W1 + dlon, lat, r).
 *   3. Rotate ecliptic-of-date -> J2000 mean ecliptic using the (q_E, p_E)
 *      orthonormal triad (f_vec, g_vec, w_vec), then to ICRF via R^T.
 *   4. Differentiate the spherical coordinates AND moving (q_E, p_E) triad
 *      analytically for exact geocentric velocity (km/s).
 */
static int eval_moon_poisson(const TeSlot *s, double jed, double pos_km[3],
                             double vel_kms[3]) {
  if (!(jed >= s->t_start && jed <= s->t_end))
    return -1;
  double t_yr = (jed - s->t_mid) / DAYS_PER_JYR;
  double inv_half = 1.0 / s->t_half_yr, tau = t_yr * inv_half,
         inv_sec = 1.0 / SEC_PER_JYR;

  size_t ap_stride = (size_t)s->arg_poly_deg + 1u;
  double args[7] = {0}, dargs[7] = {0};
  eval_poly_set(s->arg_poly, 7u, ap_stride, s->arg_poly_deg, tau, inv_half,
                args, vel_kms ? dargs : NULL);

  uint32_t nc = s->n_cols;
  double sph[3] = {0}, dsph[3] = {0};
  eval_poly_set(s->coeffs, 3u, nc, s->poly_deg, tau, inv_half, sph,
                vel_kms ? dsph : NULL);
  uint32_t col = s->poly_deg + 1u;
  for (uint32_t i = 0; i < s->n_terms; ++i) {
    const MoonLibrTerm *t = &s->ml_terms[i];
    double ang = (double)t->iD * args[0] + (double)t->il * args[1] +
                 (double)t->ilp * args[2] + (double)t->iF * args[3] +
                 (double)t->iW * args[4] + TWO_PI * t->extra_freq_cy_yr * t_yr;
    double c = cos(ang), sv = sin(ang), dang = 0.0;
    if (vel_kms) {
      dang = (double)t->iD * dargs[0] + (double)t->il * dargs[1] +
             (double)t->ilp * dargs[2] + (double)t->iF * dargs[3] +
             (double)t->iW * dargs[4] + TWO_PI * t->extra_freq_cy_yr;
    }
    double mp = 1.0, mp_prev = 0.0;
    for (uint32_t m = 0; m <= t->deg; ++m) {
      double tc = mp * c, ts = mp * sv;
      if (vel_kms) {
        double dm = (m > 0) ? ((double)m * mp_prev * inv_half) : 0.0;
        double dtc = dm * c - dang * ts, dts = dm * sv + dang * tc;
        for (int e = 0; e < 3; ++e) {
          const double *row = &s->coeffs[(size_t)e * nc + col];
          sph[e] += row[0] * tc + row[1] * ts;
          dsph[e] += row[0] * dtc + row[1] * dts;
        }
      } else {
        for (int e = 0; e < 3; ++e) {
          const double *row = &s->coeffs[(size_t)e * nc + col];
          sph[e] += row[0] * tc + row[1] * ts;
        }
      }
      col += 2u;
      mp_prev = mp;
      mp *= tau;
    }
  }

  double lon = args[4] + sph[0], lat = sph[1], r = sph[2];
  double cB = cos(lat), sB = sin(lat), cL = cos(lon), sL = sin(lon);
  double xd = r * cB * cL, yd = r * cB * sL, zd = r * sB;

  double qE = args[5], pE = args[6];
  double inv_s2 = 1.0 / (1.0 + qE * qE + pE * pE);
  double f_vec[3] = {(1.0 + qE * qE - pE * pE) * inv_s2,
                     (2.0 * qE * pE) * inv_s2, (-2.0 * pE) * inv_s2};
  double g_vec[3] = {(2.0 * qE * pE) * inv_s2,
                     (1.0 - qE * qE + pE * pE) * inv_s2, (2.0 * qE) * inv_s2};
  double w_vec[3] = {(2.0 * pE) * inv_s2, (-2.0 * qE) * inv_s2,
                     (1.0 - qE * qE - pE * pE) * inv_s2};

  double rx = xd * f_vec[0] + yd * g_vec[0] + zd * w_vec[0];
  double ry = xd * f_vec[1] + yd * g_vec[1] + zd * w_vec[1];
  double rz = xd * f_vec[2] + yd * g_vec[2] + zd * w_vec[2];

  rot_eclip_to_icrf(rx, ry, rz, 1.0, pos_km);

  if (vel_kms) {
    double dlon = dargs[4] + dsph[0], dlat = dsph[1], dr = dsph[2];
    double vxd = dr * cB * cL - r * sB * cL * dlat - r * cB * sL * dlon;
    double vyd = dr * cB * sL - r * sB * sL * dlat + r * cB * cL * dlon;
    double vzd = dr * sB + r * cB * dlat;
    double dqE = dargs[5], dpE = dargs[6], ds2 = 2.0 * (qE * dqE + pE * dpE);
    double df_vec[3] = {(2.0 * (qE * dqE - pE * dpE) - f_vec[0] * ds2) * inv_s2,
                        (2.0 * (dqE * pE + qE * dpE) - f_vec[1] * ds2) * inv_s2,
                        (-2.0 * dpE - f_vec[2] * ds2) * inv_s2};
    double dg_vec[3] = {(2.0 * (dqE * pE + qE * dpE) - g_vec[0] * ds2) * inv_s2,
                        (2.0 * (pE * dpE - qE * dqE) - g_vec[1] * ds2) * inv_s2,
                        (2.0 * dqE - g_vec[2] * ds2) * inv_s2};
    double dw_vec[3] = {(2.0 * dpE - w_vec[0] * ds2) * inv_s2,
                        (-2.0 * dqE - w_vec[1] * ds2) * inv_s2,
                        (-ds2 - w_vec[2] * ds2) * inv_s2};
    double vx = vxd * f_vec[0] + xd * df_vec[0] + vyd * g_vec[0] +
                yd * dg_vec[0] + vzd * w_vec[0] + zd * dw_vec[0];
    double vy = vxd * f_vec[1] + xd * df_vec[1] + vyd * g_vec[1] +
                yd * dg_vec[1] + vzd * w_vec[1] + zd * dw_vec[1];
    double vz = vxd * f_vec[2] + xd * df_vec[2] + vyd * g_vec[2] +
                yd * dg_vec[2] + vzd * w_vec[2] + zd * dw_vec[2];
    rot_eclip_to_icrf(vx, vy, vz, inv_sec, vel_kms);
  }
  return 0;
}

/*
 * Evaluate the Earth Nutation Poisson series (dpsi, deps in rad) and optional
 * rates (rad/s) using 5 cubic IAU 1980 Delaunay argument polynomials
 * (l, l', F, D, Omega).
 */
static int eval_nut_poisson(const TeSlot *s, double jed, double nut_rad[2],
                            double rate_rads[2]) {
  if (!(jed >= s->t_start && jed <= s->t_end))
    return -1;
  double t_yr = (jed - s->t_mid) / DAYS_PER_JYR;
  double inv_half = 1.0 / s->t_half_yr, tau = t_yr * inv_half,
         inv_sec = 1.0 / SEC_PER_JYR;
  size_t ap_stride = (size_t)s->arg_poly_deg + 1u;
  double args[5] = {0}, dargs[5] = {0};
  eval_poly_set(s->arg_poly, 5u, ap_stride, s->arg_poly_deg, tau, inv_half,
                args, rate_rads ? dargs : NULL);
  uint32_t nc = s->n_cols;
  double v[2] = {0}, dv[2] = {0};
  eval_poly_set(s->coeffs, 2u, nc, s->poly_deg, tau, inv_half, v,
                rate_rads ? dv : NULL);
  uint32_t col = s->poly_deg + 1u;
  for (uint32_t i = 0; i < s->n_terms; ++i) {
    const NutPoisTerm *t = &s->nut_terms[i];
    double ang = (double)t->il * args[0] + (double)t->ilp * args[1] +
                 (double)t->iF * args[2] + (double)t->iD * args[3] +
                 (double)t->iOm * args[4];
    double c = cos(ang), sv = sin(ang), dang = 0.0;
    if (rate_rads) {
      dang = (double)t->il * dargs[0] + (double)t->ilp * dargs[1] +
             (double)t->iF * dargs[2] + (double)t->iD * dargs[3] +
             (double)t->iOm * dargs[4];
    }
    double mp = 1.0, mp_prev = 0.0;
    for (uint32_t m = 0; m <= t->deg; ++m) {
      double tc = mp * c, ts = mp * sv;
      if (rate_rads) {
        double dm = (m > 0) ? ((double)m * mp_prev * inv_half) : 0.0;
        double dtc = dm * c - dang * ts, dts = dm * sv + dang * tc;
        for (int e = 0; e < 2; ++e) {
          const double *row = &s->coeffs[(size_t)e * nc + col];
          v[e] += row[0] * tc + row[1] * ts;
          dv[e] += row[0] * dtc + row[1] * dts;
        }
      } else {
        for (int e = 0; e < 2; ++e) {
          const double *row = &s->coeffs[(size_t)e * nc + col];
          v[e] += row[0] * tc + row[1] * ts;
        }
      }
      col += 2u;
      mp_prev = mp;
      mp *= tau;
    }
  }
  nut_rad[0] = v[0];
  nut_rad[1] = v[1];
  if (rate_rads) {
    rate_rads[0] = dv[0] * inv_sec;
    rate_rads[1] = dv[1] * inv_sec;
  }
  return 0;
}

/*
 * Evaluate the Lunar Physical Libration Poisson series for the 3-1-3
 * principal-axis Euler angles (phi, theta, psi in rad) and optional rates
 * (rad/s). Uses 6 degree-12 polynomials: Delaunay (D, l, l', F, W1) in
 * args[0..4] plus mean spin angle psi_mean(tau) in args[5], with `psi`
 * reconstructed as `args[5] + v[2]` to keep residual amplitudes small.
 */
static int eval_libr_poisson(const TeSlot *s, double jed, double euler_rad[3],
                             double rate_rads[3]) {
  if (!(jed >= s->t_start && jed <= s->t_end))
    return -1;
  double t_yr = (jed - s->t_mid) / DAYS_PER_JYR;
  double inv_half = 1.0 / s->t_half_yr, tau = t_yr * inv_half,
         inv_sec = 1.0 / SEC_PER_JYR;
  size_t ap_stride = (size_t)s->arg_poly_deg + 1u;
  double args[6] = {0}, dargs[6] = {0};
  eval_poly_set(s->arg_poly, 6u, ap_stride, s->arg_poly_deg, tau, inv_half,
                args, rate_rads ? dargs : NULL);
  uint32_t nc = s->n_cols;
  double v[3] = {0}, dv[3] = {0};
  eval_poly_set(s->coeffs, 3u, nc, s->poly_deg, tau, inv_half, v,
                rate_rads ? dv : NULL);
  uint32_t col = s->poly_deg + 1u;
  for (uint32_t i = 0; i < s->n_terms; ++i) {
    const MoonLibrTerm *t = &s->ml_terms[i];
    double ang = (double)t->iD * args[0] + (double)t->il * args[1] +
                 (double)t->ilp * args[2] + (double)t->iF * args[3] +
                 (double)t->iW * args[4] + TWO_PI * t->extra_freq_cy_yr * t_yr;
    double c = cos(ang), sv = sin(ang), dang = 0.0;
    if (rate_rads) {
      dang = (double)t->iD * dargs[0] + (double)t->il * dargs[1] +
             (double)t->ilp * dargs[2] + (double)t->iF * dargs[3] +
             (double)t->iW * dargs[4] + TWO_PI * t->extra_freq_cy_yr;
    }
    double mp = 1.0, mp_prev = 0.0;
    for (uint32_t m = 0; m <= t->deg; ++m) {
      double tc = mp * c, ts = mp * sv;
      if (rate_rads) {
        double dm = (m > 0) ? ((double)m * mp_prev * inv_half) : 0.0;
        double dtc = dm * c - dang * ts, dts = dm * sv + dang * tc;
        for (int e = 0; e < 3; ++e) {
          const double *row = &s->coeffs[(size_t)e * nc + col];
          v[e] += row[0] * tc + row[1] * ts;
          dv[e] += row[0] * dtc + row[1] * dts;
        }
      } else {
        for (int e = 0; e < 3; ++e) {
          const double *row = &s->coeffs[(size_t)e * nc + col];
          v[e] += row[0] * tc + row[1] * ts;
        }
      }
      col += 2u;
      mp_prev = mp;
      mp *= tau;
    }
  }
  euler_rad[0] = v[0];
  euler_rad[1] = v[1];
  euler_rad[2] = args[5] + v[2];
  if (rate_rads) {
    rate_rads[0] = dv[0] * inv_sec;
    rate_rads[1] = dv[1] * inv_sec;
    rate_rads[2] = (dargs[5] + dv[2]) * inv_sec;
  }
  return 0;
}

/*
 * ============================================================================
 * Official JPL Binary Ephemeris Evaluator (DE441.eph / DE4xx)
 * ============================================================================
 * Caches one fixed-size data record (e.g., 32 days = 1,018 doubles for DE441),
 * locates the requested body's sub-interval using `jpl_ipt[slot_idx] =
 * { offset_1based, n_coeff, n_subintervals }`, and evaluates via the shared
 * `eval_cheb_poly()` routine.
 */
static int eval_jpl_slot(TeEphInternal *im, int slot_idx, int n_comp,
                         double jed, double *val, double *rate) {
  if (!(jed >= im->jpl_ss[0] && jed <= im->jpl_ss[1]))
    return -1;
  const int32_t *ipt = im->jpl_ipt[slot_idx];
  if (ipt[0] <= 0 || ipt[1] <= 0 || ipt[2] <= 0)
    return -1;

  int64_t r = (int64_t)floor((jed - im->jpl_ss[0]) / im->jpl_ss[2]);
  if (r < 0)
    r = 0;
  if (r > im->jpl_max_rec)
    r = im->jpl_max_rec;

  if (r != im->jpl_cached_rec) {
    uint64_t rec_bytes = (uint64_t)im->jpl_rec_doubles * (uint64_t)sizeof(double);
    if (bs_read_at(&im->src, (2ULL + (uint64_t)r) * rec_bytes, im->jpl_rec_buf,
                   (size_t)rec_bytes) != 0) {
      return -4;
    }
    im->jpl_cached_rec = r;
  }

  int off = ipt[0] - 1, nc = ipt[1], nsub = ipt[2];
  if (!isfinite(im->jpl_rec_buf[0]))
    return -4;
  double dt = jed - im->jpl_rec_buf[0];
  double sub_len = im->jpl_ss[2] / (double)nsub;
  int si = (int)floor(dt / sub_len);
  if (si < 0)
    si = 0;
  if (si >= nsub)
    si = nsub - 1;

  double t0 = im->jpl_rec_buf[0] + (double)si * sub_len;
  double t1 = t0 + sub_len;
  int base = off + si * n_comp * nc;
  eval_cheb_poly(&im->jpl_rec_buf[base], n_comp, (uint32_t)nc, t0, t1, jed, val,
                 rate);
  return 0;
}

/* ---- Core slot dispatcher (0..12) ---- */
static int eval_slot(TeEph *eph, int slot_idx, double jed, double *val,
                     double *rate) {
  if (!eph || !eph->impl || !val || slot_idx < 0 || slot_idx >= TE_N_SLOTS)
    return -1;
  if (!(eph->info.body_mask & (1u << (unsigned)slot_idx)))
    return -1;

  TeEphInternal *im = eph->impl;
  if (im->is_jpl) {
    int n_comp = (slot_idx == TE_BODY_NUTATION) ? 2 : 3;
    return eval_jpl_slot(im, slot_idx, n_comp, jed, val, rate);
  }

  TeSlot *s = &im->slots[slot_idx];
  switch (s->fmt) {
  case TE_FMT_CHEB_3D:
  case TE_FMT_CHEB_2D:
    return eval_slot_cheb(im, s, jed, val, rate);
  case TE_FMT_POIS_OUTER:
    return eval_equinoctial_poisson(s, jed, 0, val, rate);
  case TE_FMT_POIS_INNER:
    return eval_equinoctial_poisson(s, jed, 1, val, rate);
  case TE_FMT_POIS_SUN:
    return eval_sun_poisson(s, jed, val, rate);
  case TE_FMT_POIS_MOON:
    return eval_moon_poisson(s, jed, val, rate);
  case TE_FMT_POIS_NUT:
    return eval_nut_poisson(s, jed, val, rate);
  case TE_FMT_POIS_LIBR:
    return eval_libr_poisson(s, jed, val, rate);
  default:
    return -1;
  }
}

/*
 * ============================================================================
 * Public Evaluation API & Frame Conversions
 * ============================================================================
 * Handles native slots 0..12, SSB origin (15), and derived SSB Earth (13) /
 * Moon (14) states using the exact JPL DE441 mass-ratio formulas:
 *   r_Earth_SSB = r_EMB - r_Moon_Geo / (1 + EMRAT)
 *   r_Moon_SSB  = r_EMB + r_Moon_Geo * EMRAT / (1 + EMRAT)
 */
int te_eval_body(TeEph *eph, TeBodyId body_id, double jed, double pos_km[3],
                 double vel_kms[3]) {
  if (!eph || !eph->impl || !pos_km)
    return -1;
  if (!(jed >= eph->info.t_start && jed <= eph->info.t_end))
    return -1;

  if (body_id == TE_BODY_SSB) {
    pos_km[0] = pos_km[1] = pos_km[2] = 0.0;
    if (vel_kms)
      vel_kms[0] = vel_kms[1] = vel_kms[2] = 0.0;
    return 0;
  }

  if (body_id == TE_BODY_EARTH_SSB || body_id == TE_BODY_MOON_SSB) {
    if (!te_has_body(eph, body_id))
      return -1;
    double emb_p[3], emb_v[3], m_p[3], m_v[3];
    int rc = eval_slot(eph, TE_BODY_EMB, jed, emb_p, vel_kms ? emb_v : NULL);
    if (rc != 0)
      return rc;
    rc = eval_slot(eph, TE_BODY_MOON_GEO, jed, m_p, vel_kms ? m_v : NULL);
    if (rc != 0)
      return rc;

    double inv_1p = 1.0 / (1.0 + eph->info.emrat);
    double scale =
        (body_id == TE_BODY_EARTH_SSB) ? -inv_1p : (eph->info.emrat * inv_1p);
    for (int a = 0; a < 3; ++a) {
      pos_km[a] = emb_p[a] + scale * m_p[a];
      if (vel_kms)
        vel_kms[a] = emb_v[a] + scale * m_v[a];
    }
    return 0;
  }

  if ((int)body_id >= 0 && (int)body_id <= TE_BODY_SUN) {
    return eval_slot(eph, (int)body_id, jed, pos_km, vel_kms);
  }

  return -1;
}

/* Return non-zero if `id` is an SSB-referenced Cartesian trajectory body
 * (excludes TE_BODY_MOON_GEO, TE_BODY_NUTATION, and TE_BODY_LIBRATION). */
static int is_ssb_body(TeBodyId id) {
  return ((int)id >= 0 && (int)id <= 8) || id == TE_BODY_SUN ||
         id == TE_BODY_EARTH_SSB || id == TE_BODY_MOON_SSB || id == TE_BODY_SSB;
}

int te_eval_relative(TeEph *eph, TeBodyId target, TeBodyId center, double jed,
                     double pos_km[3], double vel_kms[3]) {
  if (!eph || !eph->impl || !pos_km)
    return -1;
  if (!is_ssb_body(target) || !is_ssb_body(center))
    return -1;
  if (!(jed >= eph->info.t_start && jed <= eph->info.t_end))
    return -1;

  if (target == center) {
    pos_km[0] = pos_km[1] = pos_km[2] = 0.0;
    if (vel_kms)
      vel_kms[0] = vel_kms[1] = vel_kms[2] = 0.0;
    return 0;
  }

  /* Exact lossless fast path for Geocentric Moon / Selenocentric Earth */
  if (target == TE_BODY_MOON_SSB && center == TE_BODY_EARTH_SSB) {
    return eval_slot(eph, TE_BODY_MOON_GEO, jed, pos_km, vel_kms);
  }
  if (target == TE_BODY_EARTH_SSB && center == TE_BODY_MOON_SSB) {
    int rc = eval_slot(eph, TE_BODY_MOON_GEO, jed, pos_km, vel_kms);
    if (rc != 0)
      return rc;
    for (int a = 0; a < 3; ++a) {
      pos_km[a] = -pos_km[a];
      if (vel_kms)
        vel_kms[a] = -vel_kms[a];
    }
    return 0;
  }

  double pt[3], vt[3], pc[3], vc[3];
  int rc = te_eval_body(eph, target, jed, pt, vel_kms ? vt : NULL);
  if (rc != 0)
    return rc;
  rc = te_eval_body(eph, center, jed, pc, vel_kms ? vc : NULL);
  if (rc != 0)
    return rc;

  for (int a = 0; a < 3; ++a) {
    pos_km[a] = pt[a] - pc[a];
    if (vel_kms)
      vel_kms[a] = vt[a] - vc[a];
  }
  return 0;
}

int te_eval_nutation(TeEph *eph, double jed, double nut_rad[2],
                     double rate_rads[2]) {
  return eval_slot(eph, TE_BODY_NUTATION, jed, nut_rad, rate_rads);
}

int te_eval_libration(TeEph *eph, double jed, double euler_rad[3],
                      double rate_rads[3]) {
  return eval_slot(eph, TE_BODY_LIBRATION, jed, euler_rad, rate_rads);
}

/* ---- Constants API ---- */
size_t te_const_count(const TeEph *eph) {
  if (!eph || !eph->impl)
    return 0u;
  return (size_t)eph->impl->n_consts;
}

const TeConstEntry *te_const_at(const TeEph *eph, size_t index) {
  if (!eph || !eph->impl || index >= (size_t)eph->impl->n_consts)
    return NULL;
  return &eph->impl->consts[index];
}

int te_const_find(const TeEph *eph, const char *name, double *out_value) {
  if (!eph || !eph->impl || !name)
    return -1;
  for (uint32_t i = 0; i < eph->impl->n_consts; ++i) {
    if (strcmp(eph->impl->consts[i].name, name) == 0) {
      if (out_value)
        *out_value = eph->impl->consts[i].value;
      return 0;
    }
  }
  return -1;
}

/* ---- ID converters & diagnostic names ---- */
int te_body_from_pleph(int pleph_id) {
  switch (pleph_id) {
  case 1:
    return TE_BODY_MERCURY;
  case 2:
    return TE_BODY_VENUS;
  case 3:
    return TE_BODY_EARTH_SSB;
  case 4:
    return TE_BODY_MARS;
  case 5:
    return TE_BODY_JUPITER;
  case 6:
    return TE_BODY_SATURN;
  case 7:
    return TE_BODY_URANUS;
  case 8:
    return TE_BODY_NEPTUNE;
  case 9:
    return TE_BODY_PLUTO;
  case 10:
    return TE_BODY_MOON_SSB;
  case 11:
    return TE_BODY_SUN;
  case 12:
    return TE_BODY_SSB;
  case 13:
    return TE_BODY_EMB;
  case 14:
    return TE_BODY_NUTATION;
  case 15:
    return TE_BODY_LIBRATION;
  default:
    return -1;
  }
}

int te_body_from_naif(int naif_id) {
  switch (naif_id) {
  case 0:
    return TE_BODY_SSB;
  case 1:
  case 199:
    return TE_BODY_MERCURY;
  case 2:
  case 299:
    return TE_BODY_VENUS;
  case 3:
    return TE_BODY_EMB;
  case 399:
    return TE_BODY_EARTH_SSB;
  case 301:
    return TE_BODY_MOON_SSB;
  case 4:
  case 499:
    return TE_BODY_MARS;
  case 5:
  case 599:
    return TE_BODY_JUPITER;
  case 6:
  case 699:
    return TE_BODY_SATURN;
  case 7:
  case 799:
    return TE_BODY_URANUS;
  case 8:
  case 899:
    return TE_BODY_NEPTUNE;
  case 9:
  case 999:
    return TE_BODY_PLUTO;
  case 10:
    return TE_BODY_SUN;
  default:
    return -1;
  }
}

const char *te_body_name(TeBodyId body_id) {
  switch (body_id) {
  case TE_BODY_MERCURY:
    return "Mercury";
  case TE_BODY_VENUS:
    return "Venus";
  case TE_BODY_EMB:
    return "EMB";
  case TE_BODY_MARS:
    return "Mars";
  case TE_BODY_JUPITER:
    return "Jupiter";
  case TE_BODY_SATURN:
    return "Saturn";
  case TE_BODY_URANUS:
    return "Uranus";
  case TE_BODY_NEPTUNE:
    return "Neptune";
  case TE_BODY_PLUTO:
    return "Pluto";
  case TE_BODY_MOON_GEO:
    return "Moon (Geo)";
  case TE_BODY_SUN:
    return "Sun";
  case TE_BODY_NUTATION:
    return "Nutation";
  case TE_BODY_LIBRATION:
    return "Libration";
  case TE_BODY_EARTH_SSB:
    return "Earth (SSB)";
  case TE_BODY_MOON_SSB:
    return "Moon (SSB)";
  case TE_BODY_SSB:
    return "SSB";
  default:
    return "Unknown";
  }
}

const char *te_file_kind_name(TeFileKind kind) {
  switch (kind) {
  case TE_FILE_TE441C:
    return "TE441c (Chebyshev bundle)";
  case TE_FILE_TE441P:
    return "TE441p (Poisson bundle)";
  case TE_FILE_SINGLE_CHEB:
    return "Single-body Chebyshev";
  case TE_FILE_SINGLE_POIS:
    return "Single-body Poisson";
  case TE_FILE_JPL_DE:
    return "Official JPL DE binary";
  default:
    return "Unknown";
  }
}
