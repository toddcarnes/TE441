/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * te441_format.h
 * ==============
 * Internal single-source wire-format definitions, 26-entry body catalog, and
 * bundle-packing interface shared by src/te441.c, tools/pack_te441.c,
 * tests/test_te441.c, and the offline generators.
 */

#ifndef TE441_FORMAT_H
#define TE441_FORMAT_H

#include "te441.h"

#include <stddef.h>
#include <stdint.h>

#define TE_N_SLOTS 13

#ifdef __cplusplus
extern "C" {
#endif

/* Combined container magics (8 bytes) */
extern const char TE_MAGIC_BUNDLE_CHEB[8]; /* "TE441C\0\0" */
extern const char TE_MAGIC_BUNDLE_POIS[8]; /* "TE441P\0\0" */

/* Internal payload format tags matching TeTocEntry.format_kind */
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
 * Delaunay arguments (D, l, l', F, W1) plus an optional linear frequency offset. */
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

_Static_assert(sizeof(TeContainerHeader) == 64, "TeContainerHeader must be 64 bytes");
_Static_assert(sizeof(TeTocEntry) == 32, "TeTocEntry must be 32 bytes");
_Static_assert(sizeof(TeConstEntry) == 16, "TeConstEntry must be 16 bytes");
_Static_assert(sizeof(ChebPayloadHdr) == 48, "ChebPayloadHdr must be 48 bytes");
_Static_assert(sizeof(OuterPoisHdr) == 56, "OuterPoisHdr must be 56 bytes");
_Static_assert(sizeof(InnerPoisHdr) == 72, "InnerPoisHdr must be 72 bytes");
_Static_assert(sizeof(EquinPoisFreq) == 16, "EquinPoisFreq must be 16 bytes");
_Static_assert(sizeof(SunPoisHdr) == 56, "SunPoisHdr must be 56 bytes");
_Static_assert(sizeof(ArgPoisHdr) == 64, "ArgPoisHdr must be 64 bytes");
_Static_assert(sizeof(MoonLibrTerm) == 16, "MoonLibrTerm must be 16 bytes");
_Static_assert(sizeof(NutPoisTerm) == 8, "NutPoisTerm must be 8 bytes");

/* 26-entry catalog mapping every standalone magic to body slot, format, and path */
typedef struct {
  char magic[9];
  TeBodyId body_id;
  TeFormatKind fmt;
  int is_cheb;
  const char *rel_path;
} TeCatalogEntry;

const TeCatalogEntry *te_catalog_find_magic(const char magic[8]);
const TeCatalogEntry *te_catalog_for_body(TeBodyId body_id, int is_cheb);
const TeCatalogEntry *te_catalog_entries(size_t *out_count);

static inline uint64_t te_align8(uint64_t v) { return (v + 7ULL) & ~7ULL; }

/* In-memory payload descriptor for te_pack_bundle_memory() */
typedef struct {
  TeBodyId body_id;
  const void *data;
  size_t size;
} TePackMemPayload;

/*
 * Assemble a TE441C or TE441P container directly in memory.
 * Caller owns `*out_buf` and must free() it. Returns 0 on success, < 0 on error.
 */
int te_pack_bundle_memory(int is_cheb_bundle, const TePackMemPayload *payloads,
                          size_t n_payloads, double t_start, double t_end,
                          double au_km, double emrat,
                          const TeConstEntry *consts, uint32_t n_consts,
                          unsigned char **out_buf, size_t *out_size);

/*
 * Stream all 13 standalone per-body .bin files under `data_dir` into a
 * combined container at `out_path` (4 MB chunked copy for multi-hundred-MB
 * Chebyshev bundles). Caller must ensure parent directories exist.
 * Returns 0 on success, < 0 on error.
 */
int te_pack_bundle_files(int is_cheb_bundle, const char *data_dir,
                         const char *out_path, double t_start, double t_end,
                         double au_km, double emrat,
                         const TeConstEntry *consts, uint32_t n_consts,
                         uint64_t *out_bytes);

#ifdef __cplusplus
}
#endif

#endif /* TE441_FORMAT_H */
