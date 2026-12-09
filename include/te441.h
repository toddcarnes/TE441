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
 * te441.h
 * =======
 * Universal standalone C17 ephemeris reader supporting:
 *   1. Combined Chebyshev bundle : TE441c.bin ("TE441C\0\0", ~670 MB)
 *   2. Combined Poisson bundle   : TE441p.bin ("TE441P\0\0", ~906 KB)
 *   3. Any of the 26 standalone per-body Chebyshev or Poisson .bin files
 *   4. Official JPL binary ephemeris files (DE441.eph, and compatible DE4xx)
 *
 * Coordinate frame : Solar System Barycentric (SSB), ICRF equatorial (J2000.0)
 *                    for bodies 0..8, 10, 13, 14; Geocentric ICRF for body 9
 *                    (TE_BODY_MOON_GEO).
 * Time scale       : Julian Ephemeris Date (TDB)
 * Output units     : Trajectories in km and km/s;
 *                    Nutations and Lunar Librations in rad and rad/s.
 *
 * Body numbering matches DE441.eph's 0-based ipt[0..12] table natively, with
 * derived convenience IDs for Earth SSB (13), Moon SSB (14), and SSB (15),
 * plus converters te_body_from_pleph() and te_body_from_naif().
 */

#ifndef TE441_H
#define TE441_H

#include <stddef.h>
#include <stdint.h>

#ifndef TE441_API
#  if defined(_WIN32) || defined(__CYGWIN__)
#    if defined(TE441_BUILDING_DLL)
#      define TE441_API __declspec(dllexport)
#    elif defined(TE441_SHARED)
#      define TE441_API __declspec(dllimport)
#    else
#      define TE441_API
#    endif
#  elif defined(__GNUC__) && __GNUC__ >= 4
#    if defined(TE441_BUILDING_DLL)
#      define TE441_API __attribute__((visibility("default")))
#    else
#      define TE441_API
#    endif
#  else
#    define TE441_API
#  endif
#endif

#define TE441_DE441_AU_KM  149597870.7
#define TE441_DE441_EMRAT  81.3005682214972154

#ifdef __cplusplus
extern "C" {
#endif

/* Native 0-based body/series IDs matching DE441.eph ipt[0..12] verbatim */
typedef enum {
    TE_BODY_MERCURY   = 0,  /* Planet center, SSB ICRF (DE441 ipt[0]) */
    TE_BODY_VENUS     = 1,  /* Planet center, SSB ICRF (DE441 ipt[1]) */
    TE_BODY_EMB       = 2,  /* Earth-Moon Barycenter, SSB ICRF (DE441 ipt[2]) */
    TE_BODY_MARS      = 3,  /* Planet center, SSB ICRF (DE441 ipt[3]) */
    TE_BODY_JUPITER   = 4,  /* System barycenter, SSB ICRF (DE441 ipt[4]) */
    TE_BODY_SATURN    = 5,  /* System barycenter, SSB ICRF (DE441 ipt[5]) */
    TE_BODY_URANUS    = 6,  /* System barycenter, SSB ICRF (DE441 ipt[6]) */
    TE_BODY_NEPTUNE   = 7,  /* System barycenter, SSB ICRF (DE441 ipt[7]) */
    TE_BODY_PLUTO     = 8,  /* System barycenter, SSB ICRF (DE441 ipt[8]) */
    TE_BODY_MOON_GEO  = 9,  /* Moon center, GEOCENTRIC ICRF (DE441 ipt[9]) */
    TE_BODY_SUN       = 10, /* Sun center, SSB ICRF (DE441 ipt[10]) */
    TE_BODY_NUTATION  = 11, /* Earth Nutations dpsi, deps in rad (DE441 ipt[11]) */
    TE_BODY_LIBRATION = 12, /* Lunar Librations phi, theta, psi in rad (DE441 ipt[12]) */

    /* Derived convenience targets (available whenever EMB + MOON_GEO are present) */
    TE_BODY_EARTH_SSB = 13, /* Earth center, SSB ICRF */
    TE_BODY_MOON_SSB  = 14, /* Moon center, SSB ICRF */
    TE_BODY_SSB       = 15  /* Solar System Barycenter origin (0, 0, 0) */
} TeBodyId;

typedef enum {
    TE_FILE_UNKNOWN     = 0,
    TE_FILE_TE441C      = 1, /* Combined Chebyshev bundle (TE441c.bin) */
    TE_FILE_TE441P      = 2, /* Combined Poisson bundle (TE441p.bin) */
    TE_FILE_SINGLE_CHEB = 3, /* Standalone per-body Chebyshev .bin */
    TE_FILE_SINGLE_POIS = 4, /* Standalone per-body Poisson .bin */
    TE_FILE_JPL_DE      = 5  /* Official JPL binary ephemeris (e.g. DE441.eph) */
} TeFileKind;

typedef enum {
    TE_LOAD_AUTO   = 0, /* RAM if payload <= 64 MB (always RAM for Poisson); stream otherwise */
    TE_LOAD_STREAM = 1, /* Stream Chebyshev/JPL records on demand with minimal RAM (< 15 KB) */
    TE_LOAD_MEMORY = 2  /* Preload native Chebyshev/Poisson payloads into RAM (JPL DE streams) */
} TeLoadMode;

typedef enum {
    TE_OK          =  0, /* Success */
    TE_ERR_INVALID = -1, /* Invalid argument, open failure, out-of-range JED, or unmounted body */
    TE_ERR_FORMAT  = -2, /* Unrecognized or corrupt binary format */
    TE_ERR_NOMEM   = -3, /* Memory allocation failed */
    TE_ERR_IO      = -4  /* I/O error or truncated file/buffer */
} TeStatus;

/* On-disk container structures (little-endian, 8-byte aligned) */
typedef struct {
    char     magic[8];     /* "TE441C\0\0" or "TE441P\0\0" */
    uint32_t version;      /* Format version (1) */
    uint32_t flags;        /* Bit 0: embedded constants table present */
    uint32_t n_entries;    /* Number of TOC entries (13 for full TE441) */
    uint32_t n_constants;  /* Number of embedded DE441 constants (645) */
    uint64_t const_offset; /* Byte offset to TeConstEntry[n_constants] */
    double   t_start;      /* Valid span start JED (TDB) */
    double   t_end;        /* Valid span end JED (TDB) */
    double   au_km;        /* Astronomical unit in km */
    double   emrat;        /* Earth/Moon mass ratio */
} TeContainerHeader;

typedef struct {
    uint32_t body_id;          /* 0..12 matching DE441.eph ipt[0..12] */
    uint32_t format_kind;      /* Internal payload format tag */
    char     payload_magic[8]; /* Exact 8-byte magic of embedded payload */
    uint64_t byte_offset;      /* 8-byte-aligned offset from file start */
    uint64_t byte_size;        /* Exact byte length of embedded payload */
} TeTocEntry;

typedef struct {
    char   name[8]; /* Null-terminated trimmed constant name (<= 6 chars) */
    double value;   /* Exact IEEE-754 double value */
} TeConstEntry;

typedef struct {
    TeFileKind kind;
    int        in_memory;    /* Non-zero if all mounted Chebyshev payloads are in RAM */
    uint32_t   body_mask;    /* Bitmask of mounted native slots (bits 0..12) */
    uint32_t   n_constants;  /* Number of constants available via te_const_*() */
    int32_t    jpl_denum;    /* 441 for DE441.eph / TE441 bundles, 0 if unknown */
    double     t_start;      /* Valid span start JED (TDB) */
    double     t_end;        /* Valid span end JED (TDB) */
    double     au_km;        /* AU in km */
    double     emrat;        /* Earth/Moon mass ratio */
} TeFileInfo;

/* Internal opaque state (do not access fields directly; use te_*() API) */
struct TeEphInternal;

typedef struct {
    TeFileInfo            info;
    struct TeEphInternal *impl;
} TeEph;

/*
 * Open any supported ephemeris file (TE441c.bin, TE441p.bin, any of the 26
 * standalone .bin files, or official JPL DE441.eph).
 * Returns TE_OK (0) on success, or a negative TeStatus code:
 *   TE_ERR_INVALID (-1) : invalid arguments, unknown mode, or unable to open file
 *   TE_ERR_FORMAT  (-2) : unrecognized, corrupt, or unsupported file format/version
 *   TE_ERR_NOMEM   (-3) : memory allocation failure
 *   TE_ERR_IO      (-4) : truncated or unreadable file payload
 */
TE441_API int te_open(const char *path, TeLoadMode mode, TeEph *eph);

/*
 * Open an ephemeris directly from a caller-owned memory buffer containing any
 * supported format (TE441c, TE441p, standalone Chebyshev/Poisson, or JPL DE).
 *   - Whenever `eph->info.in_memory == 0` (which applies in TE_LOAD_STREAM
 *     mode, for JPL DE buffers, and in TE_LOAD_AUTO mode for Chebyshev buffers
 *     larger than 64 MB), `buf` is read directly without copying and must
 *     remain valid and unmodified until te_close(eph) is called.
 *   - Whenever `eph->info.in_memory != 0` (TE_LOAD_MEMORY for native payloads,
 *     all Poisson payloads, and TE_LOAD_AUTO for Chebyshev buffers <= 64 MB),
 *     data is copied into internal allocations and `buf` may be freed after
 *     te_open_memory() returns.
 * Returns TE_OK (0) on success, or the same negative TeStatus codes as te_open().
 */
TE441_API int te_open_memory(const void *buf, size_t size, TeLoadMode mode, TeEph *eph);

/*
 * Close an open ephemeris handle and release all resources.
 * Safe to call on a zero-initialized or already-closed struct.
 */
TE441_API void te_close(TeEph *eph);

/*
 * Return non-zero if the open ephemeris can evaluate the requested body_id
 * (including derived TE_BODY_EARTH_SSB / TE_BODY_MOON_SSB when EMB & Moon
 * are both mounted, and TE_BODY_SSB).
 */
TE441_API int te_has_body(const TeEph *eph, TeBodyId body_id);

/*
 * Evaluate a celestial body's position (km) and optional velocity (km/s) at
 * Julian Ephemeris Date (TDB).
 *   - Bodies 0..8, 10, 13, 14, 15 : Solar System Barycentric (SSB) ICRF J2000.0
 *   - Body 9 (TE_BODY_MOON_GEO)   : Geocentric ICRF J2000.0
 * Pass NULL for vel_kms if only position is needed.
 * Returns TE_OK (0) on success, TE_ERR_INVALID (-1) if invalid/out-of-range/
 * unmounted body, or TE_ERR_IO (-4) on streaming I/O error.
 */
TE441_API int te_eval_body(TeEph *eph, TeBodyId body_id, double jed,
                           double pos_km[3], double vel_kms[3]);

/*
 * Evaluate the relative state (target - center) in ICRF J2000.0 (km, km/s).
 * Accepts any SSB-referenceable body IDs (0..8, 10, 13, 14, 15). Uses a direct
 * lossless fast path via TE_BODY_MOON_GEO when computing Moon relative to Earth
 * (or vice versa), which also works on standalone moon.bin / moon_poisson.bin.
 * Pass NULL for vel_kms if only position is needed.
 * Returns TE_OK (0) on success, TE_ERR_INVALID (-1) if invalid/out-of-range/
 * unmounted body, or TE_ERR_IO (-4) on streaming I/O error.
 */
TE441_API int te_eval_relative(TeEph *eph, TeBodyId target, TeBodyId center, double jed,
                               double pos_km[3], double vel_kms[3]);

/*
 * Evaluate Earth Nutations { dpsi, deps } (rad) and optional rates (rad/s).
 * Pass NULL for rate_rads if only angles are needed.
 * Returns TE_OK (0) on success, TE_ERR_INVALID (-1) if invalid/out-of-range/
 * unmounted, or TE_ERR_IO (-4) on streaming I/O error.
 */
TE441_API int te_eval_nutation(TeEph *eph, double jed,
                               double nut_rad[2], double rate_rads[2]);

/*
 * Evaluate Lunar Physical Libration 3-1-3 Euler angles { phi, theta, psi } (rad)
 * and optional rates (rad/s). Pass NULL for rate_rads if only angles are needed.
 * Returns TE_OK (0) on success, TE_ERR_INVALID (-1) if invalid/out-of-range/
 * unmounted, or TE_ERR_IO (-4) on streaming I/O error.
 */
TE441_API int te_eval_libration(TeEph *eph, double jed,
                                double euler_rad[3], double rate_rads[3]);

/*
 * Access embedded/header DE441 physical constants (645 constants for TE441c.bin,
 * TE441p.bin, and DE441.eph; 0 for standalone single-body files).
 *   - te_const_count() returns the number of mounted constants (0 if invalid).
 *   - te_const_at() returns a pointer to the entry, or NULL if out of bounds.
 *   - te_const_find() returns TE_OK (0) if found, or TE_ERR_INVALID (-1) if not.
 */
TE441_API size_t te_const_count(const TeEph *eph);
TE441_API const TeConstEntry *te_const_at(const TeEph *eph, size_t index);
TE441_API int te_const_find(const TeEph *eph, const char *name, double *out_value);

/*
 * Optional ID converters from JPL PLEPH (1..15) and NAIF/SPICE IDs to TeBodyId.
 * Return a non-negative TeBodyId on success, or -1 if unmapped.
 */
TE441_API int te_body_from_pleph(int pleph_id);
TE441_API int te_body_from_naif(int naif_id);

/* Human-readable names for diagnostics */
TE441_API const char *te_body_name(TeBodyId body_id);
TE441_API const char *te_file_kind_name(TeFileKind kind);
TE441_API const char *te_status_name(int status);

#ifdef __cplusplus
}
#endif

#endif /* TE441_H */
