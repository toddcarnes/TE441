/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * te441_format.c
 * ==============
 * Single-source 26-entry body catalog and TE441C/TE441P container packer
 * (both in-memory for tests/tooling and 4 MB streaming for disk bundles).
 */

#if !defined(_WIN32)
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#ifndef _FILE_OFFSET_BITS
#define _FILE_OFFSET_BITS 64
#endif
#endif

#include "te441_format.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

const char TE_MAGIC_BUNDLE_CHEB[8] = {'T', 'E', '4', '4', '1', 'C', '\0', '\0'};
const char TE_MAGIC_BUNDLE_POIS[8] = {'T', 'E', '4', '4', '1', 'P', '\0', '\0'};

static const TeCatalogEntry TE_CATALOG[] = {
    {"MERCCHEB", TE_BODY_MERCURY,   TE_FMT_CHEB_3D,    1, "Chebyshev/mercury.bin"},
    {"VENUCHEB", TE_BODY_VENUS,     TE_FMT_CHEB_3D,    1, "Chebyshev/venus.bin"},
    {"EMB_CHEB", TE_BODY_EMB,       TE_FMT_CHEB_3D,    1, "Chebyshev/emb.bin"},
    {"MARSCHEB", TE_BODY_MARS,      TE_FMT_CHEB_3D,    1, "Chebyshev/mars.bin"},
    {"JUPTCHEB", TE_BODY_JUPITER,   TE_FMT_CHEB_3D,    1, "Chebyshev/jupiter.bin"},
    {"SATRCHEB", TE_BODY_SATURN,    TE_FMT_CHEB_3D,    1, "Chebyshev/saturn.bin"},
    {"URANCHEB", TE_BODY_URANUS,    TE_FMT_CHEB_3D,    1, "Chebyshev/uranus.bin"},
    {"NEPTCHEB", TE_BODY_NEPTUNE,   TE_FMT_CHEB_3D,    1, "Chebyshev/neptune.bin"},
    {"PLUTCHEB", TE_BODY_PLUTO,     TE_FMT_CHEB_3D,    1, "Chebyshev/pluto.bin"},
    {"MOONCHEB", TE_BODY_MOON_GEO,  TE_FMT_CHEB_3D,    1, "Chebyshev/moon.bin"},
    {"SUN_CHEB", TE_BODY_SUN,       TE_FMT_CHEB_3D,    1, "Chebyshev/sun.bin"},
    {"NUT_CHEB", TE_BODY_NUTATION,  TE_FMT_CHEB_2D,    1, "Chebyshev/nutation.bin"},
    {"LIBRCHEB", TE_BODY_LIBRATION, TE_FMT_CHEB_3D,    1, "Chebyshev/libration.bin"},

    {"MERCPOIS", TE_BODY_MERCURY,   TE_FMT_POIS_INNER, 0, "Poisson/mercury_poisson.bin"},
    {"VENUPOIS", TE_BODY_VENUS,     TE_FMT_POIS_INNER, 0, "Poisson/venus_poisson.bin"},
    {"EMB_POIS", TE_BODY_EMB,       TE_FMT_POIS_INNER, 0, "Poisson/emb_poisson.bin"},
    {"MARSPOIS", TE_BODY_MARS,      TE_FMT_POIS_INNER, 0, "Poisson/mars_poisson.bin"},
    {"JUPTPOIS", TE_BODY_JUPITER,   TE_FMT_POIS_OUTER, 0, "Poisson/jupiter_poisson.bin"},
    {"SATRPOIS", TE_BODY_SATURN,    TE_FMT_POIS_OUTER, 0, "Poisson/saturn_poisson.bin"},
    {"URANPOIS", TE_BODY_URANUS,    TE_FMT_POIS_OUTER, 0, "Poisson/uranus_poisson.bin"},
    {"NEPTPOIS", TE_BODY_NEPTUNE,   TE_FMT_POIS_OUTER, 0, "Poisson/neptune_poisson.bin"},
    {"PLUTPOIS", TE_BODY_PLUTO,     TE_FMT_POIS_OUTER, 0, "Poisson/pluto_poisson.bin"},
    {"MOONPOIS", TE_BODY_MOON_GEO,  TE_FMT_POIS_MOON,  0, "Poisson/moon_poisson.bin"},
    {"SUN_POIS", TE_BODY_SUN,       TE_FMT_POIS_SUN,   0, "Poisson/sun_poisson.bin"},
    {"NUT_POIS", TE_BODY_NUTATION,  TE_FMT_POIS_NUT,   0, "Poisson/nutation_poisson.bin"},
    {"LIBRPOIS", TE_BODY_LIBRATION, TE_FMT_POIS_LIBR,  0, "Poisson/libration_poisson.bin"},
};

const TeCatalogEntry *te_catalog_find_magic(const char magic[8]) {
  if (!magic)
    return NULL;
  size_t n = sizeof(TE_CATALOG) / sizeof(TE_CATALOG[0]);
  for (size_t i = 0; i < n; ++i) {
    if (memcmp(magic, TE_CATALOG[i].magic, 8) == 0)
      return &TE_CATALOG[i];
  }
  return NULL;
}

const TeCatalogEntry *te_catalog_for_body(TeBodyId body_id, int is_cheb) {
  size_t n = sizeof(TE_CATALOG) / sizeof(TE_CATALOG[0]);
  for (size_t i = 0; i < n; ++i) {
    if (TE_CATALOG[i].body_id == body_id &&
        (TE_CATALOG[i].is_cheb != 0) == (is_cheb != 0))
      return &TE_CATALOG[i];
  }
  return NULL;
}

const TeCatalogEntry *te_catalog_entries(size_t *out_count) {
  if (out_count)
    *out_count = sizeof(TE_CATALOG) / sizeof(TE_CATALOG[0]);
  return TE_CATALOG;
}

static int fmt_seek64(FILE *fp, int64_t off, int origin) {
#if defined(_WIN32)
  return _fseeki64(fp, off, origin);
#else
  return fseeko(fp, (off_t)off, origin);
#endif
}

static int64_t fmt_tell64(FILE *fp) {
#if defined(_WIN32)
  return _ftelli64(fp);
#else
  return (int64_t)ftello(fp);
#endif
}

int te_pack_bundle_memory(int is_cheb_bundle, const TePackMemPayload *payloads,
                          size_t n_payloads, double t_start, double t_end,
                          double au_km, double emrat,
                          const TeConstEntry *consts, uint32_t n_consts,
                          unsigned char **out_buf, size_t *out_size) {
  if (!payloads || n_payloads == 0 || n_payloads > TE_N_SLOTS || !out_buf ||
      !out_size)
    return -1;
  if (n_consts > 0 && !consts)
    return -1;

  TeTocEntry toc[TE_N_SLOTS];
  memset(toc, 0, sizeof(toc));

  uint64_t const_off =
      sizeof(TeContainerHeader) + (uint64_t)n_payloads * sizeof(TeTocEntry);
  uint64_t cur_off =
      te_align8(const_off + (uint64_t)n_consts * sizeof(TeConstEntry));
  uint32_t seen_mask = 0u;

  for (size_t i = 0; i < n_payloads; ++i) {
    const TeCatalogEntry *ce =
        te_catalog_for_body(payloads[i].body_id, is_cheb_bundle);
    if (!ce || !payloads[i].data || payloads[i].size < 8u)
      return -2;
    if ((seen_mask & (1u << (unsigned)ce->body_id)) != 0u)
      return -2;
    if (memcmp(payloads[i].data, ce->magic, 8u) != 0)
      return -2;
    seen_mask |= (1u << (unsigned)ce->body_id);

    toc[i].body_id = (uint32_t)ce->body_id;
    toc[i].format_kind = (uint32_t)ce->fmt;
    memcpy(toc[i].payload_magic, ce->magic, 8u);
    toc[i].byte_offset = cur_off;
    toc[i].byte_size = (uint64_t)payloads[i].size;
    cur_off = te_align8(cur_off + (uint64_t)payloads[i].size);
  }

  unsigned char *buf = (unsigned char *)calloc(1, (size_t)cur_off);
  if (!buf)
    return -3;

  TeContainerHeader hdr;
  memset(&hdr, 0, sizeof(hdr));
  memcpy(hdr.magic, is_cheb_bundle ? TE_MAGIC_BUNDLE_CHEB : TE_MAGIC_BUNDLE_POIS,
         8u);
  hdr.version = 1u;
  hdr.flags = (n_consts > 0u) ? 1u : 0u;
  hdr.n_entries = (uint32_t)n_payloads;
  hdr.n_constants = n_consts;
  hdr.const_offset = (n_consts > 0u) ? const_off : 0ULL;
  hdr.t_start = t_start;
  hdr.t_end = t_end;
  hdr.au_km = au_km;
  hdr.emrat = emrat;

  memcpy(buf, &hdr, sizeof(hdr));
  memcpy(buf + sizeof(hdr), toc, n_payloads * sizeof(TeTocEntry));
  if (n_consts > 0u)
    memcpy(buf + const_off, consts, (size_t)n_consts * sizeof(TeConstEntry));
  for (size_t i = 0; i < n_payloads; ++i)
    memcpy(buf + toc[i].byte_offset, payloads[i].data, payloads[i].size);

  *out_buf = buf;
  *out_size = (size_t)cur_off;
  return 0;
}

int te_pack_bundle_files(int is_cheb_bundle, const char *data_dir,
                         const char *out_path, double t_start, double t_end,
                         double au_km, double emrat,
                         const TeConstEntry *consts, uint32_t n_consts,
                         uint64_t *out_bytes) {
  if (!data_dir || !out_path || (n_consts > 0u && !consts))
    return -1;

  TeTocEntry toc[TE_N_SLOTS];
  memset(toc, 0, sizeof(toc));

  uint64_t const_off =
      sizeof(TeContainerHeader) + (uint64_t)TE_N_SLOTS * sizeof(TeTocEntry);
  uint64_t cur_off =
      te_align8(const_off + (uint64_t)n_consts * sizeof(TeConstEntry));
  char full_path[512];

  for (int i = 0; i < TE_N_SLOTS; ++i) {
    const TeCatalogEntry *ce = te_catalog_for_body((TeBodyId)i, is_cheb_bundle);
    if (!ce)
      return -2;
    int n = snprintf(full_path, sizeof(full_path), "%s/%s", data_dir,
                     ce->rel_path);
    if (n < 0 || (size_t)n >= sizeof(full_path)) {
      fprintf(stderr, "ERROR: path too long for %s\n", ce->rel_path);
      return -1;
    }
    FILE *in = fopen(full_path, "rb");
    if (!in) {
      fprintf(stderr, "ERROR: cannot open %s\n", full_path);
      return -1;
    }
    char magic[8];
    if (fread(magic, 1, 8, in) != 8 || memcmp(magic, ce->magic, 8) != 0) {
      fprintf(stderr, "ERROR: magic mismatch in %s\n", full_path);
      fclose(in);
      return -2;
    }
    if (fmt_seek64(in, 0, SEEK_END) != 0) {
      fprintf(stderr, "ERROR: seek failed in %s\n", full_path);
      fclose(in);
      return -4;
    }
    int64_t sz = fmt_tell64(in);
    fclose(in);
    if (sz <= 0) {
      fprintf(stderr, "ERROR: invalid size in %s\n", full_path);
      return -2;
    }

    toc[i].body_id = (uint32_t)ce->body_id;
    toc[i].format_kind = (uint32_t)ce->fmt;
    memcpy(toc[i].payload_magic, magic, 8u);
    toc[i].byte_offset = cur_off;
    toc[i].byte_size = (uint64_t)sz;
    cur_off = te_align8(cur_off + (uint64_t)sz);
  }

  TeContainerHeader hdr;
  memset(&hdr, 0, sizeof(hdr));
  memcpy(hdr.magic, is_cheb_bundle ? TE_MAGIC_BUNDLE_CHEB : TE_MAGIC_BUNDLE_POIS,
         8u);
  hdr.version = 1u;
  hdr.flags = (n_consts > 0u) ? 1u : 0u;
  hdr.n_entries = (uint32_t)TE_N_SLOTS;
  hdr.n_constants = n_consts;
  hdr.const_offset = (n_consts > 0u) ? const_off : 0ULL;
  hdr.t_start = t_start;
  hdr.t_end = t_end;
  hdr.au_km = au_km;
  hdr.emrat = emrat;

  FILE *out = fopen(out_path, "wb");
  if (!out) {
    perror("open output bundle");
    return -1;
  }

  if (fwrite(&hdr, sizeof(hdr), 1, out) != 1 ||
      fwrite(toc, sizeof(TeTocEntry), TE_N_SLOTS, out) != TE_N_SLOTS ||
      (n_consts > 0u &&
       fwrite(consts, sizeof(TeConstEntry), n_consts, out) != n_consts)) {
    fprintf(stderr, "ERROR: failed writing header/TOC/constants to %s\n",
            out_path);
    fclose(out);
    return -4;
  }

  int64_t pos_i = fmt_tell64(out);
  if (pos_i < 0) {
    fclose(out);
    return -4;
  }
  uint64_t pos = (uint64_t)pos_i;
  const size_t BUF_SZ = 4u * 1024u * 1024u;
  unsigned char *buf = (unsigned char *)malloc(BUF_SZ);
  if (!buf) {
    fclose(out);
    return -3;
  }

  for (int i = 0; i < TE_N_SLOTS; ++i) {
    const TeCatalogEntry *ce = te_catalog_for_body((TeBodyId)i, is_cheb_bundle);
    while (pos < toc[i].byte_offset) {
      if (fputc(0, out) == EOF) {
        fprintf(stderr, "ERROR: padding write failed for %s\n", out_path);
        free(buf);
        fclose(out);
        return -4;
      }
      pos++;
    }
    snprintf(full_path, sizeof(full_path), "%s/%s", data_dir, ce->rel_path);
    FILE *in = fopen(full_path, "rb");
    if (!in) {
      free(buf);
      fclose(out);
      return -1;
    }
    uint64_t rem = toc[i].byte_size;
    while (rem > 0) {
      size_t chunk = (rem > BUF_SZ) ? BUF_SZ : (size_t)rem;
      if (fread(buf, 1, chunk, in) != chunk ||
          fwrite(buf, 1, chunk, out) != chunk) {
        fprintf(stderr, "ERROR: copy failed for %s\n", full_path);
        fclose(in);
        free(buf);
        fclose(out);
        return -4;
      }
      rem -= chunk;
      pos += chunk;
    }
    fclose(in);
  }

  free(buf);
  if (fclose(out) != 0) {
    perror("close output bundle");
    return -4;
  }
  if (out_bytes)
    *out_bytes = pos;
  return 0;
}
