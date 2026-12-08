/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * build_te441_cheb.c
 * ==================
 * Unified CLI for building any (or all 13) standalone Chebyshev `.bin`
 * payloads from DE441.eph via the `cheb_builder` module.
 *
 * Usage:
 *   build_te441_cheb <body|all> [DE441.eph] [data_dir_or_out_bin]
 *
 * Bodies:
 *   mercury, venus, emb, mars, jupiter, saturn, uranus, neptune, pluto,
 *   moon, sun, nutation, libration, all
 */

#include "cheb_builder.h"
#include "te441_format.h"

#include <stdio.h>
#include <string.h>

static int has_bin_suffix(const char *s) {
  size_t n = strlen(s);
  return (n >= 4 && strcmp(s + n - 4, ".bin") == 0);
}

int main(int argc, char **argv) {
  setvbuf(stdout, NULL, _IONBF, 0);
  if (argc < 2) {
    fprintf(stderr,
            "Usage: %s <body|all> [DE441.eph] [data_dir_or_out_bin]\n"
            "Bodies: mercury venus emb mars jupiter saturn uranus neptune "
            "pluto moon sun nutation libration all\n",
            argv[0]);
    return 1;
  }

  const char *target = argv[1];
  const char *eph_path = (argc > 2) ? argv[2] : "DE441.eph";
  const char *out_arg = (argc > 3) ? argv[3] : "data";

  if (strcmp(target, "all") == 0) {
    int rc = 0;
    for (int i = 0; i < TE_N_SLOTS; ++i) {
      const TeChebBodySpec *spec = te_cheb_spec_by_id((TeBodyId)i);
      const TeCatalogEntry *ce = te_catalog_for_body((TeBodyId)i, 1);
      if (!spec || !ce) {
        fprintf(stderr, "ERROR: missing catalog entry for slot %d\n", i);
        rc = 1;
        continue;
      }
      char out_path[512];
      int n = snprintf(out_path, sizeof(out_path), "%s/%s", out_arg, ce->rel_path);
      if (n < 0 || (size_t)n >= sizeof(out_path)) {
        fprintf(stderr, "ERROR: output path too long for %s\n", ce->rel_path);
        rc = 1;
        continue;
      }
      if (te_cheb_build_from_eph(spec, eph_path, out_path, 1) != 0)
        rc = 1;
    }
    return rc;
  }

  const TeChebBodySpec *spec = te_cheb_spec_by_name(target);
  if (!spec) {
    fprintf(stderr, "ERROR: unknown body '%s'\n", target);
    return 1;
  }
  const TeCatalogEntry *ce = te_catalog_for_body(spec->body_id, 1);
  if (!ce) {
    fprintf(stderr, "ERROR: missing catalog entry for '%s'\n", target);
    return 1;
  }
  char out_path[512];
  int n = has_bin_suffix(out_arg)
              ? snprintf(out_path, sizeof(out_path), "%s", out_arg)
              : snprintf(out_path, sizeof(out_path), "%s/%s", out_arg,
                         ce->rel_path);
  if (n < 0 || (size_t)n >= sizeof(out_path)) {
    fprintf(stderr, "ERROR: output path too long\n");
    return 1;
  }

  return (te_cheb_build_from_eph(spec, eph_path, out_path, 1) == 0) ? 0 : 1;
}
