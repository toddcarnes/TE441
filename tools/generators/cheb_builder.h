/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * cheb_builder.h
 * ==============
 * Unified Gauss-Chebyshev DCT fitting, candidate sweep, and te441-verified
 * payload builder for all 13 DE441 body slots.
 */

#ifndef TE441_CHEB_BUILDER_H
#define TE441_CHEB_BUILDER_H

#include "te441.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  TE_CHEB_METRIC_KM = 0,     /* 3D Euclidean position error in km */
  TE_CHEB_METRIC_ARCSEC = 1  /* 2D/3D Euclidean angular error in arcsec */
} TeChebMetric;

typedef struct {
  uint32_t n_coeff;
  double block_days;
} TeChebCandidate;

typedef struct {
  TeBodyId body_id;
  const char *cli_name;
  int n_comp;
  TeChebMetric metric;
  double target_max_err;
  uint32_t sweep_epochs;
  const TeChebCandidate *cands;
  size_t n_cands;
  const double *block_cands;
  size_t n_block_cands;
} TeChebBodySpec;

/* Callback supplying reference position/angle (`val[n_comp]`) and optional
 * velocity/rate (`rate[n_comp]`, may be NULL) at epoch `jed`. Returns 0 on OK. */
typedef int (*TeChebSampleFn)(void *ctx, double jed, double *val, double *rate);

typedef struct {
  uint32_t n_blocks;
  uint32_t n_coeff;
  double block_days;
  double rms_err;
  double max_err;
  double rms_rate;
  double max_rate;
  double worst_jed;
  unsigned char *payload_buf; /* Caller must free() */
  size_t payload_size;
} TeChebFitResult;

const TeChebBodySpec *te_cheb_spec_by_name(const char *cli_name);
const TeChebBodySpec *te_cheb_spec_by_id(TeBodyId body_id);

/*
 * Fit one complete standalone Chebyshev payload (48-byte ChebPayloadHdr +
 * row-major double[n_blocks][n_comp][n_coeff]) in memory via Gauss-Chebyshev
 * DCT-I quadrature. Caller owns `*out_buf` and must free() it.
 */
int te_cheb_fit_payload(const char magic[8], int n_comp, double t_start,
                        double t_end, double block_days, uint32_t n_coeff,
                        TeChebSampleFn sample_fn, void *ctx,
                        unsigned char **out_buf, size_t *out_size);

/*
 * Sweep candidate (n_coeff, block_days) pairs for `spec`, pick the smallest
 * payload meeting `spec->target_max_err`, build the full payload in memory,
 * and verify it through `te_open_memory()` over `verify_epochs` off-grid epochs.
 */
int te_cheb_sweep_and_build(const TeChebBodySpec *spec, double t_start,
                            double t_end, TeChebSampleFn sample_fn, void *ctx,
                            uint32_t verify_epochs, int verbose,
                            TeChebFitResult *out_res);

/*
 * End-to-end builder: opens `eph_path` via `te441`, runs the sweep & 50,000-epoch
 * verification for `spec`, and writes the standalone `.bin` to `out_path`.
 */
int te_cheb_build_from_eph(const TeChebBodySpec *spec, const char *eph_path,
                           const char *out_path, int verbose);

#ifdef __cplusplus
}
#endif

#endif /* TE441_CHEB_BUILDER_H */
