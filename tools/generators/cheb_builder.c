/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * cheb_builder.c
 * ==============
 * Unified Gauss-Chebyshev DCT-I fitting engine and declarative 13-body spec
 * table replacing the 13 copy-pasted `build_*_cheb.c` generators.
 */

#include "cheb_builder.h"
#include "gen_mkdir.h"
#include "te441_format.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

#define CHEB_MAX_COEFF 40
#define RAD_TO_ARCSEC  206264.806247096355

/* ---- Declarative per-body candidate grids ---- */

static const TeChebCandidate CAND_MERCURY[] = {
    {15, 24.0}, {16, 28.0}, {16, 32.0}, {17, 32.0}, {18, 32.0}, {18, 36.0},
    {19, 36.0}, {19, 40.0}, {20, 40.0}, {20, 44.0}, {21, 40.0}, {21, 44.0},
    {22, 44.0}, {22, 48.0}, {24, 48.0}, {24, 52.0}, {24, 56.0}, {26, 56.0},
    {26, 60.0}, {26, 64.0}, {28, 60.0}, {28, 64.0}, {30, 64.0}, {30, 72.0},
    {32, 72.0}, {32, 80.0}};

static const TeChebCandidate CAND_VENUS[] = {
    {17, 160.0}, {18, 160.0}, {18, 176.0}, {19, 176.0}, {19, 192.0},
    {20, 176.0}, {20, 192.0}, {20, 208.0}, {21, 192.0}, {21, 208.0},
    {22, 192.0}, {22, 208.0}, {22, 224.0}, {24, 208.0}, {24, 224.0},
    {24, 240.0}, {26, 224.0}, {26, 240.0}, {26, 256.0}, {28, 256.0},
    {28, 272.0}, {30, 272.0}, {30, 288.0}};

static const TeChebCandidate CAND_EMB[] = {
    {16, 192.0}, {17, 192.0}, {19, 224.0}, {21, 256.0}, {22, 256.0},
    {23, 288.0}, {24, 288.0}, {25, 320.0}, {26, 320.0}, {27, 352.0},
    {28, 352.0}, {29, 384.0}, {30, 384.0}};

static const TeChebCandidate CAND_MARS[] = {
    {15, 160.0}, {15, 192.0}, {16, 192.0}, {16, 224.0}, {17, 224.0},
    {17, 256.0}, {18, 224.0}, {18, 256.0}, {18, 288.0}, {19, 256.0},
    {19, 288.0}, {19, 320.0}, {20, 288.0}, {20, 320.0}, {21, 288.0},
    {21, 320.0}, {21, 352.0}, {22, 320.0}, {22, 352.0}, {22, 384.0},
    {24, 352.0}, {24, 384.0}, {24, 416.0}, {26, 384.0}, {26, 416.0},
    {26, 448.0}};

static const TeChebCandidate CAND_JUPITER[] = {
    {15, 512.0},  {15, 576.0},  {15, 640.0},  {16, 576.0},  {16, 640.0},
    {16, 704.0},  {17, 640.0},  {17, 704.0},  {17, 768.0},  {17, 832.0},
    {18, 704.0},  {18, 768.0},  {18, 832.0},  {18, 896.0},  {19, 768.0},
    {19, 832.0},  {19, 896.0},  {19, 960.0},  {19, 1024.0}, {20, 896.0},
    {20, 960.0},  {20, 1024.0}};

static const TeChebCandidate CAND_SATURN[] = {
    {15, 960.0},  {15, 1152.0}, {15, 1280.0}, {16, 1152.0}, {16, 1280.0},
    {16, 1408.0}, {16, 1536.0}, {17, 1280.0}, {17, 1408.0}, {17, 1536.0},
    {17, 1664.0}, {17, 1792.0}, {18, 1408.0}, {18, 1536.0}, {18, 1664.0},
    {18, 1792.0}, {18, 1920.0}, {19, 1664.0}, {19, 1792.0}, {19, 1920.0},
    {19, 2048.0}};

static const TeChebCandidate CAND_URANUS[] = {
    {15, 2560.0}, {15, 2816.0}, {15, 3072.0}, {16, 2816.0}, {16, 3072.0},
    {16, 3328.0}, {16, 3584.0}, {17, 3072.0}, {17, 3328.0}, {17, 3584.0},
    {17, 3840.0}, {18, 3072.0}, {18, 3328.0}, {18, 3584.0}, {18, 3840.0},
    {18, 4096.0}, {19, 3584.0}, {19, 3840.0}, {19, 4096.0}};

static const TeChebCandidate CAND_NEPTUNE[] = {
    {13, 2048.0}, {13, 2560.0}, {14, 2560.0}, {14, 3072.0}, {15, 2560.0},
    {15, 3072.0}, {15, 3584.0}, {15, 4096.0}, {16, 3072.0}, {16, 3584.0},
    {16, 4096.0}, {16, 4608.0}, {17, 3584.0}, {17, 4096.0}, {17, 4608.0},
    {17, 5120.0}, {18, 4096.0}, {18, 4608.0}, {18, 5120.0}};

static const TeChebCandidate CAND_PLUTO[] = {
    {15, 4096.0}, {15, 4608.0}, {15, 5120.0}, {16, 4608.0}, {16, 5120.0},
    {16, 5632.0}, {17, 5120.0}, {17, 5632.0}, {17, 6144.0}, {17, 6656.0},
    {18, 5632.0}, {18, 6144.0}, {18, 6656.0}, {18, 7168.0}, {19, 6144.0},
    {19, 6656.0}, {19, 7168.0}, {19, 7680.0}, {19, 8192.0}};

static const TeChebCandidate CAND_MOON[] = {
    {11, 12.0}, {12, 14.0}, {13, 16.0}, {14, 16.0}, {15, 18.0}, {16, 20.0},
    {17, 22.0}, {18, 24.0}, {19, 24.0}, {20, 26.0}, {20, 28.0}, {21, 28.0},
    {22, 28.0}, {22, 32.0}, {23, 32.0}, {24, 32.0}, {25, 32.0}, {26, 32.0},
    {26, 36.0}, {28, 36.0}, {28, 40.0}, {30, 40.0}, {32, 44.0}};

static const TeChebCandidate CAND_SUN[] = {
    {12, 64.0},  {14, 96.0},  {14, 128.0}, {15, 128.0}, {15, 160.0},
    {16, 128.0}, {16, 160.0}, {16, 192.0}, {17, 160.0}, {17, 192.0},
    {17, 224.0}, {18, 192.0}, {18, 224.0}, {18, 256.0}, {19, 224.0},
    {19, 256.0}, {19, 288.0}, {19, 320.0}, {20, 256.0}, {20, 288.0},
    {20, 320.0}};

static const double BLOCK_CANDS_ANGLE[] = {16.0, 24.0, 32.0, 48.0,
                                           64.0, 96.0, 128.0};

#define ARR_LEN(a) (sizeof(a) / sizeof((a)[0]))

static const TeChebBodySpec CHEB_SPECS[TE_N_SLOTS] = {
    {TE_BODY_MERCURY,   "mercury",   3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_MERCURY, ARR_LEN(CAND_MERCURY), NULL, 0},
    {TE_BODY_VENUS,     "venus",     3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_VENUS,   ARR_LEN(CAND_VENUS),   NULL, 0},
    {TE_BODY_EMB,       "emb",       3, TE_CHEB_METRIC_KM,     0.85,    20000u, CAND_EMB,     ARR_LEN(CAND_EMB),     NULL, 0},
    {TE_BODY_MARS,      "mars",      3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_MARS,    ARR_LEN(CAND_MARS),    NULL, 0},
    {TE_BODY_JUPITER,   "jupiter",   3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_JUPITER, ARR_LEN(CAND_JUPITER), NULL, 0},
    {TE_BODY_SATURN,    "saturn",    3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_SATURN,  ARR_LEN(CAND_SATURN),  NULL, 0},
    {TE_BODY_URANUS,    "uranus",    3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_URANUS,  ARR_LEN(CAND_URANUS),  NULL, 0},
    {TE_BODY_NEPTUNE,   "neptune",   3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_NEPTUNE, ARR_LEN(CAND_NEPTUNE), NULL, 0},
    {TE_BODY_PLUTO,     "pluto",     3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_PLUTO,   ARR_LEN(CAND_PLUTO),   NULL, 0},
    {TE_BODY_MOON_GEO,  "moon",      3, TE_CHEB_METRIC_KM,     0.85,    20000u, CAND_MOON,    ARR_LEN(CAND_MOON),    NULL, 0},
    {TE_BODY_SUN,       "sun",       3, TE_CHEB_METRIC_KM,     1.0,     20000u, CAND_SUN,     ARR_LEN(CAND_SUN),     NULL, 0},
    {TE_BODY_NUTATION,  "nutation",  2, TE_CHEB_METRIC_ARCSEC, 0.00040, 20000u, NULL, 0, BLOCK_CANDS_ANGLE, ARR_LEN(BLOCK_CANDS_ANGLE)},
    {TE_BODY_LIBRATION, "libration", 3, TE_CHEB_METRIC_ARCSEC, 0.0080,  20000u, NULL, 0, BLOCK_CANDS_ANGLE, ARR_LEN(BLOCK_CANDS_ANGLE)},
};

const TeChebBodySpec *te_cheb_spec_by_name(const char *cli_name) {
  if (!cli_name)
    return NULL;
  for (int i = 0; i < TE_N_SLOTS; ++i) {
    if (strcmp(CHEB_SPECS[i].cli_name, cli_name) == 0)
      return &CHEB_SPECS[i];
  }
  return NULL;
}

const TeChebBodySpec *te_cheb_spec_by_id(TeBodyId body_id) {
  for (int i = 0; i < TE_N_SLOTS; ++i) {
    if (CHEB_SPECS[i].body_id == body_id)
      return &CHEB_SPECS[i];
  }
  return NULL;
}

/* ---- Core Gauss-Chebyshev DCT-I fitting & local block evaluation ---- */

static int fit_one_block(double t0, double t1, int n_comp, uint32_t n_coeff,
                         const double *nodes, const double *dct,
                         TeChebSampleFn sample_fn, void *ctx, double *out_c) {
  double samples[3][CHEB_MAX_COEFF];
  double half = 0.5 * (t1 - t0);
  double mid = 0.5 * (t0 + t1);
  double scale = 2.0 / (double)n_coeff;

  for (uint32_t j = 0; j < n_coeff; ++j) {
    double v[3] = {0.0, 0.0, 0.0};
    double jed = mid + half * nodes[j];
    if (sample_fn(ctx, jed, v, NULL) != 0)
      return -1;
    for (int a = 0; a < n_comp; ++a)
      samples[a][j] = v[a];
  }

  for (int a = 0; a < n_comp; ++a) {
    double *dst = &out_c[(size_t)a * (size_t)n_coeff];
    for (uint32_t k = 0; k < n_coeff; ++k) {
      double sum = 0.0;
      const double *row = &dct[(size_t)k * (size_t)n_coeff];
      for (uint32_t j = 0; j < n_coeff; ++j)
        sum += samples[a][j] * row[j];
      dst[k] = (k == 0u) ? (0.5 * scale * sum) : (scale * sum);
    }
  }
  return 0;
}

static void prepare_dct(uint32_t n_coeff, double *nodes, double *dct) {
  for (uint32_t j = 0; j < n_coeff; ++j) {
    double theta = M_PI * ((double)j + 0.5) / (double)n_coeff;
    nodes[j] = cos(theta);
    for (uint32_t k = 0; k < n_coeff; ++k)
      dct[(size_t)k * (size_t)n_coeff + j] = cos((double)k * theta);
  }
}

static void eval_block_val(const double *c_blk, int n_comp, uint32_t n_coeff,
                           double t0, double t1, double jed, double *val) {
  double span = t1 - t0;
  double x = (span > 0.0) ? (2.0 * (jed - t0) / span - 1.0) : 0.0;
  if (x < -1.0) x = -1.0;
  if (x > 1.0) x = 1.0;
  double two_x = 2.0 * x;
  for (int a = 0; a < n_comp; ++a) {
    const double *c = &c_blk[(size_t)a * (size_t)n_coeff];
    double t0p = 1.0, t1p = x;
    double p = c[0] + ((n_coeff > 1u) ? c[1] * x : 0.0);
    for (uint32_t k = 2; k < n_coeff; ++k) {
      double tk = two_x * t1p - t0p;
      p += c[k] * tk;
      t0p = t1p;
      t1p = tk;
    }
    val[a] = p;
  }
}

static double metric_err(int n_comp, TeChebMetric metric, const double *a,
                         const double *b) {
  double d2 = 0.0;
  for (int i = 0; i < n_comp; ++i) {
    double d = a[i] - b[i];
    d2 += d * d;
  }
  double e = sqrt(d2);
  return (metric == TE_CHEB_METRIC_ARCSEC) ? (e * RAD_TO_ARCSEC) : e;
}

/* Fast on-the-fly block sweep: only fits blocks actually touched by sweep epochs */
static int sweep_one_candidate(int n_comp, TeChebMetric metric, double t_start,
                               double t_end, double block_days,
                               uint32_t n_coeff, uint32_t sweep_epochs,
                               TeChebSampleFn sample_fn, void *ctx,
                               double *out_rms, double *out_max) {
  if (sweep_epochs == 0u || !(t_end > t_start) || !(block_days > 0.0) ||
      n_coeff == 0u || n_coeff > CHEB_MAX_COEFF)
    return -1;
  double span = t_end - t_start;
  uint32_t nb = (uint32_t)ceil(span / block_days);
  if (nb == 0u)
    return -1;

  double nodes[CHEB_MAX_COEFF];
  double dct[CHEB_MAX_COEFF * CHEB_MAX_COEFF];
  prepare_dct(n_coeff, nodes, dct);

  double cblk[3 * CHEB_MAX_COEFF];
  int64_t last_blk = -1;
  double bt0 = 0.0, bt1 = 0.0;
  double sum2 = 0.0, mx = 0.0;

  for (uint32_t i = 0; i < sweep_epochs; ++i) {
    double jed;
    if (i == 0u)
      jed = t_start;
    else if (i == sweep_epochs - 1u)
      jed = t_end;
    else
      jed = t_start + (((double)i + 0.3719) / (double)sweep_epochs) * span;

    int64_t blk = (int64_t)floor((jed - t_start) / block_days);
    if (blk < 0) blk = 0;
    if (blk >= (int64_t)nb) blk = (int64_t)nb - 1;
    if (blk != last_blk) {
      bt0 = t_start + (double)blk * block_days;
      bt1 = bt0 + block_days;
      if (bt1 > t_end) bt1 = t_end;
      if (fit_one_block(bt0, bt1, n_comp, n_coeff, nodes, dct, sample_fn, ctx,
                        cblk) != 0)
        return -1;
      last_blk = blk;
    }

    double rv[3] = {0}, fv[3] = {0};
    if (sample_fn(ctx, jed, rv, NULL) != 0)
      return -1;
    eval_block_val(cblk, n_comp, n_coeff, bt0, bt1, jed, fv);
    double e = metric_err(n_comp, metric, fv, rv);
    sum2 += e * e;
    if (e > mx) mx = e;
  }

  if (out_rms) *out_rms = sqrt(sum2 / (double)sweep_epochs);
  if (out_max) *out_max = mx;
  return 0;
}

int te_cheb_fit_payload(const char magic[8], int n_comp, double t_start,
                        double t_end, double block_days, uint32_t n_coeff,
                        TeChebSampleFn sample_fn, void *ctx,
                        unsigned char **out_buf, size_t *out_size) {
  if (!magic || (n_comp != 2 && n_comp != 3) || !sample_fn || !out_buf ||
      !out_size || t_end <= t_start || block_days <= 0.0 || n_coeff == 0u ||
      n_coeff > CHEB_MAX_COEFF)
    return -1;

  double nb_d = ceil((t_end - t_start) / block_days);
  if (!isfinite(nb_d) || nb_d < 1.0 || nb_d > (double)UINT32_MAX)
    return TE_ERR_INVALID;
  uint32_t n_blocks = (uint32_t)nb_d;
  size_t per_blk = (size_t)n_comp * (size_t)n_coeff;
  if ((size_t)n_blocks > SIZE_MAX / per_blk)
    return TE_ERR_NOMEM;
  size_t total_doubles = (size_t)n_blocks * per_blk;
  if (total_doubles > (SIZE_MAX - sizeof(ChebPayloadHdr)) / sizeof(double))
    return TE_ERR_NOMEM;
  size_t total_bytes = sizeof(ChebPayloadHdr) + total_doubles * sizeof(double);

  unsigned char *buf = (unsigned char *)calloc(1, total_bytes);
  if (!buf)
    return -3;

  ChebPayloadHdr hdr;
  memset(&hdr, 0, sizeof(hdr));
  memcpy(hdr.magic, magic, 8u);
  hdr.version = 1u;
  hdr.n_blocks = n_blocks;
  hdr.n_coeff = n_coeff;
  hdr.t_start = t_start;
  hdr.t_end = t_end;
  hdr.block_days = block_days;
  memcpy(buf, &hdr, sizeof(hdr));

  double nodes[CHEB_MAX_COEFF];
  double dct[CHEB_MAX_COEFF * CHEB_MAX_COEFF];
  prepare_dct(n_coeff, nodes, dct);

  double *coeffs = (double *)(buf + sizeof(ChebPayloadHdr));
  for (uint32_t b = 0; b < n_blocks; ++b) {
    double bt0 = t_start + (double)b * block_days;
    double bt1 = bt0 + block_days;
    if (bt1 > t_end) bt1 = t_end;
    if (fit_one_block(bt0, bt1, n_comp, n_coeff, nodes, dct, sample_fn, ctx,
                      &coeffs[(size_t)b * per_blk]) != 0) {
      free(buf);
      return -1;
    }
  }

  *out_buf = buf;
  *out_size = total_bytes;
  return 0;
}

int te_cheb_sweep_and_build(const TeChebBodySpec *spec, double t_start,
                            double t_end, TeChebSampleFn sample_fn, void *ctx,
                            uint32_t verify_epochs, int verbose,
                            TeChebFitResult *out_res) {
  if (!spec || !sample_fn || !out_res || t_end <= t_start)
    return -1;
  memset(out_res, 0, sizeof(*out_res));

  const TeCatalogEntry *ce = te_catalog_for_body(spec->body_id, 1);
  if (!ce)
    return -2;

  double span = t_end - t_start;
  uint32_t best_nc = 0;
  double best_bd = 0.0;
  size_t best_bytes = (size_t)-1;

  if (spec->cands && spec->n_cands > 0) {
    if (verbose) {
      printf("Sweeping %s Chebyshev candidates against [%.2f, %.2f]:\n",
             spec->cli_name, t_start, t_end);
      printf("  %7s  %8s  %8s  %9s  %10s  %10s  %s\n", "n_coeff", "days",
             "blocks", "size_MB", "RMS", "MAX", "status");
    }
    for (size_t i = 0; i < spec->n_cands; ++i) {
      uint32_t nc = spec->cands[i].n_coeff;
      double bd = spec->cands[i].block_days;
      uint32_t nb = (uint32_t)ceil(span / bd);
      size_t sz = sizeof(ChebPayloadHdr) +
                  (size_t)nb * (size_t)spec->n_comp * (size_t)nc * sizeof(double);
      double rms = 0.0, mx = 0.0;
      if (sweep_one_candidate(spec->n_comp, spec->metric, t_start, t_end, bd,
                              nc, spec->sweep_epochs, sample_fn, ctx, &rms,
                              &mx) != 0)
        continue;
      int ok = (mx < spec->target_max_err);
      if (verbose) {
        printf("  %7u  %8.1f  %8u  %9.2f  %10.5f  %10.5f  %s\n", nc, bd, nb,
               (double)sz / (1024.0 * 1024.0), rms, mx, ok ? "OK" : "TOO LARGE");
      }
      if (ok && sz < best_bytes) {
        best_bytes = sz;
        best_nc = nc;
        best_bd = bd;
      }
    }
  } else if (spec->block_cands && spec->n_block_cands > 0) {
    if (verbose) {
      printf("Sweeping %s Chebyshev (target Max < %.5f on %u epochs)...\n",
             spec->cli_name, spec->target_max_err, spec->sweep_epochs);
    }
    for (size_t bi = 0; bi < spec->n_block_cands; ++bi) {
      double bd = spec->block_cands[bi];
      uint32_t nb = (uint32_t)ceil(span / bd);
      for (uint32_t nc = 8; nc <= 30; nc += 2) {
        size_t sz = sizeof(ChebPayloadHdr) + (size_t)nb * (size_t)spec->n_comp *
                                                 (size_t)nc * sizeof(double);
        if (sz >= best_bytes)
          continue;
        double rms = 0.0, mx = 0.0;
        if (sweep_one_candidate(spec->n_comp, spec->metric, t_start, t_end, bd,
                                nc, spec->sweep_epochs, sample_fn, ctx, &rms,
                                &mx) != 0)
          continue;
        if (mx < spec->target_max_err) {
          for (uint32_t nc_try = (nc > 6u ? nc - 1u : nc); nc_try <= nc;
               ++nc_try) {
            size_t sz2 = sizeof(ChebPayloadHdr) +
                         (size_t)nb * (size_t)spec->n_comp * (size_t)nc_try *
                             sizeof(double);
            if (sz2 >= best_bytes)
              continue;
            double rms2 = 0.0, mx2 = 0.0;
            if (sweep_one_candidate(spec->n_comp, spec->metric, t_start, t_end,
                                    bd, nc_try, spec->sweep_epochs, sample_fn,
                                    ctx, &rms2, &mx2) == 0 &&
                mx2 < spec->target_max_err && sz2 < best_bytes) {
              best_bytes = sz2;
              best_bd = bd;
              best_nc = nc_try;
              if (verbose) {
                printf("  NEW BEST: bd=%5.1f d, nc=%2u -> %7.2f MB, sweep Max=%.6f\n",
                       bd, nc_try, (double)sz2 / (1024.0 * 1024.0), mx2);
              }
            }
          }
          break;
        }
      }
    }
  }

  if (best_nc == 0u)
    return -2;

  unsigned char *payload = NULL;
  size_t payload_sz = 0;
  int rc = te_cheb_fit_payload(ce->magic, spec->n_comp, t_start, t_end, best_bd,
                               best_nc, sample_fn, ctx, &payload, &payload_sz);
  if (rc != 0)
    return rc;

  /* Verify the serialized payload directly through te441's te_open_memory() */
  if (verify_epochs > 0u) {
    TeEph verify_eph = {0};
    if (te_open_memory(payload, payload_sz, TE_LOAD_STREAM, &verify_eph) != 0) {
      free(payload);
      return -4;
    }
    double sum_e2 = 0.0, mx_e = 0.0, sum_r2 = 0.0, mx_r = 0.0, wj = t_start;
    for (uint32_t i = 0; i < verify_epochs; ++i) {
      double jed =
          (i == 0u)
              ? t_start
              : ((i == verify_epochs - 1u)
                     ? t_end
                     : t_start + (((double)i + 0.3719) / (double)verify_epochs) *
                                     span);
      double rv[3] = {0}, rr[3] = {0}, fv[3] = {0}, fr[3] = {0};
      if (sample_fn(ctx, jed, rv, rr) != 0) {
        te_close(&verify_eph);
        free(payload);
        return -1;
      }
      int er = 0;
      if (spec->body_id == TE_BODY_NUTATION)
        er = te_eval_nutation(&verify_eph, jed, fv, fr);
      else if (spec->body_id == TE_BODY_LIBRATION)
        er = te_eval_libration(&verify_eph, jed, fv, fr);
      else
        er = te_eval_body(&verify_eph, spec->body_id, jed, fv, fr);
      if (er != 0) {
        te_close(&verify_eph);
        free(payload);
        return -4;
      }
      double e = metric_err(spec->n_comp, spec->metric, fv, rv);
      double r = metric_err(spec->n_comp, spec->metric, fr, rr);
      sum_e2 += e * e;
      if (e > mx_e) { mx_e = e; wj = jed; }
      sum_r2 += r * r;
      if (r > mx_r) mx_r = r;
    }
    te_close(&verify_eph);
    out_res->rms_err = sqrt(sum_e2 / (double)verify_epochs);
    out_res->max_err = mx_e;
    out_res->rms_rate = sqrt(sum_r2 / (double)verify_epochs);
    out_res->max_rate = mx_r;
    out_res->worst_jed = wj;
  }

  out_res->n_blocks = (uint32_t)ceil(span / best_bd);
  out_res->n_coeff = best_nc;
  out_res->block_days = best_bd;
  out_res->payload_buf = payload;
  out_res->payload_size = payload_sz;
  return 0;
}

/* Production adapter: sample reference states from an open TeEph handle */
typedef struct {
  TeEph *eph;
  TeBodyId body_id;
} EphSampleCtx;

static int eph_sample_adapter(void *vctx, double jed, double *val,
                              double *rate) {
  EphSampleCtx *c = (EphSampleCtx *)vctx;
  if (c->body_id == TE_BODY_NUTATION)
    return te_eval_nutation(c->eph, jed, val, rate);
  if (c->body_id == TE_BODY_LIBRATION)
    return te_eval_libration(c->eph, jed, val, rate);
  return te_eval_body(c->eph, c->body_id, jed, val, rate);
}

int te_cheb_build_from_eph(const TeChebBodySpec *spec, const char *eph_path,
                           const char *out_path, int verbose) {
  if (!spec || !eph_path || !out_path)
    return -1;

  TeEph eph = {0};
  if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
    fprintf(stderr, "ERROR: failed to open %s\n", eph_path);
    return -1;
  }

  EphSampleCtx sctx = {&eph, spec->body_id};
  TeChebFitResult res;
  int rc = te_cheb_sweep_and_build(spec, eph.info.t_start, eph.info.t_end,
                                   eph_sample_adapter, &sctx, 50000u, verbose,
                                   &res);
  te_close(&eph);
  if (rc != 0) {
    fprintf(stderr, "ERROR: Chebyshev build failed for %s (rc=%d)\n",
            spec->cli_name, rc);
    return rc;
  }

  if (te_ensure_parent_dirs(out_path) != 0) {
    fprintf(stderr, "ERROR: failed creating parent directories for %s\n",
            out_path);
    free(res.payload_buf);
    return -1;
  }
  FILE *fp = fopen(out_path, "wb");
  if (!fp) {
    perror("open output");
    free(res.payload_buf);
    return -1;
  }
  int write_ok = (fwrite(res.payload_buf, 1, res.payload_size, fp) ==
                  res.payload_size);
  if (fclose(fp) != 0)
    write_ok = 0;
  free(res.payload_buf);

  if (!write_ok) {
    fprintf(stderr, "ERROR: failed writing %s\n", out_path);
    return -4;
  }

  if (verbose) {
    const char *unit = (spec->metric == TE_CHEB_METRIC_KM) ? "km" : "arcsec";
    printf("Wrote %s (%zu bytes, %.2f MB): %u blocks x %.1f d, n_coeff=%u | "
           "50k verify: RMS=%.6f %s, MAX=%.6f %s (worst JED %.2f)\n",
           out_path, res.payload_size,
           (double)res.payload_size / (1024.0 * 1024.0), res.n_blocks,
           res.block_days, res.n_coeff, res.rms_err, unit, res.max_err, unit,
           res.worst_jed);
  }
  return 0;
}
