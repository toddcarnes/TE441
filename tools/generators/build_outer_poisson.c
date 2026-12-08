/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * build_outer_poisson.c
 * =====================
 * Unified outer-planet SSB equinoctial Poisson builder replacing the 5
 * copy-pasted generators for Jupiter, Saturn, Uranus, Neptune, and Pluto.
 *
 * Usage:
 *   build_outer_poisson <jupiter|saturn|uranus|neptune|pluto|all> [DE441.eph] [data_dir_or_out_bin]
 */

#include "gen_math.h"
#include "gen_mkdir.h"
#include "te441.h"
#include "te441_format.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define VERIFY_EPOCHS 50000u
#define RIDGE_ALPHA   1e-4

typedef struct {
  TeBodyId body_id;
  const char *cli_name;
  int n_samples;
  int poly_deg;
  double slow_period_yr;
  double max_period_yr;
  double prune_thresh_km;
  double a_ref_au;
  double mu_km3s2;
  int max_freqs;
  int n_naff_rounds;
  int n_fft;
  int include_pluto_harmonics;
} OuterSpec;

static const OuterSpec OUTER_SPECS[5] = {
    {TE_BODY_JUPITER, "jupiter", 50001, 6, 2000.0, 25000.0, 80.0,  5.204,
     GM_MU_SUN / ((1.0 + 9.547919e-4) * (1.0 + 9.547919e-4)), 1400, 3, 65536, 0},
    {TE_BODY_SATURN,  "saturn",  45001, 6, 2000.0, 25000.0, 150.0, 9.582,
     GM_MU_SSB, 1400, 3, 65536, 0},
    {TE_BODY_URANUS,  "uranus",  30001, 5, 2000.0, 25000.0, 150.0, 19.20,
     GM_MU_SSB, 1400, 2, 32768, 0},
    {TE_BODY_NEPTUNE, "neptune", 25001, 5, 2000.0, 25000.0, 500.0, 30.07,
     GM_MU_SSB, 1024, 0, 32768, 0},
    {TE_BODY_PLUTO,   "pluto",   20001, 5, 1200.0, 26000.0, 500.0, 39.48,
     GM_MU_SSB, 1400, 3, 32768, 1},
};

static void build_outer_basis(GmFreqBasis *fb, const OuterSpec *sp, double f_J,
                              double f_S, double f_U, double f_N, double f_P) {
  /* High-priority near-resonances with explicit higher Poisson degree */
  double f_2N_U = fabs(2.0 * f_N - f_U); /* Uranus-Neptune 2:1 (~4,234 yr) */
  double f_gi = fabs(2.0 * f_J - 5.0 * f_S); /* Jupiter-Saturn 5:2 (~883 yr) */
  double f_g6 = 1.0 / 45876.0;
  double f_s6 = 1.0 / 49200.0;

  gm_freq_basis_add(fb, f_2N_U, 4u);
  gm_freq_basis_add(fb, 2.0 * f_2N_U, 3u);
  gm_freq_basis_add(fb, 3.0 * f_2N_U, 3u);
  gm_freq_basis_add(fb, 4.0 * f_2N_U, 2u);
  gm_freq_basis_add(fb, 5.0 * f_2N_U, 2u);
  for (int k = 1; k <= 4; ++k)
    gm_freq_basis_add(fb, k * f_gi, (k == 1) ? 3u : ((k == 2) ? 2u : 1u));
  gm_freq_basis_add(fb, fabs(f_S - 3.0 * f_U), 2u);
  for (int m = 1; m <= 4; ++m) {
    gm_freq_basis_add(fb, m * f_2N_U + f_g6, 1u);
    gm_freq_basis_add(fb, m * f_2N_U - f_g6, 1u);
    gm_freq_basis_add(fb, m * f_2N_U + f_s6, 0u);
    gm_freq_basis_add(fb, m * f_2N_U - f_s6, 0u);
  }

  /* Core outer-planet fundamentals & harmonics */
  for (int k = 1; k <= 8; ++k) {
    uint32_t d = (k <= 3) ? 3u : 1u;
    gm_freq_basis_add(fb, k * f_J, d);
    gm_freq_basis_add(fb, k * f_S, d);
    gm_freq_basis_add(fb, k * f_U, (k <= 2) ? 3u : 1u);
    gm_freq_basis_add(fb, k * f_N, (k <= 2) ? 3u : 1u);
    if (sp->include_pluto_harmonics)
      gm_freq_basis_add(fb, k * f_P, (k <= 3) ? 3u : 1u);
  }
  /* Pairwise outer-planet synodic & resonant combinations */
  const double f4[4] = {f_J, f_S, f_U, f_N};
  for (int a = 0; a < 4; ++a) {
    for (int b = a + 1; b < 4; ++b) {
      int kmax = (a == 0 && b == 1) ? 8 : ((a == 2 && b == 3) ? 8 : 5);
      for (int ka = 1; ka <= kmax; ++ka) {
        for (int kb = -kmax; kb <= kmax; ++kb) {
          if (kb == 0) continue;
          int ord = ka + abs(kb);
          uint32_t d = (ord <= 4) ? 2u : ((ord <= 7) ? 99u : 0u);
          gm_freq_basis_add(fb, ka * f4[a] + kb * f4[b], d);
        }
      }
    }
  }
  /* 3-body J-S-U and S-U-N combinations */
  for (int kj = -3; kj <= 3; ++kj) {
    for (int ks = -3; ks <= 3; ++ks) {
      for (int ku = -2; ku <= 2; ++ku) {
        if ((kj != 0) + (ks != 0) + (ku != 0) < 3) continue;
        if (abs(kj) + abs(ks) + abs(ku) <= 6)
          gm_freq_basis_add(fb, kj * f_J + ks * f_S + ku * f_U, 99u);
      }
    }
  }
  for (int ks = -2; ks <= 2; ++ks) {
    for (int ku = -3; ku <= 3; ++ku) {
      for (int kn = -3; kn <= 3; ++kn) {
        if ((ks != 0) + (ku != 0) + (kn != 0) < 3) continue;
        if (abs(ks) + abs(ku) + abs(kn) <= 6)
          gm_freq_basis_add(fb, ks * f_S + ku * f_U + kn * f_N, 99u);
      }
    }
  }
  if (sp->include_pluto_harmonics) {
    for (int k = 0; k < 4; ++k) {
      for (int ka = 1; ka <= 4; ++ka) {
        for (int kp = -5; kp <= 5; ++kp) {
          if (kp == 0) continue;
          gm_freq_basis_add(fb, ka * f4[k] + kp * f_P,
                            (ka + abs(kp) <= 5) ? 2u : 99u);
        }
      }
    }
  }
}

static int build_one_outer(const OuterSpec *sp, const char *eph_path,
                           const char *out_path) {
  TeEph eph = {0};
  if (te_open(eph_path, TE_LOAD_STREAM, &eph) != 0) {
    fprintf(stderr, "ERROR: failed to open %s\n", eph_path);
    return -1;
  }

  double t_start = eph.info.t_start;
  double t_end = eph.info.t_end;
  double t_mid = 0.5 * (t_start + t_end);
  double t_half_yr = 0.5 * (t_end - t_start) / GM_JULIAN_YEAR;

  double f_J = 0.0, f_S = 0.0, f_U = 0.0, f_N = 0.0, f_P = 0.0;
  if (gm_measure_mean_motion(&eph, TE_BODY_JUPITER, 0, GM_MU_SSB, 20001, &f_J) != 0 ||
      gm_measure_mean_motion(&eph, TE_BODY_SATURN, 0, GM_MU_SSB, 15001, &f_S) != 0 ||
      gm_measure_mean_motion(&eph, TE_BODY_URANUS, 0, GM_MU_SSB, 10001, &f_U) != 0 ||
      gm_measure_mean_motion(&eph, TE_BODY_NEPTUNE, 0, GM_MU_SSB, 10001, &f_N) != 0 ||
      (sp->include_pluto_harmonics &&
       gm_measure_mean_motion(&eph, TE_BODY_PLUTO, 0, GM_MU_SSB, 10001, &f_P) != 0)) {
    fprintf(stderr, "ERROR: failed measuring outer-planet mean motions\n");
    te_close(&eph);
    return -1;
  }

  int n_s = sp->n_samples;
  double *t_yr = (double *)malloc((size_t)n_s * sizeof(double));
  double *tau = (double *)malloc((size_t)n_s * sizeof(double));
  double *elem[6] = {0};
  int alloc_ok = (t_yr && tau);
  for (int e = 0; e < 6; ++e) {
    elem[e] = (double *)malloc((size_t)n_s * sizeof(double));
    if (!elem[e]) alloc_ok = 0;
  }
  if (!alloc_ok) {
    free(t_yr);
    free(tau);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    te_close(&eph);
    return -3;
  }

  printf("Sampling %d %s states across [%.2f, %.2f]...\n", n_s, sp->cli_name,
         t_start, t_end);
  double prev_lam = 0.0, unwrap_off = 0.0;
  for (int i = 0; i < n_s; ++i) {
    double jed = t_start + ((double)i / (double)(n_s - 1)) * (t_end - t_start);
    t_yr[i] = (jed - t_mid) / GM_JULIAN_YEAR;
    tau[i] = t_yr[i] / t_half_yr;
    double pos[3], vel[3];
    if (te_eval_body(&eph, sp->body_id, jed, pos, vel) != 0) {
      fprintf(stderr, "ERROR: eval failed at JED %.2f\n", jed);
      goto fail;
    }
    double a_au, lam_rad, k_eq, h_eq, q_eq, p_eq;
    if (gm_state_to_equinoctial(pos, vel, sp->mu_km3s2, &a_au, &lam_rad, &k_eq,
                                &h_eq, &q_eq, &p_eq) != 0) {
      fprintf(stderr, "ERROR: equinoctial conversion failed at JED %.2f\n", jed);
      goto fail;
    }
    if (i > 0) {
      double dl = lam_rad - prev_lam;
      if (dl > M_PI) unwrap_off -= GM_TWO_PI;
      else if (dl < -M_PI) unwrap_off += GM_TWO_PI;
    }
    prev_lam = lam_rad;
    elem[0][i] = a_au;
    elem[1][i] = (lam_rad + unwrap_off) * GM_RAD_TO_DEG;
    elem[2][i] = k_eq;
    elem[3][i] = h_eq;
    elem[4][i] = q_eq;
    elem[5][i] = p_eq;
  }

  double dt_yr = (t_end - t_start) / ((double)(n_s - 1) * GM_JULIAN_YEAR);
  double f_nyq = 0.5 / dt_yr;
  double df_bin = 1.0 / ((double)n_s * dt_yr);

  GmFreqBasis fb;
  if (gm_freq_basis_init(&fb, sp->max_freqs, 1.0 / sp->max_period_yr,
                         0.95 * f_nyq, 0.5 * df_bin,
                         1.0 / sp->slow_period_yr) != 0)
    goto fail;
  build_outer_basis(&fb, sp, f_J, f_S, f_U, f_N, f_P);

  int n_cols = 0;
  double *coeffs_flat = NULL;
  printf("Pass 1 (theoretical): %d candidate frequencies...\n", fb.count);
  if (gm_fit_freq_basis_cholesky(n_s, t_yr, tau, 6, elem, &fb, sp->poly_deg,
                                 RIDGE_ALPHA, &n_cols, &coeffs_flat) != 0) {
    gm_freq_basis_free(&fb);
    goto fail;
  }

  /* Optional iterative NAFF residual refinement rounds */
  if (sp->n_naff_rounds > 0) {
    double *res[4] = {0};
    int res_ok = 1;
    for (int e = 0; e < 4; ++e) {
      res[e] = (double *)malloc((size_t)n_s * sizeof(double));
      if (!res[e]) res_ok = 0;
    }
    if (!res_ok) {
      for (int e = 0; e < 4; ++e) free(res[e]);
      free(coeffs_flat);
      gm_freq_basis_free(&fb);
      goto fail;
    }
    for (int rnd = 0; rnd < sp->n_naff_rounds; ++rnd) {
      if (gm_eval_freq_basis_residuals(n_s, t_yr, tau, 4, elem, &fb,
                                       sp->poly_deg, n_cols, coeffs_flat,
                                       res) != 0 ||
          gm_add_residual_naff_freqs(&fb, n_s, t_yr, res[1], 30, 1u, sp->n_fft) != 0 ||
          gm_add_residual_naff_freqs(&fb, n_s, t_yr, res[2], 20, 1u, sp->n_fft) != 0 ||
          gm_add_residual_naff_freqs(&fb, n_s, t_yr, res[3], 20, 1u, sp->n_fft) != 0 ||
          gm_add_residual_naff_freqs(&fb, n_s, t_yr, res[0], 15, 1u, sp->n_fft) != 0) {
        for (int e = 0; e < 4; ++e) free(res[e]);
        free(coeffs_flat);
        gm_freq_basis_free(&fb);
        goto fail;
      }
      int prev_c = fb.count;
      free(coeffs_flat);
      coeffs_flat = NULL;
      printf("NAFF round %d (%d freqs total)...\n", rnd + 1, prev_c);
      if (gm_fit_freq_basis_cholesky(n_s, t_yr, tau, 6, elem, &fb, sp->poly_deg,
                                     RIDGE_ALPHA, &n_cols, &coeffs_flat) != 0) {
        for (int e = 0; e < 4; ++e) free(res[e]);
        gm_freq_basis_free(&fb);
        goto fail;
      }
    }
    for (int e = 0; e < 4; ++e) free(res[e]);
  }

  /* Prune frequencies below prune_thresh_km */
  double a_ref_km = sp->a_ref_au * GM_AU_KM;
  int kept = 0;
  int col = sp->poly_deg + 1;
  for (int f = 0; f < fb.count; ++f) {
    uint32_t deg = fb.list[f].deg;
    int best_deg = -1;
    for (uint32_t m = 0; m <= deg; ++m) {
      double c_a = hypot(coeffs_flat[(size_t)0 * n_cols + col],
                         coeffs_flat[(size_t)0 * n_cols + col + 1]) *
                   GM_AU_KM;
      double c_lam = hypot(coeffs_flat[(size_t)1 * n_cols + col],
                           coeffs_flat[(size_t)1 * n_cols + col + 1]) *
                     GM_DEG_TO_RAD * a_ref_km;
      double c_k = hypot(coeffs_flat[(size_t)2 * n_cols + col],
                         coeffs_flat[(size_t)2 * n_cols + col + 1]) *
                   a_ref_km;
      double c_h = hypot(coeffs_flat[(size_t)3 * n_cols + col],
                         coeffs_flat[(size_t)3 * n_cols + col + 1]) *
                   a_ref_km;
      double c_q = hypot(coeffs_flat[(size_t)4 * n_cols + col],
                         coeffs_flat[(size_t)4 * n_cols + col + 1]) *
                   2.0 * a_ref_km;
      double c_p = hypot(coeffs_flat[(size_t)5 * n_cols + col],
                         coeffs_flat[(size_t)5 * n_cols + col + 1]) *
                   2.0 * a_ref_km;
      double imp = sqrt(c_a * c_a + c_lam * c_lam + c_k * c_k + c_h * c_h +
                        c_q * c_q + c_p * c_p);
      if (imp >= sp->prune_thresh_km)
        best_deg = (int)m;
      col += 2;
    }
    if (best_deg >= 0) {
      fb.list[kept] = fb.list[f];
      fb.list[kept].deg = (uint32_t)best_deg;
      kept++;
    }
  }
  fb.count = kept;
  free(coeffs_flat);
  coeffs_flat = NULL;

  if (gm_fit_freq_basis_cholesky(n_s, t_yr, tau, 6, elem, &fb, sp->poly_deg,
                                 RIDGE_ALPHA, &n_cols, &coeffs_flat) != 0) {
    gm_freq_basis_free(&fb);
    goto fail;
  }

  const TeCatalogEntry *ce = te_catalog_for_body(sp->body_id, 0);
  if (!ce) {
    fprintf(stderr, "ERROR: missing catalog entry for %s\n", sp->cli_name);
    free(coeffs_flat);
    gm_freq_basis_free(&fb);
    goto fail;
  }
  OuterPoisHdr hdr;
  memset(&hdr, 0, sizeof(hdr));
  memcpy(hdr.magic, ce->magic, 8u);
  hdr.version = 1u;
  hdr.poly_deg = (uint32_t)sp->poly_deg;
  hdr.n_freqs = (uint32_t)fb.count;
  hdr.n_cols = (uint32_t)n_cols;
  hdr.t_start = t_start;
  hdr.t_end = t_end;
  hdr.t_mid = t_mid;
  hdr.t_half_yr = t_half_yr;

  if (te_ensure_parent_dirs(out_path) != 0) {
    fprintf(stderr, "ERROR: failed creating parent directories for %s\n", out_path);
    free(coeffs_flat);
    gm_freq_basis_free(&fb);
    goto fail;
  }
  FILE *out = fopen(out_path, "wb");
  if (!out) {
    perror("open output");
    free(coeffs_flat);
    gm_freq_basis_free(&fb);
    goto fail;
  }
  int wok =
      (fwrite(&hdr, sizeof(hdr), 1, out) == 1 &&
       fwrite(fb.list, sizeof(EquinPoisFreq), (size_t)fb.count, out) ==
           (size_t)fb.count &&
       fwrite(coeffs_flat, sizeof(double), 6u * (size_t)n_cols, out) ==
           6u * (size_t)n_cols);
  if (fclose(out) != 0)
    wok = 0;

  size_t total_bytes = sizeof(hdr) + (size_t)fb.count * sizeof(EquinPoisFreq) +
                       6u * (size_t)n_cols * sizeof(double);
  free(coeffs_flat);
  gm_freq_basis_free(&fb);
  free(t_yr);
  free(tau);
  for (int e = 0; e < 6; ++e) free(elem[e]);

  if (!wok) {
    fprintf(stderr, "ERROR: write failed for %s\n", out_path);
    te_close(&eph);
    return -4;
  }

  double rms_km = 0, max_km = 0, rms_as = 0, max_as = 0, rms_v = 0, max_v = 0,
         wj = 0;
  if (gm_verify_body_vs_eph(&eph, out_path, sp->body_id, VERIFY_EPOCHS, &rms_km,
                            &max_km, &rms_as, &max_as, &rms_v, &max_v,
                            &wj) != 0) {
    fprintf(stderr, "ERROR: verification failed for %s\n", out_path);
    te_close(&eph);
    return -1;
  }
  printf("Wrote %s (%zu bytes, %.2f KB) | 50k verify via te441: "
         "RMS=%.2f km (%.4f\"), MAX=%.2f km (%.4f\"), vel RMS=%.3e km/s\n",
         out_path, total_bytes, (double)total_bytes / 1024.0, rms_km, rms_as,
         max_km, max_as, rms_v);
  te_close(&eph);
  return 0;

fail:
  free(t_yr);
  free(tau);
  for (int e = 0; e < 6; ++e) free(elem[e]);
  te_close(&eph);
  return -1;
}

static int has_bin_suffix(const char *s) {
  size_t n = strlen(s);
  return (n >= 4 && strcmp(s + n - 4, ".bin") == 0);
}

int main(int argc, char **argv) {
  setvbuf(stdout, NULL, _IONBF, 0);
  if (argc < 2) {
    fprintf(stderr,
            "Usage: %s <jupiter|saturn|uranus|neptune|pluto|all> [DE441.eph] "
            "[data_dir_or_out_bin]\n",
            argv[0]);
    return 1;
  }
  const char *target = argv[1];
  const char *eph_path = (argc > 2) ? argv[2] : "DE441.eph";
  const char *out_arg = (argc > 3) ? argv[3] : "data";

  if (strcmp(target, "all") == 0) {
    int rc = 0;
    for (int i = 0; i < 5; ++i) {
      const TeCatalogEntry *ce = te_catalog_for_body(OUTER_SPECS[i].body_id, 0);
      if (!ce) {
        fprintf(stderr, "ERROR: missing catalog entry for %s\n",
                OUTER_SPECS[i].cli_name);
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
      if (build_one_outer(&OUTER_SPECS[i], eph_path, out_path) != 0)
        rc = 1;
    }
    return rc;
  }

  for (int i = 0; i < 5; ++i) {
    if (strcmp(target, OUTER_SPECS[i].cli_name) == 0) {
      const TeCatalogEntry *ce = te_catalog_for_body(OUTER_SPECS[i].body_id, 0);
      if (!ce) {
        fprintf(stderr, "ERROR: missing catalog entry for %s\n",
                OUTER_SPECS[i].cli_name);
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
      return (build_one_outer(&OUTER_SPECS[i], eph_path, out_path) == 0) ? 0 : 1;
    }
  }
  fprintf(stderr, "ERROR: unknown outer planet '%s'\n", target);
  return 1;
}
