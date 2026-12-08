/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * build_inner_poisson.c
 * =====================
 * Unified inner-planet heliocentric equinoctial + embedded Sun SSB reflex
 * Poisson builder replacing the 4 copy-pasted generators for Mercury, Venus,
 * EMB, and Mars.
 *
 * Usage:
 *   build_inner_poisson <mercury|venus|emb|mars|all> [DE441.eph] [data_dir_or_out_bin]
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
  int n_sun_samples;
  int poly_deg;
  int sun_poly_deg;
  double slow_period_yr;
  double max_period_yr;
  double prune_thresh_km;
  double sun_prune_km;
  double a_ref_au;
  double mu_helio;
  int max_freqs;
  int n_fft;
} InnerSpec;

static const InnerSpec INNER_SPECS[4] = {
    {TE_BODY_MERCURY, "mercury", 540001, 120001, 8, 4, 2000.0, 12000.0, 4.0,  4.0,
     0.387, GM_MU_SUN * (1.0 + 1.660114153054349e-7), 1400, 131072},
    {TE_BODY_VENUS,   "venus",   300001, 120001, 6, 4, 2000.0, 12000.0, 8.0,  6.0,
     0.723, GM_MU_SUN * (1.0 + 2.447838287784771e-6), 1400, 131072},
    {TE_BODY_EMB,     "emb",     270001, 120001, 6, 4, 2000.0, 12000.0, 10.0, 6.0,
     1.000, GM_MU_SUN * (1.0 + 3.040432648022642e-6), 1400, 131072},
    {TE_BODY_MARS,    "mars",    180001, 120001, 6, 4, 2000.0, 12000.0, 15.0, 8.0,
     1.524, GM_MU_SUN * (1.0 + 3.2271560e-7), 1400, 131072},
};

static void build_sun_ssb_basis(GmFreqBasis *fb, const double f[8]) {
  /* Outer planets J, S, U, N + inner V, E, M dominate Sun SSB reflex */
  const int idx[7] = {1, 2, 3, 4, 5, 6, 7};
  for (int i = 0; i < 7; ++i) {
    int kmax = (idx[i] >= 4 && idx[i] <= 5) ? 6 : 3;
    for (int k = 1; k <= kmax; ++k)
      gm_freq_basis_add(fb, k * f[idx[i]], (k <= 2) ? 2u : 1u);
  }
  for (int a = 4; a <= 7; ++a) {
    for (int b = a + 1; b <= 7; ++b) {
      for (int ka = 1; ka <= 4; ++ka) {
        for (int kb = -4; kb <= 4; ++kb) {
          if (kb == 0) continue;
          gm_freq_basis_add(fb, ka * f[a] + kb * f[b],
                            (ka + abs(kb) <= 4) ? 2u : 1u);
        }
      }
    }
  }
}

static void build_inner_planet_basis(GmFreqBasis *fb, int self_idx,
                                     const double f[8]) {
  /* Self harmonics + pairwise combinations with all other major planets */
  for (int k = 1; k <= 6; ++k)
    gm_freq_basis_add(fb, k * f[self_idx], (k <= 3) ? 2u : 1u);
  for (int p = 0; p < 8; ++p) {
    if (p == self_idx) continue;
    int kself = (p <= 4) ? 6 : 4;
    int koth = (p <= 4) ? 6 : 3;
    for (int ks = 0; ks <= kself; ++ks) {
      for (int ko = -koth; ko <= koth; ++ko) {
        if (ks == 0 && ko <= 0) continue;
        int ord = ks + abs(ko);
        if (ord > 8) continue;
        uint32_t d = (ord <= 4) ? 2u : ((ord <= 6) ? 1u : 0u);
        gm_freq_basis_add(fb, ks * f[self_idx] + ko * f[p], d);
      }
    }
  }
  /* J-S Great Inequality beats with self */
  double f_gi = fabs(2.0 * f[4] - 5.0 * f[5]);
  gm_freq_basis_add(fb, f_gi, 2u);
  gm_freq_basis_add(fb, f[self_idx] + f_gi, 1u);
  gm_freq_basis_add(fb, f[self_idx] - f_gi, 1u);
}

static int build_one_inner(const InnerSpec *sp, const char *eph_path,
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

  /* Measure heliocentric mean motions for Mercury..Neptune (0..7) */
  const int mm_pts[8] = {200001, 150001, 100001, 60001,
                         15001,  15001,  15001,  15001};
  double f_mean[8] = {0};
  for (int p = 0; p < 8; ++p) {
    double mu = (p == (int)sp->body_id) ? sp->mu_helio : GM_MU_SUN;
    if (gm_measure_mean_motion(&eph, (TeBodyId)p, 1, mu, mm_pts[p],
                               &f_mean[p]) != 0) {
      fprintf(stderr, "ERROR: failed measuring mean motion for body %d\n", p);
      te_close(&eph);
      return -1;
    }
  }

  /* ---- Step 1: Fit embedded Sun SSB ICRF Cartesian Poisson model ---- */
  int ns = sp->n_sun_samples;
  double *st_yr = (double *)malloc((size_t)ns * sizeof(double));
  double *stau = (double *)malloc((size_t)ns * sizeof(double));
  double *sun_xyz[3] = {0};
  int alloc_ok = (st_yr && stau);
  for (int a = 0; a < 3; ++a) {
    sun_xyz[a] = (double *)malloc((size_t)ns * sizeof(double));
    if (!sun_xyz[a]) alloc_ok = 0;
  }
  if (!alloc_ok) {
    free(st_yr);
    free(stau);
    for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
    te_close(&eph);
    return -3;
  }

  printf("Sampling %d Sun SSB states for %s...\n", ns, sp->cli_name);
  for (int i = 0; i < ns; ++i) {
    double jed = t_start + ((double)i / (double)(ns - 1)) * (t_end - t_start);
    st_yr[i] = (jed - t_mid) / GM_JULIAN_YEAR;
    stau[i] = st_yr[i] / t_half_yr;
    double ps[3];
    if (te_eval_body(&eph, TE_BODY_SUN, jed, ps, NULL) != 0) {
      free(st_yr);
      free(stau);
      for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
      te_close(&eph);
      return -1;
    }
    sun_xyz[0][i] = ps[0];
    sun_xyz[1][i] = ps[1];
    sun_xyz[2][i] = ps[2];
  }

  double sdt_yr = (t_end - t_start) / ((double)(ns - 1) * GM_JULIAN_YEAR);
  GmFreqBasis sun_fb;
  if (gm_freq_basis_init(&sun_fb, sp->max_freqs, 1.0 / sp->max_period_yr,
                         0.95 * (0.5 / sdt_yr),
                         0.5 / ((double)ns * sdt_yr),
                         1.0 / sp->slow_period_yr) != 0) {
    free(st_yr);
    free(stau);
    for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
    te_close(&eph);
    return -3;
  }
  build_sun_ssb_basis(&sun_fb, f_mean);

  int n_sun_cols = 0;
  double *sun_coeffs = NULL;
  if (gm_fit_freq_basis_cholesky(ns, st_yr, stau, 3, sun_xyz, &sun_fb,
                                 sp->sun_poly_deg, RIDGE_ALPHA, &n_sun_cols,
                                 &sun_coeffs) != 0) {
    gm_freq_basis_free(&sun_fb);
    free(st_yr);
    free(stau);
    for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
    te_close(&eph);
    return -1;
  }

  /* 2 NAFF rounds on Sun X, Y residuals */
  double *sres[2] = {(double *)malloc((size_t)ns * sizeof(double)),
                     (double *)malloc((size_t)ns * sizeof(double))};
  if (!sres[0] || !sres[1]) {
    free(sres[0]);
    free(sres[1]);
    free(sun_coeffs);
    gm_freq_basis_free(&sun_fb);
    free(st_yr);
    free(stau);
    for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
    te_close(&eph);
    return -3;
  }
  for (int srnd = 0; srnd < 2; ++srnd) {
    if (gm_eval_freq_basis_residuals(ns, st_yr, stau, 2, sun_xyz, &sun_fb,
                                     sp->sun_poly_deg, n_sun_cols, sun_coeffs,
                                     sres) != 0 ||
        gm_add_residual_naff_freqs(&sun_fb, ns, st_yr, sres[0], 30, 1u,
                                   sp->n_fft) != 0 ||
        gm_add_residual_naff_freqs(&sun_fb, ns, st_yr, sres[1], 20, 1u,
                                   sp->n_fft) != 0) {
      free(sres[0]);
      free(sres[1]);
      free(sun_coeffs);
      gm_freq_basis_free(&sun_fb);
      free(st_yr);
      free(stau);
      for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
      te_close(&eph);
      return -1;
    }
    free(sun_coeffs);
    sun_coeffs = NULL;
    if (gm_fit_freq_basis_cholesky(ns, st_yr, stau, 3, sun_xyz, &sun_fb,
                                   sp->sun_poly_deg, RIDGE_ALPHA, &n_sun_cols,
                                   &sun_coeffs) != 0) {
      free(sres[0]);
      free(sres[1]);
      gm_freq_basis_free(&sun_fb);
      free(st_yr);
      free(stau);
      for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
      te_close(&eph);
      return -1;
    }
  }
  free(sres[0]);
  free(sres[1]);

  /* Prune Sun frequencies < sun_prune_km */
  {
    int kept = 0, col = sp->sun_poly_deg + 1;
    for (int f = 0; f < sun_fb.count; ++f) {
      uint32_t deg = sun_fb.list[f].deg;
      int best_deg = -1;
      for (uint32_t m = 0; m <= deg; ++m) {
        double cx = hypot(sun_coeffs[(size_t)0 * n_sun_cols + col],
                          sun_coeffs[(size_t)0 * n_sun_cols + col + 1]);
        double cy = hypot(sun_coeffs[(size_t)1 * n_sun_cols + col],
                          sun_coeffs[(size_t)1 * n_sun_cols + col + 1]);
        double cz = hypot(sun_coeffs[(size_t)2 * n_sun_cols + col],
                          sun_coeffs[(size_t)2 * n_sun_cols + col + 1]);
        if (sqrt(cx * cx + cy * cy + cz * cz) >= sp->sun_prune_km)
          best_deg = (int)m;
        col += 2;
      }
      if (best_deg >= 0) {
        sun_fb.list[kept] = sun_fb.list[f];
        sun_fb.list[kept].deg = (uint32_t)best_deg;
        kept++;
      }
    }
    sun_fb.count = kept;
    free(sun_coeffs);
    sun_coeffs = NULL;
    if (gm_fit_freq_basis_cholesky(ns, st_yr, stau, 3, sun_xyz, &sun_fb,
                                   sp->sun_poly_deg, RIDGE_ALPHA, &n_sun_cols,
                                   &sun_coeffs) != 0) {
      gm_freq_basis_free(&sun_fb);
      free(st_yr);
      free(stau);
      for (int a = 0; a < 3; ++a) free(sun_xyz[a]);
      te_close(&eph);
      return -1;
    }
  }
  free(st_yr);
  free(stau);
  for (int a = 0; a < 3; ++a) free(sun_xyz[a]);

  /* ---- Step 2: Fit heliocentric equinoctial planet Poisson model ---- */
  int np = sp->n_samples;
  double *t_yr = (double *)malloc((size_t)np * sizeof(double));
  double *tau = (double *)malloc((size_t)np * sizeof(double));
  double *elem[6] = {0};
  alloc_ok = (t_yr && tau);
  for (int e = 0; e < 6; ++e) {
    elem[e] = (double *)malloc((size_t)np * sizeof(double));
    if (!elem[e]) alloc_ok = 0;
  }
  if (!alloc_ok) {
    free(t_yr);
    free(tau);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    free(sun_coeffs);
    gm_freq_basis_free(&sun_fb);
    te_close(&eph);
    return -3;
  }

  printf("Sampling %d heliocentric %s states...\n", np, sp->cli_name);
  double prev_lam = 0.0, unwrap_off = 0.0;
  for (int i = 0; i < np; ++i) {
    double jed = t_start + ((double)i / (double)(np - 1)) * (t_end - t_start);
    t_yr[i] = (jed - t_mid) / GM_JULIAN_YEAR;
    tau[i] = t_yr[i] / t_half_yr;
    double pos[3], vel[3];
    if (te_eval_relative(&eph, sp->body_id, TE_BODY_SUN, jed, pos, vel) != 0) {
      free(t_yr);
      free(tau);
      for (int e = 0; e < 6; ++e) free(elem[e]);
      free(sun_coeffs);
      gm_freq_basis_free(&sun_fb);
      te_close(&eph);
      return -1;
    }
    double a_au, lam_rad, k_eq, h_eq, q_eq, p_eq;
    if (gm_state_to_equinoctial(pos, vel, sp->mu_helio, &a_au, &lam_rad, &k_eq,
                                &h_eq, &q_eq, &p_eq) != 0) {
      free(t_yr);
      free(tau);
      for (int e = 0; e < 6; ++e) free(elem[e]);
      free(sun_coeffs);
      gm_freq_basis_free(&sun_fb);
      te_close(&eph);
      return -1;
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

  double dt_yr = (t_end - t_start) / ((double)(np - 1) * GM_JULIAN_YEAR);
  GmFreqBasis fb;
  if (gm_freq_basis_init(&fb, sp->max_freqs, 1.0 / sp->max_period_yr,
                         0.95 * (0.5 / dt_yr), 0.5 / ((double)np * dt_yr),
                         1.0 / sp->slow_period_yr) != 0) {
    free(t_yr);
    free(tau);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    free(sun_coeffs);
    gm_freq_basis_free(&sun_fb);
    te_close(&eph);
    return -3;
  }
  build_inner_planet_basis(&fb, (int)sp->body_id, f_mean);

  int n_cols = 0;
  double *coeffs_flat = NULL;
  if (gm_fit_freq_basis_cholesky(np, t_yr, tau, 6, elem, &fb, sp->poly_deg,
                                 RIDGE_ALPHA, &n_cols, &coeffs_flat) != 0) {
    gm_freq_basis_free(&fb);
    free(t_yr);
    free(tau);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    free(sun_coeffs);
    gm_freq_basis_free(&sun_fb);
    te_close(&eph);
    return -1;
  }

  /* 3 rounds of NAFF residual refinement on planet equinoctial elements */
  double *pres[4] = {0};
  int pres_ok = 1;
  for (int e = 0; e < 4; ++e) {
    pres[e] = (double *)malloc((size_t)np * sizeof(double));
    if (!pres[e]) pres_ok = 0;
  }
  if (!pres_ok) {
    for (int e = 0; e < 4; ++e) free(pres[e]);
    free(coeffs_flat);
    gm_freq_basis_free(&fb);
    free(t_yr);
    free(tau);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    free(sun_coeffs);
    gm_freq_basis_free(&sun_fb);
    te_close(&eph);
    return -3;
  }
  for (int rnd = 0; rnd < 3; ++rnd) {
    if (gm_eval_freq_basis_residuals(np, t_yr, tau, 4, elem, &fb, sp->poly_deg,
                                     n_cols, coeffs_flat, pres) != 0 ||
        gm_add_residual_naff_freqs(&fb, np, t_yr, pres[1], 30, 1u, sp->n_fft) != 0 ||
        gm_add_residual_naff_freqs(&fb, np, t_yr, pres[2], 20, 1u, sp->n_fft) != 0 ||
        gm_add_residual_naff_freqs(&fb, np, t_yr, pres[3], 20, 1u, sp->n_fft) != 0 ||
        gm_add_residual_naff_freqs(&fb, np, t_yr, pres[0], 15, 1u, sp->n_fft) != 0) {
      for (int e = 0; e < 4; ++e) free(pres[e]);
      free(coeffs_flat);
      gm_freq_basis_free(&fb);
      free(t_yr);
      free(tau);
      for (int e = 0; e < 6; ++e) free(elem[e]);
      free(sun_coeffs);
      gm_freq_basis_free(&sun_fb);
      te_close(&eph);
      return -1;
    }
    free(coeffs_flat);
    coeffs_flat = NULL;
    if (gm_fit_freq_basis_cholesky(np, t_yr, tau, 6, elem, &fb, sp->poly_deg,
                                   RIDGE_ALPHA, &n_cols, &coeffs_flat) != 0) {
      for (int e = 0; e < 4; ++e) free(pres[e]);
      gm_freq_basis_free(&fb);
      free(t_yr);
      free(tau);
      for (int e = 0; e < 6; ++e) free(elem[e]);
      free(sun_coeffs);
      gm_freq_basis_free(&sun_fb);
      te_close(&eph);
      return -1;
    }
  }
  for (int e = 0; e < 4; ++e) free(pres[e]);

  /* Prune planet frequencies < prune_thresh_km */
  {
    double a_ref_km = sp->a_ref_au * GM_AU_KM;
    int kept = 0, col = sp->poly_deg + 1;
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
        if (sqrt(c_a * c_a + c_lam * c_lam + c_k * c_k + c_h * c_h + c_q * c_q +
                 c_p * c_p) >= sp->prune_thresh_km)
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
    if (gm_fit_freq_basis_cholesky(np, t_yr, tau, 6, elem, &fb, sp->poly_deg,
                                   RIDGE_ALPHA, &n_cols, &coeffs_flat) != 0) {
      gm_freq_basis_free(&fb);
      free(t_yr);
      free(tau);
      for (int e = 0; e < 6; ++e) free(elem[e]);
      free(sun_coeffs);
      gm_freq_basis_free(&sun_fb);
      te_close(&eph);
      return -1;
    }
  }

  const TeCatalogEntry *ce = te_catalog_for_body(sp->body_id, 0);
  if (!ce) {
    fprintf(stderr, "ERROR: missing catalog entry for %s\n", sp->cli_name);
    free(coeffs_flat);
    free(sun_coeffs);
    gm_freq_basis_free(&fb);
    gm_freq_basis_free(&sun_fb);
    free(t_yr);
    free(tau);
    for (int e = 0; e < 6; ++e) free(elem[e]);
    te_close(&eph);
    return -1;
  }
  InnerPoisHdr hdr;
  memset(&hdr, 0, sizeof(hdr));
  memcpy(hdr.magic, ce->magic, 8u);
  hdr.version = 1u;
  hdr.poly_deg = (uint32_t)sp->poly_deg;
  hdr.n_freqs = (uint32_t)fb.count;
  hdr.n_cols = (uint32_t)n_cols;
  hdr.sun_poly_deg = (uint32_t)sp->sun_poly_deg;
  hdr.n_sun_freqs = (uint32_t)sun_fb.count;
  hdr.n_sun_cols = (uint32_t)n_sun_cols;
  hdr.t_start = t_start;
  hdr.t_end = t_end;
  hdr.t_mid = t_mid;
  hdr.t_half_yr = t_half_yr;

  int wok = 0;
  if (te_ensure_parent_dirs(out_path) == 0) {
    FILE *out = fopen(out_path, "wb");
    if (out) {
      wok = (fwrite(&hdr, sizeof(hdr), 1, out) == 1 &&
             fwrite(fb.list, sizeof(EquinPoisFreq), (size_t)fb.count, out) ==
                 (size_t)fb.count &&
             fwrite(coeffs_flat, sizeof(double), 6u * (size_t)n_cols, out) ==
                 6u * (size_t)n_cols &&
             fwrite(sun_fb.list, sizeof(EquinPoisFreq), (size_t)sun_fb.count,
                    out) == (size_t)sun_fb.count &&
             fwrite(sun_coeffs, sizeof(double), 3u * (size_t)n_sun_cols, out) ==
                 3u * (size_t)n_sun_cols);
      if (fclose(out) != 0)
        wok = 0;
    }
  }

  size_t total_bytes =
      sizeof(hdr) + (size_t)fb.count * sizeof(EquinPoisFreq) +
      6u * (size_t)n_cols * sizeof(double) +
      (size_t)sun_fb.count * sizeof(EquinPoisFreq) +
      3u * (size_t)n_sun_cols * sizeof(double);

  free(coeffs_flat);
  free(sun_coeffs);
  gm_freq_basis_free(&fb);
  gm_freq_basis_free(&sun_fb);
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
}

static int has_bin_suffix(const char *s) {
  size_t n = strlen(s);
  return (n >= 4 && strcmp(s + n - 4, ".bin") == 0);
}

int main(int argc, char **argv) {
  setvbuf(stdout, NULL, _IONBF, 0);
  if (argc < 2) {
    fprintf(stderr,
            "Usage: %s <mercury|venus|emb|mars|all> [DE441.eph] "
            "[data_dir_or_out_bin]\n",
            argv[0]);
    return 1;
  }
  const char *target = argv[1];
  const char *eph_path = (argc > 2) ? argv[2] : "DE441.eph";
  const char *out_arg = (argc > 3) ? argv[3] : "data";

  if (strcmp(target, "all") == 0) {
    int rc = 0;
    for (int i = 0; i < 4; ++i) {
      const TeCatalogEntry *ce = te_catalog_for_body(INNER_SPECS[i].body_id, 0);
      if (!ce) {
        fprintf(stderr, "ERROR: missing catalog entry for %s\n",
                INNER_SPECS[i].cli_name);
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
      if (build_one_inner(&INNER_SPECS[i], eph_path, out_path) != 0)
        rc = 1;
    }
    return rc;
  }

  for (int i = 0; i < 4; ++i) {
    if (strcmp(target, INNER_SPECS[i].cli_name) == 0) {
      const TeCatalogEntry *ce = te_catalog_for_body(INNER_SPECS[i].body_id, 0);
      if (!ce) {
        fprintf(stderr, "ERROR: missing catalog entry for %s\n",
                INNER_SPECS[i].cli_name);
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
      return (build_one_inner(&INNER_SPECS[i], eph_path, out_path) == 0) ? 0 : 1;
    }
  }
  fprintf(stderr, "ERROR: unknown inner planet '%s'\n", target);
  return 1;
}
