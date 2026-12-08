/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * test_generators.c
 * =================
 * In-process CTest suite verifying the generator engines (`cheb_builder` and
 * `gen_math`) on analytic functions and known-good mathematical problems
 * without requiring the 2.79 GB DE441.eph fixture.
 */

#include "cheb_builder.h"
#include "gen_math.h"
#include "gen_mkdir.h"
#include "te441.h"
#include "te441_format.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

#define SEC_PER_DAY 86400.0

static int fail_count = 0;

static void check(int cond, const char *msg) {
  if (!cond) {
    fprintf(stderr, "FAIL: %s\n", msg);
    fail_count++;
  }
}

/* Analytic 3D circular-ish orbit (exact position & velocity) */
static int analytic_orbit_3d(void *ctx, double jed, double *val, double *rate) {
  (void)ctx;
  const double R = 1.5e8; /* ~1 AU in km */
  const double w = 2.0 * M_PI / 365.25;
  double t = jed - 2451545.0;
  val[0] = R * cos(w * t);
  val[1] = 0.9 * R * sin(w * t);
  val[2] = 0.1 * R * sin(2.0 * w * t);
  if (rate) {
    rate[0] = -R * w * sin(w * t) / SEC_PER_DAY;
    rate[1] = 0.9 * R * w * cos(w * t) / SEC_PER_DAY;
    rate[2] = 0.2 * R * w * cos(2.0 * w * t) / SEC_PER_DAY;
  }
  return 0;
}

/* Analytic 2D nutation-like signal */
static int analytic_nut_2d(void *ctx, double jed, double *val, double *rate) {
  (void)ctx;
  const double w1 = 2.0 * M_PI / 182.625;
  const double w2 = 2.0 * M_PI / 13.66;
  double t = jed - 2451545.0;
  val[0] = 1e-4 * sin(w1 * t) + 1e-5 * cos(w2 * t);
  val[1] = 5e-5 * cos(w1 * t) - 5e-6 * sin(w2 * t);
  if (rate) {
    rate[0] = (1e-4 * w1 * cos(w1 * t) - 1e-5 * w2 * sin(w2 * t)) / SEC_PER_DAY;
    rate[1] = (-5e-5 * w1 * sin(w1 * t) - 5e-6 * w2 * cos(w2 * t)) / SEC_PER_DAY;
  }
  return 0;
}

static void test_cheb_builder_analytic(void) {
  /* 1. Spec table lookup covers all 13 slots */
  for (int i = 0; i < TE_N_SLOTS; ++i) {
    const TeChebBodySpec *sp = te_cheb_spec_by_id((TeBodyId)i);
    check(sp != NULL && sp->body_id == (TeBodyId)i, "cheb spec by id");
    if (sp)
      check(te_cheb_spec_by_name(sp->cli_name) == sp, "cheb spec by name");
  }
  check(te_cheb_spec_by_name("nonexistent") == NULL, "cheb spec unknown");

  /* 2. Sweep & build a 3D Chebyshev payload on an analytic 1-AU orbit */
  static const TeChebCandidate cands3d[] = {
      {10, 64.0}, {14, 64.0}, {16, 32.0}, {18, 64.0}};
  TeChebBodySpec spec3d = {
      TE_BODY_MARS, "mars", 3, TE_CHEB_METRIC_KM, 1e-2, 500u,
      cands3d,      4u,     NULL, 0u};

  TeChebFitResult res3d;
  int rc = te_cheb_sweep_and_build(&spec3d, 2451545.0, 2451545.0 + 365.25,
                                   analytic_orbit_3d, NULL, 1000u, 0, &res3d);
  check(rc == 0 && res3d.payload_buf != NULL, "cheb sweep 3D analytic orbit");
  if (rc == 0) {
    check(res3d.max_err < 1e-2, "cheb 3D max pos error < 0.01 km");
    check(res3d.max_rate < 1e-6, "cheb 3D max vel error < 1e-6 km/s");
    /* Round-trip through te_open_memory in TE_LOAD_MEMORY mode */
    TeEph eph = {0};
    check(te_open_memory(res3d.payload_buf, res3d.payload_size, TE_LOAD_MEMORY,
                         &eph) == 0,
          "open generated 3D Chebyshev via te_open_memory");
    double p[3], v[3], rp[3], rv[3];
    double jed = 2451600.25;
    analytic_orbit_3d(NULL, jed, rp, rv);
    check(te_eval_body(&eph, TE_BODY_MARS, jed, p, v) == 0,
          "eval generated 3D Chebyshev");
    double dp = sqrt((p[0] - rp[0]) * (p[0] - rp[0]) +
                     (p[1] - rp[1]) * (p[1] - rp[1]) +
                     (p[2] - rp[2]) * (p[2] - rp[2]));
    check(dp < 1e-2, "generated 3D Chebyshev matches analytic orbit");
    te_close(&eph);
    free(res3d.payload_buf);
  }

  /* 3. Sweep & build a 2D Nutation Chebyshev payload via block_cands sweep */
  static const double bcands2d[] = {16.0, 32.0};
  TeChebBodySpec spec2d = {
      TE_BODY_NUTATION, "nutation", 2, TE_CHEB_METRIC_ARCSEC, 1e-4, 500u,
      NULL,             0u,         bcands2d, 2u};

  TeChebFitResult res2d;
  rc = te_cheb_sweep_and_build(&spec2d, 2451545.0, 2451545.0 + 180.0,
                               analytic_nut_2d, NULL, 500u, 0, &res2d);
  check(rc == 0 && res2d.payload_buf != NULL, "cheb sweep 2D analytic nutation");
  if (rc == 0) {
    check(res2d.max_err < 1e-4, "cheb 2D max error < 0.1 mas");
    free(res2d.payload_buf);
  }
}

static void test_gen_math_in_process(void) {
  /* 1. Cholesky factorization & solve on a known 3x3 SPD system */
  {
    double A[9] = {4.0, 2.0, 2.0, 2.0, 10.0, 5.0, 2.0, 5.0, 14.0};
    double b[3] = {14.0, 37.0, 54.0}; /* exact x = {1, 2, 3} */
    double x[3] = {0};
    check(gm_cholesky_factor(3, A) == 0, "gm_cholesky_factor SPD");
    gm_cholesky_solve(3, A, b, x);
    check(fabs(x[0] - 1.0) < 1e-12 && fabs(x[1] - 2.0) < 1e-12 &&
              fabs(x[2] - 3.0) < 1e-12,
          "gm_cholesky_solve exact solution");
    double bad[4] = {1.0, 2.0, 2.0, 1.0}; /* indefinite */
    check(gm_cholesky_factor(2, bad) < 0, "gm_cholesky_factor rejects non-SPD");
  }

  /* 2. FFT + NAFF frequency recovery on a synthetic two-tone signal */
  {
    const int N = 2048;
    const double f1 = 1.2345, f2 = 3.789;
    double *t = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; ++i) {
      t[i] = -50.0 + 100.0 * ((double)i / (double)(N - 1));
      y[i] = 5.0 * cos(GM_TWO_PI * f1 * t[i] + 0.3) +
             2.0 * sin(GM_TWO_PI * f2 * t[i] - 0.7);
    }
    GmFreqBasis fb;
    check(gm_freq_basis_init(&fb, 16, 0.05, 8.0, 0.02, 0.001) == 0,
          "gm_freq_basis_init");
    check(gm_add_residual_naff_freqs(&fb, N, t, y, 2, 0u, 2048) == 0,
          "gm_add_residual_naff_freqs succeeds");
    check(fb.count == 2, "NAFF finds 2 tones");
    if (fb.count == 2) {
      double e1 = fmin(fabs(fb.list[0].freq_cy_yr - f1),
                       fabs(fb.list[1].freq_cy_yr - f1));
      double e2 = fmin(fabs(fb.list[0].freq_cy_yr - f2),
                       fabs(fb.list[1].freq_cy_yr - f2));
      check(e1 < 1e-4 && e2 < 1e-4, "NAFF refines frequencies to < 1e-4 cy/yr");
    }
    gm_freq_basis_free(&fb);
    free(t);
    free(y);
  }

  /* 3. Cartesian -> equinoctial -> OuterPoisHdr -> te_open_memory round-trip */
  {
    /* Inclined, eccentric ICRF state around SSB */
    double pos[3] = {1.2 * GM_AU_KM, 0.4 * GM_AU_KM, 0.15 * GM_AU_KM};
    double vel[3] = {-8.5, 24.0, 3.2};
    double a_au, lam_rad, k, h, q, p;
    check(gm_state_to_equinoctial(pos, vel, GM_MU_SSB, &a_au, &lam_rad, &k, &h,
                                  &q, &p) == 0,
          "gm_state_to_equinoctial valid state");

    /* Pack constant equinoctial elements into a 0-freq OuterPoisHdr and decode via te441 */
    unsigned char buf[sizeof(OuterPoisHdr) + 6 * sizeof(double)];
    memset(buf, 0, sizeof(buf));
    OuterPoisHdr hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.magic, "JUPTPOIS", 8);
    hdr.version = 1u;
    hdr.poly_deg = 0u;
    hdr.n_freqs = 0u;
    hdr.n_cols = 1u;
    hdr.t_start = 2451545.0;
    hdr.t_end = 2451546.0;
    hdr.t_mid = 2451545.5;
    hdr.t_half_yr = 1.0;
    double elems[6] = {a_au, lam_rad * GM_RAD_TO_DEG, k, h, q, p};
    memcpy(buf, &hdr, sizeof(hdr));
    memcpy(buf + sizeof(hdr), elems, sizeof(elems));

    TeEph eph = {0};
    double out_pos[3] = {0};
    check(te_open_memory(buf, sizeof(buf), TE_LOAD_MEMORY, &eph) == 0,
          "open equinoctial round-trip via te_open_memory");
    check(te_eval_body(&eph, TE_BODY_JUPITER, 2451545.5, out_pos, NULL) == 0,
          "eval equinoctial round-trip");
    double err_km = sqrt((out_pos[0] - pos[0]) * (out_pos[0] - pos[0]) +
                         (out_pos[1] - pos[1]) * (out_pos[1] - pos[1]) +
                         (out_pos[2] - pos[2]) * (out_pos[2] - pos[2]));
    check(err_km < 1e-6, "Cartesian -> equinoctial -> te441 round-trip < 1 mm");
    te_close(&eph);
  }

  /* 4. Error-path guards for gen_math and gen_mkdir */
  {
    double zero[3] = {0.0, 0.0, 0.0};
    double pos[3] = {GM_AU_KM, 0.0, 0.0};
    double a, lam, k, h, q, p;
    check(gm_state_to_equinoctial(zero, pos, GM_MU_SSB, &a, &lam, &k, &h, &q,
                                  &p) < 0,
          "gm_state_to_equinoctial rejects zero radius");
    check(gm_state_to_equinoctial(pos, zero, GM_MU_SSB, &a, &lam, &k, &h, &q,
                                  &p) < 0,
          "gm_state_to_equinoctial rejects zero angular momentum");

    double re[6] = {0}, im[6] = {0};
    check(gm_fft_radix2(6, re, im) < 0, "gm_fft_radix2 rejects non-power-of-2");
    check(gm_fft_radix2(0, re, im) < 0, "gm_fft_radix2 rejects n=0");

    GmFreqBasis fb;
    check(gm_freq_basis_init(&fb, 8, 0.05, 8.0, 0.02, 0.001) == 0,
          "gm_freq_basis_init for NaN test");
    gm_freq_basis_add(&fb, strtod("NAN", NULL), 1u);
    check(fb.count == 0, "gm_freq_basis_add rejects NaN frequency");

    double t2[2] = {0.0, 1.0}, y2[2] = {0.0, 0.0};
    check(gm_add_residual_naff_freqs(&fb, 1, t2, y2, 1, 0u, 8) < 0,
          "gm_add_residual_naff_freqs rejects n_samples < 2");
    check(gm_add_residual_naff_freqs(&fb, 2, t2, y2, 1, 0u, 6) < 0,
          "gm_add_residual_naff_freqs rejects non-power-of-2 n_fft");

    double *ptrs[1] = {y2};
    double dummy_c[2] = {0.0, 0.0};
    check(gm_eval_freq_basis_residuals(2, t2, t2, 9, ptrs, &fb, 0, 1, dummy_c,
                                       ptrs) < 0,
          "gm_eval_freq_basis_residuals rejects n_eval > 8");
    gm_freq_basis_free(&fb);

    char huge_path[1100];
    memset(huge_path, 'a', sizeof(huge_path) - 1);
    huge_path[sizeof(huge_path) - 1] = '\0';
    check(te_ensure_parent_dirs(NULL) < 0, "te_ensure_parent_dirs rejects NULL");
    check(te_ensure_parent_dirs(huge_path) < 0,
          "te_ensure_parent_dirs rejects path >= 1024");

    /* Additional guards for Cholesky, freq-basis fit/residuals, cheb overflow, and path resolver */
    check(gm_cholesky_factor(0, NULL) < 0, "gm_cholesky_factor rejects n=0/NULL");
    int dummy_nc = 0;
    double *dummy_out = NULL;
    check(gm_fit_freq_basis_cholesky(0, t2, t2, 1, ptrs, &fb, 0, 1e-4, &dummy_nc,
                                     &dummy_out) < 0,
          "gm_fit_freq_basis_cholesky rejects n_samples <= 0");
    check(gm_eval_freq_basis_residuals(2, t2, t2, 1, ptrs, &fb, 0, 5, dummy_c,
                                       ptrs) < 0,
          "gm_eval_freq_basis_residuals rejects mismatched n_cols");
    unsigned char *ov_buf = NULL;
    size_t ov_sz = 0;
    check(te_cheb_fit_payload("MARSCHEB", 3, 0.0, 1e20, 1.0, 4u,
                              analytic_orbit_3d, NULL, &ov_buf, &ov_sz) < 0,
          "te_cheb_fit_payload rejects uint32 n_blocks overflow");
    char rp[64];
    check(te_resolve_out_path("custom.bin", "Chebyshev/mars.bin", rp, sizeof(rp)) == 0 &&
          strcmp(rp, "custom.bin") == 0,
          "te_resolve_out_path keeps explicit .bin");
    check(te_resolve_out_path("data", "Chebyshev/mars.bin", rp, sizeof(rp)) == 0 &&
          strcmp(rp, "data/Chebyshev/mars.bin") == 0,
          "te_resolve_out_path joins dir + rel_path");
    check(te_resolve_out_path("data", "Chebyshev/mars.bin", rp, 8u) < 0,
          "te_resolve_out_path rejects small buffer");
  }

  /* 5. Shared polynomial fit/eval, Delaunay Cholesky, and equinoctial pruner */
  {
    /* Chebyshev-orthogonal 1D polynomial fit + derivative */
    const int N = 128;
    double tau[128], y[128];
    for (int i = 0; i < N; ++i) {
      tau[i] = -1.0 + 2.0 * ((double)i / (double)(N - 1));
      double u = tau[i];
      y[i] = 1.5 - 2.0 * u + 0.75 * u * u - 0.25 * u * u * u;
    }
    double c[4] = {0};
    check(gm_fit_poly_1d_cheb(N, tau, y, 3, c) == 0, "gm_fit_poly_1d_cheb cubic");
    double dv = 0.0;
    double v = gm_eval_poly(c, 3, 0.5, 2.0, &dv);
    double exp_v = 1.5 - 1.0 + 0.1875 - 0.03125;
    double exp_dv = (-2.0 + 1.5 * 0.5 - 0.75 * 0.25) * 2.0;
    check(fabs(v - exp_v) < 1e-12 && fabs(dv - exp_dv) < 1e-12,
          "gm_eval_poly value & derivative match exact cubic");

    /* Delaunay basis + chunked Cholesky recovery on synthetic 3-target signal */
    const double rates[5] = {12.368, 13.255, 1.0, 13.422, 13.368};
    GmDelaunayBasis tb = {0};
    check(gm_delaunay_basis_init(&tb, 16, rates, 1.0 / 32000.0) == 0,
          "gm_delaunay_basis_init");
    gm_delaunay_basis_add(&tb, 0, 1, 0, 0, 0, 0.0, 0u);
    gm_delaunay_basis_add(&tb, 0, -1, 0, 0, 0, 0.0, 1u); /* same freq -> upgrades deg to 1 */
    check(tb.count == 1 && tb.list[0].deg == 1u,
          "gm_delaunay_basis_add deduplicates and upgrades degree");

    double t_yr[128], a0[128], a1[128], a2[128], a3[128], a4[128];
    double y0[128], y1[128], y2[128];
    for (int i = 0; i < N; ++i) {
      t_yr[i] = 10.0 * tau[i];
      a0[i] = GM_TWO_PI * rates[0] * t_yr[i];
      a1[i] = GM_TWO_PI * rates[1] * t_yr[i];
      a2[i] = GM_TWO_PI * rates[2] * t_yr[i];
      a3[i] = GM_TWO_PI * rates[3] * t_yr[i];
      a4[i] = GM_TWO_PI * rates[4] * t_yr[i];
      y0[i] = 0.2 + 0.5 * cos(a1[i]) - 0.3 * sin(a1[i]);
      y1[i] = -0.1 + 0.4 * tau[i] * cos(a1[i]);
      y2[i] = 3.0 + 0.2 * tau[i] + 0.1 * sin(a1[i]);
    }
    double *av[5] = {a0, a1, a2, a3, a4};
    double *tg[3] = {y0, y1, y2};
    int nc = 0;
    double *cf = NULL;
    check(gm_fit_delaunay_cholesky(N, 1, t_yr, tau, av, tg, &tb, 1, 1e-12, &nc,
                                   &cf) == 0 && cf != NULL,
          "gm_fit_delaunay_cholesky solves synthetic 3-target system");
    if (cf) {
      check(nc == 6 && fabs(cf[0 * nc + 0] - 0.2) < 1e-9 &&
                fabs(cf[0 * nc + 2] - 0.5) < 1e-9 &&
                fabs(cf[0 * nc + 3] - (-0.3)) < 1e-9 &&
                fabs(cf[1 * nc + 4] - 0.4) < 1e-9,
            "gm_fit_delaunay_cholesky recovers exact coefficients");
      free(cf);
    }
    gm_delaunay_basis_free(&tb);

    /* Equinoctial basis pruner keeps large term and drops tiny term */
    GmFreqBasis pfb = {0};
    check(gm_freq_basis_init(&pfb, 8, 0.01, 10.0, 0.01, 0.001) == 0,
          "gm_freq_basis_init for pruner");
    gm_freq_basis_add(&pfb, 1.0, 0u);
    gm_freq_basis_add(&pfb, 2.0, 0u);
    /* poly_deg=0 -> 1 + 2 + 2 = 5 cols, 6 targets */
    double pcoeffs[6 * 5];
    memset(pcoeffs, 0, sizeof(pcoeffs));
    pcoeffs[0 * 5 + 1] = 1e-3; /* freq 0: 1e-3 AU ~ 149,598 km (keep) */
    pcoeffs[0 * 5 + 3] = 1e-9; /* freq 1: 1e-9 AU ~ 0.15 km (drop at 10 km) */
    check(gm_prune_equinoctial_basis(&pfb, 0, 5, pcoeffs, 1.0, 10.0) == 1 &&
              pfb.count == 1 && fabs(pfb.list[0].freq_cy_yr - 1.0) < 1e-12,
          "gm_prune_equinoctial_basis keeps strong freq and drops weak freq");
    check(gm_prune_equinoctial_basis(&pfb, 0, 99, pcoeffs, 1.0, 10.0) < 0,
          "gm_prune_equinoctial_basis rejects mismatched n_cols");
    gm_freq_basis_free(&pfb);
  }
}

int main(void) {
  test_cheb_builder_analytic();
  test_gen_math_in_process();
  if (fail_count > 0) {
    fprintf(stderr, "FAILED: %d check(s) failed.\n", fail_count);
    return 1;
  }
  printf("Generator in-process test suite (cheb_builder + gen_math): ALL TESTS PASSED.\n");
  return 0;
}
