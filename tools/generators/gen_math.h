/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * gen_math.h
 * ==========
 * Shared numerical, spectral (FFT/NAFF), equinoctial, and te441-backed
 * verification core for all offline Poisson ephemeris generators.
 */

#ifndef TE441_GEN_MATH_H
#define TE441_GEN_MATH_H

#include "te441.h"
#include "te441_format.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

#define GM_AU_KM         149597870.7
#define GM_SEC_PER_DAY   86400.0
#define GM_JULIAN_YEAR   365.25
#define GM_SEC_PER_JYR   (GM_JULIAN_YEAR * GM_SEC_PER_DAY)
#define GM_TWO_PI        (2.0 * M_PI)
#define GM_RAD_TO_DEG    (180.0 / M_PI)
#define GM_DEG_TO_RAD    (M_PI / 180.0)
#define GM_RAD_TO_ARCSEC 206264.806247096355
#define GM_MU_SUN        1.3271244004193938e11
#define GM_MU_SSB        (GM_MU_SUN * (1.0 + 1.3419e-3))

extern const double GM_ICRF_TO_J2000_ECLIP[3][3];

/* Convert ICRF Cartesian state (km, km/s) to J2000 mean-ecliptic equinoctial
 * elements (a [AU], lambda [rad], k, h, q, p) using gravitational parameter mu.
 * Returns 0 on success, -1 on degenerate/invalid inputs. */
int gm_state_to_equinoctial(const double pos_icrf[3], const double vel_icrf[3],
                            double mu_km3s2, double *a_au, double *lam_rad,
                            double *k_eq, double *h_eq, double *q_eq,
                            double *p_eq);

/* In-place lower-triangular Cholesky factorization A = L L^T (n x n row-major).
 * Returns 0 on success, -1 if matrix is not symmetric positive definite. */
int gm_cholesky_factor(int n, double *A);

/* Solve (L L^T) x = b given Cholesky factor L from gm_cholesky_factor(). */
void gm_cholesky_solve(int n, const double *L, const double *b, double *x);

/* In-place radix-2 Cooley-Tukey complex FFT (n must be a positive power of 2).
 * Returns 0 on success, -1 if arguments are invalid. */
int gm_fft_radix2(int n, double *re, double *im);

/* Hann-windowed Fourier projection power at frequency `freq_cy_yr` (cycles/yr). */
double gm_hann_proj_power(int n, const double *t_yr, const double *sig,
                          double freq_cy_yr);

/* Golden-section NAFF frequency refinement around `f_init` within +/- df_half. */
double gm_refine_naff_freq(int n, const double *t_yr, const double *sig,
                           double f_init, double df_half);

/* Dynamic frequency basis for equinoctial and Sun-reflex Poisson fitting */
typedef struct {
  EquinPoisFreq *list;
  int count;
  int cap;
  double f_min;
  double f_max;
  double df_sep;
  double f_slow_thresh;
} GmFreqBasis;

int gm_freq_basis_init(GmFreqBasis *fb, int cap, double f_min, double f_max,
                       double df_sep, double f_slow_thresh);
void gm_freq_basis_free(GmFreqBasis *fb);
void gm_freq_basis_add(GmFreqBasis *fb, double freq_cy_yr, uint32_t deg);

/* Extract up to `max_new` dominant residual frequencies via Hann-windowed FFT
 * + NAFF golden-section refinement and insert them into `fb`.
 * Returns 0 on success, -1 on invalid args, -3 on OOM. */
int gm_add_residual_naff_freqs(GmFreqBasis *fb, int n_samples,
                               const double *t_yr, const double *res,
                               int max_new, uint32_t deg, int n_fft);

/* Assemble and solve ridge-regularized normal equations (X^T X + alpha*I) C = X^T Y
 * for `n_targets` target series simultaneously. Caller frees `*out_coeffs_flat`. */
int gm_fit_freq_basis_cholesky(int n_samples, const double *t_yr,
                               const double *tau, int n_targets,
                               double *const *targets, const GmFreqBasis *fb,
                               int poly_deg, double ridge_alpha,
                               int *out_n_cols, double **out_coeffs_flat);

/* Evaluate residuals `out_res[k][i] = targets[k][i] - model[k][i]` for the
 * first `n_eval` targets (0 <= n_eval <= 8). Returns 0 on success, -1 on invalid args. */
int gm_eval_freq_basis_residuals(int n_samples, const double *t_yr,
                                 const double *tau, int n_eval,
                                 double *const *targets, const GmFreqBasis *fb,
                                 int poly_deg, int n_cols,
                                 const double *coeffs_flat, double **out_res);

/* Measure empirical 30-kyr mean motion (cycles/Julian yr) of `body_id` from
 * an open `TeEph` (SSB if heliocentric == 0, else relative to Sun).
 * Returns 0 on success, -1 on invalid args or evaluation failure. */
int gm_measure_mean_motion(TeEph *eph, TeBodyId body_id, int heliocentric,
                           double mu_km3s2, int n_pts, double *out_n_cy_yr);

/* Verify a written standalone `.bin` file against `ref_eph` directly through
 * `te_open()` / `te_eval_body()` across `n_epochs` off-grid epochs. */
int gm_verify_body_vs_eph(TeEph *ref_eph, const char *gen_path,
                          TeBodyId body_id, uint32_t n_epochs, double *rms_km,
                          double *max_km, double *rms_as, double *max_as,
                          double *rms_v, double *max_v, double *worst_jed);

/* Fit a degree-`deg` (1 <= deg <= 19) polynomial in Chebyshev basis T_0..T_deg(tau)
 * and convert to exact monomials in `out_c[0..deg]`. Returns 0 on success. */
int gm_fit_poly_1d_cheb(int n, const double *tau, const double *y, int deg,
                        double *out_c);

/* Evaluate a degree-`deg` monomial polynomial in `tau` and optional derivative
 * d/dt_yr (scaled by `inv_half = 1 / t_half_yr`). */
double gm_eval_poly(const double *c, int deg, double tau, double inv_half,
                    double *deriv_yr);

/* Dynamic Delaunay multi-index term basis for Moon & Libration Poisson fits */
typedef struct {
  MoonLibrTerm *list;
  int count;
  int cap;
  double arg_rate[5]; /* Linear rates (cy/yr) of D, l, l', F, W1 */
  double min_df;
} GmDelaunayBasis;

int gm_delaunay_basis_init(GmDelaunayBasis *tb, int cap,
                           const double arg_rate[5], double min_df);
void gm_delaunay_basis_free(GmDelaunayBasis *tb);
double gm_delaunay_term_freq(const GmDelaunayBasis *tb, const MoonLibrTerm *t);
void gm_delaunay_basis_add(GmDelaunayBasis *tb, int iD, int il, int ilp, int iF,
                           int iW, double extra_f, uint8_t deg);

/* Assemble and solve chunked OpenMP ridge-regularized normal equations for
 * 3 target series over a Delaunay term basis (Moon & Libration generators). */
int gm_fit_delaunay_cholesky(int n_samples, int sample_stride,
                             const double *t_yr, const double *tau,
                             double *const arg_vals[5],
                             double *const targets[3],
                             const GmDelaunayBasis *tb, int poly_deg,
                             double ridge_alpha, int *out_n_cols,
                             double **out_coeffs_flat);

/* Prune equinoctial Poisson frequencies whose combined 6-element km impact is
 * below `thresh_km`, compacting `fb->list` in place. Returns kept count or -1. */
int gm_prune_equinoctial_basis(GmFreqBasis *fb, int poly_deg, int n_cols,
                               const double *coeffs_flat, double a_ref_au,
                               double thresh_km);

#ifdef __cplusplus
}
#endif

#endif /* TE441_GEN_MATH_H */
