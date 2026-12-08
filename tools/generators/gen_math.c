/*
 * SPDX-License-Identifier: MIT
 *
 * MIT License
 *
 * Copyright (c) 2026 Todd Carnes
 */

/*
 * gen_math.c
 * ==========
 * Shared numerical linear algebra (Cholesky/ridge), spectral analysis
 * (radix-2 FFT, Hann/NAFF), equinoctial coordinate transforms, and te441-backed
 * verification used across all Poisson generators.
 */

#include "gen_math.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

const double GM_ICRF_TO_J2000_ECLIP[3][3] = {
    {9.9999999999999423e-01, -7.0782797441991980e-08, 8.0561489389971497e-08},
    {3.2896444238031943e-08, 9.1748212991456968e-01, 3.9777699944494449e-01},
    {-1.0206949565339592e-07, -3.9777699944493955e-01, 9.1748212991456679e-01}};

int gm_state_to_equinoctial(const double pos_icrf[3], const double vel_icrf[3],
                            double mu_km3s2, double *a_au, double *lam_rad,
                            double *k_eq, double *h_eq, double *q_eq,
                            double *p_eq) {
  if (!pos_icrf || !vel_icrf || !a_au || !lam_rad || !k_eq || !h_eq || !q_eq ||
      !p_eq || !(mu_km3s2 > 0.0) || !isfinite(mu_km3s2))
    return -1;

  double r[3], v[3];
  for (int i = 0; i < 3; ++i) {
    r[i] = GM_ICRF_TO_J2000_ECLIP[i][0] * pos_icrf[0] +
           GM_ICRF_TO_J2000_ECLIP[i][1] * pos_icrf[1] +
           GM_ICRF_TO_J2000_ECLIP[i][2] * pos_icrf[2];
    v[i] = GM_ICRF_TO_J2000_ECLIP[i][0] * vel_icrf[0] +
           GM_ICRF_TO_J2000_ECLIP[i][1] * vel_icrf[1] +
           GM_ICRF_TO_J2000_ECLIP[i][2] * vel_icrf[2];
  }

  double r_mag = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
  if (!(r_mag > 0.0) || !isfinite(r_mag))
    return -1;
  double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
  double h_vec[3] = {r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2],
                     r[0] * v[1] - r[1] * v[0]};
  double h_mag =
      sqrt(h_vec[0] * h_vec[0] + h_vec[1] * h_vec[1] + h_vec[2] * h_vec[2]);
  if (!(h_mag > 0.0) || !isfinite(h_mag))
    return -1;
  double w_hat[3] = {h_vec[0] / h_mag, h_vec[1] / h_mag, h_vec[2] / h_mag};

  double denom = 1.0 + w_hat[2];
  if (fabs(denom) < 1e-15)
    return -1;
  double q = -w_hat[1] / denom;
  double p = w_hat[0] / denom;

  double inv_s2 = 1.0 / (1.0 + q * q + p * p);
  double f_vec[3] = {(1.0 + q * q - p * p) * inv_s2, (2.0 * q * p) * inv_s2,
                     (-2.0 * p) * inv_s2};
  double g_vec[3] = {(2.0 * q * p) * inv_s2, (1.0 - q * q + p * p) * inv_s2,
                     (2.0 * q) * inv_s2};

  double vxh[3] = {v[1] * h_vec[2] - v[2] * h_vec[1],
                   v[2] * h_vec[0] - v[0] * h_vec[2],
                   v[0] * h_vec[1] - v[1] * h_vec[0]};
  double e_vec[3] = {vxh[0] / mu_km3s2 - r[0] / r_mag,
                     vxh[1] / mu_km3s2 - r[1] / r_mag,
                     vxh[2] / mu_km3s2 - r[2] / r_mag};
  double k = e_vec[0] * f_vec[0] + e_vec[1] * f_vec[1] + e_vec[2] * f_vec[2];
  double h = e_vec[0] * g_vec[0] + e_vec[1] * g_vec[1] + e_vec[2] * g_vec[2];

  double vis_viva = v2 - 2.0 * mu_km3s2 / r_mag;
  if (!(vis_viva < 0.0) || !isfinite(vis_viva))
    return -1;
  double a_km = -mu_km3s2 / vis_viva;
  double X1 = r[0] * f_vec[0] + r[1] * f_vec[1] + r[2] * f_vec[2];
  double Y1 = r[0] * g_vec[0] + r[1] * g_vec[1] + r[2] * g_vec[2];

  double s_e = sqrt(fmax(1.0 - k * k - h * h, 1e-15));
  double b = 1.0 / (1.0 + s_e);
  double cosF = k + ((1.0 - k * k * b) * X1 - h * k * b * Y1) / (a_km * s_e);
  double sinF = h + ((1.0 - h * h * b) * Y1 - h * k * b * X1) / (a_km * s_e);
  double F = atan2(sinF, cosF);
  double lam = F - k * sinF + h * cosF;

  *a_au = a_km / GM_AU_KM;
  *lam_rad = lam;
  *k_eq = k;
  *h_eq = h;
  *q_eq = q;
  *p_eq = p;
  return 0;
}

int gm_cholesky_factor(int n, double *A) {
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      double sum = A[(size_t)i * (size_t)n + (size_t)j];
      const double *ri = &A[(size_t)i * (size_t)n];
      const double *rj = &A[(size_t)j * (size_t)n];
      for (int k = 0; k < j; ++k)
        sum -= ri[k] * rj[k];
      if (i == j) {
        if (sum <= 0.0 || !isfinite(sum))
          return -1;
        A[(size_t)i * (size_t)n + (size_t)i] = sqrt(sum);
      } else {
        A[(size_t)i * (size_t)n + (size_t)j] =
            sum / A[(size_t)j * (size_t)n + (size_t)j];
      }
    }
  }
  return 0;
}

void gm_cholesky_solve(int n, const double *L, const double *b, double *x) {
  for (int i = 0; i < n; ++i) {
    double sum = b[i];
    const double *ri = &L[(size_t)i * (size_t)n];
    for (int k = 0; k < i; ++k)
      sum -= ri[k] * x[k];
    x[i] = sum / ri[i];
  }
  for (int i = n - 1; i >= 0; --i) {
    double sum = x[i];
    for (int k = i + 1; k < n; ++k)
      sum -= L[(size_t)k * (size_t)n + (size_t)i] * x[k];
    x[i] = sum / L[(size_t)i * (size_t)n + (size_t)i];
  }
}

int gm_fft_radix2(int n, double *re, double *im) {
  if (n <= 0 || (n & (n - 1)) != 0 || !re || !im)
    return -1;
  int j = 0;
  for (int i = 1; i < n; ++i) {
    int bit = n >> 1;
    while (j & bit) {
      j ^= bit;
      bit >>= 1;
    }
    j ^= bit;
    if (i < j) {
      double tr = re[i];
      re[i] = re[j];
      re[j] = tr;
      double ti = im[i];
      im[i] = im[j];
      im[j] = ti;
    }
  }
  for (int len = 2; len <= n; len <<= 1) {
    double ang = -GM_TWO_PI / (double)len;
    double wlen_r = cos(ang), wlen_i = sin(ang);
    for (int i = 0; i < n; i += len) {
      double wr = 1.0, wi = 0.0;
      for (int k = 0; k < len / 2; ++k) {
        int u = i + k, v = i + k + len / 2;
        double vr = re[v] * wr - im[v] * wi;
        double vi = re[v] * wi + im[v] * wr;
        re[v] = re[u] - vr;
        im[v] = im[u] - vi;
        re[u] += vr;
        im[u] += vi;
        double nw = wr * wlen_r - wi * wlen_i;
        wi = wr * wlen_i + wi * wlen_r;
        wr = nw;
      }
    }
  }
  return 0;
}

double gm_hann_proj_power(int n, const double *t_yr, const double *sig,
                          double freq_cy_yr) {
  double w = GM_TWO_PI * freq_cy_yr;
  double sr = 0.0, si = 0.0;
  double inv_nm1 = (n > 1) ? (GM_TWO_PI / (double)(n - 1)) : 0.0;
  for (int i = 0; i < n; ++i) {
    double hw = 0.5 * (1.0 - cos((double)i * inv_nm1));
    double ang = w * t_yr[i];
    sr += hw * sig[i] * cos(ang);
    si += hw * sig[i] * sin(ang);
  }
  return sr * sr + si * si;
}

double gm_refine_naff_freq(int n, const double *t_yr, const double *sig,
                           double f_init, double df_half) {
  const double gr = 0.6180339887498948482;
  double a = f_init - df_half, b = f_init + df_half;
  double c = b - gr * (b - a), d = a + gr * (b - a);
  double fc = gm_hann_proj_power(n, t_yr, sig, c);
  double fd = gm_hann_proj_power(n, t_yr, sig, d);
  for (int it = 0; it < 22; ++it) {
    if (fc > fd) {
      b = d;
      d = c;
      fd = fc;
      c = b - gr * (b - a);
      fc = gm_hann_proj_power(n, t_yr, sig, c);
    } else {
      a = c;
      c = d;
      fc = fd;
      d = a + gr * (b - a);
      fd = gm_hann_proj_power(n, t_yr, sig, d);
    }
  }
  return 0.5 * (a + b);
}

int gm_freq_basis_init(GmFreqBasis *fb, int cap, double f_min, double f_max,
                       double df_sep, double f_slow_thresh) {
  memset(fb, 0, sizeof(*fb));
  fb->list = (EquinPoisFreq *)calloc((size_t)cap, sizeof(EquinPoisFreq));
  if (!fb->list)
    return -3;
  fb->cap = cap;
  fb->f_min = f_min;
  fb->f_max = f_max;
  fb->df_sep = df_sep;
  fb->f_slow_thresh = f_slow_thresh;
  return 0;
}

void gm_freq_basis_free(GmFreqBasis *fb) {
  if (fb) {
    free(fb->list);
    memset(fb, 0, sizeof(*fb));
  }
}

void gm_freq_basis_add(GmFreqBasis *fb, double freq_cy_yr, uint32_t deg) {
  if (!fb || !isfinite(freq_cy_yr))
    return;
  double f = fabs(freq_cy_yr);
  if (f < fb->f_min || f > fb->f_max)
    return;
  if (deg >= 99u)
    deg = (f < fb->f_slow_thresh) ? 0u : 1u;
  for (int i = 0; i < fb->count; ++i) {
    if (fabs(fb->list[i].freq_cy_yr - f) < fb->df_sep) {
      if (deg > fb->list[i].deg)
        fb->list[i].deg = deg;
      return;
    }
  }
  if (fb->count >= fb->cap)
    return;
  fb->list[fb->count].freq_cy_yr = f;
  fb->list[fb->count].deg = deg;
  fb->list[fb->count].reserved = 0u;
  fb->count++;
}

typedef struct {
  int bin;
  double power;
} GmPeak;

static int cmp_gm_peak_desc(const void *a, const void *b) {
  double pa = ((const GmPeak *)a)->power;
  double pb = ((const GmPeak *)b)->power;
  return (pa < pb) ? 1 : ((pa > pb) ? -1 : 0);
}

int gm_add_residual_naff_freqs(GmFreqBasis *fb, int n_samples,
                               const double *t_yr, const double *res,
                               int max_new, uint32_t deg, int n_fft) {
  if (!fb || !t_yr || !res || n_samples < 2 || max_new <= 0 || n_fft < 4 ||
      (n_fft & (n_fft - 1)) != 0 || !(t_yr[n_samples - 1] > t_yr[0]))
    return -1;

  double *re = (double *)calloc((size_t)n_fft, sizeof(double));
  double *im = (double *)calloc((size_t)n_fft, sizeof(double));
  if (!re || !im) {
    free(re);
    free(im);
    return -3;
  }

  double dt = (t_yr[n_samples - 1] - t_yr[0]) / (double)(n_fft - 1);
  for (int i = 0; i < n_fft; ++i) {
    double pos =
        ((double)i / (double)(n_fft - 1)) * (double)(n_samples - 1);
    int idx = (int)pos;
    if (idx >= n_samples - 1)
      idx = n_samples - 2;
    double frac = pos - (double)idx;
    double val = res[idx] * (1.0 - frac) + res[idx + 1] * frac;
    double hw = 0.5 * (1.0 - cos(GM_TWO_PI * (double)i / (double)(n_fft - 1)));
    re[i] = val * hw;
  }
  if (gm_fft_radix2(n_fft, re, im) != 0) {
    free(re);
    free(im);
    return -1;
  }

  int half = n_fft / 2;
  double df = 1.0 / ((double)n_fft * dt);
  GmPeak *peaks = (GmPeak *)malloc((size_t)half * sizeof(GmPeak));
  if (!peaks) {
    free(re);
    free(im);
    return -3;
  }

  int np = 0;
  for (int k = 2; k < half - 2; ++k) {
    double p0 = re[k] * re[k] + im[k] * im[k];
    double pl = re[k - 1] * re[k - 1] + im[k - 1] * im[k - 1];
    double pr = re[k + 1] * re[k + 1] + im[k + 1] * im[k + 1];
    if (p0 >= pl && p0 >= pr && p0 > 0.0) {
      peaks[np].bin = k;
      peaks[np].power = p0;
      np++;
    }
  }
  qsort(peaks, (size_t)np, sizeof(GmPeak), cmp_gm_peak_desc);

  /* Subsample signal for fast golden-section NAFF refinement */
  int stride = (n_samples > 16000) ? (n_samples / 16000) : 1;
  int n_sub = (n_samples + stride - 1) / stride;
  double *ts = (double *)malloc((size_t)n_sub * sizeof(double));
  double *rs = (double *)malloc((size_t)n_sub * sizeof(double));
  if (!ts || !rs) {
    free(ts);
    free(rs);
    free(peaks);
    free(re);
    free(im);
    return -3;
  }
  int k = 0;
  for (int i = 0; i < n_samples; i += stride) {
    ts[k] = t_yr[i];
    rs[k] = res[i];
    k++;
  }
  int added = 0;
  for (int i = 0; i < np && added < max_new; ++i) {
    double f_est = (double)peaks[i].bin * df;
    if (f_est < fb->f_min || f_est > fb->f_max)
      continue;
    int before = fb->count;
    double f_ref = gm_refine_naff_freq(k, ts, rs, f_est, df);
    gm_freq_basis_add(fb, f_ref, deg);
    if (fb->count > before)
      added++;
  }
  free(ts);
  free(rs);
  free(peaks);
  free(re);
  free(im);
  return 0;
}

int gm_fit_freq_basis_cholesky(int n_samples, const double *t_yr,
                               const double *tau, int n_targets,
                               double *const *targets, const GmFreqBasis *fb,
                               int poly_deg, double ridge_alpha,
                               int *out_n_cols, double **out_coeffs_flat) {
  int n_cols = poly_deg + 1;
  for (int f = 0; f < fb->count; ++f)
    n_cols += 2 * ((int)fb->list[f].deg + 1);

  double *A = (double *)malloc((size_t)n_samples * (size_t)n_cols * sizeof(double));
  if (!A)
    return -3;

  int i;
#pragma omp parallel for schedule(static)
  for (i = 0; i < n_samples; ++i) {
    double *row = &A[(size_t)i * (size_t)n_cols];
    double tp = 1.0;
    for (int p = 0; p <= poly_deg; ++p) {
      row[p] = tp;
      tp *= tau[i];
    }
    int col = poly_deg + 1;
    for (int f = 0; f < fb->count; ++f) {
      double ang = GM_TWO_PI * fb->list[f].freq_cy_yr * t_yr[i];
      double c = cos(ang), s = sin(ang), mp = 1.0;
      for (uint32_t d = 0; d <= fb->list[f].deg; ++d) {
        row[col++] = mp * c;
        row[col++] = mp * s;
        mp *= tau[i];
      }
    }
  }

  double *ATA = (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
  double **ATb = (double **)calloc((size_t)n_targets, sizeof(double *));
  if (!ATA || !ATb) {
    free(A);
    free(ATA);
    free(ATb);
    return -3;
  }
  for (int e = 0; e < n_targets; ++e) {
    ATb[e] = (double *)calloc((size_t)n_cols, sizeof(double));
    if (!ATb[e]) {
      for (int k = 0; k < e; ++k) free(ATb[k]);
      free(ATb);
      free(ATA);
      free(A);
      return -3;
    }
  }

  /* Accumulate lower triangle of A^T A and A^T b */
  int r;
#pragma omp parallel for schedule(dynamic, 8)
  for (r = 0; r < n_cols; ++r) {
    for (int c = 0; c <= r; ++c) {
      double sum = 0.0;
      for (int s = 0; s < n_samples; ++s)
        sum += A[(size_t)s * (size_t)n_cols + (size_t)r] *
               A[(size_t)s * (size_t)n_cols + (size_t)c];
      ATA[(size_t)r * (size_t)n_cols + (size_t)c] = sum;
    }
    for (int e = 0; e < n_targets; ++e) {
      double sum = 0.0;
      const double *y = targets[e];
      for (int s = 0; s < n_samples; ++s)
        sum += A[(size_t)s * (size_t)n_cols + (size_t)r] * y[s];
      ATb[e][r] = sum;
    }
  }
  free(A);

  for (int c = poly_deg + 1; c < n_cols; ++c)
    ATA[(size_t)c * (size_t)n_cols + (size_t)c] += ridge_alpha;

  double *coeffs_flat =
      (double *)malloc((size_t)n_targets * (size_t)n_cols * sizeof(double));
  int rc = -3;
  if (coeffs_flat) {
    rc = gm_cholesky_factor(n_cols, ATA);
    if (rc == 0) {
      for (int e = 0; e < n_targets; ++e)
        gm_cholesky_solve(n_cols, ATA, ATb[e],
                          &coeffs_flat[(size_t)e * (size_t)n_cols]);
    }
  }

  free(ATA);
  for (int e = 0; e < n_targets; ++e)
    free(ATb[e]);
  free(ATb);

  if (rc != 0) {
    free(coeffs_flat);
    return -1;
  }
  *out_n_cols = n_cols;
  *out_coeffs_flat = coeffs_flat;
  return 0;
}

int gm_eval_freq_basis_residuals(int n_samples, const double *t_yr,
                                 const double *tau, int n_eval,
                                 double *const *targets, const GmFreqBasis *fb,
                                 int poly_deg, int n_cols,
                                 const double *coeffs_flat, double **out_res) {
  if (n_samples < 0 || n_eval < 0 || n_eval > 8 || poly_deg < 0 ||
      n_cols <= poly_deg || !t_yr || !tau || !targets || !fb || !coeffs_flat ||
      !out_res)
    return -1;
  int i;
#pragma omp parallel for schedule(static)
  for (i = 0; i < n_samples; ++i) {
    double fv[8] = {0};
    double tp = 1.0;
    for (int p = 0; p <= poly_deg; ++p) {
      for (int e = 0; e < n_eval; ++e)
        fv[e] += coeffs_flat[(size_t)e * (size_t)n_cols + (size_t)p] * tp;
      tp *= tau[i];
    }
    int ci = poly_deg + 1;
    for (int f = 0; f < fb->count; ++f) {
      double ang = GM_TWO_PI * fb->list[f].freq_cy_yr * t_yr[i];
      double ca = cos(ang), sa = sin(ang), mp = 1.0;
      for (uint32_t d = 0; d <= fb->list[f].deg; ++d) {
        double tc = mp * ca, ts = mp * sa;
        for (int e = 0; e < n_eval; ++e) {
          const double *row =
              &coeffs_flat[(size_t)e * (size_t)n_cols + (size_t)ci];
          fv[e] += row[0] * tc + row[1] * ts;
        }
        ci += 2;
        mp *= tau[i];
      }
    }
    for (int e = 0; e < n_eval; ++e)
      out_res[e][i] = targets[e][i] - fv[e];
  }
  return 0;
}

int gm_measure_mean_motion(TeEph *eph, TeBodyId body_id, int heliocentric,
                           double mu_km3s2, int n_pts, double *out_n_cy_yr) {
  if (!eph || !eph->impl || !out_n_cy_yr || n_pts < 2 ||
      !(eph->info.t_end > eph->info.t_start))
    return -1;
  double t_start = eph->info.t_start;
  double t_end = eph->info.t_end;
  double prev_lam = 0.0, unwrap = 0.0, first_lam = 0.0, last_lam = 0.0;
  for (int i = 0; i < n_pts; ++i) {
    double jed = t_start + ((double)i / (double)(n_pts - 1)) * (t_end - t_start);
    double pos[3], vel[3];
    int rc = heliocentric
                 ? te_eval_relative(eph, body_id, TE_BODY_SUN, jed, pos, vel)
                 : te_eval_body(eph, body_id, jed, pos, vel);
    if (rc != TE_OK)
      return -1;
    double a, lam, k, h, q, p;
    if (gm_state_to_equinoctial(pos, vel, mu_km3s2, &a, &lam, &k, &h, &q, &p) !=
        0)
      return -1;
    if (i == 0) {
      first_lam = lam;
    } else {
      double dl = lam - prev_lam;
      if (dl > M_PI) unwrap -= GM_TWO_PI;
      else if (dl < -M_PI) unwrap += GM_TWO_PI;
    }
    prev_lam = lam;
    last_lam = lam + unwrap;
  }
  double span_yr = (t_end - t_start) / GM_JULIAN_YEAR;
  *out_n_cy_yr = (last_lam - first_lam) / (GM_TWO_PI * span_yr);
  return 0;
}

int gm_verify_body_vs_eph(TeEph *ref_eph, const char *gen_path,
                          TeBodyId body_id, uint32_t n_epochs, double *rms_km,
                          double *max_km, double *rms_as, double *max_as,
                          double *rms_v, double *max_v, double *worst_jed) {
  if (!ref_eph || !ref_eph->impl || !gen_path || n_epochs == 0u ||
      !(ref_eph->info.t_end > ref_eph->info.t_start))
    return -1;
  TeEph gen = {0};
  if (te_open(gen_path, TE_LOAD_MEMORY, &gen) != 0)
    return -1;

  double t_start = ref_eph->info.t_start;
  double t_end = ref_eph->info.t_end;
  double span = t_end - t_start;
  double sum_p2 = 0.0, mx_p = 0.0, sum_a2 = 0.0, mx_a = 0.0;
  double sum_v2 = 0.0, mx_v = 0.0, wj = t_start;

  for (uint32_t i = 0; i < n_epochs; ++i) {
    double jed =
        (i == 0u)
            ? t_start
            : ((i == n_epochs - 1u)
                   ? t_end
                   : t_start + (((double)i + 0.3719) / (double)n_epochs) * span);
    double rp[3], rv[3], gp[3], gv[3];
    if (te_eval_body(ref_eph, body_id, jed, rp, rv) != 0 ||
        te_eval_body(&gen, body_id, jed, gp, gv) != 0) {
      te_close(&gen);
      return -1;
    }
    double dp2 = 0.0, dv2 = 0.0;
    for (int a = 0; a < 3; ++a) {
      double dp = gp[a] - rp[a], dv = gv[a] - rv[a];
      dp2 += dp * dp;
      dv2 += dv * dv;
    }
    double dp = sqrt(dp2), dv = sqrt(dv2);
    sum_p2 += dp2;
    if (dp > mx_p) { mx_p = dp; wj = jed; }
    sum_v2 += dv2;
    if (dv > mx_v) mx_v = dv;

    double cx = rp[1] * gp[2] - rp[2] * gp[1];
    double cy = rp[2] * gp[0] - rp[0] * gp[2];
    double cz = rp[0] * gp[1] - rp[1] * gp[0];
    double dot = rp[0] * gp[0] + rp[1] * gp[1] + rp[2] * gp[2];
    double ang = atan2(sqrt(cx * cx + cy * cy + cz * cz), dot) * GM_RAD_TO_ARCSEC;
    sum_a2 += ang * ang;
    if (ang > mx_a) mx_a = ang;
  }

  te_close(&gen);
  if (rms_km) *rms_km = sqrt(sum_p2 / (double)n_epochs);
  if (max_km) *max_km = mx_p;
  if (rms_as) *rms_as = sqrt(sum_a2 / (double)n_epochs);
  if (max_as) *max_as = mx_a;
  if (rms_v) *rms_v = sqrt(sum_v2 / (double)n_epochs);
  if (max_v) *max_v = mx_v;
  if (worst_jed) *worst_jed = wj;
  return 0;
}
