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
  if (n <= 0 || !A)
    return -1;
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
  if (n <= 0 || !L || !b || !x)
    return;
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
  if (n_samples <= 0 || n_targets <= 0 || poly_deg < 0 ||
      !isfinite(ridge_alpha) || ridge_alpha < 0.0 || !t_yr || !tau ||
      !targets || !fb || !out_n_cols || !out_coeffs_flat)
    return -1;
  if (fb->count < 0 || (fb->count > 0 && !fb->list))
    return -1;
  for (int e = 0; e < n_targets; ++e) {
    if (!targets[e])
      return -1;
  }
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
  if (fb->count < 0 || (fb->count > 0 && !fb->list))
    return -1;
  int expected_cols = poly_deg + 1;
  for (int f = 0; f < fb->count; ++f)
    expected_cols += 2 * ((int)fb->list[f].deg + 1);
  if (n_cols != expected_cols)
    return -1;
  for (int e = 0; e < n_eval; ++e) {
    if (!targets[e] || !out_res[e])
      return -1;
  }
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

int gm_fit_poly_1d_cheb(int n, const double *tau, const double *y, int deg,
                        double *out_c) {
  int m = deg + 1;
  if (n < 2 || deg < 1 || m > 20 || !tau || !y || !out_c)
    return -1;
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, y0 = 0.0, y1 = 0.0;
  for (int i = 0; i < n; ++i) {
    double u = tau[i], v = y[i];
    s0 += 1.0;
    s1 += u;
    s2 += u * u;
    y0 += v;
    y1 += u * v;
  }
  double det = s0 * s2 - s1 * s1;
  if (fabs(det) < 1e-18 || !isfinite(det))
    return -1;
  double c0 = (y0 * s2 - y1 * s1) / det;
  double c1 = (s0 * y1 - s1 * y0) / det;

  double ATA[20 * 20] = {0};
  double ATb[20] = {0};
  double c_cheb[20] = {0};
  for (int i = 0; i < n; ++i) {
    double u = tau[i];
    double r = y[i] - (c0 + c1 * u);
    double T[20];
    T[0] = 1.0;
    if (m > 1)
      T[1] = u;
    for (int p = 2; p < m; ++p)
      T[p] = 2.0 * u * T[p - 1] - T[p - 2];
    for (int a = 0; a < m; ++a) {
      ATb[a] += T[a] * r;
      for (int b = 0; b <= a; ++b)
        ATA[a * m + b] += T[a] * T[b];
    }
  }
  if (gm_cholesky_factor(m, ATA) != 0)
    return -1;
  gm_cholesky_solve(m, ATA, ATb, c_cheb);

  /* Convert Chebyshev basis T_p(u) -> monomial basis u^k */
  double T_prev[20] = {0}, T_curr[20] = {0}, T_next[20] = {0};
  for (int k = 0; k < m; ++k)
    out_c[k] = 0.0;
  T_prev[0] = 1.0;
  out_c[0] += c_cheb[0];
  if (m > 1) {
    T_curr[1] = 1.0;
    out_c[1] += c_cheb[1];
  }
  for (int p = 2; p < m; ++p) {
    for (int k = 0; k < m; ++k)
      T_next[k] = -T_prev[k];
    for (int k = 1; k < m; ++k)
      T_next[k] += 2.0 * T_curr[k - 1];
    for (int k = 0; k < m; ++k) {
      out_c[k] += c_cheb[p] * T_next[k];
      T_prev[k] = T_curr[k];
      T_curr[k] = T_next[k];
    }
  }
  out_c[0] += c0;
  out_c[1] += c1;
  return 0;
}

double gm_eval_poly(const double *c, int deg, double tau, double inv_half,
                    double *deriv_yr) {
  double val = 0.0, dv = 0.0;
  double tp = 1.0, tp_prev = 0.0;
  for (int p = 0; p <= deg; ++p) {
    val += c[p] * tp;
    if (deriv_yr && p > 0)
      dv += c[p] * (double)p * tp_prev * inv_half;
    tp_prev = tp;
    tp *= tau;
  }
  if (deriv_yr)
    *deriv_yr = dv;
  return val;
}

int gm_delaunay_basis_init(GmDelaunayBasis *tb, int cap,
                           const double arg_rate[5], double min_df) {
  if (!tb || cap <= 0 || !arg_rate || !(min_df >= 0.0) || !isfinite(min_df))
    return -1;
  memset(tb, 0, sizeof(*tb));
  tb->list = (MoonLibrTerm *)calloc((size_t)cap, sizeof(MoonLibrTerm));
  if (!tb->list)
    return -3;
  tb->cap = cap;
  memcpy(tb->arg_rate, arg_rate, 5u * sizeof(double));
  tb->min_df = min_df;
  return 0;
}

void gm_delaunay_basis_free(GmDelaunayBasis *tb) {
  if (tb) {
    free(tb->list);
    memset(tb, 0, sizeof(*tb));
  }
}

double gm_delaunay_term_freq(const GmDelaunayBasis *tb, const MoonLibrTerm *t) {
  return (double)t->iD * tb->arg_rate[0] + (double)t->il * tb->arg_rate[1] +
         (double)t->ilp * tb->arg_rate[2] + (double)t->iF * tb->arg_rate[3] +
         (double)t->iW * tb->arg_rate[4] + t->extra_freq_cy_yr;
}

void gm_delaunay_basis_add(GmDelaunayBasis *tb, int iD, int il, int ilp, int iF,
                           int iW, double extra_f, uint8_t deg) {
  if (!tb || !tb->list || !isfinite(extra_f))
    return;
  int sign = 0;
  if (iD != 0)
    sign = (iD > 0) ? 1 : -1;
  else if (il != 0)
    sign = (il > 0) ? 1 : -1;
  else if (ilp != 0)
    sign = (ilp > 0) ? 1 : -1;
  else if (iF != 0)
    sign = (iF > 0) ? 1 : -1;
  else if (iW != 0)
    sign = (iW > 0) ? 1 : -1;
  else if (fabs(extra_f) > 1e-12)
    sign = (extra_f > 0.0) ? 1 : -1;
  else
    return;

  iD *= sign;
  il *= sign;
  ilp *= sign;
  iF *= sign;
  iW *= sign;
  extra_f *= (double)sign;

  MoonLibrTerm cand;
  cand.iD = (int8_t)iD;
  cand.il = (int8_t)il;
  cand.ilp = (int8_t)ilp;
  cand.iF = (int8_t)iF;
  cand.iW = (int8_t)iW;
  cand.deg = deg;
  cand.reserved = 0u;
  cand.extra_freq_cy_yr = extra_f;

  double f_c = fabs(gm_delaunay_term_freq(tb, &cand));
  if (f_c < 1.0 / 12000.0)
    return;

  for (int i = 0; i < tb->count; ++i) {
    double fi = fabs(gm_delaunay_term_freq(tb, &tb->list[i]));
    if (fabs(f_c - fi) < tb->min_df) {
      if (tb->list[i].iD == cand.iD && tb->list[i].il == cand.il &&
          tb->list[i].ilp == cand.ilp && tb->list[i].iF == cand.iF &&
          tb->list[i].iW == cand.iW &&
          fabs(tb->list[i].extra_freq_cy_yr - cand.extra_freq_cy_yr) < 1e-10) {
        if (deg > tb->list[i].deg)
          tb->list[i].deg = deg;
      }
      return;
    }
  }
  if (tb->count >= tb->cap)
    return;
  tb->list[tb->count++] = cand;
}

int gm_fit_delaunay_cholesky(int n_samples, int sample_stride,
                             const double *t_yr, const double *tau,
                             double *const arg_vals[5],
                             double *const targets[3],
                             const GmDelaunayBasis *tb, int poly_deg,
                             double ridge_alpha, int *out_n_cols,
                             double **out_coeffs_flat) {
  if (n_samples <= 0 || sample_stride <= 0 || poly_deg < 0 ||
      !isfinite(ridge_alpha) || ridge_alpha < 0.0 || !t_yr || !tau ||
      !arg_vals || !targets || !tb || !out_n_cols || !out_coeffs_flat)
    return -1;
  if (tb->count < 0 || (tb->count > 0 && !tb->list))
    return -1;
  for (int a = 0; a < 5; ++a) {
    if (!arg_vals[a])
      return -1;
  }
  for (int e = 0; e < 3; ++e) {
    if (!targets[e])
      return -1;
  }

  int n_cols = poly_deg + 1;
  for (int i = 0; i < tb->count; ++i)
    n_cols += 2 * ((int)tb->list[i].deg + 1);

  int n_use = (n_samples + sample_stride - 1) / sample_stride;
  int *t_col_start = (int *)malloc((size_t)(tb->count + 1) * sizeof(int));
  double *ATA =
      (double *)calloc((size_t)n_cols * (size_t)n_cols, sizeof(double));
  double *ATb = (double *)calloc(3u * (size_t)n_cols, sizeof(double));
  double *coeffs_flat = (double *)calloc(3u * (size_t)n_cols, sizeof(double));
  const int CHUNK = 4096;
  double *col_blk =
      (double *)malloc((size_t)n_cols * (size_t)CHUNK * sizeof(double));
  double *y_blk = (double *)malloc(3u * (size_t)CHUNK * sizeof(double));
  double *t_blk = (double *)malloc((size_t)CHUNK * sizeof(double));
  double *u_blk = (double *)malloc((size_t)CHUNK * sizeof(double));
  double *a_blk = (double *)malloc(5u * (size_t)CHUNK * sizeof(double));
  if (!t_col_start || !ATA || !ATb || !coeffs_flat || !col_blk || !y_blk ||
      !t_blk || !u_blk || !a_blk) {
    free(t_col_start);
    free(ATA);
    free(ATb);
    free(coeffs_flat);
    free(col_blk);
    free(y_blk);
    free(t_blk);
    free(u_blk);
    free(a_blk);
    return -3;
  }

  int cur = poly_deg + 1;
  for (int f = 0; f < tb->count; ++f) {
    t_col_start[f] = cur;
    cur += 2 * ((int)tb->list[f].deg + 1);
  }

  for (int off = 0; off < n_use; off += CHUNK) {
    int m_blk = n_use - off;
    if (m_blk > CHUNK)
      m_blk = CHUNK;

    for (int k = 0; k < m_blk; ++k) {
      int idx = (off + k) * sample_stride;
      t_blk[k] = t_yr[idx];
      u_blk[k] = tau[idx];
      for (int a = 0; a < 5; ++a)
        a_blk[(size_t)a * CHUNK + k] = arg_vals[a][idx];
      for (int e = 0; e < 3; ++e)
        y_blk[(size_t)e * CHUNK + k] = targets[e][idx];
    }

    for (int p = 0; p <= poly_deg; ++p) {
      double *dst = &col_blk[(size_t)p * CHUNK];
      if (p == 0) {
        for (int k = 0; k < m_blk; ++k)
          dst[k] = 1.0;
      } else {
        const double *prev = &col_blk[(size_t)(p - 1) * CHUNK];
        for (int k = 0; k < m_blk; ++k)
          dst[k] = prev[k] * u_blk[k];
      }
    }

    int f_idx;
#pragma omp parallel for schedule(static)
    for (f_idx = 0; f_idx < tb->count; ++f_idx) {
      const MoonLibrTerm *trm = &tb->list[f_idx];
      double iD = (double)trm->iD, il = (double)trm->il, ilp = (double)trm->ilp;
      double iF = (double)trm->iF, iW = (double)trm->iW;
      double w_ex = GM_TWO_PI * trm->extra_freq_cy_yr;
      int base_c = t_col_start[f_idx];
      uint8_t deg = trm->deg;

      double *c0 = &col_blk[(size_t)base_c * CHUNK];
      double *s0 = &col_blk[(size_t)(base_c + 1) * CHUNK];
      const double *aD = &a_blk[0 * CHUNK];
      const double *al = &a_blk[1 * CHUNK];
      const double *alp = &a_blk[2 * CHUNK];
      const double *aF = &a_blk[3 * CHUNK];
      const double *aW = &a_blk[4 * CHUNK];

      for (int k = 0; k < m_blk; ++k) {
        double ang = iD * aD[k] + il * al[k] + ilp * alp[k] + iF * aF[k] +
                     iW * aW[k] + w_ex * t_blk[k];
        c0[k] = cos(ang);
        s0[k] = sin(ang);
      }
      for (uint8_t m = 1; m <= deg; ++m) {
        const double *pc =
            &col_blk[(size_t)(base_c + 2 * (int)(m - 1)) * CHUNK];
        const double *ps =
            &col_blk[(size_t)(base_c + 2 * (int)(m - 1) + 1) * CHUNK];
        double *nc = &col_blk[(size_t)(base_c + 2 * (int)m) * CHUNK];
        double *ns = &col_blk[(size_t)(base_c + 2 * (int)m + 1) * CHUNK];
        for (int k = 0; k < m_blk; ++k) {
          nc[k] = pc[k] * u_blk[k];
          ns[k] = ps[k] * u_blk[k];
        }
      }
    }

    int r_idx;
#pragma omp parallel for schedule(dynamic, 16)
    for (r_idx = 0; r_idx < n_cols; ++r_idx) {
      const double *vr = &col_blk[(size_t)r_idx * CHUNK];
      for (int e = 0; e < 3; ++e) {
        const double *ye = &y_blk[(size_t)e * CHUNK];
        double s = 0.0;
        for (int k = 0; k < m_blk; ++k)
          s += vr[k] * ye[k];
        ATb[(size_t)e * (size_t)n_cols + (size_t)r_idx] += s;
      }
      double *ar = &ATA[(size_t)r_idx * (size_t)n_cols];
      int c = 0;
      for (; c + 3 <= r_idx; c += 4) {
        const double *v0 = &col_blk[(size_t)(c + 0) * CHUNK];
        const double *v1 = &col_blk[(size_t)(c + 1) * CHUNK];
        const double *v2 = &col_blk[(size_t)(c + 2) * CHUNK];
        const double *v3 = &col_blk[(size_t)(c + 3) * CHUNK];
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
        for (int k = 0; k < m_blk; ++k) {
          double rv = vr[k];
          s0 += rv * v0[k];
          s1 += rv * v1[k];
          s2 += rv * v2[k];
          s3 += rv * v3[k];
        }
        ar[c + 0] += s0;
        ar[c + 1] += s1;
        ar[c + 2] += s2;
        ar[c + 3] += s3;
      }
      for (; c <= r_idx; ++c) {
        const double *vc = &col_blk[(size_t)c * CHUNK];
        double s = 0.0;
        for (int k = 0; k < m_blk; ++k)
          s += vr[k] * vc[k];
        ar[c] += s;
      }
    }
  }

  free(t_col_start);
  free(col_blk);
  free(y_blk);
  free(t_blk);
  free(u_blk);
  free(a_blk);

  for (int r = poly_deg + 1; r < n_cols; ++r)
    ATA[(size_t)r * (size_t)n_cols + (size_t)r] += ridge_alpha;

  int rc = gm_cholesky_factor(n_cols, ATA);
  if (rc == 0) {
    for (int e = 0; e < 3; ++e) {
      gm_cholesky_solve(n_cols, ATA, &ATb[(size_t)e * (size_t)n_cols],
                        &coeffs_flat[(size_t)e * (size_t)n_cols]);
    }
  }
  free(ATA);
  free(ATb);
  if (rc != 0) {
    free(coeffs_flat);
    return -1;
  }
  *out_n_cols = n_cols;
  *out_coeffs_flat = coeffs_flat;
  return 0;
}

int gm_prune_equinoctial_basis(GmFreqBasis *fb, int poly_deg, int n_cols,
                               const double *coeffs_flat, double a_ref_au,
                               double thresh_km) {
  if (!fb || poly_deg < 0 || !coeffs_flat || !(a_ref_au > 0.0) ||
      !isfinite(a_ref_au) || !(thresh_km >= 0.0) || !isfinite(thresh_km))
    return -1;
  if (fb->count < 0 || (fb->count > 0 && !fb->list))
    return -1;
  int expected_cols = poly_deg + 1;
  for (int f = 0; f < fb->count; ++f)
    expected_cols += 2 * ((int)fb->list[f].deg + 1);
  if (n_cols != expected_cols)
    return -1;

  double a_ref_km = a_ref_au * GM_AU_KM;
  int kept = 0;
  int col = poly_deg + 1;
  for (int f = 0; f < fb->count; ++f) {
    uint32_t deg = fb->list[f].deg;
    int best_deg = -1;
    for (uint32_t m = 0; m <= deg; ++m) {
      double c_a = hypot(coeffs_flat[(size_t)0 * (size_t)n_cols + (size_t)col],
                         coeffs_flat[(size_t)0 * (size_t)n_cols + (size_t)col + 1]) *
                   GM_AU_KM;
      double c_lam =
          hypot(coeffs_flat[(size_t)1 * (size_t)n_cols + (size_t)col],
                coeffs_flat[(size_t)1 * (size_t)n_cols + (size_t)col + 1]) *
          GM_DEG_TO_RAD * a_ref_km;
      double c_k = hypot(coeffs_flat[(size_t)2 * (size_t)n_cols + (size_t)col],
                         coeffs_flat[(size_t)2 * (size_t)n_cols + (size_t)col + 1]) *
                   a_ref_km;
      double c_h = hypot(coeffs_flat[(size_t)3 * (size_t)n_cols + (size_t)col],
                         coeffs_flat[(size_t)3 * (size_t)n_cols + (size_t)col + 1]) *
                   a_ref_km;
      double c_q = hypot(coeffs_flat[(size_t)4 * (size_t)n_cols + (size_t)col],
                         coeffs_flat[(size_t)4 * (size_t)n_cols + (size_t)col + 1]) *
                   2.0 * a_ref_km;
      double c_p = hypot(coeffs_flat[(size_t)5 * (size_t)n_cols + (size_t)col],
                         coeffs_flat[(size_t)5 * (size_t)n_cols + (size_t)col + 1]) *
                   2.0 * a_ref_km;
      double imp = sqrt(c_a * c_a + c_lam * c_lam + c_k * c_k + c_h * c_h +
                        c_q * c_q + c_p * c_p);
      if (imp >= thresh_km)
        best_deg = (int)m;
      col += 2;
    }
    if (best_deg >= 0) {
      fb->list[kept] = fb->list[f];
      fb->list[kept].deg = (uint32_t)best_deg;
      kept++;
    }
  }
  fb->count = kept;
  return kept;
}
