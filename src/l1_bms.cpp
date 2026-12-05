#include "fmri.pipeline.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace {

// Exact QUADPACK dqk15 Gauss-Kronrod 7/15 nodes and weights on [-1, 1].
static const double XGK[8] = {
  0.991455371120812639206854697526329,
  0.949107912342758524526189684047851,
  0.864864423359769072789712788640926,
  0.741531185599394439863864773280788,
  0.586087235467691130294144838258730,
  0.405845151377397166906606412076961,
  0.207784955007898467600689403773245,
  0.000000000000000000000000000000000
};

static const double WGK[8] = {
  0.022935322010529224963732008058970,
  0.063092092629978553290700663189204,
  0.104790010322250183839876322541518,
  0.140653259715525918745189590510238,
  0.169004726639267902826583426598550,
  0.190350578064785409913256402421014,
  0.204432940075298892414161999234649,
  0.209482141084727828012999174891714
};

static const double WG[4] = {
  0.129484966168869693270611432679082,
  0.279705391489276667901467771423780,
  0.381830050505118944950369775488975,
  0.417959183673469387755102040816327
};

// Evaluate all k exceedance integrands f_j(x) * prod_{m != j} F_m(x) * dx/ds
// simultaneously at a single Wilson-Hilferty point s anchored at alpha_max.
// Because Gamma(alpha_j) is stochastically dominated by Gamma(alpha_max), every
// model's non-negligible mass lies inside alpha_max's Wilson-Hilferty window,
// and R::pgamma is called only k times per node instead of k * (k - 1).
inline void xp_integrand_joint(double s, double amax, double sqrt_amax, double c0, double inv_3s,
                               const double* alpha, const double* lg_alpha, int k,
                               double* f_buf, double* F_buf, double* pref, double* out_vals) {
  const double c = c0 + s * inv_3s;
  if (c <= 1e-15) {
    for (int m = 0; m < k; ++m) out_vals[m] = 0.0;
    return;
  }
  const double c2 = c * c;
  const double x = amax * c2 * c;
  const double log_x = std::log(x);
  const double log_jac = std::log(sqrt_amax * c2);

  for (int m = 0; m < k; ++m) {
    const double am = alpha[m];
    double lp = -x - lg_alpha[m] + log_jac;
    if (am > 1.0) lp += (am - 1.0) * log_x;
    f_buf[m] = (lp > -700.0) ? std::exp(lp) : 0.0;
    F_buf[m] = R::pgamma(x, am, 1.0, 1, 0);
  }
  pref[0] = 1.0;
  for (int m = 1; m < k; ++m) {
    pref[m] = pref[m - 1] * F_buf[m - 1];
  }
  double suff = 1.0;
  for (int m = k - 1; m >= 0; --m) {
    out_vals[m] = f_buf[m] * pref[m] * suff;
    suff *= F_buf[m];
  }
}

struct GkJointInterval {
  double a, b, max_err;
  std::vector<double> val;
  std::vector<double> err;
};

void gk15_eval_joint(double a, double b, double amax, double sqrt_amax, double c0, double inv_3s,
                     const double* alpha, const double* lg_alpha, int k,
                     double* f_buf, double* F_buf, double* pref,
                     double* v_tmp1, double* v_tmp2,
                     std::vector<double>& res_k, std::vector<double>& err_v, double& max_err) {
  const double center = 0.5 * (a + b);
  const double hlgth = 0.5 * (b - a);
  res_k.assign(static_cast<size_t>(k), 0.0);
  err_v.assign(static_cast<size_t>(k), 0.0);

  xp_integrand_joint(center, amax, sqrt_amax, c0, inv_3s, alpha, lg_alpha, k, f_buf, F_buf, pref, v_tmp1);
  for (int m = 0; m < k; ++m) {
    err_v[m] = v_tmp1[m] * WG[3];   // temporarily holds Gauss 7-pt sum
    res_k[m] = v_tmp1[m] * WGK[7];  // Kronrod 15-pt sum
  }
  for (int i = 0; i < 7; ++i) {
    const double absc = hlgth * XGK[i];
    xp_integrand_joint(center - absc, amax, sqrt_amax, c0, inv_3s, alpha, lg_alpha, k, f_buf, F_buf, pref, v_tmp1);
    xp_integrand_joint(center + absc, amax, sqrt_amax, c0, inv_3s, alpha, lg_alpha, k, f_buf, F_buf, pref, v_tmp2);
    const double wk = WGK[i];
    const bool is_g = ((i & 1) == 1);
    const double wg = is_g ? WG[i >> 1] : 0.0;
    for (int m = 0; m < k; ++m) {
      const double fsum = v_tmp1[m] + v_tmp2[m];
      res_k[m] += wk * fsum;
      if (is_g) err_v[m] += wg * fsum;
    }
  }
  max_err = 0.0;
  for (int m = 0; m < k; ++m) {
    const double rk = res_k[m] * hlgth;
    const double rg = err_v[m] * hlgth;
    res_k[m] = rk;
    const double e = std::abs(rk - rg);
    err_v[m] = e;
    if (e > max_err) max_err = e;
  }
}

void dirichlet_exceedance_all(const double* alpha, int k, std::vector<double>& xp_out,
                              std::vector<GkJointInterval>& stack,
                              std::vector<double>& lg_alpha,
                              std::vector<double>& f_buf, std::vector<double>& F_buf,
                              std::vector<double>& pref, std::vector<double>& v_tmp1,
                              std::vector<double>& v_tmp2) {
  int j_max = 0;
  for (int j = 1; j < k; ++j) {
    if (alpha[j] > alpha[j_max]) j_max = j;
  }
  const double amax = alpha[j_max];
  const double sqrt_amax = std::sqrt(amax);
  const double c0 = 1.0 - 1.0 / (9.0 * amax);
  const double inv_3s = 1.0 / (3.0 * sqrt_amax);
  const double s_zero = -c0 / inv_3s;
  const double s_lo = std::max(s_zero, -7.0);
  const double s_hi = 8.0;

  // Fast dominance check: if every competitor j != j_max has negligible right tail
  // at x(s_lo), then j_max has exceedance probability 1.0.
  const double c_lo = c0 + s_lo * inv_3s;
  const double x_lo = amax * c_lo * c_lo * c_lo;
  bool dominated = true;
  if (x_lo > 0.0) {
    for (int m = 0; m < k; ++m) {
      if (m == j_max) continue;
      if (R::pgamma(x_lo, alpha[m], 1.0, 0, 0) > 1e-12) {
        dominated = false;
        break;
      }
    }
  } else {
    dominated = false;
  }
  if (dominated) {
    xp_out.assign(static_cast<size_t>(k), 0.0);
    xp_out[j_max] = 1.0;
    return;
  }

  lg_alpha.resize(static_cast<size_t>(k));
  f_buf.resize(static_cast<size_t>(k));
  F_buf.resize(static_cast<size_t>(k));
  pref.resize(static_cast<size_t>(k));
  v_tmp1.resize(static_cast<size_t>(k));
  v_tmp2.resize(static_cast<size_t>(k));
  for (int m = 0; m < k; ++m) lg_alpha[m] = R::lgammafn(alpha[m]);

  // Split once at s = 0 (the mode of the bell) so a single 2x15 GK pass already
  // converges for most voxels without iterative subdivision.
  const double tol = 1e-7;
  stack.clear();
  std::vector<double> tot_val(static_cast<size_t>(k), 0.0);
  std::vector<double> tot_err(static_cast<size_t>(k), 0.0);

  auto push_seg = [&](double sa, double sb) {
    GkJointInterval iv;
    iv.a = sa;
    iv.b = sb;
    gk15_eval_joint(sa, sb, amax, sqrt_amax, c0, inv_3s, alpha, lg_alpha.data(), k,
                    f_buf.data(), F_buf.data(), pref.data(), v_tmp1.data(), v_tmp2.data(),
                    iv.val, iv.err, iv.max_err);
    for (int m = 0; m < k; ++m) {
      tot_val[m] += iv.val[m];
      tot_err[m] += iv.err[m];
    }
    stack.push_back(std::move(iv));
  };

  if (s_lo < 0.0 && s_hi > 0.0) {
    push_seg(s_lo, 0.0);
    push_seg(0.0, s_hi);
  } else {
    push_seg(s_lo, s_hi);
  }

  for (int sub = 0; sub < 48; ++sub) {
    double worst_tot = 0.0;
    for (int m = 0; m < k; ++m) {
      if (tot_err[m] > worst_tot) worst_tot = tot_err[m];
    }
    if (worst_tot <= tol) break;
    size_t best = 0;
    for (size_t i = 1; i < stack.size(); ++i) {
      if (stack[i].max_err > stack[best].max_err) best = i;
    }
    if (stack[best].max_err <= 1e-14 || (stack[best].b - stack[best].a) <= 1e-12) break;
    GkJointInterval cur = std::move(stack[best]);
    const double mid = 0.5 * (cur.a + cur.b);
    GkJointInterval left, right;
    left.a = cur.a; left.b = mid;
    right.a = mid; right.b = cur.b;
    gk15_eval_joint(left.a, left.b, amax, sqrt_amax, c0, inv_3s, alpha, lg_alpha.data(), k,
                    f_buf.data(), F_buf.data(), pref.data(), v_tmp1.data(), v_tmp2.data(),
                    left.val, left.err, left.max_err);
    gk15_eval_joint(right.a, right.b, amax, sqrt_amax, c0, inv_3s, alpha, lg_alpha.data(), k,
                    f_buf.data(), F_buf.data(), pref.data(), v_tmp1.data(), v_tmp2.data(),
                    right.val, right.err, right.max_err);
    for (int m = 0; m < k; ++m) {
      tot_val[m] += (left.val[m] + right.val[m]) - cur.val[m];
      tot_err[m] += (left.err[m] + right.err[m]) - cur.err[m];
    }
    stack[best] = std::move(left);
    stack.push_back(std::move(right));
  }

  xp_out.resize(static_cast<size_t>(k));
  double s_sum = 0.0;
  for (int m = 0; m < k; ++m) {
    double vm = std::min(1.0, std::max(0.0, tot_val[m]));
    xp_out[m] = vm;
    s_sum += vm;
  }
  if (s_sum > 0.0) {
    const double inv_s = 1.0 / s_sum;
    for (int m = 0; m < k; ++m) xp_out[m] *= inv_s;
  }
}

struct BmsWorkspace {
  std::vector<double> lme;
  std::vector<double> w1, w2, w3, w_best;
  std::vector<double> a_cur, a1, a2, a3, cand, dig, r, r2, v;
  std::vector<GkJointInterval> gk_stack;
  std::vector<double> lg_alpha, f_buf, F_buf, pref, v_tmp1, v_tmp2;
};

struct BmsOutput {
  std::vector<double> alpha;
  std::vector<double> freq;
  std::vector<double> lower;
  std::vector<double> upper;
  std::vector<double> xp;
  std::vector<double> pxp;
  double bor;
};

// Core variational RFX-BMS with monotone SQUAREM acceleration on an n x k
// row-major finite matrix `lme_in`.
bool bms_solve_core(const double* lme_in, int n, int k, BmsWorkspace& ws,
                    BmsOutput& out, double* weights_out = nullptr) {
  const int nk = n * k;
  ws.lme.resize(static_cast<size_t>(nk));
  ws.w1.resize(static_cast<size_t>(nk));
  ws.w2.resize(static_cast<size_t>(nk));
  ws.w3.resize(static_cast<size_t>(nk));
  ws.w_best.resize(static_cast<size_t>(nk));
  ws.a_cur.assign(static_cast<size_t>(k), 1.0);
  ws.a1.resize(static_cast<size_t>(k));
  ws.a2.resize(static_cast<size_t>(k));
  ws.a3.resize(static_cast<size_t>(k));
  ws.cand.resize(static_cast<size_t>(k));
  ws.dig.resize(static_cast<size_t>(k));
  ws.r.resize(static_cast<size_t>(k));
  ws.r2.resize(static_cast<size_t>(k));
  ws.v.resize(static_cast<size_t>(k));

  double* lme = ws.lme.data();
  double null_fe = 0.0;
  const double inv_k = 1.0 / static_cast<double>(k);
  for (int i = 0; i < n; ++i) {
    const double* row_in = lme_in + static_cast<size_t>(i) * k;
    double* row_out = lme + static_cast<size_t>(i) * k;
    double rmax = row_in[0];
    for (int j = 1; j < k; ++j) {
      if (row_in[j] > rmax) rmax = row_in[j];
    }
    double sum_exp = 0.0;
    for (int j = 0; j < k; ++j) {
      double d = row_in[j] - rmax;
      row_out[j] = d;
      sum_exp += std::exp(d);
    }
    null_fe += std::log(sum_exp * inv_k);
  }

  const double lg_k = R::lgammafn(static_cast<double>(k));

  auto vb_step = [&](const std::vector<double>& a_in, std::vector<double>& a_out,
                     std::vector<double>& w_out) {
    for (int j = 0; j < k; ++j) {
      ws.dig[j] = R::digamma(a_in[j]);
      a_out[j] = 1.0;
    }
    double* wp = w_out.data();
    const double* dp = ws.dig.data();
    for (int i = 0; i < n; ++i) {
      const double* lrow = lme + static_cast<size_t>(i) * k;
      double* wrow = wp + static_cast<size_t>(i) * k;
      double rmax = lrow[0] + dp[0];
      for (int j = 1; j < k; ++j) {
        double val = lrow[j] + dp[j];
        if (val > rmax) rmax = val;
      }
      double rsum = 0.0;
      for (int j = 0; j < k; ++j) {
        double e = std::exp((lrow[j] + dp[j]) - rmax);
        wrow[j] = e;
        rsum += e;
      }
      const double inv_sum = 1.0 / rsum;
      for (int j = 0; j < k; ++j) {
        double wj = wrow[j] * inv_sum;
        wrow[j] = wj;
        a_out[j] += wj;
      }
    }
  };

  auto free_energy = [&](const std::vector<double>& a_in, const std::vector<double>& w_in) -> double {
    double total = 0.0;
    double fe = lg_k;
    for (int j = 0; j < k; ++j) {
      total += a_in[j];
      fe += R::lgammafn(a_in[j]);
    }
    fe -= R::lgammafn(total);
    const double* wp = w_in.data();
    for (int idx = 0; idx < nk; ++idx) {
      double w = wp[idx];
      if (w > 0.0) {
        fe += w * (lme[idx] - std::log(w));
      }
    }
    return fe;
  };

  bool converged = false;
  for (int iter = 0; iter < 2000; ++iter) {
    vb_step(ws.a_cur, ws.a1, ws.w1);
    double max_r = 0.0;
    double rr = 0.0;
    for (int j = 0; j < k; ++j) {
      double d = ws.a1[j] - ws.a_cur[j];
      ws.r[j] = d;
      rr += d * d;
      double ad = std::abs(d);
      if (ad > max_r) max_r = ad;
    }
    if (max_r < 1e-8) {
      ws.a_cur.swap(ws.a1);
      ws.w_best.swap(ws.w1);
      converged = true;
      break;
    }

    vb_step(ws.a1, ws.a2, ws.w2);
    double max_r2 = 0.0;
    double vv = 0.0;
    for (int j = 0; j < k; ++j) {
      double d = ws.a2[j] - ws.a1[j];
      ws.r2[j] = d;
      double vj = d - ws.r[j];
      ws.v[j] = vj;
      vv += vj * vj;
      double ad = std::abs(d);
      if (ad > max_r2) max_r2 = ad;
    }
    if (max_r2 < 1e-8) {
      ws.a_cur.swap(ws.a2);
      ws.w_best.swap(ws.w2);
      converged = true;
      break;
    }

    bool accepted = false;
    if (vv > 0.0 && rr > 0.0) {
      double step = -std::sqrt(rr / vv);
      if (step < -1.0) {
        bool valid_cand = true;
        for (int j = 0; j < k; ++j) {
          double cj = ws.a_cur[j] - 2.0 * step * ws.r[j] + step * step * ws.v[j];
          if (!std::isfinite(cj) || cj < 1.0) {
            valid_cand = false;
            break;
          }
          ws.cand[j] = cj;
        }
        if (valid_cand) {
          vb_step(ws.cand, ws.a3, ws.w3);
          if (free_energy(ws.a3, ws.w3) >= free_energy(ws.a2, ws.w2) - 1e-12) {
            ws.a_cur.swap(ws.a3);
            ws.w_best.swap(ws.w3);
            accepted = true;
          }
        }
      }
    }
    if (!accepted) {
      ws.a_cur.swap(ws.a2);
      ws.w_best.swap(ws.w2);
    }
  }
  if (!converged) return false;

  double total = 0.0;
  for (int j = 0; j < k; ++j) total += ws.a_cur[j];
  const double alt_fe = free_energy(ws.a_cur, ws.w_best);
  const double diff_fe = null_fe - alt_fe;
  const double bor = (diff_fe >= 0.0)
    ? (1.0 / (1.0 + std::exp(-diff_fe)))
    : (std::exp(diff_fe) / (1.0 + std::exp(diff_fe)));

  out.alpha.resize(static_cast<size_t>(k));
  out.freq.resize(static_cast<size_t>(k));
  out.lower.resize(static_cast<size_t>(k));
  out.upper.resize(static_cast<size_t>(k));
  out.xp.resize(static_cast<size_t>(k));
  out.pxp.resize(static_cast<size_t>(k));
  out.bor = bor;

  for (int j = 0; j < k; ++j) {
    double aj = ws.a_cur[j];
    out.alpha[j] = aj;
    out.freq[j] = aj / total;
    out.lower[j] = R::qbeta(0.025, aj, total - aj, 1, 0);
    out.upper[j] = R::qbeta(0.975, aj, total - aj, 1, 0);
  }

  if (k == 2) {
    out.xp[0] = R::pbeta(0.5, total - ws.a_cur[0], ws.a_cur[0], 1, 0);
    out.xp[1] = R::pbeta(0.5, total - ws.a_cur[1], ws.a_cur[1], 1, 0);
  } else {
    dirichlet_exceedance_all(ws.a_cur.data(), k, out.xp, ws.gk_stack,
                             ws.lg_alpha, ws.f_buf, ws.F_buf, ws.pref,
                             ws.v_tmp1, ws.v_tmp2);
  }

  for (int j = 0; j < k; ++j) {
    out.pxp[j] = (1.0 - bor) * out.xp[j] + bor * inv_k;
  }

  if (weights_out != nullptr) {
    // Convert row-major w_best (n x k) to column-major R/Armadillo matrix.
    const double* wp = ws.w_best.data();
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < k; ++j) {
        weights_out[i + j * n] = wp[static_cast<size_t>(i) * k + j];
      }
    }
  }
  return true;
}

} // namespace

// Single-outcome RFX-BMS (returns full output including participant assignments).
// [[Rcpp::export]]
Rcpp::List l1_bms_single_cpp(const arma::mat& log_evidence) {
  const int n = static_cast<int>(log_evidence.n_rows);
  const int k = static_cast<int>(log_evidence.n_cols);
  if (n < 1 || k < 2) Rcpp::stop("log_evidence must have at least 1 row and 2 columns.");
  if (!log_evidence.is_finite()) Rcpp::stop("All participants need finite evidence for every model.");

  std::vector<double> row_major(static_cast<size_t>(n) * k);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < k; ++j) {
      row_major[static_cast<size_t>(i) * k + j] = log_evidence(i, j);
    }
  }

  BmsWorkspace ws;
  BmsOutput out;
  arma::mat weights(n, k);
  if (!bms_solve_core(row_major.data(), n, k, ws, out, weights.memptr())) {
    Rcpp::stop("Population model frequencies failed to converge.");
  }

  return Rcpp::List::create(
    Rcpp::Named("alpha") = Rcpp::NumericVector(out.alpha.begin(), out.alpha.end()),
    Rcpp::Named("frequency") = Rcpp::NumericVector(out.freq.begin(), out.freq.end()),
    Rcpp::Named("lower") = Rcpp::NumericVector(out.lower.begin(), out.lower.end()),
    Rcpp::Named("upper") = Rcpp::NumericVector(out.upper.begin(), out.upper.end()),
    Rcpp::Named("exceedance") = Rcpp::NumericVector(out.xp.begin(), out.xp.end()),
    Rcpp::Named("protected_exceedance") = Rcpp::NumericVector(out.pxp.begin(), out.pxp.end()),
    Rcpp::Named("bor") = out.bor,
    Rcpp::Named("assignment") = weights
  );
}

// Whole-brain voxelwise RFX-BMS on an n_sub x k x n_voxels evidence cube.
// Automatically filters to finite participant rows per voxel (partial coverage).
// [[Rcpp::export]]
Rcpp::List l1_bms_voxelwise_cpp(const arma::cube& ev_cube) {
  const int n_sub = static_cast<int>(ev_cube.n_rows);
  const int k = static_cast<int>(ev_cube.n_cols);
  const int n_vox = static_cast<int>(ev_cube.n_slices);
  if (n_sub < 1 || k < 2) Rcpp::stop("Evidence cube must have at least 1 participant and 2 models.");

  arma::cube values(n_vox, k, 5, arma::fill::value(NA_REAL));
  arma::vec bor(n_vox, arma::fill::value(NA_REAL));

  BmsWorkspace ws;
  BmsOutput out;
  std::vector<double> row_major(static_cast<size_t>(n_sub) * k);

  for (int v = 0; v < n_vox; ++v) {
    if ((v & 2047) == 0) Rcpp::checkUserInterrupt();
    const double* slice_ptr = ev_cube.slice_memptr(static_cast<arma::uword>(v));
    int n_ok = 0;
    for (int i = 0; i < n_sub; ++i) {
      bool row_ok = true;
      for (int m = 0; m < k; ++m) {
        double val = slice_ptr[i + m * n_sub];
        if (!std::isfinite(val)) {
          row_ok = false;
          break;
        }
        row_major[static_cast<size_t>(n_ok) * k + m] = val;
      }
      if (row_ok) ++n_ok;
    }
    if (n_ok < 1) continue;
    if (!bms_solve_core(row_major.data(), n_ok, k, ws, out, nullptr)) {
      Rcpp::stop("Population model frequencies failed to converge at voxel %d.", v + 1);
    }
    for (int m = 0; m < k; ++m) {
      values(v, m, 0) = out.freq[m];
      values(v, m, 1) = out.lower[m];
      values(v, m, 2) = out.upper[m];
      values(v, m, 3) = out.xp[m];
      values(v, m, 4) = out.pxp[m];
    }
    bor(v) = out.bor;
  }

  return Rcpp::List::create(
    Rcpp::Named("values") = values,
    Rcpp::Named("bor") = bor
  );
}
