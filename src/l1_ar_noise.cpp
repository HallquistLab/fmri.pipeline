#include "fmri.pipeline.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace {

// LAPACK QR-iteration ("std") SVD with symmetric-eigendecomposition fallback
// to avoid divide-and-conquer LAPACK heap issues on tightly clustered singular values.
bool l1_safe_svd_econ(arma::mat& U, arma::vec& s, arma::mat& V, const arma::mat& X,
                      const char* mode = "both") {
  if (!X.is_finite()) return false;
  const arma::uword nr = X.n_rows, nc = X.n_cols;
  const char m_ch = (mode != nullptr) ? mode[0] : 'b';
  if (nr == 0 || nc == 0) {
    s.reset();
    if (m_ch == 'l' || m_ch == 'b') U.zeros(nr, 0);
    if (m_ch == 'r' || m_ch == 'b') V.zeros(nc, 0);
    return true;
  }
  if (arma::svd_econ(U, s, V, X, mode, "std")) return true;
  if (nr >= nc) {
    arma::vec eigval;
    arma::mat eigvec;
    arma::mat G = X.t() * X;
    G = 0.5 * (G + G.t());
    if (!arma::eig_sym(eigval, eigvec, G, "std") || eigval.n_elem != nc) return false;
    eigvec = arma::fliplr(eigvec);
    s = arma::sqrt(arma::clamp(arma::flipud(eigval), 0.0, arma::datum::inf));
    if (m_ch == 'r' || m_ch == 'b') V = eigvec;
    if (m_ch == 'l' || m_ch == 'b') {
      U.zeros(nr, nc);
      const double smax = s.n_elem > 0 ? std::max(s(0), 1e-16) : 1.0;
      arma::uword k_p = arma::accu(s > 1e-12 * smax);
      if (k_p > 0) {
        arma::mat U_raw = X * eigvec.cols(0, k_p - 1);
        U_raw.each_row() /= s.subvec(0, k_p - 1).t();
        arma::mat Gu = U_raw.t() * U_raw;
        Gu = 0.5 * (Gu + Gu.t());
        arma::vec ev_u;
        arma::mat evec_u;
        if (arma::eig_sym(ev_u, evec_u, Gu, "std") && ev_u.n_elem == k_p) {
          arma::mat V_sc = evec_u;
          V_sc.each_row() %= (1.0 / arma::sqrt(arma::clamp(ev_u, 1e-14, arma::datum::inf))).t();
          U.cols(0, k_p - 1) = U_raw * (V_sc * evec_u.t());
        } else {
          U.cols(0, k_p - 1) = U_raw;
        }
      }
    }
    return true;
  } else {
    arma::vec eigval;
    arma::mat eigvec;
    arma::mat G = X * X.t();
    G = 0.5 * (G + G.t());
    if (!arma::eig_sym(eigval, eigvec, G, "std") || eigval.n_elem != nr) return false;
    eigvec = arma::fliplr(eigvec);
    s = arma::sqrt(arma::clamp(arma::flipud(eigval), 0.0, arma::datum::inf));
    if (m_ch == 'l' || m_ch == 'b') U = eigvec;
    if (m_ch == 'r' || m_ch == 'b') {
      V.zeros(nc, nr);
      const double smax = s.n_elem > 0 ? std::max(s(0), 1e-16) : 1.0;
      arma::uword k_p = arma::accu(s > 1e-12 * smax);
      if (k_p > 0) {
        arma::mat V_raw = X.t() * eigvec.cols(0, k_p - 1);
        V_raw.each_row() /= s.subvec(0, k_p - 1).t();
        arma::mat Gv = V_raw.t() * V_raw;
        Gv = 0.5 * (Gv + Gv.t());
        arma::vec ev_v;
        arma::mat evec_v;
        if (arma::eig_sym(ev_v, evec_v, Gv, "std") && ev_v.n_elem == k_p) {
          arma::mat V_sc = evec_v;
          V_sc.each_row() %= (1.0 / arma::sqrt(arma::clamp(ev_v, 1e-14, arma::datum::inf))).t();
          V.cols(0, k_p - 1) = V_raw * (V_sc * evec_v.t());
        } else {
          V.cols(0, k_p - 1) = V_raw;
        }
      }
    }
    return true;
  }
}

bool l1_safe_svd_full(arma::mat& U, arma::vec& s, arma::mat& V, const arma::mat& X) {
  if (!X.is_finite()) return false;
  if (arma::svd(U, s, V, X, "std")) return true;
  if (X.n_rows == X.n_cols) return l1_safe_svd_econ(U, s, V, X, "both");
  return false;
}

arma::mat l1_design_basis(const arma::mat& x, double tol) {
  if (x.n_cols == 0) return arma::mat(x.n_rows, 0);
  arma::mat scaled = x;
  for (arma::uword j = 0; j < scaled.n_cols; ++j) {
    double norm = arma::norm(scaled.col(j));
    if (norm > 0) scaled.col(j) /= norm;
  }
  if (scaled.n_rows > 2 * scaled.n_cols && scaled.n_cols >= 4) {
    arma::mat q_qr, r_qr, u_r, v_r;
    arma::vec s;
    if (arma::qr_econ(q_qr, r_qr, scaled) && l1_safe_svd_full(u_r, s, v_r, r_qr)) {
      if (s.n_elem == 0 || s(0) == 0) return arma::mat(x.n_rows, 0);
      arma::uword rank = arma::accu(s > tol * s(0));
      return rank ? (q_qr * u_r.cols(0, rank - 1)) : arma::mat(x.n_rows, 0);
    }
  }
  arma::mat u, v;
  arma::vec s;
  if (!l1_safe_svd_econ(u, s, v, scaled, "left")) Rcpp::stop("Noise design SVD failed");
  if (s.n_elem == 0 || s(0) == 0) return arma::mat(x.n_rows, 0);
  arma::uword rank = arma::accu(s > tol * s(0));
  return rank ? u.cols(0, rank - 1) : arma::mat(x.n_rows, 0);
}

arma::uvec l1_obs_rows(const Rcpp::IntegerVector& rows) {
  if (rows.size() < 1) return arma::uvec();
  arma::uvec out(rows.size());
  for (int i = 0; i < rows.size(); ++i) {
    if (rows[i] == NA_INTEGER || rows[i] < 1 || (i > 0 && rows[i] <= rows[i - 1]))
      Rcpp::stop("Observation times must be positive and strictly increasing");
    out(i) = static_cast<arma::uword>(rows[i] - 1);
  }
  return out;
}

// Exact gapped-clock AR(1) bidiagonal whitening coefficients.
void l1_whiten_coefs(const arma::uvec& rows, double rho, arma::vec& d, arma::vec& s,
                     bool unit_marginal = false) {
  arma::uword m = rows.n_elem;
  d.ones(m);
  s.zeros(m);
  if (rho == 0 || m == 0) return;
  double s0 = unit_marginal ? 1.0 : std::sqrt(std::max(1.0 - rho * rho, 1e-8));
  d(0) = s0;
  for (arma::uword i = 1; i < m; ++i) {
    double a = std::pow(rho, static_cast<double>(rows(i) - rows(i - 1)));
    double mult = s0 / std::sqrt(std::max(1.0 - a * a, 1e-12));
    d(i) = mult;
    s(i) = -a * mult;
  }
}

void l1_whiten_inplace(arma::mat& x, const arma::vec& d, const arma::vec& s, double rho) {
  if (rho == 0 || x.n_cols == 0 || x.n_rows == 0) return;
  const arma::uword m = x.n_rows;
  const double* dp = d.memptr();
  const double* sp = s.memptr();
  for (arma::uword j = 0; j < x.n_cols; ++j) {
    if ((j & 2047) == 0) Rcpp::checkUserInterrupt();
    double* col = x.colptr(j);
    for (arma::uword i = m - 1; i >= 1; --i) {
      col[i] = dp[i] * col[i] + sp[i] * col[i - 1];
    }
    col[0] *= dp[0];
  }
}

// Unified AR(1) / cascaded AR(p) Cholesky whitener on observed acquisition indices `keep`.
// Adapted from MEDuSA's ArWhitener: O(m * p) on contiguous and motion-scrubbed grids.
struct L1ArWhitener {
  struct BoundaryRow {
    arma::uword b0 = 0;
    arma::vec w_unit;
  };

  bool is_ar_p = false;
  bool use_dense_fallback = false;
  bool unit_marginal = false;
  double rho = 0.0;
  double sig_u = 1.0;
  double tail_scale = 1.0;
  arma::vec d_ar, s_ar, phi;
  std::vector<int> bnd_idx;
  std::vector<BoundaryRow> bnd_rows;
  arma::mat l_sub;

  void init(const arma::uvec& keep, double rho_in,
            const Rcpp::Nullable<Rcpp::NumericVector>& ar_phi,
            const Rcpp::Nullable<Rcpp::NumericVector>& ar_acf,
            double sig_u2,
            bool unit_marginal_in = false) {
    rho = rho_in;
    is_ar_p = false;
    use_dense_fallback = false;
    unit_marginal = unit_marginal_in;
    tail_scale = 1.0;
    bnd_idx.clear();
    bnd_rows.clear();
    if (ar_phi.isNotNull()) {
      phi = Rcpp::as<arma::vec>(ar_phi.get());
      if (phi.n_elem > 0) is_ar_p = true;
    }
    if (!is_ar_p) {
      l1_whiten_coefs(keep, rho, d_ar, s_ar, unit_marginal);
      return;
    }
    if (ar_acf.isNull()) Rcpp::stop("ar_acf is required when ar_phi is supplied");
    arma::vec acf = Rcpp::as<arma::vec>(ar_acf.get());
    if (!phi.is_finite() || !acf.is_finite() || acf.n_elem < 1 || !std::isfinite(sig_u2) || sig_u2 <= 0)
      Rcpp::stop("Invalid AR(p) whitening parameters");
    sig_u = std::sqrt(std::max(1e-12, sig_u2));
    tail_scale = unit_marginal ? (1.0 / sig_u) : 1.0;
    const arma::uword m = keep.n_elem, p = phi.n_elem;
    if (m == 0) return;

    bnd_idx.assign(m, -1);
    bool markov_ok = true;
    for (arma::uword i = 0; i < m; ++i) {
      if (i >= p && (keep(i) - keep(i - p)) == p) {
        continue;
      }
      arma::uword b0 = 0;
      if (p > 0 && i >= p) {
        for (int j = static_cast<int>(i) - 1; j >= static_cast<int>(p) - 1; --j) {
          arma::uword uj = static_cast<arma::uword>(j);
          if ((keep(uj) - keep(uj - p + 1)) == (p - 1)) {
            b0 = uj - p + 1;
            break;
          }
        }
      }
      arma::uword s = i - b0 + 1;
      BoundaryRow br;
      br.b0 = b0;
      if (s == 1) {
        if (acf(0) <= 0.0) {
          markov_ok = false;
          break;
        }
        br.w_unit = arma::vec({1.0 / std::sqrt(acf(0))});
      } else {
        arma::mat g_loc(s, s);
        for (arma::uword a = 0; a < s; ++a) {
          g_loc(a, a) = acf(0);
          for (arma::uword b = a + 1; b < s; ++b) {
            arma::uword lag = keep(b0 + b) - keep(b0 + a);
            double v = (lag < acf.n_elem) ? acf(lag) : 0.0;
            g_loc(a, b) = v;
            g_loc(b, a) = v;
          }
        }
        arma::mat l_loc;
        if (!arma::chol(l_loc, g_loc, "lower")) {
          markov_ok = false;
          break;
        }
        arma::vec e_last(s, arma::fill::zeros);
        e_last(s - 1) = 1.0;
        if (!arma::solve(br.w_unit, arma::trimatu(l_loc.t()), e_last, arma::solve_opts::no_approx) ||
            !br.w_unit.is_finite() || br.w_unit(s - 1) <= 0.0) {
          markov_ok = false;
          break;
        }
      }
      bnd_idx[i] = static_cast<int>(bnd_rows.size());
      bnd_rows.push_back(std::move(br));
    }
    if (markov_ok) return;

    use_dense_fallback = true;
    arma::mat sigma_sub(m, m);
    for (arma::uword a = 0; a < m; ++a) {
      sigma_sub(a, a) = acf(0);
      for (arma::uword b = a + 1; b < m; ++b) {
        arma::uword lag = keep(b) - keep(a);
        double v = (lag < acf.n_elem) ? acf(lag) : 0.0;
        sigma_sub(a, b) = v;
        sigma_sub(b, a) = v;
      }
    }
    if (!arma::chol(l_sub, sigma_sub, "lower")) {
      sigma_sub.diag() += 1e-6;
      if (!arma::chol(l_sub, sigma_sub, "lower"))
        Rcpp::stop("AR(p) subset covariance Cholesky failed");
    }
  }

  void apply(arma::mat& x) const {
    if (x.n_cols == 0 || x.n_rows == 0) return;
    if (!is_ar_p) {
      if (x.n_rows == 1) {
        if (rho != 0) x.row(0) *= d_ar(0);
      } else {
        l1_whiten_inplace(x, d_ar, s_ar, rho);
      }
      return;
    }
    const double head_scale = unit_marginal ? 1.0 : sig_u;
    if (use_dense_fallback) {
      x = head_scale * arma::solve(arma::trimatl(l_sub), x,
                                   arma::solve_opts::fast + arma::solve_opts::no_approx);
      return;
    }
    const arma::uword m = x.n_rows, p = phi.n_elem;
    const double* pp = phi.memptr();
    const double sc = tail_scale;
    for (arma::uword j = 0; j < x.n_cols; ++j) {
      if ((j & 2047) == 0) Rcpp::checkUserInterrupt();
      double* col = x.colptr(j);
      for (arma::uword ii = m; ii-- > 0; ) {
        int bi = bnd_idx[ii];
        if (bi < 0) {
          double acc = col[ii];
          for (arma::uword k = 0; k < p; ++k) {
            acc -= pp[k] * col[ii - 1 - k];
          }
          col[ii] = acc * sc;
        } else {
          const BoundaryRow& br = bnd_rows[static_cast<size_t>(bi)];
          const double* wp = br.w_unit.memptr();
          const arma::uword s = br.w_unit.n_elem;
          const arma::uword b0 = br.b0;
          double acc = 0.0;
          for (arma::uword a = 0; a < s; ++a) {
            acc += wp[a] * col[b0 + a];
          }
          col[ii] = acc * head_scale;
        }
      }
    }
  }
};

} // namespace

// Batched exact REML AR(1) profile on observed rows (already subset to `obs_times`).
// Adapted from MEDuSA's `hrf_noise_profile_cpp`.
// [[Rcpp::export]]
arma::mat l1_ar_noise_profile_cpp(const arma::mat& y_obs, const arma::mat& mean_design,
    const Rcpp::IntegerVector& obs_times, const arma::vec& rho_grid,
    int batch_size = 2048, double rank_tol = 1e-8) {
  arma::uvec keep = l1_obs_rows(obs_times);
  const arma::uword m = keep.n_elem;
  if (m < 3 || y_obs.n_rows != m || mean_design.n_rows != m || batch_size < 1) {
    Rcpp::stop("Invalid dimensions in l1_ar_noise_profile_cpp");
  }
  if (!mean_design.is_finite()) Rcpp::stop("Noise design must be finite on usable rows");
  arma::mat basis = l1_design_basis(mean_design, rank_tol);
  int df = static_cast<int>(m) - static_cast<int>(basis.n_cols);
  arma::mat profile(rho_grid.n_elem, y_obs.n_cols, arma::fill::value(NA_REAL));
  if (df < 10 || y_obs.n_cols == 0) return profile;

  struct RhoFactor {
    double rho;
    arma::vec d_ar, s_ar;
    arma::mat q;
    double log_term;
  };
  std::vector<RhoFactor> factors(rho_grid.n_elem);
  for (arma::uword k = 0; k < rho_grid.n_elem; ++k) {
    Rcpp::checkUserInterrupt();
    double rho = rho_grid(k);
    if (!std::isfinite(rho) || std::abs(rho) >= 1.0) Rcpp::stop("Invalid AR(1) rho grid");
    RhoFactor& f = factors[k];
    f.rho = rho;
    l1_whiten_coefs(keep, rho, f.d_ar, f.s_ar, false);
    arma::mat wx = basis, v;
    l1_whiten_inplace(wx, f.d_ar, f.s_ar, rho);
    arma::vec s;
    if (!l1_safe_svd_econ(f.q, s, v, wx, "left")) Rcpp::stop("Noise design SVD failed");
    double logdet_design = 2.0 * arma::sum(arma::log(s));
    double logdet_w = 0.5 * std::log1p(-rho * rho);
    for (arma::uword i = 1; i < m; ++i) {
      double a = std::pow(rho, static_cast<double>(keep(i) - keep(i - 1)));
      logdet_w += 0.5 * (std::log1p(-rho * rho) - std::log1p(-a * a));
    }
    f.log_term = logdet_design - 2.0 * logdet_w;
  }
  basis.reset();

  arma::mat y;
  for (arma::uword start = 0; start < y_obs.n_cols; start += static_cast<arma::uword>(batch_size)) {
    Rcpp::checkUserInterrupt();
    arma::uword end = std::min(y_obs.n_cols - 1, start + static_cast<arma::uword>(batch_size) - 1);
    arma::mat y_base = y_obs.cols(start, end);
    arma::uvec valid(y_base.n_cols, arma::fill::ones);
    for (arma::uword j = 0; j < y_base.n_cols; ++j) {
      if (!y_base.col(j).is_finite()) {
        valid(j) = 0;
        y_base.col(j).zeros();
        continue;
      }
      y_base.col(j) -= arma::mean(y_base.col(j));
      double norm = arma::norm(y_base.col(j));
      if (norm <= 0.0) valid(j) = 0;
      else y_base.col(j) /= norm;
    }
    for (arma::uword k = 0; k < rho_grid.n_elem; ++k) {
      const RhoFactor& f = factors[k];
      y = y_base;
      l1_whiten_inplace(y, f.d_ar, f.s_ar, f.rho);
      arma::rowvec total = arma::sum(arma::square(y), 0), rss = total;
      if (f.q.n_cols) {
        arma::mat coef = f.q.t() * y;
        rss -= arma::sum(arma::square(coef), 0);
        for (arma::uword j = 0; j < y.n_cols; ++j) {
          if (valid(j) && rss(j) < 1e-4 * total(j)) {
            arma::vec residual = y.col(j) - f.q * coef.col(j);
            rss(j) = arma::dot(residual, residual);
          }
        }
      }
      for (arma::uword j = 0; j < y.n_cols; ++j) {
        if (valid(j) && rss(j) > rank_tol * rank_tol) {
          profile(k, start + j) = df * std::log(rss(j) / df) + f.log_term;
        }
      }
    }
  }
  return profile;
}

// Apply exact AR(1) or cascaded AR(p) Cholesky whitening to a matrix (or list of
// matrices) already restricted to observed acquisition indices `obs_times`.
// [[Rcpp::export]]
SEXP l1_ar_whiten_apply_cpp(SEXP target, const Rcpp::IntegerVector& obs_times,
    double rho = 0.0,
    Rcpp::Nullable<Rcpp::NumericVector> ar_phi = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> ar_acf = R_NilValue,
    double sig_u2 = 1.0,
    bool unit_marginal = true) {
  if (!std::isfinite(rho) || std::abs(rho) >= 1.0)
    Rcpp::stop("Invalid AR(1) coefficient in l1_ar_whiten_apply_cpp");
  arma::uvec keep = l1_obs_rows(obs_times);
  const arma::uword m = keep.n_elem;
  L1ArWhitener whitener;
  if (m >= 1) {
    whitener.init(keep, rho, ar_phi, ar_acf, sig_u2, unit_marginal);
  }
  if (Rf_isNewList(target)) {
    Rcpp::List in_list(target);
    int n_el = in_list.size();
    Rcpp::List out_list(n_el);
    out_list.attr("names") = in_list.attr("names");
    for (int idx = 0; idx < n_el; ++idx) {
      if (Rf_isNull(in_list[idx])) {
        out_list[idx] = R_NilValue;
        continue;
      }
      arma::mat mat_i = Rcpp::as<arma::mat>(in_list[idx]);
      if (mat_i.n_rows != m)
        Rcpp::stop("Matrix row count in l1_ar_whiten_apply_cpp list must match length(obs_times)");
      if (m >= 1 && mat_i.n_cols > 0) whitener.apply(mat_i);
      out_list[idx] = mat_i;
    }
    return out_list;
  }
  arma::mat mat_x = Rcpp::as<arma::mat>(target);
  if (mat_x.n_rows != m)
    Rcpp::stop("Matrix row count in l1_ar_whiten_apply_cpp must match length(obs_times)");
  if (m >= 1 && mat_x.n_cols > 0) whitener.apply(mat_x);
  return Rcpp::wrap(mat_x);
}
