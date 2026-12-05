# Fast pooled REML AR(1) / cascaded AR(1) x AR(q) temporal autocorrelation
# estimation and exact gapped-clock whitening, adapted from MEDuSA Step 1.4.

l1_ar_default_grid <- function() {
  seq(-0.8, 0.9, by = 0.1)
}

# Convert cascaded AR parameters c(rho1, psi_1, ..., psi_q) representing
# (1 - rho1 L)(1 - sum_{j=1}^q psi_j L^j) = 1 - sum_{k=1}^p phi_k L^k
# into stationary causal AR(p) coefficients, unit-marginal ACF, and exact
# innovation-to-marginal variance ratio sigma_u^2 / sigma_e^2.
l1_ar_cascade_info <- function(ar_vec, max_lag = 16L) {
  max_lag <- max(1L, as.integer(max_lag))
  if (!length(ar_vec)) {
    return(list(phi = numeric(0), acf = c(1.0, rep(0.0, max_lag)), sig_u2 = 1.0))
  }
  rho1 <- if (is.finite(ar_vec[1L])) min(max(ar_vec[1L], -0.95), 0.95) else 0.0
  psi <- if (length(ar_vec) >= 2L) as.numeric(ar_vec[-1L]) else numeric(0)
  psi[!is.finite(psi)] <- 0.0
  while (length(psi) > 0L && abs(psi[length(psi)]) <= 1e-10) {
    psi <- psi[-length(psi)]
  }
  if (!length(psi)) {
    if (abs(rho1) <= 1e-10) {
      return(list(phi = numeric(0), acf = c(1.0, rep(0.0, max_lag)), sig_u2 = 1.0))
    }
    acf_v <- rho1 ^ (0:max_lag)
    return(list(phi = rho1, acf = acf_v, sig_u2 = max(1e-6, 1.0 - rho1 * rho1)))
  }
  # Enforce strict causal stationarity of the residual psi polynomial.
  roots_psi <- tryCatch(Mod(polyroot(c(1.0, -psi))), error = function(e) rep(0.0, length(psi)))
  if (any(roots_psi <= 1.02)) {
    rad <- 0.97 / max(1e-6, max(1.0 / pmax(roots_psi, 1e-6)))
    psi <- psi * (rad ^ seq_along(psi))
  }
  q <- length(psi)
  phi <- numeric(q + 1L)
  phi[1L] <- rho1 + psi[1L]
  if (q >= 2L) {
    for (k in 2L:q) {
      phi[k] <- psi[k] - rho1 * psi[k - 1L]
    }
  }
  phi[q + 1L] <- -rho1 * psi[q]
  while (length(phi) > 0L && abs(phi[length(phi)]) <= 1e-12) {
    phi <- phi[-length(phi)]
  }
  p <- length(phi)
  if (p == 0L) {
    return(list(phi = numeric(0), acf = c(1.0, rep(0.0, max_lag)), sig_u2 = 1.0))
  }
  roots_phi <- tryCatch(Mod(polyroot(c(1.0, -phi))), error = function(e) rep(0.0, p))
  if (any(roots_phi <= 1.015)) {
    rad <- 0.975 / max(1e-6, max(1.0 / pmax(roots_phi, 1e-6)))
    phi <- phi * (rad ^ seq_len(p))
  }
  lag_need <- max(max_lag, p)
  acf_v <- as.numeric(stats::ARMAacf(ar = phi, lag.max = lag_need))
  sig_u2 <- max(1e-6, 1.0 - sum(phi * acf_v[2L:(p + 1L)]))
  list(phi = phi, acf = acf_v[seq_len(max_lag + 1L)], sig_u2 = sig_u2)
}

# Apply exact gapped-clock AR(1) or cascaded AR(p) Cholesky whitening via C++.
l1_ar_whiten <- function(target, times, ar_vec, unit_marginal = TRUE) {
  times <- as.integer(times)
  m <- length(times)
  as_mat_target <- function(obj) {
    if (is.list(obj)) {
      lapply(obj, function(el) if (is.null(el)) NULL else as.matrix(el))
    } else {
      as.matrix(obj)
    }
  }
  if (m <= 1L || !length(ar_vec)) return(as_mat_target(target))
  has_psi <- length(ar_vec) >= 2L && any(is.finite(ar_vec[-1L]) & abs(ar_vec[-1L]) > 1e-10)
  if (!has_psi) {
    rho1 <- ar_vec[1L]
    if (!is.finite(rho1) || abs(rho1) <= 1e-12) return(as_mat_target(target))
    rho1 <- min(max(rho1, -0.95), 0.95)
    return(l1_ar_whiten_apply_cpp(
      target = as_mat_target(target), obs_times = times, rho = rho1,
      unit_marginal = isTRUE(unit_marginal)
    ))
  }
  is_contig <- all(diff(times) == 1L)
  lag_span <- if (is_contig) max(8L, length(ar_vec) + 2L) else max(8L, max(times) - min(times))
  info <- l1_ar_cascade_info(ar_vec, max_lag = lag_span)
  if (!length(info$phi)) return(as_mat_target(target))
  l1_ar_whiten_apply_cpp(
    target = as_mat_target(target), obs_times = times, rho = 0.0,
    ar_phi = info$phi, ar_acf = info$acf, sig_u2 = info$sig_u2,
    unit_marginal = isTRUE(unit_marginal)
  )
}

l1_ar_interp_rho <- function(prof_vec, rho_grid) {
  best <- which.min(prof_vec)
  rho_hat <- rho_grid[best]
  if (best > 1L && best < length(rho_grid) && length(rho_grid) >= 5L) {
    x1 <- rho_grid[best - 1L]; x2 <- rho_grid[best]; x3 <- rho_grid[best + 1L]
    y1 <- prof_vec[best - 1L]; y2 <- prof_vec[best]; y3 <- prof_vec[best + 1L]
    d1 <- x2 - x1; d2 <- x3 - x2
    if (d1 > 0 && d2 > 0) {
      g1 <- (y2 - y1) / d1; g2 <- (y3 - y2) / d2
      if (is.finite(g1) && is.finite(g2) && (g2 - g1) > 1e-12) {
        rho_interp <- x2 - (d1 * g2 + d2 * g1) / (2 * (g2 - g1))
        rho_hat <- round(min(max(rho_interp, x1), x3), 4L)
      }
    }
  }
  list(rho = rho_hat, best = best)
}

l1_ar_interp_rho_mat <- function(profiles_mat, rho_grid) {
  best <- max.col(-t(profiles_mat), ties.method = "first")
  rho_hat <- rho_grid[best]
  n_grid <- length(rho_grid)
  mid <- which(best > 1L & best < n_grid)
  if (length(mid) && n_grid >= 5L) {
    b <- best[mid]
    x1 <- rho_grid[b - 1L]; x2 <- rho_grid[b]; x3 <- rho_grid[b + 1L]
    y1 <- profiles_mat[cbind(b - 1L, mid)]
    y2 <- profiles_mat[cbind(b, mid)]
    y3 <- profiles_mat[cbind(b + 1L, mid)]
    d1 <- x2 - x1; d2 <- x3 - x2
    g1 <- (y2 - y1) / d1; g2 <- (y3 - y2) / d2
    ok <- is.finite(g1) & is.finite(g2) & (g2 - g1) > 1e-12 & d1 > 0 & d2 > 0
    if (any(ok)) {
      ri <- x2[ok] - (d1[ok] * g2[ok] + d2[ok] * g1[ok]) / (2 * (g2[ok] - g1[ok]))
      rho_hat[mid[ok]] <- round(pmin(pmax(ri, x1[ok]), x3[ok]), 4L)
    }
  }
  rho_hat
}

# Deterministic 1D quantization into at most max_k clusters (never touches .Random.seed).
l1_ar_cluster_1d <- function(x, max_k = 3L) {
  ux <- sort(unique(round(x, 2L)))
  k <- min(as.integer(max_k), length(ux))
  if (k <= 1L) return(rep(1L, length(x)))
  ctrs <- unique(as.numeric(stats::quantile(x, probs = seq(0.15, 0.85, length.out = k), names = FALSE)))
  if (length(ctrs) <= 1L) return(rep(1L, length(x)))
  for (iter in seq_len(12L)) {
    d_mat <- abs(outer(x, ctrs, "-"))
    cl <- max.col(-d_mat, ties.method = "first")
    new_ctrs <- vapply(seq_along(ctrs), function(ci) {
      m_i <- which(cl == ci)
      if (length(m_i)) mean(x[m_i]) else ctrs[ci]
    }, numeric(1))
    if (max(abs(new_ctrs - ctrs)) < 1e-6) break
    ctrs <- new_ctrs
  }
  as.integer(factor(cl))
}

# Gap-free high-frequency log scale estimate per column for SUSAN bilateral similarity.
l1_ar_gapfree_lsd <- function(y_obs, times) {
  m <- length(times)
  tri_idx <- if (m >= 3L) which((times[3L:m] - times[1L:(m - 2L)]) == 2L) else integer(0)
  if (length(tri_idx) >= 8L) {
    d2 <- y_obs[tri_idx + 2L, , drop = FALSE] - 2 * y_obs[tri_idx + 1L, , drop = FALSE] +
      y_obs[tri_idx, , drop = FALSE]
  } else {
    pair_idx <- if (m >= 2L) which((times[2L:m] - times[1L:(m - 1L)]) == 1L) else integer(0)
    if (length(pair_idx) >= 6L) {
      d2 <- y_obs[pair_idx + 1L, , drop = FALSE] - y_obs[pair_idx, , drop = FALSE]
    } else if (m >= 3L) {
      d2 <- y_obs[3L:m, , drop = FALSE] - 2 * y_obs[2L:(m - 1L), , drop = FALSE] +
        y_obs[1L:(m - 2L), , drop = FALSE]
    } else {
      return(rep(0.0, ncol(y_obs)))
    }
  }
  log(pmax(apply(d2, 2L, stats::mad, center = 0), 1e-12))
}

# Select a common, model-neutral mean design for REML autocorrelation estimation:
# prefer the union of run nuisance and all candidate task designs so no candidate's
# evoked response leaks into residuals; fall back to nuisance-only if df < 10.
l1_ar_prepare_design <- function(z, x, times) {
  m <- length(times)
  if (m < 12L) return(NULL)
  check_df <- function(mat) {
    if (!ncol(mat)) return(m)
    norms <- sqrt(colSums(mat ^ 2))
    keep <- norms > 0
    if (!any(keep)) return(m)
    scaled <- sweep(mat[, keep, drop = FALSE], 2L, norms[keep], "/")
    sv <- svd(scaled, nu = 0L, nv = 0L)$d
    rk <- if (length(sv) && sv[1L] > 0) sum(sv > 1e-8 * sv[1L]) else 0L
    m - rk
  }
  full_des <- cbind(z, x)
  df_full <- check_df(full_des)
  if (df_full >= 10L) return(list(design = full_des, df = df_full))
  df_z <- check_df(z)
  if (df_z >= 10L) return(list(design = z, df = df_z))
  NULL
}

# Estimate residual short-lag AR(q) cascade parameters (psi1..psi4) on AR(1)-whitened
# residuals with exact projection bias correction, Isserlis spatial variance factor,
# and blockwise Empirical-Bayes PACF shrinkage (adapted from MEDuSA Step 1.4).
l1_ar_estimate_psi <- function(y_obs, design_obs, times, vox_weights, rho_val, tr) {
  psi_zero <- rep(0.0, 4L)
  m <- length(times)
  q_use <- if (m >= 96L && is.finite(tr) && tr > 0 && tr < 0.95) 4L else 2L
  lag_idx <- lapply(seq_len(q_use), function(L) {
    if (m > L) which((times[(1L + L):m] - times[1L:(m - L)]) == L) else integer(0)
  })
  if (m < 48L || length(lag_idx[[1L]]) < 24L || length(lag_idx[[2L]]) < 24L) {
    return(psi_zero)
  }
  q_eff <- if (q_use == 4L && length(lag_idx[[3L]]) >= 24L && length(lag_idx[[4L]]) >= 24L) 4L else 2L

  w_list <- l1_ar_whiten(list(design_obs, y_obs), times, rho_val, unit_marginal = FALSE)
  wz <- w_list[[1L]]
  wy <- w_list[[2L]]

  norm_z <- sqrt(colSums(wz ^ 2))
  norm_z[norm_z == 0] <- 1
  sv <- svd(sweep(wz, 2L, norm_z, "/"), nv = 0L)
  rk <- if (length(sv$d) && sv$d[1L] > 0) sum(sv$d > 1e-8 * sv$d[1L]) else 0L
  df_res <- m - rk
  if (df_res < 20L) return(psi_zero)

  q_des <- if (rk > 0L) sv$u[, seq_len(rk), drop = FALSE] else matrix(0, m, 0L)
  res1 <- if (rk > 0L) wy - q_des %*% crossprod(q_des, wy) else wy
  v_norms <- sqrt(colSums(res1 ^ 2))
  ok_v <- is.finite(v_norms) & v_norms > 1e-10
  if (!any(ok_v)) return(psi_zero)

  res1_ok <- res1[, ok_v, drop = FALSE]
  res1_n <- sweep(res1_ok, 2L, v_norms[ok_v], "/")
  w_ok <- vox_weights[ok_v]
  w_sum <- sum(w_ok)
  if (w_sum <= 0) return(psi_zero)
  w_norm <- w_ok / w_sum

  m_diag <- if (rk > 0L) pmax(0.0, 1.0 - rowSums(q_des ^ 2)) else rep(1.0, m)
  r_lags <- numeric(q_eff)
  for (L in seq_len(q_eff)) {
    li <- lag_idx[[L]]
    d_exp_L <- sqrt(max(sum(m_diag[li + L]) * sum(m_diag[li]), 1e-12))
    bL <- if (rk > 0L) (-sum(q_des[li + L, , drop = FALSE] * q_des[li, , drop = FALSE])) / d_exp_L else 0.0
    r_hi <- res1_ok[li + L, , drop = FALSE]
    r_lo <- res1_ok[li, , drop = FALSE]
    den_L <- sqrt(pmax(colSums(r_hi ^ 2) * colSums(r_lo ^ 2), 1e-24))
    emp_L <- colSums(r_hi * r_lo) / den_L
    r_lags[L] <- sum(w_norm * (emp_L - bL))
  }
  r_lags <- pmin(pmax(r_lags, -0.80), 0.80)
  df_eff <- max(20.0, as.numeric(df_res))
  pair_frac_12 <- min(length(lag_idx[[1L]]), length(lag_idx[[2L]])) / max(1.0, m - 2.0)
  df_eff_12 <- max(16.0, df_eff * min(1.0, pair_frac_12))

  # Exact Isserlis fourth-moment variance factor accounting for voxel count and spatial correlation.
  u_w <- sweep(res1_n, 2L, sqrt(pmax(w_norm, 0)), "*")
  sp_var_factor <- if (ncol(u_w) <= nrow(u_w)) {
    g_mat <- crossprod(u_w)
    sum(g_mat * g_mat)
  } else {
    m_mat <- tcrossprod(u_w)
    sum(m_mat * m_mat)
  }
  sigma_k2_12 <- max(1e-6, sp_var_factor / df_eff_12)
  tau12 <- max(0.060, sqrt(5.9915 * sigma_k2_12))

  if (q_eff == 2L) {
    r1 <- r_lags[1L]; r2 <- r_lags[2L]
    k1 <- r1
    k2 <- min(max((r2 - r1 * r1) / max(1.0 - r1 * r1, 0.10), -0.80), 0.80)
    k_norm2 <- k1 * k1 + k2 * k2
    if (!is.finite(k_norm2) || k_norm2 <= tau12 * tau12) return(psi_zero)
    shrink_eb <- max(0.0, 1.0 - (tau12 * tau12) / k_norm2)
    k1_s <- min(max(shrink_eb * k1, -0.70), 0.70)
    k2_s <- min(max(shrink_eb * k2, -0.70), 0.70)
    psi2 <- round(k2_s, 4L)
    psi1 <- round(k1_s * (1.0 - psi2), 4L)
    return(c(psi1, psi2, 0.0, 0.0))
  }

  # Step-up Levinson-Durbin up to q_eff = 4 with blockwise Empirical-Bayes PACF shrinkage.
  pacf_k <- numeric(q_eff)
  phi_ld <- numeric(0)
  pred_v <- 1.0
  for (m_ord in seq_len(q_eff)) {
    num <- if (m_ord == 1L) r_lags[1L] else r_lags[m_ord] - sum(phi_ld * rev(r_lags[1L:(m_ord - 1L)]))
    km <- min(max(num / max(pred_v, 0.12), -0.75), 0.75)
    pacf_k[m_ord] <- km
    phi_ld <- if (m_ord == 1L) km else c(phi_ld - km * rev(phi_ld), km)
    pred_v <- pred_v * (1.0 - km * km)
  }
  pair_frac_34 <- min(length(lag_idx[[3L]]), length(lag_idx[[4L]])) / max(1.0, m - 4.0)
  df_eff_34 <- max(16.0, df_eff * min(1.0, pair_frac_34))
  sigma_k2_34 <- max(1e-6, sp_var_factor / df_eff_34)
  tau34 <- max(0.090, sqrt(9.2103 * sigma_k2_34))
  n12 <- sum(pacf_k[1:2] ^ 2)
  s12 <- if (is.finite(n12) && n12 > tau12 ^ 2) max(0.0, 1.0 - (tau12 ^ 2) / n12) else 0.0
  pacf_k[1:2] <- pmin(pmax(s12 * pacf_k[1:2], -0.70), 0.70)
  n34 <- sum(pacf_k[3:4] ^ 2)
  s34 <- if (is.finite(n34) && n34 > tau34 ^ 2) max(0.0, 1.0 - (tau34 ^ 2) / n34) else 0.0
  pacf_k[3:4] <- pmin(pmax(s34 * pacf_k[3:4], -0.55), 0.55)
  if (all(abs(pacf_k) <= 1e-10)) return(psi_zero)
  if (all(abs(pacf_k[3:4]) <= 1e-10)) {
    psi2 <- round(pacf_k[2L], 4L)
    psi1 <- round(pacf_k[1L] * (1.0 - psi2), 4L)
    return(c(psi1, psi2, 0.0, 0.0))
  }
  psi_cur <- numeric(0)
  for (m_ord in seq_len(4L)) {
    km <- pacf_k[m_ord]
    psi_cur <- if (m_ord == 1L) km else c(psi_cur - km * rev(psi_cur), km)
  }
  round(psi_cur, 4L)
}

# Damped 2-pass alternating REML fit on a weighted voxel group.
l1_ar_refine_group <- function(y_loader, vox_idx, vox_weights, profiles_group, design_obs,
                               times, tr, rho_grid, cascade = TRUE, batch_size = 2048L) {
  w_norm <- vox_weights / sum(vox_weights)
  prof_0 <- as.numeric(profiles_group %*% w_norm)
  ip0 <- l1_ar_interp_rho(prof_0, rho_grid)
  rho_hat <- ip0$rho
  best_idx <- ip0$best
  psi_hat <- rep(0.0, 4L)
  if (isTRUE(cascade) && length(times) >= 48L) {
    # Deterministically cap columns for psi/pass-2 estimation to bound memory on huge masks.
    keep_sub <- if (length(vox_idx) > batch_size) {
      unique(as.integer(round(seq(1L, length(vox_idx), length.out = batch_size))))
    } else {
      seq_along(vox_idx)
    }
    sub_vox <- vox_idx[keep_sub]
    sub_w <- w_norm[keep_sub]
    sub_w <- sub_w / sum(sub_w)
    y_sub <- y_loader(sub_vox)
    psi_hat <- l1_ar_estimate_psi(y_sub, design_obs, times, sub_w, rho_hat, tr)
    if (length(times) >= 64L && any(abs(psi_hat) > 1e-4)) {
      y_dem <- sweep(y_sub, 2L, colMeans(y_sub), "-")
      w_ref <- l1_ar_whiten(list(y_dem, design_obs), times, c(0.0, psi_hat), unit_marginal = TRUE)
      prof_2 <- l1_ar_noise_profile_cpp(w_ref[[1L]], w_ref[[2L]], times, rho_grid, as.integer(batch_size))
      ok2 <- colSums(is.finite(prof_2)) == length(rho_grid)
      if (any(ok2)) {
        sw2 <- sub_w[ok2] / sum(sub_w[ok2])
        ip1 <- l1_ar_interp_rho(as.numeric(prof_2[, ok2, drop = FALSE] %*% sw2), rho_grid)
        rho_hat <- round(0.75 * ip1$rho + 0.25 * rho_hat, 4L)
        best_idx <- ip1$best
        psi_hat <- l1_ar_estimate_psi(y_sub, design_obs, times, sub_w, rho_hat, tr)
      }
    }
  }
  ar_vec <- c(rho_hat, psi_hat)
  list(ar_vec = ar_vec, rho = rho_hat, psi = psi_hat,
       boundary = best_idx %in% c(1L, length(rho_grid)))
}

# Estimate parcel-pooled / SUSAN-stratified AR parameters across all mask voxels in a run/block.
l1_ar_estimate_run <- function(y_loader, n_vox, labels, design_info, times, tr,
                               cascade = TRUE, rho_grid = l1_ar_default_grid(),
                               max_strata = 3L, batch_size = 2048L) {
  if (is.null(design_info)) {
    return(list(
      stratum_id = rep(1L, n_vox),
      strata = list(list(ar_vec = c(0, 0, 0, 0, 0), rho = 0, psi = rep(0, 4L),
                         method = "insufficient_noise_df", n_voxels = n_vox, parcel = NA_real_))
    ))
  }
  design_obs <- design_info$design
  df_est <- max(20.0, as.numeric(design_info$df))
  n_grid <- length(rho_grid)
  profiles <- matrix(NA_real_, n_grid, n_vox)
  chunks <- split(seq_len(n_vox), ceiling(seq_len(n_vox) / batch_size))
  for (chunk in chunks) {
    y_c <- y_loader(chunk)
    profiles[, chunk] <- l1_ar_noise_profile_cpp(y_c, design_obs, times, rho_grid, as.integer(batch_size))
  }

  parcels <- sort(unique(labels))
  stratum_id <- integer(n_vox)
  strata <- list()
  m <- length(times)

  for (p in parcels) {
    index <- which(labels == p)
    usable <- index[colSums(is.finite(profiles[, index, drop = FALSE])) == n_grid]
    if (!length(usable)) {
      sid <- length(strata) + 1L
      stratum_id[index] <- sid
      strata[[sid]] <- list(ar_vec = c(0, 0, 0, 0, 0), rho = 0, psi = rep(0, 4L),
                            method = "insufficient_noise_voxels", n_voxels = length(index), parcel = p)
      next
    }

    use_susan <- FALSE
    ind_rhos <- NULL
    if (length(usable) >= 10L && m >= 36L && max_strata > 1L) {
      ind_rhos <- l1_ar_interp_rho_mat(profiles[, usable, drop = FALSE], rho_grid)
      r_med <- stats::median(ind_rhos)
      exp_sd <- sqrt(max(0.05, 1.0 - r_med * r_med) / df_est)
      q90_10 <- as.numeric(diff(stats::quantile(ind_rhos, probs = c(0.10, 0.90), names = FALSE)))
      if (is.finite(q90_10) && q90_10 > max(0.22, 3.8 * exp_sd)) {
        use_susan <- TRUE
      }
    }

    if (!use_susan) {
      fit <- l1_ar_refine_group(y_loader, usable, rep(1.0, length(usable)),
                                profiles[, usable, drop = FALSE], design_obs, times, tr,
                                rho_grid, cascade = cascade, batch_size = batch_size)
      sid <- length(strata) + 1L
      stratum_id[index] <- sid
      strata[[sid]] <- list(
        ar_vec = fit$ar_vec, rho = fit$rho, psi = fit$psi,
        method = if (fit$boundary) "pooled_reml_grid_boundary" else "pooled_reml",
        n_voxels = length(index), parcel = p
      )
    } else {
      n_u <- length(usable)
      if (n_u <= 512L) {
        # Exact MEDuSA SUSAN bilateral profile affinity for moderate parcels.
        lsd_u <- l1_ar_gapfree_lsd(y_loader(usable), times)
        lsd_scale <- max(stats::sd(lsd_u), 0.25)
        rho_scale <- max(0.12, 0.50 * stats::sd(ind_rhos))
        aff_mat <- matrix(0.0, n_u, n_u)
        smooth_rhos <- numeric(n_u)
        prof_u <- profiles[, usable, drop = FALSE]
        for (ii in seq_len(n_u)) {
          d_rho <- (ind_rhos - ind_rhos[ii]) / rho_scale
          d_lsd <- (lsd_u - lsd_u[ii]) / lsd_scale
          w_sim <- exp(-0.5 * (d_rho * d_rho + 0.5 * d_lsd * d_lsd))
          if (sum(w_sim) <= 1e-12) w_sim[ii] <- 1.0
          aff_mat[ii, ] <- w_sim / sum(w_sim)
          smooth_rhos[ii] <- l1_ar_interp_rho(as.numeric(prof_u %*% aff_mat[ii, ]), rho_grid)$rho
        }
        cl <- l1_ar_cluster_1d(smooth_rhos, max_k = max_strata)
      } else {
        # O(n_u) clustering for large heterogeneous masks.
        cl <- l1_ar_cluster_1d(ind_rhos, max_k = max_strata)
        aff_mat <- NULL
      }
      u_cl <- sort(unique(cl))
      susan_pfx <- if (length(u_cl) > 1L) "susan_" else ""
      cl_sids <- integer(length(u_cl))
      cl_counts <- integer(length(u_cl))
      for (ci in seq_along(u_cl)) {
        cid <- u_cl[ci]
        m_pos <- which(cl == cid)
        if (!is.null(aff_mat)) {
          w_cl <- colMeans(aff_mat[m_pos, , drop = FALSE])
          fit_c <- l1_ar_refine_group(y_loader, usable, w_cl, profiles[, usable, drop = FALSE],
                                      design_obs, times, tr, rho_grid, cascade = cascade,
                                      batch_size = batch_size)
        } else {
          sub_v <- usable[m_pos]
          fit_c <- l1_ar_refine_group(y_loader, sub_v, rep(1.0, length(sub_v)),
                                      profiles[, sub_v, drop = FALSE], design_obs, times, tr,
                                      rho_grid, cascade = cascade, batch_size = batch_size)
        }
        sid <- length(strata) + 1L
        cl_sids[ci] <- sid
        cl_counts[ci] <- length(m_pos)
        stratum_id[usable[m_pos]] <- sid
        strata[[sid]] <- list(
          ar_vec = fit_c$ar_vec, rho = fit_c$rho, psi = fit_c$psi,
          method = paste0(susan_pfx, if (fit_c$boundary) "pooled_reml_grid_boundary" else "pooled_reml"),
          n_voxels = length(m_pos), parcel = p
        )
      }
      missing_v <- setdiff(index, usable)
      if (length(missing_v)) {
        maj_sid <- cl_sids[which.max(cl_counts)]
        stratum_id[missing_v] <- maj_sid
        strata[[maj_sid]]$n_voxels <- strata[[maj_sid]]$n_voxels + length(missing_v)
      }
    }
  }

  # Collapse any strata that converged to identical rounded AR parameters.
  keys <- vapply(strata, function(s) paste(s$ar_vec, collapse = ","), character(1))
  u_keys <- unique(keys)
  if (length(u_keys) < length(strata)) {
    map_idx <- match(keys, u_keys)
    stratum_id <- map_idx[stratum_id]
    collapsed <- vector("list", length(u_keys))
    for (ui in seq_along(u_keys)) {
      members <- which(map_idx == ui)
      base_s <- strata[[members[1L]]]
      base_s$n_voxels <- sum(vapply(strata[members], `[[`, integer(1), "n_voxels"))
      if (length(members) > 1L) base_s$parcel <- NA_real_
      collapsed[[ui]] <- base_s
    }
    strata <- collapsed
  }

  list(stratum_id = stratum_id, strata = strata)
}

# Estimate AR parameters for each parcel's ROI-mean time series independently.
l1_ar_estimate_roi <- function(y_roi, design_info, times, tr, parcels,
                               cascade = TRUE, rho_grid = l1_ar_default_grid()) {
  n_roi <- ncol(y_roi)
  if (is.null(design_info) || !n_roi) {
    return(lapply(seq_len(n_roi), function(r) {
      list(ar_vec = c(0, 0, 0, 0, 0), rho = 0, psi = rep(0, 4L),
           method = "insufficient_noise_df", parcel = parcels[r])
    }))
  }
  design_obs <- design_info$design
  profiles <- l1_ar_noise_profile_cpp(y_roi, design_obs, times, rho_grid, batch_size = max(1L, n_roi))
  n_grid <- length(rho_grid)
  lapply(seq_len(n_roi), function(r) {
    if (sum(is.finite(profiles[, r])) < n_grid) {
      return(list(ar_vec = c(0, 0, 0, 0, 0), rho = 0, psi = rep(0, 4L),
                  method = "insufficient_noise_voxels", parcel = parcels[r]))
    }
    loader <- function(idx) y_roi[, idx, drop = FALSE]
    fit <- l1_ar_refine_group(loader, r, 1.0, profiles[, r, drop = FALSE],
                              design_obs, times, tr, rho_grid, cascade = cascade, batch_size = 1L)
    list(ar_vec = fit$ar_vec, rho = fit$rho, psi = fit$psi,
         method = if (fit$boundary) "reml_grid_boundary" else "reml",
         parcel = parcels[r])
  })
}
