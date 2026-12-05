#' Estimate population model frequencies from participant log evidences
#'
#' Variational random-effects Bayesian model selection with a uniform Dirichlet
#' prior and equal prior odds on equal versus varying population frequencies.
#' @param log_evidence Finite numeric matrix with independent participants in rows
#'   and at least two named candidate models in columns. Log Bayes factors against
#'   a common reference are equivalent. Supply one spatial outcome at a time.
#' @return An object of class \code{"l1_model_bms"} (a list) with model
#'   frequencies, marginal 95% credible intervals, exceedance and protected
#'   exceedance probabilities (\code{$models}), Bayesian omnibus risk
#'   (\code{$bor}), the input \code{$log_evidence}, and the participant-by-model
#'   assignment probabilities (\code{$assignment}).
#' @references Stephan et al. (2009), doi:10.1016/j.neuroimage.2009.03.025.
#'   Rigoux et al. (2014), doi:10.1016/j.neuroimage.2013.08.065.
#' @export
l1_model_bms <- function(log_evidence) {
  checkmate::assert_matrix(log_evidence, mode = "numeric", min.rows = 1L, min.cols = 2L)
  models <- colnames(log_evidence)
  checkmate::assert_character(models, len = ncol(log_evidence), unique = TRUE,
                              min.chars = 1L, any.missing = FALSE)
  if (any(!is.finite(log_evidence))) stop("All participants need finite evidence for every model.")
  fit <- l1_bms_single_cpp(log_evidence)
  dimnames(fit$assignment) <- dimnames(log_evidence)
  structure(
    list(log_evidence = log_evidence,
         models = data.frame(model = models, alpha = unname(fit$alpha), frequency = fit$frequency,
           lower = fit$lower, upper = fit$upper, exceedance = fit$exceedance,
           protected_exceedance = fit$protected_exceedance, row.names = NULL),
         bor = fit$bor, assignment = fit$assignment),
    class = "l1_model_bms"
  )
}

#' @param x An \code{l1_model_bms} object returned by \code{l1_model_bms()}.
#' @param digits Number of decimal digits for formatted numeric output.
#' @param ... Unused; included for S3 generic compatibility.
#' @rdname l1_model_bms
#' @export
print.l1_model_bms <- function(x, digits = 4L, ...) {
  checkmate::assert_count(digits)
  n_sub <- nrow(x$assignment)
  n_mod <- nrow(x$models)
  cat(sprintf("<l1_model_bms> %d models | %d participant(s) | BOR = %.*f\n",
              n_mod, n_sub, digits, x$bor))
  tbl <- x$models
  for (col in c("alpha", "frequency", "lower", "upper", "exceedance", "protected_exceedance")) {
    tbl[[col]] <- round(tbl[[col]], digits)
  }
  print(tbl, row.names = FALSE)
  invisible(x)
}

# Sufficient statistics in the orthonormal complement of the run nuisance
# design. The same transform acts on the responses and all candidates.
comparison_transform <- function(volumes, rho) {
  gap_rho <- rho ^ diff(volumes)
  function(x) {
    if (rho != 0) {
      n <- nrow(x)
      x[-1L, ] <- (x[-1L, , drop = FALSE] - gap_rho * x[-n, , drop = FALSE]) /
        sqrt(1 - gap_rho ^ 2)
    }
    x
  }
}

add_comparison_stats <- function(a, b) Map(`+`, a, b)

l1_log1p_exp <- function(z) {
  ifelse(z > 35, z, log1p(exp(z)))
}

# Euler-Maclaurin trapezoidal quadrature on u = log(g) for mixtures of g-priors
# (Liang et al., 2008):
# - "zs": Zellner-Siow Cauchy mixture g ~ InvGamma(1/2, scale_df / 2)
# - "hyper_gn": hyper-g/n (a = 3), p(g) = (1 / (2 * scale_df)) * (1 + g / scale_df)^(-3/2)
comparison_g_mixture_grid <- function(evidence, scale_df, du = 0.20) {
  log_df <- log(scale_df)
  lo <- if (evidence == "zs") log_df - 7 else -22
  hi <- log_df + 28
  u <- seq(lo, hi, by = du)
  log_prior_jac <- if (evidence == "zs") {
    0.5 * log(scale_df / (2 * pi)) - 0.5 * u - 0.5 * scale_df * exp(-u)
  } else {
    -log(2 * scale_df) + u - 1.5 * l1_log1p_exp(u - log_df)
  }
  list(u = u, log_w = log_prior_jac + log(du))
}

# Integrate out g analytically via simultaneous diagonalization of xx against
# prior precision xx_full = chol_xx_full' * chol_xx_full.
comparison_fit_mixture <- function(xx, xy, yy, df, chol_xx_full, grid,
                                   is_full = FALSE, need_beta = TRUE) {
  if (!is_full && (any(diag(xx) <= 0) || qr(stats::cov2cor(xx))$rank < nrow(xx))) {
    stop("Task columns are unestimable in the training or full design.")
  }
  p <- nrow(xx)
  if (is_full) {
    lam <- rep(1, p)
    Q <- NULL
    c_mat <- forwardsolve(t(chol_xx_full), xy)
  } else {
    tmp <- forwardsolve(t(chol_xx_full), xx)
    A <- t(forwardsolve(t(chol_xx_full), t(tmp)))
    A <- 0.5 * (A + t(A))
    eig <- eigen(A, symmetric = TRUE)
    lam <- pmax(eig$values, .Machine$double.eps)
    Q <- eig$vectors
    c_mat <- crossprod(Q, forwardsolve(t(chol_xx_full), xy))
  }
  c2 <- c_mat ^ 2
  rss_ols <- yy - colSums(c2 / lam)
  if (any(!is.finite(yy) | yy <= 0 | !is.finite(rss_ols))) {
    stop("Undefined evidence for a constant or invalid response.")
  }
  rss_ols <- pmax(rss_ols, 0)

  u <- grid$u
  n_q <- length(u)
  n_v <- ncol(xy)
  log_lam <- log(lam)
  # Overflow- and cancellation-safe factors:
  #   rss(g) = rss_ols + sum_j (c_j^2 / lam_j) * plogis(-u - log(lam_j))
  #   beta_j(g) = c_j * plogis(u + log(lam_j)) / lam_j
  u_plus_ll <- outer(u, log_lam, "+")
  N_mat <- sweep(stats::plogis(-u_plus_ll), 2L, lam, "/")
  M_mat <- if (need_beta) sweep(stats::plogis(u_plus_ll), 2L, lam, "/") else NULL
  log_det <- -0.5 * rowSums(l1_log1p_exp(u_plus_ll))
  const_q <- lgamma(df / 2) + log_det + grid$log_w

  log_ml <- numeric(n_v)
  beta <- if (need_beta) matrix(0, p, n_v) else NULL
  chunks <- split(seq_len(n_v), ceiling(seq_len(n_v) / 2048L))
  for (ch in chunks) {
    rss_mat <- matrix(rss_ols[ch], nrow = n_q, ncol = length(ch), byrow = TRUE) +
      N_mat %*% c2[, ch, drop = FALSE]
    if (any(!is.finite(rss_mat) | rss_mat <= 0)) {
      stop("Undefined evidence for a constant or invalid response.")
    }
    lv <- const_q - 0.5 * df * log(pi * rss_mat)
    mx <- apply(lv, 2L, max)
    w_unnorm <- exp(sweep(lv, 2L, mx, "-"))
    cs <- colSums(w_unnorm)
    log_ml[ch] <- mx + log(cs)
    if (need_beta) {
      w_post <- sweep(w_unnorm, 2L, cs, "/")
      shrink <- crossprod(M_mat, w_post)
      scaled_c <- shrink * c_mat[, ch, drop = FALSE]
      beta[, ch] <- backsolve(chol_xx_full, if (is.null(Q)) scaled_c else Q %*% scaled_c)
    }
  }
  list(beta = beta, log_ml = log_ml)
}

# Non-informative Normal-Gamma posterior (flat Gaussian on beta, Jeffreys prior
# on precision) matching MACS ME_GLM_NG / ME_GLM_NG_LME (Soch et al., 2016).
# Full minus training log_ml yields the exact out-of-sample LME for each fold.
comparison_fit_ni <- function(xx, xy, yy, df, chol_xx = NULL) {
  if (is.null(chol_xx)) {
    if (any(diag(xx) <= 0) || qr(stats::cov2cor(xx))$rank < nrow(xx)) {
      stop("Task columns are unestimable in the training or full design.")
    }
    chol_xx <- chol(xx)
  }
  w <- forwardsolve(t(chol_xx), xy)
  beta <- backsolve(chol_xx, w)
  rss <- yy - colSums(w ^ 2)
  if (any(!is.finite(rss) | rss <= 0)) stop("Undefined evidence for a constant or invalid response.")
  log_ml <- lgamma(df / 2) - df / 2 * log(pi * rss) - sum(log(diag(chol_xx)))
  list(beta = beta, log_ml = log_ml)
}

# Zellner's g-prior uses the *design only* from all runs. Hold this prior fixed
# when taking the full/training marginal likelihood ratio. The common scale
# prior p(sigma^2) proportional to 1/sigma^2 cancels in that ratio.
comparison_fit <- function(xx, xy, yy, df, prior, prior_logdet = sum(log(diag(chol(prior))))) {
  if (any(diag(xx) <= 0) || qr(stats::cov2cor(xx))$rank < nrow(xx)) {
    stop("Task columns are unestimable in the training or full design.")
  }
  upper <- chol(xx + prior)
  w <- forwardsolve(t(upper), xy)
  beta <- backsolve(upper, w)
  rss <- yy - colSums(w ^ 2)
  if (any(!is.finite(rss) | rss <= 0)) stop("Undefined evidence for a constant or invalid response.")
  log_ml <- lgamma(df / 2) - df / 2 * log(pi * rss) +
    prior_logdet - sum(log(diag(upper)))
  list(beta = beta, log_ml = log_ml)
}

comparison_model_scores <- function(runs, training, cols, total, g, nested = FALSE,
                                    evidence = c("uip", "zs", "hyper_gn", "cvlme"),
                                    run_weights = NULL) {
  evidence <- match.arg(evidence)
  if (is.null(run_weights)) run_weights <- rep(1, length(runs))
  xx <- total$xx[cols, cols, drop = FALSE]
  xy <- total$xy[cols, , drop = FALSE]
  if (any(diag(xx) <= 0) || qr(stats::cov2cor(xx))$rank < nrow(xx)) {
    stop("Task columns are unestimable in the training or full design.")
  }
  chol_xx <- chol(xx)
  total_log_jac <- total$log_jac %||% 0
  if (evidence == "uip") {
    prior <- xx / g
    prior_logdet <- sum(log(diag(chol_xx))) - 0.5 * nrow(xx) * log(g)
    full <- comparison_fit(xx, xy, total$yy, total$df, prior, prior_logdet)
    folds <- Map(function(test, train_data, w_f) {
      test_xx <- test$xx[cols, cols, drop = FALSE]
      test_xy <- test$xy[cols, , drop = FALSE]
      train <- comparison_fit(train_data$xx[cols, cols, drop = FALSE], train_data$xy[cols, , drop = FALSE],
                              train_data$yy, train_data$df, prior, prior_logdet)
      error <- (test$yy - 2 * colSums(train$beta * test_xy) +
        colSums(train$beta * (test_xx %*% train$beta))) / w_f
      list(score = full$log_ml - train$log_ml + (test$log_jac %||% 0), error = error)
    }, runs, training, as.list(run_weights))
    visit_evidence <- full$log_ml + total_log_jac
  } else if (evidence %in% c("zs", "hyper_gn")) {
    grid <- comparison_g_mixture_grid(evidence, total$df)
    full <- comparison_fit_mixture(xx, xy, total$yy, total$df, chol_xx, grid,
                                   is_full = TRUE, need_beta = FALSE)
    folds <- Map(function(test, train_data, w_f) {
      test_xx <- test$xx[cols, cols, drop = FALSE]
      test_xy <- test$xy[cols, , drop = FALSE]
      train <- comparison_fit_mixture(train_data$xx[cols, cols, drop = FALSE],
                                      train_data$xy[cols, , drop = FALSE],
                                      train_data$yy, train_data$df, chol_xx, grid,
                                      is_full = FALSE, need_beta = TRUE)
      error <- (test$yy - 2 * colSums(train$beta * test_xy) +
        colSums(train$beta * (test_xx %*% train$beta))) / w_f
      list(score = full$log_ml - train$log_ml + (test$log_jac %||% 0), error = error)
    }, runs, training, as.list(run_weights))
    visit_evidence <- full$log_ml + total_log_jac
  } else {
    # MACS cvLME (Soch et al., 2016): non-informative base prior, each fold's
    # out-of-sample LME uses the training posterior as prior, summed across folds.
    full <- comparison_fit_ni(xx, xy, total$yy, total$df, chol_xx = chol_xx)
    folds <- Map(function(test, train_data, w_f) {
      test_xx <- test$xx[cols, cols, drop = FALSE]
      test_xy <- test$xy[cols, , drop = FALSE]
      train <- comparison_fit_ni(train_data$xx[cols, cols, drop = FALSE],
                                 train_data$xy[cols, , drop = FALSE],
                                 train_data$yy, train_data$df)
      error <- (test$yy - 2 * colSums(train$beta * test_xy) +
        colSums(train$beta * (test_xx %*% train$beta))) / w_f
      list(score = full$log_ml - train$log_ml + (test$log_jac %||% 0), error = error)
    }, runs, training, as.list(run_weights))
    visit_evidence <- Reduce(`+`, lapply(folds, "[[", "score"))
  }
  rss <- if (nested) total$yy - colSums(forwardsolve(t(chol_xx), xy) ^ 2)
  list(folds = folds, evidence = visit_evidence, rss = rss, chol_xx = if (nested) chol_xx)
}
