#' Estimate population model frequencies from participant log evidences
#'
#' Variational random-effects Bayesian model selection with a uniform Dirichlet
#' prior and equal prior odds on equal versus varying population frequencies.
#' @param log_evidence Finite numeric matrix with independent participants in rows
#'   and at least two named candidate models in columns. Log Bayes factors against
#'   a common reference are equivalent. Supply one spatial outcome at a time.
#' @return A list with model frequencies, marginal 95% credible intervals,
#'   exceedance and protected exceedance probabilities, Bayesian omnibus risk
#'   (bor), and the participant-by-model assignment probabilities.
#' @references Stephan et al. (2009), doi:10.1016/j.neuroimage.2009.03.025.
#'   Rigoux et al. (2014), doi:10.1016/j.neuroimage.2013.08.065.
#' @export
l1_model_bms <- function(log_evidence) {
  checkmate::assert_matrix(log_evidence, mode = "numeric", min.rows = 1L, min.cols = 2L)
  models <- colnames(log_evidence)
  checkmate::assert_character(models, len = ncol(log_evidence), unique = TRUE,
                              min.chars = 1L, any.missing = FALSE)
  if (any(!is.finite(log_evidence))) stop("All participants need finite evidence for every model.")
  lme <- log_evidence - apply(log_evidence, 1L, max)
  k <- ncol(lme)
  alpha <- rep(1, k)
  for (i in seq_len(10000L)) {
    logits <- sweep(lme, 2L, digamma(alpha), "+")
    weights <- exp(logits - apply(logits, 1L, max))
    weights <- weights / rowSums(weights)
    next_alpha <- 1 + colSums(weights)
    change <- max(abs(next_alpha - alpha))
    alpha <- next_alpha
    if (change < 1e-8) break
  }
  if (change >= 1e-8) stop("Population model frequencies failed to converge.")
  total <- sum(alpha)
  # At the VB update alpha = 1 + column sums of the responsibilities,
  # the expected log-frequency terms cancel from the free energy.
  positive <- weights > 0
  alternative <- sum(lgamma(alpha)) - lgamma(total) + lgamma(k) +
    sum(weights[positive] * (lme[positive] - log(weights[positive])))
  null <- sum(log(rowMeans(exp(lme))))
  bor <- stats::plogis(null - alternative)
  xp <- if (k == 2L) {
    stats::pbeta(0.5, total - alpha, alpha)
  } else {
    # A Dirichlet draw has the same ordering as independent Gamma draws.
    vapply(seq_len(k), function(j) {
      integrand <- function(u) {
        x <- stats::qgamma(u, alpha[j])
        exp(Reduce(`+`, lapply(alpha[-j], function(a) stats::pgamma(x, a, log.p = TRUE))))
      }
      stats::integrate(integrand, 0, 1, rel.tol = 1e-8)$value
    }, numeric(1))
  }
  list(log_evidence = log_evidence, models = data.frame(model = models, alpha = unname(alpha), frequency = alpha / total,
         lower = stats::qbeta(.025, alpha, total - alpha),
         upper = stats::qbeta(.975, alpha, total - alpha), exceedance = xp,
         protected_exceedance = (1 - bor) * xp + bor / k, row.names = NULL),
       bor = bor, assignment = weights)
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

# Zellner's g-prior uses the *design only* from all runs. Hold this prior fixed
# when taking the full/training marginal likelihood ratio. The common scale
# prior p(sigma^2) proportional to 1/sigma^2 cancels in that ratio.
comparison_fit <- function(xx, xy, yy, df, prior) {
  if (any(diag(xx) <= 0) || qr(stats::cov2cor(xx))$rank < nrow(xx)) {
    stop("Task columns are unestimable in the training or full design.")
  }
  upper <- chol(xx + prior)
  beta <- backsolve(upper, forwardsolve(t(upper), xy))
  rss <- yy - colSums(xy * beta)
  if (any(!is.finite(rss) | rss <= 0)) stop("Undefined evidence for a constant or invalid response.")
  log_ml <- lgamma(df / 2) - df / 2 * log(pi * rss) +
    sum(log(diag(chol(prior)))) - sum(log(diag(upper)))
  list(beta = beta, log_ml = log_ml)
}

comparison_model_scores <- function(runs, training, cols, total, g, nested = FALSE) {
  xx <- total$xx[cols, cols, drop = FALSE]
  xy <- total$xy[cols, , drop = FALSE]
  prior <- xx / g
  full <- comparison_fit(xx, xy, total$yy, total$df, prior)
  folds <- Map(function(test, train_data) {
    test_xx <- test$xx[cols, cols, drop = FALSE]
    test_xy <- test$xy[cols, , drop = FALSE]
    train <- comparison_fit(train_data$xx[cols, cols, drop = FALSE], train_data$xy[cols, , drop = FALSE],
                            train_data$yy, train_data$df, prior)
    error <- test$yy - 2 * colSums(train$beta * test_xy) +
      colSums(train$beta * (test_xx %*% train$beta))
    list(score = full$log_ml - train$log_ml, error = error)
  }, runs, training)
  rss <- if (nested) total$yy - colSums(xy * (chol2inv(chol(xx)) %*% xy))
  list(folds = folds, evidence = full$log_ml, rss = rss)
}
