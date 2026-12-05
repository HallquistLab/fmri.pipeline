comparison_fixture <- function(root, subjects = c("A", "B"), sessions = 1:2, runs = c(2L, 4L)) {
  set.seed(95)
  mask <- file.path(root, "atlas.nii")
  write_volume <- function(values, file) {
    header <- RNifti::niftiHeader(values)
    header$qform_code <- 1L
    header$pixdim[1:4] <- c(-1, 2, 2, 3)
    RNifti::writeNifti(RNifti::asNifti(values, reference = header), file)
  }
  write_volume(array(c(1L, 1L, 2L, 0L), c(2, 2, 1)), mask)
  specs <- list(base = "cue", copy = "cue", signal = c("cue", "rpe"), noise = c("cue", "junk"))
  run_data <- expand.grid(id = subjects, session = sessions, run_number = runs, stringsAsFactors = FALSE)
  run_data$exclude_run <- FALSE
  gpa <- structure(list(glm_software = "afni", output_directory = root, lgr_threshold = "warn",
    subject_data = unique(run_data[c("id", "session")]), run_data = run_data,
    l1_models = list(models = lapply(specs, function(x) list(regressors = x)))),
    class = "glm_pipeline_arguments")
  n <- 45L
  for (id in subjects) for (session in sessions) {
    design_convolved <- list()
    images <- character(length(runs))
    for (i in seq_along(runs)) {
      image <- file.path(root, paste0(id, "-", session, "-", runs[i], ".nii"))
      images[i] <- image
      cue <- rnorm(n)
      rpe <- rnorm(n)
      x <- data.frame(cue = cue, rpe = rpe, junk = rnorm(n))
      y <- matrix(rnorm(4L * n), nrow = 4)
      y[1:3, ] <- sweep(y[1:3, ], 2, cue, "+")
      y[1, ] <- y[1, ] + 4 * rpe
      y <- y + 150 * i
      # Censored volume carries a large artifact and should never enter a score.
      y[, 3L] <- 1e6
      write_volume(array(y, c(2, 2, 1, n)), image)
      censor_file <- paste0(image, ".1D")
      utils::write.table(as.integer(seq_len(n) != 3L), censor_file,
                         row.names = FALSE, col.names = FALSE)
      row <- run_data$id == id & run_data$session == session & run_data$run_number == runs[i]
      gpa$run_data$afni_censor_file[row] <- censor_file
      gpa$run_data$run_nifti[row] <- image
      design_convolved[[paste0("run_number", runs[i])]] <- x
    }
    d_obj <- list(design_convolved = design_convolved, run_nifti = images, runs_to_output = runs,
                  run_volumes = rep(n, length(runs)), drop_volumes = 0L, tr = 1)
    for (model in names(specs)) {
      dir <- get_output_directory(gpa = gpa, glm_software = "afni", id = id, session = session, l1_model = model)
      dir.create(dir, recursive = TRUE)
      save(d_obj, file = file.path(dir, paste0(model, "_bdm_setup.RData")))
    }
  }
  list(gpa = gpa, mask = mask)
}

test_that("paired run scoring recovers a focal signal and preserves the sample and spatial grid", {
  f <- comparison_fixture(withr::local_tempdir())
  m <- compare_l1_models(f$gpa, c("base", "copy", "signal", "noise"), f$mask, rho = .25, nested = TRUE,
                         weighting = "parcel", bootstrap = 50L, bms = "roi_mean")
  expect_equal(m$group$model[1L], "signal")
  expect_equal(m$subject$delta[m$subject$model == "copy"], c(0, 0), tolerance = 1e-12)
  expect_lt(m$group$delta[m$group$model == "noise"], .01)
  expect_equal(m$group$participants, rep(2L, 4))
  expect_equal(unique(m$subject$volumes), 176L)
  expect_equal(nrow(m$folds), 32L)
  expect_equal(m$audit$A[["1"]]$runs[["2"]]$volumes, (1:45)[-3])
  expect_equal(names(m$bms), c("1", "2"))
  expect_equal(rownames(m$bms[["1"]]$assignment), c("A", "B"))
  expect_gt(m$maps$signal[1], m$maps$signal[3])
  expect_true(is.na(m$maps$signal[4]))
  expect_equal(dim(m$maps$signal), c(2L, 2L, 1L))
  expect_equal(weighted.mean(as.numeric(m$maps$signal)[1:3], c(.25, .25, .5)),
               m$group$delta[m$group$model == "signal"], tolerance = 1e-9)
  expect_gt(m$nested$A[["1"]]$signal$partial_f[1], 50)
  expect_s3_class(plot(m), "ggplot")
})

test_that("single-run split and paired failures are explicit", {
  f <- comparison_fixture(withr::local_tempdir(), sessions = 1L, runs = 4L)
  expect_error(compare_l1_models(f$gpa, c("base", "signal"), f$mask), "requires two runs")
  root <- get_output_directory(gpa = f$gpa, glm_software = "afni", id = "A", session = 1L, l1_model = "base")
  unlink(file.path(root, "base_bdm_setup.RData"))
  expect_warning(m <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, single_run_gap = 5L,
    on_error = "exclude", bms = "voxelwise"), "exclusion")
  expect_equal(m$subject$id, c("B", "B"))
  expect_equal(m$exclusions$id, "A")
  expect_match(m$exclusions$reason, "Missing L1 design cache")
  expect_equal(unique(m$subject$volumes), 39L)
  expect_true(all(is.na(m$group$lower)))
  expect_equal(m$bms$frequency$base[1:3] + m$bms$frequency$signal[1:3], rep(1, 3))
})

test_that("predictive likelihood agrees with a direct multivariate t density", {
  set.seed(29)
  x <- matrix(rnorm(30), ncol = 2)
  y <- matrix(rnorm(15))
  training <- 1:10
  test <- 11:15
  stats_for <- function(i) list(xx = crossprod(x[i, ]), xy = crossprod(x[i, ], y[i, ]),
    yy = sum(y[i, ]^2), df = length(i), volumes = length(i))
  runs <- lapply(list(training, test), stats_for)
  total <- Reduce(add_comparison_stats, runs)
  prior <- total$xx / 15
  v <- solve(prior + runs[[1]]$xx)
  beta <- v %*% runs[[1]]$xy
  s <- (runs[[1]]$yy - crossprod(runs[[1]]$xy, beta))[1L] / 10
  cov <- s * (diag(5) + x[test, ] %*% v %*% t(x[test, ]))
  error <- y[test] - x[test, ] %*% beta
  log_predictive <- lgamma(7.5) - lgamma(5) - 2.5 * log(10 * pi) -
    determinant(cov, logarithm = TRUE)$modulus / 2 - 7.5 * log1p(sum(error * solve(cov, error)) / 10)
  score <- comparison_model_scores(runs, rev(runs), 1:2, total, 15)
  expect_equal(as.numeric(score$folds[[2]]$score), as.numeric(log_predictive), tolerance = 1e-10)
})

test_that("random effects BMS preserves row offsets, symmetry and model labels", {
  lme <- cbind(a = c(0, 2, 0, 6, 1), b = c(0, 0, 3, 0, 0))
  fit <- l1_model_bms(lme)
  shifted <- l1_model_bms(lme + 1000 * 1:5)
  expect_equal(shifted$models, fit$models)
  expect_equal(shifted$assignment, fit$assignment)
  expect_equal(shifted$bor, fit$bor)
  expect_equal(rowSums(fit$assignment), rep(1, 5))
  expect_s3_class(fit, "l1_model_bms")
  out_bms <- capture.output(ret_bms <- print(fit))
  expect_identical(ret_bms, fit)
  expect_true(any(grepl("<l1_model_bms>", out_bms, fixed = TRUE)))
  expect_true(any(grepl("BOR =", out_bms, fixed = TRUE)))
  expect_true(any(grepl("protected_exceedance", out_bms, fixed = TRUE)))
  # SPM12 spm_BMS(lme, [], 0), MATLAB R2024b. SPM stops at a 1e-3
  # change in Dirichlet counts; our tighter tolerance shifts the last digits.
  expect_equal(fit$models$alpha, c(4.55271348, 2.44728652), tolerance = 2e-4)
  expect_equal(fit$models$frequency, c(.65038764, .34961236), tolerance = 2e-4)
  expect_equal(fit$models$protected_exceedance, c(.61619086, .38380914), tolerance = 2e-4)
  expect_equal(fit$bor, .61693850, tolerance = 1e-6)
  tied <- l1_model_bms(cbind(a = 1:3, b = 1:3, c = 1:3))
  expect_equal(tied$models$protected_exceedance, rep(1/3, 3))
  expect_error(l1_model_bms(cbind(a = Inf, b = 1)), "finite")
})

test_that("mismatched grids, training rank and stale input paths fail closed", {
  root <- withr::local_tempdir()
  f <- comparison_fixture(root, subjects = "A", sessions = 1L)
  models <- c("base", "signal")
  wrong_mask <- file.path(root, "wrong.nii")
  RNifti::writeNifti(array(1L, c(3, 2, 2)), wrong_mask)
  expect_error(compare_l1_models(f$gpa, models, wrong_mask), "incompatible spatial geometry")
  dir <- get_output_directory(gpa = f$gpa, glm_software = "afni", id = "A", session = 1L, l1_model = "signal")
  file <- file.path(dir, "signal_bdm_setup.RData")
  env <- new.env()
  load(file, envir = env)
  env$d_obj$design_convolved$run_number4$rpe <- 0
  save(list = "d_obj", envir = env, file = file)
  expect_error(compare_l1_models(f$gpa, models, f$mask), "unestimable")
  f$gpa$run_data$run_nifti <- rev(f$gpa$run_data$run_nifti)
  expect_error(compare_l1_models(f$gpa, models, f$mask), "Cached BOLD paths")
})

test_that("filtering and repeated visits preserve predictive and evidence units", {
  f <- comparison_fixture(withr::local_tempdir(), subjects = "A", sessions = 1:2)
  m <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, high_pass_seconds = 24,
                         bms = "roi_mean", nested = TRUE)
  expect_equal(nrow(m$subject), 2L)
  expect_equal(m$nested$A[["1"]]$signal$df, c(1, 76))
  expect_equal(nrow(m$bms[["2"]]$assignment), 1L)
  expect_false(anyNA(m$subject$log_score))
  # Maps should still carry voxel data after saving and reloading the result.
  path <- tempfile(fileext = ".rds")
  saveRDS(m, path)
  restored <- readRDS(path)$maps$signal
  expect_equal(restored[1], m$maps$signal[1])
  output <- oro.nifti::writeNIfTI(restored, tempfile(), gzipped = FALSE)
  expect_equal(roi_image_geometry(output)$affine, roi_image_geometry(f$mask)$affine)
})

test_that("whitening respects censor gaps and partials out nuisance from BOLD and task", {
  set.seed(16)
  times <- c(1L, 3L, 4L, 7L, 8L, 9L)
  rho <- .5
  z <- cbind(1, times)
  x <- matrix(times + rnorm(6))
  y <- rnorm(6) + 10 * times
  values <- array(0, c(2L, 2L, 2L, 9L))
  values[1, 1, 1, times] <- y
  img <- RNifti::asNifti(values, internal = TRUE)
  stat <- comparison_image_stats(img, times, x, z, 1L, 1L, rho, FALSE)
  precision <- solve(rho ^ abs(outer(times, times, "-")))
  residual_precision <- precision - precision %*% z %*% solve(crossprod(z, precision %*% z)) %*% t(z) %*% precision
  expect_equal(unname(stat$xx), unname(crossprod(x, residual_precision %*% x)), tolerance = 1e-10)
  expect_equal(as.numeric(stat$xy), as.numeric(crossprod(x, residual_precision %*% y)), tolerance = 1e-10)
  expect_equal(stat$yy, as.numeric(crossprod(y, residual_precision %*% y)), tolerance = 1e-10)
})

test_that("l1_model_bms converges reliably with large N and weak evidence", {
  set.seed(123)
  lme <- matrix(rnorm(2000L * 3L, sd = 0.01), nrow = 2000L, ncol = 3L)
  colnames(lme) <- c("m1", "m2", "m3")
  fit <- l1_model_bms(lme)
  expect_equal(sum(fit$models$frequency), 1, tolerance = 1e-10)
  expect_equal(sum(fit$models$exceedance), 1, tolerance = 1e-8)
  expect_gt(fit$bor, 0.99)
})

test_that("parcel sorting, scale-invariant predictive R2, run_nifti_present, and factor exclusions work", {
  root <- withr::local_tempdir()
  f <- comparison_fixture(root, subjects = c("A", "B"), sessions = 1L)

  # Unsorted parcel IDs: parcel 5 appears before parcel 2 in voxel order.
  header <- RNifti::niftiHeader(f$mask)
  unsorted_mask <- file.path(root, "unsorted_atlas.nii")
  RNifti::writeNifti(RNifti::asNifti(array(c(5L, 5L, 2L, 0L), c(2, 2, 1)), reference = header), unsorted_mask)

  # Add a missing-NIfTI run row and a factor-typed excluded participant in subject_data.
  f$gpa$run_data$run_nifti_present <- TRUE
  missing_row <- f$gpa$run_data[1L, , drop = FALSE]
  missing_row$run_number <- 99L
  missing_row$run_nifti <- file.path(root, "does_not_exist.nii")
  missing_row$run_nifti_present <- FALSE
  f$gpa$run_data <- rbind(f$gpa$run_data, missing_row)
  f$gpa$subject_data <- rbind(
    data.frame(id = factor(c("A", "B", "C")), session = 1L, exclude_subject = c(FALSE, FALSE, TRUE))
  )

  expect_warning(
    m1 <- compare_l1_models(f$gpa, c("base", "signal"), unsorted_mask,
                            weighting = "parcel", bms = "roi_mean", bootstrap = 0L),
    "exclusion"
  )
  expect_equal(names(m1$bms), c("2", "5"))
  expect_equal(m1$exclusions$id, "C")
  expect_equal(row.names(m1$group), c("1", "2"))

  # Scale voxel 3 (parcel 2) by 100x; parcel-weighted predictive_r2 must remain invariant.
  for (img_path in unique(f$gpa$run_data$run_nifti[f$gpa$run_data$run_nifti_present])) {
    img <- RNifti::readNifti(img_path)
    img[1, 2, 1, ] <- img[1, 2, 1, ] * 100
    RNifti::writeNifti(img, img_path)
  }
  expect_warning(
    m2 <- compare_l1_models(f$gpa, c("base", "signal"), unsorted_mask,
                            weighting = "parcel", bms = "none", bootstrap = 0L),
    "exclusion"
  )
  expect_equal(m2$group$predictive_r2, m1$group$predictive_r2, tolerance = 1e-10)
  expect_equal(m2$group$delta, m1$group$delta, tolerance = 1e-10)
})

test_that("nested diagnostics distinguish genuine reparameterized nesting from near-nested designs", {
  root <- withr::local_tempdir()
  f <- comparison_fixture(root, subjects = "A", sessions = 1L)
  # Add a genuinely nested reparameterized model (cue + rpe, cue - rpe) and a
  # non-nested model whose first column is slightly perturbed from cue.
  f$gpa$l1_models$models$reparam <- list(regressors = c("sum_cr", "diff_cr"))
  f$gpa$l1_models$models$perturbed <- list(regressors = c("cue_near", "rpe"))
  base_dir <- get_output_directory(gpa = f$gpa, glm_software = "afni", id = "A", session = 1L, l1_model = "signal")
  env <- new.env()
  load(file.path(base_dir, "signal_bdm_setup.RData"), envir = env)
  for (rk in names(env$d_obj$design_convolved)) {
    dc <- env$d_obj$design_convolved[[rk]]
    dc$sum_cr <- dc$cue + dc$rpe
    dc$diff_cr <- dc$cue - dc$rpe
    dc$cue_near <- dc$cue + 1e-3 * dc$junk
    env$d_obj$design_convolved[[rk]] <- dc
  }
  for (nm in c("reparam", "perturbed")) {
    d <- get_output_directory(gpa = f$gpa, glm_software = "afni", id = "A", session = 1L, l1_model = nm)
    dir.create(d, recursive = TRUE)
    save(list = "d_obj", envir = env, file = file.path(d, paste0(nm, "_bdm_setup.RData")))
  }
  m <- compare_l1_models(f$gpa, c("base", "signal", "reparam", "perturbed"), f$mask,
                         nested = TRUE, bootstrap = 0L)
  expect_true(all(c("signal", "reparam") %in% names(m$nested$A[["1"]])))
  expect_false("perturbed" %in% names(m$nested$A[["1"]]))
  expect_equal(m$nested$A[["1"]]$reparam$delta_r2[1:3],
               m$nested$A[["1"]]$signal$delta_r2[1:3], tolerance = 1e-10)
})

test_that("MEDuSA REML noise estimation recovers AR(1), fast-TR AR(p) cascade, and heterogeneous strata", {
  set.seed(2026)
  sim_ar <- function(n_t, n_v, phi) {
    out <- matrix(0, n_t, n_v)
    for (j in seq_len(n_v)) out[, j] <- as.numeric(stats::arima.sim(list(ar = phi), n = n_t))
    out
  }

  # Exact gapped-clock AR(3) whitening matches explicit subset Toeplitz Cholesky.
  t_gap <- c(1L, 2L, 3L, 5L, 6L, 10L, 11L, 12L, 13L, 14L, 17L, 18L)
  ar_true <- c(0.65, 0.20, -0.30)
  ci <- l1_ar_cascade_info(ar_true, max_lag = max(t_gap))
  v_mat <- matrix(ci$acf[abs(outer(t_gap, t_gap, "-")) + 1L], length(t_gap), length(t_gap))
  x_mat <- matrix(rnorm(length(t_gap) * 3L), length(t_gap), 3L)
  expect_equal(l1_ar_whiten(x_mat, t_gap, ar_true, unit_marginal = TRUE),
               solve(t(chol(v_mat)), x_mat), tolerance = 1e-12)

  # Fast-TR AR(3) cascade recovery with censor gaps and strong evoked task signal.
  n_t <- 260L
  times <- setdiff(seq_len(n_t), c(40L, 41L, 130L, 200L))
  m <- length(times)
  z <- cbind(1, stats::poly(times, 2))
  task <- matrix(as.numeric(stats::filter(rnorm(n_t), rep(0.25, 4), sides = 1)), ncol = 1)
  task[is.na(task)] <- 0
  x_obs <- task[times, , drop = FALSE]
  y_ar3 <- sim_ar(n_t, 24L, ci$phi)[times, , drop = FALSE] + as.numeric(4 * x_obs)
  dinfo <- l1_ar_prepare_design(z, x_obs, times)

  est_ar3 <- l1_ar_estimate_run(function(idx) y_ar3[, idx, drop = FALSE], 24L, rep(1L, 24L),
                                dinfo, times, tr = 0.65, cascade = TRUE)
  expect_equal(length(est_ar3$strata), 1L)
  expect_equal(est_ar3$strata[[1L]]$rho, 0.65, tolerance = 0.12)
  est_phi <- l1_ar_cascade_info(est_ar3$strata[[1L]]$ar_vec)$phi
  expect_true(length(est_phi) >= 2L)
  expect_equal(est_phi[1:2], ci$phi[1:2], tolerance = 0.15)

  # Pure AR(1) collapses psi to 0 and recovers rho accurately.
  y_ar1 <- sim_ar(n_t, 24L, 0.60)[times, , drop = FALSE] + as.numeric(4 * x_obs)
  est_ar1 <- l1_ar_estimate_run(function(idx) y_ar1[, idx, drop = FALSE], 24L, rep(1L, 24L),
                                dinfo, times, tr = 2.0, cascade = TRUE)
  expect_equal(est_ar1$strata[[1L]]$rho, 0.60, tolerance = 0.08)
  expect_equal(est_ar1$strata[[1L]]$psi, rep(0, 4L))

  # Heterogeneous single-label mask splits into distinct low- and high-rho strata.
  y_het <- cbind(sim_ar(n_t, 16L, 0.10)[times, ], sim_ar(n_t, 16L, 0.75)[times, ])
  est_het <- l1_ar_estimate_run(function(idx) y_het[, idx, drop = FALSE], 32L, rep(1L, 32L),
                                dinfo, times, tr = 2.0, cascade = FALSE)
  rhos_het <- sort(vapply(est_het$strata, `[[`, numeric(1), "rho"))
  expect_gte(length(rhos_het), 2L)
  expect_lt(rhos_het[1L], 0.30)
  expect_gt(rhos_het[length(rhos_het)], 0.60)
})

test_that("compare_l1_models estimates per-stratum and ROI-mean rho end to end", {
  root <- withr::local_tempdir()
  set.seed(303)
  mask <- file.path(root, "atlas.nii")
  write_volume <- function(values, file) {
    header <- RNifti::niftiHeader(values)
    header$qform_code <- 1L
    header$pixdim[1:4] <- c(-1, 2, 2, 3)
    RNifti::writeNifti(RNifti::asNifti(values, reference = header), file)
  }
  # 12 voxels: parcel 1 (low rho = 0.10), parcel 2 (high rho = 0.70), plus 4 background voxels.
  write_volume(array(c(rep(1L, 6L), rep(2L, 6L), rep(0L, 4L)), c(4, 4, 1)), mask)
  specs <- list(base = "cue", signal = c("cue", "rpe"))
  runs <- c(1L, 2L)
  run_data <- data.frame(id = "S1", session = 1L, run_number = runs, exclude_run = FALSE,
                         stringsAsFactors = FALSE)
  gpa <- structure(list(glm_software = "afni", output_directory = root, lgr_threshold = "warn",
    subject_data = data.frame(id = "S1", session = 1L, stringsAsFactors = FALSE),
    run_data = run_data,
    l1_models = list(models = lapply(specs, function(x) list(regressors = x)))),
    class = "glm_pipeline_arguments")
  n <- 160L
  design_convolved <- list()
  images <- character(length(runs))
  for (i in seq_along(runs)) {
    image <- file.path(root, paste0("S1-1-", runs[i], ".nii"))
    images[i] <- image
    cue <- rnorm(n)
    rpe <- rnorm(n)
    y <- matrix(0, 16L, n)
    for (v in 1:6) y[v, ] <- as.numeric(stats::arima.sim(list(ar = 0.10), n = n)) + cue + 1.5 * rpe
    for (v in 7:12) y[v, ] <- as.numeric(stats::arima.sim(list(ar = 0.70), n = n)) + cue + 1.5 * rpe
    write_volume(array(y, c(4, 4, 1, n)), image)
    gpa$run_data$run_nifti[i] <- image
    design_convolved[[paste0("run_number", runs[i])]] <- data.frame(cue = cue, rpe = rpe)
  }
  d_obj <- list(design_convolved = design_convolved, run_nifti = images, runs_to_output = runs,
                run_volumes = rep(n, length(runs)), drop_volumes = 0L, tr = 2)
  for (model in names(specs)) {
    dir <- get_output_directory(gpa = gpa, glm_software = "afni", id = "S1", session = 1L, l1_model = model)
    dir.create(dir, recursive = TRUE)
    save(d_obj, file = file.path(dir, paste0(model, "_bdm_setup.RData")))
  }

  m_est <- compare_l1_models(gpa, c("base", "signal"), mask, rho = "estimate",
                             bms = "roi_mean", nested = TRUE, bootstrap = 0L)
  m_ar1 <- compare_l1_models(gpa, c("base", "signal"), mask, rho = "ar1",
                             bms = "roi_mean", nested = TRUE, bootstrap = 0L)
  expect_equal(m_est$group$model[1L], "signal")
  expect_equal(m_ar1$group$model[1L], "signal")
  noise_r1 <- m_est$audit$S1[["1"]]$runs[["1"]]$noise
  expect_equal(nrow(noise_r1), 2L)
  expect_lt(noise_r1$rho[noise_r1$parcel == 1], 0.30)
  expect_gt(noise_r1$rho[noise_r1$parcel == 2], 0.50)
  roi_r1 <- m_est$audit$S1[["1"]]$runs[["1"]]$roi_noise
  expect_equal(roi_r1$parcel, c(1, 2))
  expect_gt(roi_r1$rho[2L], roi_r1$rho[1L])
  expect_true("signal" %in% names(m_est$nested$S1[["1"]]))
})

test_that("Zellner-Siow, hyper-g/n, and MACS cvLME match direct reference formulas", {
  set.seed(41)
  n1 <- 25L; n2 <- 30L; n3 <- 20L; p <- 2L
  Xs <- list(matrix(rnorm(n1 * p), n1, p), matrix(rnorm(n2 * p), n2, p), matrix(rnorm(n3 * p), n3, p))
  beta_true <- cbind(c(2.0, -1.5), c(0.0, 0.0))
  ys <- lapply(Xs, function(X) X %*% beta_true + matrix(rnorm(nrow(X) * 2L, sd = 0.5), nrow(X), 2L))
  runs <- Map(function(X, Y) list(xx = crossprod(X), xy = crossprod(X, Y),
    yy = colSums(Y ^ 2), df = nrow(X), volumes = nrow(X)), Xs, ys)
  names(runs) <- paste0("r", 1:3)
  total <- Reduce(add_comparison_stats, runs)
  training <- lapply(seq_along(runs), function(i) Reduce(add_comparison_stats, runs[-i]))

  # 1. Exact MACS ME_GLM_NG + ME_GLM_NG_LME (Soch et al., 2016) verification
  macs_ng <- function(Y, X, m0, L0, a0, b0) {
    Ln <- crossprod(X) + L0
    mn <- solve(Ln, crossprod(X, Y) + L0 %*% m0)
    an <- a0 + nrow(X) / 2
    bn <- b0 + 0.5 * (colSums(Y ^ 2) + colSums(m0 * (L0 %*% m0)) - colSums(mn * (Ln %*% mn)))
    list(mn = mn, Ln = Ln, an = an, bn = bn)
  }
  macs_lme <- function(n, L0, a0, b0, Ln, an, bn) {
    -n / 2 * log(2 * pi) +
      0.5 * determinant(L0, logarithm = TRUE)$modulus[1L] -
      0.5 * determinant(Ln, logarithm = TRUE)$modulus[1L] +
      lgamma(an) - lgamma(a0) + a0 * log(b0) - an * log(bn)
  }
  X_all <- do.call(rbind, Xs); Y_all <- do.call(rbind, ys)
  post_all <- macs_ng(Y_all, X_all, matrix(0, p, 2L), matrix(0, p, p), 0, c(0, 0))
  oos_ref <- lapply(seq_along(Xs), function(s) {
    Xf <- do.call(rbind, Xs[-s]); Yf <- do.call(rbind, ys[-s])
    prior_s <- macs_ng(Yf, Xf, matrix(0, p, 2L), matrix(0, p, p), 0, c(0, 0))
    macs_lme(nrow(Xs[[s]]), prior_s$Ln, prior_s$an, prior_s$bn,
             post_all$Ln, post_all$an, post_all$bn)
  })
  cvlme_ref <- Reduce(`+`, oos_ref)

  sc_cv <- comparison_model_scores(runs, training, seq_len(p), total, total$df, evidence = "cvlme")
  for (s in seq_along(Xs)) {
    expect_equal(as.numeric(sc_cv$folds[[s]]$score), as.numeric(oos_ref[[s]]), tolerance = 1e-11)
  }
  expect_equal(as.numeric(sc_cv$evidence), as.numeric(cvlme_ref), tolerance = 1e-11)

  # 2. Direct stats::integrate verification for Zellner-Siow and hyper-g/n
  df_all <- total$df
  xx_all <- total$xx
  direct_mix_lml <- function(ev_type, xx, xy_vec, yy_val, df_val) {
    fn <- function(u) {
      vapply(u, function(ui) {
        g_val <- exp(ui)
        pr <- xx_all / g_val
        up <- chol(xx + pr)
        w <- forwardsolve(t(up), xy_vec)
        rss <- yy_val - sum(w ^ 2)
        lml <- lgamma(df_val / 2) - df_val / 2 * log(pi * rss) +
          sum(log(diag(chol(pr)))) - sum(log(diag(up)))
        lp <- if (ev_type == "zs") {
          0.5 * log(df_all / (2 * pi)) - 0.5 * ui - 0.5 * df_all * exp(-ui)
        } else {
          -log(2 * df_all) + ui - 1.5 * l1_log1p_exp(ui - log(df_all))
        }
        lml + lp
      }, numeric(1))
    }
    us <- seq(-14, 24, by = 0.5)
    m <- max(fn(us))
    m + log(stats::integrate(function(u) exp(pmax(fn(u) - m, -700)), -30, 45, rel.tol = 1e-10)$value)
  }

  for (ev_type in c("zs", "hyper_gn")) {
    sc_m <- comparison_model_scores(runs, training, seq_len(p), total, df_all, evidence = ev_type)
    full_ref_1 <- direct_mix_lml(ev_type, total$xx, total$xy[, 1L], total$yy[1L], total$df)
    tr1_ref_1 <- direct_mix_lml(ev_type, training[[1L]]$xx, training[[1L]]$xy[, 1L],
                                training[[1L]]$yy[1L], training[[1L]]$df)
    expect_equal(sc_m$evidence[1L], full_ref_1, tolerance = 1e-7)
    expect_equal(sc_m$folds[[1L]]$score[1L], full_ref_1 - tr1_ref_1, tolerance = 1e-7)
  }
})

test_that("compare_l1_models runs cleanly across uip, zs, hyper_gn, and cvlme modes", {
  f <- comparison_fixture(withr::local_tempdir())
  expect_error(compare_l1_models(f$gpa, c("base", "signal"), f$mask,
                                 evidence = "zs", g = 10, rho = 0), "only when evidence")
  for (ev in c("uip", "zs", "hyper_gn", "cvlme")) {
    m <- compare_l1_models(f$gpa, c("base", "copy", "signal", "noise"), f$mask,
                           evidence = ev, rho = 0, bms = "roi_mean", bootstrap = 0L)
    expect_equal(m$settings$evidence, ev)
    expect_equal(m$group$model[1L], "signal")
    expect_equal(m$subject$delta[m$subject$model == "copy"], c(0, 0), tolerance = 1e-11)
    expect_equal(as.numeric(m$bms[["1"]]$log_evidence[, "copy"]), c(0, 0), tolerance = 1e-11)
    if (ev == "uip") {
      expect_true(is.finite(m$audit$A[["1"]]$g))
    } else {
      expect_true(is.na(m$audit$A[["1"]]$g))
    }
  }
})

test_that("constant_voxels policies (drop, intersect, error) and coverage diagnostics work", {
  root <- withr::local_tempdir()
  f <- comparison_fixture(root, subjects = c("A", "B"), sessions = 1L)
  # Zero out voxel 2 (in parcel 1, which has voxels 1 and 2) in Participant A's run 4 only.
  img_a4 <- file.path(root, "A-1-4.nii")
  arr <- RNifti::readNifti(img_a4)
  arr[2, 1, 1, ] <- 0
  RNifti::writeNifti(arr, img_a4)

  # 1. "error" fails closed.
  expect_error(
    compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                      constant_voxels = "error", bootstrap = 0L),
    "Constant response inside the comparison mask"
  )

  # 2. "drop" (default) drops voxel 2 for Participant A only, keeps Participant B intact,
  #    recomputes ROI mean consistently across runs, and reports coverage & mask_audit.
  expect_warning(
    m_drop <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                                weighting = "parcel", bms = "roi_mean",
                                nested = TRUE, bootstrap = 0L),
    "mask_audit"
  )
  expect_equal(m_drop$settings$constant_voxels, "drop")
  expect_equal(m_drop$group$model[1L], "signal")
  expect_equal(as.numeric(m_drop$coverage)[1:3], c(1, 0.5, 1))
  expect_true(is.na(m_drop$coverage[4]))
  expect_equal(m_drop$mask_audit$complete_voxels, 2L)
  expect_equal(m_drop$mask_audit$retained_voxels, 3L)
  expect_equal(m_drop$mask_audit$participants$dropped_voxels[m_drop$mask_audit$participants$id == "A"], 1L)
  expect_equal(m_drop$mask_audit$participants$dropped_voxels[m_drop$mask_audit$participants$id == "B"], 0L)
  expect_true(all(is.finite(as.numeric(m_drop$maps$signal)[1:3])))
  expect_true(is.na(m_drop$nested$A[["1"]]$signal$delta_r2[2]))
  expect_true(is.finite(m_drop$nested$B[["1"]]$signal$delta_r2[2]))
  expect_equal(nrow(m_drop$bms[["1"]]$assignment), 2L)

  # Also verify voxelwise BMS with partial coverage.
  expect_warning(
    m_vox <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                               bms = "voxelwise", bootstrap = 0L),
    "mask_audit"
  )
  expect_true(all(is.finite(as.numeric(m_vox$bms$bor)[1:3])))

  # 3. "intersect" removes voxel 2 for ALL participants so group maps and group$delta match exactly.
  expect_warning(
    m_int <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                               weighting = "parcel", bms = "roi_mean",
                               constant_voxels = "intersect", bootstrap = 0L),
    "via intersection"
  )
  expect_equal(m_int$settings$constant_voxels, "intersect")
  expect_equal(as.numeric(m_int$coverage)[1:3], c(1, 0, 1))
  expect_true(is.na(m_int$maps$signal[2]))
  expect_equal(m_int$mask_audit$retained_voxels, 2L)
  expect_equal(m_int$mask_audit$dropped_voxels, 1L)
  expect_equal(weighted.mean(as.numeric(m_int$maps$signal)[c(1, 3)], c(0.5, 0.5)),
               m_int$group$delta[m_int$group$model == "signal"], tolerance = 1e-9)

  # 4. Non-finite (NaN) voxel is dropped cleanly under "drop" and rejected under "error".
  arr[2, 1, 1, 5L] <- NaN
  RNifti::writeNifti(arr, img_a4)
  expect_error(
    compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                      constant_voxels = "error", bootstrap = 0L),
    "Non-finite BOLD"
  )
  expect_warning(
    m_nan <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                               bms = "roi_mean", bootstrap = 0L),
    "mask_audit"
  )
  expect_equal(as.numeric(m_nan$coverage)[1:3], c(1, 0.5, 1))
})

test_that("C++ voxelwise RFX-BMS matches single-outcome BMS and handles partial NA coverage", {
  set.seed(88)
  ev_cube <- array(rnorm(25L * 4L * 12L), c(25L, 4L, 12L))
  ev_cube[c(2L, 9L, 17L), , 4L] <- NA_real_
  ev_cube[, , 7L] <- NA_real_
  res <- l1_bms_voxelwise_cpp(ev_cube)
  models <- paste0("m", 1:4)

  # Complete voxel
  f1 <- l1_model_bms(`colnames<-`(ev_cube[, , 1L], models))
  expect_equal(as.numeric(res$values[1L, , 1L]), f1$models$frequency, tolerance = 1e-12)
  expect_equal(as.numeric(res$values[1L, , 4L]), f1$models$exceedance, tolerance = 1e-12)
  expect_equal(as.numeric(res$values[1L, , 5L]), f1$models$protected_exceedance, tolerance = 1e-12)
  expect_equal(res$bor[1L], f1$bor, tolerance = 1e-12)

  # Partial-coverage voxel
  f4 <- l1_model_bms(`colnames<-`(ev_cube[-c(2L, 9L, 17L), , 4L], models))
  expect_equal(as.numeric(res$values[4L, , 5L]), f4$models$protected_exceedance, tolerance = 1e-12)
  expect_equal(res$bor[4L], f4$bor, tolerance = 1e-12)

  # All-NA voxel stays NA
  expect_true(all(is.na(res$values[7L, , ])))
  expect_true(is.na(res$bor[7L]))

  # Sharp large-N k=3 exceedance matches direct stats::integrate
  lme_sharp <- rbind(
    matrix(rep(c(10, 0, 0), 500L), ncol = 3L, byrow = TRUE),
    matrix(rep(c(0, 10, 0), 650L), ncol = 3L, byrow = TRUE),
    matrix(rep(c(0, 0, 10), 1L), ncol = 3L, byrow = TRUE)
  )
  colnames(lme_sharp) <- c("a", "b", "c")
  fs <- l1_model_bms(lme_sharp)
  expect_equal(sum(fs$models$exceedance), 1, tolerance = 1e-10)
  expect_gt(fs$models$exceedance[2L], 0.9999)
})

test_that("scale_runs handles already-scaled, demeaned, additive-offset, and multiplicative-gain BOLD safely", {
  # 1. Pure additive offset (+150*i in default fixture) is left untouched by "auto"
  f_add <- comparison_fixture(withr::local_tempdir(), sessions = 1L)
  m_add_auto <- compare_l1_models(f_add$gpa, c("base", "signal"), f_add$mask, rho = 0,
                                  bms = "roi_mean", bootstrap = 0L, scale_runs = "auto")
  m_add_none <- compare_l1_models(f_add$gpa, c("base", "signal"), f_add$mask, rho = 0,
                                  bms = "roi_mean", bootstrap = 0L, scale_runs = "none")
  expect_equal(m_add_auto$settings$scale_runs, "auto")
  expect_equal(m_add_auto$audit$A[["1"]]$scaling$applied, "none_additive_offset")
  expect_equal(m_add_auto$group$delta, m_add_none$group$delta, tolerance = 1e-12)
  expect_equal(m_add_auto$group$predictive_r2, m_add_none$group$predictive_r2, tolerance = 1e-12)

  # Helper to rewrite all runs in a fixture with a transform f(arr, run_idx)
  rewrite_runs <- function(gpa, fn) {
    for (r in seq_len(nrow(gpa$run_data))) {
      img <- gpa$run_data$run_nifti[r]
      rn <- gpa$run_data$run_number[r]
      arr <- as.array(RNifti::readNifti(img))
      hdr <- RNifti::niftiHeader(img)
      arr2 <- fn(arr, rn)
      RNifti::writeNifti(RNifti::asNifti(arr2, reference = hdr), img)
    }
  }

  # 2. Already-scaled BOLD (e.g., PSC ~ 100 across runs) is left untouched by "auto"
  f_psc <- comparison_fixture(withr::local_tempdir(), sessions = 1L)
  rewrite_runs(f_psc$gpa, function(arr, rn) {
    # Remove fixture's +150*i offset, center at 100 (PSC-like), preserving censor spike at t=3
    offset <- if (rn == 2L) 150 else 300
    out <- arr - offset + 100
    out[, , , 3L] <- 1e6
    out
  })
  m_psc_auto <- compare_l1_models(f_psc$gpa, c("base", "signal"), f_psc$mask, rho = 0,
                                  bootstrap = 0L, scale_runs = "auto")
  m_psc_none <- compare_l1_models(f_psc$gpa, c("base", "signal"), f_psc$mask, rho = 0,
                                  bootstrap = 0L, scale_runs = "none")
  expect_equal(m_psc_auto$audit$A[["1"]]$scaling$applied, "none_already_scaled")
  expect_equal(m_psc_auto$audit$A[["1"]]$scaling$runs$scale_factor, c(1, 1))
  expect_equal(m_psc_auto$group$delta, m_psc_none$group$delta, tolerance = 1e-12)

  # 3. Genuine multiplicative scanner gain shift (Run 4 scaled by 2.5x) is detected and corrected
  f_ref <- comparison_fixture(withr::local_tempdir(), sessions = 1L)
  rewrite_runs(f_ref$gpa, function(arr, rn) {
    offset <- if (rn == 2L) 150 else 300
    out <- (arr - offset) + 1000
    out[, , , 3L] <- 1e6
    out
  })
  m_ref <- compare_l1_models(f_ref$gpa, c("base", "signal"), f_ref$mask, rho = 0,
                             bms = "roi_mean", bootstrap = 0L, scale_runs = "none")

  f_gain <- comparison_fixture(withr::local_tempdir(), sessions = 1L)
  rewrite_runs(f_gain$gpa, function(arr, rn) {
    offset <- if (rn == 2L) 150 else 300
    gain <- if (rn == 2L) 1 else 2.5
    out <- gain * ((arr - offset) + 1000)
    out[, , , 3L] <- 1e6
    out
  })
  m_gain_none <- compare_l1_models(f_gain$gpa, c("base", "signal"), f_gain$mask, rho = 0,
                                   bms = "roi_mean", bootstrap = 0L, scale_runs = "none")
  m_gain_auto <- compare_l1_models(f_gain$gpa, c("base", "signal"), f_gain$mask, rho = 0,
                                   bms = "roi_mean", bootstrap = 0L, scale_runs = "auto")
  m_gain_gm <- compare_l1_models(f_gain$gpa, c("base", "signal"), f_gain$mask, rho = 0,
                                 bms = "roi_mean", bootstrap = 0L, scale_runs = "grand_mean")
  expect_equal(m_gain_auto$audit$A[["1"]]$scaling$applied, "auto_grand_mean")
  expect_equal(m_gain_gm$audit$A[["1"]]$scaling$applied, "grand_mean")
  # Auto and grand_mean both recover the unshifted reference scores almost identically,
  # and clearly beat unscaled scoring when a 2.5x gain shift is present.
  expect_equal(m_gain_auto$group$delta, m_ref$group$delta, tolerance = 1e-4)
  expect_equal(m_gain_gm$group$delta, m_ref$group$delta, tolerance = 1e-4)
  expect_equal(m_gain_auto$group$predictive_r2, m_ref$group$predictive_r2, tolerance = 1e-4)
  expect_gt(m_gain_auto$group$predictive_r2[m_gain_auto$group$model == "signal"],
            m_gain_none$group$predictive_r2[m_gain_none$group$model == "signal"] + 0.05)

  # 4. Demeaned / zero-mean BOLD is left untouched by "auto", and rejected by explicit "grand_mean" / "psc"
  f_zero <- comparison_fixture(withr::local_tempdir(), sessions = 1L)
  rewrite_runs(f_zero$gpa, function(arr, rn) {
    offset <- if (rn == 2L) 150 else 300
    out <- arr - offset
    out[, , , 3L] <- 1e6
    out
  })
  m_zero_auto <- compare_l1_models(f_zero$gpa, c("base", "signal"), f_zero$mask, rho = 0,
                                   bootstrap = 0L, scale_runs = "auto")
  expect_equal(m_zero_auto$audit$A[["1"]]$scaling$applied, "none_non_positive_baseline")
  expect_error(
    compare_l1_models(f_zero$gpa, c("base", "signal"), f_zero$mask, rho = 0,
                      bootstrap = 0L, scale_runs = "grand_mean"),
    "non-positive or appears demeaned"
  )
  expect_error(
    compare_l1_models(f_zero$gpa, c("base", "signal"), f_zero$mask, rho = 0,
                      bootstrap = 0L, scale_runs = "psc"),
    "non-positive or appears demeaned"
  )

  # 5. Explicit "psc" succeeds on positive-baseline BOLD and drops/errors on a single non-positive voxel
  m_psc_explicit <- compare_l1_models(f_gain$gpa, c("base", "signal"), f_gain$mask, rho = 0,
                                      bms = "roi_mean", bootstrap = 0L, scale_runs = "psc")
  expect_equal(m_psc_explicit$audit$A[["1"]]$scaling$applied, "psc")
  expect_equal(m_psc_explicit$group$delta, m_ref$group$delta, tolerance = 2e-3)

  # Make voxel 2 have negative mean in A's run 4 while still having non-zero variance
  img_a4 <- f_ref$gpa$run_data$run_nifti[f_ref$gpa$run_data$id == "A" & f_ref$gpa$run_data$run_number == 4L]
  arr_a4 <- as.array(RNifti::readNifti(img_a4))
  arr_a4[2, 1, 1, -3L] <- arr_a4[2, 1, 1, -3L] - 1010
  RNifti::writeNifti(RNifti::asNifti(arr_a4, reference = RNifti::niftiHeader(img_a4)), img_a4)
  expect_error(
    compare_l1_models(f_ref$gpa, c("base", "signal"), f_ref$mask, rho = 0,
                      bootstrap = 0L, scale_runs = "psc", constant_voxels = "error"),
    "Non-positive voxel baseline"
  )
  expect_warning(
    m_psc_drop <- compare_l1_models(f_ref$gpa, c("base", "signal"), f_ref$mask, rho = 0,
                                    bootstrap = 0L, scale_runs = "psc", constant_voxels = "drop"),
    "mask_audit"
  )
  expect_equal(as.numeric(m_psc_drop$coverage)[1:3], c(1, 0.5, 1))
  expect_warning(
    m_psc_int <- compare_l1_models(f_ref$gpa, c("base", "signal"), f_ref$mask, rho = 0,
                                   bootstrap = 0L, scale_runs = "psc", constant_voxels = "intersect"),
    "via intersection"
  )
  expect_equal(as.numeric(m_psc_int$coverage)[1:3], c(1, 0, 1))
})

test_that("print() and summary() methods format l1_model_comparison objects cleanly", {
  f <- comparison_fixture(withr::local_tempdir(), sessions = 1L)
  m_roi <- compare_l1_models(f$gpa, c("base", "signal", "noise"), f$mask,
                             weighting = "parcel", bms = "roi_mean",
                             nested = TRUE, bootstrap = 20L)

  out_print <- capture.output(ret_print <- print(m_roi))
  expect_identical(ret_print, m_roi)
  expect_true(any(grepl("<l1_model_comparison>", out_print, fixed = TRUE)))
  expect_true(any(grepl("Group ranking", out_print, fixed = TRUE)))
  expect_true(any(grepl("BMS \\(roi_mean\\)", out_print)))
  expect_true(any(grepl("signal", out_print, fixed = TRUE)))

  s_roi <- summary(m_roi)
  expect_s3_class(s_roi, "summary.l1_model_comparison")
  expect_equal(s_roi$overview$n_participants, 2L)
  expect_equal(s_roi$overview$n_visits, 2L)
  expect_true(is.data.frame(s_roi$subject_wins))
  expect_equal(sum(s_roi$subject_wins$wins), 2L)
  expect_true(is.list(s_roi$noise))
  expect_true(is.finite(s_roi$noise$rho_median))
  expect_true(is.data.frame(s_roi$scaling))
  expect_true(is.data.frame(s_roi$bms))
  expect_equal(nrow(s_roi$bms), 2L)

  out_sum <- capture.output(ret_sum <- print(s_roi))
  expect_identical(ret_sum, s_roi)
  expect_true(any(grepl("Level-1 Model Comparison Summary", out_sum, fixed = TRUE)))
  expect_true(any(grepl("win_rate", out_sum, fixed = TRUE)))
  expect_true(any(grepl("Run scaling across visits:", out_sum, fixed = TRUE)))
  expect_true(any(grepl("Temporal autocorrelation", out_sum, fixed = TRUE)))
  expect_true(any(grepl("Random-effects BMS \\(roi_mean\\):", out_sum)))

  # Voxelwise BMS + bms = "none" summaries
  m_vox <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                             bms = "voxelwise", bootstrap = 0L)
  s_vox <- summary(m_vox)
  out_vox <- capture.output(print(s_vox))
  expect_true(any(grepl("Random-effects BMS \\(voxelwise", out_vox)))
  expect_true(is.list(s_vox$bms))
  expect_equal(s_vox$bms$finite_voxels, 3L)

  m_none <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                              bms = "none", bootstrap = 0L)
  out_none <- capture.output(print(m_none))
  expect_false(any(grepl("^BMS ", out_none)))
  expect_null(summary(m_none)$bms)
})

test_that("participant-level parallelism (ncores > 1) matches sequential execution exactly", {
  f <- comparison_fixture(withr::local_tempdir(), subjects = c("A", "B", "C", "D"), sessions = 1:2)
  old_dt <- data.table::getDTthreads()
  old_omp <- Sys.getenv("OMP_NUM_THREADS", unset = NA_character_)

  set.seed(123)
  m1 <- compare_l1_models(f$gpa, c("base", "signal", "noise"), f$mask,
                          weighting = "parcel", bms = "roi_mean", evidence = "zs",
                          nested = TRUE, bootstrap = 40L, ncores = 1L)
  set.seed(123)
  m2 <- compare_l1_models(f$gpa, c("base", "signal", "noise"), f$mask,
                          weighting = "parcel", bms = "roi_mean", evidence = "zs",
                          nested = TRUE, bootstrap = 40L, ncores = 2L)

  expect_equal(m1$settings$ncores, 1L)
  expect_equal(m2$settings$ncores, 2L)
  expect_equal(m2$group, m1$group, tolerance = 1e-12)
  expect_equal(m2$subject, m1$subject, tolerance = 1e-12)
  expect_equal(m2$folds, m1$folds, tolerance = 1e-12)
  expect_equal(m2$mask_audit, m1$mask_audit)
  expect_equal(as.numeric(m2$maps$signal), as.numeric(m1$maps$signal), tolerance = 1e-12)
  expect_equal(m2$bms[["1"]]$models, m1$bms[["1"]]$models, tolerance = 1e-12)
  expect_equal(m2$bms[["2"]]$assignment, m1$bms[["2"]]$assignment, tolerance = 1e-12)
  expect_equal(data.table::getDTthreads(), old_dt)
  expect_equal(Sys.getenv("OMP_NUM_THREADS", unset = NA_character_), old_omp)

  # Parallel constant_voxels = "intersect" pre-scan + scoring matches sequential
  img_b <- f$gpa$run_data$run_nifti[
    f$gpa$run_data$id == "B" & f$gpa$run_data$session == 1L & f$gpa$run_data$run_number == 4L
  ]
  arr_b <- as.array(RNifti::readNifti(img_b))
  arr_b[2, 1, 1, ] <- 0
  RNifti::writeNifti(RNifti::asNifti(arr_b, reference = RNifti::niftiHeader(img_b)), img_b)

  expect_warning(
    mi1 <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                             constant_voxels = "intersect", bootstrap = 0L, ncores = 1L),
    "via intersection"
  )
  expect_warning(
    mi2 <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                             constant_voxels = "intersect", bootstrap = 0L, ncores = 2L),
    "via intersection"
  )
  expect_equal(mi2$group, mi1$group, tolerance = 1e-12)
  expect_equal(as.numeric(mi2$coverage), as.numeric(mi1$coverage))
  expect_equal(mi2$mask_audit, mi1$mask_audit)

  # Parallel error handling (on_error = "stop" and "exclude") matches sequential
  f_err <- comparison_fixture(withr::local_tempdir(), subjects = c("A", "B", "C", "D"), sessions = 1L)
  bad_dir <- get_output_directory(gpa = f_err$gpa, glm_software = "afni", id = "C", session = 1L, l1_model = "base")
  unlink(file.path(bad_dir, "base_bdm_setup.RData"))
  expect_error(
    compare_l1_models(f_err$gpa, c("base", "signal"), f_err$mask, rho = 0,
                      on_error = "stop", bootstrap = 0L, ncores = 2L),
    "Participant C, session 1: Missing L1 design cache"
  )
  expect_warning(
    me1 <- compare_l1_models(f_err$gpa, c("base", "signal"), f_err$mask, rho = 0,
                             on_error = "exclude", bootstrap = 0L, ncores = 1L),
    "exclusion"
  )
  expect_warning(
    me2 <- compare_l1_models(f_err$gpa, c("base", "signal"), f_err$mask, rho = 0,
                             on_error = "exclude", bootstrap = 0L, ncores = 2L),
    "exclusion"
  )
  expect_equal(me2$exclusions, me1$exclusions)
  expect_equal(me2$group, me1$group, tolerance = 1e-12)
  expect_equal(me2$subject, me1$subject, tolerance = 1e-12)

  # Parallel chunked voxelwise BMS matches single-core C++ BMS identically
  set.seed(404)
  n_sub <- 12L; k <- 3L; n_vox <- 2200L
  ev_sub <- lapply(seq_len(n_sub), function(i) {
    list("1" = list(evidence = matrix(rnorm(n_vox * k), nrow = n_vox, ncol = k)))
  })
  names(ev_sub) <- paste0("S", seq_len(n_sub))
  as_vec <- function(x) x
  p1 <- comparison_population(ev_sub, "voxelwise", 1L, n_vox, c("m1", "m2", "m3"), as_vec, ncores = 1L)
  p2 <- comparison_population(ev_sub, "voxelwise", 1L, n_vox, c("m1", "m2", "m3"), as_vec, ncores = 2L)
  expect_equal(p2$bor, p1$bor, tolerance = 1e-12)
  expect_equal(p2$protected_exceedance$m2, p1$protected_exceedance$m2, tolerance = 1e-12)
  expect_equal(p2$frequency$m1, p1$frequency$m1, tolerance = 1e-12)
})

test_that("multi-backend gpa selection and allow_bdm_refit for standard FSL and SPM work cleanly", {
  # 1. Multi-backend gpa (fsl + afni) with caches stored under the first backend (fsl),
  #    matching setup_l1_models()'s ensure_l1_output_dir() behavior.
  root <- withr::local_tempdir()
  f <- comparison_fixture(root, sessions = 1L)
  f$gpa$glm_software <- c("fsl", "afni")
  f$gpa$use_preconvolve <- TRUE
  f$gpa$output_locations <- list(
    feat_l1_directory = file.path("{gpa$output_directory}", "feat_l1", "sub-{id}", "ses-{session}", "{l1_model}"),
    afni_l1_directory = file.path("{gpa$output_directory}", "afni_l1", "sub-{id}", "ses-{session}", "{l1_model}"),
    spm_l1_directory = file.path("{gpa$output_directory}", "spm_l1", "sub-{id}", "ses-{session}", "{l1_model}")
  )
  # Move BDM caches from afni_l1 to feat_l1 (first backend in glm_software)
  for (id in c("A", "B")) {
    for (m in c("base", "signal")) {
      src_dir <- get_output_directory(gpa = f$gpa, glm_software = "afni", id = id, session = 1L, l1_model = m)
      dst_dir <- get_output_directory(gpa = f$gpa, glm_software = "fsl", id = id, session = 1L, l1_model = m)
      dir.create(dst_dir, recursive = TRUE)
      file.rename(file.path(src_dir, paste0(m, "_bdm_setup.RData")),
                  file.path(dst_dir, paste0(m, "_bdm_setup.RData")))
    }
  }

  # With two compatible backends and backend = NULL, require explicit selection
  expect_error(
    compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0, bootstrap = 0L),
    "Multiple compatible L1 backends"
  )
  # Selecting backend = "afni" finds the shared BDM cache under primary backend "fsl"
  m_afni <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                              bootstrap = 0L, backend = "afni")
  expect_equal(m_afni$settings$backend, "afni")
  expect_false(m_afni$settings$bdm_refit)
  expect_equal(m_afni$group$model[1L], "signal")

  # Selecting an unconfigured backend errors explicitly
  expect_error(
    compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0, bootstrap = 0L, backend = "spm"),
    "not configured for candidate model"
  )

  # When use_preconvolve = FALSE on c("fsl", "afni"), backend = NULL auto-selects the unique compatible "afni"
  f$gpa$use_preconvolve <- FALSE
  m_auto <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0, bootstrap = 0L)
  expect_equal(m_auto$settings$backend, "afni")
  expect_equal(m_auto$group, m_afni$group, tolerance = 1e-12)

  # 2. Standard (non-preconvolved) FSL requires allow_bdm_refit = TRUE
  f$gpa$glm_software <- "fsl"
  expect_error(
    compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0, bootstrap = 0L),
    "allow_bdm_refit = TRUE"
  )
  m_fsl_refit <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0,
                                   censor_column = "afni_censor_file",
                                   bootstrap = 0L, allow_bdm_refit = TRUE)
  expect_equal(m_fsl_refit$settings$backend, "fsl")
  expect_true(m_fsl_refit$settings$bdm_refit)
  expect_equal(m_fsl_refit$group, m_afni$group, tolerance = 1e-12)
  expect_true(any(grepl("fsl \\(bdm_refit\\)", capture.output(print(summary(m_fsl_refit))))))

  # 3. Separate-session SPM requires allow_bdm_refit = TRUE; pooled SPM is always rejected
  f_spm <- comparison_fixture(withr::local_tempdir(), sessions = 1L)
  f_spm$gpa$glm_software <- "spm"
  f_spm$gpa$output_locations <- list(
    spm_l1_directory = file.path("{gpa$output_directory}", "spm_l1", "sub-{id}", "ses-{session}", "{l1_model}")
  )
  for (id in c("A", "B")) {
    for (m in c("base", "signal")) {
      src_dir <- get_output_directory(gpa = f_spm$gpa, glm_software = "afni", id = id, session = 1L, l1_model = m)
      dst_dir <- get_output_directory(gpa = f_spm$gpa, glm_software = "spm", id = id, session = 1L, l1_model = m)
      dir.create(dst_dir, recursive = TRUE)
      file.rename(file.path(src_dir, paste0(m, "_bdm_setup.RData")),
                  file.path(dst_dir, paste0(m, "_bdm_setup.RData")))
    }
  }
  expect_error(
    compare_l1_models(f_spm$gpa, c("base", "signal"), f_spm$mask, rho = 0, bootstrap = 0L),
    "allow_bdm_refit = TRUE"
  )
  m_spm <- compare_l1_models(f_spm$gpa, c("base", "signal"), f_spm$mask, rho = 0,
                             censor_column = "afni_censor_file",
                             bootstrap = 0L, allow_bdm_refit = TRUE)
  expect_equal(m_spm$settings$backend, "spm")
  expect_true(m_spm$settings$bdm_refit)
  expect_equal(m_spm$group$model[1L], "signal")
  expect_equal(m_spm$group, m_afni$group, tolerance = 1e-12)

  f_spm$gpa$glm_settings <- list(spm = list(l1_session_mode = "pooled"))
  expect_error(
    compare_l1_models(f_spm$gpa, c("base", "signal"), f_spm$mask, rho = 0,
                      bootstrap = 0L, allow_bdm_refit = TRUE),
    "Pooled-session SPM"
  )
})

test_that("runs dropped during L1 setup (e.g., missing events) align cleanly and preserve censor mapping", {
  root <- withr::local_tempdir()
  f <- comparison_fixture(root, sessions = 1L, runs = c(1L, 2L, 3L))
  f$gpa$run_data$run_nifti_present <- TRUE

  # Give run 2 a completely different censor vector (censors vol 10 instead of vol 3) so
  # mis-indexing metadata[[censor_column]][i] after dropping run 2 would fail loudly on the 1e6 artifact at vol 3!
  a_run2_censor <- f$gpa$run_data$afni_censor_file[
    f$gpa$run_data$id == "A" & f$gpa$run_data$run_number == 2L
  ]
  utils::write.table(as.integer(seq_len(45L) != 10L), a_run2_censor,
                     row.names = FALSE, col.names = FALSE)

  # Simulate drop_runs_without_events() having dropped run 2 for Participant A in ALL candidate caches
  for (m in c("base", "signal")) {
    dir <- get_output_directory(gpa = f$gpa, glm_software = "afni", id = "A", session = 1L, l1_model = m)
    cache_file <- file.path(dir, paste0(m, "_bdm_setup.RData"))
    env <- new.env(parent = emptyenv())
    load(cache_file, envir = env)
    keep <- env$d_obj$runs_to_output != 2L
    env$d_obj$runs_to_output <- env$d_obj$runs_to_output[keep]
    env$d_obj$run_nifti <- env$d_obj$run_nifti[keep]
    env$d_obj$run_volumes <- env$d_obj$run_volumes[keep]
    env$d_obj$design_convolved <- env$d_obj$design_convolved[names(env$d_obj$design_convolved) != "run_number2"]
    mr_df <- f$gpa$run_data[f$gpa$run_data$id == "A" & f$gpa$run_data$run_number != 2L, , drop = FALSE]
    d_obj <- env$d_obj
    save(d_obj, mr_df, file = cache_file)
  }

  m_drop_run <- compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0, bootstrap = 0L)
  expect_equal(m_drop_run$group$model[1L], "signal")
  expect_equal(names(m_drop_run$audit$A[["1"]]$runs), c("1", "3"))
  expect_equal(m_drop_run$audit$A[["1"]]$dropped_runs, 2L)
  expect_equal(length(m_drop_run$audit$B[["1"]]$dropped_runs), 0L)
  # Run 3 must still have used run 3's censor file (excluding vol 3, NOT vol 10)
  expect_equal(m_drop_run$audit$A[["1"]]$runs[["3"]]$volumes, (1:45)[-3])
  expect_equal(summary(m_drop_run)$overview$n_dropped_runs, 1L)
  expect_true(any(grepl("absent from BDM caches", capture.output(print(summary(m_drop_run))))))

  # If only ONE candidate cache dropped run 2, fail closed instead of comparing mismatched run sets
  dir_b <- get_output_directory(gpa = f$gpa, glm_software = "afni", id = "B", session = 1L, l1_model = "base")
  cache_b <- file.path(dir_b, "base_bdm_setup.RData")
  env_b <- new.env(parent = emptyenv())
  load(cache_b, envir = env_b)
  keep_b <- env_b$d_obj$runs_to_output != 2L
  env_b$d_obj$runs_to_output <- env_b$d_obj$runs_to_output[keep_b]
  env_b$d_obj$run_nifti <- env_b$d_obj$run_nifti[keep_b]
  env_b$d_obj$run_volumes <- env_b$d_obj$run_volumes[keep_b]
  env_b$d_obj$design_convolved <- env_b$d_obj$design_convolved[names(env_b$d_obj$design_convolved) != "run_number2"]
  d_obj <- env_b$d_obj
  save(d_obj, file = cache_b)

  expect_error(
    compare_l1_models(f$gpa, c("base", "signal"), f$mask, rho = 0, bootstrap = 0L),
    "different retained runs"
  )
})

test_that("heteroscedastic GLS precision weighting matches exact multivariate-t density, WLS F-test, and Jacobian scale invariance", {
  set.seed(2026)
  n_r <- c(18L, 22L, 16L)
  p <- 3L
  w_true <- c(2.0, 0.5, 0.25) # intentionally NOT unit-geometric-mean to test exact Jacobian
  xs <- lapply(n_r, function(n) matrix(rnorm(n * p), nrow = n, ncol = p))
  beta_true <- c(1.2, -0.8, 0.9)
  ys <- Map(function(x, w) x %*% beta_true + rnorm(nrow(x), sd = 1 / sqrt(w)), xs, as.list(w_true))

  make_runs <- function(weights) {
    Map(function(x, y, w) {
      n <- nrow(x)
      list(xx = w * crossprod(x), xy = w * crossprod(x, y), yy = w * sum(y ^ 2),
           df = n, volumes = n, log_jac = 0.5 * n * log(w))
    }, xs, ys, as.list(weights))
  }

  # 1. Exact agreement with analytical heteroscedastic multivariate-t predictive density on every fold
  runs_w <- make_runs(w_true)
  total_w <- Reduce(add_comparison_stats, runs_w)
  train_w <- lapply(seq_along(runs_w), function(f) Reduce(add_comparison_stats, runs_w[-f]))
  g_val <- sum(n_r)
  sc_uip <- comparison_model_scores(runs_w, train_w, 1:p, total_w, g_val,
                                    nested = TRUE, evidence = "uip", run_weights = w_true)

  prior <- total_w$xx / g_val
  for (f in seq_along(runs_w)) {
    v_mat <- solve(prior + train_w[[f]]$xx)
    beta_hat <- v_mat %*% train_w[[f]]$xy
    df_tr <- train_w[[f]]$df
    s2_tr <- (train_w[[f]]$yy - crossprod(train_w[[f]]$xy, beta_hat))[1L] / df_tr
    xf <- xs[[f]]; yf <- ys[[f]]; nf <- nrow(xf)
    cov_f <- s2_tr * (diag(nf) / w_true[f] + xf %*% v_mat %*% t(xf))
    err_f <- yf - xf %*% beta_hat
    log_pred_exact <- lgamma((df_tr + nf) / 2) - lgamma(df_tr / 2) -
      0.5 * nf * log(df_tr * pi) -
      0.5 * as.numeric(determinant(cov_f, logarithm = TRUE)$modulus) -
      0.5 * (df_tr + nf) * log1p(as.numeric(crossprod(err_f, solve(cov_f, err_f))) / df_tr)
    expect_equal(as.numeric(sc_uip$folds[[f]]$score), log_pred_exact, tolerance = 1e-11)
    # Unweighted squared prediction error matches ||y_f - X_f beta_hat||^2 exactly
    expect_equal(as.numeric(sc_uip$folds[[f]]$error), sum(err_f ^ 2), tolerance = 1e-12)
  }

  # 2. Exact invariance of log predictive scores and log evidence under arbitrary constant rescaling
  #    w' = c * w across ALL four evidence formulations (proves Jacobian + RSS math is exact).
  c_scale <- 7.3
  runs_scaled <- make_runs(c_scale * w_true)
  total_scaled <- Reduce(add_comparison_stats, runs_scaled)
  train_scaled <- lapply(seq_along(runs_scaled), function(f) Reduce(add_comparison_stats, runs_scaled[-f]))
  for (ev in c("uip", "zs", "hyper_gn", "cvlme")) {
    s1 <- comparison_model_scores(runs_w, train_w, 1:p, total_w, g_val,
                                  evidence = ev, run_weights = w_true)
    s2 <- comparison_model_scores(runs_scaled, train_scaled, 1:p, total_scaled, g_val,
                                  evidence = ev, run_weights = c_scale * w_true)
    expect_equal(s2$evidence, s1$evidence, tolerance = 1e-10)
    for (f in seq_along(runs_w)) {
      expect_equal(s2$folds[[f]]$score, s1$folds[[f]]$score, tolerance = 1e-10)
      expect_equal(s2$folds[[f]]$error, s1$folds[[f]]$error, tolerance = 1e-11)
    }
  }

  # 3. Exact agreement of nested WLS partial F and delta_r2 with stats::lm(..., weights = ...)
  sc_ref <- comparison_model_scores(runs_w, train_w, 1:1, total_w, g_val,
                                    nested = TRUE, evidence = "uip", run_weights = w_true)
  x_all <- do.call(rbind, xs)
  y_all <- as.numeric(do.call(rbind, ys))
  w_all <- rep(w_true, times = n_r)
  lm_ref <- stats::lm(y_all ~ 0 + x_all[, 1, drop = FALSE], weights = w_all)
  lm_full <- stats::lm(y_all ~ 0 + x_all, weights = w_all)
  an <- stats::anova(lm_ref, lm_full)
  extra <- p - 1L
  res_df <- sum(n_r) - p
  gain <- sc_ref$rss - sc_uip$rss
  partial_f <- (gain / extra) / (sc_uip$rss / res_df)
  expect_equal(as.numeric(partial_f), an$F[2L], tolerance = 1e-11)
  expect_equal(as.numeric(gain / total_w$yy),
               (sum(w_all * stats::resid(lm_ref) ^ 2) - sum(w_all * stats::resid(lm_full) ^ 2)) / sum(w_all * y_all ^ 2),
               tolerance = 1e-12)
})

test_that("run_variance = 'auto' recovers true heteroscedastic weights, beats equal weighting, and stays untouched on homoscedastic/gain-shifted data", {
  # Build a 20-voxel (5x4x1), 4-run fixture with strong static voxel-to-voxel noise heterogeneity
  # and a 4x noise SD (16x variance) spike in Run 4 while keeping baseline (1000) and slopes constant.
  build_hetero_fixture <- function(root, run_noise_sd = c(1, 1, 1, 4), run_gain = c(1, 1, 1, 1)) {
    set.seed(314)
    dims <- c(5L, 4L, 1L)
    n_vox <- prod(dims)
    mask <- file.path(root, "mask20.nii")
    write_vol <- function(values, file) {
      hdr <- RNifti::niftiHeader(values)
      hdr$qform_code <- 1L
      hdr$pixdim[1:4] <- c(-1, 2, 2, 3)
      RNifti::writeNifti(RNifti::asNifti(values, reference = hdr), file)
    }
    write_vol(array(rep(c(1L, 2L), each = 10L), dims), mask)
    specs <- list(base = "cue", signal = c("cue", "rpe"), noise = c("cue", "junk"))
    runs <- 1:4
    subjects <- c("S1", "S2")
    run_data <- expand.grid(id = subjects, session = 1L, run_number = runs, stringsAsFactors = FALSE)
    run_data$exclude_run <- FALSE
    gpa <- structure(list(glm_software = "afni", output_directory = root, lgr_threshold = "warn",
      subject_data = unique(run_data[c("id", "session")]), run_data = run_data,
      l1_models = list(models = lapply(specs, function(x) list(regressors = x)))),
      class = "glm_pipeline_arguments")
    n <- 65L
    # Static voxel-to-voxel noise SD heterogeneity (0.5 to 3.0) across the 20 voxels
    vox_base_sd <- seq(0.5, 3.0, length.out = n_vox)
    for (id in subjects) {
      design_convolved <- list()
      images <- character(length(runs))
      for (i in seq_along(runs)) {
        img <- file.path(root, paste0(id, "-1-", runs[i], ".nii"))
        images[i] <- img
        cue <- rnorm(n); rpe <- rnorm(n); junk <- rnorm(n)
        x <- data.frame(cue = cue, rpe = rpe, junk = junk)
        eps <- matrix(rnorm(n_vox * n), nrow = n_vox)
        eps <- sweep(eps, 1L, vox_base_sd * run_noise_sd[i], "*")
        sig_mat <- outer(rep(1.0, n_vox), cue) + outer(rep(1.2, n_vox), rpe)
        y <- run_gain[i] * (1000 + sig_mat + eps)
        write_vol(array(y, c(dims, n)), img)
        row <- gpa$run_data$id == id & gpa$run_data$run_number == runs[i]
        gpa$run_data$run_nifti[row] <- img
        design_convolved[[paste0("run_number", runs[i])]] <- x
      }
      d_obj <- list(design_convolved = design_convolved, run_nifti = images, runs_to_output = runs,
                    run_volumes = rep(n, length(runs)), drop_volumes = 0L, tr = 1)
      for (model in names(specs)) {
        dir <- get_output_directory(gpa = gpa, glm_software = "afni", id = id, session = 1L, l1_model = model)
        dir.create(dir, recursive = TRUE)
        save(d_obj, file = file.path(dir, paste0(model, "_bdm_setup.RData")))
      }
    }
    list(gpa = gpa, mask = mask)
  }

  # 1. Strong pure heteroscedasticity in Run 4 (SD 4x => variance 16x), baseline and slopes unchanged
  fh <- build_hetero_fixture(withr::local_tempdir(), run_noise_sd = c(1, 1, 1, 4))
  m_auto <- compare_l1_models(fh$gpa, c("base", "signal", "noise"), fh$mask, rho = 0,
                              bms = "roi_mean", nested = TRUE, bootstrap = 0L,
                              run_variance = "auto")
  m_eq <- compare_l1_models(fh$gpa, c("base", "signal", "noise"), fh$mask, rho = 0,
                            bms = "roi_mean", nested = TRUE, bootstrap = 0L,
                            run_variance = "equal")

  expect_equal(m_auto$settings$run_variance, "auto")
  # Pure noise inflation must NOT trigger scale_runs = "auto" (baseline median unchanged)
  expect_equal(m_auto$audit$S1[["1"]]$scaling$applied, "none_already_scaled")
  # run_variance = "auto" detects the 16x variance inflation and recovers weights accurately
  v_aud <- m_auto$audit$S1[["1"]]$variance
  expect_equal(v_aud$applied, "auto_weighted")
  expect_gt(v_aud$shrinkage, 0.95)
  ratio_est <- v_aud$runs$weight[1L] / v_aud$runs$weight[4L]
  expect_gt(ratio_est, 10)
  expect_lt(ratio_est, 25)
  # Unit geometric mean normalization across df: sum(df * log(w)) == 0
  expect_equal(sum(log(v_aud$runs$weight)), 0, tolerance = 1e-12)

  # Weighted GLS strictly beats equal weighting on BOTH held-out delta and predictive_r2
  # (especially on clean folds 1-3, where equal weighting is corrupted by noisy Run 4!)
  expect_gt(m_auto$group$delta[m_auto$group$model == "signal"],
            m_eq$group$delta[m_eq$group$model == "signal"])
  expect_gt(m_auto$group$predictive_r2[m_auto$group$model == "signal"],
            m_eq$group$predictive_r2[m_eq$group$model == "signal"])
  clean_auto <- m_auto$folds[m_auto$folds$model == "signal" & m_auto$folds$fold %in% c("1", "2", "3"), ]
  clean_eq <- m_eq$folds[m_eq$folds$model == "signal" & m_eq$folds$fold %in% c("1", "2", "3"), ]
  expect_gt(mean(clean_auto$predictive_r2), mean(clean_eq$predictive_r2) + 0.01)

  # Also check summary() reports run variance weighting
  s_auto <- summary(m_auto)
  expect_true(is.data.frame(s_auto$variance))
  expect_true(any(grepl("Run variance weighting across visits: auto_weighted",
                        capture.output(print(s_auto)))))

  # Also works cleanly across zs, hyper_gn, and cvlme
  for (ev in c("zs", "hyper_gn", "cvlme")) {
    mev_auto <- compare_l1_models(fh$gpa, c("base", "signal"), fh$mask, rho = 0,
                                  evidence = ev, bootstrap = 0L, run_variance = "auto")
    mev_eq <- compare_l1_models(fh$gpa, c("base", "signal"), fh$mask, rho = 0,
                                evidence = ev, bootstrap = 0L, run_variance = "equal")
    expect_gt(mev_auto$group$delta[mev_auto$group$model == "signal"],
              mev_eq$group$delta[mev_eq$group$model == "signal"])
  }

  # 2. Homoscedastic runs: run_variance = "auto" stays strictly equal (bit-for-bit identical to "equal")
  f_hom <- build_hetero_fixture(withr::local_tempdir(), run_noise_sd = c(1, 1, 1, 1))
  m_hom_auto <- compare_l1_models(f_hom$gpa, c("base", "signal"), f_hom$mask, rho = 0,
                                  bootstrap = 0L, run_variance = "auto")
  m_hom_eq <- compare_l1_models(f_hom$gpa, c("base", "signal"), f_hom$mask, rho = 0,
                                bootstrap = 0L, run_variance = "equal")
  expect_equal(m_hom_auto$audit$S1[["1"]]$variance$applied, "auto_equal")
  expect_equal(m_hom_auto$audit$S1[["1"]]$variance$runs$weight, rep(1, 4))
  expect_equal(m_hom_auto$group, m_hom_eq$group, tolerance = 1e-12)

  # 3. Orthogonality with scale_runs: a pure 2.5x multiplicative gain shift on Run 4 is fixed by
  #    scale_runs = "auto" BEFORE variance estimation, leaving run_variance = "auto" at auto_equal!
  f_gain <- build_hetero_fixture(withr::local_tempdir(), run_noise_sd = c(1, 1, 1, 1),
                                 run_gain = c(1, 1, 1, 2.5))
  m_gain <- compare_l1_models(f_gain$gpa, c("base", "signal"), f_gain$mask, rho = 0,
                              bootstrap = 0L, scale_runs = "auto", run_variance = "auto")
  expect_equal(m_gain$audit$S1[["1"]]$scaling$applied, "auto_grand_mean")
  expect_equal(m_gain$audit$S1[["1"]]$variance$applied, "auto_equal")
  expect_equal(m_gain$group$delta, m_hom_eq$group$delta, tolerance = 1e-4)

  # 4. Regression check: predictive_r2 stays finite when a middle voxel is dropped under constant_voxels = "drop"
  img_s1_r1 <- f_hom$gpa$run_data$run_nifti[f_hom$gpa$run_data$id == "S1" & f_hom$gpa$run_data$run_number == 1L]
  arr_drop <- as.array(RNifti::readNifti(img_s1_r1))
  arr_drop[2, 1, 1, ] <- 0
  RNifti::writeNifti(RNifti::asNifti(arr_drop, reference = RNifti::niftiHeader(img_s1_r1)), img_s1_r1)
  expect_warning(
    m_drop_r2 <- compare_l1_models(f_hom$gpa, c("base", "signal"), f_hom$mask, rho = 0,
                                   constant_voxels = "drop", bootstrap = 0L),
    "mask_audit"
  )
  expect_true(all(is.finite(m_drop_r2$folds$predictive_r2)))
  expect_true(all(is.finite(m_drop_r2$group$predictive_r2)))
})
