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
