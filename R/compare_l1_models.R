#' Compare first-level task designs within and across participants
#'
#' Score named pipeline-convolved task designs on held-out BOLD runs. Fits use
#' shared task coefficients within each visit and separate nuisance terms in
#' each run. The required inputs are the BDM caches from L1 setup and original
#' run images. This is a common refit, independent of native engine estimation.
#'
#' @param gpa Pipeline configuration after L1 setup.
#' @param l1_model_names At least two distinct model names.
#' @param mask_file Path to a prespecified 3D NIfTI on the BOLD grid. Positive
#'   integer values identify parcels, zero is background.
#' @param reference Model for paired differences and nested diagnostics.
#' @param weighting Average over voxels or give each nonempty parcel equal weight.
#' @param bms Optional random-effects analysis of full-data log evidence for
#'   each parcel-mean time series or each voxel. Default disables BMS.
#' @param rho Temporal autocorrelation handling, common across candidate models
#'   within each run and noise stratum. Default \code{"estimate"} uses MEDuSA's
#'   fast two-pass pooled REML \code{AR(1) x AR(q)} cascade (automatically
#'   collapsing to \code{AR(1)} when higher-order residual PACFs are negligible).
#'   Use \code{"ar1"} for pooled REML \code{AR(1)} only, or supply a prespecified
#'   numeric scalar strictly between -1 and 1 (e.g., \code{0} for independent
#'   errors after nuisance adjustment).
#' @param drift Nonnegative polynomial drift degree, including a run intercept.
#' @param high_pass_seconds Optional cosine high-pass cutoff period in seconds.
#'   Slower components enter the common run nuisance design.
#' @param censor_column Optional run_data column of binary censor files (one
#'   means retain). Uses the configured AFNI column when applicable.
#' @param nested Include within-visit incremental R-squared and partial F maps for
#'   candidates whose task column space strictly contains the reference.
#' @param evidence Bayesian prior and model-evidence formulation. \code{"uip"}
#'   (default) uses Zellner's g-prior with fixed \code{g} (unit-information prior
#'   \code{g = df} by default) and full-data log marginal likelihood for BMS.
#'   \code{"zs"} integrates out \code{g} under the Zellner-Siow Cauchy mixture
#'   \code{g ~ InvGamma(1/2, df/2)} (Liang et al., 2008). \code{"hyper_gn"} uses
#'   the Liang et al. (2008) hyper-g/n prior (\code{a = 3}). \code{"cvlme"} uses
#'   the Soch et al. (2016) MACS cross-validated log model evidence with a
#'   non-informative Normal-Gamma base prior, summing held-out fold log model
#'   evidences for \code{cvBMS}.
#' @param g Positive multiplier in Zellner's g-prior when \code{evidence = "uip"}.
#'   Default is the visit's nuisance-adjusted observation count. The prior uses
#'   only the design.
#' @param single_run_gap Optional positive number of central volumes to omit
#'   when splitting a single-run visit into two blocks. Default requires two runs.
#' @param bootstrap Number of paired participant bootstrap samples for percentile
#'   intervals. Use set.seed() for reproducibility. Zero disables intervals.
#' @param constant_voxels Policy for voxels inside \code{mask_file} that are
#'   constant (zero post-nuisance variance) or non-finite in a run.
#'   \code{"drop"} (default) drops invalid voxels within each visit while keeping
#'   all candidate models paired on the same valid voxels, renormalizing parcel
#'   weights over valid voxels, and reporting group voxel coverage in
#'   \code{$coverage} and \code{$mask_audit}. \code{"intersect"} pre-scans
#'   eligible runs and restricts the entire comparison (including
#'   \code{bms = "roi_mean"}) to the common intersection of voxels valid across
#'   every run of every included participant. \code{"error"} fails closed at the
#'   first constant or non-finite voxel.
#' @param scale_runs Multiplicative BOLD run scaling applied before noise
#'   estimation and model scoring. \code{"auto"} (default) checks whether runs
#'   within a visit share a common positive scale; already-scaled data (e.g.,
#'   percent signal change or grand-mean normalized), demeaned/zero-mean BOLD,
#'   and pure additive run offsets are left untouched, while genuine
#'   multiplicative scanner gain shifts across runs (where both baseline median
#'   and high-frequency noise SD shift together) are aligned to the visit's
#'   median run intensity. \code{"none"} disables scaling. \code{"grand_mean"}
#'   rescales each run's positive mask median to 10,000 (FEAT-style), and
#'   \code{"psc"} rescales each positive-baseline voxel in each run to mean 100
#'   (percent signal change). Explicit \code{"grand_mean"} and \code{"psc"} fail
#'   closed if BOLD baselines appear demeaned or non-positive.
#' @param run_variance Cross-run heteroscedasticity handling within each visit.
#'   \code{"auto"} (default) estimates each run's relative residual variance from
#'   the common whitened union of candidate task designs (pooled across valid
#'   mask voxels as the median per-voxel log-variance ratio with positive-part
#'   Empirical-Bayes shrinkage toward homoscedasticity) and applies
#'   inverse-variance GLS precision weights (\eqn{\sigma_r^2 = \sigma^2 / w_r},
#'   normalized so \eqn{\prod_r w_r^{\mathrm{df}_r / \sum \mathrm{df}} = 1} with
#'   exact fold Jacobians \eqn{\frac{1}{2}\mathrm{df}_f \log w_f}) whenever the
#'   shrunk run-to-run variance ratio is at least 1.15; homoscedastic visits
#'   remain equally weighted. \code{"weighted"} always applies the shrunk
#'   inverse-variance precision weights, and \code{"equal"} enforces equal
#'   run variance (\eqn{w_r = 1}).
#' @param on_error Stop at incomplete input (default) or exclude the participant
#'   and record the failed visit and reason for every candidate.
#' @param backend Optional L1 backend name (\code{"afni"}, \code{"fsl"}, or
#'   \code{"spm"}) to select when \code{gpa} is configured with multiple L1
#'   backends. When \code{NULL} (default), automatically selects the unique
#'   shared compatible backend and errors if multiple compatible backends are
#'   configured or none are shared.
#' @param allow_bdm_refit Logical; if \code{FALSE} (default), requires an AFNI
#'   or preconvolved FSL (\code{gpa$use_preconvolve = TRUE}) L1 backend whose
#'   native engine uses the exact pipeline-convolved BDM regressors. Set to
#'   \code{TRUE} to opt in to scoring non-preconvolved FSL or separate-session
#'   SPM pipelines using their saved pipeline-convolved BDM designs
#'   (\code{d_obj$design_convolved}) as a common refit (pooled-session SPM
#'   setups remain unsupported).
#' @param ncores Number of parallel CPU workers for participant-level scoring
#'   (and \code{constant_voxels = "intersect"} pre-scanning / large voxelwise
#'   BMS). Default \code{1L} runs sequentially. Values greater than 1 use
#'   load-balanced forked workers (\code{parallel::mclapply}) on Unix/macOS and
#'   PSOCK workers on Windows while capping BLAS/OpenMP and \code{data.table}
#'   threads to 1 per worker to avoid thread oversubscription. Results and
#'   ordering are identical to \code{ncores = 1L}.
#' @return A list of fold, subject and group tables, group mean predictive
#'   difference NIfTIs (nats per retained volume), a voxel coverage NIfTI
#'   (\code{$coverage}), mask coverage diagnostics (\code{$mask_audit}), nested
#'   within-visit diagnostic maps, optional BMS results, exclusions and scoring
#'   settings. Positive deltas favor the named candidate. plot() displays paired
#'   participant differences.
#' @examples
#' \dontrun{
#' comparison <- compare_l1_models(gpa, c("clock", "clock_rpe"), "striatum.nii.gz",
#'                                 bms = "roi_mean")
#' comparison$group
#' plot(comparison)
#' }
#' @export
compare_l1_models <- function(gpa, l1_model_names, mask_file, reference = l1_model_names[1L],
                              weighting = c("voxel", "parcel"), bms = c("none", "roi_mean", "voxelwise"),
                              evidence = c("uip", "zs", "hyper_gn", "cvlme"),
                              rho = "estimate", drift = 1L, censor_column = NULL, g = NULL,
                              single_run_gap = NULL, bootstrap = 2000L, nested = FALSE, high_pass_seconds = NULL,
                              constant_voxels = c("drop", "intersect", "error"),
                              scale_runs = c("auto", "none", "grand_mean", "psc"),
                              run_variance = c("auto", "weighted", "equal"),
                              on_error = c("stop", "exclude"),
                              backend = NULL,
                              allow_bdm_refit = FALSE,
                              ncores = 1L) {
  weighting <- match.arg(weighting)
  bms <- match.arg(bms)
  evidence <- match.arg(evidence)
  constant_voxels <- match.arg(constant_voxels)
  scale_runs <- match.arg(scale_runs)
  run_variance <- match.arg(run_variance)
  on_error <- match.arg(on_error)
  checkmate::assert_flag(allow_bdm_refit)
  checkmate::assert_int(ncores, lower = 1L)
  ncores <- as.integer(ncores)
  models <- l1_model_names
  checkmate::assert_class(gpa, "glm_pipeline_arguments")
  checkmate::assert_character(models, min.len = 2L, any.missing = FALSE, unique = TRUE)
  checkmate::assert_subset(models, names(gpa$l1_models$models))
  checkmate::assert_choice(reference, models)
  checkmate::assert_count(bootstrap)
  checkmate::assert_number(high_pass_seconds, lower = .Machine$double.eps, finite = TRUE, null.ok = TRUE)
  checkmate::assert_flag(nested)
  checkmate::assert_count(drift)
  checkmate::assert_count(single_run_gap, positive = TRUE, null.ok = TRUE)
  if (is.character(rho)) {
    checkmate::assert_string(rho)
    rho <- match.arg(rho, c("estimate", "ar1"))
  } else {
    checkmate::assert_number(rho, lower = -1, upper = 1)
    if (abs(rho) == 1) stop("rho must be strictly between -1 and 1.")
  }
  checkmate::assert_number(g, lower = .Machine$double.eps, finite = TRUE, null.ok = TRUE)
  if (!is.null(g) && evidence != "uip") {
    stop("Numeric g applies only when evidence = \"uip\".")
  }
  resolved_backend <- comparison_resolve_backend(gpa, models, backend = backend,
                                                 allow_bdm_refit = allow_bdm_refit)
  backend <- resolved_backend$backend
  model_backends <- resolved_backend$model_backends
  bdm_refit <- resolved_backend$bdm_refit
  if (is.null(censor_column) && backend == "afni") {
    configured <- afni_glm_settings(gpa)$censor_column
    if (configured %in% names(gpa$run_data)) censor_column <- configured
  }
  if (!is.null(censor_column)) checkmate::assert_choice(censor_column, names(gpa$run_data))

  checkmate::assert_file_exists(mask_file)
  mask <- RNifti::readNifti(mask_file)
  geometry <- roi_image_geometry(mask_file)
  if (length(dim(mask)) > 3L || geometry$volumes != 1L || any(!is.finite(mask) | mask < 0 | mask != floor(mask))) {
    stop("Supply a finite, nonnegative, integer-valued 3D mask.")
  }
  positions <- which(mask > 0)
  if (!length(positions)) stop("Comparison mask is empty.")
  orig_positions <- positions
  orig_labels <- as.numeric(mask[positions])
  orig_parcels <- sort(unique(orig_labels))
  build_target <- function(pos, lab) {
    par <- sort(unique(lab))
    idx <- match(lab, par)
    wts <- if (weighting == "voxel") rep(1 / length(lab), length(lab)) else {
      1 / (length(par) * tabulate(idx)[idx])
    }
    list(path = normalizePath(mask_file), geometry = geometry, positions = pos,
         labels = lab, parcels = par, weights = wts)
  }
  target <- build_target(orig_positions, orig_labels)
  header <- RNifti::niftiHeader(mask_file)
  # oro.nifti keeps geometry and values serializable together in an RDS.
  spatial_fields <- c("xyzt_units", "qform_code", "sform_code", "quatern_b", "quatern_c",
    "quatern_d", "qoffset_x", "qoffset_y", "qoffset_z", "srow_x", "srow_y", "srow_z")
  as_map <- function(values, pos = target$positions) {
    volume <- array(NA_real_, geometry$dim)
    volume[pos] <- values
    map <- oro.nifti::nifti(volume, datatype = 64L)
    map@pixdim <- header$pixdim  # includes the qform handedness
    for (field in spatial_fields) methods::slot(map, field) <- header[[field]]
    methods::validObject(map)
    map
  }
  visits <- unique(as.data.frame(gpa$subject_data)[, c("id", "session", intersect(
    "exclude_subject", names(gpa$subject_data))), drop = FALSE])
  visits <- visits[!is.na(visits$id) & !is.na(visits$session), , drop = FALSE]
  excluded <- data.frame(id = character(), session = integer(), reason = character())
  if (!is.null(visits$exclude_subject)) {
    skip <- !visits$exclude_subject %in% FALSE
    if (any(skip)) {
      excluded <- data.frame(id = as.character(visits$id[skip]), session = visits$session[skip],
        reason = "Excluded in subject_data", row.names = NULL)
    }
    visits <- visits[!skip, , drop = FALSE]
  }

  # Under constant_voxels = "intersect", pre-scan eligible visits to restrict
  # the mask to voxels that are finite and non-constant across every run/visit.
  pre_valid <- list()
  common_valid <- rep(TRUE, length(orig_positions))
  eligible_ids <- unique(as.character(visits$id))
  sessions_by_id <- split(visits$session, as.character(visits$id))
  if (constant_voxels == "intersect") {
    scan_out <- comparison_par_lapply(
      eligible_ids, comparison_scan_participant, ncores = ncores,
      sessions_by_id = sessions_by_id, gpa = gpa, models = models, backend = backend,
      model_backends = model_backends, target = target, drift = drift,
      censor_column = censor_column, single_run_gap = single_run_gap,
      high_pass_seconds = high_pass_seconds, scale_runs = scale_runs
    )
    kept_ids <- character(0)
    for (item in scan_out) {
      if (!isTRUE(item$ok)) {
        if (on_error == "stop") stop("Participant ", item$id, ", session ", item$session, ": ", item$reason, call. = FALSE)
        excluded <- rbind(excluded, data.frame(id = item$id, session = item$session, reason = item$reason))
      } else {
        pre_valid[[item$id]] <- item$p_valid
        kept_ids <- c(kept_ids, item$id)
        for (vv in item$p_valid) common_valid <- common_valid & vv
      }
    }
    if (!length(kept_ids)) {
      stop("No complete participants. ", paste(unique(excluded$reason), collapse = "; "))
    }
    if (!any(common_valid)) {
      stop("No common valid (non-constant, finite) voxels remain across participants.")
    }
    eligible_ids <- kept_ids
    target <- build_target(orig_positions[common_valid], orig_labels[common_valid])
  }

  visit_policy <- if (constant_voxels == "intersect") "drop" else constant_voxels
  score_out <- comparison_par_lapply(
    eligible_ids, comparison_score_participant, ncores = ncores,
    sessions_by_id = sessions_by_id, gpa = gpa, models = models, backend = backend,
    model_backends = model_backends, target = target, rho = rho, drift = drift,
    censor_column = censor_column, single_run_gap = single_run_gap, g = g, bms = bms,
    reference = reference, nested = nested, high_pass_seconds = high_pass_seconds,
    evidence_method = evidence, constant_voxels = visit_policy,
    weighting = weighting, scale_runs = scale_runs, run_variance = run_variance
  )
  results <- list()
  for (item in score_out) {
    if (!isTRUE(item$ok)) {
      if (on_error == "stop") stop("Participant ", item$id, ", session ", item$session, ": ", item$reason, call. = FALSE)
      excluded <- rbind(excluded, data.frame(id = item$id, session = item$session, reason = item$reason))
    } else {
      results[[item$id]] <- item$visits
    }
  }
  if (!length(results)) stop("No complete participants. ", paste(unique(excluded$reason), collapse = "; "))
  if (nrow(excluded)) warning(nrow(excluded), " exclusion record(s); see $exclusions.", call. = FALSE)

  mask_info <- comparison_mask_audit(results, orig_positions, orig_labels, orig_parcels,
                                     constant_voxels, common_valid, pre_valid, as_map)
  if (constant_voxels == "intersect" && mask_info$audit$dropped_voxels > 0L) {
    n_empty <- sum(mask_info$audit$parcels$retained_voxels == 0L)
    warning("Dropped ", mask_info$audit$dropped_voxels, " of ", mask_info$audit$mask_voxels,
            " mask voxel(s) via intersection",
            if (n_empty > 0L) paste0(" (", n_empty, " parcel(s) empty)"),
            "; see $mask_audit and $coverage.", call. = FALSE)
  } else if (constant_voxels == "drop" && any(mask_info$audit$participants$dropped_voxels > 0L)) {
    n_aff <- sum(mask_info$audit$participants$dropped_voxels > 0L)
    warning("Dropped constant or non-finite mask voxels in ", n_aff, " visit(s) (",
            mask_info$audit$complete_voxels, " of ", mask_info$audit$mask_voxels,
            " voxels complete across all participants); see $mask_audit and $coverage.",
            call. = FALSE)
  }

  all_visits <- do.call(c, unname(results))
  folds <- do.call(rbind, lapply(all_visits, "[[", "folds"))
  row.names(folds) <- NULL
  summaries <- comparison_summaries(folds, models, reference, names(results), bootstrap)
  maps <- lapply(stats::setNames(models, models), function(m) {
    p_mat <- do.call(cbind, lapply(results, function(p_visits) {
      d_mat <- do.call(cbind, lapply(p_visits, function(v) v$deltas[[m]]))
      v_vol <- vapply(p_visits, "[[", numeric(1), "volumes")
      fin <- is.finite(d_mat)
      denom <- as.numeric(fin %*% v_vol)
      d_zero <- ifelse(fin, d_mat, 0)
      out <- rep(NA_real_, nrow(d_mat))
      ok <- denom > 0
      out[ok] <- rowSums(d_zero[ok, , drop = FALSE]) / denom[ok]
      out
    }))
    fin_p <- is.finite(p_mat)
    n_p <- rowSums(fin_p)
    p_zero <- ifelse(fin_p, p_mat, 0)
    out <- rep(NA_real_, nrow(p_mat))
    ok <- n_p > 0
    out[ok] <- rowSums(p_zero[ok, , drop = FALSE]) / n_p[ok]
    as_map(out)
  })
  nested_maps <- if (nested) lapply(results, function(p_visits) lapply(p_visits, function(v) {
    lapply(v$nested, function(d) list(delta_r2 = as_map(d$delta_r2), partial_f = as_map(d$partial_f), df = d$df))
  }))
  population <- if (bms != "none") {
    comparison_population(results, bms, target$parcels, length(target$positions), models, as_map, ncores = ncores)
  }
  structure(list(group = summaries$group, subject = summaries$subject, folds = folds,
    maps = maps, coverage = mask_info$coverage, mask_audit = mask_info$audit,
    nested = nested_maps, bms = population, exclusions = excluded,
    audit = lapply(results, function(p_visits) lapply(p_visits, "[[", "audit")),
    settings = list(reference = reference, weighting = weighting, mask = target$path, backend = backend,
      allow_bdm_refit = allow_bdm_refit, bdm_refit = bdm_refit,
      bms = bms, evidence = evidence, rho = rho, drift = drift, high_pass_seconds = high_pass_seconds,
      g = g, nested = nested, bootstrap = bootstrap, censor_column = censor_column,
      single_run_gap = single_run_gap, constant_voxels = constant_voxels, scale_runs = scale_runs,
      run_variance = run_variance, ncores = ncores)),
    class = "l1_model_comparison")
}

#' @param x An \code{l1_model_comparison} (or \code{summary.l1_model_comparison}) object.
#' @param object An \code{l1_model_comparison} object returned by \code{compare_l1_models()}.
#' @param digits Number of decimal digits for formatted numeric output.
#' @param ... Unused; included for S3 generic compatibility.
#' @rdname compare_l1_models
#' @export
plot.l1_model_comparison <- function(x, ...) {
  plot_data <- x$subject
  plot_data$model <- factor(plot_data$model, levels = x$group$model)
  ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$model, y = .data$delta, group = .data$id)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
    ggplot2::geom_line(alpha = .4) + ggplot2::geom_point() +
    ggplot2::labs(x = "Level-1 model", y = paste("Nats per volume relative to", x$settings$reference))
}

#' @rdname compare_l1_models
#' @export
print.l1_model_comparison <- function(x, digits = 4L, ...) {
  checkmate::assert_count(digits)
  n_models <- nrow(x$group)
  n_sub <- length(x$audit)
  n_folds <- nrow(x$folds)
  s <- x$settings
  cat(sprintf("<l1_model_comparison> %d models | %d participant(s) | %d fold row(s)\n",
              n_models, n_sub, n_folds))
  cat(sprintf("  reference: %s | evidence: %s | rho: %s | scale_runs: %s | run_variance: %s | weighting: %s\n",
              s$reference, s$evidence %||% "uip", as.character(s$rho),
              s$scale_runs %||% "none", s$run_variance %||% "equal", s$weighting))
  if (!is.null(x$mask_audit)) {
    ma <- x$mask_audit
    cat(sprintf("  mask: %d/%d complete voxels (%d retained, policy: %s) | exclusions: %d\n",
                ma$complete_voxels, ma$mask_voxels, ma$retained_voxels, ma$policy, nrow(x$exclusions)))
  } else {
    cat(sprintf("  exclusions: %d\n", nrow(x$exclusions)))
  }
  cat(sprintf("Group ranking (nats per volume relative to %s):\n", s$reference))
  tbl <- x$group[, c("model", "participants", "delta", "lower", "upper", "predictive_r2"), drop = FALSE]
  num_cols <- c("delta", "lower", "upper", "predictive_r2")
  for (col in num_cols) tbl[[col]] <- round(tbl[[col]], digits)
  print(tbl, row.names = FALSE)
  if (!is.null(x$bms)) {
    if (identical(s$bms, "roi_mean")) {
      cat(sprintf("BMS (roi_mean): %d parcel(s) -- see summary(x) or x$bms\n", length(x$bms)))
    } else if (identical(s$bms, "voxelwise")) {
      n_bms <- sum(is.finite(as.numeric(x$bms$bor)))
      cat(sprintf("BMS (voxelwise): %d finite voxel(s) -- see summary(x) or x$bms\n", n_bms))
    }
  }
  invisible(x)
}

#' @rdname compare_l1_models
#' @export
summary.l1_model_comparison <- function(object, ...) {
  s <- object$settings
  models <- object$group$model
  n_sub <- length(object$audit)
  n_visits <- sum(lengths(object$audit))

  # Per-participant win counts on held-out predictive score.
  subj <- object$subject
  ids <- unique(subj$id)
  winners <- vapply(ids, function(id) {
    rows <- subj[subj$id == id, , drop = FALSE]
    rows$model[which.max(rows$score)]
  }, character(1))
  win_counts <- vapply(models, function(m) sum(winners == m), integer(1))
  subject_wins <- data.frame(
    model = models,
    wins = unname(win_counts),
    win_rate = unname(win_counts) / max(1L, length(ids)),
    row.names = NULL
  )

  # Noise parameter summary across all runs/strata.
  noise_tables <- unlist(lapply(object$audit, function(p_visits) {
    unlist(lapply(p_visits, function(v) lapply(v$runs, `[[`, "noise")), recursive = FALSE)
  }), recursive = FALSE)
  noise_df <- if (length(noise_tables)) do.call(rbind, Filter(Negate(is.null), noise_tables)) else NULL
  noise_summary <- if (!is.null(noise_df) && nrow(noise_df)) {
    has_psi <- rowSums(abs(as.matrix(noise_df[, c("psi1", "psi2", "psi3", "psi4"), drop = FALSE]))) > 1e-10
    list(
      strata = nrow(noise_df),
      rho_median = stats::median(noise_df$rho, na.rm = TRUE),
      rho_range = range(noise_df$rho, na.rm = TRUE),
      pct_with_psi = 100 * mean(has_psi, na.rm = TRUE)
    )
  } else NULL

  # Run scaling and cross-run variance weighting summaries across visits.
  scale_applied <- unlist(lapply(object$audit, function(p_visits) {
    vapply(p_visits, function(v) v$scaling$applied %||% "none", character(1))
  }), use.names = FALSE)
  scaling_summary <- if (length(scale_applied)) {
    tab <- table(scale_applied)
    data.frame(applied = names(tab), visits = as.integer(tab), row.names = NULL)
  } else NULL

  var_applied <- unlist(lapply(object$audit, function(p_visits) {
    vapply(p_visits, function(v) v$variance$applied %||% "equal", character(1))
  }), use.names = FALSE)
  variance_summary <- if (length(var_applied)) {
    tab <- table(var_applied)
    data.frame(applied = names(tab), visits = as.integer(tab), row.names = NULL)
  } else NULL

  # BMS summary.
  bms_summary <- NULL
  if (!is.null(object$bms)) {
    if (identical(s$bms, "roi_mean")) {
      bms_summary <- do.call(rbind, lapply(names(object$bms), function(p_name) {
        fit <- object$bms[[p_name]]
        if (is.null(fit)) {
          return(data.frame(parcel = p_name, top_model = NA_character_, frequency = NA_real_,
            protected_exceedance = NA_real_, bor = NA_real_, participants = 0L, row.names = NULL))
        }
        top <- which.max(fit$models$protected_exceedance)
        data.frame(
          parcel = p_name,
          top_model = fit$models$model[top],
          frequency = fit$models$frequency[top],
          protected_exceedance = fit$models$protected_exceedance[top],
          bor = fit$bor,
          participants = nrow(fit$assignment),
          row.names = NULL
        )
      }))
    } else if (identical(s$bms, "voxelwise")) {
      bor_vals <- as.numeric(object$bms$bor)
      ok <- is.finite(bor_vals)
      pxp_mat <- do.call(cbind, lapply(models, function(m) as.numeric(object$bms$protected_exceedance[[m]])[ok]))
      freq_mat <- do.call(cbind, lapply(models, function(m) as.numeric(object$bms$frequency[[m]])[ok]))
      top_idx <- if (nrow(pxp_mat)) max.col(pxp_mat, ties.method = "first") else integer(0)
      bms_tbl <- data.frame(
        model = models,
        mean_frequency = if (nrow(freq_mat)) colMeans(freq_mat) else rep(NA_real_, length(models)),
        mean_pxp = if (nrow(pxp_mat)) colMeans(pxp_mat) else rep(NA_real_, length(models)),
        voxels_top_pxp = vapply(seq_along(models), function(mi) sum(top_idx == mi), integer(1)),
        voxels_pxp_gt_95 = if (nrow(pxp_mat)) colSums(pxp_mat > 0.95) else rep(0L, length(models)),
        row.names = NULL
      )
      bms_summary <- list(
        models = bms_tbl,
        finite_voxels = sum(ok),
        median_bor = if (any(ok)) stats::median(bor_vals[ok]) else NA_real_,
        min_bor = if (any(ok)) min(bor_vals[ok]) else NA_real_
      )
    }
  }

  n_dropped_runs <- sum(unlist(lapply(object$audit, function(p_visits) {
    vapply(p_visits, function(v) length(v$dropped_runs %||% integer(0)), integer(1))
  }), use.names = FALSE))

  structure(list(
    overview = list(n_models = length(models), n_participants = n_sub, n_visits = n_visits,
                    n_folds = nrow(object$folds), n_exclusions = nrow(object$exclusions),
                    n_dropped_runs = n_dropped_runs, settings = s),
    group = object$group,
    subject_wins = subject_wins,
    noise = noise_summary,
    scaling = scaling_summary,
    variance = variance_summary,
    mask = object$mask_audit,
    bms = bms_summary,
    exclusions = object$exclusions
  ), class = "summary.l1_model_comparison")
}

#' @rdname compare_l1_models
#' @export
print.summary.l1_model_comparison <- function(x, digits = 4L, ...) {
  checkmate::assert_count(digits)
  ov <- x$overview
  s <- ov$settings
  cat(sprintf("Level-1 Model Comparison Summary (%d models, %d participant(s), %d visit(s), %d fold row(s))\n",
              ov$n_models, ov$n_participants, ov$n_visits, ov$n_folds))
  cat(sprintf("  reference: %s | backend: %s%s | evidence: %s | rho: %s | scale_runs: %s | weighting: %s | constant_voxels: %s\n",
              s$reference, s$backend %||% "unknown",
              if (isTRUE(s$bdm_refit)) " (bdm_refit)" else "",
              s$evidence %||% "uip", as.character(s$rho), s$scale_runs %||% "none",
              s$weighting, s$constant_voxels %||% "drop"))
  if (isTRUE(ov$n_dropped_runs > 0L)) {
    cat(sprintf("  note: %d run(s) absent from BDM caches (e.g., dropped during setup due to missing events); see $audit\n",
                ov$n_dropped_runs))
  }

  cat("\nGroup predictive ranking (nats per volume relative to ", s$reference, "):\n", sep = "")
  gtbl <- merge(x$group, x$subject_wins, by = "model", sort = FALSE)
  gtbl <- gtbl[match(x$group$model, gtbl$model),
               c("model", "participants", "delta", "lower", "upper", "predictive_r2", "wins", "win_rate"),
               drop = FALSE]
  for (col in c("delta", "lower", "upper", "predictive_r2", "win_rate")) {
    gtbl[[col]] <- round(gtbl[[col]], digits)
  }
  print(gtbl, row.names = FALSE)

  if (!is.null(x$noise)) {
    cat(sprintf("\nTemporal autocorrelation (%d run-stratum fit(s)): median rho = %.*f [%.3f, %.3f]; AR(q) cascade active in %.1f%%\n",
                x$noise$strata, digits, x$noise$rho_median, x$noise$rho_range[1L],
                x$noise$rho_range[2L], x$noise$pct_with_psi))
  }
  if (!is.null(x$scaling)) {
    sc_str <- paste(sprintf("%s (%d)", x$scaling$applied, x$scaling$visits), collapse = ", ")
    cat(sprintf("Run scaling across visits: %s\n", sc_str))
  }
  if (!is.null(x$variance)) {
    vr_str <- paste(sprintf("%s (%d)", x$variance$applied, x$variance$visits), collapse = ", ")
    cat(sprintf("Run variance weighting across visits: %s\n", vr_str))
  }
  if (!is.null(x$mask)) {
    ma <- x$mask
    cat(sprintf("Mask coverage (%s): %d/%d complete voxels, %d retained across %d parcel(s)\n",
                ma$policy, ma$complete_voxels, ma$mask_voxels, ma$retained_voxels, nrow(ma$parcels)))
  }

  if (!is.null(x$bms)) {
    if (is.data.frame(x$bms)) {
      cat("\nRandom-effects BMS (roi_mean):\n")
      bt <- x$bms
      for (col in c("frequency", "protected_exceedance", "bor")) bt[[col]] <- round(bt[[col]], digits)
      print(bt, row.names = FALSE)
    } else {
      cat(sprintf("\nRandom-effects BMS (voxelwise, %d finite voxels; median BOR = %.*f, min BOR = %.*f):\n",
                  x$bms$finite_voxels, digits, x$bms$median_bor, digits, x$bms$min_bor))
      bt <- x$bms$models
      for (col in c("mean_frequency", "mean_pxp")) bt[[col]] <- round(bt[[col]], digits)
      print(bt, row.names = FALSE)
    }
  }

  if (nrow(x$exclusions)) {
    cat(sprintf("\nExclusions: %d record(s)\n", nrow(x$exclusions)))
    print(x$exclusions, row.names = FALSE)
  }
  invisible(x)
}

comparison_summaries <- function(folds, models, reference, ids, bootstrap) {
  folds$weighted_r2 <- folds$volumes * folds$predictive_r2
  subject <- stats::aggregate(folds[c("volumes", "log_score", "squared_error", "null_error", "weighted_r2")],
                              folds[c("id", "model")], sum)
  subject$score <- subject$log_score / subject$volumes
  subject$predictive_r2 <- subject$weighted_r2 / subject$volumes
  subject$weighted_r2 <- NULL
  refs <- subject[subject$model == reference, ]
  subject$delta <- subject$score - refs$score[match(subject$id, refs$id)]
  draws <- if (bootstrap > 0 && length(ids) > 1L) {
    matrix(sample.int(length(ids), length(ids) * bootstrap, replace = TRUE), nrow = length(ids))
  }
  group <- do.call(rbind, lapply(models, function(m) {
    rows <- subject[subject$model == m, ]
    delta <- rows$delta[match(ids, rows$id)]
    interval <- if (is.null(draws)) c(NA_real_, NA_real_) else {
      stats::quantile(colMeans(matrix(delta[draws], nrow = length(ids))), c(.025, .975), names = FALSE)
    }
    data.frame(model = m, participants = length(delta), mean_score = mean(rows$score),
      delta = mean(delta), lower = interval[1L], upper = interval[2L], predictive_r2 = mean(rows$predictive_r2))
  }))
  group <- group[order(-group$mean_score), , drop = FALSE]
  row.names(group) <- NULL
  list(group = group, subject = subject)
}

comparison_mask_audit <- function(results, orig_positions, orig_labels, orig_parcels,
                                  constant_voxels, common_valid, pre_valid, as_map) {
  n_mask <- length(orig_positions)
  n_sub <- length(results)
  part_rows <- list()
  if (constant_voxels == "intersect") {
    cov_vec <- as.numeric(common_valid)
    for (id in names(results)) {
      for (sess in names(results[[id]])) {
        vv <- pre_valid[[id]][[sess]]
        n_val <- sum(vv)
        part_rows[[length(part_rows) + 1L]] <- data.frame(
          id = id, session = sess, mask_voxels = n_mask,
          valid_voxels = n_val, dropped_voxels = n_mask - n_val,
          coverage = n_val / n_mask, row.names = NULL
        )
      }
    }
  } else {
    sub_valid <- matrix(FALSE, nrow = n_mask, ncol = n_sub)
    for (si in seq_along(results)) {
      id <- names(results)[si]
      p_visits <- results[[si]]
      p_any <- rep(FALSE, n_mask)
      for (sess in names(p_visits)) {
        vv <- p_visits[[sess]]$valid_vox
        p_any <- p_any | vv
        n_val <- sum(vv)
        part_rows[[length(part_rows) + 1L]] <- data.frame(
          id = id, session = sess, mask_voxels = n_mask,
          valid_voxels = n_val, dropped_voxels = n_mask - n_val,
          coverage = n_val / n_mask, row.names = NULL
        )
      }
      sub_valid[, si] <- p_any
    }
    cov_vec <- rowSums(sub_valid) / n_sub
  }
  parcel_df <- do.call(rbind, lapply(orig_parcels, function(p) {
    sel <- orig_labels == p
    cv <- cov_vec[sel]
    data.frame(
      parcel = p,
      mask_voxels = sum(sel),
      retained_voxels = sum(cv > 0),
      complete_voxels = sum(cv >= 1 - 1e-12),
      mean_coverage = mean(cv),
      min_coverage = min(cv),
      row.names = NULL
    )
  }))
  part_df <- do.call(rbind, part_rows)
  row.names(part_df) <- NULL
  audit <- list(
    policy = constant_voxels,
    mask_voxels = n_mask,
    retained_voxels = sum(cov_vec > 0),
    complete_voxels = sum(cov_vec >= 1 - 1e-12),
    dropped_voxels = n_mask - sum(cov_vec >= 1 - 1e-12),
    parcels = parcel_df,
    participants = part_df
  )
  list(coverage = as_map(cov_vec, pos = orig_positions), audit = audit)
}

comparison_par_lapply <- function(items, fun, ncores = 1L, ...) {
  n_items <- length(items)
  if (!n_items) return(list())
  workers <- min(as.integer(ncores), n_items)
  if (workers <= 1L) return(lapply(items, fun, ...))

  # Prevent OpenMP/BLAS thread oversubscription and data.table fork deadlocks.
  # Restore env vars BEFORE data.table threads (LIFO via after = FALSE) so
  # OMP_NUM_THREADS="1" does not clamp setDTthreads(old_dt).
  old_dt <- data.table::setDTthreads(1L)
  on.exit(data.table::setDTthreads(old_dt), add = TRUE, after = FALSE)
  thread_vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
  old_env <- Sys.getenv(thread_vars, unset = NA_character_)
  on.exit({
    for (nm in thread_vars) {
      if (is.na(old_env[[nm]])) {
        Sys.unsetenv(nm)
      } else {
        do.call(Sys.setenv, stats::setNames(list(old_env[[nm]]), nm))
      }
    }
  }, add = TRUE, after = FALSE)
  do.call(Sys.setenv, stats::setNames(as.list(rep("1", length(thread_vars))), thread_vars))

  if (.Platform$OS.type == "windows") {
    if (!requireNamespace("fmri.pipeline", quietly = TRUE)) {
      warning("Parallel PSOCK execution on Windows requires fmri.pipeline to be installed; falling back to ncores = 1.",
              call. = FALSE)
      return(lapply(items, fun, ...))
    }
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages(library(fmri.pipeline))
      data.table::setDTthreads(1L)
      Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                 MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
      NULL
    })
    out <- parallel::parLapplyLB(cl, items, fun, ...)
  } else {
    out <- parallel::mclapply(items, fun, ..., mc.cores = workers, mc.preschedule = FALSE)
  }

  failed <- vapply(out, function(el) inherits(el, "try-error") || is.null(el), logical(1))
  if (any(failed)) {
    first_bad <- which(failed)[1L]
    msg <- if (inherits(out[[first_bad]], "try-error")) {
      cond <- attr(out[[first_bad]], "condition")
      if (!is.null(cond)) conditionMessage(cond) else as.character(out[[first_bad]])[1L]
    } else {
      "worker terminated unexpectedly (e.g., out of memory or signal)"
    }
    label <- if (is.atomic(items[[first_bad]]) && length(items[[first_bad]]) == 1L) {
      paste0(" (", as.character(items[[first_bad]]), ")")
    } else ""
    stop("Parallel worker failed on item ", first_bad, label, ": ", msg, call. = FALSE)
  }
  out
}

comparison_resolve_backend <- function(gpa, models, backend = NULL, allow_bdm_refit = FALSE) {
  model_backends <- lapply(get_effective_model_backends(gpa, 1L, models), function(x) {
    unique(tolower(as.character(x)))
  })
  common <- Reduce(intersect, model_backends)
  is_direct <- function(b) b == "afni" || (b == "fsl" && isTRUE(gpa$use_preconvolve))

  if (!is.null(backend)) {
    checkmate::assert_string(backend)
    chosen <- match.arg(tolower(backend), c("afni", "fsl", "spm"))
    missing_b <- models[!vapply(model_backends, function(b) chosen %in% b, logical(1))]
    if (length(missing_b)) {
      stop("Backend '", chosen, "' is not configured for candidate model(s): ",
           paste(missing_b, collapse = ", "), ".", call. = FALSE)
    }
  } else {
    if (!length(common)) {
      desc <- paste(sprintf("%s (%s)", models,
                            vapply(model_backends, paste, character(1), collapse = ", ")),
                    collapse = "; ")
      stop("Candidate models do not share a common L1 backend: ", desc, ".", call. = FALSE)
    }
    if (length(common) == 1L) {
      chosen <- common[1L]
    } else {
      direct <- common[vapply(common, is_direct, logical(1))]
      if (!isTRUE(allow_bdm_refit)) {
        if (length(direct) == 1L) {
          chosen <- direct[1L]
        } else if (length(direct) > 1L) {
          stop("Multiple compatible L1 backends are configured for these models (",
               paste(direct, collapse = ", "), "); specify backend explicitly (e.g., backend = \"",
               direct[1L], "\").", call. = FALSE)
        } else {
          stop("Multiple non-preconvolved L1 backends are configured for these models (",
               paste(common, collapse = ", "), "). Specify backend explicitly with allow_bdm_refit = TRUE ",
               "(or configure AFNI / preconvolved FSL).", call. = FALSE)
        }
      } else {
        stop("Multiple L1 backends are configured for these models (",
             paste(common, collapse = ", "), "); specify backend explicitly (e.g., backend = \"",
             common[1L], "\").", call. = FALSE)
      }
    }
  }

  if (chosen == "spm") {
    spm_mode <- tolower(as.character(gpa$glm_settings$spm$l1_session_mode %||% "separate")[1L])
    if (spm_mode %in% c("pooled", "id", "across_sessions", "subject")) {
      stop("Pooled-session SPM L1 setups (spm$l1_session_mode = '", spm_mode,
           "') are not supported by compare_l1_models() because runs are remapped across sessions.",
           call. = FALSE)
    }
    if (!isTRUE(allow_bdm_refit)) {
      stop("Backend 'spm' uses SPM12's internal HRF convolution and whitening, whereas compare_l1_models() ",
           "scores pipeline-convolved BDM regressors (d_obj$design_convolved). Pass allow_bdm_refit = TRUE ",
           "to compare models using the pipeline-convolved BDM design.", call. = FALSE)
    }
  } else if (chosen == "fsl" && !isTRUE(gpa$use_preconvolve)) {
    if (!isTRUE(allow_bdm_refit)) {
      stop("Backend 'fsl' is configured with use_preconvolve = FALSE (FEAT performs internal HRF convolution), ",
           "whereas compare_l1_models() scores pipeline-convolved BDM regressors (d_obj$design_convolved). ",
           "Set use_preconvolve = TRUE in the pipeline or pass allow_bdm_refit = TRUE to compare models ",
           "using the pipeline-convolved BDM design.", call. = FALSE)
    }
  } else if (!chosen %in% c("afni", "fsl", "spm")) {
    stop("Unsupported L1 backend '", chosen, "'.", call. = FALSE)
  }

  list(
    backend = chosen,
    model_backends = model_backends,
    bdm_refit = !is_direct(chosen)
  )
}

comparison_scan_participant <- function(id, sessions_by_id, gpa, models, backend, model_backends,
                                        target, drift, censor_column, single_run_gap,
                                        high_pass_seconds, scale_runs) {
  sessions <- sessions_by_id[[id]]
  p_valid <- list()
  for (session in sessions) {
    vv <- tryCatch(
      comparison_visit_valid_voxels(gpa, id, session, models, backend, target,
        drift, censor_column, single_run_gap, high_pass_seconds, scale_runs = scale_runs,
        model_backends = model_backends),
      error = identity
    )
    if (inherits(vv, "error")) {
      return(list(ok = FALSE, id = id, session = session, reason = conditionMessage(vv)))
    }
    p_valid[[as.character(session)]] <- vv
  }
  list(ok = TRUE, id = id, p_valid = p_valid)
}

comparison_score_participant <- function(id, sessions_by_id, gpa, models, backend, model_backends,
                                         target, rho, drift, censor_column, single_run_gap, g, bms,
                                         reference, nested, high_pass_seconds,
                                         evidence_method, constant_voxels, weighting, scale_runs,
                                         run_variance) {
  sessions <- sessions_by_id[[id]]
  participant <- list()
  for (session in sessions) {
    v <- tryCatch(
      comparison_visit(gpa, id, session, models, backend, target, rho, drift,
        censor_column, single_run_gap, g, bms, reference, nested, high_pass_seconds,
        evidence_method = evidence_method, constant_voxels = constant_voxels,
        weighting = weighting, scale_runs = scale_runs, run_variance = run_variance,
        model_backends = model_backends),
      error = identity
    )
    if (inherits(v, "error")) {
      return(list(ok = FALSE, id = id, session = session, reason = conditionMessage(v)))
    }
    participant[[as.character(session)]] <- v
  }
  list(ok = TRUE, id = id, visits = participant)
}

comparison_population <- function(results, bms, parcels, nvoxels, models, as_map, ncores = 1L) {
  evidence <- lapply(results, function(p_visits) {
    mats <- lapply(p_visits, "[[", "evidence")
    if (length(mats) == 1L) return(mats[[1L]])
    n_r <- nrow(mats[[1L]]); n_c <- ncol(mats[[1L]])
    acc <- matrix(0, n_r, n_c)
    cnt <- integer(n_r)
    for (mt in mats) {
      ok <- rowSums(!is.finite(mt)) == 0L
      if (any(ok)) {
        acc[ok, ] <- acc[ok, , drop = FALSE] + mt[ok, , drop = FALSE]
        cnt[ok] <- cnt[ok] + 1L
      }
    }
    acc[cnt == 0L, ] <- NA_real_
    acc
  })
  sub_ids <- names(evidence)
  n_sub <- length(evidence)
  k <- length(models)
  n_outcomes <- if (bms == "roi_mean") length(parcels) else nvoxels
  ev_arr <- aperm(array(unlist(evidence, use.names = FALSE), c(n_outcomes, k, n_sub)), c(3L, 2L, 1L))
  if (bms == "roi_mean") {
    population <- stats::setNames(lapply(seq_along(parcels), function(j) {
      lme <- matrix(ev_arr[, , j], nrow = n_sub, ncol = k, dimnames = list(sub_ids, models))
      ok_sub <- rowSums(!is.finite(lme)) == 0L
      if (!any(ok_sub)) return(NULL)
      l1_model_bms(lme[ok_sub, , drop = FALSE])
    }), parcels)
  } else {
    # Run the entire voxelwise RFX-BMS + GK15 exceedance loop in C++ (optionally chunked across ncores).
    quantities <- c("frequency", "lower", "upper", "exceedance", "protected_exceedance")
    bms_workers <- if (ncores > 1L && n_outcomes >= 2000L) {
      min(as.integer(ncores), as.integer(floor(n_outcomes / 1000L)))
    } else 1L
    if (bms_workers > 1L) {
      chunks <- split(seq_len(n_outcomes), cut(seq_len(n_outcomes), bms_workers, labels = FALSE))
      ev_chunks <- lapply(chunks, function(idx) ev_arr[, , idx, drop = FALSE])
      chunk_res <- comparison_par_lapply(ev_chunks, l1_bms_voxelwise_cpp, ncores = bms_workers)
      values <- array(NA_real_, c(n_outcomes, k, length(quantities)))
      bor <- rep(NA_real_, n_outcomes)
      for (ci in seq_along(chunks)) {
        idx <- chunks[[ci]]
        values[idx, , ] <- chunk_res[[ci]]$values
        bor[idx] <- as.numeric(chunk_res[[ci]]$bor)
      }
    } else {
      res <- l1_bms_voxelwise_cpp(ev_arr)
      values <- res$values
      bor <- as.numeric(res$bor)
    }
    population <- stats::setNames(lapply(seq_along(quantities), function(q) {
      stats::setNames(lapply(seq_along(models), function(m) as_map(values[, m, q])), models)
    }), quantities)
    population$bor <- as_map(bor)
  }
  population
}
