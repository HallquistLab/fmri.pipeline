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
#' @param rho Prespecified per-TR stationary AR(1) correlation, common to the
#'   candidates. Zero assumes independent errors after nuisance adjustment.
#' @param drift Nonnegative polynomial drift degree, including a run intercept.
#' @param high_pass_seconds Optional cosine high-pass cutoff period in seconds.
#'   Slower components enter the common run nuisance design.
#' @param censor_column Optional run_data column of binary censor files (one
#'   means retain). Uses the configured AFNI column when applicable.
#' @param nested Include within-visit incremental R-squared and partial F maps for
#'   candidates whose task column space strictly contains the reference.
#' @param g Positive multiplier in Zellner's g-prior. Default is the visit's
#'   nuisance-adjusted observation count. The prior uses only the design.
#' @param single_run_gap Optional positive number of central volumes to omit
#'   when splitting a single-run visit into two blocks. Default requires two runs.
#' @param bootstrap Number of paired participant bootstrap samples for percentile
#'   intervals. Use set.seed() for reproducibility. Zero disables intervals.
#' @param on_error Stop at incomplete input (default) or exclude the participant
#'   and record the failed visit and reason for every candidate.
#' @return A list of fold, subject and group tables, group mean predictive
#'   difference NIfTIs (nats per retained volume), nested within-visit diagnostic
#'   maps, optional BMS results, exclusions and scoring settings. Positive deltas
#'   favor the named candidate. plot() displays paired participant differences.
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
                              rho = 0, drift = 1L, censor_column = NULL, g = NULL,
                              single_run_gap = NULL, bootstrap = 2000L, nested = FALSE, high_pass_seconds = NULL,
                              on_error = c("stop", "exclude")) {
  weighting <- match.arg(weighting)
  bms <- match.arg(bms)
  on_error <- match.arg(on_error)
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
  checkmate::assert_number(rho, lower = -1, upper = 1)
  if (abs(rho) == 1) stop("rho must be strictly between -1 and 1.")
  checkmate::assert_number(g, lower = .Machine$double.eps, finite = TRUE, null.ok = TRUE)
  backends <- get_effective_model_backends(gpa, 1L, models)
  backend <- unique(unlist(backends, use.names = FALSE))
  if (length(backend) != 1L || !backend %in% c("afni", "fsl") ||
      (backend == "fsl" && !isTRUE(gpa$use_preconvolve))) {
    stop("Choose candidates with the same AFNI or preconvolved FSL L1 backend.")
  }
  if (is.null(censor_column) && backend == "afni") {
    configured <- afni_glm_settings(gpa)$censor_column
    if (configured %in% names(gpa$run_data)) censor_column <- configured
  }
  if (!is.null(censor_column)) checkmate::assert_choice(censor_column, names(gpa$run_data))

  mask <- RNifti::readNifti(mask_file)
  geometry <- roi_image_geometry(mask_file)
  if (length(dim(mask)) > 3L || any(!is.finite(mask) | mask < 0 | mask != floor(mask))) {
    stop("Supply a finite, nonnegative, integer-valued 3D mask.")
  }
  positions <- which(mask > 0)
  if (!length(positions)) stop("Comparison mask is empty.")
  labels <- as.numeric(mask[positions])
  parcels <- unique(labels)
  index <- match(labels, parcels)
  weights <- if (weighting == "voxel") rep(1 / length(labels), length(labels)) else {
    1 / (length(parcels) * tabulate(index)[index])
  }
  target <- list(path = normalizePath(mask_file), geometry = geometry, positions = positions,
                 labels = labels, weights = weights)
  header <- RNifti::niftiHeader(mask_file)
  # oro.nifti keeps geometry and values serializable together in an RDS.
  spatial_fields <- c("xyzt_units", "qform_code", "sform_code", "quatern_b", "quatern_c",
    "quatern_d", "qoffset_x", "qoffset_y", "qoffset_z", "srow_x", "srow_y", "srow_z")
  as_map <- function(values) {
    volume <- array(NA_real_, geometry$dim)
    volume[positions] <- values
    map <- oro.nifti::nifti(volume, datatype = 64L)
    map@pixdim <- header$pixdim  # includes the qform handedness
    for (field in spatial_fields) methods::slot(map, field) <- header[[field]]
    methods::validObject(map)
    map
  }
  visits <- unique(as.data.frame(gpa$subject_data)[, c("id", "session", intersect(
    "exclude_subject", names(gpa$subject_data))), drop = FALSE])
  excluded <- data.frame(id = character(), session = integer(), reason = character())
  if (!is.null(visits$exclude_subject)) {
    skip <- !visits$exclude_subject %in% FALSE
    if (any(skip)) excluded <- data.frame(visits[skip, c("id", "session")], reason = "Excluded in subject_data")
    visits <- visits[!skip, , drop = FALSE]
  }
  results <- list()
  for (id in unique(as.character(visits$id))) {
    sessions <- visits$session[as.character(visits$id) == id]
    participant <- list()
    for (session in sessions) {
      v <- tryCatch(comparison_visit(gpa, id, session, models, backend, target, rho, drift,
          censor_column, single_run_gap, g, bms, reference, nested, high_pass_seconds), error = identity)
      if (inherits(v, "error")) {
        reason <- conditionMessage(v)
        if (on_error == "stop") stop("Participant ", id, ", session ", session, ": ", reason, call. = FALSE)
        excluded <- rbind(excluded, data.frame(id = id, session = session, reason = reason))
        break
      }
      participant[[as.character(session)]] <- v
    }
    if (length(participant) == length(sessions)) results[[id]] <- participant
  }
  if (!length(results)) stop("No complete participants. ", paste(unique(excluded$reason), collapse = "; "))
  if (nrow(excluded)) warning(nrow(excluded), " exclusion record(s); see $exclusions.", call. = FALSE)

  all_visits <- do.call(c, unname(results))
  folds <- do.call(rbind, lapply(all_visits, "[[", "folds"))
  summaries <- comparison_summaries(folds, models, reference, names(results), bootstrap)
  maps <- lapply(stats::setNames(models, models), function(m) {
    participant_maps <- lapply(results, function(visits) {
      Reduce(`+`, lapply(visits, function(v) v$deltas[[m]])) / sum(vapply(visits, "[[", numeric(1), "volumes"))
    })
    as_map(Reduce(`+`, participant_maps) / length(results))
  })
  nested_maps <- if (nested) lapply(results, function(visits) lapply(visits, function(v) {
    lapply(v$nested, function(d) list(delta_r2 = as_map(d$delta_r2), partial_f = as_map(d$partial_f), df = d$df))
  }))
  population <- if (bms != "none") comparison_population(results, bms, parcels, length(positions), models, as_map)
  structure(list(group = summaries$group, subject = summaries$subject, folds = folds,
    maps = maps, nested = nested_maps, bms = population, exclusions = excluded,
    audit = lapply(results, function(visits) lapply(visits, "[[", "audit")),
    settings = list(reference = reference, weighting = weighting, mask = target$path, backend = backend,
      bms = bms, rho = rho, drift = drift, high_pass_seconds = high_pass_seconds, g = g, nested = nested, bootstrap = bootstrap, censor_column = censor_column, single_run_gap = single_run_gap)),
    class = "l1_model_comparison")
}

#' @export
plot.l1_model_comparison <- function(x, ...) {
  ggplot2::ggplot(x$subject, ggplot2::aes(x = .data$model, y = .data$delta, group = .data$id)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
    ggplot2::geom_line(alpha = .4) + ggplot2::geom_point() +
    ggplot2::labs(x = "Level-1 model", y = paste("Nats per volume relative to", x$settings$reference))
}

comparison_summaries <- function(folds, models, reference, ids, bootstrap) {
  subject <- stats::aggregate(folds[c("volumes", "log_score", "squared_error", "null_error")],
                              folds[c("id", "model")], sum)
  subject$score <- subject$log_score / subject$volumes
  subject$predictive_r2 <- 1 - subject$squared_error / subject$null_error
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
  list(group = group[order(-group$mean_score), ], subject = subject)
}

comparison_population <- function(results, bms, parcels, nvoxels, models, as_map) {
  evidence <- lapply(results, function(visits) Reduce(`+`, lapply(visits, "[[", "evidence")))
  fit_at <- function(j) {
    lme <- do.call(rbind, lapply(evidence, function(e) e[j, , drop = FALSE]))
    rownames(lme) <- names(evidence)
    l1_model_bms(lme)
  }
  if (bms == "roi_mean") {
    population <- stats::setNames(lapply(seq_along(parcels), fit_at), parcels)
  } else {
    # Store dense numeric arrays instead of a BMS result object per voxel.
    quantities <- c("frequency", "lower", "upper", "exceedance", "protected_exceedance")
    values <- array(NA_real_, c(nvoxels, length(models), length(quantities)))
    bor <- numeric(nvoxels)
    for (j in seq_len(nvoxels)) {
      fit <- fit_at(j)
      values[j, , ] <- as.matrix(fit$models[quantities])
      bor[j] <- fit$bor
    }
    population <- stats::setNames(lapply(seq_along(quantities), function(q) {
      stats::setNames(lapply(seq_along(models), function(m) as_map(values[, m, q])), models)
    }), quantities)
    population$bor <- as_map(bor)
  }
  population
}
