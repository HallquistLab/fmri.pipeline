comparison_cache <- function(gpa, model, backend, id, session, metadata) {
  directory <- get_output_directory(id = id, session = session, l1_model = model,
    gpa = gpa, glm_software = backend, what = "l1")
  file <- file.path(directory, paste0(model, "_bdm_setup.RData"))
  if (!file.exists(file)) stop("Missing L1 design cache: ", file)
  cache <- new.env(parent = emptyenv())
  load(file, envir = cache)
  design <- cache$d_obj
  if (is.null(design$design_convolved)) stop("No convolved task design in ", file)
  if ((!is.null(cache$subj_id) && as.character(cache$subj_id) != as.character(id)) ||
      (!is.null(cache$subj_session) && cache$subj_session != session) ||
      (!is.null(cache$this_model) && cache$this_model != model)) stop("Cache identity mismatch: ", file)
  idx <- match(metadata$run_number, design$runs_to_output)
  if (anyNA(idx) || anyDuplicated(design$runs_to_output)) stop("Run mismatch in ", file)
  images <- design$run_nifti %||% design$run_4d_files
  if (length(images) != length(design$runs_to_output)) stop("Missing run image paths in ", file)
  drops <- rep_len(design$drop_volumes %||% 0L, length(images))
  confounds <- metadata$l1_confound_file %||% rep("", nrow(metadata))
  if (!is.null(cache$mr_df$l1_confound_file)) {
    j <- match(metadata$run_number, cache$mr_df$run_number)
    if (anyNA(j)) stop("Confound run mismatch in ", file)
    confounds <- cache$mr_df$l1_confound_file[j]
  }
  runs <- data.frame(run = metadata$run_number, image = normalizePath(images[idx], mustWork = TRUE),
    tr = rep_len(design$tr %||% NA_real_, length(images))[idx],
    volumes = as.integer(design$run_volumes[idx]), drop = as.integer(drops[idx]),
    confounds = ifelse(is.na(confounds), "", as.character(confounds)))
  if ("run_nifti" %in% names(metadata) &&
      !identical(unname(runs$image), unname(normalizePath(get_mr_abspath(metadata), mustWork = TRUE)))) {
    stop("Cached BOLD paths disagree with current run metadata in ", file)
  }
  regressors <- gpa$l1_models$models[[model]]$regressors
  checkmate::assert_character(regressors, min.len = 1L, unique = TRUE, any.missing = FALSE)
  x <- lapply(seq_len(nrow(runs)), function(i) {
    task <- design$design_convolved[[paste0("run_number", runs$run[i])]]
    if (!all(regressors %in% colnames(task))) stop("Missing task columns in ", file)
    afni_align_rows(task[, regressors, drop = FALSE], runs$volumes[i], 0L, model)
  })
  list(runs = runs, x = x, regressors = regressors, file = file)
}

comparison_aux <- function(path, n, drop, label) {
  if (is.null(path) || is.na(path) || !nzchar(path)) return(matrix(numeric(), n, 0))
  if (!file.exists(path)) stop("Missing ", label, " file: ", path)
  afni_align_rows(data.table::fread(path, header = FALSE, data.table = FALSE), n, drop, label)
}

comparison_blocks <- function(n, keep, split_run, gap) {
  if (!split_run) return(list(which(keep)))
  if (is.null(gap)) stop("Leave-one-run-out scoring requires two runs; set single_run_gap for blocked scoring.")
  mid <- floor((n - gap) / 2)
  if (mid < 2L) stop("Too few volumes for the single-run gap.")
  t <- seq_len(n)
  list(which(keep & t <= mid), which(keep & t > mid + gap))
}

# Read one run at a time and bound the number of voxel time series converted
# to double at once. Keep only cross-products after each block.
comparison_image_stats <- function(image, slices, x, z, positions, labels, rho, roi_mean) {
  region <- match(labels, unique(labels))
  counts <- tabulate(region)
  y_sum <- matrix(0, length(slices), if (roi_mean) length(counts) else 0L)
  yy <- numeric(length(positions) + ncol(y_sum))
  xy <- matrix(0, ncol(x), length(yy))
  chunks <- split(seq_along(positions), ceiling(seq_along(positions) / 2048))
  offset <- (as.double(slices) - 1) * prod(dim(image)[1:3])
  # LINPACK QR of the common nuisance design suffices for all chunks.
  whiten <- comparison_transform(slices, rho)
  q <- qr(whiten(z))
  if (q$rank >= length(slices)) stop("Run nuisance terms exhaust the retained observations.")
  project <- function(values) {
    values <- whiten(values)
    residual <- qr.resid(q, values)
    # QR roundoff can leave a constant or nuisance column with a tiny
    # positive sum of squares. Such a column carries no task information.
    negligible <- colSums(residual ^ 2) <= .Machine$double.eps ^ 2 * length(slices) * colSums(values ^ 2)
    residual[, negligible] <- 0
    residual
  }
  projected_x <- project(x)
  for (chunk in chunks) {
    idx <- as.vector(outer(positions[chunk], offset, "+"))
    if (max(idx) > .Machine$integer.max) stop("Image exceeds RNifti's linear indexing range.")
    y <- matrix(image[idx], nrow = length(slices), byrow = TRUE)
    if (any(!is.finite(y))) stop("Non-finite BOLD value inside the fixed mask.")
    if (roi_mean) {
      for (r in unique(region[chunk])) {
        y_sum[, r] <- y_sum[, r] + rowSums(y[, region[chunk] == r, drop = FALSE])
      }
    }
    y <- project(y)
    yy[chunk] <- colSums(y ^ 2)
    xy[, chunk] <- crossprod(projected_x, y)
  }
  if (roi_mean) {
    y <- project(sweep(y_sum, 2L, counts, "/"))
    cols <- length(positions) + seq_along(counts)
    yy[cols] <- colSums(y ^ 2)
    xy[, cols] <- crossprod(projected_x, y)
  }
  if (any(yy <= 0)) stop("Constant response inside the comparison mask.")
  list(xx = crossprod(projected_x), xy = xy, yy = yy, df = length(slices) - q$rank,
       volumes = length(slices))
}

comparison_visit <- function(gpa, id, session, models, backend, target, rho, drift,
                             censor_column, single_run_gap, g, bms, reference, nested, high_pass_seconds) {
  metadata <- as.data.frame(gpa$run_data)
  metadata <- metadata[metadata$id == id & metadata$session == session, , drop = FALSE]
  if (!is.null(metadata$exclude_run)) metadata <- metadata[metadata$exclude_run %in% FALSE, , drop = FALSE]
  if (!is.null(metadata$exclude_subject)) metadata <- metadata[metadata$exclude_subject %in% FALSE, , drop = FALSE]
  if (!nrow(metadata) || anyDuplicated(metadata$run_number)) stop("Missing or duplicate eligible runs.")
  metadata <- metadata[order(metadata$run_number), , drop = FALSE]
  caches <- lapply(models, function(m) comparison_cache(gpa, m, backend, id, session, metadata))
  info <- caches[[1L]]$runs
  if (!all(vapply(caches, function(c) identical(c$runs, info), logical(1)))) {
    stop("Candidates have different BOLD images, retained volumes, or nuisance inputs.")
  }
  regressor_names <- stats::setNames(lapply(caches, "[[", "regressors"), models)
  model_index <- rep(seq_along(models), lengths(regressor_names))
  cols <- unname(split(seq_along(model_index), factor(model_index, levels = seq_along(models))))
  runs <- list()
  audit <- list()
  for (i in seq_len(nrow(info))) {
    image <- RNifti::readNifti(info$image[i], internal = TRUE)
    geometry <- roi_image_geometry(image)
    actual <- geometry$volumes
    validate_roi_geometry(target$geometry, geometry, target$path, info$image[i], single_volume = FALSE)
    n <- info$volumes[i]
    drop <- info$drop[i]
    offset <- actual - n
    if (length(dim(image)) != 4L || !offset %in% c(0, drop)) stop("Unexpected BOLD dimensions: ", info$image[i])
    nuisance <- comparison_aux(info$confounds[i], n, drop, "confound")
    censor_file <- if (!is.null(censor_column)) metadata[[censor_column]][i]
    censor <- comparison_aux(censor_file, n, drop, "censor")
    if (ncol(censor) && (ncol(censor) != 1L || any(!censor %in% 0:1))) stop("Expected binary censor vector.")
    keep <- if (ncol(censor)) censor[, 1L] == 1 else rep(TRUE, n)
    blocks <- comparison_blocks(n, keep, nrow(info) == 1L, single_run_gap)
    x <- do.call(cbind, lapply(caches, function(c) c$x[[i]]))
    for (j in seq_along(blocks)) {
      times <- blocks[[j]]
      if (length(times) <= drift + 1L) stop("Too few retained volumes after censoring and blocking.")
      z <- cbind(1, nuisance[times, , drop = FALSE])
      if (drift > 0L) z <- cbind(z, stats::poly(times, degree = drift))
      if (!is.null(high_pass_seconds)) {
        tr <- info$tr[i]
        if (!is.finite(tr) || tr <= 0) stop("High-pass filtering requires the run TR.")
        harmonics <- floor(2 * n * tr / high_pass_seconds)
        if (harmonics >= n) stop("High-pass cutoff exceeds the Nyquist frequency.")
        z <- cbind(z, cos(outer((times - .5) * pi / n, seq_len(harmonics))))
      }
      name <- if (length(blocks) == 1L) as.character(info$run[i]) else paste(info$run[i], j, sep = ".")
      runs[[name]] <- comparison_image_stats(image, times + offset, x[times, , drop = FALSE], z,
        target$positions, target$labels, rho, bms == "roi_mean")
      audit[[name]] <- list(run = info$run[i], image = info$image[i], volumes = times + offset,
        confounds = info$confounds[i], censor = censor_file)
    }
  }
  total <- Reduce(add_comparison_stats, runs)
  training <- lapply(seq_along(runs), function(i) Reduce(add_comparison_stats, runs[-i]))
  scores <- Map(function(columns, model) {
    tryCatch(comparison_model_scores(runs, training, columns, total, g %||% total$df, nested),
             error = function(e) stop(model, ": ", conditionMessage(e), call. = FALSE))
  }, cols, models)
  names(scores) <- models
  vox <- seq_along(target$positions)
  ref <- scores[[reference]]
  avg <- function(values) sum(values[vox] * target$weights)
  fold_table <- do.call(rbind, lapply(models, function(m) {
    do.call(rbind, lapply(names(runs), function(f) {
      fold <- scores[[m]]$folds[[f]]
      data.frame(id = id, session = session, fold = f, model = m, volumes = runs[[f]]$volumes,
        log_score = avg(fold$score), squared_error = avg(fold$error), null_error = avg(runs[[f]]$yy))
    }))
  }))
  deltas <- lapply(scores, function(s) {
    Reduce(`+`, Map(function(a, b) a$score[vox] - b$score[vox], s$folds, ref$folds))
  })
  evidence <- switch(bms, none = NULL, roi_mean = length(vox) + seq_along(unique(target$labels)), voxelwise = vox)
  if (length(evidence)) {
    evidence <- do.call(cbind, lapply(scores, function(s) s$evidence[evidence] - ref$evidence[evidence]))
  }
  # Only report incremental in-sample diagnostics for a genuine nested extension.
  ref_cols <- cols[[match(reference, models)]]
  diagnostics <- if (nested) lapply(seq_along(cols), function(i) {
    candidate <- cols[[i]]
    extra <- length(candidate) - length(ref_cols)
    residual_df <- total$df - length(candidate)
    if (residual_df <= 0 || extra <= 0) return(NULL)
    both <- c(ref_cols, candidate)
    combined_rank <- qr(stats::cov2cor(total$xx[both, both, drop = FALSE]))$rank
    if (combined_rank != length(candidate)) return(NULL)
    gain <- ref$rss[vox] - scores[[i]]$rss[vox]
    list(delta_r2 = gain / total$yy[vox],
         partial_f = (gain / extra) / (scores[[i]]$rss[vox] / residual_df),
         df = c(extra, residual_df))
  })
  if (nested) names(diagnostics) <- models
  list(folds = fold_table, deltas = deltas, evidence = evidence, nested = Filter(Negate(is.null), diagnostics),
       volumes = total$volumes, audit = list(runs = audit, regressors = regressor_names,
         caches = vapply(caches, "[[", character(1), "file"), g = g %||% total$df))
}
