comparison_cache <- function(gpa, model, backend, id, session, metadata, model_backends = NULL) {
  directory <- get_output_directory(id = id, session = session, l1_model = model,
    gpa = gpa, glm_software = backend, what = "l1")
  cache_name <- gpa$l1_models$models[[model]]$name %||% model
  file <- file.path(directory, paste0(cache_name, "_bdm_setup.RData"))
  if (!file.exists(file) && !is.null(model_backends) && length(model_backends) > 1L) {
    # Multi-backend setup_l1_models() saves the shared BDM cache under the model's first backend.
    primary_backend <- model_backends[1L]
    if (!identical(primary_backend, backend)) {
      alt_dir <- tryCatch(
        get_output_directory(id = id, session = session, l1_model = model,
          gpa = gpa, glm_software = primary_backend, what = "l1"),
        error = function(e) NULL
      )
      if (checkmate::test_string(alt_dir)) {
        alt_file <- file.path(alt_dir, paste0(cache_name, "_bdm_setup.RData"))
        if (file.exists(alt_file)) file <- alt_file
      }
    }
  }
  if (!file.exists(file)) stop("Missing L1 design cache: ", file)
  cache <- new.env(parent = emptyenv())
  load(file, envir = cache)
  design <- cache$d_obj
  if (is.null(design$design_convolved)) stop("No convolved task design in ", file)
  if ((!is.null(cache$subj_id) && as.character(cache$subj_id) != as.character(id)) ||
      (!is.null(cache$subj_session) && as.character(cache$subj_session) != as.character(session)) ||
      (!is.null(cache$this_model) && cache$this_model != model)) stop("Cache identity mismatch: ", file)
  cache_runs <- design$runs_to_output
  if (!length(cache_runs) || anyDuplicated(cache_runs)) stop("Run mismatch in ", file)
  keep_meta <- metadata$run_number %in% cache_runs
  if (!any(keep_meta)) stop("Run mismatch in ", file)
  dropped_runs <- metadata$run_number[!keep_meta]
  if (length(dropped_runs) && !is.null(cache$mr_df$run_number) &&
      any(dropped_runs %in% cache$mr_df$run_number)) {
    stop("Run mismatch in ", file)
  }
  meta_sub <- metadata[keep_meta, , drop = FALSE]
  idx <- match(meta_sub$run_number, cache_runs)
  images <- design$run_nifti %||% design$run_4d_files
  if (length(images) != length(cache_runs)) stop("Missing run image paths in ", file)
  drops <- rep_len(design$drop_volumes %||% 0L, length(images))
  confounds <- meta_sub$l1_confound_file %||% rep("", nrow(meta_sub))
  if (!is.null(cache$mr_df$l1_confound_file)) {
    j <- match(meta_sub$run_number, cache$mr_df$run_number)
    if (anyNA(j)) stop("Confound run mismatch in ", file)
    confounds <- cache$mr_df$l1_confound_file[j]
  }
  confounds <- ifelse(is.na(confounds), "", as.character(confounds))
  nz <- nzchar(confounds)
  if (any(nz)) confounds[nz] <- normalizePath(confounds[nz], mustWork = FALSE)
  runs <- data.frame(run = meta_sub$run_number, image = normalizePath(images[idx], mustWork = TRUE),
    tr = as.numeric(rep_len(design$tr %||% NA_real_, length(images))[idx]),
    volumes = as.integer(design$run_volumes[idx]), drop = as.integer(drops[idx]),
    confounds = confounds)
  if ("run_nifti" %in% names(meta_sub) &&
      !identical(unname(runs$image), unname(normalizePath(get_mr_abspath(meta_sub), mustWork = TRUE)))) {
    stop("Cached BOLD paths disagree with current run metadata in ", file)
  }
  regressors <- unname(gpa$l1_models$models[[model]]$regressors)
  checkmate::assert_character(regressors, min.len = 1L, unique = TRUE, any.missing = FALSE)
  x <- lapply(seq_len(nrow(runs)), function(i) {
    task <- design$design_convolved[[paste0("run_number", runs$run[i])]]
    if (!all(regressors %in% colnames(task))) stop("Missing task columns in ", file)
    afni_align_rows(task[, regressors, drop = FALSE], runs$volumes[i], 0L, model)
  })
  list(runs = runs, x = x, regressors = regressors, file = file, dropped_runs = dropped_runs)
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

comparison_noise_table <- function(strata) {
  do.call(rbind, lapply(strata, function(s) {
    psi <- if (length(s$psi) >= 4L) s$psi[1:4] else c(s$psi, rep(0, 4L - length(s$psi)))
    data.frame(
      parcel = s$parcel %||% NA_real_,
      rho = s$rho,
      psi1 = psi[1L],
      psi2 = psi[2L],
      psi3 = psi[3L],
      psi4 = psi[4L],
      method = s$method,
      n_voxels = as.integer(s$n_voxels %||% NA_integer_),
      row.names = NULL
    )
  }))
}

comparison_run_scale_stats <- function(image, slices, positions) {
  n_vox <- length(positions)
  n_obs <- length(slices)
  offset_img <- (as.double(slices) - 1) * prod(dim(image)[1:3])
  chunks <- split(seq_len(n_vox), ceiling(seq_len(n_vox) / 2048))
  mu <- rep(NA_real_, n_vox)
  d2_sd <- rep(NA_real_, n_vox)
  tri_idx <- if (n_obs >= 3L) which((slices[3L:n_obs] - slices[1L:(n_obs - 2L)]) == 2L) else integer(0)
  pair_idx <- if (!length(tri_idx) && n_obs >= 2L) which((slices[2L:n_obs] - slices[1L:(n_obs - 1L)]) == 1L) else integer(0)
  for (chunk in chunks) {
    idx <- as.vector(outer(positions[chunk], offset_img, "+"))
    if (max(idx) > .Machine$integer.max) stop("Image exceeds RNifti's linear indexing range.")
    y <- matrix(image[idx], nrow = n_obs, byrow = TRUE)
    ok_fin <- colSums(!is.finite(y)) == 0L
    if (!any(ok_fin)) next
    y_ok <- y[, ok_fin, drop = FALSE]
    m_c <- colMeans(y_ok)
    # High-frequency scale invariant to additive offsets and slow drift/HRF.
    s_c <- if (length(tri_idx) >= 4L) {
      d2 <- y_ok[tri_idx + 2L, , drop = FALSE] - 2 * y_ok[tri_idx + 1L, , drop = FALSE] +
        y_ok[tri_idx, , drop = FALSE]
      sqrt(colMeans(d2 ^ 2) / 6)
    } else if (length(pair_idx) >= 4L) {
      d1 <- y_ok[pair_idx + 1L, , drop = FALSE] - y_ok[pair_idx, , drop = FALSE]
      sqrt(colMeans(d1 ^ 2) / 2)
    } else {
      sqrt(pmax(colMeans(sweep(y_ok, 2L, m_c, "-") ^ 2), 0))
    }
    ok_var <- is.finite(s_c) & s_c > 0
    if (any(ok_var)) {
      hit <- chunk[ok_fin][ok_var]
      mu[hit] <- m_c[ok_var]
      d2_sd[hit] <- s_c[ok_var]
    }
  }
  valid <- is.finite(mu) & is.finite(d2_sd) & d2_sd > 0
  if (!any(valid)) {
    return(list(mu = mu, pos_frac = 0, run_med = NA_real_, run_d2_sd = NA_real_, run_tsnr = 0))
  }
  mu_v <- mu[valid]
  sd_v <- d2_sd[valid]
  pos <- mu_v > 0
  list(
    mu = mu,
    pos_frac = mean(pos),
    run_med = if (any(pos)) stats::median(mu_v[pos]) else NA_real_,
    run_d2_sd = stats::median(sd_v),
    run_tsnr = stats::median(mu_v / pmax(sd_v, 1e-12))
  )
}

comparison_resolve_scaling <- function(run_stats, scale_runs, constant_voxels) {
  n_runs <- length(run_stats)
  if (scale_runs == "none") {
    return(list(requested = "none", applied = "none", run_factors = rep(1, n_runs),
                voxel_scales = NULL, summary = NULL))
  }
  pos_frac <- vapply(run_stats, `[[`, numeric(1), "pos_frac")
  run_med <- vapply(run_stats, `[[`, numeric(1), "run_med")
  run_sd <- vapply(run_stats, `[[`, numeric(1), "run_d2_sd")
  run_tsnr <- vapply(run_stats, `[[`, numeric(1), "run_tsnr")

  positive_ok <- all(pos_frac > 0.5 & is.finite(run_med) & run_med > 0 & run_tsnr >= 2)
  if (scale_runs %in% c("grand_mean", "psc") && !positive_ok) {
    stop("Cannot apply ", scale_runs, " scaling: BOLD baseline is non-positive or appears demeaned. ",
         "Use scale_runs = \"none\" or \"auto\".")
  }

  run_factors <- rep(1, n_runs)
  voxel_scales <- NULL
  if (scale_runs == "grand_mean") {
    run_factors <- 10000 / run_med
    applied <- "grand_mean"
  } else if (scale_runs == "psc") {
    voxel_scales <- lapply(run_stats, function(st) {
      sc <- ifelse(is.finite(st$mu) & st$mu > 0, 100 / st$mu, NA_real_)
      if (constant_voxels == "error" && any(!is.finite(sc))) {
        stop("Non-positive voxel baseline inside the comparison mask for psc scaling.")
      }
      sc
    })
    run_factors <- 100 / run_med
    applied <- "psc"
  } else {
    # scale_runs == "auto": only rescale when a genuine multiplicative gain shift
    # across runs is present (both baseline median and high-frequency SD scale together).
    if (n_runs < 2L) {
      applied <- "none_single_run"
    } else if (!all(pos_frac >= 0.9 & is.finite(run_med) & run_med > 0 & run_tsnr >= 5)) {
      applied <- "none_non_positive_baseline"
    } else {
      med_spread <- max(run_med) / min(run_med)
      sd_spread <- max(run_sd) / min(run_sd)
      if (med_spread < 1.05) {
        applied <- "none_already_scaled"
      } else {
        var_raw <- stats::var(log(run_sd))
        var_adj <- stats::var(log(run_sd / run_med))
        if (sd_spread >= 1.05 && is.finite(var_raw) && var_raw > 0 && var_adj < 0.5 * var_raw) {
          target_med <- stats::median(run_med)
          run_factors <- target_med / run_med
          applied <- "auto_grand_mean"
        } else {
          applied <- "none_additive_offset"
        }
      }
    }
  }
  summary_df <- data.frame(
    run_index = seq_len(n_runs),
    median_baseline = run_med,
    highfreq_sd = run_sd,
    median_tsnr = run_tsnr,
    scale_factor = run_factors,
    row.names = NULL
  )
  list(requested = scale_runs, applied = applied, run_factors = run_factors,
       voxel_scales = voxel_scales, summary = summary_df)
}

# Read one run at a time and bound the number of voxel time series converted
# to double at once. Keep only cross-products after each block.
comparison_image_stats <- function(image, slices, x, z, positions, labels, rho, roi_mean,
                                   tr = NA_real_, constant_voxels = "error",
                                   allowed_voxels = NULL, vox_scale = NULL) {
  parcels <- sort(unique(labels))
  region <- match(labels, parcels)
  n_vox <- length(positions)
  n_roi <- if (roi_mean) length(parcels) else 0L
  n_obs <- length(slices)
  strict <- identical(constant_voxels, "error")
  allowed <- if (is.null(allowed_voxels)) rep(TRUE, n_vox) else as.logical(allowed_voxels)
  yy <- rep(NA_real_, n_vox + n_roi)
  xy <- matrix(NA_real_, ncol(x), n_vox + n_roi)
  offset_img <- (as.double(slices) - 1) * prod(dim(image)[1:3])

  read_voxels <- function(vox_idx) {
    idx <- as.vector(outer(positions[vox_idx], offset_img, "+"))
    if (max(idx) > .Machine$integer.max) stop("Image exceeds RNifti's linear indexing range.")
    y <- matrix(image[idx], nrow = n_obs, byrow = TRUE)
    if (!is.null(vox_scale)) {
      if (length(vox_scale) == 1L) {
        if (vox_scale != 1) y <- y * vox_scale
      } else {
        y <- sweep(y, 2L, vox_scale[vox_idx], "*")
      }
    }
    if (strict && any(!is.finite(y))) stop("Non-finite BOLD value inside the fixed mask.")
    y
  }

  design_info <- NULL
  cascade <- identical(rho, "estimate")
  if (is.numeric(rho)) {
    strata <- list(list(
      ar_vec = c(rho, 0, 0, 0, 0), rho = rho, psi = rep(0, 4L),
      method = "supplied", n_voxels = n_vox, parcel = NA_real_
    ))
    stratum_id <- rep(1L, n_vox + n_roi)
    vox_noise <- comparison_noise_table(strata)
  } else {
    design_info <- l1_ar_prepare_design(z, x, slices)
    est <- l1_ar_estimate_run(read_voxels, n_vox, labels, design_info, slices,
                              tr = tr, cascade = cascade)
    strata <- est$strata
    stratum_id <- c(est$stratum_id, integer(n_roi))
    vox_noise <- comparison_noise_table(strata)
  }

  xx_by_stratum <- vector("list", length(strata))
  df_by_stratum <- integer(length(strata))
  valid_vox <- rep(FALSE, n_vox)
  y_sum <- if (roi_mean) matrix(0, n_obs, n_roi) else NULL
  valid_counts <- if (roi_mean) integer(n_roi) else NULL

  for (s in seq_along(strata)) {
    ar_vec <- strata[[s]]$ar_vec
    wz_wx <- l1_ar_whiten(list(z, x), slices, ar_vec, unit_marginal = TRUE)
    q <- qr(wz_wx[[1L]])
    if (q$rank >= n_obs) stop("Run nuisance terms exhaust the retained observations.")
    project_whitened <- function(values) {
      residual <- qr.resid(q, values)
      # QR roundoff can leave a constant or nuisance column with a tiny
      # positive sum of squares. Such a column carries no task information.
      negligible <- colSums(residual ^ 2) <= .Machine$double.eps ^ 2 * n_obs * colSums(values ^ 2)
      residual[, negligible] <- 0
      residual
    }
    projected_x <- project_whitened(wz_wx[[2L]])
    xx_by_stratum[[s]] <- crossprod(projected_x)
    df_by_stratum[s] <- n_obs - q$rank

    vox_in_s <- which(stratum_id[seq_len(n_vox)] == s)
    if (length(vox_in_s)) {
      s_chunks <- split(vox_in_s, ceiling(seq_along(vox_in_s) / 2048))
      for (chunk in s_chunks) {
        y_raw <- read_voxels(chunk)
        ok_fin <- colSums(!is.finite(y_raw)) == 0L
        y_work <- y_raw
        if (any(!ok_fin)) y_work[, !ok_fin] <- 0
        y_proj <- project_whitened(l1_ar_whiten(y_work, slices, ar_vec, unit_marginal = TRUE))
        yy_c <- colSums(y_proj ^ 2)
        ok_c <- ok_fin & is.finite(yy_c) & yy_c > 0
        valid_vox[chunk] <- ok_c
        if (any(ok_c)) {
          yy[chunk[ok_c]] <- yy_c[ok_c]
          xy[, chunk[ok_c]] <- crossprod(projected_x, y_proj[, ok_c, drop = FALSE])
        }
        if (strict && any(!ok_c)) {
          yy[chunk[!ok_c]] <- 0
        }
        if (roi_mean) {
          keep_roi <- ok_c & allowed[chunk]
          if (any(keep_roi)) {
            reg_k <- region[chunk[keep_roi]]
            y_k <- y_raw[, keep_roi, drop = FALSE]
            for (r in unique(reg_k)) {
              sel <- reg_k == r
              y_sum[, r] <- y_sum[, r] + rowSums(y_k[, sel, drop = FALSE])
              valid_counts[r] <- valid_counts[r] + sum(sel)
            }
          }
        }
      }
    }
  }

  roi_noise <- NULL
  valid_roi <- rep(FALSE, n_roi)
  if (roi_mean) {
    has_roi <- valid_counts > 0L
    y_roi <- matrix(0, n_obs, n_roi)
    if (any(has_roi)) {
      y_roi[, has_roi] <- sweep(y_sum[, has_roi, drop = FALSE], 2L, valid_counts[has_roi], "/")
    }
    if (is.numeric(rho)) {
      stratum_id[n_vox + seq_len(n_roi)] <- 1L
    } else {
      roi_est <- l1_ar_estimate_roi(y_roi, design_info, slices, tr, parcels, cascade = cascade)
      roi_noise <- comparison_noise_table(lapply(seq_along(roi_est), function(r) {
        c(roi_est[[r]], list(n_voxels = valid_counts[r]))
      }))
      existing_keys <- vapply(strata, function(s) paste(s$ar_vec, collapse = ","), character(1))
      for (r in seq_len(n_roi)) {
        key_r <- paste(roi_est[[r]]$ar_vec, collapse = ",")
        hit <- match(key_r, existing_keys)
        if (is.na(hit)) {
          hit <- length(strata) + 1L
          strata[[hit]] <- roi_est[[r]]
          existing_keys <- c(existing_keys, key_r)
        }
        stratum_id[n_vox + r] <- hit
      }
    }
    for (s in unique(stratum_id[n_vox + seq_len(n_roi)])) {
      roi_in_s <- which(stratum_id[n_vox + seq_len(n_roi)] == s)
      roi_active <- roi_in_s[has_roi[roi_in_s]]
      if (!length(roi_active)) next
      ar_vec <- strata[[s]]$ar_vec
      wz_wx <- l1_ar_whiten(list(z, x), slices, ar_vec, unit_marginal = TRUE)
      q <- qr(wz_wx[[1L]])
      if (q$rank >= n_obs) stop("Run nuisance terms exhaust the retained observations.")
      project_whitened <- function(values) {
        residual <- qr.resid(q, values)
        negligible <- colSums(residual ^ 2) <= .Machine$double.eps ^ 2 * n_obs * colSums(values ^ 2)
        residual[, negligible] <- 0
        residual
      }
      projected_x <- project_whitened(wz_wx[[2L]])
      if (s > length(xx_by_stratum) || is.null(xx_by_stratum[[s]])) {
        xx_by_stratum[[s]] <- crossprod(projected_x)
        df_by_stratum[s] <- n_obs - q$rank
      }
      y_r <- project_whitened(l1_ar_whiten(y_roi[, roi_active, drop = FALSE], slices, ar_vec,
                                           unit_marginal = TRUE))
      yy_r <- colSums(y_r ^ 2)
      ok_r <- is.finite(yy_r) & yy_r > 0
      valid_roi[roi_active] <- ok_r
      if (any(ok_r)) {
        cols_out <- n_vox + roi_active[ok_r]
        yy[cols_out] <- yy_r[ok_r]
        xy[, cols_out] <- crossprod(projected_x, y_r[, ok_r, drop = FALSE])
      }
      if (strict && any(!ok_r)) {
        yy[n_vox + roi_active[!ok_r]] <- 0
      }
    }
  }

  if (strict && (any(!valid_vox) || (roi_mean && any(!valid_roi)))) {
    n_vox_bad <- sum(!valid_vox)
    n_roi_bad <- if (roi_mean) sum(!valid_roi) else 0L
    stop("Constant response inside the comparison mask (", n_vox_bad, " voxel(s)",
         if (roi_mean && n_roi_bad > 0L) paste0(", ", n_roi_bad, " ROI mean(s)"), ").")
  }
  list(xx = xx_by_stratum[[1L]], xy = xy, yy = yy, df = df_by_stratum[1L],
       volumes = n_obs, stratum_id = stratum_id, strata = strata,
       xx_by_stratum = xx_by_stratum, df_by_stratum = df_by_stratum,
       noise = vox_noise, roi_noise = roi_noise,
       valid_vox = valid_vox, valid_roi = valid_roi)
}

comparison_visit_setup <- function(gpa, id, session, models, backend, model_backends = NULL) {
  metadata <- as.data.frame(gpa$run_data)
  keep_rows <- !is.na(metadata$id) & !is.na(metadata$session) &
    as.character(metadata$id) == as.character(id) &
    as.character(metadata$session) == as.character(session)
  metadata <- metadata[keep_rows, , drop = FALSE]
  if (!is.null(metadata$run_nifti_present)) metadata <- metadata[metadata$run_nifti_present %in% TRUE, , drop = FALSE]
  if (!is.null(metadata$exclude_run)) metadata <- metadata[metadata$exclude_run %in% FALSE, , drop = FALSE]
  if (!is.null(metadata$exclude_subject)) metadata <- metadata[metadata$exclude_subject %in% FALSE, , drop = FALSE]
  if (!nrow(metadata) || anyDuplicated(metadata$run_number)) stop("Missing or duplicate eligible runs.")
  metadata <- metadata[order(metadata$run_number), , drop = FALSE]
  caches <- lapply(models, function(m) {
    mb <- if (!is.null(model_backends)) model_backends[[m]] else NULL
    comparison_cache(gpa, m, backend, id, session, metadata, model_backends = mb)
  })
  info <- caches[[1L]]$runs
  if (!all(vapply(caches, function(c) identical(c$runs$run, info$run), logical(1)))) {
    stop("Candidates have different retained runs in their BDM caches.")
  }
  if (!all(vapply(caches, function(c) identical(c$runs, info), logical(1)))) {
    stop("Candidates have different BOLD images, retained volumes, or nuisance inputs.")
  }
  dropped_runs <- setdiff(metadata$run_number, info$run)
  metadata <- metadata[match(info$run, metadata$run_number), , drop = FALSE]
  list(metadata = metadata, caches = caches, info = info, dropped_runs = dropped_runs)
}

comparison_run_nuisance <- function(nuisance, times, drift, n, tr, high_pass_seconds) {
  if (length(times) <= drift + 1L) stop("Too few retained volumes after censoring and blocking.")
  z <- cbind(1, nuisance[times, , drop = FALSE])
  if (drift > 0L) z <- cbind(z, stats::poly(times, degree = drift))
  if (!is.null(high_pass_seconds)) {
    if (!is.finite(tr) || tr <= 0) stop("High-pass filtering requires the run TR.")
    harmonics <- floor(2 * n * tr / high_pass_seconds)
    if (harmonics >= n) stop("High-pass cutoff exceeds the Nyquist frequency.")
    z <- cbind(z, cos(outer((times - .5) * pi / n, seq_len(harmonics))))
  }
  z
}

# Lightweight pre-scan for constant_voxels = "intersect": find mask voxels that
# are finite and non-constant (positive post-nuisance variance) in every run/block.
comparison_visit_valid_voxels <- function(gpa, id, session, models, backend, target, drift,
                                          censor_column, single_run_gap, high_pass_seconds,
                                          scale_runs = "auto", model_backends = NULL) {
  setup <- comparison_visit_setup(gpa, id, session, models, backend, model_backends = model_backends)
  metadata <- setup$metadata
  info <- setup$info
  n_vox <- length(target$positions)
  valid <- rep(TRUE, n_vox)
  chunks <- split(seq_len(n_vox), ceiling(seq_len(n_vox) / 2048))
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
    if (scale_runs == "psc") {
      all_slices <- sort(unique(unlist(blocks))) + offset
      st <- comparison_run_scale_stats(image, all_slices, target$positions)
      valid <- valid & is.finite(st$mu) & st$mu > 0
    }
    for (j in seq_along(blocks)) {
      times <- blocks[[j]]
      z <- comparison_run_nuisance(nuisance, times, drift, n, info$tr[i], high_pass_seconds)
      slices <- times + offset
      n_obs <- length(slices)
      q <- qr(z)
      if (q$rank >= n_obs) stop("Run nuisance terms exhaust the retained observations.")
      offset_img <- (as.double(slices) - 1) * prod(dim(image)[1:3])
      for (chunk in chunks) {
        active <- chunk[valid[chunk]]
        if (!length(active)) next
        idx <- as.vector(outer(target$positions[active], offset_img, "+"))
        if (max(idx) > .Machine$integer.max) stop("Image exceeds RNifti's linear indexing range.")
        y <- matrix(image[idx], nrow = n_obs, byrow = TRUE)
        ok_fin <- colSums(!is.finite(y)) == 0L
        y_work <- y
        if (any(!ok_fin)) y_work[, !ok_fin] <- 0
        res <- qr.resid(q, y_work)
        rss <- colSums(res ^ 2)
        ok_var <- ok_fin & is.finite(rss) & rss > .Machine$double.eps ^ 2 * n_obs * colSums(y_work ^ 2)
        valid[active] <- ok_var
      }
    }
  }
  valid
}

comparison_resolve_run_variance <- function(runs, valid_vox, run_variance = c("auto", "weighted", "equal")) {
  run_variance <- match.arg(run_variance)
  run_names <- names(runs)
  n_runs <- length(runs)
  make_equal <- function(applied) {
    list(
      requested = run_variance,
      applied = applied,
      weights = rep(1, n_runs),
      shrinkage = 0,
      max_ratio = 1,
      runs = data.frame(
        run = run_names,
        raw_rel_var = rep(1, n_runs),
        shrunk_rel_var = rep(1, n_runs),
        weight = rep(1, n_runs),
        row.names = NULL
      )
    )
  }
  if (run_variance == "equal") return(make_equal("equal"))
  if (n_runs <= 1L) return(make_equal("auto_single_run"))

  v_idx <- which(valid_vox)
  n_v <- length(v_idx)
  if (!n_v) return(make_equal(paste0(run_variance, "_fallback_equal")))

  # Compute per-run, per-voxel residual variance under the common union of all
  # candidate task designs (invariant to which candidate model is true).
  s2 <- matrix(NA_real_, nrow = n_runs, ncol = n_v)
  df_res_run <- numeric(n_runs)
  df_run <- numeric(n_runs)
  for (r in seq_len(n_runs)) {
    run_r <- runs[[r]]
    df_run[r] <- run_r$df
    st_v <- run_r$stratum_id[v_idx]
    df_res_acc <- numeric(n_v)
    for (sf in unique(st_v)) {
      pos_in_v <- which(st_v == sf)
      cols_s <- v_idx[pos_in_v]
      xx_u <- run_r$xx_by_stratum[[sf]]
      df_s <- run_r$df_by_stratum[sf]
      eig <- eigen(0.5 * (xx_u + t(xx_u)), symmetric = TRUE)
      tol <- max(eig$values[1L], 0) * .Machine$double.eps * max(1L, nrow(xx_u)) * 100
      pos <- eig$values > tol
      rank_u <- sum(pos)
      df_res <- df_s - rank_u
      if (df_res >= 2L && rank_u > 0L) {
        proj <- crossprod(eig$vectors[, pos, drop = FALSE], run_r$xy[, cols_s, drop = FALSE])
        ssr <- colSums((proj ^ 2) / eig$values[pos])
        rss <- pmax(run_r$yy[cols_s] - ssr, 0)
        s2[r, pos_in_v] <- rss / df_res
        df_res_acc[pos_in_v] <- df_res
      } else {
        s2[r, pos_in_v] <- run_r$yy[cols_s] / max(df_s, 1L)
        df_res_acc[pos_in_v] <- max(df_s, 1L)
      }
    }
    df_res_run[r] <- stats::median(df_res_acc)
  }

  ok_v <- colSums(!is.finite(s2) | s2 <= 0) == 0L
  v_ok <- sum(ok_v)
  if (!v_ok) return(make_equal(paste0(run_variance, "_fallback_equal")))

  # Pool per-voxel log variance ratios across valid voxels to cancel static
  # voxel-to-voxel noise heterogeneity and isolate pure run-to-run variance shifts.
  log_s2 <- log(s2[, ok_v, drop = FALSE])
  d_log <- sweep(log_s2, 2L, colMeans(log_s2), "-")
  delta_raw <- apply(d_log, 1L, stats::median)
  delta_raw <- delta_raw - stats::weighted.mean(delta_raw, df_run)

  # Positive-part Empirical-Bayes (James-Stein) shrinkage toward homoscedasticity.
  # Conservative effective independent voxel count accounts for spatial smoothness.
  v_eff <- if (v_ok <= 4L) as.numeric(v_ok) else 4 + (v_ok - 4) / 4
  v_samp <- (1 - 1 / n_runs) * (2 / pmax(df_res_run, 2)) * (pi / 2) / v_eff
  s_obs <- mean(delta_raw ^ 2)
  s_noise <- mean(v_samp)
  shrinkage <- if (is.finite(s_obs) && s_obs > 0) max(0, 1 - s_noise / s_obs) else 0
  delta_shrunk <- shrinkage * delta_raw
  max_log <- log(20)
  delta_shrunk <- pmin(pmax(delta_shrunk, -max_log), max_log)
  delta_shrunk <- delta_shrunk - stats::weighted.mean(delta_shrunk, df_run)

  raw_rel_var <- exp(delta_raw)
  shrunk_rel_var <- exp(delta_shrunk)
  max_ratio <- max(shrunk_rel_var) / min(shrunk_rel_var)

  if (run_variance == "auto" && max_ratio < 1.15) {
    weights <- rep(1, n_runs)
    applied <- "auto_equal"
  } else {
    # Normalized so prod_r w_r^(df_r / sum df) == 1 (zero net visit Jacobian).
    weights <- exp(-delta_shrunk)
    applied <- if (run_variance == "auto") "auto_weighted" else "weighted"
  }

  list(
    requested = run_variance,
    applied = applied,
    weights = weights,
    shrinkage = shrinkage,
    max_ratio = max_ratio,
    runs = data.frame(
      run = run_names,
      raw_rel_var = raw_rel_var,
      shrunk_rel_var = shrunk_rel_var,
      weight = weights,
      row.names = NULL
    )
  )
}

comparison_visit <- function(gpa, id, session, models, backend, target, rho, drift,
                             censor_column, single_run_gap, g, bms, reference, nested, high_pass_seconds,
                             evidence_method = "uip", constant_voxels = "drop", weighting = "voxel",
                             scale_runs = "auto", run_variance = "auto", model_backends = NULL) {
  setup <- comparison_visit_setup(gpa, id, session, models, backend, model_backends = model_backends)
  metadata <- setup$metadata
  caches <- setup$caches
  info <- setup$info
  regressor_names <- stats::setNames(lapply(caches, "[[", "regressors"), models)
  model_index <- rep(seq_along(models), lengths(regressor_names))
  cols <- unname(split(seq_along(model_index), factor(model_index, levels = seq_along(models))))

  # Prepare per-run metadata/blocks and resolve multiplicative run scaling before scoring.
  run_prep <- vector("list", nrow(info))
  run_scale_stats <- vector("list", nrow(info))
  for (i in seq_len(nrow(info))) {
    if (scale_runs == "none") {
      header_i <- RNifti::niftiHeader(info$image[i])
      geometry <- roi_image_geometry(info$image[i])
      ndim <- as.integer(header_i$dim[1L])
      image <- NULL
    } else {
      image <- RNifti::readNifti(info$image[i], internal = TRUE)
      geometry <- roi_image_geometry(image)
      ndim <- length(dim(image))
    }
    actual <- geometry$volumes
    validate_roi_geometry(target$geometry, geometry, target$path, info$image[i], single_volume = FALSE)
    n <- info$volumes[i]
    drop <- info$drop[i]
    offset <- actual - n
    if (ndim != 4L || !offset %in% c(0, drop)) stop("Unexpected BOLD dimensions: ", info$image[i])
    nuisance <- comparison_aux(info$confounds[i], n, drop, "confound")
    censor_file <- if (!is.null(censor_column)) metadata[[censor_column]][i]
    censor <- comparison_aux(censor_file, n, drop, "censor")
    if (ncol(censor) && (ncol(censor) != 1L || any(!censor %in% 0:1))) stop("Expected binary censor vector.")
    keep <- if (ncol(censor)) censor[, 1L] == 1 else rep(TRUE, n)
    blocks <- comparison_blocks(n, keep, nrow(info) == 1L, single_run_gap)
    if (scale_runs != "none") {
      all_slices <- sort(unique(unlist(blocks))) + offset
      run_scale_stats[[i]] <- comparison_run_scale_stats(image, all_slices, target$positions)
    }
    run_prep[[i]] <- list(n = n, offset = offset, nuisance = nuisance, censor_file = censor_file,
                          blocks = blocks, x = do.call(cbind, lapply(caches, function(c) c$x[[i]])))
  }
  scaling <- comparison_resolve_scaling(run_scale_stats, scale_runs, constant_voxels)
  if (!is.null(scaling$summary)) scaling$summary$run <- info$run

  runs <- list()
  audit <- list()
  block_specs <- list()
  for (i in seq_len(nrow(info))) {
    rp <- run_prep[[i]]
    image <- RNifti::readNifti(info$image[i], internal = TRUE)
    vox_scale_i <- if (!is.null(scaling$voxel_scales)) {
      scaling$voxel_scales[[i]]
    } else if (scaling$run_factors[i] != 1) {
      scaling$run_factors[i]
    } else {
      NULL
    }
    for (j in seq_along(rp$blocks)) {
      times <- rp$blocks[[j]]
      z <- comparison_run_nuisance(rp$nuisance, times, drift, rp$n, info$tr[i], high_pass_seconds)
      name <- if (length(rp$blocks) == 1L) as.character(info$run[i]) else paste(info$run[i], j, sep = ".")
      runs[[name]] <- comparison_image_stats(image, times + rp$offset, rp$x[times, , drop = FALSE], z,
        target$positions, target$labels, rho, bms == "roi_mean", tr = info$tr[i],
        constant_voxels = constant_voxels, vox_scale = vox_scale_i)
      block_specs[[name]] <- list(image_path = info$image[i], slices = times + rp$offset,
        x = rp$x[times, , drop = FALSE], z = z, tr = info$tr[i], vox_scale = vox_scale_i)
      audit[[name]] <- list(run = info$run[i], image = info$image[i], volumes = times + rp$offset,
        confounds = info$confounds[i], censor = rp$censor_file,
        scale_factor = scaling$run_factors[i],
        noise = runs[[name]]$noise, roi_noise = runs[[name]]$roi_noise)
    }
  }

  run_names <- names(runs)
  n_vox <- length(target$positions)
  valid_vox <- Reduce(`&`, lapply(runs, `[[`, "valid_vox"))
  if (!any(valid_vox)) stop("No valid (non-constant, finite) voxels remain inside the comparison mask.")

  # Under constant_voxels = "drop" with bms = "roi_mean", if a voxel was valid
  # in one run of the visit but constant/dropout in another, recompute ROI-mean
  # stats for the affected run(s) using the visit's common valid voxels.
  if (bms == "roi_mean" && constant_voxels != "error") {
    for (name in run_names) {
      if (any(runs[[name]]$valid_vox != valid_vox)) {
        sp <- block_specs[[name]]
        img <- RNifti::readNifti(sp$image_path, internal = TRUE)
        runs[[name]] <- comparison_image_stats(img, sp$slices, sp$x, sp$z,
          target$positions, target$labels, rho, TRUE, tr = sp$tr,
          constant_voxels = constant_voxels, allowed_voxels = valid_vox,
          vox_scale = sp$vox_scale)
        audit[[name]]$noise <- runs[[name]]$noise
        audit[[name]]$roi_noise <- runs[[name]]$roi_noise
      }
    }
  }
  valid_roi <- if (bms == "roi_mean") Reduce(`&`, lapply(runs, `[[`, "valid_roi")) else logical(0)
  valid_outcomes <- which(c(valid_vox, valid_roi))

  var_info <- comparison_resolve_run_variance(runs, valid_vox, run_variance = run_variance)
  run_w <- var_info$weights
  for (ri in seq_along(run_names)) {
    audit[[run_names[ri]]]$weight <- run_w[ri]
    audit[[run_names[ri]]]$rel_var <- var_info$runs$raw_rel_var[ri]
  }

  n_outcomes <- length(runs[[1L]]$yy)
  total_volumes <- sum(vapply(runs, `[[`, integer(1), "volumes"))
  total_df <- sum(vapply(runs, `[[`, integer(1), "df"))
  total_yy_w <- Reduce(`+`, Map(function(r, w) w * r$yy, runs, as.list(run_w)))
  g_visit <- g %||% total_df

  single_stratum <- all(vapply(runs, function(r) length(r$strata) == 1L, logical(1)))
  outcome_groups <- if (single_stratum) {
    list(valid_outcomes)
  } else {
    sigs <- do.call(paste, c(lapply(runs, function(r) r$stratum_id[valid_outcomes]), sep = ":"))
    unname(split(valid_outcomes, factor(sigs, levels = unique(sigs))))
  }

  scores <- stats::setNames(lapply(models, function(m) {
    list(
      folds = stats::setNames(lapply(run_names, function(f) {
        list(score = rep(NA_real_, n_outcomes), error = rep(NA_real_, n_outcomes))
      }), run_names),
      evidence = rep(NA_real_, n_outcomes),
      rss = if (nested) rep(NA_real_, n_outcomes) else NULL
    )
  }), models)

  ref_idx <- match(reference, models)
  ref_cols <- cols[[ref_idx]]
  nested_ok <- if (nested) rep(TRUE, length(models)) else NULL

  for (o_idx in outcome_groups) {
    g_runs <- Map(function(r, w) {
      sf <- r$stratum_id[o_idx[1L]]
      df_sf <- r$df_by_stratum[sf]
      list(xx = w * r$xx_by_stratum[[sf]], xy = w * r$xy[, o_idx, drop = FALSE],
           yy = w * r$yy[o_idx], df = df_sf, volumes = r$volumes,
           log_jac = 0.5 * df_sf * log(w))
    }, runs, as.list(run_w))
    total_g <- Reduce(add_comparison_stats, g_runs)
    training_g <- lapply(seq_along(g_runs), function(f) Reduce(add_comparison_stats, g_runs[-f]))
    g_scores <- Map(function(columns, model) {
      tryCatch(comparison_model_scores(g_runs, training_g, columns, total_g, g %||% total_g$df,
                                       nested, evidence = evidence_method, run_weights = run_w),
               error = function(e) stop(model, ": ", conditionMessage(e), call. = FALSE))
    }, cols, models)
    for (mi in seq_along(models)) {
      m <- models[mi]
      for (f in run_names) {
        scores[[m]]$folds[[f]]$score[o_idx] <- g_scores[[mi]]$folds[[f]]$score
        scores[[m]]$folds[[f]]$error[o_idx] <- g_scores[[mi]]$folds[[f]]$error
      }
      scores[[m]]$evidence[o_idx] <- g_scores[[mi]]$evidence
      if (nested) scores[[m]]$rss[o_idx] <- g_scores[[mi]]$rss
    }
    if (nested) {
      ref_diag <- diag(total_g$xx[ref_cols, ref_cols, drop = FALSE])
      for (mi in seq_along(cols)) {
        if (!nested_ok[mi]) next
        candidate <- cols[[mi]]
        extra <- length(candidate) - length(ref_cols)
        residual_df <- total_g$df - length(candidate)
        if (residual_df <= 0 || extra <= 0) {
          nested_ok[mi] <- FALSE
          next
        }
        proj <- forwardsolve(t(g_scores[[mi]]$chol_xx), total_g$xx[candidate, ref_cols, drop = FALSE])
        unexplained <- 1 - colSums(proj ^ 2) / ref_diag
        if (any(!is.finite(unexplained) | unexplained > 1e-10)) {
          nested_ok[mi] <- FALSE
        }
      }
    }
  }

  vox <- seq_len(n_vox)
  valid_idx <- which(valid_vox)
  visit_weights <- if (all(valid_vox)) {
    target$weights
  } else if (weighting == "voxel") {
    rep(1 / length(valid_idx), length(valid_idx))
  } else {
    v_labels <- target$labels[valid_idx]
    v_parcels <- sort(unique(v_labels))
    v_index <- match(v_labels, v_parcels)
    1 / (length(v_parcels) * tabulate(v_index)[v_index])
  }
  ref <- scores[[reference]]
  avg <- function(values) sum(values[valid_idx] * visit_weights)
  fold_table <- do.call(rbind, lapply(models, function(m) {
    do.call(rbind, lapply(run_names, function(f) {
      fold <- scores[[m]]$folds[[f]]
      data.frame(id = id, session = session, fold = f, model = m, volumes = runs[[f]]$volumes,
        log_score = avg(fold$score), squared_error = avg(fold$error), null_error = avg(runs[[f]]$yy),
        predictive_r2 = 1 - sum((fold$error[valid_idx] / runs[[f]]$yy[valid_idx]) * visit_weights))
    }))
  }))
  deltas <- lapply(scores, function(s) {
    Reduce(`+`, Map(function(a, b) a$score[vox] - b$score[vox], s$folds, ref$folds))
  })
  evidence <- switch(bms, none = NULL, roi_mean = n_vox + seq_along(target$parcels), voxelwise = vox)
  if (length(evidence)) {
    evidence <- do.call(cbind, lapply(scores, function(s) s$evidence[evidence] - ref$evidence[evidence]))
  }
  # Only report incremental in-sample diagnostics for a genuine nested extension.
  diagnostics <- if (nested) lapply(seq_along(cols), function(i) {
    if (!nested_ok[i]) return(NULL)
    candidate <- cols[[i]]
    extra <- length(candidate) - length(ref_cols)
    residual_df <- total_df - length(candidate)
    cand_rss <- pmax(scores[[i]]$rss[vox], 0)
    gain <- pmax(ref$rss[vox] - cand_rss, 0)
    list(delta_r2 = gain / total_yy_w[vox],
         partial_f = ifelse(cand_rss > 0, (gain / extra) / (cand_rss / residual_df),
                            ifelse(gain > 0, Inf, 0)),
         df = c(extra, residual_df))
  })
  if (nested) names(diagnostics) <- models
  list(folds = fold_table, deltas = deltas, evidence = evidence, nested = Filter(Negate(is.null), diagnostics),
       volumes = total_volumes, valid_vox = valid_vox, valid_roi = valid_roi,
       audit = list(runs = audit, dropped_runs = setup$dropped_runs, regressors = regressor_names,
         caches = vapply(caches, "[[", character(1), "file"),
         evidence = evidence_method, g = if (evidence_method == "uip") g_visit else NA_real_,
         scaling = list(requested = scaling$requested, applied = scaling$applied, runs = scaling$summary),
         variance = list(requested = var_info$requested, applied = var_info$applied,
           shrinkage = var_info$shrinkage, max_ratio = var_info$max_ratio, runs = var_info$runs),
         valid_voxels = sum(valid_vox), dropped_voxels = sum(!valid_vox)))
}
