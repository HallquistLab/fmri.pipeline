# Changelog

## fmri.pipeline (development version)

- Pipeline cleanup saves the merged GPA atomically before refreshing
  status and again after all scans finish. Set
  `gpa$parallel$cleanup_time` to change the new two-hour scheduler
  limit.
- [`combine_feat_l3_to_afni()`](https://hallquistlab.github.io/fmri.pipeline/reference/combine_feat_l3_to_afni.md)
  explains how to recover missing FSL L3 metadata from the matching
  batch cache if cleanup was interrupted.
- When Slurm accounting is available,
  [`get_tracked_job_status()`](https://hallquistlab.github.io/fmri.pipeline/reference/get_tracked_job_status.md)
  and
  [`diagnose_pipeline()`](https://hallquistlab.github.io/fmri.pipeline/reference/diagnose_pipeline.md)
  record confirmed scheduler failures in SQLite. Use
  `get_tracked_job_status(..., reconcile = FALSE)` for a read-only
  query.

## fmri.pipeline 0.5-2

### Level-1 task model comparison and Bayesian model selection

- Add
  [`compare_l1_models()`](https://hallquistlab.github.io/fmri.pipeline/reference/compare_l1_models.md)
  to compare named pipeline-convolved level-1 task designs across runs
  and participants using leave-one-run-out predictive scoring and
  random-effects Bayesian model selection (RFX-BMS), independent of
  native GLM estimation. See the new [model selection
  vignette](https://hallquistlab.github.io/fmri.pipeline/articles/model-selection.html).
- Support four Bayesian prior and evidence formulations via `evidence`:
  fixed-g unit-information prior (`"uip"`, default), Zellner-Siow Cauchy
  mixture (`"zs"`), Liang et al. (2008) hyper-g/n (`"hyper_gn"`), and
  MACS cross-validated log model evidence (`"cvlme"` / `cvBMS`).
- Adapt MEDuSA’s fast two-pass pooled REML `AR(1) x AR(q)` temporal
  autocorrelation estimator and exact gapped-clock Cholesky whitening in
  C++ (`rho = "estimate"` default, `"ar1"`, or scalar).
- Add
  [`l1_model_bms()`](https://hallquistlab.github.io/fmri.pipeline/reference/l1_model_bms.md)
  (with
  [`print.l1_model_bms()`](https://hallquistlab.github.io/fmri.pipeline/reference/l1_model_bms.md))
  and compiled C++ voxelwise RFX-BMS (monotone SQUAREM variational
  Bayes + Gauss-Kronrod exceedance quadrature) for `bms = "roi_mean"`
  and whole-brain `bms = "voxelwise"`.
- Handle real-world multi-run data with configurable
  dropout/constant-voxel policies (`constant_voxels = "drop"`,
  `"intersect"`, or `"error"` with `$coverage` and `$mask_audit`), safe
  multiplicative run scaling (`scale_runs = "auto"`, `"none"`,
  `"grand_mean"`, `"psc"`), Empirical-Bayes GLS cross-run precision
  weighting (`run_variance = "auto"`, `"weighted"`, `"equal"`),
  participant-level parallelism (`ncores`), multi-backend selection
  (`backend`, `allow_bdm_refit`), automatic alignment of runs dropped
  during L1 setup, and [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) S3 methods.

## fmri.pipeline 0.5-1

- GLM jobs use the site’s software setup from
  `parallel$compute_environment`. Leave entries empty when R and the
  selected engines are already available on the compute nodes. FEAT,
  SPM, and `3dLMEr` workers stop if setup fails. FEAT also releases the
  failed job’s reservations so it can be retried.
- [`run_glm_pipeline()`](https://hallquistlab.github.io/fmri.pipeline/reference/run_glm_pipeline.md)
  warns if required software appears unavailable on the submission host
  and proceeds with submission. The first job checks the software in the
  compute environment. Finalized reruns use
  `validate_compute_environment` and skip the full configuration and
  NIfTI checks performed by `finalize_configuration`.
- Family-wise error (FWE) correction workers apply the configured
  `global` and `r` commands before selecting `Rscript`. The selected R
  installation supplies the built-in correction worker for local, Slurm,
  and TORQUE runs.

## fmri.pipeline 0.5

The new [GLM engine
guide](https://hallquistlab.github.io/fmri.pipeline/articles/glm-engines.html)
follows one task contrast from the time series to the group model in
FSL, AFNI, and SPM. It also shows how to use FSL estimates in an AFNI
longitudinal model.

### SPM correctness

- Reject missing or non-estimable contrast terms and resolve group input
  maps by their actual SPM contrast names rather than contrast
  positions.
- Isolate compressed inputs by analysis and run; align leading scan
  drops and nuisance rows and fail when requested confounds cannot be
  used.
- Invalidate stale setup from changed designs, settings, contrasts, or
  source files. Stop execution at the first failed stage and validate
  all expected outputs before marking L1 or L3 fits complete. Older fits
  need one new run to acquire the validation metadata.

### FSL FEAT estimation

- FEAT results now report the requested and actual higher-level
  estimator and outlier deweighting, including the number of slices
  recovered with FLAME1. These fields are available in refreshed status
  and
  [`lookup_feat_outputs()`](https://hallquistlab.github.io/fmri.pipeline/reference/lookup_feat_outputs.md).

- L1, L2 and L3 save the model specification beside the FSF. Changes to
  model inputs or lower-level fits invalidate dependent results. Status
  checks require a validated design and readable statistical images.
  Older fits with only a completion marker need model setup and
  estimation again. Setup leaves their output directories in place;
  execution archives stale fits unless the folder policy is `keep`.

- FEAT setup checks retained volumes and requested confounds before
  estimation. Configure fit destinations through `output_locations` so
  each FSF owns its output.

- Submission reserves each FSF until the job finishes. If a scheduler
  cancels a job before it starts or interrupts its workers, verify the
  job and descendants have stopped before removing the corresponding
  `.fsf.lock` directory.

### AFNI estimation backend

- Add subject/session AFNI GLMs using pipeline-convolved regressors,
  run-specific baselines and nuisance terms, censoring, and REML
  (default) or OLS estimation.
- Export named contrast and t-statistic NIfTIs, residuals, design
  matrices, and manifests; track completion only when all expected
  outputs are present.
- Support AFNI-produced inputs for ordinary group OLS and existing
  longitudinal `3dLMEr` models, while preserving explicitly selected FSL
  producer workflows.
- Integrate AFNI setup, Slurm/TORQUE/local submission, dependencies,
  status refresh, resource defaults, and upgrades of the previous
  serialized AFNI placeholder. Runs are combined within L1; no
  standalone AFNI L2 model is estimated.

### Factorial GLM correctness

- Automatic custom AFNI GLTs now reject non-unit quantitative
  coefficient weights and combinations of slopes, which AFNI cannot
  express in this form, instead of misinterpreting them as covariate
  evaluation offsets. Single slopes with weight `+1` and explicit
  `lmer_glt_codes` covariate offsets remain supported.
- Preserve signed L1 formula weights during convolution, exclude
  post-scan or omitted trials from formula-rank diagnostics, and exclude
  canonical factor padding from continuous-covariate reference values.
- Write FSL L3 contrasts on the same reduced basis as their design and
  retain analysis-specific COPE numbering across models, contrasts, and
  mixed per-session/pooled setups during setup and FEAT output lookup.
- Generate AFNI slope differences within the requested conditioning
  slices. Marginal AFNI GLTs now preserve supported weighting schemes
  across contrast families and reject joint or slice-varying cell
  weights that AFNI’s factor-by-factor GLT syntax cannot express. Define
  a joint-cell factor for those weights, or explicitly request
  `weights = "equal"`.
- Retain estimable L1 cell means after run-specific alias reduction
  while still rejecting non-estimable contrasts and missing lower-level
  outputs.

### MEDuSA extracted to standalone `medusa` package

- Extracted all MEDuSA deconvolution, cross-run HRF estimation,
  event-locked alignment, operator-based epoch regression, connectivity
  repair, NIfTI backprojection (`backproject_medusa()`), and multilevel
  modeling
  ([`mixed_by()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`meta_mixed_by()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`jlmer()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md))
  workflows into the standalone
  [`medusa`](https://github.com/HallquistLab/medusa) package.
- Retained [`.Deprecated()`](https://rdrr.io/r/base/Deprecated.html)
  forwarding wrappers in `fmri.pipeline` for legacy pre-PR-42 entry
  points
  ([`voxelwise_deconvolution()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`deconvolve_nlreg()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`deconvolve_nlreg_resample()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`deconvolve_reglin()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`event_lock_ts()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`get_medusa_interpolated_ts()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`get_medusa_compression_score()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`compress_mts_pca()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`evt_align_decon_files()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`run_decon_alignment()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  `fmri_ts`,
  [`mixed_by()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  [`meta_mixed_by()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md),
  and
  [`jlmer()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md)),
  which emit a deprecation warning and delegate automatically to
  `medusa` when installed. Unreleased post-PR-42 MEDuSA exports now live
  exclusively in `medusa`.
- Streamlined `DESCRIPTION` dependencies by removing MEDuSA-only
  packages (`broom.mixed`, `bayestestR`, `brms`, `geigen`, `JuliaCall`,
  `repair`, and `rstanarm`) and declaring `Enhances: medusa`.

## fmri.pipeline 0.4-1

### Confound cache invalidation and batch exit status

- Confound caches now record settings, demeaning, run inputs, and
  source-file fingerprints. Changes rebuild confounds, column metadata,
  exclusion decisions, and truncation data together, including cached
  raw confound and motion inputs. Original image provenance prevents
  repeated volume dropping when finalized run data are reused. Legacy
  caches rebuild from original inputs; a previously truncated run
  without provenance requires its original image and volume count.
  Existing fitted models must still be explicitly re-estimated after
  changes.

- Generated batch scripts now retain nonzero task exit statuses in both
  serial and background execution, wait for every background task, and
  preserve failures through cleanup. Each task runs in its own subshell
  with `set -e`; setup and cleanup failures also produce a nonzero
  status. Standard shell rules for conditionals and pipelines still
  apply. \## L2 model refitting and concatenated confounds

- L2 refits now preserve configured covariate transformations and factor
  reference levels. Transformation parameters are recomputed from
  complete retained runs within each subject/session or pooled subject,
  according to the L2 scope.

- Concatenated L1 confounds now keep each session/run’s spike regressors
  separate, with zeros outside that run. Single-spike regressors retain
  their matrix shape and column names so they are correctly identified
  during concatenation.

- Existing analyses need regenerated per-run confounds (including column
  metadata), concatenated confounds, and L2 designs, followed by
  re-estimation of affected models.

### Declarative FWE correction workflow

- Added a serializable
  [`fwe_spec()`](https://hallquistlab.github.io/fmri.pipeline/reference/fwe_spec.md)
  API for describing level-3 FWE corrections with semantic
  model/contrast selectors, method options, correction masks, and
  scheduler settings. Specifications can be read from and written to
  YAML.

- Added pTFCE plan and execution support through
  [`plan_fwe_correction()`](https://hallquistlab.github.io/fmri.pipeline/reference/plan_fwe_correction.md),
  [`run_fwe_plan()`](https://hallquistlab.github.io/fmri.pipeline/reference/run_fwe_plan.md),
  and
  [`refresh_fwe_plan()`](https://hallquistlab.github.io/fmri.pipeline/reference/refresh_fwe_plan.md).
  A single specification can fan out across all selected level-3
  z-statistic maps, with explicit preflight status for required inputs
  and optional dry-run command inspection.

- Added persistent FWE result snapshots and artifact manifests via
  [`collect_fwe_results()`](https://hallquistlab.github.io/fmri.pipeline/reference/collect_fwe_results.md)
  and
  [`fwe_result_artifacts()`](https://hallquistlab.github.io/fmri.pipeline/reference/fwe_result_artifacts.md),
  providing stable, semantically selectable output paths for downstream
  analyses.

### ROI extraction and scheduler error handling

- ROI extraction now validates every statistic image against the mask’s
  spatial dimensions, voxel sizes, units, and transform before indexing.
  Misaligned inputs stop extraction with a resampling/registration
  diagnostic. Reported coordinates use the same sform-first transform as
  the geometry checks.
- Completed L3 ROI extraction using the shared group-output lookup,
  preserving lower-level contrast identities and pooled/per-session
  metadata without duplicating maps for each subject. Group-only
  extraction no longer requires lower-level setup tables, and L1-to-L3
  analyses are supported.
- Slurm cancellations, including `CANCELLED by <uid>` responses, are
  terminal failures in
  [`wait_for_job()`](https://hallquistlab.github.io/fmri.pipeline/reference/wait_for_job.md).
  Failed submissions with `fail_on_error = FALSE` warn and return `NULL`
  without attempting to track a nonexistent job.
- Removed the redundant package reload from test setup and added
  package-local command guards so unit tests fail on unmocked scheduler
  submissions.

### Bug fixes in `build_design_matrix` / `fmri.stimulus` convolution

- **Fix: overlapping events silently overwritten during stimulus
  construction.** `construct_stimulus` (inside `fmri.stimulus`) used
  assignment (`stim[idx] <- values[i]`) when building the microtime
  stimulus vector. When two events overlapped in time (e.g.,
  long-duration events with short ITIs), later events overwrote earlier
  ones, silently producing incorrect regressors. Fixed to use additive
  accumulation (`stim[idx] <- stim[idx] + values[i]`), which is correct
  by linearity of convolution. This affected all normalization modes
  (`none`, `durmax_1`, `evtmax_1`).

- **Fix: microtime bin truncation causing position-dependent convolution
  peaks.** Floating-point arithmetic in `fmri.stimulus` when converting
  onset times to microtime bins could produce values like `2013.999...`
  instead of `2014`, which R then truncated to the wrong bin. This
  shifted events by one microtime step, causing identical events at
  different run positions to have ~0.4% different peak amplitudes. Fixed
  by applying [`round()`](https://rdrr.io/r/base/Round.html) to
  microtime onset and duration indices.

- **Optimized `evtmax_1` normalization.** Replaced the previous approach
  of N separate full-run FFT convolutions (one per event) with
  precomputed HRF peaks via small padded windows, followed by a single
  combined convolution. This also eliminates the previous fragile
  workaround for end-of-run events (re-convolving at the center of the
  run to estimate the “true” peak). Speedups of 2-9x depending on number
  of events, number of unique durations, and run length.

- Thread `microtime_resolution` parameter through `convolve_regressor`
  to ensure peak lookups and grid-phase computation always use the same
  resolution as the main convolution.

- **Fix: insufficient convolution padding with sub-second TRs.**
  `convolve_stimulus` used a fixed 20-TR padding for edge-effect
  suppression, which at TR=0.5s was only 10 seconds — not enough for the
  double-gamma HRF undershoot to decay (still ~-0.02 at 20s). Changed to
  30 seconds of absolute time padding regardless of TR, preventing
  circular convolution artifacts near run boundaries in multiband
  acquisitions.

### Repeated timing rows and within-trial occurrences

- Fixed L1 setup for occurrence-keyed signals when subject events are
  aggregated as a `data.table`. The occurrence validation added in July
  used data-frame column-selection syntax that `data.table` interpreted
  as a request for a literal `join_cols` column, causing every affected
  design build to fail and leaving an empty FSL setup table.

- [`run_feat_sepjobs()`](https://hallquistlab.github.io/fmri.pipeline/reference/run_feat_sepjobs.md)
  now validates its FSL setup table before model filtering and reports a
  clear upstream-setup diagnostic instead of the misleading
  `object 'l1_model' not found` error.

- Pipeline inputs and time-series multipliers now copy incoming
  `data.table`s to ordinary `data.frame`s only when necessary. Fresh
  `rbindlist()` aggregations are likewise normalized at data-frame API
  boundaries without copying caller-owned objects or converting existing
  data.frames.

- [`mixed_by()`](https://hallquistlab.github.io/fmri.pipeline/reference/medusa-deprecated.md)
  and
  [`fill_atlas_with_stats()`](https://hallquistlab.github.io/fmri.pipeline/reference/fill_atlas_with_stats.md)
  now isolate their internal `data.table` operations from caller-owned
  inputs. Keying, sorting, and conversion inside these functions no
  longer change an input object’s class, key, or row order by reference.

- `trial_data` now supports ragged timing rows: a row may contain
  trial-level timings alongside a within-trial occurrence, and sparse
  onset columns use `NA` to indicate no occurrence on that row. Trial
  identifiers may be `NA` for free-running occurrences.

- Exact duplicate timing/value records are collapsed before convolution
  to prevent copied trial rows from inflating regressors. Set
  `keep_duplicate_occurrences: true` on a YAML signal to retain them.

- Parametric modulators and within-subject factors now align to an
  internal timing-occurrence key, rather than `run_number + trial`, so
  repeated trials do not create many-to-many joins. Modulator values
  must be present on each modeled timing row; missing values omit that
  occurrence.

- Beta-series signals now require exactly one distinct timing occurrence
  per trial after duplicate collapse and reject missing trial
  identifiers or ambiguous multi-occurrence trials.

- Removed unused `subtrial` classes, mappings, arguments, and
  documentation.

### Backend system overhaul

- Per-level and per-model backend selection via `gpa$level_backends`,
  `execution_backend`, and `producer_backend` fields
- Artifact-based dependency resolution: backends now declare which
  artifacts they produce and require, and the pipeline validates these
  at submission time
- Preflight report logged at pipeline start showing resolved backends,
  producer mappings, and artifact satisfaction for each analysis level
- [`harvest_l3_inputs()`](https://hallquistlab.github.io/fmri.pipeline/reference/harvest_l3_inputs.md)
  replaces the former
  [`harvest_fsl_copes()`](https://hallquistlab.github.io/fmri.pipeline/reference/harvest_fsl_copes.md)
  with a dispatcher that routes to backend-specific harvesters based on
  the declared `producer_backend`
- Run-time backend overrides via `level_backends` and
  `backend_overrides` arguments to
  [`run_glm_pipeline()`](https://hallquistlab.github.io/fmri.pipeline/reference/run_glm_pipeline.md)

### FSL/FLAME backend reliability

- **Fix: FSL L3 jobs now wait on the backend-specific L2 producer job.**
  FSL L3 setup/run jobs now depend on `setup_run_l2_fsl` when they
  consume FSL L2 outputs, avoiding races where L3 setup could start
  before the FSL L2 cache and FEAT outputs were ready.

- **Improved slice-parallel FLAME1+2 recovery.** The local
  `flame_runner` keeps FSL’s default z-slice FLAME parallelization, but
  no longer fails the full model immediately when one FLAME12 slice
  crashes. Failed `--runmode=flame12` slice commands are retried as
  `--runmode=flame1`, with FLAME12-only MCMC options removed from the
  retry command.

- **Surfaced FLAME12 slice fallbacks in logs.** When a slice is
  recovered by FLAME1, the failed FLAME12 slice log directory is moved
  aside as `statsNNNN.flame12_failed.*`, and the FEAT directory receives
  a `flame_runner_fallbacks.tsv` audit file. These records are also
  promoted into the level-specific `lgr` model-estimation logs
  (`logs/l1_estimation.*`, `logs/l2_estimation.*`, or
  `logs/l3_estimation.*`) as warnings so users can see that estimation
  recovered by falling back to FLAME1 for one or more slices.

### Level 1 setup refactor

- Refactor `setup_l1_models` into smaller helper functions
  (`setup_l1_subject`, `load_cached_l1_bdm`, `drop_runs_without_events`)
- Improved `build_design_matrix` error messages for missing
  onset/duration columns and empty event tables

### Other improvements

- Support for SPM-style concatenated run handling at Level 1
- AFNI `3dLMEr` Level 3 execution backend with automatic `-qVars`
  detection and `dataTable.txt` generation
- Backend specification defaults (`default_glm_backend_specs`) for FSL,
  SPM, and AFNI
- [`lookup_feat_outputs()`](https://hallquistlab.github.io/fmri.pipeline/reference/lookup_feat_outputs.md)
  now returns stable, level-specific `$l1`, `$l2`, and `$l3` tables by
  default, with an explicit `format = "long"` option. L2 passthroughs
  are represented as logical L2 rows and identify their L1
  materialization and source image.

## fmri.pipeline 0.2-1

- Fix to use `run_data$tr` inside `build_design_matrix` call
- Always include evt_time 0 in event-aligned outputs for MEDuSA
- Provide `time_audit` argument in event alignment to output additional
  columns pertaining to alignment timing
- include `volume` as column in outputs of `voxelwise_deconvolution` to
  support time audits
