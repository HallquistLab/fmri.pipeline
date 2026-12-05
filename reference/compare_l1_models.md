# Compare first-level task designs within and across participants

Score named pipeline-convolved task designs on held-out BOLD runs. Fits
use shared task coefficients within each visit and separate nuisance
terms in each run. The required inputs are the BDM caches from L1 setup
and original run images. This is a common refit, independent of native
engine estimation.

## Usage

``` r
compare_l1_models(
  gpa,
  l1_model_names,
  mask_file,
  reference = l1_model_names[1L],
  weighting = c("voxel", "parcel"),
  bms = c("none", "roi_mean", "voxelwise"),
  evidence = c("uip", "zs", "hyper_gn", "cvlme"),
  rho = "estimate",
  drift = 1L,
  censor_column = NULL,
  g = NULL,
  single_run_gap = NULL,
  bootstrap = 2000L,
  nested = FALSE,
  high_pass_seconds = NULL,
  constant_voxels = c("drop", "intersect", "error"),
  scale_runs = c("auto", "none", "grand_mean", "psc"),
  run_variance = c("auto", "weighted", "equal"),
  on_error = c("stop", "exclude"),
  backend = NULL,
  allow_bdm_refit = FALSE,
  ncores = 1L
)

# S3 method for class 'l1_model_comparison'
plot(x, ...)

# S3 method for class 'l1_model_comparison'
print(x, digits = 4L, ...)

# S3 method for class 'l1_model_comparison'
summary(object, ...)

# S3 method for class 'summary.l1_model_comparison'
print(x, digits = 4L, ...)
```

## Arguments

- gpa:

  Pipeline configuration after L1 setup.

- l1_model_names:

  At least two distinct model names.

- mask_file:

  Path to a prespecified 3D NIfTI on the BOLD grid. Positive integer
  values identify parcels, zero is background.

- reference:

  Model for paired differences and nested diagnostics.

- weighting:

  Average over voxels or give each nonempty parcel equal weight.

- bms:

  Optional random-effects analysis of full-data log evidence for each
  parcel-mean time series or each voxel. Default disables BMS.

- evidence:

  Bayesian prior and model-evidence formulation. `"uip"` (default) uses
  Zellner's g-prior with fixed `g` (unit-information prior `g = df` by
  default) and full-data log marginal likelihood for BMS. `"zs"`
  integrates out `g` under the Zellner-Siow Cauchy mixture
  `g ~ InvGamma(1/2, df/2)` (Liang et al., 2008). `"hyper_gn"` uses the
  Liang et al. (2008) hyper-g/n prior (`a = 3`). `"cvlme"` uses the Soch
  et al. (2016) MACS cross-validated log model evidence with a
  non-informative Normal-Gamma base prior, summing held-out fold log
  model evidences for `cvBMS`.

- rho:

  Temporal autocorrelation handling, common across candidate models
  within each run and noise stratum. Default `"estimate"` uses MEDuSA's
  fast two-pass pooled REML `AR(1) x AR(q)` cascade (automatically
  collapsing to `AR(1)` when higher-order residual PACFs are
  negligible). Use `"ar1"` for pooled REML `AR(1)` only, or supply a
  prespecified numeric scalar strictly between -1 and 1 (e.g., `0` for
  independent errors after nuisance adjustment).

- drift:

  Nonnegative polynomial drift degree, including a run intercept.

- censor_column:

  Optional run_data column of binary censor files (one means retain).
  Uses the configured AFNI column when applicable.

- g:

  Positive multiplier in Zellner's g-prior when `evidence = "uip"`.
  Default is the visit's nuisance-adjusted observation count. The prior
  uses only the design.

- single_run_gap:

  Optional positive number of central volumes to omit when splitting a
  single-run visit into two blocks. Default requires two runs.

- bootstrap:

  Number of paired participant bootstrap samples for percentile
  intervals. Use set.seed() for reproducibility. Zero disables
  intervals.

- nested:

  Include within-visit incremental R-squared and partial F maps for
  candidates whose task column space strictly contains the reference.

- high_pass_seconds:

  Optional cosine high-pass cutoff period in seconds. Slower components
  enter the common run nuisance design.

- constant_voxels:

  Policy for voxels inside `mask_file` that are constant (zero
  post-nuisance variance) or non-finite in a run. `"drop"` (default)
  drops invalid voxels within each visit while keeping all candidate
  models paired on the same valid voxels, renormalizing parcel weights
  over valid voxels, and reporting group voxel coverage in `$coverage`
  and `$mask_audit`. `"intersect"` pre-scans eligible runs and restricts
  the entire comparison (including `bms = "roi_mean"`) to the common
  intersection of voxels valid across every run of every included
  participant. `"error"` fails closed at the first constant or
  non-finite voxel.

- scale_runs:

  Multiplicative BOLD run scaling applied before noise estimation and
  model scoring. `"auto"` (default) checks whether runs within a visit
  share a common positive scale; already-scaled data (e.g., percent
  signal change or grand-mean normalized), demeaned/zero-mean BOLD, and
  pure additive run offsets are left untouched, while genuine
  multiplicative scanner gain shifts across runs (where both baseline
  median and high-frequency noise SD shift together) are aligned to the
  visit's median run intensity. `"none"` disables scaling.
  `"grand_mean"` rescales each run's positive mask median to 10,000
  (FEAT-style), and `"psc"` rescales each positive-baseline voxel in
  each run to mean 100 (percent signal change). Explicit `"grand_mean"`
  and `"psc"` fail closed if BOLD baselines appear demeaned or
  non-positive.

- run_variance:

  Cross-run heteroscedasticity handling within each visit. `"auto"`
  (default) estimates each run's relative residual variance from the
  common whitened union of candidate task designs (pooled across valid
  mask voxels as the median per-voxel log-variance ratio with
  positive-part Empirical-Bayes shrinkage toward homoscedasticity) and
  applies inverse-variance GLS precision weights (\\\sigma_r^2 =
  \sigma^2 / w_r\\, normalized so \\\prod_r w_r^{\mathrm{df}\_r / \sum
  \mathrm{df}} = 1\\ with exact fold Jacobians
  \\\frac{1}{2}\mathrm{df}\_f \log w_f\\) whenever the shrunk run-to-run
  variance ratio is at least 1.15; homoscedastic visits remain equally
  weighted. `"weighted"` always applies the shrunk inverse-variance
  precision weights, and `"equal"` enforces equal run variance (\\w_r =
  1\\).

- on_error:

  Stop at incomplete input (default) or exclude the participant and
  record the failed visit and reason for every candidate.

- backend:

  Optional L1 backend name (`"afni"`, `"fsl"`, or `"spm"`) to select
  when `gpa` is configured with multiple L1 backends. When `NULL`
  (default), automatically selects the unique shared compatible backend
  and errors if multiple compatible backends are configured or none are
  shared.

- allow_bdm_refit:

  Logical; if `FALSE` (default), requires an AFNI or preconvolved FSL
  (`gpa$use_preconvolve = TRUE`) L1 backend whose native engine uses the
  exact pipeline-convolved BDM regressors. Set to `TRUE` to opt in to
  scoring non-preconvolved FSL or separate-session SPM pipelines using
  their saved pipeline-convolved BDM designs (`d_obj$design_convolved`)
  as a common refit (pooled-session SPM setups remain unsupported).

- ncores:

  Number of parallel CPU workers for participant-level scoring (and
  `constant_voxels = "intersect"` pre-scanning / large voxelwise BMS).
  Default `1L` runs sequentially. Values greater than 1 use
  load-balanced forked workers
  ([`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html)) on
  Unix/macOS and PSOCK workers on Windows while capping BLAS/OpenMP and
  `data.table` threads to 1 per worker to avoid thread oversubscription.
  Results and ordering are identical to `ncores = 1L`.

- x:

  An `l1_model_comparison` (or `summary.l1_model_comparison`) object.

- ...:

  Unused; included for S3 generic compatibility.

- digits:

  Number of decimal digits for formatted numeric output.

- object:

  An `l1_model_comparison` object returned by `compare_l1_models()`.

## Value

A list of fold, subject and group tables, group mean predictive
difference NIfTIs (nats per retained volume), a voxel coverage NIfTI
(`$coverage`), mask coverage diagnostics (`$mask_audit`), nested
within-visit diagnostic maps, optional BMS results, exclusions and
scoring settings. Positive deltas favor the named candidate. plot()
displays paired participant differences.

## Examples

``` r
if (FALSE) { # \dontrun{
comparison <- compare_l1_models(gpa, c("clock", "clock_rpe"), "striatum.nii.gz",
                                bms = "roi_mean")
comparison$group
plot(comparison)
} # }
```
