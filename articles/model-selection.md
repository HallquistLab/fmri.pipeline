# Comparing level-1 task models

Suppose two clock models differ in how they represent prediction error.
To choose one for a sample, compare how well each participant’s fitted
task effects predict another run. To estimate how often each model
accounts for the observed data in the population, use random-effects
Bayesian model selection on a defined spatial outcome.

## Compare named designs

Build and finalize the GPA as usual. The scorer uses the recorded BOLD
inputs, pipeline-convolved task columns (`d_obj$design_convolved`), run
confounds and retained observations from L1 setup, and can run before
native estimation. By default it requires an AFNI or preconvolved FSL
(`use_preconvolve = TRUE`) backend whose native engine matches those
pipeline-convolved columns; for multi-backend pipelines (e.g.,
`glm_software = c("fsl", "afni")`), pass `backend` explicitly when more
than one compatible backend is shared. For standard (non-preconvolved)
FSL or separate-session SPM pipelines, pass `allow_bdm_refit = TRUE` to
explicitly opt in to scoring their saved pipeline-convolved BDM designs
as a common refit (native FEAT/SPM internal HRF convolutions,
pooled-session SPM setups, and native FILM/REML covariance estimates lie
outside this refit’s scope). Runs dropped consistently across all
candidate caches during
[`setup_l1_models()`](https://hallquistlab.github.io/fmri.pipeline/reference/setup_l1_models.md)
(e.g., runs without task events) are aligned automatically and recorded
in `$audit`.

``` r

models <- c("clock", "clock_signed_rpe", "clock_unsigned_rpe")
gpa <- setup_l1_models(gpa, l1_model_names = models)

set.seed(43)
cmp <- compare_l1_models(gpa, models,
  mask_file = "striatum_atlas.nii.gz", reference = "clock",
  weighting = "parcel", bms = "roi_mean", nested = TRUE, ncores = 4L)
print(cmp)
summary(cmp)
plot(cmp)
cmp$bms[["1"]]$models
oro.nifti::writeNIfTI(cmp$maps$clock_signed_rpe, "signed_rpe_delta")
saveRDS(cmp, "clock_model_comparison.rds")
```

Use an independently defined mask in a common registered space. A binary
mask weights its voxels equally. With a labeled atlas, parcel weighting
gives each positive label the same total weight. Real standard-space
masks often include edge or susceptibility-dropout voxels with zero or
constant BOLD in some scans; `constant_voxels = "drop"` (default) drops
those voxels per visit while keeping all candidates paired on the same
valid voxels and reports group voxel coverage in `$coverage` and
`$mask_audit`. Use `constant_voxels = "intersect"` to restrict all
participants and ROI means to the strict intersection of voxels valid in
every scan, or `"error"` to fail closed at the first constant voxel. The
group delta measures the model’s gain over the reference in nats per
retained volume, averaged within that spatial target and then equally
across participants. Larger values indicate better prediction. The
interval resamples participants with all their visits and models
together. Predictive R-squared compares held-out squared error with a
nuisance-only prediction. Negative values indicate worse prediction than
that baseline.

## What gets fitted

Each fold holds out a complete run within its visit. The scorer applies
the same temporal prewhitening transform to BOLD, task and nuisance
columns across all candidates within each run and noise stratum. By
default (`rho = "estimate"`), it adapts MEDuSA’s fast two-pass pooled
REML `AR(1) x AR(q)` noise estimator on the common union of run nuisance
and candidate task designs, pooling REML profiles within parcels (or
stratifying heterogeneous masks into up to three homogeneous noise
regimes) and estimating dedicated autocorrelation parameters for
ROI-mean BMS time series. Higher-order short-lag cascade terms shrink
automatically to zero when first-order AR(1) suffices; use `rho = "ar1"`
for pooled REML AR(1) only, or pass a prespecified scalar in `(-1, 1)`
(such as `rho = 0` for temporal independence). Censor gaps use their
exact original-clock spacing. Run intercepts, polynomial drift (linear
by default), optional cosine high-pass terms and supplied confounds have
run-specific coefficients. An orthogonal projection removes their span
from both the response and the task design. The predicted outcome is the
nuisance-adjusted time series. The held-out run contributes no task
coefficients or noise scale to its training posterior. Choose noise and
filtering settings before comparing models, with attention to filtering
already applied to the BOLD inputs or convolved columns.

The remaining GLM uses a common scale prior proportional to the inverse
variance and supports four prior/evidence formulations via `evidence`:

- `"uip"` (default): Zellner’s g-prior with fixed multiplier `g`,
  defaulting to the visit’s remaining observation count
  (unit-information prior). The prior uses only the design across runs.
  The difference between full and training log marginal likelihoods
  gives the joint held-out log predictive density, and full-data log
  marginal likelihoods enter RFX-BMS.
- `"zs"`: Zellner-Siow Cauchy mixture of g-priors
  ($`g \sim \text{InvGamma}(1/2, \text{df}/2)`$; [Liang et al.,
  2008](https://doi.org/10.1198/016214507000001337)), integrating out
  $`g`$ via exact simultaneous diagonalization and quadrature. This
  avoids fixed-$`g`$ sensitivity and resolves the information paradox
  while preserving exact full-data marginal likelihoods and held-out
  predictive densities.
- `"hyper_gn"`: The Liang et al. (2008) hyper-$`g/n`$ prior ($`a = 3`$),
  providing a lighter-tailed adaptive shrinkage alternative to fixed
  $`g = \text{df}`$.
- `"cvlme"`: Cross-validated log model evidence following the MACS
  framework ([Soch et al.,
  2016](https://doi.org/10.1016/j.neuroimage.2016.07.047)), using a
  non-informative Normal-Gamma base prior so each fold’s training
  posterior serves as the empirical prior for the held-out run. Fold
  out-of-sample log model evidences are summed across runs to form
  visit-level `cvLME` for `cvBMS`.

The default requires two or more runs per visit. Because the comparison
shares a single set of task slopes across runs within a visit, genuine
run-to-run multiplicative scanner gain shifts can bias cross-run
prediction if unaddressed, whereas data entering
[`compare_l1_models()`](https://hallquistlab.github.io/fmri.pipeline/reference/compare_l1_models.md)
have often already been percent-signal-change or grand-mean scaled (or
demeaned) during postprocessing. By default, `scale_runs = "auto"`
inspects each run’s positive mask median and gap-free high-frequency
noise scale and only applies run-level grand-mean alignment when both
baseline and noise scale shift multiplicatively together—leaving
already-scaled, demeaned, single-run, or purely additively shifted data
untouched. Use `scale_runs = "none"` to disable run rescaling
unconditionally, `"grand_mean"` to normalize each run’s positive mask
median to 10,000, or `"psc"` to scale positive-baseline voxels to
percent signal change (failing safely on demeaned inputs). Distinct from
multiplicative gain shifts, late or high-motion runs can also have
inflated residual noise variance while task amplitudes stay constant. By
default (`run_variance = "auto"`), the scorer estimates each run’s
relative residual variance from the common whitened union of candidate
designs (pooled across valid mask voxels with Empirical-Bayes shrinkage
toward equal variance) and applies inverse-variance GLS precision
weights ($`\sigma_r^2 = \sigma^2 / w_r`$, normalized to unit geometric
mean with exact fold Jacobians $`\frac{1}{2}\text{df}_f \log w_f`$)
whenever the shrunk run-to-run variance ratio is at least 1.15;
homoscedastic visits remain equally weighted. Use
`run_variance = "weighted"` to always weight runs or `"equal"` to
enforce equal run variance. For a single run, set `single_run_gap`
explicitly to discard a central gap and score the two contiguous blocks
separately. Choose a gap adequate for the task’s hemodynamic and noise
dependence. The calculation treats the two blocks as independent after
that separation. Inspect `folds`, `audit` (including per-visit
`$scaling`), or `summary(cmp)` for fold identities, retained image
indices, regressors, nuisance and censor files, run-scaling diagnostics,
and the prior multiplier used. A missing candidate or rank-deficient
training design raises an error. Setting `on_error = "exclude"` drops
the affected participant across the entire comparison and records the
failed visit.

## Interpret group Bayesian results

Each positive mask label defines one ROI-mean BOLD time series in
`bms = "roi_mean"`. For each model and visit the scorer computes its log
Bayes factor against the reference (full-data marginal likelihood under
`evidence = "uip"`, `"zs"`, or `"hyper_gn"`, or summed cross-validated
log model evidence `cvLME` under `evidence = "cvlme"`). Independent
visits contribute additive log evidence under the assumption that a
participant’s model identity stays fixed and their coefficients and
scale can differ by visit. Each participant enters the population
analysis once. The ROI-mean analysis is sensitive to effects that
survive spatial averaging. With `bms = "voxelwise"`, each voxel receives
a separate population analysis on the common grid via a compiled C++
variational BMS and Gauss-Kronrod quadrature engine designed to scale
cleanly to whole-brain masks. Set `ncores > 1L` to parallelize
participant-level scoring (as well as `constant_voxels = "intersect"`
pre-scans and large voxelwise BMS grids) across local CPU workers while
preserving identical ordering and numerical results.

The reported frequency is the estimated population proportion for each
model conditional on the heterogeneous-frequency model. Its interval is
a marginal 95% credible interval. The protected exceedance probability
describes how likely the model is to be the most prevalent, accounting
for the Bayesian omnibus risk of equal model frequencies. Assignment
probabilities describe support for each model in each participant. The
global spatial average used for ranking has no role in this evidence
calculation. You can also pass an external participant-by-model
log-evidence matrix for one outcome to
[`l1_model_bms()`](https://hallquistlab.github.io/fmri.pipeline/reference/l1_model_bms.md).
[Stephan et
al. (2009)](https://doi.org/10.1016/j.neuroimage.2009.03.025) · [Rigoux
et al. (2014)](https://doi.org/10.1016/j.neuroimage.2013.08.065)

For nested extensions, `nested = TRUE` returns within-visit, in-sample
incremental R-squared, partial F and degrees of freedom against the
reference. The group difference maps show held-out predictive
improvement for both nested and non-nested candidates. For the related
MACS approach to cross-validated Bayesian selection of SPM GLMs, see
[Soch et al. (2016)](https://doi.org/10.1016/j.neuroimage.2016.07.047).
