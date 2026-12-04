# YAML model specification reference

A model specification defines which events enter a GLM, how they become
regressors, and which combinations of coefficients to estimate. The
three model builders read the same `.yaml` file or separate files for
each level. Supply the input tables, TR, image paths, confounds, and
analysis-wide engine and compute settings in R with
[`setup_glm_pipeline()`](https://hallquistlab.github.io/fmri.pipeline/reference/setup_glm_pipeline.md).
For the required input tables, see [Pipeline
design](https://hallquistlab.github.io/fmri.pipeline/articles/design.md).

## A complete file

Save this example as `facehouse.yaml`. It assumes a multi-run FSL
analysis. Each row of `trial_data` has `id`, `session`, `run_number`,
`trial`, an `onset` and `duration` in seconds, and a `condition` of
`face` or `house`. The L1 contrast estimates the face response minus the
house response. L2 combines that difference across runs within each
participant and visit. L3 estimates the group mean of the resulting
differences for each visit.

``` yaml
onsets: [onset]
durations: [duration]

events:
  stimulus:
    onset: onset
    duration: duration

signals:
  face:
    event: stimulus
    trial_subset_expression: "condition == 'face'"
  house:
    event: stimulus
    trial_subset_expression: "condition == 'house'"

l1_models:
  facehouse:
    signals: [face, house]
    contrasts:
      diagonal: false
      custom:
        faces_minus_houses: {face: 1, house: -1}

l2_models:
  run_average:
    model_formula: "~ 1"
    l2_scope: id_session
    contrasts: {diagonal: true}

l3_models:
  group_mean:
    model_formula: "~ 1"
    l3_input_mode: per_session
    contrasts: {diagonal: true}
```

After creating the pipeline object `gpa`, build each level you plan to
use. These calls construct the models and contrast matrices before image
estimation.

``` r

library(fmri.pipeline)
spec <- "facehouse.yaml"
gpa <- build_l1_models(gpa, from_spec_file = spec)
gpa <- build_l2_models(gpa, from_spec_file = spec)
gpa <- build_l3_models(gpa, from_spec_file = spec)

gpa$l1_models$models$facehouse$contrasts
#                    face house
# faces_minus_houses    1    -1
rownames(gpa$l2_models$models$run_average$contrasts)  # "EV_Intercept"
rownames(gpa$l3_models$models$group_mean$contrasts)   # "EV_Intercept"
```

## Top-level keys

| Key | YAML type | Contents |
|----|----|----|
| `onsets`, `durations`, `isis` | Sequences of column names | Optional inventories of onset, duration, and interstimulus or intertrial interval columns in `trial_data`. Put fixed durations directly in the event. |
| `values` | Sequence of column names | Optional inventory of numeric trial-level amplitudes available for parametric modulation. |
| `wi_factors` | Sequence of column names | Optional inventory of within-subject predictors in `trial_data`. Select the applicable predictors on each signal. |
| `events` | Mapping by event name | Timing definitions used by L1 signals. |
| `signals` | Mapping by signal name | L1 regressors built from events, with optional trial selection, modulation, or expansion. |
| `l1_models` | Mapping by model name | Signal selection and contrasts for each time-series model. |
| `l2_models` | Mapping by model name | Within-participant formulas, contrasts, and grouping of runs. |
| `l3_models` | Mapping by model name | Group formulas, contrasts, input layout, and optional inference settings. |
| `fwe_correction` | Collection of full correction specifications | Optional pipeline-wide correction requests read by the L3 builder. See [Familywise error correction](#familywise-error-correction). |

Use unique names within each mapping. The key supplies the default
`name` of an event, signal, or model. References are case-sensitive. The
shorthand `[face, house]` is an ordered sequence, and
`{face: 1, house: -1}` is a mapping. Write booleans as `true` or
`false`, and quote formulas, R expressions, and labels that YAML could
interpret as numbers or booleans.

Use the level wrappers shown above for combined files. A file dedicated
to L2 or L3 can also contain just the mapping of model names for that
builder. The GLM builders accept the extensions `.yaml` and `.json`. An
`analysis` block in a combined file serves as project metadata. Set
`glm_software` and `level_backends` on the pipeline itself.

## Events and signals

### `events.<name>`

| Key | Type | Meaning |
|----|----|----|
| `onset` | Column name, required | Time from run start in seconds. A missing onset means this event has no occurrence on that row. |
| `duration` | Column name or nonnegative number, required | Duration in seconds for each occurrence. For a fixed duration, use a YAML number such as `0.9`. |
| `isi` | Column name, optional | Interval in seconds associated with the event. |

### `signals.<name>`

Only `event` is required. By default, a signal uses every occurrence of
that event with unit amplitude.

| Key | Type and default | Meaning |
|----|----|----|
| `event` | Event name, required | References a key in `events`. Several signals can share the same timing. |
| `trial_subset_expression` | R expression as a string, optional | Evaluated against `trial_data`. Supply a logical result per row, e.g. `"condition == 'face' & correct == 1"`. |
| `value_fixed` | Number, `1` | Constant event amplitude. |
| `parametric_modulator` | Numeric trial column, optional | Uses that column as event amplitudes. Takes precedence over `value_fixed`. The exported `value_type` describes the resulting choice. |
| `normalization` | String, `none` | HRF scaling. `evtmax_1` scales a unit event to peak at one for its duration. `durmax_1` preserves duration-dependent height, scaled to peak at one for long events. |
| `convmax_1` | Boolean, `false` | Rescale the convolved regressor to a maximum of one. |
| `demean_convolved` | Boolean, `true` | Demean the convolved regressor. |
| `add_deriv` | Boolean, `false` | Include a temporal derivative regressor. |
| `keep_duplicate_occurrences` | Boolean, `false` | Keep identical event occurrences for this signal when repeated rows represent separate occurrences. |
| `beta_series` | Boolean, `false` | Expand the signal into trial-specific regressors. Use on a signal without `wi_factors`. |
| `ts_multiplier` | Column name, disabled by default | Multiply the event series by the supplied per-volume time series before convolution for a psychophysiological interaction (PPI). Supply the time-series data separately. |
| `wi_factors` | Sequence of trial column names, optional | Expand a signal using within-subject predictors. Numeric predictors can enter as continuous terms. |
| `wi_formula` | R formula string, additive by default | Defines the terms in the expansion, e.g. `"~ cue * reward"`. The default removes the intercept. Explicit `wi_expansion: formula` respects the formula’s intercept. |
| `wi_expansion` | String, `auto` | `formula` uses the formula’s design columns. `cell_means` produces one column per categorical cell. `auto` uses cell means for a saturated design with multiple categorical factors and formula columns otherwise. |
| `reference_level`, `factor_coding` | Mappings by factor name, optional | Set the reference category and coding on the signal before expansion. Coding choices are `treatment`, `sum`, `helmert`, and `poly`. |

## Model fields

### `l1_models.<name>`

| Key | Type | Meaning |
|----|----|----|
| `signals` | Ordered sequence, required for file-based setup | Select names from `signals`. Each can expand to one or more design columns. |
| `contrasts` | Mapping | Set `diagonal`, `custom`, or `delete` across the model. Put factor-specific contrasts under `wi_contrasts.<signal>`. |
| `execution_backend` | Engine name, optional | Model-specific choice of `fsl`, `afni`, or `spm`. |

### `l2_models.<name>` and `l3_models.<name>`

L2 formulas use run predictors and available session predictors. L3
formulas use `subject_data` and additional `session_data` columns joined
by `id` and `session`. Use the column names available at that level.

| Key | Level | Type and meaning |
|----|----|----|
| `model_formula` | L2, L3 | Right-hand-side R formula string, required for file-based setup. Use `"~ 1"` for a mean, `"~ 0 + group"` for group means, or `"~ group * age"` for group-specific age slopes. |
| `level` | L2, L3 | Optional integer written by the exporter. The builder determines the level. |
| `num2fac` | L2, L3 | Sequence of integer-valued predictors with fewer than 20 distinct values to treat as categorical, e.g. `[visit_code]`. For other categorical codes, supply a factor in the input table. |
| `covariate_transform` | L2, L3 | Mapping by continuous predictor. `mean` subtracts the mean, `zscore` centers and divides by SD, and `min` or `max` subtracts that extreme. Omit a predictor to use its original scale. |
| `reference_level` | L2, L3 | Mapping from factor to reference category, e.g. `{group: control}`. |
| `factor_coding` | L2, L3 | Mapping from factor to `treatment`, `sum`, `helmert`, or `poly`. Put coding on the model so it applies when constructing the design. |
| `contrasts` | L2, L3 | Mapping of coefficient tests and model-predicted comparisons described below. |
| `execution_backend` | L2, L3 | Model-specific engine, subject to level support. FSL implements a separate run-combination stage. |
| `l2_scope` | L2 | `id_session` (default) combines runs within a visit. `id` combines runs over all visits of a participant. |
| `l3_input_mode` | L3 | Input layout, default `per_session`. See the pairing table below. |
| `producer_backend` | L3 | Selects the engine that produced the input contrast maps. For AFNI group models, specify `fsl` or `afni` to identify their source. Leave unset for native SPM group models. |
| `fsl_outlier_deweighting` | L3 | Boolean requesting outlier deweighting in an FSL mixed-effects fit. |
| `inference` | L3 | Optional model-specific correction request. |

| L3 input mode | L2 scope when using L2 maps | Group design |
|----|----|----|
| `per_session` | `id_session` | Fit a group model separately for each visit. |
| `pooled_sessions_subject_ev` | `id_session` | Pool visits and include subject indicator regressors in an FSL design. |
| `subject_rows` | `id` | Use one map per participant. |
| `3dlmer` | `id_session` | Use visit maps in an AFNI mixed model. AFNI can also supply visit maps directly from L1. |

For `3dlmer`, supply the fixed effects in `model_formula` and the random
effects in `random_effects`, e.g. `"(1 | Subj)"`. Alternatively supply
the full right-hand side in `lmer_formula` and omit `random_effects`.
`lmer_mask` is an optional mask path and `lmer_njobs` is the AFNI worker
count. For explicit AFNI general linear tests, `lmer_glt_codes` maps
output names to quoted AFNI GLT strings,
e.g. `{face_vs_house: "condition : 1*face -1*house"}` when `condition`
is a factor in the AFNI group data table. See [Choosing a GLM
engine](https://hallquistlab.github.io/fmri.pipeline/articles/glm-engines.md)
and [Longitudinal
analyses](https://hallquistlab.github.io/fmri.pipeline/articles/longitudinal.md).

## Custom contrasts

Each entry in `contrasts.custom` defines one row of the contrast matrix.
Its key names the output contrast. Its value supplies the weights in a
linear combination of the model coefficients. For example,
`{face: 1, house: -1}` estimates `beta_face - beta_house`, and
`{face: 0.5, house: 0.5}` estimates their equally weighted mean.

**Named weights** match the design column names exactly. Omitted columns
get zero weight. This keeps the face-minus-house comparison intact if
you add a third signal. **Positional weights** must cover every column
in design order. For the two-column model above, this replacement block
gives the same difference and also requests the mean.

``` yaml
contrasts:
  diagonal: false
  custom:
    faces_minus_houses: [1, -1]
    mean_visual: {face: 0.5, house: 0.5}
```

To discover the names for a new model, start with
`contrasts: {diagonal: true}`, build that level, and inspect
`colnames(model$contrasts)`. Copy those names as keys, edit the file,
and rebuild. Use `rownames(model$contrasts)` to see the contrast names
available to downstream analyses. An unknown regressor name or a
positional row of the wrong length causes the builder to log a warning
and drop that custom row. A successful build can therefore contain fewer
contrasts than requested.

### Within-subject factors at L1

The same face/house design can use one signal expanded by a trial
factor. Keep the `stimulus` event from the complete file and replace its
`signals` and `l1_models` sections with these. The two design columns
now carry the signal prefix `visual.`. The custom row compares those
columns, while `cond_means` requests the fitted response to each
condition.

``` yaml
wi_factors: [condition]
signals:
  visual:
    event: stimulus
    wi_factors: [condition]
    wi_formula: "~ 0 + condition"
l1_models:
  by_condition:
    signals: [visual]
    contrasts:
      diagonal: false
      wi_contrasts:
        visual:
          cond_means: [condition]
          custom:
            faces_minus_houses: {visual.conditionface: 1, visual.conditionhouse: -1}
```

Use `wi_contrasts.<signal>` for comparisons within one selected signal
with `wi_factors`. To compare expanded columns from *different* signals,
put the custom row in the model-wide `contrasts.custom` and use the full
column names.

### Coefficients at L2 and L3

The same custom-row syntax works at higher levels. Here `group` is a
factor in `subject_data` with levels `patient` and `control`. With one
column per group, a positive group contrast means the incoming effect is
larger in patients.

``` yaml
l3_models:
  group_difference:
    model_formula: "~ 0 + group"
    contrasts:
      diagonal: false
      custom:
        patient_minus_control: {grouppatient: 1, groupcontrol: -1}
```

Changing the formula to `"~ group"` changes the coefficients. With
treatment coding and `control` as the reference, the same difference is
`{grouppatient: 1}`, with zero weight on `(Intercept)`. Check column
names again after changing a formula, factor coding, or reference level.
An intercept-only L2 or L3 model automatically produces just
`EV_Intercept`. Define a condition difference at the level where its
coefficients exist, then use an intercept model at the next level to
average that difference.

## Generated contrasts

Put these keys under `contrasts` at L2 or L3, or under a signal’s
`wi_contrasts` at L1 for comparisons that require a fitted factor model.
The canonical spelling is `diagonal`. Older files may use
`include_diagonal`.

| Key | Value | Result |
|----|----|----|
| `diagonal` | Boolean | One row per design coefficient. Defaults to true for an ordinary model and false inside `wi_contrasts`. |
| `cond_means` | Sequence, e.g. `[condition]` | Estimated marginal mean for each level of a factor. |
| `pairwise_diffs` | Sequence, e.g. `[condition]` | Pairwise differences between factor levels. |
| `interaction_diffs` | Sequence, e.g. `["cue:reward"]` | Differences of differences across interacting factors. |
| `cell_means` | Boolean, default `false` | A mean for each combination of categorical levels. For one factor use `cond_means`. |
| `overall_response` | Boolean, default `false` | Predicted mean across the reference grid. |
| `simple_slopes` | Mapping, e.g. `{age: [group]}` | Slope of the named continuous predictor within each specified group. Include the interaction in the formula to allow slopes to vary. |
| `slope_diffs` | Mapping, e.g. `{age: [group]}` | Differences between those slopes. |
| `weights` | String, default `cells` | Marginal-mean averaging weights. `cells` uses observed cell counts, `equal` weights levels equally, `proportional` uses marginal frequencies, and `flat` weights nonempty cells equally. Explicit `custom` coefficients retain their supplied weights. |
| `delete` | Sequence of contrast row names | Remove the named rows when assembling the matrix. |

For a simple effect, `pairwise_diffs: ["cue | reward"]` compares cue
levels separately at each reward level. Omitting the conditioning term
averages over reward using `weights`. Generated and custom contrasts can
coexist. When two rows have identical weights, a noninteractive build
keeps the first row. Generated rows precede model-wide custom rows.
Disable redundant generated rows if you need a particular custom name
downstream.

## Familywise error correction

To run pTFCE for the L1 face-minus-house comparison after FSL group
estimation, add `inference` inside the existing `group_mean` model. This
fragment targets that L3 model implicitly.

``` yaml
inference:
  method: ptfce
  targets: {l1_cope_name: faces_minus_houses}
  correction_mask: model
  fwe_alpha: [0.05]
  two_sided: true
```

`targets` can select `session` and a model or contrast at each level
(`l1_model`, `l1_cope_name`, `l1_cope_number`, and the analogous L2/L3
keys). `correction_mask` accepts `model` or a binary mask path. Optional
`write_threshold_images` controls image output and `compute` holds
`scheduler`, `memgb_per_command`, `time_per_command`,
`commands_per_cpu`, and `cpus_per_job`. A pipeline-wide `fwe_correction`
collection uses full specifications with `schema_version` (currently 1),
a unique `name`, `level` (3), `targets`, `method`, `correction_mask`,
and `compute`. Generate that form with
[`build_fwe_correction()`](https://hallquistlab.github.io/fmri.pipeline/reference/build_fwe_correction.md)
and
[`export_glm_config()`](https://hallquistlab.github.io/fmri.pipeline/reference/export_glm_config.md).
To save or load a standalone correction specification, use
[`write_fwe_spec()`](https://hallquistlab.github.io/fmri.pipeline/reference/write_fwe_spec.md)
and
[`read_fwe_spec()`](https://hallquistlab.github.io/fmri.pipeline/reference/write_fwe_spec.md).
See [Familywise error correction for voxelwise
GLMs](https://hallquistlab.github.io/fmri.pipeline/articles/fwe.md).

## Check an edited file

First parse the file to catch YAML syntax errors, then use the relevant
builder to check its names and weights against your actual data. For the
complete example, this check fails if the custom row disappears, changes
direction, or acquires an unexpected weight.

``` r

yaml::read_yaml(spec)
gpa <- build_l1_models(gpa, from_spec_file = spec)
cmat <- gpa$l1_models$models$facehouse$contrasts
expected <- setNames(numeric(ncol(cmat)), colnames(cmat))
expected[c("face", "house")] <- c(1, -1)
stopifnot("faces_minus_houses" %in% rownames(cmat),
          identical(cmat["faces_minus_houses", ], expected))

export_glm_config(gpa, file = "facehouse-exported.yaml")
```

The exporter writes the model definitions currently in `gpa`, including
custom rows as named weights when column names are available. To check a
round trip, build each exported level on a fresh pipeline with the same
input tables and compare the resulting contrast matrices by row and
column. For the interactive route to an initial specification, see the
[interactive model
builder](https://hallquistlab.github.io/fmri.pipeline/articles/interactive-model-builder.md).
