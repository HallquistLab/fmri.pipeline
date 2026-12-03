# Configure the compute environment for pipeline jobs

Configure the compute environment for pipeline jobs

## Usage

``` r
setup_compute_environment(gpa, preselect_action = NULL)
```

## Arguments

- gpa:

  a `glm_pipeline_arguments` object

- preselect_action:

  Set to `0L` or `5L` to return without prompting.

## Value

a modified gpa object containing settings for the compute environment

## Details

Call this function after creating the analysis with
[`setup_glm_pipeline`](https://hallquistlab.github.io/fmri.pipeline/reference/setup_glm_pipeline.md)
and before submitting jobs with
[`run_glm_pipeline`](https://hallquistlab.github.io/fmri.pipeline/reference/run_glm_pipeline.md).
Add your site's setup commands in the menu, choose Finish setup, and
keep the returned object. In a script, supply the same named list as
`parallel$compute_environment` in
[`setup_glm_pipeline()`](https://hallquistlab.github.io/fmri.pipeline/reference/setup_glm_pipeline.md).
The `global` commands run first in every job. Use `r`, `fsl`, `afni`,
and `spm` for software-specific commands. Leave entries empty if the
software is already available to job shells. For SPM, also set the
installation path in `gpa$glm_settings$spm$spm_path`. The pipeline warns
about setup problems on the submission host and checks the required
software in the first job.

## Examples

``` r
if (FALSE) { # \dontrun{
# After creating gpa with setup_glm_pipeline()
gpa <- setup_compute_environment(gpa)
} # }
```
