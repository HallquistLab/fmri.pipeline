# This is a wrapper around the spm_extract_anatomical_rois.m script in the inst directory

This is a wrapper around the spm_extract_anatomical_rois.m script in the
inst directory

## Usage

``` r
spm_extract_anatomical_rois(
  l1spmdirs,
  masks,
  threshold = 0.2,
  threshdesc = "none",
  session = 1,
  extent = 0,
  adjust_F_index = 1,
  contrast_index = NULL,
  ncores = 1,
  spm_path = NULL,
  matlab_path = getOption("matlab.path")
)
```

## Arguments

- l1spmdirs:

  character vector of level 1 SPM directories containing SPM.mat files

- masks:

  character vector of NIfTI mask images for each anatomical ROI of
  interest

- threshold:

  p-value threshold applied to contrast within mask before extraction

- threshdesc:

  multiple comparisons correction on p-value. 'none' or 'FWE'

- session:

  which session (run) to use for extracting time series

- extent:

  exclude clusters having fewer than voxels than extent

- adjust_F_index:

  index of F-test in SPM.mat to adjust for all effects of interest

- contrast_index:

  index of t-test contrast in SPM.mat that is of interest

- ncores:

  number of cores to use in a parallel approach; function parallelizes
  over `l1spmdirs`

- spm_path:

  Optional SPM installation directory. Defaults to the SPM installation
  on the MATLAB path.

- matlab_path:

  Optional MATLAB binary directory for matlabr. By default matlabr uses
  MATLAB from PATH or its configured matlab.path option.

## Author

Michael Hallquist
