# Save merged model setups and refresh pipeline status

Cleanup atomically saves the merged GPA to
`gpa$output_locations$object_cache` before scanning outputs and again
after all three levels have refreshed. If cleanup stops during a scan,
the saved model tables are available but their status fields may still
reflect the backend jobs' last updates.

## Usage

``` r
cleanup_glm_pipeline(gpa, backend_cache_paths = NULL)
```

## Arguments

- gpa:

  a glm_pipeline_arguments object

- backend_cache_paths:

  optional named character vector of backend cache files to merge

## Value

a refreshed version of the gpa object
