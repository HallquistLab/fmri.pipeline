# Query job status in tracking SQLite database

Query job status in tracking SQLite database

## Usage

``` r
get_tracked_job_status(
  job_id = NULL,
  return_children = FALSE,
  return_parent = FALSE,
  sequence_id = NULL,
  sqlite_db,
  reconcile = nzchar(Sys.which("sacct"))
)
```

## Arguments

- job_id:

  The job id for which to retrieve the status

- return_children:

  Return child jobs of this job

- return_parent:

  Return parent jobs of this job

- sequence_id:

  Alternatively return all jobs with sequence ID; cannot specify both
  job ID and sequence ID

- sqlite_db:

  Character string of sqlite database

- reconcile:

  When `sacct` is available, check queued and started Slurm jobs for
  confirmed scheduler failures, including timeouts. Record these as
  `FAILED` with the scheduler end time in SQLite. Set to `FALSE` for a
  read-only query without contacting Slurm.

## Value

An R data.frame version of the tracking database
