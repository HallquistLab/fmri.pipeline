test_that("cleanup publishes the merged setup before refresh and the final status afterwards", {
  path <- withr::local_tempfile()
  cache <- withr::local_tempfile()
  shared <- create_mock_gpa()
  shared$output_locations$object_cache <- path
  saveRDS(shared, path)
  if (.Platform$OS.type == "unix") Sys.chmod(path, "0660", use_umask = FALSE)
  original_mode <- file.mode(path)
  gpa <- shared
  gpa$l3_model_setup <- structure(list(fsl = data.frame(feat_dir = "group.gfeat")), class = "l3_setup")
  save(gpa, file = cache)

  interrupt <- TRUE
  local_mocked_bindings(refresh_glm_status = function(gpa, level, ...) {
    if (interrupt && level == 2L) stop("scan interrupted")
    gpa$refreshed <- c(gpa$refreshed, level)
    gpa
  }, .package = "fmri.pipeline")
  expect_error(cleanup_glm_pipeline(shared, c(fsl = cache)), "scan interrupted")
  checkpoint <- readRDS(path)
  expect_identical(checkpoint$l3_model_setup, gpa$l3_model_setup)
  expect_null(checkpoint$refreshed)

  interrupt <- FALSE
  cleanup_glm_pipeline(shared, c(fsl = cache))
  expect_identical(readRDS(path)$refreshed, 1:3)
  expect_equal(file.mode(path), original_mode)
})

test_that("failed checkpoint replacement keeps the previous GPA readable", {
  root <- withr::local_tempdir()
  path <- file.path(root, "pipeline.rds")
  saveRDS("original", path)
  # Simulate a rename failure without modifying base R or file permissions.
  publish <- save_gpa_checkpoint
  environment(publish) <- list2env(list(file.rename = function(...) FALSE), parent = environment(publish))
  expect_error(publish(list(output_locations = list(object_cache = path))), "checkpoint")
  expect_identical(readRDS(path), "original")
  expect_identical(list.files(root, all.files = TRUE, no.. = TRUE), "pipeline.rds")
})

test_that("conversion explains how to recover missing or incomplete L3 metadata", {
  gpa <- create_mock_gpa()
  for (setup in list(NULL, data.frame(), data.frame(feat_dir = "group.gfeat"))) {
    gpa$l3_model_setup <- list(fsl = setup)
    expect_error(combine_feat_l3_to_afni(gpa), "l3_model_setup.*cleanup_glm.*run_pipeline_cache_fsl")
  }
})

test_that("conversion distinguishes missing FEAT results from missing metadata", {
  gpa <- create_mock_gpa()
  gpa$multi_run <- FALSE
  gpa$l3_model_setup <- list(fsl = data.frame(
    l1_model = "task", l1_cope_name = "effect", l3_model = "group", feat_dir = tempfile()
  ))
  expect_error(combine_feat_l3_to_afni(gpa, "stats", "effect"), "No readable FSL L3 statistics")
})

test_that("only confirmed Slurm failures for the same submission are persisted", {
  db <- withr::local_tempfile()
  create_tracking_db(db)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbAppendTable(con, "job_tracking", data.frame(
    job_id = as.character(1:9), sequence_id = "batch",
    scheduler = c(rep("sbatch", 7), "sh", "slurm"),
    status = c("STARTED", "QUEUED", rep("STARTED", 4), "COMPLETED", "STARTED", "STARTED"),
    time_submitted = "2026-01-01 12:00:01.001"
  ))
  local_mocked_bindings(slurm_job_status = function(job_ids) {
    expect_setequal(job_ids, as.character(c(1:6, 9)))
    # A concurrent worker finished during the accounting query.
    DBI::dbExecute(con, "UPDATE job_tracking SET status = 'COMPLETED' WHERE job_id = '9'")
    data.frame(
      JobID = c("2", "1", "3", "4", "5", "6", "6", "9"),
      State = c("CANCELLED by 123", "TIMEOUT", "RUNNING", "MISSING", rep("TIMEOUT", 4)),
      Submit = replace(rep("2026-01-01T12:00:00", 8), 5, "2025-01-01T12:00:00"),
      End = "2026-01-01T13:00:00"
    )
  }, .package = "fmri.pipeline")

  query <- function(reconcile) get_tracked_job_status(sequence_id = "batch", sqlite_db = db, reconcile = reconcile)
  expect_false(any(query(FALSE)$status == "FAILED"))
  result <- query(TRUE)
  result <- result[order(result$job_id), ]
  expect_identical(result$status, c("FAILED", "FAILED", rep("STARTED", 4), "COMPLETED", "STARTED", "COMPLETED"))
  expect_equal(result$time_ended[1:2], rep("2026-01-01 13:00:00", 2))
  expect_setequal(subset(query(FALSE), status == "FAILED")$job_id, c("1", "2"))
})

test_that("accounting timestamps are preserved and an outage leaves the tracker readable", {
  db <- withr::local_tempfile()
  create_tracking_db(db)
  submit_sqlite_query(
    "INSERT INTO job_tracking (job_id, scheduler, status, time_submitted) VALUES (?, ?, ?, ?)",
    db, list("123", "sbatch", "STARTED", "2026-01-01 12:00:00.052")
  )
  unavailable <- TRUE
  local_mocked_bindings(system2 = function(command, ...) {
    expect_identical(command, "sacct")
    if (unavailable) stop("accounting unavailable")
    c("JobID|Submit|Timelimit|Start|End|State",
      "123|2026-01-01T12:00:00|00:30:00|2026-01-02T12:00:00|2026-01-02T12:30:00|TIMEOUT")
  }, .package = "fmri.pipeline")
  query <- function() get_tracked_job_status("123", sqlite_db = db, reconcile = TRUE)
  expect_warning(unchanged <- query(), "accounting unavailable")
  expect_identical(unchanged$status, "STARTED")
  unavailable <- FALSE
  result <- query()
  expect_identical(result$status, "FAILED")
  expect_identical(result$time_ended, "2026-01-02 12:30:00")
})
