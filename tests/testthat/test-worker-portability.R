test_that("R batch jobs and scheduler submission accept a project directory with spaces", {
  skip_on_os("windows")
  root <- file.path(withr::local_tempdir(), "test project")
  dir.create(root)
  withr::local_dir(root)
  # R CMD check sets a test startup script relative to its own working directory.
  withr::local_envvar(c(R_TESTS = ""))
  # Model a worker that selects its own R even when check masks R on the parent PATH.
  job <- R_batch_job$new(batch_directory = root, scheduler = "local",
    batch_code = paste0("export PATH=", shQuote(R.home("bin")), ':"$PATH"'),
    r_code = "writeLines('ran', 'result')", print_session_info = FALSE)
  job$generate()
  script <- list.files(root, pattern = "\\.sh$", full.names = TRUE)
  status <- system2("bash", shQuote(script))
  expect_true(file.exists("batch_run.Rout"))
  expect_equal(status, 0L, info = paste(readLines("batch_run.Rout"), collapse = "\n"))
  expect_identical(readLines("result"), "ran")

  for (cli in c("sbatch", "qsub")) {
    path <- file.path(root, cli)
    writeLines(c("#!/bin/sh", 'test "$#" = 1 && test -f "$1" || exit 2', 'echo 123'), path)
    Sys.chmod(path, "0755")
  }
  withr::local_path(root)
  # Use the real system2 with the two local scheduler stand-ins.
  local_mocked_bindings(system2 = base::system2, .package = "fmri.pipeline")
  for (scheduler in c("slurm", "torque")) {
    id <- cluster_job_submit(script, scheduler = scheduler, echo = FALSE, fail_on_error = TRUE)
    expect_identical(as.character(id), "123")
  }
})

test_that("standalone R batch jobs use a portable default on every host", {
  expect_identical(R_batch_job$new(r_code = "invisible(NULL)")$batch_directory, normalizePath("~/"))
})

test_that("FSL command lookup honors PATH wrappers and explicit installations", {
  skip_on_os("windows")
  root <- withr::local_tempdir()
  install <- file.path(root, "site FSL")
  dir.create(file.path(install, "bin"), recursive = TRUE)
  dir.create(file.path(install, "etc", "fslconf"), recursive = TRUE)
  writeLines("export FSL_SITE=explicit", file.path(install, "etc", "fslconf", "fsl.sh"))
  for (bin in c(root, file.path(install, "bin"))) {
    path <- file.path(bin, "fslmaths")
    writeLines(c("#!/bin/sh", 'echo "${FSL_SITE:-wrapper}"'), path)
    Sys.chmod(path, "0755")
  }
  withr::local_envvar(c(FSLDIR = NA, FSL_SITE = NA))
  withr::local_path(root)
  output <- file.path(root, "probe result")
  expect_equal(run_fsl_command("fslmaths", stdout = output, echo = FALSE), 0L)
  expect_identical(readLines(output), "wrapper")
  expect_equal(run_fsl_command("fslmaths", fsldir = install, stdout = output, echo = FALSE), 0L)
  expect_identical(readLines(output), "explicit")
  expect_identical(Sys.getenv("FSLDIR", unset = ""), "")
})

test_that("local FEAT jobs run inside their allocation and release their locks", {
  skip_on_os("windows")
  root <- withr::local_tempdir()
  fit <- make_valid_feat(root, level = 2L)
  gpa <- make_feat_gpa(fit)
  queue <- gpa$l1_model_setup$fsl
  names(queue)[names(queue) == "l1_model"] <- "l2_model"
  gpa$l2_model_setup <- structure(list(fsl = queue), class = "l2_setup")
  gpa$parallel$fsl$l2_feat_time <- "00:10:00"
  gpa$parallel$fsl$l2_feat_memgb <- 1
  bin <- file.path(root, "bin")
  dir.create(bin)
  for (tool in c("fsl_sub", "feat", "Rscript")) {
    lines <- switch(tool,
      fsl_sub = c('if test -r "$FSLSUB_CONF"; then cat "$FSLSUB_CONF"; else echo "method: slurm"; fi'),
      feat = c('grep -qx "method: shell" "$FSLSUB_CONF" || exit 13', 'touch "$MARKER"'),
      Rscript = c('case "$*" in *" validate "*) test -f "$MARKER" || exit 15;; esac'))
    writeLines(c("#!/bin/sh", lines), file.path(bin, tool))
    Sys.chmod(file.path(bin, tool), "0755")
  }
  withr::local_envvar(c(FSLDIR = root, FSLSUB_CONF = NA, MARKER = file.path(root, "estimated"),
    SLURM_SUBMIT_DIR = root))
  withr::local_path(bin)
  local_mocked_bindings(cluster_job_submit = function(script, scheduler, wait_jobs, ...) {
    expect_identical(wait_jobs, "parent")
    expect_equal(system2("bash", shQuote(script)), 0L)
    "123"
  }, .package = "fmri.pipeline")
  for (scheduler in c("local", "sh")) {
    gpa$scheduler <- scheduler
    expect_identical(run_feat_sepjobs(gpa, level = 2L, rerun = TRUE, wait_for = "parent"), "123")
    expect_true(file.exists(Sys.getenv("MARKER")))
    expect_false(dir.exists(feat_lock_dir(fit$fsf)))
    unlink(Sys.getenv("MARKER"))
  }
  # A site policy that keeps dispatching asynchronously must fail before prepare.
  writeLines(c("#!/bin/sh", 'echo "method: slurm"'), file.path(bin, "fsl_sub"))
  local_mocked_bindings(cluster_job_submit = function(script, ...) {
    expect_gt(system2("bash", shQuote(script)), 0L)
    "124"
  }, .package = "fmri.pipeline")
  expect_identical(run_feat_sepjobs(gpa, level = 2L, rerun = TRUE), "124")
  expect_false(file.exists(Sys.getenv("MARKER")))
  expect_false(dir.exists(feat_lock_dir(fit$fsf)))
  expect_true(file.exists(file.path(fit$out, ".feat_complete")))
})

test_that("group FEAT and SPM stage helpers on the analysis filesystem", {
  root <- withr::local_tempdir()
  staged <- stage_feat_worker_files(root, 3L)
  expect_true(all(file.exists(file.path(staged, c("feat_parallel", "flame_runner",
    "tcl/featlib.tcl", "run_feat_with_outlier_retry.sh", "gen_feat_reg_dir")))))
  model <- file.path(root, "model")
  make_spm_completed_fixture(model)
  expect_true(file.exists(file.path(model, "spm_write_output_manifest.m")))
  validation <- readLines(file.path(model, "validate_spm_outputs.m"))
  expect_true(any(grepl("fileparts(mfilename('fullpath'))", validation, fixed = TRUE)))

  # An older completed fit can acquire portable launch files without losing its receipt.
  token <- readLines(file.path(model, "spm_validated_token.txt"))
  unlink(file.path(model, "spm_write_output_manifest.m"))
  spm_save_setup(model, readRDS(file.path(model, "spm_setup.rds"))$signature, reuse = TRUE)
  expect_identical(readLines(file.path(model, "spm_setup_token.txt")), token)
  expect_true(get_spm_status(model)$spm_complete)
})

test_that("the FEAT driver preserves paths through a word-splitting FSL Tcl wrapper", {
  skip_on_os("windows")
  tcl <- Sys.which("tclsh")
  skip_if(!nzchar(tcl))
  root <- file.path(withr::local_tempdir(), "shared batch files")
  dir.create(root)
  staged <- stage_feat_worker_files(root, 3L)
  driver <- file.path(staged, "probe")
  wrapper <- file.path(root, "site Tcl")
  # Reuse the installed driver's shell entry point, then inspect Tcl's argv.
  lines <- readLines(file.path(staged, "feat_parallel"))
  entry <- grep("launch_feat.sh", lines, fixed = TRUE)
  writeLines(c(lines[seq_len(entry)], "puts $argv0", "puts $argc", "puts [lindex $argv 0]",
    "puts [lindex $argv 1]", "exit 19"), driver)
  writeLines(c("#!/bin/sh", paste("exec", shQuote(tcl), "$*")), wrapper)
  Sys.chmod(c(driver, wrapper), "0755")
  withr::local_envvar(c(FSLTCLSH = wrapper))
  output <- suppressWarnings(system2("sh", shQuote(c(driver, "model file.fsf", "two words")),
    stdout = TRUE, stderr = TRUE))
  expect_equal(attr(output, "status"), 19L)
  expect_identical(as.character(output), c(driver, "2", "model file.fsf", "two words"))
})

test_that("GNU parallel runs FLAME slices from a batch path with spaces", {
  skip_on_os("windows")
  parallel_bin <- Sys.which("parallel")
  skip_if(!nzchar(parallel_bin) || !any(grepl("GNU parallel",
    system2(parallel_bin, "--version", stdout = TRUE))))
  root <- file.path(withr::local_tempdir(), "shared batch files")
  dir.create(root)
  withr::local_dir(root)
  runner <- system.file("bin/flame_runner", package = "fmri.pipeline", mustWork = TRUE)
  expect_true(file.copy(runner, root, copy.mode = TRUE))
  writeLines("touch 'finished slice'", "commands")
  expect_equal(system2(file.path(root, "flame_runner"), c("commands", "1")), 0L)
  expect_true(file.exists("finished slice"))
})
