if (identical(.Platform$OS.type, "windows")) {
  test_that("compute environment executable tests require POSIX scripts", {
    skip("requires executable POSIX shell scripts")
  })
} else {

make_fake_executable <- function(bin_dir, name, body = "echo fake") {
  path <- file.path(bin_dir, name)
  writeLines(c("#!/bin/sh", body), path)
  Sys.chmod(path, "0755")
  path
}

make_compute_env_gpa <- function(bin_dir, l3_input_mode = NULL) {
  gpa <- create_mock_gpa(include_l3_models = TRUE)
  gpa$glm_software <- "afni"
  gpa$glm_settings <- list(afni = list())
  gpa$parallel$compute_environment <- list(
    global = paste("export PATH=", shQuote(bin_dir), sep = ""),
    afni = character(0),
    fsl = character(0),
    spm = character(0),
    r = character(0)
  )
  gpa$l3_models$models$l3_model1$l3_input_mode <- l3_input_mode
  gpa
}

test_that("test_compute_environment does not require 3dLMEr for generic AFNI models", {
  bin_dir <- tempfile("fake_afni_bin_")
  dir.create(bin_dir)
  make_fake_executable(bin_dir, "afni", "echo afni")

  gpa <- make_compute_env_gpa(bin_dir, l3_input_mode = "per_session")

  expect_no_error(
    fmri.pipeline:::test_compute_environment(gpa, what = "afni", stop_on_fail = TRUE)
  )
})

test_that("test_compute_environment requires 3dLMEr only for 3dlmer model sets", {
  bin_dir <- tempfile("fake_3dlmer_bin_")
  dir.create(bin_dir)
  make_fake_executable(bin_dir, "afni", "echo afni")
  make_fake_executable(bin_dir, "R", "echo R")
  make_fake_executable(bin_dir, "Rscript", "exit 0")

  gpa <- make_compute_env_gpa(bin_dir, l3_input_mode = "3dlmer")

  expect_error(
    fmri.pipeline:::test_compute_environment(gpa, what = "afni", stop_on_fail = TRUE),
    "[Cc]ompute environment"
  )

  expect_true(test_compute_environment(gpa, what = "afni", l3_model_names = character(0)))

  make_fake_executable(bin_dir, "3dLMEr", "echo 3dLMEr")
  expect_no_error(
    fmri.pipeline:::test_compute_environment(gpa, what = "afni", stop_on_fail = TRUE)
  )
})

test_that("compute environment rejects failing commands and missing runtime settings", {
  bin_dir <- withr::local_tempdir()
  gpa <- make_compute_env_gpa(bin_dir)
  make_fake_executable(bin_dir, "load_tool", "exit 2")
  gpa$parallel$compute_environment$r <- c("load_tool", "true")
  expect_error(test_compute_environment(gpa, "r"), "setup command failed: load_tool")

  gpa$parallel$compute_environment$r <- "exit 0"
  expect_error(test_compute_environment(gpa, "r"), "Compute environment check failed")

  make_fake_executable(bin_dir, "R")
  make_fake_executable(bin_dir, "Rscript", "echo 'R packages unavailable: fmri.pipeline' >&2; exit 1")
  gpa$parallel$compute_environment$r <- NULL
  expect_error(test_compute_environment(gpa, "r"), "R packages unavailable: fmri.pipeline")

  for (executable in c("feat", "feat_model", "imtest", "imcp", "slicer", "pngappend")) {
    make_fake_executable(bin_dir, executable)
  }
  gpa$parallel$compute_environment$fsl <- "unset FSLDIR"
  expect_error(test_compute_environment(gpa, "fsl"), "FSLDIR must be exported")
  gpa$parallel$compute_environment$fsl <- c("unset FSLDIR", paste0("FSLDIR=", shQuote(bin_dir)))
  expect_error(test_compute_environment(gpa, "fsl"), "FSLDIR must be exported")
  gpa$parallel$compute_environment$fsl <- paste0("export FSLDIR=", shQuote(bin_dir))
  expect_true(test_compute_environment(gpa, "fsl"))
})

test_that("SPM checks support an absolute launcher and require an installation path", {
  bin_dir <- withr::local_tempdir()
  gpa <- make_compute_env_gpa(bin_dir)
  gpa$glm_software <- "spm"
  matlab_cmd <- make_fake_executable(bin_dir, "MATLAB launcher", "exit 0")
  gpa$glm_settings$spm <- list(matlab_cmd = matlab_cmd)

  expect_true(test_compute_environment(gpa, "spm"))
  expect_error(test_spm_compute_environment(gpa), "glm_settings\\$spm\\$spm_path")
  spm_path <- file.path(bin_dir, "only inside MATLAB")
  expect_false(dir.exists(spm_path))
  make_fake_executable(bin_dir, "MATLAB launcher",
    'case "$*" in *"only inside MATLAB"*"spm.m"*) exit 0;; *) exit 2;; esac')
  gpa$glm_settings$spm$spm_path <- spm_path
  expect_true(test_spm_compute_environment(gpa))
  make_fake_executable(bin_dir, "MATLAB launcher", "exit 0")
  model <- structure(list(contrasts = matrix(1, dimnames = list("A", "trial.A"))),
    class = c("l1_model_spec", "list"))
  commands <- list(
    generate_spm_contrasts(bin_dir, matlab_cmd = matlab_cmd),
    generate_spm_contrasts_from_model(bin_dir, model, matlab_cmd = matlab_cmd)
  )
  marker <- file.path(bin_dir, "worker-args")
  make_fake_executable(bin_dir, "Rscript", paste('printf "%s\\n" "$@" >', shQuote(marker)))
  withr::local_path(bin_dir)
  for (cmd in commands) {
    expect_identical(system(cmd$extract_cmd), 0L)
    expect_identical(system(cmd$setup_cmd), 0L)
    args <- readLines(marker)
    expect_true(any(grepl("source(system.file(", args, fixed = TRUE)))
    expect_true("-mat_file" %in% args)
    unlink(marker)
  }
  make_fake_executable(bin_dir, "MATLAB launcher", "echo 'failed to initialize' >&2; exit 1")
  expect_true(test_spm_compute_environment(gpa, initialize = FALSE))
  expect_error(test_spm_compute_environment(gpa), "failed to initialize")
})
}

test_that("the environment menu stays open after editing R", {
  choices <- c(5L, 2L, 1L, 3L, 1L, 2L, 1L, 3L, 6L)
  testthat::local_mocked_bindings(menu = function(...) {
    choice <- choices[1L]
    choices <<- choices[-1L]
    choice
  }, .package = "fmri.pipeline")
  gpa <- list(parallel = list(compute_environment = list(global = "global setup", r = "R setup")))

  output <- utils::capture.output(gpa <- setup_compute_environment(gpa))
  expect_match(paste(output, collapse = "\n"), "Deleting 'global setup'")
  expect_identical(gpa$parallel$compute_environment, list(global = character(0), r = character(0)))
})

test_that("the pipeline summary shows one-line and multi-line compute settings", {
  gpa <- create_mock_gpa()
  gpa$parallel$compute_environment <- list(
    r = "module load site-R",
    spm = c("module use /site/modules", "module load site-MATLAB")
  )

  output <- utils::capture.output(summary(gpa))
  expect_true(all(c("  -  module load site-R", "  -  module use /site/modules",
    "  -  module load site-MATLAB") %in% output))
})
