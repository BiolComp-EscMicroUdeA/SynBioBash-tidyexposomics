# ==============================================================================
# tests/testthat/test-resultados.R
# Unit tests for R/ helpers and consistency checks on generated pipeline outputs.
# ==============================================================================

library(testthat)

proj_root <- normalizePath(
  if (file.exists("R/io_helpers.R")) "." else "../..",
  mustWork = TRUE
)

source(file.path(proj_root, "R", "io_helpers.R"))
load_project_helpers(file.path(proj_root, "R"))

test_that("load_rdata_object loads in isolated env and validates class", {
  tmp_dir <- tempfile("io_test_")
  ensure_dir(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  rdata_path <- file.path(tmp_dir, "sample.RData")
  sample_df <- data.frame(a = 1:3, b = c("x", "y", "z"))
  save(sample_df, file = rdata_path)

  expect_false(exists("sample_df", envir = .GlobalEnv, inherits = FALSE))
  loaded <- load_rdata_object(rdata_path, object_name = "sample_df", expected_class = "data.frame")
  expect_s3_class(loaded, "data.frame")
  expect_equal(nrow(loaded), 3L)
  expect_false(exists("sample_df", envir = .GlobalEnv, inherits = FALSE))

  expect_error(load_rdata_object(rdata_path, object_name = "missing_obj"))
  expect_error(load_rdata_object(rdata_path, object_name = "sample_df", expected_class = "matrix"))
  expect_error(load_rdata_object(file.path(tmp_dir, "does_not_exist.RData")))
})

test_that("audit_helpers summarize matrices and synthetic MultiAssayExperiment", {
  skip_if_not_installed("MultiAssayExperiment")
  skip_if_not_installed("SummarizedExperiment")

  expect_equal(get_dimensions(matrix(1:6, nrow = 2)), "2 x 3")
  expect_true(is.na(get_dimensions(42)))
  expect_equal(preview_names(list(a = 1, b = 2, c = 3), max_items = 2L), "a, b, ...")

  m1 <- matrix(c(0, 0, 10, 60, 5, 5), nrow = 3, ncol = 2, byrow = TRUE,
               dimnames = list(paste0("g", 1:3), c("s1", "s2")))
  m2 <- matrix(c(1, 2, 3, 4), nrow = 2, ncol = 2,
               dimnames = list(paste0("g", 1:2), c("s2", "s3")))
  se1 <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = m1))
  se2 <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = m2))

  cd <- S4Vectors::DataFrame(
    donor_id = c("d1", "d1", "d2"),
    smoke = c("never", NA, "active"),
    row.names = c("s1", "s2", "s3")
  )
  mae <- MultiAssayExperiment::MultiAssayExperiment(
    experiments = list(A1 = se1, A2 = se2),
    colData = cd
  )

  audit <- audit_mae_structure(mae, id_col = "donor_id")
  expect_equal(nrow(audit$assay_summary), 2L)
  expect_true(audit$assay_summary$triggers_log2_gt50[audit$assay_summary$assay == "A1"])
  expect_false(audit$assay_summary$triggers_log2_gt50[audit$assay_summary$assay == "A2"])
  expect_equal(audit$assay_summary$n_zero_var_features[audit$assay_summary$assay == "A1"], 2L)
  expect_equal(audit$common_samples_all_assays, "s2")
  expect_equal(audit$id_summary$n_unique_ids, 2L)
  expect_equal(audit$id_summary$n_repeated_ids, 1L)
})

test_that("exwas_helpers handle safe execution, covariates, and summaries without globals", {
  skip_if_not_installed("MultiAssayExperiment")
  skip_if_not_installed("SummarizedExperiment")

  ok_step <- run_safe_step("Test", "succeed", function() 1 + 1)
  bad_step <- run_safe_step("Test", "fail", function() stop("boom"))
  bound <- bind_step_records(list(ok_step, bad_step))

  expect_equal(ok_step$result, 2)
  expect_equal(bound$status, c("PASS", "FAIL"))
  expect_equal(bound$message[2L], "boom")

  exwas_mock <- data.frame(
    exp_name = c("AT2", "AT2", "Basal"),
    exposure = c("PM2_5", "PM2_5", "O3"),
    feature = c("G1", "G2", "G1"),
    estimate = c(0.5, -0.1, 0.2),
    p.value = c(0.001, 0.4, 0.03),
    p_adjust = c(0.02, 0.8, 0.2),
    stringsAsFactors = FALSE
  )
  summ <- summarize_exwas_results(exwas_mock, fdr_thresh = 0.05)
  expect_equal(nrow(summ), 2L)
  expect_equal(summ$n_fdr[summ$exp_name == "AT2"], 1L)
  expect_equal(summ$n_nominal[summ$exp_name == "Basal"], 1L)

  empty_summ <- summarize_exwas_results(exwas_mock[0, , drop = FALSE])
  expect_equal(nrow(empty_summ), 0L)
})

test_that("expom_1 refactored outputs exist and are structurally valid", {
  expom_dir <- file.path(proj_root, "results", "expom_1")
  skip_if_not(dir.exists(expom_dir), "results/expom_1 not yet generated")

  api_csv <- file.path(expom_dir, "tidyexposomics_tests", "03_function_test_summary.csv")
  expect_true(file.exists(api_csv))
  api_df <- utils::read.csv(api_csv, stringsAsFactors = FALSE)
  expect_true(all(c("phase", "step", "status", "elapsed_sec", "message") %in% colnames(api_df)))
  expect_true(all(api_df$status %in% c("PASS", "FAIL")))

  expect_true(file.exists(file.path(expom_dir, "04_asociaciones_significativas.csv")))
  expect_true(file.exists(file.path(expom_dir, "04_expresion_diferencial.csv")))
})

test_that("hca_lung pipeline outputs exist and reflect expected dimensions", {
  hca_dir <- file.path(proj_root, "results", "hca_lung")
  skip_if_not(dir.exists(hca_dir), "results/hca_lung not yet generated")

  assay_csv <- file.path(hca_dir, "01_assay_summary.csv")
  expect_true(file.exists(assay_csv))
  assay_df <- utils::read.csv(assay_csv, stringsAsFactors = FALSE)
  expect_equal(nrow(assay_df), 11L)
  expect_true(all(assay_df$n_features == 27402L))
  expect_true(all(assay_df$triggers_log2_gt50))

  exwas_audit_csv <- file.path(hca_dir, "03_exwas_step_audit.csv")
  expect_true(file.exists(exwas_audit_csv))
  exwas_audit <- utils::read.csv(exwas_audit_csv, stringsAsFactors = FALSE)
  expect_true("M1_unadjusted_all_genes" %in% exwas_audit$step)
})
