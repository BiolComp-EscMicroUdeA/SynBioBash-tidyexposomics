# ==============================================================================
# Script: scripts/02_hca_lung/02_run_hca_qc_and_pca.R
# Purpose: Stress-test tidyexposomics Core QC, tidy pivoters, missingness,
#          normality checking, and multi-assay PCA on hca_lung.RData.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyexposomics)
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
  library(ggplot2)
  library(readr)
})

source("R/io_helpers.R")
load_project_helpers("R")

out_dir <- file.path("results", "hca_lung")
ensure_dir(out_dir)

hca_lung <- load_rdata_object(
  file.path("data", "raw", "hca_lung.RData"),
  object_name = "hca_lung",
  expected_class = "MultiAssayExperiment"
)

steps <- list()

# 1. Tidy manipulation verbs ---------------------------------------------------
steps[[length(steps) + 1L]] <- run_safe_step("Tidy", "pivot_sample", function() {
  df <- pivot_sample(hca_lung)
  paste0("rows=", nrow(df), ", cols=", ncol(df))
})

steps[[length(steps) + 1L]] <- run_safe_step("Tidy", "pivot_feature", function() {
  df <- pivot_feature(hca_lung)
  paste0("rows=", nrow(df), ", cols=", ncol(df))
})

steps[[length(steps) + 1L]] <- run_safe_step("Tidy", "pivot_exp(Macrophages)", function() {
  df <- pivot_exp(hca_lung, exp_name = "Macrophages")
  paste0("rows=", nrow(df), ", cols=", ncol(df))
})

steps[[length(steps) + 1L]] <- run_safe_step("Tidy", "pivot_exp(AT2)", function() {
  df <- pivot_exp(hca_lung, exp_name = "AT2")
  paste0("rows=", nrow(df), ", cols=", ncol(df))
})

# 2. Missingness plots ---------------------------------------------------------
steps[[length(steps) + 1L]] <- run_safe_step("QC", "plot_missing(summary)", function() {
  p <- plot_missing(hca_lung, plot_type = "summary", threshold = 0)
  ggplot2::ggsave(
    file.path(out_dir, "02_plot_missing_summary.png"),
    plot = p, width = 10, height = 6, dpi = 300
  )
  "saved 02_plot_missing_summary.png"
})

steps[[length(steps) + 1L]] <- run_safe_step("QC", "plot_missing(lollipop, Exposure)", function() {
  p <- plot_missing(hca_lung, plot_type = "lollipop", threshold = 0, layers = "Exposure")
  ggplot2::ggsave(
    file.path(out_dir, "02_plot_missing_exposure_lollipop.png"),
    plot = p, width = 10, height = 6, dpi = 300
  )
  "saved 02_plot_missing_exposure_lollipop.png"
})

# 3. Normality check -----------------------------------------------------------
norm_step <- run_safe_step("QC", "run_normality_check + plot_normality_summary", function() {
  hl_norm <- run_normality_check(hca_lung, action = "add")
  p <- plot_normality_summary(hl_norm)
  ggplot2::ggsave(
    file.path(out_dir, "02_plot_normality_summary.png"),
    plot = p, width = 9, height = 6, dpi = 300
  )
  norm_meta <- extract_results(hl_norm, "quality_control")$normality
  if (is.data.frame(norm_meta)) {
    readr::write_csv(norm_meta, file.path(out_dir, "02_normality_summary.csv"))
  } else if (is.list(norm_meta)) {
    for (nm in names(norm_meta)) {
      if (is.data.frame(norm_meta[[nm]])) {
        readr::write_csv(norm_meta[[nm]], file.path(out_dir, paste0("02_normality_", nm, ".csv")))
      }
    }
  }
  hl_norm
})
steps[[length(steps) + 1L]] <- list(
  result = NULL,
  record = transform(
    norm_step$record,
    message = if (norm_step$record$status == "PASS") "OK" else norm_step$record$message
  )
)

# 4. Multi-assay PCA -----------------------------------------------------------
pca_step <- run_safe_step("QC", "run_pca + plot_pca", function() {
  hl_pca <- run_pca(hca_lung, log_trans_exp = FALSE, log_trans_omics = TRUE, action = "add")
  p <- plot_pca(hl_pca)
  ggplot2::ggsave(
    file.path(out_dir, "02_plot_pca.png"),
    plot = p, width = 11, height = 9, dpi = 300
  )
  pca_res <- extract_results(hl_pca, "quality_control")$pca
  pca_summary <- data.frame(
    n_common_samples = nrow(pca_res$pca_sample$x),
    n_stacked_features = nrow(pca_res$pca_df),
    n_outliers = length(pca_res$outliers),
    outliers = paste(pca_res$outliers, collapse = "; "),
    stringsAsFactors = FALSE
  )
  readr::write_csv(pca_summary, file.path(out_dir, "02_pca_summary.csv"))
  pca_summary
})
steps[[length(steps) + 1L]] <- list(
  result = NULL,
  record = transform(
    pca_step$record,
    message = if (pca_step$record$status == "PASS") {
      paste0(
        "common_samples=", pca_step$result$n_common_samples,
        ", stacked_features=", pca_step$result$n_stacked_features,
        ", outliers=", pca_step$result$n_outliers
      )
    } else {
      pca_step$record$message
    }
  )
)

qc_audit <- bind_step_records(steps)
readr::write_csv(qc_audit, file.path(out_dir, "02_qc_step_audit.csv"))
print(qc_audit)
cat("02_run_hca_qc_and_pca.R COMPLETED\n")
