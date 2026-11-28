# ==============================================================================
# Script: scripts/01_expom1/02_test_tidyexposomics_api.R
# Purpose: Benchmark exported tidyexposomics API functions against expom_1 using
#          side-effect-free step wrappers.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyexposomics)
  library(MultiAssayExperiment)
  library(dplyr)
  library(ggplot2)
  library(readr)
})

source("R/io_helpers.R")
load_project_helpers("R")

out_dir <- file.path("results", "expom_1", "tidyexposomics_tests")
ensure_dir(out_dir)

expom_1 <- load_rdata_object(
  file.path("data", "raw", "expom_1.RData"),
  object_name = "expom_1",
  expected_class = "MultiAssayExperiment"
)

steps <- list(
  run_safe_step("Tidy", "pivot_sample", function() {
    df <- pivot_sample(expom_1)
    readr::write_csv(utils::head(df, 50L), file.path(out_dir, "03_tidy_sample.csv"))
    nrow(df)
  }),
  run_safe_step("Tidy", "pivot_feature", function() {
    df <- pivot_feature(expom_1)
    readr::write_csv(utils::head(df, 50L), file.path(out_dir, "03_tidy_feature.csv"))
    nrow(df)
  }),
  run_safe_step("Tidy", "pivot_exp", function() {
    df <- pivot_exp(expom_1, exp_name = "exposures")
    readr::write_csv(utils::head(df, 50L), file.path(out_dir, "03_tidy_exp.csv"))
    nrow(df)
  }),
  run_safe_step("Viz", "plot_association", function() {
    p <- plot_association(expom_1)
    ggplot2::ggsave(
      file.path(out_dir, "04_plot_association.png"),
      plot = p, width = 10, height = 13, scale = 1.1, dpi = 300
    )
    TRUE
  }),
  run_safe_step("Viz", "plot_volcano", function() {
    p <- plot_volcano(expom_1)
    ggplot2::ggsave(
      file.path(out_dir, "04_plot_volcano.png"),
      plot = p, width = 8, height = 6
    )
    TRUE
  }),
  run_safe_step("Viz", "plot_factor_summary", function() {
    p <- plot_factor_summary(expom_1)
    ggplot2::ggsave(
      file.path(out_dir, "04_plot_factor_summary.png"),
      plot = p, width = 8, height = 6
    )
    TRUE
  }),
  run_safe_step("Viz", "run_and_plot_network", function() {
    updated <- run_create_network(expom_1, feature_type = "degs")
    p_net <- plot_network(updated)
    ggplot2::ggsave(
      file.path(out_dir, "04_plot_network.png"),
      plot = p_net, width = 10, height = 8, dpi = 300
    )
    TRUE
  }),
  run_safe_step("Viz", "plot_enrichment", function() {
    p <- plot_enrichment(expom_1)
    ggplot2::ggsave(
      file.path(out_dir, "04_plot_enrichment.png"),
      plot = p, width = 8, height = 6
    )
    TRUE
  }),
  run_safe_step("Compute", "run_pca + plot_pca", function() {
    res_pca <- run_pca(expom_1)
    p <- plot_pca(res_pca)
    ggplot2::ggsave(
      file.path(out_dir, "05_plot_pca.png"),
      plot = p, width = 12, height = 10, scale = 1.1, dpi = 300
    )
    TRUE
  }),
  run_safe_step("Compute", "run_normality_check + plot_normality_summary", function() {
    res_norm <- run_normality_check(expom_1)
    p <- plot_normality_summary(res_norm)
    ggplot2::ggsave(
      file.path(out_dir, "05_plot_normality.png"),
      plot = p, width = 8, height = 6
    )
    TRUE
  }),
  run_safe_step("Compute", "run_impute_missing", function() {
    imputed <- run_impute_missing(expom_1)
    inherits(imputed, "MultiAssayExperiment")
  })
)

test_audit <- bind_step_records(steps)
audit_csv <- file.path(out_dir, "03_function_test_summary.csv")
readr::write_csv(test_audit, audit_csv)

cat("\n--- API TEST SUMMARY ---\n")
print(test_audit)
