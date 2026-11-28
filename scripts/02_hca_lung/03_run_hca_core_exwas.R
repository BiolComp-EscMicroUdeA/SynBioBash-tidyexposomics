# ==============================================================================
# Script: scripts/02_hca_lung/03_run_hca_core_exwas.R
# Purpose: Execute and dissect tidyexposomics::run_exposure_omics_association()
#          on hca_lung.RData across all 12 environmental exposures and 11 cell
#          lineages (unadjusted, native NA covariates, non-NA covariates,
#          complete-case subset, and top-20% variance filter sensitivity).
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyexposomics)
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
  library(dplyr)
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

codebook <- as.data.frame(metadata(hca_lung)$codebook)
exposure_vars <- codebook$variable[
  !codebook$category %in% c("id", "covariate", "metadata", "outcome")
]

# 1. Covariate completeness pre-audit ------------------------------------------
cov_audit <- profile_covariate_completeness(
  hca_lung,
  covariates = c("study", "sex", "age_or_mean_of_age_range", "smoking_status", "lung_condition")
)
readr::write_csv(cov_audit, file.path(out_dir, "03_covariate_completeness.csv"))

export_exwas_outputs <- function(hl_obj, prefix, plot_flag = TRUE) {
  assoc_res <- extract_results(hl_obj, "association")$exposure_omics$results_df
  summary_df <- summarize_exwas_results(assoc_res, fdr_thresh = 0.05)
  readr::write_csv(summary_df, file.path(out_dir, paste0(prefix, "_summary.csv")))

  top_hits <- assoc_res %>%
    dplyr::arrange(p.value) %>%
    utils::head(200L)
  readr::write_csv(top_hits, file.path(out_dir, paste0(prefix, "_top_hits.csv")))

  if (plot_flag) {
    p_exp <- tryCatch(
      plot_exposure_omics_association(hl_obj, plot_type = "exposures", pval_col = "p_adjust", pval_thresh = 0.05),
      error = function(e) NULL
    )
    if (!is.null(p_exp)) {
      ggplot2::ggsave(
        file.path(out_dir, paste0(prefix, "_plot_exposures.png")),
        plot = p_exp, width = 10, height = 7, dpi = 300
      )
    }

    p_cat <- tryCatch(
      plot_exposure_omics_association(hl_obj, plot_type = "category", pval_col = "p_adjust", pval_thresh = 0.05),
      error = function(e) NULL
    )
    if (!is.null(p_cat)) {
      ggplot2::ggsave(
        file.path(out_dir, paste0(prefix, "_plot_category.png")),
        plot = p_cat, width = 10, height = 7, dpi = 300
      )
    }
  }

  list(
    n_rows = nrow(assoc_res),
    n_nominal = sum(assoc_res$p.value < 0.05, na.rm = TRUE),
    n_fdr_05 = sum(assoc_res$p_adjust < 0.05, na.rm = TRUE),
    min_p = min(assoc_res$p.value, na.rm = TRUE),
    min_fdr = min(assoc_res$p_adjust, na.rm = TRUE)
  )
}

steps <- list()

# 2. Model 1: Unadjusted (all 166 samples, 12 exposures x 11 assays) -----------
m1 <- run_safe_step("ExWAS", "M1_unadjusted_all_genes", function() {
  hl_m1 <- run_exposure_omics_association(
    exposomicset = hca_lung,
    exposures = exposure_vars,
    covariates = NULL,
    action = "add"
  )
  export_exwas_outputs(hl_m1, "03_exwas_m1_unadjusted", plot_flag = TRUE)
})
steps[[length(steps) + 1L]] <- list(
  result = NULL,
  record = transform(
    m1$record,
    message = if (m1$record$status == "PASS") {
      sprintf("rows=%d, nominal=%d, fdr<0.05=%d, min_fdr=%.4g",
              m1$result$n_rows, m1$result$n_nominal, m1$result$n_fdr_05, m1$result$min_fdr)
    } else m1$record$message
  )
)

# 3. Model 2: Native covariates WITH NAs (smoking_status has 17 NAs) -----------
m2 <- run_safe_step("ExWAS", "M2_native_covariates_with_NAs", function() {
  hl_m2 <- run_exposure_omics_association(
    exposomicset = hca_lung,
    exposures = exposure_vars,
    covariates = c("study", "sex", "age_or_mean_of_age_range", "smoking_status"),
    action = "add"
  )
  export_exwas_outputs(hl_m2, "03_exwas_m2_native_na", plot_flag = FALSE)
})
steps[[length(steps) + 1L]] <- list(result = NULL, record = m2$record)

# 4. Model 3a: Non-NA covariates on all 166 samples ----------------------------
m3a <- run_safe_step("ExWAS", "M3a_nonNA_covariates_all_166", function() {
  hl_m3a <- run_exposure_omics_association(
    exposomicset = hca_lung,
    exposures = exposure_vars,
    covariates = c("study", "sex", "age_or_mean_of_age_range"),
    action = "add"
  )
  export_exwas_outputs(hl_m3a, "03_exwas_m3a_nonNA_covs", plot_flag = TRUE)
})
steps[[length(steps) + 1L]] <- list(
  result = NULL,
  record = transform(
    m3a$record,
    message = if (m3a$record$status == "PASS") {
      sprintf("rows=%d, nominal=%d, fdr<0.05=%d, min_fdr=%.4g",
              m3a$result$n_rows, m3a$result$n_nominal, m3a$result$n_fdr_05, m3a$result$min_fdr)
    } else m3a$record$message
  )
)

# 5. Model 3b: Complete-case subset (!is.na(smoking_status), 149 samples) ------
m3b <- run_safe_step("ExWAS", "M3b_complete_case_smoking_149", function() {
  keep_samples <- rownames(colData(hca_lung))[!is.na(colData(hca_lung)$smoking_status)]
  hl_cc <- hca_lung[, keep_samples]
  hl_m3b <- run_exposure_omics_association(
    exposomicset = hl_cc,
    exposures = exposure_vars,
    covariates = c("study", "sex", "age_or_mean_of_age_range", "smoking_status"),
    action = "add"
  )
  export_exwas_outputs(hl_m3b, "03_exwas_m3b_complete_smoking", plot_flag = TRUE)
})
steps[[length(steps) + 1L]] <- list(
  result = NULL,
  record = transform(
    m3b$record,
    message = if (m3b$record$status == "PASS") {
      sprintf("rows=%d, nominal=%d, fdr<0.05=%d, min_fdr=%.4g",
              m3b$result$n_rows, m3b$result$n_nominal, m3b$result$n_fdr_05, m3b$result$min_fdr)
    } else m3b$record$message
  )
)

# 6. Model 4: Top-20% variance filter sensitivity (unadjusted) -----------------
m4 <- run_safe_step("ExWAS", "M4_unadjusted_top20pct_variance", function() {
  hl_m4 <- run_exposure_omics_association(
    exposomicset = hca_lung,
    exposures = exposure_vars,
    covariates = NULL,
    top_pct = 20,
    filter_by = "variance",
    action = "add"
  )
  export_exwas_outputs(hl_m4, "03_exwas_m4_top20pct", plot_flag = FALSE)
})
steps[[length(steps) + 1L]] <- list(
  result = NULL,
  record = transform(
    m4$record,
    message = if (m4$record$status == "PASS") {
      sprintf("rows=%d, nominal=%d, fdr<0.05=%d, min_fdr=%.4g",
              m4$result$n_rows, m4$result$n_nominal, m4$result$n_fdr_05, m4$result$min_fdr)
    } else m4$record$message
  )
)

exwas_audit <- bind_step_records(steps)
readr::write_csv(exwas_audit, file.path(out_dir, "03_exwas_step_audit.csv"))
print(exwas_audit)
cat("03_run_hca_core_exwas.R COMPLETED\n")
