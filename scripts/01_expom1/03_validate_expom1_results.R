# ==============================================================================
# Script: scripts/01_expom1/03_validate_expom1_results.R
# Purpose: Extract and validate nested association, differential expression, and
#          exposure completeness results from expom_1 via extract_results().
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyexposomics)
  library(MultiAssayExperiment)
  library(dplyr)
  library(readr)
  library(tidyr)
})

source("R/io_helpers.R")
load_project_helpers("R")

out_dir <- file.path("results", "expom_1")
ensure_dir(out_dir)

expom_1 <- load_rdata_object(
  file.path("data", "raw", "expom_1.RData"),
  object_name = "expom_1",
  expected_class = "MultiAssayExperiment"
)

# 1. Validate association results via extract_results() ------------------------
message("--- 1. Validating Association Results ---")
assoc <- extract_results(expom_1, result = "association")

if (!is.null(assoc$assoc_omics$results_df)) {
  assoc_df <- assoc$assoc_omics$results_df
  sig_assoc <- assoc_df %>%
    dplyr::filter(p_adjust < 0.05) %>%
    dplyr::arrange(p_adjust, p.value)

  message(sprintf(
    "assoc_omics rows: %d | FDR < 0.05: %d | nominal p < 0.05: %d",
    nrow(assoc_df),
    nrow(sig_assoc),
    sum(assoc_df$p.value < 0.05, na.rm = TRUE)
  ))

  readr::write_csv(sig_assoc, file.path(out_dir, "04_asociaciones_significativas.csv"))
} else {
  warning("No assoc_omics$results_df found in extract_results(expom_1, 'association').")
}

# 2. Validate differential expression via extract_results() --------------------
message("--- 2. Validating Differential Expression Results ---")
diff_res <- extract_results(expom_1, result = "differential_analysis")

if (!is.null(diff_res$differential_abundance)) {
  diff_df <- diff_res$differential_abundance
  sig_diff <- diff_df %>%
    dplyr::filter(adj.P.Val < 0.05, abs(logFC) > 1) %>%
    dplyr::arrange(adj.P.Val, P.Value)

  message(sprintf(
    "differential_abundance rows: %d | FDR < 0.05 & |logFC| > 1: %d | nominal P.Value < 0.05: %d",
    nrow(diff_df),
    nrow(sig_diff),
    sum(diff_df$P.Value < 0.05, na.rm = TRUE)
  ))

  readr::write_csv(sig_diff, file.path(out_dir, "04_expresion_diferencial.csv"))
} else {
  warning("No differential_abundance table found in extract_results(expom_1, 'differential_analysis').")
}

# 3. Sample metadata missingness check -----------------------------------------
message("--- 3. Validating Sample Data Completeness ---")
exp_df <- pivot_sample(expom_1)

na_summary <- exp_df %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), ~ mean(is.na(.)) * 100)) %>%
  tidyr::pivot_longer(dplyr::everything(), names_to = "Variable", values_to = "Pct_NA") %>%
  dplyr::filter(Pct_NA > 0) %>%
  dplyr::arrange(dplyr::desc(Pct_NA))

readr::write_csv(na_summary, file.path(out_dir, "04_resumen_datos_faltantes.csv"))
message(sprintf("Variables with missing data: %d", nrow(na_summary)))
message("03_validate_expom1_results.R COMPLETED")
