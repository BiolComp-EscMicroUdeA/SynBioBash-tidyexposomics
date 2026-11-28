# ==============================================================================
# Script: scripts/01_expom1/01_audit_expom1.R
# Purpose: Audit the expom_1 MultiAssayExperiment benchmark object, embedded
#          results, missingness, gene expression variance, and DIABLO outputs.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyexposomics)
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
})

source("R/io_helpers.R")
load_project_helpers("R")

results_dir <- file.path("results", "expom_1")
ensure_dir(results_dir)

cat("tidyexposomics:", as.character(packageVersion("tidyexposomics")), "\n")

# 1. Load and audit MAE --------------------------------------------------------
expom <- load_rdata_object(
  file.path("data", "raw", "expom_1.RData"),
  object_name = "expom_1",
  expected_class = "MultiAssayExperiment"
)

cat("\nObject loaded successfully.\n")
cat("Experiments:", paste(names(experiments(expom)), collapse = ", "), "\n")

mae_audit <- audit_mae_structure(expom)

utils::write.csv(
  mae_audit$assay_summary,
  file.path(results_dir, "01_assay_summary.csv"),
  row.names = FALSE
)

utils::write.csv(
  mae_audit$coldata_inventory,
  file.path(results_dir, "02_coldata_inventory.csv"),
  row.names = FALSE
)

# 2. Embedded results inventory ------------------------------------------------
cat("\n--- EXISTING RESULTS ---\n")

result_types <- c(
  "codebook",
  "quality_control",
  "correlation",
  "association",
  "differential_analysis",
  "multiomics_integration",
  "network",
  "enrichment"
)

result_inventory <- data.frame(
  result_type = result_types,
  available = vapply(
    result_types,
    function(x) {
      res <- tryCatch(
        extract_results(exposomicset = expom, result = x),
        error = function(e) NULL
      )
      !is.null(res)
    },
    logical(1)
  ),
  stringsAsFactors = FALSE
)

print(result_inventory)
utils::write.csv(
  result_inventory,
  file.path(results_dir, "02_existing_results.csv"),
  row.names = FALSE
)

cat("\n--- PIPELINE SUMMARY ---\n")
expom_metadata <- metadata(expom)
if (!is.null(expom_metadata$summary) && !is.null(expom_metadata$summary$steps)) {
  run_pipeline_summary(
    exposomicset = expom,
    console_print = TRUE,
    diagram_print = FALSE,
    include_notes = TRUE
  )
} else {
  cat("No pipeline step history found.\n")
}

# 3. Missingness QC ------------------------------------------------------------
cat("\n--- MISSINGNESS ANALYSIS ---\n")

missing_plot <- plot_missing(
  exposomicset = expom,
  plot_type = "summary",
  threshold = 0
)
ggplot2::ggsave(
  filename = file.path(results_dir, "02_missingness_summary.png"),
  plot = missing_plot,
  width = 10,
  height = 6,
  dpi = 300
)

exposure_missing_plot <- plot_missing(
  exposomicset = expom,
  plot_type = "lollipop",
  threshold = 0,
  layers = "Exposure"
)
ggplot2::ggsave(
  filename = file.path(results_dir, "02_exposure_missingness.png"),
  plot = exposure_missing_plot,
  width = 12,
  height = 8,
  dpi = 300
)

missing_summary <- mae_audit$coldata_inventory[
  mae_audit$coldata_inventory$n_missing > 0L,
  c("variable", "n_missing", "pct_missing"),
  drop = FALSE
]
colnames(missing_summary) <- c("variable", "missing_values", "missing_pct")
missing_summary <- missing_summary[order(-missing_summary$missing_pct), , drop = FALSE]

utils::write.csv(
  missing_summary,
  file.path(results_dir, "02_missing_values_by_variable.csv"),
  row.names = FALSE
)
cat("Variables with missing values:", nrow(missing_summary), "\n")

# 4. Gene expression variance --------------------------------------------------
cat("\n--- EXPRESSION SUMMARY ---\n")
gene_expression <- experiments(expom)[["Gene Expression"]]
expression_matrix <- assay(gene_expression)
feature_variance <- apply(expression_matrix, 1L, stats::var, na.rm = TRUE)

expression_summary <- data.frame(
  feature_id = rownames(expression_matrix),
  variance = feature_variance,
  stringsAsFactors = FALSE
)
utils::write.csv(
  expression_summary,
  file.path(results_dir, "02_gene_expression_variance.csv"),
  row.names = FALSE
)

cat("Features:", nrow(expression_matrix), "Samples:", ncol(expression_matrix), "\n")
cat("Zero-variance features:", sum(feature_variance == 0, na.rm = TRUE), "\n")

# 5. Embedded structure inspection ---------------------------------------------
cat("\n--- INSPECTING EMBEDDED RESULTS ---\n")
association_results <- extract_results(exposomicset = expom, result = "association")
inspect_tree(association_results, path = "association")

diablo_results <- extract_results(exposomicset = expom, result = "multiomics_integration")
inspect_tree(diablo_results, path = "multiomics_integration")

if (!is.null(diablo_results$integration_results$result)) {
  diablo <- diablo_results$integration_results$result
  common_features <- diablo_results$common_top_factor_features
  cat("\nDIABLO components:", diablo$ncomp, "\n")
  cat("DIABLO blocks:", paste(names(diablo$X), collapse = ", "), "\n")
  cat("Common top factor features:", nrow(common_features), "\n")
}

writeLines(
  utils::capture.output(utils::sessionInfo()),
  file.path(results_dir, "02_session_info.txt")
)

cat("\n01_audit_expom1.R COMPLETED\n")
