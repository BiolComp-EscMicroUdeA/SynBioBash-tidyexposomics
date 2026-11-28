# ==============================================================================
# Script: scripts/02_hca_lung/01_profile_hca_lung.R
# Purpose: Deep structural, donor/study, and environmental exposure profiling
#          of data/raw/hca_lung.RData.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyexposomics)
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(tidyr)
})

source("R/io_helpers.R")
load_project_helpers("R")

out_dir <- file.path("results", "hca_lung")
ensure_dir(out_dir)

# 1. Load & structural audit ---------------------------------------------------
hca_lung <- load_rdata_object(
  file.path("data", "raw", "hca_lung.RData"),
  object_name = "hca_lung",
  expected_class = "MultiAssayExperiment"
)

audit <- audit_mae_structure(hca_lung, id_col = "donor_id")

readr::write_csv(audit$assay_summary, file.path(out_dir, "01_assay_summary.csv"))
readr::write_csv(audit$alignment_summary, file.path(out_dir, "01_alignment_summary.csv"))
readr::write_csv(audit$coldata_inventory, file.path(out_dir, "01_coldata_inventory.csv"))

overlap_df <- tibble::rownames_to_column(as.data.frame(audit$sample_overlap), "assay")
readr::write_csv(overlap_df, file.path(out_dir, "01_sample_overlap_matrix.csv"))

cat("Common samples across all 11 assays:", length(audit$common_samples_all_assays), "\n")
cat(
  "Unique donors:", audit$id_summary$n_unique_ids,
  "out of", audit$id_summary$n_samples, "samples",
  "(repeated donors:", audit$id_summary$n_repeated_ids, ")\n"
)

# 2. Donor replication & study breakdown ---------------------------------------
cd <- as.data.frame(colData(hca_lung))
cd$sample_id <- rownames(cd)

donor_rep <- as.data.frame(
  table(samples_per_donor = audit$id_summary$counts_per_id$n_samples),
  stringsAsFactors = FALSE
)
colnames(donor_rep) <- c("samples_per_donor", "n_donors")
readr::write_csv(donor_rep, file.path(out_dir, "01_donor_replication_counts.csv"))

study_breakdown <- cd %>%
  dplyr::group_by(study) %>%
  dplyr::summarise(
    n_samples = dplyr::n(),
    n_unique_donors = dplyr::n_distinct(donor_id),
    n_smoking_never = sum(smoking_status == "never", na.rm = TRUE),
    n_smoking_former = sum(smoking_status == "former", na.rm = TRUE),
    n_smoking_active = sum(smoking_status == "active", na.rm = TRUE),
    n_smoking_na = sum(is.na(smoking_status)),
    n_tumor_adjacent = sum(lung_condition != "Healthy", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(n_samples))
readr::write_csv(study_breakdown, file.path(out_dir, "01_donor_study_breakdown.csv"))

# 3. Environmental exposure profiling ------------------------------------------
codebook <- as.data.frame(metadata(hca_lung)$codebook)
exposure_vars <- codebook$variable[
  !codebook$category %in% c("id", "covariate", "metadata", "outcome")
]

# Within-donor variation across repeated donors
repeated_ids <- audit$id_summary$counts_per_id$donor_id[
  audit$id_summary$counts_per_id$n_samples > 1L
]
cd_rep <- cd[cd$donor_id %in% repeated_ids, , drop = FALSE]

within_donor_rows <- lapply(exposure_vars, function(v) {
  per_donor_sd <- tapply(cd_rep[[v]], as.character(cd_rep$donor_id), stats::sd, na.rm = TRUE)
  data.frame(
    exposure = v,
    n_repeated_donors = length(per_donor_sd),
    n_donors_nonzero_sd = sum(per_donor_sd > 1e-8, na.rm = TRUE),
    median_within_donor_sd = stats::median(per_donor_sd, na.rm = TRUE),
    max_within_donor_sd = max(per_donor_sd, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
})
within_donor_df <- do.call(rbind, within_donor_rows)
readr::write_csv(within_donor_df, file.path(out_dir, "01_within_donor_exposure_sd.csv"))

# Distributions and confounding checks vs study and smoking_status
exp_dist_rows <- lapply(exposure_vars, function(v) {
  vals <- cd[[v]]
  sw_p <- stats::shapiro.test(vals)$p.value
  study_p <- summary(stats::aov(vals ~ factor(cd$study)))[[1]][["Pr(>F)"]][1L]
  smoke_mask <- !is.na(cd$smoking_status)
  smoke_p <- summary(stats::aov(vals[smoke_mask] ~ factor(cd$smoking_status[smoke_mask])))[[1]][["Pr(>F)"]][1L]
  cond_p <- stats::wilcox.test(vals ~ factor(cd$lung_condition))$p.value

  data.frame(
    exposure = v,
    category = codebook$category[match(v, codebook$variable)],
    mean = mean(vals, na.rm = TRUE),
    sd = stats::sd(vals, na.rm = TRUE),
    median = stats::median(vals, na.rm = TRUE),
    iqr = stats::IQR(vals, na.rm = TRUE),
    min = min(vals, na.rm = TRUE),
    max = max(vals, na.rm = TRUE),
    shapiro_p = sw_p,
    anova_study_p = study_p,
    anova_smoking_p = smoke_p,
    wilcox_condition_p = cond_p,
    stringsAsFactors = FALSE
  )
})
exp_dist_df <- do.call(rbind, exp_dist_rows)
readr::write_csv(exp_dist_df, file.path(out_dir, "01_exposure_distributions.csv"))

# Correlation heatmap across the 12 exposures
cor_mat <- stats::cor(cd[, exposure_vars, drop = FALSE], use = "pairwise.complete.obs")
cor_long <- as.data.frame(as.table(cor_mat), stringsAsFactors = FALSE)
colnames(cor_long) <- c("exposure_x", "exposure_y", "pearson_r")
cor_long$exposure_x <- factor(cor_long$exposure_x, levels = exposure_vars)
cor_long$exposure_y <- factor(cor_long$exposure_y, levels = rev(exposure_vars))

p_cor <- ggplot2::ggplot(cor_long, ggplot2::aes(x = exposure_x, y = exposure_y, fill = pearson_r)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", pearson_r)), size = 2.8) +
  ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1)) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
  ggplot2::labs(
    title = "hca_lung: Pearson Correlation Across 12 Standardized Exposures",
    x = NULL,
    y = NULL,
    fill = "Pearson r"
  )

ggplot2::ggsave(
  file.path(out_dir, "01_exposure_correlations.png"),
  plot = p_cor,
  width = 9,
  height = 7.5,
  dpi = 300
)

cat("01_profile_hca_lung.R COMPLETED\n")
