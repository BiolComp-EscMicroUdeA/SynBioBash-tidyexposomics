# Technical & Biological Dissection Report: `tidyexposomics` (`v1.0.0`) on `hca_lung.RData`

**Date:** 2026-11-27  
**Package evaluated:** `tidyexposomics` `v1.0.0`  
**Target dataset:** [`data/raw/hca_lung.RData`](../../data/raw/hca_lung.RData)  
**Benchmark reference:** [`data/raw/expom_1.RData`](../../data/raw/expom_1.RData)  

---

## 1. Executive Summary & Viability Verdict

**Overall Verdict: `tidyexposomics` (`v1.0.0`) is viable ONLY as an exploratory prototyping wrapper for small, single-sample-per-subject, pre-normalized pseudobulk matrices—and is NOT statistically or architecturally ready out-of-the-box for multi-study, multi-donor scRNA-seq / pseudobulk exposome inference.**

Across 5 empirical ExWAS models spanning **12 environmental exposures × 11 lung cell lineages × 27,402 genes** (`3,617,064` tests per full model):
1. **Repeated-donor non-independence is ignored:** `166` samples come from `107` unique `donor_id`s (`32` donors have `2–6` samples), yet `.run_limma_trend()` fits fixed-effect `limma::lmFit()` with no `duplicateCorrelation` or mixed-effects blocking.
2. **Covariate `NA`s crash adjusted models natively:** Passing `smoking_status` (`17` `NA`s) into `run_exposure_omics_association()` fails immediately (`FAIL`, `0.172s`) with `"row dimension of design doesn't match column dimension of data object"` because `stats::model.matrix()` drops `NA` rows while the expression matrix retains all columns.
3. **Multi-assay PCA collapses sample coverage by 87%:** `run_pca()` intersects sample IDs across *all* 11 cell-type assays simultaneously, shrinking `166` samples down to **`21` common samples** (`301,436` vertically stacked features) because alveolar (`AT2`) and airway (`Basal`) compartments rarely co-occur in the same biopsy (`27`-sample pairwise overlap).
4. **Global FDR pooling across 3.6M tests obscures lineage signals:** `run_exposure_omics_association()` computes `stats::p.adjust(..., method = "fdr")` across all `exposures × assays × features` combined (`3,617,064` tests), yielding **0 FDR-significant associations (`p_adjust < 0.05`)** across all tested models (lowest adjusted p-value = `0.4112` in complete-case `M3b`).
5. **The 12 environmental exposures in `hca_lung.RData` are synthetic/standardized covariates:** They follow near-$N(0, 1)$ distributions (`11/12` pass Shapiro-Wilk; `158` unique values across `166` samples) and **vary substantially within repeated biopsies of the exact same donor** (`30/32` repeated donors have non-zero within-donor SD, median SD `0.47–1.04`). Thus, `hca_lung.RData` is a structural/API stress-test object rather than a dataset with real ambient environmental measurements.

---

## 2. Biological & Structural Anatomy of `hca_lung.RData`

### 2.1 MultiAssayExperiment & Cell-Lineage Composition

`hca_lung.RData` is a `MultiAssayExperiment` containing **11 cell-lineage `SummarizedExperiment` assays**, each profiling the exact same **27,402 Ensembl genes** across different subsets of the **166 samples** (`1,212` `sampleMap` entries total; all assay column orders align with `sampleMap`, though none match `colData` row order directly).

| Cell Lineage Assay | Biological Role in Human Lung | Samples ($n$) | Zero Rate (%) | Zero-Var Genes | Median | Max Value | `max > 50` (`log2` Trigger) |
|---|---|---:|---:|---:|---:|---:|---|
| `Macrophages` | Alveolar & interstitial innate immune phagocytes | 115 | 51.16% | 1,572 | 0.00 | 107,062.54 | `TRUE` |
| `AT2` | Alveolar type 2 epithelial cells (surfactant, progenitor) | 86 | 48.21% | 1,931 | 0.41 | 35,251.04 | `TRUE` |
| `Basal` | Airway basal stem/progenitor epithelium | 97 | 47.90% | 730 | 0.37 | 30,682.46 | `TRUE` |
| `EC_venous` | Venous vascular endothelial cells | 106 | 64.12% | 4,636 | 0.00 | 7,218.73 | `TRUE` |
| `T_cell_lineage` | Adaptive T lymphocytes | 114 | 60.91% | 3,430 | 0.00 | 27,231.70 | `TRUE` |
| `Fibroblasts` | Stromal extracellular-matrix fibroblasts | 101 | 60.31% | 2,345 | 0.00 | 24,993.05 | `TRUE` |
| `Multiciliated_lineage` | Airway mucociliary clearance epithelium | 138 | 48.06% | 1,184 | 0.33 | 10,730.10 | `TRUE` |
| `B_cell_lineage` | Adaptive B / plasma cells | 88 | 70.11% | 5,756 | 0.00 | 5,656.69 | `TRUE` |
| `Secretory` | Club / goblet airway secretory epithelium | 137 | 51.10% | 842 | 0.00 | 49,059.42 | `TRUE` |
| `Monocytes` | Circulating/recruited myeloid monocytes | 103 | 60.70% | 4,018 | 0.00 | 12,944.93 | `TRUE` |
| `Dendritic_cells` | Antigen-presenting dendritic cells | 127 | 64.53% | 4,502 | 0.00 | 4,912.75 | `TRUE` |

*Key structural observations from [`01_assay_summary.csv`](../hca_lung/01_assay_summary.csv) and [`01_sample_overlap_matrix.csv`](../hca_lung/01_sample_overlap_matrix.csv):*
- All 11 matrices are dense `matrix` objects (`is_integer_like = FALSE`) with `0` `NA`s and `47.9%–70.1%` zeros, typical of aggregated/normalized pseudobulk expression.
- **Compartment sparsity:** Parenchymal `AT2` ($n=86$) and airway `Basal` ($n=97$) share only **27 samples**, explaining why intersecting all 11 assays leaves just **21 samples**.

### 2.2 Donors, Studies & Clinical Metadata

From [`01_coldata_inventory.csv`](../hca_lung/01_coldata_inventory.csv), [`01_donor_replication_counts.csv`](../hca_lung/01_donor_replication_counts.csv), and [`01_donor_study_breakdown.csv`](../hca_lung/01_donor_study_breakdown.csv):
- **Donor replication:** `166` samples originate from **`107` unique `donor_id`s** (`75` donors with 1 sample, `18` with 2, `4` with 3, `8` with 4, `1` with 5, `1` with 6). For instance, `Barbry_Leroy_2020` contributes `33` samples from only `10` donors, and `Meyer_2019` contributes `12` samples from `3` donors.
- **11 HCA studies** span `Banovich_Kropski_2020` (`41` samples / `38` donors) down to `Krasnow_2020` (`5` samples / `3` donors).
- **Clinical imbalance & missingness:**
  - `lung_condition` (codebook `"outcome"`): `161` `Healthy` vs `5` `Healthy (tumor adjacent)` (all 5 from `Krasnow_2020`).
  - `smoking_status`: `83` `never`, `37` `active`, `29` `former`, and **`17` `NA`** (`10.24%`: `10/10` in `Misharin_2021`, `5/9` in `Jain_Misharin_2021`, `2/41` in `Banovich_Kropski_2020`).
  - High-missingness metadata: `mixed_ancestry` (`98.19%` `NA`), `age_range` (`77.11%` `NA`), `cause_of_death` (`71.08%` `NA`), `sequencing_platform` (`1` `NA`, `0.6%`).
  - Complete (`0` `NA`s): `donor_id`, `sex`, `age_or_mean_of_age_range`, `BMI`, `study`, `lung_condition`, and all 12 exposures.

### 2.3 Nature of the 12 Environmental Exposures

From [`01_exposure_distributions.csv`](../hca_lung/01_exposure_distributions.csv) and [`01_within_donor_exposure_sd.csv`](../hca_lung/01_within_donor_exposure_sd.csv):
- **12 continuous variables** (`PM2_5`, `PM10`, `NO2`, `O3`, `SO2`, `benzene`, `formaldehyde`, `diesel_exhaust`, `indoor_VOC`, `wood_smoke`, `traffic_noise`, `radon`) have mean `~0` (`-0.09` to `0.20`), SD `~1` (`0.88` to `1.06`), and pass Shapiro-Wilk normality except `diesel_exhaust` ($p = 0.0456$).
- **Confounding / correlation structure:** `O3` ($p = 5.36 \times 10^{-4}$) and `diesel_exhaust` ($p = 2.75 \times 10^{-3}$) show significant ANOVA associations with `smoking_status`, while `radon` associates with `lung_condition` (Wilcoxon $p = 0.0113$).
- **Within-donor variation anomaly:** Across the `32` repeated donors, **`30` donors have distinct exposure values across their own repeated biopsies** (median within-donor SD `0.47` for `PM10` up to `1.04` for `benzene`), proving the exposure columns were attached at the sample level rather than representing true donor-level residential histories.

---

## 3. Empirical Audit of `tidyexposomics` (`v1.0.0`)

### 3.1 QC, Tidy Verbs & PCA Stress-Test

Results from [`02_qc_step_audit.csv`](../hca_lung/02_qc_step_audit.csv) and [`02_pca_summary.csv`](../hca_lung/02_pca_summary.csv):

| Step | Status | Runtime (s) | Empirical Behavior & Caveats |
|---|---|---:|---|
| `pivot_sample()` | `PASS` | 0.042 | Returns `166 × 30` sample metadata table cleanly. |
| `pivot_feature()` | `PASS` | 0.532 | Returns feature annotations cleanly across assays. |
| `pivot_exp("Macrophages")` / `pivot_exp("AT2")` | `PASS` | 6.192 / 1.572 | Works on `hca_lung` (unlike `expom_1` where `exposures` failed sample-order check). |
| `plot_missing("summary")` / `plot_missing("lollipop", "Exposure")` | `PASS` | 3.827 / 3.887 | Transposes every `27,402 × N` matrix via `as.data.frame(t(assay(exp)))`; scales poorly for larger scRNA-seq cohorts. |
| `run_normality_check()` + `plot_normality_summary()` | `PASS` | 0.681 | Tests all 14 numeric `colData` columns (`11` Normal, `3` Not Normal: `age_or_mean_of_age_range`, `BMI`, `diesel_exhaust`). |
| `run_pca()` + `plot_pca()` | `PASS` | 22.959 | Intersects all 11 assays → **only `21` common samples** and **`301,436` stacked features** (`0` outliers detected). |

### 3.2 Core ExWAS (`run_exposure_omics_association()`) Source & Runtime Dissection

Inspecting `tidyexposomics::run_exposure_omics_association`, `.run_exposure_omics_limma`, and `.run_limma_trend` revealed five critical behaviors, verified empirically in [`03_exwas_step_audit.csv`](../hca_lung/03_exwas_step_audit.csv):

| Model | Specification | Status | Runtime (s) | Tests (`nrow`) | Nominal $p < 0.05$ | FDR $< 0.05$ | Min FDR | Observed Mechanism |
|---|---|---|---:|---:|---:|---:|---:|---|
| `M1_unadjusted_all_genes` | `covariates = NULL` (166 samples) | `PASS` | 69.304 | 3,617,064 | 98,335 (2.72%) | 0 | 1.0000 | Inflated in `Macrophages` × `radon` (`13,274` nominal hits) due to unadjusted study/donor structure |
| `M2_native_covariates_with_NAs` | `study + sex + age + smoking_status` (raw) | `FAIL` | 0.172 | — | — | — | — | Error: `"row dimension of design doesn't match column dimension of data object"` |
| `M3a_nonNA_covariates_all_166` | `study + sex + age_or_mean_of_age_range` | `PASS` | 224.457 | 3,617,064 | 84,070 (2.32%) | 0 | 1.0000 | Emits `Coefficients not estimable: study...` warnings where study subsets are collinear |
| `M3b_complete_case_smoking_149` | `!is.na(smoking_status)` (149 samples) | `PASS` | 216.798 | 3,617,064 | 104,094 (2.88%) | 0 | 0.4112 | Top hit: `Monocytes` × `wood_smoke` (`ENSG00000261693`, $p = 1.14 \times 10^{-7}$, FDR $= 0.4112$) |
| `M4_unadjusted_top20pct_variance` | `top_pct = 20` (`5,481` genes/lineage) | `PASS` | 22.661 | 723,492 | 15,818 (2.19%) | 0 | 1.0000 | `Macrophages` × `radon` has `5,389 / 5,481` (`98.3%`) genes at $p < 0.05$ unadjusted |

#### Root Causes Verified in Source Code
1. **Silent `NA` design-matrix crash (`M2`):** `.run_limma_trend()` calls `design <- stats::model.matrix(formula, data = df)` (which silently drops rows containing `NA` via `na.action = na.omit`), then passes the unsubsetted `mat` directly to `limma::lmFit(mat, design)`. Any covariate with even a single `NA` (such as `smoking_status`, `17` `NA`s, or `sequencing_platform`, `1` `NA`) crashes `lmFit()`.
2. **No donor-level random effects or blocking:** `.run_limma_trend()` calls `limma::lmFit(mat, design)` without `block = colData$donor_id` or `limma::duplicateCorrelation()`. Repeated samples from the same donor are treated as independent observations, inflating false-positive variance precision.
3. **Silent `log2(mat + 1)` heuristic:** `.run_limma_trend()` runs `if (max(mat, na.rm = TRUE) > 50) mat <- log2(mat + 1)` unconditionally on every assay—without checking library-size scaling, count-vs-CPM provenance, or whether an assay is already log-transformed.
4. **Per-assay re-standardization of exposures:** `.run_exposure_omics_limma()` re-runs `scale(colData(se)[[exp_var]])` separately inside each cell-lineage subset (`86` to `138` samples), so regression `estimate`s are not on an identical scale across lineages.
5. **Global FDR across all lineages × exposures:** `p.adjust(p.value, method = "fdr")` is applied *after* `dplyr::bind_rows()` across all `12 × 11 × 27,402 = 3,617,064` tests rather than per lineage or per exposure hypothesis family.
6. **Study-covariate rank deficiency (`M3a`, `M3b`):** Because different studies contribute different cell-lineage subsets (and `Misharin_2021` / `Jain_Misharin_2021` lose samples when filtering `smoking_status`), `limma::lmFit()` emits repeated `Coefficients not estimable: study...` warnings for confounded study levels.

---

## 4. Benchmark Summary on `expom_1.RData` (Refactored Pipeline)

Re-running the refactored benchmark ([`scripts/01_expom1/`](../../scripts/01_expom1/)) confirmed:
- `02_test_tidyexposomics_api.R`: **8/11 `PASS`**, **3/11 `FAIL`** (`pivot_exp("exposures")` fails sample-order check; `run_create_network("degs")` fails because no `"degs"` correlation data exists; `plot_enrichment()` fails with `"argument is of length zero"`).
- `03_validate_expom1_results.R`: Fixing the flat `metadata()` bug to use `extract_results()` properly confirms `assoc_omics` has `1,099` rows (`44` nominal $p < 0.05$, `0` FDR $< 0.05$) and `differential_abundance` has `48,404` rows (`2,370` nominal $P < 0.05$, `0` at FDR $< 0.05$ & `|logFC| > 1`).

---

## 5. R Engineering Improvements & Recommendations

### What Changed in This Repository
- **`R/` pure helper modules ([`io_helpers.R`](../../R/io_helpers.R), [`audit_helpers.R`](../../R/audit_helpers.R), [`exwas_helpers.R`](../../R/exwas_helpers.R)):** Eliminated duplicated structural code, global `.RData` pollution (`load_rdata_object()` uses isolated `new.env()`), and global `<<-` mutation (`run_safe_step()` returns explicit `list(result, record)` values).
- **Pre-flight covariate auditing:** `profile_covariate_completeness()` catches missingness attrition *before* `model.matrix()` fails inside `limma`.
- **Automated `testthat` suite ([`test-resultados.R`](../../tests/testthat/test-resultados.R)):** Replaced the `expect_true(TRUE)` stub with real unit tests on synthetic `MultiAssayExperiment` objects and consistency assertions on pipeline CSVs.

### Recommended Next Steps for Real scRNA-seq + Exposome Studies
1. **Do not rely on `tidyexposomics` `v1.0.0` `lmFit` directly for multi-donor scRNA-seq pseudobulk.** Use `limma::duplicateCorrelation(..., block = donor_id)` or `dream` / `variancePartition` / `lme4` mixed models per cell type (or aggregate to one pseudobulk profile per `donor_id × cell_type`).
2. **Pre-normalize explicitly** (e.g., `edgeR::cpm(..., log = TRUE)` / `voomWithDreamWeights`) rather than letting `.run_limma_trend()` trigger `log2(mat + 1)` silently at `max > 50`.
3. **Filter covariates and samples per assay explicitly** before modeling, and apply hierarchical or per-cell-type FDR control rather than pooling 3.6M tests blindly across unrelated exposures and cell lineages.
