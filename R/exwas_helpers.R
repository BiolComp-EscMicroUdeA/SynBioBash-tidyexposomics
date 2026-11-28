# ==============================================================================
# R/exwas_helpers.R
# Pure step-execution wrappers, covariate completeness checks, and ExWAS summaries.
# ==============================================================================

#' Execute a pipeline step safely without global state mutation
#'
#' @param phase Character label for the pipeline phase.
#' @param step_name Character label for the step or function tested.
#' @param expr_fn Zero-argument function executing the step.
#' @return A list with `result` (return value or `NULL` on failure) and `record`
#'   (one-row `data.frame` with status, elapsed seconds, and message).
run_safe_step <- function(phase, step_name, expr_fn) {
  stopifnot(is.function(expr_fn))
  t_start <- proc.time()[["elapsed"]]
  status <- "PASS"
  msg <- "OK"

  val <- tryCatch(
    expr_fn(),
    error = function(e) {
      status <<- "FAIL"
      msg <<- conditionMessage(e)
      NULL
    }
  )

  elapsed <- round(proc.time()[["elapsed"]] - t_start, 3)

  list(
    result = val,
    record = data.frame(
      phase = phase,
      step = step_name,
      status = status,
      elapsed_sec = elapsed,
      message = msg,
      stringsAsFactors = FALSE
    )
  )
}

#' Combine audit records produced by run_safe_step()
#'
#' @param step_results List of objects returned by `run_safe_step()`.
#' @return A `data.frame` stacking all step audit records.
bind_step_records <- function(step_results) {
  records <- lapply(step_results, `[[`, "record")
  do.call(rbind, records)
}

#' Profile covariate NA counts and complete-case attrition across MAE assays
#'
#' @param mae A `MultiAssayExperiment` object.
#' @param covariates Character vector of covariate column names in `colData(mae)`.
#' @return A `data.frame` detailing complete cases and NA counts per assay.
profile_covariate_completeness <- function(mae, covariates) {
  stopifnot(inherits(mae, "MultiAssayExperiment"))
  cd <- as.data.frame(MultiAssayExperiment::colData(mae))
  missing_cols <- setdiff(covariates, colnames(cd))
  if (length(missing_cols) > 0L) {
    stop("Covariates missing from colData(mae): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  subsets <- c(
    list(ALL_COLDATA = rownames(cd)),
    lapply(MultiAssayExperiment::experiments(mae), colnames)
  )

  rows <- lapply(names(subsets), function(scope) {
    sub_df <- cd[rownames(cd) %in% subsets[[scope]], covariates, drop = FALSE]
    complete_mask <- stats::complete.cases(sub_df)
    complete_df <- sub_df[complete_mask, , drop = FALSE]

    collapsed_factors <- vapply(covariates, function(cov) {
      vals <- complete_df[[cov]]
      if (is.character(vals) || is.factor(vals)) {
        length(unique(vals)) < 2L
      } else {
        FALSE
      }
    }, logical(1))

    na_counts <- stats::setNames(
      vapply(covariates, function(cov) sum(is.na(sub_df[[cov]])), integer(1)),
      paste0("na_", covariates)
    )

    base_row <- data.frame(
      scope = scope,
      n_samples = nrow(sub_df),
      n_complete_cases = sum(complete_mask),
      n_dropped_by_na = sum(!complete_mask),
      collapsed_categorical_covariates = paste(covariates[collapsed_factors], collapse = "; "),
      stringsAsFactors = FALSE
    )
    cbind(base_row, as.data.frame(as.list(na_counts), stringsAsFactors = FALSE))
  })

  do.call(rbind, rows)
}

#' Summarize run_exposure_omics_association() results by assay and exposure
#'
#' @param exwas_df Data frame/tibble from `metadata(mae)$association$exposure_omics$results_df`.
#' @param fdr_thresh Adjusted p-value threshold for significance counts.
#' @param nominal_thresh Raw p-value threshold for nominal counts.
#' @return A `data.frame` aggregated by `exp_name` and `exposure`.
summarize_exwas_results <- function(exwas_df, fdr_thresh = 0.05, nominal_thresh = 0.05) {
  if (is.null(exwas_df) || nrow(exwas_df) == 0L) {
    return(data.frame(
      exp_name = character(),
      exposure = character(),
      n_tested = integer(),
      n_nominal = integer(),
      n_fdr = integer(),
      min_p_value = numeric(),
      min_p_adjust = numeric(),
      max_abs_estimate = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  required_cols <- c("exp_name", "exposure", "p.value", "p_adjust", "estimate")
  missing_cols <- setdiff(required_cols, colnames(exwas_df))
  if (length(missing_cols) > 0L) {
    stop("exwas_df missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  groups <- split(exwas_df, paste(exwas_df$exp_name, exwas_df$exposure, sep = "\r"))
  rows <- lapply(groups, function(g) {
    data.frame(
      exp_name = as.character(g$exp_name[1L]),
      exposure = as.character(g$exposure[1L]),
      n_tested = nrow(g),
      n_nominal = sum(g$p.value < nominal_thresh, na.rm = TRUE),
      n_fdr = sum(g$p_adjust < fdr_thresh, na.rm = TRUE),
      min_p_value = min(g$p.value, na.rm = TRUE),
      min_p_adjust = min(g$p_adjust, na.rm = TRUE),
      max_abs_estimate = max(abs(g$estimate), na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$min_p_adjust, out$min_p_value), , drop = FALSE]
}
