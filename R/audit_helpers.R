# ==============================================================================
# R/audit_helpers.R
# Structural, assay, sampleMap, and colData auditing utilities for MAE objects.
# ==============================================================================

#' Safely format object dimensions as "nrow x ncol"
#'
#' @param x Any R object.
#' @return Character scalar with dimensions or `NA_character_`.
get_dimensions <- function(x) {
  dimensions <- tryCatch(dim(x), error = function(e) NULL)
  if (is.null(dimensions)) {
    return(NA_character_)
  }
  paste(dimensions, collapse = " x ")
}

#' Generate a truncated comma-separated preview of names(x)
#'
#' @param x Any R object supporting `names()`.
#' @param max_items Maximum number of names to include before ellipsis.
#' @return Character scalar preview or `NA_character_`.
preview_names <- function(x, max_items = 10L) {
  object_names <- tryCatch(names(x), error = function(e) NULL)
  if (is.null(object_names) || length(object_names) == 0L) {
    return(NA_character_)
  }
  preview <- utils::head(object_names, max_items)
  result <- paste(preview, collapse = ", ")
  if (length(object_names) > max_items) {
    result <- paste0(result, ", ...")
  }
  result
}

#' Print a bounded structural summary of nested lists/data.frames
#'
#' @param x Object to inspect.
#' @param path Display path prefix.
#' @param depth Current recursion depth.
#' @param max_depth Maximum recursion depth.
#' @param max_elements Maximum list elements shown per level.
#' @return Invisibly returns `NULL`.
inspect_tree <- function(x, path = "root", depth = 0L, max_depth = 3L, max_elements = 8L) {
  cat("\n", path, "\n", sep = "")
  cat("Class:", paste(class(x), collapse = ", "), "\n")

  if (is.data.frame(x)) {
    cat("Dimensions:", paste(dim(x), collapse = " x "), "\n")
    cat("Columns:", preview_names(x, max_items = 20L), "\n")
  } else if (is.list(x) && depth < max_depth) {
    cat("Elements:", length(x), "\n")
    elem_names <- names(x)
    for (i in seq_len(min(length(x), max_elements))) {
      el_name <- if (!is.null(elem_names) && nzchar(elem_names[i])) {
        elem_names[i]
      } else {
        paste0("element_", i)
      }
      inspect_tree(
        x[[i]],
        path = paste(path, el_name, sep = "$"),
        depth = depth + 1L,
        max_depth = max_depth,
        max_elements = max_elements
      )
    }
  }
  invisible(NULL)
}

#' Summarize colData variable completeness and optional repeated-ID replication
#'
#' @param mae A `MultiAssayExperiment` object.
#' @param id_col Optional column name in `colData(mae)` identifying subjects/donors.
#' @return A list with `variable_inventory` (`data.frame`) and `id_summary` (list or `NULL`).
summarize_coldata <- function(mae, id_col = NULL) {
  stopifnot(inherits(mae, "MultiAssayExperiment"))
  cd <- as.data.frame(MultiAssayExperiment::colData(mae))
  n_rows <- nrow(cd)

  inventory <- data.frame(
    variable = names(cd),
    class = vapply(cd, function(col) paste(class(col), collapse = "/"), character(1)),
    n_total = rep(n_rows, ncol(cd)),
    n_missing = as.integer(colSums(is.na(cd))),
    pct_missing = round(colMeans(is.na(cd)) * 100, 2),
    n_unique = vapply(cd, function(col) length(unique(col[!is.na(col)])), integer(1)),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  id_summary <- NULL
  if (!is.null(id_col)) {
    if (!id_col %in% colnames(cd)) {
      stop("id_col not found in colData(mae): ", id_col, call. = FALSE)
    }
    ids <- cd[[id_col]]
    id_counts <- table(ids, useNA = "ifany")
    id_summary <- list(
      id_col = id_col,
      n_samples = n_rows,
      n_unique_ids = length(unique(ids[!is.na(ids)])),
      n_repeated_ids = sum(id_counts > 1L),
      max_samples_per_id = max(as.integer(id_counts)),
      counts_per_id = as.data.frame(id_counts, stringsAsFactors = FALSE)
    )
    colnames(id_summary$counts_per_id) <- c(id_col, "n_samples")
  }

  list(variable_inventory = inventory, id_summary = id_summary)
}

#' Summarize numeric distribution and sparsity of one assay matrix
#'
#' @param mat Matrix-like assay data (features x samples).
#' @param assay_name Character scalar assay name.
#' @return One-row `data.frame` with summary metrics.
summarize_assay_matrix <- function(mat, assay_name) {
  dense_mat <- if (is.matrix(mat)) mat else as.matrix(mat)
  vals <- as.numeric(dense_mat)
  finite_vals <- vals[!is.na(vals)]

  row_vars <- apply(dense_mat, 1L, stats::var, na.rm = TRUE)
  is_int_like <- if (length(finite_vals) > 0L) {
    all(abs(finite_vals - round(finite_vals)) < 1e-8)
  } else {
    NA
  }
  max_val <- if (length(finite_vals) > 0L) max(finite_vals) else NA_real_
  qs <- if (length(finite_vals) > 0L) {
    stats::quantile(finite_vals, probs = c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
  } else {
    rep(NA_real_, 5L)
  }

  data.frame(
    assay = assay_name,
    n_features = nrow(dense_mat),
    n_samples = ncol(dense_mat),
    storage_class = paste(class(mat), collapse = "/"),
    n_na = sum(is.na(vals)),
    pct_zero = round(mean(finite_vals == 0) * 100, 2),
    n_zero_var_features = sum(row_vars == 0, na.rm = TRUE),
    n_na_var_features = sum(is.na(row_vars)),
    min_val = qs[1L],
    q25_val = qs[2L],
    median_val = qs[3L],
    q75_val = qs[4L],
    max_val = max_val,
    is_integer_like = is_int_like,
    triggers_log2_gt50 = isTRUE(max_val > 50),
    stringsAsFactors = FALSE
  )
}

#' Perform a comprehensive structural audit of a MultiAssayExperiment
#'
#' @param mae A `MultiAssayExperiment` object.
#' @param id_col Optional donor/subject ID column in `colData(mae)`.
#' @return A list with `assay_summary`, `sample_overlap`, `common_samples_all_assays`,
#'   `alignment_summary`, `coldata_inventory`, and `id_summary`.
audit_mae_structure <- function(mae, id_col = NULL) {
  stopifnot(inherits(mae, "MultiAssayExperiment"))
  exps <- MultiAssayExperiment::experiments(mae)
  exp_names <- names(exps)
  smap <- as.data.frame(MultiAssayExperiment::sampleMap(mae))
  coldata_names <- rownames(MultiAssayExperiment::colData(mae))

  assay_rows <- lapply(exp_names, function(nm) {
    se <- exps[[nm]]
    summarize_assay_matrix(SummarizedExperiment::assay(se), nm)
  })
  assay_summary <- do.call(rbind, assay_rows)

  sample_lists <- stats::setNames(
    lapply(exp_names, function(nm) colnames(exps[[nm]])),
    exp_names
  )
  overlap_mat <- outer(
    exp_names,
    exp_names,
    Vectorize(function(a, b) length(intersect(sample_lists[[a]], sample_lists[[b]])))
  )
  dimnames(overlap_mat) <- list(exp_names, exp_names)

  common_all <- Reduce(intersect, sample_lists)

  alignment_rows <- lapply(exp_names, function(nm) {
    cols <- sample_lists[[nm]]
    smap_sub <- smap[smap$assay == nm, , drop = FALSE]
    data.frame(
      assay = nm,
      n_assay_cols = length(cols),
      n_smap_rows = nrow(smap_sub),
      all_cols_in_coldata_rownames = all(cols %in% coldata_names),
      identical_order_with_coldata = identical(cols, coldata_names[coldata_names %in% cols]),
      all_cols_in_smap_colname = all(cols %in% smap_sub$colname),
      all_smap_primary_in_coldata = all(smap_sub$primary %in% coldata_names),
      stringsAsFactors = FALSE
    )
  })
  alignment_summary <- do.call(rbind, alignment_rows)

  cd_audit <- summarize_coldata(mae, id_col = id_col)

  list(
    assay_summary = assay_summary,
    sample_overlap = overlap_mat,
    common_samples_all_assays = common_all,
    alignment_summary = alignment_summary,
    coldata_inventory = cd_audit$variable_inventory,
    id_summary = cd_audit$id_summary
  )
}
