# ==============================================================================
# Script: scripts/00_inspect_raw_bundle.R
# Purpose: Inventory all Zenodo .RData files in data/raw/ using isolated
#          environments and export structural summaries to results/tables/.
# ==============================================================================

source("R/io_helpers.R")
load_project_helpers("R")

data_dir <- file.path("data", "raw")
tables_results_dir <- file.path("results", "tables")
ensure_dir(tables_results_dir)

expected_files <- c(
  "annotated_cb.RData",
  "expom_1.RData",
  "fdata.RData",
  "hca_lung.RData",
  "meta.RData",
  "omics_list.RData"
)

available_files <- list.files(data_dir, pattern = "\\.RData$", full.names = FALSE)
missing_files <- setdiff(expected_files, available_files)
if (length(missing_files) > 0L) {
  warning("Missing expected files: ", paste(missing_files, collapse = ", "))
}

files_to_inspect <- intersect(expected_files, available_files)
if (length(files_to_inspect) == 0L) {
  stop("No expected RData files were found in data/raw/.")
}

cat("Files to inspect:", length(files_to_inspect), "\n")

inventory_rows <- list()
structure_report <- c(
  "TIDYEXPOSOMICS DATA INSPECTION",
  "================================",
  ""
)

for (file_name in files_to_inspect) {
  file_path <- file.path(data_dir, file_name)
  cat("\nInspecting:", file_name, "\n")

  loaded <- load_rdata_object(file_path)
  if (!is.list(loaded) || inherits(loaded, "data.frame")) {
    env <- new.env(parent = emptyenv())
    obj_names <- load(file_path, envir = env)
    loaded <- mget(obj_names, envir = env, inherits = FALSE)
    rm(env)
  }

  structure_report <- c(
    structure_report,
    "",
    "----------------------------------------",
    paste("FILE:", file_name),
    "----------------------------------------",
    paste("Objects found:", length(loaded)),
    ""
  )

  for (object_name in names(loaded)) {
    obj <- loaded[[object_name]]
    object_class <- paste(class(obj), collapse = ", ")
    object_type <- typeof(obj)
    object_dimensions <- get_dimensions(obj)
    object_length <- length(obj)
    object_names <- preview_names(obj)
    column_names <- if (is.data.frame(obj)) preview_names(obj) else NA_character_

    inventory_rows[[length(inventory_rows) + 1L]] <- data.frame(
      file = file_name,
      object = object_name,
      class = object_class,
      type = object_type,
      dimensions = object_dimensions,
      length = object_length,
      names_preview = object_names,
      columns_preview = column_names,
      stringsAsFactors = FALSE
    )

    cat("  Object:", object_name, "\n")
    cat("  Class:", object_class, "\n")
    cat("  Type:", object_type, "\n")
    cat("  Dimensions:", object_dimensions, "\n")

    object_structure <- utils::capture.output(
      utils::str(obj, max.level = 2L, list.len = 10L, vec.len = 6L, give.attr = FALSE)
    )

    structure_report <- c(
      structure_report,
      paste("OBJECT:", object_name),
      paste("Class:", object_class),
      paste("Type:", object_type),
      paste("Dimensions:", object_dimensions),
      paste("Length:", object_length),
      "Structure:",
      object_structure,
      ""
    )
  }

  rm(loaded)
  invisible(gc())
}

data_inventory <- do.call(rbind, inventory_rows)

utils::write.csv(
  data_inventory,
  file = file.path(tables_results_dir, "01_data_inventory.csv"),
  row.names = FALSE,
  na = ""
)

writeLines(
  structure_report,
  con = file.path(tables_results_dir, "01_structure_report.txt"),
  useBytes = TRUE
)

cat("\n========================================\n")
cat("INSPECTION COMPLETED\n")
cat("========================================\n")
cat("Files inspected:", length(files_to_inspect), "\n")
cat("Objects identified:", nrow(data_inventory), "\n")
print(data_inventory)
