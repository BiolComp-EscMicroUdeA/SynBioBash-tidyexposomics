# ==============================================================================
# R/io_helpers.R
# Pure I/O utilities for safe directory creation and isolated .RData loading.
# ==============================================================================

#' Create a directory if it does not already exist
#'
#' @param path Character scalar directory path.
#' @return Invisibly returns `path`.
ensure_dir <- function(path) {
  stopifnot(is.character(path), length(path) == 1L, nzchar(path))
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

#' Load an object from an .RData file inside an isolated environment
#'
#' @param file_path Path to the `.RData` file.
#' @param object_name Optional name of the object to extract. If `NULL` and the
#'   file contains a single object, that object is returned; if multiple objects
#'   exist and `object_name` is `NULL`, a named list of all objects is returned.
#' @param expected_class Optional class name verified via `inherits()`.
#' @return The extracted R object (or named list of objects).
load_rdata_object <- function(file_path, object_name = NULL, expected_class = NULL) {
  if (!file.exists(file_path)) {
    stop("RData file not found: ", file_path, call. = FALSE)
  }

  env <- new.env(parent = emptyenv())
  on.exit(rm(list = ls(envir = env, all.names = TRUE), envir = env), add = TRUE)

  loaded_names <- load(file_path, envir = env)
  if (length(loaded_names) == 0L) {
    stop("No objects found inside RData file: ", file_path, call. = FALSE)
  }

  if (is.null(object_name)) {
    if (length(loaded_names) == 1L) {
      obj <- get(loaded_names[[1L]], envir = env, inherits = FALSE)
    } else {
      obj <- mget(loaded_names, envir = env, inherits = FALSE)
    }
  } else {
    if (!exists(object_name, envir = env, inherits = FALSE)) {
      stop(
        sprintf(
          "Object '%s' not found in %s. Available: %s",
          object_name,
          file_path,
          paste(loaded_names, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    obj <- get(object_name, envir = env, inherits = FALSE)
  }

  if (!is.null(expected_class) && !inherits(obj, expected_class)) {
    stop(
      sprintf(
        "Expected class '%s' from %s, got: %s",
        expected_class,
        file_path,
        paste(class(obj), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  obj
}

#' Source all helper scripts in R/ into a target environment
#'
#' @param r_dir Directory containing `.R` helper scripts.
#' @param envir Environment in which to evaluate the sourced files.
#' @return Invisibly returns character vector of sourced file paths.
load_project_helpers <- function(r_dir = "R", envir = parent.frame()) {
  if (!dir.exists(r_dir)) {
    stop("Helper directory not found: ", r_dir, call. = FALSE)
  }
  r_files <- sort(list.files(r_dir, pattern = "\\.R$", full.names = TRUE))
  for (f in r_files) {
    sys.source(f, envir = envir)
  }
  invisible(r_files)
}
