#' Prepare NASA POWER Climate Data for Matrix-Variate Models
#'
#' @description
#' Load the climate array distributed with MVCens and optionally standardize
#' each variable across cities and days. No download is required.
#'
#' @param output_dir Directory in which to save the processed RDS file.
#'   Defaults to the current working directory. Existing files with the same
#'   name are overwritten.
#' @param standardize Logical; if `TRUE` (default), return variable-wise
#'   standardized observations in addition to the original array.
#'
#' @details
#' The supplied array contains 612 complete daily matrices for May through
#' September of 2021--2024. Rows are mean temperature at 2 m (degrees Celsius),
#' daily temperature range (degrees Celsius), all-sky surface shortwave
#' downward irradiance (MJ/m²/day), and relative humidity at 2 m (percent).
#' Columns are Araraquara, Porto Ferreira, Jau, and Limeira, Brazil. The third
#' dimension contains dates in chronological order.
#'
#' The original preparation script requested daily NASA POWER agricultural
#' community data, converted the source missing-value code to `NA`, computed
#' temperature range as maximum minus minimum temperature, and retained only
#' days with all 16 entries observed. This function reads the supplied,
#' previously prepared snapshot; it does not re-download or reconstruct it.
#'
#' Standardization pools each variable across all cities and dates, using its
#' sample mean and sample standard deviation. Daily observations can be
#' temporally dependent and should not automatically be treated as independent.
#'
#' @return A list containing `X_raw` (the original 4 x 4 x 612 array),
#'   `X_std` (the standardized array, or `NULL`), `obs_info` (slice indices
#'   and dates), `scaling` (variable means and standard deviations, or `NULL`),
#'   `variables`, and `cities`.
#' @section Saved file:
#' Saves `nasa_power_climate_processed.rds` in `output_dir`. Restore it with
#' `readRDS()`.
#' @seealso [prepare_beijing_mvren()], [mv_fit()]
#' @examples
#' \dontrun{
#' climate <- prepare_climate_data(output_dir = tempdir())
#' dim(climate$X_raw)
#' head(climate$obs_info)
#' climate$scaling
#' }
#' @export
prepare_climate_data <- function(output_dir = getwd(), standardize = TRUE) {
  if (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(trimws(output_dir))) {
    stop("`output_dir` must be a non-empty directory path.", call. = FALSE)
  }
  if (!is.logical(standardize) || length(standardize) != 1L ||
      is.na(standardize)) {
    stop("`standardize` must be TRUE or FALSE.", call. = FALSE)
  }
  source_path <- system.file("extdata", "clima_array.rds", package = "MVCens",
                             mustWork = TRUE)
  X_raw <- readRDS(source_path)
  if (!is.numeric(X_raw) || !identical(dim(X_raw), c(4L, 4L, 612L)) ||
      any(!is.finite(X_raw)) || length(dimnames(X_raw)) != 3L ||
      any(vapply(dimnames(X_raw), is.null, logical(1L)))) {
    stop("The packaged climate array is invalid.", call. = FALSE)
  }
  dates <- as.Date(dimnames(X_raw)[[3L]])
  if (anyNA(dates) || is.unsorted(dates, strictly = TRUE)) {
    stop("The packaged climate dates are invalid or unordered.", call. = FALSE)
  }
  variables <- unname(dimnames(X_raw)[[1L]])
  cities <- dimnames(X_raw)[[2L]]
  X_std <- NULL
  scaling <- NULL
  if (standardize) {
    center <- apply(X_raw, 1L, mean)
    scale <- apply(X_raw, 1L, stats::sd)
    if (any(!is.finite(scale) | scale <= 0)) {
      stop("Variable-specific standard deviations must be finite and positive.", call. = FALSE)
    }
    X_std <- sweep(sweep(X_raw, 1L, center, "-"), 1L, scale, "/")
    scaling <- data.frame(variable = variables, center = unname(center),
                          scale = unname(scale), stringsAsFactors = FALSE)
  }
  result <- list(X_raw = X_raw, X_std = X_std,
                 obs_info = data.frame(index = seq_along(dates), date = dates),
                 scaling = scaling, variables = variables, cities = cities)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) stop("Could not create output directory: ", output_dir)
  out_file <- file.path(output_dir, "nasa_power_climate_processed.rds")
  saveRDS(result, out_file)
  message("NASA POWER climate data saved to: ", normalizePath(out_file))
  result
}
