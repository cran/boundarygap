#' Validate a survey data set before boundary line analysis
#'
#' Checks columns, types, missing values, non-finite and non-positive yields,
#' duplicated records, constant predictors, sample size per zone and implausible
#' yield units.
#'
#' @param data A data frame.
#' @param response Yield column.
#' @param predictors Character vector of explanatory columns.
#' @param id,year,zone Optional identifier, year and zone columns.
#' @param min_n Minimum recommended number of complete records.
#' @return An object of class `bg_validation` (a data frame of issues with
#'   columns `severity`, `check`, `variable`, `n`, `message`).
#' @export
#' @examples
#' d <- bg_simulate(100); bg_validate(d, "yield", c("nitrogen", "irrigations"))
bg_validate <- function(data, response, predictors, id = NULL, year = NULL, zone = NULL, min_n = 60L) {
  iss <- list()
  add <- function(sev, check, var, n, msg) iss[[length(iss) + 1L]] <<-
    data.frame(severity = sev, check = check, variable = var, n = n, message = msg)
  if (!is.data.frame(data)) bg_stop("`data` must be a data frame.")
  need <- c(response, predictors, id, year, zone)
  miss <- setdiff(need, names(data))
  if (length(miss)) {
    add("error", "columns", paste(miss, collapse = ","), length(miss), "Columns not found in data.")
    return(structure(do.call(rbind, iss), class = c("bg_validation", "data.frame")))
  }
  for (v in c(response, predictors)) {
    col <- data[[v]]
    if (!is.numeric(col)) {
      cv <- suppressWarnings(as.numeric(as.character(col)))
      add("warning", "type", v, sum(is.na(cv) & !is.na(col)), "Not numeric; coercion would create NA.")
      col <- cv
    }
    nna <- sum(!is.finite(col))
    if (nna) add(if (nna / nrow(data) > 0.2) "warning" else "info", "missing", v, nna,
                 sprintf("%.1f%% missing or non-finite.", 100 * nna / nrow(data)))
    if (length(unique(col[is.finite(col)])) < 2L) add("error", "constant", v, 0L, "No variation.")
  }
  y <- suppressWarnings(as.numeric(data[[response]]))
  if (any(y <= 0, na.rm = TRUE)) add("warning", "range", response, sum(y <= 0, na.rm = TRUE), "Non-positive yields.")
  if (is.finite(median(y, na.rm = TRUE)) && median(y, na.rm = TRUE) > 100)
    add("info", "units", response, 0L, "Median yield > 100: values may be in kg/ha; the rest of the pipeline is unit-agnostic.")
  if (!is.null(id)) {
    key <- if (!is.null(year)) paste(data[[id]], data[[year]]) else data[[id]]
    if (anyDuplicated(key)) add("warning", "duplicates", id, sum(duplicated(key)), "Duplicated record keys.")
  }
  cc <- sum(complete.cases(data[c(response, predictors)]))
  if (cc < min_n) add("warning", "sample_size", response, cc, sprintf("Only %d complete records (recommended >= %d).", cc, min_n))
  if (!is.null(zone)) {
    tz <- table(data[[zone]])
    small <- names(tz)[tz < 30]
    if (length(small)) add("warning", "zone_size", zone, length(small),
                           paste("Zones with fewer than 30 records:", paste(small, collapse = ", ")))
  }
  if (!length(iss)) add("ok", "all", "-", 0L, "No issues detected.")
  structure(do.call(rbind, iss), class = c("bg_validation", "data.frame"))
}

#' @export
print.bg_validation <- function(x, ...) {
  cat("<bg_validation> ", sum(x$severity == "error"), " error(s), ",
      sum(x$severity == "warning"), " warning(s), ", sum(x$severity == "info"), " note(s)\n", sep = "")
  print.data.frame(as.data.frame(unclass(x)), row.names = FALSE)
  invisible(x)
}
