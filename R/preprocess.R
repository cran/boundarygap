#' Preprocess survey data
#'
#' A logged, reproducible preprocessing step: removes duplicated records,
#' converts yield units, standardises grain yield to a reference moisture
#' content, applies optional predictor transformations and handles missing values.
#'
#' @param data A data frame.
#' @param response Yield column.
#' @param predictors Explanatory columns.
#' @param id,year Optional identifier columns for duplicate detection.
#' @param duplicates `"keep_first"`, `"mean"` or `"keep"`.
#' @param yield_unit_from,yield_unit_to Units among `"kg/ha"`, `"t/ha"`, `"g/m2"`.
#' @param moisture Optional column of grain moisture (percent) at harvest.
#' @param moisture_target Reference moisture (percent), e.g. 14.
#' @param transform Named list of functions applied to predictors, e.g.
#'   `list(density = log)`.
#' @param na_action `"drop"` (complete cases on response + predictors) or `"keep"`.
#' @return A list of class `bg_prep` with `data` and `log`.
#' @export
#' @examples
#' d <- bg_simulate(100); p <- bg_preprocess(d, "yield", "nitrogen", id = "farm_id"); p$log
bg_preprocess <- function(data, response, predictors, id = NULL, year = NULL,
                          duplicates = c("keep_first", "mean", "keep"),
                          yield_unit_from = NULL, yield_unit_to = NULL,
                          moisture = NULL, moisture_target = 14, transform = NULL,
                          na_action = c("drop", "keep")) {
  duplicates <- match.arg(duplicates); na_action <- match.arg(na_action)
  bg_check_cols(data, c(response, predictors, id, year, moisture))
  log <- data.frame(step = character(), detail = character(), n_after = integer())
  lg <- function(s, d) log[nrow(log) + 1L, ] <<- list(s, d, nrow(data))
  lg("input", "records received")
  if (!is.null(id) && duplicates != "keep") {
    key <- if (!is.null(year)) paste(data[[id]], data[[year]]) else as.character(data[[id]])
    nd <- sum(duplicated(key))
    if (nd) {
      if (duplicates == "keep_first") data <- data[!duplicated(key), , drop = FALSE]
      else {
        num <- vapply(data, is.numeric, logical(1))
        agg <- aggregate(data[num], by = list(.key = key), FUN = mean, na.rm = TRUE)
        first <- data[!duplicated(key), , drop = FALSE]
        first[names(agg)[-1]] <- agg[match(key[!duplicated(key)], agg$.key), -1, drop = FALSE]
        data <- first
      }
    }
    lg("duplicates", sprintf("%d duplicated record(s) handled (%s)", nd, duplicates))
  }
  if (!is.null(yield_unit_from) && !is.null(yield_unit_to) && yield_unit_from != yield_unit_to) {
    to_kgha <- c("kg/ha" = 1, "t/ha" = 1000, "g/m2" = 10)
    if (!all(c(yield_unit_from, yield_unit_to) %in% names(to_kgha))) bg_stop("Units must be one of kg/ha, t/ha, g/m2.")
    data[[response]] <- data[[response]] * to_kgha[[yield_unit_from]] / to_kgha[[yield_unit_to]]
    lg("units", paste(yield_unit_from, "->", yield_unit_to))
  }
  if (!is.null(moisture)) {
    data[[response]] <- data[[response]] * (100 - data[[moisture]]) / (100 - moisture_target)
    lg("moisture", sprintf("yield standardised to %g%% moisture", moisture_target))
  }
  for (v in names(transform)) {
    bg_check_cols(data, v)
    data[[v]] <- transform[[v]](data[[v]])
    lg("transform", v)
  }
  if (na_action == "drop") {
    keep <- complete.cases(data[c(response, predictors)])
    data <- data[keep, , drop = FALSE]
    lg("missing", sprintf("%d record(s) dropped", sum(!keep)))
  }
  rownames(data) <- NULL
  structure(list(data = data, log = log), class = "bg_prep")
}

#' @export
print.bg_prep <- function(x, ...) {
  cat("<bg_prep> ", nrow(x$data), " records\n", sep = "")
  print(x$log, row.names = FALSE)
  invisible(x)
}
