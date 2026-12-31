#' Base64 encoding of a raw vector (used to embed figures in the HTML report).
#' @noRd
.b64 <- function(raw) {
  tbl <- c(LETTERS, letters, 0:9, "+", "/")
  n <- length(raw); pad <- (3L - n %% 3L) %% 3L
  m <- matrix(c(as.integer(raw), rep(0L, pad)), nrow = 3L)
  v <- m[1, ] * 65536L + m[2, ] * 256L + m[3, ]
  idx <- rbind(bitwAnd(bitwShiftR(v, 18L), 63L), bitwAnd(bitwShiftR(v, 12L), 63L),
               bitwAnd(bitwShiftR(v, 6L), 63L), bitwAnd(v, 63L))
  out <- tbl[idx + 1L]
  if (pad > 0L) out[(length(out) - pad + 1L):length(out)] <- "="
  paste(out, collapse = "")
}

#' Escape HTML special characters.
#' @noRd
.esc <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE)
}

#' Format a vector for display in an HTML table.
#' @noRd
.fmt <- function(v, digits = 3) {
  if (is.logical(v)) return(ifelse(is.na(v), "\u2014", ifelse(v, "yes", "no")))
  if (is.numeric(v)) return(ifelse(is.na(v) | !is.finite(v), "\u2014", formatC(v, digits = digits, format = "fg")))
  ifelse(is.na(v), "\u2014", .esc(v))
}

#' Render a data frame as an HTML table.
#' @noRd
.html_table <- function(df, digits = 3, cls = "") {
  if (is.null(df) || !nrow(df)) return("")
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  head <- paste0("<th>", .esc(gsub("_", " ", names(df))), "</th>", collapse = "")
  rows <- vapply(seq_len(nrow(df)), function(i)
    paste0("<tr>", paste0("<td>", vapply(df, function(col) .fmt(col[i], digits), ""), "</td>", collapse = ""), "</tr>"), "")
  paste0('<div class="tw"><table dir="ltr" class="', cls, '"><thead><tr>', head, "</tr></thead><tbody>",
         paste(rows, collapse = ""), "</tbody></table></div>")
}

#' Render a ggplot as an embedded PNG figure.
#' @noRd
.fig <- function(p, caption = NULL, w = 8, h = 5, dpi = 130) {
  f <- tempfile(fileext = ".png"); on.exit(unlink(f))
  suppressWarnings(suppressMessages(ggplot2::ggsave(f, p, width = w, height = h, dpi = dpi, bg = "white")))
  uri <- paste0("data:image/png;base64,", .b64(readBin(f, "raw", file.size(f))))
  paste0('<figure><img src="', uri, '" alt="', .esc(caption %||% ""), '">',
         if (!is.null(caption)) paste0("<figcaption>", caption, "</figcaption>"), "</figure>")
}

#' Evaluate a report section and return a visible notice instead of failing.
#' @noRd
.safe <- function(expr, tx) {
  tryCatch(expr, error = function(e) paste0('<p class="warn">', tx$unavailable, " (", .esc(conditionMessage(e)), ")</p>"))
}

#' Headings and notes of the report in English or Persian.
#' @noRd
.report_text <- function(lang) {
  en <- list(
    title = "Boundary line analysis report", generated = "Generated",
    s_summary = "Data and settings", s_screen = "Predictor screening",
    s_models = "Chosen boundary functions", s_factor = "Boundary of each variable",
    s_cv = "Model selection", s_ranges = "Optimal ranges", s_lost = "Lost yield area",
    s_gap = "Yield gap", s_ceiling = "Common ceiling and compatibility",
    s_trend = "Season-to-season trend", n_trend = "Boundaries are fitted within each season (and stratum); ceilings differ between seasons, so compositions are percentages of each season's own ceiling. The same fields may appear in several seasons.", s_ref = "Boundary potential versus the reference potential", n_ref = "The reference potential (record yields, literature or an external model run) is not simulated here. The boundary potential is expected to be below it.",
    s_int = "Interactions between variables", n_int = "Diagnostics of the one-variable-at-a-time assumption: boundary shifts between low and high halves of another variable (heuristic pattern labels), correlation and co-limitation. Small strata give low power.",
    s_scen = "Management scenarios", n_scen = "Gain in potential when one variable is moved to its optimum and the others stay as observed; expected yield gains assume each farm keeps its ratio of actual to potential yield. Gains of different variables overlap.", n_pair = "Bootstrap comparison of the boundary maxima (Holm-adjusted p-values; the replicates of different variables are paired).",
    s_sens = "Sensitivity to the ceiling", s_t2 = "Table in the layout of Hajjarpoor et al. (2018)",
    s_methods = "Methods and reproducibility", s_caveats = "Interpretation and limitations",
    unavailable = "This section could not be produced",
    n_gap = "Percentages are of the common ceiling Yp; for every record actual + unexplained + explained = 100%.",
    n_attr = "Shapley shares add up to 100% of the explained gap. Stand-alone gaps overlap and are not additive.",
    n_t2 = "Per-variable gaps describe the production situation; they are not additive (as stated in the original table).",
    n_ceiling = "Each boundary is rescaled by its own maximum; 'compatible' means the common ceiling lies inside that variable's bootstrap 95% interval.",
    n_ranges = "Green: optimal window; grey: bootstrap 95% interval of the window edges.",
    n_lost = "Lost area: yield forfeited relative to the plateau; mean loss: average over actual farms.",
    caveats = c("Boundaries estimated from finite samples lie below the true attainable yield, especially when many variables act at once; the common ceiling is therefore uncertain (see sensitivity).",
                "Boundary line analysis treats variables one at a time and does not model interactions.",
                "Per-variable gaps are not additive; use the Shapley shares for an additive attribution.",
                "Bootstrap intervals are conditional on the chosen model and method.",
                "Results describe the surveyed farms and seasons and should be re-estimated if practices or climate change.",
                "Fit boundaries within homogeneous strata (production system, environment); pooled fits mix attainable yields."),
    methods = "Pipeline: validation and preprocessing, outlier flagging, binning, boundary-point selection, constrained piecewise-linear boundary functions (linear, two- and three-segment), pipeline-level cross-validation with the one-standard-error rule, whole-pipeline bootstrap, Liebig minimum potential with a common ceiling, explained/unexplained gap and Shapley attribution.",
    dir = "ltr", lang = "en")
  fa <- list(
    title = "\u06af\u0632\u0627\u0631\u0634 \u062a\u062d\u0644\u06cc\u0644 \u062e\u0637 \u0645\u0631\u0632\u06cc (Boundary Line Analysis)",
    generated = "\u062a\u0627\u0631\u06cc\u062e \u062a\u0648\u0644\u06cc\u062f",
    s_summary = "\u062f\u0627\u062f\u0647 \u0648 \u062a\u0646\u0638\u06cc\u0645\u0627\u062a",
    s_screen = "\u063a\u0631\u0628\u0627\u0644 \u0645\u062a\u063a\u06cc\u0631\u0647\u0627",
    s_models = "\u062a\u0648\u0627\u0628\u0639 \u0645\u0631\u0632\u06cc \u0627\u0646\u062a\u062e\u0627\u0628\u200c\u0634\u062f\u0647",
    s_factor = "\u0645\u0631\u0632 \u0647\u0631 \u0645\u062a\u063a\u06cc\u0631",
    s_cv = "\u0627\u0646\u062a\u062e\u0627\u0628 \u0645\u062f\u0644",
    s_ranges = "\u0628\u0627\u0632\u0647\u200c\u0647\u0627\u06cc \u0628\u0647\u06cc\u0646\u0647",
    s_lost = "\u0633\u0637\u062d \u0639\u0645\u0644\u06a9\u0631\u062f \u0627\u0632 \u062f\u0633\u062a\u200c\u0631\u0641\u062a\u0647",
    s_gap = "\u062e\u0644\u0627 \u0639\u0645\u0644\u06a9\u0631\u062f",
    s_ceiling = "\u0633\u0642\u0641 \u0645\u0634\u062a\u0631\u06a9 \u0648 \u0633\u0627\u0632\u06af\u0627\u0631\u06cc",
    s_trend = "\u0631\u0648\u0646\u062f \u0628\u06cc\u0646 \u0641\u0635\u0644\u200c\u0647\u0627", n_trend = "\u0645\u0631\u0632\u0647\u0627 \u062f\u0631 \u0647\u0631 \u0641\u0635\u0644 (\u0648 \u0647\u0631 \u0637\u0628\u0642\u0647) \u062c\u062f\u0627\u06af\u0627\u0646\u0647 \u0628\u0631\u0627\u0632\u0634 \u0645\u06cc\u200c\u0634\u0648\u0646\u062f \u0648 \u0633\u0642\u0641\u200c\u0647\u0627 \u0628\u06cc\u0646 \u0641\u0635\u0644\u200c\u0647\u0627 \u0645\u062a\u0641\u0627\u0648\u062a \u0627\u0633\u062a\u061b \u0628\u0646\u0627\u0628\u0631\u0627\u06cc\u0646 \u062a\u0631\u06a9\u06cc\u0628 \u062e\u0644\u0627 \u0646\u0633\u0628\u062a \u0628\u0647 \u0633\u0642\u0641 \u0647\u0645\u0627\u0646 \u0641\u0635\u0644 \u0628\u06cc\u0627\u0646 \u0634\u062f\u0647 \u0627\u0633\u062a. \u0645\u0645\u06a9\u0646 \u0627\u0633\u062a \u06cc\u06a9 \u0645\u0632\u0631\u0639\u0647 \u062f\u0631 \u0686\u0646\u062f \u0641\u0635\u0644 \u062a\u06a9\u0631\u0627\u0631 \u0634\u062f\u0647 \u0628\u0627\u0634\u062f.", s_ref = "\u067e\u062a\u0627\u0646\u0633\u06cc\u0644 \u0645\u0631\u0632\u06cc \u062f\u0631 \u0628\u0631\u0627\u0628\u0631 \u067e\u062a\u0627\u0646\u0633\u06cc\u0644 \u0645\u0631\u062c\u0639", n_ref = "\u067e\u062a\u0627\u0646\u0633\u06cc\u0644 \u0645\u0631\u062c\u0639 (\u0639\u0645\u0644\u06a9\u0631\u062f \u0631\u06a9\u0648\u0631\u062f\u060c \u0645\u0646\u0627\u0628\u0639 \u06cc\u0627 \u0627\u062c\u0631\u0627\u06cc \u0645\u062f\u0644 \u0628\u06cc\u0631\u0648\u0646\u06cc) \u062f\u0631 \u0627\u06cc\u0646 \u0628\u0633\u062a\u0647 \u0634\u0628\u06cc\u0647\u200c\u0633\u0627\u0632\u06cc \u0646\u0645\u06cc\u200c\u0634\u0648\u062f. \u0627\u0646\u062a\u0638\u0627\u0631 \u0645\u06cc\u200c\u0631\u0648\u062f \u067e\u062a\u0627\u0646\u0633\u06cc\u0644 \u0645\u0631\u0632\u06cc \u067e\u0627\u06cc\u06cc\u0646\u200c\u062a\u0631 \u0627\u0632 \u0622\u0646 \u0628\u0627\u0634\u062f.",
    s_int = "\u0627\u0646\u062f\u0631\u06a9\u0646\u0634 \u0645\u062a\u063a\u06cc\u0631\u0647\u0627", n_int = "\u0628\u0631\u0631\u0633\u06cc \u0641\u0631\u0636 \u00ab\u06cc\u06a9 \u0645\u062a\u063a\u06cc\u0631 \u062f\u0631 \u0647\u0631 \u0632\u0645\u0627\u0646\u00bb: \u062c\u0627\u0628\u0647\u200c\u062c\u0627\u06cc\u06cc \u0645\u0631\u0632 \u0628\u06cc\u0646 \u0646\u06cc\u0645\u0647 \u067e\u0627\u06cc\u06cc\u0646 \u0648 \u0628\u0627\u0644\u0627\u06cc \u0645\u062a\u063a\u06cc\u0631 \u062f\u06cc\u06af\u0631 (\u0628\u0631\u0686\u0633\u0628\u200c\u0647\u0627\u06cc \u0627\u0644\u06af\u0648 \u062a\u0642\u0631\u06cc\u0628\u06cc\u200c\u0627\u0646\u062f)\u060c \u0647\u0645\u0628\u0633\u062a\u06af\u06cc \u0648 \u0647\u0645\u200c\u0645\u062d\u062f\u0648\u062f\u06cc\u062a\u06cc. \u062f\u0631 \u0637\u0628\u0642\u0647\u200c\u0647\u0627\u06cc \u06a9\u0648\u0686\u06a9 \u062a\u0648\u0627\u0646 \u0622\u0632\u0645\u0648\u0646 \u06a9\u0645 \u0627\u0633\u062a.",
    s_scen = "\u0633\u0646\u0627\u0631\u06cc\u0648\u0647\u0627\u06cc \u0645\u062f\u06cc\u0631\u06cc\u062a\u06cc", n_scen = "\u0633\u0648\u062f \u0628\u0627\u0644\u0642\u0648\u0647 \u0647\u0646\u06af\u0627\u0645\u06cc \u06a9\u0647 \u06cc\u06a9 \u0645\u062a\u063a\u06cc\u0631 \u0628\u0647 \u0645\u0642\u062f\u0627\u0631 \u0628\u0647\u06cc\u0646\u0647 \u0628\u0631\u0633\u062f \u0648 \u0628\u0642\u06cc\u0647 \u062b\u0627\u0628\u062a \u0628\u0645\u0627\u0646\u0646\u062f\u061b \u0633\u0648\u062f \u0645\u0648\u0631\u062f \u0627\u0646\u062a\u0638\u0627\u0631 \u0639\u0645\u0644\u06a9\u0631\u062f \u0628\u0627 \u0641\u0631\u0636 \u062b\u0627\u0628\u062a\u200c\u0645\u0627\u0646\u062f\u0646 \u0646\u0633\u0628\u062a \u0639\u0645\u0644\u06a9\u0631\u062f \u0648\u0627\u0642\u0639\u06cc \u0628\u0647 \u067e\u062a\u0627\u0646\u0633\u06cc\u0644 \u062f\u0631 \u0647\u0631 \u0645\u0632\u0631\u0639\u0647 \u0627\u0633\u062a. \u0633\u0648\u062f \u0645\u062a\u063a\u06cc\u0631\u0647\u0627\u06cc \u0645\u062e\u062a\u0644\u0641 \u0647\u0645\u067e\u0648\u0634\u0627\u0646 \u0627\u0633\u062a.", n_pair = "\u0645\u0642\u0627\u06cc\u0633\u0647 \u0628\u0648\u062a\u200c\u0627\u0633\u062a\u0631\u067e \u0628\u06cc\u0634\u06cc\u0646\u0647 \u0645\u0631\u0632\u0647\u0627 (\u0645\u0642\u062f\u0627\u0631 p \u0628\u0627 \u062a\u0639\u062f\u06cc\u0644 \u0647\u0648\u0644\u0645\u061b \u062a\u06a9\u0631\u0627\u0631\u0647\u0627\u06cc \u0645\u062a\u063a\u06cc\u0631\u0647\u0627\u06cc \u0645\u062e\u062a\u0644\u0641 \u062c\u0641\u062a\u200c\u0634\u062f\u0647\u200c\u0627\u0646\u062f).",
    s_sens = "\u062d\u0633\u0627\u0633\u06cc\u062a \u0628\u0647 \u0633\u0642\u0641",
    s_t2 = "\u062c\u062f\u0648\u0644 \u0647\u0645\u200c\u0642\u0627\u0644\u0628 \u0645\u0642\u0627\u0644\u0647 Hajjarpoor \u0648 \u0647\u0645\u06a9\u0627\u0631\u0627\u0646 (\u06f2\u06f0\u06f1\u06f8)",
    s_methods = "\u0631\u0648\u0634\u200c\u0634\u0646\u0627\u0633\u06cc \u0648 \u062a\u06a9\u0631\u0627\u0631\u067e\u0630\u06cc\u0631\u06cc",
    s_caveats = "\u062a\u0641\u0633\u06cc\u0631 \u0648 \u0645\u062d\u062f\u0648\u062f\u06cc\u062a\u200c\u0647\u0627",
    unavailable = "\u0627\u06cc\u0646 \u0628\u062e\u0634 \u0642\u0627\u0628\u0644 \u062a\u0648\u0644\u06cc\u062f \u0646\u0628\u0648\u062f",
    n_gap = "\u062f\u0631\u0635\u062f\u0647\u0627 \u0646\u0633\u0628\u062a \u0628\u0647 \u0633\u0642\u0641 \u0645\u0634\u062a\u0631\u06a9 Yp \u0647\u0633\u062a\u0646\u062f \u0648 \u0628\u0631\u0627\u06cc \u0647\u0631 \u0631\u06a9\u0648\u0631\u062f: \u0639\u0645\u0644\u06a9\u0631\u062f \u0648\u0627\u0642\u0639\u06cc + \u062e\u0644\u0627\u06cc \u062a\u0648\u0636\u06cc\u062d\u200c\u062f\u0627\u062f\u0647\u200c\u0646\u0634\u062f\u0647 + \u062e\u0644\u0627\u06cc \u062a\u0648\u0636\u06cc\u062d\u200c\u062f\u0627\u062f\u0647\u200c\u0634\u062f\u0647 = \u06f1\u06f0\u06f0\u066a.",
    n_attr = "\u0633\u0647\u0645 \u0634\u0627\u067e\u0644\u06cc \u0639\u0648\u0627\u0645\u0644 \u062c\u0645\u0639\u200c\u067e\u0630\u06cc\u0631 \u0627\u0633\u062a \u0648 \u062f\u0642\u06cc\u0642\u0627\u064b \u06f1\u06f0\u06f0\u066a \u062e\u0644\u0627\u06cc \u062a\u0648\u0636\u06cc\u062d\u200c\u062f\u0627\u062f\u0647\u200c\u0634\u062f\u0647 \u0645\u06cc\u200c\u0634\u0648\u062f. \u062e\u0644\u0627\u0647\u0627\u06cc \u062a\u06a9\u06cc \u0647\u0645\u067e\u0648\u0634\u0627\u0646 \u0647\u0633\u062a\u0646\u062f \u0648 \u062c\u0645\u0639\u200c\u067e\u0630\u06cc\u0631 \u0646\u06cc\u0633\u062a\u0646\u062f.",
    n_t2 = "\u062e\u0644\u0627\u0647\u0627\u06cc \u0647\u0631 \u0645\u062a\u063a\u06cc\u0631 \u0648\u0636\u0639\u06cc\u062a \u06a9\u0644 \u0645\u0648\u0642\u0639\u06cc\u062a \u062a\u0648\u0644\u06cc\u062f \u0631\u0627 \u0646\u0634\u0627\u0646 \u0645\u06cc\u200c\u062f\u0647\u0646\u062f \u0648 \u062c\u0645\u0639\u200c\u067e\u0630\u06cc\u0631 \u0646\u06cc\u0633\u062a\u0646\u062f.",
    n_ceiling = "\u0647\u0631 \u0645\u0631\u0632 \u0628\u0627 \u0628\u06cc\u0634\u06cc\u0646\u0647 \u062e\u0648\u062f\u0634 \u0645\u0642\u06cc\u0627\u0633 \u0645\u06cc\u200c\u0634\u0648\u062f. \u00ab\u0633\u0627\u0632\u06af\u0627\u0631\u00bb \u06cc\u0639\u0646\u06cc \u0633\u0642\u0641 \u0645\u0634\u062a\u0631\u06a9 \u062f\u0631 \u0628\u0627\u0632\u0647 \u06f9\u06f5\u066a \u0628\u0648\u062a\u200c\u0627\u0633\u062a\u0631\u067e \u0622\u0646 \u0645\u062a\u063a\u06cc\u0631 \u0627\u0633\u062a.",
    n_ranges = "\u0633\u0628\u0632: \u067e\u0646\u062c\u0631\u0647 \u0628\u0647\u06cc\u0646\u0647\u061b \u062e\u0627\u06a9\u0633\u062a\u0631\u06cc: \u0628\u0627\u0632\u0647 \u06f9\u06f5\u066a \u0628\u0648\u062a\u200c\u0627\u0633\u062a\u0631\u067e \u0644\u0628\u0647\u200c\u0647\u0627\u06cc \u067e\u0646\u062c\u0631\u0647.",
    n_lost = "\u0633\u0637\u062d \u0627\u0632 \u062f\u0633\u062a\u200c\u0631\u0641\u062a\u0647: \u0639\u0645\u0644\u06a9\u0631\u062f \u0627\u0632 \u062f\u0633\u062a\u200c\u0631\u0641\u062a\u0647 \u0646\u0633\u0628\u062a \u0628\u0647 \u067e\u0644\u0627\u062a\u0648\u061b \u0627\u0641\u062a \u0645\u06cc\u0627\u0646\u06af\u06cc\u0646: \u0645\u06cc\u0627\u0646\u06af\u06cc\u0646 \u0631\u0648\u06cc \u0645\u0632\u0627\u0631\u0639 \u0648\u0627\u0642\u0639\u06cc.",
    caveats = c("\u0645\u0631\u0632\u0647\u0627\u06cc \u0628\u0631\u0622\u0648\u0631\u062f\u0634\u062f\u0647 \u0627\u0632 \u0646\u0645\u0648\u0646\u0647 \u0645\u062d\u062f\u0648\u062f\u060c \u067e\u0627\u06cc\u06cc\u0646\u200c\u062a\u0631 \u0627\u0632 \u0639\u0645\u0644\u06a9\u0631\u062f \u0642\u0627\u0628\u0644\u200c\u062f\u0633\u062a\u06cc\u0627\u0628\u06cc \u0648\u0627\u0642\u0639\u06cc \u0647\u0633\u062a\u0646\u062f\u060c \u0628\u0647\u200c\u0648\u06cc\u0698\u0647 \u0648\u0642\u062a\u06cc \u0686\u0646\u062f \u0645\u062a\u063a\u06cc\u0631 \u0647\u0645\u200c\u0632\u0645\u0627\u0646 \u0627\u062b\u0631 \u062f\u0627\u0631\u0646\u062f\u061b \u0644\u0630\u0627 \u0633\u0642\u0641 \u0645\u0634\u062a\u0631\u06a9 \u0646\u0627\u0645\u0637\u0645\u0626\u0646 \u0627\u0633\u062a (\u0628\u062e\u0634 \u062d\u0633\u0627\u0633\u06cc\u062a \u0631\u0627 \u0628\u0628\u06cc\u0646\u06cc\u062f).",
                "\u062a\u062d\u0644\u06cc\u0644 \u062e\u0637 \u0645\u0631\u0632\u06cc \u0645\u062a\u063a\u06cc\u0631\u0647\u0627 \u0631\u0627 \u062c\u062f\u0627\u06af\u0627\u0646\u0647 \u0628\u0631\u0631\u0633\u06cc \u0645\u06cc\u200c\u06a9\u0646\u062f \u0648 \u0627\u0628\u0631\u0647\u0645\u06a9\u0646\u0634 \u0631\u0627 \u0645\u062f\u0644 \u0646\u0645\u06cc\u200c\u06a9\u0646\u062f.",
                "\u062e\u0644\u0627\u0647\u0627\u06cc \u062a\u06a9\u06cc \u062c\u0645\u0639\u200c\u067e\u0630\u06cc\u0631 \u0646\u06cc\u0633\u062a\u0646\u062f\u061b \u0628\u0631\u0627\u06cc \u0633\u0647\u0645\u200c\u0628\u0646\u062f\u06cc \u062c\u0645\u0639\u200c\u067e\u0630\u06cc\u0631 \u0627\u0632 \u0633\u0647\u0645 \u0634\u0627\u067e\u0644\u06cc \u0627\u0633\u062a\u0641\u0627\u062f\u0647 \u0634\u0648\u062f.",
                "\u0628\u0627\u0632\u0647\u200c\u0647\u0627\u06cc \u0628\u0648\u062a\u200c\u0627\u0633\u062a\u0631\u067e \u0634\u0631\u0637\u06cc \u0628\u0631 \u0645\u062f\u0644 \u0648 \u0631\u0648\u0634 \u0627\u0646\u062a\u062e\u0627\u0628\u200c\u0634\u062f\u0647 \u0647\u0633\u062a\u0646\u062f.",
                "\u0646\u062a\u0627\u06cc\u062c \u0645\u0631\u0628\u0648\u0637 \u0628\u0647 \u0645\u0632\u0627\u0631\u0639 \u0648 \u0641\u0635\u0644\u200c\u0647\u0627\u06cc \u0628\u0631\u0631\u0633\u06cc\u200c\u0634\u062f\u0647 \u0627\u0633\u062a.",
                "\u0645\u0631\u0632\u0647\u0627 \u0628\u0627\u06cc\u062f \u062f\u0631 \u0637\u0628\u0642\u0627\u062a \u0647\u0645\u06af\u0646 (\u0633\u06cc\u0633\u062a\u0645 \u062a\u0648\u0644\u06cc\u062f\u060c \u0645\u062d\u06cc\u0637) \u0628\u0631\u0627\u0632\u0634 \u0634\u0648\u0646\u062f."),
    methods = "\u0645\u0631\u0627\u062d\u0644: \u0627\u0639\u062a\u0628\u0627\u0631\u0633\u0646\u062c\u06cc \u0648 \u067e\u06cc\u0634\u200c\u067e\u0631\u062f\u0627\u0632\u0634\u060c \u067e\u0631\u0686\u0645\u200c\u06af\u0630\u0627\u0631\u06cc \u067e\u0631\u062a\u200c\u0647\u0627\u060c \u0637\u0628\u0642\u0647\u200c\u0628\u0646\u062f\u06cc\u060c \u0627\u0646\u062a\u062e\u0627\u0628 \u0646\u0642\u0627\u0637 \u0645\u0631\u0632\u06cc\u060c \u062a\u0648\u0627\u0628\u0639 \u0645\u0631\u0632\u06cc \u062e\u0637\u06cc \u062a\u06a9\u0647\u200c\u0627\u06cc \u0628\u0627 \u0642\u06cc\u062f \u0634\u06a9\u0644\u060c \u0627\u0639\u062a\u0628\u0627\u0631\u0633\u0646\u062c\u06cc \u0645\u062a\u0642\u0627\u0637\u0639 \u06a9\u0644 \u062e\u0637 \u0644\u0648\u0644\u0647 \u0648 \u0642\u0627\u0639\u062f\u0647 \u06cc\u06a9\u200c\u062e\u0637\u0627\u06cc\u200c\u0645\u0639\u06cc\u0627\u0631\u060c \u0628\u0648\u062a\u200c\u0627\u0633\u062a\u0631\u067e \u06a9\u0644 \u062e\u0637 \u0644\u0648\u0644\u0647\u060c \u067e\u062a\u0627\u0646\u0633\u06cc\u0644 \u0644\u06cc\u0628\u06cc\u06af \u0628\u0627 \u0633\u0642\u0641 \u0645\u0634\u062a\u0631\u06a9\u060c \u062e\u0644\u0627\u06cc \u062a\u0648\u0636\u06cc\u062d\u200c\u062f\u0627\u062f\u0647\u200c\u0634\u062f\u0647/\u0646\u0634\u062f\u0647 \u0648 \u0633\u0647\u0645\u200c\u0628\u0646\u062f\u06cc \u0634\u0627\u067e\u0644\u06cc.",
    dir = "rtl", lang = "fa")
  if (lang == "fa") fa else en
}

#' Self-contained HTML report
#'
#' Builds a single HTML file (figures embedded, no external dependencies) with
#' data and settings, screening, chosen boundaries, per-variable figures,
#' model selection, optimal ranges, lost yield area, yield gap, common-ceiling
#' diagnostics, sensitivity, the paper-style table, methods and limitations.
#' Headings and notes are available in English or Persian (right-to-left).
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param file Output path.
#' @param title Optional title.
#' @param lang `"en"` or `"fa"`.
#' @param ceiling Ceiling type for the gap sections, see [bg_ceiling()].
#' @param reference Optional reference potential (number or range) for the comparison section, see [bg_compare_potential()].
#' @param dpi Figure resolution.
#' @param max_factor_plots Maximum number of per-variable figures.
#' @return The file path, invisibly.
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(300); a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"),
#'   screening = FALSE, cv = list(k = 3, repeats = 1), boot = list(B = 20))
#' bg_report(a, file = tempfile(fileext = ".html"))
#' }
bg_report <- function(object, file = "boundarygap_report.html", title = NULL, lang = c("en", "fa"),
                      ceiling = "mean", reference = NULL, dpi = 130, max_factor_plots = 12L) {
  lang <- match.arg(lang); tx <- .report_text(lang)
  is_set <- inherits(object, "bg_analysis_set")
  analyses <- if (is_set) object$analyses else list(all = object)
  a1 <- analyses[[1L]]
  nsec <- 0L
  sec <- function(h, ...) {
    nsec <<- nsec + 1L
    fa_digits <- c("\u06f0", "\u06f1", "\u06f2", "\u06f3", "\u06f4", "\u06f5", "\u06f6", "\u06f7", "\u06f8", "\u06f9")
    num <- if (lang == "fa") paste0(fa_digits[as.integer(strsplit(as.character(nsec), "")[[1]]) + 1L], collapse = "") else as.character(nsec)
    paste0("<section><h2>", num, ". ", h, "</h2>", paste0(..., collapse = ""), "</section>")
  }
  note <- function(s) paste0('<p class="note">', s, "</p>")
  grp <- function(g) if (is_set) paste0("<h3>", .esc(g), "</h3>") else ""
  body <- character()

  # Section: data and settings.
  sm <- do.call(rbind, lapply(names(analyses), function(g) {
    a <- analyses[[g]]
    data.frame(stratum = if (is_set) g else "all", records = nrow(a$data), response = a$response,
               analysed = paste(a$predictors, collapse = ", "), methods = paste(a$methods, collapse = ", "),
               eval_tau = a$eval_tau, cv = sprintf("%d-fold x %d", a$settings$cv$k, a$settings$cv$repeats),
               bootstrap = a$settings$boot$B, seed = a$seed, stringsAsFactors = FALSE)
  }))
  body <- c(body, sec(tx$s_summary, .html_table(sm)))
  # Section: predictor screening.
  body <- c(body, sec(tx$s_screen, .safe(paste0(vapply(names(analyses), function(g) {
    a <- analyses[[g]]; if (is.null(a$screen)) return("")
    paste0(grp(g), .html_table(as.data.frame(unclass(a$screen))), .fig(plot_screen(a), NULL, 7, 3.6, dpi))
  }, ""), collapse = ""), tx)))
  # Section: chosen boundary functions.
  body <- c(body, sec(tx$s_models, .safe(paste0(vapply(names(analyses), function(g)
    paste0(grp(g), .html_table(bg_coef(analyses[[g]]))), ""), collapse = ""), tx)))
  # Section: boundary of each variable.
  figs <- character(); count <- 0L
  for (g in names(analyses)) for (v in names(analyses[[g]]$factors)) {
    count <- count + 1L; if (count > max_factor_plots) break
    figs <- c(figs, .safe(.fig(plot_factor(analyses[[g]], v), if (is_set) paste0(g, " - ", v) else v, 8, 5, dpi), tx))
  }
  body <- c(body, sec(tx$s_factor, figs))
  # Section: model selection.
  body <- c(body, sec(tx$s_cv, .safe(paste0(vapply(names(analyses), function(g)
    paste0(grp(g), .fig(plot_cv(analyses[[g]]), NULL, 8, 3.8, dpi),
           .html_table(bg_compare(analyses[[g]])[, c("predictor", "method", "model", "cv_score", "cv_se", "cv_coverage", "k", "chosen")])), ""),
    collapse = ""), tx)))
  # Section: optimal ranges.
  body <- c(body, sec(tx$s_ranges, .safe({
    r <- bg_optimal_ranges(object)
    paste0(note(tx$n_ranges), .html_table(r$table[, setdiff(names(r$table), c("lower_finite", "upper_finite"))]),
           .fig(plot_ranges(r), NULL, 11, if (is_set) 6.5 else 4.5, dpi))
  }, tx)))
  # Section: lost yield area.
  body <- c(body, sec(tx$s_lost, .safe({
    l <- bg_lost_area(object)
    paste0(note(tx$n_lost), .html_table(l$table), .fig(plot_lost_area(l), NULL, 11, if (is_set) 6.5 else 4.5, dpi),
           .fig(plot_lost_area(l, "rank"), NULL, 9, 4.5, dpi))
  }, tx)))
  # Section: yield gap and ceiling diagnostics.
  g <- tryCatch(bg_gap(object, ceiling = ceiling), error = function(e) NULL)
  if (is.null(g)) {
    body <- c(body, sec(tx$s_gap, paste0('<p class="warn">', tx$unavailable, "</p>")))
  } else {
    body <- c(body, sec(tx$s_gap, .safe(paste0(note(tx$n_gap), .html_table(g$summary),
      .fig(plot_gap(g), NULL, 9, 4.8, dpi), note(tx$n_attr), .html_table(g$attribution),
      .fig(plot_attribution(g), NULL, 9, 4.2, dpi),
      .fig(plot_attribution(g, "standalone"), NULL, 9, 4.2, dpi)), tx)))
    body <- c(body, sec(tx$s_ceiling, .safe(paste0(note(tx$n_ceiling),
      if (is_set) paste0(vapply(names(g$ceiling), function(k) paste0(grp(k), .html_table(g$ceiling[[k]]$table)), ""), collapse = "")
      else .html_table(g$ceiling$table), .fig(plot_ceiling(g), NULL, 9, 4.5, dpi),
      .safe({ pt <- bg_pairwise_ceiling_test(object); paste0(note(tx$n_pair), .html_table(as.data.frame(unclass(pt))),
                                                           .fig(plot_pairwise(pt), NULL, 9, 4.5, dpi)) }, tx)), tx)))
    body <- c(body, sec(tx$s_sens, .safe(.html_table(bg_gap_sensitivity(object)), tx)))
    if (inherits(object, "bg_analysis_year"))
      body <- c(body, sec(tx$s_trend, .safe({
        tr <- bg_gap_trend(object, ceiling = ceiling)
        paste0(note(tx$n_trend), .html_table(tr$summary[, intersect(c("group", "year", "n", "Yp", "Yp_lo", "Yp_hi", "actual", "actual_pct", "explained_pct", "unexplained_pct"), names(tr$summary))]),
               .fig(plot_gap_trend(tr), NULL, 9, 4.5, dpi), .fig(plot_gap_trend(tr, "ceiling"), NULL, 9, 4.5, dpi),
               .fig(plot_gap_trend(tr, "attribution"), NULL, 9, 4.5, dpi), .html_table(tr$changes))
      }, tx)))
    if (!is.null(reference))
      body <- c(body, sec(tx$s_ref, .safe({
        pc <- bg_compare_potential(object, reference, ceiling = ceiling)
        paste0(note(tx$n_ref), .html_table(as.data.frame(unclass(pc))), .fig(plot_potential_ladder(pc), NULL, 10, 4.5, dpi))
      }, tx)))
    body <- c(body, sec(tx$s_int, .safe({
      ia <- bg_interactions(object, B = 60)
      paste0(note(tx$n_int), .html_table(ia$shift[, setdiff(names(ia$shift), "p")]), .fig(plot_interactions(ia), NULL, 8, 4.5, dpi),
             .html_table(ia$colimit), .fig(plot_interactions(ia, "colimit"), NULL, 8, 4.5, dpi),
             .fig(plot_interactions(ia, "cor"), NULL, 8, 4.5, dpi))
    }, tx)))
    body <- c(body, sec(tx$s_scen, .safe({
      sc <- bg_scenario(object, ceiling = ceiling)
      paste0(note(tx$n_scen), .html_table(sc$summary), .fig(plot_scenario(sc), NULL, 10, 4.5, dpi),
             .fig(plot_scenario(sc, "priority"), NULL, 9, 3.6, dpi), .fig(plot_scenario(sc, "distribution"), NULL, 10, 4.5, dpi))
    }, tx)))
  }
  body <- c(body, sec(tx$s_t2, .safe(paste0(note(tx$n_t2), .html_table(bg_table2(object))), tx)))
  # Section: methods and reproducibility.
  pv <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "?")
  meth <- paste0("<p>", tx$methods, "</p>", .html_table(data.frame(
    item = c("boundarygap", "R", "ggplot2", "quantreg", "bins", "min points per bin", "cross-validation", "bootstrap replicates", "bootstrap clusters", "seed"),
    value = c(pv("boundarygap"), R.version.string, pv("ggplot2"), pv("quantreg"), a1$settings$n_bins,
              a1$settings$min_points, sprintf("%d x %d", a1$settings$cv$k, a1$settings$cv$repeats),
              a1$settings$boot$B, a1$settings$cluster %||% "none (records)", a1$seed), stringsAsFactors = FALSE)))
  body <- c(body, sec(tx$s_methods, meth))
  body <- c(body, sec(tx$s_caveats, "<ul>", paste0("<li>", tx$caveats, "</li>", collapse = ""), "</ul>"))
  css <- paste0("body{font-family:", if (lang == "fa") "Vazirmatn,Tahoma,'Noto Sans Arabic','Segoe UI',Arial,sans-serif" else "-apple-system,'Segoe UI',Helvetica,Arial,sans-serif",
    ";color:#1F2933;max-width:1040px;margin:2rem auto;padding:0 1.2rem;line-height:1.55}h1{font-size:1.9rem;margin-bottom:.2rem}",
    "h2{border-bottom:2px solid #E9EEF3;padding-bottom:.3rem;margin-top:2.4rem;color:#0072B2}h3{color:#6B7785}",
    ".sub{color:#6B7785;margin-top:0}figure{margin:1rem 0}img{max-width:100%;height:auto;border:1px solid #EEF1F4;border-radius:6px}",
    "figcaption{color:#6B7785;font-size:.85rem}.tw{overflow-x:auto;margin:.8rem 0}table{border-collapse:collapse;font-size:.82rem;direction:ltr}",
    "th{background:#F3F6F9;text-align:left;padding:.35rem .6rem;border-bottom:2px solid #D5DBE2;white-space:nowrap}",
    "td{padding:.3rem .6rem;border-bottom:1px solid #EEF1F4;text-align:left;white-space:nowrap}tr:hover td{background:#FAFBFC}",
    ".note{background:#F3F9F6;border-left:4px solid #009E73;padding:.5rem .8rem;color:#1F2933;font-size:.9rem}",
    ".warn{background:#FFF6E5;border-left:4px solid #E69F00;padding:.5rem .8rem}")
  html <- paste0('<!DOCTYPE html><html lang="', tx$lang, '" dir="', tx$dir, '"><head><meta charset="utf-8"><title>',
                 .esc(title %||% tx$title), "</title><style>", css, "</style></head><body><h1>", .esc(title %||% tx$title),
                 '</h1><p class="sub">', tx$generated, ": ", format(Sys.Date()), " | boundarygap ", pv("boundarygap"),
                 "</p>", paste(body, collapse = "\n"), "</body></html>")
  con <- file(file, "wb"); on.exit(close(con), add = TRUE)
  writeBin(charToRaw(enc2utf8(html)), con)
  invisible(normalizePath(file))
}
