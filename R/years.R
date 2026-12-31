#' Stack survey files from several seasons
#'
#' Row-binds data frames that share most columns and adds a season column.
#' Only columns present in every file are kept (season-specific column names,
#' such as dates "days from 20 February 2022", are dropped with a message).
#'
#' @param ... Named data frames (names become the season labels).
#' @param year Name of the season column to create.
#' @return A data frame.
#' @export
#' @examples
#' a <- bg_simulate(100, seed = 1); b <- bg_simulate(100, seed = 2)
#' d <- bg_stack_years(`2021` = a, `2022` = b); table(d$year)
bg_stack_years <- function(..., year = "year") {
  dfs <- list(...)
  if (is.null(names(dfs)) || any(names(dfs) == "")) bg_stop("Give every data frame a name (the season label).")
  common <- Reduce(intersect, lapply(dfs, names))
  dropped <- setdiff(unique(unlist(lapply(dfs, names))), common)
  if (length(dropped)) message("Dropped columns not present in every file: ", paste(dropped, collapse = ", "))
  out <- do.call(rbind, lapply(names(dfs), function(n) { d <- dfs[[n]][common]; d[[year]] <- n; d }))
  rownames(out) <- NULL
  out
}

#' Run the analysis separately for every season (and optional stratum)
#'
#' Seasons differ in weather, so boundaries are fitted within each season (and
#' within each stratum such as production system) rather than on pooled data.
#' This also avoids using the same field twice in one fit when fields are
#' surveyed in several seasons.
#'
#' @param data A data frame (see [bg_stack_years()]).
#' @param year Season column.
#' @param strata Optional second stratum column (for example crop type).
#' @param ... Arguments passed to [bg_analysis()] (`response`, `predictors`, ...).
#' @param min_n Minimum number of records per season-stratum.
#' @return An object of class `bg_analysis_year` (also a `bg_analysis_set`, so
#'   [bg_gap()], [bg_report()] and the other functions work on it).
#' @export
bg_by_year <- function(data, year, strata = NULL, ..., min_n = 40L) {
  bg_check_cols(data, c(year, strata))
  key <- if (is.null(strata)) as.character(data[[year]]) else paste(data[[year]], data[[strata]], sep = " | ")
  data$.stratum <- key
  res <- bg_analysis_by(data, ".stratum", ..., min_n = min_n)
  nm <- names(res$analyses)
  res$info <- data.frame(stratum = nm, year = sub(" \\| .*$", "", nm),
                         group = if (is.null(strata)) "all" else sub("^.* \\| ", "", nm), stringsAsFactors = FALSE)
  res$by <- year
  class(res) <- c("bg_analysis_year", class(res))
  res
}

#' Yield-gap trend across seasons
#'
#' Computes [bg_gap()] for every season-stratum and arranges the results by
#' season: ceiling, composition (actual, unexplained, explained gap as % of the
#' ceiling) with bootstrap intervals, Shapley attribution, boundary parameters
#' and season-to-season changes with a simple interval-overlap flag.
#'
#' @param object A `bg_analysis_year`.
#' @param ceiling Ceiling type, see [bg_ceiling()].
#' @return An object of class `bg_trend`.
#' @export
bg_gap_trend <- function(object, ceiling = "mean") {
  if (!inherits(object, "bg_analysis_year")) bg_stop("`object` must come from bg_by_year().")
  g <- bg_gap(object, ceiling = ceiling)
  info <- object$info
  s <- merge(info, g$summary, by.x = "stratum", by.y = "group")
  if (!is.null(g$uncertainty)) s <- merge(s, g$uncertainty, by.x = "stratum", by.y = "group", all.x = TRUE)
  s <- s[order(s$group, s$year), ]
  at <- merge(info, g$attribution, by.x = "stratum", by.y = "group")
  cf <- do.call(rbind, lapply(names(object$analyses), function(k) cbind(stratum = k, bg_coef(object$analyses[[k]]))))
  cf <- merge(info, cf, by = "stratum")
  ch <- do.call(rbind, lapply(split(s, s$group), function(d) {
    d <- d[order(d$year), ]; if (nrow(d) < 2L) return(NULL)
    do.call(rbind, lapply(seq_len(nrow(d) - 1L), function(i) {
      a <- d[i, ]; b <- d[i + 1L, ]
      ov <- function(l1, h1, l2, h2) if (anyNA(c(l1, h1, l2, h2))) NA else !(h1 < l2 | h2 < l1)
      data.frame(group = a$group, from = a$year, to = b$year, Yp_change = b$Yp - a$Yp,
                 actual_pct_change = b$actual_pct - a$actual_pct,
                 explained_pct_change = b$explained_pct - a$explained_pct,
                 unexplained_pct_change = b$unexplained_pct - a$unexplained_pct,
                 Yp_ci_overlap = ov(a$Yp_lo, a$Yp_hi, b$Yp_lo, b$Yp_hi),
                 explained_ci_overlap = ov(a$explained_pct_lo, a$explained_pct_hi, b$explained_pct_lo, b$explained_pct_hi),
                 unexplained_ci_overlap = ov(a$unexplained_pct_lo, a$unexplained_pct_hi, b$unexplained_pct_lo, b$unexplained_pct_hi),
                 stringsAsFactors = FALSE)
    }))
  }))
  rownames(ch) <- NULL
  structure(list(summary = s, attribution = at, coef = cf, changes = ch, gap = g, ceiling = ceiling), class = "bg_trend")
}

#' @export
print.bg_trend <- function(x, ...) {
  cat("<bg_trend> ceiling: ", x$ceiling, "\n\n", sep = "")
  cols <- intersect(c("group", "year", "n", "Yp", "Yp_lo", "Yp_hi", "actual", "actual_pct", "explained_pct", "unexplained_pct"), names(x$summary))
  print(x$summary[, cols], row.names = FALSE, digits = 3)
  cat("\nSeason-to-season changes (percentage points of the ceiling; overlap = bootstrap intervals overlap):\n")
  print(x$changes, row.names = FALSE, digits = 3)
  invisible(x)
}

#' Trend figures
#'
#' `which = "composition"`: stacked bars (actual, unexplained, explained) per
#' season, as % of that season's ceiling; `"ceiling"`: ceiling with bootstrap
#' 95% interval, mean actual yield and observed maximum per season;
#' `"attribution"`: Shapley share of the explained gap by variable and season.
#'
#' @param x A `bg_trend`.
#' @param which `"composition"`, `"ceiling"` or `"attribution"`.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_gap_trend <- function(x, which = c("composition", "ceiling", "attribution"), base_size = 12) {
  which <- match.arg(which); pal <- bg_palette(); s <- x$summary
  if (which == "composition") {
    long <- rbind(data.frame(group = s$group, year = s$year, part = "actual yield", value = s$actual_pct),
                  data.frame(group = s$group, year = s$year, part = "unexplained gap", value = s$unexplained_pct),
                  data.frame(group = s$group, year = s$year, part = "explained gap", value = s$explained_pct))
    long$part <- factor(long$part, levels = c("explained gap", "unexplained gap", "actual yield"))
    return(ggplot2::ggplot(long, ggplot2::aes(year, value, fill = part)) +
      ggplot2::geom_col(width = 0.65, colour = "white") +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f%%", value)), position = ggplot2::position_stack(vjust = 0.5),
                         size = base_size * 0.27, colour = "white", fontface = "bold") +
      ggplot2::scale_fill_manual(values = c(`actual yield` = pal[["actual"]], `unexplained gap` = pal[["unexplained"]],
                                            `explained gap` = pal[["explained"]])) +
      ggplot2::scale_y_continuous(labels = function(v) paste0(v, "%"), expand = ggplot2::expansion(mult = c(0, 0.02))) +
      ggplot2::facet_wrap(~group) +
      ggplot2::labs(x = NULL, y = "% of the season's ceiling", title = "Yield gap composition by season",
                    subtitle = "Each bar is 100% of that season's ceiling Yp") + bg_theme(base_size))
  }
  if (which == "ceiling") {
    d <- s
    p <- ggplot2::ggplot(d, ggplot2::aes(year, group = group)) +
      ggplot2::geom_linerange(ggplot2::aes(ymin = Yp_lo, ymax = Yp_hi), colour = pal[["optimum"]], linewidth = 1.6, na.rm = TRUE) +
      ggplot2::geom_point(ggplot2::aes(y = Yp, shape = "boundary ceiling Yp"), colour = pal[["optimum"]], size = 3.8) +
      ggplot2::geom_point(ggplot2::aes(y = actual, shape = "mean actual yield"), colour = pal[["actual"]], size = 3.8) +
      ggplot2::geom_line(ggplot2::aes(y = Yp), colour = pal[["optimum"]], linewidth = 0.5, linetype = "22") +
      ggplot2::geom_line(ggplot2::aes(y = actual), colour = pal[["actual"]], linewidth = 0.5, linetype = "22") +
      ggplot2::scale_shape_manual(values = c(`boundary ceiling Yp` = 16, `mean actual yield` = 17)) +
      ggplot2::facet_wrap(~group) +
      ggplot2::labs(x = NULL, y = "yield", title = "Ceiling and actual yield by season",
                    subtitle = "Green: ceiling with bootstrap 95% interval | blue: mean actual yield") + bg_theme(base_size)
    return(p)
  }
  a <- x$attribution; a$pct_of_explained[is.na(a$pct_of_explained)] <- 0
  a$factor <- factor(a$factor, levels = unique(a$factor))
  ggplot2::ggplot(a, ggplot2::aes(year, pct_of_explained, fill = factor)) +
    ggplot2::geom_col(width = 0.65, colour = "white") +
    ggplot2::scale_fill_manual(values = grDevices::colorRampPalette(c("#0072B2", "#E69F00", "#D55E00", "#CC79A7", "#009E73"))(nlevels(a$factor)),
                               labels = .lab) +
    ggplot2::scale_y_continuous(labels = function(v) paste0(v, "%"), expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::facet_wrap(~group) +
    ggplot2::labs(x = NULL, y = "% of explained gap", title = "Which variables explain the gap, season by season?",
                  subtitle = "Shapley shares, additive within each season") + bg_theme(base_size)
}

#' Compare the boundary potential with an external reference potential
#'
#' The reference can come from literature, record yields, the Global Yield Gap
#' Atlas or a crop-model run done elsewhere; nothing is simulated here. The BLA
#' potential is the ceiling `Yp` from [bg_ceiling()]. Because it is estimated
#' from farmers' fields, it is expected to lie *below* a record or
#' model-simulated potential; a value inside the reference range suggests no
#' hidden limiting factor, a value above it points to data problems.
#'
#' @param object A `bg_analysis`, `bg_analysis_set` or `bg_analysis_year`.
#' @param reference A number, a range `c(lower, upper)`, or a data frame with
#'   columns `group`, `lower` and optionally `upper` (group = stratum name, or `"all"`).
#' @param ceiling Ceiling type, see [bg_ceiling()].
#' @return A data frame of class `bg_potcomp`.
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(400); a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"),
#'   screening = FALSE, cv = list(k = 3, repeats = 1), boot = list(B = 20))
#' bg_compare_potential(a, reference = c(11, 12))
#' }
bg_compare_potential <- function(object, reference, ceiling = "mean") {
  is_set <- inherits(object, "bg_analysis_set")
  analyses <- if (is_set) object$analyses else list(all = object)
  g <- bg_gap(object, ceiling = ceiling)
  grp <- names(analyses)
  rf <- if (is.data.frame(reference)) {
    r <- reference; if (is.null(r$upper)) r$upper <- r$lower; r
  } else {
    lo <- min(reference); hi <- max(reference)
    data.frame(group = grp, lower = lo, upper = hi)
  }
  rows <- lapply(grp, function(k) {
    a <- analyses[[k]]; y <- a$data[[a$response]]
    s <- g$summary[g$summary$group == k, ]
    u <- if (is.null(g$uncertainty)) NULL else g$uncertainty[g$uncertainty$group == k, ]
    r <- rf[rf$group == k | rf$group == "all", ]; if (!nrow(r)) r <- rf[1, ]
    yp <- s$Yp; lo <- if (is.null(u)) yp else u$Yp_lo; hi <- if (is.null(u)) yp else u$Yp_hi
    mid <- mean(c(r$lower[1], r$upper[1]))
    status <- if (hi < r$lower[1]) "below reference (expected: attainable on farms vs record yield)"
              else if (lo > r$upper[1]) "above reference (check data and units)" else "compatible with reference"
    data.frame(group = k, n = length(y), mean_actual = mean(y, na.rm = TRUE), observed_max = max(y, na.rm = TRUE),
               Yp = yp, Yp_lo = lo, Yp_hi = hi, ref_lower = r$lower[1], ref_upper = r$upper[1],
               actual_pct_of_ref = 100 * mean(y, na.rm = TRUE) / mid, observed_max_pct_of_ref = 100 * max(y, na.rm = TRUE) / mid,
               Yp_pct_of_ref = 100 * yp / mid, status = status, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (inherits(object, "bg_analysis_year")) {
    out <- merge(object$info, out, by.x = "stratum", by.y = "group", sort = FALSE)
    names(out)[names(out) == "stratum"] <- "group_id"
  }
  structure(out, class = c("bg_potcomp", "data.frame"))
}

#' @export
print.bg_potcomp <- function(x, ...) {
  cat("<bg_potcomp> boundary potential vs external reference\n")
  print.data.frame(as.data.frame(unclass(x)), row.names = FALSE, digits = 3)
  invisible(x)
}

#' Yield ladder: actual yield, boundary potential and reference potential
#'
#' For each group, the mean actual yield, the observed maximum, the boundary
#' potential (with bootstrap 95% interval) and the reference range as a shaded band.
#'
#' @param x A `bg_potcomp`.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_potential_ladder <- function(x, base_size = 12) {
  d <- as.data.frame(unclass(x)); pal <- bg_palette()
  d$label <- if ("year" %in% names(d) && !all(d$group == "all")) paste(d$year, d$group, sep = " | ") else if ("year" %in% names(d)) d$year else d$group
  d$label <- factor(d$label, levels = rev(unique(d$label)))
  long <- rbind(data.frame(label = d$label, what = "mean actual yield", v = d$mean_actual),
                data.frame(label = d$label, what = "observed maximum", v = d$observed_max),
                data.frame(label = d$label, what = "boundary potential", v = d$Yp))
  long$what <- factor(long$what, levels = c("mean actual yield", "observed maximum", "boundary potential"))
  ref <- unique(data.frame(lo = d$ref_lower, hi = d$ref_upper))
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = ref, ggplot2::aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), fill = pal[["warn"]], alpha = 0.22) +
    ggplot2::geom_linerange(data = d, ggplot2::aes(y = label, xmin = Yp_lo, xmax = Yp_hi), colour = pal[["optimum"]], linewidth = 2, alpha = 0.6, na.rm = TRUE) +
    ggplot2::geom_point(data = long, ggplot2::aes(v, label, colour = what, shape = what), size = 3.8) +
    ggplot2::geom_text(data = d, ggplot2::aes(x = Yp, y = label, label = sprintf("%.0f%% of reference", Yp_pct_of_ref)),
                       vjust = -1.2, size = base_size * 0.26, colour = pal[["muted"]]) +
    ggplot2::scale_colour_manual(values = c(`mean actual yield` = pal[["actual"]], `observed maximum` = pal[["muted"]], `boundary potential` = pal[["optimum"]])) +
    ggplot2::scale_shape_manual(values = c(`mean actual yield` = 17, `observed maximum` = 15, `boundary potential` = 16)) +
    ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.04))) +
    ggplot2::labs(x = "yield", y = NULL, title = "From farm yield to the reference potential",
                  subtitle = sprintf("Orange band: reference potential (%.0f-%.0f); green bar: bootstrap 95%% interval of the boundary potential",
                                     min(ref$lo), max(ref$hi))) + bg_theme(base_size)
}
