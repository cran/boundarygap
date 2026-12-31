#' Map of yield-gap components
#'
#' Plots every record at its coordinates, coloured by the explained gap, the
#' unexplained gap, the total gap (all as percentages of the season's ceiling)
#' or by the limiting variable. Only `ggplot2` is needed: coordinates are drawn
#' with an equal-aspect projection, without a base map.
#'
#' @param object A `bg_analysis`, `bg_analysis_set` or `bg_analysis_year` whose
#'   data contain coordinate columns.
#' @param lon,lat Names of the longitude and latitude columns.
#' @param which `"unexplained"`, `"explained"`, `"total"` or `"limiting"`.
#' @param ceiling Ceiling type, see [bg_ceiling()].
#' @param size Point size.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(400); d$lon <- runif(400, 54, 56); d$lat <- runif(400, 36, 38)
#' a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"), screening = FALSE,
#'                  cv = list(k = 3, repeats = 1), boot = list(B = 0))
#' bg_map_gap(a, "lon", "lat")
#' }
bg_map_gap <- function(object, lon, lat, which = c("unexplained", "explained", "total", "limiting"),
                       ceiling = "mean", size = 2.6, base_size = 12) {
  which <- match.arg(which)
  is_set <- inherits(object, "bg_analysis_set")
  parts <- if (is_set) names(object$analyses) else "all"
  d <- do.call(rbind, lapply(parts, function(k) {
    a <- if (is_set) object$analyses[[k]] else object
    bg_check_cols(a$data, c(lon, lat), "coordinate column")
    r <- bg_gap(a, ceiling = ceiling)$records
    data.frame(group = k, lon = a$data[[lon]], lat = a$data[[lat]], explained = r$explained_pct,
               unexplained = r$unexplained_pct, total = r$explained_pct + r$unexplained_pct,
               limiting = r$limiting, stringsAsFactors = FALSE)
  }))
  d <- d[is.finite(d$lon) & is.finite(d$lat), ]
  pal <- bg_palette()
  p <- ggplot2::ggplot(d)
  if (which == "limiting") {
    d$limiting[is.na(d$limiting)] <- "none"
    lv <- unique(d$limiting)
    cols <- stats::setNames(grDevices::colorRampPalette(c("#0072B2", "#E69F00", "#D55E00", "#CC79A7", "#009E73"))(length(lv)), lv)
    if ("none" %in% lv) cols[["none"]] <- "#C8CFD8"
    p <- ggplot2::ggplot(d, ggplot2::aes(lon, lat, colour = limiting)) +
      ggplot2::geom_point(size = size, alpha = 0.85) +
      ggplot2::scale_colour_manual(values = cols, labels = .lab) +
      ggplot2::labs(title = "Limiting variable by field")
  } else {
    d$value <- d[[which]]
    d <- d[order(d$value), ]
    p <- ggplot2::ggplot(d, ggplot2::aes(lon, lat, colour = value)) +
      ggplot2::geom_point(size = size, alpha = 0.9) +
      ggplot2::scale_colour_gradientn(colours = c("#EAF3FA", "#E8B96A", "#D55E00", "#7A2E00"), name = "% of ceiling",
                                      limits = c(0, NA)) +
      ggplot2::labs(title = paste0(tools::toTitleCase(which), " yield gap by field"),
                    subtitle = "Percentage of the ceiling Yp; darker means a larger gap")
  }
  p <- p + ggplot2::coord_quickmap() + ggplot2::labs(x = "longitude", y = "latitude") + bg_theme(base_size)
  if (length(unique(d$group)) > 1L) p <- p + ggplot2::facet_wrap(~group)
  p
}
