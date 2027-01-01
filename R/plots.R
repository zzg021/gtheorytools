#' Plot G-Study Variance Components and Facet Measures
#'
#' Plots each variance component of a G study as a bar of its percent of
#' their sum, labeled with that percent. For dichotomous and ordinal scores,
#' `type = "measures"` plots the measures of the persons and of the
#' conditions of the other facets.
#'
#' @section Variance components:
#' The components are listed from the top in the order of the G-study table.
#' The colors of the bars distinguish main effects, interactions, and the
#' residual, which is the last component. A nested effect has the type of its
#' facets before the colon: r:t is a main effect, and pi:h is an interaction.
#'
#' Components of dichotomous and ordinal scores are in squared logits and
#' include the fixed residual pi^2 / 3 of the logistic latent response.
#'
#' @section Facet measures:
#' Each facet has a panel with its conditions sorted by their measures, all on
#' one axis in logits. A higher measure goes with higher scores: an abler
#' person, an easier item, or a more lenient rater. The lines are 95%
#' intervals, the measure plus and minus 1.96 standard errors, or the credible
#' intervals of a G study with `method = "bayes"`. A panel with more than 30
#' conditions omits their names.
#'
#' Two conditions whose intervals overlap can still differ: the standard error
#' of their difference is smaller than the sum of their standard errors.
#'
#' @param x The object returned by [g_study()], or by [g_study_general()]
#'   without `variables`.
#' @param type `"components"` or, for a G study with `family = "binomial"` or
#'   `"ordinal"`, `"measures"`.
#' @param effects With `type = "measures"`, the effects to plot, as named in
#'   the `effect` column of `measures`, such as `"r"`. By default, all of them.
#' @param ... Not used.
#'
#' @returns A ggplot object, whose `data` holds the estimates, their
#'   percents, and their types, or the measures with the bounds of their
#'   intervals.
#'
#' @examples
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' plot(g_pio)
#'
#' # The measures of 10 persons and 12 dichotomous items.
#' g_logit <- g_study_general(
#'   brennan_p_x_i, design = "p x i", family = "binomial", method = "ml"
#' )
#' plot(g_logit, type = "measures")
#' plot(g_logit, type = "measures", effects = "i")
#'
#' @export
plot.g_study_general <- function(x, type = "components", effects = NULL, ...) {
  types <- c("components", "measures")
  if (length(type) != 1L || !(type %in% types)) {
    stop("type must be one of \"components\", \"measures\".", call. = FALSE)
  }
  if (type == "measures") {
    return(.plot_measures(x$measures, effects, x$bayes_settings$level))
  }
  plot_object <- .plot_components(x$variance_components, x$family)
  return(plot_object)
}

#' @rdname plot.g_study_general
#' @export
plot.g_study <- function(x, ...) {
  plot_object <- .plot_components(x$variance_components, x$general$family)
  return(plot_object)
}

#' Plot D-Study Comparisons
#'
#' Plots the D studies of a comparison or a selection: a coefficient or error
#' SD against the sample sizes, with its interval, or against the cost, or the
#' shares of universe score and error variance.
#'
#' `type` gives the plot:
#' \describe{
#'   \item{`"lines"`}{The estimates against the sizes of `facet`, with a line
#'     for each size of `by`, from light to dark blue as the size increases
#'     and each with its own line type and point shape, and a panel for each
#'     combination of sizes of the other facets. A D study with `Inf` for
#'     `facet` is the limit of its line and is drawn as a thin horizontal
#'     line. This is the default when the D studies cross the sizes of the
#'     facets whose sizes vary, as a list of `d_sizes` does.}
#'   \item{`"intervals"`}{Each D study with its estimate and interval, labeled
#'     with its sizes. When the comparison has a `reference`, a second panel
#'     has the differences from it with their intervals. This is the default
#'     for other D studies.}
#'   \item{`"composition"`}{For a comparison, each D study as a bar divided
#'     into the universe score and the sources of error. The share of the
#'     universe score is G or, with `quantity = "Phi"`, \eqn{\Phi}.}
#'   \item{`"cost"`}{The estimates against the `cost` of the comparison. A
#'     line joins the efficient designs, filled and labeled with their sizes:
#'     each has the best estimate at its cost and improves on every cheaper
#'     design (see [find_d_designs()]).}
#' }
#' With variables, the plots show the composite.
#'
#' For `quantity = "delta"` or `"Delta"`, the plot shows the SD of relative
#' or absolute error, sigma(delta) or sigma(Delta), in the units of the
#' scores.
#'
#' For a selection from [find_d_designs()], the plot shows the selected
#' coefficient or error SD, with the target as a dashed line. In the plots of
#' lines and of intervals, filled points are the D studies that meet the
#' target and are within the budget. With a budget, the differences of
#' `type = "intervals"` are from the best design within it.
#'
#' @section Intervals:
#' The intervals are the estimate plus and minus 1.96 standard errors, within
#' the range of the quantity: from 0 to 1 for a coefficient and above 0 for
#' an error SD. From a G study with `method = "bayes"`, they are the credible
#' intervals. An estimate without a standard error has no interval.
#'
#' The coefficients of two D studies use the same variance components and are
#' highly correlated, so the intervals of the two can overlap when the
#' interval of their difference excludes zero. The second panel compares them.
#'
#' @param x The object returned by [compare_d_studies()],
#'   [compare_d_studies_general()], [combine_d_studies()], or
#'   [find_d_designs()].
#' @param quantity `"G"`, `"Phi"`, `"EAP"` or `"Phi_lambda"` for a comparison
#'   that reports it, `"delta"`, or `"Delta"`.
#' @param facet The size column on the horizontal axis. By default, the first
#'   whose sizes vary.
#' @param by The size column with a line for each of its sizes. By default,
#'   the next whose sizes vary. For a combined comparison, `"set"` gives a
#'   line for each set of D studies, the default when one facet varies; with
#'   more, the sets are panels.
#' @param type `"lines"`, `"intervals"`, `"composition"`, or `"cost"`; see
#'   Details. `facet` and `by` apply to `"lines"`.
#' @param ... Not used.
#'
#' @returns A ggplot object, whose `data` holds the plotted estimates.
#' @seealso [plot.d_study_general()] for one D study.
#'
#' @examples
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' comparison <- compare_d_studies_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf),
#'   d_sizes = list(i = c(4, 8, 12, 16), o = c(1, 2, 3))
#' )
#' plot(comparison)
#' plot(comparison, quantity = "delta")
#' plot(comparison, type = "composition")
#'
#' selection <- find_d_designs(comparison, coefficient = "G", target = 0.8)
#' plot(selection)
#'
#' # Three designs with 16 responses per person, compared with the first.
#' designs <- compare_d_studies_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf),
#'   d_sizes = data.frame(i = c(16, 8, 4), o = c(1, 2, 4)),
#'   reference = 1
#' )
#' plot(designs)
#'
#' # An occasion costs 10 units and each response 1 unit.
#' costs <- compare_d_studies_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf),
#'   d_sizes = list(i = c(4, 8, 12, 16), o = c(1, 2, 3)),
#'   cost = ~ 10 * o + i * o
#' )
#' plot(costs, type = "cost")
#'
#' @export
plot.d_study_comparison_general <- function(x, quantity = "G", facet = NULL, by = NULL,
                                            type = NULL, ...) {
  plot_object <- .plot_comparison(x, quantity, facet, by, type, selection = NULL)
  return(plot_object)
}

#' @rdname plot.d_study_comparison_general
#' @export
plot.d_study_comparison <- function(x, quantity = "G", facet = NULL, by = NULL,
                                    type = NULL, ...) {
  plot_object <- .plot_comparison(x, quantity, facet, by, type, selection = NULL)
  return(plot_object)
}

#' @rdname plot.d_study_comparison_general
#' @export
plot.d_study_selection <- function(x, facet = NULL, by = NULL, type = NULL, ...) {
  plot_object <- .plot_comparison(
    x$comparison, x$coefficient, facet, by, type, selection = x
  )
  return(plot_object)
}

#' Plot the Variance Composition of a D Study
#'
#' Plots the universe score variance and the sources of error variance of one
#' D study as shares of their sum, in one bar with the sources of relative
#' error and one with those of absolute error. The share of the universe score
#' is G in the first bar and \eqn{\Phi} in the second.
#'
#' The sources of relative error come first, with the residual in gray, and
#' those of absolute error alone follow. With more than six sources, the
#' smallest are added up as other sources. With variables, the bars are those
#' of the composite.
#'
#' From a G study with `method = "bayes"`, the share of the universe score is
#' the posterior median of G or \eqn{\Phi}, and the rest is divided in
#' proportion to the posterior medians of the error sources.
#'
#' @param x The object returned by [d_study()] or [d_study_general()].
#' @param ... Not used.
#'
#' @returns A ggplot object, whose `data` holds the percent of each source in
#'   each bar.
#' @seealso [plot.d_study_comparison_general()] with `type = "composition"`
#'   for several D studies.
#'
#' @examples
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' d_pio <- d_study_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = c(i = 8, o = 2)
#' )
#' plot(d_pio)
#'
#' @export
plot.d_study_general <- function(x, ...) {
  plot_object <- .plot_d_study(x$coefficient_results, x$error_sources, x$family)
  return(plot_object)
}

#' @rdname plot.d_study_general
#' @export
plot.d_study <- function(x, ...) {
  plot_object <- .plot_d_study(x$coefficient_results, x$error_sources, x$general$family)
  return(plot_object)
}

#' @rdname plot.d_study_general
#' @export
plot.d_study_multivariate <- function(x, ...) {
  plot_object <- .plot_d_study(x$composite_results, x$error_sources, "gaussian")
  return(plot_object)
}

# Blue and red-brown from the vik color map, version 8.0 (Crameri, 2018), with
# grey for the residual.
.estimate_color <- "#176999"
.component_colors <- c(
  "Main effect" = .estimate_color, "Interaction" = "#B65824", "Residual" = "#B0B0B0"
)

# The sources of error in the order of the bars: the red-brown of vik and four
# other hues, with the residual in the grey of the component plot. Adjacent
# colors differ for the common forms of color vision deficiency.
.source_colors <- c("#B65824", "#D29A14", "#1F8F7A", "#8A4B9C", "#D98BA8")

# Dark grey for the axis text, the labels in the plot, and the caption.
.text_color <- "grey15"

# Blues of vik from light to dark for lines of increasing sizes, with the bars'
# blue for a single line.
.line_colors <- function(n_lines) {
  if (n_lines == 1L) {
    return(.estimate_color)
  }
  ramp <- colorRampPalette(c("#5798B9", "#176999", "#033F7E"))
  return(ramp(n_lines))
}

# Line types and point shapes with a fill for the lines, in order; they repeat
# after six lines and five shapes.
.line_types <- c("solid", "longdash", "dotted", "dotdash", "twodash", "dashed")
.point_shapes <- c(21, 24, 22, 23, 25)

.plot_theme <- function() {
  plot_theme <- ggplot2::theme_minimal(base_size = 12, base_family = "Helvetica") +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = .text_color),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      plot.caption = ggplot2::element_text(
        hjust = 0, colour = .text_color, margin = ggplot2::margin(t = 10)
      )
    )
  return(plot_theme)
}

# The type of each component, in the order of the G-study table, whose last
# component is the residual. The facets before the first colon determine the
# type of the others: one for a main effect, several for an interaction.
.component_types <- function(effect_names) {
  primary_facets <- sub(":.*$", "", effect_names)
  types <- ifelse(nchar(primary_facets) == 1L, "Main effect", "Interaction")
  types[length(types)] <- "Residual"
  return(types)
}

.plot_components <- function(components, family) {
  plotted <- components[is.finite(components$variance_estimate), , drop = FALSE]
  estimate <- plotted$variance_estimate
  percent <- 100 * estimate / sum(estimate)
  n_components <- nrow(plotted)
  types <- .component_types(plotted$effect)
  type_levels <- intersect(names(.component_colors), types)
  # The last component of a logit model is the fixed residual pi^2 / 3.
  caption <- NULL
  if (.latent_response(family)) {
    residual_label <- plotted$effect_label[n_components]
    caption <- bquote(
      "Logistic latent response scale. The residual " * .(residual_label) *
        " is fixed at " * pi^2 / 3 * "."
    )
  }
  # The factor levels are reversed so that the first component is at the top.
  plot_data <- data.frame(
    effect = factor(plotted$effect_label, levels = rev(plotted$effect_label)),
    estimate = estimate,
    percent = percent,
    type = factor(types, levels = type_levels),
    label = paste0(sprintf("%.1f", percent), "%")
  )

  plot_object <- ggplot2::ggplot(
    plot_data, ggplot2::aes(x = .data$percent, y = .data$effect)
  ) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$type), width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$label),
      hjust = -0.15, size = 3.5, family = "Helvetica", colour = .text_color
    ) +
    ggplot2::scale_fill_manual(values = .component_colors[type_levels]) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(
      x = "Percent of total variance", y = NULL, fill = NULL, caption = caption
    ) +
    .plot_theme() +
    .row_theme() +
    .top_legend_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 11))
  return(plot_object)
}

# The measures of the levels of each facet, sorted from the lowest at the
# bottom, with their intervals. `level` is that of the credible intervals, NULL
# without them.
.plot_measures <- function(measures, effects, level) {
  if (is.null(measures)) {
    stop(
      "type = \"measures\" needs a G study with family = \"binomial\" or \"ordinal\".",
      call. = FALSE
    )
  }
  available <- unique(measures$effect)
  if (is.null(effects)) {
    effects <- available
  }
  if (!all(effects %in% available)) {
    stop(
      "effects must be among the effects with measures: ",
      paste0("\"", available, "\"", collapse = ", "), ".",
      call. = FALSE
    )
  }
  plot_data <- measures[measures$effect %in% effects, , drop = FALSE]
  interval_note <- "Lines are 95% intervals."
  if (is.null(level)) {
    half_width <- qnorm(0.975) * plot_data$standard_error
    plot_data$lower <- plot_data$measure - half_width
    plot_data$upper <- plot_data$measure + half_width
  } else {
    interval_note <- paste0("Lines are ", 100 * level, "% credible intervals.")
  }
  # Levels of two facets can have the same name, so each row has its own
  # position, labeled with its level.
  plot_data <- plot_data[order(plot_data$measure), , drop = FALSE]
  rownames(plot_data) <- NULL
  plot_data$position <- factor(seq_len(nrow(plot_data)))
  plot_data$panel <- factor(plot_data$effect_label, levels = unique(measures$effect_label))
  n_levels <- table(plot_data$panel)[as.character(plot_data$panel)]
  plot_data$crowded <- as.vector(n_levels) > .n_named_levels
  with_interval <- is.finite(plot_data$lower) & is.finite(plot_data$upper)

  plot_object <- ggplot2::ggplot(
    plot_data, ggplot2::aes(x = .data$measure, y = .data$position)
  ) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_linerange(
      data = plot_data[with_interval, , drop = FALSE],
      ggplot2::aes(
        xmin = .data$lower, xmax = .data$upper, colour = .data$crowded,
        linewidth = .data$crowded
      )
    ) +
    ggplot2::geom_point(ggplot2::aes(size = .data$crowded), colour = .estimate_color) +
    ggplot2::scale_colour_manual(
      values = c("FALSE" = .estimate_color, "TRUE" = "#97C0D4"), guide = "none"
    ) +
    ggplot2::scale_linewidth_manual(values = c("FALSE" = 0.65, "TRUE" = 0.5), guide = "none") +
    ggplot2::scale_size_manual(values = c("FALSE" = 2.5, "TRUE" = 0.8), guide = "none") +
    ggplot2::scale_y_discrete(
      breaks = function(limits) if (length(limits) > .n_named_levels) NULL else limits,
      labels = function(breaks) plot_data$level[as.integer(breaks)]
    ) +
    ggplot2::facet_wrap(
      ggplot2::vars(.data$panel), ncol = 1, scales = "free_y", strip.position = "left"
    ) +
    ggplot2::labs(
      x = "Measure (logits)", y = NULL,
      caption = paste(interval_note, "Higher measures go with higher scores.")
    ) +
    .plot_theme() +
    .row_theme() +
    ggplot2::theme(
      strip.placement = "outside",
      strip.text = ggplot2::element_text(size = ggplot2::rel(1)),
      panel.spacing.y = ggplot2::unit(0.5, "cm")
    )
  return(plot_object)
}

# The levels of a facet are named on the axis up to this number.
.n_named_levels <- 30

.check_size_argument <- function(value, argument, size_columns) {
  if (!is.null(value) && (length(value) != 1L || !(value %in% size_columns))) {
    stop(
      argument, " must be one of the size columns: ",
      paste(size_columns, collapse = ", "), ".",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# Whether the D studies are every combination of the sizes in each column,
# each once.
.sizes_cross <- function(sizes) {
  n_levels <- vapply(sizes, function(column) length(unique(column)), integer(1))
  n_rows <- nrow(sizes)
  crossed <- nrow(unique(sizes)) == n_rows && n_rows == prod(n_levels)
  return(crossed)
}

# The facet name of a size column, from the data's column names.
.size_name <- function(column, facet_columns) {
  if (column %in% names(facet_columns)) {
    return(unname(facet_columns[[column]]))
  }
  return(column)
}

# n' with the facet as subscript (Brennan, 2001).
.size_label <- function(column, facet_columns) {
  name <- .size_name(column, facet_columns)
  return(bquote(n * "'"[.(name)]))
}

# n' of several facets, separated by commas. In plotmath, list() sets the space
# after a comma; some SVG devices drop it from the text ", ".
.size_labels <- function(columns, facet_columns) {
  labels <- lapply(columns, .size_label, facet_columns = facet_columns)
  return(as.call(c(as.name("list"), labels)))
}

# The quantities as plotmath text.
.quantity_text <- c(
  G = "G", Phi = "Phi", EAP = '"EAP reliability"', Phi_lambda = "Phi(lambda)",
  delta = "sigma(delta)", Delta = "sigma(Delta)"
)

.quantity_label <- function(quantity) {
  return(str2expression(.quantity_text[[quantity]]))
}

# Each D study labeled with its sizes that vary, after its set in a combined
# comparison, and the title of these labels.
.scenario_labels <- function(comparison, varying) {
  scenarios <- comparison$scenarios
  label_columns <- setdiff(varying, "set")
  if (length(varying) == 0L) {
    label_columns <- comparison$size_columns
  }
  parts <- list()
  title <- NULL
  if (length(label_columns) > 0L) {
    parts$sizes <- do.call(paste, c(unname(as.list(scenarios[label_columns])), sep = ", "))
    title <- .size_labels(label_columns, comparison$facet_columns)
  }
  if ("set" %in% varying) {
    parts <- c(list(scenarios$set), parts)
  }
  labels <- do.call(paste, c(unname(parts), sep = ": "))
  return(list(labels = labels, title = title))
}

# One row for each D study, with its sizes and the estimate, of the composite
# with variables.
.comparison_estimates <- function(comparison, quantity, selection) {
  scenarios <- comparison$scenarios
  estimates <- data.frame(
    scenario = scenarios$scenario, estimate = .scenario_estimates(comparison, quantity)
  )
  for (column in c(comparison$size_columns, intersect("set", names(scenarios)))) {
    estimates[[column]] <- scenarios[[column]]
  }
  if (!is.null(selection)) {
    estimates$meets_target <- factor(
      ifelse(selection$meets_target, "Yes", "No"),
      levels = c("Yes", "No")
    )
    estimates$selected <- scenarios$scenario %in% selection$designs$scenario
  }
  estimates <- estimates[is.finite(estimates$estimate), , drop = FALSE]
  rownames(estimates) <- NULL
  return(estimates)
}

.plot_comparison <- function(comparison, quantity, facet, by, type, selection) {
  scenarios <- comparison$scenarios
  available <- c(
    "G", "Phi", intersect(c("EAP", "Phi_lambda"), names(scenarios)), "delta", "Delta"
  )
  if (length(quantity) != 1L || !(quantity %in% available)) {
    stop(
      "quantity must be one of ", paste0("\"", available, "\"", collapse = ", "), ".",
      call. = FALSE
    )
  }
  # The sets of a combined comparison give lines or panels, as the sizes of
  # a facet do.
  size_columns <- comparison$size_columns
  line_columns <- c(size_columns, intersect("set", names(scenarios)))
  .check_size_argument(facet, "facet", size_columns)
  .check_size_argument(by, "by", line_columns)
  if (!is.null(facet) && identical(facet, by)) {
    stop("facet and by must be different size columns.", call. = FALSE)
  }

  sizes <- scenarios[line_columns]
  varying <- line_columns[vapply(
    sizes, function(column) length(unique(column)) > 1L, logical(1)
  )]
  crossed <- .sizes_cross(sizes[varying])
  for_lines <- !is.null(facet) || !is.null(by)
  type <- .check_plot_type(type, crossed, for_lines, selection)

  caption <- NULL
  if (.latent_response(comparison$family)) {
    caption <- "Logistic latent response scale."
  }
  if (type != "lines") {
    labels <- .scenario_labels(comparison, varying)
    plot_object <- switch(
      type,
      intervals = .plot_comparison_intervals(
        comparison, quantity, labels, selection, caption
      ),
      composition = .plot_comparison_composition(comparison, quantity, labels, caption),
      cost = .plot_comparison_cost(comparison, quantity, labels, selection, caption)
    )
    return(plot_object)
  }

  plot_data <- .comparison_estimates(comparison, quantity, selection)
  facet_columns <- comparison$facet_columns
  if (is.null(facet)) {
    facet <- size_columns[1]
    varying_sizes <- setdiff(varying, "set")
    if (length(varying_sizes) > 0L) {
      facet <- varying_sizes[1]
    }
  }
  if (is.null(by)) {
    other_varying <- setdiff(varying, facet)
    if (length(other_varying) > 0L) {
      by <- other_varying[1]
    }
  }
  panel_columns <- setdiff(varying, c(facet, by))
  plot_data$size <- plot_data[[facet]]
  plot_data$panel <- .panel_labels(plot_data, panel_columns, facet_columns)
  plot_object <- .plot_comparison_lines(
    plot_data, quantity, by, facet_columns, .size_label(facet, facet_columns),
    selection, caption
  )
  return(plot_object)
}

# The type of a comparison plot. Lines, with `facet` and `by`, need D studies
# that cross the sizes.
.check_plot_type <- function(type, crossed, for_lines, selection) {
  types <- c("lines", "intervals", "composition", "cost")
  if (!is.null(selection)) {
    types <- setdiff(types, "composition")
  }
  if (!is.null(type) && (length(type) != 1L || !(type %in% types))) {
    stop(
      "type must be one of ", paste0("\"", types, "\"", collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (for_lines && !is.null(type) && type != "lines") {
    stop("facet and by apply to type = \"lines\".", call. = FALSE)
  }
  if (!crossed && (for_lines || identical(type, "lines"))) {
    stop(
      "type = \"lines\", with facet and by, needs D studies that cross the sizes ",
      "of the facets whose sizes vary, as a list of d_sizes does.",
      call. = FALSE
    )
  }
  if (is.null(type)) {
    type <- if (crossed) "lines" else "intervals"
  }
  return(type)
}

# The panel of each row: its sizes of the facets that are neither on the axis
# nor the lines.
.panel_labels <- function(plot_data, panel_columns, facet_columns) {
  if (length(panel_columns) == 0L) {
    return(factor(rep("", nrow(plot_data))))
  }
  label_parts <- lapply(panel_columns, function(column) {
    if (column == "set") {
      return(plot_data$set)
    }
    return(paste0(.size_name(column, facet_columns), " = ", plot_data[[column]]))
  })
  labels <- do.call(paste, c(label_parts, sep = ", "))
  return(factor(labels, levels = unique(labels)))
}

.plot_comparison_lines <- function(plot_data, quantity, by, facet_columns, x_label,
                                   selection, caption) {
  if (is.null(by)) {
    plot_data$line <- factor(rep("all", nrow(plot_data)))
    legend_title <- NULL
  } else if (by == "set") {
    plot_data$line <- factor(plot_data$set, levels = unique(plot_data$set))
    legend_title <- NULL
  } else {
    plot_data$line <- factor(plot_data[[by]], levels = sort(unique(plot_data[[by]])))
    legend_title <- .size_label(by, facet_columns)
  }
  line_levels <- levels(plot_data$line)
  n_lines <- length(line_levels)
  line_colors <- .line_colors(n_lines)
  names(line_colors) <- line_levels

  # Points are filled with the color of their line; in a selection, the points
  # of the D studies that do not meet the target are open.
  plot_data$point_fill <- as.character(plot_data$line)
  if (!is.null(selection)) {
    plot_data$point_fill[!plot_data$selected] <- "open"
    caption <- paste(c(.filled_note(selection), caption), collapse = " ")
  }
  fill_values <- c(line_colors, open = "white")

  # A D study with n' = Inf on the horizontal axis is the limit of its line,
  # drawn as a thin horizontal line.
  plot_data$limit <- is.infinite(plot_data$size)
  limit_data <- plot_data[plot_data$limit, , drop = FALSE]
  if (nrow(limit_data) > 0L) {
    caption <- paste(
      c("Thin horizontal lines are the limits as the number of conditions grows.", caption),
      collapse = " "
    )
  }

  plot_object <- ggplot2::ggplot(
    plot_data[!plot_data$limit, , drop = FALSE],
    ggplot2::aes(
      x = .data$size, y = .data$estimate, group = .data$line, colour = .data$line
    )
  )
  if (nrow(limit_data) > 0L) {
    plot_object <- plot_object +
      ggplot2::geom_hline(
        data = limit_data,
        ggplot2::aes(
          yintercept = .data$estimate, colour = .data$line, linetype = .data$line
        ),
        linewidth = 0.3
      )
  }
  has_target <- !is.null(selection$target)
  if (has_target) {
    plot_object <- plot_object +
      ggplot2::geom_hline(
        yintercept = selection$target, linetype = "dashed",
        colour = "grey45", linewidth = 0.4
      )
  }
  # Each line has its own color, line type, and point shape, in one legend.
  plot_object <- plot_object +
    ggplot2::geom_line(ggplot2::aes(linetype = .data$line), linewidth = 0.65) +
    ggplot2::geom_point(
      ggplot2::aes(shape = .data$line, fill = .data$point_fill),
      size = 2.5, stroke = 0.8
    ) +
    ggplot2::scale_colour_manual(values = line_colors) +
    ggplot2::scale_linetype_manual(values = rep_len(.line_types, n_lines)) +
    ggplot2::scale_shape_manual(values = rep_len(.point_shapes, n_lines)) +
    ggplot2::scale_fill_manual(
      values = fill_values, limits = names(fill_values), breaks = line_levels
    ) +
    ggplot2::scale_x_continuous(
      breaks = sort(unique(plot_data$size[!plot_data$limit]))
    ) +
    ggplot2::labs(
      x = x_label, y = .quantity_label(quantity), caption = caption,
      colour = legend_title, linetype = legend_title, shape = legend_title,
      fill = legend_title
    )
  if (has_target) {
    plot_object <- plot_object + .target_label(selection, plot_data$estimate)
  }
  if (nlevels(plot_data$panel) > 1L) {
    plot_object <- plot_object + ggplot2::facet_wrap(ggplot2::vars(.data$panel))
  }
  plot_object <- plot_object + .plot_theme()
  if (is.null(by)) {
    plot_object <- plot_object + ggplot2::theme(legend.position = "none")
  }
  return(plot_object)
}

# What the filled points of a selection are.
.filled_note <- function(selection) {
  if (is.null(selection$target)) {
    return("Filled points are within the budget.")
  }
  if (is.null(selection$budget)) {
    return("Filled points meet the target.")
  }
  return("Filled points meet the target within the budget.")
}

# The label of the horizontal line at the target of a selection, at the right
# end of the line. A coefficient rises with the sizes and the cost, which
# leaves the space below the line, and an error SD falls, which leaves that
# above it. A label at the edge of the panel is on the other side.
.target_label <- function(selection, estimates) {
  error_sd <- selection$coefficient %in% c("delta", "Delta")
  plotted_range <- range(c(estimates, selection$target))
  margin <- 0.1 * diff(plotted_range)
  at_bottom <- selection$target < plotted_range[1] + margin
  at_top <- selection$target > plotted_range[2] - margin
  vjust <- 1.5
  if (at_bottom || (error_sd && !at_top)) {
    vjust <- -0.7
  }
  target_value <- format(selection$target, trim = TRUE, nsmall = 2)
  target_label <- paste0(
    '"Target"~', .quantity_text[[selection$coefficient]], '=="', target_value, '"'
  )
  label_layer <- ggplot2::annotate(
    "text", x = Inf, y = selection$target, label = target_label, parse = TRUE,
    hjust = 1.05, vjust = vjust, size = 3.5, family = "Helvetica", colour = .text_color
  )
  return(label_layer)
}

# The estimate of each D study with the bounds of its interval. Without
# draws, the interval is the normal interval of the SE, within the range of the
# quantity; the SE of an error SD is that of its variance over twice the SD.
.estimate_intervals <- function(comparison, quantity) {
  scenarios <- comparison$scenarios
  error_sd <- quantity %in% c("delta", "Delta")
  estimate <- .scenario_estimates(comparison, quantity)
  if (is.null(comparison$coefficient_draws)) {
    standard_error <- scenarios[[paste0("se_", quantity)]]
    if (error_sd) {
      standard_error <- standard_error / (2 * estimate)
    }
    half_width <- qnorm(0.975) * standard_error
    lower <- pmax(estimate - half_width, 0)
    upper <- pmin(estimate + half_width, if (error_sd) Inf else 1)
    return(data.frame(estimate = estimate, lower = lower, upper = upper))
  }
  result <- data.frame(estimate = estimate, lower = NA_real_, upper = NA_real_)
  for (i in which(scenarios$status != "error")) {
    draws <- comparison$coefficient_draws[[i]][, quantity]
    draws <- draws[!is.na(draws)]
    if (error_sd) {
      draws <- sqrt(draws)
    }
    result[i, c("lower", "upper")] <- .draw_intervals(cbind(draws), comparison$level)
  }
  return(result)
}

# The difference of each D study from its reference with the bounds of its
# interval.
.difference_intervals <- function(comparison, quantity, reference) {
  differences <- .add_differences(
    comparison$scenarios, comparison, reference, quantity, suffix = "plotted"
  )
  estimate <- differences$diff_plotted
  if (is.null(comparison$coefficient_draws)) {
    half_width <- qnorm(0.975) * differences$se_diff_plotted
    lower <- estimate - half_width
    upper <- estimate + half_width
  } else {
    lower <- differences$lower_diff_plotted
    upper <- differences$upper_diff_plotted
  }
  return(data.frame(estimate = estimate, lower = lower, upper = upper))
}

# The estimates with their intervals, one D study in each row, beside their
# differences from the reference or, with a budget, from the best design
# within it.
.plot_comparison_intervals <- function(comparison, quantity, labels, selection, caption) {
  scenarios <- comparison$scenarios
  reference <- comparison$reference
  if (!is.null(selection$best)) {
    reference <- selection$best
  }
  panels <- .quantity_text[[quantity]]
  intervals <- .estimate_intervals(comparison, quantity)
  panel <- rep(panels, nrow(scenarios))
  has_reference <- !is.null(reference)
  if (has_reference) {
    difference_label <- "Difference from its reference"
    if (length(unique(reference)) == 1L) {
      difference_label <- paste("Difference from", labels$labels[[reference[1]]])
    }
    # A quoted string is text in plotmath.
    panels <- c(panels, deparse(difference_label))
    intervals <- rbind(intervals, .difference_intervals(comparison, quantity, reference))
    panel <- rep(panels, each = nrow(scenarios))
  }
  plot_data <- data.frame(
    scenario = scenarios$scenario,
    design = factor(scenarios$scenario, levels = rev(scenarios$scenario)),
    panel = factor(panel, levels = panels),
    intervals,
    filled = TRUE
  )
  interval_note <- "Lines are 95% intervals."
  if (!is.null(comparison$coefficient_draws)) {
    interval_note <- paste0("Lines are ", 100 * comparison$level, "% credible intervals.")
  }
  if (!is.null(selection$target)) {
    target_value <- format(selection$target, trim = TRUE, nsmall = 2)
    interval_note <- paste0(interval_note, " Dashed line: target, ", target_value, ".")
  }
  notes <- interval_note
  if (!is.null(selection)) {
    plot_data$filled <- plot_data$scenario %in% selection$designs$scenario
    notes <- c(notes, .filled_note(selection))
  }
  caption <- paste(c(notes, caption), collapse = "\n")
  plot_data <- plot_data[is.finite(plot_data$estimate), , drop = FALSE]
  with_interval <- is.finite(plot_data$lower) & is.finite(plot_data$upper)
  design_labels <- labels$labels
  names(design_labels) <- scenarios$scenario

  plot_object <- ggplot2::ggplot(
    plot_data, ggplot2::aes(x = .data$estimate, y = .data$design)
  )
  if (has_reference) {
    zero_line <- data.frame(panel = factor(panels[2], levels = panels), value = 0)
    plot_object <- plot_object + ggplot2::geom_vline(
      data = zero_line, ggplot2::aes(xintercept = .data$value),
      colour = "grey45", linewidth = 0.4
    )
  }
  if (!is.null(selection$target)) {
    target_line <- data.frame(
      panel = factor(panels[1], levels = panels), value = selection$target
    )
    plot_object <- plot_object + ggplot2::geom_vline(
      data = target_line, ggplot2::aes(xintercept = .data$value),
      linetype = "dashed", colour = "grey45", linewidth = 0.4
    )
  }
  plot_object <- plot_object +
    ggplot2::geom_linerange(
      data = plot_data[with_interval, , drop = FALSE],
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
      colour = .estimate_color, linewidth = 0.65
    ) +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data$filled),
      shape = 21, size = 2.5, stroke = 0.8, colour = .estimate_color
    ) +
    ggplot2::scale_fill_manual(
      values = c("TRUE" = .estimate_color, "FALSE" = "white"), guide = "none"
    ) +
    ggplot2::scale_y_discrete(labels = design_labels) +
    ggplot2::labs(
      x = if (has_reference) NULL else .quantity_label(quantity),
      y = labels$title, caption = caption
    ) +
    .plot_theme() +
    .row_theme()
  if (has_reference) {
    # The strips below the panels are the titles of their axes.
    plot_object <- plot_object +
      ggplot2::facet_wrap(
        ggplot2::vars(.data$panel), scales = "free_x", strip.position = "bottom",
        labeller = ggplot2::label_parsed
      ) +
      ggplot2::theme(
        strip.placement = "outside",
        strip.text = ggplot2::element_text(size = ggplot2::rel(1)),
        panel.spacing.x = ggplot2::unit(0.7, "cm")
      )
  }
  return(plot_object)
}

# Vertical grid lines for plots with a D study or component in each row.
.row_theme <- function() {
  row_theme <- ggplot2::theme(
    panel.grid.major.x = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.major.y = ggplot2::element_blank()
  )
  return(row_theme)
}

# The estimates against the cost, with a step line through the efficient
# designs: the best estimate at or below each cost.
.plot_comparison_cost <- function(comparison, quantity, labels, selection, caption) {
  scenarios <- comparison$scenarios
  if (!("cost" %in% names(scenarios))) {
    stop(
      "type = \"cost\" needs a comparison with a cost: give cost to the function ",
      "that made the comparison.",
      call. = FALSE
    )
  }
  estimates <- .scenario_estimates(comparison, quantity)
  error_sd <- quantity %in% c("delta", "Delta")
  merit <- if (error_sd) -estimates else estimates
  is_design <- is.finite(estimates) & is.finite(scenarios$cost) & !.is_limit(comparison)
  plot_data <- data.frame(
    scenario = scenarios$scenario,
    cost = scenarios$cost,
    estimate = estimates,
    efficient = .efficient_designs(merit, scenarios$cost, which(is_design)),
    label = labels$labels
  )
  plot_data <- plot_data[is_design, , drop = FALSE]
  efficient_data <- plot_data[plot_data$efficient, , drop = FALSE]
  efficient_data <- efficient_data[order(efficient_data$cost), , drop = FALSE]

  notes <- "Filled points are efficient designs."
  if (!is.null(selection$budget)) {
    budget_value <- format(selection$budget, trim = TRUE)
    notes <- c(notes, paste0("Dotted line: budget, ", budget_value, "."))
  }
  caption <- paste(c(notes, caption), collapse = " ")

  plot_object <- ggplot2::ggplot(
    plot_data, ggplot2::aes(x = .data$cost, y = .data$estimate)
  )
  if (!is.null(selection$target)) {
    plot_object <- plot_object +
      ggplot2::geom_hline(
        yintercept = selection$target, linetype = "dashed",
        colour = "grey45", linewidth = 0.4
      ) +
      .target_label(selection, plot_data$estimate)
  }
  if (!is.null(selection$budget)) {
    plot_object <- plot_object + ggplot2::geom_vline(
      xintercept = selection$budget, linetype = "dotted",
      colour = "grey45", linewidth = 0.4
    )
  }
  if (nrow(efficient_data) > 1L) {
    plot_object <- plot_object + ggplot2::geom_step(
      data = efficient_data, colour = .estimate_color, linewidth = 0.5
    )
  }
  # The labels are on the side of the line without designs.
  plot_object <- plot_object +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data$efficient),
      shape = 21, size = 2.5, stroke = 0.8, colour = .estimate_color
    ) +
    ggplot2::geom_text(
      data = efficient_data, ggplot2::aes(label = .data$label),
      hjust = 1.1, vjust = if (error_sd) 1.6 else -0.6, size = 3.2,
      check_overlap = TRUE, family = "Helvetica", colour = .text_color
    ) +
    ggplot2::scale_fill_manual(
      values = c("TRUE" = .estimate_color, "FALSE" = "white"), guide = "none"
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.1, 0.05))) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = if (error_sd) c(0.1, 0.05) else c(0.05, 0.1))
    ) +
    ggplot2::labs(x = "Cost", y = .quantity_label(quantity), caption = caption) +
    .plot_theme()
  return(plot_object)
}

.plot_d_study <- function(coefficient_results, error_sources, family) {
  quantities <- c("G", "Phi")
  rows <- match(quantities, coefficient_results$quantity)
  bars <- data.frame(
    bar = 1:2,
    label = c("Relative error", "Absolute error"),
    quantity = quantities,
    coefficient = coefficient_results$estimate[rows]
  )
  sources <- rbind(data.frame(bar = 1L, error_sources), data.frame(bar = 2L, error_sources))
  caption <- NULL
  if (.latent_response(family)) {
    caption <- "Logistic latent response scale."
  }
  plot_object <- .plot_composition(bars, sources, y_label = NULL, caption = caption)
  return(plot_object)
}

.plot_comparison_composition <- function(comparison, quantity, labels, caption) {
  if (!(quantity %in% c("G", "Phi"))) {
    stop("type = \"composition\" needs quantity = \"G\" or \"Phi\".", call. = FALSE)
  }
  scenarios <- comparison$scenarios
  bars <- data.frame(
    bar = scenarios$scenario, label = labels$labels, quantity = quantity,
    coefficient = scenarios[[quantity]]
  )
  bars <- bars[is.finite(bars$coefficient), , drop = FALSE]
  sources <- comparison$error_sources
  names(sources)[names(sources) == "scenario"] <- "bar"
  plot_object <- .plot_composition(bars, sources, y_label = labels$title, caption = caption)
  return(plot_object)
}

# A bar for each row of `bars`, from its universe score to its error sources.
# The sources of relative error come first, in the order of the D-study
# table with the residual last, and those of absolute error alone follow, so
# that a source has the same color for G and for Phi. `sources` holds the part
# of each source in `delta` and `Delta` of each bar.
.plot_composition <- function(bars, sources, y_label, caption) {
  labels <- unique(sources$effect_label)
  sum_of <- function(values) {
    return(vapply(
      labels, function(label) sum(values[sources$effect_label == label]), numeric(1)
    ))
  }
  relative <- labels[sum_of(sources$delta) > 0]
  absolute <- setdiff(labels[sum_of(sources$Delta) > 0], relative)
  first_bar <- sources$effect_label[sources$bar == bars$bar[1]]
  residual <- intersect(first_bar[length(first_bar)], relative)
  colored <- c(setdiff(relative, residual), absolute)
  n_colors <- length(.source_colors)
  if (length(colored) > n_colors) {
    largest <- order(sum_of(sources$Delta)[colored], decreasing = TRUE)
    small <- colored[-largest[seq_len(n_colors - 1L)]]
    sources$effect_label[sources$effect_label %in% small] <- "Other sources"
    relative <- setdiff(relative, small)
    absolute <- c(setdiff(absolute, small), "Other sources")
    colored <- c(setdiff(relative, residual), absolute)
  }
  source_levels <- c("Universe score", setdiff(relative, residual), residual, absolute)
  colors <- rep(.component_colors[["Residual"]], length(source_levels))
  names(colors) <- source_levels
  colors["Universe score"] <- .estimate_color
  colors[colored] <- .source_colors[seq_along(colored)]

  # The universe score has the share G or Phi, and the sources divide the rest
  # in proportion to their parts in the error variance.
  rows <- vector("list", nrow(bars))
  for (i in seq_len(nrow(bars))) {
    error <- if (bars$quantity[i] == "G") "delta" else "Delta"
    in_bar <- sources[sources$bar == bars$bar[i], , drop = FALSE]
    parts <- vapply(
      source_levels[-1], function(level) sum(in_bar[[error]][in_bar$effect_label == level]),
      numeric(1)
    )
    if (sum(parts) > 0) {
      parts <- parts / sum(parts)
    }
    rows[[i]] <- data.frame(
      bar = bars$bar[i],
      source = source_levels,
      percent = 100 * c(bars$coefficient[i], (1 - bars$coefficient[i]) * parts),
      row.names = NULL
    )
  }
  plot_data <- do.call(rbind, rows)
  plot_data$bar <- factor(plot_data$bar, levels = rev(bars$bar))
  plot_data$source <- factor(plot_data$source, levels = source_levels)
  bar_labels <- bars$label
  names(bar_labels) <- bars$bar
  # The legend has the sources in the plotted bars: for G, those of relative
  # error.
  shown <- source_levels %in% plot_data$source[plot_data$percent > 0]
  # The coefficient is written at the end of its share, or from the left edge
  # of the bar when the share is narrower than the text.
  coefficient_data <- data.frame(
    bar = factor(bars$bar, levels = rev(bars$bar)),
    percent = pmax(100 * bars$coefficient - 1, 14),
    label = paste0(.quantity_text[bars$quantity], ' == "', sprintf("%.2f", bars$coefficient), '"')
  )

  plot_object <- ggplot2::ggplot(
    plot_data, ggplot2::aes(x = .data$percent, y = .data$bar)
  ) +
    ggplot2::geom_col(
      ggplot2::aes(fill = .data$source),
      position = ggplot2::position_stack(reverse = TRUE),
      width = 0.7, colour = "white", linewidth = 0.4
    ) +
    ggplot2::geom_text(
      data = coefficient_data, ggplot2::aes(label = .data$label), parse = TRUE,
      hjust = 1, size = 3.5, family = "Helvetica", colour = "white"
    ) +
    ggplot2::scale_fill_manual(values = colors, breaks = source_levels[shown]) +
    ggplot2::guides(fill = ggplot2::guide_legend(byrow = TRUE)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::scale_y_discrete(labels = bar_labels) +
    ggplot2::labs(
      x = "Percent of universe score and error variance", y = y_label, fill = NULL,
      caption = caption
    ) +
    .plot_theme() +
    .row_theme() +
    .top_legend_theme()
  return(plot_object)
}

.top_legend_theme <- function() {
  legend_theme <- ggplot2::theme(
    legend.position = "top",
    legend.justification = "left",
    legend.key.size = ggplot2::unit(0.35, "cm")
  )
  return(legend_theme)
}

# The conditional SEMs against the mean scores, with the fitted SEM as a curve
# and the overall SEM as a dashed line.
.plot_conditional_sem <- function(x, quantity) {
  results <- x$results
  is_plotted <- !is.na(results[[paste0("sem_", quantity)]])
  if (!any(is_plotted)) {
    stop("There is no conditional SEM for quantity = \"", quantity, "\".", call. = FALSE)
  }
  plot_data <- data.frame(
    level = results$level[is_plotted],
    mean_score = results$mean_score[is_plotted],
    sem = results[[paste0("sem_", quantity)]][is_plotted]
  )
  overall_sem <- sqrt(x$overall[[quantity]])
  caption <- paste0("Dashed line: overall SEM, ", format(overall_sem, digits = 3), ".")

  plot_object <- ggplot2::ggplot(
    plot_data, ggplot2::aes(x = .data$mean_score, y = .data$sem)
  ) +
    ggplot2::geom_hline(
      yintercept = overall_sem, linetype = "dashed", colour = "grey45", linewidth = 0.4
    )
  coefficients <- x$quadratic[quantity, ]
  if (!anyNA(coefficients)) {
    # The curve ends where the fitted error variance falls below zero.
    grid <- seq(min(results$mean_score), max(results$mean_score), length.out = 200)
    curve_data <- data.frame(
      mean_score = grid, sem = .error_sd(.quadratic_values(coefficients, grid))
    )
    curve_data <- curve_data[!is.na(curve_data$sem), ]
    plot_object <- plot_object +
      ggplot2::geom_line(data = curve_data, colour = .estimate_color, linewidth = 0.65)
    caption <- paste("Curve: root of the quadratic fitted to the error variances.", caption)
  }
  n_without <- sum(!is_plotted)
  if (n_without > 0) {
    caption <- paste0(caption, "\nNot shown, with no SEM: ", n_without, ".")
  }

  # Transparent points show where many levels coincide.
  point_alpha <- if (nrow(plot_data) > 100) 0.35 else 0.8
  y_label <- switch(
    quantity,
    Delta = bquote("Absolute SEM, " * sigma(Delta[.(x$object_of_measurement)])),
    delta = bquote("Relative SEM, " * sigma(delta[.(x$object_of_measurement)]))
  )
  plot_object <- plot_object +
    ggplot2::geom_point(colour = .estimate_color, alpha = point_alpha, size = 2) +
    ggplot2::scale_y_continuous(limits = c(0, NA)) +
    ggplot2::labs(x = "Mean score", y = y_label, caption = caption) +
    .plot_theme()
  return(plot_object)
}
