#' Plot G-Study Variance Components
#'
#' Plots each variance component of a G study as a bar of its percent of
#' their sum, labeled with that percent. The components are listed from the
#' top in the order of the G-study table.
#'
#' The colors of the bars distinguish main effects, interactions, and the
#' residual, which is the last component. A nested effect has the type of its
#' facets before the colon: r:t is a main effect, and pi:h is an interaction.
#'
#' Components of dichotomous and ordinal scores are in squared logits and
#' include the fixed residual pi^2 / 3 of the logistic latent response.
#'
#' @param x The object returned by [g_study()], or by [g_study_general()]
#'   without `variables`.
#' @param ... Not used.
#'
#' @returns A ggplot object, whose `data` holds the estimates, their
#'   percents, and their types.
#'
#' @examples
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' plot(g_pio)
#'
#' @export
plot.g_study_general <- function(x, ...) {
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
#' Plots an estimated coefficient or error SD of each D study in a
#' comparison as lines.
#'
#' When the D studies cross the sizes of the facets whose sizes vary, as a
#' list of `d_sizes` does, the estimates are plotted against the sizes of
#' `facet`, with a line for each size of `by`, from light to dark blue as the
#' size increases and each with its own line type and point shape, and a
#' panel for each combination of sizes of the other facets. Otherwise one
#' line joins the D studies in their order, each labeled with its sizes. With
#' variables, the plot shows the composite. A D study with `Inf` for `facet`
#' is the limit of its line and is drawn as a thin horizontal line.
#'
#' For `quantity = "delta"` or `"Delta"`, the plot shows the SD of relative
#' or absolute error, sigma(delta) or sigma(Delta), in the units of the
#' scores.
#'
#' For a selection from [find_d_designs()], the plot shows the selected
#' coefficient or error SD with the target as a labeled dashed line and filled
#' points for the D studies that meet it and are within the budget.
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
#' @param ... Not used.
#'
#' @returns A ggplot object, whose `data` holds the plotted estimates.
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
#'
#' selection <- find_d_designs(comparison, coefficient = "G", target = 0.8)
#' plot(selection)
#'
#' @export
plot.d_study_comparison_general <- function(x, quantity = "G", facet = NULL, by = NULL,
                                            ...) {
  plot_object <- .plot_comparison(x, quantity, facet, by, selection = NULL)
  return(plot_object)
}

#' @rdname plot.d_study_comparison_general
#' @export
plot.d_study_comparison <- function(x, quantity = "G", facet = NULL, by = NULL, ...) {
  plot_object <- .plot_comparison(x, quantity, facet, by, selection = NULL)
  return(plot_object)
}

#' @rdname plot.d_study_comparison_general
#' @export
plot.d_study_selection <- function(x, facet = NULL, by = NULL, ...) {
  plot_object <- .plot_comparison(
    x$comparison, x$coefficient, facet, by, selection = x
  )
  return(plot_object)
}

# Blue and red-brown from the vik color map (Crameri, 2018), with grey for the
# residual.
.estimate_color <- "#276DA0"
.component_colors <- c(
  "Main effect" = .estimate_color, "Interaction" = "#A84B31", "Residual" = "#B0B0B0"
)

# Dark grey for the axis text, the labels in the plot, and the caption.
.text_color <- "grey15"

# Blues from light to dark for lines of increasing sizes, with the bars' blue
# for a single line.
.line_colors <- function(n_lines) {
  if (n_lines == 1L) {
    return(.estimate_color)
  }
  ramp <- colorRampPalette(c("#6397B9", "#276DA0", "#144080"))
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
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 11),
      legend.position = "top",
      legend.justification = "left",
      legend.key.size = ggplot2::unit(0.35, "cm")
    )
  return(plot_object)
}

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

# n' of several facets, separated by commas.
.size_labels <- function(columns, facet_columns) {
  labels <- lapply(columns, .size_label, facet_columns = facet_columns)
  combined <- Reduce(function(left, right) bquote(.(left) * ", " * .(right)), labels)
  return(combined)
}

.quantity_label <- function(quantity) {
  labels <- list(
    G = "G",
    Phi = expression(Phi),
    EAP = "EAP reliability",
    Phi_lambda = expression(Phi(lambda)),
    delta = expression(sigma(delta)),
    Delta = expression(sigma(Delta))
  )
  return(labels[[quantity]])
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

.plot_comparison <- function(comparison, quantity, facet, by, selection) {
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
  if (!crossed && (!is.null(facet) || !is.null(by))) {
    stop(
      "facet and by need D studies that cross the sizes of the facets whose ",
      "sizes vary, as a list of d_sizes does.",
      call. = FALSE
    )
  }

  plot_data <- .comparison_estimates(comparison, quantity, selection)
  facet_columns <- comparison$facet_columns

  if (crossed) {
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
    breaks <- sort(unique(plot_data$size[is.finite(plot_data$size)]))
    break_labels <- breaks
    x_label <- .size_label(facet, facet_columns)
  } else {
    # Each D study at its position in the comparison, labeled with the sizes
    # that vary.
    label_columns <- varying
    if (length(label_columns) == 0L) {
      label_columns <- size_columns
    }
    panel_columns <- character(0)
    plot_data$size <- match(plot_data$scenario, scenarios$scenario)
    breaks <- plot_data$size
    break_labels <- do.call(paste, c(plot_data[label_columns], sep = ", "))
    x_label <- NULL
    if (!identical(label_columns, "set")) {
      x_label <- .size_labels(setdiff(label_columns, "set"), facet_columns)
    }
  }
  plot_data$panel <- .panel_labels(plot_data, panel_columns, facet_columns)

  caption <- NULL
  if (.latent_response(comparison$family)) {
    caption <- "Logistic latent response scale."
  }
  plot_object <- .plot_comparison_lines(
    plot_data, quantity, by, facet_columns, breaks, break_labels, x_label,
    selection, caption
  )
  return(plot_object)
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

.plot_comparison_lines <- function(plot_data, quantity, by, facet_columns, breaks,
                                   break_labels, x_label, selection, caption) {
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
    filled_note <- "Filled points meet the target."
    if (is.null(selection$target)) {
      filled_note <- "Filled points are within the budget."
    } else if (!is.null(selection$budget)) {
      filled_note <- "Filled points meet the target within the budget."
    }
    caption <- paste(c(filled_note, caption), collapse = " ")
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
    ggplot2::scale_x_continuous(breaks = breaks, labels = break_labels) +
    ggplot2::labs(
      x = x_label, y = .quantity_label(quantity), caption = caption,
      colour = legend_title, linetype = legend_title, shape = legend_title,
      fill = legend_title
    )
  if (has_target) {
    target_quantity <- switch(
      quantity,
      Phi = "Phi", EAP = '"EAP reliability"', Phi_lambda = "Phi(lambda)",
      delta = "sigma(delta)", Delta = "sigma(Delta)", "G"
    )
    target_value <- format(selection$target, trim = TRUE, nsmall = 2)
    target_label <- paste0('"Target"~', target_quantity, '=="', target_value, '"')
    # Place the label toward the panel interior, including targets above or
    # below every candidate estimate.
    plotted_range <- range(c(plot_data$estimate, selection$target))
    target_vjust <- -0.7
    if (selection$target > mean(plotted_range)) {
      target_vjust <- 1.5
    }
    plot_object <- plot_object + ggplot2::annotate(
      "text", x = -Inf, y = selection$target, label = target_label,
      parse = TRUE, hjust = -0.05, vjust = target_vjust, size = 3.5,
      family = "Helvetica", colour = .text_color
    )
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
