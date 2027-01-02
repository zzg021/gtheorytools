# plot(): the plotted data are the percents of the G-study components, the
# estimates and intervals of the compared D studies, or the shares of their
# error sources, and each plot draws without warnings.

layer_index <- function(plot_object, geom_class) {
  is_geom <- vapply(
    plot_object$layers, function(layer) inherits(layer$geom, geom_class), logical(1)
  )
  return(which(is_geom))
}

g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
comparison_pio <- compare_d_studies_general(
  g_pio, "p", c(i = Inf, o = Inf), list(i = c(4, 8, 16), o = c(1, 2))
)

test_that("A G-study plot has a bar for the percent of each component", {
  plot_object <- plot(g_pio)
  estimate <- g_pio$variance_components$variance_estimate
  percent <- 100 * estimate / sum(estimate)
  expect_equal(plot_object$data$estimate, estimate)
  expect_equal(plot_object$data$percent, percent)

  # The components are listed from the top in the order of the table, each
  # bar labeled with its percent.
  bar <- ggplot2::layer_data(plot_object, 1)
  expect_equal(bar$xmax, percent)
  expect_equal(bar$y, 7:1)
  types <- rep(c("Main effect", "Interaction", "Residual"), c(3, 3, 1))
  expect_equal(as.character(plot_object$data$type), types)
  text <- ggplot2::layer_data(plot_object, 2)
  expect_equal(text$label[c(1, 7)], c("20.0%", "33.8%"))
  expect_draws(plot_object)

  # The facets before the colon determine the type of a nested effect.
  g_nested <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  expect_equal(
    as.character(plot(g_nested)$data$type),
    rep(c("Main effect", "Interaction", "Residual"), c(3, 1, 1))
  )

  # Effects of fixed facets have no component; the logistic residual is one.
  g_fixed <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", fixed = "t")
  expect_equal(nrow(plot(g_fixed)$data), 4L)
  g_logit <- g_study_general(
    brennan_p_x_i_missing, design = "p x i", family = "binomial", method = "ml"
  )
  plot_logit <- plot(g_logit)
  expect_equal(plot_logit$data$estimate[3], pi^2 / 3)
  expect_equal(levels(plot_logit$data$type), c("Main effect", "Residual"))
  expect_draws(plot_logit)
})

test_that("The measures of each facet are sorted in its panel with their intervals", {
  g_logit <- g_study_general(
    brennan_p_x_i, design = "p x i", family = "binomial", method = "ml"
  )
  plot_object <- plot(g_logit, type = "measures")
  plotted <- plot_object$data
  measures <- g_logit$measures
  expect_equal(plotted$measure, sort(measures$measure))
  rows <- match(
    paste(plotted$effect, plotted$level), paste(measures$effect, measures$level)
  )
  expect_equal(plotted$measure, measures$measure[rows])
  expect_equal(
    plotted$upper - plotted$measure, qnorm(0.975) * measures$standard_error[rows]
  )
  expect_equal(plotted$measure - plotted$lower, plotted$upper - plotted$measure)
  expect_draws(plot_object)

  # Each panel names its own levels, from the lowest measure at the bottom.
  built <- ggplot2::ggplot_build(plot_object)
  items <- measures[measures$effect == "i", ]
  axis <- built$layout$panel_params[[2]]$y
  expect_equal(unname(axis$get_labels()), items$level[order(items$measure)])
  expect_equal(unique(plot(g_logit, type = "measures", effects = "i")$data$effect), "i")

  # A facet with many levels has no names on the axis.
  many <- g_logit
  many$measures <- rbind(
    measures[measures$effect == "i", ],
    data.frame(
      effect = "p", effect_label = "p", level = as.character(1:31),
      measure = seq(-3, 3, length.out = 31), standard_error = 1
    )
  )
  plot_many <- plot(many, type = "measures")
  axis <- ggplot2::ggplot_build(plot_many)$layout$panel_params[[2]]$y
  expect_length(axis$get_labels(), 0L)
  expect_draws(plot_many)

  # The credible intervals are those of the table.
  g_draws <- g_logit
  g_draws$bayes_settings <- list(level = 0.9)
  g_draws$measures$lower <- measures$measure - 1
  g_draws$measures$upper <- measures$measure + 2
  plotted <- plot(g_draws, type = "measures")$data
  expect_equal(plotted$upper - plotted$lower, rep(3, nrow(plotted)))
})

test_that("A comparison plot has each D study on its facet sizes", {
  scenarios <- comparison_pio$scenarios
  plot_object <- plot(comparison_pio)
  expect_equal(plot_object$data$size, scenarios$i)
  expect_equal(as.numeric(as.character(plot_object$data$line)), scenarios$o)
  expect_equal(plot_object$data$estimate, scenarios$G)
  expect_draws(plot_object)

  plot_delta <- plot(comparison_pio, quantity = "delta", facet = "o", by = "i")
  expect_equal(plot_delta$data$size, scenarios$o)
  expect_equal(plot_delta$data$estimate, sqrt(scenarios$delta))
  expect_draws(plot_delta)
})

test_that("With variables, a comparison plot shows the composite", {
  g_v <- g_study_general(
    brennan_p_x_i_x_v, design = "p x i x v", variables = "v", method = "anova"
  )
  comparison_v <- compare_d_studies_general(
    g_v, "p", c(i = Inf), list(i = c(3, 6, 12))
  )
  plot_object <- plot(comparison_v)
  expect_equal(plot_object$data$size, c(3, 6, 12))
  expect_equal(plot_object$data$estimate, comparison_v$scenarios$G)
  expect_equal(nlevels(plot_object$data$panel), 1L)
  expect_draws(plot_object)
})

test_that("A selection plot marks the target and the D studies that meet it", {
  selection <- find_d_designs(comparison_pio, coefficient = "Phi", target = 0.7)
  plot_object <- plot(selection)
  expect_equal(plot_object$data$estimate, comparison_pio$scenarios$Phi)
  expect_equal(plot_object$data$meets_target == "Yes", selection$meets_target)
  target_layer <- layer_index(plot_object, "GeomHline")
  expect_equal(ggplot2::layer_data(plot_object, target_layer)$yintercept, 0.7)
  # The points of D studies that meet the target are filled.
  point_data <- ggplot2::layer_data(plot_object, layer_index(plot_object, "GeomPoint"))
  expect_equal(point_data$fill == point_data$colour, selection$meets_target)
  expect_equal(point_data$fill[!selection$meets_target], rep("white", sum(!selection$meets_target)))
  expect_draws(plot_object)

  # A largest error SD is plotted on the scale of the scores.
  selection <- find_d_designs(comparison_pio, coefficient = "Delta", target = 0.6)
  plot_object <- plot(selection)
  expect_equal(plot_object$data$estimate, sqrt(comparison_pio$scenarios$Delta))
  expect_equal(plot_object$data$meets_target == "Yes", selection$meets_target)
  expect_draws(plot_object)
})

test_that("A selection by budget fills the points of the D studies within it", {
  comparison <- compare_d_studies_general(
    g_pio, "p", c(i = Inf, o = Inf), list(i = c(4, 8, 16), o = c(1, 2)),
    cost = ~ 10 * o + i * o
  )
  selection <- find_d_designs(comparison, coefficient = "G", budget = 30)
  plot_object <- plot(selection)
  expect_length(layer_index(plot_object, "GeomHline"), 0L)
  point_data <- ggplot2::layer_data(plot_object, layer_index(plot_object, "GeomPoint"))
  expect_equal(point_data$fill == point_data$colour, selection$within_budget)
  expect_draws(plot_object)
})

test_that("A limit on the horizontal axis is drawn as a horizontal line", {
  comparison <- compare_d_studies_general(
    g_pio, "p", c(i = Inf, o = Inf), list(i = c(4, 8, Inf), o = c(1, 2))
  )
  plot_object <- plot(comparison)
  scenarios <- comparison$scenarios
  expect_equal(plot_object$data$estimate, scenarios$G[is.finite(scenarios$i)])
  limit_data <- ggplot2::layer_data(plot_object, layer_index(plot_object, "GeomHline"))
  expect_equal(limit_data$yintercept, scenarios$G[scenarios$i == Inf])
  expect_draws(plot_object)

  # A limit on the grouping facet is never a selected design.
  selection <- find_d_designs(comparison, "G", target = 0)
  plotted <- plot(selection, facet = "o", by = "i")$data
  expect_equal(plotted$selected, is.finite(plotted$i))
})

g_prt <- g_study(
  brennan_p_x_r_in_t, p = "p", f1 = "t", f2 = "r", design = "partially_nested"
)
comparison_prt <- compare_d_studies(
  g_prt,
  universe_sizes = c(F1 = Inf, F2 = Inf),
  d_sizes = data.frame(F1 = 1:6, F2 = c(12, 6, 4, 3, 2, 2)),
  reference = 3,
  cost = ~ 5 * F1 + F1 * F2
)

test_that("D studies whose sizes do not cross are plotted with their intervals", {
  scenarios <- comparison_prt$scenarios
  plot_object <- plot(comparison_prt)
  plotted <- plot_object$data
  expect_equal(plotted$estimate, c(scenarios$G, scenarios$diff_G))
  se <- c(scenarios$se_G, scenarios$se_diff_G)
  lower <- plotted$estimate - qnorm(0.975) * se
  upper <- plotted$estimate + qnorm(0.975) * se
  # G is between 0 and 1, and its differences are not bounded.
  lower[1:6] <- pmax(lower[1:6], 0)
  upper[1:6] <- pmin(upper[1:6], 1)
  expect_equal(plotted$lower, lower)
  expect_equal(plotted$upper, upper)
  expect_equal(levels(plotted$panel), c("G", "\"Difference from 3, 4\""))
  expect_equal(
    unname(plot_object$scales$get_scales("y")$labels),
    paste0(1:6, ", ", c(12, 6, 4, 3, 2, 2))
  )
  expect_draws(plot_object)

  # The SE of an error SD is that of the D study.
  plotted <- plot(comparison_prt, quantity = "Delta", type = "intervals")$data[1, ]
  precision <- d_study(
    g_prt, universe_sizes = c(F1 = Inf, F2 = Inf), d_sizes = c(F1 = 1, F2 = 12)
  )$precision_results
  sd_row <- precision[precision$quantity == "sigma(Delta)", ]
  expect_equal(plotted$estimate, sd_row$estimate)
  expect_equal(plotted$upper, sd_row$estimate + qnorm(0.975) * sd_row$standard_error)
})

test_that("The intervals of a selection are against its best affordable design", {
  selection <- find_d_designs(comparison_prt, "G", target = 0.55, budget = 30)
  plot_object <- plot(selection)
  plotted <- plot_object$data
  designs <- selection$designs
  rows <- match(designs$scenario, plotted$scenario[7:12]) + 6
  expect_equal(plotted$estimate[rows], designs$diff_best)
  expect_equal(plotted$filled[1:6], 1:6 %in% designs$scenario)
  target_layer <- layer_index(plot_object, "GeomVline")[2]
  expect_equal(ggplot2::layer_data(plot_object, target_layer)$xintercept, 0.55)
  expect_draws(plot_object)
})

test_that("From posterior draws, the intervals are the credible intervals", {
  comparison <- compare_d_studies_general(
    with_draws(g_pio), "p", c(i = Inf, o = Inf),
    data.frame(i = c(16, 8, 4), o = c(1, 2, 4)), reference = 1
  )
  scenarios <- comparison$scenarios
  plotted <- plot(comparison)$data
  expect_equal(plotted$lower, c(scenarios$lower_G, scenarios$lower_diff_G))
  expect_equal(plotted$upper, c(scenarios$upper_G, scenarios$upper_diff_G))

  # For an error SD, they are those of the root of each draw.
  plotted <- plot(comparison, quantity = "delta")$data
  draws <- sqrt(comparison$coefficient_draws[[2]][, "delta"])
  expect_equal(
    c(plotted$lower[2], plotted$upper[2]), unname(quantile(draws, c(0.1, 0.9)))
  )

  # The universe score has the share of the posterior median of G.
  plotted <- plot(comparison, type = "composition")$data
  expect_equal(plotted$percent[plotted$source == "Universe score"], 100 * scenarios$G)
  expect_equal(unname(c(tapply(plotted$percent, plotted$bar, sum))), rep(100, 3))
})

test_that("For assumed components the lines are the expected precision", {
  sizes <- c(p = 30, i = 5)
  components <- c(p = .5, i = .1, pi = 1)
  planned <- plan_g_study("p x i", sizes, components)
  comparison <- compare_d_studies_general(
    planned, "p", c(i = Inf), list(i = c(5, 10)), reference = 1
  )
  plot_object <- plot(comparison, type = "intervals")
  expect_match(plot_object$labels$caption, "expected precision")
  rows <- plot_object$data[1:2, ]
  expect_equal(rows$upper - rows$estimate, qnorm(.975) * comparison$scenarios$se_G)
  combined <- combine_d_studies(a = comparison, b = comparison)
  expect_match(plot(combined, type = "intervals")$labels$caption, "expected precision")

  published <- g_study_from_summary("p x i", sizes, variance_components = components)
  comparison <- compare_d_studies_general(published, "p", c(i = Inf), list(i = c(5, 10)))
  expect_match(plot(comparison, type = "intervals")$labels$caption, "95% intervals")
})

test_that("The composition has the share of each component in the error variance", {
  # p x i x o with 8 items and 2 occasions: each component over its divisor.
  v <- g_pio$variance_component
  parts <- c(
    v[["p"]], v[["pi"]] / 8, v[["po"]] / 2, v[["pio"]] / 16, v[["i"]] / 8, v[["o"]] / 2,
    v[["io"]] / 16
  )
  d_pio <- d_study_general(g_pio, "p", c(i = Inf, o = Inf), c(i = 8, o = 2))
  plot_object <- plot(d_pio)
  plotted <- plot_object$data
  expect_equal(
    levels(plotted$source),
    c("Universe score", "p x i", "p x o", "p x i x o", "i", "o", "i x o")
  )
  relative <- c(parts[1:4], 0, 0, 0)
  expect_equal(plotted$percent, 100 * c(relative / sum(relative), parts / sum(parts)))
  expect_draws(plot_object)

  plotted <- plot(comparison_pio, quantity = "Phi", type = "composition")$data
  row <- which(comparison_pio$scenarios$i == 8 & comparison_pio$scenarios$o == 2)
  expect_equal(plotted$percent[plotted$bar == row], 100 * parts / sum(parts))

  # With keywords and, of composites, with variables.
  d_prt <- d_study(
    g_prt, universe_sizes = c(F1 = Inf, F2 = Inf), d_sizes = c(F1 = 3, F2 = 4)
  )
  expect_equal(
    plot(d_prt)$data$percent[1:5], plot(comparison_prt, type = "composition")$data$percent[11:15]
  )
  g_v <- g_study_general(
    brennan_p_x_i_x_v, design = "p x i x v", variables = "v", method = "anova"
  )
  d_v <- d_study_general(g_v, "p", c(i = Inf), c(i = 6))
  composite <- d_v$composite_components$estimate
  plotted <- plot(d_v)$data
  expect_equal(plotted$percent[4:6], 100 * composite[c(1, 3, 2)] / sum(composite))
  expect_draws(plot(d_v))
})

test_that("The smallest of many error sources are added up", {
  combined <- combine_d_studies(
    crossed = comparison_pio,
    nested = compare_d_studies_general(
      g_pio, "p", c(i = Inf, o = Inf), list(i = 4, o = 2), d_design = "p x (i:o)"
    )
  )
  plot_object <- plot(combined, quantity = "Phi", type = "composition")
  plotted <- plot_object$data
  expect_equal(nlevels(plotted$source), 7L)
  expect_equal(levels(plotted$source)[7], "Other sources")
  expect_equal(unname(c(tapply(plotted$percent, plotted$bar, sum))), rep(100, 7))
  expect_equal(
    unname(plot_object$scales$get_scales("y")$labels)[c(1, 7)],
    c("crossed: 4, 1", "nested: 4, 2")
  )
  expect_draws(plot_object)
})

test_that("The cost plot joins the efficient designs", {
  selection <- find_d_designs(comparison_prt, "G", target = 0, budget = 100)
  plot_object <- plot(selection, type = "cost")
  expect_equal(plot_object$data$cost, comparison_prt$scenarios$cost)
  expect_equal(plot_object$data$efficient, selection$designs$efficient)
  step <- plot_object$layers[[layer_index(plot_object, "GeomStep")]]$data
  expect_false(is.unsorted(step$cost))
  expect_false(is.unsorted(step$estimate))
  expect_draws(plot_object)

  # Smaller error SDs are better, and limits are not designs.
  comparison <- compare_d_studies_general(
    g_pio, "p", c(i = Inf, o = Inf), list(i = c(4, 8, Inf), o = 1:2), cost = ~ i * o
  )
  plot_object <- plot(comparison, quantity = "Delta", type = "cost")
  expect_equal(plot_object$data$scenario, c(1, 2, 4, 5))
  efficient <- plot_object$data[plot_object$data$efficient, ]
  expect_true(all(diff(efficient$estimate[order(efficient$cost)]) < 0))
  expect_draws(plot_object)
})

test_that("plot() checks its arguments", {
  expect_error(plot(g_pio, type = "measures"), "needs a G study with family")
  g_logit <- g_study_general(
    brennan_p_x_i, design = "p x i", family = "binomial", method = "ml"
  )
  expect_error(plot(g_logit, type = "measures", effects = "r"), "effects must be among")
  expect_error(plot(g_pio, type = "lines"), "type must be one of")
  expect_error(plot(comparison_pio, quantity = "EAP"), "quantity must be one of")
  expect_error(plot(comparison_pio, facet = "p"), "facet must be one of the size columns")
  expect_error(plot(comparison_pio, facet = "i", by = "i"), "must be different")
  expect_error(plot(comparison_prt, facet = "F1"), "cross the sizes")
  expect_error(plot(comparison_pio, type = "bars"), "type must be one of")
  expect_error(plot(comparison_pio, facet = "i", type = "intervals"), "apply to type")
  expect_error(plot(comparison_pio, type = "cost"), "needs a comparison with a cost")
  expect_error(
    plot(comparison_pio, quantity = "delta", type = "composition"), "needs quantity"
  )
})
