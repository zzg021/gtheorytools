# plot(): the plotted data are the percents of the G-study components or the
# estimates of the compared D studies, and each plot draws without warnings.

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

test_that("D studies whose sizes do not cross are joined in their order", {
  g_prt <- g_study(
    brennan_p_x_r_in_t, p = "p", f1 = "t", f2 = "r", design = "partially_nested"
  )
  comparison_prt <- compare_d_studies(
    g_prt,
    universe_sizes = c(F1 = Inf, F2 = Inf),
    d_sizes = data.frame(F1 = 1:6, F2 = c(12, 6, 4, 3, 2, 2))
  )
  plot_object <- plot(find_d_designs(comparison_prt, coefficient = "G", target = 0.55))
  expect_equal(plot_object$data$size, 1:6)
  expect_equal(
    plot_object$scales$get_scales("x")$labels,
    paste0(1:6, ", ", c(12, 6, 4, 3, 2, 2))
  )
  expect_equal(plot_object$data$estimate, comparison_prt$scenarios$G)
  expect_draws(plot_object)
  expect_error(plot(comparison_prt, facet = "F1"), "cross the sizes")
})

test_that("plot() checks its arguments", {
  expect_error(plot(comparison_pio, quantity = "EAP"), "quantity must be one of")
  expect_error(plot(comparison_pio, facet = "p"), "facet must be one of the size columns")
  expect_error(plot(comparison_pio, facet = "i", by = "i"), "must be different")
})
