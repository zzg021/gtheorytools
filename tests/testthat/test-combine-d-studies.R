# Comparisons across D-study designs and universes of generalization: the
# difference of two D studies of one G study and its standard error against
# the formulas in the G-study components.

test_that("D studies of different designs and universes are compared", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  effects <- names(g$variance_component)
  estimate_vcov <- g$variance_component_vcov[effects, effects]
  sizes <- c(i = 4, o = 2)
  crossed <- compare_d_studies_general(g, "p", c(i = Inf, o = Inf), sizes)
  nested <- compare_d_studies_general(
    g, "p", c(i = Inf, o = Inf), sizes, d_design = "p x (i:o)"
  )
  fixed <- compare_d_studies_general(g, "p", c(i = Inf, o = 2), sizes)
  combined <- combine_d_studies(
    crossed = crossed, nested = nested, fixed = fixed, reference = 1
  )

  # 4 items on 2 occasions: crossed, with other items on each occasion, and
  # with the two occasions fixed.
  coefficients <- function(v) {
    names(v) <- effects
    g_crossed <- v[["p"]] /
      (v[["p"]] + v[["pi"]] / 4 + v[["po"]] / 2 + v[["pio"]] / 8)
    g_nested <- v[["p"]] / (v[["p"]] + v[["po"]] / 2 + (v[["pi"]] + v[["pio"]]) / 8)
    tau_fixed <- v[["p"]] + v[["po"]] / 2
    g_fixed <- tau_fixed / (tau_fixed + (v[["pi"]] + v[["pio"]] / 2) / 4)
    phi_crossed <- v[["p"]] / (
      v[["p"]] + (v[["i"]] + v[["pi"]]) / 4 + (v[["o"]] + v[["po"]]) / 2 +
        (v[["io"]] + v[["pio"]]) / 8
    )
    phi_nested <- v[["p"]] / (
      v[["p"]] + (v[["o"]] + v[["po"]]) / 2 +
        (v[["i"]] + v[["io"]] + v[["pi"]] + v[["pio"]]) / 8
    )
    phi_fixed <- tau_fixed /
      (tau_fixed + (v[["i"]] + v[["io"]] / 2 + v[["pi"]] + v[["pio"]] / 2) / 4)
    return(c(g_crossed, g_nested, g_fixed, phi_crossed, phi_nested, phi_fixed))
  }
  differences <- function(v) {
    values <- coefficients(v)
    return(c(values[2:3] - values[1], values[5:6] - values[4]))
  }
  scenarios <- combined$scenarios
  expect_identical(scenarios$set, c("crossed", "nested", "fixed"))
  expect_equal(c(scenarios$G, scenarios$Phi), coefficients(g$variance_component))
  expect_equal(
    c(scenarios$diff_G[2:3], scenarios$diff_Phi[2:3]), differences(g$variance_component)
  )
  expect_equal(
    c(scenarios$se_diff_G[2:3], scenarios$se_diff_Phi[2:3]),
    delta_method_se(differences, g$variance_component, estimate_vcov),
    tolerance = 1e-6
  )
  expect_output(print(combined), "D-study comparison of 3 sets")
  expect_output(print(combined), "nested:  D-study design p x (i:o)", fixed = TRUE)

  # A selection keeps the sets.
  selection <- find_d_designs(combined, "G", target = scenarios$G[2])
  expect_identical(selection$designs$set, c("nested", "fixed"))

  # Comparisons of the p, f1, f2 interface, numbered.
  g_keyword <- g_study(
    brennan_p_x_i_x_o, p = "p", f1 = "i", f2 = "o", design = "fully_crossed"
  )
  universe_sizes <- c(F1 = Inf, F2 = Inf)
  keyword <- combine_d_studies(
    compare_d_studies(g_keyword, universe_sizes, c(F1 = 4, F2 = 2)),
    compare_d_studies(
      g_keyword, universe_sizes, c(F1 = 4, F2 = 2),
      d_design = "partially_nested", d_nesting = "F1:F2"
    ),
    reference = 1
  )
  expect_s3_class(keyword, "d_study_comparison")
  expect_identical(keyword$scenarios$set, c("1", "2"))
  expect_equal(keyword$scenarios$se_diff_G, scenarios$se_diff_G[1:2])

  expect_error(combine_d_studies(crossed), "two or more comparisons")
})

test_that("The sets of a combined comparison are lines of its plot", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  sizes <- list(i = c(4, 8, 16), o = 2)
  combined <- combine_d_studies(
    crossed = compare_d_studies_general(g, "p", c(i = Inf, o = Inf), sizes),
    nested = compare_d_studies_general(
      g, "p", c(i = Inf, o = Inf), sizes, d_design = "p x (i:o)"
    )
  )
  plot_object <- plot(combined)
  expect_identical(levels(plot_object$data$line), c("crossed", "nested"))
  expect_equal(plot_object$data$estimate, combined$scenarios$G)
  expect_no_error(ggplot2::ggplot_build(plot_object))
})

test_that("Composites of different universes and designs are compared", {
  g <- g_study_general(
    brennan_p_x_i_x_v, design = "p x i x v", variables = "v", method = "anova"
  )
  first <- levels(factor(brennan_p_x_i_x_v$v))[1]
  g_first <- g_study_general(
    brennan_p_x_i_x_v[brennan_p_x_i_x_v$v == first, ], design = "p x i",
    method = "anova"
  )
  # With all the weight on one variable, the differences between an infinite
  # and a finite universe of items are those of its univariate study.
  sizes <- list(i = c(4, 8))
  combined <- combine_d_studies(
    compare_d_studies_general(g, "p", c(i = Inf), sizes, weights = c(1, 0)),
    compare_d_studies_general(g, "p", c(i = 16), sizes, weights = c(1, 0)),
    reference = 1
  )
  univariate <- combine_d_studies(
    compare_d_studies_general(g_first, "p", c(i = Inf), sizes),
    compare_d_studies_general(g_first, "p", c(i = 16), sizes),
    reference = 1
  )
  columns <- c("G", "Phi", "diff_G", "se_diff_G", "diff_Phi", "se_diff_Phi")
  expect_equal(combined$scenarios[columns], univariate$scenarios[columns])
  expect_identical(combined$variable_scenarios$scenario, rep(1:4, each = 2))

  # Items of their own for each variable have a size column for each, and a
  # cost in those columns.
  own_items <- compare_d_studies_general(
    g, "p", c(i = Inf), sizes, d_design = "p x (i:v)", cost = ~ i_1 + i_2
  )
  expect_equal(own_items$scenarios$cost, c(8, 16))
  linked <- compare_d_studies_general(g, "p", c(i = Inf), sizes, cost = ~ 2 * i)
  both <- combine_d_studies(linked = linked, own_items = own_items)
  expect_identical(both$size_columns, c("i", "i_1", "i_2"))
  expect_equal(both$scenarios$cost, c(8, 16, 8, 16))
  selection <- find_d_designs(both, "G", budget = 10)
  expect_identical(selection$designs$scenario, c(1L, 3L))
})

test_that("Failed sets keep their rows and comparisons must share the estimates and cut score", {
  g <- g_study_from_summary(
    "p x t x r", c(p = 40, t = 3, r = 2),
    variance_components = c(p = 10, t = 1, r = 1, pt = 2, pr = 2, tr = 1, ptr = 3),
    grand_mean = 0
  )
  compare <- function(study, t, cut = 5) {
    return(compare_d_studies_general(
      study, "p", c(t = Inf, r = Inf), list(t = t, r = 2), cut_score = cut
    ))
  }
  valid <- compare(g, 1:2)
  failed <- suppressWarnings(compare(g, 0))
  combined <- combine_d_studies(failed, valid, reference = 2)
  expected <- compare_d_studies_general(
    g, "p", c(t = Inf, r = Inf), list(t = 1:2, r = 2), reference = 1
  )
  expect_equal(combined$scenarios$se_diff_G, c(NA, expected$scenarios$se_diff_G))
  expect_error(combine_d_studies(valid, compare(g, 1, 6)), "same cut_score")
  g$variance_component["p"] <- 90
  expect_error(combine_d_studies(valid, compare(g, 1)), "same G-study result")
})
