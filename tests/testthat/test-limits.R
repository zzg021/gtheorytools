# Limits of the coefficients as the conditions of a facet grow, from a
# D-study size of Inf, and the sizes at which the error variance that
# decreases with a facet equals the rest, against the formulas written in the
# G-study components with their delta-method standard errors.

coefficient_rows <- function(d_study, quantities = c("G", "Phi")) {
  results <- d_study$coefficient_results
  return(results[match(quantities, results$quantity), ])
}

test_that("A D-study size of Inf gives the limit of G and Phi", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  effects <- names(g$variance_component)
  estimate_vcov <- g$variance_component_vcov[effects, effects]

  # Items without limit on 2 occasions, every universe infinite.
  limits <- function(v) {
    names(v) <- effects
    return(c(
      v[["p"]] / (v[["p"]] + v[["po"]] / 2),
      v[["p"]] / (v[["p"]] + (v[["o"]] + v[["po"]]) / 2)
    ))
  }
  d <- d_study_general(g, "p", c(i = Inf, o = Inf), c(i = Inf, o = 2))
  expect_equal(coefficient_rows(d)$estimate, limits(g$variance_component))
  expect_equal(
    coefficient_rows(d)$standard_error,
    delta_method_se(limits, g$variance_component, estimate_vcov)
  )

  # 3 of a universe of 5 occasions: the person-by-occasion component is
  # partly universe score.
  finite_limits <- function(v) {
    names(v) <- effects
    tau <- v[["p"]] + v[["po"]] / 5
    delta <- (1 - 3 / 5) * v[["po"]] / 3
    Delta <- (1 - 3 / 5) * (v[["o"]] + v[["po"]]) / 3
    return(c(tau / (tau + delta), tau / (tau + Delta)))
  }
  d <- d_study_general(g, "p", c(i = Inf, o = 5), c(i = Inf, o = 3))
  expect_equal(coefficient_rows(d)$estimate, finite_limits(g$variance_component))
  expect_equal(
    coefficient_rows(d)$standard_error,
    delta_method_se(finite_limits, g$variance_component, estimate_vcov)
  )

  # Every facet without limit leaves no error.
  d <- d_study_general(g, "p", c(i = Inf, o = Inf), c(i = Inf, o = Inf))
  expect_equal(coefficient_rows(d)$estimate, c(1, 1))

  # Raters without limit for each of 3 tasks.
  g_prt <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  v <- g_prt$variance_component
  d <- d_study_general(g_prt, "p", c(r = Inf, t = Inf), c(r = Inf, t = 3))
  expect_equal(
    coefficient_rows(d)$estimate,
    c(
      v[["p"]] / (v[["p"]] + v[["pt"]] / 3),
      v[["p"]] / (v[["p"]] + (v[["t"]] + v[["pt"]]) / 3)
    )
  )

  expect_error(
    d_study_general(g, "p", c(i = 10, o = Inf), c(i = Inf, o = 2)),
    "exceeds its universe size"
  )
  expect_error(
    d_study_general(g, "p", c(i = Inf, o = Inf), c(i = 2.5, o = 2)),
    "whole numbers or Inf"
  )
})

test_that("A comparison gives the difference of a D study from a limit", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  effects <- names(g$variance_component)
  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf, o = Inf), list(i = c(8, Inf), o = 2), reference = 2
  )
  differences <- function(v) {
    names(v) <- effects
    relative_limit <- v[["po"]] / 2
    absolute_limit <- (v[["o"]] + v[["po"]]) / 2
    relative <- relative_limit + v[["pi"]] / 8 + v[["pio"]] / 16
    absolute <- absolute_limit + (v[["i"]] + v[["pi"]]) / 8 +
      (v[["io"]] + v[["pio"]]) / 16
    return(c(
      v[["p"]] / (v[["p"]] + relative) - v[["p"]] / (v[["p"]] + relative_limit),
      v[["p"]] / (v[["p"]] + absolute) - v[["p"]] / (v[["p"]] + absolute_limit)
    ))
  }
  first <- comparison$scenarios[1, ]
  expect_equal(c(first$diff_G, first$diff_Phi), differences(g$variance_component))
  expect_equal(
    c(first$se_diff_G, first$se_diff_Phi),
    delta_method_se(
      differences, g$variance_component, g$variance_component_vcov[effects, effects]
    )
  )
})

test_that("The sizes of equal error are ratios of the error components", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  effects <- names(g$variance_component)
  estimate_vcov <- g$variance_component_vcov[effects, effects]
  universe_sizes <- c(i = Inf, o = Inf)

  # 4 items on 2 occasions: delta and Delta for items, then for occasions.
  sizes <- function(v) {
    names(v) <- effects
    return(c(
      (v[["pi"]] + v[["pio"]] / 2) / (v[["po"]] / 2),
      (v[["i"]] + v[["pi"]] + (v[["io"]] + v[["pio"]]) / 2) /
        ((v[["o"]] + v[["po"]]) / 2),
      (v[["po"]] + v[["pio"]] / 4) / (v[["pi"]] / 4),
      (v[["o"]] + v[["po"]] + (v[["io"]] + v[["pio"]]) / 4) /
        ((v[["i"]] + v[["pi"]]) / 4)
    ))
  }
  d <- d_study_general(g, "p", universe_sizes, c(i = 4, o = 2))
  equal_error <- d$equal_error_results
  expect_identical(equal_error$facet, c("i", "i", "o", "o"))
  expect_identical(equal_error$quantity, rep(c("delta", "Delta"), 2))
  expect_equal(equal_error$estimate, sizes(g$variance_component))
  expect_equal(
    equal_error$standard_error, delta_method_se(sizes, g$variance_component, estimate_vcov)
  )

  # An error variance is its limit times 1 + size / n'. With items at their
  # limit, the size for items is unchanged, and no error is left as the
  # occasions grow.
  d_limit <- d_study_general(g, "p", universe_sizes, c(i = Inf, o = 2))
  errors <- coefficient_rows(d, c("delta", "Delta"))$estimate
  error_limits <- coefficient_rows(d_limit, c("delta", "Delta"))$estimate
  expect_equal(errors, error_limits * (1 + equal_error$estimate[1:2] / 4))
  expect_equal(d_limit$equal_error_results, equal_error[1:2, ])

  # 3 of a universe of 5 occasions: occasions have no row.
  finite_sizes <- function(v) {
    names(v) <- effects
    return(c(
      (v[["pi"]] + v[["pio"]] / 5 + (1 - 3 / 5) * v[["pio"]] / 3) /
        ((1 - 3 / 5) * v[["po"]] / 3),
      (v[["i"]] + v[["io"]] / 5 + v[["pi"]] + v[["pio"]] / 5 +
         (1 - 3 / 5) * (v[["io"]] + v[["pio"]]) / 3) /
        ((1 - 3 / 5) * (v[["o"]] + v[["po"]]) / 3)
    ))
  }
  d <- d_study_general(g, "p", c(i = Inf, o = 5), c(i = 4, o = 3))
  expect_identical(d$equal_error_results$facet, c("i", "i"))
  expect_equal(d$equal_error_results$estimate, finite_sizes(g$variance_component))
  expect_equal(
    d$equal_error_results$standard_error,
    delta_method_se(finite_sizes, g$variance_component, estimate_vcov)
  )

  # Raters within tasks: every error component contains tasks.
  g_prt <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  v <- g_prt$variance_component
  d <- d_study_general(g_prt, "p", c(r = Inf, t = Inf), c(r = 4, t = 3))
  expect_identical(d$equal_error_results$facet, c("r", "r"))
  expect_equal(
    d$equal_error_results$estimate,
    c(v[["pr:t"]] / v[["pt"]], (v[["r:t"]] + v[["pr:t"]]) / (v[["t"]] + v[["pt"]]))
  )

  g_pi <- g_study_general(brennan_p_x_i, design = "p x i")
  expect_null(d_study_general(g_pi, "p", c(i = Inf), c(i = 10))$equal_error_results)

  # The p, f1, f2 interface names the facets F1 and F2.
  g_keyword <- g_study(
    brennan_p_x_i_x_o, p = "p", f1 = "i", f2 = "o", design = "fully_crossed"
  )
  d_keyword <- d_study(
    g_keyword, universe_sizes = c(F1 = Inf, F2 = Inf), d_sizes = c(F1 = 4, F2 = 2)
  )
  expect_identical(d_keyword$equal_error_results$facet, c("F1", "F1", "F2", "F2"))
  expect_equal(d_keyword$equal_error_results$estimate, equal_error$estimate)
})

test_that("A composite has its limit and its sizes of equal error", {
  g <- g_study_general(
    brennan_p_x_i_in_h_x_v_unbalanced, "p x (i:(h x v))", method = "anova",
    variables = "v"
  )
  weights <- c(0.25, 0.75)
  # The composite of a linked effect uses its covariance; items are nested
  # within the variables.
  composite <- function(estimates, effect) {
    result <- sum(weights^2 * estimates[paste0(effect, c("|1|1", "|2|2"))])
    if (effect %in% c("p", "h", "ph")) {
      result <- result + 2 * prod(weights) * estimates[[paste0(effect, "|1|2")]]
    }
    return(unname(result))
  }
  keys <- names(g$estimates)
  quantities <- function(estimates) {
    names(estimates) <- keys
    person <- composite(estimates, "p")
    return(c(
      person / (person + composite(estimates, "ph") / 2),
      person / (person + (composite(estimates, "h") + composite(estimates, "ph")) / 2),
      composite(estimates, "pi:h") / composite(estimates, "ph"),
      (composite(estimates, "i:h") + composite(estimates, "pi:h")) /
        (composite(estimates, "h") + composite(estimates, "ph"))
    ))
  }
  expected <- quantities(g$estimates)
  expected_se <- delta_method_se(quantities, g$estimates, g$estimate_vcov[keys, keys])

  d_limit <- d_study_general(
    g, "p", c(i = Inf, h = Inf), c(i = Inf, h = 2), weights = weights
  )
  results <- d_limit$composite_results
  rows <- match(c("G", "Phi"), results$quantity)
  expect_equal(results$estimate[rows], expected[1:2])
  expect_equal(results$standard_error[rows], expected_se[1:2])

  d <- d_study_general(g, "p", c(i = Inf, h = Inf), c(i = 4, h = 2), weights = weights)
  expect_identical(d$equal_error_results$facet, c("i", "i"))
  expect_equal(d$equal_error_results$estimate, expected[3:4])
  expect_equal(d$equal_error_results$standard_error, expected_se[3:4])
  expect_equal(d_limit$equal_error_results, d$equal_error_results)

  # A size for each variable leaves no single size of items.
  d <- d_study_general(
    g, "p", c(i = Inf, h = Inf), list(i = c("1" = 4, "2" = 6), h = 2), weights = weights
  )
  expect_null(d$equal_error_results)
  expect_error(
    d_study_general(g, "p", c(i = Inf, h = Inf), c(i = Inf, h = 2)),
    "Give weights"
  )
})

test_that("A selection separates the limits from the designs", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf, o = Inf), list(i = c(8, 16, Inf), o = c(1, 2))
  )
  scenarios <- comparison$scenarios
  # Between the limits of one and of two occasions, and above every design.
  target <- mean(scenarios$G[scenarios$i == Inf])
  selection <- find_d_designs(comparison, "G", target)
  expect_identical(nrow(selection$designs), 0L)
  expect_identical(selection$limits$scenario, c(3L, 6L))
  expect_identical(selection$limits$meets_target, c(FALSE, TRUE))
  expect_output(print(selection), "Limits as the number of conditions grows")

  selection <- find_d_designs(comparison, "G", 0.7)
  expect_identical(selection$designs$scenario, which(scenarios$G >= 0.7 & scenarios$i < Inf))

  # The largest error SD that the limit of one occasion meets.
  selection <- find_d_designs(comparison, "Delta", sqrt(scenarios$Delta[3]))
  expect_identical(selection$limits$meets_target, c(TRUE, TRUE))
  expect_identical(nrow(selection$designs), 0L)
})
