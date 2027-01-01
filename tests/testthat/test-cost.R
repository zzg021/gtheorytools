# Costs of D studies, the designs within a budget, the efficient designs, and
# the differences from the best design within the budget and from a reference
# for each row, against calculations from the G-study components.

# G and sigma(Delta) of p x i x o for i items on o occasions.
g_of <- function(v, i, o) {
  return(v[["p"]] / (v[["p"]] + v[["pi"]] / i + v[["po"]] / o + v[["pio"]] / (i * o)))
}
sigma_Delta_of <- function(v, i, o) {
  return(sqrt(
    (v[["i"]] + v[["pi"]]) / i + (v[["o"]] + v[["po"]]) / o +
      (v[["io"]] + v[["pio"]]) / (i * o)
  ))
}

test_that("A comparison has the cost of each D study", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  per_occasion <- 10
  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf, o = Inf), list(i = c(4, 8, 16), o = 1:3),
    cost = ~ per_occasion * o + i * o
  )
  scenarios <- comparison$scenarios
  expect_equal(scenarios$cost, 10 * scenarios$o + scenarios$i * scenarios$o)
  expect_output(print(comparison), "cost = per_occasion * o + i * o", fixed = TRUE)

  g_keyword <- g_study(
    brennan_p_x_i_x_o, p = "p", f1 = "i", f2 = "o", design = "fully_crossed"
  )
  keyword <- compare_d_studies(
    g_keyword, universe_sizes = c(F1 = Inf, F2 = Inf),
    d_sizes = list(F1 = c(4, 8, 16), F2 = 1:3), cost = ~ 10 * F2 + F1 * F2
  )
  expect_equal(keyword$scenarios$cost, scenarios$cost)

  expect_error(
    compare_d_studies_general(g, "p", c(i = Inf, o = Inf), c(i = 4, o = 2), cost = "i"),
    "one-sided formula"
  )
  expect_error(
    compare_d_studies_general(
      g, "p", c(i = Inf, o = Inf), c(i = 4, o = 2), cost = ~ items * o
    ),
    "one-sided formula"
  )
})

test_that("A budget selects designs and compares each with the best within it", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  effects <- names(g$variance_component)
  estimate_vcov <- g$variance_component_vcov[effects, effects]
  sizes <- expand.grid(i = c(4, 8, 16), o = 1:3)
  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf, o = Inf), list(i = c(4, 8, 16), o = 1:3), cost = ~ 10 * o + i * o
  )
  cost <- 10 * sizes$o + sizes$i * sizes$o
  estimates <- g_of(g$variance_component, sizes$i, sizes$o)
  affordable <- which(cost <= 40)
  best <- affordable[which.max(estimates[affordable])]

  selection <- find_d_designs(comparison, "G", budget = 40)
  expect_identical(selection$designs$scenario, affordable)
  expect_identical(selection$best, best)
  expect_identical(selection$within_budget, cost <= 40)
  differences <- function(v) {
    names(v) <- effects
    return(g_of(v, sizes$i, sizes$o) - g_of(v, sizes$i[best], sizes$o[best]))
  }
  expected <- differences(g$variance_component)
  expected_se <- delta_method_se(differences, g$variance_component, estimate_vcov)
  expect_equal(selection$designs$diff_best, expected[affordable])
  expect_equal(selection$designs$se_diff_best, expected_se[affordable], tolerance = 1e-6)

  # A design is efficient when none is better at its cost or less, or as good
  # for less.
  efficient <- vapply(seq_along(cost), function(k) {
    dominated <- (cost <= cost[k] & estimates > estimates[k]) |
      (cost < cost[k] & estimates >= estimates[k])
    return(!any(dominated))
  }, logical(1))
  expect_identical(selection$designs$efficient, efficient[affordable])

  # With a target, an error SD at most .5 within a budget of 60; the best has
  # the smallest error SD.
  sigma <- sigma_Delta_of(g$variance_component, sizes$i, sizes$o)
  selection <- find_d_designs(comparison, "Delta", target = 0.5, budget = 60)
  expect_identical(selection$designs$scenario, which(sigma <= 0.5 & cost <= 60))
  affordable <- which(cost <= 60)
  best <- affordable[which.min(sigma[affordable])]
  expect_identical(selection$best, best)
  sd_differences <- function(v) {
    names(v) <- effects
    return(
      sigma_Delta_of(v, sizes$i, sizes$o) - sigma_Delta_of(v, sizes$i[best], sizes$o[best])
    )
  }
  rows <- selection$designs$scenario
  expect_equal(selection$designs$diff_best, sd_differences(g$variance_component)[rows])
  expect_equal(
    selection$designs$se_diff_best,
    delta_method_se(sd_differences, g$variance_component, estimate_vcov)[rows],
    tolerance = 1e-6
  )
  expect_output(print(selection), "meet the target within the budget")

  # A budget below every cost.
  selection <- find_d_designs(comparison, "G", budget = 5)
  expect_identical(nrow(selection$designs), 0L)
  expect_null(selection$best)
  expect_output(print(selection), "No D study is within the budget")

  expect_error(find_d_designs(comparison, "G"), "a target, a budget, or both")
  without_cost <- compare_d_studies_general(
    g, "p", c(i = Inf, o = Inf), list(i = c(4, 8), o = 1)
  )
  expect_error(find_d_designs(without_cost, "G", budget = 40), "needs a comparison with a cost")
})

test_that("Each D study can have its own reference", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  sizes <- list(i = c(4, 8), o = 1:2)
  # Each design against the design with one occasion and the same items.
  own <- compare_d_studies_general(
    g, "p", c(i = Inf, o = Inf), sizes, reference = c(1, 2, 1, 2)
  )
  columns <- c("diff_G", "se_diff_G", "diff_Phi", "se_diff_Phi")
  for (reference in 1:2) {
    single <- compare_d_studies_general(
      g, "p", c(i = Inf, o = Inf), sizes, reference = reference
    )
    rows <- c(reference, reference + 2)
    expect_equal(own$scenarios[rows, columns], single$scenarios[rows, columns])
  }
  expect_output(print(own), "Differences of each scenario from its reference")
  expect_error(
    compare_d_studies_general(g, "p", c(i = Inf, o = Inf), sizes, reference = 1:3),
    "one such number for each"
  )
})

test_that("Efficiency keeps tied optima and excludes undefined costs", {
  merit <- c(4, 2, 4, 5, 3, 4, 2)
  cost <- c(3, 1, 2, 4, 2, 2, 1)
  expect_identical(
    .efficient_designs(merit, cost, seq_along(cost)),
    c(FALSE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE)
  )
  g <- g_study_general(brennan_p_x_i, "p x i", method = "anova")
  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf), list(i = 1:3), cost = ~ c(1, NA, -Inf)
  )
  selection <- find_d_designs(comparison, "G", budget = 5)
  expect_identical(selection$within_budget, c(TRUE, FALSE, FALSE))
  expect_equal(selection$best, 1)
})
