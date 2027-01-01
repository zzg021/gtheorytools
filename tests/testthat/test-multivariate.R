# Multivariate G and D studies against values printed by Brennan (2001) and
# mGENOVA, and against the univariate functions. Each printed tolerance is
# half a unit in the last printed decimal unless noted.

# A symmetric matrix from its lower triangle, given by rows.
lower_matrix <- function(...) {
  values <- c(...)
  n <- (sqrt(8 * length(values) + 1) - 1) / 2
  result <- matrix(0, n, n)
  result[upper.tri(result, diag = TRUE)] <- values
  result <- result + t(result) - diag(diag(result), n)
  return(result)
}

expect_matrix <- function(object, expected, tolerance) {
  expect_lt(max(abs(unname(object) - expected)), tolerance)
}

# Estimates of a D-study table, named by quantity.
quantities <- function(results) {
  result <- results$estimate
  names(result) <- results$quantity
  return(result)
}

# A G study of the given layout whose estimates are replaced by the given
# component matrices, for D studies from printed components. `matrices` is
# named by effect; an effect with a facet nested within v gives its variances.
g_study_with_components <- function(layout, design, matrices) {
  layout$score <- rnorm(nrow(layout))
  g <- g_study_general(layout, design, method = "anova", variables = "v")
  for (row in seq_len(nrow(g$estimate_index))) {
    effect <- g$estimate_index$effect[[row]]
    j <- g$estimate_index$j[[row]]
    k <- g$estimate_index$k[[row]]
    values <- matrices[[effect]]
    g$estimates[[row]] <- if (is.matrix(values)) values[j, k] else values[[j]]
  }
  return(g)
}

test_that("p x (i:v) reproduces Brennan Sec. 9.1 and mGENOVA run 1", {
  g <- g_study_general(
    brennan_p_x_i_in_h_unbalanced, "p x (i:h)", method = "anova", variables = "h"
  )
  expect_matrix(
    g$component_matrices$p,
    lower_matrix(1.5714, 1.4821, 2.7857, .5000, .9464, 1.8571), 5e-5
  )
  expect_lt(max(abs(diag(g$component_matrices$i) - c(.4286, .1994, .4464))), 5e-5)
  expect_lt(max(abs(diag(g$component_matrices[["pi"]]) - c(.5714, 1.0714, .4286))), 5e-5)
  expect_true(all(is.na(g$component_matrices$i[upper.tri(diag(3))])))

  # The D study with the G-study sizes, and weights proportional to them.
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf))
  expect_equal(unname(d$weights), c(.25, .50, .25))
  expect_lt(max(abs(diag(d$delta) - c(.2857, .2679, .2143))), 5e-5)
  expect_lt(max(abs(diag(d$Delta) - c(.5000, .3177, .4375))), 5e-5)
  expect_lt(
    max(abs(quantities(d$composite_results) - c(1.5804, .0982, .1380, .941, .920))),
    5e-4
  )

  # The total-score metric (Exercise 10.1).
  d_total <- d_study_general(g, "p", universe_sizes = c(i = Inf), weights = c(2, 4, 2))
  expect_lt(
    max(abs(quantities(d_total$composite_results)[1:3] - c(101.143, 6.286, 8.833))),
    5e-4
  )
  expect_equal(d_total$composite_results$estimate[4:5], d$composite_results$estimate[4:5])

  # mGENOVA D study 1.1: 3, 4, and 3 items.
  d_11 <- d_study_general(
    g, "p", universe_sizes = c(i = Inf), d_sizes = list(i = c("1" = 3, "2" = 4, "3" = 3))
  )
  expect_equal(unname(d_11$weights), c(.3, .4, .3))
  expect_lt(
    max(abs(quantities(d_11$composite_results) -
      c(1.42714, .07286, .10708, .95143, .93020))),
    5e-6
  )
  expect_matrix(
    as.matrix(d_11$effective_weights[c("tau", "delta", "Delta")]),
    cbind(c(.2553, .5165, .2282), c(.2353, .5882, .1765), c(.2802, .4747, .2451)),
    5e-5
  )
  g_coefficients <- d_11$variable_results$estimate[d_11$variable_results$quantity == "G"]
  expect_lt(max(abs(g_coefficients - c(.89189, .91228, .92857))), 5e-6)
})

test_that("p x i x v reproduces Brennan Table 9.3, Sec. 10.1.6, and mGENOVA run 3", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  expect_matrix(g$mean_square_matrices$p, lower_matrix(3.4611, 2.6204, 3.7500), 5e-5)
  expect_matrix(g$mean_square_matrices$i, lower_matrix(4.6967, 1.6233, 4.7367), 5e-5)
  expect_matrix(g$mean_square_matrices[["pi"]], lower_matrix(1.2522, .7048, 1.5367), 5e-5)
  # The components as mGENOVA prints them; Table 9.3 gives .3682 for the
  # first, from the rounded mean squares.
  expect_matrix(g$component_matrices$p, lower_matrix(.36815, .31926, .36889), 5e-6)
  expect_matrix(g$component_matrices$i, lower_matrix(.34444, .09185, .32000), 5e-6)
  expect_matrix(g$component_matrices[["pi"]], lower_matrix(1.25222, .70481, 1.53667), 5e-6)

  # The unbiased standard error of sigma_12(p); Brennan's Eq. 9.54 gives .227.
  expect_lt(abs(g$standard_error_matrices$p[1, 2] - .2313), 5e-5)

  # Eight items, with accuracy weighted three times as much as speed.
  d <- d_study_general(
    g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 8), weights = c(.75, .25)
  )
  expect_matrix(d$delta, lower_matrix(.1565, .0881, .1921), 5e-5)
  expect_matrix(d$Delta, lower_matrix(.1996, .0996, .2321), 5e-5)
  expect_lt(
    max(abs(quantities(d$composite_results) - c(.3499, .1331, .1641, .724, .681))),
    5e-4
  )
  expect_lt(abs(d$effective_weights$Delta[[1]] - .798), 5e-4)

  # A different set of items for each person (Exercise 10.5) and for each
  # variable (Exercise 10.6).
  d_nested <- d_study_general(
    g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 8), d_design = "(i:p) x v",
    weights = c(.75, .25)
  )
  expect_lt(abs(quantities(d_nested$composite_results)[["Delta"]] - .1641), 5e-5)
  d_independent <- d_study_general(
    g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 8), d_design = "p x (i:v)",
    weights = c(.75, .25)
  )
  expect_equal(d_independent$delta[1, 2], 0)
  composite <- quantities(d_independent$composite_results)
  expect_lt(max(abs(composite[c("tau", "delta")] - c(.3499, .1000))), 1e-4)
  expect_lt(abs(composite[["G"]] - .78), 5e-3)

  # mGENOVA D study 3.1: difference scores.
  d_difference <- d_study_general(g, "p", universe_sizes = c(i = Inf), weights = c(-1, 1))
  expect_matrix(d_difference$Delta, lower_matrix(.26611, .13278, .30944), 5e-6)
  expect_lt(
    max(abs(quantities(d_difference$composite_results) -
      c(.09852, .22988, .31000, .30000, .24116))),
    5e-6
  )
})

test_that("each variable has the estimates and standard errors of its univariate studies", {
  g <- g_study_general(
    brennan_p_x_i_in_h_unbalanced, "p x (i:h)", method = "anova", variables = "h"
  )
  d <- d_study_general(
    g, "p", universe_sizes = c(i = 20), d_sizes = list(i = c("1" = 3, "2" = 4, "3" = 5))
  )
  n_items <- c(3, 4, 5)
  for (level in 1:3) {
    scores <- brennan_p_x_i_in_h_unbalanced[brennan_p_x_i_in_h_unbalanced$h == level, ]
    g_v <- g_study_general(scores, "p x i", method = "anova")
    d_v <- d_study_general(
      g_v, "p", universe_sizes = c(i = 20), d_sizes = c(i = n_items[[level]])
    )
    rows <- g$variance_components$variable_1 == level &
      g$variance_components$variable_2 == level
    expect_equal(g$variance_components$estimate[rows], g_v$variance_components$variance_estimate)
    expect_equal(g$variance_components$standard_error[rows], g_v$variance_components$standard_error)
    rows <- d$variable_results$variable == level
    expect_equal(d$variable_results$estimate[rows], d_v$coefficient_results$estimate)
    expect_equal(d$variable_results$standard_error[rows], d_v$coefficient_results$standard_error)
  }
})

test_that("the components of the sum of two variables follow Eq. 11.42", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  sums <- aggregate(score ~ p + i, data = brennan_p_x_i_x_v, FUN = sum)
  g_sum <- g_study_general(sums, "p x i", method = "anova")
  from_matrices <- vapply(g$component_matrices, sum, numeric(1))
  expect_equal(unname(from_matrices), g_sum$variance_components$variance_estimate)
})

test_that("equal weights give the univariate studies with v fixed (Eqs. 9.12-9.15)", {
  # p x (i:v) with the same number of items for each variable.
  set.seed(21)
  scores <- expand.grid(p = 1:9, i = 1:4, v = 1:3)
  person <- matrix(rnorm(27), 9) %*% chol(matrix(c(1, .6, .3, .6, 1, .5, .3, .5, 1), 3))
  scores$score <- person[cbind(scores$p, scores$v)] +
    rnorm(12, sd = .5)[(scores$v - 1) * 4 + scores$i] + rnorm(nrow(scores))
  g <- g_study_general(scores, "p x (i:v)", method = "anova", variables = "v")
  g_fixed <- g_study_general(scores, "p x (i:v)", method = "anova", fixed = "v")
  fixed <- g_fixed$variance_components$variance_estimate
  names(fixed) <- g_fixed$variance_components$effect
  sigma_p <- g$component_matrices$p
  expect_equal(fixed[["p"]], mean(sigma_p))
  expect_equal(fixed[["pv"]], mean(diag(sigma_p)) - mean(sigma_p[upper.tri(sigma_p)]))
  expect_equal(fixed[["i:v"]], mean(diag(g$component_matrices$i)))
  expect_equal(fixed[["pi:v"]], mean(diag(g$component_matrices[["pi"]])))

  # The composite has the estimates of the univariate D study. Its standard
  # errors use the mean squares of each variable, which the univariate
  # analysis pools over the variables.
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 6))
  d_fixed <- d_study_general(g_fixed, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 6))
  expect_equal(d$composite_results$estimate, d_fixed$coefficient_results$estimate)

  # With every facet linked the standard errors agree as well.
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  g_fixed <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", fixed = "v")
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 8))
  d_fixed <- d_study_general(g_fixed, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 8))
  expect_equal(d$composite_results$estimate, d_fixed$coefficient_results$estimate)
  expect_equal(d$composite_results$standard_error, d_fixed$coefficient_results$standard_error)
})

test_that("the composite uses a variance estimate below zero as computed", {
  set.seed(9)
  scores <- expand.grid(p = 1:8, i = 1:4, v = 1:2)
  person <- cbind(rnorm(8, sd = .15), rnorm(8, sd = 1))
  scores$score <- person[cbind(scores$p, scores$v)] +
    rnorm(8, sd = .4)[(scores$v - 1) * 4 + scores$i] + rnorm(nrow(scores))
  g <- g_study_general(scores, "p x i x v", method = "anova", variables = "v")
  g_fixed <- g_study_general(scores, "p x i x v", method = "anova", fixed = "v")
  expect_lt(g$anova_tables[["1"]]$estimate[[1]], 0)
  # No estimate of the analysis with v fixed is below zero, so its D study
  # sets none to zero and is the composite with equal weights.
  expect_true(all(g_fixed$anova_table$estimate >= 0))

  # The variance is reported as zero, its correlation is not defined, and
  # the covariance is kept.
  expect_equal(g$component_matrices$p[1, 1], 0)
  expect_gt(g$component_matrices$p[1, 2], 0)
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf))
  d_fixed <- d_study_general(g_fixed, "p", universe_sizes = c(i = Inf))
  expect_equal(d$composite_results$estimate, d_fixed$coefficient_results$estimate)
  expect_equal(d$composite_results$standard_error, d_fixed$coefficient_results$standard_error)
  expect_gt(abs(mean(d$tau) - d$composite_results$estimate[[1]]), .01)
})

test_that("a linked facet with two levels has composite standard errors", {
  set.seed(11)
  scores <- expand.grid(p = 1:12, r = 1:2, v = 1:3)
  person <- matrix(rnorm(36), 12) %*% chol(matrix(c(1, .6, .3, .6, 1, .5, .3, .5, 1), 3))
  rater <- matrix(rnorm(6, sd = .5), 2)
  scores$score <- person[cbind(scores$p, scores$v)] + rater[cbind(scores$r, scores$v)] +
    rnorm(nrow(scores), sd = .7)
  g <- g_study_general(scores, "p x r x v", method = "anova", variables = "v")

  # With 1 degree of freedom the variances of r have standard errors and its
  # covariances have none.
  rater_se <- g$standard_error_matrices$r
  expect_true(all(is.finite(diag(rater_se))))
  expect_true(all(is.na(rater_se[upper.tri(rater_se)])))
  expect_true(all(is.finite(g$standard_error_matrices$p)))

  g_fixed <- g_study_general(scores, "p x r x v", method = "anova", fixed = "v")
  d <- d_study_general(g, "p", universe_sizes = c(r = Inf))
  d_fixed <- d_study_general(g_fixed, "p", universe_sizes = c(r = Inf))
  expect_equal(d$composite_results$estimate, d_fixed$coefficient_results$estimate)
  expect_equal(d$composite_results$standard_error, d_fixed$coefficient_results$standard_error)

  # With different raters for each variable the composite absolute error is
  # no longer the mean square of one composite of the variables.
  d_independent <- d_study_general(
    g, "p", universe_sizes = c(r = Inf), d_design = "p x (r:v)"
  )
  se <- d_independent$composite_results$standard_error
  names(se) <- d_independent$composite_results$quantity
  expect_true(all(is.finite(se[c("tau", "delta", "G")])))
  expect_true(all(is.na(se[c("Delta", "Phi")])))
})

test_that("p x t x r x v reproduces the Painting example (Brennan Tables 10.5 and 10.6)", {
  layout <- expand.grid(p = 1:60, t = 1:4, r = 1:25, v = 1:3)
  mean_products <- list(
    p = lower_matrix(52.9630, 37.1744, 43.2336, 49.0604, 42.4304, 52.4574),
    t = lower_matrix(79.5866, -37.6932, 26.3060, 42.9452, -21.4924, 55.9722),
    r = lower_matrix(332.6465, 268.7274, 288.0886, 321.8674, 304.6384, 384.1964),
    pt = lower_matrix(10.8626, 7.4388, 10.9400, 9.5672, 8.9156, 13.0002),
    pr = lower_matrix(1.8905, 1.0794, 2.2486, 1.1852, 1.3204, 2.1492),
    tr = lower_matrix(6.4741, 2.6318, 8.9010, 4.7502, 2.8976, 6.8372),
    ptr = lower_matrix(1.3501, .6638, 1.4850, .7722, .7556, 1.6652)
  )
  components <- list(
    p = lower_matrix(.4156, .2932, .3153, .3908, .3295, .3897),
    t = lower_matrix(.0424, -.0314, .0053, .0196, -.0217, .0252),
    r = lower_matrix(1.3568, 1.1070, 1.1601, 1.3196, 1.2549, 1.5703),
    pt = lower_matrix(.3805, .2710, .3782, .3518, .3264, .4534),
    pr = lower_matrix(.1351, .1039, .1909, .1033, .1412, .1218),
    tr = lower_matrix(.0854, .0328, .1236, .0663, .0357, .0862),
    ptr = lower_matrix(1.3501, .6638, 1.4850, .7722, .7556, 1.6652)
  )

  # The components from the mean squares and products. For the third
  # variable of pr the table's mean squares give .1210 and it prints .1218.
  g <- g_study_with_components(layout, "p x t x r x v", mean_products)
  from_products <- as.vector(g$statistic_weights %*% g$estimates)
  for (effect in names(components)) {
    rows <- g$estimate_index$effect == effect
    j <- g$estimate_index$j[rows]
    k <- g$estimate_index$k[rows]
    differences <- abs(from_products[rows] - components[[effect]][cbind(j, k)])
    differences[effect == "pr" & j == 3 & k == 3] <- 0
    expect_lt(max(differences), 5e-5)
  }

  # D studies from the printed components, with two raters.
  g <- g_study_with_components(layout, "p x t x r x v", components)
  weights <- c(.50, .33, .17)
  d_2 <- d_study_general(g, "p", c(t = Inf, r = Inf), c(t = 2, r = 2), weights = weights)
  d_4 <- d_study_general(g, "p", c(t = Inf, r = Inf), c(t = 4, r = 2), weights = weights)
  expect_matrix(d_2$delta, lower_matrix(.5953, .3534, .6558, .4206, .4227, .7039), 1e-4)
  expect_matrix(d_2$Delta, lower_matrix(1.3163, .8994, 1.2694, 1.1068, 1.0482, 1.5232), 1e-4)
  expect_lt(
    max(abs(quantities(d_2$composite_results) - c(.349, .476, 1.113, .423, .239))), 1e-3
  )
  expect_lt(
    max(abs(quantities(d_4$composite_results) - c(.349, .270, .898, .564, .280))), 1e-3
  )

  # One fixed rater.
  expect_warning(
    d_fixed <- d_study_general(g, "p", c(t = Inf, r = 1), c(t = 2, r = 1), weights = weights),
    "approximations"
  )
  expect_matrix(d_fixed$tau, lower_matrix(.5507, .3971, .5062, .4941, .4707, .5115), 1e-4)
  expect_matrix(d_fixed$delta, lower_matrix(.8653, .4674, .9316, .5620, .5410, 1.0593), 1e-4)
  expect_matrix(d_fixed$Delta, lower_matrix(.9292, .4681, .9961, .6050, .5480, 1.1150), 1e-4)
  expect_lt(
    max(abs(quantities(d_fixed$composite_results) - c(.475, .659, .692, .419, .407))),
    1e-3
  )
})

test_that("p x t x (r:v) reproduces the Listening and Writing example (Brennan Table 10.8)", {
  # The averages over forms of Table 10.7, printed to three decimals.
  layout <- expand.grid(p = 1:50, t = 1:12, r = 1:3, v = 1:2)
  components <- list(
    p = lower_matrix(.324, .356, .691),
    t = lower_matrix(.127, .039, .025),
    r = c(.012, .010),
    pt = lower_matrix(.393, .030, .159),
    pr = c(.014, .047),
    tr = c(.022, .008),
    ptr = c(.317, .218)
  )
  g <- g_study_with_components(layout, "p x t x (r:v)", components)

  # Six and twelve tasks with two raters, for the mean and the difference
  # of the variables, with the same and with different tasks for each.
  composite <- function(d_design, weights) {
    comparison <- compare_d_studies_general(
      g, "p", c(t = Inf, r = Inf), list(t = c(6, 12), r = 2), d_design = d_design,
      weights = weights
    )
    return(as.matrix(comparison$scenarios[c("tau", "Delta", "Phi")]))
  }
  expected <- rbind(
    c(.432, .057, .883), c(.432, .034, .928), c(.432, .051, .894), c(.432, .031, .933),
    c(.304, .183, .624), c(.304, .112, .730), c(.304, .206, .596), c(.304, .124, .711)
  )
  computed <- rbind(
    composite("p x t x (r:v)", c(.5, .5)), composite("p x ((t x r):v)", c(.5, .5)),
    composite("p x t x (r:v)", c(1, -1)), composite("p x ((t x r):v)", c(1, -1))
  )
  expect_lt(max(abs(computed - expected)), 2e-3)
})

test_that("variables and the sizes of a multivariate D study are checked", {
  scores <- brennan_p_x_i_x_v
  expect_error(
    g_study_general(scores, "p x i x v", method = "anova", variables = "h"),
    "facet symbols of the design"
  )
  expect_error(
    g_study_general(scores, "p x (v:i)", method = "anova", variables = "v"),
    "nonnested facet"
  )
  expect_error(
    g_study_general(scores, "(p x i):v", method = "anova", variables = "v"),
    "no covariance components"
  )
  no_common_person <- scores[(scores$v == 1) == (scores$p <= 5), ]
  expect_error(
    g_study_general(no_common_person, "p x (i:v)", method = "anova", variables = "v"),
    "no common cell"
  )
  one_common_item <- scores[
    (scores$v == 1 & scores$i <= 3) | (scores$v == 2 & scores$i >= 3),
  ]
  expect_error(
    g_study_general(one_common_item, "p x i x v", method = "anova", variables = "v"),
    "no degrees of freedom"
  )

  g <- g_study_general(scores, "p x i x v", method = "anova", variables = "v")
  expect_error(
    d_study_general(g, "p", c(i = Inf), list(i = c("1" = 8, "2" = 4))),
    "nested within v in the D study"
  )
  expect_error(d_study_general(g, "v", c(p = Inf, i = Inf)), "object of measurement")
  g_univariate <- g_study_general(brennan_p_x_i, "p x i", method = "anova")
  expect_error(
    d_study_general(g_univariate, "p", c(i = Inf), weights = c(1, 1)), "variables"
  )
  expect_error(
    compare_d_studies_general(g_univariate, "p", c(i = Inf), list(i = 1:4), weights = c(1, 1)),
    "variables"
  )
})

test_that("each row of a comparison is the D study with its sizes", {
  set.seed(31)
  scores <- expand.grid(p = 1:8, t = 1:3, r = 1:2, v = c("a", "b"))
  person <- matrix(rnorm(16), 8) %*% chol(matrix(c(1, .5, .5, 1), 2))
  scores$score <- person[cbind(scores$p, as.integer(scores$v))] + rnorm(nrow(scores))
  g <- g_study_general(scores, "p x t x (r:v)", method = "anova", variables = "v")
  universe <- c(t = Inf, r = Inf)
  rater_sizes <- list(c(a = 1, b = 3), c(a = 2, b = 2))
  estimate_columns <- c("tau", "delta", "Delta", "G", "Phi")
  se_columns <- paste0("se_", estimate_columns)

  # Every combination of the tasks and the two sets of raters, the tasks
  # varying fastest. The default weights follow the raters of each row.
  comparison <- compare_d_studies_general(
    g, "p", universe, list(t = c(2, 4), r = rater_sizes)
  )
  n_tasks <- c(2, 4, 2, 4)
  rater_set <- c(1, 1, 2, 2)
  expect_equal(comparison$scenarios$t, n_tasks)
  expect_equal(comparison$scenarios$r_a, c(1, 1, 2, 2))
  expect_equal(comparison$scenarios$r_b, c(3, 3, 2, 2))
  for (row in 1:4) {
    d <- d_study_general(
      g, "p", universe, list(t = n_tasks[[row]], r = rater_sizes[[rater_set[[row]]]])
    )
    scenario <- comparison$scenarios[row, ]
    expect_equal(as.numeric(scenario[estimate_columns]), d$composite_results$estimate)
    expect_equal(as.numeric(scenario[se_columns]), d$composite_results$standard_error)
    of_variables <- comparison$variable_scenarios[
      comparison$variable_scenarios$scenario == row,
    ]
    expect_equal(of_variables$variable, c("a", "b"))
    expect_equal(
      as.vector(t(as.matrix(of_variables[estimate_columns]))), d$variable_results$estimate
    )
    expect_equal(
      as.vector(t(as.matrix(of_variables[se_columns]))), d$variable_results$standard_error
    )
  }

  # With all the weight on one variable, the differences from a reference are
  # those of its univariate study.
  sizes <- data.frame(t = c(2, 4, 8), r = c(4, 2, 1))
  of_a <- compare_d_studies_general(g, "p", universe, sizes, weights = c(1, 0), reference = 2)
  g_a <- g_study_general(scores[scores$v == "a", ], "p x t x r", method = "anova")
  univariate <- compare_d_studies_general(g_a, "p", universe, sizes, reference = 2)
  difference_columns <- c("diff_G", "se_diff_G", "diff_Phi", "se_diff_Phi")
  expect_equal(of_a$scenarios[difference_columns], univariate$scenarios[difference_columns])

  # A data frame gives one D study per row; a vector named by variable, or
  # one number, gives one set of sizes.
  rows <- data.frame(t = c(2, 4))
  rows$r <- rater_sizes
  by_row <- compare_d_studies_general(g, "p", universe, rows)
  expect_equal(by_row$scenarios$G, comparison$scenarios$G[c(1, 4)])
  named <- compare_d_studies_general(g, "p", universe, list(t = 4, r = c(b = 2, a = 2)))
  expect_equal(named$scenarios$G, comparison$scenarios$G[[4]])
  one_number <- compare_d_studies_general(g, "p", universe, c(t = 4, r = 2))
  expect_equal(one_number$scenarios$G, comparison$scenarios$G[[4]])

  selection <- find_d_designs(comparison, "G", comparison$scenarios$G[[4]])
  expect_equal(
    selection$designs$scenario, which(comparison$scenarios$G >= comparison$scenarios$G[[4]])
  )

  # Sizes for each variable of a linked facet are an error of their row.
  expect_warning(
    invalid <- compare_d_studies_general(
      g, "p", universe, list(t = c(a = 2, b = 4), r = 2)
    ),
    "1 of 1"
  )
  expect_match(invalid$scenarios$error, "nested within v in the D study")
})

# Estimates of a G study with variables, named by effect: the variance
# components of one variable, or the covariance components of two.
variance_estimates <- function(g, variable) {
  anova <- g$anova_tables[[variable]]
  result <- anova$estimate
  names(result) <- anova$effect
  return(result)
}

covariance_estimates <- function(g, effects, j = 1, k = 2) {
  return(unname(g$estimates[paste(effects, j, k, sep = "|")]))
}

test_that("unbalanced i:p with both facets linked reproduces Brennan Table 11.2", {
  scores_1 <- list(
    c(4, 3, 3, 4), c(3, 3, 3, 3, 3), c(4, 4, 4, 3, 4), c(3, 4, 4, 4, 4, 4), c(5, 4, 4, 3),
    c(5, 5, 5, 5, 5), c(5, 4, 5, 5, 5, 5), c(5, 5, 5, 4), c(5, 5, 4, 4, 5),
    c(4, 4, 4, 4, 3, 4)
  )
  scores_2 <- list(
    c(5, 5, 4, 5), c(4, 5, 5, 4, 5), c(3, 3, 3, 3, 3), c(4, 4, 3, 3, 4, 4), c(4, 2, 3, 2),
    c(6, 6, 5, 6, 6), c(5, 5, 5, 6, 5, 5), c(6, 6, 5, 5), c(5, 6, 5, 4, 5),
    c(4, 4, 4, 4, 4, 4)
  )
  n_items <- lengths(scores_1)
  scores <- data.frame(
    p = rep(rep(1:10, n_items), 2),
    i = rep(sequence(n_items), 2),
    v = rep(1:2, each = sum(n_items)),
    score = c(unlist(scores_1), unlist(scores_2))
  )
  g <- g_study_general(scores, "(i:p) x v", method = "anova", variables = "v")

  # Eqs. 11.15 and 11.16, and the T-terms estimates of Table 11.6, where
  # .20625 is printed as .2063.
  expect_lt(max(abs(covariance_estimates(g, c("p", "i:p")) - c(.3517, .0958))), 5e-5)
  expect_lt(max(abs(variance_estimates(g, 1) - c(.3827, .20625))), 5e-5)
  expect_lt(max(abs(variance_estimates(g, 2) - c(.9606, .2667))), 5e-5)
  expect_false(g$balanced)
})

# mGENOVA's manual, Appendix C: p x (i:r) with 3, 6, and 3 items in the
# passages for the first variable and 4, 3, and 3 for the second, the ten
# valid records.
mgenova_run_2 <- function() {
  records <- rbind(
    c(5, 6, 5, 5, 5, 3, 4, 5, 6, 7, 3, 3, 5, 6, 5, 5, 5, 3, 4, 5, 6, 7),
    c(7, 1, 5, 5, 5, 3, 3, 3, 5, 5, 3, 0, 7, 1, 5, 5, 5, 3, 3, 3, 5, 5),
    c(3, 4, 3, 3, 5, 3, 3, 5, 6, 5, 1, 6, 3, 4, 3, 3, 5, 3, 3, 5, 6, 5),
    c(7, 5, 5, 3, 3, 1, 4, 3, 5, 3, 3, 5, 7, 5, 5, 3, 3, 1, 4, 3, 5, 3),
    c(9, 2, 9, 7, 7, 7, 3, 7, 2, 7, 5, 3, 9, 2, 9, 7, 7, 7, 3, 7, 2, 7),
    c(3, 4, 3, 5, 3, 3, 6, 3, 4, 5, 1, 2, 3, 4, 3, 5, 3, 3, 6, 3, 4, 5),
    c(7, 3, 7, 7, 7, 5, 5, 7, 5, 5, 5, 4, 7, 3, 7, 7, 7, 5, 5, 7, 5, 5),
    c(5, 8, 5, 7, 7, 5, 5, 4, 3, 2, 1, 1, 5, 8, 5, 7, 7, 5, 5, 4, 3, 2),
    c(9, 9, 8, 8, 6, 6, 6, 5, 5, 8, 1, 1, 9, 9, 8, 8, 6, 6, 6, 5, 5, 8),
    c(4, 4, 4, 3, 3, 5, 6, 5, 5, 7, 1, 1, 4, 4, 4, 3, 3, 5, 6, 5, 5, 7)
  )
  conditions <- data.frame(
    v = rep(1:2, c(12, 10)),
    r = c(rep(1:3, c(3, 6, 3)), rep(1:3, c(4, 3, 3))),
    i = c(sequence(c(3, 6, 3)), sequence(c(4, 3, 3)))
  )
  scores <- data.frame(
    p = rep(1:10, each = 22), conditions[rep(1:22, 10), ], score = as.vector(t(records)),
    row.names = NULL
  )
  return(scores)
}

test_that("p x (i:(h x v)) reproduces Brennan Table 11.5 and mGENOVA run 2", {
  g <- g_study_general(
    brennan_p_x_i_in_h_x_v_unbalanced, "p x (i:(h x v))", method = "anova",
    variables = "v"
  )
  linked <- c("p", "h", "ph")
  mean_products <- vapply(
    g$mean_square_matrices[linked], function(mean_squares) mean_squares[2, 1], numeric(1)
  )
  expect_lt(max(abs(mean_products - c(1.6497, 12.5038, .3535))), 5e-5)
  expect_lt(max(abs(covariance_estimates(g, linked) - c(.4321, 1.2150, .3535))), 5e-5)

  scores <- mgenova_run_2()
  g_2 <- g_study_general(scores, "p x (i:(r x v))", method = "anova", variables = "v")
  linked <- c("p", "r", "pr")
  mean_products <- vapply(
    g_2$mean_square_matrices[linked], function(mean_squares) mean_squares[2, 1], numeric(1)
  )
  expect_lt(max(abs(mean_products - c(2.60453, 1.24074, .90792))), 5e-6)
  expect_lt(max(abs(covariance_estimates(g_2, linked) - c(.56553, .03328, .90792))), 5e-6)
  expect_lt(
    max(abs(variance_estimates(g_2, 1) - c(.49443, .46966, .56379, .27306, 2.60103))),
    5e-6
  )
  expect_lt(
    max(abs(variance_estimates(g_2, 2) - c(.75580, .03437, .01825, .32039, 2.31270))),
    5e-6
  )
  expect_lt(
    max(abs(g_2$anova_tables[[1]]$mean_square -
      c(9.76296, 26.87500, 8.23889, 3.62500, 2.60103))),
    5e-6
  )
})

test_that("missing scores in different cells of two variables (Brennan Table 11.7)", {
  g <- g_study_general(
    brennan_p_x_i_x_v_missing, "p x i x v", method = "anova", variables = "v"
  )
  effects <- c("p", "i", "pi")
  expect_equal(unname(g$common_cells), rbind(c(58, 57), c(57, 59)))

  # The covariance components use the 57 cells with both scores.
  expect_lt(max(abs(covariance_estimates(g, effects) - c(.3936, .0407, .6416))), 5e-5)

  # Table 11.7 also leaves out the other variable's score in the three cells.
  cell <- paste(brennan_p_x_i_x_v_missing$p, brennan_p_x_i_x_v_missing$i)
  in_both <- !(cell %in% cell[is.na(brennan_p_x_i_x_v_missing$score)])
  g_both <- g_study_general(
    brennan_p_x_i_x_v_missing[in_both, ], "p x i x v", method = "anova", variables = "v"
  )
  # sigma^2(pi) of variable 1 is 1.22435, printed as 1.2244.
  expect_lt(max(abs(variance_estimates(g_both, 1) - c(.3977, .3225, 1.2244))), 1e-4)
  expect_lt(max(abs(variance_estimates(g_both, 2) - c(.4204, .2675, 1.4906))), 5e-5)
  expect_equal(covariance_estimates(g_both, effects), covariance_estimates(g, effects))

  # A balanced D study from these estimates.
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 6))
  expect_equal(d$tau, g$component_matrices$p)
  expect_equal(d$delta, g$component_matrices[["pi"]] / 6)
})

# The covariance estimates of two variables are bilinear in their scores, and
# the covariance of two scores of different variables is the sum of the
# covariance components of the linked effects whose cell they share. The
# coefficient of the component of alpha in the expected estimate of the
# component of beta is therefore the sum, over the cells of alpha, of the
# estimate computed with the indicator of the cell as every score; the
# coefficient of the product of the two means is the estimate computed with
# every score equal to 1. Rows: beta for each pair of variables. Columns:
# alpha, then the product of the means.
expected_covariance_coefficients <- function(data, linked_effects) {
  linked_facets <- unique(unlist(linked_effects))
  linked_cells <- .cell_index(data.frame(lapply(data[linked_facets], factor)))
  n_cells <- max(linked_cells)
  cell_facets <- data[match(seq_len(n_cells), linked_cells), linked_facets, drop = FALSE]
  variable_levels <- sort(unique(data$v))

  # The covariance estimates of each pair of variables from the cell means
  # of one set of scores.
  estimates_from <- function(score) {
    cell_means <- vapply(
      variable_levels,
      function(level) {
        rows <- data$v == level
        cells <- factor(linked_cells[rows], levels = seq_len(n_cells))
        return(as.vector(tapply(score[rows], cells, mean)))
      },
      numeric(n_cells)
    )
    estimates <- numeric(0)
    for (k in seq_along(variable_levels)) {
      for (j in seq_len(k - 1)) {
        pair <- .pair_covariance_components(
          cell_facets, cell_means[, c(j, k)], names(linked_effects),
          names(linked_effects), linked_facets
        )
        names(pair$estimates) <- paste(names(linked_effects), j, k, sep = "|")
        estimates <- c(estimates, pair$estimates)
      }
    }
    return(estimates)
  }
  from_mean <- estimates_from(rep(1, nrow(data)))
  result <- matrix(
    0, length(from_mean), length(linked_effects) + 1,
    dimnames = list(names(from_mean), c(names(linked_effects), "mean"))
  )
  result[, "mean"] <- from_mean
  for (alpha in names(linked_effects)) {
    cells <- interaction(data[linked_effects[[alpha]]], drop = TRUE)
    for (cell in levels(cells)) {
      result[, alpha] <- result[, alpha] + estimates_from(as.numeric(cells == cell))
    }
  }
  return(result)
}

# The expected estimate of each component is the component itself.
expect_unbiased <- function(coefficients) {
  beta <- sub("\\|.*$", "", rownames(coefficients))
  expected <- outer(beta, colnames(coefficients), "==") * 1
  expect_lt(max(abs(coefficients - expected)), 1e-10)
}

test_that("the covariance estimates are unbiased for irregular patterns of scores", {
  # p x (i:h) with p and h linked: three variables with unequal numbers of
  # items, cells of p x h without scores, and missing items.
  conditions <- rbind(
    data.frame(v = 1, h = rep(1:3, c(2, 4, 3)), i = sequence(c(2, 4, 3))),
    data.frame(v = 2, h = rep(1:3, c(3, 1, 5)), i = sequence(c(3, 1, 5))),
    data.frame(v = 3, h = rep(1:3, c(2, 2, 2)), i = sequence(c(2, 2, 2)))
  )
  scores <- merge(data.frame(p = 1:7), conditions)
  left_out <- with(
    scores,
    (v == 1 & p == 2 & h == 3) | (v == 2 & p == 5 & h == 1) | (v == 2 & p == 2 & h == 2) |
      (v == 3 & p %in% c(6, 7) & h == 2) | (v == 1 & p == 4 & h == 2 & i > 2) |
      (v == 3 & p == 1 & i == 1)
  )
  expect_unbiased(expected_covariance_coefficients(
    scores[!left_out, ], list(p = "p", h = "h", ph = c("p", "h"))
  ))

  # (p:c) x i with p and c linked: classes of 2 to 5 persons, 3 and 5 items,
  # and missing scores.
  persons <- data.frame(c = rep(1:4, c(2, 5, 3, 4)), p = sequence(c(2, 5, 3, 4)))
  items <- data.frame(v = rep(1:2, c(3, 5)), i = c(1:3, 1:5))
  scores <- merge(persons, items)[-c(3, 17, 40, 41, 77, 90), ]
  expect_unbiased(expected_covariance_coefficients(
    scores, list(c = "c", "p:c" = c("p", "c"))
  ))

  # p x i x h with every facet linked and different missing scores in each
  # variable.
  scores <- expand.grid(p = 1:4, i = 1:3, h = 1:2, v = 1:2)[-c(4, 9, 22, 31, 40), ]
  expect_unbiased(expected_covariance_coefficients(
    scores,
    list(
      p = "p", i = "i", h = "h", pi = c("p", "i"), ph = c("p", "h"), ih = c("i", "h"),
      pih = c("p", "i", "h")
    )
  ))
})

# Standard errors for unbalanced data.

# The coefficients of the T terms, the mean first, in the ANOVA estimates of
# the effects of a design.
t_term_weights <- function(design_data, effects) {
  design_data$score <- 0
  df <- .anova_table(design_data, effects)$df
  return(solve(.ems_coefficients(design_data, effects, df)) %*% (.ss_weights(effects) / df))
}

# The covariance matrix of the estimates of a G study by the method for
# unbalanced data, for balanced data as well.
unbalanced_vcov <- function(g) {
  observed <- g$observed_design
  n_variables <- length(g$variable_levels)
  variance_weights <- list()
  pair_weights <- list()
  for (k in seq_len(n_variables)) {
    rows_k <- observed[[g$variable_facet]] == g$variable_levels[[k]]
    variance_weights[[k]] <- t_term_weights(observed[rows_k, ], g$effects)
    cells_k <- unique(observed[rows_k, g$linked_facets, drop = FALSE])
    for (j in seq_len(k - 1)) {
      rows_j <- observed[[g$variable_facet]] == g$variable_levels[[j]]
      common <- merge(cells_k, unique(observed[rows_j, g$linked_facets, drop = FALSE]))
      pair_weights[[paste(j, k, sep = "|")]] <- t_term_weights(common, g$linked_effects)
    }
  }
  result <- .multivariate_covariance_unbalanced(
    g$observed_design, g$variable_facet, g$linked_facets, g$effects, g$linked_effects,
    g$estimate_index, g$estimates, variance_weights, pair_weights
  )
  return(result)
}

test_that("for balanced data the method for unbalanced data gives the Wishart form", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  expect_equal(unbalanced_vcov(g), g$estimate_vcov)

  # Three variables with 2, 4, and 2 items of their own.
  g <- g_study_general(
    brennan_p_x_i_in_h_unbalanced, "p x (i:h)", method = "anova", variables = "h"
  )
  expect_equal(unbalanced_vcov(g), g$estimate_vcov)

  # A linked facet with two levels: the standard error of its covariance
  # component is NA, and the other entries agree.
  two_items <- brennan_p_x_i_x_v[brennan_p_x_i_x_v$i <= 2, ]
  g <- g_study_general(two_items, "p x i x v", method = "anova", variables = "v")
  general <- unbalanced_vcov(g)
  expect_equal(is.na(diag(general)), is.na(diag(g$estimate_vcov)))
  expect_true(is.na(general["i|1|2", "i|1|2"]))
  in_both <- !is.na(g$estimate_vcov)
  expect_false(anyNA(general[in_both]))
  expect_equal(general[in_both], g$estimate_vcov[in_both])
})

test_that("for unbalanced data each variable has its univariate estimates and standard errors", {
  check_variables <- function(data, design, within_design, universe_sizes, d_sizes) {
    g <- g_study_general(data, design, method = "anova", variables = "v")
    d <- d_study_general(g, "p", universe_sizes, d_sizes)
    for (variable in 1:2) {
      g_v <- g_study_general(
        data[data$v == variable, names(data) != "v"], within_design, method = "anova"
      )
      keys <- paste(g_v$anova_table$effect, variable, variable, sep = "|")
      expect_equal(unname(g$estimates[keys]), g_v$anova_table$estimate)
      expect_equal(
        unname(g$estimate_vcov[keys, keys]), unname(g_v$variance_component_vcov)
      )
      d_v <- d_study_general(g_v, "p", universe_sizes, d_sizes)
      expect_equal(
        d$variable_results$standard_error[d$variable_results$variable == variable],
        d_v$coefficient_results$standard_error
      )
    }
  }
  check_variables(
    brennan_p_x_i_x_v_missing, "p x i x v", "p x i", c(i = Inf), c(i = 8)
  )
  check_variables(
    brennan_p_x_i_in_h_x_v_unbalanced, "p x (i:(h x v))", "p x (i:h)",
    c(i = Inf, h = Inf), c(i = 4, h = 3)
  )
})

# The covariance matrix of the estimates from n x n matrices. Estimate r is
# the quadratic form y'Q_r y in all scores y, Cov(y) is the sum of
# sigma_k V_k over the components, and under normality
# Cov(theta_r, theta_s) = 2 tr(Q_r V Q_s V), so its coefficient of
# sigma_k sigma_l is G[rs, kl] = 2 tr(Q_r V_k Q_s V_l). The products are
# estimated by solving (I + G) p = vec(theta theta') in the symmetric p.
dense_vcov <- function(g) {
  observed <- g$observed_design
  n <- nrow(observed)
  keys <- rownames(g$estimate_index)
  n_estimates <- length(keys)
  indicator <- function(cells) {
    result <- matrix(0, length(cells), max(cells))
    result[cbind(seq_along(cells), cells)] <- 1
    return(result)
  }
  projection <- function(z) {
    return(z %*% (t(z) / colSums(z)))
  }
  # Sum over the T terms, the mean first, of weight times projection.
  weighted_projections <- function(design_data, effects, weights) {
    result <- weights[["mean"]] * matrix(1 / nrow(design_data), nrow(design_data), nrow(design_data))
    for (effect in effects) {
      z <- indicator(.cell_index(design_data[.parse_effect(effect)]))
      result <- result + weights[[effect]] * projection(z)
    }
    return(result)
  }
  rows_of <- lapply(
    g$variable_levels, function(level) which(observed[[g$variable_facet]] == level)
  )
  linked_cells <- .cell_index(observed[g$linked_facets])
  q_matrices <- list()
  v_matrices <- list()
  for (k in seq_along(rows_of)) {
    rows_k <- rows_of[[k]]
    weights <- t_term_weights(observed[rows_k, ], g$effects)
    for (effect in g$effects) {
      q <- matrix(0, n, n)
      q[rows_k, rows_k] <- weighted_projections(observed[rows_k, ], g$effects, weights[effect, ])
      q_matrices[[paste(effect, k, k, sep = "|")]] <- q
      z <- indicator(.cell_index(observed[rows_k, .parse_effect(effect), drop = FALSE]))
      v <- matrix(0, n, n)
      v[rows_k, rows_k] <- z %*% t(z)
      v_matrices[[paste(effect, k, k, sep = "|")]] <- v
    }
    for (j in seq_len(k - 1)) {
      rows_j <- rows_of[[j]]
      common <- intersect(linked_cells[rows_j], linked_cells[rows_k])
      # Rows: the common cells. Columns: the scores of a variable, averaged.
      average_j <- outer(common, linked_cells[rows_j], "==") * 1
      average_j <- average_j / rowSums(average_j)
      average_k <- outer(common, linked_cells[rows_k], "==") * 1
      average_k <- average_k / rowSums(average_k)
      cell_facets <- observed[match(common, linked_cells), g$linked_facets, drop = FALSE]
      weights <- t_term_weights(cell_facets, g$linked_effects)
      for (effect in g$linked_effects) {
        middle <- weighted_projections(cell_facets, g$linked_effects, weights[effect, ])
        q <- matrix(0, n, n)
        q[rows_j, rows_k] <- t(average_j) %*% middle %*% average_k
        q_matrices[[paste(effect, j, k, sep = "|")]] <- (q + t(q)) / 2
        z <- indicator(.cell_index(observed[.parse_effect(effect)]))
        v <- matrix(0, n, n)
        v[rows_j, rows_k] <- z[rows_j, , drop = FALSE] %*% t(z[rows_k, , drop = FALSE])
        v_matrices[[paste(effect, j, k, sep = "|")]] <- v + t(v)
      }
    }
  }

  qv <- list()
  for (r in keys) {
    qv[[r]] <- lapply(v_matrices[keys], function(v) q_matrices[[r]] %*% v)
  }
  pair_r <- rep(seq_len(n_estimates), times = n_estimates)
  pair_s <- rep(seq_len(n_estimates), each = n_estimates)
  equations <- which(pair_r <= pair_s)
  unknown <- match((pmax(pair_r, pair_s) - 1) * n_estimates + pmin(pair_r, pair_s), equations)
  g_matrix <- matrix(0, length(equations), length(equations))
  for (row in seq_along(equations)) {
    r <- pair_r[[equations[[row]]]]
    s <- pair_s[[equations[[row]]]]
    for (k in seq_len(n_estimates)) {
      for (l in seq_len(n_estimates)) {
        column <- unknown[[(l - 1) * n_estimates + k]]
        g_matrix[row, column] <- g_matrix[row, column] +
          2 * sum(qv[[r]][[k]] * t(qv[[s]][[l]]))
      }
    }
  }
  decomposition <- svd(diag(length(equations)) + g_matrix)
  singular <- decomposition$d < 1e-9 * max(decomposition$d)
  inverse_d <- ifelse(singular, 0, 1 / decomposition$d)
  products <- decomposition$v %*%
    (inverse_d * crossprod(decomposition$u, as.vector(g$estimates %o% g$estimates)[equations]))
  covariances <- as.vector(g_matrix %*% products)
  null_space <- decomposition$v[, singular, drop = FALSE]
  covariances[rowSums(abs(g_matrix %*% null_space)) > 1e-8 * max(abs(g_matrix))] <- NA_real_
  result <- matrix(covariances[unknown], n_estimates, n_estimates, dimnames = list(keys, keys))
  return(result)
}

test_that("the covariance matrix of the estimates agrees with n x n matrices", {
  set.seed(11)
  expect_dense <- function(scores, design) {
    scores$score <- rnorm(nrow(scores), mean = 5, sd = 2)
    g <- suppressWarnings(
      g_study_general(scores, design, method = "anova", variables = "v")
    )
    expect_equal(g$estimate_vcov, dense_vcov(g), tolerance = 1e-8)
    return(g)
  }

  # p x (i:h) with p and h linked: unequal items, a p x h cell without
  # scores in each variable, and missing items.
  conditions <- rbind(
    data.frame(v = 1, h = rep(1:3, c(2, 4, 3)), i = sequence(c(2, 4, 3))),
    data.frame(v = 2, h = rep(1:3, c(3, 1, 2)), i = sequence(c(3, 1, 2)))
  )
  scores <- merge(data.frame(p = 1:6), conditions)
  left_out <- with(
    scores,
    (v == 1 & p == 2 & h == 3) | (v == 2 & p == 5 & h == 1) |
      (v == 1 & p == 4 & h == 2 & i > 2)
  )
  expect_dense(scores[!left_out, ], "p x (i:(h x v))")

  # p x i with p linked: three variables with 3, 5, and 2 items, a person
  # without scores on one variable, and a missing score.
  items <- data.frame(v = rep(1:3, c(3, 5, 2)), i = c(1:3, 1:5, 1:2))
  scores <- merge(data.frame(p = 1:8), items)
  left_out <- with(scores, (v == 2 & p == 3) | (v == 1 & p == 5 & i == 2))
  expect_dense(scores[!left_out, ], "p x (i:v)")

  # (p:c) x i with p and c linked: unequal classes and missing scores.
  persons <- data.frame(c = rep(1:4, c(2, 5, 3, 4)), p = sequence(c(2, 5, 3, 4)))
  items <- data.frame(v = rep(1:2, c(3, 4)), i = c(1:3, 1:4))
  expect_dense(merge(persons, items)[-c(3, 17, 40, 41, 77, 90), ], "(p:c) x (i:v)")

  # p x i with both linked, two items, and different missing scores: the
  # standard error of the covariance component of items is NA.
  g <- expect_dense(expand.grid(p = 1:7, i = 1:2, v = 1:2)[-c(3, 20), ], "p x i x v")
  is_na <- is.na(g$variance_components$standard_error)
  expect_equal(g$variance_components$effect[is_na], "i")
  expect_equal(g$variance_components$variable_2[is_na], "2")
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 2))
  results <- d$composite_results
  expect_true(is.na(results$standard_error[results$quantity == "Delta"]))
  expect_false(is.na(results$standard_error[results$quantity == "delta"]))
})

# D studies that repeat the G-study pattern of unbalanced data.

test_that("the D study with the G-study pattern reproduces mGENOVA run 2", {
  scores <- mgenova_run_2()
  g <- g_study_general(scores, "p x (i:(r x v))", method = "anova", variables = "v")
  d <- d_study_general(g, "p", universe_sizes = c(r = Inf, i = Inf))

  expect_matrix(d$divisors$r, lower_matrix(2.66667, 3.077, 2.94118), 5e-4)
  expect_equal(unname(diag(d$divisors[["pi:r"]])), c(12, 10))
  expect_matrix(d$delta, lower_matrix(.31915, .29507, .34020), 5e-6)
  expect_matrix(d$Delta, lower_matrix(.54225, .30589, .35371), 5e-6)
  expect_lt(max(abs(unname(d$weights) - c(.54545, .45455))), 5e-6)
  expect_lt(
    max(abs(quantities(d$composite_results) - c(.58369, .31156, .38609, .65198, .60188))),
    5e-6
  )
  is_coefficient <- d$variable_results$quantity %in% c("G", "Phi")
  expect_lt(
    max(abs(d$variable_results$estimate[is_coefficient] -
      c(.60772, .47693, .68959, .68120))),
    5e-6
  )
  expect_matrix(
    as.matrix(d$effective_weights[c("tau", "delta", "Delta")]),
    cbind(c(.4922, .5078), c(.5396, .4604), c(.6143, .3857)), 5e-5
  )

  # Each variable has the D study of its univariate G study.
  for (variable in 1:2) {
    g_v <- g_study_general(
      scores[scores$v == variable, names(scores) != "v"], "p x (i:r)", method = "anova"
    )
    d_v <- d_study_general(g_v, "p", universe_sizes = c(r = Inf, i = Inf))
    results_v <- d$variable_results[d$variable_results$variable == variable, ]
    expect_equal(results_v$estimate, d_v$coefficient_results$estimate)
    expect_equal(results_v$standard_error, d_v$coefficient_results$standard_error)
  }

  expect_error(
    d_study_general(g, "p", universe_sizes = c(r = 3, i = Inf)), "every universe size"
  )
  expect_error(
    d_study_general(g, "p", universe_sizes = c(r = NA_real_, i = Inf)), "missing values"
  )
  expect_error(
    d_study_general(g, "p", universe_sizes = c(r = -Inf, i = Inf)), "at least 1"
  )
  expect_error(
    d_study_general(g, "p", universe_sizes = c(r = Inf, i = Inf), d_design = "p x (i:r:v)"),
    "must be the G-study design"
  )
})

test_that("constant score patterns give exactly zero relative-error multipliers", {
  set.seed(14)
  conditions <- rbind(
    data.frame(v = 1, r = rep(1:2, c(3, 6)), i = sequence(c(3, 6))),
    data.frame(v = 2, r = rep(1:2, c(4, 3)), i = sequence(c(4, 3)))
  )
  scores <- merge(data.frame(p = 1:3), conditions)
  scores$score <- scores$p + rnorm(nrow(scores))
  g <- g_study_general(scores, "p x (i:(r x v))", method = "anova", variables = "v")
  d <- d_study_general(g, "p", universe_sizes = c(r = Inf, i = Inf))
  expect_equal(as.vector(d$delta_shares$r), rep(0, 4), tolerance = 0)
  results <- d$composite_results
  expect_true(all(is.finite(results$standard_error[results$quantity %in% c("delta", "G")])))
  expect_true(is.na(results$standard_error[results$quantity == "Delta"]))
})

test_that("the D study with the G-study pattern reproduces Brennan Tables 11.10 and 11.14", {
  set.seed(4)
  # Maps and Diagrams: two passages of 6 and 7 items for each variable. The
  # printed components have four decimals.
  conditions <- data.frame(
    v = rep(1:2, each = 13), h = rep(rep(1:2, c(6, 7)), 2), i = rep(sequence(c(6, 7)), 2)
  )
  g <- g_study_with_components(
    merge(data.frame(p = 1:6), conditions), "p x (i:h:v)",
    list(
      p = lower_matrix(.0404, .0354, .0319), h = c(.0062, .0001), "i:h" = c(.0143, .0226),
      ph = c(.0032, .0116), "pi:h" = c(.1832, .1831)
    )
  )
  d <- d_study_general(g, "p", universe_sizes = c(h = Inf, i = Inf))
  expect_equal(unname(d$weights), c(.5, .5))
  expect_lt(max(abs(diag(d$divisors$h) - 1.988)), 5e-4)
  expect_lt(max(abs(diag(d$delta) - c(.0157, .0199))), 1e-4)
  expect_lt(max(abs(diag(d$Delta) - c(.0200, .0217))), 1e-4)
  expect_lt(
    max(abs(quantities(d$composite_results) - c(.0358, .0089, .0104, .801, .775))), 5e-4
  )

  # Literary Materials: five passages with 4, 4, 7, 2, and 6 items for the
  # first variable and 5, 4, 2, 6, and 4 for the second.
  conditions <- rbind(
    data.frame(v = 1, h = rep(1:5, c(4, 4, 7, 2, 6)), i = sequence(c(4, 4, 7, 2, 6))),
    data.frame(v = 2, h = rep(1:5, c(5, 4, 2, 6, 4)), i = sequence(c(5, 4, 2, 6, 4)))
  )
  g <- g_study_with_components(
    merge(data.frame(p = 1:6), conditions), "p x (i:(h x v))",
    list(
      p = lower_matrix(.0443, .0405, .0401), h = lower_matrix(.0087, .0009, .0000),
      "i:h" = c(.0046, .0180), ph = lower_matrix(.0143, .0083, .0089),
      "pi:h" = c(.1531, .1798)
    )
  )
  d <- d_study_general(g, "p", universe_sizes = c(h = Inf, i = Inf))
  expect_lt(max(abs(unname(d$weights) - c(.523, .477))), 5e-4)
  expect_matrix(d$divisors$h, lower_matrix(4.372, 5.616, 4.546), 5e-4)
  expect_matrix(d$delta, lower_matrix(.0099, .0015, .0105), 1e-4)
  expect_matrix(d$Delta, lower_matrix(.0121, .0016, .0114), 1e-4)
  # Phi is .8605 from the printed components, and .861 in the table.
  expect_lt(
    max(abs(quantities(d$composite_results) - c(.0415, .0059, .0067, .876, .861))), 6e-4
  )
})

test_that("the G-study pattern gives the expected squared errors of the composite means", {
  set.seed(8)
  # p x (i:h) with p and h linked: unequal items, a p x h cell without
  # scores in each variable, and missing items; every person has scores on
  # both variables.
  conditions <- rbind(
    data.frame(v = 1, h = rep(1:3, c(2, 4, 3)), i = sequence(c(2, 4, 3))),
    data.frame(v = 2, h = rep(1:3, c(3, 1, 2)), i = sequence(c(3, 1, 2)))
  )
  layout <- merge(data.frame(p = 1:6), conditions)
  left_out <- with(
    layout,
    (v == 1 & p == 2 & h == 3) | (v == 2 & p == 5 & h == 1) |
      (v == 1 & p == 4 & h == 2 & i > 2)
  )
  components <- list(
    p = lower_matrix(1.0, 0.6, 0.8), h = lower_matrix(0.5, -0.2, 0.4),
    "i:h" = c(0.3, 0.6), ph = lower_matrix(0.4, 0.25, 0.5), "pi:h" = c(1.2, 0.9)
  )
  g <- suppressWarnings(
    g_study_with_components(layout[!left_out, ], "p x (i:(h x v))", components)
  )
  weights <- c(.7, .3)
  d <- d_study_general(g, "p", universe_sizes = c(h = Inf, i = Inf), weights = weights)

  # Cov(y) of all scores from the components, and its part from persons.
  observed <- g$observed_design
  n <- nrow(observed)
  score_covariance <- matrix(0, n, n)
  person_covariance <- matrix(0, n, n)
  for (row in seq_len(nrow(g$estimate_index))) {
    effect <- g$estimate_index$effect[[row]]
    j <- g$estimate_index$j[[row]]
    k <- g$estimate_index$k[[row]]
    same_cell <- outer(
      interaction(observed[.parse_effect(effect)], drop = TRUE),
      interaction(observed[.parse_effect(effect)], drop = TRUE), "=="
    )
    rows_j <- observed$v == j
    rows_k <- observed$v == k
    block <- matrix(0, n, n)
    block[rows_j, rows_k] <- same_cell[rows_j, rows_k]
    block <- g$estimates[[row]] * (if (j == k) block else block + t(block))
    score_covariance <- score_covariance + block
    if (effect == "p") {
      person_covariance <- person_covariance + block
    }
  }
  # Row p: the coefficients of the scores in the composite mean of person p.
  n_persons <- nlevels(observed$p)
  mean_coefficients <- matrix(0, n_persons, n)
  for (variable in 1:2) {
    rows <- which(observed$v == variable)
    person <- as.integer(observed$p[rows])
    mean_coefficients[cbind(person, rows)] <-
      weights[[variable]] / tabulate(person, nbins = n_persons)[person]
  }
  error_covariance <- mean_coefficients %*% (score_covariance - person_covariance) %*%
    t(mean_coefficients)
  mean_covariance <- mean_coefficients %*% score_covariance %*% t(mean_coefficients)
  centering <- diag(n_persons) - 1 / n_persons
  tau <- as.vector(weights %*% components$p %*% weights)
  results <- quantities(d$composite_results)
  expect_equal(results[["tau"]], tau)
  # Absolute error: the mean over persons of E(mean - universe score)^2.
  expect_equal(results[["Delta"]], mean(diag(error_covariance)))
  # Relative error: the expected variance of the means less tau.
  expect_equal(
    results[["delta"]], sum(diag(centering %*% mean_covariance)) / (n_persons - 1) - tau
  )
})

test_that("a nested effect's part in relative error is at most its composite", {
  # p x (i:v): variable 1 with four items and one or two scores missing for
  # each person; variable 2 with three items and every score. The variance
  # of i is below zero for variable 2, whose items are in absolute error
  # only.
  layout <- rbind(
    expand.grid(p = 1:6, i = 1:4, v = 1), expand.grid(p = 1:6, i = 1:3, v = 2)
  )
  left_out <- with(
    layout,
    v == 1 & ((p == 1 & i <= 2) | (p == 2 & i >= 3) | (p == 3 & i %in% c(1, 3)) |
      (p == 4 & i %in% c(2, 4)) | (p == 5 & i == 1) | (p == 6 & i == 4))
  )
  observed <- layout[!left_out, ]
  components <- list(p = lower_matrix(1.0, 0.6, 0.8), i = c(0.3, -0.3), pi = c(1.2, 0.9))
  g <- suppressWarnings(g_study_with_components(observed, "p x (i:v)", components))
  weights <- c(.5, .5)
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), weights = weights)

  # The multipliers of each variable from the share of each item in the mean
  # of each person.
  n_persons <- 6
  absolute <- numeric(2)
  relative <- numeric(2)
  for (variable in 1:2) {
    rows <- observed$v == variable
    taken <- table(observed$p[rows], observed$i[rows])
    shares <- taken / rowSums(taken)
    absolute[[variable]] <- sum(shares^2) / n_persons
    relative[[variable]] <- sum(sweep(shares, 2, colMeans(shares))^2) / (n_persons - 1)
  }
  item <- sum(weights^2 * absolute * components$i)
  item_relative <- sum(weights^2 * relative * components$i)
  residual <- sum(weights^2 * absolute * components$pi)
  expect_gt(item_relative, item)

  results <- quantities(d$composite_results)
  expect_equal(results[["Delta"]], item + residual)
  expect_equal(results[["delta"]], item + residual)
})
