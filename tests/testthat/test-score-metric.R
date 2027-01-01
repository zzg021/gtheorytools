# D-study quantities in the score metric: the error SDs, the signal-noise and
# error-tolerance ratios, the error variance of the grand mean, and
# Phi(lambda), with find_d_designs() for an error SD or Phi(lambda).

# A G-study result with chosen components and sample sizes whose grand mean
# is zero, for the error variance of the grand mean.
make_scored_result <- function(variance_component, g_design, sample_sizes) {
  g <- make_g_study_result(variance_component, g_design, sample_sizes)
  g$scores <- 0
  g$balanced <- TRUE
  return(g)
}

test_that("Phi(lambda) and E/T(lambda) reproduce Brennan's Table 2.12", {
  g <- g_study_general(brennan_p_x_i, design = "p x i", method = "anova")
  grand_mean <- mean(brennan_p_x_i$score)
  d <- d_study_general(
    g, "p", c(i = Inf), c(i = 12), cut_score = c(grand_mean, .6, .7, .8)
  )
  results <- d$cut_score_results

  expect_lt(abs(d$grand_mean - .5583), 5e-5)
  expect_lt(abs(d$grand_mean_variance - .0131), 5e-5)
  expect_lt(
    max(abs(results$squared_difference + d$grand_mean_variance - c(0, .0017, .0201, .0584))),
    5e-5
  )
  # Phi(lambda) is .7245 and .7925 at the first and third cut scores, printed
  # as .725 and .792. The printed E/T(lambda) follow from the printed
  # variances.
  expect_lt(max(abs(results$Phi_lambda - c(.725, .732, .792, .859))), 6e-4)
  expect_lt(max(abs(results$error_tolerance - c(.616, .606, .512, .406))), 1.5e-3)

  # sigma^2(X-bar) from the mean squares: [MS(p) + MS(i) - MS(pi)] / (n_p n_i).
  mean_square <- g$anova_table$mean_square
  expect_equal(
    d$grand_mean_variance, (mean_square[1] + mean_square[2] - mean_square[3]) / 120
  )
})

test_that("The error variance of the grand mean and the signal-noise ratios are GENOVA's", {
  # GENOVA prints the variance of the mean for the D-study sizes, with 600
  # persons, to five decimals. ex7-4-1: p x t x r with 2 tasks and the 2
  # raters fixed.
  components <- c(p = 180, t = 20, r = 5, pt = 100, pr = 10, tr = 50, ptr = 90)
  g <- make_scored_result(components, "p x t x r", c(p = 600, t = 2, r = 2))
  d <- d_study_general(g, "p", c(t = Inf, r = 2), cut_score = 0)
  expect_lt(abs(d$grand_mean_variance - 22.92917), 5e-6)
  signal_noise <- d$precision_results$estimate[3:4]
  expect_lt(max(abs(signal_noise - c(2.55172, 1.94737))), 5e-6)

  # The components of p x (r:t) from those of p x t x r. ex7-4b-r1: the 5
  # tasks fixed, and 1 of 2 raters in each task. ex7-4b: 2 of 5 tasks, with 2
  # raters in each.
  nested <- c(p = 180, t = 20, "r:t" = 55, pt = 100, "pr:t" = 100)
  g <- make_scored_result(nested, "p x (r:t)", c(p = 600, t = 5, r = 1))
  d <- d_study_general(g, "p", c(t = 5, r = 2), cut_score = 0)
  expect_lt(abs(d$grand_mean_variance - 5.86667), 5e-6)
  expect_lt(max(abs(d$precision_results$estimate[3:4] - c(21, 13.54839))), 5e-6)

  g <- make_scored_result(nested, "p x (r:t)", c(p = 600, t = 2, r = 2))
  d <- d_study_general(g, "p", c(t = 5, r = Inf), cut_score = 0)
  expect_lt(abs(d$grand_mean_variance - 20.175), 5e-6)
})

test_that("The grand mean has the error variance of the mean squares and of n x n matrices", {
  # p x (r:t): [MS(p) + MS(t) - MS(pt)] / n with every facet random, and
  # [MS(p) + MS(r:t) - MS(pr:t)] / n with the tasks fixed in the G study.
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", method = "anova")
  mean_square <- g$anova_table$mean_square
  names(mean_square) <- g$anova_table$effect
  d <- d_study_general(g, "p", c(r = Inf, t = Inf), cut_score = 5)
  expect_equal(
    d$grand_mean_variance,
    (mean_square[["p"]] + mean_square[["t"]] - mean_square[["pt"]]) / 120
  )
  g_fixed <- g_study_general(
    brennan_p_x_r_in_t, design = "p x (r:t)", method = "anova", fixed = "t"
  )
  d_fixed <- d_study_general(g_fixed, "p", c(r = Inf), cut_score = 5)
  expect_equal(
    d_fixed$grand_mean_variance,
    (mean_square[["p"]] + mean_square[["r:t"]] - mean_square[["pr:t"]]) / 120
  )

  # Unbalanced p x (i:h): the variance of the mean of all scores from their
  # n x n covariance matrix.
  g <- g_study_general(
    brennan_p_x_i_in_h_unbalanced, design = "p x (i:h)", method = "anova"
  )
  d <- d_study_general(g, "p", c(i = Inf, h = Inf), cut_score = 4)
  design <- g$observed_design
  score_vcov <- matrix(0, nrow(design), nrow(design))
  for (effect in names(g$variance_component)) {
    facets <- strsplit(gsub(":", "", effect, fixed = TRUE), "")[[1]]
    cell <- interaction(design[facets], drop = TRUE)
    score_vcov <- score_vcov + g$variance_component[[effect]] * outer(cell, cell, "==")
  }
  expect_equal(d$grand_mean, mean(brennan_p_x_i_in_h_unbalanced$score))
  expect_equal(d$grand_mean_variance, sum(score_vcov) / nrow(design)^2)
})

test_that("Standard errors of the ratios and of Phi(lambda) are those of the delta method", {
  # p x i x o with 4 items and 2 occasions in the G study, and a D study of 6
  # items and 3 of 5 occasions.
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  universe_sizes <- c(i = Inf, o = 5)
  d_sizes <- c(i = 6, o = 3)
  cut_score <- 4
  d <- d_study_general(g, "p", universe_sizes, d_sizes, cut_score = cut_score)
  effects <- names(g$variance_component)

  precision <- function(components) {
    names(components) <- effects
    estimates <- closed_form_coefficients(components, universe_sizes, d_sizes)
    tau <- estimates[["tau"]]
    errors <- estimates[c("delta", "Delta")]
    return(c(sqrt(errors), tau / errors, sqrt(errors / tau)))
  }
  expect_equal(d$precision_results$estimate, unname(precision(g$variance_component)))
  expect_equal(
    d$precision_results$standard_error,
    delta_method_se(precision, g$variance_component, g$variance_component_vcov),
    tolerance = 1e-6
  )

  # The error variance of the grand mean in the components: each is divided
  # by the product of n over its facets, less 1 over the product of N', with
  # the 10 persons from an infinite population.
  sample_sizes <- c(p = 10, i = 4, o = 2)
  all_universe_sizes <- c(p = Inf, universe_sizes)
  mean_weights <- vapply(
    effects,
    function(effect) {
      facets <- strsplit(effect, "")[[1]]
      return(1 / prod(sample_sizes[facets]) - 1 / prod(all_universe_sizes[facets]))
    },
    numeric(1)
  )
  mean_variance <- sum(mean_weights * g$variance_component)
  expect_equal(d$grand_mean_variance, mean_variance)

  cut_score_quantities <- function(parameters) {
    components <- parameters[seq_along(effects)]
    names(components) <- effects
    grand_mean <- parameters[[length(parameters)]]
    estimates <- closed_form_coefficients(components, universe_sizes, d_sizes)
    tolerance <- estimates[["tau"]] + (grand_mean - cut_score)^2 -
      sum(mean_weights * components)
    Delta <- estimates[["Delta"]]
    return(c(sqrt(Delta / tolerance), tolerance / (tolerance + Delta)))
  }
  parameters <- c(g$variance_component, mean(brennan_p_x_i_x_o$score))
  expect_equal(
    unlist(d$cut_score_results[c("error_tolerance", "Phi_lambda")], use.names = FALSE),
    cut_score_quantities(parameters)
  )
  parameter_vcov <- matrix(0, length(parameters), length(parameters))
  parameter_vcov[seq_along(effects), seq_along(effects)] <- g$variance_component_vcov
  parameter_vcov[length(parameters), length(parameters)] <- mean_variance
  expect_equal(
    unlist(d$cut_score_results[c("se_error_tolerance", "se_Phi_lambda")], use.names = FALSE),
    delta_method_se(cut_score_quantities, parameters, parameter_vcov),
    tolerance = 1e-6
  )
})

test_that("Comparisons carry Phi(lambda), and designs are selected by it and by an error SD", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  universe_sizes <- c(i = Inf, o = Inf)
  comparison <- compare_d_studies_general(
    g, "p", universe_sizes, list(i = c(4, 8, 16), o = 1:2), cut_score = 4
  )
  d <- d_study_general(g, "p", universe_sizes, c(i = 8, o = 2), cut_score = 4)
  expect_equal(
    unlist(comparison$scenarios[5, c("Phi_lambda", "se_Phi_lambda")], use.names = FALSE),
    unlist(d$cut_score_results[c("Phi_lambda", "se_Phi_lambda")], use.names = FALSE)
  )

  # sigma(Delta) of each D study from the closed form; a target equal to one
  # of them selects that D study.
  sigma_Delta <- vapply(
    seq_len(6),
    function(row) {
      d_sizes <- unlist(comparison$scenarios[row, c("i", "o")])
      estimates <- closed_form_coefficients(g$variance_component, universe_sizes, d_sizes)
      return(sqrt(estimates[["Delta"]]))
    },
    numeric(1)
  )
  selection <- find_d_designs(comparison, "Delta", target = sigma_Delta[2])
  expect_identical(selection$meets_target, sigma_Delta <= sigma_Delta[2])
  expect_equal(selection$designs$sigma_Delta, sigma_Delta[selection$meets_target])

  target <- mean(sort(comparison$scenarios$Phi_lambda)[3:4])
  selection <- find_d_designs(comparison, "Phi_lambda", target = target)
  expect_identical(selection$meets_target, comparison$scenarios$Phi_lambda >= target)

  expect_error(find_d_designs(comparison, "Delta", target = 0), "single positive number")
  expect_error(
    find_d_designs(
      compare_d_studies_general(g, "p", universe_sizes, list(i = 4, o = 1)),
      "Phi_lambda", target = 0.8
    ),
    "must be one of \"G\", \"Phi\", \"delta\", \"Delta\""
  )
})

test_that("Cut scores are checked", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  universe_sizes <- c(i = Inf, o = Inf)
  expect_error(
    d_study_general(g, "p", universe_sizes, cut_score = "4"), "finite numbers"
  )
  expect_error(
    compare_d_studies_general(g, "p", universe_sizes, list(i = 4, o = 1), cut_score = 4:5),
    "one number in a comparison"
  )
  # The G study has 2 occasions, and the universe of generalization has 1.
  expect_error(
    suppressWarnings(
      d_study_general(g, "p", c(i = Inf, o = 1), c(i = 4, o = 1), cut_score = 4)
    ),
    "more than its universe size"
  )
  g_unbalanced <- g_study_general(
    brennan_p_x_i_in_h_unbalanced, design = "p x (i:h)", method = "anova"
  )
  expect_error(
    d_study_general(g_unbalanced, "p", c(i = Inf, h = 3), c(i = 2, h = 3), cut_score = 4),
    "requires every universe size to be Inf"
  )
  g_variables <- g_study_general(
    brennan_p_x_i_x_v, design = "p x i x v", method = "anova", variables = "v"
  )
  expect_error(
    d_study_general(g_variables, "p", c(i = Inf), c(i = 8), cut_score = 4),
    "without variables"
  )
})

test_that("A negative squared tolerance cannot qualify a design for a cut score", {
  g <- g_study_from_summary(
    "p x i", c(p = 10, i = 2), variance_components = c(p = .1, i = 1, pi = 1),
    grand_mean = 3
  )
  expect_warning(
    d <- d_study_general(g, "p", c(i = Inf), c(i = 5), cut_score = c(3, 4)),
    "negative at cut score"
  )
  expect_equal(d$cut_score_results$squared_difference, c(-.56, .44))
  expect_true(is.na(d$cut_score_results$Phi_lambda[1]))
  expect_equal(d$cut_score_results$Phi_lambda[2], .54 / .94)
  comparison <- suppressWarnings(compare_d_studies_general(
    g, "p", c(i = Inf), list(i = c(5, 20)), cut_score = 3, cost = ~ i
  ))
  selection <- find_d_designs(comparison, "Phi_lambda", target = .8, budget = 20)
  expect_null(selection$best)
  expect_equal(nrow(selection$designs), 0L)
  expect_true(all(is.na(selection$meets_target)))
})
