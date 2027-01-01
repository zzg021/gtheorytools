# G studies from mean squares or variance components with their sample sizes,
# against the ANOVA G study of the scores and GENOVA's GCOMPONENTS runs, and
# the standard errors expected of a planned G study against hand algebra.

test_that("Mean squares and sample sizes give the ANOVA G study of the scores", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", method = "anova")
  sample_sizes <- c(p = 10, t = 3, r = 4)
  mean_squares <- g$anova_table$mean_square
  names(mean_squares) <- g$anova_table$effect
  from_ms <- g_study_from_summary("p x (r:t)", sample_sizes, mean_squares = mean_squares)
  expect_equal(from_ms$variance_components, g$variance_components)
  expect_equal(from_ms$variance_component_vcov, g$variance_component_vcov)
  expect_equal(from_ms$anova_table$df, g$anova_table$df)
  expect_equal(from_ms$ems_coefficients, g$ems_coefficients)
  expect_output(print(from_ms), "From mean squares and sample sizes")

  # Brennan (2001), Tables F.2 and F.3: the mean squares as GENOVA takes
  # them and the components they give.
  table_f2 <- c(p = 10.2963, t = 24.1000, "r:t" = 8.8556, pt = 4.6185, "pr:t" = 2.3802)
  table_f3 <- c(p = 0.4731, t = 0.3252, "r:t" = 0.6475, pt = 0.5596, "pr:t" = 2.3802)
  from_f2 <- g_study_from_summary("p x (r:t)", sample_sizes, mean_squares = table_f2)
  expect_lt(max(abs(from_f2$variance_component - table_f3)), 1e-4)
  from_f3 <- g_study_from_summary("p x (r:t)", sample_sizes, variance_components = table_f3)
  expect_equal(from_f3$anova_table$mean_square, unname(table_f2), tolerance = 1e-4)
  expect_equal(
    from_f3$variance_component_se, g$variance_component_se, tolerance = 1e-4
  )

  # The D study, with a cut score when the grand mean is given.
  universe_sizes <- c(t = Inf, r = Inf)
  d_sizes <- c(t = 3, r = 4)
  d_scores <- d_study_general(g, "p", universe_sizes, d_sizes, cut_score = 5)
  with_mean <- g_study_from_summary(
    "p x (r:t)", sample_sizes, mean_squares = mean_squares,
    grand_mean = mean(brennan_p_x_r_in_t$score)
  )
  d_summary <- d_study_general(with_mean, "p", universe_sizes, d_sizes, cut_score = 5)
  expect_equal(d_summary$coefficient_results, d_scores$coefficient_results)
  expect_equal(d_summary$cut_score_results, d_scores$cut_score_results)
  expect_error(
    d_study_general(from_ms, "p", universe_sizes, d_sizes, cut_score = 5),
    "give grand_mean"
  )
  expect_error(
    conditional_sem(d_study_general(from_ms, "p", universe_sizes, d_sizes)),
    "holds no scores"
  )

  # Tasks fixed in the G study.
  g_fixed <- g_study_general(
    brennan_p_x_r_in_t, design = "p x (r:t)", method = "anova", fixed = "t"
  )
  from_ms_fixed <- g_study_from_summary(
    "p x (r:t)", sample_sizes, mean_squares = mean_squares, fixed = "t"
  )
  expect_equal(from_ms_fixed$variance_components, g_fixed$variance_components)
  expect_equal(from_ms_fixed$variance_component_vcov, g_fixed$variance_component_vcov)
})

test_that("Components and sample sizes give GENOVA's standard errors", {
  # references/genova-runs/ex7: p x t x r with 600 persons, 5 tasks, and 2
  # raters.
  g <- g_study_from_summary(
    "p x t x r", sample_sizes = c(p = 600, t = 5, r = 2),
    variance_components = c(p = 180, t = 20, r = 5, pt = 100, pr = 10, tr = 50, ptr = 90)
  )
  expect_equal(
    unname(g$variance_component_se[c("p", "t", "r", "ptr")]),
    c(12.4024415, 29.8639369, 13.5819154, 2.5991594),
    tolerance = 1e-8
  )
  # tau, delta, and Delta of three D studies with their standard errors:
  # raters nested within tasks and fixed (ex7-4a), crossed and fixed
  # (ex7-4-1), and nested with 2 of 5 tasks (ex7-4b).
  genova <- list(
    list(
      universe_sizes = c(t = Inf, r = 2), d_design = "p x (r:t)",
      estimate = c(180, 75, 98.75), standard_error = c(12.40244, 2.13631, 13.66182)
    ),
    list(
      universe_sizes = c(t = Inf, r = 2), d_design = NULL,
      estimate = c(185, 72.5, 95), standard_error = c(12.37339, 2.09377, 13.22636)
    ),
    list(
      universe_sizes = c(t = 5, r = Inf), d_design = "p x (r:t)",
      estimate = c(200, 55, 74.75), standard_error = c(12.37140, 1.32595, 8.64210)
    )
  )
  for (run in genova) {
    d_study <- suppressWarnings(d_study_general(
      g, "p", run$universe_sizes, c(t = 2, r = 2), d_design = run$d_design
    ))
    results <- d_study$coefficient_results[1:3, ]
    expect_equal(results$estimate, run$estimate)
    expect_equal(results$standard_error, run$standard_error, tolerance = 1e-6)
  }
})

test_that("Summary input is checked", {
  sizes <- c(p = 10, i = 5)
  expect_error(
    g_study_from_summary("p x i", sizes, mean_squares = c(p = 3, i = 2)),
    "one value for each effect of the design: p, i, pi"
  )
  expect_error(g_study_from_summary("p x i", sizes), "one of the two")
  expect_error(
    g_study_from_summary(
      "p x i", sizes, mean_squares = c(p = 3, i = 2, pi = 1),
      variance_components = c(p = 3, i = 2, pi = 1)
    ),
    "one of the two"
  )
  expect_error(
    g_study_from_summary("p x i", c(p = 10, i = 1), mean_squares = c(p = 3, i = 2, pi = 1)),
    "at least 2"
  )
  expect_error(
    plan_g_study("p x i", sizes, variance_components = c(p = 1, i = -0.2, pi = 1)),
    "must not be negative"
  )
})

test_that("A planned G study has the standard errors of its ANOVA estimates", {
  components <- c(p = 0.5, i = 0.2, pi = 1.5)
  n_p <- 40
  n_i <- 6
  planned <- plan_g_study("p x i", c(p = n_p, i = n_i), variance_components = components)
  expect_equal(planned$variance_component, components)
  expect_output(print(planned), "Planned G study")

  # Under normality a mean square with df degrees of freedom has variance
  # 2 EMS^2 / df, and the mean squares are independent.
  ems <- c(
    p = components[["pi"]] + n_i * components[["p"]],
    i = components[["pi"]] + n_p * components[["i"]],
    pi = components[["pi"]]
  )
  df <- c(p = n_p - 1, i = n_i - 1, pi = (n_p - 1) * (n_i - 1))
  ms_variance <- 2 * ems^2 / df
  expected <- matrix(0, 3, 3, dimnames = list(names(components), names(components)))
  expected["p", "p"] <- (ms_variance[["p"]] + ms_variance[["pi"]]) / n_i^2
  expected["i", "i"] <- (ms_variance[["i"]] + ms_variance[["pi"]]) / n_p^2
  expected["pi", "pi"] <- ms_variance[["pi"]]
  expected["p", "i"] <- ms_variance[["pi"]] / (n_i * n_p)
  expected["p", "pi"] <- -ms_variance[["pi"]] / n_i
  expected["i", "pi"] <- -ms_variance[["pi"]] / n_p
  expected[lower.tri(expected)] <- t(expected)[lower.tri(expected)]
  expect_equal(planned$variance_component_vcov, expected)

  # The standard errors of G and Phi for 10 items, and of the difference in
  # G between 10 and 5 items.
  coefficients <- function(v, n) {
    return(c(v[[1]] / (v[[1]] + v[[3]] / n), v[[1]] / (v[[1]] + (v[[2]] + v[[3]]) / n)))
  }
  comparison <- compare_d_studies_general(
    planned, "p", c(i = Inf), list(i = c(5, 10)), reference = 1
  )
  expect_equal(
    unlist(comparison$scenarios[2, c("se_G", "se_Phi")], use.names = FALSE),
    delta_method_se(function(v) coefficients(v, 10), components, expected),
    tolerance = 1e-6
  )
  expect_equal(
    comparison$scenarios$se_diff_G[2],
    delta_method_se(
      function(v) coefficients(v, 10)[1] - coefficients(v, 5)[1], components, expected
    ),
    tolerance = 1e-6
  )
})

test_that("Balanced summaries reproduce the ANOVA with multiple nesting levels", {
  g <- g_study_general(
    simulated_p_x_a_in_b_x_c_in_d_in_b(), "p x (a:b) x (c:d:b)", method = "anova"
  )
  ms <- g$anova_table$mean_square
  names(ms) <- g$anova_table$effect
  summary <- g_study_from_summary(g$g_design, g$sample_sizes, mean_squares = ms)
  expect_equal(summary$anova_table$df, g$anova_table$df)
  expect_equal(summary$ems_coefficients, g$ems_coefficients)
  expect_equal(summary$variance_component_vcov, g$variance_component_vcov)

  sizes <- c(p = 10000, i = 100)
  assumed <- c(p = 0, i = .1, pi = 2)
  plan <- plan_g_study("p x i", sizes, assumed)
  expect_identical(plan$variance_component, assumed)
  expect_output(print(plan), "p 10000")
  expect_error(plan_g_study("p x i", sizes, c(p = Inf, i = .1, pi = 2)), "finite")
})
