# summary(), coef(), vcov(), confint(), and as.data.frame(), against Brennan's
# (2001) printed intervals, Eqs. 6.17 and 6.18 computed from the mean squares
# of each design, and the tables of the results.

universe <- c(t = Inf, r = Inf)

# The Satterthwaite interval of sum(k * mean_square).
interval_from_mean_squares <- function(k, mean_square, df, level) {
  estimate <- sum(k * mean_square)
  nu <- estimate^2 / sum((k * mean_square)^2 / df)
  tails <- c(1 - (1 - level) / 2, (1 - level) / 2)
  return(nu * estimate / qchisq(tails, nu))
}

test_that("Component intervals are those of Brennan's Table 6.4", {
  dat <- brennan_p_x_r_in_t
  dat$i <- paste(dat$t, dat$r)
  printed <- rbind(p = c(.335, 2.022), i = c(.504, 2.326), pi = c(2.350, 3.388))
  for (method in c("anova", "reml")) {
    g <- g_study_general(dat[c("p", "i", "score")], design = "p x i", method = method)
    intervals <- confint(g, level = 0.80)
    expect_identical(dimnames(intervals), list(c("p", "i", "pi"), c("10 %", "90 %")))
    expect_lt(max(abs(intervals - printed)), 5e-4)
  }
})

test_that("Component intervals follow Eqs. 6.17 and 6.18", {
  # Mean squares in the order p, t, r:t, pt, pr:t, with n_p = 10, n_t = 3, and
  # n_r = 4.
  ms_weights <- rbind(
    p = c(1, 0, 0, -1, 0) / 12,
    t = c(0, 1, -1, -1, 1) / 40,
    "r:t" = c(0, 0, 1, 0, -1) / 10,
    pt = c(0, 0, 0, 1, -1) / 4,
    "pr:t" = c(0, 0, 0, 0, 1)
  )
  expect_intervals <- function(g, ms_weights, level) {
    table <- g$anova_table[match(c("p", "t", "r:t", "pt", "pr:t"), g$anova_table$effect), ]
    expected <- t(apply(
      ms_weights, 1, interval_from_mean_squares,
      mean_square = table$mean_square, df = table$df, level = level
    ))
    intervals <- confint(g, level = level)
    expect_setequal(rownames(intervals), rownames(ms_weights))
    expect_equal(unname(intervals[rownames(ms_weights), ]), unname(expected))
  }
  design <- "p x (r:t)"
  g <- g_study_general(brennan_p_x_r_in_t, design = design, method = "anova")
  expect_intervals(g, ms_weights, 0.95)

  # With t fixed, sigma^2(p | t) = sigma^2(p) + sigma^2(pt) / 3.
  g_fixed <- g_study_general(brennan_p_x_r_in_t, design = design, method = "anova", fixed = "t")
  fixed_weights <- ms_weights[c("p", "r:t", "pt", "pr:t"), ]
  fixed_weights["p", ] <- ms_weights["p", ] + ms_weights["pt", ] / 3
  expect_intervals(g_fixed, fixed_weights, 0.90)

  g_reml <- g_study_general(brennan_p_x_r_in_t, design = design)
  expect_equal(confint(g_reml), confint(g)[rownames(confint(g_reml)), ], tolerance = 1e-3)

  g_jackknife <- g_study_general(
    brennan_p_x_r_in_t, design = design, method = "anova", jackknife = "p"
  )
  table <- g_jackknife$variance_components
  nu <- 2 * (table$variance_estimate / table$standard_error)^2
  expected <- nu * table$variance_estimate / cbind(qchisq(.975, nu), qchisq(.025, nu))
  expect_equal(unname(confint(g_jackknife)), expected)

  g_zero <- g_study_from_summary(
    "p x i", c(p = 20, i = 5), mean_squares = c(p = 3, i = 0.5, pi = 1)
  )
  expect_identical(unname(is.na(confint(g_zero)[, 1])), c(FALSE, TRUE, FALSE))
})

test_that("Assumed components give expected SEs without confidence intervals", {
  g <- plan_g_study("p x i", c(p = 30, i = 5), c(p = .5, i = .1, pi = 1))
  d <- d_study_general(g, "p", c(i = Inf), c(i = 5))
  expect_false("lower" %in% names(as.data.frame(summary(g))))
  expect_true(all(is.finite(d$coefficient_results$standard_error)))
  expect_error(confint(g), "assumed components")
  expect_error(confint(d), "assumed components")
})

test_that("The intervals of several variables are those of each variable", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  intervals <- confint(g, level = 0.80)
  for (level in c("1", "2")) {
    dat <- brennan_p_x_i_x_v[brennan_p_x_i_x_v$v == level, c("p", "i", "score")]
    g_level <- g_study_general(dat, design = "p x i", method = "anova")
    rows <- paste0(c("p", "i", "pi"), "[", level, ",", level, "]")
    expect_equal(unname(intervals[rows, ]), unname(confint(g_level, level = 0.80)))
    percents <- summary(g)$variance_components
    percents <- percents[percents$variable_1 == level & percents$variable_2 == level, ]
    expect_equal(percents$percent, summary(g_level)$variance_components$percent)
  }
  expect_identical(nrow(intervals), 6L)
  expect_equal(unname(coef(g)), g$variance_components$estimate)
  expect_identical(names(coef(g))[1:3], c("p[1,1]", "p[1,2]", "p[2,2]"))
  expect_equal(confint(g, 3), confint(g, "p[2,2]"))
  expect_error(confint(g, 2), "Intervals are available for")
  expect_equal(unname(sqrt(diag(vcov(g)))), g$variance_components$standard_error)
  expect_identical(rownames(vcov(g)), names(coef(g)))
})

test_that("coef() and vcov() are the reported components and their covariance", {
  expect_reported <- function(g) {
    table <- g$variance_components[!is.na(g$variance_components$variance_estimate), ]
    estimates <- coef(g)
    expect_setequal(names(estimates), table$effect)
    expect_equal(unname(estimates[table$effect]), table$variance_estimate)
    expect_identical(rownames(vcov(g)), names(estimates))
    expect_equal(unname(sqrt(diag(vcov(g)))[table$effect]), table$standard_error)
  }
  design <- "p x (r:t)"
  expect_reported(g_study_general(brennan_p_x_r_in_t, design = design))
  expect_reported(g_study_general(brennan_p_x_r_in_t, design = design, fixed = "t"))

  # The effects of a keyword design are in another order.
  g <- g_study(
    brennan_p_x_r_in_t, p = "p", f1 = "t", f2 = "r", score = "score",
    design = "partially_nested", method = "anova"
  )
  expect_reported(g)
  general <- g_study_general(brennan_p_x_r_in_t, design = design, method = "anova")
  effects <- c(P = "p", F1 = "t", PxF1 = "pt", "F2:F1" = "r:t", "F2:F1xP" = "pr:t")
  expect_equal(unname(vcov(g)), unname(vcov(general)[effects, effects]))
  expect_equal(unname(confint(g)), unname(confint(general)[effects, ]))
  expect_identical(rownames(confint(g, c("PxF1", "P"))), c("PxF1", "P"))
  expect_identical(rownames(confint(g, 2)), "F1")
})

test_that("Unbalanced data and logit models have no Satterthwaite intervals", {
  g <- g_study_general(brennan_i_in_p_unbalanced, design = "i:p", method = "anova")
  expect_error(confint(g), "balanced data")
  expect_false("lower" %in% names(summary(g)$variance_components))
  g_logit <- g_study_general(
    brennan_p_x_i, design = "p x i", family = "binomial", method = "ml"
  )
  expect_error(confint(g_logit), "family = \"gaussian\"")
  expect_equal(sum(summary(g_logit)$variance_components$percent), 100)
  expect_error(confint(g, level = 95), "level must be a number between 0 and 1")
})

test_that("The fixed logistic residual has no credible interval", {
  g <- g_study_general(brennan_p_x_i, "p x i", method = "anova")
  g$method <- "bayes"
  for (family in c("binomial", "ordinal")) {
    g$family <- family
    fit <- with_draws(g)
    expect_true(all(is.na(confint(fit, "pi"))))
    expect_true(all(is.na(as.data.frame(summary(fit, level = .5))[3, c("lower", "upper")])))
  }
})

test_that("The intervals of G and Phi are those of the plot", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  d <- d_study_general(g, "p", universe, c(t = 3, r = 4))
  table <- d$coefficient_results
  rows <- match(c("G", "Phi"), table$quantity)
  half_width <- qnorm(0.975) * table$standard_error[rows]
  expect_equal(
    unname(confint(d)),
    cbind(pmax(table$estimate[rows] - half_width, 0), pmin(table$estimate[rows] + half_width, 1))
  )
  comparison <- compare_d_studies_general(g, "p", universe, list(t = 3, r = 4))
  plotted <- .estimate_intervals(comparison, "Phi")
  expect_equal(unname(confint(d, "Phi")[1, ]), c(plotted$lower, plotted$upper))
  expect_equal(unname(coef(d)), table$estimate)
  expect_identical(names(coef(d)), table$quantity)
  expect_equal(confint(d, 5:4), confint(d, c("Phi", "G")))
  expect_error(confint(d, 1), "Intervals are available for")
  expect_error(confint(d, "tau"), "Intervals are available for")
})

test_that("Bayesian intervals are quantiles of the draws at each level", {
  g <- with_draws(g_study_general(
    brennan_p_x_r_in_t, design = "p x (r:t)", method = "anova"
  ))
  g$method <- "bayes"
  draws <- g$variance_component_draws
  intervals <- confint(g, level = 0.5)
  expect_equal(unname(intervals[, 1]), unname(apply(draws, 2, quantile, probs = 0.25)))
  expect_equal(unname(intervals[, 2]), unname(apply(draws, 2, quantile, probs = 0.75)))

  # With t fixed, each draw of sigma^2(p | t) is that of p plus a third of pt.
  g$fixed_facets <- "t"
  p_draws <- draws[, "p"] + draws[, "pt"] / 3
  expect_equal(unname(confint(g, "p", 0.5)[1, ]), unname(quantile(p_draws, c(.25, .75))))
  g$fixed_facets <- character(0)

  d <- d_study_general(g, "p", universe, c(t = 3, r = 4))
  expect_equal(
    unname(confint(d, level = 0.5)["G", ]),
    unname(quantile(d$coefficient_draws[, "G"], c(.25, .75)))
  )

  # A summary keeps the stored level, which its D studies use.
  expect_identical(summary(g, level = 0.5)$bayes_settings$level, 0.8)
  expect_equal(summary(g)$variance_components$lower, unname(confint(g, level = 0.8)[, 1]))
})

test_that("The summary of a G study adds percents, intervals, and the fit", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  table <- summary(g, level = 0.80)$variance_components
  estimate <- g$variance_components$variance_estimate
  expect_equal(table$percent, 100 * estimate / sum(estimate))
  expect_equal(table$upper, unname(confint(g, level = 0.80)[table$effect, 2]))
  expect_output(print(summary(g, level = 0.80)), "80% Satterthwaite intervals")
  expect_output(print(summary(g)), "Convergence code: 0")
  expect_false(any(grepl("Convergence", capture.output(print(g)))))
  expect_identical(
    d_study_general(summary(g), "p", universe, c(t = 3, r = 4))$coefficient_results,
    d_study_general(g, "p", universe, c(t = 3, r = 4))$coefficient_results
  )
})

test_that("A D-study summary adds the component and precision tables", {
  titles <- c(
    "D-study single-observation variance components:", "D-study mean-score variance components:",
    "Error SDs and signal-noise ratios:"
  )
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  d <- d_study_general(g, "p", universe, c(t = 3, r = 4))
  printed <- capture.output(print(d))
  expect_true("G coefficient and dependability:" %in% printed)
  expect_false(any(titles %in% printed))
  expect_true(all(c(printed, titles) %in% capture.output(print(summary(d)))))

  g_v <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  d_v <- d_study_general(g_v, "p", c(i = Inf), c(i = 8))
  printed <- capture.output(print(d_v))
  expect_true("Each variable:" %in% printed)
  expect_false("Universe scores (tau):" %in% printed)
  summary_lines <- capture.output(print(summary(d_v)))
  expect_true(all(c(printed, "Universe scores (tau):") %in% summary_lines))
})

test_that("Summaries of compared D studies have standard errors", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  comparison <- compare_d_studies_general(g, "p", universe, list(t = c(3, 6), r = 4))
  expect_false(any(grepl("se_G", capture.output(print(comparison)))))
  expect_output(print(summary(comparison)), "se_G +Phi +se_Phi")
  expect_output(print(summary(find_d_designs(comparison, "G", 0.5))), "se_G +Phi +se_Phi")

  cuts <- compare_d_studies_general(g, "p", universe, list(t = 3, r = 4), cut_score = 5)
  expect_output(print(summary(find_d_designs(cuts, "Phi_lambda", 0))), "se_Phi_lambda")
  draws <- compare_d_studies_general(with_draws(g), "p", universe, list(t = 3, r = 4))
  expect_output(print(summary(draws)), "se_G +lower_G")
  expect_output(print(summary(draws)), "se_Phi")
})

test_that("A selection shows each variable only for selected designs", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  comparison <- compare_d_studies_general(g, "p", c(i = Inf), list(i = c(4, 8)))
  selection <- find_d_designs(comparison, "G", .65)
  expect_identical(selection$designs$scenario, 2L)
  variables <- comparison$variable_scenarios
  expect_equal(summary(selection)$variable_scenarios, variables[variables$scenario == 2, ])
  expect_output(print(summary(selection)), "Each variable")
})

test_that("Conditional SEM summaries describe the available estimates", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  sem <- conditional_sem(d_study_general(g, "p", universe, c(t = 3, r = 4)))
  distribution <- summary(sem)$distribution
  expect_equal(distribution$median[1], median(sem$results$sem_Delta))
  expect_equal(distribution$n_available[2], sum(!is.na(sem$results$sem_delta)))
  expect_output(print(summary(sem)), "Distribution over the 10 levels of p")
})

test_that("as.data.frame() gives the main table of each result", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  d <- d_study_general(g, "p", universe, c(t = 3, r = 4))
  comparison <- compare_d_studies_general(g, "p", universe, list(t = c(3, 6), r = 4))
  expect_identical(as.data.frame(g), g$variance_components)
  expect_identical(as.data.frame(d), d$coefficient_results)
  expect_identical(as.data.frame(comparison), comparison$scenarios)
  selection <- find_d_designs(comparison, "G", 0.5)
  expect_identical(as.data.frame(selection), selection$designs)
  expect_identical(as.data.frame(conditional_sem(d)), conditional_sem(d)$results)

  g_v <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  d_v <- d_study_general(g_v, "p", c(i = Inf), c(i = 8))
  table <- as.data.frame(d_v)
  expect_identical(unique(table$variable), c("composite", "1", "2"))
  expect_equal(table$estimate[1:5], unname(coef(d_v)))
  expect_equal(confint(d_v, 4), confint(d_v, "G"))
  expect_equal(unname(confint(d_v)["G", 1]),
               table$estimate[4] - qnorm(.975) * table$standard_error[4])
})
