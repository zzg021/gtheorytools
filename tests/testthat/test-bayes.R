# method = "bayes": D studies from posterior draws against the D study of each
# draw, and the posterior of p x i against its calculation on a grid.

# A G study given 7 draws of its variance components, as a Bayesian G study has
# them.
with_draws <- function(g, level = 0.8, two_levels = character(0)) {
  effects <- names(g$variance_component)
  set.seed(1)
  draws <- matrix(rexp(7 * length(effects)), nrow = 7, dimnames = list(NULL, effects))
  g$variance_component_draws <- draws
  g$variance_component_vcov <- cov(draws)
  has_two_levels <- effects %in% two_levels
  names(has_two_levels) <- effects
  g$bayes_settings <- list(level = level, has_two_levels = has_two_levels)
  return(g)
}

# The D study from draws has the estimates of the D study of each draw, and its
# tables their medians, standard deviations, and quantiles.
expect_d_study_of_each_draw <- function(g, universe_sizes, d_sizes = NULL, d_design = NULL) {
  g_draws <- with_draws(g)
  d <- d_study_general(
    g_draws, object_of_measurement = "p", universe_sizes = universe_sizes,
    d_sizes = d_sizes, d_design = d_design
  )
  tables <- c(
    "coefficient_results", "single_obs_results", "d_mean_results", "equal_error_results"
  )
  estimates <- list()
  for (k in 1:7) {
    g$variance_component <- g_draws$variance_component_draws[k, ]
    d_k <- d_study_general(
      g, object_of_measurement = "p", universe_sizes = universe_sizes,
      d_sizes = d_sizes, d_design = d_design
    )
    estimates$coefficient_results <- rbind(
      estimates$coefficient_results, d_k$coefficient_results$estimate
    )
    estimates$single_obs_results <- rbind(
      estimates$single_obs_results, d_k$single_obs_results$single_obs_estimate
    )
    estimates$d_mean_results <- rbind(
      estimates$d_mean_results, d_k$d_mean_results$mean_score_estimate
    )
    estimates$equal_error_results <- rbind(
      estimates$equal_error_results, d_k$equal_error_results$estimate
    )
  }
  expect_equal(unname(d$coefficient_draws), estimates$coefficient_results)
  estimate_columns <- c(
    "estimate", "single_obs_estimate", "mean_score_estimate", "estimate"
  )
  for (k in which(tables %in% names(estimates))) {
    table <- d[[tables[k]]]
    draws <- estimates[[tables[k]]]
    expect_equal(table[[estimate_columns[k]]], apply(draws, 2, median))
    expect_equal(table$standard_error, apply(draws, 2, sd))
    expect_equal(table$lower, apply(draws, 2, quantile, probs = 0.1))
    expect_equal(table$upper, apply(draws, 2, quantile, probs = 0.9))
  }
  return(invisible(NULL))
}

# The posterior quantiles of the variance components of a balanced p x i
# design on a grid of standard deviations, without sampling. The sums of
# squares are independent, and the likelihood of SS(alpha) is that of
# EMS(alpha) times a chi-square with df(alpha) degrees of freedom (Brennan
# 2001, Eq. 3.24) when the prior of the grand mean is flat; the Student-t
# prior that brms gives the grand mean is flat over the range of the data.
# Each standard deviation has the default half Student-t prior.
grid_posterior_p_x_i <- function(dat, probabilities) {
  n_p <- nlevels(factor(dat$p))
  n_i <- nlevels(factor(dat$i))
  grand_mean <- mean(dat$score)
  ss_p <- n_i * sum((tapply(dat$score, dat$p, mean) - grand_mean)^2)
  ss_i <- n_p * sum((tapply(dat$score, dat$i, mean) - grand_mean)^2)
  ss_pi <- sum((dat$score - grand_mean)^2) - ss_p - ss_i
  df_p <- n_p - 1
  df_i <- n_i - 1
  prior_scale <- sd(dat$score)
  log_prior <- function(sd_values) {
    return(dt(sd_values / prior_scale, df = 3, log = TRUE))
  }
  log_likelihood <- function(ss, df, ems) {
    return(-(df * log(ems) + ss / ems) / 2)
  }

  sd_p <- seq(0.0025, 2.5, length.out = 500)
  sd_i <- sd_p
  sd_pi <- seq(0.25, 0.55, length.out = 121)
  weight_p <- numeric(length(sd_p))
  weight_i <- numeric(length(sd_i))
  weight_pi <- numeric(length(sd_pi))
  # Adding 60 to each log density keeps exp() from underflowing; the constant
  # cancels when the weights are normalized.
  for (k in seq_along(sd_pi)) {
    residual <- sd_pi[[k]]^2
    density_p <- exp(
      log_likelihood(ss_p, df_p, residual + n_i * sd_p^2) + log_prior(sd_p) + 60
    )
    density_i <- exp(
      log_likelihood(ss_i, df_i, residual + n_p * sd_i^2) + log_prior(sd_i) + 60
    )
    density_pi <- exp(
      log_likelihood(ss_pi, df_p * df_i, residual) + log_prior(sd_pi[[k]]) + 60
    )
    weight_p <- weight_p + density_p * sum(density_i) * density_pi
    weight_i <- weight_i + density_i * sum(density_p) * density_pi
    weight_pi[[k]] <- sum(density_p) * sum(density_i) * density_pi
  }

  grid_quantiles <- function(sd_values, weights) {
    cumulative <- cumsum(weights) / sum(weights)
    return(vapply(
      probabilities,
      function(probability) sd_values[[which(cumulative >= probability)[[1]]]]^2,
      numeric(1)
    ))
  }
  return(rbind(
    p = grid_quantiles(sd_p, weight_p),
    i = grid_quantiles(sd_i, weight_i),
    pi = grid_quantiles(sd_pi, weight_pi)
  ))
}

test_that("A D study from draws is the D study of each draw", {
  g_prt <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  expect_d_study_of_each_draw(g_prt, c(r = Inf, t = Inf), c(r = 4, t = 3))
  expect_d_study_of_each_draw(g_prt, c(r = 8, t = 3), c(r = 4, t = 3))
  g_fixed <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", fixed = "t")
  expect_d_study_of_each_draw(g_fixed, c(r = Inf), c(r = 4))
  g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  expect_d_study_of_each_draw(g_pio, c(i = Inf, o = Inf), c(i = 4, o = 2), "p x (i:o)")
  # The limit as the items grow, with the sizes of equal error.
  expect_d_study_of_each_draw(g_pio, c(i = Inf, o = Inf), c(i = Inf, o = 2))

  # The G-study pattern of missing scores.
  g_pi <- g_study_general(brennan_p_x_i_missing, design = "p x i")
  expect_d_study_of_each_draw(g_pi, c(i = Inf))
})

test_that("Quantities that use an effect with 2 levels have no posterior SD", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  g_draws <- with_draws(g, two_levels = c("o", "po", "io"))
  sizes <- c(i = 4, o = 2)
  d <- d_study_general(g_draws, "p", c(i = Inf, o = Inf), sizes)
  # po is in relative error, and o and io are in absolute error.
  expect_identical(
    is.na(d$coefficient_results$standard_error), c(FALSE, TRUE, TRUE, FALSE, FALSE)
  )
  has_no_sd <- d$d_mean_results$effect[is.na(d$d_mean_results$standard_error)]
  expect_setequal(has_no_sd, c("o", "po", "io"))
  # With occasions fixed, po is in the universe-score variance, and items for
  # each occasion, i:o, contain i and io.
  d <- d_study_general(g_draws, "p", c(i = Inf, o = 2), sizes, "p x (i:o)")
  expect_identical(
    is.na(d$coefficient_results$standard_error), c(TRUE, FALSE, TRUE, FALSE, FALSE)
  )
  expect_false(anyNA(d$coefficient_results[c("lower", "upper")]))
})

test_that("Comparisons carry the draws, and designs are selected by probability", {
  g <- g_study(
    brennan_p_x_r_in_t, p = "p", f1 = "t", f2 = "r", design = "partially_nested"
  )
  g$general <- with_draws(g$general)
  universe_sizes <- c(F1 = Inf, F2 = Inf)
  d_sizes <- data.frame(F1 = c(1, 3, 6), F2 = c(12, 4, 2.5))
  expect_warning(
    comparison <- compare_d_studies(
      g, universe_sizes = universe_sizes, d_sizes = d_sizes, reference = 2
    ),
    "1 of 3 D-study scenarios failed"
  )
  d <- d_study(g, universe_sizes = universe_sizes, d_sizes = c(F1 = 3, F2 = 4))
  expect_equal(comparison$coefficient_draws[[2]], d$coefficient_draws)
  interval_columns <- c("lower_G", "upper_G", "lower_Phi", "upper_Phi")
  expect_equal(
    unname(unlist(comparison$scenarios[2, interval_columns])),
    c(t(as.matrix(d$coefficient_results[4:5, c("lower", "upper")])))
  )

  # The difference from the second D study in each draw.
  first <- d_study(g, universe_sizes = universe_sizes, d_sizes = c(F1 = 1, F2 = 12))
  for (quantity in c("G", "Phi")) {
    difference <- first$coefficient_draws[, quantity] - d$coefficient_draws[, quantity]
    expect_equal(
      unname(unlist(comparison$scenarios[
        1, paste0(c("diff_", "se_diff_", "lower_diff_", "upper_diff_"), quantity)
      ])),
      unname(c(median(difference), sd(difference), quantile(difference, c(0.1, 0.9))))
    )
  }

  # A target between the third and fourth largest of the 7 draws of G.
  G_draws <- sort(d$coefficient_draws[, "G"], decreasing = TRUE)
  target <- mean(G_draws[3:4])
  selection <- find_d_designs(comparison, coefficient = "G", target = target, probability = 0)
  expect_equal(selection$designs$posterior_probability[2], 3 / 7)
  expect_identical(selection$meets_target, c(TRUE, TRUE, NA))
  selection <- find_d_designs(comparison, coefficient = "G", target = target, probability = 0.5)
  expect_false(selection$meets_target[2])
})

test_that("Error SDs and ratios are those of each draw, and an error SD is selected by probability", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  g_draws <- with_draws(g, two_levels = "po")
  universe_sizes <- c(i = Inf, o = Inf)
  d <- d_study_general(g_draws, "p", universe_sizes, c(i = 4, o = 2))
  draws <- d$coefficient_draws
  errors <- draws[, c("delta", "Delta")]
  precision_draws <- cbind(sqrt(errors), draws[, "tau"] / errors, sqrt(errors / draws[, "tau"]))
  expect_equal(d$precision_results$estimate, unname(apply(precision_draws, 2, median)))
  expect_equal(
    d$precision_results$lower, unname(apply(precision_draws, 2, quantile, probs = 0.1))
  )
  # po is in both error variances.
  expect_true(all(is.na(d$precision_results$standard_error)))
  d <- d_study_general(with_draws(g), "p", universe_sizes, c(i = 4, o = 2))
  expect_equal(d$precision_results$standard_error, unname(apply(precision_draws, 2, sd)))

  # A target between the third and fourth smallest of the 7 draws of
  # sigma(Delta).
  comparison <- compare_d_studies_general(
    g_draws, "p", universe_sizes, list(i = c(4, 8), o = 2)
  )
  sigma_draws <- sort(sqrt(draws[, "Delta"]))
  target <- mean(sigma_draws[3:4])
  selection <- find_d_designs(comparison, "Delta", target = target, probability = 0.4)
  expect_equal(selection$designs$posterior_probability[1], 3 / 7)
  expect_true(all(selection$meets_target))
  selection <- find_d_designs(comparison, "Delta", target = target, probability = 0.5)
  expect_false(selection$meets_target[1])

  expect_error(
    d_study_general(g_draws, "p", universe_sizes, c(i = 4, o = 2), cut_score = 4),
    "method = \"reml\" or \"anova\""
  )
})

test_that("Differences between sets and from the best design within a budget are taken in each draw", {
  g <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
  g_draws <- with_draws(g)
  universe_sizes <- c(i = Inf, o = Inf)
  crossed <- compare_d_studies_general(
    g_draws, "p", universe_sizes, list(i = c(4, 8), o = 2), cost = ~ i * o
  )
  nested <- compare_d_studies_general(
    g_draws, "p", universe_sizes, c(i = 4, o = 2), d_design = "p x (i:o)", cost = ~ i * o
  )
  combined <- combine_d_studies(crossed, nested, reference = 1)
  draws <- combined$coefficient_draws
  difference <- draws[[3]][, "G"] - draws[[1]][, "G"]
  third <- combined$scenarios[3, ]
  expect_equal(third$diff_G, median(difference))
  expect_equal(third$se_diff_G, sd(difference))
  expect_equal(third$lower_diff_G, unname(quantile(difference, 0.1)))
  expect_equal(third$upper_diff_G, unname(quantile(difference, 0.9)))

  # The smallest median sigma(Delta) at a cost of 8 or less.
  selection <- find_d_designs(combined, "Delta", budget = 8)
  affordable <- c(1, 3)
  best <- affordable[which.min(combined$scenarios$Delta[affordable])]
  other <- setdiff(affordable, best)
  expect_equal(selection$best, best)
  difference <- sqrt(draws[[other]][, "Delta"]) - sqrt(draws[[best]][, "Delta"])
  row <- selection$designs[selection$designs$scenario == other, ]
  expect_equal(row$diff_best, median(difference))
  expect_equal(row$se_diff_best, sd(difference))
  expect_equal(row$lower_diff_best, unname(quantile(difference, 0.1)))
})

test_that("Arguments of method = \"bayes\" are checked", {
  expect_error(
    g_study_general(brennan_p_x_i, design = "p x i", bayes_options = list(seed = 1)),
    "bayes_options is for method"
  )
  for (family in c("binomial", "ordinal")) {
    expect_error(
      g_study_general(brennan_p_x_i, design = "p x i", method = "bayes", family = family),
      "for continuous scores"
    )
  }
  comparison <- compare_d_studies_general(
    g_study_general(brennan_p_x_i, design = "p x i"), object_of_measurement = "p",
    universe_sizes = c(i = Inf), d_sizes = list(i = 12)
  )
  expect_error(
    find_d_designs(comparison, coefficient = "G", target = 0.8, probability = 0.9),
    "probability needs a comparison"
  )

  skip_if_not_installed("brms")
  expect_error(.resolve_bayes_options(list(Iter = 2000)), "Iter is not iter")
  expect_error(.resolve_bayes_options(list(2000)), "must be a named list")
  expect_error(.resolve_bayes_options(list(level = 95)), "between 0 and 1")
  expect_error(.resolve_bayes_options(list(prior = "normal(0, 1)")), "brms::set_prior")
  dat <- brennan_p_x_i
  dat$score <- 1
  expect_error(
    g_study_general(dat, design = "p x i", method = "bayes"), "not all equal"
  )
})

test_that("A prior replaces the default of its class or is added to the defaults", {
  skip_if_not_installed("brms")
  default_prior <- "student_t(3, 0, 2)"
  prior <- .brms_prior(brms::set_prior("normal(0, 1)", class = "sd", group = "p"), 2)
  expect_identical(prior$prior, c(default_prior, default_prior, "normal(0, 1)"))
  expect_identical(prior$group, c("", "", "p"))
  prior <- .brms_prior(brms::set_prior("exponential(1)", class = "sd"), 2)
  expect_identical(prior$prior, c(default_prior, "exponential(1)"))
  expect_identical(prior$class, c("sigma", "sd"))
})

# Each sampled quantile is within 8 percent of the grid. From 20000 draws the
# largest error was below 4 percent with each of 12 seeds, and a prior with
# twice the default scale moves a quantile by up to 11 percent.
test_that("The posterior of p x i agrees with its grid calculation (Table 2.3)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  g <- g_study(
    brennan_p_x_i, p = "p", f1 = "i", design = "crossed", method = "bayes",
    bayes_options = list(iter = 10000, seed = 1)
  )
  probabilities <- c(0.025, 0.5, 0.975)
  grid <- grid_posterior_p_x_i(brennan_p_x_i, probabilities)
  expect_length(g$bayes_settings$few_levels, 0)
  draws <- g$variance_component_draws
  expect_identical(colnames(draws), c("P", "F1", "PxF1"))
  sampled <- t(apply(draws, 2, quantile, probs = probabilities))
  expect_lt(max(abs(unname(sampled) / unname(grid) - 1)), 0.08)
  reported <- g$variance_components[c("lower", "variance_estimate", "upper")]
  expect_equal(unname(as.matrix(reported)), unname(sampled))

  d <- d_study(g, universe_sizes = c(F1 = Inf), d_sizes = c(F1 = 12))
  expect_equal(
    d$coefficient_draws[, "G"], draws[, "P"] / (draws[, "P"] + draws[, "PxF1"] / 12)
  )
})

test_that("With a fixed facet, Eq. 3.34 is applied to each draw", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # In 0.1.2, bayes_options was the seventh argument.
  g <- g_study_general(
    brennan_p_x_r_in_t, "p x (r:t)", NULL, "score", "t", "bayes",
    list(
      chains = 2, iter = 200, seed = 7, level = 0.8,
      control = list(adapt_delta = 0.95),
      prior = brms::set_prior("normal(0, 0.5)", class = "sd", group = "r:t")
    )
  )
  draws <- g$variance_component_draws
  expect_identical(nrow(draws), 200L)
  expect_true("normal(0, 0.5)" %in% g$bayes_settings$prior$prior)
  expect_length(g$bayes_settings$few_levels, 0)
  person <- draws[, "p"] + draws[, "pt"] / 3
  reported <- g$variance_components
  expect_equal(reported$variance_estimate[1], median(person))
  expect_equal(reported$standard_error[1], sd(person))
  expect_equal(
    c(reported$lower[1], reported$upper[1]),
    quantile(person, c(0.1, 0.9), names = FALSE)
  )
  expect_true(all(is.na(reported[reported$effect == "t", c("lower", "upper")])))
})

test_that("The median error SD is computed on the SD scale for an even number of draws", {
  g <- with_draws(g_study_general(brennan_p_x_i, "p x i", method = "anova"))
  g$variance_component_draws <- g$variance_component_draws[1:6, ]
  comparison <- compare_d_studies_general(g, "p", c(i = Inf), list(i = 1:2), cost = ~ i)
  expected <- median(sqrt(g$variance_component_draws[, "pi"]))
  selection <- find_d_designs(comparison, "delta", target = expected)
  expect_equal(selection$designs$sigma_delta, expected / sqrt(1:2))
  expect_equal(plot(selection)$data$estimate, selection$designs$sigma_delta)

  g$variance_component_draws <- g$variance_component_draws[6:1, ]
  reordered <- compare_d_studies_general(g, "p", c(i = Inf), list(i = 1:2))
  expect_error(combine_d_studies(comparison, reordered), "same G-study result")
})
