# A G study given 7 draws of its variance components, as a Bayesian G study has
# them.
with_draws <- function(g, level = 0.8, two_levels = character(0)) {
  effects <- names(g$variance_component)
  set.seed(1)
  draws <- matrix(rexp(7 * length(effects)), nrow = 7, dimnames = list(NULL, effects))
  if (g$family != "gaussian") {
    draws[, length(effects)] <- pi^2 / 3
  }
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
