# D studies without d_sizes, which repeat the G study.

test_that("For balanced data a D study without d_sizes uses the G-study sizes", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
  expect_equal(
    d_study_general(g, object_of_measurement = "p", universe_sizes = c(r = Inf, t = 3)),
    d_study_general(
      g, object_of_measurement = "p",
      universe_sizes = c(r = Inf, t = 3), d_sizes = c(r = 4, t = 3)
    )
  )
  expect_error(
    d_study_general(g, object_of_measurement = "p", universe_sizes = c(r = 2, t = 3)),
    "r has n = 4 in the G study, more than its universe size, N' = 2"
  )
})

test_that("The G-study pattern requires infinite universes and the G-study design", {
  g <- g_study_general(brennan_i_in_p_unbalanced, design = "i:p", method = "anova")
  expect_error(
    d_study_general(g, object_of_measurement = "p", universe_sizes = c(i = 20)),
    "every universe size to be Inf"
  )

  dat <- brennan_p_x_i
  dat$score[5] <- NA
  g <- g_study_general(dat, design = "p x i", method = "anova")
  expect_error(
    d_study_general(g, object_of_measurement = "p", universe_sizes = c(i = Inf), d_design = "i:p"),
    "d_design must be the G-study design"
  )

  # The G-study design written in another order is the same design.
  g <- g_study_general(brennan_p_x_i_in_h_unbalanced, design = "p x (i:h)", method = "anova")
  expect_equal(
    d_study_general(g, object_of_measurement = "p", universe_sizes = c(i = Inf, h = Inf),
            d_design = "(i:h) x p")$coefficient_results,
    d_study_general(g, object_of_measurement = "p", universe_sizes = c(i = Inf, h = Inf))$coefficient_results
  )
})

# D studies from G studies with chosen components, against hand calculation,
# with universes of 100 items and 50 raters.

d_study_estimates <- function(g, universe_sizes, d_sizes, d_design) {
  d <- d_study_general(g, "p", universe_sizes, d_sizes, d_design = d_design)
  return(c(
    d$single_obs_results$single_obs_estimate,
    d$d_mean_results$mean_score_estimate,
    d$coefficient_results$estimate
  ))
}

# The delta-method covariance of the D-study estimates, with the Jacobian in
# the G-study components by central differences.
finite_difference_vcov <- function(g, universe_sizes, d_sizes, d_design, step = 1e-5) {
  n_components <- length(g$variance_component)
  columns <- vector("list", n_components)
  for (k in seq_len(n_components)) {
    g_up <- g
    g_up$variance_component[k] <- g$variance_component[k] + step
    g_down <- g
    g_down$variance_component[k] <- g$variance_component[k] - step
    columns[[k]] <- (d_study_estimates(g_up, universe_sizes, d_sizes, d_design) -
      d_study_estimates(g_down, universe_sizes, d_sizes, d_design)) / (2 * step)
  }
  jacobian <- do.call(cbind, columns)
  return(jacobian %*% g$variance_component_vcov %*% t(jacobian))
}

# `expected_d_mean` lists the mean-score components; tau is that of p, delta
# sums `relative_error_effects`, and Delta sums every component but p.
expect_hand_d_study <- function(g, d_design, expected_recoded, expected_single_obs,
                                expected_d_mean, relative_error_effects) {
  universe_sizes <- c(i = 100, r = 50)
  d_sizes <- c(i = 10, r = 5)
  d <- d_study_general(g, "p", universe_sizes, d_sizes, d_design = d_design)
  expect_equal(d$d_variance_component, expected_recoded)

  single_obs <- d$single_obs_results$single_obs_estimate
  names(single_obs) <- d$single_obs_results$effect
  expect_equal(single_obs, expected_single_obs)
  d_mean <- d$d_mean_results$mean_score_estimate
  names(d_mean) <- d$d_mean_results$effect
  expect_equal(d_mean, expected_d_mean)

  tau <- expected_d_mean[["p"]]
  delta <- sum(expected_d_mean[relative_error_effects])
  Delta <- sum(expected_d_mean) - tau
  expect_equal(
    d_coefficients(d),
    c(tau = tau, delta = delta, Delta = Delta, G = tau / (tau + delta), Phi = tau / (tau + Delta))
  )

  fd_vcov <- finite_difference_vcov(g, universe_sizes, d_sizes, d_design)
  n_effects <- length(expected_single_obs)
  single_obs_index <- seq_len(n_effects)
  d_mean_index <- n_effects + seq_len(n_effects)
  coefficient_index <- 2 * n_effects + seq_len(5)
  expect_equal(unname(d$single_obs_vcov), unname(fd_vcov[single_obs_index, single_obs_index]),
               tolerance = 1e-6)
  expect_equal(unname(d$d_mean_vcov), unname(fd_vcov[d_mean_index, d_mean_index]),
               tolerance = 1e-6)
  expect_equal(d$coefficient_results$standard_error, sqrt(diag(fd_vcov)[coefficient_index]),
               tolerance = 1e-6)
}

test_that("D-study components, coefficients, and SEs agree with hand calculation", {
  g_crossed <- make_g_study_result(c(p = 8, i = 4, r = 6, pi = 10, pr = 12, ir = 14, pir = 20),
                                   "p x i x r")
  g_nested <- make_g_study_result(c(p = 8, i = 4, "r:i" = 6, pi = 10, "pr:i" = 12), "p x (r:i)")

  expect_hand_d_study(
    g_crossed, NULL,
    expected_recoded = g_crossed$variance_component,
    expected_single_obs = c(p = 8.344, i = 4.28, r = 6.14, pi = 10.4, pr = 12.2, ir = 14, pir = 20),
    expected_d_mean = c(p = 8.344, i = 0.3852, r = 1.1052, pi = 0.936, pr = 2.196,
                        ir = 0.2268, pir = 0.324),
    relative_error_effects = c("pi", "pr", "pir")
  )
  expect_hand_d_study(
    g_crossed, "p x (r:i)",
    expected_recoded = c(p = 8, i = 4, "r:i" = 20, pi = 10, "pr:i" = 32),
    expected_single_obs = c(p = 8.1064, i = 4.4, "r:i" = 20, pi = 10.64, "pr:i" = 32),
    expected_d_mean = c(p = 8.1064, i = 0.396, "r:i" = 0.36, pi = 0.9576, "pr:i" = 0.576),
    relative_error_effects = c("pi", "pr:i")
  )
  expect_hand_d_study(
    g_crossed, "i:r:p",
    expected_recoded = c(p = 8, "r:p" = 18, "i:r:p" = 48),
    expected_single_obs = c(p = 8.3696, "r:p" = 18.48, "i:r:p" = 48),
    expected_d_mean = c(p = 8.3696, "r:p" = 3.3264, "i:r:p" = 0.864),
    relative_error_effects = c("r:p", "i:r:p")
  )
  expect_hand_d_study(
    g_nested, "r:i:p",
    expected_recoded = c(p = 8, "i:p" = 14, "r:i:p" = 18),
    expected_single_obs = c(p = 8.1436, "i:p" = 14.36, "r:i:p" = 18),
    expected_d_mean = c(p = 8.1436, "i:p" = 1.2924, "r:i:p" = 0.324),
    relative_error_effects = c("i:p", "r:i:p")
  )
})

test_that("Recoding p x (r:t) x o to p x (r:t:o) sums the absorbed components", {
  # Each D-study component sums the G-study components whose facets, with the
  # facets they are nested within in the D-study design, are its facets.
  g <- g_study_general(simulated_p_x_r_in_t_x_o(), design = "p x (r:t) x o", method = "anova")
  vc <- g$variance_component
  d <- d_study_general(g, "p", c(r = Inf, t = 6, o = 4), c(r = 2, t = 3, o = 2),
                       d_design = "p x (r:t:o)")
  expect_equal(
    d$d_variance_component,
    c(p = vc[["p"]], o = vc[["o"]],
      "t:o" = vc[["t"]] + vc[["to"]],
      "r:t:o" = vc[["r:t"]] + vc[["ro:t"]],
      po = vc[["po"]],
      "pt:o" = vc[["pt"]] + vc[["pto"]],
      "pr:t:o" = vc[["pr:t"]] + vc[["pro:t"]])
  )
})

test_that("D studies with fixed and finite facets reproduce GENOVA's ex7 runs", {
  # Half a unit in GENOVA's fifth printed decimal. In ex7-4-1 the raters are
  # fixed at 2 of 2, and delta includes sigma^2(ptr) / 4: a fixed facet's
  # interactions are absorbed before its own mean-score components vanish.
  # In ex7-4b-r1 the 5 tasks are fixed and one of 2 raters is sampled within
  # each task, from a universe of raters for each task: tau = 210, where one
  # universe of raters for all tasks would give 214.
  ex7_4_1 <- d_study_general(make_ex7_result(), "p", c(t = Inf, r = 2), c(t = 2, r = 2))
  expect_lt(
    max(abs(d_coefficients(ex7_4_1) - c(185, 72.5, 95, 0.71845, 0.66071))), 5e-6
  )
  ex7_4b_r1 <- d_study_general(make_ex7_result(), "p", c(t = 5, r = 2), c(t = 5, r = 1),
                               d_design = "p x (r:t)")
  expect_lt(
    max(abs(d_coefficients(ex7_4b_r1) - c(210, 10, 15.5, 0.95455, 0.93126))), 5e-6
  )

  # ex7-4a: the fixed raters crossed with tasks in the G study and nested in
  # them in the D study.
  expect_warning(
    d_study_general(make_ex7_result(), "p", c(t = Inf, r = 2), c(t = 2, r = 2),
                    d_design = "p x (r:t)"),
    "crossed with it in the G study"
  )
})

test_that("D studies follow the rules for fixed facets and D-study designs", {
  g_crossed <- make_g_study_result(c(p = 8, i = 4, r = 6, pi = 10, pr = 12, ir = 14, pir = 20),
                                   "p x i x r")
  g_nested <- make_g_study_result(c(p = 8, i = 4, "r:i" = 6, pi = 10, "pr:i" = 12), "p x (r:i)")
  g_fully_nested <- make_g_study_result(c(p = 8, "i:p" = 10, "r:i:p" = 12), "r:i:p")
  sizes <- c(i = 10, r = 5)
  universe <- c(i = 100, r = 50)

  expect_error(
    d_study_general(g_crossed, "p", c(i = 10, r = 5), sizes),
    "Every facet has n' = N'", fixed = TRUE
  )
  expect_error(
    d_study_general(g_crossed, "p", c(i = 10, r = Inf), sizes, d_design = "r:i:p"),
    "i is fixed (n' = N') and nested within p", fixed = TRUE
  )
  expect_error(
    d_study_general(g_fully_nested, "p", universe, sizes, d_design = "p x (r:i)"),
    "d_design cannot be less nested than the G-study design: r is nested within p",
    fixed = TRUE
  )
  expect_error(
    d_study_general(g_fully_nested, "i", c(p = Inf, r = 50), c(p = 10, r = 5)),
    "must be a nonnested facet (Brennan 2001, App. F), but i is nested within p",
    fixed = TRUE
  )
  expect_error(
    d_study_general(g_crossed, "p", universe, sizes, d_design = "p:i x r"),
    "but p is nested within i in the D-study design", fixed = TRUE
  )
  expect_error(
    d_study_general(g_crossed, "q", universe, sizes),
    "object_of_measurement must be one of the facet symbols", fixed = TRUE
  )
  expect_error(
    d_study_general(g_nested, "p", c(F1 = Inf, F2 = Inf), c(F1 = 3, F2 = 4)),
    "containing exactly: r, i", fixed = TRUE
  )
})

test_that("The error sources add up to the error variances", {
  expect_sums <- function(error_sources, variances) {
    sums <- colSums(error_sources[c("delta", "Delta")])
    expect_equal(unname(sums), unname(variances))
  }
  estimates <- function(table) {
    return(table$estimate[match(c("delta", "Delta"), table$quantity)])
  }
  # With the pattern of unbalanced data, a component can have a part in
  # relative error.
  g <- g_study_general(brennan_p_x_i_missing, design = "p x i")
  d <- d_study_general(g, "p", c(i = Inf))
  expect_gt(d$error_sources$delta[d$error_sources$effect == "i"], 0)
  expect_sums(d$error_sources, estimates(d$coefficient_results))

  g_v <- g_study_general(
    brennan_p_x_i_x_v, design = "p x i x v", variables = "v", method = "anova"
  )
  d_v <- d_study_general(g_v, "p", c(i = Inf), c(i = 4), weights = c(1, -1))
  expect_sums(d_v$error_sources, estimates(d_v$composite_results))

  # The rows of a comparison, one of which fails, keep their scenario numbers.
  expect_warning(
    comparison <- compare_d_studies_general(g, "p", c(i = Inf), list(i = c(0, 4, 8))),
    "1 of 3 D-study scenarios failed"
  )
  combined <- combine_d_studies(comparison, comparison)
  expect_equal(unique(combined$error_sources$scenario), c(2, 3, 5, 6))
  expect_sums(
    combined$error_sources[combined$error_sources$scenario == 6, ],
    unlist(comparison$scenarios[3, c("delta", "Delta")])
  )
})
