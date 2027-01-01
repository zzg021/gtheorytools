# G and D studies of ordinal scores from the cumulative logit model with
# normal random effects.

skip_if_not_installed("glmmTMB", minimum_version = "1.1.15")

# Maximum likelihood with the Laplace approximation, from dense matrices, and
# the covariance of the variance estimates from the observed information.
# A score in category k has probability F(a_k - eta) - F(a_(k-1) - eta), with
# thresholds a, a_0 = -Inf, and eta = x b + Z L u, where u ~ N(0, I) and L is
# the diagonal matrix of the SDs. The approximation to the log-likelihood is
# the maximum over u of the joint log density, sum(log P) - u'u / 2, minus
# half the log determinant of H = L Z'W Z L + I, with W the diagonal matrix
# of minus the second derivatives of log P in eta. `effects` lists the data
# columns of each random effect. With `fixed_columns`, b has an effect for
# each cell of those columns after the first.
#
# Also returns the conditional mode of each random effect, s_k u, and its
# conditional SD, s_k times the root of the diagonal of H^-1, named by effect
# and level; the effects of the fixed cells, zero for the first, with their
# covariance; and the thresholds, with the covariance of the SDs, b, and the
# thresholds.
dense_laplace_ordinal <- function(dat, effects, fixed_columns = NULL) {
  dat <- dat[!is.na(dat$score), ]
  category <- as.integer(factor(dat$score))
  n_thresholds <- max(category) - 1L
  cell_factor <- function(columns) {
    return(interaction(dat[columns], drop = TRUE, sep = ":"))
  }
  indicator <- function(columns) {
    cells <- cell_factor(columns)
    return(outer(as.integer(cells), seq_len(nlevels(cells)), `==`) * 1)
  }
  z_matrices <- lapply(effects, indicator)
  z <- do.call(cbind, z_matrices)
  n_levels <- vapply(z_matrices, ncol, integer(1))
  n_effects <- length(effects)
  x <- matrix(0, nrow(dat), 0)
  if (!is.null(fixed_columns)) {
    x <- indicator(fixed_columns)[, -1, drop = FALSE]
  }
  n_fixed <- ncol(x)

  # The parameters are the SDs, b, the first threshold, and the logs of the
  # differences of successive thresholds.
  thresholds_of <- function(parameters) {
    cut_parameters <- parameters[n_effects + n_fixed + seq_len(n_thresholds)]
    return(cut_parameters[1] + c(0, cumsum(exp(cut_parameters[-1]))))
  }
  # log P and its first two derivatives in eta
  category_terms <- function(eta, thresholds) {
    upper <- c(thresholds, Inf)[category] - eta
    lower <- c(-Inf, thresholds)[category] - eta
    prob <- plogis(upper) - plogis(lower)
    slope_upper <- dlogis(upper) * (1 - 2 * plogis(upper))
    slope_lower <- dlogis(lower) * (1 - 2 * plogis(lower))
    first <- -(dlogis(upper) - dlogis(lower)) / prob
    second <- (slope_upper - slope_lower) / prob - first^2
    return(list(log_prob = log(prob), first = first, second = second))
  }
  # The maximizing u and H at the parameters, by Newton's method from the
  # maximum of the previous call
  newton_start <- NULL
  joint_mode <- function(parameters) {
    sds <- parameters[seq_len(n_effects)]
    fixed_part <- as.vector(x %*% parameters[n_effects + seq_len(n_fixed)])
    thresholds <- thresholds_of(parameters)
    zl <- sweep(z, 2, rep(sds, n_levels), `*`)
    u <- numeric(ncol(z))
    if (!is.null(newton_start)) {
      u <- newton_start
    }
    for (iteration in 1:200) {
      terms <- category_terms(fixed_part + as.vector(zl %*% u), thresholds)
      gradient <- crossprod(zl, terms$first) - u
      hessian <- crossprod(zl, zl * (-terms$second)) + diag(ncol(z))
      step <- solve(hessian, gradient)
      u <- u + as.vector(step)
      if (max(abs(step)) < 1e-10) {
        break
      }
    }
    newton_start <<- u
    terms <- category_terms(fixed_part + as.vector(zl %*% u), thresholds)
    hessian <- crossprod(zl, zl * (-terms$second)) + diag(ncol(z))
    return(list(u = u, log_prob = terms$log_prob, hessian = hessian))
  }
  laplace_deviance <- function(parameters) {
    mode <- joint_mode(parameters)
    log_joint <- sum(mode$log_prob) - sum(mode$u^2) / 2
    log_determinant <- as.numeric(determinant(mode$hessian)$modulus)
    return(-2 * (log_joint - log_determinant / 2))
  }

  cumulative <- cumsum(tabulate(category))[seq_len(n_thresholds)] / length(category)
  start_thresholds <- qlogis(cumulative)
  start <- c(rep(1, n_effects), rep(0, n_fixed),
             start_thresholds[1], log(diff(start_thresholds)))
  fit <- nlminb(start, laplace_deviance, control = list(rel.tol = 1e-12, x.tol = 1e-10))
  sds <- abs(fit$par[seq_len(n_effects)])
  estimate <- c(sds, fit$par[-seq_len(n_effects)])
  estimate_vcov <- 2 * solve(optimHess(estimate, laplace_deviance))
  jacobian <- diag(2 * sds, nrow = n_effects)
  sd_vcov <- estimate_vcov[seq_len(n_effects), seq_len(n_effects), drop = FALSE]

  mode <- joint_mode(estimate)
  level_sds <- rep(sds, n_levels)
  level_names <- unlist(lapply(effects, function(columns) {
    return(paste(paste(columns, collapse = ":"), levels(cell_factor(columns))))
  }))
  modes <- level_sds * mode$u
  mode_sds <- level_sds * sqrt(diag(solve(mode$hessian)))
  names(modes) <- level_names
  names(mode_sds) <- level_names

  fixed_index <- n_effects + seq_len(n_fixed)
  fixed_vcov <- matrix(0, n_fixed + 1, n_fixed + 1)
  fixed_vcov[-1, -1] <- estimate_vcov[fixed_index, fixed_index]

  # Threshold k is the first threshold plus the first k - 1 differences.
  cut_index <- n_effects + n_fixed + seq_len(n_thresholds)
  threshold_jacobian <- diag(length(estimate))
  for (k in seq_len(n_thresholds)) {
    for (m in seq_len(k)) {
      derivative <- 1
      if (m > 1) {
        derivative <- exp(estimate[cut_index[m]])
      }
      threshold_jacobian[cut_index[k], cut_index[m]] <- derivative
    }
  }
  return(list(
    estimates = sds^2, vcov = jacobian %*% sd_vcov %*% jacobian,
    modes = modes, mode_sds = mode_sds,
    deviance = fit$objective,
    fixed = c(0, estimate[fixed_index]), fixed_vcov = fixed_vcov,
    thresholds = thresholds_of(estimate),
    parameter_vcov = threshold_jacobian %*% estimate_vcov %*% t(threshold_jacobian)
  ))
}

# The reliability of the posterior mean of the person effect given the total
# score, from every response pattern: the probability of each pattern and
# its first moment of the effect by 61-point Gauss-Hermite quadrature, summed
# over the patterns of each total. An item has
# P(X <= k | effect) = F(thresholds_k - effect - item_logit).
total_score_reliability <- function(person_sd, item_logit, thresholds) {
  quadrature <- gauss_hermite(61)
  effect <- person_sd * quadrature$points
  n_categories <- length(thresholds) + 1
  patterns <- as.matrix(expand.grid(rep(list(seq_len(n_categories)), length(item_logit))))
  likelihood <- matrix(1, nrow(patterns), length(effect))
  for (i in seq_along(item_logit)) {
    cumulative <- cbind(0, plogis(outer(-effect - item_logit[i], thresholds, `+`)), 1)
    category_prob <- cumulative[, -1] - cumulative[, -ncol(cumulative)]
    likelihood <- likelihood * t(category_prob[, patterns[, i]])
  }
  total <- rowSums(patterns)
  probability <- rowsum(drop(likelihood %*% quadrature$weights), total)
  first_moment <- rowsum(drop(likelihood %*% (quadrature$weights * effect)), total)
  return(sum(first_moment^2 / probability) / person_sd^2)
}

# Scores in four categories of p x i from the cumulative logit model, 25
# persons and 8 items, with 15 scores missing.
simulated_ordinal_p_x_i <- function() {
  set.seed(11)
  dat <- expand.grid(p = 1:25, i = 1:8)
  eta <- rnorm(25, 0, 1.2)[dat$p] + rnorm(8, 0, 0.8)[dat$i]
  dat$score <- cut(eta + rlogis(nrow(dat)), c(-Inf, -1, 0.5, 2, Inf), labels = FALSE)
  dat$score[sample(nrow(dat), 15)] <- NA
  return(dat)
}

# Scores in three categories of p x (i:h): 12 persons, 3 levels of h, and 4
# items in each. Every fitted component is above .6.
simulated_ordinal_p_x_i_in_h <- function() {
  set.seed(18)
  dat <- expand.grid(p = 1:12, i = 1:4, h = 1:3)
  item <- interaction(dat$i, dat$h)
  person_by_h <- interaction(dat$p, dat$h)
  eta <- rnorm(12, 0, 1.2)[dat$p] + rnorm(3, 0, 0.8)[dat$h] +
    rnorm(12, 0, 1)[item] + rnorm(36, 0, 0.9)[person_by_h]
  dat$score <- cut(eta + rlogis(nrow(dat)), c(-Inf, -0.8, 0.8, Inf), labels = FALSE)
  return(dat)
}

test_that("components, covariance, and measures agree with the dense Laplace fit", {
  dat <- simulated_ordinal_p_x_i()
  g_pi <- g_study_general(dat, "p x i", family = "ordinal")
  dense_pi <- dense_laplace_ordinal(dat, list("p", "i"))
  expect_identical(g_pi$method, "ml")
  expect_equal(-2 * as.numeric(logLik(g_pi$fit)), dense_pi$deviance, tolerance = 1e-8)
  expect_equal(unname(g_pi$variance_component[c("p", "i")]), dense_pi$estimates,
               tolerance = 1e-4)
  expect_equal(unname(g_pi$variance_component_vcov[c("p", "i"), c("p", "i")]),
               dense_pi$vcov, tolerance = 1e-3)
  expect_equal(g_pi$variance_component[["pi"]], pi^2 / 3)
  expect_true(all(g_pi$variance_component_vcov["pi", ] == 0))

  measures <- named_measures(g_pi, "measure")
  expect_equal(measures, dense_pi$modes[names(measures)], tolerance = 1e-4)
  conditional_sds <- named_measures(g_pi, "standard_error")
  expect_equal(conditional_sds, dense_pi$mode_sds[names(conditional_sds)],
               tolerance = 1e-4)

  dat <- simulated_ordinal_p_x_i_in_h()
  g_nested <- g_study_general(dat, "p x (i:h)", family = "ordinal")
  random_effects <- c("p", "h", "i:h", "ph")
  dense_nested <- dense_laplace_ordinal(
    dat, list("p", "h", c("i", "h"), c("p", "h"))
  )
  expect_equal(unname(g_nested$variance_component[random_effects]),
               dense_nested$estimates, tolerance = 1e-4)
  expect_equal(
    unname(g_nested$variance_component_vcov[random_effects, random_effects]),
    dense_nested$vcov, tolerance = 1e-3
  )

  measures <- named_measures(g_nested, "measure")
  expect_equal(measures, dense_nested$modes[names(measures)], tolerance = 1e-4)
  conditional_sds <- named_measures(g_nested, "standard_error")
  expect_equal(conditional_sds, dense_nested$mode_sds[names(conditional_sds)],
               tolerance = 1e-4)
})

test_that("scores in two categories give the fit of family = \"binomial\"", {
  g_ordinal <- g_study_general(brennan_p_x_i_missing, "p x i", family = "ordinal")
  g_binomial <- g_study_general(brennan_p_x_i_missing, "p x i", family = "binomial",
                                method = "ml")
  expect_equal(g_ordinal$variance_component, g_binomial$variance_component,
               tolerance = 1e-4)
  expect_equal(g_ordinal$variance_component_vcov, g_binomial$variance_component_vcov,
               tolerance = 1e-3)
  expect_equal(g_ordinal$measures, g_binomial$measures, tolerance = 1e-4)
  d_ordinal <- d_study_general(g_ordinal, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 2))
  d_binomial <- d_study_general(g_binomial, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 2))
  expect_equal(d_ordinal$coefficient_results, d_binomial$coefficient_results,
               tolerance = 1e-3)
})

test_that("the categories of a factor follow its levels", {
  dat <- simulated_ordinal_p_x_i()
  g_numeric <- g_study_general(dat, "p x i", family = "ordinal")
  labels <- c("poor", "fair", "good", "high")
  dat$score <- factor(labels[dat$score], levels = labels)
  g_factor <- g_study_general(dat, "p x i", family = "ordinal")
  expect_equal(g_factor$variance_component, g_numeric$variance_component)

  dat$score <- as.character(dat$score)
  expect_error(g_study_general(dat, "p x i", family = "ordinal"),
               "numeric or a factor")
})

# Scores in three categories of p x i: 60 persons and 4 items.
simulated_ordinal_four_items <- function() {
  set.seed(21)
  dat <- expand.grid(p = 1:60, i = 1:4)
  eta <- rnorm(60, 0, 1.5)[dat$p] + c(-0.6, 0, 0.4, 1)[dat$i]
  dat$score <- cut(eta + rlogis(nrow(dat)), c(-Inf, -0.7, 0.9, Inf), labels = FALSE)
  return(dat)
}

test_that("fixed facets are fixed effects of the cumulative logit model", {
  # Items fixed in p x i: one random effect, by the Laplace approximation
  dat <- simulated_ordinal_four_items()
  g_items <- g_study_general(dat, "p x i", family = "ordinal", fixed = "i")
  dense_items <- dense_laplace_ordinal(dat, list("p"), fixed_columns = "i")
  expect_equal(g_items$variance_component[["p"]], dense_items$estimates, tolerance = 1e-4)
  expect_equal(g_items$variance_component_vcov["p", "p"], dense_items$vcov[1, 1],
               tolerance = 1e-3)
  expect_equal(unname(g_items$parameter_vcov), dense_items$parameter_vcov,
               tolerance = 1e-3)
  items <- g_items$measures[g_items$measures$effect == "i", ]
  dense_centered <- centered(dense_items$fixed, dense_items$fixed_vcov)
  expect_equal(items$measure, dense_centered$estimate, tolerance = 1e-4)
  expect_equal(items$standard_error, dense_centered$se, tolerance = 1e-3)
  persons <- g_items$measures[g_items$measures$effect == "p", ]
  expect_equal(persons$measure, unname(dense_items$modes), tolerance = 1e-4)
  expect_equal(persons$standard_error, unname(dense_items$mode_sds), tolerance = 1e-4)

  # The EAP reliability of the four items is that of the posterior mean given
  # their total score.
  fixed_reliability <- function(parameters) {
    return(total_score_reliability(parameters[1], c(0, parameters[2:4]), parameters[5:6]))
  }
  dense_parameters <- c(sqrt(dense_items$estimates), dense_items$fixed[-1],
                        dense_items$thresholds)
  eap <- d_study_general(g_items, "p", universe_sizes = c(i = 4))$coefficient_results[6, ]
  expect_equal(eap$estimate, fixed_reliability(dense_parameters), tolerance = 1e-4)
  expect_equal(eap$standard_error,
               delta_method_se(fixed_reliability, dense_parameters, dense_items$parameter_vcov),
               tolerance = 1e-3)

  # h fixed in p x (i:h)
  dat <- simulated_ordinal_p_x_i_in_h()
  g_fixed <- g_study_general(dat, "p x (i:h)", family = "ordinal", fixed = "h")
  random_effects <- c("p", "i:h", "ph")
  dense_fixed <- dense_laplace_ordinal(
    dat, list("p", c("i", "h"), c("p", "h")), fixed_columns = "h"
  )
  expect_equal(unname(g_fixed$variance_component[random_effects]),
               dense_fixed$estimates, tolerance = 1e-4)
  expect_equal(
    unname(g_fixed$variance_component_vcov[random_effects, random_effects]),
    dense_fixed$vcov, tolerance = 1e-3
  )
  h_measures <- g_fixed$measures[g_fixed$measures$effect == "h", ]
  dense_h <- centered(dense_fixed$fixed, dense_fixed$fixed_vcov)
  expect_equal(h_measures$measure, dense_h$estimate, tolerance = 1e-4)
  expect_equal(h_measures$standard_error, dense_h$se, tolerance = 1e-3)
})

test_that("random and nested items have the EAP reliability of the posterior mean given the total score", {
  dat <- simulated_ordinal_four_items()

  # Items random: the mean over forms of two items, by a 12-point
  # Gauss-Hermite product over the two item effects
  g_random <- g_study_general(dat, "p x i", family = "ordinal")
  dense_random <- dense_laplace_ordinal(dat, list("p", "i"))
  expect_equal(unname(g_random$parameter_vcov), dense_random$parameter_vcov,
               tolerance = 1e-3)
  quadrature <- gauss_hermite(12)
  random_reliability <- function(parameters) {
    mean_reliability <- 0
    for (first in 1:12) {
      for (second in 1:12) {
        form <- parameters[2] * quadrature$points[c(first, second)]
        mean_reliability <- mean_reliability +
          quadrature$weights[first] * quadrature$weights[second] *
          total_score_reliability(parameters[1], form, parameters[3:4])
      }
    }
    return(mean_reliability)
  }
  dense_parameters <- c(sqrt(dense_random$estimates), dense_random$thresholds)
  eap <- d_study_general(
    g_random, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 2)
  )$coefficient_results[6, ]
  expect_equal(eap$estimate, random_reliability(dense_parameters), tolerance = 2e-3)
  expect_equal(eap$standard_error,
               delta_method_se(random_reliability, dense_parameters,
                              dense_random$parameter_vcov),
               tolerance = 2e-3)

  # Items nested within persons: four scores with the same thresholds
  g_nested <- g_study_general(dat, "i:p", family = "ordinal")
  dense_nested <- dense_laplace_ordinal(dat, list("p"))
  nested_reliability <- function(parameters) {
    return(total_score_reliability(parameters[1], numeric(4), parameters[2:3]))
  }
  dense_parameters <- c(sqrt(dense_nested$estimates), dense_nested$thresholds)
  eap <- d_study_general(g_nested, "p", universe_sizes = c(i = Inf))$coefficient_results[6, ]
  expect_equal(eap$estimate, nested_reliability(dense_parameters), tolerance = 1e-4)
  expect_equal(eap$standard_error,
               delta_method_se(nested_reliability, dense_parameters,
                              dense_nested$parameter_vcov),
               tolerance = 1e-3)
})

test_that("a variance at the zero boundary is zero, with the fit of the other effects", {
  # Scores without an item effect, for which the likelihood is highest at an
  # item variance of zero.
  set.seed(5)
  dat <- expand.grid(p = 1:30, i = 1:5)
  eta <- rnorm(30, 0, 1.2)[dat$p]
  dat$score <- cut(eta + rlogis(nrow(dat)), c(-Inf, -1, 1, Inf), labels = FALSE)
  expect_warning(
    g_zero <- g_study_general(dat, "p x i", family = "ordinal"),
    "zero boundary"
  )
  expect_identical(g_zero$variance_component[["i"]], 0)
  expect_true(is.na(g_zero$variance_component_se[["i"]]))
  expect_true(g_zero$fit_diagnostics$is_singular)

  dense_persons <- dense_laplace_ordinal(dat, list("p"))
  expect_equal(g_zero$variance_component[["p"]], dense_persons$estimates, tolerance = 1e-4)
  expect_equal(g_zero$variance_component_vcov["p", "p"], dense_persons$vcov[1, 1],
               tolerance = 1e-3)

  # At zero item variance, every form has the same category probabilities.
  eap <- d_study_general(g_zero, "p", universe_sizes = c(i = Inf))$coefficient_results[6, ]
  expected <- total_score_reliability(
    sqrt(dense_persons$estimates), numeric(5), dense_persons$thresholds
  )
  expect_equal(eap$estimate, expected, tolerance = 1e-4)
  expect_true(is.na(eap$standard_error))

  # G has the SE of the model without items; Phi contains the item variance.
  g_of <- function(p) p / (p + pi^2 / 3 / 5)
  results <- d_study_general(g_zero, "p", universe_sizes = c(i = Inf))$coefficient_results
  expect_equal(
    results$standard_error[results$quantity == "G"],
    delta_method_se(g_of, dense_persons$estimates, dense_persons$vcov[1, 1, drop = FALSE]),
    tolerance = 1e-3
  )
  expect_true(is.na(results$standard_error[results$quantity == "Phi"]))
})
