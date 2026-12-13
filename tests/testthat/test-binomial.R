# G and D studies of dichotomous scores from the logit model with normal
# random effects.

# Maximum likelihood with the Laplace approximation, from dense matrices, and
# the covariance of the variance estimates from the observed information.
# With b_k = s_k u_k and u ~ N(0, I), the joint log density of the scores and
# u is sum(y eta - log(1 + exp(eta))) - u'u / 2 up to a constant, with
# eta = mu + Z L u and L the diagonal matrix of the SDs. The approximation to
# the log-likelihood is the maximum of the joint log density over u minus half
# the log determinant of H = L Z'W Z L + I, where W = diag(F (1 - F)).
# `effects` lists the data columns of each random effect. With
# `fixed_columns`, mu is a mean for each cell of those columns. With `reml`,
# integrate mu with u, including mu in the Hessian without a penalty.
#
# Also returns the conditional mode of each random effect, s_k u, and its
# conditional SD, s_k times the root of the diagonal of H^-1, named by effect
# and level; the fixed part with its covariance; and the covariance of the
# SDs and the fixed part. With `reml`, the fixed part is the grand mean at
# its mode given the SDs, mu(s): its covariance with the SDs is J V, with J
# the derivative of mu(s) and V the covariance of the SDs, and its sampling
# variance is its element of H^-1 plus J V J'.
dense_laplace <- function(dat, effects, fixed_columns = NULL, reml = FALSE) {
  dat <- dat[!is.na(dat$score), ]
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
  x <- matrix(1, nrow(dat), 1)
  if (!is.null(fixed_columns)) {
    x <- indicator(fixed_columns)
  }
  penalty <- diag(ncol(z))
  random_rows <- seq_len(ncol(z))
  if (reml) {
    penalty <- diag(c(rep(0, ncol(x)), rep(1, ncol(z))))
    random_rows <- ncol(x) + random_rows
  }

  # Maximize over u (ML), or over mu and u together (REML), by Newton's
  # method from the maximum of the previous call.
  newton_start <- NULL
  joint_mode <- function(parameters) {
    sds <- parameters[seq_len(n_effects)]
    design <- sweep(z, 2, rep(sds, n_levels), `*`)
    mu <- numeric(nrow(dat))
    if (reml) {
      design <- cbind(x, design)
    } else {
      mu <- as.vector(x %*% parameters[-seq_len(n_effects)])
    }
    v <- numeric(ncol(design))
    if (!is.null(newton_start)) {
      v <- newton_start
    }
    for (iteration in 1:200) {
      prob <- as.vector(plogis(mu + design %*% v))
      gradient <- crossprod(design, dat$score - prob) - penalty %*% v
      hessian <- crossprod(design * sqrt(prob * (1 - prob))) + penalty
      step <- solve(hessian, gradient)
      v <- v + as.vector(step)
      if (max(abs(step)) < 1e-10) {
        break
      }
    }
    newton_start <<- v
    eta <- as.vector(mu + design %*% v)
    prob <- plogis(eta)
    hessian <- crossprod(design * sqrt(prob * (1 - prob))) + penalty
    return(list(u = v[random_rows], fixed = v[-random_rows], eta = eta,
                hessian = hessian))
  }
  laplace_deviance <- function(parameters) {
    mode <- joint_mode(parameters)
    log_joint <- sum(dat$score * mode$eta - log1p(exp(mode$eta))) - sum(mode$u^2) / 2
    log_determinant <- as.numeric(determinant(mode$hessian)$modulus)
    return(-2 * (log_joint - log_determinant / 2))
  }

  initial <- rep(1, n_effects)
  if (!reml) {
    initial <- c(initial, rep(0, ncol(x)))
  }
  fit <- nlminb(initial, laplace_deviance,
                control = list(rel.tol = 1e-12, x.tol = 1e-10))
  sds <- abs(fit$par[seq_len(n_effects)])
  estimate <- c(sds, fit$par[-seq_len(n_effects)])
  estimate_vcov <- 2 * solve(optimHess(estimate, laplace_deviance))
  jacobian <- diag(2 * sds, nrow = n_effects)
  sd_vcov <- estimate_vcov[seq_len(n_effects), seq_len(n_effects), drop = FALSE]

  mode <- joint_mode(estimate)
  fixed <- estimate[-seq_len(n_effects)]
  fixed_vcov <- estimate_vcov[-seq_len(n_effects), -seq_len(n_effects), drop = FALSE]
  sd_fixed_vcov <- estimate_vcov
  if (reml) {
    fixed <- mode$fixed
    mean_gradient <- numeric(n_effects)
    for (k in seq_len(n_effects)) {
      shift <- replace(numeric(n_effects), k, 1e-4)
      mean_gradient[k] <- (joint_mode(sds + shift)$fixed -
                             joint_mode(sds - shift)$fixed) / 2e-4
    }
    mean_sd_cov <- drop(mean_gradient %*% estimate_vcov)
    fixed_vcov <- solve(mode$hessian)[1, 1, drop = FALSE] + sum(mean_sd_cov * mean_gradient)
    sd_fixed_vcov <- rbind(cbind(estimate_vcov, mean_sd_cov), c(mean_sd_cov, fixed_vcov))
  }
  level_sds <- rep(sds, n_levels)
  level_names <- unlist(lapply(effects, function(columns) {
    return(paste(paste(columns, collapse = ":"), levels(cell_factor(columns))))
  }))
  modes <- level_sds * mode$u
  conditional_hessian <- mode$hessian[random_rows, random_rows, drop = FALSE]
  mode_sds <- level_sds * sqrt(diag(solve(conditional_hessian)))
  names(modes) <- level_names
  names(mode_sds) <- level_names
  return(list(
    estimates = sds^2, vcov = jacobian %*% sd_vcov %*% jacobian,
    modes = modes, mode_sds = mode_sds,
    fixed = fixed, fixed_vcov = fixed_vcov, sd_fixed_vcov = sd_fixed_vcov
  ))
}

# Maximum likelihood for the logit model with a normal effect of persons and
# a fixed effect of each item, the likelihood of each person integrated over
# the person effect by Gauss-Hermite quadrature with 101 points. Returns the
# person variance and its sampling variance from the observed information,
# the item parameters with their covariance, and the covariance of the
# person SD and the item parameters.
dense_quadrature <- function(dat) {
  # Points and weights for the standard normal (Golub and Welsch)
  n_points <- 101
  jacobi <- matrix(0, n_points, n_points)
  off_diagonal <- sqrt(seq_len(n_points - 1))
  jacobi[cbind(seq_len(n_points - 1), seq_len(n_points - 1) + 1)] <- off_diagonal
  jacobi[cbind(seq_len(n_points - 1) + 1, seq_len(n_points - 1))] <- off_diagonal
  decomposition <- eigen(jacobi, symmetric = TRUE)
  points <- decomposition$values
  log_weights <- log(decomposition$vectors[1, ]^2)

  item <- as.integer(factor(dat$i))
  quadrature_deviance <- function(parameters) {
    eta <- outer(parameters[-1][item], parameters[1] * points, `+`)
    log_density <- rowsum(dat$score * eta - log1p(exp(eta)), dat$p)
    log_terms <- sweep(log_density, 2, log_weights, `+`)
    largest <- apply(log_terms, 1, max)
    log_likelihood <- largest + log(rowSums(exp(log_terms - largest)))
    return(-2 * sum(log_likelihood))
  }

  fit <- nlminb(c(1, rep(0, max(item))), quadrature_deviance,
                control = list(rel.tol = 1e-12, x.tol = 1e-10))
  estimate <- c(abs(fit$par[1]), fit$par[-1])
  estimate_vcov <- 2 * solve(optimHess(estimate, quadrature_deviance))
  return(list(estimate = estimate[1]^2,
              variance = (2 * estimate[1])^2 * estimate_vcov[1, 1],
              items = estimate[-1], items_vcov = estimate_vcov[-1, -1],
              sd_items_vcov = estimate_vcov))
}

# The reliability of the posterior mean of the person effect, from every
# response pattern: sum over patterns of E(effect, pattern)^2 / P(pattern),
# over the person variance, with the integrals over the effect by 61-point
# Gauss-Hermite quadrature. `parameters` holds the person SD and the logit of
# each item at an effect of zero.
person_quadrature <- gauss_hermite(61)
pattern_reliability <- function(parameters) {
  person_sd <- parameters[1]
  items <- parameters[-1]
  effect <- person_sd * person_quadrature$points
  patterns <- as.matrix(expand.grid(rep(list(0:1), length(items))))
  # Rows: patterns. Columns: quadrature points.
  eta <- outer(effect, items, `+`)
  log_likelihood <- patterns %*% t(eta) -
    matrix(rowSums(log1p(exp(eta))), nrow(patterns), length(effect), byrow = TRUE)
  likelihood <- exp(log_likelihood)
  probability <- drop(likelihood %*% person_quadrature$weights)
  first_moment <- drop(likelihood %*% (person_quadrature$weights * effect))
  return(sum(first_moment^2 / probability) / person_sd^2)
}

# The mean of the reliability of the posterior mean over forms of two items
# with normal logits, by a 12-point Gauss-Hermite product over the two item
# effects. `parameters` holds the person SD, the item SD, and the mean logit.
two_item_reliability <- function(parameters) {
  quadrature <- gauss_hermite(12)
  item_logit <- parameters[3] + parameters[2] * quadrature$points
  mean_reliability <- 0
  for (first in 1:12) {
    for (second in 1:12) {
      form <- c(parameters[1], item_logit[first], item_logit[second])
      mean_reliability <- mean_reliability +
        quadrature$weights[first] * quadrature$weights[second] * pattern_reliability(form)
    }
  }
  return(mean_reliability)
}

# 0/1 scores of p x (i:h) from the logit model: 12 persons, 3 levels of h,
# and 4 items in each. Every fitted component is above .5.
simulated_p_x_i_in_h <- function() {
  set.seed(40)
  dat <- expand.grid(p = 1:12, i = 1:4, h = 1:3)
  item <- interaction(dat$i, dat$h)
  person_by_h <- interaction(dat$p, dat$h)
  eta <- rnorm(12, 0, 1.2)[dat$p] + rnorm(3, 0, 0.8)[dat$h] +
    rnorm(12, 0, 1)[item] + rnorm(36, 0, 0.9)[person_by_h]
  dat$score <- rbinom(nrow(dat), 1, plogis(eta))
  return(dat)
}

test_that("components, covariance, and measures agree with the dense Laplace fit", {
  g_pi <- g_study_general(brennan_p_x_i_missing, "p x i", family = "binomial",
                          method = "ml")
  dense_pi <- dense_laplace(brennan_p_x_i_missing, list("p", "i"))
  expect_equal(unname(g_pi$variance_component[c("p", "i")]), dense_pi$estimates,
               tolerance = 1e-4)
  expect_equal(unname(g_pi$variance_component_vcov[c("p", "i"), c("p", "i")]),
               dense_pi$vcov, tolerance = 1e-3)

  expect_identical(unique(g_pi$measures$effect), c("p", "i"))
  measures <- named_measures(g_pi, "measure")
  expect_equal(measures, dense_pi$modes[names(measures)], tolerance = 1e-4)
  conditional_sds <- named_measures(g_pi, "standard_error")
  expect_equal(conditional_sds, dense_pi$mode_sds[names(conditional_sds)],
               tolerance = 1e-4)

  dat <- simulated_p_x_i_in_h()
  g_nested <- g_study_general(dat, "p x (i:h)", family = "binomial", method = "ml")
  random_effects <- c("p", "h", "i:h", "ph")
  dense_nested <- dense_laplace(
    dat, list("p", "h", c("i", "h"), c("p", "h"))
  )
  expect_equal(unname(g_nested$variance_component[random_effects]),
               dense_nested$estimates, tolerance = 1e-4)
  expect_equal(
    unname(g_nested$variance_component_vcov[random_effects, random_effects]),
    dense_nested$vcov, tolerance = 1e-3
  )

  expect_identical(unique(g_nested$measures$effect), c("p", "h", "i:h"))
  measures <- named_measures(g_nested, "measure")
  expect_equal(measures, dense_nested$modes[names(measures)], tolerance = 1e-4)
  conditional_sds <- named_measures(g_nested, "standard_error")
  expect_equal(conditional_sds, dense_nested$mode_sds[names(conditional_sds)],
               tolerance = 1e-4)
})

test_that("REML with every facet random agrees with the dense calculation", {
  skip_if_not_installed("glmmTMB")
  g_pi <- g_study_general(brennan_p_x_i_missing, "p x i", family = "binomial")
  dense_pi <- dense_laplace(brennan_p_x_i_missing, list("p", "i"), reml = TRUE)
  expect_identical(g_pi$method, "reml")
  expect_equal(unname(g_pi$variance_component[c("p", "i")]), dense_pi$estimates,
               tolerance = 1e-4)
  expect_equal(unname(g_pi$variance_component_vcov[c("p", "i"), c("p", "i")]),
               dense_pi$vcov, tolerance = 1e-3)
  measures <- named_measures(g_pi, "measure")
  expect_equal(measures, dense_pi$modes[names(measures)], tolerance = 1e-4)
  conditional_sds <- named_measures(g_pi, "standard_error")
  expect_equal(conditional_sds, dense_pi$mode_sds[names(conditional_sds)],
               tolerance = 1e-4)

  dat <- simulated_p_x_i_in_h()
  g_nested <- g_study_general(dat, "p x (i:h)", family = "binomial")
  random_effects <- c("p", "h", "i:h", "ph")
  dense_nested <- dense_laplace(
    dat, list("p", "h", c("i", "h"), c("p", "h")), reml = TRUE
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

test_that("Huynh's data reproduce Choi (2013, Table 4, Method D)", {
  g_pi <- g_study_general(brennan_p_x_i_missing, "p x i", family = "binomial",
                          method = "ml")
  expect_identical(g_pi$method, "ml")
  expect_equal(unname(g_pi$variance_component[c("p", "i")]), c(0.978, 0.246),
               tolerance = 1e-3)
  expect_equal(g_pi$variance_component[["pi"]], pi^2 / 3)
  expect_true(all(g_pi$variance_component_vcov["pi", ] == 0))
  expect_true(is.na(g_pi$variance_components$standard_error[3]))

  d_pi <- d_study_general(g_pi, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 6))
  coefficients <- d_pi$coefficient_results
  expect_equal(coefficients$estimate[coefficients$quantity == "G"], 0.641,
               tolerance = 1e-3)
  expect_equal(coefficients$estimate[coefficients$quantity == "Phi"], 0.624,
               tolerance = 1e-3)
  expect_equal(d_pi$d_mean_results$standard_error[d_pi$d_mean_results$effect == "pi"], 0)

  # G = p / (p + c), with c = (pi^2 / 3) / n_i a constant.
  p <- g_pi$variance_component[["p"]]
  constant <- (pi^2 / 3) / 6
  expect_equal(
    coefficients$standard_error[coefficients$quantity == "G"],
    constant / (p + constant)^2 * g_pi$variance_component_se[["p"]]
  )
})

test_that("the D study applies the linear multipliers with pi^2 / 3 as the residual", {
  g_nested <- g_study_general(simulated_p_x_i_in_h(), "p x (i:h)", family = "binomial",
                              method = "ml")
  vc <- g_nested$variance_component
  se <- g_nested$variance_component_se
  n_i <- 5
  n_h <- 2
  d_nested <- d_study_general(
    g_nested, "p", universe_sizes = c(i = Inf, h = Inf), d_sizes = c(i = n_i, h = n_h)
  )
  tau <- vc[["p"]]
  delta <- vc[["ph"]] / n_h + (pi^2 / 3) / (n_i * n_h)
  Delta <- delta + vc[["h"]] / n_h + vc[["i:h"]] / (n_i * n_h)
  coefficients <- d_nested$coefficient_results
  expect_equal(coefficients$estimate,
               c(tau, delta, Delta, tau / (tau + delta), tau / (tau + Delta)))
  # delta depends on the estimates through ph alone.
  expect_equal(coefficients$standard_error[coefficients$quantity == "delta"],
               se[["ph"]] / n_h)

  comparison <- compare_d_studies_general(
    g_nested, "p", universe_sizes = c(i = Inf, h = Inf),
    d_sizes = list(i = c(4, n_i), h = c(n_h, 3))
  )
  expect_identical(comparison$family, "binomial")
  expect_identical(comparison$size_columns, c("i", "h"))
  scenarios <- comparison$scenarios
  expect_equal(nrow(scenarios), 4)
  for (row in seq_len(nrow(scenarios))) {
    sizes <- unlist(scenarios[row, comparison$size_columns])
    separate <- d_study_general(
      g_nested, "p", universe_sizes = c(i = Inf, h = Inf), d_sizes = sizes
    )$coefficient_results
    expect_equal(unname(unlist(scenarios[row, separate$quantity])), separate$estimate)
    se_columns <- paste0("se_", separate$quantity)
    expect_equal(unname(unlist(scenarios[row, se_columns])), separate$standard_error)
  }
  expect_output(print(comparison), "Scale: logistic latent response")
  target <- mean(range(scenarios$G))
  selection <- find_d_designs(comparison, "G", target)
  expect_identical(selection$comparison$family, "binomial")
  expect_equal(selection$designs$scenario, scenarios$scenario[scenarios$G >= target])
  expect_output(print(selection), "Scale: logistic latent response")
  # p x (i:h) has no EAP reliability.
  expect_error(find_d_designs(comparison, "EAP", target), "must be \"G\" or \"Phi\"")
})

test_that("fixed items give the Rasch model fitted by quadrature", {
  set.seed(3)
  dat <- expand.grid(p = 1:40, i = 1:6)
  eta <- rnorm(40, 0, 1.2)[dat$p] + seq(-1.5, 1.5, length.out = 6)[dat$i]
  dat$score <- rbinom(nrow(dat), 1, plogis(eta))
  g_fixed <- g_study_general(dat, "p x i", family = "binomial", fixed = "i")
  dense_fixed <- dense_quadrature(dat)
  expect_equal(g_fixed$variance_component[["p"]], dense_fixed$estimate, tolerance = 1e-4)
  expect_equal(g_fixed$variance_component_vcov["p", "p"], dense_fixed$variance,
               tolerance = 1e-3)
  expect_identical(names(g_fixed$variance_component), c("p", "pi"))

  items <- g_fixed$measures[g_fixed$measures$effect == "i", ]
  dense_items <- centered(dense_fixed$items, dense_fixed$items_vcov)
  expect_equal(items$measure, dense_items$estimate, tolerance = 1e-4)
  expect_equal(items$standard_error, dense_items$se, tolerance = 1e-3)

  # The mode of each person maximizes the log density of the person's scores
  # and effect, and its conditional variance is the inverse of the curvature.
  persons <- g_fixed$measures[g_fixed$measures$effect == "p", ]
  y <- matrix(dat$score, 40, 6)
  mode <- numeric(40)
  curvature <- numeric(40)
  for (person in 1:40) {
    log_density <- function(effect) {
      eta <- dense_fixed$items + effect
      return(sum(y[person, ] * eta - log1p(exp(eta))) -
               effect^2 / (2 * dense_fixed$estimate))
    }
    mode[person] <- optimize(log_density, c(-10, 10), maximum = TRUE, tol = 1e-10)$maximum
    prob <- plogis(dense_fixed$items + mode[person])
    curvature[person] <- sum(prob * (1 - prob)) + 1 / dense_fixed$estimate
  }
  expect_equal(persons$measure, mode, tolerance = 1e-4)
  expect_equal(persons$standard_error, 1 / sqrt(curvature), tolerance = 1e-4)

  # With every facet fixed, pi^2 / 3 over n_i is the error of both decisions.
  d_fixed <- d_study_general(g_fixed, "p", universe_sizes = c(i = 6))
  p <- g_fixed$variance_component[["p"]]
  error <- (pi^2 / 3) / 6
  expect_equal(d_fixed$coefficient_results$estimate[1:5],
               c(p, error, error, p / (p + error), p / (p + error)))

  # The EAP reliability against the 64 response patterns, and its SE by the
  # delta method with the covariance of the dense fit.
  eap <- d_fixed$coefficient_results[6, ]
  expect_identical(eap$quantity, "EAP")
  dense_parameters <- c(sqrt(dense_fixed$estimate), dense_fixed$items)
  expect_equal(eap$estimate, pattern_reliability(dense_parameters), tolerance = 1e-4)
  gradient <- numeric(7)
  for (k in 1:7) {
    shift <- replace(numeric(7), k, 1e-3)
    gradient[k] <- (pattern_reliability(dense_parameters + shift) -
                      pattern_reliability(dense_parameters - shift)) / 2e-3
  }
  dense_se <- sqrt(drop(gradient %*% dense_fixed$sd_items_vcov %*% gradient))
  expect_equal(eap$standard_error, dense_se, tolerance = 1e-3)
  expect_output(print(d_fixed), "EAP: reliability of the posterior mean of p")
})

test_that("the total-score distribution of long forms matches adding items one at a time", {
  # Two forms in one call: the array holds theta by form by total.
  form_logit <- rbind(c(-9, seq(-4, 4, length.out = 118), 9),
                      c(seq(-2, 7, length.out = 119), -6))
  z <- seq(-8, 8, by = 0.05)
  mass <- 0.05 * dnorm(z)
  theta <- 3 * z
  joint <- .dichotomous_joint(theta, mass, form_logit)
  for (f in 1:2) {
    item_prob <- vector("list", ncol(form_logit))
    for (i in seq_len(ncol(form_logit))) {
      prob <- plogis(theta + form_logit[f, i])
      item_prob[[i]] <- cbind(1 - prob, prob)
    }
    expect_equal(joint[, f, ], mass * .total_distribution(item_prob), tolerance = 1e-10)
  }
})

test_that("random items give the mean EAP reliability over forms", {
  skip_if_not_installed("glmmTMB")
  g_reml <- g_study_general(brennan_p_x_i_missing, "p x i", family = "binomial")
  dense_reml <- dense_laplace(brennan_p_x_i_missing, list("p", "i"), reml = TRUE)
  expect_equal(unname(g_reml$parameter_vcov), unname(dense_reml$sd_fixed_vcov),
               tolerance = 1e-3)
  d_reml <- d_study_general(g_reml, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 2))
  eap_reml <- d_reml$coefficient_results[6, ]
  expect_identical(eap_reml$quantity, "EAP")
  dense_parameters <- c(sqrt(dense_reml$estimates), dense_reml$fixed)
  expect_equal(eap_reml$estimate, two_item_reliability(dense_parameters), tolerance = 2e-3)
  expect_equal(
    eap_reml$standard_error,
    reliability_se(two_item_reliability, dense_parameters, dense_reml$sd_fixed_vcov),
    tolerance = 2e-3
  )

  # By maximum likelihood, with the covariance of the SDs and the grand mean
  g_ml <- g_study_general(brennan_p_x_i_missing, "p x i", family = "binomial",
                          method = "ml")
  dense_ml <- dense_laplace(brennan_p_x_i_missing, list("p", "i"))
  d_ml <- d_study_general(g_ml, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 2))
  eap <- d_ml$coefficient_results[6, ]
  dense_parameters <- c(sqrt(dense_ml$estimates), dense_ml$fixed)
  expect_equal(eap$estimate, two_item_reliability(dense_parameters), tolerance = 2e-3)
  expect_equal(
    eap$standard_error,
    reliability_se(two_item_reliability, dense_parameters, dense_ml$sd_fixed_vcov),
    tolerance = 2e-3
  )

  # A comparison of two items and of each number of scores a person has. Its
  # row for two items is the EAP row of the D study above, and a selection by
  # EAP keeps the rows at or above the target.
  scores_per_person <- table(brennan_p_x_i_missing$p[!is.na(brennan_p_x_i_missing$score)])
  n_persons <- table(scores_per_person)
  comparison <- compare_d_studies_general(
    g_reml, "p", universe_sizes = c(i = Inf),
    d_sizes = list(i = c(2, as.integer(names(n_persons))))
  )
  scenarios <- comparison$scenarios
  expect_equal(scenarios$EAP[1], eap_reml$estimate)
  expect_equal(scenarios$se_EAP[1], eap_reml$standard_error)
  expect_output(print(comparison), "the mean over samples of i with known effects")
  selection <- find_d_designs(comparison, "EAP", mean(scenarios$EAP[1:2]))
  expect_equal(selection$designs$scenario, 2:4)

  # With the G-study pattern of the missing scores, absolute error divides
  # the item variance and pi^2 / 3 by the harmonic mean of the scores per
  # person, and the EAP reliability is the mean over the persons' numbers of
  # scores.
  d_pattern <- d_study_general(g_reml, "p", universe_sizes = c(i = Inf))
  pattern <- d_pattern$coefficient_results
  harmonic_mean <- 1 / mean(1 / scores_per_person)
  expect_equal(pattern$estimate[pattern$quantity == "Delta"],
               (g_reml$variance_component[["i"]] + pi^2 / 3) / harmonic_mean)
  expect_equal(pattern$estimate[6],
               sum(scenarios$EAP[-1] * n_persons) / sum(n_persons))
})

test_that("a fixed facet with other random effects follows Eq. 3.34 for the modeled effects", {
  dat <- simulated_p_x_i_in_h()
  g_fixed <- g_study_general(dat, "p x (i:h)", family = "binomial", fixed = "h")
  expect_identical(g_fixed$method, "ml")
  random_effects <- c("p", "i:h", "ph")
  dense_fixed <- dense_laplace(
    dat, list("p", c("i", "h"), c("p", "h")), fixed_columns = "h"
  )
  expect_equal(unname(g_fixed$variance_component[random_effects]),
               dense_fixed$estimates, tolerance = 1e-4)
  expect_equal(
    unname(g_fixed$variance_component_vcov[random_effects, random_effects]),
    dense_fixed$vcov, tolerance = 1e-3
  )

  expect_identical(unique(g_fixed$measures$effect), c("p", "h", "i:h"))
  h_measures <- g_fixed$measures[g_fixed$measures$effect == "h", ]
  dense_h <- centered(dense_fixed$fixed, dense_fixed$fixed_vcov)
  expect_equal(h_measures$measure, dense_h$estimate, tolerance = 1e-4)
  expect_equal(h_measures$standard_error, dense_h$se, tolerance = 1e-3)

  # sigma^2(p | H) = sigma^2(p) + sigma^2(ph) / n_h, and pi^2 / 3 stays error.
  vc <- g_fixed$variance_component
  vc_vcov <- g_fixed$variance_component_vcov
  n_h <- 3
  n_i <- 4
  tau <- vc[["p"]] + vc[["ph"]] / n_h
  tau_variance <- vc_vcov["p", "p"] + vc_vcov["ph", "ph"] / n_h^2 +
    2 * vc_vcov["p", "ph"] / n_h
  reported <- g_fixed$variance_components
  expect_equal(reported$variance_estimate, c(tau, NA, vc[["i:h"]], vc[["ph"]], pi^2 / 3))
  expect_equal(reported$standard_error[1], sqrt(tau_variance))

  d_fixed <- d_study_general(g_fixed, "p", universe_sizes = c(i = Inf))
  delta <- (pi^2 / 3) / (n_i * n_h)
  Delta <- delta + vc[["i:h"]] / (n_i * n_h)
  coefficients <- d_fixed$coefficient_results
  expect_equal(coefficients$estimate,
               c(tau, delta, Delta, tau / (tau + delta), tau / (tau + Delta)))
  expect_equal(coefficients$standard_error[1], sqrt(tau_variance))
})

test_that("pi^2 / 3 stays error for a finite or fixed facet in the D study", {
  g_nested <- g_study_general(simulated_p_x_i_in_h(), "p x (i:h)", family = "binomial",
                              method = "ml")
  vc <- g_nested$variance_component

  # Universes of 8 items and 6 levels of h, with 4 and 2 in the D study: the
  # other components have the multipliers 1 / n' - 1 / N'.
  d_finite <- d_study_general(
    g_nested, "p", universe_sizes = c(i = 8, h = 6), d_sizes = c(i = 4, h = 2)
  )
  tau <- vc[["p"]] + vc[["ph"]] / 6
  delta <- vc[["ph"]] * (1 / 2 - 1 / 6) + (pi^2 / 3) / 8
  Delta <- delta + vc[["h"]] * (1 / 2 - 1 / 6) + vc[["i:h"]] * (1 / 8 - 1 / 48)
  expect_equal(d_finite$coefficient_results$estimate,
               c(tau, delta, Delta, tau / (tau + delta), tau / (tau + Delta)))

  # Both facets fixed at the 4 items and 3 levels of h of the G study.
  d_fixed <- d_study_general(
    g_nested, "p", universe_sizes = c(i = 4, h = 3), d_sizes = c(i = 4, h = 3)
  )
  tau <- vc[["p"]] + vc[["ph"]] / 3
  error <- (pi^2 / 3) / 12
  expect_equal(d_fixed$coefficient_results$estimate,
               c(tau, error, error, tau / (tau + error), tau / (tau + error)))
})

test_that("one random effect is fitted by maximum likelihood", {
  set.seed(4)
  dat <- expand.grid(i = 1:5, p = 1:40)
  dat$score <- rbinom(nrow(dat), 1, plogis(rnorm(40, 0, 1.2)[dat$p]))
  g_nested <- g_study_general(dat, "i:p", family = "binomial")
  expect_identical(g_nested$method, "ml")

  # The scores of a person have one logit at an effect of zero, so the total
  # of n' scores is binomial given the effect. The EAP reliability of 3
  # scores and its SE, with the quadrature fit of a person SD and one logit.
  dense_nested <- dense_quadrature(transform(dat, i = 1))
  binomial_reliability <- function(parameters) {
    explained <- 0
    for (total in 0:3) {
      joint_density <- function(z, power) {
        prob <- plogis(parameters[2] + parameters[1] * z)
        return(dbinom(total, 3, prob) * dnorm(z) * (parameters[1] * z)^power)
      }
      probability <- integrate(joint_density, -10, 10, power = 0, rel.tol = 1e-10)$value
      first_moment <- integrate(joint_density, -10, 10, power = 1, rel.tol = 1e-10)$value
      explained <- explained + first_moment^2 / probability
    }
    return(explained / parameters[1]^2)
  }
  dense_parameters <- c(sqrt(dense_nested$estimate), dense_nested$items)
  d_nested <- d_study_general(g_nested, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 3))
  eap <- d_nested$coefficient_results[6, ]
  expect_identical(eap$quantity, "EAP")
  expect_equal(eap$estimate, binomial_reliability(dense_parameters), tolerance = 1e-4)
  expect_equal(
    eap$standard_error,
    reliability_se(binomial_reliability, dense_parameters, dense_nested$sd_items_vcov),
    tolerance = 1e-3
  )
})

test_that("family = \"binomial\" takes 0/1 scores, without ANOVA or variables", {
  expect_error(
    g_study_general(brennan_p_x_r_in_t, "p x (r:t)", family = "binomial"),
    "the scores are 0 or 1"
  )
  expect_error(
    g_study_general(brennan_p_x_i_missing, "p x i", family = "binomial", method = "anova"),
    "omit variables and method"
  )
  expect_error(
    g_study_general(brennan_p_x_i, "p x i", method = "ml"),
    "is for family"
  )
})
