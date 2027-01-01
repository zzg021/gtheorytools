# Multivariate G studies by REML against the mean-product estimates of
# balanced data, a REML fit from n x n matrices, and an lme4 fit of the same
# model.

skip_if_not_installed("glmmTMB")

# The covariance matrix of the scores is V = sum_m phi_m G_m over the
# elements phi_m. With Z_v the indicator matrix of the cells of an effect
# among the scores of variable v, a variance of variable v has
# G = Z_v Z_v', and a covariance of variables v and w has
# G = Z_v Z_w' + Z_w Z_v'. The elements are in the package's order: by
# effect, then by the second variable, then by the first. `effects` lists
# the data columns of each effect; `linked` names those with covariances.
element_matrices <- function(dat, variable, effects, linked) {
  variable_levels <- levels(factor(dat[[variable]]))
  result <- list()
  for (effect in names(effects)) {
    cells <- interaction(dat[effects[[effect]]], drop = TRUE)
    z <- outer(as.integer(cells), seq_len(nlevels(cells)), `==`) * 1
    z_v <- lapply(variable_levels, function(level) z * (dat[[variable]] == level))
    for (k in seq_along(variable_levels)) {
      first <- if (effect %in% linked) seq_len(k) else k
      for (j in first) {
        g <- tcrossprod(z_v[[j]], z_v[[k]])
        if (j != k) {
          g <- g + t(g)
        }
        result[[paste(effect, j, k, sep = "|")]] <- g
      }
    }
  }
  return(result)
}

# P = V^-1 - V^-1 X (X' V^-1 X)^-1 X' V^-1, with the variable means as X.
reml_projection <- function(phi, g_matrices, x) {
  v_inverse <- solve(Reduce(`+`, Map(`*`, phi, g_matrices)))
  v_inverse_x <- v_inverse %*% x
  return(v_inverse - v_inverse_x %*% solve(t(x) %*% v_inverse_x, t(v_inverse_x)))
}

# The REML score (y'P G_k P y - tr(P G_k)) / 2, expected information
# tr(P G_k P G_l) / 2, and observed information
# y'P G_k P G_l P y - tr(P G_k P G_l) / 2 at phi.
reml_derivatives <- function(phi, y, x, g_matrices) {
  q <- length(g_matrices)
  p_matrix <- reml_projection(phi, g_matrices, x)
  py <- p_matrix %*% y
  pg <- lapply(g_matrices, function(g) p_matrix %*% g)
  score <- numeric(q)
  expected <- matrix(0, q, q)
  observed <- matrix(0, q, q)
  for (k in 1:q) {
    score[k] <- (sum(py * (g_matrices[[k]] %*% py)) - sum(diag(pg[[k]]))) / 2
    for (l in 1:q) {
      expected[k, l] <- sum(pg[[k]] * t(pg[[l]])) / 2
      observed[k, l] <- as.numeric(t(py) %*% g_matrices[[k]] %*% pg[[l]] %*% py) -
        expected[k, l]
    }
  }
  return(list(score = score, expected = expected, observed = observed))
}

# REML by Fisher scoring from `start`, and the inverse observed information.
dense_multivariate_reml <- function(y, x, g_matrices, start) {
  phi <- start
  for (iteration in 1:200) {
    derivatives <- reml_derivatives(phi, y, x, g_matrices)
    step <- solve(derivatives$expected, derivatives$score)
    phi <- phi + step
    if (max(abs(step)) < 1e-11 * max(abs(phi))) {
      break
    }
  }
  observed <- reml_derivatives(phi, y, x, g_matrices)$observed
  return(list(estimates = phi, vcov = solve(observed)))
}

# The scores, the indicators of the variables, and the G matrices.
dense_setup <- function(dat, variable, effects, linked) {
  dat <- dat[!is.na(dat$score), ]
  variable_factor <- factor(dat[[variable]])
  return(list(
    y = dat$score,
    x = outer(as.integer(variable_factor), seq_len(nlevels(variable_factor)), `==`) * 1,
    g_matrices = element_matrices(dat, variable, effects, linked)
  ))
}

# The dense fit starts with the variance of each variable's scores divided
# equally among its effects, and covariances of zero.
expect_dense_multivariate_reml <- function(g, dat, variable, effects, linked) {
  setup <- dense_setup(dat, variable, effects, linked)
  expect_identical(names(g$estimates), names(setup$g_matrices))
  score_variance <- tapply(setup$y, max.col(setup$x), var)
  keys <- strsplit(names(setup$g_matrices), "|", fixed = TRUE)
  start <- vapply(
    keys,
    function(key) {
      if (key[[2]] != key[[3]]) {
        return(0)
      }
      return(score_variance[[key[[2]]]] / length(effects))
    },
    numeric(1)
  )
  dense <- dense_multivariate_reml(setup$y, setup$x, setup$g_matrices, start)
  expect_lt(max(abs(g$estimates - dense$estimates)), 1e-4 * max(abs(dense$estimates)))
  expect_lt(max(abs(g$estimate_vcov - dense$vcov)), 1e-3 * max(abs(dense$vcov)))
}

test_that("REML gives the mean-product estimates of balanced data (Table 9.3)", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", variables = "v")
  g_anova <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  expect_identical(g$method, "reml")
  expect_lt(max(abs(g$estimates - g_anova$estimates)), 1e-4)

  # Each variable has its own mean and scale: with the scores of variable 2
  # multiplied by 100 and shifted, the components of variables j and k and
  # their standard errors are multiplied by 100 for each of j and k equal
  # to 2.
  moved <- brennan_p_x_i_x_v
  moved$score[moved$v == 2] <- 100 * moved$score[moved$v == 2] + 1000
  g_moved <- g_study_general(moved, "p x i x v", variables = "v")
  factor <- c(1, 100, 1e4)[g$estimate_index$j + g$estimate_index$k - 1]
  expect_equal(g_moved$estimates / factor, g$estimates, tolerance = 1e-6)
  expect_equal(g_moved$estimate_vcov / outer(factor, factor), g$estimate_vcov, tolerance = 1e-6)
})

test_that("crossed REML handles missing scores and an effect named if", {
  dat <- brennan_p_x_i_x_v_missing
  g <- g_study_general(
    dat, "i x f x v", facets = c(i = "p", f = "i", v = "v"), variables = "v"
  )
  effects <- list(i = "p", f = "i", "if" = c("p", "i"))
  expect_dense_multivariate_reml(g, dat, "v", effects, names(effects))
})

test_that("REML agrees with the n x n calculation: p x (i:h) with h the variables", {
  dat <- brennan_p_x_i_in_h_unbalanced
  g <- g_study_general(dat, "p x (i:h)", variables = "h")
  expect_dense_multivariate_reml(g, dat, "h", effects_p_x_i, "p")
})

# The item variance of variable 1 is generated at zero. At an estimate of
# zero the REML score of that variance is negative, and the scores of the
# other elements are zero.
test_that("a variance estimated at zero has an NA standard error", {
  set.seed(7)
  dat <- expand.grid(p = 1:40, i = 1:5, v = 1:2)
  person <- matrix(rnorm(80), 40) %*% chol(matrix(c(1, 0.6, 0.6, 1), 2))
  item <- cbind(rep(0, 5), rnorm(5, 0, sqrt(0.3)))
  dat$score <- person[cbind(dat$p, dat$v)] + item[cbind(dat$i, dat$v)] +
    rnorm(nrow(dat))
  expect_warning(
    g <- g_study_general(dat, "p x (i:v)", variables = "v"),
    "Estimated at the boundary"
  )
  at_zero <- names(g$estimates) == "i|1|1"
  expect_identical(is.na(g$variance_components$standard_error), at_zero)

  setup <- dense_setup(dat, "v", effects_p_x_i, "p")
  score <- reml_derivatives(g$estimates, setup$y, setup$x, setup$g_matrices)$score
  expect_lt(score[at_zero], -1)
  expect_lt(max(abs(score[!at_zero])), 1e-4)

  # G of the composite does not use the item variances, so its difference
  # between 4 and 10 items has a standard error, from the derivatives of
  # tau / (tau + delta_1 / n') with tau = w' Sigma_p w and
  # delta_1 = w' Sigma_pi w. Phi uses both item variances.
  w <- c(-1, 1)
  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf), list(i = c(4, 10)), weights = w, reference = 1
  )
  used <- c("p|1|1", "p|1|2", "p|2|2", "pi|1|1", "pi|2|2")
  tau_weights <- c(w[1]^2, 2 * w[1] * w[2], w[2]^2, 0, 0)
  delta_weights <- c(0, 0, 0, w^2)
  tau <- sum(tau_weights * g$estimates[used])
  delta_1 <- sum(delta_weights * g$estimates[used])
  derivatives <- function(n) {
    total <- tau + delta_1 / n
    return((delta_1 / n * tau_weights - tau * delta_weights / n) / total^2)
  }
  difference <- derivatives(10) - derivatives(4)
  expect_equal(
    comparison$scenarios$se_diff_G[2],
    sqrt(drop(difference %*% g$estimate_vcov[used, used] %*% difference))
  )
  expect_equal(is.na(comparison$scenarios$se_diff_Phi), c(FALSE, TRUE))
})

# In p x (i:h) x v of Table 11.7's design, the matrix of h, with three
# levels, is estimated with a correlation of 1. Its standard errors are NA,
# and the other elements have the inverse of their block of the observed
# information at the estimates. lme4 fits the same model, with the residual
# as a random term for the cells, so the residual matrix is that term's plus
# sigma^2 I.
test_that("a matrix estimated at the boundary has NA standard errors", {
  dat <- brennan_p_x_i_in_h_x_v_unbalanced
  expect_warning(
    g <- g_study_general(dat, "p x (i:h) x v", variables = "v"),
    "Estimated at the boundary"
  )
  at_boundary <- g$estimate_index$effect == "h"
  expect_true(all(is.na(g$variance_components$standard_error[at_boundary])))
  correlation_h <- cov2cor(g$component_matrices$h)[1, 2]
  expect_gt(correlation_h, 1 - 1e-4)

  setup <- dense_setup(dat, "v", effects_p_x_i_in_h, names(effects_p_x_i_in_h))
  observed <- reml_derivatives(g$estimates, setup$y, setup$x, setup$g_matrices)$observed
  expected_vcov <- solve(observed[!at_boundary, !at_boundary])
  package_vcov <- g$estimate_vcov[!at_boundary, !at_boundary]
  expect_lt(max(abs(package_vcov - expected_vcov)), 1e-3 * max(abs(expected_vcov)))

  model_data <- dat
  model_data$v <- factor(model_data$v)
  for (effect in names(effects_p_x_i_in_h)) {
    model_data[[paste0("cell_", effect)]] <- interaction(
      model_data[effects_p_x_i_in_h[[effect]]], drop = TRUE
    )
  }
  fit <- suppressMessages(lme4::lmer(
    score ~ 0 + v + (0 + v | `cell_p`) + (0 + v | `cell_h`) + (0 + v | `cell_i:h`) +
      (0 + v | `cell_ph`) + (0 + v | `cell_pi:h`),
    data = model_data, REML = TRUE,
    control = lme4::lmerControl(
      optimizer = "bobyqa", check.nobs.vs.nRE = "ignore", check.nobs.vs.nlev = "ignore",
      calc.derivs = FALSE
    )
  ))
  components <- lme4::VarCorr(fit)
  for (effect in names(effects_p_x_i_in_h)) {
    lme4_matrix <- unclass(components[[paste0("cell_", effect)]])[1:2, 1:2]
    if (effect == "pi:h") {
      lme4_matrix <- lme4_matrix + diag(sigma(fit)^2, 2)
    }
    expect_lt(max(abs(g$component_matrices[[effect]] - lme4_matrix)), 1e-3)
  }
})

# With two sessions the matrix of o always has a correlation of 1. The
# matrices of the other effects are estimated inside their boundaries in the
# first data set, and there the REML scores of their elements are zero. In the
# second, without session effects, the variances of o are estimated at zero.
test_that("a singular session matrix leaves the other effects at the REML maximum", {
  simulate_sessions <- function(session_sd) {
    dat <- expand.grid(t = 1:4, p = 1:40, o = 1:2, c = 1:2)
    person <- matrix(rnorm(80), 40) %*% chol(matrix(c(1, .9, .9, 1.1), 2))
    session <- session_sd * matrix(rnorm(4), 2) %*% chol(matrix(c(1, .8, .8, 1), 2))
    person_session <- matrix(rnorm(160), 80) %*% chol(matrix(c(.3, .24, .24, .3), 2))
    dat$score <- person[cbind(dat$p, dat$c)] + session[cbind(dat$o, dat$c)] +
      person_session[cbind(dat$p + 40 * (dat$o - 1), dat$c)] + rnorm(nrow(dat))
    return(dat)
  }

  set.seed(5)
  dat <- simulate_sessions(0.3)
  expect_warning(
    g <- g_study_general(dat, "t:(p x o x c)", variables = "c"), "Estimated at the boundary"
  )
  expect_identical(g$fit_diagnostics$convergence_code, 0L)
  at_boundary <- g$estimate_index$effect == "o"
  expect_identical(is.na(g$variance_components$standard_error), at_boundary)
  effects <- list(p = "p", o = "o", po = c("p", "o"), "t:po" = c("t", "p", "o"))
  setup <- dense_setup(dat, "c", effects, c("p", "o", "po"))
  expect_identical(names(g$estimates), names(setup$g_matrices))
  score <- reml_derivatives(g$estimates, setup$y, setup$x, setup$g_matrices)$score
  expect_lt(max(abs(score[!at_boundary])), 0.01)

  set.seed(19)
  dat <- simulate_sessions(0)
  expect_warning(
    g <- g_study_general(dat, "t:(p x o x c)", variables = "c"), "Estimated at the boundary"
  )
  expect_lt(max(abs(g$component_matrices$o)), 1e-6)
})

# The D study uses the covariance matrix of the REML estimates: with
# n'_i = 8, tau = Sigma_p, delta = Sigma_pi / 8, and
# Delta = (Sigma_i + Sigma_pi) / 8, and the composite with weights w has
# w' Sigma w of each.
test_that("D-study standard errors follow from the REML covariance matrix", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", variables = "v")
  weights <- c(.75, .25)
  d <- d_study_general(
    g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 8), weights = weights
  )
  estimates <- g$estimates
  vcov <- g$estimate_vcov
  quadratic <- c(weights[1]^2, 2 * weights[1] * weights[2], weights[2]^2)
  zero <- c(0, 0, 0)
  coefficients <- rbind(
    tau = c(quadratic, zero, zero),
    delta = c(zero, zero, quadratic / 8),
    Delta = c(zero, quadratic / 8, quadratic / 8)
  )
  composite <- d$composite_results
  rows <- match(c("tau", "delta", "Delta"), composite$quantity)
  expect_equal(composite$estimate[rows], as.vector(coefficients %*% estimates))
  expect_equal(
    composite$standard_error[rows],
    unname(sqrt(diag(coefficients %*% vcov %*% t(coefficients))))
  )

  # G = tau / (tau + delta), by the delta method.
  tau <- sum(coefficients["tau", ] * estimates)
  delta <- sum(coefficients["delta", ] * estimates)
  gradient <- (delta * coefficients["tau", ] - tau * coefficients["delta", ]) / (tau + delta)^2
  expect_equal(
    composite$standard_error[composite$quantity == "G"],
    sqrt(as.numeric(gradient %*% vcov %*% gradient))
  )
  expect_equal(unname(d$delta_se[1, 2]), sqrt(vcov["pi|1|2", "pi|1|2"]) / 8)
})
