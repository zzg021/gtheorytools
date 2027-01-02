# method = "bayes" with variables: D studies from posterior draws against the
# D study of each draw, the brms model against the data, and the posterior
# against a sampler of the exact likelihood of the sums of products.

# A multivariate G study given 7 draws of its components, as a Bayesian G study
# has them. The matrix of a linked effect is positive definite in each draw.
with_multivariate_draws <- function(g, level = 0.8, two_levels = character(0)) {
  index <- g$estimate_index
  keys <- rownames(index)
  n_variables <- length(g$variable_levels)
  set.seed(2)
  draws <- matrix(NA_real_, 7, length(keys), dimnames = list(NULL, keys))
  for (draw in 1:7) {
    for (effect in g$effects) {
      root <- matrix(rnorm(n_variables^2, mean = 0.5), n_variables)
      rows <- which(index$effect == effect)
      draws[draw, rows] <- crossprod(root)[cbind(index$j[rows], index$k[rows])]
    }
  }
  has_two_levels <- index$effect %in% two_levels
  names(has_two_levels) <- keys
  prior_weights <- matrix(1 / 7, 7, 2, dimnames = list(NULL, c("lkj_2", "half_normal")))
  prior_weights[, "half_normal"] <- NA_real_
  g_anova <- g
  g$estimates <- apply(draws, 2, median)
  g$variance_component_draws <- draws
  g$bayes_settings <- list(
    level = level, has_two_levels = has_two_levels, prior_weights = prior_weights
  )
  g$anova_study <- g_anova
  return(g)
}

expect_multivariate_d_study_of_each_draw <- function(g, universe_sizes, d_sizes = NULL,
                                                     d_design = NULL, weights = NULL) {
  g_draws <- with_multivariate_draws(g)
  run <- function(g_study) {
    return(d_study_general(
      g_study, "p", universe_sizes = universe_sizes, d_sizes = d_sizes,
      d_design = d_design, weights = weights
    ))
  }
  d <- run(g_draws)
  d_anova <- run(g)
  studies <- lapply(1:7, function(draw) {
    g$estimates <- g_draws$variance_component_draws[draw, ]
    return(run(g))
  })
  # The values of a quantity in the 7 D studies, one row for each.
  values_of <- function(get_values) {
    return(do.call(rbind, lapply(studies, function(study) as.vector(get_values(study)))))
  }
  expect_summaries <- function(table, draws) {
    expect_equal(table$estimate, apply(draws, 2, median))
    expect_equal(table$standard_error, apply(draws, 2, sd))
    expect_equal(table$lower, apply(draws, 2, quantile, probs = 0.1))
    expect_equal(table$upper, apply(draws, 2, quantile, probs = 0.9))
    return(invisible(NULL))
  }

  composite <- values_of(function(study) study$composite_results$estimate)
  expect_equal(unname(d$coefficient_draws), composite)
  expect_summaries(d$composite_results, composite)
  expect_equal(d$composite_results$anova_estimate, d_anova$composite_results$estimate)
  expect_summaries(
    d$composite_components, values_of(function(study) study$composite_components$estimate)
  )
  if (!is.null(d$equal_error_results)) {
    expect_summaries(
      d$equal_error_results, values_of(function(study) study$equal_error_results$estimate)
    )
  }
  expect_summaries(
    d$variable_results, values_of(function(study) study$variable_results$estimate)
  )
  expect_equal(d$variable_results$anova_estimate, d_anova$variable_results$estimate)
  # Equal weights of the draws give the median, here one of the 7 draws, and
  # a prior without weights gives NA.
  expect_equal(d$composite_results$lkj_2, d$composite_results$estimate)
  expect_true(all(is.na(d$composite_results$half_normal)))

  in_lower_triangle <- function(covariance) {
    return(covariance[upper.tri(covariance, diag = TRUE)])
  }
  for (quantity in c("tau", "delta", "Delta")) {
    draws <- values_of(function(study) study[[quantity]])
    expect_equal(as.vector(d[[quantity]]), apply(draws, 2, median))
    covariances <- d$covariance_results[d$covariance_results$quantity == quantity, ]
    in_order <- order(covariances$variable_2, covariances$variable_1)
    expect_summaries(
      covariances[in_order, ], values_of(function(study) in_lower_triangle(study[[quantity]]))
    )
    expect_equal(covariances$anova_estimate[in_order], in_lower_triangle(d_anova[[quantity]]))
    correlations <- d$correlation_results[d$correlation_results$quantity == quantity, ]
    expect_summaries(correlations, values_of(function(study) {
      return(cov2cor(study[[quantity]])[1, 2])
    }))
    shares <- values_of(function(study) study$effective_weights[[quantity]])
    expect_equal(d$effective_weights[[quantity]], apply(shares, 2, median))
  }
  for (effect in names(d$d_mean_matrices)) {
    draws <- values_of(function(study) study$d_mean_matrices[[effect]])
    expect_equal(as.vector(d$d_mean_matrices[[effect]]), apply(draws, 2, median))
  }
  return(invisible(NULL))
}

test_that("A multivariate D study from draws is the D study of each draw", {
  g_piv <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  expect_multivariate_d_study_of_each_draw(g_piv, c(i = Inf), c(i = 8), weights = c(.75, .25))
  expect_multivariate_d_study_of_each_draw(
    g_piv, c(i = 20), list(i = c("1" = 4, "2" = 8)), d_design = "p x (i:v)"
  )
  # At the limit both error variances vanish. Their correlations and
  # effective weights are undefined, but both coefficients are one.
  g_draws <- with_multivariate_draws(g_piv)
  limit <- d_study_general(g_draws, "p", c(i = Inf), c(i = Inf))
  expect_true(all(limit$coefficient_draws[, c("G", "Phi")] == 1))
  expect_true(all(is.na(limit$effective_weights$delta)))
  errors <- limit$correlation_results$quantity != "tau"
  expect_true(all(is.na(limit$correlation_results$lower[errors])))
  comparison <- compare_d_studies_general(
    g_draws, "p", c(i = Inf), list(i = c(4, Inf)), reference = 2
  )
  expect_equal(comparison$scenarios$diff_G, comparison$scenarios$G - 1)

  # The G-study pattern of unbalanced data and of missing scores.
  g_unbalanced <- g_study_general(
    brennan_p_x_i_in_h_x_v_unbalanced, "p x (i:(h x v))", method = "anova", variables = "v"
  )
  expect_multivariate_d_study_of_each_draw(g_unbalanced, c(i = Inf, h = Inf))
  # The limit as the items grow, with the sizes of equal error.
  expect_multivariate_d_study_of_each_draw(
    g_unbalanced, c(i = Inf, h = Inf), c(i = Inf, h = 2), weights = c(.25, .75)
  )
  g_missing <- g_study_general(
    brennan_p_x_i_x_v_missing, "p x i x v", method = "anova", variables = "v"
  )
  expect_multivariate_d_study_of_each_draw(g_missing, c(i = Inf))
})

test_that("Multivariate comparisons carry the draws and the ANOVA estimates", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  g_draws <- with_multivariate_draws(g)
  sizes <- list(i = list(c("1" = 4, "2" = 8), 6))
  comparison <- compare_d_studies_general(
    g_draws, "p", c(i = Inf), sizes, d_design = "p x (i:v)", weights = c(.5, .5)
  )
  d <- d_study_general(
    g_draws, "p", c(i = Inf), list(i = c("1" = 4, "2" = 8)), "p x (i:v)", c(.5, .5)
  )
  expect_equal(comparison$coefficient_draws[[1]], d$coefficient_draws)
  columns <- c("lower_G", "upper_G", "anova_G", "lower_Phi", "upper_Phi", "anova_Phi")
  from_d_study <- function(results) {
    rows <- results[results$quantity %in% c("G", "Phi"), c("lower", "upper", "anova_estimate")]
    return(c(t(as.matrix(rows))))
  }
  expect_equal(
    unname(unlist(comparison$scenarios[1, columns])), from_d_study(d$composite_results)
  )
  second <- d$variable_results[d$variable_results$variable == "2", ]
  expect_equal(
    unname(unlist(comparison$variable_scenarios[2, columns])), from_d_study(second)
  )
  expect_output(print(comparison), "anova_G and anova_Phi are the ANOVA estimates")
  G_draws <- sort(d$coefficient_draws[, "G"], decreasing = TRUE)
  selection <- find_d_designs(comparison, "G", mean(G_draws[2:3]), probability = 0)
  expect_equal(selection$designs$posterior_probability[1], 2 / 7)

  # The differences from the second D study are those of the composite in
  # each draw.
  compared <- compare_d_studies_general(
    g_draws, "p", c(i = Inf), sizes, d_design = "p x (i:v)", weights = c(.5, .5), reference = 2
  )
  d_reference <- d_study_general(g_draws, "p", c(i = Inf), c(i = 6), "p x (i:v)", c(.5, .5))
  for (quantity in c("G", "Phi")) {
    difference <- d$coefficient_draws[, quantity] - d_reference$coefficient_draws[, quantity]
    expect_equal(
      unname(unlist(compared$scenarios[
        1, paste0(c("diff_", "se_diff_", "lower_diff_", "upper_diff_"), quantity)
      ])),
      unname(c(median(difference), sd(difference), quantile(difference, c(0.1, 0.9))))
    )
  }
})

test_that("Quantities that use an effect with 2 levels have no posterior SD", {
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  g_draws <- with_multivariate_draws(g, two_levels = "i")
  d <- d_study_general(g_draws, "p", c(i = Inf), c(i = 8))
  without_sd <- d$composite_results$quantity[is.na(d$composite_results$standard_error)]
  expect_identical(without_sd, "Delta")
  expect_true(all(is.na(d$Delta_se)))
  expect_false(anyNA(d$delta_se))
  expect_true(all(is.na(d$d_mean_se_matrices$i)))
  expect_false(anyNA(d$composite_results[c("estimate", "lower", "upper")]))
})

test_that("The weights of the draws are the ratios of the prior densities", {
  index <- .element_index(c("p", "i"), c("p", "i"), 3)
  set.seed(3)
  n_draws <- 400
  correlations <- matrix(NA_real_, n_draws, 6)
  log_ratio <- numeric(n_draws)
  is_pair <- index$j != index$k
  colnames(correlations) <- rownames(index)[is_pair]
  for (draw in seq_len(n_draws)) {
    for (effect in 1:2) {
      correlation <- cov2cor(crossprod(matrix(rnorm(24), 8)))
      columns <- 3 * effect - (2:0)
      pairs <- index[is_pair, ][columns, ]
      correlations[draw, columns] <- correlation[cbind(pairs$j, pairs$k)]
      log_ratio[[draw]] <- log_ratio[[draw]] + log(det(correlation))
    }
  }
  score_sd <- c(1, 2, 3)
  standard_deviations <- matrix(rexp(6 * n_draws, 4), n_draws)
  colnames(standard_deviations) <- rownames(index)[!is_pair]
  draws <- list(
    standard_deviations = standard_deviations, correlations = correlations,
    components = matrix(0, n_draws, nrow(index))
  )
  weights <- .other_prior_weights(draws, index, score_sd, NULL)
  expect_equal(weights[, "lkj_2"], exp(log_ratio) / sum(exp(log_ratio)))
  density_ratio <- rep(1, n_draws)
  for (column in 1:6) {
    scale <- rep(score_sd, 2)[[column]]
    values <- standard_deviations[, column]
    density_ratio <- density_ratio * dnorm(values, 0, scale / 2) / (dt(values / scale, 3) / scale)
  }
  expect_equal(weights[, "half_normal"], density_ratio / sum(density_ratio))

  # A prior that the user replaced has no weights.
  user_prior <- data.frame(class = "rescor")
  weights <- .other_prior_weights(draws, index, score_sd, user_prior)
  expect_true(all(is.na(weights[, "lkj_2"])))
  expect_false(anyNA(weights[, "half_normal"]))

  # The smallest value with at least half of the weight at or below it.
  expect_identical(.weighted_medians(cbind(c(3, 1, 2)), c(.2, .3, .5)), 2)
  expect_identical(.weighted_medians(cbind(c(3, 1, 2)), c(.6, .3, .1)), 3)
})

test_that("The brms model has the scores and the levels of each variable", {
  skip_if_not_installed("brms")
  # The model of a Bayesian G study and its data for Stan.
  model_of <- function(data, design, prior = NULL) {
    anova <- g_study_general(data, design, method = "anova", variables = "v")
    observed <- anova$observed_design
    observed$score <- data$score[!is.na(data$score)]
    linked <- anova$linked_effects
    model <- .multivariate_brms_model(observed, "v", anova$effects, linked)
    priors <- .multivariate_brms_prior(prior, model)
    model$standata <- brms::make_standata(
      model$formula, data = model$data, family = gaussian(), prior = priors
    )
    model$priors <- priors
    return(model)
  }

  # Missing scores for one variable only are parameters of that variable.
  dat <- brennan_p_x_i_x_v
  first_missing <- which(dat$v == levels(factor(dat$v))[[1]])[c(2, 9, 30)]
  dat$score[first_missing] <- NA
  model <- model_of(dat, "p x i x v")
  expect_identical(nrow(model$data), 60L)
  expect_equal(model$standata$Nmi_v1, 3)
  expect_null(model$standata$Nmi_v2)
  expect_equal(model$data$v2, dat$score[dat$v == levels(factor(dat$v))[[2]]][
    match(
      paste(model$data$p, model$data$i),
      with(dat[dat$v == levels(factor(dat$v))[[2]], ], paste(p, i))
    )
  ])

  # An effect nested within v has the levels of each variable, and a linked
  # effect the levels of both.
  user_prior <- c(
    brms::set_prior("normal(0, 1)", class = "sd", group = "p:h"),
    brms::set_prior("normal(0, 2)", class = "sd", group = "i:h"),
    brms::set_prior("normal(0, 3)", class = "sigma", resp = "v2"),
    brms::set_prior("lkj(4)", class = "cor")
  )
  dat <- brennan_p_x_i_in_h_x_v_unbalanced
  model <- model_of(dat, "p x (i:(h x v))", user_prior)
  n_levels <- unlist(model$standata[grep("^N_[0-9]+$", names(model$standata))])
  expect_setequal(n_levels, c(10, 3, 12, 30))
  expect_equal(c(model$standata$N_v1, model$standata$N_v2), c(120, 120))
  expect_equal(
    sort(as.vector(model$standata$Y_v1)), sort(dat$score[dat$v == levels(factor(dat$v))[[1]]])
  )
  # A prior without a variable is for both, and replaces the default of its
  # class unless it names an effect.
  priors <- as.data.frame(model$priors)
  of_effect <- priors[nzchar(priors$group), ]
  expect_setequal(
    paste(of_effect$prior, of_effect$group, of_effect$resp),
    c("normal(0, 1) h:p v1", "normal(0, 1) h:p v2",
      "normal(0, 2) h.i.v1 v1", "normal(0, 2) h.i.v2 v2")
  )
  expect_identical(priors$prior[priors$class == "cor"], "lkj(4)")
  sigma <- priors[priors$class == "sigma", ]
  expect_identical(sigma$prior[sigma$resp == "v2"], "normal(0, 3)")
  expect_match(sigma$prior[sigma$resp == "v1"], "^student_t\\(3, 0, ")
  expect_identical(sum(priors$class == "sd" & !nzchar(priors$group)), 2L)
})

test_that("User priors are kept in any order, and one with its variable is used first", {
  skip_if_not_installed("brms")
  g <- g_study_general(brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v")
  observed <- g$observed_design
  observed$score <- brennan_p_x_i_x_v$score
  model <- .multivariate_brms_model(observed, "v", g$effects, g$linked_effects)
  user_prior <- c(
    brms::set_prior("normal(0, 1)", class = "sd", group = "i"),
    brms::set_prior("normal(0, 2)", class = "sd"),
    brms::set_prior("normal(0, 3)", class = "sd", resp = "v2"),
    brms::set_prior("lkj(3)", class = "cor", group = "p"),
    brms::set_prior("lkj(4)", class = "cor")
  )
  expected <- c(
    "lkj(1) rescor  ", "lkj(3) cor p ", "lkj(4) cor  ",
    "normal(0, 1) sd i v1", "normal(0, 1) sd i v2",
    "normal(0, 2) sd  v1", "normal(0, 3) sd  v2"
  )
  for (rows in list(1:5, 5:1, c(3, 1, 5, 2, 4))) {
    prior <- .multivariate_brms_prior(user_prior[rows, ], model)
    prior <- prior[!(prior$class %in% c("Intercept", "sigma")), ]
    expect_setequal(paste(prior$prior, prior$class, prior$group, prior$resp), expected)
  }
})

test_that("Each cell of a random effect is a level of its own in brms", {
  cells <- expand.grid(p = c("1", "1_1", "2"), h = c("1", "1_1"), i = c("a_1", "b_1"))
  distinct <- .distinct_brms_levels(cells, c("p", "p:h", "h:i"))
  expect_identical(length(unique(paste(distinct$p, distinct$h, sep = "_"))), 6L)
  # Names that brms keeps apart are unchanged.
  expect_identical(distinct$i, cells$i)
  expect_identical(.distinct_brms_levels(cells, c("p", "p:i")), cells)
})


# Draws from the posterior of a study with two variables by random-walk
# Metropolis, without brms: `n_chains` chains are updated together, and the
# draws are the states of every chain at 100 iterations. The parameters are the
# log SDs and the Fisher z values of the correlations of `effects`. Each SD has
# a half Student-t prior with 3 degrees of freedom and the scale of its
# variable, or `half_normal` a half-normal with half that scale, and each
# correlation the prior LKJ(`eta`), (1 - r^2)^(eta - 1). `log_likelihood` is a
# function of the components, a list of vectors such as p11, p12, and p22.
metropolis_two_variables <- function(log_likelihood, effects, linked_effects, score_sd,
                                     eta = 1, half_normal = FALSE, n_chains = 1000,
                                     n_iterations = 1500) {
  sd_names <- paste0(rep(effects, each = 2), c("11", "22"))
  z_names <- paste0(linked_effects, "12")
  names_all <- c(sd_names, z_names)
  sd_scale <- rep(score_sd, length(effects))
  as_draws <- function(state) {
    draws <- list()
    for (k in seq_along(sd_names)) {
      draws[[sd_names[[k]]]] <- exp(2 * state[, k])
    }
    for (effect in linked_effects) {
      draws[[paste0(effect, "12")]] <- tanh(state[, paste0(effect, "12")]) *
        sqrt(draws[[paste0(effect, "11")]] * draws[[paste0(effect, "22")]])
    }
    return(draws)
  }
  log_posterior <- function(state) {
    result <- log_likelihood(as_draws(state))
    for (k in seq_along(sd_names)) {
      scaled <- exp(state[, k]) / sd_scale[[k]]
      log_prior <- dt(scaled, df = 3, log = TRUE)
      if (half_normal) {
        log_prior <- dnorm(scaled, sd = 0.5, log = TRUE)
      }
      result <- result + log_prior + state[, k]
    }
    for (z_name in z_names) {
      result <- result + eta * log1p(-tanh(state[, z_name])^2)
    }
    return(result)
  }

  state <- matrix(
    rnorm(n_chains * length(names_all), sd = 0.5), n_chains, dimnames = list(NULL, names_all)
  )
  state[, sd_names] <- state[, sd_names] + rep(log(sd_scale / 2), each = n_chains)
  current <- log_posterior(state)
  step <- rep(1, length(names_all))
  kept <- list()
  for (iteration in seq_len(n_iterations)) {
    for (k in seq_along(names_all)) {
      proposal <- state
      proposal[, k] <- proposal[, k] + rnorm(n_chains, sd = step[[k]])
      proposed <- log_posterior(proposal)
      accepted <- log(runif(n_chains)) < proposed - current
      state[accepted, k] <- proposal[accepted, k]
      current[accepted] <- proposed[accepted]
      if (iteration <= 200) {
        step[[k]] <- step[[k]] * exp(mean(accepted) - 0.44)
      }
    }
    if (iteration > 500 && iteration %% 10 == 0) {
      kept[[length(kept) + 1]] <- do.call(cbind, as_draws(state))
    }
  }
  return(do.call(rbind, kept))
}

# Minus half of df log|L| + tr(L^-1 S) for 2 x 2 matrices L given by vectors.
wishart_log_likelihood <- function(sums, df, l11, l12, l22) {
  determinant <- l11 * l22 - l12^2
  trace <- (sums[1, 1] * l22 + sums[2, 2] * l11 - 2 * sums[1, 2] * l12) / determinant
  return(-(df * log(determinant) + trace) / 2)
}

# The largest difference between the probabilities of the sampled quantiles
# under the reference draws and their own.
largest_shift <- function(draws, reference, probabilities = c(.025, .1, .25, .5, .75, .9, .975)) {
  shift <- vapply(colnames(reference), function(name) {
    sampled <- quantile(draws[, name], probabilities)
    below <- vapply(sampled, function(value) mean(reference[, name] <= value), numeric(1))
    return(max(abs(below - probabilities)))
  }, numeric(1))
  return(max(shift))
}

# The largest difference between .5 and the probability of a reported median
# under the reference draws.
median_shift <- function(medians, reference) {
  below <- colMeans(sweep(reference, 2, medians) <= 0)
  return(max(abs(below - 0.5)))
}

# The scores of a balanced variable: a row for each person, a column for each
# item.
score_matrix <- function(dat) {
  return(tapply(dat$score, list(dat$p, dat$i), mean))
}

centered_products <- function(means) {
  return(crossprod(sweep(means, 2, colMeans(means))))
}

# From the reference draws with one seed, the prior LKJ(2) or the half-normal
# prior gives a largest shift of .12 or more; the tolerance here is .03.
test_that("The posterior of p x i x v is that of its sums of products (Table 9.3)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  dat <- brennan_p_x_i_x_v
  g <- g_study_general(
    dat, "p x i x v", method = "bayes", variables = "v",
    bayes_options = list(iter = 8000, seed = 1, cores = 2)
  )

  # With flat priors for the means, the sums of products of balanced data are
  # sufficient and independent (Brennan 2001, Table 9.2).
  scores <- lapply(split(dat, dat$v), score_matrix)
  n_p <- nrow(scores[[1]])
  n_i <- ncol(scores[[1]])
  products_p <- n_i * centered_products(vapply(scores, rowMeans, numeric(n_p)))
  products_i <- n_p * centered_products(vapply(scores, colMeans, numeric(n_i)))
  products_pi <- centered_products(vapply(scores, as.vector, numeric(n_p * n_i))) -
    products_p - products_i
  log_likelihood <- function(draws) {
    residual <- wishart_log_likelihood(
      products_pi, (n_p - 1) * (n_i - 1), draws$pi11, draws$pi12, draws$pi22
    )
    persons <- wishart_log_likelihood(
      products_p, n_p - 1, draws$pi11 + n_i * draws$p11,
      draws$pi12 + n_i * draws$p12, draws$pi22 + n_i * draws$p22
    )
    items <- wishart_log_likelihood(
      products_i, n_i - 1, draws$pi11 + n_p * draws$i11,
      draws$pi12 + n_p * draws$i12, draws$pi22 + n_p * draws$i22
    )
    return(residual + persons + items)
  }
  effects <- c("p", "i", "pi")
  score_sd <- vapply(split(dat$score, dat$v), sd, numeric(1))
  set.seed(1)
  reference <- metropolis_two_variables(log_likelihood, effects, effects, score_sd)

  index <- g$estimate_index
  draws <- g$variance_component_draws
  colnames(draws) <- paste0(index$effect, index$j, index$k)
  expect_lt(largest_shift(draws, reference), 0.03)

  # The tables hold the medians, SDs, and intervals of the draws, and the
  # estimates of method = "anova".
  components <- g$variance_components
  expect_equal(components$estimate, unname(apply(draws, 2, median)))
  expect_equal(components$standard_error, unname(apply(draws, 2, sd)))
  expect_equal(components$upper, unname(apply(draws, 2, quantile, probs = 0.975)))
  anova <- g_study_general(dat, "p x i x v", method = "anova", variables = "v")
  expect_equal(components$anova_estimate, unname(anova$estimates))
  # A summary has the intervals of its own level.
  narrow <- summary(g, level = 0.5)
  expect_equal(
    narrow$variance_components$upper, unname(apply(draws, 2, quantile, probs = 0.75))
  )
  expect_output(print(narrow), "50% credible intervals")
  for (effect in effects) {
    pair <- g$correlations[g$correlations$effect == effect, ]
    values <- draws[, paste0(effect, "12")] /
      sqrt(draws[, paste0(effect, "11")] * draws[, paste0(effect, "22")])
    expect_equal(pair$estimate, median(values))
    expect_equal(pair$lower, quantile(values, 0.025, names = FALSE))
    narrow_pair <- narrow$correlations[narrow$correlations$effect == effect, ]
    expect_equal(narrow_pair$lower, quantile(values, 0.25, names = FALSE))
    expect_equal(pair$anova_estimate, cov2cor(anova$component_matrices[[effect]])[1, 2])
  }

  # The medians under the two other priors.
  names(components$lkj_2) <- colnames(draws)
  reference <- metropolis_two_variables(log_likelihood, effects, effects, score_sd, eta = 2)
  medians <- components$lkj_2[match(colnames(reference), colnames(draws))]
  expect_lt(median_shift(medians, reference), 0.03)
  reference <- metropolis_two_variables(
    log_likelihood, effects, effects, score_sd, half_normal = TRUE
  )
  medians <- components$half_normal[match(colnames(reference), colnames(draws))]
  expect_lt(median_shift(medians, reference), 0.03)

  expect_output(print(g), "Posterior medians under other priors")
  d <- d_study_general(g, "p", c(i = Inf), c(i = 8))
  expect_output(print(d), "Intervals are 95%")
})

test_that("The posterior of p x (i:v) is that of its sums of products (Sec. 9.1)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # The first two levels of h, with 2 and 4 items, as variables.
  dat <- brennan_p_x_i_in_h_unbalanced
  dat <- droplevels(dat[dat$h %in% levels(factor(dat$h))[1:2], ])
  g <- g_study_general(
    dat, "p x (i:h)", method = "bayes", variables = "h",
    bayes_options = list(iter = 8000, seed = 1, cores = 2)
  )

  # The persons' means over the items of each variable have the covariance
  # matrix S(p) + diag(s2(pi) / n_i); the other sums of squares are those of
  # each variable alone.
  scores <- lapply(split(dat, dat$h), function(dat_h) score_matrix(droplevels(dat_h)))
  n_p <- nrow(scores[[1]])
  n_i <- vapply(scores, ncol, integer(1))
  products_p <- centered_products(vapply(scores, rowMeans, numeric(n_p)))
  squares_i <- vapply(scores, function(y) n_p * sum((colMeans(y) - mean(y))^2), numeric(1))
  squares_pi <- vapply(scores, function(y) {
    residuals <- y - outer(rowMeans(y), colMeans(y), "+") + mean(y)
    return(sum(residuals^2))
  }, numeric(1))
  log_likelihood <- function(draws) {
    result <- wishart_log_likelihood(
      products_p, n_p - 1, draws$p11 + draws$pi11 / n_i[[1]], draws$p12,
      draws$p22 + draws$pi22 / n_i[[2]]
    )
    for (j in 1:2) {
      residual <- draws[[paste0("pi", j, j)]]
      items <- residual + n_p * draws[[paste0("i", j, j)]]
      df_i <- n_i[[j]] - 1
      result <- result - (df_i * log(items) + squares_i[[j]] / items) / 2
      result <- result -
        (df_i * (n_p - 1) * log(residual) + squares_pi[[j]] / residual) / 2
    }
    return(result)
  }
  score_sd <- vapply(split(dat$score, dat$h), sd, numeric(1))
  set.seed(1)
  reference <- metropolis_two_variables(log_likelihood, c("p", "i", "pi"), "p", score_sd)
  index <- g$estimate_index
  draws <- g$variance_component_draws
  colnames(draws) <- paste0(index$effect, index$j, index$k)
  expect_lt(largest_shift(draws, reference), 0.03)

  # Two items for the first variable.
  components <- g$variance_components
  without_sd <- components[is.na(components$standard_error), ]
  expect_identical(without_sd$effect, "i")
  expect_identical(without_sd$variable_1, g$variable_levels[[1]])
  d <- d_study_general(g, "p", c(i = Inf), c(i = 8))
  is_na <- is.na(d$variable_results$standard_error)
  expect_identical(
    paste(d$variable_results$variable, d$variable_results$quantity)[is_na],
    paste(g$variable_levels[[1]], "Delta")
  )
  expect_output(print(g), "Effects with fewer than 5 levels")
})
