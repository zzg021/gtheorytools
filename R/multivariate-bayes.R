# Multivariate G and D studies by Markov chain Monte Carlo. The model is that
# of method = "reml", fitted with brms with each variable as a response. A
# linked effect has a standard deviation for each variable and a correlation
# matrix. With every facet linked, the residuals of the variables are
# correlated; otherwise they are independent.

# The brms model of the scores: its data, its formula, and the grouping factor
# of each random effect for each variable. The responses are named by the
# variable facet and the position of the variable among its levels: v1, v2.
#
# With every facet linked, the data have a row for each cell and a column for
# each variable. brms drops the rows with a missing response unless its
# formula has mi(), which makes the missing scores parameters. Otherwise the
# data have a row for each score, and subset() selects those of a variable.
.multivariate_brms_model <- function(observed, variable, within_effects, linked_effects) {
  variable_levels <- levels(observed[[variable]])
  variables <- seq_along(variable_levels)
  responses <- paste0(variable, variables)
  residual_effect <- within_effects[[length(within_effects)]]
  random_effects <- within_effects[-length(within_effects)]
  residual_linked <- residual_effect %in% linked_effects
  within_facets <- .parse_effect(residual_effect)

  if (residual_linked) {
    cells <- .cell_index(observed[within_facets])
    n_cells <- max(cells)
    model_data <- observed[match(seq_len(n_cells), cells), within_facets]
    rownames(model_data) <- NULL
  } else {
    model_data <- observed[within_facets]
  }
  score_terms <- character(length(variables))
  for (k in variables) {
    in_variable <- observed[[variable]] == variable_levels[[k]]
    score_terms[[k]] <- responses[[k]]
    if (residual_linked) {
      scores <- rep(NA_real_, n_cells)
      scores[cells[in_variable]] <- observed$score[in_variable]
      model_data[[responses[[k]]]] <- scores
      if (anyNA(scores)) {
        score_terms[[k]] <- paste(responses[[k]], "| mi()")
      }
    } else {
      indicator <- paste0("in_", responses[[k]])
      model_data[[responses[[k]]]] <- observed$score
      model_data[[indicator]] <- in_variable
      score_terms[[k]] <- paste0(responses[[k]], " | subset(", indicator, ")")
    }
  }

  # A linked effect has the same grouping factor for every variable, and its
  # terms share an identifier, which correlates them. Another effect has a
  # factor for each variable, with the cells of that variable. The scores of
  # the other variables, which subset() leaves out, are given one of those
  # cells, so that they add no level.
  effect_terms <- vapply(
    random_effects,
    function(effect) paste(.parse_effect(effect), collapse = ":"),
    character(1)
  )
  groups <- matrix(
    effect_terms, length(random_effects), length(variables),
    dimnames = list(random_effects, responses)
  )
  random_terms <- groups
  for (effect in random_effects) {
    if (effect %in% linked_effects) {
      identifier <- paste0("e", match(effect, random_effects))
      random_terms[effect, ] <- paste0("(1 | ", identifier, " | ", groups[effect, ], ")")
      next
    }
    facets <- .parse_effect(effect)
    effect_cells <- .cell_index(observed[c(facets, variable)])
    for (k in variables) {
      in_variable <- observed[[variable]] == variable_levels[[k]]
      variable_cells <- effect_cells
      variable_cells[!in_variable] <- effect_cells[in_variable][[1]]
      group <- paste(c(facets, responses[[k]]), collapse = ".")
      model_data[[group]] <- factor(variable_cells)
      groups[effect, k] <- group
      random_terms[effect, k] <- paste0("(1 | ", group, ")")
    }
  }

  linked_terms <- effect_terms[random_effects %in% linked_effects]
  model_data <- .distinct_brms_levels(model_data, linked_terms)

  formulas <- lapply(variables, function(k) {
    terms <- paste(random_terms[, k], collapse = " + ")
    return(brms::brmsformula(as.formula(paste(score_terms[[k]], "~ 1 +", terms))))
  })
  score_sd <- vapply(split(observed$score, observed[[variable]]), sd, numeric(1))
  return(list(
    data = model_data,
    formula = brms::mvbrmsformula(flist = formulas, rescor = residual_linked),
    responses = responses,
    groups = groups,
    effect_terms = effect_terms,
    residual_effect = residual_effect,
    residual_linked = residual_linked,
    score_sd = unname(score_sd)
  ))
}

# The priors of a multivariate study: for each variable a flat prior for the
# mean and the univariate prior for each standard deviation, and a uniform
# prior for each correlation matrix. A user prior for a standard deviation or
# a mean that names no variable is given to every variable. The group of a
# prior may be an effect with its facets in any order, such as "i:h" or "h:i",
# also when the effect is nested within v.
.multivariate_brms_prior <- function(user_prior, model) {
  result <- brms::set_prior("lkj(1)", class = "cor")
  if (model$residual_linked) {
    result <- c(result, brms::set_prior("lkj(1)", class = "rescor"))
  }
  for (k in seq_along(model$responses)) {
    response <- model$responses[[k]]
    distribution <- .sd_prior(model$score_sd[[k]])
    result <- c(
      result,
      brms::set_prior("", class = "Intercept", resp = response),
      brms::set_prior(distribution, class = "sd", resp = response),
      brms::set_prior(distribution, class = "sigma", resp = response)
    )
  }
  if (is.null(user_prior)) {
    return(result)
  }

  # A prior that names its variable is used for that variable instead of one
  # for every variable, so the priors for every variable come last here.
  effect_facets <- lapply(names(model$effect_terms), .parse_effect)
  is_shared <- user_prior$class %in% c("sd", "sigma", "Intercept") & !nzchar(user_prior$resp)
  expanded_priors <- list()
  parameters <- character(0)
  for (row in order(is_shared)) {
    prior <- user_prior[row, ]
    effect <- match(list(.parse_effect(prior$group)), effect_facets)
    responses <- prior$resp
    if (is_shared[[row]]) {
      responses <- model$responses
    }
    for (response in responses) {
      prior$resp <- response
      k <- match(response, model$responses)
      if (!is.na(effect) && is.na(k)) {
        prior$group <- model$effect_terms[[effect]]
      } else if (!is.na(effect)) {
        prior$group <- model$groups[effect, k]
      }
      parameter <- paste(prior$class, prior$group, prior$coef, response)
      if (is_shared[[row]] && parameter %in% parameters) {
        next
      }
      parameters <- c(parameters, parameter)
      expanded_priors[[length(expanded_priors) + 1]] <- prior
    }
  }
  return(.add_user_prior(result, do.call(c, expanded_priors)))
}

# The priors of a fit, with the variable of each and the flat priors of the
# means. brms gives the prior of a correlation matrix as that of its Cholesky
# factor; it is shown here as the user would set it.
.multivariate_prior_table <- function(fit) {
  result <- as.data.frame(brms::prior_summary(fit))
  is_flat_mean <- result$class == "Intercept" & !nzchar(result$prior)
  result$prior[is_flat_mean] <- "(flat)"
  is_correlation <- result$class %in% c("L", "Lrescor")
  result$prior[is_correlation] <- sub(
    "lkj_corr_cholesky", "lkj", result$prior[is_correlation], fixed = TRUE
  )
  result$class[result$class == "L"] <- "cor"
  result$class[result$class == "Lrescor"] <- "rescor"
  result <- result[nzchar(result$prior), c("prior", "class", "coef", "group", "resp")]
  rownames(result) <- NULL
  return(result)
}

# Posterior draws of the standard deviations, correlations, and components, a
# column for each element of `index`. Each correlation has the name of its
# covariance.
.multivariate_component_draws <- function(fit, model, index) {
  keys <- rownames(index)
  is_variance <- index$j == index$k
  brms_names <- character(length(keys))
  for (row in seq_along(keys)) {
    effect <- index$effect[[row]]
    first <- model$responses[[index$j[[row]]]]
    second <- model$responses[[index$k[[row]]]]
    if (effect == model$residual_effect) {
      brms_names[[row]] <- ifelse(
        is_variance[[row]], paste0("sigma_", first), paste0("rescor__", first, "__", second)
      )
      next
    }
    group <- model$groups[effect, index$j[[row]]]
    brms_names[[row]] <- ifelse(
      is_variance[[row]],
      paste0("sd_", group, "__", first, "_Intercept"),
      paste0("cor_", group, "__", first, "_Intercept__", second, "_Intercept")
    )
  }
  parameters <- as.matrix(fit, variable = brms_names)[, brms_names, drop = FALSE]
  dimnames(parameters) <- list(NULL, keys)

  components <- parameters
  first_sd <- parameters[, .element_key(index$effect, index$j, index$j), drop = FALSE]
  second_sd <- parameters[, .element_key(index$effect, index$k, index$k), drop = FALSE]
  components[, is_variance] <- parameters[, is_variance]^2
  components[, !is_variance] <- (parameters * first_sd * second_sd)[, !is_variance]
  return(list(
    standard_deviations = parameters[, is_variance, drop = FALSE],
    correlations = parameters[, !is_variance, drop = FALSE],
    components = components
  ))
}

# The number of levels of the effect of each element of `index` with scores on
# its variable or on both of its variables.
.element_levels <- function(observed, variable, index, linked_effects) {
  variables <- as.integer(observed[[variable]])
  result <- integer(nrow(index))
  names(result) <- rownames(index)
  for (effect in unique(index$effect)) {
    facets <- .parse_effect(effect)
    if (!(effect %in% linked_effects)) {
      facets <- c(facets, variable)
    }
    cells <- .cell_index(observed[facets])
    has_scores <- matrix(FALSE, max(cells), max(variables))
    has_scores[cbind(cells, variables)] <- TRUE
    common_levels <- crossprod(has_scores)
    rows <- which(index$effect == effect)
    result[rows] <- common_levels[cbind(index$j[rows], index$k[rows])]
  }
  return(result)
}

# Weights of the draws under two other priors, for the sensitivity of the
# results to the default priors without a second fit: the density of the
# other prior over that of the default, for each draw. Both ratios are
# bounded.
# - lkj_2: LKJ(2) for every correlation matrix, whose density over that of
#   LKJ(1) is proportional to the product of the determinants.
# - half_normal: for every standard deviation, the residual included, a
#   half-normal prior with half the scale of the half Student-t prior.
# The column of a prior is NA when the user replaced a default it changes, or
# when the effective number of weighted draws is below 100.
.other_prior_weights <- function(draws, index, score_sd, user_prior) {
  user_classes <- user_prior$class
  n_draws <- nrow(draws$components)
  result <- matrix(
    NA_real_, n_draws, 2, dimnames = list(NULL, c("lkj_2", "half_normal"))
  )

  if (!any(user_classes %in% c("cor", "rescor"))) {
    n_variables <- length(score_sd)
    pairs <- index[index$j != index$k, ]
    log_weights <- numeric(n_draws)
    for (effect in unique(pairs$effect)) {
      rows <- which(pairs$effect == effect)
      correlation <- diag(n_variables)
      for (draw in seq_len(n_draws)) {
        values <- draws$correlations[draw, rows]
        correlation[cbind(pairs$j[rows], pairs$k[rows])] <- values
        correlation[cbind(pairs$k[rows], pairs$j[rows])] <- values
        log_weights[[draw]] <- log_weights[[draw]] + determinant(correlation)$modulus
      }
    }
    result[, "lkj_2"] <- log_weights
  }
  if (!any(user_classes %in% c("sd", "sigma"))) {
    variances <- index[index$j == index$k, ]
    scaled <- sweep(draws$standard_deviations, 2, score_sd[variances$j], "/")
    result[, "half_normal"] <- rowSums(
      dnorm(scaled, sd = 0.5, log = TRUE) - dt(scaled, df = 3, log = TRUE)
    )
  }

  for (prior in colnames(result)) {
    weights <- exp(result[, prior] - max(result[, prior]))
    weights <- weights / sum(weights)
    if (anyNA(weights) || 1 / sum(weights^2) < 100) {
      weights <- NA_real_
    }
    result[, prior] <- weights
  }
  return(result)
}

# The median of each column of a matrix of draws under the weights of another
# prior.
.weighted_medians <- function(draws, weights) {
  if (anyNA(weights)) {
    return(rep(NA_real_, ncol(draws)))
  }
  result <- apply(draws, 2, function(values) {
    increasing <- order(values)
    cumulative <- cumsum(weights[increasing])
    return(values[increasing][[which(cumulative >= 0.5)[[1]]]])
  })
  return(unname(result))
}

# .draw_table() with the medians under the two other priors.
.posterior_table <- function(draws, bayes_settings, without_sd = rep(FALSE, ncol(draws))) {
  result <- .draw_table(draws, bayes_settings$level, without_sd)
  prior_weights <- bayes_settings$prior_weights
  for (prior in colnames(prior_weights)) {
    result[[prior]] <- .weighted_medians(draws, prior_weights[, prior])
  }
  return(result)
}

# The correlations of the elements in `index`, a column for each covariance,
# from draws of the elements, a column for each.
.correlation_draws <- function(element_draws, index) {
  pairs <- index[index$j != index$k, ]
  covariances <- element_draws[, rownames(pairs), drop = FALSE]
  first <- element_draws[, .element_key(pairs$effect, pairs$j, pairs$j), drop = FALSE]
  second <- element_draws[, .element_key(pairs$effect, pairs$k, pairs$k), drop = FALSE]
  return(covariances / sqrt(first * second))
}

# The correlations of the elements in `index` from their estimates, NA when
# a variance is not above zero.
.correlation_estimates <- function(estimates, index) {
  is_variance <- index$j == index$k
  estimates[is_variance & !is.na(estimates) & estimates <= 0] <- NA_real_
  result <- .correlation_draws(matrix(estimates, 1, dimnames = list(NULL, rownames(index))), index)
  return(as.vector(result))
}

# A table of the elements in `index` or of their correlations: the effect and
# variables of each, its posterior summary, and its ANOVA estimate.
.posterior_element_table <- function(index, labels, variable_levels, posterior, anova_estimate) {
  result <- data.frame(
    effect = index$effect,
    effect_label = unname(labels[index$effect]),
    variable_1 = variable_levels[index$j],
    variable_2 = variable_levels[index$k],
    posterior[c("estimate", "standard_error", "lower", "upper")],
    anova_estimate = unname(anova_estimate),
    posterior[c("lkj_2", "half_normal")],
    row.names = NULL
  )
  return(result)
}

# The multivariate G study of method = "bayes": the fit, the posterior
# summaries, and the G study by ANOVA, whose estimates are shown beside the
# posterior medians. `anova_study` is that G study, or the message of the
# error that stopped it.
.fit_multivariate_bayes <- function(observed, variable, within_effects, linked_effects, index,
                                    effect_labels, anova_study, bayes_options) {
  variable_levels <- levels(observed[[variable]])
  model <- .multivariate_brms_model(observed, variable, within_effects, linked_effects)
  .check_score_sd(model$score_sd)
  prior <- .multivariate_brms_prior(bayes_options$prior, model)
  fit_result <- .sample_brms(
    model$formula, model$data, prior, bayes_options, "^sd_|^sigma_|^cor_|^rescor_"
  )
  draws <- .multivariate_component_draws(fit_result$fit, model, index)

  # An effect with fewer than 3 levels of one variable has no posterior SD for
  # the elements of that variable.
  n_levels <- .element_levels(observed, variable, index, linked_effects)
  has_two_levels <- n_levels[.element_key(index$effect, index$j, index$j)] <= 2 |
    n_levels[.element_key(index$effect, index$k, index$k)] <= 2
  names(has_two_levels) <- rownames(index)
  fewest_levels <- vapply(
    within_effects, function(effect) min(n_levels[index$effect == effect]), numeric(1)
  )
  bayes_settings <- list(
    prior = .multivariate_prior_table(fit_result$fit),
    level = bayes_options$level,
    few_levels = .few_levels(fewest_levels, effect_labels),
    has_two_levels = has_two_levels,
    prior_weights = .other_prior_weights(draws, index, model$score_sd, bayes_options$prior),
    responses = model$responses
  )

  anova_estimates <- rep(NA_real_, nrow(index))
  anova_message <- NULL
  if (is.character(anova_study)) {
    anova_message <- anova_study
    anova_study <- NULL
  } else {
    is_variance <- index$j == index$k
    anova_estimates <- anova_study$estimates
    anova_estimates[is_variance] <- pmax(anova_estimates[is_variance], 0)
  }
  variance_components <- .posterior_element_table(
    index, effect_labels, variable_levels,
    .posterior_table(draws$components, bayes_settings, has_two_levels), anova_estimates
  )
  correlations <- .posterior_element_table(
    index[index$j != index$k, ], effect_labels, variable_levels,
    .posterior_table(draws$correlations, bayes_settings),
    .correlation_estimates(anova_estimates, index)
  )
  return(list(
    estimates = .draw_medians(draws$components),
    vcov = .draw_vcov(draws$components, has_two_levels),
    variance_components = variance_components,
    correlations = correlations,
    draws = draws$components,
    bayes_settings = bayes_settings,
    anova_study = anova_study,
    anova_message = anova_message,
    fit = fit_result$fit,
    fit_diagnostics = fit_result$diagnostics,
    formula = model$formula
  ))
}

# The results of a multivariate D study from posterior draws. `d_study` is the
# D study of the posterior medians, whose estimates are replaced by the
# medians of the quantities computed for each draw. `maps` holds the
# coefficients of each quantity in the G-study components, and `anova` the
# D study of the ANOVA estimates, or NULL.
.multivariate_d_study_draws <- function(d_study, g_study_result, maps, anova) {
  draws <- g_study_result$variance_component_draws
  bayes_settings <- g_study_result$bayes_settings
  has_two_levels <- bayes_settings$has_two_levels
  variable_levels <- d_study$variable_levels
  n_variables <- length(variable_levels)
  object_of_measurement <- d_study$object_of_measurement
  index <- maps$index
  d_effects <- names(d_study$effect_labels)
  summarize <- function(quantity_draws, weights) {
    without_sd <- .uses_two_levels(weights, has_two_levels)
    return(.posterior_table(quantity_draws, bayes_settings, without_sd))
  }

  # The mean-score components of each effect.
  element_draws <- draws %*% t(maps$element_weights)
  elements <- summarize(element_draws, maps$element_weights)
  element_correlations <- .draw_medians(.correlation_draws(element_draws, index))
  pairs <- index[index$j != index$k, ]
  d_study$d_mean_correlation_matrices <- list()
  for (effect in d_effects) {
    d_study$d_mean_matrices[[effect]] <- .element_matrix(
      effect, index, elements$estimate, variable_levels
    )
    d_study$d_mean_se_matrices[[effect]] <- .element_matrix(
      effect, index, elements$standard_error, variable_levels
    )
    d_study$d_mean_correlation_matrices[[effect]] <- .element_matrix(
      effect, pairs, element_correlations, variable_levels
    )
  }

  # The matrices of universe scores and errors, and their correlations.
  pair_index <- .element_index("pair", "pair", n_variables)
  quantity_draws <- list()
  covariance_tables <- list()
  correlation_tables <- list()
  for (quantity in names(maps$quantity_weights)) {
    weights <- maps$quantity_weights[[quantity]]
    quantity_index <- pair_index
    quantity_index$effect <- quantity
    rownames(quantity_index) <- .element_key(quantity, pair_index$j, pair_index$k)
    values <- draws %*% t(weights)
    colnames(values) <- rownames(quantity_index)
    quantity_draws[[quantity]] <- values
    posterior <- summarize(values, weights)
    d_study[[quantity]] <- .element_matrix(
      quantity, quantity_index, posterior$estimate, variable_levels
    )
    d_study[[paste0(quantity, "_se")]] <- .element_matrix(
      quantity, quantity_index, posterior$standard_error, variable_levels
    )
    anova_values <- rep(NA_real_, nrow(quantity_index))
    if (!is.null(anova)) {
      anova_values <- anova[[quantity]][cbind(quantity_index$j, quantity_index$k)]
    }
    labels <- quantity
    names(labels) <- quantity
    covariance_tables[[quantity]] <- .posterior_element_table(
      quantity_index, labels, variable_levels, posterior, anova_values
    )
    correlation_tables[[quantity]] <- .posterior_element_table(
      quantity_index[quantity_index$j != quantity_index$k, ], labels, variable_levels,
      .posterior_table(.correlation_draws(values, quantity_index), bayes_settings),
      .correlation_estimates(anova_values, quantity_index)
    )
  }
  as_quantity_table <- function(tables) {
    table <- do.call(rbind, unname(tables))
    names(table)[names(table) == "effect"] <- "quantity"
    table$effect_label <- NULL
    return(table)
  }
  d_study$covariance_results <- as_quantity_table(covariance_tables)
  d_study$correlation_results <- as_quantity_table(correlation_tables)

  # tau, delta, Delta, G, and Phi of each variable and of the composite.
  coefficient_table <- function(d_mean_draws, weights, component_weights, anova_results) {
    coefficient_draws <- .g_coefficient_draws(d_mean_draws, weights)
    without_sd <- .coefficients_without_sd(
      weights, .uses_two_levels(component_weights, has_two_levels)
    )
    posterior <- .posterior_table(coefficient_draws, bayes_settings, without_sd)
    anova_estimate <- rep(NA_real_, ncol(coefficient_draws))
    if (!is.null(anova_results)) {
      anova_estimate <- anova_results$estimate
    }
    table <- data.frame(
      quantity = colnames(coefficient_draws),
      posterior[c("estimate", "standard_error", "lower", "upper")],
      anova_estimate = anova_estimate,
      posterior[c("lkj_2", "half_normal")]
    )
    return(list(table = table, draws = coefficient_draws))
  }
  variable_tables <- list()
  d_study$variable_coefficient_draws <- list()
  for (j in seq_len(n_variables)) {
    level <- variable_levels[[j]]
    variance_keys <- .element_key(d_effects, j, j)
    d_mean_draws <- element_draws[, variance_keys, drop = FALSE]
    colnames(d_mean_draws) <- d_effects
    delta_share <- maps$delta_share[variance_keys]
    names(delta_share) <- d_effects
    weights <- .g_coefficient_weights(
      d_mean_draws[1, , drop = FALSE], object_of_measurement, delta_share
    )$weights
    anova_results <- anova$variable_results[anova$variable_results$variable == level, ]
    coefficients <- coefficient_table(
      d_mean_draws, weights, maps$element_weights[variance_keys, , drop = FALSE], anova_results
    )
    variable_tables[[j]] <- data.frame(variable = level, coefficients$table)
    d_study$variable_coefficient_draws[[level]] <- coefficients$draws
  }
  d_study$variable_results <- do.call(rbind, variable_tables)

  composite_draws <- .bounded_composites(
    draws %*% t(maps$composite_weights), maps$nested_effects
  )
  weights <- .g_coefficient_weights(
    composite_draws[1, , drop = FALSE], object_of_measurement,
    maps$composite_delta_weight, maps$composite_Delta_weight
  )$weights
  composite <- coefficient_table(
    composite_draws, weights, maps$composite_weights, anova$composite_results
  )
  d_study$composite_results <- composite$table
  d_study$coefficient_draws <- composite$draws
  composite_components <- summarize(
    composite_draws[, d_effects, drop = FALSE], maps$composite_weights[d_effects, , drop = FALSE]
  )
  d_study$composite_components <- data.frame(
    d_study$composite_components[c("effect", "effect_label")],
    composite_components[c("estimate", "standard_error", "lower", "upper")]
  )
  composite_medians <- .draw_medians(composite_draws)
  names(composite_medians) <- colnames(composite_draws)
  error_effects <- d_study$error_sources$effect
  d_study$error_sources$delta <- unname(composite_medians[maps$error_rows$delta])
  d_study$error_sources$Delta <- unname(composite_medians[error_effects])

  # The sizes of equal error of the composite of each draw.
  equal_error <- d_study$equal_error_results
  if (!is.null(equal_error)) {
    size_draws <- matrix(NA_real_, nrow(draws), nrow(equal_error))
    without_sd <- logical(nrow(equal_error))
    for (row in seq_len(nrow(equal_error))) {
      facet_maps <- maps$equal_error[[equal_error$facet[[row]]]]
      rows <- maps$error_rows[[equal_error$quantity[[row]]]]
      decreasing_rows <- rows[facet_maps$contains]
      rest_rows <- rows[!facet_maps$contains]
      composite_one <- .bounded_composites(
        draws %*% t(facet_maps$weights_one), maps$nested_effects
      )
      size_draws[, row] <- rowSums(composite_one[, decreasing_rows, drop = FALSE]) /
        rowSums(composite_draws[, rest_rows, drop = FALSE])
      used_weights <- rbind(
        facet_maps$weights_one[decreasing_rows, , drop = FALSE],
        maps$composite_weights[rest_rows, , drop = FALSE]
      )
      without_sd[row] <- any(.uses_two_levels(used_weights, has_two_levels))
    }
    d_study$equal_error_results <- data.frame(
      equal_error[c("facet", "quantity")],
      .draw_table(size_draws, bayes_settings$level, without_sd)
    )
  }

  # The share of each variable in w'Sigma w of each draw.
  for (quantity in names(quantity_draws)) {
    parts <- matrix(0, nrow(draws), n_variables)
    for (j in seq_len(n_variables)) {
      for (k in seq_len(n_variables)) {
        element <- quantity_draws[[quantity]][, .element_key(quantity, min(j, k), max(j, k))]
        parts[, j] <- parts[, j] + d_study$weights[[j]] * d_study$weights[[k]] * element
      }
    }
    shares <- parts / rowSums(parts)
    intervals <- .draw_intervals(shares, bayes_settings$level)
    d_study$effective_weights[[quantity]] <- .draw_medians(shares)
    d_study$effective_weights[[paste0("lower_", quantity)]] <- intervals$lower
    d_study$effective_weights[[paste0("upper_", quantity)]] <- intervals$upper
  }
  d_study$level <- bayes_settings$level
  d_study$anova_message <- g_study_result$anova_message
  return(d_study)
}

# The printed matrices of an effect or of a quantity: variances on the
# diagonal, covariances below it, and correlations above it, from tables of
# the covariances and the correlations. Three matrices give the posterior
# medians, the credible intervals, and the ANOVA estimates.
.print_posterior_matrices <- function(covariances, correlations, variable_levels, level, digits) {
  n_variables <- length(variable_levels)
  as_matrix <- function(shown) {
    result <- matrix(
      "", n_variables, n_variables, dimnames = list(variable_levels, variable_levels)
    )
    is_covariance <- seq_along(shown) <= nrow(covariances)
    result[cbind(covariances$variable_2, covariances$variable_1)] <- shown[is_covariance]
    result[cbind(correlations$variable_1, correlations$variable_2)] <- shown[!is_covariance]
    return(noquote(result, right = TRUE))
  }
  shown_values <- function(values, digits) {
    result <- format(values, digits = digits)
    result[is.na(values)] <- ""
    return(result)
  }
  rows <- rbind(
    covariances[c("estimate", "lower", "upper", "anova_estimate")],
    correlations[c("estimate", "lower", "upper", "anova_estimate")]
  )
  cat("Posterior medians:\n")
  print(as_matrix(shown_values(rows$estimate, digits)))
  bounds <- format(c(rows$lower, rows$upper), digits = max(digits - 2, 2))
  first <- seq_len(nrow(rows))
  intervals <- paste0("[", trimws(bounds[first]), ", ", trimws(bounds[-first]), "]")
  cat(100 * level, "% credible intervals:\n", sep = "")
  print(as_matrix(intervals))
  if (!all(is.na(rows$anova_estimate))) {
    cat("ANOVA estimates:\n")
    print(as_matrix(shown_values(rows$anova_estimate, digits)))
  }
  return(invisible(NULL))
}

# The printed notes on the prior: the medians under the two other priors.
.print_other_priors <- function(table, columns, digits) {
  priors <- c("lkj_2", "half_normal")
  is_shown <- !vapply(table[priors], function(values) all(is.na(values)), logical(1))
  if (!any(is_shown)) {
    cat("\nMedians under other priors are not available: the default priors were\n")
    cat("replaced, or too few draws have weight under the other priors.\n")
    return(invisible(NULL))
  }
  cat("\nPosterior medians under other priors, from the same draws with new weights.\n")
  if (is_shown[["lkj_2"]]) {
    cat("lkj_2: LKJ(2) instead of LKJ(1) for every correlation matrix.\n")
  }
  if (is_shown[["half_normal"]]) {
    cat("half_normal: half-normal instead of half Student-t for every SD, with half\n")
    cat("the scale.\n")
  }
  print(table[c(columns, "estimate", priors[is_shown])], digits = digits, row.names = FALSE)
  return(invisible(NULL))
}

.print_anova_note <- function(anova_message) {
  if (is.null(anova_message)) {
    cat("\nA large difference between the posterior medians and the ANOVA estimates\n")
    cat("suggests that the results depend on the priors.\n")
  } else {
    cat("\nANOVA estimates are not available: ", anova_message, "\n", sep = "")
  }
  return(invisible(NULL))
}

# The printed G study after its design: the model, the priors, the matrices of
# each effect, and the notes.
.print_multivariate_bayes <- function(x, digits) {
  cat("\nModel formulas (brms):\n")
  for (k in seq_along(x$formula$forms)) {
    formula <- x$formula$forms[[k]]$formula
    cat(paste(deparse(formula, width.cutoff = 500), collapse = "\n"), "\n", sep = "")
  }
  cat(
    "The responses ", paste(x$bayes_settings$responses, collapse = ", "),
    " are the scores of variables ", paste(x$variable_levels, collapse = ", "), ".\n",
    sep = ""
  )
  residual_effect <- x$effects[[length(x$effects)]]
  if (residual_effect %in% x$linked_effects) {
    cat("Residual: the covariance matrix of ", residual_effect, "\n", sep = "")
  } else {
    cat("Residual: a variance for each level of ", x$variable_facet, "\n", sep = "")
  }
  cat("\nPriors, truncated at zero for sd and sigma:\n")
  print(x$bayes_settings$prior, row.names = FALSE)

  cat("\nFor each effect: variance components, with covariance components below\n")
  cat("the diagonal and disattenuated correlations above it.\n")
  for (effect in x$effects) {
    cat("\n", x$effect_labels[[effect]], "\n", sep = "")
    .print_posterior_matrices(
      x$variance_components[x$variance_components$effect == effect, ],
      x$correlations[x$correlations$effect == effect, ],
      x$variable_levels, x$bayes_settings$level, digits
    )
  }
  correlations <- x$correlations
  correlations$effect <- correlations$effect_label
  correlations$variables <- paste(correlations$variable_1, correlations$variable_2, sep = ", ")
  .print_other_priors(correlations, c("effect", "variables"), digits)
  .print_anova_note(x$anova_message)
  .print_few_levels(x$bayes_settings$few_levels)
  .print_brms_fit_diagnostics(x$fit_diagnostics, "standard deviations and correlations")
  return(invisible(NULL))
}

# The notes of a printed D study: G and Phi and the correlations of universe
# scores under the two other priors.
.print_multivariate_draw_notes <- function(x, digits) {
  is_tau <- x$correlation_results$quantity == "tau"
  correlations <- x$correlation_results[is_tau, ]
  correlations$variable <- paste(correlations$variable_1, correlations$variable_2, sep = ", ")
  correlations$quantity <- rep("correlation", nrow(correlations))
  composite <- data.frame(variable = "composite", x$composite_results)
  columns <- c("variable", "quantity", "estimate", "lkj_2", "half_normal")
  table <- rbind(composite[columns], x$variable_results[columns])
  table <- rbind(table[table$quantity %in% c("G", "Phi"), ], correlations[columns])
  .print_other_priors(table, c("variable", "quantity"), digits)
  .print_anova_note(x$anova_message)
  cat("Estimates are posterior medians of quantities computed for each draw, so the\n")
  cat("median of a sum is not the sum of the medians. Intervals are ", 100 * x$level, "%\n", sep = "")
  cat("equal-tailed credible intervals.\n")
  return(invisible(NULL))
}
