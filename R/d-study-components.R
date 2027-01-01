# Single-observation components in the universe of generalization (Brennan
# Eq. 5.4) as weights on the D-study components.
.single_obs_weights <- function(effects, universe_sizes, object_of_measurement) {
  result <- matrix(
    0,
    nrow = length(effects),
    ncol = length(effects),
    dimnames = list(effects, effects)
  )

  for (target in effects) {
    target_facets <- .parse_effect(target)
    target_has_object <- object_of_measurement %in% target_facets
    for (source in effects) {
      source_facets <- .parse_effect(source)
      if (!all(target_facets %in% source_facets)) {
        next
      }
      if (!target_has_object && object_of_measurement %in% source_facets) {
        next
      }
      added_facets <- setdiff(source_facets, target_facets)
      result[target, source] <- 1 / prod(universe_sizes[added_facets])
    }
  }

  return(result)
}

# Multiplier C_A / h_A from the single-observation to the mean-score component
# (Brennan Eqs. 5.2-5.4), zero with n' = Inf.
.d_mean_multiplier <- function(single_obs, universe_sizes, d_sizes, d_parents,
                               object_of_measurement) {
  component_names <- colnames(single_obs)
  result_multiplier <- numeric(length(component_names))
  names(result_multiplier) <- component_names

  for (component_name in component_names) {
    facets <- .parse_effect(component_name)
    primary_facets <- .primary_indices(facets, d_parents)
    multiplier <- 1

    for (facet in setdiff(primary_facets, object_of_measurement)) {
      if (is.finite(universe_sizes[[facet]])) {
        multiplier <- multiplier * (1 - d_sizes[[facet]] / universe_sizes[[facet]])
      }
    }
    for (facet in setdiff(facets, object_of_measurement)) {
      multiplier <- multiplier / d_sizes[[facet]]
    }
    result_multiplier[[component_name]] <- multiplier
  }

  return(result_multiplier)
}

# Multipliers for a D study with the G-study pattern of unbalanced data (Brennan
# 2001, Sec. 7.2). With `share` the part of an object's scores in each cell of
# an effect, the absolute-error multiplier is the mean over objects of the sum
# of squared shares. The relative-error multiplier takes the shares less their
# means over objects, with divisor n_o - 1 (Eqs. 7.21 and 7.45).
.pattern_multipliers <- function(observed_design, effect_names, object_of_measurement) {
  object_levels <- observed_design[[object_of_measurement]]
  n_objects <- nlevels(object_levels)
  object <- as.integer(object_levels)
  scores_per_object <- tabulate(object, nbins = n_objects)
  absolute <- numeric(length(effect_names))
  relative <- numeric(length(effect_names))
  names(absolute) <- effect_names
  names(relative) <- effect_names

  for (effect in effect_names) {
    facets <- .parse_effect(effect)
    object_cells <- .cell_index(observed_design[union(object_of_measurement, facets)])
    n_object_cells <- max(object_cells)
    counts <- tabulate(object_cells, nbins = n_object_cells)
    first_score <- match(seq_len(n_object_cells), object_cells)
    share <- counts / scores_per_object[object[first_score]]
    absolute[[effect]] <- sum(share^2) / n_objects

    if (object_of_measurement %in% facets) {
      relative[[effect]] <- absolute[[effect]]
      next
    }
    cells <- .cell_index(observed_design[facets])
    cell_of_share <- cells[first_score]
    objects_in_cell <- tabulate(cell_of_share, nbins = max(cells))
    first_in_cell <- match(cell_of_share, cell_of_share)
    if (all(objects_in_cell == n_objects) && all(counts == counts[first_in_cell])) {
      relative[[effect]] <- 0
      next
    }
    mean_share <- as.vector(rowsum(share, cell_of_share)) / n_objects
    deviation <- share - mean_share[cell_of_share]
    relative[[effect]] <- (sum(deviation^2) +
      sum((n_objects - objects_in_cell) * mean_share^2)) / (n_objects - 1)
  }

  return(list(absolute = absolute, relative = relative))
}

# The covariance matrix W V W' of linear combinations of estimates, with W in
# `weights` and V in `vcov`. A combination that uses an estimate with NA in V is
# NA.
.linear_combination_vcov <- function(weights, vcov) {
  not_estimated <- is.na(vcov)
  vcov[not_estimated] <- 0
  result <- weights %*% vcov %*% t(weights)
  uses_estimate <- weights != 0
  result[(uses_estimate %*% not_estimated %*% t(uses_estimate)) > 0] <- NA_real_
  return(result)
}

.d_mean_vcov <- function(single_obs, single_obs_vcov, multiplier) {
  component_names <- colnames(single_obs)
  weights <- diag(multiplier[component_names], nrow = length(component_names))
  dimnames(weights) <- list(component_names, component_names)
  return(.linear_combination_vcov(
    weights, single_obs_vcov[component_names, component_names, drop = FALSE]
  ))
}

# Standard errors from estimated sampling variances, NA for those below zero.
.standard_errors <- function(variances, labels = names(variances)) {
  negative <- !is.na(variances) & variances < 0
  if (any(negative)) {
    warning(
      "The estimated sampling variance of ", paste(labels[negative], collapse = ", "),
      " is below zero; its standard error is NA.",
      call. = FALSE
    )
  }
  result <- sqrt(ifelse(negative, NA_real_, variances))
  names(result) <- names(variances)
  return(result)
}

# A table of D-study components from their estimates, a one-row matrix, and
# their covariance matrix.
.component_table <- function(estimates, vcov, estimate_column, effect_labels,
                             source_effects) {
  effects <- colnames(estimates)
  standard_error <- .standard_errors(diag(vcov)[effects], effect_labels[effects])

  result <- data.frame(
    effect = effects,
    effect_label = unname(effect_labels[effects]),
    source_effects = unname(source_effects[effects]),
    row.names = NULL
  )
  result[[estimate_column]] <- as.numeric(estimates)
  result$standard_error <- unname(standard_error)
  return(result)
}

# The part of each mean-score component in relative and in absolute error.
# `weights` holds the share of each component in the rows `delta` and `Delta`.
.error_source_table <- function(d_mean, weights, object_of_measurement, effect_labels) {
  effects <- setdiff(colnames(d_mean), object_of_measurement)
  estimates <- d_mean[1, effects]
  result <- data.frame(
    effect = effects,
    effect_label = unname(effect_labels[effects]),
    delta = unname(weights["delta", effects] * estimates),
    Delta = unname(weights["Delta", effects] * estimates),
    row.names = NULL
  )
  return(result)
}

# tau, delta, Delta, G, and Phi from the mean-score components, with their
# derivatives in the components. `delta_weight` and `Delta_weight` give the
# share of each component in relative and in absolute error.
.g_coefficient_weights <- function(d_mean, object_of_measurement, delta_weight = NULL,
                                   Delta_weight = NULL) {
  component_names <- colnames(d_mean)
  d_mean_values <- as.numeric(d_mean)
  tau_weight <- as.numeric(component_names == object_of_measurement)
  if (is.null(Delta_weight)) {
    Delta_weight <- 1 - tau_weight
  }
  if (is.null(delta_weight)) {
    has_object <- .contains_facet(component_names, object_of_measurement)
    delta_weight <- as.numeric(has_object) - tau_weight
  } else {
    delta_weight <- unname(delta_weight[component_names])
  }

  tau <- sum(tau_weight * d_mean_values)
  delta <- sum(delta_weight * d_mean_values)
  Delta <- sum(Delta_weight * d_mean_values)
  G <- tau / (tau + delta)
  Phi <- tau / (tau + Delta)

  G_weight <- (delta / (tau + delta)^2) * tau_weight -
    (tau / (tau + delta)^2) * delta_weight
  Phi_weight <- (Delta / (tau + Delta)^2) * tau_weight -
    (tau / (tau + Delta)^2) * Delta_weight
  weights <- rbind(
    tau = tau_weight,
    delta = delta_weight,
    Delta = Delta_weight,
    G = G_weight,
    Phi = Phi_weight
  )
  colnames(weights) <- component_names

  return(list(
    estimate = c(tau = tau, delta = delta, Delta = Delta, G = G, Phi = Phi),
    weights = weights
  ))
}

# tau, delta, Delta, G, and Phi of each posterior draw, a row for each, with the
# `weights` of .g_coefficient_weights().
.g_coefficient_draws <- function(d_mean_draws, weights) {
  variances <- d_mean_draws %*% t(weights[c("tau", "delta", "Delta"), , drop = FALSE])
  tau <- variances[, "tau"]
  G <- tau / (tau + variances[, "delta"])
  Phi <- tau / (tau + variances[, "Delta"])
  return(cbind(variances, G = G, Phi = Phi))
}

# The table of tau, delta, Delta, G, and Phi with standard errors.
.g_coefficient <- function(coefficients, d_mean_vcov) {
  component_names <- colnames(coefficients$weights)
  vcov <- .linear_combination_vcov(
    coefficients$weights, d_mean_vcov[component_names, component_names, drop = FALSE]
  )
  standard_error <- .standard_errors(diag(vcov))

  return(data.frame(
    quantity = names(coefficients$estimate),
    estimate = unname(coefficients$estimate),
    standard_error = unname(standard_error),
    row.names = NULL
  ))
}

.precision_names <- c(
  "sigma(delta)", "sigma(Delta)", "S/N(delta)", "S/N(Delta)", "E/T(delta)", "E/T(Delta)"
)

# The error SDs, signal-noise ratios, and error-tolerance ratios (Brennan 2001,
# Sec. 2.5.1), a row for each element of `tau`.
.precision_quantities <- function(tau, delta, Delta) {
  result <- cbind(
    sqrt(delta), sqrt(Delta), tau / delta, tau / Delta, sqrt(delta / tau), sqrt(Delta / tau)
  )
  colnames(result) <- .precision_names
  return(result)
}

# The table of the error SDs and ratios, with standard errors by the delta
# method, NA where the derivative is infinite.
.precision_table <- function(coefficient_results) {
  estimate <- coefficient_results$estimate
  standard_error <- coefficient_results$standard_error
  names(estimate) <- coefficient_results$quantity
  names(standard_error) <- coefficient_results$quantity
  quantities <- .precision_quantities(
    estimate[["tau"]], estimate[["delta"]], estimate[["Delta"]]
  )[1, ]

  errors <- c("delta", "Delta")
  coefficients <- c("G", "Phi")
  derivative <- c(
    1 / (2 * sqrt(estimate[errors])),
    1 / (1 - estimate[coefficients])^2,
    1 / (2 * estimate[coefficients]^2 * quantities[5:6])
  )
  result_se <- derivative * standard_error[c(errors, coefficients, coefficients)]
  result_se[!is.finite(result_se)] <- NA_real_

  return(data.frame(
    quantity = .precision_names,
    estimate = unname(quantities),
    standard_error = unname(result_se),
    row.names = NULL
  ))
}

# Whether each error SD and ratio has no posterior SD, from that of tau, delta,
# and Delta.
.precision_without_sd <- function(without_sd) {
  tau <- without_sd[[1]]
  errors <- without_sd[2:3]
  return(c(errors, tau | errors, tau | errors))
}

# The weights of the G-study components in sigma^2(X-bar), the error variance of
# the grand mean of the G-study scores (Brennan 2001, Eqs. 2.37 and 4.19).
.grand_mean_error_weights <- function(g_study_result, universe_sizes,
                                      object_of_measurement) {
  effects <- names(g_study_result$variance_component)
  facet_columns <- g_study_result$facet_columns

  if (!g_study_result$balanced) {
    if (any(is.finite(universe_sizes))) {
      stop(
        "cut_score uses the error variance of the grand mean of the G study, ",
        "which for these unbalanced data requires every universe size to be Inf.",
        call. = FALSE
      )
    }
    n_scores <- nrow(g_study_result$observed_design)
    result <- vapply(
      effects,
      function(effect) {
        cells <- .cell_index(g_study_result$observed_design[.parse_effect(effect)])
        return(sum((tabulate(cells) / n_scores)^2))
      },
      numeric(1)
    )
    return(result)
  }

  sample_sizes <- g_study_result$sample_sizes
  exceeds_universe <- sample_sizes[names(universe_sizes)] > universe_sizes
  if (any(exceeds_universe)) {
    facet <- names(universe_sizes)[exceeds_universe][1]
    stop(
      "cut_score uses the grand mean of the G study, in which ",
      facet_columns[[facet]], " has n = ", sample_sizes[[facet]],
      " conditions, more than its universe size, N' = ", universe_sizes[[facet]], ".",
      call. = FALSE
    )
  }
  all_universe_sizes <- universe_sizes
  all_universe_sizes[[object_of_measurement]] <- Inf
  result <- vapply(effects, function(effect) {
    facets <- .parse_effect(effect)
    return(1 / prod(sample_sizes[facets]) - 1 / prod(all_universe_sizes[facets]))
  }, numeric(1))
  return(result)
}

# Phi(lambda) and E/T(lambda) for each cut score lambda (Brennan 2001,
# Eqs. 2.53-2.55), with delta-method standard errors in the components and the
# grand mean. `tau_weights`, `Delta_weights`, and `mean_weights` give tau,
# Delta, and sigma^2(X-bar) as linear functions of the G-study components.
.cut_score_table <- function(cut_score, grand_mean, variance_component,
                             variance_component_vcov, tau_weights, Delta_weights,
                             mean_weights) {
  tau <- sum(tau_weights * variance_component)
  Delta <- sum(Delta_weights * variance_component)
  mean_variance <- sum(mean_weights * variance_component)
  tolerance_weights <- tau_weights - mean_weights

  n_cut_scores <- length(cut_score)
  result <- data.frame(
    cut_score = cut_score,
    squared_difference = (grand_mean - cut_score)^2 - mean_variance,
    error_tolerance = rep(NA_real_, n_cut_scores),
    se_error_tolerance = rep(NA_real_, n_cut_scores),
    Phi_lambda = rep(NA_real_, n_cut_scores),
    se_Phi_lambda = rep(NA_real_, n_cut_scores)
  )
  tolerances <- tau + result$squared_difference
  if (any(tolerances < 0)) {
    warning(
      "The estimated squared tolerance is negative at cut score(s) ",
      paste(cut_score[tolerances < 0], collapse = ", "),
      ". Phi(lambda) and E/T(lambda) are NA there.", call. = FALSE
    )
  }
  for (k in which(tolerances >= 0)) {
    tolerance <- tolerances[k]
    total <- tolerance + Delta
    if (total == 0) {
      next
    }
    result$Phi_lambda[k] <- tolerance / total
    if (tolerance > 0) {
      result$error_tolerance[k] <- sqrt(Delta / tolerance)
    }
    gradient <- (Delta * tolerance_weights - tolerance * Delta_weights) / total^2
    mean_derivative <- 2 * (grand_mean - cut_score[k]) * Delta / total^2
    component_variance <- .linear_combination_vcov(rbind(gradient), variance_component_vcov)
    variance <- component_variance[1, 1] + mean_derivative^2 * mean_variance
    result$se_Phi_lambda[k] <- .standard_errors(
      variance, paste0("Phi(lambda) at lambda = ", cut_score[k])
    )
    # E/T is the same function of Phi(lambda) as of Phi in .precision_table().
    if (tolerance > 0 && Delta > 0) {
      result$se_error_tolerance[k] <- result$se_Phi_lambda[k] /
        (2 * result$Phi_lambda[k]^2 * result$error_tolerance[k])
    }
  }
  return(result)
}

# The n' of a facet at which the error variance that decreases with it equals
# the rest: decreasing / rest, both at n' = 1, for delta and for Delta.
# `decreasing_weights` and `rest_weights` hold their coefficients in the
# estimates, a row for each, and `combination_vcov` gives the covariance matrix
# of linear combinations of the estimates.
.equal_error_rows <- function(facet, decreasing, rest, decreasing_weights, rest_weights,
                              combination_vcov) {
  errors <- c("delta", "Delta")
  has_rest <- rowSums(rest_weights[errors, , drop = FALSE] != 0) > 0
  errors <- errors[has_rest]
  if (length(errors) == 0L) {
    return(NULL)
  }
  decreasing <- decreasing[errors]
  rest <- rest[errors]
  estimate <- rep(NA_real_, length(errors))
  defined <- rest > 0 | decreasing > 0
  estimate[defined] <- decreasing[defined] / rest[defined]

  # The delta method for the ratio.
  standard_error <- rep(NA_real_, length(errors))
  positive <- rest > 0
  if (any(positive)) {
    gradient <- decreasing_weights[errors[positive], , drop = FALSE] / rest[positive] -
      rest_weights[errors[positive], , drop = FALSE] * (decreasing / rest^2)[positive]
    variances <- diag(combination_vcov(gradient))
    standard_error[positive] <- .standard_errors(
      variances, paste0("the size of ", facet, " of equal ", errors[positive], " parts")
    )
  }
  return(data.frame(
    facet = facet, quantity = errors, estimate = unname(estimate),
    standard_error = standard_error, row.names = NULL
  ))
}

# Whether each effect has `facet` among its facets, nesting facets included.
.contains_facet <- function(effects, facet) {
  result <- vapply(
    effects, function(effect) facet %in% .parse_effect(effect), logical(1)
  )
  return(result)
}
