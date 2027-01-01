# Multivariate D study (Brennan 2001, Ch. 10). Each element of the matrices
# of universe-score, relative-error, and absolute-error components is a
# G-study component times its univariate D-study multiplier: a variance uses
# the sizes of its variable in the design of that variable, and a covariance
# the sizes of the linked facets in their design. A covariance component of
# an effect that is nested within v in the D study drops out.

# A row of a matrix as a vector named by the columns.
.matrix_row <- function(values, row) {
  result <- values[row, ]
  names(result) <- colnames(values)
  return(result)
}

# Sizes of a D study of variables as a matrix with a row for each variable.
# Each facet has one number or, when it is nested within v in the D study, a
# number for each variable, named by the levels of v.
.variable_sizes <- function(sizes, argument_name, facet_names, independent_facets,
                            variable_levels, variable_facet) {
  sizes <- as.list(sizes)
  if (is.null(names(sizes)) || length(sizes) != length(facet_names) ||
      !setequal(names(sizes), facet_names)) {
    stop(
      argument_name, " must be a named numeric vector (or list) containing ",
      "exactly: ", paste(facet_names, collapse = ", "), ".",
      .case_note(names(sizes), facet_names),
      call. = FALSE
    )
  }

  result <- matrix(
    NA_real_, length(variable_levels), length(facet_names),
    dimnames = list(variable_levels, facet_names)
  )
  for (facet in facet_names) {
    value <- sizes[[facet]]
    if (length(value) == 1) {
      result[, facet] <- value
      next
    }
    by_variable <- facet %in% independent_facets && is.numeric(value) &&
      length(value) == length(variable_levels) &&
      setequal(names(value), variable_levels)
    if (!by_variable) {
      stop(
        argument_name, " gives ", facet, " one number, or, when ", facet,
        " is nested within ", variable_facet, " in the D study, one number for ",
        "each variable, named ", paste(variable_levels, collapse = ", "), ".",
        call. = FALSE
      )
    }
    result[, facet] <- value[variable_levels]
  }
  for (level in variable_levels) {
    .check_size_vector(.matrix_row(result, level), argument_name, facet_names)
  }
  return(result)
}

# The weights of the variables in the composite. By default they are
# proportional to `n_conditions`, the number of conditions of each variable
# in the D study (Brennan 2001, Sec. 9.1).
.composite_weights <- function(weights, n_conditions, variable_levels) {
  if (is.null(weights)) {
    result <- n_conditions / sum(n_conditions)
    names(result) <- variable_levels
    return(result)
  }

  named <- !is.null(names(weights))
  if (!is.numeric(weights) || length(weights) != length(variable_levels) ||
      any(!is.finite(weights)) || all(weights == 0) ||
      (named && !setequal(names(weights), variable_levels))) {
    stop(
      "weights must hold one finite number for each variable (",
      paste(variable_levels, collapse = ", "), "), in that order or named by ",
      "variable, and not all zero.",
      call. = FALSE
    )
  }
  if (named) {
    return(weights[variable_levels])
  }
  names(weights) <- variable_levels
  return(weights)
}

# The mean-score components of a D-study design as linear combinations of
# the components of the G-study effects: recoding to the D-study design, the
# single-observation components of the universe of generalization, and the
# multiplier of each mean-score component.
.d_mean_map <- function(g_effects, d_parents, universe_sizes, d_sizes,
                        object_of_measurement) {
  sources <- .target_component_sources(g_effects, d_parents, character(0))
  d_effects <- names(sources)
  recoding <- matrix(
    0, length(d_effects), length(g_effects), dimnames = list(d_effects, g_effects)
  )
  for (effect in d_effects) {
    recoding[effect, sources[[effect]]] <- 1
  }

  single_obs_weights <- .single_obs_weights(d_effects, universe_sizes, object_of_measurement)
  multiplier <- .d_mean_multiplier(
    matrix(0, 1, length(d_effects), dimnames = list(NULL, d_effects)),
    universe_sizes, d_sizes, d_parents, object_of_measurement
  )
  result <- multiplier[d_effects] * (single_obs_weights %*% recoding)
  return(list(map = result, sources = sources))
}

# Estimated covariance matrix of linear combinations of the G-study
# estimates, with the coefficients of one combination in each row of
# `weights`. For balanced data with method = "anova" the combinations are
# written in the mean squares and mean products. Otherwise they use the
# covariance matrix of the estimates, and a combination that uses an NA entry
# is NA.
.combination_vcov <- function(g_study_result, weights) {
  if (!is.null(g_study_result$statistics)) {
    result <- .mean_product_covariance(
      weights %*% g_study_result$statistic_weights, g_study_result$statistics
    )
    return(result)
  }
  return(.linear_combination_vcov(weights, g_study_result$estimate_vcov))
}

# The table of tau, delta, Delta, G, and Phi from mean-score components, a
# one-row matrix. Row r of `component_weights` holds the coefficients of
# component r in the G-study estimates.
.multivariate_coefficients <- function(d_mean, object_of_measurement, component_weights,
                                       g_study_result, label, delta_weight,
                                       Delta_weight = NULL) {
  coefficients <- .g_coefficient_weights(
    d_mean, object_of_measurement, delta_weight, Delta_weight
  )
  vcov <- .combination_vcov(g_study_result, coefficients$weights %*% component_weights)
  quantity <- names(coefficients$estimate)
  result <- data.frame(
    quantity = quantity,
    estimate = unname(coefficients$estimate),
    standard_error = unname(.standard_errors(diag(vcov), paste(quantity, label))),
    row.names = NULL
  )
  return(result)
}

# The D-study design of a G study with variables: the facets of each
# variable, those nested within v in the D study, and those linked.
.multivariate_d_design <- function(g_study_result, object_of_measurement, d_design) {
  variable <- g_study_result$variable_facet
  design <- .resolve_d_study_design(g_study_result, object_of_measurement, d_design)
  if (object_of_measurement == variable) {
    stop(
      "The levels of ", g_study_result$facet_columns[[variable]], " are the ",
      "variables, so it cannot be the object of measurement.",
      call. = FALSE
    )
  }
  if (length(design$d_parents[[variable]]) > 0) {
    stop(
      "The variables are the same for every level of the other facets, so ",
      variable, " is a nonnested facet of the D-study design.",
      call. = FALSE
    )
  }

  within_facets <- setdiff(names(design$d_parents), variable)
  is_independent <- vapply(
    design$d_parents[within_facets],
    function(facet_parents) variable %in% facet_parents,
    logical(1)
  )
  result <- list(
    design = design,
    within_facets = within_facets,
    independent_facets = within_facets[is_independent],
    linked_facets = within_facets[!is_independent],
    facet_names = setdiff(within_facets, object_of_measurement)
  )
  return(result)
}

# Multipliers of the covariance components of two variables in a D study
# that repeats the G-study pattern of unbalanced data, over the levels of
# the object of measurement o with scores on both variables. With a_oc(v)
# the share of the scores of o on variable v that are in the alpha cell c,
# the mean score of o on v has the error sum_c a_oc(v) nu_c(v), so the
# absolute-error multiplier of sigma_vv'(alpha) is the mean over o of
# sum_c a_oc(v) a_oc(v'): in p x (i:h), 1 over Brennan's (2001) Eq. 11.47.
# The relative-error multiplier makes the covariance of relative errors the
# expected covariance of the mean scores less sigma_vv'(o):
# sum_o sum_c (a_oc(v) - abar_c(v)) (a_oc(v') - abar_c(v')) / (n_o - 1) for
# an effect without o, and the absolute multiplier for an effect with o.
#
# `observed` holds the facet columns of the scores of every variable, and
# `rows_first` and `rows_second` the rows of the two variables.
.pattern_pair_multipliers <- function(observed, rows_first, rows_second, effect_names,
                                      object_of_measurement) {
  object <- as.integer(observed[[object_of_measurement]])
  n_levels <- nlevels(observed[[object_of_measurement]])
  in_both <- intersect(object[rows_first], object[rows_second])
  n_objects <- length(in_both)
  absolute <- numeric(length(effect_names))
  relative <- numeric(length(effect_names))
  names(absolute) <- effect_names
  names(relative) <- effect_names

  for (effect in effect_names) {
    facets <- .parse_effect(effect)
    cells <- .cell_index(observed[facets])
    shares <- list()
    for (rows in list(rows_first, rows_second)) {
      scores_per_object <- tabulate(object[rows], nbins = n_levels)
      table <- Matrix::sparseMatrix(
        i = object[rows], j = cells[rows], x = 1 / scores_per_object[object[rows]],
        dims = c(n_levels, max(cells))
      )
      shares[[length(shares) + 1]] <- table[in_both, , drop = FALSE]
    }
    products <- sum(shares[[1]] * shares[[2]])
    absolute[[effect]] <- products / n_objects
    relative[[effect]] <- absolute[[effect]]
    if (!(object_of_measurement %in% facets)) {
      # A variable with the same shares for every object has centered shares
      # of zero, so the multiplier is zero. Setting it exactly keeps the
      # component, whose sampling variance may be NA, out of the standard
      # error of relative error.
      constant_pattern <- vapply(shares, function(share) {
        first_row <- share[rep(1L, n_objects), , drop = FALSE]
        return(Matrix::nnzero(share - first_row) == 0)
      }, logical(1))
      if (any(constant_pattern)) {
        relative[[effect]] <- 0
        next
      }
      mean_products <- sum(Matrix::colMeans(shares[[1]]) * Matrix::colMeans(shares[[2]]))
      relative[[effect]] <- (products - n_objects * mean_products) / (n_objects - 1)
    }
  }
  return(list(absolute = absolute, relative = relative))
}

# The multipliers of every estimate in the D study that repeats the G-study
# pattern: those of the univariate study of each variable for its variance
# components, and those of each pair of variables for their covariance
# components. `n_conditions` is the number of distinct conditions of the
# facets nested within v for each variable, and 1 when there are none.
.pattern_element_multipliers <- function(g_study_result, object_of_measurement) {
  variable <- g_study_result$variable_facet
  variable_levels <- g_study_result$variable_levels
  observed <- g_study_result$observed_design
  within_facets <- colnames(g_study_result$sample_sizes)
  keys <- rownames(g_study_result$estimate_index)
  absolute <- numeric(length(keys))
  relative <- numeric(length(keys))
  names(absolute) <- keys
  names(relative) <- keys

  nested_columns <- character(0)
  for (facet in g_study_result$independent_facets) {
    nested_columns <- union(
      nested_columns, setdiff(c(facet, g_study_result$parents[[facet]]), variable)
    )
  }
  n_conditions <- rep(1, length(variable_levels))
  names(n_conditions) <- variable_levels

  rows_of <- list()
  for (k in seq_along(variable_levels)) {
    rows_of[[k]] <- which(observed[[variable]] == variable_levels[[k]])
    observed_k <- droplevels(observed[rows_of[[k]], within_facets, drop = FALSE])
    if (length(nested_columns) > 0) {
      n_conditions[[k]] <- max(.cell_index(observed_k[nested_columns]))
    }
    multipliers <- .pattern_multipliers(
      observed_k, g_study_result$effects, object_of_measurement
    )
    variance_keys <- .element_key(g_study_result$effects, k, k)
    absolute[variance_keys] <- multipliers$absolute
    relative[variance_keys] <- multipliers$relative
    for (j in seq_len(k - 1)) {
      multipliers <- .pattern_pair_multipliers(
        observed, rows_of[[j]], rows_of[[k]], g_study_result$linked_effects,
        object_of_measurement
      )
      covariance_keys <- .element_key(g_study_result$linked_effects, j, k)
      absolute[covariance_keys] <- multipliers$absolute
      relative[covariance_keys] <- multipliers$relative
    }
  }
  return(list(absolute = absolute, relative = relative, n_conditions = n_conditions))
}

# Composites of the variances and covariances of each effect and of their
# parts in relative error, a row for each set of estimates. A composite below
# zero is set to zero. An effect nested within v has variances only, so its
# part in relative error is at most its composite.
.bounded_composites <- function(composites, nested_effects) {
  result <- pmax(composites, 0)
  nested_relative <- paste(nested_effects, "(relative)", recycle0 = TRUE)
  result[, nested_relative] <- pmin(result[, nested_relative], result[, nested_effects])
  return(result)
}

# The D study of a G study with variables. Without d_sizes, a G study of
# unbalanced data gives the D study that repeats its pattern of scores.
.multivariate_d_study <- function(g_study_result, object_of_measurement, universe_sizes,
                                  d_sizes, d_design, weights, comparison = FALSE) {
  variable <- g_study_result$variable_facet
  variable_levels <- g_study_result$variable_levels
  n_variables <- length(variable_levels)
  facet_columns <- g_study_result$facet_columns

  roles <- .multivariate_d_design(g_study_result, object_of_measurement, d_design)
  design <- roles$design
  within_facets <- roles$within_facets
  independent_facets <- roles$independent_facets
  linked_facets <- roles$linked_facets
  facet_names <- roles$facet_names
  g_effects <- g_study_result$effects
  g_linked_effects <- g_study_result$linked_effects
  estimate_keys <- rownames(g_study_result$estimate_index)

  universe_values <- .variable_sizes(
    universe_sizes, "universe_sizes", facet_names, independent_facets,
    variable_levels, variable
  )
  pattern <- is.null(d_sizes) && !g_study_result$balanced

  if (pattern) {
    # The G-study pattern: each estimate has a multiplier for absolute error
    # and a share of it in relative error.
    .check_pattern_d_study(design, universe_values)
    d_values <- NULL
    multipliers <- .pattern_element_multipliers(g_study_result, object_of_measurement)
    weights <- .composite_weights(weights, multipliers$n_conditions, variable_levels)
    d_effects <- g_effects
    d_linked_effects <- g_linked_effects
    index <- g_study_result$estimate_index
    keys <- estimate_keys
    element_weights <- diag(multipliers$absolute[keys], nrow = length(keys))
    dimnames(element_weights) <- list(keys, keys)
    delta_share <- multipliers$relative[keys] / multipliers$absolute[keys]
    delta_share[index$effect == object_of_measurement] <- 0
    variance_sources <- d_effects
    covariance_sources <- ifelse(d_effects %in% d_linked_effects, d_effects, "")
  } else {
    if (is.null(d_sizes)) {
      d_values <- g_study_result$sample_sizes[, facet_names, drop = FALSE]
    } else {
      d_values <- .variable_sizes(
        d_sizes, "d_sizes", facet_names, independent_facets, variable_levels, variable
      )
    }

    # The sizes of each variable are checked as those of a univariate D
    # study. A warning about a linked facet is the same for every variable
    # and is given once.
    g_within_parents <- lapply(design$g_parents[within_facets], setdiff, variable)
    d_within_parents <- lapply(design$d_parents[within_facets], setdiff, variable)
    d_within_design <- list(
      object_of_measurement = object_of_measurement,
      g_parents = g_within_parents,
      d_parents = d_within_parents
    )
    fixed_warnings <- character(0)
    for (level in variable_levels) {
      universe_v <- .matrix_row(universe_values, level)
      d_v <- .check_d_study_sizes(
        universe_v, .matrix_row(d_values, level), facet_names, facet_columns
      )
      g_study_v <- list(
        fixed_facets = character(0),
        facet_columns = facet_columns,
        sample_sizes = .matrix_row(g_study_result$sample_sizes, level)
      )
      withCallingHandlers(
        .check_fixed_facets(
          .d_facet_status(universe_v, d_v), d_v, g_study_v, d_within_design
        ),
        warning = function(condition) {
          fixed_warnings <<- c(fixed_warnings, conditionMessage(condition))
          invokeRestart("muffleWarning")
        }
      )
    }
    for (fixed_warning in unique(fixed_warnings)) {
      warning(fixed_warning, call. = FALSE)
    }
    n_conditions <- rep(1, n_variables)
    for (facet in independent_facets) {
      n_conditions <- n_conditions * d_values[, facet]
    }
    if (is.null(weights) && any(is.infinite(n_conditions))) {
      stop(
        "Give weights: by default they are proportional to the number of ",
        "conditions of each variable, and a facet nested within ",
        facet_columns[[variable]], " has n' = Inf.",
        call. = FALSE
      )
    }
    weights <- .composite_weights(weights, n_conditions, variable_levels)

    # The mean-score matrices at the sizes in `sizes`, a row for each
    # variable. Variances: the D study of each variable. Covariances: the
    # D study of the linked facets, from the G-study effects whose facets stay
    # linked. Each element is a linear combination of the G-study estimates.
    linked_sizes <- setdiff(linked_facets, object_of_measurement)
    mean_score_maps <- function(sizes) {
      variance_maps <- lapply(variable_levels, function(level) {
        return(.d_mean_map(
          g_effects, d_within_parents, .matrix_row(universe_values, level),
          .matrix_row(sizes, level), object_of_measurement
        ))
      })
      covariance_map <- .d_mean_map(
        .effects_within(g_linked_effects, linked_facets), design$d_parents[linked_facets],
        .matrix_row(universe_values, 1)[linked_sizes], .matrix_row(sizes, 1)[linked_sizes],
        object_of_measurement
      )
      index <- .element_index(
        rownames(variance_maps[[1]]$map), rownames(covariance_map$map), n_variables
      )
      keys <- rownames(index)
      element_weights <- matrix(
        0, length(keys), length(estimate_keys), dimnames = list(keys, estimate_keys)
      )
      for (row in seq_along(keys)) {
        effect <- index$effect[[row]]
        j <- index$j[[row]]
        k <- index$k[[row]]
        if (j == k) {
          sources <- .element_key(g_effects, j, j)
          element_weights[row, sources] <- variance_maps[[j]]$map[effect, g_effects]
        } else {
          map_sources <- colnames(covariance_map$map)
          sources <- .element_key(map_sources, j, k)
          element_weights[row, sources] <- covariance_map$map[effect, map_sources]
        }
      }
      return(list(
        variance_maps = variance_maps, covariance_map = covariance_map, index = index,
        element_weights = element_weights
      ))
    }
    maps_d <- mean_score_maps(d_values)
    variance_maps <- maps_d$variance_maps
    covariance_map <- maps_d$covariance_map
    d_effects <- rownames(variance_maps[[1]]$map)
    d_linked_effects <- rownames(covariance_map$map)
    index <- maps_d$index
    keys <- rownames(index)
    element_weights <- maps_d$element_weights

    # Relative error: the effects that contain the object of measurement,
    # other than its own.
    has_object <- vapply(
      d_effects,
      function(effect) object_of_measurement %in% .parse_effect(effect),
      logical(1)
    )
    delta_share <- as.numeric(
      has_object[index$effect] & index$effect != object_of_measurement
    )
    names(delta_share) <- keys
    variance_sources <- vapply(
      variance_maps[[1]]$sources[d_effects], paste, character(1), collapse = " + "
    )
    covariance_sources <- vapply(
      d_effects,
      function(effect) paste(covariance_map$sources[[effect]], collapse = " + "),
      character(1)
    )
  }
  effect_labels <- vapply(d_effects, .effect_label, character(1), facet_columns = facet_columns)

  # Variances below zero are set to zero in the G study; the covariances and
  # the standard errors are those of the estimates as computed.
  estimates <- g_study_result$estimates
  is_variance <- g_study_result$estimate_index$j == g_study_result$estimate_index$k
  reported_estimates <- estimates
  reported_estimates[is_variance] <- pmax(estimates[is_variance], 0)
  elements <- as.vector(element_weights %*% reported_estimates)
  names(elements) <- keys
  element_vcov <- .combination_vcov(g_study_result, element_weights)
  element_se <- .standard_errors(
    diag(element_vcov), .element_labels(effect_labels[index$effect], index, variable_levels)
  )
  d_mean_matrices <- list()
  d_mean_se_matrices <- list()
  for (effect in d_effects) {
    d_mean_matrices[[effect]] <- .element_matrix(effect, index, elements, variable_levels)
    d_mean_se_matrices[[effect]] <- .element_matrix(effect, index, element_se, variable_levels)
  }

  # Universe score: the object of measurement. Absolute error: every other
  # effect. Relative error: the share of each of those effects in it.
  is_object <- index$effect == object_of_measurement
  quantity_shares <- list(
    tau = as.numeric(is_object),
    delta = delta_share,
    Delta = as.numeric(!is_object)
  )
  pair_index <- .element_index("pair", "pair", n_variables)
  quantity_matrices <- list()
  quantity_se_matrices <- list()
  quantity_weights <- list()
  for (quantity in names(quantity_shares)) {
    sum_weights <- matrix(
      0, nrow(pair_index), length(keys),
      dimnames = list(paste(quantity, pair_index$j, pair_index$k), keys)
    )
    for (row in seq_len(nrow(pair_index))) {
      in_pair <- index$j == pair_index$j[[row]] & index$k == pair_index$k[[row]]
      sum_weights[row, in_pair] <- quantity_shares[[quantity]][in_pair]
    }
    values <- as.vector(sum_weights %*% elements)
    quantity_weights[[quantity]] <- sum_weights %*% element_weights
    sum_vcov <- .combination_vcov(g_study_result, quantity_weights[[quantity]])
    sum_se <- .standard_errors(
      diag(sum_vcov), .element_labels(quantity, pair_index, variable_levels)
    )
    quantity_matrices[[quantity]] <- .element_matrix("pair", pair_index, values, variable_levels)
    quantity_se_matrices[[quantity]] <- .element_matrix(
      "pair", pair_index, sum_se, variable_levels
    )
  }

  # Each variable: the coefficients of its univariate D study.
  variable_results <- list()
  for (j in seq_len(n_variables)) {
    variance_keys <- .element_key(d_effects, j, j)
    d_mean <- matrix(elements[variance_keys], 1, dimnames = list(NULL, d_effects))
    variable_delta_share <- delta_share[variance_keys]
    names(variable_delta_share) <- d_effects
    results_j <- .multivariate_coefficients(
      d_mean, object_of_measurement, element_weights[variance_keys, , drop = FALSE],
      g_study_result, paste("of variable", variable_levels[[j]]), variable_delta_share
    )
    variable_results[[j]] <- data.frame(variable = variable_levels[[j]], results_j)
  }
  variable_results <- do.call(rbind, variable_results)

  # Each composite and its part in relative error use the estimates as
  # computed.
  composite_weights <- matrix(
    0, length(d_effects), length(keys), dimnames = list(d_effects, keys)
  )
  for (row in seq_along(keys)) {
    j <- index$j[[row]]
    k <- index$k[[row]]
    pair_weight <- weights[[j]] * weights[[k]] * ifelse(j == k, 1, 2)
    composite_weights[index$effect[[row]], row] <- pair_weight
  }
  error_effects <- setdiff(d_effects, object_of_measurement)
  relative_weights <- sweep(composite_weights, 2, delta_share, "*")[error_effects, , drop = FALSE]
  rownames(relative_weights) <- paste(error_effects, "(relative)")
  composite_estimate_weights <- rbind(composite_weights, relative_weights) %*% element_weights
  composite_computed <- as.vector(composite_estimate_weights %*% estimates)
  nested_effects <- setdiff(error_effects, d_linked_effects)
  composite_mean <- .bounded_composites(
    matrix(composite_computed, 1, dimnames = list(NULL, rownames(composite_estimate_weights))),
    nested_effects
  )
  is_relative <- seq_along(composite_computed) > length(d_effects)
  composite_delta_weight <- as.numeric(is_relative)
  names(composite_delta_weight) <- colnames(composite_mean)
  composite_Delta_weight <- as.numeric(
    !is_relative & colnames(composite_mean) != object_of_measurement
  )
  composite_vcov <- .combination_vcov(
    g_study_result, composite_estimate_weights[d_effects, , drop = FALSE]
  )
  composite_components <- data.frame(
    effect = d_effects,
    effect_label = unname(effect_labels),
    estimate = as.vector(composite_mean)[!is_relative],
    standard_error = unname(.standard_errors(
      diag(composite_vcov), paste("the composite of", effect_labels)
    )),
    row.names = NULL
  )
  composite_results <- .multivariate_coefficients(
    composite_mean, object_of_measurement, composite_estimate_weights, g_study_result,
    "of the composite", composite_delta_weight, composite_Delta_weight
  )

  error_sources <- data.frame(
    effect = error_effects,
    effect_label = unname(effect_labels[error_effects]),
    delta = composite_mean[1, rownames(relative_weights)],
    Delta = composite_mean[1, error_effects],
    row.names = NULL
  )

  # The derivatives of G and Phi of the composite in the G-study estimates.
  composite_coefficient_weights <- .g_coefficient_weights(
    composite_mean, object_of_measurement, composite_delta_weight, composite_Delta_weight
  )$weights
  coefficient_gradients <- composite_coefficient_weights[c("G", "Phi"), , drop = FALSE] %*%
    composite_estimate_weights
  error_gradients <- composite_coefficient_weights[c("delta", "Delta"), , drop = FALSE] %*%
    composite_estimate_weights

  # The sizes of equal error of the composite (see .equal_error_rows()), for
  # each facet with an infinite universe of generalization and one size for
  # every variable. The components that contain a facet are those of the
  # D study with n' = 1 of that facet.
  equal_error_results <- NULL
  equal_error_maps <- list()
  error_rows <- list(delta = rownames(relative_weights), Delta = error_effects)
  if (!pattern && !comparison) {
    composite_rows <- rbind(composite_weights, relative_weights)
    sum_rows <- function(values, keep) {
      result <- vapply(
        error_rows, function(rows) sum(values[rows[keep]]), numeric(1)
      )
      return(result)
    }
    sum_weight_rows <- function(weights, keep) {
      result <- t(vapply(
        error_rows,
        function(rows) colSums(weights[rows[keep], , drop = FALSE]),
        numeric(ncol(weights))
      ))
      return(result)
    }
    tables <- list()
    for (facet in facet_names) {
      one_size <- length(unique(d_values[, facet])) == 1L
      if (!one_size || any(is.finite(universe_values[, facet]))) {
        next
      }
      contains <- .contains_facet(error_effects, facet)
      if (all(contains)) {
        next
      }
      # For finite n', multiply the affected rows by n' to recover their
      # weights at one condition. Only a limit loses this information.
      n <- d_values[1, facet]
      if (is.finite(n)) {
        weights_one <- composite_estimate_weights
        for (rows in error_rows) {
          affected <- rows[contains]
          weights_one[affected, ] <- n * weights_one[affected, , drop = FALSE]
        }
      } else {
        sizes_one <- d_values
        sizes_one[, facet] <- 1
        weights_one <- composite_rows %*% mean_score_maps(sizes_one)$element_weights
      }
      composite_one <- .bounded_composites(
        matrix(
          weights_one %*% estimates, 1, dimnames = list(NULL, rownames(weights_one))
        ),
        nested_effects
      )
      equal_error_maps[[facet]] <- list(weights_one = weights_one, contains = contains)
      tables[[facet]] <- .equal_error_rows(
        facet,
        sum_rows(composite_one[1, ], contains),
        sum_rows(composite_mean[1, ], !contains),
        sum_weight_rows(weights_one, contains),
        sum_weight_rows(composite_estimate_weights, !contains),
        function(weights) .combination_vcov(g_study_result, weights)
      )
    }
    equal_error_results <- do.call(rbind, unname(tables))
  }

  # The share of each variable in w'Sigma w (Brennan 2001, Eq. 10.34).
  effective_weights <- data.frame(variable = variable_levels, weight = unname(weights))
  for (quantity in names(quantity_matrices)) {
    weighted_sums <- as.vector(quantity_matrices[[quantity]] %*% weights)
    effective_weights[[quantity]] <- weights * weighted_sums / sum(weights * weighted_sums)
  }

  component_mapping <- data.frame(
    effect = d_effects,
    variance_sources = unname(variance_sources),
    covariance_sources = unname(covariance_sources),
    row.names = NULL
  )

  # With the G-study pattern: the divisor of each G-study component, and its
  # share in relative error.
  divisors <- NULL
  delta_shares <- NULL
  if (pattern) {
    divisors <- list()
    delta_shares <- list()
    for (effect in d_effects) {
      divisors[[effect]] <- .element_matrix(
        effect, index, 1 / multipliers$absolute[keys], variable_levels
      )
      delta_shares[[effect]] <- .element_matrix(effect, index, delta_share, variable_levels)
    }
  }

  result <- list(
    g_design = design$g_design,
    d_design = design$d_design,
    object_of_measurement = object_of_measurement,
    variable_facet = variable,
    variable_levels = variable_levels,
    facet_columns = facet_columns,
    universe_sizes = universe_values,
    d_sizes = d_values,
    weights = weights,
    component_mapping = component_mapping,
    effect_labels = effect_labels,
    d_mean_matrices = d_mean_matrices,
    d_mean_se_matrices = d_mean_se_matrices,
    divisors = divisors,
    delta_shares = delta_shares,
    tau = quantity_matrices$tau,
    delta = quantity_matrices$delta,
    Delta = quantity_matrices$Delta,
    tau_se = quantity_se_matrices$tau,
    delta_se = quantity_se_matrices$delta,
    Delta_se = quantity_se_matrices$Delta,
    variable_results = variable_results,
    composite_components = composite_components,
    error_sources = error_sources,
    composite_results = composite_results,
    coefficient_gradients = coefficient_gradients,
    error_gradients = error_gradients,
    equal_error_results = equal_error_results,
    effective_weights = effective_weights
  )
  class(result) <- "d_study_multivariate"
  if (is.null(g_study_result$variance_component_draws)) {
    return(result)
  }

  # From a Bayesian G study, each quantity is computed for every draw, with
  # the D study of the ANOVA estimates beside it.
  maps <- list(
    index = index,
    element_weights = element_weights,
    quantity_weights = quantity_weights,
    delta_share = delta_share,
    composite_weights = composite_estimate_weights,
    composite_delta_weight = composite_delta_weight,
    composite_Delta_weight = composite_Delta_weight,
    nested_effects = nested_effects,
    error_rows = error_rows,
    equal_error = equal_error_maps
  )
  anova <- NULL
  if (!is.null(g_study_result$anova_study)) {
    anova <- suppressWarnings(.multivariate_d_study(
      g_study_result$anova_study, object_of_measurement, universe_sizes, d_sizes,
      d_design, weights, comparison = TRUE
    ))
  }
  return(.multivariate_d_study_draws(result, g_study_result, maps, anova))
}

#' @export
print.d_study_multivariate <- function(x, ..., digits = 5) {
  cat("\n")
  cat("G-study design: ", x$g_design, "\n", sep = "")
  cat("D-study design: ", x$d_design, "\n", sep = "")
  cat("Object of measurement: ", x$object_of_measurement, "\n", sep = "")
  cat(
    "Variables: the levels of ",
    .facet_display(x$variable_facet, x$facet_columns), "\n",
    sep = ""
  )
  if (is.null(x$d_sizes)) {
    cat("\nD-study sample sizes: the G-study pattern of scores, every facet random.\n")
  } else {
    cat("\nD-study sample sizes (n') of each variable:\n")
    print(x$d_sizes)
  }
  if (any(is.finite(x$universe_sizes))) {
    cat("\nUniverse sizes (N') of each variable:\n")
    print(x$universe_sizes)
  }

  has_draws <- !is.null(x$coefficient_draws)
  cat("\nMean-score components of each effect: variances, with covariances\n")
  cat("below the diagonal and correlations above it", ", as medians"[has_draws], ".\n", sep = "")
  for (effect in names(x$d_mean_matrices)) {
    cat("\n", x$effect_labels[[effect]], "\n", sep = "")
    print(.format_covariance_matrix(
      x$d_mean_matrices[[effect]], digits, x$d_mean_correlation_matrices[[effect]]
    ))
    if (!is.null(x$divisors) && effect != x$object_of_measurement) {
      cat("Divisors of the G-study components:\n")
      print(.format_lower_triangle(x$divisors[[effect]], digits))
    }
  }

  titles <- c(
    tau = "Universe scores (tau)",
    delta = "Relative errors (delta)",
    Delta = "Absolute errors (Delta)"
  )
  coefficient_columns <- c("quantity", "estimate", "standard_error")
  if (has_draws) {
    coefficient_columns <- c("quantity", "estimate", "lower", "upper", "anova_estimate")
  }
  for (quantity in names(titles)) {
    cat("\n", titles[[quantity]], ":\n", sep = "")
    if (has_draws) {
      .print_posterior_matrices(
        x$covariance_results[x$covariance_results$quantity == quantity, ],
        x$correlation_results[x$correlation_results$quantity == quantity, ],
        x$variable_levels, x$level, digits
      )
      next
    }
    print(.format_covariance_matrix(x[[quantity]], digits))
  }

  cat("\nEach variable:\n")
  print(
    x$variable_results[c("variable", coefficient_columns)], digits = digits, row.names = FALSE
  )

  cat("\nComposite with weights ",
      paste0(x$variable_levels, " = ", format(x$weights, digits = digits), collapse = ", "),
      ":\n", sep = "")
  print(x$composite_results[coefficient_columns], digits = digits, row.names = FALSE)
  if (!is.null(x$equal_error_results)) {
    cat("\nFacet sizes at which composite error variance is twice its limit:\n")
    print(x$equal_error_results, digits = digits, row.names = FALSE)
  }

  cat("\nEffective weights, the share of each variable in the composite:\n")
  print(
    x$effective_weights[c("variable", "weight", names(titles))], digits = digits,
    row.names = FALSE
  )
  if (has_draws) {
    .print_multivariate_draw_notes(x, digits)
  }
  return(invisible(x))
}
