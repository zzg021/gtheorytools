# Multivariate G study (Brennan 2001, Ch. 9). The variables are the levels of
# one facet of the design string, v. A facet nested within v has its own
# conditions for each variable; the other facets have the same conditions for
# every variable and are called linked. An effect whose facets are all linked
# has a variance for each variable and a covariance for each pair of
# variables; an effect with a facet nested within v has a variance for each
# variable.

# Check `variables`, the symbol of the facet whose levels are the variables,
# and return it with the linked facets and those nested within it.
.resolve_variable_facet <- function(variables, design, fixed, method) {
  .check_single_string(variables, "variables")
  facets <- names(design$parents)
  if (!(variables %in% facets)) {
    stop(
      "variables must be one of the facet symbols of the design: ",
      paste(facets, collapse = ", "), ".",
      .case_note(variables, facets),
      call. = FALSE
    )
  }
  parents <- design$parents[[variables]]
  if (length(parents) > 0) {
    stop(
      variables, " is nested within ", paste(parents, collapse = " and "),
      ". The variables are the same for every level of the other facets, so ",
      variables, " is a nonnested facet.",
      call. = FALSE
    )
  }
  if (!is.null(fixed)) {
    stop(
      "With variables, the other facets are random in the G study. Fix a facet ",
      "in the D study with n' = N' in d_study_general().",
      call. = FALSE
    )
  }
  if (method == "reml" && !requireNamespace("glmmTMB", quietly = TRUE)) {
    stop(
      "With variables, method = \"reml\" fits the model with the glmmTMB ",
      "package. Install glmmTMB, or use method = \"anova\".",
      call. = FALSE
    )
  }

  is_independent <- vapply(
    design$parents,
    function(facet_parents) variables %in% facet_parents,
    logical(1)
  )
  independent <- facets[is_independent]
  linked <- setdiff(facets[!is_independent], variables)
  if (length(linked) == 0) {
    stop(
      "Every other facet is nested within ", variables, ", so the variables ",
      "share no conditions and have no covariance components. At least one ",
      "facet, such as persons, is crossed with ", variables, ".",
      call. = FALSE
    )
  }
  if (length(facets) < 3) {
    stop(
      "The design of each variable must have at least two facets, as in ",
      "\"p x i x ", variables, "\": its residual is their interaction.",
      call. = FALSE
    )
  }

  return(list(variable = variables, linked = linked, independent = independent))
}

# The name of the element of an effect's matrix for variables j and k,
# j <= k, given by their positions among the levels of v.
.element_key <- function(effect, j, k) {
  return(paste(effect, j, k, sep = "|"))
}

# The elements estimated for each effect: a variance for each variable and,
# for an effect whose facets are all linked, a covariance for each pair.
.element_index <- function(within_effects, linked_effects, n_variables) {
  effect <- character(0)
  j <- integer(0)
  k <- integer(0)
  for (within_effect in within_effects) {
    for (column in seq_len(n_variables)) {
      rows <- column
      if (within_effect %in% linked_effects) {
        rows <- seq_len(column)
      }
      effect <- c(effect, rep(within_effect, length(rows)))
      j <- c(j, rows)
      k <- c(k, rep(column, length(rows)))
    }
  }
  result <- data.frame(effect = effect, j = j, k = k, stringsAsFactors = FALSE)
  rownames(result) <- .element_key(effect, j, k)
  return(result)
}

# The values of one effect as a symmetric matrix over the variables. `index`
# gives the effect and the positions j <= k of each value; an element without
# a value is NA.
.element_matrix <- function(effect, index, values, variable_levels) {
  n_variables <- length(variable_levels)
  result <- matrix(
    NA_real_, n_variables, n_variables,
    dimnames = list(variable_levels, variable_levels)
  )
  rows <- which(index$effect == effect)
  result[cbind(index$j[rows], index$k[rows])] <- values[rows]
  result[cbind(index$k[rows], index$j[rows])] <- values[rows]
  return(result)
}

# Labels of the elements in `index`: "person (1)" for a variance and
# "person (1, 2)" for a covariance.
.element_labels <- function(labels, index, variable_levels) {
  second <- ifelse(index$j == index$k, "", paste0(", ", variable_levels[index$k]))
  return(paste0(labels, " (", variable_levels[index$j], second, ")"))
}

# Degrees of freedom and mean products of the effects of the linked facets
# (Brennan 2001, Sec. 9.4.2). `cell_means` has a row for each cell of the
# linked facets and a column for each variable: the mean of the variable's
# scores in the cell. TP(alpha) sums, over the alpha cells, the products of
# the cell totals of two variables divided by the number of cells summed, and
# the sums of products follow from the TP terms as sums of squares follow
# from T terms. The diagonal holds the mean squares of the cell means.
.mean_products <- function(cell_facets, cell_means, effect_names) {
  facet_sets <- lapply(effect_names, .parse_effect)
  names(facet_sets) <- effect_names
  lower_effects <- .lower_effects(facet_sets)
  centered_means <- sweep(cell_means, 2, colMeans(cell_means))

  df <- numeric(0)
  sums_of_products <- list()
  for (effect in effect_names[order(lengths(facet_sets))]) {
    cells <- .cell_index(cell_facets[facet_sets[[effect]]])
    n_cells <- max(cells)
    cell_totals <- rowsum(centered_means, cells)
    cell_counts <- tabulate(cells, nbins = n_cells)
    products <- crossprod(cell_totals, cell_totals / cell_counts)
    lower <- lower_effects[[effect]]
    df[[effect]] <- n_cells - 1 - sum(df[lower])
    for (lower_effect in lower) {
      products <- products - sums_of_products[[lower_effect]]
    }
    sums_of_products[[effect]] <- products
  }

  mean_products <- lapply(effect_names, function(effect) {
    return(sums_of_products[[effect]] / df[[effect]])
  })
  names(mean_products) <- effect_names
  return(list(df = df[effect_names], mean_products = mean_products))
}

# Two variables with no cell of the linked facets in common have no scores
# that bear on their covariance components.
.check_common_cells <- function(common_cells, linked_columns) {
  no_common <- which(common_cells == 0 & upper.tri(common_cells), arr.ind = TRUE)
  if (nrow(no_common) > 0) {
    pair <- rownames(common_cells)[no_common[1, ]]
    stop(
      "Variables ", paste(pair, collapse = " and "), " have scores in no common cell of ",
      paste(linked_columns, collapse = " and "), ", so their covariance ",
      "components cannot be estimated.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# Covariance components of two variables, the columns of `cell_means`, from
# the cells of the linked facets in which both have scores. Each cell holds
# the mean of a variable's scores in it. The expected product of two cell
# means is the product of the variable means plus the covariance components
# of the effects the two cells share, as for two scores of one variable in
# the design of the linked facets with one score in each cell. The analogous
# mean products of the cell means (Brennan 2001, Sec. 11.1.2) therefore have
# the expected values of the analogous mean squares of that design, and the
# covariance components solve them.
.pair_covariance_components <- function(cell_facets, cell_means, effect_names,
                                        effect_labels, linked_columns) {
  variables <- paste(colnames(cell_means), collapse = " and ")
  in_both <- !is.na(cell_means[, 1]) & !is.na(cell_means[, 2])
  common_facets <- cell_facets[in_both, , drop = FALSE]
  products <- .mean_products(common_facets, cell_means[in_both, , drop = FALSE], effect_names)
  no_df <- products$df < 1
  if (any(no_df)) {
    stop(
      "The covariance components of variables ", variables, " are estimated ",
      "from the cells of ", paste(linked_columns, collapse = " and "),
      " in which both have scores, where ",
      paste(effect_labels[no_df], collapse = ", "),
      if (sum(no_df) == 1) " has " else " have ", "no degrees of freedom.",
      call. = FALSE
    )
  }

  ems_coefficients <- .ems_coefficients(common_facets, effect_names, products$df)
  mean_products <- vapply(
    products$mean_products, function(effect_products) effect_products[1, 2], numeric(1)
  )
  mp_weights <- solve(ems_coefficients)
  result <- list(
    mean_products = mean_products,
    estimates = as.vector(mp_weights %*% mean_products),
    t_weights = mp_weights %*% (.ss_weights(effect_names) / products$df)
  )
  return(result)
}

# With one degree of freedom the matrix S of mean squares and products of an
# effect has rank one. The covariance of two linear combinations of its
# elements is then estimated only when both are multiples of the same w'Sw,
# the mean square of a composite of the variables, whose sampling variance
# is estimated by 2 (w'Sw)^2 / 3 (Brennan 2001, Eq. 6.1). Other pairs are NA.
# Row r of `coefficients` holds the coefficients of S[j, k], j <= k.
.single_df_covariance <- function(coefficients, j, k, products) {
  n_rows <- nrow(coefficients)
  n_variables <- nrow(products)
  totals <- as.vector(coefficients %*% products[cbind(j, k)])
  has_effect <- rowSums(coefficients != 0) > 0

  # Each combination as tr(AS) with A symmetric. A is a multiple of ww' when
  # AA = tr(A) A; dividing by the trace leaves ww' / w'w.
  composites <- vector("list", n_rows)
  for (row in which(has_effect)) {
    half <- coefficients[row, ] / ifelse(j == k, 1, 2)
    a <- matrix(0, n_variables, n_variables)
    a[cbind(j, k)] <- half
    a[cbind(k, j)] <- half
    a_trace <- sum(diag(a))
    a_size <- max(abs(a))
    if (abs(a_trace) > 1e-8 * a_size &&
        max(abs(a %*% a - a_trace * a)) <= 1e-8 * a_size^2) {
      composites[[row]] <- a / a_trace
    }
  }

  result <- matrix(0, n_rows, n_rows)
  for (row in which(has_effect)) {
    for (column in which(has_effect)) {
      same_composite <- !is.null(composites[[row]]) && !is.null(composites[[column]]) &&
        max(abs(composites[[row]] - composites[[column]])) <= 1e-8
      result[row, column] <- NA_real_
      if (same_composite) {
        result[row, column] <- 2 * totals[[row]] * totals[[column]] / 3
      }
    }
  }
  return(result)
}

# Estimated covariance matrix of linear combinations of the mean squares and
# mean products, with row r of `coefficients` holding the coefficients of
# one combination. Under normality the matrix S of an effect of the linked
# facets, with d degrees of freedom, is a Wishart matrix divided by d, and
# the unbiased estimate of Cov(S_jk, S_lm) is
# [d (S_jl S_km + S_jm S_kl) - 2 S_jk S_lm] / ((d + 2)(d - 1)),
# which for one mean square is 2 MS^2 / (d + 2) (Brennan 2001, Eq. 6.1). The
# matrices of different effects and the mean squares of the other effects
# are independent.
.mean_product_covariance <- function(coefficients, statistics) {
  index <- statistics$index
  value <- statistics$value
  df <- statistics$df
  n_rows <- nrow(coefficients)
  result <- matrix(
    0, n_rows, n_rows,
    dimnames = list(rownames(coefficients), rownames(coefficients))
  )

  is_square <- !(index$effect %in% statistics$linked_effects)
  if (any(is_square)) {
    square_variance <- 2 * value[is_square]^2 / (df[is_square] + 2)
    square_coefficients <- coefficients[, is_square, drop = FALSE]
    result <- result + square_coefficients %*% (square_variance * t(square_coefficients))
  }

  for (effect in statistics$linked_effects) {
    columns <- which(index$effect == effect)
    effect_coefficients <- coefficients[, columns, drop = FALSE]
    j <- index$j[columns]
    k <- index$k[columns]
    d <- df[[columns[[1]]]]
    products <- matrix(0, statistics$n_variables, statistics$n_variables)
    products[cbind(j, k)] <- value[columns]
    products[cbind(k, j)] <- value[columns]

    if (d < 2) {
      result <- result + .single_df_covariance(effect_coefficients, j, k, products)
      next
    }
    product_covariance <- (
      d * (products[j, j, drop = FALSE] * products[k, k, drop = FALSE] +
        products[j, k, drop = FALSE] * products[k, j, drop = FALSE]) -
        2 * outer(value[columns], value[columns])
    ) / ((d + 2) * (d - 1))
    result <- result + effect_coefficients %*% product_covariance %*% t(effect_coefficients)
  }
  return(result)
}

# A variance-covariance matrix as printed: variances on the diagonal,
# covariances below it, and correlations above it. A correlation with a
# variance of zero is blank, as are the covariances of an effect that has
# none. `correlation` gives the correlations when they are not those of the
# covariances shown, as posterior medians are not.
.format_covariance_matrix <- function(covariance, digits, correlation = NULL) {
  if (is.null(correlation)) {
    variances <- diag(covariance)
    variance_products <- outer(variances, variances)
    correlation <- covariance / sqrt(variance_products)
    correlation[variance_products <= 0] <- NA_real_
  }
  shown <- covariance
  shown[upper.tri(shown)] <- correlation[upper.tri(correlation)]
  result <- format(shown, digits = digits)
  result[is.na(shown)] <- ""
  return(noquote(result))
}

# A symmetric matrix as printed: the diagonal and the elements below it.
.format_lower_triangle <- function(values, digits) {
  result <- format(values, digits = digits)
  result[is.na(values) | upper.tri(values)] <- ""
  return(noquote(result))
}

# The multivariate G study of g_study_general(variables = ).
.fit_multivariate_g_study <- function(data, design, facets, score_column, fixed, method,
                                      variables, bayes_options = NULL) {
  bayes_options <- .resolve_bayes_options(bayes_options, method)
  design_string <- design
  design <- .build_g_study_design(design, facets, score_column)
  roles <- .resolve_variable_facet(variables, design, fixed, method)
  variable <- roles$variable
  dat <- .prepare_g_study_data(data, design)
  observed <- droplevels(dat[!is.na(dat$score), ])
  rownames(observed) <- NULL
  variable_levels <- levels(observed[[variable]])
  n_variables <- length(variable_levels)
  variable_column <- design$facet_columns[[variable]]
  if (n_variables < 2) {
    stop(variable_column, " must have at least two levels, the variables.", call. = FALSE)
  }

  # The design of each variable, and the design of the linked facets, whose
  # effects have covariance components.
  within_facets <- setdiff(names(design$parents), variable)
  within_parents <- lapply(design$parents[within_facets], setdiff, variable)
  within_effects <- names(.design_effects(within_parents))
  linked_effects <- names(.design_effects(design$parents[roles$linked]))
  effect_labels <- vapply(
    within_effects, .effect_label, character(1), facet_columns = design$facet_columns
  )

  linked_cells <- .cell_index(observed[roles$linked])
  n_linked_cells <- max(linked_cells)
  first_in_cell <- match(seq_len(n_linked_cells), linked_cells)
  cell_facets <- observed[first_in_cell, roles$linked, drop = FALSE]

  # Each variable: its sample sizes, its mean score in each cell of the
  # linked facets, NA in a cell where it has no score, and, for
  # method = "anova", the ANOVA of its scores.
  sample_sizes <- matrix(
    NA_real_, n_variables, length(within_facets),
    dimnames = list(variable_levels, within_facets)
  )
  cell_means <- matrix(
    NA_real_, n_linked_cells, n_variables, dimnames = list(NULL, variable_levels)
  )
  n_scores <- numeric(n_variables)
  names(n_scores) <- variable_levels
  balanced <- TRUE
  anova_tables <- NULL
  ms_weights <- list()
  variance_t_weights <- list()
  for (level in variable_levels) {
    in_variable <- observed[[variable]] == level
    n_scores[[level]] <- sum(in_variable)
    observed_v <- observed[in_variable, c("score", within_facets)]
    design_v <- droplevels(observed_v[within_facets])
    sizes <- .g_study_sample_sizes(design_v, within_parents)
    sample_sizes[level, ] <- sizes
    cell_counts <- tabulate(linked_cells[in_variable], nbins = n_linked_cells)
    has_scores <- cell_counts > 0
    if (!.is_balanced(design_v, sizes) || !all(has_scores)) {
      balanced <- FALSE
    }
    cell_totals <- as.vector(rowsum(observed_v$score, linked_cells[in_variable]))
    cell_means[has_scores, level] <- cell_totals / cell_counts[has_scores]
    if (method != "anova") {
      next
    }

    anova <- .anova_table(observed_v, within_effects)
    .check_anova_df(anova, effect_labels)
    ems_coefficients <- .ems_coefficients(observed_v, within_effects, anova$df)
    weights <- solve(ems_coefficients)
    dimnames(weights) <- list(within_effects, within_effects)
    anova$estimate <- as.vector(weights %*% anova$mean_square)
    anova_tables[[level]] <- data.frame(
      effect = within_effects,
      effect_label = unname(effect_labels),
      anova[c("df", "sum_of_squares", "mean_square", "estimate")],
      row.names = NULL
    )
    ms_weights[[level]] <- weights
    variance_t_weights[[level]] <- weights %*% (.ss_weights(within_effects) / anova$df)
  }

  index <- .element_index(within_effects, linked_effects, n_variables)
  keys <- rownames(index)
  element_labels <- .element_labels(effect_labels[index$effect], index, variable_levels)
  common_cells <- crossprod(!is.na(cell_means))
  .check_common_cells(common_cells, design$facet_columns[roles$linked])
  mean_products <- rep(NA_real_, length(keys))
  names(mean_products) <- keys
  statistics <- NULL
  statistic_weights <- NULL
  fitted_model <- NULL

  if (method == "reml") {
    fitted_model <- .fit_multivariate_reml(
      observed, variable, within_effects, linked_effects, index, element_labels
    )
    estimates <- fitted_model$estimates
    vcov <- fitted_model$vcov
  } else if (method == "bayes") {
    anova_study <- tryCatch(
      suppressWarnings(.fit_multivariate_g_study(
        data, design_string, facets, score_column, fixed, "anova", variables
      )),
      error = conditionMessage
    )
    fitted_model <- .fit_multivariate_bayes(
      observed, variable, within_effects, linked_effects, index, effect_labels,
      anova_study, bayes_options
    )
    estimates <- fitted_model$estimates
    vcov <- fitted_model$vcov
  } else {
    # The estimates: the variance components of each variable from all of its
    # scores, and the covariance components of each pair of variables from the
    # cells of the linked facets in which both have scores.
    estimates <- numeric(length(keys))
    names(estimates) <- keys
    pair_t_weights <- list()
    if (balanced) {
      products <- .mean_products(cell_facets, cell_means, linked_effects)
      covariance_ems <- .ems_coefficients(cell_facets, linked_effects, products$df)
      mp_weights <- solve(covariance_ems)
    }
    for (k in seq_len(n_variables)) {
      estimates[.element_key(within_effects, k, k)] <- anova_tables[[k]]$estimate
      for (j in seq_len(k - 1)) {
        pair_keys <- .element_key(linked_effects, j, k)
        if (balanced) {
          pair_products <- vapply(
            products$mean_products, function(effect_products) effect_products[j, k], numeric(1)
          )
          estimates[pair_keys] <- as.vector(mp_weights %*% pair_products)
          mean_products[pair_keys] <- pair_products
        } else {
          pair <- .pair_covariance_components(
            cell_facets, cell_means[, c(j, k)], linked_effects,
            effect_labels[linked_effects], design$facet_columns[roles$linked]
          )
          estimates[pair_keys] <- pair$estimates
          mean_products[pair_keys] <- pair$mean_products
          pair_t_weights[[paste(j, k, sep = "|")]] <- pair$t_weights
        }
      }
    }

    # The covariance matrix of the estimates. For balanced data the statistics
    # are the mean squares and products of the cell means of each effect of
    # the linked facets, and the mean squares of the other effects for each
    # variable. Each estimate is a linear combination of them, with its
    # coefficients in a row of `statistic_weights`.
    if (!balanced) {
      vcov <- .multivariate_covariance_unbalanced(
        observed, variable, roles$linked, within_effects, linked_effects, index,
        estimates, variance_t_weights, pair_t_weights
      )
      vcov <- .na_negative_variances(vcov, element_labels)
    } else {
      scores_per_cell <- n_scores / n_linked_cells

      statistic_value <- numeric(length(keys))
      statistic_df <- numeric(length(keys))
      names(statistic_value) <- keys
      names(statistic_df) <- keys
      statistic_weights <- matrix(0, length(keys), length(keys), dimnames = list(keys, keys))
      for (row in seq_along(keys)) {
        effect <- index$effect[[row]]
        j <- index$j[[row]]
        k <- index$k[[row]]
        key <- keys[[row]]
        if (effect %in% linked_effects) {
          statistic_value[[key]] <- products$mean_products[[effect]][j, k]
          statistic_df[[key]] <- products$df[[effect]]
        } else {
          anova <- anova_tables[[j]]
          statistic_value[[key]] <- anova$mean_square[anova$effect == effect]
          statistic_df[[key]] <- anova$df[anova$effect == effect]
        }

        if (j < k) {
          sources <- .element_key(linked_effects, j, k)
          statistic_weights[key, sources] <- mp_weights[effect, linked_effects]
          next
        }
        # A mean square of a linked effect is the mean square of the cell means
        # times the number of scores in each cell.
        sources <- .element_key(within_effects, j, j)
        scale <- ifelse(within_effects %in% linked_effects, scores_per_cell[[j]], 1)
        statistic_weights[key, sources] <- ms_weights[[j]][effect, within_effects] * scale
      }
      statistics <- list(
        index = index,
        value = statistic_value,
        df = statistic_df,
        linked_effects = linked_effects,
        n_variables = n_variables
      )
      vcov <- .mean_product_covariance(statistic_weights, statistics)
    }
  }
  standard_errors <- .standard_errors(diag(vcov), element_labels)

  # Variances below zero are set to zero; covariances are kept as estimated
  # (Brennan 2001, p. 297).
  is_variance <- index$j == index$k
  reported <- estimates
  reported[is_variance] <- pmax(reported[is_variance], 0)

  vc_table <- data.frame(
    effect = index$effect,
    effect_label = unname(effect_labels[index$effect]),
    variable_1 = variable_levels[index$j],
    variable_2 = variable_levels[index$k],
    estimate = unname(reported),
    standard_error = unname(standard_errors),
    row.names = NULL
  )
  if (method == "bayes") {
    vc_table <- fitted_model$variance_components
  }

  # For each effect: the components, their standard errors, and, for
  # method = "anova", the mean squares, with the mean products of the linked
  # effects off the diagonal.
  component_matrices <- list()
  standard_error_matrices <- list()
  mean_square_matrices <- NULL
  for (effect in within_effects) {
    component_matrices[[effect]] <- .element_matrix(effect, index, reported, variable_levels)
    standard_error_matrices[[effect]] <- .element_matrix(
      effect, index, standard_errors, variable_levels
    )
    if (method != "anova") {
      next
    }
    mean_squares <- .element_matrix(effect, index, mean_products, variable_levels)
    diag(mean_squares) <- vapply(
      anova_tables,
      function(anova) anova$mean_square[anova$effect == effect],
      numeric(1)
    )
    mean_square_matrices[[effect]] <- mean_squares
  }

  result <- list(
    variance_components = vc_table,
    component_matrices = component_matrices,
    standard_error_matrices = standard_error_matrices,
    mean_square_matrices = mean_square_matrices,
    anova_tables = anova_tables,
    estimates = estimates,
    estimate_index = index,
    estimate_vcov = vcov,
    statistics = statistics,
    statistic_weights = statistic_weights,
    fit = fitted_model$fit,
    fit_diagnostics = fitted_model$fit_diagnostics,
    formula = fitted_model$formula,
    method = method,
    g_design = design$g_design,
    parents = design$parents,
    facet_columns = design$facet_columns,
    fixed_facets = character(0),
    variable_facet = variable,
    variable_levels = variable_levels,
    linked_facets = roles$linked,
    independent_facets = roles$independent,
    effects = within_effects,
    linked_effects = linked_effects,
    effect_labels = effect_labels,
    sample_sizes = sample_sizes,
    observed_design = observed[names(design$parents)],
    balanced = balanced,
    common_cells = common_cells,
    correlations = fitted_model$correlations,
    variance_component_draws = fitted_model$draws,
    bayes_settings = fitted_model$bayes_settings,
    anova_study = fitted_model$anova_study,
    anova_message = fitted_model$anova_message
  )
  class(result) <- "g_study_multivariate"
  return(result)
}

#' @export
print.g_study_multivariate <- function(x, ..., digits = 5) {
  facet_columns <- x$facet_columns
  shown <- vapply(names(facet_columns), .facet_display, character(1), facet_columns = facet_columns)
  cat("\n")
  cat("========================================================\n")
  cat("Multivariate G study: ", x$g_design, "\n", sep = "")
  cat("========================================================\n\n")
  cat(
    "Variables: the levels of ", shown[[x$variable_facet]], " (",
    paste(x$variable_levels, collapse = ", "), ")\n",
    sep = ""
  )
  cat("Linked facets, crossed with ", x$variable_facet, ": ",
      paste(shown[x$linked_facets], collapse = ", "), "\n", sep = "")
  if (length(x$independent_facets) > 0) {
    cat("Facets nested within ", x$variable_facet, ": ",
        paste(shown[x$independent_facets], collapse = ", "), "\n", sep = "")
  }
  if (x$balanced) {
    cat("\nSample sizes of each variable:\n")
    print(x$sample_sizes)
  } else {
    within_facets <- colnames(x$sample_sizes)
    within_parents <- lapply(x$parents[within_facets], setdiff, x$variable_facet)
    for (level in x$variable_levels) {
      in_variable <- x$observed_design[[x$variable_facet]] == level
      design_v <- droplevels(x$observed_design[in_variable, within_facets, drop = FALSE])
      cat("\nVariable ", level, "\n", sep = "")
      cat(.sample_size_lines(design_v, within_parents, facet_columns), sep = "\n")
    }
    if (length(unique(as.vector(x$common_cells))) > 1) {
      cat("\nCells of ", paste(facet_columns[x$linked_facets], collapse = " and "),
          " with scores on each pair of variables:\n", sep = "")
      print(x$common_cells)
    }
  }

  if (x$method == "bayes") {
    .print_multivariate_bayes(x, digits)
    return(invisible(x))
  }
  if (x$method == "reml") {
    cat("\nModel formula (REML):\n")
    cat(paste(deparse(x$formula, width.cutoff = 500), collapse = "\n"), "\n", sep = "")
    residual_effect <- x$effects[[length(x$effects)]]
    if (residual_effect %in% x$linked_effects) {
      cat("Residual: the covariance matrix of ", residual_effect, "\n", sep = "")
    } else {
      cat("Residual: a variance for each level of ", x$variable_facet, "\n", sep = "")
    }
    cat("\nFor each effect: variance components, with covariance components below\n")
    cat("the diagonal and disattenuated correlations above it; and standard errors.\n")
  } else {
    cat("\nFor each effect: mean squares, with mean products below the diagonal;\n")
    cat("variance components, with covariance components below the diagonal and\n")
    cat("disattenuated correlations above it; and standard errors.\n")
  }
  for (effect in x$effects) {
    if (x$method == "reml") {
      cat("\n", x$effect_labels[[effect]], "\n", sep = "")
    } else {
      df <- vapply(
        x$anova_tables,
        function(anova) anova$df[anova$effect == effect],
        numeric(1)
      )
      df_shown <- if (length(unique(df)) == 1) df[[1]] else paste(df, collapse = ", ")
      cat("\n", x$effect_labels[[effect]], " (df = ", df_shown, ")\n", sep = "")
      cat("Mean squares and products:\n")
      print(.format_lower_triangle(x$mean_square_matrices[[effect]], digits))
    }
    cat("Variance and covariance components:\n")
    print(.format_covariance_matrix(x$component_matrices[[effect]], digits))
    cat("Standard errors:\n")
    print(.format_lower_triangle(x$standard_error_matrices[[effect]], digits))
  }

  is_variance <- x$estimate_index$j == x$estimate_index$k
  if (any(x$estimates[is_variance] < 0)) {
    cat("\nVariance estimates below zero are set to zero; anova_tables gives them\n")
    cat("as computed.\n")
  }
  if (x$method == "reml") {
    .print_lmer_fit_diagnostics(x$fit_diagnostics)
    return(invisible(x))
  }
  if (anyNA(x$variance_components$standard_error)) {
    cat("\nStandard errors are NA where the estimated sampling variance is below\n")
    cat("zero or has no unbiased estimate.\n")
  }
  return(invisible(x))
}
