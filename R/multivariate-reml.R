# Multivariate REML: a mean for each variable, unstructured covariance
# matrices for linked effects, and separate variances otherwise. With every
# facet linked, the residual matrix is a random term for the cells plus a
# small diagonal variance held fixed during fitting.

# The covariance matrix of an unstructured term of glmmTMB from its
# parameters: the log standard deviations, then the elements below the
# diagonal, by rows, of a unit lower-triangular matrix L. The correlation
# matrix is LL' scaled to a unit diagonal.
.unstructured_matrix <- function(theta) {
  size <- (sqrt(8 * length(theta) + 1) - 1) / 2
  standard_deviations <- exp(theta[seq_len(size)])
  lower <- diag(size)
  lower[upper.tri(lower)] <- theta[-seq_len(size)]
  lower <- t(lower)
  unscaled <- tcrossprod(lower)
  scale <- standard_deviations / sqrt(diag(unscaled))
  return(unscaled * outer(scale, scale))
}

# The parameters of an unstructured term from its covariance matrix, the
# inverse of .unstructured_matrix().
.unstructured_theta <- function(covariance) {
  standard_deviations <- sqrt(diag(covariance))
  correlation <- covariance / outer(standard_deviations, standard_deviations)
  lower <- t(chol(correlation))
  lower <- lower / diag(lower)
  return(c(log(standard_deviations), t(lower)[upper.tri(lower)]))
}

# The model of the scores: its data, its formulas, and the effect of each
# random term in the order of the formula, with the variable of a term that
# holds the variance of one variable. The scores of each variable are divided
# by their SD, `score_sd`: glmmTMB starts every SD at 1, the size of the
# components on that scale.
.multivariate_reml_model <- function(observed, variable, within_effects, linked_effects) {
  variable_levels <- levels(observed[[variable]])
  residual_effect <- within_effects[[length(within_effects)]]
  score_sd <- vapply(split(observed$score, observed[[variable]]), sd, numeric(1))
  model_data <- data.frame(
    score = observed$score / score_sd[as.integer(observed[[variable]])]
  )
  model_data[[variable]] <- observed[[variable]]

  random_terms <- character(0)
  term_effect <- character(0)
  term_variable <- integer(0)
  for (effect in within_effects) {
    facets <- .parse_effect(effect)
    cell_name <- gsub(":", ".", effect, fixed = TRUE)
    if (effect %in% linked_effects) {
      model_data[[cell_name]] <- factor(.cell_index(observed[facets]))
      random_terms <- c(random_terms, paste0("us(0 + ", variable, " | `", cell_name, "`)"))
      term_effect <- c(term_effect, effect)
      term_variable <- c(term_variable, NA_integer_)
      next
    }
    if (effect == residual_effect) {
      next
    }
    # The term of variable k: an indicator of its scores, and the cells of
    # the effect among them, with one further level for the other scores.
    cells <- .cell_index(observed[c(facets, variable)])
    for (k in seq_along(variable_levels)) {
      in_variable <- observed[[variable]] == variable_levels[[k]]
      indicator <- paste0(variable, k)
      group <- paste0(cell_name, ".", indicator)
      model_data[[indicator]] <- as.numeric(in_variable)
      model_data[[group]] <- factor(ifelse(in_variable, cells, 0))
      random_terms <- c(random_terms, paste0("(0 + ", indicator, " | ", group, ")"))
      term_effect <- c(term_effect, effect)
      term_variable <- c(term_variable, k)
    }
  }

  formula <- as.formula(
    paste("score ~ 0 +", variable, "+", paste(random_terms, collapse = " + "))
  )
  dispersion_formula <- as.formula(paste("~ 0 +", variable))
  n_variables <- length(variable_levels)
  residual_sd <- NULL
  if (residual_effect %in% linked_effects) {
    residual_sd <- rep(0.01, n_variables)
  }

  n_theta <- ifelse(is.na(term_variable), n_variables * (n_variables + 1) / 2, 1)
  terms <- data.frame(
    effect = term_effect,
    variable = term_variable,
    first = cumsum(n_theta) - n_theta + 1,
    n_theta = n_theta,
    stringsAsFactors = FALSE
  )
  return(list(
    data = model_data,
    formula = formula,
    dispersion_formula = dispersion_formula,
    residual_sd = residual_sd,
    score_sd = score_sd,
    terms = terms,
    residual_effect = residual_effect
  ))
}

# glmmTMB by REML, with its messages and warnings. With every facet linked,
# the residual SD of each variable is held at `model$residual_sd`, 0.01 times
# the SD of its scores.
.fit_glmmtmb_with_diagnostics <- function(model) {
  captured_messages <- character()
  captured_warnings <- character()
  held <- NULL
  start <- NULL
  if (!is.null(model$residual_sd)) {
    held <- list(betadisp = factor(rep(NA_integer_, length(model$residual_sd))))
    start <- list(betadisp = log(model$residual_sd))
  }
  fit <- withCallingHandlers(
    glmmTMB::glmmTMB(
      model$formula,
      dispformula = model$dispersion_formula,
      data = model$data,
      REML = TRUE,
      se = FALSE,
      map = held,
      start = start
    ),
    message = function(message_condition) {
      captured_messages <<- c(captured_messages, conditionMessage(message_condition))
      invokeRestart("muffleMessage")
    },
    warning = function(warning_condition) {
      captured_warnings <<- c(captured_warnings, conditionMessage(warning_condition))
      invokeRestart("muffleWarning")
    }
  )
  return(list(
    fit = fit,
    messages = unique(trimws(captured_messages)),
    warnings = unique(trimws(captured_warnings))
  ))
}

# The variance and covariance components, in the rows of `index`, from the
# parameters of the fit: the log residual standard deviations of the
# variables, if the residual has a variance for each, and the parameters of
# the random terms.
.reml_elements <- function(par, model, index, residual_variance) {
  theta <- par[names(par) == "theta"]
  terms <- model$terms
  result <- numeric(nrow(index))
  names(result) <- rownames(index)
  for (term in seq_len(nrow(terms))) {
    effect <- terms$effect[[term]]
    k <- terms$variable[[term]]
    theta_term <- theta[terms$first[[term]] + seq_len(terms$n_theta[[term]]) - 1]
    if (!is.na(k)) {
      result[[.element_key(effect, k, k)]] <- exp(2 * theta_term)
      next
    }
    covariance <- .unstructured_matrix(theta_term)
    if (effect == model$residual_effect) {
      diag(covariance) <- diag(covariance) + residual_variance
    }
    rows <- which(index$effect == effect)
    result[rows] <- covariance[cbind(index$j[rows], index$k[rows])]
  }

  log_residual_sd <- par[names(par) == "betadisp"]
  if (length(log_residual_sd) > 0) {
    variables <- seq_along(log_residual_sd)
    result[.element_key(model$residual_effect, variables, variables)] <- exp(2 * log_residual_sd)
  }
  return(result)
}

# The random terms estimated at the boundary of their parameters: a variance
# of zero or a singular covariance matrix. glmmTMB estimates the log of each
# SD and unbounded correlation parameters, and where the restricted
# likelihood is highest at the boundary it stops short of it. A term is at
# the boundary when the negative restricted log-likelihood with its variance
# at zero, or with the smallest eigenvalue of its covariance matrix at zero,
# is no larger than that of the fit. Zero is 1e-10 for an SD and 1e-8 times
# the largest eigenvalue, which the parameters of the fit can hold.
.reml_boundary_terms <- function(fit, model) {
  par <- fit$fit$par
  theta_index <- which(names(par) == "theta")
  terms <- model$terms

  result <- logical(nrow(terms))
  for (term in seq_len(nrow(terms))) {
    term_index <- theta_index[terms$first[[term]] + seq_len(terms$n_theta[[term]]) - 1]
    at_boundary <- par
    if (!is.na(terms$variable[[term]])) {
      at_boundary[term_index] <- log(1e-10)
    } else {
      decomposition <- eigen(.unstructured_matrix(par[term_index]), symmetric = TRUE)
      eigenvalues <- decomposition$values
      eigenvalues[length(eigenvalues)] <- 0
      eigenvalues <- pmax(eigenvalues, 1e-8 * eigenvalues[[1]])
      collapsed <- decomposition$vectors %*% (eigenvalues * t(decomposition$vectors))
      at_boundary[term_index] <- .unstructured_theta(collapsed)
    }
    result[[term]] <- fit$obj$fn(at_boundary) <= fit$fit$objective + 1e-6
  }
  return(result)
}

# REML estimates of the elements in `index` and their covariance matrix. The
# covariance is the inverse observed information of the REML deviance in the
# parameters of the fit, mapped to the elements by the delta method. The
# parameters of a term estimated at the boundary are held at their estimates,
# and its elements have NA standard errors. The model is fitted to the scores
# of each variable divided by their SD, and the element of variables j and k
# is returned to the scale of the scores by the product of their SDs.
.fit_multivariate_reml <- function(observed, variable, within_effects, linked_effects,
                                   index, element_labels) {
  model <- .multivariate_reml_model(observed, variable, within_effects, linked_effects)
  fit_result <- .fit_glmmtmb_with_diagnostics(model)
  fit <- fit_result$fit
  par <- fit$fit$par

  residual_variance <- 0
  if (!is.null(model$residual_sd)) {
    residual_variance <- model$residual_sd^2
  }
  estimates <- .reml_elements(par, model, index, residual_variance)

  terms <- model$terms
  at_boundary <- .reml_boundary_terms(fit, model)
  theta_term <- rep(seq_len(nrow(terms)), terms$n_theta)
  is_free <- names(par) != "theta"
  is_free[names(par) == "theta"] <- !at_boundary[theta_term]
  boundary_element <- rep(FALSE, nrow(index))
  for (term in which(at_boundary)) {
    in_term <- index$effect == terms$effect[[term]]
    if (!is.na(terms$variable[[term]])) {
      in_term <- in_term & index$k == terms$variable[[term]]
    }
    boundary_element <- boundary_element | in_term
  }
  if (any(at_boundary)) {
    warning(
      "Estimated at the boundary (zero variance or singular covariance matrix): ",
      paste(element_labels[boundary_element], collapse = ", "),
      ". Their standard errors are NA.",
      call. = FALSE
    )
  }

  # The REML deviance and its gradient in the parameters not at the boundary.
  deviance_function <- function(free_par) {
    full_par <- par
    full_par[is_free] <- free_par
    return(2 * as.numeric(fit$obj$fn(full_par)))
  }
  deviance_gradient <- function(free_par) {
    full_par <- par
    full_par[is_free] <- free_par
    return(2 * as.vector(fit$obj$gr(full_par))[is_free])
  }

  # The derivatives of the elements in those parameters, by central
  # differences.
  free <- which(is_free)
  step <- 1e-5
  jacobian <- matrix(0, nrow(index), length(free))
  for (column in seq_along(free)) {
    above <- par
    below <- par
    above[free[[column]]] <- above[free[[column]]] + step
    below[free[[column]]] <- below[free[[column]]] - step
    jacobian[, column] <- (
      .reml_elements(above, model, index, residual_variance) -
        .reml_elements(below, model, index, residual_variance)
    ) / (2 * step)
  }

  keys <- rownames(index)
  vcov <- matrix(NA_real_, length(keys), length(keys), dimnames = list(keys, keys))
  hessian_result <- try(
    {
      par_vcov <- .observed_information_vcov(par[is_free], deviance_function, deviance_gradient)
      jacobian %*% par_vcov %*% t(jacobian)
    },
    silent = TRUE
  )
  if (inherits(hessian_result, "try-error")) {
    warning(
      "Could not obtain a valid observed-information covariance (",
      conditionMessage(attr(hessian_result, "condition")),
      "). Returning NA standard errors.",
      call. = FALSE
    )
  } else {
    vcov[, ] <- hessian_result
    vcov[boundary_element, ] <- NA_real_
    vcov[, boundary_element] <- NA_real_
  }

  convergence_code <- fit$fit$convergence
  is_singular <- any(at_boundary)
  diagnostics <- list(
    model_function = "glmmTMB",
    is_singular = is_singular,
    optimizer = "nlminb",
    convergence_code = convergence_code,
    lmer_messages = fit_result$messages,
    lmer_warnings = fit_result$warnings,
    has_issue = is_singular || convergence_code != 0 ||
      length(fit_result$messages) > 0 || length(fit_result$warnings) > 0
  )

  score_scale <- unname(model$score_sd[index$j] * model$score_sd[index$k])
  return(list(
    estimates = estimates * score_scale,
    vcov = vcov * outer(score_scale, score_scale),
    fit = fit,
    fit_diagnostics = diagnostics,
    formula = model$formula
  ))
}
