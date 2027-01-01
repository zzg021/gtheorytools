# Multivariate REML: a mean for each variable, unstructured covariance
# matrices for linked effects, and separate variances otherwise. With every
# facet linked, the residual matrix is a random term for the cells plus a
# small diagonal variance held fixed during fitting.

# A random term is described by the Cholesky factor F of its covariance matrix
# FF'. `values` holds the diagonal of the lower-triangular F, then the elements
# below it by rows. For the variance of one variable, F is the SD.
.factor_matrix <- function(values) {
  size <- (sqrt(8 * length(values) + 1) - 1) / 2
  upper <- diag(values[seq_len(size)], size)
  upper[upper.tri(upper)] <- values[-seq_len(size)]
  return(t(upper))
}

.factor_values <- function(lower) {
  return(c(diag(lower), t(lower)[upper.tri(lower)]))
}

# glmmTMB's parameters of a term from its factor: the log standard deviations,
# which are the log lengths of the rows of F, then the elements below the
# diagonal, by rows, of the unit lower-triangular matrix with rows
# F[i, ] / F[i, i].
.factor_theta <- function(values) {
  lower <- .factor_matrix(values)
  size <- nrow(lower)
  ratios <- .factor_values(lower / diag(lower))[-seq_len(size)]
  return(c(log(rowSums(lower^2)) / 2, ratios))
}

# The factor of a term from glmmTMB's parameters, the inverse of
# .factor_theta().
.theta_factor <- function(theta) {
  size <- (sqrt(8 * length(theta) + 1) - 1) / 2
  scaled <- .factor_matrix(c(rep(1, size), theta[-seq_len(size)]))
  return(.factor_values(scaled * exp(theta[seq_len(size)]) / sqrt(rowSums(scaled^2))))
}

# The covariance matrix of a term from glmmTMB's parameters, and the inverse.
.unstructured_matrix <- function(theta) {
  return(tcrossprod(.factor_matrix(.theta_factor(theta))))
}

.unstructured_theta <- function(covariance) {
  return(.factor_theta(.factor_values(t(chol(covariance)))))
}

# The gradient in the elements of F, in the order of `values`, from the
# gradient in the parameters of the term.
.factor_gradient <- function(theta_gradient, values) {
  lower <- .factor_matrix(values)
  size <- nrow(lower)
  diagonal <- diag(lower)
  by_sd <- theta_gradient[seq_len(size)] / rowSums(lower^2)
  by_ratio <- .factor_matrix(c(rep(0, size), theta_gradient[-seq_len(size)]))
  result <- by_sd * lower + by_ratio / diagonal
  diag(result) <- by_sd * diagonal - rowSums(by_ratio * lower) / diagonal^2
  return(.factor_values(result))
}

# The smallest diagonal element of a factor, in SDs of the scores. It stands
# for zero. At smaller values the likelihood of glmmTMB has rounding errors
# above 1e-6.
.smallest_factor <- 1e-4

# The positions of each random term among the parameters of the fit.
.term_positions <- function(par, terms) {
  theta_index <- which(names(par) == "theta")
  result <- lapply(seq_len(nrow(terms)), function(term) {
    return(theta_index[terms$first[[term]] + seq_len(terms$n_theta[[term]]) - 1])
  })
  return(result)
}

# nlminb() in the Cholesky factors of the random terms, for glmmTMB. In
# glmmTMB's parameters a zero variance and a correlation of 1 lie at infinity,
# where the likelihood is flat and the search can stop too early. In the
# factors they are diagonal elements of zero. The search starts from factors
# of the identity, glmmTMB's starting values.
.nlminb_factors <- function(par, fn, gr, control, terms) {
  term_index <- .term_positions(par, terms)
  start <- par
  lower <- rep(-Inf, length(par))
  for (index in term_index) {
    size <- nrow(.factor_matrix(par[index]))
    start[index] <- rep(c(1, 0), c(size, length(index) - size))
    lower[index[seq_len(size)]] <- .smallest_factor
  }

  to_par <- function(values) {
    result <- values
    for (index in term_index) {
      result[index] <- .factor_theta(values[index])
    }
    return(result)
  }
  objective <- function(values) {
    return(as.numeric(fn(to_par(values))))
  }
  gradient <- function(values) {
    result <- as.vector(gr(to_par(values)))
    for (index in term_index) {
      result[index] <- .factor_gradient(result[index], values[index])
    }
    return(result)
  }
  result <- nlminb(start, objective, gradient, control = control, lower = lower)

  # At a nearly singular matrix the rounding error of the likelihood can keep
  # nlminb() from reporting convergence. A second search then starts from the
  # factors found, with diagonal elements of at least 0.05. The fit has
  # converged when both reach the same likelihood.
  if (result$convergence != 0) {
    inside <- pmax(result$par, ifelse(lower > 0, 0.05, -Inf))
    second <- nlminb(inside, objective, gradient, control = control, lower = lower)
    same_likelihood <- abs(second$objective - result$objective) < 1e-5
    if (second$objective < result$objective) {
      result <- second
    }
    if (same_likelihood) {
      result$convergence <- 0L
      result$message <- "two searches reached the same likelihood"
    }
  }
  result$par <- to_par(result$par)
  return(result)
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
      start = start,
      control = glmmTMB::glmmTMBControl(
        optimizer = .nlminb_factors,
        optCtrl = list(iter.max = 1000, eval.max = 1000),
        optArgs = list(terms = model$terms)
      )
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
# of zero or a singular covariance matrix. A term is at the boundary when the
# negative restricted log-likelihood at one of the singular matrices next to
# its estimate is no larger than that of the fit.
.reml_boundary_terms <- function(fit, model) {
  par <- fit$fit$par
  term_index <- .term_positions(par, model$terms)
  result <- logical(length(term_index))
  for (term in seq_along(term_index)) {
    index <- term_index[[term]]
    for (lower in .singular_factors(.factor_matrix(.theta_factor(par[index])))) {
      at_boundary <- par
      at_boundary[index] <- .factor_theta(.factor_values(lower))
      if (fit$obj$fn(at_boundary) <= fit$fit$objective + 1e-6) {
        result[[term]] <- TRUE
      }
    }
  }
  return(result)
}

# The factors next to F with one diagonal element at zero. For each element,
# the rest of its row is kept, and, after the first row, also rescaled to keep
# the SD of the variable.
.singular_factors <- function(lower) {
  result <- list()
  for (i in seq_len(nrow(lower))) {
    singular <- lower
    singular[i, i] <- .smallest_factor
    result <- c(result, list(singular))
    before <- seq_len(i - 1)
    length_before <- sqrt(sum(lower[i, before]^2))
    if (length_before > 0) {
      singular[i, before] <- lower[i, before] * sqrt(sum(lower[i, ]^2)) / length_before
      result <- c(result, list(singular))
    }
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
