# The lmer formula: a random intercept for the interaction of the facets of
# each random effect, and the effects of facets fixed in the G study as fixed
# effects.
.lmer_formula <- function(random_terms, fixed_effects) {
  random_terms <- paste0("(1 | ", random_terms, ")")
  right_side <- paste(random_terms, collapse = " + ")
  if (length(fixed_effects) > 0) {
    right_side <- paste(paste(fixed_effects, collapse = " + "), "+", right_side)
  }
  return(as.formula(paste("score ~", right_side)))
}

.build_lmer_fit_diagnostics <- function(fit, captured_messages, captured_warnings) {
  if (inherits(fit, "glmmTMB")) {
    model_function <- "glmmTMB"
    is_singular <- any(.tmb_zero_boundary(fit))
    optimizer <- "nlminb"
    convergence_code <- fit$fit$convergence
  } else {
    model_function <- "lmer"
    if (is(fit, "glmerMod")) {
      model_function <- "glmer"
    }
    is_singular <- lme4::isSingular(fit)
    optimizer <- fit@optinfo$optimizer
    convergence_code <- fit@optinfo$conv$opt
  }
  captured_messages <- unique(trimws(captured_messages))
  captured_warnings <- unique(trimws(captured_warnings))

  has_issue <- is_singular ||
    convergence_code != 0 ||
    length(captured_messages) > 0 ||
    length(captured_warnings) > 0

  return(list(
    model_function = model_function,
    is_singular = is_singular,
    optimizer = optimizer,
    convergence_code = convergence_code,
    lmer_messages = captured_messages,
    lmer_warnings = captured_warnings,
    has_issue = has_issue
  ))
}

# The linear model is fitted by glmmTMB when it has 11 or more variance
# components, or 7 or more with 10,000 or more scores. glmmTMB minimizes the
# REML criterion with its gradient, and lmer without one, so lmer's number of
# evaluations of the criterion grows faster with the number of components,
# and each evaluation takes longer with more scores.
.by_tmb_reml <- function(n_components, n_scores) {
  return(n_components >= 11 || (n_components >= 7 && n_scores >= 10000))
}

# The number of random terms of a model formula.
.n_random_terms <- function(formula) {
  return(sum(grepl("|", attr(terms(formula), "term.labels"), fixed = TRUE)))
}

# glmmTMB at the version the package fits with.
.has_glmmtmb <- function() {
  return(requireNamespace("glmmTMB", versionCheck = list(op = ">=", version = "1.1.15"),
                          quietly = TRUE))
}

# nlminb() in the variances, followed by Newton steps, for glmmTMB's REML
# criterion of the linear model. glmmTMB's parameters are the log SDs, in
# which the gradient goes to zero with an SD, and a search in them can stop
# at a small SD before the minimum. The search in the variances has the lower
# bound `smallest_variance`, which stands for zero. nlminb() stops when the
# criterion changes little, at a gradient near 1e-4. The terms it leaves at
# the zero boundary then take an SD of 1e-10, so the other estimates are
# those of the model without these terms. The Newton steps are in the log SDs
# of the other terms, all with the Hessian from differences of the gradient
# at the point they start from; they end when the largest step is below
# 1e-10, and are kept when they do not raise the criterion. The result holds
# the largest gradient of the criterion in these log SDs at the estimates,
# which is near zero at a minimum.
.nlminb_variances <- function(par, fn, gr, control, smallest_variance) {
  objective <- function(variance) {
    return(as.numeric(fn(log(variance) / 2)))
  }
  gradient <- function(variance) {
    return(as.vector(gr(log(variance) / 2)) / (2 * variance))
  }
  result <- nlminb(
    exp(2 * par), objective, gradient, control = control, lower = smallest_variance
  )
  estimate <- log(result$par) / 2
  names(estimate) <- names(par)

  log_sd_index <- which(names(estimate) == "theta")
  at_boundary <- .tmb_zero_sd(estimate, fn, result$objective, exp(estimate[["betadisp"]]))
  estimate[log_sd_index[at_boundary]] <- log(1e-10)
  free <- rep(TRUE, length(estimate))
  free[log_sd_index[at_boundary]] <- FALSE

  before_steps <- estimate
  objective_before <- as.numeric(fn(estimate))
  hessian <- optimHess(estimate, fn, gr)[free, free, drop = FALSE]
  for (iteration in 1:10) {
    step <- solve(hessian, as.vector(gr(estimate))[free])
    estimate[free] <- estimate[free] - step
    # Steps from a point far from the minimum can leave the range of the
    # criterion; they are then given up, as steps that raise it.
    if (!all(is.finite(step)) || max(abs(step)) < 1e-10) {
      break
    }
  }
  objective_value <- as.numeric(fn(estimate))
  if (!isTRUE(objective_value <= objective_before)) {
    estimate <- before_steps
    objective_value <- objective_before
  }
  result$par <- estimate
  result$objective <- objective_value

  result$largest_gradient <- max(abs(as.vector(gr(estimate))[free]))
  if (result$largest_gradient > 1e-6) {
    warning(
      "The gradient of the REML criterion at the estimates is ",
      signif(result$largest_gradient, 2),
      " in the log SDs; the search may have stopped before the minimum.",
      call. = FALSE
    )
  }
  return(result)
}

# glmmTMB by REML for the linear model, fitted to the scores divided by their
# SD, so that the search and its stopping rules are the same in every unit of
# the scores. The fit holds that SD as the attribute `score_sd`. Every SD
# starts at the square root of 1 over the number of components, which divides
# the variance of the scores equally among them. The smallest variance of the
# search is that of an SD of `.smallest_factor`.
.fit_tmb_reml <- function(formula, model_data, n_random) {
  score_sd <- sd(model_data$score, na.rm = TRUE)
  model_data$score <- model_data$score / score_sd
  start_log_sd <- -log(n_random + 1) / 2
  fit <- glmmTMB::glmmTMB(
    formula,
    data = model_data,
    REML = TRUE,
    se = FALSE,
    start = list(theta = rep(start_log_sd, n_random), betadisp = start_log_sd),
    control = glmmTMB::glmmTMBControl(
      optimizer = .nlminb_variances,
      optCtrl = list(iter.max = 1000, eval.max = 1000),
      optArgs = list(smallest_variance = .smallest_factor^2)
    )
  )
  attr(fit, "score_sd") <- score_sd
  return(fit)
}

# For the linear model, REML by lmer, or by glmmTMB when .by_tmb_reml() holds
# for the model and glmmTMB is installed;
# for ordinal scores, glmmTMB by maximum likelihood; for dichotomous scores,
# glmmTMB by REML or glmer by maximum likelihood, with `n_quadrature` points
# of adaptive Gauss-Hermite quadrature (1 is the Laplace approximation).
.fit_mixed_model <- function(formula, model_data, family, method, n_quadrature) {
  n_random <- .n_random_terms(formula)
  n_scores <- sum(!is.na(model_data$score))
  if (family == "ordinal") {
    if (!.has_glmmtmb()) {
      stop("family = \"ordinal\" needs glmmTMB version 1.1.15 or later.", call. = FALSE)
    }
    fit <- glmmTMB::glmmTMB(formula, data = model_data, family = glmmTMB::ordinal())
  } else if (family == "binomial" && method == "reml") {
    if (!requireNamespace("glmmTMB", quietly = TRUE)) {
      stop("Binomial REML needs glmmTMB; use method = \"ml\" for maximum likelihood.",
           call. = FALSE)
    }
    fit <- glmmTMB::glmmTMB(formula, data = model_data, family = binomial, REML = TRUE)
  } else if (family == "binomial") {
    fit <- lme4::glmer(
      formula,
      data = model_data,
      family = binomial,
      nAGQ = n_quadrature,
      control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
    )
  } else if (.by_tmb_reml(n_random + 1, n_scores) && .has_glmmtmb()) {
    fit <- .fit_tmb_reml(formula, model_data, n_random)
  } else {
    fit <- lme4::lmer(
      formula,
      data = model_data,
      REML = TRUE,
      control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
    )
  }
  return(fit)
}

.fit_lmer_with_diagnostics <- function(formula, dat_for_lmer, family, method,
                                       n_quadrature) {
  captured_messages <- character()
  captured_warnings <- character()

  # The linear model is fitted by lmer when glmmTMB is missing, which takes
  # longer; the message appears before the fit starts.
  n_components <- .n_random_terms(formula) + 1
  n_scores <- sum(!is.na(dat_for_lmer$score))
  if (family == "gaussian" && .by_tmb_reml(n_components, n_scores) && !.has_glmmtmb()) {
    message(
      "REML for this design, with ", n_components, " variance components and ",
      n_scores, " scores, is by lme4::lmer(). With glmmTMB (version 1.1.15 or ",
      "later) installed, it is fitted in less time."
    )
  }

  fit <- withCallingHandlers(
    .fit_mixed_model(formula, dat_for_lmer, family, method, n_quadrature),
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
    diagnostics = .build_lmer_fit_diagnostics(
      fit,
      captured_messages = captured_messages,
      captured_warnings = captured_warnings
    )
  ))
}

.print_lmer_fit_diagnostics <- function(diagnostics) {
  if (!diagnostics$has_issue) {
    return(invisible(NULL))
  }

  cat("\n")
  cat("G-study fit diagnostics:\n")
  cat("  Optimizer: ", diagnostics$optimizer, "\n", sep = "")
  cat("  Convergence code: ", diagnostics$convergence_code, "\n", sep = "")
  cat("  Singular fit: ", diagnostics$is_singular, "\n", sep = "")

  if (length(diagnostics$lmer_messages) > 0) {
    cat("  ", diagnostics$model_function, " messages:\n", sep = "")
    for (message in diagnostics$lmer_messages) {
      cat("    - ", message, "\n", sep = "")
    }
  }

  if (length(diagnostics$lmer_warnings) > 0) {
    cat("  ", diagnostics$model_function, " warnings:\n", sep = "")
    for (warning in diagnostics$lmer_warnings) {
      cat("    - ", warning, "\n", sep = "")
    }
  }

  return(invisible(NULL))
}

# The covariance of the estimates from the observed information: twice the
# inverse Hessian of a deviance at its minimum. The Hessian is computed from
# differences of `gradient` by optimHess(), or, when it is NULL, of the
# deviance by numDeriv::hessian(), whose steps are in proportion to the
# estimates.
.observed_information_vcov <- function(estimate, deviance_function, gradient = NULL) {
  if (is.null(gradient)) {
    hessian <- numDeriv::hessian(deviance_function, estimate)
    dimnames(hessian) <- list(names(estimate), names(estimate))
  } else {
    hessian <- optimHess(estimate, deviance_function, gradient)
  }
  return(2 * .invert_information(hessian))
}

# The inverse of a Hessian at a minimum, which is positive definite there.
.invert_information <- function(hessian) {
  hessian <- (hessian + t(hessian)) / 2
  eigenvalues <- eigen(hessian, symmetric = TRUE, only.values = TRUE)$values
  if (min(eigenvalues) <= 0) {
    stop("the observed information matrix is not positive definite", call. = FALSE)
  }
  if (min(eigenvalues) < max(eigenvalues) * 1e-12) {
    stop("the observed information matrix is numerically singular", call. = FALSE)
  }
  return(solve(hessian))
}

# Variance components and their covariance from an lmer fit. The covariance is
# the inverse observed information of the REML deviance on the SD scale, mapped
# to the variance scale by the delta method. The Hessian is computed in the
# SDs divided by the SD of the scores, which gives the same standard errors,
# relative to the estimates, in every unit of the scores.
.extract_vc_and_se <- function(fit) {
  vc_raw <- as.data.frame(lme4::VarCorr(fit))
  n_re <- nrow(vc_raw) - 1L

  vc <- c(vc_raw$vcov[seq_len(n_re)], sigma(fit)^2)
  names(vc) <- c(vc_raw$grp[seq_len(n_re)], "residual")
  sd_est <- c(vc_raw$sdcor[seq_len(n_re)], sigma(fit))

  # The profiled REML deviance function from lmer(devFunOnly = TRUE). Evaluating
  # it at theta updates the pp and resp objects in its environment, from which
  # the REML deviance with sigma as a free parameter is rebuilt (as in
  # lmerTest's devfun_vp()). Building a new deviance function leaves the fit
  # unchanged.
  profiled_devfun <- lme4::lmer(
    formula(fit),
    data = model.frame(fit),
    REML = TRUE,
    devFunOnly = TRUE
  )
  devfun_env <- environment(profiled_devfun)
  pp <- devfun_env$pp
  resp <- devfun_env$resp
  ld_w <- sum(log(resp$weights))
  n <- nrow(pp$X)
  p <- ncol(pp$X)

  # Every random term is a scalar intercept, so theta_k = sd_k / sigma, in the
  # order of the VarCorr rows.
  reml_sd_devfun <- function(pars) {
    sigma_hat <- pars[length(pars)]
    theta <- pars[seq_len(n_re)] / sigma_hat
    profiled_devfun(theta)

    sigma2_hat <- sigma_hat^2
    pwrss <- resp$wrss() + pp$sqrL(1)

    reml_deviance <- pp$ldL2() + pp$ldRX2() - ld_w +
      pwrss / sigma2_hat +
      (n - p) * log(2 * pi * sigma2_hat)
    return(reml_deviance)
  }

  vcov_var <- matrix(
    NA_real_,
    nrow = length(sd_est),
    ncol = length(sd_est),
    dimnames = list(names(vc), names(vc))
  )

  score_sd <- sd(model.frame(fit)$score)
  standardized_devfun <- function(pars) {
    return(reml_sd_devfun(pars * score_sd))
  }

  hessian_result <- try(
    {
      sd_vcov <- score_sd^2 *
        .observed_information_vcov(sd_est / score_sd, standardized_devfun)
      jacobian <- diag(2 * sd_est)
      jacobian %*% sd_vcov %*% jacobian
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
    vcov_var <- hessian_result
    dimnames(vcov_var) <- list(names(vc), names(vc))
  }

  # At a zero-boundary SD the delta-method Jacobian row is zero, which makes the
  # propagated SE 0; these SEs are set to NA.
  boundary_tol <- 1e-4
  is_boundary <- c(vc_raw$sdcor[seq_len(n_re)] < boundary_tol * sigma(fit), FALSE)
  names(is_boundary) <- names(vc)
  vcov_var[is_boundary, ] <- NA_real_
  vcov_var[, is_boundary] <- NA_real_

  se_var <- sqrt(diag(vcov_var))
  names(se_var) <- names(vc)

  return(list(vc = vc, se = se_var, vcov = vcov_var, is_boundary = is_boundary))
}

# Variance components in squared logits and their covariance from a glmer fit of
# dichotomous scores. The deviance is a function of the SDs of the random
# effects and the fixed effects; the covariance of the SDs is their block
# of the inverse observed information, mapped to the variance scale by the
# delta method. The logistic residual pi^2 / 3 has no sampling variance.
.extract_glmer_vc_and_se <- function(fit) {
  # Every random term is a scalar intercept, so theta_k is its SD.
  sd_est <- lme4::getME(fit, "theta")
  names(sd_est) <- sub(".(Intercept)", "", names(sd_est), fixed = TRUE)
  n_re <- length(sd_est)
  residual <- pi^2 / 3

  vc <- c(sd_est^2, residual = residual)
  estimate <- c(sd_est, lme4::fixef(fit))
  deviance_function <- lme4::glmer(
    formula(fit),
    data = model.frame(fit),
    family = binomial,
    nAGQ = fit@devcomp$dims[["nAGQ"]],
    devFunOnly = TRUE
  )

  vcov_var <- matrix(
    NA_real_,
    nrow = n_re + 1L,
    ncol = n_re + 1L,
    dimnames = list(names(vc), names(vc))
  )

  # The covariance of the SDs and the fixed effects, in that order.
  estimate_vcov <- try(
    .observed_information_vcov(estimate, deviance_function), silent = TRUE
  )

  if (inherits(estimate_vcov, "try-error")) {
    warning(
      "Could not obtain a valid observed-information covariance (",
      conditionMessage(attr(estimate_vcov, "condition")),
      "). Returning NA standard errors.",
      call. = FALSE
    )
    estimate_vcov <- NULL
  } else {
    sd_vcov <- estimate_vcov[seq_len(n_re), seq_len(n_re), drop = FALSE]
    jacobian <- diag(2 * sd_est, nrow = n_re)
    vcov_var[, ] <- 0
    vcov_var[seq_len(n_re), seq_len(n_re)] <- jacobian %*% sd_vcov %*% jacobian
  }

  # As in the linear model, the SE of a component at the zero boundary is NA.
  boundary_tol <- 1e-4
  is_boundary <- c(sd_est < boundary_tol * sqrt(residual), residual = FALSE)
  vcov_var[is_boundary, ] <- NA_real_
  vcov_var[, is_boundary] <- NA_real_

  se_var <- sqrt(diag(vcov_var))
  names(se_var) <- names(vc)

  return(list(vc = vc, se = se_var, vcov = vcov_var, is_boundary = is_boundary,
              parameter_vcov = estimate_vcov))
}

# The residual SD of a glmmTMB fit: estimated for the linear model, and
# the SD of the logistic distribution for dichotomous and ordinal scores.
.tmb_residual_sd <- function(fit) {
  if (fit$modelInfo$family$family == "gaussian") {
    return(exp(fit$fit$par[["betadisp"]]))
  }
  return(sqrt(pi^2 / 3))
}

# The random terms estimated at the zero boundary, from glmmTMB's
# `parameters`, its `criterion` (the negative log-likelihood), and the
# `minimum` it reached. glmmTMB estimates the log of each SD, and where the
# likelihood is highest at an SD of zero it stops at a small SD. A term with
# an SD below a tenth of the residual SD is at the boundary when the
# criterion with its SD at zero is no larger than the minimum.
.tmb_zero_sd <- function(parameters, criterion, minimum, residual_sd) {
  log_sd_index <- which(names(parameters) == "theta")
  at_boundary <- logical(length(log_sd_index))
  small <- which(exp(parameters[log_sd_index]) < 0.1 * residual_sd)
  for (k in small) {
    at_zero <- parameters
    at_zero[log_sd_index[k]] <- log(1e-10)
    at_boundary[k] <- criterion(at_zero) <= minimum + 1e-6
  }
  return(at_boundary)
}

# The random terms of a glmmTMB fit estimated at the zero boundary.
.tmb_zero_boundary <- function(fit) {
  at_boundary <- .tmb_zero_sd(
    fit$fit$par, fit$obj$fn, fit$fit$objective, .tmb_residual_sd(fit)
  )
  names(at_boundary) <- names(glmmTMB::VarCorr(fit)$cond)
  return(at_boundary)
}

# Variance components and their covariance from a glmmTMB fit: the log-SD
# block of the inverse Hessian of its criterion, mapped by the delta method.
# SDs at the zero boundary are left out of the Hessian, where their cross
# derivatives with the other parameters are zero. For the linear model the
# residual SD is one of the estimated SDs, and the estimates of the fit, of
# the scores divided by their SD, are returned to the scale of the scores. For
# dichotomous and ordinal scores the components are in squared logits, and
# the logistic residual pi^2 / 3 has no sampling variance.
.extract_tmb_vc_and_se <- function(fit) {
  parameters <- fit$fit$par
  is_log_sd <- names(parameters) == "theta"
  is_gaussian <- fit$modelInfo$family$family == "gaussian"
  n_re <- sum(is_log_sd)
  at_boundary <- .tmb_zero_boundary(fit)
  sd_est <- exp(unname(parameters[is_log_sd]))
  sd_est[at_boundary] <- 0
  vc <- c(sd_est^2, .tmb_residual_sd(fit)^2)
  names(vc) <- c(names(at_boundary), "residual")

  vcov_var <- matrix(
    NA_real_,
    nrow = n_re + 1L,
    ncol = n_re + 1L,
    dimnames = list(names(vc), names(vc))
  )
  estimated <- rep(TRUE, length(parameters))
  estimated[which(is_log_sd)[at_boundary]] <- FALSE

  # The components with a sampling variance, as positions in `vc`, and their
  # log SDs, as positions in the parameters.
  interior <- which(!at_boundary)
  log_sd_position <- which(is_log_sd)[interior]
  if (is_gaussian) {
    interior <- c(interior, n_re + 1L)
    log_sd_position <- c(log_sd_position, which(names(parameters) == "betadisp"))
  }

  hessian_result <- try(
    {
      hessian <- optimHess(parameters, fit$obj$fn, fit$obj$gr)
      estimated_vcov <- .invert_information(hessian[estimated, estimated, drop = FALSE])
      log_sd_rows <- match(log_sd_position, which(estimated))
      log_sd_vcov <- estimated_vcov[log_sd_rows, log_sd_rows, drop = FALSE]
      jacobian <- diag(2 * vc[interior], nrow = length(interior))
      jacobian %*% log_sd_vcov %*% jacobian
    },
    silent = TRUE
  )

  parameter_vcov <- NULL
  if (inherits(hessian_result, "try-error")) {
    warning(
      "Could not obtain a valid observed-information covariance (",
      conditionMessage(attr(hessian_result, "condition")),
      "). Returning NA standard errors.",
      call. = FALSE
    )
  } else {
    vcov_var[, ] <- 0
    vcov_var[interior, interior] <- hessian_result
    if (!is_gaussian && fit$modelInfo$REML && !any(at_boundary)) {
      # With REML, the covariance of the SDs and the grand mean, in that
      # order. The grand mean is at its mode given the SDs, so its sampling
      # variance is its conditional variance plus the part that follows from
      # the SDs; vcov() returns it with the log SDs.
      full_vcov <- vcov(fit, full = TRUE)
      is_log_sd_row <- grepl("^theta_", rownames(full_vcov))
      row_order <- c(which(is_log_sd_row), which(!is_log_sd_row))
      jacobian <- diag(c(sd_est, rep(1, sum(!is_log_sd_row))))
      parameter_vcov <- jacobian %*% full_vcov[row_order, row_order] %*% jacobian
      parameter_names <- c(names(at_boundary), rownames(full_vcov)[!is_log_sd_row])
      dimnames(parameter_vcov) <- list(parameter_names, parameter_names)
    } else if (fit$modelInfo$family$family == "ordinal" && !any(at_boundary)) {
      # For ordinal scores, the covariance of the SDs, the fixed effects, and
      # the thresholds, in that order. glmmTMB estimates psi, with the
      # probability of a score in category m or lower at an effect of zero as
      # the share of exp(psi_1), ..., exp(psi_m) in their sum with 1, and
      # threshold m is the logit of that probability.
      parameter_kind <- names(parameters)
      psi <- parameters[parameter_kind == "psi"]
      category_share <- exp(c(psi, 0)) / sum(exp(c(psi, 0)))
      cumulative <- cumsum(category_share)[seq_along(psi)]
      threshold_jacobian <- outer(
        seq_along(psi), seq_along(psi),
        function(j, m) {
          return(category_share[m] * ((m <= j) - cumulative[j]) /
                   (cumulative[j] * (1 - cumulative[j])))
        }
      )
      row_order <- c(which(is_log_sd), which(parameter_kind == "beta"),
                     which(parameter_kind == "psi"))
      n_beta <- sum(parameter_kind == "beta")
      jacobian <- diag(c(sd_est, rep(1, n_beta + length(psi))))
      threshold_rows <- n_re + n_beta + seq_along(psi)
      jacobian[threshold_rows, threshold_rows] <- threshold_jacobian
      parameter_vcov <- jacobian %*% estimated_vcov[row_order, row_order] %*% t(jacobian)
      fixed_names <- setdiff(names(glmmTMB::fixef(fit)$cond), "(Intercept)")
      parameter_names <- c(names(at_boundary), fixed_names,
                           names(glmmTMB::family_params(fit)))
      dimnames(parameter_vcov) <- list(parameter_names, parameter_names)
    }
  }

  # As in the linear model, the SE of a component at the zero boundary is NA.
  is_boundary <- c(at_boundary, residual = FALSE)
  vcov_var[is_boundary, ] <- NA_real_
  vcov_var[, is_boundary] <- NA_real_

  if (is_gaussian) {
    score_variance <- attr(fit, "score_sd")^2
    vc <- vc * score_variance
    vcov_var <- vcov_var * score_variance^2
  }

  se_var <- sqrt(diag(vcov_var))
  names(se_var) <- names(vc)

  return(list(vc = vc, se = se_var, vcov = vcov_var, is_boundary = is_boundary,
              parameter_vcov = parameter_vcov))
}

# The families whose components are those of a logistic latent response, with
# pi^2 / 3 as the residual.
.latent_response <- function(family) {
  return(isTRUE(family %in% c("binomial", "ordinal")))
}

# Rename lmer components to G-theory effect names, for example p:r:t to pr:t.
.extract_variance_components <- function(fit, design) {
  if (inherits(fit, "glmmTMB")) {
    raw <- .extract_tmb_vc_and_se(fit)
  } else if (is(fit, "glmerMod")) {
    raw <- .extract_glmer_vc_and_se(fit)
  } else {
    raw <- .extract_vc_and_se(fit)
  }
  effect_names <- c(design$random_effects, design$residual_effect)
  lmer_names <- c(unname(design$lmer_terms[design$random_effects]), "residual")

  boundary_effects <- effect_names[raw$is_boundary[lmer_names]]
  if (length(boundary_effects) > 0) {
    boundary_labels <- vapply(
      boundary_effects, .effect_label, character(1), facet_columns = design$facet_columns
    )
    warning(
      "Variance component(s) estimated at the zero boundary: ",
      paste(boundary_labels, collapse = ", "),
      ". Delta-method standard errors are invalid at the boundary; returning NA.",
      call. = FALSE
    )
  }

  vc <- raw$vc[lmer_names]
  names(vc) <- effect_names

  vc_se <- raw$se[lmer_names]
  names(vc_se) <- effect_names

  vc_vcov <- raw$vcov[lmer_names, lmer_names, drop = FALSE]
  dimnames(vc_vcov) <- list(effect_names, effect_names)

  # The SDs of parameter_vcov take the names of their effects.
  parameter_vcov <- raw$parameter_vcov
  if (!is.null(parameter_vcov)) {
    parameter_names <- rownames(parameter_vcov)
    sd_rows <- parameter_names %in% lmer_names
    parameter_names[sd_rows] <- effect_names[match(parameter_names[sd_rows], lmer_names)]
    dimnames(parameter_vcov) <- list(parameter_names, parameter_names)
  }

  return(list(vc = vc, se = vc_se, vcov = vc_vcov, parameter_vcov = parameter_vcov))
}
