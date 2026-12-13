# The lmer formula: a random intercept for the interaction of the facets of
# each random effect, and the effects of facets fixed in the G study as fixed
# effects.
.lmer_formula <- function(score_column, random_terms, fixed_effects = character(0)) {
  random_terms <- paste0("(1 | ", random_terms, ")")
  right_side <- paste(random_terms, collapse = " + ")
  if (length(fixed_effects) > 0) {
    right_side <- paste(paste(fixed_effects, collapse = " + "), "+", right_side)
  }
  return(as.formula(paste(score_column, "~", right_side)))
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

# lmer by REML for the linear model; for ordinal scores, glmmTMB by maximum
# likelihood; for dichotomous scores, glmmTMB by REML or glmer by maximum
# likelihood, with `n_quadrature` points of adaptive Gauss-Hermite quadrature
# (1 is the Laplace approximation).
.fit_mixed_model <- function(formula, model_data, family, method, n_quadrature) {
  if (family == "ordinal") {
    if (!requireNamespace("glmmTMB", versionCheck = list(op = ">=", version = "1.1.15"),
                          quietly = TRUE)) {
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

.fit_lmer_with_diagnostics <- function(formula, dat_for_lmer, family = "gaussian",
                                       method = "reml", n_quadrature = 1) {
  captured_messages <- character()
  captured_warnings <- character()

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
# differences of `gradient`, or of the deviance when it is NULL.
.observed_information_vcov <- function(estimate, deviance_function, gradient = NULL) {
  hessian <- optimHess(estimate, deviance_function, gradient)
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
# to the variance scale by the delta method.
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

  hessian_result <- try(
    {
      sd_vcov <- .observed_information_vcov(sd_est, reml_sd_devfun)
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
  if (any(is_boundary)) {
    vcov_var[is_boundary, ] <- NA_real_
    vcov_var[, is_boundary] <- NA_real_
  }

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
  if (any(is_boundary)) {
    vcov_var[is_boundary, ] <- NA_real_
    vcov_var[, is_boundary] <- NA_real_
  }

  se_var <- sqrt(diag(vcov_var))
  names(se_var) <- names(vc)

  return(list(vc = vc, se = se_var, vcov = vcov_var, is_boundary = is_boundary,
              parameter_vcov = estimate_vcov))
}

# The random terms of a glmmTMB fit estimated at the zero boundary. glmmTMB
# estimates the log of each SD, and where the likelihood is highest at an SD
# of zero it stops at a small SD. A term with an SD below a tenth of the
# residual SD is at the boundary when the negative log-likelihood with its SD
# at zero is no larger than that of the fit.
.tmb_zero_boundary <- function(fit) {
  parameters <- fit$fit$par
  log_sd_index <- which(names(parameters) == "theta")
  at_boundary <- logical(length(log_sd_index))
  names(at_boundary) <- names(glmmTMB::VarCorr(fit)$cond)
  small <- which(exp(parameters[log_sd_index]) < 0.1 * sqrt(pi^2 / 3))
  for (k in small) {
    at_zero <- parameters
    at_zero[log_sd_index[k]] <- log(1e-10)
    at_boundary[k] <- fit$obj$fn(at_zero) <= fit$fit$objective + 1e-6
  }
  return(at_boundary)
}

# Variance components in squared logits and their covariance from a glmmTMB
# fit: the log-SD block of the inverse Hessian of its criterion, mapped by
# the delta method. SDs at the zero boundary are left out of the Hessian,
# where their cross derivatives with the other parameters are zero. The
# logistic residual pi^2 / 3 has no sampling variance.
.extract_tmb_vc_and_se <- function(fit) {
  parameters <- fit$fit$par
  is_log_sd <- names(parameters) == "theta"
  n_re <- sum(is_log_sd)
  at_boundary <- .tmb_zero_boundary(fit)
  sd_est <- exp(unname(parameters[is_log_sd]))
  sd_est[at_boundary] <- 0
  vc <- c(sd_est^2, pi^2 / 3)
  names(vc) <- c(names(at_boundary), "residual")

  vcov_var <- matrix(
    NA_real_,
    nrow = n_re + 1L,
    ncol = n_re + 1L,
    dimnames = list(names(vc), names(vc))
  )
  estimated <- rep(TRUE, length(parameters))
  estimated[which(is_log_sd)[at_boundary]] <- FALSE
  interior <- which(!at_boundary)

  hessian_result <- try(
    {
      hessian <- optimHess(parameters, fit$obj$fn, fit$obj$gr)
      estimated_vcov <- .invert_information(hessian[estimated, estimated, drop = FALSE])
      log_sd_rows <- is_log_sd[estimated]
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
    if (fit$modelInfo$REML && !any(at_boundary)) {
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
