# The defaults of `bayes_options`: arguments of brms::brm(), and the level of
# the credible intervals.
.bayes_defaults <- list(
  chains = 4,
  iter = 4000,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  silent = 2,
  refresh = 0,
  level = 0.95
)

# `bayes_options` added to the defaults, or NULL with another method.
.resolve_bayes_options <- function(bayes_options, method = "bayes") {
  if (method != "bayes") {
    if (!is.null(bayes_options)) {
      stop("bayes_options is for method = \"bayes\".", call. = FALSE)
    }
    return(NULL)
  }
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("method = \"bayes\" needs the brms package.", call. = FALSE)
  }
  if (is.null(bayes_options)) {
    return(.bayes_defaults)
  }
  option_names <- names(bayes_options)
  valid_names <- setdiff(
    union(names(formals(brms::brm)), names(.bayes_defaults)),
    c("formula", "data", "family", "...")
  )
  if (!is.list(bayes_options) || is.null(option_names) ||
      !all(option_names %in% valid_names)) {
    stop(
      "bayes_options must be a named list of level and arguments of brms::brm() ",
      "other than formula, data, and family, such as list(iter = 2000, seed = 1).",
      .case_note(option_names, valid_names),
      call. = FALSE
    )
  }
  if (!is.null(bayes_options$prior) && !inherits(bayes_options$prior, "brmsprior")) {
    stop("The prior in bayes_options must be made with brms::set_prior().", call. = FALSE)
  }
  result <- modifyList(.bayes_defaults, bayes_options)
  level <- result$level
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    stop("The level in bayes_options must be a number between 0 and 1.", call. = FALSE)
  }
  return(result)
}

# The Student-t prior with 3 degrees of freedom and scale `score_sd` of a
# standard deviation, which brms truncates at zero.
.sd_prior <- function(score_sd) {
  return(paste0("student_t(3, 0, ", signif(score_sd, 4), ")"))
}

# The default priors with those of the user. A prior that the user gives for a
# whole class, such as "sd", replaces the default of that class, for the same
# variable in a multivariate study; one for a single random effect is added.
.add_user_prior <- function(default_prior, user_prior) {
  if (is.null(user_prior)) {
    return(default_prior)
  }
  is_whole_class <- !nzchar(user_prior$group) & !nzchar(user_prior$coef)
  user_class <- paste(user_prior$class, user_prior$resp)[is_whole_class]
  is_replaced <- paste(default_prior$class, default_prior$resp) %in% user_class
  return(c(default_prior[!is_replaced, ], user_prior))
}

# The priors of a univariate study. The components of dichotomous and ordinal
# scores are in squared logits, so their scale is the SD of the logistic
# residual, which is a constant and has no prior. With `has_fixed`, their fixed
# effects have a normal prior: when the scores of a fixed condition are all in
# the lowest or all in the highest category, the likelihood does not fall as
# its logit grows without bound, and a flat prior would leave the posterior
# improper.
.brms_prior <- function(user_prior, score_sd, family = "gaussian", has_fixed = FALSE) {
  if (.latent_response(family)) {
    default_prior <- brms::set_prior(.sd_prior(sqrt(pi^2 / 3)), class = "sd")
    if (has_fixed) {
      default_prior <- c(
        default_prior, brms::set_prior("normal(0, 2.5)", class = "b")
      )
    }
    return(.add_user_prior(default_prior, user_prior))
  }
  distribution <- .sd_prior(score_sd)
  default_prior <- c(
    brms::set_prior(distribution, class = "sd"),
    brms::set_prior(distribution, class = "sigma")
  )
  return(.add_user_prior(default_prior, user_prior))
}

# Stop unless scores with the standard deviation `score_sd` can be fitted.
.check_score_sd <- function(score_sd) {
  if (any(!is.finite(score_sd) | score_sd == 0)) {
    stop("method = \"bayes\" needs finite scores that are not all equal.", call. = FALSE)
  }
  return(invisible(NULL))
}

# The data of a brms model in which each cell of the random effects in `terms`,
# such as "p:h", is a level of its own. brms names the levels of an interaction
# by joining those of its facets with "_", so level "1_1" of p with "1" of h
# and level "1" of p with "1_1" of h would be one level. The levels of such
# facets are replaced by their numbers.
.distinct_brms_levels <- function(model_data, terms) {
  for (term in terms) {
    facets <- strsplit(term, ":", fixed = TRUE)[[1]]
    cells <- unique(model_data[facets])
    joined_names <- do.call(paste, c(unname(as.list(cells)), sep = "_"))
    if (anyDuplicated(joined_names) > 0) {
      model_data[facets] <- lapply(
        model_data[facets], function(levels_of_facet) factor(as.integer(levels_of_facet))
      )
    }
  }
  return(model_data)
}

# Contrasts of `n` levels with orthonormal columns, each of which sums to zero.
.orthonormal_contrasts <- function(n) {
  result <- contr.helmert(n)
  return(sweep(result, 2, sqrt(colSums(result^2)), "/"))
}

# The brms family of each family of scores.
.brms_family <- function(family) {
  result <- switch(
    family,
    gaussian = gaussian(),
    binomial = brms::bernoulli("logit"),
    ordinal = brms::cumulative("logit")
  )
  return(result)
}

# The model of the likelihood methods fitted by Markov chain Monte Carlo.
# `terms` holds the terms of its random effects, `bayes_options` is the result
# of .resolve_bayes_options(), and `fixed_columns` names the facets fixed in the
# G study. For dichotomous and ordinal scores these have orthonormal contrasts,
# with which independent normal priors of the coefficients give every level the
# same prior; with treatment contrasts the first level would have another.
.fit_brms <- function(formula, model_data, terms, bayes_options, family = "gaussian",
                      fixed_columns = character(0)) {
  model_data <- model_data[!is.na(model_data$score), ]
  model_data <- .distinct_brms_levels(model_data, terms)
  if (.latent_response(family)) {
    for (column in fixed_columns) {
      contrasts(model_data[[column]]) <- .orthonormal_contrasts(
        nlevels(model_data[[column]])
      )
    }
  }
  # The scores of an ordered factor are its category numbers here.
  score_sd <- sd(as.numeric(model_data$score))
  .check_score_sd(score_sd)
  prior <- .brms_prior(bayes_options$prior, score_sd, family, length(fixed_columns) > 0)
  return(.sample_brms(
    formula, model_data, prior, bayes_options, "^sd_|^sigma$", .brms_family(family)
  ))
}

# A brms model fitted by Markov chain Monte Carlo, with its diagnostics. R-hat
# and the effective sample size are those of the parameters whose names match
# `parameter_pattern`.
.sample_brms <- function(formula, model_data, prior, bayes_options, parameter_pattern,
                         family = gaussian()) {
  brm_arguments <- bayes_options[names(bayes_options) != "level"]
  brm_arguments$formula <- formula
  brm_arguments$data <- model_data
  brm_arguments$family <- family
  brm_arguments$prior <- prior

  captured_warnings <- character()
  fit <- withCallingHandlers(
    do.call(brms::brm, brm_arguments),
    warning = function(warning_condition) {
      captured_warnings <<- c(captured_warnings, conditionMessage(warning_condition))
      invokeRestart("muffleWarning")
    }
  )

  parameters <- grep(parameter_pattern, brms::variables(fit), value = TRUE)
  n_draws <- brms::ndraws(fit)
  sampler <- brms::nuts_params(fit)
  diagnostics <- list(
    n_draws = n_draws,
    max_rhat = max(brms::rhat(fit, pars = parameters)),
    min_ess = min(brms::neff_ratio(fit, pars = parameters)) * n_draws,
    n_divergent = sum(sampler$Value[sampler$Parameter == "divergent__"]),
    brms_warnings = unique(trimws(captured_warnings))
  )
  return(list(fit = fit, diagnostics = diagnostics))
}

# Posterior draws of the variance components, one column per effect: the
# squares of the standard deviations that brms samples. brms names them by the
# terms of the model formula, such as sd_p:r:t__Intercept for pr:t. The
# residual of dichotomous and ordinal scores is pi^2 / 3 in every draw.
.variance_component_draws <- function(fit, design, family = "gaussian") {
  terms <- unname(design$lmer_terms[design$random_effects])
  brms_names <- paste0("sd_", terms, "__Intercept")
  if (!.latent_response(family)) {
    brms_names <- c(brms_names, "sigma")
  }
  sd_draws <- as.matrix(fit, variable = brms_names)[, brms_names, drop = FALSE]
  result <- sd_draws^2
  if (.latent_response(family)) {
    result <- cbind(result, pi^2 / 3)
  }
  dimnames(result) <- list(NULL, c(design$random_effects, design$residual_effect))
  return(result)
}

# The number of levels of each effect of a univariate study, NA for the
# residual.
.n_effect_levels <- function(fit, design) {
  terms <- design$lmer_terms[design$random_effects]
  result <- c(unlist(brms::ngrps(fit))[terms], NA)
  names(result) <- c(design$random_effects, design$residual_effect)
  return(result)
}

# Whether each effect of a univariate study has no posterior SD: an effect with
# 2 levels (see .uses_two_levels()). For dichotomous and ordinal scores, a
# level whose scores are all in the lowest or all in the highest category is
# not counted: its likelihood does not fall as its effect grows without
# bound, so it leaves the tail of the likelihood of the SD as it is without
# this level.
.has_two_levels <- function(fit, design, family) {
  if (!.latent_response(family)) {
    n_levels <- .n_effect_levels(fit, design)
    return(!is.na(n_levels) & n_levels <= 2)
  }
  model_data <- fit$data
  category <- as.integer(factor(model_data$score))
  effects <- c(design$random_effects, design$residual_effect)
  result <- rep(FALSE, length(effects))
  names(result) <- effects
  for (effect in design$random_effects) {
    facets <- strsplit(design$lmer_terms[[effect]], ":", fixed = TRUE)[[1]]
    cells <- .cell_index(model_data[facets])
    all_lowest <- tapply(category == 1, cells, all)
    all_highest <- tapply(category == max(category), cells, all)
    result[[effect]] <- sum(!all_lowest & !all_highest) <= 2
  }
  return(result)
}

# The effects with fewer than 5 levels, with their numbers of levels: the
# data say little about these variances, so their estimates depend on the
# priors.
.few_levels <- function(n_levels, effect_labels) {
  has_few <- !is.na(n_levels) & n_levels < 5
  return(paste0(effect_labels[has_few], " (", n_levels[has_few], ")", recycle0 = TRUE))
}

# Posterior draws of the fixed part of the logit models: `logit` has a column
# for each cell of the facets fixed in the G study, a row of `cells`, or one
# column without them, with the logit at random effects of zero; `thresholds`
# has a column for each threshold. As in .eap_reliability(), the threshold of
# dichotomous scores is zero, and the location of ordinal scores is in the
# thresholds. `observed_design` holds the levels of the data in the rows of
# the fit, whose own levels can be numbers (see .distinct_brms_levels()).
.fixed_part_draws <- function(fit, design, fixed_facets, family, observed_design) {
  first_scores <- 1
  if (length(fixed_facets) > 0) {
    first_scores <- which(!duplicated(observed_design[fixed_facets]))
  }
  logit <- unname(brms::posterior_linpred(
    fit, newdata = fit$data[first_scores, , drop = FALSE], re_formula = NA
  ))
  thresholds <- matrix(0, nrow(logit), 1)
  if (family == "ordinal") {
    thresholds <- unname(as.matrix(fit, variable = "^b_Intercept\\[", regex = TRUE))
  }
  return(list(
    logit = logit, thresholds = thresholds,
    cells = observed_design[first_scores, fixed_facets, drop = FALSE]
  ))
}

# The priors of a fit, as brms used them.
.brms_prior_table <- function(fit) {
  result <- as.data.frame(brms::prior_summary(fit))
  result <- result[nzchar(result$prior), c("prior", "class", "coef", "group")]
  rownames(result) <- NULL
  return(result)
}

# The posterior median of each column of a matrix of draws.
.draw_medians <- function(draws) {
  return(apply(draws, 2, median))
}

# The bounds of the equal-tailed credible interval of each column of a matrix
# of draws.
.draw_intervals <- function(draws, level) {
  tail_probability <- (1 - level) / 2
  probabilities <- c(tail_probability, 1 - tail_probability)
  bounds <- vapply(seq_len(ncol(draws)), function(k) {
    values <- draws[, k]
    # A zero error variance leaves its correlations and shares undefined.
    if (all(is.na(values))) {
      return(c(NA_real_, NA_real_))
    }
    return(quantile(values, probs = probabilities, names = FALSE))
  }, numeric(2))
  result <- data.frame(lower = bounds[1, ], upper = bounds[2, ])
  return(result)
}

# Add the bounds of the credible intervals to a table of estimates. The first
# column of the table names the columns of `draws`; a row without draws has NA.
.add_intervals <- function(table, draws, level) {
  intervals <- .draw_intervals(draws, level)
  columns <- match(table[[1]], colnames(draws))
  table$lower <- intervals$lower[columns]
  table$upper <- intervals$upper[columns]
  return(table)
}

# The posterior SD of a component is not reported for an effect with 2
# levels. The density of the SD s of an effect with n levels falls as s^-4 in
# the half Student-t prior and, with a flat prior of the mean, as s^-(n - 1)
# in the likelihood, so with n = 2 the posterior variance of s^2 is infinite.
# The Student-t prior that brms gives the grand mean of a univariate study
# makes the likelihood fall as s^-n in the far tail. The posterior variance is
# then finite, but its estimate from the draws has infinite sampling variance.
#
# Row r of `weights` holds the coefficients of a quantity in the G-study
# components, and the quantity has no posterior SD when it uses a component
# marked in `has_two_levels`.
.uses_two_levels <- function(weights, has_two_levels) {
  return(as.vector((weights != 0) %*% has_two_levels) > 0)
}

# The covariance matrix of posterior draws, NA for the columns in `without_sd`.
.draw_vcov <- function(draws, without_sd) {
  result <- cov(draws)
  result[without_sd, ] <- NA_real_
  result[, without_sd] <- NA_real_
  return(result)
}

# Posterior medians, SDs, and credible intervals: a row for each column of a
# matrix of draws, with an NA SD for the columns in `without_sd`.
.draw_table <- function(draws, level, without_sd) {
  result <- data.frame(
    estimate = .draw_medians(draws),
    standard_error = ifelse(without_sd, NA_real_, apply(draws, 2, sd)),
    .draw_intervals(draws, level)
  )
  rownames(result) <- NULL
  return(result)
}

# Whether tau, delta, Delta, G, and Phi have no posterior SD. The first three
# are linear in the mean-score components, with the coefficients in `weights`,
# and `without_sd` marks the components without one. G and Phi are between 0
# and 1, so they always have one.
.coefficients_without_sd <- function(weights, without_sd) {
  variances <- weights[c("tau", "delta", "Delta"), , drop = FALSE]
  return(c(.uses_two_levels(variances, without_sd), FALSE, FALSE))
}

.print_few_levels <- function(few_levels) {
  if (length(few_levels) > 0) {
    cat("Effects with fewer than 5 levels, whose estimates depend on the priors: ",
        paste(few_levels, collapse = ", "), "\n", sep = "")
  }
  return(invisible(NULL))
}

.print_posterior_note <- function(level) {
  cat("Estimates are posterior medians and standard errors posterior standard\n")
  cat("deviations, with ", 100 * level, "% equal-tailed credible intervals.\n", sep = "")
  return(invisible(NULL))
}

.print_brms_fit_diagnostics <- function(diagnostics, parameters = "standard deviations") {
  summary_text <- paste0(
    "Sampling of the ", parameters, ": ", diagnostics$n_draws, " draws, largest R-hat ",
    format(round(diagnostics$max_rhat, 3), nsmall = 3), ", smallest effective ",
    "sample size ", round(diagnostics$min_ess), ", divergent transitions ",
    diagnostics$n_divergent
  )
  cat(strwrap(summary_text, width = 80), sep = "\n")
  if (length(diagnostics$brms_warnings) > 0) {
    cat("brms warnings:\n")
    cat(paste0("  - ", gsub("\n", "\n    ", diagnostics$brms_warnings)), sep = "\n")
  }
  return(invisible(NULL))
}
