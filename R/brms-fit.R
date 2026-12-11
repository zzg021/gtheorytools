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

# `bayes_options` added to the defaults.
.resolve_bayes_options <- function(bayes_options) {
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

# The priors of the standard deviations: Student-t with 3 degrees of freedom
# and scale `score_sd`, which brms truncates at zero. A prior that the user
# gives for a whole class, "sd" or "sigma", replaces the default of that
# class; one for a single random effect is added to the defaults.
.brms_prior <- function(user_prior, score_sd) {
  distribution <- paste0("student_t(3, 0, ", signif(score_sd, 4), ")")
  result <- c(
    brms::set_prior(distribution, class = "sd"),
    brms::set_prior(distribution, class = "sigma")
  )
  if (is.null(user_prior)) {
    return(result)
  }
  is_whole_class <- !nzchar(user_prior$group) & !nzchar(user_prior$coef)
  is_replaced <- result$class %in% user_prior$class[is_whole_class]
  return(c(result[!is_replaced, ], user_prior))
}

# The model of method = "reml" fitted by Markov chain Monte Carlo.
# `bayes_options` is the result of .resolve_bayes_options().
.fit_brms <- function(formula, model_data, bayes_options) {
  model_data <- model_data[!is.na(model_data$score), ]
  score_sd <- sd(model_data$score)
  if (!is.finite(score_sd) || score_sd == 0) {
    stop("method = \"bayes\" needs finite scores that are not all equal.", call. = FALSE)
  }
  brm_arguments <- bayes_options[names(bayes_options) != "level"]
  brm_arguments$formula <- formula
  brm_arguments$data <- model_data
  brm_arguments$family <- gaussian()
  brm_arguments$prior <- .brms_prior(bayes_options$prior, score_sd)

  captured_warnings <- character()
  fit <- withCallingHandlers(
    do.call(brms::brm, brm_arguments),
    warning = function(warning_condition) {
      captured_warnings <<- c(captured_warnings, conditionMessage(warning_condition))
      invokeRestart("muffleWarning")
    }
  )

  # R-hat and the effective sample size are those of the standard deviations.
  parameters <- grep("^sd_|^sigma$", brms::variables(fit), value = TRUE)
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
# terms of the model formula, such as sd_p:r:t__Intercept for pr:t.
.variance_component_draws <- function(fit, design) {
  terms <- unname(design$lmer_terms[design$random_effects])
  brms_names <- c(paste0("sd_", terms, "__Intercept"), "sigma")
  sd_draws <- as.matrix(fit, variable = brms_names)[, brms_names, drop = FALSE]
  result <- sd_draws^2
  dimnames(result) <- list(NULL, c(design$random_effects, design$residual_effect))
  return(result)
}

# The random effects with fewer than 5 levels, with their numbers of levels:
# the data say little about these variances, so their estimates depend on the
# priors.
.few_levels <- function(fit, design) {
  terms <- design$lmer_terms[design$random_effects]
  n_levels <- unlist(brms::ngrps(fit))[terms]
  labels <- vapply(
    design$random_effects, .effect_label, character(1), facet_columns = design$facet_columns
  )
  has_few <- n_levels < 5
  return(paste0(labels[has_few], " (", n_levels[has_few], ")", recycle0 = TRUE))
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

# Add the bounds of the equal-tailed credible intervals to a table of
# estimates. The first column of the table names the columns of `draws`; a row
# without draws has NA.
.add_intervals <- function(table, draws, level) {
  tail_probability <- (1 - level) / 2
  columns <- match(table[[1]], colnames(draws))
  table$lower <- unname(apply(draws, 2, quantile, probs = tail_probability))[columns]
  table$upper <- unname(apply(draws, 2, quantile, probs = 1 - tail_probability))[columns]
  return(table)
}

.print_posterior_note <- function(level) {
  cat("Estimates are posterior medians and standard errors posterior standard\n")
  cat("deviations, with ", 100 * level, "% equal-tailed credible intervals.\n", sep = "")
  return(invisible(NULL))
}

.print_brms_fit_diagnostics <- function(diagnostics) {
  cat(
    "Sampling of the standard deviations: ", diagnostics$n_draws, " draws, largest R-hat ",
    format(round(diagnostics$max_rhat, 3), nsmall = 3), ", smallest effective\n",
    "sample size ", round(diagnostics$min_ess), ", divergent transitions ",
    diagnostics$n_divergent, "\n",
    sep = ""
  )
  if (length(diagnostics$brms_warnings) > 0) {
    cat("brms warnings:\n")
    cat(paste0("  - ", gsub("\n", "\n    ", diagnostics$brms_warnings)), sep = "\n")
  }
  return(invisible(NULL))
}
