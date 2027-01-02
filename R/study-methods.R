#' Summaries, Estimates, and Intervals of G and D Studies
#'
#' Use `summary()` for a detailed report and `as.data.frame()` for the main
#' results table. `coef()` extracts estimates, `vcov()` their covariance
#' matrix for a G study, and `confint()` intervals for components or
#' reliability coefficients.
#'
#' @section Estimates:
#' For a G study `coef()` returns the reported variance components and, with
#' `variables`, covariance components. Names such as `"p[1,2]"` identify the
#' effect and the two variables. For a D study it returns tau, the error
#' variances delta and Delta, G, Phi, and EAP reliability when available.
#' With `variables` these are for the composite.
#'
#' @section Intervals of variance components:
#' For continuous scores and balanced data, `confint()` gives Satterthwaite
#' intervals (Brennan, 2001, Sec. 6.2.2),
#' \deqn{\left(\frac{\nu \hat\sigma^2}{\chi^2_U(\nu)},
#'   \frac{\nu \hat\sigma^2}{\chi^2_L(\nu)}\right),}
#' where \eqn{\chi^2_U(\nu)} and \eqn{\chi^2_L(\nu)} are the upper and lower
#' percentile points of a chi-square with \eqn{\nu} degrees of freedom. By
#' ANOVA, \eqn{\nu} comes from the mean squares and their degrees of freedom
#' (Eq. 6.18). By REML, it is twice the squared ratio of the estimate to its
#' standard error (Eq. 6.19). Applying this formula to jackknife standard
#' errors is an extension whose coverage has not been studied.
#'
#' The intervals assume normal effects and can be wide for facets with few
#' conditions. A zero estimate has `NA` limits. With `variables`, only the
#' variances have Satterthwaite intervals.
#'
#' @section Intervals of reliability coefficients:
#' The intervals for G, Phi, and the EAP reliability are the estimate plus and
#' minus a normal quantile times its standard error, within 0 and 1, as in
#' [plot.d_study_comparison_general()].
#'
#' @section Bayesian and planned studies:
#' With `method = "bayes"`, `confint()` gives equal-tailed credible intervals
#' for all families and designs, including covariance components. The fixed
#' logistic residual \eqn{\pi^2/3} has `NA` limits.
#'
#' [plan_g_study()] and its D studies give expected standard errors.
#' `confint()` is unavailable because the components are assumed.
#'
#' @param object,x For `summary()` and `as.data.frame()`, a result of any
#'   function for G and D studies. For `coef()` and `confint()`, a G or D study,
#'   and for `vcov()` a G study.
#' @param parm Names or positions in `coef(object)`. By default, return all
#'   available intervals.
#' @param level The level of the intervals. In `summary()`, `NULL` gives .95,
#'   or the level of a G study with `method = "bayes"`.
#' @param row.names,optional,... Passed to [as.data.frame()] for the table, and
#'   otherwise unused.
#'
#' @returns `coef()` returns a named vector, `vcov()` a matrix, and `confint()` a
#'   matrix with the lower and upper limits as columns. `as.data.frame()`
#'   returns the variance components of a G study, the coefficients of a D
#'   study (with `variables`, those of the composite and of each variable), the
#'   D studies of a comparison or a selection, or the persons of
#'   [conditional_sem()].
#'
#'   `summary()` returns the result with additional output.
#'   \itemize{
#'     \item For a G study, model diagnostics and each variance as a percent
#'       of the sum of the reported variances. `variance_components` includes
#'       the percentages and any available intervals.
#'     \item For a D study, component tables and sizes of equal error when
#'       available. Univariate studies include error SDs and ratios.
#'     \item For compared or selected D studies, coefficient standard errors
#'       (posterior SDs with `method = "bayes"`) and, with `variables`,
#'       the coefficients of each variable in `variable_scenarios`.
#'     \item For conditional standard errors of measurement, their
#'       distribution over persons, in `distribution`.
#'   }
#'
#' @references
#' Brennan, R. L. (2001). *Generalizability theory*. Springer.
#'
#' @examples
#' g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", method = "anova")
#' summary(g)
#' coef(g)
#' confint(g, level = 0.80)
#'
#' d <- d_study_general(
#'   g, object_of_measurement = "p",
#'   universe_sizes = c(r = Inf, t = Inf), d_sizes = c(r = 4, t = 6)
#' )
#' d
#' summary(d)
#' confint(d)
#' as.data.frame(d)
#'
#' @name study_methods
NULL

# Estimates ------------------------------------------------------------------

#' @rdname study_methods
#' @export
coef.g_study_general <- function(object, ...) {
  effects <- names(object$variance_component)
  table <- object$variance_components
  result <- table$variance_estimate[match(effects, table$effect)]
  names(result) <- effects
  return(result)
}

#' @rdname study_methods
#' @export
coef.g_study <- coef.g_study_general

#' @rdname study_methods
#' @export
coef.g_study_multivariate <- function(object, ...) {
  result <- object$variance_components$estimate
  names(result) <- .element_names(object)
  return(result)
}

#' @rdname study_methods
#' @export
coef.d_study_general <- function(object, ...) {
  return(.named_estimates(object$coefficient_results))
}

#' @rdname study_methods
#' @export
coef.d_study <- coef.d_study_general

#' @rdname study_methods
#' @export
coef.d_study_multivariate <- function(object, ...) {
  return(.named_estimates(object$composite_results))
}

.named_estimates <- function(table) {
  result <- table$estimate
  names(result) <- table$quantity
  return(result)
}

.element_names <- function(g) {
  table <- g$variance_components
  return(paste0(table$effect, "[", table$variable_1, ",", table$variable_2, "]"))
}

# Covariance matrices --------------------------------------------------------

#' @rdname study_methods
#' @export
vcov.g_study_general <- function(object, ...) {
  if (length(object$fixed_facets) == 0L) {
    return(object$variance_component_vcov)
  }
  return(.reported_components(object)$vcov)
}

#' @rdname study_methods
#' @export
vcov.g_study <- function(object, ...) {
  effect_map <- .keyword_design(object$g_design)$effects
  return(.rename_effect_matrix(vcov(object$general), effect_map))
}

#' @rdname study_methods
#' @export
vcov.g_study_multivariate <- function(object, ...) {
  result <- object$estimate_vcov
  elements <- .element_names(object)
  dimnames(result) <- list(elements, elements)
  return(result)
}

# The reported components as linear combinations of the fitted ones, which
# differ with fixed facets (Brennan 2001, Eq. 3.34).
.reported_components <- function(g) {
  fitted <- list(vc = g$variance_component, vcov = g$variance_component_vcov)
  constant_effect <- NULL
  if (.latent_response(g$family)) {
    constant_effect <- names(fitted$vc)[length(fitted$vc)]
  }
  return(.mixed_model_components(
    fitted, g$fixed_facets, g$sample_sizes, constant_effect
  ))
}

# Intervals ------------------------------------------------------------------

#' @rdname study_methods
#' @export
confint.g_study_general <- function(object, parm, level = 0.95, ...) {
  .check_intervals(object, level)
  estimates <- coef(object)
  if (object$method == "bayes") {
    draws <- object$variance_component_draws
    if (length(object$fixed_facets) > 0L) {
      draws <- draws %*% t(.reported_components(object)$weights)
    }
    intervals <- .draw_intervals(draws, level)
    if (.latent_response(object$family)) {
      intervals[nrow(intervals), ] <- NA_real_
    }
  } else {
    intervals <- .satterthwaite_intervals(estimates, .component_df(object), level)
  }
  return(.interval_matrix(intervals, names(estimates), parm, level))
}

#' @rdname study_methods
#' @export
confint.g_study <- function(object, parm, level = 0.95, ...) {
  effect_map <- .keyword_design(object$g_design)$effects
  intervals <- confint(object$general, level = level)
  intervals <- intervals[.reported_order(rownames(intervals), effect_map), , drop = FALSE]
  return(.interval_matrix(intervals, names(coef(object)), parm, level))
}

#' @rdname study_methods
#' @export
confint.g_study_multivariate <- function(object, parm, level = 0.95, ...) {
  .check_intervals(object, level)
  estimates <- coef(object)
  if (object$method == "bayes") {
    intervals <- .draw_intervals(object$variance_component_draws, level)
    return(.interval_matrix(intervals, names(estimates), parm, level))
  }
  is_variance <- object$estimate_index$j == object$estimate_index$k
  if (object$method == "anova") {
    df <- .satterthwaite_df(
      object$statistic_weights, object$statistics$value, object$statistics$df
    )
  } else {
    table <- object$variance_components
    df <- 2 * (table$estimate / table$standard_error)^2
  }
  intervals <- .satterthwaite_intervals(
    estimates[is_variance], df[is_variance], level
  )
  return(.interval_matrix(intervals, names(estimates), parm, level, is_variance))
}

#' @rdname study_methods
#' @export
confint.d_study_general <- function(object, parm, level = 0.95, ...) {
  return(.coefficient_intervals(object, object$coefficient_results, parm, level))
}

#' @rdname study_methods
#' @export
confint.d_study <- confint.d_study_general

#' @rdname study_methods
#' @export
confint.d_study_multivariate <- function(object, parm, level = 0.95, ...) {
  return(.coefficient_intervals(object, object$composite_results, parm, level))
}

.has_component_intervals <- function(g) {
  return(g$method == "bayes" ||
    (g$balanced && !.latent_response(g$family) && !identical(g$source, "assumed")))
}

.check_intervals <- function(object, level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("level must be a number between 0 and 1.", call. = FALSE)
  }
  if (identical(object$source, "assumed")) {
    stop("Confidence intervals are unavailable for assumed components.", call. = FALSE)
  }
  if (inherits(object, c("g_study_general", "g_study_multivariate")) &&
      !.has_component_intervals(object)) {
    stop(
      "Intervals of variance components need complete, balanced data and ",
      "family = \"gaussian\", or a G study with method = \"bayes\".",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# Brennan (2001, Eqs. 6.18 and 6.19). ANOVA SEs use df + 2, but Eq. 6.18 uses df.
.component_df <- function(g) {
  if (g$method == "anova" && is.null(g$jackknife)) {
    ms_weights <- solve(g$ems_coefficients)
    if (length(g$fixed_facets) > 0L) {
      weights <- .reported_components(g)$weights
      ms_weights <- weights %*% ms_weights[colnames(weights), , drop = FALSE]
    }
    return(.satterthwaite_df(ms_weights, g$anova_table$mean_square, g$anova_table$df))
  }
  table <- g$variance_components
  ratio <- table$variance_estimate / table$standard_error
  return(2 * ratio[match(names(g$variance_component), table$effect)]^2)
}

.satterthwaite_df <- function(ms_weights, mean_squares, df) {
  estimates <- as.vector(ms_weights %*% mean_squares)
  return(estimates^2 / as.vector(ms_weights^2 %*% (mean_squares^2 / df)))
}

# Brennan (2001, Eq. 6.17). Zero estimates have no interval.
.satterthwaite_intervals <- function(estimates, df, level) {
  df[!is.na(estimates) & estimates <= 0] <- NA_real_
  tail_probability <- (1 - level) / 2
  return(data.frame(
    lower = df * estimates / qchisq(1 - tail_probability, df),
    upper = df * estimates / qchisq(tail_probability, df)
  ))
}

.normal_intervals <- function(estimate, standard_error, level = 0.95, largest = 1) {
  half_width <- qnorm(1 - (1 - level) / 2) * standard_error
  return(data.frame(
    lower = pmax(estimate - half_width, 0),
    upper = pmin(estimate + half_width, largest)
  ))
}

.coefficient_intervals <- function(object, table, parm, level) {
  .check_intervals(object, level)
  draws <- object$coefficient_draws
  quantities <- table$quantity
  available <- quantities %in% c("G", "Phi", "EAP")
  table <- table[available, ]
  if (is.null(draws)) {
    intervals <- .normal_intervals(table$estimate, table$standard_error, level)
  } else {
    # Ordinal EAP uses a subset of the posterior draws.
    intervals <- .draw_intervals(draws[, table$quantity, drop = FALSE], level, na_rm = TRUE)
  }
  return(.interval_matrix(intervals, quantities, parm, level, available))
}

.interval_matrix <- function(intervals, parameters, parm, level, available = TRUE) {
  percents <- 100 * c((1 - level) / 2, 1 - (1 - level) / 2)
  result <- as.matrix(intervals)
  rownames(result) <- parameters[available]
  colnames(result) <- paste(format(percents, trim = TRUE, digits = 3), "%")
  if (!missing(parm)) {
    if (is.numeric(parm)) {
      parm <- parameters[parm]
    }
    if (!all(parm %in% rownames(result))) {
      stop("Intervals are available for ", paste(rownames(result), collapse = ", "),
           ".", call. = FALSE)
    }
    result <- result[parm, , drop = FALSE]
  }
  return(result)
}

# Summaries ------------------------------------------------------------------

#' @rdname study_methods
#' @export
summary.g_study_general <- function(object, level = NULL, ...) {
  table <- object$variance_components
  table$percent <- 100 * table$variance_estimate / sum(table$variance_estimate, na.rm = TRUE)
  columns <- c("effect", "effect_label", "variance_estimate", "percent")
  table <- table[c(columns, setdiff(names(table), columns))]
  result <- .add_summary_intervals(object, table, table$effect, level)
  class(result) <- c("summary.g_study", class(object))
  return(result)
}

#' @rdname study_methods
#' @export
summary.g_study <- summary.g_study_general

#' @rdname study_methods
#' @export
summary.g_study_multivariate <- function(object, level = NULL, ...) {
  table <- object$variance_components
  is_variance <- object$estimate_index$j == object$estimate_index$k
  variances <- table$estimate[is_variance]
  totals <- tapply(variances, table$variable_1[is_variance], sum)
  table$percent <- NA_real_
  table$percent[is_variance] <- 100 * variances / totals[table$variable_1[is_variance]]
  result <- .add_summary_intervals(object, table, .element_names(object), level)
  if (object$method == "bayes") {
    correlation_draws <- .correlation_draws(
      object$variance_component_draws, object$estimate_index
    )
    intervals <- .draw_intervals(correlation_draws, result$interval_level)
    result$correlations$lower <- intervals[, 1]
    result$correlations$upper <- intervals[, 2]
  }
  class(result) <- c("summary.g_study", class(object))
  return(result)
}

.add_summary_intervals <- function(g, table, row_names, level) {
  if (.has_component_intervals(g)) {
    if (is.null(level)) {
      level <- if (g$method == "bayes") .credible_level(g) else 0.95
    }
    intervals <- confint(g, level = level)
    rows <- match(row_names, rownames(intervals))
    table$lower <- intervals[rows, 1]
    table$upper <- intervals[rows, 2]
    g$interval_level <- level
  }
  g$variance_components <- table
  return(g)
}

#' @rdname study_methods
#' @export
summary.d_study_general <- function(object, ...) {
  class(object) <- c("summary.d_study", class(object))
  return(object)
}

#' @rdname study_methods
#' @export
summary.d_study <- summary.d_study_general

#' @rdname study_methods
#' @export
summary.d_study_multivariate <- summary.d_study_general

#' @rdname study_methods
#' @export
summary.d_study_comparison_general <- function(object, ...) {
  class(object) <- c("summary.d_study_comparison", class(object))
  return(object)
}

#' @rdname study_methods
#' @export
summary.d_study_comparison <- summary.d_study_comparison_general

#' @rdname study_methods
#' @export
summary.d_study_selection <- function(object, ...) {
  variables <- object$comparison$variable_scenarios
  if (!is.null(variables)) {
    selected <- variables$scenario %in% object$designs$scenario
    object$variable_scenarios <- variables[selected, ]
  }
  return(summary.d_study_comparison_general(object))
}

#' @rdname study_methods
#' @export
summary.conditional_sem <- function(object, ...) {
  results <- object$results
  sems <- c("sem_Delta", "sem_delta")
  quantiles <- lapply(results[sems], function(sem) {
    return(quantile(sem, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE, names = FALSE))
  })
  distribution <- data.frame(quantity = sems, do.call(rbind, quantiles), row.names = NULL)
  names(distribution) <- c(
    "quantity", "minimum", "quartile_1", "median", "quartile_3", "maximum"
  )
  distribution$n_available <- colSums(!is.na(results[sems]))
  object$distribution <- distribution
  class(object) <- c("summary.conditional_sem", class(object))
  return(object)
}

.is_summary <- function(x) {
  return(inherits(x, c(
    "summary.g_study", "summary.d_study", "summary.d_study_comparison",
    "summary.conditional_sem"
  )))
}

.print_variance_summary <- function(x, digits) {
  if (!.is_summary(x)) {
    return(invisible(NULL))
  }
  table <- x$variance_components[x$estimate_index$j == x$estimate_index$k, ]
  names(table)[names(table) == "variable_1"] <- "variable"
  columns <- c(
    "variable", "effect", "effect_label", "estimate", "percent", "standard_error",
    "lower", "upper"
  )
  table <- table[order(match(table$variable, x$variable_levels)), ]
  cat("\nVariance components of each variable, with their percent of its total:\n")
  print(table[intersect(columns, names(table))], digits = digits, row.names = FALSE)
  if (x$method != "bayes") {
    .print_interval_note(x)
  }
  return(invisible(NULL))
}

.credible_level <- function(x) {
  if (!is.null(x$interval_level)) {
    return(x$interval_level)
  }
  return(x$bayes_settings$level)
}

.print_interval_note <- function(x) {
  if (!.is_summary(x) || is.null(x$interval_level)) {
    return(invisible(NULL))
  }
  cat("lower and upper are ", 100 * x$interval_level, "% Satterthwaite intervals.\n", sep = "")
  return(invisible(NULL))
}

# Tables ---------------------------------------------------------------------

#' @rdname study_methods
#' @export
as.data.frame.g_study_general <- function(x, row.names = NULL, optional = FALSE, ...) {
  return(as.data.frame(x$variance_components, row.names, optional, ...))
}

#' @rdname study_methods
#' @export
as.data.frame.g_study <- as.data.frame.g_study_general

#' @rdname study_methods
#' @export
as.data.frame.g_study_multivariate <- as.data.frame.g_study_general

#' @rdname study_methods
#' @export
as.data.frame.d_study_general <- function(x, row.names = NULL, optional = FALSE, ...) {
  return(as.data.frame(x$coefficient_results, row.names, optional, ...))
}

#' @rdname study_methods
#' @export
as.data.frame.d_study <- as.data.frame.d_study_general

#' @rdname study_methods
#' @export
as.data.frame.d_study_multivariate <- function(x, row.names = NULL, optional = FALSE, ...) {
  composite <- data.frame(variable = "composite", x$composite_results)
  table <- rbind(composite, x$variable_results)
  return(as.data.frame(table, row.names, optional, ...))
}

#' @rdname study_methods
#' @export
as.data.frame.d_study_comparison_general <- function(x, row.names = NULL, optional = FALSE, ...) {
  return(as.data.frame(x$scenarios, row.names, optional, ...))
}

#' @rdname study_methods
#' @export
as.data.frame.d_study_comparison <- as.data.frame.d_study_comparison_general

#' @rdname study_methods
#' @export
as.data.frame.d_study_selection <- function(x, row.names = NULL, optional = FALSE, ...) {
  return(as.data.frame(x$designs, row.names, optional, ...))
}

#' @rdname study_methods
#' @export
as.data.frame.conditional_sem <- function(x, row.names = NULL, optional = FALSE, ...) {
  return(as.data.frame(x$results, row.names, optional, ...))
}
