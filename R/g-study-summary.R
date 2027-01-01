# In a balanced design a primary index contributes n - 1 df and a nesting
# index contributes n. Each component enters the mean squares of its effect
# and all lower effects once per score in a cell (Brennan, Eq. 3.24).
.balanced_anova <- function(parents, sample_sizes, effects) {
  members <- lapply(effects, .parse_effect)
  names(members) <- effects
  lower <- .lower_effects(members)
  df <- numeric(length(effects))
  ems <- matrix(0, length(effects), length(effects), dimnames = list(effects, effects))
  for (k in seq_along(effects)) {
    facets <- members[[k]]
    primary <- .primary_indices(facets, parents)
    df[k] <- prod(sample_sizes[facets] - (facets %in% primary))
    ems[c(effects[k], lower[[k]]), k] <- prod(sample_sizes[setdiff(names(parents), facets)])
  }
  return(list(df = df, ems = ems))
}

# Mean squares or variance components given by the user, one for each effect
# of the design.
.check_effect_values <- function(value, argument_name, effect_names) {
  if (!is.numeric(value) || is.null(names(value)) || any(!is.finite(value)) ||
      length(value) != length(effect_names) || !setequal(names(value), effect_names)) {
    stop(
      argument_name, " must be a named finite numeric vector with one value for each ",
      "effect of the design: ", paste(effect_names, collapse = ", "), ".",
      call. = FALSE
    )
  }
  return(value[effect_names])
}

# The G study of a balanced design from its mean squares or variance
# components and its sample sizes. Mean squares and components determine each
# other through the expected mean squares. With `assumed`, the components are
# parameter values, and the covariance matrix is that of the estimates of a
# G study with these sample sizes: the variance of each mean square is
# 2 EMS^2 / df. Otherwise it is estimated by 2 MS^2 / (df + 2).
.summary_g_study <- function(design, sample_sizes, mean_squares, variance_components,
                             fixed, grand_mean, assumed) {
  design <- .build_g_study_design(design, NULL, "score")
  fixed_facets <- .resolve_fixed_facets(fixed, design)
  facets <- names(design$parents)
  sample_sizes <- .check_size_vector(sample_sizes, "sample_sizes", facets)[facets]
  if (any(sample_sizes < 2) || any(!is.finite(sample_sizes))) {
    stop(
      "sample_sizes values must be finite and at least 2: every effect needs ",
      "positive degrees of freedom.",
      call. = FALSE
    )
  }
  effect_names <- c(design$random_effects, design$residual_effect)
  effect_labels <- vapply(
    effect_names, .effect_label, character(1),
    facet_columns = design$facet_columns, USE.NAMES = FALSE
  )
  if (is.null(mean_squares) == is.null(variance_components)) {
    stop("Give mean_squares or variance_components, one of the two.", call. = FALSE)
  }

  layout <- .balanced_anova(design$parents, sample_sizes, effect_names)
  df <- layout$df
  ems_coefficients <- layout$ems
  if (is.null(mean_squares)) {
    variance_components <- .check_effect_values(
      variance_components, "variance_components", effect_names
    )
    mean_squares <- as.vector(ems_coefficients %*% variance_components)
  } else {
    mean_squares <- .check_effect_values(mean_squares, "mean_squares", effect_names)
    if (any(mean_squares < 0)) {
      stop("mean_squares must not be negative.", call. = FALSE)
    }
  }
  anova_table <- data.frame(
    effect = effect_names,
    effect_label = effect_labels,
    df = df,
    sum_of_squares = unname(df * mean_squares),
    mean_square = unname(mean_squares)
  )
  estimates <- .anova_components(
    anova_table, ems_coefficients, dat = NULL, balanced = TRUE, effect_labels = effect_labels,
    supplied = variance_components, assumed = assumed
  )
  anova_table$estimate <- unname(estimates$vc)

  # The effects whose facets are all fixed in the G study are fixed effects.
  fixed_effects <- .effects_within(design$random_effects, fixed_facets)
  fitted_effects <- setdiff(effect_names, fixed_effects)
  components <- list(
    vc = estimates$vc[fitted_effects],
    se = estimates$se[fitted_effects],
    vcov = estimates$vcov[fitted_effects, fitted_effects, drop = FALSE]
  )
  reported <- components
  if (length(fixed_facets) > 0) {
    reported <- .mixed_model_components(components, fixed_facets, sample_sizes)
  }
  components$vc <- pmax(components$vc, 0)
  reported$vc <- pmax(reported$vc, 0)

  vc_table <- data.frame(
    effect = effect_names,
    effect_label = effect_labels,
    variance_estimate = unname(reported$vc[effect_names]),
    standard_error = unname(reported$se[effect_names]),
    row.names = NULL
  )
  source <- "mean_squares"
  if (assumed) {
    source <- "assumed"
  } else if (!is.null(variance_components)) {
    source <- "variance_components"
  }

  result <- list(
    fit = NULL,
    fit_diagnostics = NULL,
    variance_component = components$vc,
    variance_component_se = components$se,
    variance_component_vcov = components$vcov,
    method = "anova",
    family = "gaussian",
    anova_table = anova_table,
    ems_coefficients = ems_coefficients,
    formula = NULL,
    g_design = design$g_design,
    parents = design$parents,
    facet_columns = design$facet_columns,
    fixed_facets = fixed_facets,
    sample_sizes = sample_sizes,
    observed_design = NULL,
    scores = NULL,
    grand_mean = grand_mean,
    balanced = TRUE,
    variance_components = vc_table,
    source = source
  )
  class(result) <- "g_study_general"
  return(result)
}

#' G Study From Mean Squares or Variance Components
#'
#' Reconstruct a balanced ANOVA G study from published mean squares or
#' variance components and sample sizes (Brennan, 2001, Appendix F.7 and F.8).
#' Use the result in [d_study_general()] or [compare_d_studies_general()].
#'
#' Supply one set of **unrounded, unadjusted** estimates when available.
#' The expected mean squares link the two sets. Replacing negative variance
#' estimates with zero before supplying them can change the reconstructed
#' mean squares and standard errors. Under normality the estimated variance
#' of each mean square is \eqn{2 MS^2 / (df + 2)} (Eq. 6.1).
#'
#' @param design The G-study design, as in [g_study_general()].
#' @param sample_sizes A named vector with the G-study sample size of each
#'   facet, an integer of at least two. For a nested facet, give the number
#'   of conditions per combination of its parent levels.
#' @param mean_squares A named vector with the mean square of each effect of
#'   the design, such as `c(p = 10.3, t = 24.1, "r:t" = 8.86, pt = 4.62,
#'   "pr:t" = 2.38)` for `"p x (r:t)"`.
#' @param variance_components A named vector with the estimated variance
#'   component of each effect, for the design with every facet random. Give
#'   it or `mean_squares`.
#' @param fixed Facets fixed in the universe of admissible observations, as
#'   in [g_study_general()].
#' @param grand_mean The mean of all scores, for the `cut_score` of a D study.
#'
#' @returns An object of class `g_study_general`, as from
#'   [g_study_general()] with `method = "anova"`. It holds no scores or
#'   observed design, so [conditional_sem()] is unavailable. Its
#'   `anova_table` has the degrees of freedom,
#'   sums of squares, and mean squares of the design.
#'
#' @references
#' Brennan, R. L. (2001). *Generalizability theory*. Springer.
#'
#' @seealso [plan_g_study()] for the standard errors expected of a planned G
#'   study.
#'
#' @examples
#' # The mean squares of brennan_p_x_r_in_t: 10 persons, 3 tasks, and 4
#' # raters for each task (Brennan, 2001, Table F.2).
#' g_ms <- g_study_from_summary(
#'   "p x (r:t)",
#'   sample_sizes = c(p = 10, t = 3, r = 4),
#'   mean_squares = c(
#'     p = 10.2963, t = 24.1000, "r:t" = 8.8556, pt = 4.6185, "pr:t" = 2.3802
#'   )
#' )
#' g_ms
#' d_study_general(
#'   g_ms, object_of_measurement = "p",
#'   universe_sizes = c(t = Inf, r = Inf), d_sizes = c(t = 3, r = 4)
#' )
#'
#' # The same G study from its variance components (Table F.3).
#' g_study_from_summary(
#'   "p x (r:t)",
#'   sample_sizes = c(p = 10, t = 3, r = 4),
#'   variance_components = c(
#'     p = 0.4731, t = 0.3252, "r:t" = 0.6475, pt = 0.5596, "pr:t" = 2.3802
#'   )
#' )
#'
#' @export
g_study_from_summary <- function(design, sample_sizes, mean_squares = NULL,
                                 variance_components = NULL, fixed = NULL,
                                 grand_mean = NULL) {
  if (!is.null(grand_mean) &&
      (!is.numeric(grand_mean) || length(grand_mean) != 1L || !is.finite(grand_mean))) {
    stop("grand_mean must be a single finite number.", call. = FALSE)
  }
  result <- .summary_g_study(
    design, sample_sizes, mean_squares, variance_components, fixed, grand_mean,
    assumed = FALSE
  )
  return(result)
}

#' Plan the Precision of a Balanced G Study
#'
#' Specify assumed variance components and G-study sample sizes to predict
#' the precision of ANOVA estimates. Pass the result to [d_study_general()]
#' or [compare_d_studies_general()] to examine the precision of G, Phi, or
#' a difference between designs.
#'
#' Under normality each mean square has variance \eqn{2 EMS^2 / df}, where
#' EMS is its expectation. The component SEs apply to the linear ANOVA
#' estimates before negative estimates are set to zero. SEs for ratios such
#' as G are first-order delta-method approximations at the assumed values.
#' They can be inaccurate in small studies or near a variance boundary.
#'
#' @inheritParams g_study_from_summary
#' @param sample_sizes A named vector with the planned G-study sample size of
#'   each facet, as in [g_study_from_summary()].
#' @param variance_components A named vector with the assumed variance
#'   component of each effect, for the design with every facet random.
#'   Assumed components must be finite and nonnegative.
#'
#' @returns An object of class `g_study_general` whose components are the
#'   assumed values and whose standard errors and covariance matrix are those
#'   of the planned study. Its `anova_table` has the expected mean squares.
#'
#' @seealso [g_study_from_summary()] for the G study of published mean
#'   squares or components.
#'
#' @examples
#' # Vary the G-study sample size while keeping the D study at 10 items.
#' se_of_g <- function(n_persons) {
#'   planned <- plan_g_study(
#'     "p x i", sample_sizes = c(p = n_persons, i = 6),
#'     variance_components = c(p = 0.5, i = 0.2, pi = 1.5)
#'   )
#'   d <- d_study_general(planned, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 10))
#'   results <- d$coefficient_results
#'   return(results$standard_error[results$quantity == "G"])
#' }
#' vapply(c(50, 100, 200), se_of_g, numeric(1))
#'
#' @export
plan_g_study <- function(design, sample_sizes, variance_components, fixed = NULL) {
  if (is.numeric(variance_components) && any(variance_components < 0, na.rm = TRUE)) {
    stop("variance_components must not be negative.", call. = FALSE)
  }
  result <- .summary_g_study(
    design, sample_sizes, NULL, variance_components, fixed, NULL, assumed = TRUE
  )
  return(result)
}
