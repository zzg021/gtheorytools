# A named list gives a Cartesian grid, the first of `facets` varying fastest;
# a data frame gives explicit rows. `fixed_sizes` holds the G-study n of each
# facet fixed in the G study. Size values are checked by .evaluate_d_study()
# for each row, so an invalid size is reported in its own row.
.d_study_candidates <- function(d_sizes, facets, fixed_sizes) {
  fixed_facets <- names(fixed_sizes)
  if (is.numeric(d_sizes) && is.null(dim(d_sizes))) {
    d_sizes <- as.list(d_sizes)
  }
  if (!is.list(d_sizes) || is.null(names(d_sizes)) ||
      anyDuplicated(names(d_sizes)) ||
      !all(names(d_sizes) %in% facets) ||
      !all(setdiff(facets, fixed_facets) %in% names(d_sizes))) {
    stop("d_sizes must name each facet (", paste(facets, collapse = ", "),
         ") exactly once; facets fixed in the G study may be omitted.",
         .case_note(names(d_sizes), facets),
         call. = FALSE)
  }
  for (facet in names(d_sizes)) {
    values <- d_sizes[[facet]]
    if (!is.numeric(values) || length(values) == 0L) {
      stop("Each element of d_sizes must be a nonempty numeric vector.", call. = FALSE)
    }
  }
  for (fixed_facet in setdiff(fixed_facets, names(d_sizes))) {
    d_sizes[[fixed_facet]] <- fixed_sizes[[fixed_facet]]
  }
  d_sizes <- d_sizes[facets]
  if (is.data.frame(d_sizes)) {
    candidates <- as.data.frame(d_sizes)
  } else {
    candidates <- expand.grid(d_sizes, KEEP.OUT.ATTRS = FALSE)
  }
  rownames(candidates) <- NULL
  return(candidates)
}

# The D studies of a comparison with variables. Each facet has options: one
# number for every variable or, for a facet nested within v in the D study, a
# number for each variable, named by the levels of v. A named list gives
# every combination of the options, the first of `facets` varying fastest; a
# data frame gives one D study per row. `sizes` holds the d_sizes of each
# D study and `size_table` their sizes, with a column for each linked facet
# and for each variable of a facet nested within v. The values are checked
# in each D study, so an invalid size is reported in its own row.
.variable_d_study_candidates <- function(d_sizes, facets, independent_facets,
                                         variable_levels) {
  if (is.numeric(d_sizes) && is.null(dim(d_sizes))) {
    d_sizes <- as.list(d_sizes)
  }
  if (!is.list(d_sizes) || is.null(names(d_sizes)) ||
      anyDuplicated(names(d_sizes)) || !setequal(names(d_sizes), facets)) {
    stop("d_sizes must name each facet (", paste(facets, collapse = ", "),
         ") exactly once.",
         .case_note(names(d_sizes), facets),
         call. = FALSE)
  }

  options <- list()
  for (facet in facets) {
    values <- d_sizes[[facet]]
    if (length(values) == 0L || !(is.numeric(values) || is.list(values))) {
      stop(
        "Each element of d_sizes must be a nonempty numeric vector or, for a ",
        "facet nested within the variables, a list of vectors named by variable.",
        call. = FALSE
      )
    }
    by_variable <- is.numeric(values) && !is.null(names(values)) &&
      setequal(names(values), variable_levels)
    if (by_variable) {
      options[[facet]] <- list(values)
    } else {
      options[[facet]] <- unname(as.list(values))
    }
  }

  if (is.data.frame(d_sizes)) {
    n_candidates <- nrow(d_sizes)
    choices <- matrix(
      seq_len(n_candidates), n_candidates, length(facets), dimnames = list(NULL, facets)
    )
  } else {
    choices <- as.matrix(
      expand.grid(lapply(options[facets], seq_along), KEEP.OUT.ATTRS = FALSE)
    )
    n_candidates <- nrow(choices)
  }

  sizes <- vector("list", n_candidates)
  for (row in seq_len(n_candidates)) {
    sizes_row <- list()
    for (facet in facets) {
      sizes_row[[facet]] <- options[[facet]][[choices[row, facet]]]
    }
    sizes[[row]] <- sizes_row
  }

  size_table <- list()
  for (facet in facets) {
    if (!(facet %in% independent_facets)) {
      size_table[[facet]] <- vapply(
        sizes,
        function(sizes_row) .option_size(sizes_row[[facet]], character(0)),
        numeric(1)
      )
      next
    }
    for (level in variable_levels) {
      size_table[[paste(facet, level, sep = "_")]] <- vapply(
        sizes,
        function(sizes_row) .option_size(sizes_row[[facet]], level),
        numeric(1)
      )
    }
  }
  size_table <- as.data.frame(size_table, optional = TRUE)
  return(list(sizes = sizes, size_table = size_table))
}

# The size that an option gives a variable: its one number, or the number
# named by the variable. An option that gives neither is NA.
.option_size <- function(option, level) {
  if (is.numeric(option) && length(option) == 1L) {
    return(option[[1]])
  }
  if (is.numeric(option) && any(names(option) %in% level)) {
    return(option[[level]])
  }
  return(NA_real_)
}

# The columns of a comparison that hold the credible intervals of G, Phi, and,
# with `has_eap`, EAP and, with variables, the ANOVA estimates of G and Phi.
# Each value is the column of the table of coefficients that it comes from.
.draw_columns <- function(multivariate, has_eap) {
  sources <- c(lower = "lower", upper = "upper")
  if (multivariate) {
    sources <- c(sources, anova = "anova_estimate")
  }
  coefficients <- c("G", "Phi")
  if (has_eap) {
    coefficients <- c(coefficients, "EAP")
  }
  result <- rep(sources, times = length(coefficients))
  names(result) <- paste0(names(sources), "_", rep(coefficients, each = length(sources)))
  return(result)
}

# The estimates and standard errors of each variable in each D study of a
# comparison, one row for each scenario and variable. `variable_results`
# holds the table of each D study, NULL for one that failed, and
# `draw_columns` the result of .draw_columns(), or NULL.
.variable_scenarios <- function(variable_results, variable_levels, quantities, draw_columns) {
  n_candidates <- length(variable_results)
  n_variables <- length(variable_levels)
  result <- data.frame(
    scenario = rep(seq_len(n_candidates), each = n_variables),
    variable = rep(variable_levels, n_candidates)
  )
  for (column in c(quantities, paste0("se_", quantities), names(draw_columns))) {
    result[[column]] <- rep(NA_real_, nrow(result))
  }
  for (i in seq_len(n_candidates)) {
    estimates <- variable_results[[i]]
    if (is.null(estimates)) {
      next
    }
    rows <- which(result$scenario == i)
    for (quantity in quantities) {
      k <- match(
        paste(variable_levels, quantity), paste(estimates$variable, estimates$quantity)
      )
      result[[quantity]][rows] <- estimates$estimate[k]
      result[[paste0("se_", quantity)]][rows] <- estimates$standard_error[k]
    }
    for (column in names(draw_columns)) {
      quantity <- sub(".*_", "", column)
      k <- match(
        paste(variable_levels, quantity), paste(estimates$variable, estimates$quantity)
      )
      result[[column]][rows] <- estimates[[draw_columns[[column]]]][k]
    }
  }
  return(result)
}

# The reference D study of a comparison is given by its row number: one for
# every row, or one for each row.
.check_reference <- function(reference, n_candidates) {
  if (!is.numeric(reference) || !(length(reference) %in% c(1L, n_candidates)) ||
      !all(reference %in% seq_len(n_candidates))) {
    stop(
      "reference must be the scenario number of one D study, a whole number ",
      "from 1 to ", n_candidates, ", or one such number for each of the ",
      n_candidates, " D studies.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# The cost of each D study, from a one-sided formula in its sample sizes such
# as ~ 30 * o + o * t / 12. `sizes` holds the size columns of the comparison.
.scenario_cost <- function(cost, sizes) {
  size_note <- paste0(
    "a one-sided formula in the sample sizes (", paste(names(sizes), collapse = ", "),
    "), such as ~ 2 * ", names(sizes)[[1]], "."
  )
  if (!inherits(cost, "formula") || length(cost) != 2L) {
    stop("cost must be ", size_note, call. = FALSE)
  }
  value <- tryCatch(
    eval(cost[[2]], sizes, environment(cost)),
    error = function(e) {
      stop("cost must be ", size_note, " ", conditionMessage(e), call. = FALSE)
    }
  )
  if (!is.numeric(value) || !(length(value) %in% c(1L, nrow(sizes)))) {
    stop("cost must give one number for each D study.", call. = FALSE)
  }
  return(rep_len(as.numeric(value), nrow(sizes)))
}

# The difference of a quantity between two D studies of one G study, row
# `row` less row `reference_row` of the comparison: G, Phi, or, with
# `error_sd`, the SD of delta or Delta. The standard error is that of the
# delta method, from the derivatives of each row in the G-study estimates;
# from posterior draws, the difference is taken in each draw, and from the
# jackknife, the difference in G or Phi is taken with each level deleted.
.comparison_difference <- function(comparison, row, reference_row, quantity, error_sd) {
  result <- c(estimate = NA_real_, standard_error = NA_real_, lower = NA_real_,
              upper = NA_real_)
  pair <- c(row, reference_row)
  if (!is.null(comparison$coefficient_draws)) {
    draws <- cbind(
      comparison$coefficient_draws[[row]][, quantity],
      comparison$coefficient_draws[[reference_row]][, quantity]
    )
    if (error_sd) {
      draws <- sqrt(draws)
    }
    # The draws not used for the EAP reliability are NA in every D study.
    difference <- draws[, 1] - draws[, 2]
    difference_draws <- cbind(difference[!is.na(difference)])
    without_sd <- error_sd && anyNA(comparison$scenarios[[paste0("se_", quantity)]][pair])
    result[] <- unlist(.draw_table(difference_draws, comparison$level, without_sd))
    return(result)
  }

  values <- comparison$scenarios[[quantity]][pair]
  gradients <- comparison$gradients[[quantity]][pair, , drop = FALSE]
  label <- quantity
  if (error_sd) {
    values <- sqrt(values)
    gradients <- gradients / (2 * values)
    label <- paste0("sigma(", quantity, ")")
  }
  result[["estimate"]] <- values[[1]] - values[[2]]
  if (any(!is.finite(gradients))) {
    return(result)
  }
  gradient <- gradients[1, , drop = FALSE] - gradients[2, , drop = FALSE]
  if (!is.null(comparison$coefficient_jackknife) && !error_sd) {
    deleted <- comparison$coefficient_jackknife[pair]
    difference <- cbind(deleted[[1]][, quantity] - deleted[[2]][, quantity])
    variance <- .jackknife_vcov(comparison$vcov_source$jackknife, difference, gradient)
    result[["standard_error"]] <- sqrt(variance[1, 1])
    return(result)
  }
  variance <- .combination_vcov(comparison$vcov_source, gradient)
  result[["standard_error"]] <- .standard_errors(
    variance[1, 1], paste("the difference in", label)
  )
  return(result)
}

# Differences from a reference row or the best affordable design.
.add_differences <- function(scenarios, comparison, reference, quantity, suffix = quantity) {
  rows <- seq_len(nrow(scenarios))
  reference <- rep_len(reference, length(rows))
  values <- scenarios[[quantity]]
  valid <- is.finite(values) & is.finite(values[reference])
  error_sd <- quantity %in% c("delta", "Delta")
  columns <- c("diff_", "se_diff_")
  if (!is.null(comparison$coefficient_draws)) {
    columns <- c(columns, "lower_diff_", "upper_diff_")
  }
  differences <- matrix(NA_real_, length(rows), length(columns))
  if (quantity %in% c("EAP", "Phi_lambda") && is.null(comparison$coefficient_draws)) {
    differences[valid, 1] <- values[valid] - values[reference[valid]]
  } else {
    differences[valid & rows == reference, ] <- 0
    for (i in which(valid & rows != reference)) {
      difference <- withCallingHandlers(
        .comparison_difference(comparison, i, reference[i], quantity, error_sd),
        warning = function(w) {
          messages <- c(scenarios$warning[i], conditionMessage(w))
          scenarios$warning[i] <<- paste(messages[nzchar(messages)], collapse = "\n")
          scenarios$status[i] <<- "warning"
          invokeRestart("muffleWarning")
        }
      )
      differences[i, ] <- difference[seq_along(columns)]
    }
  }
  scenarios[paste0(columns, suffix)] <- as.data.frame(differences)
  return(scenarios)
}

.add_reference_differences <- function(comparison, reference) {
  comparison$reference <- reference
  if (!is.null(reference)) {
    scenarios <- comparison$scenarios
    for (quantity in c("G", "Phi")) {
      scenarios <- .add_differences(scenarios, comparison, reference, quantity)
    }
    last <- c("status", "warning", "error")
    comparison$scenarios <- scenarios[c(setdiff(names(scenarios), last), last)]
  }
  return(comparison)
}

# One summary warning for the failed D studies of a comparison and those with
# warnings.
.warn_scenario_status <- function(scenarios) {
  n_errors <- sum(scenarios$status == "error")
  n_warnings <- sum(nzchar(scenarios$warning))
  if (n_errors > 0L || n_warnings > 0L) {
    warning(n_errors, " of ", nrow(scenarios), " D-study scenarios failed; ",
            n_warnings, " produced warnings. See $scenarios$error and $scenarios$warning.",
            call. = FALSE)
  }
  return(invisible(NULL))
}

#' Compare D Studies from `g_study_general()` at Different Sample Sizes
#'
#' Evaluates combinations of facet sample sizes from one G study, with one
#' object of measurement, one D-study design, and one set of universe sizes.
#'
#' @inheritParams d_study_general
#' @param d_sizes D-study sample sizes, named by facet symbol: a named list
#'   of numeric vectors for all combinations (the first facet of the design
#'   varies fastest), a data frame with one combination per row, or a named
#'   numeric vector for one D study. A size of `Inf` gives the limit as the
#'   number of conditions grows (see [d_study_general()]). Use that
#'   row as `reference` to compare designs with the limit. With variables,
#'   see the section below.
#' @param weights For a G study with variables, the weights of the variables
#'   in the composite, in the order of the variables or named by them, used
#'   in every row.
#' @param reference Optional row number in `scenarios`, or a vector giving
#'   one reference row per scenario. The result includes differences in
#'   G and Phi from the specified rows and their standard errors.
#' @param cut_score Optional cut score \eqn{\lambda}, one number in the units
#'   of the scores. The result then has the index of dependability
#'   \eqn{\Phi(\lambda)} of each D study (see [d_study_general()]).
#' @param cost Optional one-sided formula that gives the cost of a D study
#'   from its sample sizes, named as the size columns of `scenarios`, such as
#'   `~ 30 * o + 2 * i * o` for a cost of 30 for each occasion and 2 for each
#'   item given on it. The result then has the `cost` of each D study, and
#'   [find_d_designs()] takes a `budget`.
#'
#' @section Differences from a reference D study:
#' The D studies of a comparison use the same estimated variance components,
#' so their coefficients are correlated, and the standard error of a
#' difference is often much smaller than those of the two coefficients. With
#' \eqn{\mathbf g_1}{g1} and \eqn{\mathbf g_0}{g0} the derivatives of a
#' coefficient with respect to the estimated components in a D study and in
#' the reference, and \eqn{V} the covariance matrix of the estimates, the
#' delta method gives
#' \deqn{SE = \sqrt{(\mathbf g_1 - \mathbf g_0)^\top V
#'   (\mathbf g_1 - \mathbf g_0)}.}{SE = sqrt((g1 - g0)' V (g1 - g0)).}
#' From a G study with `jackknife`, the difference in G or Phi is computed with
#' each level of its facet deleted, and from a G study with
#' `method = "bayes"`, it is computed for each posterior draw.
#'
#' @section Multivariate G studies:
#' For a G study with `variables`, each row is the D study of the composite
#' with `weights`; by default the weights of each row are proportional to its
#' number of conditions of each variable. A facet nested within the variables
#' in the D study may have a size for each variable: a vector named by the
#' levels of the variables is one set of sizes, and a list of such vectors
#' gives several, as in
#' `d_sizes = list(i = list(c(a = 6, b = 4), c(a = 8, b = 2)))`. In a data
#' frame, such a facet is a list column. A vector without those names gives
#' each of its numbers to every variable.
#'
#' @returns An object of class `d_study_comparison_general`, a list with the
#'   following elements:
#' \describe{
#'   \item{\code{scenarios}}{A data frame with one row per D study. Columns
#'     contain the row number (`scenario`), facet sample sizes, estimates of
#'     `tau`, `delta`, `Delta`, `G`, and `Phi`, and of `EAP` where it is
#'     defined, their `se_` columns, `se_available`, which is `TRUE` when
#'     all of them are finite, and `status` (`"ok"`, `"warning"`, or
#'     `"error"`) with the `warning` and `error` messages. See
#'     [d_study_general()] for the
#'     definitions of the variances and coefficients. With variables, the
#'     estimates are those of the composite, and a facet nested within the
#'     variables has a size column for each variable, such as `i_a` and
#'     `i_b`. From a G study with `method = "bayes"`, the estimates are
#'     posterior medians, the `se_` columns posterior standard deviations, and
#'     `lower_G`, `upper_G`, `lower_Phi`, and `upper_Phi`, with `lower_EAP`
#'     and `upper_EAP` where `EAP` is defined, the bounds of the credible
#'     intervals; with variables, `anova_G` and `anova_Phi` are the
#'     ANOVA estimates. With `reference`, `diff_G` and `diff_Phi` are the
#'     coefficients less those of the reference D study, with their
#'     `se_diff_` columns and, with `method = "bayes"`, `lower_diff_` and
#'     `upper_diff_` columns. With `cut_score`, `Phi_lambda` and
#'     `se_Phi_lambda` are the index of dependability for it and its standard
#'     error. With `cost`, `cost` is the cost of each D study.}
#'   \item{\code{variable_scenarios}}{With variables, a data frame with one
#'     row for each D study and variable: `scenario`, `variable`, and the
#'     same estimates and other columns for that variable.}
#'   \item{\code{error_sources}}{A data frame with one row for each D study and
#'     mean-score component: `scenario`, `effect`, `effect_label`, and the part
#'     of the component in `delta` and in `Delta`. With variables, the
#'     components are those of the composite.}
#'   \item{\code{coefficient_jackknife}}{From a G study with `jackknife`, a
#'     list with the matrix of G and Phi of each D study with each level of the
#'     facet deleted.}
#'   \item{\code{coefficient_draws}, \code{level}}{From a G study with
#'     `method = "bayes"`, a list with the matrix of posterior draws of `tau`,
#'     `delta`, `Delta`, `G`, `Phi`, and, where it is defined, `EAP` of each
#'     D study, those of the composite with variables, and the level of the
#'     credible intervals.}
#'   \item{\code{gradients}, \code{vcov_source}}{The derivatives of `G`,
#'     `Phi`, `delta`, and `Delta` of each D study with respect to the G-study
#'     estimates, a matrix for each quantity with a row for each D study, and
#'     the G-study estimates and covariance information for differences
#'     between rows. Bayesian comparisons retain the original component
#'     draws to check that sets have the same draw order.}
#'   \item{Design information}{\code{g_design}, \code{d_design},
#'     \code{object_of_measurement}, \code{universe_sizes},
#'     \code{size_columns} (the names of the size columns of `scenarios`),
#'     \code{facet_columns}, \code{fixed_facets}, \code{family},
#'     \code{reference}, \code{cut_score}, and \code{cost}, which apply to all
#'     rows; with variables, also
#'     \code{variable_facet}, \code{variable_levels}, and \code{weights}.}
#' }
#' @seealso [find_d_designs()] to select D studies that meet a target or are
#'   within a budget; [combine_d_studies()] to compare D studies of different
#'   designs or universes of generalization.
#'
#' @examples
#' # p x i x o: 4, 8, or 16 items on 1 or 2 occasions (Brennan, 2001,
#' # Table 4.4).
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' compare_d_studies_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf),
#'   d_sizes = list(i = c(4, 8, 16), o = c(1, 2))
#' )
#'
#' # With one occasion, G for 8 and 16 items against its limit as the items
#' # grow.
#' compare_d_studies_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf),
#'   d_sizes = list(i = c(8, 16, Inf), o = 1),
#'   reference = 3
#' )
#'
#' # At most 12 ratings per person. Compare each allocation to 3 tasks
#' # with 4 raters per task (Table 4.6).
#' g_prt <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
#' compare_d_studies_general(
#'   g_prt, object_of_measurement = "p",
#'   universe_sizes = c(r = Inf, t = Inf),
#'   d_sizes = data.frame(r = c(12, 6, 4, 3, 2, 2), t = 1:6),
#'   reference = 3
#' )
#'
#' # Tasks fixed in the G study: the task sizes can be omitted (Table 4.8).
#' g_prt_fixed <- g_study_general(
#'   brennan_p_x_r_in_t, design = "p x (r:t)", fixed = "t"
#' )
#' compare_d_studies_general(
#'   g_prt_fixed, object_of_measurement = "p",
#'   universe_sizes = c(r = Inf), d_sizes = list(r = 1:4)
#' )
#'
#' # Two variables (Table 9.3): 6, 8, or 10 items, the same for both
#' # variables, with the first variable weighted three times the second.
#' g_v <- g_study_general(
#'   brennan_p_x_i_x_v, design = "p x i x v", method = "anova", variables = "v"
#' )
#' compare_d_studies_general(
#'   g_v, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf), d_sizes = list(i = c(6, 8, 10)),
#'   weights = c(.75, .25)
#' )
#'
#' # Different items for each variable: three ways to divide 12 items.
#' comparison_v <- compare_d_studies_general(
#'   g_v, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf),
#'   d_sizes = list(i = list(
#'     c("1" = 4, "2" = 8), c("1" = 6, "2" = 6), c("1" = 8, "2" = 4)
#'   )),
#'   d_design = "p x (i:v)"
#' )
#' comparison_v
#' comparison_v$variable_scenarios
#'
#' @export
compare_d_studies_general <- function(g_study_result, object_of_measurement,
                                      universe_sizes, d_sizes, d_design = NULL,
                                      weights = NULL, reference = NULL,
                                      cut_score = NULL, cost = NULL) {
  multivariate <- inherits(g_study_result, "g_study_multivariate")
  if (!is.null(cut_score) && length(cut_score) != 1L) {
    stop(
      "cut_score must be one number in a comparison; d_study_general() takes several.",
      call. = FALSE
    )
  }
  if (multivariate) {
    .check_cut_score_variables(cut_score)
    variable <- g_study_result$variable_facet
    variable_levels <- g_study_result$variable_levels
    roles <- .multivariate_d_design(g_study_result, object_of_measurement, d_design)
    design <- roles$design
    universe_values <- .variable_sizes(
      universe_sizes, "universe_sizes", roles$facet_names, roles$independent_facets,
      variable_levels, variable
    )
    if (!is.null(weights)) {
      weights <- .composite_weights(weights, NULL, variable_levels)
    }
    variable_candidates <- .variable_d_study_candidates(
      d_sizes, roles$facet_names, roles$independent_facets, variable_levels
    )
    candidates <- variable_candidates$size_table
    has_eap <- FALSE
    evaluate <- function(i) {
      return(.multivariate_d_study(
        g_study_result, object_of_measurement, universe_sizes,
        variable_candidates$sizes[[i]], d_design, weights, comparison = TRUE
      ))
    }
    results_table <- "composite_results"
    to_estimates <- NULL
    vcov_source <- g_study_result[
      c("estimates", "statistics", "statistic_weights", "estimate_vcov")
    ]
    g_effects <- rownames(g_study_result$estimate_index)
  } else {
    if (!is.null(weights)) {
      stop(
        "weights are those of the variables of a composite. Name the facet whose ",
        "levels are the variables in g_study_general(variables = ).",
        call. = FALSE
      )
    }
    prepared <- .prepare_d_study(
      g_study_result, object_of_measurement, universe_sizes, d_design, cut_score
    )
    design <- prepared$design
    universe_values <- prepared$universe_sizes
    candidates <- .d_study_candidates(
      d_sizes, prepared$facet_names,
      g_study_result$sample_sizes[g_study_result$fixed_facets]
    )
    has_eap <- .has_eap_reliability(g_study_result)
    evaluate <- function(i) {
      sizes <- unlist(candidates[i, , drop = FALSE])
      return(.evaluate_d_study(prepared, sizes, comparison = TRUE))
    }
    results_table <- "coefficient_results"
    # The single-observation components in the G-study components, whose
    # covariance matrix gives the standard errors of differences.
    to_estimates <- prepared$component_weights
    g_effects <- colnames(to_estimates)
    vcov_source <- list(
      estimates = g_study_result$variance_component,
      estimate_vcov = g_study_result$variance_component_vcov[g_effects, g_effects, drop = FALSE]
    )
  }
  # A shared covariance matrix alone does not identify a G study. Posterior
  # differences also require the same draws in the same order.
  vcov_source$draws <- g_study_result$variance_component_draws
  vcov_source$jackknife <- g_study_result$jackknife
  vcov_source$method <- g_study_result$method
  vcov_source$sample_sizes <- g_study_result$sample_sizes
  vcov_source$grand_mean <- g_study_result$grand_mean
  # Ordered categories have no mean.
  if (is.numeric(g_study_result$scores)) {
    vcov_source$grand_mean <- mean(g_study_result$scores)
  }
  vcov_source$variable_levels <- g_study_result$variable_levels

  n_candidates <- nrow(candidates)
  if (!is.null(reference)) {
    .check_reference(reference, n_candidates)
  }
  quantities <- c("tau", "delta", "Delta", "G", "Phi")
  eap_note <- NULL
  if (has_eap) {
    quantities <- c(quantities, "EAP")
    eap_note <- .eap_note(g_study_result, design$object_of_measurement)
  }
  scenarios <- data.frame(
    scenario = seq_len(n_candidates), candidates, check.names = FALSE
  )
  cut_score_columns <- character(0)
  if (!is.null(cut_score)) {
    cut_score_columns <- c("Phi_lambda", "se_Phi_lambda")
  }
  for (quantity in c(quantities, paste0("se_", quantities), cut_score_columns)) {
    scenarios[[quantity]] <- rep(NA_real_, n_candidates)
  }
  scenarios$se_available <- rep(FALSE, n_candidates)
  has_draws <- !is.null(g_study_result$variance_component_draws)
  coefficient_draws <- NULL
  draw_columns <- NULL
  if (has_draws) {
    coefficient_draws <- vector("list", n_candidates)
    draw_columns <- .draw_columns(multivariate, has_eap)
    for (column in names(draw_columns)) {
      scenarios[[column]] <- rep(NA_real_, n_candidates)
    }
  }
  if (!is.null(cost)) {
    scenarios$cost <- .scenario_cost(cost, candidates)
  }
  scenarios$status <- rep("ok", n_candidates)
  scenarios$warning <- rep("", n_candidates)
  scenarios$error <- rep("", n_candidates)

  coefficient_jackknife <- NULL
  if (!is.null(g_study_result$jackknife)) {
    coefficient_jackknife <- vector("list", n_candidates)
  }
  variable_results <- vector("list", n_candidates)
  error_sources <- vector("list", n_candidates)
  gradient <- matrix(NA_real_, n_candidates, length(g_effects), dimnames = list(NULL, g_effects))
  gradients <- list(G = gradient, Phi = gradient, delta = gradient, Delta = gradient)
  warning_messages <- character(0)
  record_warning <- function(w) {
    warning_messages <<- c(warning_messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
  for (i in seq_len(n_candidates)) {
    warning_messages <- character(0)
    result <- tryCatch(
      withCallingHandlers(evaluate(i), warning = record_warning),
      error = function(e) e
    )
    scenarios$warning[i] <- paste(unique(warning_messages), collapse = "\n")
    if (inherits(result, "error")) {
      scenarios$status[i] <- "error"
      scenarios$error[i] <- conditionMessage(result)
      next
    }
    if (length(warning_messages) > 0L) {
      scenarios$status[i] <- "warning"
    }
    estimates <- result[[results_table]]
    variable_results[i] <- list(result$variable_results)
    error_sources[[i]] <- data.frame(scenario = i, result$error_sources)
    if (!is.null(coefficient_jackknife)) {
      coefficient_jackknife[[i]] <- result$coefficient_jackknife
    }
    # The derivatives of each quantity in the G-study estimates, a row for
    # each D study.
    row_gradients <- rbind(result$coefficient_gradients, result$error_gradients)
    if (!is.null(to_estimates)) {
      row_gradients <- row_gradients %*% to_estimates
    }
    for (quantity in names(gradients)) {
      gradients[[quantity]][i, ] <- row_gradients[quantity, ]
    }
    for (quantity in quantities) {
      k <- match(quantity, estimates$quantity)
      scenarios[[quantity]][i] <- estimates$estimate[k]
      scenarios[[paste0("se_", quantity)]][i] <- estimates$standard_error[k]
    }
    scenarios$se_available[i] <- all(is.finite(estimates$standard_error)) &&
      all(is.finite(result$cut_score_results$se_Phi_lambda))
    for (column in cut_score_columns) {
      scenarios[[column]][i] <- result$cut_score_results[[column]]
    }
    if (has_draws) {
      coefficient_draws[[i]] <- result$coefficient_draws
      for (column in names(draw_columns)) {
        k <- match(sub(".*_", "", column), estimates$quantity)
        scenarios[[column]][i] <- estimates[[draw_columns[[column]]]][k]
      }
    }
  }

  result <- list(
    scenarios = scenarios,
    error_sources = do.call(rbind, error_sources),
    g_design = design$g_design,
    d_design = design$d_design,
    object_of_measurement = design$object_of_measurement,
    universe_sizes = universe_values,
    size_columns = names(candidates),
    facet_columns = g_study_result$facet_columns,
    fixed_facets = g_study_result$fixed_facets,
    family = g_study_result$family,
    eap_note = eap_note,
    coefficient_draws = coefficient_draws,
    coefficient_jackknife = coefficient_jackknife,
    level = g_study_result$bayes_settings$level,
    gradients = gradients,
    vcov_source = vcov_source,
    cut_score = cut_score,
    cost = cost
  )
  if (multivariate) {
    result$variable_scenarios <- .variable_scenarios(
      variable_results, variable_levels, quantities, draw_columns
    )
    result$variable_facet <- variable
    result$variable_levels <- variable_levels
    result$weights <- weights
  }
  class(result) <- "d_study_comparison_general"
  # The differences from the reference, for the D studies without an error.
  result <- .add_reference_differences(result, reference)
  .warn_scenario_status(result$scenarios)
  return(result)
}

#' @export
print.d_study_comparison_general <- function(x, ..., digits = 7, row.names = FALSE) {
  if (!is.null(x$sets)) {
    .print_comparison_sets(x, digits, row.names, ...)
    return(invisible(x))
  }
  design_line <- x$d_design
  if (x$d_design != x$g_design) {
    design_line <- paste0(x$g_design, " -> ", x$d_design)
  }
  cat("D-study comparison: ", design_line, "\n", sep = "")
  cat("Object of measurement: ", x$object_of_measurement, "\n", sep = "")
  if (.latent_response(x$family)) {
    cat("Scale: logistic latent response\n")
  }
  if (grepl(":", x$d_design, fixed = TRUE)) {
    cat("Sizes of nested facets are per level of the facets they are nested within.\n")
  }
  if (is.null(x$variable_facet)) {
    for (facet in names(x$universe_sizes)) {
      cat(.facet_display(facet, x$facet_columns), ": N' = ",
          x$universe_sizes[[facet]], "\n", sep = "")
    }
    .print_scenarios(x, x$size_columns, digits, row.names, ...)
    return(invisible(x))
  }

  # With variables: the universe size of a facet for each variable when they
  # differ, and the weights of the composite.
  for (facet in colnames(x$universe_sizes)) {
    sizes <- x$universe_sizes[, facet]
    shown <- sizes[[1]]
    if (length(unique(sizes)) > 1) {
      shown <- paste0(
        paste(sizes, collapse = ", "), " for ", paste(x$variable_levels, collapse = ", ")
      )
    }
    cat(.facet_display(facet, x$facet_columns), ": N' = ", shown, "\n", sep = "")
  }
  cat(
    "Variables: the levels of ", .facet_display(x$variable_facet, x$facet_columns),
    " (", paste(x$variable_levels, collapse = ", "), ")\n",
    sep = ""
  )
  if (is.null(x$weights)) {
    cat("Composite weights: proportional to the number of conditions of each variable\n")
  } else {
    cat(
      "Composite weights: ",
      paste0(x$variable_levels, " = ", format(x$weights, digits = digits), collapse = ", "),
      "\n",
      sep = ""
    )
  }
  cat("G and Phi are those of the composite; variable_scenarios has each variable.\n")
  .print_scenarios(x, x$size_columns, digits, row.names, ...)
  return(invisible(x))
}

# The printed scenarios of a comparison: sizes, G, Phi, EAP where it is
# reported, and status when a scenario has a warning or error.
.print_scenarios <- function(x, facets, digits, row.names, ...) {
  columns <- c(
    "scenario", facets, "G", "Phi",
    intersect(c("EAP", "Phi_lambda", "cost"), names(x$scenarios))
  )
  if (!is.null(x$coefficient_draws)) {
    shown <- c(
      "G", "lower_G", "upper_G", "anova_G", "Phi", "lower_Phi", "upper_Phi", "anova_Phi",
      "EAP", "lower_EAP", "upper_EAP", "cost"
    )
    columns <- c("scenario", facets, intersect(shown, names(x$scenarios)))
  }
  if (any(x$scenarios$status != "ok")) {
    columns <- c(columns, "status")
  }
  print(x$scenarios[, columns, drop = FALSE], digits = digits, row.names = row.names, ...)
  if (!is.null(x$coefficient_draws)) {
    shown <- "G and Phi"
    if ("EAP" %in% names(x$scenarios)) {
      shown <- "G, Phi, and EAP"
    }
    cat(shown, " are posterior medians, with ", 100 * x$level,
        "% equal-tailed credible intervals.\n", sep = "")
  }
  if ("anova_G" %in% names(x$scenarios)) {
    cat("anova_G and anova_Phi are the ANOVA estimates.\n")
  }
  if (!is.null(x$eap_note)) {
    cat(x$eap_note, "\n", sep = "")
  }
  if (length(x$cut_score) == 1L) {
    cat("Phi_lambda is the index of dependability for the cut score ", x$cut_score,
        ".\n", sep = "")
  }
  if (!is.null(x$cost)) {
    cat("cost = ", deparse1(x$cost[[2]]), "\n", sep = "")
  }
  if (!is.null(x$reference)) {
    .print_differences(x, facets, digits, row.names, ...)
  }
  n_missing_se <- sum(x$scenarios$status != "error" & !x$scenarios$se_available)
  if (n_missing_se > 0L) {
    cat("SEs are unavailable for some or all quantities in ", n_missing_se,
        " scenarios.\n", sep = "")
  }
  return(invisible(NULL))
}

# The printed differences of G and Phi from those of the reference D study,
# which is named in a column when the rows have different ones.
.print_differences <- function(x, facets, digits, row.names, ...) {
  columns <- c("diff_G", "se_diff_G", "diff_Phi", "se_diff_Phi")
  if (!is.null(x$coefficient_draws)) {
    columns <- c(
      "diff_G", "lower_diff_G", "upper_diff_G", "diff_Phi", "lower_diff_Phi", "upper_diff_Phi"
    )
  }
  differences <- x$scenarios[, c("scenario", facets), drop = FALSE]
  if (length(x$reference) == 1L) {
    reference_sizes <- x$scenarios[x$reference, facets, drop = FALSE]
    reference_sizes <- reference_sizes[!is.na(unlist(reference_sizes))]
    cat(
      "\nDifferences from scenario ", x$reference, " (",
      paste(names(reference_sizes), "=", format(reference_sizes), collapse = ", "),
      "):\n",
      sep = ""
    )
  } else {
    cat("\nDifferences of each scenario from its reference:\n")
    differences$reference <- x$reference
  }
  print(
    cbind(differences, x$scenarios[, columns, drop = FALSE]),
    digits = digits, row.names = row.names, ...
  )
  if (!is.null(x$coefficient_draws)) {
    cat("Differences are posterior medians, with ", 100 * x$level,
        "% equal-tailed credible intervals.\n", sep = "")
  }
  return(invisible(NULL))
}

# An error SD is on the scale of the scores. With an even number of
# draws, the median SD can differ from the square root of the median variance.
.scenario_estimates <- function(comparison, quantity) {
  values <- comparison$scenarios[[quantity]]
  if (!quantity %in% c("delta", "Delta")) {
    return(values)
  }
  if (is.null(comparison$coefficient_draws)) {
    return(sqrt(values))
  }
  for (i in which(comparison$scenarios$status != "error")) {
    values[i] <- median(sqrt(comparison$coefficient_draws[[i]][, quantity]))
  }
  return(values)
}

#' Select D Studies That Meet a Target or Are Within a Budget
#'
#' Select designs from the supplied rows by a minimum coefficient, a
#' maximum error SD, a budget, or both a target and a budget. Rows with
#' an infinite size describe limits and are listed separately.
#'
#' @section Cost and budget:
#' A design is `efficient` if it has the best value at its cost and
#' improves on every cheaper design. Higher coefficients and smaller error
#' SDs are better. Only supplied designs with finite costs compete.
#'
#' The budget determines the reference for `diff_best`. The best affordable
#' estimate wins, with ties resolved by lower cost and then row order.
#' A target or posterior probability filters the rows shown, without
#' changing this reference. The SE or credible interval compares two
#' fixed designs. It does not account for choosing the best from the data.
#'
#' @param comparison The object returned by [compare_d_studies()],
#'   [compare_d_studies_general()], or [combine_d_studies()].
#' @param coefficient `"G"` or `"Phi"` (see [d_study()]); `"delta"` or
#'   `"Delta"` for the SD of relative or absolute error,
#'   \eqn{\sigma(\delta)} or \eqn{\sigma(\Delta)}; or `"EAP"` or
#'   `"Phi_lambda"` for a comparison that reports it (see
#'   [d_study_general()]).
#' @param target For a coefficient, its smallest value, a number between 0
#'   and 1. For an error SD, its largest value, a positive number in the
#'   units of the scores. An estimate equal to the target up to rounding
#'   error, `sqrt(.Machine$double.eps)`, qualifies. Give `target`, `budget`,
#'   or both.
#' @param probability Optional number between 0 and 1: the minimum posterior
#'   probability of meeting the target, for a comparison from a G study with
#'   `method = "bayes"`. The default, `NULL`, selects by the estimate, which
#'   is then the posterior median.
#' @param budget Optional largest cost, in the units of the `cost` of the
#'   comparison.
#'
#' @returns An object of class `d_study_selection`, a list with the following
#'   elements:
#' \describe{
#'   \item{\code{designs}}{The rows of `comparison$scenarios` that meet the
#'     target and are within the budget, in their original order. For an
#'     error SD, the column `sigma_delta` or `sigma_Delta` gives it. With
#'     `probability`, the column `posterior_probability` gives the probability
#'     of meeting the target. For a comparison with a cost, `efficient` marks
#'     the efficient designs. With `budget`, `diff_best` and `se_diff_best`
#'     are the difference from the best design within the budget and its
#'     standard error, which is `NA` for `"Phi_lambda"` and, by REML or maximum
#'     likelihood, for `"EAP"`; from a G study with `method = "bayes"`,
#'     `diff_best` is the posterior median of the difference, with `lower_diff_best` and `upper_diff_best`.}
#'   \item{\code{limits}}{The rows of `comparison$scenarios` with a sample
#'     size of `Inf`, which are limits and not designs, with the same columns
#'     and `meets_target`. A target that a limit does not meet is not reached
#'     with the finite sizes of that row, however many conditions the facets
#'     at `Inf` have.}
#'   \item{\code{coefficient}}{The selected coefficient or error SD.}
#'   \item{\code{target}, \code{probability}, \code{budget}}{The target,
#'     the minimum posterior probability, and the budget.}
#'   \item{\code{best}}{With `budget`, the row number of the best design
#'     within it.}
#'   \item{\code{meets_target}}{Whether each D study meets the target; `NA`
#'     when the selected quantity has no finite estimate. Without a target,
#'     `TRUE` for every D study with a finite estimate.}
#'   \item{\code{within_budget}}{With `budget`, whether the cost of each D
#'     study is at most the budget.}
#'   \item{\code{comparison}}{The input comparison object.}
#' }
#'
#' @examples
#' # p x (r:t) designs with at most 12 ratings per person (Brennan, 2001,
#' # Table 4.6) whose G coefficient is at least .55.
#' g_prt <- g_study(
#'   brennan_p_x_r_in_t, p = "p", f1 = "t", f2 = "r", design = "partially_nested"
#' )
#' comparison <- compare_d_studies(
#'   g_prt,
#'   universe_sizes = c(F1 = Inf, F2 = Inf),
#'   d_sizes = data.frame(F1 = 1:6, F2 = c(12, 6, 4, 3, 2, 2))
#' )
#' find_d_designs(comparison, coefficient = "G", target = 0.55)
#'
#' # The designs whose SD of absolute error is at most 0.7 score points.
#' find_d_designs(comparison, coefficient = "Delta", target = 0.7)
#'
#' # A task costs 5 units and each rating costs 1 unit. Include the
#' # limit for each task count and select affordable designs.
#' costs <- compare_d_studies(
#'   g_prt, universe_sizes = c(F1 = Inf, F2 = Inf),
#'   d_sizes = list(F1 = 1:3, F2 = c(2, 4, 6, Inf)),
#'   cost = ~ 5 * F1 + F1 * F2
#' )
#' find_d_designs(costs, coefficient = "G", target = 0.55, budget = 30)
#'
#' # The designs whose G coefficient is at least .55 with posterior
#' # probability .50 or more.
#' \dontrun{
#' g_bayes <- g_study(
#'   brennan_p_x_r_in_t, p = "p", f1 = "t", f2 = "r", design = "partially_nested",
#'   method = "bayes", bayes_options = list(seed = 1)
#' )
#' comparison <- compare_d_studies(
#'   g_bayes,
#'   universe_sizes = c(F1 = Inf, F2 = Inf),
#'   d_sizes = data.frame(F1 = 1:6, F2 = c(12, 6, 4, 3, 2, 2))
#' )
#' find_d_designs(comparison, coefficient = "G", target = 0.55, probability = 0.5)
#' }
#'
#' @export
find_d_designs <- function(comparison, coefficient, target = NULL, probability = NULL,
                           budget = NULL) {
  if (!inherits(comparison, c("d_study_comparison", "d_study_comparison_general"))) {
    stop(
      "comparison must be the result of compare_d_studies(), ",
      "compare_d_studies_general(), or combine_d_studies().",
      call. = FALSE
    )
  }
  scenarios <- comparison$scenarios
  available <- c(
    "G", "Phi", intersect(c("EAP", "Phi_lambda"), names(scenarios)), "delta", "Delta"
  )
  if (length(coefficient) != 1L || !(coefficient %in% available)) {
    stop(
      "coefficient must be one of ", paste0("\"", available, "\"", collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (is.null(target) && is.null(budget)) {
    stop("Give a target, a budget, or both.", call. = FALSE)
  }
  # The target of an error SD is its largest value, in the units of the
  # scores; that of a coefficient is its smallest value.
  error_sd <- coefficient %in% c("delta", "Delta")
  estimates <- .scenario_estimates(comparison, coefficient)
  if (error_sd) {
    scenarios[[paste0("sigma_", coefficient)]] <- estimates
  }
  if (!is.null(target) && error_sd &&
      (!is.numeric(target) || length(target) != 1L || !is.finite(target) || target <= 0)) {
    stop("target must be a single positive number, the largest error SD.", call. = FALSE)
  }
  if (!is.null(target) && !error_sd &&
      (!is.numeric(target) || length(target) != 1L || !is.finite(target) ||
         target < 0 || target > 1)) {
    stop("target must be a single finite number between 0 and 1.", call. = FALSE)
  }
  # A value equal to the target up to rounding error meets it; the tolerance
  # is the default of all.equal(). Without a target, every value meets it.
  rounding_tolerance <- sqrt(.Machine$double.eps)
  within_target <- function(x) {
    if (is.null(target)) {
      return(rep(TRUE, length(x)))
    }
    if (error_sd) {
      return(x <= target + rounding_tolerance)
    }
    return(x >= target - rounding_tolerance)
  }
  values <- estimates
  meets <- within_target(values)
  if (!is.null(probability)) {
    if (!is.numeric(probability) || length(probability) != 1L ||
        !is.finite(probability) || probability < 0 || probability > 1) {
      stop("probability must be a single finite number between 0 and 1.", call. = FALSE)
    }
    if (is.null(target)) {
      stop("probability is that of meeting a target: give target.", call. = FALSE)
    }
    if (is.null(comparison$coefficient_draws)) {
      stop("probability needs a comparison from a G study with method = \"bayes\".",
           call. = FALSE)
    }
    values <- rep(NA_real_, nrow(scenarios))
    for (i in which(scenarios$status != "error")) {
      draws <- comparison$coefficient_draws[[i]][, coefficient]
      draws <- draws[!is.na(draws)]
      if (error_sd) {
        draws <- sqrt(draws)
      }
      values[i] <- mean(within_target(draws))
    }
    scenarios$posterior_probability <- values
    meets <- values >= probability - rounding_tolerance
  }
  # NA means that the D study failed or its selected quantity is undefined.
  meets_target <- meets
  meets_target[!is.finite(values) | !is.finite(estimates)] <- NA
  is_limit <- .is_limit(comparison)
  is_design <- is.finite(estimates) & !is_limit

  has_cost <- "cost" %in% names(scenarios)
  within_budget <- NULL
  best <- NULL
  if (!is.null(budget)) {
    if (!is.numeric(budget) || length(budget) != 1L || !is.finite(budget)) {
      stop("budget must be a single finite number, the largest cost.", call. = FALSE)
    }
    if (!has_cost) {
      stop(
        "budget needs a comparison with a cost: give cost to the function that ",
        "made the comparison.",
        call. = FALSE
      )
    }
    within_budget <- is.finite(scenarios$cost) & scenarios$cost <= budget + rounding_tolerance
  }
  if (has_cost) {
    merit <- if (error_sd) -estimates else estimates
    compared <- which(is_design & is.finite(scenarios$cost))
    scenarios$efficient <- .efficient_designs(merit, scenarios$cost, compared)
    if (!is.null(budget)) {
      affordable <- compared[within_budget[compared]]
      if (length(affordable)) {
        ranked <- order(-merit[affordable], scenarios$cost[affordable])
        best <- affordable[ranked[1]]
        scenarios <- .add_differences(scenarios, comparison, best, coefficient, "best")
      }
    }
  }

  selected <- meets_target & !is_limit
  if (!is.null(within_budget)) {
    selected <- selected & within_budget
  }
  designs <- scenarios[which(selected), , drop = FALSE]
  rownames(designs) <- NULL
  limits <- scenarios[is_limit, , drop = FALSE]
  limits$meets_target <- meets_target[is_limit]
  rownames(limits) <- NULL
  return(structure(
    list(
      designs = designs,
      limits = limits,
      coefficient = coefficient,
      target = target,
      probability = probability,
      budget = budget,
      best = best,
      meets_target = meets_target,
      within_budget = within_budget,
      comparison = comparison
    ),
    class = "d_study_selection"
  ))
}

# A row with n' = Inf is the limit as the conditions of that facet grow.
.is_limit <- function(comparison) {
  sizes <- comparison$scenarios[comparison$size_columns]
  return(rowSums(sizes == Inf, na.rm = TRUE) > 0)
}

# At each cost, keep all ties for the highest merit only if it exceeds
# the best merit at every lower cost.
.efficient_designs <- function(merit, cost, compared) {
  result <- rep(NA, length(merit))
  ranked <- compared[order(cost[compared], -merit[compared])]
  first <- ranked[!duplicated(cost[ranked])]
  best <- merit[first]
  improves <- !duplicated(cummax(best))
  group <- match(cost[ranked], cost[first])
  result[ranked] <- improves[group] & merit[ranked] == best[group]
  return(result)
}

#' @export
print.d_study_selection <- function(x, ..., digits = 7, row.names = FALSE) {
  error_sd <- x$coefficient %in% c("delta", "Delta")
  quantity <- x$coefficient
  if (error_sd) {
    quantity <- paste0("sigma(", x$coefficient, ")")
  }
  if (!is.null(x$target)) {
    condition <- paste0(quantity, if (error_sd) " <= " else " >= ", x$target)
    if (is.null(x$probability)) {
      cat("Target: estimated ", condition, "\n", sep = "")
    } else {
      cat("Target: ", condition, " with posterior probability >= ", x$probability, "\n",
          sep = "")
    }
  }
  if (!is.null(x$budget)) {
    cat("Budget: cost <= ", x$budget, "\n", sep = "")
  }
  if (!is.null(x$comparison$cost)) {
    cat("cost = ", deparse1(x$comparison$cost[[2]]), "\n", sep = "")
  }
  if (x$coefficient == "Phi_lambda") {
    cat("Phi_lambda is the index of dependability for the cut score ",
        x$comparison$cut_score, ".\n", sep = "")
  }
  if (.latent_response(x$comparison$family)) {
    cat("Scale: logistic latent response\n")
  }
  requirement <- "meet the target"
  if (is.null(x$target)) {
    requirement <- "are within the budget"
  } else if (!is.null(x$budget)) {
    requirement <- "meet the target within the budget"
  }
  shown <- c(
    "EAP", "Phi_lambda", "sigma_delta", "sigma_Delta", "posterior_probability",
    "cost", "efficient"
  )
  columns <- c(
    "scenario", intersect("set", names(x$designs)), x$comparison$size_columns, "G", "Phi",
    intersect(shown, names(x$designs))
  )
  n_designs <- nrow(x$comparison$scenarios) - nrow(x$limits)
  if (nrow(x$designs) == 0L) {
    cat("No D study ", sub("^meet", "meets", sub("^are", "is", requirement)), ".\n", sep = "")
  } else {
    cat(nrow(x$designs), " of ", n_designs, " designs ", requirement, ".\n", sep = "")
    best_columns <- intersect(
      c("diff_best", "se_diff_best", "lower_diff_best", "upper_diff_best"), names(x$designs)
    )
    if (!is.null(x$comparison$coefficient_draws)) {
      best_columns <- setdiff(best_columns, "se_diff_best")
    }
    design_columns <- c(columns, best_columns)
    if (any(x$designs$status != "ok")) {
      design_columns <- c(design_columns, "status")
    }
    print(
      x$designs[, design_columns, drop = FALSE], digits = digits, row.names = row.names, ...
    )
    if ("efficient" %in% columns) {
      cat("Efficient designs have the best ", quantity,
          " at their cost and improve on all cheaper designs.\n", sep = "")
    }
  }
  if (!is.null(x$best)) {
    cat("diff_best: ", quantity, " minus that of scenario ", x$best,
        ", the best within the budget.\n", sep = "")
  }
  if (nrow(x$limits) > 0L) {
    cat("\nLimits as the number of conditions grows (n' = Inf):\n")
    limit_columns <- setdiff(columns, c("cost", "efficient"))
    if (!is.null(x$target)) {
      limit_columns <- c(limit_columns, "meets_target")
    }
    print(x$limits[limit_columns], digits = digits, row.names = row.names, ...)
  }
  n_unassessed <- sum(is.na(x$meets_target))
  if (n_unassessed > 0L) {
    cat("D studies with no finite estimate of ", quantity, ": ",
        n_unassessed, "\n", sep = "")
  }
  return(invisible(x))
}

# One line that describes the D studies of a comparison: the D-study design,
# the object of measurement, the universe sizes, and, with variables, the
# weights of the composite.
.comparison_description <- function(x) {
  if (!is.null(x$sets)) {
    return(paste(x$sets$description, collapse = " / "))
  }
  parts <- paste("D-study design", x$d_design)
  if (!is.null(x$d_nesting)) {
    parts <- c(parts, paste("nesting", x$d_nesting))
  }
  if (!is.null(x$object_of_measurement)) {
    parts <- c(parts, paste("object of measurement", x$object_of_measurement))
  }
  universe_sizes <- x$universe_sizes
  if (is.matrix(universe_sizes)) {
    shown <- apply(universe_sizes, 2, function(sizes) paste(unique(sizes), collapse = "/"))
  } else {
    shown <- vapply(universe_sizes, format, character(1))
  }
  parts <- c(parts, paste0("N': ", paste0(names(shown), " = ", shown, collapse = ", ")))
  if (!is.null(x$weights)) {
    parts <- c(parts, paste0("weights ", paste(format(x$weights), collapse = ", ")))
  }
  return(paste(parts, collapse = "; "))
}

#' Combine D-Study Comparisons of One G Study
#'
#' Compare designs, universes of generalization or composite weights
#' using a common G study. Differences account for the shared estimates
#' as in [compare_d_studies_general()]. Use the same cut score across
#' sets that report `Phi_lambda` and comparable cost units for a budget.
#'
#' @param ... Two or more comparisons of one G study, all from
#'   [compare_d_studies_general()] or all from [compare_d_studies()]. Their
#'   names, or their numbers, label the sets of D studies. A named vector of
#'   `d_sizes` makes a comparison of one D study.
#' @param reference The number of the D study, its row in the combined
#'   `scenarios`, with which the others are compared, or one such number for
#'   each row. Differences computed within the comparisons are replaced.
#'
#' @returns An object of the class of the comparisons, with the elements of
#'   [compare_d_studies_general()]. Its `scenarios` holds the rows of every
#'   comparison, renumbered, with a `set` column, and `sets` is a data frame
#'   that describes each set: its D-study design, object of measurement,
#'   universe sizes, and weights. Fields that vary by set are omitted
#'   from the common design information. [find_d_designs()] and `plot()` take the
#'   result.
#'
#' @examples
#' # Compare different items on each occasion with the same items on
#' # both occasions, matching designs by the number of items.
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' sizes <- list(i = c(4, 8), o = 2)
#' crossed <- compare_d_studies_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = sizes
#' )
#' nested <- compare_d_studies_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = sizes,
#'   d_design = "p x (i:o)"
#' )
#' combine_d_studies(crossed = crossed, nested = nested, reference = c(1, 2, 1, 2))
#'
#' @export
combine_d_studies <- function(..., reference = NULL) {
  comparisons <- list(...)
  classes <- vapply(comparisons, function(x) class(x)[[1]], character(1))
  valid <- c("d_study_comparison", "d_study_comparison_general")
  if (length(comparisons) < 2L || !(classes[[1]] %in% valid) ||
      length(unique(classes)) != 1L) {
    stop(
      "Give two or more comparisons, all from compare_d_studies_general() or ",
      "all from compare_d_studies().",
      call. = FALSE
    )
  }
  first <- comparisons[[1]]
  # Comparisons of one G study have the same estimates, with the same
  # covariance matrix.
  same_g_study <- vapply(
    comparisons, function(x) {
      return(identical(x$g_design, first$g_design) &&
        identical(x$facet_columns, first$facet_columns) &&
        identical(x$family, first$family) && identical(x$level, first$level) &&
        identical(x$vcov_source, first$vcov_source))
    }, logical(1)
  )
  if (!all(same_g_study)) {
    stop("The comparisons must come from the same G-study result.", call. = FALSE)
  }
  cut_scores <- unique(unlist(lapply(comparisons, function(x) x$cut_score)))
  if (length(cut_scores) > 1L) {
    stop("Use the same cut_score for all comparisons that report Phi_lambda.", call. = FALSE)
  }
  labels <- names(comparisons)
  if (is.null(labels)) {
    labels <- as.character(seq_along(comparisons))
  }
  if (any(labels == "") || anyDuplicated(labels)) {
    stop("Name every comparison, each with its own name, or none.", call. = FALSE)
  }

  # The rows of every set, with the columns of all of them; a column that a
  # set lacks is NA in its rows. The differences are those of the combined
  # reference.
  size_columns <- unique(unlist(lapply(comparisons, function(x) x$size_columns)))
  tables <- vector("list", length(comparisons))
  for (k in seq_along(comparisons)) {
    table <- comparisons[[k]]$scenarios
    table <- table[!grepl("diff_", names(table), fixed = TRUE)]
    table$set <- rep(labels[[k]], nrow(table))
    tables[[k]] <- table
  }
  all_columns <- unique(unlist(lapply(tables, names)))
  last_columns <- c("status", "warning", "error")
  all_columns <- c(
    "scenario", "set", size_columns,
    setdiff(all_columns, c("scenario", "set", size_columns, last_columns)), last_columns
  )
  for (k in seq_along(tables)) {
    for (column in setdiff(all_columns, names(tables[[k]]))) {
      tables[[k]][[column]] <- rep(NA_real_, nrow(tables[[k]]))
    }
    tables[[k]] <- tables[[k]][all_columns]
  }
  scenarios <- do.call(rbind, tables)
  n_rows <- vapply(tables, nrow, integer(1))
  scenarios$scenario <- seq_len(nrow(scenarios))
  rownames(scenarios) <- NULL
  if (!is.null(reference)) {
    .check_reference(reference, nrow(scenarios))
  }

  gradients <- lapply(names(first$gradients), function(quantity) {
    return(do.call(rbind, lapply(comparisons, function(x) x$gradients[[quantity]])))
  })
  names(gradients) <- names(first$gradients)
  coefficient_draws <- NULL
  if (!is.null(first$coefficient_draws)) {
    coefficient_draws <- do.call(c, lapply(comparisons, function(x) x$coefficient_draws))
  }
  coefficient_jackknife <- NULL
  if (!is.null(first$coefficient_jackknife)) {
    coefficient_jackknife <- do.call(
      c, lapply(comparisons, function(x) x$coefficient_jackknife)
    )
  }
  # The rows of each set are numbered as in the combined table.
  offsets <- cumsum(n_rows) - n_rows
  error_sources <- lapply(seq_along(comparisons), function(k) {
    table <- comparisons[[k]]$error_sources
    table$scenario <- table$scenario + offsets[[k]]
    return(table)
  })

  result <- first
  fields <- c("d_design", "d_nesting", "object_of_measurement", "universe_sizes", "weights",
              "cost", "eap_note")
  for (field in fields) {
    same <- vapply(comparisons, function(x) identical(x[[field]], first[[field]]), logical(1))
    if (!all(same)) {
      result[[field]] <- NULL
    }
  }
  result$scenarios <- scenarios
  result$error_sources <- do.call(rbind, error_sources)
  result$size_columns <- size_columns
  result$sets <- data.frame(
    set = labels,
    n_scenarios = n_rows,
    description = vapply(comparisons, .comparison_description, character(1)),
    row.names = NULL
  )
  result$gradients <- gradients
  result$coefficient_draws <- coefficient_draws
  result$coefficient_jackknife <- coefficient_jackknife
  result$cut_score <- unname(cut_scores)
  if (!is.null(first$variable_scenarios)) {
    variable_tables <- lapply(seq_along(comparisons), function(k) {
      table <- comparisons[[k]]$variable_scenarios
      table$scenario <- table$scenario + offsets[[k]]
      table$set <- labels[[k]]
      return(table[c("set", setdiff(names(table), "set"))])
    })
    result$variable_scenarios <- do.call(rbind, variable_tables)
  }
  result <- .add_reference_differences(result, reference)
  return(result)
}

# The printed comparison of several sets of D studies: each set, then the
# scenarios.
.print_comparison_sets <- function(x, digits, row.names, ...) {
  cat("D-study comparison of ", nrow(x$sets), " sets\n", sep = "")
  set_names <- format(paste0(x$sets$set, ":"))
  for (k in seq_len(nrow(x$sets))) {
    cat("  ", set_names[[k]], " ", x$sets$description[[k]], "\n", sep = "")
  }
  if (.latent_response(x$family)) {
    cat("Scale: logistic latent response\n")
  }
  .print_scenarios(x, c("set", x$size_columns), digits, row.names, ...)
  return(invisible(NULL))
}
