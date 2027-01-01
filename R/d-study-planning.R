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

# The columns of a comparison that hold the credible intervals of G and Phi
# and, with variables, their ANOVA estimates. Each value is the column of the
# table of coefficients that it comes from.
.draw_columns <- function(multivariate) {
  sources <- c(lower = "lower", upper = "upper")
  if (multivariate) {
    sources <- c(sources, anova = "anova_estimate")
  }
  result <- rep(sources, times = 2)
  names(result) <- paste0(names(sources), "_", rep(c("G", "Phi"), each = length(sources)))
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

# The reference D study of a comparison is given by its row number.
.check_reference <- function(reference, n_candidates) {
  if (!is.numeric(reference) || length(reference) != 1L ||
      !(reference %in% seq_len(n_candidates))) {
    stop(
      "reference must be the scenario number of one D study, a whole number ",
      "from 1 to ", n_candidates, ".",
      call. = FALSE
    )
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
#'   numeric vector for one D study. With variables, see the section below.
#' @param weights For a G study with variables, the weights of the variables
#'   in the composite, in the order of the variables or named by them, used
#'   in every row.
#' @param reference The number of the D study, its row in `scenarios`, with
#'   which the others are compared. The result then has the difference in G
#'   and in Phi of each D study from this one, with standard errors.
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
#' From a G study with `method = "bayes"`, the difference is computed for each
#' posterior draw.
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
#'     defined, their `se_` columns,
#'     `se_available`, and `status` (`"ok"`, `"warning"`, or `"error"`) with
#'     the `warning` and `error` messages. See [d_study_general()] for the
#'     definitions of the variances and coefficients. With variables, the
#'     estimates are those of the composite, and a facet nested within the
#'     variables has a size column for each variable, such as `i_a` and
#'     `i_b`. From a G study with `method = "bayes"`, the estimates are
#'     posterior medians, the `se_` columns posterior standard deviations, and
#'     `lower_G`, `upper_G`, `lower_Phi`, and `upper_Phi` the bounds of the
#'     credible intervals; with variables, `anova_G` and `anova_Phi` are the
#'     ANOVA estimates. With `reference`, `diff_G` and `diff_Phi` are the
#'     coefficients less those of the reference D study, with their
#'     `se_diff_` columns and, with `method = "bayes"`, `lower_diff_` and
#'     `upper_diff_` columns.}
#'   \item{\code{variable_scenarios}}{With variables, a data frame with one
#'     row for each D study and variable: `scenario`, `variable`, and the
#'     same estimates and other columns for that variable.}
#'   \item{\code{coefficient_draws}, \code{level}}{From a G study with
#'     `method = "bayes"`, a list with the matrix of posterior draws of `tau`,
#'     `delta`, `Delta`, `G`, and `Phi` of each D study, those of the
#'     composite with variables, and the level of the credible intervals.}
#'   \item{Design information}{\code{g_design}, \code{d_design},
#'     \code{object_of_measurement}, \code{universe_sizes},
#'     \code{size_columns} (the names of the size columns of `scenarios`),
#'     \code{facet_columns}, \code{fixed_facets}, \code{family}, and
#'     \code{reference}, which apply to all rows; with variables, also
#'     \code{variable_facet}, \code{variable_levels}, and \code{weights}.}
#' }
#' @seealso [find_d_designs()] to select D studies that meet a target.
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
#' # p x (r:t): the listed numbers of tasks and raters per task, with at most
#' # 12 ratings per person (Table 4.6).
#' g_prt <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
#' compare_d_studies_general(
#'   g_prt, object_of_measurement = "p",
#'   universe_sizes = c(r = Inf, t = Inf),
#'   d_sizes = data.frame(r = c(12, 6, 4, 3, 2, 2), t = 1:6)
#' )
#'
#' # The same D studies, each compared with the third, 3 tasks with 4 raters.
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
                                      weights = NULL, reference = NULL) {
  multivariate <- inherits(g_study_result, "g_study_multivariate")
  if (multivariate) {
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
        variable_candidates$sizes[[i]], d_design, weights
      ))
    }
    results_table <- "composite_results"
    combination_vcov <- function(weights) {
      return(.combination_vcov(g_study_result, weights))
    }
  } else {
    if (!is.null(weights)) {
      stop(
        "weights are those of the variables of a composite. Name the facet whose ",
        "levels are the variables in g_study_general(variables = ).",
        call. = FALSE
      )
    }
    prepared <- .prepare_d_study(
      g_study_result, object_of_measurement, universe_sizes, d_design
    )
    design <- prepared$design
    universe_values <- prepared$universe_sizes
    candidates <- .d_study_candidates(
      d_sizes, prepared$facet_names,
      g_study_result$sample_sizes[g_study_result$fixed_facets]
    )
    has_eap <- .has_eap_reliability(g_study_result)
    evaluate <- function(i) {
      return(.evaluate_d_study(prepared, unlist(candidates[i, , drop = FALSE])))
    }
    results_table <- "coefficient_results"
    combination_vcov <- function(weights) {
      if (!prepared$se_available) {
        return(matrix(NA_real_, nrow(weights), nrow(weights)))
      }
      return(weights %*% prepared$single_obs_cov %*% t(weights))
    }
  }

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
  for (quantity in c(quantities, paste0("se_", quantities))) {
    scenarios[[quantity]] <- rep(NA_real_, n_candidates)
  }
  scenarios$se_available <- rep(FALSE, n_candidates)
  has_draws <- !is.null(g_study_result$variance_component_draws)
  coefficient_draws <- NULL
  draw_columns <- NULL
  if (has_draws) {
    coefficient_draws <- vector("list", n_candidates)
    draw_columns <- .draw_columns(multivariate)
    for (column in names(draw_columns)) {
      scenarios[[column]] <- rep(NA_real_, n_candidates)
    }
  }
  if (!is.null(reference)) {
    difference_columns <- c("diff_G", "se_diff_G", "diff_Phi", "se_diff_Phi")
    if (has_draws) {
      difference_columns <- c(
        "diff_G", "se_diff_G", "lower_diff_G", "upper_diff_G",
        "diff_Phi", "se_diff_Phi", "lower_diff_Phi", "upper_diff_Phi"
      )
    }
    for (column in difference_columns) {
      scenarios[[column]] <- rep(NA_real_, n_candidates)
    }
  }
  scenarios$status <- rep("ok", n_candidates)
  scenarios$warning <- rep("", n_candidates)
  scenarios$error <- rep("", n_candidates)

  variable_results <- vector("list", n_candidates)
  coefficient_gradients <- vector("list", n_candidates)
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
    coefficient_gradients[[i]] <- result$coefficient_gradients
    for (quantity in quantities) {
      k <- match(quantity, estimates$quantity)
      scenarios[[quantity]][i] <- estimates$estimate[k]
      scenarios[[paste0("se_", quantity)]][i] <- estimates$standard_error[k]
    }
    scenarios$se_available[i] <- all(is.finite(estimates$standard_error))
    if (has_draws) {
      coefficient_draws[[i]] <- result$coefficient_draws
      for (column in names(draw_columns)) {
        k <- match(sub(".*_", "", column), estimates$quantity)
        scenarios[[column]][i] <- estimates[[draw_columns[[column]]]][k]
      }
    }
  }

  # The differences from the reference, for the D studies without an error.
  compared <- integer(0)
  if (!is.null(reference) && scenarios$status[reference] != "error") {
    compared <- setdiff(which(scenarios$status != "error"), reference)
    scenarios[reference, difference_columns] <- 0
  }
  for (i in compared) {
    if (has_draws) {
      difference_draws <- coefficient_draws[[i]][, c("G", "Phi")] -
        coefficient_draws[[reference]][, c("G", "Phi")]
      differences <- data.frame(
        quantity = c("G", "Phi"),
        estimate = unname(.draw_medians(difference_draws)),
        standard_error = unname(apply(difference_draws, 2, sd))
      )
      differences <- .add_intervals(
        differences, difference_draws, g_study_result$bayes_settings$level
      )
      for (k in 1:2) {
        quantity <- differences$quantity[k]
        scenarios[[paste0("diff_", quantity)]][i] <- differences$estimate[k]
        scenarios[[paste0("se_diff_", quantity)]][i] <- differences$standard_error[k]
        scenarios[[paste0("lower_diff_", quantity)]][i] <- differences$lower[k]
        scenarios[[paste0("upper_diff_", quantity)]][i] <- differences$upper[k]
      }
      next
    }
    warning_messages <- character(0)
    standard_errors <- withCallingHandlers(
      .difference_standard_errors(
        coefficient_gradients[[i]], coefficient_gradients[[reference]], combination_vcov
      ),
      warning = record_warning
    )
    for (quantity in c("G", "Phi")) {
      scenarios[[paste0("diff_", quantity)]][i] <-
        scenarios[[quantity]][i] - scenarios[[quantity]][reference]
      scenarios[[paste0("se_diff_", quantity)]][i] <- standard_errors[[quantity]]
    }
    if (length(warning_messages) > 0L) {
      row_warnings <- c(scenarios$warning[i], unique(warning_messages))
      scenarios$warning[i] <- paste(row_warnings[nzchar(row_warnings)], collapse = "\n")
      scenarios$status[i] <- "warning"
    }
  }

  n_errors <- sum(scenarios$status == "error")
  n_warnings <- sum(nzchar(scenarios$warning))
  if (n_errors > 0L || n_warnings > 0L) {
    warning(n_errors, " of ", n_candidates, " D-study scenarios failed; ",
            n_warnings, " produced warnings. See $scenarios$error and $scenarios$warning.",
            call. = FALSE)
  }
  result <- list(
    scenarios = scenarios,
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
    level = g_study_result$bayes_settings$level,
    reference = reference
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
  return(result)
}

#' @export
print.d_study_comparison_general <- function(x, ..., digits = 7, row.names = FALSE) {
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
  columns <- c("scenario", facets, "G", "Phi", intersect("EAP", names(x$scenarios)))
  if (!is.null(x$coefficient_draws)) {
    shown <- c("G", "lower_G", "upper_G", "anova_G", "Phi", "lower_Phi", "upper_Phi", "anova_Phi")
    columns <- c("scenario", facets, intersect(shown, names(x$scenarios)))
  }
  if (any(x$scenarios$status != "ok")) {
    columns <- c(columns, "status")
  }
  print(x$scenarios[, columns, drop = FALSE], digits = digits, row.names = row.names, ...)
  if (!is.null(x$coefficient_draws)) {
    cat("G and Phi are posterior medians, with ", 100 * x$level,
        "% equal-tailed credible intervals.\n", sep = "")
  }
  if ("anova_G" %in% names(x$scenarios)) {
    cat("anova_G and anova_Phi are the ANOVA estimates.\n")
  }
  if (!is.null(x$eap_note)) {
    cat(x$eap_note, "\n", sep = "")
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

# The printed differences of G and Phi from those of the reference D study.
.print_differences <- function(x, facets, digits, row.names, ...) {
  reference_sizes <- x$scenarios[x$reference, facets, drop = FALSE]
  cat(
    "\nDifferences from scenario ", x$reference, " (",
    paste(facets, "=", format(reference_sizes), collapse = ", "), "):\n",
    sep = ""
  )
  columns <- c("diff_G", "se_diff_G", "diff_Phi", "se_diff_Phi")
  if (!is.null(x$coefficient_draws)) {
    columns <- c(
      "diff_G", "lower_diff_G", "upper_diff_G", "diff_Phi", "lower_diff_Phi", "upper_diff_Phi"
    )
  }
  print(
    x$scenarios[, c("scenario", facets, columns), drop = FALSE],
    digits = digits, row.names = row.names, ...
  )
  if (!is.null(x$coefficient_draws)) {
    cat("Differences are posterior medians, with ", 100 * x$level,
        "% equal-tailed credible intervals.\n", sep = "")
  }
  return(invisible(NULL))
}

#' Select D Studies That Meet a Coefficient Target
#'
#' Returns the D studies in `comparison` whose estimated G, Phi, or EAP
#' reliability is at least `target`, or, with `probability`, whose posterior
#' probability of meeting the target is at least `probability`.
#'
#' @param comparison The object returned by [compare_d_studies()] or
#'   [compare_d_studies_general()].
#' @param coefficient `"G"` or `"Phi"` (see [d_study()]), or `"EAP"` for a
#'   comparison that reports it (see [d_study_general()]).
#' @param target A number between 0 and 1. An estimate equal to the target up
#'   to rounding error, `sqrt(.Machine$double.eps)`, qualifies.
#' @param probability Optional number between 0 and 1: the minimum posterior
#'   probability that the coefficient is at least `target`, for a comparison
#'   from a G study with `method = "bayes"`. The default, `NULL`, selects by
#'   the estimate, which is then the posterior median.
#'
#' @returns An object of class `d_study_selection`, a list with the following
#'   elements:
#' \describe{
#'   \item{\code{designs}}{The rows of `comparison$scenarios` that meet the
#'     target, in their original order. With `probability`, the column
#'     `posterior_probability` gives the probability of meeting the target.}
#'   \item{\code{coefficient}}{The selected coefficient.}
#'   \item{\code{target}, \code{probability}}{The minimum coefficient value
#'     and posterior probability.}
#'   \item{\code{meets_target}}{Whether each D study meets the target; `NA`
#'     when the coefficient has no finite estimate.}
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
find_d_designs <- function(comparison, coefficient, target, probability = NULL) {
  if (!inherits(comparison, c("d_study_comparison", "d_study_comparison_general"))) {
    stop(
      "comparison must be the result of compare_d_studies() or ",
      "compare_d_studies_general().",
      call. = FALSE
    )
  }
  has_eap <- "EAP" %in% names(comparison$scenarios)
  if (length(coefficient) != 1L || !(coefficient %in% c("G", "Phi", "EAP"[has_eap]))) {
    if (has_eap) {
      stop("coefficient must be \"G\", \"Phi\", or \"EAP\".", call. = FALSE)
    }
    stop("coefficient must be \"G\" or \"Phi\".", call. = FALSE)
  }
  if (!is.numeric(target) || length(target) != 1L ||
      !is.finite(target) || target < 0 || target > 1) {
    stop("target must be a single finite number between 0 and 1.", call. = FALSE)
  }
  scenarios <- comparison$scenarios
  values <- scenarios[[coefficient]]
  minimum <- target
  if (!is.null(probability)) {
    if (!is.numeric(probability) || length(probability) != 1L ||
        !is.finite(probability) || probability < 0 || probability > 1) {
      stop("probability must be a single finite number between 0 and 1.", call. = FALSE)
    }
    if (is.null(comparison$coefficient_draws)) {
      stop("probability needs a comparison from a G study with method = \"bayes\".",
           call. = FALSE)
    }
    values <- rep(NA_real_, nrow(scenarios))
    for (i in which(scenarios$status != "error")) {
      values[i] <- mean(comparison$coefficient_draws[[i]][, coefficient] >= target)
    }
    scenarios$posterior_probability <- values
    minimum <- probability
  }
  eligible <- is.finite(values)
  # NA means that the D study failed or its selected coefficient is undefined.
  meets_target <- rep(NA, nrow(scenarios))
  # A value equal to the minimum up to rounding error qualifies; the
  # tolerance is the default of all.equal().
  rounding_tolerance <- sqrt(.Machine$double.eps)
  meets_target[eligible] <- values[eligible] >= minimum - rounding_tolerance
  designs <- scenarios[which(meets_target), , drop = FALSE]
  rownames(designs) <- NULL
  return(structure(
    list(
      designs = designs,
      coefficient = coefficient,
      target = target,
      probability = probability,
      meets_target = meets_target,
      comparison = comparison
    ),
    class = "d_study_selection"
  ))
}

#' @export
print.d_study_selection <- function(x, ..., digits = 7, row.names = FALSE) {
  if (is.null(x$probability)) {
    cat("Target: estimated ", x$coefficient, " >= ", x$target, "\n", sep = "")
  } else {
    cat("Target: ", x$coefficient, " >= ", x$target, " with posterior probability >= ",
        x$probability, "\n", sep = "")
  }
  if (.latent_response(x$comparison$family)) {
    cat("Scale: logistic latent response\n")
  }
  if (nrow(x$designs) == 0L) {
    cat("No D study meets the target.\n")
  } else {
    cat(nrow(x$designs), " of ", nrow(x$comparison$scenarios),
        " designs meet the target.\n", sep = "")
    columns <- c("scenario", x$comparison$size_columns, "G", "Phi",
                 intersect(c("EAP", "posterior_probability"), names(x$designs)))
    if (any(x$designs$status != "ok")) {
      columns <- c(columns, "status")
    }
    print(x$designs[, columns, drop = FALSE], digits = digits, row.names = row.names, ...)
  }
  n_unassessed <- sum(is.na(x$meets_target))
  if (n_unassessed > 0L) {
    cat("D studies with no finite estimate of the selected coefficient: ",
        n_unassessed, "\n", sep = "")
  }
  return(invisible(x))
}
