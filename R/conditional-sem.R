# The variance components of the scores of each level of the object of
# measurement, such as a person: the G study of a person's own scores, with
# the design without p (Brennan, 2001, Sec. 5.4.2). They solve the expected
# mean square equations, written in sums of squares, as in .anova_table() and
# .ems_coefficients(), with every sum taken within a person. With `y`, squares
# are replaced by cross products of the scores and `y`, which gives covariance
# components. The components of a person without degrees of freedom for every
# effect are NA.
.within_object_components <- function(observed_design, object, facet_sets, x, y = x) {
  effects <- names(facet_sets)
  n_effects <- length(effects)
  lower_effects <- .lower_effects(facet_sets)
  object_index <- as.integer(observed_design[[object]])
  n_scores <- tabulate(object_index, nbins = nlevels(observed_design[[object]]))
  n_objects <- length(n_scores)
  x <- x - (rowsum(x, object_index) / n_scores)[object_index]
  y <- y - (rowsum(y, object_index) / n_scores)[object_index]

  # The cells of a set of facets within each person: the cell of each score,
  # the numbers of scores in the cells, the first score of each cell, and the
  # person of each cell.
  within_cells <- function(facets) {
    cell <- .cell_index(observed_design[c(object, facets)])
    counts <- tabulate(cell, nbins = max(cell))
    first_score <- match(seq_along(counts), cell)
    return(list(
      cell = cell, counts = counts, first_score = first_score,
      object = object_index[first_score]
    ))
  }
  # Coefficient of sigma^2(beta) in the expected T term of alpha for each
  # person (Brennan, 2001, Eq. 7.3), with `joint_cells` those of alpha and beta
  # together.
  expected_t <- function(joint_cells, alpha_cells) {
    alpha_counts <- alpha_cells$counts[alpha_cells$cell[joint_cells$first_score]]
    return(as.vector(rowsum(joint_cells$counts^2 / alpha_counts, joint_cells$object)))
  }

  mean_cells <- within_cells(character(0))
  df <- matrix(0, n_objects, n_effects, dimnames = list(NULL, effects))
  sum_of_products <- df
  expected <- array(
    0, c(n_objects, n_effects, n_effects), dimnames = list(NULL, effects, effects)
  )
  for (effect in effects[order(lengths(facet_sets))]) {
    cells <- within_cells(facet_sets[[effect]])
    totals_x <- as.vector(rowsum(x, cells$cell))
    totals_y <- as.vector(rowsum(y, cells$cell))
    t_term <- as.vector(rowsum(totals_x * totals_y / cells$counts, cells$object))
    lower <- lower_effects[[effect]]
    df[, effect] <- tabulate(cells$object, nbins = n_objects) - 1 -
      rowSums(df[, lower, drop = FALSE])
    sum_of_products[, effect] <- t_term - rowSums(sum_of_products[, lower, drop = FALSE])
    for (source in effects) {
      source_cells <- within_cells(facet_sets[[source]])
      joint_cells <- within_cells(union(facet_sets[[effect]], facet_sets[[source]]))
      expected[, effect, source] <- expected_t(joint_cells, cells) -
        expected_t(source_cells, mean_cells) -
        rowSums(matrix(expected[, lower, source], nrow = n_objects))
    }
  }

  result <- matrix(
    NA_real_, n_objects, n_effects,
    dimnames = list(levels(observed_design[[object]]), effects)
  )
  for (k in which(rowSums(df < 1) == 0)) {
    coefficients <- matrix(expected[k, , ], n_effects, n_effects)
    result[k, ] <- solve(coefficients, sum_of_products[k, ])
  }
  return(result)
}

# The multiplier of each within-person component in the error variance of
# the person's mean score, one row for each person. With d_sizes, those of a D
# study of the within-person design. For the G-study pattern of unbalanced
# data, the sum over the person's cells of their squared shares of the
# person's scores (Brennan, 2001, Eq. 7.30).
.within_object_multipliers <- function(d_study_result, facet_sets) {
  object <- d_study_result$object_of_measurement
  observed_design <- d_study_result$observed_design
  n_objects <- nlevels(observed_design[[object]])
  effects <- names(facet_sets)
  result <- matrix(0, n_objects, length(effects), dimnames = list(NULL, effects))

  if (!is.null(d_study_result$d_sizes)) {
    facets <- names(d_study_result$d_sizes)
    d_parents <- lapply(d_study_result$d_parents[facets], setdiff, object)
    # No effect of the within-person design contains the object of measurement.
    map <- .d_mean_map(
      effects, d_parents, d_study_result$universe_sizes, d_study_result$d_sizes,
      object_of_measurement = ""
    )$map
    multipliers <- colSums(map)[effects]
    result[] <- rep(multipliers, each = n_objects)
    return(result)
  }

  object_index <- as.integer(observed_design[[object]])
  n_scores <- tabulate(object_index, nbins = n_objects)
  for (effect in effects) {
    cell <- .cell_index(observed_design[c(object, facet_sets[[effect]])])
    counts <- tabulate(cell, nbins = max(cell))
    cell_object <- object_index[match(seq_along(counts), cell)]
    result[, effect] <- rowsum(counts^2, cell_object) / n_scores^2
  }
  return(result)
}

# How relative error variance is estimated:
# "absolute": every facet is nested within the object of measurement in the D
#   study, so relative error is absolute error.
# "covariance": every facet is crossed with the object of measurement, and
#   every level of it has a score in every cell of the facets.
# "constant": other D studies, by Brennan's (2001) Eq. 5.43.
# "none": the D study repeats a pattern in which the levels of the object of
#   measurement have different shares of the conditions they have in common.
.relative_estimator <- function(d_study_result) {
  object <- d_study_result$object_of_measurement
  facets <- setdiff(names(d_study_result$d_parents), object)
  is_nested <- vapply(
    d_study_result$d_parents[facets], function(parents) object %in% parents, logical(1)
  )
  if (all(is_nested)) {
    return("absolute")
  }

  if (is.null(d_study_result$d_sizes)) {
    components <- d_study_result$d_mean_results
    has_object <- vapply(
      components$effect, function(effect) object %in% .parse_effect(effect), logical(1)
    )
    if (any(components$delta_weight[!has_object] != 0)) {
      return("none")
    }
  }

  observed_design <- d_study_result$observed_design
  n_objects <- nlevels(observed_design[[object]])
  n_cells <- max(.cell_index(observed_design[facets]))
  is_complete <- nrow(observed_design) == n_objects * n_cells
  if (!any(is_nested) && is_complete && n_objects > 2) {
    return("covariance")
  }
  return("constant")
}

# The ANOVA estimates of the G-study design from the scores of all persons,
# as computed, with those below zero kept.
.anova_estimates <- function(observed_design, scores, effect_names) {
  dat <- data.frame(observed_design, score = scores)
  anova <- .anova_table(dat, effect_names)
  .check_anova_df(anova, effect_names)
  coefficients <- .ems_coefficients(dat, effect_names, anova$df)
  result <- solve(coefficients, anova$mean_square)
  names(result) <- effect_names
  return(result)
}

# The part of absolute error that is the same for every person,
# sigma^2(Delta) - sigma^2(delta) of the D study from the ANOVA estimates as
# computed: the components of the effects that are not nested within the
# object of measurement in the D study, with their multipliers in the error
# variance of a person's mean score.
.common_error_variance <- function(d_study_result, facet_sets, multipliers) {
  object <- d_study_result$object_of_measurement
  estimates <- .anova_estimates(
    d_study_result$observed_design, d_study_result$scores,
    names(.design_effects(d_study_result$g_parents))
  )
  result <- numeric(nrow(multipliers))
  for (effect in names(facet_sets)) {
    is_nested <- vapply(
      d_study_result$d_parents[facet_sets[[effect]]],
      function(parents) object %in% parents, logical(1)
    )
    if (!any(is_nested)) {
      result <- result + multipliers[, effect] * estimates[[effect]]
    }
  }
  return(result)
}

# Relative error variances from the absolute ones. `covariance` is the
# estimated covariance of the errors in a person's mean score and in the mean
# score of all persons. The coefficients are those of Brennan's (1998) Eq. 71
# for p x (I:H), which give an unbiased estimate for a person in a random
# sample of persons in any balanced design. The mean over persons is the
# overall relative error variance.
.relative_error_variance <- function(absolute, common, covariance, n_objects) {
  result <- n_objects / (n_objects - 2) * (absolute + common - 2 * covariance)
  return(result)
}

# Error variances within rounding error of zero, relative to the variance of
# the scores, set to zero.
.round_to_zero <- function(variances, score_variance) {
  variances[!is.na(variances) & abs(variances) < 1e-10 * score_variance] <- 0
  return(variances)
}

# Standard errors of measurement from error variances; NA below zero.
.error_sd <- function(variances) {
  result <- rep(NA_real_, length(variances))
  usable <- !is.na(variances) & variances >= 0
  result[usable] <- sqrt(variances[usable])
  return(result)
}

# The coefficients of the quadratic in the mean score fitted to the error
# variances of all persons with an estimate, those below zero included; NA
# with fewer than three different mean scores.
.quadratic_fit <- function(variances, mean_scores) {
  usable <- !is.na(variances)
  result <- c(intercept = NA_real_, linear = NA_real_, quadratic = NA_real_)
  if (length(unique(signif(mean_scores[usable], 10))) < 3) {
    return(result)
  }
  fit <- lm(variances[usable] ~ mean_scores[usable] + I(mean_scores[usable]^2))
  result[] <- unname(fit$coefficients)
  return(result)
}

.quadratic_values <- function(coefficients, mean_scores) {
  return(
    coefficients[["intercept"]] + coefficients[["linear"]] * mean_scores +
      coefficients[["quadratic"]] * mean_scores^2
  )
}

#' Conditional Standard Errors of Measurement
#'
#' Estimates the absolute and relative standard error of measurement (SEM) of
#' each person's mean score, or of each level of another object of
#' measurement, for the design and sample sizes of a D study.
#'
#' @param d_study_result The object returned by [d_study()] or
#'   [d_study_general()], for a univariate G study of continuous scores or of
#'   dichotomous scores with the linear model.
#' @param x The object returned by [conditional_sem()].
#' @param quantity `"Delta"` for absolute error or `"delta"` for relative
#'   error.
#' @param n The number of rows printed.
#' @param digits The number of digits printed.
#' @param ... Not used.
#'
#' @details
#' The SEM of a D study describes the average person. A conditional SEM
#' describes one person. For persons, these are the SEMs of the mean score over
#' the conditions of all facets, in the units of the scores. For total scores,
#' multiply by the number of scores per person.
#'
#' **Absolute error.** The variance components of a person's own scores, with
#' the design without p, give the error variance of that person's mean score
#' (Brennan, 2001, Eq. 5.42). In p x i x o,
#' \deqn{\hat\sigma^2(\Delta_p) = \frac{\hat\sigma^2(i)_p}{n'_i} +
#'   \frac{\hat\sigma^2(o)_p}{n'_o} + \frac{\hat\sigma^2(io)_p}{n'_i n'_o}.}{
#'   sigma^2(Delta_p) = sigma^2(i)_p / n'_i + sigma^2(o)_p / n'_o +
#'   sigma^2(io)_p / (n'_i n'_o).}
#' For 0/1 scores in p x i with the G-study number of items, this is Lord's
#' SEM (Eq. 5.33). The components come from the expected mean squares for any
#' `method` of the G study. A more nested D-study design and finite or fixed
#' facets enter as in [d_study_general()].
#'
#' **Relative error.** The estimator depends on the D-study design:
#'
#' * With every facet crossed with persons and complete data, it uses the
#'   covariance of the person's scores with the means of the conditions over
#'   persons. The estimator is Brennan's (1998) Eq. 71 for p x (I:H), applied
#'   to the components of any such design. For p x i with many persons it is
#'   Eq. 5.36 in Brennan (2001).
#' * With every facet nested within persons, relative error is absolute error.
#' * Otherwise, as in (i:p) x o or with missing scores, it is
#'   \eqn{\hat\sigma^2(\Delta_p) - [\hat\sigma^2(\Delta) -
#'   \hat\sigma^2(\delta)]}{sigma^2(Delta_p) - [sigma^2(Delta) -
#'   sigma^2(delta)]} (Brennan, 2001, Eq. 5.43), which subtracts the same
#'   amount for every person.
#' * Without `d_sizes` in the D study, it is `NA` when persons have different
#'   conditions of a facet they share, as in p x i with missing scores.
#'
#' **Estimates below zero.** The components of one person rest on few scores
#' and can be below zero. They are kept as computed, and
#' \eqn{\hat\sigma^2(\Delta) - \hat\sigma^2(\delta)}{sigma^2(Delta) -
#' sigma^2(delta)} is taken from the ANOVA estimates of all persons as
#' computed. For balanced data, the means over persons are then the overall
#' error variances of the ANOVA estimates as computed. A person whose error
#' variance is below zero has an `NA` SEM. A person needs at least two
#' conditions of each facet.
#'
#' **Fitted SEMs.** The estimates for single persons vary a great deal from
#' sample to sample. Brennan (1998, 2001) therefore fits a quadratic in the mean
#' score to the error variances. The fitted SEMs are the square roots of its
#' values, `NA` where the quadratic is below zero. Persons with the same mean
#' score have the same fitted SEM.
#'
#' With `method = "bayes"` in the G study, the results have no credible
#' intervals: the model has the same error variances for every person.
#'
#' @returns An object of class `conditional_sem`, a list with the following
#'   elements:
#' \describe{
#'   \item{\code{results}}{A data frame with a row for each level of the
#'     object of measurement: the `level`; its number of scores, `n_scores`, and
#'     mean score, `mean_score`, in the G study; the absolute error variance,
#'     `Delta`, with its SEM, `sem_Delta`, and fitted SEM, `sem_Delta_fit`;
#'     and the same for relative error, `delta`, `sem_delta`, and
#'     `sem_delta_fit`.}
#'   \item{\code{overall}}{The error variances `Delta` and `delta` of the D
#'     study.}
#'   \item{\code{within_components}}{A matrix of the variance components of
#'     the scores of each level of the object of measurement.}
#'   \item{\code{quadratic}}{A matrix of the coefficients of the quadratics
#'     fitted to `Delta` and `delta`.}
#'   \item{\code{relative_estimator}}{`"covariance"`, `"absolute"`,
#'     `"constant"`, or `"none"`, in the order of the list under Relative
#'     error.}
#'   \item{Design information}{\code{g_design}, \code{d_design},
#'     \code{object_of_measurement}, \code{universe_sizes}, \code{d_sizes},
#'     and \code{facet_labels}, as in the D study.}
#' }
#' `plot()` returns a ggplot object, whose `data` holds the plotted SEMs. The
#' curve is the fitted SEM, and the dashed line is the overall SEM.
#'
#' @references
#' Brennan, R. L. (1998). Raw-score conditional standard errors of measurement
#' in generalizability theory. *Applied Psychological Measurement*, *22*(4),
#' 307--331. \doi{10.1177/014662169802200401}
#'
#' Brennan, R. L. (2001). *Generalizability theory*. Springer.
#'
#' Huebner, A., & Skar, G. B. (2021). Conditional standard error of
#' measurement: Classical test theory, generalizability theory and many-facet
#' Rasch measurement with applications to writing assessment. *Practical
#' Assessment, Research, and Evaluation*, *26*, Article 14.
#' \doi{10.7275/vzmm-0z68}
#'
#' @examples
#' # p x i with 0/1 scores (Brennan, 2001, Table 2.3): Lord's SEMs.
#' g_pi <- g_study_general(brennan_p_x_i, design = "p x i")
#' d_pi <- d_study_general(
#'   g_pi, object_of_measurement = "p", universe_sizes = c(i = Inf)
#' )
#' sem_pi <- conditional_sem(d_pi)
#' sem_pi
#' plot(sem_pi)
#'
#' # p x i x o with 4 items and 2 occasions, and with 8 items and 3 occasions.
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' d_4_2 <- d_study_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = c(i = 4, o = 2)
#' )
#' conditional_sem(d_4_2)
#' d_8_3 <- d_study_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = c(i = 8, o = 3)
#' )
#' conditional_sem(d_8_3)
#'
#' # p x (i:h) with 2, 4, and 2 items in the levels of h (Table 7.5).
#' g_pih <- g_study_general(
#'   brennan_p_x_i_in_h_unbalanced, design = "p x (i:h)", method = "anova"
#' )
#' d_pih <- d_study_general(
#'   g_pih, object_of_measurement = "p", universe_sizes = c(i = Inf, h = Inf)
#' )
#' conditional_sem(d_pih)$within_components
#'
#' @importFrom stats lm
#' @export
conditional_sem <- function(d_study_result) {
  if (inherits(d_study_result, "d_study_multivariate")) {
    stop(
      "conditional_sem() is for univariate studies, and d_study_result is from a ",
      "G study with variables.",
      call. = FALSE
    )
  }
  if (!inherits(d_study_result, c("d_study", "d_study_general"))) {
    stop(
      "d_study_result must be the result of d_study() or d_study_general().",
      call. = FALSE
    )
  }
  is_keyword <- inherits(d_study_result, "d_study")
  general <- if (is_keyword) d_study_result$general else d_study_result
  if (is.null(general$scores)) {
    stop(
      "d_study_result holds no scores: it is from an earlier version of ",
      "gtheorytools. Run the G study and the D study again.",
      call. = FALSE
    )
  }
  if (.latent_response(general$family)) {
    stop(
      "conditional_sem() is for the observed mean score. For dichotomous or ",
      "ordinal scores, fit the G study of the numeric scores without family.",
      call. = FALSE
    )
  }

  # The effects of the within-person design, the G-study design without the
  # object of measurement.
  object <- general$object_of_measurement
  observed_design <- general$observed_design
  scores <- general$scores
  facets <- setdiff(names(general$g_parents), object)
  facet_sets <- .design_effects(lapply(general$g_parents[facets], setdiff, object))
  object_index <- as.integer(observed_design[[object]])
  n_objects <- nlevels(observed_design[[object]])
  n_scores <- tabulate(object_index, nbins = n_objects)
  mean_scores <- as.vector(rowsum(scores, object_index)) / n_scores
  score_variance <- mean((scores - mean(scores))^2)

  # An effect with a multiplier of zero, as for a fixed facet, adds nothing.
  components <- .within_object_components(observed_design, object, facet_sets, scores)
  components <- .round_to_zero(components, score_variance)
  multipliers <- .within_object_multipliers(general, facet_sets)
  absolute <- .round_to_zero(rowSums(components * multipliers), score_variance)

  coefficients <- general$coefficient_results
  overall <- coefficients$estimate[match(c("Delta", "delta"), coefficients$quantity)]
  names(overall) <- c("Delta", "delta")
  relative_estimator <- .relative_estimator(general)
  if (relative_estimator %in% c("covariance", "constant")) {
    common <- .common_error_variance(general, facet_sets, multipliers)
  }
  if (relative_estimator == "covariance") {
    cell <- .cell_index(observed_design[facets])
    condition_means <- as.vector(rowsum(scores, cell)) / n_objects
    covariance_components <- .within_object_components(
      observed_design, object, facet_sets, scores, condition_means[cell]
    )
    relative <- .relative_error_variance(
      absolute, common, rowSums(covariance_components * multipliers), n_objects
    )
  } else {
    relative <- switch(
      relative_estimator,
      absolute = absolute,
      constant = absolute - common,
      none = rep(NA_real_, n_objects)
    )
  }
  relative <- .round_to_zero(relative, score_variance)

  quadratic <- rbind(
    Delta = .quadratic_fit(absolute, mean_scores),
    delta = .quadratic_fit(relative, mean_scores)
  )
  fitted_absolute <- .quadratic_values(quadratic["Delta", ], mean_scores)
  fitted_relative <- .quadratic_values(quadratic["delta", ], mean_scores)
  results <- data.frame(
    level = levels(observed_design[[object]]),
    n_scores = n_scores,
    mean_score = mean_scores,
    Delta = absolute,
    sem_Delta = .error_sd(absolute),
    sem_Delta_fit = .error_sd(.round_to_zero(fitted_absolute, score_variance)),
    delta = relative,
    sem_delta = .error_sd(relative),
    sem_delta_fit = .error_sd(.round_to_zero(fitted_relative, score_variance))
  )
  if (is_keyword) {
    colnames(components) <- unname(.keyword_within_effects[colnames(components)])
  }

  result <- list(
    results = results,
    overall = overall,
    within_components = components,
    quadratic = quadratic,
    relative_estimator = relative_estimator,
    g_design = d_study_result$g_design,
    d_design = d_study_result$d_design,
    object_of_measurement = object,
    universe_sizes = d_study_result$universe_sizes,
    d_sizes = d_study_result$d_sizes,
    facet_labels = d_study_result$facet_labels
  )
  class(result) <- "conditional_sem"
  return(result)
}

# The levels with an error variance below zero, as a line of printed output.
.below_zero_line <- function(variances, label) {
  n_below <- sum(variances < 0, na.rm = TRUE)
  if (n_below == 0) {
    return(character(0))
  }
  return(paste0(
    label, " error variance below zero, SEM NA: ", n_below, " of ", length(variances), "\n"
  ))
}

#' @rdname conditional_sem
#' @export
print.conditional_sem <- function(x, ..., n = 10, digits = 4) {
  cat("\n")
  cat("Conditional standard errors of measurement\n")
  cat("G-study design: ", x$g_design, "\n", sep = "")
  cat("D-study design: ", x$d_design, "\n", sep = "")
  cat("Object of measurement: ", x$object_of_measurement, "\n", sep = "")
  cat("Facets: ", paste(x$facet_labels, collapse = "; "), "\n", sep = "")
  overall_sem <- format(sqrt(x$overall), digits = digits)
  cat(
    "Overall SEM: absolute ", overall_sem[["Delta"]], ", relative ",
    overall_sem[["delta"]], "\n",
    sep = ""
  )
  cat("\n")

  results <- x$results
  columns <- c(
    "level", "n_scores", "mean_score", "sem_Delta", "sem_Delta_fit", "sem_delta",
    "sem_delta_fit"
  )
  n_shown <- min(n, nrow(results))
  print(results[seq_len(n_shown), columns], digits = digits, row.names = FALSE)
  if (n_shown < nrow(results)) {
    cat("The first ", n_shown, " of ", nrow(results), " rows of $results.\n", sep = "")
  }

  notes <- .below_zero_line(results$Delta, "Absolute")
  if (x$relative_estimator != "absolute") {
    notes <- c(notes, .below_zero_line(results$delta, "Relative"))
  }
  n_without <- sum(is.na(results$Delta))
  if (n_without > 0) {
    notes <- c(notes, paste0(
      "Too few conditions of a facet for an estimate: ", n_without, " of ",
      nrow(results), "\n"
    ))
  }
  notes <- c(notes, switch(
    x$relative_estimator,
    absolute = "Relative error is absolute error in this D-study design.\n",
    constant = "Relative error: Brennan (2001), Eq. 5.43.\n",
    none = paste0(
      "Relative error is not estimated with different conditions for each level of ",
      x$object_of_measurement, "; give d_sizes in the D study.\n"
    )
  ))
  if (length(notes) > 0) {
    cat("\n")
    cat(notes, sep = "")
  }
  return(invisible(x))
}

#' @rdname conditional_sem
#' @export
plot.conditional_sem <- function(x, quantity = c("Delta", "delta"), ...) {
  quantity <- match.arg(quantity)
  return(.plot_conditional_sem(x, quantity))
}
