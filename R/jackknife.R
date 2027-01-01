# Jackknife standard errors of a G study: the levels of one facet, such as the
# persons, are deleted one at a time.

# The facet whose levels are deleted, by its symbol.
.check_jackknife <- function(jackknife, design, fixed_facets, sample_sizes, balanced,
                             method, family) {
  if (!(method %in% c("reml", "anova")) || family != "gaussian") {
    stop(
      "jackknife is for family = \"gaussian\" with method = \"reml\" or \"anova\".",
      call. = FALSE
    )
  }
  facets <- names(design$parents)
  if (!is.character(jackknife) || length(jackknife) != 1L || !(jackknife %in% facets)) {
    stop(
      "jackknife must be one facet symbol of the design: ",
      paste(facets, collapse = ", "), ".",
      .case_note(jackknife, facets),
      call. = FALSE
    )
  }
  parents <- design$parents[[jackknife]]
  if (length(parents) > 0) {
    stop(
      jackknife, " is nested within ", paste(parents, collapse = " and "),
      ". The jackknife deletes the levels of a nonnested facet.",
      call. = FALSE
    )
  }
  if (jackknife %in% fixed_facets) {
    stop("jackknife must be a random facet, and ", jackknife, " is fixed.", call. = FALSE)
  }
  if (!balanced) {
    stop(
      "jackknife requires balanced data: one score in every cell of the design, ",
      "with the same number of nested conditions in each level of their parents.",
      call. = FALSE
    )
  }
  if (sample_sizes[[jackknife]] < 3) {
    stop("jackknife requires 3 or more levels of ", jackknife, ".", call. = FALSE)
  }
  return(invisible(NULL))
}

# The T terms of .anova_table() with each level of `facet` deleted, a row for
# each level and a column for the mean and each effect. In balanced data the
# cells of an effect with this facet belong to one level each, whose squared
# totals are left out. For the other effects, every cell loses its scores from
# the deleted level.
.jackknife_t_terms <- function(dat, effect_names, facet) {
  level <- .cell_index(dat[facet])
  n_levels <- max(level)
  score <- dat$score - mean(dat$score)
  facet_sets <- c(list(character(0)), lapply(effect_names, .parse_effect))
  names(facet_sets) <- c("mean", effect_names)

  result <- matrix(
    0, nrow = n_levels, ncol = length(facet_sets), dimnames = list(NULL, names(facet_sets))
  )
  for (effect in names(facet_sets)) {
    cells <- .cell_index(dat[facet_sets[[effect]]])
    n_cells <- max(cells)
    scores_per_cell <- nrow(dat) / n_cells
    if (facet %in% facet_sets[[effect]]) {
      squared_totals <- as.vector(rowsum(score, cells))^2
      level_of_cell <- level[match(seq_len(n_cells), cells)]
      by_level <- as.vector(rowsum(squared_totals, level_of_cell)) / scores_per_cell
      result[, effect] <- sum(by_level) - by_level
    } else {
      totals <- matrix(rowsum(score, (level - 1) * n_cells + cells), n_cells, n_levels)
      remaining <- rowSums(totals) - totals
      result[, effect] <- colSums(remaining^2) /
        (scores_per_cell * (n_levels - 1) / n_levels)
    }
  }
  return(result)
}

# The variance components with each level of `facet` deleted. The data stay
# balanced without a level, so the components are the ANOVA estimates, which
# REML gives as well when all of them are above zero.
#
# The differences between the levels leave out the sampling of the other
# facets, whose mean squares have few degrees of freedom. Their part,
# `facet_vcov`, uses the normal-theory variances of the mean squares of the
# effects without `facet`, with the divisor of the method: df for REML, and
# df + 2 for ANOVA (Brennan 2001, Eq. 6.1).
#
# A D study sets estimates below zero to zero, and the components with a level
# deleted are moved by the same amount.
.jackknife_components <- function(dat, effect_names, facet, variance_component, method) {
  fitted_effects <- names(variance_component)
  anova <- .anova_table(dat, effect_names)
  ms_weights <- solve(.ems_coefficients(dat, effect_names, anova$df))
  ms_weights <- ms_weights[fitted_effects, , drop = FALSE]
  computed <- drop(ms_weights %*% anova$mean_square)

  # Every level deleted gives the same degrees of freedom and expected mean
  # squares.
  reduced <- dat[.cell_index(dat[facet]) != 1, ]
  reduced_df <- .anova_table(reduced, effect_names)$df
  reduced_weights <- solve(.ems_coefficients(reduced, effect_names, reduced_df))
  reduced_weights <- reduced_weights[fitted_effects, , drop = FALSE]
  t_terms <- .jackknife_t_terms(dat, effect_names, facet)
  mean_squares <- sweep(t_terms %*% t(.ss_weights(effect_names)), 2, reduced_df, "/")
  estimates <- mean_squares %*% t(reduced_weights)
  estimates <- sweep(estimates, 2, pmax(variance_component, 0) - computed, "+")

  denominator <- if (method == "anova") anova$df + 2 else anova$df
  ms_variance <- 2 * anova$mean_square^2 / denominator
  ms_variance[.contains_facet(effect_names, facet)] <- 0
  facet_vcov <- ms_weights %*% (ms_variance * t(ms_weights))

  # With a component at zero, the other REML estimates differ from the ANOVA
  # estimates.
  if (method == "reml" && any(computed < 0)) {
    warning(
      "With a variance component at zero, the jackknife standard errors need ",
      "method = \"anova\"; returning NA.",
      call. = FALSE
    )
    estimates[] <- NA_real_
  }
  return(list(facet = facet, estimates = estimates, facet_vcov = facet_vcov))
}

# The covariance matrix of functions of the components. `values` has each
# function in a column, computed from the components with each level deleted,
# and `gradients` has its derivatives in the components in a row, for the part
# of the other facets.
.jackknife_vcov <- function(jackknife, values, gradients) {
  n_levels <- nrow(values)
  from_levels <- (n_levels - 1)^2 / n_levels * cov(values)
  from_facets <- gradients %*% jackknife$facet_vcov %*% t(gradients)
  return(from_levels + from_facets)
}
