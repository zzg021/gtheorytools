# The random effects with one primary index (p, i, i:h), which have measures.
.main_effects <- function(design) {
  primary_indices <- sub(":.*$", "", design$random_effects)
  return(design$random_effects[nchar(primary_indices) == 1])
}

# Facet measures in logits: conditional modes and SDs for random main effects,
# and centered estimates and SEs for fixed facets.
.facet_measures <- function(fit, design, fixed_facets) {
  main_effects <- .main_effects(design)
  main_terms <- unname(design$lmer_terms[main_effects])
  if (inherits(fit, "glmmTMB")) {
    modes <- .tmb_conditional_modes(fit, main_terms)
  } else {
    modes <- as.data.frame(lme4::ranef(fit, condVar = TRUE, whichel = main_terms))
  }
  result <- data.frame(
    effect = main_effects[match(as.character(modes$grpvar), main_terms)],
    level = as.character(modes$grp),
    measure = modes$condval,
    standard_error = modes$condsd
  )

  if (length(fixed_facets) > 0) {
    fixed_measures <- .fixed_facet_measures(fit, design, fixed_facets)
    result <- rbind(result, fixed_measures)
  }
  return(.label_measures(result, design))
}

# The measures in the order of the effects of the design, with their labels.
.label_measures <- function(result, design) {
  result <- result[order(match(result$effect, names(design$lmer_terms))), ]
  effect_labels <- vapply(
    unique(result$effect), .effect_label, character(1), facet_columns = design$facet_columns
  )
  result <- data.frame(
    effect = result$effect,
    effect_label = unname(effect_labels[result$effect]),
    result[setdiff(names(result), "effect")],
    row.names = NULL
  )
  return(result)
}

# Facet measures from posterior draws: the medians, SDs, and credible
# intervals of the random main effects, and of the logits of each level of a
# fixed facet less their mean. `observed_design` holds the levels of the data
# in the rows of the fit, and `fixed_part` is that of .fixed_part_draws().
.posterior_measures <- function(fit, design, fixed_facets, observed_design,
                                fixed_part, level) {
  effect_draws <- brms::ranef(fit, summary = FALSE)
  tables <- list()
  for (effect in .main_effects(design)) {
    term <- design$lmer_terms[[effect]]
    draws <- effect_draws[[term]][, , "Intercept"]
    # brms names a level by joining the levels of its facets in the fit with
    # "_"; the measures name it by the levels in the data, joined with ":".
    facets <- strsplit(term, ":", fixed = TRUE)[[1]]
    fitted_names <- do.call(paste, c(unname(as.list(fit$data[facets])), sep = "_"))
    data_facets <- names(design$model_names)[match(facets, design$model_names)]
    data_names <- do.call(
      paste, c(unname(as.list(observed_design[data_facets])), sep = ":")
    )
    first_score <- match(colnames(draws), fitted_names)
    tables[[effect]] <- data.frame(
      effect = effect, level = data_names[first_score],
      .measure_table(draws, level)
    )
  }
  for (facet in fixed_facets) {
    cell_levels <- fixed_part$cells[[facet]]
    cell_weights <- .fixed_cell_weights(cell_levels)
    tables[[facet]] <- data.frame(
      effect = facet, level = levels(cell_levels),
      .measure_table(fixed_part$logit %*% t(cell_weights), level)
    )
  }
  return(.label_measures(do.call(rbind, unname(tables)), design))
}

# The summaries of the draws of a set of measures, one column per level.
.measure_table <- function(draws, level) {
  result <- .draw_table(draws, level, rep(FALSE, ncol(draws)))
  names(result)[names(result) == "estimate"] <- "measure"
  return(result)
}

# The weights of the cells of the fixed facets in the measures of one of
# them: row l averages the cells of level l and subtracts the mean of all
# cells. `cell_levels` holds the level of that facet in each cell.
.fixed_cell_weights <- function(cell_levels) {
  result <- outer(levels(cell_levels), as.character(cell_levels), `==`)
  return(result / rowSums(result) - 1 / length(cell_levels))
}

# The conditional modes of the random terms in `main_terms` of a glmmTMB fit,
# with their conditional SDs given the model parameters: the roots of the
# diagonal of the inverse Hessian of the negative joint log density in the
# random effects, at their modes. For REML, omit the integrated grand mean
# from this Hessian to condition on its fitted value.
.tmb_conditional_modes <- function(fit, main_terms) {
  modes <- as.data.frame(glmmTMB::ranef(fit, condVar = FALSE))
  hessian <- fit$obj$env$spHess(par = fit$fit$parfull, random = TRUE)
  integrated <- names(fit$fit$parfull)[fit$obj$env$random]
  hessian <- hessian[integrated == "b", integrated == "b", drop = FALSE]
  cholesky <- Matrix::Cholesky(hessian, LDL = FALSE)
  main_rows <- which(modes$grpvar %in% main_terms)
  conditional_var <- numeric(length(main_rows))
  # Reuse the factorization and limit memory to 100 inverse columns at a time.
  for (first in seq.int(1L, length(main_rows), by = 100L)) {
    columns <- seq.int(first, min(first + 99L, length(main_rows)))
    selector <- Matrix::sparseMatrix(
      i = main_rows[columns], j = seq_along(columns), x = 1,
      dims = c(nrow(modes), length(columns))
    )
    inverse_columns <- Matrix::solve(cholesky, selector, system = "A")
    conditional_var[columns] <- Matrix::colSums(selector * inverse_columns)
  }
  result <- data.frame(
    grpvar = modes$grpvar[main_rows],
    grp = modes$grp[main_rows],
    condval = modes$condval[main_rows],
    condsd = sqrt(conditional_var)
  )
  return(result)
}

# The measures of the facets fixed in the G study. Each is a linear
# combination L beta of the fixed effects, with covariance L V L'.
.fixed_facet_measures <- function(fit, design, fixed_facets) {
  fixed_columns <- unname(design$model_names[fixed_facets])
  fixed_data <- model.frame(fit)[fixed_columns]
  first_in_cell <- !duplicated(fixed_data)
  cells <- fixed_data[first_in_cell, , drop = FALSE]
  if (inherits(fit, "glmmTMB")) {
    # The intercept of the cumulative logit model is zero, with the location
    # in the thresholds.
    beta <- glmmTMB::fixef(fit)$cond
    beta <- beta[names(beta) != "(Intercept)"]
    beta_vcov <- vcov(fit)$cond[names(beta), names(beta), drop = FALSE]
  } else {
    beta <- lme4::fixef(fit)
    beta_vcov <- as.matrix(vcov(fit))
  }
  cell_design <- lme4::getME(fit, "X")[first_in_cell, names(beta), drop = FALSE]

  rows <- vector("list", length(fixed_facets))
  for (k in seq_along(fixed_facets)) {
    cell_levels <- cells[[fixed_columns[k]]]
    combination <- .fixed_cell_weights(cell_levels) %*% cell_design
    rows[[k]] <- data.frame(
      effect = fixed_facets[k],
      level = levels(cell_levels),
      measure = as.vector(combination %*% beta),
      standard_error = sqrt(rowSums((combination %*% beta_vcov) * combination))
    )
  }
  return(do.call(rbind, rows))
}
