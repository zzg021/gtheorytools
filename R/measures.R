# Facet measures in logits: conditional modes and SDs for random effects
# with one primary index (p, i, i:h), and centered estimates and SEs for
# fixed facets.
.facet_measures <- function(fit, design, fixed_facets) {
  primary_indices <- sub(":.*$", "", design$random_effects)
  main_effects <- design$random_effects[nchar(primary_indices) == 1]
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

  # In the order of the effects of the design
  result <- result[order(match(result$effect, names(design$lmer_terms))), ]
  effect_labels <- vapply(
    unique(result$effect), .effect_label, character(1), facet_columns = design$facet_columns
  )
  result <- data.frame(
    effect = result$effect,
    effect_label = unname(effect_labels[result$effect]),
    result[c("level", "measure", "standard_error")],
    row.names = NULL
  )
  return(result)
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
    levels_of_facet <- levels(cells[[fixed_columns[k]]])
    # Row l averages the cells of level l and subtracts the mean of all cells.
    cell_weights <- outer(levels_of_facet, as.character(cells[[fixed_columns[k]]]), `==`)
    cell_weights <- cell_weights / rowSums(cell_weights) - 1 / nrow(cells)
    combination <- cell_weights %*% cell_design
    rows[[k]] <- data.frame(
      effect = fixed_facets[k],
      level = levels_of_facet,
      measure = as.vector(combination %*% beta),
      standard_error = sqrt(rowSums((combination %*% beta_vcov) * combination))
    )
  }
  return(do.call(rbind, rows))
}
