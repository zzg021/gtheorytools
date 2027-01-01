# The printed facets of a D study: random, finite, or fixed, with their sizes.
# `shown_names` gives how each facet is shown, and d_sizes = NULL is the
# G-study pattern of unbalanced data.
.d_facet_labels <- function(facet_status, universe_sizes, d_sizes, fixed_facets,
                            shown_names) {
  result <- character(length(facet_status))

  for (k in seq_along(facet_status)) {
    facet <- names(facet_status)[k]
    status <- facet_status[[facet]]
    if (is.null(d_sizes)) {
      result[k] <- paste0(shown_names[[facet]], " random (G-study pattern)")
      next
    }
    sizes <- paste0("n' = ", d_sizes[[facet]])
    if (status == "finite") {
      sizes <- paste0(sizes, ", N' = ", universe_sizes[[facet]])
    }
    if (status == "fixed") {
      sizes <- paste0("n' = N' = ", d_sizes[[facet]])
      if (facet %in% fixed_facets) {
        status <- "fixed in the G study"
      }
    }
    result[k] <- paste0(shown_names[[facet]], " ", status, " (", sizes, ")")
  }

  return(result)
}

# Posterior draws of the components times a matrix of coefficients, with the
# logistic residual, a part of the components in `residual`, set apart:
# it adds `residual_after` to every draw. Both are zero for continuous scores.
.scale_draws <- function(draws, coefficients, residual, residual_after) {
  result <- sweep(draws, 2, residual) %*% coefficients
  return(sweep(result, 2, residual_after, "+"))
}

# The D-study steps that do not depend on d_sizes: checks on the G-study
# result, object of measurement, universe sizes, and design; recoding; and the
# single-observation components. compare_d_studies_general() runs them once
# for all sample sizes. With `cut_score`, they include the grand mean of the
# G-study scores and the weights of the G-study components in its error
# variance.
.prepare_d_study <- function(g_study_result, object_of_measurement, universe_sizes,
                             d_design, cut_score) {
  .validate_g_study_result(g_study_result, "g_study_general")
  design <- .resolve_d_study_design(g_study_result, object_of_measurement, d_design)
  object_of_measurement <- design$object_of_measurement
  facet_names <- setdiff(names(g_study_result$parents), object_of_measurement)
  fixed_facets <- g_study_result$fixed_facets
  facet_columns <- g_study_result$facet_columns
  universe_sizes <- .fill_fixed_facet_sizes(
    universe_sizes, "universe_sizes", g_study_result$sample_sizes[fixed_facets],
    facet_columns
  )
  universe_values <- .check_size_vector(
    universe_sizes, "universe_sizes", facet_names
  )[facet_names]

  draws <- g_study_result$variance_component_draws
  se_available <- !is.null(draws) ||
    all(is.finite(g_study_result$variance_component_vcov))
  # Facets fixed in the G study are fixed in every D study, so they are
  # checked once here for all sizes.
  .check_g_fixed_facet_nesting(fixed_facets, design, facet_columns)
  recoded <- .recode_variance_components(
    g_study_result$variance_component, g_study_result$variance_component_vcov,
    design$d_parents, fixed_facets
  )
  variance_component <- recoded$variance_component
  variance_component_vcov <- recoded$variance_component_vcov
  # From a Bayesian G study, each linear step is applied to every posterior
  # draw, and the estimates are the medians of the result.
  if (!is.null(draws)) {
    draws <- draws %*% t(recoded$weights)
    variance_component <- .draw_medians(draws)
    has_two_levels <- g_study_result$bayes_settings$has_two_levels
    variance_component_vcov <- .draw_vcov(
      draws, .uses_two_levels(recoded$weights, has_two_levels)
    )
  }
  effects <- names(variance_component)
  effect_labels <- vapply(effects, .effect_label, character(1), facet_columns = facet_columns)
  # The labels of the G-study components summed into each D-study component.
  source_effects <- vapply(
    recoded$component_sources,
    function(sources) {
      labels <- vapply(sources, .effect_label, character(1), facet_columns = facet_columns)
      return(paste(labels, collapse = " + "))
    },
    character(1)
  )

  # The last effect contains every facet. Its logistic residual stays error
  # for any universe sizes, separately from the modeled components.
  latent_residual <- numeric(length(effects))
  names(latent_residual) <- effects
  if (.latent_response(g_study_result$family)) {
    latent_residual[length(effects)] <- pi^2 / 3
  }
  weights <- .single_obs_weights(effects, universe_values, object_of_measurement)
  single_obs <- matrix(
    weights %*% (variance_component - latent_residual) + latent_residual,
    nrow = 1, dimnames = list(NULL, effects)
  )
  single_obs_cov <- .linear_combination_vcov(weights, variance_component_vcov)
  single_obs_draws <- NULL
  without_sd <- NULL
  if (!is.null(draws)) {
    single_obs_draws <- .scale_draws(draws, t(weights), latent_residual, latent_residual)
    single_obs[1, ] <- .draw_medians(single_obs_draws)
    without_sd <- .uses_two_levels(weights %*% recoded$weights, has_two_levels)
    single_obs_cov <- .draw_vcov(single_obs_draws, without_sd)
  }
  single_obs_results <- .component_table(
    single_obs, single_obs_cov, "single_obs_estimate", effect_labels, source_effects
  )
  level <- g_study_result$bayes_settings$level
  if (!is.null(draws)) {
    single_obs_results <- .add_intervals(single_obs_results, single_obs_draws, level)
  }

  grand_mean <- NULL
  mean_weights <- NULL
  if (!is.null(cut_score)) {
    .check_cut_score(cut_score, g_study_result)
    grand_mean <- g_study_result$grand_mean
    if (is.null(grand_mean)) {
      grand_mean <- mean(g_study_result$scores)
    }
    mean_weights <- .grand_mean_error_weights(
      g_study_result, universe_values, object_of_measurement
    )
  }

  return(list(
    g_study_result = g_study_result,
    facet_names = facet_names,
    universe_sizes = universe_values,
    design = design,
    se_available = se_available,
    component_mapping = recoded$component_mapping,
    variance_component = variance_component,
    variance_component_vcov = variance_component_vcov,
    effect_labels = effect_labels,
    source_effects = source_effects,
    object_of_measurement = object_of_measurement,
    single_obs = single_obs,
    single_obs_cov = single_obs_cov,
    single_obs_results = single_obs_results,
    latent_residual = latent_residual,
    single_obs_draws = single_obs_draws,
    without_sd = without_sd,
    level = level,
    component_weights = weights %*% recoded$weights,
    cut_score = cut_score,
    grand_mean = grand_mean,
    mean_weights = mean_weights
  ))
}

# A cut score is in the units of the scores, and Phi(lambda) is estimated
# from the grand mean of the scores and the covariance matrix of the
# estimated components.
.check_cut_score <- function(cut_score, g_study_result) {
  if (!is.numeric(cut_score) || length(cut_score) == 0L || !all(is.finite(cut_score))) {
    stop("cut_score must be a vector of finite numbers.", call. = FALSE)
  }
  if (.latent_response(g_study_result$family)) {
    stop(
      "cut_score is in the units of the scores, and with family = \"",
      g_study_result$family, "\" the D study describes the latent response.",
      call. = FALSE
    )
  }
  if (!is.null(g_study_result$variance_component_draws)) {
    stop(
      "cut_score needs a G study with method = \"reml\" or \"anova\".",
      call. = FALSE
    )
  }
  if (!is.null(g_study_result$jackknife)) {
    stop("cut_score needs a G study without jackknife.", call. = FALSE)
  }
  if (is.null(g_study_result$scores) && is.null(g_study_result$grand_mean)) {
    stop(
      "cut_score needs the mean of all scores: give grand_mean to ",
      "g_study_from_summary().",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# A D study that repeats the G-study pattern of unbalanced data has the
# G-study design and every facet random: unequal numbers of conditions make
# the finite-universe factors (1 - n'/N') differ across levels.
.check_pattern_d_study <- function(design, universe_sizes) {
  same_nesting <- vapply(
    names(design$g_parents),
    function(facet) setequal(design$d_parents[[facet]], design$g_parents[[facet]]),
    logical(1)
  )
  if (!all(same_nesting)) {
    stop(
      "Without d_sizes, the D study repeats the G-study pattern of these ",
      "unbalanced data, so d_design must be the G-study design (",
      design$g_design, "). Give d_sizes for a balanced D study in another design.",
      call. = FALSE
    )
  }
  if (any(is.finite(universe_sizes))) {
    stop(
      "Without d_sizes, the D study repeats the G-study pattern of these ",
      "unbalanced data, which requires every universe size to be Inf. Give ",
      "d_sizes for a balanced D study with finite universes.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# The D study that repeats the G-study pattern of unbalanced data: its
# mean-score multipliers and relative-error weights.
.pattern_d_study <- function(prepared) {
  g_study_result <- prepared$g_study_result
  .check_pattern_d_study(prepared$design, prepared$universe_sizes)

  object_of_measurement <- prepared$object_of_measurement
  multipliers <- .pattern_multipliers(
    g_study_result$observed_design, names(prepared$variance_component),
    object_of_measurement
  )
  delta_weight <- multipliers$relative / multipliers$absolute
  delta_weight[object_of_measurement] <- 0
  facet_status <- rep("random", length(prepared$facet_names))
  names(facet_status) <- prepared$facet_names

  return(list(
    multiplier = multipliers$absolute,
    delta_weight = delta_weight,
    facet_status = facet_status
  ))
}

# The sizes of equal error (see .equal_error_rows()) of each facet with an
# infinite universe of generalization, in the single-observation components.
# The components that contain a facet have their multipliers at n' = 1 of that
# facet, and the logistic residual is in the last component, which contains
# every facet. From posterior draws, the size is computed for each draw.
.equal_error_sizes <- function(prepared, d_values, multiplier, coefficient_weights) {
  object_of_measurement <- prepared$object_of_measurement
  effects <- colnames(prepared$single_obs)
  error_weights <- coefficient_weights[c("delta", "Delta"), effects, drop = FALSE]
  components <- prepared$single_obs[1, ] - prepared$latent_residual
  draws <- prepared$single_obs_draws
  combination_vcov <- function(weights) {
    return(.linear_combination_vcov(weights, prepared$single_obs_cov))
  }

  facets <- names(d_values)
  facets <- facets[is.infinite(prepared$universe_sizes[facets])]
  tables <- list()
  for (facet in facets) {
    contains <- .contains_facet(effects, facet)
    if (all(contains | colSums(error_weights) == 0)) {
      next
    }
    sizes_one <- d_values
    sizes_one[[facet]] <- 1
    multiplier_one <- .d_mean_multiplier(
      prepared$single_obs, prepared$universe_sizes, sizes_one,
      prepared$design$d_parents, object_of_measurement
    )
    decreasing_weights <- sweep(error_weights, 2, multiplier_one[effects] * contains, "*")
    rest_weights <- sweep(error_weights, 2, multiplier[effects] * !contains, "*")
    residual <- error_weights %*% prepared$latent_residual / prod(sizes_one)
    decreasing <- (decreasing_weights %*% components + residual)[, 1]
    rest <- (rest_weights %*% components)[, 1]
    rows <- .equal_error_rows(
      facet, decreasing, rest, decreasing_weights, rest_weights, combination_vcov
    )
    if (!is.null(rows) && !is.null(draws)) {
      errors <- rows$quantity
      decreasing_draws <- .scale_draws(
        draws, t(decreasing_weights[errors, , drop = FALSE]), prepared$latent_residual,
        residual[errors, 1]
      )
      rest_draws <- .scale_draws(
        draws, t(rest_weights[errors, , drop = FALSE]), prepared$latent_residual, 0
      )
      size_draws <- decreasing_draws / rest_draws
      uses_component <- decreasing_weights[errors, , drop = FALSE] != 0 |
        rest_weights[errors, , drop = FALSE] != 0
      rows <- data.frame(
        rows[c("facet", "quantity")],
        .draw_table(
          size_draws, prepared$level, .uses_two_levels(uses_component, prepared$without_sd)
        )
      )
    }
    tables[[facet]] <- rows
  }
  return(do.call(rbind, unname(tables)))
}

# A comparison needs only coefficients, derivatives, and any cut score.
# With d_sizes = NULL the study repeats the observed pattern of scores.
.evaluate_d_study <- function(prepared, d_sizes, comparison = FALSE) {
  g_study_result <- prepared$g_study_result
  universe_values <- prepared$universe_sizes
  object_of_measurement <- prepared$object_of_measurement

  if (is.null(d_sizes)) {
    pattern <- .pattern_d_study(prepared)
    d_values <- NULL
    facet_status <- pattern$facet_status
    multiplier <- pattern$multiplier
    delta_weight <- pattern$delta_weight
  } else {
    fixed_facets <- g_study_result$fixed_facets
    d_sizes <- .fill_fixed_facet_sizes(
      d_sizes, "d_sizes", g_study_result$sample_sizes[fixed_facets],
      g_study_result$facet_columns
    )
    d_values <- .check_d_study_sizes(
      universe_values, d_sizes, prepared$facet_names, g_study_result$facet_columns
    )
    facet_status <- .d_facet_status(universe_values, d_values)
    .check_fixed_facets(facet_status, d_values, g_study_result, prepared$design)
    multiplier <- .d_mean_multiplier(
      prepared$single_obs, universe_values, d_values, prepared$design$d_parents,
      object_of_measurement
    )
    delta_weight <- NULL
  }
  residual_multiplier <- multiplier[colnames(prepared$single_obs)]
  if (!is.null(d_sizes)) {
    residual_multiplier <- 1 / prod(d_values)
  }
  d_mean <- prepared$single_obs
  d_mean[1, ] <- (d_mean[1, ] - prepared$latent_residual) * multiplier[colnames(d_mean)] +
    prepared$latent_residual * residual_multiplier
  d_mean_cov <- NULL
  d_mean_draws <- NULL
  if (!is.null(prepared$single_obs_draws)) {
    scaling <- diag(multiplier[colnames(d_mean)], nrow = ncol(d_mean))
    dimnames(scaling) <- list(colnames(d_mean), colnames(d_mean))
    d_mean_draws <- .scale_draws(
      prepared$single_obs_draws, scaling, prepared$latent_residual,
      prepared$latent_residual * residual_multiplier
    )
    without_sd <- prepared$without_sd & multiplier[colnames(d_mean)] != 0
    if (!comparison) {
      d_mean_cov <- .draw_vcov(d_mean_draws, without_sd)
    }
  } else {
    d_mean_cov <- .d_mean_vcov(prepared$single_obs, prepared$single_obs_cov, multiplier)
  }

  coefficients <- .g_coefficient_weights(d_mean, object_of_measurement, delta_weight)
  coefficient_weights <- coefficients$weights
  # The derivatives of G and Phi in the single-observation components.
  coefficient_gradients <- sweep(
    coefficient_weights[c("G", "Phi"), , drop = FALSE], 2, multiplier[colnames(d_mean)], "*"
  )
  error_gradients <- sweep(
    coefficient_weights[c("delta", "Delta"), , drop = FALSE], 2,
    multiplier[colnames(d_mean)], "*"
  )
  error_sources <- .error_source_table(
    d_mean, coefficient_weights, object_of_measurement, prepared$effect_labels
  )
  # The coefficients of the G-study components in the mean-score components.
  mean_score_weights <- multiplier[colnames(d_mean)] * prepared$component_weights
  coefficient_draws <- NULL
  coefficient_jackknife <- NULL
  if (is.null(d_mean_draws)) {
    coefficient_results <- .g_coefficient(coefficients, d_mean_cov)
    jackknife <- g_study_result$jackknife
    if (!is.null(jackknife)) {
      # G and Phi with each level deleted, in place of their derivatives in
      # the components of the deleted facet.
      deleted <- jackknife$estimates[, colnames(mean_score_weights), drop = FALSE]
      coefficient_jackknife <- .g_coefficient_draws(
        deleted %*% t(mean_score_weights), coefficient_weights
      )[, c("G", "Phi")]
      vcov <- .jackknife_vcov(
        jackknife, coefficient_jackknife,
        coefficient_weights[c("G", "Phi"), ] %*% mean_score_weights
      )
      rows <- match(c("G", "Phi"), coefficient_results$quantity)
      coefficient_results$standard_error[rows] <- sqrt(diag(vcov))
    }
  } else {
    coefficient_draws <- .g_coefficient_draws(d_mean_draws, coefficient_weights)
    coefficients_without_sd <- .coefficients_without_sd(coefficient_weights, without_sd)
    coefficient_results <- data.frame(
      quantity = colnames(coefficient_draws),
      .draw_table(coefficient_draws, prepared$level, coefficients_without_sd)
    )
  }

  # tau and Delta as linear functions of the G-study components, for
  # Phi(lambda).
  cut_score_results <- NULL
  mean_variance <- NULL
  if (!is.null(prepared$cut_score)) {
    component_names <- colnames(d_mean)
    g_effects <- colnames(prepared$component_weights)
    g_vcov <- g_study_result$variance_component_vcov[g_effects, g_effects, drop = FALSE]
    cut_score_results <- .cut_score_table(
      prepared$cut_score, prepared$grand_mean,
      g_study_result$variance_component[g_effects], g_vcov,
      as.vector(coefficient_weights["tau", ] %*% mean_score_weights),
      as.vector(coefficient_weights["Delta", ] %*% mean_score_weights),
      prepared$mean_weights[g_effects]
    )
    mean_variance <- sum(
      prepared$mean_weights[g_effects] * g_study_result$variance_component[g_effects]
    )
  }
  eap_note <- NULL
  if (.has_eap_reliability(g_study_result)) {
    if (is.null(coefficient_draws)) {
      eap_row <- .eap_coefficient(
        g_study_result, object_of_measurement, d_values, prepared$se_available
      )
    } else {
      eap_draws <- .eap_draws(g_study_result, object_of_measurement, d_values)
      coefficient_draws <- cbind(coefficient_draws, EAP = eap_draws)
      eap_row <- data.frame(
        quantity = "EAP",
        .draw_table(cbind(eap_draws[!is.na(eap_draws)]), prepared$level, FALSE)
      )
    }
    coefficient_results <- rbind(coefficient_results, eap_row)
    eap_note <- .eap_note(g_study_result, object_of_measurement)
  }

  if (comparison) {
    return(list(
      coefficient_results = coefficient_results,
      coefficient_gradients = coefficient_gradients,
      error_gradients = error_gradients,
      error_sources = error_sources,
      coefficient_draws = coefficient_draws,
      coefficient_jackknife = coefficient_jackknife,
      cut_score_results = cut_score_results
    ))
  }

  shown_names <- vapply(
    prepared$facet_names, .facet_display, character(1),
    facet_columns = g_study_result$facet_columns
  )
  facet_labels <- .d_facet_labels(
    facet_status, universe_values, d_values, g_study_result$fixed_facets, shown_names
  )

  d_mean_results <- .component_table(
    d_mean, d_mean_cov, "mean_score_estimate", prepared$effect_labels,
    prepared$source_effects
  )
  if (is.null(d_sizes)) {
    d_mean_results$divisor <- unname(1 / multiplier[d_mean_results$effect])
    d_mean_results$delta_weight <- unname(delta_weight[d_mean_results$effect])
  }
  if (is.null(d_mean_draws)) {
    precision_results <- .precision_table(coefficient_results)
  } else {
    d_mean_results <- .add_intervals(d_mean_results, d_mean_draws, prepared$level)
    precision_draws <- .precision_quantities(
      coefficient_draws[, "tau"], coefficient_draws[, "delta"], coefficient_draws[, "Delta"]
    )
    precision_results <- data.frame(
      quantity = .precision_names,
      .draw_table(
        precision_draws, prepared$level, .precision_without_sd(coefficients_without_sd)
      )
    )
  }

  equal_error_results <- NULL
  if (!is.null(d_sizes)) {
    equal_error_results <- .equal_error_sizes(
      prepared, d_values, multiplier, coefficient_weights
    )
  }

  result <- list(
    g_design = prepared$design$g_design,
    d_design = prepared$design$d_design,
    object_of_measurement = object_of_measurement,
    component_mapping = prepared$component_mapping,
    d_variance_component = prepared$variance_component,
    d_variance_component_vcov = prepared$variance_component_vcov,
    single_obs = prepared$single_obs,
    single_obs_vcov = prepared$single_obs_cov,
    single_obs_results = prepared$single_obs_results,
    d_mean = d_mean,
    d_mean_vcov = d_mean_cov,
    d_mean_results = d_mean_results,
    error_sources = error_sources,
    coefficient_results = coefficient_results,
    coefficient_gradients = coefficient_gradients,
    error_gradients = error_gradients,
    precision_results = precision_results,
    equal_error_results = equal_error_results,
    cut_score_results = cut_score_results,
    grand_mean = prepared$grand_mean,
    grand_mean_variance = mean_variance,
    universe_sizes = universe_values,
    d_sizes = d_values,
    facet_status = facet_status,
    facet_labels = facet_labels,
    se_available = prepared$se_available,
    family = g_study_result$family,
    eap_note = eap_note,
    scores = g_study_result$scores,
    observed_design = g_study_result$observed_design,
    g_parents = prepared$design$g_parents,
    d_parents = prepared$design$d_parents,
    coefficient_draws = coefficient_draws,
    coefficient_jackknife = coefficient_jackknife,
    level = prepared$level
  )
  class(result) <- "d_study_general"
  return(result)
}

#' Decision (D) Study from `g_study_general()`
#'
#' Computes D-study variance components, error variances, and the
#' generalizability (G) and dependability (Phi) coefficients for one object
#' of measurement and one set of facet sample sizes. Standard errors use the
#' G-study covariance matrix and the delta method. From a G study with
#' `method = "bayes"`, the D study is computed for each posterior draw, and
#' with `jackknife`, G and Phi are computed with each level of its facet
#' deleted.
#'
#' @param g_study_result The object returned by [g_study_general()].
#' @param object_of_measurement The symbol of the facet whose levels are
#'   measured, usually `"p"` for persons: a nonnested facet that is random in
#'   the G study.
#' @param universe_sizes Universe sizes N' of the other facets, named by
#'   facet symbol: whole numbers or `Inf` for an infinite universe. Facets
#'   fixed in the G study may be omitted.
#' @param d_sizes D-study sample sizes n', whole numbers named as in
#'   `universe_sizes`, with `1 <= n' <= N'`. For a nested facet, n' is the
#'   number of conditions in each level of the facets it is nested within.
#'   `Inf`, for a facet with an infinite universe, gives the limit as its
#'   number of conditions grows.
#'   `NULL`, the default, repeats the G study: its sample sizes for balanced
#'   data, and its pattern of scores for unbalanced data (see Unbalanced data).
#' @param d_design The D-study design, a design string with the facets of the
#'   G-study design, written as `design` in [g_study_general()], such as
#'   `"p x (i:o)"`. Defaults to the G-study design, and may be more nested:
#'   each facet is nested within at least the facets it is nested within in
#'   the G study.
#' @param weights For a G study with variables, the weights of the variables
#'   in the composite, in the order of the variables or named by them. The
#'   default is proportional to the number of conditions of each variable in
#'   the D study (see Multivariate D studies).
#' @param cut_score Optional numeric vector of cut scores for
#'   \eqn{\Phi(\lambda)}, in score units. Use a univariate G study of
#'   observed scores fitted by REML or ANOVA without `jackknife`, or supply
#'   `grand_mean` in [g_study_from_summary()].
#'
#' @section Coefficients:
#' The output labels `tau`, `delta`, and `Delta` denote universe-score
#' variance \eqn{\sigma^2(\tau)}, relative error variance
#' \eqn{\sigma^2(\delta)}, and absolute error variance
#' \eqn{\sigma^2(\Delta)}, respectively. The coefficients are
#' \deqn{G = \frac{\sigma^2(\tau)}{\sigma^2(\tau) + \sigma^2(\delta)},
#'   \qquad
#'   \Phi = \frac{\sigma^2(\tau)}{\sigma^2(\tau) + \sigma^2(\Delta)}}{
#'   G = tau / (tau + delta); Phi = tau / (tau + Delta).}
#' G is the generalizability coefficient for relative decisions, such as
#' ranking persons. Phi is the dependability coefficient for absolute
#' decisions, such as comparing scores with a cut score.
#'
#' @section Error SDs, ratios, and cut scores:
#' `precision_results` reports relative and absolute error SDs in score
#' units (logits for latent responses). For relative error the signal-noise
#' ratio is \eqn{\tau / \delta = G / (1 - G)} and the error-tolerance ratio
#' is \eqn{\sqrt{\delta / \tau}}{sqrt(delta / tau)}. For absolute error,
#' replace \eqn{\delta} and G by \eqn{\Delta} and \eqn{\Phi}
#' (Brennan, 2001, Sec. 2.5.1, Kane, 1996).
#'
#' For a cut score \eqn{\lambda}, let \eqn{T = \tau + (\mu - \lambda)^2}
#' be the mean squared distance of universe scores from the cut score.
#' The index of dependability (Brennan & Kane, 1977) and error-tolerance
#' ratio are
#' \deqn{\Phi(\lambda) = \frac{T}{T + \Delta}, \qquad
#' E/T(\lambda) = \sqrt{\Delta / T}.}{
#' Phi(lambda) = T / (T + Delta), E/T(lambda) = sqrt(Delta / T).}
#' Following Brennan (2001, Eqs. 2.53 to 2.55), the estimate of
#' \eqn{(\mu - \lambda)^2} is
#' \eqn{(\bar X - \lambda)^2 - \hat\sigma^2(\bar X)}{(X-bar - lambda)^2 - Var(X-bar)}.
#' The package uses the sample sizes of the G study because that study
#' supplies the grand mean. Its sampling variance also enters the SEs.
#' For unbalanced scores all universe sizes must be infinite.
#' The corrected squared distance can be negative. If the resulting
#' estimate of \eqn{T} is negative, both indices are `NA` with a warning.
#'
#' @section Limits and sizes of equal error:
#' For a facet with an infinite universe, hold other sizes and composite
#' weights fixed. Each error variance has the form \eqn{A + B/n'}, where
#' \eqn{B/n'} comes from effects containing this facet. Use `n' = Inf` to
#' obtain the limiting error variance \eqn{A} and the corresponding
#' coefficients and SEs. The facet remains random.
#'
#' When both parts are positive they are equal at \eqn{n' = B/A}, where
#' the error variance is twice its limit. This size need not be an integer.
#' A near-zero estimate of A makes the ratio unstable. An error with no
#' component outside the facet has no row in `equal_error_results`.
#' For a composite, the size must be common to all variables. If an error
#' variance reaches zero, its correlations and effective weights are undefined.
#'
#' @details
#' A facet is random when N' is infinite, finite when `n' < N' < Inf`, and
#' fixed when `n' = N'` is finite. D-study effects are named as in
#' [g_study_general()] (`pr:t`). Recoding to a more nested design adds each
#' G-study component to the D-study effect that contains its facets and the
#' facets they are nested within; `component_mapping` lists the sums.
#'
#' @section Unbalanced data:
#' For unbalanced data, with every universe size `Inf` and `d_design` the
#' G-study design, `d_sizes = NULL` gives the D study with the G-study
#' pattern: the same numbers of conditions and the same missing scores, as
#' when a new form keeps a test's unequal numbers of items per passage
#' (Brennan, 2001, Sec. 7.2). The mean score of each level of the object of
#' measurement, such as a person, weights each cell of an effect by its share
#' of that level's scores, and each mean-score component is the variance
#' component divided by the `divisor` column: the reciprocal of the mean, over
#' the levels, of the sum of the squared weights. With persons as the object
#' of measurement, the divisor is the harmonic mean of the numbers of items
#' per person in i:p and in p x i with missing scores, and \eqn{n_{i+}} or
#' \eqn{n_{i+}^2 / \sum_h n_{i:h}^2} in p x (i:h) (Eqs. 7.18, 7.27-7.29, and
#' 7.41). `delta_weight` gives the share of each component in relative error,
#' for which \eqn{\sigma^2(\tau) + \sigma^2(\delta)} is the expected variance
#' of the mean scores. Effects without the object of measurement enter
#' relative error when the levels have different patterns, as with missing
#' scores (Eq. 7.45).
#'
#' @section Multivariate D studies:
#' For a G study with variables, each element of the matrices of
#' universe-score, relative-error, and absolute-error components over the
#' variables (Brennan, 2001, Sec. 10.1) is computed as in a univariate D
#' study: a variance with the sizes of its variable, and a covariance with
#' the sizes of the linked facets. A facet nested within the variables in the
#' D study may have a size for each variable, named by the levels of the
#' variable facet, as in `d_sizes = list(i = c("1" = 3, "2" = 4, "3" = 3))`;
#' `universe_sizes` takes the same form. In a more nested `d_design`, a
#' facet may become nested within the variables, as in `"p x (i:v)"` from
#' `"p x i x v"`, and the covariance components of its effects drop out.
#'
#' `d_sizes = NULL` repeats the G study. For unbalanced data it repeats the
#' pattern of scores, with every universe size `Inf` and `d_design` the
#' G-study design (Brennan, 2001, Sec. 11.2). Each variable then has the D
#' study of its scores (see Unbalanced data). Covariances use the pattern
#' over the levels of the object of measurement with scores on both
#' variables, as in Brennan's Eq. 11.47.
#'
#' The composite of the variables with weights w has universe-score variance
#' \eqn{w' \Sigma_\tau w}{w' Sigma_tau w}, and its error variances and
#' coefficients are formed in the same way (Eqs. 10.25 to 10.33). By default
#' the weights are proportional to the number of conditions of each
#' variable, the product of n' over the facets nested within the variables
#' or, with the G-study pattern, the number of their distinct conditions in
#' the data, and so are equal when every facet is linked. Any weights may
#' be given, such as `c(1, -1)` for a difference score. Supply explicit
#' `weights` when a facet nested within the variables has size `Inf`.
#' The composite of each effect uses the original estimates. A negative
#' composite variance is then set to zero.
#' The effective weight of a variable is its share of the composite variance
#' (Eq. 10.34).
#'
#' From a G study with `method = "bayes"`, every quantity is computed for each
#' posterior draw and summarized by its median, with the D study of the ANOVA
#' estimates beside it and its medians under two other priors (see Bayesian
#' multivariate estimates in [g_study_general()]).
#'
#' @section Dichotomous and ordinal scores:
#' With `family = "binomial"` or `"ordinal"` in the G study, the D study
#' describes the mean latent response: `tau`, `delta`, and `Delta` are in
#' squared logits, and G and Phi are its coefficients (Choi, 2013,
#' Eqs. 28-32). The logistic residual \eqn{\pi^2 / 3} has SE zero and
#' contributes to both error variances, divided by the number of scores per
#' object, including when every facet is fixed.
#'
#' In `p x i` and `i:p`, `EAP` is the reliability of the posterior mean of
#' the object's effect given its total score,
#' \deqn{\frac{\mathrm{Var}(E[\theta \mid T])}{\sigma^2(p)},}{
#'   Var(E[theta | T]) / sigma^2(p),}
#' the squared correlation of the effect with its posterior mean. With items
#' fixed in the G study, it is for those items; with random items, it is
#' averaged over forms of n' items with known effects. In `i:p` fitted in
#' the G study, the scores share one distribution given the person effect.
#' With the G-study pattern, it is also averaged over the numbers of scores
#' per person.
#' For ordinal scores, the total is the sum of the category numbers, and
#' `EAP` is the reliability of the estimate read from a table of total
#' scores.
#'
#' From a G study with `method = "bayes"`, `EAP` is computed at the parameters
#' of each posterior draw. With random items, each draw averages 20 forms. For
#' ordinal scores, `EAP` uses 1000 evenly spaced draws, and the others are `NA`
#' in `coefficient_draws`. With 20 items in four categories this takes about
#' half a minute for each D study.
#'
#' @returns An object of class `d_study_general`, a list with the following
#'   elements:
#' \describe{
#'   \item{\code{coefficient_results}}{A data frame with estimates and
#'     standard errors for `tau`, `delta`, `Delta`, `G`, and `Phi`, and for
#'     `EAP` where it is defined (see Dichotomous and ordinal scores). From a
#'     G study with `method = "bayes"`, this table and the tables of
#'     components give posterior medians, posterior standard deviations, and
#'     the bounds of the credible intervals, `lower` and `upper`.}
#'   \item{\code{coefficient_jackknife}}{From a G study with `jackknife`, G and
#'     Phi with each level of its facet deleted.}
#'   \item{\code{coefficient_draws}, \code{level}}{From a G study with
#'     `method = "bayes"`, the matrix of posterior draws of `tau`, `delta`,
#'     `Delta`, `G`, and `Phi`, and of `EAP` where it is defined, and the level
#'     of the credible intervals.}
#'   \item{\code{precision_results}}{A data frame with estimates and standard
#'     errors of the error SDs `sigma(delta)` and `sigma(Delta)`, the
#'     signal-noise ratios `S/N(delta)` and `S/N(Delta)`, and the
#'     error-tolerance ratios `E/T(delta)` and `E/T(Delta)`.}
#'   \item{\code{equal_error_results}}{With `d_sizes`, a data frame with a
#'     row for each facet with an infinite universe and for `delta` and
#'     `Delta` (`quantity`): the n' of that facet at which the error variance
#'     that decreases with it equals the rest (`estimate`), with its standard
#'     error; `NULL` when no error variance has both parts.}
#'   \item{\code{cut_score_results}, \code{grand_mean},
#'     \code{grand_mean_variance}}{With `cut_score`, a data frame with a row
#'     for each cut score: the estimate of \eqn{(\mu - \lambda)^2}
#'     (`squared_difference`), `error_tolerance` for \eqn{E/T(\lambda)},
#'     `Phi_lambda`, and their `se_` columns; the grand mean of the G-study
#'     scores; and its error variance.}
#'   \item{\code{single_obs_results}}{A data frame of single-observation
#'     variance components and standard errors.}
#'   \item{\code{d_mean_results}}{A data frame of mean-score variance
#'     components and standard errors, with `divisor` and `delta_weight` for
#'     the G-study pattern of unbalanced data.}
#'   \item{\code{error_sources}}{A data frame with the part of each mean-score
#'     component in `delta` and in `Delta`, without the component of the object
#'     of measurement.}
#'   \item{\code{d_variance_component}}{Variance components after recoding
#'     to the D-study design.}
#'   \item{\code{single_obs}, \code{d_mean}}{The single-observation and
#'     mean-score component estimates as one-row matrices.}
#'   \item{\code{d_variance_component_vcov}, \code{single_obs_vcov},
#'     \code{d_mean_vcov}}{Covariance matrices for the corresponding component
#'     estimates, with `NA` for the components that use a G-study component
#'     without a standard error.}
#'   \item{\code{coefficient_gradients}, \code{error_gradients}}{Matrices
#'     with the derivatives of G and Phi, and of `delta` and `Delta`, with
#'     respect to the single-observation components.}
#'   \item{Design information}{\code{g_design}, \code{d_design},
#'     \code{object_of_measurement}, \code{component_mapping},
#'     \code{universe_sizes}, \code{d_sizes}, \code{facet_status}, and
#'     \code{facet_labels}. `d_sizes` is `NULL` for the G-study pattern of
#'     unbalanced data.}
#'   \item{\code{se_available}}{Whether every G-study component has a
#'     standard error. Where one has none, such as a component estimated at
#'     zero, the standard errors of the quantities that use it are `NA`.}
#'   \item{\code{family}}{The family of the G study.}
#'   \item{\code{scores}, \code{observed_design}, \code{g_parents},
#'     \code{d_parents}}{The observed scores and their facet columns, and the
#'     facets each facet is nested within in the G study and in the D study,
#'     for [conditional_sem()].}
#' }
#'
#' For a G study with variables, an object of class `d_study_multivariate`,
#' a list with the following elements:
#' \describe{
#'   \item{\code{tau}, \code{delta}, \code{Delta}}{The matrices of
#'     universe-score, relative-error, and absolute-error variances and
#'     covariances over the variables, with standard errors in
#'     \code{tau_se}, \code{delta_se}, and \code{Delta_se}.}
#'   \item{\code{variable_results}}{A data frame with `tau`, `delta`,
#'     `Delta`, `G`, and `Phi` for each variable, with standard errors.}
#'   \item{\code{composite_results}}{A data frame with the same quantities
#'     for the composite, with standard errors. From a G study with
#'     `method = "bayes"`, this table and `variable_results` have the bounds of
#'     the credible intervals, `lower` and `upper`, the ANOVA estimates,
#'     `anova_estimate`, and the medians under other priors, `lkj_2` and
#'     `half_normal`.}
#'   \item{\code{coefficient_gradients}, \code{error_gradients}}{Matrices
#'     with the derivatives of G and Phi, and of `delta` and `Delta`, of the
#'     composite with respect to the variances and covariances estimated in
#'     the G study.}
#'   \item{\code{equal_error_results}}{The sizes of equal error of the
#'     composite, as for a G study without variables.}
#'   \item{\code{composite_components}}{A data frame with the composite of
#'     each effect and its standard error.}
#'   \item{\code{error_sources}}{A data frame with the part of each of these
#'     composites in `delta` and in `Delta`, without the object of
#'     measurement.}
#'   \item{\code{effective_weights}}{A data frame with the weight of each
#'     variable and its share of the composite `tau`, `delta`, and `Delta`,
#'     with the bounds of the credible intervals from a G study with
#'     `method = "bayes"`.}
#'   \item{\code{d_mean_matrices}, \code{d_mean_se_matrices}}{For each
#'     D-study effect, the matrix of mean-score components over the variables
#'     and the matrix of their standard errors.}
#'   \item{\code{divisors}, \code{delta_shares}}{With the G-study pattern
#'     of unbalanced data, for each effect the matrix of divisors of the
#'     G-study components and the matrix of the shares of the mean-score
#'     components in relative error.}
#'   \item{\code{covariance_results}, \code{correlation_results}}{From a G
#'     study with `method = "bayes"`, data frames with the elements of `tau`,
#'     `delta`, and `Delta` and their correlations, with the columns of
#'     `composite_results`.}
#'   \item{\code{d_mean_correlation_matrices}}{From a G study with
#'     `method = "bayes"`, the median correlations of each D-study effect.}
#'   \item{\code{coefficient_draws}, \code{variable_coefficient_draws},
#'     \code{level}, \code{anova_message}}{From a G study with
#'     `method = "bayes"`, the posterior draws of `tau`, `delta`, `Delta`, `G`,
#'     and `Phi` of the composite, a list with those of each variable, the
#'     level of the credible intervals, and, without ANOVA estimates, the
#'     reason.}
#'   \item{Design information}{\code{g_design}, \code{d_design},
#'     \code{object_of_measurement}, \code{variable_facet},
#'     \code{variable_levels}, \code{component_mapping}, \code{weights},
#'     and \code{universe_sizes} and \code{d_sizes}, matrices with a row for
#'     each variable; `d_sizes` is `NULL` for the G-study pattern.}
#' }
#'
#' @references
#' Brennan, R. L. (2001). *Generalizability theory*. Springer.
#'
#' Brennan, R. L., & Kane, M. T. (1977). An index of dependability for
#' mastery tests. *Journal of Educational Measurement, 14*(3), 277-289.
#'
#' Choi, J. (2013). *Advances in combining generalizability theory and item
#' response theory* (Doctoral dissertation, University of California,
#' Berkeley). <https://escholarship.org/uc/item/7qv174cb>
#'
#' Kane, M. T. (1996). The precision of measurements. *Applied Measurement in
#' Education, 9*(4), 355-379.
#'
#' @seealso [compare_d_studies_general()] for several sets of sizes;
#'   [conditional_sem()] for the standard error of measurement of each person.
#'
#' @examples
#' # p x i with 12 items (Brennan, 2001, Table 2.4).
#' g_pi <- g_study_general(brennan_p_x_i, design = "p x i")
#' d_study_general(
#'   g_pi, object_of_measurement = "p", universe_sizes = c(i = Inf), d_sizes = c(i = 12)
#' )
#'
#' # Cut scores from Table 2.12.
#' d_study_general(
#'   g_pi, object_of_measurement = "p", universe_sizes = c(i = Inf), d_sizes = c(i = 12),
#'   cut_score = c(.6, .7, .8)
#' )$cut_score_results
#'
#' # p x i with missing scores (Table 7.7), and the D study that repeats the
#' # G-study pattern (Sec. 7.2.4).
#' g_missing <- g_study_general(
#'   brennan_p_x_i_missing, design = "p x i", method = "anova"
#' )
#' d_study_general(
#'   g_missing, object_of_measurement = "p", universe_sizes = c(i = Inf)
#' )
#'
#' # p x i x o with 4 items and 2 occasions (Table 4.4).
#' g_pio <- g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#' d_study_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = c(i = 4, o = 2)
#' )
#'
#' # Limits as the number of items grows, with two occasions.
#' d_study_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = c(i = Inf, o = 2)
#' )
#'
#' # The same sample sizes with different items on each occasion, p x (i:o)
#' # (Table 4.5).
#' d_study_general(
#'   g_pio, object_of_measurement = "p",
#'   universe_sizes = c(i = Inf, o = Inf), d_sizes = c(i = 4, o = 2),
#'   d_design = "p x (i:o)"
#' )
#'
#' # p x (r:t) with the 3 tasks fixed and 4 raters per task (Table 4.8).
#' g_prt <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
#' d_study_general(
#'   g_prt, object_of_measurement = "p",
#'   universe_sizes = c(r = Inf, t = 3), d_sizes = c(r = 4, t = 3)
#' )
#'
#' # Two variables with 8 items, the first weighted three times as much as
#' # the second (Sec. 10.1.6).
#' g_v <- g_study_general(
#'   brennan_p_x_i_x_v, design = "p x i x v", method = "anova", variables = "v"
#' )
#' d_study_general(
#'   g_v, object_of_measurement = "p", universe_sizes = c(i = Inf),
#'   d_sizes = c(i = 8), weights = c(.75, .25)
#' )
#'
#' # Three variables with 3, 4, and 3 items of their own.
#' g_h <- g_study_general(
#'   brennan_p_x_i_in_h_unbalanced, design = "p x (i:h)", method = "anova",
#'   variables = "h"
#' )
#' d_study_general(
#'   g_h, object_of_measurement = "p", universe_sizes = c(i = Inf),
#'   d_sizes = list(i = c("1" = 3, "2" = 4, "3" = 3))
#' )
#'
#' # Two variables with unequal numbers of items in three passages (Table
#' # 11.4): the D study with the G-study pattern of scores.
#' g_hv <- g_study_general(
#'   brennan_p_x_i_in_h_x_v_unbalanced, design = "p x (i:(h x v))",
#'   method = "anova", variables = "v"
#' )
#' d_study_general(
#'   g_hv, object_of_measurement = "p", universe_sizes = c(i = Inf, h = Inf)
#' )
#'
#' # The 0/1 scores of Table 7.7 with the logit model by maximum likelihood,
#' # and the latent response with 6 items (Choi, 2013, Table 4).
#' g_logit <- g_study_general(
#'   brennan_p_x_i_missing, design = "p x i", family = "binomial", method = "ml"
#' )
#' d_study_general(
#'   g_logit, object_of_measurement = "p", universe_sizes = c(i = Inf),
#'   d_sizes = c(i = 6)
#' )
#'
#' @export
d_study_general <- function(g_study_result, object_of_measurement, universe_sizes,
                            d_sizes = NULL, d_design = NULL, weights = NULL,
                            cut_score = NULL) {
  if (inherits(g_study_result, "g_study_multivariate")) {
    .check_cut_score_variables(cut_score)
    result <- .multivariate_d_study(
      g_study_result, object_of_measurement, universe_sizes, d_sizes, d_design, weights
    )
    return(result)
  }
  if (!is.null(weights)) {
    stop(
      "weights are those of the variables in a composite and need a G study ",
      "with variables.",
      call. = FALSE
    )
  }
  prepared <- .prepare_d_study(
    g_study_result, object_of_measurement, universe_sizes, d_design, cut_score
  )
  if (is.null(d_sizes) && g_study_result$balanced) {
    d_sizes <- g_study_result$sample_sizes[prepared$facet_names]
    exceeds_universe <- d_sizes > prepared$universe_sizes[names(d_sizes)]
    if (any(exceeds_universe)) {
      facet <- names(d_sizes)[exceeds_universe][1]
      stop(
        "Without d_sizes, the D study uses the G-study sample sizes, and ",
        g_study_result$facet_columns[[facet]], " has n = ", d_sizes[[facet]],
        " in the G study, more than its universe size, N' = ",
        prepared$universe_sizes[[facet]], ". Give d_sizes, or a universe size of ",
        "at least ", d_sizes[[facet]], ".",
        call. = FALSE
      )
    }
  }
  return(.evaluate_d_study(prepared, d_sizes))
}

#' @export
print.d_study_general <- function(x, ..., digits = 7) {
  cat("\n")
  cat("G-study design: ", x$g_design, "\n", sep = "")
  cat("D-study design: ", x$d_design, "\n", sep = "")
  cat("Object of measurement: ", x$object_of_measurement, "\n", sep = "")
  cat("Facets: ", paste(x$facet_labels, collapse = "; "), "\n", sep = "")
  if (.latent_response(x$family)) {
    cat("Scale: logistic latent response\n")
  }
  .print_d_study_tables(x, digits)
  return(invisible(x))
}

# A cut score needs the grand mean of one score.
.check_cut_score_variables <- function(cut_score) {
  if (!is.null(cut_score)) {
    stop(
      "cut_score needs a G study without variables.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# The printed D-study tables, after a note when a G-study component has no
# standard error.
.print_d_study_tables <- function(x, digits) {
  if (!x$se_available) {
    cat("\n")
    cat("Note: Some G-study components have no standard error (a variance component\n")
    cat("estimated at zero, an unusable observed-information matrix, or an ANOVA\n")
    cat("sampling variance below zero). The standard errors of the D-study\n")
    cat("quantities that use them are NA.\n")
  }
  cat("\n")
  cat("D-study single-observation variance components:\n")
  print(x$single_obs_results, digits = digits, row.names = FALSE)

  cat("\n")
  cat("D-study mean-score variance components:\n")
  print(x$d_mean_results, digits = digits, row.names = FALSE)

  cat("\n")
  cat("G coefficient and dependability:\n")
  print(x$coefficient_results, digits = digits, row.names = FALSE)

  cat("\nError SDs (see $precision_results for ratios):\n")
  error_sds <- x$precision_results$quantity %in% c("sigma(delta)", "sigma(Delta)")
  print(x$precision_results[error_sds, ], digits = digits, row.names = FALSE)
  if (!is.null(x$equal_error_results)) {
    cat("\nFacet sizes at which error variance is twice its limit:\n")
    print(x$equal_error_results, digits = digits, row.names = FALSE)
  }

  if (!is.null(x$cut_score_results)) {
    cat("\n")
    cat("Dependability for cut scores (grand mean ", format(x$grand_mean, digits = digits),
        ", with error variance ", format(x$grand_mean_variance, digits = digits),
        "):\n", sep = "")
    print(x$cut_score_results, digits = digits, row.names = FALSE)
  }
  if (!is.null(x$coefficient_draws)) {
    .print_posterior_note(x$level)
  }
  if (!is.null(x$eap_note)) {
    cat(x$eap_note, "\n", sep = "")
  }
  return(invisible(NULL))
}
