# The facet columns of a design: `facets` maps each facet symbol to a data
# column, and NULL uses the symbols as the column names.
.resolve_facet_columns <- function(facets, symbols) {
  if (is.null(facets)) {
    result <- symbols
    names(result) <- symbols
    return(result)
  }

  if (!is.character(facets) || is.null(names(facets)) || anyNA(facets) ||
      length(facets) != length(symbols) ||
      !setequal(names(facets), symbols)) {
    stop(
      "facets must be a named character vector that maps each facet symbol of ",
      "the design (", paste(symbols, collapse = ", "), ") to a data column, ",
      "such as c(", symbols[[1]], " = \"", symbols[[1]], "_column\").",
      .case_note(names(facets), symbols),
      call. = FALSE
    )
  }
  if (anyDuplicated(facets) > 0) {
    stop("facets maps two facet symbols to the same data column.", call. = FALSE)
  }

  return(facets[symbols])
}

# The effects of the design, the columns of its facets, and the lmer term of
# each effect: the interaction of its facets. `model_names` names the facets
# in the lmer model, by default their symbols.
.build_g_study_design <- function(design, facets, score_column, model_names = NULL) {
  .check_single_string(score_column, "score_column")
  parsed <- .parse_design(design, "design")
  if (length(parsed$facets) < 2) {
    stop(
      "design must have at least two facets, such as \"p x i\": the residual ",
      "is the interaction of all of them.",
      call. = FALSE
    )
  }

  if (is.null(model_names)) {
    model_names <- parsed$facets
    names(model_names) <- parsed$facets
  }
  effects <- .design_effects(parsed$parents)
  effect_names <- names(effects)
  n_effects <- length(effect_names)
  lmer_terms <- vapply(
    effects,
    function(members) paste(model_names[members], collapse = ":"),
    character(1)
  )

  return(list(
    g_design = parsed$design,
    parents = parsed$parents,
    random_effects = effect_names[-n_effects],
    residual_effect = effect_names[[n_effects]],
    lmer_terms = lmer_terms,
    model_names = model_names[parsed$facets],
    score_column = score_column,
    facet_columns = .resolve_facet_columns(facets, parsed$facets)
  ))
}

# Check `fixed`, the symbols of nonnested facets fixed in the universe of
# admissible observations, and return them in the order of the design.
.resolve_fixed_facets <- function(fixed, design) {
  if (is.null(fixed)) {
    return(character(0))
  }

  facets <- names(design$parents)
  if (!is.character(fixed) || anyNA(fixed) || !all(fixed %in% facets)) {
    stop(
      "fixed must contain facet symbols of the design: ",
      paste(facets, collapse = ", "), ".",
      .case_note(fixed, facets),
      call. = FALSE
    )
  }

  for (facet in fixed) {
    parents <- design$parents[[facet]]
    if (length(parents) > 0) {
      stop(
        facet, " is nested within ", paste(parents, collapse = " and "),
        ", so its conditions differ across the levels of ",
        paste(parents, collapse = " and "), ". Only a nonnested facet can be fixed.",
        call. = FALSE
      )
    }
  }

  fixed_facets <- facets[facets %in% fixed]
  fixed_effects <- .effects_within(design$random_effects, fixed_facets)
  if (length(fixed_effects) == length(design$random_effects)) {
    stop(
      "With ", paste(fixed_facets, collapse = " and "), " fixed, every effect ",
      "other than the residual is a fixed effect, and the model needs at least ",
      "one random effect besides the residual.",
      call. = FALSE
    )
  }
  return(fixed_facets)
}

# The cell of each score among the observed combinations of levels of the
# factor columns, numbered from 1.
.cell_index <- function(factors) {
  result <- rep(1L, nrow(factors))
  n_cells <- 1
  for (column in factors) {
    key <- (as.integer(column) - 1) * n_cells + result
    distinct_keys <- sort(unique(key))
    result <- match(key, distinct_keys)
    n_cells <- length(distinct_keys)
  }
  return(result)
}

# The number of levels of a facet in each cell of the facets it is nested
# within among the observed scores or, for a nonnested facet, its number of
# levels.
.levels_per_parent_cell <- function(observed_design, facet, parent_columns) {
  if (length(parent_columns) == 0) {
    return(nlevels(observed_design[[facet]]))
  }

  # Each distinct pair of parent cell and nested condition counts once.
  pair_id <- .cell_index(observed_design[c(parent_columns, facet)])
  first_of_pair <- !duplicated(pair_id)
  parent_id <- .cell_index(observed_design[first_of_pair, parent_columns, drop = FALSE])
  result <- tabulate(parent_id, nbins = max(parent_id))
  return(result)
}

# G-study sample size of each facet: its number of levels, or for a nested
# facet its number of levels in each combination of levels of the facets it
# is nested within (NA if that varies).
.g_study_sample_sizes <- function(observed_design, parents) {
  result <- vapply(
    names(parents),
    function(facet) {
      counts <- .levels_per_parent_cell(observed_design, facet, parents[[facet]])
      sample_size <- if (length(unique(counts)) == 1) counts[[1]] else NA_real_
      return(sample_size)
    },
    FUN.VALUE = numeric(1)
  )

  return(result)
}

# The number of cells of the design among the observed conditions: the
# combinations of levels in which each facet has a level observed within the
# levels of the facets it is nested within. Facets linked by nesting are
# joined on the facets they share, and the groups so formed are crossed.
.n_design_cells <- function(observed_design, parents) {
  facets <- names(parents)
  group <- seq_along(facets)
  names(group) <- facets
  for (facet in facets) {
    linked <- c(facet, parents[[facet]])
    group[group %in% group[linked]] <- min(group[linked])
  }

  result <- 1
  for (group_id in unique(group)) {
    cells <- NULL
    for (facet in facets[group == group_id]) {
      observed_cells <- unique(observed_design[c(facet, parents[[facet]])])
      cells <- if (is.null(cells)) observed_cells else merge(cells, observed_cells)
    }
    result <- result * nrow(cells)
  }
  return(result)
}

# The sample sizes of the observed scores as printed lines: the number of
# levels of each facet, per level of the facets it is nested within (a range
# for unequal numbers), and, with missing scores, the number of scores
# observed out of the cells of the design.
.sample_size_lines <- function(observed_design, parents, facet_columns, sample_sizes = NULL) {
  parts <- character(0)
  for (facet in names(parents)) {
    counts <- if (is.null(observed_design)) {
      sample_sizes[[facet]]
    } else {
      .levels_per_parent_cell(observed_design, facet, parents[[facet]])
    }
    size <- if (min(counts) == max(counts)) {
      min(counts)
    } else {
      paste(min(counts), "to", max(counts))
    }
    effect_name <- .effect_name(c(facet, parents[[facet]]), parents)
    parts <- c(parts, paste(.effect_label(effect_name, facet_columns), size))
  }
  result <- paste0("Sample sizes: ", paste(parts, collapse = "; "))

  if (is.null(observed_design)) {
    return(result)
  }
  n_cells <- .n_design_cells(observed_design, parents)
  if (nrow(observed_design) < n_cells) {
    result <- c(
      result,
      paste0("Observed scores: ", nrow(observed_design), " of ", n_cells)
    )
  }
  return(result)
}

# One non-missing score in every cell, with the same number of levels of each
# nested facet in every cell of the facets it is nested within.
.is_balanced <- function(observed_design, sample_sizes) {
  result <- !anyNA(sample_sizes) && nrow(observed_design) == prod(sample_sizes)
  return(result)
}

# A fixed facet requires one non-missing score in every cell of a balanced
# design. Brennan's (2001) Eq. 3.34, used below to report the components with
# the facets fixed, rests on the expected mean squares of balanced designs, and
# unequal numbers within a fixed facet make a multivariate design (Sec. 9.1).
.check_fixed_facet_data <- function(dat_for_lmer, balanced) {
  if (!balanced || anyNA(dat_for_lmer$score)) {
    stop(
      "fixed requires complete, balanced data: one non-missing ",
      "score in every cell of the design, with the same number of nested ",
      "conditions in each level of their parents. Unequal numbers within a fixed ",
      "facet make a multivariate design: name the facet in variables.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# Components for the universe of admissible observations with the facets in M
# fixed (Brennan Eq. 3.34): sigma^2(A | M) sums sigma^2_S over the effects S
# that add facets of M to A, each divided by the product of n over the added
# facets. The covariance is W V W', where W holds these weights. The effects
# whose facets are all in M are quadratic forms of fixed effects, so W has no
# rows for them. `constant_effect` names the logistic residual, which stays
# error and enters no other component. W is returned as `weights`.
.mixed_model_components <- function(components, fixed_facets, sample_sizes,
                                    constant_effect = NULL) {
  fitted_effects <- names(components$vc)
  weights <- matrix(
    0,
    nrow = length(fitted_effects),
    ncol = length(fitted_effects),
    dimnames = list(fitted_effects, fitted_effects)
  )

  for (target in fitted_effects) {
    target_facets <- .parse_effect(target)
    for (source in fitted_effects) {
      source_facets <- .parse_effect(source)
      if (!all(target_facets %in% source_facets)) {
        next
      }
      if (source %in% constant_effect && target != source) {
        next
      }
      extra_facets <- setdiff(source_facets, target_facets)
      if (all(extra_facets %in% fixed_facets)) {
        weights[target, source] <- 1 / prod(sample_sizes[extra_facets])
      }
    }
  }

  vc <- as.vector(weights %*% components$vc)
  names(vc) <- fitted_effects

  # Each covariance uses only the contributing components, so the NA row of a
  # zero-boundary component reaches only the components it enters.
  vcov <- matrix(
    NA_real_,
    nrow = length(fitted_effects),
    ncol = length(fitted_effects),
    dimnames = list(fitted_effects, fitted_effects)
  )
  for (row_effect in fitted_effects) {
    row_sources <- fitted_effects[weights[row_effect, ] != 0]
    for (column_effect in fitted_effects) {
      column_sources <- fitted_effects[weights[column_effect, ] != 0]
      vcov[row_effect, column_effect] <- as.numeric(
        weights[row_effect, row_sources] %*%
          components$vcov[row_sources, column_sources, drop = FALSE] %*%
          weights[column_effect, column_sources]
      )
    }
  }
  se <- sqrt(diag(vcov))
  names(se) <- fitted_effects

  return(list(vc = vc, se = se, vcov = vcov, weights = weights))
}

# Rename the design columns to score and the facet symbols, with the facets as
# factors.
.prepare_g_study_data <- function(data, design) {
  needed_columns <- c(design$score_column, unname(design$facet_columns))

  if (!all(needed_columns %in% names(data))) {
    missing_columns <- needed_columns[!(needed_columns %in% names(data))]
    # Without `facets`, each facet symbol is the name of a column.
    facets_hint <- ""
    missing_symbols <- intersect(missing_columns, names(design$facet_columns))
    if (all(design$facet_columns == names(design$facet_columns)) &&
        length(missing_symbols) > 0) {
      facets_hint <- paste0(
        ". Each facet symbol of the design is the name of a data column unless ",
        "facets maps it to another column, such as facets = c(",
        missing_symbols[[1]], " = \"", missing_symbols[[1]], "_column\")"
      )
    }
    stop(
      "These columns are missing from data: ", paste(missing_columns, collapse = ", "),
      facets_hint, ".", .case_note(missing_columns, names(data)),
      call. = FALSE
    )
  }

  result <- data[, needed_columns]
  names(result) <- c("score", names(design$facet_columns))

  facet_names <- names(design$facet_columns)
  result[facet_names] <- lapply(result[facet_names], factor)

  # The residual is interpreted as the highest-order interaction, which is
  # only identified with a single observation per full design cell.
  cell_ids <- .cell_index(result[names(design$facet_columns)])
  if (anyDuplicated(cell_ids) > 0) {
    n_replicated <- sum(duplicated(cell_ids))
    stop(
      "Data contain ", n_replicated, " replicated observation(s) within ",
      paste(unname(design$facet_columns), collapse = " x "),
      " cells. The G-study residual is the highest-order interaction, which ",
      "requires exactly one observation per cell. Aggregate replicated ",
      "observations before fitting, or restructure the design so replication ",
      "is an explicit facet.",
      call. = FALSE
    )
  }

  return(result)
}

#' Generalizability (G) Study from a Design String
#'
#' Estimates the variance components of a G study with any number of crossed
#' and nested facets, written as a design string, by REML with [lme4::lmer()]
#' or from the ANOVA expected mean squares, or by Bayesian estimation with
#' [brms::brm()]. For dichotomous scores, `family = "binomial"` fits a logit
#' model, and for ordinal scores `family = "ordinal"` fits a cumulative logit
#' model.
#'
#' @param data A data frame in long format, with one row per score and no
#'   replicated design cells. Missing scores are dropped.
#' @param design The design, written with one-letter facet symbols, `x` for
#'   crossing, `:` for nesting, and parentheses, such as `"p x i"`, `"i:p"`,
#'   or `"p x (r:t)"` (see Details).
#' @param facets A named character vector that maps each facet symbol to a
#'   data column, such as `c(p = "person", i = "item")`. The default, `NULL`,
#'   uses the symbols as the column names.
#' @param score_column Name of the score column.
#' @param fixed Optional symbols of nonnested facets fixed in the universe of
#'   admissible observations, such as `"t"` or `c("b", "c")`. Requires
#'   complete, balanced data.
#' @param method `"reml"` (default), or `"anova"` for linear-model estimates
#'   from the expected mean squares (see ANOVA estimates). For dichotomous
#'   scores, `"ml"` selects maximum likelihood (see Dichotomous scores).
#'   `"bayes"` fits the model of any `family` by Markov chain Monte Carlo (see
#'   Bayesian estimates).
#' @param bayes_options For `method = "bayes"`, an optional named list of
#'   arguments of [brms::brm()], such as `list(iter = 8000, seed = 1)`, and of
#'   `level`, the level of the credible intervals, .95 by default (see
#'   Bayesian estimates).
#' @param variables Optional symbol of the facet whose levels are the
#'   variables of a multivariate G study, such as `"v"` (see Multivariate G
#'   studies).
#' @param family `"gaussian"` for the linear model, `"binomial"` for
#'   scores of 0 and 1 and the logit model with normal random effects (see
#'   Dichotomous scores), or `"ordinal"` for scores in ordered categories and
#'   the cumulative logit model (see Ordinal scores).
#' @param jackknife Optional symbol of the facet whose levels are deleted one
#'   at a time for jackknife standard errors, such as `"p"` for persons (see
#'   Jackknife standard errors).
#'
#' @details
#' In `design`, `A:B` nests every facet of A within every facet of B, and a
#' chain `i:h:g` nests i within h and h within g; the other pairs of facets
#' are crossed. A symbol may appear more than once and denotes the same facet
#' each time: in `"p x (a:b) x (c:d:b)"`, a and d are nested within b. Symbols
#' are letters other than x and X, which both mean crossing, and their case
#' matters, as in the column names: `"P X I"` uses the columns `P` and `I`.
#' The other arguments name facets by the same symbols.
#'
#' The components are those of the design's effects (Brennan, 2001, Sec. 3.2),
#' named in Brennan's notation: the primary indices, then the nesting indices
#' of each level after a colon, each level in the order of the facets in
#' `design`. The last component is the residual, which combines the
#' highest-order interaction and error.
#'
#' | `design` | Components |
#' |---|---|
#' | `"p x i"` | p, i, pi |
#' | `"i:p"` | p, i:p |
#' | `"p x i x o"` | p, i, o, pi, po, io, pio |
#' | `"p x (r:t)"` | p, t, r:t, pt, pr:t |
#' | `"r:t:p"` | p, t:p, r:t:p |
#' | `"(i:p) x o"` | p, o, i:p, po, io:p |
#'
#' The object of measurement is chosen in [d_study_general()], so one G study serves
#' any nonnested random facet as the object of measurement.
#'
#' The effects whose facets are all declared in `fixed` enter the model as
#' fixed effects, and the reported components are those of the universe of
#' admissible observations with these facets fixed (Brennan, 2001, Eq. 3.34).
#' The fixed facets keep their observed conditions in every D study. To fix a
#' facet only in the D study, leave it random here and set its sample size
#' equal to its universe size in [d_study_general()].
#'
#' REML for continuous scores is by [lme4::lmer()]. A design with 11 or more
#' variance components, or with 7 or more and 10,000 or more scores, is
#' fitted by `glmmTMB::glmmTMB()` when the glmmTMB package is installed: it
#' computes the gradient of the REML criterion, which shortens the search and
#' the computation of the standard errors as the numbers of components and
#' scores grow.
#'
#' @section ANOVA estimates:
#' With `method = "anova"`, the variance components solve the expected mean
#' square equations of the random effects model (Brennan, 2001, Eqs. 3.24 and
#' 3.25). For unbalanced data, with missing scores or unequal numbers of
#' nested conditions, the sums of squares and expected mean squares are the
#' analogous ones of Henderson's Method 1 (Sec. 7.1.1), as in urGENOVA.
#' Estimates below zero are set to zero, leaving the other estimates unchanged
#' (Sec. 3.4.6); with `fixed`, Eq. 3.34 is applied before that step. The
#' sampling variances and covariances of the estimates are estimated without
#' bias under normality, which for balanced data is Brennan's Eq. 6.1, with
#' df + 2, as in GENOVA. A component whose estimated sampling variance is
#' below zero has an `NA` standard error. For balanced data with every
#' estimate above zero, REML gives the same estimates, with standard errors
#' larger by a factor of up to sqrt((df + 2) / df).
#'
#' @section Jackknife standard errors:
#' The standard errors of `method = "reml"` and `method = "anova"` assume
#' normal effects. They are too small for scores that are far from normal,
#' such as accuracy scored 0 or 1 when most responses are correct. With
#' `jackknife = "p"`, each person is deleted in turn and the variance
#' components, G, Phi, and the differences in G and Phi between D studies are
#' estimated again. With n persons, the variance of an estimate over persons
#' is \eqn{(n - 1)^2 / n} times the variance of these n estimates (Brennan,
#' 2001, Sec. 6.1.2). The normal-theory variances of the mean squares of the
#' effects without persons add the sampling of the other facets. The
#' estimates are those of `method`.
#'
#' The data must be balanced, and the deleted facet must be random and not
#' nested within another. With `method = "reml"`, every component must be
#' above zero; `method = "anova"` also gives the standard errors when a
#' component is estimated at zero.
#'
#' @section Bayesian estimates:
#' With `method = "bayes"`, [brms::brm()] (Bürkner, 2017) fits the model of
#' `method = "reml"` to continuous scores by Markov chain Monte Carlo. It
#' needs the brms package and a C++ toolchain. The default is 4 chains of 4000
#' iterations, half of them warmup, with
#' `control = list(adapt_delta = 0.99, max_treedepth = 12)`; `bayes_options`
#' changes these settings.
#'
#' Each standard deviation, the residual included, has a half Student-t prior
#' with 3 degrees of freedom and scale equal to the standard deviation of the
#' scores. The grand mean has the default prior of brms, and the effects of
#' facets in `fixed` have flat priors. The `prior` in `bayes_options`, made
#' with [brms::set_prior()], replaces the default for all random effects
#' (`class = "sd"`) or the residual (`class = "sigma"`), or sets the prior of
#' one random effect, whose `group` is its term in the printed model formula:
#' `brms::set_prior("normal(0, 1)", class = "sd", group = "p")`. In
#' [g_study()] the terms are written with `P`, `F1`, and `F2`.
#'
#' Estimates are posterior medians, standard errors are posterior standard
#' deviations, and the columns `lower` and `upper` bound equal-tailed credible
#' intervals. With `fixed`, Eq. 3.34 is applied to each draw. D studies are
#' computed for each draw, which gives the credible intervals of G and Phi,
#' and [find_d_designs()] can select D studies by the posterior probability
#' of meeting a target. The variance of an effect with few levels has a wide
#' interval and depends on its prior; the printed result names the effects
#' with fewer than 5 levels. A component that uses an effect with fewer than 3
#' levels has an `NA` standard error: its posterior standard deviation is
#' infinite, or cannot be estimated reliably from draws. With 3 to about 7
#' levels the standard error varies from run to run, and the interval is a
#' better summary.
#'
#' The printed result gives the largest R-hat, the smallest effective sample
#' size, and the number of divergent transitions, with the warnings of brms.
#' An R-hat above 1.01 or an effective sample size below 400 calls for more
#' iterations, and divergent transitions for a larger `adapt_delta`, such as
#' `bayes_options = list(control = list(adapt_delta = 0.999))`.
#'
#' For a multivariate study, see also Bayesian multivariate estimates.
#'
#' @section Multivariate G studies:
#' With `variables = "v"`, the levels of the facet v are the variables of a
#' multivariate G study (Brennan, 2001, Ch. 9): fixed conditions, such as
#' the content categories of a test, each with its own universe score. A
#' facet crossed with v is linked, with the same conditions for every
#' variable. A facet nested within v has its own conditions for each
#' variable, and their number may differ across variables.
#'
#' | Brennan's Table 9.2 | `design` |
#' |---|---|
#' | p and i linked | `"p x i x v"` |
#' | p linked, i nested within v | `"p x (i:v)"` |
#' | p, i, and h linked | `"p x i x h x v"` |
#' | p and h linked, i nested within h and v | `"p x (i:(h x v))"` |
#'
#' The effects are those of the design without v. Each has a variance
#' component for each variable, and an effect whose facets are all linked
#' has a covariance component for each pair of variables. Missing scores and
#' unequal numbers of nested conditions are allowed, and the variables may
#' have different patterns of missing scores.
#'
#' With `method = "reml"`, [glmmTMB::glmmTMB()] fits a mean for each variable
#' and positive semidefinite component matrices. Standard errors use the
#' observed information; a zero variance or a singular covariance matrix
#' has `NA` standard errors. With every facet linked, fitting holds a small
#' residual variance fixed for each variable, at 0.0001 times its score
#' variance, and adds it to the reported residual matrix.
#'
#' With `method = "anova"`, variance components are the ANOVA estimates from
#' all scores of each variable. Covariance components use the cells of the
#' linked facets in which both variables have scores, averaging within each
#' cell and solving the expected mean product equations (Secs. 9.4.2 and
#' 11.1.2). With persons as the only linked facet, the estimate is the
#' covariance of the person means (Eq. 9.7). Variance estimates below zero
#' are set to zero; covariance estimates are kept.
#'
#' The sampling variances and covariances of the ANOVA estimates are
#' estimated without bias under normality, for balanced and unbalanced data.
#' For a variance component the standard error is that of the univariate
#' study of its variable, Brennan's Eq. 6.1 for balanced data; for a
#' covariance component of balanced data it is larger than Eq. 9.53. An
#' effect with 1 degree of freedom, as a linked facet with two levels has,
#' gives its covariance components an `NA` standard error.
#'
#' @section Bayesian multivariate estimates:
#' With `variables` and `method = "bayes"`, brms fits the scores of the
#' variables as the responses of one model with the effects of
#' `method = "reml"`. A linked effect has a standard deviation for each
#' variable and a correlation matrix, and an effect nested within the variables
#' has a standard deviation for each. With every facet linked, the residuals
#' also have a correlation matrix, and a score that is missing for some of the
#' variables of a cell is a parameter of the model.
#'
#' The mean of each variable has a flat prior, each standard deviation a half
#' Student-t prior with 3 degrees of freedom and scale equal to the standard
#' deviation of the scores of its variable, and each correlation matrix the
#' prior LKJ(1), which is uniform over correlation matrices. In
#' [brms::set_prior()], the correlations of the random effects have the class
#' `"cor"` and those of the residuals the class `"rescor"`. With
#' `resp = "v1"`, a prior is for the first level of the facet v; without
#' `resp`, a prior for a mean or a standard deviation is for every variable that
#' has none of its own. The `group` may be an effect of the design, as in
#' `brms::set_prior("normal(0, 1)", class = "sd", group = "i:h", resp = "v1")`.
#'
#' Two comparisons show how much the results depend on the priors. The ANOVA
#' estimates are given beside the posterior medians. The posterior medians
#' under two other priors come from the same draws with new weights: `lkj_2`
#' has LKJ(2) instead of LKJ(1) for every correlation matrix, and
#' `half_normal` a half-normal prior with half the scale for every standard
#' deviation. They are `NA` when `bayes_options` replaces the default prior in
#' question, or when the weights leave an effective number of draws below 100.
#'
#' With few persons or few items, the data say little about the correlations.
#' The posterior medians of the correlations of universe scores and of the
#' composite's G and Phi then tend to be too low, more so with more variables,
#' and their intervals may cover the true values less often than their level.
#'
#' Each quantity is computed for every draw before it is summarized, so the
#' median of a sum is not the sum of the medians, and the median of a
#' correlation is not the correlation of the medians.
#'
#' @section Dichotomous scores:
#' `family = "binomial"` fits a logit model with a grand mean, normal random
#' effects, and the fixed effects specified above. In `"p x i"` this is the
#' Rasch model with random persons and items; `fixed = "i"` fixes the items.
#'
#' By default, estimation is by REML with `glmmTMB::glmmTMB()` when every
#' facet is random and there is more than one random effect; otherwise it is
#' by maximum likelihood with [lme4::glmer()]. `method = "ml"` selects
#' maximum likelihood in either case. Both use the Laplace approximation,
#' except with one random effect, which uses adaptive quadrature. Standard
#' errors use the observed information.
#'
#' Components are in squared logits, with a fixed logistic residual of
#' \eqn{\pi^2 / 3}, whose SE is printed as `NA` and which remains error
#' with fixed facets. [d_study_general()] gives the D study of the mean latent
#' response (Choi, 2013). A Gaussian G study of the same scores gives the
#' D study of the observed mean score.
#'
#' `measures` contains estimated facet main effects in logits; higher item
#' measures indicate easier items. Random effects are conditional modes with
#' approximate conditional SDs, treating the model parameters as known. Fixed
#' effects are deviations from the mean over the fixed conditions, with
#' standard errors.
#'
#' @section Ordinal scores:
#' With `family = "ordinal"`, `glmmTMB::glmmTMB()` fits a cumulative logit
#' model by maximum likelihood with the Laplace approximation. Categories
#' follow the factor levels or, for numeric scores, increasing values.
#' Components, standard errors, latent-response D studies, and `measures`
#' follow the conventions under Dichotomous scores. Higher measures indicate
#' higher scores.
#'
#' @section Bayesian estimates for dichotomous and ordinal scores:
#' With `family = "binomial"` or `"ordinal"`, `method = "bayes"` fits the logit
#' or cumulative logit model with [brms::brm()]. Sampling, summaries, and
#' `bayes_options` are those under Bayesian estimates, with these priors:
#'
#' - Each standard deviation has a half Student-t prior with 3 degrees of
#'   freedom and scale \eqn{\pi / \sqrt{3} = 1.814}, the standard deviation of
#'   the logistic residual.
#' - The grand mean and the thresholds have the default prior of brms, a
#'   Student-t with 3 degrees of freedom and scale 2.5.
#' - The effects of facets in `fixed` are coded by orthonormal contrasts, whose
#'   coefficients (`class = "b"`) have normal priors with standard deviation
#'   2.5. Every condition then has the same prior, which keeps its logit finite
#'   when its scores are all in the lowest or all in the highest category.
#'
#' `measures` gives the posterior median, standard deviation, and credible
#' interval of each facet main effect, which include the uncertainty of the
#' variance components. A component has an `NA` standard error when fewer than 3
#' levels of its effect have scores other than all lowest or all highest.
#'
#' @returns An object of class `g_study_general`, a list with the following
#'   elements:
#' \describe{
#'   \item{\code{variance_components}}{A data frame of reported variance
#'     components and standard errors, with effect labels built from the
#'     data's column names. With `fixed`, the rows of the effects whose facets
#'     are all fixed are `NA`. With `method = "bayes"`, `lower` and `upper`
#'     are the bounds of the credible intervals.}
#'   \item{\code{variance_component}, \code{variance_component_se},
#'     \code{variance_component_vcov}}{The fitted variance components,
#'     their standard errors, and the covariance matrix used by
#'     [d_study_general()].}
#'   \item{\code{method}, \code{family}}{The estimation method used and the family.}
#'   \item{\code{anova_table}}{With `method = "anova"`, a data frame of
#'     degrees of freedom, T terms (Brennan, 2001, Eq. 7.1), sums of squares,
#'     mean squares, and the random effects estimates before those below zero
#'     are set to zero.}
#'   \item{\code{ems_coefficients}}{With `method = "anova"`, the matrix whose
#'     row alpha and column beta give the coefficient of sigma^2(beta) in the
#'     expected mean square of alpha.}
#'   \item{\code{variance_component_draws}}{With `method = "bayes"`, the
#'     matrix of posterior draws of the fitted components, one column per
#'     effect.}
#'   \item{\code{jackknife}}{With `jackknife`, a list with the deleted
#'     \code{facet}, the components with each of its levels deleted
#'     (\code{estimates}, a row for each level), and the part of their
#'     covariance matrix from the sampling of the other facets
#'     (\code{facet_vcov}).}
#'   \item{\code{bayes_settings}}{With `method = "bayes"`, the priors, the
#'     level of the credible intervals, the effects with fewer than 5 levels
#'     (\code{few_levels}), and whether each effect has
#'     fewer than 3 levels (\code{has_two_levels}).}
#'   \item{\code{fit}}{The fitted `lmer`, `glmer`, `glmmTMB`, or `brms` model. The
#'     glmmTMB fit of the linear model is of the scores divided by their SD.}
#'   \item{\code{fit_diagnostics}}{Singularity and convergence information,
#'     with messages and warnings from the fit. With `method = "bayes"`, the
#'     number of draws, the largest R-hat and smallest effective sample size
#'     of the standard deviations, the number of divergent transitions, and
#'     the warnings of brms.}
#'   \item{Design information}{\code{g_design}, the design string;
#'     \code{parents}, the facets each facet is nested within;
#'     \code{facet_columns}, \code{formula}, \code{fixed_facets}, and
#'     \code{sample_sizes}, the G-study n of each facet (for a nested facet,
#'     per level of its parents; `NA` if that varies).}
#'   \item{\code{observed_design}}{The facet columns of the observed scores,
#'     the pattern used by [d_study_general()] for unbalanced data.}
#'   \item{\code{scores}}{The observed scores, in the order of the rows of
#'     `observed_design`, for [conditional_sem()].}
#'   \item{\code{balanced}}{Whether every cell holds one score and each nested
#'     facet has the same number of levels in every cell of the facets it is
#'     nested within.}
#'   \item{\code{measures}}{With `family = "binomial"` or `"ordinal"`,
#'     estimated facet measures and their uncertainty, in logits (see
#'     Dichotomous scores), with `lower` and `upper` for `method = "bayes"`.}
#'   \item{\code{fixed_part_draws}}{With `method = "bayes"` and
#'     `family = "binomial"` or `"ordinal"`, the posterior draws of the logits
#'     at random effects of zero, a column for each of the fixed `cells`, and
#'     of the thresholds, which are zero for dichotomous scores.}
#'   \item{\code{parameter_vcov}}{With `family = "binomial"` or
#'     `"ordinal"`, the covariance matrix of the SDs of the random effects,
#'     fixed effects, and ordinal thresholds, in that order.}
#' }
#' Elements for the other methods are `NULL`.
#'
#' With `variables`, an object of class `g_study_multivariate`, a list with
#' the following elements:
#' \describe{
#'   \item{\code{variance_components}}{A data frame with a row for each
#'     variance component (`variable_1` equal to `variable_2`) and each
#'     covariance component, with standard errors. With `method = "bayes"`, the
#'     columns `lower` and `upper` bound the credible intervals,
#'     `anova_estimate` is the ANOVA estimate, and `lkj_2` and `half_normal`
#'     are the medians under other priors (see Bayesian multivariate
#'     estimates).}
#'   \item{\code{correlations}}{With `method = "bayes"`, a data frame with the
#'     same columns for each correlation of an effect.}
#'   \item{\code{component_matrices}, \code{standard_error_matrices}}{For
#'     each effect, the matrix of variance and covariance components over the
#'     variables and the matrix of their standard errors. An effect with a
#'     facet nested within the variables has `NA` covariances.}
#'   \item{\code{mean_square_matrices}}{With `method = "anova"`, for each
#'     effect, the mean squares of the variables on the diagonal and the mean
#'     products off it.}
#'   \item{\code{anova_tables}}{With `method = "anova"`, for each variable, a
#'     data frame of degrees of freedom, sums of squares, mean squares, and
#'     the variance estimates before those below zero are set to zero.}
#'   \item{\code{fit}, \code{fit_diagnostics}, \code{formula}}{With
#'     `method = "reml"`, the glmmTMB fit, of the scores of each variable
#'     divided by their SD, its convergence diagnostics, and the model
#'     formula. With `method = "bayes"`, the brms fit, its diagnostics as
#'     above, and its formula.}
#'   \item{\code{estimates}, \code{estimate_vcov}}{The estimates as computed
#'     and their covariance matrix.}
#'   \item{\code{variance_component_draws}, \code{bayes_settings}}{With
#'     `method = "bayes"`, the matrix of posterior draws of the components, one
#'     column per row of `variance_components`, and the settings as above, with
#'     the weights of the draws under the other priors
#'     (\code{prior_weights}).}
#'   \item{\code{anova_study}, \code{anova_message}}{With `method = "bayes"`,
#'     the G study by `method = "anova"`, or the message of the error that
#'     prevented it.}
#'   \item{Design information}{\code{g_design}, \code{parents},
#'     \code{facet_columns}, \code{variable_facet}, \code{variable_levels},
#'     \code{linked_facets}, \code{independent_facets} (those nested within
#'     the variables), \code{effects}, \code{linked_effects}, and
#'     \code{sample_sizes}, a matrix with the G-study n of each facet for
#'     each variable (`NA` if it varies).}
#'   \item{\code{observed_design}, \code{balanced}}{The facet columns of the
#'     observed scores, and whether the data are balanced for each variable
#'     with the same cells of the linked facets.}
#'   \item{\code{common_cells}}{The number of cells of the linked facets in
#'     which each pair of variables both have scores.}
#' }
#'
#' @references
#' Brennan, R. L. (2001). *Generalizability theory*. Springer.
#'
#' Brooks, M. E., Kristensen, K., van Benthem, K. J., Magnusson, A., Berg,
#' C. W., Nielsen, A., Skaug, H. J., Mächler, M., & Bolker, B. M. (2017).
#' glmmTMB balances speed and flexibility among packages for zero-inflated
#' generalized linear mixed modeling. *The R Journal*, *9*(2), 378--400.
#' \doi{10.32614/RJ-2017-066}
#'
#' Bürkner, P.-C. (2017). brms: An R package for Bayesian multilevel models
#' using Stan. *Journal of Statistical Software*, *80*(1), 1--28.
#' \doi{10.18637/jss.v080.i01}
#'
#' Choi, J. (2013). *Advances in combining generalizability theory and item
#' response theory* (Doctoral dissertation, University of California,
#' Berkeley). <https://escholarship.org/uc/item/7qv174cb>
#'
#' @seealso [d_study_general()]; [g_study()] for the one- and two-facet
#'   designs named by keyword.
#'
#' @examples
#' # p x i (Brennan, 2001, Table 2.3).
#' g_study_general(brennan_p_x_i, design = "p x i")
#'
#' # i:p, a different set of items for each person (Table 2.9).
#' g_study_general(brennan_i_in_p, design = "i:p")
#'
#' # p x i x o (Table 3.3).
#' g_study_general(brennan_p_x_i_x_o, design = "p x i x o")
#'
#' # p x (r:t), raters nested within tasks (Table 3.4).
#' g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)")
#'
#' # The same data with other column names, mapped to the facet symbols.
#' ratings <- brennan_p_x_r_in_t
#' names(ratings) <- c("person", "task", "rater", "rating")
#' g_study_general(
#'   ratings, design = "p x (r:t)",
#'   facets = c(p = "person", r = "rater", t = "task"), score_column = "rating"
#' )
#'
#' # Tasks fixed in the universe of admissible observations (Appendix F).
#' g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", fixed = "t")
#'
#' # ANOVA estimates, with GENOVA's standard errors (Appendix F).
#' g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", method = "anova")
#'
#' # p x (i:h) with 2, 4, and 2 items in the levels of h (Table 7.5), and
#' # the analogous ANOVA estimates (Sec. 7.1.3).
#' g_study_general(brennan_p_x_i_in_h_unbalanced, design = "p x (i:h)", method = "anova")
#'
#' # Bayesian estimates for p x (r:t) (Table 3.4).
#' \dontrun{
#' g_study_general(
#'   brennan_p_x_r_in_t, design = "p x (r:t)", method = "bayes",
#'   bayes_options = list(seed = 1)
#' )
#' }
#'
#' # Two variables with the same persons and items (Table 9.3).
#' g_study_general(
#'   brennan_p_x_i_x_v, design = "p x i x v", method = "anova", variables = "v"
#' )
#'
#' # The same study by REML.
#' if (requireNamespace("glmmTMB", quietly = TRUE)) {
#'   g_study_general(brennan_p_x_i_x_v, design = "p x i x v", variables = "v")
#' }
#'
#' # Bayesian estimates of the same study.
#' \dontrun{
#' g_study_general(
#'   brennan_p_x_i_x_v, design = "p x i x v", method = "bayes", variables = "v",
#'   bayes_options = list(seed = 1)
#' )
#' }
#'
#' # The levels of h as three variables, with 2, 4, and 2 items of their own
#' # (Table 9.1).
#' g_study_general(
#'   brennan_p_x_i_in_h_unbalanced, design = "p x (i:h)", method = "anova",
#'   variables = "h"
#' )
#'
#' # Two variables with different missing scores. The covariance components
#' # are those of Table 11.7.
#' g_study_general(
#'   brennan_p_x_i_x_v_missing, design = "p x i x v", method = "anova",
#'   variables = "v"
#' )
#'
#' # The 0/1 scores of Table 7.7 with the logit model by maximum likelihood
#' # (Choi, 2013, Table 4), and the measures of the persons and items.
#' g_logit <- g_study_general(
#'   brennan_p_x_i_missing, design = "p x i", family = "binomial", method = "ml"
#' )
#' g_logit
#' g_logit$measures
#'
#' # The ratings of Table 3.4, from 1 to 9, with the cumulative logit model.
#' if (requireNamespace("glmmTMB", quietly = TRUE)) {
#'   g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", family = "ordinal")
#' }
#'
#' # Bayesian estimates of the logit model.
#' \dontrun{
#' g_study_general(
#'   brennan_p_x_i_missing, design = "p x i", family = "binomial",
#'   method = "bayes", bayes_options = list(seed = 1)
#' )
#' }
#'
#' @export
g_study_general <- function(data, design, facets = NULL, score_column = "score",
                            fixed = NULL, method = c("reml", "anova", "ml", "bayes"),
                            bayes_options = NULL, variables = NULL,
                            family = c("gaussian", "binomial", "ordinal"),
                            jackknife = NULL) {
  method <- match.arg(method)
  family <- match.arg(family)
  if (family == "gaussian" && method == "ml") {
    stop("method = \"ml\" is for family = \"binomial\" or \"ordinal\".", call. = FALSE)
  }
  if (family != "gaussian" && (!is.null(variables) || method == "anova")) {
    stop(
      "With family = \"", family, "\", omit variables and method = \"anova\".",
      call. = FALSE
    )
  }
  if (!is.null(variables)) {
    if (!is.null(jackknife)) {
      stop("With variables, omit jackknife.", call. = FALSE)
    }
    result <- .fit_multivariate_g_study(
      data, design, facets, score_column, fixed, method, variables, bayes_options
    )
    return(result)
  }
  return(.fit_g_study(
    data, design, facets, score_column, fixed, method,
    family = family, bayes_options = bayes_options, jackknife = jackknife
  ))
}

# The G study of g_study_general(). g_study() also gives `model_names`.
.fit_g_study <- function(data, design, facets, score_column, fixed, method,
                         model_names = NULL, family = "gaussian", bayes_options = NULL,
                         jackknife = NULL) {
  bayes_options <- .resolve_bayes_options(bayes_options, method)
  design <- .build_g_study_design(design, facets, score_column, model_names)
  fixed_facets <- .resolve_fixed_facets(fixed, design)
  dat_for_lmer <- .prepare_g_study_data(data, design)
  observed <- dat_for_lmer[!is.na(dat_for_lmer$score), ]
  if (family == "binomial" && !all(observed$score %in% c(0, 1))) {
    stop("With family = \"binomial\", the scores are 0 or 1.", call. = FALSE)
  }
  # Character scores have no order of their own.
  if (family == "ordinal" && is.character(observed$score)) {
    stop(
      "With family = \"ordinal\", the scores are numeric or a factor with its ",
      "levels in increasing order.",
      call. = FALSE
    )
  }
  observed_design <- droplevels(observed[names(design$parents)])
  rownames(observed_design) <- NULL
  sample_sizes <- .g_study_sample_sizes(observed_design, design$parents)
  balanced <- .is_balanced(observed_design, sample_sizes)
  if (!is.null(jackknife)) {
    .check_jackknife(jackknife, design, fixed_facets, sample_sizes, balanced, method, family)
  }
  effect_names <- c(design$random_effects, design$residual_effect)
  effect_labels <- vapply(
    effect_names,
    .effect_label,
    character(1),
    facet_columns = design$facet_columns,
    USE.NAMES = FALSE
  )

  # The effects whose facets are all fixed in the G study enter the model as
  # fixed effects; the other effects stay random.
  fixed_effects <- .effects_within(design$random_effects, fixed_facets)
  if (length(fixed_facets) > 0) {
    .check_fixed_facet_data(dat_for_lmer, balanced)
    design$random_effects <- setdiff(design$random_effects, fixed_effects)
  }
  fitted_effects <- c(design$random_effects, design$residual_effect)

  # Of the likelihood methods, binomial models with fixed facets or one random
  # effect use ML, and ordinal models always do.
  if (method != "bayes" &&
      (family == "ordinal" ||
         (family == "binomial" &&
            (length(fixed_facets) > 0 || length(design$random_effects) == 1)))) {
    method <- "ml"
  }
  formula <- NULL
  fit <- NULL
  fit_diagnostics <- NULL
  anova_table <- NULL
  ems_coefficients <- NULL
  draws <- NULL
  bayes_settings <- NULL
  if (method != "anova") {
    formula <- .lmer_formula(
      design$lmer_terms[design$random_effects], design$lmer_terms[fixed_effects]
    )
    model_data <- dat_for_lmer
    names(model_data) <- c("score", unname(design$model_names[names(design$facet_columns)]))
    # Preserve factor levels; order numeric scores increasingly.
    if (family == "ordinal") {
      model_data$score <- factor(model_data$score, ordered = TRUE)
    }
    # With one random term, the likelihood of the logit model is computed by
    # adaptive quadrature, as in the Rasch model with fixed items.
    n_quadrature <- 1
    if (family == "binomial" && length(design$random_effects) == 1) {
      n_quadrature <- 15
    }
    if (method == "bayes") {
      terms <- design$lmer_terms[design$random_effects]
      fit_result <- .fit_brms(
        formula, model_data, terms, bayes_options, family,
        unname(design$model_names[fixed_facets])
      )
    } else {
      fit_result <- .fit_lmer_with_diagnostics(
        formula, model_data, family, method, n_quadrature
      )
    }
    fit <- fit_result$fit
    fit_diagnostics <- fit_result$diagnostics
    if (method == "bayes") {
      draws <- .variance_component_draws(fit, design, family)
      n_levels <- .n_effect_levels(fit, design)
      has_two_levels <- .has_two_levels(fit, design, family)
      vcov <- .draw_vcov(draws, has_two_levels)
      components <- list(vc = .draw_medians(draws), se = sqrt(diag(vcov)), vcov = vcov)
      fitted_labels <- effect_labels[match(fitted_effects, effect_names)]
      bayes_settings <- list(
        prior = .brms_prior_table(fit),
        level = bayes_options$level,
        few_levels = .few_levels(n_levels, fitted_labels),
        has_two_levels = has_two_levels
      )
    } else {
      components <- .extract_variance_components(fit, design)
    }
  } else {
    anova <- .anova_table(observed, effect_names)
    .check_anova_df(anova, effect_labels)
    ems_coefficients <- .ems_coefficients(observed, effect_names, anova$df)
    estimates <- .anova_components(anova, ems_coefficients, observed, balanced, effect_labels)
    components <- list(
      vc = estimates$vc[fitted_effects],
      se = estimates$se[fitted_effects],
      vcov = estimates$vcov[fitted_effects, fitted_effects, drop = FALSE]
    )
    anova_table <- data.frame(
      effect = effect_names,
      effect_label = effect_labels,
      anova[c("df", "t_term", "sum_of_squares", "mean_square")],
      estimate = unname(estimates$vc[effect_names]),
      row.names = NULL
    )
  }

  measures <- NULL
  fixed_part_draws <- NULL
  if (family != "gaussian" && method == "bayes") {
    fixed_part_draws <- .fixed_part_draws(
      fit, design, fixed_facets, family, observed_design
    )
    measures <- .posterior_measures(
      fit, design, fixed_facets, observed_design, fixed_part_draws, bayes_options$level
    )
  } else if (family != "gaussian") {
    measures <- .facet_measures(fit, design, fixed_facets)
  }

  if (!is.null(jackknife)) {
    jackknife <- .jackknife_components(
      observed, effect_names, jackknife, components$vc, method
    )
    components$vcov <- .jackknife_vcov(
      jackknife, jackknife$estimates, diag(length(fitted_effects))
    )
    components$se <- sqrt(diag(components$vcov))
  }

  reported <- components
  reported_draws <- draws
  if (length(fixed_facets) > 0) {
    constant_effect <- NULL
    if (family != "gaussian") {
      constant_effect <- design$residual_effect
    }
    reported <- .mixed_model_components(
      components, fixed_facets, sample_sizes, constant_effect
    )
    if (method == "bayes") {
      reported_draws <- draws %*% t(reported$weights)
      reported$vc <- .draw_medians(reported_draws)
    }
  }

  # ANOVA estimates below zero are set to zero after Eq. 3.34, which uses them
  # as computed (Brennan 2001, pp. 84 and 90). Their standard errors are those
  # of the estimates as computed.
  if (method == "anova") {
    components$vc <- pmax(components$vc, 0)
    reported$vc <- pmax(reported$vc, 0)
  }

  vc_table <- data.frame(
    effect = effect_names,
    effect_label = effect_labels,
    variance_estimate = unname(reported$vc[effect_names]),
    standard_error = unname(reported$se[effect_names]),
    row.names = NULL
  )
  if (method == "bayes") {
    vc_table <- .add_intervals(vc_table, reported_draws, bayes_options$level)
  }
  # The residual of the logit models is the constant pi^2 / 3.
  if (family != "gaussian") {
    uncertainty <- intersect(c("standard_error", "lower", "upper"), names(vc_table))
    vc_table[vc_table$effect == design$residual_effect, uncertainty] <- NA_real_
  }

  # variance_component holds the fitted components, the input to
  # d_study_general(); variance_components is the reported table.
  result <- list(
    fit = fit,
    fit_diagnostics = fit_diagnostics,
    variance_component = components$vc,
    variance_component_se = components$se,
    variance_component_vcov = components$vcov,
    method = method,
    family = family,
    anova_table = anova_table,
    ems_coefficients = ems_coefficients,
    formula = formula,
    g_design = design$g_design,
    parents = design$parents,
    facet_columns = design$facet_columns,
    fixed_facets = fixed_facets,
    sample_sizes = sample_sizes,
    observed_design = observed_design,
    scores = observed$score,
    balanced = balanced,
    variance_components = vc_table,
    measures = measures,
    parameter_vcov = components$parameter_vcov,
    variance_component_draws = draws,
    jackknife = jackknife,
    fixed_part_draws = fixed_part_draws,
    bayes_settings = bayes_settings
  )
  class(result) <- "g_study_general"
  return(result)
}

#' @export
print.g_study_general <- function(x, ..., digits = 7) {
  cat("\n")
  cat("========================================================\n")
  cat("G study: ", x$g_design, "\n", sep = "")
  cat("========================================================\n\n")
  facets <- names(x$facet_columns)
  if (any(unname(x$facet_columns) != facets)) {
    facet_labels <- vapply(facets, .facet_display, character(1), facet_columns = x$facet_columns)
    cat("Facets: ", paste(facet_labels, collapse = ", "), "\n", sep = "")
  }
  cat(.sample_size_lines(x$observed_design, x$parents, x$facet_columns, x$sample_sizes), sep = "\n")
  if (!is.null(x$source)) {
    source_lines <- c(
      mean_squares = "From mean squares and sample sizes.",
      variance_components = "From variance components and sample sizes.",
      assumed = "Planned G study with assumed components and expected mean squares."
    )
    cat(source_lines[[x$source]], "\n", sep = "")
  }
  cat("\n")
  .print_estimation(x, digits)
  cat("\n")
  table_title <- "G-study variance components"
  if (.latent_response(x$family)) {
    table_title <- paste(table_title, "(squared logits)")
  }
  if (length(x$fixed_facets) > 0) {
    fixed_labels <- paste0(x$fixed_facets, " (N = n = ", x$sample_sizes[x$fixed_facets], ")")
    table_title <- paste0(
      table_title, " with ", paste(fixed_labels, collapse = " and "), " fixed"
    )
  }
  cat(table_title, ":\n", sep = "")
  print(x$variance_components, digits = digits, row.names = FALSE)
  fixed_effects <- .effects_within(x$variance_components$effect, x$fixed_facets)
  if (length(fixed_effects) > 0) {
    cat("Fixed effects, whose rows are NA: ", paste(fixed_effects, collapse = ", "), "\n",
        sep = "")
  }
  if (.latent_response(x$family)) {
    residual_effect <- x$variance_components$effect[nrow(x$variance_components)]
    cat(
      "The component of ", residual_effect,
      " is the fixed logistic residual pi^2 / 3; its SE is not estimated.\n",
      sep = ""
    )
  }
  .print_estimation_notes(x, fixed_effects)
  return(invisible(x))
}

# The printed estimation step of a G study: the lmer formula, with the priors
# of a Bayesian fit, or the ANOVA table and expected mean squares.
.print_estimation <- function(x, digits) {
  if (x$method != "anova") {
    cat("Model formula:\n")
    cat(paste(deparse(x$formula, width.cutoff = 500), collapse = "\n"), "\n", sep = "")
    if (.latent_response(x$family)) {
      estimation <- c(reml = "REML", ml = "maximum likelihood", bayes = "Bayesian")
      cat("Estimation: ", estimation[[x$method]], "\n", sep = "")
    }
    if (x$method == "bayes") {
      truncated <- "sd and sigma"
      if (.latent_response(x$family)) {
        truncated <- "sd"
      }
      cat("\nPriors, truncated at zero for ", truncated, ":\n", sep = "")
      print(x$bayes_settings$prior, row.names = FALSE)
    }
    return(invisible(NULL))
  }
  cat("ANOVA table:\n")
  print(x$anova_table, digits = digits, row.names = FALSE)
  cat("\n")
  effect_labels <- x$anova_table$effect_label
  names(effect_labels) <- x$anova_table$effect
  .print_expected_mean_squares(x$ems_coefficients, effect_labels)
  return(invisible(NULL))
}

# The lmer fit diagnostics; the notes and diagnostics of Bayesian estimates;
# or a note when an ANOVA estimate of a random effect, one not in
# `fixed_effects`, is below zero.
.print_estimation_notes <- function(x, fixed_effects) {
  if (!is.null(x$jackknife)) {
    cat("Standard errors: jackknife over ", x$facet_columns[[x$jackknife$facet]], "\n", sep = "")
  }
  if (x$method == "bayes") {
    .print_posterior_note(x$bayes_settings$level)
    .print_few_levels(x$bayes_settings$few_levels)
    if (any(x$bayes_settings$has_two_levels)) {
      cat("A component that uses an effect with fewer than 3 levels has an NA standard\n")
      cat("error: its posterior SD is infinite or unstable.\n")
      if (.latent_response(x$family)) {
        cat("Levels whose scores are all in the lowest or all in the highest category\n")
        cat("are not counted.\n")
      }
    }
    .print_brms_fit_diagnostics(x$fit_diagnostics)
    return(invisible(NULL))
  }
  if (x$method != "anova") {
    .print_lmer_fit_diagnostics(x$fit_diagnostics)
    return(invisible(NULL))
  }
  random_rows <- !(x$anova_table$effect %in% fixed_effects)
  if (any(x$anova_table$estimate[random_rows] < 0)) {
    cat("Estimates below zero are set to zero; the ANOVA table gives them as computed.\n")
  }
  return(invisible(NULL))
}
