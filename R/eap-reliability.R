# The reliability of the posterior mean (EAP) of the object of measurement
# given the total score, for dichotomous and ordinal scores in p x i and i:p.

# Pr(total = t | theta) at each value of theta, by adding the items one at a
# time. `item_prob` holds one matrix per item, with rows theta and columns
# the item scores 0, 1, ...; the columns of the result are the totals.
.total_distribution <- function(item_prob) {
  totals <- matrix(1, nrow(item_prob[[1L]]), 1L)
  for (item in item_prob) {
    updated <- matrix(0, nrow(totals), ncol(totals) + ncol(item) - 1L)
    for (k in seq_len(ncol(item))) {
      columns <- seq_len(ncol(totals)) + k - 1L
      updated[, columns] <- updated[, columns] + totals * item[, k]
    }
    totals <- updated
  }
  return(totals)
}

# The logs of the elementary symmetric functions of exp(form_logit), one
# form per row: column t + 1 is the log of the sum, over the sets of t items,
# of exp(the sum of their logits). Items are added one at a time on the log
# scale.
.log_symmetric_functions <- function(form_logit) {
  n_items <- ncol(form_logit)
  log_gamma <- matrix(-Inf, nrow(form_logit), n_items + 1L)
  log_gamma[, 1L] <- 0
  for (i in seq_len(n_items)) {
    columns <- 1L + seq_len(i)
    kept <- log_gamma[, columns, drop = FALSE]
    added <- form_logit[, i] + log_gamma[, columns - 1L, drop = FALSE]
    larger <- pmax(kept, added)
    log_gamma[, columns] <- larger + log1p(exp(pmin(kept, added) - larger))
  }
  return(log_gamma)
}

# mass * Pr(total = t | theta) for dichotomous scores with
# logit P(X_i = 1 | theta) = theta + form_logit_i, as an array of theta by
# form (the rows of form_logit) by total. Pr(total = t | theta) =
# exp(t theta) gamma_t / prod_i [1 + exp(theta + form_logit_i)], with gamma_t
# the elementary symmetric function of exp(form_logit), so the items enter
# once rather than at every value of theta.
.dichotomous_joint <- function(theta, mass, form_logit) {
  log_gamma <- .log_symmetric_functions(form_logit)
  # log prod_i [1 + exp(theta + form_logit_i)], theta by form
  log_normalizer <- matrix(0, length(theta), nrow(form_logit))
  for (i in seq_len(ncol(form_logit))) {
    eta <- outer(theta, form_logit[, i], `+`)
    log_normalizer <- log_normalizer + pmax(eta, 0) + log1p(exp(-abs(eta)))
  }
  log_base <- log(mass) - log_normalizer
  totals <- seq_len(ncol(log_gamma)) - 1L
  joint <- array(0, c(length(theta), nrow(form_logit), length(totals)))
  for (t in seq_along(totals)) {
    joint[, , t] <- exp(log_base + theta * totals[t] +
                          rep(log_gamma[, t], each = length(theta)))
  }
  return(joint)
}

# Var(E[theta | total]) / sd^2 for theta ~ N(0, sd^2) and items with
# P(X_i <= k | theta) = F(thresholds_k - theta - item_logit_i), the score
# counted from the lowest category, for one form (a vector of logits) or one
# form per row of a matrix. The threshold of dichotomous scores is zero, so
# logit P(X_i = 1 | theta) = theta + item_logit_i, and their total is
# sufficient for theta: E[theta | total] is then the posterior mean given the
# scores. The integrals over theta are sums over a grid with steps of `step`
# SDs: 0.05 resolves the posterior of theta for reliabilities up to .998, and
# 0.1 up to .99.
.eap_reliability <- function(sd, item_logit, thresholds, step = 0.05) {
  form_logit <- rbind(item_logit, deparse.level = 0)
  # A person variance at the zero boundary leaves nothing to predict.
  if (sd == 0) {
    return(numeric(nrow(form_logit)))
  }
  z <- seq(-8, 8, by = step)
  mass <- step * dnorm(z)
  theta <- sd * z
  # One threshold: P(X_i = 1 | theta) = plogis(theta + item_logit_i - threshold)
  if (length(thresholds) == 1L) {
    joint <- .dichotomous_joint(theta, mass, form_logit - thresholds)
  } else {
    # The rows of the matrices are the values of theta within each form.
    item_prob <- vector("list", ncol(form_logit))
    for (i in seq_len(ncol(form_logit))) {
      eta <- as.vector(outer(theta, form_logit[, i], `+`))
      cumulative <- plogis(outer(-eta, thresholds, `+`))
      item_prob[[i]] <- cbind(cumulative, 1) - cbind(0, cumulative)
    }
    joint <- mass * .total_distribution(item_prob)
    dim(joint) <- c(length(theta), nrow(form_logit), ncol(joint))
  }
  # Form by total
  total_prob <- colSums(joint)
  first_moment <- colSums(theta * joint)
  ratio <- first_moment^2 / total_prob
  # Totals of long forms whose probability is zero in floating point
  ratio[!(total_prob > 0)] <- 0
  return(rowSums(ratio) / sd^2)
}

# Standard normal deviates for the conditions (columns) of a set of forms
# (rows). Each column holds the values qnorm((k - 0.5) / n_forms) in an order
# of its own, a Latin hypercube, so the effect of every condition has the
# normal distribution over the forms. The orders are those of a multiplicative
# congruential sequence (Park & Miller, 1988), the same at every call. There
# are 4000 / n forms of n conditions, and at least 20: longer forms differ
# less from one another.
.form_deviates <- function(n_conditions) {
  n_forms <- max(20, ceiling(4000 / n_conditions))
  strata <- qnorm((seq_len(n_forms) - 0.5) / n_forms)
  deviates <- matrix(0, n_forms, n_conditions)
  state <- 558
  for (j in seq_len(n_conditions)) {
    sequence <- numeric(n_forms)
    for (k in seq_len(n_forms)) {
      state <- (16807 * state) %% 2147483647
      sequence[k] <- state
    }
    deviates[, j] <- strata[order(sequence)]
  }
  return(deviates)
}

# The mean of the EAP reliability over forms whose conditions have normal
# logits with mean `mean_logit` and SD `condition_sd` at an effect of zero.
# `forms` holds one matrix of deviates for each number of conditions an
# object of measurement has, and `share` the share of the objects with it.
.mean_eap_reliability <- function(sd, condition_sd, mean_logit, thresholds, forms,
                                  share) {
  mean_reliability <- 0
  for (s in seq_along(forms)) {
    deviates <- forms[[s]]
    # With a zero condition variance, every form has the same reliability.
    if (condition_sd == 0) {
      deviates <- deviates[1L, , drop = FALSE]
    }
    form_logit <- mean_logit + condition_sd * deviates
    by_form <- .eap_reliability(sd, form_logit, thresholds)
    mean_reliability <- mean_reliability + share[s] * mean(by_form)
  }
  return(mean_reliability)
}

# The EAP reliability is reported for dichotomous and ordinal scores in the
# designs of the object of measurement and one other facet, crossed with it
# or nested within it.
.has_eap_reliability <- function(g_study_result) {
  return(.latent_response(g_study_result$family) &&
           length(g_study_result$parents) == 2L)
}

# The EAP row and its delta-method SE. Fixed conditions use their G-study
# logits; random crossed conditions are averaged over forms with known
# effects. Nested conditions share one distribution given the object's
# effect. With the G-study pattern (d_sizes = NULL), average over the
# observed numbers of scores per object.
.eap_coefficient <- function(g_study_result, object_of_measurement, d_sizes,
                             se_available) {
  fit <- g_study_result$fit
  facet <- setdiff(names(g_study_result$parents), object_of_measurement)
  object_sd <- sqrt(g_study_result$variance_component[[object_of_measurement]])
  ordinal <- g_study_result$family == "ordinal"
  thresholds <- numeric(0)
  if (inherits(fit, "glmmTMB")) {
    fixed_effects <- glmmTMB::fixef(fit)$cond
  } else {
    fixed_effects <- lme4::fixef(fit)
  }
  # The intercept of the cumulative logit model is zero.
  if (ordinal) {
    thresholds <- glmmTMB::family_params(fit)
    fixed_effects <- fixed_effects[names(fixed_effects) != "(Intercept)"]
  }
  # The thresholds are the last parameters; dichotomous scores have the
  # threshold zero.
  thresholds_of <- function(parameters) {
    if (!ordinal) {
      return(0)
    }
    rows <- length(parameters) - length(thresholds) + seq_along(thresholds)
    return(parameters[rows])
  }

  if (length(g_study_result$fixed_facets) > 0) {
    # One row of the fixed-effects design for each condition: its logit at an
    # effect of zero.
    condition_design <- unique(lme4::getME(fit, "X"))[, names(fixed_effects), drop = FALSE]
    reliability <- function(parameters) {
      beta <- parameters[1L + seq_along(fixed_effects)]
      condition_logit <- drop(condition_design %*% beta)
      return(.eap_reliability(parameters[1L], condition_logit, thresholds_of(parameters)))
    }
    estimate <- c(object_sd, fixed_effects, thresholds)
    estimate_vcov <- g_study_result$parameter_vcov
  } else {
    if (is.null(d_sizes)) {
      scores_per_object <- table(g_study_result$observed_design[[object_of_measurement]])
      length_counts <- table(scores_per_object)
      n_conditions <- as.integer(names(length_counts))
      share <- as.vector(length_counts) / sum(length_counts)
    } else {
      n_conditions <- d_sizes[[facet]]
      share <- 1
      # With more and more conditions the total score determines the effect.
      if (is.infinite(n_conditions)) {
        # At the zero boundary .eap_reliability() is zero for every length.
        return(data.frame(quantity = "EAP", estimate = as.numeric(object_sd > 0),
                          standard_error = 0))
      }
    }
    nested <- length(g_study_result$parents[[facet]]) > 0
    if (nested) {
      forms <- lapply(n_conditions, function(n) {
        return(matrix(0, 1L, n))
      })
      facet_sd <- numeric(0)
    } else {
      forms <- lapply(n_conditions, .form_deviates)
      facet_sd <- sqrt(g_study_result$variance_component[[facet]])
    }
    # The parameters are the SD of the object, the SD of a crossed facet, the
    # grand mean of dichotomous scores, which is the mean logit of a
    # condition, and the thresholds.
    reliability <- function(parameters) {
      condition_sd <- 0
      if (!nested) {
        condition_sd <- parameters[2L]
      }
      mean_logit <- 0
      if (!ordinal) {
        mean_logit <- parameters[length(parameters)]
      }
      return(.mean_eap_reliability(
        parameters[1L], condition_sd, mean_logit, thresholds_of(parameters),
        forms, share
      ))
    }
    estimate <- c(object_sd, facet_sd, fixed_effects, thresholds)
    rows <- c(object_of_measurement, facet[!nested], names(fixed_effects),
              names(thresholds))
    estimate_vcov <- g_study_result$parameter_vcov[rows, rows]
  }
  estimate <- unname(estimate)

  standard_error <- NA_real_
  if (se_available) {
    # Forward differences take one value of the reliability for each
    # parameter, and give the standard error of numDeriv's default method to
    # about 4 digits.
    gradient <- numDeriv::grad(reliability, estimate, method = "simple")
    variance <- drop(gradient %*% estimate_vcov %*% gradient)
    standard_error <- sqrt(variance)
  }
  return(data.frame(
    quantity = "EAP", estimate = reliability(estimate), standard_error = standard_error
  ))
}

# The EAP reliability at the parameters of each posterior draw, NA for draws
# that are not used. Fixed conditions have their logits in the draw. Random
# crossed conditions are averaged over 20 of the forms of .form_deviates(),
# taken in turn, so successive draws use other forms. Ordinal scores take
# longer and use at most `max_ordinal_draws` draws, evenly spaced. The grid
# has steps of 0.1 SD.
.eap_draws <- function(g_study_result, object_of_measurement, d_sizes,
                       max_ordinal_draws = 1000) {
  facet <- setdiff(names(g_study_result$parents), object_of_measurement)
  sds <- sqrt(g_study_result$variance_component_draws)
  object_sd <- sds[, object_of_measurement]
  logit <- g_study_result$fixed_part_draws$logit
  thresholds <- g_study_result$fixed_part_draws$thresholds
  n_draws <- length(object_sd)
  used <- seq_len(n_draws)
  if (g_study_result$family == "ordinal" && n_draws > max_ordinal_draws) {
    used <- round(seq(1, n_draws, length.out = max_ordinal_draws))
  }
  result <- rep(NA_real_, n_draws)

  if (length(g_study_result$fixed_facets) > 0) {
    for (d in used) {
      result[d] <- .eap_reliability(object_sd[d], logit[d, ], thresholds[d, ], 0.1)
    }
    return(result)
  }

  if (is.null(d_sizes)) {
    scores_per_object <- table(g_study_result$observed_design[[object_of_measurement]])
    length_counts <- table(scores_per_object)
    n_conditions <- as.integer(names(length_counts))
    share <- as.vector(length_counts) / sum(length_counts)
  } else {
    n_conditions <- d_sizes[[facet]]
    share <- 1
    # With more and more conditions the total score determines the effect.
    if (is.infinite(n_conditions)) {
      result[used] <- 1
      return(result)
    }
  }
  # The conditions nested within an object have no effect of their own.
  nested <- length(g_study_result$parents[[facet]]) > 0
  condition_sd <- rep(0, n_draws)
  if (!nested) {
    condition_sd <- sds[, facet]
  }
  result[used] <- 0
  for (s in seq_along(n_conditions)) {
    deviates <- .form_deviates(n_conditions[s])
    for (k in seq_along(used)) {
      d <- used[k]
      forms <- 1L
      if (!nested) {
        forms <- (20 * (k - 1) + 0:19) %% nrow(deviates) + 1
      }
      form_logit <- logit[d, 1] + condition_sd[d] * deviates[forms, , drop = FALSE]
      by_form <- .eap_reliability(object_sd[d], form_logit, thresholds[d, ], 0.1)
      result[d] <- result[d] + share[s] * mean(by_form)
    }
  }
  return(result)
}

# The line printed under the coefficients of a D study with the EAP row.
.eap_note <- function(g_study_result, object_of_measurement) {
  note <- paste0("EAP: reliability of the posterior mean of ", object_of_measurement,
                 " given the total score")
  facet <- setdiff(names(g_study_result$parents), object_of_measurement)
  crossed <- length(g_study_result$parents[[facet]]) == 0
  if (crossed && length(g_study_result$fixed_facets) == 0) {
    note <- paste0(note, ", the mean over samples of ", facet, " with known effects")
  }
  return(paste0(note, "."))
}
