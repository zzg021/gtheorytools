# Posteriors of the logit models computed by numerical integration, without
# sampling.

# The probability of each score pattern of two items, 00, 01, 10, and 11, for
# a person effect with each SD in `sd_p` and each pair of item logits in
# `item_logit`: a list with an element for each SD, each a list of matrices of
# item 1 by item 2. The integral over the person effect is a sum over a grid
# of 0.1 SD.
two_item_patterns <- function(item_logit, sd_p) {
  z <- seq(-7, 7, by = 0.1)
  mass <- 0.1 * dnorm(z)
  result <- vector("list", length(sd_p))
  for (k in seq_along(sd_p)) {
    correct <- plogis(outer(item_logit, sd_p[k] * z, `+`))
    wrong <- 1 - correct
    weighted <- function(first, second) {
      return(first %*% (mass * t(second)))
    }
    result[[k]] <- list(
      weighted(wrong, wrong), weighted(wrong, correct),
      weighted(correct, wrong), weighted(correct, correct)
    )
  }
  return(result)
}

# The likelihood of the scores of two items, up to a constant, for each pair
# of item logits and each SD of the persons. `counts` holds the numbers of
# persons with the patterns 00, 01, 10, and 11.
two_item_likelihood <- function(counts, item_logit, sd_p) {
  patterns <- two_item_patterns(item_logit, sd_p)
  log_likelihood <- lapply(patterns, function(probabilities) {
    terms <- Map(function(count, probability) {
      if (count == 0) {
        return(0 * probability)
      }
      return(count * log(probability))
    }, counts, probabilities)
    return(Reduce(`+`, terms))
  })
  largest <- max(vapply(log_likelihood, max, numeric(1)))
  return(lapply(log_likelihood, function(x) exp(x - largest)))
}

pattern_counts <- function(dat) {
  scores <- tapply(dat$score, list(dat$p, dat$i), sum)
  return(tabulate(1 + 2 * scores[, 1] + scores[, 2], nbins = 4))
}

# The prior density of a standard deviation, times the SD, which makes it a
# density in the log of the SD.
log_sd_prior <- function(sd_values) {
  return(sd_values * dt(sd_values / signif(sqrt(pi^2 / 3), 4), df = 3))
}

# Each posterior probability from the integral is within .03 of that from the
# draws. With about 2000 effective draws the sampling SD of a share is at most
# .011.
expect_shares <- function(shares, probabilities) {
  testthat::expect_lt(max(abs(unname(shares) - probabilities)), 0.03)
  return(invisible(NULL))
}

# The share of the posterior, with weights `weight` at the increasing points
# `value`, at or below each of `at`.
posterior_share <- function(at, value, weight) {
  weight <- weight / sum(weight)
  midpoint_share <- cumsum(weight) - weight / 2
  return(approx(value, midpoint_share, at, rule = 2)$y)
}
