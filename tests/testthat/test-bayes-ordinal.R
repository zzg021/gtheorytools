# method = "bayes" for ordinal scores: the posterior of i:p against its
# calculation by numerical integration, and the names of the measures.

# With three categories, the parameters of i:p are two thresholds and the SD
# of the persons, and the scores of a person enter by their counts in the
# categories.
test_that("The posterior of i:p agrees with its integral", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(5)
  dat <- expand.grid(i = 1:4, p = 1:40)
  latent <- rnorm(40, 0, 1.2)[dat$p] + rlogis(nrow(dat))
  dat$score <- cut(latent, c(-Inf, -0.8, 1, Inf), labels = c("low", "middle", "high"))
  g <- g_study_general(
    dat, "i:p", family = "ordinal", method = "bayes",
    bayes_options = list(iter = 6000, seed = 1)
  )

  counts <- unclass(table(dat$p, dat$score))
  patterns <- unique(counts)
  pattern_of_person <- match(
    apply(counts, 1, paste, collapse = " "), apply(patterns, 1, paste, collapse = " ")
  )
  persons_with_pattern <- tabulate(pattern_of_person)
  threshold <- seq(-4, 4, by = 0.1)
  sd_p <- exp(seq(log(0.05), log(6), length.out = 45))
  z <- seq(-6, 6, by = 0.15)
  mass <- 0.15 * dnorm(z)
  pairs <- expand.grid(first = threshold, second = threshold)
  pairs <- pairs[pairs$second > pairs$first, ]
  # Thresholds far from the category shares have a negligible likelihood.
  share <- cumsum(colMeans(counts) / 4)
  near <- abs(plogis(pairs$first) - share[1]) < 0.25 &
    abs(plogis(pairs$second) - share[2]) < 0.25
  pairs <- pairs[near, ]
  prior <- dt(pairs$first / 2.5, 3) * dt(pairs$second / 2.5, 3)

  # The effects of the persons with the lowest and highest medians.
  persons <- g$measures[g$measures$effect == "p", ]
  shown <- persons[c(which.min(persons$measure), which.max(persons$measure)), ]
  shown_pattern <- pattern_of_person[match(shown$level, rownames(counts))]
  weight <- matrix(0, nrow(pairs), length(sd_p))
  below <- array(0, c(nrow(pairs), length(sd_p), 2))
  for (s in seq_along(sd_p)) {
    theta <- sd_p[s] * z
    low <- plogis(outer(pairs$first, theta, `-`))
    high <- 1 - plogis(outer(pairs$second, theta, `-`))
    middle <- 1 - low - high
    log_likelihood <- 0
    for (k in seq_len(nrow(patterns))) {
      kernel <- low^patterns[k, 1] * middle^patterns[k, 2] * high^patterns[k, 3]
      marginal <- as.vector(kernel %*% mass)
      log_likelihood <- log_likelihood + persons_with_pattern[k] * log(marginal)
      for (m in which(shown_pattern == k)) {
        # Points within a step of the median count in proportion.
        included <- pmin(pmax((shown$measure[m] - theta) / (sd_p[s] * 0.15) + 0.5, 0), 1)
        below[, s, m] <- as.vector(kernel %*% (mass * included)) / marginal
      }
    }
    weight[, s] <- log_likelihood + log(prior) + log(log_sd_prior(sd_p[s]))
  }
  weight <- exp(weight - max(weight))
  weight <- weight / sum(weight)

  probabilities <- c(0.025, 0.5, 0.975)
  sampled_p <- sqrt(quantile(g$variance_component_draws[, "p"], probabilities))
  expect_shares(posterior_share(sampled_p, sd_p, colSums(weight)), probabilities)
  thresholds <- g$fixed_part_draws$thresholds
  for (k in 1:2) {
    marginal <- tapply(rowSums(weight), pairs[[k]], sum)
    expect_shares(
      posterior_share(quantile(thresholds[, k], probabilities),
                      as.numeric(names(marginal)), marginal),
      probabilities
    )
  }
  for (m in 1:2) {
    expect_shares(sum(weight * below[, , m]), 0.5)
  }

  # The EAP reliability uses 1000 of the 12000 draws.
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 4))
  eap_draws <- d$coefficient_draws[, "EAP"]
  expect_equal(sum(!is.na(eap_draws)), 1000)
  bounds <- quantile(eap_draws, c(.025, .975), na.rm = TRUE, names = FALSE)
  expect_equal(unname(confint(d, 6)[1, ]), bounds)
  expect_equal(d$coefficient_results$estimate[6], median(eap_draws, na.rm = TRUE))
  comparison <- compare_d_studies_general(
    g, "p", universe_sizes = c(i = Inf), d_sizes = list(i = c(4, 8)), cost = ~ i
  )
  selection <- find_d_designs(comparison, "EAP", budget = 8)
  first <- selection$designs[1, ]
  difference <- eap_draws - comparison$coefficient_draws[[2]][, "EAP"]
  expect_equal(first$diff_best, median(difference, na.rm = TRUE))
  expect_equal(first$se_diff_best, sd(difference, na.rm = TRUE))
})

test_that("Measures have the names of the levels in the data", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # brms would join task "1" with rater "1_1" and task "1_1" with rater "1"
  # to one name. Rater "x" gives the highest scores and rater "1_1" of task
  # "1" the lowest.
  set.seed(6)
  dat <- expand.grid(p = 1:15, r = c("1", "1_1", "x"), t = c("1", "1_1"))
  rater_effect <- c("1:1" = 0, "1_1:1" = -4, "x:1" = 4, "1:1_1" = 0, "1_1:1_1" = 0,
                    "x:1_1" = 0)
  latent <- rnorm(15)[dat$p] + rater_effect[paste(dat$r, dat$t, sep = ":")] +
    rlogis(nrow(dat))
  dat$score <- findInterval(latent, c(-2, 0, 2))
  g <- g_study_general(
    dat, "p x (r:t)", family = "ordinal", method = "bayes", fixed = "t",
    bayes_options = list(chains = 2, iter = 1000, seed = 1)
  )
  raters <- g$measures[g$measures$effect == "r:t", ]
  expect_setequal(raters$level, names(rater_effect))
  expect_identical(raters$level[which.max(raters$measure)], "x:1")
  expect_identical(raters$level[which.min(raters$measure)], "1_1:1")
  expect_identical(g$measures$level[g$measures$effect == "t"], c("1", "1_1"))
  expect_identical(
    names(g$measures),
    c("effect", "effect_label", "level", "measure", "standard_error", "lower", "upper")
  )
})
