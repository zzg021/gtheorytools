# method = "bayes" for dichotomous scores: D studies from posterior draws
# against the D study of each draw, and posteriors against their calculation
# by numerical integration.

test_that("pi^2 / 3 stays error in the D study of each draw", {
  set.seed(40)
  dat <- expand.grid(p = 1:12, i = 1:4, h = 1:3)
  person_by_h <- interaction(dat$p, dat$h)
  eta <- rnorm(12, 0, 1.2)[dat$p] + rnorm(3, 0, 0.8)[dat$h] +
    rnorm(12)[interaction(dat$i, dat$h)] + rnorm(36, 0, 0.9)[person_by_h]
  dat$score <- rbinom(nrow(dat), 1, plogis(eta))
  g <- g_study_general(dat, "p x (i:h)", family = "binomial", method = "ml")

  # Random, finite, and fixed facets, and items without limit.
  expect_d_study_of_each_draw(g, c(i = Inf, h = Inf), c(i = 5, h = 2))
  expect_d_study_of_each_draw(g, c(i = 8, h = 6), c(i = 4, h = 2))
  expect_d_study_of_each_draw(g, c(i = 4, h = 3), c(i = 4, h = 3))
  expect_d_study_of_each_draw(g, c(i = Inf, h = 3), c(i = Inf, h = 3))
  g_fixed <- g_study_general(dat, "p x (i:h)", family = "binomial", fixed = "h")
  expect_d_study_of_each_draw(g_fixed, c(i = Inf), c(i = 5))

  # The G-study pattern of missing scores.
  dat$score[c(1, 14, 60)] <- NA
  g_missing <- g_study_general(dat, "p x (i:h)", family = "binomial", method = "ml")
  expect_d_study_of_each_draw(g_missing, c(i = Inf, h = Inf))
})

# A Bayesian G study of p x i or i:p with given draws of its parameters.
logit_draws <- function(parents, sd_p, sd_i, logit, thresholds, family = "binomial",
                        fixed_facets = character(0)) {
  components <- cbind(p = sd_p^2, i = sd_i^2, pi = pi^2 / 3)
  return(list(
    parents = parents, family = family, fixed_facets = fixed_facets,
    variance_component_draws = components,
    fixed_part_draws = list(logit = logit, thresholds = thresholds),
    observed_design = data.frame(p = rep(1:3, c(2, 2, 4)), i = c(1:2, 1:2, 1:4))
  ))
}

test_that("The EAP reliability of each draw is that of its parameters", {
  crossed <- list(p = character(0), i = character(0))

  # 100 draws of one set of parameters use each of the 2000 forms of 2 items
  # once, so their mean is the mean over all the forms.
  same <- logit_draws(
    crossed, rep(1.3, 100), rep(0.8, 100), matrix(0.4, 100, 1), matrix(0, 100, 1)
  )
  draws <- .eap_draws(same, "p", c(i = 2))
  forms <- list(.form_deviates(2))
  expect_equal(mean(draws), .mean_eap_reliability(1.3, 0.8, 0.4, 0, forms, 1))
  expect_true(all(.eap_draws(same, "p", c(i = Inf)) == 1))

  # Without d_sizes, two persons have 2 scores and one has 4.
  pattern <- .eap_draws(same, "p", NULL)
  expect_equal(pattern, draws * 2 / 3 + .eap_draws(same, "p", c(i = 4)) / 3)

  # Fixed items have their logits in each draw, and nested items one logit.
  sd_p <- c(0.6, 1.5, 3)
  logit <- cbind(c(-1, 0, 2), c(1, 0.5, 0), c(0, 2, -2))
  fixed <- logit_draws(crossed, sd_p, 0, logit, matrix(0, 3, 1), fixed_facets = "i")
  nested <- logit_draws(
    list(p = character(0), i = "p"), sd_p, 0, logit[, 1, drop = FALSE], matrix(0, 3, 1)
  )
  for (d in 1:3) {
    expect_equal(.eap_draws(fixed, "p", c(i = 3))[d],
                 .eap_reliability(sd_p[d], logit[d, ], 0))
    expect_equal(.eap_draws(nested, "p", c(i = 5))[d],
                 .eap_reliability(sd_p[d], rep(logit[d, 1], 5), 0))
  }

  # Ordinal scores use evenly spaced draws, and the others are NA.
  thresholds <- cbind(c(-1, -2, 0), c(1, 0, 0.5))
  ordinal <- logit_draws(
    list(p = character(0), i = "p"), sd_p, 0, matrix(0, 3, 1), thresholds, "ordinal"
  )
  expect_equal(
    .eap_draws(ordinal, "p", c(i = 4), max_ordinal_draws = 2),
    c(.eap_reliability(sd_p[1], rep(0, 4), thresholds[1, ]), NA,
      .eap_reliability(sd_p[3], rep(0, 4), thresholds[3, ]))
  )
})

test_that("Levels with all scores in one extreme category do not bound a variance", {
  # The slope of the log likelihood of an SD s in log s, for large s, with
  # one random effect, 10 scores per level, and a flat grand mean:
  # -(m - 1) with m levels whose scores vary.
  log_likelihood <- function(n_correct, s) {
    step <- 0.1
    effect <- seq(-60, 60, by = step)
    center <- seq(-12, 12, length.out = 801) * s
    total <- numeric(length(center))
    for (k in n_correct) {
      kernel <- plogis(effect)^k * plogis(-effect)^(10 - k)
      integral <- vapply(
        center, function(mean) sum(kernel * dnorm(effect, mean, s)) * step, numeric(1)
      )
      if (k == 10) {
        integral <- integral + pnorm(60, center, s, lower.tail = FALSE)
      }
      total <- total + log(integral)
    }
    return(log(sum(exp(total - max(total))) * s) + max(total))
  }
  slope <- function(n_correct) {
    return((log_likelihood(n_correct, 800) - log_likelihood(n_correct, 400)) / log(2))
  }
  expect_equal(slope(c(3, 5, 7)), -2, tolerance = 0.01)
  expect_equal(slope(c(3, 5, 10)), -1, tolerance = 0.01)

  design <- .build_g_study_design("p x i", NULL, "score")
  dat <- expand.grid(p = factor(1:4), i = factor(1:3))
  dat$score <- c(0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0)
  expect_identical(
    .has_two_levels(list(data = dat), design, "binomial"), c(p = FALSE, i = FALSE, pi = FALSE)
  )
  dat$score[dat$i == 3] <- 1
  expect_identical(
    .has_two_levels(list(data = dat), design, "binomial"), c(p = FALSE, i = TRUE, pi = FALSE)
  )
  # Every score of item 3 in the middle category bounds its effect.
  dat$score <- c(1, 2, 3, 1, 3, 1, 1, 3, 2, 2, 2, 2)
  dat$score <- factor(dat$score, ordered = TRUE)
  expect_false(.has_two_levels(list(data = dat), design, "ordinal")[["i"]])
})

test_that("The scale of the default priors is that of the logistic residual", {
  skip_if_not_installed("brms")
  prior <- .brms_prior(NULL, 5, "binomial")
  expect_identical(prior$prior, "student_t(3, 0, 1.814)")
  prior <- .brms_prior(brms::set_prior("normal(0, 1)", class = "b"), 5, "ordinal", TRUE)
  expect_identical(prior$class, c("sd", "b"))
  expect_identical(prior$prior[2], "normal(0, 1)")

  # The contrasts give every level the same prior variance.
  contrasts <- .orthonormal_contrasts(5)
  expect_equal(contrasts %*% t(contrasts), diag(5) - 1 / 5, ignore_attr = TRUE)
})

# Two items in p x i. With the grid of the item logits, the persons' SD, the
# items' SD, and the grand mean, each share below is the posterior probability
# of a value at or below the quantile from the draws.
test_that("The posterior of p x i with random items agrees with its integral", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(8)
  dat <- expand.grid(p = 1:60, i = 1:2)
  dat$score <- rbinom(120, 1, plogis(rnorm(60, 0, 1.5)[dat$p] + c(-0.4, 0.9)[dat$i]))
  g <- g_study_general(
    dat, "p x i", family = "binomial", method = "bayes",
    bayes_options = list(iter = 6000, seed = 1)
  )
  expect_identical(g$method, "bayes")

  item_logit <- seq(-5, 6, by = 0.1)
  sd_p <- exp(seq(log(0.02), log(40), length.out = 60))
  sd_i <- exp(seq(log(0.1), log(200), length.out = 80))
  likelihood <- two_item_likelihood(pattern_counts(dat), item_logit, sd_p)
  mu <- c(seq(-60, -5.5, by = 1), seq(-5, 6, by = 0.1), seq(6.5, 60, by = 1))
  mu_weight <- dt(mu / 2.5, df = 3) * c(diff(mu)[1], (diff(mu, 2)) / 2, 1)
  weight <- matrix(0, length(sd_p), length(sd_i))
  mu_posterior <- numeric(length(mu))
  for (s in seq_along(sd_i)) {
    density <- outer(item_logit, mu, function(b, m) dnorm(b, m, sd_i[s]))
    for (k in seq_along(sd_p)) {
      by_mu <- colSums(density * (likelihood[[k]] %*% density)) * mu_weight *
        log_sd_prior(sd_p[k]) * log_sd_prior(sd_i[s])
      weight[k, s] <- sum(by_mu)
      mu_posterior <- mu_posterior + by_mu
    }
  }

  probabilities <- c(0.1, 0.5, 0.9)
  draws <- g$variance_component_draws
  sampled_p <- sqrt(quantile(draws[, "p"], probabilities))
  sampled_i <- sqrt(quantile(draws[, "i"], probabilities))
  sampled_mu <- quantile(g$fixed_part_draws$logit[, 1], probabilities)
  # The weights of the smallest SD stand for the SDs below it, from zero.
  below <- 0.1 * dt(0, 3) * sum(weight[, 1]) / log_sd_prior(0.1)
  weight_i <- colSums(weight) * diff(log(sd_i))[1]
  expect_shares(posterior_share(sampled_p, sd_p, rowSums(weight)), probabilities)
  share_i <- (below + cumsum(weight_i) - weight_i / 2) / (below + sum(weight_i))
  expect_shares(approx(sd_i, share_i, sampled_i)$y, probabilities)
  expect_shares(posterior_share(sampled_mu, mu, mu_posterior), probabilities)

  # Two items have no posterior SD, and the logistic residual no interval.
  components <- g$variance_components
  expect_identical(is.na(components$standard_error), c(FALSE, TRUE, TRUE))
  expect_identical(is.na(components$upper), c(FALSE, FALSE, TRUE))
  expect_equal(as.data.frame(summary(g))$upper, components$upper)
  expect_true(all(is.na(confint(g, "pi"))))
  expect_equal(components$variance_estimate[3], pi^2 / 3)
  expect_output(print(g), "are not counted")

  # The D study, a comparison, and a selection by EAP use the same draws.
  comparison <- compare_d_studies_general(
    g, "p", universe_sizes = c(i = Inf), d_sizes = list(i = c(4, 12)), reference = 1
  )
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 12))
  coefficients <- d$coefficient_results
  eap_draws <- d$coefficient_draws[, "EAP"]
  expect_equal(unlist(coefficients[6, -1], use.names = FALSE),
               c(median(eap_draws), sd(eap_draws), quantile(eap_draws, c(0.025, 0.975),
                                                            names = FALSE)))
  expect_equal(comparison$scenarios$EAP[2], coefficients$estimate[6])
  expect_equal(comparison$scenarios$upper_EAP[2], coefficients$upper[6])
  expect_output(print(comparison), "G, Phi, and EAP are posterior medians")
  selection <- find_d_designs(comparison, "EAP", target = 0.6, probability = 0.5)
  expect_equal(selection$meets_target[2], mean(eap_draws >= 0.6) >= 0.5)
})

test_that("A fixed item that every person answers correctly has a proper posterior", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(9)
  dat <- expand.grid(p = 1:40, i = c("b", "a_1"))
  dat$score <- rbinom(80, 1, plogis(rnorm(40, 0, 1.5)[dat$p]))
  dat$score[dat$i == "a_1"] <- 1
  g <- g_study_general(
    dat, "p x i", family = "binomial", method = "bayes", fixed = "i",
    bayes_options = list(iter = 6000, seed = 1)
  )

  # The logits of the items, `a_1` first, have the mean c and the deviations
  # +-d / sqrt(2), with d ~ N(0, 2.5^2) and c the grand mean.
  item_logit <- seq(-8, 22, by = 0.15)
  sd_p <- exp(seq(log(0.02), log(40), length.out = 60))
  levels_of_i <- levels(factor(dat$i))
  counts <- pattern_counts(transform(dat, i = factor(i, levels = levels_of_i)))
  likelihood <- two_item_likelihood(counts, item_logit, sd_p)
  difference <- outer(item_logit, item_logit, `-`)
  prior <- dnorm(difference / sqrt(2), 0, 2.5) *
    dt(outer(item_logit, item_logit, `+`) / 2 / 2.5, df = 3)
  by_sd <- Map(function(x, s) x * prior * log_sd_prior(s), likelihood, sd_p)
  weight_p <- vapply(by_sd, sum, numeric(1))
  by_items <- Reduce(`+`, by_sd)

  probabilities <- c(0.1, 0.5, 0.9)
  sampled_p <- sqrt(quantile(g$variance_component_draws[, "p"], probabilities))
  expect_shares(posterior_share(sampled_p, sd_p, weight_p), probabilities)
  by_difference <- tapply(by_items, round(difference / 0.15), sum)
  half_difference <- as.numeric(names(by_difference)) * 0.15 / 2
  item <- g$measures[g$measures$effect == "i" & g$measures$level == levels_of_i[1], ]
  expect_shares(
    posterior_share(c(item$lower, item$measure, item$upper), half_difference, by_difference),
    c(0.025, 0.5, 0.975)
  )
  expect_setequal(g$measures$level[g$measures$effect == "i"], c("b", "a_1"))
  # The measures of two items are the two deviations from their mean.
  measures <- g$measures$measure[g$measures$effect == "i"]
  expect_equal(sum(measures), 0)

  d <- d_study_general(g, "p", universe_sizes = NULL)
  expect_equal(d$coefficient_results$estimate[2:3], rep(pi^2 / 6, 2))
})
