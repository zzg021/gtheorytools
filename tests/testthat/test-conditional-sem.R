# conditional_sem(): published values from Brennan (2001) and Huebner and Skar
# (2021), the formula of Brennan (1998) computed directly from the scores, and
# the property that the error variances average to those of the D study.

# The error variances of the D study of the ANOVA estimates as computed,
# without setting those below zero to zero, which is what the conditional
# error variances average to.
overall_as_computed <- function(g, ...) {
  g$variance_component[] <- g$anova_table$estimate
  coefficients <- d_study_general(g, "p", ...)$coefficient_results
  result <- coefficients$estimate[match(c("Delta", "delta"), coefficients$quantity)]
  names(result) <- c("Delta", "delta")
  return(result)
}

score_table <- function(dat, columns) {
  return(tapply(dat$score, dat[columns], sum))
}

test_that("Absolute SEMs in p x i are Brennan's Exercise 5.9 and Lord's SEMs", {
  scores <- rbind(
    c(3, 1, 3), c(1, 3, 4), c(5, 4, 6), c(4, 5, 5), c(5, 8, 9), c(6, 9, 9)
  )
  dat <- data.frame(p = rep(1:6, 3), r = rep(1:3, each = 6), score = as.vector(scores))
  d <- d_study_general(g_study_general(dat, "p x r"), "p", c(r = Inf))
  sems <- conditional_sem(d)$results
  expect_equal(sems$mean_score, rowMeans(scores))
  expect_equal(
    round(sems$sem_Delta, 4), c(.6667, .8819, .5774, .3333, 1.2019, 1)
  )
  expect_equal(round(mean(sems$Delta), 4), .6852)

  d_pi <- d_study_general(
    g_study_general(brennan_p_x_i, "p x i"), "p", c(i = Inf), c(i = 20)
  )
  lord <- conditional_sem(d_pi)
  mean_score <- lord$results$mean_score
  expect_equal(
    lord$results$sem_Delta, sqrt(mean_score * (1 - mean_score) * 12 / 11 / 20)
  )
  # Lord's error variance is a quadratic in the mean score.
  expect_equal(lord$results$sem_Delta_fit, lord$results$sem_Delta)
})

test_that("Absolute SEMs of unbalanced data reproduce Brennan (2001, Sec. 7.2)", {
  # Table 7.2, i:p: the mean is not the D study's error variance.
  g <- g_study_general(brennan_i_in_p_unbalanced, "i:p", method = "anova")
  sems <- conditional_sem(d_study_general(g, "p", c(i = Inf)))
  expect_equal(round(mean(sems$results$Delta), 4), .5293)
  expect_equal(round(sems$overall[["Delta"]], 4), .4618)

  # Table 7.5, p x (i:h).
  g <- g_study_general(brennan_p_x_i_in_h_unbalanced, "p x (i:h)", method = "anova")
  sems <- conditional_sem(d_study_general(g, "p", c(i = Inf, h = Inf)))
  expect_equal(sems$within_components[1, ], c(h = .93, "i:h" = 1.05))
  expect_equal(sems$results$Delta[1], .48)
  expect_equal(mean(sems$results$Delta), 1.6075)

  # Table 7.7, 0/1 scores with missing scores (Eq. 7.43).
  g <- g_study_general(brennan_p_x_i_missing, "p x i", method = "anova")
  results <- conditional_sem(d_study_general(g, "p", c(i = Inf)))$results
  expect_equal(
    results$Delta, results$mean_score * (1 - results$mean_score) / (results$n_scores - 1)
  )
})

test_that("The fitted SEMs reproduce Brennan's (2001) Table 10.1", {
  # The composite of two variables with weights .5 and the same items is the
  # mean of the two scores on each item. The linear coefficient is printed as
  # .0822, but the printed fitted values follow from .0802.
  dat <- aggregate(score ~ p + i, data = brennan_p_x_i_x_v, FUN = mean)
  sems <- conditional_sem(
    d_study_general(g_study_general(dat, "p x i"), "p", c(i = Inf))
  )
  by_mean <- sems$results[match(c(4, 2, 5, 1, 10, 3, 7, 8, 9, 6), sems$results$level), ]
  expect_equal(
    round(by_mean$sem_Delta, 4),
    c(.4472, .3516, .4362, .3575, .5578, .6760, .4472, .2500, .4167, .5069)
  )
  expect_equal(
    round(by_mean$sem_Delta_fit, 4),
    c(.4251, .4451, .4540, .4594, .4594, .4639, .4652, .4685, .4701, .4729)
  )
  expect_equal(
    round(sems$quadratic["Delta", ], 4),
    c(intercept = -.0187, linear = .0802, quadratic = -.0066)
  )
  # The fitted variances have the mean of the variances they are fitted to.
  expect_equal(mean(sems$results$sem_delta_fit^2), mean(sems$results$delta))
})

test_that("The D study of within-person components reproduces Huebner and Skar (2021)", {
  # Student 5, with 2 genres and 8 raters (Table 9).
  dat <- simulate_balanced_data(c(p = 5, g = 2, r = 8), c("p", "g", "r"), 1)
  d <- d_study_general(
    g_study_general(dat, "p x g x r", method = "anova"), "p", c(g = Inf, r = Inf)
  )
  multipliers <- .within_object_multipliers(d, list(g = "g", r = "r", gr = c("g", "r")))
  expect_equal(round(sqrt(sum(multipliers[5, ] * c(23.98, 8.21, 4.00))), 2), 3.64)
})

test_that("Within-person components are the ANOVA estimates of each person's scores", {
  d <- d_study_general(
    g_study_general(brennan_p_x_i_x_o, "p x i x o"), "p", c(i = Inf, o = Inf)
  )
  components <- conditional_sem(d)$within_components
  for (person in rownames(components)) {
    own <- brennan_p_x_i_x_o[brennan_p_x_i_x_o$p == person, ]
    reference <- anova_reference(own, c("i", "o"), c(i = 4, o = 2))$vc
    expect_equal(by_key(components[person, ]), reference[c("i", "o", "io")])
  }

  # Persons with different missing scores.
  dat <- simulate_balanced_data(c(p = 6, i = 5, o = 3), c("p", "i", "o", "p:i"), 2)
  dat <- dat[-c(1, 8, 20, 21, 47, 60, 61), ]
  g <- g_study_general(dat, "p x i x o", method = "anova")
  sems <- conditional_sem(d_study_general(g, "p", c(i = Inf, o = Inf)))
  for (person in 1:6) {
    own <- dat[dat$p == person, ]
    reference <- g_study_general(own, "i x o", method = "anova")$anova_table$estimate
    expect_equal(unname(sems$within_components[person, ]), reference)
    n_i <- table(own$i)
    n_o <- table(own$o)
    n <- nrow(own)
    expect_equal(
      sems$results$Delta[person],
      sum(reference * c(sum(n_i^2), sum(n_o^2), n)) / n^2
    )
  }
})

test_that("Conditional error variances average to those of the D study", {
  cases <- list(
    list(brennan_p_x_i, "p x i", c(i = Inf), c(i = 7)),
    list(brennan_p_x_i, "p x i", c(i = 20), c(i = 5)),
    list(brennan_p_x_i, "p x i", c(i = Inf), c(i = 12), "i:p"),
    list(brennan_i_in_p, "i:p", c(i = Inf), c(i = 8)),
    list(brennan_p_x_i_x_o, "p x i x o", c(i = Inf, o = Inf), c(i = 4, o = 2)),
    list(brennan_p_x_i_x_o, "p x i x o", c(i = 10, o = 7), c(i = 6, o = 2)),
    list(brennan_p_x_i_x_o, "p x i x o", c(i = Inf, o = 2), c(i = 4, o = 2)),
    list(brennan_p_x_i_x_o, "p x i x o", c(i = Inf, o = Inf), c(i = 8, o = 3), "p x (i:o)"),
    list(brennan_p_x_i_x_o, "p x i x o", c(i = Inf, o = Inf), c(i = 8, o = 3), "(i:p) x o"),
    list(brennan_p_x_i_x_o, "p x i x o", c(i = Inf, o = Inf), c(i = 8, o = 3), "i:o:p"),
    list(brennan_p_x_r_in_t, "p x (r:t)", c(r = Inf, t = Inf), c(r = 1, t = 12)),
    list(brennan_p_x_r_in_t, "p x (r:t)", c(r = Inf, t = 3), c(r = 4, t = 3)),
    list(brennan_p_x_i_in_h_unbalanced, "p x (i:h)", c(i = Inf, h = Inf), NULL),
    list(
      simulated_p_x_r_in_t_x_o(), "p x (r:t) x o", c(r = Inf, t = Inf, o = Inf),
      c(r = 2, t = 4, o = 3)
    ),
    # The estimates of o, po, and io are below zero.
    list(
      simulate_balanced_data(c(p = 6, i = 5, o = 3), c("p", "i", "p:i"), 1),
      "p x i x o", c(i = Inf, o = Inf), c(i = 5, o = 3)
    ),
    list(
      simulate_balanced_data(c(p = 6, i = 5, o = 3), c("p", "i", "p:i"), 1),
      "p x i x o", c(i = Inf, o = Inf), c(i = 5, o = 3), "(i:p) x o"
    )
  )
  for (case in cases) {
    d_design <- if (length(case) > 4) case[[5]] else NULL
    g <- g_study_general(case[[1]], case[[2]], method = "anova")
    sems <- conditional_sem(d_study_general(g, "p", case[[3]], case[[4]], d_design))
    overall <- overall_as_computed(g, case[[3]], case[[4]], d_design)
    expect_equal(mean(sems$results$Delta), overall[["Delta"]])
    expect_equal(mean(sems$results$delta), overall[["delta"]])
  }
})

test_that("Relative SEMs follow Brennan's (1998) Eq. 71", {
  # The form of Eq. 71 for p x i.
  scores <- score_table(brennan_p_x_i, c("p", "i"))
  n_p <- 10
  n_i <- 12
  g <- g_study_general(brennan_p_x_i, "p x i", method = "anova")
  sems <- conditional_sem(d_study_general(g, "p", c(i = Inf)))
  item_covariance <- apply(scores, 1, cov, y = colMeans(scores))
  eq_71 <- n_p / (n_p - 2) * (
    apply(scores, 1, var) / n_i + g$variance_component[["i"]] / n_i -
      2 * item_covariance / n_i
  )
  expect_equal(sems$relative_estimator, "covariance")
  expect_equal(sems$results$delta, unname(eq_71))

  # Eq. 71 for p x (r:t), with tasks t in the place of Brennan's h.
  g <- g_study_general(brennan_p_x_r_in_t, "p x (r:t)", method = "anova")
  sems <- conditional_sem(d_study_general(g, "p", c(r = Inf, t = Inf)))
  task_means <- tapply(brennan_p_x_r_in_t$score, brennan_p_x_r_in_t[c("p", "t")], mean)
  task_covariance <- apply(task_means, 1, cov, y = colMeans(task_means))
  common <- g$variance_component[["t"]] / 3 + g$variance_component[["r:t"]] / 12
  eq_71 <- n_p / (n_p - 2) * (sems$results$Delta + common - 2 * task_covariance / 3)
  expect_equal(sems$results$delta, unname(eq_71))

  # With occasions fixed, the design is p x i for the means over occasions.
  d <- d_study_general(
    g_study_general(brennan_p_x_i_x_o, "p x i x o"), "p", c(i = Inf, o = 2)
  )
  item_means <- aggregate(score ~ p + i, data = brennan_p_x_i_x_o, FUN = mean)
  d_means <- d_study_general(g_study_general(item_means, "p x i"), "p", c(i = Inf))
  expect_equal(
    conditional_sem(d)$results[c("Delta", "delta")],
    conditional_sem(d_means)$results[c("Delta", "delta")],
    tolerance = 1e-5
  )
})

test_that("Tasks fixed in the G study give the SEMs of tasks fixed in the D study", {
  g_fixed <- g_study_general(
    brennan_p_x_r_in_t, "p x (r:t)", fixed = "t", method = "anova"
  )
  g_random <- g_study_general(brennan_p_x_r_in_t, "p x (r:t)", method = "anova")
  sems_fixed <- conditional_sem(d_study_general(g_fixed, "p", c(r = Inf), c(r = 4)))
  sems_random <- conditional_sem(
    d_study_general(g_random, "p", c(r = Inf, t = 3), c(r = 4, t = 3))
  )
  expect_equal(sems_fixed$results, sems_random$results)
})

test_that("Relative error in other designs follows the D study", {
  g <- g_study_general(brennan_p_x_i_x_o, "p x i x o", method = "anova")
  universe <- c(i = Inf, o = Inf)
  sizes <- c(i = 4, o = 2)
  nested <- conditional_sem(d_study_general(g, "p", universe, sizes, "i:o:p"))
  expect_equal(nested$relative_estimator, "absolute")
  expect_equal(nested$results$delta, nested$results$Delta)

  # Eq. 5.43: the occasions are common to all persons.
  partly_nested <- conditional_sem(d_study_general(g, "p", universe, sizes, "(i:p) x o"))
  expect_equal(partly_nested$relative_estimator, "constant")
  expect_equal(
    partly_nested$results$delta,
    partly_nested$results$Delta - g$variance_component[["o"]] / 2
  )

  # Missing scores: persons have different items in the G-study pattern.
  g <- g_study_general(brennan_p_x_i_missing, "p x i", method = "anova")
  pattern <- conditional_sem(d_study_general(g, "p", c(i = Inf)))
  expect_equal(pattern$relative_estimator, "none")
  expect_true(all(is.na(pattern$results[c("delta", "sem_delta", "sem_delta_fit")])))
  balanced <- conditional_sem(d_study_general(g, "p", c(i = Inf), c(i = 6)))
  expect_equal(balanced$relative_estimator, "constant")
  expect_equal(
    balanced$results$delta, balanced$results$Delta - g$variance_component[["i"]] / 6
  )
})

test_that("d_study() and other objects of measurement give conditional SEMs", {
  g_keyword <- g_study(
    brennan_p_x_r_in_t, p = "p", f1 = "t", f2 = "r", design = "partially_nested"
  )
  sems_keyword <- conditional_sem(
    d_study(g_keyword, c(F1 = Inf, F2 = Inf), c(F1 = 5, F2 = 2))
  )
  g_general <- g_study_general(brennan_p_x_r_in_t, "p x (r:t)")
  sems_general <- conditional_sem(
    d_study_general(g_general, "p", c(t = Inf, r = Inf), c(t = 5, r = 2))
  )
  expect_equal(sems_keyword$results, sems_general$results)
  expect_equal(colnames(sems_keyword$within_components), c("F1", "F2:F1"))
  expect_equal(sems_keyword$d_sizes, c(F1 = 5, F2 = 2))

  scores <- score_table(brennan_p_x_i, c("p", "i"))
  g <- g_study_general(brennan_p_x_i, "p x i")
  item_sems <- conditional_sem(d_study_general(g, "i", c(p = Inf)))
  expect_equal(item_sems$results$Delta, unname(apply(scores, 2, var)) / 10)
})

test_that("Error variances below zero are kept, with NA SEMs", {
  g <- g_study_general(brennan_p_x_i_x_o, "p x i x o", method = "anova")
  sems <- conditional_sem(d_study_general(g, "p", c(i = Inf, o = Inf)))
  results <- sems$results
  expect_equal(which(results$Delta < 0), 5L)
  expect_equal(which(is.na(results$sem_Delta)), 5L)
  # Person 9 has an error variance of zero.
  expect_identical(results$Delta[9], 0)
  expect_false(is.na(results$sem_Delta_fit[5]))
  expect_output(print(sems), "Absolute error variance below zero, SEM NA: 1 of 10")
  expect_output(print(sems), "Relative error variance below zero, SEM NA: 2 of 10")
  expect_output(print(sems, n = 3), "The first 3 of 10 rows of $results.", fixed = TRUE)
})

test_that("A person with one condition of a facet has no conditional SEM", {
  dat <- brennan_p_x_i_missing
  dat$score[dat$p == 1 & dat$i != 1] <- NA
  g <- g_study_general(dat, "p x i", method = "anova")
  sems <- conditional_sem(d_study_general(g, "p", c(i = Inf), c(i = 6)))
  expect_equal(which(is.na(sems$results$Delta)), 1L)
  expect_output(print(sems), "Too few conditions of a facet for an estimate: 1 of 12")
})

test_that("conditional_sem() stops for other D studies", {
  g_v <- g_study_general(
    brennan_p_x_i_x_v, "p x i x v", method = "anova", variables = "v"
  )
  expect_error(conditional_sem(d_study_general(g_v, "p", c(i = Inf))), "univariate")
  g_logit <- g_study_general(
    brennan_p_x_i_missing, "p x i", family = "binomial", method = "ml"
  )
  d_logit <- d_study_general(g_logit, "p", c(i = Inf), c(i = 6))
  expect_error(conditional_sem(d_logit), "without family")
  g <- g_study_general(brennan_p_x_i, "p x i")
  expect_error(conditional_sem(g), "d_study")
  d <- d_study_general(g, "p", c(i = Inf))
  d$scores <- NULL
  expect_error(conditional_sem(d), "Run the G study and the D study again")
})

test_that("The plot shows the SEMs, their fitted curve, and the overall SEM", {
  draws <- function(plot_object) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_no_warning(ggplot2::ggplotGrob(plot_object))
  }
  g <- g_study_general(brennan_p_x_i_x_o, "p x i x o")
  sems <- conditional_sem(d_study_general(g, "p", c(i = Inf, o = Inf)))
  plot_object <- plot(sems)
  is_plotted <- !is.na(sems$results$sem_Delta)
  expect_equal(plot_object$data$sem, sems$results$sem_Delta[is_plotted])
  expect_equal(
    ggplot2::layer_data(plot_object, 1)$yintercept, sqrt(sems$overall[["Delta"]])
  )
  curve <- ggplot2::layer_data(plot_object, 2)
  quadratic <- sems$quadratic["Delta", ]
  expect_equal(
    curve$y^2, quadratic[[1]] + quadratic[[2]] * curve$x + quadratic[[3]] * curve$x^2
  )
  draws(plot_object)
  draws(plot(sems, quantity = "delta"))

  g_missing <- g_study_general(brennan_p_x_i_missing, "p x i", method = "anova")
  pattern <- conditional_sem(d_study_general(g_missing, "p", c(i = Inf)))
  expect_error(plot(pattern, quantity = "delta"), "no conditional SEM")
})
