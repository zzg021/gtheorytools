# REML estimates and their observed-information covariance against a REML fit
# from n x n matrices.

# REML by Fisher scoring on the variance scale, and the inverse observed
# information at the estimates. With V_k = Z_k Z_k', V = sum_k sigma^2_k V_k,
# and P = V^-1 - V^-1 X (X' V^-1 X)^-1 X' V^-1 for the grand mean X = 1, the
# REML score is (y'P V_k P y - tr(P V_k)) / 2, the expected information
# tr(P V_k P V_l) / 2, and the observed information
# y'P V_k P V_l P y - tr(P V_k P V_l) / 2. The fit starts with every
# component at the variance of the scores over the number of components.
# `effects` lists the data columns of each effect, as in dense_anova().
dense_reml <- function(dat, effects) {
  dat <- dat[!is.na(dat$score), ]
  n <- nrow(dat)
  q <- length(effects)
  indicator <- function(columns) {
    cells <- interaction(dat[columns], drop = TRUE)
    return(outer(as.integer(cells), seq_len(nlevels(cells)), `==`) * 1)
  }
  v_matrices <- lapply(effects, function(columns) tcrossprod(indicator(columns)))
  x <- matrix(1, n, 1)
  projection <- function(theta) {
    v_inverse <- solve(Reduce(`+`, Map(`*`, theta, v_matrices)))
    v_inverse_x <- v_inverse %*% x
    return(v_inverse - v_inverse_x %*% solve(t(x) %*% v_inverse_x, t(v_inverse_x)))
  }

  theta <- rep(var(dat$score) / q, q)
  for (iteration in 1:100) {
    p_matrix <- projection(theta)
    py <- p_matrix %*% dat$score
    pv <- lapply(v_matrices, function(v) p_matrix %*% v)
    score <- numeric(q)
    expected_information <- matrix(0, q, q)
    for (k in 1:q) {
      score[k] <- (sum(py * (v_matrices[[k]] %*% py)) - sum(diag(pv[[k]]))) / 2
      for (l in 1:q) {
        expected_information[k, l] <- sum(pv[[k]] * t(pv[[l]])) / 2
      }
    }
    step <- solve(expected_information, score)
    theta <- theta + step
    if (max(abs(step)) < 1e-12 * max(theta)) {
      break
    }
  }

  p_matrix <- projection(theta)
  py <- p_matrix %*% dat$score
  pv <- lapply(v_matrices, function(v) p_matrix %*% v)
  observed_information <- matrix(0, q, q)
  for (k in 1:q) {
    for (l in 1:q) {
      observed_information[k, l] <- as.numeric(t(py) %*% v_matrices[[k]] %*% pv[[l]] %*% py) -
        sum(pv[[k]] * t(pv[[l]])) / 2
    }
  }
  return(list(estimates = theta, vcov = solve(observed_information)))
}

# lmer's estimates agree to its convergence tolerance. The covariance comes
# from a numerical Hessian on the SD scale; at the REML estimates its delta-
# method map equals the inverse observed information on the variance scale.
# The inverse expected information gives standard errors up to 9 percent
# smaller in these data.
expect_dense_reml <- function(g, dat, effects) {
  expect_identical(names(g$variance_component), names(effects))
  dense <- dense_reml(dat, effects)
  expect_equal(unname(g$variance_component), dense$estimates, tolerance = 1e-5)
  expect_equal(unname(g$variance_component_vcov), dense$vcov, tolerance = 1e-4)
}

test_that("REML agrees with the dense calculation for urGENOVA's p x (i:h) with empty cells", {
  dat <- urgenova_p_x_i_in_h()
  g <- g_study_general(dat, design = "p x (i:h)")
  expect_dense_reml(g, dat, effects_p_x_i_in_h)
})

test_that("REML by lmer gives the same estimates and SEs in every unit of the scores", {
  # The lmer estimates agree to its convergence tolerance.
  dat <- urgenova_p_x_i_in_h()
  g <- g_study_general(dat, design = "p x (i:h)")
  for (unit in c(0.001, 1000)) {
    dat_unit <- dat
    dat_unit$score <- unit * dat$score
    g_unit <- g_study_general(dat_unit, design = "p x (i:h)")
    expect_equal(g_unit$variance_component, unit^2 * g$variance_component, tolerance = 1e-4)
    expect_equal(
      g_unit$variance_component_vcov, unit^4 * g$variance_component_vcov, tolerance = 1e-4
    )
  }
})

test_that("REML by glmmTMB agrees with the dense calculation and with lmer for unbalanced p x a x b x c, with and without estimates at zero", {
  skip_if_not_installed("glmmTMB", "1.1.15")
  # p x a x b x c has 15 components; REML is by glmmTMB from 11.
  sample_sizes <- c(p = 12, a = 3, b = 3, c = 2)
  terms <- c("p", "a", "b", "c", "p:a", "p:b", "p:c", "a:b", "a:c", "b:c",
             "p:a:b", "p:a:c", "p:b:c", "a:b:c")
  effects <- c(strsplit(terms, ":", fixed = TRUE), list(c("p", "a", "b", "c")))
  names(effects) <- c(gsub(":", "", terms, fixed = TRUE), "pabc")
  without_scores <- function(dat, seed) {
    set.seed(seed)
    return(dat[-sample(nrow(dat), 8), ])
  }

  # Every estimate is above zero.
  dat <- without_scores(simulate_balanced_data(sample_sizes, terms, 23), 23)
  g <- g_study_general(dat, design = "p x a x b x c")
  expect_s3_class(g$fit, "glmmTMB")
  expect_identical(names(g$variance_component), names(effects))
  dense <- dense_reml(dat, effects)
  expect_equal(unname(g$variance_component), dense$estimates, tolerance = 1e-8)
  expect_equal(unname(g$variance_component_vcov), dense$vcov, tolerance = 1e-5)
  expect_lt(g$fit$fit$largest_gradient, 1e-8)

  # Scores in a unit 1000 times smaller have the same estimates in that unit.
  dat_unit <- dat
  dat_unit$score <- 1000 * dat$score
  g_unit <- g_study_general(dat_unit, design = "p x a x b x c")
  expect_equal(g_unit$variance_component, 1000^2 * g$variance_component, tolerance = 1e-10)
  expect_equal(
    g_unit$variance_component_vcov, 1000^4 * g$variance_component_vcov, tolerance = 1e-8
  )

  # Without glmmTMB the design is fitted by lmer, with a message.
  with_mocked_bindings(
    expect_message(g_lmer <- g_study_general(dat, design = "p x a x b x c"), "glmmTMB"),
    .has_glmmtmb = function() FALSE
  )
  expect_s4_class(g_lmer$fit, "lmerMod")
  expect_equal(g_lmer$variance_component, g$variance_component, tolerance = 1e-5)

  # Scores without effects of pc, ac, and abc. Four estimates are zero, and
  # the others are the REML estimates of the model without those four. A
  # search in the log SDs stops before the minimum in these data, with the
  # variance of ac near zero.
  dat <- without_scores(
    simulate_balanced_data(sample_sizes, setdiff(terms, c("p:c", "a:c", "a:b:c")), 2), 2
  )
  suppressWarnings(g <- g_study_general(dat, design = "p x a x b x c"))
  zero <- is.na(g$variance_component_se)
  expect_identical(names(zero)[zero], c("p", "b", "pc", "abc"))
  expect_identical(unname(g$variance_component[zero]), rep(0, 4))
  dense <- dense_reml(dat, effects[!zero])
  expect_equal(unname(g$variance_component[!zero]), dense$estimates, tolerance = 1e-8)
  expect_equal(unname(g$variance_component_vcov[!zero, !zero]), dense$vcov, tolerance = 1e-5)
  expect_lt(g$fit$fit$largest_gradient, 1e-8)
})

test_that("REML is by glmmTMB from 11 components, and from 7 components with 10,000 scores", {
  skip_if_not_installed("glmmTMB", "1.1.15")
  # p x (r:t) x o has 11 components.
  g <- g_study_general(simulated_p_x_r_in_t_x_o(), design = "p x (r:t) x o")
  expect_s3_class(g$fit, "glmmTMB")

  # p x i x o has 7: with 10,000 scores, and with one of them missing.
  dat <- simulate_balanced_data(
    c(p = 250, i = 10, o = 4), c("p", "i", "o", "p:i", "p:o", "i:o"), 4
  )
  expect_s3_class(g_study_general(dat, design = "p x i x o")$fit, "glmmTMB")
  expect_s4_class(g_study_general(dat[-1, ], design = "p x i x o")$fit, "lmerMod")
})

test_that("REML estimates and SEs, and the ANOVA estimates, equal lm()'s balanced ANOVA for designs with up to four facets besides p", {
  # Every ANOVA estimate of these data is above zero, so REML equals ANOVA.
  # The terms are written for each design, so the check also covers its
  # list of effects. The ANOVA estimates agree to rounding error.
  cases <- list(
    list(design = "i:p", data = simulate_balanced_data(c(p = 40, i = 5), "p", 102),
         terms = "p", sample_sizes = c(p = 40, i = 5)),
    list(design = "(i:p) x o",
         data = simulate_balanced_data(c(p = 30, i = 3, o = 3), c("p", "o", "p:i", "p:o"), 1),
         terms = c("p", "o", "p:i", "p:o"), sample_sizes = c(p = 30, i = 3, o = 3)),
    list(design = "p x (r:t) x o", data = simulated_p_x_r_in_t_x_o(),
         terms = c("p", "t", "o", "t:r", "p:t", "p:o", "t:o", "p:t:r", "t:r:o", "p:t:o"),
         sample_sizes = c(p = 20, t = 3, r = 2, o = 2)),
    list(design = "p x (i:(r x h))",
         data = simulate_balanced_data(
           c(p = 20, r = 2, h = 3, i = 2),
           c("p", "r", "h", "r:h", "r:h:i", "p:r", "p:h", "p:r:h"), 25
         ),
         terms = c("p", "r", "h", "r:h", "r:h:i", "p:r", "p:h", "p:r:h"),
         sample_sizes = c(p = 20, r = 2, h = 3, i = 2)),
    list(design = "p x (a:b) x (c:d:b)", data = simulated_p_x_a_in_b_x_c_in_d_in_b(),
         terms = c("p", "b", "b:a", "b:d", "b:d:c", "p:b", "p:b:a", "p:b:d", "b:a:d",
                   "p:b:d:c", "b:a:d:c", "p:b:a:d"),
         sample_sizes = c(p = 8, b = 3, a = 2, d = 2, c = 2))
  )
  for (case in cases) {
    reference <- anova_reference(case$data, case$terms, case$sample_sizes)
    g <- g_study_general(case$data, design = case$design)
    vc <- by_key(g$variance_component)
    se <- by_key(g$variance_component_se)
    expect_setequal(names(vc), names(reference$vc))
    expect_equal(vc, reference$vc[names(vc)], tolerance = 1e-3)
    expect_equal(se, reference$se[names(se)], tolerance = 1e-3)

    g_anova <- g_study_general(case$data, design = case$design, method = "anova")
    vc_anova <- by_key(g_anova$variance_component)
    expect_equal(vc_anova, reference$vc[names(vc_anova)], tolerance = 1e-10)
  }
})

test_that("A component at the zero boundary has an NA SE, and so do the D-study quantities that use it", {
  # Only p and the residual have variance above zero; r, pi, and pr are at the
  # boundary, so every error variance uses one of them.
  set.seed(1)
  dat <- expand.grid(p = 1:20, i = 1:4, r = 1:3)
  dat$score <- rnorm(20)[dat$p] + rnorm(nrow(dat), mean = 0, sd = 0.2)
  warnings <- capture_warnings(g <- g_study_general(dat, design = "p x i x r"))

  boundary_warning <- grep("zero boundary: ", warnings, value = TRUE)
  expect_length(boundary_warning, 1)
  boundary_labels <- strsplit(sub(".*zero boundary: (.*)\\. Delta.*", "\\1", boundary_warning), ", ")[[1]]
  table <- g$variance_components
  expect_true(all(boundary_labels %in% table$effect_label))
  expect_identical(
    is.na(g$variance_component_se[table$effect]),
    setNames(table$effect_label %in% boundary_labels, table$effect)
  )

  d <- d_study_general(g, "p", universe_sizes = c(i = Inf, r = Inf), d_sizes = c(i = 4, r = 3))
  expect_identical(is.na(d$coefficient_results$standard_error), c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_equal(d$coefficient_results$standard_error[1], g$variance_component_se[["p"]])

  # With i fixed in the D study, tau contains sigma^2(pi) / n'.
  d_fixed <- d_study_general(g, "p", universe_sizes = c(i = 4, r = Inf), d_sizes = c(i = 4, r = 3))
  expect_true(is.na(d_fixed$coefficient_results$standard_error[1]))

  # In p x (r:i), r:i is the sum of r, at the boundary, and ir.
  d_nested <- d_study_general(
    g, "p", universe_sizes = c(i = Inf, r = Inf), d_sizes = c(i = 4, r = 3), d_design = "p x (r:i)"
  )
  single_obs <- d_nested$single_obs_results
  expect_identical(
    setNames(is.na(single_obs$standard_error), single_obs$source_effects),
    c("p" = FALSE, "i" = FALSE, "r + i x r" = TRUE, "p x i" = TRUE, "p x r + p x i x r" = TRUE)
  )

  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf, r = Inf), list(i = c(4, 8), r = 3)
  )
  expect_false(any(comparison$scenarios$se_available))
  expect_true(all(is.finite(comparison$scenarios$Phi)))
  expect_equal(nrow(find_d_designs(comparison, "Phi", 0)$designs), 2L)
})

test_that("With the item variance at zero, G has the SEs of the one-way model", {
  # MS(i) is below MS(pi), so REML puts i at zero and p and the residual have
  # the estimates of the one-way ANOVA with items within persons. At the
  # sizes of the G study G = 1 - MS(w) / MS(p).
  set.seed(4)
  n_p <- 40
  n_i <- 6
  dat <- expand.grid(p = 1:n_p, i = 1:n_i)
  dat$score <- rnorm(n_p)[dat$p] + rnorm(nrow(dat))
  dat$score <- dat$score - 0.9 * ave(dat$score, dat$i)
  expect_warning(g <- g_study_general(dat, design = "p x i"), "zero boundary: i[.]")
  expect_identical(is.na(g$variance_component_se), c(p = FALSE, i = TRUE, pi = FALSE))

  table <- anova(lm(score ~ factor(p), data = dat))
  ms <- table[["Mean Sq"]]
  df <- table[["Df"]]
  ms_vcov <- diag(2 * ms^2 / df)
  quantities <- function(ms) {
    p <- (ms[1] - ms[2]) / n_i
    g_of <- function(n) p / (p + ms[2] / n)
    return(c(p, ms[2] / n_i, g_of(n_i), g_of(12), g_of(12) - g_of(n_i)))
  }
  expected <- quantities(ms)
  expected_se <- delta_method_se(quantities, ms, ms_vcov)
  expect_equal(expected_se[3], ms[2] / ms[1] * sqrt(2 / df[1] + 2 / df[2]), tolerance = 1e-6)

  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = n_i))
  results <- d$coefficient_results
  expect_equal(results$quantity, c("tau", "delta", "Delta", "G", "Phi"))
  expect_equal(results$estimate[c(1, 2, 4)], expected[1:3], tolerance = 1e-4)
  expect_equal(results$standard_error[c(1, 2, 4)], expected_se[1:3], tolerance = 1e-3)
  expect_true(all(is.na(results$standard_error[c(3, 5)])))

  comparison <- compare_d_studies_general(
    g, "p", c(i = Inf), list(i = c(n_i, 12)), reference = 1, cut_score = 0
  )$scenarios
  expect_equal(comparison$se_G, expected_se[3:4], tolerance = 1e-3)
  expect_equal(comparison$diff_G[2], expected[5], tolerance = 1e-4)
  expect_equal(comparison$se_diff_G[2], expected_se[5], tolerance = 1e-3)
  expect_true(all(is.na(comparison[2, c("se_Phi", "se_diff_Phi", "se_Phi_lambda")])))
})
