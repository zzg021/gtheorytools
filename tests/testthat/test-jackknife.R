# Jackknife standard errors against G and D studies computed again without each
# person. With n persons, the variance from the jackknife is (n - 1)^2 / n times
# the variance of the n results.

jackknife_variance <- function(values) {
  n <- length(values)
  return((n - 1)^2 / n * var(values))
}

# The normal-theory covariance matrix of the components from the mean squares
# of the effects without p, with the effects named by their facets.
facet_part <- function(g_anova, divisor) {
  table <- g_anova$anova_table
  without_p <- !grepl("p", table$effect)
  ms_weights <- solve(g_anova$ems_coefficients)
  ms_variance <- ifelse(without_p, 2 * table$mean_square^2 / (table$df + divisor), 0)
  return(ms_weights %*% diag(ms_variance) %*% t(ms_weights))
}

universe <- c(t = Inf, r = Inf, o = Inf)
sizes <- data.frame(t = c(3, 5), r = c(2, 1), o = c(2, 4))

test_that("Jackknife SEs are those of studies without each person", {
  dat <- simulated_p_x_r_in_t_x_o()
  design <- "p x (r:t) x o"
  persons <- unique(dat$p)
  g_anova <- g_study_general(dat, design, method = "anova")
  without_person <- lapply(persons, function(person) {
    return(g_study_general(dat[dat$p != person, ], design, method = "anova"))
  })
  # The estimates before those below zero are set to zero.
  components <- t(vapply(without_person, function(g) g$anova_table$estimate, numeric(11)))
  colnames(components) <- g_anova$anova_table$effect

  # The coefficients of the two D studies from the components of each study.
  coefficients <- function(components, sizes) {
    n <- unlist(sizes)
    relative <- c(pt = n[["t"]], po = n[["o"]], "pr:t" = n[["r"]] * n[["t"]],
                  pto = n[["t"]] * n[["o"]], "pro:t" = prod(n))
    absolute <- c(relative, t = n[["t"]], o = n[["o"]], "r:t" = n[["r"]] * n[["t"]],
                  to = n[["t"]] * n[["o"]], "ro:t" = prod(n))
    tau <- components[, "p"]
    delta <- drop(components[, names(relative)] %*% (1 / relative))
    Delta <- drop(components[, names(absolute)] %*% (1 / absolute))
    return(cbind(G = tau / (tau + delta), Phi = tau / (tau + Delta)))
  }
  values <- lapply(1:2, function(k) coefficients(components, sizes[k, ]))

  for (method in c("reml", "anova")) {
    g <- g_study_general(dat, design, method = method, jackknife = "p")
    effects <- names(g$variance_component)
    from_facets <- facet_part(g_anova, if (method == "anova") 2 else 0)
    expected <- 19^2 / 20 * cov(components) + from_facets
    expect_equal(g$variance_component_vcov, expected[effects, effects], tolerance = 1e-5)
    expect_equal(g$variance_component, g_anova$variance_component[effects], tolerance = 1e-4)

    comparison <- compare_d_studies_general(g, "p", universe, sizes, reference = 2)
    scenarios <- comparison$scenarios
    for (k in 1:2) {
      gradient <- comparison$gradients$Phi[k, ]
      phi_facets <- drop(gradient %*% from_facets[effects, effects] %*% gradient)
      expect_equal(scenarios$se_G[k]^2, jackknife_variance(values[[k]][, "G"]), tolerance = 1e-4)
      expect_equal(
        scenarios$se_Phi[k]^2, jackknife_variance(values[[k]][, "Phi"]) + phi_facets,
        tolerance = 1e-4
      )
    }
    gradient <- comparison$gradients$Phi[1, ] - comparison$gradients$Phi[2, ]
    phi_facets <- drop(gradient %*% from_facets[effects, effects] %*% gradient)
    difference <- values[[1]] - values[[2]]
    expect_equal(scenarios$se_diff_G[1]^2, jackknife_variance(difference[, "G"]), tolerance = 1e-4)
    expect_equal(
      scenarios$se_diff_Phi[1]^2, jackknife_variance(difference[, "Phi"]) + phi_facets,
      tolerance = 1e-4
    )
  }

  # Two comparisons of one G study give the same difference.
  combined <- combine_d_studies(
    first = compare_d_studies_general(g, "p", universe, sizes[1, ]),
    second = compare_d_studies_general(g, "p", universe, sizes[2, ]), reference = 2
  )
  expect_equal(combined$scenarios$se_diff_Phi, scenarios$se_diff_Phi)
})

test_that("Items nested within persons and a fixed facet", {
  # i:p: G from the mean squares of the person means, 8 items each.
  means <- tapply(brennan_i_in_p$score, brennan_i_in_p$p, mean)
  within <- tapply(brennan_i_in_p$score, brennan_i_in_p$p, var)
  n <- length(means)
  G <- vapply(seq_len(n), function(k) 1 - mean(within[-k]) / (8 * var(means[-k])), numeric(1))
  nested <- g_study(brennan_i_in_p, p = "p", f1 = "i", design = "nested", jackknife = TRUE)
  d_nested <- d_study(nested, c(F1 = Inf), c(F1 = 8))
  se <- d_nested$coefficient_results$standard_error
  expect_equal(se[d_nested$coefficient_results$quantity %in% c("G", "Phi")],
               rep(sqrt(jackknife_variance(G)), 2), tolerance = 1e-4)

  # With t fixed, the universe score of a person is the mean over its levels.
  fixed <- g_study_general(brennan_p_x_r_in_t, "p x (r:t)", fixed = "t", jackknife = "p")
  persons <- unique(brennan_p_x_r_in_t$p)
  universe_scores <- vapply(persons, function(person) {
    g <- g_study_general(
      brennan_p_x_r_in_t[brennan_p_x_r_in_t$p != person, ], "p x (r:t)", fixed = "t",
      method = "anova"
    )
    return(g$variance_components$variance_estimate[1])
  }, numeric(1))
  expect_equal(fixed$variance_components$standard_error[1]^2,
               jackknife_variance(universe_scores), tolerance = 1e-4)
})

test_that("A component at zero has a jackknife SE by ANOVA and NA by REML", {
  # Persons differ less than their residuals imply.
  dat <- expand.grid(p = 1:6, i = 1:4)
  dat$score <- c(1, 3, 2, 4, 3, 5, 3, 2, 5, 1, 4, 2, 4, 4, 1, 5, 2, 3, 5, 3, 4, 2, 3, 2)
  expect_warning(
    expect_warning(g <- g_study_general(dat, "p x i", jackknife = "p"), "zero boundary"),
    "method = \"anova\"", fixed = TRUE
  )
  expect_true(all(is.na(g$variance_component_se)))
  expect_true(all(is.na(
    d_study_general(g, "p", c(i = Inf), c(i = 4))$coefficient_results$standard_error
  )))
  g_anova <- g_study_general(dat, "p x i", method = "anova", jackknife = "p")
  expect_equal(g_anova$variance_component[["p"]], 0)
  estimates <- vapply(1:6, function(person) {
    g <- g_study_general(dat[dat$p != person, ], "p x i", method = "anova")
    return(g$anova_table$estimate[1])
  }, numeric(1))
  expect_equal(g_anova$variance_component_se[["p"]]^2, jackknife_variance(estimates))
})

test_that("The jackknife needs a nonnested random facet of balanced data", {
  dat <- brennan_p_x_r_in_t
  fit <- function(jackknife, ...) g_study_general(dat, "p x (r:t)", jackknife = jackknife, ...)
  expect_error(fit("q"), "one facet symbol of the design: p, r, t", fixed = TRUE)
  expect_error(fit("r"), "r is nested within t", fixed = TRUE)
  expect_error(fit("t", fixed = "t"), "t is fixed", fixed = TRUE)
  expect_error(fit("p", method = "bayes"), "method = \"reml\" or \"anova\"", fixed = TRUE)
  expect_error(
    g_study_general(dat[-1, ], "p x (r:t)", jackknife = "p"), "requires balanced data",
    fixed = TRUE
  )
  expect_error(
    g_study_general(dat[dat$p %in% unique(dat$p)[1:2], ], "p x (r:t)", jackknife = "p"),
    "3 or more levels", fixed = TRUE
  )
  expect_error(
    g_study_general(brennan_p_x_i_x_v, "p x i x v", variables = "v", jackknife = "p"),
    "omit jackknife", fixed = TRUE
  )
  expect_error(
    d_study_general(fit("p"), "p", c(r = Inf, t = Inf), c(r = 4, t = 3), cut_score = 4),
    "without jackknife", fixed = TRUE
  )
  expect_error(
    g_study(dat, p = "p", f1 = "t", f2 = "r", design = "partially_nested", jackknife = "p"),
    "TRUE or FALSE", fixed = TRUE
  )
})
