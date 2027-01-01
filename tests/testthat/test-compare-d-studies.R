# compare_d_studies_general() and find_d_designs(): each row is the D study
# with its sizes, and the selection applies the target to known coefficients.

quantities <- c("tau", "delta", "Delta", "G", "Phi")

# Each row agrees with the closed form applied to the D-study components and
# has the SEs of a separate d_study_general() call.
expect_comparison_rows <- function(comparison, g, object, universe_sizes,
                                   d_variance_component, d_design = NULL) {
  scenarios <- comparison$scenarios
  expected <- matrix(NA_real_, nrow(scenarios), length(quantities))
  separate_se <- expected
  for (row in seq_len(nrow(scenarios))) {
    d_sizes <- unlist(scenarios[row, names(universe_sizes)])
    expected[row, ] <- closed_form_coefficients(
      d_variance_component, universe_sizes, d_sizes, object
    )
    separate <- d_study_general(g, object, universe_sizes, d_sizes, d_design)
    separate_se[row, ] <- separate$coefficient_results$standard_error
  }
  expect_equal(unname(as.matrix(scenarios[, quantities])), expected)
  expect_equal(unname(as.matrix(scenarios[, paste0("se_", quantities)])), separate_se)
}

test_that("Candidate sizes expand in design order and each row is its D study", {
  g <- make_ex7_result()
  universe <- c(t = Inf, r = Inf)
  comparison <- compare_d_studies_general(g, "p", universe, list(r = c(1, 2, 4), t = c(2, 5, 10)))
  expect_equal(
    comparison$scenarios[, c("t", "r")],
    expand.grid(t = c(2, 5, 10), r = c(1, 2, 4), KEEP.OUT.ATTRS = FALSE)
  )
  expect_comparison_rows(comparison, g, "p", universe, g$variance_component)

  explicit_sizes <- data.frame(r = c(4, 1, 4), t = c(10, 2, 10))
  explicit <- compare_d_studies_general(g, "p", universe, explicit_sizes)
  expect_equal(explicit$scenarios[, c("t", "r")], explicit_sizes[, c("t", "r")])
})

test_that("Comparisons with three and four facets besides the object of measurement", {
  # p x (r:t) x o recoded to p x (r:t:o), with finite universes of tasks and
  # occasions.
  g_rto <- g_study_general(simulated_p_x_r_in_t_x_o(), design = "p x (r:t) x o", method = "anova")
  rto_universe <- c(r = Inf, t = 6, o = 4)
  recoded <- d_study_general(g_rto, "p", rto_universe, c(r = 2, t = 3, o = 2),
                             d_design = "p x (r:t:o)")
  expect_comparison_rows(
    compare_d_studies_general(g_rto, "p", rto_universe,
                              list(o = c(1, 2), r = c(1, 2), t = c(2, 3)),
                              d_design = "p x (r:t:o)"),
    g_rto, "p", rto_universe, recoded$d_variance_component, d_design = "p x (r:t:o)"
  )

  # The same G study with occasions as the object of measurement.
  o_universe <- c(p = Inf, r = Inf, t = Inf)
  expect_comparison_rows(
    compare_d_studies_general(g_rto, "o", o_universe, list(p = c(10, 50), r = 2, t = c(2, 3))),
    g_rto, "o", o_universe, g_rto$variance_component
  )

  # p x (a:b) x (c:d:b) with finite universes of the nesting facets b and d.
  g_abcd <- g_study_general(simulated_p_x_a_in_b_x_c_in_d_in_b(), design = "p x (a:b) x (c:d:b)",
                            method = "anova")
  abcd_universe <- c(a = Inf, b = 5, c = Inf, d = 4)
  expect_comparison_rows(
    compare_d_studies_general(g_abcd, "p", abcd_universe,
                              list(a = c(1, 3), b = c(2, 3), c = c(1, 2), d = c(1, 2))),
    g_abcd, "p", abcd_universe, g_abcd$variance_component
  )
})

test_that("Each candidate keeps its own errors and warnings", {
  sizes <- data.frame(t = c(2, 5, 5, 6, 2), r = c(2, 1, 2, 1, 3))
  warnings <- capture_warnings(
    comparison <- compare_d_studies_general(make_ex7_result(), "p", c(t = 5, r = 2), sizes,
                                            d_design = "p x (r:t)")
  )
  expect_length(warnings, 1)
  expect_match(warnings, "3 of 5 D-study scenarios failed", fixed = TRUE)
  scenarios <- comparison$scenarios
  expect_equal(scenarios$status, c("warning", "ok", "error", "error", "error"))
  expect_match(scenarios$warning[1], "crossed with it in the G study", fixed = TRUE)
  expect_match(scenarios$error[3], "Every facet", fixed = TRUE)
  expect_true(all(is.na(scenarios$G[3:5])))
  expect_equal(find_d_designs(comparison, "Phi", 0)$meets_target, c(TRUE, TRUE, NA, NA, NA))

  g_one <- make_g_study_result(c(p = 8, i = 4, pi = 10), "p x i")
  invalid <- suppressWarnings(compare_d_studies_general(
    g_one, "p", c(i = 10), list(i = c(0, 1.5, NA, Inf, -1, 11, 10, 5))
  ))
  expect_equal(invalid$scenarios$status, c(rep("error", 7), "ok"))

  g_ex7 <- make_ex7_result()
  universe <- c(t = Inf, r = Inf)
  expect_error(
    compare_d_studies_general(g_ex7, "p", universe, list(t = factor("2"), r = 1)),
    "must be a nonempty numeric vector"
  )
  expect_error(
    compare_d_studies_general(g_ex7, "p", universe, list(t = numeric(0), r = 1)),
    "must be a nonempty numeric vector"
  )
})

# For tau = a'theta and an error variance e'theta, the coefficient
# tau / (tau + e'theta) and its derivatives in theta.
coefficient_by_hand <- function(theta, a, e) {
  tau <- sum(a * theta)
  total <- tau + sum(e * theta)
  return(list(estimate = tau / total, gradient = a / total - tau * (a + e) / total^2))
}

# Rows t, r of p x t x r with N'_t = 20 and N'_r infinite, as random crossed
# facets or with raters nested within tasks, from the weights of the G-study
# components in tau, delta, and Delta.
ex7_coefficients_by_hand <- function(theta, t, r, nested) {
  pr_divisor <- if (nested) t * r else r
  a <- c(p = 1, t = 0, r = 0, pt = 1 / 20, pr = 0, tr = 0, ptr = 0)
  delta <- c(0, 0, 0, 1 / t - 1 / 20, 1 / pr_divisor, 0, 1 / (t * r))
  Delta <- delta + c(0, 1 / t - 1 / 20, 1 / pr_divisor, 0, 0, 1 / (t * r), 0)
  return(list(
    G = coefficient_by_hand(theta, a, delta), Phi = coefficient_by_hand(theta, a, Delta)
  ))
}

test_that("Differences from a reference have the SEs of hand derivatives", {
  g <- make_ex7_result()
  theta <- g$variance_component
  sizes <- data.frame(t = c(2, 5, 10, 4), r = c(5, 2, 1, 4))
  for (nested in c(FALSE, TRUE)) {
    comparison <- suppressWarnings(compare_d_studies_general(
      g, "p", c(t = 20, r = Inf), sizes,
      d_design = if (nested) "p x (r:t)" else "p x t x r", reference = 2
    ))
    by_hand <- Map(function(t, r) ex7_coefficients_by_hand(theta, t, r, nested), sizes$t, sizes$r)
    for (quantity in c("G", "Phi")) {
      for (row in 1:4) {
        candidate <- by_hand[[row]][[quantity]]
        reference <- by_hand[[2]][[quantity]]
        gradient <- candidate$gradient - reference$gradient
        expect_equal(
          comparison$scenarios[[paste0("diff_", quantity)]][row],
          candidate$estimate - reference$estimate
        )
        expect_equal(
          comparison$scenarios[[paste0("se_diff_", quantity)]][row],
          sqrt(drop(gradient %*% g$variance_component_vcov %*% gradient))
        )
      }
    }
  }
})

test_that("Differences need a reference that is one of the D studies", {
  g <- make_ex7_result()
  universe <- c(t = 5, r = Inf)
  sizes <- data.frame(t = c(2, 6, 4), r = c(5, 2, 4))
  difference_columns <- c("diff_G", "se_diff_G", "diff_Phi", "se_diff_Phi")

  # The second D study has n' > N' and fails.
  comparison <- suppressWarnings(compare_d_studies_general(g, "p", universe, sizes, reference = 1))
  expect_true(all(is.na(comparison$scenarios[2, difference_columns])))
  expect_false(anyNA(comparison$scenarios[c(1, 3), difference_columns]))
  comparison <- suppressWarnings(compare_d_studies_general(g, "p", universe, sizes, reference = 2))
  expect_true(all(is.na(comparison$scenarios[, difference_columns])))

  # Without the covariance matrix of the G-study components the differences
  # have NA standard errors.
  g_no_se <- g
  g_no_se$variance_component_vcov[] <- NA_real_
  comparison <- compare_d_studies_general(g_no_se, "p", universe, sizes[c(1, 3), ], reference = 1)
  expect_equal(comparison$scenarios$diff_G, comparison$scenarios$G - comparison$scenarios$G[1])
  expect_equal(is.na(comparison$scenarios$se_diff_G), c(FALSE, TRUE))

  for (reference in list(0, 4, 1.5, "1", c(1, 2), NA)) {
    expect_error(
      compare_d_studies_general(g, "p", universe, sizes, reference = reference),
      "a whole number from 1 to 3"
    )
  }
})

test_that("Comparisons keep the sizes of a facet fixed in the G study", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", fixed = "t", method = "anova")
  comparison <- compare_d_studies_general(g, "p", c(r = Inf), list(r = c(2, 4)))
  expect_true(all(comparison$scenarios$t == 3))
  expect_equal(comparison$universe_sizes[["t"]], 3)

  changed <- suppressWarnings(compare_d_studies_general(
    g, "p", c(r = Inf), data.frame(r = c(4, 4), t = c(2, 3))
  ))
  expect_equal(changed$scenarios$status, c("error", "ok"))
  expect_error(
    compare_d_studies_general(g, "p", c(t = 4, r = Inf), list(r = 2:4)),
    "the D study uses its 3 observed conditions"
  )
})

test_that("find_d_designs() keeps the rows that meet the target", {
  comparison <- compare_d_studies_general(
    make_ex7_result(), "p", c(t = Inf, r = Inf), list(r = c(1, 2, 4), t = c(2, 5, 10))
  )
  expect_equal(find_d_designs(comparison, "Phi", 0.80)$designs$scenario, c(3L, 6L, 8L, 9L))
  expect_equal(find_d_designs(comparison, "G", 0.80)$designs$scenario, c(3L, 5L, 6L, 8L, 9L))

  # G = 0.3 / (0.3 + 0.1) = 0.75 at n' = 1 is computed 1.1e-16 below 0.75.
  g <- make_g_study_result(c(p = 0.3, i = 0.1, pi = 0.1), "p x i")
  rounding <- compare_d_studies_general(g, "p", c(i = Inf), list(i = c(1, 2)))
  expect_lt(rounding$scenarios$G[1], 0.75)
  expect_equal(find_d_designs(rounding, "G", target = 0.75)$designs$i, c(1, 2))

  # A coefficient such as tau, a target on the percent scale, a recycled
  # target, and a target compared as a string would change the selection.
  expect_error(find_d_designs(comparison, "tau", 0.8), "must be one of \"G\", \"Phi\", \"delta\", \"Delta\"")
  for (target in list(80, c(0.8, 0.9), "0.8")) {
    expect_error(find_d_designs(comparison, "G", target), "between 0 and 1")
  }
})
