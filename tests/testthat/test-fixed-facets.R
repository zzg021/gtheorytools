# Facets fixed in the G study: REML with the fixed facets in the fixed part of
# the model, the components sigma^2(alpha | M) of Brennan's (2001) Eq. 3.34,
# and their D studies.

# Each reported component is Eq. 3.34 as weights on the random-model ANOVA
# estimates, and its SE is sqrt(w' V w) with V their covariance. `weights`
# names the reported components by facet key.
expect_mixed_components <- function(g, reference, weights) {
  estimate <- g$variance_components$variance_estimate
  se <- g$variance_components$standard_error
  names(estimate) <- vapply(g$variance_components$effect, effect_key, character(1))
  names(se) <- names(estimate)

  expected_estimate <- vapply(weights, function(w) sum(w * reference$vc[names(w)]), numeric(1))
  expected_se <- vapply(
    weights,
    function(w) sqrt(as.numeric(t(w) %*% reference$vcov[names(w), names(w)] %*% w)),
    numeric(1)
  )
  expect_equal(estimate[names(weights)], expected_estimate, tolerance = 1e-3)
  expect_equal(se[names(weights)], expected_se, tolerance = 1e-3)
}

# The reported components named by facet key.
reported_by_key <- function(g) {
  values <- g$variance_components$variance_estimate
  names(values) <- vapply(g$variance_components$effect, effect_key, character(1))
  return(values)
}

test_that("p x i x r x o with r and o fixed follows Eq. 3.34 and Eq. 5.1", {
  # Every ANOVA estimate of the fitted components is above zero, so REML
  # equals ANOVA.
  sizes <- c(p = 20, i = 4, r = 2, o = 2)
  terms <- c("p", "i", "r", "o", "p:i", "p:r", "p:o", "i:r", "i:o", "r:o",
             "p:i:r", "p:i:o", "p:r:o", "i:r:o")
  dat <- simulate_balanced_data(sizes, terms, 1)
  reference <- anova_reference(dat, terms, sizes)
  g <- g_study_general(dat, design = "p x i x r x o", fixed = c("r", "o"))

  vc <- by_key(g$variance_component)
  expect_equal(vc, reference$vc[names(vc)], tolerance = 1e-3)
  expect_mixed_components(g, reference, list(
    p = c(p = 1, pr = 1 / 2, op = 1 / 2, opr = 1 / 4),
    i = c(i = 1, ir = 1 / 2, io = 1 / 2, ior = 1 / 4),
    ip = c(ip = 1, ipr = 1 / 2, iop = 1 / 2, iopr = 1 / 4),
    pr = c(pr = 1, opr = 1 / 2), op = c(op = 1, opr = 1 / 2),
    ir = c(ir = 1, ior = 1 / 2), io = c(io = 1, ior = 1 / 2),
    ipr = c(ipr = 1, iopr = 1 / 2), iop = c(iop = 1, iopr = 1 / 2),
    opr = c(opr = 1), ior = c(ior = 1), iopr = c(iopr = 1)
  ))
  table <- g$variance_components
  expect_identical(table$effect[is.na(table$variance_estimate)], c("r", "o", "ro"))

  # With the fixed facets at n' = N' = n and items random, Eq. 5.1 gives
  # tau = sigma^2(p | M), delta = sigma^2(pi | M) / n'_i, and
  # Delta = delta + sigma^2(i | M) / n'_i.
  m <- reported_by_key(g)
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 8))
  tau <- m[["p"]]
  delta <- m[["ip"]] / 8
  Delta <- (m[["ip"]] + m[["i"]]) / 8
  expect_equal(
    d_coefficients(d),
    c(tau = tau, delta = delta, Delta = Delta, G = tau / (tau + delta), Phi = tau / (tau + Delta))
  )

  comparison <- compare_d_studies_general(g, "p", universe_sizes = c(i = Inf),
                                          d_sizes = list(i = c(4, 8)))
  expect_equal(comparison$scenarios$G[2], d_coefficients(d)[["G"]])
})

test_that("p x (i:h) x o with h and o fixed follows Eq. 3.34 and Eq. 5.1", {
  sizes <- c(p = 20, h = 2, i = 3, o = 2)
  terms <- c("p", "h", "o", "h:i", "p:h", "p:o", "h:o", "p:h:i", "h:i:o", "p:h:o")
  dat <- simulate_balanced_data(sizes, terms, 5)
  reference <- anova_reference(dat, terms, sizes)
  g <- g_study_general(dat, design = "p x (i:h) x o", fixed = c("h", "o"))

  vc <- by_key(g$variance_component)
  expect_equal(vc, reference$vc[names(vc)], tolerance = 1e-3)
  expect_mixed_components(g, reference, list(
    p = c(p = 1, hp = 1 / 2, op = 1 / 2, hop = 1 / 4),
    hi = c(hi = 1, hio = 1 / 2),
    hp = c(hp = 1, hop = 1 / 2), op = c(op = 1, hop = 1 / 2),
    hip = c(hip = 1, hiop = 1 / 2),
    hio = c(hio = 1), hop = c(hop = 1), hiop = c(hiop = 1)
  ))

  # pi:h and i:h are divided by n'_i n_h.
  m <- reported_by_key(g)
  d <- d_study_general(g, "p", universe_sizes = c(i = Inf), d_sizes = c(i = 5))
  tau <- m[["p"]]
  delta <- m[["hip"]] / 10
  Delta <- (m[["hip"]] + m[["hi"]]) / 10
  expect_equal(
    d_coefficients(d),
    c(tau = tau, delta = delta, Delta = Delta, G = tau / (tau + delta), Phi = tau / (tau + Delta))
  )

  # Recoded to p x (i:(h x o)) with a finite universe of items, the effects
  # whose facets are all fixed have no component.
  recoded <- d_study_general(g, "p", universe_sizes = c(i = 6), d_sizes = c(i = 3),
                             d_design = "p x (i:(h x o))")
  expect_equal(
    d_coefficients(recoded),
    closed_form_coefficients(recoded$d_variance_component, c(i = 6, h = 2, o = 2),
                             c(i = 3, h = 2, o = 2))
  )
})

test_that("A fixed facet keeps its ANOVA estimates when its random-model variance is below zero", {
  # With 3 items, the random-model ANOVA estimate of sigma^2(i) is below zero.
  # With i fixed, the other components keep their ANOVA values.
  set.seed(1)
  dat <- expand.grid(r = 1:4, i = 1:3, p = 1:30)
  dat$score <- rnorm(30, 0, sqrt(0.5))[dat$p] +
    rnorm(4, 0, sqrt(0.2))[dat$r] +
    rnorm(90, 0, sqrt(0.3))[(dat$p - 1) * 3 + dat$i] +
    rnorm(120, 0, sqrt(0.2))[(dat$p - 1) * 4 + dat$r] +
    rnorm(12, 0, sqrt(0.1))[(dat$i - 1) * 4 + dat$r] +
    rnorm(nrow(dat), 0, 1)
  reference <- anova_reference(dat, c("p", "i", "r", "p:i", "p:r", "i:r"), c(p = 30, i = 3, r = 4))
  expect_lt(reference$vc[["i"]], 0)

  g <- g_study_general(dat, design = "p x i x r", fixed = "i")
  vc <- by_key(g$variance_component)
  expect_equal(vc, reference$vc[names(vc)], tolerance = 1e-3)

  expect_error(
    d_study_general(g, "p", universe_sizes = c(r = Inf), d_sizes = c(r = 2), d_design = "p x (i:r)"),
    "i is fixed in the G study, so it is one shared set of conditions"
  )
})

test_that("A component at the zero boundary makes NA only the SEs of the components it enters", {
  # Only p and the residual have variance above zero; r, pi, and pr are at
  # the boundary. With i fixed, sigma^2(p | I), sigma^2(r | I), and
  # sigma^2(pr | I) contain boundary components, and sigma^2(ir | I) and
  # sigma^2(pir | I) do not.
  set.seed(1)
  dat <- expand.grid(p = 1:20, i = 1:4, r = 1:3)
  dat$score <- rnorm(20)[dat$p] + rnorm(nrow(dat), mean = 0, sd = 0.2)
  expect_warning(g <- g_study_general(dat, design = "p x i x r", fixed = "i"), "zero boundary")
  se <- g$variance_components$standard_error
  names(se) <- g$variance_components$effect
  expect_true(all(is.na(se[c("p", "r", "pr")])))
  expect_true(all(is.finite(se[c("ir", "pir")])))
})

test_that("Fixed facets follow their rules in the G and D studies", {
  g <- g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", fixed = "t", method = "anova")
  expect_error(
    d_study_general(g, "p", universe_sizes = c(t = 3, r = Inf), d_sizes = c(t = 2, r = 4)),
    "the D study uses its 3 observed conditions"
  )
  expect_error(
    d_study_general(g, "t", universe_sizes = c(p = Inf, r = Inf), d_sizes = c(p = 10, r = 4)),
    "t is fixed in the G study, so it cannot be the object of measurement"
  )

  dat <- brennan_p_x_r_in_t
  dat$score[1] <- NA
  expect_error(
    g_study_general(dat, design = "p x (r:t)", fixed = "t"),
    "requires complete, balanced data"
  )
  expect_error(
    g_study_general(brennan_p_x_r_in_t, design = "p x (r:t)", fixed = "r"),
    "Only a nonnested facet can be fixed"
  )
  expect_error(
    g_study_general(brennan_p_x_i, design = "p x i", fixed = c("p", "i")),
    "needs at least one random effect besides the residual"
  )
})
