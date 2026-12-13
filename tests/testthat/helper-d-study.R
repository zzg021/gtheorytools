# G studies with chosen components, and D-study coefficients from the closed
# form.

# A G-study result with the given components. The covariance has unequal
# variances and a common covariance, so a check of the propagated standard
# errors depends on which rows and columns are combined.
make_g_study_result <- function(variance_component, g_design, sample_sizes = NULL) {
  parents <- .parse_design(g_design, "design")$parents
  facet_columns <- names(parents)
  names(facet_columns) <- names(parents)
  n_components <- length(variance_component)
  variance_component_vcov <- diag(seq_len(n_components) / 100) + 0.002
  dimnames(variance_component_vcov) <- list(names(variance_component), names(variance_component))

  result <- list(
    variance_component = variance_component,
    variance_component_vcov = variance_component_vcov,
    g_design = g_design,
    parents = parents,
    facet_columns = facet_columns,
    sample_sizes = sample_sizes,
    variance_components = data.frame(
      effect = names(variance_component),
      effect_label = names(variance_component),
      variance_estimate = unname(variance_component),
      standard_error = sqrt(diag(variance_component_vcov)),
      row.names = NULL
    )
  )
  class(result) <- "g_study_general"
  return(result)
}

# The random p x t x r G study of 600 persons, 5 tasks, and 2 raters from
# which GENOVA computed the D studies of the ex7 runs.
make_ex7_result <- function() {
  return(make_g_study_result(
    c(p = 180, t = 20, r = 5, pt = 100, pr = 10, tr = 50, ptr = 90),
    "p x t x r", sample_sizes = c(p = 600, t = 5, r = 2)
  ))
}

# tau, delta, Delta, G, and Phi named by quantity.
d_coefficients <- function(d_result) {
  coefficients <- d_result$coefficient_results$estimate
  names(coefficients) <- d_result$coefficient_results$quantity
  return(coefficients)
}

# The coefficients from the D-study components: with h and H the products of
# n' and N' over the facets of beta other than the object of measurement,
# tau = sum over beta containing the object of sigma^2(beta) / H,
# delta = sum over the other beta containing the object of
# sigma^2(beta) (1/h - 1/H), and Delta = the same sum over every beta other
# than the object.
closed_form_coefficients <- function(d_variance_component, universe_sizes, d_sizes,
                                     object = "p") {
  coefficients <- c(tau = 0, delta = 0, Delta = 0)
  for (effect in names(d_variance_component)) {
    facets <- strsplit(gsub(":", "", effect, fixed = TRUE), "")[[1]]
    others <- setdiff(facets, object)
    h <- prod(d_sizes[others])
    H <- prod(universe_sizes[others])
    sigma2 <- d_variance_component[[effect]]
    if (object %in% facets) {
      coefficients[["tau"]] <- coefficients[["tau"]] + sigma2 / H
    }
    if (length(others) > 0) {
      if (object %in% facets) {
        coefficients[["delta"]] <- coefficients[["delta"]] + sigma2 * (1 / h - 1 / H)
      }
      coefficients[["Delta"]] <- coefficients[["Delta"]] + sigma2 * (1 / h - 1 / H)
    }
  }
  tau <- coefficients[["tau"]]
  return(c(
    coefficients,
    G = tau / (tau + coefficients[["delta"]]),
    Phi = tau / (tau + coefficients[["Delta"]])
  ))
}
