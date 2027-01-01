# The standard errors of `quantities(estimates)` by the delta method, with the
# derivatives from numDeriv.
delta_method_se <- function(quantities, estimates, estimate_vcov) {
  jacobian <- numDeriv::jacobian(quantities, estimates)
  return(sqrt(diag(jacobian %*% estimate_vcov %*% t(jacobian))))
}
