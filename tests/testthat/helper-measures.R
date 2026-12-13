# The measures of a G study as vectors named by effect and level.
named_measures <- function(g_study_result, column) {
  measures <- g_study_result$measures
  result <- measures[[column]]
  names(result) <- paste(measures$effect, measures$level)
  return(result)
}

# The deviations of estimates from their mean, with their standard errors.
centered <- function(estimates, estimates_vcov) {
  centering <- diag(length(estimates)) - 1 / length(estimates)
  return(list(
    estimate = as.vector(centering %*% estimates),
    se = sqrt(diag(centering %*% estimates_vcov %*% t(centering)))
  ))
}
