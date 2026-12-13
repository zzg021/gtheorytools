# Points and weights of Gauss-Hermite quadrature for the standard normal
# (Golub and Welsch).
gauss_hermite <- function(n_points) {
  jacobi <- matrix(0, n_points, n_points)
  off_diagonal <- sqrt(seq_len(n_points - 1))
  jacobi[cbind(seq_len(n_points - 1), seq_len(n_points - 1) + 1)] <- off_diagonal
  jacobi[cbind(seq_len(n_points - 1) + 1, seq_len(n_points - 1))] <- off_diagonal
  decomposition <- eigen(jacobi, symmetric = TRUE)
  return(list(points = decomposition$values, weights = decomposition$vectors[1, ]^2))
}

# The delta-method SE of `reliability` at `parameters`, with the gradient by
# central differences.
reliability_se <- function(reliability, parameters, parameters_vcov) {
  gradient <- numeric(length(parameters))
  for (k in seq_along(parameters)) {
    shift <- replace(numeric(length(parameters)), k, 1e-3)
    gradient[k] <- (reliability(parameters + shift) - reliability(parameters - shift)) / 2e-3
  }
  return(sqrt(drop(gradient %*% parameters_vcov %*% gradient)))
}
