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
