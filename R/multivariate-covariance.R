# Covariance matrix of the estimates of a G study with variables for
# unbalanced data.
#
# The estimate r of the estimates of variables (a, b) is a bilinear form
# y_a' M_r y_b in the scores of a and b, with a = b for a variance component,
# and M_r = sum_t w[r, t] L_at Lambda_t^{-1} L_bt' over the T terms t:
#   - a variance component of a: L_at marks the t cell of each score of a,
#     and Lambda_t holds the numbers of scores in the t cells;
#   - a covariance component of a and b: L_at has 1 / n_a(u) for each score
#     of a in a cell u of the linked facets where both variables have
#     scores, in the column of the t cell of u, and Lambda_t holds the
#     numbers of such cells u in the t cells.
# The scores have Cov(y_b, y_d) = sum_beta sigma_bd(beta) Z_b,beta Z_d,beta',
# where Z_b,beta marks the beta cell of each score of b and the sum is over
# the effects of the variable for b = d and over the linked effects
# otherwise. Under normality, for estimate s of variables (c, d),
#   Cov(theta_r, theta_s) = tr(M_r Cov(y_b, y_d) M_s' Cov(y_c, y_a))
#                         + tr(M_r Cov(y_b, y_c) M_s Cov(y_d, y_a)),
# a linear combination of products of two components.

# Inner products <X_i, Y_j> of two lists of sparse matrices of equal
# dimensions.
.cross_gram <- function(x_matrices, y_matrices) {
  n_x <- length(x_matrices)
  gram <- .gram_matrix(c(x_matrices, y_matrices))
  result <- gram[seq_len(n_x), n_x + seq_along(y_matrices), drop = FALSE]
  return(result)
}

# For one side of a family of estimates, the matrix
# Lambda_t^{-1/2} L_t' Z_beta of each T term t and each effect beta. `rows`
# are the scores of the variable that enter with the given weights, and
# `t_cells` their cell in each T term.
.side_tables <- function(rows, weights, t_cells, t_sizes, effect_cells, n_effect_cells) {
  result <- list()
  for (t_term in names(t_cells)) {
    cells <- t_cells[[t_term]]
    scaled_weights <- weights / sqrt(t_sizes[[t_term]][cells])
    result[[t_term]] <- list()
    for (effect in names(effect_cells)) {
      result[[t_term]][[effect]] <- Matrix::sparseMatrix(
        i = cells,
        j = effect_cells[[effect]][rows],
        x = scaled_weights,
        dims = c(length(t_sizes[[t_term]]), n_effect_cells[[effect]])
      )
    }
  }
  return(result)
}

# For the estimates r of family f, of variables (a, b), and s of family g,
# of variables (c, d): the coefficient of sigma_bd(beta) sigma_ca(beta') in
# tr(M_r Cov(y_b, y_d) M_s' Cov(y_c, y_a)), an array over r, s, beta, and
# beta'. With `swap`, g is taken as its transpose, of variables (d, c),
# which gives the second trace. With A_t = Lambda_t^{-1/2} L_at' Z_a,beta'
# and B_t, C_u, D_u likewise for b and beta, c and beta', and d and beta,
# the trace for T terms t of f and u of g is
#   tr(B_t D_u' C_u A_t') = <B_t D_u', A_t C_u'> = <D_u' C_u, B_t' A_t>.
# The second form is used when both T terms have many cells, and the first
# otherwise, so that no product is larger than a table of cells.
.family_pair_coefficients <- function(f, g, swap, effects_bd, effects_ca) {
  a_tables <- f$left_tables
  b_tables <- f$right_tables
  c_tables <- if (swap) g$right_tables else g$left_tables
  d_tables <- if (swap) g$left_tables else g$right_tables
  result <- array(
    0, dim = c(nrow(f$t_weights), nrow(g$t_weights), length(effects_bd), length(effects_ca))
  )

  t_fine <- which(f$many_cells)
  u_fine <- which(g$many_cells)
  if (length(t_fine) > 0 && length(u_fine) > 0) {
    f_weights <- f$t_weights[, t_fine, drop = FALSE]
    g_weights <- g$t_weights[, u_fine, drop = FALSE]
    for (i in seq_along(effects_bd)) {
      for (j in seq_along(effects_ca)) {
        beta <- effects_bd[[i]]
        beta_prime <- effects_ca[[j]]
        f_products <- vector("list", length(t_fine))
        for (position in seq_along(t_fine)) {
          t_term <- t_fine[[position]]
          f_products[[position]] <- Matrix::crossprod(
            b_tables[[t_term]][[beta]], a_tables[[t_term]][[beta_prime]]
          )
        }
        g_products <- vector("list", length(u_fine))
        for (position in seq_along(u_fine)) {
          u_term <- u_fine[[position]]
          g_products[[position]] <- Matrix::crossprod(
            d_tables[[u_term]][[beta]], c_tables[[u_term]][[beta_prime]]
          )
        }
        traces <- .cross_gram(f_products, g_products)
        result[, , i, j] <- f_weights %*% traces %*% t(g_weights)
      }
    }
  }

  for (t_term in seq_along(f$many_cells)) {
    for (u_term in seq_along(g$many_cells)) {
      if (f$many_cells[[t_term]] && g$many_cells[[u_term]]) {
        next
      }
      bd_products <- vector("list", length(effects_bd))
      for (i in seq_along(effects_bd)) {
        beta <- effects_bd[[i]]
        bd_products[[i]] <- Matrix::tcrossprod(
          b_tables[[t_term]][[beta]], d_tables[[u_term]][[beta]]
        )
      }
      ac_products <- vector("list", length(effects_ca))
      for (j in seq_along(effects_ca)) {
        beta_prime <- effects_ca[[j]]
        ac_products[[j]] <- Matrix::tcrossprod(
          a_tables[[t_term]][[beta_prime]], c_tables[[u_term]][[beta_prime]]
        )
      }
      traces <- .cross_gram(bd_products, ac_products)
      t_u_weights <- outer(f$t_weights[, t_term], g$t_weights[, u_term])
      result <- result + outer(t_u_weights, traces)
    }
  }
  return(result)
}

# Unbiased estimate, under normality, of the covariance matrix of the
# estimates. The covariance of two estimates is a linear combination of
# products of two components, vec(Cov) = G vec(sigma sigma'), and
# E[theta_k theta_l] = sigma_k sigma_l + Cov(theta_k, theta_l), so the
# products are estimated without bias by solving (I + G) p = vec(theta
# theta'), and G p estimates the covariances. The covariance of estimates of
# variables (a, b) and (c, d) involves only products of components of
# (b, d) and (c, a) or of (b, c) and (d, a), so the system is solved
# separately for each set of four variables. Where it is singular, as for a
# linked effect with 1 degree of freedom, the solution of least norm is
# used, and an entry that the solutions do not share is NA.
#
# `variance_weights[[a]]` and `pair_weights[["a|b"]]` hold the coefficients
# of the T terms, the mean first, in the estimates of each family.
.multivariate_covariance_unbalanced <- function(observed, variable, linked_facets,
                                                within_effects, linked_effects, index,
                                                estimates, variance_weights, pair_weights) {
  keys <- rownames(index)
  n_estimates <- length(keys)
  n_variables <- length(variance_weights)
  variable_position <- as.integer(observed[[variable]])

  # The cell of each score in each effect. An effect with a facet nested
  # within v has separate cells for each variable.
  effect_cells <- list()
  for (effect in within_effects) {
    columns <- .parse_effect(effect)
    if (!(effect %in% linked_effects)) {
      columns <- c(columns, variable)
    }
    effect_cells[[effect]] <- .cell_index(observed[columns])
  }
  n_effect_cells <- vapply(effect_cells, max, numeric(1))
  linked_cells <- .cell_index(observed[linked_facets])
  n_linked_cells <- max(linked_cells)
  first_in_cell <- match(seq_len(n_linked_cells), linked_cells)

  families <- list()
  for (a in seq_len(n_variables)) {
    rows <- which(variable_position == a)
    t_cells <- list(mean = rep(1L, length(rows)))
    t_sizes <- list(mean = length(rows))
    for (effect in within_effects) {
      t_cells[[effect]] <- effect_cells[[effect]][rows]
      t_sizes[[effect]] <- tabulate(t_cells[[effect]], nbins = n_effect_cells[[effect]])
    }
    tables <- .side_tables(
      rows, rep(1, length(rows)), t_cells, t_sizes, effect_cells, n_effect_cells
    )
    families[[length(families) + 1]] <- list(
      left = a,
      right = a,
      estimates = match(.element_key(within_effects, a, a), keys),
      t_weights = variance_weights[[a]],
      left_tables = tables,
      right_tables = tables,
      many_cells = vapply(t_sizes, function(sizes) sum(sizes > 0)^2 >= length(rows), logical(1))
    )
  }
  for (b in seq_len(n_variables)) {
    for (a in seq_len(b - 1)) {
      rows_a <- which(variable_position == a)
      rows_b <- which(variable_position == b)
      counts_a <- tabulate(linked_cells[rows_a], nbins = n_linked_cells)
      counts_b <- tabulate(linked_cells[rows_b], nbins = n_linked_cells)
      in_both <- counts_a > 0 & counts_b > 0
      rows_a <- rows_a[in_both[linked_cells[rows_a]]]
      rows_b <- rows_b[in_both[linked_cells[rows_b]]]

      t_cells_a <- list(mean = rep(1L, length(rows_a)))
      t_cells_b <- list(mean = rep(1L, length(rows_b)))
      t_sizes <- list(mean = sum(in_both))
      for (effect in linked_effects) {
        t_cells_a[[effect]] <- effect_cells[[effect]][rows_a]
        t_cells_b[[effect]] <- effect_cells[[effect]][rows_b]
        t_sizes[[effect]] <- tabulate(
          effect_cells[[effect]][first_in_cell[in_both]], nbins = n_effect_cells[[effect]]
        )
      }
      families[[length(families) + 1]] <- list(
        left = a,
        right = b,
        estimates = match(.element_key(linked_effects, a, b), keys),
        t_weights = pair_weights[[paste(a, b, sep = "|")]],
        left_tables = .side_tables(
          rows_a, 1 / counts_a[linked_cells[rows_a]], t_cells_a, t_sizes,
          effect_cells, n_effect_cells
        ),
        right_tables = .side_tables(
          rows_b, 1 / counts_b[linked_cells[rows_b]], t_cells_b, t_sizes,
          effect_cells, n_effect_cells
        ),
        many_cells = vapply(
          t_sizes, function(sizes) sum(sizes > 0)^2 >= length(rows_a), logical(1)
        )
      )
    }
  }

  # G, with row (r, s) and column (k, l) at (s - 1) n + r and (l - 1) n + k.
  # Cov(theta_s, theta_r) has the same coefficients as Cov(theta_r, theta_s).
  g_rows <- list()
  g_columns <- list()
  g_values <- list()
  for (f_position in seq_along(families)) {
    for (g_position in f_position:length(families)) {
      f <- families[[f_position]]
      g <- families[[g_position]]
      for (swap in c(FALSE, TRUE)) {
        c_variable <- if (swap) g$right else g$left
        d_variable <- if (swap) g$left else g$right
        effects_bd <- if (f$right == d_variable) within_effects else linked_effects
        effects_ca <- if (f$left == c_variable) within_effects else linked_effects
        coefficients <- .family_pair_coefficients(f, g, swap, effects_bd, effects_ca)
        k <- match(
          .element_key(effects_bd, min(f$right, d_variable), max(f$right, d_variable)), keys
        )
        l <- match(
          .element_key(effects_ca, min(f$left, c_variable), max(f$left, c_variable)), keys
        )
        entries <- expand.grid(r = f$estimates, s = g$estimates, k = k, l = l)
        columns <- (entries$l - 1) * n_estimates + entries$k
        g_rows[[length(g_rows) + 1]] <- (entries$s - 1) * n_estimates + entries$r
        g_columns[[length(g_columns) + 1]] <- columns
        g_values[[length(g_values) + 1]] <- as.vector(coefficients)
        if (f_position != g_position) {
          g_rows[[length(g_rows) + 1]] <- (entries$r - 1) * n_estimates + entries$s
          g_columns[[length(g_columns) + 1]] <- columns
          g_values[[length(g_values) + 1]] <- as.vector(coefficients)
        }
      }
    }
  }
  g_matrix <- Matrix::sparseMatrix(
    i = unlist(g_rows), j = unlist(g_columns), x = unlist(g_values),
    dims = c(n_estimates^2, n_estimates^2)
  )

  # The products are symmetric, p[k, l] = p[l, k], so each system has one
  # unknown and one equation for each pair of estimates r <= s among the
  # pairs with the same four variables.
  pair_r <- rep(seq_len(n_estimates), times = n_estimates)
  pair_s <- rep(seq_len(n_estimates), each = n_estimates)
  first <- pmin(pair_r, pair_s)
  second <- pmax(pair_r, pair_s)
  unordered <- (second - 1) * n_estimates + first
  four_variables <- vapply(
    seq_len(n_estimates^2),
    function(position) {
      r <- pair_r[[position]]
      s <- pair_s[[position]]
      four <- sort(c(index$j[[r]], index$k[[r]], index$j[[s]], index$k[[s]]))
      return(paste(four, collapse = " "))
    },
    character(1)
  )

  estimate_products <- as.vector(estimates %o% estimates)
  vcov <- numeric(n_estimates^2)
  for (four in unique(four_variables)) {
    members <- which(four_variables == four)
    equations <- members[pair_r[members] <= pair_s[members]]
    unknown <- match(unordered[members], equations)
    g_block <- as.matrix(g_matrix[equations, members, drop = FALSE])
    g_block <- t(rowsum(t(g_block), unknown))
    decomposition <- svd(diag(length(equations)) + g_block)
    singular <- decomposition$d < 1e-9 * max(decomposition$d)
    inverse_d <- ifelse(singular, 0, 1 / decomposition$d)
    products <- decomposition$v %*%
      (inverse_d * crossprod(decomposition$u, estimate_products[equations]))
    covariances <- as.vector(g_block %*% products)
    if (any(singular)) {
      null_space <- decomposition$v[, singular, drop = FALSE]
      not_shared <- rowSums(abs(g_block %*% null_space)) > 1e-8 * max(abs(g_block))
      covariances[not_shared] <- NA_real_
    }
    vcov[members] <- covariances[unknown]
  }
  vcov <- matrix(vcov, n_estimates, n_estimates, dimnames = list(keys, keys))
  return(vcov)
}
