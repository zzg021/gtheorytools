# Balanced random-effects ANOVA computed with lm(), and balanced data
# simulated with one normal effect for every term.

# The facets of an effect from its name, sorted and pasted: pr:t and p:r:t
# both give "prt". ANOVA terms and package effects are matched by these keys.
effect_key <- function(effect_name) {
  facets <- strsplit(gsub(":", "", effect_name, fixed = TRUE), "")[[1]]
  return(paste(sort(facets), collapse = ""))
}

# Package components renamed by their facet keys.
by_key <- function(values) {
  names(values) <- vapply(names(values), effect_key, character(1))
  return(values)
}

# For balanced data, E(MS) = K sigma2 and each SS_k / E(MS_k) is an
# independent chi-square(df_k), so the REML likelihood is the joint likelihood
# of the mean squares. When every ANOVA estimate is above zero, the REML
# estimate is K^-1 MS, and its observed-information covariance is
# K^-1 diag(2 MS^2 / df) K^-T. The coefficient of sigma^2(beta) in
# E[MS(alpha)], for beta containing alpha, is the product of n over the facets
# not in beta (Brennan, 2001, Eq. 3.24); the n of a nested facet is its number
# of levels in each level of its parents. `terms` lists the model terms
# without the residual, as lm() writes them.
anova_reference <- function(dat, terms, sample_sizes) {
  facets <- names(sample_sizes)
  for (facet in facets) {
    dat[[facet]] <- factor(dat[[facet]])
  }

  lm_formula <- as.formula(paste("score ~", paste(terms, collapse = " + ")))
  anova_table <- anova(lm(lm_formula, data = dat))
  rows <- trimws(rownames(anova_table))
  members <- lapply(rows, function(row) {
    if (row == "Residuals") {
      return(facets)
    }
    return(strsplit(row, ":", fixed = TRUE)[[1]])
  })

  ems <- matrix(0, length(rows), length(rows))
  for (a in seq_along(rows)) {
    for (b in seq_along(rows)) {
      if (all(members[[a]] %in% members[[b]])) {
        ems[a, b] <- prod(sample_sizes[setdiff(facets, members[[b]])])
      }
    }
  }

  mean_squares <- anova_table[["Mean Sq"]]
  df <- anova_table[["Df"]]
  ems_inverse <- solve(ems)
  vc <- as.numeric(ems_inverse %*% mean_squares)
  vc_vcov <- ems_inverse %*% diag(2 * mean_squares^2 / df, nrow = length(df)) %*%
    t(ems_inverse)

  keys <- vapply(members, function(m) paste(sort(m), collapse = ""), character(1))
  se <- sqrt(diag(vc_vcov))
  names(vc) <- keys
  names(se) <- keys
  dimnames(vc_vcov) <- list(keys, keys)
  return(list(vc = vc, se = se, vcov = vc_vcov))
}

# Balanced data with a standard normal effect for every term and the
# residual. A nested facet is numbered within each level of its parents.
simulate_balanced_data <- function(sample_sizes, terms, seed) {
  set.seed(seed)
  dat <- expand.grid(lapply(sample_sizes, seq_len), KEEP.OUT.ATTRS = FALSE)
  score <- rnorm(nrow(dat))
  for (term in terms) {
    members <- strsplit(term, ":", fixed = TRUE)[[1]]
    cell <- interaction(dat[members], drop = TRUE)
    score <- score + rnorm(nlevels(cell))[cell]
  }
  dat$score <- score
  return(dat)
}

# Balanced p x (r:t) x o with every ANOVA estimate above zero.
simulated_p_x_r_in_t_x_o <- function() {
  return(simulate_balanced_data(
    c(p = 20, t = 3, r = 2, o = 2),
    c("p", "t", "o", "t:r", "p:t", "p:o", "t:o", "p:t:r", "t:r:o", "p:t:o"),
    3
  ))
}

# Balanced p x (a:b) x (c:d:b) with every ANOVA estimate above zero.
simulated_p_x_a_in_b_x_c_in_d_in_b <- function() {
  return(simulate_balanced_data(
    c(p = 8, b = 3, a = 2, d = 2, c = 2),
    c("p", "b", "b:a", "b:d", "b:d:c", "p:b", "p:b:a", "p:b:d", "b:a:d",
      "p:b:d:c", "b:a:d:c", "p:b:a:d"),
    32
  ))
}
