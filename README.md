# gtheorytools

**Generalizability theory in R**

Use a generalizability (G) study to estimate how much different sources
of variation contribute to scores. Then use a decision (D) study to
compare measurement designs and decide how many items, tasks, occasions,
or raters you need.

- Analyze [crossed and nested designs](https://zzg021.github.io/gtheorytools/articles/design-strings.html)
  with any number of random, finite, or fixed facets. The package handles
  balanced and unbalanced data, including missing scores.
- Run [multivariate G and D studies](https://zzg021.github.io/gtheorytools/articles/multivariate.html)
  to estimate variance and covariance components and assess the reliability
  of each variable and of weighted composites.
- Estimate the [standard error of measurement of each
  person](https://zzg021.github.io/gtheorytools/reference/conditional_sem.html),
  for absolute and relative decisions.
- Fit [logit models for dichotomous scores and cumulative logit models for
  ordinal scores](https://zzg021.github.io/gtheorytools/articles/dichotomous-ordinal.html).

For continuous scores, choose REML, ANOVA, or Bayesian estimation, in
univariate and multivariate studies. Logit models are fitted by maximum
likelihood, by REML for dichotomous scores, or by Bayesian estimation.

## Installation

Install gtheorytools from GitHub with R 4.1 or later.

```r
# install.packages("remotes")
remotes::install_github("zzg021/gtheorytools")
```

Install `glmmTMB` for multivariate REML, binomial REML, or ordinal models.
Bayesian estimation uses `brms`.

## Quick start

Which test lengths give a generalizability coefficient of at least .80?
In Brennan's (2001, Table 2.3) example, 10 persons answer the same 12
items. The design string `"p x i"` means persons are crossed with items.

```r
library(gtheorytools)

g <- g_study_general(brennan_p_x_i, design = "p x i")
g$variance_components

comparison <- compare_d_studies_general(
  g,
  object_of_measurement = "p",
  universe_sizes = c(i = Inf),
  d_sizes = list(i = c(4, 8, 12, 16))
)
comparison

selection <- find_d_designs(comparison, coefficient = "G", target = 0.80)
plot(selection)
```

See [Get started](https://zzg021.github.io/gtheorytools/articles/gtheorytools.html)
for worked examples of G and D studies, standard errors, and when to use
G or Phi. The [function reference](https://zzg021.github.io/gtheorytools/reference/index.html)
lists all functions and example data sets.
