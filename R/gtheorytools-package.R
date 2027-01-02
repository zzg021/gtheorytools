#' gtheorytools: Tools for Generalizability Theory
#'
#' @details
#' - [g_study()] fits a one- or two-facet G study named by keyword, such as
#'   `design = "partially_nested"`, with persons as the object of measurement.
#' - [d_study()] computes a D study for one set of sample sizes.
#' - [compare_d_studies()] compares D studies across combinations of facet
#'   sample sizes.
#' - [g_study_general()], [d_study_general()], and
#'   [compare_d_studies_general()] do the same for any design, written as a
#'   design string such as `"p x (r:t) x o"`, and any nonnested random facet
#'   as the object of measurement. With `variables`, [g_study_general()]
#'   and [d_study_general()] give the variance and covariance components of
#'   a multivariate design and the coefficients of each variable and of a
#'   composite. The families `"binomial"` and `"ordinal"` support dichotomous
#'   and ordinal scores on a logistic latent scale.
#' - [find_d_designs()] selects D studies that meet a target for a
#'   coefficient or an error SD, or whose cost is within a budget.
#' - [combine_d_studies()] compares D studies of different designs or
#'   universes of generalization.
#' - [g_study_from_summary()] makes a G study from mean squares or variance
#'   components with their sample sizes, and [plan_g_study()] gives the
#'   standard errors expected of a planned G study.
#' - [conditional_sem()] estimates the absolute and relative standard error of
#'   measurement of each person for a univariate D study.
#' - `summary()`, `coef()`, `vcov()`, `confint()`, and `as.data.frame()` give
#'   the tables, estimates, and intervals of the results; see [study_methods].
#' - `plot()` draws the variance components and facet measures of a G study,
#'   the error sources of a D study, the coefficients of compared or selected D studies with their
#'   intervals or against their cost, and the conditional standard errors of
#'   measurement.
#'
#' @references
#' Brennan, R. L. (2001). *Generalizability theory*. Springer.
#'
#' Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear
#' mixed-effects models using lme4. *Journal of Statistical Software*,
#' *67*(1), 1--48. \doi{10.18637/jss.v067.i01}
#'
#' Bürkner, P.-C. (2017). brms: An R package for Bayesian multilevel models
#' using Stan. *Journal of Statistical Software*, *80*(1), 1--28.
#' \doi{10.18637/jss.v080.i01}
#'
#' @seealso <https://zzg021.github.io/gtheorytools/>
#'
#' @importFrom ggplot2 .data
#' @importFrom grDevices colorRampPalette
#' @importFrom methods is new
#' @importFrom stats as.formula binomial coef confint contr.helmert contrasts<-
#'   cov dnorm dt formula gaussian median model.frame nlminb optimHess plogis
#'   qchisq qnorm quantile sd sigma terms vcov
#' @importFrom utils combn modifyList
#' @keywords internal
"_PACKAGE"
