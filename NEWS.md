# gtheorytools 0.1.4

## New features

- `method = "bayes"` also fits multivariate G studies of continuous scores and
  the logit models for dichotomous and ordinal scores.
- `conditional_sem()` estimates the standard error of measurement of each
  person, for absolute and relative decisions.
- `compare_d_studies()` and `compare_d_studies_general()` report differences
  from a `reference` D study with their standard errors, and the `cost` of each
  D study. `find_d_designs()` selects designs by a target coefficient, a target
  error SD, or a `budget`.
- `combine_d_studies()` compares D studies with different designs, universes of
  generalization, or composite weights.
- D studies report the sources of error, limiting coefficients for sizes of
  `Inf`, sizes of equal error, and, with `cut_score`, the index of
  dependability Phi(lambda).
- `g_study_from_summary()` builds a balanced G study from published mean
  squares or variance components. `plan_g_study()` gives the standard errors
  expected from a planned G study.
- `jackknife` in `g_study()` and `g_study_general()` gives jackknife standard
  errors for balanced data.
- `plot()` shows one D study, conditional standard errors of measurement, and
  the facet measures of logit models. Comparisons of D studies can be plotted
  as lines, intervals, error composition, or cost.

## Changes to results

- With a variance component estimated at zero, D-study quantities that use only
  the other components now have standard errors. `se_available` is `TRUE` when
  every component has a standard error, and `single_obs_vcov` and `d_mean_vcov`
  are matrices with `NA` for the components without one.
- REML standard errors are the same, relative to the estimates, in every unit of
  the scores.
- REML for larger designs is fitted by `glmmTMB`, when it is installed, in less
  time.
- `numDeriv` is a new required package.
