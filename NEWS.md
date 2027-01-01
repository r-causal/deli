# deli 0.2.0

## Breaking changes

* When estimating functions are aggregated with `aggregate_efuncs()`, deli now
  applies the CR1 small-sample correction by default. CR1 multiplies the meat
  by G / (G - 1) * (n - 1) / (n - p), where G is the number of clusters, n is
  the number of units before aggregation, and p is the number of parameters.
  This is the variance correction used by `sandwich::vcovCL(type = "HC1")` and
  by Stata's `regress` with clustered standard errors. Confidence intervals and
  P-values use the t-distribution with G - 1 degrees of freedom. Unlike HC1,
  CR1 allows more parameters than clusters, as with cluster fixed effects; it
  requires at least two clusters and more units than parameters.
  `finite_correction` gains `"CR1"` and `"none"`; `"none"` restores the
  uncorrected cluster sandwich that Python delicatessen reports. The default
  correction for unclustered fits is still none, and `"HC1"` keeps its meaning.

* For a fit clustered with `aggregate_efuncs()`, `df.residual()` previously
  reported G - p, which is zero or negative when there are at least as many
  parameters as clusters, as with cluster fixed effects. Under the CR1 default,
  it now reports G - 1, the degrees of freedom used for intervals and
  P-values. Under HC1 and with no correction, it reports the number of
  observations less the number of parameters as before, counting each cluster
  as one observation.

* For a fit with a finite-sample correction, `confidence_bands()` now uses
  the t reference distribution that `confint()` uses, on the degrees of
  freedom `df.residual()` reports: a multivariate t for sup-t bands and the t
  quantile for Bonferroni bands. Previously the bands used the normal, so
  under HC1 they could be narrower than the pointwise intervals when there
  were few degrees of freedom. Fits without a correction give the same bands as before, draw
  for draw under the same seed.

* `compute_sandwich(finite_correction = "HC1")` now counts parameters
  rather than estimating equations in the factor n / (n - p), as
  `gmm_estimate()` already did. Here n is the number of observations after any
  aggregation. This changes the HC1 output for an
  over-identified stack: its correction factor is now smaller, and
  `compute_sandwich(...) / n`, evaluated at the fitted coefficients, agrees
  with the variance the GMM fit reports. Stacks with one equation per parameter
  give the same results as before.

## New features

* New `ee_clogit()` is the estimating equation for conditional logistic
  regression of matched or stratified data. It returns one column per unit. Summed within each stratum
  with `aggregate_efuncs(..., group = strata)`, the columns give the score of
  the exact conditional likelihood that `survival::clogit(method = "exact")`
  maximizes. The conditional probabilities are computed exactly, and strata of
  thousands of units, or with linear predictors that differ widely, can be
  fitted. Strata with no events or only events give columns of zeros. You can
  use any derivative method, including `deriv_method = "exact"`.

* `ee_plogit()` takes person-period and counting-process data. Each row is
  the interval from the new `entry` argument to `time`, so covariates,
  weights, and offsets can change from one period to the next. Set `entry`
  later than the start of follow-up for left truncation. With the new `id`
  argument, the estimating functions are summed by person, as
  `aggregate_efuncs()` would sum them, so each person is one cluster in the
  sandwich variance. Each person is also one unit, as with one row per
  person, so a fit with `id` applies no finite-sample correction by default,
  whereas a fit to the same sums formed with `aggregate_efuncs()` applies CR1. Calls that
  use none of the new arguments give the same results as before.

* `ee_plogit()` gains `exit_before`, which orders an event before a
  censoring in the same period. A row marked by it is not at risk at its own
  time. In a censoring model fitted with `exit_before` set to the outcome's
  event indicator, a person is not at risk of censoring in the period of
  their event. With the default time design, data in which no censoring time
  equals an event time give the same results with or without it.

* `plogit_predict()` gains `offset`, and `ee_plogit()` and
  `plogit_predict()` accept an offset matrix with one column per time on the
  grid, as `weights` already did. `predict()` with `times` now works for a
  pooled logistic fit with an offset.

* `confidence_bands()` for a numeric vector, `compute_confidence_bands()`,
  `regression_predictions()`, `survival_predictions()`, and
  `aft_predictions_function()` gain `df`, which selects the t reference for
  their bands or intervals. Pass `df = df.residual(m)` to match the intervals
  of a fit `m` with a finite-sample correction. The default, `NULL`, selects
  the normal, as before.

* `print()` and `summary()` report the correction a fit applied, and the
  `finite_correction` column of `glance()` reports it as `"HC1"` or `"CR1"`,
  in uppercase whatever case it was requested in, or `NA` for none.

## Bug fixes

* With `S` supplied, `ee_plogit()` and `plogit_predict()` refuse an event at
  a time that is not a whole number of at least 1. No unit-time interval
  holds such an event, and it used to be scored as a censoring, with no
  message.

## Documentation

* Corrected the help for `ee_plogit()` on the columns of a weight matrix. It
  said one column per unit-time interval, but with `S = NULL` there is one
  column per distinct event time, or per entry of `unique_times`. With `S`
  supplied there is one column per whole unit-time interval up to the
  largest time.

* The help for `unique_times` now says that an event at a time not in it is
  scored as a censoring, which a stratified fit on the full data relies on.

# deli 0.1.0

* Added a `NEWS.md` file to track changes to the package.
