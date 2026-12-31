# deli (development version)

* New `ee_clogit()` fits conditional logistic regression for matched or
  stratified data. It returns one column per unit. Summed within each stratum
  with `aggregate_efuncs(..., group = strata)`, the columns give the score of
  the exact conditional likelihood that `survival::clogit(method = "exact")`
  maximizes. The conditional probabilities are computed exactly, and strata of
  thousands of units, or with linear predictors that differ widely, can be
  fitted. Strata with no events or only events give columns of zeros. You can
  use any derivative method, including `deriv_method = "exact"`.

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
  uncorrected cluster sandwich that Python delicatessen reports. Unclustered
  fits are unchanged, and `"HC1"` keeps its meaning.
  `print()` and `summary()` now report the correction a fit applied, and the
  `finite_correction` column of `glance()` reports it as `"HC1"` or `"CR1"`,
  in uppercase whatever case it was requested in, or `NA` for none. Under CR1,
  `df.residual()` now reports G - 1, the degrees of freedom used for intervals
  and P-values. It previously reported G - p, which is zero or negative when
  there are at least as many parameters as clusters, as with cluster fixed
  effects. Under HC1 and with no correction, it reports the number of
  observations less the number of parameters as before, counting each cluster
  as one observation.

# deli 0.1.0

* Added a `NEWS.md` file to track changes to the package.
