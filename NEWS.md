# deli (development version)

* A fit whose estimating functions were aggregated by `aggregate_efuncs()` now
  applies the CR1 small-sample correction by default, rescaling the meat by
  G / (G - 1) * (n - 1) / (n - p) for G clusters formed from n units, and refers
  its intervals and P-values to the t-distribution with G - 1 degrees of
  freedom. This matches `sandwich::vcovCL(type = "HC1")` and Stata's `regress`,
  and unlike HC1 it is defined when there are more parameters than clusters,
  as with cluster fixed effects. `finite_correction` gains `"CR1"` and `"none"`;
  `"none"` restores the uncorrected cluster sandwich that Python delicatessen
  reports. Unclustered fits are unchanged, and `"HC1"` keeps its meaning.
  `print()` and `summary()` now report the correction a fit applied, and
  `glance()` reports it in `finite_correction` as `"HC1"` or `"CR1"`, in upper
  case whatever case it was requested in. `df.residual()` now reports the
  degrees of freedom the intervals and P-values refer to, G - 1 under CR1
  rather than G - p, which was negative with cluster fixed effects; under HC1
  and with no correction it reports n - p as before.

# deli 0.1.0

* Added a `NEWS.md` file to track changes to the package.
