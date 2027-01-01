## Update

This is an update of deli 0.1.0, the version on CRAN. In this version:

* Fits clustered with `aggregate_efuncs()` take the CR1 small-sample
  correction by default, the correction used by
  `sandwich::vcovCL(type = "HC1")` and by Stata, with t-based intervals on
  G - 1 degrees of freedom.
* `ee_clogit()` is a new estimating equation for conditional logistic
  regression, and `ee_plogit()` accepts person-period and counting-process
  data.
* Two finite-sample calculations are corrected: HC1 in `compute_sandwich()`
  now counts parameters rather than equations, and simultaneous confidence
  bands for a corrected fit now use the t reference that its pointwise
  intervals use.

NEWS.md lists the changes in full.

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies on CRAN.

## Data and test file provenance

* The datasets in `data/` are re-transcribed or imported from the MIT-licensed
  Python 'delicatessen' library and from published sources. Each one is
  documented with references in its .Rd file.
* `tests/testthat/fixtures/` holds about 2.9 MB of JSON reference output
  generated with Python 'delicatessen', along with the Python scripts used to
  generate most of it. The fixtures cross-validate this package's numerical
  results against the original library.
* Paul Zivich, the author of 'delicatessen', is credited in Authors@R as a
  contributor, and the library is cited in the Description field.

## References

Method references are given in the Description field with DOIs.
