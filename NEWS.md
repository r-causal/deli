# deli (development version)

## New features

* `ee_plogit()` takes person-period and counting-process data. Each row is
  the interval from the new `entry` argument to `time`, so covariates,
  weights, and offsets can change from one period to the next. Set `entry`
  later than the start of follow-up for left truncation. With the new `id`
  argument, the estimating functions are summed by person, as
  `aggregate_efuncs()` would sum them, so each person is one cluster in the
  sandwich variance. Calls that use none of the new arguments give the same
  results as before.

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
