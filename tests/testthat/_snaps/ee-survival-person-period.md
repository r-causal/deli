# the refusals of ee_plogit() are worded for the caller

    Code
      ee_plogit(th, X, time, event, entry = c(0, 2, 0, 1))
    Condition
      Error in `ee_plogit()`:
      ! Each row's `entry` has to come before its `time`.
      x 1 row does not, the first being row 2, with `entry` 2 and `time` 2.
      i A row is the interval from `entry` to `time`, and it is at risk at the grid times after `entry` and up to `time`.
    Code
      ee_plogit(th, X, time, event, entry = c(0, NA, 0, 1))
    Condition
      Error in `ee_plogit()`:
      ! `entry` cannot have missing values.
      x Found 1 missing value, the first in row 2.
    Code
      ee_plogit(th, X, time, event, exit_before = c(0, 1, 0, 0))
    Condition
      Error in `ee_plogit()`:
      ! A row cannot end in this model's event and in an event before it.
      x 1 row has `event` and `exit_before` both 1, the first being row 2.
      i `exit_before` marks a row that ended in an event ordered before this model's outcome, such as the outcome event in a censoring model, so the row is not at risk at its own time.
    Code
      ee_plogit(th, X, time, event, id = c(1, 1, 2, 2))
    Condition
      Error in `ee_plogit()`:
      ! The rows of one person cannot overlap.
      x Row 2 of person 1 has no `entry`, so it starts at the start of the grid, before row 1 ends at 1.
      i Each row with the same `id` is a separate stretch of that person's follow-up. Supply `entry` so that each row starts where its stretch begins, rather than at the start of the grid.
    Code
      ee_plogit(th, X, c(1, 2, 2, 3), c(1, 1, 0, 1), entry = c(0, 1, 0, 2), id = c(1,
        1, 2, 2))
    Condition
      Error in `ee_plogit()`:
      ! A person can have only one row that ends in an event.
      x Person 1 has 2 rows with `event` or `exit_before` set to 1.
      i This happens when a person's final status is copied onto every row. Recurrent events are not supported.
    Code
      ee_plogit(th, X, c(1, 2, 2, 3), c(1, 0, 0, 1), entry = c(0, 1, 0, 2), id = c(1,
        1, 2, 2))
    Condition
      Error in `ee_plogit()`:
      ! A person's event has to be on their last row.
      x Person 1 has rows after row 1, which ends in an event.
      i A person who has had the event is no longer at risk. Recurrent events are not supported.
    Code
      ee_plogit(c(0.2, -1, 0.1), cbind(c(1, 0, 1)), time = c(2.5, 3, 1), event = c(1,
        0, 1), S = cbind(1, 1:3))
    Condition
      Error in `ee_plogit()`:
      ! With `S` supplied, every event has to be at a whole time of at least 1.
      x Found 1 event off the grid, the first at time 2.5.
      i `S` models time over the unit intervals (k - 1, k], and an event between two whole times, or at 0, falls in none of them. Put time on whole periods first, for example with `ceiling(time)` for events in (k - 1, k].
    Code
      ee_plogit(c(0.2, -1, 0.1), cbind(c(1, 0, 1)), time = c(2, 3, 1), event = c(1, 0,
        1), offset = matrix(0, 3, 3))
    Condition
      Error in `ee_plogit()`:
      ! 2D `offset` dimension mismatch.
      x Expected 3 rows and 2 columns, got 3 rows and 3 columns.
      i There is one column per time on the grid, here the distinct event times, or `unique_times`.

