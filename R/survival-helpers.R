#' Convert between survival analysis measures
#'
#' Converts a survival probability (and optionally a hazard) to other survival
#' analysis metrics.
#'
#' @param survival Numeric survival probability or vector of probabilities.
#' @param hazard Numeric hazard value or vector. Required for `"hazard"` and
#'   `"density"` measures.
#' @param measure Character string specifying the desired measure. One of:
#'   `"survival"`, `"risk"`, `"cumulative_hazard"`, `"hazard"`, or `"density"`.
#'
#' @returns Numeric value or vector of the requested measure.
#'
#' @examples
#' # Risk is the complement of survival
#' convert_survival_measures(0.8, measure = "risk")
#'
#' # The density is the product of the hazard and the survival, so the
#' # "density" and "hazard" measures need the hazard as well.
#' convert_survival_measures(
#'   c(0.9, 0.8, 0.6),
#'   hazard = c(0.05, 0.06, 0.08),
#'   measure = "density"
#' )
#'
#' @export
convert_survival_measures <- function(survival, hazard = NULL, measure) {
  if (measure == "survival") {
    survival
  } else if (
    measure %in% c("risk", "cdf", "cumulative_distribution_function")
  ) {
    1 - survival
  } else if (measure %in% c("cumulative_hazard", "chazard")) {
    -log(survival)
  } else if (measure == "hazard") {
    hazard
  } else if (measure %in% c("density", "pdf")) {
    hazard * survival
  } else {
    cli::cli_abort(
      c(
        "The measure {.val {measure}} is not supported.",
        "i" = "Choose one of: {.val survival}, {.val risk},
               {.val cumulative_hazard}, {.val hazard}, {.val density}."
      )
    )
  }
}

#' The unit-time grid a supplied time design matrix is defined on
#'
#' A time design matrix models time parametrically over the unit-time intervals
#' from one to the maximum observed time, one row per interval, so the grid is
#' `seq_len(max(time))`. The two arguments that describe it may only agree with
#' it: `nrow(S)` counts its steps and `unique_times`, when supplied, names them.
#' Neither replaces it, because the same grid bins the person-periods
#' [ee_plogit()] solves on, so a fit or a prediction on another grid would be of
#' another model. [ee_plogit()] and [plogit_predict()] both come here, which is
#' what makes them agree on the grid and on the wording that refuses one.
#'
#' A maximum observed time falling between two whole times names no further whole
#' interval, and `seq_len()` truncates to the last one. The row count is compared
#' against the truncated grid, so an `S` sized to the maximum rounded up is
#' refused rather than recycled down the matrix it is added to.
#'
#' `unique_times` is compared with `all.equal()` rather than `identical()`
#' because `seq_len()` returns integers while a caller writing the grid out
#' reaches for doubles, and the two name the same grid.
#'
#' An event has to fall on the grid, which means a whole time of at least 1.
#' An event between two whole times, or at 0, matches no interval, and before
#' this check it was scored as a censoring without a message. Rows without an
#' event at such times are accepted and cover the whole intervals up to their
#' time. The event check comes first: when the times are off the grid, binning
#' them is what fixes the data, and the row count of `S` is only meaningful once
#' they are binned. The offending rows are found with `which()`, so a missing
#' event indicator is not read as an event and keeps its usual effect, a
#' missing value in the estimating functions.
#'
#' @param time The observed times, already coerced to numeric.
#' @param unique_times The `unique_times` supplied, or `NULL`.
#' @param s_rows The number of rows of the supplied time design matrix.
#' @param event The event indicators, already coerced to numeric.
#' @param call The frame to report an error against, which is the function the
#'   user called.
#' @returns The integer vector `seq_len(max(time))`.
#' @noRd
plogit_unit_time_grid <- function(
  time,
  unique_times,
  s_rows,
  event,
  call = rlang::caller_env()
) {
  off_grid <- which(event == 1 & (time < 1 | time != floor(time)))
  if (length(off_grid) > 0L) {
    cli::cli_abort(
      c(
        "With {.arg S} supplied, every event has to be at a whole time of at
         least 1.",
        "x" = "Found {length(off_grid)} event{?s} off the grid, the first at
               time {.val {time[off_grid[1]]}}.",
        "i" = "{.arg S} models time over the unit intervals (k - 1, k], and an
               event between two whole times, or at 0, falls in none of them.
               Put time on whole periods first, for example with
               {.code ceiling(time)} for events in (k - 1, k]."
      ),
      class = c("deli_plogit_off_grid_event", "deli_plogit_data_error"),
      call = call
    )
  }

  grid <- seq_len(max(time))

  if (length(grid) != s_rows) {
    cli::cli_abort(
      c(
        "Dimension mismatch between time intervals and {.arg S}.",
        "x" = "Found {length(grid)} unit-time intervals but {.arg S} has
               {s_rows} rows.",
        "i" = "These values must match."
      ),
      call = call
    )
  }

  agrees <- is.null(unique_times) ||
    isTRUE(all.equal(as.numeric(unique_times), as.numeric(grid)))
  if (!agrees) {
    cli::cli_abort(
      c(
        "{.arg unique_times} does not name the time grid {.arg S} is defined
         on.",
        "x" = "With {.arg S} supplied, the grid is the {length(grid)} unit-time
               interval{?s} from 1 to {length(grid)}.",
        "i" = "That grid also bins the person-periods the model is fitted on, so
               it cannot be replaced. Omit {.arg unique_times} to take it."
      ),
      call = call
    )
  }

  grid
}

# ---- Person-period and counting-process rows ----------------------------------
# `ee_plogit()` builds K-by-n matrices, one row per grid time and one column per
# row of the data, which is cheap on one row per person and wasteful on rows that
# each cover a single period: on 5,000 people followed for 59 periods, the K-by-N
# matrices over their 103,536 person-period rows take two seconds an evaluation.
# The path here lists only the (row, grid time) pairs each row covers and sums
# them by row or by person, which takes a tenth of that and memory in proportion
# to the number of person-periods.
#
# The K-by-n path is kept for every call that uses none of `entry`, `id`, and
# `exit_before` and passes no offset matrix, because its results are pinned to
# the last bit by earlier releases and by the Python reference. On such data the
# two paths agree to rounding; they add the same terms in another order.

#' Whether a weight or offset argument is a matrix with one column per grid time
#'
#' `weights` and `offset` both take an n-by-K matrix, and they differ on what a
#' matrix with one column is. An offset such as `Z %*% gamma` is a one-column
#' matrix that earlier releases read as the vector it holds, so a one-column
#' offset is the vector form. A one-column weight matrix has always been checked
#' against the number of grid times, so with more than one grid time it is
#' refused, as a time-varying matrix with the wrong number of columns would be.
#'
#' @param m The `weights` or `offset` supplied, or `NULL`.
#' @param one_column_is_vector Read a one-column matrix as the vector it holds?
#' @returns `TRUE` or `FALSE`.
#' @noRd
plogit_by_time <- function(m, one_column_is_vector) {
  is.matrix(m) && !(one_column_is_vector && ncol(m) == 1L)
}

#' Check a weight or offset matrix against the time grid
#'
#' @param m The matrix.
#' @param n The number of rows of the data.
#' @param n_time_steps The number of grid times.
#' @param arg The name of the argument, for the message.
#' @param disjoint Is the grid the default one, built from the event times?
#' @param call The frame to report an error against.
#' @returns Invisible `NULL`.
#' @noRd
plogit_check_grid_matrix <- function(
  m,
  n,
  n_time_steps,
  arg,
  disjoint,
  call = rlang::caller_env()
) {
  if (ncol(m) != n_time_steps || nrow(m) != n) {
    grid <- if (disjoint) {
      "the distinct event times, or {.arg unique_times}"
    } else {
      "the whole unit-time intervals up to the largest time"
    }
    cli::cli_abort(
      c(
        "2D {.arg {arg}} dimension mismatch.",
        "x" = "Expected {n} row{?s} and {n_time_steps} column{?s},
               got {nrow(m)} row{?s} and {ncol(m)} column{?s}.",
        "i" = paste0(
          "There is one column per time on the grid, here ",
          grid,
          "."
        )
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Apply a linear function to a value that may carry a tangent
#'
#' Summing by group and reshaping are linear, so under exact differentiation the
#' derivative goes through them the way the value does, and the primal and the
#' tangent are transformed separately, as `aggregate_efuncs()` does.
#'
#' @param x A numeric array or a tangent-carrying container.
#' @param f A linear function of a numeric array.
#' @returns `f(x)`, carrying `f()` of the tangent when `x` carries one.
#' @noRd
plogit_linear_map <- function(x, f) {
  if (is_tangent_container(x)) {
    parts <- pt_arrays(x)
    tangent <- pt_recycle_tangent(parts$primal, parts$tangent)
    return(primal_tangent_array(f(parts$primal), f(tangent)))
  }
  f(x)
}

#' Sum the rows of a matrix by group, with a row for every group
#'
#' @param x A numeric matrix, or a vector read as one column.
#' @param group Integer group of each row, from 1 to `n_groups`.
#' @param n_groups The number of groups, including any with no rows.
#' @returns An `n_groups`-by-`ncol(x)` matrix.
#' @noRd
plogit_group_sum <- function(x, group, n_groups) {
  x <- as.matrix(x)
  out <- matrix(0, n_groups, ncol(x))
  if (length(group) > 0L) {
    sums <- rowsum(x, group, reorder = TRUE)
    out[as.integer(rownames(sums)), ] <- sums
  }
  out
}

#' Raise an error about rows that do not describe follow-up
#'
#' @param message The bullets of the message.
#' @param call The frame to report it against.
#' @param .envir The environment the message is interpolated in.
#' @noRd
abort_plogit_rows <- function(message, call, .envir = parent.frame()) {
  cli::cli_abort(
    message,
    class = c("deli_plogit_person_period_error", "deli_plogit_data_error"),
    call = call,
    .envir = .envir
  )
}

#' Validate rows as intervals of follow-up
#'
#' Run on every evaluation of the equation on the pair path. With `id`, the
#' rows are ordered by person and by `entry` once, and the checks on one
#' person's rows read neighbors in that order.
#'
#' @param time,event The times and event indicators, as numeric.
#' @param entry,id,exit_before The arguments supplied, or `NULL`.
#' @param n The number of rows of the data.
#' @param call The frame to report an error against.
#' @returns A list holding `entry` (minus infinity where not supplied) and
#'   `exit_before` (0 where not supplied), both numeric.
#' @noRd
plogit_check_rows <- function(time, event, entry, id, exit_before, n, call) {
  supplied <- list(entry = entry, id = id, exit_before = exit_before)
  for (arg in names(supplied)) {
    value <- supplied[[arg]]
    if (is.null(value)) {
      next
    }
    if (length(value) != n) {
      abort_plogit_rows(
        "{.arg {arg}} must have one value per row of {.arg X} ({n}), not
         {length(value)}.",
        call = call
      )
    }
    missing <- which(is.na(value))
    if (length(missing) > 0L) {
      abort_plogit_rows(
        c(
          "{.arg {arg}} cannot have missing values.",
          "x" = "Found {length(missing)} missing value{?s}, the first in row
                 {missing[1]}."
        ),
        call = call
      )
    }
  }
  missing_time <- which(is.na(time))
  if (length(missing_time) > 0L) {
    abort_plogit_rows(
      c(
        "{.arg time} cannot have missing values when {.arg entry},
         {.arg id}, {.arg exit_before}, or an offset matrix is supplied.",
        "x" = "Found {length(missing_time)} missing value{?s}, the first in
               row {missing_time[1]}."
      ),
      call = call
    )
  }

  entry <- if (is.null(entry)) rep(-Inf, n) else as.numeric(entry)
  if (is.null(exit_before)) {
    exit_before <- rep(0, n)
  } else {
    exit_before <- as.numeric(exit_before)
    invalid <- which(!exit_before %in% c(0, 1))
    if (length(invalid) > 0L) {
      abort_plogit_rows(
        c(
          "{.arg exit_before} must be 0 or 1 on every row.",
          "x" = "Row {invalid[1]} has {.val {exit_before[invalid[1]]}}."
        ),
        call = call
      )
    }
  }

  reversed <- which(entry >= time)
  if (length(reversed) > 0L) {
    first <- reversed[1]
    abort_plogit_rows(
      c(
        "Each row's {.arg entry} has to come before its {.arg time}.",
        "x" = "{length(reversed)} row{?s} {?does/do} not, the first being row
               {first}, with {.arg entry} {entry[first]} and {.arg time}
               {time[first]}.",
        "i" = "A row is the interval from {.arg entry} to {.arg time}, and it
               is at risk at the grid times after {.arg entry} and up to
               {.arg time}."
      ),
      call = call
    )
  }

  is_event <- !is.na(event) & event == 1
  both <- which(is_event & exit_before == 1)
  if (length(both) > 0L) {
    abort_plogit_rows(
      c(
        "A row cannot end in this model's event and in an event before it.",
        "x" = "{length(both)} row{?s} {?has/have} {.arg event} and
               {.arg exit_before} both 1, the first being row {both[1]}.",
        "i" = "{.arg exit_before} marks a row that ended in an event ordered
               before this model's outcome, such as the outcome event in a
               censoring model, so the row is not at risk at its own time."
      ),
      call = call
    )
  }

  if (!is.null(id)) {
    id <- as.vector(id)
    person <- match(id, unique(id))
    ord <- order(person, entry, time)
    same_next <- person[ord][-1] == person[ord][-n]
    overlap <- which(same_next & entry[ord][-1] < time[ord][-n])
    if (length(overlap) > 0L) {
      later <- ord[overlap[1] + 1L]
      earlier <- ord[overlap[1]]
      starts <- if (is.finite(entry[later])) {
        "starts at {entry[later]}"
      } else {
        "has no {.arg entry}, so it starts at the start of the grid"
      }
      abort_plogit_rows(
        c(
          "The rows of one person cannot overlap.",
          "x" = paste0(
            "Row {later} of person {.val {id[later]}} ",
            starts,
            ", before row {earlier} ends at {time[earlier]}."
          ),
          "i" = "Each row with the same {.arg id} is a separate stretch of
                 that person's follow-up. Supply {.arg entry} so that each row
                 starts where its stretch begins, rather than at the start of
                 the grid."
        ),
        call = call
      )
    }
    ends <- is_event | exit_before == 1
    per_person <- tabulate(person[ends], nbins = max(person))
    repeated <- which(per_person > 1L)
    if (length(repeated) > 0L) {
      who <- id[match(repeated[1], person)]
      abort_plogit_rows(
        c(
          "A person can have only one row that ends in an event.",
          "x" = "Person {.val {who}} has {per_person[repeated[1]]} rows with
                 {.arg event} or {.arg exit_before} set to 1.",
          "i" = "This happens when a person's final status is copied onto
                 every row. Recurrent events are not supported."
        ),
        call = call
      )
    }
    not_last <- which(ends[ord][-n] & same_next)
    if (length(not_last) > 0L) {
      row <- ord[not_last[1]]
      abort_plogit_rows(
        c(
          "A person's event has to be on their last row.",
          "x" = "Person {.val {id[row]}} has rows after row {row}, which ends
                 in an event.",
          "i" = "A person who has had the event is no longer at risk.
                 Recurrent events are not supported."
        ),
        call = call
      )
    }
  }

  list(entry = entry, exit_before = exit_before)
}

#' The pooled logistic estimating functions over the grid times each row covers
#'
#' The body of [ee_plogit()] for person-period and counting-process rows, rows
#' summed by person, rows that leave the risk set before their own time, and
#' offsets that change over the grid. Each row covers the grid times `t_k` with
#' `entry < t_k <= time`, or `entry < t_k < time` when `exit_before` marks it,
#' and the pairs of a row and a grid time it covers are listed with
#' `findInterval()` and `sequence()`. The residuals of the pairs are then summed
#' by row, or by person with `id`, in the column order `aggregate_efuncs()`
#' gives.
#'
#' `findInterval()` needs the grid sorted, while parameter k belongs to
#' `unique_times[k]` in the order the caller gave it, so the rows are placed on
#' a sorted copy and each sorted index is mapped back to its position.
#'
#' With the default design the time rows are the residuals at each grid time,
#' the form the K-by-n path returns, rather than `S'r`. The two share their root
#' and their sandwich, and keeping the form means the two paths return the same
#' matrix.
#'
#' Vector weights are indexed rather than coerced, so weights computed from
#' `theta` keep their tangents under exact differentiation.
#'
#' @param beta_x,beta_s The covariate and time parameters.
#' @param X The covariate design.
#' @param time,event The times and event indicators, as numeric.
#' @param time_design_matrix The K-row time design.
#' @param disjoint Is the time design the default disjoint one?
#' @param unique_times The grid times.
#' @param weights,offset,entry,id,exit_before As for [ee_plogit()].
#' @param call The frame to report an error against.
#' @returns The `(b + p_s)`-column estimating function matrix.
#' @noRd
plogit_pair_ee <- function(
  beta_x,
  beta_s,
  X,
  time,
  event,
  time_design_matrix,
  disjoint,
  unique_times,
  weights,
  offset,
  entry,
  id,
  exit_before,
  call = rlang::caller_env()
) {
  n <- nrow(X)
  n_time_steps <- length(unique_times)
  rows <- plogit_check_rows(time, event, entry, id, exit_before, n, call)
  entry <- rows$entry
  leaves_early <- rows$exit_before == 1

  # The grid times each row covers, as indices into `unique_times`.
  grid_order <- order(unique_times)
  sorted_grid <- unique_times[grid_order]
  first <- findInterval(entry, sorted_grid) + 1L
  last <- findInterval(time, sorted_grid)
  last[leaves_early] <- findInterval(
    time[leaves_early],
    sorted_grid,
    left.open = TRUE
  )
  covered <- pmax(last - first + 1L, 0L)
  pair_row <- rep.int(seq_len(n), covered)
  pair_time <- grid_order[sequence(covered, from = first)]

  y_obs <- event[pair_row] * (unique_times[pair_time] == time[pair_row])

  log_odds_w <- pt_as_vector(X %*% beta_x)
  log_odds_t <- pt_as_vector(time_design_matrix %*% beta_s)
  log_odds <- log_odds_w[pair_row] + log_odds_t[pair_time]
  if (!is.null(offset)) {
    if (plogit_by_time(offset, one_column_is_vector = TRUE)) {
      plogit_check_grid_matrix(
        offset,
        n,
        n_time_steps,
        "offset",
        disjoint,
        call
      )
      log_odds <- log_odds + offset[cbind(pair_row, pair_time)]
    } else {
      offset <- as.numeric(offset)
      if (length(offset) != n) {
        cli::cli_abort(
          "{.arg offset} must have one value per row of {.arg X} ({n}), not
           {length(offset)}.",
          call = call
        )
      }
      log_odds <- log_odds + offset[pair_row]
    }
  }

  w <- generate_weights(n, weights)
  if (plogit_by_time(w, one_column_is_vector = FALSE)) {
    plogit_check_grid_matrix(w, n, n_time_steps, "weights", disjoint, call)
    w <- w[cbind(pair_row, pair_time)]
  } else {
    w <- w[pair_row]
  }
  residual <- w * (y_obs - inverse_logit(log_odds))

  if (is.null(id)) {
    group <- pair_row
    n_groups <- n
    labels <- NULL
  } else {
    # The order and labels of `aggregate_efuncs()`.
    id <- as.vector(id)
    ids <- sort(unique(id))
    group <- match(id, ids)[pair_row]
    n_groups <- length(ids)
    labels <- as.character(ids)
  }
  by_group <- function(m) {
    out <- t(plogit_group_sum(m, group, n_groups))
    colnames(out) <- labels
    out
  }

  x_score <- plogit_linear_map(X[pair_row, , drop = FALSE] * residual, by_group)
  if (disjoint) {
    cell <- (group - 1L) * n_time_steps + pair_time
    t_score <- plogit_linear_map(residual, function(v) {
      out <- matrix(
        plogit_group_sum(v, cell, n_groups * n_time_steps),
        nrow = n_time_steps,
        ncol = n_groups
      )
      colnames(out) <- labels
      out
    })
  } else {
    t_score <- plogit_linear_map(
      time_design_matrix[pair_time, , drop = FALSE] * residual,
      by_group
    )
  }

  rbind(x_score, t_score)
}
