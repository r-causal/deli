#' Estimating equation for accelerated failure time models
#'
#' Returns a p-by-n matrix of estimating equation contributions for
#' accelerated failure time (AFT) models. Supports Weibull, exponential,
#' log-logistic, and log-normal distributions.
#'
#' The AFT model uses the parameterization where
#' \eqn{Z_i = (\log(t_i) - X_i \beta) / \sigma} and the last element of
#' theta is \eqn{\log(1/\sigma)}.
#'
#' @param theta Numeric vector of length `b + 1` (or `b` for exponential).
#'   The first `b` elements are regression coefficients and the last element
#'   is `log(1/sigma)` (the log-inverse scale).
#' @param X Numeric n-by-b design matrix (should include intercept column).
#' @param time Numeric vector of n observed (possibly censored) times.
#' @param event Numeric vector of n event indicators (1 = event, 0 = censored).
#' @param distribution Character string: `"weibull"`, `"exponential"`,
#'   `"log-logistic"`, or `"log-normal"`.
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A p-by-n matrix where p is the number of parameters. For the
#'   exponential distribution, whose parameters are all regression
#'   coefficients, the rows are unnamed. For every other distribution the
#'   regression rows are named `X_1` through `X_b` for the columns of `X` and
#'   the final row is named `log_inv_scale`.
#'
#' @examplesIf requireNamespace("nleqslv", quietly = TRUE)
#' # A Weibull AFT model for times generated from one binary covariate, with
#' # some of the times right censored by an independent exponential.
#' set.seed(1)
#' n <- 200
#' x <- rbinom(n, 1, 0.5)
#' Xd <- cbind(1, x)
#' eps <- log(-log(runif(n)))
#' t_event <- exp(2 + 0.5 * x + 0.8 * eps)
#' t_censor <- rexp(n, rate = 0.02)
#' t_obs <- pmin(t_event, t_censor)
#' delta <- as.numeric(t_event <= t_censor)
#'
#' psi <- function(theta) {
#'   ee_aft(theta, X = Xd, time = t_obs, event = delta, distribution = "weibull")
#' }
#'
#' # The default rootSolve solver does not converge here, so nleqslv is used.
#' # The last parameter is log(1/sigma), not a regression coefficient.
#' m <- m_estimate(
#'   stacked_equations = psi,
#'   init = c(mean(log(t_obs)), 0, 0),
#'   solver = "nleqslv"
#' )
#' coef(m)
#'
#' @export
ee_aft <- function(
  theta,
  X,
  time,
  event,
  distribution,
  weights = NULL,
  offset = NULL
) {
  X <- coerce_design(X)
  time <- as.numeric(time)
  event <- as.numeric(event)
  n <- nrow(X)
  beta_dim <- ncol(X)
  distribution <- tolower(distribution)

  # Validate survival data
  check_survival_data_valid(delta = event, time = time)

  # Extract coefficients
  beta <- theta[seq_len(beta_dim)]

  # Sigma: for exponential, sigma is fixed at 1

  if (distribution == "exponential") {
    sigma <- 1
  } else {
    sigma <- exp(-theta[length(theta)])
  }

  # Linear predictor with optional offset
  xbeta <- pt_as_vector(X %*% beta)
  if (!is.null(offset)) {
    xbeta <- xbeta + as.numeric(offset)
  }

  # Computing error distribution for each observation
  z_i <- (log(time) - xbeta) / sigma

  # Weights
  w <- generate_weights(n, weights)

  # Handling different distribution specifications
  if (distribution %in% c("exponential", "weibull")) {
    df_f <- 1 - exp(z_i) # f'/f for Weibull/exponential
    dS_S <- exp(z_i) # S'/S for Weibull/exponential
  } else if (distribution %in% c("log-logistic", "loglogistic")) {
    df_f <- 1 - (2 * exp(z_i)) / (1 + exp(z_i)) # f'/f for log-logistic
    dS_S <- exp(z_i) / (1 + exp(z_i)) # S'/S for log-logistic
  } else if (distribution %in% c("log-normal", "lognormal")) {
    df_f <- -z_i # f'/f for log-normal
    dS_S <- standard_normal_pdf(z_i) / (1 - standard_normal_cdf(z_i)) # S'/S for log-normal
  } else {
    cli::cli_abort(
      c(
        "The distribution {.val {distribution}} is not supported.",
        "i" = "Use one of: {.val exponential}, {.val weibull},
               {.val log-logistic}, {.val log-normal}."
      )
    )
  }

  # Individual contributions
  lambda_epsilon <- event * df_f - (1 - event) * dS_S

  # Score for regression coefficients: (-1/sigma) * lambda_epsilon * X
  score_scale <- (-1 / sigma) * lambda_epsilon # n-length vector
  ef_beta <- t(X * (w * score_scale)) # b-by-n matrix

  # Return based on distribution

  if (distribution == "exponential") {
    # Sigma is fixed at 1 here, so every parameter is a coefficient on a column
    # of X and the only labels available would be positional. The return is left
    # unnamed, as the regression family's is.
    return(ef_beta)
  }

  # Score for shape parameter: (-1/sigma) * lambda_epsilon * z_i - event/sigma
  score_shape <- (-1 / sigma) * lambda_epsilon * z_i - event / sigma
  ef_shape <- matrix(w * score_shape, nrow = 1) # 1-by-n matrix

  out <- rbind(ef_beta, ef_shape)
  # The trailing row is log(1/sigma), a parameter of the error distribution
  # rather than a coefficient on a design column, and it is the row a caller is
  # most likely to mistake for one. The design rows are named positionally so
  # that the set is complete, since a partial set is discarded whole.
  rownames(out) <- c(block_param_names("X", beta_dim), "log_inv_scale")
  out
}

#' Estimating equation for parametric survival models
#'
#' Returns a p-by-n matrix of estimating equation contributions for parametric
#' survival models. Supports exponential, Weibull, and Gompertz distributions.
#'
#' The estimating equations are based on the score equations of the
#' corresponding parametric survival model, accounting for right censoring.
#' For event observations, the contribution comes from the log-density; for
#' censored observations, the contribution comes from the log-survival function.
#'
#' @param theta Numeric vector of distribution parameters. For exponential,
#'   a single parameter (lambda). For Weibull and Gompertz, two parameters
#'   (lambda, gamma).
#' @param time Numeric vector of n observed (possibly censored) times.
#' @param event Numeric vector of n event indicators (1 = event, 0 = censored).
#' @param distribution Character string: `"exponential"`, `"weibull"`, or
#'   `"gompertz"`.
#'
#' @returns A p-by-n matrix where p is the number of parameters. The row is
#'   named `lambda` for the exponential distribution, and the rows are named
#'   `lambda` and `gamma` for the Weibull and Gompertz distributions.
#'
#' @examplesIf requireNamespace("nleqslv", quietly = TRUE)
#' # Weibull survival times for 45 women with breast cancer, with no covariates.
#' # The default rootSolve solver does not converge here, so nleqslv is used.
#' psi <- function(theta) {
#'   ee_survival_model(
#'     theta,
#'     time = breast_cancer$times,
#'     event = breast_cancer$delta,
#'     distribution = "weibull"
#'   )
#' }
#' m <- m_estimate(
#'   stacked_equations = psi,
#'   init = c(0.1, 0.1),
#'   solver = "nleqslv"
#' )
#'
#' # The first parameter is the scale, the second the shape. A shape near 1
#' # means the Weibull fits about as well as the simpler exponential.
#' coef(m)
#'
#' @export
ee_survival_model <- function(theta, time, event, distribution) {
  time <- as.numeric(time)
  event <- as.numeric(event)
  distribution <- tolower(distribution)

  # Validate survival data
  check_survival_data_valid(delta = event, time = time)

  # Extract parameters based on distribution
  if (distribution == "exponential") {
    lambd <- theta[1]
    gamma <- 1
  } else {
    lambd <- theta[1]
    gamma <- theta[2]
  }

  # Compute estimating equation contributions by distribution
  if (distribution %in% c("exponential", "weibull")) {
    # Estimating equation for lambda
    ef_lambda <- (event / lambd) - time^gamma
    # Estimating equation for gamma
    ef_gamma <- (event / gamma) +
      (event * log(time)) -
      (lambd * (time^gamma) * log(time))
  } else if (distribution == "gompertz") {
    exp_gt <- exp(gamma * time) # exp(gamma * time)
    ef_lambda <- event / lambd - (exp_gt - 1) / gamma
    ef_gamma <- lambd /
      (gamma^2) *
      (exp_gt - 1) +
      event * time -
      (lambd / gamma) * exp_gt * time
  } else {
    cli::cli_abort(
      c(
        "The distribution {.val {distribution}} is not supported.",
        "i" = "Use one of: {.val exponential}, {.val weibull}, {.val gompertz}."
      )
    )
  }

  # Return stacked estimating equations
  if (distribution == "exponential") {
    out <- matrix(ef_lambda, nrow = 1)
    rownames(out) <- "lambda"
    return(out)
  }

  out <- rbind(
    matrix(ef_lambda, nrow = 1),
    matrix(ef_gamma, nrow = 1)
  )
  rownames(out) <- c("lambda", "gamma")
  out
}

#' Estimating equation for pooled logistic regression
#'
#' Returns a p-by-n matrix of estimating equation contributions for pooled
#' logistic regression with discrete-time survival data. With one row per
#' person, this implementation does not require creation of a long data set. It
#' also takes one, with one row per person and period or per stretch of
#' follow-up, so that covariates, weights, and offsets can change over time.
#'
#' @param theta Numeric vector of length `b + p_s`, where `b` is the number
#'   of covariate columns in `X`. When `S` is supplied, `p_s` is `ncol(S)`;
#'   when `S = NULL`, `p_s` is `K`, the number of unique event times.
#' @param X Numeric n-by-b design matrix of covariates, one row per row of the
#'   data. On person-period or counting-process rows the covariates may change
#'   from one row of a person to the next.
#' @param time Numeric vector of n times at which each row's interval ends: the
#'   observed (possibly censored) time on one row per person, or the end of each
#'   period or stretch of follow-up on person-period and counting-process rows.
#' @param event Numeric vector of n event indicators: 1 when the row's interval
#'   ends in the event, 0 otherwise.
#' @param S Optional time design matrix with K rows (one per time step) and
#'   p_s columns. Default `NULL` uses disjoint indicators for unique event
#'   times. When supplied, time is modeled over the whole unit-time intervals up
#'   to the largest time, so K has to be the number of those intervals, and
#'   every event has to be at a whole time of at least 1, since an event between
#'   whole times falls in no interval.
#' @param unique_times Optional numeric vector of unique event times. Default
#'   `NULL`. When `S = NULL` it names the time steps the disjoint indicators are
#'   built for, in its own order, and the first of them is the reference time.
#'   An event at a time not in `unique_times` is scored as a censoring, which is
#'   what a stratified fit on the full data relies on: fitted with one
#'   stratum's event times, the other stratum's events fall off the grid. When
#'   `S` is supplied the grid is the unit-time intervals up to the maximum
#'   observed time, and that grid is also the binning of the person-periods the
#'   equation is solved on, so `unique_times` may only agree with it: a value
#'   equal to it is accepted and changes nothing, and any other value is an
#'   error rather than the silently ignored argument Python Delicatessen
#'   documents. [plogit_predict()] validates it the same way.
#' @param weights Optional numeric vector of n weights, or an n-by-K matrix of
#'   time-varying weights with one column per time on the grid: the distinct
#'   event times, or `unique_times`, when `S` is `NULL`, and the whole unit-time
#'   intervals up to the largest time when `S` is supplied. Default `NULL`.
#'   Under `deriv_method = "exact"`, weights computed from `theta`, such as
#'   inverse probability weights from a model stacked beside this one, are
#'   supported as a vector only.
#' @param offset Optional numeric vector of n offsets, or an n-by-K matrix with
#'   one column per time on the grid, as for `weights`. A matrix with one column
#'   is read as the vector. Default `NULL`.
#' @param entry Optional numeric vector of n times at which each row's interval
#'   starts. A row is at risk at the grid times after `entry` and up to `time`.
#'   Default `NULL`, which puts each row at risk from the start of the grid. Set
#'   `entry` later than the start of follow-up for left truncation.
#' @param id Optional vector of n values naming the person each row belongs
#'   to. With `id`, the estimating functions are summed by person, so the
#'   return has one column per person and each person is one cluster in the
#'   sandwich variance. Default `NULL`, one column per row.
#' @param exit_before Optional vector of n values, 0 or 1 (or logical), marking
#'   the rows whose interval ended in an event that comes before this model's
#'   outcome in the same period. A marked row is not at risk at its own time.
#'   Default `NULL`, no row marked.
#'
#' @returns A `(b + p_s)`-by-n matrix, one column per row of the data. With
#'   `id`, one column per person instead, labeled with the values of `id` and
#'   in their sorted order.
#'
#' @section Person-period and counting-process rows:
#' Each row of the data is the interval from `entry` to `time` of one person's
#' follow-up, and it is at risk at the grid times `t` with `entry < t <= time`.
#' That one rule covers three shapes of data:
#'
#' - one row per person, with `entry` and `id` left at `NULL`;
#' - one row per person with delayed entry, with `entry` set to the time the
#'   person came under observation;
#' - person-period rows, with `entry = period - 1` and `time = period`, or
#'   counting-process rows from `start` to `stop`, with `id` naming the person.
#'
#' The rows of one person cannot overlap, and a person can have at most one row
#' that ends in an event or in `exit_before`, which has to be their last row.
#' Gaps between rows are allowed. Data that broke one of these rules would have
#' a period counted twice, which is what happens when `id` is given without
#' `entry`, or an event counted that did not happen, which is what happens when
#' a person's final status is copied onto all of their rows, so such data are
#' refused. Recurrent events are not supported.
#'
#' The time grid depends on `time` and `event` alone, so [plogit_predict()] can
#' rebuild it from the same two vectors.
#'
#' @section Clusters and stacking:
#' With `id`, the columns are the people in the sorted order of `id`, labeled
#' with its values: numeric order for a numeric `id`, and the order of the
#' labels for a character or factor `id` (so `"10"` comes before `"2"`). This is
#' the order [aggregate_efuncs()] gives, and `ee_plogit(..., id = id)` agrees
#' with `aggregate_efuncs(ee_plogit(...), id)` to rounding.
#'
#' The two differ in the finite-sample correction a fit applies by default.
#' Summed by `id`, the columns are people, as they are with one row per person,
#' so a fit applies no correction unless you request one with
#' `finite_correction`.
#' [aggregate_efuncs()] marks its return as clustered, so a fit to it applies the
#' CR1 correction by default; pass `finite_correction = "none"` to that fit for
#' the variance of the fit with `id`.
#'
#' An estimating equation stacked beside this one has to have its columns in the
#' same order. Otherwise one person's contributions are paired with another
#' person's, and the sandwich variance is wrong without any message. An
#' equation on the same rows can be passed through `aggregate_efuncs()` with the
#' same `id`. An equation with one row per person has to be computed on data
#' sorted by `id`, for example `people[order(people$id), ]`.
#'
#' To cluster above the person, such as by family or site, leave `id` at `NULL`
#' and pass the return through `aggregate_efuncs()` with the cluster, since the
#' rows of different people in one cluster overlap in time.
#'
#' @section An event before censoring in the same period:
#' Within a period, an event comes before a censoring: a person censored at a
#' time is at risk of the event at that time. A censoring model fitted to the
#' same data has to follow the same order, so a person is not at risk of
#' censoring in the period of their own event. Passing the outcome's event
#' indicator as `exit_before` does that:
#'
#' ```r
#' ee_plogit(theta, X, time, event = censored, exit_before = status)
#' ```
#'
#' The outcome model and the censoring model are then on the same rows and the
#' same `time`. With `S = NULL`, data in which no censoring time equals an event
#' time give the same results with or without `exit_before`. With `S` supplied,
#' every unit interval is on the grid, so a person is out of the censoring risk
#' set in the period of their own event whether or not anyone was censored in
#' it.
#'
#' @examples
#' # Bladder tumor recurrence, comparing the novel treatment to placebo while
#' # adjusting for the number and size of the initial tumors.
#' W <- cbind(
#'   novel = collett_bladder$treat - 1,
#'   as.matrix(collett_bladder[, c("init", "size")])
#' )
#'
#' # Time is modeled with disjoint indicators, one per distinct event time,
#' # which ee_plogit builds by default.
#' k <- length(unique(collett_bladder$time[collett_bladder$delta == 1]))
#'
#' psi <- function(theta) {
#'   ee_plogit(
#'     theta,
#'     X = W,
#'     time = collett_bladder$time,
#'     event = collett_bladder$delta
#'   )
#' }
#' m <- m_estimate(
#'   stacked_equations = psi,
#'   init = c(rep(0, ncol(W)), -4, rep(0, k - 1))
#' )
#'
#' # The first three parameters are the covariate coefficients, which
#' # approximate log hazard ratios. The rest describe the baseline hazard over
#' # time: the first of them is the log-odds of an event at the earliest event
#' # time, and each one after it is that time's departure from it.
#' summary(m, subset = 1:3)
#'
#' # The same people on one row per person and month, with a covariate that
#' # changes from month to month (here a simulated indicator of a checkup in
#' # that month). `entry` and `time` bound each row, and `id` sums the rows of
#' # each person, so each person is one cluster.
#' set.seed(42)
#' bladder <- collett_bladder
#' bladder$id <- paste0("p", seq_len(nrow(bladder)))
#' months <- bladder[rep(seq_len(nrow(bladder)), bladder$time), ]
#' months$stop <- sequence(bladder$time)
#' months$start <- months$stop - 1
#' months$event <- as.numeric(months$delta == 1 & months$stop == months$time)
#' months$checkup <- rbinom(nrow(months), 1, 0.3)
#'
#' X_months <- cbind(
#'   novel = months$treat - 1,
#'   months$init,
#'   months$size,
#'   months$checkup
#' )
#' psi_months <- function(theta) {
#'   ee_plogit(
#'     theta,
#'     X = X_months,
#'     time = months$stop,
#'     event = months$event,
#'     entry = months$start,
#'     id = months$id
#'   )
#' }
#' m_months <- m_estimate(
#'   stacked_equations = psi_months,
#'   init = c(rep(0, 4), -4, rep(0, k - 1))
#' )
#' summary(m_months, subset = 1:4)
#'
#' # The columns of psi_months() are the people in the sorted order of `id`,
#' # which for a character `id` puts "p10" before "p2". An equation with one
#' # row per person, here a logistic model of treatment on the initial tumors,
#' # is stacked beside it on the people sorted the same way.
#' people <- bladder[order(bladder$id), ]
#' psi_stack <- function(theta) {
#'   rbind(
#'     ee_regression(
#'       theta[1:3],
#'       X = cbind(1, people$init, people$size),
#'       y = people$treat - 1,
#'       model = "logistic"
#'     ),
#'     psi_months(theta[-(1:3)])
#'   )
#' }
#' m_stack <- m_estimate(
#'   stacked_equations = psi_stack,
#'   init = c(rep(0, 3), rep(0, 4), -4, rep(0, k - 1))
#' )
#' summary(m_stack, subset = 1:7)
#'
#' @export
ee_plogit <- function(
  theta,
  X,
  time,
  event,
  S = NULL,
  unique_times = NULL,
  weights = NULL,
  offset = NULL,
  entry = NULL,
  id = NULL,
  exit_before = NULL
) {
  X <- coerce_design(X)
  time <- as.numeric(time) # observed times
  event <- as.numeric(event) # event indicator
  n <- nrow(X)
  xp <- ncol(X) # number of covariate parameters

  # Split theta into covariate and time parameters
  beta_x <- theta[seq_len(xp)]
  beta_s <- theta[(xp + 1):length(theta)]

  # Processing design matrix for time
  if (is.null(S)) {
    # Build disjoint indicator matrix from unique event times
    if (is.null(unique_times)) {
      event_times <- time[event == 1] # look up event times
      unique_times <- sort(unique(event_times)) # extract unique ones
    } else {
      unique_times <- as.numeric(unique_times)
    }
    n_time_steps <- length(unique_times)
    # Create disjoint indicator design matrix
    time_design_matrix <- diag(n_time_steps)
    time_design_matrix[, 1] <- 1 # first column is intercept
  } else {
    S <- coerce_design(S)
    time_design_matrix <- S
    # The grid is the equation's to build, and `nrow(S)` and `unique_times` may
    # only agree with it; see `plogit_unit_time_grid()`.
    unique_times <- plogit_unit_time_grid(time, unique_times, nrow(S), event)
    n_time_steps <- length(unique_times)
  }

  # Rows that are intervals of follow-up, rows summed by person, rows that
  # leave the risk set early, and an offset that changes over the grid all go
  # through the path that lists the grid times each row covers. Everything
  # else stays on the K-by-n matrices below, which give the results of earlier
  # releases to the last bit. See `plogit_pair_ee()`.
  uses_pairs <- !is.null(entry) ||
    !is.null(id) ||
    !is.null(exit_before) ||
    plogit_by_time(offset, one_column_is_vector = TRUE)
  if (uses_pairs) {
    return(plogit_pair_ee(
      beta_x = beta_x,
      beta_s = beta_s,
      X = X,
      time = time,
      event = event,
      time_design_matrix = time_design_matrix,
      disjoint = is.null(S),
      unique_times = unique_times,
      weights = weights,
      offset = offset,
      entry = entry,
      id = id,
      exit_before = exit_before
    ))
  }

  # Log-odds contributions for covariates and time
  log_odds_w <- pt_as_vector(X %*% beta_x) # n-length vector
  if (!is.null(offset)) {
    log_odds_w <- log_odds_w + as.numeric(offset)
  }
  log_odds_t <- pt_as_vector(time_design_matrix %*% beta_s) # K-length vector

  # Computing residuals across time intervals
  # log_odds_w_matrix: K-by-n matrix (stacked copies of covariate contributions)
  log_odds_w_matrix <- matrix(
    rep(log_odds_w, each = n_time_steps),
    nrow = n_time_steps,
    ncol = n
  )

  # y_obs: K-by-n indicator matrix (event at specific time interval)
  # Each row k: event_i * I(time_i == unique_times[k])
  # Use rep(event, each=) to broadcast the indicator across rows (as for weights)
  y_obs <- rep(event, each = n_time_steps) * outer(unique_times, time, "==")

  # y_pred: K-by-n predicted probability matrix
  y_pred <- inverse_logit(log_odds_w_matrix + log_odds_t)

  # in_risk_set: K-by-n indicator (individual is at risk at time k)
  in_risk_set <- outer(unique_times, time, "<=")
  storage.mode(in_risk_set) <- "double"

  # Residual matrix: K-by-n
  residual_matrix <- (y_obs - y_pred) * in_risk_set

  # Incorporating weights
  w <- generate_weights(n, weights)
  # Route every matrix through the column-count check, matching Python, which
  # rejects any 2D weight array whose column count differs from the number of
  # time intervals. An n-by-1 matrix is not treated as a vector: with more than
  # one interval it fails the check, as a genuine time-varying matrix would.
  if (plogit_by_time(w, one_column_is_vector = FALSE)) {
    # Time-varying weights: n-by-K -> transpose to K-by-n
    plogit_check_grid_matrix(w, n, n_time_steps, "weights", is.null(S))
    w_matrix <- t(w) # K-by-n
    residual_matrix <- residual_matrix * w_matrix
  } else {
    # 1D weights: broadcast across time intervals
    residual_matrix <- residual_matrix * rep(w, each = n_time_steps)
  }

  # Score for X: sum residuals across time intervals, then multiply by X
  y_resid <- colSums(residual_matrix) # n-length vector
  x_score <- t(X * y_resid) # b-by-n matrix

  # Score for S (time parameters)
  if (is.null(S)) {
    # Disjoint indicators: residual_matrix is already K-by-n
    t_score <- residual_matrix
  } else {
    # Matrix multiplication: p_s-by-K %*% K-by-n -> p_s-by-n
    t_score <- t(S) %*% residual_matrix
  }

  # Stack covariate and time scores
  rbind(x_score, t_score)
}
