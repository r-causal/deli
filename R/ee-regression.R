#' Estimating equation for regression
#'
#' Returns a p-by-n matrix of estimating equation contributions for
#' regression models. Supports linear, logistic, and Poisson regression:
#' \deqn{\psi_i(\theta) = \{Y_i - g(X_i^T \theta)\} X_i}
#'
#' @param theta Numeric vector of length p (number of covariates).
#' @param X Numeric n-by-p design matrix.
#' @param y Numeric vector of n observed outcome values.
#' @param model Character string: `"linear"`, `"logistic"`, or `"poisson"`.
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A p-by-n matrix.
#'
#' @examples
#' fit <- m_estimate(
#'   mpg ~ wt + hp,
#'   data = mtcars,
#'   .ee = ee_regression,
#'   model = "linear"
#' )
#' summary(fit)
#'
#' # The same equation fits a logistic regression through the model argument.
#' fit_logit <- m_estimate(
#'   vs ~ mpg,
#'   data = mtcars,
#'   .ee = ee_regression,
#'   model = "logistic"
#' )
#' coef(fit_logit)
#'
#' @export
ee_regression <- function(theta, X, y, model, weights = NULL, offset = NULL) {
  X <- coerce_design(X)
  y <- coerce_outcome(y)
  n <- nrow(X)
  check_data_length(y, n, "y")
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  w <- generate_weights(n, weights)

  # Linear predictor
  eta <- pt_as_vector(X %*% theta)
  if (!is.null(offset)) {
    eta <- eta + as.numeric(offset)
  }

  # Apply link function
  pred_y <- model_transform(eta, model)

  # Residuals and score
  residuals <- y - pred_y
  t(X * (w * residuals))
}

#' Estimating equation for robust regression
#'
#' Returns a p-by-n matrix for robust regression using the specified loss
#' function (linear regression only):
#' \deqn{\psi_i(\theta) = f_k(Y_i - X_i^T \theta) X_i}
#'
#' @param theta Numeric vector of length p.
#' @param X Numeric n-by-p design matrix.
#' @param y Numeric vector of n observed outcome values.
#' @param model Character string. Currently only `"linear"` is supported.
#' @param k Numeric tuning parameter for the loss function.
#' @param loss Character string specifying the loss function. Default
#'   `"huber"`. See [robust_loss_functions()].
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A p-by-n matrix.
#'
#' @examples
#' # The Huber loss is convex, so its estimating function has a single root and
#' # seeding the search is about reaching that root rather than choosing among
#' # several. What makes the seed necessary is that the Huber psi is bounded:
#' # far from the solution every residual is past the tuning constant k, every
#' # contribution saturates at k, and the estimating function is constant with a
#' # Jacobian of exactly zero. Starting from zero lands in that flat region,
#' # where the solver has no slope to follow, so start from a least-squares fit.
#' start <- coef(lm(weight ~ height, data = robust_regress))
#'
#' fit <- m_estimate(
#'   weight ~ height,
#'   data = robust_regress,
#'   .ee = ee_robust_regression,
#'   model = "linear",
#'   k = 1.345,
#'   loss = "huber",
#'   init = start
#' )
#' coef(fit)
#'
#' @export
ee_robust_regression <- function(
  theta,
  X,
  y,
  model,
  k,
  loss = "huber",
  weights = NULL,
  offset = NULL
) {
  model <- tolower(model)
  if (model != "linear") {
    cli::cli_abort(
      "Only {.val linear} regression is supported for robust regression."
    )
  }

  X <- coerce_design(X)
  y <- coerce_outcome(y)
  n <- nrow(X)
  check_data_length(y, n, "y")
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  w <- generate_weights(n, weights)

  # Linear predictor
  eta <- pt_as_vector(X %*% theta)
  if (!is.null(offset)) {
    eta <- eta + as.numeric(offset)
  }

  # Robust residuals
  residuals <- robust_loss_functions(y - eta, loss = loss, k = k)

  # Score
  t(X * (w * residuals))
}

#' Estimating equation for ridge regression
#'
#' Returns a p-by-n matrix of estimating equation contributions for ridge
#' (L2-penalized) regression:
#' \deqn{\psi_i(\theta) = \{Y_i - g(X_i^T \theta)\} X_i - \frac{\lambda}{n} \theta}
#'
#' @param theta Numeric vector of length p.
#' @param X Numeric n-by-p design matrix.
#' @param y Numeric vector of n observed outcome values.
#' @param model Character string: `"linear"`, `"logistic"`, or `"poisson"`.
#' @param penalty Numeric scalar or vector of length p. Must be non-negative.
#'   Penalty terms scaled by n internally.
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param center Numeric scalar or vector. Center for the penalty. Default `0`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A p-by-n matrix.
#'
#' @examples
#' # A penalty vector gives one value per column of the design matrix. A scalar
#' # penalty would shrink the intercept along with the slopes.
#' fit <- m_estimate(
#'   mpg ~ wt + hp,
#'   data = mtcars,
#'   .ee = ee_ridge_regression,
#'   model = "linear",
#'   penalty = c(0, 5, 5)
#' )
#' coef(fit)
#'
#' @export
ee_ridge_regression <- function(
  theta,
  X,
  y,
  model,
  penalty,
  weights = NULL,
  center = 0,
  offset = NULL
) {
  # Ridge is the bridge penalty with gamma = 2 (L2 penalty)
  ee_bridge_regression(
    theta,
    X = X,
    y = y,
    model = model,
    weights = weights,
    penalty = penalty,
    gamma = 2,
    center = center,
    offset = offset
  )
}

#' Estimating equation for bridge penalized regression
#'
#' Returns a p-by-n matrix for bridge penalized regression. Bridge is the
#' general case: ridge is `gamma = 2`, LASSO approximation is
#' `gamma = 1 + epsilon`.
#'
#' @param theta Numeric vector of length p.
#' @param X Numeric n-by-p design matrix.
#' @param y Numeric vector of n observed outcome values.
#' @param model Character string: `"linear"`, `"logistic"`, or `"poisson"`.
#' @param penalty Numeric scalar or vector of length p. Must be non-negative.
#' @param gamma Numeric bridge exponent. Must be at least 1. Values below 2
#'   yield a penalty that is not everywhere differentiable, so the sandwich
#'   variance is not defined in all settings and a warning is issued.
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param center Numeric scalar or vector. Default `0`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A p-by-n matrix.
#'
#' @examples
#' # A penalty vector gives one value per column of the design matrix. A scalar
#' # penalty would shrink the intercept along with the slopes. The estimating
#' # equation carries the penalty's derivative, which varies like
#' # |theta|^(gamma - 1) near the penalty center. That derivative is itself
#' # differentiable only once gamma reaches 2, so gamma = 2.3 issues no
#' # warning while a value below 2 would.
#' fit <- m_estimate(
#'   mpg ~ wt + hp,
#'   data = mtcars,
#'   .ee = ee_bridge_regression,
#'   model = "linear",
#'   penalty = c(0, 5, 5),
#'   gamma = 2.3
#' )
#' coef(fit)
#'
#' @export
ee_bridge_regression <- function(
  theta,
  X,
  y,
  model,
  penalty,
  gamma,
  weights = NULL,
  center = 0,
  offset = NULL
) {
  X <- coerce_design(X)
  y <- coerce_outcome(y)
  n <- nrow(X)
  check_data_length(y, n, "y")
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  eta <- pt_as_vector(X %*% theta)
  if (!is.null(offset)) {
    eta <- eta + as.numeric(offset)
  }
  pred_y <- model_transform(eta, model)

  # Unweighted p-by-n score, mirroring Python's ((y - pred_y) * X).T
  score <- t(X * (y - pred_y))

  # Length-p penalty recycles down the rows, subtracting from every column
  penalty_terms <- bridge_penalty(theta, n, penalty, gamma, center)
  psi <- score - penalty_terms

  # With no weights every observation contributes equally, so return the score
  # directly rather than multiplying by an n-by-p vector of ones. The result is
  # identical because multiplication by one is exact.
  if (is.null(weights)) {
    return(psi)
  }

  # Weight each observation's column so weights scale score and penalty
  # together. rep(w, each = ncol(X)) lays the length-n weights out column by
  # column to match the column-major p-by-n matrix, scaling every observation's
  # column in place rather than routing through two additional transposes.
  w <- generate_weights(n, weights)
  psi * rep(w, each = ncol(X))
}

#' Estimating equation for approximate LASSO regression
#'
#' Uses the bridge penalty with `gamma = 1 + epsilon` to approximate LASSO
#' (L1 penalty). The true LASSO is not differentiable at zero, so an
#' approximation is used.
#'
#' @inheritParams ee_bridge_regression
#' @param epsilon Numeric approximation parameter. Default `0.003`.
#'
#' @returns A p-by-n matrix.
#'
#' @examples
#' # A penalty vector gives one value per column of the design matrix. A scalar
#' # penalty would shrink the intercept along with the slopes.
#' #
#' # The approximate L1 penalty enters the estimating equation as its own
#' # derivative, and that derivative has unbounded slope at the penalty center.
#' # The estimating equation is therefore not differentiable there, so the
#' # bread matrix is undefined and the fit warns once that the sandwich
#' # variance should not be trusted here.
#' fit <- m_estimate(
#'   mpg ~ wt + hp,
#'   data = mtcars,
#'   .ee = ee_lasso_regression,
#'   model = "linear",
#'   penalty = c(0, 5, 5)
#' )
#' coef(fit)
#'
#' @export
ee_lasso_regression <- function(
  theta,
  X,
  y,
  model,
  penalty,
  epsilon = 3e-3,
  weights = NULL,
  center = 0,
  offset = NULL
) {
  check_epsilon(epsilon)
  ee_bridge_regression(
    theta,
    X = X,
    y = y,
    model = model,
    weights = weights,
    penalty = penalty,
    gamma = 1 + epsilon,
    center = center,
    offset = offset
  )
}

#' Estimating equation for differentiable LASSO regression
#'
#' Uses a smooth approximation to the L1 penalty based on the standard
#' normal CDF and PDF.
#'
#' @inheritParams ee_bridge_regression
#' @param s Numeric smoothing parameter. Must be greater than zero.
#'   Default `1e-6`.
#'
#' @returns A p-by-n matrix.
#'
#' @examples
#' # A penalty vector gives one value per column of the design matrix. A scalar
#' # penalty would shrink the intercept along with the slopes. The estimating
#' # equation carries the penalty's derivative. Here that derivative is smooth,
#' # so the estimating equation is differentiable and no warning is issued,
#' # unlike ee_lasso_regression() whose derivative has unbounded slope at the
#' # penalty center.
#' fit <- m_estimate(
#'   mpg ~ wt + hp,
#'   data = mtcars,
#'   .ee = ee_dlasso_regression,
#'   model = "linear",
#'   penalty = c(0, 5, 5)
#' )
#' coef(fit)
#'
#' @export
ee_dlasso_regression <- function(
  theta,
  X,
  y,
  model,
  penalty,
  s = 1e-6,
  weights = NULL,
  center = 0,
  offset = NULL
) {
  X <- coerce_design(X)
  y <- coerce_outcome(y)
  n <- nrow(X)
  check_data_length(y, n, "y")
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  eta <- pt_as_vector(X %*% theta)
  if (!is.null(offset)) {
    eta <- eta + as.numeric(offset)
  }
  pred_y <- model_transform(eta, model)

  # Unweighted p-by-n score, mirroring Python's ((y - pred_y) * X).T
  score <- t(X * (y - pred_y))

  # Length-p penalty recycles down the rows, subtracting from every column
  penalty_terms <- dlasso_penalty(theta, n, penalty, s, center)
  psi <- score - penalty_terms

  # With no weights every observation contributes equally, so return the score
  # directly rather than multiplying by an n-by-p vector of ones. The result is
  # identical because multiplication by one is exact.
  if (is.null(weights)) {
    return(psi)
  }

  # Weight each observation's column so weights scale score and penalty
  # together. rep(w, each = ncol(X)) lays the length-n weights out column by
  # column to match the column-major p-by-n matrix, scaling every observation's
  # column in place rather than routing through two additional transposes.
  w <- generate_weights(n, weights)
  psi * rep(w, each = ncol(X))
}

#' Estimating equation for elastic net regression
#'
#' Combines L1 (approximate LASSO via bridge) and L2 (ridge) penalties at
#' a given ratio. When `ratio = 1`, this is LASSO; when `ratio = 0`, ridge.
#'
#' @inheritParams ee_bridge_regression
#' @param ratio Numeric between 0 and 1. Proportion of L1 vs L2 penalty.
#' @param epsilon Numeric LASSO approximation parameter. Default `0.003`.
#'
#' @returns A p-by-n matrix.
#'
#' @examples
#' # A penalty vector gives one value per column of the design matrix. A scalar
#' # penalty would shrink the intercept along with the slopes.
#' #
#' # The L1 half of the penalty enters the estimating equation as its own
#' # derivative, and that derivative has unbounded slope at the penalty center.
#' # The estimating equation is therefore not differentiable there, so the
#' # bread matrix is undefined and the fit warns once that the sandwich
#' # variance should not be trusted here.
#' fit <- m_estimate(
#'   mpg ~ wt + hp,
#'   data = mtcars,
#'   .ee = ee_elasticnet_regression,
#'   model = "linear",
#'   penalty = c(0, 5, 5),
#'   ratio = 0.5
#' )
#' coef(fit)
#'
#' @export
ee_elasticnet_regression <- function(
  theta,
  X,
  y,
  model,
  penalty,
  ratio,
  epsilon = 3e-3,
  weights = NULL,
  center = 0,
  offset = NULL
) {
  if (ratio < 0 || ratio > 1) {
    cli::cli_abort("The elastic-net {.arg ratio} must be between 0 and 1.")
  }
  check_epsilon(epsilon)

  X <- coerce_design(X)
  y <- coerce_outcome(y)
  n <- nrow(X)
  check_data_length(y, n, "y")
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  eta <- pt_as_vector(X %*% theta)
  if (!is.null(offset)) {
    eta <- eta + as.numeric(offset)
  }
  pred_y <- model_transform(eta, model)

  # Unweighted p-by-n score, mirroring Python's ((y - pred_y) * X).T
  score <- t(X * (y - pred_y))

  # Combined penalty; length-p vector recycles down the rows
  penalty_l1 <- bridge_penalty(theta, n, penalty, gamma = 1 + epsilon, center)
  penalty_l2 <- bridge_penalty(theta, n, penalty, gamma = 2, center)
  penalty_terms <- ratio * penalty_l1 + (1 - ratio) * penalty_l2
  psi <- score - penalty_terms

  # With no weights every observation contributes equally, so return the score
  # directly rather than multiplying by an n-by-p vector of ones. The result is
  # identical because multiplication by one is exact.
  if (is.null(weights)) {
    return(psi)
  }

  # Weight each observation's column so weights scale score and penalty
  # together. rep(w, each = ncol(X)) lays the length-n weights out column by
  # column to match the column-major p-by-n matrix, scaling every observation's
  # column in place rather than routing through two additional transposes.
  w <- generate_weights(n, weights)
  psi * rep(w, each = ncol(X))
}

#' Internal bridge penalty calculation
#' @noRd
bridge_penalty <- function(theta, n, penalty, gamma, center) {
  penalty <- as.numeric(penalty)
  center <- as.numeric(center)

  check_penalty_shape(theta, penalty, center)

  if (gamma < 1) {
    cli::cli_abort(
      "{.code L_gamma} for {.arg gamma} < 1 cannot be supported with
       estimating equations evaluated using numerical methods."
    )
  }
  if (gamma < 2) {
    cli::cli_warn(
      "The estimating equation for the chosen penalized regression model is
       not always differentiable. Therefore, the bread matrix is not always
       defined for finite samples, and the sandwich should not be used to
       estimate the variance."
    )
  }

  penalty_scaled <- penalty / (gamma * n)
  penalty_scaled *
    gamma *
    (abs(theta - center)^(gamma - 1)) *
    sign(theta - center)
}

#' Internal differentiable LASSO penalty
#' @noRd
dlasso_penalty <- function(theta, n, penalty, s, center) {
  penalty <- as.numeric(penalty)
  center <- as.numeric(center)

  check_penalty_shape(theta, penalty, center)

  if (s <= 0) {
    cli::cli_abort(
      "{.arg s} must be greater than zero for the approximate LASSO."
    )
  }

  penalty_scaled <- penalty / n
  tc <- theta - center
  # The standard-normal wrappers carry tangents under exact differentiation and
  # reduce to pnorm/dnorm for plain numeric input, mirroring Python's use of
  # standard_normal_cdf and standard_normal_pdf here.
  penalty_scaled *
    (2 *
      standard_normal_cdf(tc / s) +
      2 * (tc / s) * standard_normal_pdf(tc / s) -
      1)
}

#' Estimating equation for multinomial logistic regression
#'
#' Supports unranked categorical outcomes. `y` must be an n-by-k indicator
#' matrix where the first column is the reference category, and k must be at
#' least three: a two-level outcome is logistic regression, which [ee_glm()]
#' fits with `distribution = "binomial"`. Returns a `(b * (k-1))`-by-n matrix.
#'
#' @param theta Numeric vector of length `b * (k-1)`.
#' @param X Numeric n-by-b design matrix.
#' @param y Numeric n-by-k indicator matrix (first column = reference), with k
#'   at least three.
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A `(b * (k-1))`-by-n matrix.
#'
#' @examples
#' set.seed(123)
#' n <- 50
#' W <- rbinom(n, 1, 0.5)
#' probs <- cbind(0.5 - 0.2 * W, 0.3 + 0.1 * W, 0.2 + 0.1 * W)
#' y_cat <- sapply(seq_len(n), function(i) sample(1:3, 1, prob = probs[i, ]))
#'
#' # The outcome is an indicator matrix whose first column is the reference
#' # category.
#' y <- cbind(
#'   as.integer(y_cat == 1),
#'   as.integer(y_cat == 2),
#'   as.integer(y_cat == 3)
#' )
#' X <- cbind(1, W)
#'
#' psi <- function(theta) ee_mlogit(theta, X = X, y = y)
#'
#' # Two columns of X and two non-reference categories give four parameters.
#' m <- m_estimate(stacked_equations = psi, init = rep(0, 4))
#' coef(m)
#'
#' @export
ee_mlogit <- function(theta, X, y, weights = NULL, offset = NULL) {
  X <- coerce_design(X)
  # Not coerce_outcome(): that flattens a response to a numeric vector, and this
  # response is an n-by-k matrix of category indicators whose columns are read.
  y <- as.matrix(y)
  n <- nrow(X)
  b <- ncol(X)
  k <- ncol(y)
  if (nrow(y) != n) {
    cli::cli_abort(
      "{.arg y} must have the same number of rows as {.arg X} ({n}), not
       {nrow(y)}."
    )
  }
  # Two categories leave one non-reference residual, and the reference residual
  # it is built from is its exact negative, so the two cancel and the stacked
  # equation is zero at every value of the parameters. A fit of it carries no
  # information: it returns the values it started from with a variance of zero.
  if (k == 2) {
    cli::cli_abort(
      c(
        "{.arg y} must hold at least three categories.",
        "x" = "It holds {k} columns, which leave an estimating function that is
               zero whatever {.arg theta} is, so nothing is estimated from it.",
        "i" = "Fit a two-level outcome with {.fn ee_glm} and
               {.code distribution = \"binomial\"}."
      ),
      class = "deli_mlogit_binary_outcome"
    )
  }
  # One column is the reference category on its own, so there is no
  # non-reference block left for the parameters to describe.
  if (k <= 1) {
    cli::cli_abort(
      c(
        "{.arg y} must be an indicator matrix with at least three categories.",
        "x" = "It holds {k} column{?s}, which leave{?s/} no non-reference
               category to estimate.",
        "i" = "A 0/1 vector or a one-column indicator is a two-level outcome,
               which {.fn ee_glm} fits with
               {.code distribution = \"binomial\"}."
      )
    )
  }
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  w <- generate_weights(n, weights)

  off <- if (is.null(offset)) rep(0, n) else as.numeric(offset)

  expected_params <- b * (k - 1)
  if (length(theta) != expected_params) {
    cli::cli_abort(
      c(
        "Parameter length mismatch.",
        "x" = "Got {length(theta)} parameters, expected {expected_params}.",
        "i" = "For {k} categories and {b} predictors, need {b} * ({k} - 1) = {expected_params} parameters."
      )
    )
  }

  # Linear predictors of the non-reference categories. The reference category
  # carries a structural zero rather than a parameter block.
  eta <- vector("list", k - 1)
  for (j in seq_len(k - 1)) {
    idx <- ((j - 1) * b + 1):(j * b)
    beta_j <- theta[idx]
    eta[[j]] <- pt_as_vector(X %*% beta_j) + off
  }

  # The largest linear predictor the denominator can be summed from. It holds k
  # terms, so bounding each of them by a (k + 1)st of the range a double reaches
  # leaves the sum inside that range with a term to spare.
  max_exponent <- log(.Machine$double.xmax) - log(k + 1)

  # The softmax is invariant to a shift shared by every category. An observation
  # carrying a linear predictor past `max_exponent` therefore reads the same
  # probabilities from exponentials shifted down by its largest one, which is
  # the only way left to read them: exponentiating the linear predictors as they
  # stand overflows to Inf, and the ratios below then read Inf/Inf. The
  # reference category contributes a structural zero to that largest one, so the
  # shift is never negative and no exponent is raised.
  #
  # An observation under the bound is shifted by zero rather than by its own
  # maximum, so it exponentiates exactly the linear predictor it carries. The
  # shifted arithmetic agrees with the unshifted one to the last bit or two, and
  # the bread is differentiated from these values across a step of 1e-9 by
  # default, which carries a difference that small into the seventh digit of the
  # sandwich.
  shift <- rep(0, n)
  for (j in seq_len(k - 1)) {
    shift <- pmax(shift, eta[[j]])
  }
  shift <- ifelse(shift > max_exponent, shift, 0)

  # Softmax denominator, exp(-shift) + sum(exp(eta_j - shift)). The reference
  # category's structural zero takes the shift alongside the rest.
  exp_ref <- exp(-shift)
  denom <- exp_ref
  exp_pred <- vector("list", k - 1)
  for (j in seq_len(k - 1)) {
    exp_pred[[j]] <- exp(eta[[j]] - shift)
    denom <- denom + exp_pred[[j]]
  }
  prob_ref <- exp_ref / denom

  # Estimating equations for each non-reference category
  efuncs <- vector("list", k - 1)
  for (j in seq_len(k - 1)) {
    yhat_ref <- y[, 1] - prob_ref
    y_j <- y[, j + 1]
    yhat_j <- yhat_ref + (y_j - exp_pred[[j]] / denom)
    efuncs[[j]] <- t(X * (w * yhat_j))
  }

  do.call(rbind, efuncs)
}

#' Estimating equation for conditional logistic regression
#'
#' Returns a p-by-n matrix with one column per unit for conditional logistic
#' regression, the logistic model for matched or stratified data that
#' conditions on the number of events in each stratum. The columns within a
#' stratum are not independent contributions, so sum them with
#' `aggregate_efuncs(ee_clogit(...), group = strata)` before solving. A `group`
#' that holds several whole strata also works.
#'
#' Column i is \eqn{x_i \{y_i - \pi_i(\theta)\}}, where \eqn{\pi_i} is the
#' probability that unit i has the event given the linear predictors of its
#' stratum and the stratum's number of events. The sum of the columns within a
#' stratum is that stratum's score under the exact conditional likelihood, the
#' likelihood that `survival::clogit(method = "exact")` maximizes.
#'
#' @details
#' In a stratum with no events, or with only events, \eqn{\pi_i = y_i} for
#' every unit. Its columns are exactly zero, so it has no effect on the
#' estimates or on the uncorrected sandwich variance. By default, deli applies
#' the CR1 correction to aggregated estimating functions. When you group by
#' stratum, each of these strata counts as a cluster and its units count as
#' observations in that correction, so drop them from the data first if you
#' want the correction to count only the strata that contribute.
#'
#' Leave out the intercept and any other column of `X` that is constant within
#' every stratum. The score for its coefficient is zero in every stratum
#' whatever the coefficient is, so the coefficient cannot be estimated.
#'
#' The conditional probability for unit i is a ratio of sums over the subsets
#' of its stratum with the stratum's number of events: the numerator sums over
#' the subsets that hold unit i, and the denominator over all of them.
#' `ee_clogit()` computes these sums exactly by a recursion over the units,
#' without listing the subsets. For a stratum of \eqn{n_j} units with
#' \eqn{T_j} events, the time grows with \eqn{n_j \min(T_j, n_j - T_j)}, and
#' the recursion needs storage proportional to
#' \eqn{\sqrt{n_j} \min(T_j, n_j - T_j)} beyond a few vectors of length
#' \eqn{n_j}, so strata of thousands of units are practical. The probabilities
#' remain finite when the linear predictors of a stratum differ by hundreds on
#' the log-odds scale. In a stratum with both events and non-events, a linear
#' predictor that is not finite gives `NA` columns for all of the stratum's
#' units.
#'
#' Case weights are not supported. The estimating equation comes from the
#' unweighted conditional likelihood, and weighting the units would change it.
#'
#' Use the function interface of [m_estimate()], as in the example. The
#' formula interface does not aggregate the columns by stratum.
#'
#' You can use any derivative method, including `deriv_method = "exact"`.
#'
#' @param theta Numeric vector of length p, the number of columns of `X`.
#' @param X Numeric n-by-p design matrix, without an intercept.
#' @param y Numeric vector of n outcomes, each zero or one.
#' @param strata Vector of length n giving the stratum of each unit. Missing
#'   values are not allowed.
#' @param offset Optional numeric vector of n offsets, added to the linear
#'   predictor. Default `NULL`.
#'
#' @returns A p-by-n matrix, one column per unit, to be summed within strata
#'   with [aggregate_efuncs()].
#'
#' @examples
#' # Forty strata of five units, with a shift in the log odds shared within
#' # each stratum. Conditioning on the number of events in a stratum removes
#' # the shift, so it is not estimated.
#' set.seed(1)
#' strata <- rep(1:40, each = 5)
#' n <- length(strata)
#' X <- cbind(rnorm(n), rbinom(n, 1, 0.5))
#' shift <- rnorm(40)[strata]
#' y <- rbinom(n, 1, plogis(-0.5 + X %*% c(0.6, -0.4) + shift))
#'
#' # Sum the columns within each stratum before solving.
#' psi <- function(theta) {
#'   aggregate_efuncs(
#'     ee_clogit(theta, X = X, y = y, strata = strata),
#'     group = strata
#'   )
#' }
#' m <- m_estimate(stacked_equations = psi, init = c(0, 0))
#' coef(m)
#'
#' # Standard errors are cluster-robust, with each stratum a cluster.
#' sqrt(diag(vcov(m)))
#'
#' @export
ee_clogit <- function(theta, X, y, strata, offset = NULL) {
  X <- coerce_design(X)
  n <- nrow(X)
  y <- as.numeric(y)
  check_data_length(y, n, "y")
  if (anyNA(y)) {
    cli::cli_abort("{.arg y} must not hold missing values.")
  }
  if (!all(y %in% c(0, 1))) {
    cli::cli_abort("Every value of {.arg y} must be either zero or one.")
  }
  check_data_length(strata, n, "strata")
  if (anyNA(strata)) {
    cli::cli_abort("{.arg strata} must not hold missing values.")
  }
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  if (length(theta) != ncol(X)) {
    cli::cli_abort(
      c(
        "Parameter length mismatch.",
        "x" = "Got {length(theta)} parameters, expected {ncol(X)}.",
        "i" = "{.arg theta} takes one parameter for each column of {.arg X}."
      )
    )
  }

  eta <- pt_as_vector(X %*% theta)
  if (!is.null(offset)) {
    eta <- eta + as.numeric(offset)
  }

  pi <- clogit_probabilities(eta, y, strata)
  t(X * (y - pi))
}

#' Conditional probabilities of the event, stratum by stratum
#'
#' Splits the units by stratum and computes, for each unit, the probability of
#' the event given its stratum's linear predictors and number of events. A
#' stratum with no events or only events returns `y` itself, so its residuals
#' are exactly zero. A stratum holding a linear predictor that is not finite
#' returns `NA` for each of its units.
#'
#' Under exact differentiation the linear predictor carries a tangent, and the
#' recursion carries the tangent of each of its values alongside it, so the
#' result is a tangent-carrying vector.
#'
#' @param eta Length-n linear predictor, numeric or tangent-carrying.
#' @param y Length-n numeric vector of zeros and ones.
#' @param strata Length-n vector of stratum labels.
#' @returns A length-n numeric vector, or a PrimalTangentArray when `eta`
#'   carries a tangent.
#' @noRd
clogit_probabilities <- function(eta, y, strata) {
  carry <- is_tangent_container(eta)
  if (carry) {
    parts <- pt_arrays(eta)
    value <- as.vector(parts$primal)
    tangent <- as.vector(pt_recycle_tangent(parts$primal, parts$tangent))
  } else {
    value <- eta
  }
  n <- length(value)
  pi <- y
  d_pi <- numeric(n)

  # Group on exact values, as aggregate_efuncs() does. split() on the labels
  # themselves would merge numbers that agree to 15 significant digits.
  for (ix in split(seq_len(n), match(strata, unique(strata)))) {
    events <- sum(y[ix])
    if (events == 0 || events == length(ix)) {
      next
    }
    if (!all(is.finite(value[ix]))) {
      pi[ix] <- NA_real_
      d_pi[ix] <- NA_real_
      next
    }
    stratum <- clogit_stratum(
      value[ix],
      events,
      if (carry) tangent[ix]
    )
    pi[ix] <- stratum$pi
    if (carry) {
      d_pi[ix] <- stratum$d_pi
    }
  }

  if (carry) {
    return(primal_tangent_array(pi, d_pi))
  }
  pi
}

#' Conditional probabilities of the event within one stratum
#'
#' For a stratum of n units with T events and linear predictors `eta`, the
#' probability that unit i has the event given T is
#' \deqn{\pi_i = p_i P(S_{-i} = T - 1) / P(S = T),}
#' where S is the sum of independent Bernoulli variables with probabilities
#' \eqn{p_i = \mathrm{expit}(c + \eta_i)} and \eqn{S_{-i}} is the same sum
#' without unit i. That ratio does not depend on the shift c, which is chosen
#' so that the \eqn{p_i} sum to T. Then P(S = T) is near its largest value,
#' and the probabilities the recursion works with stay far from underflow.
#'
#' The T-th largest linear predictor is subtracted from all of them first,
#' which leaves \eqn{\pi_i} unchanged, and each difference is then held between
#' -1,000 and 1,000. A unit more than 1,000 from that value has a conditional
#' probability within \eqn{n e^{-1000}} of zero or one, which is zero or one in
#' double precision. Each difference is rounded relative to its own size, so the
#' units close to that value keep full precision however far away the others
#' are. The probabilities are therefore exact to rounding error for the linear
#' predictors as stored, over any span. The stored values are still limited by
#' the spacing of doubles, which is 0.125 near 1e15.
#'
#' The shift is then bracketed from the stratum's own linear predictors. At
#' `qlogis(T / n) - max(eta)` every \eqn{p_i} is at most T / n, so their sum is
#' at most T, and at `qlogis(T / n) - min(eta)` it is at least T. The shift is
#' found on plain numbers and not differentiated: \eqn{\pi_i} does not depend on
#' it, so the derivative taken with the shift held fixed is the derivative of
#' \eqn{\pi_i}.
#'
#' The distribution of the partial sums of the first k units comes from the
#' recursion \eqn{F_k(t) = F_{k-1}(t)(1 - p_k) + F_{k-1}(t - 1) p_k}, and that
#' of the units after k from the same recursion run from the other end. Then
#' \eqn{P(S_{-k} = T - 1) = \sum_t F_{k-1}(t) B_{k+1}(T - 1 - t)}.
#'
#' Only t = 0, ..., T is needed, so a stratum with more events than non-events
#' is mirrored first: with the signs of the linear predictors reversed and the
#' non-events counted as events, \eqn{\pi_i} is one minus the mirrored value.
#' The forward pass keeps every s-th row, with s about the square root of n,
#' and the backward pass keeps one row and rebuilds each block of s forward
#' rows from the row kept at its start. The stratum needs about
#' \eqn{2 \sqrt{n} (T + 1)} numbers rather than \eqn{2 (n + 1)(T + 1)}, at the
#' cost of a second forward pass.
#'
#' When `d_eta` is supplied, every row of the recursion carries its tangent
#' along with it, by the product rule applied to the step above.
#'
#' @param eta Numeric linear predictors of the stratum's units, all finite.
#' @param events The stratum's number of events, strictly between zero and the
#'   number of units.
#' @param d_eta Optional numeric tangent of `eta`.
#' @returns A list with `pi`, the conditional probabilities, and `d_pi`, their
#'   tangent, which is `NULL` when `d_eta` is.
#' @noRd
clogit_stratum <- function(eta, events, d_eta = NULL) {
  n <- length(eta)
  carry <- !is.null(d_eta)
  if (2 * events > n) {
    mirrored <- clogit_stratum(-eta, n - events, if (carry) -d_eta)
    return(list(
      pi = 1 - mirrored$pi,
      d_pi = if (carry) -mirrored$d_pi
    ))
  }

  # `events` is the count after any mirroring. The limit of 1,000 also keeps the
  # bracket below narrow, and brings back a difference that overflowed.
  pivot <- sort(eta, decreasing = TRUE)[events]
  eta <- pmin(pmax(eta - pivot, -1000), 1000)
  bracket <- stats::qlogis(events / n) - c(max(eta), min(eta))
  if (bracket[2] - bracket[1] < 1e-12) {
    shift <- bracket[1]
  } else {
    shift <- stats::uniroot(
      function(s) sum(stats::plogis(s + eta)) - events,
      bracket + c(-1e-8, 1e-8),
      tol = 1e-12
    )$root
  }
  p <- stats::plogis(shift + eta)
  q <- stats::plogis(shift + eta, lower.tail = FALSE)
  d_p <- if (carry) p * q * d_eta

  # One unit's step in the recursion, on a row of probabilities for t = 0..T
  # and on its tangent. The tangent of q is the negative of the tangent of p.
  width <- events + 1L
  advance <- function(row, k) {
    row * q[k] + c(0, row[-width]) * p[k]
  }
  advance_tangent <- function(d_row, row, k) {
    shifted <- c(0, row[-width])
    d_shifted <- c(0, d_row[-width])
    d_row * q[k] + d_shifted * p[k] + (shifted - row) * d_p[k]
  }

  # Forward pass, keeping the row at the start of each block of `size` units.
  size <- max(1L, ceiling(sqrt(n)))
  blocks <- ceiling(n / size)
  kept <- base::matrix(0, blocks, width)
  d_kept <- if (carry) base::matrix(0, blocks, width)
  row <- c(1, numeric(events))
  d_row <- numeric(width)
  for (k in seq_len(n)) {
    if ((k - 1L) %% size == 0L) {
      kept[(k - 1L) %/% size + 1L, ] <- row
      if (carry) {
        d_kept[(k - 1L) %/% size + 1L, ] <- d_row
      }
    }
    if (carry) {
      d_row <- advance_tangent(d_row, row, k)
    }
    row <- advance(row, k)
  }
  total <- row[width]
  d_total <- d_row[width]

  # Backward pass. `after` is the distribution of the sum of the units after
  # the current one; each block's forward rows are rebuilt from its kept row.
  before_index <- seq_len(events)
  after_index <- rev(seq_len(events))
  leave_one_out <- numeric(n)
  d_leave_one_out <- numeric(n)
  after <- c(1, numeric(events))
  d_after <- numeric(width)
  for (b in rev(seq_len(blocks))) {
    units <- ((b - 1L) * size + 1L):min(n, b * size)
    before <- base::matrix(0, length(units), width)
    d_before <- if (carry) base::matrix(0, length(units), width)
    row <- kept[b, ]
    d_row <- if (carry) d_kept[b, ]
    for (r in seq_along(units)) {
      before[r, ] <- row
      if (carry) {
        d_before[r, ] <- d_row
        d_row <- advance_tangent(d_row, row, units[r])
      }
      row <- advance(row, units[r])
    }
    for (r in rev(seq_along(units))) {
      k <- units[r]
      leave_one_out[k] <- sum(before[r, before_index] * after[after_index])
      if (carry) {
        d_leave_one_out[k] <- sum(
          d_before[r, before_index] *
            after[after_index] +
            before[r, before_index] * d_after[after_index]
        )
        d_after <- advance_tangent(d_after, after, k)
      }
      after <- advance(after, k)
    }
  }

  pi <- p * leave_one_out / total
  d_pi <- if (carry) {
    (d_p * leave_one_out + p * d_leave_one_out) / total - pi * d_total / total
  }
  list(pi = pi, d_pi = d_pi)
}

#' Estimating equation for beta regression
#'
#' Beta regression for outcomes in (0, 1) using mean-precision
#' parameterization. The last element of theta is log(phi), the log
#' precision parameter.
#'
#' @param theta Numeric vector of length `b + 1`.
#' @param X Numeric n-by-b design matrix.
#' @param y Numeric vector of n outcomes in (0, 1).
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A `(b+1)`-by-n matrix. The rows are named `X_1` through `X_b` for
#'   the columns of `X`, and the final row is named `log_phi`.
#'
#' @examplesIf requireNamespace("nleqslv", quietly = TRUE)
#' set.seed(42)
#' n <- 50
#' W <- rnorm(n)
#' mu <- 1 / (1 + exp(-(0.5 + 0.3 * W)))
#' y <- rbeta(n, shape1 = mu * 10, shape2 = (1 - mu) * 10)
#' X <- cbind(1, W)
#'
#' psi <- function(theta) ee_beta_regression(theta, X = X, y = y)
#'
#' # The last parameter is log(phi), started here at a precision of 10. The
#' # default solver diverges on this equation, so use nleqslv.
#' m <- m_estimate(
#'   stacked_equations = psi,
#'   init = c(0, 0, log(10)),
#'   solver = "nleqslv"
#' )
#' coef(m)
#'
#' @export
ee_beta_regression <- function(theta, X, y, weights = NULL, offset = NULL) {
  X <- coerce_design(X)
  y <- as.numeric(y)
  n <- nrow(X)
  b <- ncol(X)
  check_data_length(y, n, "y")
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  w <- generate_weights(n, weights)

  off <- if (is.null(offset)) rep(0, n) else as.numeric(offset)

  beta <- theta[seq_len(b)]
  phi <- exp(theta[b + 1])

  yhat <- inverse_logit(pt_as_vector(X %*% beta) + off)
  # Clamp yhat away from exact 0/1 to avoid digamma poles during iteration
  yhat <- pmin(pmax(yhat, 1e-15), 1 - 1e-15)
  logit_y <- logit(y)

  resid <- logit_y - deli_digamma(yhat * phi) + deli_digamma((1 - yhat) * phi)

  # Regression coefficients EE
  ef_mean <- t(X * (w * yhat * (1 - yhat) * phi * resid))

  # Precision parameter EE
  ef_prc <- matrix(
    w *
      (deli_digamma(phi) -
        yhat * deli_digamma(yhat * phi) -
        (1 - yhat) * deli_digamma((1 - yhat) * phi) +
        yhat * log(y) +
        (1 - yhat) * log(1 - y)),
    nrow = 1
  )

  out <- rbind(ef_mean, ef_prc)
  # The trailing row is log(phi), a parameter of the outcome distribution rather
  # than a coefficient on a design column, and it is the row a caller is most
  # likely to mistake for one. The design rows are named positionally so that
  # the set is complete, since a partial set is discarded whole.
  rownames(out) <- c(block_param_names("X", b), "log_phi")
  out
}

#' Estimating equation for Tobit regression (Type I)
#'
#' Handles left and/or right censored outcomes using standard normal PDF/CDF.
#' Theta is `(beta, log(sigma))`, a vector of length `b + 1`.
#'
#' @param theta Numeric vector of length `b + 1`.
#' @param X Numeric n-by-b design matrix.
#' @param y Numeric vector of n observed (possibly censored) outcome values.
#' @param lower Numeric lower censoring limit, or `NULL` (default, no left
#'   censoring).
#' @param upper Numeric upper censoring limit, or `NULL` (default, no right
#'   censoring).
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A `(b+1)`-by-n matrix. The rows are named `X_1` through `X_b` for
#'   the columns of `X`, and the final row is named `log_sigma`.
#'
#' @examples
#' # A latent outcome observed only down to zero, so the negative values are
#' # left censored at the limit.
#' set.seed(123)
#' n <- 200
#' X <- cbind(1, rnorm(n))
#' y <- pmax(1 + 0.5 * X[, 2] + rnorm(n), 0)
#'
#' psi <- function(theta) ee_tobit(theta, X = X, y = y, lower = 0)
#'
#' # The last parameter is log(sigma), started at the log of the observed
#' # standard deviation.
#' m <- m_estimate(
#'   stacked_equations = psi,
#'   init = c(mean(y), 0, log(sd(y)))
#' )
#' coef(m)
#'
#' @export
ee_tobit <- function(
  theta,
  X,
  y,
  lower = NULL,
  upper = NULL,
  weights = NULL,
  offset = NULL
) {
  X <- coerce_design(X)
  y <- as.numeric(y)
  n <- nrow(X)
  b <- ncol(X)
  check_data_length(y, n, "y")
  if (!is.null(offset)) {
    check_data_length(offset, n, "offset")
  }
  w <- generate_weights(n, weights)

  beta <- theta[seq_len(b)]
  sigma <- exp(theta[b + 1])

  # Linear predictor
  yhat <- pt_as_vector(X %*% beta)
  if (!is.null(offset)) {
    yhat <- yhat + as.numeric(offset)
  }
  resid <- y - yhat

  # Left censoring
  if (!is.null(lower)) {
    lcensor <- as.numeric(y <= lower)
    scaled_yl <- (lower - yhat) / sigma
    pdf_lower <- standard_normal_pdf(scaled_yl)
    cdf_lower <- pmax(standard_normal_cdf(scaled_yl), 1e-14)
    lambda_lower <- pdf_lower / cdf_lower
  } else {
    lower <- -Inf
    lcensor <- 0
    lambda_lower <- 0
    scaled_yl <- 1
  }

  # Right censoring
  if (!is.null(upper)) {
    rcensor <- as.numeric(y >= upper)
    scaled_yu <- (upper - yhat) / sigma
    pdf_upper <- standard_normal_pdf(scaled_yu)
    cdf_upper <- pmax(1 - standard_normal_cdf(scaled_yu), 1e-14)
    lambda_upper <- pdf_upper / cdf_upper
  } else {
    upper <- Inf
    rcensor <- 0
    lambda_upper <- 0
    scaled_yu <- 1
  }

  ucensor <- (1 - lcensor) * (1 - rcensor)

  # Input validation
  if (lower >= upper) {
    cli::cli_abort(
      "The {.arg lower} limit must be less than the {.arg upper} limit."
    )
  }
  if (any(y < lower)) {
    cli::cli_abort(
      "Some observations have values below the specified {.arg lower} limit."
    )
  }
  if (any(y > upper)) {
    cli::cli_abort(
      "Some observations have values above the specified {.arg upper} limit."
    )
  }

  # Regression score: (b)-by-n
  ef_treg <- t(
    X *
      (w *
        (lcensor *
          (-lambda_lower / sigma) +
          ucensor * (resid / sigma^2) +
          rcensor * (lambda_upper / sigma)))
  )

  # Variance score: 1-by-n
  ef_sigma <- matrix(
    w *
      (lcensor *
        (-scaled_yl * lambda_lower / sigma) +
        ucensor * (-1 / sigma + resid^2 / sigma^3) +
        rcensor * (scaled_yu * lambda_upper / sigma)),
    nrow = 1
  )

  out <- rbind(ef_treg, ef_sigma)
  # As in ee_beta_regression() above, the trailing row is a parameter of the
  # outcome distribution and the design rows are named beside it so that the
  # set is complete.
  rownames(out) <- c(block_param_names("X", b), "log_sigma")
  out
}

#' Estimating equation for additive regression (GAM)
#'
#' Generalized Additive Model via L2-penalized splines. Internally expands `X`
#' using [additive_design_matrix()] and delegates to [ee_bridge_regression()]
#' with `gamma = 2` (ridge penalty). The penalty only applies to the spline
#' basis terms, not to the original linear terms.
#'
#' @param theta Numeric vector of length equal to the number of columns in
#'   the expanded additive design matrix.
#' @param X Numeric n-by-b design matrix (before spline expansion).
#' @param y Numeric vector of n observed outcome values.
#' @param specifications A list of length `b` controlling spline generation.
#'   Each element is either `NULL` (no spline) or a list with keys `knots`,
#'   and optionally `natural`, `power`, `penalty`, `normalized`. See
#'   [additive_design_matrix()] for details.
#' @param model Character string: `"linear"`, `"logistic"`, or `"poisson"`.
#' @param weights Optional numeric vector of n weights. Default `NULL`.
#' @param offset Optional numeric vector of n offsets. Default `NULL`.
#'
#' @returns A p-by-n matrix, where p is the number of columns in the expanded
#'   additive design matrix.
#'
#' @examples
#' set.seed(42)
#' n <- 200
#' x <- runif(n, -3, 3)
#' y <- sin(x) + rnorm(n, sd = 0.3)
#' X <- cbind(1, x)
#'
#' # No spline on the intercept column, a penalized spline on x.
#' specs <- list(NULL, list(knots = c(-2, -1, 0, 1, 2), penalty = 5))
#'
#' psi <- function(theta) {
#'   ee_additive_regression(
#'     theta,
#'     X = X,
#'     y = y,
#'     specifications = specs,
#'     model = "linear"
#'   )
#' }
#'
#' # One parameter per column of the expanded design matrix.
#' m <- m_estimate(
#'   stacked_equations = psi,
#'   init = rep(0, ncol(additive_design_matrix(X, specs)))
#' )
#' coef(m)
#'
#' @export
ee_additive_regression <- function(
  theta,
  X,
  y,
  specifications,
  model,
  weights = NULL,
  offset = NULL
) {
  # Build the additive design matrix and retrieve per-column penalty values
  result <- additive_design_matrix(
    X = X, # Original design matrix
    specifications = specifications, # Spline specs per column
    return_penalty = TRUE
  ) # Also return penalty vector

  Xa <- result$X # Expanded design matrix with spline columns
  penalty <- result$penalty # Penalty vector (0 for linear terms, lambda for spline terms)

  # Delegate to bridge regression with gamma = 2 (L2 / ridge penalty)
  ee_bridge_regression(
    theta = theta,
    X = Xa, # Use the expanded design matrix
    y = y, # Observed outcomes
    model = model, # Link function
    penalty = penalty, # Per-column penalty values
    gamma = 2, # Ridge (L2) penalty
    weights = weights, # Observation weights
    center = 0, # Splines always penalized toward zero
    offset = offset
  ) # Optional offset
}

#' Internal model transform dispatcher
#' @noRd
model_transform <- function(eta, model) {
  model <- tolower(model)
  if (model == "linear") {
    eta
  } else if (model == "logistic") {
    1 / (1 + exp(-eta))
  } else if (model == "poisson") {
    exp(eta)
  } else {
    cli::cli_abort(
      "Model {.val {model}} is not supported. Use {.val linear}, {.val logistic}, or {.val poisson}."
    )
  }
}
