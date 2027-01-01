# Tests for regression_predictions

test_that("regression_predictions returns correct shape", {
  set.seed(42)
  n_pred <- 10
  X <- cbind(1, rnorm(n_pred))
  theta <- c(1, 0.5)
  cov_mat <- matrix(c(0.1, 0.01, 0.01, 0.05), nrow = 2)

  result <- regression_predictions(X, theta, cov_mat)
  expect_true(is.data.frame(result))
  expect_equal(nrow(result), n_pred)
  expect_equal(ncol(result), 4)
  expect_named(result, c("predicted", "variance", "lower", "upper"))
})

test_that("regression_predictions computes correct predictions", {
  X <- cbind(1, c(0, 1, 2))
  theta <- c(2, 3)
  cov_mat <- diag(2) * 0.01

  result <- regression_predictions(X, theta, cov_mat)

  # y = 2 + 3*x -> 2, 5, 8
  expect_equal(result$predicted, c(2, 5, 8))

  # Variance: diag(X %*% cov %*% t(X))
  expected_var <- rowSums((X %*% cov_mat) * X)
  expect_equal(result$variance, expected_var)
})

test_that("regression_predictions CI contains predicted value", {
  set.seed(123)
  X <- cbind(1, rnorm(5))
  theta <- c(1, 0.5)
  cov_mat <- diag(2) * 0.1

  result <- regression_predictions(X, theta, cov_mat)
  expect_true(all(result$lower <= result$predicted))
  expect_true(all(result$upper >= result$predicted))
})

test_that("regression_predictions wider CI with larger alpha", {
  X <- cbind(1, c(0, 1))
  theta <- c(1, 1)
  cov_mat <- diag(2) * 0.1

  ci_95 <- regression_predictions(X, theta, cov_mat, alpha = 0.05)
  ci_99 <- regression_predictions(X, theta, cov_mat, alpha = 0.01)

  # 99% CI should be wider than 95% CI
  width_95 <- ci_95$upper - ci_95$lower
  width_99 <- ci_99$upper - ci_99$lower
  expect_true(all(width_99 > width_95))
})

test_that("regression_predictions supports offset", {
  X <- cbind(1, c(0, 1))
  theta <- c(1, 2)
  cov_mat <- diag(2) * 0.01
  off <- c(0.5, 0.5)

  result_no_off <- regression_predictions(X, theta, cov_mat)
  result_off <- regression_predictions(X, theta, cov_mat, offset = off)

  expect_equal(result_off$predicted, result_no_off$predicted + 0.5)
})

test_that("regression_predictions errors on invalid alpha", {
  X <- cbind(1, 1:3)
  theta <- c(0, 0)
  cov_mat <- diag(2)

  expect_error(regression_predictions(X, theta, cov_mat, alpha = 0), "alpha")
  expect_error(regression_predictions(X, theta, cov_mat, alpha = 1), "alpha")
})

test_that("regression_predictions works with MEstimator output", {
  set.seed(42)
  n <- 100
  x <- rnorm(n)
  y <- 1 + 2 * x + rnorm(n)
  X <- cbind(1, x)

  psi <- function(theta) {
    ee_regression(theta, X = X, y = y, model = "linear")
  }
  m <- MEstimator(stacked_equations = psi, init = c(0, 0))
  m <- estimate(m)

  # Predict at new values
  x_new <- seq(-2, 2, length.out = 5)
  X_new <- cbind(1, x_new)
  preds <- regression_predictions(X_new, m@theta, m@variance)

  expect_equal(nrow(preds), 5)
  # Predictions should be close to true line
  expect_equal(preds$predicted, 1 + 2 * x_new, tolerance = 0.5)
  # All variances positive

  expect_true(all(preds$variance > 0))
})

# convert_survival_measures tests -------------------------------------------

test_that("convert_survival_measures returns correct survival", {
  expect_equal(convert_survival_measures(0.8, 0.01, "survival"), 0.8)
})

test_that("convert_survival_measures returns correct risk", {
  expect_equal(convert_survival_measures(0.8, 0.01, "risk"), 0.2)
})

test_that("convert_survival_measures returns correct cumulative hazard", {
  expect_equal(
    convert_survival_measures(0.8, 0.01, "cumulative_hazard"),
    -log(0.8)
  )
})

test_that("convert_survival_measures returns correct density", {
  expect_equal(convert_survival_measures(0.8, 0.01, "density"), 0.01 * 0.8)
})

test_that("convert_survival_measures errors on invalid measure", {
  expect_error(convert_survival_measures(0.8, 0.01, "invalid"), "not supported")
})

test_that("convert_survival_measures works with vectors", {
  surv <- c(0.9, 0.8, 0.7)
  haz <- c(0.01, 0.02, 0.03)
  result <- convert_survival_measures(surv, haz, "risk")
  expect_equal(result, 1 - surv)
})

# survival_predictions tests -----------------------------------------------

test_that("survival_predictions returns correct shape", {
  # Use known Weibull parameters
  theta <- c(0.5, 1.2) # lambda, gamma
  cov_mat <- diag(2) * 0.01
  times <- c(0.5, 1, 1.5, 2)

  result <- survival_predictions(
    times,
    theta,
    cov_mat,
    distribution = "weibull"
  )
  expect_true(is.data.frame(result))
  expect_equal(nrow(result), 4)
  expect_named(result, c("time", "predicted", "variance", "lower", "upper"))
})

test_that("survival_predictions survival is between 0 and 1", {
  theta <- c(0.5, 1.5)
  cov_mat <- diag(2) * 0.001
  times <- seq(0.1, 3, by = 0.5)

  result <- survival_predictions(
    times,
    theta,
    cov_mat,
    distribution = "weibull",
    measure = "survival"
  )
  expect_true(all(result$predicted >= 0 & result$predicted <= 1))
})

test_that("survival_predictions with ee_survival_model", {
  set.seed(42)
  n <- 200
  # Generate Weibull data: S(t) = exp(-lambda * t^gamma)
  lambda_true <- 0.5
  gamma_true <- 1.2
  u <- runif(n)
  t_event <- (-log(u) / lambda_true)^(1 / gamma_true)
  # Simple right censoring
  t_censor <- rexp(n, rate = 0.2)
  t_obs <- pmin(t_event, t_censor)
  delta <- as.numeric(t_event <= t_censor)

  psi <- function(theta) {
    ee_survival_model(
      theta,
      time = t_obs,
      event = delta,
      distribution = "weibull"
    )
  }
  m <- MEstimator(stacked_equations = psi, init = c(0.5, 1))
  m <- estimate(m, solver = "nleqslv")

  # Predict survival at several time points
  pred_times <- c(0.5, 1, 2)
  preds <- survival_predictions(
    pred_times,
    m@theta,
    m@variance,
    distribution = "weibull"
  )

  expect_equal(nrow(preds), 3)
  expect_true(all(preds$variance > 0))
  # Survival should decrease over time
  expect_true(preds$predicted[1] > preds$predicted[3])
})

test_that("survival_predictions errors on invalid alpha", {
  expect_error(
    survival_predictions(1, c(0.5, 1), diag(2), "weibull", alpha = 0),
    "alpha"
  )
})

# survival_predictions exact-derivative tests --------------------------------
#
# Python's survival_predictions computes the delta-method variance with exact
# forward-mode automatic differentiation: it calls delta_method, which defaults
# to deriv_method='exact'. The R port takes a `deriv_method` argument that it
# forwards to delta_method. Its default is "capprox" (central difference), so
# the no-argument behavior is central-difference numerical differentiation;
# deriv_method = "exact" selects the autodiff path that Python uses internally.
#
# The delta-method g_func concatenates the per-time measures with c() rather
# than coercing with vapply(..., numeric(1)): under exact autodiff the per-time
# values are tangent-carrying pair objects, not plain doubles, so a
# vapply(numeric(1)) template cannot hold them. The point-estimate line still
# uses vapply, which is correct because it evaluates at the numeric theta where
# no tangents are present.
#
# Fixture provenance: fixtures/survival_predictions.json, produced by
# fixtures/generate_survival_predictions_fixture.py. That script fits
# parametric survival models with ee_survival_model on the deterministic
# Collett (2015) breast cancer data (no RNG) for the weibull and exponential
# distributions, records theta and covariance, then records
# survival_predictions output (predicted measure, delta-method variance, and
# Wald confidence limits) across five measures, five times, and two alpha
# levels. Because Python computes the variance with exact autodiff, the
# recorded variances and confidence limits pin the exact-mode values. Feeding
# the recorded theta and covariance to R isolates the prediction and
# delta-method logic from survival-model fitting parity.
#
# Tolerances: point predictions are analytic and do not depend on the
# derivative method; they are pinned at 1e-6 (they agree with Python to
# machine precision, ~0 relative on this fixture). For deriv_method = "exact"
# the variance is compared on the SE (square-root) scale and the confidence
# limits directly, both at 1e-8: R and Python both evaluate the same
# closed-form Jacobian with forward-mode autodiff, so they agree far tighter
# than 1e-8 (rounding only). For deriv_method = "capprox" the same quantities
# are pinned at 1e-5, matching the aft_predictions_function convention; R's
# central-difference SE agrees with Python's exact SE to ~2e-7 relative on
# this fixture, so 1e-5 leaves margin for that documented method difference.
# The SE scale keeps the variance comparison in all.equal's relative mode:
# several measures have variances as small as ~3e-9 (density) that would fall
# into absolute mode (where a variance of 0 passes vacuously) if compared
# directly, whereas every SE vector has mean magnitude of at least ~4e-4.

test_that("survival_predictions with deriv_method = 'exact' matches Python", {
  ref <- load_fixture("survival_predictions")

  for (i in seq_len(nrow(ref$scenarios))) {
    s <- ref$scenarios[i, ]
    dist <- s$distribution
    measure <- s$measure
    theta <- ref$models[[dist]]$theta
    covariance <- as.matrix(ref$models[[dist]]$covariance)
    times <- ref$scenarios$times[[i]]
    alpha <- s$alpha

    result <- survival_predictions(
      times = times,
      theta = theta,
      covariance = covariance,
      distribution = dist,
      measure = measure,
      alpha = alpha,
      deriv_method = "exact"
    )

    lbl <- paste0(dist, "/", measure, "/alpha=", alpha)

    expect_equal(
      result$time,
      times,
      tolerance = 1e-6,
      label = paste0(lbl, ": time")
    )
    expect_equal(
      result$predicted,
      ref$scenarios$predicted[[i]],
      tolerance = 1e-6,
      label = paste0(lbl, ": predicted")
    )
    # Variance compared on the SE scale to stay in relative mode; see the
    # section header for why direct comparison would be vacuous for the
    # small-variance measures.
    expect_equal(
      sqrt(result$variance),
      sqrt(ref$scenarios$variance[[i]]),
      tolerance = 1e-8,
      label = paste0(lbl, ": se")
    )
    expect_equal(
      result$lower,
      ref$scenarios$lower[[i]],
      tolerance = 1e-8,
      label = paste0(lbl, ": lower")
    )
    expect_equal(
      result$upper,
      ref$scenarios$upper[[i]],
      tolerance = 1e-8,
      label = paste0(lbl, ": upper")
    )
  }
})

test_that("survival_predictions exact-mode variances are positive without clamping", {
  # survival_predictions forms its SE with sqrt(pmax(variance, 0)), a safeguard
  # for numerical differentiation. Exact autodiff makes the safeguard
  # unnecessary: the delta-method variance is diag(G Sigma G^T) with Sigma a
  # valid (positive semi-definite) covariance, so it is nonnegative by
  # construction, and it is strictly positive for every scenario in the
  # fixture. Asserting strict positivity pins that the clamp is a no-op here
  # (pmax(v, 0) == v), so the reported values come from the Jacobian and not
  # from the clamp; matching the strictly positive Python fixture keeps this
  # from passing vacuously (a clamp-produced 0 would fail both checks).
  ref <- load_fixture("survival_predictions")

  for (i in seq_len(nrow(ref$scenarios))) {
    s <- ref$scenarios[i, ]
    dist <- s$distribution
    measure <- s$measure
    theta <- ref$models[[dist]]$theta
    covariance <- as.matrix(ref$models[[dist]]$covariance)

    result <- survival_predictions(
      times = ref$scenarios$times[[i]],
      theta = theta,
      covariance = covariance,
      distribution = dist,
      measure = measure,
      alpha = s$alpha,
      deriv_method = "exact"
    )

    lbl <- paste0(dist, "/", measure, "/alpha=", s$alpha)
    expect_true(
      all(result$variance > 0),
      label = paste0(lbl, ": all variances strictly positive")
    )
    # The Python fixture variances are all strictly positive; matching them on
    # the SE scale confirms the R exact-mode variance equals Python's, so the
    # positivity is genuine rather than a clamp artifact.
    expect_equal(
      sqrt(result$variance),
      sqrt(ref$scenarios$variance[[i]]),
      tolerance = 1e-8,
      label = paste0(lbl, ": se matches positive Python")
    )
  }
})

test_that("survival_predictions with deriv_method = 'capprox' matches Python", {
  # The capprox path is the survival_predictions default and must keep matching
  # Python (at the looser numerical-vs-exact tolerance) once the deriv_method
  # argument is wired through, so both derivative modes are pinned.
  ref <- load_fixture("survival_predictions")

  for (i in seq_len(nrow(ref$scenarios))) {
    s <- ref$scenarios[i, ]
    dist <- s$distribution
    measure <- s$measure
    theta <- ref$models[[dist]]$theta
    covariance <- as.matrix(ref$models[[dist]]$covariance)
    times <- ref$scenarios$times[[i]]

    result <- survival_predictions(
      times = times,
      theta = theta,
      covariance = covariance,
      distribution = dist,
      measure = measure,
      alpha = s$alpha,
      deriv_method = "capprox"
    )

    lbl <- paste0(dist, "/", measure, "/alpha=", s$alpha)
    expect_equal(
      result$predicted,
      ref$scenarios$predicted[[i]],
      tolerance = 1e-6,
      label = paste0(lbl, ": predicted")
    )
    expect_equal(
      sqrt(result$variance),
      sqrt(ref$scenarios$variance[[i]]),
      tolerance = 1e-5,
      label = paste0(lbl, ": se")
    )
    expect_equal(
      result$lower,
      ref$scenarios$lower[[i]],
      tolerance = 1e-5,
      label = paste0(lbl, ": lower")
    )
    expect_equal(
      result$upper,
      ref$scenarios$upper[[i]],
      tolerance = 1e-5,
      label = paste0(lbl, ": upper")
    )
  }
})

test_that("survival_predictions default derivative method reproduces capprox", {
  # Pins that the deriv_method default stays "capprox" so existing behavior is
  # unchanged: the no-argument call must equal an explicit deriv_method =
  # "capprox" call. The explicit call is the target contract that a future
  # deriv_method argument enables.
  ref <- load_fixture("survival_predictions")
  theta <- ref$models[["weibull"]]$theta
  covariance <- as.matrix(ref$models[["weibull"]]$covariance)
  times <- ref$times

  default_call <- survival_predictions(
    times = times,
    theta = theta,
    covariance = covariance,
    distribution = "weibull",
    measure = "risk"
  )
  capprox_call <- survival_predictions(
    times = times,
    theta = theta,
    covariance = covariance,
    distribution = "weibull",
    measure = "risk",
    deriv_method = "capprox"
  )

  expect_equal(default_call, capprox_call)
})

# survival_predictions gompertz tests ---------------------------
#
# Python Delicatessen's survival_predictions branches only on "exponential"
# and otherwise applies the Weibull survival/hazard formulas, so a
# distribution = "gompertz" call silently returns Weibull values. deli's
# ee_survival_model supports Gompertz explicitly, so survival_predictions
# implements the matching Gompertz measures rather than mirroring that Python
# deficiency. For the ee_survival_model parameterization the Gompertz survival
# and hazard are
#
#   S(t) = exp(-(lambda / gamma) * (exp(gamma * t) - 1))
#   h(t) = lambda * exp(gamma * t)
#
# The expected measures below are the analytic Gompertz values, not Python
# Delicatessen output (which is Weibull here); this is a documented divergence.

test_that("survival_predictions computes Gompertz measures, not Weibull", {
  lambda <- 0.5
  gamma <- 0.8
  theta <- c(lambda, gamma)
  cov_mat <- diag(2) * 0.01
  times <- c(1, 2)

  gompertz_measure <- function(measure) {
    surv <- exp(-(lambda / gamma) * (exp(gamma * times) - 1))
    haz <- lambda * exp(gamma * times)
    convert_survival_measures(surv, haz, measure)
  }

  measures <- c("survival", "risk", "cumulative_hazard", "hazard", "density")
  for (measure in measures) {
    result <- survival_predictions(
      times,
      theta,
      cov_mat,
      distribution = "gompertz",
      measure = measure
    )
    expect_equal(
      result$predicted,
      gompertz_measure(measure),
      tolerance = 1e-6,
      label = paste0("gompertz/", measure, ": predicted")
    )
  }

  # The audit REPRO values (survival at t = 1, 2 for lambda = 0.5, gamma = 0.8)
  # are the Gompertz values, not the Weibull exp(-lambda t^gamma) the old code
  # returned.
  surv <- survival_predictions(
    times,
    theta,
    cov_mat,
    distribution = "gompertz",
    measure = "survival"
  )
  expect_equal(surv$predicted, c(0.4648860, 0.0845303), tolerance = 1e-6)
  weibull_surv <- exp(-lambda * times^gamma)
  expect_false(isTRUE(all.equal(surv$predicted, weibull_surv)))
})

test_that("survival_predictions Gompertz variance is positive under exact autodiff", {
  # The Gompertz measures must also flow through the delta method, so the
  # exact-autodiff path has to differentiate the new closed form. A strictly
  # positive delta-method variance confirms the Jacobian is populated rather
  # than silently zero.
  theta <- c(0.5, 0.8)
  cov_mat <- matrix(c(0.01, 0.001, 0.001, 0.02), nrow = 2)
  times <- c(0.5, 1, 2)

  result <- survival_predictions(
    times,
    theta,
    cov_mat,
    distribution = "gompertz",
    measure = "survival",
    deriv_method = "exact"
  )
  expect_true(all(result$variance > 0))
  expect_true(all(is.finite(result$variance)))
})

test_that("survival_predictions rejects an unsupported distribution up front", {
  # Validation happens after tolower() and before delta_method, so an
  # unsupported distribution aborts with a message listing the supported set
  # rather than silently applying Weibull. Matching "gompertz" confirms the
  # informative supported-distribution list rather than an incidental error.
  expect_error(
    survival_predictions(
      c(1, 2),
      c(0.5, 1.2),
      diag(2) * 0.01,
      distribution = "lognormal"
    ),
    "gompertz"
  )
})

# aft_predictions_individual tests -----------------------------------------

test_that("aft_predictions_individual returns correct shape", {
  set.seed(42)
  n <- 20
  X <- cbind(1, rnorm(n))
  theta <- c(1, 0.5, log(1)) # beta0, beta1, log(1/sigma)
  times <- c(0.5, 1, 2)

  result <- aft_predictions_individual(
    X,
    times,
    theta,
    distribution = "weibull"
  )
  expect_true(is.data.frame(result))
  expect_equal(nrow(result), n)
  expect_equal(ncol(result), 3)
})

test_that("aft_predictions_individual survival is in [0, 1]", {
  set.seed(42)
  n <- 10
  X <- cbind(1, rnorm(n))
  theta <- c(2, 0.3, log(1.5))
  times <- c(1, 5, 10)

  result <- aft_predictions_individual(
    X,
    times,
    theta,
    distribution = "weibull",
    measure = "survival"
  )
  expect_true(all(unlist(result) >= 0))
  expect_true(all(unlist(result) <= 1))
})

test_that("aft_predictions_individual survival decreases over time", {
  X <- cbind(1, 0) # single individual
  theta <- c(2, 0.3, log(1.5))
  times <- c(1, 5, 10, 20)

  result <- aft_predictions_individual(
    X,
    times,
    theta,
    distribution = "weibull",
    measure = "survival"
  )
  surv <- as.numeric(result[1, ])
  # Survival should be non-increasing over time
  expect_true(all(diff(surv) <= 0))
})

test_that("aft_predictions_individual works with MEstimator", {
  set.seed(123)
  n <- 200
  X <- cbind(1, rbinom(n, 1, 0.5))
  beta_true <- c(2, 0.5)
  sigma_true <- 0.8
  eps <- rnorm(n)
  t_event <- exp(as.numeric(X %*% beta_true) + sigma_true * eps)
  t_censor <- rexp(n, rate = 0.05)
  t_obs <- pmin(t_event, t_censor)
  delta <- as.numeric(t_event <= t_censor)

  psi <- function(theta) {
    ee_aft(
      theta,
      X = X,
      time = t_obs,
      event = delta,
      distribution = "log-normal"
    )
  }
  m <- MEstimator(
    stacked_equations = psi,
    init = c(mean(log(t_obs)), 0, log(1 / sd(log(t_obs))))
  )
  m <- estimate(m, solver = "nleqslv")

  pred_times <- c(1, 5, 10)
  preds <- aft_predictions_individual(
    X,
    pred_times,
    m@theta,
    distribution = "log-normal"
  )
  expect_equal(nrow(preds), n)
  expect_equal(ncol(preds), 3)
  # All predictions should be valid probabilities
  expect_true(all(unlist(preds) >= 0 & unlist(preds) <= 1))
})

test_that("aft_predictions_individual supports different distributions", {
  X <- cbind(1, 0)
  theta <- c(2, 0.3, log(1.5))
  times <- c(1, 5)

  # Weibull
  r1 <- aft_predictions_individual(X, times, theta, distribution = "weibull")
  expect_equal(nrow(r1), 1)

  # Log-logistic
  r2 <- aft_predictions_individual(
    X,
    times,
    theta,
    distribution = "log-logistic"
  )
  expect_equal(nrow(r2), 1)

  # Log-normal
  r3 <- aft_predictions_individual(X, times, theta, distribution = "log-normal")
  expect_equal(nrow(r3), 1)
})

# aft_predictions_function tests ---------------------------------------------
#
# Function-level AFT predictions with delta-method point-wise confidence
# intervals, the R port of Python's utilities.aft_predictions_function.
#
# Expected contract (mirrors survival_predictions, which returns a data
# frame): aft_predictions_function(X, times, theta, covariance,
# distribution, measure = "survival", alpha = 0.05) returns a data frame
# with one row per time point and columns `time`, `predicted`, `variance`,
# `lower`, `upper`. `X` must be a single covariate pattern (one row); more
# than one row is an error whose message names the row/pattern constraint.
# `alpha` outside (0, 1) is an error.
#
# Fixture provenance: fixtures/aft_predictions_function.json, produced by
# fixtures/generate_aft_predictions_fixtures.py. That script fits AFT models
# with ee_aft on the deterministic Collett (2015) breast cancer data (no
# RNG) for the weibull, log-normal, log-logistic, and exponential
# distributions, then records aft_predictions_function output (predicted
# measure, delta-method variance, and Wald confidence limits) across five
# measures, two covariate patterns, and two alpha levels.
#
# Tolerances: point predictions are analytic and are pinned at 1e-6 (they
# agree with Python to ~1e-15). The delta-method variance is compared on
# the SE (square-root) scale, and the confidence limits directly, both at
# 1e-5. The looser 1e-5 is used because Python computes the delta-method
# variance with exact forward-mode automatic differentiation
# (delta_method(deriv_method = "exact")), whereas the R post-processing
# uses the delta_method default of central-difference numerical
# differentiation ("capprox"). The two agree to under 1e-6 relative on this
# fixture (~4.7e-7 relative on the SE scale); 1e-5 leaves margin for that
# documented method difference. The SE scale is used for the variance so the
# comparison stays in all.equal's relative mode even for the small-variance
# measures (see the inline note at the assertion).

test_that("aft_predictions_function matches Python across distributions and measures", {
  ref <- load_fixture("aft_predictions_function")

  for (i in seq_len(nrow(ref$scenarios))) {
    s <- ref$scenarios[i, ]
    dist <- s$distribution
    measure <- s$measure
    theta <- ref$models[[dist]]$theta
    covariance <- as.matrix(ref$models[[dist]]$covariance)
    X <- ref$scenarios$X[[i]]
    times <- ref$scenarios$times[[i]]
    alpha <- s$alpha

    result <- aft_predictions_function(
      X = X,
      times = times,
      theta = theta,
      covariance = covariance,
      distribution = dist,
      measure = measure,
      alpha = alpha
    )

    lbl <- paste0(dist, "/", measure, "/", s$pattern, "/alpha=", alpha)

    expect_equal(
      result$time,
      times,
      tolerance = 1e-6,
      label = paste0(lbl, ": time")
    )
    expect_equal(
      result$predicted,
      ref$scenarios$predicted[[i]],
      tolerance = 1e-6,
      label = paste0(lbl, ": predicted")
    )
    # Compare the variance on the SE (square-root) scale. testthat's
    # expect_equal follows all.equal, which switches to absolute comparison
    # when mean(abs(target)) <= tolerance. Several measures have variances
    # small enough (density down to ~1e-8, hazard to ~8e-7) that a direct
    # comparison against the 1e-5 tolerance would fall into absolute mode,
    # where a variance of 0 would pass vacuously. The SE vectors have mean
    # magnitude of at least ~1e-4, so every comparison stays relative.
    expect_equal(
      sqrt(result$variance),
      sqrt(ref$scenarios$variance[[i]]),
      tolerance = 1e-5,
      label = paste0(lbl, ": se")
    )
    expect_equal(
      result$lower,
      ref$scenarios$lower[[i]],
      tolerance = 1e-5,
      label = paste0(lbl, ": lower")
    )
    expect_equal(
      result$upper,
      ref$scenarios$upper[[i]],
      tolerance = 1e-5,
      label = paste0(lbl, ": upper")
    )
  }
})

test_that("aft_predictions_function with deriv_method = 'exact' matches Python", {
  # Python's aft_predictions_function computes the delta-method variance with
  # exact forward-mode autodiff. The R port forwards deriv_method to
  # delta_method; deriv_method = "exact" selects that same autodiff path, so it
  # reproduces the Python fixture to machine precision rather than to the looser
  # numerical-vs-exact tolerance used by the default capprox path above. The
  # variance is compared on the SE scale (see the section header for why a
  # direct comparison would fall into all.equal's vacuous absolute mode for the
  # small-variance measures); SE and confidence limits are pinned at 1e-8, which
  # both derivative implementations clear with margin (rounding only).
  ref <- load_fixture("aft_predictions_function")

  for (i in seq_len(nrow(ref$scenarios))) {
    s <- ref$scenarios[i, ]
    dist <- s$distribution
    measure <- s$measure
    theta <- ref$models[[dist]]$theta
    covariance <- as.matrix(ref$models[[dist]]$covariance)
    X <- ref$scenarios$X[[i]]
    times <- ref$scenarios$times[[i]]
    alpha <- s$alpha

    result <- aft_predictions_function(
      X = X,
      times = times,
      theta = theta,
      covariance = covariance,
      distribution = dist,
      measure = measure,
      alpha = alpha,
      deriv_method = "exact"
    )

    lbl <- paste0(dist, "/", measure, "/", s$pattern, "/alpha=", alpha)

    expect_equal(
      result$predicted,
      ref$scenarios$predicted[[i]],
      tolerance = 1e-6,
      label = paste0(lbl, ": predicted")
    )
    expect_equal(
      sqrt(result$variance),
      sqrt(ref$scenarios$variance[[i]]),
      tolerance = 1e-8,
      label = paste0(lbl, ": se")
    )
    expect_equal(
      result$lower,
      ref$scenarios$lower[[i]],
      tolerance = 1e-8,
      label = paste0(lbl, ": lower")
    )
    expect_equal(
      result$upper,
      ref$scenarios$upper[[i]],
      tolerance = 1e-8,
      label = paste0(lbl, ": upper")
    )
    expect_true(
      all(result$variance > 0),
      label = paste0(lbl, ": all variances strictly positive")
    )
  }
})

test_that("aft_predictions_function returns the expected data frame structure", {
  ref <- load_fixture("aft_predictions_function")
  theta <- ref$models[["weibull"]]$theta
  covariance <- as.matrix(ref$models[["weibull"]]$covariance)
  times <- c(50, 100, 150, 200)

  result <- aft_predictions_function(
    X = matrix(c(1, 0), nrow = 1),
    times = times,
    theta = theta,
    covariance = covariance,
    distribution = "weibull",
    measure = "survival"
  )

  expect_true(is.data.frame(result))
  expect_equal(nrow(result), length(times))
  expect_named(result, c("time", "predicted", "variance", "lower", "upper"))
})

test_that("aft_predictions_function point-wise CI brackets the prediction", {
  ref <- load_fixture("aft_predictions_function")
  theta <- ref$models[["log-normal"]]$theta
  covariance <- as.matrix(ref$models[["log-normal"]]$covariance)

  result <- aft_predictions_function(
    X = matrix(c(1, 1), nrow = 1),
    times = c(50, 100, 150, 200),
    theta = theta,
    covariance = covariance,
    distribution = "log-normal",
    measure = "risk"
  )

  expect_true(all(result$lower <= result$predicted))
  expect_true(all(result$upper >= result$predicted))
  expect_true(all(result$variance >= 0))
})

test_that("aft_predictions_function widens the interval with a smaller alpha", {
  ref <- load_fixture("aft_predictions_function")
  theta <- ref$models[["weibull"]]$theta
  covariance <- as.matrix(ref$models[["weibull"]]$covariance)
  args <- list(
    X = matrix(c(1, 0), nrow = 1),
    times = c(50, 100, 150, 200),
    theta = theta,
    covariance = covariance,
    distribution = "weibull",
    measure = "risk"
  )

  ci_95 <- do.call(aft_predictions_function, c(args, list(alpha = 0.05)))
  ci_99 <- do.call(aft_predictions_function, c(args, list(alpha = 0.01)))

  expect_true(all((ci_99$upper - ci_99$lower) > (ci_95$upper - ci_95$lower)))
})

test_that("aft_predictions_function errors on multiple covariate patterns", {
  ref <- load_fixture("aft_predictions_function")
  theta <- ref$models[["weibull"]]$theta
  covariance <- as.matrix(ref$models[["weibull"]]$covariance)

  # Contract: reject more than one covariate pattern, and the
  # message must name the row/pattern constraint (so this does not pass
  # vacuously on an object-not-found error before implementation).
  expect_error(
    aft_predictions_function(
      X = matrix(c(1, 0, 1, 1), nrow = 2, byrow = TRUE),
      times = c(50, 100),
      theta = theta,
      covariance = covariance,
      distribution = "weibull"
    ),
    "row|pattern|single"
  )
})

test_that("aft_predictions_function errors on invalid alpha", {
  ref <- load_fixture("aft_predictions_function")
  theta <- ref$models[["weibull"]]$theta
  covariance <- as.matrix(ref$models[["weibull"]]$covariance)

  expect_error(
    aft_predictions_function(
      X = matrix(c(1, 0), nrow = 1),
      times = 50,
      theta = theta,
      covariance = covariance,
      distribution = "weibull",
      alpha = 0
    ),
    "alpha"
  )
  expect_error(
    aft_predictions_function(
      X = matrix(c(1, 0), nrow = 1),
      times = 50,
      theta = theta,
      covariance = covariance,
      distribution = "weibull",
      alpha = 1
    ),
    "alpha"
  )
})

test_that("aft_predictions_function handles a length-one times vector", {
  # R improvement over Python, which raises on a scalar/length-one `times`.
  # A single-time call must equal the matching row of a multi-time call.
  ref <- load_fixture("aft_predictions_function")
  theta <- ref$models[["weibull"]]$theta
  covariance <- as.matrix(ref$models[["weibull"]]$covariance)
  args <- list(
    X = matrix(c(1, 0), nrow = 1),
    theta = theta,
    covariance = covariance,
    distribution = "weibull",
    measure = "risk"
  )

  many <- do.call(
    aft_predictions_function,
    c(args, list(times = c(50, 100, 150, 200)))
  )
  one <- do.call(aft_predictions_function, c(args, list(times = 100)))

  expect_equal(nrow(one), 1)
  expect_named(one, c("time", "predicted", "variance", "lower", "upper"))
  expect_equal(one[1, ], many[many$time == 100, ], ignore_attr = TRUE)
})

# plogit_predict tests -------------------------------------------------------

test_that("plogit_predict returns correct shape with default S", {
  set.seed(42)
  n <- 50
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  # Generate discrete survival data
  max_time <- 5
  y <- sample(1:max_time, n, replace = TRUE)
  delta <- rbinom(n, 1, 0.6)

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  # Fit the model
  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  result <- plogit_predict(m@theta, time = y, event = delta, X = X)

  # Should be K-by-n matrix
  expect_true(is.matrix(result))
  expect_equal(nrow(result), k)
  expect_equal(ncol(result), n)
})

test_that("plogit_predict survival is between 0 and 1", {
  set.seed(123)
  n <- 100
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  # Generate discrete survival data
  max_time <- 6
  hazard_prob <- inverse_logit(-3 + 0.5 * x)
  y <- rep(NA_real_, n)
  delta <- rep(0, n)
  for (i in seq_len(n)) {
    for (k_t in seq_len(max_time)) {
      if (runif(1) < hazard_prob[i]) {
        y[i] <- k_t
        delta[i] <- 1
        break
      }
    }
    if (is.na(y[i])) {
      y[i] <- max_time
      delta[i] <- 0
    }
  }

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  result <- plogit_predict(m@theta, time = y, event = delta, X = X)

  # Survival should be in [0, 1]
  expect_true(all(result >= 0 & result <= 1))
})

test_that("plogit_predict survival decreases over time", {
  set.seed(456)
  n <- 100
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 8
  hazard_prob <- inverse_logit(-3 + 0.3 * x)
  y <- rep(NA_real_, n)
  delta <- rep(0, n)
  for (i in seq_len(n)) {
    for (k_t in seq_len(max_time)) {
      if (runif(1) < hazard_prob[i]) {
        y[i] <- k_t
        delta[i] <- 1
        break
      }
    }
    if (is.na(y[i])) {
      y[i] <- max_time
      delta[i] <- 0
    }
  }

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  result <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "survival"
  )

  # For each individual, survival should be non-increasing
  for (j in seq_len(ncol(result))) {
    expect_true(all(diff(result[, j]) <= 1e-10))
  }
})

test_that("plogit_predict risk equals 1 - survival", {
  set.seed(789)
  n <- 50
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 5
  y <- sample(1:max_time, n, replace = TRUE)
  delta <- rbinom(n, 1, 0.6)

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  surv <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "survival"
  )
  risk <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "risk"
  )

  expect_equal(risk, 1 - surv)
})

test_that("plogit_predict cumulative_hazard equals -log(survival)", {
  set.seed(101)
  n <- 50
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 5
  y <- sample(1:max_time, n, replace = TRUE)
  delta <- rbinom(n, 1, 0.6)

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  surv <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "survival"
  )
  chaz <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "cumulative_hazard"
  )

  expect_equal(chaz, -log(surv))
})

test_that("plogit_predict with times_to_predict subsets correctly", {
  set.seed(202)
  n <- 100
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 8
  hazard_prob <- inverse_logit(-3 + 0.3 * x)
  y <- rep(NA_real_, n)
  delta <- rep(0, n)
  for (i in seq_len(n)) {
    for (k_t in seq_len(max_time)) {
      if (runif(1) < hazard_prob[i]) {
        y[i] <- k_t
        delta[i] <- 1
        break
      }
    }
    if (is.na(y[i])) {
      y[i] <- max_time
      delta[i] <- 0
    }
  }

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  # Predict at specific time points
  pred_times <- c(1, 3, 5)
  result <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    times_to_predict = pred_times
  )

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 3)
  expect_equal(ncol(result), n)
})

test_that("plogit_predict at time 0 returns baseline", {
  set.seed(303)
  n <- 50
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 5
  y <- sample(1:max_time, n, replace = TRUE)
  delta <- rbinom(n, 1, 0.6)

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  # At time 0, survival should be 1 for all individuals
  result <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    times_to_predict = c(0),
    measure = "survival"
  )
  expect_equal(as.numeric(result), rep(1, n))
})

test_that("plogit_predict errors beyond max observed time", {
  set.seed(404)
  n <- 50
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 5
  y <- sample(1:max_time, n, replace = TRUE)
  delta <- rbinom(n, 1, 0.6)

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  expect_error(
    plogit_predict(
      m@theta,
      time = y,
      event = delta,
      X = X,
      times_to_predict = c(100)
    ),
    "maximum observed time"
  )
})

test_that("plogit_predict works with custom S matrix", {
  set.seed(606)
  n <- 200
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 8
  y <- rep(NA_real_, n)
  delta <- rep(0, n)
  for (i in seq_len(n)) {
    for (k_t in seq_len(max_time)) {
      h <- inverse_logit(-4 + 0.3 * x[i] + 0.1 * k_t)
      if (runif(1) < h) {
        y[i] <- k_t
        delta[i] <- 1
        break
      }
    }
    if (is.na(y[i])) {
      y[i] <- max_time
      delta[i] <- 0
    }
  }

  # Gompertz-like S: intercept + linear time
  t_steps <- seq_len(max_time)
  S_mat <- cbind(1, t_steps)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta, S = S_mat)
  }
  inits <- c(0, -4, 0.1)
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  result <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    S = S_mat,
    measure = "survival"
  )

  expect_true(is.matrix(result))
  expect_equal(nrow(result), max_time)
  expect_equal(ncol(result), n)
  # Survival should be in [0, 1]
  expect_true(all(result >= 0 & result <= 1))
})

test_that("plogit_predict density equals hazard * survival", {
  set.seed(505)
  n <- 50
  x <- rbinom(n, 1, 0.5)
  X <- cbind(x)

  max_time <- 5
  y <- sample(1:max_time, n, replace = TRUE)
  delta <- rbinom(n, 1, 0.6)

  unique_event_times <- sort(unique(y[delta == 1]))
  k <- length(unique_event_times)

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = y, event = delta)
  }
  inits <- c(0, -3, rep(0, k - 1))
  m <- MEstimator(stacked_equations = psi, init = inits)
  m <- estimate(m, solver = "nleqslv")

  surv <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "survival"
  )
  haz <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "hazard"
  )
  dens <- plogit_predict(
    m@theta,
    time = y,
    event = delta,
    X = X,
    measure = "density"
  )

  expect_equal(dens, haz * surv)
})

# ---- plogit_predict() and a supplied time design matrix ----------------------
#
# A supplied `S` models time parametrically over the unit-time intervals from one
# to the maximum observed time. That grid is the function's to build, and the two
# arguments that describe it have to agree with it rather than replace it:
# `nrow(S)` is how many steps it has, and `unique_times`, when supplied, names
# them.
#
# Neither is honored in place of the built grid. `unique_times` is not, because
# the grid also bins the person-periods `ee_plogit()` solves on, so a predictor
# that accepted a different one would answer on a grid the coefficients were
# never fitted to. A grid `ee_plogit()` would reject is therefore not a grid
# predictions come back from, and both surfaces validate the same way: a
# `unique_times` equal to the built grid is accepted and changes nothing, and one
# that differs from it is an error rather than a silent substitution.
#
# `nrow(S)` is not honored either, and getting it wrong is the quieter fault. The
# K-vector of time contributions is added to the K-by-n matrix of covariate
# contributions, and R recycles it down the whole matrix in column-major order.
# Nothing is raised unless the two lengths fail to divide, and K times n is a
# generous multiple, so the usual outcome is a well-formed matrix of the wrong
# numbers. Two shapes of wrongness follow, and both appear below:
#
#   * When the rows of `S` do not divide K, the recycling phase advances from
#     one column to the next, so two people with identical covariate values come
#     back with different predicted curves.
#   * When they do divide it, every column recycles in the same phase, so the
#     first rows agree with the grid `S` describes and the rows past it are time
#     steps `S` never described at all.
#
# `ee_plogit()` already refuses a mismatched `nrow(S)`. These are the same check
# on the prediction side, worded the same way.

# Eight unit-time intervals, an intercept-and-linear-time `S`, and one binary
# covariate. The first two people share a covariate value, so any disagreement
# between their predicted curves comes from the time grid and nothing else.
#
# Every test below wants the same fit, and building it costs a solve, so it is
# built at the first call and kept. The seed is set inside the builder and no
# test writes to what it returns, so the fixture is the same object whichever
# test asked for it first and whichever of them run.
plogit_s_cache <- new.env(parent = emptyenv())

plogit_s_fixture <- function() {
  if (is.null(plogit_s_cache$fixture)) {
    plogit_s_cache$fixture <- build_plogit_s_fixture()
  }
  plogit_s_cache$fixture
}

build_plogit_s_fixture <- function() {
  set.seed(606)
  n <- 60
  x <- rbinom(n, 1, 0.5)
  max_time <- 8
  time <- rep(NA_real_, n)
  event <- rep(0, n)
  for (i in seq_len(n)) {
    for (k in seq_len(max_time)) {
      if (runif(1) < inverse_logit(-4 + 0.3 * x[i] + 0.1 * k)) {
        time[i] <- k
        event[i] <- 1
        break
      }
    }
    if (is.na(time[i])) {
      time[i] <- max_time
      event[i] <- 0
    }
  }

  X <- cbind(x)
  S <- cbind(1, seq_len(max_time))
  psi <- function(theta) {
    ee_plogit(theta, X = X, time = time, event = event, S = S)
  }
  m <- estimate(
    MEstimator(stacked_equations = psi, init = c(0, -4, 0.1)),
    solver = "nleqslv"
  )

  list(theta = coef(m), time = time, event = event, X = X, S = S)
}

# The survival matrix that a time design matrix and a covariate design matrix
# imply, written straight from the definition: the hazard at each of the rows of
# `S` for each of the people, then the running product of its complement. This
# is the grid the predictions are checked against, computed without going
# through the function under test.
plogit_survival_reference <- function(theta, X, S) {
  beta_x <- theta[seq_len(ncol(X))]
  beta_s <- theta[(ncol(X) + 1):length(theta)]
  hazard <- inverse_logit(outer(
    as.numeric(S %*% beta_s),
    as.numeric(X %*% beta_x),
    `+`
  ))
  apply(1 - hazard, 2, cumprod)
}

test_that("plogit_predict() aborts on an S with too few rows for the grid", {
  f <- plogit_s_fixture()

  # Three rows against the eight unit-time intervals the fit spans. Three does
  # not divide eight, so the recycling advances a phase per column and people
  # who share a covariate value stop sharing a curve.
  S_short <- cbind(1, c(1, 2, 3))

  expect_error(
    plogit_predict(
      f$theta,
      time = f$time,
      event = f$event,
      X = f$X,
      S = S_short
    ),
    "Dimension mismatch"
  )
})

test_that("plogit_predict() aborts on an S whose rows divide the grid", {
  f <- plogit_s_fixture()

  # Four rows against eight intervals. Four divides eight, so every column
  # recycles in the same phase and the result is a well-formed eight-row matrix
  # whose last four rows are time steps `S` never described.
  S_half <- cbind(1, c(1, 2, 3, 4))

  expect_error(
    plogit_predict(
      f$theta,
      time = f$time,
      event = f$event,
      X = f$X,
      S = S_half
    ),
    "Dimension mismatch"
  )
})

test_that("the grid mismatch abort names both counts it compared", {
  f <- plogit_s_fixture()

  # The two tests above pin which shapes are refused. This one pins what the
  # refusal says, once, for the wording both of them reach: a reader has to be
  # told which two numbers failed to match, since the remedy is to change one of
  # them.
  expect_snapshot(
    plogit_predict(
      f$theta,
      time = f$time,
      event = f$event,
      X = f$X,
      S = cbind(1, c(1, 2, 3))
    ),
    error = TRUE
  )
})

test_that("plogit_predict() aborts on a unique_times that is not the grid", {
  f <- plogit_s_fixture()

  # Every other unit time. This names four steps where the grid under `S` has
  # eight, so it describes a coarser grid than the one the coefficients were
  # fitted to.
  expect_error(
    plogit_predict(
      f$theta,
      time = f$time,
      event = f$event,
      X = f$X,
      S = f$S,
      unique_times = c(2, 4, 6, 8)
    ),
    "unique_times"
  )

  # The right number of steps at the wrong times. The length agreeing with
  # `nrow(S)` is not enough, because it is the times themselves that the
  # person-periods were binned on.
  expect_error(
    plogit_predict(
      f$theta,
      time = f$time,
      event = f$event,
      X = f$X,
      S = f$S,
      unique_times = 2:9
    ),
    "unique_times"
  )
})

test_that("plogit_predict() accepts a unique_times equal to the grid", {
  f <- plogit_s_fixture()

  # Naming the grid the function would have built is agreement, not a request,
  # so it is accepted and the predictions are the ones that come back without
  # it, to the last bit.
  omitted <- plogit_predict(
    f$theta,
    time = f$time,
    event = f$event,
    X = f$X,
    S = f$S
  )
  supplied <- plogit_predict(
    f$theta,
    time = f$time,
    event = f$event,
    X = f$X,
    S = f$S,
    unique_times = seq_len(max(f$time))
  )

  expect_identical(supplied, omitted)
})

test_that("plogit_predict() keeps the default grid when S spans it", {
  f <- plogit_s_fixture()

  result <- plogit_predict(
    f$theta,
    time = f$time,
    event = f$event,
    X = f$X,
    S = f$S
  )

  expect_identical(dim(result), c(nrow(f$S), nrow(f$X)))
  expect_equal(result, plogit_survival_reference(f$theta, f$X, f$S))

  # Two people with the same covariate value have the same predicted curve,
  # which is what a recycled time grid takes away.
  same <- which(f$X[, 1] == f$X[1, 1])[1:2]
  expect_equal(result[, same[1]], result[, same[2]])
})

test_that("plogit_predict() truncates a fractional maximum time", {
  f <- plogit_s_fixture()

  # The default grid under `S` is the unit-time intervals from one to the
  # maximum observed time. A maximum falling between two whole times names no
  # further whole interval, so the grid stops at the last one, which is the grid
  # ee_plogit() solved the coefficients on.
  time_fractional <- f$time
  time_fractional[which.max(time_fractional)] <- 8.5

  result <- plogit_predict(
    f$theta,
    time = time_fractional,
    event = f$event,
    X = f$X,
    S = f$S
  )

  expect_identical(dim(result), c(nrow(f$S), nrow(f$X)))
  expect_equal(
    result,
    plogit_predict(
      f$theta,
      time = f$time,
      event = f$event,
      X = f$X,
      S = f$S
    )
  )
})

test_that("plogit_predict() aborts on an S sized past a truncated maximum", {
  f <- plogit_s_fixture()
  time_fractional <- f$time
  time_fractional[which.max(time_fractional)] <- 8.5

  # Nine rows for a maximum of 8.5, which spans eight whole intervals. The
  # ninth row describes a step the grid does not reach.
  S_long <- cbind(1, seq_len(9))

  expect_error(
    plogit_predict(
      f$theta,
      time = time_fractional,
      event = f$event,
      X = f$X,
      S = S_long
    ),
    "Dimension mismatch"
  )
})

# ---- consistent time/event argument names -----------------------------------
#
# See the header in test-ee-survival.R for the full naming contract. These
# tests enforce that plogit_predict uses
#
#   plogit_predict(theta, time, event, X, S, times_to_predict, measure,
#                  unique_times)
#
# so that `time` and `event` match ee_plogit and the other survival functions.
# The prediction-grid argument `times_to_predict` is a separate concept and is
# left unchanged. The previous signature named these arguments `t` and `delta`,
# and the rejection test below asserts that those names no longer exist:
#
#   plogit_predict(theta, t, delta, X, S, times_to_predict, measure,
#                  unique_times)
#
# The plogit_predict fixture pins the ee_plogit -> plogit_predict pipeline end
# to end with the Python semantics (t = observed time, delta = event). It was
# generated by generate_plogit_predict_fixture() in
# fixtures/generate_all_remaining_fixtures.py, which fits ee_plogit on the
# breast cancer data with a Gompertz-like time specification and records the
# predicted risk at several interior times.

test_that("plogit_predict accepts time/event and matches Python fixture", {
  ref <- load_fixture("plogit_predict")
  X <- ref$X
  S <- ref$S

  result <- plogit_predict(
    ref$theta,
    time = ref$t,
    event = ref$delta,
    X = X,
    S = S,
    times_to_predict = ref$times_to_predict,
    measure = ref$measure
  )

  expect_equal(result, as.matrix(ref$predictions), tolerance = 1e-6)
})

test_that("plogit_predict rejects the old t/delta argument names", {
  ref <- load_fixture("plogit_predict")

  # `t` was the observed time and `delta` the event indicator; after the
  # rename neither name exists.
  expect_error(
    plogit_predict(
      ref$theta,
      t = ref$t,
      delta = ref$delta,
      X = ref$X,
      S = ref$S,
      times_to_predict = ref$times_to_predict,
      measure = ref$measure
    )
  )
})

test_that("ee_plogit + plogit_predict with time/event agree end to end", {
  # Fit with ee_plogit using time=/event=, then predict with plogit_predict
  # using the SAME named data. This is the cross-function consistency check:
  # both functions must share one meaning of `time` and `event`, and the
  # result must reproduce the Python reference.
  ref <- load_fixture("plogit_predict")
  X <- ref$X
  S <- ref$S

  psi <- function(theta) {
    ee_plogit(theta, X = X, time = ref$t, event = ref$delta, S = S)
  }
  m <- MEstimator(stacked_equations = psi, init = ref$init)
  m <- estimate(m)

  expect_equal(unname(m@theta), ref$theta, tolerance = 1e-4)

  result <- plogit_predict(
    m@theta,
    time = ref$t,
    event = ref$delta,
    X = X,
    S = S,
    times_to_predict = ref$times_to_predict,
    measure = ref$measure
  )

  expect_equal(result, as.matrix(ref$predictions), tolerance = 1e-4)
})


# plogit_predict single-event-time tests ------------------------
#
# With a single unique event time (K = 1) the cumulative-product step
# apply(1 - y_pred, 2, cumprod) collapses to a bare numeric vector: each
# column's cumprod has length one. plogit_predict then returned that vector
# (violating the documented "K-by-n matrix" contract), and the
# times_to_predict subset path crashed on prediction_matrix[idx, ] with
# "incorrect number of dimensions". Python returns shape (1, n) with the same
# values. Reshaping the cumulative product back to n_time_steps-by-n restores
# the matrix contract for K = 1 and is a no-op for K > 1. Both scenarios below
# construct theta and data directly, so plogit_predict is exercised as the pure
# prediction function it is, independent of model fitting.

test_that("plogit_predict keeps the K-by-n matrix contract with one event time", {
  # One unique event time: every event occurs at time 2.
  x <- c(0, 1, 0, 1, 0)
  X <- cbind(x)
  time <- c(2, 2, 3, 2, 4)
  event <- c(1, 1, 0, 1, 0)
  n <- length(x)
  # beta_x (one covariate) followed by beta_s (single time intercept, K = 1).
  theta <- c(0.4, -1.5)

  # Guard: the scenario really does have a single unique event time.
  expect_equal(length(sort(unique(time[event == 1]))), 1)

  result <- plogit_predict(theta, time = time, event = event, X = X)

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 1)
  expect_equal(ncol(result), n)

  # Values equal the hand-computed single-time survival S = 1 - h, with
  # h = inverse_logit(x * beta_x + beta_s).
  h <- inverse_logit(x * theta[1] + theta[2])
  expect_equal(as.numeric(result), 1 - h, tolerance = 1e-10)
})

test_that("plogit_predict times_to_predict works with one event time", {
  x <- c(0, 1, 0, 1, 0)
  X <- cbind(x)
  time <- c(2, 2, 3, 2, 4)
  event <- c(1, 1, 0, 1, 0)
  n <- length(x)
  theta <- c(0.4, -1.5)

  # Before the fix this crashed with "incorrect number of dimensions" because
  # prediction_matrix was a bare vector, so prediction_matrix[idx, ] failed.
  result <- plogit_predict(
    theta,
    time = time,
    event = event,
    X = X,
    times_to_predict = c(0, 2)
  )

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 2)
  expect_equal(ncol(result), n)

  # Time 0 is baseline survival 1; time 2 is the single event time.
  expect_equal(as.numeric(result[1, ]), rep(1, n), tolerance = 1e-10)
  h <- inverse_logit(x * theta[1] + theta[2])
  expect_equal(as.numeric(result[2, ]), 1 - h, tolerance = 1e-10)
})

# The t reference for a fit with degrees of freedom ----------------------------

test_that("wald_band() uses the t quantile when it is given a df", {
  estimate <- c(1, 2)
  se <- c(0.5, 1)
  t_band <- wald_band(estimate, se, 0.05, df = 3)
  expect_equal(t_band$lower, estimate - stats::qt(0.975, df = 3) * se)
  expect_equal(t_band$upper, estimate + stats::qt(0.975, df = 3) * se)

  z_band <- wald_band(estimate, se, 0.05)
  expect_identical(
    z_band,
    list(
      lower = estimate - stats::qnorm(0.975) * se,
      upper = estimate + stats::qnorm(0.975) * se
    )
  )
  expect_identical(wald_band(estimate, se, 0.05, df = NULL), z_band)
})

test_that("the prediction helpers pass df to their intervals", {
  half_width_ratio <- function(with_df, without_df) {
    unname(
      (with_df$upper - with_df$lower) /
        (without_df$upper - without_df$lower)
    )
  }
  expected_ratio <- stats::qt(0.975, df = 3) / stats::qnorm(0.975)

  X <- cbind(1, c(-1, 0, 1))
  theta <- c(1, 0.5)
  covariance <- matrix(c(0.04, 0.01, 0.01, 0.09), nrow = 2)
  expect_equal(
    half_width_ratio(
      regression_predictions(X, theta, covariance, df = 3),
      regression_predictions(X, theta, covariance)
    ),
    rep(expected_ratio, 3),
    tolerance = 1e-10
  )

  surv_theta <- c(0.2, 1.3)
  surv_cov <- diag(c(0.001, 0.01))
  expect_equal(
    half_width_ratio(
      survival_predictions(c(1, 2), surv_theta, surv_cov, "weibull", df = 3),
      survival_predictions(c(1, 2), surv_theta, surv_cov, "weibull")
    ),
    rep(expected_ratio, 2),
    tolerance = 1e-10
  )

  aft_theta <- c(1, 0.5, 0)
  aft_cov <- diag(c(0.01, 0.01, 0.005))
  aft_X <- matrix(c(1, 1), nrow = 1)
  expect_equal(
    half_width_ratio(
      aft_predictions_function(
        aft_X,
        c(1, 2),
        aft_theta,
        aft_cov,
        "weibull",
        df = 3
      ),
      aft_predictions_function(aft_X, c(1, 2), aft_theta, aft_cov, "weibull")
    ),
    rep(expected_ratio, 2),
    tolerance = 1e-10
  )
})
