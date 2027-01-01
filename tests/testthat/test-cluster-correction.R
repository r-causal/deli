# Tests for the CR1 small-sample correction of clustered fits
#
# aggregate_efuncs() sums unit-level contributions within clusters, so the fit
# sees G columns rather than n. The correction a clustered fit takes by default
# is CR1, the convention of `sandwich::vcovCL(type = "HC1")` (with its default
# `cadjust = TRUE`) and of Stata: the meat is rescaled by
#   G / (G - 1) * (n - 1) / (n - p),
# with G the number of clusters, n the number of units before aggregation, and
# p the number of parameters. Inference then refers to the t-distribution with
# G - 1 degrees of freedom. An unclustered fit is untouched by the default.

clustered_logistic_data <- function() {
  set.seed(20261226)
  n_clusters <- 30
  sizes <- sample(3:9, n_clusters, replace = TRUE)
  cl <- rep(seq_len(n_clusters), sizes)
  n <- length(cl)
  u <- stats::rnorm(n_clusters, sd = 0.8)[cl]
  x <- stats::rnorm(n) + 0.5 * u
  y <- stats::rbinom(n, 1, 1 / (1 + exp(-(-0.3 + 0.6 * x + u))))
  data.frame(y = y, x = x, cl = cl)
}

clustered_logistic_psi <- function(d) {
  X <- cbind(1, d$x)
  function(theta) {
    aggregate_efuncs(
      ee_regression(theta, X = X, y = d$y, model = "logistic"),
      group = d$cl
    )
  }
}

fit_clustered_logistic <- function(...) {
  d <- clustered_logistic_data()
  m_estimate(
    stacked_equations = clustered_logistic_psi(d),
    init = c(0, 0),
    deriv_method = "exact",
    ...
  )
}

tight_glm <- function(formula, data) {
  stats::glm(
    formula,
    family = stats::binomial(),
    data = data,
    control = stats::glm.control(epsilon = 1e-14, maxit = 100)
  )
}

cr1_factor <- function(n_clusters, n_units, n_params) {
  n_clusters / (n_clusters - 1) * (n_units - 1) / (n_units - n_params)
}

# ---- agreement with sandwich::vcovCL() ---------------------------------------

test_that("the default clustered fit matches vcovCL(type = 'HC1')", {
  skip_if_not_installed("sandwich")
  d <- clustered_logistic_data()
  fit <- fit_clustered_logistic()
  ref <- tight_glm(y ~ x, d)

  expected <- sandwich::vcovCL(ref, cluster = d$cl, type = "HC1")

  expect_equal(unname(coef(fit)), unname(stats::coef(ref)), tolerance = 1e-10)
  expect_equal(unname(vcov(fit)), unname(expected), tolerance = 1e-8)
  expect_equal(fit@applied_correction, "CR1")
})

test_that("finite_correction = 'none' reproduces the uncorrected cluster sandwich", {
  skip_if_not_installed("sandwich")
  d <- clustered_logistic_data()
  fit <- fit_clustered_logistic(finite_correction = "none")
  ref <- tight_glm(y ~ x, d)

  expected <- sandwich::vcovCL(
    ref,
    cluster = d$cl,
    type = "HC0",
    cadjust = FALSE
  )

  expect_equal(unname(vcov(fit)), unname(expected), tolerance = 1e-8)
  expect_null(fit@applied_correction)
})

test_that("'none' leaves the meat exactly as the estimating functions give it", {
  d <- clustered_logistic_data()
  psi <- clustered_logistic_psi(d)
  fit <- fit_clustered_logistic(finite_correction = "none")

  evald <- psi(coef(fit))
  expected <- tcrossprod(unname(evald)) / ncol(evald)

  expect_identical(unname(fit@meat), expected)
})

test_that("CR1 rescales the uncorrected sandwich by the CR1 factor", {
  d <- clustered_logistic_data()
  cr1 <- fit_clustered_logistic()
  none <- fit_clustered_logistic(finite_correction = "none")

  factor <- cr1_factor(length(unique(d$cl)), nrow(d), 2)

  expect_identical(cr1@bread, none@bread)
  expect_equal(cr1@meat, none@meat * factor, tolerance = 1e-14)
  expect_equal(cr1@variance, none@variance * factor, tolerance = 1e-14)
})

test_that("an explicit 'CR1' gives the same fit as the default", {
  default <- fit_clustered_logistic()
  explicit <- fit_clustered_logistic(finite_correction = "CR1")
  lower <- fit_clustered_logistic(finite_correction = "cr1")

  expect_identical(explicit@variance, default@variance)
  expect_identical(lower@variance, default@variance)
  expect_identical(explicit@applied_correction, "CR1")
  expect_identical(lower@applied_correction, "CR1")
})

# ---- more parameters than clusters -------------------------------------------

fixed_effect_data <- function() {
  set.seed(77)
  n_clusters <- 4
  cl <- rep(seq_len(n_clusters), each = 50)
  n <- length(cl)
  u <- c(-0.5, 0, 0.4, 0.8)[cl]
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  y <- stats::rbinom(n, 1, 1 / (1 + exp(-(u + 0.7 * x1 - 0.4 * x2))))
  data.frame(y = y, x1 = x1, x2 = x2, cl = cl)
}

fit_fixed_effect <- function(..., init = NULL) {
  d <- fixed_effect_data()
  X <- cbind(stats::model.matrix(~ 0 + factor(cl), data = d), d$x1, d$x2)
  if (is.null(init)) {
    init <- rep(0, ncol(X))
  }
  psi <- function(theta) {
    aggregate_efuncs(
      ee_regression(theta, X = X, y = d$y, model = "logistic"),
      group = d$cl
    )
  }
  m_estimate(
    stacked_equations = psi,
    init = init,
    deriv_method = "exact",
    ...
  )
}

test_that("a fixed-effect fit with more parameters than clusters does not error", {
  # Four cluster intercepts and two slopes: p = 6 against G = 4. The HC1
  # factor G / (G - p) has no meaning here, and CR1 is defined whenever there
  # are more units than parameters.
  expect_no_error(fit <- fit_fixed_effect())

  expect_equal(fit@n_obs, 4L)
  expect_equal(fit@n_params, 6L)
  expect_equal(fit@applied_correction, "CR1")
  expect_true(all(is.finite(vcov(fit))))
  expect_true(all(diag(vcov(fit)) > 0))
  expect_true(all(is.finite(confint(fit))))
  expect_true(all(is.finite(p_values(fit))))
})

test_that("the fixed-effect fit matches vcovCL(type = 'HC1')", {
  skip_if_not_installed("sandwich")
  d <- fixed_effect_data()
  ref <- tight_glm(y ~ 0 + factor(cl) + x1 + x2, d)
  # From zero the solve stops about 3e-8 (relative) short of the root glm()
  # reaches, which moves the variance by about 1e-7. Starting at that root
  # leaves the comparison to the variance alone, which then agrees to about
  # 2e-13.
  fit <- fit_fixed_effect(init = unname(stats::coef(ref)))

  expected <- sandwich::vcovCL(ref, cluster = d$cl, type = "HC1")

  expect_equal(unname(coef(fit)), unname(stats::coef(ref)), tolerance = 1e-10)
  expect_equal(unname(vcov(fit)), unname(expected), tolerance = 1e-10)
})

test_that("HC1 keeps its existing meaning and its error on a clustered fit", {
  # HC1 reads the columns it is handed as the observations, so after
  # aggregation it rescales by G / (G - p) and refuses p >= G, as it always has.
  d <- clustered_logistic_data()
  hc1 <- fit_clustered_logistic(finite_correction = "HC1")
  none <- fit_clustered_logistic(finite_correction = "none")
  n_clusters <- length(unique(d$cl))

  expect_equal(
    hc1@variance,
    none@variance * n_clusters / (n_clusters - 2),
    tolerance = 1e-14
  )
  expect_equal(hc1@applied_correction, "HC1")

  expect_error(
    fit_fixed_effect(finite_correction = "HC1"),
    "HC1 correction cannot be applied"
  )
})

# ---- when CR1 is undefined ---------------------------------------------------

test_that("CR1 refuses a fit with no more units than parameters", {
  # Two units in two clusters, with a mean and a variance: n = p = 2.
  y <- c(1, 2)
  psi <- function(theta) {
    aggregate_efuncs(ee_mean_variance(theta, y = y), group = c(1, 2))
  }

  expect_error(
    m_estimate(stacked_equations = psi, init = c(0, 1)),
    class = "deli_finite_correction_undefined"
  )
  expect_error(
    m_estimate(stacked_equations = psi, init = c(0, 1)),
    "none"
  )
  expect_no_error(
    m_estimate(
      stacked_equations = psi,
      init = c(0, 1),
      finite_correction = "none"
    )
  )
})

test_that("CR1 refuses a GMM fit and compute_sandwich() where it is undefined", {
  # The refusal is the same on every path that applies the correction.
  y <- c(1, 2, 4, 5)
  one_cluster <- function(theta) {
    aggregate_efuncs(ee_mean(theta, y = y), group = rep(1, 4))
  }
  y2 <- c(1, 2)
  too_few_units <- function(theta) {
    aggregate_efuncs(ee_mean_variance(theta, y = y2), group = c(1, 2))
  }

  expect_error(
    gmm_estimate(stacked_equations = one_cluster, init = 0),
    class = "deli_finite_correction_undefined"
  )
  expect_error(
    gmm_estimate(stacked_equations = too_few_units, init = c(0, 1)),
    class = "deli_finite_correction_undefined"
  )
  expect_error(
    compute_sandwich(one_cluster, theta = mean(y)),
    class = "deli_finite_correction_undefined"
  )
  expect_error(
    compute_sandwich(too_few_units, theta = c(1.5, 0.25)),
    class = "deli_finite_correction_undefined"
  )
  expect_no_error(
    compute_sandwich(
      one_cluster,
      theta = mean(y),
      finite_correction = "none"
    )
  )
})

test_that("CR1 refuses a fit with a single cluster", {
  y <- c(1, 2, 4, 5)
  psi <- function(theta) {
    aggregate_efuncs(ee_mean(theta, y = y), group = rep(1, 4))
  }

  expect_error(
    m_estimate(stacked_equations = psi, init = 0),
    class = "deli_finite_correction_undefined"
  )
  expect_no_error(
    m_estimate(stacked_equations = psi, init = 0, finite_correction = "none")
  )
})

# ---- unclustered fits ---------------------------------------------------------

unclustered_fit <- function(...) {
  m_estimate(
    mpg ~ wt + hp,
    data = mtcars,
    .ee = ee_regression,
    model = "linear",
    ...
  )
}

test_that("the default leaves an unclustered fit uncorrected", {
  default <- unclustered_fit()
  none <- unclustered_fit(finite_correction = "none")

  expect_null(default@applied_correction)
  expect_null(default@finite_correction)
  expect_identical(default@variance, none@variance)
  expect_identical(default@meat, none@meat)
  expect_identical(confint(default), confint(none))
  expect_identical(p_values(default), p_values(none))

  se <- sqrt(diag(vcov(default)))
  expect_equal(
    unname(confidence_intervals(default)[, "upper"]),
    unname(coef(default) + stats::qnorm(0.975) * se)
  )
})

test_that("an explicit 'CR1' on an unclustered fit equals HC1", {
  # Every unit is its own cluster, so G = n and the CR1 factor
  # n / (n - 1) * (n - 1) / (n - p) is the HC1 factor n / (n - p).
  cr1 <- unclustered_fit(finite_correction = "CR1")
  hc1 <- unclustered_fit(finite_correction = "HC1")

  expect_equal(cr1@variance, hc1@variance, tolerance = 1e-14)
  expect_equal(cr1@applied_correction, "CR1")

  # The reference distributions are the two conventions' own: t(G - 1) here,
  # which is t(n - 1) for G = n, against t(n - p) under HC1.
  se <- sqrt(diag(vcov(cr1)))
  expect_equal(
    unname(confidence_intervals(cr1)[, "upper"]),
    unname(coef(cr1) + stats::qt(0.975, df = 31) * se)
  )
  expect_equal(
    unname(confidence_intervals(hc1)[, "upper"]),
    unname(coef(hc1) + stats::qt(0.975, df = 29) * se),
    tolerance = 1e-12
  )
})

test_that("predict() intervals under CR1 refer to the t-distribution on G - 1 df", {
  # predict() needs a formula fit, which is never aggregated, so CR1 sees each
  # unit as its own cluster: G = n = 32, and t(31) separates the CR1 reference
  # from the t(29) of HC1.
  fit <- unclustered_fit(finite_correction = "CR1")
  pred <- predict(fit, interval = "confidence", se.fit = TRUE)
  q <- stats::qt(0.975, df = nrow(mtcars) - 1)

  expect_equal(
    unname(pred$fit[, "upr"]),
    unname(pred$fit[, "fit"] + q * pred$se.fit)
  )
  expect_equal(
    unname(pred$fit[, "lwr"]),
    unname(pred$fit[, "fit"] - q * pred$se.fit)
  )
})

test_that("'none' is accepted on an unclustered GMM fit", {
  default <- gmm_estimate(
    mpg ~ wt + hp,
    data = mtcars,
    .ee = ee_regression,
    model = "linear"
  )
  none <- gmm_estimate(
    mpg ~ wt + hp,
    data = mtcars,
    .ee = ee_regression,
    model = "linear",
    finite_correction = "none"
  )
  expect_identical(default@variance, none@variance)
  expect_null(none@applied_correction)
})

# ---- reference distribution --------------------------------------------------

test_that("CR1 inference refers to the t-distribution on G - 1 df", {
  d <- clustered_logistic_data()
  fit <- fit_clustered_logistic()
  df <- length(unique(d$cl)) - 1

  theta <- unname(coef(fit))
  se <- unname(sqrt(diag(vcov(fit))))
  z <- theta / se
  q <- stats::qt(0.975, df = df)

  ci <- confidence_intervals(fit)
  expect_equal(unname(ci[, "lower"]), theta - q * se)
  expect_equal(unname(ci[, "upper"]), theta + q * se)
  expect_equal(unname(confint(fit)), unname(ci))
  expect_equal(unname(p_values(fit)), 2 * stats::pt(-abs(z), df = df))

  s <- summary(fit)
  expect_equal(unname(s@ci), unname(ci))
  expect_equal(unname(s@p), 2 * stats::pt(-abs(z), df = df))

  td <- tidy(fit, conf.int = TRUE)
  expect_equal(td$conf.low, theta - q * se)
  expect_equal(td$p.value, 2 * stats::pt(-abs(z), df = df))
})

test_that("CR1 inference stays on G - 1 df when p exceeds G", {
  fit <- fit_fixed_effect()
  theta <- unname(coef(fit))
  se <- unname(sqrt(diag(vcov(fit))))

  expect_equal(
    unname(confidence_intervals(fit)[, "upper"]),
    theta + stats::qt(0.975, df = 3) * se
  )
})

test_that("glance() reports the correction that was applied", {
  expect_equal(glance(fit_clustered_logistic())$finite_correction, "CR1")
  expect_true(is.na(
    glance(fit_clustered_logistic(finite_correction = "none"))$finite_correction
  ))
  expect_true(is.na(glance(unclustered_fit())$finite_correction))
  expect_equal(
    glance(unclustered_fit(finite_correction = "HC1"))$finite_correction,
    "HC1"
  )
})

# ---- residual degrees of freedom ---------------------------------------------
#
# df.residual() reports the degrees of freedom of the t reference the fit's
# intervals and P-values use, so a caller who forms a t interval from it gets
# the one confint() reports. Under CR1 that is G - 1 rather than G - p, which
# would be negative with cluster fixed effects. HC1 refers to t(n - p) and
# reports it. A fit with no correction refers to the normal and keeps the
# observations less the parameters.

test_that("df.residual() under CR1 is the number of clusters less one", {
  d <- clustered_logistic_data()
  fit <- fit_clustered_logistic()

  expect_identical(stats::df.residual(fit), length(unique(d$cl)) - 1L)
  expect_identical(stats::df.residual(fit), as.integer(summary(fit)@df))
})

test_that("df.residual() under CR1 stays positive when p exceeds G", {
  fit <- fit_fixed_effect()

  expect_identical(stats::df.residual(fit), 3L)
  expect_identical(stats::df.residual(fit), as.integer(summary(fit)@df))
})

test_that("df.residual() forms the interval confint() reports under CR1", {
  fit <- fit_clustered_logistic()
  se <- unname(sqrt(diag(vcov(fit))))
  q <- stats::qt(0.975, df = stats::df.residual(fit))

  expect_equal(unname(confint(fit)[, 2]), unname(coef(fit)) + q * se)
})

test_that("df.residual() under HC1 and with no correction is G - p", {
  d <- clustered_logistic_data()
  hc1 <- fit_clustered_logistic(finite_correction = "HC1")
  none <- fit_clustered_logistic(finite_correction = "none")
  expected <- length(unique(d$cl)) - 2L

  expect_identical(stats::df.residual(hc1), expected)
  expect_identical(stats::df.residual(hc1), as.integer(summary(hc1)@df))
  expect_identical(stats::df.residual(none), expected)
})

test_that("df.residual() on an unclustered fit follows the correction", {
  n <- nrow(mtcars)

  expect_identical(stats::df.residual(unclustered_fit()), n - 3L)
  expect_identical(
    stats::df.residual(unclustered_fit(finite_correction = "HC1")),
    n - 3L
  )
  # Every unit is its own cluster, so G - 1 is n - 1.
  expect_identical(
    stats::df.residual(unclustered_fit(finite_correction = "CR1")),
    n - 1L
  )
})

# ---- what carries the clustering through -------------------------------------

test_that("aggregate_efuncs() records the number of units it aggregated", {
  ef <- matrix(1:12, nrow = 2)
  group <- c(1, 1, 2, 2, 3, 3)

  expect_identical(attr(aggregate_efuncs(ef, group), "deli_n_units"), 6L)
  expect_identical(
    attr(aggregate_efuncs(1:6, group), "deli_n_units"),
    6L
  )
})

test_that("a second aggregation keeps the count of the original units", {
  ef <- matrix(1:12, nrow = 2)
  inner <- aggregate_efuncs(ef, c(1, 1, 2, 2, 3, 3))
  outer <- aggregate_efuncs(inner, c(1, 1, 2))

  expect_identical(attr(outer, "deli_n_units"), 6L)
})

test_that("a tangent-carrying aggregation keeps the count on its primal", {
  x <- primal_tangent_array(
    matrix(as.numeric(1:6), nrow = 1),
    matrix(1, nrow = 1, ncol = 6)
  )
  out <- aggregate_efuncs(x, c(1, 1, 2, 2, 3, 3))

  expect_identical(attr(pt_arrays(out)$primal, "deli_n_units"), 6L)
})

test_that("CR1 reaches a fit differentiated by finite differences", {
  exact <- fit_clustered_logistic()
  d <- clustered_logistic_data()
  capprox <- m_estimate(
    stacked_equations = clustered_logistic_psi(d),
    init = c(0, 0)
  )

  expect_equal(capprox@applied_correction, "CR1")
  # The central-difference bread differs from the exact one by its round-off
  # floor; the measured mean relative difference is 6.4e-8 on macOS, about 15
  # times inside the tolerance.
  expect_equal(capprox@variance, exact@variance, tolerance = 1e-6)
})

test_that("CR1 reaches a subset fit, with p the full parameter count", {
  d <- clustered_logistic_data()
  psi <- clustered_logistic_psi(d)
  cr1 <- MEstimator(stacked_equations = psi, init = c(0, 0), subset = 2L) |>
    estimate()
  none <- MEstimator(
    stacked_equations = psi,
    init = c(0, 0),
    subset = 2L,
    finite_correction = "none"
  ) |>
    estimate()

  expect_equal(cr1@applied_correction, "CR1")
  expect_equal(
    cr1@variance,
    none@variance * cr1_factor(length(unique(d$cl)), nrow(d), 2),
    tolerance = 1e-14
  )
})

test_that("CR1 reaches a fit that supplies summed_equations", {
  d <- clustered_logistic_data()
  psi <- clustered_logistic_psi(d)
  summed <- function(theta) rowSums(psi(theta))

  with_sums <- MEstimator(
    stacked_equations = psi,
    init = c(0, 0),
    summed_equations = summed
  ) |>
    estimate()
  without <- MEstimator(stacked_equations = psi, init = c(0, 0)) |>
    estimate()

  expect_equal(with_sums@applied_correction, "CR1")
  expect_equal(with_sums@variance, without@variance, tolerance = 1e-10)
})

test_that("CR1 reaches a GMM fit", {
  d <- clustered_logistic_data()
  psi <- clustered_logistic_psi(d)
  gmm <- gmm_estimate(stacked_equations = psi, init = c(0, 0))
  m <- m_estimate(stacked_equations = psi, init = c(0, 0))

  expect_equal(gmm@applied_correction, "CR1")
  # BFGS and the root finder stop at slightly different points, and the
  # variances differ by that much; the measured mean relative difference is
  # 8.4e-7 on macOS, about 12 times inside the tolerance.
  expect_equal(unname(gmm@variance), unname(m@variance), tolerance = 1e-5)

  se <- unname(sqrt(diag(vcov(gmm))))
  expect_equal(
    unname(confidence_intervals(gmm)[, "upper"]),
    unname(coef(gmm)) + stats::qt(0.975, df = length(unique(d$cl)) - 1) * se
  )
})

test_that("compute_sandwich() applies CR1 to an aggregated return by default", {
  d <- clustered_logistic_data()
  psi <- clustered_logistic_psi(d)
  fit <- fit_clustered_logistic()
  n_clusters <- length(unique(d$cl))

  default <- compute_sandwich(psi, coef(fit), deriv_method = "exact")
  none <- compute_sandwich(
    psi,
    coef(fit),
    deriv_method = "exact",
    finite_correction = "none"
  )

  expect_equal(
    unname(default) / n_clusters,
    unname(vcov(fit)),
    tolerance = 1e-12
  )
  expect_equal(
    unname(default),
    unname(none) * cr1_factor(n_clusters, nrow(d), 2),
    tolerance = 1e-14
  )
})

test_that("compute_sandwich() counts parameters, not equations, under CR1", {
  # Three moment conditions for two parameters: p in the CR1 factor is the
  # number of parameters, as the GMM fit counts it, not the number of rows of
  # the over-identified return.
  set.seed(1)
  n_clusters <- 12
  cl <- rep(seq_len(n_clusters), each = 5)
  n <- length(cl)
  x <- stats::rnorm(n)
  z <- stats::rnorm(n)
  y <- 1 + 0.5 * x + stats::rnorm(n_clusters)[cl] + stats::rnorm(n)
  psi <- function(theta) {
    r <- y - theta[1] - theta[2] * x
    aggregate_efuncs(rbind(r, r * x, r * z), group = cl)
  }
  fit <- gmm_estimate(
    stacked_equations = psi,
    init = c(1, 0.5),
    deriv_method = "exact"
  )
  none <- gmm_estimate(
    stacked_equations = psi,
    init = c(1, 0.5),
    deriv_method = "exact",
    finite_correction = "none"
  )

  # Both sides are built from the same exact bread and meat; the measured
  # difference is zero on macOS, far inside the 1e-10 tolerance.
  expect_equal(
    unname(compute_sandwich(psi, coef(fit), deriv_method = "exact")) /
      n_clusters,
    unname(vcov(fit)),
    tolerance = 1e-10
  )
  expect_equal(
    unname(vcov(fit)),
    unname(vcov(none)) * cr1_factor(n_clusters, n, 2),
    tolerance = 1e-12
  )
})

test_that("a return that loses the attribute is treated as unclustered", {
  # rbind() keeps no attributes, so a stack bound from separately aggregated
  # pieces reaches the fit as an ordinary return and takes no correction.
  # Aggregating the stacked contributions once keeps it.
  d <- clustered_logistic_data()
  X <- cbind(1, d$x)
  psi_split <- function(theta) {
    ef <- ee_regression(theta, X = X, y = d$y, model = "logistic")
    rbind(
      aggregate_efuncs(ef[1, ], group = d$cl),
      aggregate_efuncs(ef[2, ], group = d$cl)
    )
  }
  fit <- m_estimate(stacked_equations = psi_split, init = c(0, 0))

  expect_null(fit@applied_correction)
  expect_equal(
    fit@variance,
    fit_clustered_logistic(finite_correction = "none")@variance,
    tolerance = 1e-6
  )
})

# ---- validation --------------------------------------------------------------

test_that("finite_correction accepts 'none' and 'CR1' and names them when refusing", {
  psi <- function(theta) matrix(c(1, 2, 3) - theta[1], nrow = 1)

  expect_no_error(
    MEstimator(stacked_equations = psi, init = 0, finite_correction = "none")
  )
  expect_no_error(
    MEstimator(stacked_equations = psi, init = 0, finite_correction = "CR1")
  )
  expect_no_error(
    GMMEstimator(stacked_equations = psi, init = 0, finite_correction = "CR1")
  )
  expect_error(
    MEstimator(stacked_equations = psi, init = 0, finite_correction = "HC3"),
    "CR1"
  )
  expect_error(
    MEstimator(stacked_equations = psi, init = 0, finite_correction = "HC3"),
    "none"
  )
})

# ---- a correction that carries a name ----------------------------------------

# Extracting a setting with single brackets, as in `settings["correction"]`,
# keeps its name. The name must not change what the fit does.
named_correction_fit <- function(estimator, correction) {
  psi <- function(theta) {
    aggregate_efuncs(
      ee_regression(
        theta,
        X = cbind(1, 1:8),
        y = c(1, 4, 2, 4, 3, 5, 7, 9),
        model = "linear"
      ),
      group = rep(1:4, each = 2)
    )
  }
  estimate(estimator(psi, init = c(0, 0), finite_correction = correction))
}

for (estimator_name in c("MEstimator", "GMMEstimator")) {
  for (correction in c("CR1", "cr1", "HC1", "none")) {
    test_that(
      paste("a named", correction, "is the plain one for", estimator_name),
      {
        skip_if_not_installed("MASS")
        estimator <- get(estimator_name)
        plain <- named_correction_fit(estimator, correction)
        named <- named_correction_fit(estimator, c(a = correction))

        expect_identical(named@applied_correction, plain@applied_correction)
        expect_identical(df.residual(named), df.residual(plain))
        expect_identical(confint(named), confint(plain))
        for (method in c("supt", "bonferroni")) {
          expect_identical(
            confidence_bands(named, method = method, seed = 1),
            confidence_bands(plain, method = method, seed = 1)
          )
        }
      }
    )
  }
}

test_that("compute_sandwich() takes a named correction", {
  psi <- function(theta) matrix(c(1, 2, 4) - theta[1], nrow = 1)
  for (correction in c("HC1", "CR1", "none")) {
    expect_identical(
      compute_sandwich(psi, 7 / 3, finite_correction = c(a = correction)),
      compute_sandwich(psi, 7 / 3, finite_correction = correction)
    )
  }
})
