# Tests for ee_clogit(), the conditional logistic regression estimating
# equation.
#
# The conditional probability of the event for each unit, given its stratum's
# linear predictors and number of events, is checked against a direct
# enumeration of every subset of the stratum with that number of events. The
# coefficients are checked against survival::clogit(method = "exact"), and the
# sandwich against one assembled from survival's information matrix and the
# enumerated stratum scores.

# ---- Helpers ----

# The conditional probabilities and their covariance for one stratum, by summing
# over every subset of `events` units. Unit i's probability is the share of the
# total weight carried by the subsets that hold it, where a subset's weight is
# the exponential of the sum of its linear predictors.
clogit_enumerate <- function(eta, events) {
  n <- length(eta)
  subsets <- utils::combn(n, events)
  weight <- exp(colSums(base::matrix(eta[subsets], nrow = events)))
  weight <- weight / sum(weight)
  member <- vapply(
    seq_len(n),
    function(i) colSums(subsets == i) > 0,
    logical(ncol(subsets))
  )
  member <- base::matrix(member, ncol = n)
  pi <- colSums(member * weight)
  joint <- crossprod(member * weight, member)
  list(pi = pi, cov = joint - tcrossprod(pi))
}

# The conditional probabilities ee_clogit() computes for one stratum, read
# through its public interface: a single column of ones with a zero
# coefficient makes each column y_i - pi_i, and the offset carries the linear
# predictors.
clogit_pi <- function(eta, events) {
  n <- length(eta)
  y <- c(rep(1, events), rep(0, n - events))
  psi <- ee_clogit(
    0,
    X = base::matrix(1, n, 1),
    y = y,
    strata = rep(1, n),
    offset = eta
  )
  y - as.vector(psi)
}

# Strata of several sizes with two covariates and a stratum-level shift in the
# log odds. A prevalence above one half leaves most strata with more events
# than non-events.
clogit_data <- function(sizes, seed, intercept = 0.8) {
  set.seed(seed)
  strata <- rep(seq_along(sizes), sizes)
  n <- length(strata)
  X <- base::cbind(rnorm(n), rbinom(n, 1, 0.5))
  shift <- rnorm(length(sizes))[strata]
  y <- rbinom(n, 1, plogis(intercept + X %*% c(0.6, -0.4) + shift))
  list(X = X, y = y, strata = strata)
}

# The information and the stratum scores of the exact conditional likelihood by
# enumeration, at `theta`.
clogit_enumerated_parts <- function(theta, X, y, strata) {
  p <- ncol(X)
  information <- base::matrix(0, p, p)
  scores <- list()
  for (ix in split(seq_along(y), strata)) {
    events <- sum(y[ix])
    if (events == 0 || events == length(ix)) {
      next
    }
    Xj <- X[ix, , drop = FALSE]
    enum <- clogit_enumerate(as.vector(Xj %*% theta), events)
    information <- information + t(Xj) %*% enum$cov %*% Xj
    scores[[length(scores) + 1L]] <- colSums(Xj * (y[ix] - enum$pi))
  }
  list(information = information, scores = do.call(base::cbind, scores))
}

# survival::clogit(method = "exact") builds and evaluates a call to coxph()
# that it does not qualify with the survival namespace, so it fails unless
# survival is attached. This is the fit it builds: a Cox model with a common
# event time, exact handling of ties, and one stratum per stratum.
clogit_exact_reference <- function(data) {
  y <- data$y
  X <- data$X
  stratum <- data$strata
  survival::coxph(
    survival::Surv(rep(1, length(y)), y) ~ X + survival::strata(stratum),
    method = "exact"
  )
}

# Evaluates ee_clogit() once on a single stratum and returns how far the peak of
# R's heap rose, in Mb, and the size of the largest single allocation, in bytes.
# The latter is NA where R was built without memory profiling.
clogit_memory <- function(events, n, p = 5) {
  set.seed(1)
  X <- base::matrix(rnorm(n * p), n, p)
  y <- rep(c(1, 0), c(events, n - events))
  strata <- rep(1, n)
  theta <- rep(0.1, p)
  profile <- capabilities("profmem")
  log <- tempfile()
  on.exit(unlink(log))

  # The last column of gc() is the "max used" figure in Mb.
  before <- gc(reset = TRUE)
  if (profile) {
    utils::Rprofmem(log, threshold = 1e5)
    on.exit(utils::Rprofmem(NULL), add = TRUE)
  }
  psi <- ee_clogit(theta, X = X, y = y, strata = strata)
  if (profile) {
    utils::Rprofmem(NULL)
  }
  after <- gc()

  largest <- NA_real_
  if (profile) {
    # Each logged allocation starts with its size; other lines do not.
    lines <- grep("^[0-9]", readLines(log), value = TRUE)
    largest <- max(as.numeric(sub(" *:.*$", "", lines)))
  }
  list(
    peak = sum(after[, ncol(after)]) - sum(before[, ncol(before)]),
    largest = largest
  )
}

# ---- The conditional probabilities ----

test_that("ee_clogit agrees with enumeration for strata of 2 to 11 units", {
  set.seed(3)
  worst <- 0
  for (n in 2:11) {
    for (events in seq_len(n - 1)) {
      eta <- rnorm(n, 0, 2)
      worst <- max(
        worst,
        abs(clogit_pi(eta, events) - clogit_enumerate(eta, events)$pi)
      )
    }
  }
  expect_lt(worst, 1e-12)
})

test_that("ee_clogit agrees with the mirrored stratum when most units have the event", {
  set.seed(11)
  for (n in c(5, 8, 11)) {
    for (events in seq(ceiling(n / 2) + 1, n - 1)) {
      eta <- rnorm(n, 0, 2)
      pi <- clogit_pi(eta, events)
      expect_equal(pi, clogit_enumerate(eta, events)$pi, tolerance = 1e-12)
      expect_equal(pi, 1 - clogit_pi(-eta, n - events), tolerance = 1e-12)
    }
  }
})

test_that("ee_clogit gives zero columns for strata with no events or only events", {
  X <- base::cbind(c(0.5, -1, 2, 0.3, 1.1, -0.7), c(1, 0, 1, 1, 0, 0))
  y <- c(0, 0, 0, 1, 1, 1)
  strata <- c(1, 1, 1, 2, 2, 2)

  psi <- ee_clogit(c(0.4, -0.2), X = X, y = y, strata = strata)

  expect_identical(psi, base::matrix(0, 2, 6))
})

test_that("ee_clogit gives a zero column for a stratum of one unit", {
  X <- base::matrix(c(0.5, -1, 2, 0.3), ncol = 1)
  y <- c(1, 0, 1, 0)
  strata <- c(1, 2, 2, 3)

  psi <- ee_clogit(0.7, X = X, y = y, strata = strata)

  expect_identical(psi[, c(1, 4)], c(0, 0))
  expect_true(all(psi[, 2:3] != 0))
})

test_that("ee_clogit columns sum to zero within a stratum when X is constant", {
  # The conditional probabilities of a stratum sum to its number of events, so
  # a column of ones gives a score of zero in every stratum.
  data <- clogit_data(c(4, 7, 12, 30), seed = 5)
  X <- base::cbind(1, data$X)
  psi <- ee_clogit(c(0, 0.3, -0.1), X = X, y = data$y, strata = data$strata)

  by_stratum <- aggregate_efuncs(psi, group = data$strata)

  expect_equal(unname(by_stratum[1, ]), rep(0, 4), tolerance = 1e-12)
})

test_that("ee_clogit stays finite for linear predictors that span 150 and 1,400", {
  for (span in c(150, 1400)) {
    for (events in c(13L, 27L)) {
      eta <- seq(-span / 2, span / 2, length.out = 40) + 300
      pi <- clogit_pi(eta, events)
      expect_true(all(is.finite(pi)))
      expect_true(all(pi >= 0 & pi <= 1))
      expect_equal(sum(pi), events, tolerance = 1e-10)
    }
  }
})

test_that("ee_clogit probabilities sum to the number of events in a stratum of 2,000 units", {
  set.seed(8)
  eta <- rnorm(2000)
  pi <- clogit_pi(eta, 600L)

  expect_true(all(is.finite(pi)))
  expect_equal(sum(pi), 600, tolerance = 1e-10)
})

test_that("ee_clogit stays finite for near-tied linear predictors near 1e15", {
  # Doubles near 1e15 are 0.125 apart, so these differ by one step.
  eta <- 1e15 + c(0, 0, 0.125, 0, 0)
  for (events in 1:4) {
    pi <- clogit_pi(eta, events)
    expect_true(all(is.finite(pi)))
    expect_equal(sum(pi), events, tolerance = 1e-10)
    expect_equal(
      pi,
      clogit_enumerate(eta - 1e15, events)$pi,
      tolerance = 1e-12
    )
  }
})

test_that("ee_clogit stays precise when one linear predictor is far from the rest", {
  set.seed(41)
  eta <- rnorm(11)
  # The unit at 1e10 has the event to the precision of a double, which leaves
  # three events among the other eleven units.
  pi <- clogit_pi(c(eta, 1e10), 4L)
  expect_lt(max(abs(pi - c(clogit_enumerate(eta, 3L)$pi, 1))), 1e-12)

  pi <- clogit_pi(c(1e17, 0, -1, -2), 2L)
  expect_lt(max(abs(pi - c(1, 0.665, 0.245, 0.090))), 1e-3)

  # Spans near the largest double, where the root search must still converge.
  expect_no_warning(pi <- clogit_pi(c(eta, 1e300), 4L))
  expect_lt(max(abs(pi - c(clogit_enumerate(eta, 3L)$pi, 1))), 1e-12)
  expect_no_warning(pi <- clogit_pi(c(1.7e308, 0, 0, -1.7e308), 2L))
  expect_equal(pi, c(1, 0.5, 0.5, 0), tolerance = 1e-12)
})

test_that("ee_clogit groups strata by exact value, as aggregate_efuncs() does", {
  # 0.3 and 0.1 + 0.2 are different numbers that print the same.
  strata <- rep(c(0.3, 0.1 + 0.2), 3)
  X <- base::matrix(c(0.5, -1, 2, 0.3, 1.1, -0.7), ncol = 1)
  y <- c(1, 1, 0, 0, 1, 0)

  psi <- ee_clogit(0.7, X = X, y = y, strata = strata)

  expect_identical(
    psi,
    ee_clogit(0.7, X = X, y = y, strata = rep(c(1, 2), 3))
  )
  expect_identical(ncol(aggregate_efuncs(psi, group = strata)), 2L)
})

test_that("ee_clogit columns follow the rows when the rows are permuted", {
  data <- clogit_data(c(3, 6, 9, 15), seed = 21)
  theta <- c(0.5, -0.3)
  order <- sample(length(data$y))

  psi <- ee_clogit(theta, X = data$X, y = data$y, strata = data$strata)
  psi_permuted <- ee_clogit(
    theta,
    X = data$X[order, ],
    y = data$y[order],
    strata = data$strata[order]
  )

  expect_equal(psi_permuted, psi[, order], tolerance = 1e-13)
})

# ---- The offset ----

test_that("ee_clogit ignores an offset that is constant within each stratum", {
  data <- clogit_data(c(4, 7, 12, 30), seed = 13)
  theta <- c(0.5, -0.3)
  offset <- c(-3, 0.5, 10, 2)[data$strata]

  expect_equal(
    ee_clogit(theta, X = data$X, y = data$y, strata = data$strata),
    ee_clogit(
      theta,
      X = data$X,
      y = data$y,
      strata = data$strata,
      offset = offset
    ),
    tolerance = 1e-12
  )
})

test_that("ee_clogit adds the offset to the linear predictor", {
  data <- clogit_data(c(4, 7, 12, 30), seed = 17)
  theta <- c(0.5, -0.3)
  step <- c(0.2, 0.4)

  expect_equal(
    ee_clogit(
      theta,
      X = data$X,
      y = data$y,
      strata = data$strata,
      offset = as.vector(data$X %*% step)
    ),
    ee_clogit(theta + step, X = data$X, y = data$y, strata = data$strata),
    tolerance = 1e-12
  )
})

# ---- Fits ----

test_that("ee_clogit reproduces survival::clogit(method = \"exact\") coefficients", {
  skip_if_not_installed("survival")
  skip_if_not_installed("minpack.lm")
  data <- clogit_data(c(rep(5, 30), 20, 28, 35, 41, 47, 52, 60), seed = 3)
  # Most strata have more events than non-events, so the mirrored recursion is
  # the one the fit runs on.
  expect_gt(mean(data$y), 0.6)

  psi <- function(theta) {
    aggregate_efuncs(
      ee_clogit(theta, X = data$X, y = data$y, strata = data$strata),
      group = data$strata
    )
  }
  fit <- m_estimate(stacked_equations = psi, init = c(0, 0), solver = "lm")

  ref <- clogit_exact_reference(data)

  expect_equal(unname(fit@theta), unname(stats::coef(ref)), tolerance = 1e-8)
})

test_that("ee_clogit gives the cluster sandwich of the exact conditional likelihood", {
  skip_if_not_installed("survival")
  skip_if_not_installed("minpack.lm")
  set.seed(29)
  data <- clogit_data(sample(2:10, 60, replace = TRUE), seed = 29)

  psi <- function(theta) {
    aggregate_efuncs(
      ee_clogit(theta, X = data$X, y = data$y, strata = data$strata),
      group = data$strata
    )
  }
  fit_none <- m_estimate(
    stacked_equations = psi,
    init = c(0, 0),
    solver = "lm",
    finite_correction = "none"
  )
  fit_cr1 <- m_estimate(
    stacked_equations = psi,
    init = c(0, 0),
    solver = "lm"
  )

  ref <- clogit_exact_reference(data)
  expect_equal(
    unname(fit_none@theta),
    unname(stats::coef(ref)),
    tolerance = 1e-8
  )

  # The bread from survival's information matrix and the meat from the stratum
  # scores by enumeration, both at survival's estimate.
  bread_inverse <- unname(stats::vcov(ref))
  parts <- clogit_enumerated_parts(
    unname(stats::coef(ref)),
    data$X,
    data$y,
    data$strata
  )
  meat <- tcrossprod(parts$scores)
  expected <- bread_inverse %*% meat %*% bread_inverse

  # With the default capprox bread the relative difference is about 4e-7, mostly
  # rounding error in the central differences, here and in the CR1 comparison
  # below.
  expect_equal(unname(fit_none@variance), expected, tolerance = 1e-5)

  # The exact derivative leaves only rounding error in the bread.
  fit_exact <- m_estimate(
    stacked_equations = psi,
    init = c(0, 0),
    solver = "lm",
    finite_correction = "none",
    deriv_method = "exact"
  )
  expect_equal(unname(fit_exact@variance), expected, tolerance = 1e-10)

  # CR1 counts every stratum as a cluster and every unit before aggregation.
  G <- length(unique(data$strata))
  n <- length(data$y)
  cr1 <- G / (G - 1) * (n - 1) / (n - 2)
  expect_equal(unname(fit_cr1@variance), cr1 * expected, tolerance = 1e-5)
})

test_that("removing strata with no events or only events leaves the ee_clogit root unchanged", {
  data <- clogit_data(c(rep(4, 20), 15, 25), seed = 31)
  y <- data$y
  # Two strata with no events and two with only events.
  y[data$strata %in% c(1, 2)] <- 0
  y[data$strata %in% c(3, 4)] <- 1
  fit <- function(keep) {
    psi <- function(theta) {
      aggregate_efuncs(
        ee_clogit(
          theta,
          X = data$X[keep, ],
          y = y[keep],
          strata = data$strata[keep]
        ),
        group = data$strata[keep]
      )
    }
    m_estimate(stacked_equations = psi, init = c(0, 0))
  }

  all_strata <- fit(rep(TRUE, length(y)))
  contributing <- fit(!data$strata %in% 1:4)

  expect_equal(all_strata@theta, contributing@theta, tolerance = 1e-10)
})

# ---- Derivative methods ----

test_that("ee_clogit's exact bread is the conditional information", {
  data <- clogit_data(sample(2:9, 40, replace = TRUE), seed = 37)
  theta <- c(0.4, -0.2)
  psi <- function(t) {
    aggregate_efuncs(
      ee_clogit(t, X = data$X, y = data$y, strata = data$strata),
      group = data$strata
    )
  }
  expected <- clogit_enumerated_parts(
    theta,
    data$X,
    data$y,
    data$strata
  )$information

  exact <- compute_bread(psi, theta, deriv_method = "exact")
  capprox <- compute_bread(psi, theta, deriv_method = "capprox")

  expect_equal(unname(exact), expected, tolerance = 1e-10)
  # The relative difference for capprox is below 1e-7.
  expect_equal(unname(capprox), expected, tolerance = 1e-6)
})

test_that("ee_clogit's exact derivative handles mirrored and wide strata", {
  # A stratum of 40 units with most of them having the event and linear
  # predictors that span 150. Almost every subset of 27 events carries a
  # negligible share of the weight, so the derivatives are small, and the
  # default step of 1e-9 leaves central differences with rounding error near
  # 1e-6. A step of 1e-4 keeps both the rounding and the truncation error
  # far below the tolerance.
  eta <- seq(-75, 75, length.out = 40) + 300
  X <- base::cbind(seq(-1, 1, length.out = 40), rep(c(0, 1), 20))
  y <- c(rep(1, 27), rep(0, 13))
  theta <- c(0.3, -0.5)
  psi <- function(t) {
    ee_clogit(t, X = X, y = y, strata = rep(1, 40), offset = eta)
  }

  exact <- compute_bread(psi, theta, deriv_method = "exact")
  capprox <- compute_bread(psi, theta, deriv_method = "capprox", dx = 1e-4)

  expect_true(all(is.finite(exact)))
  expect_equal(unname(exact), unname(capprox), tolerance = 1e-7)
})

# ---- Memory ----

test_that("ee_clogit keeps its allocations small for a large stratum", {
  skip_on_cran()
  skip_if_not(capabilities("profmem"))
  # The largest allocation is a block of rows of the recursion, about 0.7 MB
  # here. Keeping every row of the recursion instead of every s-th row raises it
  # to about 50 MB.
  direct <- clogit_memory(events = 1250, n = 5000)
  mirrored <- clogit_memory(events = 3750, n = 5000)

  expect_lt(direct$largest, 5e6)
  expect_lt(mirrored$largest, 5e6)

  # A stratum with 3,750 events is run as its mirror image with 1,250, so its
  # largest allocation is the same size. Without the mirroring it is about
  # 2.1 MB.
  expect_lt(mirrored$largest, 1.5 * direct$largest)
})

test_that("ee_clogit keeps its peak memory low without memory profiling", {
  skip_on_cran()
  skip_if(capabilities("profmem"), "the largest allocation is checked instead")
  # The rise in the peak of R's heap includes garbage not yet collected and
  # depends on what the process ran before, so the bound is loose. Keeping every
  # row of the recursion raises the peak to about 1,140 Mb.
  expect_lt(clogit_memory(events = 5000, n = 20000)$peak, 600)
  expect_lt(clogit_memory(events = 15000, n = 20000)$peak, 600)
})

# ---- Input checks ----

test_that("ee_clogit refuses a theta that does not match the columns of X", {
  X <- base::matrix(c(0.5, -1, 2, 0.3), ncol = 1)
  y <- c(0, 1, 1, 0)
  strata <- c(1, 1, 2, 2)
  expect_error(
    ee_clogit(c(0, 0), X = X, y = y, strata = strata),
    "Got 2 parameters, expected 1"
  )
  expect_error(
    ee_clogit(numeric(0), X = X, y = y, strata = strata),
    "Got 0 parameters, expected 1"
  )
})

test_that("ee_clogit refuses an outcome that is not zero or one", {
  X <- base::matrix(c(0.5, -1, 2, 0.3), ncol = 1)
  expect_error(
    ee_clogit(0, X = X, y = c(0, 1, 2, 0), strata = c(1, 1, 2, 2)),
    "zero or one"
  )
  expect_error(
    ee_clogit(0, X = X, y = c(0, 1, NA, 0), strata = c(1, 1, 2, 2)),
    "missing"
  )
})

test_that("ee_clogit refuses strata of the wrong length or with missing values", {
  X <- base::matrix(c(0.5, -1, 2, 0.3), ncol = 1)
  y <- c(0, 1, 1, 0)
  expect_error(
    ee_clogit(0, X = X, y = y, strata = c(1, 1, 2)),
    "same length"
  )
  expect_error(
    ee_clogit(0, X = X, y = y, strata = c(1, 1, NA, 2)),
    "missing"
  )
})

test_that("ee_clogit refuses an outcome or offset of the wrong length", {
  X <- base::matrix(c(0.5, -1, 2, 0.3), ncol = 1)
  expect_error(
    ee_clogit(0, X = X, y = c(0, 1, 1), strata = c(1, 1, 2, 2)),
    "same length"
  )
  expect_error(
    ee_clogit(
      0,
      X = X,
      y = c(0, 1, 1, 0),
      strata = c(1, 1, 2, 2),
      offset = c(1, 2)
    ),
    "same length"
  )
})
