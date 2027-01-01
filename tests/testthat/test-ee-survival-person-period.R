# Person-period and counting-process rows in ee_plogit(), and the offset in
# plogit_predict().
#
# Each row of the data is an interval (entry, time] of one person's follow-up,
# at risk at the grid times inside it. The references are glm() fitted to the
# rows expanded to one row per covariate pattern and grid time, refitted from
# its own coefficients with a tight epsilon so that its coefficients are as
# accurate as the M-estimator's. The sandwich reference is the HC0 cluster
# sandwich of that glm computed by hand at its final coefficients, which is
# what sandwich::vcovCL(cluster = id, type = "HC0", cadjust = FALSE) computes,
# except that vcovCL takes its working weights from glm's last iteration
# (agreement measured at 2e-8 after the tight refit). Weighted references use
# quasibinomial(), which gives binomial's coefficients without its warning
# about non-integer counts.

# ---- Helpers ----------------------------------------------------------------

# People followed over whole periods. A baseline covariate x, a covariate z that
# changes every period, delayed entry for some people, censoring for some, and
# a weight and an offset on every row.
pp_sim_data <- function(n = 150, periods = 6, seed = 2026) {
  set.seed(seed)
  rows <- vector("list", n)
  for (i in seq_len(n)) {
    x <- rnorm(1)
    z <- 0
    first <- if (runif(1) < 0.3) sample(1:2, 1) else 0
    person <- NULL
    for (k in (first + 1):periods) {
      z <- 0.6 * z + rnorm(1)
      y <- rbinom(1, 1, plogis(-2 + 0.4 * x + 0.5 * z + 0.1 * k))
      person <- rbind(
        person,
        data.frame(id = i, start = k - 1, stop = k, x = x, z = z, y = y)
      )
      if (y == 1 || runif(1) < 0.05) {
        break
      }
    }
    rows[[i]] <- person
  }
  long <- do.call(rbind, rows)
  long$w <- runif(nrow(long), 0.5, 1.5)
  long$off <- rnorm(nrow(long), sd = 0.1)
  rownames(long) <- NULL
  long
}

# Counting-process rows whose boundaries fall between whole times, with a gap
# in follow-up for some people. With `whole_end = TRUE` each person's last row
# ends at a whole time, so events sit on the unit grid a supplied S needs.
pp_counting_data <- function(n = 120, seed = 77, whole_end = FALSE) {
  set.seed(seed)
  rows <- vector("list", n)
  for (i in seq_len(n)) {
    x <- rnorm(1)
    # Half-period end times keep several people at each event time, so the
    # default design's hazard at each of them has a finite estimate.
    end <- if (whole_end) sample(2:6, 1) else sample(seq(1.5, 6, by = 0.5), 1)
    cuts <- sort(unique(round(runif(2, 0.2, end - 0.2), 1)))
    bounds <- c(0, cuts, end)
    person <- data.frame(
      id = i,
      start = bounds[-length(bounds)],
      stop = bounds[-1],
      x = x,
      z = rnorm(length(bounds) - 1),
      y = 0
    )
    # A gap: the person is out of the risk set between the first two rows.
    if (
      nrow(person) > 2 &&
        person$stop[2] - person$start[2] > 0.15 &&
        runif(1) < 0.4
    ) {
      person$start[2] <- person$start[2] + 0.1
    }
    person$y[nrow(person)] <- rbinom(1, 1, plogis(-0.5 + 0.5 * x))
    rows[[i]] <- person
  }
  long <- do.call(rbind, rows)
  rownames(long) <- NULL
  long
}

# Rows expanded to one row per grid time each row covers, carrying that row's
# covariates, for the glm reference.
pp_expand <- function(d, grid, exit_before = NULL) {
  if (is.null(exit_before)) {
    exit_before <- rep(0, nrow(d))
  }
  out <- lapply(seq_len(nrow(d)), function(i) {
    covered <- grid > d$start[i] &
      (grid < d$stop[i] | (grid == d$stop[i] & exit_before[i] == 0))
    g <- grid[covered]
    if (length(g) == 0) {
      return(NULL)
    }
    r <- d[rep(i, length(g)), , drop = FALSE]
    r$tk <- g
    r$y <- as.numeric(d$y[i] == 1 & g == d$stop[i])
    r
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

glm_tight <- function(formula, data) {
  if (is.null(data$.w)) {
    data$.w <- 1
  }
  g <- stats::glm(
    formula,
    family = stats::quasibinomial(),
    data = data,
    weights = .w
  )
  stats::glm(
    formula,
    family = stats::quasibinomial(),
    data = data,
    weights = .w,
    start = stats::coef(g),
    control = stats::glm.control(epsilon = 1e-14, maxit = 100)
  )
}

glm_cluster_vcov <- function(g, cluster) {
  X <- stats::model.matrix(g)
  w <- stats::weights(g, type = "prior")
  mu <- stats::fitted(g)
  bread <- solve(crossprod(X * sqrt(w * mu * (1 - mu))))
  scores <- rowsum(X * (w * (g$y - mu)), cluster)
  bread %*% crossprod(scores) %*% bread
}

fit_pp <- function(psi, init, deriv_method = "capprox") {
  MEstimator(stacked_equations = psi, init = init) |>
    estimate(tolerance = 1e-12, deriv_method = deriv_method)
}

# The default design's parameters in glm's naming: the covariates, then the
# intercept (the first grid time) and one deviation per later grid time.
disjoint_order <- function(covariates, grid, term = "factor(stop)") {
  c(covariates, "(Intercept)", paste0(term, grid[-1]))
}

bladder_design <- function() {
  d <- collett_bladder
  list(
    d = d,
    W = cbind(d$treat - 1, d$init, d$size),
    k = length(unique(d$time[d$delta == 1]))
  )
}

# ---- glm on person-period rows -----------------------------------------------

test_that("person-period rows with a time-varying covariate match glm", {
  d <- pp_sim_data()
  X <- cbind(d$x, d$z)
  grid <- sort(unique(d$stop[d$y == 1]))
  psi <- function(theta) {
    ee_plogit(theta, X, d$stop, d$y, entry = d$start, id = d$id)
  }
  m <- fit_pp(psi, c(0, 0, -2, rep(0, length(grid) - 1)))

  # Each row (k - 1, k] covers the grid time k alone, so glm on the rows at
  # the grid times with one level per time is the same model.
  rows <- d[d$stop %in% grid, ]
  g <- glm_tight(y ~ x + z + factor(stop), rows)
  ord <- disjoint_order(c("x", "z"), grid)
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  expect_equal(m@n_obs, length(unique(d$id)))

  reference <- unname(glm_cluster_vcov(g, rows$id)[ord, ord])
  # The covariate block with the default central difference; measured within
  # 1e-7 of the reference.
  expect_equal(unname(vcov(m))[1:2, 1:2], reference[1:2, 1:2], tolerance = 1e-5)
  # Every element with exact derivatives; measured within 6e-11.
  m_exact <- fit_pp(psi, coef(m), deriv_method = "exact")
  expect_equal(unname(vcov(m_exact)), reference, tolerance = 1e-8)
})

test_that("person-period rows on the unit grid with a supplied S match glm", {
  d <- pp_sim_data()
  X <- cbind(d$x, d$z)
  grid <- seq_len(max(d$stop))
  S <- cbind(1, grid, grid^2)
  psi <- function(theta) {
    ee_plogit(theta, X, d$stop, d$y, S = S, entry = d$start, id = d$id)
  }
  m <- fit_pp(psi, c(0, 0, -2, 0, 0), deriv_method = "exact")

  g <- glm_tight(y ~ x + z + stop + I(stop^2), d)
  ord <- c("x", "z", "(Intercept)", "stop", "I(stop^2)")
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  expect_equal(
    unname(vcov(m)),
    unname(glm_cluster_vcov(g, d$id)[ord, ord]),
    tolerance = 1e-8
  )
})

test_that("weights and offsets that change by row match the weighted glm", {
  d <- pp_sim_data()
  X <- cbind(d$x, d$z)
  grid <- sort(unique(d$stop[d$y == 1]))
  psi <- function(theta) {
    ee_plogit(
      theta,
      X,
      d$stop,
      d$y,
      weights = d$w,
      offset = d$off,
      entry = d$start,
      id = d$id
    )
  }
  m <- fit_pp(psi, c(0, 0, -2, rep(0, length(grid) - 1)), "exact")

  rows <- d[d$stop %in% grid, ]
  rows$.w <- rows$w
  g <- glm_tight(y ~ x + z + factor(stop) + offset(off), rows)
  ord <- disjoint_order(c("x", "z"), grid)
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  # glm's own convergence is the limit here; measured within 1.4e-9.
  expect_equal(
    unname(vcov(m)),
    unname(glm_cluster_vcov(g, rows$id)[ord, ord]),
    tolerance = 1e-7
  )
})

test_that("an offset matrix with one column per grid time matches glm", {
  d <- pp_sim_data()
  people <- d[!duplicated(d$id), c("id", "x")]
  people$time <- tapply(d$stop, d$id, max)[as.character(people$id)]
  people$event <- tapply(d$y, d$id, max)[as.character(people$id)]
  grid <- seq_len(max(people$time))
  set.seed(5)
  off <- matrix(
    rnorm(nrow(people) * length(grid), sd = 0.2),
    ncol = length(grid)
  )
  S <- cbind(1, grid)

  psi <- function(theta) {
    ee_plogit(
      theta,
      cbind(people$x),
      people$time,
      people$event,
      S = S,
      offset = off
    )
  }
  m <- fit_pp(psi, c(0, -2, 0), "exact")

  long <- data.frame(
    id = rep(people$id, people$time),
    row = rep(seq_len(nrow(people)), people$time),
    stop = sequence(people$time)
  )
  long$x <- people$x[long$row]
  long$y <- as.numeric(
    people$event[long$row] == 1 & long$stop == people$time[long$row]
  )
  long$off <- off[cbind(long$row, long$stop)]
  g <- glm_tight(y ~ x + stop + offset(off), long)
  ord <- c("x", "(Intercept)", "stop")
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  expect_equal(
    unname(vcov(m)),
    unname(glm_cluster_vcov(g, long$id)[ord, ord]),
    tolerance = 1e-8
  )
})

test_that("delayed entry on one row per person matches glm on (entry, time]", {
  d <- pp_sim_data()
  people <- data.frame(
    id = unique(d$id),
    start = tapply(d$start, d$id, min),
    stop = tapply(d$stop, d$id, max),
    x = tapply(d$x, d$id, `[`, 1),
    y = tapply(d$y, d$id, max)
  )
  grid <- sort(unique(people$stop[people$y == 1]))
  psi <- function(theta) {
    ee_plogit(
      theta,
      cbind(people$x),
      people$stop,
      people$y,
      entry = people$start
    )
  }
  m <- fit_pp(psi, c(0, -2, rep(0, length(grid) - 1)), "exact")

  long <- pp_expand(people, grid)
  g <- glm_tight(y ~ x + factor(tk), long)
  ord <- disjoint_order("x", grid, "factor(tk)")
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  expect_equal(
    unname(vcov(m)),
    unname(glm_cluster_vcov(g, long$id)[ord, ord]),
    tolerance = 1e-8
  )
})

# ---- Counting-process rows ---------------------------------------------------

test_that("counting-process rows with fractional bounds and gaps match glm", {
  d <- pp_counting_data()
  grid <- sort(unique(d$stop[d$y == 1]))
  X <- cbind(d$x, d$z)
  psi <- function(theta) {
    ee_plogit(theta, X, d$stop, d$y, entry = d$start, id = d$id)
  }
  m <- fit_pp(psi, c(0, 0, -2, rep(0, length(grid) - 1)), "exact")

  # Every person at risk at a grid time is counted once: the rows of one
  # person do not overlap, and a gap leaves the person out. At theta = 0 each
  # row at risk adds y - 1/2 to its grid time's row of ee_plogit(), so that
  # row is the number of events less half the number at risk.
  at_risk <- vapply(
    grid,
    function(t) {
      length(unique(d$id[d$start < t & t <= d$stop]))
    },
    numeric(1)
  )
  n_event <- vapply(grid, function(t) sum(d$y[d$stop == t]), numeric(1))
  at_zero <- ee_plogit(
    rep(0, 2 + length(grid)),
    X,
    d$stop,
    d$y,
    entry = d$start
  )
  expect_equal(
    2 * (n_event - rowSums(at_zero[-(1:2), , drop = FALSE])),
    at_risk,
    tolerance = 1e-12
  )

  long <- pp_expand(d, grid)
  g <- glm_tight(y ~ x + z + factor(tk), long)
  ord <- disjoint_order(c("x", "z"), grid, "factor(tk)")
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  expect_equal(
    unname(vcov(m)),
    unname(glm_cluster_vcov(g, long$id)[ord, ord]),
    tolerance = 1e-8
  )
})

test_that("counting-process rows under a supplied S match glm", {
  d <- pp_counting_data(whole_end = TRUE)
  grid <- seq_len(max(d$stop))
  S <- cbind(1, grid)
  X <- cbind(d$x, d$z)
  psi <- function(theta) {
    ee_plogit(theta, X, d$stop, d$y, S = S, entry = d$start, id = d$id)
  }
  m <- fit_pp(psi, c(0, 0, -2, 0), "exact")

  long <- pp_expand(d, grid)
  g <- glm_tight(y ~ x + z + tk, long)
  ord <- c("x", "z", "(Intercept)", "tk")
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  expect_equal(
    unname(vcov(m)),
    unname(glm_cluster_vcov(g, long$id)[ord, ord]),
    tolerance = 1e-8
  )
})

# ---- The person-level path ---------------------------------------------------

# Every call below uses only the 0.1.0 arguments, so it takes the dense path.
# Passing `entry = rep(-Inf, n)`, which changes no risk set, sends the same call
# down the path the new arguments use, and the two agree to rounding.
test_that("the pair path agrees with the dense path on person-level data", {
  b <- bladder_design()
  d <- b$d
  n <- nrow(d)
  set.seed(11)
  th <- c(rnorm(3, sd = 0.1), -3, rnorm(b$k - 1, sd = 0.3))
  grid <- sort(unique(d$time[d$delta == 1]))
  unit <- seq_len(max(d$time))
  S <- cbind(1, unit / 10, (unit / 10)^2)
  th_s <- c(th[1:3], -3, 0.1, -0.01)
  wv <- runif(n, 0.5, 2)
  wm <- matrix(runif(n * b$k, 0.5, 2), n, b$k)
  ov <- rnorm(n, sd = 0.2)
  forced <- rep(-Inf, n)

  both <- function(theta, ...) {
    list(
      dense = ee_plogit(theta, b$W, d$time, d$delta, ...),
      pair = ee_plogit(theta, b$W, d$time, d$delta, ..., entry = forced)
    )
  }
  cases <- list(
    default = both(th),
    sorted_grid = both(th, unique_times = grid),
    unsorted_grid = both(th, unique_times = rev(grid)),
    supplied_s = both(th_s, S = S),
    vector_weights = both(th, weights = wv),
    matrix_weights = both(th, weights = wm),
    vector_offset = both(th, offset = ov),
    column_offset = both(th, offset = cbind(ov))
  )
  for (name in names(cases)) {
    expect_equal(
      cases[[name]]$pair,
      cases[[name]]$dense,
      tolerance = 1e-12,
      label = name
    )
  }

  # An event at time 0 adds a grid time at 0 under the default design.
  time0 <- d$time
  time0[which(d$delta == 1)[1]] <- 0
  k0 <- length(unique(time0[d$delta == 1]))
  th0 <- c(th[1:3], -3, rep(0.1, k0 - 1))
  expect_equal(
    ee_plogit(th0, b$W, time0, d$delta, entry = forced),
    ee_plogit(th0, b$W, time0, d$delta),
    tolerance = 1e-12
  )
})

test_that("a one-column offset matrix is the vector form", {
  b <- bladder_design()
  d <- b$d
  set.seed(12)
  th <- c(0.1, -0.2, 0.05, -4, rep(0.1, b$k - 1))
  off <- rnorm(nrow(d), sd = 0.2)
  gamma <- 0.5
  expect_identical(
    ee_plogit(th, b$W, d$time, d$delta, offset = cbind(off) %*% gamma),
    ee_plogit(th, b$W, d$time, d$delta, offset = off * gamma)
  )
  expect_identical(
    plogit_predict(
      th,
      d$time,
      d$delta,
      b$W,
      times_to_predict = c(5, 20),
      offset = cbind(off)
    ),
    plogit_predict(
      th,
      d$time,
      d$delta,
      b$W,
      times_to_predict = c(5, 20),
      offset = off
    )
  )
})

test_that("person-level rows expanded to whole periods give the same matrix", {
  b <- bladder_design()
  d <- b$d
  n <- nrow(d)
  set.seed(13)
  th <- c(rnorm(3, sd = 0.1), -3, rnorm(b$k - 1, sd = 0.3))
  unit <- seq_len(max(d$time))
  S <- cbind(1, unit / 10, (unit / 10)^2)
  th_s <- c(th[1:3], -3, 0.1, -0.01)
  wv <- runif(n, 0.5, 2)
  wm <- matrix(runif(n * b$k, 0.5, 2), n, b$k)
  ov <- rnorm(n, sd = 0.2)

  row <- rep(seq_len(n), d$time)
  stop <- sequence(d$time)
  ev <- as.numeric(d$delta[row] == 1 & stop == d$time[row])
  expanded <- function(theta, ...) {
    ee_plogit(
      theta,
      b$W[row, ],
      stop,
      ev,
      ...,
      entry = stop - 1,
      id = row
    )
  }
  expect_equal(
    unname(expanded(th)),
    ee_plogit(th, b$W, d$time, d$delta),
    tolerance = 1e-12
  )
  expect_equal(
    unname(expanded(th_s, S = S)),
    ee_plogit(th_s, b$W, d$time, d$delta, S = S),
    tolerance = 1e-12
  )
  expect_equal(
    unname(expanded(th, weights = wv[row], offset = ov[row])),
    ee_plogit(th, b$W, d$time, d$delta, weights = wv, offset = ov),
    tolerance = 1e-12
  )
  expect_equal(
    unname(expanded(th, weights = wm[row, ])),
    ee_plogit(th, b$W, d$time, d$delta, weights = wm),
    tolerance = 1e-12
  )
})

# ---- id ----------------------------------------------------------------------

test_that("id sums by person as aggregate_efuncs() does", {
  d <- pp_sim_data()
  X <- cbind(d$x, d$z)
  k <- length(unique(d$stop[d$y == 1]))
  th <- c(0.3, 0.4, -2, rep(0.1, k - 1))
  by_person <- ee_plogit(th, X, d$stop, d$y, entry = d$start, id = d$id)
  by_row <- ee_plogit(th, X, d$stop, d$y, entry = d$start)
  aggregated <- aggregate_efuncs(by_row, d$id)
  expect_equal(
    by_person,
    aggregated,
    tolerance = 1e-12,
    ignore_attr = "deli_n_units"
  )
  # The sums by person are one column per person, as with one row per person,
  # so they carry no count of rows and a fit applies no correction by default.
  expect_null(attr(by_person, "deli_n_units"))
  expect_identical(colnames(by_person), colnames(aggregated))
  expect_identical(colnames(by_person), as.character(sort(unique(d$id))))
  expect_null(colnames(by_row))
  expect_equal(ncol(by_row), nrow(d))
})

test_that("a fit to external sums with no correction matches a fit with id", {
  d <- pp_sim_data()
  X <- cbind(d$x, d$z)
  k <- length(unique(d$stop[d$y == 1]))
  init <- c(0, 0, -2, rep(0, k - 1))
  with_id <- m_estimate(
    function(theta) {
      ee_plogit(theta, X, d$stop, d$y, entry = d$start, id = d$id)
    },
    init = init,
    deriv_method = "exact"
  )
  external <- m_estimate(
    function(theta) {
      aggregate_efuncs(
        ee_plogit(theta, X, d$stop, d$y, entry = d$start),
        d$id
      )
    },
    init = init,
    deriv_method = "exact",
    finite_correction = "none"
  )

  expect_equal(coef(external), coef(with_id), tolerance = 1e-10)
  expect_equal(vcov(external), vcov(with_id), tolerance = 1e-10)
  expect_identical(df.residual(external), df.residual(with_id))
  expect_equal(confint(external), confint(with_id), tolerance = 1e-10)
})

test_that("the order of the rows and the type of id do not matter", {
  d <- pp_sim_data()
  k <- length(unique(d$stop[d$y == 1]))
  init <- c(0, 0, -2, rep(0, k - 1))
  fit_with <- function(data, id) {
    X <- cbind(data$x, data$z)
    psi <- function(theta) {
      ee_plogit(
        theta,
        X,
        data$stop,
        data$y,
        weights = data$w,
        entry = data$start,
        id = id
      )
    }
    # Exact derivatives, so that the comparisons below are not of the rounding
    # a central difference amplifies.
    fit_pp(psi, init, deriv_method = "exact")
  }
  base <- fit_with(d, d$id)

  set.seed(14)
  shuffled <- d[sample(nrow(d)), ]
  m <- fit_with(shuffled, shuffled$id)
  expect_equal(coef(m), coef(base), tolerance = 1e-10)
  expect_equal(vcov(m), vcov(base), tolerance = 1e-8)

  # A character id sorts lexically, so its columns come in another order, and
  # neither the estimates nor the sandwich depend on that order.
  chr <- paste0("p", d$id)
  m_chr <- fit_with(d, chr)
  expect_equal(coef(m_chr), coef(base), tolerance = 1e-10)
  expect_equal(vcov(m_chr), vcov(base), tolerance = 1e-8)
  X <- cbind(d$x, d$z)
  ef_chr <- ee_plogit(coef(base), X, d$stop, d$y, entry = d$start, id = chr)
  expect_identical(colnames(ef_chr), sort(unique(chr)))

  # A factor sorts by its labels, not by the order of its levels.
  fct <- factor(chr, levels = rev(sort(unique(chr))))
  m_fct <- fit_with(d, fct)
  expect_equal(coef(m_fct), coef(base), tolerance = 1e-10)
  expect_equal(vcov(m_fct), vcov(base), tolerance = 1e-8)
  ef_fct <- ee_plogit(coef(base), X, d$stop, d$y, entry = d$start, id = fct)
  expect_identical(colnames(ef_fct), sort(unique(chr)))
})

test_that("the formula interface forwards entry and id", {
  d <- pp_sim_data()
  k <- length(unique(d$stop[d$y == 1]))
  init <- c(0, 0, -2, rep(0, k - 1))
  m_formula <- m_estimate(
    stop ~ x + z - 1,
    data = d,
    .ee = ee_plogit,
    event = y,
    entry = start,
    id = id,
    init = init
  )
  X <- cbind(d$x, d$z)
  m_function <- m_estimate(
    function(theta) {
      ee_plogit(theta, X, d$stop, d$y, entry = d$start, id = d$id)
    },
    init = init
  )
  expect_equal(unname(coef(m_formula)), unname(coef(m_function)))
  expect_equal(unname(vcov(m_formula)), unname(vcov(m_function)))
  expect_equal(m_formula@n_obs, length(unique(d$id)))
})

# ---- Event first within a period ---------------------------------------------

# The large-sample limit of tied data, without simulation. Within a period the
# event comes first, then censoring among those without it, and both hazards
# are logistic in x and the period. One row per covariate value, period, and
# way of leaving (event, censoring, end of follow-up) carries the expected
# number of people who leave that way as its weight, so the censoring model
# fitted to these rows recovers its true coefficients exactly when its risk
# set is right.
tied_limit_rows <- function(periods = 8) {
  rows <- NULL
  for (x in 0:1) {
    alive <- 0.5
    for (k in seq_len(periods)) {
      h_event <- plogis(-2 + 1 * x + 0.1 * k)
      h_cens <- plogis(-2 + 0.8 * x - 0.05 * k)
      rows <- rbind(
        rows,
        data.frame(
          x = x,
          time = k,
          status = c(1, 0),
          censored = c(0, 1),
          w = c(alive * h_event, alive * (1 - h_event) * h_cens)
        )
      )
      alive <- alive * (1 - h_event) * (1 - h_cens)
    }
    rows <- rbind(
      rows,
      data.frame(x = x, time = periods, status = 0, censored = 0, w = alive)
    )
  }
  rows
}

test_that("exit_before puts the event first and recovers the censoring hazard", {
  rows <- tied_limit_rows()
  truth <- c(0.8, -2.05, -0.05 * seq_len(7))
  fit_cens <- function(...) {
    psi <- function(theta) {
      ee_plogit(
        theta,
        cbind(rows$x),
        rows$time,
        rows$censored,
        weights = rows$w,
        ...
      )
    }
    coef(fit_pp(psi, c(0, -2, rep(0, 7))))
  }
  expect_equal(
    unname(fit_cens(exit_before = rows$status)),
    truth,
    tolerance = 1e-8
  )
  # The risk set that counts a person as at risk of censoring in the period of
  # their own event misses the truth; measured at 0.29 in the largest
  # coefficient.
  expect_gt(max(abs(fit_cens() - truth)), 0.2)
})

test_that("exit_before equals shifting event rows back one whole period", {
  d <- pp_sim_data()
  people <- data.frame(
    stop = tapply(d$stop, d$id, max),
    x = tapply(d$x, d$id, `[`, 1),
    y = tapply(d$y, d$id, max)
  )
  set.seed(15)
  people$censored <- as.numeric(people$y == 0 & runif(nrow(people)) < 0.5)
  k <- length(unique(people$stop[people$censored == 1]))
  th <- c(0.2, -2, rep(0.1, k - 1))
  expect_equal(
    ee_plogit(
      th,
      cbind(people$x),
      people$stop,
      people$censored,
      exit_before = people$y
    ),
    ee_plogit(th, cbind(people$x), people$stop - people$y, people$censored),
    tolerance = 1e-12
  )
})

test_that("exit_before matches glm on the event-first person-period rows", {
  d <- pp_counting_data(seed = 3)
  set.seed(16)
  d$censored <- 0
  last <- !duplicated(d$id, fromLast = TRUE)
  d$censored[last & d$y == 0] <- rbinom(sum(last & d$y == 0), 1, 0.6)
  grid <- sort(unique(d$stop[d$censored == 1]))
  X <- cbind(d$x, d$z)
  psi <- function(theta) {
    ee_plogit(
      theta,
      X,
      d$stop,
      d$censored,
      entry = d$start,
      id = d$id,
      exit_before = d$y
    )
  }
  m <- fit_pp(psi, c(0, 0, -2, rep(0, length(grid) - 1)), "exact")

  rows <- d
  rows$y <- rows$censored
  long <- pp_expand(rows, grid, exit_before = d$y)
  g <- glm_tight(y ~ x + z + factor(tk), long)
  ord <- disjoint_order(c("x", "z"), grid, "factor(tk)")
  expect_equal(unname(coef(m)), unname(coef(g)[ord]), tolerance = 1e-8)
  expect_equal(
    unname(vcov(m)),
    unname(glm_cluster_vcov(g, long$id)[ord, ord]),
    tolerance = 1e-8
  )
})

test_that("exit_before changes nothing when no censoring time is an event time", {
  rows <- tied_limit_rows()
  # Censorings moved off the whole times leave the default censoring grid with
  # no time at which an event row ends.
  time <- rows$time + ifelse(rows$censored == 1, 0.5, 0)
  th <- c(0.8, -2, rep(0, 7))
  none <- rep(0, nrow(rows))
  expect_identical(
    ee_plogit(
      th,
      cbind(rows$x),
      time,
      rows$censored,
      exit_before = rows$status
    ),
    ee_plogit(th, cbind(rows$x), time, rows$censored, exit_before = none)
  )
  # A supplied S has every unit interval on its grid, so the outcome's own
  # period leaves the censoring risk set whether or not anyone was censored in
  # it.
  S <- cbind(1, seq_len(8))
  expect_false(isTRUE(all.equal(
    ee_plogit(c(0.8, -2, 0), cbind(rows$x), rows$time, rows$censored, S = S),
    ee_plogit(
      c(0.8, -2, 0),
      cbind(rows$x),
      rows$time,
      rows$censored,
      S = S,
      exit_before = rows$status
    )
  )))
})

# ---- The time grid -----------------------------------------------------------

test_that("an event off the unit grid of a supplied S is refused", {
  X <- cbind(c(1, 0, 1))
  S <- cbind(1, 1:3)
  th <- c(0.2, -1, 0.1)
  expect_error(
    ee_plogit(th, X, time = c(2.5, 3, 1), event = c(1, 0, 1), S = S),
    class = "deli_plogit_off_grid_event"
  )
  expect_error(
    ee_plogit(th, X, time = c(0, 3, 1), event = c(1, 0, 1), S = S),
    class = "deli_plogit_data_error"
  )
  expect_error(
    plogit_predict(th, time = c(2.5, 3, 1), event = c(1, 0, 1), X = X, S = S),
    class = "deli_plogit_off_grid_event"
  )
  # The same refusal on the path the new arguments use.
  expect_error(
    ee_plogit(
      th,
      X,
      time = c(2.5, 3, 1),
      event = c(1, 0, 1),
      S = S,
      entry = c(0, 0, 0)
    ),
    class = "deli_plogit_off_grid_event"
  )

  # A censoring at 0 or between whole times is not an event and stays
  # accepted, covering the whole intervals up to its time.
  expect_no_error(
    ee_plogit(th, X, time = c(2.5, 3, 1), event = c(0, 0, 1), S = S)
  )
  expect_no_error(
    ee_plogit(th, X, time = c(0, 3, 1), event = c(0, 0, 1), S = S)
  )
  # A missing event indicator is not read as an event.
  expect_no_error(
    ee_plogit(th, X, time = c(2.5, 3, 1), event = c(NA, 0, 1), S = S)
  )
})

test_that("an off-grid event is reported before a mis-sized S", {
  X <- cbind(c(1, 0, 1))
  # The grid has three intervals and S four rows, and an event sits at 2.5.
  expect_error(
    ee_plogit(
      c(0.2, -1, 0.1),
      X,
      time = c(2.5, 3, 1),
      event = c(1, 0, 1),
      S = cbind(1, 1:4)
    ),
    class = "deli_plogit_off_grid_event"
  )
})

test_that("an event missing from a supplied unique_times scores as a censoring", {
  b <- bladder_design()
  d <- b$d
  grid <- sort(unique(d$time[d$delta == 1]))
  # The stratified pattern: one stratum's grid, applied to all the data.
  dropped <- grid[3]
  kept <- grid[-3]
  th <- c(0.1, -0.2, 0.05, -4, rep(0.1, length(kept) - 1))
  censored <- d$delta
  censored[d$time == dropped] <- 0

  expect_identical(
    ee_plogit(th, b$W, d$time, d$delta, unique_times = kept),
    ee_plogit(th, b$W, d$time, censored, unique_times = kept)
  )
  forced <- rep(-Inf, nrow(d))
  expect_identical(
    ee_plogit(th, b$W, d$time, d$delta, unique_times = kept, entry = forced),
    ee_plogit(th, b$W, d$time, censored, unique_times = kept, entry = forced)
  )
  expect_identical(
    plogit_predict(th, d$time, d$delta, b$W, unique_times = kept),
    plogit_predict(th, d$time, censored, b$W, unique_times = kept)
  )
})

# ---- Conditions --------------------------------------------------------------

test_that("rows that do not describe follow-up are refused", {
  X <- cbind(c(1, 0, 1, 0))
  th <- c(0.2, -1, 0.1)
  time <- c(1, 2, 2, 3)
  event <- c(0, 1, 0, 1)
  pp <- function(...) {
    ee_plogit(th, X, time, event, ...)
  }

  expect_error(
    pp(entry = c(0, 2, 0, 1)),
    class = "deli_plogit_person_period_error"
  )
  expect_error(
    pp(entry = c(0, 1, 0)),
    class = "deli_plogit_person_period_error"
  )
  expect_error(pp(entry = c(0, NA, 0, 1)), class = "deli_plogit_data_error")
  expect_error(
    pp(entry = c(0, 1, 0, 2), id = c(1, NA, 2, 2)),
    class = "deli_plogit_person_period_error"
  )
  expect_error(
    pp(exit_before = c(0, 1, 0, 0)),
    class = "deli_plogit_person_period_error"
  )
  expect_error(
    pp(exit_before = c(0, 2, 0, 0)),
    class = "deli_plogit_person_period_error"
  )
  # One person's rows overlap: id without entry counts each earlier period
  # again on every later row.
  expect_error(
    pp(id = c(1, 1, 2, 2)),
    class = "deli_plogit_person_period_error"
  )
  # Two events for one person, and an event before the person's last row.
  # The first data also have an event before the last row, so the message
  # tells the two checks apart.
  expect_error(
    ee_plogit(
      th,
      X,
      c(1, 2, 2, 3),
      c(1, 1, 0, 1),
      entry = c(0, 1, 0, 2),
      id = c(1, 1, 2, 2)
    ),
    regexp = "only one row that ends in an event",
    class = "deli_plogit_person_period_error"
  )
  expect_error(
    ee_plogit(
      th,
      X,
      c(1, 2, 2, 3),
      c(1, 0, 0, 1),
      entry = c(0, 1, 0, 2),
      id = c(1, 1, 2, 2)
    ),
    regexp = "on their last row",
    class = "deli_plogit_person_period_error"
  )
  # Gaps are allowed.
  expect_no_error(
    ee_plogit(
      th,
      X,
      c(1, 2, 2, 3),
      c(0, 1, 0, 1),
      entry = c(0, 1.5, 0, 2.5),
      id = c(1, 1, 2, 2)
    )
  )
})

test_that("a missing time is refused on the person-period path", {
  X <- cbind(c(1, 0, 1, 0))
  th <- c(0.2, -1, 0.1)
  expect_error(
    ee_plogit(th, X, c(NA, 2, 2, 3), c(0, 1, 0, 1), entry = c(0, 1, 0, 2)),
    class = "deli_plogit_person_period_error"
  )
})

test_that("offsets and weights of the wrong size are refused", {
  X <- cbind(c(1, 0, 1, 0))
  th <- c(0.2, -1, 0.1)
  time <- c(1, 2, 2, 3)
  event <- c(0, 1, 0, 1)
  entry <- c(0, 1, 0, 2)
  pp <- function(...) {
    ee_plogit(th, X, time, event, entry = entry, ...)
  }

  # A vector offset on the person-period path, one value short and one over.
  expect_error(pp(offset = c(0.1, 0.2, 0.3)), "one value per row")
  expect_error(pp(offset = rep(0.1, 5)), "one value per row")
  # A weight matrix with one column more than the grid has times.
  expect_error(pp(weights = matrix(1, 4, 3)), "dimension mismatch")

  # In plogit_predict(), a vector offset whose length divides the number of
  # rows, one that does not, and an offset matrix of the wrong shape.
  expect_error(
    plogit_predict(th, time, event, X, offset = c(0.1, 0.2)),
    "one value per row"
  )
  expect_error(
    plogit_predict(th, time, event, X, offset = rep(0.1, 8)),
    "one value per row"
  )
  expect_error(
    plogit_predict(th, time, event, X, offset = matrix(0, 4, 3)),
    "dimension mismatch"
  )
})

test_that("the refusals of ee_plogit() are worded for the caller", {
  X <- cbind(c(1, 0, 1, 0))
  th <- c(0.2, -1, 0.1)
  time <- c(1, 2, 2, 3)
  event <- c(0, 1, 0, 1)
  expect_snapshot(error = TRUE, {
    ee_plogit(th, X, time, event, entry = c(0, 2, 0, 1))
    ee_plogit(th, X, time, event, entry = c(0, NA, 0, 1))
    ee_plogit(th, X, time, event, exit_before = c(0, 1, 0, 0))
    ee_plogit(th, X, time, event, id = c(1, 1, 2, 2))
    ee_plogit(
      th,
      X,
      c(1, 2, 2, 3),
      c(1, 1, 0, 1),
      entry = c(0, 1, 0, 2),
      id = c(1, 1, 2, 2)
    )
    ee_plogit(
      th,
      X,
      c(1, 2, 2, 3),
      c(1, 0, 0, 1),
      entry = c(0, 1, 0, 2),
      id = c(1, 1, 2, 2)
    )
    ee_plogit(
      c(0.2, -1, 0.1),
      cbind(c(1, 0, 1)),
      time = c(2.5, 3, 1),
      event = c(1, 0, 1),
      S = cbind(1, 1:3)
    )
    ee_plogit(
      c(0.2, -1, 0.1),
      cbind(c(1, 0, 1)),
      time = c(2, 3, 1),
      event = c(1, 0, 1),
      offset = matrix(0, 3, 3)
    )
  })
})

# ---- Weights that depend on the parameters -----------------------------------

test_that("vector weights computed from theta keep their derivatives", {
  d <- pp_sim_data()
  people <- d[!duplicated(d$id), c("id", "x")]
  people <- people[order(people$id), ]
  set.seed(17)
  people$a <- rbinom(nrow(people), 1, plogis(0.3 * people$x))
  where <- match(d$id, people$id)
  k <- length(unique(d$stop[d$y == 1]))

  # A propensity model on one row per person, in sorted id order so that its
  # columns line up with the outcome model's, and inverse probability weights
  # built from it at the current parameters.
  psi <- function(theta) {
    alpha <- theta[1:2]
    beta <- theta[-(1:2)]
    ps_ef <- ee_regression(
      alpha,
      X = cbind(1, people$x),
      y = people$a,
      model = "logistic"
    )
    p <- inverse_logit(alpha[1] + alpha[2] * people$x)
    w_person <- people$a / p + (1 - people$a) / (1 - p)
    out_ef <- ee_plogit(
      beta,
      cbind(people$a[where], d$z),
      d$stop,
      d$y,
      weights = w_person[where],
      entry = d$start,
      id = d$id
    )
    rbind(ps_ef, out_ef)
  }
  init <- c(0, 0, 0, 0, -2, rep(0, k - 1))
  m <- fit_pp(psi, init)
  m_exact <- fit_pp(psi, coef(m), deriv_method = "exact")
  expect_equal(vcov(m_exact), vcov(m), tolerance = 1e-5)
})

# ---- The offset in plogit_predict() -------------------------------------------

test_that("plogit_predict() adds a vector or a per-time offset", {
  b <- bladder_design()
  d <- b$d
  th <- c(0.1, -0.2, 0.05, -4, rep(0.1, b$k - 1))
  grid <- sort(unique(d$time[d$delta == 1]))
  newX <- rbind(c(0, 1, 2), c(1, 3, 1))
  time_lp <- c(-4, -4 + rep(0.1, b$k - 1))

  by_hand <- function(off_mat) {
    lp <- outer(time_lp, as.numeric(newX %*% th[1:3]), `+`) + t(off_mat)
    h <- plogis(lp)
    list(hazard = h, survival = apply(1 - h, 2, cumprod))
  }

  off <- c(0.3, -0.2)
  ref <- by_hand(matrix(off, 2, b$k))
  expect_equal(
    plogit_predict(th, d$time, d$delta, newX, measure = "hazard", offset = off),
    ref$hazard,
    tolerance = 1e-14
  )
  expect_equal(
    plogit_predict(th, d$time, d$delta, newX, offset = off),
    ref$survival,
    tolerance = 1e-14
  )

  set.seed(18)
  off_mat <- matrix(rnorm(2 * b$k, sd = 0.2), 2, b$k)
  ref <- by_hand(off_mat)
  expect_equal(
    plogit_predict(th, d$time, d$delta, newX, offset = off_mat),
    ref$survival,
    tolerance = 1e-14
  )
  at <- c(5, grid[4] + 0.5)
  expect_equal(
    plogit_predict(
      th,
      d$time,
      d$delta,
      newX,
      times_to_predict = at,
      offset = off_mat
    ),
    ref$survival[c(max(which(grid <= 5)), 4), ],
    tolerance = 1e-14
  )
})
