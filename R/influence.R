#' Influence functions for M-Estimator
#'
#' @description
#' Computes the influence function values for individual observations:
#' \deqn{IF(O_i; \theta) = B_n(\theta)^{-1} \psi(O_i; \theta)}
#'
#' This function mirrors `m.influence_functions()` in Python delicatessen, so
#' code translated from Python can keep its shape. There is no base R accessor
#' for influence function values, so this is the interface for them in deli as
#' well.
#'
#' @param object A fitted `MEstimator` object (after calling [estimate()]).
#' @param allow_pinv Logical. Use pseudo-inverse if bread is singular? Default
#'   `TRUE`.
#' @param ... Not used. Must be empty, so a name that is not one of the
#'   documented arguments is an error rather than silently ignored.
#'
#' @returns An n-by-p matrix of influence function values, where n is the
#'   number of observations and p is the number of parameters. Columns are named
#'   for the parameters, as in [`coef()`][deli-generics]. The rows take whatever
#'   labels the estimating function put on the columns of its own return, so a
#'   fit whose estimating function collapses its contributions with
#'   [aggregate_efuncs()] has one row per group, labeled with the group value,
#'   and every row is that group's influence rather than an observation's.
#'
#'   The values carry no finite-sample correction. If `IF` is the returned
#'   matrix and n is its number of rows, `crossprod(IF) / n^2` reproduces the
#'   uncorrected sandwich covariance matrix, which is what
#'   [`vcov()`][deli-generics] returns only for a fit that applied no
#'   correction. Under HC1, or the CR1 correction a clustered fit takes by
#'   default, `vcov()` returns that matrix multiplied by the correction factor;
#'   see `finite_correction` in [m_estimate()].
#'
#' @examples
#' fit <- m_estimate(mpg ~ wt + hp, data = mtcars, .ee = ee_regression,
#'                   model = "linear")
#'
#' # One row per observation, showing its contribution to each estimate
#' head(influence_functions(fit))
#'
#' @export
influence_functions <- new_generic(
  "influence_functions",
  "object",
  function(object, allow_pinv = TRUE, ...) {
    S7::S7_dispatch()
  }
)

method(influence_functions, deli_estimator) <- function(
  object,
  allow_pinv = TRUE,
  ...
) {
  rlang::check_dots_empty(call = rlang::caller_env())
  check_estimated(object)

  # Evaluate estimating equations at theta-hat
  efunc_i <- object@stacked_equations(object@theta)
  if (is.null(dim(efunc_i))) {
    efunc_i <- matrix(efunc_i, nrow = 1)
  }

  # Invert bread matrix
  if (allow_pinv) {
    bread_inv <- tryCatch(
      solve(object@bread),
      error = function(e) {
        rlang::check_installed(
          "MASS",
          reason = "for pseudo-inverse when the bread matrix is singular."
        )
        MASS::ginv(object@bread)
      }
    )
  } else {
    bread_inv <- solve(object@bread)
  }

  # IF = B^{-1} * psi, return n-by-p
  out <- t(bread_inv %*% efunc_i)
  # The columns are the parameters, so they carry the parameter names as the
  # other post-estimation accessors do. `estimate()` names the bread and
  # `solve()` propagates those names through the inverse, but `MASS::ginv()`
  # drops them, so a singular bread arrives here unlabeled without this.
  colnames(out) <- names(object@theta)
  out
}
