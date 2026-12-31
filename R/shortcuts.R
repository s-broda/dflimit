#' The shortcuts of the t-ratio's functions
#'
#' `dfl_shortcuts()` says whether the t-ratio's functions take two shortcuts, `dfl_shortcuts(FALSE)` turns them off and
#' `dfl_shortcuts(TRUE)` on (the default when the package is loaded), for every later call of the session. For one call the
#' argument `shortcuts` of [ltratio_cdf()], [ltratio_pdf()], [ltratio_icdf()], [dist_cdf()], [dist_pdf()],
#' [dist_quantile()], [dist_cdf_each()] and [dist_quantile_each()] does the same.
#'
#' With the shortcuts off every value comes from the method, the formula along parabolas ([ltratio_cdf()], the section
#' Method): the table of the law's transform and one integral a value. The shortcuts reproduce its values and take less
#' time. They are:
#'
#' * The three laws without a parameter (no deterministic terms, an intercept, an intercept and a linear trend; `c = c0 =
#'   0`, a zero start, least squares, no volatility path): the distribution function, the density and the quantiles from
#'   fixed coefficients that were computed in extended precision. No table is built.
#' * Any other law, in a call with 100 points or more on a stretch of two units of the argument: the distribution function
#'   and the density from polynomials in the argument, fitted to the method's own values and checked between them; and, in a
#'   call with 40 probabilities or more, the quantiles by Newton's method on these polynomials, with the last step on the
#'   method's distribution function.
#'
#' They agree with the method to about 1e-12 in the distribution function and 1e-11 in the density. Which of them a call
#' uses depends on its arguments alone, not on the calls before it. The value at a point may differ in the last digits
#' between a call with many points and a call with one; with `shortcuts = FALSE` the two are the same number.
#'
#' The method is used in any case with `verified = TRUE`, for quantiles with `x0` or `tol` other than the default, and for a
#' fixed start far out (\eqn{|c \gamma_0|}{|c gamma0|} above 100). A normal component (`rho != 1`) has no shortcuts.
#'
#' @param on `NULL` (the default) to query, or `TRUE` or `FALSE`.
#' @return Whether the shortcuts are on; with `on`, invisibly, whether they were on before the call.
#' @seealso [ltratio_cdf()], [dist_cdf()], [dist_cdf_each()].
#' @examples
#' dfl_shortcuts()
#' ltratio_cdf(-2.86, "DU")                        # from fixed coefficients
#' ltratio_cdf(-2.86, "DU", shortcuts = FALSE)     # by the method
#' old <- dfl_shortcuts(FALSE)                     # every later call by the method
#' ltratio_icdf(0.05, "DU")
#' dfl_shortcuts(old)
#' @export
dfl_shortcuts <- function(on = NULL) {
  if (is.null(on)) return(.Call(C_dfl_r_shortcuts, NULL))
  invisible(.Call(C_dfl_r_shortcuts, dfl_flag(on, "on")))
}
