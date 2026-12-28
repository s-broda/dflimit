#' The extensions of the limit: volatility regimes, a normal component, the first seasonal t-ratio
#'
#' Three extensions of the limit of the Dickey-Fuller t-ratio, computed by the general engine (the functions of
#' [dist_cdf()] and [ltratio_cdf()] take the arguments `vol` and `rho`):
#'
#' \describe{
#'   \item{Volatility and persistence regimes}{`dfl_volpath(breaks, omega)`: the standard deviation of the innovations
#'     piecewise constant between known dates (the fractions `breaks`, strictly increasing in (0, 1)), `omega` on the
#'     `length(breaks) + 1` regimes (any positive scale: only the ratios matter). With `vol = dfl_volpath(...)` the
#'     t-ratio's limit is that of the process \eqn{dJ = c(r) J\,dr + \omega(r)\,dW}{dJ = c(r) J dr + omega(r) dW}, and
#'     `c` may be a vector of one value per regime (changing persistence). Every `c` in \[-480, 0\]; GLS detrending
#'     (`gls`), the statistic that detrends first ([dfl_detrend_first()]) and the stationary start as without `vol`,
#'     the stationary start being that of the first regime, \eqn{J(0) \sim N(0, \omega_1^2/(-2 c_1))}{J(0) ~ N(0,
#'     omega_1^2/(-2 c_1))} (in the scale of `omega`), which needs `c < 0` on the first regime. A fixed start (`gamma0 !=
#'     0`) is computed for each of the three statistics as well, by the formula along parabolas alone: there is no second
#'     evaluation, so that `verified = TRUE` is an error; the largest \eqn{|c|} times \eqn{|\gamma_0|/\omega_1}{|gamma0|/omega_1}
#'     may be at most 500 (`omega` scaled so that the mean of its square is one), an error beyond; and where a guard
#'     of the formula trips the value is `NaN`, with a warning. One regime with a scalar `c` is the engine itself. A
#'     path may have any number of regimes: from six on (but for a fixed start) the engine computes the transform by
#'     two sweeps over the regimes, at a cost linear in their number (below six by the model with a functional per
#'     regime, whose cost grows with the cube of their number), the same values to rounding, so that a path with one
#'     regime per observation, as [dfl_variance_profile()] estimates it from a series, is practical.}
#'   \item{A normal component}{`rho`: the limit \eqn{\rho \tau_{c_0} + \sqrt{1 - \rho^2} Z}{rho tau_c0 + sqrt(1 - rho^2) Z}
#'     with \eqn{Z} standard normal and independent of the t-ratio's limit \eqn{\tau_{c_0}}{tau_c0}: the limit of the
#'     covariate-augmented t-ratio of Hansen (1995) at `c0 = cadf_c0(c, rho, R)` and of the t-ratio of the slope in a
#'     predictive regression with a regressor local to unity at `c0 = predictive_c0(c, rho, b)`. `rho` in \[-1, 1\]
#'     (1, the default, is the t-ratio itself, 0 the standard normal law, a negative `rho` by the reflection); `method`
#'     `"auto"`, `"shift"` (the formula along parabolas with the shift of the argument: the parabolic transform of the
#'     limit is that of \eqn{\tau_{c_0}}{tau_c0} at \eqn{(\omega + i (1 - \rho^2)/2)/\rho^2}{(omega + i (1 - rho^2)/2)/rho^2}
#'     up to a real constant, so the value at `x` is the formula along parabolas at `x/rho` with the transform on the
#'     line \eqn{Im\,\omega = (1 - \rho^2)/(2 \rho^2)}{Im omega = (1 - rho^2)/(2 rho^2)}, on which it is the Poisson average
#'     of the real-axis table that the law of \eqn{\tau_{c_0}}{tau_c0} holds; a first value costs the law's tables, a
#'     further one microseconds), `"lines"` (the inversion on two lines with the normal component in the kernel: a zero
#'     or stationary start, `c <= 0`) or `"mixture"` (the normal average of the t-ratio's distribution function on the
#'     old engines); `"auto"` takes the shift of the argument wherever the formula along parabolas covers the law
#'     (`c` from -550 to 12, to 4 with a fixed start, to -1e-4 with a stationary start; every `rho`, `c0` and start),
#'     and outside that range and with `verified = TRUE` the rule of before: the lines for
#'     \eqn{0.1 \le \rho^2 \le 0.99}{0.1 <= rho^2 <= 0.99} with a zero or stationary start at `c <= 0`, the mixture
#'     otherwise. Least squares detrending and the one-step regression; not together with `vol`.}
#'   \item{The first seasonal t-ratio}{`hegy_t3_cdf()`, `hegy_t3_pdf()`, `hegy_t3_quantile()`: the t-ratio
#'     \eqn{t_3 = (R - c_0 V)/\sqrt{V}}{t3 = (R - c0 V)/sqrt(V)} of the regression of Hylleberg, Engle, Granger and Yoo
#'     at a harmonic frequency (\eqn{\pi/2}{pi/2} for quarterly data, the coefficient of \eqn{y_{3,t-2}}{y_{3,t-2}}; each
#'     pair of harmonic frequencies of monthly data), the one of Dickey-Fuller shape: \eqn{R = Re \int \tilde Z^* dZ}{R =
#'     Re int Z~* dZ}, \eqn{V = \int |\tilde Z|^2}{V = int |Z~|^2} of the complex Ornstein-Uhlenbeck process and its
#'     residual on the deterministic terms of the design `D` (`dfl_trend(-1)` no seasonal terms, `dfl_trend(0)` seasonal
#'     dummies, `dfl_trend(1)` seasonal dummies and seasonal trends, any design of the general engine), by the sum of
#'     the residues at the roots of the engine's determinant along its outer contour (where two roots of a group come
#'     within 1e-4 of each other, the inversion on paths of the doubled transform); zero start, `c <= 0` (in the units
#'     of the roots' modulus \eqn{1 + c/n}{1 + c/n}, \eqn{n} the number of years), with `c0` and `vol`. `verified =
#'     TRUE` checks the residues against the doubled transform.}
#' }
#'
#' @param breaks The interior regime boundaries, strictly increasing in (0, 1) (`numeric(0)`: one regime).
#' @param omega The standard deviations of the innovations on the regimes, finite and positive (`NULL`: all equal).
#' @param c The local-to-unity parameter; with `vol` a number or a vector of one value per regime.
#' @param rho The correlation parameter: Hansen's long-run correlation (`cadf_c0()`), the correlation of the innovations
#'   of the predictive regression (`predictive_c0()`); in \[-1, 1\] and not 0.
#' @param R The ratio of the long-run standard deviations of the series and the error of the augmented regression
#'   (Hansen's; `abs(rho)` for the well-specified regression).
#' @param b The local alternative of the slope, \eqn{\beta = b \sigma_u/(\sigma_v n)}{beta = b sigma_u/(sigma_v n)}.
#' @param x Numeric vector or array of points (-Inf, Inf and NaN give 0, 1 (density 0) and NaN).
#' @param p Numeric vector or array of probabilities in (0, 1).
#' @param D A design ([dfl_design]).
#' @param c0 The local null value (the units of `c`).
#' @param vol `NULL` or a volatility path (`dfl_volpath()`).
#' @param verified `FALSE`: one evaluation; `TRUE`: the residues checked against the inversion on paths of the doubled
#'   transform (the latter returned, with a warning, where they differ by more than 1e-9).
#' @param x0 The starting point of the quantile search.
#' @param tol The tolerance of the quantile search.
#' @return `dfl_volpath()`: a volatility path (class `"dfl_volpath"`: the boundaries `lam` and the scaled standard
#'   deviations `om`). `cadf_c0()`, `predictive_c0()`: the local null value. `hegy_t3_cdf()`, `hegy_t3_pdf()`,
#'   `hegy_t3_quantile()`: numeric vectors with the attributes of `x` or `p`.
#' @references Hansen, B. E. (1995), "Rethinking the Univariate Approach to Unit Root Testing: Using Covariates to
#'   Increase Power", Econometric Theory 11, 1148-1171.
#'
#'   Hylleberg, S., Engle, R. F., Granger, C. W. J. and Yoo, B. S. (1990), "Seasonal Integration and Cointegration",
#'   Journal of Econometrics 44, 215-238.
#' @seealso [dist_cdf()], [ltratio_cdf()], [dfl_variance_profile()].
#' @examples
#' V <- dfl_volpath(0.3, c(1, 3))         # the standard deviation triples at 30%
#' dist_cdf(-2.86, dfl_trend(0), 0, vol = V)
#' dist_cdf(-2.86, dfl_trend(0), c(0, -20), vol = dfl_volpath(0.5))   # changing persistence
#' dist_quantile(0.05, dfl_trend(1), 0, gls = -13.5, vol = V)   # DF-GLS: -2.9967, not -2.8456
#' # the stationary start of the first regime (c = -10 up to mid-sample, -5 after it)
#' dist_cdf(-2.86, dfl_trend(0), c(-10, -5), start = "stationary", vol = dfl_volpath(0.5))
#' # a fixed start under regimes, and DF-GLS with a stationary start under regimes
#' dist_cdf(-2.5, dfl_trend(1), c(-5, -10), gamma0 = 1.5, vol = dfl_volpath(0.35, c(3, 1)))   # 0.5268
#' dist_cdf(-2.5, dfl_trend(1), c(-5, -10), start = "stationary", gls = -13.5,
#'          vol = dfl_volpath(0.35, c(3, 1)))                                                 # 0.2334
#' cadf_c0(-5, sqrt(0.5))                 # 5
#' ltratio_cdf(1.645, "DU", 0, rho = -0.95, c0 = predictive_c0(0, -0.95))   # 0.5788
#' hegy_t3_cdf(-3.3442, dfl_trend(0))     # 0.05, seasonal dummies
#' hegy_t3_quantile(0.05, dfl_trend(0))
#' @name dfl_volpath
#' @export
dfl_volpath <- function(breaks = numeric(0), omega = NULL) {
  if (!is.numeric(breaks) || anyNA(breaks) || !all(is.finite(breaks) & breaks > 0 & breaks < 1)) {
    stop("volpath: the break dates must lie in (0, 1)", call. = FALSE)
  }
  br <- as.double(breaks)
  if (length(br) > 1L && any(diff(br) <= 0)) stop("volpath: the break dates must be strictly increasing", call. = FALSE)
  if (is.null(omega)) omega <- rep(1, length(br) + 1L)
  if (length(omega) != length(br) + 1L) {
    stop(sprintf("volpath: one standard deviation omega per regime: %d for %d break dates, %d given",
                 length(br) + 1L, length(br), length(omega)), call. = FALSE)
  }
  if (!is.numeric(omega) || anyNA(omega) || !all(is.finite(omega) & omega > 0)) {
    stop("volpath: the standard deviations omega must be finite and positive", call. = FALSE)
  }
  om <- as.double(omega)
  lam <- c(0, br, 1)
  sc <- om / sqrt(sum(om^2 * diff(lam)))
  structure(list(lam = lam, om = sc, breaks = br, omega = om), class = "dfl_volpath")
}

#' @export
print.dfl_volpath <- function(x, ...) {
  cat("volatility path: ", length(x$om), " regime", if (length(x$om) > 1L) "s", " (breaks ",
      if (length(x$breaks)) paste(format(x$breaks), collapse = ", ") else "none", "; omega ",
      paste(format(signif(x$om, 6)), collapse = ", "), ")\n", sep = "")
  invisible(x)
}

#' The variance profile of a series
#'
#' The variance profile of the series \eqn{y = (y_1, \dots, y_n)}{y = (y_1, ..., y_n)} estimated with one regime per
#' observation, for the design `D`: the path `vol` at which [dist_cdf()], [dist_pdf()], [dist_quantile()],
#' [ltratio_cdf()], ... compute the limit of the t-ratio when the innovation variance changes over the sample in an
#' unknown way (the estimator of the proposition "An estimated variance path" of the paper "Exact Limiting Distributions
#' of Unit Root t-Ratios"; with the null hypothesis imposed it is the estimator of Cavaliere and Taylor (2007, Remark
#' 4.1), for trend functions that may break). `lags` is the number of lagged differences of the regression of the
#' statistic. The function is `variance_profile` of DFLimit.jl (with the prefix of the package's constructors, as
#' [dfl_volpath()]), computed by the C engine (`dfl_variance_profile`).
#'
#' `residuals = "null"` (the default), the unit root imposed, in two steps:
#' \enumerate{
#'   \item the differences \eqn{\Delta y_t}{Delta y_t}, \eqn{t = 2, \dots, n}{t = 2..n}, are regressed on the differenced
#'     trend functions \eqn{\Delta d_t = d(t/n) - d((t-1)/n)}{Delta d_t = d(t/n) - d((t-1)/n)}, columns that vanish
#'     dropped and the jumps of \eqn{d} left in (a break in the level is an impulse, which fits its observation);
#'     residuals \eqn{u_t};
#'   \item \eqn{u_t} is regressed on its own `lags` lags, without other regressors, \eqn{t = \mathit{lags} + 2, \dots,
#'     n}{t = lags + 2..n}; residuals \eqn{e_t};
#'   \item the squared residual of an observation that follows a jump of \eqn{d} is replaced by that of the next
#'     observation, and those of the first `lags + 1` observations, for which step 2 has none, by the mean of the first
#'     `lags + 1` it has;
#'   \item the path has the standard deviation \eqn{|e_t|} on the \eqn{t}-th of \eqn{n} intervals of equal length
#'     ([dfl_volpath()] scales it).
#' }
#'
#' `residuals = "level"`: the residuals of the one-step regression instead, \eqn{\Delta y_t}{Delta y_t} on the trend
#' functions \eqn{d(t/n)}, an impulse for each observation that follows a jump of \eqn{d}, the lagged level
#' \eqn{y_{t-1}} and `lags` lagged differences, \eqn{t = \mathit{lags} + 2, \dots, n}{t = lags + 2..n}, with step 3 as
#' above. It estimates the same profile, but the test then rejects too often in samples of the usual size (in the paper's
#' simulation 7.2\% at the nominal 5\% where `"null"` gives 5.5\%); it is there so that the comparison can be reproduced.
#'
#' The limit at the estimated profile is computed like that at a known one: from six regimes on the engine computes the
#' transform under regimes by two sweeps over the regimes, at a cost linear in their number, so that with several
#' hundred observations a first value takes under a second and each further one a few milliseconds. A residual that
#' is zero (to rounding) is refused.
#'
#' @param y The series, a numeric vector of finite values (at least `2 lags + K + 6` of them, `K` the number of trend
#'   functions of `D`).
#' @param D The design of the statistic ([dfl_design]; with [dfl_detrend_first()] the trend functions of its design).
#' @param lags The number of lagged differences of the regression of the statistic, a non-negative integer.
#' @param residuals `"null"` (the default; the unit root imposed) or `"level"` (the regression with the lagged level).
#' @return A volatility path (class `"dfl_volpath"`, as [dfl_volpath()] makes it) with `n` regimes, the break dates
#'   \eqn{t/n}, \eqn{t = 1, \dots, n - 1}{t = 1..n - 1}, and the scaled standard deviations `om`.
#' @references Cavaliere, G. and Taylor, A. M. R. (2007), "Testing for Unit Roots in Time Series Models with
#'   Non-Stationary Volatility", Journal of Econometrics 140, 919-947.
#' @seealso [dfl_volpath()], [dist_cdf()], [ltratio_cdf()].
#' @examples
#' set.seed(1)
#' y <- cumsum(rnorm(200) * rep(c(1, 3), c(120, 80)))   # the standard deviation triples at 60%
#' D <- dfl_perron("C", 0.5)
#' V <- dfl_variance_profile(y, D, lags = 4)
#' dist_cdf(-4.5, D, 0, vol = V)                        # the p-value of the t-ratio -4.5
#' @export
dfl_variance_profile <- function(y, D, lags = 0, residuals = "null") {
  if (!is.character(residuals) || length(residuals) != 1L || is.na(residuals) || !residuals %in% c("null", "level")) {
    stop("variance_profile: residuals must be \"null\" (the unit root imposed) or \"level\" (the regression with the lagged level)",
         call. = FALSE)
  }
  if (!is.numeric(y) || (!is.null(dim(y)) && sum(dim(y) > 1L) > 1L)) {
    stop("variance_profile: the series y must be a numeric vector", call. = FALSE)
  }
  dfl_check_design(D)
  k <- dfl_int(lags, "lags")
  r <- dfl_call(C_dfl_r_profile, as.double(y), D, k, if (residuals == "null") 0L else 1L)
  dfl_volpath(r[[1]], r[[2]])
}

#' @rdname dfl_volpath
#' @export
cadf_c0 <- function(c, rho, R = abs(rho)) {
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) || rho < -1 || rho > 1 || rho == 0) {
    stop("cadf_c0: rho must lie in [-1, 1] and not be 0", call. = FALSE)
  }
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R <= 0) stop("cadf_c0: R must be finite and positive", call. = FALSE)
  if (!is.numeric(c) || length(c) != 1L || !is.finite(c)) stop("cadf_c0: c must be finite", call. = FALSE)
  if (c == 0) 0 else as.double(c) * (1 - 1 / (as.double(rho) * as.double(R)))
}

#' @rdname dfl_volpath
#' @export
predictive_c0 <- function(c, rho, b = 0) {
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) || rho < -1 || rho > 1 || rho == 0) {
    stop("predictive_c0: rho must lie in [-1, 1] and not be 0", call. = FALSE)
  }
  if (!is.numeric(c) || length(c) != 1L || !is.finite(c) || !is.numeric(b) || length(b) != 1L || !is.finite(b)) {
    stop("predictive_c0: c and b must be finite", call. = FALSE)
  }
  as.double(c) - as.double(b) / as.double(rho)
}

#' @rdname dfl_volpath
#' @export
hegy_t3_cdf <- function(x, D, c = 0, c0 = 0, vol = NULL, verified = FALSE) {
  e <- dfl_ext(vol, 1, c)
  dfl_det_finite("t3cdf", D, x, e$c, dfl_opts(c0, NULL, 0, NULL, verified, ext = e$v))
}

#' @rdname dfl_volpath
#' @export
hegy_t3_pdf <- function(x, D, c = 0, c0 = 0, vol = NULL, verified = FALSE) {
  e <- dfl_ext(vol, 1, c)
  dfl_det_finite("t3pdf", D, x, e$c, dfl_opts(c0, NULL, 0, NULL, verified, ext = e$v), hi = 0)
}

#' @rdname dfl_volpath
#' @export
hegy_t3_quantile <- function(p, D, c = 0, c0 = 0, vol = NULL, x0 = -2, tol = 1e-10) {
  pv <- dfl_prob(p)
  e <- dfl_ext(vol, 1, c)
  dfl_shape(dfl_det_call("t3quantile", D, pv, c(e$c, dfl_num(x0, "x0"), dfl_num(tol, "tol")),
                         dfl_opts(c0, NULL, 0, NULL, ext = e$v))[[1]], p)
}

# the extensions of a call for the engine: list(c = the scalar c of the call, v = c(rho, nreg, breaks, omega, c of the
# regimes) or NULL without them); c a vector needs vol (one value per regime)
dfl_ext <- function(vol, rho, c) {
  rho <- dfl_num(rho, "rho")
  if (is.numeric(c) && length(c) > 1L && is.null(vol)) {
    stop("c is a vector (one value per regime): that needs a volatility path, vol = dfl_volpath(breaks, omega)", call. = FALSE)
  }
  if (length(c) == 1L || is.null(vol)) c <- dfl_num(c, "c")
  else if (!is.numeric(c) || anyNA(c)) stop("c must be a number or a vector of numbers (one value per regime)", call. = FALSE)
  if (is.null(vol)) return(list(c = as.double(c), v = if (rho == 1) NULL else c(rho, 0)))
  if (!inherits(vol, "dfl_volpath")) stop("vol must be a volatility path, dfl_volpath(breaks, omega)", call. = FALSE)
  k <- length(vol$om)
  if (length(c) != 1L && length(c) != k) {
    stop(sprintf("c must be a number or a vector with one value per regime of the volatility path (%d), not %d", k, length(c)), call. = FALSE)
  }
  list(c = as.double(c[1L]), v = c(rho, k, vol$breaks, vol$omega, if (length(c) > 1L) as.double(c)))
}
# the router's method with the extensions: 0 "auto", 1 "single" ("line"), 2 "double" ("conditional"), 3 "contour",
# 4 "paths", 8 "lines", 9 "mixture", 10 "shift"
dfl_ext_method <- function(method) {
  msg <- "with vol or rho the method must be \"auto\", \"paths\" (vol), \"shift\", \"lines\" or \"mixture\" (rho)"
  if (!is.character(method) || length(method) != 1L) stop(msg, call. = FALSE)
  m <- match(tolower(method), c("auto", "single", "line", "double", "conditional", "contour", "paths", "lines", "mixture", "shift"))
  if (is.na(m)) stop(msg, call. = FALSE)
  c(0L, 1L, 1L, 2L, 2L, 3L, 4L, 8L, 9L, 10L)[m]
}
