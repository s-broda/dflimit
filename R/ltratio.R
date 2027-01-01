#' Limiting distribution of the Dickey-Fuller t-ratio
#'
#' `ltratio_cdf()` and `ltratio_pdf()` give the distribution function and the density of the limit, as the sample
#' size grows, of the least squares t-ratio of the hypothesis \eqn{\phi = \phi_0}{phi = phi0} in the Gaussian
#' first-order autoregression \eqn{y_t = \alpha + \delta t + \phi y_{t-1} + \sigma e_t}{y_t = alpha + delta t +
#' phi y_{t-1} + sigma e_t} under the local alternatives \eqn{\phi = 1 + c/n}{phi = 1 + c/n},
#' \eqn{\phi_0 = 1 + c_0/n}{phi0 = 1 + c0/n}, with no drift (\eqn{\alpha = \delta = 0}{alpha = delta = 0}).
#' With `c0 = 0` (the default) these are the Dickey-Fuller tests of a unit root; `c = 0` is the null hypothesis.
#'
#' The limit is \eqn{\tau = (U - c_0 V)/\sqrt{V}}{tau = (U - c0 V)/sqrt(V)}, with \eqn{U = \int_0^1 \tilde J\,dJ}{U
#' = int J~ dJ} and \eqn{V = \int_0^1 \tilde J^2\,dr}{V = int J~^2 dr}, \eqn{J} the Ornstein-Uhlenbeck process
#' \eqn{dJ = cJ\,dr + dW}{dJ = cJ dr + dW} and \eqn{\tilde J}{J~} its residual on the deterministic terms of the
#' regression.
#'
#' @section Cases:
#' `cas` is a two-letter code, the initial observation (`D`: deterministic, i.e. fixed; `S`: drawn from the
#' stationary distribution, which requires `c <= -1e-4`: closer to zero the variance \eqn{-1/(2c)} of the start is
#' too large for the quadrature, and the functions raise an error) followed by the deterministic terms of the regression
#' (`K`: none, the intercept is known to be zero; `U`: an unknown intercept; `T`: an intercept and a trend):
#' \describe{
#'   \item{`"DK"`, `"DU"`, `"DT"`}{the statistics \eqn{\tau}{tau}, \eqn{\tau_\mu}{tau_mu},
#'     \eqn{\tau_\tau}{tau_tau}, with the start \eqn{y_0 = g_0 \sigma \sqrt{n}}{y_0 = g0 sigma sqrt(n)}
#'     (`g0`, default 0);}
#'   \item{`"SK"`, `"SU"`, `"ST"`}{the same regressions with a stationary start;}
#'   \item{`"DG"`}{the GLS-detrended trend case of Elliott, Rothenberg and Stock (1996), detrended at
#'     \eqn{\bar c = -13.5}{cbar = -13.5} (the DF-GLS tests): zero start.}
#' }
#'
#' @section Method:
#' The distribution function and the density are computed by the form along parabolas of the inversion formula of the
#' paper (Gil-Pelaez for \eqn{U - c_0 V - x\sqrt{V}}{U - c0 V - x sqrt(V)}): the characteristic function of
#' \eqn{(U, V)} integrated along the parabolas \eqn{t_2 = \omega t_1^2 - c_0 t_1}{t2 = om t1^2 - c0 t1} of the plane is
#' tabulated once for a law (the case or design with its start and detrending, `c`, `c0` and the volatility path), and
#' every value is one integral of a fixed kernel; the quantiles by a bracket of doubling steps from -1.5 and Newton's
#' method safeguarded by bisection, to `|dx| < tol`. There is one method for every case, design, `c` and `c0`: the
#' arguments `method` and `engine` of versions up to 0.5.0 were removed and give an error (except with a normal
#' component, `rho != 1`, which the old engines compute as before, with them). The laws built are kept in a cache of
#' eight ([dfl_empty_caches()] empties it), and a vector of 16 points or more is spread over the engine's threads
#' ([ltratio_threads()]).
#'
#' Two shortcuts take the place of the table or of most of the integrals where they apply, the three laws without a
#' parameter and calls with many arguments; [dfl_shortcuts()] describes them and turns them off.
#'
#' `c` must be at most 12 (every `c` of a volatility path): beyond, the transform is no longer resolved in double
#' precision, and the functions raise an error that says so. `c` must be at least -550; with a stationary start
#' `c <= -1e-4`; with a fixed start (`g0 != 0`) at most 4: beyond, the tables of some designs fail (from `c = 4.5` with breaks,
#' from `c = 6` with an intercept), and an error is raised. A fixed start with `g0 = 0` is the zero start.
#'
#' `verified = TRUE` computes every value a second time by the old checked engines (the classical engine's checked
#' computation for the cases DK, DU, DT, SK, SU, ST, DG without `vol`, the general engine's checked inversion on paths
#' otherwise); where the two differ by more than 1e-9 (the density relative to \eqn{\max(1, f)}{max(1, f)}) it warns,
#' naming both values, and returns `NaN` there, since neither is then the checked value; where the old engines refuse
#' the case (a fixed start outside the region in which they are checked, for instance), it raises an error. Where the
#' formula leaves its table unresolved, or where with a fixed start the coefficients stored at a node of its grid do not
#' reproduce the transform there (a check made when the law is set up), the value is taken from the old engines by a fixed
#' rule (the classical engine for a classical case, the general engine's inversion on paths otherwise), with a warning that
#' names the case and the reason. With a fixed start, and under regimes, no value is taken from the old engines: it is `NaN`,
#' with the same warning. Above the unit root this happens from a `g0` on at which the integrals need exponentials beyond
#' double precision, whatever `c0` (about 13 at `c = 4`, 15 at `c = 3`, 20 to 25 at `c = 2.5`, 24 at `c = 2`, later with more
#' trend functions), otherwise from `g0` of about 60 to 100 on part or all of the line, and with `c0` far above `c` in single
#' laws from 13; at and below it from \eqn{|c g_0|}{|c g0|} of about 800 (a trend: 1,500) or `g0` of about 100, with no
#' deterministic terms and `c0 = c` near zero from `g0 = 30`; and in single laws with GLS detrending. With a fixed start under
#' regimes `verified = TRUE` is an error.
#'
#' With a numerator of rank one (case DK, a design without deterministic terms, GLS detrending except with a stationary
#' start and trend functions that vanish at the origin or with [dfl_weight_first()]) and `c0 > 0` the
#' density is infinite at \eqn{x^* = -2\sqrt{\lambda c_0}}{x* = -2 sqrt(lam c0)}, \eqn{\lambda = 1/2}{lam = 1/2} (or
#' \eqn{(1 + g_0^2)/2}{(1 + g0^2)/2} with a fixed start, but under GLS detrending with trend functions that do not vanish at
#' the origin), and `Inf` is returned there.
#'
#' @section Designs:
#' In place of the case code `cas` a design of deterministic terms may be given ([dfl_design]: polynomial trends of any
#' order, breaks in level and slope at several dates, regressors given by a function or by the regressor matrix of a
#' sample, the statistic that detrends first), with the start by `g0` (a fixed start) or `start = "stationary"`, and GLS
#' detrending by `gls`, with every start ([dist_cdf()] says how the start enters); [dfl_weight_first()] weights the first
#' observation of the GLS regression as under a stationary start (Elliott, 1999). A design that is a classical case is
#' that case and gives the same values: `dfl_trend(0)` is case DU, with `start = "stationary"` case SU, and
#' `dfl_trend(1)` with `gls = -13.5` is case DG. [dist_cdf()], [dist_pdf()] and [dist_quantile()] are the same
#' computation with the options of the general engine's interface.
#'
#' @param x Numeric vector or array of points. `-Inf`, `Inf` and `NaN` give 0, 1 (density 0) and `NaN`.
#' @param cas The case, one of `"DK"`, `"DU"`, `"DT"`, `"SK"`, `"SU"`, `"ST"`, `"DG"` (see the section Cases), or a
#'   design ([dfl_design]; see the section Designs).
#' @param c The local-to-unity parameter \eqn{c}, \eqn{\phi = 1 + c/n}{phi = 1 + c/n}; at most 12, and at most 4
#'   with a fixed start (`g0 != 0`).
#' @param c0 The local null value \eqn{c_0}{c0}, \eqn{\phi_0 = 1 + c_0/n}{phi0 = 1 + c0/n}.
#' @param g0 The fixed start, \eqn{y_0 = g_0 \sigma \sqrt{n}}{y_0 = g0 sigma sqrt(n)} (cases DK, DU, DT, or a design).
#' @param verified `FALSE` (the default): the formula's values; `TRUE`: also a second evaluation by the old checked
#'   engines, with a warning and `NaN` where the two differ (see the section Method).
#' @param start With a design: the start, `"zero"`, `"fixed"` (with `g0`) or `"stationary"`; `NULL` (the default) is
#'   `"fixed"` where `g0` is not 0 and `"zero"` otherwise. With a case code it must be `NULL` (the code names the
#'   start).
#' @param gls With a design: `NULL` (the default) for least squares detrending, or \eqn{\bar c < 0}{cbar < 0} for GLS
#'   detrending at \eqn{1 + \bar c/n}{1 + cbar/n}. With a case code it must be `NULL`.
#' @param vol `NULL` (the default) or a volatility path ([dfl_volpath()]): volatility and persistence regimes (`c` may
#'   then be a vector of one value per regime, each at most 0), for the case or the design with its start and
#'   detrending (cases SU, ST: the stationary start of the first regime, which needs `c < 0` on it; case DG: GLS
#'   detrending at -13.5; a fixed start `g0 != 0` by the formula alone, so without `verified = TRUE`). See [dfl_volpath()].
#' @param rho A normal component (1, the default: none): the limit \eqn{\rho \tau + \sqrt{1 - \rho^2} Z}{rho tau +
#'   sqrt(1 - rho^2) Z} of the covariate-augmented t-ratio ([cadf_c0()]) and of the predictive regression
#'   ([predictive_c0()]), through the old general engine's functions, whose `method` `"auto"` (in `...`) takes the
#'   formula along parabolas with the shift of the argument wherever it covers the law (`"shift"`, `"lines"` or
#'   `"mixture"` by name). See [dfl_volpath()].
#' @param shortcuts `NULL` (the default), `TRUE` or `FALSE`: whether this call may take the two shortcuts, fixed coefficients
#'   for the three laws without a parameter and polynomials in the argument in a call with many of them; `NULL` as set by
#'   [dfl_shortcuts()] (on unless turned off), `FALSE` every value by the formula. Without effect with `verified = TRUE` or
#'   `rho != 1`, which never take them.
#' @param ... With `rho != 1` only: `method` and `engine` of the old engines (see [dfl_volpath()]). Without a normal
#'   component they were removed, and giving either is an error.
#' @return A numeric vector with the attributes (`dim`, `dimnames`, `names`) of `x`. A warning is given where the
#'   guard trips (the value is then `NaN` with a fixed start or under regimes) and, with `verified = TRUE`, where the second evaluation differs (`NaN` is
#'   returned there).
#' @references Bao, Y., Broda, S. A. and Kan, R., "Exact Limiting Distributions of Unit Root t-Ratios", working paper,
#'   2026, \doi{10.2139/ssrn.7745921}.
#'
#'   Bao, Y., Broda, S. A. and Kan, R., "Low-Rank Representations of the Classical Dickey-Fuller Limits, with an
#'   Extension to Predictive Regressions", working paper, 2026,
#'   \doi{10.2139/ssrn.7725619}.
#'
#'   Elliott, G., Rothenberg, T. J. and Stock, J. H. (1996), "Efficient Tests for an Autoregressive Unit Root",
#'   Econometrica 64, 813-836.
#' @seealso [ltratio_icdf()], [ltratio_mom()], [coef_cdf()], [adfmax_cdf()], [ltratio_region()], [ltratio_threads()].
#' @examples
#' ltratio_cdf(-2.86157, "DU", -5)            # limiting power of the 5% test of tau_mu at c = -5
#' ltratio_cdf(-2.86157, "SU", -5)            # the same with a stationary start
#' ltratio_cdf(0, "DK", 2, c0 = 2)            # t-ratio centred at the true value
#' ltratio_pdf(c(-3, -2, -1), "DT", -5)       # density
#' ltratio_cdf(c(-4.5, -4), dfl_perron("C", 0.5))       # a break in level and slope at mid-sample
#' @export
ltratio_cdf <- function(x, cas, c = 0, c0 = 0, g0 = 0, verified = FALSE, start = NULL, gls = NULL, vol = NULL, rho = 1, shortcuts = NULL,
                        ...) {
  dfl_par_dist(2L, "ltratio_cdf", x, cas, c, c0, g0, verified, start, gls, vol, rho, shortcuts, ...)
}

#' @rdname ltratio_cdf
#' @export
ltratio_pdf <- function(x, cas, c = 0, c0 = 0, g0 = 0, verified = FALSE, start = NULL, gls = NULL, vol = NULL, rho = 1, shortcuts = NULL,
                        ...) {
  dfl_par_dist(1L, "ltratio_pdf", x, cas, c, c0, g0, verified, start, gls, vol, rho, shortcuts, ...)
}

# the arguments in ... of the t-ratio's functions: with rho != 1 the method and engine of the old engines (returned),
# otherwise an error that says they were removed (.with_engine FALSE: method only; the dot keeps the user's engine = ...
# in ... rather than matching this argument)
dfl_removed <- function(fn, rho, ..., .with_engine = TRUE) {
  a <- list(...)
  nm <- names(a)
  if (length(a) > 0L && (is.null(nm) || any(!nzchar(nm)))) stop(fn, ": unused argument (an unnamed argument in ...)", call. = FALSE)
  ok <- c("method", if (.with_engine) "engine")
  bad <- setdiff(nm, ok)
  if (length(bad) > 0L) stop(sprintf("%s: unused argument %s", fn, bad[1L]), call. = FALSE)
  if (dfl_num(rho, "rho") == 1) {
    for (k in ok) {
      if (k %in% nm) {
        stop(sprintf("%s: the argument %s was removed: the t-ratio's distribution has one method, the formula along parabolas", fn, k),
             call. = FALSE)
      }
    }
  }
  list(method = if ("method" %in% nm) a$method else "auto",
       engine = if ("engine" %in% nm) a$engine else c("auto", "classical", "general"))
}

dfl_par_dist <- function(kind, fn, x, cas, c, c0, g0, verified, start, gls, vol, rho, shortcuts, ...) {
  a <- dfl_removed(fn, rho, ...)
  sh <- dfl_short(shortcuts)
  if (rho != 1) {
    # (a normal component: the old engines, with their method and engine)
    return(dfl_dist_old(kind, x, cas, c, c0, g0, a$method, verified, dfl_engine(a$engine), start, gls, vol, rho))
  }
  tg <- dfl_target(cas, g0, start, gls)
  e <- dfl_ext(vol, 1, c)
  pl <- list(spec = dfl_spec(tg, is.null(tg$D)), engine = 0L)
  args <- c(e$c, dfl_num(c0, "c0"), 0, dfl_flag(verified, "verified"), e$v)
  dfl_shape(dfl_route_call(if (kind == 2L) "cdfx" else "pdfx", dfl_real(x, "x"), pl, args, sh), x)
}

#' Quantiles of the limiting Dickey-Fuller t-ratio
#'
#' The p-quantiles of the limit of [ltratio_cdf()], by the formula along parabolas: a bracket by doubling steps from
#' -1.5, then Newton's method on [ltratio_cdf()] with [ltratio_pdf()] as the derivative, safeguarded by bisection, to
#' `|dx| < tol`.
#'
#' @inheritParams ltratio_cdf
#' @param p Numeric vector or array of probabilities in (0, 1).
#' @param tol The tolerance on the quantile (1e-11).
#' @param info If `TRUE`, return a list with the quantiles `q`, the distribution function `F` at `q`, and `iter` and
#'   `conv` (`NA`: the search does not report them).
#' @param verified `TRUE`: the distribution function at each quantile a second time by the old checked engines, with a
#'   warning and `NaN` for the quantile where it differs from `p` by more than 1e-9 (see [ltratio_cdf()]).
#' @return The quantiles, with the attributes of `p` (or the list described under `info`).
#' @inheritSection ltratio_cdf Cases
#' @inheritSection ltratio_cdf Designs
#' @seealso [ltratio_cdf()], [dist_quantile()].
#' @examples
#' ltratio_icdf(c(0.01, 0.05, 0.10), "DU")   # asymptotic critical values of tau_mu
#' ltratio_icdf(0.05, dfl_trend(2))          # the quadratic trend
#' @export
ltratio_icdf <- function(p, cas, c = 0, c0 = 0, g0 = 0, tol = 1e-11, info = FALSE, verified = FALSE, start = NULL,
                         gls = NULL, vol = NULL, rho = 1, shortcuts = NULL, ...) {
  a <- dfl_removed("ltratio_icdf", rho, ...)
  sh <- dfl_short(shortcuts)
  if (rho != 1) {
    return(ltratio_icdf_old(p, cas, c, c0, g0, method = a$method, tol = if (missing(tol)) 1e-10 else tol, info = info, verified = verified,
                            engine = a$engine, start = start, gls = gls, vol = vol, rho = rho))
  }
  tg <- dfl_target(cas, g0, start, gls)
  e <- dfl_ext(vol, 1, c)
  pv <- dfl_real(p, "p")
  if (!all(!is.na(pv) & pv > 0 & pv < 1)) stop("ltratio_icdf: p must lie in (0, 1)", call. = FALSE)
  c0 <- dfl_num(c0, "c0")
  tol <- dfl_num(tol, "tol")
  if (isTRUE(dfl_flag(verified, "verified") == 1L)) {
    # (with verified = TRUE the general engine's interface of the same law, dist_quantile, which checks F(q) = p by the
    # old engines: the classical engine for a classical case)
    gt <- dfl_general_target(tg)
    q <- dfl_det_call("quantile", gt$D, pv, c(e$c, NaN, tol), dfl_opts(c0, gt$start, gt$g0, gt$gls, TRUE, "auto", "auto", ext = e$v))[[1]]
  } else {
    pl <- list(spec = dfl_spec(tg, is.null(tg$D)), engine = 0L)
    q <- dfl_route_call("icdfx", pv, pl, c(e$c, c0, tol, 0, e$v), sh)
  }
  if (!isTRUE(info)) return(dfl_shape(q, p))
  pl <- list(spec = dfl_spec(tg, is.null(tg$D)), engine = 0L)
  F <- dfl_route_call("cdfx", q, pl, c(e$c, c0, 0, 0, e$v), sh)
  na <- rep(NA_integer_, length(q))
  lapply(list(q = q, F = F, iter = na, conv = as.logical(na)), dfl_shape, x = p)
}

#' Moments of the limiting Dickey-Fuller t-ratio
#'
#' The moments \eqn{E[\tau^j]}{E[tau^j]}, \eqn{j = 1, \dots, p}{j = 1..p}, of the limit
#' \eqn{\tau = (U - c_0 V)/\sqrt{V}}{tau = (U - c0 V)/sqrt(V)} of [ltratio_cdf()], as one-dimensional integrals of
#' the joint moment generating function of \eqn{(U, V)} (the moments of the limit in the Supplementary Material of the
#' paper): \eqn{E\tau^j = \Gamma(j/2)^{-1} \int_0^\infty s^{j/2-1} m_j(s)\,ds}{E tau^j = Gamma(j/2)^(-1) int_0^Inf
#' s^(j/2-1) m_j(s) ds}, \eqn{m_j(s)}{m_j(s)} the j-th derivative of the moment generating function along its affine path.
#' Not available for case DG in the classical engine (a design of case DG takes the general engine).
#'
#' By default (`method = "auto"` with `engine = "auto"`, the cases DK, DU, DT with a zero or fixed start and SK, SU, ST,
#' up to `c = 20` and 31 moments) the derivative comes from one Taylor-mode jet of order j at each node of an adaptive
#' quadrature in \eqn{\log s}{log s}, the method of Yong Bao and Raymond Kan, "Exact Finite-Sample Distribution and
#' Moments of the Least Squares Estimator in First-Order Autoregressions: O(1) Algorithms", with the closed-form
#' transform of the six cases; `tol` is the relative tolerance of its quadrature, and a warning names the moments whose
#' error estimate exceeds `tol` times their size (`verified = TRUE` recomputes them by the engines). `method = "jets"`
#' forces it (also above `c = 20`); `method = "engine"` is the computation of before (the derivatives as Cauchy
#' integrals on a circle, by the classical engine or the general engine), which reproduces those values; `engine =
#' "classical"` or `"general"` takes that computation too.
#'
#' @inheritParams ltratio_cdf_old
#' @param p The number of moments, a positive integer.
#' @param info If `TRUE`, return a list with the moments `m` and the error estimates `err` of the integrals (`NA`
#'   where the router computes by the engines).
#' @param method `"auto"` (the default), `"jets"` (the moments from jets of Bao and Kan) or `"engine"` (the engines'
#'   circles).
#' @param tol The relative tolerance of the quadrature of the moments from jets (1e-10).
#' @return A numeric vector of length `p` (or the list described under `info`).
#' @inheritSection ltratio_cdf Cases
#' @inheritSection ltratio_cdf_old Engines
#' @seealso [ltratio_cdf()], [dist_moments()].
#' @examples
#' ltratio_mom(4, "DT")      # the first four moments of tau_tau
#' ltratio_mom(2, "DU")[2]   # 3.0559953450 (Nabeya, 1999)
#' ltratio_mom(2, dfl_perron("A", 0.5))
#' @export
ltratio_mom <- function(p, cas, c = 0, c0 = 0, g0 = 0, info = FALSE, engine = c("auto", "classical", "general"),
                        start = NULL, gls = NULL, method = "auto", tol = 1e-10, verified = FALSE) {
  if (!is.numeric(p) || length(p) != 1L || is.na(p) || p != round(p) || p < 1) {
    stop("p must be a positive integer", call. = FALSE)
  }
  engine <- dfl_engine(engine)
  tg <- dfl_target(cas, g0, start, gls)
  c <- dfl_num(c, "c")
  c0 <- dfl_num(c0, "c0")
  im <- dfl_imethod(method, "ltratio_mom")
  ve <- dfl_flag(verified, "verified")
  pl <- dfl_plan(tg, engine, c, c0)
  # (the moments from jets with engine = "classical": the router, which takes them for method = "jets")
  if (pl$path == "legacy" && im == 5L) pl <- list(path = "router", spec = dfl_spec(tg, TRUE), engine = dfl_engine_code(engine))
  # (a design of case DG, which has no moments in the classical engine: the general engine)
  if (pl$path == "router" && identical(tg$case, "DG") && !is.null(tg$D)) pl <- list(path = "router", spec = dfl_spec(tg, FALSE), engine = 2L)
  if (pl$path == "router") {
    if (im == 5L) pl$engine <- dfl_engine_code(engine)
    r <- dfl_route_call2("mom", 0, pl, c(c, c0, p, im, dfl_tol(tol), ve))
    return(if (isTRUE(info)) list(m = r$v, err = ifelse(is.nan(r$e), NA_real_, r$e)) else r$v)
  }
  k <- dfl_case(pl$case)
  r <- .Call(C_dfl_r_moments, as.integer(p), k$model, c, c0, as.double(pl$g0), k$stat)
  names(r) <- c("m", "err")
  if (isTRUE(info)) r else r$m
}
