#' The t-ratio of many laws in one call
#'
#' `dist_cdf_each()` and `dist_quantile_each()` are [dist_cdf()] and [dist_quantile()] for many laws in one call: the
#' laws are spread over the engine's threads ([ltratio_threads()]), one thread a law, where a loop over the calls of
#' [dist_cdf()] computes them one after the other. The values are those of that loop.
#'
#' `x` (or `p`), `D`, `c`, `c0`, `gamma0`, `gls` and `vol` are each one value for all laws, or one value a law: a vector,
#' or a list where a value is not a single number (designs, volatility paths, `NULL`, vectors), all of one length
#' \eqn{N}, whose \eqn{i}-th elements make up the \eqn{i}-th law. Two kinds of element are vectors themselves:
#'
#' * an element of a list `c` may hold one value per regime of the law's volatility path, `c = list(c(0, -20))`. (A
#'   numeric vector `c` is one value a law, not one a regime as in [dist_cdf()].)
#' * an element of a list `x` may hold several points of the law, `x = list(c(-3, -2))` the same points for every law;
#'   the result is then a list. (A numeric vector `x` is one point a law.)
#'
#' Elements with the same law are computed together, their tables once. Up to eight different laws stay in the cache of
#' laws ([dfl_empty_caches()]); the laws of a call with more do not enter it. An error of the engine names the first law
#' that has one, and there is no result then; the warnings are those of all laws. There is no normal component (`rho`)
#' and no `verified`: see [dist_cdf()].
#'
#' The shortcuts ([dfl_shortcuts()]) hold here too: the three laws without a parameter come from fixed coefficients, and a
#' law with many points in the call from polynomials fitted to its values.
#'
#' @param x Numeric vector or array of points, one a law or one for all, or a list of numeric vectors. `-Inf`, `Inf` and
#'   `NaN` give 0, 1 and `NaN`.
#' @param p Numeric vector or array of probabilities in (0, 1), one a law or one for all.
#' @param D A design ([dfl_design]) for all laws, or a list of designs.
#' @param c The local-to-unity parameter: a number for all laws, a vector of one number a law, or a list, whose elements
#'   may be vectors of one value per regime of the volatility path.
#' @param c0 The local null value, a number or a vector of one number a law.
#' @param start The start, one for all laws: `"zero"`, `"fixed"` (with `gamma0`) or `"stationary"` (`c < 0`); `NULL`
#'   (the default) is, for each law, `"fixed"` where its `gamma0` is not 0 and `"zero"` otherwise.
#' @param gamma0 The fixed start, a number or a vector of one number a law.
#' @param gls `NULL` (the default) for least squares detrending, or \eqn{\bar c < 0}{cbar < 0} for GLS detrending, a
#'   number or a vector of one number a law (a list where some elements are `NULL`).
#' @param vol `NULL` (the default), a volatility path ([dfl_volpath()], [dfl_variance_profile()]) for all laws, or a list
#'   of volatility paths (or `NULL`).
#' @param shortcuts `NULL` (the default), `TRUE` or `FALSE`: the shortcuts of the t-ratio's functions, for all laws of the
#'   call (see [dfl_shortcuts()]).
#' @return `dist_cdf_each()`, `dist_quantile_each()`: a numeric vector of one value a law, with the attributes of `x` or
#'   `p` where that has one element a law. With a list `x` a list of one numeric vector a law, each with the attributes
#'   of the points.
#' @seealso [dist_cdf()], [dfl_variance_profile()], [ltratio_threads()], [local_power()].
#' @examples
#' # the power curve of the 5% test with an intercept
#' D <- dfl_trend(0)
#' cv <- dist_quantile(0.05, D)
#' dist_cdf_each(cv, D, seq(-20, 0, by = 5))
#' # critical values for three dates of a break in level and slope
#' dist_quantile_each(0.05, lapply(c(0.25, 0.5, 0.75), function(l) dfl_perron("C", l)))
#' # p-values of several series, each at its own variance path
#' set.seed(1)
#' y <- lapply(1:3, function(i) cumsum(rnorm(100) * rep(c(1, i), each = 50)))
#' paths <- lapply(y, dfl_variance_profile, D = D)
#' dist_cdf_each(c(-2.9, -3.1, -2.2), D, vol = paths)
#' # two points of each of two laws, the second with one c per regime
#' dist_cdf_each(list(c(-3, -2)), D, list(-5, c(0, -20)), vol = dfl_volpath(0.5))
#' @export
dist_cdf_each <- function(x, D, c = 0, c0 = 0, start = NULL, gamma0 = 0, gls = NULL, vol = NULL, shortcuts = NULL) {
  a <- dfl_each_laws("dist_cdf_each", list(x = x, D = D, c = c, c0 = c0, gamma0 = gamma0, gls = gls, vol = vol), start, shortcuts)
  if (!is.list(x)) {
    v <- dfl_real(x, "x")
    out <- dfl_each_cdf(rep_len(v, a$n), seq_len(a$n), a)
    return(if (length(x) == a$n) dfl_shape(out, x) else out)
  }
  xs <- rep_len(lapply(x, dfl_real, "x"), a$n)
  law <- rep.int(seq_len(a$n), lengths(xs))
  v <- dfl_each_cdf(as.double(unlist(xs, use.names = FALSE)), law, a)
  out <- unname(split(v, factor(law, levels = seq_len(a$n))))
  for (i in seq_len(a$n)) out[[i]] <- dfl_shape(out[[i]], x[[min(i, length(x))]])
  if (length(x) == a$n) names(out) <- names(x)
  out
}

#' @rdname dist_cdf_each
#' @export
dist_quantile_each <- function(p, D, c = 0, c0 = 0, start = NULL, gamma0 = 0, gls = NULL, vol = NULL, shortcuts = NULL) {
  pv <- dfl_prob(p)
  a <- dfl_each_laws("dist_quantile_each", list(p = p, D = D, c = c, c0 = c0, gamma0 = gamma0, gls = gls, vol = vol), start, shortcuts)
  out <- dfl_each_call("quantile", rep_len(pv, a$n), seq_len(a$n), a)
  if (length(p) == a$n) dfl_shape(out, p) else out
}

# the values at the points v of the laws number law: the finite ones from the engine, 0, 1 and NaN at -Inf, Inf and NaN
dfl_each_cdf <- function(v, law, a) {
  out <- rep(NaN, length(v))
  out[!is.na(v) & v > 0] <- 1
  out[!is.na(v) & v < 0] <- 0
  ok <- is.finite(v)
  if (any(ok)) out[ok] <- dfl_each_call("cdf", v[ok], law[ok], a)
  out
}

# the laws of a call from its arguments, a named list with x or p first: their number n (the common length of the
# arguments of a length other than one), the designs, the c and the volatility paths (lists of length 1 or n) and the
# 4 x n matrix of c0, the start's code, gamma0 and gls, and the engine's code of shortcuts
dfl_each_laws <- function(fn, args, start, shortcuts) {
  one <- function(v) if (is.null(v) || dfl_is_design(v) || inherits(v, "dfl_volpath")) list(v) else v
  args <- lapply(args, one)
  len <- lengths(args)
  m <- unique(len[len != 1L])
  if (length(m) > 1L) {
    stop(fn, ": the arguments must have one element a law, or one for all laws; there are the lengths ",
         paste(sprintf("%d (%s)", len[len != 1L], names(len)[len != 1L]), collapse = ", "), call. = FALSE)
  }
  n <- if (length(m)) m else 1L
  # (f(i) for the elements i = 1, ..., k of an argument, an error with the name of the function and the number of the law)
  each <- function(k, f) {
    lapply(seq_len(k), function(i) tryCatch(f(i), error = function(e) {
      stop(fn, ": ", conditionMessage(e), if (k > 1L) sprintf(" (law %d of %d)", i, k), call. = FALSE)
    }))
  }
  num <- function(name) rep_len(as.double(each(len[[name]], function(i) dfl_num(args[[name]][[i]], name))), n)
  D <- each(len[["D"]], function(i) dfl_check_design(args$D[[i]]))
  gamma0 <- num("gamma0")
  st <- as.double(each(n, function(i) dfl_start(start, gamma0[i])))
  gls <- rep_len(as.double(each(len[["gls"]], function(i) dfl_gls(args$gls[[i]]))), n)
  # (the c of a law with its volatility path: one number, or one per regime, dfl_ext)
  nc <- len[["c"]]
  nv <- len[["vol"]]
  c <- each(if (nc == 1L && nv == 1L) 1L else n, function(i) {
    ci <- args$c[[min(i, nc)]]
    dfl_ext(args$vol[[min(i, nv)]], 1, ci)
    as.double(ci)
  })
  list(fn = fn, n = n, D = D, c = c, vol = args$vol, opts = rbind(num("c0"), st, gamma0, gls, deparse.level = 0),
       short = dfl_short(shortcuts))
}

# the engine's value ("cdf") or quantile ("quantile") at each point v of the law number law (dfl_r_each)
dfl_each_call <- function(what, v, law, a) {
  if (length(v) == 0L) return(numeric(0))
  r <- tryCatch(dfl_call(C_dfl_r_each, what, v, as.integer(law), a$D, a$c, as.list(a$vol), a$opts, a$short), error = function(e) {
    # (the engine counts the points: the number of the law instead, and the name of its design)
    m <- conditionMessage(e)
    k <- regmatches(m, regexec(" \\(law ([0-9]+) of [0-9]+\\)$", m))[[1L]]
    if (length(k)) {
      i <- law[as.integer(k[2L])]
      m <- dfl_dname(sub(k[1L], "", m, fixed = TRUE), a$D[[min(i, length(a$D))]])
      if (a$n > 1L) m <- sprintf("%s (law %d of %d)", m, i, a$n)
    }
    stop(m, call. = FALSE)
  })
  dfl_warn(r[[2L]])
  r[[1L]]
}
