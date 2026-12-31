# The t-ratio's distribution functions on the formula along parabolas (the C engine's dfl_par.c, a port of src/DFPar.jl
# of DFLimit.jl): the reference values of the Julia branch, the refusal above c = 12, the removed arguments, verified =
# TRUE, a vector c, the point x*, a vector of points against the scalar calls, the cache of laws (as test/parabola.jl).

par_ref <- function() {
  L <- readLines(test_path("ref", "par_ref.txt"))
  L <- L[!startsWith(L, "#")]
  sp <- strsplit(L, " ", fixed = TRUE)
  list(lines = L, sp = sp, type = vapply(sp, `[`, "", 1L))
}
par_design <- function(tok) {
  if (startsWith(tok, "first:")) return(dfl_detrend_first(par_design(substring(tok, 7L))))
  if (startsWith(tok, "trend:")) return(dfl_trend(as.integer(substring(tok, 7L))))
  p <- strsplit(tok, ":", fixed = TRUE)[[1]]
  dfl_perron(substr(p[1], 7L, 7L), as.numeric(p[-(1:2)]))
}
# the calls of a case of the reference: list(kind, case code or design, values)
par_case <- function(s) {
  num <- function(v) as.numeric(sub("^Inf$", "Inf", v))
  if (s[1] == "K") return(list(K = TRUE, id = s[2], cas = s[3], c = num(s[4]), c0 = num(s[5]), g0 = num(s[6])))
  r <- list(K = FALSE, id = s[2], D = par_design(s[3]), c = num(s[4]), c0 = num(s[5]),
            start = c("zero", "fixed", "stationary")[as.integer(s[6]) + 1L], gamma0 = num(s[7]),
            gls = if (s[8] == "NaN") NULL else num(s[8]), vol = NULL)
  nreg <- as.integer(s[9])
  if (nreg > 0L) {
    v <- num(s[-(1:9)])
    br <- v[seq_len(nreg - 1L)]; om <- v[nreg - 1L + seq_len(nreg)]
    hasc <- v[2L * nreg]
    r$vol <- dfl_volpath(br, om)
    if (hasc == 1) r$c <- v[2L * nreg + seq_len(nreg)]
  }
  r
}
par_eval <- function(r, kind, x) {
  if (r$K) {
    return(switch(kind, F = ltratio_cdf(x, r$cas, r$c, r$c0, r$g0), f = ltratio_pdf(x, r$cas, r$c, r$c0, r$g0),
                  Q = ltratio_icdf(x, r$cas, r$c, r$c0, r$g0)))
  }
  switch(kind,
         F = dist_cdf(x, r$D, r$c, r$c0, r$start, r$gamma0, r$gls, vol = r$vol),
         f = dist_pdf(x, r$D, r$c, r$c0, r$start, r$gamma0, r$gls, vol = r$vol),
         Q = dist_quantile(x, r$D, r$c, r$c0, r$start, r$gamma0, r$gls, vol = r$vol))
}

test_that("the formula along parabolas reproduces the values of DFLimit.jl", {
  R <- par_ref()
  ic <- which(R$type %in% c("C", "K"))
  ids <- vapply(R$sp[ic], `[`, "", 2L)
  vals <- which(R$type %in% c("F", "f", "Q"))
  vid <- vapply(R$sp[vals], `[`, "", 2L)
  worst <- c(F = 0, f = 0, Q = 0)
  # (the laws on which the guard hands values to the old engines, N > 0 in the reference: those values differ between
  # platforms by more than 1e-10, 1.5e-10 for an intercept with c = -150, gamma0 = 1 on Linux and on Intel; they are held
  # to the tolerances of the old engines' tests, 1e-8 and 1e-6 for the quantiles)
  nl <- which(R$type == "N")
  guard <- vapply(R$sp[nl], `[`, "", 2L)[as.integer(vapply(R$sp[nl], `[`, "", 3L)) > 0L]
  for (k in seq_along(ic)) {
    r <- par_case(R$sp[[ic[k]]])
    for (kind in c("F", "f", "Q")) {
      w <- vals[vid == ids[k] & R$type[vals] == kind]
      if (length(w) == 0L) next
      x <- as.numeric(vapply(R$sp[w], `[`, "", 3L)); v <- as.numeric(vapply(R$sp[w], `[`, "", 4L))
      out <- suppressWarnings(par_eval(r, kind, x))
      d <- ifelse(is.infinite(v) | is.infinite(out), ifelse(v == out, 0, Inf),
                  abs(out - v) / (if (kind == "F") 1 else pmax(1, abs(v))))
      tol <- rep(if (kind == "Q") 1e-9 else 1e-10, length(d))
      # (the density in the gap |x| < 0.1 of a fixed start with |c gamma0| >= 25: noise of order 1e-8 in both engines,
      # for a true density of 1e-40; the C test lists it)
      if (kind == "f" && !r$K && r$start == "fixed" && abs(r$c * r$gamma0) >= 25) tol[abs(x) < 0.1] <- 1e-9
      if (ids[k] %in% guard) tol[] <- if (kind == "Q") 1e-6 else 1e-8
      # (a fixed start with |c gamma0| >= 750: the rounding of the transform is amplified by a factor of order 1e7, and
      # where the density is zero to that accuracy the values are noise of order 1e-9 that differs with the platform's
      # library, by up to 1.5e-9 with the compiler of Windows in the C and Python builds; the same tolerances)
      if (!r$K && r$start == "fixed" && abs(r$c[1] * r$gamma0) >= 750) tol[] <- if (kind == "Q") 1e-6 else 1e-8
      worst[kind] <- max(worst[kind], d[tol < 1e-9])
      # (an error in a quantile is the error in F divided by the density, so in the far tails rounding in F alone moves q
      # by more than 1e-9: such a quantile passes if |dq| f(q) is within F's tolerance, as in the C test)
      if (kind == "Q" && any(far <- !(d <= tol))) {
        fq <- suppressWarnings(par_eval(r, "f", v[far]))
        d[far] <- ifelse(abs(out[far] - v[far]) * fq <= 1e-10, 0, d[far])
      }
      bad <- which(!(d <= tol))
      expect(length(bad) == 0L, sprintf("case %s (c = %s, c0 = %g): %s at %s differs by %s", ids[k], paste(r$c, collapse = ","), r$c0,
                                       kind, paste(x[bad], collapse = ","), paste(signif(d[bad], 3), collapse = ",")))
    }
  }
  expect_lt(worst[["F"]], 1e-10)
})

test_that("a normal component by the shift of the argument reproduces the values of DFLimit.jl", {
  # (about 11 s of processor time on two threads: not on CRAN, where the whole check of the package has ten
  # minutes; run in full locally and on GitHub Actions)
  skip_on_cran()
  # (ref/shift_ref.txt: 30 laws of rho tau_c0 + sqrt(1 - rho^2) Z, F and f on 14 points and four quantiles; dist_* with
  # rho, whose method "auto" takes the shift of the argument on every one of them, and ltratio_* with the design;
  # F within 1e-10, f within 1e-10 max(1, |f|), the quantiles within 1e-9 max(1, |q|))
  L <- readLines(test_path("ref", "shift_ref.txt")); L <- L[!startsWith(L, "#")]
  sp <- strsplit(L, " ", fixed = TRUE); type <- vapply(sp, `[`, "", 1L); id <- vapply(sp, `[`, "", 2L)
  worst <- c(F = 0, f = 0, Q = 0)
  for (k in which(type == "C")) {
    r <- par_case(sp[[k]]); rho <- as.numeric(sp[[which(type == "H" & id == r$id)]][3])
    dfl_empty_caches()
    for (kind in c("F", "f", "Q")) {
      w <- which(type == kind & id == r$id)
      x <- as.numeric(vapply(sp[w], `[`, "", 3L)); v <- as.numeric(vapply(sp[w], `[`, "", 4L))
      a <- switch(kind,
                  F = dist_cdf(x, r$D, r$c, r$c0, r$start, r$gamma0, rho = rho),
                  f = dist_pdf(x, r$D, r$c, r$c0, r$start, r$gamma0, rho = rho),
                  Q = dist_quantile(x, r$D, r$c, r$c0, r$start, r$gamma0, rho = rho))
      b <- switch(kind,
                  F = ltratio_cdf(x, r$D, r$c, r$c0, r$gamma0, start = r$start, rho = rho),
                  f = ltratio_pdf(x, r$D, r$c, r$c0, r$gamma0, start = r$start, rho = rho),
                  Q = ltratio_icdf(x, r$D, r$c, r$c0, r$gamma0, start = r$start, rho = rho))
      for (out in list(a, b)) {
        d <- abs(out - v) / (if (kind == "F") 1 else pmax(1, abs(v)))
        worst[kind] <- max(worst[kind], d)
        expect(all(d <= if (kind == "Q") 1e-9 else 1e-10),
               sprintf("law %s (c = %g, c0 = %g, rho = %g): %s at %s differs by %s", r$id, r$c, r$c0, rho, kind,
                       paste(x[d > 1e-10], collapse = ","), paste(signif(d[d > 1e-10], 3), collapse = ",")))
      }
    }
  }
  expect_lt(worst[["F"]], 1e-10)
})

test_that("the rule of a normal component and the parabola region on the formula", {
  # (about 5 s of processor time on two threads: not on CRAN, where the whole check of the package has ten
  # minutes; run in full locally and on GitHub Actions)
  skip_on_cran()
  # method "auto" takes the shift of the argument (the same values as "shift" by name), a vector against the scalar
  # calls, the quantile, verified = TRUE the rule of before (the lines here), "shift" refused outside the formula's range
  D <- dfl_trend(1); c0 <- cadf_c0(-10, 0.7); xs <- seq(-5, 2, length.out = 40)
  Fa <- dist_cdf(xs, D, -10, c0, rho = 0.7)
  expect_identical(Fa, dist_cdf(xs, D, -10, c0, rho = 0.7, method = "shift"))
  expect_identical(Fa, vapply(xs, function(y) dist_cdf(y, D, -10, c0, rho = 0.7), 0))
  expect_lt(max(abs(Fa[seq(1, 40, 5)] - dist_cdf(xs[seq(1, 40, 5)], D, -10, c0, rho = 0.7, method = "lines"))), 1e-10)
  q <- dist_quantile(0.05, D, -10, c0, rho = 0.7)
  expect_lt(abs(dist_cdf(q, D, -10, c0, rho = 0.7) - 0.05), 1e-10)
  x3 <- c(-3, -1.5, 0.5)
  expect_identical(expect_no_warning(dist_cdf(x3, dfl_trend(0), -5, rho = 0.7, verified = TRUE)),
                   dist_cdf(x3, dfl_trend(0), -5, rho = 0.7, method = "lines"))
  msg <- "method = 'shift'"
  expect_error(dist_cdf(-2, dfl_trend(0), 13, rho = 0.5, method = "shift"), msg, fixed = TRUE)
  expect_error(dist_cdf(-2, dfl_trend(0), 4.5, start = "fixed", gamma0 = 1, rho = 0.5, method = "shift"), msg, fixed = TRUE)
  expect_error(dist_quantile(0.05, dfl_trend(0), -1e-5, start = "stationary", rho = 0.5, method = "shift"), msg, fixed = TRUE)
  expect_identical(ltratio_cdf(x3, "DU", -5, rho = 0.5), ltratio_cdf(x3, "DU", -5, rho = 0.5, method = "shift"))
  # (the reflection; small rho against the normal average)
  expect_lt(max(abs(dist_cdf(x3, D, -5, 2, rho = -0.7) - (1 - dist_cdf(-x3, D, -5, 2, rho = 0.7)))), 1e-15)
  expect_lt(max(abs(dist_cdf(x3, dfl_trend(0), 0, rho = 0.01) - dist_cdf(x3, dfl_trend(0), 0, rho = 0.01, method = "mixture"))), 1e-9)
  # the parabola region (the general engine) is the t-ratio's distribution function by the formula, within rounding of
  # the old engines
  P1 <- ltratio_region(list(type = "parabola", x = -3), dfl_trend(0), -5)
  expect_identical(P1, dist_cdf(-3, dfl_trend(0), -5))
  P2 <- ltratio_region(list(type = "parabola", x = -1, c0 = 3), dfl_trend(0), -5, start = "stationary")
  expect_identical(P2, dist_cdf(-1, dfl_trend(0), -5, c0 = 3, start = "stationary"))
  expect_lt(abs(P1 - dist_cdf_old(-3, dfl_trend(0), -5)), 1e-10)
  expect_identical(region_prob(list(type = "parabola", x = -3), dfl_trend(0), -5), P1)
  expect_identical(region_prob(list(type = "parabola", x = -1, c0 = 3), dfl_trend(0), -5, start = "stationary"), P2)
})

test_that("c above 12 is refused, and the arguments method and engine were removed", {
  msg <- "the distribution is computed for c <= 12"
  expect_error(dist_cdf(-2, dfl_trend(0), 12.5), msg, fixed = TRUE)
  expect_error(dist_pdf(0, dfl_trend(1), 13, c0 = 13), msg, fixed = TRUE)
  expect_error(dist_quantile(0.5, dfl_trend(-1), 20), msg, fixed = TRUE)
  expect_error(ltratio_cdf(0, "DK", 16), msg, fixed = TRUE)
  expect_error(ltratio_pdf(0, dfl_perron("C", 0.5), 14), msg, fixed = TRUE)
  expect_error(ltratio_icdf(0.05, "DU", 30), msg, fixed = TRUE)
  expect_error(dist_cdf(-2, dfl_trend(0), c(0, 13), vol = dfl_volpath(0.5, c(1, 2))), msg, fixed = TRUE)
  expect_true(is.finite(ltratio_cdf(0.5, "DK", 12, c0 = 12)))
  for (k in c("method", "engine")) {
    a <- if (k == "method") list(method = "single") else list(engine = "classical")
    expect_error(do.call(ltratio_cdf, c(list(-2, "DU", -5), a)), paste("the argument", k, "was removed"))
    expect_error(do.call(ltratio_icdf, c(list(0.05, "DU"), a)), paste("the argument", k, "was removed"))
    expect_error(do.call(ltratio_pdf, c(list(-2, dfl_trend(2), -5), a)), paste("the argument", k, "was removed"))
  }
  expect_error(dist_cdf(-2, dfl_trend(0), -5, method = "paths"), "the argument method was removed")
  expect_error(dist_quantile(0.05, dfl_trend(0), -5, method = "paths"), "the argument method was removed")
  expect_error(dist_cdf(-2, dfl_trend(0), -5, engine = "general"), "unused argument engine")
  expect_error(dist_cdf(-2, dfl_trend(0), -5, rule = "present"), "verified = 1 only")
  # (a normal component: the old engines with their method)
  expect_identical(ltratio_cdf(c(-2, 0.5), "DU", -5, rho = 0.5, method = "mixture"),
                   ltratio_cdf_old(c(-2, 0.5), "DU", -5, rho = 0.5, method = "mixture"))
})

test_that("a fixed start above c = 4 is refused; c = 4, and gamma0 = 0 above it, are computed", {
  msg <- "with a fixed start the distribution is computed for c <= 4"
  expect_error(dist_cdf(-2, dfl_trend(0), 4.5, start = "fixed", gamma0 = 0.5), msg, fixed = TRUE)
  expect_error(dist_pdf(0, dfl_trend(1), 9, start = "fixed", gamma0 = -1), msg, fixed = TRUE)
  expect_error(dist_quantile(0.5, dfl_trend(-1), 4.5, start = "fixed", gamma0 = 2), msg, fixed = TRUE)
  expect_error(ltratio_cdf(0, "DK", 5, g0 = 1), msg, fixed = TRUE)
  expect_error(ltratio_pdf(0, dfl_perron("C", 0.5), 6, g0 = 0.3), msg, fixed = TRUE)
  expect_error(ltratio_icdf(0.05, "DT", 4.01, g0 = 1.5), msg, fixed = TRUE)
  expect_error(dist_cdf(-2, dfl_trend(0), c(-2, 5), start = "fixed", gamma0 = 1, vol = dfl_volpath(0.5, c(1, 2))), msg, fixed = TRUE)
  expect_true(is.finite(ltratio_cdf(0.5, "DU", 4, g0 = 1.5)))
  expect_identical(dist_cdf(c(-2, 0.5), dfl_trend(0), 9, start = "fixed", gamma0 = 0), dist_cdf(c(-2, 0.5), dfl_trend(0), 9))
  # (the old functions keep their range; the old engine's own warning that it may be off by 1e-5 there is expected)
  expect_true(is.finite(suppressWarnings(dist_cdf_old(-2, dfl_trend(0), 5, start = "fixed", gamma0 = 1))))
})

test_that("verified = TRUE checks by the old engines", {
  x <- c(-3, -2, -1)
  expect_no_warning(F <- ltratio_cdf(x, "DU", -5, verified = TRUE))
  expect_identical(F, ltratio_cdf(x, "DU", -5))
  expect_lt(max(abs(F - ltratio_cdf_old(x, "DU", -5, verified = TRUE, engine = "classical"))), 1e-9)
  expect_no_warning(G <- dist_cdf(x, dfl_perron("C", 0.5), -5, verified = TRUE))
  expect_identical(G, dist_cdf(x, dfl_perron("C", 0.5), -5))
  expect_no_warning(q <- dist_quantile(0.05, dfl_trend(1), -5, verified = TRUE))
  expect_lt(abs(dist_cdf_old(q, dfl_trend(1), -5) - 0.05), 1e-9)
  expect_no_warning(q2 <- ltratio_icdf(0.05, "DT", -5, verified = TRUE))
  expect_identical(q2, q)
  expect_error(ltratio_cdf(-2, "DK", 0, g0 = 2.5, verified = TRUE), "no second evaluation")
  expect_true(is.finite(ltratio_cdf(-2, "DK", 0, g0 = 2.5)))
})

test_that("a vector c, the point x*, a vector of points and the cache", {
  V <- dfl_volpath(c(0.3, 0.7), c(1, 2, 0.5)); cv <- c(-5, 0, -20); xs <- c(-4, -2.5, -1, 0.5)
  for (D in list(dfl_trend(0), dfl_trend(1), dfl_perron("C", 0.5))) {
    expect_lt(max(abs(dist_cdf(xs, D, cv, vol = V) - dist_cdf_old(xs, D, cv, vol = V))), 1e-10)
    expect_lt(max(abs(dist_pdf(xs, D, cv, vol = V) - dist_pdf_old(xs, D, cv, vol = V))), 1e-9)
  }
  expect_identical(ltratio_cdf(xs, "DU", cv, vol = V), dist_cdf(xs, dfl_trend(0), cv, vol = V))
  expect_error(dist_cdf(xs, dfl_trend(0), cv), "needs a volatility path")
  xst <- -2; xx <- c(xst * (1 - 1e-3), xst, xst * (1 + 1e-3), -4, -1, -0.05)
  F <- dist_cdf(xx, dfl_trend(-1), 0, c0 = 2); f <- dist_pdf(xx, dfl_trend(-1), 0, c0 = 2)
  Fc <- vapply(xx, function(x) ltratio_cdf_old(x, "DK", 0, c0 = 2, engine = "classical"), 0)
  expect_lt(max(abs(F - Fc)), 1e-10)
  expect_true(f[2] == Inf && all(is.finite(f[-2])))
  expect_identical(ltratio_pdf(-2 * sqrt(2), "DK", 0, c0 = 2, g0 = 1), Inf)
  x200 <- seq(-4, 1, length.out = 200)
  for (a in list(list(dfl_trend(0), -5, 0, NULL), list(dfl_trend(-1), 0, 2, NULL), list(dfl_trend(1), -10, 0, "stationary"))) {
    dfl_empty_caches()
    Fv <- dist_cdf(x200, a[[1]], a[[2]], a[[3]], a[[4]])
    expect_identical(Fv, vapply(x200, function(x) dist_cdf(x, a[[1]], a[[2]], a[[3]], a[[4]]), 0))
  }
  a <- ltratio_cdf(-2, "DT", -7)
  for (c in -1:-12) ltratio_cdf(-2, "DT", c)
  dfl_empty_caches()
  expect_identical(ltratio_cdf(-2, "DT", -7), a)
  expect_identical(ltratio_cdf(-2, dfl_trend(1), -7), a)
})

test_that("the quantiles beside the point at which the density is infinite", {
  # (no terms, c0 > 0: at x* = -sqrt(2 c0), where a step of Newton's method is zero for every p; -1.5 is the default start)
  D <- dfl_trend(-1)
  for (c0 in c(2, 1.125)) {
    xs <- -sqrt(2 * c0)
    Fs <- dist_cdf(xs, D, 0, c0)
    expect_identical(dist_pdf(xs, D, 0, c0), Inf)
    h <- 10^-(1:12)
    p <- sort(c(0.01, Fs - h, Fs, Fs + h, 0.9, 0.99))
    p <- p[p > 0 & p < 1]
    for (x0 in c(-1.5, xs, xs - 0.5, xs + 0.5)) {
      q <- dist_quantile(p, D, 0, c0, x0 = x0)
      f <- dist_pdf(q, D, 0, c0)
      f[!is.finite(f)] <- 100
      expect_lt(max(abs(dist_cdf(q, D, 0, c0) - p) - 2e-11 * pmax(1, abs(q)) * f), 1e-10)
      expect_gt(min(diff(q)), -2e-11)                                  # (each to the tolerance 1e-11)
    }
    expect_identical(ltratio_icdf(p, "DK", 0, c0), dist_quantile(p, D, 0, c0))
    p60 <- seq(0.01, 0.99, length.out = 60)                            # (enough of them for the shortcut)
    expect_lt(max(abs(dist_cdf(dist_quantile(p60, D, 0, c0), D, 0, c0) - p60)), 1e-10)
  }
})
