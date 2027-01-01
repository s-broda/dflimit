# the starts of the three t-ratios (the regression in one step, detrending first, GLS detrending) with and without regimes,
# GLS detrending with the first observation weighted, dfl_weight_first(), and the point-optimal statistic under a
# stationary start: against the values and the refusals of the Julia engine DFLimit.jl (ref/start_ref.txt; the functions of
# helper-start.R), and against four-digit values of the t-ratios and the envelopes

W <- function(D) dfl_weight_first(D)
cs4 <- c(-5, -10, -15, -20)
PB <- function() dfl_perron("B", 0.4)
near <- function(x, want) expect_lt(max(abs(as.vector(x) - want)), 6e-5)

start_check <- function(cran) {
  R <- start_ref()
  # (on CRAN without the slow lines: the coefficient statistic, its quantiles, the point-optimal statistic with a break in
  # slope, and the fixed starts whose guards trip under regimes or at 20 and more)
  slow <- grepl("^(C|Z|z|P[A-Za-z] 47|f 9) ", R$calls) | grepl("^[Ff] [0-9]+ [0-9]+ 1 [2-9][0-9]", R$calls) & !grepl("volatility path", R$calls)
  calls <- if (cran) R$calls[!slow] else R$calls
  for (s in calls) {
    cl <- start_call(s, R$D, R$V)
    label <- substr(s, 1, 60)
    w <- character()
    v <- function() withCallingHandlers(cl$value(), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
    if (is.null(cl$want)) {
      expect_error(v(), start_fragment(cl$err), fixed = TRUE, label = label)
    } else if (any(is.nan(cl$want))) {
      # (a guard of the formula trips, and no second method has a value: NaN with a warning)
      expect_identical(is.nan(v()), is.nan(cl$want), label = label)
      expect_match(w, "NaN is returned|table unresolved", all = FALSE, label = label)
    } else {
      expect_lte(max(abs(as.vector(v()) - cl$want) - cl$rt * abs(cl$want)), cl$at, label = label)
      expect_identical(w, character(), label = label)
    }
  }
  length(calls)
}

test_that("values and refusals of the Julia engine (the CRAN subset)", {
  expect_gt(start_check(TRUE), 130)
})

test_that("values and refusals of the Julia engine (every line)", {
  skip_on_cran()
  expect_equal(start_check(FALSE), 163)
})

test_that("GLS detrending with a stationary start: four-digit values", {
  T0 <- dfl_trend(0); T1 <- dfl_trend(1); PC <- dfl_perron("C", 0.6)
  q <- dist_quantile(0.05, T0, gls = -7)
  near(vapply(cs4, function(cc) dist_cdf(q, T0, cc, gls = -7, start = "stationary"), 0), c(0.1859, 0.4301, 0.6371, 0.7623))
  near(dist_cdf(dist_quantile(0.05, T1, gls = -13.5), T1, -20, gls = -13.5, start = "stationary"), 0.6884)
  near(dist_cdf(dist_quantile(0.05, PC, gls = -13.5), PC, -20, gls = -13.5, start = "stationary"), 0.5112)
  # (the case code DG has a zero start; the design takes every start)
  expect_error(ltratio_cdf(-3, "DG", -10, g0 = 1), "applies to cases DK, DU, DT only")
  expect_equal(ltratio_cdf(-3, T1, -10, g0 = 1, gls = -13.5), dist_cdf(-3, T1, -10, gls = -13.5, gamma0 = 1), tolerance = 1e-12)
})

test_that("GLS detrending with the first observation weighted: four-digit values", {
  T0 <- dfl_trend(0); T1 <- dfl_trend(1); q5 <- function(D, cb) dist_quantile(0.05, W(D), gls = cb)
  near(c(q5(T0, -10), q5(T1, -10), q5(T0, -15), q5(T1, -15)), c(-2.7367, -3.1725, -2.7796, -3.2395))
  pw <- function(D, cs) vapply(cs, function(cc) dist_cdf(q5(D, -10), W(D), cc, gls = -10, start = "stationary"), 0)
  near(pw(T0, cs4), c(0.1467, 0.3842, 0.6935, 0.9068))
  near(pw(T1, cs4), c(0.0972, 0.2378, 0.4759, 0.7334))
  near(c(q5(PB(), -10), pw(PB(), -10)), c(-3.5654, 0.1610))
  near(c(q5(dfl_perron("A", 0.5), -10), pw(dfl_perron("A", 0.5), -10)), c(-3.1725, 0.2378))
  near(c(q5(dfl_perron("C", 0.6), -10), pw(dfl_perron("C", 0.6), -10)), c(-3.5894, 0.1598))
})

test_that("the point-optimal statistic under a stationary start, an intercept", {
  D <- W(dfl_trend(0))
  near(pt_quantile(0.05, D, -10), 4.6452)
  near(pt_envelope(-10, D, start = "stationary"), 0.5147)
})

test_that("the point-optimal statistic under a stationary start: four-digit values", {
  skip_on_cran()
  q <- function(D) vapply(cs4, function(cb) pt_quantile(0.05, W(D), cb), 0)
  e <- function(D, cs = cs4) pt_envelope(cs, W(D), start = "stationary")
  T0 <- dfl_trend(0); T1 <- dfl_trend(1); PA <- dfl_perron("A", 0.5); PC <- dfl_perron("C", 0.6)
  near(q(T0), c(1.3105, 4.6452, 9.8667, 16.9439))
  near(q(T1), c(0.7649, 2.8476, 6.1543, 10.6588))
  near(q(PB()), c(0.5787, 2.1500, 4.6515, 8.0674))
  near(e(T0), c(0.1963, 0.5147, 0.8296, 0.9699))
  near(e(T1), c(0.1007, 0.2498, 0.4969, 0.7547))
  near(e(PB()), c(0.0779, 0.1626, 0.3214, 0.5397))
  near(e(PA), c(0.1007, 0.2498, 0.4969, 0.7547))
  near(e(PC), c(0.0779, 0.1626, 0.3214, 0.5397))
  near(vapply(c(-5, -15, -20), function(cc) as.vector(pt_power(cc, W(T0), -10, start = "stationary")), 0),
       c(0.1949, 0.8263, 0.9648))
  # (the envelope through power_envelope(); NaN and c >= 0 as before; the critical value does not depend on the start)
  expect_identical(as.vector(power_envelope(-5, W(T0), start = "stationary")), as.vector(e(T0, -5)))
  expect_equal(as.vector(e(T0, c(NaN, 0))), c(NaN, 0.05))
  expect_equal(pt_quantile(0.05, W(T0), -10, start = "stationary"), pt_quantile(0.05, W(T0), -10), tolerance = 1e-12)
})

test_that("dfl_weight_first() and the components first and weighted of a design", {
  T1 <- dfl_trend(1); xs <- c(-4, -3, -1.5, 0.3)
  w <- W(T1); f <- dfl_detrend_first(T1)
  expect_identical(list(T1$first, f$first, w$first), list(FALSE, TRUE, FALSE))
  expect_identical(list(T1$weighted, f$weighted, w$weighted), list(FALSE, FALSE, TRUE))
  expect_identical(w$name, paste(T1$name, "(first observation weighted)"))
  expect_identical(W(w), w)
  expect_error(W(f), "detrends first already")
  expect_error(dfl_detrend_first(w), "has no such regression")
  expect_output(print(w), "first observation weighted (with gls = cbar)", fixed = TRUE)
  expect_output(print(f), "the statistic that detrends first", fixed = TRUE)
  expect_false(any(grepl("statistic that detrends first", capture.output(print(w)), fixed = TRUE)))
  # designs of a version up to 0.6.0, without the component weighted: the values of 0.6.0
  old <- f; old$weighted <- NULL; old0 <- T1; old0$weighted <- NULL
  expect_named(unclass(old), c("br", "C", "K", "loc", "first", "name"))
  expect_equal(dist_cdf(c(-3.5, -2), old0, -10), c(0.148708993956544, 0.932815583399960), tolerance = 1e-9)
  A <- dfl_fdesign(function(r) r); A1 <- dfl_detrend_first(A); A$weighted <- NULL; A1$weighted <- NULL   # (two different laws)
  expect_equal(c(dist_cdf(-3, A, -10), dist_cdf(-3, A1, -10)), c(0.222307992708979, 0.222532600318685), tolerance = 1e-9)
  expect_identical(W(old0), w)
  expect_identical(dfl_detrend_first(old0), f)
  expect_error(W(old), "detrends first already")
  expect_output(print(old), "the statistic that detrends first", fixed = TRUE)
  expect_identical(dist_cdf(xs, old, -10), dist_cdf(xs, f, -10))
  expect_identical(dist_cdf(xs, old0, -10), dist_cdf(xs, T1, -10))
  expect_equal(dist_cdf(c(-3.5, -2), old, -10), c(0.148708993956543, 0.932815583399960), tolerance = 1e-9)
  # a weighted design is not one that detrends first, nor the design itself
  v <- dist_cdf(xs, w, -10, gls = -10)
  expect_gt(max(abs(v - dist_cdf(xs, T1, -10, gls = -10))), 1e-3)
  expect_error(dist_cdf(xs, f, -10, gls = -10), "detrends first already")
  both <- w; both$first <- TRUE
  expect_error(dist_cdf(xs, both, -10, gls = -10), "first and weighted cannot both be TRUE")
  expect_error(dfl_regmat(both, 5), "first and weighted cannot both be TRUE")
  for (bad in list(1L, 2, NA, "1", c(FALSE, TRUE))) {
    b <- T1; b$weighted <- bad
    expect_error(dist_cdf(-2, b, -5), "weighted must be TRUE or FALSE")
    expect_error(dfl_regmat(b, 5), "weighted must be TRUE or FALSE")
  }
  # with trend functions that vanish at the origin and a zero start the weight does not matter
  expect_equal(dist_cdf(xs, W(dfl_trend(-1)), -10, gls = -10), dist_cdf(xs, dfl_trend(-1), -10), tolerance = 1e-12)
})

test_that("the refusals of the interface", {
  T0 <- dfl_trend(0); T1 <- dfl_trend(1); V2 <- dfl_volpath(0.3, c(1, 3))
  expect_error(dist_cdf(-2, W(T1), -5), "give gls = cbar with it")
  expect_error(dist_quantile(0.05, W(T1), -5, gls = -10, gamma0 = 1), "fixed start that is not zero")
  expect_error(ltratio_cdf(-2, W(T1), -5, vol = V2), "give gls = cbar with it")
  expect_error(dist_cdf(-2, T1, -5, vol = V2, gamma0 = 1, verified = TRUE), "fixed start")
  expect_error(power_envelope(-5, PB(), start = "stationary"), "implemented for the zero start only")
  expect_error(power_envelope(-5, T0, start = "stationary"), "implemented for the zero start only")
  expect_error(power_envelope(-5, W(T0)), "start = \"stationary\"", fixed = TRUE)
  expect_error(power_envelope(-5, "DK", start = "stationary"), "apply to a design")
  expect_error(power_envelope(-5, "DK", gamma0 = 1), "apply to a design")
  expect_error(msb_cdf(0.2, T1, 0, start = "stationary"), "needs c < 0")
  expect_error(mza_cdf(-10, T1, 0, start = "stationary"), "needs c < 0")
  expect_error(local_power(-5, T1, gls = -13.5, start = "stationary"), "needs c < 0")
  expect_error(local_power(-5, T1, statistic = "coef", vol = V2), "vol applies to the t-ratio")
  # (the messages name the design and the arguments of the R interface)
  L <- dfl_fdesign(function(r) if (r < 0.5) 1 else 0, 0.5, name = "a level before the break")
  expect_error(dist_cdf(-2, L, -5, gls = -10, start = "stationary"), "a level before the break is such a design")
  expect_error(pt_cdf(3, W(dfl_trend(-1)), -10), "has no intercept")
})

test_that("the start and the regimes through the other functions", {
  T1 <- dfl_trend(1); V2 <- dfl_volpath(0.3, c(1, 3))
  q <- dist_quantile(0.05, T1, gls = -13.5, vol = V2)
  expect_equal(as.vector(local_power(c(-5, -10), T1, gls = -13.5, vol = V2)),
               vapply(c(-5, -10), function(cc) dist_cdf(q, T1, cc, gls = -13.5, vol = V2), 0), tolerance = 1e-9)
  # (one regime with a fixed start is the law without a path)
  expect_identical(dist_cdf(-2, T1, -5, gamma0 = 1, vol = dfl_volpath()), dist_cdf(-2, T1, -5, gamma0 = 1))
  expect_equal(dist_cdf(-2, T1, -5, gamma0 = 1, vol = dfl_volpath(0.4)), dist_cdf(-2, T1, -5, gamma0 = 1), tolerance = 1e-9)
  expect_equal(ltratio_cdf(-2, "DT", -5, g0 = 1, vol = V2), dist_cdf(-2, T1, -5, gamma0 = 1, vol = V2), tolerance = 1e-12)
})
