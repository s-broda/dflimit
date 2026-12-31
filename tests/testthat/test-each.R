# Many laws in one call (dist_cdf_each, dist_quantile_each: the C engine's dfl_det_dist_each and dfl_det_quantile_each)
# against the calls of dist_cdf() and dist_quantile() one after the other

# (a law evaluated at a few points only, from empty caches: the same operations, hence the same bits)
fresh <- function(expr) {
  dfl_empty_caches()
  expr
}
each_paths <- function(n = 120, m = 10) {
  t <- seq_len(n)
  lapply(seq_len(m), function(s) dfl_variance_profile(cumsum((1 + t / 50) * sin(t^2 + s)), dfl_trend(1), 1))
}

test_that("many variance paths: the values of the serial calls, with more laws than the cache holds and with fewer", {
  D <- dfl_trend(1)
  V <- each_paths()
  x <- seq(-4, -1.5, length.out = 10)
  p <- seq(0.01, 0.9, length.out = 10)
  F1 <- fresh(vapply(1:10, function(i) dist_cdf(x[i], D, vol = V[[i]]), 0))
  Q1 <- fresh(vapply(1:10, function(i) dist_quantile(p[i], D, vol = V[[i]]), 0))
  expect_identical(fresh(dist_cdf_each(x, D, vol = V)), F1)
  expect_identical(fresh(dist_quantile_each(p, D, vol = V)), Q1)
  expect_identical(fresh(dist_cdf_each(x[1:3], D, vol = V[1:3])), F1[1:3])
  expect_identical(dist_cdf_each(x[1:3], D, vol = V[1:3]), F1[1:3])       # (from the cache)
  # one thread and two
  ltratio_threads(1)
  on.exit(ltratio_threads(2))
  expect_identical(fresh(dist_cdf_each(x, D, vol = V)), F1)
})

test_that("each argument by law, against the serial calls", {
  D <- list(dfl_trend(-1), dfl_trend(0), dfl_trend(1), dfl_perron("C", 0.4), dfl_detrend_first(dfl_perron("B", 0.6)))
  cc <- c(0, -5, -10, -2.5, 1)
  c0 <- c(0, -5, 0, 2, 0)
  g0 <- c(0, 1, 0, 0.5, -1)
  x <- c(-1.9, -2, -3.4, -4, -2)
  p <- c(0.05, 0.5, 0.01, 0.95, 0.1)
  F1 <- vapply(1:5, function(i) fresh(dist_cdf(x[i], D[[i]], cc[i], c0[i], gamma0 = g0[i])), 0)
  Q1 <- vapply(1:5, function(i) fresh(dist_quantile(p[i], D[[i]], cc[i], c0[i], gamma0 = g0[i])), 0)
  expect_identical(fresh(dist_cdf_each(x, D, cc, c0, gamma0 = g0)), F1)
  expect_identical(fresh(dist_quantile_each(p, D, cc, c0, gamma0 = g0)), Q1)
  # the start, one for all laws; GLS detrending for some
  cs <- c(-1, -10, -20)
  expect_identical(fresh(dist_cdf_each(-2.5, dfl_trend(0), cs, start = "stationary")),
                   vapply(cs, function(b) fresh(dist_cdf(-2.5, dfl_trend(0), b, start = "stationary")), 0))
  gl <- list(NULL, -7, -13.5)
  expect_identical(fresh(dist_cdf_each(-2.5, dfl_trend(1), -5, gls = gl)),
                   vapply(gl, function(g) fresh(dist_cdf(-2.5, dfl_trend(1), -5, gls = g)), 0))
  expect_identical(fresh(dist_cdf_each(-2.5, dfl_trend(1), -5, gls = c(-7, -13.5))),
                   vapply(gl[2:3], function(g) fresh(dist_cdf(-2.5, dfl_trend(1), -5, gls = g)), 0))
  # one c per regime, one path for all laws or one a law, some without
  V <- dfl_volpath(0.3, c(1, 3))
  cl <- list(-5, c(0, -20), c(-3, -3))
  expect_identical(fresh(dist_cdf_each(-2.5, dfl_trend(0), cl, vol = V)),
                   vapply(cl, function(b) fresh(dist_cdf(-2.5, dfl_trend(0), b, vol = V)), 0))
  vl <- list(NULL, V, dfl_volpath(c(0.2, 0.7), c(2, 1, 0.5)))
  expect_identical(fresh(dist_quantile_each(0.05, dfl_trend(0), list(-5, c(0, -20), c(-3, 0, -10)), vol = vl)),
                   c(fresh(dist_quantile(0.05, dfl_trend(0), -5)), fresh(dist_quantile(0.05, dfl_trend(0), c(0, -20), vol = V)),
                     fresh(dist_quantile(0.05, dfl_trend(0), c(-3, 0, -10), vol = vl[[3]]))))
})

test_that("several points of a law, equal laws, the shape of the result", {
  D <- dfl_trend(0)
  r <- dist_cdf_each(list(c(a = -3, b = -2)), D, c(-5, 0))
  expect_type(r, "list")
  expect_length(r, 2L)
  expect_equal(r[[1]], dist_cdf(c(a = -3, b = -2), D, -5), tolerance = 1e-13)
  expect_equal(r[[2]], dist_cdf(c(a = -3, b = -2), D), tolerance = 1e-13)
  r <- dist_cdf_each(list(u = -3, v = numeric(0), w = c(-Inf, -2, Inf, NaN)), D, c(-5, 0, -1))
  expect_named(r, c("u", "v", "w"))
  expect_identical(lengths(r, use.names = FALSE), c(1L, 0L, 4L))
  expect_equal(r$w, c(0, dist_cdf(-2, D, -1), 1, NaN), tolerance = 1e-13)
  # equal laws, not next to each other
  expect_equal(dist_cdf_each(c(-2, -3, -3.5, -2.5), list(D, dfl_trend(1), D, dfl_trend(1))),
               c(dist_cdf(-2, D), dist_cdf(-3, dfl_trend(1)), dist_cdf(-3.5, D), dist_cdf(-2.5, dfl_trend(1))), tolerance = 1e-13)
  # the attributes of x where it has one element a law; non-finite points; one law; none
  x <- matrix(c(-3, -Inf, NaN, Inf), 2, dimnames = list(c("a", "b"), NULL))
  expect_equal(dist_cdf_each(x, D), dist_cdf(x, D), tolerance = 1e-13)
  expect_null(attributes(dist_cdf_each(c(u = -3), D, c(-5, 0))))
  expect_equal(dist_cdf_each(-3, D, -5), dist_cdf(-3, D, -5), tolerance = 1e-13)
  expect_identical(dist_cdf_each(numeric(0), D), numeric(0))
  expect_identical(dist_quantile_each(numeric(0), D), numeric(0))
  expect_equal(dist_quantile_each(c(a = 0.05, b = 0.5), D), dist_quantile(c(a = 0.05, b = 0.5), D), tolerance = 1e-10)
})

test_that("many laws: the errors name the law", {
  D <- dfl_trend(0)
  expect_error(dist_cdf_each(c(-3, -2), D, c(0, -1, -2)), "dist_cdf_each: the arguments must have one element a law.*2 \\(x\\), 3 \\(c\\)")
  expect_error(dist_quantile_each(1.5, D, c(0, -1)), "p must lie in (0, 1)", fixed = TRUE)
  expect_error(dist_cdf_each("a", D), "x must be numeric")
  expect_error(dist_cdf_each(-3, list(D, 1)), "D must be a design .*\\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, c(0, 50, 0)), "dist_cdf_each: .*\\(law 2 of 3\\)$")
  # (the law is numbered, not the point, with several points a law)
  expect_error(dist_cdf_each(list(c(-3, -2, -1)), D, c(0, 50, 0)), "\\(law 2 of 3\\)$")
  expect_error(dist_cdf_each(-3, D, c(0, NA)), "c must be a number.*\\(law 2 of 2\\)$|c must be a single number.*\\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, list(0, c(0, -1))), "needs a volatility path.*\\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, list(0, c(0, -1, -2)), vol = dfl_volpath(0.5)), "one value per regime.*\\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, vol = list(NULL, 1)), "vol must be a volatility path.*\\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, gls = c(-7, 7)), "gls must be negative.*\\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, -5, start = "stationary", gamma0 = c(0, 1)), "exclude each other \\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, c(-5, 0), start = "stationary"), "\\(law 2 of 2\\)$")
  expect_error(dist_cdf_each(-3, D, rho = 0.5), "unused argument")
})
