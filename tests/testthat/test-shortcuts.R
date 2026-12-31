# The two shortcuts of the t-ratio's functions and their switch (dfl_shortcuts, the argument shortcuts), as
# c/dfl_test_short.c of dflimit-matlab checks them: against 110-bit values and against the method (shortcuts = FALSE)

# (the global setting for one expression, and as it was after it)
with_shortcuts <- function(on, expr) {
  old <- dfl_shortcuts(on)
  on.exit(dfl_shortcuts(old))
  expr
}
# the quantiles a against b: within 1e-9, or within tolF in the distribution function where the density f is small
expect_quantiles <- function(a, b, f, tolF) {
  d <- abs(a - b)
  expect_true(all(is.finite(d)))
  expect_lt(max(ifelse(d <= 1e-9, 0, d * f)), tolF)
}

test_that("the three laws without a parameter: fixed coefficients against 110-bit values and the method", {
  ref <- read_ref("classical_ref.txt", c("case", "q", "v"))
  p <- c(1e-5, 0.001, 0.01, 0.05, 0.1, 0.5, 0.9, 0.99, 0.9999)
  for (cas in c("DK", "DU", "DT")) {
    r <- ref[ref$case == cas, ]
    D <- dfl_trend(match(cas, c("DK", "DU", "DT")) - 2)
    F <- ltratio_cdf(r$q, cas, shortcuts = TRUE)
    expect_lt(max(abs(ifelse(r$q < 0, F, 1 - F) - r$v)), 1.01e-15)
    lo <- r$q < 0
    # (2e-14 in the C test; R reads the decimal q with an error in the last digit, which log F magnifies by its slope)
    expect_lt(max(abs(F[lo] / r$v[lo] - 1)), 5e-14)
    Fm <- ltratio_cdf(r$q, cas, shortcuts = FALSE)
    expect_lt(max(abs(F - Fm)), 1e-13)
    expect_false(identical(F, Fm))
    f <- ltratio_pdf(r$q, cas, shortcuts = TRUE)
    expect_true(all(f >= 0))
    expect_lt(max(abs(f - ltratio_pdf(r$q, cas, shortcuts = FALSE))), 2e-11)
    x <- seq(-9, 5, length.out = 700)
    Fx <- dist_cdf(x, D, shortcuts = TRUE)
    expect_identical(Fx, vapply(x, function(z) dist_cdf(z, D, shortcuts = TRUE), 0))
    expect_true(all(diff(Fx) >= 0))
    expect_identical(Fx, ltratio_cdf(x, cas, shortcuts = TRUE))
    q <- dist_quantile(p, D, shortcuts = TRUE)
    fq <- dist_pdf(q, D, shortcuts = TRUE)
    expect_lt(max(abs(dist_cdf(q, D, shortcuts = TRUE) - p) - 1e-10 * fq), 4e-16)
    expect_quantiles(q, dist_quantile(p, D, shortcuts = FALSE), fq, 1e-12)
    expect_identical(ltratio_icdf(p, cas, shortcuts = TRUE), q)
    expect_identical(dist_cdf_each(x, D, shortcuts = TRUE), Fx)
    expect_identical(dist_quantile_each(p, D, shortcuts = TRUE), q)
  }
})

test_that("many arguments of one law: polynomials against the method", {
  x <- c(seq(-9, 5, length.out = 1500), NaN, Inf, -Inf, -2, -60)
  p <- seq(0.001, 0.999, length.out = 60)
  V <- dfl_volpath(0.4, c(1, 3))
  laws <- list(list(D = dfl_trend(1), c = -10), list(D = dfl_perron("C", 0.3), c = -20), list(D = dfl_trend(1), c0 = 5),
               list(D = dfl_trend(0), c = -5, c0 = -5), list(D = dfl_trend(0), c = -5, start = "stationary"),
               list(D = dfl_trend(1), c = -5, gamma0 = 1), list(D = dfl_trend(-1), c = 1, c0 = 2),
               list(D = dfl_trend(1), gls = -13.5), list(D = dfl_trend(1), vol = V))
  for (k in seq_along(laws)) {
    call <- function(fn, v, on) do.call(fn, c(list(v), laws[[k]], shortcuts = on))
    F <- call(dist_cdf, x, TRUE)
    G <- call(dist_cdf, x, FALSE)
    expect_identical(F[1501:1503], c(NaN, 1, 0))
    expect_lt(max(abs(F - G), na.rm = TRUE), 2e-12)
    expect_false(identical(F, G))
    f <- call(dist_pdf, x, TRUE)
    g <- call(dist_pdf, x, FALSE)
    expect_identical(is.finite(f), is.finite(g))
    expect_lt(max(abs(f - g)[is.finite(g)]), 2e-11)
    # (few arguments: the method)
    u <- x[seq(1, 1500, by = 30)]
    expect_identical(call(dist_cdf, u, TRUE), call(dist_cdf, u, FALSE))
    # (from empty caches and after other calls: the same bits)
    dfl_empty_caches()
    expect_identical(call(dist_cdf, x, TRUE), F)
    q <- call(dist_quantile, p, TRUE)
    b <- call(dist_quantile, p, FALSE)
    expect_quantiles(q, b, call(dist_pdf, b, FALSE), 2e-12)
    # (the points of one law in a call for many laws)
    expect_identical(do.call(dist_cdf_each, c(list(list(x)), laws[[k]], shortcuts = TRUE))[[1L]], F)
    expect_identical(do.call(dist_cdf_each, c(list(list(x)), laws[[k]], shortcuts = FALSE))[[1L]], G)
  }
})

test_that("with the shortcuts off a long vector gives the values of the calls one after the other", {
  x <- seq(-4, 0, length.out = 300)
  for (c in c(0, -5)) {
    F <- dist_cdf(x, dfl_trend(0), c, shortcuts = FALSE)
    expect_identical(F, vapply(x, function(z) dist_cdf(z, dfl_trend(0), c, shortcuts = FALSE), 0))
    expect_identical(F, ltratio_cdf(x, "DU", c, shortcuts = FALSE))
    expect_identical(F, dist_cdf_each(list(x), dfl_trend(0), c, shortcuts = FALSE)[[1L]])
  }
})

test_that("the switch: for the session, for one call, and in every function that has it", {
  old <- dfl_shortcuts(TRUE)
  on.exit(dfl_shortcuts(old))
  expect_true(dfl_shortcuts())
  expect_true(withVisible(dfl_shortcuts())$visible)
  expect_false(withVisible(dfl_shortcuts(TRUE))$visible)
  expect_true(dfl_shortcuts(FALSE))          # (the setting before the call)
  expect_false(dfl_shortcuts())
  expect_false(dfl_shortcuts(TRUE))
  for (bad in list(NA, 1, "off", c(TRUE, FALSE))) expect_error(dfl_shortcuts(bad), "on must be TRUE or FALSE")
  expect_true(dfl_shortcuts())

  D <- dfl_trend(0)
  x <- -2.86
  xl <- seq(-4, -1, length.out = 400)
  pl <- seq(0.02, 0.98, length.out = 60)
  fns <- list(ltratio_cdf = function(...) ltratio_cdf(x, "DU", ...), ltratio_pdf = function(...) ltratio_pdf(x, "DU", ...),
              ltratio_icdf = function(...) ltratio_icdf(pl, "DU", ...),
              ltratio_icdf_info = function(...) ltratio_icdf(pl, "DU", info = TRUE, ...)$F,
              dist_cdf = function(...) dist_cdf(x, D, ...), dist_pdf = function(...) dist_pdf(x, D, ...),
              dist_quantile = function(...) dist_quantile(pl, D, ...),
              dist_cdf_each = function(...) dist_cdf_each(c(x, -2), D, ...),
              dist_quantile_each = function(...) dist_quantile_each(pl, D, ...),
              ltratio_cdf_long = function(...) ltratio_cdf(xl, "DU", -5, ...), ltratio_pdf_long = function(...) ltratio_pdf(xl, "DU", -5, ...),
              ltratio_icdf_many = function(...) ltratio_icdf(pl, "DU", -5, ...))
  for (nm in names(fns)) {
    f <- fns[[nm]]
    a <- f(shortcuts = TRUE)
    b <- f(shortcuts = FALSE)
    expect_false(identical(a, b), label = nm)
    expect_identical(with_shortcuts(TRUE, f()), a, label = nm)
    expect_identical(with_shortcuts(FALSE, f()), b, label = nm)
    expect_identical(with_shortcuts(FALSE, f(shortcuts = NULL)), b, label = nm)
    expect_identical(with_shortcuts(FALSE, f(shortcuts = TRUE)), a, label = nm)
    expect_error(f(shortcuts = "off"), "shortcuts must be TRUE or FALSE", label = nm)
    expect_true(dfl_shortcuts(), label = nm)
  }
})

test_that("the method where the shortcuts do not hold", {
  D <- dfl_trend(0)
  m <- function(...) dist_cdf(-2.86, D, ...)
  b <- m(shortcuts = FALSE)
  expect_identical(m(verified = TRUE, shortcuts = TRUE), b)
  expect_identical(ltratio_cdf(-2.86, "DU", verified = TRUE, shortcuts = TRUE), b)
  expect_identical(dist_quantile(0.05, D, x0 = -2, shortcuts = TRUE), dist_quantile(0.05, D, x0 = -2, shortcuts = FALSE))
  expect_identical(dist_quantile(0.05, D, tol = 1e-9, shortcuts = TRUE), dist_quantile(0.05, D, tol = 1e-9, shortcuts = FALSE))
  expect_identical(ltratio_icdf(0.05, "DU", tol = 1e-9, shortcuts = TRUE), ltratio_icdf(0.05, "DU", tol = 1e-9, shortcuts = FALSE))
  # (a normal component)
  x <- seq(-3, -1, length.out = 120)
  expect_identical(dist_cdf(x, D, -5, rho = 0.7, shortcuts = TRUE), dist_cdf(x, D, -5, rho = 0.7, shortcuts = FALSE))
  expect_error(dist_cdf(-2, D, rho = 0.7, shortcuts = 1), "shortcuts must be TRUE or FALSE")
})

test_that("a call that ends in an error leaves the switch as it was", {
  old <- dfl_shortcuts(TRUE)
  on.exit(dfl_shortcuts(old))
  D <- dfl_trend(0)
  for (on in c(TRUE, FALSE)) {
    dfl_shortcuts(on)
    want <- dist_cdf(-2.86, D, shortcuts = on)
    expect_error(ltratio_cdf(-2, "DU", 13, shortcuts = !on))
    expect_error(ltratio_pdf(-2, "DU", 13, shortcuts = !on))
    expect_error(ltratio_icdf(0.05, "DU", 13, shortcuts = !on))
    expect_error(dist_cdf(-2, D, 13, shortcuts = !on))
    expect_error(dist_quantile(0.05, D, 13, shortcuts = !on))
    expect_error(dist_cdf_each(-2, D, c(0, 13), shortcuts = !on))
    expect_identical(dfl_shortcuts(), on)
    expect_identical(dist_cdf(-2.86, D), want)
    expect_identical(ltratio_cdf(-2.86, "DU"), want)
  }
})
