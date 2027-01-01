# the law depends on the span of the trend functions alone: polynomial trends of high order against stored values from
# coefficients made in 256 bits (ref/spans_ref.txt), and laws above the unit root, with many trend functions and on the side
# on which the parabola turns against the values of DFLimit.jl (ref/nodes_ref.txt)

ref_lines <- function(f) { L <- readLines(test_path("ref", f)); do.call(rbind, strsplit(L[!startsWith(L, "#")], " ", fixed = TRUE)) }

test_that("polynomial trends in powers and in Legendre polynomials, orders 3 to 12", {
  sp <- ref_lines("spans_ref.txt"); key <- apply(sp[, 1:6], 1L, paste, collapse = " "); V2 <- dfl_volpath(0.4, c(1, 2.5))
  for (k in unique(key)) {
    i <- which(key == k); a <- as.numeric(sp[i[1], 2:6]); x <- as.numeric(sp[i, 7]); v <- as.numeric(sp[i, 8]); w <- sp[i[1], 1]
    for (make in if (w == "first") list(dfl_trend) else list(dfl_trend, dfl_ltrend)) {
      D <- make(a[1]); if (w == "first") D <- dfl_detrend_first(D)
      fn <- if (w == "f") dist_pdf else dist_cdf
      expect_no_warning(G <- fn(x, D, a[2], gamma0 = a[5], gls = if (a[4] != 0) a[4], vol = if (a[3] != 0) V2, shortcuts = FALSE))
      expect_lt(max(abs(G - v)), if (w == "f") 1e-8 else 1e-9, label = k)
    }
  }
  expect_lt(abs(dist_cdf(-4, dfl_trend(8)) - 0.7051), 5e-5)
  dfl_empty_caches()
})

test_that("dependent and zero trend functions, and the warning from order 14", {
  f <- function(D) dist_cdf(c(-3, -2), D, -5, shortcuts = FALSE)
  expect_lt(max(abs(f(dfl_fdesign(function(r) c(1, sin(8 * pi * r)^2, cos(8 * pi * r)^2))) - f(dfl_fdesign(function(r) c(1, cos(16 * pi * r)))))), 1e-11)
  expect_lt(max(abs(f(dfl_fdesign(function(r) c(1, r, 0))) - f(dfl_trend(1)))), 1e-11)
  dfl_empty_caches()
  expect_warning(v <- dist_cdf(c(-6, -5), dfl_trend(15)), "nearly linearly dependent")
  expect_lt(max(abs(v - dist_cdf(c(-6, -5), dfl_ltrend(15)))), 1e-9)
  dfl_empty_caches()
})

test_that("laws above the unit root, with many trend functions and on the turning side against DFLimit.jl", {
  sp <- ref_lines("nodes_ref.txt"); key <- apply(sp[, 1:7], 1L, paste, collapse = " "); V3 <- dfl_volpath(c(0.3, 0.7), c(1, 2, 0.6))
  design <- function(s) switch(substr(s, 1, 1), t = dfl_trend(as.integer(substring(s, 2))), L = dfl_ltrend(as.integer(substring(s, 2))),
                               dfl_perron(substr(s, 1, 1), as.numeric(strsplit(substring(s, 3), ",")[[1]])))
  for (k in unique(key)) {
    i <- which(key == k); a <- as.numeric(sp[i[1], 2:7]); x <- as.numeric(sp[i, 8]); D <- design(sp[i[1], 1])
    arg <- list(x, D, a[1], a[4], start = c("zero", "fixed", "stationary")[a[2] + 1], gamma0 = a[3], gls = if (a[5] != 0) a[5],
                vol = if (a[6] != 0) V3, shortcuts = FALSE)
    expect_lt(max(abs(do.call(dist_cdf, arg) - as.numeric(sp[i, 9]))), 1e-9, label = k)
    expect_lt(max(abs(do.call(dist_pdf, arg) - as.numeric(sp[i, 10]))), 1e-9, label = k)
  }
  dfl_empty_caches()
})
