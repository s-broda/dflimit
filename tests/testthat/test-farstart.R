# fixed starts near zero and far from it: the t-ratio's distribution against values computed apart from the engine
# (ref/farstart_ref.txt), NaN with a warning where the formula does not reach, and no value from the old engines

far_design <- function(s) {
  if (startsWith(s, "first")) return(dfl_detrend_first(far_design(substring(s, 6L))))
  if (grepl("^[ABC]", s)) return(dfl_perron(substr(s, 1L, 1L), as.numeric(substring(s, 2L)) / 10))
  dfl_trend(c(none = -1L, mu = 0L, trend = 1L, quad = 2L)[[s]])
}

test_that("a fixed start near zero and far from it against the joint transform of U and V", {
  L <- readLines(test_path("ref", "farstart_ref.txt")); L <- L[!startsWith(L, "#")]
  sp <- do.call(rbind, strsplit(L, " ", fixed = TRUE)); key <- apply(sp[, 1:6], 1L, paste, collapse = " ")
  expect_length(unique(key), 48L)
  V3 <- dfl_volpath(c(0.3, 0.7), c(1, 2, 0.5))
  for (k in unique(key)) {
    i <- which(key == k); v <- as.numeric(sp[i[1], 2:6]); x <- as.numeric(sp[i, 7]); F <- as.numeric(sp[i, 8])
    D <- far_design(sp[i[1], 1]); vol <- if (v[4] == 1) V3; gls <- if (v[5] != 0) v[5]
    cdf <- function(x) dist_cdf(x, D, v[1], v[3], gamma0 = v[2], gls = gls, vol = vol, shortcuts = FALSE)
    expect_no_warning(G <- cdf(x))
    expect_lt(max(abs(G - F)), 1e-9, label = k)
    q <- dist_quantile(F[2], D, v[1], v[3], gamma0 = v[2], gls = gls, vol = vol, shortcuts = FALSE)
    expect_lt(abs(q - x[2]) / max(1, abs(x[2])), 1e-7, label = k)
    # (the density against the difference quotient of the distribution function, away from its peak at x*)
    y <- if (k == "none -10 3 10 0 0") x[1] else x[2]
    h <- 1e-3; G <- cdf(y + h * c(-2, -1, 1, 2)); f <- (8 * (G[3] - G[2]) - (G[4] - G[1])) / (12 * h)
    expect_lt(abs(dist_pdf(y, D, v[1], v[3], gamma0 = v[2], gls = gls, vol = vol, shortcuts = FALSE) / f - 1), 1e-6, label = k)
  }
  dfl_empty_caches()
})

test_that("where the guard trips with a fixed start the value is NaN, with a warning", {
  dfl_empty_caches()
  expect_warning(v <- dist_cdf(26, dfl_trend(-1), 1, gamma0 = 50), "NaN is returned"); expect_true(is.nan(v))
  # (at c = 0.5 and gamma0 = 40 the start's factor overflowed, and no longer does)
  expect_no_warning(v <- dist_cdf(26, dfl_trend(-1), 0.5, gamma0 = 40)); expect_lt(abs(v - 0.43734164136), 1e-10)
  expect_warning(v <- dist_pdf(9, dfl_trend(1), 3, 2, gamma0 = 20), "NaN is returned"); expect_true(is.nan(v))
  expect_warning(v <- ltratio_cdf(9, "DT", 3, 2, 20), "NaN is returned"); expect_true(is.nan(v))
  dfl_empty_caches()
})

test_that("near and far starts in one call are the calls one at a time", {
  D <- dfl_trend(0); g <- c(0, 1, 5, 20, 60)
  x <- vapply(g, function(v) dist_quantile(0.3, D, -10, gamma0 = v), 0)
  expect_identical(dist_cdf_each(x, D, -10, gamma0 = g), vapply(seq_along(g), function(i) dist_cdf(x[i], D, -10, gamma0 = g[i]), 0))
})
