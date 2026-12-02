# The regimes by two sweeps (the C engine's transform under volatility and persistence regimes whose cost is linear in
# the number of regimes, taken from six regimes on) and dfl_variance_profile(), the variance path estimated from a
# series with one regime per observation, against the values of the Julia engine DFLimit.jl (ref/step_ref.txt, a subset
# of c/test/step_ref.txt of dflimit-matlab, written by its c/test/step_ref.jl; the cases of test/extensions/order_n.jl
# and test/extensions/profile.jl of DFLimit.jl) and against a hand computation of the rule. The Treasury bill rate of
# the lead paper's illustration is ref/tb3ms.txt (681 observations). The tags sdval, sdlit and ststar of the reference
# file (the transform and t_*) are layers of the engine that the package does not reach and are not copied. On CRAN the
# p-values at the Treasury bill series and one line at 55 regimes; otherwise every line.

step_lines <- function() {
  l <- readLines(test_path("ref", "step_ref.txt"))
  l[!startsWith(l, "#")]
}
read_tb3ms <- function() {
  l <- readLines(test_path("ref", "tb3ms.txt"))
  as.numeric(l[!startsWith(l, "#") & nzchar(trimws(l))])
}
# the designs, paths and series of the reference file: list(D, P (list(breaks, omega)), S)
step_objects <- function(L) {
  D <- list(); P <- list(); S <- list()
  for (l in L) {
    w <- strsplit(l, " ", fixed = TRUE)[[1]]
    if (w[1] == "design") {
      D[[as.integer(w[2])]] <- if (w[3] == "trend") dfl_trend(as.integer(w[4])) else
        dfl_perron(w[4], as.numeric(w[5 + seq_len(as.integer(w[5]))]))
    } else if (w[1] == "path") {
      B <- as.integer(w[3])
      P[[as.integer(w[2])]] <- dfl_volpath(seq_len(B - 1) / B, as.numeric(w[3 + seq_len(B)]))
    } else if (w[1] == "series") {
      S[[as.integer(w[2])]] <- as.numeric(w[3 + seq_len(as.integer(w[3]))])
    }
  }
  S[[2]] <- read_tb3ms()
  list(D = D, P = P, S = S)
}
design_of <- function(O, did, first) if (first) dfl_detrend_first(O$D[[did]]) else O$D[[did]]

# the lines sval and squant: the regime calls at 18 and 55 regimes; <var> = did pid nc c_1..c_nc start gls first
regime_check <- function(cran) {
  L <- step_lines(); O <- step_objects(L); n <- 0L
  for (l in L) {
    w <- strsplit(l, " ", fixed = TRUE)[[1]]
    if (!(w[1] %in% c("sval", "squant"))) next
    k <- if (w[1] == "sval") 3L else 2L
    nc <- as.integer(w[k + 2]); j <- k + 3L + nc
    # (on CRAN: the distribution function of the linear trend at 55 regimes, zero start)
    if (cran && !(w[1] == "sval" && w[2] == "cdf" && w[k] == "1" && nc == 55L && w[j] == "0")) next
    cc <- as.numeric(w[k + 2L + seq_len(nc)]); g <- as.numeric(w[j + 1L])
    D <- design_of(O, as.integer(w[k]), w[j + 2L] == "1"); V <- O$P[[as.integer(w[k + 1L])]]
    st <- if (w[j] == "2") "stationary" else "zero"; gls <- if (is.nan(g)) NULL else g
    r <- as.numeric(w[(j + 3L):length(w)])
    if (w[1] == "sval") {
      nx <- r[2]; x <- r[2 + seq_len(nx)]; ref <- r[3 + nx + seq_len(nx)]; tol <- r[length(r)]
      f <- if (w[2] == "cdf") dist_cdf_old else dist_pdf_old
      got <- f(x, D, cc, c0 = r[1], start = st, gls = gls, vol = V)
    } else {
      got <- dist_quantile_old(r[2], D, cc, c0 = r[1], start = st, gls = gls, vol = V, x0 = r[3], tol = 1e-10)
      ref <- r[4]; tol <- r[5]
    }
    expect_lt(max(abs(got - ref)), tol, label = substr(l, 1, 60))
    n <- n + 1L
  }
  n
}

test_that("the regimes by two sweeps against the Julia engine at 55 regimes (the CRAN subset)", {
  expect_equal(regime_check(TRUE), 1L)
})

test_that("the regimes by two sweeps against the Julia engine at 18 and 55 regimes (every line)", {
  skip_on_cran()
  expect_equal(regime_check(FALSE), 39L)
})

test_that("many regimes: no cap on their number", {
  skip_on_cran()
  # (regimes of equal variance are the engine without regimes; a path with every regime cut in two is the same path)
  T1 <- dfl_trend(1); C5 <- dfl_perron("C", 0.4871)
  B <- 661
  V <- dfl_volpath(seq_len(B - 1) / B)
  expect_lt(abs(dist_cdf(-3.41, T1, 0, vol = V) - dist_cdf(-3.41, T1, 0)), 1e-10)
  expect_lt(abs(dist_cdf(-3.41, T1, -7, start = "stationary", vol = V) - dist_cdf(-3.41, T1, -7, start = "stationary")), 1e-10)
  expect_lt(abs(dist_quantile(0.05, T1, 0, vol = V, x0 = -3.4, tol = 1e-10) - dist_quantile(0.05, T1, 0, x0 = -3.4, tol = 1e-10)), 1e-8)
  om <- exp(1.3 * sin(1.7 * (1:400)) + 0.6 * cos(0.37 * (1:400)^2))
  V1 <- dfl_volpath((1:399) / 400, om); V2 <- dfl_volpath((1:799) / 800, rep(om, each = 2))
  for (a in list(list(D = T1, x = c(-4.6, -3.6, -2.6)), list(D = C5, x = c(-6, -5, -4)))) {
    F1 <- dist_cdf(a$x, a$D, 0, vol = V1)
    expect_lt(max(abs(F1 - dist_cdf(a$x, a$D, 0, vol = V2))), 1e-11)
    expect_true(all(diff(F1) > 0) && F1[1] > 0 && F1[3] < 1)
  }
})

test_that("dfl_variance_profile: the Treasury bill rate of the paper's illustration (the CRAN subset)", {
  y <- read_tb3ms()
  n <- length(y); lam <- 342 / 681; k <- 19
  expect_equal(n, 681L); expect_equal(y[1], 1.47); expect_equal(y[n], 3)
  # statistic, design, GLS, p-value at the profile (residuals "null"), 5% point, p-value with residuals "level"
  cases <- list(list(tau = -2.499932750929, D = dfl_trend(1), gls = NULL, p = 0.3923450517, q = -3.86927356, pl = 0.3966617779),
                list(tau = -5.263227741431, D = dfl_perron("C", lam), gls = NULL, p = 0.2174982635, q = -6.67741169, pl = 0.2028635445),
                list(tau = -4.821229928648, D = dfl_detrend_first(dfl_perron("B", lam)), gls = NULL, p = 0.0214146390,
                     q = -4.38783748, pl = 0.0217446875),
                list(tau = -4.526852214234, D = dfl_perron("B", lam), gls = -17.786784140969, p = 0.0192581862,
                     q = -4.04902412, pl = 0.0197593149))
  for (a in cases) {
    V <- dfl_variance_profile(y, a$D, lags = k)
    expect_s3_class(V, "dfl_volpath")
    expect_equal(length(V$om), n)
    expect_lt(abs(dist_cdf(a$tau, a$D, 0, gls = a$gls, vol = V) - a$p), 1e-7)
    e2 <- V$om^2
    expect_true(0.48 < sum(e2[343:378]) / sum(e2) && sum(e2[343:378]) / sum(e2) < 0.52)   # the 36 months from October 1979
  }
  Vc <- dfl_variance_profile(y, dfl_perron("C", lam), lags = k)
  expect_identical(Vc$om[343], Vc$om[344])
  expect_true(all(Vc$om[1:20] == Vc$om[1]))
  expect_lt(abs(dfl_variance_profile(y, dfl_trend(1), lags = k)$om[343] - 2.572141545798), 1e-9)
  expect_equal(Vc$breaks, (1:680) / 681)
  expect_lt(abs(sum(Vc$om^2) / n - 1), 1e-13)
})

test_that("dfl_variance_profile: the 5% points and the residuals \"level\" at the Treasury bill rate", {
  skip_on_cran()
  y <- read_tb3ms()
  lam <- 342 / 681; k <- 19
  cases <- list(list(tau = -2.499932750929, D = dfl_trend(1), gls = NULL, q = -3.86927356, pl = 0.3966617779),
                list(tau = -5.263227741431, D = dfl_perron("C", lam), gls = NULL, q = -6.67741169, pl = 0.2028635445),
                list(tau = -4.821229928648, D = dfl_detrend_first(dfl_perron("B", lam)), gls = NULL, q = -4.38783748,
                     pl = 0.0217446875),
                list(tau = -4.526852214234, D = dfl_perron("B", lam), gls = -17.786784140969, q = -4.04902412, pl = 0.0197593149))
  for (a in cases) {
    V <- dfl_variance_profile(y, a$D, lags = k)
    expect_lt(abs(dist_quantile(0.05, a$D, 0, gls = a$gls, vol = V, x0 = -4, tol = 1e-10) - a$q), 1e-7)
    VL <- dfl_variance_profile(y, a$D, lags = k, residuals = "level")
    expect_lt(abs(dist_cdf(a$tau, a$D, 0, gls = a$gls, vol = VL) - a$pl), 1e-7)
  }
  # (the lines pval and pquant of the reference file: the values of the Julia engine to their tolerances, 1e-9 and 1e-8)
  L <- step_lines(); O <- step_objects(L); n <- 0L
  for (l in L[startsWith(L, "pval ") | startsWith(L, "pquant ")]) {
    w <- strsplit(l, " ", fixed = TRUE)[[1]]; r <- as.numeric(w[-(1:7)])
    D <- design_of(O, as.integer(w[3]), w[4] == "1"); g <- as.numeric(w[5]); gls <- if (is.nan(g)) NULL else g
    V <- dfl_variance_profile(O$S[[as.integer(w[2])]], D, lags = as.integer(w[6]), residuals = if (w[7] == "0") "null" else "level")
    got <- if (w[1] == "pval") dist_cdf(r[1], D, 0, gls = gls, vol = V) else
      dist_quantile(r[1], D, 0, gls = gls, vol = V, x0 = r[2], tol = 1e-10)
    expect_lt(abs(got - r[length(r) - 1]), r[length(r)], label = l)
    n <- n + 1L
  }
  expect_equal(n, 12L)
})

test_that("dfl_variance_profile against the Julia engine (the lines prof)", {
  L <- step_lines(); O <- step_objects(L); n <- 0L
  for (l in L[startsWith(L, "prof ")]) {
    w <- strsplit(l, " ", fixed = TRUE)[[1]]
    sid <- as.integer(w[2]); D <- design_of(O, as.integer(w[3]), w[4] == "1")
    m <- as.integer(w[7]); om <- as.numeric(w[7 + seq_len(m)]); tol <- as.numeric(w[8 + m])
    V <- dfl_variance_profile(O$S[[sid]], D, lags = as.integer(w[5]), residuals = if (w[6] == "0") "null" else "level")
    expect_lt(max(abs(V$om - om)), tol * max(abs(om)), label = paste(w[1:7], collapse = " "))
    n <- n + 1L
  }
  expect_equal(n, 25L)
})

# the rule by hand (test/extensions/profile.jl of DFLimit.jl): X the trend functions at t = 1..n (columns), jump the
# observation that follows a jump of d (0: none); the squared residuals, and the standard deviations as dfl_volpath()
# scales them
byhand <- function(y, X, k, jump) {
  n <- length(y); dy <- diff(y); dX <- X[-1, , drop = FALSE] - X[-n, , drop = FALSE]
  dX <- dX[, apply(dX, 2, function(v) any(v != 0)), drop = FALSE]
  u <- if (ncol(dX)) qr.resid(qr(dX), dy) else dy                  # u[i] belongs to t = i + 1
  e2 <- numeric(n)
  if (k == 0) {
    e2[2:n] <- u^2
  } else {
    Z <- sapply(seq_len(k), function(j) u[(k + 1 - j):(n - 1 - j)]); v <- u[(k + 1):(n - 1)]
    e2[(k + 2):n] <- qr.resid(qr(Z), v)^2
  }
  if (jump > 0) e2[jump] <- e2[jump + 1]
  e2[1:(k + 1)] <- sum(e2[(k + 2):(2 * k + 2)]) / (k + 1)
  e2
}
scaled <- function(e2) sqrt(e2 / (sum(e2) / length(e2)))
rel <- function(a, b) max(abs(a - b)) / max(abs(b))

test_that("dfl_variance_profile: a known answer", {
  n <- 30; s <- (-1)^(2:n) * (1 + (2:n) / 10); s <- s - mean(s)          # increments about their mean
  y <- cumsum(c(2, 0.3 + s))
  V <- dfl_variance_profile(y, dfl_trend(1))
  expect_equal(length(V$om), n); expect_equal(V$lam, (0:n) / n)
  expect_lt(rel(V$om, scaled(c(s[1]^2, s^2))), 1e-10)
  expect_lt(abs(sum(V$om^2) / n - 1), 1e-13)
  # (an intercept alone: the differences themselves)
  expect_lt(rel(dfl_variance_profile(y, dfl_trend(0))$om, scaled(c((0.3 + s[1])^2, (0.3 + s)^2))), 1e-10)
  expect_lt(rel(dfl_variance_profile(y, dfl_trend(-1))$om, dfl_variance_profile(y, dfl_trend(0))$om), 1e-14)
})

test_that("dfl_variance_profile: the rule by hand, lags 0 and 2", {
  n <- 50; t <- 1:n; lam <- 0.4; T1 <- 20
  y <- cumsum(sin(3.1 * t) + 0.4 * cos(0.7 * t * t) + 0.02 * t); y[(T1 + 1):n] <- y[(T1 + 1):n] + 5   # a level shift after 20
  Xt <- cbind(1, t / n); Xc <- cbind(1, t / n, as.numeric(t > T1), pmax(t / n - lam, 0))
  for (k in c(0, 2)) {
    expect_lt(rel(dfl_variance_profile(y, dfl_trend(1), lags = k)$om, scaled(byhand(y, Xt, k, 0))), 1e-9)
    Vc <- dfl_variance_profile(y, dfl_perron("C", lam), lags = k)
    expect_lt(rel(Vc$om, scaled(byhand(y, Xc, k, T1 + 1))), 1e-9)
    expect_identical(Vc$om[T1 + 1], Vc$om[T1 + 2])                  # the observation after the break takes the next one's
    expect_true(all(Vc$om[1:(k + 1)] == Vc$om[1]))
    VA <- dfl_variance_profile(y, dfl_perron("A", lam), lags = k)
    expect_identical(VA$om[T1 + 1], VA$om[T1 + 2])
    # the size of the shift does not matter (the impulse fits it), nor do a level, a scale or a trend added to the series
    y2 <- y; y2[(T1 + 1):n] <- y2[(T1 + 1):n] - 17
    expect_lt(rel(dfl_variance_profile(y2, dfl_perron("C", lam), lags = k)$om, Vc$om), 1e-8)
    expect_lt(rel(dfl_variance_profile(3 * y + 7 + 0.5 * t, dfl_perron("C", lam), lags = k)$om, Vc$om), 1e-8)
    # the statistic that detrends first has the trend functions of its design
    expect_identical(dfl_variance_profile(y, dfl_detrend_first(dfl_perron("B", lam)), lags = k)$om,
                     dfl_variance_profile(y, dfl_perron("B", lam), lags = k)$om)
  }
  # residuals "level": the one-step regression with the lagged level, an impulse after the break and k lagged differences
  k <- 2; rows <- (k + 2):n
  Z <- cbind(Xc[rows, ], as.numeric(rows == T1 + 1), y[rows - 1], sapply(1:k, function(j) y[rows - j] - y[rows - j - 1]))
  e2 <- numeric(n); e2[rows] <- qr.resid(qr(Z), y[rows] - y[rows - 1])^2
  e2[T1 + 1] <- e2[T1 + 2]; e2[1:(k + 1)] <- sum(e2[(k + 2):(2 * k + 2)]) / (k + 1)
  VL <- dfl_variance_profile(y, dfl_perron("C", lam), lags = k, residuals = "level")
  expect_lt(rel(VL$om, scaled(e2)), 1e-8)
  expect_gt(max(abs(VL$om - dfl_variance_profile(y, dfl_perron("C", lam), lags = k)$om)), 1e-3)
})

test_that("dfl_variance_profile: the arguments", {
  y <- cumsum(sin(3.1 * (1:60)) + 0.4 * cos(0.7 * (1:60)^2))
  T1 <- dfl_trend(1)
  # (the refusals of the engine, as in DFLimit.jl)
  expect_error(dfl_variance_profile(y, T1, lags = -1), "negative")
  expect_error(dfl_variance_profile(c(y, NaN), T1), "finite")
  expect_error(dfl_variance_profile(c(y, NA), T1), "finite")
  expect_error(dfl_variance_profile(y[1:12], T1, lags = 4), "too few")
  expect_error(dfl_variance_profile(as.numeric(1:40), T1), "zero")                    # a series without noise
  expect_error(dfl_variance_profile(1:40, T1), "the residual of observation")
  # (the R function's own)
  expect_error(dfl_variance_profile(y, T1, residuals = "ols"), "residuals must be \"null\"", fixed = TRUE)
  expect_error(dfl_variance_profile(y, T1, residuals = c("null", "level")), "residuals must be")
  expect_error(dfl_variance_profile(y, T1, residuals = NA_character_), "residuals must be")
  expect_error(dfl_variance_profile(y, T1, lags = 1.5), "lags must be a single integer")
  expect_error(dfl_variance_profile(y, T1, lags = c(1, 2)), "lags must be a single integer")
  expect_error(dfl_variance_profile(as.character(y), T1), "numeric vector")
  expect_error(dfl_variance_profile(matrix(y, 30), T1), "numeric vector")
  expect_error(dfl_variance_profile(y, "DT"), "D must be a design")
  # integers, a one-column matrix and a time series are series
  expect_s3_class(dfl_variance_profile(as.integer(round(100 * y)), T1, lags = 1), "dfl_volpath")
  expect_identical(dfl_variance_profile(matrix(y, ncol = 1), T1, lags = 1)$om, dfl_variance_profile(y, T1, lags = 1)$om)
  expect_identical(dfl_variance_profile(stats::ts(y, frequency = 12), T1, lags = 1)$om, dfl_variance_profile(y, T1, lags = 1)$om)
})
