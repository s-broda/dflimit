# The general engine (any deterministic design) and the router over the two engines, against the values of the Julia
# engine DFLimit.jl (ref/det_ref.txt; see helper-det.R), and the calls that the engines refuse. On CRAN a subset of the
# lines (named by their computation, the first tokens of each line, below) is checked, about five seconds on two
# threads; otherwise every line (about seventy seconds).

det_cran <- c(
  # every constructor (perron A, two and three breaks, ltrend, fdesign, design_from_matrix, detrend_first), a cubic
  "val cdf 7 NaN 0 0 0 0 0 0 5 -5", "val pdf 7 NaN 0 0 0 0 0 0 5 -5", "val cdf 13 NaN 0 0 0 0 0 0 5 -5",
  "val cdf 14 NaN 0 0 0 0 0 0 5 -5", "val cdf 16 NaN 0 0 0 0 0 0 5 -5", "val cdf 18 NaN 0 0 0 0 0 0 5 -5",
  "val cdf 21 NaN 0 0 0 0 0 0 5 -5", "val cdf 10 NaN 0 0 0 0 0 0 5 -5", "val cdf 4 NaN 0 0 0 0 0 0 6 -4",
  # the three starts, GLS detrending, a local null value (and the tangency of case DK), the checked computation
  "val cdf 1 NaN 1 1.5 -5 0 0 0 4 -4", "val pdf 1 NaN 1 1.5 -5 0 0 0 4 -4", "val cdf 3 NaN 2 0 -10 0 0 0 4 -4",
  "val cdf 13 NaN 2 0 -5 0 0 0 4 -4", "val cdf 2 -7 0 0 -5 0 0 0 5 -3.5", "val pdf 2 -7 0 0 -5 0 0 0 5 -3.5",
  "val cdf 3 NaN 0 0 -5 3 0 0 5 -4.5", "val cdf 1 NaN 0 0 -10 2 0 0 5 -4.5", "val cdf 1 NaN 0 0 -5 2 0 0 1 -2",
  "val cdf 3 NaN 0 0 -5 0 1 0 2 -3",
  # each function of the general engine and each companion
  "val quant 1 NaN 0 0 0 0 0 -2 1 0.050000000000000003", "val coefcdf 2 NaN 0 0 0 0 0 0 4 -25",
  "val coefpdf 2 NaN 0 0 0 0 0 0 4 -25", "val coefq 2 NaN 0 0 0 0 0 -10 1 0.050000000000000003",
  "val mom 1 NaN 0 0 -50 0 0 4 4 1", "val lpow 3 NaN 0 0 0 0 0 0 2 -5",
  "val lincdf 1 NaN 0 0 -5 0 0 NaN 4 0.02", "val lincdf 1 NaN 0 0 0 0 0 0 4 -0.59999999999999998",
  "val linpdf 1 NaN 0 0 -5 0 0 NaN 4 0.02", "val linpdf 1 NaN 0 0 0 0 0 0 4 -0.59999999999999998",
  "val linq 1 NaN 0 0 0 0 0 -3.5 1 0.050000000000000003", "val adfcdf 2 NaN 0 0 0 0 0 0 3 -3",
  "val adfpdf 2 NaN 0 0 0 0 0 0 3 -3", "val adfq 2 NaN 0 0 0 0 0 -2 1 0.050000000000000003",
  "val env 1 NaN 0 0 0 0 0 0.050000000000000003 2 -5", "val ptcdf 2 -7 0 0 0 0 0 -7 4 2",
  "val ptpdf 2 -7 0 0 0 0 0 -7 4 2", "val lmcdf 3 NaN 0 0 -10 0 0 0 5 -3", "val lmq 3 NaN 0 0 0 0 0 0 1 0.050000000000000003",
  "val lmpow 8 NaN 0 0 0 0 0 0.050000000000000003 2 -5", "val mzacdf 3 -13.5 0 0 0 0 0 -13.5 4 -25",
  "val msbcdf 3 -13.5 0 0 0 0 0 -13.5 4 0.080000000000000002",
  "val msbq 3 -13.5 0 0 0 0 0 -13.5 1 0.050000000000000003",
  # the router: each function with engine auto (0), classical (1) and general (2); designs
  "route cdf 0 case 4 0 0 NaN -5 0 0 5 -3.5", "route cdf 1 case 4 0 0 NaN -5 0 0 5 -3.5",
  "route cdf 2 case 1 0 0 NaN -5 2 0 5 -3.5", "route pdf 0 case 4 0 0 NaN -5 0 0 5 -3.5",
  "route pdf 1 case 4 0 0 NaN -5 0 0 5 -3.5", "route pdf 2 case 1 0 0 NaN -5 2 0 5 -3.5",
  "route cdf 0 design 3 0 0 -13.5 -5 0 0 5 -3.5", "route cdf 1 design 3 0 0 -13.5 -5 0 0 5 -3.5",
  "route cdf 2 design 3 0 0 NaN -5 0 0 5 -3.5", "route cdf 0 design 9 0 0 NaN -5 0 0 5 -3.5",
  "route cdf 0 design 2 2 0 NaN -5 -5 0 5 -3.5",
  "route icdf 0 case 1 0 0 NaN 0 0 0 2 0.050000000000000003", "route icdf 2 case 1 0 0 NaN 0 0 0 2 0.050000000000000003",
  "route mom 0 case 2 0 0 NaN -5 0 0 1 4", "route mom 1 case 2 0 0 NaN -5 0 0 1 4", "route mom 2 case 2 0 0 NaN -5 0 0 1 4",
  "route coef 0 case 2 0 0 NaN 0 0 0 3 -20", "route coef 1 case 2 0 0 NaN 0 0 0 3 -20",
  "route coef 2 case 2 0 0 NaN 0 0 0 3 -20", "route coefq 2 case 2 0 0 NaN 0 0 0 1 0.050000000000000003",
  "route lin 0 case 1 0 0 NaN -5 0 NaN 3 0.02", "route lin 0 case 1 0 0 NaN 0 0 -3.5 3 -0.59999999999999998",
  "route lin 1 case 1 0 0 NaN 0 0 -3.5 3 -0.59999999999999998", "route lin 1 case 1 0 0 NaN -5 0 NaN 3 0.02",
  "route lin 2 case 1 0 0 NaN -5 0 NaN 3 0.02", "route lin 2 case 1 0 0 NaN 0 0 -3.5 3 -0.59999999999999998",
  "route lin 0 case 4 0 0 -13.5 0 0 -7.2999999999999998 3 -0.90000000000000002",
  "route lin 1 case 4 0 0 -13.5 0 0 -7.2999999999999998 3 -0.90000000000000002",
  "route lin 2 case 4 0 0 -13.5 0 0 -7.2999999999999998 3 -0.90000000000000002",
  "route env 0 case 1 0 0 NaN 0 0 0.050000000000000003 2 -5", "route env 1 case 4 0 0 NaN 0 0 0.050000000000000003 1 -5",
  "route env 2 case 1 0 0 NaN 0 0 0.050000000000000003 2 -5",
  "route adf 0 case 2 0 0 NaN 0 0 0 3 -3", "route adf 1 case 2 0 0 NaN 0 0 0 3 -3", "route adf 2 case 2 0 0 NaN 0 0 0 3 -3",
  "route adfpdf 0 case 2 0 0 NaN 0 0 0 3 -3", "route adfpdf 1 case 2 0 0 NaN 0 0 0 3 -3",
  "route adfpdf 2 case 2 0 0 NaN 0 0 0 3 -3",
  "route region1 0 case 1 0 0 NaN -5 0 -3.5 1 -0.26390000000000002",
  "route region1 1 case 1 0 0 NaN -5 0 -3.5 1 -0.26390000000000002",
  "route region1 2 case 1 0 0 NaN -5 0 -3.5 1 -0.26390000000000002",
  "route region2 0 case 1 0 0 NaN -7 0 0 1 -1.9408700000000001",
  "route region2 1 case 1 0 0 NaN -7 0 0 1 -1.9408700000000001",
  "route region2 2 case 1 0 0 NaN -7 0 0 1 -1.9408700000000001",
  # the repairs of November 2026: the LM statistic above the unit root (and refused above c = 10), the point-optimal
  # statistic refused where its grid does not resolve the transform, p and levels outside (0, 1) refused, the law of V
  # off its support, MSB and the envelopes at non-finite points, ADFmax and the regions with a fixed start through the
  # router (the general engine), the router's refusals
  "val lmcdf 3 NaN 0 0 5 0 0 0 4 -0.5", "val lmq 3 NaN 0 0 5 0 0 0 1 0.050000000000000003",
  "err lmcdf 3 NaN 0 0 11 0 0 0 1 -0.10000000000000001", "err ptcdfG 2 -7 0 0 3.1000000000000001 0 0 -7 3 4",
  "err quant 3 NaN 0 0 0 0 0 -2 1 1.5", "err ptq 3 -13.5 0 0 0 0 0 -13.5 1 0", "err lmq 3 NaN 0 0 0 0 0 0 1 NaN",
  "err ptpow 3 -13.5 0 0 0 0 0 -13.5 1 1.5", "err env 1 NaN 0 0 0 0 0 1.5 1 -5",
  "val lincdf 1 NaN 0 0 -5 0 0 NaN 5 -0.10000000000000001", "val linpdf 1 NaN 0 0 -5 0 0 NaN 5 -0.10000000000000001",
  "val msbcdf 3 -13.5 0 0 0 0 0 -13.5 4 NaN", "val env 1 NaN 0 0 0 0 0 0.050000000000000003 2 NaN",
  "route adf 0 case 2 1 1.5 NaN -5 0 0 3 -3", "route adfpdf 0 case 3 1 1 NaN -5 0 0 3 -3",
  "route adf 2 design 2 1 1.5 NaN -5 0 0 3 -3",
  "route region1 0 case 1 1 1.5 NaN -5 0 -3.5 1 -0.26390000000000002", "route region2 2 design 1 1 1.5 NaN -5 0 0 1 -2",
  "rerr adf 1 case 2 1 1.5 NaN -5 0 0 3 -3", "rerr adf 0 case 4 0 0 NaN -5 0 0 3 -3", "rerr cdf 0 case 2 0 0 -7 -5 0 0 1 -2",
  "rerr region1 1 case 1 1 1.5 NaN -5 0 -3.5 1 -0.26390000000000002", "rerr icdf 0 case 2 0 0 NaN -5 -1 0 1 1.5",
  "rerr env 0 case 1 0 0 NaN 0 0 1.5 1 -5")

det_key <- function(l) {
  w <- strsplit(l, " ", fixed = TRUE)[[1]]
  paste(w[seq_len(if (w[1] %in% c("val", "err")) 12L else 13L)], collapse = " ")
}

# the messages of the R functions where their own checks refuse a call before the engine sees it (an R check that
# fires first): the text of the line, or the R message
det_alt <- c("gls applies to a design" = "apply to a design", "level must lie in (0, 1)" = "must lie in (0, 1)")
# the error lines that the R interface cannot express: ADFmax with GLS detrending or a null value c0 != 0 (the R
# functions of ADFmax have neither argument)
det_skip <- function(l, v) {
  (startsWith(l, "err ") && v$fn %in% c("adfcdf", "adfpdf", "adfq") && (!is.nan(v$cb) || v$c0 != 0)) ||
    (startsWith(l, "rerr ") && v$fn %in% c("adf", "adfpdf") && !is.nan(v$gls))
}

# the lines (all, or those of det_cran): the values against their tolerances, the refused calls against their messages;
# the warnings of the engines are not checked here (the lines that the Julia engine flags as brittle have the tolerance
# 1e-6)
det_check_lines <- function(cran) {
  L <- det_ref_lines()
  D <- det_designs(L)
  tag <- sub(" .*", "", L)
  L <- L[tag %in% c("val", "route", "err", "rerr")]
  if (cran) {
    k <- vapply(L, det_key, "", USE.NAMES = FALSE)
    expect_true(all(det_cran %in% k), label = "every line of the CRAN subset is in ref/det_ref.txt")
    L <- L[k %in% det_cran]
  }
  n <- 0L
  for (l in L) {
    kind <- sub(" .*", "", l)
    v <- switch(kind, val = det_parse_val(l), route = det_parse_route(l), err = det_parse_err(l), rerr = det_parse_rerr(l))
    if (kind %in% c("err", "rerr")) {
      if (det_skip(l, v)) next
      msg <- tryCatch({
        suppressWarnings(if (kind == "err") det_eval_val(v, D) else det_eval_route(v, D))
        NA_character_
      }, error = conditionMessage)
      alt <- if (v$text %in% names(det_alt)) det_alt[[v$text]] else v$text
      expect(!is.na(msg) && (grepl(v$text, msg, fixed = TRUE) || grepl(alt, msg, fixed = TRUE)),
             sprintf("%s: %s", substr(l, 1, 90), if (is.na(msg)) "no error" else msg))
    } else {
      got <- suppressWarnings(if (kind == "val") det_eval_val(v, D) else det_eval_route(v, D))
      d <- det_dev(got, v$want, v$fn)
      expect(length(got) == length(v$want) && all(d <= v$tol),
             sprintf("%s: deviation %.3g above the tolerance %.1g", substr(l, 1, 90), max(d), v$tol))
    }
    dfl_empty_caches()
    n <- n + 1L
  }
  n
}

test_that("the general engine and the router reproduce the Julia values (a subset)", {
  expect_equal(det_check_lines(TRUE), length(det_cran))
})

test_that("the general engine and the router reproduce the Julia values (every line)", {
  skip_on_cran()
  expect_gt(det_check_lines(FALSE), 540)
})

test_that("the constructors make the designs of the Julia engine", {
  D <- dfl_perron("C", c(0.7, 0.3))
  expect_s3_class(D, "dfl_design")
  expect_identical(D$br, c(0, 0.3, 0.7, 1))
  expect_identical(c(D$K, nrow(D$C), ncol(D$C)), c(6L, 2L, 18L))
  expect_output(print(D), "Perron's model C, lambda = 0.3, 0.7")
  expect_output(print(D), "6 regressors, 3 pieces")
  expect_identical(dfl_trend(-1)$K, 0L)
  expect_identical(dfl_trend(1)$C, diag(2))
  expect_equal(dfl_regmat(dfl_trend(1), 4), cbind(1, (1:4) / 4))
  X <- dfl_regmat(dfl_perron("A", 0.4), 50)
  expect_equal(X[, 3], as.numeric(1:50 > 20))
  # the break detected and the break given, and a dependent column dropped
  D1 <- dfl_design_from_matrix(X)
  D2 <- dfl_design_from_matrix(X, breaks = 20)
  expect_equal(D1$br, c(0, 0.4, 1))
  expect_equal(D1$C, D2$C, tolerance = 1e-12)
  expect_warning(D3 <- dfl_design_from_matrix(cbind(X, 2 * X[, 2])), "linearly dependent")
  expect_identical(D3$K, 3L)
  expect_true(dfl_detrend_first(dfl_trend(1))$first)
  expect_output(print(dfl_detrend_first(dfl_trend(1))), "detrends first")
  # the same span in the Legendre basis and from a function: the same statistic
  F1 <- dist_cdf(c(-3.5, -2), dfl_trend(2))
  expect_equal(dist_cdf(c(-3.5, -2), dfl_ltrend(2)), F1, tolerance = 1e-10)
  expect_equal(dist_cdf(c(-3.5, -2), dfl_fdesign(function(r) c(1, r, r^2))), F1, tolerance = 1e-10)
  expect_identical(dfl_fdesign(function(r) c(1, r), name = "line")$name, "line")
})

test_that("dfl_jumps: the breaks at which a design jumps, by the engine's rule (as in C, MATLAB and Python)", {
  lev_slope <- dfl_fdesign(function(r) c(1, r, r > 0.3, max(r - 0.7, 0)), breaks = c(0.3, 0.7))
  trig <- dfl_fdesign(function(r) c(1, sin(2 * pi * r), cos(2 * pi * r)))
  expect_gt(length(trig$br), 2L)                              # (computational breaks)
  none <- numeric(0)
  expect_identical(dfl_jumps(dfl_trend(1)), none)
  expect_identical(dfl_jumps(dfl_trend(-1)), none)
  expect_identical(dfl_jumps(dfl_perron("A", 0.3)), 0.3)
  expect_identical(dfl_jumps(dfl_perron("B", 0.3)), none)
  expect_identical(dfl_jumps(dfl_perron("C", 0.3)), 0.3)
  expect_identical(dfl_jumps(lev_slope), 0.3)
  expect_identical(dfl_jumps(trig), none)
  expect_identical(dfl_jumps(dfl_detrend_first(dfl_perron("C", 0.3))), 0.3)
  expect_identical(dfl_jumps(dfl_detrend_first(dfl_perron("B", 0.3))), none)
  expect_identical(dfl_jumps(dfl_perron("A", c(0.25, 0.5, 0.75))), c(0.25, 0.5, 0.75))
  # (the computational breaks of a Legendre basis of high degree and of a regressor with large values are no jumps)
  expect_gt(length(dfl_ltrend(8)$br), 2L)
  for (p in c(8, 20, 30)) expect_identical(dfl_jumps(dfl_ltrend(p)), none)
  expect_identical(dfl_jumps(dfl_fdesign(function(r) c(1, exp(20 * r)))), none)
  expect_identical(dfl_jumps(dfl_fdesign(function(r) c(1, 1e8 + (r > 0.5)), breaks = 0.5)), 0.5)
  expect_error(dfl_jumps(1), "must be a design")
})

test_that("the distribution function stays in [0, 1] far in the tails", {
  # (the C engine sets the rounding's up to 1e-10 outside to 0 or 1; before, case DT with g0 = 1.5 at c = -50 gave
  # F(-20) = -1.9e-12 and F(20) = 1 + 1.4e-12)
  x <- c(-100, -50, -20, -10, 10, 20, 50, 100)
  F <- c(ltratio_cdf(x, "DT", -50, g0 = 1.5), ltratio_cdf(x, "DG", 5, c0 = 2), dist_cdf(x, dfl_perron("A", 0.3), 5, c0 = 2))
  expect_true(all(F >= 0 & F <= 1))
  expect_identical(dist_cdf(c(-Inf, Inf, NaN), dfl_trend(1)), c(0, 1, NaN))
})

test_that("the constructors check their arguments; errors of the engine and of the function become R errors", {
  expect_error(dfl_trend(-2), "p >= -1")
  expect_error(dfl_trend(0.5), "single integer")
  expect_error(dfl_perron("D", 0.5), "model must be")
  expect_error(dfl_perron("A", 1.2), "0 < lambda_1 < ... < lambda_q < 1", fixed = TRUE)
  expect_error(dfl_ltrend(-1), "p >= 0")
  expect_error(dfl_fdesign(function(r) stop("no value here"), K = 2), "no value here")
  expect_error(dfl_fdesign(function(r) if (r > 0.7) c(NA, r) else c(1, r)), "not finite")
  expect_error(dfl_fdesign(function(r) if (r > 0.7) 1 else c(1, r)), "does not return 2 numbers")
  expect_error(dfl_fdesign(function(r) c(1, r), breaks = 1.5), "strictly inside")
  expect_error(dfl_fdesign(function(r) c(1, abs(r - 0.5))), "do not fall below")
  pulse <- cbind(1, as.numeric(1:100 == 50))
  expect_error(dfl_design_from_matrix(pulse))
  expect_error(dfl_design_from_matrix(matrix(1:4, 2), breaks = 3), "breaks must be")
  expect_error(dfl_detrend_first(1), "must be a design")
  expect_error(dist_cdf(0, "DU"), "must be a design")
  bad <- dfl_trend(1)
  bad$C <- bad$C[, 1, drop = FALSE]
  expect_error(dist_cdf(0, bad), "coefficient matrix")
})

test_that("the rules of one evaluation of the paths (rule; November 2026)", {
  # the thin rule within the criterion of the rule of before (7.6e-10 in F and 4e-9 of the peak in f on a dense grid; the
  # values of every rule against DFLimit.jl are lines of ref/det_ref.txt, 'cdf#thin' and so on)
  D <- dfl_trend(1); x <- c(-3.5, -2.3, -0.7, 0.4)
  expect_lt(max(abs(dist_cdf(x, D, -5, c0 = 2) - dist_cdf_old(x, D, -5, c0 = 2, rule = "present"))), 1e-9)
  expect_lt(max(abs(dist_pdf(x, D, -5, c0 = 2) - dist_pdf_old(x, D, -5, c0 = 2, rule = "present"))), 1e-8)
  expect_lt(abs(dist_quantile(0.05, D, -5, c0 = 2) - dist_quantile_old(0.05, D, -5, c0 = 2, rule = "present")), 1e-8)
  # the fixed start of case DK near the unit root in the upper tail (the placement of the paths at every c)
  expect_lt(max(abs(dist_cdf(c(9.732, 12, 20), dfl_trend(-1), 0, start = "fixed", gamma0 = 1) - 1)), 1e-10)
  expect_equal(ltratio_cdf(45.11, "DK", 0.5, c0 = -10, g0 = 1), 0.99981515720, tolerance = 1e-10)
  expect_error(dist_cdf_old(0, D, rule = "finest"), "rule must be")
  expect_error(dist_quantile_old(0.05, D, rule = 1), "rule must be")
})

test_that("the starts, GLS detrending and the options are checked", {
  D <- dfl_trend(0)
  expect_error(dist_cdf(0, D, 1, start = "stationary"), "stationary start needs c < 0")
  expect_error(dist_cdf(0, D, start = "random"), "start must be")
  expect_error(dist_cdf(0, D, start = "zero", gamma0 = 1), "exclude each other")
  expect_error(dist_cdf(0, D, -5, start = "stationary", gamma0 = 1), "exclude each other")
  expect_error(dist_cdf(0, D, gls = 1), "gls must be negative")
  expect_error(dist_quantile(1, D), "(0, 1)", fixed = TRUE)
  expect_error(dist_moments(2, dfl_detrend_first(D)), "not implemented")
  expect_error(lm_cdf(-2, D), "no trend function that vanishes at the origin")
  expect_error(pt_cdf(2, D, cbar = 1), "cbar must be negative")
  expect_error(region_prob(list(type = "wap", k = 1, omega = 1), D), "line\" or \"parabola")
  expect_error(ltratio_cdf(0, "DU", start = "stationary"), "apply to a design")
  expect_error(ltratio_cdf_old(0, "DU", engine = "fast"), "engine must be")
  expect_error(ltratio_cdf_old(0, dfl_perron("A", 0.5), engine = "classical"), "engine = \"classical\"")
  expect_error(ltratio_cdf_old(0, "DU", method = "double", engine = "general"), "representation of the classical engine")
  expect_error(adfmax_cdf(0, dfl_perron("A", 0.5), engine = "classical"), "ADFmax of the classical engine")
  expect_error(ltratio_lincdf(0, 1, dfl_perron("A", 0.5), engine = "classical"), "cases DK and DG only")
  expect_error(ltratio_region(list(type = "line", a = 1, b = 0), dfl_trend(0), engine = "classical"), "case DK only")
  expect_error(ltratio_region(list(type = "line", a = 1, b = 0, v0 = 0.1), "DK", engine = "general"), "v0")
  # engine "auto": the parabola as the C router takes it (the general engine at c0 = 0 for -20 <= c <= 0, the classical
  # engine elsewhere and with v0); with a design that is case DK the argument engine is kept
  par <- list(type = "parabola", x = -1.94)
  expect_identical(ltratio_region(par, "DK", -7), ltratio_region(par, "DK", -7, engine = "general"))
  expect_identical(ltratio_region(par, dfl_trend(-1), -7), ltratio_region(par, "DK", -7, engine = "general"))
  expect_identical(ltratio_region(par, "DK", -30), ltratio_region(par, "DK", -30, engine = "classical"))
  expect_identical(ltratio_region(c(par, c0 = -2), "DK", -7), ltratio_region(c(par, c0 = -2), "DK", -7, engine = "classical"))
  expect_identical(ltratio_region(c(par, v0 = 0), "DK", -7), ltratio_region(c(par, v0 = 0), "DK", -7, engine = "classical"))
  expect_identical(ltratio_region(par, dfl_trend(-1), -7, engine = "classical"), ltratio_region(par, "DK", -7, engine = "classical"))
  expect_lt(abs(ltratio_region(par, "DK", -7) - ltratio_region(par, "DK", -7, engine = "classical")), 1e-10)
})

test_that("engine = classical gives the classical values; the default (auto) agrees with them", {
  # (i) engine = "classical" for a case code is the classical entry point, the values of the earlier versions, and a
  # design of a classical case gives the same; (ii) the default, engine = "auto" also for a case code, agrees with them to
  # the accuracy of the reference values (1e-9; values computed by separate calls are compared to rounding: with threads
  # the order of summation may differ by one ulp)
  expect_identical <- function(a, b) expect_equal(a, b, tolerance = 1e-14)
  expect_close <- function(a, b) expect_lt(max(abs(a - b)), 1e-9)
  x <- c(-3, -2, -1)
  F <- ltratio_cdf_old(x, "DU", -5, engine = "classical")
  expect_identical(ltratio_cdf_old(x, dfl_trend(0), -5, engine = "classical"), F)
  expect_identical(ltratio_pdf_old(x, dfl_trend(1), -5, start = "stationary", engine = "classical"), ltratio_pdf_old(x, "ST", -5, engine = "classical"))
  expect_identical(ltratio_cdf_old(x, dfl_trend(1), -5, gls = -13.5, engine = "classical"), ltratio_cdf_old(x, "DG", -5, engine = "classical"))
  expect_identical(ltratio_mom(2, dfl_trend(-1), -5, g0 = 1, engine = "classical"), ltratio_mom(2, "DK", -5, g0 = 1, engine = "classical"))
  expect_identical(coef_cdf(-10, dfl_trend(0), engine = "classical"), coef_cdf(-10, "DU", engine = "classical"))
  expect_identical(ltratio_lincdf(-0.2639, -3.5, dfl_trend(-1), -7, engine = "classical"),
                   ltratio_lincdf(-0.2639, -3.5, "DK", -7, engine = "classical"))
  expect_identical(power_envelope(-7, dfl_trend(0), engine = "classical"), power_envelope(-7, "DK", engine = "classical"))
  # (ii) on the same calls the default agrees with the classical engine
  expect_close(ltratio_cdf(x, "DU", -5), F)
  expect_close(ltratio_pdf(x, "ST", -5), ltratio_pdf_old(x, "ST", -5, engine = "classical"))
  expect_close(ltratio_cdf(x, "DG", -5), ltratio_cdf_old(x, "DG", -5, engine = "classical"))
  expect_close(ltratio_mom(2, "DK", -5, g0 = 1) / ltratio_mom(2, "DK", -5, g0 = 1, engine = "classical"), 1)
  expect_close(coef_cdf(-10, "DU"), coef_cdf(-10, "DU", engine = "classical"))
  expect_close(ltratio_lincdf(-0.2639, -3.5, "DK", -7), ltratio_lincdf(-0.2639, -3.5, "DK", -7, engine = "classical"))
  expect_close(power_envelope(-7, "DK"), power_envelope(-7, "DK", engine = "classical"))
  expect_close(ltratio_icdf(c(0.05, 0.5), "DT"), ltratio_icdf_old(c(0.05, 0.5), "DT", engine = "classical"))
  expect_close(adfmax_cdf(-2.5, "DU", -5), adfmax_cdf(-2.5, "DU", -5, engine = "classical"))
  # the default for a case code is engine = "auto", as for a design
  expect_identical(ltratio_cdf_old(x, "DU", -5), ltratio_cdf_old(x, "DU", -5, engine = "auto"))
  # a design that is a classical case takes the router's rule, as the case code with engine = "auto"
  expect_identical(ltratio_cdf_old(x, dfl_trend(0), -5), ltratio_cdf_old(x, "DU", -5, engine = "auto"))
  expect_identical(ltratio_cdf_old(x, dfl_trend(0), -5, c0 = 2), ltratio_cdf_old(x, "DU", -5, c0 = 2, engine = "auto"))
  # the general engine, through the router and on its own
  expect_identical(ltratio_cdf_old(x, "DT", -5, engine = "general"), dist_cdf_old(x, dfl_trend(1), -5))
  expect_equal(ltratio_cdf_old(x, "DT", -5, engine = "general"), ltratio_cdf(x, "DT", -5), tolerance = 1e-9)
  # the moments of a design of case DG: the general engine (the classical engine has none)
  expect_error(ltratio_mom(2, "DG"), "not available")
  expect_equal(ltratio_mom(2, dfl_trend(1), gls = -13.5), dist_moments(2, dfl_trend(1), gls = -13.5))
})

test_that("the companions agree with each other", {
  D <- dfl_trend(0)
  q <- pt_quantile(0.05, D, -7)
  p <- pt_power(-7, D, -7)
  expect_equal(attr(p, "critical"), q, tolerance = 1e-8)
  expect_equal(as.numeric(p), pt_cdf(q, D, -7, -7), tolerance = 1e-8)
  expect_equal(pt_envelope(c(-7, 0, NaN), D), c(as.numeric(p), 0.05, NaN), tolerance = 1e-8)
  # (power_envelope with a design other than a trend of order -1, 0, 1: the envelope of its point-optimal statistic)
  expect_identical(power_envelope(c(0, NaN), dfl_perron("A", 0.5)), c(0.05, NaN))
  expect_equal(pt_cdf(c(-Inf, Inf, NaN), D, -7), c(0, 1, NaN))
  expect_equal(msb_cdf(c(-Inf, 0, Inf, NaN), dfl_trend(1)), c(0, 0, 1, NaN))
  expect_equal(lm_cdf(c(-Inf, 1, NaN), dfl_trend(1)), c(0, 1, NaN))
  # the law of V below its support, by the general engine and through the router
  expect_identical(v_cdf(c(-1, -Inf), D), c(0, 0))
  expect_identical(v_pdf(-1, D), 0)
  expect_identical(ltratio_lincdf(-1, NaN, "DK", engine = "general"), 0)
  P <- lm_power(-5, dfl_trend(1))
  expect_equal(attr(P, "critical"), lm_quantile(0.05, dfl_trend(1)), tolerance = 1e-12)
  expect_equal(as.numeric(P), lm_cdf(attr(P, "critical"), dfl_trend(1), -5), tolerance = 1e-12)
})

test_that("ADFmax with a fixed start takes the general engine; the classical engine refuses it", {
  # (about 3 s of processor time on two threads: not on CRAN, where the whole check of the package has ten
  # minutes; run in full locally and on GitHub Actions)
  skip_on_cran()
  x <- c(-3, -2.4, -1.5)
  F <- adfmax_cdf(x, "DU", -5, g0 = 1.5)
  expect_equal(F, adfmax_cdf(x, dfl_trend(0), -5, g0 = 1.5, engine = "general"), tolerance = 1e-14)
  expect_equal(F, adfmax_cdf(x, dfl_trend(0), -5, start = "fixed", g0 = 1.5), tolerance = 1e-14)
  # (the zero start is a different law: the fixed start is not dropped)
  expect_gt(max(abs(F - adfmax_cdf(x, "DU", -5))), 1e-3)
  expect_error(adfmax_cdf(x, "DU", -5, g0 = 1.5, engine = "classical"), "with a zero or a stationary start")
  expect_error(adfmax_cdf(x, dfl_trend(0), -5, g0 = 1.5, engine = "classical"), "with a zero or a stationary start")
  expect_error(adfmax_cdf(x, "SU", -5, g0 = 1.5), "exclude each other")
  q <- adfmax_icdf(0.5, "DU", -5, g0 = 1.5)
  expect_equal(adfmax_cdf(q, "DU", -5, g0 = 1.5), 0.5, tolerance = 1e-9)
  expect_equal(adfmax_quantile(0.5, dfl_trend(0), -5, gamma0 = 1.5), q, tolerance = 1e-8)
})

test_that("the regions and the linear form keep a fixed start of a design (the general engine)", {
  bnd <- list(type = "line", a = -3.5, b = -0.2639)
  P <- ltratio_region(bnd, "DK", -5, g0 = 1.5)
  expect_equal(P, ltratio_region(bnd, dfl_trend(-1), -5, g0 = 1.5), tolerance = 1e-14)
  expect_equal(P, region_prob(bnd, dfl_trend(-1), -5, gamma0 = 1.5), tolerance = 1e-14)
  expect_gt(abs(P - ltratio_region(bnd, "DK", -5)), 0.1)
  # (the design is case DK with a fixed start: by default the single inversion of Bao and Kan, the general engine with
  # method = "engine")
  expect_equal(ltratio_lincdf(-0.2639, -3.5, dfl_trend(-1), -5, g0 = 1.5, method = "engine"), P, tolerance = 1e-14)
  expect_equal(ltratio_lincdf(-0.2639, -3.5, dfl_trend(-1), -5, g0 = 1.5), P, tolerance = 1e-10)
  expect_error(ltratio_region(bnd, "DK", -5, g0 = 1.5, engine = "classical"), "case DK only")
})

test_that("the refusals of the general engine are R errors", {
  D <- dfl_trend(1)
  expect_error(lm_cdf(-1, D, 11), "must be at most 10")
  expect_error(lm_power(c(-5, 11), D), "must be at most 10")
  # (the fixed grid of the point-optimal statistic, method = "grid" or N given; the default up to c = 4, the single
  # inversion of Bao and Kan, has no such refusals)
  expect_error(pt_cdf(4, D, -13.5, 3.7, method = "grid"), "does not resolve")
  expect_error(pt_cdf(1e5, D, -13.5, N = 60000), "beyond the range")
  expect_error(pt_cdf(4, D, -13.5, method = "fast"), "method must be")
  expect_error(pt_cdf(4, D, -13.5, method = "inversion", N = 60000), "N and umax belong")
  expect_error(pt_power(-5, D, -13.5, level = 1.5), "level must lie in (0, 1)", fixed = TRUE)
  expect_error(pt_envelope(-5, D, level = 0), "level must lie in (0, 1)", fixed = TRUE)
  expect_error(lm_power(-5, D, level = 1), "level must lie in (0, 1)", fixed = TRUE)
  expect_error(power_envelope(-5, dfl_perron("A", 0.5), alpha = 1.5), "must lie in (0, 1)", fixed = TRUE)
  expect_error(power_envelope(-5, "DK", alpha = 1.5, engine = "auto"), "must lie in (0, 1)", fixed = TRUE)
  expect_error(ltratio_cdf_old(-2, "DU", gls = -7, engine = "auto"), "apply to a design")
  # the law of V is 0 at b <= 0
  expect_identical(v_cdf(c(-0.1, 0, -Inf), D), c(0, 0, 0))
  expect_identical(v_pdf(c(-0.1, 0), D), c(0, 0))
  expect_identical(lin_cdf(-1, NaN, dfl_perron("A", 0.5)), 0)
})

test_that("the guard on the nodes of the paths around the roots stops a design whose roots run off", {
  # (1 + r, 1{r <= 0.4}), given by its coefficients: two pieces, the coefficients of 1 and r of each regressor.  The
  # guard checks the nodes of the outer path before the inner integrals (it refused after 1.4 s and 1.2 GB before)
  D <- structure(list(br = c(0, 0.4, 1), C = matrix(c(1, 1, 1, 0, 1, 1, 0, 0), 2, 4), K = 2L, loc = FALSE, first = FALSE,
                      name = "(1 + r, 1{r <= 0.4})"), class = "dfl_design")
  # (no tight wall-clock bound, which fails on a loaded machine: the guard refuses before any inner integral, which the
  # test of the shared C engine, c/dfl_test_det.c of dflimit-matlab, checks by its memory, under 100 MB against 1.2 GB
  # without the guard; here a hang protection only)
  t <- system.time(expect_error(dist_cdf_old(-2, D, 1), "the U-shapes of the zero start"))[["elapsed"]]
  expect_lt(t, 60)
})

test_that("the general engine and the router at non-finite arguments: a limit or an error that names the argument", {
  D <- dfl_trend(0)
  expect_identical(coef_cdf_gp(c(Inf, -Inf, NaN), D, -5), c(1, 0, NaN))
  expect_error(dist_quantile(0.05, D, -5, x0 = Inf), "x0 must be a finite")
  expect_error(coef_quantile(0.05, D, -5, y0 = -Inf), "y0 must be a finite")
  expect_error(lin_quantile(0.05, -3.5, D, -5, b0 = Inf), "b0 must be a finite")
  expect_error(adfmax_quantile(0.05, D, -5, x0 = -Inf), "x0 must be a finite")
  expect_error(lin_cdf(-0.26, Inf, D, -5), "a must be a finite")
  expect_error(pt_cdf(4, dfl_trend(1), -13.5, Inf), "c must be a finite")
  expect_error(dist_cdf(-2, dfl_trend(1), -5, gls = -Inf), "cbar < 0")
  expect_identical(power_envelope(c(-Inf, NaN, Inf), "DK"), c(1, NaN, 0.05))
  expect_identical(vapply(c(Inf, -Inf), function(b) ltratio_region(list(type = "line", a = -3.5, b = b), "DK", -5), 0), c(1, 0))
  expect_error(ltratio_region(list(type = "line", a = Inf, b = -0.26), "DK", -5), "slope a of the line")
  expect_error(ltratio_lincdf(-0.26, Inf, "DK", -5), "a must be")
})

test_that("the shapes of the inputs are kept and non-finite points have their limits", {
  x <- matrix(c(-Inf, -2, NaN, Inf), 2, dimnames = list(c("a", "b"), NULL))
  D <- dfl_perron("A", 0.5)
  F <- dist_cdf(x, D)
  expect_identical(dim(F), dim(x))
  expect_identical(dimnames(F), dimnames(x))
  expect_identical(F[c(1, 3, 4)], c(0, NaN, 1))
  expect_identical(dist_pdf(c(-Inf, Inf), D), c(0, 0))
  expect_named(ltratio_cdf(c(a = -3, b = -2), D), c("a", "b"))
  expect_identical(dim(ltratio_icdf(matrix(c(0.05, 0.1), 1), D)), c(1L, 2L))
  expect_identical(coef_pdf(numeric(0), D), numeric(0))
  r <- ltratio_icdf(0.05, D, info = TRUE)
  expect_named(r, c("q", "F", "iter", "conv"))
  expect_equal(r$F, 0.05, tolerance = 1e-9)
})

test_that("warnings of the engines become R warnings, once, and are not given again by a later call", {
  # (the general engine on the vertical line with GLS detrending at small |cbar|: a warning of the engine)
  expect_warning(dist_cdf_old(-2.5, dfl_trend(1), -5, gls = -2), "vertical line")
  expect_silent(ltratio_cdf_old(-2.86157, "DU", -5, engine = "general"))
  # (a brittle regime of the classical engine's one evaluation, through the router)
  expect_warning(ltratio_cdf_old(-2, "DU", -20, c0 = 1, g0 = 1, engine = "auto"), "c0 > 0 far from the unit root")
})

test_that("a classical warning is not given again by a call of the general engine (not on CRAN)", {
  skip_on_cran()
  expect_warning(ltratio_cdf_old(0.05, "SK", -1e-3, c0 = -1e-3, engine = "auto"), "flags some of them", fixed = TRUE)
  expect_silent(ltratio_cdf_old(-2, "SK", -5, engine = "general"))
})

test_that("the line integral with the explicit kernel for designs of rank one or two (method)", {
  D <- dfl_trend(2)
  x <- c(-4, -3.2, -2.5, -1.8)
  Fl <- dist_cdf_old(x, D, -5, method = "line")
  Fp <- dist_cdf_old(x, D, -5, method = "paths")
  expect_lt(max(abs(Fl - Fp)), 1e-10)
  expect_identical(dist_cdf_old(x, D, -5), Fl)                         # auto: the line integral at c0 = 0, c >= -20
  expect_identical(dist_cdf_old(x, D, -50), dist_cdf_old(x, D, -50, method = "paths"))
  expect_identical(dist_pdf_old(x, D, -5, c0 = -3), dist_pdf_old(x, D, -5, c0 = -3, method = "paths"))
  expect_lt(abs(dist_quantile_old(0.05, D, -5, method = "line") - dist_quantile_old(0.05, D, -5, method = "paths")), 1e-9)
  expect_error(dist_cdf_old(x, D, -5, gls = -13.5, method = "line"), "GLS detrending is not covered")
  expect_error(dist_cdf_old(x, dfl_perron("A", 0.5), 0, method = "line"), "a jump")
  expect_error(dist_cdf_old(x, D, -5, method = "single"), "method must be")
  # through ltratio_cdf: "line" and "paths" for a design the classical engine does not have, "paths" for a classical design
  expect_identical(ltratio_cdf_old(x, D, -5, method = "paths"), Fp)
  expect_identical(ltratio_cdf_old(x, D, -5, method = "line"), Fl)
  expect_identical(ltratio_cdf_old(x, dfl_trend(0), -5, method = "paths"), dist_cdf_old(x, dfl_trend(0), -5, method = "paths"))
  expect_identical(ltratio_cdf_old(x, dfl_trend(0), -5, method = "line"), ltratio_cdf_old(x, "DU", -5, method = "single"))
  expect_error(ltratio_cdf_old(x, "DU", -5, method = "paths"))
})

test_that("above the unit root: the coefficient statistic, the moments, Gil-Pelaez and the range of c", {
  # (the segments of the paths around the roots shorter than 1e-12 got no panel: case DK at c = 20 gave 0.3128 for the
  # 30% point of the coefficient statistic, without a warning)
  expect_lt(abs(coef_cdf(19.999999940099205, "DK", 20, engine = "general") - 0.3), 2e-8)
  expect_lt(abs(coef_cdf(19.999999940099205, dfl_trend(-1), 20, engine = "general") - 0.3), 2e-8)
  # the moments with c0 != 0: case DT at c = 0, c0 = -2 failed on the default route (the circle continued the logarithm
  # of the determinant alone); far above the unit root the general engine's moments (the (1,1) entry of its matrix)
  mc <- ltratio_mom(4, "DT", 0, c0 = -2, engine = "classical")
  expect_lt(max(abs(ltratio_mom(4, "DT", 0, c0 = -2) - mc) / abs(mc)), 1e-9)
  mc <- ltratio_mom(4, "DK", 20, engine = "classical")
  expect_lt(max(abs(dist_moments(4, dfl_trend(-1), 20) - mc) / abs(mc)), 1e-11)
  # coef_cdf_gp refuses where its grid does not resolve the transform, and names the N that serves
  expect_error(coef_cdf_gp(11.999892584561692, dfl_trend(-1), 12), "needs N >=")
  # the range of c: 16 with deterministic terms, 20 without; the default route takes the classical engine above it
  expect_error(coef_cdf(17, dfl_trend(0), 17, engine = "general"), "up to c = 16")
  expect_error(dist_cdf_old(0, dfl_perron("A", 0.5), 18, c0 = 2), "the t-ratio \\(dist_cdf\\) at c = 18")
  expect_error(dist_moments(2, dfl_trend(-1), 21), "up to c = 20")
  expect_equal(ltratio_mom(2, "DU", 18), ltratio_mom(2, "DU", 18, engine = "classical"))
})

test_that("the LM statistic needs the constant in the span of the design", {
  # (about 7 s of processor time on two threads: not on CRAN, where the whole check of the package has ten
  # minutes; run in full locally and on GitHub Actions)
  skip_on_cran()
  # (November 26, 2026, as DFLimit.jl: the limit -1/(2 sqrt V) holds only for trend functions whose span contains the
  # constant; r alone, r with e^r, a level dummy with r gave the limit of the linear trend) each function refuses e^r
  # alone, r with e^r, r alone, a level dummy with r, no deterministic terms and e^r with e^-r, with the design's name
  refused <- list(dfl_fdesign(function(r) exp(r), name = "e^r"), dfl_fdesign(function(r) c(r, exp(r)), name = "r, e^r"),
                  dfl_fdesign(function(r) r, name = "r"),
                  dfl_fdesign(function(r) c(as.numeric(r > 0.4), r), breaks = 0.4, name = "a level dummy and r"),
                  dfl_trend(-1), dfl_fdesign(function(r) c(exp(r), exp(-r)), name = "e^r, e^-r"))
  for (D in refused) {
    msg <- paste0("span contains the constant.*; the design ", gsub("([()^+])", "\\\\\\1", D$name), " does not contain it")
    expect_error(lm_cdf(-2, D), msg)
    expect_error(lm_quantile(0.05, D), msg)
    expect_error(lm_power(-5, D), msg)
  }
  expect_error(lm_cdf(c(-Inf, Inf, NaN), refused[[1]]), "span contains the constant")    # (at non-finite points too)
  # accepted: polynomial trends, breaks, the Legendre basis, functions of which only a combination is constant, a design
  # from a matrix; and then the statistic is that of the span
  tt <- (1:200) / 200
  accepted <- list(dfl_trend(1), dfl_trend(3), dfl_perron("A", 0.5), dfl_perron("C", c(0.3, 0.7)), dfl_ltrend(4),
                   dfl_fdesign(function(r) c(sin(pi * r)^2, cos(pi * r)^2, r)), dfl_fdesign(function(r) c(1 + r, r)),
                   dfl_design_from_matrix(cbind(1, tt, tt^2)))
  for (D in accepted) expect_true(is.finite(lm_cdf(-2, D)))
  expect_error(lm_cdf(-2, dfl_fdesign(function(r) c(1, sin(2 * pi * r), cos(2 * pi * r)))), "J_0\\(1\\) does not vanish")
  expect_lt(abs(lm_cdf(-3.0230, dfl_fdesign(function(r) c(1 + r, r))) - lm_cdf(-3.0230, dfl_trend(1))), 1e-10)
})
