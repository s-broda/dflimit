# the starts of the three t-ratios with and without regimes, GLS detrending with the first observation weighted and the
# point-optimal statistic under a stationary start: the lines of ref/start_ref.txt (c/test/start_ref.txt of
# dflimit-matlab, written by c/test/start_ref.jl from the Julia engine, whose header has the tags; the subset of
# tools/start-ref-subset.R) by the functions of the package

# the lines of a file: the designs, the paths and the calls, list(D, V, calls)
start_ref <- function(path = test_path("ref", "start_ref.txt")) {
  l <- readLines(path)
  l <- l[!startsWith(l, "#") & nzchar(l)]
  D <- list(); V <- list()
  for (s in l[startsWith(l, "D ") | startsWith(l, "V ")]) {
    w <- as.numeric(strsplit(s, " ", fixed = TRUE)[[1]][-1])
    if (startsWith(s, "V ")) {
      B <- w[2]
      V[[w[1]]] <- dfl_volpath(w[2 + seq_len(B - 1)], w[1 + B + seq_len(B)])
      next
    }
    K <- w[2]; np <- w[3]; deg <- w[4]
    E <- structure(list(br = w[7 + 0:np], C = matrix(w[7 + np + seq_len(np * (deg + 1) * K)], deg + 1, K * np), K = as.integer(K),
                        loc = w[5] != 0, first = FALSE, name = paste("design", w[1])), class = "dfl_design")
    D[[w[1]]] <- switch(w[6] + 1, E, dfl_detrend_first(E), dfl_weight_first(E))
  }
  list(D = D, V = V, calls = l[!(startsWith(l, "D ") | startsWith(l, "V "))])
}

# a call: list(tag, value (a function of no arguments), want (the reference values, NULL for a refusal), err (Julia's
# message, cut at 160 characters), at and rt, the absolute and relative tolerances of the C engine's own test)
start_call <- function(s, D, V) {
  p <- strsplit(s, " ERR | ", fixed = TRUE)[[1]]
  w <- strsplit(p[1], " ", fixed = TRUE)[[1]]
  tag <- w[1]
  v <- as.numeric(w[-1])
  k <- 0
  nx <- function(n = 1) { force(n); k <<- k + n; v[k - n + seq_len(n)] }
  vec <- function() nx(nx())
  st <- function() det_start(nx())
  at <- 1e-10; rt <- 0
  E <- D[[nx()]]
  if (startsWith(tag, "P")) {
    start <- st(); g0 <- nx(); at <- 1e-9
    if (tag == "PE") {
      lv <- nx(); cs <- vec()
      f <- function() pt_envelope(cs, E, level = lv, start = start, gamma0 = g0)
    } else {
      cb <- nx()
      if (tag %in% c("PF", "Pf")) {
        cc <- nx(); q <- vec()
        f <- if (tag == "PF") function() pt_cdf(q, E, cb, cc, start = start, gamma0 = g0) else function() pt_pdf(q, E, cb, cc, start = start, gamma0 = g0)
      } else if (tag == "PQ") {
        pr <- nx(); rt <- 1e-9
        f <- function() pt_quantile(pr, E, cb, start = start, gamma0 = g0)
      } else {
        cc <- nx(); lv <- nx(); rt <- 1e-9
        f <- function() { r <- pt_power(cc, E, cb, level = lv, start = start, gamma0 = g0); c(attr(r, "critical"), r) }
      }
    }
  } else {
    vid <- nx(); start <- st(); g0 <- nx(); gl <- det_gls(nx()); c0 <- nx(); cc <- vec()
    vol <- if (vid > 0) V[[vid]] else NULL
    if (tag == "F") {
      x <- vec(); f <- function() dist_cdf(x, E, cc, c0, start, g0, gl, vol = vol)
    } else if (tag == "f") {
      x <- vec(); rt <- 1e-10; f <- function() dist_pdf(x, E, cc, c0, start, g0, gl, vol = vol)
    } else if (tag == "Q") {
      pr <- nx(); at <- 1e-9; f <- function() dist_quantile(pr, E, cc, c0, start, g0, gl, vol = vol)
    } else if (tag == "C") {
      x <- vec(); at <- 1e-8; f <- function() coef_cdf(x, E, cc, c0, g0, start = start, gls = gl)
    } else if (tag == "L") {
      a <- nx(); x <- vec(); at <- 1e-8; f <- function() lin_cdf(x, a, E, cc, start, g0, gl)
    } else if (tag == "M") {
      n <- nx(); at <- 1e-8; rt <- 1e-8; f <- function() dist_moments(n, E, cc, c0, start, g0, gl)
    } else if (tag == "S") {
      x <- vec(); at <- 1e-8; f <- function() msb_cdf(x, E, cc, gl, start, g0)
    } else if (tag == "s") {
      pr <- nx(); at <- 1e-8; f <- function() msb_quantile(pr, E, cc, gl, start, g0)
    } else if (tag == "Z") {
      x <- vec(); at <- 1e-8; f <- function() mza_cdf(x, E, cc, gl, start, g0)
    } else if (tag == "z") {
      pr <- nx(); at <- 1e-8; rt <- 1e-8; f <- function() mza_quantile(pr, E, cc, gl, start = start, gamma0 = g0)
    } else {
      stop("unknown tag ", tag)
    }
  }
  list(tag = if (startsWith(tag, "P") || v[2] == 0) tag else paste(tag, "vol"), value = f,
       want = if (length(p) > 1L) NULL else v[-seq_len(k)], err = if (length(p) > 1L) p[2] else NULL, at = at, rt = rt)
}

# the part of the package's message that a refusal of the Julia engine, known by the part of its message on the left,
# must have
start_refusals <- c(
  "detrends first already" = "detrends first already",
  "GLS detrending (gls = cbar) with a start that is not zero" = "but not for a level that is present only before a break",
  "GLS detrending with a fixed start and trend functions that do not vanish" = "must be at most 200, and 50 with c0 != 0",
  "a fixed start that is not zero is not implemented" = "a fixed start that is not zero is not implemented",
  "closer to zero the variance" = "closer to zero the variance",
  "with a fixed start the distribution is computed for c <= 4.0" = "with a fixed start",
  "the computed distribution function is" = "distribution function",
  "give gls = cbar with it" = "give gls = cbar with it",
  "with a volatility path (vol) and a fixed start the largest" = "must be at most 500",
  "every c must be at most 0" = "every c must be at most 0",
  "implemented for the zero start only" = "implemented for the zero start only",
  "not a fixed start t" = "not a fixed start that is not zero",
  "the stationary start needs c < 0" = "the stationary start needs c < 0",
  "the envelope is that under the stationary start" = "give start = \"stationary\"",
  "the moments of the statistic that detrends first" = "the moments of the statistic that detrends first",
  "needs a constant in the span" = "needs a constant in the span")
start_fragment <- function(msg) {
  i <- which(vapply(names(start_refusals), grepl, logical(1), x = msg, fixed = TRUE))
  if (length(i) != 1L) stop("an unknown refusal: ", msg)
  start_refusals[[i]]
}
