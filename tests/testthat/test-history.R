# A value of a law does not depend on the calls made before: the same bits from empty caches, from a law that has been
# evaluated at many other arguments, in any order, and after the caches were emptied

test_that("a value of a law does not depend on the evaluations before it", {
  V <- dfl_volpath(seq_len(29) / 30, 1 + (seq_len(30) %% 3) / 2)
  laws <- list(list(D = dfl_trend(-1)), list(D = dfl_trend(1)), list(D = dfl_trend(0), c = -10, start = "stationary"),
               list(D = dfl_perron("C", 0.4), c = -5), list(D = dfl_trend(1), c = -5, c0 = -5), list(D = dfl_trend(1), gls = -13.5),
               list(D = dfl_trend(0), c = -5, gamma0 = 1), list(D = dfl_trend(1), vol = dfl_volpath(c(0.3, 0.6), c(1, 3, 2))),
               list(D = dfl_trend(1), vol = V))
  # the calls: a function and its argument
  calls <- c(lapply(c(-3.7, -3.1, -2.2, -1, 0.4), function(x) list(dist_cdf, x)),
             lapply(c(-3.7, -3.1, -2.2, -1, 0.4), function(x) list(dist_pdf, x)),
             lapply(c(0.01, 0.05, 0.5, 0.95), function(p) list(dist_quantile, p)))
  shuffled <- c(9, 14, 2, 7, 12, 5, 1, 10, 4, 13, 8, 3, 11, 6)
  others <- -6 + 9 * ((37 * seq_len(101)) %% 101) / 101          # (101 other points, not in order)
  for (k in seq_along(laws)) {
    value <- function(i) do.call(calls[[i]][[1]], c(list(calls[[i]][[2]]), laws[[k]]))
    fresh <- vapply(seq_along(calls), function(i) {
      dfl_empty_caches()
      value(i)
    }, 0)
    # one call after the other, each law built once
    dfl_empty_caches()
    after <- numeric(length(calls))
    after[shuffled] <- vapply(shuffled, value, 0)
    expect_identical(after, fresh, info = paste("law", k, "in a shuffled order"))
    for (x in others) do.call(dist_cdf, c(list(x), laws[[k]]))
    do.call(dist_pdf, c(list(others), laws[[k]]))
    after[shuffled] <- vapply(shuffled, value, 0)
    expect_identical(after, fresh, info = paste("law", k, "after many evaluations"))
    dfl_empty_caches()
    expect_identical(value(14), fresh[14], info = paste("law", k, "after the caches were emptied"))
  }
})

test_that("with the shortcuts on, many values of a law do not depend on a value that was handed to the old engines", {
  # (fixed starts of which the guard hands on part of the values, with a warning: one such point, and a stretch of two
  # units without any)
  laws <- list(list(a = list(D = dfl_perron("A", 0.5), c = 3.2861705049872398, c0 = 13.299029264599085, gamma0 = -29.609855579017719),
                    handed = -6, mid = 6),
               list(a = list(D = dfl_trend(-1), c = 2.5612582126632333, gamma0 = -29.209922852556542), handed = 3, mid = -6),
               list(a = list(D = dfl_perron("C", 0.3), c = 3.7227971302345395, gamma0 = 21.081842418814407), handed = 3, mid = -6))
  for (k in seq_along(laws)) {
    l <- laws[[k]]
    x <- l$mid + seq(-1, 1, length.out = 450)
    for (nm in c("dist_cdf", "dist_pdf")) {
      value <- function(x, on = TRUE) do.call(nm, c(list(x), l$a, shortcuts = on))
      hand_on <- function() {                                          # (the number of warnings)
        w <- 0
        withCallingHandlers(value(l$handed), warning = function(e) {
          w <<- w + 1
          invokeRestart("muffleWarning")
        })
        w
      }
      dfl_empty_caches()
      expect_no_warning(fresh <- value(x))
      if (nm == "dist_cdf") expect_false(identical(fresh, value(x, FALSE)), info = paste("law", k, "takes the shortcut"))
      dfl_empty_caches()
      expect_gt(hand_on(), 0)
      expect_identical(value(x), fresh, info = paste(nm, "law", k, "after a value handed on"))
      hand_on()
      expect_identical(value(x), fresh, info = paste(nm, "law", k, "after another"))
    }
  }
})
