#' dflimit: Exact limiting distribution of the Dickey-Fuller t-ratio
#'
#' The distribution function, density, quantiles and moments of the limits of the Dickey-Fuller t-ratios under
#' local alternatives, by the exact representations of Bao, Broda and Kan: the t-ratio's distribution function,
#' density and quantiles by the form along parabolas of the lead paper's inversion formula, one method for every case and
#' design (see [ltratio_cdf()]); the other functions by the inversion formula on paths and the limit for any piecewise
#' smooth deterministic terms of the lead paper (the general engine) and, for the classical cases, the line and the
#' conditional integral of its companion paper (the classical engine); computed by their C engine (a
#' port of the Julia reference implementation; the same functions, with the same names and arguments, exist in MATLAB,
#' Julia and Python).
#'
#' \describe{
#'   \item{[ltratio_cdf()], [ltratio_pdf()], [ltratio_icdf()], [ltratio_mom()]}{the t-ratio, cases DK, DU, DT
#'     (zero or fixed start), SK, SU, ST (stationary start) and DG (GLS-detrended trend case);}
#'   \item{[coef_cdf()], [coef_icdf()]}{the coefficient statistic \eqn{n(\hat\phi - \phi_0)}{n(phi^ - phi0)};}
#'   \item{[adfmax_cdf()], [adfmax_pdf()], [adfmax_icdf()]}{the ADFmax test of Leybourne (1995);}
#'   \item{[ltratio_region()]}{the probability of a region \eqn{\{U \le g(V)\}}{{U <= g(V)}}, case DK;}
#'   \item{[ltratio_lincdf()]}{the distribution of the linear form \eqn{U - aV}, cases DK and DG;}
#'   \item{[power_envelope()]}{the asymptotic power envelope of Elliott, Rothenberg and Stock (1996);}
#'   \item{[ltratio_threads()]}{the number of worker threads;}
#'   \item{[dfl_design]}{the designs of the general engine (any deterministic terms), which the functions above take in
#'     place of the case code (see the section Designs of [ltratio_cdf()]);}
#'   \item{[dist_cdf()], [coef_pdf()], [lin_cdf()], [local_power()], [adfmax_quantile()]}{the general engine's own
#'     functions;}
#'   \item{[pt_cdf()], [lm_cdf()], [mza_cdf()]}{the companions for any design: the point-optimal statistic and the
#'     power envelope, the LM statistic, MZ_alpha and MSB;}
#'   \item{[dfl_volpath()], [cadf_c0()], [predictive_c0()], [hegy_t3_cdf()]}{the extensions of the limit: volatility and
#'     persistence regimes (the argument `vol`), a normal component (`rho`: the covariate-augmented t-ratio, the
#'     predictive regression) and the first seasonal t-ratio of Hylleberg, Engle, Granger and Yoo;}
#'   \item{[dfl_variance_profile()]}{the variance profile of a series, a volatility path with one regime per observation,
#'     at which the functions with `vol` give the p-value of the t-ratio when the innovation variance changes in an
#'     unknown way.}
#' }
#'
#' @references Bao, Y., Broda, S. A. and Kan, R., "Exact Limiting Distributions of Unit Root t-Ratios", working paper,
#'   2026, \url{https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7745921}.
#'
#'   Bao, Y., Broda, S. A. and Kan, R., "Low-Rank Representations of the Classical Dickey-Fuller Limits, with an
#'   Extension to Predictive Regressions", working paper, 2026,
#'   \url{https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7725619}.
#' @keywords internal
#' @useDynLib dflimit, .registration = TRUE, .fixes = "C_"
"_PACKAGE"

.onLoad <- function(libname, pkgname) {
  n <- dfl_default_threads()
  if (!is.null(n)) ltratio_threads(n)
}
