# dflimit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25462531.svg)](https://doi.org/10.5281/zenodo.25462531)

The exact limiting distributions of the Dickey-Fuller unit root statistics in R.

`dflimit` computes the distribution function, density, quantiles and moments of the limits of the Dickey-Fuller
t-ratios and coefficient statistics, under the unit root and under local alternatives, phi = 1 + c/n, for any
piecewise smooth deterministic terms: none, an intercept, polynomial trends of any order, trigonometric terms, and
breaks in level and slope at known dates. The values come from the exact representations of two papers. The lead paper,

> Bao, Y., Broda, S. A. and Kan, R., "Exact Limiting Distributions of Unit Root t-Ratios", working paper, 2026,
> available at <https://doi.org/10.2139/ssrn.7745921>,

gives the joint moment generating function for any such terms and the inversion formula that turns it into the
distribution of the t-ratio; its companion,

> Bao, Y., Broda, S. A. and Kan, R., "Low-Rank Representations of the Classical Dickey-Fuller Limits, with an Extension
> to Predictive Regressions", working paper, 2026, available at <https://doi.org/10.2139/ssrn.7725619>,

gives the representations of the three classical regressions (no deterministic terms, an intercept, an intercept and
a trend), in which the numerator has rank one or two (the line integral and the conditional integral), and the
probabilities of regions of the plane of the numerator and the denominator.

```r
install.packages("dflimit")
```

The package covers

* any deterministic terms, as a design (see "The general engine" below); the three classical regressions also by a
  two-letter case code;
* a zero, a fixed or a stationary initial observation; the statistic centred at the unit root or at a local null
  value c0; detrending by least squares or by GLS (Elliott, Rothenberg and Stock, 1996);
* a variance and a persistence of the innovations that change over the sample, at known dates or along a path
  estimated from the data; the covariate-augmented t-ratio of Hansen (1995), the predictive regression, and the first
  seasonal t-ratio of Hylleberg, Engle, Granger and Yoo (1990) (see "The extensions of the limit" below);
* the ADFmax test of Leybourne (1995); the point-optimal statistic, the LM statistic, MZ_alpha and MSB for any design;
  local power and the asymptotic power envelope;
* the probabilities of regions {U <= g(V)} of the limit experiment (point-optimal and weighted-average-power tests)
  and the distribution of the linear form U - aV.

The numbers come from a multithreaded C engine (a port of the Julia reference implementation, checked against it to
1e-10 or better); the same functions, with the same names and arguments, exist in MATLAB, Julia and Python.

| function | computes |
|---|---|
| `ltratio_cdf(x, cas, c, c0, g0)` | distribution function P[t <= x] of the limit |
| `ltratio_pdf(x, cas, c, c0, g0)` | its density |
| `ltratio_icdf(p, cas, c, c0, g0, tol)` | quantiles (asymptotic critical values) |
| `ltratio_mom(p, cas, c, c0, g0)` | moments E[t^j], j = 1..p |
| `coef_cdf(y, cas, c, c0, g0, method)`, `coef_icdf(p, ...)`, `coef_pdf(y, cas, ...)`, `coef_mom(p, cas, ...)` | the coefficient statistic n(phi^ - phi0) |
| `adfmax_cdf`, `adfmax_pdf`, `adfmax_icdf` | the ADFmax statistic (cases DU, DT, SU, ST) |
| `ltratio_region(bnd, "DK", c)` | P{U <= g(V)} for a line, the parabola of the t-ratio, the WAP boundary |
| `ltratio_lincdf(b, a, cas, c, cbar)` | P(U - aV <= b), cases DK and DG (a = NaN: P(V <= b)) |
| `power_envelope(c, cas, alpha)` | the asymptotic power envelope of Elliott, Rothenberg and Stock (cases DK, DU, DG) |
| `ltratio_threads(n)` | the number of worker threads of the engine |

The case `cas` is a two-letter code: `D` (fixed start, `g0`, default 0) or `S` (stationary start, c <= -1e-4),
followed by `K` (no deterministic terms, tau), `U` (intercept, tau_mu) or `T` (intercept and trend, tau_tau);
`"DG"` is the GLS-detrended trend case (DF-GLS, cbar = -13.5). The t-ratio's distribution function, density and
quantiles are computed by one method and take no `method` (see "One method for the t-ratio's distribution" below).
For the coefficient statistic `method` is `"auto"` (at each point the fastest
representation that one evaluation gives to well below 1e-5), `"single"` (the line integral representation of the
companion paper), `"double"` (its conditional integral representation) or `"contour"` (the contour integral
representation, the inversion formula on paths of the lead paper, a fixed start in cases DU, DT only). Every
value is one evaluation by one method, with a warning where the parameters lie in a regime in which one evaluation is
known to be brittle; `verified = TRUE` gives the checked computation (error estimates and fallbacks).

All numbers come from the C engine. The half-plane statistics of the six classical cases (the coefficient statistic,
the linear form, the power envelope) and the moments of the t-ratio come by default from the devices of Bao and Kan
(see "The devices of Bao and Kan" below); `adfmax_icdf` and, with `method = "engine"` or a representation of the
t-ratio, `coef_cdf` and `coef_icdf` are short R-level wrappers (the distribution function of the t-ratio at 0 with a
shifted local null value, and root searches on the engine's distribution functions). Not in the package, because the C
engine does not have it: the boundary type `"fun"` (any function g) of `ltratio_region`.

## Example

```r
library(dflimit)
ltratio_icdf(c(0.01, 0.05, 0.10), "DU")        # asymptotic critical values of tau_mu
#> [1] -3.430353 -2.861569 -2.566791
ltratio_cdf(-2.86157, "DU", -5)                # limiting power of the 5% test at c = -5
#> [1] 0.1165136
ltratio_cdf(-2.86157, "SU", -5)                # the same with a stationary start
#> [1] 0.1249641
ltratio_cdf(0, "DK", 2, c0 = 2)                # t-ratio centred at the true value
#> [1] 0.6504356
ltratio_cdf(-2, "DU", -5, g0 = 1.5)            # fixed start
#> [1] 0.8649772
ltratio_pdf(-2, "DT", -5)                      # density
#> [1] 0.5088008
ltratio_mom(4, "DT")                           # first four moments of tau_tau
#> [1]  -2.181356   5.320676 -14.035800  39.554430
coef_cdf(-14.0936, "DU", -10)                  # power of the 5% coefficient test at c = -10
#> [1] 0.4592526
ltratio_lincdf(-0.2639, -3.5, "DK", -7)        # power of the point-optimal test against cbar = -7 at c = -7
#> [1] 0.4993816
power_envelope(c(-5, -10), "DG")               # the power envelope of the trend case
#> [1] 0.1148460 0.3100516
```

The engine uses all processors by default (on Windows at most 64); `ltratio_threads(n)` or `options(dflimit.threads = n)` (before the
package is loaded) changes that.

## One method for the t-ratio's distribution

`ltratio_cdf()`, `ltratio_pdf()`, `ltratio_icdf()` (case codes and designs), `dist_cdf()`, `dist_pdf()`,
`dist_quantile()` and, through them, `local_power()` compute by one method, the form along parabolas of the inversion
formula of the lead paper (the C engine's `dfl_par.c`, a port of `src/DFPar.jl` of DFLimit.jl): for every case code and
every design, a local null value c0 on both sides, a zero, a fixed and a stationary start, GLS detrending (also with the
first observation weighted), the statistic that detrends first, and variance paths with one c or one c for each regime,
in every combination of these. For a law (a design with its c, c0, start and so on) the characteristic function
integrated along parabolas is tabulated once, and a value of the distribution function or of the density is then one
integral of a fixed kernel. These functions take no `method` or `engine`: passing one is an error that names it.

With the shortcuts off, so that every value comes from the formula, the distribution function at 1,000 arguments takes
4.1 to 4.5 ms from scratch on one thread and 2.1 to 2.6 ms on four (cases DK, DU, DT and a break in level and slope; an
Apple M4 on mains power, 31 December 2026); a single value from scratch 0.4 to 0.7 ms, and a further value of the same
law about 20 microseconds, of which the C engine takes three. On the side on which the parabola turns back
(c0 > 0 with x < 0, c0 < 0 with x > 0) the oscillating part of the tabulated function is separated by a ray from the
turn of the parabola, and the first value takes 1.2 to 4 ms in the C engine on one thread (thirteen laws, 1 January
2027; about 115 ms with the smooth window of the first version). The last eight laws are kept, so that a loop of scalar calls
does not rebuild the table (`dfl_empty_caches()` frees them). The quantiles are found by a safeguarded Newton search from
`x0 = -1.5` to `tol = 1e-11`.

Values come from the previous engines in three situations only. The other functions of the package (the moments, the
coefficient statistic, the ADFmax statistic, the regions except the parabola, which is the t-ratio's, the linear form,
the power envelope, the point-optimal, LM and M statistics) are computed as before, and for them the sections below
still apply; a normal component (`rho != 1`) is computed by the same formula with the shift of the argument (see "A
normal component" below), and by the previous engines only with `method` `"lines"` or `"mixture"`, `verified = TRUE`,
`rho = -1`, or c outside the formula's range. `verified = TRUE` adds a second evaluation by the previous checked
engines; where the two differ by more than 1e-9 it warns and returns `NaN`; it is an error where those engines refuse
the case. And where the guard of a law trips (with a fixed start, the exponent of the transform not reproduced at a node
of its grid; or its table not resolved), the value is taken from those engines with a warning that names the case; with a
fixed start or under regimes it is `NaN` instead, with the same warning (above the unit root from gamma0 = 13 at c = 4, 15 at c = 3 and 24 at c = 2 on, later with more trend functions,
and from gamma0 of about 60 to 100 at smaller c, with c0 far above c in single laws from 13; at and below it
from |c gamma0| of about 800 or gamma0 of about 100, with no deterministic terms and c0 = c near zero from
gamma0 = 30). Above c = 12 the six functions stop with an error:
the transform is not resolved in double precision there. With a fixed start (`g0`, `gamma0` not zero) they stop above c
= 4: beyond, the tables of some designs fail. The previous functions remain, unexported, as `dflimit:::ltratio_cdf_old()`, `ltratio_pdf_old()`,
`ltratio_icdf_old()`, `dist_cdf_old()`, `dist_pdf_old()` and `dist_quantile_old()`.

## The general engine: any deterministic terms

> **The t-ratio's distribution no longer uses the choice of engine and method described here.** `ltratio_cdf()`, `ltratio_pdf()`, `ltratio_icdf()`, `dist_cdf()`, `dist_pdf()` and `dist_quantile()` compute by one
> method (see "One method for the t-ratio's distribution" above) and take no `method` or `engine`. What follows describes the two
> engines of the versions up to 0.5.0, which now serve the other functions, a normal component with `method`
> `"lines"` or `"mixture"`, `verified = TRUE` and the few laws that the form along parabolas hands on.

A second engine computes the same limits for any piecewise smooth deterministic design: polynomial trends of any order,
breaks in the level and the slope at several known dates (Perron's models), regressors given by a function of r = t/n
or by the regressor matrix of a sample, GLS detrending, and the statistic that detrends first. It writes the joint
moment generating function of the numerator and the denominator as a small determinant and inverts it on paths around
its singularities in the first argument, with a zero, a fixed or a stationary start and a local null value c0. A
design is made by a constructor and passed in place of the case code:

| design | regressors d(r) |
|---|---|
| `dfl_trend(p)` | 1, r, ..., r^p (p = -1: none, case DK; 0: case DU; 1: case DT) |
| `dfl_perron(model, lambda)` | Perron's model `"A"` (level), `"B"` (slope) or `"C"` (both), breaks at the fractions `lambda` |
| `dfl_fdesign(f, breaks)` | a function `f(r)` returning the regressors, smooth between the breaks |
| `dfl_ltrend(p)` | the polynomial trend of order p in the orthonormal Legendre basis |
| `dfl_design_from_matrix(X, breaks)` | the regressor matrix of a sample (breaks given as indices, or detected) |
| `dfl_detrend_first(D)` | the statistic that detrends first, for the design D |
| `dfl_weight_first(D)` | GLS detrending (`gls = cbar`) with the first observation weighted as under a stationary start (Elliott, 1999) |

`ltratio_cdf`, `ltratio_pdf`, `ltratio_icdf`, `ltratio_mom`, `coef_cdf`, `coef_icdf`, `adfmax_cdf`, `adfmax_pdf`,
`adfmax_icdf`, `ltratio_lincdf`, `power_envelope` and `ltratio_region` take a design where they take the case code,
with the start given by `g0` (a fixed start) or `start = "stationary"` and GLS detrending by `gls = cbar`; a design
that is a classical case is that case (`dfl_trend(0)` is case DU, with `start = "stationary"` case SU, and
`dfl_trend(1)` with `gls = -13.5` case DG). Their argument `engine` chooses the engine: `"auto"` takes, for what the
classical engine accepts, the faster of the two engines at the same accuracy by a rule measured on both (for the
t-ratio point by point) and the general engine for every other design; `"classical"` and `"general"` force one of
them. **`"auto"` is the default, for a case code as for a design**: where it takes the general engine for a case code
the two engines agree to about 1e-9, so that values can move in the tenth digit against the versions before 0.5.0;
`engine = "classical"` gives the values of the classical engine, those of the earlier versions.

GLS detrending takes every start. With a start that is not zero there are two cases. If the span of the trend functions
contains a continuous function that is one at the origin (an intercept is the main instance), critical values at the unit
root do not depend on the start, and the local power does; for trend functions that vanish at the origin the start remains
in the limit. A level that is present only before a break is refused there (that limit is not derived). With a fixed start
and trend functions that do not vanish at the origin, |c gamma0| (for an intercept; with regimes over omega_1) may be up to
200, and up to 50 with c0 not zero. With `dfl_weight_first(D)` in place of `D` the first observation of the GLS regression
has the weight (1 - abar^2)^(1/2), abar = 1 + cbar/n, of a stationary start (Elliott, 1999) in place of one, for any design,
with a zero or a stationary start and with regimes:

```r
W <- dfl_weight_first(dfl_trend(0))                                # an intercept
q <- dist_quantile(0.05, W, gls = -10)                             # -2.7367
dist_cdf(q, W, -10, gls = -10, start = "stationary")               # 0.3842, its power at c = -10
q <- dist_quantile(0.05, dfl_trend(0), gls = -7)
dist_cdf(q, dfl_trend(0), -10, gls = -7, start = "stationary")     # 0.4301, the usual DF-GLS test
pt_envelope(-10, W, start = "stationary")                          # 0.5147, the envelope under a stationary start
```

For the designs whose numerator has rank one or two (polynomial trends of any order, an intercept with sines and
cosines, `dfl_detrend_first()` of a continuous design that does not vanish at the origin; a zero or a stationary start
and least squares detrending) the general engine also has the line integral with the explicit kernel: the classical line
integral with P(t) and the two roots supplied by the general engine's transform. `dist_cdf()`, `dist_pdf()` and
`dist_quantile()` choose by `method`: `"auto"` (the default) takes it at `c0 = 0` for `c >= -20`, except just above the
unit root with deterministic terms, `0 < c <= 0.5`, where the paths are 1.5 to 2.3 times faster, and with `c0 > 0` at the
points x < 0 where the outer contour of the paths is the vertical line (there the paths do not resolve the two roots of
the parabola of such a point, and their one evaluation was off by up to 1e-3 in the lower tail); below the unit root it is 1.0 to 1.6
times faster than the paths per value for -20 <= c <= 0 (`c/test/line_timing.c` of dflimit-matlab, November 27, 2026,
and interleaved timings, November 26), and the paths otherwise; `"line"`
forces it (an error with the reason where it does not cover the design) and `"paths"` the paths. `ltratio_cdf()`,
`ltratio_pdf()` and `ltratio_icdf()` with a design pass `method = "line"` or `"paths"` on (for a design that is a
classical case, `"line"` is the classical line integral). The classical engine's line integral takes its inner
integrals on fixed node layouts at `c <= 0`, `c0 = 0` (15 to 20 times faster than the adaptive rules in case DK on one
thread, 8 to 13 on four, 1.9 to 3.2 times in the other cases, 1.7 to 2.9 on four; November 27, 2026).

The general engine's own functions, with all its options (`c`, `c0`, `start`, `gamma0`, `gls`, `verified`, `method`),
are `dist_cdf`, `dist_pdf`, `dist_quantile`, `dist_moments` (the t-ratio), `coef_pdf`, `coef_quantile`, `coef_cdf_gp`
(the coefficient statistic), `local_power`, `lin_cdf`, `lin_pdf`, `lin_quantile`, `v_cdf`, `v_pdf` (the linear form U -
aV and the law of V), `adfmax_quantile` and `region_prob`. The companions of the t-ratio for any design are the
point-optimal statistic of Elliott, Rothenberg and Stock and the Gaussian power envelope (`pt_cdf`, `pt_pdf`,
`pt_quantile`, `pt_power`, `pt_envelope`; with `dfl_weight_first(D)` and `start = "stationary"` the test and the
envelope of Elliott, 1999, for every design with an intercept), the LM statistic of Schmidt and Phillips with breaks
(`lm_cdf`, `lm_quantile`, `lm_power`; for trend functions whose span contains the constant and a linear trend, an error
otherwise) and MZ_alpha and MSB with GLS detrending and every start (`mza_cdf`, `mza_quantile`, `msb_cdf`,
`msb_quantile`).

`dist_cdf_each()` and `dist_quantile_each()` are `dist_cdf()` and `dist_quantile()` for many laws in one call, spread
over the threads, one thread a law: each argument is one value for all laws or one value a law.

``` r
D <- dfl_trend(1)
dist_cdf_each(dist_quantile(0.05, D), D, seq(-30, 0))                  # the power curve of the 5% test
V <- lapply(series, dfl_variance_profile, D = D)                       # `series`: a list of time series
dist_cdf_each(tau, D, vol = V)                                         # their p-values at t-ratios `tau`
```

Two shortcuts of the t-ratio's functions are on by default. The three laws without a parameter (no deterministic terms, an
intercept, a trend, at `c = c0 = 0` with a zero start and a constant variance) come from fixed coefficients, and a call
with many points, 100 or more on a stretch of two units, or with 40 probabilities or more, takes polynomials fitted to the
method's own values. They agree with the method to about 1e-12 in the distribution function. `dfl_shortcuts(FALSE)` turns
them off for the session, and `shortcuts = FALSE` in a call for that call: every value then comes from the method, the table
of the law's transform and one integral a value.

```r
D <- dfl_perron("C", c(0.3, 0.7))              # breaks in level and slope at 0.3 and 0.7
ltratio_icdf(c(0.01, 0.05, 0.10), D)           # its critical values
#> [1] -5.287359 -4.750570 -4.468876
ltratio_cdf(-4, D, -10, start = "stationary")  # power at c = -10 with a stationary start
#> [1] 0.3873863
ltratio_cdf(-2.86157, dfl_trend(0), -5)        # a classical case as a design (case DU)
#> [1] 0.1165136
local_power(c(-5, -10, -20), dfl_perron("C", 0.5))    # the power of the 5% test
#> [1] 0.06689364 0.11488561 0.34595669
pt_envelope(c(-5, -10, -20), dfl_perron("C", 0.5))    # the power envelope of the design
#> [1] 0.08062918 0.17888854 0.60615345
lm_quantile(0.05, dfl_perron("B", 0.5))        # the LM test with a slope break
#> [1] -3.647478
```

By default every value is one evaluation (`verified = TRUE` evaluates it again with other rules on a steeper path), by
the thinner rules of one evaluation where they hold (`rule = "auto"` of `dist_cdf()`, `dist_pdf()`, `dist_quantile()`: the
outer step 1.5 times as long and 16 and 32 nodes on the paths around the roots, by regions of the start, the deterministic
terms, `c` and `c0`, as in DFLimit.jl; `rule = "present"` the rule before November 2026). The
points of one call share the paths of the inversion, so a vector of points costs much less in one call than point by
point, and the engine keeps up to 64 prepared designs and paths between calls (`dfl_empty_caches()` frees them). The
general engine is checked for c from -480 to 10, and above the unit root, for the coefficient statistic, the moments and
the t-ratio centred at the true value (c0 = c), up to c = 16 with deterministic terms (10 with them and a fixed start)
and c = 20 without them; above those bounds every function of the general engine stops with an error that names the
statistic (the roots of its transform are no longer resolved in double precision there), and `engine = "auto"` takes the
classical engine for the classical cases. Far above the unit root, for c > 5.5, the inversion on paths by one evaluation
may be off by more than 1e-5 in the upper tail for a design beyond the classical cases and for a fixed start with
deterministic terms (Perron's model C at c = 7 by 1.5e-5 in F, a linear trend with a fixed start at c = 7 by 8.7e-5), and
the general engine warns there (`verified = TRUE` checks it). Designs whose roots run far out on the vertical line (above the unit root, and
some unusual designs) can need several gigabytes of memory, and where one point of the outer contour would need more
than a million nodes it stops with an error. It refuses, with an error, what it does not compute accurately (the LM
statistic above c = 10, the point-optimal statistic on its fixed grid far above the unit root, where the grid does not
resolve the transform, and `coef_cdf_gp()` likewise, from about c = 10 with the default grid; the message names the grid
size `N` that serves). Its values are checked against those of the Julia engine (DFLimit.jl) to 1e-9 or better
(`tests/testthat/test-general.R`).

Above the unit root the t-ratio with `c0 != c` has its upper tail at x of the order (c - c0) e^c/(2c); the classical
engine computes there by the conditional integral (within 1.3e-8 of an independent computation in case DK and 5e-7 of the
large-c law in cases DU, DT up to c = 14) and stops with an error that names the case, c, c0, x and the region computed
above c = 14. Every distribution
function of both engines ends with a check of its values: outside [0, 1] by more than 1e-8 an error that names the call.

## The extensions of the limit

Three extensions of the limit and the variance profile of a series, ported from DFLimit.jl to the C engine, with the
same names and arguments as in Julia,
MATLAB and Python (the help pages `?dfl_volpath` and `?dfl_variance_profile`):

- **Volatility and persistence regimes**: `dfl_volpath(breaks, omega)` and the argument `vol` of `dist_cdf()`,
  `dist_pdf()`, `dist_quantile()`, `ltratio_cdf()`, `ltratio_pdf()`, `ltratio_icdf()`: the limit of the t-ratio when
  the process is dJ = c(r) J dr + omega(r) dW with the standard deviation omega and, with `c` a vector of one value per
  regime, the local-to-unity parameter piecewise constant between known dates (every `c` in \[-480, 0\]; the inversion
  on paths of the volatility transform), with GLS detrending (`gls`), the statistic that detrends first
  (`dfl_detrend_first()`) and the stationary start, that of the first regime, J(0) ~ N(0, omega_1^2/(-2 c_1)), which
  needs `c < 0` on the first regime, or a fixed start (`gamma0`), each with any of the three statistics. A fixed start
  under regimes is computed by the formula along parabolas alone: `verified = TRUE` is an error, the largest |c| times
  |gamma0|/omega_1 may be at most 500, and where a guard of the formula trips the value is `NaN`, with a warning. A path
  may have any number of regimes: from six on the engine computes the transform by two sweeps over the regimes, the
  linear system of the lead paper's section on the joint moment generating function (its differential equation) solved
  backward and forward by the 2 x 2 transfer matrix of each regime, at a cost linear in their number and with the same
  values to rounding (the C engine's `dfl_det_step.c`; the model `StepModel` of DFLimit.jl), so that a path with one
  regime per observation is practical.
- **The variance profile of a series**: `dfl_variance_profile(y, D, lags, residuals)` (`variance_profile` of
  DFLimit.jl, with the prefix of the package's constructors) estimates the variance path of the series `y` for the
  design `D` with one regime per observation, the estimator of the lead paper's proposition "An estimated variance
  path": the squared residuals of the differences on the differenced trend functions, with the jumps of the trend
  functions left in, and then on their own `lags` lags (`residuals = "null"`, the default, the unit root imposed;
  `"level"` the residuals of the regression with the lagged level, which estimate the same profile but make the test
  reject too often), the observation after a jump taking the next one's value and the first `lags + 1` the mean of the
  first that exist. At it the functions with `vol` give the p-value of the t-ratio when the innovation variance changes
  in an unknown way. At the Treasury bill rate of the paper's illustration (681 observations, one regime each, 19
  lags; the four statistics of the illustration) the profile takes 0.25 ms, a first p-value 0.6 to 1.3 ms and each
  further one about 30 microseconds (one thread or ten, warm; December 31, 2026).
- **A normal component**: the argument `rho` of the same functions, the limit rho tau_c0 + sqrt(1 - rho^2) Z of the
  covariate-augmented t-ratio of Hansen (1995) at `c0 = cadf_c0(c, rho, R)` and of the t-ratio of the slope in a
  predictive regression with a regressor local to unity at `c0 = predictive_c0(c, rho, b)` (`method` `"auto"`,
  `"shift"`, the formula along parabolas with the shift of the argument, `"lines"`, the inversion on two lines with the
  normal component in the kernel, or `"mixture"`, the normal average of the t-ratio's distribution function). The shift
  of the argument, the default since 6 December 2026: the parabolic transform of rho tau_c0 + sqrt(1 - rho^2) Z is that
  of tau_c0 at (omega + i (1 - rho^2)/2)/rho^2 up to a real constant, so the value at x is the formula along parabolas
  at x/rho with the transform on the line Im omega = (1 - rho^2)/(2 rho^2), on which it is the Poisson average of the
  real-axis table that the law of tau_c0 holds; a first value takes 6 to 40 ms on one thread and a further one 6
  microseconds. `"auto"` takes it wherever the formula covers the law (c from -550 to 12, to 4 with a fixed start, to
  -1e-4 with a stationary start), and outside that range and with `verified = TRUE` the rule of before (the lines for
  0.1 <= rho^2 <= 0.99 with a zero or stationary start at c <= 0, the mixture otherwise).
- **The first seasonal t-ratio** of Hylleberg, Engle, Granger and Yoo at a harmonic frequency (the t-ratio of pi_3 for
  quarterly data), for any design: `hegy_t3_cdf()`, `hegy_t3_pdf()`, `hegy_t3_quantile()`, by the sum of the residues at
  the roots of the engine's determinant on its outer contour, with `c0` and `vol`.

``` r
V <- dfl_volpath(0.3, c(1, 3))                  # the standard deviation triples at 30% of the sample
dist_cdf(-2.86, dfl_trend(0), 0, vol = V)
dist_quantile(0.05, dfl_trend(1), c(-3, 0, -10), vol = dfl_volpath(c(0.2, 0.7), c(2, 1, 0.5)))
dist_quantile(0.05, dfl_trend(1), 0, gls = -13.5, vol = V)   # DF-GLS: -2.9967, not -2.8456
dist_cdf(-2.86, dfl_trend(0), c(-10, -5), start = "stationary", vol = dfl_volpath(0.5))
ltratio_cdf(1.645, "DU", 0, rho = -0.95, c0 = predictive_c0(0, -0.95))   # the predictive regression
hegy_t3_quantile(0.05, dfl_trend(0))            # the 5% critical value with seasonal dummies
D <- dfl_perron("C", 0.5); V <- dfl_variance_profile(y, D, lags = 4)   # the variance profile of a series y
dist_cdf(tau, D, 0, vol = V)                    # the p-value of the t-ratio tau at it
```

## The devices of Bao and Kan

The half-plane statistics of the six classical cases and the moments of the t-ratio are computed by default with the
numerical devices of Yong Bao and Raymond Kan, "Exact Finite-Sample Distribution and Moments of the Least Squares
Estimator in First-Order Autoregressions: O(1) Algorithms", as in the Julia package (its module `DFKan`) and the MATLAB
programs (the C engine's `dfl_kan.c` and `dfl_det_kan.c`). The joint characteristic function of the limit pair comes in
closed forms that are free of cancellation on both sides of the unit root, with the branch of the square root fixed at
each point, and in Taylor-mode arithmetic (jets), so that its derivatives come out of the same assembly. A statistic that
rejects on a half-plane is one inversion along a ray, by adaptive quadrature over decades with the tail completed by
repeated integration by parts; the moments of the t-ratio are one-dimensional integrals of the j-th derivative of the
moment generating function, which one jet of order j gives at each node.

| function | the default | warm time in C against `method = "engine"` |
|---|---|---|
| `coef_cdf`, `coef_icdf`, `coef_pdf`, `coef_mom` | the cases DK, DU, DT (zero or fixed start), SK, SU, ST, c <= 20 | 0.005 to 0.18 (quantiles 0.02; the density 0.03 against the general engine's) |
| `ltratio_lincdf` | case DK, a != 0, -100 <= c <= 4; the six cases through their designs, -100 <= c <= 2 | 0.07 to 0.24 |
| `power_envelope` | case DK (DU), c <= -1e-4 | 0.13 to 0.16 |
| `ltratio_mom` | the six cases, any c0 and fixed start, c <= 20, up to 31 moments | 0.013 to 0.23 |
| `pt_cdf`, `pt_pdf`, `pt_quantile`, `pt_power`, `pt_envelope` | any design, c <= 4 | 0.08 to 0.15 (quantiles 0.3 to 0.4, envelopes 0.2) |
| `coef_cdf_gp` | zero or stationary start, c <= 5 | 0.05 to 0.1 |

`method = "inversion"` (`"jets"` for the moments) forces them, `method = "engine"` is the computation of before, which
reproduces those values (`method = "grid"` the fixed grid of the point-optimal functions and of `coef_cdf_gp`, also taken
where `N` or `umax` is given); `tol` is the tolerance (1e-12; 1e-10 relative for the moments), `verified = TRUE` recomputes
by the engines the values whose error estimate exceeds it, `err = TRUE` returns the estimates with the values (`info =
TRUE` for the moments), and a warning names the values whose estimate exceeds the tolerance. The regions, the tolerances
and the warnings are those of the Julia package, whose README lists the comparisons behind them and the cases where the
engines' one evaluation was wrong (the coefficient statistic of case DU with a fixed start far from the unit root, the
linear form and the moments with a fixed start above the unit root). The values agree with DFLimit.jl to 6e-15 in the
single inversions and the moments (`tests/testthat/test-kan.R`). The same devices fix the branches inside the engines: P(t),
M_0(t) and the labels of the roots of the classical line and contour integrals and the argument of log P(t) in the general
engine's line integral are determined at each point instead of being continued along the grids, to 4e-13 the values of
before, at the same cost.

## Installation

The released version is on CRAN:

```r
install.packages("dflimit")
```

CRAN supplies binary packages for Windows and macOS, so no compiler is needed there. The development version is in
this repository. `dflimit` is an ordinary R source package with C code (C11 and the C++ of the Faddeeva package), so
the usual routes apply.

**From source** (needs a compiler: [Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows matching your
R version, the Xcode command line tools on macOS (`xcode-select --install`), the compilers of the distribution on
Linux, e.g. `build-essential`):

```r
# install.packages("remotes")
remotes::install_github("s-broda/dflimit")
```

or, from a downloaded source tarball, `install.packages("dflimit_0.6.0.tar.gz", repos = NULL, type = "source")`
(on the command line `R CMD INSTALL dflimit_0.6.0.tar.gz`).

**From a release binary** (no compiler needed): the releases of the GitHub repository (the Releases page of
`s-broda/dflimit`) carry binary packages for Windows (`.zip`) and macOS
(`.tgz`, Apple silicon and Intel), built for the R release named in the release notes and in the names of the
macOS files (a binary package works only with that minor version of R, e.g. 4.6.x). Download the one for your
platform and

```r
install.packages("dflimit_0.6.0.zip", repos = NULL)                       # Windows (do not rename the file)
install.packages("dflimit_0.6.0_R4.6_macos-arm64.tgz", repos = NULL)      # macOS, Apple silicon
```

Linux users install from source (R has no portable Linux binary format; Posit Public Package Manager and
r-universe build such binaries for packages that are public).

## Licence and citation

MIT (see `LICENSE`); the Faddeeva package in `src/Faddeeva.cc` is by Steven G. Johnson, MIT licence (see
`inst/COPYRIGHTS`). Please cite the lead paper when using the package, and the companion paper as well where you use
the representations of the classical cases (`citation("dflimit")` gives both).

The C engine in `src/` is copied from dflimit-matlab, the repository of the MATLAB package, which holds the C engine
(its directory `c/`), by `tools/sync-engine.sh` (the upstream commit is in `inst/UPSTREAM`); do not edit those files
here. The engine was developed in the companion paper's repository up to commit
b484d4f.
