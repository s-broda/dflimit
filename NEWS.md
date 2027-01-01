# dflimit 0.7.0

GLS detrending, the statistic that detrends first and the regression in one step take a zero, a stationary and a fixed
start, each with and without volatility and persistence regimes. The C engine is that of dflimit-matlab with these
additions.

## Polynomial trends of order eight or more (1 January 2027)

* `dfl_trend(p)` with p of eight or more returned the law of a smaller set of trend functions, without a warning, in
  0.6.0 and before: with p = 8 the distribution function at c = 0, x = -4 was 0.577 and is 0.705. Every function that takes
  a design was affected, least squares and GLS detrending alike, and so were other designs whose trend functions are nearly
  dependent as they are written: powers of r or of t in `dfl_fdesign()` and `dfl_design_from_matrix()` from order eight, a
  trend of high order with breaks, exp(3r) next to exp(3.0000001r). (`dfl_ltrend(p)` was right.) The span of the trend
  functions is now found from the singular values of their coefficients. `dfl_trend(p)` and `dfl_ltrend(p)` agree to 1e-11
  or better up to p = 12; orders five to seven, which were off by up to 1e-7, do too. From p = 14 `dfl_trend(p)` gives a
  warning that its powers do not resolve the span in double precision and names the Legendre basis. Trend functions of very
  different size (1 and 1e6 r) lost the smaller one in the same way, and do not any more; a trend function that is zero, or
  a combination of the others, no longer raises an error.

## Fixed starts far from zero (31 December 2026)

* The t-ratio's distribution with a fixed start far from zero (`g0` in `ltratio_cdf()`, `ltratio_pdf()` and
  `ltratio_icdf()`, `gamma0` in `dist_cdf()`, `dist_pdf()` and `dist_quantile()`, with a large |c gamma0| or a large
  gamma0) was inaccurate in 0.6.0 and before, by up to about 1e-2 at and below the unit root and about 0.2 above it (c
  = c0 from 2, gamma0 from 10). It is corrected where the formula's checks pass; where they fail the value is `NaN`,
  with a warning that names the check, as it was under regimes already. With a fixed start no value is taken from the
  old engines any more.
* The rules above the unit root are those of DFLimit.jl, which were checked on 1,925 random laws (c up to 10, gamma0
  up to 60, seven designs) against finer grids: the largest error of a value that is returned is 2e-9. On a second map
  with GLS detrending and a fixed start of ordinary size above the unit root, where errors were up to 1e-5, up to 4e-7
  is left.
* Where there is no value. Above the unit root, from a gamma0 on at which the integrals need exponentials beyond
  double precision, whatever c0: at c = 4 from about 13 for no deterministic terms, an intercept and a trend, 14 to 23
  for a trend with a break; at c = 3 from about 15 to 17 for no terms and an intercept; at c = 2.5 from about 20 for
  no terms and 25 for an intercept, at c = 2 from 24 for no terms. Also above the unit root, by the older check, on
  part or all of the line, from gamma0 of about 80 on (no terms, c0 = 5, c = 0.25: 60), and for x below zero with c0
  far above c in single laws from 9 (a trend, c = 1.6, c0 = 10.56; an intercept from 12; 16 of 3,000 random laws with c from -3 to
  2.4, c0 from -9 to 13 and gamma0 from 3 to 40). At and below it: with no terms from |c gamma0| of about 800, and for
  c above -5 from gamma0 of about 100, with c0 = c close to the unit root from 30; with an intercept from |c gamma0|
  of about 800, for c0 = c at c = -3 from gamma0 = 150; with a trend from |c gamma0| of about 1,500. Under regimes
  gamma0 counts in units of the first regime's standard deviation. With GLS detrending single laws are refused (an
  intercept, c = -40, gamma0 = 1, c0 = -1, standard deviations 3 and 1 with the break at 0.1). On DFLimit.jl's 2,232
  random laws with c0 not zero and gamma0 up to 6, three quarters of them with GLS detrending or regimes, none is.
* A law that is refused is refused within about a second, and at once where the exponentials are the reason.
* 1,000 arguments of a law whose oscillating part is negligible take a fraction of the time: 12 ms in place of 75 for
  an intercept, c = c0 = -10, gamma0 = 2.

## The side on which the parabola turns, and laws above the unit root, faster (1 January 2027)

* Where the parabola turns back (c0 > 0 with x < 0, c0 < 0 with x > 0), and above the unit root, the engine sums the
  transform's integral a panel of sixteen nodes at a time: a first value on these sides takes a third to a half of the time.
  No value changes by more than about 1e-14, and some with a large fixed start, whose sums overflowed (no deterministic
  terms, c = 0.5, gamma0 = 40), are no longer refused.
* Laws of one regime above the unit root take the transform from merged blocks as those at and below it do: a first value
  at c = 2 takes 1 to 2 ms in place of 3 to 8. With a fixed start and c above about 3.5 values change by up to 3e-10: the
  closed form of before lost that much, the blocks agree with a computation in 32 digits to about 1e-12.
* So do the last laws that did not: trend functions of degree eight or more, more than twelve of them, and GLS detrending
  with a fixed start that enters the denominator. A first value with fourteen trend functions or a trend of order nine takes
  3 to 6 ms in place of 23 to 49.

## At most 64 threads on Windows (1 January 2027)

* The engine uses all processors by default (`ltratio_threads()`), and on Windows now at most 64 threads. With more the
  engine did not wait for the others to finish, because the system call it waits with takes no more than 64.

## Many laws in one call, and a faster first value (30 December 2026)

* `dist_cdf_each()` and `dist_quantile_each()`: `dist_cdf()` and `dist_quantile()` for many laws in one call, spread over
  the threads, one thread a law. The points or probabilities, the design, `c`, `c0`, `gamma0`, `gls` and `vol` are each
  one value for all laws or one value a law: the p-values of many series, each at its own variance profile, a power curve,
  or critical values for many designs. The values are those of a loop over the calls.
* The first value of a new law of the t-ratio is computed faster, most of all at a variance path with many regimes: the
  transform under regimes from blocks of regimes that are merged once a law, and the parabolic transform for sixteen
  arguments at a time. The values are unchanged to rounding, about 1e-11 in the distribution function.
* Two shortcuts for the t-ratio, on by default. The three laws without a parameter (no deterministic terms, an intercept,
  an intercept and a linear trend; `c = c0 = 0`, a zero start, least squares, no volatility path) come from fixed
  coefficients that were computed in extended precision, and a call with 100 points or more on a stretch of two units takes
  the distribution function and the density from polynomials fitted to the method's own values (a call with 40
  probabilities or more the quantiles). They agree with the method to about 1e-12 in the distribution function and 1e-11 in
  the density. The value at a point may therefore differ in the last digits between a long vector and a single point.
* `dfl_shortcuts(FALSE)` turns both off for the session, and the argument `shortcuts = FALSE` of `ltratio_cdf()`,
  `ltratio_pdf()`, `ltratio_icdf()`, `dist_cdf()`, `dist_pdf()`, `dist_quantile()`, `dist_cdf_each()` and
  `dist_quantile_each()` for one call: every value then comes from the method. `verified = TRUE` always takes the method.

## GLS detrending with a stationary start (27 December 2026)

* `gls = cbar` together with `start = "stationary"` (`c < 0`): the limit of the DF-GLS t-ratio when the initial
  observation is drawn from the stationary law, in the two cases of the lemma on GLS detrending of the lead paper.
  If the span of the trend functions contains a continuous function delta_0 that is one at the origin (an intercept is
  the main instance), the limit is that of the zero start at the path J - J(0) delta_0. For trend functions that vanish
  at the origin the path is J itself. The functions of the t-ratio take it (`ltratio_cdf()`, `ltratio_pdf()`,
  `ltratio_icdf()`, `ltratio_mom()`, `dist_cdf()`, `dist_pdf()`, `dist_quantile()`, `dist_moments()`, `local_power()`),
  and so do those of the same pair: the coefficient statistic, the linear form and the law of the denominator, MZ_alpha
  and MSB.
* With an intercept critical values and p-values at the unit root do not change; the local power does. At the 5% point
  with an intercept and cbar = -7 the power at c = -10 is 0.430 with a stationary start and 0.758 with a zero start.
* Refused with `gls` and a start that is not zero: a design with a level that is present only before a break (not
  derived).

## The stationary start for every statistic, with and without regimes (27 December 2026)

* `start = "stationary"` for the statistic that detrends first (`dfl_detrend_first()`), with and without a volatility
  path, and for GLS detrending with a volatility path (`vol`), where it is the stationary start of the first regime.

## The fixed start for every statistic, with and without regimes (27 December 2026)

* `gamma0` (`g0`) for the statistic that detrends first and with GLS detrending. With an intercept the critical values of
  GLS detrending at the unit root do not depend on the start.
* GLS detrending with a fixed start and trend functions that do not vanish at the origin takes |c gamma0| (int
  delta_0^2)^(1/2) (|c gamma0| for an intercept; with regimes over omega_1) up to 200, and up to 50 with `c0` not zero,
  an error beyond, and returns `NaN` with a warning where a guard of the formula trips.
* A fixed start under regimes (`vol`) for each of the three statistics, by the formula along parabolas (refused before).
  There is no second evaluation: `verified = TRUE` is an error. The largest |c| times |gamma0|/omega_1 may be at most
  500, and where a guard of the formula trips the value is `NaN`, with a warning.

## GLS detrending with the first observation weighted (27 December 2026)

* `dfl_weight_first(D)` in place of `D`, together with `gls = cbar`, weights the first observation of the regression of
  GLS detrending by (1 - abar^2)^(1/2), as under a stationary start, instead of one: Elliott, G. (1999), "Efficient Tests
  for a Unit Root When the Initial Observation is Drawn from its Unconditional Distribution", International Economic
  Review 40, 767-783. It takes any design, also a level that is present only before a break, with a zero and with the
  stationary start, and with regimes; a fixed start is refused, and so are `dfl_weight_first(dfl_detrend_first(D))` and
  `dfl_detrend_first(dfl_weight_first(D))`. The GLS statistic with weight one is unchanged.
* The point-optimal functions take `dfl_weight_first(D)` as well: the test of Elliott (1999), whose power at c = cbar,
  `pt_envelope(c, dfl_weight_first(D), start = "stationary")`, is the Gaussian power envelope under a stationary start,
  for every design with an intercept. Without an intercept it is refused (the law at the unit root would depend on the
  first observation), as is a fixed start.

## Arguments (27 December 2026)

* New arguments `start` and `gamma0`, at the end of the argument lists and with a zero start as the default, of `pt_cdf()`,
  `pt_pdf()`, `pt_quantile()`, `pt_power()`, `pt_envelope()`, `mza_cdf()`, `mza_quantile()`, `msb_cdf()`,
  `msb_quantile()` and, for a design, `power_envelope()`; and `vol` of `local_power()`.
* A design has a new component `weighted`, `TRUE` for `dfl_weight_first()` only. The component `first` is unchanged: `TRUE`
  for `dfl_detrend_first()` only. Designs made by earlier versions, which have no `weighted`, still work and give the
  same values.
* No other value changes.

# dflimit 0.6.0

Version 0.5.0 was not released on CRAN, where this version follows 0.4.0: the changes of 0.5.0, among them the repairs
of a crash of the R session, of unbounded memory use and of wrong values for some arguments (see "Repairs" under 0.5.0),
reach CRAN with this version.

## A fixed start with two breaks or more: wrong values without a warning (19 December 2026)

* With a fixed start (`gamma0` not zero) and a design with two breaks or more, `dist_cdf()`, `dist_pdf()`,
  `dist_quantile()` and the functions `ltratio_*()` with a design could return wrong values without a warning. With
  two or three breaks the errors sit in a window above the unit root, c from about 3 to 4, and reach order one: for
  model A with breaks at 0.05, 0.5 and 0.95, c = c0 = 2.99 and a start of 2, the 1% point came out as -2.337 (C
  engine) where it is -2.567, and the density was negative near it. With four breaks or more they also occur at and
  below the unit root, there in the upper part of the distribution and small (with six breaks up to 1e-6 in F and
  2.5e-4 in f in the examples found), so that they looked plausible.
* The cause: the coefficients of the numerator of the fixed start's exponent were interpolated on one circle inside
  the poles, where the leading ones are lost to rounding, and the formula along parabolas uses them at arguments in
  the hundreds. The C engine (`nodedata` in `dfl_par.c`) now samples several circles and takes each coefficient from
  the one on which its measured error is smallest. The guard did not see the error, since it measures the smoothness
  of the table. Found and repaired by Raymond Kan.
* Laws with a zero or a stationary start do not change. The other laws with a fixed start change by less than 1e-10.
* Eight such laws are in the reference values (`tests/testthat/ref/par_ref.txt`, cases 289 to 296): the tests passed
  with the error before, and fail with it now.
* The guard now looks at the transform itself. With a fixed start, when a law is set up, each node of its grid compares
  the exponent of the start's term from its stored coefficients with a direct evaluation, at up to fourteen arguments,
  and looks at the modulus of the transform there, which cannot exceed one. A law in which the first differs by more
  than 1e-9, or the second exceeds one by more than 1e-8, is handed to the old engines with a warning that names the
  reason, as a law with an unresolved table is. In 720 laws with a fixed start (up to six breaks, c from -30 to 4) the
  first read 2e-11 at most, and it trips on the error above. The checks cost 4 to 6 per cent of the set-up of a law
  with a fixed start and nothing for the other laws; values do not change. Proposed by Raymond Kan.
* `verified = TRUE` no longer returns the formula's value where the two evaluations differ by more than 1e-9: it returns
  NaN at those arguments, with the warning that names both values, and a quantile whose check fails is NaN. In the
  laws above the value returned until now was the wrong one of the two. Where the second evaluation has no value the
  result is NaN as well, with a warning.
* Where the guard hands a value to the old engines and their inversion on paths has no value either, the result is NaN
  with a second warning.

## The breaks at which a design jumps (14 and 15 December 2026)

* `dfl_jumps(D)` returns the break fractions at which a design jumps, by the C engine's own rule (some regressor's values on
  its two sides differ by more than 1e-6 of that regressor's range); kinks and computational breaks are left out, also
  those of a Legendre basis of high degree (`dfl_ltrend(p)` with p >= 8) and of a regressor with large values, which the
  engine's earlier rule (1e-12 in absolute value) took for jumps. The law of the one-step statistic does not change by
  that (to 1e-11); the GLS law of `dfl_ltrend(16)`, an error before, is computed.
* The distribution function is returned in [0, 1]: far in the tails the rounding left values up to about 1e-10 below 0
  or above 1 in `dist_cdf()` and `ltratio_cdf()` (1 + 1.1e-10 with a fixed start at c = -300), which the C engine now
  sets to 0 or 1.

## The package compiles with musl (14 December 2026)

* Version 0.4.0 does not compile on Linux with the musl C library (Alpine Linux; CRAN's additional check "musl"): one
  function of the C engine (`dfl_gen.c`) is compiled in two versions, with and without AVX2, by the attribute
  `target_clones`, which needs indirect functions, and musl has none. The attribute is now used with glibc only; with
  musl the version without AVX2 is compiled. No value changes.

## Two repairs of the C engine (13 December 2026)

* A memory leak in the general engine (the C engine of dflimit-matlab, `cpath` of `dfl_det_path.c`): about 22 KB were
  lost for every distinct law (design, c, start) computed on a path around the roots, without bound over a loop of
  parameter values. It concerned the functions on the previous engines (`coef_*()`, `lin_cdf()`, `region_prob()`,
  `adfmax_*()`, `power_envelope()`, `pt_*()`, `lm_*()`, `msb_*()`, `verified = TRUE`); `dist_cdf()`, `dist_pdf()` and
  `dist_quantile()` by the form along parabolas were not affected. Found with the address sanitizer on the test suite,
  which reports no other leak.
* With an empty argument (`coef_cdf(numeric(0), "DU")`) the engine copied zero bytes to the address R holds for an
  empty vector, which the C standard does not allow (a report of the undefined-behaviour sanitizer). No value changes.

## One method for the t-ratio's distribution

* `ltratio_cdf()`, `ltratio_pdf()`, `ltratio_icdf()` (case codes and designs), `dist_cdf()`, `dist_pdf()`,
  `dist_quantile()` and, through them, `local_power()` compute by the form along parabolas of the lead paper's inversion
  formula (the C engine's `dfl_par.c`, a port of `src/DFPar.jl` of DFLimit.jl; dflimit-matlab 80e6c99):
  the characteristic function integrated along parabolas is tabulated once for a law, and every value is one integral
  of a fixed kernel. It covers every design, c0 on both sides, the three starts, GLS detrending, the statistic that
  detrends first and variance paths with one c or one for each regime. The distribution function at 1,000 arguments
  takes 12 to 13 ms from scratch on one thread and 5 to 6 ms on four (cases DU and DT), a single value 3 to 4 ms; on
  the side on which the parabola turns back (c0 > 0 with x < 0, c0 < 0 with x > 0) the first value takes 5 to 9 ms
  on one thread (see the next item). The values agree with those of DFLimit.jl
  to 1e-10 (quantiles to 1e-9 relative).
* Breaking: the arguments `method` and `engine` are removed from these functions (an error names them; with
  `rho != 1` they are still taken, by the previous engines), and `rule` is taken with `verified = TRUE` only. A fixed
  start (`g0`, `gamma0` not zero) with c > 4 is an error (the tables of some designs fail beyond, and
  the previous engines are not reliable). c > 12 is
  an error (the previous engines went to 16 or 20 and were unreliable there). The quantile searches start at
  `x0 = -1.5` and stop at `tol = 1e-11`.
* `verified = TRUE` is a second evaluation by the previous checked engines, with a warning where the two differ by
  more than 1e-9 and an error where those engines refuse the case.
* The side on which the parabola turns (3 December 2026, as in DFLimit.jl and the C engine of dflimit-matlab): the
  oscillating part of the tabulated function is separated by a ray from the turn of the parabola, in place of a smooth
  window. A first value there takes 5 to 9 ms in the C engine on one thread (62 to 138 before) and a further value 6
  to 9 microseconds (69 to 105). Laws that were handed to the previous engines and no longer are: c0 > c > 0; c0 just
  below c above the unit root (c = 10 to 12 with c0 = c - 1, where the hand-over took 0.3 to 0.5 s a value); fixed
  starts with |c g0| of 80 and more. Two rules on that side are corrected (near x* far below the unit root, off by
  5e-9 at c = -80, c0 = 2; the tail of the oscillating part with a fixed start far below the unit root, F off by 2e-5
  at g0 = 2, c = -60, c0 = 5). Every law with c0 = 0 and c <= 0 returns the values of before.
* Nothing handed to the previous engines (3 December 2026, evening, as in DFLimit.jl and the C engine of
  dflimit-matlab). The laws whose tables were left unresolved are computed by the formula: fixed starts far below the
  unit root and above it, GLS detrending above it; each was a rule of quadrature. A fixed start is computed up to
  c = 4 (3 before). Two corrections reach laws with a zero start: on the side on which the parabola turns with a large
  c0 the two parts of the tabulated function could disagree on where the table breaks, in windows of about 1% of the
  argument (no deterministic terms, c = 0, c0 = 15 was off by 1.5e-5 near its 1e-4 point, and not monotone there, in
  the version of the afternoon of 3 December); and a NaN in a table now reaches the guard. Every other law with a zero
  or a stationary start returns the values of before.
* What still comes from the previous engines: a normal component with `method` `"lines"` or `"mixture"`,
  `verified = TRUE`, `rho = -1` or c outside the formula's range (see the next section), the other functions
  (`ltratio_mom()`, `coef_*()`, `adfmax_*()`, `ltratio_region()` except the parabola, `ltratio_lincdf()`, `power_envelope()`, `pt_*()`, `lm_*()`, `mza_*()`,
  `msb_*()`), and the few laws whose table is not resolved (found only within 1e-7 of zero for a fixed start with c0 = 0 and |c g0| >= 750), with a warning that names the case. The previous
  functions remain, unexported, as `ltratio_cdf_old()`, `ltratio_pdf_old()`, `ltratio_icdf_old()`, `dist_cdf_old()`,
  `dist_pdf_old()` and `dist_quantile_old()`.
* Eight laws are kept between calls (`dfl_empty_caches()` frees them), and a vector of arguments goes over the
  threads. New tests: `tests/testthat/test-parabola.R` with the reference values of DFLimit.jl.

## A normal component on the formula along parabolas (6 December 2026, as in DFLimit.jl)

* The shift of the argument (the C engine of dflimit-matlab, branch shift-route, 9facf4e; DFLimit.jl 3703a3f): a normal
  component (`rho != 1`, the law of rho tau_c0 + sqrt(1 - rho^2) Z: the covariate-augmented t-ratio, the predictive
  regression) is computed by default (`method = "auto"`, or `"shift"` by name) by the formula along parabolas. The
  parabolic transform of rho tau_c0 + sqrt(1 - rho^2) Z is that of tau_c0 at (omega + i (1 - rho^2)/2)/rho^2, up to a real
  constant, so the value at x is the t-ratio's formula at x/rho with the transform on the line Im omega =
  (1 - rho^2)/(2 rho^2); on that line the transform is the Poisson average of its values on the real axis, which the law
  of tau_c0 tabulates already. A first value takes 6 to 40 ms on one thread and a further one 6 microseconds (the
  inversion on two lines took 58 to 480 ms a value, the normal average on the previous engines seconds above the unit
  root); the values agree with those of DFLimit.jl to 4.5e-12 in F, 1.6e-11 in f and 1.8e-10 in the quantiles (30 laws,
  `tests/testthat/ref/shift_ref.txt`).
* `"auto"` takes the shift of the argument wherever the formula covers the law: c from -550 to 12, to 4 with a fixed
  start, to -1e-4 with a stationary start; every rho, c0 and start. Outside that range, and with `verified = TRUE`, it
  takes the rule of before (the lines for 0.1 <= rho^2 <= 0.99 with a zero or stationary start at c <= 0, the mixture
  otherwise); `"lines"` and `"mixture"` remain by name, and `"shift"` by name outside the range is an error. rho = -1
  and rho = 0 as before.
* The parabola region (`ltratio_region()` with the general engine, type `"parabola"`: the t-ratio's region) is computed
  by the formula along parabolas, as `dist_cdf()`, instead of the previous engines (within 4e-14 of them).
* New tests in `tests/testthat/test-parabola.R`: the reference values of the shift (30 laws through `dist_*()` and
  `ltratio_*()` with the design), the rule, `verified = TRUE`, the refusals, the reflection and the parabola region.

# dflimit 0.5.0 (2026-11-27)

## The general engine and the automatic choice

* The general engine (the C engine of dflimit-matlab, branch general-engine, bda1973): the limits of the Dickey-Fuller statistics
  for any piecewise smooth deterministic design, by the inversion on paths around the roots of the moment generating
  function. Designs are made by `dfl_trend()` (polynomial trends of any order), `dfl_perron()` (Perron's models A, B,
  C with several breaks), `dfl_fdesign()` (regressors given by a function), `dfl_ltrend()`, `dfl_design_from_matrix()`
  (the regressor matrix of a sample, breaks given or detected) and `dfl_detrend_first()` (the statistic that detrends
  first), with a zero, fixed or stationary start, GLS detrending and a local null value. The general engine's own
  functions: `dist_cdf()`, `dist_pdf()`, `dist_quantile()`, `dist_moments()`, `coef_pdf()`, `coef_quantile()`,
  `coef_cdf_gp()`, `local_power()`, `lin_cdf()`, `lin_pdf()`, `lin_quantile()`, `v_cdf()`, `v_pdf()`,
  `adfmax_quantile()`, `region_prob()`, and the companions for any design: the point-optimal statistic and the power
  envelope (`pt_cdf()`, `pt_pdf()`, `pt_quantile()`, `pt_power()`, `pt_envelope()`), the LM statistic (`lm_cdf()`,
  `lm_quantile()`, `lm_power()`), MZ_alpha and MSB (`mza_cdf()`, `mza_quantile()`, `msb_cdf()`, `msb_quantile()`).
* The functions of the classical engine (`ltratio_cdf()` and the others) take a design in place of the case code, with
  the new arguments `start` and `gls`, and the new argument `engine = c("auto", "classical", "general")`: `"auto"`
  takes the faster engine at the same accuracy where the classical engine accepts the computation (the rule of the C
  router, measured on both engines) and the general engine elsewhere. `"auto"` is the default, for a case code as for a
  design: where it takes the general engine for a case code the two engines agree to about 1e-9, and the values move
  in the tenth digit or below against 0.4.x; `engine = "classical"` gives the classical values, bit for bit those of
  before. `adfmax_cdf()`, `adfmax_pdf()`,
  `adfmax_icdf()` and `ltratio_region()` take a fixed start `g0` (also with a case code), which the classical engine
  does not have: the general engine computes it (`engine = "classical"` is then an error).
* The C engine of dflimit-matlab 4910ea2: the line integral with the explicit kernel for the general designs of rank one
  or two (polynomial trends of any order, an intercept with sines and cosines, the statistic that detrends first for a
  continuous design with d(0) != 0; zero or stationary start, least squares detrending): `dist_cdf()`, `dist_pdf()` and
  `dist_quantile()` take `method = c("auto", "line", "paths")`; `"auto"` takes the line integral at `c0 = 0` for
  `c >= -20`, 2.2 to 3.5 times faster than the inversion on paths per value and 1.8 to 2.7 times per quantile, and the
  paths elsewhere; `"line"` stops with the reason where it does not cover the design. `ltratio_cdf()`, `ltratio_pdf()`
  and `ltratio_icdf()` with a design take `method = "line"` (for a design that is a classical case, the classical line
  integral) or `"paths"` (the general engine's paths). The values at `c0 = 0` for these designs move within 2e-11 (the
  line integral against the paths). The classical line integral takes its inner integrals on fixed node layouts at
  `c <= 0`, `c0 = 0` (as the Julia engine; 8 to 20 times faster in case DK, 2 to 3 times in the other cases, the values
  within 3.2e-12 of before), so that the router keeps the classical engine at `c0 = 0` below `c = -20` again, and the
  coefficient statistic (`coef_cdf()`, `coef_icdf()`) takes the classical engine at its points with `c0 + y > 0` and in
  case DU (its slowdown by three times at `c = -5` in case DU is gone). A quantile search whose last Newton step was below
  half an ulp no longer falls into bisection.
* `ltratio_region()` with `engine = "auto"` takes the engine of the C router (`dfl_autoengine`) for the parabola: the
  general engine at `c0 = 0` for `-20 <= c <= 0` (its line integral, 3.5 to 45 times faster than the classical region
  code), as the MEX file and DFLimit.jl; it took the classical engine for every region of case DK. With a design that is
  case DK (`dfl_trend(-1)` with a zero start) the argument `engine` was dropped; it is passed on.

## Extensions of the limit

* The extensions of the limit (the C engine of dflimit-matlab, branch extensions): volatility and persistence regimes
  (`dfl_volpath()` and the argument `vol` of `dist_cdf()`, `dist_pdf()`, `dist_quantile()`, `ltratio_cdf()`,
  `ltratio_pdf()`, `ltratio_icdf()`, with `c` a vector of one value per regime), a normal component (the argument `rho`
  of the same functions: the covariate-augmented t-ratio and the predictive regression, `cadf_c0()`, `predictive_c0()`;
  `method = "lines"` or `"mixture"`), and the first seasonal t-ratio of Hylleberg, Engle, Granger and Yoo
  (`hegy_t3_cdf()`, `hegy_t3_pdf()`, `hegy_t3_quantile()`). Calls without them are unchanged. The general engine's outer
  contour is steepened while either group of roots leaves its side of the imaginary axis (the engine's designs are not
  affected). Tests against the reference values of the Julia engine (`tests/testthat/ref/ext_ref.txt`).
* The C engine of dflimit-matlab 8be66f6 (November 28, 2026), the regime variants of DFLimit.jl: `vol` now goes with
  GLS detrending (`gls`), with the statistic that detrends first (`dfl_detrend_first()`) and with a stationary start,
  that of the first regime, J(0) ~ N(0, omega_1^2/(-2 c_1)), which needs `c < 0` on the first regime; GLS detrending
  and the statistic that detrends first take the zero start, as without `vol`. With a case code, cases SU, ST and DG
  take `vol`. A fixed start (`gamma0 != 0`, `g0 != 0`) under more than one regime is refused with an error (the
  engine's paths of a fixed start are laid for a constant variance and persistence). Tests against the new reference
  values of the Julia engine.
* The C engine of dflimit-matlab ffeb48e (November 28, 2026): the outer contour under regimes starts at 70 degrees, as
  in DFLimit.jl. Under regimes a root of the transform can come close to the imaginary axis far out on the engine's
  45-degree hyperbola (an early regime of high variance with a break in the deterministic terms or a persistence that
  changes); its part of the outer integrand is then not damped and turns faster than the outer step resolves. The
  default rule of one evaluation lost the same amount at every x, more than 1e-5 in 17 of 1456 cases (3.8e-4 at most),
  and in the far upper tail `dist_cdf()` refused the value with its range error. The hyperbola under regimes now starts
  at 70 degrees with a thin outer step (`rule = "thin"` and `"outer"`) of twice its own: the largest error on those
  cases is 1.7e-8, on 195 nodes on average against 140, and one value takes 1.3 to 1.6 times as long (1.2 to 1.4 times
  in Julia). The values under regimes move by the error they had: up to 4e-10 in F, 1.2e-8 in f and 5e-10 in the
  quantiles on the cases of `tests/testthat/ref/ext_ref.txt`, which is written anew. The engine's own designs keep
  their contour, bit for bit. Tests (off CRAN): the four cases of DFLimit.jl in which the thin step on the 45-degree
  hyperbola failed, against the checked computation into the far upper tail.
* The C engine of dflimit-matlab 21d6fb9 (branch order-n, November 30, 2026), the regimes by two sweeps of DFLimit.jl
  (branch order-n, `src/DFDet_step.jl`): from six regimes on the transform under volatility and persistence regimes is
  computed with the design's own functionals only, whose covariances come from two sweeps over the regimes (the linear
  system of the lead paper's section on the joint moment generating function, its differential equation, solved
  backward and forward by the 2 x 2 transfer matrix of each regime), at a cost linear in the number of regimes; the
  model of before carried the value of the path at every regime date as a functional, at a cost that grew with the cube
  of their number. The choice is automatic and nothing in the interface changes; below six regimes the values are those
  of before, bit for bit, and from six on the two routes agree to 1e-13 in the distribution function (the tests of the C
  engine). The gateway took at most 64 regimes; it now takes a path of any number (`vol` with one regime per
  observation: a first value at 681 regimes in 0.14 to 0.27 s, each further one in 3 to 8 ms, ten threads).
* `dfl_variance_profile(y, D, lags = 0, residuals = "null")` (new; `variance_profile` of DFLimit.jl, with the prefix of
  the package's constructors, as `dfl_volpath()`): the variance profile of the series `y` for the design `D` with one
  regime per observation, as a volatility path for `vol`, the estimator of the lead paper's proposition "An estimated
  variance path", at which `dist_cdf()` and the other functions with `vol` give the p-value of the t-ratio when the
  innovation variance changes in an unknown way. The unit root is imposed, in two steps: the differences are regressed on
  the differenced trend functions, with the jumps of the trend functions left in, and those residuals on their own
  `lags` lags; the squared residual of an observation that follows a jump is that of the next observation, and the first
  `lags + 1` take the mean of the first that exist. `residuals = "level"` takes the residuals of the regression with the
  lagged level instead, which estimate the same profile but make the test reject too often; it is there so that the
  comparison can be reproduced. A residual that is zero is refused. Computed by the C engine (`dfl_variance_profile`).
  Tests (`tests/testthat/test-profile.R`): the profile against a hand computation at 0 and 2 lags and against the values
  of DFLimit.jl (`tests/testthat/ref/step_ref.txt`, a subset of `c/test/step_ref.txt` of dflimit-matlab), the refusals,
  the p-values and 5% points of the four statistics of the paper's illustration at the profile of the Treasury bill
  rate (`tests/testthat/ref/tb3ms.txt`; p-values 0.392, 0.217, 0.021 and 0.019 for the linear trend, the break in level
  and slope, the break in the slope with the statistic that detrends first and with GLS detrending), the regime calls
  at 18 and 55 regimes against the Julia engine, and 661 regimes of equal variance against the engine without regimes.

## Repairs

Four errors of the engine are repaired first (the C engine of dflimit-matlab 0.5.0, the repairs of DFLimit.jl 0.5.0; the
next four entries, outside whose regions the values are unchanged), then the later repairs.

* Large `x` above the unit root crashed R. In the bulk of the distribution at `c = 7` and beyond (`x` in the
  hundreds) the line integral needs a Gauss-Legendre rule of more than 4096 nodes, which the engine does not hold:
  `ltratio_cdf(751, "DT", 7)` ended the R session with a segmentation fault. Such a point is now refused before it is
  evaluated, and `method = "auto"` takes the conditional integral there (0.990824, in 0.2 seconds).
* A negative local null value near zero took unbounded memory. With `c0 < 0` close to zero and `x > 0`, in every case
  and with every start, the paths of the line integral grow like `(x/c0)^2` and every node was stored:
  `ltratio_cdf(0.05, "SK", -1e-3, c0 = -1e-3)` took more than 2 GB within two seconds, with no bound. Paths are now summed as they are built and limited to two million nodes; beyond that
  `method = "auto"` takes the conditional integral, with a warning where its value is flagged, and `method = "single"`
  (and case DG, which has the line integral only) raises an error that names the arguments. Below the limit such a
  call needs a few megabytes instead of up to 1 GB.
* Wrong values with a fixed start. With a fixed start (`g0 != 0`), `c0` of -0.01 or -0.001, `x > 0` and `c >= 0`, the
  line integral returned wrong values, from errors of 1e-7 and 2.4e-3 that look plausible to 1e74 and beyond:
  `ltratio_cdf(1.5, "DK", 0, c0 = -0.01, g0 = 1)` gave 6.03e74 for 0.960992, `ltratio_cdf(1.5, "DK", 2, c0 = -0.01,
  g0 = 1)` 0.08440 for 0.08676. Case DK was affected by default, cases DU and DT with `method = "single"`. A piece of
  the path that should descend climbed and cancelled against its neighbour; such a piece is now cut back. The same fault
  gave -3.5e86 for 0.48 in case DU with `c = -20`, `c0 = 1`, `g0 = 1`, `method = "single"`, and 1.1e13 for 0.68267 for
  `ltratio_cdf(0, "DK", 0, c0 = -1e-4)`.
* Wrong values of the linear form for small `|a|`. `ltratio_lincdf()` inverted the characteristic function of U - aV
  by the formula of Gil-Pelaez on a grid that ends at u = 4000. At `a = 0` (the law of U, whose density is infinite at
  the edge b = -1/2 of its support) the transform decays only like u^(-1/2), and the values were off by up to 7e-2
  within 1e-3 of the edge, 1e-2 within 1e-2 of it and 1e-4 in the bulk, in cases DK and DG alike, as low as -1.5e-2
  below the support and above 1 by up to 5e-5: `ltratio_lincdf(-0.4, 0, "DK")` gave 0.345291 for 0.345279
  (`pchisq(0.2, 1)`), `ltratio_lincdf(-0.5, 0, "DG")` 0.0197 for 0. The error stays at that size for `|a|` up to about
  3e-3, falls to 1e-3 in case DK (4e-5 in case DG) at `|a| = 0.3`, and is larger where U and V are concentrated (`c`
  of -50 and below) and where U - aV is wide (up to 1.2e-2 in case DK at `c = 5`); `P(V <= b)` (`a = NaN`) was off by
  4e-2 at `c = -200`. Where the transform has not decayed by the end of the grid, or `c > 0`, the value now comes from
  a conditional integral (the region {U <= aV + b} in case DK, the conditional integral given U + 1/2 in case DG), to
  about 1e-10, within [0, 1] and 0 below the support; `P(V <= b)` takes a longer or finer grid. `power_envelope()`
  near `c = 0` takes the conditional integral too (in case DG it fell below `alpha` there). `ltratio_lincdf()` now
  requires `c >= -550`, in case DG `c` up to about 3.5 at `cbar = -13.5` and for `a = NaN` `c` up to about 7 (an error
  beyond). Other values are unchanged; `ltratio_region()` with `v0 > 0` changes with P(V < v0) at `c <= -50` and `c >
  2`.
* The C engine of dflimit-matlab a3c8e33: the upper tail above the unit root. Above the unit root the t-ratio with
  `c0 != c` has its upper tail at x of the order (c - c0) e^c/(2c), and the default route returned values of the
  distribution function outside [0, 1] there without a warning (case DK at c = 10, c0 = 2: 0.8415 for 0.7436 at
  x = 1e4, -1.3674 for 0.9993 at x = 3e4; at c = 10, c0 = 9: 1.0479 for 0.9936 at x = 3e3; also with `verified = TRUE`
  and `engine = "classical"`): beyond the line integral's bound the conditional integral returned its one evaluation
  where its checked value was flagged, off by up to 14 in case DK. Case DK now takes the checked value (within 1.3e-8
  of an independent computation up to c = 14); for c > 4 the three cases take the conditional integral at x > 300 too
  (the line integral of cases DU, DT exhausted the memory at c = 16, c0 = 0 at the median, and its size overflowed an
  int in the C engine), and case DK with `c0 > c` at x < -20 (where the line integral was off by up to 1.5e-3); above
  c = 14 these points stop with an error that names the case, c, c0, x and the region computed, with `verified = TRUE`
  too (the conditional integral is off by up to 7.7e-5 in case DK at c = 16 and gives 1e44 in case DT). The general
  engine (`engine = "general"`) cut its line as if c0 were 0 and was off by 1.1e-3 at c = 10, c0 = 9, x = 1000: now
  within 2e-13. Every distribution function of both engines ends with a check of its values: outside [0, 1] by more
  than 1e-8 an error that names the call.
* The C engine of dflimit-matlab 06bb2cd: the general engine above the unit root. The coefficient statistic far above
  the unit root was silently wrong in the general engine (the segment of the path around the positive root, shorter than
  1e-12 from c = 16 on, got no panel; case DK at c = 20 gave 0.3128 for the 30% point with `engine = "general"`; the
  default route takes the classical engine there): now within 2.4e-9 of the classical engine up to c = 20 without
  deterministic terms and 1.5e-8 up to c = 16 with them. The moments of the general engine, which the default route
  takes at `c0 = 0`, were off by 6e-4 relative at c = 15 and 0.95 at c = 20 (an absolute rounding error of 1e-16 in the
  matrix of the transform): now within 1.1e-14 of the classical engine. `ltratio_mom(4, "DT", 0, c0 = -2)` stopped with
  an error on the default route (the circle of the Cauchy integrals continued the wrong logarithm): now within 2.4e-14.
  The density of the coefficient statistic with a fixed start above the unit root (`coef_pdf()`) was off by up to 0.12
  at c from 1 to 5 without a warning (the path around the positive roots came too close to the double pole of its
  kernel): now within about 1e-8 of the single inversion of DFKan (DFLimit.jl). `coef_cdf_gp()` stops with an error that
  names the grid size `N` that serves where its grid does not resolve the transform (it was off by 1.1e-2 at c = 12 and
  by 15 at c = 20 for the 30% point of case DK). Every function of the general engine stops with an error above c = 16
  with deterministic terms (10 with them and a fixed start) and above c = 20 without them, where the roots of its
  transform are no longer resolved in double precision; `engine = "auto"` takes the classical engine there.
* The general engine refuses, with an error, what it does not compute accurately: the LM statistic above `c = 10`, the
  point-optimal statistic where the grid of its inversion does not resolve the transform (far above the unit root;
  the message names the `N` that would do) and at `|q|` beyond the range of the grid, probabilities and levels outside
  (0, 1), and a point of the outer contour whose paths around the roots would need more than a million nodes (as the
  design (1 + r, 1{r <= 0.4}) at every `c`, which took gigabytes before). The law of V is 0 at `b <= 0`, the envelopes
  are `NaN` at `c = NaN`.
* The C engine of dflimit-matlab 8f78233: a design whose roots run off along the outer contour (as (1 + r, 1{r <= 0.4}))
  is refused before any inner integral, in 0.1 s and a few MB (it took 1.4 s and 1.2 GB before the refusal), and the
  test of it runs on CRAN; the outer hyperbola refuses more than 1e5 nodes and the moments a grid of more than 1e6
  points; at non-finite arguments every function of the general engine and of the router gives the limit or an error
  that names the argument (`coef_cdf_gp()` at y = +-Inf, the searches from a start value of +-Inf and the point-optimal
  statistic at c = +-Inf did not return in C; the wrappers refused most of these already); the rules of the general
  engine far from the unit root start at c = -60 (they started at c = -100, and on -100 <= c < -60 the general engine
  was off by up to 1.4e-9, now 5e-13). `ltratio_region()` with case DK gives 1, 0 at b = Inf, -Inf (the classical code
  gave 0) and refuses a non-finite slope.
* The C engine of dflimit-matlab 35a6799 (branch extensions), four repairs of DFLimit.jl (November 26, 2026):
  - `lm_cdf()`, `lm_quantile()` and `lm_power()` refuse a design whose span does not contain the constant, with the
    message of DFLimit.jl and the design's name: the limit -1/(2 sqrt V) holds only then (`r` alone, `r` and `exp(r)`, a
    level dummy with `r` gave the limit of the linear trend). The span is decided on the values of the piecewise
    polynomial design at Chebyshev points of each piece (exactly for polynomial trends, breaks and dummies, to 1e-6 for
    the interpolants of `dfl_fdesign()` and `dfl_design_from_matrix()`). `lm_cdf()` now asks the engine at every point,
    so that the refusal holds at non-finite points too.
  - No NaN, hang or silently wrong value at a finite point: F and f were NaN at the ulps above `x = -500/4^k` (a panel a
    few ulps long at the end of a geometric partition of the fixed node layouts) and for `0 < |x|` below about 1e-162
    (the Gaussian factor of the ray underflowed); far in the tails the fixed layouts lost up to 2e-3 (case DK at `c = 0`:
    1 + 1.3e-6 at `x = 31.25`, refused; case DU at `c = -10`: 4.9e-7 at `x = -250`) and now serve `-50 <= x <= 15`
    only; the general engine's paths at a tiny `x < 0` hung (the asymptotic series of the incomplete Gaussian
    integrals) or gave a NaN density.
  - `verified = TRUE` with a zero start and `c0 > 0` below `c = -20` takes the line integral (the checked conditional
    integral was off by 2e-8 at `c = -100`, `c0 = 3`, case DU, the 99% point).
  - `method = "lines"` or `"mixture"` without `rho` is refused with the message of DFLimit.jl ("method must be 'auto',
    'line' ... or 'paths' ...").
  Elsewhere the values are unchanged; the reference subsets of the tests did not move.
* The C engine of dflimit-matlab 1914e58 (November 27, 2026): with `engine = "general"` the line integral far above the
  unit root at large `x` did not return (case DU at `c = 10`, `x = 7860`: its outer nodes filled the memo of the general
  engine's transform, whose search then never ended); now that memo fills at most half its slots and the bound of the
  inner rules is checked before the transform at all the outer nodes, so that the paths compute such points (2 s there).
* The C engine of dflimit-matlab 289b977 (November 27, 2026): on Windows one call could differ from the next in the
  last digits (by a few units of the sixteenth digit). A new Windows thread starts with the system's floating-point
  setting and not with that of R, so the calling thread and the engine's worker threads rounded the elementary
  functions differently, and which thread took which part of a sum varied from call to call. The workers now take the
  setting of the calling thread. Linux and macOS were not affected. A compiler warning of GCC 14 about an allocation
  size in the constructor behind `dfl_fdesign()` is gone (a negative number of breaks is refused first).

## Rules, timings and documentation

* The devices of Bao and Kan (the C engine of dflimit-matlab, branch kan-devices, a port of the module DFKan of
  DFLimit.jl): the numerical devices of Yong Bao and Raymond Kan, "Exact Finite-Sample Distribution and Moments of the
  Least Squares Estimator in First-Order Autoregressions: O(1) Algorithms". By default the coefficient statistic
  (`coef_cdf()`, `coef_icdf()`, `coef_pdf()`, which now takes a case code, and the new `coef_mom()`) in the cases DK, DU,
  DT (zero or fixed start) and SK, SU, ST up to c = 20, the linear form (`ltratio_lincdf()`) in case DK for a != 0 and
  -100 <= c <= 4 and for the designs of the six cases (any start) for -100 <= c <= 2, and the power envelope
  (`power_envelope()`) in case DK for c <= -1e-4 are one inversion of the closed-form joint characteristic function along
  the ray of the half-plane, and the moments of the t-ratio (`ltratio_mom()`) come from one jet per node, up to c = 20;
  the point-optimal statistic (`pt_cdf()`, `pt_pdf()`, `pt_quantile()`, `pt_power()`, `pt_envelope()`) up to c = 4 and
  `coef_cdf_gp()` (zero or stationary start) up to c = 5 are the single inversion of the general engine's transform, with
  the branch of the square root of its determinant from the pivots at each point (their `N` and `umax` now default to
  `NULL`; given, they choose the fixed grid of before). New arguments `method` (`"inversion"` or `"jets"` forces the
  devices, `"engine"` the computation of before, which reproduces those values, `"grid"` the fixed grid of the
  point-optimal functions and `coef_cdf_gp()`), `tol`, `verified` and `err` (the error estimates); a warning names the
  values whose estimate exceeds the tolerance. Within 6e-15 of DFLimit.jl; against the computation of before the values
  move by up to 5.5e-13 for the coefficient statistic, 3.3e-10 for the envelope (the bisection of before to 1e-9) and
  3.7e-11 for the point-optimal statistic, and the quantiles of the coefficient statistic by up to the width 1e-9 at which
  the search of before stopped; with a fixed start above the unit root the engines' moments were off (0.39 relative at
  c = 2, c0 = -2, g0 = 1 in case DK). Warm time per value against the computation of before: 0.005 to 0.24 for the
  half-plane statistics, 0.013 to 0.23 for the moments, 0.08 to 0.4 for the point-optimal statistic. The branches of
  P(t), M_0(t) and the roots inside the engines are fixed at each point the same way (the values move by at most
  4.2e-13, at the same cost).
* The rules of one evaluation (the C engine of dflimit-matlab, branch faster-rules, a port of DFLimit.jl fde1632 to
  9c71860): one evaluation of the general engine's inversion on paths (`dist_cdf()`, `dist_pdf()`, `dist_quantile()`,
  and `ltratio_cdf()`, `ltratio_pdf()`, `ltratio_icdf()` where the rule of the engines takes the general engine) takes the
  outer hyperbola with 1.5 times the step and the paths around the roots with 16 nodes per panel and 32 on the tails of
  their rays (24 and 40 before; 32 and 48 for 48 and 64 with a fixed start) where that holds, about half the time, and by
  regions of the start, the deterministic terms, `c` and `c0` the rule of before or a finer one; the new argument `rule`
  (`"auto"`, the default; `"present"` the rule of before, which `verified = TRUE` takes; `"thin"`, `"inner"`, `"outer"`,
  `"fine"`, `"finestep"`) names a rule. The values move by up to 7.6e-10 in the distribution function and 4e-9 of the
  peak in the density. The classical engine's contour integral (a fixed start in cases DU, DT) takes 32 nodes for 64 and
  the outer step 1.5 times as long, its conditional integral 48 or 64 nodes for 96, where they hold (within 6.2e-11 of the
  checked computation). A fixed start: the paths of the general engine count the growth of the v-kernels of the upper
  tail at every `c` (`dist_cdf(c(9.732, 12, 20), dfl_trend(-1), 0, start = "fixed", gamma0 = 1)` gave 1 - 2e-7, 1.013
  and 9.5e38 and was refused by the final check; now 1); case DK with `c0 < 0` near the unit root takes the classical
  engine (`ltratio_cdf(45.11, "DK", 0.5, c0 = -10, g0 = 1)` was refused, now 0.99981515720); cases DU, DT far from the
  unit root (`c0 > 0` below c = -20, below -10 where |c g0| > 20, any `c0` below c = -20 where |c g0| > 60) take the
  general engine, where the contour integral's one evaluation was off by up to 2.2e-2 of the peak of the density, and
  the classical engine warns there ("may be off by more than 1e-5"). The quantile searches start from the moments from
  jets of Bao and Kan and take F and f from one pass of the general engine's paths where it computes (the quantiles bit
  for bit those of the two evaluations). Warm time against the rules of before: the general engine's paths 0.47 to 0.71
  (1.4 to 1.7 in the cells of the finer steps near the unit root), the contour integral 0.39 to 0.69, the conditional
  integral 0.55 to 0.84, the quantiles with `c0 != 0` 0.26 to 0.31.
* The C engine of dflimit-matlab, branch engine-rules: the choice of engine (`engine = "auto"`) re-derived after the
  thinner rules of one evaluation from interleaved timings of the two C engines (a cell moved where the other engine was
  at least 1.5 times faster): the general engine also with a zero start and `c0 > 0` at `c = -100` and in case DT up to
  `c = 2`, with `c0 < 0` in case DK for `-5 < c <= 0` and in case DT at every `c <= 0`, at `c0 = 0` in cases DU, DT for
  `0 < c <= 0.5` and in case DT below `c = -20`, with a fixed start in case DK also where `|g0| <= 1` with `|c g0| <= 50`
  and `c >= -100`, for the quantiles of case ST from `c = -0.5` on and for the parabola of `ltratio_region()` at `c0 = 0`
  for `-20 <= c <= 0`. Where the rule now takes the other engine, values move by less than 1e-7. The general engine's `method
  = "auto"` takes its paths just above the unit root (`0 < c <= 0.5`) for designs with deterministic terms and the line
  integral with `c0 > 0` at the points `x < 0` on the vertical line, where the paths' one evaluation was off by up to
  1e-3 in the lower tail;
  and it warns above `c = 5.5` for designs beyond the classical cases and a fixed start with deterministic terms, where
  one evaluation of the paths may be off by more than 1e-5 in the upper tail.
* The two papers: the package cites the lead paper, Bao, Broda and Kan, "Exact Limiting Distributions of Unit Root
  t-Ratios" (SSRN 7745921), the paper of the general engine and of the
  inversion formula on paths, and, for the classical engine and its representations, its companion, "Low-Rank
  Representations of the Classical Dickey-Fuller Limits, with an Extension to Predictive Regressions" (SSRN 7725619,
  the posting that carried the former title "... and Some Related Statistics"): DESCRIPTION, `inst/CITATION` (both
  entries), the help pages, README, `CITATION.cff` and `.zenodo.json`.
* The tests compare the general engine and the router with the values of the Julia engine (DFLimit.jl), a subset of
  them on CRAN; the reference values are copied from dflimit-matlab by `tools/det-ref-subset.R`.
* The C engine of dflimit-matlab 762c39c: the templates of the devices of Bao and Kan are `src/dfl_kan_jet.h` and
  `src/dfl_kan_logcf.h` (they were `.inc` files, for which `R CMD check` gave the WARNING "unlikely file names for
  src files"); the sources are otherwise unchanged.

# dflimit 0.4.0

* The documentation and the comments refer to the representations by name (the line integral, the contour integral
  and the conditional integral representation) instead of by the paper's theorem and equation numbers. The results are
  unchanged.
* The C engine is now copied from dflimit-matlab, the repository of the MATLAB package, which holds the C engine since
  it left the paper's repository (`tools/sync-engine.sh /path/to/dflimit-matlab`); the sources are unchanged.
* Prepared for the first submission to CRAN: the engine uses two threads under any `R CMD check` (not only with
  `--as-cran`), the slowest test is skipped on CRAN, and the DESCRIPTION has URLs and DOIs; the results are unchanged.

# dflimit 0.3.0

* Every value is now one evaluation by one method by default: no second evaluation, no refinement driven by an error
  estimate, no fallback to another representation and no recomputation of the tails. `"auto"` takes at each point the
  fastest representation that one evaluation gives to well below 1e-5 (the section Methods and ranges of
  `?ltratio_cdf`). The new argument `verified = TRUE` of `ltratio_cdf`, `ltratio_pdf`, `ltratio_icdf`, `coef_cdf` and
  `coef_icdf` gives the checked computation of before (error estimates, the agreement of two evaluations, the
  fallbacks and the recomputation of the tails), and reproduces the values of before. Where the parameters lie in a
  regime in which one evaluation is known to be brittle (with the conditional integral: a zero start with `c0 > 0`
  below the unit root, case DK with `c0 != 0` for `c > -5`, case SK for `c > -0.5`, `c < -100` with a zero start and
  `c < -50` with a stationary one, a fixed start below `c = -20` in case DK and `c = -30` in cases DU, DT; with the
  contour integral: `c0 > 0` for `c < -15`, `c0 < 0` for `c > 1`, and in case DU `c0 > 3` for `c > 1.5`) a warning names
  the regime, once per call. Away from these regimes the default values agree with the verified ones to well below
  1e-5 (to 5e-9 at the reference points of the contour integral).
* A third representation, the contour integral (`method = "contour"`), for a fixed start `g0 != 0` in cases DU and DT:
  a double integral from the inversion formula of the paper on paths around the singularities of the moment
  generating function, with the integral over v in closed form, the paths in s around the roots of the determinant and a hyperbola in t, an explicit integrand where the line
  integral needs the noncentral kernel, itself an integral. `"auto"` takes it there (one evaluation takes 5 to 12 ms a value on ten threads, against 8 to 89 ms for the line integral with its noncentral kernel and 0.24 to 0.28 s for the conditional integral), except for `c > 1` with `c0 < 0` and, in case DU,
  for `c > 1.5` with `c0 > 3`, where it fails and the conditional integral serves. Where the line integral was
  accurate the values change by at most 4e-13 (3.5e-10 at the corner `(c g0)^2/2 = 7200` of case DT, where the line
  integral is the less accurate); with `c0 > 0` at `c` below about -60 the line integral, which `"auto"` took before,
  is wrong (`ltratio_cdf` gave values up to 1e83 there), and the values are now right. `method = "contour"` elsewhere
  is an error.
* The moments of case DK with a fixed start (`ltratio_mom`) were NaN below `c` of about -280 (a factor of the moment
  generating function overflowed); it is now computed in a form that stays finite.
* The C engine re-synced from DF-Limit (November 2026). The power envelope of the trend case,
  `power_envelope(c, "DG")`, uses the weight `a = c^2/(2 (c - 1))` of the point-optimal invariant test of Elliott,
  Rothenberg and Stock (it used `c/2`, the weight of case DK; the curve rises by at most 3e-5). With a stationary
  start the functions raise an error for `c > -1e-4`, where the variance `-1/(2c)` of the start is too large for the
  quadrature. In case SK the conditional integral no longer cuts off the mass of `V` near zero as `c` tends to zero:
  the coefficient statistic of case SK was off by up to 1e-3 for `c` between -0.01 and 0 (`coef_cdf(-8.039, "SK",
  -0.001)` gave 6e-6 for 0.0010438).
