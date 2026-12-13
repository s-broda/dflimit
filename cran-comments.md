## Submission

This is dflimit 0.6.0, an update of 0.4.0, which CRAN published on 13 December 2026.

It comes soon after that first version because 0.4.0 has three defects in its C engine, found after its submission
(20 November 2026) while it was in the queue:

* a segmentation fault: `ltratio_cdf(751, "DT", 7)` ends the R session;
* unbounded memory use: `ltratio_cdf(0.05, "SK", -1e-3, c0 = -1e-3)` takes more than 2 GB within seconds;
* wrong values without a warning: `ltratio_cdf(1.5, "DK", 0, c0 = -0.01, g0 = 1)` returns 6.03e74 for 0.960992.

All three concern arguments at or above the unit root with a local null value or a fixed start; the values elsewhere
are those of 0.4.0. In 0.6.0 the three calls return 0.990824, 0.547491 and 0.960992 (checked with both versions
installed side by side, 13 December 2026).

The version is not a patch release: it also contains the development since November (NEWS.md has the details; 0.5.0
was not released on CRAN):

* the t-ratio's distribution function, density and quantiles are computed by one method for every case, the form
  along parabolas of the inversion formula of the first paper below; the arguments `method` and `engine` of these
  functions are removed (an error names them). No package on CRAN depends on dflimit;
* a second engine for any piecewise smooth deterministic terms (polynomial trends of any order, breaks in level and
  slope, GLS detrending), with designs (`dfl_trend()`, `dfl_perron()`, `dfl_fdesign()`, ...) and its own functions
  (`dist_cdf()`, `region_prob()`, `pt_cdf()`, `lm_cdf()`, ...);
* three extensions of the limit: volatility and persistence regimes (`dfl_volpath()`, the argument `vol`), a normal
  component (`rho`, `cadf_c0()`, `predictive_c0()`) and the first seasonal t-ratio (`hegy_t3_cdf()`, ...).

## Test environments

* local macOS Tahoe 26.5 (aarch64-apple-darwin20), R 4.5.2 (CRAN binary), Apple clang 21.0.0: `R CMD check
  --as-cran` on the tarball of 0.6.0 built by `R CMD build` (13 December 2026).
* GitHub Actions, R-release on windows-latest, macos-latest and ubuntu-latest, `R CMD check --as-cran --no-manual`:
  Status OK on all three for the sources of this version (6 December 2026).
* the same machine, R 4.5.2: the shared library built with clang 23.1.2 and `-fsanitize=address,undefined`; the
  full test suite (the blocks skipped on CRAN included) and all examples ran without a report of the address, the
  undefined-behaviour or the leak sanitizer (13 December 2026).
* the same machine: the package installed with strict compiler warnings (`-Wall -pedantic -Wstrict-prototypes` for
  C, `-Wall -pedantic` for C++) with Apple clang 21 and with clang 23.1.2: seven unused static functions or
  constants, nothing else.
* TO BE FILLED IN BEFORE SUBMISSION: win-builder (R-devel and R-release).

## R CMD check results

0 errors | 0 warnings | 1 note, apart from two messages of the local installation (below)

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Simon A. Broda <simon.broda@hslu.ch>'
  Days since last update: N    (TO BE FILLED IN; see "Submission" above for the reason)

Of the local installation only:

* checking whether package 'dflimit' can be installed ... WARNING
  `R_ext/Boolean.h:62:36: warning: unknown warning group '-Wfixed-enum-extension', ignored`: R 4.5.2's own header
  with Apple clang 21; it appears for every package with compiled code on this machine.
* checking HTML version of manual ... NOTE
  Skipping checking HTML validation: 'tidy' doesn't look like recent enough HTML Tidy.

## Notes for the reviewers

* Threads: the C engine evaluates its quadrature rules on a pool of worker threads (POSIX threads; Windows threads on
  Windows). Under `R CMD check` the package uses two threads: the thread count is set to 2 when the package is
  loaded with `_R_CHECK_LIMIT_CORES_` or `_R_CHECK_PACKAGE_NAME_` set, and the tests set it to 2 explicitly. In the
  check above the tests took 113 s of CPU time in 64 s elapsed.
* Run time: no example takes more than 0.8 s (user time; the longest, `lm_cdf`, 0.72 s user and 0.71 s elapsed).
  Nine test blocks are skipped on CRAN.
* The method is that of two working papers by Bao, Broda and Kan (2026), "Exact Limiting Distributions of Unit Root
  t-Ratios", <https://doi.org/10.2139/ssrn.7745921>, and its companion, "Low-Rank Representations of
  the Classical Dickey-Fuller Limits, with an Extension to Predictive Regressions",
  <https://doi.org/10.2139/ssrn.7725619>; the DESCRIPTION and the help pages give these DOIs. They resolve to SSRN,
  which answers automated requests with status 403, so the check may list them as possibly invalid; they open in a
  browser.
* `src/Faddeeva.cc` and `src/Faddeeva.h` are the Faddeeva package by Steven G. Johnson (MIT licence, copyright
  Massachusetts Institute of Technology); Authors@R lists him as a contributor and MIT as a copyright holder, and
  `inst/COPYRIGHTS` reproduces the licence.
* `src/tables.c` (6 MB of source) holds precomputed coefficients that the engine needs; the tarball of 0.6.0 is
  3.8 MB and the installed package 3.7 MB.
