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

Version 0.4.0 also fails CRAN's additional check under musl (Alpine Linux): `dfl_gen.c:191: error: the call requires
'ifunc', which is not supported by this target`. One function of the C engine is compiled with and without AVX2 by
the attribute `target_clones`, which needs indirect functions. In 0.6.0 the attribute is used with glibc only
(`defined(__GLIBC__)` in the guard); with musl the version without AVX2 is compiled. The C engine with this change
compiles on Alpine Linux (gcc, musl) and passes its own test programs there (GitHub Actions, container `alpine:3`,
14 December 2026); the R package itself was not checked under musl.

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
  --as-cran` on the tarball of 0.6.0 built by `R CMD build` (19 December 2026, and again on 20 December).
* GitHub Actions, R-release on windows-latest, macos-latest and ubuntu-latest, `R CMD check --as-cran --no-manual`:
  Status OK on all three (19 December 2026).
* the same machine, R 4.5.2: the shared library built with clang 23.1.2 and `-fsanitize=address,undefined`; the
  full test suite (the blocks skipped on CRAN included) and all examples ran without a report of the address, the
  undefined-behaviour or the leak sanitizer (13 December 2026).
* the same machine: the package installed with strict compiler warnings (`-Wall -pedantic -Wstrict-prototypes` for
  C, `-Wall -pedantic` for C++) with Apple clang 21 and with clang 23.1.2: seven unused static functions or
  constants, nothing else.
* win-builder (19 December 2026), the tarball submitted: R-devel (2026-12-18 r91115 ucrt) and R-release (R 4.6.2),
  Status: 1 NOTE on each, the note of the incoming check (below). The tests took 162 s on each, the whole check
  323 s and 272 s.

## R CMD check results

0 errors | 0 warnings | 0 notes, apart from two messages of the local installation (below).

The checks of 19 December, local and on win-builder, also had the note of the incoming check, "Days since last
update: 6". The local check of 20 December, on the same tarball, has it no more (incoming feasibility: OK): this
submission comes seven days after 0.4.0 was published; "Submission" above has the reason for the early update.

On R-devel the note of a first build also listed four words of the DESCRIPTION as possibly misspelled: Engle,
Granger, Hylleberg and Yoo, the authors of an article it cites. The package now has a dictionary with these four
names (`.aspell/defaults.R`, `.aspell/dflimit.rds`), and on R-devel the note lists them no more.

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
  check above the tests took 54 s of CPU time in 34 s elapsed.
* Run time: no example takes more than 0.8 s (user time; the longest, `mza_cdf` and `lm_cdf`, 0.73 s and 0.71 s user).
  Nineteen test blocks are skipped on CRAN (the whole suite takes 2.4 times as long); they run locally and on GitHub
  Actions.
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
