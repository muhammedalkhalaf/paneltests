## paneltests 1.0.8

CRAN version: 1.0.7.

### Changes

* xtpedroni(): p-values in the tails of Pedroni (1999, p. 668), right tail for the panel variance ratio and left tail for the other six statistics (were 1 - Phi(|z|)).
* xtkao(): left-tail p-values for all five statistics (were 1 - Phi(|stat|)).
* xtpedroni(): standardization moments for one regressor with trend from Pedroni (2004, Corollary 1, case 3); internal case 1 corrected too.
* xtpedroni(): Pedroni (1999, Table 2) cell m = 3, heterogeneous intercepts, panel t mean set to -2.576.
* xtkao(): ADF t uses s_v^2 = RSS/(NT) as in Kao (1999, p. 9-10); the documented gap to Stata's ADF t is restated with the measured values.
* xtpretest(): Swamy statistic centred on the weighted estimator of Swamy (1970, eq. 6.2).
* xtpretest(): missing values, N = 1, short panels and rank-deficient individual regressions are refused with informative errors; exactly collinear regressors are dropped with a warning and K is the rank.
* xtpretest(), xtpedroni(), xtkao(): formula terms evaluated with model.frame()/model.matrix().
* xtpedroni(), xtkao(): warnings for N < 2, fewer than 10 periods, and (Kao) more than seven regressors.
* Documentation: ROBUST module size note, Hsiao label mapping, CD residual definition, Stata conventions stated as package choices.
* New tests pinned to hand computations and to the printed values of the papers; derivation ledgers added under inst/validation.

### Test environments

* Local: R 4.3.3 on Linux (x86_64), R CMD check --as-cran --no-manual. R-devel was not available in the build environment, so the package was checked on R 4.3.3 only.

### R CMD check results

R CMD check --as-cran --no-manual on R 4.3.3 (Linux, LANG=C.UTF-8, _R_CHECK_SYSTEM_CLOCK_=0): Status OK, 0 errors, 0 warnings, 0 notes. The Stata-agreement tests run only when the environment variable PANELTESTS_CH6_DATA points to the (unpublished) reference panel; they were run and pass.
