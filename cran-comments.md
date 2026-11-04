## paneltests 1.0.9

CRAN version: 1.0.8.

### Changes

* xtkao(): argument `convention`, "kao" (default) or "stata". With "kao": fixed-effects regression on all T0 periods; long-run covariance matrices from the first differences, not demeaned (Kao 1999, eqs. 10-12); DF and ADF residual variances divided by N (T0 - 1); T0 in the modified DF statistics. "stata" is the computation of 1.0.8.
* xtkao(): returned `T` is the number of periods of the DF regression; the list includes `T0` and `convention`.
* xtkao(), xtpedroni(): errors for duplicated or unequally spaced periods, a response without within-panel variation, constant or collinear regressors, kernel_lags outside 0 to (number of differenced observations - 1), infeasible lags and an exact ADF fit.
* Man pages, tests, inst/validation/kao_table4.R, inst/validation/kao_tables_5_6.R and inst/validation/ledger_xtkao.md updated.

### Test environments

* Local: R 4.3.3 on Linux (x86_64).

### R CMD check results

R CMD check --as-cran on R 4.3.3 (Linux, LANG=C.UTF-8, _R_CHECK_SYSTEM_CLOCK_=0): 0 errors, 0 warnings, 1 NOTE. The NOTE reports the ORCID iD 0009-0002-2677-9246 as possibly invalid; the build environment could not reach orcid.org, and the iD is the one in the published 1.0.8. The Stata-agreement tests run only when the environment variable PANELTESTS_CH6_DATA points to the (unpublished) reference panel; they were run and pass.
