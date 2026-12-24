## paneltests 1.1.0

This release corrects xtqsh(). Its covariance matrices contained the number of periods once too often as a factor, so the test almost never rejected. The function now uses the covariance matrix of quantreg::summary.rq(se = "ker"), as the authors of the test do; quantreg therefore moves from Suggests to Imports. All results of xtqsh() change. The release also reports the rows and panels that xtqsh() does not use, and corrects the version printed by xtmispanel(). The other functions are unchanged.

## Test environments

* Linux, R 4.5.3, R CMD check --as-cran

## R CMD check results

0 errors | 0 warnings | 1 note

The note is about the incoming checks, which need Internet access to CRAN; it was not available on the test machine.
