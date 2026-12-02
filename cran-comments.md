## Test Environments
* Local OS: x86_64-redhat-linux-gnu, R 4.6.2
* win-builder: x86_64-w64-mingw32, R 4.6.2
* R-hub v2: x86_64-pc-linux-gnu, R Under development (unstable) (2026-11-30 r91009)
* R-hub v2: x86_64-w64-mingw32, R Under development (unstable) (2026-11-17 r90926 ucrt)

## R CMD check results

0 errors | 0 warnings | 0 note

## Notes

* This is a resubmission of my R package "kro.inv.test" (updating version 0.1.3 to 0.2.0) to allow users to choose a data-generating distribution and simulate test statistics based on permutation.  
* Specifically, we added the arguments "distr" and "non.para" to several test-statistic-simulating functions to specify a data-generating distribution and permute the entries of generated data, respectively.
* Moreover, the class of data-generating distributions available in this package includes Gaussian, Student's t, and Gamma distributions, with some standardization.  
