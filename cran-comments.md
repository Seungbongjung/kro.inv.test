## Test Environments
* Local OS: x86_64-redhat-linux-gnu, R 4.6.2
* win-builder: x86_64-w64-mingw32, R 4.6.2
* R-hub v2: x86_64-pc-linux-gnu, R Under development (unstable) (2026-11-30 r91009)
* R-hub v2: x86_64-w64-mingw32, R Under development (unstable) (2026-11-17 r90926 ucrt)

## R CMD check results

0 errors | 0 warnings | 0 note

## Notes

* This is a resubmission of my R package "kro.inv.test" (updating version 0.1.3 to 0.2.0) to add functions for evaluating the power based on permutation.  
* These include large.eig.power.perm, sep.exp.power.perm, and elrt.power.perm, and their data-specific versions. 
* These functions are added to reduce the effect of a specific data-generating distribution.
* The function tw.para is deleted, as it leads to an (statistically) infeasible test.  
