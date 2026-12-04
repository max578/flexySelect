## Submission

This is a new submission. flexySelect imports 'flexyBayes' (>= 0.21.2), which
is not yet on CRAN. flexySelect will be submitted only after 'flexyBayes' has
been accepted.

Three suggested packages are not on CRAN and install from the
repositories named in Additional_repositories: 'INLA'
(https://inla.r-inla-download.org/R/stable), 'cmdstanr'
(https://stan-dev.r-universe.dev) and 'orchestraManifest'
(https://max578.r-universe.dev). None is required. The
'orchestraManifest' example is guarded by requireNamespace() and its
tests skip when it is not installed.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.
