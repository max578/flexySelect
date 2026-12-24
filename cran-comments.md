## Submission

This is a new submission. flexySelect imports 'flexyBayes' (>= 0.21.2), which
is not yet on CRAN. flexySelect will be submitted only after 'flexyBayes' has
been accepted.

## Suggested packages outside CRAN

Four suggested packages are not on CRAN and install from the repositories
named in Additional_repositories. None is required.

* 'INLA', from https://inla.r-inla-download.org/R/stable
* 'cmdstanr', from https://stan-dev.r-universe.dev
* 'masque', from https://max578.r-universe.dev
* 'orchestraManifest', from https://max578.r-universe.dev

Examples and tests that use one of them are skipped when it is not
installed.

'sn' is suggested because 'INLA' stops without it when it draws from a
posterior, which some tests do, and 'INLA' itself only suggests it.

## R CMD check results

One NOTE is expected, from "checking CRAN incoming feasibility". It has two
parts:

* "New submission", because this is the first release on CRAN.
* "Suggests or Enhances not in mainstream repositories", for the four
  packages above.

The results of the check of the submitted tarball, with the platforms and R
versions it was run on, are added here at submission.

## Reverse dependencies

There are none.
