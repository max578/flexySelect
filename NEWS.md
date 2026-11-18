# flexySelect (development version)

* `fs_design()` simulates a selection problem whose truth is known: six
  predictor laws, marker columns, five support placements, the coefficient
  patterns of Hastie, Tibshirani and Tibshirani (2020), interacting pairs
  under strong, weak or no heredity, group intercepts, random slopes and a
  relationship background, in the Gaussian, binomial, Poisson and negative
  binomial families. Signal is set as shares of variance on the
  linear-predictor scale. `fs_problem()` holds the data any selector reads.

* `fs_score()` scores selections against that truth under four definitions
  of a true positive and summarises replicates with Monte Carlo standard
  errors. `fs_stability()` measures agreement across resamples.

# flexySelect 0.1.0

* First version. `fb_select()`, `fb_select_path()`, `fb_select_refit()`,
  `fb_select_fold_data()`, `fb_penalty()`, `fb_resamples()` and
  `fb_decision()` come from flexyBayes 0.15.0, where they were part of the
  package, and read a fit through the extension API of flexyBayes. The
  package refuses to load against a flexyBayes whose `fb_extension_api()` is
  not 1.

* Options are renamed `flexySelect.selection_dense_gb`,
  `flexySelect.grouped_solver` and `flexySelect.workers`. The flexyBayes
  0.15.0 names `flexyBayes.selection_dense_gb`,
  `flexyBayes.selection_grouped_solver` and `flexyBayes.selection_workers`
  are still read when the new name is unset.
