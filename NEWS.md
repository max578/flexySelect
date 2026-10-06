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
