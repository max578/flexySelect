# fs_waveg_trees.R -- tree-ensemble selection: permutation importance from a
# random forest with p-values (ranger), and the Boruta all-relevant
# algorithm (Boruta).
#
# Wright, M. N. and Ziegler, A. (2017), Journal of Statistical Software
#   77(1), 1-17, doi:10.18637/jss.v077.i01 (ranger; from citation("ranger")).
# Altmann, A., Tolosi, L., Sander, O. and Lengauer, T. (2010), Bioinformatics
#   26, 1340-1347 (the permutation p-values; from the references of
#   ?ranger::importance_pvalues, which prints no DOI for it).
# Kursa, M. B. and Rudnicki, W. R. (2010), Journal of Statistical Software
#   36(11), 1-13, doi:10.18637/jss.v036.i11 (Boruta; from the reference in
#   ?Boruta::Boruta, which citation("Boruta") repeats without the DOI).
#
# Signatures read from ranger 0.18.0: ranger(formula = NULL, data = NULL,
# num.trees = 500, importance = "none", ..., seed = NULL, verbose = TRUE,
# num.threads = NULL)
# and importance_pvalues(x, method = c("janitza", "altmann"),
# num.permutations = 100, formula = NULL, data = NULL, ...); and from Boruta
# 10.0.0: Boruta.default(x, y, pValue = 0.01, mcAdj = TRUE, maxRuns = 100,
# doTrace = 0, holdHistory = TRUE, getImp = getImpFruZ, ...), whose default
# importance source getImpFruZ(x, y, ntree = 500, num.threads = 0, ...) runs
# the forest of the fru package (a Boruta import), not ranger.
#
# Families. ranger and Boruta fit a regression forest for a numeric response
# and a classification forest for a factor, so "gaussian" and "binomial" are
# declared; neither help describes a count response, so "poisson" is not.
#
# Randomness. Both backends draw from R's stream when no seed is passed
# (ranger: "Default is NULL, which generates the seed from R"; Boruta shuffles
# with sample() and fru draws from R), so a run under fs_select(seed =) is
# reproducible. The fru forest is reproducible only on one thread, so Boruta
# runs with num.threads = 1L. ranger gives the same forest on any number of
# threads, and it runs on one as well, so that a method never takes more
# cores than the caller's process.

#' Random-forest permutation importance, selected by its p-values
#'
#' The p-values are the permutation test of Altmann et al. (2010): the
#' response is permuted `num.permutations` times, a forest is regrown each
#' time, and the p-value of a column is (1 + the number of permuted
#' importances at least as large as the observed one) / (1 + permutations).
#' ?importance_pvalues offers two methods. The fast method of Janitza et al.
#' (2016) is not used: its code warns that permutation importance gives
#' inaccurate p-values (it wants hold-out or corrected impurity importance),
#' warns that it is tested for classification only, warns below 100 negative
#' importances (a design with fewer than 100 columns cannot supply them) and
#' stops when there are none. The Altmann method "can be used with all kinds
#' of data". Its p-values are not adjusted for the number of columns. A
#' column is selected when its p-value is below `alpha`, so
#' `1 / (num.permutations + 1)` must be below `alpha`.
#' @noRd
#' @keywords internal
.fs_method_rf_importance <- function() {
  fs_method(
    id = "rf_importance",
    name = "Random-forest permutation importance",
    run = .fs_run_rf_importance,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "ranger",
    # num.trees = 500 is the ranger default; the help advises 50 to 100
    # permutations; alpha = 0.05 by convention
    tuning = list(num.trees = 500L, num.permutations = 100L, alpha = 0.05)
  )
}


#' Boruta all-relevant selection
#'
#' Columns the algorithm confirms are selected. Tentative columns, those it
#' could not decide within `maxRuns` importance runs, are not selected.
#' @noRd
#' @keywords internal
.fs_method_boruta <- function() {
  fs_method(
    id = "boruta",
    name = "Boruta",
    run = .fs_run_boruta,
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "Boruta",
    # pValue = 0.01, maxRuns = 100 and 500 trees are the Boruta defaults
    tuning = list(pValue = 0.01, maxRuns = 100L, num.trees = 500L)
  )
}


#' Check a count of trees or runs
#' @noRd
#' @keywords internal
.fs_trees_check_count <- function(value, name, minimum) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value != round(value) || value < minimum) {
    stop(call. = FALSE, "`", name, "` must be a single whole number of at least ",
      minimum, ".")
  }
  as.integer(value)
}


#' The response in the form the forests need: numeric for a regression
#' forest, a two-level factor for a classification forest
#' @noRd
#' @keywords internal
.fs_trees_response <- function(problem) {
  if (problem$family == "binomial") {
    return(factor(problem$y, levels = sort(unique(problem$y))))
  }
  problem$y
}


#' @noRd
#' @keywords internal
.fs_run_rf_importance <- function(problem, tuning) {
  num_trees <- .fs_trees_check_count(tuning$num.trees, "num.trees", 1)
  num_perm <- .fs_trees_check_count(tuning$num.permutations,
    "num.permutations", 1)
  alpha <- tuning$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop(call. = FALSE, "`alpha` must be a single number between 0 and 1.")
  }
  if (1 / (num_perm + 1) >= alpha) {
    stop(call. = FALSE, "`num.permutations` is too small for `alpha`: the ",
      "smallest p-value, 1 / (num.permutations + 1), must be below `alpha`.")
  }

  # The altmann method refits from a formula and data, so the forest is
  # grown the same way. The response column is named so as not to meet a
  # column of x, and the columns take positional names because ranger's
  # formula interface refuses names such as `age:sex`.
  x <- problem$x
  .fs_need_columns(ncol(x), "rf_importance")
  colnames(x) <- paste0(".x", seq_len(ncol(x)))
  dat <- data.frame(.fs_y = .fs_trees_response(problem), as.data.frame(x))
  rf <- ranger::ranger(.fs_y ~ ., data = dat, num.trees = num_trees,
    importance = "permutation", verbose = FALSE, num.threads = 1L)
  pv <- ranger::importance_pvalues(rf, method = "altmann",
    num.permutations = num_perm, formula = .fs_y ~ ., data = dat,
    verbose = FALSE, num.threads = 1L)

  list(selected = which(pv[, "pvalue"] < alpha),
    scores = as.vector(pv[, "importance"]), score_type = "ranking")
}


#' @noRd
#' @keywords internal
.fs_run_boruta <- function(problem, tuning) {
  p_value <- tuning$pValue
  if (!is.numeric(p_value) || length(p_value) != 1L || is.na(p_value) ||
      p_value <= 0 || p_value >= 1) {
    stop(call. = FALSE, "`pValue` must be a single number between 0 and 1.")
  }
  max_runs <- .fs_trees_check_count(tuning$maxRuns, "maxRuns", 11)
  num_trees <- .fs_trees_check_count(tuning$num.trees, "num.trees", 1)

  x <- as.data.frame(problem$x)
  fit <- Boruta::Boruta(x, .fs_trees_response(problem), pValue = p_value,
    maxRuns = max_runs, ntree = num_trees, num.threads = 1L)

  # Score: the median importance over the runs (attStats), finite for every
  # column, including those rejected early.
  stats <- Boruta::attStats(fit)
  list(selected = which(fit$finalDecision == "Confirmed"),
    scores = as.vector(stats$medianImp), score_type = "ranking")
}
