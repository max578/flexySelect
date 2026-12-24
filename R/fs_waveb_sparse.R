# fs_waveb_sparse.R -- sorted-L1 and L0 penalties: SLOPE, L0-regularised
# regression (L0Learn) and best subset by splicing (abess). Each fits a
# fixed-effects model of the response on the columns of x, chooses its
# tuning point by cross-validation or an information criterion, and selects
# the columns with a non-zero coefficient there.
#
# Bogdan, M., van den Berg, E., Sabatti, C., Su, W. and Candes, E. J. (2015),
#   The Annals of Applied Statistics 9(3), 1103-1140,
#   doi:10.1214/15-AOAS842 (citation("SLOPE")).
# Larsson, J., Bogdan, M., Grzesiak, K., Massias, M. and Wallin, J. (2025),
#   Efficient solvers for SLOPE in R, Python, Julia, and C++,
#   doi:10.48550/arXiv.2511.02430 (citation("SLOPE")).
# Hazimeh, H. and Mazumder, R. (2020), Fast best subset selection:
#   coordinate descent and local combinatorial optimization algorithms,
#   Operations Research (the package help and DESCRIPTION name it, with
#   doi:10.1287/opre.2019.1919; citation("L0Learn") prints only the manual,
#   Hazimeh, Mazumder and Nonet (2023), doi:10.32614/CRAN.package.L0Learn).
# Zhu, J., Wen, C., Zhu, J., Zhang, H. and Wang, X. (2020), A polynomial
#   algorithm for best-subset selection problem, Proceedings of the National
#   Academy of Sciences 117(52), 33117-33123, doi:10.1073/pnas.2014241117
#   (citation("abess")).
#
# Backends read: SLOPE 2.1.1, L0Learn 2.1.0, abess 0.4.11.


#' The SLOPE method
#'
#' `controls` stays `NA`: SLOPE's help describes the Benjamini-Hochberg-type
#' lambda sequence but does not state that the estimator controls the false
#' discovery rate for any design. Bogdan et al. (2015) prove control for
#' orthogonal designs only, so a claim here would go beyond what the backend
#' documents.
#' @noRd
#' @keywords internal
.fs_method_slope <- function() {
  fs_method(
    id = "slope",
    name = "Sorted L1 penalised estimation (SLOPE)",
    # a constant such as 0.1 has a standard deviation of rounding error, by
    # which the backend would scale it
    run = .fs_on_varying(.fs_run_slope),
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "SLOPE",
    # `q` is the default of SLOPE::cvSLOPE() (0.2), which shapes the
    # Benjamini-Hochberg-type lambda sequence.
    tuning = list(q = 0.2, nfolds = 10L, rule = "1se")
  )
}


#' Run SLOPE with the penalty scale chosen by cross-validation
#'
#' SLOPE::cvSLOPE() cross-validates over the path of scales (alpha) for the
#' given `q`. Rule "min" takes the alpha of the least error, and rule "1se"
#' the largest alpha whose mean error in `cv$summary` is within one standard
#' error (its `se` column) of the least. SLOPE::SLOPE() is then fitted at
#' that alpha. Its default (`gamma = 1`) is the penalised estimator whose
#' fold errors cvSLOPE() reports; the refit cvSLOPE() makes itself is the
#' relaxed one, which was not scored, so it is not used.
#'
#' A Gaussian response is scored by the mean squared error. The backend
#' computes that measure between the response and the linear predictor, which
#' is no prediction error for the other families, so they are scored by the
#' deviance.
#'
#' For a Poisson response the solver can stall just short of its tolerance
#' and then runs to its limit of a million passes. The limit is therefore
#' 1000 passes and the tolerance on the duality gap 1e-3 (default 1e-4). A
#' stalled step also ends the path early, so the path on all rows is checked
#' and `converged` is FALSE when a step of it, or the final fit, reached the
#' limit.
#'
#' The fit standardises the columns internally (centred, scaled to unit
#' standard deviation) and coef() returns the coefficients on the original
#' scale of x, intercept in the first row. Scores are the absolute
#' coefficients at the chosen scale.
#' @noRd
#' @keywords internal
.fs_run_slope <- function(problem, tuning) {
  q <- tuning$q
  if (!is.numeric(q) || length(q) != 1L || is.na(q) || !(q > 1e-6 && q < 1)) {
    stop(call. = FALSE, "`q` must be a single number in (1e-6, 1).")
  }
  nfolds <- .fs_sparse_nfolds(tuning$nfolds, "nfolds", length(problem$y))
  rule <- .fs_sparse_rule(tuning$rule)
  poisson <- problem$family == "poisson"
  solver <- if (poisson) list(max_passes = 1000, tol = 1e-3) else list()
  fit_args <- c(list(x = problem$x, y = problem$y, q = q,
    family = problem$family), solver)

  # The scale, by cross-validation ---------------------------------------------
  cv <- do.call(SLOPE::cvSLOPE, c(fit_args, list(n_folds = nfolds,
    measure = if (problem$family == "gaussian") "mse" else "deviance",
    refit = FALSE)))
  sm <- cv$summary
  k <- which.min(sm$mean)
  alpha <- sm$alpha[k]
  if (rule == "1se") {
    alpha <- max(sm$alpha[sm$mean <= sm$mean[k] + sm$se[k]])
  }

  # The penalised fit at that scale --------------------------------------------
  model <- do.call(SLOPE::SLOPE, c(fit_args, list(alpha = alpha)))
  beta <- as.numeric(as.matrix(stats::coef(model))[-1L, 1L])
  out <- list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta)
  if (poisson) {
    path <- do.call(SLOPE::SLOPE, fit_args)
    out$converged <- all(c(path$passes, model$passes) < solver$max_passes)
  }
  out
}


#' The L0Learn method
#' @noRd
#' @keywords internal
.fs_method_l0_learn <- function() {
  fs_method(
    id = "l0_learn",
    name = "L0-regularised regression (L0Learn)",
    run = .fs_on_varying(.fs_on_unit_scale(.fs_run_l0_learn)),
    # loss "SquaredError" is the Gaussian model and "Logistic" the binomial
    # one. The third loss, "SquaredHinge", is a smooth SVM and not a GLM
    # family, and there is no Poisson loss.
    families = c("gaussian", "binomial"),
    route = "whitened",
    output = "ranking",
    backend = "L0Learn",
    tuning = list(penalty = "L0L2", nFolds = 10L, rule = "1se")
  )
}


#' Run L0Learn with lambda and gamma chosen by cross-validation
#'
#' L0Learn.cvfit() returns `cvMeans`, a list with one column matrix of
#' cross-validation errors per gamma (the ith element belongs to
#' `fit$gamma[i]`, rows follow `fit$lambda[[i]]`), and `cvSDs`, the standard
#' deviation of the fold errors in the same layout (arma::stddev in L0Learn
#' 2.1.0, src/Interface.cpp). Under rule "min" the pair with the least error
#' is taken, the first in path order on a tie, which is the sparser lambda.
#' Under rule "1se" the threshold is that least error plus its standard
#' error, `cvSDs / sqrt(nFolds)`; among the pairs within it, the one with the
#' smallest support (`fit$suppSize`) is taken, a tie going to the lower
#' error and then to path order. The grid has two dimensions, so the
#' sparsest model is read from the support size, not from the lambda.
#' Coefficients are read from `fit$beta[[i]][, j]`, the same
#' solution coef() returns for that lambda and gamma. L0Learn does not
#' rescale the columns or the response, so the runner is given both
#' standardised (`.fs_on_unit_scale()`). The penalty "L0" has
#' the single gamma 0. The fold assignment uses the backend's own seed
#' argument, which defaults to 1, so a seed is drawn from R's stream to keep
#' a run reproducible under the caller's seed. The backend passes it to
#' set.seed(), so the caller's stream is put back after the call. Scores are
#' the absolute coefficients.
#' @noRd
#' @keywords internal
.fs_run_l0_learn <- function(problem, tuning) {
  penalty <- tuning$penalty
  if (!is.character(penalty) || length(penalty) != 1L ||
      !penalty %in% c("L0", "L0L1", "L0L2")) {
    stop(call. = FALSE, "`penalty` must be one of \"L0\", \"L0L1\", \"L0L2\".")
  }
  nfolds <- .fs_sparse_nfolds(tuning$nFolds, "nFolds", length(problem$y))
  rule <- .fs_sparse_rule(tuning$rule)
  loss <- switch(problem$family, gaussian = "SquaredError",
    binomial = "Logistic")
  seed <- sample.int(.Machine$integer.max, 1L)
  cv <- .fb_sel_with_seed(seed, L0Learn::L0Learn.cvfit(problem$x, problem$y,
    loss = loss, penalty = penalty, nFolds = nfolds, seed = seed))
  err <- lapply(cv$cvMeans, as.vector)
  owner <- rep(seq_along(err), lengths(err))
  pos <- sequence(lengths(err))
  err <- unlist(err)
  k <- which.min(err)
  if (rule == "1se") {
    se <- unlist(lapply(cv$cvSDs, as.vector)) / sqrt(nfolds)
    size <- unlist(cv$fit$suppSize)
    ok <- which(err <= err[k] + se[k])
    k <- ok[order(size[ok], err[ok])][1L]
  }
  beta <- as.numeric(cv$fit$beta[[owner[k]]][, pos[k]])
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta)
}


#' The abess method
#' @noRd
#' @keywords internal
.fs_method_best_subset <- function() {
  fs_method(
    id = "best_subset",
    name = "Best subset by splicing (abess)",
    # abess stops on a constant column
    run = .fs_on_varying(.fs_run_best_subset),
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "abess",
    tuning = list(tune.type = "gic")
  )
}


#' Run best subset by splicing, the support size chosen by `tune.type`
#'
#' abess::abess() fits the best subset at every support size and keeps the
#' size with the best tuning value; abess::extract() with no support size
#' returns that model. The family strings the help lists include
#' "gaussian", "binomial" and "poisson", which are the problem's families.
#' The coefficients are on the original scale of x (the backend normalises
#' internally and maps back). The fold seed matters only for
#' `tune.type = "cv"`; it is drawn from R's stream, as the backend default
#' of 1 would otherwise ignore the caller's seed. The backend passes it to
#' set.seed(), so the caller's stream is put back after the call. Scores are
#' the absolute coefficients at the chosen size.
#' @noRd
#' @keywords internal
.fs_run_best_subset <- function(problem, tuning) {
  tune_type <- tuning$tune.type
  if (!is.character(tune_type) || length(tune_type) != 1L ||
      !tune_type %in% c("gic", "ebic", "bic", "aic", "cv")) {
    stop(call. = FALSE,
      "`tune.type` must be one of \"gic\", \"ebic\", \"bic\", \"aic\", \"cv\".")
  }
  seed <- sample.int(.Machine$integer.max, 1L)
  fit <- .fb_sel_with_seed(seed, abess::abess(problem$x, problem$y,
    family = problem$family, tune.type = tune_type, seed = seed))
  beta <- as.numeric(abess::extract(fit)$beta)
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta)
}


#' Check the cross-validation rule: "min" or "1se"
#' @noRd
#' @keywords internal
.fs_sparse_rule <- function(rule) {
  if (!is.character(rule) || length(rule) != 1L || !rule %in% c("min", "1se")) {
    stop(call. = FALSE, "`rule` must be \"min\" or \"1se\".")
  }
  rule
}


#' Check a number-of-folds tuning value: a whole number from 2 to n - 1
#' @noRd
#' @keywords internal
.fs_sparse_nfolds <- function(value, arg, n) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      value != round(value) || value < 2 || value >= n) {
    stop(call. = FALSE, "`", arg,
      "` must be a single whole number from 2 to n - 1.")
  }
  as.integer(value)
}
