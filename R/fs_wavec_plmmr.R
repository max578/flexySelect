# fs_wavec_plmmr.R -- penalised linear mixed model (lasso), fitted by
# plmmr and tuned by cross-validation: the response and the columns are
# rotated by the eigendecomposition of one similarity matrix K, and a
# lasso path is run on the rotated data.
#
# Peter, T., Reisetter, A., Lu, Y., Rysavy, O. and Breheny, P. (2026),
#   Briefings in Bioinformatics 27(1), doi:10.1093/bib/bbaf672 (from
#   citation("plmmr")).
#
# Signatures read from plmmr 4.3.0: cv_plmm(design, y = NULL, K = NULL,
# eta = NULL, penalty = "lasso", type = NULL, gamma, alpha = 1, lambda_min,
# nlambda = 100, lambda, eps = 1e-04, max_iter = 10000, warn = TRUE,
# init = NULL, cluster, nfolds = 5, fold = NULL, seed, ...). The value holds
# `cve` and `cvse` (cross-validation error and its standard error at each
# lambda), `lambda` (decreasing), `min` (index of the smallest `cve`) and
# `fit`, a plmm fit whose `beta_vals` has the intercept in row 1 and one row
# per column of x, with a zero row for a constant column. Coefficients are
# on the original scale of x. cv_plmm() takes `seed` with no default, so the
# fold assignment is drawn here, from the stream fs_select() seeds, and
# passed as `fold`.
#
# One matrix K carries the random structure, and plmmr fits
# V = eta K + (1 - eta) I with eta estimated once on the full data
# (estimate_eta(), over (0.01, 0.99)) and reused in every fold; an `eta`
# passed in is overwritten with NULL in plmm_prep() before it is read. Three
# properties of plmmr 4.3.0, read from its source, fix the form of K:
# * estimate_eta()'s objective divides the residual sum of squares by
#   sum(eta s + 1 - eta), so it is the maximum-likelihood profile only when
#   K has trace n. On K = Z Z' + I (trace 2n) the estimate sat at 0.99
#   whatever the true variance ratio, from 0.1 to 4.
# * plmm_prep() keeps only eigenvalues above 1e-4, so a singular K (a bare
#   Z Z' or relationship matrix) drops the variation within groups.
# * cv_plmm() takes K by rows and columns per fold, so K must be a matrix.
# K is therefore (R / d + c I) / (1 + c), with R = Z Z' for grouped
# intercepts or the relationship matrix for `relmat`, d its mean diagonal
# and c = 0.01: trace n, smallest eigenvalue about 0.0099. Then V is
# a R / d + (1 - a) I with a = eta / (1 + c), so the variance ratio a / (1 - a)
# ranges over about 0.01 to 49, and inside that range it matched lme4's
# maximum-likelihood ratio of the null model to 1e-4 relative. Two random
# structures cannot share one K with their variance ratio estimated, so a
# problem with both groups and relmat is declined from the runner with a
# typed refusal. With no random structure K = I.

#' The penalised linear mixed model method, tuned by cross-validation
#' @noRd
#' @keywords internal
.fs_method_plmm <- function() {
  fs_method(
    id = "plmm",
    name = "Penalised linear mixed model (plmmr)",
    run = .fs_run_plmm,
    families = "gaussian",
    route = "native",
    output = "ranking",
    backend = "plmmr",
    tuning = list(nfolds = 5L, rule = "1se"),
    carries = c("groups", "relmat")
  )
}


#' Run plmmr's cross-validated lasso and read off the chosen lambda
#'
#' Selected columns have a non-zero fixed-effect coefficient at the chosen
#' lambda. Scores are the absolute coefficients there. `converged` is plmmr's
#' flag for the fit on all rows at that lambda.
#' @noRd
#' @keywords internal
.fs_run_plmm <- function(problem, tuning) {
  n <- length(problem$y)
  nfolds <- tuning$nfolds
  if (!is.numeric(nfolds) || length(nfolds) != 1L || is.na(nfolds) ||
      nfolds != round(nfolds) || nfolds < 2 || nfolds > n) {
    stop(call. = FALSE,
      "`nfolds` must be a single whole number from 2 to the number of rows.")
  }
  rule <- tuning$rule
  if (!identical(rule, "min") && !identical(rule, "1se")) {
    stop(call. = FALSE, "`rule` must be \"min\" or \"1se\".")
  }
  nfolds <- as.integer(nfolds)
  if (!is.null(problem$slopes)) {
    stop(call. = FALSE, "Method `plmm` fits one similarity matrix and does ",
      "not carry random slopes.")
  }
  if (!is.null(problem$groups) && !is.null(problem$relmat)) {
    stop(.fb_refusal_condition(
      "selection_method_structures_combined",
      paste0("fs_select(): method `plmm` fits one of these random effects ",
        "at a time, and the fs_problem has all of them: groups, relmat.")
    ))
  }
  k <- .fs_plmm_similarity(problem)

  fold <- sample(rep_len(seq_len(nfolds), n))
  cv <- plmmr::cv_plmm(problem$x, problem$y, K = k, nfolds = nfolds,
    fold = fold, warn = FALSE)

  chosen <- cv$min
  if (rule == "1se") {
    # One-standard-error rule: the largest lambda (lambda decreases along
    # the path, so the first index) whose cross-validation error is within
    # one standard error of the minimum.
    within <- cv$cve <= cv$cve[cv$min] + cv$cvse[cv$min]
    chosen <- min(which(within))
  }

  beta <- as.vector(cv$fit$beta_vals[-1L, chosen])  # row 1 is the intercept
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta,
    converged = isTRUE(cv$fit$converged[[chosen]]))
}


#' The similarity matrix K of a problem: its random part at mean diagonal 1
#' plus a small ridge, rescaled to trace n
#' @noRd
#' @keywords internal
.fs_plmm_similarity <- function(problem, ridge = 0.01) {
  n <- length(problem$y)
  if (!is.null(problem$groups)) {
    g <- as.integer(factor(problem$groups))
    r <- outer(g, g, "==") * 1
  } else if (!is.null(problem$relmat)) {
    r <- .fs_relmat(problem)
  } else {
    return(diag(n))
  }
  (r / mean(diag(r)) + ridge * diag(n)) / (1 + ridge)
}
