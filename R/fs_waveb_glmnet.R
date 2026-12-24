# fs_waveb_glmnet.R -- two penalised selectors fitted by glmnet: the adaptive
# lasso (lasso with weights from a ridge fit) and the relaxed lasso (the
# lasso path mixed with its unpenalised refit, the mixing parameter chosen
# by cross-validation with the penalty). Both fit a fixed-effects model of
# the response on the columns; the problem's groups are not used here.
# Protected columns of the problem are fitted with penalty factor 0.
#
# Zou, H. (2006), Journal of the American Statistical Association 101(476),
# 1418-1429, doi:10.1198/016214506000000735 (adaptive lasso).
# Friedman, J., Hastie, T. and Tibshirani, R. (2010), Journal of Statistical
# Software 33(1), 1-22, doi:10.18637/jss.v033.i01 (glmnet, as printed by
# citation("glmnet"); the relaxed path is documented in ?cv.glmnet and
# Hastie, T., Tibshirani, R. and Tibshirani, R. (2020), Statistical Science
# 35(4), 579-592, as listed in its references).
#
# Signatures read from glmnet 5.0: cv.glmnet(x, y, weights, offset, lambda,
# type.measure, nfolds, foldid, alignment, grouped, keep, parallel, gamma,
# relax, trace.it, control, ...), with family, alpha and penalty.factor
# passed on to glmnet(); coef.cv.relaxed(object, s = c("lambda.1se",
# "lambda.min"), gamma = c("gamma.1se", "gamma.min")).

#' The adaptive lasso method
#' @noRd
#' @keywords internal
.fs_method_adaptive_lasso <- function() {
  fs_method(
    id = "adaptive_lasso",
    name = "Adaptive lasso",
    run = .fs_run_adaptive_lasso,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "glmnet",
    tuning = list(gamma = 1, nfolds = 10L, rule = "1se"),
    protects = TRUE
  )
}


#' The relaxed lasso method
#' @noRd
#' @keywords internal
.fs_method_relaxed_lasso <- function() {
  fs_method(
    id = "relaxed_lasso",
    name = "Relaxed lasso",
    run = .fs_run_relaxed_lasso,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "glmnet",
    tuning = list(nfolds = 10L, rule = "1se"),
    protects = TRUE
  )
}


#' Check the cross-validation settings shared by both glmnet methods
#' @noRd
#' @keywords internal
.fs_glmnet_check <- function(tuning, n) {
  nfolds <- tuning$nfolds
  if (!is.numeric(nfolds) || length(nfolds) != 1L || is.na(nfolds) ||
      nfolds != round(nfolds) || nfolds < 3 || nfolds > n) {
    stop(call. = FALSE,
      "`nfolds` must be a single whole number from 3 to the number of rows.")
  }
  rule <- tuning$rule
  if (!identical(rule, "1se") && !identical(rule, "min")) {
    stop(call. = FALSE, "`rule` must be \"1se\" or \"min\".")
  }
  invisible(NULL)
}


#' Selected set, scores and estimates from a coefficient vector
#'
#' Scores are the absolute coefficients at the chosen point, so a larger
#' score means a larger fitted effect; the selected columns are those with a
#' non-zero coefficient there. `beta` excludes the intercept.
#' @noRd
#' @keywords internal
.fs_glmnet_result <- function(beta) {
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta)
}


#' Run the adaptive lasso
#'
#' A ridge fit chosen by cross-validation at lambda.min gives weights
#' 1 / |beta_j|^gamma, passed to the lasso as `penalty.factor`. Both
#' cross-validations share one fold assignment drawn once from R's stream.
#' @noRd
#' @keywords internal
.fs_run_adaptive_lasso <- function(problem, tuning) {
  y <- problem$y
  des <- .fs_protect_design(problem)
  # The weights are ridge coefficients, whose sizes follow the units of the
  # columns, so the columns are standardised first.
  std <- .fs_d_standardise(des$x)
  x <- std$x
  p <- des$p
  n <- length(y)
  .fs_need_columns(ncol(x), "adaptive_lasso")
  gamma <- tuning$gamma
  if (!is.numeric(gamma) || length(gamma) != 1L || is.na(gamma) ||
      !is.finite(gamma) || gamma < 0) {
    stop(call. = FALSE, "`gamma` must be a single non-negative number.")
  }
  .fs_glmnet_check(tuning, n)
  nfolds <- as.integer(tuning$nfolds)
  foldid <- sample(rep(seq_len(nfolds), length.out = n))

  ridge <- glmnet::cv.glmnet(x, y, family = problem$family, alpha = 0,
    penalty.factor = des$penalty, foldid = foldid)
  beta_ridge <- as.matrix(stats::coef(ridge, s = "lambda.min"))[-1L, 1L]
  beta_ridge <- beta_ridge[seq_len(p)]
  # A ridge coefficient of exactly zero would give an infinite weight, which
  # glmnet reads as "exclude the column"; a large finite weight keeps the
  # column in the fit but all but guarantees that the lasso drops it.
  weight <- ifelse(beta_ridge == 0, 1e6, 1 / abs(beta_ridge)^gamma)
  weight <- c(weight, des$penalty[-seq_len(p)])

  fit <- glmnet::cv.glmnet(x, y, family = problem$family, alpha = 1,
    penalty.factor = weight, foldid = foldid)
  beta <- as.matrix(stats::coef(fit, s = paste0("lambda.", tuning$rule)))[-1L, 1L]
  beta <- beta / std$scale
  .fs_glmnet_result(beta[seq_len(p)])
}


#' Run the relaxed lasso
#'
#' With `relax = TRUE`, cv.glmnet() chooses the pair (lambda, gamma) by
#' cross-validation; the `rule` picks the minimum-error pair or the
#' one-standard-error pair, as coef() on the "cv.relaxed" object reads
#' `relaxed$lambda.min` with `relaxed$gamma.min` (or the 1se pair). The
#' top-level `lambda.min` of the cv.glmnet object is not that lambda.
#' @noRd
#' @keywords internal
.fs_run_relaxed_lasso <- function(problem, tuning) {
  y <- problem$y
  des <- .fs_protect_design(problem)
  .fs_need_columns(ncol(des$x), "relaxed_lasso")
  .fs_glmnet_check(tuning, length(y))
  fit <- glmnet::cv.glmnet(des$x, y, family = problem$family, relax = TRUE,
    penalty.factor = des$penalty, nfolds = as.integer(tuning$nfolds))
  beta <- as.matrix(stats::coef(fit, s = paste0("lambda.", tuning$rule)))[-1L, 1L]
  .fs_glmnet_result(beta[seq_len(des$p)])
}
