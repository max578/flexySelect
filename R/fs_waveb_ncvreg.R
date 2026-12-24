# fs_waveb_ncvreg.R -- non-convex penalised regression, tuned by
# cross-validation: the minimax concave penalty (MCP) and the smoothly
# clipped absolute deviation penalty (SCAD), both fitted by ncvreg.
#
# Breheny, P. and Huang, J. (2011), Annals of Applied Statistics 5(1),
#   232-253, doi:10.1214/10-AOAS388 (the ncvreg algorithm, from
#   citation("ncvreg")).
# Zhang, C.-H. (2010), Annals of Statistics 38(2), 894-942,
#   doi:10.1214/09-AOS729 (MCP).
# Fan, J. and Li, R. (2001), Journal of the American Statistical
#   Association 96(456), 1348-1360, doi:10.1198/016214501753382273 (SCAD).
#
# Signatures read from ncvreg 3.16.0: cv.ncvreg(X, y, ..., cluster,
# nfolds = 10, fold, returnY = FALSE, trace = FALSE) with `...` passed to
# ncvreg(X, y, family, penalty, gamma = switch(penalty, SCAD = 3.7, 3),
# ...). cv.ncvreg() has no `seed` argument, so the fold assignment is drawn
# here with sample(), from the stream fs_select() seeds, and passed as
# `fold`.

#' The MCP method, tuned by cross-validation
#' @noRd
#' @keywords internal
.fs_method_mcp <- function() {
  fs_method(
    id = "mcp",
    name = "Minimax concave penalty",
    run = .fs_run_mcp,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "ncvreg",
    # gamma = 3 is the ncvreg default for MCP (formals(ncvreg::ncvreg)$gamma)
    tuning = list(nfolds = 10L, rule = "1se", gamma = 3),
    protects = TRUE
  )
}


#' The SCAD method, tuned by cross-validation
#' @noRd
#' @keywords internal
.fs_method_scad <- function() {
  fs_method(
    id = "scad",
    name = "Smoothly clipped absolute deviation",
    run = .fs_run_scad,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "ncvreg",
    # gamma = 3.7 is the ncvreg default for SCAD (Fan and Li, 2001)
    tuning = list(nfolds = 10L, rule = "1se", gamma = 3.7),
    protects = TRUE
  )
}


#' @noRd
#' @keywords internal
.fs_run_mcp <- function(problem, tuning) {
  .fs_run_ncvreg(problem, tuning, "MCP")
}


#' @noRd
#' @keywords internal
.fs_run_scad <- function(problem, tuning) {
  .fs_run_ncvreg(problem, tuning, "SCAD")
}


#' Fit a cross-validated ncvreg path and read off the chosen lambda
#'
#' Selected columns have a non-zero coefficient at the chosen lambda. Scores
#' are the absolute coefficients there. ncvreg reports coefficients on the
#' original scale of x, so estimates need no back-transformation. Protected
#' columns are fitted with penalty factor 0.
#' @noRd
#' @keywords internal
.fs_run_ncvreg <- function(problem, tuning, penalty) {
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
  # MCP needs gamma > 1 and SCAD gamma > 2 for the penalty to be defined
  gamma_floor <- if (penalty == "SCAD") 2 else 1
  gamma <- tuning$gamma
  if (!is.numeric(gamma) || length(gamma) != 1L || is.na(gamma) ||
      !is.finite(gamma) || gamma <= gamma_floor) {
    stop(call. = FALSE, "`gamma` must be a single number greater than ",
      gamma_floor, " for the ", penalty, " penalty.")
  }
  nfolds <- as.integer(nfolds)

  # Folds from R's stream. A binomial response is stratified on the 0/1
  # outcome, as cv.ncvreg() does by default.
  fold <- integer(n)
  groups <- if (problem$family == "binomial") {
    split(seq_len(n), problem$y)
  } else {
    list(seq_len(n))
  }
  for (idx in groups) {
    fold[idx] <- sample(rep_len(seq_len(nfolds), length(idx)))
  }

  des <- .fs_protect_design(problem)
  cv <- ncvreg::cv.ncvreg(des$x, problem$y, family = problem$family,
    penalty = penalty, gamma = gamma, nfolds = nfolds, fold = fold,
    penalty.factor = des$penalty)

  chosen <- cv$min
  if (rule == "1se") {
    # One-standard-error rule: the largest lambda (lambda decreases along
    # the path, so the first index) whose cross-validation error is within
    # one standard error of the minimum.
    within <- cv$cve <= cv$cve[cv$min] + cv$cvse[cv$min]
    chosen <- min(which(within))
  }
  # cv.ncvreg() leaves out path points with a non-finite error, so the point
  # is found on the full path by its lambda
  chosen <- match(cv$lambda[chosen], cv$fit$lambda)

  beta <- cv$fit$beta[-1L, chosen]  # row 1 is the intercept
  beta <- as.vector(beta)[seq_len(des$p)]
  # The first lambda is the smallest at which every penalised coefficient
  # is zero. With a protected column the remaining signal can be as small
  # as ncvreg's convergence tolerance, which then leaves coefficients of
  # order 1e-5 there; they are zero by the definition of that point.
  if (chosen == 1L) {
    beta[] <- 0
  }
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta)
}
