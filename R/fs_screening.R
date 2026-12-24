# fs_screening.R -- marginal screening: a test of the response on each
# candidate column alone, one p-value per column, and selection by the
# Benjamini-Hochberg step-up rule (or Benjamini-Yekutieli under dependence).
# Also the rules the wrapped methods share for a column that does not vary
# and for a problem with too few columns.
#
# Benjamini, Y. and Hochberg, Y. (1995), JRSS B 57(1), 289-300.
# Benjamini, Y. and Yekutieli, D. (2001), Ann. Statist. 29(4), 1165-1188.

#' The marginal screening method with false-discovery control
#' @noRd
#' @keywords internal
.fs_method_marginal_bh <- function() {
  fs_method(
    id = "marginal_bh",
    name = "Marginal screening with false-discovery control",
    run = .fs_run_marginal_bh,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    tuning = list(q = 0.1, adjust = "BH"),
    controls = "FDR"
  )
}


#' Run marginal screening: per-column p-values, then step-up selection
#'
#' A constant column cannot be tested. It has p-value 1 (score 0), is not
#' counted among the tests of the step-up rule and is never selected.
#' @noRd
#' @keywords internal
.fs_run_marginal_bh <- function(problem, tuning) {
  q <- tuning$q
  if (!is.numeric(q) || length(q) != 1L || !(q > 0 && q <= 1)) {
    stop(call. = FALSE, "`q` must be a single number in (0, 1].")
  }
  adjust <- tuning$adjust
  if (!identical(adjust, "BH") && !identical(adjust, "BY")) {
    stop(call. = FALSE, "`adjust` must be \"BH\" or \"BY\".")
  }
  p <- ncol(problem$x)
  tested <- which(!.fs_constant_columns(problem$x))
  pval <- rep(1, p)
  pval[tested] <- .fs_marginal_pvalues(problem$y,
    problem$x[, tested, drop = FALSE])
  adj <- stats::p.adjust(pval[tested], method = adjust)
  list(selected = tested[adj <= q], scores = -log10(pval),
    score_type = "ranking")
}


#' P-value of the association of y with each column alone
#'
#' The t-test of the correlation, for every family. For a Gaussian response
#' it is the t-test of the least-squares slope. For a binomial or Poisson
#' response it is the score test of the slope in the canonical-link model,
#' with the dispersion estimated from the response: a regression on one
#' column leaves the other predictors in the error, so counts are
#' overdispersed about it and a test at dispersion 1 rejects too often. The
#' score test needs no fit under the alternative, so a column that separates
#' the two classes keeps its small p-value. A response with a single value
#' gives p-value 1 for every column.
#' @noRd
#' @keywords internal
.fs_marginal_pvalues <- function(y, x) {
  n <- length(y)
  if (all(y == y[[1L]])) {
    return(rep(1, ncol(x)))
  }
  r <- as.vector(stats::cor(x, y))
  t_stat <- r * sqrt((n - 2) / (1 - r^2))
  2 * stats::pt(-abs(t_stat), df = n - 2)
}


#' Whether each column holds a single value
#' @noRd
#' @keywords internal
.fs_constant_columns <- function(x) {
  vapply(seq_len(ncol(x)), function(j) all(x[, j] == x[1L, j]), logical(1L))
}


#' A run function that leaves the constant columns out of the backend call
#'
#' For a backend that stops on a constant column. The method runs on the
#' columns that vary, and its output is returned for all columns: a constant
#' column is not selected, and its score and estimate are 0. A problem with
#' no constant column is passed on unchanged.
#' @noRd
#' @keywords internal
.fs_on_varying <- function(run) {
  force(run)
  function(problem, tuning) {
    keep <- which(!.fs_constant_columns(problem$x))
    p <- ncol(problem$x)
    if (length(keep) == p) {
      return(run(problem, tuning))
    }
    if (!length(keep)) {
      return(list(selected = integer(0L), scores = numeric(p),
        score_type = "ranking"))
    }
    problem$x <- problem$x[, keep, drop = FALSE]
    problem$meta <- problem$meta[keep, , drop = FALSE]
    out <- run(problem, tuning)
    out$selected <- keep[out$selected]
    for (f in intersect(c("scores", "estimates"), names(out))) {
      full <- numeric(p)
      full[keep] <- out[[f]]
      out[[f]] <- full
    }
    out
  }
}


#' A runner on standardised columns and a standardised Gaussian response
#'
#' For a backend whose penalty, screening threshold or grid is stated in the
#' units of the data. The estimates, and the scores where they are the
#' absolute estimates, are mapped back to the data's own units.
#' @noRd
#' @keywords internal
.fs_on_unit_scale <- function(run) {
  force(run)
  function(problem, tuning) {
    std <- .fs_d_standardise(problem$x)
    y_scale <- .fs_d_y_scale(problem)
    problem$x[] <- std$x
    problem$y <- .fs_d_standardise_y(problem)
    out <- run(problem, tuning)
    out$estimates <- out$estimates * y_scale / std$scale
    out$scores <- abs(out$estimates)
    out
  }
}


#' Refuse a problem with fewer columns than a backend can take
#' @noRd
#' @keywords internal
.fs_need_columns <- function(p, id, least = 2L) {
  if (p < least) {
    stop(.fb_refusal_condition(
      "selection_method_columns_too_few",
      paste0("fs_select(): method `", id, "` needs at least ", least,
        " columns, and it was given ", p, ".")
    ))
  }
  invisible(NULL)
}
