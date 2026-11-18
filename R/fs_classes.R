# fs_classes.R -- the objects of the truth engine: a selection problem, the
# truth planted in it, and the simulated dataset that carries both.
#
# Each class has a low-level constructor (.new_fs_*) that only assembles the
# list, a validator (.validate_fs_*) that checks its shape, and, for
# fs_problem(), a user-facing helper. fs_truth and fs_sim objects are built by
# the simulators, never by hand.

#' Define a selection problem
#'
#' @description
#' Collects the response, the candidate predictors and the grouping of a
#' variable-selection problem into one object that every selector and scorer
#' in the package reads.
#'
#' @param y Numeric response, one value per row of `x`. Binomial responses
#'   are coded 0 and 1, and count responses are non-negative integers.
#' @param x Numeric matrix of candidate predictors, one column per
#'   predictor. Column names are used as predictor names, and `x1`, `x2`, ...
#'   are supplied when there are none.
#' @param family Response family: `"gaussian"`, `"binomial"`, `"poisson"`
#'   or `"negbin"`.
#' @param groups Optional factor of length `nrow(x)` naming the unit each row
#'   belongs to, for a grouped random intercept. `NULL` for none.
#' @param block Optional integer vector of length `ncol(x)` assigning each
#'   predictor to a correlated block. `NULL` puts every predictor in its own
#'   block.
#'
#' @returns An object of class `fs_problem`: a list with elements `y`, `x`,
#'   `family`, `groups` and `meta`, a data frame with one row per predictor
#'   (`name`, `block`).
#'
#' @seealso [fs_design()] simulates a problem together with its truth.
#'
#' @examples
#' x <- matrix(stats::rnorm(200L), nrow = 50L)
#' y <- x[, 1L] + stats::rnorm(50L)
#' fs_problem(y, x)
#'
#' @export
fs_problem <- function(
  y,
  x,
  family = c("gaussian", "binomial", "poisson", "negbin"),
  groups = NULL,
  block = NULL
) {
  family <- match.arg(family)
  if (!is.matrix(x) || !is.numeric(x)) {
    stop(call. = FALSE, "`x` must be a numeric matrix.")
  }
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  if (is.null(block)) {
    block <- seq_len(ncol(x))
  }
  if (!is.null(groups)) {
    groups <- as.factor(groups)
  }
  problem <- .new_fs_problem(
    y = y,
    x = x,
    family = family,
    groups = groups,
    meta = data.frame(
      name = colnames(x),
      block = as.integer(block),
      stringsAsFactors = FALSE
    )
  )
  .validate_fs_problem(problem)
}


#' Assemble an fs_problem without checks
#' @noRd
#' @keywords internal
.new_fs_problem <- function(y, x, family, groups, meta) {
  structure(
    list(y = y, x = x, family = family, groups = groups, meta = meta),
    class = "fs_problem"
  )
}


#' Check the shape of an fs_problem and return it
#' @noRd
#' @keywords internal
.validate_fs_problem <- function(problem) {
  y <- problem$y
  x <- problem$x
  if (!is.numeric(y) || length(y) != nrow(x)) {
    stop(call. = FALSE, "`y` must be numeric with one value per row of `x`.")
  }
  if (anyNA(y) || anyNA(x)) {
    stop(call. = FALSE, "`y` and `x` must not contain missing values.")
  }
  if (problem$family == "binomial" && !all(y %in% c(0, 1))) {
    stop(call. = FALSE, "A binomial `y` must be coded 0 and 1.")
  }
  if (
    problem$family %in% c("poisson", "negbin") &&
      (any(y < 0) || any(y != round(y)))
  ) {
    stop(call. = FALSE, "A count `y` must hold non-negative whole numbers.")
  }
  if (!is.null(problem$groups) && length(problem$groups) != nrow(x)) {
    stop(call. = FALSE, "`groups` must have one value per row of `x`.")
  }
  if (nrow(problem$meta) != ncol(x) || anyNA(problem$meta$block)) {
    stop(call. = FALSE, "`block` must have one whole number per column of `x`.")
  }
  problem
}


#' Assemble an fs_truth without checks
#'
#' `support` holds column indices of the true predictors, `beta` the effects
#' on the linear-predictor scale (zero off the support), `variance` the
#' fixed, group and residual components on that scale, and `spec` the
#' arguments that generated it.
#' @noRd
#' @keywords internal
.new_fs_truth <- function(support, beta, intercept, variance, spec) {
  structure(
    list(
      support = support,
      beta = beta,
      intercept = intercept,
      variance = variance,
      spec = spec
    ),
    class = "fs_truth"
  )
}


#' Check the shape of an fs_truth against its problem and return it
#' @noRd
#' @keywords internal
.validate_fs_truth <- function(truth, problem) {
  p <- ncol(problem$x)
  if (length(truth$beta) != p) {
    stop(call. = FALSE, "The truth's `beta` must have one value per predictor.")
  }
  off_support <- setdiff(seq_len(p), truth$support)
  if (any(truth$beta[off_support] != 0)) {
    stop(call. = FALSE, "The truth's `beta` must be zero off its support.")
  }
  truth
}


#' Assemble an fs_sim from a problem and its truth
#' @noRd
#' @keywords internal
.new_fs_sim <- function(problem, truth) {
  .validate_fs_truth(truth, problem)
  structure(list(problem = problem, truth = truth), class = "fs_sim")
}


#' @export
print.fs_problem <- function(x, ...) {
  cat(
    "<fs_problem> ", x$family, " response, ", nrow(x$x), " rows, ",
    ncol(x$x), " candidate predictors in ", length(unique(x$meta$block)),
    " blocks", sep = ""
  )
  if (!is.null(x$groups)) {
    cat(", ", nlevels(x$groups), " groups", sep = "")
  }
  cat("\n")
  invisible(x)
}


#' @export
print.fs_truth <- function(x, ...) {
  v <- x$variance
  total <- v[["fixed"]] + v[["group"]] + v[["residual"]]
  cat(
    "<fs_truth> ", length(x$support), " true predictors; variance explained ",
    "by the fixed part ", format(v[["fixed"]] / total, digits = 3L),
    " on the linear-predictor scale\n", sep = ""
  )
  invisible(x)
}


#' @export
print.fs_sim <- function(x, ...) {
  print(x$problem)
  print(x$truth)
  invisible(x)
}
