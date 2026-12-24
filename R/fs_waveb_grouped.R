# fs_waveb_grouped.R -- grouped penalties over the column blocks of a problem:
# the group minimax concave penalty and the group SCAD penalty through
# 'grpreg' (3.6.0), and the sparse group lasso through 'sparsegl' (1.1.1).
# Each is tuned by k-fold cross-validation, with the fold assignment drawn
# from R's random-number stream so that a run under one seed is reproducible.
#
# Breheny, P. and Huang, J. (2015), Statistics and Computing 25(2), 173-187,
#   doi:10.1007/s11222-013-9424-2 (printed by citation("grpreg"); the
#   package asks for it for the grLasso, grMCP and grSCAD penalties).
# Liang, X., Cohen, A., Solon Heinsfeld, A., Pestilli, F. and McDonald, D. J.
#   (2024), Journal of Statistical Software 110(6), 1-23,
#   doi:10.18637/jss.v110.i06 (printed by citation("sparsegl")).
# The sparse group lasso itself is Simon, N., Friedman, J., Hastie, T. and
#   Tibshirani, R. (2013), Journal of Computational and Graphical Statistics
#   22(2), 231-245, doi:10.1080/10618600.2012.681250.
#
# The blocks are problem$meta$block. A problem whose blocks are all single
# columns is declined with the registered refusal
# "selection_method_grouping_absent", as the whitened-route group methods do.

#' The group minimax concave penalty method
#' @noRd
#' @keywords internal
.fs_method_group_mcp <- function() {
  fs_method(
    id = "group_mcp",
    name = "Group minimax concave penalty",
    run = function(problem, tuning) {
      .fs_run_grpreg(problem, tuning, "grMCP", "group_mcp")
    },
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "grpreg",
    tuning = list(nfolds = 10L, rule = "1se"),
    protects = TRUE
  )
}


#' The group SCAD penalty method
#' @noRd
#' @keywords internal
.fs_method_group_scad <- function() {
  fs_method(
    id = "group_scad",
    name = "Group SCAD",
    run = function(problem, tuning) {
      .fs_run_grpreg(problem, tuning, "grSCAD", "group_scad")
    },
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "grpreg",
    tuning = list(nfolds = 10L, rule = "1se"),
    protects = TRUE
  )
}


#' The sparse group lasso method of 'sparsegl'
#' @noRd
#' @keywords internal
.fs_method_sparsegl <- function() {
  fs_method(
    id = "sparsegl",
    name = "Sparse group lasso (sparsegl)",
    run = .fs_run_sparsegl,
    families = c("gaussian", "binomial", "poisson"),
    route = "whitened",
    output = "ranking",
    backend = "sparsegl",
    # asparse is the documented default of sparsegl::sparsegl()
    tuning = list(nfolds = 10L, rule = "1se", asparse = 0.05)
  )
}


#' Check the tuning values shared by the three methods
#' @noRd
#' @keywords internal
.fs_check_grouped_tuning <- function(tuning) {
  nfolds <- tuning$nfolds
  if (!is.numeric(nfolds) || length(nfolds) != 1L || is.na(nfolds) ||
      nfolds != round(nfolds) || nfolds < 3) {
    stop(call. = FALSE, "`nfolds` must be a whole number of at least 3.")
  }
  rule <- tuning$rule
  if (!is.character(rule) || length(rule) != 1L || !rule %in% c("min", "1se")) {
    stop(call. = FALSE, "`rule` must be \"min\" or \"1se\".")
  }
  invisible(NULL)
}


#' Refuse a problem whose blocks are all single columns, else return the blocks
#' @noRd
#' @keywords internal
.fs_grouped_blocks <- function(problem, id) {
  block <- problem$meta$block
  if (!anyDuplicated(block)) {
    stop(.fb_refusal_condition(
      "selection_method_grouping_absent",
      paste0("fs_select(): method `", id, "` penalises column blocks, ",
        "and every block of the problem holds one column.")
    ))
  }
  # consecutive integers from 1, as 'sparsegl' asks and 'grpreg' prefers
  match(block, sort(unique(block)))
}


#' Fold labels, drawn from R's stream
#' @noRd
#' @keywords internal
.fs_grouped_folds <- function(n, nfolds) {
  sample(rep_len(seq_len(nfolds), n))
}


#' Run a 'grpreg' group penalty at the cross-validated point
#'
#' The coefficients 'grpreg' returns are on the original scale of the
#' columns. The "1se" point is computed here from `cve` and `cvse`, because
#' cv.grpreg() returns only the minimum: it is the largest lambda (the
#' first on the decreasing path) whose error lies within one standard error
#' of the minimum. Scores are the absolute coefficient at that point.
#' Protected columns are in group 0, which 'grpreg' leaves unpenalised.
#' @noRd
#' @keywords internal
.fs_run_grpreg <- function(problem, tuning, penalty, id) {
  .fs_check_grouped_tuning(tuning)
  group <- .fs_grouped_blocks(problem, id)
  des <- .fs_protect_design(problem)
  x <- des$x
  group <- c(group, rep(0L, ncol(x) - des$p))
  folds <- .fs_grouped_folds(nrow(x), tuning$nfolds)
  cv <- grpreg::cv.grpreg(x, problem$y, group = group, penalty = penalty,
    family = problem$family, nfolds = tuning$nfolds, fold = folds)
  at <- cv$min
  if (tuning$rule == "1se") {
    at <- min(which(cv$cve <= cv$cve[cv$min] + cv$cvse[cv$min]))
  }
  # cv.grpreg() leaves out path points with a non-finite error, so the point
  # is found on the full path by its lambda
  at <- match(cv$lambda[at], cv$fit$lambda)
  .fs_grouped_result(cv$fit$beta[-1L, at][seq_len(des$p)])
}


#' Run the 'sparsegl' sparse group lasso at the cross-validated point
#'
#' cv.sparsegl() returns lambda.min and lambda.1se; the coefficients are
#' read from the full-data fit at that lambda. Gaussian and binomial are the
#' built-in families of the backend; poisson goes through a stats::family()
#' object, which its help documents for any other family.
#'
#' The backend reads the groups as consecutive runs of columns, so the
#' columns are passed in block order (the blocks in the order they first
#' appear) and the coefficients are put back in the order of the problem.
#' @noRd
#' @keywords internal
.fs_run_sparsegl <- function(problem, tuning) {
  .fs_check_grouped_tuning(tuning)
  asparse <- tuning$asparse
  if (!is.numeric(asparse) || length(asparse) != 1L || is.na(asparse) ||
      asparse < 0 || asparse > 1) {
    stop(call. = FALSE, "`asparse` must be a number between 0 and 1.")
  }
  group <- .fs_grouped_blocks(problem, "sparsegl")
  group <- match(group, unique(group))
  ord <- order(group)
  x <- problem$x[, ord, drop = FALSE]
  folds <- .fs_grouped_folds(nrow(x), tuning$nfolds)
  family <- if (problem$family == "poisson") {
    stats::poisson()
  } else {
    problem$family
  }
  cv <- sparsegl::cv.sparsegl(x, problem$y, group = group[ord],
    family = family, nfolds = tuning$nfolds, foldid = folds, asparse = asparse)
  lambda <- if (tuning$rule == "min") cv$lambda.min else cv$lambda.1se
  at <- match(lambda, cv$sparsegl.fit$lambda)
  beta <- numeric(ncol(x))
  beta[ord] <- as.numeric(cv$sparsegl.fit$beta[, at])
  .fs_grouped_result(beta)
}


#' Selected set, scores and estimates from coefficients without the intercept
#' @noRd
#' @keywords internal
.fs_grouped_result <- function(beta) {
  beta <- unname(as.numeric(beta))
  list(selected = which(beta != 0), scores = abs(beta),
    score_type = "ranking", estimates = beta)
}
