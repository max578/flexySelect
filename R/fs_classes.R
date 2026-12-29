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
#' @param y Numeric response, one finite value per row of `x`. Binomial
#'   responses are coded 0 and 1, and count responses are non-negative integers.
#' @param x Numeric matrix of candidate predictors, one column per
#'   predictor, with finite values and at least one column. Column names must
#'   differ from each other. They are used as predictor names, and `x1`,
#'   `x2`, ... are supplied when there are none.
#' @param family Response family: `"gaussian"`, `"binomial"`, `"poisson"`
#'   or `"negbin"`.
#' @param groups Optional factor of length `nrow(x)` naming the unit each row
#'   belongs to, for a grouped random intercept, without missing values.
#'   `NULL` for none.
#' @param block Optional integer vector of length `ncol(x)` assigning each
#'   predictor to a correlated block. `NULL` puts every predictor in its own
#'   block.
#' @param slopes Optional character vector of column names of `x` whose
#'   slopes vary across `groups`. `NULL` for none.
#' @param relmat Optional relationship structure for a background random
#'   effect: an `nrow(x)` by `nrow(x)` symmetric matrix, or `"linear"` for
#'   the cross-product of the centred columns of `x`. `NULL` for none.
#' @param protect Optional numeric matrix of columns that every fit keeps,
#'   unpenalised, beside the candidates: for example the treatment of a
#'   causal problem, whose effect is estimated after selecting its
#'   controls. One row per row of `x`, named columns whose names are not
#'   those of `x`. Protected columns are never candidates, so selections,
#'   scores and estimates index `x` alone. A method that cannot keep them
#'   declines the problem with the reason code
#'   `"selection_method_cannot_protect"`. `NULL` for none.
#'
#' @returns An object of class `fs_problem`: a list with elements `y`, `x`,
#'   `family`, `groups`, `slopes`, `relmat`, `protect` and `meta`, a data
#'   frame with one row per predictor (`name`, `block`).
#'
#' @seealso [fs_design()] simulates a problem together with its truth.
#'
#' @examples
#' set.seed(1)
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
  block = NULL,
  slopes = NULL,
  relmat = NULL,
  protect = NULL
) {
  family <- match.arg(family)
  if (!is.matrix(x) || !is.numeric(x)) {
    stop(call. = FALSE, "`x` must be a numeric matrix.")
  }
  if (ncol(x) == 0L) {
    stop(call. = FALSE, "`x` has no column, so there is no candidate ",
      "predictor to select. A problem needs at least one. In a draw from a ",
      "regime, that is an observed node besides the treatment and the ",
      "outcome.")
  }
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  if (is.null(block)) {
    block <- seq_len(ncol(x))
  }
  .check_fs_problem_block(block, ncol(x))
  if (!is.null(groups)) {
    groups <- as.factor(groups)
  }
  problem <- .new_fs_problem(
    y = y,
    x = x,
    family = family,
    groups = groups,
    slopes = slopes,
    relmat = relmat,
    meta = data.frame(
      name = colnames(x),
      block = as.integer(block),
      stringsAsFactors = FALSE
    ),
    protect = protect
  )
  .validate_fs_problem(problem)
}


#' Check that `block` holds one whole number, or factor level, per column
#' @noRd
#' @keywords internal
.check_fs_problem_block <- function(block, p) {
  if (is.factor(block)) {
    block <- as.integer(block)
  }
  if (!is.numeric(block) || length(block) != p || anyNA(block) ||
      any(block != round(block)) || any(abs(block) > .Machine$integer.max)) {
    stop(call. = FALSE, "`block` must have one whole number per column of ",
      "`x` (", p, ").")
  }
  invisible(TRUE)
}


#' Refuse a matrix with two columns of one name
#' @noRd
#' @keywords internal
.fs_check_distinct_names <- function(names) {
  twice <- anyDuplicated(names)
  if (twice) {
    stop(call. = FALSE, "`x` has more than one column named `", names[twice],
      "`. Give each column its own name.")
  }
  invisible(TRUE)
}


#' Assemble an fs_problem without checks
#' @noRd
#' @keywords internal
.new_fs_problem <- function(
  y,
  x,
  family,
  groups,
  slopes,
  relmat,
  meta,
  protect = NULL
) {
  structure(
    list(y = y, x = x, family = family, groups = groups, slopes = slopes,
      relmat = relmat, protect = protect, meta = meta),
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
  if (any(!is.finite(y))) {
    stop(call. = FALSE, "`y` must hold finite numbers.")
  }
  if (any(!is.finite(x))) {
    stop(call. = FALSE, "`x` must hold finite numbers.")
  }
  .fs_check_distinct_names(colnames(x))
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
  if (anyNA(problem$groups)) {
    stop(call. = FALSE, "`groups` must not contain missing values.")
  }
  .validate_fs_problem_random(problem)
  .validate_fs_problem_protect(problem)
  problem
}


#' Check the random-slope and relationship parts of an fs_problem
#' @noRd
#' @keywords internal
.validate_fs_problem_random <- function(problem) {
  slopes <- problem$slopes
  if (!is.null(slopes)) {
    if (is.null(problem$groups)) {
      stop(call. = FALSE, "`slopes` need `groups`.")
    }
    if (!is.character(slopes) || !all(slopes %in% colnames(problem$x))) {
      stop(call. = FALSE, "`slopes` must name columns of `x`.")
    }
  }
  relmat <- problem$relmat
  n <- nrow(problem$x)
  if (!is.null(relmat) && !identical(relmat, "linear") &&
      (!is.matrix(relmat) || !is.numeric(relmat) || !all(dim(relmat) == n) ||
        !isSymmetric(unname(relmat)))) {
    stop(call. = FALSE, "`relmat` must be NULL, \"linear\", or a symmetric ",
      "matrix with one row and column per row of `x`.")
  }
  invisible(TRUE)
}


#' Check the protected columns of an fs_problem
#' @noRd
#' @keywords internal
.validate_fs_problem_protect <- function(problem) {
  pr <- problem$protect
  if (is.null(pr)) {
    return(invisible(TRUE))
  }
  nm <- colnames(pr)
  if (!is.matrix(pr) || !is.numeric(pr) || nrow(pr) != nrow(problem$x) ||
      !ncol(pr) || anyNA(pr) || is.null(nm) || any(!nzchar(nm)) ||
      anyDuplicated(nm)) {
    stop(call. = FALSE, "`protect` must be a numeric matrix without missing ",
      "values, one row per row of `x`, with distinct column names.")
  }
  if (any(nm %in% colnames(problem$x))) {
    stop(call. = FALSE, "`protect` and `x` share column names: ",
      paste(intersect(nm, colnames(problem$x)), collapse = ", "),
      ". A protected column is not a candidate.")
  }
  invisible(TRUE)
}


#' The candidates with the protected columns after them, and a penalty
#' factor of 1 for each candidate and 0 for each protected column
#'
#' Coefficient vectors fitted on `x` keep the candidates first, so their
#' first `p` entries are the candidates'.
#' @noRd
#' @keywords internal
.fs_protect_design <- function(problem) {
  p <- ncol(problem$x)
  k <- if (is.null(problem$protect)) 0L else ncol(problem$protect)
  list(x = cbind(problem$x, problem$protect), p = p,
    penalty = c(rep(1, p), rep(0, k)))
}


#' The relationship matrix of a problem, built when it is "linear"
#'
#' A "linear" matrix is the cross-product of the centred columns of x,
#' scaled to mean diagonal 1.
#' @noRd
#' @keywords internal
.fs_relmat <- function(problem) {
  relmat <- problem$relmat
  if (!identical(relmat, "linear")) {
    return(relmat)
  }
  z <- sweep(problem$x, 2L, colMeans(problem$x))
  k <- tcrossprod(z)
  k / mean(diag(k))
}


#' Assemble an fs_truth without checks
#'
#' `support` holds column indices of the true predictors, `weak` those of a
#' weak tail, `beta` the main effects on the linear-predictor scale (zero off
#' the support and the tail), `pairs` the interacting pairs, `variance` the
#' requested components on that scale, `random` the drawn random effects,
#' `eta` the linear predictor, `law` the drawn parameters of the predictor
#' law, and `spec` the arguments that generated it.
#' @noRd
#' @keywords internal
.new_fs_truth <- function(
  support,
  beta,
  intercept,
  variance,
  spec,
  weak = integer(0L),
  pairs = data.frame(j = integer(0L), k = integer(0L)),
  random = list(),
  eta = NULL,
  law = list(),
  shapes = NULL,
  confounder = NULL
) {
  truth <- list(
    support = support,
    weak = weak,
    beta = beta,
    pairs = pairs,
    intercept = intercept,
    eta = eta,
    variance = variance,
    random = random,
    law = law,
    spec = spec
  )
  # Recorded only when planted, so truths without them keep their shape.
  if (!is.null(shapes) && nrow(shapes)) {
    truth$shapes <- shapes
  }
  if (!is.null(confounder)) {
    truth$confounder <- confounder
  }
  structure(truth, class = "fs_truth")
}


#' Check the shape of an fs_truth against its problem and return it
#' @noRd
#' @keywords internal
.validate_fs_truth <- function(truth, problem) {
  p <- ncol(problem$x)
  if (length(truth$beta) != p) {
    stop(call. = FALSE, "The truth's `beta` must have one value per predictor.")
  }
  off_support <- setdiff(seq_len(p), c(truth$support, truth$weak))
  if (any(truth$beta[off_support] != 0)) {
    stop(call. = FALSE, "The truth's `beta` must be zero off its support.")
  }
  members <- c(truth$pairs$j, truth$pairs$k)
  if (any(!members %in% seq_len(p))) {
    stop(call. = FALSE, "The truth's pairs must name columns of `x`.")
  }
  if (any(!truth$shapes$j %in% truth$support)) {
    stop(call. = FALSE, "The truth's shaped columns must be in its support.")
  }
  proxies <- truth$confounder$proxies
  if (any(!proxies %in% seq_len(p)) || any(proxies %in% truth$support)) {
    stop(call. = FALSE, "The confounder's proxies must be columns of `x` ",
      "off the support.")
  }
  truth
}


#' Assemble an fs_sim from a problem and its truth
#' @noRd
#' @keywords internal
.new_fs_sim <- function(problem, truth) {
  .validate_fs_truth(truth, problem)
  truth$terms <- colnames(problem$x)[truth$support]
  structure(list(problem = problem, truth = truth), class = "fs_sim")
}


#' A count followed by its noun, singular for one
#' @noRd
#' @keywords internal
.fs_count <- function(k, noun) {
  paste0(k, " ", noun, if (k == 1L) "" else "s")
}


#' @export
print.fs_problem <- function(x, ...) {
  cat(
    "<fs_problem> ", x$family, " response, ", .fs_count(nrow(x$x), "row"),
    ", ", .fs_count(ncol(x$x), "candidate predictor"), " in ",
    .fs_count(length(unique(x$meta$block)), "block"), sep = ""
  )
  if (!is.null(x$groups)) {
    cat(", ", nlevels(x$groups), " groups", sep = "")
  }
  if (!is.null(x$protect)) {
    cat("; protected: ", paste(colnames(x$protect), collapse = ", "),
      sep = "")
  }
  cat("\n")
  invisible(x)
}


#' @export
print.fs_truth <- function(x, ..., design = NULL) {
  # A causal truth stores its variances as a list, without a fixed part.
  v <- unlist(x$variance)
  # A spike's shares take the planted signal as uncorrelated with y.
  nominal <- if (identical(x$spec$mode, "spike")) "nominal " else ""
  share <- function(part) format(v[[part]] / sum(v), digits = 3L)
  cat("<fs_truth> ", .fs_count(length(x$support), "true predictor"), sep = "")
  if ("fixed" %in% names(v)) {
    cat("; ", nominal, "variance explained by the fixed part ",
      share("fixed"), " on the linear-predictor scale", sep = "")
  }
  cat("\n")
  if (length(x$weak)) {
    cat("  ", if (isTRUE(x$spec$mode %in% c("null", "decoys"))) {
      paste(.fs_count(length(x$weak), "column"),
        "without a label, left out of scoring")
    } else {
      paste("weak tail on", .fs_count(length(x$weak), "further predictor"))
    }, "\n", sep = "")
  }
  if (NROW(x$pairs)) {
    cat("  ", .fs_count(nrow(x$pairs), "interacting pair"), " (",
      x$pairs$form[1L], ")", sep = "")
    if ("pair" %in% names(v)) {
      cat("; ", nominal, "variance explained ", share("pair"), sep = "")
    }
    cat("\n")
  }
  if (!is.null(x$causal)) {
    ct <- x$causal$contrast
    cat("  planted treatment effect: ", paste0(ct$outcome, " at ", ct$level,
      " = ", format(ct$truth, digits = 3L), collapse = "; "), "\n", sep = "")
    if (!is.null(x$causal$crude_bias)) {
      cat("  expected bias without adjustment: ",
        format(x$causal$crude_bias, digits = 3L), "\n", sep = "")
    }
  }
  .fs_print_terms(x, design)
  invisible(x)
}


#' The planted terms: form, coefficient and, given the design, the share of
#' `total` that the variance of each term alone makes up
#' @noRd
#' @keywords internal
.fs_term_table <- function(truth, design, total) {
  sup <- truth$support
  if (!length(sup)) {
    return(NULL)
  }
  shapes <- truth$shapes
  row <- match(sup, shapes$j)
  tab <- data.frame(
    term = truth$terms %||% paste0("x", sup),
    form = ifelse(is.na(row), "linear", shapes$shape[row]),
    coefficient = ifelse(is.na(row), truth$beta[sup], shapes$coef[row])
  )
  if (!is.null(design)) {
    tab$share <- vapply(seq_along(sup), function(i) {
      part <- if (is.na(row[i])) {
        truth$beta[sup[i]] * design[, sup[i]]
      } else {
        .fs_shape_part(design, shapes[row[i], , drop = FALSE])
      }
      stats::var(part) / total
    }, numeric(1L))
  }
  tab
}


#' Print up to ten planted terms, the largest first
#' @noRd
#' @keywords internal
.fs_print_terms <- function(truth, design) {
  tab <- .fs_term_table(truth, design, sum(unlist(truth$variance)))
  if (is.null(tab)) {
    return(invisible(NULL))
  }
  n_terms <- nrow(tab)
  size <- if (is.null(design)) abs(tab$coefficient) else tab$share
  shown <- utils::head(order(-size), 10L)
  tab <- tab[shown, , drop = FALSE]
  tab$coefficient <- signif(tab$coefficient, 3L)
  if (!is.null(design)) {
    tab$share <- signif(tab$share, 2L)
  }
  cat("  planted terms", if (!is.null(design)) {
    paste0(" (share: variance of the term alone over the ",
      if (identical(truth$spec$mode, "spike")) "nominal ", "total)")
  }, ":\n", sep = "")
  out <- utils::capture.output(print(tab, row.names = FALSE))
  cat(paste0("  ", out), sep = "\n")
  if (n_terms > 10L) {
    cat("  and ", n_terms - 10L, " more\n", sep = "")
  }
  invisible(NULL)
}


#' @export
print.fs_sim <- function(x, ...) {
  print(x$problem)
  print(x$truth, design = x$problem$x)
  invisible(x)
}


#' Summarise a simulated dataset
#'
#' @description
#' Gives the requested and realised variance shares, the share of each true
#' predictor, summary statistics of
#' the outcome, and the correlations among the true predictors. For
#' [fs_implant()] with a real outcome `y` in modes `"simulate"` and
#' `"spike"`, it also summarises `y`.
#'
#' A realised share is the variance of one part of the linear predictor
#' over the rows, divided by the total latent variance in `truth$variance`.
#' In mode `"spike"` of [fs_implant()] it is divided by the variance of the
#' new outcome, so it departs from the request when the planted signal is
#' correlated with `y`.
#'
#' A requested share is `NA` for main effects set by `beta` and for a group
#' variance estimated from `y`. With `beta`, a share such as `r2_group` is
#' requested of the outcome before main effects. It is shown here as a share
#' of the total with them, to compare with the realised one.
#'
#' The share of a true predictor is the variance of its own term over the
#' same total. The shares of correlated predictors do not add up to that of
#' the fixed part.
#'
#' @param object An `fs_sim` from [fs_design()], [fs_implant()] or
#'   [fs_plant()].
#' @param ... Not used.
#'
#' @returns An object of class `summary.fs_sim`: a list with `shares` (a
#'   data frame of `part`, `requested` and `realised`), `terms` (a data
#'   frame of `term`, `form`, `coefficient` and `share`, one row per true
#'   predictor, or `NULL`), `outcome` (mean,
#'   SD, minimum, maximum, and the prevalence of a binomial outcome or the
#'   mean of a count), `real_y` (the same for `y`, or `NULL`),
#'   `correlation` (among up to ten true predictors, or `NULL`), `family`
#'   and `n`.
#'
#' @examples
#' sim <- fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.4, seed = 1L)
#' summary(sim)
#'
#' @export
summary.fs_sim <- function(object, ...) {
  truth <- object$truth
  problem <- object$problem
  x <- problem$x
  spec <- truth$spec
  parts <- .fs_sim_parts(object)
  total <- if (identical(spec$mode, "spike")) {
    stats::var(problem$y)
  } else {
    sum(unlist(truth$variance))
  }
  wanted <- c(fixed = "r2", pair = "r2_pair", confounder = "r2_confounder",
    group = "r2_group", slope = "r2_slope", relmat = "r2_relmat")
  requested <- vapply(names(parts), function(k) {
    share <- spec[[wanted[[k]]]] %||% NA_real_
    if (is.null(spec$beta) || is.na(share)) {
      return(share)
    }
    # Stated main effects add to the total the share was requested of.
    truth$variance[[k]] / total
  }, numeric(1L))
  if ("group" %in% names(parts) && !is.null(truth$real_y) &&
      identical(problem$family, "gaussian")) {
    requested[["group"]] <- NA_real_
  }
  shares <- data.frame(
    part = names(parts),
    requested = unname(requested),
    realised = unname(vapply(parts, stats::var, numeric(1L)) / total)
  )
  sup <- utils::head(truth$support, 10L)
  correlation <- if (length(sup) > 1L) {
    stats::cor(x[, sup, drop = FALSE])
  } else {
    NULL
  }
  structure(list(shares = shares, terms = .fs_term_table(truth, x, total),
    outcome = .fs_outcome_numbers(problem$y, problem$family),
    real_y = truth$real_y, correlation = correlation,
    family = problem$family, n = nrow(x)), class = "summary.fs_sim")
}


#' @export
print.summary.fs_sim <- function(x, ...) {
  cat("<summary of fs_sim> ", x$family, " outcome, ",
    .fs_count(x$n, "row"), "\n", sep = "")
  if (nrow(x$shares)) {
    cat("Shares of variance on the linear-predictor scale:\n")
    tab <- x$shares
    tab$requested <- signif(tab$requested, 3L)
    tab$realised <- signif(tab$realised, 3L)
    cat(paste0("  ", utils::capture.output(print(tab, row.names = FALSE))),
      sep = "\n")
  }
  if (!is.null(x$terms)) {
    cat("Planted terms (share: variance of the term alone over the total):\n")
    tab <- x$terms[utils::head(order(-x$terms$share), 10L), , drop = FALSE]
    tab$coefficient <- signif(tab$coefficient, 3L)
    tab$share <- signif(tab$share, 3L)
    cat(paste0("  ", utils::capture.output(print(tab, row.names = FALSE))),
      sep = "\n")
    if (nrow(x$terms) > 10L) {
      cat("  and ", nrow(x$terms) - 10L, " more\n", sep = "")
    }
  }
  cat("Outcome: ", .fs_format_numbers(x$outcome), "\n", sep = "")
  if (!is.null(x$real_y)) {
    cat("Real outcome y: ", .fs_format_numbers(x$real_y), "\n", sep = "")
  }
  if (!is.null(x$correlation)) {
    cat("Correlations among the true predictors:\n")
    out <- utils::capture.output(print(round(x$correlation, 2L)))
    cat(paste0("  ", out), sep = "\n")
  }
  invisible(x)
}


#' The parts of a simulated linear predictor, one vector over the rows each
#' @noRd
#' @keywords internal
.fs_sim_parts <- function(sim) {
  truth <- sim$truth
  problem <- sim$problem
  x <- problem$x
  parts <- list()
  if (length(truth$support) || !is.null(truth$spec[["r2"]])) {
    beta <- truth$beta
    beta[is.na(beta)] <- 0
    parts$fixed <- drop(x %*% beta) + .fs_shape_part(x, truth$shapes)
  }
  if (NROW(truth$pairs) && !is.null(truth$pairs$coef)) {
    parts$pair <- .fs_pair_part(x, truth$pairs)
  }
  if (!is.null(truth$confounder)) {
    parts$confounder <- truth$confounder$coef * truth$confounder$u
  }
  random <- truth$random
  unit <- as.integer(problem$groups)
  if (!is.null(random$group) && length(unit)) {
    parts$group <- random$group[unit]
  }
  if (!is.null(random$slope) && length(unit)) {
    parts$slope <- random$slope[unit] * x[, problem$slopes]
  }
  if (!is.null(random$relmat)) {
    parts$relmat <- random$relmat
  }
  parts
}


#' Mean, SD, range, and the prevalence or mean count, of an outcome
#' @noRd
#' @keywords internal
.fs_outcome_numbers <- function(y, family) {
  out <- c(mean = mean(y), sd = stats::sd(y), min = min(y), max = max(y))
  switch(family,
    binomial = c(out, prevalence = mean(y)),
    poisson = ,
    negbin = c(out, mean_count = mean(y)),
    out
  )
}


#' One line of named numbers
#' @noRd
#' @keywords internal
.fs_format_numbers <- function(v) {
  paste0(names(v), " ", format(v, digits = 3L, trim = TRUE),
    collapse = ", ")
}


#' The rows of a simulated dataset as one table
#'
#' @description
#' Puts the predictors, the treatment, the groups and the simulated outcome
#' side by side, for use outside the package.
#'
#' @details
#' A draw of [fs_plant()] on a data frame or on an `fs_clone_data` gives back
#' the covariates under their own names, with factors whole, and the
#' treatment and groups under the names of their columns. The outcome has the
#' name given in `effect`, else that of the confounding pattern, else `y`.
#' The row names of a clone are its row numbers.
#'
#' In every other draw the predictors are the columns of `problem$x`, where a
#' factor appears as its indicators.
#'
#' @param x An `fs_sim`.
#' @param row.names,optional Not used.
#' @param ... Not used.
#'
#' @returns A data frame with one row per row of the simulation: the
#'   treatment and the groups, when there are any, then the predictors, then
#'   each outcome.
#'
#' @examples
#' set.seed(100L)
#' d <- data.frame(dose = rep(c("low", "high"), 20L),
#'   site = factor(rep(c("A", "B"), each = 20L)), age = stats::rnorm(40L))
#' sim <- fs_plant(d, "dose", effect = c(yield = 1), seed = 1L)
#' head(as.data.frame(sim))
#' @export
as.data.frame.fs_sim <- function(x, row.names = NULL, optional = FALSE, ...) {
  problem <- x$problem
  causal <- x$truth$causal
  own <- x$table$names %||% c(
    treatment = causal$regime$treatment %||% "treatment", groups = "groups")
  covariates <- x$table$covariates %||%
    as.data.frame(problem$x, optional = TRUE)
  first <- list()
  if (!is.null(causal)) {
    first[[own[["treatment"]]]] <- causal$treatment
  }
  if (!is.null(problem$groups)) {
    first[[own[["groups"]]]] <- problem$groups
  }
  outcomes <- if (is.null(causal)) {
    list(y = problem$y)
  } else {
    as.list(as.data.frame(causal$y, optional = TRUE))
  }
  cols <- c(first, as.list(covariates), outcomes)
  twice <- unique(names(cols)[duplicated(names(cols))])
  if (length(twice)) {
    stop(call. = FALSE, "as.data.frame(): two columns would be named ",
      paste0("`", twice, "`", collapse = ", "), ". Name the outcome in ",
      "`effect`, or rename the column of `x`.")
  }
  rows <- if (.row_names_info(covariates) > 0L) row.names(covariates)
  data.frame(cols, check.names = FALSE, row.names = rows)
}
