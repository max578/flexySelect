# fs_select.R -- running methods: one method on one problem (fs_select()),
# and every method on every simulation (fs_benchmark()), where each cell
# returns a status row whether the method selected, declined or failed.

#' Run a selection method on a problem
#'
#' @description
#' Runs one method on one [fs_problem()] and returns what it selected, or a
#' typed decline when the method's declarations rule the problem out.
#'
#' @details
#' Before running, the method is declined when the problem's family is not
#' among its `families`, when a `backend` package is not installed, or when
#' the problem has a random structure that the method does not name in
#' `carries`, whatever its route, or lacks a structure the method names
#' in `requires`. Every method is declined when no candidate column varies.
#' A refusal the method raises while
#' running (a condition of class `flexybayes_refusal`) is a decline as well.
#' A decline is returned as an `fs_result` with status `"declined"`, the
#' registered reason code and the refusal condition. Any other error inside
#' the method is not caught here, and output that breaks the contract of
#' [fs_method()] (a column outside the problem, a missing score or estimate,
#' a probability outside 0 to 1) is an error too; [fs_benchmark()] records
#' both as a status row.
#'
#' @param problem An [fs_problem()], or an `fs_sim` whose problem is used.
#' @param method An [fs_method()], or the identifier of a method listed by
#'   [fs_methods()].
#' @param ... Tuning values that replace the method's defaults, named as in
#'   its `tuning` list, which [fs_methods()] shows for the shipped methods.
#' @param seed Optional integer seed. When given, the method runs under it
#'   and the caller's random-number state is put back afterwards. The
#'   generator under the seed is R's default whatever [RNGkind()] the caller
#'   uses, so one seed gives one result.
#'
#' @returns An object of class `fs_result`: a list with `method` (its id),
#'   `status` (`"selected"` or `"declined"`), `selected` (column indices),
#'   `scores`, `score_type`, `estimates` (`NULL` for a method that gives
#'   none; `lassonet` and `vgate` fit a network, in which a column has no
#'   single coefficient that is its effect), `converged` (`FALSE` when the
#'   method's backend reports that its fit did not converge, or, for the
#'   gates trained in the package (`stg`, `l0_hard_concrete`, `vgate`), when
#'   a gate was still moving as training ended, which leaves the status
#'   `"selected"`; `NA` when the backend does not report it, as for the
#'   samplers, and for `lassonet`, whose path takes a fixed, small number of
#'   steps at each penalty),
#'   `reason_code`, `message`,
#'   `condition` (the refusal condition of a decline), `runtime` in seconds
#'   `provenance` (the tuning in force, the seed and the versions of the
#'   backend packages), `path` (the method's ordered candidate sets, `NULL`
#'   when it returns none), `nested` (the criterion curve and its counts
#'   for a method wrapped by [fs_nested()], `NULL` otherwise) and `terms`
#'   (the column names of the problem's `x`, which `selected` indexes).
#'
#' @seealso [fs_benchmark()] runs methods over many simulations.
#'
#' @examples
#' sim <- fs_design(n = 200L, p = 20L, n_true = 3L, r2 = 0.5, seed = 1L)
#' fs_select(sim, "marginal_bh", q = 0.05)
#'
#' @export
fs_select <- function(problem, method, ..., seed = NULL) {
  if (inherits(problem, "fs_sim")) {
    problem <- problem$problem
  }
  if (!inherits(problem, "fs_problem")) {
    stop(call. = FALSE, "`problem` must be an fs_problem or an fs_sim.")
  }
  method <- .fs_resolve_method(method)
  tuning <- .fs_tuning(method, list(...))
  if (!is.null(seed) && !.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be NULL or a single whole number.")
  }
  provenance <- list(
    tuning = tuning,
    seed = seed,
    backend = vapply(method$backend, function(pkg) {
      if (.fs_has_package(pkg)) {
        as.character(utils::packageVersion(pkg))
      } else {
        NA_character_
      }
    }, character(1L))
  )

  # Declines read from the declarations ----------------------------------------
  decline <- .fs_decline(problem, method)
  if (!is.null(decline)) {
    return(.new_fs_result(method$id, "declined", runtime = 0,
      provenance = provenance, condition = decline,
      terms = colnames(problem$x)))
  }

  # Run and check the output ----------------------------------------------------
  started <- proc.time()[["elapsed"]]
  out <- tryCatch(
    if (is.null(seed)) {
      method$run(problem, tuning)
    } else {
      .fb_sel_with_seed(seed, method$run(problem, tuning))
    },
    flexybayes_refusal = function(e) e
  )
  runtime <- proc.time()[["elapsed"]] - started
  if (inherits(out, "flexybayes_refusal")) {
    return(.new_fs_result(method$id, "declined", runtime = runtime,
      provenance = provenance, condition = out,
      terms = colnames(problem$x)))
  }
  .check_fs_method_output(out, ncol(problem$x), method$id)
  .check_fs_method_values(out, method$id)
  .new_fs_result(
    method$id,
    "selected",
    selected = sort(unique(as.integer(out[["selected"]]))),
    scores = out[["scores"]],
    score_type = out[["score_type"]] %||% "ranking",
    estimates = out[["estimates"]],
    converged = out[["converged"]] %||% NA,
    runtime = runtime,
    provenance = provenance,
    path = out[["path"]],
    nested = out[["nested"]],
    terms = colnames(problem$x)
  )
}


#' The tuning in force: the method's defaults with the caller's values
#' @noRd
#' @keywords internal
.fs_tuning <- function(method, given) {
  if (length(given) && (is.null(names(given)) || any(!nzchar(names(given))))) {
    stop(call. = FALSE, "Tuning values in `...` must be named.")
  }
  unknown <- setdiff(names(given), names(method$tuning))
  if (length(unknown)) {
    stop(call. = FALSE, "Method `", method$id, "` has no tuning parameter ",
      paste0("`", unknown, "`", collapse = ", "), ".")
  }
  utils::modifyList(method$tuning, given)
}


#' The refusal condition for a method the problem rules out, or NULL
#' @noRd
#' @keywords internal
.fs_decline <- function(problem, method) {
  if (!problem$family %in% method$families) {
    return(.fb_refusal_condition(
      "selection_method_family_unsupported",
      paste0("fs_select(): method `", method$id, "` fits ",
        paste(method$families, collapse = ", "), " responses, and the ",
        "problem's response is ", problem$family, ".")
    ))
  }
  if (!is.null(problem$protect) && !isTRUE(method$protects)) {
    return(.fb_refusal_condition(
      "selection_method_cannot_protect",
      paste0("fs_select(): method `", method$id, "` cannot keep the ",
        "protected columns of the fs_problem (",
        paste(colnames(problem$protect), collapse = ", "), ") in its fits.")
    ))
  }
  missing_pkg <- .fs_missing_backend(method)
  if (length(missing_pkg)) {
    return(.fb_refusal_condition(
      "selection_method_backend_absent",
      paste0("fs_select(): method `", method$id, "` needs package `",
        missing_pkg[[1L]], "`, which is not installed. Install it with ",
        "install.packages(\"", missing_pkg[[1L]], "\").")
    ))
  }
  present <- c(
    groups = !is.null(problem$groups),
    slopes = !is.null(problem$slopes),
    relmat = !is.null(problem$relmat)
  )
  uncarried <- setdiff(names(present)[present], method$carries)
  if (length(uncarried)) {
    return(.fb_refusal_condition(
      "selection_method_route_unavailable",
      paste0("fs_select(): method `", method$id, "` is on the ",
        method$route, " route and does not carry these random effects of ",
        "the fs_problem: ", paste(uncarried, collapse = ", "), ".")
    ))
  }
  absent <- setdiff(method$requires, names(present)[present])
  if (length(absent)) {
    return(.fb_refusal_condition(
      "selection_method_structure_absent",
      paste0("fs_select(): method `", method$id, "` needs these random ",
        "effects, which the fs_problem lacks: ",
        paste(absent, collapse = ", "), ".")
    ))
  }
  if (.fs_all_constant(problem$x)) {
    return(.fb_refusal_condition(
      "selection_method_columns_constant",
      paste0("fs_select(): method `", method$id, "` has nothing to select ",
        "from: each of the ", .fs_count(ncol(problem$x), "candidate column"),
        " of the fs_problem holds a single value.")
    ))
  }
  NULL
}


#' Whether every column of a matrix holds a single value
#' @noRd
#' @keywords internal
.fs_all_constant <- function(x) {
  for (j in seq_len(ncol(x))) {
    if (any(x[, j] != x[1L, j])) {
      return(FALSE)
    }
  }
  TRUE
}


#' Check what a method's run function returned
#' @noRd
#' @keywords internal
.check_fs_method_output <- function(out, p, id) {
  bad <- function(what) {
    stop(call. = FALSE, "Method `", id, "` returned ", what, ".")
  }
  if (!is.list(out)) {
    bad(paste0("an object of class \"", class(out)[[1L]], "\" where a list ",
      "with a `selected` element is needed"))
  }
  s <- out[["selected"]]
  if (is.null(s)) {
    bad("no `selected` element")
  }
  if (!is.numeric(s)) {
    bad(paste0("`selected` as ", class(s)[[1L]], ", where column indices ",
      "are needed"))
  }
  if (anyNA(s)) {
    bad("a missing value in `selected`")
  }
  if (any(s != round(s)) || any(s < 1 | s > p)) {
    bad(paste0("a selected column outside 1 to ", p))
  }
  for (f in c("scores", "estimates")) {
    v <- out[[f]]
    if (!is.null(v) && (!is.numeric(v) || length(v) != p)) {
      bad(paste0("`", f, "` without one number per column"))
    }
  }
  path <- out[["path"]]
  if (!is.null(path) && (!is.list(path) || !all(vapply(path, function(s) {
    is.numeric(s) && !anyNA(s) && all(s == round(s)) && all(s >= 1 & s <= p)
  }, logical(1L))))) {
    bad(paste0("a `path` that is not a list of column sets within 1 to ", p))
  }
  st <- out[["score_type"]]
  if (!is.null(st) && !identical(st, "ranking") &&
      !identical(st, "probability")) {
    bad("a `score_type` other than \"ranking\" or \"probability\"")
  }
  cv <- out[["converged"]]
  if (!is.null(cv) && !(is.logical(cv) && length(cv) == 1L && !is.na(cv))) {
    bad("a `converged` other than a single TRUE or FALSE")
  }
  invisible(TRUE)
}


#' Check that the scores and estimates of a run can be scored
#'
#' Apart from .check_fs_method_output(), which a wrapper also applies to its
#' base method: a wrapper may read the selection and leave the scores.
#' @noRd
#' @keywords internal
.check_fs_method_values <- function(out, id) {
  for (f in c("scores", "estimates")) {
    k <- sum(is.na(out[[f]]))
    if (k > 0L) {
      stop(call. = FALSE, "Method `", id, "` returned `", f, "` with ",
        .fs_count(k, "missing value"), ".")
    }
  }
  if (identical(out[["score_type"]], "probability") &&
      any(out[["scores"]] < 0 | out[["scores"]] > 1)) {
    stop(call. = FALSE, "Method `", id, "` returned `scores` outside 0 to ",
      "1, and its `score_type` is \"probability\".")
  }
  invisible(TRUE)
}


#' Assemble an fs_result
#' @noRd
#' @keywords internal
.new_fs_result <- function(
  method,
  status,
  selected = integer(0L),
  scores = NULL,
  score_type = NA_character_,
  estimates = NULL,
  converged = NA,
  runtime = NA_real_,
  provenance = list(),
  condition = NULL,
  path = NULL,
  nested = NULL,
  terms = NULL
) {
  structure(
    list(
      method = method,
      status = status,
      selected = selected,
      scores = scores,
      score_type = score_type,
      estimates = estimates,
      converged = converged,
      reason_code = if (inherits(condition, "flexybayes_refusal")) {
        condition$reason_code
      } else {
        NA_character_
      },
      message = if (is.null(condition)) {
        NA_character_
      } else {
        conditionMessage(condition)
      },
      condition = condition,
      runtime = runtime,
      provenance = provenance,
      path = path,
      nested = nested,
      terms = terms
    ),
    class = "fs_result"
  )
}


#' Run selection methods over simulations
#'
#' @description
#' Runs every method on every simulation and returns one status row per
#' method-by-simulation cell, including the cells where a method failed or
#' declined. The cells that selected are scored against the
#' truth with [fs_score()].
#'
#' @details
#' Each cell runs under its own seed, drawn from `seed`, so a benchmark
#' repeats exactly and the caller's random-number state is left as it was.
#' A cell's status is `"selected"`, `"declined"` (with the reason code) or
#' `"error"` (with the error's message, also where a method returned a
#' missing score or a probability outside 0 to 1). Warnings raised in a cell are
#' counted in its row and kept with its result. A cell whose backend
#' reports a fit that did not converge keeps the status `"selected"` and is
#' flagged in the `converged` column, so it is scored and counted.
#'
#' @param sims An `fs_sim` from [fs_design()], or a list of them.
#' @param methods A list of [fs_method()] objects or registry identifiers,
#'   one [fs_method()], or a character vector of identifiers.
#' @param seed Integer seed for the cells.
#' @param truth_def Passed to [fs_score()].
#'
#' @returns An object of class `fs_benchmark`: a list with `status`, a data
#'   frame with one row per cell (`replicate`, `method`, `status`,
#'   `reason_code`, `message`, `n_selected`, `n_warnings`, `converged`,
#'   `runtime`);
#'   `results`, the cells' `fs_result` objects in the same order, each with
#'   its `warnings`; and `score`, the summary of [fs_score()] for each method
#'   over the replicates where it selected, with a `method` column.
#'
#' @seealso [fs_select()] runs one method on one problem.
#'
#' @examples
#' sims <- lapply(1:3, function(r) {
#'   fs_design(n = 150L, p = 20L, n_true = 3L, r2 = 0.5, seed = r)
#' })
#' bm <- fs_benchmark(sims, "marginal_bh", seed = 1L)
#' bm$status
#'
#' @export
fs_benchmark <- function(sims, methods, seed, truth_def = NULL) {
  if (inherits(sims, "fs_sim")) {
    sims <- list(sims)
  }
  if (inherits(methods, "fs_method")) {
    methods <- list(methods)
  }
  .check_fs_benchmark_inputs(sims, methods, seed)
  if (is.character(methods)) {
    methods <- as.list(methods)
  }
  methods <- lapply(methods, .fs_resolve_method)
  ids <- vapply(methods, `[[`, character(1L), "id")
  if (anyDuplicated(ids)) {
    stop(call. = FALSE, "Method ids must be unique in a benchmark.")
  }

  # One seed per cell, drawn without touching the caller's stream ---------------
  n_sim <- length(sims)
  n_method <- length(methods)
  cell_seeds <- .fb_sel_with_seed(seed,
    sample.int(.Machine$integer.max, n_sim * n_method))

  # Run every cell ----------------------------------------------------------------
  grid <- expand.grid(m = seq_len(n_method), r = seq_len(n_sim))
  results <- lapply(seq_len(nrow(grid)), function(i) {
    .fs_benchmark_cell(sims[[grid$r[[i]]]]$problem, methods[[grid$m[[i]]]],
      cell_seeds[[i]])
  })

  # Status rows and scores ----------------------------------------------------------
  status <- data.frame(
    replicate = grid$r,
    method = ids[grid$m],
    status = vapply(results, `[[`, character(1L), "status"),
    reason_code = vapply(results, `[[`, character(1L), "reason_code"),
    message = vapply(results, `[[`, character(1L), "message"),
    n_selected = vapply(results, function(x) length(x$selected), integer(1L)),
    n_warnings = vapply(results, function(x) length(x$warnings), integer(1L)),
    converged = vapply(results, `[[`, logical(1L), "converged"),
    runtime = vapply(results, `[[`, numeric(1L), "runtime"),
    stringsAsFactors = FALSE
  )
  structure(
    list(
      status = status,
      results = results,
      score = .fs_benchmark_score(sims, results, status, ids, truth_def)
    ),
    class = "fs_benchmark"
  )
}


#' Check the arguments of fs_benchmark()
#' @noRd
#' @keywords internal
.check_fs_benchmark_inputs <- function(sims, methods, seed) {
  if (!is.list(sims) || !length(sims) ||
      !all(vapply(sims, inherits, logical(1L), "fs_sim"))) {
    stop(call. = FALSE, "`sims` must be an fs_sim or a list of them.")
  }
  if (!length(methods) || !(is.character(methods) || is.list(methods))) {
    stop(call. = FALSE, "`methods` must name or hold at least one method.")
  }
  if (missing(seed) || !.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be a single whole number.")
  }
  invisible(TRUE)
}


#' One cell: a result with status selected, declined or error
#' @noRd
#' @keywords internal
.fs_benchmark_cell <- function(problem, method, seed) {
  warnings <- character(0L)
  result <- tryCatch(
    withCallingHandlers(
      fs_select(problem, method, seed = seed),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      .new_fs_result(method$id, "error", runtime = NA_real_,
        provenance = list(seed = seed), condition = e,
        terms = colnames(problem$x))
    }
  )
  result$warnings <- warnings
  result
}


#' The fs_score() summary per method over the cells that selected
#' @noRd
#' @keywords internal
.fs_benchmark_score <- function(sims, results, status, ids, truth_def) {
  rows <- lapply(ids, function(id) {
    keep <- which(status$method == id & status$status == "selected")
    if (!length(keep)) {
      return(NULL)
    }
    res <- results[keep]
    # Probabilities only where every cell returned probabilities
    types <- vapply(res, `[[`, character(1L), "score_type")
    score_type <- if (all(types == "probability")) "probability" else "ranking"
    sc <- fs_score(
      sims[status$replicate[keep]],
      lapply(res, `[[`, "selected"),
      scores = lapply(res, function(x) x$scores),
      score_type = score_type,
      estimates = lapply(res, function(x) x$estimates),
      truth_def = truth_def
    )
    cbind(method = id, sc$summary, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (!is.null(out)) {
    rownames(out) <- NULL
  }
  out
}


#' @export
print.fs_result <- function(x, ...) {
  cat("<fs_result> ", x$method, ": ", sep = "")
  if (identical(x$status, "selected")) {
    cat(.fs_count(length(x$selected), "column"), " selected", sep = "")
    if (length(x$selected)) {
      cat(" (", paste(utils::head(x$selected, 10L), collapse = ", "),
        if (length(x$selected) > 10L) ", ...", ")", sep = "")
    }
    cat("\n")
  } else {
    cat(x$status, if (!is.na(x$reason_code)) paste0(" [", x$reason_code, "]"),
      "\n  ", x$message, "\n", sep = "")
  }
  invisible(x)
}


#' @export
print.fs_benchmark <- function(x, ...) {
  st <- x$status
  cat("<fs_benchmark> ", .fs_count(length(unique(st$method)), "method"),
    " by ", .fs_count(length(unique(st$replicate)), "simulation"), "\n",
    sep = "")
  counts <- table(factor(st$method, levels = unique(st$method)),
    factor(st$status, levels = c("selected", "declined", "error")))
  print(counts)
  invisible(x)
}
