# fs_ademp.R -- a benchmark laid out under the five headings of the ADEMP
# structure: aims, data-generating mechanisms, estimands and other targets,
# methods, and performance measures with their Monte Carlo standard errors.
#
# Morris, T. P., White, I. R. and Crowther, M. J. (2019), Using simulation
# studies to evaluate statistical methods, Statistics in Medicine 38(11),
# 2074-2102, doi:10.1002/sim.8086.
#
# What is taken from the paper, by section:
#   * Section 3 and Table 2: the five headings and their order. A selected
#     model is a target rather than an estimand (Section 3.3), and Table 3
#     names the correct-model rate and the sensitivity of covariate
#     selection as its performance measures.
#   * Section 5.1: the number of missing results (here, cells that declined
#     or failed) is the first performance measure, reported beside every
#     other measure and never dropped from it.
#   * Table 6, row "Bias", and Section 5.2: the mean over the repetitions,
#     with Monte Carlo SE sqrt(sum_i (theta_i - theta_bar)^2 /
#     (n_sim (n_sim - 1))). Used for the true-positive rate, the
#     false-discovery proportion and the model size.
#   * Table 6, rows "Coverage" and "Rejection %": a proportion P over the
#     repetitions, with Monte Carlo SE sqrt(P (1 - P) / n_sim). Used for the
#     exact-support rate.

#' Lay out a benchmark under the ADEMP headings
#'
#' @description
#' Collects what a benchmark of selection methods did and found under the
#' five headings of Morris, White and Crowther (2019): aims,
#' data-generating mechanisms, estimands and other targets, methods, and
#' performance measures, each measure with its Monte Carlo standard error.
#'
#' @details
#' **Data-generating mechanisms.** Simulations whose stored design
#' (`truth$spec`, less its seed and generator kind) is the same form one
#' mechanism, unless `mechanism` names them. Each mechanism is described by
#' its number of simulations, rows and columns, family and the design's
#' settings.
#'
#' **Targets.** The target is the true support of each simulation, scored
#' under the definitions of a true positive the benchmark was scored with
#' (read from its `score` table, `"exact"` when it has none). A weak tail is
#' left out of every count, as in [fs_score()]. When a simulation holds a
#' hidden confounder, a selected proxy counts as a false positive.
#'
#' **Performance.** For each method and mechanism, over the cells where
#' the method selected:
#'
#'   * `tpr`, the true-positive rate, and `fdr`, the mean false-discovery
#'     proportion, under each definition of a true positive;
#'   * `exact_support`, the share of cells whose selection equals the true
#'     support (weak tail aside);
#'   * `model_size`, the mean number of columns selected.
#'
#' Means carry the Monte Carlo standard error of Table 6 of Morris et al.
#' for a mean, \eqn{\sqrt{\sum_i (\hat\theta_i - \bar\theta)^2 /
#' (n_{sim}(n_{sim} - 1))}}, and the share carries that of a proportion,
#' \eqn{\sqrt{P(1 - P) / n_{sim}}}. Cells that declined or failed have no
#' selection to score: they are counted in `cells` for every method and
#' mechanism, so a measure over fewer cells than were run shows as such.
#'
#' @param bench An `fs_benchmark` from [fs_benchmark()].
#' @param aims A character vector stating the aims of the study.
#' @param sims The simulations the benchmark ran, in the same order: an
#'   `fs_sim` or a list of them. A benchmark does not keep them.
#' @param mechanism Optional character vector naming the mechanism of each
#'   simulation. `NULL` groups simulations by their stored design.
#'
#' @returns An object of class `fs_ademp`: a list with `aims` (the text
#'   given), `data` (one row per mechanism), `estimands` (one row per
#'   mechanism and definition of a true positive, with the mean and range
#'   of the support size), `methods` (one row per method: its backend
#'   versions and its tuning), `cells` (one row per method and mechanism:
#'   the counts of cells run, selected, declined and failed, and of cells
#'   whose backend reported a fit that did not converge, which are also
#'   counted as selected and scored) and
#'   `performance` (one row per method, mechanism, definition and measure:
#'   `estimate`, `mcse` and `n`, the number of cells behind it).
#'
#' @references
#' Morris, T. P., White, I. R. and Crowther, M. J. (2019). Using simulation
#' studies to evaluate statistical methods. *Statistics in Medicine*, 38(11),
#' 2074--2102. \doi{10.1002/sim.8086}
#'
#' @seealso [fs_benchmark()] runs the cells, [fs_score()] scores them.
#'
#' @examples
#' sims <- lapply(1:4, function(r) {
#'   fs_design(n = 120L, p = 15L, n_true = 3L, r2 = 0.5, seed = r)
#' })
#' bm <- fs_benchmark(sims, c("marginal_bh", "forward_stepwise"), seed = 1L)
#' fs_ademp(bm, "How often does each method find the support?", sims)
#'
#' @export
fs_ademp <- function(bench, aims, sims, mechanism = NULL) {
  if (inherits(sims, "fs_sim")) {
    sims <- list(sims)
  }
  .check_fs_ademp_args(bench, aims, sims, mechanism)
  status <- bench$status
  mech <- mechanism %||% .fs_ademp_mechanisms(sims)
  defs <- if (is.null(bench$score)) "exact" else unique(bench$score$truth_def)

  # Data-generating mechanisms and targets ------------------------------------
  levels_mech <- unique(mech)
  data <- do.call(rbind, lapply(levels_mech, function(m) {
    .fs_ademp_mechanism_row(sims[mech == m], m)
  }))
  estimands <- do.call(rbind, lapply(levels_mech, function(m) {
    size <- vapply(sims[mech == m], function(s) {
      length(s$truth$support)
    }, integer(1L))
    data.frame(mechanism = m, truth_def = defs, target = "support",
      mean_size = mean(size), min_size = min(size), max_size = max(size),
      stringsAsFactors = FALSE)
  }))

  # Methods --------------------------------------------------------------------
  ids <- unique(status$method)
  methods <- do.call(rbind, lapply(ids, function(id) {
    .fs_ademp_method_row(bench$results[status$method == id], id)
  }))

  # Counts of cells, then the measures over the cells that selected ----------
  status$mechanism <- mech[status$replicate]
  grid <- expand.grid(method = ids, mechanism = levels_mech,
    stringsAsFactors = FALSE)
  cells <- do.call(rbind, lapply(seq_len(nrow(grid)), function(g) {
    here <- status$method == grid$method[[g]] &
      status$mechanism == grid$mechanism[[g]]
    data.frame(
      method = grid$method[[g]],
      mechanism = grid$mechanism[[g]],
      n_cells = sum(here),
      n_selected = sum(here & status$status == "selected"),
      n_declined = sum(here & status$status == "declined"),
      n_error = sum(here & status$status == "error"),
      n_not_converged = sum(vapply(bench$results[here], function(x) {
        isFALSE(x$converged)
      }, logical(1L))),
      stringsAsFactors = FALSE
    )
  }))
  performance <- do.call(rbind, lapply(seq_len(nrow(grid)), function(g) {
    keep <- which(status$method == grid$method[[g]] &
      status$mechanism == grid$mechanism[[g]] &
      status$status == "selected")
    .fs_ademp_measures(sims, bench$results, status, keep, defs,
      grid$method[[g]], grid$mechanism[[g]])
  }))
  rownames(performance) <- NULL
  rownames(cells) <- NULL

  structure(
    list(aims = aims, data = data, estimands = estimands, methods = methods,
      cells = cells, performance = performance),
    class = "fs_ademp"
  )
}


#' Check the arguments of fs_ademp()
#' @noRd
#' @keywords internal
.check_fs_ademp_args <- function(bench, aims, sims, mechanism) {
  if (!inherits(bench, "fs_benchmark")) {
    stop(call. = FALSE, "`bench` must be an fs_benchmark.")
  }
  if (!is.character(aims) || !length(aims) || anyNA(aims)) {
    stop(call. = FALSE, "`aims` must be a character vector stating the aims.")
  }
  if (!is.list(sims) || !length(sims) ||
      !all(vapply(sims, inherits, logical(1L), "fs_sim"))) {
    stop(call. = FALSE, "`sims` must be an fs_sim or a list of them.")
  }
  if (length(sims) != max(bench$status$replicate)) {
    stop(call. = FALSE, "`sims` must hold the ", max(bench$status$replicate),
      " simulations the benchmark ran, in order; got ", length(sims), ".")
  }
  if (!is.null(mechanism) && (!is.character(mechanism) ||
      length(mechanism) != length(sims) || anyNA(mechanism))) {
    stop(call. = FALSE, "`mechanism` must be NULL or name the mechanism of ",
      "each simulation.")
  }
  invisible(TRUE)
}


#' Mechanism labels from the stored designs, seed and generator kind aside
#' @noRd
#' @keywords internal
.fs_ademp_mechanisms <- function(sims) {
  keys <- vapply(sims, function(s) {
    spec <- s$truth$spec
    spec <- spec[setdiff(names(spec), c("seed", "rng_kind"))]
    paste(deparse(spec), collapse = "")
  }, character(1L))
  paste0("M", match(keys, unique(keys)))
}


#' One row describing a mechanism: sizes, family and settings
#' @noRd
#' @keywords internal
.fs_ademp_mechanism_row <- function(sims, label) {
  first <- sims[[1L]]
  spec <- first$truth$spec
  spec <- spec[setdiff(names(spec), c("seed", "rng_kind", "n", "p"))]
  shown <- vapply(spec, function(v) {
    if (is.null(v)) "NULL" else paste(format(v), collapse = ",")
  }, character(1L))
  data.frame(
    mechanism = label,
    n_sims = length(sims),
    n = nrow(first$problem$x),
    p = ncol(first$problem$x),
    family = first$problem$family,
    groups = !is.null(first$problem$groups),
    design = paste0(names(shown), "=", shown, collapse = "; "),
    stringsAsFactors = FALSE
  )
}


#' One row describing a method: backend versions and tuning in force
#' @noRd
#' @keywords internal
.fs_ademp_method_row <- function(results, id) {
  prov <- NULL
  for (r in results) {
    if (!is.null(r$provenance$tuning) || !is.null(r$provenance$backend)) {
      prov <- r$provenance
      break
    }
  }
  backend <- prov$backend
  tuning <- prov$tuning
  data.frame(
    method = id,
    backend = if (length(backend)) {
      paste0(names(backend), " ", backend, collapse = ", ")
    } else {
      ""
    },
    tuning = if (length(tuning)) {
      paste0(names(tuning), "=", vapply(tuning, function(v) {
        paste(format(v), collapse = ",")
      }, character(1L)), collapse = "; ")
    } else {
      ""
    },
    stringsAsFactors = FALSE
  )
}


#' Monte Carlo SE of a mean over repetitions (Morris et al., Table 6)
#' @noRd
#' @keywords internal
.fs_mcse_mean <- function(v) {
  k <- length(v)
  if (k < 2L) {
    return(NA_real_)
  }
  sqrt(sum((v - mean(v))^2) / (k * (k - 1L)))
}


#' Monte Carlo SE of a proportion over repetitions (Morris et al., Table 6)
#' @noRd
#' @keywords internal
.fs_mcse_prop <- function(share, k) {
  if (k < 1L) {
    return(NA_real_)
  }
  sqrt(share * (1 - share) / k)
}


#' The measures of one method on one mechanism over its selected cells
#' @noRd
#' @keywords internal
.fs_ademp_measures <- function(sims, results, status, keep, defs, method,
                               mechanism) {
  row <- function(def, measure, v, proportion = FALSE) {
    k <- length(v)
    est <- if (k) mean(v) else NA_real_
    data.frame(
      method = method, mechanism = mechanism, truth_def = def,
      measure = measure, estimate = est,
      mcse = if (proportion) .fs_mcse_prop(est, k) else .fs_mcse_mean(v),
      n = k, stringsAsFactors = FALSE
    )
  }
  if (!length(keep)) {
    out <- lapply(defs, function(d) {
      rbind(row(d, "tpr", numeric(0L)), row(d, "fdr", numeric(0L)))
    })
    return(do.call(rbind, c(out, list(
      row(NA_character_, "exact_support", numeric(0L), TRUE),
      row(NA_character_, "model_size", numeric(0L))
    ))))
  }

  # Rates under each definition of a true positive ---------------------------
  picked <- lapply(results[keep], `[[`, "selected")
  sc <- fs_score(sims[status$replicate[keep]], picked, truth_def = defs,
    proxy_rule = "causal")$table
  by_def <- lapply(defs, function(d) {
    sub <- sc[sc$truth_def == d, , drop = FALSE]
    rbind(row(d, "tpr", sub$tpr[!is.na(sub$tpr)]),
      row(d, "fdr", sub$fdp[!is.na(sub$fdp)]))
  })

  # The exact support and the model size --------------------------------------
  exact <- vapply(seq_along(keep), function(i) {
    truth <- sims[[status$replicate[keep[[i]]]]]$truth
    chosen <- setdiff(picked[[i]], truth$weak)
    setequal(chosen, truth$support)
  }, logical(1L))
  size <- vapply(picked, length, integer(1L))
  do.call(rbind, c(by_def, list(
    row(NA_character_, "exact_support", as.numeric(exact), TRUE),
    row(NA_character_, "model_size", as.numeric(size))
  )))
}


#' @export
print.fs_ademp <- function(x, ...) {
  cat("<fs_ademp>\n")
  cat("Aims:\n", paste0("  ", x$aims, collapse = "\n"), "\n", sep = "")
  cat("Data-generating mechanisms:\n")
  print(x$data[, c("mechanism", "n_sims", "n", "p", "family", "groups")],
    row.names = FALSE)
  cat("Targets: the true support, under ",
    paste(unique(x$estimands$truth_def), collapse = ", "), "\n", sep = "")
  cat("Methods: ", paste(x$methods$method, collapse = ", "), "\n", sep = "")
  cat("Cells:\n")
  print(x$cells, row.names = FALSE)
  cat("Performance (estimate and Monte Carlo SE):\n")
  perf <- x$performance
  perf$estimate <- signif(perf$estimate, 3L)
  perf$mcse <- signif(perf$mcse, 2L)
  print(perf, row.names = FALSE)
  invisible(x)
}
