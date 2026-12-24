# fs_accept_transfer.R -- acceptance layer 3: whether a panel of selectors
# behaves on a clone as it does on the real data. Quantities observable
# without truth are computed for each selector on both, the selectors are
# ranked on each quantity, and the two rankings are compared by Kendall's
# tau. The threshold on the summary distance comes from random splits
# of the real data against each other, as for layers 1 and 2 (fs_accept.R).
#
# Sources, by quantity:
#   * Stability over half-samples: the estimator of Nogueira, Sechidis and
#     Brown (2018), Journal of Machine Learning Research 18, Definition 4,
#     as written in fs_stability() (fs_score.R).
#   * Pairwise agreement: the Jaccard index |s_i n s_j| / |s_i u s_j| of
#     Kalousis et al. (2005), as tabulated by Nogueira et al. (2018),
#     Appendix table of similarity measures. Two empty selections agree
#     fully (index 1).
#   * Decoy false discoveries: the decoys of fs_implant(mode = "decoys"),
#     row-permuted copies of the columns appended as known nulls.
#   * Rank comparison: the normalised Kendall distance K between two method
#     rankings of Stolte et al. (2025), PLOS ONE 20(6), e0322887,
#     doi:10.1371/journal.pone.0322887, section "Methods" (performance of
#     the simulation studies): the share of method pairs ordered
#     differently, ties broken at random. Here a pair tied on one side only
#     counts 1/2, the mean of that random break; a pair tied on both sides
#     is ordered alike and counts 0, so a side compared with itself has
#     K = 0. tau = 1 - 2 K.
#   * Cross-validated prediction deviance: the mean squared error of
#     prediction of a least-squares refit on the selected columns over
#     held-out folds, the Gaussian deviance per row. No source in the
#     package's literature defines it beyond that.

#' Acceptance layer 3: transfer of selector rankings from real data to a clone
#'
#' @description
#' Computes, for each selector of a panel, five quantities that are
#' observable on real data without knowing the truth, once on the real data
#' and once on the clone, and measures how far the selectors' rankings on
#' each quantity agree.
#'
#' @details
#' The quantities, one value per selector:
#'
#'   * `cv_deviance`: the mean squared error of prediction over `n_folds`
#'     held-out folds, each predicted from a least-squares refit on the
#'     columns the selector chose on the other folds (the intercept alone
#'     when it chose none);
#'   * `stability`: the stability of [fs_stability()] over the selections
#'     on `n_halves` random half-samples of the rows;
#'   * `model_size`: the number of columns selected on all the rows;
#'   * `agreement`: the mean Jaccard index between the selector's selection
#'     on all the rows and each other selector's;
#'   * `decoy_fd`: the number of decoys selected when as many decoy columns
#'     as real ones are appended by [fs_implant()] with `mode = "decoys"`.
#'
#' Folds, half-samples and decoys are drawn from `seed`, the same for every
#' selector, and the same for the real data and the clone when they have
#' the same number of rows. Every run keeps the problem's groups, random
#' slopes, relationship matrix and protected columns, cut to the rows in
#' use, and a protected column also enters each fold's refit. The decoys
#' have no random slopes of their own. A run that declines or fails leaves
#' the value missing, and the column `failed` counts such runs.
#'
#' For each quantity, Kendall's tau between the selectors' values on the
#' real data and on the clone is \eqn{1 - 2K}, with \eqn{K} the normalised
#' Kendall distance of Stolte et al. (2025): the share of pairs of
#' selectors ordered differently on the two sides, a pair tied on one side
#' only counting one half and a pair tied on both sides counting as ordered
#' alike. Selectors with a missing value on either side
#' are left out of that quantity, and tau is missing when fewer than three
#' remain or when every remaining value on one side is tied. The summary
#' distance is \eqn{d = 1 - \bar\tau}, the mean over the quantities with a
#' tau: 0 when every ranking transfers, about 1 when rankings on the clone
#' are unrelated to those on the real data, 2 when every one is reversed.
#'
#' With `n_null` above zero, the threshold for \eqn{d} is the \eqn{1 -
#' \alpha} quantile of \eqn{d} over `n_null` random splits of the real data
#' into two parts (by whole groups when it has groups) compared with each
#' other, as the thresholds of [fs_accept()] are. The parts are in the ratio
#' of the rows of the real data and the clone, and a clone with more rows than
#' the real data is first cut to a random subset of the same size, because
#' the rankings of selectors change with the number of rows. The parts hold
#' fewer rows than the two sides, so the threshold carries the noise of the
#' smaller samples. A clone given as observables has no known size, and the
#' parts are then halves.
#'
#' @param real The real data: an [fs_problem()] or an `fs_sim` with a
#'   Gaussian response, or the observables already computed for it by this
#'   function (its `observables$real`).
#' @param clone The clone, in the same form and with the same columns.
#' @param methods A list of [fs_method()] objects or registry identifiers,
#'   or a character vector of identifiers: the panel. At least three.
#' @param seed Integer seed for folds, half-samples, decoys and the
#'   selectors' runs. The caller's random-number state is put back.
#' @param n_halves Number of half-samples for `stability`. At least two.
#' @param n_folds Number of folds for `cv_deviance`. At least two.
#' @param level The level \eqn{\alpha} of the threshold.
#' @param n_null Number of splits of the real data for the threshold.
#'   Zero for no threshold.
#'
#' @returns An object of class `fs_transfer`: a list with `table` (one row
#'   per quantity: `observable`, `tau`, `n_methods`), `d`, `threshold` and
#'   `pass` (missing when `n_null` is zero), `null` (the draws of \eqn{d}
#'   over the splits), `observables` (a list with `real` and `clone`,
#'   each a data frame with one row per selector and quantity: `method`,
#'   `observable`, `value`, `failed`), `level` and `n_null`.
#'
#' @references
#' Nogueira, S., Sechidis, K. and Brown, G. (2018). On the stability of
#' feature selection algorithms. *Journal of Machine Learning Research*,
#' 18, 1--54. <https://jmlr.org/papers/v18/17-514.html>
#'
#' Stolte, M., Schreck, N., Slynko, A., Saadati, M., Benner, A.,
#' Rahnenführer, J. and Bommert, A. (2025). Simulation study to evaluate
#' when plasmode simulation is superior to parametric simulation in
#' comparing classification methods on high-dimensional data. *PLOS ONE*,
#' 20(6), e0322887. \doi{10.1371/journal.pone.0322887}
#'
#' @seealso [fs_accept()] for layers 1 and 2.
#'
#' @examples
#' \donttest{
#' real <- fs_design(n = 120L, p = 10L, n_true = 3L, r2 = 0.5, seed = 1L)
#' clone <- fs_design(n = 120L, p = 10L, n_true = 3L, r2 = 0.5, seed = 2L)
#' fs_transfer(real, clone, c("lasso", "forward_stepwise", "marginal_bh"),
#'   seed = 1L)
#' }
#'
#' @export
fs_transfer <- function(
  real,
  clone,
  methods,
  seed,
  n_halves = 4L,
  n_folds = 5L,
  level = 0.05,
  n_null = 0L
) {
  .check_fs_transfer_args(methods, seed, n_halves, n_folds, level, n_null)
  methods <- .fs_transfer_panel(methods)
  if (n_null > 0L && inherits(real, "data.frame")) {
    stop(call. = FALSE, "A threshold (`n_null` above zero) needs the real ",
      "data, not its observables.")
  }

  share <- 0.5
  if (n_null > 0L && !inherits(clone, "data.frame")) {
    clone <- .fs_transfer_problem(clone, "clone")
    n_real <- nrow(.fs_transfer_problem(real, "real")$x)
    if (nrow(clone$x) > n_real) {
      rows <- .fb_sel_with_seed(seed, .fs_accept_trim(
        list(x = matrix(seq_len(nrow(clone$x))), y = NULL,
          groups = clone$groups), n_real))$x[, 1L]
      clone <- .fs_transfer_rows(clone, rows)
    }
    share <- n_real / (n_real + nrow(clone$x))
  }

  # Observables on both sides -------------------------------------------------
  obs_real <- .fs_transfer_side(real, methods, seed, n_halves, n_folds)
  obs_clone <- .fs_transfer_side(clone, methods, seed, n_halves, n_folds)
  table <- .fs_transfer_tau(obs_real, obs_clone)
  d <- .fs_transfer_distance(table)

  # Threshold from splits of the real data ------------------------------------
  null <- numeric(0L)
  threshold <- NA_real_
  if (n_null > 0L) {
    null <- .fs_transfer_null(.fs_transfer_problem(real, "real"), methods,
      seed, n_null, n_halves, n_folds, share)
    threshold <- stats::quantile(null, probs = 1 - level, names = FALSE,
      type = 8L, na.rm = TRUE)
  }

  structure(
    list(table = table, d = d, threshold = threshold,
      pass = if (is.na(threshold)) NA else d <= threshold, null = null,
      observables = list(real = obs_real, clone = obs_clone),
      level = level, n_null = n_null),
    class = "fs_transfer"
  )
}


#' Check the arguments of fs_transfer()
#' @noRd
#' @keywords internal
.check_fs_transfer_args <- function(methods, seed, n_halves, n_folds, level,
                                    n_null) {
  if (missing(seed) || !.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be a single whole number.")
  }
  if (length(methods) < 3L ||
      !(is.character(methods) || is.list(methods))) {
    stop(call. = FALSE, "`methods` must name or hold at least three methods.")
  }
  if (!.fs_is_count(n_halves, 2L) || !.fs_is_count(n_folds, 2L)) {
    stop(call. = FALSE, "`n_halves` and `n_folds` must be whole numbers of ",
      "at least two.")
  }
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop(call. = FALSE, "`level` must be a number in (0, 1).")
  }
  if (!.fs_is_count(n_null, 0L)) {
    stop(call. = FALSE, "`n_null` must be a whole number from 0.")
  }
  invisible(TRUE)
}


#' The panel as a list of fs_method objects with unique ids
#' @noRd
#' @keywords internal
.fs_transfer_panel <- function(methods) {
  if (is.character(methods)) {
    methods <- as.list(methods)
  }
  methods <- lapply(methods, .fs_resolve_method)
  ids <- vapply(methods, `[[`, character(1L), "id")
  if (anyDuplicated(ids)) {
    stop(call. = FALSE, "Method ids must be unique in the panel.")
  }
  methods
}


#' A side given as data, or as observables already computed
#' @noRd
#' @keywords internal
.fs_transfer_side <- function(side, methods, seed, n_halves, n_folds) {
  if (is.data.frame(side) &&
      all(c("method", "observable", "value") %in% names(side))) {
    ids <- vapply(methods, `[[`, character(1L), "id")
    if (!setequal(unique(side$method), ids)) {
      stop(call. = FALSE, "Observables given for a side must be for the ",
        "same methods as the panel.")
    }
    return(side)
  }
  .fs_transfer_observables(.fs_transfer_problem(side, "side"), methods,
    seed, n_halves, n_folds)
}


#' An fs_problem with a Gaussian response from a problem or a simulation
#' @noRd
#' @keywords internal
.fs_transfer_problem <- function(side, what) {
  if (inherits(side, "fs_sim")) {
    side <- side$problem
  }
  if (!inherits(side, "fs_problem")) {
    stop(call. = FALSE, "`", what, "` must be an fs_problem, an fs_sim, or ",
      "observables computed by fs_transfer().")
  }
  if (side$family != "gaussian") {
    stop(call. = FALSE, "Layer 3 is written for a Gaussian response; the ",
      "response is ", side$family, ".")
  }
  side
}


#' The observables of each method on one problem
#'
#' One row per method and observable: `method`, `observable`, `value`,
#' `failed` (runs behind the value that declined or failed).
#' @noRd
#' @keywords internal
.fs_transfer_observables <- function(
  problem,
  methods,
  seed,
  n_halves = 4L,
  n_folds = 5L
) {
  problem <- .fs_transfer_problem(problem, "problem")
  methods <- .fs_transfer_panel(methods)
  n <- nrow(problem$x)
  p <- ncol(problem$x)
  ids <- vapply(methods, `[[`, character(1L), "id")

  # Folds, half-samples, decoys and run seeds, shared by every method ---------
  draws <- .fb_sel_with_seed(seed, list(
    folds = sample(rep_len(seq_len(n_folds), n)),
    halves = lapply(seq_len(n_halves), function(h) {
      sort(sample.int(n, n %/% 2L))
    }),
    decoy_seed = sample.int(.Machine$integer.max, 1L),
    run_seeds = sample.int(.Machine$integer.max, 2L + n_halves + n_folds)
  ))
  decoys <- fs_implant(problem$x, problem$y, mode = "decoys",
    n_decoys = p, seed = draws$decoy_seed)$problem
  decoyed <- fs_problem(problem$y, decoys$x, family = problem$family,
    groups = problem$groups, block = decoys$meta$block,
    slopes = problem$slopes, relmat = .fs_relmat(problem),
    protect = problem$protect)
  # A run that declines or fails returns NULL and is counted in `failed`.
  run <- function(prob, method, k) {
    out <- tryCatch(
      suppressWarnings(fs_select(prob, method, seed = draws$run_seeds[[k]])),
      error = function(e) NULL
    )
    if (is.null(out) || !identical(out$status, "selected")) {
      return(NULL)
    }
    out$selected
  }

  # Each method on all rows, halves, folds and decoys -------------------------
  per_method <- lapply(methods, function(m) {
    full <- run(problem, m, 1L)
    halves <- lapply(seq_len(n_halves), function(h) {
      run(.fs_transfer_rows(problem, draws$halves[[h]]), m, 2L + h)
    })
    sse <- vapply(seq_len(n_folds), function(f) {
      test <- which(draws$folds == f)
      train <- .fs_transfer_rows(problem, setdiff(seq_len(n), test))
      sel <- run(train, m, 2L + n_halves + f)
      if (is.null(sel)) {
        return(NA_real_)
      }
      .fs_transfer_sse(train, problem, test, sel)
    }, numeric(1L))
    decoy_sel <- run(decoyed, m, 2L)
    ok_halves <- !vapply(halves, is.null, logical(1L))
    list(
      full = full,
      values = c(
        cv_deviance = if (anyNA(sse)) NA_real_ else sum(sse) / n,
        stability = if (sum(ok_halves) >= 2L) {
          fs_stability(halves[ok_halves], p)
        } else {
          NA_real_
        },
        model_size = if (is.null(full)) NA_real_ else length(full),
        decoy_fd = if (is.null(decoy_sel)) NA_real_ else sum(decoy_sel > p)
      ),
      failed = c(cv_deviance = sum(is.na(sse)),
        stability = sum(!ok_halves), model_size = as.integer(is.null(full)),
        decoy_fd = as.integer(is.null(decoy_sel)))
    )
  })

  # Agreement with the other methods ------------------------------------------
  agreement <- vapply(seq_along(methods), function(i) {
    mine <- per_method[[i]]$full
    others <- per_method[-i]
    others <- others[!vapply(others, function(o) is.null(o$full), logical(1L))]
    if (is.null(mine) || !length(others)) {
      return(NA_real_)
    }
    mean(vapply(others, function(o) .fs_jaccard(mine, o$full), numeric(1L)))
  }, numeric(1L))

  rows <- lapply(seq_along(methods), function(i) {
    v <- c(per_method[[i]]$values, agreement = agreement[[i]])
    f <- c(per_method[[i]]$failed,
      agreement = per_method[[i]]$failed[["model_size"]])
    keys <- c("cv_deviance", "stability", "model_size", "agreement",
      "decoy_fd")
    data.frame(method = ids[[i]], observable = keys, value = unname(v[keys]),
      failed = as.integer(unname(f[keys])), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


#' A problem restricted to some rows, by index, with its random structures
#' and protected columns
#' @noRd
#' @keywords internal
.fs_transfer_rows <- function(problem, rows) {
  groups <- problem$groups
  if (!is.null(groups)) {
    groups <- droplevels(groups[rows])
  }
  fs_problem(problem$y[rows], problem$x[rows, , drop = FALSE],
    family = problem$family, groups = groups, block = problem$meta$block,
    slopes = problem$slopes,
    relmat = .fs_relmat(problem)[rows, rows, drop = FALSE],
    protect = problem$protect[rows, , drop = FALSE])
}


#' Squared prediction error on held-out rows of a least-squares refit
#' @noRd
#' @keywords internal
.fs_transfer_sse <- function(train, problem, test, sel) {
  design <- cbind(1, train$protect, train$x[, sel, drop = FALSE])
  coef <- stats::lm.fit(design, train$y)$coefficients
  coef[is.na(coef)] <- 0
  pred <- drop(cbind(1, problem$protect[test, , drop = FALSE],
    problem$x[test, sel, drop = FALSE]) %*% coef)
  sum((problem$y[test] - pred)^2)
}


#' Jaccard index of two selections; two empty selections agree fully
#' @noRd
#' @keywords internal
.fs_jaccard <- function(a, b) {
  union <- length(union(a, b))
  if (union == 0L) {
    return(1)
  }
  length(intersect(a, b)) / union
}


#' Kendall's tau as 1 - 2K, a tie on one side only counting one half
#' @noRd
#' @keywords internal
.fs_kendall_tau <- function(u, v) {
  m <- length(u)
  if (m < 3L) {
    return(NA_real_)
  }
  pairs <- utils::combn(m, 2L)
  su <- sign(u[pairs[1L, ]] - u[pairs[2L, ]])
  sv <- sign(v[pairs[1L, ]] - v[pairs[2L, ]])
  if (all(su == 0) || all(sv == 0)) {
    return(NA_real_)
  }
  discordant <- sum(su * sv < 0) + 0.5 * sum(xor(su == 0, sv == 0))
  1 - 2 * discordant / ncol(pairs)
}


#' Tau per observable between two sides' observables
#' @noRd
#' @keywords internal
.fs_transfer_tau <- function(obs_real, obs_clone) {
  keys <- unique(obs_real$observable)
  rows <- lapply(keys, function(k) {
    a <- obs_real[obs_real$observable == k, c("method", "value")]
    b <- obs_clone[obs_clone$observable == k, c("method", "value")]
    both <- merge(a, b, by = "method", suffixes = c("_real", "_clone"))
    both <- both[!is.na(both$value_real) & !is.na(both$value_clone), ,
      drop = FALSE]
    data.frame(observable = k,
      tau = .fs_kendall_tau(both$value_real, both$value_clone),
      n_methods = nrow(both), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}


#' The summary distance d = 1 - mean tau over the observables with a tau
#' @noRd
#' @keywords internal
.fs_transfer_distance <- function(table) {
  tau <- table$tau[!is.na(table$tau)]
  if (!length(tau)) {
    return(NA_real_)
  }
  1 - mean(tau)
}


#' Draws of d between random parts of the real data, the first with `share`
#' of its units
#' @noRd
#' @keywords internal
.fs_transfer_null <- function(
  real,
  methods,
  seed,
  n_null,
  n_halves = 4L,
  n_folds = 5L,
  share = 0.5
) {
  side <- list(x = real$x, y = real$y, groups = real$groups)
  draws <- .fb_sel_with_seed(seed, lapply(seq_len(n_null), function(b) {
    list(half = .fs_accept_half(side, share),
      seed = sample.int(.Machine$integer.max, 1L))
  }))
  vapply(draws, function(dr) {
    a <- .fs_transfer_rows(real, which(dr$half))
    b <- .fs_transfer_rows(real, which(!dr$half))
    obs_a <- .fs_transfer_observables(a, methods, dr$seed, n_halves, n_folds)
    obs_b <- .fs_transfer_observables(b, methods, dr$seed, n_halves, n_folds)
    .fs_transfer_distance(.fs_transfer_tau(obs_a, obs_b))
  }, numeric(1L))
}


#' @export
print.fs_transfer <- function(x, ...) {
  cat("<fs_transfer> d = ", format(signif(x$d, 3L)), sep = "")
  if (!is.na(x$threshold)) {
    cat(", threshold ", format(signif(x$threshold, 3L)), " at level ",
      format(x$level), " (", x$n_null, " splits): ",
      if (isTRUE(x$pass)) "pass" else "fail", sep = "")
  }
  cat("\n")
  tab <- x$table
  tab$tau <- signif(tab$tau, 3L)
  print(tab, row.names = FALSE)
  invisible(x)
}
