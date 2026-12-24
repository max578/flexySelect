# fs_score.R -- score selections against the truth of simulated problems.
#
# fs_score() compares what a selector chose with the truth of an fs_sim
# under one or more stated definitions of a true positive, and summarises
# replicates with Monte Carlo standard errors (Morris, White and Crowther
# 2019). fs_stability() is the stability estimator of Nogueira, Sechidis and
# Brown (2018), Definition 4.

#' Score selections against a known truth
#'
#' @description
#' Counts true and false positives of a selection under a stated definition
#' of a true positive, with rates, ranking and effect metrics, and summarises
#' replicate simulations with Monte Carlo standard errors.
#'
#' @details
#' **Definitions of a true positive.** Each true predictor has a
#' neighbourhood: itself (`"exact"`), the columns within `window` positions
#' of it (`"window"`), the columns whose absolute sample correlation with it
#' is at least `threshold` (`"correlation"`), or the columns of its block
#' (`"cluster"`). A selected column is a true positive when it lies in the
#' neighbourhood of some true predictor, and a true predictor is found when
#' its neighbourhood holds a selected column. The true-positive rate is the
#' share of true predictors found. The false-discovery proportion is the
#' share of selected columns that are not true positives, and is 0 when
#' nothing is selected. Wider definitions forgive a selector that picks a
#' correlated neighbour, and reporting several shows how much of a score
#' rests on that forgiveness. When `truth_def` is `NULL`, `"exact"` is reported,
#' with `"correlation"` added when the design's predictors are correlated.
#'
#' Columns of a weak tail (see [fs_design()]) are left out of every count:
#' selecting one is neither a true nor a false positive. A weak tail covers
#' every column after the support, so no column is left that could be a false
#' positive, and `fdp`, `precision`, `f1` and `mcc` are missing. The original
#' columns in the mode `"decoys"` of [fs_implant()] are left out in the same
#' way, so there `n_selected` and `fp` both count the decoys selected, `fdp`
#' is 1 when any decoy is selected and 0 otherwise, and its mean over
#' replicates is the probability of selecting at least one decoy.
#'
#' **Interacting pairs.** Under `heredity = "none"` both members of a pair,
#' and under `"weak"` one of them, are outside the support although the
#' outcome depends on them through the pair's term. The support holds main
#' effects only, so selecting such a member counts as a false positive in
#' `fp`, `fdp` and `precision`. `member_tpr` and `pair_tpr` give the credit
#' for finding a pair.
#'
#' **A hidden confounder.** When [fs_implant()] planted a confounder U, its
#' proxies are columns with no effect of their own that are associated
#' with the outcome through U. `proxy_rule` states how a selected proxy
#' counts: under `"causal"` it is a false positive, whatever its correlation
#' with a true predictor; under `"predictive"` U
#' is one more true predictor, found when any proxy is selected, and every
#' selected proxy is a true positive; under `"excluded"` the proxies are
#' left out of every count, as a weak tail is. The table then has one row
#' per definition and rule, with the column `proxy_rule`, and `proxy_rate`,
#' the share of selected columns that are proxies (0 when nothing is
#' selected). The gap between the causal and the predictive rows is how far
#' a selector is right for prediction and wrong for explanation. Without a
#' confounder in any simulation, neither column appears.
#'
#' **Metrics.** The counts are `n_selected`, `tp`, `fp` and `fn` (true
#' predictors not found). The rates are `tpr`, `fdp`, `precision` (missing
#' when nothing is selected) and `f1`. When nothing is selected although
#' true predictors exist, `f1` is 0. Without a true predictor `tpr` and `f1`
#' are missing. The Matthews correlation `mcc` is
#' given under `"exact"` only, since the other definitions do not partition
#' the columns. It is 0 when nothing or everything is selected, the limit of
#' its formula there, and missing when the columns scored are all true
#' or all false. With `scores`, the
#' average precision `auprc` of the ranking against the exact support, and
#' with `score_type = "probability"` the Brier score `brier`. With
#' `estimates`, `l2_error`, the squared distance to the true main effects on
#' the linear-predictor scale, over the columns with a linear effect (shaped
#' columns have no single coefficient). `nonlinear_tpr` is the share of
#' shaped true columns found, missing when none was planted. With
#' interacting pairs in the truth,
#' `member_tpr`, the share of true pairs whose two members are both
#' selected. With `pairs` as well, `pair_tpr` and `pair_fdp` score the
#' selected pairs.
#' `auprc`, `brier` and `l2_error` do not depend on `truth_def` and are
#' reported under `"exact"` only. They do not depend on `proxy_rule` either:
#' a proxy counts as a column that is not true.
#'
#' **By causal role.** With `by = "role"`, each simulation must be drawn
#' from a regime (see [fs_regime()] and [fs_plant()]), and the selection is
#' scored against the causal role of each candidate control instead of the
#' truth's support. For each label set (`"disjunctive"` and `"hahn"`) and
#' role, `kept` is the share of that role's columns the selection holds.
#' Beside it, for each replicate, `fdp` is the nominal false-discovery
#' proportion against `truth$support` (the controls with an edge into the
#' outcome), and `harmful` is the number of selected columns whose role is
#' dropped under the label set. A knockoff or stability selection can
#' control the first while scoring badly on the second, since a collider or
#' mediator depends on the outcome given the others. The cost of each
#' replicate's choice is exact: `bias` is the population bias of the
#' treatment's coefficient when the selected set is adjusted for, and
#' `var_ratio` its asymptotic variance over that of the optimal valid set
#' (see [fs_adjustment()]), `NA` when the regime has none or its more than
#' ten controls keep it from being determined. A selected
#' instrument shows as a `var_ratio` above 1 with no bias when every
#' confounder is observed, and as bias when one is hidden. The result is an
#' `fs_role_score`: `table` holds one row per replicate, label set and role,
#' `errors` one row per replicate and label set, `cost` one row per
#' replicate, and `summary` the mean, Monte Carlo SE and count of each, as
#' below.
#'
#' **Replicates.** Given lists, each simulation is scored with its own
#' selection. The summary holds, for every definition and metric, the mean
#' over the replicates where it is defined, its Monte Carlo standard error
#' (the standard deviation over those replicates divided by the square root
#' of their number) and that number.
#'
#' @param sim An `fs_sim` from [fs_design()], or a list of them.
#' @param selected The selected columns of one simulation, as indices, names,
#'   a logical vector over the columns, or the result of [fs_select()]. A
#'   list of these when `sim` is a list. A result that declined or failed
#'   holds no selection and is refused. Its element `selected` is empty, and
#'   given alone it is scored as an empty selection.
#' @param scores Optional numeric score per column, larger meaning more
#'   likely to be true. A list when `sim` is a list.
#' @param score_type `"ranking"` or `"probability"` (scores in \[0, 1\]).
#' @param estimates Optional estimated main effects, one per column, on the
#'   linear-predictor scale. A list when `sim` is a list.
#' @param pairs Optional two-column matrix of selected pairs, as indices or
#'   names. A list when `sim` is a list.
#' @param truth_def One or more of `"exact"`, `"window"`, `"correlation"`
#'   and `"cluster"`, or `NULL` for the default described in Details.
#' @param window Distance in columns for `"window"`.
#' @param threshold Absolute correlation for `"correlation"`.
#' @param proxy_rule One or more of `"causal"`, `"predictive"` and
#'   `"excluded"`, used when a simulation holds a hidden confounder.
#' @param by `"truth"` to score against the truth's support, or `"role"` to
#'   score against the causal roles of a regime.
#'
#' @returns An object of class `fs_score`: a list with `table`, one row per
#'   replicate and definition with the metrics as columns, and `summary`,
#'   one row per definition and metric with `mean`, `mcse` and `n`. With
#'   `by = "role"`, an `fs_role_score` as described in Details.
#'
#' @references
#' Morris, T. P., White, I. R. and Crowther, M. J. (2019). Using simulation
#' studies to evaluate statistical methods. *Statistics in Medicine*, 38(11),
#' 2074--2102. \doi{10.1002/sim.8086}
#'
#' @seealso [fs_design()] for the simulations, [fs_stability()] for the
#'   agreement of selections across resamples.
#'
#' @examples
#' sim <- fs_design(n = 200L, p = 30L, predictors = "block", rho = 0.6,
#'   n_true = 3L, r2 = 0.5, seed = 1L)
#' fit <- stats::lm(sim$problem$y ~ sim$problem$x)
#' pval <- summary(fit)$coefficients[-1L, 4L]
#' fs_score(sim, which(pval < 0.01), scores = -log(pval))
#'
#' @export
fs_score <- function(
  sim,
  selected,
  scores = NULL,
  score_type = c("ranking", "probability"),
  estimates = NULL,
  pairs = NULL,
  truth_def = NULL,
  window = 1L,
  threshold = 0.5,
  proxy_rule = c("causal", "predictive"),
  by = c("truth", "role")
) {
  score_type <- match.arg(score_type)
  by <- match.arg(by)
  if (inherits(sim, "fs_sim")) {
    sim <- list(sim)
    selected <- list(selected)
    scores <- list(scores)
    estimates <- list(estimates)
    pairs <- list(pairs)
  }
  .check_fs_score_inputs(sim, selected, scores, estimates, pairs)
  selected <- .fs_result_columns(selected)
  if (by == "role") {
    return(.fs_score_roles(sim, selected))
  }
  .check_fs_score_def(truth_def, window, threshold)
  rules_known <- c("causal", "predictive", "excluded")
  if (!is.character(proxy_rule) || !length(proxy_rule) ||
      anyNA(proxy_rule) || !all(proxy_rule %in% rules_known)) {
    stop(call. = FALSE, "`proxy_rule` must hold values from \"causal\", ",
      "\"predictive\" and \"excluded\".")
  }
  any_confounder <- any(vapply(sim, function(s) {
    !is.null(s$truth$confounder)
  }, logical(1L)))
  rows <- lapply(seq_along(sim), function(r) {
    defs <- unique(truth_def) %||% .fs_default_defs(sim[[r]])
    one <- .fs_score_one(sim[[r]], selected[[r]], scores[[r]], score_type,
      estimates[[r]], pairs[[r]], defs, window, threshold,
      if (any_confounder) unique(proxy_rule) else NULL)
    cbind(replicate = r, one)
  })
  table <- do.call(rbind, rows)
  rownames(table) <- NULL
  structure(
    list(table = table, summary = .fs_score_summary(table)),
    class = "fs_score"
  )
}


#' Stability of selections across resamples
#'
#' @description
#' The stability estimator of Nogueira, Sechidis and Brown (2018), which is
#' 1 when every resample selects the same columns and near 0 for selections
#' no more alike than random sets of the same sizes.
#'
#' @details
#' With \eqn{M} selections over \eqn{d} columns, \eqn{\hat p_f} the share of
#' selections holding column \eqn{f}, \eqn{s^2_f = M / (M - 1) \hat p_f (1 -
#' \hat p_f)} and \eqn{\bar k} the mean selection size, the estimate is
#' \deqn{\hat\Phi = 1 - \frac{d^{-1} \sum_f s^2_f}{(\bar k / d)(1 - \bar k /
#' d)}.} It is missing when every selection is empty or every selection
#' holds every column.
#'
#' @param selected A list of at least two selections, each as column indices
#'   or a logical vector of length `p`.
#' @param p Number of candidate columns.
#'
#' @returns A single number.
#'
#' @references
#' Nogueira, S., Sechidis, K. and Brown, G. (2018). On the stability of
#' feature selection algorithms. *Journal of Machine Learning Research*,
#' 18, 1--54. <https://jmlr.org/papers/v18/17-514.html>
#'
#' @examples
#' fs_stability(list(c(1, 2, 3), c(1, 2, 4), c(1, 2, 3)), p = 10L)
#'
#' @export
fs_stability <- function(selected, p) {
  if (!is.list(selected) || length(selected) < 2L) {
    stop(call. = FALSE, "`selected` must be a list of at least two ",
      "selections.")
  }
  if (!.fs_is_count(p, 1L)) {
    stop(call. = FALSE, "`p` must be a positive whole number.")
  }
  z <- vapply(selected, function(s) {
    if (is.logical(s)) {
      if (length(s) != p) {
        stop(call. = FALSE, "A logical selection must have length `p`.")
      }
      return(s)
    }
    if (any(!s %in% seq_len(p))) {
      stop(call. = FALSE, "Selections must hold column indices from 1 to `p`.")
    }
    seq_len(p) %in% s
  }, logical(p))
  m <- ncol(z)
  share <- rowMeans(z)
  k_bar <- sum(z) / m
  null_var <- (k_bar / p) * (1 - k_bar / p)
  if (!(null_var > 0)) {
    return(NA_real_)
  }
  1 - mean(m / (m - 1) * share * (1 - share)) / null_var
}


#' @export
print.fs_score <- function(x, ...) {
  n_rep <- length(unique(x$table$replicate))
  cat("<fs_score> ", n_rep, if (n_rep == 1L) " replicate" else " replicates",
    "\n", sep = "")
  shown <- x$summary[x$summary$metric %in%
    c("tpr", "fdp", "f1", "mcc", "auprc"), ]
  shown$mean <- signif(shown$mean, 3L)
  shown$mcse <- signif(shown$mcse, 2L)
  print(shown, row.names = FALSE)
  invisible(x)
}


# Argument checks ------------------------------------------------------------

#' Check that the per-replicate inputs line up with the simulations
#' @noRd
#' @keywords internal
.check_fs_score_inputs <- function(sim, selected, scores, estimates, pairs) {
  if (!is.list(sim) || !length(sim) ||
      !all(vapply(sim, inherits, logical(1L), what = "fs_sim"))) {
    stop(call. = FALSE, "`sim` must be an fs_sim or a list of them.")
  }
  same_length <- function(v) is.null(v) || (is.list(v) &&
    length(v) == length(sim))
  if (!is.list(selected) || length(selected) != length(sim)) {
    stop(call. = FALSE, "`selected` must hold one selection per simulation.")
  }
  if (!same_length(scores) || !same_length(estimates) ||
      !same_length(pairs)) {
    stop(call. = FALSE, "`scores`, `estimates` and `pairs` must be NULL or ",
      "hold one entry per simulation.")
  }
  invisible(TRUE)
}


#' Take the selection out of each fs_result; refuse one that holds none
#' @noRd
#' @keywords internal
.fs_result_columns <- function(selected) {
  for (r in seq_along(selected)) {
    res <- selected[[r]]
    if (!inherits(res, "fs_result")) next
    if (!identical(res$status, "selected")) {
      stop(call. = FALSE, "fs_score(): `selected` holds a result with ",
        "status \"", res$status, "\"",
        if (length(selected) > 1L) paste0(" for replicate ", r), ". A method ",
        "that declined or failed made no selection to score. Leave the ",
        "replicate out, and report how many were left out.")
    }
    selected[[r]] <- res$selected
  }
  selected
}


#' Check the definitions of a true positive and their settings
#' @noRd
#' @keywords internal
.check_fs_score_def <- function(truth_def, window, threshold) {
  known <- c("exact", "window", "correlation", "cluster")
  if (!is.null(truth_def) && (!is.character(truth_def) ||
      !length(truth_def) || !all(truth_def %in% known))) {
    stop(call. = FALSE, "`truth_def` must be NULL or hold values from ",
      paste0("\"", known, "\"", collapse = ", "), ".")
  }
  if (!.fs_is_count(window, 0L)) {
    stop(call. = FALSE, "`window` must be a whole number from 0.")
  }
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      is.na(threshold) || threshold <= 0 || threshold > 1) {
    stop(call. = FALSE, "`threshold` must be a number in (0, 1].")
  }
  invisible(TRUE)
}


# Scoring ------------------------------------------------------------------

#' Definitions reported when the caller names none
#' @noRd
#' @keywords internal
.fs_default_defs <- function(sim) {
  law <- sim$truth$spec$predictors
  if (is.null(law) || law == "independent") {
    return("exact")
  }
  c("exact", "correlation")
}


#' Column indices of a selection given as indices, names or a logical vector
#' @noRd
#' @keywords internal
.fs_as_columns <- function(selected, names) {
  p <- length(names)
  if (is.null(selected)) {
    return(integer(0L))
  }
  if (is.logical(selected)) {
    if (length(selected) != p || anyNA(selected)) {
      stop(call. = FALSE, "A logical selection must have one value per ",
        "column.")
    }
    return(which(selected))
  }
  idx <- if (is.character(selected)) match(selected, names) else selected
  if (!is.numeric(idx) || anyNA(idx) || any(!idx %in% seq_len(p))) {
    stop(call. = FALSE, "The selection names columns that are not columns ",
      "of the problem.")
  }
  sort(unique(as.integer(idx)))
}


#' Score one simulation, with one row per definition
#' @noRd
#' @keywords internal
.fs_score_one <- function(
  sim,
  selected,
  scores,
  score_type,
  estimates,
  pairs,
  defs,
  window,
  threshold,
  rules = NULL
) {
  problem <- sim$problem
  truth <- sim$truth
  names <- colnames(problem$x)
  p <- length(names)
  keep <- setdiff(seq_len(p), truth$weak)
  picked <- intersect(.fs_as_columns(selected, names), keep)
  true_set <- truth$support
  shaped <- truth$shapes$j
  proxies <- truth$confounder$proxies
  # Behind a weak tail no column is left that could be a false positive.
  no_null <- length(truth$weak) > 0L && !length(setdiff(keep, true_set))

  rows <- lapply(defs, function(def) {
    near <- .fs_neighbourhood(problem, true_set, def, window, threshold)
    shaped_found <- function(near) {
      if (!length(shaped)) {
        return(NA_real_)
      }
      mean(colSums(near[picked, match(shaped, true_set), drop = FALSE]) > 0)
    }
    if (is.null(rules)) {
      counts <- .fs_counts(near, picked, length(true_set), length(keep),
        def == "exact")
      if (no_null) {
        counts[c("fdp", "precision", "f1")] <- NA_real_
      }
      return(data.frame(truth_def = def, counts,
        nonlinear_tpr = shaped_found(near), stringsAsFactors = FALSE))
    }
    proxy_rate <- if (is.null(proxies)) {
      NA_real_
    } else {
      sum(picked %in% proxies) / max(length(picked), 1L)
    }
    # A proxy near a true predictor does not stand in for it, except where
    # the rule counts proxies as true.
    near_own <- near
    near_own[proxies, ] <- FALSE
    by_rule <- lapply(rules, function(rule) {
      if (is.null(proxies) || rule == "causal") {
        counts <- .fs_counts(near_own, picked, length(true_set),
          length(keep), def == "exact")
      } else if (rule == "predictive") {
        # U is one more true predictor whose neighbourhood is its proxies.
        near_u <- cbind(near, seq_len(p) %in% proxies)
        counts <- .fs_counts(near_u, picked, length(true_set) + 1L,
          length(keep), FALSE)
      } else {
        counts <- .fs_counts(near, setdiff(picked, proxies),
          length(true_set), length(setdiff(keep, proxies)), def == "exact")
      }
      # The last two rules leave no proxy that could be false.
      if (no_null || (!is.null(proxies) && rule != "causal" &&
                        !length(setdiff(keep, c(true_set, proxies))))) {
        counts[c("fdp", "precision", "f1")] <- NA_real_
      }
      data.frame(truth_def = def, proxy_rule = rule, counts,
        nonlinear_tpr = shaped_found(
          if (rule == "predictive") near else near_own),
        proxy_rate = proxy_rate, stringsAsFactors = FALSE)
    })
    do.call(rbind, by_rule)
  })
  out <- do.call(rbind, rows)
  chosen <- picked

  exact_row <- out$truth_def == "exact"
  out$auprc <- NA_real_
  out$brier <- NA_real_
  out$l2_error <- NA_real_
  if (!is.null(scores)) {
    sc <- .fs_check_scores(scores, p, score_type)
    label <- keep %in% true_set
    out$auprc[exact_row] <- .fs_average_precision(sc[keep], label)
    if (score_type == "probability") {
      out$brier[exact_row] <- mean((sc[keep] - label)^2)
    }
  }
  if (!is.null(estimates)) {
    if (!is.numeric(estimates) || length(estimates) != p ||
        anyNA(estimates)) {
      stop(call. = FALSE, "`estimates` must hold one number per column.")
    }
    linear <- setdiff(seq_len(p), shaped)
    out$l2_error[exact_row] <- sum((estimates[linear] - truth$beta[linear])^2)
  }
  cbind(out, .fs_pair_scores(truth$pairs, chosen, pairs, names))
}


#' Neighbourhoods of the true predictors: a p by s logical matrix
#' @noRd
#' @keywords internal
.fs_neighbourhood <- function(problem, true_set, def, window, threshold) {
  p <- ncol(problem$x)
  cols <- seq_len(p)
  if (!length(true_set)) {
    return(matrix(FALSE, nrow = p, ncol = 0L))
  }
  near <- switch(def,
    exact = outer(cols, true_set, `==`),
    window = abs(outer(cols, true_set, `-`)) <= window,
    cluster = outer(problem$meta$block, problem$meta$block[true_set], `==`),
    correlation = {
      r <- suppressWarnings(stats::cor(problem$x,
        problem$x[, true_set, drop = FALSE]))
      r <- abs(r) >= threshold
      r[is.na(r)] <- FALSE
      r | outer(cols, true_set, `==`)
    }
  )
  matrix(near, nrow = p)
}


#' Counts and rates from neighbourhoods and a selection
#' @noRd
#' @keywords internal
.fs_counts <- function(near, chosen, n_true, n_keep, exact) {
  hit <- near[chosen, , drop = FALSE]
  n_sel <- length(chosen)
  tp <- sum(rowSums(hit) > 0)
  fp <- n_sel - tp
  found <- sum(colSums(hit) > 0)
  fn <- n_true - found
  tpr <- if (n_true > 0L) found / n_true else NA_real_
  precision <- if (n_sel > 0L) tp / n_sel else NA_real_
  f1 <- if (is.na(tpr)) {
    NA_real_
  } else if (tpr == 0) {
    0
  } else {
    2 * tpr * precision / (tpr + precision)
  }
  mcc <- NA_real_
  if (exact) {
    tn <- n_keep - tp - fp - fn
    denom <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if (denom > 0) {
      mcc <- (as.numeric(tp) * tn - as.numeric(fp) * fn) / denom
    } else if (n_true > 0L && n_true < n_keep) {
      mcc <- 0
    }
  }
  data.frame(
    n_selected = n_sel, tp = as.integer(tp), fp = as.integer(fp),
    fn = as.integer(fn), tpr = tpr, fdp = fp / max(n_sel, 1L),
    precision = precision, f1 = f1, mcc = mcc
  )
}


#' Check a score vector and return it
#' @noRd
#' @keywords internal
.fs_check_scores <- function(scores, p, score_type) {
  if (!is.numeric(scores) || length(scores) != p || anyNA(scores)) {
    stop(call. = FALSE, "`scores` must hold one number per column.")
  }
  if (score_type == "probability" && any(scores < 0 | scores > 1)) {
    stop(call. = FALSE, "Probability scores must lie between 0 and 1.")
  }
  scores
}


#' Average precision of a ranking, tied scores entering together
#' @noRd
#' @keywords internal
.fs_average_precision <- function(scores, label) {
  n_pos <- sum(label)
  if (n_pos == 0L) {
    return(NA_real_)
  }
  by_score <- order(scores, decreasing = TRUE)
  sorted <- scores[by_score]
  # The last column of each run of tied scores.
  n_in <- which(c(sorted[-1L] != sorted[-length(sorted)], TRUE))
  tp <- cumsum(label[by_score])[n_in]
  gain <- diff(c(0, tp)) / n_pos
  sum(gain * tp / n_in)
}


#' Pair metrics: members selected, and selected pairs against true pairs
#' @noRd
#' @keywords internal
.fs_pair_scores <- function(true_pairs, chosen, pairs, names) {
  out <- data.frame(member_tpr = NA_real_, pair_tpr = NA_real_,
    pair_fdp = NA_real_)
  n_true <- NROW(true_pairs)
  key <- function(a, b) paste(pmin(a, b), pmax(a, b))
  if (n_true > 0L) {
    out$member_tpr <- mean(true_pairs$j %in% chosen &
      true_pairs$k %in% chosen)
  }
  if (!is.null(pairs)) {
    if (!is.matrix(pairs) || ncol(pairs) != 2L) {
      stop(call. = FALSE, "`pairs` must be a two-column matrix.")
    }
    if (!nrow(pairs)) {
      # An empty matrix is logical unless its type is given.
      storage.mode(pairs) <- "integer"
    }
    a <- .fs_as_pair_columns(pairs[, 1L], names)
    b <- .fs_as_pair_columns(pairs[, 2L], names)
    picked <- unique(key(a, b))
    truth_keys <- key(true_pairs$j, true_pairs$k)
    if (n_true > 0L) {
      out$pair_tpr <- mean(truth_keys %in% picked)
    }
    out$pair_fdp <- if (length(picked)) {
      mean(!picked %in% truth_keys)
    } else {
      0
    }
  }
  out
}


#' Column indices of one side of a pair matrix, keeping order and repeats
#' @noRd
#' @keywords internal
.fs_as_pair_columns <- function(v, names) {
  idx <- if (is.character(v)) match(v, names) else v
  if (!is.numeric(idx) || anyNA(idx) || any(!idx %in% seq_along(names))) {
    stop(call. = FALSE, "`pairs` names columns that are not columns of the ",
      "problem.")
  }
  as.integer(idx)
}


#' Mean, Monte Carlo standard error and count per definition and metric
#' @noRd
#' @keywords internal
.fs_score_summary <- function(table) {
  keys <- intersect(c("truth_def", "proxy_rule"), names(table))
  metrics <- setdiff(names(table), c("replicate", keys))
  blocks <- unique(table[, keys, drop = FALSE])
  rows <- lapply(seq_len(nrow(blocks)), function(b) {
    in_block <- Reduce(`&`, lapply(keys, function(k) {
      table[[k]] == blocks[[k]][b]
    }))
    sub <- table[in_block, , drop = FALSE]
    do.call(rbind, lapply(metrics, function(m) {
      v <- sub[[m]][!is.na(sub[[m]])]
      k <- length(v)
      data.frame(
        blocks[b, , drop = FALSE], metric = m,
        mean = if (k) mean(v) else NA_real_,
        mcse = if (k > 1L) stats::sd(v) / sqrt(k) else NA_real_,
        n = k, stringsAsFactors = FALSE, row.names = NULL
      )
    }))
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


# Scoring by causal role -----------------------------------------------------

#' Score selections against the causal roles of regime draws
#' @noRd
#' @keywords internal
.fs_score_roles <- function(sim, selected) {
  from_regime <- vapply(sim, function(s) {
    !is.null(s$truth$causal$roles)
  }, logical(1L))
  if (!all(from_regime)) {
    stop(call. = FALSE, "fs_score(): `by = \"role\"` needs simulations ",
      "drawn from a regime with fs_plant(regime = ).")
  }
  label_sets <- c("disjunctive", "hahn")
  table <- list()
  errors <- list()
  for (r in seq_along(sim)) {
    s <- sim[[r]]
    names_x <- colnames(s$problem$x)
    picked <- names_x[.fs_as_columns(selected[[r]], names_x)]
    roles <- s$truth$causal$roles
    support <- names_x[s$truth$support]
    fdp <- if (length(picked)) mean(!picked %in% support) else 0
    by_role <- split(roles$node, roles$role)
    for (ls in label_sets) {
      verdict <- vapply(names(by_role), function(rl) {
        roles[[ls]][roles$role == rl][[1L]]
      }, character(1L))
      table[[length(table) + 1L]] <- data.frame(
        replicate = r, label_set = ls, role = names(by_role),
        verdict = unname(verdict),
        kept = vapply(by_role, function(nd) mean(nd %in% picked),
          numeric(1L), USE.NAMES = FALSE),
        stringsAsFactors = FALSE
      )
      dropped <- roles$node[roles[[ls]] %in% "drop"]
      errors[[length(errors) + 1L]] <- data.frame(
        replicate = r, label_set = ls, fdp = fdp,
        harmful = sum(picked %in% dropped), stringsAsFactors = FALSE
      )
    }
  }
  table <- do.call(rbind, table)
  errors <- do.call(rbind, errors)
  rownames(table) <- rownames(errors) <- NULL

  mc <- function(v) {
    k <- length(v)
    c(mean = mean(v), mcse = if (k > 1L) stats::sd(v) / sqrt(k) else NA_real_,
      n = k)
  }
  cells <- unique(table[, c("label_set", "role", "verdict")])
  kept <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    in_cell <- table$label_set == cells$label_set[i] &
      table$role == cells$role[i] & table$verdict %in% cells$verdict[i]
    m <- mc(table$kept[in_cell])
    data.frame(cells[i, , drop = FALSE], metric = "kept", mean = m[["mean"]],
      mcse = m[["mcse"]], n = m[["n"]], stringsAsFactors = FALSE,
      row.names = NULL)
  }))
  errs <- do.call(rbind, lapply(label_sets, function(ls) {
    e <- errors[errors$label_set == ls, , drop = FALSE]
    do.call(rbind, lapply(c("fdp", "harmful"), function(metric) {
      m <- mc(e[[metric]])
      data.frame(label_set = ls, role = NA_character_, verdict = NA_character_,
        metric = metric, mean = m[["mean"]], mcse = m[["mcse"]],
        n = m[["n"]], stringsAsFactors = FALSE)
    }))
  }))
  cost <- .fs_role_cost(sim, selected)
  costs <- do.call(rbind, lapply(c("bias", "var_ratio"), function(metric) {
    m <- mc(cost[[metric]][!is.na(cost[[metric]])])
    data.frame(label_set = NA_character_, role = NA_character_,
      verdict = NA_character_, metric = metric, mean = m[["mean"]],
      mcse = m[["mcse"]], n = m[["n"]], stringsAsFactors = FALSE)
  }))
  summary <- rbind(kept, errs, costs)
  rownames(summary) <- NULL
  structure(
    list(table = table, errors = errors, cost = cost, summary = summary),
    class = "fs_role_score"
  )
}


#' Exact cost of each replicate's selected set: bias and variance ratio
#'
#' The optimal valid set is found once per distinct regime.
#' @noRd
#' @keywords internal
.fs_role_cost <- function(sim, selected) {
  regimes <- list()
  ref <- numeric(0L)
  rows <- vector("list", length(sim))
  for (r in seq_along(sim)) {
    s <- sim[[r]]
    reg <- s$truth$causal$regime
    k <- Position(function(x) identical(x, reg), regimes)
    if (is.na(k)) {
      o <- .fs_adjustment_optimal(reg, 10L)
      regimes[[length(regimes) + 1L]] <- reg
      ref[[length(regimes)]] <- if (is.null(o)) {
        NA_real_
      } else {
        .fs_regime_avar(reg, union(o, reg$select$node))
      }
      k <- length(regimes)
    }
    names_x <- colnames(s$problem$x)
    picked <- names_x[.fs_as_columns(selected[[r]], names_x)]
    fit <- union(picked, reg$select$node)
    rows[[r]] <- data.frame(
      replicate = r,
      bias = .fs_regime_slope(reg, fit) - reg$effect,
      var_ratio = .fs_regime_avar(reg, fit) / ref[[k]],
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}


#' @export
print.fs_role_score <- function(x, ...) {
  n_rep <- length(unique(x$table$replicate))
  cat("<fs_role_score> ", n_rep, if (n_rep == 1L) " replicate" else
    " replicates", "\n", sep = "")
  shown <- x$summary
  shown$mean <- signif(shown$mean, 3L)
  shown$mcse <- signif(shown$mcse, 2L)
  print(shown, row.names = FALSE)
  invisible(x)
}
