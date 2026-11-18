# fs_accept.R -- whether a clone is close enough to the real data for scores
# on it to mean anything. Layer 1 compares the predictors and layer 2 the
# outcome. Each statistic's threshold comes from its null distribution over
# splits of the real data into two halves by whole units, so a clone is
# held to the distance two samples of the real data are from each other.

#' Accept or reject a clone against the real data
#'
#' @description
#' Compares a clone with the real data on statistics of the predictors
#' (layer 1) and of the outcome (layer 2), and accepts the clone when every
#' statistic falls within its threshold.
#'
#' @details
#' Layer 1, the predictors:
#'
#'   * `margin`: the largest two-sample Kolmogorov-Smirnov distance over the
#'     columns;
#'   * `moments`: the largest, over the columns, of the absolute difference
#'     in means over the pooled standard deviation and the absolute log
#'     ratio of the standard deviations;
#'   * `correlation`: the largest absolute difference between the two
#'     correlation matrices;
#'   * `spectrum`: the largest absolute difference between the leading
#'     eigenvalues (up to ten) of the two correlation matrices.
#'
#' Layer 2, the outcome, when both sides carry one:
#'
#'   * `outcome_margin`: the Kolmogorov-Smirnov distance between the
#'     outcomes;
#'   * `outcome_moments`: the statistic of `moments` for the outcomes;
#'   * `outcome_fit`: the difference in the share of variance a linear fit
#'     on all predictors explains;
#'   * `residual_shape`: the Kolmogorov-Smirnov distance between the
#'     standardised residuals of those fits;
#'   * `group_share`: when both sides have groups, the difference in the
#'     share of outcome variance between groups, from the one-way
#'     analysis-of-variance estimator.
#'
#' Each distance is multiplied by \eqn{\sqrt{n_1 n_2 / (n_1 + n_2)}}, the
#' scale on which a two-sample distance between samples of one law does not
#' depend on their sizes. The null distribution of each statistic is drawn
#' from `n_null` splits of the real data into two halves, by whole groups
#' when the real data have groups. A statistic's threshold is the
#' \eqn{1 - \alpha / k} quantile of its null distribution, for level
#' \eqn{\alpha} and \eqn{k} statistics, so the chance of rejecting a clone
#' drawn from the real data's law is at most about \eqn{\alpha}. The fits of
#' layer 2 need more rows in each half than predictors plus one, and are
#' left out otherwise.
#'
#' The size-free scale holds as the number of units grows. With few groups
#' a half holds too few units to stand in for the whole, and the rejection
#' rate of a clone drawn from the real law exceeds \eqn{\alpha}: over 100
#' clones of 300 rows at level 0.05 it was 0.01 without groups, 0.03 with
#' 60 groups and 0.14 with 20 groups.
#'
#' A clone made by masque is passed as an [fs_problem()] built from its
#' table. Privacy is masque's to audit, and `fs_accept()` makes no claim
#' about it.
#'
#' @param real The real data: an [fs_problem()], an `fs_sim`, or a numeric
#'   matrix or data frame of predictors (layer 1 only).
#' @param clone The clone, in the same form and with the same columns.
#' @param level The level \eqn{\alpha}.
#' @param n_null Number of splits of the real data.
#' @param seed Integer seed for the splits. The caller's random-number state
#'   is put back.
#'
#' @returns An object of class `fs_accept`: a list with `accepted` (logical),
#'   `table` (one row per statistic: `layer`, `statistic`, `value`,
#'   `threshold`, `pass`), `null` (the null draws, one column per
#'   statistic), `level` and `n_null`.
#'
#' @seealso [fs_implant()] plants truth into an accepted clone.
#'
#' @examples
#' real <- fs_design(n = 200L, p = 6L, n_true = 2L, predictors = "ar1",
#'   rho = 0.5, seed = 1L)
#' good <- fs_design(n = 200L, p = 6L, n_true = 2L, predictors = "ar1",
#'   rho = 0.5, seed = 2L)
#' fs_accept(real, good, n_null = 50L, seed = 1L)
#'
#' @export
fs_accept <- function(real, clone, level = 0.05, n_null = 200L, seed) {
  real <- .fs_accept_side(real, "real")
  clone <- .fs_accept_side(clone, "clone")
  .check_fs_accept_args(real, clone, level, n_null, seed)

  # Statistics between the clone and the real data ----------------------------
  observed <- .fs_accept_stats(real, clone)

  # Their null distribution over halves of the real data ----------------------
  null <- .fb_sel_with_seed(seed, {
    t(vapply(seq_len(n_null), function(b) {
      half <- .fs_accept_half(real)
      .fs_accept_stats(.fs_accept_rows(real, half),
        .fs_accept_rows(real, !half))[names(observed)]
    }, numeric(length(observed))))
  })
  colnames(null) <- names(observed)
  keep <- names(observed)[colSums(is.na(null)) == 0L & !is.na(observed)]
  k <- length(keep)
  threshold <- apply(null[, keep, drop = FALSE], 2L, stats::quantile,
    probs = 1 - level / k, names = FALSE, type = 8L)
  table <- data.frame(
    layer = ifelse(keep %in% c("margin", "moments", "correlation",
      "spectrum"), 1L, 2L),
    statistic = keep,
    value = unname(observed[keep]),
    threshold = unname(threshold),
    stringsAsFactors = FALSE
  )
  table$pass <- table$value <= table$threshold
  structure(
    list(accepted = all(table$pass), table = table,
      null = null[, keep, drop = FALSE], level = level, n_null = n_null),
    class = "fs_accept"
  )
}


#' One side of a comparison as a list of x, y and groups
#' @noRd
#' @keywords internal
.fs_accept_side <- function(side, what) {
  if (inherits(side, "fs_sim")) {
    side <- side$problem
  }
  if (inherits(side, "fs_problem")) {
    return(list(x = side$x, y = side$y, groups = side$groups))
  }
  if (is.data.frame(side) && all(vapply(side, is.numeric, logical(1L)))) {
    side <- as.matrix(side)
  }
  if (!is.matrix(side) || !is.numeric(side)) {
    stop(call. = FALSE, "`", what, "` must be an fs_problem, an fs_sim, or ",
      "a numeric matrix or data frame of predictors.")
  }
  list(x = side, y = NULL, groups = NULL)
}


#' Check the arguments of fs_accept()
#' @noRd
#' @keywords internal
.check_fs_accept_args <- function(real, clone, level, n_null, seed) {
  if (missing(seed) || !.fs_is_count(seed, -.Machine$integer.max)) {
    stop(call. = FALSE, "`seed` must be a single whole number.")
  }
  if (!identical(colnames(real$x), colnames(clone$x)) ||
      ncol(real$x) != ncol(clone$x)) {
    stop(call. = FALSE, "`real` and `clone` must have the same columns, ",
      "in the same order.")
  }
  if (anyNA(real$x) || anyNA(clone$x)) {
    stop(call. = FALSE, "The predictors must have no missing values.")
  }
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop(call. = FALSE, "`level` must be a number in (0, 1).")
  }
  if (!.fs_is_count(n_null, 20L)) {
    stop(call. = FALSE, "`n_null` must be a whole number of at least 20.")
  }
  units <- if (is.null(real$groups)) nrow(real$x) else nlevels(real$groups)
  if (units < 4L) {
    stop(call. = FALSE, "The real data need at least four units to split.")
  }
  invisible(TRUE)
}


#' A random half of the real data, by whole units
#' @noRd
#' @keywords internal
.fs_accept_half <- function(side) {
  if (is.null(side$groups)) {
    n <- nrow(side$x)
    return(seq_len(n) %in% sample.int(n, n %/% 2L))
  }
  lev <- levels(side$groups)
  side$groups %in% lev[sample.int(length(lev), length(lev) %/% 2L)]
}


#' The rows of a side picked by a logical vector
#' @noRd
#' @keywords internal
.fs_accept_rows <- function(side, rows) {
  list(
    x = side$x[rows, , drop = FALSE],
    y = if (is.null(side$y)) NULL else side$y[rows],
    groups = if (is.null(side$groups)) NULL else droplevels(side$groups[rows])
  )
}


#' The statistics between two sides, scaled to be free of their sizes
#' @noRd
#' @keywords internal
.fs_accept_stats <- function(a, b) {
  n1 <- nrow(a$x)
  n2 <- nrow(b$x)
  root <- sqrt(n1 * n2 / (n1 + n2))
  ks <- function(u, v) {
    suppressWarnings(stats::ks.test(u, v, exact = FALSE)$statistic[[1L]])
  }
  p <- ncol(a$x)

  # Layer 1: the predictors ------------------------------------------------------
  margin <- max(vapply(seq_len(p), function(j) ks(a$x[, j], b$x[, j]),
    numeric(1L)))
  moments <- max(vapply(seq_len(p), function(j) {
    .fs_accept_moments(a$x[, j], b$x[, j])
  }, numeric(1L)))
  correlation <- spectrum <- NA_real_
  if (p > 1L) {
    ca <- .fs_accept_cor(a$x)
    cb <- .fs_accept_cor(b$x)
    upper <- upper.tri(ca)
    correlation <- max(abs(ca[upper] - cb[upper]))
    lead <- seq_len(min(p, 10L))
    ea <- eigen(ca, symmetric = TRUE, only.values = TRUE)$values[lead]
    eb <- eigen(cb, symmetric = TRUE, only.values = TRUE)$values[lead]
    spectrum <- max(abs(ea - eb))
  }
  out <- c(margin = margin, moments = moments, correlation = correlation,
    spectrum = spectrum)

  # Layer 2: the outcome ------------------------------------------------------------
  if (!is.null(a$y) && !is.null(b$y)) {
    fa <- .fs_accept_fit(a)
    fb <- .fs_accept_fit(b)
    out <- c(out,
      outcome_margin = ks(a$y, b$y),
      outcome_moments = .fs_accept_moments(a$y, b$y),
      outcome_fit = abs(fa$r2 - fb$r2),
      residual_shape = if (is.null(fa$resid) || is.null(fb$resid)) {
        NA_real_
      } else {
        ks(fa$resid, fb$resid)
      },
      group_share = if (is.null(a$groups) || is.null(b$groups)) {
        NA_real_
      } else {
        abs(.fs_accept_group_share(a) - .fs_accept_group_share(b))
      }
    )
  }
  root * out
}


#' Largest of the standardised mean difference and the absolute log ratio
#' of standard deviations; zero where both sides are constant and equal
#' @noRd
#' @keywords internal
.fs_accept_moments <- function(u, v) {
  su <- stats::sd(u)
  sv <- stats::sd(v)
  if (su == 0 && sv == 0) {
    return(if (mean(u) == mean(v)) 0 else Inf)
  }
  pooled <- sqrt((su^2 + sv^2) / 2)
  ratio <- if (su == 0 || sv == 0) Inf else abs(log(su / sv))
  max(abs(mean(u) - mean(v)) / pooled, ratio)
}


#' A correlation matrix with constant columns read as uncorrelated
#' @noRd
#' @keywords internal
.fs_accept_cor <- function(x) {
  r <- suppressWarnings(stats::cor(x))
  r[is.na(r)] <- 0
  diag(r) <- 1
  r
}


#' Share of variance and standardised residuals of a linear fit on x
#' @noRd
#' @keywords internal
.fs_accept_fit <- function(side) {
  n <- nrow(side$x)
  if (n <= ncol(side$x) + 1L) {
    return(list(r2 = NA_real_, resid = NULL))
  }
  fit <- stats::lm.fit(cbind(1, side$x), side$y)
  resid <- fit$residuals
  total <- sum((side$y - mean(side$y))^2)
  list(
    r2 = if (total > 0) 1 - sum(resid^2) / total else NA_real_,
    resid = if (stats::sd(resid) > 0) resid / stats::sd(resid) else NULL
  )
}


#' Share of outcome variance between groups
#' @noRd
#' @keywords internal
.fs_accept_group_share <- function(side) {
  v <- .fs_oneway_components(side$y, side$groups)
  if (sum(v) > 0) v[["group"]] / sum(v) else 0
}


#' @export
print.fs_accept <- function(x, ...) {
  cat("<fs_accept> clone ", if (x$accepted) "accepted" else "rejected",
    " at level ", format(x$level), " (", x$n_null, " null splits)\n",
    sep = "")
  tab <- x$table
  tab$value <- signif(tab$value, 3L)
  tab$threshold <- signif(tab$threshold, 3L)
  print(tab, row.names = FALSE)
  invisible(x)
}
