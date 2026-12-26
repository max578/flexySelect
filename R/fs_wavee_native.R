# fs_wavee_native.R -- selection by data splitting with a false discovery
# rate target that the source controls asymptotically: mirror statistics
# from a single split (DS) and inclusion rates aggregated over repeated
# splits (MDS), written natively in R with glmnet for the lasso step.
#
# Dai, C., Lin, B., Xing, X. and Liu, J.S. (2023), False Discovery Rate
# Control via Data Splitting, Journal of the American Statistical
# Association 118(544), 2503-2520, doi:10.1080/01621459.2022.2060113 (as
# printed on the first page of the article).
#
# What is taken from the paper, by section:
#   * Section 2.1, equation (1): the mirror statistic
#     M_j = sign(b1_j * b2_j) f(|b1_j|, |b2_j|), with the three choices of f
#     in equation (2): 2 min(u, v), u v and u + v. The default is u + v,
#     the choice the paper shows optimal in Proposition 2.1 and uses in all
#     its later simulations (Section 4.1).
#   * Algorithm 1, equation (4): the cutoff
#     tau_q = min{t > 0 : #{j : M_j < -t} / (#{j : M_j > t} v 1) <= q}
#     and the selection {j : M_j > tau_q}.
#   * Section 3.1: the Lasso+OLS procedure for linear models. The lasso on
#     the first half of the rows gives b1 and the screened set S1; least
#     squares of the second half's response on the columns in S1 gives b2.
#     Columns are standardised to mean zero and unit variance first (the
#     assumption of Section 2.1). Halves are of equal size (Section 3), the
#     split drawn independently of the response. The lasso penalty is chosen
#     by 10-fold cross-validation (Section 4.1); the paper does not say
#     which point of the curve, and lambda.min is used here because the
#     symmetry argument of Section 3.1 rests on the screen keeping every
#     relevant column (sure screening), which the smaller penalty favours.
#   * Section 2.2, equation (5) and Algorithm 2: inclusion rates
#     I_j = (1 / m) sum_k 1(j in S_k) / (|S_k| v 1) over m independent DS
#     replications, the largest l with I_(1) + ... + I_(l) <= q, and the
#     selection {j : I_j > I_(l)}. The paper suggests m = 50 (Section 2.2).
#
# Two options of the MDS method depart from the paper; both are off by default:
#   * `plus1 = TRUE` adds one to the numerator of the estimate in Algorithm 1,
#     the offset of the knockoff+ filter: Barber, R.F. and Candes, E.J.
#     (2015), Controlling the false discovery rate via knockoffs, The Annals
#     of Statistics 43(5), 2055-2085, doi:10.1214/15-AOS1337.
#   * `ties = "keep"` changes Algorithm 2 to drop columns of equal inclusion
#     rate together or not at all.
#
# Families. The paper establishes Lasso+OLS for the linear model only
# (Section 3.1); for generalised linear models it points to a debiased-lasso
# construction in a separate paper, which is not written here. Both methods
# declare "gaussian" only.
#
# Not written here: derandomised knockoffs with e-values. The source paper is
# not among the package's literature, so that method is left out.
#
# Signatures read from the installed packages:
#   glmnet 5.0: cv.glmnet(x, y, weights, offset, lambda, type.measure,
#     nfolds = 10, foldid, alignment, grouped, keep, parallel, gamma, relax,
#     trace.it, control, ...); coef.cv.glmnet(object,
#     s = c("lambda.1se", "lambda.min"), ...).
#   stats 4.6.1: lm.fit(x, y, offset = NULL, method = "qr", tol = 1e-07,
#     singular.ok = TRUE, ...).

#' Data splitting with mirror statistics (single split, DS)
#'
#' One random half-split, Lasso+OLS coefficients, mirror statistics and the
#' cutoff of Algorithm 1. Scores are the mirror statistics, a ranking;
#' estimates are the second-half least-squares coefficients of the selected
#' columns, returned to the scale of the unstandardised columns, and zero
#' elsewhere. The method claims no error-rate control: the paper's control
#' for a single split is asymptotic, and the empirical FDR measured here sat
#' above the nominal level in every design tried.
#' @noRd
#' @keywords internal
.fs_method_mirror_ds <- function() {
  fs_method(
    id = "mirror_ds",
    name = "Data-splitting mirror statistics (single split)",
    # mirror statistics need columns that vary
    run = .fs_on_varying(.fs_run_mirror_ds),
    families = "gaussian",
    route = "whitened",
    output = "ranking",
    backend = "glmnet",
    # fdr = 0.1 is the level of the paper's linear-model simulations
    # (Section 4.1); mirror = "sum" is f(u, v) = u + v; nfolds = 10 is the
    # paper's cross-validation and the cv.glmnet default
    tuning = list(fdr = 0.1, mirror = "sum", nfolds = 10L),
    # No claim: finite-sample FDR 0.103 to 0.165 at q = 0.1 in the designs
    # tried
    controls = NA_character_
  )
}


#' Data splitting by inclusion rates (multiple splits, MDS)
#'
#' `splits` independent DS replications aggregated by Algorithm 2. Scores
#' are the inclusion rates, a ranking and not a probability (Section 2.2 of
#' the paper: a column always selected among 20 has rate 1/20). There are no
#' estimates, since no single fit underlies the selection.
#'
#' The method claims no error-rate control. The paper's control is
#' asymptotic, and at the defaults (`fdr = 0.1`, 50 splits) with 200 rows,
#' 40 independent Gaussian columns and slopes of 0.5, the measured FDR was
#' 0.67 with no true column (61 data sets, standard error 0.06), 0.17 with 5
#' (59, 0.02) and 0.08 with 12 (50, 0.01). With few true columns the rate is
#' well above `fdr`.
#'
#' `plus1 = TRUE` uses the offset cutoff in each split. A split then selects
#' at least `1 / fdr` columns or none, so with fewer true columns than that
#' the method tends to select nothing. `ties = "keep"` drops columns of equal
#' inclusion rate together or not at all. Under the published rule,
#' `"paper"`, splits that all select the same columns can give an empty
#' selection.
#' @noRd
#' @keywords internal
.fs_method_mirror_mds <- function() {
  fs_method(
    id = "mirror_mds",
    name = "Data-splitting mirror statistics (multiple splits)",
    run = .fs_on_varying(.fs_run_mirror_mds),
    families = "gaussian",
    route = "whitened",
    output = "ranking",
    backend = "glmnet",
    # splits = 50 is the number of replications the paper uses (Section 4.1)
    tuning = list(fdr = 0.1, mirror = "sum", nfolds = 10L, splits = 50L,
      plus1 = FALSE, ties = "paper"),
    # No claim: the measured rates are in the block above
    controls = NA_character_
  )
}


#' Check the tuning shared by both data-splitting methods
#' @noRd
#' @keywords internal
.fs_mirror_check <- function(tuning, n) {
  fdr <- tuning$fdr
  if (!is.numeric(fdr) || length(fdr) != 1L || is.na(fdr) || fdr <= 0 ||
      fdr >= 1) {
    stop(call. = FALSE, "`fdr` must be a single number between 0 and 1.")
  }
  mirror <- tuning$mirror
  if (!is.character(mirror) || length(mirror) != 1L ||
      !mirror %in% c("sum", "min", "product")) {
    stop(call. = FALSE,
      "`mirror` must be one of \"sum\", \"min\", \"product\".")
  }
  nfolds <- tuning$nfolds
  # cross-validation runs on the first half, so the folds must fit in it
  if (!is.numeric(nfolds) || length(nfolds) != 1L || is.na(nfolds) ||
      nfolds != round(nfolds) || nfolds < 3 || nfolds > n %/% 2L) {
    stop(call. = FALSE, "`nfolds` must be a single whole number from 3 to ",
      "half the number of rows.")
  }
  invisible(NULL)
}


#' Mirror statistics from two independent coefficient vectors
#'
#' Equation (1) of Dai et al. (2023) with f from equation (2): "sum" is
#' u + v, "min" is 2 min(u, v), "product" is u v.
#' @noRd
#' @keywords internal
.fs_mirror_stat <- function(b1, b2, mirror = "sum") {
  u <- abs(b1)
  v <- abs(b2)
  f <- switch(mirror,
    sum = u + v,
    min = 2 * pmin(u, v),
    product = u * v
  )
  sign(b1 * b2) * f
}


#' The data-driven cutoff of Algorithm 1 and the selection it gives
#'
#' The estimated FDP(t) = #{M_j < -t} / (#{M_j > t} v 1) changes only at the
#' values |M_j|, and is constant on (0, min |M_j|), so the smallest t > 0
#' with FDP(t) <= q is found among 0 (standing for that first interval) and
#' the non-zero |M_j| in increasing order. At t = max |M_j| nothing exceeds
#' t and the estimate is 0, so a cutoff always exists; it may select nothing.
#'
#' `offset` is added to the numerator. With `offset = 1` the estimate can stay
#' above q at every t; the cutoff is then `Inf` and nothing is selected.
#' @noRd
#' @keywords internal
.fs_mirror_cutoff <- function(M, q, offset = 0) {
  ts <- sort(unique(c(0, abs(M[M != 0]))))
  fdp <- vapply(ts, function(t) {
    (offset + sum(M < -t)) / max(sum(M > t), 1)
  }, numeric(1L))
  ok <- which(fdp <= q)
  tau <- if (length(ok)) ts[[ok[[1L]]]] else Inf
  list(tau = tau, selected = which(M > tau))
}


#' Aggregate DS selections by inclusion rates (Algorithm 2)
#'
#' `sets` is a list of selected-column vectors, one per replication. The
#' largest l in 1..p with I_(1) + ... + I_(l) <= q fixes the cutoff I_(l).
#' When even I_(1) exceeds q no such l exists; l = 0 is then taken, with
#' the empty sum and a cutoff of 0, so every column with a positive rate is
#' selected (the paper does not state this case).
#'
#' With `ties = "keep"`, l is restricted to the last place of a group of equal
#' rates, so a group is dropped whole or kept whole. Rates are sums of
#' reciprocals added in split order, so equality is judged within 1e-12.
#' @noRd
#' @keywords internal
.fs_mds_aggregate <- function(sets, p, q, ties = "paper") {
  rates <- numeric(p)
  for (s in sets) {
    rates[s] <- rates[s] + 1 / max(length(s), 1L)
  }
  rates <- rates / length(sets)
  sorted <- sort(rates)
  ok <- cumsum(sorted) <= q
  if (ties == "keep") {
    ok <- ok & c(diff(sorted) > 1e-12, TRUE)
  }
  cutoff <- if (any(ok)) sorted[[max(which(ok))]] else 0
  list(rates = rates, cutoff = cutoff, selected = which(rates > cutoff))
}


#' One data split: Lasso+OLS coefficients and their mirror statistics
#'
#' `xs` holds the standardised columns. Returns b1 (lasso, first half), b2
#' (least squares on the columns the lasso kept, second half; zero
#' elsewhere) and M. Draws the split, then the cross-validation folds, from
#' R's stream.
#' @noRd
#' @keywords internal
.fs_mirror_split <- function(xs, y, mirror, nfolds) {
  n <- nrow(xs)
  p <- ncol(xs)
  first <- sample.int(n, n %/% 2L)
  second <- setdiff(seq_len(n), first)

  cv <- glmnet::cv.glmnet(xs[first, , drop = FALSE], y[first],
    family = "gaussian", alpha = 1, nfolds = as.integer(nfolds))
  b1 <- as.matrix(stats::coef(cv, s = "lambda.min"))[-1L, 1L]
  kept <- which(b1 != 0)

  b2 <- numeric(p)
  if (length(kept)) {
    if (length(kept) >= length(second)) {
      stop(call. = FALSE, "The lasso on the first half kept ", length(kept),
        " columns, and least squares on the second half (", length(second),
        " rows) cannot estimate them all; the data-splitting method needs ",
        "a screen that keeps fewer columns than half the rows.")
    }
    design <- cbind(1, xs[second, kept, drop = FALSE])
    ols <- stats::lm.fit(design, y[second])
    if (ols$rank < ncol(design)) {
      aliased <- kept[is.na(ols$coefficients[-1L])]
      stop(call. = FALSE, "The lasso on the first half kept collinear ",
        "columns: on the second half, ",
        paste0("`", colnames(xs)[aliased], "`", collapse = ", "),
        if (length(aliased) == 1L) " is a" else " are",
        " linear combination", if (length(aliased) == 1L) "" else "s",
        " of the other columns kept, so least squares cannot estimate ",
        "every effect. Drop the redundant columns.")
    }
    b2[kept] <- ols$coefficients[-1L]
  }
  list(b1 = unname(b1), b2 = b2,
    M = .fs_mirror_stat(unname(b1), b2, mirror))
}


#' Columns standardised to mean zero and unit variance
#' @noRd
#' @keywords internal
.fs_mirror_scale <- function(x) {
  sds <- apply(x, 2L, stats::sd)
  if (any(!(sds > 0))) {
    stop(call. = FALSE, "Columns ", paste(which(!(sds > 0)), collapse = ", "),
      " of `x` are constant; mirror statistics need columns that vary.")
  }
  list(x = scale(x, center = TRUE, scale = sds), sd = sds)
}


#' Run DS: one split, mirror statistics, Algorithm 1
#' @noRd
#' @keywords internal
.fs_run_mirror_ds <- function(problem, tuning) {
  y <- problem$y
  .fs_need_columns(ncol(problem$x), "mirror_ds")
  .fs_mirror_check(tuning, length(y))
  sc <- .fs_mirror_scale(problem$x)
  split <- .fs_mirror_split(sc$x, y, tuning$mirror, tuning$nfolds)
  cut <- .fs_mirror_cutoff(split$M, tuning$fdr)
  estimates <- numeric(ncol(problem$x))
  # b2 is per standard deviation of the column; dividing by it puts the
  # effect on the scale of the column as given
  estimates[cut$selected] <- split$b2[cut$selected] / sc$sd[cut$selected]
  list(selected = cut$selected, scores = split$M, score_type = "ranking",
    estimates = unname(estimates))
}


#' Check the tuning that only the multiple-split method has
#' @noRd
#' @keywords internal
.fs_mds_check <- function(tuning) {
  splits <- tuning$splits
  if (!is.numeric(splits) || length(splits) != 1L || is.na(splits) ||
      splits != round(splits) || splits < 1) {
    stop(call. = FALSE, "`splits` must be a single whole number of at least 1.")
  }
  plus1 <- tuning$plus1
  if (!is.logical(plus1) || length(plus1) != 1L || is.na(plus1)) {
    stop(call. = FALSE, "`plus1` must be `TRUE` or `FALSE`.")
  }
  ties <- tuning$ties
  if (!is.character(ties) || length(ties) != 1L ||
      !ties %in% c("paper", "keep")) {
    stop(call. = FALSE, "`ties` must be one of \"paper\", \"keep\".")
  }
  invisible(NULL)
}


#' Run MDS: `splits` DS replications, Algorithm 2
#' @noRd
#' @keywords internal
.fs_run_mirror_mds <- function(problem, tuning) {
  y <- problem$y
  .fs_need_columns(ncol(problem$x), "mirror_mds")
  .fs_mirror_check(tuning, length(y))
  .fs_mds_check(tuning)
  sc <- .fs_mirror_scale(problem$x)
  sets <- lapply(seq_len(tuning$splits), function(k) {
    split <- .fs_mirror_split(sc$x, y, tuning$mirror, tuning$nfolds)
    .fs_mirror_cutoff(split$M, tuning$fdr,
      offset = as.integer(tuning$plus1))$selected
  })
  agg <- .fs_mds_aggregate(sets, ncol(problem$x), tuning$fdr, tuning$ties)
  list(selected = agg$selected, scores = agg$rates, score_type = "ranking")
}
