# Data-splitting FDR control (Dai, Lin, Xing and Liu 2023): the mirror
# statistic, the cutoff of Algorithm 1 and the inclusion-rate aggregation of
# Algorithm 2 against hand cases; DS and MDS against a recomputation written
# out here; empirical FDR over 50 replicates of designs with null and
# relevant columns.

test_that("the mirror statistic matches equations (1) and (2) by hand", {
  b1 <- c(2, -1, 0, 3, -0.5)
  b2 <- c(1, -2, 5, -1, -0.5)
  # signs of b1 * b2: +, +, 0, -, +
  expect_equal(.fs_mirror_stat(b1, b2, "sum"), c(3, 3, 0, -4, 1))
  expect_equal(.fs_mirror_stat(b1, b2, "min"), c(2, 2, 0, -2, 1))
  expect_equal(.fs_mirror_stat(b1, b2, "product"), c(2, 2, 0, -3, 0.25))
  # exchangeable in its two arguments
  expect_equal(.fs_mirror_stat(b2, b1, "sum"), .fs_mirror_stat(b1, b2, "sum"))
})

test_that("the cutoff of Algorithm 1 matches hand cases", {
  M <- c(5, 4, 3, -2, 1, -0.5, 0)
  # t in (0, 0.5): #{M < -t} = 2, #{M > t} = 4, estimate 0.5
  cut <- .fs_mirror_cutoff(M, 0.5)
  expect_identical(cut$tau, 0)
  expect_identical(cut$selected, c(1L, 2L, 3L, 5L))
  # t = 0.5: 1 / 4 = 0.25 <= 0.4, while t below 0.5 gives 0.5
  cut <- .fs_mirror_cutoff(M, 0.4)
  expect_identical(cut$tau, 0.5)
  expect_identical(cut$selected, c(1L, 2L, 3L, 5L))
  # t = 1: 1 / 3 > 0.2; t = 2: 0 / 3 = 0, so M > 2 is selected and the
  # column with M = 1 is not
  cut <- .fs_mirror_cutoff(M, 0.2)
  expect_identical(cut$tau, 2)
  expect_identical(cut$selected, 1:3)
  # every statistic negative or zero: nothing is selected
  expect_identical(.fs_mirror_cutoff(c(-1, -2), 0.1)$selected, integer(0L))
  expect_identical(.fs_mirror_cutoff(c(0, 0, 0), 0.1)$selected, integer(0L))
})

test_that("the inclusion rates and cutoff of Algorithm 2 match hand cases", {
  sets <- list(c(1L, 2L), c(1L, 3L), c(1L, 2L, 4L), integer(0L))
  # rates: (1/2 + 1/2 + 1/3) / 4, (1/2 + 1/3) / 4, (1/2) / 4, (1/3) / 4, 0
  rates <- c(1 / 3, 5 / 24, 1 / 8, 1 / 12, 0)
  # sorted cumulative sums: 0, 1/12, 5/24, 5/12, 3/4
  agg <- .fs_mds_aggregate(sets, 5L, 0.3)
  expect_equal(agg$rates, rates)
  expect_equal(agg$cutoff, 1 / 8)
  # the column whose rate equals the cutoff is not selected
  expect_identical(agg$selected, 1:2)
  expect_identical(.fs_mds_aggregate(sets, 5L, 0.1)$selected, 1:3)
  expect_identical(.fs_mds_aggregate(sets, 5L, 0.5)$selected, 1L)
  # the smallest rate already exceeds q: every column with a positive rate
  expect_identical(.fs_mds_aggregate(list(1:3), 3L, 0.1)$selected, 1:3)
  # every replication empty: nothing
  expect_identical(.fs_mds_aggregate(list(integer(0L)), 3L, 0.1)$selected,
    integer(0L))
})

# The single split written out step by step, as Section 3.1 describes it
direct_split <- function(x, y, nfolds = 10L) {
  xs <- scale(x, center = TRUE, scale = apply(x, 2L, stats::sd))
  n <- nrow(x)
  first <- sample.int(n, n %/% 2L)
  second <- setdiff(seq_len(n), first)
  cv <- glmnet::cv.glmnet(xs[first, ], y[first], family = "gaussian",
    nfolds = nfolds)
  b1 <- as.matrix(stats::coef(cv, s = "lambda.min"))[-1L, 1L]
  kept <- which(b1 != 0)
  b2 <- numeric(ncol(x))
  b2[kept] <- stats::coef(stats::lm(y[second] ~ xs[second, kept]))[-1L]
  list(M = unname(sign(b1 * b2) * (abs(b1) + abs(b2))), b2 = b2,
    sd = apply(x, 2L, stats::sd))
}

test_that("mirror_ds matches the split written out under one seed", {
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 300L, p = 40L, n_true = 10L, r2 = 0.6, seed = 3L)
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_mirror_ds(), seed = 7L)
  set.seed(7L)
  ref <- direct_split(pr$x, pr$y)
  ts <- sort(unique(c(0, abs(ref$M[ref$M != 0]))))
  fdp <- vapply(ts, function(t) sum(ref$M < -t) / max(sum(ref$M > t), 1),
    numeric(1L))
  sel <- which(ref$M > ts[which(fdp <= 0.1)[1L]])
  est <- numeric(40L)
  est[sel] <- ref$b2[sel] / ref$sd[sel]
  expect_identical(res$status, "selected")
  expect_identical(res$selected, sel)
  expect_equal(res$scores, unname(ref$M))
  expect_equal(res$estimates, unname(est))
  expect_identical(res$score_type, "ranking")
  expect_true(all(sim$truth$support %in% res$selected))
})

test_that("mirror_mds matches replications written out under one seed", {
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 200L, p = 20L, n_true = 5L, r2 = 0.5, seed = 4L)
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_mirror_mds(), splits = 5L, seed = 9L)
  set.seed(9L)
  rates <- numeric(20L)
  for (k in 1:5) {
    M <- direct_split(pr$x, pr$y)$M
    ts <- sort(unique(c(0, abs(M[M != 0]))))
    fdp <- vapply(ts, function(t) sum(M < -t) / max(sum(M > t), 1),
      numeric(1L))
    s <- which(M > ts[which(fdp <= 0.1)[1L]])
    rates[s] <- rates[s] + 1 / max(length(s), 1L)
  }
  rates <- rates / 5
  sorted <- sort(rates)
  sel <- which(rates > sorted[max(which(cumsum(sorted) <= 0.1))])
  expect_identical(res$status, "selected")
  expect_equal(res$scores, rates)
  expect_identical(res$selected, sel)
  expect_null(res$estimates)
})

# Empirical FDR. Each replicate draws a design with relevant and null
# columns; FDP = (null columns selected) / (columns selected v 1), and the
# empirical FDR is its mean over the replicates, with Monte Carlo standard
# error sd(FDP) / sqrt(50). The paper's control is asymptotic (Propositions
# 2.2 and 3.1) and its cutoff has no "+1" in the numerator, so at the sizes
# a test can afford the DS estimate sits close to q: it is held to q plus
# two standard errors. MDS, which the paper reports below DS (Section 4.1),
# is held to q itself on this dense design. With few or no relevant columns
# its rate is above q, which is why neither method claims control.
empirical_fdr <- function(method, n, p, n_true, r2, ...) {
  fdp <- vapply(seq_len(50L), function(r) {
    sim <- fs_design(n = n, p = p, n_true = n_true, r2 = r2,
      seed = 100L + r)
    sel <- fs_select(sim$problem, method, seed = r, ...)$selected
    length(setdiff(sel, sim$truth$support)) / max(length(sel), 1L)
  }, numeric(1L))
  c(fdr = mean(fdp), se = stats::sd(fdp) / sqrt(50))
}

test_that("mirror_ds keeps the empirical FDR near q over 50 replicates", {
  skip_if_not_installed("glmnet")
  # about 2 s; on the recorded run FDR 0.105, Monte Carlo SE 0.011. The
  # method claims no control (the paper's is asymptotic); this bounds how
  # far above q it may drift before the registry entry needs a second look.
  e <- empirical_fdr(.fs_method_mirror_ds(), n = 300L, p = 100L,
    n_true = 30L, r2 = 0.7)
  expect_lte(e[["fdr"]], 0.1 + 2 * e[["se"]])
  expect_lt(e[["se"]], 0.03)
})

test_that("mirror_mds keeps the empirical FDR under q over 50 replicates", {
  skip_if_not_installed("glmnet")
  # about 20 s (50 replicates of 20 splits); on the recorded run FDR 0.071,
  # Monte Carlo SE 0.009
  skip_on_cran()
  e <- empirical_fdr(.fs_method_mirror_mds(), n = 300L, p = 60L,
    n_true = 15L, r2 = 0.7, splits = 20L)
  expect_lte(e[["fdr"]], 0.1)
  expect_lt(e[["se"]], 0.03)
})

test_that("the same seed gives the same answer", {
  skip_if_not_installed("glmnet")
  pr <- fs_design(n = 200L, p = 20L, n_true = 5L, r2 = 0.5, seed = 2L)$problem
  mds <- .fs_method_mirror_mds()
  mds$tuning$splits <- 3L
  for (m in list(.fs_method_mirror_ds(), mds)) {
    a <- fs_select(pr, m, seed = 11L)
    b <- fs_select(pr, m, seed = 11L)
    expect_identical(a$selected, b$selected, label = m$id)
    expect_identical(a$scores, b$scores, label = m$id)
  }
})

test_that("bad tuning values stop with a message naming the argument", {
  pr <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)$problem
  for (m in list(.fs_method_mirror_ds(), .fs_method_mirror_mds())) {
    expect_error(fs_select(pr, m, fdr = 0), "`fdr`")
    expect_error(fs_select(pr, m, fdr = 1), "`fdr`")
    expect_error(fs_select(pr, m, fdr = c(0.1, 0.2)), "`fdr`")
    expect_error(fs_select(pr, m, mirror = "max"), "`mirror`")
    expect_error(fs_select(pr, m, mirror = 1), "`mirror`")
    expect_error(fs_select(pr, m, nfolds = 2L), "`nfolds`")
    expect_error(fs_select(pr, m, nfolds = 51L), "`nfolds`")
    expect_error(fs_select(pr, m, nfolds = 5.5), "`nfolds`")
  }
  mds <- .fs_method_mirror_mds()
  expect_error(fs_select(pr, mds, splits = 0L), "`splits`")
  expect_error(fs_select(pr, mds, splits = 2.5), "`splits`")
  expect_error(fs_select(pr, mds, splits = "a"), "`splits`")
})

test_that("a constant column is not selected and does not stop the method", {
  skip_if_not_installed("glmnet")
  pr <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)$problem
  pr$x[, 4L] <- 1
  res <- fs_select(pr, .fs_method_mirror_ds(), seed = 1L)
  expect_identical(res$status, "selected")
  expect_false(4L %in% res$selected)
  expect_identical(res$scores[4L], 0)
})

test_that("each mirror statistic runs on the declared family", {
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.5, seed = 2L)
  mds <- .fs_method_mirror_mds()
  mds$tuning$splits <- 3L
  for (m in list(.fs_method_mirror_ds(), mds)) {
    expect_identical(m$families, "gaussian")
    for (f in c("sum", "min", "product")) {
      res <- fs_select(sim$problem, m, mirror = f, seed = 4L)
      lab <- paste(m$id, f)
      expect_identical(res$status, "selected", label = lab)
      expect_length(res$scores, 10L)
    }
  }
})

test_that("neither method claims FDR control; both declare backend, route", {
  expect_identical(.fs_method_mirror_ds()$controls, NA_character_)
  expect_identical(.fs_method_mirror_mds()$controls, NA_character_)
  for (m in list(.fs_method_mirror_ds(), .fs_method_mirror_mds())) {
    expect_identical(m$route, "whitened")
    expect_identical(m$carries, character(0L))
    expect_identical(m$backend, "glmnet")
    expect_identical(m$maturity, "established")
    expect_equal(m$tuning$fdr, 0.1)
    expect_identical(m$tuning$mirror, "sum")
    expect_equal(m$tuning$nfolds, formals(glmnet::cv.glmnet)$nfolds)
  }
  expect_identical(.fs_method_mirror_mds()$tuning$splits, 50L)
})

test_that("a binomial problem and a problem with groups are declined", {
  bin <- fs_design(n = 120L, p = 8L, n_true = 2L, family = "binomial",
    seed = 1L)
  grp <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  for (m in list(.fs_method_mirror_ds(), .fs_method_mirror_mds())) {
    expect_identical(fs_select(bin, m)$status, "declined", label = m$id)
    res <- fs_select(grp, m)
    expect_identical(res$status, "declined", label = m$id)
    expect_identical(res$reason_code, "selection_method_route_unavailable",
      label = m$id)
  }
})
