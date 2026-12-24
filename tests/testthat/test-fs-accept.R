# Acceptance of a clone: the statistics, their null calibration by halves
# of the real data, and the decision on clones built good and bad. The
# error rates over many clones are measured by review/accept_error_rates.R
# (criterion 7); here a few clones show the decision moves the right way.

accept_law <- function(seed, rho = 0.5, n_groups = 30L, r2_group = 0.2,
                       n = 300L) {
  fs_design(n = n, p = 6L, n_true = 2L, r2 = 0.4, predictors = "ar1",
    rho = rho, n_groups = n_groups, r2_group = r2_group, support = "first",
    signs = "positive", seed = seed)
}

test_that("a clone from the real law is accepted and broken ones are not", {
  real <- accept_law(1L)
  good <- fs_accept(real, accept_law(2L), n_null = 180L, seed = 1L)
  expect_s3_class(good, "fs_accept")
  expect_true(good$accepted)
  perm <- real
  perm$problem$x <- apply(real$problem$x, 2L, sample)
  bad <- fs_accept(real, perm, n_null = 180L, seed = 1L)
  expect_false(bad$accepted)
  expect_false(bad$table$pass[bad$table$statistic == "correlation"])
  flat <- fs_accept(real, accept_law(3L, rho = 0), n_null = 180L, seed = 1L)
  expect_false(flat$accepted)
})

test_that("every statistic is reported with its layer and threshold", {
  real <- accept_law(4L)
  res <- fs_accept(real, accept_law(5L), n_null = 180L, seed = 2L)
  expect_identical(res$table$statistic, c("margin", "moments", "correlation",
    "spectrum", "outcome_margin", "outcome_moments", "outcome_fit",
    "residual_shape", "group_share"))
  expect_identical(res$table$layer, c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 2L))
  expect_identical(res$table$pass, res$table$value <= res$table$threshold)
  expect_identical(dim(res$null), c(180L, 9L))
  # Predictors alone give layer 1 only.
  x_only <- fs_accept(real$problem$x, accept_law(5L)$problem$x, n_null = 180L,
    seed = 2L)
  expect_identical(unique(x_only$table$layer), 1L)
})

test_that("thresholds are the Bonferroni quantile of the null draws", {
  real <- accept_law(6L)
  res <- fs_accept(real, accept_law(7L), level = 0.1, n_null = 90L,
    seed = 3L)
  k <- nrow(res$table)
  q <- apply(res$null, 2L, stats::quantile, probs = 1 - 0.1 / k,
    names = FALSE, type = 8L)
  expect_equal(res$table$threshold, unname(q))
})

test_that("the statistics are on the scale free of sample sizes", {
  # Two samples of one law: the scaled Kolmogorov-Smirnov distance has the
  # same spread whether the samples hold 200 or 2000 rows.
  set.seed(1L)
  draw <- function(n) {
    vapply(seq_len(300L), function(r) {
      a <- list(x = matrix(stats::rnorm(n)), y = NULL, groups = NULL)
      b <- list(x = matrix(stats::rnorm(n)), y = NULL, groups = NULL)
      .fs_accept_stats(a, b)[["margin"]]
    }, numeric(1L))
  }
  small <- stats::median(draw(200L))
  large <- stats::median(draw(2000L))
  expect_lt(abs(small - large) / large, 0.15)
})

test_that("the null splits run by whole groups", {
  real <- accept_law(8L)$problem
  side <- list(x = real$x, y = real$y, groups = real$groups)
  set.seed(2L)
  half <- .fs_accept_half(side)
  by_group <- tapply(half, real$groups, function(v) length(unique(v)))
  expect_true(all(by_group == 1L))
  expect_identical(sum(tapply(half, real$groups, all)),
    nlevels(real$groups) %/% 2L)
})

test_that("fs_accept() repeats from a seed and leaves the caller's stream", {
  real <- accept_law(9L)
  clone <- accept_law(10L)
  set.seed(5L)
  before <- .Random.seed
  a <- fs_accept(real, clone, n_null = 180L, seed = 4L)
  expect_identical(.Random.seed, before)
  expect_identical(a, fs_accept(real, clone, n_null = 180L, seed = 4L))
})

test_that("fs_accept() checks its arguments", {
  real <- accept_law(11L)
  clone <- accept_law(12L)
  expect_error(fs_accept(real, clone), "seed")
  expect_error(fs_accept(real, clone$problem$x[, 1:3], seed = 1L), "columns")
  expect_error(fs_accept(real, clone, level = 0, seed = 1L), "level")
  expect_error(fs_accept(real, clone, n_null = 5L, seed = 1L), "n_null")
  expect_error(fs_accept(list(1), clone, seed = 1L), "fs_problem")
})

test_that("an implanted clone can be accepted and scored", {
  real <- accept_law(13L)
  sim <- fs_implant(real$problem$x, real$problem$y,
    groups = real$problem$groups, n_true = 2L, r2 = 0.4, seed = 1L)
  res <- fs_accept(real, sim, n_null = 180L, seed = 1L)
  expect_true(all(res$table$pass[res$table$layer == 1L]))
})
