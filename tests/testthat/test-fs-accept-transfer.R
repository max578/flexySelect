# Acceptance layer 3: the observables of a selector panel, Kendall's tau
# between their rankings on two sides (Stolte et al. 2025), and the
# threshold from half-splits of the real data.

transfer_top <- function(k) {
  fs_method(paste0("top", k), paste("Top", k, "by marginal correlation"),
    run = function(problem, tuning) {
      r <- abs(stats::cor(problem$x, problem$y))[, 1L]
      list(selected = order(r, decreasing = TRUE)[seq_len(tuning$k)])
    },
    tuning = list(k = k))
}

transfer_panel <- function() {
  list("marginal_bh", "forward_stepwise", transfer_top(2L), transfer_top(4L))
}

transfer_sim <- function(seed, n = 80L) {
  fs_design(n = n, p = 8L, n_true = 3L, r2 = 0.5, support = "first",
    signs = "positive", seed = seed)
}

test_that("tau is 1 - 2K with ties counting one half, by hand", {
  expect_equal(.fs_kendall_tau(1:5, c(2, 4, 6, 8, 10)), 1)
  expect_equal(.fs_kendall_tau(1:5, 5:1), -1)
  # Pairs (1,2) tied on the second side, (1,3) and (2,3) concordant.
  expect_equal(.fs_kendall_tau(c(1, 2, 3), c(1, 1, 3)), 1 - 2 * 0.5 / 3)
  # A pair tied on both sides is ordered alike.
  expect_equal(.fs_kendall_tau(c(1, 1, 3), c(5, 5, 7)), 1)
  # Without ties it is Kendall's tau-a, as in stats::cor().
  u <- c(3.1, 0.2, 5.5, 1.7, 4.4, 2.0)
  v <- c(2.9, 1.1, 4.0, 0.5, 6.2, 2.2)
  expect_equal(.fs_kendall_tau(u, v), stats::cor(u, v, method = "kendall"))
  # No ranking on one side, or too few methods, gives no tau.
  expect_true(is.na(.fs_kendall_tau(c(1, 2, 3), c(4, 4, 4))))
  expect_true(is.na(.fs_kendall_tau(1:2, 1:2)))
})

test_that("the Jaccard index is |a n b| / |a u b|, by hand", {
  expect_equal(.fs_jaccard(c(1L, 2L, 3L), c(2L, 3L, 4L)), 2 / 4)
  expect_equal(.fs_jaccard(1L, 2L), 0)
  expect_equal(.fs_jaccard(integer(0L), integer(0L)), 1)
})

test_that("observables come one row per method by observable", {
  sim <- transfer_sim(1L)
  obs <- .fs_transfer_observables(sim$problem, transfer_panel(), seed = 1L,
    n_halves = 3L, n_folds = 3L)
  expect_identical(nrow(obs), 4L * 5L)
  expect_setequal(unique(obs$observable), c("cv_deviance", "stability",
    "model_size", "agreement", "decoy_fd"))
  size <- obs$value[obs$observable == "model_size"]
  expect_identical(size[3:4], c(2, 4))
  expect_true(all(obs$failed == 0L))
  expect_true(all(obs$value[obs$observable == "cv_deviance"] > 0))
  # The two top-k methods agree as the Jaccard index says.
  top <- lapply(c(2L, 4L), function(k) {
    r <- abs(stats::cor(sim$problem$x, sim$problem$y))[, 1L]
    order(r, decreasing = TRUE)[seq_len(k)]
  })
  expect_equal(.fs_jaccard(top[[1L]], top[[2L]]), 0.5)
  # The same seed gives the same observables.
  again <- .fs_transfer_observables(sim$problem, transfer_panel(), seed = 1L,
    n_halves = 3L, n_folds = 3L)
  expect_identical(obs, again)
})

test_that("a failing method leaves its values missing and counted", {
  broken <- fs_method("broken", "Fails", run = function(problem, tuning) {
    stop("deliberate failure")
  })
  obs <- .fs_transfer_observables(transfer_sim(2L)$problem,
    c(transfer_panel(), list(broken)), seed = 2L, n_halves = 2L,
    n_folds = 2L)
  mine <- obs[obs$method == "broken", ]
  expect_true(all(is.na(mine$value)))
  expect_true(all(mine$failed > 0L))
})

test_that("a side against itself has d = 0, and d is 1 - mean tau", {
  sim <- transfer_sim(3L)
  same <- fs_transfer(sim, sim, transfer_panel(), seed = 3L, n_halves = 2L,
    n_folds = 2L)
  expect_s3_class(same, "fs_transfer")
  expect_equal(same$d, 0)
  other <- fs_transfer(sim, transfer_sim(4L), transfer_panel(), seed = 3L,
    n_halves = 2L, n_folds = 2L)
  tau <- other$table$tau
  expect_equal(other$d, 1 - mean(tau[!is.na(tau)]))
  # Observables already computed stand in for a side.
  reuse <- fs_transfer(other$observables$real, other$observables$clone,
    transfer_panel(), seed = 3L)
  expect_identical(reuse$d, other$d)
  expect_output(print.fs_transfer(other), "d = ")
})

test_that("the threshold is the 1 - level quantile over half-splits", {
  sim <- transfer_sim(5L, n = 120L)
  res <- fs_transfer(sim, transfer_sim(6L, n = 120L), transfer_panel(),
    seed = 5L, n_halves = 2L, n_folds = 2L, level = 0.2, n_null = 5L)
  expect_length(res$null, 5L)
  expect_equal(res$threshold, stats::quantile(res$null, 0.8, names = FALSE,
    type = 8L))
  expect_identical(res$pass, res$d <= res$threshold)
})

test_that("bad arguments are refused", {
  sim <- transfer_sim(1L)
  expect_error(fs_transfer(sim, sim, transfer_panel()[1:2], seed = 1L),
    "at least three")
  expect_error(fs_transfer(sim, sim, transfer_panel()), "seed")
  expect_error(fs_transfer(sim, sim, transfer_panel(), seed = 1L,
    n_folds = 1L), "n_folds")
  bin <- fs_design(n = 80L, p = 6L, n_true = 2L, family = "binomial",
    seed = 1L)
  expect_error(fs_transfer(bin, bin, transfer_panel(), seed = 1L),
    "Gaussian")
})
