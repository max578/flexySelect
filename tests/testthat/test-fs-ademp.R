# The ADEMP layout of a benchmark: Monte Carlo standard errors from the
# formulas of Morris, White and Crowther (2019), Table 6, and the counts of
# cells that declined or failed.

ademp_sims <- function(n_sims = 5L) {
  lapply(seq_len(n_sims), function(r) {
    fs_design(n = 100L, p = 12L, n_true = 3L, r2 = 0.6, support = "first",
      signs = "positive", seed = r)
  })
}

# Three fixed selections: the true support, one false column added, nothing.
ademp_fixed <- fs_method("fixed_three", "Fixed by replicate",
  run = function(problem, tuning) {
    list(selected = tuning$sets[[tuning$which]])
  },
  tuning = list(sets = list(1:3, 1:4, integer(0L)), which = 1L))

ademp_error <- fs_method("always_error", "Fails on every problem",
  run = function(problem, tuning) stop("deliberate failure"))

ademp_decline <- fs_method("binomial_only", "Fits binomial responses only",
  run = function(problem, tuning) list(selected = 1L),
  families = "binomial")

ademp_unconverged <- fs_method("never_converges", "Selects without converging",
  run = function(problem, tuning) list(selected = 1:3, converged = FALSE))

test_that("the Monte Carlo SE of a mean is Morris's formula by hand", {
  v <- c(0.2, 0.5, 0.9, 0.4, 0.7)
  k <- length(v)
  by_hand <- sqrt(sum((v - mean(v))^2) / (k * (k - 1)))
  expect_equal(.fs_mcse_mean(v), by_hand)
  expect_equal(.fs_mcse_mean(v), stats::sd(v) / sqrt(k))
  expect_true(is.na(.fs_mcse_mean(0.3)))
})

test_that("the Monte Carlo SE of a proportion is Morris's formula by hand", {
  expect_equal(.fs_mcse_prop(0.3, 50L), sqrt(0.3 * 0.7 / 50))
  expect_equal(.fs_mcse_prop(0, 10L), 0)
  expect_true(is.na(.fs_mcse_prop(NA_real_, 0L)))
})

test_that("failures and declines are counted, never dropped", {
  sims <- ademp_sims(4L)
  bm <- fs_benchmark(sims, list("forward_stepwise", ademp_error,
    ademp_decline), seed = 1L)
  out <- fs_ademp(bm, "Counts of every cell.", sims)
  expect_s3_class(out, "fs_ademp")
  cells <- out$cells
  expect_identical(cells$n_cells, c(4L, 4L, 4L))
  expect_identical(cells$n_error[cells$method == "always_error"], 4L)
  expect_identical(cells$n_declined[cells$method == "binomial_only"], 4L)
  expect_identical(cells$n_selected[cells$method == "forward_stepwise"], 4L)
  expect_identical(cells$n_selected + cells$n_declined + cells$n_error,
    cells$n_cells)
  # A method with no selected cell still has its rows, with no estimate.
  none <- out$performance[out$performance$method == "always_error", ]
  expect_true(nrow(none) > 0L)
  expect_true(all(is.na(none$estimate)))
  expect_true(all(none$n == 0L))
})

test_that("cells that did not converge are counted and still scored", {
  sims <- ademp_sims(4L)
  bm <- fs_benchmark(sims, list(ademp_unconverged, "forward_stepwise",
    ademp_error), seed = 1L)
  cells <- fs_ademp(bm, "Non-convergence counted.", sims)$cells
  expect_identical(cells$n_not_converged, c(4L, 0L, 0L))
  expect_identical(cells$n_selected[cells$method == "never_converges"], 4L)
  perf <- fs_ademp(bm, "Non-convergence counted.", sims)$performance
  tpr <- perf[perf$method == "never_converges" & perf$measure == "tpr", ]
  expect_equal(tpr$n, 4)
  expect_equal(tpr$estimate, 1)
})

test_that("the measures and their SEs follow from the cells by hand", {
  sims <- ademp_sims(6L)
  # Two cells find the support, two add a false column, two select nothing.
  which_set <- c(1L, 1L, 2L, 2L, 3L, 3L)
  bm <- fs_benchmark(sims[1L], list(ademp_fixed), seed = 1L)
  results <- lapply(seq_along(sims), function(r) {
    fs_select(sims[[r]], ademp_fixed, which = which_set[[r]])
  })
  bm$results <- results
  bm$status <- data.frame(replicate = seq_along(sims),
    method = "fixed_three", status = "selected", reason_code = NA_character_,
    message = NA_character_,
    n_selected = vapply(results, function(x) length(x$selected), integer(1L)),
    n_warnings = 0L, runtime = 0, stringsAsFactors = FALSE)
  bm$score <- NULL
  out <- fs_ademp(bm, "By hand.", sims)
  perf <- out$performance
  get <- function(measure) perf[perf$measure == measure, ]

  tpr <- c(1, 1, 1, 1, 0, 0)
  expect_equal(get("tpr")$estimate, mean(tpr))
  expect_equal(get("tpr")$mcse, sqrt(sum((tpr - mean(tpr))^2) / (6 * 5)))
  fdp <- c(0, 0, 0.25, 0.25, 0, 0)
  expect_equal(get("fdr")$estimate, mean(fdp))
  expect_equal(get("fdr")$mcse, sqrt(sum((fdp - mean(fdp))^2) / (6 * 5)))
  expect_equal(get("exact_support")$estimate, 2 / 6)
  expect_equal(get("exact_support")$mcse, sqrt((2 / 6) * (4 / 6) / 6))
  size <- c(3, 3, 4, 4, 0, 0)
  expect_equal(get("model_size")$estimate, mean(size))
  expect_equal(get("model_size")$mcse,
    sqrt(sum((size - mean(size))^2) / (6 * 5)))
  expect_true(all(perf$n == 6L))
})

test_that("mechanisms are read from the stored designs", {
  a <- ademp_sims(3L)
  b <- lapply(4:6, function(r) {
    fs_design(n = 100L, p = 12L, n_true = 2L, r2 = 0.3, seed = r)
  })
  sims <- c(a, b)
  bm <- fs_benchmark(sims, "forward_stepwise", seed = 2L)
  out <- fs_ademp(bm, c("Two designs.", "One method."), sims)
  expect_identical(out$data$mechanism, c("M1", "M2"))
  expect_identical(out$data$n_sims, c(3L, 3L))
  expect_identical(out$estimands$mean_size[out$estimands$truth_def ==
    "exact"], c(3, 2))
  expect_identical(out$methods$method, "forward_stepwise")
  expect_match(out$methods$tuning, "criterion=AIC")
  named <- fs_ademp(bm, "Named.", sims, mechanism = rep(c("a", "b"),
    each = 3L))
  expect_identical(named$cells$mechanism, c("a", "b"))
  expect_output(print.fs_ademp(out), "Data-generating mechanisms")
})

test_that("bad arguments are refused", {
  sims <- ademp_sims(2L)
  bm <- fs_benchmark(sims, "forward_stepwise", seed = 1L)
  expect_error(fs_ademp(list(), "a", sims), "fs_benchmark")
  expect_error(fs_ademp(bm, 1, sims), "aims")
  expect_error(fs_ademp(bm, "a", sims[1L]), "2 simulations")
  expect_error(fs_ademp(bm, "a", sims, mechanism = "x"), "mechanism")
})
