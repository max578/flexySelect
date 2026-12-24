test_that("the result of a selector prints its columns, and a decline its reason", {
  sim <- fs_design(n = 60L, p = 12L, n_true = 2L, r2 = 0.6, seed = 1L)
  pick <- function(k) {
    fs_method("pick", "Pick", families = "gaussian",
      run = function(problem, tuning) list(selected = seq_len(k)))
  }
  expect_output(print(fs_select(sim, pick(2L))),
    "<fs_result> pick: 2 columns selected (1, 2)", fixed = TRUE)
  expect_output(print(fs_select(sim, pick(0L))), "pick: 0 columns selected")
  expect_output(print(fs_select(sim, pick(12L))), "9, 10, ...)", fixed = TRUE)
  counts <- fs_problem(rep(0:3, 15L), sim$problem$x, family = "poisson")
  expect_output(print(fs_select(counts, pick(1L))),
    "<fs_result> pick: declined \\[selection_[a-z_]+\\]")
})

test_that("a benchmark prints the count of each status by method", {
  sims <- lapply(1:3, function(s) {
    fs_design(n = 60L, p = 5L, n_true = 1L, r2 = 0.5, seed = s)
  })
  stops <- fs_method("stops", "Stops", run = function(problem, tuning) {
    stop("no fit")
  })
  bench <- fs_benchmark(sims, methods = list("marginal_bh", stops), seed = 1L)
  out <- capture.output(print(bench))
  expect_identical(out[[1L]], "<fs_benchmark> 2 methods by 3 simulations")
  expect_match(out, "marginal_bh +3 +0 +0", all = FALSE)
  expect_match(out, "stops +0 +0 +3", all = FALSE)
})

test_that("a regime prints its effect and what identifies it", {
  skip_if_not_installed("dagitty")
  coef <- c("Z->X" = 0.5, "Z->Y" = 0.4, "X->Y" = 0.2)
  shown <- fs_regime("dag { Z -> X ; Z -> Y ; X -> Y }", coef = coef)
  expect_output(print(shown),
    "3 nodes (0 latent), 3 edges; total effect of X on Y = 0.2", fixed = TRUE)
  expect_output(print(shown), "identified by adjusting for {Z}", fixed = TRUE)
  hidden <- fs_regime("dag { Z [latent] ; Z -> X ; Z -> Y ; X -> Y }",
    coef = coef)
  expect_output(print(hidden), "not identified by adjustment")
})

test_that("a role score prints its replicates and its table", {
  skip_if_not_installed("dagitty")
  sims <- lapply(1:2, function(s) {
    fs_plant(regime = "cinelli_1", n = 60L, seed = s)
  })
  score <- fs_score(sims, selected = list(1L, integer(0)), by = "role")
  expect_output(print(score), "<fs_role_score> 2 replicates\n.*kept")
  expect_output(print(fs_score(sims[[1L]], 1L, by = "role")),
    "<fs_role_score> 1 replicate\n")
})

test_that("the acceptance of a clone prints the verdict, the level and the splits", {
  draw <- function(seed) {
    withr::with_seed(seed, as.data.frame(matrix(stats::rnorm(200L), ncol = 2L)))
  }
  real <- draw(2L)
  clone <- draw(3L)
  res <- fs_accept(real, clone, seed = 1L)
  expect_output(print(res), paste0("<fs_accept> clone (accepted|rejected) at ",
    "level ", format(res$level), " \\(", res$n_null, " null splits\\)"))
  expect_output(print(res), paste(names(res$table), collapse = " +"))
})
