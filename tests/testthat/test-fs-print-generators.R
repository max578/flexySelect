test_that("the output of every generator prints", {
  x <- matrix(stats::rnorm(240L), ncol = 4L)
  y <- stats::rnorm(60L)
  dose <- rep(c(0, 40, 80, 120), each = 15L)
  sims <- list(
    design = fs_design(n = 60L, p = 6L, n_true = 2L, r2 = 0.3,
      n_pairs = 1L, r2_pair = 0.1, seed = 1L),
    tail = fs_design(n = 60L, p = 6L, n_true = 2L, r2 = 0.3, tail = 0.5,
      support = "first", seed = 1L),
    simulate = fs_implant(x, y, n_true = 1L, r2 = 0.3, seed = 1L),
    spike = fs_implant(x, y, mode = "spike", n_true = 1L, r2 = 0.3,
      seed = 1L),
    null = fs_implant(x, y, mode = "null", n_true = 1L, seed = 1L),
    decoys = fs_implant(x, y, mode = "decoys", n_true = 1L, seed = 1L),
    treatment = fs_plant(x, dose, effect = c(yield = 0.5, protein = 0.3),
      shape = c("optimum", "rise"), rho = -0.4, seed = 1L)
  )
  if (requireNamespace("dagitty", quietly = TRUE)) {
    sims$regime <- fs_plant(regime = "cinelli_1", n = 60L, seed = 1L)
  }
  for (nm in names(sims)) {
    expect_output(print(sims[[nm]]), "<fs_truth>", info = nm)
  }
  expect_output(print(sims$treatment), "planted treatment effect: yield at 40")
})


test_that("printed counts of one are singular", {
  sim <- fs_design(n = 50L, p = 1L, n_true = 1L, r2 = 0.3, seed = 1L)
  expect_output(print(sim), "1 candidate predictor in 1 block\n")
  expect_output(print(sim), "<fs_truth> 1 true predictor;")
})
