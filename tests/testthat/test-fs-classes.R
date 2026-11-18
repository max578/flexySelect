# fs_problem() and the fs_sim shape check.

test_that("fs_problem() names columns and puts each in its own block", {
  x <- matrix(as.numeric(1:12), nrow = 4L)
  prob <- fs_problem(c(1, 2, 3, 4), x)
  expect_s3_class(prob, "fs_problem")
  expect_identical(prob$meta$name, c("x1", "x2", "x3"))
  expect_identical(prob$meta$block, 1:3)
  expect_output(print(prob), "3 candidate predictors in 3 blocks")
})

test_that("fs_problem() refuses responses that do not fit the family", {
  x <- matrix(stats::rnorm(8L), nrow = 4L)
  expect_error(fs_problem(c(0, 1, 2, 1), x, family = "binomial"), "0 and 1")
  expect_error(fs_problem(c(0, 1.5, 2, 1), x, family = "poisson"),
    "whole numbers")
  expect_error(fs_problem(c(1, 2, 3), x), "one value per row")
  expect_error(fs_problem(c(1, NA, 3, 4), x), "missing")
  expect_error(fs_problem(1:4, data.frame(a = 1:4)), "numeric matrix")
})

test_that("an fs_sim refuses a truth with effects off its support", {
  prob <- fs_problem(c(1, 2, 3, 4), matrix(stats::rnorm(8L), nrow = 4L))
  truth <- flexySelect:::.new_fs_truth(
    support = 1L, beta = c(1, 0.5), intercept = 0,
    variance = c(fixed = 1, group = 0, residual = 1), spec = list()
  )
  expect_error(flexySelect:::.new_fs_sim(prob, truth), "zero off its support")
})

test_that("an fs_sim prints its problem and its truth", {
  sim <- fs_design(n = 50L, p = 10L, n_true = 2L, r2 = 0.5, seed = 1L)
  expect_s3_class(sim, "fs_sim")
  expect_output(
    print(sim),
    "2 true predictors; variance explained by the fixed part 0.5"
  )
})
