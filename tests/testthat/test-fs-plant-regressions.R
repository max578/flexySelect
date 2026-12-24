# What fs_plant() refuses: a group share without groups, and a seed that makes
# the outcome's noise a copy of the data.

test_that("a group share without groups is refused", {
  x <- withr::with_seed(90001L, matrix(stats::rnorm(200L), ncol = 2L))
  trt <- rep(0:1, 50L)
  err <- tryCatch(fs_plant(x, trt, effect = 0, r2_group = 0.6, seed = 1L),
    error = identity)
  expect_s3_class(err, "error")
  expect_identical(err$reason_code, "causal_effect_grid_invalid")
  expect_match(conditionMessage(err), "needs `groups`", fixed = TRUE)
  # With groups the shares still add up to a unit variance.
  g <- rep(1:20, each = 5L)
  sim <- fs_plant(x, trt, effect = 0, r2_group = 0.6, groups = g, seed = 1L)
  expect_equal(sim$truth$variance, list(group = 0.6, residual = 0.4))
})

test_that("noise that repeats a predictor is refused", {
  trt <- rep(c("a", "b"), 50L)
  for (s in c(1L, 7L)) {
    set.seed(s)
    x <- matrix(stats::rnorm(200L), ncol = 2L)
    expect_error(fs_plant(x, trt, effect = 0.3, seed = s), "repeats x1",
      fixed = TRUE)
    # Rescaling the column leaves it a copy.
    expect_error(fs_plant(5 + 2 * x, trt, effect = 0.3, seed = s), "x1")
    expect_no_error(fs_plant(x, trt, effect = 0.3, seed = s + 100L))
  }
})

test_that("second-outcome noise and a drawn dose are checked as well", {
  trt <- rep(c("a", "b"), 50L)
  set.seed(3L)
  stats::rnorm(100L)
  x <- matrix(stats::rnorm(100L), ncol = 1L)
  expect_error(fs_plant(x, trt, effect = c(0.3, 0.2), rho = -0.4, seed = 3L),
    "repeats x1", fixed = TRUE)
  set.seed(4L)
  dose <- stats::rnorm(100L)
  expect_error(fs_plant(x, dose, effect = 0.3, seed = 4L),
    "repeats the treatment", fixed = TRUE)
})
