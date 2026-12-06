# fs_implant(): a negative binomial outcome, and a simulated outcome with
# nothing planted.

nb_x <- function(n) {
  withr::with_seed(31L, matrix(stats::rnorm(n * 4L), ncol = 4L,
    dimnames = list(NULL, paste0("c", 1:4))))
}

test_that("a negative binomial outcome is overdispersed counts", {
  sim <- fs_implant(nb_x(5000L), family = "negbin", n_true = 2L, r2 = 0.2,
    theta = 1.5, seed = 1L)
  y <- sim$problem$y
  expect_identical(sim$problem$family, "negbin")
  expect_true(all(y >= 0 & y == round(y)))
  expect_gt(stats::var(y), mean(y))
  expect_identical(sim$truth$spec$theta, 1.5)
  skip_if_not_installed("MASS")
  x <- nb_x(5000L)
  stated <- fs_implant(x, family = "negbin", beta = c(c2 = 0.4), seed = 2L)
  fit <- MASS::glm.nb(stated$problem$y ~ x)
  est <- stats::coef(summary(fit))["xc2", ]
  expect_lt(abs(est[[1L]] - 0.4), 4 * est[[2L]])
})

test_that("simulate with n_true = 0 and r2 = 0 plants nothing", {
  x <- nb_x(200L)
  y <- withr::with_seed(32L, stats::rnorm(200L, mean = 10, sd = 3))
  sim <- fs_implant(x, y, n_true = 0L, r2 = 0, seed = 1L)
  expect_identical(sim$truth$support, integer(0L))
  expect_true(all(sim$truth$beta == 0))
  expect_identical(sim$truth$variance[["fixed"]], 0)
  expect_equal(mean(sim$problem$y), 10, tolerance = 0.1)
})

test_that("the empty draw and theta are refused where they cannot apply", {
  x <- nb_x(100L)
  expect_error(fs_implant(x, n_true = 0L, seed = 1L),
    "Set `r2 = 0`, or set `n_true` to 1 or more")
  expect_error(fs_implant(x, n_true = 2L, r2 = 0, seed = 1L),
    "Set `r2` above 0, for example 0.3")
  expect_error(fs_implant(x, x[, 1L], mode = "spike", n_true = 0L, r2 = 0,
    seed = 1L), "`n_true` must be a positive whole number")
  expect_error(fs_implant(x, n_true = 1L, theta = 3, seed = 1L),
    "`theta` applies to a negative binomial outcome")
  expect_error(fs_implant(x, family = "negbin", n_true = 1L, theta = 0,
    seed = 1L), "`theta` must be one positive number")
})
