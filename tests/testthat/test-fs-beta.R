# Stated coefficients: `beta =` and `scale =` in fs_design() and fs_implant().

beta_x <- function(n = 20000L) {
  withr::with_seed(11L, matrix(stats::rnorm(n * 3L), ncol = 3L,
    dimnames = list(NULL, c("a", "b", "c"))))
}

within_4se <- function(fit, stated) {
  est <- stats::coef(summary(fit))
  rows <- paste0("x", names(stated))
  all(abs(est[rows, 1L] - stated) < 4 * est[rows, 2L])
}

test_that("fs_design() recovers each stated coefficient", {
  stated <- c(x2 = 0.5, x5 = -0.3)
  d <- fs_design(n = 20000L, p = 6L, beta = stated, seed = 1L)
  expect_identical(d$truth$support, c(2L, 5L))
  expect_identical(d$truth$beta, c(0, 0.5, 0, 0, -0.3, 0))
  x <- d$problem$x
  colnames(x) <- sub("^x", "", colnames(x))
  fit <- stats::lm(d$problem$y ~ x)
  names(stated) <- sub("^x", "", names(stated))
  expect_true(within_4se(fit, stated))
})

test_that("fs_implant() recovers each stated coefficient in every family", {
  x <- beta_x()
  stated <- c(a = 0.3, c = -0.2)
  y <- withr::with_seed(12L, stats::rnorm(nrow(x), mean = 4, sd = 2))
  sim <- fs_implant(x, y, beta = stated, seed = 2L)
  expect_true(within_4se(stats::lm(sim$problem$y ~ x), stated))
  for (f in c("binomial", "poisson")) {
    sim <- fs_implant(x, family = f, beta = stated, seed = 3L)
    fit <- stats::glm(sim$problem$y ~ x, family = f)
    expect_true(within_4se(fit, stated), label = f)
  }
  sim <- fs_implant(x, y, mode = "spike", beta = stated, seed = 4L)
  fixed <- drop(x %*% sim$truth$beta)
  expect_equal(sim$problem$y - y, fixed - mean(fixed), tolerance = 1e-12)
})

test_that("scale = \"sd\" is per SD of the column and of the unplanted outcome", {
  x <- beta_x(2000L)
  x[, "b"] <- 2 * (x[, "b"] - mean(x[, "b"])) / stats::sd(x[, "b"])
  sim <- fs_implant(x, beta = c(b = 0.5), scale = "sd", seed = 1L)
  expect_equal(sim$truth$beta, c(0, 0.25, 0), tolerance = 1e-12)
  y <- withr::with_seed(5L, stats::rnorm(nrow(x), sd = 3))
  sim <- fs_implant(x, y, beta = c(b = 0.5), scale = "sd", seed = 1L)
  expect_equal(sim$truth$beta[2L], 0.5 * stats::sd(y) / 2, tolerance = 1e-12)
  d <- fs_design(n = 500L, p = 3L, beta = c(x1 = 0.4), scale = "sd",
    seed = 1L)
  expect_equal(d$truth$beta[1L], 0.4 / stats::sd(d$problem$x[, 1L]),
    tolerance = 1e-12)
})

test_that("the record keeps the stated effects, not the sizing arguments", {
  sim <- fs_implant(beta_x(100L), beta = c(a = 1), seed = 1L)
  expect_identical(sim$truth$spec$beta, c(a = 1, b = 0, c = 0))
  expect_identical(sim$truth$spec$scale, "raw")
  expect_false(any(c("n_true", "r2", "support", "effects") %in%
    names(sim$truth$spec)))
  d <- fs_design(n = 50L, p = 4L, beta = c(x3 = 1), seed = 1L)
  expect_false(any(c("n_true", "r2", "tail") %in% names(d$truth$spec)))
  expect_identical(d$truth$spec$scale, "raw")
})

test_that("stated coefficients are refused where they cannot apply", {
  x <- beta_x(100L)
  expect_error(fs_implant(x, beta = c(a = 1), n_true = 2L, r2 = 0.2,
    seed = 1L), "so `n_true` and `r2` cannot be given with it. Drop them")
  expect_error(fs_design(n = 50L, p = 5L, beta = c(x1 = 1), tail = 0.2,
    seed = 1L), "so `tail` cannot be given with it. Drop it")
  expect_error(fs_implant(x, scale = "sd", seed = 1L),
    "`scale` applies to `beta`")
  expect_error(fs_design(n = 50L, p = 5L, scale = "sd", seed = 1L),
    "`scale` applies to `beta`")
  expect_error(fs_design(n = 50L, p = 5L, beta = c(x1 = 1), n_pairs = 1L,
    r2_pair = 0.1, seed = 1L), "does not combine with pairs")
  expect_error(fs_implant(x, beta = c(a = 1), n_nonlinear = 1L, seed = 1L),
    "does not combine with pairs, shapes or a confounder")
  y <- x[, 1L]
  expect_error(fs_implant(x, y, mode = "null", beta = c(a = 1), seed = 1L),
    "plants nothing, so `beta` cannot be given")
  expect_error(fs_implant(x, beta = c(z = 1), seed = 1L),
    "names `z`, not a column of `x`. Its columns are a, b, c")
  expect_error(fs_implant(x, beta = c(a = 0), seed = 1L),
    "no non-zero coefficient")
  expect_error(fs_implant(x, beta = c(1, 2), seed = 1L),
    "named numeric vector")
  x[, "c"] <- 1
  expect_error(fs_implant(x, beta = c(c = 1), scale = "sd", seed = 1L),
    "`c` is constant over the rows")
})

test_that("the support of stated coefficients is a plain index vector", {
  sim <- fs_implant(beta_x(100L), beta = c(c = 1, a = 2), seed = 1L)
  expect_identical(sim$truth$support, c(1L, 3L))
})

test_that("fs_grid() takes a beta as one value and crosses a list of them", {
  x <- beta_x(100L)
  one <- fs_grid(fs_implant, x = x, beta = c(a = 0.3, b = 0.2))
  expect_identical(nrow(one), 1L)
  expect_identical(attr(one, "mechanisms")[[1L]]$args$beta,
    c(a = 0.3, b = 0.2))
  two <- fs_grid(fs_implant, x = x, beta = list(c(a = 0.3), c(b = 0.6)))
  expect_identical(nrow(two), 2L)
  study <- fs_study(aims = "stated effects", data = one,
    methods = "marginal_bh", target = "support", n_sim = 2L, seed = 1L)
  run <- fs_run(study)
  expect_true(all(run$performance$mechanism == one$mechanism))
})
