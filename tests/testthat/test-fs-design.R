# fs_design() against criterion 5: requested signal realised, requested
# correlation recovered, bit-reproducible from a seed, caller's random state
# untouched. Oracles are closed forms and base R's own distributions.

# Signal ----------------------------------------------------------------------

test_that("a Gaussian design realises the requested variance explained", {
  sim <- fs_design(n = 20000L, p = 40L, predictors = "ar1", rho = 0.6,
    n_true = 6L, r2 = 0.3, seed = 11L)
  fixed <- drop(sim$problem$x %*% sim$truth$beta)
  realised <- stats::var(fixed) / stats::var(sim$problem$y)
  expect_lt(abs(realised - 0.3), 0.02)
})

test_that("group intercepts take their requested share", {
  sim <- fs_design(n = 100000L, p = 20L, n_true = 4L, r2 = 0.3,
    n_groups = 1000L, r2_group = 0.2, seed = 12L)
  y <- sim$problem$y
  fixed <- drop(sim$problem$x %*% sim$truth$beta)
  group_mean <- stats::ave(y - fixed, sim$problem$groups)
  # Each group mean carries its 100 rows' residual noise; remove it.
  within <- stats::var(y - fixed - group_mean)
  between <- stats::var(group_mean) - within / 100
  expect_lt(abs(stats::var(fixed) / stats::var(y) - 0.3), 0.02)
  expect_lt(abs(between / stats::var(y) - 0.2), 0.02)
})

test_that("the logit residual variance is the variance of the logistic", {
  draws <- withr::with_seed(13L, stats::rlogis(2e6))
  expect_equal(stats::var(draws), flexySelect:::.fs_residual_variance(
    "binomial", 5, 2), tolerance = 0.01)
})

test_that("non-Gaussian designs scale the fixed part on the latent scale", {
  for (fam in c("binomial", "poisson", "negbin")) {
    sim <- fs_design(n = 5000L, p = 10L, n_true = 3L, r2 = 0.25,
      family = fam, seed = 14L)
    v <- sim$truth$variance
    fixed <- drop(sim$problem$x %*% sim$truth$beta)
    expect_equal(stats::var(fixed), v[["fixed"]], tolerance = 1e-10)
    expect_equal(v[["fixed"]] / sum(v), 0.25, tolerance = 1e-12)
  }
})

test_that("count designs reach the requested mean count", {
  for (fam in c("poisson", "negbin")) {
    sim <- fs_design(n = 50000L, p = 10L, n_true = 3L, r2 = 0.3,
      family = fam, count_mean = 4, seed = 15L)
    expect_equal(mean(sim$problem$y), 4, tolerance = 0.05)
  }
})

test_that("a null design has an empty support and no signal", {
  sim <- fs_design(n = 100L, p = 10L, n_true = 0L, r2 = 0, seed = 16L)
  expect_identical(sim$truth$support, integer(0L))
  expect_true(all(sim$truth$beta == 0))
})


# Correlation -----------------------------------------------------------------

test_that("each predictor law recovers its requested correlation", {
  n <- 20000L
  ar <- fs_design(n = n, p = 6L, predictors = "ar1", rho = 0.7,
    n_true = 1L, r2 = 0.1, seed = 21L)
  expect_lt(max(abs(stats::cor(ar$problem$x) - 0.7^abs(outer(1:6, 1:6, "-")))),
    0.03)

  bl <- fs_design(n = n, p = 6L, predictors = "block", rho = 0.5,
    block_size = 3L, n_true = 1L, r2 = 0.1, seed = 22L)
  target <- kronecker(diag(2L), matrix(0.5, 3L, 3L))
  diag(target) <- 1
  expect_lt(max(abs(stats::cor(bl$problem$x) - target)), 0.03)
  expect_identical(bl$problem$meta$block, c(1L, 1L, 1L, 2L, 2L, 2L))

  sigma <- matrix(c(1, -0.4, 0.2, -0.4, 1, 0.3, 0.2, 0.3, 1), 3L)
  us <- fs_design(n = n, p = 3L, predictors = "user", sigma = sigma,
    n_true = 1L, r2 = 0.1, seed = 23L)
  expect_lt(max(abs(stats::cor(us$problem$x) - sigma)), 0.03)
})

test_that("marker columns are 0/1/2 counts with frequencies inside `maf`", {
  sim <- fs_design(n = 20000L, p = 30L, markers = TRUE, maf = c(0.1, 0.4),
    n_true = 3L, r2 = 0.2, seed = 24L)
  x <- sim$problem$x
  expect_true(all(x %in% c(0, 1, 2)))
  freq <- colMeans(x) / 2
  expect_true(all(freq > 0.1 - 0.02 & freq < 0.4 + 0.02))
})


# Support placement -----------------------------------------------------------

test_that("support placement follows the block rule", {
  one <- fs_design(n = 50L, p = 40L, block_size = 10L, n_true = 4L,
    support = "one_per_block", r2 = 0.2, seed = 31L)
  expect_setequal(one$problem$meta$block[one$truth$support], 1:4)

  within <- fs_design(n = 50L, p = 40L, block_size = 10L, n_true = 4L,
    support = "within_block", r2 = 0.2, seed = 32L)
  expect_length(unique(within$problem$meta$block[within$truth$support]), 1L)

  expect_error(fs_design(n = 50L, p = 40L, block_size = 10L, n_true = 5L,
    support = "one_per_block", seed = 33L), "number of blocks")
  expect_error(fs_design(n = 50L, p = 40L, block_size = 10L, n_true = 11L,
    support = "within_block", seed = 34L), "block_size")
})


# Reproducibility -------------------------------------------------------------

test_that("the same seed gives the same object bit for bit", {
  a <- fs_design(n = 300L, p = 30L, predictors = "block", rho = 0.4,
    markers = TRUE, family = "negbin", n_groups = 10L, r2_group = 0.1,
    seed = 41L)
  b <- fs_design(n = 300L, p = 30L, predictors = "block", rho = 0.4,
    markers = TRUE, family = "negbin", n_groups = 10L, r2_group = 0.1,
    seed = 41L)
  expect_identical(a, b)
  c <- fs_design(n = 300L, p = 30L, predictors = "block", rho = 0.4,
    markers = TRUE, family = "negbin", n_groups = 10L, r2_group = 0.1,
    seed = 42L)
  expect_false(identical(a$problem$y, c$problem$y))
})

test_that("the caller's random state is left as it was found", {
  set.seed(51L)
  before <- .Random.seed
  fs_design(n = 100L, p = 10L, seed = 52L)
  expect_identical(.Random.seed, before)

  withr::local_preserve_seed()
  rm(".Random.seed", envir = globalenv())
  fs_design(n = 100L, p = 10L, seed = 53L)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})


# Arguments -------------------------------------------------------------------

test_that("bad arguments stop with a message naming the argument", {
  expect_error(fs_design(n = 100L, p = 10L), "`seed`")
  expect_error(fs_design(n = 100L, p = 10L, r2 = 0.7, n_groups = 5L,
    r2_group = 0.4, seed = 1L), "sum to less than 1")
  expect_error(fs_design(n = 100L, p = 10L, n_true = 0L, seed = 1L),
    "exactly when")
  expect_error(fs_design(n = 100L, p = 10L, r2_group = 0.2, seed = 1L),
    "n_groups")
  expect_error(fs_design(n = 100L, p = 10L, predictors = "ar1", rho = 1,
    seed = 1L), "between -1 and 1")
  expect_error(fs_design(n = 100L, p = 3L, n_true = 1L, predictors = "user",
    sigma = diag(2L), seed = 1L), "`sigma`")
  expect_error(fs_design(n = 100L, p = 10L, family = "poisson",
    count_mean = 0, seed = 1L), "positive")
})

test_that("a negative binomial draw has variance mu + mu^2 / theta", {
  # Nothing is planted, so the mean is `count_mean` in every row. A Poisson
  # draw has a ratio of 1/3 at theta = 2 and 1/9 at theta = 0.5. The Monte
  # Carlo SE of the ratio is about 0.007 and 0.012.
  for (theta in c(2, 0.5)) {
    d <- fs_design(n = 100000L, p = 1L, n_true = 0L, r2 = 0,
      family = "negbin", count_mean = 4, theta = theta, seed = 21L)
    expect_equal(stats::var(d$problem$y) / (4 + 4^2 / theta), 1,
      tolerance = 0.1, label = paste("theta", theta))
  }
})
