# summary() of a simulated dataset: requested against realised.

summary_real <- function() {
  fs_design(n = 150L, p = 12L, n_true = 0L, n_groups = 10L, r2 = 0,
    r2_group = 0.3, seed = 1L)$problem
}

test_that("an exact fs_design() share is realised exactly", {
  s <- summary(fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.4,
    seed = 1L))
  expect_identical(s$shares$part, "fixed")
  expect_identical(s$shares$requested, 0.4)
  expect_equal(s$shares$realised, 0.4, tolerance = 1e-12)
  expect_null(s$real_y)
  out <- utils::capture.output(print(s))
  expect_true(any(grepl("fixed +0.4 +0.4$", out)))
  expect_false(any(grepl("Real outcome", out)))
})

test_that("the outcome block gives the prevalence or the mean count", {
  real <- summary_real()
  sim <- fs_implant(real$x, family = "binomial", n_true = 2L,
    prevalence = 0.2, seed = 2L)
  s <- summary(sim)
  expect_identical(s$outcome[["prevalence"]], mean(sim$problem$y))
  sim <- fs_implant(real$x, family = "poisson", n_true = 2L, seed = 3L)
  expect_identical(summary(sim)$outcome[["mean_count"]], mean(sim$problem$y))
})

test_that("an implant on y shows y beside the planted outcome", {
  real <- summary_real()
  sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 3L,
    r2 = 0.3, seed = 4L)
  s <- summary(sim)
  expect_identical(s$real_y[["mean"]], mean(real$y))
  expect_identical(s$real_y[["sd"]], stats::sd(real$y))
  expect_true(is.na(s$shares$requested[s$shares$part == "group"]))
  expect_equal(s$shares$realised[s$shares$part == "fixed"], 0.3,
    tolerance = 1e-12)
  expect_true(any(grepl("^Real outcome y: mean",
    utils::capture.output(print(s)))))
  spike <- fs_implant(real$x, real$y, mode = "spike", n_true = 2L,
    r2 = 0.2, seed = 5L)
  expect_identical(summary(spike)$real_y[["max"]], max(real$y))
})

test_that("stated coefficients have no requested share", {
  real <- summary_real()
  s <- summary(fs_implant(real$x, beta = c(x1 = 0.5), seed = 6L))
  expect_true(is.na(s$shares$requested[s$shares$part == "fixed"]))
})

test_that("a causal draw has no fixed part, and correlations need two terms", {
  x <- matrix(sin(seq_len(200L)), ncol = 2L)
  s <- summary(fs_plant(x, rep(c(0, 1), 50L), effect = 0.4, seed = 7L))
  expect_false("fixed" %in% s$shares$part)
  expect_null(s$correlation)
  real <- summary_real()
  s <- summary(fs_implant(real$x, n_true = 3L, seed = 8L))
  expect_identical(dim(s$correlation), c(3L, 3L))
})
