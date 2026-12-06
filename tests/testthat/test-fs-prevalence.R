# A binomial outcome planted at a stated prevalence.

prev_x <- function(n) {
  withr::with_seed(21L, matrix(stats::rnorm(n * 4L), ncol = 4L,
    dimnames = list(NULL, paste0("c", 1:4))))
}

test_that("the mean success probability equals the prevalence", {
  d <- fs_design(n = 400L, p = 8L, family = "binomial", n_true = 3L,
    r2 = 0.4, n_groups = 10L, r2_group = 0.2, prevalence = 0.1, seed = 1L)
  expect_equal(mean(stats::plogis(d$truth$eta)), 0.1, tolerance = 1e-8)
  x <- prev_x(400L)
  sim <- fs_implant(x, family = "binomial", n_true = 2L, r2 = 0.3,
    prevalence = 0.2, seed = 2L)
  expect_equal(mean(stats::plogis(sim$truth$eta)), 0.2, tolerance = 1e-8)
  sim <- fs_implant(x, family = "binomial", beta = c(c1 = 1, c3 = -0.5),
    prevalence = 0.05, seed = 3L)
  expect_equal(mean(stats::plogis(sim$truth$eta)), 0.05, tolerance = 1e-8)
})

test_that("the realised prevalence is within 4 Monte Carlo SE at n = 20 000", {
  n <- 20000L
  se <- sqrt(0.15 * 0.85 / n)
  d <- fs_design(n = n, p = 5L, family = "binomial", n_true = 2L, r2 = 0.3,
    prevalence = 0.15, seed = 4L)
  expect_lt(abs(mean(d$problem$y) - 0.15), 4 * se)
  sim <- fs_implant(prev_x(n), family = "binomial", n_true = 2L, r2 = 0.3,
    prevalence = 0.15, seed = 5L)
  expect_lt(abs(mean(sim$problem$y) - 0.15), 4 * se)
})

test_that("the record keeps the prevalence", {
  d <- fs_design(n = 100L, p = 5L, family = "binomial", n_true = 1L,
    prevalence = 0.3, seed = 1L)
  expect_identical(d$truth$spec$prevalence, 0.3)
  expect_false("intercept" %in% names(d$truth$spec))
})

test_that("prevalence is refused where it cannot apply", {
  x <- prev_x(100L)
  expect_error(fs_design(n = 100L, p = 5L, prevalence = 0.2, seed = 1L),
    "applies to a binomial outcome. Set `family = \"binomial\"`")
  expect_error(fs_design(n = 100L, p = 5L, family = "binomial",
    intercept = -1, prevalence = 0.2, seed = 1L),
    "`intercept` cannot be given with it")
  expect_error(fs_implant(x, as.numeric(x[, 1L] > 0), family = "binomial",
    n_true = 1L, prevalence = 0.2, seed = 1L), "`y` already sets it")
  expect_error(fs_implant(x, family = "binomial", n_true = 1L,
    prevalence = 1, seed = 1L), "one number in \\(0, 1\\)")
})
