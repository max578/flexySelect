# summary() of a simulated dataset: every requested share is comparable with
# the realised one beside it, and every planted term has its own share.

sum_x <- function(n = 4000L, p = 3L) {
  withr::with_seed(61L, matrix(stats::rnorm(n * p), ncol = p,
    dimnames = list(NULL, letters[seq_len(p)])))
}

test_that("requested shares with stated effects are of the reported total", {
  d <- fs_design(n = 4000L, p = 4L, beta = c(x1 = 2), n_groups = 400L,
    r2_group = 0.3, slope = 2L, r2_slope = 0.1, seed = 1L)
  # Without main effects the total is 1 / 0.6, of which the groups take 0.3
  # and the slope 0.1; the main effects then add their own variance.
  before <- 1 / 0.6
  total <- before + stats::var(2 * d$problem$x[, 1L])
  s <- summary(d)$shares
  requested <- stats::setNames(s$requested, s$part)
  expect_true(is.na(requested[["fixed"]]))
  expect_equal(requested[["group"]], 0.3 * before / total)
  expect_equal(requested[["slope"]], 0.1 * before / total)
  x <- sum_x()
  sim <- fs_implant(x, beta = c(a = 2), groups = rep(1:400, 10L),
    r2_group = 0.3, seed = 2L)
  s <- summary(sim)$shares
  before <- 1 / 0.7
  expect_equal(s$requested[s$part == "group"],
    0.3 * before / (before + stats::var(2 * x[, "a"])))
})

test_that("a spike's realised share is of the new outcome's variance", {
  x <- sum_x(200L)
  y <- drop(x %*% c(1, 1, 1))
  sim <- fs_implant(x, y, mode = "spike", n_true = 3L, r2 = 0.3,
    signs = "positive", seed = 1L)
  planted <- drop(x %*% sim$truth$beta)
  share <- stats::var(planted) / stats::var(y + planted)
  # The planted part follows y here, so it explains far less than its request.
  expect_lt(share, 0.2)
  s <- summary(sim)$shares
  expect_equal(s$realised, share)
  expect_equal(s$requested, 0.3)
  expect_output(print(sim), "nominal")
})

test_that("each planted term has its share of variance in the summary", {
  x <- sum_x(200L)
  x[, "b"] <- x[, "b"] / 5
  sim <- fs_implant(x, n_true = 3L, r2 = 0.3, n_nonlinear = 1L,
    shape = "threshold", seed = 3L)
  terms <- summary(sim)$terms
  expect_identical(terms$term, sim$truth$terms)
  linear <- terms$form == "linear"
  expect_identical(sum(linear), 2L)
  # Residual variance 1 and planted share 0.3: the total is 1 / 0.7.
  by_hand <- vapply(which(linear), function(j) {
    stats::var(sim$truth$beta[j] * x[, j]) * 0.7
  }, numeric(1L))
  expect_equal(terms$share[linear], by_hand)
  expect_equal(terms$share[!linear], sim$truth$shapes$coef^2 * 0.7)
  expect_output(print(summary(sim)), "Planted terms")
})
