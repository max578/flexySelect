# LassoNet, native in torch: the hierarchical proximal operator against a
# hand case and a direct minimisation, the hierarchy at every path point,
# the lasso path when the hidden layer is cut off (M = 0), and the runner.

skip_lassonet <- function() {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  torch::torch_set_num_threads(1L)
}

prox_r <- function(theta, W, lambda, M) {
  dt <- torch::torch_float64()
  out <- .fs_hier_prox(torch::torch_tensor(theta, dtype = dt),
    torch::torch_tensor(W, dtype = dt), lambda, M)
  list(theta = as.numeric(out$theta), W = as.matrix(out$W))
}

test_that("the proximal operator gives the hand-derived solution", {
  skip_lassonet()
  # v = 1, u = (3, 0.5), lambda = 0.5, M = 1. The constraint binds on the
  # first weight only, w1 = b, and the stationarity condition
  # -(1 - b) - (3 - b) + 0.5 = 0 gives b = 1.75; W = (1.75, 0.5).
  out <- prox_r(c(1, -1), rbind(c(3, 0.5), c(-3, 0.5)), 0.5, 1)
  expect_equal(out$theta, c(1.75, -1.75))
  expect_equal(out$W, rbind(c(1.75, 0.5), c(-1.75, 0.5)))
  # Constraint slack (m = 0): plain soft-thresholding of theta, W kept.
  out <- prox_r(3, rbind(c(2, 0.5)), 1, 1)
  expect_equal(out$theta, 2)
  expect_equal(out$W, rbind(c(2, 0.5)))
  # Lambda above |v| + M ||u||_1: the feature leaves, W with it.
  out <- prox_r(0.2, rbind(c(0.1, -0.1)), 5, 2)
  expect_equal(out$theta, 0)
  expect_equal(out$W, rbind(c(0, 0)))
  # M = 0 is the lasso: soft-thresholding, W set to zero.
  out <- prox_r(c(2, -0.3), rbind(c(1, 1), c(1, 1)), 0.5, 0)
  expect_equal(out$theta, c(1.5, 0))
  expect_equal(out$W, matrix(0, 2L, 2L))
})

test_that("the proximal operator matches a direct minimisation", {
  skip_lassonet()
  # For fixed b the best W is the projection of u onto |W_k| <= M |b|, so
  # the problem is one-dimensional in b; minimise it numerically.
  objective <- function(b, v, u, lambda, M) {
    w <- sign(u) * pmin(abs(u), M * abs(b))
    0.5 * (v - b)^2 + 0.5 * sum((u - w)^2) + lambda * abs(b)
  }
  set.seed(11L)
  for (i in 1:25) {
    K <- sample(1:5, 1L)
    v <- rnorm(1L, sd = 2)
    u <- rnorm(K, sd = 2)
    lambda <- rexp(1L)
    M <- c(0.3, 1, 2.5, 10)[[1L + i %% 4L]]
    grid <- seq(-12, 12, by = 1e-3)
    b0 <- grid[which.min(vapply(grid, objective, numeric(1L), v, u, lambda,
      M))]
    b <- stats::optimize(objective, c(b0 - 0.01, b0 + 0.01), v = v, u = u,
      lambda = lambda, M = M, tol = 1e-12)$minimum
    if (abs(b0) < 1e-3) b <- 0
    out <- prox_r(v, matrix(u, 1L), lambda, M)
    lab <- paste("case", i)
    expect_equal(out$theta, b, tolerance = 1e-5, label = lab)
    expect_equal(as.numeric(out$W), sign(u) * pmin(abs(u), M * abs(b)),
      tolerance = 1e-5, label = lab)
    expect_lte(objective(out$theta, v, u, lambda, M),
      objective(b, v, u, lambda, M) + 1e-9)
  }
})

test_that("the hierarchy constraint holds at every point of the path", {
  skip_lassonet()
  sim <- fs_design(n = 120L, p = 6L, n_true = 2L, r2 = 0.6, seed = 4L)
  x <- scale(sim$problem$x)
  torch::torch_manual_seed(3L)
  for (M in c(1, 10)) {
    fit <- .fs_lassonet_path(x, sim$problem$y, "gaussian", hidden = 6L,
      M = M, lambda_start = 0.05, path_step = 0.5, lr = 0.01, epochs = 20L,
      dense_epochs = 100L, tol = 1e-4)
    lab <- paste("M =", M)
    expect_true(all(fit$wmax <= M * abs(fit$theta) + 1e-12), label = lab)
    expect_true(all(fit$wmax[fit$theta == 0] == 0), label = lab)
    expect_true(all(fit$theta[, ncol(fit$theta)] == 0), label = lab)
    expect_true(any(fit$wmax > 0), label = lab)
  }
})

test_that("with the hidden layer cut off (M = 0) the path is the lasso path", {
  skip_lassonet()
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 150L, p = 8L, n_true = 3L, r2 = 0.6, seed = 3L)
  x <- scale(sim$problem$x)
  y <- sim$problem$y
  lmax <- max(abs(crossprod(x, y - mean(y)))) / length(y)
  lambda <- lmax * c(0.05, 0.15, 0.4, 0.8)
  torch::torch_manual_seed(1L)
  fit <- .fs_lassonet_path(x, y, "gaussian", hidden = 4L, M = 0,
    lr = 0.05, epochs = 3000L, dense_epochs = 20L, tol = 1e-7,
    lambda = lambda)
  ref <- glmnet::glmnet(x, y, lambda = rev(lambda), standardize = FALSE,
    control = list(thresh = 1e-14))
  beta <- as.matrix(ref$beta)[, rev(seq_along(lambda))]
  expect_equal(unname(fit$theta), unname(beta), tolerance = 1e-5)
  expect_identical(fit$theta != 0, unname(beta != 0))
  expect_true(all(fit$wmax == 0))
})

test_that("a binomial path with M = 0 is the logistic lasso path", {
  skip_lassonet()
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 150L, p = 6L, n_true = 2L, r2 = 0.6,
    family = "binomial", seed = 5L)
  x <- scale(sim$problem$x)
  y <- sim$problem$y
  lambda <- 0.02 * c(1, 3)
  torch::torch_manual_seed(1L)
  fit <- .fs_lassonet_path(x, y, "binomial", hidden = 4L, M = 0, lr = 0.2,
    epochs = 3000L, dense_epochs = 20L, tol = 1e-7, lambda = lambda)
  ref <- glmnet::glmnet(x, y, family = "binomial", lambda = rev(lambda),
    standardize = FALSE, control = list(thresh = 1e-14))
  beta <- as.matrix(ref$beta)[, 2:1]
  expect_equal(unname(fit$theta), unname(beta), tolerance = 1e-4)
})

small_tuning <- list(hidden = 6L, epochs = 30L, dense_epochs = 150L,
  path_step = 0.3)

run_small <- function(problem, seed = 7L, ...) {
  do.call(fs_select, c(list(problem, .fs_method_lassonet(), seed = seed),
    utils::modifyList(small_tuning, list(...))))
}

test_that("the runner repeats under a seed and recovers a strong signal", {
  skip_lassonet()
  sim <- fs_design(n = 150L, p = 8L, n_true = 3L, r2 = 0.7, seed = 2L)
  a <- run_small(sim$problem)
  b <- run_small(sim$problem)
  expect_identical(a$status, "selected")
  expect_identical(a$selected, b$selected)
  expect_identical(a$scores, b$scores)
  expect_identical(a$estimates, b$estimates)
  expect_true(all(sim$truth$support %in% a$selected))
  # the true columns stay on the path longest
  expect_setequal(order(a$scores, decreasing = TRUE)[1:3],
    sim$truth$support)
  expect_identical(which(a$estimates != 0), a$selected)
})

test_that("the runner returns its dense-to-sparse path and original-scale estimates", {
  skip_lassonet()
  sim <- fs_design(n = 150L, p = 8L, n_true = 3L, r2 = 0.7, seed = 2L)
  tun <- utils::modifyList(.fs_method_lassonet()$tuning, small_tuning)
  set.seed(7L)
  out <- .fs_run_lassonet(sim$problem, tun)
  expect_type(out$path, "list")
  expect_identical(out$path[[length(out$path)]], integer(0))
  expect_gt(length(out$path), 1L)
  # a column multiplied by ten gets an estimate divided by ten
  pr <- sim$problem
  pr$x[, 1L] <- pr$x[, 1L] * 10
  set.seed(7L)
  out10 <- .fs_run_lassonet(pr, tun)
  expect_equal(out10$estimates[[1L]], out$estimates[[1L]] / 10)
  expect_equal(out10$estimates[-1L], out$estimates[-1L])
})

test_that("each declared family returns a selected status", {
  skip_lassonet()
  m <- .fs_method_lassonet()
  expect_identical(m$families, c("gaussian", "binomial"))
  for (fam in m$families) {
    sim <- fs_design(n = 150L, p = 6L, n_true = 2L, r2 = 0.6, family = fam,
      seed = 1L)
    res <- run_small(sim$problem)
    expect_identical(res$status, "selected", label = fam)
    expect_length(res$scores, 6L)
    expect_length(res$estimates, 6L)
  }
})

test_that("a bad tuning value stops with a message naming the argument", {
  skip_lassonet()
  pr <- fs_design(n = 60L, p = 4L, n_true = 1L, seed = 1L)$problem
  bad <- function(...) .fs_run_lassonet(pr, utils::modifyList(
    .fs_method_lassonet()$tuning, list(...)))
  expect_error(bad(hidden = 0L), "`hidden`")
  expect_error(bad(hidden = 2.5), "`hidden`")
  expect_error(bad(M = -1), "`M`")
  expect_error(bad(M = "10"), "`M`")
  expect_error(bad(lambda_start = 0), "`lambda_start`")
  expect_error(bad(path_step = -0.1), "`path_step`")
  expect_error(bad(lr = 0), "`lr`")
  expect_error(bad(epochs = 0L), "`epochs`")
  expect_error(bad(dense_epochs = -1L), "`dense_epochs`")
  expect_error(bad(tol = 0), "`tol`")
  expect_error(bad(val_frac = 0.5), "`val_frac`")
  expect_error(bad(val_frac = c(0.1, 0.2)), "`val_frac`")
})

test_that("the method declares its route, backend and maturity", {
  m <- .fs_method_lassonet()
  expect_identical(m$route, "whitened")
  expect_identical(m$backend, "torch")
  expect_identical(m$output, "path")
  expect_identical(m$maturity, "established")
  expect_identical(m$tuning$M, 10)
  expect_length(m$carries, 0L)
})
