# Adaptive and relaxed lasso, checked against direct glmnet calls under the
# same seed, with the tuning checks and each declared family.

wb_sim <- function(family = "gaussian", n = 150L, p = 12L) {
  fs_design(n = n, p = p, n_true = 3L, r2 = 0.6, family = family, seed = 3L)
}

test_that("adaptive lasso equals a direct glmnet call under the same seed", {
  skip_if_not_installed("glmnet")
  sim <- wb_sim()
  # Weights are ridge coefficients of columns with variance 1 (divisor n).
  size <- unname(apply(sim$problem$x, 2L, function(v) {
    sqrt(mean((v - mean(v))^2))
  }))
  x <- scale(sim$problem$x, scale = size)
  y <- sim$problem$y
  res <- fs_select(sim$problem, .fs_method_adaptive_lasso(), seed = 7L)

  set.seed(7L)
  foldid <- sample(rep(1:10, length.out = length(y)))
  ridge <- glmnet::cv.glmnet(x, y, family = "gaussian", alpha = 0,
    foldid = foldid)
  b_ridge <- as.numeric(as.matrix(stats::coef(ridge, s = ridge$lambda.min))[-1, 1])
  fit <- glmnet::cv.glmnet(x, y, family = "gaussian", alpha = 1,
    penalty.factor = 1 / abs(b_ridge), foldid = foldid)
  b <- as.numeric(as.matrix(stats::coef(fit, s = fit$lambda.1se))[-1, 1]) / size

  expect_identical(res$status, "selected")
  expect_identical(res$selected, which(b != 0))
  expect_equal(unname(res$estimates), unname(b))
  expect_equal(unname(res$scores), unname(abs(b)))
})

test_that("adaptive lasso honours rule = \"min\" and gamma", {
  skip_if_not_installed("glmnet")
  sim <- wb_sim()
  # Weights are ridge coefficients of columns with variance 1 (divisor n).
  size <- unname(apply(sim$problem$x, 2L, function(v) {
    sqrt(mean((v - mean(v))^2))
  }))
  x <- scale(sim$problem$x, scale = size)
  y <- sim$problem$y
  res <- fs_select(sim$problem, .fs_method_adaptive_lasso(), seed = 7L,
    rule = "min", gamma = 2)

  set.seed(7L)
  foldid <- sample(rep(1:10, length.out = length(y)))
  ridge <- glmnet::cv.glmnet(x, y, alpha = 0, foldid = foldid)
  b_ridge <- as.numeric(as.matrix(stats::coef(ridge, s = ridge$lambda.min))[-1, 1])
  fit <- glmnet::cv.glmnet(x, y, alpha = 1,
    penalty.factor = 1 / abs(b_ridge)^2, foldid = foldid)
  b <- as.numeric(as.matrix(stats::coef(fit, s = fit$lambda.min))[-1, 1]) / size
  expect_identical(res$selected, which(b != 0))
  expect_equal(unname(res$estimates), unname(b))
})

test_that("relaxed lasso equals a direct glmnet call under the same seed", {
  skip_if_not_installed("glmnet")
  sim <- wb_sim()
  x <- sim$problem$x
  y <- sim$problem$y
  for (rule in c("1se", "min")) {
    res <- fs_select(sim$problem, .fs_method_relaxed_lasso(), seed = 7L,
      rule = rule)
    set.seed(7L)
    fit <- glmnet::cv.glmnet(x, y, family = "gaussian", relax = TRUE,
      nfolds = 10L)
    rl <- fit$relaxed
    lam <- if (rule == "1se") rl$lambda.1se else rl$lambda.min
    gam <- if (rule == "1se") rl$gamma.1se else rl$gamma.min
    b <- as.numeric(as.matrix(stats::coef(fit$glmnet.fit, s = lam,
      gamma = gam))[-1, 1])
    expect_identical(res$status, "selected", label = rule)
    expect_identical(res$selected, which(b != 0), label = rule)
    expect_equal(unname(res$estimates), b, label = rule)
    expect_equal(unname(res$scores), abs(b), label = rule)
  }
})

test_that("bad tuning values stop with a message naming the argument", {
  skip_if_not_installed("glmnet")
  p <- wb_sim()$problem
  for (m in list(.fs_method_adaptive_lasso(), .fs_method_relaxed_lasso())) {
    expect_error(m$run(p, list(gamma = 1, nfolds = 2L, rule = "1se")),
      "nfolds", fixed = TRUE)
    expect_error(m$run(p, list(gamma = 1, nfolds = 5.5, rule = "1se")),
      "nfolds", fixed = TRUE)
    expect_error(m$run(p, list(gamma = 1, nfolds = 10L, rule = "best")),
      "rule", fixed = TRUE)
  }
  expect_error(.fs_method_adaptive_lasso()$run(p,
    list(gamma = -1, nfolds = 10L, rule = "1se")), "gamma", fixed = TRUE)
  expect_error(.fs_method_adaptive_lasso()$run(p,
    list(gamma = "a", nfolds = 10L, rule = "1se")), "gamma", fixed = TRUE)
})

test_that("both methods run on each declared family", {
  skip_if_not_installed("glmnet")
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- wb_sim(fam, n = 200L, p = 10L)
    for (m in list(.fs_method_adaptive_lasso(), .fs_method_relaxed_lasso())) {
      res <- fs_select(sim$problem, m, seed = 1L)
      lab <- paste(m$id, fam)
      expect_identical(res$status, "selected", label = lab)
      expect_length(res$estimates, 10L)
      expect_identical(res$score_type, "ranking", label = lab)
    }
  }
})
