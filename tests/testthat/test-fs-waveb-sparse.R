# SLOPE, L0Learn and abess, checked against direct calls to the backends.

sparse_sim <- function(family = "gaussian", seed = 3L, n = 200L, p = 15L) {
  fs_design(n = n, p = p, n_true = 3L, r2 = 0.6, family = family,
    seed = seed)$problem
}

test_that("slope matches a direct cvSLOPE() call under one seed", {
  skip_if_not_installed("SLOPE")
  prob <- sparse_sim()
  res <- fs_select(prob, .fs_method_slope(), seed = 7L)
  set.seed(7L)
  cv <- SLOPE::cvSLOPE(prob$x, prob$y, q = 0.2, n_folds = 10L,
    family = "gaussian")
  b <- as.matrix(stats::coef(cv$model))
  beta <- as.numeric(b[2:(ncol(prob$x) + 1L), 1L])
  expect_identical(res$status, "selected")
  expect_identical(res$selected, which(beta != 0))
  expect_equal(res$estimates, beta)
  expect_equal(res$scores, abs(beta))
})

test_that("slope estimates are on the original scale of x", {
  skip_if_not_installed("SLOPE")
  prob <- sparse_sim(seed = 5L)
  x <- prob$x
  x[, 1L] <- x[, 1L] * 100
  prob2 <- fs_problem(y = prob$y, x = x, family = "gaussian")
  res <- fs_select(prob2, .fs_method_slope(), seed = 1L)
  ols <- unname(stats::coef(stats::lm(prob2$y ~ prob2$x))[-1L])
  keep <- res$selected
  expect_gt(length(keep), 0L)
  expect_lt(max(abs(res$estimates[keep] - ols[keep])), 0.25)
})

test_that("slope validates q and nfolds", {
  skip_if_not_installed("SLOPE")
  prob <- sparse_sim(n = 60L, p = 5L)
  m <- .fs_method_slope()
  expect_error(fs_select(prob, m, q = 1.5), "`q`")
  expect_error(fs_select(prob, m, q = "a"), "`q`")
  expect_error(fs_select(prob, m, nfolds = 1L), "`nfolds`")
  expect_error(fs_select(prob, m, nfolds = 2.5), "`nfolds`")
})

test_that("slope runs on each declared family", {
  skip_if_not_installed("SLOPE")
  for (fam in .fs_method_slope()$families) {
    res <- fs_select(sparse_sim(fam, n = 200L, p = 10L), .fs_method_slope(),
      nfolds = 4L, seed = 2L)
    expect_identical(res$status, "selected", label = fam)
    expect_length(res$scores, 10L)
  }
})

test_that("l0_learn matches a direct L0Learn.cvfit() call under one seed", {
  skip_if_not_installed("L0Learn")
  for (fam in c("gaussian", "binomial")) {
    prob <- sparse_sim(fam)
    res <- fs_select(prob, .fs_method_l0_learn(), seed = 7L)
    set.seed(7L)
    sd <- sample.int(.Machine$integer.max, 1L)
    cv <- L0Learn::L0Learn.cvfit(prob$x, prob$y,
      loss = if (fam == "gaussian") "SquaredError" else "Logistic",
      penalty = "L0L2", nFolds = 10L, seed = sd)
    errs <- unlist(lapply(cv$cvMeans, as.vector))
    owner <- rep(seq_along(cv$cvMeans), vapply(cv$cvMeans, length, 1L))
    pos <- unlist(lapply(cv$cvMeans, function(m) seq_along(as.vector(m))))
    k <- which.min(errs)
    # coef() is indexed by the lambda and gamma values of the chosen cell.
    b <- as.numeric(stats::coef(cv, lambda = cv$fit$lambda[[owner[k]]][pos[k]],
      gamma = cv$fit$gamma[owner[k]]))[-1L]
    expect_identical(res$status, "selected", label = fam)
    expect_identical(res$selected, which(b != 0), label = fam)
    expect_equal(res$estimates, b, label = fam)
    expect_equal(res$scores, abs(b), label = fam)
  }
})

test_that("l0_learn validates penalty and nFolds, and takes each penalty", {
  skip_if_not_installed("L0Learn")
  prob <- sparse_sim(n = 100L, p = 6L)
  m <- .fs_method_l0_learn()
  expect_error(fs_select(prob, m, penalty = "L2"), "`penalty`")
  expect_error(fs_select(prob, m, nFolds = 0L), "`nFolds`")
  expect_error(fs_select(prob, m, nFolds = 100L), "`nFolds`")
  for (pen in c("L0", "L0L1", "L0L2")) {
    res <- fs_select(prob, m, penalty = pen, nFolds = 3L, seed = 1L)
    expect_identical(res$status, "selected", label = pen)
  }
})

test_that("l0_learn runs on each declared family", {
  skip_if_not_installed("L0Learn")
  for (fam in .fs_method_l0_learn()$families) {
    res <- fs_select(sparse_sim(fam, p = 10L), .fs_method_l0_learn(),
      nFolds = 4L, seed = 2L)
    expect_identical(res$status, "selected", label = fam)
  }
})

test_that("best_subset matches a direct abess() call", {
  skip_if_not_installed("abess")
  for (fam in c("gaussian", "binomial", "poisson")) {
    prob <- sparse_sim(fam)
    res <- fs_select(prob, .fs_method_best_subset(), seed = 7L)
    set.seed(7L)
    sd <- sample.int(.Machine$integer.max, 1L)
    fit <- abess::abess(prob$x, prob$y, family = fam, tune.type = "gic",
      seed = sd)
    k <- which(fit$support.size == fit$best.size)
    b <- as.numeric(fit$beta[, k])
    expect_identical(res$status, "selected", label = fam)
    expect_identical(res$selected, which(b != 0), label = fam)
    expect_equal(res$estimates, b, label = fam)
    expect_equal(res$scores, abs(b), label = fam)
  }
})

test_that("best_subset validates tune.type and takes cv", {
  skip_if_not_installed("abess")
  prob <- sparse_sim(n = 100L, p = 6L)
  m <- .fs_method_best_subset()
  expect_error(fs_select(prob, m, tune.type = "bad"), "`tune.type`")
  expect_error(fs_select(prob, m, tune.type = c("gic", "aic")), "`tune.type`")
  res <- fs_select(prob, m, tune.type = "cv", seed = 3L)
  expect_identical(res$status, "selected")
  again <- fs_select(prob, m, tune.type = "cv", seed = 3L)
  expect_identical(res$selected, again$selected)
})

test_that("the methods declare their families, backend and route", {
  m <- list(.fs_method_slope(), .fs_method_l0_learn(),
    .fs_method_best_subset())
  expect_identical(vapply(m, `[[`, "", "id"),
    c("slope", "l0_learn", "best_subset"))
  expect_identical(vapply(m, `[[`, "", "backend"),
    c("SLOPE", "L0Learn", "abess"))
  expect_identical(m[[2L]]$families, c("gaussian", "binomial"))
  for (x in m) {
    expect_identical(x$route, "whitened")
  }
})
