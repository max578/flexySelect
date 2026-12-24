# SLOPE, L0Learn and abess, checked against direct calls to the backends.

sparse_sim <- function(family = "gaussian", seed = 3L, n = 200L, p = 15L) {
  fs_design(n = n, p = p, n_true = 3L, r2 = 0.6, family = family,
    seed = seed)$problem
}

test_that("slope at rule \"min\" matches a direct cvSLOPE() call", {
  skip_if_not_installed("SLOPE")
  prob <- sparse_sim()
  res <- fs_select(prob, .fs_method_slope(), rule = "min", seed = 7L)
  set.seed(7L)
  cv <- SLOPE::cvSLOPE(prob$x, prob$y, q = 0.2, n_folds = 10L,
    family = "gaussian")
  # the penalised fit, whose fold errors are the ones in the summary; the
  # refit in cv$model is relaxed
  b <- as.matrix(stats::coef(SLOPE::SLOPE(prob$x, prob$y, q = 0.2,
    alpha = cv$optima$alpha, family = "gaussian")))
  beta <- as.numeric(b[2:(ncol(prob$x) + 1L), 1L])
  expect_identical(res$status, "selected")
  expect_identical(res$selected, which(beta != 0))
  expect_equal(res$estimates, beta)
  expect_equal(res$scores, abs(beta))
})

# The one-standard-error point, read from cvSLOPE()'s summary (the squared
# error for a Gaussian response, the deviance otherwise): the largest
# alpha whose mean error is within one standard error of the minimum, then a
# SLOPE() fit at that alpha.
direct_slope_1se <- function(prob, seed, q = 0.2, nfolds = 10L) {
  set.seed(seed)
  cv <- SLOPE::cvSLOPE(prob$x, prob$y, q = q, n_folds = nfolds,
    family = prob$family,
    measure = if (prob$family == "gaussian") "mse" else "deviance")
  sm <- cv$summary
  k <- which.min(sm$mean)
  a <- max(sm$alpha[sm$mean <= sm$mean[k] + sm$se[k]])
  fit <- SLOPE::SLOPE(prob$x, prob$y, q = q, alpha = a, family = prob$family)
  as.numeric(as.matrix(stats::coef(fit))[-1L, 1L])
}

test_that("slope at its default rule \"1se\" matches a direct 1se reading", {
  skip_if_not_installed("SLOPE")
  for (fam in c("gaussian", "binomial")) {
    prob <- sparse_sim(fam)
    res <- fs_select(prob, .fs_method_slope(), seed = 7L)
    beta <- direct_slope_1se(prob, 7L)
    expect_identical(res$status, "selected", label = fam)
    expect_identical(res$selected, which(beta != 0), label = fam)
    expect_equal(res$estimates, beta, label = fam)
  }
})

test_that("slope's 1se point is at least as sparse as its minimum", {
  skip_if_not_installed("SLOPE")
  prob <- sparse_sim(seed = 11L)
  at_min <- fs_select(prob, .fs_method_slope(), rule = "min", seed = 4L)
  at_1se <- fs_select(prob, .fs_method_slope(), rule = "1se", seed = 4L)
  expect_lte(length(at_1se$selected), length(at_min$selected))
  expect_error(fs_select(prob, .fs_method_slope(), rule = "max"), "`rule`")
})

test_that("slope estimates are on the original scale of x", {
  skip_if_not_installed("SLOPE")
  prob <- sparse_sim(seed = 5L)
  x <- prob$x
  x[, 1L] <- x[, 1L] * 100
  prob2 <- fs_problem(y = prob$y, x = x, family = "gaussian")
  # Rule "min": the least shrinkage, so the gap to OLS measures the scale
  # and not the extra shrinkage of the 1se point.
  res <- fs_select(prob2, .fs_method_slope(), rule = "min", seed = 1L)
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

test_that("l0_learn at rule \"min\" matches a direct L0Learn.cvfit() call", {
  skip_if_not_installed("L0Learn")
  for (fam in c("gaussian", "binomial")) {
    prob <- sparse_sim(fam)
    res <- fs_select(prob, .fs_method_l0_learn(), rule = "min", seed = 7L)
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

# The one-standard-error cell over the lambda-by-gamma grid. cvSDs is the
# standard deviation of the fold errors (arma::stddev in L0Learn 2.1.0,
# src/Interface.cpp), so the standard error divides by sqrt(nFolds). Among
# the cells within one standard error of the least error, the one with the
# smallest support; a tie goes to the lower error, then to path order.
direct_l0_1se <- function(prob, seed, nfolds = 10L) {
  set.seed(seed)
  sd <- sample.int(.Machine$integer.max, 1L)
  cv <- L0Learn::L0Learn.cvfit(prob$x, prob$y,
    loss = if (prob$family == "gaussian") "SquaredError" else "Logistic",
    penalty = "L0L2", nFolds = nfolds, seed = sd)
  cells <- do.call(rbind, lapply(seq_along(cv$cvMeans), function(g) {
    data.frame(g = g, l = seq_along(as.vector(cv$cvMeans[[g]])),
      err = as.vector(cv$cvMeans[[g]]),
      se = as.vector(cv$cvSDs[[g]]) / sqrt(nfolds),
      size = cv$fit$suppSize[[g]])
  }))
  k <- which.min(cells$err)
  ok <- cells[cells$err <= cells$err[k] + cells$se[k], ]
  ok <- ok[order(ok$size, ok$err), ]
  b <- as.numeric(stats::coef(cv, lambda = cv$fit$lambda[[ok$g[1L]]][ok$l[1L]],
    gamma = cv$fit$gamma[ok$g[1L]]))[-1L]
  list(beta = b, min_size = cells$size[k])
}

test_that("l0_learn at its default rule \"1se\" matches a direct 1se reading", {
  skip_if_not_installed("L0Learn")
  for (fam in c("gaussian", "binomial")) {
    prob <- sparse_sim(fam)
    res <- fs_select(prob, .fs_method_l0_learn(), seed = 7L)
    ref <- direct_l0_1se(prob, 7L)
    expect_identical(res$status, "selected", label = fam)
    expect_identical(res$selected, which(ref$beta != 0), label = fam)
    expect_equal(res$estimates, ref$beta, label = fam)
    expect_lte(length(res$selected), ref$min_size)
  }
  expect_error(fs_select(sparse_sim(n = 60L, p = 5L), .fs_method_l0_learn(),
    rule = "max"), "`rule`")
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
