# post_double. The lasso is checked against its optimality conditions and a
# coordinate descent written here on the paper's own objective, and the
# iterated loadings against Algorithm 1 of the paper written out step by step.

pds_data <- function(n = 100L, p = 30L, seed = 1L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, dimnames = list(NULL, paste0("x", 1:p)))
  d <- x[, 1L] + 0.5 * x[, 2L] + stats::rnorm(n)
  y <- 0.5 * d + 0.2 * x[, 1L] + x[, 3L] + stats::rnorm(n)
  list(x = x, d = d, y = y)
}

pds_problem <- function(s, x = s$x, d = s$d, y = s$y) {
  fs_problem(y, x, protect = cbind(trt = d))
}

# min sum((y - x b)^2) + lambda sum_j l_j |b_j|, one coordinate at a time
pds_descent <- function(x, y, lambda, l) {
  b <- numeric(ncol(x))
  ss <- colSums(x^2)
  repeat {
    old <- b
    for (j in seq_along(b)) {
      z <- sum(x[, j] * (y - x[, -j, drop = FALSE] %*% b[-j]))
      b[j] <- sign(z) * max(abs(z) - lambda * l[j] / 2, 0) / ss[j]
    }
    if (max(abs(b - old)) < 1e-12) {
      return(b)
    }
  }
}

# Algorithm 1, Appendix A, on centred data in the units given, started from
# the `start` columns most correlated with y
pds_reference <- function(x, y, c = 1.1, gamma = 0.05, K = 5L, start = 5L) {
  x <- sweep(x, 2L, colMeans(x))
  y <- y - mean(y)
  n <- nrow(x)
  lambda <- 2 * c * sqrt(n) * stats::qnorm(1 - gamma / (2 * ncol(x)))
  e <- y
  if (start > 0L) {
    first <- order(abs(stats::cor(x, y)), decreasing = TRUE)[seq_len(start)]
    e <- stats::resid(stats::lm(y ~ x[, first]))
  }
  l <- sqrt(colMeans(x^2 * e^2))
  for (k in seq_len(K)) {
    kept <- which(pds_descent(x, y, lambda, l) != 0)
    e <- if (length(kept)) stats::resid(stats::lm(y ~ 0 + x[, kept])) else y
    l <- sqrt(colMeans(x^2 * e^2)) * sqrt(n / (n - length(kept)))
  }
  which(unname(pds_descent(x, y, lambda, l)) != 0)
}


test_that("the loaded lasso solves the paper's objective", {
  skip_if_not_installed("glmnet")
  s <- pds_data()
  x <- sweep(s$x, 2L, colMeans(s$x))
  y <- s$y - mean(s$y)
  # loadings far from equal, which an unweighted or rescaled penalty distorts
  l <- seq(0.2, 3, length.out = 30L)
  lambda <- 60
  b <- .fs_loaded_lasso(x, y, lambda, l)
  expect_equal(b, pds_descent(x, y, lambda, l), tolerance = 1e-6)
  # optimality: 2 x_j'e = lambda l_j sign(b_j) on the support, less off it
  score <- 2 * drop(crossprod(x, y - x %*% b))
  on <- b != 0
  expect_true(any(on) && any(!on))
  expect_equal(unname(score[on]), lambda * l[on] * sign(b[on]),
    tolerance = 1e-5)
  expect_true(all(abs(score[!on]) <= lambda * l[!on] * (1 + 1e-8)))
  # a penalty no column passes
  expect_identical(.fs_loaded_lasso(x, y, 1e6, l), numeric(30L))
})

test_that("the selection is the union of the paper's two lassos", {
  skip_if_not_installed("glmnet")
  sizes <- vapply(1:6, function(k) {
    s <- pds_data(seed = k)
    # unequal units, which the loadings absorb
    s$x <- sweep(s$x, 2L, 10^seq(-3, 3, length.out = 30L), "*")
    ref <- sort(union(pds_reference(s$x, s$d), pds_reference(s$x, s$y)))
    res <- fs_select(pds_problem(s), "post_double")
    expect_identical(res$status, "selected")
    expect_identical(res$selected, ref, label = paste("seed", k))
    length(ref)
  }, integer(1L))
  expect_true(all(sizes >= 1L))
})

test_that("the first loadings do not come from the regressed variable itself", {
  skip_if_not_installed("glmnet")
  # started from the intercept, the first penalty drops every column, and the
  # loadings never change again
  set.seed(51L)
  x <- matrix(stats::rnorm(3000L), 100L,
    dimnames = list(NULL, paste0("x", 1:30)))
  d <- 0.3 * x[, 1L] + 0.25 * x[, 2L] + 0.2 * x[, 3L] + stats::rnorm(100L)
  expect_identical(pds_reference(x, d, start = 0L), integer(0L))
  expect_identical(pds_reference(x, d), 2L)
  y <- stats::rnorm(100L)
  expect_identical(pds_reference(x, y), integer(0L))
  res <- fs_select(fs_problem(y, x, protect = cbind(trt = d)), "post_double")
  expect_identical(res$selected, 2L)
})

test_that("a confounder the response lasso misses is selected", {
  skip_if_not_installed("glmnet")
  # x2 raises the treatment by 0.5, and its own effect on the response, -0.25,
  # cancels the 0.5 * 0.5 that reaches it through the treatment
  s <- pds_data(n = 400L)
  s$y <- s$y - 0.25 * s$x[, 2L]
  expect_false(2L %in% pds_reference(s$x, s$y))
  expect_true(2L %in% fs_select(pds_problem(s), "post_double")$selected)
})

test_that("units and shifts of any column leave the selection unchanged", {
  skip_if_not_installed("glmnet")
  s <- pds_data(seed = 3L)
  base <- fs_select(pds_problem(s), "post_double")
  moved <- fs_select(pds_problem(s, x = s$x * 1e4 + 7, d = -5 * s$d + 2,
    y = s$y / 100 - 1), "post_double")
  expect_identical(moved$selected, base$selected)
  expect_equal(moved$scores, base$scores, tolerance = 1e-6)
})

test_that("the penalty tightens with c and with a smaller gamma", {
  skip_if_not_installed("glmnet")
  pr <- pds_problem(pds_data())
  size <- function(...) length(fs_select(pr, "post_double", ...)$selected)
  expect_gt(size(c = 0.5), size())
  expect_identical(size(c = 50), 0L)
  expect_gte(size(gamma = 0.9), size(gamma = 1e-6))
})

test_that("more candidates than rows are accepted", {
  skip_if_not_installed("glmnet")
  s <- pds_data(n = 80L, p = 200L)
  s$d <- s$d + s$x[, 1L]
  ref <- sort(union(pds_reference(s$x, s$d), pds_reference(s$x, s$y)))
  expect_true(all(c(1L, 3L) %in% ref))
  expect_identical(fs_select(pds_problem(s), "post_double")$selected, ref)
})

test_that("a single candidate is selected or left out on its merits", {
  skip_if_not_installed("glmnet")
  s <- pds_data(n = 200L)
  one <- function(j) {
    fs_select(pds_problem(s, x = s$x[, j, drop = FALSE]), "post_double")$selected
  }
  expect_identical(one(1L), 1L)
  expect_identical(one(20L), integer(0L))
})

test_that("candidates that reproduce the treatment exactly are selected", {
  skip_if_not_installed("glmnet")
  s <- pds_data()
  res <- fs_select(pds_problem(s, d = s$x[, 1L] - s$x[, 2L]), "post_double")
  expect_true(all(1:2 %in% res$selected))
})

test_that("a constant candidate is never selected", {
  skip_if_not_installed("glmnet")
  s <- pds_data()
  s$x[, 5L] <- 2
  res <- fs_select(pds_problem(s), "post_double")
  expect_false(5L %in% res$selected)
  expect_length(res$scores, 30L)
})

test_that("a problem without exactly one protected column is declined", {
  skip_if_not_installed("glmnet")
  s <- pds_data()
  none <- fs_select(fs_problem(s$y, s$x), "post_double")
  two <- fs_select(fs_problem(s$y, s$x,
    protect = cbind(a = s$d, b = s$d^2)), "post_double")
  for (res in list(none, two)) {
    expect_identical(res$status, "declined")
    expect_identical(res$reason_code, "selection_method_treatment_undefined")
  }
  expect_match(none$message, "this problem has 0")
  expect_match(two$message, "this problem has 2")
  expect_error(fs_select(pds_problem(s, d = rep(1, 100L)), "post_double"),
    "single value")
})

test_that("bad tuning values name the argument", {
  skip_if_not_installed("glmnet")
  pr <- pds_problem(pds_data())
  expect_error(fs_select(pr, "post_double", c = 0), "`c` must")
  expect_error(fs_select(pr, "post_double", gamma = 1), "`gamma` must")
  expect_error(fs_select(pr, "post_double", iterations = 1.5),
    "`iterations` must")
})
