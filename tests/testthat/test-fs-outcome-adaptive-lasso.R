# outcome_adaptive_lasso against the paper's equations (3) and (4) and its
# choice of lambda, written out here with a proximal-gradient solver.

oal_data <- function(n = 200L, p = 8L, seed = 1L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, dimnames = list(NULL, paste0("x", 1:p)))
  # 1 and 2 confound, 3 and 4 predict the response, 5 and 6 the treatment
  nu <- c(1, 1, 0, 0, 1, 1, rep(0, p - 6L))
  b <- c(rep(0.6, 4L), rep(0, p - 4L))
  a <- stats::rbinom(n, 1L, stats::plogis(drop(x %*% nu)))
  list(x = x, a = a, y = drop(x %*% b) + stats::rnorm(n))
}

oal_problem <- function(s, x = s$x, a = s$a, y = s$y) {
  fs_problem(y, x, protect = cbind(trt = a))
}

# min -sum(a eta - log(1 + exp(eta))) + sum_j pen_j |b_j|, by accelerated
# proximal gradient steps; the intercept is not penalised
oal_solver <- function(x, a, pen) {
  z <- cbind(1, x)
  pen <- c(0, pen)
  step <- 4 / max(eigen(crossprod(z), symmetric = TRUE)$values)
  b <- v <- numeric(ncol(z))
  k <- 1
  for (i in seq_len(50000L)) {
    u <- v + step * drop(crossprod(z, a - stats::plogis(drop(z %*% v))))
    new <- sign(u) * pmax(abs(u) - step * pen, 0)
    k_new <- (1 + sqrt(1 + 4 * k^2)) / 2
    v <- new + (k - 1) / k_new * (new - b)
    if (max(abs(new - b)) < 1e-13) break
    b <- new
    k <- k_new
  }
  new
}

oal_reference <- function(s) {
  n <- nrow(s$x)
  x <- apply(s$x, 2L, function(v) (v - mean(v)) / sqrt(mean((v - mean(v))^2)))
  beta <- abs(stats::coef(stats::lm(s$y ~ s$a + x)))[-(1:2)]
  fits <- lapply(c(-10, -5, -1, -0.75, -0.5, -0.25, 0.25, 0.49), function(e) {
    gamma <- 2 * (2 - e + 1)
    # a penalty beyond any score the data can give is as good as infinite
    pen <- pmin(n^e * beta^-gamma, 1e6)
    alpha <- oal_solver(x, s$a, pen)
    ps <- stats::plogis(drop(cbind(1, x) %*% alpha))
    gap <- vapply(seq_len(ncol(x)), function(j) {
      t <- s$a == 1
      stats::weighted.mean(x[t, j], 1 / ps[t]) -
        stats::weighted.mean(x[!t, j], 1 / (1 - ps[!t]))
    }, numeric(1L))
    list(alpha = unname(alpha[-1L]), wamd = sum(beta * abs(gap)))
  })
  fits[[which.min(vapply(fits, `[[`, numeric(1L), "wamd"))]]
}


test_that("the selection and coefficients follow the paper's equations", {
  skip_if_not_installed("glmnet")
  for (k in 1:5) {
    s <- oal_data(seed = k)
    ref <- oal_reference(s)
    res <- fs_select(oal_problem(s), "outcome_adaptive_lasso")
    expect_identical(res$status, "selected")
    expect_equal(res$scores, abs(ref$alpha), tolerance = 1e-5,
      label = paste("seed", k))
    expect_identical(res$selected, which(abs(ref$alpha) > 1e-8))
  }
})

test_that("each penalised fit meets its optimality conditions", {
  skip_if_not_installed("glmnet")
  s <- oal_data()
  x <- .fs_d_standardise(s$x)$x
  # penalties from negligible to prohibitive in one fit; a weight overflows
  # to infinity when a candidate has almost no strength in the response
  pen <- c(1e-23, 1e-3, 0.01, 0.05, 0.1, 0.3, 1e3, Inf)
  fit <- .fs_logistic_treatment(x, s$a, pen)
  score <- drop(crossprod(x, s$a - fit$propensity)) / nrow(x)
  on <- fit$alpha != 0
  expect_true(all(on[1:2]) && !any(on[6:8]))
  expect_equal(unname(score[on]), pen[on] * sign(fit$alpha[on]),
    tolerance = 1e-5)
  expect_true(all(abs(score[!on]) <= pen[!on]))
  expect_equal(mean(fit$propensity), mean(s$a), tolerance = 1e-7)
  # nothing affordable: the propensity is the treated share
  none <- .fs_logistic_treatment(x, s$a, rep(1e3, 8L))
  expect_identical(none$alpha, numeric(8L))
  expect_equal(none$propensity, rep(mean(s$a), 200L))
})

test_that("confounders stay and a treatment-only column goes, in most data", {
  skip_if_not_installed("glmnet")
  kept <- rowMeans(vapply(1:20, function(k) {
    res <- fs_select(oal_problem(oal_data(n = 500L, seed = k)),
      "outcome_adaptive_lasso")
    1:8 %in% res$selected
  }, logical(8L)))
  expect_true(all(kept[1:2] == 1))
  expect_true(all(kept[5:6] <= 0.5))
})

test_that("coding, units and shifts leave the selection unchanged", {
  skip_if_not_installed("glmnet")
  s <- oal_data(seed = 2L)
  base <- fs_select(oal_problem(s), "outcome_adaptive_lasso")
  moved <- fs_select(oal_problem(s, x = s$x * 50 - 3, a = 10 + 5 * s$a),
    "outcome_adaptive_lasso")
  expect_identical(moved$selected, base$selected)
  expect_equal(moved$scores, base$scores, tolerance = 1e-6)
})

test_that("a constant and a single candidate are handled", {
  skip_if_not_installed("glmnet")
  s <- oal_data()
  s$x[, 8L] <- 1
  res <- fs_select(oal_problem(s), "outcome_adaptive_lasso")
  expect_false(8L %in% res$selected)
  expect_length(res$scores, 8L)
  one <- fs_select(oal_problem(s, x = s$x[, 1L, drop = FALSE]),
    "outcome_adaptive_lasso")
  expect_identical(one$selected, 1L)
})

test_that("problems outside the paper's setting are declined by name", {
  skip_if_not_installed("glmnet")
  s <- oal_data()
  code <- function(problem) {
    res <- fs_select(problem, "outcome_adaptive_lasso")
    expect_identical(res$status, "declined")
    res$reason_code
  }
  expect_identical(code(fs_problem(s$y, s$x)),
    "selection_method_treatment_undefined")
  expect_identical(code(oal_problem(s, a = stats::rnorm(200L))),
    "selection_method_treatment_not_two_valued")
  few <- lapply(oal_data(n = 40L), function(v) {
    if (is.matrix(v)) v[1:10, ] else v[1:10]
  })
  expect_identical(code(oal_problem(few)), "selection_method_rows_too_few")
  twin <- cbind(s$x, twin = s$x[, 1L])
  expect_error(fs_select(oal_problem(s, x = twin), "outcome_adaptive_lasso"),
    "`twin` is a linear combination")
})

test_that("bad tuning values name the argument", {
  skip_if_not_installed("glmnet")
  pr <- oal_problem(oal_data())
  expect_error(fs_select(pr, "outcome_adaptive_lasso", powers = NA),
    "`powers` must")
  expect_error(fs_select(pr, "outcome_adaptive_lasso", rate = -1),
    "`rate` must")
})


# From fs_plant() to fs_effect() --------------------------------------

test_that("both causal selectors run from fs_plant() to fs_effect()", {
  skip_if_not_installed("glmnet")
  set.seed(5L)
  x <- matrix(stats::rnorm(800L), ncol = 4L)
  trt <- rep(0:1, 100L)
  sim <- fs_plant(x, trt, effect = 0.5, seed = 2L, protect = TRUE)
  for (id in c("post_double", "outcome_adaptive_lasso")) {
    res <- fs_select(sim, id)
    expect_identical(res$status, "selected")
    est <- fs_effect(sim, adjust = "selected", selections = list(res))
    expect_equal(est$truth, 0.5)
    expect_true(is.finite(est$estimate))
  }
})
