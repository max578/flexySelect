# A selection must not depend on the unit or the origin in which the response
# or a column was recorded. Each block moves the data and compares the result
# with the planted support, with a direct backend call on data standardised
# here in base R, or with a closed form.

# Three strong columns among p, on unit scale
units_data <- function(seed, n = 200L, p = 10L, beta = c(0.8, -0.7, 0.6)) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  list(x = x, y = drop(x[, 1:3] %*% beta) + stats::rnorm(n))
}

# Centred, with divisor n in the variance
units_std <- function(x) {
  n <- nrow(x)
  scale(x) * sqrt(n / (n - 1))
}

units_scale <- function(x) {
  n <- nrow(x)
  apply(x, 2L, stats::sd) * sqrt((n - 1) / n)
}

units_torch <- function() {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  if (torch::torch_get_num_threads() != 1L) {
    torch::torch_set_num_threads(1L)
  }
}

test_that("ss_lasso selects the same columns in any unit of the response", {
  skip_if_not_installed("SSLASSO")
  d <- units_data(11L)
  # the backend itself, on data standardised here
  fit <- SSLASSO::SSLASSO(units_std(d$x), d$y / stats::sd(d$y),
    variance = "unknown")
  beta <- unname(fit$beta[, ncol(fit$beta)]) * stats::sd(d$y) /
    units_scale(d$x)
  expect_identical(which(beta != 0), 1:3)
  for (unit in c(1000, 100, 0.01)) {
    res <- fs_select(fs_problem(unit * d$y, d$x), "ss_lasso")
    expect_identical(res$selected, 1:3, info = paste("unit", unit))
    expect_equal(res$estimates / unit, beta, info = paste("unit", unit))
  }
})

test_that("vgate selects the same columns in any unit or origin of the response", {
  skip_on_cran()  # about 7 s: four fits of a gate and a network
  units_torch()
  d <- units_data(12L, p = 8L)
  run <- function(y) {
    fs_select(fs_problem(y, d$x), "vgate", seed = 1L, epochs = 500L)
  }
  standard <- run((d$y - mean(d$y)) / stats::sd(d$y))
  expect_true(all(1:3 %in% standard$selected))
  for (moved in list(10 * d$y, d$y + 50, d$y / 100)) {
    res <- run(moved)
    expect_identical(res$selected, standard$selected)
    # noisy training steps magnify the rounding of a change of unit
    expect_equal(res$scores, standard$scores, tolerance = 0.05)
  }
})

test_that("lassonet runs on a response with a large spread, with the same result", {
  units_torch()
  d <- units_data(13L, p = 6L)
  run <- function(y) {
    fs_select(fs_problem(y, d$x), "lassonet", seed = 1L, epochs = 20L,
      dense_epochs = 100L, path_step = 0.4)
  }
  unit <- run(d$y)
  large <- run(1000 * d$y + 300)
  expect_true(all(1:3 %in% large$selected))
  expect_identical(large$selected, unit$selected)
  expect_equal(large$scores, unit$scores, tolerance = 1e-6)
})

test_that("bayes_b and bayes_c do not depend on the origin or unit of the columns", {
  skip_if_not_installed("BGLR")
  d <- units_data(14L)
  moved <- sweep(d$x, 2L, rep(c(1, 50, 0.02, 1, 5), 2L), "*") + 100
  for (id in c("bayes_b", "bayes_c")) {
    res <- fs_select(fs_problem(d$y, moved), id, seed = 5L, n_iter = 1500L,
      burn_in = 500L)
    expect_identical(res$selected, 1:3, info = id)
    ols <- unname(stats::coef(stats::lm(d$y ~ moved)))[2:4]
    expect_equal(res$estimates[1:3], ols, tolerance = 0.1, info = id)
  }
})

test_that("sparse_vb does not depend on the units or the origin of the data", {
  skip_if_not_installed("sparsevb")
  skip_if_not_installed("glmnet")
  d <- units_data(15L)
  set.seed(5L)
  fit <- sparsevb::svb.fit(units_std(d$x), d$y / stats::sd(d$y) -
    mean(d$y) / stats::sd(d$y), family = "linear", intercept = TRUE)
  beta <- fit$mu * fit$gamma * stats::sd(d$y) / units_scale(d$x)
  expect_identical(which(fit$gamma >= 0.5), 1:3)
  cases <- list(origin = fs_problem(d$y, d$x + 100),
    unit = fs_problem(1000 * d$y, d$x))
  for (nm in names(cases)) {
    res <- fs_select(cases[[nm]], "sparse_vb", seed = 5L)
    expect_identical(res$selected, 1:3, info = nm)
    expect_equal(res$scores, fit$gamma, tolerance = 1e-6, info = nm)
    expect_equal(res$estimates / if (nm == "unit") 1000 else 1, beta,
      tolerance = 1e-6, info = nm)
  }
})

test_that("varbvs finds the same columns when a column's unit changes", {
  skip_if_not_installed("varbvs")
  d <- units_data(16L)
  small <- fs_select(fs_problem(d$y, d$x / 100), "varbvs", seed = 5L)
  expect_identical(small$selected, 1:3)
  ols <- unname(stats::coef(stats::lm(d$y ~ d$x[, 1:3])))[-1L]
  expect_equal(small$estimates[1:3] / 100, ols, tolerance = 0.05)
})

test_that("spike_slab does not depend on the origin of the columns", {
  skip_if_not_installed("BoomSpikeSlab")
  d <- units_data(17L)
  here <- fs_select(fs_problem(d$y, d$x), "spike_slab", seed = 5L)
  there <- fs_select(fs_problem(d$y + 50, d$x + 100), "spike_slab", seed = 5L)
  expect_identical(there$selected, 1:3)
  expect_equal(there$estimates, here$estimates, tolerance = 1e-6)
  expect_equal(there$scores, here$scores, tolerance = 1e-6)
})

test_that("glmm_lasso does not depend on the unit or origin of a Gaussian response", {
  skip_if_not_installed("glmmLasso")
  skip_if_not_installed("lme4")
  d <- units_data(18L, p = 8L)
  g <- factor(rep(1:20, each = 10L))
  y <- d$y + stats::rnorm(20L, sd = 0.6)[g]
  run <- function(y) {
    out <- NULL
    utils::capture.output(out <- fs_select(fs_problem(y, d$x, groups = g),
      "glmm_lasso", n_lambda = 12L))
    out
  }
  unit <- run(y)
  large <- run(100 * y + 5000)
  expect_identical(unit$selected, 1:3)
  expect_identical(large$selected, 1:3)
  expect_equal(large$estimates / 100, unit$estimates, tolerance = 1e-5)
})

test_that("rule \"savs\" is applied to standardised columns and response", {
  set.seed(19L)
  n <- 100L
  x <- matrix(stats::rnorm(n * 4L), n, 4L)
  beta <- c(0.5, 0.15, -0.3, 0.02)
  # On columns of squared norm n equation 2 keeps column j when
  # |b_j| n > 1 / b_j^2, that is |b_j|^3 > 1 / n, with b_j standardised
  keep <- which(abs(beta * units_scale(x))^3 > 1 / n)
  expect_identical(keep, c(1L, 3L))
  expect_identical(.fs_posterior_set("savs", beta = beta, x = x + 100), keep)
  expect_identical(.fs_posterior_set("savs", beta = beta * 1000, x = x / 1000),
    keep)
})

test_that("rule \"savs\" gives the same set in any unit of the response", {
  skip_if_not_installed("susieR")
  d <- units_data(20L)
  for (unit in c(0.01, 100)) {
    res <- fs_select(fs_problem(unit * d$y, d$x), "susie", rule = "savs")
    expect_identical(res$selected, 1:3, info = paste("unit", unit))
  }
})

test_that("sis, l0_learn, adaptive_lasso and elastic_net do not depend on the units", {
  needs <- c(sis = "SIS", l0_learn = "L0Learn", adaptive_lasso = "glmnet",
    elastic_net = "glmnet")
  for (id in names(needs)[vapply(needs, requireNamespace, logical(1L),
    quietly = TRUE)]) {
    for (seed in 4:6) {
      pr <- fs_design(n = 150L, p = 8L, n_true = 3L, r2 = 0.5,
        seed = seed)$problem
      ref <- fs_select(pr, id, seed = 7L)
      expect_gt(length(ref$selected), 0L)
      unit <- rep(c(100, 1, 0.01, 1), 2L)
      for (y_unit in c(100, 0.01)) {
        moved <- pr
        moved$x[] <- sweep(pr$x, 2L, unit, "*") + 200
        moved$y <- y_unit * pr$y + 1000
        res <- fs_select(moved, id, seed = 7L)
        label <- paste(id, "seed", seed, "unit of y", y_unit)
        expect_identical(res$selected, ref$selected, info = label)
        expect_equal(res$estimates * unit / y_unit, ref$estimates,
          tolerance = 1e-4, info = label)
      }
    }
  }
})

test_that("a constant column is never selected and never stops a Bayesian method", {
  needs <- c(bas_mpm = "BAS", horseshoe = "bayesreg", bayes_lasso = "bayesreg")
  pr <- fs_design(n = 150L, p = 8L, n_true = 3L, r2 = 0.5, seed = 4L)$problem
  pr$x[, 5L] <- 0.1
  for (id in names(needs)[vapply(needs, requireNamespace, logical(1L),
    quietly = TRUE)]) {
    res <- fs_select(pr, id, seed = 7L)
    expect_identical(res$status, "selected", info = id)
    expect_false(5L %in% res$selected, info = id)
    expect_identical(res$scores[[5L]], 0, info = id)
  }
})

test_that("a method that needs two columns declines one by code", {
  one <- fs_design(n = 60L, p = 1L, n_true = 1L, seed = 1L)
  needs <- c(ss_lasso = "SSLASSO", sparse_vb = "sparsevb")
  for (id in names(needs)[vapply(needs, requireNamespace, logical(1L),
    quietly = TRUE)]) {
    res <- fs_select(one, id, seed = 1L)
    expect_identical(res$status, "declined", info = id)
    expect_identical(res$reason_code, "selection_method_columns_too_few",
      info = id)
  }
})
