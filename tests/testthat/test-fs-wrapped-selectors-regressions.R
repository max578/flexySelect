# Wrapped selectors: the chosen path point, the caller's random stream, one
# parameterisation of main effects, constant and too few columns, collinear
# columns, threads, and what the methods declare.

test_that("mcp reads its coefficients at the chosen penalty when a path point is dropped", {
  skip_if_not_installed("ncvreg")
  # One extreme row makes the held-out error of some path points infinite,
  # and cv.ncvreg() leaves those points out of its error curve.
  set.seed(533L)
  x <- matrix(stats::rnorm(60L * 6L), 60L, 6L)
  x[1L, ] <- x[1L, ] * 1000 * stats::rbinom(6L, 1L, 0.5)
  eta <- 0.5 * x[, 2L] - 0.5 * x[, 3L]
  eta[1L] <- 0
  y <- stats::rpois(60L, exp(eta))
  set.seed(1L)
  fold <- sample(rep_len(1:5, 60L))
  cv <- suppressWarnings(ncvreg::cv.ncvreg(x, y, family = "poisson",
    penalty = "MCP", gamma = 3, nfolds = 5L, fold = fold))
  expect_lt(length(cv$lambda), length(cv$fit$lambda))
  b <- unname(cv$fit$beta[-1L, which(cv$fit$lambda == cv$lambda.min)])
  res <- suppressWarnings(fs_select(fs_problem(y, x, family = "poisson"),
    "mcp", nfolds = 5L, rule = "min", seed = 1L))
  expect_equal(res$estimates, b)
})

test_that("group_mcp reads its coefficients at the chosen penalty when a path point is dropped", {
  skip_if_not_installed("grpreg")
  set.seed(926L)
  x <- matrix(stats::rnorm(60L * 6L), 60L, 6L)
  x[1L, ] <- x[1L, ] * 1000 * stats::rbinom(6L, 1L, 0.5)
  eta <- 0.5 * x[, 2L] - 0.5 * x[, 3L]
  eta[1L] <- 0
  y <- stats::rpois(60L, exp(eta))
  block <- c(1L, 1L, 2L, 2L, 3L, 3L)
  set.seed(1L)
  fold <- sample(rep_len(1:5, 60L))
  cv <- suppressWarnings(grpreg::cv.grpreg(x, y, group = block,
    family = "poisson", penalty = "grMCP", nfolds = 5L, fold = fold))
  expect_lt(length(cv$lambda), length(cv$fit$lambda))
  b <- unname(cv$fit$beta[-1L, which(cv$fit$lambda == cv$lambda.min)])
  res <- suppressWarnings(fs_select(fs_problem(y, x, family = "poisson",
    block = block), "group_mcp", nfolds = 5L, rule = "min", seed = 1L))
  expect_equal(res$estimates, b)
})

test_that("l0_learn and best_subset leave the caller's random stream in place", {
  skip_if_not_installed("L0Learn")
  skip_if_not_installed("abess")
  withr::local_preserve_seed()
  pr <- fs_design(n = 100L, p = 5L, n_true = 2L, seed = 1L)$problem
  # each method takes one draw, the seed it hands to its backend
  set.seed(5L)
  sample.int(.Machine$integer.max, 1L)
  after_one_draw <- stats::runif(3L)
  for (id in c("l0_learn", "best_subset")) {
    set.seed(5L)
    fs_select(pr, id)
    expect_identical(stats::runif(3L), after_one_draw, label = id)
  }
})

test_that("glinternet and hiernet report main effects at the mean of the other columns", {
  skip_if_not_installed("glinternet")
  skip_if_not_installed("hierNet")
  set.seed(1L)
  z <- matrix(stats::rnorm(400L * 4L), 400L, 4L)
  y <- z[, 1L] + z[, 2L] + z[, 1L] * z[, 2L] + stats::rnorm(400L)
  x <- sweep(z, 2L, c(5, 5, 0, 0), "+")
  xc <- scale(x, center = TRUE, scale = FALSE)
  main <- unname(stats::coef(stats::lm(y ~ xc[, 1L] * xc[, 2L]))[2:3])
  for (id in c("glinternet", "hiernet")) {
    res <- fs_select(fs_problem(y, x), id, rule = "min", seed = 1L)
    # shrinkage moves the estimates by 0.1 to 0.2 at most
    expect_lt(max(abs(res$estimates[1:2] - main)), 0.3, label = id)
  }
  # the origin of a column does not change its estimate
  at_zero <- fs_select(fs_problem(y, z), "glinternet", rule = "min", seed = 1L)
  shifted <- fs_select(fs_problem(y, x), "glinternet", rule = "min", seed = 1L)
  expect_equal(shifted$estimates, at_zero$estimates, tolerance = 1e-3)
  expect_equal(shifted$scores, at_zero$scores, tolerance = 1e-3)
})

test_that("a constant column is ignored by the methods whose backend stops on it", {
  ids <- c(best_subset = "abess", hiernet = "hierNet", sis = "SIS",
    knockoff = "knockoff", mirror_ds = "glmnet")
  withr::local_preserve_seed()
  set.seed(6L)
  x <- matrix(stats::rnorm(150L * 8L), 150L, 8L)
  y <- x[, 1L] - x[, 2L] + stats::rnorm(150L)
  with_const <- cbind(x[, 1:4], 0.1, x[, 5:8])
  back <- c(1:4, 6:9)
  for (id in names(ids)) {
    skip_if_not_installed(ids[[id]])
    without <- fs_select(fs_problem(y, x), id, seed = 2L)
    res <- fs_select(fs_problem(y, with_const), id, seed = 2L)
    expect_identical(res$selected, back[without$selected], label = id)
    expect_identical(res$scores[5L], 0, label = id)
    expect_equal(res$scores[back], without$scores, label = id)
    if (!is.null(without$estimates)) {
      expect_identical(res$estimates[5L], 0, label = id)
      expect_equal(res$estimates[back], without$estimates, label = id)
    }
  }
})

test_that("too few columns for a method is a typed decline", {
  ids <- c(adaptive_lasso = "glmnet", relaxed_lasso = "glmnet",
    hiernet = "hierNet", stability_stabs = "stabs", stability_sharp = "sharp",
    rf_importance = "ranger", mirror_ds = "glmnet", mirror_mds = "glmnet")
  set.seed(1L)
  x <- matrix(stats::rnorm(500L), 100L, 5L)
  y <- x[, 1L] + stats::rnorm(100L)
  for (id in names(ids)) {
    skip_if_not_installed(ids[[id]])
    res <- fs_select(fs_problem(y, x[, 1L, drop = FALSE]), id, seed = 1L)
    expect_identical(res$status, "declined", label = id)
    expect_identical(res$reason_code, "selection_method_columns_too_few",
      label = id)
    expect_match(res$message, id, fixed = TRUE)
  }
  for (p in c(2L, 3L, 5L)) {
    res <- fs_select(fs_problem(y, x[, seq_len(p)]), "stability_stabs",
      seed = 1L)
    expect_identical(res$reason_code, "selection_method_columns_too_few",
      label = paste("p =", p))
    expect_match(res$message, "PFER")
  }
})

test_that("mirror_ds names collinear columns when they stop the second half", {
  skip_if_not_installed("glmnet")
  set.seed(1L)
  x <- matrix(stats::rnorm(150L * 8L), 150L, 8L,
    dimnames = list(NULL, paste0("v", 1:8)))
  x[, 5L] <- x[, 1L]
  y <- x[, 1L] - x[, 2L] + stats::rnorm(150L)
  expect_error(fs_select(fs_problem(y, x), "mirror_ds", seed = 3L),
    "collinear.*`v5`")
})

test_that("neither data-splitting method declares a controlled error rate", {
  reg <- .fs_registry()
  expect_identical(reg$mirror_ds$controls, NA_character_)
  expect_identical(reg$mirror_mds$controls, NA_character_)
})

test_that("rf_importance grows every forest on one thread", {
  skip_if_not_installed("ranger")
  threads <- list()
  grow <- ranger::ranger
  testthat::local_mocked_bindings(
    ranger = function(..., num.threads = NULL) {
      threads[[length(threads) + 1L]] <<- num.threads
      grow(..., num.threads = 1L)
    },
    .package = "ranger"
  )
  pr <- fs_design(n = 60L, p = 4L, n_true = 1L, seed = 1L)$problem
  fs_select(pr, "rf_importance", num.trees = 20L, num.permutations = 25L,
    seed = 1L)
  # the forest and one refit per permutation
  expect_length(threads, 26L)
  expect_true(all(vapply(threads, identical, logical(1L), 1L)))
})

test_that("forward_stepwise reports whether its final fit converged", {
  set.seed(3L)
  x <- matrix(stats::rnorm(400L), 100L, 4L)
  apart <- fs_problem(as.numeric(x[, 1L] > 0), x, family = "binomial")
  res <- suppressWarnings(fs_select(apart, "forward_stepwise"))
  final <- suppressWarnings(stats::glm(apart$y ~ x[, res$selected],
    family = "binomial"))
  expect_false(final$converged)
  expect_identical(res$converged, final$converged)
  fine <- fs_design(n = 100L, p = 4L, n_true = 1L, seed = 1L)$problem
  expect_true(fs_select(fine, "forward_stepwise")$converged)
})
