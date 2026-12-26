# The protected treatment (study layer B-c, decision D4 (a)). The oracle is
# the causal structure of the regimes, not the package: in cinelli_9 the
# control Z is a pure instrument (Z -> X -> Y), so given the treatment X it
# is independent of the outcome and a selector that keeps X in every fit
# drops it, while one that selects on the outcome alone keeps it as often
# as Z predicts Y through X (note B1, finding A3). In cinelli_1 Z is a
# confounder (Z -> X, Z -> Y) and must be kept either way.

kept_rate <- function(regime, id, protect, seeds = 1:20, n = 400L) {
  kept <- vapply(seeds, function(s) {
    sim <- fs_plant(regime = regime, n = n, seed = s, protect = protect)
    res <- fs_select(sim$problem, id, seed = s)
    expect_identical(res$status, "selected")
    length(res$selected) > 0L
  }, logical(1L))
  sum(kept)
}


# The problem ----------------------------------------------------------------

test_that("fs_problem() keeps protected columns beside the candidates", {
  x <- matrix(stats::rnorm(40L), ncol = 2L, dimnames = list(NULL, c("a", "b")))
  t <- matrix(stats::rnorm(20L), ncol = 1L, dimnames = list(NULL, "trt"))
  pr <- fs_problem(stats::rnorm(20L), x, protect = t)
  expect_identical(colnames(pr$x), c("a", "b"))
  expect_identical(colnames(pr$protect), "trt")
  expect_output(print(pr), "protected: trt")
  expect_null(fs_problem(stats::rnorm(20L), x)$protect)
})


test_that("fs_problem() refuses malformed protected columns", {
  x <- matrix(stats::rnorm(40L), ncol = 2L, dimnames = list(NULL, c("a", "b")))
  y <- stats::rnorm(20L)
  expect_error(fs_problem(y, x, protect = stats::rnorm(20L)), "numeric matrix")
  expect_error(fs_problem(y, x, protect = matrix(1, 19L, 1L,
    dimnames = list(NULL, "t"))), "one row per row")
  expect_error(fs_problem(y, x, protect = matrix(1, 20L, 1L)), "column names")
  expect_error(fs_problem(y, x, protect = matrix(c(1, NA), 20L, 1L,
    dimnames = list(NULL, "t"))), "missing")
  expect_error(fs_problem(y, x, protect = matrix(1, 20L, 1L,
    dimnames = list(NULL, "a"))), "share column names: a")
})


# Methods and declines ---------------------------------------------------------

test_that("the methods that protect keep an unpenalised route or read the treatment", {
  m <- fs_methods("all")
  expect_type(m$protects, "logical")
  expect_setequal(m$id[m$protects], c("lasso", "elastic_net", "group_lasso",
    "sparse_group_lasso", "adaptive_lasso", "relaxed_lasso", "mcp", "scad",
    "group_mcp", "group_scad", "post_double",
    "outcome_adaptive_lasso"))
  expect_error(fs_method("m", "M", run = function(problem, tuning) NULL,
    protects = NA), "`protects` must be TRUE or FALSE")
})


test_that("a method that cannot protect declines a protected problem", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_1", n = 100L, seed = 1L)
  res <- fs_select(sim$problem, "marginal_bh")
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_cannot_protect")
  expect_match(res$message, "protected columns of the fs_problem \\(X\\)")
  open <- fs_plant(regime = "cinelli_1", n = 100L, seed = 1L,
    protect = FALSE)
  expect_identical(fs_select(open$problem, "marginal_bh")$status, "selected")
})


test_that("protected results index the candidates alone", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("glmnet")
  skip_if_not_installed("ncvreg")
  sim <- fs_plant(regime = "hahn_ric", n = 150L, seed = 2L)
  p <- ncol(sim$problem$x)
  for (id in c("lasso", "adaptive_lasso", "relaxed_lasso", "mcp", "scad")) {
    res <- fs_select(sim$problem, id, seed = 3L)
    expect_identical(res$status, "selected", label = id)
    expect_length(res$scores, p)
    expect_length(res$estimates, p)
    expect_true(all(res$selected %in% seq_len(p)), label = id)
    expect_false(anyNA(unlist(res$path)), label = id)
  }
})


test_that("grpreg keeps protected columns in group 0", {
  skip_if_not_installed("grpreg")
  set.seed(4L)
  n <- 200L
  x <- matrix(stats::rnorm(n * 6L), n, dimnames = list(NULL, paste0("w", 1:6)))
  t <- matrix(stats::rnorm(n), n, dimnames = list(NULL, "trt"))
  y <- 2 * t[, 1L] + x[, 1L] + x[, 2L] + stats::rnorm(n)
  pr <- fs_problem(y, x, block = c(1L, 1L, 2L, 2L, 3L, 3L), protect = t)
  res <- fs_select(pr, "group_mcp", seed = 5L)
  expect_identical(res$status, "selected")
  expect_length(res$estimates, 6L)
  expect_identical(res$selected, 1:2)
})


# The causal oracle ------------------------------------------------------------

test_that("a protected selector drops a pure instrument", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("glmnet")
  skip_if_not_installed("ncvreg")
  # Measured 2026-12-03 at n = 400 over 30 seeds: 0 of 30 kept protected,
  # 14 of 30 unprotected, for each of mcp, scad, lasso and elastic_net.
  # relaxed_lasso fits glmnet, which needs two columns, so it runs
  # protected only.
  for (id in c("mcp", "scad", "relaxed_lasso")) {
    expect_lte(kept_rate("cinelli_9", id, protect = TRUE), 1L)
  }
  for (id in c("mcp", "scad")) {
    expect_gte(kept_rate("cinelli_9", id, protect = FALSE), 5L)
  }
})


test_that("a protected selector keeps a confounder", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("ncvreg")
  skip_if_not_installed("glmnet")
  for (id in c("mcp", "relaxed_lasso")) {
    expect_gte(kept_rate("cinelli_1", id, protect = TRUE), 18L)
  }
})


test_that("MCP at the first lambda keeps no penalised column", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("ncvreg")
  # Seed 1: cross-validation picks the first lambda, where ncvreg's
  # tolerance leaves the instrument at about 5e-5 (seen 2026-12-03).
  sim <- fs_plant(regime = "cinelli_9", n = 400L, seed = 1L)
  res <- fs_select(sim$problem, "mcp", seed = 1L)
  expect_identical(res$selected, integer(0L))
  expect_identical(res$estimates, 0)
})


# fs_plant() and the study factor ----------------------------------------------

test_that("fs_plant() protects the treatment of a regime by default", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_1", n = 50L, seed = 6L)
  expect_identical(colnames(sim$problem$protect), "X")
  expect_equal(sim$problem$protect[, 1L], sim$truth$causal$treatment)
  expect_false("X" %in% colnames(sim$problem$x))
  open <- fs_plant(regime = "cinelli_1", n = 50L, seed = 6L, protect = FALSE)
  expect_null(open$problem$protect)
  expect_identical(open$problem$x, sim$problem$x)
  expect_error(fs_plant(regime = "cinelli_1", n = 50L, seed = 6L,
    protect = NA), "`protect` must be TRUE or FALSE")
})


test_that("fs_plant() protects a two-valued treatment when asked", {
  set.seed(4L)
  x <- matrix(stats::rnorm(400L), ncol = 4L)
  trt <- rep(c("b", "a"), 50L)
  sim <- fs_plant(x, trt, effect = 0.5, seed = 1L, protect = TRUE)
  expect_identical(sim$problem$protect,
    cbind(treatment = as.numeric(trt == "b")))
  # the default is as before, and only the protected column differs
  plain <- fs_plant(x, trt, effect = 0.5, seed = 1L)
  expect_null(plain$problem$protect)
  expect_identical(fs_plant(x, trt, effect = 0.5, seed = 1L,
    protect = FALSE), plain)
  expect_identical(sim$problem$y, plain$problem$y)
  expect_identical(sim$truth, plain$truth)
  expect_error(fs_plant(x, rep(1:4, 25L), effect = 0.5, seed = 1L,
    protect = TRUE), "this one takes 4 values")
  expect_error(fs_plant(x, trt, seed = 1L, protect = NA),
    "`protect` must be TRUE or FALSE")
})


test_that("protect in fs_grid() runs the treatment in and out of the problem", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "Treatment in or out.",
    data = fs_grid("cinelli_9", n = 120L, protect = c(TRUE, FALSE)),
    methods = "marginal_bh", target = "effect", references = "none",
    n_sim = 4L, seed = 15L)
  expect_output(print(study), paste0("Declines    1 of 1 selector cannot ",
    "keep the treatment in their fits and decline in the 1 mechanism that ",
    "protects it \\(marginal_bh\\)"))
  run <- fs_run(study)
  st <- run$status[run$status$arm == "marginal_bh", ]
  labels <- vapply(study$mechanisms, `[[`, character(1L), "label")
  expect_true(all(st$status[st$mechanism == labels[1L]] == "declined"))
  expect_true(all(st$reason_code[st$mechanism == labels[1L]] ==
    "selection_method_cannot_protect"))
  expect_true(all(st$status[st$mechanism == labels[2L]] == "selected"))
  # The regime and its known costs do not depend on protect.
  expect_identical(study$mechanisms[[1L]]$regime$coef,
    study$mechanisms[[2L]]$regime$coef)
})


# What each adapter hands its backend ------------------------------------------
# The oracle is each backend's documented interface: penalty.factor = 0 in
# glmnet 5.0 and ncvreg 3.16.0 ("always in the model without shrinkage"),
# group 0 in grpreg 3.6.0 ("included in the model without being
# penalized"), and the protected formula of the host's fold-wise path.

protected_problem <- function() {
  set.seed(7L)
  n <- 120L
  x <- matrix(stats::rnorm(n * 4L), n, dimnames = list(NULL, paste0("w", 1:4)))
  t <- matrix(stats::rnorm(n), n, dimnames = list(NULL, "trt"))
  y <- t[, 1L] + x[, 1L] + stats::rnorm(n)
  fs_problem(y, x, block = c(1L, 1L, 2L, 2L), protect = t)
}


test_that("glmnet adapters pass the protected column with penalty factor 0", {
  skip_if_not_installed("glmnet")
  seen <- list()
  real <- glmnet::cv.glmnet
  local_mocked_bindings(cv.glmnet = function(x, y, ...) {
    seen[[length(seen) + 1L]] <<- list(cols = colnames(x),
      pf = list(...)$penalty.factor)
    real(x, y, ...)
  }, .package = "glmnet")
  pr <- protected_problem()
  for (id in c("adaptive_lasso", "relaxed_lasso")) {
    fs_select(pr, id, seed = 1L)
  }
  expect_length(seen, 3L)
  for (s in seen) {
    expect_identical(s$cols, c("w1", "w2", "w3", "w4", "trt"))
    expect_identical(unname(s$pf[5L]), 0)
    expect_true(all(s$pf[1:4] > 0))
  }
})


test_that("ncvreg and grpreg adapters leave the protected column unpenalised", {
  skip_if_not_installed("ncvreg")
  skip_if_not_installed("grpreg")
  pr <- protected_problem()
  seen_pf <- NULL
  real_ncv <- ncvreg::cv.ncvreg
  local_mocked_bindings(cv.ncvreg = function(X, y, ...) {
    seen_pf <<- list(...)$penalty.factor
    real_ncv(X, y, ...)
  }, .package = "ncvreg")
  fs_select(pr, "mcp", seed = 1L)
  expect_identical(seen_pf, c(1, 1, 1, 1, 0))
  seen_group <- NULL
  real_grp <- grpreg::cv.grpreg
  local_mocked_bindings(cv.grpreg = function(X, y, group, ...) {
    seen_group <<- group
    real_grp(X, y, group, ...)
  }, .package = "grpreg")
  fs_select(pr, "group_mcp", seed = 1L)
  expect_identical(seen_group, c(1L, 1L, 2L, 2L, 0L))
})


test_that("the fold-wise path takes the protected column as protected", {
  skip_if_not_installed("glmnet")
  pr <- protected_problem()
  seen <- NULL
  real <- .fb_sel_cv
  spy <- function(data, response, protected, ...) {
    seen <<- list(protected = protected, values = data$.p1)
    real(data, response, protected, ...)
  }
  local_mocked_bindings(.fb_sel_cv = spy)
  fs_select(pr, "lasso", seed = 1L)
  expect_identical(all.vars(seen$protected), ".p1")
  expect_identical(seen$values, unname(pr$protect[, 1L]))
})
