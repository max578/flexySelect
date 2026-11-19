# rf_importance (ranger) and boruta (Boruta), checked against direct calls.

# Per-method arguments that keep a run short.
fast_args <- function(m, ...) {
  c(list(num.trees = 100L),
    if (m$id == "rf_importance") list(num.permutations = 20L), list(...))
}

trees_sim <- function(family = "gaussian", n = 200L, p = 15L, r2 = 0.6,
                      seed = 3L, ...) {
  fs_design(n = n, p = p, n_true = 3L, r2 = r2, family = family, seed = seed,
    ...)
}

# The response as the backends need it, written out here and not borrowed
# from the runner.
direct_y <- function(problem) {
  if (problem$family == "binomial") factor(problem$y) else problem$y
}

test_that("the methods declare their families, backend and tuning", {
  rf <- .fs_method_rf_importance()
  bo <- .fs_method_boruta()
  expect_identical(rf$id, "rf_importance")
  expect_identical(bo$id, "boruta")
  for (m in list(rf, bo)) {
    expect_identical(m$families, c("gaussian", "binomial"))
    expect_identical(m$route, "whitened")
    expect_identical(m$output, "ranking")
  }
  expect_identical(rf$backend, "ranger")
  expect_identical(bo$backend, "Boruta")
  expect_identical(rf$tuning$alpha, 0.05)
  expect_identical(bo$tuning$pValue, 0.01)
})

test_that("declared defaults match the backend defaults", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("Boruta")
  expect_equal(.fs_method_rf_importance()$tuning$num.trees,
    formals(ranger::ranger)$num.trees)
  expect_equal(.fs_method_rf_importance()$tuning$num.permutations,
    formals(ranger::importance_pvalues)$num.permutations)
  expect_equal(.fs_method_boruta()$tuning$num.trees,
    formals(Boruta::getImpFruZ)$ntree)
  expect_equal(.fs_method_boruta()$tuning$pValue,
    formals(utils::getFromNamespace("Boruta.default", "Boruta"))$pValue)
  expect_equal(.fs_method_boruta()$tuning$maxRuns,
    formals(utils::getFromNamespace("Boruta.default", "Boruta"))$maxRuns)
})

test_that("rf_importance matches a direct ranger call under one seed", {
  skip_if_not_installed("ranger")
  skip_on_cran()
  sim <- trees_sim(n = 150L, p = 10L)
  dat <- data.frame(y = direct_y(sim$problem), sim$problem$x)
  for (alpha in c(0.05, 0.2)) {
    res <- fs_select(sim$problem, .fs_method_rf_importance(),
      num.trees = 100L, num.permutations = 30L, alpha = alpha, seed = 7L)
    set.seed(7L)
    rf <- ranger::ranger(y ~ ., data = dat, num.trees = 100,
      importance = "permutation", verbose = FALSE)
    pv <- ranger::importance_pvalues(rf, method = "altmann",
      num.permutations = 30, formula = y ~ ., data = dat, verbose = FALSE)
    expect_identical(res$status, "selected")
    expect_identical(res$selected, unname(which(pv[, "pvalue"] < alpha)))
    expect_equal(res$scores, unname(pv[, "importance"]))
    expect_identical(res$score_type, "ranking")
    expect_null(res$estimates)
  }
})

test_that("boruta matches a direct Boruta call under one seed", {
  skip_if_not_installed("Boruta")
  skip_on_cran()
  sim <- trees_sim()
  res <- fs_select(sim$problem, .fs_method_boruta(), num.trees = 200L,
    seed = 7L)
  set.seed(7L)
  b <- Boruta::Boruta(as.data.frame(sim$problem$x), sim$problem$y,
    ntree = 200, num.threads = 1)
  st <- Boruta::attStats(b)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, unname(which(b$finalDecision == "Confirmed")))
  expect_equal(res$scores, unname(st$medianImp))
  expect_identical(res$score_type, "ranking")
  expect_null(res$estimates)
})

test_that("boruta leaves tentative columns out", {
  skip_if_not_installed("Boruta")
  sim <- trees_sim()
  # Few runs leave undecided columns Tentative; none of them may be selected.
  res <- fs_select(sim$problem, .fs_method_boruta(), maxRuns = 11L,
    num.trees = 100L, seed = 2L)
  set.seed(2L)
  b <- Boruta::Boruta(as.data.frame(sim$problem$x), sim$problem$y,
    maxRuns = 11, ntree = 100, num.threads = 1)
  expect_true(any(b$finalDecision == "Tentative"))
  expect_identical(res$selected, unname(which(b$finalDecision == "Confirmed")))
  expect_false(any(res$selected %in% which(b$finalDecision == "Tentative")))
})

test_that("a strong-signal design selects the truth", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("Boruta")
  skip_on_cran()
  sim <- trees_sim(n = 300L, p = 15L, r2 = 0.8, seed = 11L)
  for (m in list(.fs_method_rf_importance(), .fs_method_boruta())) {
    res <- do.call(fs_select, c(list(sim$problem, m),
      fast_args(m, seed = 5L)))
    expect_true(all(sim$truth$support %in% res$selected), label = m$id)
  }
})

test_that("each declared family returns a selection", {
  skip_on_cran()
  skip_if_not_installed("ranger")
  skip_if_not_installed("Boruta")
  for (fam in c("gaussian", "binomial")) {
    sim <- trees_sim(family = fam, n = 200L, p = 10L, r2 = 0.5, seed = 2L)
    for (m in list(.fs_method_rf_importance(), .fs_method_boruta())) {
      res <- do.call(fs_select, c(list(sim$problem, m),
        fast_args(m, seed = 4L)))
      lab <- paste(m$id, fam)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$score_type, "ranking", label = lab)
      expect_length(res$scores, 10L)
      expect_true(all(is.finite(res$scores)), label = lab)
    }
  }
})

test_that("a count response is declined by the seam", {
  sim <- trees_sim(family = "poisson", n = 100L, p = 6L, seed = 1L)
  for (m in list(.fs_method_rf_importance(), .fs_method_boruta())) {
    expect_identical(fs_select(sim$problem, m)$status, "declined")
  }
})

test_that("the same seed gives the same selection", {
  skip_on_cran()
  skip_if_not_installed("ranger")
  skip_if_not_installed("Boruta")
  sim <- trees_sim(n = 150L, p = 8L)
  for (m in list(.fs_method_rf_importance(), .fs_method_boruta())) {
    a <- do.call(fs_select, c(list(sim$problem, m), fast_args(m, seed = 9L)))
    b <- do.call(fs_select, c(list(sim$problem, m), fast_args(m, seed = 9L)))
    expect_identical(a$selected, b$selected, label = m$id)
    expect_equal(a$scores, b$scores, label = m$id)
  }
})

test_that("bad tuning values stop with a message naming the argument", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("Boruta")
  sim <- trees_sim(n = 100L, p = 6L, seed = 1L)
  rf <- .fs_method_rf_importance()
  expect_error(fs_select(sim$problem, rf, alpha = 0), "`alpha`")
  expect_error(fs_select(sim$problem, rf, alpha = 1), "`alpha`")
  expect_error(fs_select(sim$problem, rf, alpha = c(0.05, 0.1)), "`alpha`")
  expect_error(fs_select(sim$problem, rf, alpha = "a"), "`alpha`")
  expect_error(fs_select(sim$problem, rf, num.trees = 0L), "`num.trees`")
  expect_error(fs_select(sim$problem, rf, num.permutations = 0L),
    "`num.permutations`")
  expect_error(fs_select(sim$problem, rf, num.permutations = 1.5),
    "`num.permutations`")
  # 1 / (10 + 1) is not below alpha = 0.05: nothing could ever be selected
  expect_error(fs_select(sim$problem, rf, num.permutations = 10L),
    "`num.permutations`")
  expect_error(fs_select(sim$problem, rf, num.trees = 10.5), "`num.trees`")
  bo <- .fs_method_boruta()
  expect_error(fs_select(sim$problem, bo, pValue = 0), "`pValue`")
  expect_error(fs_select(sim$problem, bo, pValue = 1.5), "`pValue`")
  expect_error(fs_select(sim$problem, bo, pValue = "a"), "`pValue`")
  expect_error(fs_select(sim$problem, bo, maxRuns = 10L), "`maxRuns`")
  expect_error(fs_select(sim$problem, bo, maxRuns = 20.5), "`maxRuns`")
  expect_error(fs_select(sim$problem, bo, num.trees = 0L), "`num.trees`")
})

test_that("a problem with groups declines with the route reason", {
  sim <- fs_design(n = 150L, p = 10L, n_true = 3L, r2 = 0.5, n_groups = 8L,
    r2_group = 0.2, seed = 3L)
  for (m in list(.fs_method_rf_importance(), .fs_method_boruta())) {
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", label = m$id)
    expect_identical(res$reason_code, "selection_method_route_unavailable",
      label = m$id)
  }
})
