# MCP and SCAD (ncvreg), checked against direct calls to cv.ncvreg().

direct_ncvreg <- function(problem, penalty, gamma, rule = "min", seed = 7L,
                          nfolds = 10L) {
  set.seed(seed)
  n <- length(problem$y)
  fold <- sample(rep_len(seq_len(nfolds), n))
  cv <- ncvreg::cv.ncvreg(problem$x, problem$y, family = problem$family,
    penalty = penalty, gamma = gamma, nfolds = nfolds, fold = fold)
  i <- cv$min
  if (rule == "1se") {
    i <- min(which(cv$cve <= cv$cve[cv$min] + cv$cvse[cv$min]))
  }
  b <- as.vector(cv$fit$beta[-1L, i])
  list(selected = which(b != 0), beta = b)
}

test_that("ncvreg defaults match the declared gamma", {
  skip_if_not_installed("ncvreg")
  expect_equal(.fs_method_mcp()$tuning$gamma,
    eval(formals(ncvreg::ncvreg)$gamma, list(penalty = "MCP")))
  expect_equal(.fs_method_scad()$tuning$gamma,
    eval(formals(ncvreg::ncvreg)$gamma, list(penalty = "SCAD")))
})

test_that("MCP and SCAD match a direct cv.ncvreg() call under one seed", {
  skip_if_not_installed("ncvreg")
  sim <- fs_design(n = 200L, p = 15L, n_true = 3L, r2 = 0.6, seed = 3L)
  cases <- list(
    list(.fs_method_mcp(), "MCP", 3, "min"),
    list(.fs_method_mcp(), "MCP", 3, "1se"),
    list(.fs_method_scad(), "SCAD", 3.7, "min"),
    list(.fs_method_scad(), "SCAD", 3.7, "1se")
  )
  for (case in cases) {
    lab <- paste(case[[2]], case[[4]])
    res <- fs_select(sim$problem, case[[1]], rule = case[[4]], seed = 7L)
    ref <- direct_ncvreg(sim$problem, case[[2]], case[[3]], case[[4]])
    expect_identical(res$status, "selected", label = lab)
    expect_identical(res$selected, ref$selected, label = lab)
    expect_equal(res$estimates, ref$beta, label = lab)
    expect_equal(res$scores, abs(ref$beta), label = lab)
  }
})

test_that("estimates are on the original scale of x", {
  skip_if_not_installed("ncvreg")
  sim <- fs_design(n = 300L, p = 10L, n_true = 3L, r2 = 0.9, seed = 5L)
  x <- sim$problem$x
  x[, 1L] <- x[, 1L] * 100
  prob <- fs_problem(y = sim$problem$y, x = x, family = "gaussian")
  # Rule "min": the least shrinkage, so the gap to OLS measures the scale
  # and not the extra shrinkage of the 1se point.
  res <- fs_select(prob, .fs_method_mcp(), rule = "min", seed = 1L)
  ols <- unname(stats::coef(stats::lm(prob$y ~ prob$x))[-1L])
  keep <- res$selected
  expect_lt(max(abs(res$estimates[keep] - ols[keep])), 0.1)
})

test_that("each family runs and returns a selection", {
  skip_if_not_installed("ncvreg")
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.5, family = fam,
      seed = 2L)
    for (m in list(.fs_method_mcp(), .fs_method_scad())) {
      res <- fs_select(sim$problem, m, seed = 4L)
      lab <- paste(m$id, fam)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$score_type, "ranking", label = lab)
      expect_length(res$scores, 10L)
    }
  }
})

test_that("the methods declare their families and backend", {
  for (m in list(.fs_method_mcp(), .fs_method_scad())) {
    expect_identical(m$families, c("gaussian", "binomial", "poisson"))
    expect_identical(m$backend, "ncvreg")
    expect_identical(m$route, "whitened")
  }
})

test_that("bad tuning values stop with a message naming the argument", {
  skip_if_not_installed("ncvreg")
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  for (m in list(.fs_method_mcp(), .fs_method_scad())) {
    expect_error(fs_select(sim$problem, m, nfolds = 1L), "`nfolds`")
    expect_error(fs_select(sim$problem, m, nfolds = 2.5), "`nfolds`")
    expect_error(fs_select(sim$problem, m, nfolds = 101L), "`nfolds`")
    expect_error(fs_select(sim$problem, m, rule = "max"), "`rule`")
    expect_error(fs_select(sim$problem, m, gamma = "a"), "`gamma`")
    expect_error(fs_select(sim$problem, m, gamma = c(3, 4)), "`gamma`")
  }
  expect_error(fs_select(sim$problem, .fs_method_mcp(), gamma = 1), "`gamma`")
  expect_error(fs_select(sim$problem, .fs_method_scad(), gamma = 2), "`gamma`")
})
