# Wave-B grouped penalties: group MCP and group SCAD ('grpreg'), and the
# sparse group lasso ('sparsegl'). Each run through fs_select() must equal the
# backend called directly under the same seed.

grouped_sim <- function(family = "gaussian", seed = 3L) {
  fs_design(n = 150L, p = 12L, n_true = 3L, block_size = 4L, r2 = 0.6,
    family = family, seed = seed)
}

# Direct call of cv.grpreg() as the runner should make it
direct_grpreg <- function(problem, penalty, rule, seed) {
  set.seed(seed)
  group <- as.integer(factor(problem$meta$block))
  folds <- sample(rep_len(1:10, nrow(problem$x)))
  cv <- grpreg::cv.grpreg(problem$x, problem$y, group = group,
    penalty = penalty, family = problem$family, nfolds = 10L, fold = folds)
  at <- cv$min
  if (rule == "1se") {
    at <- min(which(cv$cve <= cv$cve[cv$min] + cv$cvse[cv$min]))
  }
  beta <- cv$fit$beta[-1L, at]
  list(selected = unname(which(beta != 0)), estimates = unname(beta))
}

direct_sparsegl <- function(problem, rule, seed) {
  set.seed(seed)
  group <- as.integer(factor(problem$meta$block))
  folds <- sample(rep_len(1:10, nrow(problem$x)))
  cv <- sparsegl::cv.sparsegl(problem$x, problem$y, group = group,
    family = problem$family, nfolds = 10L, foldid = folds, asparse = 0.05)
  s <- if (rule == "min") cv$lambda.min else cv$lambda.1se
  beta <- as.numeric(coef(cv, s = s))[-1L]
  list(selected = which(beta != 0), estimates = beta)
}

test_that("group MCP and group SCAD match a direct cv.grpreg() call", {
  skip_if_not_installed("grpreg")
  sim <- grouped_sim()
  for (rule in c("min", "1se")) {
    pens <- c(group_mcp = "grMCP", group_scad = "grSCAD")
    for (id in names(pens)) {
      pen <- pens[[id]]
      method <- if (id == "group_mcp") .fs_method_group_mcp() else
        .fs_method_group_scad()
      method$tuning$rule <- rule
      res <- fs_select(sim, method, seed = 7L)
      host <- direct_grpreg(sim$problem, pen, rule, 7L)
      expect_identical(res$status, "selected")
      expect_identical(res$selected, host$selected)
      expect_equal(res$estimates, host$estimates)
      expect_equal(res$scores, abs(host$estimates))
    }
  }
})

test_that("the 1se rule chooses a point at least as sparse as the minimum", {
  skip_if_not_installed("grpreg")
  sim <- grouped_sim()
  m <- .fs_method_group_mcp()
  a <- fs_select(sim, m, seed = 7L)
  m$tuning$rule <- "1se"
  b <- fs_select(sim, m, seed = 7L)
  expect_lte(length(b$selected), length(a$selected))
})

test_that("sparse group lasso matches a direct cv.sparsegl() call", {
  skip_if_not_installed("sparsegl")
  sim <- grouped_sim()
  for (rule in c("min", "1se")) {
    method <- .fs_method_sparsegl()
    method$tuning$rule <- rule
    res <- fs_select(sim, method, seed = 7L)
    host <- direct_sparsegl(sim$problem, rule, 7L)
    expect_identical(res$status, "selected")
    expect_identical(res$selected, host$selected)
    expect_equal(res$estimates, host$estimates)
  }
})

test_that("asparse reaches the backend", {
  skip_if_not_installed("sparsegl")
  sim <- grouped_sim()
  m <- .fs_method_sparsegl()
  a <- fs_select(sim, m, seed = 7L)
  m$tuning$asparse <- 0.9
  b <- fs_select(sim, m, seed = 7L)
  expect_false(isTRUE(all.equal(a$estimates, b$estimates)))
})

test_that("bad tuning values stop with a message naming the argument", {
  skip_if_not_installed("grpreg")
  skip_if_not_installed("sparsegl")
  sim <- grouped_sim()
  for (m in list(.fs_method_group_mcp(), .fs_method_group_scad(),
    .fs_method_sparsegl())) {
    bad <- m$tuning
    bad$nfolds <- 2L
    expect_error(m$run(sim$problem, bad), "`nfolds`")
    bad <- m$tuning
    bad$rule <- "max"
    expect_error(m$run(sim$problem, bad), "`rule`")
  }
  m <- .fs_method_sparsegl()
  bad <- m$tuning
  bad$asparse <- 1.5
  expect_error(m$run(sim$problem, bad), "`asparse`")
})

test_that("each declared family runs", {
  skip_if_not_installed("grpreg")
  skip_if_not_installed("sparsegl")
  for (family in c("gaussian", "binomial", "poisson")) {
    sim <- grouped_sim(family)
    for (m in list(.fs_method_group_mcp(), .fs_method_group_scad(),
      .fs_method_sparsegl())) {
      res <- fs_select(sim, m, seed = 7L)
      expect_identical(res$status, "selected", info = paste(m$id, family))
      expect_length(res$estimates, ncol(sim$problem$x))
    }
  }
})

test_that("single-column blocks are declined with the grouping refusal", {
  skip_if_not_installed("grpreg")
  skip_if_not_installed("sparsegl")
  sim <- fs_design(n = 100L, p = 8L, n_true = 2L, block_size = 1L, seed = 1L)
  for (m in list(.fs_method_group_mcp(), .fs_method_group_scad(),
    .fs_method_sparsegl())) {
    res <- fs_select(sim, m, seed = 7L)
    expect_identical(res$status, "declined")
    expect_identical(res$reason_code, "selection_method_grouping_absent")
  }
})
