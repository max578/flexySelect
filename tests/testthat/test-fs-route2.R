# The whitened route as registry methods: the host's penalised path, run
# through fs_select(), must return what the host returns when called
# directly on the same folds, and must carry grouped random intercepts.

route2_host <- function(problem, family, hyper, seed, v = 5L, n_lambda = 20L,
                        columns = NULL) {
  d <- data.frame(y = problem$y, problem$x)
  random <- character(0)
  resamples <- fb_resamples(v = v)
  if (!is.null(problem$groups)) {
    d$.group <- problem$groups
    random <- ".group"
    resamples <- fb_resamples(unit = ~.group, v = v)
  }
  cv_seed <- .fb_sel_with_seed(seed, sample.int(.Machine$integer.max, 1L))
  cv <- .fb_sel_cv(d, "y", ~1, stats::reformulate(colnames(problem$x)),
    random = random, resamples = resamples, seed = cv_seed)
  blocks <- if (is.null(columns)) {
    list(list(family = family, columns = seq_len(ncol(problem$x)),
      hyperparameters = hyper))
  } else {
    lapply(columns, function(cols) {
      list(family = family, columns = cols, hyperparameters = hyper)
    })
  }
  .fb_sel_glmnet_path(cv$substrates, blocks, folds = cv$folds,
    decision = list(n_lambda = n_lambda), seed = cv_seed)
}

route2_sim <- function(seed = 1L, ...) {
  fs_design(n = 120L, p = 10L, n_true = 3L, r2 = 0.6, n_groups = 12L,
    r2_group = 0.2, seed = seed, ...)
}

test_that("the registry lists the whitened-route methods", {
  m <- fs_methods()
  ids <- c("lasso", "elastic_net", "group_lasso", "sparse_group_lasso")
  expect_true(all(ids %in% m$id))
  rows <- m[match(ids, m$id), ]
  expect_true(all(rows$route == "whitened"))
  expect_true(all(rows$families == "gaussian"))
  expect_identical(rows$backend, c("glmnet", "glmnet", "", ""))
})

test_that("the lasso matches the host path called directly", {
  skip_if_not_installed("glmnet")
  sim <- route2_sim()
  res <- fs_select(sim, "lasso", seed = 11L)
  host <- route2_host(sim$problem, "laplace", list(scale = 1), seed = 11L)
  expect_identical(res$status, "selected")
  expect_identical(res$selected,
    sort(match(host$selection$selected_terms, colnames(sim$problem$x))))
  expect_gt(length(res$selected), 0L)
})

test_that("scores are fold shares, and the selected set is where they exceed zero", {
  skip_if_not_installed("glmnet")
  sim <- route2_sim(seed = 3L)
  res <- fs_select(sim, "lasso", seed = 2L)
  host <- route2_host(sim$problem, "laplace", list(scale = 1), seed = 2L)
  h <- host$support_by_resolution$history
  h <- h[h$lambda_index == host$selection$selected_lambda_index, ]
  share <- tapply(h$in_support, h$column, mean)[colnames(sim$problem$x)]
  expect_equal(unname(res$scores), unname(as.numeric(share)))
  expect_identical(res$selected, which(res$scores > 0))
  expect_true(all(res$scores >= 0 & res$scores <= 1))
  expect_identical(res$score_type, "ranking")
  # Estimates are the mean over folds at the chosen point, zero off support.
  expect_length(res$estimates, ncol(sim$problem$x))
  expect_true(all(res$estimates[res$scores == 0] == 0))
  co <- host$coefficients_original_scale
  co <- co[co$arm == "benchmark" & co$role == "candidate" &
    co$lambda_index == host$selection$selected_lambda_index, ]
  folds <- split(co$estimate, co$fold)
  by_fold <- vapply(folds, function(e) e, numeric(ncol(sim$problem$x)))
  expect_identical(unique(co$term), colnames(sim$problem$x))
  expect_equal(res$estimates, unname(rowSums(by_fold) / ncol(by_fold)))
  expect_true(any(res$estimates != 0))
})

test_that("strong signal is found with and without groups", {
  skip_if_not_installed("glmnet")
  for (g in c(0L, 12L)) {
    sim <- fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.8,
      n_groups = g, r2_group = if (g) 0.1 else 0, seed = 5L)
    res <- fs_select(sim, "lasso", seed = 1L)
    expect_true(all(sim$truth$support %in% res$selected), label = paste(g))
  }
})

test_that("the elastic net passes alpha to the host", {
  skip_if_not_installed("glmnet")
  sim <- route2_sim(seed = 4L)
  res <- fs_select(sim, "elastic_net", alpha = 0.3, seed = 9L)
  # The method hands the host a response of standard deviation 1.
  unit <- sim$problem
  unit$y <- unit$y / stats::sd(unit$y)
  host <- route2_host(unit, "elastic_net",
    list(lambda = 1, alpha = 0.3), seed = 9L)
  expect_identical(host$support_by_resolution$alpha, 0.3)
  expect_identical(res$selected,
    sort(match(host$selection$selected_terms, colnames(sim$problem$x))))
  expect_error(fs_select(sim, "elastic_net", alpha = 1.5, seed = 1L),
    "alpha")
})

test_that("the group lasso selects whole blocks and matches the host", {
  sim <- fs_design(n = 150L, p = 12L, n_true = 2L, r2 = 0.7,
    predictors = "block", rho = 0.3, block_size = 4L,
    support = "within_block", n_groups = 10L, r2_group = 0.1, seed = 6L)
  block <- sim$problem$meta$block
  res <- fs_select(sim, "group_lasso", seed = 3L)
  host <- route2_host(sim$problem, "group_lasso",
    list(scale = 1, group = "block"), seed = 3L,
    columns = split(seq_along(block), block))
  expect_identical(res$selected,
    sort(match(host$selection$selected_terms, colnames(sim$problem$x))))
  for (b in unique(block[res$selected])) {
    expect_true(all(which(block == b) %in% res$selected))
  }
  expect_true(all(sim$truth$support %in% res$selected))
})

test_that("the sparse group lasso runs on blocks", {
  sim <- fs_design(n = 150L, p = 12L, n_true = 2L, r2 = 0.7,
    predictors = "block", rho = 0.3, block_size = 4L,
    support = "within_block", seed = 6L)
  res <- fs_select(sim, "sparse_group_lasso", seed = 3L)
  expect_identical(res$status, "selected")
  expect_true(all(sim$truth$support %in% res$selected))
})

test_that("a grouping that groups nothing is declined, not fitted as a lasso", {
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, block_size = 1L, seed = 1L)
  res <- fs_select(sim, "group_lasso", seed = 1L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_grouping_absent")
})

test_that("the route declines what it does not carry", {
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, relmat = "linear",
    r2_relmat = 0.2, seed = 1L)
  res <- fs_select(sim, "lasso", seed = 1L)
  expect_identical(res$reason_code, "selection_method_route_unavailable")
  sim <- fs_design(n = 120L, p = 6L, n_true = 2L, n_groups = 10L,
    r2_group = 0.1, slope = 1L, r2_slope = 0.1, seed = 1L)
  res <- fs_select(sim, "lasso", seed = 1L)
  expect_identical(res$reason_code, "selection_method_route_unavailable")
  # Methods that do not fit the groups still decline a grouped problem.
  res <- fs_select(route2_sim(), "forward_stepwise")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, family = "binomial",
    seed = 1L)
  res <- fs_select(sim, "lasso", seed = 1L)
  expect_identical(res$reason_code, "selection_method_family_unsupported")
})

test_that("fs_method() checks what a method carries", {
  run <- function(problem, tuning) list(selected = 1L)
  expect_error(fs_method("a", "x", run = run, carries = "kinship"),
    "carries")
  m <- fs_method("a", "x", run = run, carries = "groups")
  expect_identical(m$carries, "groups")
})

test_that("the whitened methods run in a benchmark", {
  skip_if_not_installed("glmnet")
  sims <- lapply(1:2, route2_sim)
  bm <- fs_benchmark(sims, c("lasso", "group_lasso", "forward_stepwise"),
    seed = 1L)
  st <- bm$status
  expect_identical(st$status[st$method == "lasso"], rep("selected", 2L))
  expect_identical(st$status[st$method == "forward_stepwise"],
    rep("declined", 2L))
  expect_true("lasso" %in% bm$score$method)
})
