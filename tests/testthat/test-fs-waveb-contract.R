# The wave-B methods against checks their authors did not write: the
# declarations a whitened-route wrapper must carry, the true support on a
# strong signal, a near-empty set on a null design, and a typed decline when
# the backend is absent or the problem has groups.

waveb_ids <- c("adaptive_lasso", "relaxed_lasso", "mcp", "scad", "group_mcp",
  "group_scad", "sparsegl", "slope", "l0_learn", "best_subset", "glinternet",
  "hiernet", "sis")

waveb_grouped <- c("group_mcp", "group_scad", "sparsegl")

waveb_method <- function(id) {
  m <- .fs_registry()[[id]]
  for (pkg in m$backend) {
    skip_if_not_installed(pkg)
  }
  m
}

# Blocks of two columns, so the grouped methods have groups to choose; the
# truth is one column in each of three blocks.
waveb_sim <- function(id, seed, n_true = 3L, r2 = 0.8) {
  if (id %in% waveb_grouped) {
    fs_design(n = 300L, p = 20L, n_true = n_true, r2 = r2,
      predictors = "block", block_size = 2L, rho = 0,
      support = "one_per_block", seed = seed)
  } else {
    fs_design(n = 300L, p = 20L, n_true = n_true, r2 = r2, seed = seed)
  }
}

test_that("every wave-B method is registered with whitened-route declarations", {
  reg <- .fs_registry()
  expect_true(all(waveb_ids %in% names(reg)))
  for (id in waveb_ids) {
    m <- reg[[id]]
    expect_identical(m$route, "whitened", info = id)
    expect_identical(m$carries, character(0L), info = id)
    expect_gt(length(m$backend), 0L)
    expect_true(all(m$families %in% c("gaussian", "binomial", "poisson")),
      info = id)
    expect_true("gaussian" %in% m$families, info = id)
  }
})

test_that("a strong signal on independent predictors returns the true support", {
  for (id in waveb_ids) {
    m <- waveb_method(id)
    sim <- waveb_sim(id, seed = 101L)
    res <- fs_select(sim, m, seed = 5L)
    expect_identical(res$status, "selected", info = id)
    truth <- sim$truth$support
    expect_true(all(truth %in% res$selected), info = id)
  }
})

test_that("every method tuned by cross-validation defaults to the 1se rule", {
  # One rule across the registry (Max, 2026-11-19): where the backend gives
  # a cross-validation error curve, the one-standard-error point. Methods
  # tuned by an information criterion (best_subset, sis) carry no rule.
  cv_tuned <- c("adaptive_lasso", "relaxed_lasso", "mcp", "scad", "group_mcp",
    "group_scad", "sparsegl", "slope", "l0_learn", "glinternet", "hiernet")
  reg <- .fs_registry()
  for (id in cv_tuned) {
    expect_identical(reg[[id]]$tuning$rule, "1se", info = id)
  }
  for (id in c("lasso", "elastic_net", "group_lasso", "sparse_group_lasso")) {
    expect_identical(reg[[id]]$tuning$rule, "one_se", info = id)
  }
  for (id in c("best_subset", "sis")) {
    expect_null(reg[[id]]$tuning$rule, info = id)
  }
})

test_that("a null design returns an empty or near-empty set", {
  for (id in waveb_ids) {
    m <- waveb_method(id)
    sizes <- vapply(1:3, function(r) {
      sim <- waveb_sim(id, seed = 200L + r, n_true = 0L, r2 = 0)
      length(fs_select(sim, m, seed = r)$selected)
    }, integer(1L))
    expect_lte(stats::median(sizes), 2, label = paste(id, "median size"))
  }
})

test_that("an absent backend is a typed decline naming it", {
  local_mocked_bindings(.fs_missing_backend = function(method) method$backend)
  sim <- fs_design(n = 60L, p = 6L, n_true = 2L, seed = 1L)
  for (id in waveb_ids) {
    m <- .fs_registry()[[id]]
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", info = id)
    expect_identical(res$reason_code, "selection_method_backend_absent",
      info = id)
    expect_match(res$message, m$backend[[1L]], fixed = TRUE, info = id)
  }
})

test_that("a problem with grouped random intercepts is declined", {
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  for (id in waveb_ids) {
    m <- waveb_method(id)
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", info = id)
    expect_identical(res$reason_code, "selection_method_route_unavailable",
      info = id)
  }
})
