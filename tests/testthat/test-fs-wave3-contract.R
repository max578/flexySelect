# The wave 3 methods against checks their authors did not write: the true
# support on a strong signal, an empty or near-empty set on a null design,
# and a typed decline when the backend is absent. The wrappers fs_nested()
# and fs_lift() are checked the same way round a registry base.

wave3_ids <- c("mirror_ds", "mirror_mds", "stg", "l0_hard_concrete",
  "lassonet", "vgate")

wave3_method <- function(id) {
  m <- .fs_registry()[[id]]
  for (pkg in m$backend) {
    skip_if_not_installed(pkg)
  }
  m
}

test_that("the registry holds the six wave 3 methods, vgate experimental", {
  reg <- .fs_registry()
  expect_true(all(wave3_ids %in% names(reg)))
  expect_identical(reg$vgate$maturity, "experimental")
  expect_false("vgate" %in% fs_methods()$id)
  expect_true("vgate" %in% fs_methods(maturity = "all")$id)
  expect_identical(reg$mirror_ds$controls, NA_character_)
  expect_identical(reg$mirror_mds$controls, NA_character_)
})

test_that("a strong signal on independent predictors returns the true support", {
  skip_on_cran()
  # mirror statistics need enough true columns for the cutoff at fdr 0.1 to
  # be reachable, so they get a support of 10; every other method gets 3.
  for (id in wave3_ids) {
    m <- wave3_method(id)
    sim <- if (startsWith(id, "mirror")) {
      fs_design(n = 300L, p = 30L, n_true = 10L, r2 = 0.8, seed = 101L)
    } else {
      fs_design(n = 300L, p = 20L, n_true = 3L, r2 = 0.8, seed = 101L)
    }
    res <- fs_select(sim, m, seed = 5L)
    expect_identical(res$status, "selected", info = id)
    expect_true(all(sim$truth$support %in% res$selected), info = id)
  }
})

test_that("a null design returns an empty or near-empty set", {
  skip_on_cran()
  for (id in wave3_ids) {
    m <- wave3_method(id)
    sizes <- vapply(1:3, function(r) {
      sim <- fs_design(n = 300L, p = 20L, n_true = 0L, r2 = 0,
        seed = 200L + r)
      length(fs_select(sim, m, seed = r)$selected)
    }, integer(1L))
    expect_lte(stats::median(sizes), 2, label = paste(id, "median size"))
  }
})

test_that("an absent backend is a typed decline naming it", {
  local_mocked_bindings(.fs_missing_backend = function(method) method$backend)
  sim <- fs_design(n = 60L, p = 6L, n_true = 2L, seed = 1L)
  for (id in wave3_ids) {
    m <- .fs_registry()[[id]]
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", info = id)
    expect_identical(res$reason_code, "selection_method_backend_absent",
      info = id)
    expect_match(res$message, m$backend[[1L]], fixed = TRUE, info = id)
  }
})

test_that("fs_nested() and fs_lift() recover a strong signal", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 300L, p = 20L, n_true = 3L, r2 = 0.8, seed = 101L)
  res <- fs_select(sim, fs_nested("lasso", "bic"), seed = 5L)
  expect_identical(res$status, "selected")
  expect_true(all(sim$truth$support %in% res$selected))
  expect_false(is.null(res$nested))

  skip_if_not_installed("lme4")
  bin <- fs_design(n = 400L, p = 15L, n_true = 3L, r2 = 0.8,
    family = "binomial", n_groups = 20L, seed = 102L)
  res <- fs_select(bin, fs_lift("forward_stepwise"), seed = 5L)
  expect_identical(res$status, "selected")
  expect_true(all(bin$truth$support %in% res$selected))
})
