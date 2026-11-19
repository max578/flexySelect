# The wave D, E and G methods against checks their authors did not write:
# whitened-route declarations, the true support on a strong signal, a
# near-empty set on a null design, and a typed decline when the backend is
# absent.

wave2_ids <- c("horseshoe", "horseshoe_plus", "bayes_lasso", "bayes_b",
  "bayes_c", "bas_mpm", "ss_lasso", "susie", "spike_slab", "varbvs",
  "sparse_vb", "stability_stabs", "stability_sharp", "knockoff",
  "rf_importance", "boruta")

wave2_method <- function(id) {
  m <- .fs_registry()[[id]]
  for (pkg in m$backend) {
    skip_if_not_installed(pkg)
  }
  m
}

# bayesreg and knockoff ask parallel::detectCores(), which some sandboxes
# answer with NA; report two cores there so the fits can run.
wave2_cores <- function(env = parent.frame()) {
  if (is.na(parallel::detectCores())) {
    local_mocked_bindings(detectCores = function(...) 2L,
      .package = "parallel", .env = env)
  }
}

test_that("the registry holds the 16 methods on the whitened route", {
  reg <- .fs_registry()
  expect_length(reg, 40L)
  expect_true(all(wave2_ids %in% names(reg)))
  for (id in wave2_ids) {
    expect_identical(reg[[id]]$route, "whitened", info = id)
    expect_identical(reg[[id]]$carries, character(0L), info = id)
    expect_true("gaussian" %in% reg[[id]]$families, info = id)
  }
  expect_identical(reg$knockoff$controls, "FDR")
  expect_identical(reg$stability_stabs$controls, "PFER")
})

test_that("a strong signal on independent predictors returns the true support", {
  skip_on_cran()
  wave2_cores()
  for (id in wave2_ids) {
    m <- wave2_method(id)
    # knockoff+ (offset 1) cannot select fewer than about 1 / fdr columns,
    # so it is given a support of 12; every other method gets 3.
    sim <- if (id == "knockoff") {
      fs_design(n = 300L, p = 30L, n_true = 12L, r2 = 0.8, seed = 101L)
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
  wave2_cores()
  for (id in wave2_ids) {
    m <- wave2_method(id)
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
  for (id in wave2_ids) {
    m <- .fs_registry()[[id]]
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", info = id)
    expect_identical(res$reason_code, "selection_method_backend_absent",
      info = id)
    expect_match(res$message, m$backend[[1L]], fixed = TRUE, info = id)
  }
})
