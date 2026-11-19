# The wave-C methods against checks their authors did not write: the true
# support on a strong grouped signal, a near-empty set on a null grouped
# design, a typed decline when the backend is absent, and a status row for
# every cell when the benchmark runs them all.

wavec_ids <- c("glmm_lasso", "glmm_pen", "rpql", "plmm", "buildmer_step")

wavec_method <- function(id) {
  m <- .fs_registry()[[id]]
  for (pkg in m$backend) {
    skip_if_not_installed(pkg)
  }
  m
}

# glmm_pen fits only where shared memory works; every other method runs.
wavec_fitting <- function() {
  ok <- tryCatch({
    skip_if_no_shared_memory()
    TRUE
  }, skip = function(e) FALSE)
  if (ok) wavec_ids else setdiff(wavec_ids, "glmm_pen")
}

wavec_sim <- function(seed, n_true = 3L, r2 = 0.6) {
  fs_design(n = 200L, p = 10L, n_true = n_true, r2 = r2, n_groups = 10L,
    r2_group = 0.3, seed = seed)
}

test_that("the registry holds the five wave-C methods on the native route", {
  reg <- .fs_registry()
  expect_true(all(wavec_ids %in% names(reg)))
  for (id in wavec_ids) {
    expect_identical(reg[[id]]$route, "native", info = id)
    expect_true("groups" %in% reg[[id]]$carries, info = id)
  }
})

test_that("a strong grouped signal returns the true support", {
  skip_on_cran()
  for (id in wavec_fitting()) {
    m <- wavec_method(id)
    sim <- wavec_sim(seed = 11L)
    res <- fs_select(sim, m, seed = 5L)
    expect_identical(res$status, "selected", info = id)
    expect_true(all(sim$truth$support %in% res$selected), info = id)
  }
})

test_that("a null grouped design returns an empty or near-empty set", {
  skip_on_cran()
  for (id in wavec_fitting()) {
    m <- wavec_method(id)
    sizes <- vapply(1:3, function(r) {
      sim <- wavec_sim(seed = 300L + r, n_true = 0L, r2 = 0)
      length(fs_select(sim, m, seed = r)$selected)
    }, integer(1L))
    expect_lte(stats::median(sizes), 2, label = paste(id, "median size"))
  }
})

test_that("an absent backend is a typed decline naming it", {
  local_mocked_bindings(.fs_missing_backend = function(method) method$backend)
  sim <- wavec_sim(seed = 1L)
  for (id in wavec_ids) {
    m <- .fs_registry()[[id]]
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", info = id)
    expect_identical(res$reason_code, "selection_method_backend_absent",
      info = id)
    expect_match(res$message, m$backend[[1L]], fixed = TRUE, info = id)
  }
})

test_that("the benchmark returns a status row for every native cell", {
  skip_on_cran()
  ids <- wavec_fitting()
  for (id in ids) wavec_method(id)
  sims <- list(wavec_sim(seed = 21L),
    fs_design(n = 120L, p = 8L, n_true = 2L, seed = 22L))
  bench <- fs_benchmark(sims, ids, seed = 3L)$status
  expect_identical(nrow(bench), length(ids) * 2L)
  expect_true(all(bench$status %in% c("selected", "declined", "failed")))
  flat <- bench[bench$replicate == 2L, ]
  needs_groups <- flat$method %in% c("rpql", "glmm_pen")
  expect_true(all(flat$status[needs_groups] == "declined"))
})
