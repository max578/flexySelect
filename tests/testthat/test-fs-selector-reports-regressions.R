# What a selector reports beside its set: the type of its scores, whether its
# fit converged, and estimates that are effects or are absent.

reports_data <- function(seed, n = 150L, p = 6L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  list(x = x, y = 0.8 * x[, 1L] - 0.7 * x[, 2L] + stats::rnorm(n))
}

reports_torch <- function() {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  if (torch::torch_get_num_threads() != 1L) {
    torch::torch_set_num_threads(1L)
  }
}

test_that("a method that scores by probability declares it", {
  tab <- fs_methods("all")
  declared <- tab$output[match(c("bas_mpm", "susie", "spike_slab"), tab$id)]
  expect_identical(declared, rep("probability", 3L))
})

test_that("lassonet returns no estimates", {
  reports_torch()
  d <- reports_data(1L)
  res <- fs_select(fs_problem(d$y, d$x), "lassonet", seed = 1L,
    epochs = 10L, dense_epochs = 50L, path_step = 0.5)
  expect_identical(res$status, "selected")
  expect_null(res$estimates)
})

test_that("susie passes on the backend's convergence flag", {
  skip_if_not_installed("susieR")
  d <- reports_data(2L)
  for (it in c(1L, 100L)) {
    direct <- suppressWarnings(susieR::susie(d$x, d$y, L = 6L,
      max_iter = it))$converged
    res <- suppressWarnings(fs_select(fs_problem(d$y, d$x), "susie",
      max_iter = it))
    expect_identical(res$converged, direct, info = paste(it))
    expect_identical(direct, it == 100L)
  }
})

test_that("plmm, glmm_lasso, ss_lasso and buildmer_step report their fits", {
  skip_if_not_installed("plmmr")
  skip_if_not_installed("glmmLasso")
  skip_if_not_installed("lme4")
  skip_if_not_installed("SSLASSO")
  skip_if_not_installed("buildmer")
  d <- reports_data(3L)
  g <- factor(rep(1:15, each = 10L))
  d$y <- d$y + stats::rnorm(15L, sd = 0.7)[g]
  grouped <- fs_problem(d$y, d$x, groups = g)
  expect_true(fs_select(grouped, "plmm", seed = 1L)$converged)
  expect_true(fs_select(grouped, "glmm_lasso", n_lambda = 8L)$converged)
  expect_true(fs_select(grouped, "buildmer_step")$converged)
  expect_true(fs_select(fs_problem(d$y, d$x), "ss_lasso")$converged)
})

test_that("a gate stopped after a few steps is reported as not converged", {
  skip_on_cran()  # about 7 s: three gates trained for 1000 steps
  reports_torch()
  d <- reports_data(4L)
  pr <- fs_problem(d$y, d$x)
  for (id in c("stg", "l0_hard_concrete", "vgate")) {
    expect_false(fs_select(pr, id, seed = 1L, epochs = 5L)$converged,
      info = id)
    expect_true(fs_select(pr, id, seed = 1L, epochs = 1000L)$converged,
      info = id)
  }
})

test_that("bayes_b and bayes_c estimates are the means of the posterior draws", {
  skip_if_not_installed("BGLR")
  d <- reports_data(5L)
  n <- nrow(d$x)
  sc <- apply(d$x, 2L, stats::sd) * sqrt((n - 1) / n)
  for (model in c("BayesB", "BayesC")) {
    dir <- withr::local_tempdir()
    set.seed(9L)
    fit <- BGLR::BGLR(d$y, ETA = list(list(X = sweep(sweep(d$x, 2L,
      colMeans(d$x)), 2L, sc, "/"), model = model, saveEffects = TRUE)),
      nIter = 800L, burnIn = 300L, thin = 1L, verbose = FALSE,
      saveAt = file.path(dir, "b_"))
    draws <- BGLR::readBinMat(file.path(dir, "b_ETA_1_b.bin"))
    # excluded columns are zero in a draw
    expect_true(any(draws == 0))
    id <- if (model == "BayesB") "bayes_b" else "bayes_c"
    res <- fs_select(fs_problem(d$y, d$x), id, seed = 9L, n_iter = 800L,
      burn_in = 300L)
    expect_equal(res$estimates, colMeans(draws) / sc, info = model)
  }
})
