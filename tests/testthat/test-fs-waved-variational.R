# varbvs and sparsevb, checked against direct calls to the backends on
# standardised data, the estimates mapped back.

# Columns centred and scaled to unit variance (divisor n); a Gaussian
# response centred and scaled to unit standard deviation. `back` maps a
# coefficient to the original scale.
std_data <- function(problem) {
  xc <- sweep(problem$x, 2L, colMeans(problem$x))
  sc <- sqrt(colMeans(xc^2))
  y <- problem$y
  sy <- 1
  if (problem$family == "gaussian") {
    sy <- sd(y)
    y <- (y - mean(y)) / sy
  }
  list(x = sweep(xc, 2L, sc, "/"), y = y, back = unname(sy / sc), sy = sy)
}

direct_varbvs <- function(problem, seed = 7L) {
  s <- std_data(problem)
  set.seed(seed)
  fit <- varbvs::varbvs(s$x, NULL, s$y, family = problem$family,
    verbose = FALSE)
  list(pip = pmin(pmax(unname(fit$pip), 0), 1),
    beta = unname(fit$beta) * s$back)
}

direct_sparsevb <- function(problem, seed = 7L, slab = "laplace",
                            prior_scale = 1) {
  s <- std_data(problem)
  set.seed(seed)
  fam <- if (problem$family == "binomial") "logistic" else "linear"
  fit <- sparsevb::svb.fit(s$x, s$y, family = fam, slab = slab,
    prior_scale = prior_scale, intercept = TRUE, max_iter = 1000L,
    tol = 1e-05)
  list(pip = fit$gamma, beta = fit$mu * fit$gamma * s$back)
}

strong <- function(family = "gaussian", seed = 3L) {
  fs_design(n = 200L, p = 15L, n_true = 3L, r2 = 0.6, family = family,
    seed = seed)
}

test_that("varbvs matches a direct varbvs() call", {
  skip_if_not_installed("varbvs")
  sim <- strong()
  ref <- direct_varbvs(sim$problem)
  res <- fs_select(sim$problem, .fs_method_varbvs(), seed = 7L)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, which(ref$pip >= 0.5))
  expect_equal(res$scores, ref$pip)
  expect_equal(res$estimates, ref$beta)
  expect_identical(res$score_type, "probability")
})

test_that("sparse_vb matches a direct svb.fit() call under one seed", {
  skip_if_not_installed("sparsevb")
  sim <- strong()
  for (slab in c("laplace", "gaussian")) {
    ref <- direct_sparsevb(sim$problem, 7L, slab, 2)
    res <- fs_select(sim$problem, .fs_method_sparse_vb(), seed = 7L,
      slab = slab, prior_scale = 2)
    expect_identical(res$selected, which(ref$pip >= 0.5), label = slab)
    expect_equal(res$scores, ref$pip, label = slab)
    expect_equal(res$estimates, ref$beta, label = slab)
  }
})

test_that("each accepted rule returns the set .fs_posterior_set() gives", {
  skip_if_not_installed("varbvs")
  skip_if_not_installed("sparsevb")
  sim <- strong()
  prob <- sim$problem
  post <- list(varbvs = direct_varbvs(prob), sparse_vb = NULL)
  methods <- list(varbvs = .fs_method_varbvs(),
    sparse_vb = .fs_method_sparse_vb())
  for (id in names(methods)) {
    ref <- if (id == "varbvs") post$varbvs else direct_sparsevb(prob, 7L)
    for (rule in c("median", "bfdr", "savs")) {
      lab <- paste(id, rule)
      res <- fs_select(prob, methods[[id]], rule = rule, q = 0.2, seed = 7L)
      want <- .fs_posterior_set(rule, pip = ref$pip, beta = ref$beta,
        x = prob$x, q = 0.2, y_scale = sd(prob$y))
      expect_identical(res$selected, want, label = lab)
    }
  }
})

test_that("the median rule and the bfdr rule can differ", {
  # a fixed posterior through the helper: bfdr at q = 0.01 is stricter
  expect_false(identical(
    .fs_posterior_set("median", pip = c(0.6, 0.9, 0.99)),
    .fs_posterior_set("bfdr", pip = c(0.6, 0.9, 0.99), q = 0.01)))
})

test_that("a strong-signal design selects the true columns", {
  skip_if_not_installed("varbvs")
  skip_if_not_installed("sparsevb")
  sim <- strong(seed = 11L)
  for (m in list(.fs_method_varbvs(), .fs_method_sparse_vb())) {
    res <- fs_select(sim$problem, m, seed = 1L)
    expect_true(all(sim$truth$support %in% res$selected), label = m$id)
  }
})

test_that("each declared family returns a selection", {
  skip_if_not_installed("varbvs")
  skip_if_not_installed("sparsevb")
  for (fam in c("gaussian", "binomial")) {
    sim <- fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.5, family = fam,
      seed = 2L)
    for (m in list(.fs_method_varbvs(), .fs_method_sparse_vb())) {
      res <- fs_select(sim$problem, m, seed = 4L)
      lab <- paste(m$id, fam)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$score_type, "probability", label = lab)
      expect_length(res$scores, 10L)
      expect_length(res$estimates, 10L)
    }
  }
})

test_that("the methods declare families, backend and route", {
  expect_identical(.fs_method_varbvs()$families, c("gaussian", "binomial"))
  expect_identical(.fs_method_sparse_vb()$families,
    c("gaussian", "binomial"))
  expect_identical(.fs_method_varbvs()$backend, "varbvs")
  expect_identical(.fs_method_sparse_vb()$backend, "sparsevb")
  for (m in list(.fs_method_varbvs(), .fs_method_sparse_vb())) {
    expect_identical(m$route, "whitened")
    expect_identical(m$tuning$rule, "median")
    expect_length(m$carries, 0L)
  }
})

test_that("sparse_vb defaults match the formals of svb.fit()", {
  skip_if_not_installed("sparsevb")
  f <- formals(sparsevb::svb.fit)
  tun <- .fs_method_sparse_vb()$tuning
  expect_equal(tun$prior_scale, f$prior_scale)
  expect_equal(tun$max_iter, f$max_iter)
  expect_equal(tun$tol, f$tol)
  expect_identical(tun$slab, eval(f$slab)[[1L]])
})

test_that("a rule the output cannot support, or a bad value, stops by name", {
  skip_if_not_installed("varbvs")
  skip_if_not_installed("sparsevb")
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  for (m in list(.fs_method_varbvs(), .fs_method_sparse_vb())) {
    expect_error(fs_select(sim$problem, m, rule = "credible"), "`rule`")
    expect_error(fs_select(sim$problem, m, rule = "max"), "`rule`")
    expect_error(fs_select(sim$problem, m, rule = 1), "`rule`")
    expect_error(fs_select(sim$problem, m, q = 0), "`q`")
    expect_error(fs_select(sim$problem, m, q = 1), "`q`")
    expect_error(fs_select(sim$problem, m, q = c(0.1, 0.2)), "`q`")
  }
  m <- .fs_method_sparse_vb()
  expect_error(fs_select(sim$problem, m, slab = "cauchy"), "`slab`")
  expect_error(fs_select(sim$problem, m, prior_scale = 0), "`prior_scale`")
  expect_error(fs_select(sim$problem, m, prior_scale = "a"), "`prior_scale`")
  expect_error(fs_select(sim$problem, m, max_iter = 0), "`max_iter`")
  expect_error(fs_select(sim$problem, m, max_iter = 2.5), "`max_iter`")
  expect_error(fs_select(sim$problem, m, tol = -1), "`tol`")
})

test_that("a problem with groups declines with the route code", {
  sim <- fs_design(n = 120L, p = 6L, n_true = 2L, n_groups = 4L, seed = 1L)
  for (m in list(.fs_method_varbvs(), .fs_method_sparse_vb())) {
    res <- fs_select(sim$problem, m)
    expect_identical(res$status, "declined", label = m$id)
    expect_true(grepl("selection_method_route_unavailable",
      paste(unlist(res), collapse = " ")), label = m$id)
  }
})
