# Horseshoe, horseshoe+, Bayesian lasso (bayesreg), BayesB and BayesC
# (BGLR), checked against direct backend calls under one seed.

# bayesreg 1.3 divides by parallel::detectCores() - 1 even when n.cores = 1,
# so a session where that is NA or 1 fails inside the backend. The tests
# then present two cores; the sampling itself is unchanged.
with_cores <- function(env = parent.frame()) {
  dc <- suppressWarnings(parallel::detectCores())
  if (is.na(dc) || dc < 2L) {
    testthat::local_mocked_bindings(detectCores = function(...) 2L,
      .package = "parallel", .env = env)
  }
  invisible(NULL)
}

fast_br <- list(n_samples = 200L, burnin = 200L, thin = 1L)
fast_bg <- list(n_iter = 500L, burn_in = 200L, thin = 1L)

# The direct bayesreg call, written out; returns draws and posterior mean.
direct_bayesreg <- function(problem, prior, seed, ctl = fast_br) {
  set.seed(seed)
  dat <- as.data.frame(problem$x)
  names(dat) <- paste0("x", seq_len(ncol(problem$x)))
  dat$y <- problem$y
  utils::capture.output(
    fit <- bayesreg::bayesreg(y ~ ., dat, model = "normal", prior = prior,
      n.samples = ctl$n_samples, burnin = ctl$burnin, thin = ctl$thin,
      n.cores = 1)
  )
  list(draws = t(fit$beta), mean = as.vector(fit$mu.beta))
}

# Columns centred and scaled to unit variance, divisor n
std_cols <- function(x) {
  xc <- sweep(x, 2L, colMeans(x))
  sc <- sqrt(colMeans(xc^2))
  list(x = sweep(xc, 2L, sc, "/"), scale = unname(sc))
}

# The direct BGLR call on standardised columns, written out; the estimates are
# the means of the draws, on the scale of the columns given.
direct_bglr <- function(problem, model, seed, ctl = fast_bg) {
  set.seed(seed)
  d <- tempfile("direct_bglr_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE))
  pre <- file.path(d, "b_")
  std <- std_cols(problem$x)
  fit <- BGLR::BGLR(problem$y,
    ETA = list(list(X = std$x, model = model, saveEffects = TRUE)),
    nIter = ctl$n_iter, burnIn = ctl$burn_in, thin = ctl$thin,
    saveAt = pre, verbose = FALSE)
  draws <- sweep(BGLR::readBinMat(paste0(pre, "ETA_1_b.bin")), 2L,
    std$scale, "/")
  list(draws = draws, mean = colMeans(draws),
    pip = as.vector(fit$ETA[[1L]]$d))
}

run_fs <- function(problem, method, tun, seed = 7L) {
  do.call(fs_select, c(list(problem, method, seed = seed), tun))
}

sim_g <- function(seed = 3L, n = 150L, p = 10L) {
  fs_design(n = n, p = p, n_true = 3L, r2 = 0.7, seed = seed)
}

test_that("bayesreg methods match a direct call and the credible rule", {
  skip_if_not_installed("bayesreg")
  with_cores()
  sim <- sim_g()
  cases <- list(
    list(.fs_method_horseshoe(), "horseshoe"),
    list(.fs_method_horseshoe_plus(), "horseshoe+"),
    list(.fs_method_bayes_lasso(), "lasso")
  )
  for (case in cases) {
    lab <- case[[2]]
    ref <- direct_bayesreg(sim$problem, case[[2]], 7L)
    res <- run_fs(sim$problem, case[[1]], fast_br)
    expect_identical(res$status, "selected", label = lab)
    expect_equal(res$estimates, ref$mean, label = lab)
    expect_equal(res$scores, abs(ref$mean), label = lab)
    expect_identical(res$score_type, "ranking", label = lab)
    expect_identical(res$selected,
      .fs_posterior_set("credible", draws = ref$draws, level = 0.95),
      label = lab)
    # the savs rule on the same posterior
    res_s <- run_fs(sim$problem, case[[1]], c(fast_br, list(rule = "savs")))
    expect_identical(res_s$selected,
      .fs_posterior_set("savs", beta = ref$mean, x = sim$problem$x,
        y_scale = sd(sim$problem$y)),
      label = lab)
    # a different level moves the credible set as the helper says
    res_l <- run_fs(sim$problem, case[[1]],
      c(fast_br, list(level = 0.5)))
    expect_identical(res_l$selected,
      .fs_posterior_set("credible", draws = ref$draws, level = 0.5),
      label = lab)
  }
})

test_that("bayesreg methods decline rules that need inclusion probabilities", {
  skip_if_not_installed("bayesreg")
  with_cores()
  sim <- sim_g()
  for (m in list(.fs_method_horseshoe(), .fs_method_horseshoe_plus(),
      .fs_method_bayes_lasso())) {
    expect_error(run_fs(sim$problem, m, c(fast_br, list(rule = "median"))),
      "`rule`")
    expect_error(run_fs(sim$problem, m, c(fast_br, list(rule = "bfdr"))),
      "`rule`")
  }
})

test_that("bayesreg estimates are on the original scale of x", {
  skip_if_not_installed("bayesreg")
  with_cores()
  sim <- fs_design(n = 300L, p = 6L, n_true = 2L, r2 = 0.9, seed = 5L)
  x <- sim$problem$x
  x[, 1L] <- x[, 1L] * 100
  prob <- fs_problem(y = sim$problem$y, x = x, family = "gaussian")
  res <- run_fs(prob, .fs_method_bayes_lasso(), fast_br)
  ols <- unname(stats::coef(stats::lm(prob$y ~ prob$x))[-1L])
  expect_lt(abs(res$estimates[1L] - ols[1L]) / (abs(ols[1L]) + 1e-8), 0.2)
})

test_that("BGLR methods match a direct call and every rule", {
  skip_if_not_installed("BGLR")
  sim <- sim_g()
  p <- sim$problem
  cases <- list(list(.fs_method_bayes_b(), "BayesB"),
    list(.fs_method_bayes_c(), "BayesC"))
  for (case in cases) {
    lab <- case[[2]]
    ref <- direct_bglr(p, case[[2]], 7L)
    res <- run_fs(p, case[[1]], fast_bg)
    expect_identical(res$status, "selected", label = lab)
    expect_equal(res$estimates, ref$mean, label = lab)
    expect_equal(res$scores, ref$pip, label = lab)
    expect_identical(res$score_type, "probability", label = lab)
    for (rule in c("median", "credible", "bfdr", "savs")) {
      res_r <- run_fs(p, case[[1]], c(fast_bg, list(rule = rule)))
      expect_identical(res_r$selected,
        .fs_posterior_set(rule, pip = ref$pip, draws = ref$draws,
          beta = ref$mean, x = p$x, level = 0.95, q = 0.1,
          y_scale = sd(p$y)),
        label = paste(lab, rule))
    }
    res_q <- run_fs(p, case[[1]], c(fast_bg, list(rule = "bfdr", q = 0.4)))
    expect_identical(res_q$selected,
      .fs_posterior_set("bfdr", pip = ref$pip, q = 0.4),
      label = paste(lab, "q"))
  }
})

test_that("the default rules are declared as documented", {
  expect_identical(.fs_method_horseshoe()$tuning$rule, "credible")
  expect_identical(.fs_method_horseshoe_plus()$tuning$rule, "credible")
  expect_identical(.fs_method_bayes_lasso()$tuning$rule, "credible")
  expect_identical(.fs_method_bayes_b()$tuning$rule, "credible")
  expect_identical(.fs_method_bayes_c()$tuning$rule, "median")
})

test_that("a strong-signal design is recovered by every method", {
  skip_on_cran()
  skip_if_not_installed("bayesreg")
  skip_if_not_installed("BGLR")
  with_cores()
  sim <- fs_design(n = 250L, p = 8L, n_true = 2L, r2 = 0.9, seed = 11L)
  truth <- sort(sim$truth$support)
  ms <- list(.fs_method_horseshoe(), .fs_method_horseshoe_plus(),
    .fs_method_bayes_lasso(), .fs_method_bayes_b(), .fs_method_bayes_c())
  for (m in ms) {
    tun <- if (m$backend == "bayesreg") fast_br else fast_bg
    res <- run_fs(sim$problem, m, tun)
    expect_true(all(truth %in% res$selected), info = m$id)
  }
})

test_that("each declared family runs and returns a selection", {
  skip_on_cran()
  skip_if_not_installed("bayesreg")
  skip_if_not_installed("BGLR")
  with_cores()
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- fs_design(n = 200L, p = 8L, n_true = 2L, r2 = 0.5, family = fam,
      seed = 2L)
    for (m in list(.fs_method_horseshoe(), .fs_method_horseshoe_plus(),
        .fs_method_bayes_lasso())) {
      res <- fs_select(sim$problem, m, seed = 4L)
      lab <- paste(m$id, fam)
      expect_identical(res$status, "selected", label = lab)
      expect_length(res$scores, 8L)
      expect_length(res$estimates, 8L)
    }
  }
  sim <- fs_design(n = 200L, p = 8L, n_true = 2L, seed = 2L)
  for (m in list(.fs_method_bayes_b(), .fs_method_bayes_c())) {
    res <- fs_select(sim$problem, m, seed = 4L)
    expect_identical(res$status, "selected", label = m$id)
  }
})

test_that("the methods declare their families, backend and route", {
  for (m in list(.fs_method_horseshoe(), .fs_method_horseshoe_plus(),
      .fs_method_bayes_lasso())) {
    expect_identical(m$families, c("gaussian", "binomial", "poisson"))
    expect_identical(m$backend, "bayesreg")
    expect_identical(m$route, "whitened")
    expect_identical(m$carries, character(0L))
  }
  for (m in list(.fs_method_bayes_b(), .fs_method_bayes_c())) {
    expect_identical(m$families, "gaussian")
    expect_identical(m$backend, "BGLR")
    expect_identical(m$route, "whitened")
  }
})

test_that("a binomial or poisson problem is declined by BGLR methods", {
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, family = "binomial",
    seed = 1L)
  res <- fs_select(sim$problem, .fs_method_bayes_b())
  expect_identical(res$status, "declined")
})

test_that("bad tuning values stop with a message naming the argument", {
  skip_if_not_installed("bayesreg")
  skip_if_not_installed("BGLR")
  with_cores()
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  p <- sim$problem
  for (m in list(.fs_method_horseshoe(), .fs_method_horseshoe_plus(),
      .fs_method_bayes_lasso())) {
    expect_error(fs_select(p, m, rule = "max"), "`rule`")
    expect_error(fs_select(p, m, level = 1), "`level`")
    expect_error(fs_select(p, m, level = "a"), "`level`")
    expect_error(fs_select(p, m, n_samples = 1L), "`n_samples`")
    expect_error(fs_select(p, m, n_samples = 10.5), "`n_samples`")
    expect_error(fs_select(p, m, burnin = 0L), "`burnin`")
    expect_error(fs_select(p, m, thin = 0L), "`thin`")
  }
  for (m in list(.fs_method_bayes_b(), .fs_method_bayes_c())) {
    expect_error(fs_select(p, m, rule = "max"), "`rule`")
    expect_error(fs_select(p, m, level = 0), "`level`")
    expect_error(fs_select(p, m, q = 1.5), "`q`")
    expect_error(fs_select(p, m, n_iter = 2L), "`n_iter`")
    expect_error(fs_select(p, m, burn_in = -1L), "`burn_in`")
    expect_error(fs_select(p, m, thin = 0L), "`thin`")
    expect_error(fs_select(p, m, n_iter = 100L, burn_in = 100L), "`n_iter`")
  }
})

test_that("a problem with grouped random intercepts is declined", {
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  for (m in list(.fs_method_horseshoe(), .fs_method_horseshoe_plus(),
      .fs_method_bayes_lasso(), .fs_method_bayes_b(),
      .fs_method_bayes_c())) {
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", info = m$id)
    expect_identical(res$reason_code, "selection_method_route_unavailable",
      info = m$id)
  }
})

test_that("BGLR leaves no files in the working directory", {
  skip_if_not_installed("BGLR")
  before <- list.files(getwd(), all.files = TRUE)
  sim <- sim_g()
  run_fs(sim$problem, .fs_method_bayes_c(), fast_bg)
  expect_identical(list.files(getwd(), all.files = TRUE), before)
})
