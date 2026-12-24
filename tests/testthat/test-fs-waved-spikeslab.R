# bas_mpm (BAS), ss_lasso (SSLASSO), susie (susieR) and spike_slab
# (BoomSpikeSlab), checked against direct backend calls.

wd2_frame <- function(problem) {
  d <- data.frame(problem$y, problem$x)
  names(d) <- c("y", paste0("x", seq_len(ncol(problem$x))))
  d
}

# The posterior BAS gives, by a direct call under one seed
wd2_bas <- function(problem, iterations = 5000L, seed = 7L) {
  set.seed(seed)
  d <- wd2_frame(problem)
  fit <- if (problem$family == "gaussian") {
    BAS::bas.lm(y ~ ., data = d, method = "MCMC",
      MCMC.iterations = iterations)
  } else {
    switch(problem$family,
      binomial = BAS::bas.glm(y ~ ., data = d, family = stats::binomial(),
        method = "MCMC", MCMC.iterations = iterations),
      poisson = BAS::bas.glm(y ~ ., data = d, family = stats::poisson(),
        method = "MCMC", MCMC.iterations = iterations))
  }
  list(pip = fit$probne0[-1L],
    beta = coef(fit, estimator = "BMA")$postmean[-1L])
}

wd2_susie <- function(problem, L = 10L) {
  fit <- susieR::susie(problem$x, problem$y, L = min(L, ncol(problem$x)))
  list(pip = fit$pip, beta = coef(fit)[-1L])
}

wd2_spike <- function(problem, niter = 2000L, burnin = 0.25, seed = 7L) {
  set.seed(seed)
  s <- sample.int(.Machine$integer.max, 1L)
  d <- wd2_frame(problem)
  # centred columns, and a centred Gaussian response
  d[-1L] <- lapply(d[-1L], function(v) v - mean(v))
  if (problem$family == "gaussian") {
    d$y <- d$y - mean(d$y)
  }
  fit <- switch(problem$family,
    gaussian = BoomSpikeSlab::lm.spike(y ~ ., niter = niter, data = d,
      seed = s, ping = -1),
    binomial = BoomSpikeSlab::logit.spike(y ~ ., niter = niter, data = d,
      seed = s, nthreads = 1L, ping = -1),
    poisson = BoomSpikeSlab::poisson.spike(y ~ ., niter = niter, data = d,
      seed = s, nthreads = 1L, ping = -1))
  draws <- fit$beta[seq.int(floor(burnin * niter) + 1L, niter), -1L]
  list(draws = draws, pip = colMeans(draws != 0), beta = colMeans(draws))
}

# What rule "savs" divides the coefficients by
wd2_y_scale <- function(problem) {
  if (problem$family == "gaussian") sd(problem$y) else 1
}

wd2_sim <- function(family = "gaussian", n = 200L, p = 10L, seed = 3L) {
  fs_design(n = n, p = p, n_true = 3L, r2 = 0.6, family = family,
    seed = seed)
}

test_that("bas_mpm matches a direct BAS call under one seed, for every rule", {
  skip_if_not_installed("BAS")
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- wd2_sim(fam)
    ref <- wd2_bas(sim$problem)
    for (rule in c("median", "bfdr", "savs")) {
      lab <- paste(fam, rule)
      res <- fs_select(sim$problem, .fs_method_bas_mpm(), rule = rule,
        seed = 7L)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$selected,
        .fs_posterior_set(rule, pip = ref$pip, beta = ref$beta,
          x = sim$problem$x, q = 0.1,
          y_scale = wd2_y_scale(sim$problem)), label = lab)
      expect_equal(unname(res$estimates), unname(ref$beta), label = lab)
      expect_equal(unname(res$scores), unname(ref$pip), label = lab)
      expect_identical(res$score_type, "probability", label = lab)
    }
  }
})

test_that("bas_mpm tuning is checked and credible intervals are refused", {
  skip_if_not_installed("BAS")
  sim <- wd2_sim(n = 100L, p = 6L)
  m <- .fs_method_bas_mpm()
  expect_error(fs_select(sim$problem, m, rule = "credible"), "`rule`")
  expect_error(fs_select(sim$problem, m, rule = "lottery"), "`rule`")
  expect_error(fs_select(sim$problem, m, iterations = 1), "`iterations`")
  expect_error(fs_select(sim$problem, m, iterations = 10.5), "`iterations`")
  expect_error(fs_select(sim$problem, m, q = 1.5), "`q`")
})

test_that("ss_lasso matches a direct SSLASSO call on standardised data", {
  skip_if_not_installed("SSLASSO")
  sim <- wd2_sim()
  x <- sim$problem$x
  sc <- sqrt(colMeans(sweep(x, 2L, colMeans(x))^2))
  sy <- sd(sim$problem$y)
  fit <- SSLASSO::SSLASSO(sweep(x, 2L, sc, "/"), sim$problem$y / sy,
    variance = "unknown")
  beta <- fit$beta[, ncol(fit$beta)] * sy / sc
  res <- fs_select(sim$problem, .fs_method_ss_lasso(), seed = 7L)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, unname(which(beta != 0)))
  expect_identical(res$selected, as.integer(fit$model))
  expect_equal(unname(res$estimates), unname(beta))
  expect_equal(unname(res$scores), unname(abs(beta)))
  expect_identical(res$score_type, "ranking")
  sv <- fs_select(sim$problem, .fs_method_ss_lasso(), rule = "savs")
  expect_identical(sv$selected,
    .fs_posterior_set("savs", beta = unname(beta), x = x, y_scale = sy))
})

test_that("ss_lasso estimates are on the original scale of x", {
  skip_if_not_installed("SSLASSO")
  sim <- wd2_sim()
  x <- sim$problem$x
  x[, 7L] <- x[, 7L] * 10
  prob <- fs_problem(y = sim$problem$y, x = x, family = "gaussian")
  res <- fs_select(prob, .fs_method_ss_lasso())
  ols <- unname(stats::coef(stats::lm(prob$y ~ prob$x))[-1L])
  expect_true(7L %in% res$selected)
  expect_lt(abs(res$estimates[7L] - ols[7L]), 0.02)
})

test_that("ss_lasso tuning is checked", {
  skip_if_not_installed("SSLASSO")
  sim <- wd2_sim(n = 100L, p = 6L)
  m <- .fs_method_ss_lasso()
  expect_error(fs_select(sim$problem, m, rule = "median"), "`rule`")
  expect_error(fs_select(sim$problem, m, rule = "credible"), "`rule`")
  expect_error(fs_select(sim$problem, m, penalty = "lasso"), "`penalty`")
  expect_error(fs_select(sim$problem, m, variance = "known"), "`variance`")
})

test_that("susie matches a direct susieR call, for every rule", {
  skip_if_not_installed("susieR")
  sim <- wd2_sim()
  ref <- wd2_susie(sim$problem)
  for (rule in c("median", "bfdr", "savs")) {
    res <- fs_select(sim$problem, .fs_method_susie(), rule = rule,
      seed = 7L)
    expect_identical(res$status, "selected", label = rule)
    expect_identical(res$selected,
      .fs_posterior_set(rule, pip = ref$pip, beta = ref$beta,
        x = sim$problem$x, q = 0.1, y_scale = sd(sim$problem$y)),
      label = rule)
    expect_equal(unname(res$estimates), unname(ref$beta), label = rule)
    expect_equal(unname(res$scores), unname(ref$pip), label = rule)
  }
})

test_that("susie tuning is checked and L is capped at p", {
  skip_if_not_installed("susieR")
  sim <- wd2_sim(n = 100L, p = 6L)
  m <- .fs_method_susie()
  expect_error(fs_select(sim$problem, m, rule = "credible"), "`rule`")
  expect_error(fs_select(sim$problem, m, L = 0L), "`L`")
  expect_error(fs_select(sim$problem, m, L = 2.5), "`L`")
  expect_error(fs_select(sim$problem, m, max_iter = 0L), "`max_iter`")
  expect_error(fs_select(sim$problem, m, q = 0), "`q`")
  # L = 10 with p = 6 fits as L = 6
  expect_identical(fs_select(sim$problem, m, L = 10L)$status, "selected")
})

test_that("spike_slab matches direct BoomSpikeSlab calls, for every rule", {
  skip_if_not_installed("BoomSpikeSlab")
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- wd2_sim(fam)
    ref <- wd2_spike(sim$problem)
    for (rule in c("median", "credible", "bfdr", "savs")) {
      lab <- paste(fam, rule)
      res <- fs_select(sim$problem, .fs_method_spike_slab(), rule = rule,
        seed = 7L)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$selected,
        .fs_posterior_set(rule, pip = ref$pip, draws = ref$draws,
          beta = ref$beta, x = sim$problem$x, level = 0.95, q = 0.1,
          y_scale = wd2_y_scale(sim$problem)),
        label = lab)
      expect_equal(unname(res$estimates), unname(ref$beta), label = lab)
      expect_equal(unname(res$scores), unname(ref$pip), label = lab)
    }
  }
})

test_that("spike_slab is reproducible under fs_select(seed =)", {
  skip_if_not_installed("BoomSpikeSlab")
  sim <- wd2_sim()
  a <- fs_select(sim$problem, .fs_method_spike_slab(), seed = 11L)
  b <- fs_select(sim$problem, .fs_method_spike_slab(), seed = 11L)
  expect_identical(a$estimates, b$estimates)
  expect_identical(a$selected, b$selected)
})

test_that("spike_slab tuning is checked", {
  skip_if_not_installed("BoomSpikeSlab")
  sim <- wd2_sim(n = 100L, p = 6L)
  m <- .fs_method_spike_slab()
  expect_error(fs_select(sim$problem, m, rule = "lottery"), "`rule`")
  expect_error(fs_select(sim$problem, m, niter = 5L), "`niter`")
  expect_error(fs_select(sim$problem, m, niter = 100.5), "`niter`")
  expect_error(fs_select(sim$problem, m, burnin = 1), "`burnin`")
  expect_error(fs_select(sim$problem, m, burnin = -0.1), "`burnin`")
  expect_error(fs_select(sim$problem, m, level = 1), "`level`")
  expect_error(fs_select(sim$problem, m, q = "a"), "`q`")
})

test_that("a strong-signal design is recovered by every method", {
  skip_on_cran()
  skip_if_not_installed("BAS")
  skip_if_not_installed("SSLASSO")
  skip_if_not_installed("susieR")
  skip_if_not_installed("BoomSpikeSlab")
  sim <- fs_design(n = 300L, p = 12L, n_true = 3L, r2 = 0.8, seed = 9L)
  truth <- sort(sim$truth$support)
  for (m in list(.fs_method_bas_mpm(), .fs_method_ss_lasso(),
      .fs_method_susie(), .fs_method_spike_slab())) {
    res <- fs_select(sim$problem, m, seed = 5L)
    expect_identical(res$status, "selected", label = m$id)
    expect_identical(res$selected, truth, label = m$id)
  }
})

test_that("methods declare families, backend and route", {
  expect_identical(.fs_method_bas_mpm()$families,
    c("gaussian", "binomial", "poisson"))
  expect_identical(.fs_method_spike_slab()$families,
    c("gaussian", "binomial", "poisson"))
  expect_identical(.fs_method_ss_lasso()$families, "gaussian")
  expect_identical(.fs_method_susie()$families, "gaussian")
  expect_identical(.fs_method_bas_mpm()$tuning$rule, "median")
  expect_identical(.fs_method_spike_slab()$tuning$rule, "median")
  expect_identical(.fs_method_ss_lasso()$tuning$rule, "map")
  for (m in list(.fs_method_bas_mpm(), .fs_method_ss_lasso(),
      .fs_method_susie(), .fs_method_spike_slab())) {
    expect_identical(m$route, "whitened", label = m$id)
  }
  expect_identical(.fs_method_susie()$backend, "susieR")
  expect_identical(.fs_method_spike_slab()$backend, "BoomSpikeSlab")
})

test_that("families a method does not fit are declined", {
  sim <- wd2_sim("binomial", n = 100L, p = 6L)
  for (m in list(.fs_method_ss_lasso(), .fs_method_susie())) {
    res <- fs_select(sim$problem, m)
    expect_identical(res$status, "declined", label = m$id)
  }
})

test_that("a problem with grouped random intercepts is declined", {
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  for (m in list(.fs_method_bas_mpm(), .fs_method_ss_lasso(),
      .fs_method_susie(), .fs_method_spike_slab())) {
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", label = m$id)
    expect_identical(res$reason_code, "selection_method_route_unavailable",
      label = m$id)
  }
})

test_that("the bfdr target q is passed to the rule", {
  skip_if_not_installed("BAS")
  skip_if_not_installed("susieR")
  skip_if_not_installed("BoomSpikeSlab")
  sim <- wd2_sim()
  x <- sim$problem$x
  refs <- list(bas_mpm = wd2_bas(sim$problem), susie = wd2_susie(sim$problem),
    spike_slab = wd2_spike(sim$problem))
  methods <- list(bas_mpm = .fs_method_bas_mpm(), susie = .fs_method_susie(),
    spike_slab = .fs_method_spike_slab())
  for (id in names(methods)) {
    res <- fs_select(sim$problem, methods[[id]], rule = "bfdr", q = 0.99,
      seed = 7L)
    expect_identical(res$selected,
      .fs_posterior_set("bfdr", pip = refs[[id]]$pip, q = 0.99), label = id)
    # a target of 0.99 admits more columns than the true three
    expect_gt(length(res$selected), 3L)
  }
})
