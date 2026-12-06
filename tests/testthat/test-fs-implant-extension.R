# The four truth ingredients added to fs_implant(): interacting pairs on real
# columns, non-linear main effects, a hidden confounder built from the real
# columns, and random slopes. Every ingredient is off by default.

ext_real <- function(seed = 1L, n = 400L, p = 12L, groups = 20L) {
  fs_design(n = n, p = p, n_true = 0L, r2 = 0, n_groups = groups,
    r2_group = if (groups > 0L) 0.3 else 0, predictors = "ar1", rho = 0.3,
    seed = seed)$problem
}

test_that("defaults give the objects of commit 75ed4ad", {
  base <- readRDS(test_path("fixtures", "fs_implant_baseline_75ed4ad.rds"))
  real <- fs_design(n = 120L, p = 10L, n_true = 0L, n_groups = 8L, r2 = 0,
    r2_group = 0.3, seed = 11L)$problem
  cnt <- fs_design(n = 120L, p = 10L, n_true = 2L, family = "poisson",
    r2 = 0.2, seed = 12L)$problem
  now <- list(
    sim_gauss_y = fs_implant(real$x, real$y, groups = real$groups,
      n_true = 3L, r2 = 0.4, seed = 2L),
    sim_gauss_noy = fs_implant(real$x, groups = real$groups, n_true = 2L,
      r2 = 0.3, r2_group = 0.2, support = "spaced", effects = "decreasing",
      seed = 3L),
    sim_binom = fs_implant(real$x, family = "binomial", outcome = "dense",
      r2 = 0.3, seed = 4L),
    sim_pois_y = fs_implant(cnt$x, cnt$y, family = "poisson", n_true = 2L,
      r2 = 0.2, seed = 5L),
    spike = fs_implant(real$x, real$y, mode = "spike", n_true = 2L,
      r2 = 0.3, signs = "positive", seed = 6L),
    null = fs_implant(real$x, real$y, mode = "null", groups = real$groups,
      seed = 7L),
    decoys = fs_implant(real$x, real$y, mode = "decoys", n_decoys = 4L,
      seed = 8L),
    resample = fs_implant(real$x, real$y, groups = real$groups, n_true = 2L,
      resample = TRUE, seed = 9L)
  )
  kept <- c("support", "weak", "beta", "pairs", "intercept", "eta",
    "variance", "random", "law")
  for (case in names(base)) {
    # Problems gained the `protect` field after 75ed4ad; an implant leaves
    # it empty, and the rest must be as it was.
    prob <- now[[case]]$problem
    expect_null(prob$protect, label = case)
    prob$protect <- NULL
    # The baseline was saved on macOS arm64; other BLAS builds move the last
    # bits (up to 5e-16 seen on x86-64), so the match is to 1e-10, which a
    # changed draw or a changed formula exceeds by far.
    expect_equal(prob, base[[case]]$problem, tolerance = 1e-10,
      label = case)
    expect_equal(now[[case]]$truth[kept], base[[case]]$truth[kept],
      tolerance = 1e-10, label = case)
  }
})

test_that("pairs are planted on real columns with the fs_design() engine", {
  real <- ext_real(n = 600L)
  sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 3L,
    r2 = 0.2, n_pairs = 2L, r2_pair = 0.2, pair_form = "threshold",
    seed = 4L)
  pairs <- sim$truth$pairs
  expect_identical(nrow(pairs), 2L)
  expect_true(all(c(pairs$j, pairs$k) %in% sim$truth$support))
  # The planted fixed part is the main effects plus .fs_pair_part().
  x <- sim$problem$x
  b <- sim$truth$beta
  fixed <- drop(x %*% b) + .fs_pair_part(x, pairs)
  null_real <- .fs_oneway_components(real$y, real$groups)
  # Main and pair parts are scaled jointly: their sum is exact.
  expect_equal(stats::var(fixed), 0.4 * sum(null_real))
  expect_equal(sim$truth$variance[["pair"]], 0.2 * sum(null_real))
})

test_that("pairs without heredity carry no marginal signal on real columns", {
  real <- ext_real(n = 4000L, groups = 0L, p = 10L)
  sim <- fs_implant(real$x, real$y, n_true = 2L, r2 = 0.05, n_pairs = 1L,
    heredity = "none", pair_form = "product", r2_pair = 0.5, seed = 5L)
  pr <- sim$truth$pairs
  expect_false(any(c(pr$j, pr$k) %in% sim$truth$support))
  expect_lt(max(pr$r2_marginal_j, pr$r2_marginal_k), 0.01)
  expect_gt(pr$r2_joint, 0.3)
})

test_that("shares: each part within 0.02 of its request, and the total exact", {
  real <- ext_real(n = 20000L, groups = 100L, p = 10L)
  null_real <- .fs_oneway_components(real$y, real$groups)
  total <- sum(null_real)
  # Uncorrelated parts: linear and quadratic main effects, a product pair
  # without heredity and a random slope. Each part's share is read alone.
  sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 4L,
    r2 = 0.3, n_nonlinear = 2L, shape = "quadratic", n_pairs = 1L,
    heredity = "none", r2_pair = 0.1, slope = 7L, r2_slope = 0.1,
    support = "first", seed = 6L)
  t <- sim$truth
  x <- sim$problem$x
  main <- drop(x %*% ifelse(is.na(t$beta), 0, t$beta)) +
    .fs_shape_part(x, t$shapes)
  pair <- .fs_pair_part(x, t$pairs)
  slope <- t$random$slope[as.integer(sim$problem$groups)] * x[, 7L]
  expect_lt(abs(stats::var(main) / total - 0.3), 0.02)
  expect_lt(abs(stats::var(pair) / total - 0.1), 0.02)
  expect_lt(abs(stats::var(slope) / total - 0.1), 0.02)
  expect_equal(stats::var(main + pair), 0.4 * total)
  # Binomial without y: shares of latent variance.
  b <- fs_implant(real$x, family = "binomial", n_true = 3L, r2 = 0.3,
    n_pairs = 1L, heredity = "none", r2_pair = 0.1, r2_confounder = 0.1,
    n_proxies = 2L, confound = 0L, seed = 7L)
  v <- b$truth$variance
  expect_equal(v[["residual"]], pi^2 / 3)
  expect_equal(sum(v[c("fixed", "pair", "confounder")]) / sum(v), 0.5)
})

test_that("a correlated confounder keeps the total exact and records drift", {
  real <- ext_real(n = 5000L, groups = 0L, p = 10L)
  sim <- fs_implant(real$x, real$y, n_true = 3L, r2 = 0.3,
    r2_confounder = 0.2, n_proxies = 2L, confound = 1L, seed = 8L)
  t <- sim$truth
  u_part <- t$confounder$coef * t$confounder$u
  fixed <- drop(sim$problem$x %*% t$beta)
  expect_equal(stats::var(fixed + u_part), 0.5 * stats::var(real$y))
  expect_false(any(t$confounder$proxies %in% t$support))
  expect_true(all(t$confounder$confounded %in% t$support))
  expect_length(t$confounder$u, nrow(sim$problem$x))
  expect_false("u" %in% colnames(sim$problem$x))
})

test_that("a symmetric quadratic effect is invisible to a linear look", {
  set.seed(1L)
  n <- 20000L
  x <- cbind(a = stats::rnorm(n), b = stats::rnorm(n), c = stats::rnorm(n))
  sim <- fs_implant(x, n_true = 1L, support = "first", r2 = 0.5,
    n_nonlinear = 1L, shape = "quadratic", seed = 9L)
  y <- sim$problem$y
  expect_identical(sim$truth$shapes$j, 1L)
  expect_true(is.na(sim$truth$beta[1L]))
  expect_lt(abs(stats::cor(x[, 1L], y)), 0.03)
  # A regression on the planted shape recovers its coefficient.
  sh <- sim$truth$shapes
  term <- (x[, 1L] - sh$cut) ^ 2
  term <- (term - sh$centre) / sh$scale
  fit <- stats::lm.fit(cbind(1, term), y)
  expect_equal(unname(fit$coefficients[2L]), sh$coef, tolerance = 0.05)
})

test_that("sine and threshold shapes are standardised terms of the column", {
  real <- ext_real(n = 800L, groups = 0L)
  for (s in c("sine", "threshold")) {
    sim <- fs_implant(real$x, real$y, n_true = 2L, r2 = 0.3,
      n_nonlinear = 2L, shape = s, seed = 10L)
    term <- .fs_shape_part(sim$problem$x, sim$truth$shapes)
    expect_equal(stats::var(term), 0.3 * stats::var(real$y), label = s)
    expect_true(all(sim$truth$shapes$shape == s))
  }
})

test_that("omitted-variable bias matches the closed form in the truth", {
  real <- ext_real(n = 300L, groups = 0L, p = 8L, seed = 3L)
  reps <- 200L
  out <- t(vapply(seq_len(reps), function(r) {
    sim <- fs_implant(real$x, real$y, n_true = 2L, support = "first",
      signs = "positive", r2 = 0.3, r2_confounder = 0.3, n_proxies = 2L,
      confound = 1L, seed = r)
    t <- sim$truth
    j <- t$confounder$confounded
    x <- sim$problem$x
    without <- stats::lm.fit(cbind(1, x), sim$problem$y)$coefficients[-1L]
    with <- stats::lm.fit(cbind(1, x, t$confounder$u),
      sim$problem$y)$coefficients[-1L]
    c(without = unname(without[j] - t$beta[j] - t$confounder$bias[j]),
      with = unname(with[j] - t$beta[j]),
      bias = unname(t$confounder$bias[j]))
  }, numeric(3L)))
  mcse <- apply(out, 2L, stats::sd) / sqrt(reps)
  expect_lt(abs(mean(out[, "without"])), 3 * mcse[["without"]])
  expect_lt(abs(mean(out[, "with"])), 3 * mcse[["with"]])
  # The bias is not trivially zero.
  expect_gt(abs(mean(out[, "bias"])), 10 * mcse[["without"]])
})

test_that("random slopes set problem$slopes and whitened methods decline", {
  real <- ext_real(n = 400L, groups = 20L)
  sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 2L,
    r2 = 0.2, slope = 3L, r2_slope = 0.1, seed = 11L)
  expect_identical(sim$problem$slopes, colnames(real$x)[3L])
  expect_length(sim$truth$random$slope, nlevels(sim$problem$groups))
  res <- fs_select(sim$problem, "lasso", seed = 1L)
  expect_identical(res$status, "declined")
  expect_match(res$message, "slopes")
})

test_that("spike plants pairs, shapes and a confounder into the real outcome", {
  real <- ext_real(n = 600L, groups = 0L)
  sim <- fs_implant(real$x, real$y, mode = "spike", n_true = 3L, r2 = 0.2,
    n_nonlinear = 1L, n_pairs = 1L, r2_pair = 0.1, r2_confounder = 0.1,
    n_proxies = 2L, confound = 0L, seed = 12L)
  t <- sim$truth
  added <- sim$problem$y - real$y
  planted <- drop(sim$problem$x %*% ifelse(is.na(t$beta), 0, t$beta)) +
    .fs_shape_part(sim$problem$x, t$shapes) +
    .fs_pair_part(sim$problem$x, t$pairs) + t$confounder$coef * t$confounder$u
  expect_equal(added, planted - mean(planted))
  s <- 0.4
  expect_equal(stats::var(planted), s / (1 - s) * stats::var(real$y))
})

test_that("same seed gives the same object and the caller's state is kept", {
  real <- ext_real()
  args <- list(real$x, real$y, groups = real$groups, n_true = 3L, r2 = 0.2,
    n_nonlinear = 1L, shape = "sine", n_pairs = 1L, r2_pair = 0.1,
    r2_confounder = 0.1, slope = 2L, r2_slope = 0.05, seed = 13L)
  expect_identical(do.call(fs_implant, args), do.call(fs_implant, args))
  set.seed(99L)
  before <- .Random.seed
  do.call(fs_implant, args)
  expect_identical(.Random.seed, before)
  # A fresh session: no seed, default kind, and both are left as found.
  # Under R CMD check there is no source tree, so the installed package is used.
  out <- callr::r(function(path) {
    if (file.exists(file.path(path, "DESCRIPTION"))) {
      pkgload::load_all(path, quiet = TRUE)
    } else {
      library(flexySelect)
    }
    real <- fs_design(n = 100L, p = 6L, n_true = 0L, r2 = 0, n_groups = 5L,
      r2_group = 0.2, seed = 1L)$problem
    rm(".Random.seed", envir = globalenv())
    kind <- RNGkind()
    fs_implant(real$x, real$y, groups = real$groups, n_true = 2L, r2 = 0.2,
      r2_confounder = 0.1, slope = 2L, r2_slope = 0.05, seed = 3L)
    list(kind = identical(RNGkind(), kind),
      seed = exists(".Random.seed", envir = globalenv()))
  }, args = list(path = test_path("..", "..")))
  expect_true(out$kind)
  expect_false(out$seed)
})

test_that("bad values of the new arguments stop with a message naming them", {
  real <- ext_real(n = 100L, groups = 10L)
  x <- real$x
  y <- real$y
  g <- real$groups
  imp <- function(...) fs_implant(x, y, groups = g, seed = 1L, ...)
  expect_error(imp(n_pairs = -1L), "`n_pairs`")
  expect_error(imp(n_pairs = 1L), "`r2_pair`")
  expect_error(imp(r2_pair = 0.1), "`r2_pair`")
  expect_error(imp(n_true = 2L, n_nonlinear = 3L), "`n_nonlinear`")
  expect_error(imp(outcome = "dense", n_nonlinear = 1L), "`n_nonlinear`")
  expect_error(imp(r2_confounder = -0.1), "`r2_confounder`")
  expect_error(imp(r2_confounder = 0.1, n_proxies = 0L), "`n_proxies`")
  expect_error(imp(n_true = 2L, r2_confounder = 0.1, confound = 3L),
    "`confound`")
  expect_error(imp(outcome = "dense", r2_confounder = 0.1), "confounder")
  expect_error(imp(slope = 99L, r2_slope = 0.1), "`slope`")
  expect_error(imp(slope = 2L), "`r2_slope`")
  expect_error(fs_implant(x, y, slope = 2L, r2_slope = 0.1, seed = 1L),
    "`groups`")
  expect_error(imp(mode = "spike", slope = 2L, r2_slope = 0.1), "simulate")
  expect_error(imp(r2 = 0.5, r2_pair = 0.3, n_pairs = 1L,
    r2_confounder = 0.3), "residual")
  for (m in c("null", "decoys")) {
    expect_error(imp(mode = m, n_pairs = 1L, r2_pair = 0.1), m)
    expect_error(imp(mode = m, r2_confounder = 0.1), m)
    expect_error(imp(mode = m, n_nonlinear = 1L), m)
  }
})
