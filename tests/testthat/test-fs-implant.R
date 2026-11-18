# Truth planted into given predictors: calibration to the real outcome,
# recovery of the planted effects (criterion 6), and the three modes that
# keep the real outcome.

implant_real <- function(seed = 1L, n = 300L, p = 12L, groups = 15L,
                         r2_group = 0.3) {
  fs_design(n = n, p = p, n_true = 0L, r2 = 0, n_groups = groups,
    r2_group = if (groups > 0L) r2_group else 0, predictors = "ar1",
    rho = 0.4, seed = seed)$problem
}

test_that("simulate matches the real outcome's null fit", {
  real <- implant_real(n = 3000L, groups = 60L)
  sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 3L,
    r2 = 0.25, seed = 3L)
  null_real <- .fs_oneway_components(real$y, real$groups)
  null_sim <- .fs_oneway_components(sim$problem$y, sim$problem$groups)
  expect_lt(abs(mean(sim$problem$y) - mean(real$y)), 0.15)
  expect_equal(sum(null_sim), sum(null_real), tolerance = 0.1)
  expect_equal(null_sim[["group"]], null_real[["group"]], tolerance = 0.35)
  # The planted share is exact on the rows drawn.
  fixed <- drop(sim$problem$x %*% sim$truth$beta)
  expect_equal(stats::var(fixed), 0.25 * sum(null_real))
  expect_identical(sim$truth$spec$mode, "simulate")
  expect_length(sim$truth$support, 3L)
  expect_true(all(sim$truth$beta[-sim$truth$support] == 0))
})

test_that("criterion 6: a fit on the true support recovers the planted effects", {
  real <- implant_real(seed = 2L)
  support <- c(2L, 5L, 9L)
  est <- t(vapply(seq_len(200L), function(r) {
    sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 3L,
      support = "spaced", signs = "positive", r2 = 0.3, seed = r)
    s <- sim$truth$support
    fit <- stats::lm.fit(cbind(1, sim$problem$x[, s]), sim$problem$y)
    c(fit$coefficients[-1L], sim$truth$beta[s])
  }, numeric(6L)))
  truth <- est[1L, 4:6]
  expect_true(all(abs(est[, 4:6] - rep(truth, each = 200L)) < 1e-12))
  mcse <- apply(est[, 1:3], 2L, stats::sd) / sqrt(200L)
  expect_true(all(abs(colMeans(est[, 1:3]) - truth) < 3 * mcse))
})

test_that("criterion 6 holds for spike over independent real outcomes", {
  x <- implant_real(seed = 4L, groups = 0L)$x
  est <- t(vapply(seq_len(200L), function(r) {
    y <- stats::rnorm(nrow(x), mean = 3)
    sim <- fs_implant(x, y, mode = "spike", n_true = 2L, support = "first",
      signs = "positive", r2 = 0.3, seed = r)
    fit <- stats::lm.fit(cbind(1, x[, 1:2]), sim$problem$y)
    c(fit$coefficients[-1L], sim$truth$beta[1:2])
  }, numeric(4L)))
  truth <- colMeans(est[, 3:4])
  mcse <- apply(est[, 1:2], 2L, stats::sd) / sqrt(200L)
  expect_true(all(abs(colMeans(est[, 1:2]) - truth) < 3 * mcse))
})

test_that("spike explains the requested share and keeps the real outcome", {
  real <- implant_real(seed = 5L)
  sim <- fs_implant(real$x, real$y, mode = "spike", n_true = 3L, r2 = 0.4,
    seed = 1L)
  fixed <- drop(real$x %*% sim$truth$beta)
  expect_equal(stats::var(fixed), 0.4 / 0.6 * stats::var(real$y))
  expect_equal(sim$problem$y - (fixed - mean(fixed)), real$y)
})

test_that("a dense outcome gives every column an effect", {
  real <- implant_real(seed = 6L)
  sim <- fs_implant(real$x, real$y, outcome = "dense", r2 = 0.3, seed = 1L)
  expect_identical(sim$truth$support, seq_len(ncol(real$x)))
  expect_true(all(sim$truth$beta != 0))
})

test_that("null permutes the outcome within groups and plants nothing", {
  real <- implant_real(seed = 7L)
  sim <- fs_implant(real$x, real$y, mode = "null", groups = real$groups,
    seed = 1L)
  expect_length(sim$truth$support, 0L)
  expect_false(identical(sim$problem$y, real$y))
  same <- mapply(function(a, b) identical(sort(a), sort(b)),
    split(sim$problem$y, real$groups), split(real$y, real$groups))
  expect_true(all(same))
  sc <- fs_score(sim, 1:2)
  expect_identical(sc$table$fp[[1L]], 2L)
})

test_that("decoys keep their correlation and are scored alone", {
  real <- implant_real(seed = 8L, groups = 0L)
  p <- ncol(real$x)
  sim <- fs_implant(real$x, real$y, mode = "decoys", n_decoys = 6L,
    seed = 2L)
  x <- sim$problem$x
  expect_identical(ncol(x), p + 6L)
  decoys <- x[, p + seq_len(6L)]
  # One row permutation for every decoy: each is a column of x reordered,
  # and the correlation among the decoys is that of their source columns.
  source <- vapply(seq_len(6L), function(j) {
    which(vapply(seq_len(p), function(k) {
      isTRUE(all.equal(sort(decoys[, j]), sort(real$x[, k])))
    }, logical(1L)))[[1L]]
  }, integer(1L))
  expect_equal(unname(stats::cor(decoys)),
    unname(stats::cor(real$x[, source])))
  expect_identical(sim$truth$weak, seq_len(p))
  expect_true(all(is.na(sim$truth$beta[seq_len(p)])))
  sc <- fs_score(sim, c(1L, p + 1L, p + 2L))
  expect_identical(sc$table$fp[[1L]], 2L)
  expect_identical(sc$table$n_selected[[1L]], 2L)
  expect_true(all(sim$problem$meta$block[p + seq_len(6L)] > p))
})

test_that("resampling draws whole groups, each draw a new group", {
  real <- implant_real(seed = 9L, n = 120L, groups = 12L)
  sim <- fs_implant(real$x, real$y, groups = real$groups, n_true = 2L,
    resample = TRUE, seed = 4L)
  g <- sim$problem$groups
  expect_identical(nlevels(g), 12L)
  # Every new group is a copy of the rows of one real group.
  key <- apply(real$x, 1L, paste, collapse = ",")
  key_new <- apply(sim$problem$x, 1L, paste, collapse = ",")
  source_group <- real$groups[match(key_new, key)]
  expect_true(all(tapply(source_group, g, function(v) length(unique(v))) ==
    1L))
})

test_that("implants repeat from a seed and leave the caller's stream", {
  real <- implant_real(seed = 10L)
  set.seed(99L)
  before <- .Random.seed
  a <- fs_implant(real$x, real$y, n_true = 2L, effects = "gaussian",
    seed = 5L)
  expect_identical(.Random.seed, before)
  b <- fs_implant(real$x, real$y, n_true = 2L, effects = "gaussian",
    seed = 5L)
  expect_identical(a, b)
})

test_that("binomial and Poisson simulation take the intercept from y", {
  real <- implant_real(seed = 11L, n = 4000L, groups = 0L)
  yb <- stats::rbinom(nrow(real$x), 1L, 0.3)
  sim <- fs_implant(real$x, yb, family = "binomial", n_true = 2L, r2 = 0.1,
    seed = 1L)
  expect_true(all(sim$problem$y %in% 0:1))
  expect_equal(mean(sim$problem$y), 0.3, tolerance = 0.15)
  yp <- stats::rpois(nrow(real$x), 4)
  sim <- fs_implant(real$x, yp, family = "poisson", n_true = 2L, r2 = 0.1,
    seed = 1L)
  expect_equal(mean(sim$problem$y), 4, tolerance = 0.1)
})

test_that("fs_implant() checks its arguments", {
  real <- implant_real(seed = 12L)
  expect_error(fs_implant(real$x, mode = "null", seed = 1L), "needs the real")
  expect_error(fs_implant(real$x, real$y, mode = "spike",
    family = "binomial", seed = 1L), "Gaussian")
  expect_error(fs_implant(real$x, real$y, r2 = 1, seed = 1L), "r2")
  expect_error(fs_implant(real$x, real$y, n_true = 50L, seed = 1L), "exceed")
  expect_error(fs_implant(real$x, real$y), "seed")
  expect_error(fs_implant(real$x, real$y, r2_group = 0.2, seed = 1L),
    "groups")
  expect_error(fs_implant(real$x, real$y, groups = real$groups, r2 = 0.95,
    seed = 1L), "residual")
})
