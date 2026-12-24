# One seed gives one result whatever random-number kind the caller uses, and
# the caller's kind and stream come back. Parallel code commonly leaves
# L'Ecuyer-CMRG in force.

under_lecuyer <- function(expr) {
  withr::local_preserve_seed()
  old <- RNGkind()
  withr::defer(suppressWarnings(do.call(RNGkind, as.list(old))))
  suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Box-Muller", "Rounding"))
  set.seed(1L)
  before <- .Random.seed
  value <- expr
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind()[1:3],
    c("L'Ecuyer-CMRG", "Box-Muller", "Rounding"))
  value
}

# The draws of a seed under R's default kinds, taken without the package.
default_draws <- function(seed, draw) {
  withr::with_seed(seed, draw(), .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
}

test_that("a seeded selection is that of R's default generator", {
  draw <- function() c(sample.int(1000L, 3L), stats::rnorm(2L))
  m <- fs_method("draws", "Scores are random numbers",
    run = function(problem, tuning) list(selected = 1L, scores = draw()))
  sim <- fs_design(n = 50L, p = 5L, n_true = 2L, seed = 1L)
  hand <- default_draws(7L, draw)
  expect_identical(fs_select(sim, m, seed = 7L)$scores, hand)
  expect_identical(under_lecuyer(fs_select(sim, m, seed = 7L))$scores, hand)
})

test_that("mirror statistics select one set for one seed", {
  skip_if_not_installed("glmnet")
  sims <- lapply(1:6, function(r) {
    fs_design(n = 150L, p = 30L, n_true = 6L, r2 = 0.4, seed = r)
  })
  pick <- function() {
    lapply(sims, function(s) fs_select(s, "mirror_ds", seed = 7L)$scores)
  }
  expect_identical(under_lecuyer(pick()), pick())
})

test_that("a simulated problem is one for one seed, and records its kind", {
  draw <- function() {
    fs_design(n = 40L, p = 5L, n_true = 2L, r2 = 0.5, seed = 3L)
  }
  here <- draw()
  there <- under_lecuyer(draw())
  expect_identical(there$problem$x, here$problem$x)
  expect_identical(there$problem$y, here$problem$y)
  expect_identical(there$truth$spec$rng_kind[1:3],
    c("Mersenne-Twister", "Inversion", "Rejection"))
  plant <- function() {
    fs_implant(here$problem$x, n_true = 2L, r2 = 0.5, seed = 4L)
  }
  expect_identical(under_lecuyer(plant())$problem$y, plant()$problem$y)
})

test_that("a study gives the same numbers under another generator", {
  study <- fs_study(aims = "One plan, two sessions.",
    data = fs_grid(fs_design, n = 60L, p = 6L, n_true = 2L, r2 = 0.5),
    methods = "marginal_bh", n_sim = 4L, seed = 5L)
  expect_identical(under_lecuyer(fs_run(study))$performance,
    fs_run(study)$performance)
})
