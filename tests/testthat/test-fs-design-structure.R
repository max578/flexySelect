# fs_design() beyond the main effects: the two further predictor laws, the
# Hastie, Tibshirani and Tibshirani (2020) coefficient patterns, interacting
# pairs with heredity, random slopes and a relationship matrix. Oracles are
# closed forms: the population correlation of each law, the coefficient
# patterns as printed in the paper, and variance identities.

# Predictor laws ---------------------------------------------------------------

test_that("the factor law recovers rho times the loading cross-products", {
  sim <- fs_design(n = 40000L, p = 8L, predictors = "factor", rho = 0.6,
    n_factors = 2L, n_true = 1L, r2 = 0.1, seed = 61L)
  lam <- sim$truth$law$loadings
  expect_equal(dim(lam), c(8L, 2L))
  expect_equal(rowSums(lam^2), rep(1, 8L), tolerance = 1e-12)
  target <- 0.6 * tcrossprod(lam)
  diag(target) <- 1
  expect_lt(max(abs(stats::cor(sim$problem$x) - target)), 0.03)
})

test_that("the banded law is zero beyond the bandwidth and linear inside", {
  sim <- fs_design(n = 40000L, p = 8L, predictors = "banded", rho = 0.8,
    bandwidth = 2L, n_true = 1L, r2 = 0.1, seed = 62L)
  d <- abs(outer(1:8, 1:8, "-"))
  target <- ifelse(d == 0, 1, 0.8 * pmax(3 - d, 0) / 3)
  expect_lt(max(abs(stats::cor(sim$problem$x) - target)), 0.03)
})

test_that("factor and banded laws carry over to marker columns", {
  for (law in c("factor", "banded")) {
    sim <- fs_design(n = 2000L, p = 12L, predictors = law, rho = 0.5,
      markers = TRUE, n_true = 2L, r2 = 0.2, seed = 63L)
    expect_true(all(sim$problem$x %in% c(0, 1, 2)))
  }
})


# Coefficient patterns (HTT 2020, section 3.1) --------------------------------

test_that("support and effect options reproduce HTT beta-types 1, 2, 3, 5", {
  ratio <- function(b) b / b[b != 0][1L]
  t1 <- fs_design(n = 200L, p = 20L, n_true = 5L, support = "spaced",
    signs = "positive", r2 = 0.5, seed = 71L)
  expect_identical(t1$truth$support, c(1L, 6L, 10L, 15L, 20L))
  expect_equal(ratio(t1$truth$beta)[t1$truth$support], rep(1, 5L))

  t2 <- fs_design(n = 200L, p = 20L, n_true = 5L, support = "first",
    signs = "positive", r2 = 0.5, seed = 72L)
  expect_identical(t2$truth$support, 1:5)
  expect_equal(ratio(t2$truth$beta), c(rep(1, 5L), rep(0, 15L)))

  t3 <- fs_design(n = 200L, p = 20L, n_true = 5L, support = "first",
    effects = "decreasing", signs = "positive", r2 = 0.5, seed = 73L)
  expect_equal(ratio(t3$truth$beta)[1:5], seq(10, 0.5, length.out = 5L) / 10)

  t5 <- fs_design(n = 200L, p = 20L, n_true = 5L, support = "first",
    signs = "positive", tail = 0.5, r2 = 0.5, seed = 75L)
  expect_identical(t5$truth$weak, 6:20)
  expect_equal(ratio(t5$truth$beta), c(rep(1, 5L), 0.5^(1:15)))
})

test_that("a weak tail needs the support at the front", {
  expect_error(fs_design(n = 50L, p = 10L, n_true = 2L, tail = 0.5,
    seed = 1L), "support = \"first\"")
})


# Interacting pairs -----------------------------------------------------------

test_that("heredity decides where pair members sit", {
  base <- list(n = 500L, p = 40L, n_true = 6L, r2 = 0.2, n_pairs = 3L,
    r2_pair = 0.2, seed = 81L)
  strong <- do.call(fs_design, c(base, heredity = "strong"))$truth
  weak <- do.call(fs_design, c(base, heredity = "weak"))$truth
  none <- do.call(fs_design, c(base, heredity = "none"))$truth
  in_s <- function(tr) cbind(tr$pairs$j %in% tr$support,
    tr$pairs$k %in% tr$support)
  expect_true(all(in_s(strong)))
  expect_true(all(rowSums(in_s(weak)) == 1L))
  expect_true(all(!in_s(none)))
  expect_identical(nrow(strong$pairs), 3L)
  expect_false(anyDuplicated(paste(strong$pairs$j, strong$pairs$k)) > 0L)
})

test_that("the truth reconstructs the linear predictor exactly", {
  for (form in c("product", "threshold", "xor")) {
    sim <- fs_design(n = 400L, p = 20L, n_true = 4L, r2 = 0.2, n_pairs = 2L,
      r2_pair = 0.3, pair_form = form, n_groups = 8L, r2_group = 0.1,
      family = "poisson", seed = 82L)
    tr <- sim$truth
    eta <- tr$intercept + drop(sim$problem$x %*% tr$beta) +
      flexySelect:::.fs_pair_part(sim$problem$x, tr$pairs) +
      tr$random$group[as.integer(sim$problem$groups)]
    expect_equal(eta, tr$eta, tolerance = 1e-12)
  }
})

test_that("main and pair parts together take the requested joint share", {
  for (form in c("product", "threshold", "xor")) {
    sim <- fs_design(n = 20000L, p = 20L, n_true = 4L, r2 = 0.2,
      n_pairs = 2L, r2_pair = 0.3, pair_form = form, seed = 83L)
    tr <- sim$truth
    fixed <- tr$eta - tr$intercept
    expect_equal(stats::var(fixed), 0.5 * sum(tr$variance),
      tolerance = 1e-10)
    expect_lt(abs(stats::var(fixed) / stats::var(sim$problem$y) - 0.5), 0.02)
  }
})

test_that("xor synergy pairs carry no marginal signal and strong joint signal", {
  sim <- fs_design(n = 40000L, p = 10L, n_true = 1L, r2 = 0.05, n_pairs = 1L,
    r2_pair = 0.5, pair_form = "xor", heredity = "none", seed = 84L)
  pr <- sim$truth$pairs
  y <- sim$problem$y
  x <- sim$problem$x
  expect_lt(abs(stats::cor(y, x[, pr$j])), 0.02)
  expect_lt(abs(stats::cor(y, x[, pr$k])), 0.02)
  expect_lt(pr$r2_marginal_j, 0.01)
  expect_gt(pr$r2_joint, 0.4)
})

test_that("pair requests that cannot be met stop with a message", {
  expect_error(fs_design(n = 50L, p = 10L, n_true = 1L, r2 = 0.2,
    n_pairs = 1L, r2_pair = 0.1, heredity = "strong", seed = 1L),
    "pairs among")
  expect_error(fs_design(n = 50L, p = 10L, n_true = 2L, r2 = 0.2,
    n_pairs = 1L, r2_pair = 0, seed = 1L), "r2_pair")
})


# Random slopes and a relationship matrix -------------------------------------

test_that("a random slope takes its requested share", {
  # Marker columns, so that E[x^2] is far from 1 and the slope's scale
  # has to divide by it.
  sim <- fs_design(n = 100000L, p = 10L, markers = TRUE, maf = c(0.05, 0.15),
    n_true = 2L, r2 = 0.2, n_groups = 500L, r2_group = 0.1, slope = 3L, r2_slope = 0.15,
    seed = 91L)
  tr <- sim$truth
  part <- tr$random$slope[as.integer(sim$problem$groups)] * sim$problem$x[, 3L]
  expect_lt(abs(stats::var(part) / stats::var(sim$problem$y) - 0.15), 0.02)
  expect_identical(sim$problem$slopes, "x3")
})

test_that("a linear relationship background takes its share", {
  sim <- fs_design(n = 3000L, p = 2000L, markers = TRUE, n_true = 3L,
    r2 = 0.1, relmat = "linear", r2_relmat = 0.3, seed = 92L)
  g <- sim$truth$random$relmat
  expect_lt(abs(stats::var(g) / stats::var(sim$problem$y) - 0.3), 0.03)
  expect_identical(sim$problem$relmat, "linear")
  k <- flexySelect:::.fs_relmat(sim$problem)
  expect_equal(mean(diag(k)), 1, tolerance = 1e-12)
})

test_that("a supplied relationship matrix drives the background covariance", {
  n <- 60L
  k <- 0.5 * diag(n) + 0.5 * kronecker(diag(n / 3L), matrix(1, 3L, 3L))
  g <- vapply(1:400, function(s) fs_design(n = n, p = 5L, n_true = 1L,
    r2 = 0.1, relmat = k, r2_relmat = 0.4, seed = s)$truth$random$relmat,
    numeric(n))
  emp <- tcrossprod(g) / ncol(g)
  emp <- emp / mean(diag(emp))
  # One entry from 400 draws has sd about sqrt(1.25 / 400) = 0.056; the
  # largest of 1,830 distinct entries stays inside about 5.3 sd.
  expect_lt(max(abs(emp - k)), 0.3)
  expect_lt(abs(mean(emp[k == 0.5]) - 0.5), 0.02)
  expect_lt(abs(mean(emp[k == 0])), 0.02)
})

test_that("random-structure arguments are checked", {
  expect_error(fs_design(n = 50L, p = 10L, slope = 2L, r2_slope = 0.1,
    seed = 1L), "n_groups")
  expect_error(fs_design(n = 50L, p = 10L, relmat = diag(3L),
    r2_relmat = 0.1, seed = 1L), "`relmat`")
  expect_error(fs_design(n = 50L, p = 10L, r2 = 0.5, n_groups = 5L,
    r2_group = 0.2, slope = 1L, r2_slope = 0.2, relmat = "linear",
    r2_relmat = 0.2, seed = 1L), "sum to less than 1")
})
