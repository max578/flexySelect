# The variational Bayesian sparsity gate, native in torch: the KL term
# against the Gaussian KL it is derived from, its gradient against the hand
# derivative, support recovery on a scaled marker design, and the runner.
#
# Neither source paper has a synthetic design: Yan et al. (2023) analyse
# four wheat breeding data sets and Liu et al. (2019) image benchmarks. The
# recovery check therefore uses a scaled-down marker design in the spirit
# of Yan et al.: 0/1/2 marker counts, n = 200 lines, p = 20 markers, three
# with an effect.

skip_vgate <- function() {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  torch::torch_set_num_threads(1L)
}

test_that("the KL term is the Gaussian KL at the optimal prior variance", {
  skip_vgate()
  # KL(N(mu, alpha mu^2) || N(0, gamma)) with gamma = alpha mu^2 + mu^2
  # (Liu et al., equations (14) and (16)) equals 0.5 log(1 + 1 / alpha)
  # whatever mu is (Proposition 3).
  gauss_kl <- function(m, s2, g) 0.5 * log(g / s2) + (s2 + m^2) / (2 * g) - 0.5
  alpha <- c(1e-3, 0.1, 1, 7, 250)
  mu <- c(-2, 0.3, 1, 5, -0.01)
  direct <- gauss_kl(mu, alpha * mu^2, alpha * mu^2 + mu^2)
  expect_equal(direct, 0.5 * log1p(1 / alpha))
  dt <- torch::torch_float64()
  kl <- .fs_vgate_kl(torch::torch_tensor(alpha, dtype = dt))
  expect_equal(as.numeric(kl), sum(direct))
  # gamma = alpha mu^2 + mu^2 is the minimiser over gamma
  g <- alpha * mu^2 + mu^2
  expect_true(all(gauss_kl(mu, alpha * mu^2, g) <
    gauss_kl(mu, alpha * mu^2, g * 1.1)))
  expect_true(all(gauss_kl(mu, alpha * mu^2, g) <
    gauss_kl(mu, alpha * mu^2, g / 1.1)))
})

test_that("the gradient of the KL term matches the hand derivative", {
  skip_vgate()
  dt <- torch::torch_float64()
  alpha <- c(0.01, 0.5, 3, 40)
  a <- torch::torch_tensor(alpha, dtype = dt, requires_grad = TRUE)
  .fs_vgate_kl(a)$backward()
  # d/d alpha of 0.5 log(1 + 1 / alpha) = -0.5 / (alpha (1 + alpha))
  expect_equal(as.numeric(a$grad), -0.5 / (alpha * (1 + alpha)))
  # KL falls as alpha grows: the term pushes gates towards dropout
  expect_true(all(diff(0.5 * log1p(1 / alpha)) < 0))
})

test_that("the gate recovers the support on a scaled marker design", {
  skip_vgate()
  sim <- fs_design(n = 200L, p = 20L, n_true = 3L, r2 = 0.6, markers = TRUE,
    seed = 1L)
  res <- fs_select(sim$problem, .fs_method_vgate(), seed = 7L)
  expect_identical(res$status, "selected")
  expect_setequal(res$selected, sim$truth$support)
  expect_setequal(order(res$scores, decreasing = TRUE)[1:3],
    sim$truth$support)
})

test_that("the runner repeats under a seed and its set follows the scores", {
  skip_vgate()
  sim <- fs_design(n = 150L, p = 8L, n_true = 2L, r2 = 0.6, seed = 3L)
  a <- fs_select(sim$problem, .fs_method_vgate(), seed = 7L, epochs = 400L)
  b <- fs_select(sim$problem, .fs_method_vgate(), seed = 7L, epochs = 400L)
  expect_identical(a$selected, b$selected)
  expect_identical(a$scores, b$scores)
  # same R seed, the fit written out: standardise columns and response, seed torch from R's
  # stream, fit, keep the gates whose dropout rate is below one half
  pr <- sim$problem
  set.seed(7L)
  x <- scale(pr$x)
  torch::torch_manual_seed(sample.int(.Machine$integer.max, 1L))
  fit <- .fs_vgate_fit(x, 1.5 * as.numeric(scale(pr$y)), "gaussian", hidden = 16L, l1 = 0.03,
    epochs = 400L, lr = 0.02)
  expect_equal(a$scores, 1 / (1 + fit$alpha))
  expect_identical(a$selected, which(fit$alpha / (1 + fit$alpha) < 0.5))
  expect_null(a$estimates)
})

test_that("each declared family returns a selected status", {
  skip_vgate()
  m <- .fs_method_vgate()
  expect_identical(m$families, c("gaussian", "binomial"))
  for (fam in m$families) {
    sim <- fs_design(n = 150L, p = 6L, n_true = 2L, r2 = 0.6, family = fam,
      seed = 2L)
    res <- fs_select(sim$problem, m, seed = 7L, epochs = 300L)
    expect_identical(res$status, "selected", label = fam)
    expect_length(res$scores, 6L)
    expect_true(all(res$scores > 0 & res$scores < 1), label = fam)
  }
})

test_that("the per-family penalty is the one in force", {
  expect_identical(.fs_vgate_l1(c(gaussian = 0.03, binomial = 0.01),
    "binomial"), 0.01)
  expect_identical(.fs_vgate_l1(0.2, "gaussian"), 0.2)
})

test_that("a bad tuning value stops with a message naming the argument", {
  skip_vgate()
  pr <- fs_design(n = 60L, p = 4L, n_true = 1L, seed = 1L)$problem
  bad <- function(...) .fs_run_vgate(pr, utils::modifyList(
    .fs_method_vgate()$tuning, list(...)))
  expect_error(bad(hidden = -1L), "`hidden`")
  expect_error(bad(hidden = 1.5), "`hidden`")
  expect_error(bad(l1 = -0.1), "`l1`")
  expect_error(bad(l1 = c(0.1, 0.2)), "`l1`")
  expect_error(bad(l1 = c(gaussian = 0.1, poisson = 0.2)), "`l1`")
  expect_error(bad(epochs = 0L), "`epochs`")
  expect_error(bad(lr = 0), "`lr`")
  expect_error(bad(max_dropout = 1), "`max_dropout`")
  expect_error(bad(max_dropout = "0.5"), "`max_dropout`")
})

test_that("the method declares its route, backend and maturity", {
  m <- .fs_method_vgate()
  expect_identical(m$route, "whitened")
  expect_identical(m$backend, "torch")
  expect_identical(m$output, "ranking")
  expect_identical(m$maturity, "experimental")
  expect_length(m$carries, 0L)
})
