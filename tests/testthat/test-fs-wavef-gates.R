# Stochastic gates and hard-concrete L0 gates: the gradient of the
# objective by hand against autograd, the probability that a gate is open
# against its closed form, support recovery on the linear-regression case of
# Yamada et al. (section 8), reproducibility under fs_select(seed =), the
# tuning checks and each declared family.

# One torch thread: tests share the machine. Set once and left in place,
# because torch warns when the count is changed after parallel work.
gates_one_thread <- function() {
  if (torch::torch_get_num_threads() != 1L) {
    torch::torch_set_num_threads(1L)
  }
}

stg_gate <- list(gate = "stg", sigma = 0.5)
hc_gate <- list(gate = "hard_concrete", beta = 2 / 3, gamma = -0.1,
  zeta = 1.1)

# The objective's gradient, written out by hand in base R, at one fixed
# draw of the noise
gates_hand_gradient <- function(b, theta, par, x, y, family, gate, noise,
                                lambda) {
  if (gate$gate == "stg") {
    s <- par + gate$sigma * noise
    ds <- rep(1, length(par))
    open <- pnorm(par / gate$sigma)
    dopen <- dnorm(par / gate$sigma) / gate$sigma
  } else {
    a <- plogis((log(noise) - log(1 - noise) + par) / gate$beta)
    s <- a * (gate$zeta - gate$gamma) + gate$gamma
    ds <- (gate$zeta - gate$gamma) * a * (1 - a) / gate$beta
    open <- plogis(par - gate$beta * log(-gate$gamma / gate$zeta))
    dopen <- open * (1 - open)
  }
  inside <- s > 0 & s < 1
  z <- pmin(1, pmax(0, s))
  eta <- drop(x %*% (theta * z)) + b
  n <- length(y)
  deta <- if (family == "gaussian") {
    r <- y - eta
    -r / (n * mean(r^2))
  } else {
    (plogis(eta) - y) / n
  }
  g_beta <- drop(crossprod(x, deta))
  list(
    b = sum(deta),
    theta = g_beta * z,
    par = g_beta * theta * ds * inside + lambda * dopen
  )
}

gates_autograd <- function(b, theta, par, x, y, family, gate, noise,
                           lambda) {
  f64 <- torch::torch_float64()
  bt <- torch::torch_tensor(b, dtype = f64, requires_grad = TRUE)
  tt <- torch::torch_tensor(theta, dtype = f64, requires_grad = TRUE)
  pt <- torch::torch_tensor(par, dtype = f64, requires_grad = TRUE)
  loss <- .fs_gates_objective(bt, tt, pt,
    torch::torch_tensor(x, dtype = f64), torch::torch_tensor(y, dtype = f64),
    family, gate, torch::torch_tensor(noise, dtype = f64), lambda)
  loss$backward()
  list(b = as.numeric(bt$grad), theta = as.numeric(tt$grad),
    par = as.numeric(pt$grad))
}

test_that("the hand gradient matches autograd, both gates and families", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  gates_one_thread()
  set.seed(11L)
  n <- 40L
  p <- 6L
  x <- matrix(rnorm(n * p), n, p)
  theta <- rnorm(p)
  for (family in c("gaussian", "binomial")) {
    y <- if (family == "gaussian") {
      rnorm(n)
    } else {
      rbinom(n, 1L, 0.4)
    }
    # gate parameters chosen so that some gates are clamped at 0 or 1
    stg_par <- c(-0.8, 0.1, 0.4, 0.7, 1.3, 2)
    stg_noise <- c(0.3, -0.5, 0.2, 1.1, -0.4, 0.1)
    hc_par <- c(-3, -0.5, 0, 0.5, 1, 3)
    hc_noise <- c(0.2, 0.7, 0.45, 0.3, 0.9, 0.6)
    cases <- list(
      list(gate = stg_gate, par = stg_par, noise = stg_noise),
      list(gate = hc_gate, par = hc_par, noise = hc_noise)
    )
    for (cs in cases) {
      hand <- gates_hand_gradient(0.2, theta, cs$par, x, y, family, cs$gate,
        cs$noise, 0.05)
      auto <- gates_autograd(0.2, theta, cs$par, x, y, family, cs$gate,
        cs$noise, 0.05)
      info <- paste(family, cs$gate$gate)
      expect_equal(auto$b, hand$b, tolerance = 1e-10, info = info)
      expect_equal(auto$theta, hand$theta, tolerance = 1e-10, info = info)
      expect_equal(auto$par, hand$par, tolerance = 1e-10, info = info)
    }
  }
})

test_that("P(gate open) and the STG gate mean match their closed forms", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  gates_one_thread()
  torch::torch_manual_seed(3L)
  m <- 20000L
  f64 <- torch::torch_float64()

  # STG: P(z > 0) = Phi(mu / sigma) (Yamada et al., S3); E z by integrating
  # the clipped Gaussian
  mu <- c(-0.5, 0, 0.3, 0.8)
  par <- torch::torch_tensor(matrix(mu, m, 4L, byrow = TRUE), dtype = f64)
  z <- as.matrix(.fs_gates_sample(par, stg_gate,
    torch::torch_randn(m, 4L, dtype = f64)))
  sg <- stg_gate$sigma
  p_open <- pnorm(mu / sg)
  a0 <- -mu / sg
  a1 <- (1 - mu) / sg
  e_z <- (1 - pnorm(a1)) + mu * (pnorm(a1) - pnorm(a0)) +
    sg * (dnorm(a0) - dnorm(a1))
  se <- sqrt(p_open * (1 - p_open) / m)
  expect_true(all(abs(colMeans(z > 0) - p_open) < 4 * se + 1e-12))
  expect_true(all(abs(colMeans(z) - e_z) < 4 * apply(z, 2L, sd) / sqrt(m)))
  expect_equal(as.numeric(.fs_gates_open_prob(torch::torch_tensor(mu,
    dtype = f64), stg_gate)), p_open, tolerance = 1e-12)

  # Hard concrete: P(z > 0) = Sigmoid(log alpha - beta log(-gamma / zeta))
  # (Louizos et al., equation 12)
  la <- c(-2, 0, 1, 3)
  par <- torch::torch_tensor(matrix(la, m, 4L, byrow = TRUE), dtype = f64)
  u <- torch::torch_clamp(torch::torch_rand(m, 4L, dtype = f64), 1e-6,
    1 - 1e-6)
  z <- as.matrix(.fs_gates_sample(par, hc_gate, u))
  p_open <- plogis(la - hc_gate$beta * log(-hc_gate$gamma / hc_gate$zeta))
  se <- sqrt(p_open * (1 - p_open) / m)
  expect_true(all(abs(colMeans(z > 0) - p_open) < 4 * se))
  expect_equal(as.numeric(.fs_gates_open_prob(torch::torch_tensor(la,
    dtype = f64), hc_gate)), p_open, tolerance = 1e-12)

  # The noiseless gates of section 3.1 (STG) and equation 13 (hard concrete)
  expect_equal(as.numeric(.fs_gates_point(torch::torch_tensor(mu,
    dtype = f64), stg_gate)), pmin(1, pmax(0, mu)))
  expect_equal(as.numeric(.fs_gates_point(torch::torch_tensor(la,
    dtype = f64), hc_gate)), pmin(1, pmax(0, plogis(la) * 1.2 - 0.1)))
})

test_that("both gates recover the support on the section 8 linear case", {
  skip_on_cran()
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  gates_one_thread()
  # Yamada et al., section 8: X from N(0, 1), D = 64, k = ceiling(0.4 *
  # D^0.75) = 10, noise from N(0, 0.5). The paper does not print the
  # non-zero coefficients; they are +1 or -1 here, and the noise variance
  # is read as 0.5. N = 100 of the paper's range 10 to 250; five replicates.
  d <- 64L
  k <- ceiling(0.4 * d^0.75)
  expect_identical(k, 10)
  n <- 100L
  for (r in 1:5) {
    set.seed(r)
    x <- matrix(rnorm(n * d), n, d)
    beta <- numeric(d)
    support <- sort(sample.int(d, k))
    beta[support] <- sample(c(-1, 1), k, replace = TRUE)
    y <- drop(x %*% beta) + rnorm(n, sd = sqrt(0.5))
    pr <- fs_problem(y, x)
    stg <- fs_select(pr, .fs_method_stg(), seed = r)
    hc <- fs_select(pr, .fs_method_l0_hard_concrete(), seed = r)
    expect_identical(stg$selected, support, info = paste("stg", r))
    expect_identical(hc$selected, support, info = paste("hc", r))
  }
})

test_that("estimates are on the original scale of x, near least squares", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  gates_one_thread()
  set.seed(5L)
  n <- 200L
  x <- matrix(rnorm(n * 8L), n, 8L) %*% diag(c(3, 0.5, 1, 1, 2, 1, 1, 1))
  y <- 2 + 0.6 * x[, 1L] - 2 * x[, 2L] + rnorm(n)
  pr <- fs_problem(y, x)
  for (m in list(.fs_method_stg(), .fs_method_l0_hard_concrete())) {
    res <- fs_select(pr, m, seed = 7L, epochs = 1000L)
    expect_identical(res$selected, 1:2, info = m$id)
    ols <- unname(coef(lm(y ~ x[, 1:2]))[-1L])
    expect_equal(res$estimates[1:2], ols, tolerance = 0.05, info = m$id)
    expect_true(all(res$estimates[-(1:2)] == 0), info = m$id)
    expect_true(all(res$scores[1:2] > res$scores[-(1:2)]), info = m$id)
  }
})

test_that("a run repeats under fs_select(seed =), torch seeded from R", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  gates_one_thread()
  sim <- fs_design(n = 120L, p = 10L, n_true = 3L, r2 = 0.5, seed = 2L)
  for (m in list(.fs_method_stg(), .fs_method_l0_hard_concrete())) {
    torch::torch_manual_seed(1L)
    a <- fs_select(sim, m, seed = 7L, epochs = 300L)
    torch::torch_manual_seed(99L)
    b <- fs_select(sim, m, seed = 7L, epochs = 300L)
    c8 <- fs_select(sim, m, seed = 8L, epochs = 300L)
    expect_identical(a$selected, b$selected, info = m$id)
    expect_identical(a$scores, b$scores, info = m$id)
    expect_identical(a$estimates, b$estimates, info = m$id)
    expect_false(identical(a$scores, c8$scores), info = m$id)

    # the runner takes exactly one draw from R's stream
    set.seed(7L)
    m$run(sim$problem, utils::modifyList(m$tuning, list(epochs = 5L)))
    after <- .Random.seed
    set.seed(7L)
    sample.int(.Machine$integer.max, 1L)
    expect_identical(after, .Random.seed, info = m$id)
  }
})

test_that("lambda \"bic\" and \"aic\" are log(n) / (2 n) and 1 / n", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  gates_one_thread()
  sim <- fs_design(n = 100L, p = 8L, n_true = 2L, r2 = 0.3, seed = 4L)
  n <- 100L
  m <- .fs_method_stg()
  bic <- fs_select(sim, m, seed = 7L, epochs = 200L)
  bic_n <- fs_select(sim, m, seed = 7L, epochs = 200L,
    lambda = log(n) / (2 * n))
  aic <- fs_select(sim, m, seed = 7L, epochs = 200L, lambda = "aic")
  aic_n <- fs_select(sim, m, seed = 7L, epochs = 200L, lambda = 1 / n)
  expect_identical(bic$scores, bic_n$scores)
  expect_identical(aic$scores, aic_n$scores)
  expect_false(identical(aic$scores, bic$scores))
})

test_that("a bad tuning value stops with a message naming the argument", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  pr <- fs_design(n = 50L, p = 4L, n_true = 1L, seed = 1L)$problem
  bad_stg <- function(...) .fs_run_stg(pr, utils::modifyList(
    .fs_method_stg()$tuning, list(...)))
  bad_hc <- function(...) .fs_run_l0_hard_concrete(pr, utils::modifyList(
    .fs_method_l0_hard_concrete()$tuning, list(...)))
  for (bad in list(bad_stg, bad_hc)) {
    expect_error(bad(lambda = "cv"), "`lambda`")
    expect_error(bad(lambda = -1), "`lambda`")
    expect_error(bad(lambda = c(0.1, 0.2)), "`lambda`")
    expect_error(bad(epochs = 0), "`epochs`")
    expect_error(bad(epochs = 10.5), "`epochs`")
    expect_error(bad(learning_rate = 0), "`learning_rate`")
    expect_error(bad(learning_rate = "0.1"), "`learning_rate`")
  }
  expect_error(bad_stg(sigma = 0), "`sigma`")
  expect_error(bad_stg(sigma = c(0.5, 1)), "`sigma`")
  expect_error(bad_hc(beta = 0), "`beta`")
  expect_error(bad_hc(gamma = 0.1), "`gamma`")
  expect_error(bad_hc(zeta = 1), "`zeta`")
  expect_error(bad_hc(zeta = NA_real_), "`zeta`")
})

test_that("each declared family returns a selected status", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  gates_one_thread()
  for (m in list(.fs_method_stg(), .fs_method_l0_hard_concrete())) {
    expect_setequal(m$families, c("gaussian", "binomial"))
    expect_identical(m$maturity, "established")
    expect_identical(m$backend, "torch")
    for (fam in m$families) {
      sim <- fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.5,
        family = fam, seed = 3L)
      res <- fs_select(sim, m, seed = 7L, epochs = 500L)
      expect_identical(res$status, "selected", info = paste(m$id, fam))
      expect_true(all(sim$truth$support %in% res$selected),
        info = paste(m$id, fam))
    }
  }
  pois <- fs_design(n = 100L, p = 5L, n_true = 1L, family = "poisson",
    seed = 1L)
  res <- fs_select(pois, .fs_method_stg())
  expect_identical(res$reason_code, "selection_method_family_unsupported")
})
