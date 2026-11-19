# fs_lift(): route 3, the working response (penalised quasi-likelihood
# linearisation round a null GLMM, whitened by the route 2 whitener), checked
# against the IRLS closed form on hand GLMs, against a dense hand-built
# covariance, and on strong-signal grouped binomial designs.
#
# Lane 1 falsifier (selection zoo plan v0.1, section 8), stated before any
# comparison is run: lane 1 fails, and route 3 is restricted to the settings
# where it holds, if on implanted truth with binary outcomes and small
# clusters (5 rows per group, 40 groups, r2 = 0.3, r2_group = 0.2, p = 50,
# 5 true columns) the lifted lasso's mean F1 over 100 replicates falls more
# than 0.10 below that of the best native mixed-model selector (glmmLasso,
# glmmPen, rpql) by a margin larger than twice the Monte Carlo standard error
# of the difference. No comparison against the native selectors is run in
# this file; the tests below check the route's arithmetic and recovery only.

# Every lifted method below wraps forward stepwise, which needs no backend
# beyond the null fit's.
lifted <- function() fs_lift("forward_stepwise")

# The dense hand construction: V = diag(1 / w) + Z G Z' over groups, its
# lower Cholesky factor, and the whitened intercept projected out by lm.fit.
hand_lift <- function(y, x, eta, w_fun, groups, Z, G) {
  wr <- w_fun(eta)
  z <- eta + (y - wr$mu) / wr$deriv
  w <- wr$deriv^2 / wr$variance
  V <- diag(1 / w)
  same <- outer(as.integer(groups), as.integer(groups), "==")
  V <- V + (Z %*% G %*% t(Z)) * same
  m <- forwardsolve(t(chol(V)), cbind(1, z, x))
  r <- stats::lm.fit(m[, 1L, drop = FALSE], m[, -1L])$residuals
  list(y = r[, 1L], x = unname(r[, -1L]), V = V, w = w)
}

test_that("working response and weights match the IRLS closed form", {
  skip_if_not_installed("MASS")
  set.seed(11L)
  n <- 200L
  x <- cbind(1, matrix(stats::rnorm(n * 2L), n))
  cases <- list(
    binomial = list(fam = stats::binomial(),
      y = stats::rbinom(n, 1L, stats::plogis(x %*% c(0.3, 1, -0.5)))),
    poisson = list(fam = stats::poisson(),
      y = stats::rpois(n, exp(x %*% c(0.5, 0.4, -0.3)))),
    negbin = list(fam = MASS::negative.binomial(theta = 2),
      y = stats::rnbinom(n, size = 2, mu = exp(x %*% c(0.5, 0.4, -0.3))))
  )
  for (family in names(cases)) {
    fam <- cases[[family]]$fam
    y <- as.numeric(cases[[family]]$y)
    fit <- stats::glm.fit(x, y, family = fam,
      control = stats::glm.control(epsilon = 1e-14, maxit = 100L))
    eta <- fit$linear.predictors
    wr <- .fs_working_response(y, eta, family, theta = 2)
    # The closed form, from the family object's own derivative and variance.
    mu <- fam$linkinv(eta)
    expect_equal(wr$z, eta + (y - mu) / fam$mu.eta(eta), tolerance = 1e-12)
    expect_equal(wr$w, fam$mu.eta(eta)^2 / fam$variance(mu),
      tolerance = 1e-12)
    # At the MLE, one weighted least-squares step on (z, w) returns it.
    step <- stats::lm.wfit(x, wr$z, wr$w)$coefficients
    expect_equal(unname(step), unname(fit$coefficients), tolerance = 1e-8)
    expect_equal(unname(wr$w), unname(fit$weights), tolerance = 1e-6)
  }
})

test_that("the whitener inverts diag(1 / w) + Z G Z' over the groups", {
  set.seed(3L)
  n <- 60L
  groups <- factor(rep(1:6, each = 10L))
  Z <- cbind(1, stats::rnorm(n))
  G <- matrix(c(0.5, 0.1, 0.1, 0.3), 2L)
  w <- stats::runif(n, 0.1, 0.25)
  wh <- .fs_lift_whitener(w, groups, Z, G)
  same <- outer(as.integer(groups), as.integer(groups), "==")
  V <- diag(1 / w) + (Z %*% G %*% t(Z)) * same
  W <- .fb_sel_whitener_as_dense(wh)
  expect_equal(W %*% V %*% t(W), diag(n), tolerance = 1e-10)
  # Without groups the covariance is diag(1 / w).
  W0 <- .fb_sel_whitener_as_dense(.fs_lift_whitener(w, NULL, NULL, NULL))
  expect_equal(W0, diag(sqrt(w)), tolerance = 1e-12)
})

test_that("the lifted problem matches a dense hand construction", {
  skip_if_not_installed("lme4")
  sim <- fs_design(n = 120L, p = 6L, n_true = 2L, r2 = 0.4,
    family = "binomial", n_groups = 12L, r2_group = 0.15, slope = 2L,
    r2_slope = 0.1, seed = 5L)
  pr <- sim$problem
  d <- data.frame(y = pr$y, s = pr$x[, 2L], g = pr$groups)
  fit <- suppressMessages(lme4::glmer(y ~ 1 + s + (1 + s | g), data = d,
    family = stats::binomial()))
  G <- unclass(lme4::VarCorr(fit)$g)[1:2, 1:2]
  eta <- as.numeric(stats::predict(fit, type = "link"))
  logit <- function(eta) {
    mu <- 1 / (1 + exp(-eta))
    list(mu = mu, deriv = mu * (1 - mu), variance = mu * (1 - mu))
  }
  hand <- hand_lift(pr$y, pr$x, eta, logit, pr$groups,
    cbind(1, pr$x[, 2L]), G)
  got <- suppressMessages(.fs_lift_problem(pr))
  expect_identical(got$family, "gaussian")
  expect_null(got$groups)
  expect_null(got$slopes)
  expect_equal(unname(got$y), unname(hand$y), tolerance = 1e-6)
  expect_equal(unname(got$x), hand$x, tolerance = 1e-6)
  expect_identical(colnames(got$x), colnames(pr$x))
})

test_that("the negative-binomial lift matches a hand glmmTMB construction", {
  skip_if_not_installed("glmmTMB")
  sim <- fs_design(n = 120L, p = 5L, n_true = 2L, r2 = 0.4,
    family = "negbin", n_groups = 12L, r2_group = 0.15, seed = 8L)
  pr <- sim$problem
  d <- data.frame(y = pr$y, g = pr$groups)
  fit <- glmmTMB::glmmTMB(y ~ 1 + (1 | g), data = d,
    family = glmmTMB::nbinom2())
  theta <- stats::sigma(fit)
  G <- matrix(as.numeric(glmmTMB::VarCorr(fit)$cond$g), 1L)
  eta <- as.numeric(stats::predict(fit, type = "link"))
  nb <- function(eta) {
    mu <- exp(eta)
    list(mu = mu, deriv = mu, variance = mu + mu^2 / theta)
  }
  hand <- hand_lift(pr$y, pr$x, eta, nb, pr$groups, matrix(1, 120L), G)
  got <- .fs_lift_problem(pr)
  expect_equal(unname(got$y), unname(hand$y), tolerance = 1e-6)
  expect_equal(unname(got$x), hand$x, tolerance = 1e-6)
})

test_that("a strong-signal grouped binomial has its truth recovered", {
  skip_if_not_installed("lme4")
  for (s in 1:3) {
    sim <- fs_design(n = 300L, p = 20L, n_true = 3L, r2 = 0.6,
      family = "binomial", n_groups = 30L, r2_group = 0.2, seed = s)
    res <- suppressMessages(fs_select(sim, lifted(), criterion = "BIC",
      seed = 1L))
    expect_identical(res$status, "selected")
    expect_identical(res$selected, sort(sim$truth$support))
    # Estimates keep the sign of the truth on the linear-predictor scale.
    expect_identical(sign(res$estimates[sim$truth$support]),
      sign(sim$truth$beta[sim$truth$support]))
  }
})

test_that("a grouped binomial with a random slope has its truth recovered", {
  skip_if_not_installed("lme4")
  sim <- fs_design(n = 300L, p = 20L, n_true = 3L, r2 = 0.6,
    family = "binomial", n_groups = 30L, r2_group = 0.1, slope = 5L,
    r2_slope = 0.1, seed = 2L)
  expect_identical(sim$problem$slopes, "x5")
  res <- suppressMessages(fs_select(sim, lifted(), criterion = "BIC",
    seed = 1L))
  expect_identical(res$status, "selected")
  expect_identical(res$selected, sort(sim$truth$support))
})

test_that("Poisson, negative-binomial and ungrouped problems run", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("glmmTMB")
  for (family in c("poisson", "negbin")) {
    sim <- fs_design(n = 200L, p = 10L, n_true = 2L, r2 = 0.5,
      family = family, n_groups = 20L, r2_group = 0.1, seed = 4L)
    res <- suppressMessages(fs_select(sim, lifted(), seed = 1L))
    expect_identical(res$status, "selected")
  }
  sim <- fs_design(n = 200L, p = 10L, n_true = 2L, r2 = 0.5,
    family = "binomial", seed = 4L)
  res <- fs_select(sim, lifted(), criterion = "BIC", seed = 1L)
  expect_identical(res$status, "selected")
  expect_true(all(sim$truth$support %in% res$selected))
})

test_that("the lifted method declares route, families and maturity", {
  m <- lifted()
  expect_identical(m$id, "forward_stepwise_lift")
  expect_identical(m$route, "working_response")
  expect_identical(m$families, c("binomial", "poisson", "negbin"))
  expect_identical(m$carries, c("groups", "slopes"))
  expect_identical(m$maturity, "experimental")
  expect_identical(m$controls, NA_character_)
  expect_true(all(c("lme4", "glmmTMB") %in% m$backend))
  expect_identical(m$tuning, fs_lift("forward_stepwise")$tuning)
  expect_identical(lifted()$output, .fs_method_forward()$output)
})

test_that("only a Gaussian method on the whitened route can be lifted", {
  binary_only <- fs_method("b", "Binary only", families = "binomial",
    run = function(problem, tuning) list(selected = 1L))
  expect_error(fs_lift(binary_only), "does not fit Gaussian")
  native <- fs_method("n", "Native", route = "native", carries = "groups",
    run = function(problem, tuning) list(selected = 1L))
  expect_error(fs_lift(native), "whitened route")
})

test_that("a Gaussian or relationship-matrix problem is declined", {
  sim <- fs_design(n = 60L, p = 5L, n_true = 1L, seed = 1L)
  res <- fs_select(sim, lifted())
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_family_unsupported")
  sim <- fs_design(n = 60L, p = 5L, n_true = 1L, family = "binomial",
    relmat = "linear", r2_relmat = 0.1, seed = 1L)
  res <- fs_select(sim, lifted())
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
})

test_that("the base method sees the whitened problem and its tuning", {
  skip_if_not_installed("lme4")
  seen <- NULL
  probe <- fs_method("probe", "Records what it is shown",
    tuning = list(k = 1L),
    run = function(problem, tuning) {
      seen <<- list(problem = problem, tuning = tuning)
      list(selected = tuning$k, estimates = seq_len(ncol(problem$x)))
    })
  sim <- fs_design(n = 100L, p = 4L, n_true = 1L, family = "binomial",
    n_groups = 10L, r2_group = 0.1, seed = 6L)
  res <- suppressMessages(fs_select(sim, fs_lift(probe), k = 2L))
  expect_identical(res$selected, 2L)
  expect_identical(res$estimates, 1:4)
  expect_identical(seen$tuning, list(k = 2L))
  expect_identical(seen$problem$family, "gaussian")
  expect_equal(suppressMessages(.fs_lift_problem(sim$problem))$y,
    seen$problem$y)
})
