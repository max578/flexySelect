# glmmLasso (L1-penalised GLMM, lambda by BIC over a grid), checked against
# direct calls to glmmLasso() and lme4.

glmm_sim <- function(family = "gaussian", n_groups = 8L, slope = NULL,
                     relmat = NULL, n = 150L, p = 10L, seed = 3L) {
  args <- list(n = n, p = p, n_true = 3L, r2 = 0.5, family = family,
    seed = seed)
  if (n_groups > 0L) {
    args <- c(args, n_groups = n_groups, r2_group = 0.2)
  }
  if (!is.null(slope)) {
    args <- c(args, slope = slope, r2_slope = 0.1)
  }
  if (!is.null(relmat)) {
    args <- c(args, relmat = relmat, r2_relmat = 0.2)
  }
  do.call(fs_design, args)
}

test_that("glmm_lasso declares the structures it fits", {
  method <- .fs_method_glmm_lasso()
  expect_identical(method$route, "native")
  expect_identical(method$carries, c("groups", "slopes"))
  expect_identical(method$families, c("gaussian", "binomial", "poisson"))
})

# The path of glmmLasso() written out on standardised columns (divisor n) and
# a standardised Gaussian response; the support at each lambda is scored by the
# BIC of its maximum-likelihood lme4 refit.
direct_glmm_lasso <- function(pr, n_lambda, slope = NULL) {
  n <- nrow(pr$x)
  p <- ncol(pr$x)
  v <- paste0("v", seq_len(p))
  gaussian <- pr$family == "gaussian"
  y <- if (gaussian) as.numeric(scale(pr$y)) else pr$y
  xs <- scale(pr$x) / sqrt((n - 1) / n)
  dat <- data.frame(y, xs)
  names(dat) <- c("y", v)
  dat$g <- pr$groups
  random <- paste(c("1", v[slope]), collapse = " + ")
  grid <- seq(2 * max(abs(crossprod(xs, y - mean(y)))), 0,
    length.out = n_lambda)
  path <- lapply(grid, function(l) {
    args <- list(fix = stats::reformulate(v, "y"),
      rnd = list(g = stats::as.formula(paste("~", random))), data = dat,
      lambda = l, control = list(center = FALSE, standardize = FALSE))
    if (!gaussian) args$family <- stats::poisson()
    do.call(glmmLasso::glmmLasso, args)
  })
  ml <- vapply(path, function(m) {
    f <- stats::reformulate(c("1", v[m$coefficients[v] != 0],
      paste0("(", random, " | g)")), "y")
    suppressWarnings(suppressMessages(stats::BIC(if (gaussian) {
      lme4::lmer(f, data = dat, REML = FALSE)
    } else {
      lme4::glmer(f, data = dat, family = stats::poisson())
    })))
  }, numeric(1L))
  own <- vapply(path, function(m) as.numeric(m$bic), numeric(1L))
  own[ml > min(ml) + 1e-6] <- Inf
  unname(path[[which.min(own)]]$coefficients[v]) *
    (if (gaussian) sd(pr$y) else 1) * sqrt(n / (n - 1)) /
    unname(apply(pr$x, 2L, sd))
}

test_that("glmm_lasso matches a direct glmmLasso() grid scored by lme4", {
  skip_if_not_installed("glmmLasso")
  skip_if_not_installed("lme4")
  pr <- glmm_sim(n = 200L, p = 15L, n_groups = 10L)$problem
  res <- fs_select(pr, .fs_method_glmm_lasso(), n_lambda = 12L, seed = 7L)
  b <- direct_glmm_lasso(pr, 12L)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, which(b != 0))
  expect_equal(res$estimates, b, tolerance = 1e-6)
  expect_equal(res$scores, abs(b), tolerance = 1e-6)
})

test_that("glmm_lasso fits the random slope it declares", {
  skip_if_not_installed("glmmLasso")
  skip_if_not_installed("lme4")
  pr <- glmm_sim(family = "poisson", slope = 2L, n = 200L, p = 12L)$problem
  res <- fs_select(pr, .fs_method_glmm_lasso(), n_lambda = 10L, seed = 7L)
  b <- direct_glmm_lasso(pr, 10L, slope = 2L)
  expect_identical(res$selected, which(b != 0))
  expect_equal(res$estimates, b, tolerance = 1e-6)
})

test_that("glmm_lasso validates n_lambda", {
  skip_if_not_installed("glmmLasso")
  pr <- glmm_sim()$problem
  for (bad in list(1L, 2.5, "a", c(3L, 4L), NA_integer_, NULL)) {
    expect_error(fs_select(pr, .fs_method_glmm_lasso(), n_lambda = bad),
      "`n_lambda`", label = deparse(bad))
  }
})

test_that("glmm_lasso selects on each declared family", {
  skip_if_not_installed("glmmLasso")
  skip_if_not_installed("lme4")
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- glmm_sim(family = fam)
    res <- fs_select(sim, .fs_method_glmm_lasso(), n_lambda = 15L, seed = 7L)
    expect_identical(res$status, "selected", label = fam)
    expect_length(res$estimates, 10L)
    expect_true(all(res$estimates[-res$selected] == 0), label = fam)
  }
})

test_that("glmm_lasso selects on each declared structure", {
  skip_if_not_installed("glmmLasso")
  skip_if_not_installed("lme4")
  method <- .fs_method_glmm_lasso()
  none <- fs_select(glmm_sim(n_groups = 0L), method, n_lambda = 15L)
  expect_identical(none$status, "selected")
  grouped <- fs_select(glmm_sim(), method, n_lambda = 15L)
  expect_identical(grouped$status, "selected")
  slopes <- fs_select(glmm_sim(slope = 1L), method, n_lambda = 15L)
  expect_identical(slopes$status, "selected")
})

test_that("glmm_lasso binomial with no random effect returns a selection", {
  skip_if_not_installed("glmmLasso")
  sim <- glmm_sim(family = "binomial", n_groups = 0L, n = 200L, p = 15L)
  res <- fs_select(sim, .fs_method_glmm_lasso(), n_lambda = 30L, seed = 7L)
  expect_identical(res$status, "selected")
  expect_true(all(sim$truth$support %in% res$selected))
})

test_that("glmm_lasso declines the relationship matrix it does not carry", {
  skip_if_not_installed("glmmLasso")
  sim <- glmm_sim(n_groups = 0L, relmat = "linear")
  res <- fs_select(sim, .fs_method_glmm_lasso())
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
})
