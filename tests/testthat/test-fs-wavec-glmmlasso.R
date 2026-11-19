# glmmLasso (L1-penalised GLMM, lambda by BIC over a grid), checked against
# direct calls to glmmLasso().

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

test_that("glmm_lasso matches a direct glmmLasso() grid under one seed", {
  skip_if_not_installed("glmmLasso")
  sim <- glmm_sim(n = 200L, p = 15L, n_groups = 10L)
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_glmm_lasso(), n_lambda = 12L, seed = 7L)

  set.seed(7L)
  dat <- data.frame(y = pr$y, pr$x)
  names(dat) <- c("y", paste0("v", 1:15))
  dat$g <- pr$groups
  f <- stats::as.formula(paste("y ~", paste0("v", 1:15, collapse = " + ")))
  top <- 2 * max(abs(crossprod(scale(pr$x) / sqrt(199 / 200),
    pr$y - mean(pr$y))))
  grid <- seq(top, 0, length.out = 12L)
  fits <- lapply(grid, function(l) {
    glmmLasso::glmmLasso(f, rnd = list(g = ~1), data = dat, lambda = l)
  })
  bic <- vapply(fits, function(m) as.numeric(m$bic), numeric(1L))
  b <- unname(fits[[which.min(bic)]]$coefficients[-1L])

  expect_identical(res$status, "selected")
  expect_identical(res$selected, which(b != 0))
  expect_equal(res$estimates, b, tolerance = 1e-6)
  expect_equal(res$scores, abs(b), tolerance = 1e-6)
})

test_that("glmm_lasso fits the random slope it declares", {
  skip_if_not_installed("glmmLasso")
  sim <- glmm_sim(family = "poisson", slope = 2L, n = 200L, p = 12L)
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_glmm_lasso(), n_lambda = 10L, seed = 7L)

  dat <- data.frame(y = pr$y, pr$x)
  names(dat) <- c("y", paste0("v", 1:12))
  dat$g <- pr$groups
  f <- stats::as.formula(paste("y ~", paste0("v", 1:12, collapse = " + ")))
  top <- 2 * max(abs(crossprod(scale(pr$x) / sqrt(199 / 200),
    pr$y - mean(pr$y))))
  grid <- seq(top, 0, length.out = 10L)
  # glmmLasso warns that random slopes are not standardised back; the fixed
  # coefficients, which are all that is read, are on the original scale.
  fits <- suppressWarnings(lapply(grid, function(l) {
    glmmLasso::glmmLasso(f, rnd = list(g = ~ 1 + v2), data = dat, lambda = l,
      family = stats::poisson())
  }))
  bic <- vapply(fits, function(m) as.numeric(m$bic), numeric(1L))
  b <- unname(fits[[which.min(bic)]]$coefficients[-1L])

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
