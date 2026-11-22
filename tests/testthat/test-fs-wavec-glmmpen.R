# Penalised mixed model selection by glmmPen, checked against a direct call
# under the same seed, with the tuning checks, each declared family and each
# declared random structure. glmmPen fits by Monte Carlo EM, so every test
# that fits carries skip_on_cran().

gp_sim <- function(family = "gaussian", n = 60L, p = 4L, n_groups = 6L,
                   slope = NULL, relmat = NULL) {
  fs_design(n = n, p = p, n_true = 2L, r2 = 0.5, family = family,
    n_groups = n_groups, r2_group = if (n_groups > 0L) 0.2 else 0,
    slope = slope, r2_slope = if (is.null(slope)) 0 else 0.1,
    relmat = relmat, r2_relmat = if (is.null(relmat)) 0 else 0.1,
    seed = 3L)
}

test_that("glmm_pen equals a direct glmmPen call under the same seed", {
  skip_if_not_installed("glmmPen")
  skip_on_cran()
  skip_if_no_shared_memory()
  sim <- gp_sim()
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_glmm_pen(), seed = 7L, nlambda = 3L)

  dat <- data.frame(y = pr$y, pr$x, g = pr$groups)
  names(dat) <- c("y", "a1", "a2", "a3", "a4", "g")
  post <- tempfile("direct_bicq_")
  on.exit(unlink(paste0(post, c(".bin", ".desc"))), add = TRUE)
  set.seed(7L)
  fit <- glmmPen::glmmPen(y ~ a1 + a2 + a3 + a4 + (1 | g), data = dat,
    family = "gaussian", penalty = "MCP",
    optim_options = glmmPen::optimControl(sampler = "random_walk"),
    tuning_options = glmmPen::selectControl(lambda1_seq = 0, nlambda = 3L),
    BICq_posterior = post, progress = FALSE)
  b <- as.numeric(fit$fixef)[-1L]

  expect_identical(res$status, "selected")
  expect_identical(res$selected, which(b != 0))
  expect_equal(unname(res$estimates), b)
  expect_equal(unname(res$scores), abs(b))
})

test_that("glmm_pen reads non-convergence from the returned fit", {
  # Needs no glmmPen fit. The message is the one glmmPen 1.5.4.8's fit_dat()
  # stores in the fit when its EM loop ends without convergence.
  msg <- paste("glmmPen algorithm did not converge within maxit_EM",
    "iterations, consider increasing maxitEM or nMC_max in optimControl()")
  expect_false(.fs_glmm_pen_converged(list(optinfo = list(warnings = msg))))
  expect_true(.fs_glmm_pen_converged(list(optinfo = list(warnings = NULL))))
})

test_that("glmm_pen builds its formula with and without random slopes", {
  # Needs no glmmPen fit, so it runs where the fitting tests skip.
  f0 <- .fs_glmm_pen_formula(gp_sim()$problem)
  expect_identical(deparse(f0), "v0 ~ v1 + v2 + v3 + v4 + (1 | g)")
  f1 <- .fs_glmm_pen_formula(gp_sim(slope = 1L)$problem)
  expect_identical(deparse(f1), "v0 ~ v1 + v2 + v3 + v4 + (1 + v1 | g)")
})

test_that("glmm_pen validates each tuning argument", {
  sim <- gp_sim()
  m <- .fs_method_glmm_pen()
  expect_error(fs_select(sim$problem, m, penalty = "ridge"), "`penalty`")
  expect_error(fs_select(sim$problem, m, nlambda = 1L), "`nlambda`")
  expect_error(fs_select(sim$problem, m, nlambda = 2.5), "`nlambda`")
  expect_error(fs_select(sim$problem, m, sampler = "gibbs"), "`sampler`")
})

test_that("glmm_pen fits each declared family", {
  skip_if_not_installed("glmmPen")
  skip_on_cran()
  skip_if_no_shared_memory()
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- gp_sim(family = fam, n = 120L)
    res <- fs_select(sim$problem, .fs_method_glmm_pen(), seed = 7L,
      nlambda = 3L)
    expect_identical(res$status, "selected", label = fam)
    expect_length(res$estimates, 4L)
    expect_true(all(res$estimates[-res$selected] == 0), label = fam)
  }
})

test_that("glmm_pen fits each declared random structure", {
  skip_if_not_installed("glmmPen")
  skip_on_cran()
  skip_if_no_shared_memory()
  m <- .fs_method_glmm_pen()
  grouped <- fs_select(gp_sim()$problem, m, seed = 7L, nlambda = 3L)
  expect_identical(grouped$status, "selected")
  slopes <- fs_select(gp_sim(slope = 1L)$problem, m, seed = 7L, nlambda = 3L)
  expect_identical(slopes$status, "selected")
})

test_that("glmm_pen declines the relationship matrix it does not carry", {
  skip_if_not_installed("glmmPen")
  sim <- gp_sim(n_groups = 0L, relmat = "linear")
  res <- fs_select(sim$problem, .fs_method_glmm_pen())
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
  both <- gp_sim(relmat = "linear")
  res2 <- fs_select(both$problem, .fs_method_glmm_pen())
  expect_identical(res2$reason_code, "selection_method_route_unavailable")
})

test_that("glmm_pen declares what it fits", {
  m <- .fs_method_glmm_pen()
  expect_identical(m$route, "native")
  expect_identical(m$carries, c("groups", "slopes"))
  expect_identical(m$families, c("gaussian", "binomial", "poisson"))
})

test_that("glmm_pen declines a problem with no groups", {
  skip_if_not_installed("glmmPen")
  sim <- gp_sim(n_groups = 0L)
  expect_identical(.fs_method_glmm_pen()$requires, "groups")
  res <- fs_select(sim$problem, .fs_method_glmm_pen())
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_structure_absent")
})
