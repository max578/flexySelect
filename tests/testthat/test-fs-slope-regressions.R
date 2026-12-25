# SLOPE for binomial and Poisson responses: tuned on the deviance, with the
# coefficients of the model that was scored, in a bounded number of passes.

slope_problem <- function(family, seed, slope, n = 300L, p = 20L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  eta <- drop(x[, 1:4] %*% rep(slope, 4L))
  y <- if (family == "binomial") {
    stats::rbinom(n, 1L, stats::plogis(eta))
  } else if (family == "poisson") {
    stats::rpois(n, exp(eta))
  } else {
    eta + stats::rnorm(n)
  }
  fs_problem(y, x, family = family)
}

test_that("slope finds moderate binomial and Poisson effects", {
  skip_if_not_installed("SLOPE")
  # Four true slopes among 20 columns, 10 data sets. The share of true
  # columns found is 1 to two decimals, standard error below 0.01.
  for (case in list(list("binomial", 0.6), list("poisson", 0.3))) {
    found <- vapply(1:10, function(s) {
      pr <- slope_problem(case[[1L]], s, case[[2L]])
      mean(1:4 %in% fs_select(pr, "slope", seed = s)$selected)
    }, numeric(1L))
    expect_gt(mean(found), 0.9, label = case[[1L]])
  }
})

test_that("slope picks the binomial penalty by the held-out deviance", {
  skip_if_not_installed("SLOPE")
  pr <- slope_problem("binomial", 1L, 0.6, n = 200L, p = 8L)
  res <- fs_select(pr, "slope", rule = "min", seed = 3L)

  # The folds cvSLOPE() draws under this seed, and the deviance of each fold
  # computed here from separate fits on the same grid of penalties.
  set.seed(3L)
  cv <- SLOPE::cvSLOPE(pr$x, pr$y, q = 0.2, n_folds = 10L,
    family = "binomial", refit = FALSE)
  alphas <- cv$summary$alpha
  set.seed(3L)
  folds <- lapply(utils::getFromNamespace("createFolds", "SLOPE")(200L, 10L, 1L)[[1L]],
    function(i) as.integer(i) + 1L)
  expect_setequal(unlist(folds), 1:200)
  deviance_at <- function(alpha) {
    mean(vapply(folds, function(out) {
      fit <- SLOPE::SLOPE(pr$x[-out, ], pr$y[-out], q = 0.2, alpha = alpha,
        family = "binomial")
      eta <- drop(cbind(1, pr$x[out, ]) %*% as.matrix(stats::coef(fit)))
      -2 * mean(pr$y[out] * eta - log1p(exp(eta)))
    }, numeric(1L)))
  }
  best <- alphas[which.min(vapply(alphas, deviance_at, numeric(1L)))]
  # the errors agree to the solver's tolerance, so the penalty may differ by
  # a grid step or two; the fitted coefficients then agree closely
  b <- as.matrix(stats::coef(SLOPE::SLOPE(pr$x, pr$y, q = 0.2, alpha = best,
    family = "binomial")))[-1L, 1L]
  expect_equal(res$estimates, unname(b), tolerance = 0.05)
})

test_that("slope returns the penalised coefficients under both rules", {
  skip_if_not_installed("SLOPE")
  pr <- slope_problem("gaussian", 2L, 0.6)
  set.seed(5L)
  sm <- SLOPE::cvSLOPE(pr$x, pr$y, q = 0.2, n_folds = 10L,
    family = "gaussian")$summary
  k <- which.min(sm$mean)
  alpha <- c(min = sm$alpha[k],
    `1se` = max(sm$alpha[sm$mean <= sm$mean[k] + sm$se[k]]))
  for (rule in names(alpha)) {
    b <- as.matrix(stats::coef(SLOPE::SLOPE(pr$x, pr$y, q = 0.2,
      alpha = alpha[[rule]], family = "gaussian")))[-1L, 1L]
    res <- fs_select(pr, "slope", rule = rule, seed = 5L)
    expect_equal(res$estimates, unname(b), label = rule)
  }
})

test_that("a Poisson slope fit is bounded, and one stopped at the bound is flagged", {
  skip_if_not_installed("SLOPE")
  # Whether the solver stalls on given counts differs between platforms, so
  # the stall is set here: the fit named in `stall` reports every pass used.
  passes <- numeric(0L)
  stall <- "none"
  asked <- function(args) {
    if (is.null(args$max_passes)) 1e6 else args$max_passes
  }
  cv_slope <- SLOPE::cvSLOPE
  slope <- SLOPE::SLOPE
  testthat::local_mocked_bindings(
    cvSLOPE = function(...) {
      passes <<- c(passes, asked(list(...)))
      cv_slope(...)
    },
    SLOPE = function(...) {
      args <- list(...)
      passes <<- c(passes, asked(args))
      fit <- slope(...)
      if (identical(stall, if (is.null(args$alpha)) "path" else "final")) {
        fit$passes[length(fit$passes)] <- asked(args)
      }
      fit
    },
    .package = "SLOPE"
  )
  pr <- slope_problem("poisson", 1L, 0.3)
  expect_identical(fs_select(pr, "slope", seed = 1L)$converged, TRUE)
  # cross-validation, the final fit and the path
  expect_length(passes, 3L)
  expect_lte(max(passes), 1e4)
  for (stall in c("path", "final")) {
    res <- fs_select(pr, "slope", seed = 1L)
    expect_identical(res$status, "selected", label = stall)
    expect_identical(res$converged, FALSE, label = stall)
  }
})
