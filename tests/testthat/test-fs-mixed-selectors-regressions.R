# The mixed-model selectors at a zero group variance, on data without signal,
# and in what they report about their fits. References are lme4 fits made
# here.

mixed_data <- function(seed, beta = sqrt(rep(0.4 / 3, 3L)), sd_g = 0,
                       sd_e = sqrt(0.6), n_g = 10L, n_per = 20L, p = 6L) {
  set.seed(seed)
  n <- n_g * n_per
  x <- matrix(stats::rnorm(n * p), n, p)
  g <- factor(rep(seq_len(n_g), each = n_per))
  eta <- drop(x[, seq_along(beta), drop = FALSE] %*% beta)
  u <- stats::rnorm(n_g, sd = sd_g)[g]
  list(x = x, g = g, y = eta + u + stats::rnorm(n, sd = sd_e))
}

mixed_ml <- function(d, cols) {
  dat <- data.frame(y = d$y, d$x, g = d$g)
  rhs <- c(names(dat)[1L + cols], "(1 | g)")
  suppressMessages(lme4::lmer(stats::reformulate(rhs, "y"), data = dat,
    REML = FALSE))
}

# Backward elimination by likelihood-ratio tests at 0.05, the random
# intercept kept and singular fits accepted
mixed_backward <- function(d) {
  keep <- seq_len(ncol(d$x))
  while (length(keep)) {
    full <- as.numeric(stats::logLik(mixed_ml(d, keep)))
    p <- vapply(keep, function(j) {
      less <- as.numeric(stats::logLik(mixed_ml(d, setdiff(keep, j))))
      stats::pchisq(2 * (full - less), 1L, lower.tail = FALSE)
    }, numeric(1L))
    if (max(p) < 0.05) break
    keep <- keep[-which.max(p)]
  }
  keep
}

test_that("buildmer_step selects when the group variance is estimated at zero", {
  skip_if_not_installed("buildmer")
  skip_if_not_installed("lme4")
  for (seed in c(5001L, 5004L, 5006L)) {
    d <- mixed_data(seed)
    expect_true(lme4::isSingular(mixed_ml(d, 1:6)), info = paste(seed))
    res <- suppressMessages(fs_select(fs_problem(d$y, d$x, groups = d$g),
      "buildmer_step"))
    expect_identical(res$selected, mixed_backward(d), info = paste(seed))
    expect_true(all(1:3 %in% res$selected), info = paste(seed))
  }
})

test_that("buildmer_step keeps a strong column whose fit has no group variance", {
  skip_if_not_installed("buildmer")
  skip_if_not_installed("lme4")
  for (seed in c(5003L, 5005L, 5032L)) {
    d <- mixed_data(seed)
    t_full <- stats::coef(summary(mixed_ml(d, 1:6)))[2:4, "t value"]
    expect_gt(min(abs(t_full)), 5)
    res <- suppressMessages(fs_select(fs_problem(d$y, d$x, groups = d$g),
      "buildmer_step"))
    expect_true(all(1:3 %in% res$selected), info = paste(seed))
    expect_identical(res$selected, mixed_backward(d), info = paste(seed))
  }
})

test_that("buildmer_step stops when the final model has lost a random slope", {
  skip_if_not_installed("buildmer")
  skip_if_not_installed("lme4")
  d <- mixed_data(3L, sd_g = 0.8)
  colnames(d$x) <- paste0("v", 1:6)
  real <- buildmer::buildmer
  # a backend that fits the grouped intercept and drops the slope
  local_mocked_bindings(buildmer = function(..., buildmerControl) {
    buildmerControl$include <- "1 + (1 | fs_g)"
    real(..., buildmerControl = buildmerControl)
  }, .package = "buildmer")
  pr <- fs_problem(d$y, d$x, groups = d$g, slopes = "v2")
  expect_error(suppressMessages(fs_select(pr, "buildmer_step")),
    "without the random")
})

test_that("glmm_lasso never returns a set with a worse BIC than the empty model", {
  skip_if_not_installed("glmmLasso")
  skip_if_not_installed("lme4")
  for (seed in 3001:3004) {
    # no column has an effect; intraclass correlation 0.2
    d <- mixed_data(seed, beta = 0, sd_g = 0.5, sd_e = 1, n_g = 20L,
      n_per = 10L, p = 8L)
    utils::capture.output(res <- fs_select(fs_problem(d$y, d$x,
      groups = d$g), "glmm_lasso", n_lambda = 15L))
    expect_lte(stats::BIC(mixed_ml(d, res$selected)),
      stats::BIC(mixed_ml(d, integer(0L))) + 1e-6)
  }
})

test_that("rpql does not send the backend's progress to the console", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  d <- mixed_data(4L, sd_g = 0.8)
  seen <- character(0L)
  withCallingHandlers(
    fs_select(fs_problem(d$y, d$x, groups = d$g), "rpql", n_lambda = 5L),
    message = function(m) {
      seen <<- c(seen, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_false(any(grepl("^Onto", seen)))
})

test_that("every failure glmmPen records counts as non-convergence", {
  # The texts glmmPen 1.5.4.8 stores in the fit's warnings
  failures <- c(
    "Error in M step: coefficient values diverged",
    "coefficient estimates contained NA values at iteration 3",
    paste("Error in model fit: random intercept variance becomes too small,",
      "model should be fit using regular generalized linear model techniques")
  )
  for (w in failures) {
    expect_false(.fs_glmm_pen_converged(list(optinfo = list(warnings = w))),
      info = w)
  }
})

test_that("a lifted method reports a null fit that did not converge", {
  skip_if_not_installed("glmmTMB")
  # Whether glmmTMB converges on hard counts differs between platforms, so
  # each of its two reports is set here on a fit that went well.
  fit_null <- glmmTMB::glmmTMB
  code <- 0L
  definite <- TRUE
  testthat::local_mocked_bindings(
    glmmTMB = function(...) {
      fit <- fit_null(...)
      fit$fit$convergence <- code
      fit$sdr$pdHess <- definite
      fit
    },
    .package = "glmmTMB"
  )
  set.seed(6L)
  n <- 150L
  x <- matrix(stats::rnorm(n * 4L), n, 4L)
  y <- stats::rnbinom(n, size = 2, mu = 3)
  lifted <- function() {
    fs_select(fs_problem(y, x, family = "negbin"), fs_lift("marginal_bh"))
  }
  # marginal_bh reports no convergence of its own
  well <- lifted()
  expect_identical(well$status, "selected")
  expect_identical(well$converged, NA)
  code <- 1L
  stopped <- lifted()
  expect_identical(stopped$status, "selected")
  expect_identical(stopped$converged, FALSE)
  code <- 0L
  definite <- FALSE
  expect_identical(lifted()$converged, FALSE)
})
