# Estimates of a planted effect: which designs give one, which selections are
# read, and how replicates are pooled. Expected values come from lm() and
# from hand sums.

effect_x <- function(n = 60L, p = 2L) {
  withr::with_seed(90011L, matrix(stats::rnorm(n * p), ncol = p,
    dimnames = list(NULL, paste0("x", seq_len(p)))))
}

test_that("performance is taken against each planted value separately", {
  est <- data.frame(outcome = "y", level = "b", adjust = "none", rows = "all",
    truth = rep(c(1, 0), each = 3L),
    estimate = c(1.1, 0.8, 1.4, 0.2, -0.1, 0.2),
    lower = -5, upper = 5, p_global = 0.5)
  a <- fs_effect_ademp(est)
  expect_identical(a$truth, c(0, 1))
  expect_identical(a$n_sim, c(3L, 3L))
  # Mean errors 0.3 / 3 and 0.3 / 3; mean squares 0.09 / 3 and 0.21 / 3.
  expect_equal(a$bias, c(0.1, 0.1))
  expect_equal(a$mse, c(0.03, 0.07))
  expect_equal(fs_effect_ademp(est[6:1, ])$bias, a$bias)
})

test_that("stacked arms each keep their residual correlation", {
  x <- effect_x()
  trt <- rep(c("a", "b"), 30L)
  sims <- lapply(1:6, function(s) {
    fs_plant(x, trt, effect = c(y = 0.5, z = 0.2), rho = -0.4, seed = s)
  })
  hand <- function(rhs) {
    vapply(sims, function(s) {
      e <- stats::residuals(stats::lm(s$truth$causal$y ~ rhs))
      stats::cor(e)[1L, 2L]
    }, numeric(1L))
  }
  by_hand <- list(none = hand(trt == "b"), all = hand(cbind(trt == "b", x)))
  arms <- list(fs_effect(sims, "none"), fs_effect(sims, "all"))
  for (stacked in list(rbind(arms[[1L]], arms[[2L]]),
                       rbind(arms[[2L]], arms[[1L]]))) {
    a <- fs_effect_ademp(stacked)
    a <- a[a$level == "residual correlation", ]
    expect_setequal(a$adjust, c("none", "all"))
    expect_identical(a$n_sim, c(6L, 6L))
    for (i in seq_len(nrow(a))) {
      r <- by_hand[[a$adjust[i]]]
      expect_equal(a$bias[i], mean(r) + 0.4)
      expect_equal(a$emp_se[i], stats::sd(r))
    }
  }
})

test_that("covariates that determine the treatment stop the estimate", {
  t01 <- rep(0:1, 30L)
  x <- cbind(effect_x(p = 1L), copy = 3 - 2 * t01)
  sim <- fs_plant(x, t01, effect = 0.5, seed = 1L)
  expect_error(fs_effect(sim, "all"), "not estimable")
  # The fit without the copy is untouched.
  ref <- stats::lm(sim$problem$y ~ t01 + x[, "x1"])
  expect_equal(fs_effect(sim, "selected", list("x1"))$estimate,
    stats::coef(ref)[["t01"]])
})

test_that("covariates that determine the treatment stop a grouped fit", {
  skip_if_not_installed("lme4")
  t01 <- rep(0:1, 30L)
  x <- cbind(effect_x(p = 1L), copy = 3 - 2 * t01)
  sim <- fs_plant(x, t01, effect = 0.5, groups = rep(1:6, each = 10L),
    r2_group = 0.2, seed = 1L)
  expect_error(suppressMessages(fs_effect(sim, "all")), "not estimable")
})

test_that("covariates collinear among themselves leave the estimate as it is", {
  # The first covariate twice: the contrast is estimable and equals the fit
  # on one copy. A third column that recodes the treatment is refused.
  t01 <- rep(0:1, 30L)
  x <- effect_x()
  x <- cbind(x, twice = 2 * x[, "x1"], recode = 1 - t01)
  sim <- fs_plant(x, t01, effect = 0.5, seed = 1L)
  ref <- stats::lm(sim$problem$y ~ t01 + x[, "x1"])
  expect_equal(fs_effect(sim, "selected", list(c("x1", "twice")))$estimate,
    stats::coef(ref)[["t01"]])
  expect_error(fs_effect(sim, "selected", list(c("x1", "recode"))),
    "not estimable")
})

test_that("a fit with no residual degrees of freedom is refused", {
  n <- 40L
  x <- effect_x(n, 60L)
  wide <- fs_plant(x, rep(0:1, 20L), effect = 0.5, seed = 1L)
  expect_error(fs_effect(wide, "all"), "no residual degrees of freedom")
  dose <- withr::with_seed(90012L, stats::rnorm(n))
  every <- fs_plant(x[, 1:2], dose, effect = 0.5, seed = 1L)
  expect_error(fs_effect(every, "none"), "no residual degrees of freedom")
})

test_that("the result of fs_select() is read, and a declined one refused", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_1", n = 100L, seed = 1L)
  declined <- fs_select(sim$problem, "marginal_bh")
  expect_identical(declined$status, "declined")
  expect_error(fs_effect(sim, "selected", list(declined)),
    "`marginal_bh` made no selection", fixed = TRUE)
  open <- fs_plant(regime = "cinelli_1", n = 100L, seed = 1L, protect = FALSE)
  made <- fs_select(open$problem, "marginal_bh")
  expect_identical(made$selected, 1L)
  ref <- stats::lm(open$problem$y ~ open$truth$causal$treatment +
    open$problem$x)
  for (sel in list(list(made), made)) {
    expect_equal(fs_effect(open, "selected", sel)$estimate,
      unname(stats::coef(ref)[2L]))
  }
})

test_that("a logical selection is read as fs_score() reads it", {
  t01 <- rep(0:1, 30L)
  x <- effect_x()
  sim <- fs_plant(x, t01, effect = 0.5, seed = 1L)
  ref <- stats::lm(sim$problem$y ~ t01 + x[, 2L])
  expect_equal(fs_effect(sim, "selected", list(c(FALSE, TRUE)))$estimate,
    stats::coef(ref)[["t01"]])
  expect_error(fs_effect(sim, "selected", list(TRUE)), "one value per column")
})

test_that("arms that differ in the planted effect count each simulation once", {
  x <- effect_x()
  trt <- rep(c("a", "b"), 30L)
  arm <- function(b) {
    fs_effect(lapply(1:12, function(s) {
      fs_plant(x, trt, effect = c(y = b, z = 0.2), rho = 0.4, seed = s)
    }), "none")
  }
  arms <- list(arm(0), arm(0.5))
  cor_rows <- function(e) {
    a <- fs_effect_ademp(e)
    a[a$level == "residual correlation", ]
  }
  both <- cor_rows(rbind(arms[[1L]], arms[[2L]]))
  expect_identical(both$n_sim, c(12L, 12L))
  # The residuals do not depend on the planted effect.
  alone <- cor_rows(arms[[1L]])
  expect_equal(both$bias, rep(alone$bias, 2L))
  expect_equal(both$bias_mcse, rep(alone$bias_mcse, 2L))
})
