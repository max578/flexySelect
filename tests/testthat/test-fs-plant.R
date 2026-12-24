# The causal arm's M1: a planted treatment effect, a dose curve, a joint
# yield and protein outcome, the reference estimators and the Monte Carlo
# performance table. Acceptance as in plan v0.2 section 3: an estimate
# passes within 3 Monte Carlo SEs of its target.

# Predictors drawn from a seed outside every replicate seed below, so no
# replicate's noise repeats a column of x.
plant_x <- function(n = 200L, p = 3L) {
  withr::with_seed(90001L, matrix(stats::rnorm(n * p), ncol = p))
}

test_that("the dose shapes take their closed-form values", {
  u <- c(0, 0.25, 0.5, 0.6, 1)
  expect_equal(.fs_dose_shape(u, "rise"), u)
  expect_equal(.fs_dose_shape(u, "plateau"),
    c(0, (1 - exp(-1.25)) / (1 - exp(-5)), (1 - exp(-2.5)) / (1 - exp(-5)),
      (1 - exp(-3)) / (1 - exp(-5)), 1))
  # 1 - ((u - 0.6) / 0.6)^2 at 0, 0.25, 0.5, 0.6, 1, written out by hand.
  expect_equal(.fs_dose_shape(u, "optimum"),
    c(0, 1 - (0.35 / 0.6)^2, 1 - (0.1 / 0.6)^2, 1, 1 - (0.4 / 0.6)^2))
  expect_equal(.fs_dose_shape(u, "none"), rep(0, 5L))
})

test_that("the planted contrasts are the shape at each dose times the effect", {
  x <- plant_x()
  dose <- rep(c(0, 40, 80, 120, 160), each = 40L)
  sim <- fs_plant(x, dose, effect = c(yield = 0.5, protein = 0.3),
    shape = c("optimum", "plateau"), rho = -0.4, seed = 1L)
  ct <- sim$truth$causal$contrast
  expect_identical(ct$level, rep(c("40", "80", "120", "160"), 2L))
  expect_equal(ct$truth[ct$outcome == "yield"],
    0.5 * (1 - ((c(0.25, 0.5, 0.75, 1) - 0.6) / 0.6)^2))
  expect_equal(ct$truth[ct$outcome == "protein"],
    0.3 * (1 - exp(-5 * c(0.25, 0.5, 0.75, 1))) / (1 - exp(-5)))
  expect_identical(colnames(sim$truth$causal$y), c("yield", "protein"))
  expect_identical(sim$problem$y, unname(sim$truth$causal$y[, "yield"]))
  expect_identical(sim$truth$causal$treatment, dose)
  expect_identical(sim$truth$support, integer(0L))
  expect_true(all(sim$truth$beta == 0))
})

test_that("a two-valued treatment plants a shift and is never redrawn", {
  x <- plant_x()
  trt <- factor(rep(c("ctl", "trt"), 100L))
  sim <- fs_plant(x, trt, effect = 0.4, seed = 2L)
  expect_identical(sim$truth$causal$treatment, trt)
  expect_identical(sim$truth$causal$contrast$truth, 0.4)
  expect_identical(sim$truth$causal$contrast$level, "trt")
  expect_identical(unname(sim$problem$x), x)
  again <- fs_plant(x, trt, effect = 0.4, seed = 2L)
  expect_identical(again$problem$y, sim$problem$y)
})

test_that("fs_plant() puts the caller's random-number state back", {
  x <- plant_x()
  set.seed(5L)
  before <- .Random.seed
  fs_plant(x, rep(0:1, 100L), effect = 0.2, seed = 3L)
  expect_identical(.Random.seed, before)
})

test_that("the planted effect is recovered at 0, 0.2 and 0.5 (3-MCSE rule)", {
  x <- plant_x()
  trt <- rep(c("a", "b"), 100L)
  for (eff in c(0, 0.2, 0.5)) {
    sims <- lapply(seq_len(500L), function(s) {
      fs_plant(x, trt, effect = eff, seed = s)
    })
    a <- fs_effect_ademp(fs_effect(sims, adjust = "all"))
    expect_identical(a$truth, eff)
    expect_lt(abs(a$bias), 3 * a$bias_mcse)
    expect_lt(abs(a$coverage - 0.95), 3 * sqrt(0.95 * 0.05 / 500))
  }
})

test_that("at zero effect the rejection rate is within 0.035-0.065 (lm)", {
  skip_on_cran()
  x <- plant_x(n = 100L, p = 2L)
  trt <- rep(c("a", "b"), 50L)
  sims <- lapply(seq_len(2000L), function(s) {
    fs_plant(x, trt, effect = 0, seed = s)
  })
  a <- fs_effect_ademp(fs_effect(sims))
  expect_gte(a$rejection, 0.035)
  expect_lte(a$rejection, 0.065)
})

test_that("at zero effect the rejection rate is within 0.035-0.065 (lmer)", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  x <- plant_x(n = 120L, p = 1L)
  trt <- rep(c("a", "b"), 60L)
  grp <- factor(rep(seq_len(20L), each = 6L))
  sims <- lapply(seq_len(2000L), function(s) {
    fs_plant(x, trt, effect = 0, groups = grp, r2_group = 0.3, seed = s)
  })
  est <- suppressMessages(fs_effect(sims))
  expect_identical(unique(est$estimator), "lmer")
  a <- fs_effect_ademp(est)
  expect_gte(a$rejection, 0.035)
  expect_lte(a$rejection, 0.065)
})

test_that("every dose shape is recovered at every level (3-MCSE rule)", {
  x <- plant_x()
  dose <- rep(c(0, 40, 80, 120, 160), each = 40L)
  for (sh in c("rise", "plateau", "optimum", "none")) {
    sims <- lapply(seq_len(300L), function(s) {
      fs_plant(x, dose, effect = 0.5, shape = sh, seed = s)
    })
    a <- fs_effect_ademp(fs_effect(sims))
    expect_equal(nrow(a), 4L)
    expect_true(all(abs(a$bias) < 3 * a$bias_mcse), info = sh)
  }
})

test_that("a model given the shape's true basis recovers the effect", {
  x <- plant_x()
  dose <- rep(c(0, 40, 80, 120, 160), each = 40L)
  u <- dose / 160
  for (sh in c("rise", "plateau", "optimum")) {
    b <- vapply(seq_len(300L), function(s) {
      sim <- fs_plant(x, dose, effect = 0.5, shape = sh, seed = s)
      unname(stats::coef(stats::lm(sim$problem$y ~ .fs_dose_shape(u, sh)))[2L])
    }, numeric(1L))
    expect_lt(abs(mean(b) - 0.5), 3 * stats::sd(b) / sqrt(300), label = sh)
  }
})

test_that("joint yield and protein: the residual correlation is recovered", {
  x <- plant_x()
  dose <- rep(c(0, 40, 80, 120, 160), each = 40L)
  for (rho in c(-0.4, 0.6)) {
    sims <- lapply(seq_len(400L), function(s) {
      fs_plant(x, dose, effect = c(yield = 0.5, protein = 0.3),
        shape = c("optimum", "rise"), rho = rho, seed = s)
    })
    est <- fs_effect(sims)
    rc <- attr(est, "resid_cor")
    expect_identical(nrow(rc), 400L)
    a <- fs_effect_ademp(est)
    r <- a[a$level == "residual correlation", ]
    expect_identical(r$truth, rho)
    expect_lt(abs(r$bias), 3 * r$bias_mcse)
  }
})

test_that("on an MCAR complete-case set, imputed and complete-case effects agree", {
  x <- plant_x(n = 200L, p = 2L)
  trt <- rep(c("a", "b"), 100L)
  complete <- withr::with_seed(90002L, stats::runif(200L) > 0.2)
  cd <- structure(list(x = x, complete = complete, treatment = trt,
    groups = NULL), class = "fs_clone_data")
  sims <- lapply(seq_len(400L), function(s) {
    fs_plant(cd, effect = 0.3, seed = s)
  })
  all_rows <- fs_effect(sims, adjust = "all")
  cc <- fs_effect(sims, adjust = "all", rows = "complete")
  expect_identical(unique(cc$n), sum(complete))
  expect_identical(unique(cc$rows), "complete")
  d <- all_rows$estimate - cc$estimate
  expect_lt(abs(mean(d)), 3 * stats::sd(d) / sqrt(length(d)))
  a <- fs_effect_ademp(rbind(all_rows, cc))
  expect_identical(a$rows, c("all", "complete"))
  expect_true(all(abs(a$bias) < 3 * a$bias_mcse))
})

test_that("the Monte Carlo SEs follow Morris et al. (2019) Table 6", {
  # Four replicates with hand-computed values; truth 1.
  e <- data.frame(outcome = "y", level = "b", adjust = "none", rows = "all",
    truth = 1, estimate = c(0.5, 1, 1.5, 2), lower = c(0, 0.2, 1.1, 0.8),
    upper = c(0.9, 1.8, 1.9, 2.8), p_global = c(0.2, 0.01, 0.03, 0.5))
  a <- fs_effect_ademp(e)
  # mean 1.25, deviations -0.75 -0.25 0.25 0.75, sum of squares 1.25.
  expect_equal(a$bias, 0.25)
  expect_equal(a$bias_mcse, sqrt(1.25 / (4 * 3)))
  expect_equal(a$emp_se, sqrt(1.25 / 3))
  expect_equal(a$emp_se_mcse, sqrt(1.25 / 3) / sqrt(6))
  # squared errors 0.25 0 0.25 1, MSE 0.375.
  expect_equal(a$mse, 0.375)
  expect_equal(a$mse_mcse,
    sqrt(sum((c(0.25, 0, 0.25, 1) - 0.375)^2) / 12))
  # Intervals 2 and 4 contain 1; tests 2 and 3 reject.
  expect_equal(a$coverage, 0.5)
  expect_equal(a$coverage_mcse, sqrt(0.25 / 4))
  expect_equal(a$rejection, 0.5)
  # MSE 0.375 is under twice its SE (0.433), so the RMSE SE is withheld.
  expect_equal(a$rmse, sqrt(0.375))
  expect_true(is.na(a$rmse_mcse))
})

test_that("the RMSE SE is the delta-method value where the MSE is clear of 0", {
  # Truth 0: squared errors 1, 1, 1, 1.44, MSE 1.11, SE 0.11.
  e <- data.frame(outcome = "y", level = "b", adjust = "none", rows = "all",
    truth = 0, estimate = c(1, 1, 1, 1.2), lower = -1, upper = 2,
    p_global = 0.5)
  a <- fs_effect_ademp(e)
  expect_equal(a$mse_mcse, 0.11)
  expect_equal(a$rmse, sqrt(1.11))
  expect_equal(a$rmse_mcse, 0.11 / (2 * sqrt(1.11)))
  # Every estimate on the truth: MSE 0 and no SE to divide by.
  e$estimate <- 0
  a <- fs_effect_ademp(e)
  expect_equal(a$rmse, 0)
  expect_true(is.na(a$rmse_mcse))
})

test_that("the RMSE SE matches the spread of the RMSE over repeated cells", {
  skip_on_cran()
  # Oracle: the SD of the RMSE across 500 independent cells of 200
  # least-squares replicates, against the median reported SE. Tolerance set
  # before the first run: within 10% (the SD of 500 draws has a relative SE
  # of about 1 / sqrt(2 * 499), 3.2%). The biased cell is the one that
  # tells this SE from EmpSE / sqrt(2(n - 1)), which agrees with it at no bias.
  n_obs <- 60L
  for (bias in c(0, 0.25)) {
    set.seed(20261128)
    X <- cbind(1, rep(0:1, each = n_obs / 2L), stats::rnorm(n_obs))
    truth <- 0.5
    true_rmse <- sqrt(solve(crossprod(X))[2L, 2L] + bias^2)
    cells <- vapply(seq_len(500L), function(i) {
      est <- vapply(seq_len(200L), function(j) {
        y <- drop(X %*% c(1, truth, 0.3)) + stats::rnorm(n_obs)
        stats::.lm.fit(X, y)$coefficients[2L]
      }, numeric(1))
      a <- fs_effect_ademp(data.frame(outcome = "y", level = "b",
        adjust = "none", rows = "all", truth = truth - bias, estimate = est,
        lower = -Inf, upper = Inf, p_global = 1))
      c(a$rmse, a$rmse_mcse)
    }, numeric(2))
    sd_rmse <- stats::sd(cells[1L, ])
    expect_false(anyNA(cells[2L, ]))
    expect_lt(abs(stats::median(cells[2L, ]) / sd_rmse - 1), 0.10)
    # Jensen bias of the square root is about -RMSE / (4 * 200) at no bias,
    # well inside the Monte Carlo error of the mean RMSE.
    expect_lt(abs(mean(cells[1L, ]) - true_rmse), 3 * sd_rmse / sqrt(500))
  }
})

test_that("adjusting for selected columns fits those columns", {
  x <- plant_x()
  trt <- rep(c("a", "b"), 100L)
  sims <- lapply(1:2, function(s) fs_plant(x, trt, effect = 0.2, seed = s))
  by_index <- fs_effect(sims, "selected", selections = list(2L, integer(0)))
  by_name <- fs_effect(sims, "selected", selections = list("x2", NULL))
  expect_identical(by_index$estimate, by_name$estimate)
  ref <- stats::lm(sims[[1L]]$problem$y ~ factor(trt) + x[, 2L])
  expect_equal(by_index$estimate[1L], unname(stats::coef(ref)[2L]))
  expect_error(fs_effect(sims, "selected", selections = list(9L, 1L)),
    "outside")
  expect_error(fs_effect(sims, "selected"), "selections")
})

test_that("an fs_sim from fs_plant() runs through fs_select() and fs_score()", {
  x <- plant_x()
  sim <- fs_plant(x, rep(c("a", "b"), 100L), effect = 0.3, seed = 4L)
  expect_s3_class(sim, "fs_sim")
  sel <- fs_select(sim$problem, "forward_stepwise", seed = 1L)
  # No column of x is true here, so every selected one is false.
  tab <- fs_score(sim, 2:3)$table
  expect_identical(c(tab$n_selected, tab$tp, tab$fp, tab$fn),
    c(2L, 0L, 2L, 0L))
  expect_equal(tab$fdp, 1)
  picked <- fs_score(sim, sel$selected)$table
  expect_identical(picked$fp, length(sel$selected))
})

test_that("fs_plant() declines what it cannot plant, with typed reasons", {
  expect_reason <- function(expr, code) {
    err <- tryCatch(expr, error = identity)
    expect_s3_class(err, "error")
    expect_identical(err$reason_code, code)
  }
  x <- plant_x()
  levels_code <- "causal_treatment_levels_unsupported"
  grid_code <- "causal_effect_grid_invalid"
  three <- factor(rep(c("a", "b", "c"), length.out = 200L))
  expect_reason(fs_plant(x, three, effect = 0.2, seed = 1L), levels_code)
  expect_reason(fs_plant(x, rep(1, 200L), effect = 0.2, seed = 1L),
    levels_code)
  two <- rep(c("a", "b"), 100L)
  expect_reason(fs_plant(x, two, effect = 0.2, shape = "optimum", seed = 1L),
    grid_code)
  expect_reason(fs_plant(x, two, effect = 0.2, rho = 0.3, seed = 1L),
    grid_code)
  expect_reason(fs_plant(x, two, effect = c(0.1, 0.2, 0.3), seed = 1L),
    grid_code)
  expect_reason(fs_plant(x, two, effect = NA_real_, seed = 1L), grid_code)
  expect_reason(fs_plant(x, two, effect = 0.2, r2_group = 1, seed = 1L),
    grid_code)
  expect_error(fs_plant(x, two, effect = 0.2), "seed")
  expect_error(fs_plant(x, two[-1L], effect = 0.2, seed = 1L), "treatment")
})

test_that("a masque null clone plants through fs_from_clone()", {
  skip_if_not_installed("agridat")
  skip_if_not(requireNamespace("masque", quietly = TRUE) &&
    utils::packageVersion("masque") >= "0.18.0")
  d <- agridat::besag.met
  d$row <- as.numeric(d$row)
  d$col <- as.numeric(d$col)
  d$row[c(5L, 9L)] <- NA
  d$dose <- rep(c(0, 40, 80, 120), length.out = nrow(d))
  roles <- masque::propose_roles(d, mode = "null")
  roles <- masque::set_role(roles, c("row", "col"), role = "covariate")
  roles <- masque::set_role(roles, "dose", role = "design", action = "keep")
  clone <- suppressMessages(masque::mask(d, roles, mode = "null", seed = 11L,
    quiet = TRUE))
  cd <- suppressWarnings(fs_from_clone(clone, "dose", groups = "county",
    covariates = c("row", "col")))
  expect_identical(cd$treatment, d$dose)
  sim <- fs_plant(cd, effect = 0.4, shape = "plateau", r2_group = 0.2,
    seed = 1L)
  expect_identical(sim$truth$causal$complete, cd$complete)
  expect_identical(sim$problem$groups, cd$groups)
  est <- suppressMessages(fs_effect(sim, adjust = "all", rows = "complete"))
  expect_identical(est$level, c("40", "80", "120"))
  expect_identical(unique(est$n), sum(cd$complete))
})
