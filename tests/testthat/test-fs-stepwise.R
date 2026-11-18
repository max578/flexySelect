# Forward stepwise selection by an information criterion, checked against
# stats::step() on a glm() fitted from the intercept-only model.

step_oracle <- function(problem, k) {
  dat <- data.frame(y = problem$y, problem$x)
  null <- stats::glm(y ~ 1, family = problem$family, data = dat)
  upper <- stats::reformulate(colnames(problem$x))
  fit <- stats::step(null, scope = list(lower = ~1, upper = upper),
    direction = "forward", k = k, trace = 0)
  entered <- sub("^\\+ ", "", as.character(fit$anova$Step[-1L]))
  match(entered, colnames(problem$x))
}

test_that("forward stepwise matches stats::step() under AIC and BIC", {
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- fs_design(n = 150L, p = 12L, n_true = 3L, r2 = 0.5, family = fam,
      seed = 7L)
    for (crit in c("AIC", "BIC")) {
      k <- if (crit == "AIC") 2 else log(150)
      entered <- step_oracle(sim$problem, k)
      res <- fs_select(sim$problem, "forward_stepwise", criterion = crit)
      lab <- paste(fam, crit)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$selected, sort(entered), label = lab)
      order_seen <- order(res$scores, decreasing = TRUE)[seq_along(entered)]
      expect_identical(order_seen, entered, label = lab)
      expect_true(all(res$scores[-entered] == 0), label = lab)
      expect_identical(res$score_type, "ranking", label = lab)
    }
  }
})

test_that("BIC selects no more columns than AIC", {
  sim <- fs_design(n = 200L, p = 20L, n_true = 3L, r2 = 0.4, seed = 2L)
  aic <- fs_select(sim$problem, "forward_stepwise", criterion = "AIC")
  bic <- fs_select(sim$problem, "forward_stepwise", criterion = "BIC")
  expect_lte(length(bic$selected), length(aic$selected))
})

test_that("forward stepwise finds strong signal", {
  sim <- fs_design(n = 400L, p = 30L, n_true = 4L, r2 = 0.8, seed = 4L)
  res <- fs_select(sim$problem, "forward_stepwise", criterion = "BIC")
  expect_true(all(sim$truth$support %in% res$selected))
})

test_that("forward stepwise stops short of saturation when p exceeds n", {
  sim <- fs_design(n = 30L, p = 60L, n_true = 3L, r2 = 0.7, seed = 5L)
  res <- fs_select(sim$problem, "forward_stepwise")
  expect_identical(res$status, "selected")
  expect_lte(length(res$selected), 30L - 2L)
})

test_that("forward stepwise declines negbin and checks its criterion", {
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, family = "negbin",
    seed = 1L)
  res <- fs_select(sim$problem, "forward_stepwise")
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_family_unsupported")
  gauss <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  expect_error(fs_select(gauss$problem, "forward_stepwise",
    criterion = "Cp"), "criterion")
})

test_that("forward stepwise is listed in the registry", {
  tab <- fs_methods()
  expect_true("forward_stepwise" %in% tab$id)
  expect_identical(tab$output[tab$id == "forward_stepwise"], "ranking")
})
