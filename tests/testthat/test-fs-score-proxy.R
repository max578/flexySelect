# Scoring a selection when a hidden confounder was planted: the causal rule
# (a proxy is a false positive), the predictive rule (U is one more true
# predictor, found through any proxy) and the excluded rule (proxies out of
# every count). Counts are checked on hand-built truths.

proxy_sim <- function(shapes = NULL) {
  set.seed(1L)
  x <- matrix(stats::rnorm(50L * 8L), 50L, 8L)
  colnames(x) <- paste0("x", 1:8)
  beta <- c(1, 1, 0, 0, 0, 0, 0, 0)
  problem <- fs_problem(drop(x %*% beta) + stats::rnorm(50L), x)
  truth <- .new_fs_truth(
    support = 1:2, beta = beta, intercept = 0,
    variance = c(fixed = 1, confounder = 0.5, residual = 1),
    spec = list(predictors = "user"),
    shapes = shapes %||% .fs_empty_shapes(),
    confounder = list(u = stats::rnorm(50L), coef = 0.7, proxies = c(5L, 6L),
      confounded = 1L, bias = numeric(8L), cor = numeric(8L))
  )
  .new_fs_sim(problem, truth)
}

row_of <- function(sc, rule, def = "exact") {
  sc$table[sc$table$proxy_rule == rule & sc$table$truth_def == def, ]
}

test_that("a proxy selected alone: false under causal, U found under predictive", {
  sc <- fs_score(proxy_sim(), c(1L, 5L), truth_def = "exact",
    proxy_rule = c("causal", "predictive", "excluded"))
  ca <- row_of(sc, "causal")
  expect_identical(c(ca$tp, ca$fp, ca$fn), c(1L, 1L, 1L))
  expect_equal(ca$tpr, 0.5)
  pr <- row_of(sc, "predictive")
  expect_identical(c(pr$tp, pr$fp, pr$fn), c(2L, 0L, 1L))
  expect_equal(pr$tpr, 2 / 3)
  expect_true(is.na(pr$mcc))
  ex <- row_of(sc, "excluded")
  expect_identical(c(ex$n_selected, ex$tp, ex$fp, ex$fn), c(1L, 1L, 0L, 1L))
  expect_equal(unique(sc$table$proxy_rate), 0.5)
})

test_that("both proxies and the confounded column selected", {
  sc <- fs_score(proxy_sim(), c(1L, 5L, 6L), truth_def = "exact",
    proxy_rule = c("causal", "predictive"))
  ca <- row_of(sc, "causal")
  expect_identical(c(ca$tp, ca$fp), c(1L, 2L))
  expect_equal(ca$fdp, 2 / 3)
  pr <- row_of(sc, "predictive")
  # Two proxies find one U: both are true positives, U is found once.
  expect_identical(c(pr$tp, pr$fp, pr$fn), c(3L, 0L, 1L))
  expect_equal(pr$tpr, 2 / 3)
  expect_equal(unique(sc$table$proxy_rate), 2 / 3)
})

test_that("nothing selected", {
  sc <- fs_score(proxy_sim(), integer(0L), truth_def = "exact")
  expect_setequal(sc$table$proxy_rule, c("causal", "predictive"))
  expect_true(all(sc$table$n_selected == 0L))
  expect_equal(row_of(sc, "predictive")$fn, 3L)
  expect_equal(unique(sc$table$proxy_rate), 0)
})

test_that("the summary keeps one block per definition and rule", {
  sc <- fs_score(list(proxy_sim(), proxy_sim()), list(1L, c(1L, 5L)),
    truth_def = c("exact", "window"))
  keys <- unique(sc$summary[, c("truth_def", "proxy_rule")])
  expect_identical(nrow(keys), 4L)
  tpr <- sc$summary[sc$summary$metric == "tpr" &
    sc$summary$truth_def == "exact", ]
  expect_equal(tpr$mean[tpr$proxy_rule == "causal"], 0.5)
  expect_equal(tpr$mean[tpr$proxy_rule == "predictive"], 0.5)
})

test_that("without a confounder the table has no proxy columns", {
  sim <- fs_design(n = 100L, p = 10L, n_true = 2L, r2 = 0.5, seed = 1L)
  sc <- fs_score(sim, sim$truth$support)
  expect_false(any(c("proxy_rule", "proxy_rate") %in% names(sc$table)))
  expect_false("proxy_rule" %in% names(sc$summary))
})

test_that("nonlinear_tpr counts shaped columns, and l2_error skips them", {
  shapes <- data.frame(j = 2L, shape = "quadratic", cut = 0, width = NA_real_,
    centre = 1, scale = 1, coef = 0.5)
  sim <- proxy_sim(shapes)
  sim$truth$beta[2L] <- NA_real_
  est <- c(0.8, 0.3, rep(0, 6L))
  sc <- fs_score(sim, 1L, estimates = est, truth_def = "exact",
    proxy_rule = "causal")
  expect_equal(sc$table$nonlinear_tpr, 0)
  expect_equal(sc$table$l2_error, (0.8 - 1)^2)
  sc2 <- fs_score(sim, c(1L, 2L), truth_def = "exact", proxy_rule = "causal")
  expect_equal(sc2$table$nonlinear_tpr, 1)
})

test_that("a bad proxy_rule stops", {
  expect_error(fs_score(proxy_sim(), 1L, proxy_rule = "loose"), "`proxy_rule`")
  expect_error(fs_score(proxy_sim(), 1L, proxy_rule = character(0L)),
    "`proxy_rule`")
})
