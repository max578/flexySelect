# fs_score(): empty and full selections, columns left out of scoring,
# proxies, results that hold no selection, and the role summary. Expected
# values are counted by hand or computed from the counts in the test.

# Support 1:4 of 20 independent columns.
score_sim <- function(seed = 1L) {
  fs_design(n = 100L, p = 20L, n_true = 4L, support = "first", r2 = 0.5,
    seed = seed)
}

# Two true columns, and two proxies of a hidden confounder of which the
# first is a near copy of true column 1.
score_proxy_sim <- function(shapes = NULL) {
  x <- withr::with_seed(5L, matrix(stats::rnorm(400L), 50L, 8L))
  x[, 5L] <- x[, 1L] + 0.1 * x[, 5L]
  colnames(x) <- paste0("x", 1:8)
  beta <- c(1, 1, 0, 0, 0, 0, 0, 0)
  truth <- .new_fs_truth(support = 1:2, beta = beta, intercept = 0,
    variance = c(fixed = 1, confounder = 0.5, residual = 1),
    spec = list(predictors = "user"), shapes = shapes,
    confounder = list(u = rowSums(x[, 5:6]), coef = 0.7,
      proxies = c(5L, 6L), confounded = 1L, bias = numeric(8L),
      cor = numeric(8L)))
  .new_fs_sim(fs_problem(drop(x %*% beta), x), truth)
}

f1_from_counts <- function(tab) {
  2 * tab$tp / (2 * tab$tp + tab$fp + tab$fn)
}

test_that("F1 is 0 when nothing is selected and true predictors exist", {
  sims <- lapply(1:10, score_sim)
  selected <- c(rep(list(integer(0L)), 8L), list(1:4, 1:4))
  sc <- fs_score(sims, selected, truth_def = c("exact", "window"))
  exact <- sc$table[sc$table$truth_def == "exact", ]
  expect_equal(exact$f1, f1_from_counts(exact))
  f1 <- sc$summary[sc$summary$metric == "f1", ]
  # Two exact selections in ten replicates.
  expect_equal(f1$mean, c(0.2, 0.2))
  expect_identical(f1$n, c(10L, 10L))
})

test_that("the Matthews correlation of an empty or a full selection is 0", {
  sims <- lapply(1:3, score_sim)
  sc <- fs_score(sims, list(integer(0L), 1:20, 1:4), truth_def = "exact")
  expect_equal(sc$table$mcc, c(0, 0, 1))
  # With a single class of column the correlation has no value.
  none <- fs_design(n = 50L, p = 5L, n_true = 0L, r2 = 0, seed = 1L)
  every <- fs_design(n = 50L, p = 5L, n_true = 5L, r2 = 0.5, seed = 1L)
  expect_true(is.na(fs_score(none, integer(0L))$table$mcc))
  expect_true(is.na(fs_score(none, integer(0L))$table$f1))
  expect_true(is.na(fs_score(every, 1:5)$table$mcc))
})

test_that("false discoveries are missing when no column can be false", {
  sim <- fs_design(n = 60L, p = 30L, n_true = 3L, support = "first",
    tail = 0.5, r2 = 0.5, seed = 2L)
  tab <- fs_score(sim, 1:30)$table
  expect_true(all(is.na(tab[c("fdp", "precision", "f1", "mcc")])))
  expect_equal(tab$tpr, 1)
})

test_that("under the causal rule a selected proxy is never a true positive", {
  sim <- score_proxy_sim()
  # The proxy lies in the neighbourhood of true column 1.
  expect_gt(abs(stats::cor(sim$problem$x[, 1L], sim$problem$x[, 5L])), 0.9)
  sc <- fs_score(sim, 5L, truth_def = "correlation",
    proxy_rule = c("causal", "predictive"))
  causal <- sc$table[sc$table$proxy_rule == "causal", ]
  expect_identical(c(causal$tp, causal$fp, causal$fn), c(0L, 1L, 2L))
  expect_equal(c(causal$tpr, causal$fdp), c(0, 1))
  predictive <- sc$table[sc$table$proxy_rule == "predictive", ]
  expect_identical(predictive$tp, 1L)
})

test_that("a proxy finds a shaped column under the predictive rule only", {
  shapes <- data.frame(j = 1L, shape = "quadratic", cut = 0, width = NA_real_,
    centre = 1, scale = 1, coef = 0.5)
  sim <- score_proxy_sim(shapes)
  tab <- fs_score(sim, 5L, truth_def = "correlation",
    proxy_rule = c("causal", "predictive", "excluded"))$table
  expect_equal(tab$nonlinear_tpr, c(0, 1, 0))
})

test_that("a result that holds no selection is refused, not scored as empty", {
  sim <- fs_design(n = 80L, p = 6L, n_true = 2L, r2 = 0.3, n_groups = 8L,
    r2_group = 0.1, slope = 1L, r2_slope = 0.1, seed = 3L)
  res <- fs_select(sim$problem, "marginal_bh", seed = 1L)
  expect_identical(res$status, "declined")
  expect_error(fs_score(sim, res),
    "`selected` holds a result with status \"declined\"")
  plain <- score_sim()
  ok <- fs_select(plain$problem, "marginal_bh", seed = 1L)
  expect_identical(fs_score(plain, ok), fs_score(plain, ok$selected))
  expect_identical(fs_score(list(plain, plain), list(ok, 1:2)),
    fs_score(list(plain, plain), list(ok$selected, 1:2)))
  ok$status <- "error"
  expect_error(fs_score(list(plain, plain), list(1:2, ok)),
    "status \"error\" for replicate 2")
})

test_that("a definition named twice is scored once", {
  sims <- lapply(1:4, score_sim)
  selected <- list(1:4, 1:3, 1:2, 1L)
  expect_identical(
    fs_score(sims, selected, truth_def = c("exact", "exact")),
    fs_score(sims, selected, truth_def = "exact"))
})

test_that("no selected pair is a pair selection of size zero", {
  sim <- fs_design(n = 100L, p = 8L, n_true = 3L, r2 = 0.3, n_pairs = 1L,
    r2_pair = 0.2, seed = 4L)
  tab <- fs_score(sim, 1L, pairs = matrix(nrow = 0L, ncol = 2L))$table
  expect_equal(c(tab$pair_tpr, tab$pair_fdp), c(0, 0))
})

test_that("average precision over 40,000 columns takes one sort", {
  skip_on_cran()
  p <- 40000L
  scores <- withr::with_seed(6L, stats::rnorm(p))
  label <- seq_len(p) %in% seq(1L, p, by = 100L)
  used <- system.time(got <- .fs_average_precision(scores, label))
  # One sort takes milliseconds; comparing every pair takes many seconds.
  expect_lt(used[["elapsed"]], 2)
  # Without ties: the mean over the true columns of the precision at each.
  rank_true <- sort(rank(-scores)[label])
  expect_equal(got, mean(seq_along(rank_true) / rank_true))
})

test_that("the role summary keeps verdicts of one role apart", {
  drop_it <- fs_plant(regime = "cinelli_11", n = 60L, seed = 1L)
  keep_it <- fs_plant(regime = "vanderweele_moc", n = 60L, seed = 1L)
  sc <- fs_score(list(drop_it, drop_it, keep_it),
    list("Z", "Z", integer(0L)), by = "role")
  kept <- sc$summary[sc$summary$metric == "kept" &
    sc$summary$label_set %in% "disjunctive", ]
  tab <- sc$table[sc$table$label_set == "disjunctive", ]
  # One role, two verdicts: the mean of each is that of its own rows.
  expect_length(unique(kept$role), 1L)
  expect_length(unique(kept$verdict), 2L)
  by_hand <- tapply(tab$kept, tab$verdict, mean)
  expect_equal(kept$mean, unname(c(by_hand[kept$verdict])))
  expect_equal(sort(kept$n), c(1, 2))
})

test_that("the excluded rule has no false discovery rate when every other column is a proxy", {
  set.seed(5L)
  x <- matrix(stats::rnorm(600L), 200L)
  sim <- fs_implant(x, n_true = 1L, support = "first", r2 = 0.3,
    r2_confounder = 0.2, n_proxies = 2L, confound = 0, seed = 1L)
  tab <- fs_score(sim, 1:3, truth_def = "exact",
    proxy_rule = c("causal", "excluded"))$table
  excluded <- tab[tab$proxy_rule == "excluded", ]
  expect_true(all(is.na(excluded[c("fdp", "precision", "f1")])))
  expect_equal(excluded$tpr, 1)
  # Under the causal rule the two proxies are the false discoveries.
  expect_equal(tab$fdp[tab$proxy_rule == "causal"], 2 / 3)
})
