# fs_score() and fs_stability() on hand-built cases whose counts are worked
# out by hand in the comments. The stability oracle is Fleiss' kappa written
# from its own definition (Fleiss 1971), which Theorem 6 of Nogueira,
# Sechidis and Brown (2018) shows equal to their estimator for 0/1 data.

# Support 1:4 in a 20-column design with blocks of 5 (block 1 is columns 1-5).
sim_first <- function(seed = 1L, ...) {
  fs_design(n = 200L, p = 20L, block_size = 5L, n_true = 4L,
    support = "first", r2 = 0.5, seed = seed, ...)
}

value <- function(sc, def, metric) {
  sc$table[sc$table$truth_def == def, metric]
}


# Counting under each definition of a true positive ---------------------------

test_that("exact counts match a hand count", {
  # Selected 1, 2, 6, 7, 8: TP 2, FP 3, FN 2, TN 20 - 7 = 13.
  sc <- fs_score(sim_first(), c(1L, 2L, 6L, 7L, 8L), truth_def = "exact")
  expect_identical(value(sc, "exact", "tp"), 2L)
  expect_identical(value(sc, "exact", "fp"), 3L)
  expect_identical(value(sc, "exact", "fn"), 2L)
  expect_equal(value(sc, "exact", "tpr"), 0.5)
  expect_equal(value(sc, "exact", "fdp"), 0.6)
  expect_equal(value(sc, "exact", "precision"), 0.4)
  expect_equal(value(sc, "exact", "f1"), 2 * 0.4 * 0.5 / 0.9)
  expect_equal(value(sc, "exact", "mcc"), 20 / sqrt(5 * 4 * 15 * 16))
})

test_that("window and cluster widen what counts as found", {
  # Selected 1, 2, 5, 6, 8. Window 1: 5 is next to 4, so TP 3 and FP 2;
  # truth 3 is found through 2 and truth 4 through 5, so TPR 1.
  # Cluster: 1, 2, 5 share block 1 with the truth; 6 and 8 do not.
  sel <- c(1L, 2L, 5L, 6L, 8L)
  sc <- fs_score(sim_first(), sel, truth_def = c("exact", "window",
    "cluster"), window = 1L)
  expect_identical(value(sc, "exact", "tp"), 2L)
  expect_identical(value(sc, "window", "tp"), 3L)
  expect_identical(value(sc, "window", "fp"), 2L)
  expect_equal(value(sc, "window", "tpr"), 1)
  expect_identical(value(sc, "cluster", "tp"), 3L)
  expect_equal(value(sc, "cluster", "tpr"), 1)
  expect_true(is.na(value(sc, "window", "mcc")))
})

test_that("the correlation definition follows the sample correlation", {
  # Exchangeable blocks with rho 0.8 at n = 5000: within-block correlation is
  # far above 0.5 and between-block correlation far below, so the
  # correlation definition agrees with the cluster one.
  sim <- fs_design(n = 5000L, p = 20L, predictors = "block", rho = 0.8,
    block_size = 5L, n_true = 2L, support = "first", r2 = 0.5, seed = 2L)
  sel <- c(3L, 4L, 9L)
  sc <- fs_score(sim, sel, truth_def = c("correlation", "cluster"),
    threshold = 0.5)
  for (m in c("tp", "fp", "fn")) {
    expect_identical(value(sc, "correlation", m), value(sc, "cluster", m))
  }
  expect_identical(value(sc, "correlation", "tp"), 2L)
})

test_that("selections may be indices, names or a logical vector", {
  sim <- sim_first()
  a <- fs_score(sim, c(1L, 6L))$table
  b <- fs_score(sim, c("x1", "x6"))$table
  keep <- logical(20L)
  keep[c(1L, 6L)] <- TRUE
  d <- fs_score(sim, keep)$table
  expect_identical(a, b)
  expect_identical(a, d)
  expect_error(fs_score(sim, c("x1", "z9")), "not columns")
  expect_error(fs_score(sim, 21L), "not columns")
})

test_that("an empty selection has FDP 0 and no precision", {
  sc <- fs_score(sim_first(), integer(0L))
  expect_identical(value(sc, "exact", "n_selected"), 0L)
  expect_equal(value(sc, "exact", "fdp"), 0)
  expect_true(is.na(value(sc, "exact", "precision")))
  expect_equal(value(sc, "exact", "tpr"), 0)
})

test_that("weak-tail columns count neither for nor against", {
  sim <- fs_design(n = 200L, p = 10L, n_true = 2L, support = "first",
    tail = 0.5, r2 = 0.5, seed = 3L)
  sc <- fs_score(sim, c(1L, 3L, 4L))
  expect_identical(value(sc, "exact", "fp"), 0L)
  expect_identical(value(sc, "exact", "n_selected"), 1L)
})

test_that("a correlated design reports the correlation definition by default", {
  sim <- fs_design(n = 100L, p = 10L, predictors = "ar1", rho = 0.5,
    n_true = 2L, r2 = 0.5, seed = 4L)
  expect_setequal(fs_score(sim, 1L)$table$truth_def,
    c("exact", "correlation"))
  expect_identical(fs_score(sim_first(), 1L)$table$truth_def, "exact")
})


# Rankings, probabilities and effects ------------------------------------------

test_that("average precision and the Brier score match hand values", {
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, support = "first",
    r2 = 0.5, seed = 5L)
  # Ranked 1 (true), 3, 2 (true): AP = (1/1 + 2/3) / 2.
  sc <- fs_score(sim, 1L, scores = c(0.9, 0.2, 0.8, 0.1, 0.05, 0.01))
  expect_equal(value(sc, "exact", "auprc"), (1 + 2 / 3) / 2)
  # Ties: columns 2 and 3 share a score, so the cut there admits both.
  sc <- fs_score(sim, 1L, scores = c(0.9, 0.5, 0.5, 0.1, 0.1, 0.1))
  expect_equal(value(sc, "exact", "auprc"), (1 + 2 / 3) / 2)
  sc <- fs_score(sim, 1L, scores = c(1, 0.5, 0, 0, 0, 0.5),
    score_type = "probability")
  expect_equal(value(sc, "exact", "brier"), (0.25 + 0.25) / 6)
  expect_error(fs_score(sim, 1L, scores = c(2, 0, 0, 0, 0, 0),
    score_type = "probability"), "between 0 and 1")
})

test_that("effect error is the squared distance to the true effects", {
  sim <- sim_first()
  est <- sim$truth$beta
  est[c(1L, 10L)] <- est[c(1L, 10L)] + c(0.3, -0.4)
  sc <- fs_score(sim, 1:4, estimates = est)
  expect_equal(value(sc, "exact", "l2_error"), 0.25)
})

test_that("pairs are scored as pairs and through their members", {
  sim <- fs_design(n = 300L, p = 30L, n_true = 6L, r2 = 0.3, n_pairs = 2L,
    r2_pair = 0.2, heredity = "none", seed = 6L)
  tp <- sim$truth$pairs
  members <- c(tp$j[1L], tp$k[1L])
  found <- rbind(c(tp$k[1L], tp$j[1L]), c(29L, 30L))
  sc <- fs_score(sim, members, pairs = found)
  expect_equal(value(sc, "exact", "member_tpr"), 0.5)
  second_true <- any(tp$j == 29L & tp$k == 30L)
  expect_equal(value(sc, "exact", "pair_tpr"), (1 + second_true) / 2)
  expect_equal(value(sc, "exact", "pair_fdp"), (1 - second_true) / 2)
})


# Replicates and Monte Carlo error ----------------------------------------------

test_that("replicates are summarised with Monte Carlo standard errors", {
  sims <- lapply(1:3, sim_first)
  sel <- list(1:4, 1:2, integer(0L))
  sc <- fs_score(sims, sel)
  expect_identical(nrow(sc$table), 3L)
  row <- sc$summary[sc$summary$truth_def == "exact" &
    sc$summary$metric == "tpr", ]
  expect_equal(row$mean, 0.5)
  expect_equal(row$mcse, 0.5 / sqrt(3))
  expect_identical(row$n, 3L)
  expect_error(fs_score(sims, sel[1:2]), "one selection per")
  expect_output(print(sc), "3 replicates")
})


# Stability ---------------------------------------------------------------------

fleiss_kappa <- function(z) {
  m <- nrow(z)
  ones <- colSums(z)
  counts <- cbind(m - ones, ones)
  agree <- rowSums(counts * (counts - 1)) / (m * (m - 1))
  p_cat <- colSums(counts) / sum(counts)
  p_e <- sum(p_cat^2)
  (mean(agree) - p_e) / (1 - p_e)
}

test_that("stability equals Fleiss' kappa on 0/1 selections", {
  for (s in 1:5) {
    sets <- withr::with_seed(s, lapply(1:7, function(i) {
      sample.int(15L, sample(2:8, 1L))
    }))
    z <- t(vapply(sets, function(v) seq_len(15L) %in% v, logical(15L))) * 1
    expect_equal(fs_stability(sets, p = 15L), fleiss_kappa(z))
  }
  expect_equal(fs_stability(list(1:3, 1:3, 1:3), p = 10L), 1)
  expect_true(is.na(fs_stability(list(integer(0L), integer(0L)), p = 5L)))
  expect_error(fs_stability(list(1:3), p = 5L), "at least two")
})
