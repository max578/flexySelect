# fs_accept() at small numbers of splits and between sides of different
# sizes, and the structures fs_transfer() hands to its selectors.

# Gaussian data of one law: 20 correlated predictors, two of them true.
sized_problem <- function(n, p = 20L) {
  x <- matrix(stats::rnorm(n * p), n) %*%
    chol(0.5^abs(outer(seq_len(p), seq_len(p), "-")))
  fs_problem(drop(x[, 1:2] %*% c(0.5, 0.5)) + stats::rnorm(n), x)
}


test_that("too few splits for the level are reported", {
  set.seed(1L)
  real <- sized_problem(80L, p = 4L)
  clone <- sized_problem(80L, p = 4L)
  # Eight statistics at level 0.05 need 8 / 0.05 = 160 splits.
  expect_warning(fs_accept(real, clone, n_null = 159L, seed = 1L),
    "Use at least 160")
  expect_no_warning(fs_accept(real, clone, n_null = 160L, seed = 1L))
})


test_that("a sound clone larger than the real data is seldom rejected", {
  skip_on_cran()
  # Over 180 replicates the rate is 0.08 at level 0.05. With 40 replicates
  # its Monte Carlo SE is 0.043, so the limit 0.3 is five of them away. A
  # comparison that ignores the sizes rejects 0.53.
  rejected <- vapply(seq_len(40L), function(r) {
    set.seed(r)
    !fs_accept(sized_problem(60L), sized_problem(300L), n_null = 160L,
      seed = r)$accepted
  }, logical(1L))
  expect_lt(mean(rejected), 0.3)
})


test_that("the splits copy the ratio of the real data to a smaller clone", {
  # With one predictor and no outcome, `margin` is the scaled distance of
  # two samples in the ratio 5 to 1, here computed split by split.
  set.seed(2L)
  real <- matrix(stats::rnorm(120L))
  clone <- matrix(stats::rnorm(24L))
  res <- fs_accept(real, clone, n_null = 40L, seed = 3L)
  set.seed(3L)
  by_hand <- vapply(seq_len(40L), function(b) {
    i <- sample.int(120L, 100L)
    d <- suppressWarnings(stats::ks.test(real[i], real[-i], exact = FALSE))
    d$statistic[[1L]] * sqrt(100 * 20 / 120)
  }, numeric(1L))
  expect_equal(unname(res$null[, "margin"]), by_hand)
})


test_that("the share of variance is adjusted for the number of predictors", {
  set.seed(4L)
  a <- sized_problem(60L)
  b <- sized_problem(60L)
  res <- fs_accept(a, b, n_null = 200L, seed = 1L)
  share <- function(d) summary(stats::lm(d$y ~ d$x))$adj.r.squared
  expect_equal(res$table$value[res$table$statistic == "outcome_fit"],
    abs(share(a) - share(b)) * sqrt(60 * 60 / 120))
})


# Structures inside fs_transfer() ----------------------------------------------

# Selectors that record the problem they are given and choose column 1.
recording_panel <- function(log) {
  lapply(c("a", "b", "c"), function(id) {
    fs_method(id, id, carries = c("groups", "slopes", "relmat"),
      requires = "groups", protects = TRUE,
      run = function(problem, tuning) {
        log$seen <- c(log$seen, list(problem))
        list(selected = 1L)
      })
  })
}

structured_problem <- function() {
  set.seed(5L)
  x <- matrix(stats::rnorm(60L * 4L), 60L,
    dimnames = list(NULL, paste0("v", 1:4)))
  k <- crossprod(matrix(stats::rnorm(60L * 60L), 60L)) / 60
  fs_problem(x[, 1L] + stats::rnorm(60L), x, groups = rep(1:6, 10L),
    slopes = "v1", relmat = k,
    protect = cbind(treated = stats::rnorm(60L)))
}


test_that("every run of fs_transfer() keeps the problem's structures", {
  problem <- structured_problem()
  log <- new.env()
  obs <- .fs_transfer_observables(problem, recording_panel(log), seed = 1L,
    n_halves = 2L, n_folds = 2L)
  # Per method: all the rows, two halves, two folds and the decoys.
  expect_length(log$seen, 18L)
  for (seen in log$seen) {
    # The response identifies the rows in use.
    rows <- match(seen$y, problem$y)
    expect_identical(as.character(seen$groups),
      as.character(problem$groups[rows]))
    expect_identical(seen$slopes, "v1")
    expect_equal(seen$relmat, problem$relmat[rows, rows])
    expect_equal(seen$protect, problem$protect[rows, , drop = FALSE])
  }
  # Methods that need groups run on the decoys and count none selected.
  expect_identical(obs$value[obs$observable == "decoy_fd"], c(0, 0, 0))
  expect_identical(sum(obs$failed), 0L)
})


test_that("the folds of fs_transfer() predict with the protected columns", {
  problem <- structured_problem()
  problem$y <- problem$y + 5 * problem$protect[, 1L]
  obs <- .fs_transfer_observables(problem, recording_panel(new.env()),
    seed = 1L, n_halves = 2L, n_folds = 3L)
  # The folds are the first draw under the seed.
  set.seed(1L)
  fold <- sample(rep_len(1:3, 60L))
  d <- data.frame(y = problem$y, v = problem$x[, 1L], t = problem$protect[, 1L])
  sse <- vapply(1:3, function(f) {
    fit <- stats::lm(y ~ t + v, d[fold != f, ])
    sum((d$y[fold == f] - stats::predict(fit, d[fold == f, ]))^2)
  }, numeric(1L))
  expect_equal(obs$value[obs$observable == "cv_deviance"],
    rep(sum(sse) / 60, 3L))
})


test_that("a rare indicator does not open the moments check to any clone", {
  set.seed(3L)
  table_of <- function(n, sd_b = 1) {
    cbind(a = stats::rnorm(n), b = stats::rnorm(n, sd = sd_b),
      r = as.numeric(seq_len(n) <= 0.03 * n + 1))
  }
  real <- table_of(300L)
  bad <- table_of(30L, sd_b = 3)
  expect_warning(res <- fs_accept(real, bad, n_null = 100L, seed = 1L),
    "moments of `r` are not compared")
  row <- res$table[res$table$statistic == "moments", ]
  expect_true(is.finite(row$threshold))
  expect_false(row$pass)
  # The other two columns are compared as they are without the indicator.
  alone <- fs_accept(real[, 1:2], bad[, 1:2], n_null = 100L, seed = 1L)
  expect_equal(row$value,
    alone$table$value[alone$table$statistic == "moments"])
})


test_that("the splits of fs_transfer() copy the ratio of the two sides", {
  set.seed(9L)
  real <- sized_problem(60L, p = 6L)
  sizes <- NULL
  local_mocked_bindings(.fs_transfer_observables = function(problem, methods,
                                                            ...) {
    sizes <<- c(sizes, nrow(problem$x))
    data.frame(method = c("a", "b", "c"), observable = "model_size",
      value = c(1, 2, 3), failed = 0L)
  })
  methods <- c("forward_stepwise", "marginal_bh", "best_subset")
  # Two sides, then two parts of 60 rows for each split.
  fs_transfer(real, sized_problem(20L, p = 6L), methods, seed = 1L,
    n_null = 2L)
  expect_identical(sizes, c(60L, 20L, 45L, 15L, 45L, 15L))
  sizes <- NULL
  fs_transfer(real, sized_problem(240L, p = 6L), methods, seed = 1L,
    n_null = 1L)
  expect_identical(sizes, c(60L, 60L, 30L, 30L))
  # Without a threshold a clone is read whole.
  sizes <- NULL
  fs_transfer(real, sized_problem(240L, p = 6L), methods, seed = 1L)
  expect_identical(sizes, c(60L, 240L))
})
