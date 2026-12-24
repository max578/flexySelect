# fs_nested() where the columns outnumber the rows, and where folds judge an
# ordering: the size cap, the ordering repeated inside each fold, the tuning
# values it records, and the estimates of a refit with repeated columns.
# Expected values come from lm.fit() and orderings written out here.

noise_problem <- function(n, p, seed, beta = numeric(0L)) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  y <- drop(x[, seq_along(beta), drop = FALSE] %*% beta) + stats::rnorm(n)
  fs_problem(y, x)
}

# Columns by absolute correlation with the response, strongest first: the
# order of the p-values of marginal screening.
by_cor <- function(x, y) order(-abs(drop(stats::cor(x, y))))

rss_of <- function(x, y, cols) {
  sum(stats::lm.fit(cbind(1, x[, cols, drop = FALSE]), y)$residuals^2)
}

test_that("with more columns than rows no saturated refit is a candidate", {
  # 50 rows: at most floor(49 / 2) = 24 columns.
  pr <- noise_problem(50L, 100L, seed = 1L, beta = c(1, 1, 1))
  for (base in c("marginal_bh", "forward_stepwise")) {
    for (criterion in c("aic", "bic", "ebic")) {
      res <- suppressWarnings(
        fs_select(pr, fs_nested(base, criterion), seed = 1L))
      info <- paste(base, criterion)
      expect_true(all(is.finite(res$nested$curve$value)), info = info)
      expect_lte(max(res$nested$curve$size), 24L)
      expect_lte(length(res$selected), 24L)
    }
  }
})

test_that("bic with more columns than rows is the best of the sizes to n / 2", {
  n <- 50L
  for (s in 1:5) {
    pr <- noise_problem(n, 100L, seed = s, beta = c(1, 1, 1))
    ord <- by_cor(pr$x, pr$y)
    bic <- vapply(0:24, function(k) {
      n * (log(2 * pi) + 1 + log(rss_of(pr$x, pr$y, ord[seq_len(k)]) / n)) +
        log(n) * (k + 2)
    }, numeric(1L))
    res <- suppressWarnings(fs_select(pr, fs_nested("marginal_bh"), seed = 1L))
    expect_equal(res$nested$curve$value, bic)
    expect_identical(res$selected, sort(ord[seq_len(which.min(bic) - 1L)]))
  }
})

test_that("ebic keeps almost nothing of pure noise with p above n", {
  # Without a cap every draw keeps 49 columns. With it the mean size over 100
  # draws is 0.03, and the Monte Carlo standard error of a mean over these 20
  # is about 0.05. The threshold is 1.
  size <- vapply(1:20, function(s) {
    pr <- noise_problem(50L, 100L, seed = 100L + s)
    length(fs_select(pr, fs_nested("marginal_bh", "ebic"), seed = 1L)$selected)
  }, integer(1L))
  expect_lt(mean(size), 1)
})

test_that("a size set by the cap is flagged with a warning", {
  pr <- noise_problem(50L, 100L, seed = 1L)
  expect_warning(
    res <- fs_select(pr, fs_nested("forward_stepwise", "aic"), seed = 1L),
    "largest candidate that 50 rows allow")
  expect_true(res$nested$at_cap)
  expect_identical(res$nested$size_cap, 24)
  # A limit the user set is not flagged.
  expect_no_warning(
    res <- fs_select(pr, fs_nested("forward_stepwise", "aic", max_size = 5),
      seed = 1L))
  expect_length(res$selected, 5L)
  expect_false(res$nested$at_cap)
})

test_that("cross-validation orders the columns again inside each fold", {
  n <- 100L
  p <- 20L
  for (s in 1:3) {
    pr <- noise_problem(n, p, seed = 1000L + s)
    set.seed(s)
    fold <- sample(rep_len(1:5, n))
    err <- vapply(1:5, function(f) {
      tr <- fold != f
      ord <- by_cor(pr$x[tr, ], pr$y[tr])
      vapply(0:p, function(k) {
        cols <- ord[seq_len(k)]
        b <- stats::lm.fit(cbind(1, pr$x[tr, cols, drop = FALSE]),
          pr$y[tr])$coefficients
        fitted <- cbind(1, pr$x[!tr, cols, drop = FALSE]) %*% b
        mean((pr$y[!tr] - drop(fitted))^2)
      }, numeric(1L))
    }, numeric(p + 1L))
    res <- fs_select(pr, fs_nested("marginal_bh", "cv_min"), seed = s)
    expect_equal(res$nested$curve$value, rowMeans(err))
    expect_equal(res$nested$curve$se, apply(err, 1L, stats::sd) / sqrt(5))
    expect_length(res$selected, which.min(rowMeans(err)) - 1L)
  }
})

test_that("the base method never sees the rows a fold holds out", {
  # The response is the row number, so the base method can tell its rows.
  seen <- list()
  base <- fs_method("row_reader", "Records its rows", output = "ranking",
    run = function(problem, tuning) {
      seen[[length(seen) + 1L]] <<- problem$y
      list(selected = 1L, scores = c(2, 1, 0))
    })
  set.seed(3L)
  pr <- fs_problem(as.numeric(1:40), matrix(stats::rnorm(120L), 40L))
  for (criterion in c("cv_min", "cv_1se", "size_stability")) {
    seen <- list()
    fs_select(pr, fs_nested(base, criterion, cv_folds = 4L), seed = 2L)
    expect_length(seen, 5L)
    expect_identical(seen[[1L]], as.numeric(1:40))
    held <- lapply(seen[-1L], function(rows) setdiff(1:40, rows))
    expect_identical(lengths(held), rep(10L, 4L))
    expect_setequal(unlist(held), 1:40)
  }
})

test_that("a base method that fails on a fold makes the criterion decline", {
  base <- fs_method("needs_forty", "Stops on fewer than 40 rows",
    output = "ranking", run = function(problem, tuning) {
      if (length(problem$y) < 40L) stop("too few rows")
      list(selected = 1L, scores = c(2, 1, 0))
    })
  pr <- noise_problem(40L, 3L, seed = 1L)
  expect_identical(fs_select(pr, fs_nested(base), seed = 1L)$status,
    "selected")
  res <- fs_select(pr, fs_nested(base, "cv_min"), seed = 1L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_nested_fold_ordering_failed")
  expect_match(res$message, "too few rows", fixed = TRUE)
})

test_that("a base method with a gamma of its own can be wrapped", {
  given <- NULL
  base <- fs_method("has_gamma", "Has a tuning value named gamma",
    output = "ranking", tuning = list(gamma = 3),
    run = function(problem, tuning) {
      given <<- tuning
      list(selected = 1L, scores = 4:1)
    })
  w <- fs_nested(base, "ebic", gamma = 0.5)
  pr <- noise_problem(60L, 4L, seed = 1L)
  res <- fs_select(pr, w, gamma = 7, seed = 1L)
  expect_identical(given, list(gamma = 7))
  expect_identical(res$provenance$tuning$ebic_gamma, 0.5)
  # The EBIC of the k strongest-scored columns, by its formula.
  hand <- function(g) {
    vapply(0:4, function(k) {
      stats::BIC(stats::lm(pr$y ~ cbind(1, pr$x[, seq_len(k)]))) +
        2 * g * lchoose(4, k)
    }, numeric(1L))
  }
  expect_equal(res$nested$curve$value, hand(0.5))
  expect_equal(fs_select(pr, w, ebic_gamma = 2, seed = 1L)$nested$curve$value,
    hand(2))
  expect_error(fs_select(pr, w, ebic_gamma = -1), "`ebic_gamma`")
  for (id in c("mcp", "scad", "adaptive_lasso", "rpql", "l0_hard_concrete")) {
    expect_s3_class(fs_nested(id), "fs_method")
  }
})

test_that("the grid of mixing values is recorded and can be replaced", {
  used <- numeric(0L)
  base <- fs_method("has_alpha", "Has a mixing value", output = "ranking",
    tuning = list(alpha = 0.5), run = function(problem, tuning) {
      used <<- c(used, tuning$alpha)
      list(selected = 1L, scores = c(2, 1, 0))
    })
  w <- fs_nested(base, alpha = c(0.1, 0.2))
  pr <- noise_problem(40L, 3L, seed = 1L)
  res <- fs_select(pr, w, seed = 1L)
  expect_identical(used, c(0.1, 0.2))
  expect_identical(res$provenance$tuning$alpha, c(0.1, 0.2))
  used <- numeric(0L)
  res <- fs_select(pr, w, alpha = 1, seed = 1L)
  expect_identical(used, 1)
  expect_identical(res$provenance$tuning$alpha, 1)
  expect_error(fs_select(pr, w, alpha = 2), "`alpha`")
})

test_that("a repeated column gets estimate 0 and not a missing value", {
  set.seed(5L)
  x <- matrix(stats::rnorm(80L), 40L)
  x <- cbind(x, x[, 1L])
  y <- x[, 1L] + stats::rnorm(40L, sd = 0.3)
  base <- fs_method("both_copies", "Two copies enter together",
    output = "path", run = function(problem, tuning) {
      list(selected = c(1L, 3L), path = list(c(1L, 3L)))
    })
  res <- fs_select(fs_problem(y, x), fs_nested(base), seed = 1L)
  expect_identical(res$selected, c(1L, 3L))
  expect_equal(res$estimates,
    c(stats::coef(stats::lm(y ~ x[, 1L]))[[2L]], 0, 0))
})
