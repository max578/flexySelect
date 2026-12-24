# Marginal screening: a test that holds its false discovery rate for counts,
# keeps a predictor that separates two classes, and gives a constant column a
# defined score.

# Independent columns, so a column without a slope is unrelated to the
# response marginally as well.
screen_counts <- function(seed, n = 200L, p = 40L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  eta <- drop(x[, 1:5] %*% (0.4 * c(1, -1, 1, -1, 1)))
  fs_problem(stats::rpois(n, exp(eta)), x, family = "poisson")
}

test_that("binomial and Poisson screening p-values are those of cor.test()", {
  set.seed(4L)
  x <- matrix(stats::rnorm(150L * 6L), 150L, 6L)
  y <- list(
    binomial = stats::rbinom(150L, 1L, stats::plogis(x[, 1L])),
    poisson = stats::rpois(150L, exp(0.5 * x[, 1L]))
  )
  for (fam in names(y)) {
    res <- fs_select(fs_problem(y[[fam]], x, family = fam), "marginal_bh")
    # the score statistic of the slope over the Pearson dispersion of the
    # intercept-only fit is n - 1 times the squared correlation
    null <- stats::glm(y[[fam]] ~ 1, family = fam)
    phi <- sum(stats::residuals(null, "pearson")^2) / 149
    rao <- vapply(1:6, function(j) {
      full <- stats::glm(y[[fam]] ~ x[, j], family = fam)
      stats::anova(null, full, test = "Rao")$Rao[2L]
    }, numeric(1L))
    expect_equal(rao / phi, 149 * as.vector(stats::cor(x, y[[fam]]))^2,
      tolerance = 1e-4, label = fam)
    pval <- vapply(1:6, function(j) {
      stats::cor.test(x[, j], y[[fam]])$p.value
    }, numeric(1L))
    expect_equal(res$scores, -log10(pval), label = fam)
  }
})

test_that("the Poisson screen holds its false discovery rate beside other true predictors", {
  # 200 replicates at q = 0.1: about 0.08, Monte Carlo standard error 0.008.
  # The threshold of 0.15 is more than eight standard errors above it.
  fdp <- vapply(seq_len(200L), function(r) {
    s <- fs_select(screen_counts(9000L + r), "marginal_bh", q = 0.1)$selected
    sum(s > 5L) / max(length(s), 1L)
  }, numeric(1L))
  expect_lt(mean(fdp), 0.15)
})

test_that("a predictor that separates the two classes is selected and ranked first", {
  for (r in 1:5) {
    set.seed(r)
    x <- matrix(stats::rnorm(150L * 8L), 150L, 8L)
    pr <- fs_problem(as.numeric(x[, 1L] > 0), x, family = "binomial")
    res <- fs_select(pr, "marginal_bh")
    expect_true(1L %in% res$selected, label = paste("seed", r))
    expect_identical(which.max(res$scores), 1L, label = paste("seed", r))
  }
})

test_that("a constant column scores 0, is never selected and is not counted as a test", {
  set.seed(8L)
  x <- matrix(stats::rnorm(120L * 6L), 120L, 6L)
  eta <- 0.8 * x[, 1L]
  y <- list(gaussian = eta + stats::rnorm(120L),
    binomial = stats::rbinom(120L, 1L, stats::plogis(eta)),
    poisson = stats::rpois(120L, exp(eta)))
  with_const <- cbind(x[, 1:3], 0.1, x[, 4:6])
  for (fam in names(y)) {
    without <- fs_select(fs_problem(y[[fam]], x, family = fam), "marginal_bh")
    expect_no_warning(res <- fs_select(fs_problem(y[[fam]], with_const,
      family = fam), "marginal_bh"))
    expect_identical(res$scores[4L], 0, label = fam)
    expect_equal(res$scores[-4L], without$scores, label = fam)
    expect_identical(res$selected, c(1:3, 5:7)[without$selected], label = fam)
    all_in <- fs_select(fs_problem(y[[fam]], with_const, family = fam),
      "marginal_bh", q = 1)
    expect_identical(all_in$selected, c(1:3, 5:7), label = fam)
  }
})
