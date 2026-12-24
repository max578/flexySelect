# fs_problem() and fs_design(): every argument that cannot be used as given
# is refused under its own name.

prob_x <- function(p = 6L) {
  withr::with_seed(51L, matrix(stats::rnorm(30L * p), ncol = p,
    dimnames = list(NULL, letters[seq_len(p)])))
}

test_that("a block of the wrong length or kind is refused", {
  x <- prob_x()
  y <- x[, 1L]
  expect_error(fs_problem(y, x, block = 1:3), "`block` must have one whole")
  expect_error(fs_problem(y, x, block = 1L), "`block` must have one whole")
  expect_error(fs_problem(y, x, block = seq(1, 3.5, by = 0.5)),
    "`block` must have one whole")
  by_factor <- fs_problem(y, x, block = factor(rep(c("u", "v"), each = 3L)))
  expect_identical(by_factor$meta$block, rep(1:2, each = 3L))
})

test_that("missing groups and infinite values are refused", {
  x <- prob_x()
  y <- x[, 1L]
  g <- rep(1:6, 5L)
  g[c(2L, 9L)] <- NA
  expect_error(fs_problem(y, x, groups = g), "`groups` must not contain")
  x_inf <- x
  x_inf[4L, 2L] <- -Inf
  expect_error(fs_problem(y, x_inf), "`x` must hold finite numbers")
  y[5L] <- Inf
  expect_error(fs_problem(y, x), "`y` must hold finite numbers")
})

test_that("two columns of one name are refused", {
  x <- prob_x(3L)
  colnames(x) <- c("a", "b", "a")
  expect_error(fs_problem(x[, 1L], x),
    "`x` has more than one column named `a`")
})

test_that("a table without a candidate column is refused by name", {
  expect_error(fs_problem(1:4, matrix(numeric(0L), nrow = 4L)),
    "`x` has no column")
  hidden <- fs_regime("dag { U [latent] ; U -> X ; U -> Y ; X -> Y }",
    coef = c("U->X" = 0.4, "U->Y" = 0.4, "X->Y" = 0.3))
  expect_error(fs_plant(regime = hidden, n = 50L, seed = 1L),
    "`x` has no column")
})

test_that("a whole number beyond the integer range is refused", {
  expect_error(fs_design(n = 50L, p = 5L, seed = 3e9), "`seed` must be")
  expect_error(fs_design(n = Inf, p = 5L, seed = 1L), "`n` must be")
  expect_false(.fs_is_count(Inf, 1L))
  expect_true(.fs_is_count(.Machine$integer.max, 1L))
})

test_that("fs_design() names the argument it refuses", {
  des <- function(...) fs_design(n = 50L, p = 6L, n_true = 2L, seed = 1L, ...)
  expect_error(des(markers = "a"), "`markers` must be TRUE or FALSE")
  expect_error(des(r2 = NULL), "`r2`")
  expect_error(des(r2_pair = NULL), "`r2_pair`")
  expect_error(des(family = "gamma"), "`family` must be one of \"gaussian\"")
  expect_error(des(predictors = NA), "`predictors` must be one of")
  expect_identical(des(family = "binom")$problem$family, "binomial")
  sigma <- matrix(-0.9, 6L, 6L)
  diag(sigma) <- 1
  expect_error(des(predictors = "user", sigma = sigma),
    "`sigma` must be positive definite")
  expect_error(fs_design(n = 50L, p = 4L, seed = 1L),
    "`n_true` must be a whole number from 0 to `p` \\(4\\).*default is 5")
})
