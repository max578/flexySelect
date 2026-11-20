# Column names are labels, not syntax: a candidate called `age^2`, `age:sex`,
# `a b` or `y` must give the same selection as the same column under a plain
# name. Names of this kind arrive with real data, for example the squares and
# interactions of lars::diabetes$x2.

names_problem <- function(column_names, groups = NULL) {
  set.seed(11)
  n <- 120L
  x <- matrix(stats::rnorm(n * length(column_names)), n,
    dimnames = list(NULL, column_names))
  y <- x[, 1L] - x[, 3L] + stats::rnorm(n)
  fs_problem(y, x, groups = groups)
}

plain_names <- paste0("v", 1:6)
awkward_names <- c("age", "age^2", "age:sex", "a b", "y", "x-1")

expect_same_selection <- function(id, groups = NULL) {
  plain <- fs_select(names_problem(plain_names, groups), id, seed = 7)
  awkward <- fs_select(names_problem(awkward_names, groups), id, seed = 7)
  expect_identical(awkward$status, "selected")
  expect_identical(awkward$selected, plain$selected)
  expect_equal(awkward$scores, plain$scores)
}

test_that("the whitened route selects the same under awkward column names", {
  skip_if_not_installed("glmnet")
  expect_same_selection("lasso")
  expect_same_selection("elastic_net")
  expect_same_selection("lasso", groups = rep(seq_len(12L), each = 10L))
})

test_that("rf_importance selects the same under awkward column names", {
  skip_if_not_installed("ranger")
  expect_same_selection("rf_importance")
})
