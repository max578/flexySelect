# The sparse group lasso with blocks that are not consecutive runs of columns.

test_that("sparsegl penalises the blocks of the problem in any column order", {
  skip_if_not_installed("sparsegl")
  layouts <- list(
    interleaved = rep(1:5, 4),
    unequal_reversed = rep(c(3L, 2L, 1L), c(2L, 6L, 12L))
  )
  for (lab in names(layouts)) {
    block <- layouts[[lab]]
    set.seed(11L)
    x <- matrix(stats::rnorm(200L * 20L), 200L, 20L)
    active <- which(block == 2L)
    y <- drop(x[, active] %*% rep(0.8, length(active))) + stats::rnorm(200L)
    res <- fs_select(fs_problem(y, x, block = block), "sparsegl", seed = 3L)

    # the backend called directly on columns sorted by block
    first_seen <- match(block, unique(block))
    ord <- order(first_seen)
    set.seed(3L)
    folds <- sample(rep_len(1:10, 200L))
    cv <- sparsegl::cv.sparsegl(x[, ord], y, group = first_seen[ord],
      nfolds = 10L, foldid = folds, asparse = 0.05)
    b <- numeric(20L)
    b[ord] <- as.numeric(as.matrix(stats::coef(cv, s = "lambda.1se")))[-1L]
    expect_equal(res$estimates, b, tolerance = 1e-6, label = lab)
    expect_identical(res$selected, which(b != 0), label = lab)
    expect_true(all(block[res$selected] == 2L), label = lab)
  }
})
