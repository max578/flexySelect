# The `plus1` and `ties` options of mirror_mds: the offset cutoff and the
# whole-group rule against hand cases, and unchanged results at the defaults.

test_that("the offset cutoff adds one to the count below -t", {
  M <- c(12:1, -0.5)
  # t in (0, 0.5): (1 + 1) / 12 > 0.1; t = 0.5: (1 + 0) / 12 <= 0.1
  cut <- .fs_mirror_cutoff(M, 0.1, offset = 1)
  expect_identical(cut$tau, 0.5)
  expect_identical(cut$selected, 1:12)
  # nine columns above every cutoff: 1 / 9 > 0.1 throughout, so no cutoff
  # exists and nothing is selected
  cut <- .fs_mirror_cutoff(as.numeric(9:1), 0.1, offset = 1)
  expect_identical(cut$tau, Inf)
  expect_identical(cut$selected, integer(0L))
  # the published estimate keeps all nine
  expect_identical(.fs_mirror_cutoff(as.numeric(9:1), 0.1)$selected, 1:9)
  expect_identical(.fs_mirror_cutoff(c(0, 0), 0.1, offset = 1)$selected,
    integer(0L))
})

test_that("splits that all agree select nothing as published, all with keep", {
  sets <- rep(list(1:12), 50L)
  expect_identical(.fs_mds_aggregate(sets, 40L, 0.1)$selected, integer(0L))
  expect_identical(.fs_mds_aggregate(sets, 40L, 0.1, "keep")$selected, 1:12)
})

test_that("a tied group is dropped only when its whole rate fits the target", {
  # rates 1/4, 1/4, 1/4, 1/8, 1/8
  sets <- list(1:4, c(1L, 2L, 3L, 5L))
  # 1/8 + 1/8 = 0.25 <= 0.3: the pair goes
  expect_identical(.fs_mds_aggregate(sets, 5L, 0.3, "keep")$selected, 1:3)
  # 0.25 > 0.2: the pair stays whole, though one of the two would fit
  expect_identical(.fs_mds_aggregate(sets, 5L, 0.2, "keep")$selected, 1:5)
  expect_identical(.fs_mds_aggregate(sets, 5L, 0.2)$selected, 1:3)
  # every split empty: nothing
  expect_identical(
    .fs_mds_aggregate(list(integer(0L)), 3L, 0.1, "keep")$selected,
    integer(0L)
  )
})

test_that("rates equal up to rounding count as tied", {
  # columns 1 and 2 are each in one split of 3, one of 4 and one of 5, in
  # different orders, so their sums differ in the last bit; every other
  # column is in one split
  sizes <- c(3L, 4L, 5L, 4L, 5L, 3L)
  first <- c(1L, 1L, 1L, 2L, 2L, 2L)
  ends <- 2L + cumsum(sizes - 1L)
  sets <- lapply(1:6, function(k) {
    c(first[k], seq.int(ends[k] - sizes[k] + 2L, ends[k]))
  })
  p <- ends[6L]
  rates <- .fs_mds_aggregate(sets, p, 0.1)$rates
  expect_false(rates[1L] == rates[2L])
  expect_equal(rates[1L], rates[2L])
  # the target admits every other column and one of the two
  q <- sum(rates[-(1:2)]) + 1.5 * rates[1L]
  expect_length(.fs_mds_aggregate(sets, p, q)$selected, 1L)
  expect_identical(.fs_mds_aggregate(sets, p, q, "keep")$selected, 1:2)
})

test_that("without a tie at the cutoff both rules select the same columns", {
  sets <- list(c(1L, 2L), c(1L, 3L), c(1L, 2L, 4L), integer(0L))
  for (q in c(0.1, 0.3, 0.5)) {
    expect_identical(
      .fs_mds_aggregate(sets, 5L, q, "keep")$selected,
      .fs_mds_aggregate(sets, 5L, q)$selected,
      label = paste("q =", q)
    )
  }
})

test_that("mirror_mds passes both options through fs_select()", {
  skip_if_not_installed("glmnet")
  pr <- fs_design(n = 300L, p = 30L, n_true = 12L, r2 = 0.9, seed = 5L)$problem
  mds <- .fs_method_mirror_mds()
  expect_false(mds$tuning$plus1)
  expect_identical(mds$tuning$ties, "paper")
  run <- function(...) fs_select(pr, mds, splits = 10L, seed = 3L, ...)
  # the same splits written out under the seed
  set.seed(3L)
  xs <- .fs_mirror_scale(pr$x)$x
  M <- lapply(1:10, function(k) .fs_mirror_split(xs, pr$y, "sum", 10L)$M)
  for (offset in 0:1) {
    sets <- lapply(M, function(m) {
      .fs_mirror_cutoff(m, 0.1, offset = offset)$selected
    })
    for (ties in c("paper", "keep")) {
      agg <- .fs_mds_aggregate(sets, 30L, 0.1, ties)
      res <- run(plus1 = offset == 1L, ties = ties)
      lab <- paste("offset", offset, ties)
      expect_equal(res$scores, agg$rates, label = lab)
      expect_identical(res$selected, agg$selected, label = lab)
    }
  }
  # the options change this selection, so the pass-through is exercised
  expect_false(identical(run()$scores, run(plus1 = TRUE)$scores))
})

test_that("bad values of plus1 and ties name the argument", {
  pr <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)$problem
  mds <- .fs_method_mirror_mds()
  expect_error(fs_select(pr, mds, plus1 = NA), "`plus1` must")
  expect_error(fs_select(pr, mds, plus1 = 1), "`plus1` must")
  expect_error(fs_select(pr, mds, plus1 = c(TRUE, FALSE)), "`plus1` must")
  expect_error(fs_select(pr, mds, ties = "drop"), "`ties` must")
  expect_error(fs_select(pr, mds, ties = c("paper", "keep")), "`ties` must")
  expect_error(fs_select(pr, mds, ties = TRUE), "`ties` must")
})
