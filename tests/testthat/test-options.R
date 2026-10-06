# The options flexySelect reads, and the flexyBayes.* names they had before
# 0.16.0, read for one release.

test_that("each option is read under its flexySelect name", {
  withr::local_options(
    flexySelect.workers = 3L,
    flexySelect.selection_dense_gb = 2,
    flexySelect.grouped_solver = "prox"
  )
  expect_identical(.fs_option("workers", 1L), 3L)
  expect_identical(.fs_option("selection_dense_gb"), 2)
  expect_identical(.fs_option("grouped_solver"), "prox")
  expect_identical(.fb_sel_worker_request(), 3L)
  expect_identical(.fb_sel_dense_gb(), 2)
})

test_that("an old flexyBayes.* name is read when the new one is unset", {
  withr::local_options(
    flexySelect.workers = NULL,
    flexySelect.selection_dense_gb = NULL,
    flexySelect.grouped_solver = NULL,
    flexyBayes.selection_workers = 2L,
    flexyBayes.selection_dense_gb = 0.25,
    flexyBayes.selection_grouped_solver = "prox"
  )
  expect_identical(.fb_sel_worker_request(), 2L)
  expect_identical(.fb_sel_dense_gb(), 0.25)
  expect_identical(.fs_option("grouped_solver"), "prox")

  # The new name wins where both are set.
  withr::local_options(flexySelect.workers = 4L)
  expect_identical(.fb_sel_worker_request(), 4L)
})

test_that("unset options take their defaults", {
  withr::local_options(
    flexySelect.workers = NULL,
    flexyBayes.selection_workers = NULL,
    flexySelect.selection_dense_gb = NULL,
    flexyBayes.selection_dense_gb = NULL
  )
  expect_identical(.fb_sel_worker_request(), 1L)
  expect_identical(.fb_sel_dense_gb(), .FB_SEL_DENSE_GB)
})
