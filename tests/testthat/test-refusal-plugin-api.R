# flexySelect's refusal codes sit in their own partition of the core's
# registry, and its refusals carry the package that registered them.

test_that("the selection layer registers in the flexySelect partition", {
  tab <- fb_refusals()
  sel <- tab$reason_code[tab$package == "flexySelect"]
  expect_true("selection_seed_required" %in% sel)
  expect_true("penalty_block_overlap" %in% sel)
  expect_true("loss_surface_requires_plotly" %in% sel)
  expect_true("selection_loss_surface_undefined" %in% sel)
  expect_true("selection_method_cannot_protect" %in% sel)
  expect_equal(length(sel), 88L)
  expect_false(any(sel %in% tab$reason_code[tab$package == "flexyBayes"]))

  cnd <- tryCatch(
    stop(.fb_refusal_condition(
      reason_code = "selection_seed_required",
      message = "probe"
    )),
    error = function(e) e
  )
  expect_s3_class(cnd, "flexybayes_refusal_selection_seed_required")
  expect_s3_class(cnd, "flexybayes_refusal")
  expect_identical(cnd$package, "flexySelect")
  expect_identical(conditionMessage(cnd), "probe")
})
