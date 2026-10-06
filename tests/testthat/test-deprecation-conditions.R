# The argument deprecations of fb_select() raise the documented class.

withr::local_options(flexyBayes.deprecation_warnings = TRUE)

test_that("the fb_select() argument deprecations raise the documented class", {
  absorb <- .fb_select_absorb_deprecated
  expect_warning(
    absorb(list(metric = "elpd")),
    "`fb_decision()`", fixed = TRUE, class = "flexybayes_deprecated"
  )
  expect_warning(
    .fb_select_resolve_covariance("plugin_mean_covariance"),
    "source of the fold covariance", fixed = TRUE,
    class = "flexybayes_deprecated"
  )
})

