# What flexySelect relies on from flexyBayes's extension API.

test_that("flexySelect loads only against the extension API it was written for", {
  expect_identical(flexyBayes::fb_extension_api(), .FS_EXTENSION_API)
  expect_invisible(.fs_check_extension_api(.FS_EXTENSION_API))
  err <- expect_error(
    .fs_check_extension_api(.FS_EXTENSION_API + 1L),
    class = "flexyselect_extension_api_mismatch"
  )
  expect_match(conditionMessage(err), "extension API", fixed = TRUE)
  expect_error(
    .fs_check_extension_api(NA_integer_),
    "provides none",
    class = "flexyselect_extension_api_mismatch"
  )
})

test_that("the known-variance columns are the ones flexyBayes names", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  set.seed(20261007L)
  d <- data.frame(site = factor(rep(1:6, each = 5)), v = stats::runif(30, 0.1, 0.2))
  d$y <- stats::rnorm(6)[d$site] + stats::rnorm(30)
  fit <- flexyBayes::flexybayes(y ~ 1, random = ~site, data = d,
                                known_variance = d$v, backend = "inla",
                                verbose = FALSE)
  known <- flexyBayes::fb_known_variance(fit)
  expect_identical(known$column, .FB_KNOWN_VARIANCE_COL)
  expect_identical(known$inla_index, .FB_INLA_KNOWN_INDEX)
  expect_equal(.fb_sel_known_variance(fit), d$v)
})

test_that("the selection verbs are flexySelect's own", {
  # flexyBayes stopped them with `selection_removed` from 0.16.0 and has
  # removed them since; where an older flexyBayes still exports the stub,
  # it must refuse rather than run.
  expect_identical(environmentName(environment(fb_select)), "flexySelect")
  if ("fb_select" %in% getNamespaceExports("flexyBayes")) {
    expect_error(flexyBayes::fb_select(),
      class = "flexybayes_refusal_selection_removed")
  } else {
    expect_false(exists("fb_select", envir = asNamespace("flexyBayes"),
      inherits = FALSE))
  }
})

test_that("the test layout of a known covariance is the one a fit carries", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  set.seed(20261008L)
  n <- 24L
  d <- data.frame(g = factor(rep(1:6, each = 4)))
  a <- matrix(stats::rnorm(n * n, 0, 0.05), n, n)
  k <- diag(stats::runif(n, 0.05, 0.2)) + tcrossprod(a)
  d$y <- stats::rnorm(6)[d$g] + stats::rnorm(n)
  fit <- flexyBayes::flexybayes(y ~ 1, random = ~g, data = d,
                                known_variance = k, backend = "inla",
                                verbose = FALSE)
  stub <- fb_test_known_attach(
    fb_from_asreml(y ~ 1, random = ~g, data = d), d, k
  )
  expect_equal(flexyBayes::fb_known_variance(stub$fb),
               flexyBayes::fb_known_variance(fit))
  layout <- grep("^flexybayes_known_", names(fit$data), value = TRUE)
  expect_setequal(grep("^flexybayes_known_", names(stub$data), value = TRUE),
                  layout)
  expect_equal(stub$data[layout], fit$data[layout], ignore_attr = TRUE)
})
