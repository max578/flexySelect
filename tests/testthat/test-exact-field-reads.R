# The convention fields the bridges read are read by their exact names.

.pm_warning_origin <- function() {
  calls <- sys.calls()
  signal_at <- which(vapply(
    calls,
    function(cl) identical(cl[[1L]], quote(.signalSimpleWarning)),
    logical(1L)
  ))
  if (!length(signal_at)) {
    return(NA_character_)
  }
  for (k in rev(seq_len(max(signal_at) - 1L))) {
    env <- environment(sys.function(k))
    if (is.null(env)) {
      next
    }
    origin <- environmentName(topenv(env))
    if (!identical(origin, "base")) {
      return(origin)
    }
  }
  NA_character_
}

.pm_collect <- function(expr) {
  matches <- character(0)
  value <- withr::with_options(
    list(
      warnPartialMatchDollar = TRUE,
      flexyBayes.silence_default_prior_note = TRUE
    ),
    withCallingHandlers(
      tryCatch(suppressMessages(expr), error = function(e) e),
      warning = function(w) {
        if (
          grepl("partial match of", conditionMessage(w), fixed = TRUE) &&
            identical(.pm_warning_origin(), "flexySelect")
        ) {
          matches <<- c(matches, conditionMessage(w))
        }
        invokeRestart("muffleWarning")
      }
    )
  )
  list(value = value, matches = matches)
}

test_that("an unfilled convention refuses instead of reading its rule as the scale", {
  res <- .pm_collect(.fb_sel_convention_response_scale(
    list(response_scale_rule = "rms")
  ))

  expect_identical(res$matches, character(0))
  expect_s3_class(res$value, "error")
  expect_match(conditionMessage(res$value), "response_scale", fixed = TRUE)

  filled <- .pm_collect(.fb_sel_convention_response_scale(
    list(response_scale_rule = "rms", response_scale = 2)
  ))
  expect_identical(filled$matches, character(0))
  expect_identical(filled$value, 2)
})

