# fb_select(): a candidate the base already holds is refused by name on every
# workflow, and a candidate formula that reads a variable outside the data is
# coded beside the base's terms like any other.
#
# In 0.5.0 either one switched the joint coding off for the whole formula. With
# a base `y ~ g` and candidates `g * f`, the column gq:fC was then counted as
# protected: never penalised and never reported.

rt_data <- function() {
  withr::with_seed(1L, {
    d <- data.frame(site = factor(rep(sprintf("s%02d", 1:12), each = 8L)))
    n <- nrow(d)
    d$x1 <- stats::rnorm(n, 5)
    d$x2 <- stats::rnorm(n)
    d$f <- factor(sample(c("A", "B", "C"), n, TRUE))
    d$g <- factor(sample(c("p", "q"), n, TRUE))
    d$y <- 3 + 0.6 * d$x1 + 3 * (d$f == "B") * (d$g == "q") +
      stats::rnorm(12L)[d$site] + stats::rnorm(n)
    d
  })
}

# The parsed model with its data, and no engine fit behind it.
rt_base <- function(fixed) {
  d <- rt_data()
  fb <- suppressWarnings(
    flexyBayes::fb_from_asreml(fixed, random = ~site, data = d)
  )
  fb$family <- "gaussian"
  fb$link <- "identity"
  structure(
    list(fb = fb, data = d, extras = list(
      run_time = 2,
      call_info = list(fixed = fixed, random = ~site, family = "gaussian")
    )),
    class = c("flexybayes_inla", "flexybayes", "list")
  )
}

rt_select <- function(fixed, candidates, workflow = "penalized_optimizer", ...) {
  withr::local_options(
    flexyBayes.silence_high_missingness_warning = TRUE,
    flexyBayes.silence_default_prior_note = TRUE
  )
  fb_select(
    rt_base(fixed), candidates,
    penalty = if (!identical(workflow, "unpenalized_benchmark")) {
      fb_penalty(term(everything()) ~ laplace(scale = 1))
    },
    workflow = workflow,
    resamples = fb_resamples(unit = ~site, v = 3L), seed = 1L,
    decision = fb_decision(method = "full", metric = "rmse", n_lambda = 5L),
    ...
  )
}

rt_refusal <- "flexybayes_refusal_selection_candidate_in_base"

test_that("every workflow refuses a candidate the base already holds", {
  for (workflow in c("bayes", "penalized_optimizer", "unpenalized_benchmark")) {
    for (plan in c(FALSE, TRUE)) {
      expect_error(
        rt_select(y ~ g, ~ g * f, workflow, plan = plan),
        class = rt_refusal
      )
    }
  }
})

test_that("the refusal names the repeated terms and the formula without them", {
  err <- expect_error(
    rt_select(y ~ g + x1 * x2, ~ x2:x1 + f + f:g), class = rt_refusal
  )
  expect_match(conditionMessage(err), "x2:x1", fixed = TRUE)
  expect_match(conditionMessage(err), "`candidates = ~ f + f:g`", fixed = TRUE)
  err <- expect_error(rt_select(y ~ g, ~ g * f), class = rt_refusal)
  expect_match(conditionMessage(err), "`candidates = ~ f + g:f`", fixed = TRUE)
  # Nothing is left to select once the repeats are gone.
  err <- expect_error(rt_select(y ~ g + x1, ~ x1 + g), class = rt_refusal)
  expect_match(conditionMessage(err), "no other candidate", fixed = TRUE)
})

test_that("a term that only shares a variable with the base is not refused", {
  skip_if_not_installed("glmnet")
  for (candidates in list(~ g:f, ~ I(x1^2), ~ x1:x2)) {
    expect_s3_class(rt_select(y ~ g + x1, candidates), "fb_select")
  }
})

test_that("a candidate that reads a variable outside the data is coded beside the base", {
  skip_if_not_installed("glmnet")
  cut0 <- 5
  sel <- rt_select(y ~ g, ~ I(x1 - cut0) + f + f:g)
  co <- as.data.frame(sel$benchmark$glmnet$coefficients)
  first <- co[co$arm == "benchmark" & co$lambda_index == 1L &
                co$role == "candidate", ]
  # The columns R gives the candidates beside the protected term.
  d <- rt_data()
  expect_setequal(
    first$term,
    setdiff(
      colnames(stats::model.matrix(~ g + I(x1 - cut0) + f + f:g, d)),
      colnames(stats::model.matrix(~g, d))
    )
  )
  expect_true(all(first$estimate == 0))
})
