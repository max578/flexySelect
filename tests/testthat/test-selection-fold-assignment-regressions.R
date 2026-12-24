# How units are dealt into folds.

fsfa_sizes <- function(spec, data, seed = NULL) {
  folds <- .fb_sel_folds(spec, data, seed = seed)
  vapply(folds, function(k) length(unique(data$unit[k$assess_rows])), 1L)
}

test_that("stratified folds number v and differ by at most one unit, within strata and overall", {
  # Ten strata of two units, ten of six, and three of unequal size.
  for (size in list(rep(2L, 10L), rep(6L, 10L), c(3L, 4L, 7L))) {
    d <- data.frame(stratum = rep(seq_along(size), size))
    d$unit <- seq_len(nrow(d))
    d <- d[rep(seq_len(nrow(d)), each = 2L), ]
    spec <- fb_resamples(unit = ~unit, v = 5L, strata = ~stratum)
    for (seed in list(NULL, 7L)) {
      sizes <- fsfa_sizes(spec, d, seed)
      expect_length(sizes, 5L)
      expect_lte(diff(range(sizes)), 1L)
      within <- vapply(.fb_sel_folds(spec, d, seed = seed), function(k) {
        rows <- k$assess_rows
        tabulate(d$stratum[rows][!duplicated(d$unit[rows])], length(size))
      }, integer(length(size)))
      expect_true(all(apply(within, 1L, function(x) diff(range(x))) <= 1L))
    }
  }
})

test_that("a row with no unit refuses, for the folds and the stability subsamples", {
  d <- data.frame(unit = c(rep(1:5, each = 2L), NA, NA), x = 1)
  refused <- "flexybayes_refusal_selection_fold_not_usable"
  err <- expect_error(
    .fb_sel_folds(fb_resamples(unit = ~unit, v = 2L), d), class = refused
  )
  expect_match(conditionMessage(err), "11, 12")
  expect_error(.fb_sel_stability_units(d, "unit"), class = refused)
})

test_that("fb_select() warns when there are fewer units than folds asked for", {
  skip_on_cran()
  skip_if_no_inla()
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE,
                       flexyBayes.silence_weak_identification_warning = TRUE)
  d <- .fb_sel_with_seed(1L, {
    data.frame(unit = factor(rep(1:6, each = 5L)), x = stats::rnorm(30L),
               y = stats::rnorm(30L) + rep(stats::rnorm(6L), each = 5L))
  })
  base <- flexybayes(y ~ 1, random = ~unit, data = d, backend = "inla",
                     verbose = FALSE)
  expect_warning(
    sel <- fb_select(base, ~x, workflow = "unpenalized_benchmark",
                     resamples = fb_resamples(unit = ~unit, v = 10L)),
    "6 folds of one unit"
  )
  expect_length(sel$folds, 6L)
})
