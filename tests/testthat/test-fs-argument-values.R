# Arguments whose value changes the result, each checked against a value
# computed here.

test_that("fs_effect(level =) sets the level of the intervals", {
  x <- withr::with_seed(11L, matrix(stats::rnorm(120L), ncol = 2L,
    dimnames = list(NULL, c("a", "b"))))
  arm <- rep(c("ctl", "trt"), 30L)
  sim <- fs_plant(x, arm, effect = 0.3, seed = 1L)
  d <- data.frame(y = sim$truth$causal$y[, 1L], arm = arm, x)
  want <- stats::confint(stats::lm(y ~ arm + a + b, d), "armtrt", level = 0.8)
  got <- fs_effect(sim, adjust = "all", level = 0.8)
  expect_equal(c(got$lower, got$upper), as.numeric(want))
})

test_that("fs_effect_ademp(alpha =) sets the level of the rejection rate", {
  p <- c(0.005, 0.03, 0.04, 0.2, 0.6)
  est <- data.frame(outcome = "y", level = "b", adjust = "none", rows = "all",
    truth = 0, estimate = c(0.1, -0.1, 0.2, 0, 0.05), se = 0.1,
    lower = -1, upper = 1, p_global = p)
  for (alpha in c(0.01, 0.05, 0.5)) {
    expect_identical(fs_effect_ademp(est, alpha = alpha)$rejection,
      mean(p < alpha))
  }
})

test_that("fs_adjustment(max_controls =) bounds the sets that are listed", {
  skip_if_not_installed("dagitty")
  regime <- fs_regime(
    "dag { A -> X ; A -> Y ; B -> Y ; D -> Y ; X -> Y }",
    coef = c("A->X" = 0.4, "A->Y" = 0.3, "B->Y" = 0.3, "D->Y" = 0.2,
      "X->Y" = 0.3)
  )
  # Every subset of three controls; above the bound, the empty set, all
  # three and the minimal set {A}, which adds the optimal set {A, B, D}.
  expect_identical(nrow(fs_adjustment(regime, max_controls = 3L)), 8L)
  few <- fs_adjustment(regime, max_controls = 2L)
  expect_setequal(few$size, c(0L, 1L, 3L))
  expect_identical(few$controls[[which(few$size == 1L)]], "A")
})

test_that("fs_design(theta =) sets the variance of negative binomial counts", {
  # Without signal the counts have mean m and variance m + m^2 / theta. The
  # variance of 20,000 counts has a relative standard error of 0.026 at theta
  # 0.5 and 0.012 at theta 10, so the tolerance is over four of them.
  for (theta in c(0.5, 10)) {
    sim <- fs_design(n = 20000L, p = 2L, n_true = 0L, r2 = 0,
      family = "negbin", count_mean = 4, theta = theta, seed = 1L)
    y <- sim$problem$y
    expect_equal(stats::var(y), 4 + 16 / theta, tolerance = 0.12)
  }
})

test_that("fs_problem(slopes =) is carried and declines a method without slopes", {
  x <- withr::with_seed(5L, matrix(stats::rnorm(80L), ncol = 2L,
    dimnames = list(NULL, c("a", "b"))))
  g <- rep(1:8, each = 5L)
  problem <- fs_problem(x[, 1L] + g / 10, x, groups = g, slopes = "b")
  expect_identical(problem$slopes, "b")
  intercepts <- fs_method("first", "First column",
    run = function(problem, tuning) list(selected = 1L),
    route = "native", carries = "groups")
  both <- fs_method("first", "First column",
    run = function(problem, tuning) list(selected = 1L),
    route = "native", carries = c("groups", "slopes"))
  expect_identical(fs_select(problem, intercepts)$status, "declined")
  expect_identical(fs_select(problem, both)$status, "selected")
  expect_error(fs_problem(x[, 1L], x, slopes = "b"), "need `groups`")
  expect_error(fs_problem(x[, 1L], x, groups = g, slopes = "z"),
    "must name columns")
})

test_that("fs_method(controls =) records the error rate a method claims", {
  run <- function(problem, tuning) list(selected = 1L)
  expect_identical(fs_method("m", "M", run, controls = "FDR")$controls, "FDR")
  expect_identical(fs_method("m", "M", run)$controls, NA_character_)
})

test_that("fs_regime(treatment =, outcome =) names the effect", {
  skip_if_not_installed("dagitty")
  graph <- "dag { U -> dose ; U -> crop ; dose -> soil ; soil -> crop }"
  coef <- c("U->dose" = 0.5, "U->crop" = 0.3, "dose->soil" = 0.4,
    "soil->crop" = 0.6)
  r <- fs_regime(graph, coef = coef, treatment = "dose", outcome = "crop")
  expect_equal(r$effect, 0.4 * 0.6)
  expect_identical(unname(unlist(r$sets)), "U")
  r <- fs_regime(graph, coef = coef, treatment = "soil", outcome = "crop")
  expect_equal(r$effect, 0.6)
})
