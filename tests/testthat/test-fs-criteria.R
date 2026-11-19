# The criteria of fs_nested() against oracles outside the package: AIC and
# BIC of lm, glm, lmer(REML = FALSE) and glmmTMB fits written out here, the
# conditional AIC of cAIC4::cAIC() called on the same lmer fit, the extended
# BIC by its formula (and by the differences SIS::tune.fit() computes), and
# cross-validated deviance from folds drawn here by hand.

# A method that returns a fixed path, so the candidates are known.
path_method <- function(path, families = c("gaussian", "binomial",
                                           "poisson", "negbin")) {
  fs_method("hand_path", "A fixed path", families = families,
    carries = c("groups", "slopes"), output = "path",
    run = function(problem, tuning) {
      list(selected = path[[length(path)]], path = path)
    })
}

# The nested curve of a wrapped method, read from its run.
nested_run <- function(problem, path, criterion, ...) {
  w <- fs_nested(path_method(path), criterion, ...)
  w$run(problem, w$tuning)$nested
}

toy <- function(n = 80L, p = 5L, family = "gaussian", groups = 0L,
                seed = 1L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  g <- if (groups) factor(rep(seq_len(groups), length.out = n)) else NULL
  eta <- 0.8 * x[, 1L] - 0.6 * x[, 3L] +
    if (groups) stats::rnorm(groups)[g] else 0
  y <- switch(family,
    gaussian = eta + stats::rnorm(n),
    binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
    poisson = stats::rpois(n, exp(0.3 + 0.5 * eta)),
    negbin = stats::rnbinom(n, size = 2, mu = exp(0.5 + 0.5 * eta)))
  fs_problem(y, x, family = family, groups = g)
}

hand_path <- list(1L, c(1L, 3L), c(1L, 3L, 4L))

test_that("aic and bic equal stats::AIC and stats::BIC of lm fits", {
  pr <- toy()
  x <- pr$x
  y <- pr$y
  fits <- list(lm(y ~ 1), lm(y ~ x[, 1]), lm(y ~ x[, 1] + x[, 3]),
    lm(y ~ x[, 1] + x[, 3] + x[, 4]))
  expect_equal(nested_run(pr, hand_path, "aic")$curve$value,
    vapply(fits, stats::AIC, numeric(1L)))
  expect_equal(nested_run(pr, hand_path, "bic")$curve$value,
    vapply(fits, stats::BIC, numeric(1L)))
})

test_that("aic and bic equal those of glm fits for binomial and poisson", {
  for (fam in c("binomial", "poisson")) {
    pr <- toy(family = fam)
    x <- pr$x
    y <- pr$y
    ff <- get(fam, envir = asNamespace("stats"))()
    fits <- list(glm(y ~ 1, family = ff), glm(y ~ x[, 1], family = ff),
      glm(y ~ x[, 1] + x[, 3], family = ff),
      glm(y ~ x[, 1] + x[, 3] + x[, 4], family = ff))
    expect_equal(nested_run(pr, hand_path, "aic")$curve$value,
      vapply(fits, stats::AIC, numeric(1L)))
    expect_equal(nested_run(pr, hand_path, "bic")$curve$value,
      vapply(fits, stats::BIC, numeric(1L)))
  }
})

test_that("on groups, aic and bic are those of lmer(REML = FALSE)", {
  skip_if_not_installed("lme4")
  pr <- toy(n = 90L, groups = 9L)
  d <- data.frame(y = pr$y, a = pr$x[, 1], b = pr$x[, 3], g = pr$groups)
  fits <- list(lme4::lmer(y ~ 1 + (1 | g), d, REML = FALSE),
    lme4::lmer(y ~ a + (1 | g), d, REML = FALSE),
    lme4::lmer(y ~ a + b + (1 | g), d, REML = FALSE))
  path <- hand_path[1:2]
  res <- nested_run(pr, path, "bic")
  expect_equal(res$curve$value, vapply(fits, stats::BIC, numeric(1L)))
  expect_identical(res$bic_sample_size, 90L)
  expect_equal(nested_run(pr, path, "aic")$curve$value,
    vapply(fits, stats::AIC, numeric(1L)))
  # A REML refit would give a different curve.
  reml <- lme4::lmer(y ~ a + b + (1 | g), d, REML = TRUE)
  expect_false(isTRUE(all.equal(res$curve$value[[3L]], stats::BIC(reml))))
})

test_that("caic equals cAIC4::cAIC of the same lmer fit", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("cAIC4")
  pr <- toy(n = 90L, groups = 9L, seed = 2L)
  d <- data.frame(y = pr$y, a = pr$x[, 1], b = pr$x[, 3], g = pr$groups)
  fits <- list(lme4::lmer(y ~ 1 + (1 | g), d, REML = FALSE),
    lme4::lmer(y ~ a + (1 | g), d, REML = FALSE),
    lme4::lmer(y ~ a + b + (1 | g), d, REML = FALSE))
  expect_equal(nested_run(pr, hand_path[1:2], "caic")$curve$value,
    vapply(fits, function(f) cAIC4::cAIC(f)$caic, numeric(1L)))
})

test_that("caic without random effects is the aic", {
  pr <- toy()
  expect_equal(nested_run(pr, hand_path, "caic")$curve$value,
    nested_run(pr, hand_path, "aic")$curve$value)
})

test_that("caic for Poisson and Bernoulli mixed refits equals cAIC4", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  skip_if_not_installed("cAIC4")
  for (fam in c("poisson", "binomial")) {
    pr <- toy(n = 60L, family = fam, groups = 6L, seed = 3L)
    d <- data.frame(y = pr$y, a = pr$x[, 1], g = pr$groups)
    ff <- get(fam, envir = asNamespace("stats"))()
    fits <- list(lme4::glmer(y ~ 1 + (1 | g), d, family = ff),
      lme4::glmer(y ~ a + (1 | g), d, family = ff))
    expect_equal(nested_run(pr, list(1L), "caic")$curve$value,
      vapply(fits, function(f) cAIC4::cAIC(f)$caic, numeric(1L)))
  }
})

test_that("aic of a negative-binomial refit is that of glmmTMB(nbinom2)", {
  skip_if_not_installed("glmmTMB")
  pr <- toy(n = 100L, family = "negbin", seed = 4L)
  d <- data.frame(y = pr$y, a = pr$x[, 1])
  fits <- list(glmmTMB::glmmTMB(y ~ 1, d, family = glmmTMB::nbinom2()),
    glmmTMB::glmmTMB(y ~ a, d, family = glmmTMB::nbinom2()))
  expect_equal(nested_run(pr, list(1L), "aic")$curve$value,
    vapply(fits, stats::AIC, numeric(1L)))
})

test_that("ebic is BIC plus 2 gamma log choose(p, k), as SIS computes it", {
  pr <- toy(p = 6L)
  x <- pr$x
  y <- pr$y
  fits <- list(lm(y ~ 1), lm(y ~ x[, 1]), lm(y ~ x[, 1] + x[, 3]),
    lm(y ~ x[, 1] + x[, 3] + x[, 4]))
  k <- 0:3
  for (gamma in c(0, 0.5, 1)) {
    hand <- vapply(fits, stats::BIC, numeric(1L)) +
      2 * gamma * log(choose(6, k))
    got <- nested_run(pr, hand_path, "ebic", gamma = gamma)$curve$value
    expect_equal(got, hand)
  }
  # SIS::tune.fit() (SIS 1.5): deviance + log(n) * df + 2 * gamma *
  # log(choose(p, df)), df the number of non-zero slopes. For a Bernoulli
  # glm the deviance is -2 log L, so differences between candidates agree.
  pb <- toy(p = 6L, family = "binomial")
  xb <- pb$x
  yb <- pb$y
  dev <- vapply(list(glm(yb ~ 1, family = binomial()),
    glm(yb ~ xb[, 1], family = binomial()),
    glm(yb ~ xb[, 1] + xb[, 3], family = binomial()),
    glm(yb ~ xb[, 1] + xb[, 3] + xb[, 4], family = binomial())),
    stats::deviance, numeric(1L))
  sis <- dev + log(length(yb)) * k + 2 * 1 * log(choose(6, k))
  expect_equal(diff(nested_run(pb, hand_path, "ebic")$curve$value),
    diff(sis))
})

test_that("cv_min is the mean held-out squared error over hand-drawn folds", {
  pr <- toy(n = 60L)
  x <- pr$x
  y <- pr$y
  set.seed(11)
  fold <- sample(rep_len(1:5, 60L))
  supports <- list(integer(0L), 1L, c(1L, 3L), c(1L, 3L, 4L))
  hand <- vapply(supports, function(cols) {
    errs <- vapply(1:5, function(f) {
      tr <- fold != f
      d <- data.frame(y = y, x[, cols, drop = FALSE])
      fit <- lm(y ~ ., data = d[tr, , drop = FALSE])
      mean((y[!tr] - predict(fit, d[!tr, , drop = FALSE]))^2)
    }, numeric(1L))
    c(mean(errs), stats::sd(errs) / sqrt(5))
  }, numeric(2L))
  w <- fs_nested(path_method(hand_path), "cv_min")
  set.seed(11)
  res <- w$run(pr, w$tuning)$nested
  expect_equal(res$curve$value, hand[1L, ])
  expect_equal(res$curve$se, hand[2L, ])
})

test_that("cv_1se takes the smallest size within one standard error", {
  curve <- data.frame(size = 1:4, value = c(5, 3.2, 3, 3.1),
    se = c(0.1, 0.1, 0.3, 0.1), converged = TRUE)
  expect_identical(.fs_choose_candidate(curve, "cv_min"), 3L)
  expect_identical(.fs_choose_candidate(curve, "cv_1se"), 2L)
  curve$converged[[3L]] <- FALSE
  expect_identical(.fs_choose_candidate(curve, "cv_min"), 4L)
  expect_identical(.fs_choose_candidate(curve, "bic"), 4L)
})

test_that("the criterion table states each criterion's maturity", {
  tab <- .fs_criteria()
  expect_setequal(tab$criterion[tab$maturity == "experimental"],
    c("size_stability", "alpha_agreement"))
  expect_true(all(tab$maturity[tab$criterion %in% c("aic", "bic", "ebic",
    "caic", "cv_min", "cv_1se")] == "established"))
})
