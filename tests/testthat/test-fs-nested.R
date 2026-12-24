# fs_nested(): the ordering read from a hand-built path (first entry, exits
# and joint entries counted), the candidates and the size cap, the pooled
# alpha grid with each distinct support refitted once, the choice that never
# takes a refit that did not converge, the declines with their reason codes,
# maturity, tuning checks, and each family run end to end.

path_method <- function(path, id = "hand_path", tuning = list(),
                        carries = c("groups", "slopes")) {
  fs_method(id, "A fixed path", carries = carries, output = "path",
    tuning = tuning,
    run = function(problem, tuning) {
      p <- if (is.function(path)) path(tuning) else path
      list(selected = p[[length(p)]], path = p)
    })
}

toy <- function(n = 80L, p = 6L, family = "gaussian", groups = 0L,
                seed = 1L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  g <- if (groups) factor(rep(seq_len(groups), length.out = n)) else NULL
  eta <- 0.9 * x[, 1L] - 0.7 * x[, 3L] +
    if (groups) stats::rnorm(groups)[g] else 0
  y <- switch(family,
    gaussian = eta + stats::rnorm(n),
    binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
    poisson = stats::rpois(n, exp(0.3 + 0.5 * eta)),
    negbin = stats::rnbinom(n, size = 2, mu = exp(0.5 + 0.5 * eta)))
  fs_problem(y, x, family = family, groups = g)
}

registered <- function(code) code %in% fb_refusals()$reason_code

test_that("first entry orders the path; exits and joint entries counted", {
  # 4 enters, leaves, 2 enters, 4 re-enters with 6, then 1 and 5 together.
  path <- list(4L, integer(0L), 2L, c(2L, 4L, 6L), c(1L, 2L, 4L, 5L, 6L))
  o <- .fs_order_from_path(path)
  expect_identical(o$groups, list(4L, 2L, 6L, c(1L, 5L)))
  expect_identical(o$n_exits, 1L)
  expect_identical(o$n_joint, 1L)

  w <- fs_nested(path_method(path))
  res <- w$run(toy(), w$tuning)$nested
  expect_identical(res$candidates$key,
    c("", "4", "2,4", "2,4,6", "1,2,4,5,6"))
  expect_identical(res$candidates$size, c(0L, 1L, 2L, 3L, 5L))
  expect_identical(res$n_exits, 1L)
  expect_identical(res$n_joint, 1L)
})

test_that("a column that leaves and re-enters keeps its first entry", {
  path <- list(3L, c(3L, 5L), 5L, c(5L, 1L), c(1L, 3L, 5L))
  o <- .fs_order_from_path(path)
  expect_identical(o$groups, list(3L, 5L, 1L))
  expect_identical(o$n_exits, 1L)
  expect_identical(o$n_joint, 0L)
  w <- fs_nested(path_method(path))
  out <- w$run(toy(), w$tuning)
  expect_equal(out$scores, c(1 / 3, 0, 1, 0, 1 / 2, 0))
})

test_that("scores order the candidates when there is no path; ties join", {
  o <- .fs_order_from_scores(c(0.2, 0.9, 0.5, 0.9, NA))
  expect_identical(o$groups, list(c(2L, 4L), 3L, 1L))
  expect_identical(o$n_joint, 1L)
  ranker <- fs_method("ranker", "Fixed scores", output = "ranking",
    run = function(problem, tuning) {
      list(selected = 1L, scores = c(5, 1, 4, 0, 0, 0))
    })
  w <- fs_nested(ranker)
  res <- w$run(toy(), w$tuning)$nested
  expect_identical(res$candidates$key[1:3], c("", "1", "1,3"))
})

test_that("bic chooses the true pair and the estimates are the refit's", {
  pr <- toy(n = 200L)
  path <- list(1L, c(1L, 3L), c(1L, 3L, 4L), c(1L, 3L, 4L, 6L))
  res <- fs_select(pr, fs_nested(path_method(path)), seed = 1L)
  expect_identical(res$selected, c(1L, 3L))
  x <- pr$x
  y <- pr$y
  co <- stats::coef(lm(y ~ x[, 1] + x[, 3]))
  expect_equal(res$estimates, c(co[[2L]], 0, co[[3L]], 0, 0, 0))
})

test_that("a refit that did not converge is never chosen and is counted", {
  pr <- toy(n = 200L)
  path <- list(1L, c(1L, 3L), c(1L, 3L, 4L))
  real <- .fs_nested_refit
  local_mocked_bindings(.fs_nested_refit = function(problem, cols, ...) {
    out <- real(problem, cols, ...)
    if (identical(as.integer(cols), c(1L, 3L))) {
      out$converged <- FALSE
    }
    out
  })
  w <- fs_nested(path_method(path))
  out <- w$run(pr, w$tuning)
  expect_false(identical(out$selected, c(1L, 3L)))
  expect_identical(out$nested$n_not_converged, 1L)
  expect_true(is.na(out$nested$curve$value[[3L]]))
})

test_that("with two alphas, a shared support is refitted once and pooled", {
  by_alpha <- function(tuning) {
    if (tuning$alpha == 1) {
      list(1L, c(1L, 3L), c(1L, 3L, 5L))
    } else {
      list(1L, c(1L, 3L), c(1L, 2L, 3L))
    }
  }
  base <- path_method(by_alpha, tuning = list(alpha = 0.5))
  calls <- 0L
  real <- .fs_nested_refit
  local_mocked_bindings(.fs_nested_refit = function(problem, cols, ...) {
    calls <<- calls + 1L
    real(problem, cols, ...)
  })
  w <- fs_nested(base, "bic", alpha = c(0.5, 1))
  res <- w$run(toy(n = 200L), w$tuning)$nested
  expect_identical(nrow(res$candidates), 8L)
  expect_identical(res$curve$key, c("", "1", "1,3", "1,2,3", "1,3,5"))
  expect_identical(calls, 5L)
  expect_identical(res$curve$key[[which.min(res$curve$value)]], "1,3")
})

test_that("alpha_agreement takes the support chosen under most alphas", {
  by_alpha <- function(tuning) {
    if (tuning$alpha > 0.4) list(1L, c(1L, 3L)) else list(4L, c(4L, 6L))
  }
  base <- path_method(by_alpha, tuning = list(alpha = 0.5))
  w <- fs_nested(base, "alpha_agreement", alpha = c(0.2, 0.6, 1))
  expect_identical(w$maturity, "experimental")
  res <- fs_select(toy(n = 200L), w, seed = 1L)
  expect_identical(res$selected, c(1L, 3L))
})

test_that("size_stability takes the size bic picks most often over folds", {
  pr <- toy(n = 150L)
  w <- fs_nested(path_method(list(1L, c(1L, 3L), c(1L, 3L, 4L))),
    "size_stability")
  expect_identical(w$maturity, "experimental")
  res <- fs_select(pr, w, seed = 2L)
  expect_identical(res$selected, c(1L, 3L))
})

test_that("established criteria give an established method", {
  for (cr in c("aic", "bic", "ebic", "caic", "cv_min", "cv_1se")) {
    expect_identical(fs_nested(path_method(list(1L)), cr)$maturity,
      "established")
  }
  expect_identical(fs_nested("lasso")$id, "lasso_nested_bic")
})

test_that("a relationship matrix is declined through carries", {
  pr <- toy(n = 30L)
  pr$relmat <- diag(30L)
  res <- fs_select(pr, fs_nested(path_method(list(1L))), seed = 1L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
})

test_that("caic with a negative-binomial response is declined", {
  res <- fs_select(toy(family = "negbin"),
    fs_nested(path_method(list(1L)), "caic"), seed = 1L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_family_unsupported")
})

test_that("a set method with neither path nor scores is declined", {
  skip_if_not(registered("selection_nested_ordering_absent"),
    "reason code not yet registered in R/fs_refusals.R")
  setter <- fs_method("setter", "A bare set",
    run = function(problem, tuning) list(selected = 1L))
  res <- fs_select(toy(), fs_nested(setter), seed = 1L)
  expect_identical(res$reason_code, "selection_nested_ordering_absent")
})

test_that("a size cap below every column candidate leaves the empty set", {
  # n = 6 rows in two groups: cap = (6 - 1 - 1) / 2 = 2, below the first column
  # candidate, five columns entering together; the intercept-only model
  # is the one candidate left.
  pr <- toy(n = 6L, groups = 2L)
  res <- fs_select(pr, fs_nested(path_method(list(1:5))), seed = 1L)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, integer(0L))
  expect_identical(res$nested$curve$key, "")
})

test_that("a size cap below zero is declined", {
  skip_if_not(registered("selection_nested_size_cap"),
    "reason code not yet registered in R/fs_refusals.R")
  local_mocked_bindings(.fs_nested_re_count = function(problem) 100L)
  pr <- toy(n = 6L, groups = 2L)
  res <- fs_select(pr, fs_nested(path_method(list(1:5))), seed = 1L)
  expect_identical(res$reason_code, "selection_nested_size_cap")
})

test_that("a null design returns the empty set under bic", {
  # No column carries signal: the intercept-only refit has the smallest
  # BIC, which a candidate list starting at one column could never return.
  set.seed(3L)
  x <- matrix(stats::rnorm(200L * 6L), 200L, 6L)
  pr <- fs_problem(stats::rnorm(200L), x, family = "gaussian")
  path <- list(2L, c(2L, 5L), c(2L, 4L, 5L))
  res <- fs_select(pr, fs_nested(path_method(path), "bic"), seed = 1L)
  expect_identical(res$selected, integer(0L))
  expect_identical(res$estimates, numeric(6L))
})

test_that("the size cap drops candidates above max_size", {
  w <- fs_nested(path_method(list(1L, c(1L, 3L), c(1L, 3L, 4L))),
    max_size = 2)
  res <- w$run(toy(), w$tuning)$nested
  expect_identical(res$candidates$size, 0:2)
})

test_that("bad arguments stop with a message naming them", {
  pm <- path_method(list(1L))
  expect_error(fs_nested(pm, "knee"), "`criterion`")
  expect_error(fs_nested(pm, max_size = 0), "`max_size`")
  expect_error(fs_nested(pm, max_size = 2.5), "`max_size`")
  expect_error(fs_nested(pm, cv_folds = 1L), "`cv_folds`")
  expect_error(fs_nested(pm, gamma = -1), "`gamma`")
  expect_error(fs_nested(pm, alpha = c(0.5, 2)), "`alpha`")
  expect_error(fs_nested(pm, alpha = 0.5), "`alpha` tuning")
  expect_error(fs_nested(path_method(list(1L), tuning = list(alpha = 1)),
    "alpha_agreement", alpha = 1), "two")
  expect_error(fs_select(toy(), fs_nested(pm), gamma = -1), "`gamma`")
})

test_that("each family runs and returns selected", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("glmmTMB")
  path <- list(1L, c(1L, 3L))
  for (fam in c("gaussian", "binomial", "poisson", "negbin")) {
    for (g in c(0L, 8L)) {
      res <- fs_select(toy(n = 120L, family = fam, groups = g),
        fs_nested(path_method(path)), seed = 1L)
      expect_identical(res$status, "selected", info = paste(fam, g))
    }
  }
})

test_that("lasso returns a path whose step at its choice is its selection", {
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 120L, p = 8L, n_true = 3L, r2 = 0.5, seed = 1L)
  set.seed(5)
  out <- .fs_method_lasso()$run(sim$problem, .fs_route2_tuning())
  expect_true(is.list(out$path))
  expect_true(any(vapply(out$path, identical, logical(1L),
    as.integer(out$selected))))
  res <- fs_select(sim, fs_nested("lasso"), seed = 1L)
  expect_identical(res$status, "selected")
  expect_true(all(sim$truth$support %in% res$selected))
})
