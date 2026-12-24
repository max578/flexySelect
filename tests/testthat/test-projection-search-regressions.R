# The projection decision: the folds it is validated on, the size of the
# search and what the chosen size counts.
#
# projpred runs for real. The reference model is a Gaussian mixed model with
# known variances, whose posterior has a closed form, so no sampler is needed.
# Its draws are fixed by a seed, so a log predictive density computed here by
# hand equals the one projpred computes.

fbpj_sd_site <- 1.5
fbpj_sd_row <- 1

fbpj_data <- function(seed, n_site = 12L, per = 6L) {
  withr::with_seed(seed, {
    n <- n_site * per
    d <- data.frame(
      site = factor(rep(sprintf("S%02d", seq_len(n_site)), each = per)),
      x1 = stats::rnorm(n), x2 = stats::rnorm(n), x3 = stats::rnorm(n)
    )
    d$y <- 1 + 0.8 * d$x1 +
      stats::rnorm(n_site, sd = fbpj_sd_site)[as.integer(d$site)] +
      stats::rnorm(n, sd = fbpj_sd_row)
    d
  })
}

fbpj_fixed <- ~ x1 + x2 + x3

# Draws of the fixed effects and of the site effects, one column per draw. A
# slope on x1 adds a second effect per site.
fbpj_fit <- function(d, slope, n_draws = 60L) {
  X <- stats::model.matrix(fbpj_fixed, d)
  sites <- unique(as.character(d$site))
  Z <- outer(as.character(d$site), sites, "==") + 0
  if (slope) {
    Z <- cbind(Z, Z * d$x1)
  }
  W <- cbind(X, Z)
  precision <- crossprod(W) / fbpj_sd_row^2 +
    diag(c(rep(1e-4, ncol(X)), rep(1 / fbpj_sd_site^2, ncol(Z))))
  R <- chol(precision)
  centre <- backsolve(
    R, forwardsolve(t(R), crossprod(W, d$y) / fbpj_sd_row^2)
  )
  theta <- withr::with_seed(5L, {
    drop(centre) +
      backsolve(R, matrix(stats::rnorm(n_draws * ncol(W)), ncol(W)))
  })
  list(
    beta = theta[seq_len(ncol(X)), , drop = FALSE],
    site = theta[-seq_len(ncol(X)), , drop = FALSE],
    sites = sites, slope = slope, n_draws = n_draws, data = d
  )
}

# The linear predictor, rows by draws. A site the fit has not seen takes
# effects drawn from the population.
fbpj_predict <- function(fit, newdata = NULL) {
  nd <- if (is.null(newdata)) fit$data else newdata
  effects <- function(block) {
    rows <- (block - 1L) * length(fit$sites) + seq_along(fit$sites)
    unseen <- setdiff(unique(as.character(nd$site)), fit$sites)
    drawn <- withr::with_seed(98L + block, matrix(
      stats::rnorm(length(unseen) * fit$n_draws, sd = fbpj_sd_site),
      length(unseen), fit$n_draws
    ))
    all <- rbind(fit$site[rows, , drop = FALSE], drawn)
    all[match(as.character(nd$site), c(fit$sites, unseen)), , drop = FALSE]
  }
  eta <- stats::model.matrix(fbpj_fixed, nd) %*% fit$beta + effects(1L)
  if (fit$slope) {
    eta <- eta + effects(2L) * nd$x1
  }
  unname(eta)
}

fbpj_refmodel <- function(fit, form, seen) {
  d <- fit$data
  projpred::init_refmodel(
    fit,
    data = d, formula = form, family = stats::gaussian(),
    ref_predfun = fbpj_predict, dis = rep(fbpj_sd_row, fit$n_draws),
    extract_model_data = function(object, newdata = NULL, wrhs = NULL,
                                  orhs = NULL, extract_y = TRUE) {
      nd <- if (is.null(newdata)) d else newdata
      list(
        y = if (extract_y) nd$y else NULL,
        weights = rep(1, nrow(nd)), offset = rep(0, nrow(nd))
      )
    },
    cvfun = function(folds) {
      seen$folds <- as.integer(folds)
      lapply(seq_len(max(folds)), function(k) {
        fbpj_fit(d[folds != k, ], fit$slope, fit$n_draws)
      })
    },
    cvrefbuilder = function(cvfit) fbpj_refmodel(cvfit, form, seen)
  )
}

# A `brmsfit` as far as the projection reads one: its formula, its family and
# a reference model.
fbpj_stub <- function(d, slope = FALSE) {
  form <- if (slope) {
    y ~ x1 + x2 + x3 + (x1 | site)
  } else {
    y ~ x1 + x2 + x3 + (1 | site)
  }
  seen <- new.env(parent = emptyenv())
  registerS3method(
    "get_refmodel", "fbpj_stub",
    function(object, ...) {
      fbpj_refmodel(fbpj_fit(object$d, object$slope), object$form, object$seen)
    },
    envir = asNamespace("projpred")
  )
  structure(
    list(
      formula = brms::bf(form, family = stats::gaussian()),
      family = stats::gaussian(), d = d, slope = slope, form = form,
      seen = seen
    ),
    class = c("fbpj_stub", "brmsfit")
  )
}

fbpj_project <- function(stub, folds, decision, protected = NULL, seed = 7L) {
  withr::local_options(projpred.warn_kfold_refits = FALSE)
  suppressWarnings(suppressMessages(.fb_sel_project(
    stub, folds,
    protected_terms = protected,
    random_terms = if (stub$slope) "(x1 | site)" else "(1 | site)",
    decision = decision, seed = seed, ndraws_project = 20L,
    nclusters = 2L, nclusters_pred = 4L
  )))
}

fbpj_skip <- function() {
  skip_if_not_installed("brms")
  skip_if_not_installed("projpred")
  skip_if_not_installed("lme4")
}


test_that("the projection is cross-validated on the folds declared, whole sites held out", {
  skip_on_cran()
  fbpj_skip()
  d <- fbpj_data(101L)
  folds <- .fb_sel_folds(fb_resamples(unit = ~site, v = 4L), d, seed = 1L)
  declared <- integer(nrow(d))
  for (k in seq_along(folds)) {
    declared[folds[[k]]$assess_rows] <- k
  }

  # The reference model's log predictive density of every held-out row.
  by_hand <- numeric(nrow(d))
  for (k in seq_along(folds)) {
    out <- which(declared == k)
    eta <- fbpj_predict(fbpj_fit(d[declared != k, ], FALSE), d[out, ])
    by_hand[out] <- log(rowMeans(stats::dnorm(d$y[out], eta, fbpj_sd_row)))
  }

  for (validate in c(TRUE, FALSE)) {
    stub <- fbpj_stub(d)
    fit <- fbpj_project(
      stub, folds,
      fb_decision(method = "projection", validate_search = validate)
    )
    expect_identical(stub$seen$folds, declared)
    expect_identical(fit$settings$K, 4L)
    expect_equal(fit$scoring$reference_elpd, sum(by_hand), tolerance = 1e-8)
  }
})

test_that("the default search reaches every candidate beside a random slope", {
  skip_on_cran()
  fbpj_skip()
  d <- fbpj_data(102L)
  folds <- .fb_sel_folds(fb_resamples(unit = ~site, v = 3L), d, seed = 1L)
  fit <- fbpj_project(
    fbpj_stub(d, slope = TRUE), folds,
    fb_decision(method = "projection", rule = "min", validate_search = FALSE)
  )
  expect_setequal(fit$ranking, c("(x1 | site)", "x1", "x2", "x3"))
})

test_that("a search size that leaves no room for a candidate refuses", {
  fbpj_skip()
  d <- fbpj_data(101L)
  folds <- .fb_sel_folds(fb_resamples(unit = ~site, v = 3L), d, seed = 1L)
  # Two terms are forced, x2 and the site intercept.
  for (size in 1:2) {
    stub <- fbpj_stub(d)
    expect_error(
      fbpj_project(
        stub, folds, fb_decision(method = "projection", nterms_max = size),
        protected = "x2"
      ),
      class = "flexybayes_refusal_selection_decision_invalid"
    )
    expect_null(stub$seen$folds)
  }
})

test_that("the projection counts the candidates it chose beside the search size", {
  fbpj_skip()
  d <- fbpj_data(101L)
  folds <- .fb_sel_folds(fb_resamples(unit = ~site, v = 3L), d, seed = 1L)
  fit <- fbpj_project(
    fbpj_stub(d), folds,
    fb_decision(method = "projection", rule = "min", nterms_max = 3L),
    protected = "x2"
  )
  # One step for the forced block and one for the candidate after it.
  expect_identical(
    fit$chosen_candidates,
    sum(c("x1", "x3") %in% fit$chosen_terms)
  )
})
