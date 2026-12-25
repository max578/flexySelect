# fb_select(): how the folds code the candidates, which covariance a large
# model is scored under, and how many engine fits a call is charged for.
#
# The base is the parsed model with its data and no engine fit behind it.

fsfc_quiet <- function(envir = parent.frame()) {
  withr::local_options(
    flexyBayes.silence_high_missingness_warning = TRUE,
    flexyBayes.silence_default_prior_note = TRUE,
    .local_envir = envir
  )
}

fsfc_base <- function(d, fixed = y ~ 1, run_time = 2) {
  fb <- suppressWarnings(
    flexyBayes::fb_from_asreml(fixed, random = ~site, data = d)
  )
  fb$family <- "gaussian"
  fb$link <- "identity"
  structure(
    list(fb = fb, data = d, extras = list(
      run_time = run_time,
      call_info = list(fixed = fixed, random = ~site, family = "gaussian")
    )),
    class = c("flexybayes_inla", "flexybayes", "list")
  )
}

fsfc_data <- function(n_site = 12L, per = 8L) {
  withr::with_seed(1L, {
    n <- n_site * per
    d <- data.frame(site = factor(rep(sprintf("s%02d", seq_len(n_site)),
                                      each = per)))
    d$x1 <- stats::rnorm(n, 5)
    d$x2 <- stats::rnorm(n)
    d$f <- factor(sample(c("A", "B", "C"), n, TRUE))
    d$g <- factor(sample(c("p", "q"), n, TRUE))
    d$y <- 3 + 0.6 * d$x1 + (d$f == "B") +
      3 * (d$f == "B") * (d$g == "q") +
      stats::rnorm(n_site)[d$site] + stats::rnorm(n)
    d
  })
}

fsfc_lasso <- function() fb_penalty(term(everything()) ~ laplace(scale = 1))

fsfc_path <- function(base, candidates, v = 3L, ...) {
  fb_select(
    base, candidates, penalty = fsfc_lasso(),
    workflow = "penalized_optimizer",
    resamples = fb_resamples(unit = ~site, v = v), seed = 1L, ...
  )
}

fsfc_decision <- function(metric = "rmse", ...) {
  fb_decision(method = "full", metric = metric, n_lambda = 5L, ...)
}


test_that("every candidate column is penalised, whatever the protected terms", {
  skip_if_not_installed("glmnet")
  fsfc_quiet()
  d <- fsfc_data()
  d$h <- factor(rep(c("u", "v", "w"), length.out = nrow(d)))
  cases <- list(
    # R puts x1 before g:h, whatever the order they are written in.
    list(y ~ g * h, ~ x1 + x2), list(y ~ g * h, ~ f + f:g + x1),
    list(y ~ g, ~ f + f:g), list(y ~ 0 + g, ~ f + f:g),
    list(y ~ g, ~ f + f:g + f:x1), list(y ~ x1, ~ x1:f)
  )
  for (case in cases) {
    sel <- fsfc_path(fsfc_base(d, case[[1L]]), case[[2L]],
                     decision = fsfc_decision())
    co <- as.data.frame(sel$benchmark$glmnet$coefficients)
    first <- co[co$arm == "benchmark" & co$lambda_index == 1L &
                  co$role == "candidate", ]
    # The columns R gives the candidates beside the protected terms.
    protected <- colnames(stats::model.matrix(case[[1L]], d))
    both <- stats::update(
      case[[1L]], stats::as.formula(paste("~ . +", deparse(case[[2L]][[2L]])))
    )
    expect_setequal(
      first$term, setdiff(colnames(stats::model.matrix(both, d)), protected)
    )
    # At the first point of a path every penalised coefficient is zero.
    expect_true(all(first$estimate == 0))
  }
})

test_that("a strong candidate is chosen beside a base with an interaction", {
  skip_if_not_installed("glmnet")
  fsfc_quiet()
  d <- fsfc_data()
  d$h <- factor(rep(c("u", "v", "w"), length.out = nrow(d)))
  d$y <- d$y + 2 * d$x1
  base <- fsfc_base(d, y ~ g * h)
  sel <- fsfc_path(base, ~ x1 + x2, decision = fsfc_decision())
  expect_true("x1" %in% unlist(sel$selection$chosen_terms))
  gls <- fb_select(base, ~ x1 + x2, workflow = "unpenalized_benchmark",
                   resamples = fb_resamples(unit = ~site, v = 3L), seed = 1L)
  expect_identical(gls$scores$complexity[gls$scores$model == "full"], 2L)
  expect_lt(gls$scores$score[gls$scores$model == "full"],
            gls$scores$score[gls$scores$model == "protected_only"])
})

test_that("a planted interaction beside its main effect is chosen and reported", {
  skip_if_not_installed("glmnet")
  fsfc_quiet()
  sel <- fsfc_path(fsfc_base(fsfc_data(), y ~ 0 + g), ~ f + f:g,
                   decision = fsfc_decision())
  chosen <- unlist(sel$selection$chosen_terms)
  expect_true("gq:fB" %in% chosen)
  tab <- tidy(sel)
  expect_true(isTRUE(tab$retained[tab$term == "gq:fB"]))
})

test_that("a model that fits the training rows exactly keeps the shared covariance", {
  fsfc_quiet()
  d <- withr::with_seed(3L, {
    d <- data.frame(site = factor(rep(1:20, each = 3L)))
    for (j in 1:34) d[[paste0("v", j)]] <- stats::rnorm(60L)
    d$y <- d$v1 + stats::rnorm(20L)[d$site] + stats::rnorm(60L)
    d
  })
  run <- function(k) {
    fb_select(
      fsfc_base(d), stats::reformulate(paste0("v", seq_len(k))),
      workflow = "unpenalized_benchmark",
      resamples = fb_resamples(unit = ~site, v = 5L), seed = 1L,
      decision = fsfc_decision("nlpd")
    )
  }
  # 48 training rows: an intercept, 16 sites and 34 candidates span them all,
  # and the restricted likelihood has no maximum. 10 candidates do not.
  sel <- run(34L)
  loss <- tapply(sel$clusters$nlpd, sel$clusters$model, mean)
  expect_lt(loss[["full"]], 10)
  for (fold in sel$certificate$covariance$folds) {
    expect_null(fold$models$full)
  }
  for (fold in run(10L)$certificate$covariance$folds) {
    expect_false(is.null(fold$models$full))
  }
})

test_that("a protected column constant on the training rows alone does not centre", {
  skip_if_not_installed("lme4")
  fsfc_quiet()
  d <- fsfc_data()
  d$trt <- as.numeric(as.integer(d$site) <= 4L) + 1
  fold <- ceiling(as.integer(d$site) / 4L)
  sel <- fb_select(
    fsfc_base(d, y ~ 0 + trt), ~x1, workflow = "unpenalized_benchmark",
    resamples = fb_resamples(fold_id = fold, unit = ~site), seed = 1L,
    decision = fsfc_decision()
  )
  # Fold 1 holds out the sites with trt = 2, so it trains on trt = 1 alone.
  held <- fold == 1L
  m <- lme4::lmer(y ~ 0 + trt + x1 + (1 | site), d[!held, ])
  by_hand <- mean((d$y[held] - stats::predict(m, d[held, ], re.form = NA))^2)
  got <- as.data.frame(sel$clusters)
  got <- got[got$model == "full" & got$fold == "1", ]
  expect_equal(mean(got$mse), by_hand, tolerance = 1e-3)
})

test_that("the plan and the budget count subsample refits and existing folds", {
  skip_if_not_installed("glmnet")
  fsfc_quiet()
  base <- fsfc_base(fsfc_data())
  refits <- 0L
  local_mocked_bindings(.fb_sel_cov_fold_refit = function(...) {
    refits <<- refits + 1L
    list(residual = 1, terms = c(site = 0.5), rho = list())
  })
  run <- function(v, ..., plan = FALSE, budget = NULL) {
    refits <<- 0L
    suppressWarnings(fsfc_path(base, ~ x1 + x2, v = v,
      covariance = "base_model", plan = plan, budget = budget, ...))
  }
  stable <- fsfc_decision(stability_subsamples = 10L)
  planned <- run(4L, decision = stable, plan = TRUE)$selection$cost$n_fits
  run(4L, decision = stable)
  expect_identical(as.integer(planned), refits)
  # Fourteen fits at two seconds each.
  expect_error(run(4L, decision = stable, budget = 27), "14 engine refits",
    class = "flexybayes_refusal_penalty_runtime_budget_exceeded")
  expect_identical(refits, 0L)

  # Twelve sites give twelve folds, not thirty.
  planned <- run(30L, decision = fsfc_decision(), plan = TRUE)
  run(30L, decision = fsfc_decision(), budget = 24)
  expect_identical(refits, 12L)
  expect_identical(as.integer(planned$selection$cost$n_fits), refits)
})

test_that("the refits of an ablation are held to the budget before the first fit", {
  skip_if_not_installed("glmnet")
  fsfc_quiet()
  refits <- 0L
  local_mocked_bindings(.fb_sel_cov_fold_refit = function(...) {
    refits <<- refits + 1L
    list(residual = 1, terms = c(site = 0.5), rho = list())
  })
  # Per fold: the covariance, the support, and the support without each of
  # two blocks. Four folds at two seconds a fit are 32 seconds.
  expect_error(
    fb_select(
      fsfc_base(fsfc_data()), ~ x1 + x2,
      penalty = fb_penalty(term(x1) ~ laplace(scale = 1),
                           term(x2) ~ laplace(scale = 1)),
      workflow = "penalized_optimizer", covariance = "base_model",
      resamples = fb_resamples(unit = ~site, v = 4L), seed = 1L,
      decision = fsfc_decision(), refit = list(method = "bayes"),
      ablation = TRUE, budget = 31
    ),
    "16 engine refits",
    class = "flexybayes_refusal_penalty_runtime_budget_exceeded"
  )
  expect_identical(refits, 0L)
})

test_that("the projection refuses a missing response before it samples", {
  skip_if_not_installed("brms")
  skip_if_not_installed("projpred")
  fsfc_quiet()
  d <- fsfc_data()
  d$y[c(2L, 9L)] <- NA
  err <- expect_error(
    fb_select(
      fsfc_base(d), ~ x1 + x2, penalty = fsfc_lasso(),
      decision = fb_decision(method = "projection"),
      resamples = fb_resamples(unit = ~site, v = 3L), seed = 1L, plan = TRUE
    ),
    class = "flexybayes_refusal_projection_structure_unsupported"
  )
  expect_identical(err$rows, c(2L, 9L))
})
