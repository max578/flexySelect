# The model, the covariance and the loss each fold of fb_select() uses.
#
# Oracles: lme4 on the fold's own training rows, lm() and model.matrix(), and
# the covariance written out from lme4's variance components.

fsfm_quiet <- function(envir = parent.frame()) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_weak_identification_warning = TRUE,
    flexyBayes.inla_threads = "1:1",
    .local_envir = envir
  )
}

# Eight sites of six rows, response mean 5, one signal and one noise column
# whose means are far from zero.
fsfm_data <- function() {
  .fb_sel_with_seed(4L, {
    d <- data.frame(site = factor(rep(1:8, each = 6L)))
    n <- nrow(d)
    d$z <- stats::rnorm(n)
    d$x1 <- stats::rnorm(n, 3)
    d$f <- factor(rep(c("a", "b", "c"), length.out = n))
    d$grp <- factor(ifelse(as.integer(d$site) <= 4L, "lo", "hi"))
    d$y <- 5 + 0.5 * d$z + 0.4 * d$x1 + stats::rnorm(8L, sd = 0.8)[d$site] +
      stats::rnorm(n)
    d
  })
}

fsfm_base <- function(fixed, data, random = ~site, ...) {
  flexybayes(fixed, random = random, data = data, backend = "inla",
             verbose = FALSE, ...)
}

fsfm_benchmark <- function(base, candidates, metric = "rmse", v = 4L, ...) {
  fb_select(base, candidates, workflow = "unpenalized_benchmark",
            resamples = fb_resamples(unit = ~site, v = v),
            decision = fb_decision(method = "full", metric = metric),
            seed = 1L, ...)
}

# Per site, the mean squared error and the negative log density per row of a
# model fitted by lme4 on each fold's training rows, new sites marginalised.
fsfm_lme4 <- function(formula, data, folds) {
  out <- lapply(folds, function(k) {
    # From its default start lmer() can stop at a zero site variance where a
    # larger one has the higher restricted likelihood.
    m <- lme4::lmer(formula, data[k$train_rows, ], start = 5)
    vc <- as.data.frame(lme4::VarCorr(m))$vcov
    a <- k$assess_rows
    r <- data$y[a] - stats::predict(m, data[a, ], re.form = NA)
    lapply(split(r, droplevels(data$site[a])), function(e) {
      V <- vc[[1L]] + diag(vc[[2L]], length(e))
      logdet <- as.numeric(determinant(V)$modulus)
      c(mse = mean(e^2),
        nlpd = 0.5 * (length(e) * log(2 * pi) + logdet +
                        sum(e * solve(V, e))) / length(e))
    })
  })
  do.call(rbind, unlist(out, recursive = FALSE))
}


test_that("a base without an intercept is scored without one on the benchmark", {
  skip_on_cran()
  skip_if_no_inla()
  skip_if_not_installed("lme4")
  fsfm_quiet()
  d <- fsfm_data()
  sel <- fsfm_benchmark(fsfm_base(y ~ 0 + z, d), ~x1, keep_fold_data = TRUE)
  expect_identical(
    colnames(fb_select_fold_data(sel)[[1L]]$x_protected), "z"
  )
  protected <- fsfm_lme4(y ~ 0 + z + (1 | site), d, sel$folds)
  full <- fsfm_lme4(y ~ 0 + z + x1 + (1 | site), d, sel$folds)
  mse <- function(model) {
    clusters <- as.data.frame(sel$clusters)
    mean(clusters$mse[clusters$model == model])
  }
  expect_equal(mse("protected_only"), mean(protected[, "mse"]),
               tolerance = 1e-4)
  # x1 has mean 3, so centring it would change the model without an intercept.
  expect_equal(mse("full"), mean(full[, "mse"]), tolerance = 1e-4)
})

test_that("a candidate factor beside a numeric base without an intercept has a column per level", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  d <- fsfm_data()
  sel <- fsfm_benchmark(fsfm_base(y ~ 0 + z, d), ~f, keep_fold_data = TRUE)
  expect_identical(
    colnames(fb_select_fold_data(sel)[[1L]]$x_candidate),
    setdiff(colnames(stats::model.matrix(~ 0 + z + f, d)), "z")
  )
})

test_that("a base with neither an intercept nor a fixed effect is scored at a mean of zero", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  d <- fsfm_data()
  sel <- fsfm_benchmark(fsfm_base(y ~ 0, d), ~x1)
  clusters <- as.data.frame(sel$clusters)
  clusters <- clusters[clusters$model == "protected_only", ]
  expect_equal(
    clusters$mse,
    as.numeric(tapply(d$y^2, d$site, mean)[clusters$cluster]),
    tolerance = 1e-12
  )
})

test_that("every formula a fold refit is handed keeps the base's missing intercept", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  d <- fsfm_data()
  base <- fsfm_base(y ~ 0 + z, d)
  seen <- list()
  stop_at_fit <- function(base, data, fixed, ...) {
    seen[[length(seen) + 1L]] <<- fixed
    stop("recorded", call. = FALSE)
  }
  local_mocked_bindings(.fb_sel_bayes_refit = stop_at_fit)
  split <- .fb_sel_folds(fb_resamples(unit = ~site, v = 2L), d)[[1L]]
  expect_error(.fb_sel_cov_fold_refit(base, split, "inla"), "recorded")
  expect_error(
    .fb_sel_fold_weights(base, split, "site", "inla"), "recorded"
  )
  expect_error(
    .fb_sel_bayes_cv(base, ~x1, fb_resamples(unit = ~site, v = 2L),
                     seed = 1L, probe_seconds = 0),
    "recorded"
  )
  expect_identical(
    vapply(seen, function(f) attr(stats::terms(f), "intercept"), 1L),
    c(0L, 0L, 0L)
  )
})

test_that("a penalised path on a base without an intercept leaves the candidates uncentred", {
  skip_on_cran()
  skip_if_no_inla()
  skip_if_not_installed("glmnet")
  fsfm_quiet()
  d <- fsfm_data()
  sel <- fb_select(
    fsfm_base(y ~ 0 + z, d), ~ x1 + f,
    penalty = fb_penalty(term(everything()) ~ elastic_net(lambda = 1,
                                                          alpha = 1)),
    workflow = "penalized_optimizer",
    resamples = fb_resamples(unit = ~site, v = 4L),
    decision = fb_decision(method = "full", metric = "rmse", n_lambda = 5L),
    seed = 1L, keep_fold_data = TRUE
  )
  # At the null point the path is the protected model, 0 + z.
  fold <- fb_select_fold_data(sel)[[1L]]
  co <- as.data.frame(sel$benchmark$glmnet$coefficients)
  co <- co[co$arm == "benchmark" & co$lambda_index == 1L & co$fold == fold$fold,
           ]
  expect_setequal(co$term[co$role == "protected"], "z")
  expect_setequal(co$term[co$role == "candidate"], c("x1", "fa", "fb", "fc"))
  scale <- stats::sd(d$x1[fold$train_rows])
  expect_equal(fold$x_candidate[, "x1"], d$x1 / scale, tolerance = 1e-12,
               ignore_attr = TRUE)
})

test_that("a path's intercept and slopes predict together on the data's scale", {
  skip_on_cran()
  skip_if_no_inla()
  skip_if_not_installed("glmnet")
  fsfm_quiet()
  d <- fsfm_data()
  # Folds hold sites, so a new site's prediction is the fixed part alone.
  for (fixed in list(y ~ 1 + z, y ~ 0 + f + z)) {
    sel <- fb_select(
      fsfm_base(fixed, d), ~x1,
      penalty = fb_penalty(term(everything()) ~ elastic_net(lambda = 1,
                                                            alpha = 1)),
      workflow = "penalized_optimizer",
      resamples = fb_resamples(unit = ~site, v = 4L),
      decision = fb_decision(method = "full", metric = "rmse", n_lambda = 5L),
      seed = 1L, keep_fold_data = TRUE
    )
    fold <- fb_select_fold_data(sel)[[1L]]
    path <- sel$benchmark$glmnet
    co <- as.data.frame(path$coefficients)
    co <- co[co$arm == "benchmark" & co$lambda_index == 5L &
               co$fold == fold$fold, ]
    b <- stats::setNames(co$estimate, co$term)
    expect_true(b[["x1"]] != 0)
    X <- stats::model.matrix(stats::update(fixed, ~ . + x1), d)
    held <- setdiff(seq_len(nrow(d)), fold$train_rows)
    by_hand <- drop(X[held, ] %*% b[colnames(X)])
    clusters <- as.data.frame(path$clusters_by_model[["benchmark_5"]])
    mse <- tapply((d$y[held] - by_hand)^2, droplevels(d$site[held]), mean)
    expect_equal(clusters$mse[match(names(mse), clusters$cluster)],
                 as.numeric(mse), tolerance = 1e-10)
  }
})

test_that("the Bayesian refit of a frozen support adds no intercept", {
  skip_on_cran()
  skip_if_no_inla()
  skip_if_not_installed("glmnet")
  fsfm_quiet()
  d <- fsfm_data()
  base <- fsfm_base(y ~ 0 + z, d)
  for (alias in c("refuse", "drop")) {
    seen <- NULL
    local_mocked_bindings(
      .fb_sel_bayes_refit = function(base, data, fixed, ...) {
        seen <<- fixed
        stop("recorded", call. = FALSE)
      }
    )
    expect_error(
      fb_select(
        base, ~x1,
        penalty = fb_penalty(term(everything()) ~ elastic_net(lambda = 1,
                                                              alpha = 1)),
        workflow = "penalized_optimizer",
        resamples = fb_resamples(unit = ~site, v = 2L),
        decision = fb_decision(method = "full", metric = "rmse",
                               n_lambda = 5L),
        refit = list(method = "bayes"), protected_alias = alias, seed = 1L
      ),
      "recorded"
    )
    expect_identical(attr(stats::terms(seen), "intercept"), 0L)
  }
})

test_that("each benchmark model is scored under a covariance estimated for it", {
  skip_if_not_installed("lme4")
  d <- .fb_sel_with_seed(21L, {
    d <- data.frame(site = factor(rep(1:20, each = 6L)))
    d$x1 <- stats::rnorm(120L)
    d$y <- 2 * d$x1 + stats::rnorm(20L)[d$site] + stats::rnorm(120L)
    d
  })
  cv <- .fb_sel_cv(d, "y", ~1, ~x1, "site", fb_resamples(unit = ~site, v = 5L),
                   metric = "nlpd")
  score <- stats::setNames(cv$aggregated$score, cv$aggregated$model)
  protected <- fsfm_lme4(y ~ 1 + (1 | site), d, cv$folds)
  full <- fsfm_lme4(y ~ x1 + (1 | site), d, cv$folds)
  expect_equal(score[["protected_only"]], mean(protected[, "nlpd"]),
               tolerance = 1e-4)
  expect_equal(score[["full"]], mean(full[, "nlpd"]), tolerance = 1e-4)
})

test_that("the rmse of row folds is the root mean squared error, with its delta-method standard error", {
  d <- .fb_sel_with_seed(2L, {
    d <- data.frame(x1 = stats::rnorm(60L))
    d$y <- d$x1 + stats::rnorm(60L) * rep(c(0.5, 3), 30L)
    d
  })
  cv <- .fb_sel_cv(d, "y", ~1, ~x1, resamples = fb_resamples(), metric = "rmse")
  residual <- unlist(lapply(cv$folds, function(k) {
    m <- stats::lm(y ~ x1, d[k$train_rows, ])
    d$y[k$assess_rows] - stats::predict(m, d[k$assess_rows, ])
  }))
  rmse <- sqrt(mean(residual^2))
  full <- cv$aggregated[cv$aggregated$model == "full", ]
  expect_equal(full$score, rmse, tolerance = 1e-10)
  expect_equal(full$se, stats::sd(residual^2) / sqrt(60) / (2 * rmse),
               tolerance = 1e-10)
})

test_that("the reml_plugin covariance refuses a residual with a variance per section", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  base <- fsfm_base(y ~ z, fsfm_data(), residual = ~ at(grp):units)
  expect_error(
    fsfm_benchmark(base, ~x1),
    class = "flexybayes_refusal_selection_covariance_not_buildable"
  )
})

test_that("the Bayesian workflow refuses a sectioned residual before any fold is fitted", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  base <- fsfm_base(y ~ z, fsfm_data(), residual = ~ at(grp):units)
  local_mocked_bindings(
    .fb_sel_bayes_refit = function(...) stop("a fit ran", call. = FALSE)
  )
  expect_error(
    fb_select(base, ~x1, resamples = fb_resamples(unit = ~site, v = 2L),
              decision = fb_decision(method = "full"), seed = 1L),
    class = "flexybayes_refusal_selection_base_not_allowlisted"
  )
})

test_that("a row without a response is neither trained on nor scored by the Bayesian workflow", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  d <- fsfm_data()
  d$y[2L] <- NA
  base <- fsfm_base(y ~ z, d, na_action = "augment")
  # A stand-in for the engine: least squares on the rows it is handed with a
  # response, one predictive draw at its fitted mean and residual scale.
  handed <- list()
  local_mocked_bindings(
    .fb_sel_bayes_refit = function(base, data, fixed, ...) {
      handed[[length(handed) + 1L]] <<- data
      stats::lm(fixed, data)
    },
    .fb_sel_posterior_predict_fold = function(fit, assess_rows, data, ...) {
      mu <- stats::predict(fit, data[assess_rows, ])
      list(mu = rbind(unname(mu), unname(mu)), sigma = rep(1, 2L))
    }
  )
  cv <- .fb_sel_bayes_cv(base, ~x1, fb_resamples(unit = ~site, v = 2L),
                         metric = "rmse", seed = 1L, probe_seconds = 0)
  expect_false(anyNA(cv$aggregated$score))
  expect_equal(nrow(cv$rows), 2L * sum(!is.na(d$y)))
  squares <- lapply(cv$folds, function(k) {
    train <- setdiff(seq_len(nrow(d)), which(d$site %in% d$site[k$assess_rows]))
    m <- stats::lm(y ~ z + x1, d[train, ])
    r <- d$y[k$assess_rows] - stats::predict(m, d[k$assess_rows, ])
    tapply(r^2, droplevels(d$site[k$assess_rows]), mean)
  })
  expect_equal(cv$aggregated$score[cv$aggregated$model == "full"],
               sqrt(mean(unlist(squares))), tolerance = 1e-10)
})

test_that("stability subsamples refit the base when the folds do", {
  skip_on_cran()
  skip_if_no_inla()
  skip_if_not_installed("glmnet")
  fsfm_quiet()
  d <- fsfm_data()
  d$year <- factor(rep(1:3, length.out = nrow(d)))
  base <- fsfm_base(y ~ z, d, random = ~ site:year)
  labels <- character(0)
  plug_in <- 0L
  reml <- .fb_sel_reml_components
  local_mocked_bindings(
    .fb_sel_cov_fold_refit = function(base, split, ...) {
      labels <<- c(labels, split$label)
      list(residual = 1, terms = c("site:year" = 0.5), rho = list())
    },
    .fb_sel_reml_components = function(...) {
      plug_in <<- plug_in + 1L
      reml(...)
    }
  )
  sel <- fb_select(
    base, ~ x1 + f,
    penalty = fb_penalty(term(everything()) ~ elastic_net(lambda = 1,
                                                          alpha = 1)),
    workflow = "penalized_optimizer", covariance = "base_model",
    resamples = fb_resamples(unit = ~site, v = 2L),
    decision = fb_decision(method = "full", stability_subsamples = 3L,
                           n_lambda = 5L),
    seed = 1L
  )
  expect_identical(plug_in, 0L)
  expect_identical(labels, c("1", "2", paste0("subsample_", 1:3)))
  expect_identical(
    sel$benchmark$glmnet$stability$covariance_source, "base_model"
  )
})

test_that("a known-covariance term refuses new clusters on the benchmark route, plan included", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  d <- fsfm_data()
  Q <- solve(0.5^abs(outer(1:8, 1:8, "-")))
  dimnames(Q) <- list(levels(d$site), levels(d$site))
  base <- fsfm_base(y ~ z, d, random = ~ vm(site, precision = Q),
                    known_matrices = list(Q = Q))
  refused <- "flexybayes_refusal_selection_new_cluster_not_representable"
  expect_error(fsfm_benchmark(base, ~x1, covariance = "base_model"),
               class = refused)
  expect_error(
    fb_select(base, ~x1,
              penalty = fb_penalty(term(everything()) ~ ridge(scale = 1)),
              workflow = "penalized_optimizer", covariance = "base_model",
              resamples = fb_resamples(unit = ~site, v = 4L), seed = 1L,
              plan = TRUE),
    class = refused
  )
})

test_that("the certificate names the factorisation the folds used", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  d <- fsfm_data()
  d$year <- factor(rep(1:3, length.out = nrow(d)))
  for (random in list(~site, ~ site + year)) {
    sel <- fsfm_benchmark(fsfm_base(y ~ z, d, random = random), ~x1)
    expect_identical(sel$certificate$covariance$whitening$mode, "dense")
    expect_identical(sel$certificate$covariance$builder, "dense_cholesky")
  }
})

test_that("a refit of a run without a resampling unit scores rows, as the run did", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  base <- fsfm_base(y ~ z, fsfm_data())
  sel <- fb_select(base, ~x1, workflow = "unpenalized_benchmark",
                   resamples = fb_resamples(v = 4L), seed = 1L,
                   keep_fold_data = TRUE)
  got <- fb_select_refit(sel, "x1")$scores
  run <- as.data.frame(sel$clusters)
  run <- run[run$model == "full", ]
  expect_identical(got$cluster, run$cluster)
  expect_equal(got$mse, run$mse, tolerance = 1e-12)
  expect_equal(got$nlpd, run$nlpd, tolerance = 1e-12)
})

test_that("a missing value in a candidate refuses by column and row", {
  d <- fsfm_data()
  d$x1[c(3L, 17L)] <- NA
  err <- expect_error(
    .fb_sel_cv(d, "y", ~z, ~x1, "site", fb_resamples(unit = ~site, v = 4L)),
    class = "flexybayes_refusal_selection_fold_not_usable"
  )
  expect_match(conditionMessage(err), "`x1`")
  expect_match(conditionMessage(err), "row\\(s\\) 3, 17")
  # A row with no response is in no fold, so its candidates are not needed.
  d$y[c(3L, 17L)] <- NA
  cv <- .fb_sel_cv(d, "y", ~z, ~x1, "site", fb_resamples(unit = ~site, v = 4L))
  expect_false(anyNA(cv$aggregated$score))
})

test_that("a response written as an expression refuses by code where the folds refit the base", {
  skip_on_cran()
  skip_if_no_inla()
  fsfm_quiet()
  d <- fsfm_data()
  d$y <- d$y - min(d$y) + 1
  base <- fsfm_base(log(y) ~ z, d)
  expect_error(
    fsfm_benchmark(base, ~x1, covariance = "base_model"),
    class = "flexybayes_refusal_selection_base_shape_unreadable"
  )
})
