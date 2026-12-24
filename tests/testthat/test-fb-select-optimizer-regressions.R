# fb_select(workflow = "penalized_optimizer") and "unpenalized_benchmark": what
# the result, its tidiers, its plan and its certificate say about the run.
#
# The base is the parsed model with its data and no engine fit behind it: the
# folds of these two workflows read nothing else. The expected values come
# from the stored coefficients, from base R, or from a solver written here.

fsor_quiet <- function(envir = parent.frame()) {
  withr::local_options(
    flexyBayes.silence_high_missingness_warning = TRUE,
    flexyBayes.silence_default_prior_note = TRUE,
    .local_envir = envir
  )
}

fsor_base <- function(d, run_time = NULL) {
  fb <- suppressWarnings(
    flexyBayes::fb_from_asreml(y ~ 1, random = ~site, data = d)
  )
  fb$family <- "gaussian"
  fb$link <- "identity"
  structure(
    list(
      fb = fb,
      data = d,
      extras = list(
        run_time = run_time,
        call_info = list(fixed = y ~ 1, random = ~site, family = "gaussian")
      )
    ),
    class = c("flexybayes_inla", "flexybayes", "list")
  )
}

fsor_data <- function(seed = 101L, n_site = 20L, per = 8L, noise = 0.6) {
  withr::with_seed(seed, {
    n <- n_site * per
    d <- data.frame(site = factor(rep(sprintf("S%02d", seq_len(n_site)),
                                      each = per)))
    for (v in paste0("x", 1:4)) {
      d[[v]] <- stats::rnorm(n)
    }
    d$f <- factor(sample(c("A", "B", "C"), n, TRUE))
    d$g <- factor(sample(c("dry", "low, wet"), n, TRUE))
    d$y <- 2 + 1.2 * d$x1 + 1.5 * (d$f == "B") - 1.5 * (d$f == "C") +
      1.5 * d$x2^2 + 2 * (d$g == "low, wet") +
      stats::rnorm(n_site, sd = 0.8 * noise)[as.integer(d$site)] +
      stats::rnorm(n, sd = noise)
    d
  })
}

fsor_lasso <- function(...) {
  fb_penalty(term(everything()) ~ laplace(scale = 1), ...)
}

fsor_select <- function(d, candidates, penalty = fsor_lasso(),
                        workflow = "penalized_optimizer", v = 5L,
                        run_time = NULL, ...) {
  fb_select(
    fsor_base(d, run_time), candidates,
    penalty = penalty, workflow = workflow,
    resamples = fb_resamples(unit = ~site, v = v), seed = 1L, ...
  )
}

# The candidate coefficients of every fold at the chosen point.
fsor_chosen <- function(sel) {
  tab <- as.data.frame(sel$benchmark$glmnet$coefficients)
  tab[
    tab$arm == "benchmark" & tab$role == "candidate" &
      tab$lambda_index == sel$benchmark$glmnet$selection$selected_lambda_index,
  ]
}

fsor_printed <- function(x) {
  paste(utils::capture.output(print(x)), collapse = "\n")
}


# --- the support --------------------------------------------------------- #

test_that("tidy() retains the factor and interaction columns the optimiser holds", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  for (penalty in list(
    fsor_lasso(),
    fb_penalty(term(everything()) ~ group_lasso(scale = 1))
  )) {
    sel <- fsor_select(fsor_data(), ~ x1 + x3 + f + x4:f, penalty = penalty)
    at <- fsor_chosen(sel)
    held <- tapply(at$estimate != 0, at$term, any)
    td <- tidy(sel)
    td <- td[td$role == "candidate", ]
    expect_true(all(held[c("fB", "fC")]))
    expect_identical(td$retained, as.logical(held[td$term]))
  }
})

test_that("a column whose name holds a comma and a space keeps its name in the support", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  sel <- fsor_select(fsor_data(), ~ x1 + x3 + poly(x2, 2) + g)
  at <- fsor_chosen(sel)
  n_held <- tapply(at$estimate != 0, at$term, sum)
  expect_true(all(n_held[c("poly(x2, 2)2", "glow, wet")] == 5L))

  expect_setequal(sel$selection$chosen_terms, names(n_held)[n_held > 0L])
  expect_identical(sel$selection$chosen_size, sum(n_held > 0L))
  counts <- sel$selection$candidate_availability
  expect_identical(counts$n_selected, as.integer(n_held[counts$column]))

  # Along the path, per fold and column.
  tab <- as.data.frame(sel$benchmark$glmnet$coefficients)
  tab <- tab[tab$arm == "benchmark" & tab$role == "candidate", ]
  points <- attr(tidy(sel), "support_path")
  key <- function(d, column) paste(d$fold, d$lambda_index, d[[column]])
  expect_identical(
    points$in_support,
    (tab$estimate != 0)[match(key(points, "column"), key(tab, "term"))]
  )
  # The frozen support each fold's refit would hold.
  frozen <- .fb_sel_value_supports(sel$benchmark$glmnet, sel$folds)
  for (label in names(frozen)) {
    expect_setequal(
      frozen[[label]], at$term[at$fold == label & at$estimate != 0]
    )
  }
})

test_that("the Bayesian refit holds the poly() columns each fold selected", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  skip_if_no_inla()
  fsor_quiet()
  d <- fsor_data()
  base <- flexyBayes::flexybayes(y ~ 1, random = ~site, data = d,
                                 backend = "inla", verbose = FALSE)
  sel <- fb_select(
    base, ~ x1 + poly(x2, 2),
    penalty = fsor_lasso(), workflow = "penalized_optimizer",
    resamples = fb_resamples(unit = ~site, v = 2L), seed = 1L,
    refit = list(method = "bayes", n_draws = 200)
  )
  at <- fsor_chosen(sel)
  at <- at[at$estimate != 0, ]
  expect_true("poly(x2, 2)2" %in% at$term)
  expect_setequal(
    paste(sel$value$supports$fold, sel$value$supports$column),
    paste(at$fold, at$term)
  )
  expect_true(is.finite(sel$value$summary$elpd))
})

test_that("the chosen set is named a union, with the folds that hold each column", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  # Pure noise beside one signal, at the minimum rule: folds disagree.
  d <- fsor_data(seed = 4L, noise = 2)
  d$y <- d$y - 1.5 * d$x2^2
  sel <- fsor_select(
    d, ~ x1 + x2 + x3 + x4, decision = fb_decision(rule = "min")
  )
  at <- fsor_chosen(sel)
  n_held <- tapply(at$estimate != 0, at$term, sum)
  # The example has a column that some folds hold and others do not.
  expect_true(any(n_held > 0L & n_held < 5L))

  expect_match(sel$selection$label, "union over the folds", fixed = TRUE)
  out <- fsor_printed(sel)
  for (column in names(n_held)[n_held > 0L]) {
    expect_match(
      out, paste0(column, " in ", n_held[[column]], " of 5"), fixed = TRUE
    )
  }
  td <- tidy(sel)
  td <- td[td$role == "candidate", ]
  expect_identical(td$folds_selected, as.integer(n_held[td$term]))
})


# --- the penalty --------------------------------------------------------- #

test_that("scaling = \"none\" penalises the columns as supplied", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  d <- fsor_data(seed = 7L)
  d$x1 <- d$x1 * 10
  d$x2 <- d$x2 / 10
  d$y <- 0.05 * d$x1 + 4 * d$x2 + 0.3 * d$x3 +
    withr::with_seed(8L, stats::rnorm(nrow(d), sd = 0.5))
  names_x <- paste0("x", 1:4)
  penalty <- fsor_lasso(scaling = "none")
  sel <- fsor_select(d, ~ x1 + x2 + x3 + x4, penalty = penalty,
                     keep_fold_data = TRUE)
  tab <- as.data.frame(sel$benchmark$glmnet$coefficients)
  tab <- tab[tab$arm == "benchmark" & tab$role == "candidate", ]

  # The lasso 0.5 ||z - A b||^2 + lambda ||b||_1 on each fold's whitened raw
  # columns, the intercept projected out, by cyclic coordinate descent.
  cd_lasso <- function(A, z, lambda) {
    b <- rep(0, ncol(A))
    size <- colSums(A^2)
    for (sweep_i in seq_len(500L)) {
      for (j in seq_along(b)) {
        rho <- sum(A[, j] * (z - A[, -j, drop = FALSE] %*% b[-j]))
        b[[j]] <- sign(rho) * max(abs(rho) - lambda, 0) / size[[j]]
      }
    }
    b
  }
  for (fold in fb_select_fold_data(sel)) {
    rows <- fold$train_rows
    same_site <- outer(d$site[rows], d$site[rows], "==")
    v <- fold$components$terms[[1L]] * same_site +
      diag(fold$components$residual, length(rows))
    root <- t(chol(v))
    one <- forwardsolve(root, rep(1, length(rows)))
    clear <- function(m) {
      stats::lm.fit(cbind(one), forwardsolve(root, m))$residuals
    }
    A <- clear(as.matrix(d[rows, names_x]))
    z <- clear(d$y[rows])
    lambda_max <- max(abs(crossprod(A, z)))
    expect_equal(
      sel$benchmark$glmnet$selection$lambda_max[[fold$fold]], lambda_max,
      tolerance = 1e-8
    )
    s <- sel$benchmark$glmnet$path_grid$s
    index <- c(6L, 12L)
    for (i in index) {
      got <- tab[tab$fold == fold$fold & tab$lambda_index == i, ]
      expect_equal(
        got$estimate[match(names_x, got$term)],
        cd_lasso(A, z, lambda_max * s[[i]]),
        tolerance = 1e-5
      )
    }
  }
})

test_that("scaling = \"none\" reaches the stability subsamples", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  d <- fsor_data(seed = 7L)
  run <- function(d) {
    fsor_select(
      d, ~ x1 + x3, penalty = fsor_lasso(scaling = "none"),
      decision = fb_decision(stability_subsamples = 2L)
    )$benchmark$glmnet$stability$coefficients
  }
  # Under a penalty on the column as supplied, a rescaled column changes the
  # path, so the fitted effect of a column is not the same after rescaling.
  scaled <- d
  scaled$x1 <- d$x1 / 100
  raw <- run(d)
  moved <- run(scaled)
  effect <- raw$estimate[raw$term == "x1"]
  effect_moved <- moved$estimate[moved$term == "x1"] / 100
  expect_gt(max(abs(effect - effect_moved)), 0.1)
})

test_that("a candidate written ~ none() is fitted unpenalised and retained", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  d <- fsor_data()
  named <- fsor_select(d, ~ x1 + x3 + x4, penalty = fb_penalty(
    term(everything()) ~ laplace(scale = 1), term(x3) ~ none()
  ))
  td <- tidy(named)
  expect_true(td$retained[td$term == "x3"])
  expect_false("x3" %in% named$selection$chosen_terms)

  # At the top of the path every penalised column is out, so the fold's model
  # is generalised least squares on the intercept and x3 as supplied.
  record <- named$certificate$covariance$folds
  tab <- as.data.frame(named$benchmark$glmnet$coefficients)
  tab <- tab[tab$arm == "benchmark" & tab$lambda_index == 1L, ]
  for (split in named$folds) {
    rows <- split$train_rows
    fold <- record[[match(split$label, vapply(record, function(r) {
      as.character(r$fold)
    }, character(1L)))]]
    v <- fold$terms[[1L]] * outer(d$site[rows], d$site[rows], "==") +
      diag(fold$residual, length(rows))
    x <- cbind(1, d$x3[rows])
    beta <- solve(crossprod(x, solve(v, x)), crossprod(x, solve(v, d$y[rows])))
    expect_equal(
      tab$estimate[tab$fold == split$label & tab$term == "x3"], beta[[2L]],
      tolerance = 1e-8
    )
  }
})

test_that("a candidate no specification names is reported as retained", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  sel <- fsor_select(
    fsor_data(), ~ x1 + x3 + x4,
    penalty = fb_penalty(term(x1, x4) ~ laplace(scale = 1))
  )
  td <- tidy(sel)
  expect_true(td$retained[td$term == "x3"])
  expect_match(fsor_printed(sel), "unpenalised, in every fold: x3",
               fixed = TRUE)
})

test_that("a penalty that leaves every candidate unpenalised refuses as malformed", {
  fsor_quiet()
  expect_error(
    fsor_select(fsor_data(), ~ x1 + x3,
                penalty = fb_penalty(term(everything()) ~ none())),
    class = "flexybayes_refusal_selection_penalty_spec_malformed"
  )
})


# --- the rule ------------------------------------------------------------ #

test_that("the tolerance rule allows a loss of the minimum plus the tolerance", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  # A response on a small scale, so the log density loss is negative.
  d <- fsor_data()
  d$y <- d$y / 100
  tolerance <- c(nlpd = 0.05, rmse = 0.001)
  for (metric in names(tolerance)) {
    allowed <- tolerance[[metric]]
    sel <- fsor_select(
      d, ~ x1 + x2 + x3 + f + g + I(x2^2),
      decision = fb_decision(metric = metric, rule = "tolerance",
                             tolerance = allowed)
    )
    pick <- sel$benchmark$glmnet$selection
    scores <- as.data.frame(pick$scores)
    if (identical(metric, "nlpd")) {
      expect_lt(min(scores$score), 0)
    }
    expect_equal(pick$threshold, min(scores$score) + allowed, tolerance = 1e-12)
    inside <- scores[scores$score <= min(scores$score) + allowed, ]
    expect_identical(
      pick$selected_lambda_index,
      inside$lambda_index[[which.min(inside$complexity)]]
    )
  }
})

test_that("an error that stops the path is raised as itself, not as an absent provider", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  penalty <- fb_penalty(
    term(x1) ~ laplace(scale = 1), term(x3) ~ ridge(scale = 1)
  )
  expect_error(
    fsor_select(fsor_data(), ~ x1 + x3, penalty = penalty),
    class = "flexybayes_refusal_selection_penalty_blocks_not_expressible"
  )
})


# --- the plan and the budget --------------------------------------------- #

test_that("plan = TRUE fits nothing under workflow = \"unpenalized_benchmark\"", {
  fsor_quiet()
  testthat::local_mocked_bindings(
    .fb_sel_cv = function(...) stop("a fold was fitted")
  )
  for (covariance in c("reml_plugin", "base_model")) {
    plan <- fsor_select(
      fsor_data(), ~ x1 + x3, penalty = NULL,
      workflow = "unpenalized_benchmark", covariance = covariance,
      plan = TRUE
    )
    expect_s3_class(plan, "fb_select_plan")
    expect_identical(plan$selection$workflow, "unpenalized_benchmark")
    # One refit of the base per fold, or none.
    expect_identical(
      plan$selection$cost$n_fits,
      if (identical(covariance, "base_model")) 5L else 0L
    )
  }
})

test_that("the optimiser's plan counts the engine fits the call makes", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  cost <- function(...) {
    fsor_select(fsor_data(), ~ x1 + x3, plan = TRUE, run_time = 2, ...)
  }
  closed <- cost()
  expect_identical(closed$selection$cost$n_fits, 0L)
  expect_identical(closed$selection$cost$seconds, 0)
  expect_match(fsor_printed(closed), "no engine model is fitted", fixed = TRUE)
  refitted <- cost(covariance = "base_model")$selection$cost
  expect_identical(refitted$n_fits, 5L)
  expect_identical(refitted$seconds, 10)
})

test_that("budget refuses before a base-model covariance refits the base", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  testthat::local_mocked_bindings(
    .fb_sel_cv = function(...) stop("a fold was fitted")
  )
  for (workflow in c("penalized_optimizer", "unpenalized_benchmark")) {
    penalty <- if (identical(workflow, "penalized_optimizer")) fsor_lasso()
    run <- function(budget) {
      fsor_select(
        fsor_data(), ~ x1 + x3, penalty = penalty, workflow = workflow,
        covariance = "base_model", run_time = 2, budget = budget
      )
    }
    # Five refits at two seconds each.
    expect_error(
      run(9.9), "5 engine refits",
      class = "flexybayes_refusal_penalty_runtime_budget_exceeded"
    )
    expect_error(run(10), "a fold was fitted")
  }
})


# --- what is printed and certified --------------------------------------- #

test_that("print() and glance() give the loss of the point the optimiser chose", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  sel <- fsor_select(
    fsor_data(noise = 2), ~ x1 + x2 + x3 + x4,
    decision = fb_decision(metric = "rmse")
  )
  rows <- sel$assessment_predictions
  # The root of the mean over sites of each site's mean squared error, with
  # its delta-method standard error.
  mse <- tapply(rows$residual, rows$unit, function(r) mean(r^2))
  rmse <- sqrt(mean(mse))
  g <- glance(sel)
  expect_equal(g$loss_selected, rmse, tolerance = 1e-12)
  expect_equal(
    g$loss_selected_se,
    stats::sd(mse) / sqrt(length(mse)) / (2 * rmse),
    tolerance = 1e-12
  )
  # The two models differ, so one cannot stand for the other.
  expect_false(isTRUE(all.equal(g$loss_full, g$loss_selected)))

  out <- fsor_printed(sel)
  expect_match(
    out, paste0("chosen point   : ", round(rmse, 4L)), fixed = TRUE
  )
  expect_match(out, "every candidate, by generalised least squares",
               fixed = TRUE)
})

test_that("an optimiser run's certificate states what that run did", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  d <- fsor_data()
  sel <- fsor_select(d, ~ x1 + f)
  cert <- sel$certificate
  expect_null(sel$reference)
  # No Bayesian arm ran, and the covariance was plugged in.
  said <- paste(fsor_printed(sel), fsor_printed(cert),
                unlist(lapply(cert$benchmark, `[[`, "equivalence_reason")))
  expect_false(any(grepl("integrated over", said, fixed = TRUE)))
  expect_false(any(grepl("Bayesian route integrates", said, fixed = TRUE)))
  for (arm in cert$benchmark) {
    expect_identical(arm$equivalence_level, "no_identity_expected")
  }
  # The folds standardise the factor's columns as they do every other, and
  # the penalty reads no count of units.
  expect_identical(cert$approximations, character(0))
  map <- cert$design$column_map
  dummy <- as.numeric(d$f == "B")
  expect_equal(map$scale[map$column == "fB"], stats::sd(dummy))
  expect_equal(map$centre[map$column == "fB"], mean(dummy))
})

test_that("a grouped path records the version of the package that solved it", {
  fsor_quiet()
  sel <- fsor_select(
    fsor_data(), ~ x1 + f,
    penalty = fb_penalty(term(everything()) ~ group_lasso(scale = 1))
  )
  version <- as.character(utils::packageVersion("flexySelect"))
  expect_identical(sel$certificate$benchmark$glmnet$provider_version, version)
  expect_identical(sel$certificate$provider_versions, list(flexySelect = version))
})

test_that("printed plans, certificates and refusals use the package's public terms", {
  skip_if_not_installed("glmnet")
  fsor_quiet()
  d <- fsor_data()
  plan <- fsor_printed(fsor_select(d, ~ x1 + x3, plan = TRUE))
  expect_match(plan, "flexySelect selection plan", fixed = TRUE)

  cert <- fsor_printed(fsor_select(d, ~ x1 + x3)$certificate)
  expect_match(cert, "contract version 5", fixed = TRUE)
  expect_false(grepl("SPEC", cert, fixed = TRUE))

  refusal <- tryCatch(
    .fb_sel_glmnet_assert_family("adaptive"), error = conditionMessage
  )
  expect_false(grepl("0\\.13\\.0|gates|release", refusal))

  gate <- data.frame(feature = "s(x)", verdict = "refused", reason = "")
  resolved <- .fb_select_resolve_decision(fb_decision(), gate)
  expect_identical(resolved$decision$method, "full")
  expect_false(grepl("gate is red", resolved$reason, fixed = TRUE))
})


# --- a Bayesian result --------------------------------------------------- #

test_that("tidy() finds the coefficients whose names brms rewrites", {
  set.seed(3L)
  n <- 300L
  d <- data.frame(
    x1 = stats::rnorm(n, 2, 3),
    dose = factor(rep(c("none", "low dose", "high-dose"), length.out = n),
                  levels = c("none", "low dose", "high-dose"))
  )
  d$y <- 2 * d$x1 + 0.4 * d$x1^2 + 3 * (d$dose == "low dose") -
    2 * (d$dose == "high-dose") + stats::rnorm(n)
  candidates <- ~ x1 + I(x1^2) + dose
  # Draws with exactly the least squares mean and covariance on the scale x1
  # has in the reference model's data stand for the posterior.
  resolved <- .fb_select_resolve_penalty(
    list(data = d), candidates,
    fb_penalty(term(everything()) ~ ridge(scale = 10)), character(0),
    workflow = "bayes"
  )
  z <- resolved$reference_data$x1
  x <- cbind(stats::model.matrix(~dose, d), z, d$x1^2)
  m <- stats::lm.fit(x, d$y)
  covariance <- chol2inv(qr.R(m$qr)) * sum(m$residuals^2) / m$df.residual
  white <- scale(matrix(stats::rnorm(400L * 5L), 400L), scale = FALSE)
  white <- white %*% solve(chol(stats::cov(white)))
  draws <- sweep(white %*% chol(covariance), 2L, m$coefficients, "+")
  # The names brms gives these coefficients.
  colnames(draws) <- paste0(
    "b_", c("Intercept", "doselowdose", "dosehighMdose", "x1", "Ix1E2")
  )
  testthat::local_mocked_bindings(
    .fb_brms_draws_matrix = function(brmsfit) draws
  )
  fit <- structure(list(), class = "brmsfit")
  decision <- .fb_sel_posterior_threshold(
    fit, resolved$blocks,
    fb_decision("posterior_threshold", effect_size = 0.1)
  )
  expect_identical(decision$chosen_size, 4L)
  sel <- structure(
    list(
      workflow = "bayes", decision = "posterior_threshold",
      column_map = resolved$column_map, selection = decision,
      blocks = resolved$blocks, reference = list(brms = fit)
    ),
    class = "fb_select"
  )
  td <- tidy(sel)
  expect_true(all(td$retained))
  # The same model on the scientific scale, by lm().
  want <- summary(stats::lm(y ~ x1 + I(x1^2) + dose, data = d))$coefficients
  expect_equal(td$estimate, unname(want[td$term, "Estimate"]),
               tolerance = 1e-8)
  expect_equal(td$std.error, unname(want[td$term, "Std. Error"]),
               tolerance = 1e-8)
})
