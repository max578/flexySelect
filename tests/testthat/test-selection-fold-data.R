# fb_select_fold_data(), fb_select_path() and fb_select_refit() on machines
# without INLA or Stan.
#
# The base is the parsed model with its data and no engine fit behind it: the
# folds of these workflows read nothing else. The expected values are written
# out from the training covariance V = residual * I + site * Z Z', inverted
# with solve(), and the path from a coordinate descent written here. The refit
# estimates V with its own columns as fixed effects, so its variances are
# checked against lme4's restricted maximum likelihood.

fold_data_run <- function(workflow = "unpenalized_benchmark", ...) {
  withr::local_options(
    flexyBayes.silence_high_missingness_warning = TRUE,
    flexyBayes.silence_default_prior_note = TRUE
  )
  d <- withr::with_seed(4L, {
    d <- data.frame(site = factor(rep(sprintf("s%02d", 1:8), each = 6L)))
    for (v in paste0("x", 1:4)) {
      d[[v]] <- stats::rnorm(48L)
    }
    d$y <- 1 + 0.6 * d$x1 - 0.3 * d$x2 + stats::rnorm(8L)[d$site] +
      stats::rnorm(48L)
    d
  })
  fb <- suppressWarnings(
    flexyBayes::fb_from_asreml(y ~ 1, random = ~site, data = d)
  )
  fb$family <- "gaussian"
  fb$link <- "identity"
  base <- structure(
    list(fb = fb, data = d, extras = list(
      call_info = list(fixed = y ~ 1, random = ~site, family = "gaussian")
    )),
    class = c("flexybayes_inla", "flexybayes", "list")
  )
  sel <- fb_select(base, ~ x1 + x2 + x3 + x4, workflow = workflow,
                   resamples = fb_resamples(unit = ~site, v = 4L),
                   seed = 1L, keep_fold_data = TRUE, ...)
  list(sel = sel, data = d)
}

net_run <- function() {
  fold_data_run(
    "penalized_optimizer",
    penalty = fb_penalty(
      term(everything()) ~ elastic_net(lambda = 1, alpha = 1)
    )
  )
}

# The covariance of `rows`, from a fold's variance components.
site_covariance <- function(fold, d, rows) {
  z <- outer(as.character(d$site[rows]), as.character(d$site[rows]), "==")
  fold$components$residual * diag(length(rows)) +
    fold$components$terms[["site"]] * z
}

# The support of the elastic net that minimises
# b'Gb / 2 - c'b + lambda * (alpha * |b| + (1 - alpha) / 2 * b^2).
net_support <- function(g, c, lambda, alpha) {
  b <- numeric(length(c))
  for (iteration in 1:2000) {
    for (j in seq_along(b)) {
      r <- c[[j]] - sum(g[j, -j] * b[-j])
      b[[j]] <- sign(r) * max(abs(r) - lambda * alpha, 0) /
        (g[j, j] + lambda * (1 - alpha))
    }
  }
  paste(names(c)[b != 0], collapse = ";")
}


test_that("the whitened and reduced fold data give the least squares of V", {
  run <- fold_data_run()
  folds <- fb_select_fold_data(run$sel)
  expect_named(folds, as.character(1:4))
  expect_setequal(unlist(lapply(folds, `[[`, "assess_rows")), 1:48)
  for (fold in folds) {
    train <- fold$train_rows
    vi <- solve(site_covariance(fold, run$data, train))
    raw <- as.matrix(run$data[train, paste0("x", 1:4)])
    x <- scale(raw)
    expect_equal(unname(fold$centre), unname(colMeans(raw)))
    expect_equal(unname(fold$scale), unname(apply(raw, 2L, stats::sd)))
    y <- run$data$y[train]
    one <- rep(1, length(train))
    expect_equal(crossprod(fold$whitened$x_candidate, fold$whitened$y),
                 crossprod(x, vi %*% y), ignore_attr = TRUE)
    expect_equal(crossprod(fold$whitened$x_protected), one %*% vi %*% one,
                 ignore_attr = TRUE)
    p <- vi - vi %*% one %*% t(one) %*% vi / sum(vi)
    expect_equal(crossprod(fold$reduced$x), t(x) %*% p %*% x,
                 ignore_attr = TRUE)
    expect_equal(crossprod(fold$reduced$x, fold$reduced$y), t(x) %*% p %*% y,
                 ignore_attr = TRUE)
    # Whole sites are held out, so the training rows say nothing about them.
    expect_equal(fold$v_assess,
                 site_covariance(fold, run$data, fold$assess_rows),
                 ignore_attr = TRUE)
  }
})

test_that("the refit is generalised least squares scored on the held-out sites", {
  skip_if_not_installed("lme4")
  run <- fold_data_run()
  folds <- fb_select_fold_data(run$sel)
  fit <- fb_select_refit(run$sel, c("x1", "x3"))
  expect_identical(nrow(fit$not_identified), 0L)
  for (label in names(folds)) {
    fold <- folds[[label]]
    train <- fold$train_rows
    x <- scale(as.matrix(run$data[c("x1", "x3")]),
               center = fold$centre[c("x1", "x3")],
               scale = fold$scale[c("x1", "x3")])
    x <- cbind(1, x)
    reml <- lme4::lmer(
      y ~ x1 + x3 + (1 | site), data = run$data[train, ],
      control = lme4::lmerControl(optCtrl = list(ftol_abs = 1e-12, xtol_abs = 1e-12))
    )
    fold$components <- list(
      residual = stats::sigma(reml)^2,
      terms = c(site = lme4::VarCorr(reml)$site[[1L]])
    )
    vi <- solve(site_covariance(fold, run$data, train))
    beta <- solve(t(x[train, ]) %*% vi %*% x[train, ],
                  t(x[train, ]) %*% vi %*% run$data$y[train])
    got <- fit$coefficients[fit$coefficients$fold == label, ]
    expect_identical(got$term, c("(Intercept)", "x1", "x3"))
    expect_equal(got$estimate, drop(beta), tolerance = 1e-5, ignore_attr = TRUE)
    for (site in unique(as.character(run$data$site[fold$assess_rows]))) {
      rows <- which(run$data$site == site)
      e <- run$data$y[rows] - drop(x[rows, ] %*% beta)
      v <- site_covariance(fold, run$data, rows)
      nlpd <- (length(rows) * log(2 * pi) + log(det(v)) +
                 sum(e * solve(v, e))) / 2
      row <- fit$scores[fit$scores$cluster == site, ]
      expect_equal(row$mse, mean(e^2), tolerance = 1e-5)
      expect_equal(row$nlpd, nlpd / length(rows), tolerance = 1e-5)
    }
  }
})

test_that("`folds` restricts all three functions to the folds named", {
  skip_if_not_installed("glmnet")
  run <- net_run()
  expect_named(fb_select_fold_data(run$sel, folds = c("3", "1")), c("3", "1"))
  all <- fb_select_refit(run$sel, "x1")
  some <- fb_select_refit(run$sel, "x1", folds = c("2", "4"))
  expect_identical(unique(some$scores$fold), c("2", "4"))
  for (part in c("scores", "coefficients")) {
    want <- all[[part]][all[[part]]$fold %in% c("2", "4"), ]
    expect_equal(some[[part]], want, ignore_attr = TRUE)
  }
  expect_identical(unique(fb_select_path(run$sel, folds = "2")$fold), "2")
})

test_that("the path is the elastic net's on the grid and at the alpha asked for", {
  skip_if_not_installed("glmnet")
  run <- net_run()
  folds <- fb_select_fold_data(run$sel)
  for (alpha in c(1, 0.5)) {
    path <- fb_select_path(run$sel, alpha = alpha, n_lambda = 6L,
                           lambda_min_ratio = 0.01)
    expect_identical(attr(path, "alpha"), alpha)
    expect_gt(length(unique(path$support)), 3L)
    for (label in names(folds)) {
      reduced <- folds[[label]]$reduced
      g <- crossprod(reduced$x)
      c <- crossprod(reduced$x, reduced$y)[, 1L]
      got <- path[path$fold == label, ]
      expect_equal(got$s, 0.01^((0:5) / 5))
      expect_equal(got$lambda, max(abs(c)) / alpha * 0.01^((0:5) / 5))
      # At the first point every coefficient is on the edge of zero.
      want <- vapply(got$lambda[-1L], function(l) net_support(g, c, l, alpha),
                     character(1L))
      expect_identical(got$support, c("", want))
      expect_identical(got$n_support,
                       lengths(strsplit(got$support, ";", fixed = TRUE)))
    }
  }
})
