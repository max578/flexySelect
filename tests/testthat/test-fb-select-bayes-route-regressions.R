# fb_select() on the Bayesian route, up to and after the sampler: the model
# handed to brms, the coefficients read back, and the requests refused before
# anything is fitted.
#
# No Stan program is compiled. Either `brms::brm()` is replaced by a recorder,
# and brms's own `standata()` says what the recorded call means, or the
# reference fit is replaced by draws made from a least-squares fit to the very
# data the reference would have been fitted to. Under a flat prior those
# draws, put back on the scale of the data as supplied, must agree with
# `lm()` on that data whatever columns were standardised on the way.

fbbr_data <- function(seed = 42L, n_site = 20L, per = 10L) {
  withr::with_seed(seed, {
    n <- n_site * per
    d <- data.frame(
      site = factor(rep(sprintf("S%02d", seq_len(n_site)), each = per)),
      trt = factor(rep(c("A", "B", "C"), length.out = n)),
      p1 = stats::rnorm(n),
      x1 = stats::rnorm(n, 50, 10),
      x2 = stats::rnorm(n, 5, 2),
      x3 = stats::rnorm(n, 0, 25)
    )
    d$y <- c(5, 6, 7)[d$trt] + 0.30 * d$x1 + 0.05 * d$x1 * d$x2 +
      0.5 * d$x3 + stats::rnorm(n)
    d
  })
}

# The parsed model with its data and no engine fit behind it.
fbbr_base <- function(d, fixed = y ~ 1 + (1 | site), run_time = 2) {
  fb <- suppressWarnings(
    flexyBayes::fb_from_brms(fixed, data = d, family = "gaussian")
  )
  fb$link <- "identity"
  structure(
    list(
      fb = fb, data = d,
      extras = list(
        fb_terms = fb,
        run_time = run_time,
        call_info = list(
          fixed = fixed, random = NULL, residual = NULL, data_name = "d",
          family = "gaussian", link = "identity", known_matrices = list()
        )
      )
    ),
    class = c("flexybayes_brms", "flexybayes", "list")
  )
}

fbbr_quiet <- function(envir = parent.frame()) {
  withr::local_options(
    flexyBayes.silence_high_missingness_warning = TRUE,
    flexyBayes.silence_default_prior_note = TRUE,
    .local_envir = envir
  )
}

fbbr_ridge <- function(...) fb_penalty(term(everything()) ~ ridge(scale = 1), ...)

fbbr_folds <- function(...) fb_resamples(unit = ~site, v = 4L, ...)

# What fb_select() hands brms, as brms itself reads it.
fbbr_recorded <- function(base, candidates, penalty) {
  call <- NULL
  local_mocked_bindings(
    brm = function(formula, data, ...) {
      call <<- c(list(formula = formula, data = data), list(...))
      stop("recorded")
    },
    .package = "brms"
  )
  try(suppressWarnings(suppressMessages(fb_select(
    base, candidates, penalty = penalty, decision = fb_decision("full"),
    resamples = fbbr_folds(), seed = 1L
  ))), silent = TRUE)
  if (is.null(call)) {
    stop("brms::brm() was not reached")
  }
  sdata <- suppressWarnings(brms::standata(
    call$formula, data = call$data, family = stats::gaussian(),
    prior = call$prior, stanvars = call$stanvars
  ))
  list(call = call, sdata = sdata)
}

# fb_select() with a posterior-threshold decision, the reference posterior
# being least-squares draws on the data the reference fit is given.
fbbr_threshold <- function(base, candidates, penalty, fixed, effect_size) {
  local_mocked_bindings(
    .fb_sel_reference_fit = function(base, candidates, data, ...) {
      list(brms = fbbr_draws(fixed, data))
    },
    .fb_sel_require_adequate = function(...) {
      list(
        verdict = "pass", reasons = character(0), ppc = NULL,
        convergence = TRUE, convergence_reasons = character(0)
      )
    },
    .fb_sel_kappa = function(...) NULL,
    .fb_brms_draws_matrix = function(brmsfit) brmsfit
  )
  sel <- suppressWarnings(suppressMessages(fb_select(
    base, candidates,
    penalty = penalty,
    decision = fb_decision("posterior_threshold", effect_size = effect_size),
    resamples = fbbr_folds(), seed = 1L
  )))
  # Read here, while the draws above stand in for the engine's.
  list(sel = sel, tidy = tidy(sel))
}

# Draws whose mean and covariance are those of the least-squares fit exactly.
fbbr_draws <- function(fixed, data, n_draws = 4000L) {
  fit <- stats::lm(fixed, data)
  k <- length(stats::coef(fit))
  z <- withr::with_seed(1L, matrix(stats::rnorm(n_draws * k), n_draws))
  z <- scale(z, scale = FALSE)
  z <- z %*% solve(chol(stats::cov(z)))
  out <- z %*% chol(stats::vcov(fit)) +
    rep(stats::coef(fit), each = n_draws)
  names <- names(stats::coef(fit))
  names[names == "(Intercept)"] <- "Intercept"
  colnames(out) <- paste0("b_", .fb_pen_brms_coef_names(names))
  out
}

# The estimates of tidy() against lm() on the data as supplied, and each
# retention against the normal probability that lm() implies.
fbbr_expect_lm <- function(run, fixed, d, effect_size) {
  raw <- summary(stats::lm(fixed, d))$coefficients
  td <- run$tidy
  expect_setequal(td$term, rownames(raw))
  raw <- raw[td$term, ]
  expect_equal(td$estimate, unname(raw[, 1L]), tolerance = 1e-6)
  expect_equal(td$std.error, unname(raw[, 2L]), tolerance = 1e-6)
  beyond <- stats::pnorm(-effect_size, raw[, 1L], raw[, 2L]) +
    stats::pnorm(effect_size, raw[, 1L], raw[, 2L], lower.tail = FALSE)
  candidate <- td$role == "candidate"
  expect_identical(td$retained[candidate], unname(beyond > 0.5)[candidate])
}


# --- derived terms ------------------------------------------------------- #

test_that("an interaction beside its own columns is reported on the scale of the data", {
  fbbr_quiet()
  d <- fbbr_data()
  fixed <- y ~ x1 + x2 + x1:x2
  run <- fbbr_threshold(
    fbbr_base(d), ~ x1 + x2 + x1:x2, fbbr_ridge(), fixed, effect_size = 0.2
  )
  fbbr_expect_lm(run, fixed, d, 0.2)
  named <- grep(
    "x1, x2 are read by another term",
    run$sel$certificate$approximations,
    fixed = TRUE
  )
  expect_length(named, 1L)
})

test_that("a power beside its own column is reported on the scale of the data", {
  fbbr_quiet()
  d <- fbbr_data()
  d$y <- 3 + 0.3 * d$x1 + 0.02 * d$x1^2 + d$y / 10
  fixed <- y ~ x1 + I(x1^2)
  run <- fbbr_threshold(
    fbbr_base(d), ~ x1 + I(x1^2), fbbr_ridge(), fixed, effect_size = 0.1
  )
  fbbr_expect_lm(run, fixed, d, 0.1)
})

test_that("a protected term, an offset and a random slope keep the column they read", {
  skip_if_not_installed("brms")
  fbbr_quiet()
  d <- fbbr_data()
  bases <- list(
    y ~ 1 + trt + trt:x1 + (1 | site),
    y ~ 1 + offset(log(x1)) + (1 | site),
    y ~ 1 + (x1 | site)
  )
  for (fixed in bases) {
    seen <- fbbr_recorded(fbbr_base(d, fixed), ~ x1 + x2, fbbr_ridge())
    expect_equal(as.numeric(seen$call$data$x1), d$x1)
    # The other candidate is read nowhere else and is standardised.
    expect_equal(stats::sd(seen$call$data$x2), 1)
  }
})


# --- a base without an intercept ----------------------------------------- #

test_that("the elastic net reaches the candidates of a base without an intercept", {
  skip_if_not_installed("brms")
  fbbr_quiet()
  seen <- fbbr_recorded(
    fbbr_base(fbbr_data(), y ~ 0 + trt + (1 | site)), ~ x1 + x2,
    fb_penalty(term(everything()) ~ elastic_net(lambda = 0.5, alpha = 0.5))
  )
  # brms's `b` vector is the columns of its own design matrix.
  b_vector <- colnames(seen$sdata$X)
  expect_identical(b_vector, c("trtA", "trtB", "trtC", "x1", "x2"))
  expect_identical(b_vector[seen$sdata$cand_idx_1], c("x1", "x2"))
})

test_that("a candidate factor beside no intercept has a prior on every level", {
  skip_if_not_installed("brms")
  fbbr_quiet()
  seen <- fbbr_recorded(
    fbbr_base(fbbr_data(), y ~ 0 + p1 + (1 | site)), ~ trt, fbbr_ridge()
  )
  expect_identical(colnames(seen$sdata$X), c("p1", "trtA", "trtB", "trtC"))
  penalised <- seen$call$prior$coef[seen$call$prior$class == "b"]
  expect_setequal(penalised[nzchar(penalised)], c("trtA", "trtB", "trtC"))

  # The benchmark's penalised path codes the factor the same way in its folds,
  # and is handed blocks over the same three columns.
  handed <- NULL
  local_mocked_bindings(
    .fb_sel_reference_fit = function(...) list(),
    .fb_sel_require_adequate = function(...) list(),
    .fb_sel_kappa = function(...) NULL,
    .fb_select_reference_cv = function(...) list(),
    .fb_select_benchmark = function(blocks, ...) {
      handed <<- blocks
      stop("recorded")
    }
  )
  expect_error(
    fb_select(
      fbbr_base(fbbr_data(), y ~ 0 + p1 + (1 | site)), ~ trt,
      penalty = fbbr_ridge(), decision = fb_decision("full"),
      benchmark = TRUE, resamples = fbbr_folds(), seed = 1L
    ),
    "recorded"
  )
  expect_identical(handed[[1L]]$coef_names, c("trtA", "trtB", "trtC"))
})

test_that("a base without an intercept is fitted to the model it states", {
  fbbr_quiet()
  d <- fbbr_data()
  fixed <- y ~ 0 + p1 + x1 + x2
  run <- fbbr_threshold(
    fbbr_base(d, y ~ 0 + p1 + (1 | site)), ~ x1 + x2, fbbr_ridge(), fixed,
    effect_size = 0.2
  )
  fbbr_expect_lm(run, fixed, d, 0.2)
})


# --- candidates no specification names ----------------------------------- #

test_that("the posterior threshold judges a candidate the penalty does not name", {
  fbbr_quiet()
  d <- fbbr_data()
  fixed <- y ~ x1 + x2 + x3
  run <- fbbr_threshold(
    fbbr_base(d), ~ x1 + x2 + x3,
    fb_penalty(term(x1) ~ ridge(scale = 1)), fixed, effect_size = 0.2
  )
  fbbr_expect_lm(run, fixed, d, 0.2)
  expect_setequal(run$sel$selection$coefficients$coefficient, c("x1", "x2", "x3"))
})

test_that("scope = \"all_fixed\" refuses a candidate the penalty does not name", {
  skip_if_not_installed("brms")
  fbbr_quiet()
  err <- expect_error(
    fb_select(
      fbbr_base(fbbr_data(), y ~ 1 + p1 + (1 | site)), ~ x1 + x2 + x3,
      penalty = fb_penalty(
        term(x1, x2) ~ regularized_horseshoe(p0 = 1, scope = "all_fixed")
      ),
      resamples = fbbr_folds(), seed = 1L, plan = TRUE
    ),
    class = "flexybayes_refusal_penalty_block_targeting_unsupported"
  )
  expect_identical(err$coefficients, "x3")
})

test_that("the refusal of two equal selectors does not say a broader one cannot override", {
  skip_if_not_installed("brms")
  fbbr_quiet()
  plan <- function(...) {
    fb_select(
      fbbr_base(fbbr_data()), ~ x1 + x2, penalty = fb_penalty(...),
      resamples = fbbr_folds(), seed = 1L, plan = TRUE
    )
  }
  # A broad specification written last replaces the narrow one before it.
  blocks <- plan(
    term(x1) ~ laplace(scale = 0.5), term(everything()) ~ ridge(scale = 1)
  )$selection$blocks
  expect_identical(vapply(blocks, `[[`, "", "family"), "ridge")

  err <- expect_error(
    plan(term(x1) ~ laplace(scale = 0.5), term(x1) ~ ridge(scale = 1)),
    class = "flexybayes_refusal_selection_penalty_target_ambiguous"
  )
  expect_no_match(conditionMessage(err), "only when they are narrower")
})


# --- the cost, counted before anything is fitted -------------------------- #

# The number of fits a call asks for: one reference fit, a refit of it per
# fold under the projection, and with `benchmark = TRUE` the protected and
# the reference model per fold, and whatever covariance refits the closed-form
# and optimiser arms make.
test_that("the plan and the budget count the engine fits a penalised run makes", {
  skip_if_not_installed("brms")
  skip_if_not_installed("projpred")
  fbbr_quiet()
  local_mocked_bindings(
    .fb_sel_reference_fit = function(...) stop("the reference fit was reached")
  )
  v <- 4L
  cases <- list(
    list(fb_decision("full"), FALSE, "reml_plugin", 1L),
    list(fb_decision("posterior_threshold", effect_size = 0.1), FALSE,
         "reml_plugin", 1L),
    list(fb_decision("projection", validate_search = FALSE), FALSE,
         "reml_plugin", 1L + v),
    list(fb_decision("full"), TRUE, "reml_plugin", 1L + 2L * v),
    list(fb_decision("projection"), TRUE, "reml_plugin", 1L + 3L * v),
    list(fb_decision("projection"), TRUE, "base_model", 1L + 4L * v)
  )
  for (case in cases) {
    run <- function(...) {
      suppressMessages(fb_select(
        fbbr_base(fbbr_data(), run_time = 2), ~ x1 + x2,
        penalty = fbbr_ridge(), decision = case[[1L]], benchmark = case[[2L]],
        covariance = case[[3L]], resamples = fbbr_folds(), seed = 1L, ...
      ))
    }
    expect_identical(run(plan = TRUE)$selection$cost$n_fits, case[[4L]])
    seconds <- 2 * case[[4L]]
    expect_error(
      run(budget = seconds - 1),
      class = "flexybayes_refusal_penalty_runtime_budget_exceeded"
    )
    expect_error(run(budget = seconds + 1), "the reference fit was reached")
  }
})

test_that("the benchmark's covariance refits are counted beside a penalty-free run", {
  skip_if_not_installed("brms")
  fbbr_quiet()
  local_mocked_bindings(
    .fb_sel_bayes_refit = function(...) stop("a fold was fitted")
  )
  run <- function(...) {
    suppressMessages(fb_select(
      fbbr_base(fbbr_data(), run_time = 2), ~ x1 + x2,
      benchmark = TRUE, covariance = "base_model",
      resamples = fbbr_folds(), seed = 1L, ...
    ))
  }
  # Two models and one refit of the base on each of four folds.
  expect_identical(run(plan = TRUE)$selection$cost$n_fits, 12L)
  expect_error(
    run(budget = 23),
    class = "flexybayes_refusal_penalty_runtime_budget_exceeded"
  )
  expect_error(run(budget = 25), "a fold was fitted")
})


# --- projection requests refused before any fit --------------------------- #

test_that("repeated folds refuse the projection in the plan and before the reference fit", {
  skip_if_not_installed("brms")
  skip_if_not_installed("projpred")
  fbbr_quiet()
  local_mocked_bindings(
    .fb_sel_reference_fit = function(...) stop("the reference fit was reached")
  )
  for (plan in c(TRUE, FALSE)) {
    for (method in c("auto", "projection")) {
      expect_error(
        fb_select(
          fbbr_base(fbbr_data()), ~ x1 + x2, penalty = fbbr_ridge(),
          decision = fb_decision(method), seed = 1L, plan = plan,
          resamples = fbbr_folds(repeats = 2L)
        ),
        class = "flexybayes_refusal_projection_structure_unsupported"
      )
    }
  }
})

test_that("a search size with no room for a candidate refuses before the reference fit", {
  skip_if_not_installed("brms")
  skip_if_not_installed("projpred")
  fbbr_quiet()
  local_mocked_bindings(
    .fb_sel_reference_fit = function(...) stop("the reference fit was reached")
  )
  run <- function(size, plan) {
    fb_select(
      fbbr_base(fbbr_data(), y ~ 1 + p1 + (1 | site)), ~ x1 + x2,
      penalty = fbbr_ridge(), resamples = fbbr_folds(), seed = 1L,
      decision = fb_decision("projection", nterms_max = size), plan = plan
    )
  }
  for (plan in c(TRUE, FALSE)) {
    expect_error(
      run(2L, plan), class = "flexybayes_refusal_selection_decision_invalid"
    )
  }
  expect_error(run(3L, FALSE), "the reference fit was reached")
})


# --- wording ------------------------------------------------------------- #

test_that("the structure table says what was checked, in words a reader has", {
  skip_if_not_installed("brms")
  fbbr_quiet()
  plan <- fb_select(
    fbbr_base(fbbr_data(), y ~ 1 + p1 + (1 | site)), ~ x1 + x2,
    penalty = fbbr_ridge(), resamples = fbbr_folds(), seed = 1L, plan = TRUE
  )
  printed <- paste(utils::capture.output(print(plan)), collapse = "\n")
  expect_no_match(printed, "probe")
  expect_match(printed, "cross-validated over whole groups", fixed = TRUE)

  types <- c(
    "simple", "simple_slope_cor", "simple_slope_uncor", "vm", "ped", "us",
    "fa", "corh", "at_simple", "ar1", "spline", "other"
  )
  reasons <- c(
    vapply(types, function(t) .fb_sel_projpred_random_support(t)$reason, ""),
    .fb_sel_projpred_residual_support("ar1")$reason
  )
  expect_no_match(reasons, "probe|gate|unrun|get_refmodel")
})

test_that("fb_decision() names the argument whose value it does not know", {
  for (arg in c("method", "metric", "rule", "search")) {
    for (value in list("unknown", 1, NA)) {
      expect_error(
        do.call(fb_decision, stats::setNames(list(value), arg)),
        paste0("`", arg, "` should be one of"), fixed = TRUE
      )
    }
  }
})
