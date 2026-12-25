# Selection on a base fitted with an offset.

# A 144-row, 24-site design with an offset varying inside every site. The
# same model written with the offset subtracted from the response is the
# reference: a Gaussian offset and a subtracted response are one likelihood.
.off_sel_data <- function() {
  set.seed(20260912L)
  J <- 24L
  m <- 6L
  d <- data.frame(site = factor(rep(sprintf("S%02d", seq_len(J)), each = m)))
  per_site <- function() stats::setNames(stats::rnorm(J), levels(d$site))
  clay <- per_site()
  rain <- per_site()
  noise <- per_site()
  d$clay <- as.numeric(clay[as.character(d$site)])
  d$rain <- as.numeric(rain[as.character(d$site)])
  d$noise <- as.numeric(noise[as.character(d$site)])
  d$plot_z <- stats::rnorm(nrow(d))
  d$o <- stats::rnorm(nrow(d), 0, 1.5)
  u <- stats::setNames(stats::rnorm(J, sd = 0.6), levels(d$site))
  d$yield <- 3 + 0.8 * d$clay + 0.5 * d$rain + 0.2 * d$plot_z +
    as.numeric(u[as.character(d$site)]) + d$o + stats::rnorm(nrow(d), sd = 0.7)
  d
}

.off_sel_bases <- function(d) {
  d_w <- d
  d_w$yield <- d$yield - d$o
  fit <- function(f, data) {
    suppressMessages(flexybayes(
      f, random = ~ site, data = data, backend = "inla", verbose = FALSE
    ))
  }
  list(
    offset = fit(yield ~ plot_z + offset(o), d),
    subtracted = fit(yield ~ plot_z, d_w),
    ignored = fit(yield ~ plot_z, d),
    d_w = d_w
  )
}

.off_expect_refusal <- function(expr, code, pattern = NULL) {
  err <- tryCatch(expr, error = function(e) e)
  expect_s3_class(err, paste0("flexybayes_refusal_", code))
  if (!is.null(pattern)) {
    expect_match(conditionMessage(err), pattern, fixed = TRUE)
  }
  invisible(err)
}

test_that("fb_select()'s benchmark and optimiser read the base's offset", {
  # Offset base against subtracted base (2026-09-13): the GLS scores and
  # their standard errors, and every glmnet ridge coefficient (660 rows) and
  # score, were identical to 0. Leaving the offset out moved the GLS score
  # from 1.249 to 2.102 and a ridge coefficient by 0.48.
  skip_if_no_inla()
  skip_if_not_installed("glmnet")
  skip_on_cran()
  skip_if_not_long_tier()
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  d <- .off_sel_data()
  bases <- .off_sel_bases(d)
  rs <- fb_resamples(unit = ~ site, v = 6L)
  run <- function(base, ...) {
    fb_select(
      base,
      candidates = ~ clay + rain + noise,
      resamples = rs,
      seed = 20260912L,
      ...
    )
  }

  gls <- lapply(bases[1:3], run, workflow = "unpenalized_benchmark")
  expect_equal(gls$offset$scores$score, gls$subtracted$scores$score,
               tolerance = 1e-10)
  expect_equal(gls$offset$scores$se, gls$subtracted$scores$se,
               tolerance = 1e-10)
  expect_gt(max(abs(gls$offset$scores$score - gls$ignored$scores$score)), 0.5)

  pen <- fb_penalty(term(everything()) ~ ridge(scale = 1))
  opt <- lapply(bases[1:3], run, penalty = pen, workflow = "penalized_optimizer")
  expect_equal(
    opt$offset$benchmark$glmnet$coefficients$estimate,
    opt$subtracted$benchmark$glmnet$coefficients$estimate,
    tolerance = 1e-10
  )
  expect_equal(opt$offset$scores$score, opt$subtracted$scores$score,
               tolerance = 1e-10)
  expect_gt(
    max(abs(opt$offset$benchmark$glmnet$coefficients$estimate -
      opt$ignored$benchmark$glmnet$coefficients$estimate)),
    0.1
  )
})

test_that("projection refuses an offset base, and the other layers carry it", {
  # The absorption layer's working response is y - o exactly; one INLA fold
  # refit of the offset base agreed with the subtracted refit to 6.7e-9 on
  # the coefficients and its held-out fitted values sat above the
  # subtracted refit's by the offset, within 7.3e-5 (2026-09-13).
  skip_if_no_inla()
  skip_on_cran()
  skip_if_not_long_tier()
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  d <- .off_sel_data()
  bases <- .off_sel_bases(d)

  gate <- .fb_sel_structure_gate(bases$offset$fb)
  expect_identical(
    gate$verdict[gate$feature == "offset: offset(o)"],
    "unrun"
  )
  .off_expect_refusal(
    .fb_sel_require_projectable(bases$offset$fb),
    "projection_structure_unsupported",
    "offset: offset(o)"
  )
  expect_identical(
    .fb_select_resolve_decision(fb_decision(), gate)$decision$method,
    "full"
  )

  X <- stats::model.matrix(~ plot_z, d)
  absorbed <- .fb_sel_absorb_fit(bases$offset, X = X)
  expect_equal(absorbed$y_working, d$yield - d$o, tolerance = 1e-12)
  .off_expect_refusal(
    .fb_sel_absorb_fit(bases$offset, X = X, offset = d$o),
    "selection_offset_absorbed_twice"
  )

  base_n <- .fb_sel_bayes_normalise_base(bases$offset)
  spec <- .fb_sel_bayes_base_spec(base_n)
  fixed <- .fb_sel_bayes_fixed(
    spec$response, spec$protected_labels, c("clay", "rain"), spec$offsets
  )
  expect_identical(
    deparse(fixed),
    "yield ~ plot_z + clay + rain + offset(o)"
  )
  fold <- d
  fold$yield[1:30] <- NA
  refit <- .fb_sel_bayes_refit(base_n, fold, fixed, "inla", na_action = "augment")
  fold_w <- bases$d_w
  fold_w$yield[1:30] <- NA
  refit_w <- .fb_sel_bayes_refit(
    .fb_sel_bayes_normalise_base(bases$subtracted),
    fold_w,
    .fb_sel_bayes_fixed("yield", "plot_z", c("clay", "rain")),
    "inla",
    na_action = "augment"
  )
  expect_lt(max(abs(coef(refit) - coef(refit_w))), 1e-6)
  expect_lt(
    max(abs(fitted(refit)[1:30] - fitted(refit_w)[1:30] - d$o[1:30])),
    1e-3
  )
})

