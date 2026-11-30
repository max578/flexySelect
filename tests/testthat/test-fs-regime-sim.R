# The causal arm's M3a draws: fs_plant(regime =), the continuous treatment
# and the valid adjustment in fs_effect(), role scoring in fs_score(), and
# layer 2 of the oracle (population algebra against simulation, under the
# large-n rule of plan v0.2 section 3: n = 20 000, 200 replicates, mean
# within 0.01).

# Least-squares slope of the treatment, by lm.fit for speed.
regime_slope_hat <- function(sim, set) {
  x <- cbind(1, sim$truth$causal$treatment, sim$problem$x[, set, drop = FALSE])
  stats::lm.fit(x, sim$problem$y)$coefficients[[2L]]
}

test_that("fs_plant() draws a regime reproducibly and restores the stream", {
  skip_if_not_installed("dagitty")
  set.seed(11L)
  before <- .Random.seed
  a <- fs_plant(regime = "cinelli_1", n = 300L, seed = 5L)
  expect_identical(.Random.seed, before)
  b <- fs_plant(regime = fs_regime("cinelli_1"), n = 300L, seed = 5L)
  expect_identical(a$problem$y, b$problem$y)
  expect_identical(colnames(a$problem$x), "Z")
  expect_identical(a$truth$support, 1L)
  expect_equal(a$truth$beta, 0.5)
  causal <- a$truth$causal
  expect_true(causal$continuous)
  expect_identical(causal$contrast$level, "slope")
  expect_equal(causal$contrast$truth, 0.5)
  expect_identical(causal$valid, "Z")
  expect_null(causal$always)
  expect_length(causal$treatment, 300L)
})

test_that("fs_plant() keeps a generated regime apart from kept data", {
  skip_if_not_installed("dagitty")
  x <- matrix(stats::rnorm(20L), ncol = 2L)
  expect_error(fs_plant(x, regime = "cinelli_1", n = 10L, seed = 1L),
    "only `regime`")
  expect_error(fs_plant(regime = "cinelli_1", n = 1L, seed = 1L), "`n`")
  expect_error(fs_plant(regime = "cinelli_1", n = 10L), "seed")
  expect_error(fs_plant(regime = 3, n = 10L, seed = 1L), "fs_regime")
  expect_error(fs_plant(x, rep(0:1, 5L), effect = 0.2, n = 10L, seed = 1L),
    "`n` belongs")
})

test_that("Model 15 keeps only rows in the band around W = w", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_15", n = 500L, seed = 3L)
  expect_identical(nrow(sim$problem$x), 500L)
  expect_true(all(abs(sim$problem$x[, "W"]) < 0.1))
  expect_identical(sim$truth$causal$always, "W")
})

test_that("a continuous treatment is one slope, equal to lm()'s", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_4", n = 400L, seed = 2L)
  est <- fs_effect(sim, adjust = "all")
  d <- data.frame(y = sim$problem$y, t = sim$truth$causal$treatment,
    sim$problem$x)
  fit <- stats::lm(y ~ t + Z + M, data = d)
  expect_identical(est$level, "slope")
  expect_equal(est$estimate, unname(stats::coef(fit)[["t"]]),
    tolerance = 1e-12)
  expect_equal(est$se, sqrt(diag(stats::vcov(fit)))[["t"]],
    tolerance = 1e-12)
  expect_equal(est$truth, fs_regime("cinelli_4")$effect)
  valid <- fs_effect(sim, adjust = "valid")
  fit_z <- stats::lm(y ~ t + Z, data = d)
  expect_equal(valid$estimate, unname(stats::coef(fit_z)[["t"]]),
    tolerance = 1e-12)
  # Model 7 is identified by the empty set: "valid" fits no control.
  sim7 <- fs_plant(regime = "cinelli_7", n = 400L, seed = 2L)
  expect_equal(fs_effect(sim7, adjust = "valid")$estimate,
    fs_effect(sim7, adjust = "none")$estimate, tolerance = 1e-12)
  # The selection node is held under every adjustment.
  sim15 <- fs_plant(regime = "cinelli_15", n = 400L, seed = 2L)
  d15 <- data.frame(y = sim15$problem$y, t = sim15$truth$causal$treatment,
    sim15$problem$x)
  expect_equal(fs_effect(sim15, adjust = "none")$estimate,
    unname(stats::coef(stats::lm(y ~ t + W, data = d15))[["t"]]),
    tolerance = 1e-12)
})

test_that("a regime with no valid set is declined under adjust = \"valid\"", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_7v", n = 200L, seed = 1L)
  err <- tryCatch(fs_effect(sim, adjust = "valid"), error = identity)
  expect_s3_class(err, "error")
  expect_identical(err$reason_code, "causal_effect_not_identified")
  # It is still generated and can be fitted under any other adjustment.
  expect_identical(nrow(fs_effect(sim, adjust = "all")), 1L)
  x <- matrix(stats::rnorm(400L), ncol = 2L)
  kept <- fs_plant(x, rep(c("a", "b"), 100L), effect = 0.3, seed = 1L)
  expect_error(fs_effect(kept, adjust = "valid"), "regime")
})

test_that("role scores are exactly 0 or 1 for a fixed selection", {
  skip_if_not_installed("dagitty")
  sims <- lapply(1:3, function(s) {
    fs_plant(regime = "cinelli_12", n = 100L, seed = s)
  })
  sc <- fs_score(sims, rep(list("Z"), 3L), by = "role")
  expect_s3_class(sc, "fs_role_score")
  kept <- sc$summary[sc$summary$metric == "kept", ]
  expect_equal(kept$mean[kept$role == "mediator"], c(0, 0))
  expect_equal(kept$mean[kept$role == "mediator_descendant"], c(1, 1))
  expect_true(all(kept$mcse == 0))
  harmful <- sc$summary[sc$summary$metric == "harmful", ]
  expect_equal(harmful$mean, c(1, 1))
  # The support is M, the only control with an edge into Y, so selecting Z
  # alone is one false discovery out of one.
  fdp <- sc$summary[sc$summary$metric == "fdp", ]
  expect_equal(fdp$mean, c(1, 1))

  # An instrument is harmful under the disjunctive label set only.
  sim10 <- fs_plant(regime = "cinelli_10", n = 100L, seed = 1L)
  sc10 <- fs_score(sim10, "Z", by = "role")
  expect_identical(sc10$errors$harmful, c(1L, 0L))
  expect_identical(sc10$errors$label_set, c("disjunctive", "hahn"))

  # Hahn's cell: the six confounders kept, nothing else.
  simh <- fs_plant(regime = "hahn_ric", n = 100L, seed = 1L)
  sch <- fs_score(simh, paste0("W", 1:6), by = "role")
  k <- sch$table
  expect_equal(k$kept[k$role == "confounder"], c(1, 1))
  expect_equal(k$kept[k$role == "outcome_cause"], c(0, 0))
  expect_equal(k$kept[k$role == "spurious"], c(0, 0))
  expect_identical(sch$errors$harmful, c(0L, 0L))
  expect_error(fs_score(fs_plant(matrix(stats::rnorm(400L), ncol = 2L),
    rep(c("a", "b"), 100L), effect = 0.3, seed = 1L), 1L, by = "role"),
    "regime")
})

test_that("layer 2: simulated slopes match the population algebra", {
  skip_on_cran()
  skip_if_not_installed("dagitty")
  # For every preset, the mean least-squares slope over 200 draws of
  # 20 000 rows is within 0.01 of the population coefficient, with and
  # without the control the verdict is about, and under the first valid
  # set where there is one. Model 15 holds W throughout, as its sample is
  # selected on W.
  for (nm in names(.fs_regime_presets)) {
    r <- fs_regime(nm)
    base <- if (is.null(r$select)) character(0L) else r$select$node
    sets <- list(base, union(base, r$control))
    if (r$identified) {
      sets <- c(sets, list(union(base, r$sets[[1L]])))
    }
    hats <- vapply(seq_len(200L), function(s) {
      sim <- fs_plant(regime = r, n = 20000L, seed = 1000L + s)
      vapply(sets, function(set) regime_slope_hat(sim, set), numeric(1L))
    }, numeric(length(sets)))
    hats <- matrix(hats, nrow = length(sets))
    for (j in seq_along(sets)) {
      expect_lt(abs(mean(hats[j, ]) - .fs_regime_slope(r, sets[[j]])), 0.01)
    }
  }
})

test_that("controls change precision in the direction the paper states", {
  skip_on_cran()
  skip_if_not_installed("dagitty")
  # Cinelli et al. (2024), p.1077 and p.1080: Z cuts the outcome's variance
  # in Models 8 and 13, so the slope's SE falls; Z cuts the treatment's
  # variance in Models 9 and 14, so it rises. 3-MCSE rule on the mean SE.
  direction <- c(cinelli_8 = -1, cinelli_13 = -1, cinelli_9 = 1,
    cinelli_14 = 1)
  for (nm in names(direction)) {
    sims <- lapply(seq_len(200L), function(s) {
      fs_plant(regime = nm, n = 2000L, seed = 2000L + s)
    })
    none <- fs_effect(sims, adjust = "none")$se
    # Model 13 also has the mediator M among the columns, so Z is named.
    with_z <- fs_effect(sims, adjust = "selected",
      selections = rep(list("Z"), length(sims)))$se
    diff <- with_z - none
    mcse <- stats::sd(diff) / sqrt(length(diff))
    expect_gt(direction[[nm]] * mean(diff), 3 * mcse)
  }
})
