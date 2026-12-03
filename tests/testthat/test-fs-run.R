# fs_run(): the plan of an fs_study, run. The oracle is the hand loop of the
# study-interface note (B1), written with the engine verbs fs_plant(),
# fs_benchmark(), fs_effect() and fs_effect_ademp() on the seeds the plan
# derives: fs_run() may only route, so its numbers must equal the loop's.
# The exact costs come from fs_adjustment(), tested against Henckel et al.
# (2022) Table 2 in test-fs-adjustment.R.

perf_cols <- c("bias", "bias_mcse", "emp_se", "emp_se_mcse", "rmse",
  "coverage")

# The B1 loop for one regime mechanism and one arm, with today's verbs.
hand_arm <- function(study, k, arm) {
  m <- study$mechanisms[[k]]
  seeds <- .fs_study_seeds(study, k)
  sims <- lapply(seeds$replicates, function(s) {
    fs_plant(regime = m$regime, n = m$args$n, seed = s,
      protect = m$args$protect %||% TRUE)
  })
  if (arm %in% study$methods) {
    bm <- fs_benchmark(sims, arm, seed = .fs_run_method_seed(seeds$bench,
      arm))
    sel <- lapply(bm$results, `[[`, "selected")
    eff <- fs_effect(sims, adjust = "selected", selections = sel)
  } else if (arm == "optimal") {
    o <- attr(fs_adjustment(m$regime), "optimal")
    eff <- fs_effect(sims, adjust = "selected",
      selections = rep(list(o), length(sims)))
  } else {
    eff <- fs_effect(sims, adjust = arm)
  }
  fs_effect_ademp(eff)
}

run_row <- function(run, k, arm) {
  label <- run$study$mechanisms[[k]]$label
  run$performance[run$performance$mechanism == label &
    run$performance$arm == arm, , drop = FALSE]
}


# Equivalence with the hand loop -----------------------------------------------

test_that("fs_run() equals the B1 hand loop on every mechanism and arm", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("ncvreg")
  study <- fs_study(
    aims = "Equivalence with the hand loop.",
    data = list(
      fs_grid("near_instrument", n = c(80L, 200L), "Z->Y" = c(0, 0.2)),
      fs_grid("cinelli_8", n = 120L)
    ),
    methods = c("mcp", "scad"),
    target = "effect",
    n_sim = 12L,
    seed = 20261203L
  )
  run <- fs_run(study)
  arms <- c(study$methods, study$references)
  for (k in seq_along(study$mechanisms)) {
    for (arm in arms) {
      expect_equal(run_row(run, k, arm)[, perf_cols],
        hand_arm(study, k, arm)[, perf_cols], tolerance = 1e-12,
        ignore_attr = TRUE,
        label = paste(study$mechanisms[[k]]$label, arm))
    }
  }
  expect_identical(run$hash, study$hash)
})


test_that("the optimal reference differs from the valid one in cinelli_8", {
  skip_if_not_installed("dagitty")
  # In cinelli_8 the valid set is {} and the optimal set is {Z}.
  study <- fs_study(aims = "Optimal against valid.",
    data = fs_grid("cinelli_8", n = 150L), target = "effect",
    references = c("valid", "optimal"), n_sim = 30L, seed = 7L)
  run <- fs_run(study)
  v <- run_row(run, 1L, "valid")
  o <- run_row(run, 1L, "optimal")
  expect_false(isTRUE(all.equal(v$emp_se, o$emp_se)))
  known <- study$known
  expect_lt(known$se[known$reference == "optimal"],
    known$se[known$reference == "valid"])
})


# Seeds ------------------------------------------------------------------------

test_that("a method that uses its seed equals the hand loop", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("glmnet")
  # The lasso's cross-validation folds depend on the seed, so a wrong
  # method seed changes its selections; hahn_ric has 30 controls.
  study <- fs_study(aims = "A seeded method.",
    data = fs_grid("hahn_ric", n = c(150L, 250L)), methods = "lasso",
    target = "effect", references = "none", n_sim = 6L, seed = 14L)
  run <- fs_run(study)
  for (k in 1:2) {
    expect_equal(run_row(run, k, "lasso")[, perf_cols],
      hand_arm(study, k, "lasso")[, perf_cols], tolerance = 1e-12,
      ignore_attr = TRUE)
  }
})


test_that("adding a method leaves another method's numbers unchanged", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("glmnet")
  data <- fs_grid("hahn_ric", n = 150L)
  one <- fs_run(fs_study(aims = "One method.", data = data,
    methods = "lasso", target = "effect", references = "none",
    n_sim = 6L, seed = 11L))
  two <- fs_run(fs_study(aims = "Two methods.", data = data,
    methods = c("marginal_bh", "lasso"), target = "effect",
    references = "none", n_sim = 6L, seed = 11L))
  pick <- function(run) {
    e <- run$estimates
    e[e$arm == "lasso", c("mechanism", "replicate", "estimate", "se")]
  }
  expect_equal(pick(one), pick(two), ignore_attr = TRUE)
})


test_that("the caller's random-number generator is left as it was", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "RNG.", data = fs_grid("cinelli_1", n = 60L),
    methods = "marginal_bh", target = "effect", references = "none",
    n_sim = 3L, seed = 5L)
  old_kind <- RNGkind()
  set.seed(99L)
  before <- .Random.seed
  fs_run(study)
  expect_identical(RNGkind(), old_kind)
  expect_identical(.Random.seed, before)
})


# Status rows ------------------------------------------------------------------

test_that("declined cells stay as status rows and are counted", {
  # group_lasso fits Gaussian responses only, so it declines a Poisson one.
  study <- fs_study(aims = "Declines are kept.",
    data = fs_grid(fs_design, n = 80L, p = 8L, n_true = 2L, r2 = 0.5,
      family = "poisson"),
    methods = c("marginal_bh", "group_lasso"), n_sim = 4L, seed = 3L)
  run <- fs_run(study)
  expect_identical(nrow(run$status), 8L)
  gl <- run$status[run$status$arm == "group_lasso", ]
  expect_true(all(gl$status == "declined"))
  expect_true(all(gl$reason_code == "selection_method_family_unsupported"))
  cells <- run$cells[run$cells$arm == "group_lasso", ]
  expect_identical(cells$run, 4L)
  expect_identical(cells$declined, 4L)
  expect_identical(cells$selected, 0L)
})


test_that("a non-identified regime declines the valid and optimal arms", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "No valid set.",
    data = fs_grid("cinelli_10", n = 80L), target = "effect",
    references = c("none", "valid", "optimal"), n_sim = 3L, seed = 4L)
  run <- fs_run(study)
  st <- run$status
  for (arm in c("valid", "optimal")) {
    expect_true(all(st$status[st$arm == arm] == "declined"))
    expect_true(all(st$reason_code[st$arm == arm] ==
      "causal_effect_not_identified"))
  }
  expect_true(all(st$status[st$arm == "none"] == "selected"))
})


test_that("a replicate whose estimate fails is a failed row, not a stop", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "Failures are kept.",
    data = fs_grid("cinelli_1", n = 60L), target = "effect",
    references = "none", n_sim = 4L, seed = 6L)
  calls <- 0L
  real <- fs_effect
  local_mocked_bindings(fs_effect = function(...) {
    calls <<- calls + 1L
    if (calls == 2L) {
      stop("planted failure")
    }
    real(...)
  })
  run <- fs_run(study)
  expect_identical(run$status$status, c("selected", "failed", "selected",
    "selected"))
  expect_identical(run$status$message[2L], "planted failure")
  expect_identical(run$performance$n_sim, 3L)
})


# What is known before the run -------------------------------------------------

test_that("a reference's known RMSE is the exact one of fs_adjustment()", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "Known RMSE.",
    data = fs_grid("near_instrument", n = c(60L, 300L)), target = "effect",
    n_sim = 5L, seed = 8L)
  run <- fs_run(study)
  for (k in 1:2) {
    lab <- study$mechanisms[[k]]$label
    kn <- study$known[study$known$mechanism == lab, ]
    for (ref in study$references) {
      expect_equal(run_row(run, k, ref)$rmse_known,
        kn$rmse[kn$reference == ref], tolerance = 1e-12, label = ref)
    }
  }
})


test_that("a selector's known RMSE is that of the sets it chose, by hand", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("ncvreg")
  n <- 70L
  # Z -> Y = 0.4, so that MCP keeps Z in some replicates and not in others.
  study <- fs_study(aims = "Cost of the choice.",
    data = fs_grid("near_instrument", n = n, "Z->Y" = 0.4), methods = "mcp",
    target = "effect", references = "none", n_sim = 10L, seed = 9L)
  run <- fs_run(study)
  # Hand algebra of the near-instrument regime (a = 0.8, g = 0.4, b = 0.5):
  # adjusting for {Z} is unbiased with variance (1 - b^2 - g^2 - 2abg) /
  # ((n - 4)(1 - a^2)); adjusting for {} has bias ag and variance
  # (1 - (b + ag)^2) / (n - 3).
  a <- 0.8
  g <- 0.4
  b <- 0.5
  mse_z <- (1 - b^2 - g^2 - 2 * a * b * g) / ((n - 4) * (1 - a^2))
  mse_none <- (a * g)^2 + (1 - (b + a * g)^2) / (n - 3)
  st <- run$status[run$status$arm == "mcp", ]
  kept_z <- st$n_selected == 1L
  expect_true(any(kept_z) && !all(kept_z))
  expected <- sqrt(mean(ifelse(kept_z, mse_z, mse_none)))
  expect_equal(run_row(run, 1L, "mcp")$rmse_known, expected,
    tolerance = 1e-12)
})


test_that("the generator check flags a reference off its exact value", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "Generator check.",
    data = fs_grid("near_instrument", n = 200L), target = "effect",
    references = c("none", "valid"), n_sim = 60L, seed = 10L)
  clean <- fs_run(study)
  expect_false(any(clean$checks$flag))
  expect_true(all(abs(clean$checks$bias_z) < 4))
  # A wrong closed form for "none", about ten Monte Carlo SEs off.
  bad <- study
  bad$known$bias[bad$known$reference == "none"] <-
    bad$known$bias[bad$known$reference == "none"] + 0.15
  run <- fs_run(bad)
  ch <- run$checks
  expect_true(ch$flag[ch$arm == "none"])
  expect_false(ch$flag[ch$arm == "valid"])
  st <- run$status
  expect_true(all(st$status[st$arm == "none"] == "generator_flag"))
  expect_true(all(st$status[st$arm == "valid"] == "selected"))
})


# Target support ---------------------------------------------------------------

test_that("a support study equals fs_ademp() of the hand benchmark", {
  study <- fs_study(aims = "Support.",
    data = fs_grid(fs_design, n = 100L, p = 10L, n_true = 3L,
      r2 = c(0.3, 0.6)),
    methods = c("marginal_bh", "forward_stepwise"), n_sim = 6L, seed = 12L)
  run <- fs_run(study)
  for (k in 1:2) {
    m <- study$mechanisms[[k]]
    seeds <- .fs_study_seeds(study, k)
    sims <- lapply(seeds$replicates, function(s) {
      do.call(fs_design, c(m$args, list(seed = s)))
    })
    for (id in study$methods) {
      bm <- fs_benchmark(sims, id, seed = .fs_run_method_seed(seeds$bench,
        id))
      hand <- fs_ademp(bm, "Support.", sims,
        mechanism = rep(m$label, length(sims)))$performance
      got <- run$performance[run$performance$mechanism == m$label &
        run$performance$method == id, ]
      expect_equal(got$estimate, hand$estimate, tolerance = 1e-12)
      expect_equal(got$mcse, hand$mcse, tolerance = 1e-12)
    }
  }
})


test_that("print and summary show the plan hash and the counts", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "Printing.", data = fs_grid("cinelli_1", n = 60L),
    methods = "marginal_bh", target = "effect", references = "none",
    n_sim = 3L, seed = 13L)
  run <- fs_run(study)
  expect_output(print(run), substr(study$hash, 1L, 8L))
  s <- summary(run)
  expect_s3_class(s, "summary.fs_run")
  expect_output(print(s), "Generator check")
  expect_identical(sum(s$cells$run), 6L)
})


test_that("fs_run() refuses anything but an fs_study", {
  expect_error(fs_run(list()), "must be an fs_study")
})


test_that("a user's fs_method runs as fs_benchmark() runs it by hand", {
  mine <- fs_method("top_two", "Two largest marginal correlations",
    run = function(problem, tuning) {
      r <- abs(stats::cor(problem$x, problem$y))[, 1L]
      list(selected = order(r, decreasing = TRUE)[1:2], scores = r)
    },
    output = "ranking")
  study <- fs_study(aims = "Mine.",
    data = fs_grid(fs_design, n = 100L, p = 10L, n_true = 3L,
      r2 = c(0.3, 0.6)),
    methods = list("marginal_bh", mine), n_sim = 5L, seed = 14L)
  run <- fs_run(study)
  expect_true(all(run$status$status[run$status$arm == "top_two"] ==
    "selected"))
  for (k in 1:2) {
    m <- study$mechanisms[[k]]
    seeds <- .fs_study_seeds(study, k)
    sims <- lapply(seeds$replicates, function(s) {
      do.call(fs_design, c(m$args, list(seed = s)))
    })
    bm <- fs_benchmark(sims, mine, seed = .fs_run_method_seed(seeds$bench,
      "top_two"))
    hand <- fs_ademp(bm, "Mine.", sims,
      mechanism = rep(m$label, length(sims)))$performance
    got <- run$performance[run$performance$mechanism == m$label &
      run$performance$method == "top_two", ]
    expect_equal(got$estimate, hand$estimate, tolerance = 1e-12)
  }
  # The registered arm is as it was without the user's method.
  alone <- fs_run(fs_study(aims = "Mine.",
    data = fs_grid(fs_design, n = 100L, p = 10L, n_true = 3L,
      r2 = c(0.3, 0.6)),
    methods = "marginal_bh", n_sim = 5L, seed = 14L))
  keep <- run$performance$method == "marginal_bh"
  expect_equal(run$performance$estimate[keep], alone$performance$estimate,
    tolerance = 1e-12)
})
