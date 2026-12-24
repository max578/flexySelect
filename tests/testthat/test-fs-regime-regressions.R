# A regime whose sample is selected on a node, the refusal of an unknown
# preset name, and what a draw records about its regime.

test_that("the valid set of a selected sample is valid with the selection node", {
  skip_if_not_installed("dagitty")
  # Cinelli model 15: rows are kept in a band on W, so W is in every fit and
  # opens X -> Z -> W <- U -> Y. The empty set then has the bias of their
  # equation A.62, and {Z} blocks the path.
  r <- fs_regime("cinelli_15")
  expect_identical(unname(r$sets), list("Z"))
  expect_true(r$identified)
  expect_output(print(r), "adjusting for {Z}, with W", fixed = TRUE)
  k <- as.list(r$coef)
  b_zw <- k[["X->Z"]] * k[["Z->W"]]
  bias <- -b_zw * k[["U->W"]] * k[["U->Y"]] / (1 - b_zw^2)
  known <- fs_study("model 15", fs_grid("cinelli_15", n = 200L),
    methods = character(0L), target = "effect", n_sim = 2L, seed = 1L)$known
  expect_equal(known$bias[known$reference == "none"], bias, tolerance = 1e-12)
  expect_equal(known$bias[known$reference == "valid"], 0, tolerance = 1e-12)
  expect_true(known$valid[known$reference == "valid"])
})

test_that("adjust = \"valid\" fits the blocking control of a selected sample", {
  skip_if_not_installed("dagitty")
  sim <- fs_plant(regime = "cinelli_15", n = 300L, seed = 2L)
  d <- data.frame(y = sim$problem$y, t = sim$truth$causal$treatment,
    sim$problem$x)
  fit <- stats::lm(y ~ t + Z + W, data = d)
  est <- fs_effect(sim, adjust = "valid")
  expect_equal(est$estimate, stats::coef(fit)[["t"]], tolerance = 1e-10)
  expect_equal(est$se, sqrt(stats::vcov(fit)["t", "t"]), tolerance = 1e-10)
})

test_that("an unknown preset name is refused by name", {
  err <- tryCatch(fs_regime("cinelli_77"), error = identity)
  expect_identical(err$reason_code, "causal_regime_invalid")
  expect_match(conditionMessage(err), "`cinelli_77` is not a preset",
    fixed = TRUE)
  expect_match(conditionMessage(err), "fs_regimes()", fixed = TRUE)
})

test_that("regimes that differ in their coefficients are separate mechanisms", {
  skip_if_not_installed("dagitty")
  sims <- unlist(lapply(c(0, 0.3), function(b) {
    r <- fs_regime("cinelli_1", coef = c("Z->Y" = b))
    lapply(1:3, function(s) {
      fs_plant(regime = r, n = 60L, seed = s, protect = FALSE)
    })
  }), recursive = FALSE)
  bench <- fs_benchmark(sims, methods = "marginal_bh", seed = 1L)
  data <- fs_ademp(bench, aims = "two strengths", sims = sims)$data
  expect_identical(data$n_sims, c(3L, 3L))
  expect_length(unique(data$mechanism), 2L)
})
