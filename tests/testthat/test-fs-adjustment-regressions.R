# The optimal adjustment set when the treatment has no effect on the outcome,
# and when there are too many controls to search. Every expected value is
# hand algebra on unit-variance nodes.

null_dag <- "dag { C1 -> X C2 -> X C1 -> Y C2 -> Y P -> Y }"
null_coef <- c("C1->X" = 0.6, "C2->X" = 0.3, "C1->Y" = 0.4, "C2->Y" = 0.5,
  "P->Y" = 0.3)

# One valid set, {Z}, a hidden cause of the outcome, and 11 further causes of
# the treatment: 12 controls, over the default search limit of 10.
wide_regime <- function(estimand = "total") {
  v <- paste0("V", 1:11)
  dag <- paste("dag { U [latent] Z -> X U -> Z U -> Y X -> Y",
    paste(v, "-> X", collapse = " "), "}")
  coef <- c("Z->X" = 0.5, "U->Z" = 0.5, "U->Y" = 0.5, "X->Y" = 0.3,
    stats::setNames(rep(0.1, 11L), paste0(v, "->X")))
  fs_regime(dag, coef, estimand = estimand)
}

test_that("with no path from treatment to outcome, the optimal set is valid", {
  skip_if_not_installed("dagitty")
  # C1 and C2 confound a null effect and P causes the outcome only. A set is
  # valid when it holds C1 and C2. Given both, X and Y are independent, so
  # avar = var(Y | S) / var(X | S), smallest with P in the set:
  # (1 - 0.16 - 0.25 - 0.09) / (1 - 0.36 - 0.09).
  tab <- fs_adjustment(fs_regime(null_dag, null_coef))
  expect_identical(tab$set[tab$optimal], "{C1, C2, P}")
  expect_true(tab$valid[tab$optimal])
  expect_equal(tab$bias[tab$optimal], 0, tolerance = 1e-12)
  expect_equal(tab$avar[tab$optimal], 0.5 / 0.55, tolerance = 1e-12)
  expect_setequal(attr(tab, "optimal"), c("C1", "C2", "P"))
})

test_that("with no causal path, the marked set has the least valid variance when a descendant of the outcome is observed", {
  skip_if_not_installed("dagitty")
  # Z confounds a null effect and D is a child of Y. {Z} and {Z, D} separate
  # X from Y, and D lowers var(Y | S): with y2 = var(Y | Z) = 0.75 and
  # cov(Y, D | Z) = 0.6 y2, var(D | Z) = 1 - 0.36 * 0.25.
  r <- fs_regime("dag { Z -> X Z -> Y Y -> D }",
    c("Z->X" = 0.5, "Z->Y" = 0.5, "Y->D" = 0.6))
  tab <- fs_adjustment(r)
  expect_identical(tab$set[which(tab$optimal)], "{Z, D}")
  expect_true(tab$valid[which(tab$optimal)])
  expect_equal(min(tab$avar[tab$valid]),
    (0.75 - (0.6 * 0.75)^2 / (1 - 0.36 * 0.25)) / 0.75, tolerance = 1e-12)
  expect_equal(tab$avar[which(tab$optimal)], min(tab$avar[tab$valid]))
})

test_that("a null effect with many controls has the outcome's causes as its optimal set", {
  skip_if_not_installed("dagitty")
  v <- paste0("V", 1:11)
  r <- fs_regime(paste("dag { Z -> X Z -> Y W -> Y",
    paste(v, "-> X", collapse = " "), "}"),
    c("Z->X" = 0.5, "Z->Y" = 0.5, "W->Y" = 0.5,
      stats::setNames(rep(0.1, 11L), paste0(v, "->X"))))
  tab <- fs_adjustment(r)
  expect_setequal(attr(tab, "optimal"), c("Z", "W"))
  expect_true(tab$valid[which(tab$optimal)])
  # var(Y | Z, W) = 0.5 and var(X | Z) = 0.75.
  expect_equal(tab$avar[which(tab$optimal)], 0.5 / 0.75, tolerance = 1e-12)
})

test_that("the optimal reference of a study is unbiased for a null effect", {
  skip_if_not_installed("dagitty")
  r <- fs_regime(null_dag, null_coef, roles = c(C1 = "confounder",
    C2 = "confounder", P = "outcome_cause"))
  study <- fs_study("null effect", fs_grid(r, n = 100L),
    methods = character(0L), target = "effect", n_sim = 2L, seed = 1L)
  k <- study$known[study$known$reference == "optimal", ]
  expect_identical(k$set, "{C1, C2, P}")
  expect_equal(k$bias, 0, tolerance = 1e-12)
  sim <- fs_plant(regime = r, n = 100L, seed = 1L)
  cost <- fs_score(sim, c("C1", "C2", "P"), by = "role")$cost
  expect_equal(cost$var_ratio, 1, tolerance = 1e-12)
})

test_that("an optimal set that was not searched for is reported as unknown", {
  skip_if_not_installed("dagitty")
  tab <- fs_adjustment(wide_regime())
  # {Z} is valid, so whether it is the optimal set is unknown; the empty set
  # leaves U open and cannot be.
  expect_identical(tab$optimal[tab$set == "{Z}"], NA)
  expect_identical(tab$optimal[tab$set == "{}"], FALSE)
  expect_null(attr(tab, "optimal"))
})

test_that("a run does not call an identified regime without a valid set", {
  skip_if_not_installed("dagitty")
  row_of <- function(estimand) {
    study <- fs_study("optimal arm", fs_grid(wide_regime(estimand), n = 60L),
      methods = character(0L), references = "optimal", target = "effect",
      n_sim = 2L, seed = 1L)
    fs_run(study)$status
  }
  total <- row_of("total")
  expect_identical(total$status, rep("declined", 2L))
  expect_identical(total$reason_code,
    rep("causal_optimal_set_not_determined", 2L))
  expect_match(total$message, "has a valid adjustment set", all = TRUE)
  direct <- row_of("direct")
  expect_identical(direct$reason_code,
    rep("causal_optimal_set_not_determined", 2L))
  expect_match(direct$message, "direct effect", all = TRUE)
  expect_true("causal_optimal_set_not_determined" %in%
    fb_refusals()$reason_code)
})
