# fs_adjustment(): the population cost of each adjustment set, checked
# against printed numbers (Henckel, Perkovic and Maathuis 2022, Table 2;
# Steiner and Kim 2016, eqs. 4 and 7), against closed forms derived here
# by hand, against an exhaustive search for the optimal set, and against
# simulated estimates.
#
# The package computes every answer from the implied covariance of the
# regime. These tests build their expected values another way: the raw
# covariance (I - A)^-T (I - A)^-1 for Henckel's model, and printed
# formulas or hand algebra on standardised path coefficients elsewhere.

# The row of a cost table holding a given set, whatever the order of its
# members.
row_of <- function(tab, set) {
  which(vapply(tab$controls, function(s) setequal(s, set), logical(1L)))
}


# Printed numbers ---------------------------------------------------------------

test_that("Henckel et al.'s Table 2 is reproduced (p.589)", {
  skip_if_not_installed("dagitty")
  # Figure 2b: A -> B <- C, A -> X <- D, X -> Y <- C, every error variance
  # 1 and every unlisted coefficient 1 (Example 5, pp.588-589). Case (i):
  # a_ba = 0.5, a_xa = 0.25, a_yx = 2. Case (ii): a_xa = 0.7, a_yc = 0.5.
  nodes <- c("A", "C", "D", "B", "X", "Y")
  edges <- c("A->B", "C->B", "A->X", "D->X", "X->Y", "C->Y")
  base <- stats::setNames(rep(1, length(edges)), edges)
  sets <- list("C", c("B", "C"), c("A", "C"), character(0L), c("A", "B"),
    "A")
  cases <- list(
    i = list(coef = replace(base, c("A->B", "A->X", "X->Y"),
      c(0.5, 0.25, 2)),
      printed = c(0.48, 0.49, 0.5, 0.97, 0.75, 1)),
    ii = list(coef = replace(base, c("A->X", "C->Y"), c(0.7, 0.5)),
      printed = c(0.4, 0.45, 0.5, 0.5, 0.56, 0.62))
  )
  dag <- "dag { A -> B C -> B A -> X D -> X X -> Y C -> Y }"
  for (nm in names(cases)) {
    raw <- cases[[nm]]$coef
    # Raw covariance with unit error variances, then standardised paths.
    a <- matrix(0, 6L, 6L, dimnames = list(nodes, nodes))
    parts <- strsplit(edges, "->", fixed = TRUE)
    from <- vapply(parts, `[[`, character(1L), 1L)
    to <- vapply(parts, `[[`, character(1L), 2L)
    a[cbind(from, to)] <- raw
    ia <- solve(diag(6L) - a)
    s_raw <- crossprod(ia)
    sd_raw <- sqrt(diag(s_raw))
    std <- raw * sd_raw[from] / sd_raw[to]
    r <- fs_regime(dag, coef = stats::setNames(std, edges))
    tab <- fs_adjustment(r)
    rows <- vapply(sets, function(s) row_of(tab, s), integer(1L))
    # Back to the raw scale: avar scales with var(Y) / var(X).
    got <- tab$avar[rows] * s_raw["Y", "Y"] / s_raw["X", "X"]
    # Printed to two decimals.
    expect_lte(max(abs(got - cases[[nm]]$printed)), 0.006)
    expect_true(all(tab$valid[rows]), info = nm)
    # {C} is O(X, Y): cn = {Y}, pa(cn) = {X, C}, forb = {X, Y}.
    expect_identical(attr(tab, "optimal"), "C", info = nm)
    expect_identical(which(tab$optimal), row_of(tab, "C"), info = nm)
    # {B} alone opens X <- A -> B <- C -> Y.
    expect_false(tab$valid[row_of(tab, "B")], info = nm)
  }
})

test_that("Steiner and Kim's correlated-confounder bias holds (eq. 7)", {
  skip_if_not_installed("dagitty")
  # Treatment X = a_c C + a_u U + e, outcome Y = tau X + b_c C + b_u U + e,
  # cor(C, U) = rho through the edge U -> C, U hidden, all standardised.
  # Initial bias a_c b_c + a_u b_u + a_c rho b_u + a_u rho b_c; after
  # adjusting for C, a_u b_u (1 - rho^2) / (1 - (a_c + a_u rho)^2).
  dag <- "dag { U [latent] U -> C C -> X U -> X X -> Y C -> Y U -> Y }"
  settings <- list(
    c(a_c = 0.5, a_u = 0.3, rho = 0.4, b_c = 0.3, b_u = 0.4, tau = 0.2),
    c(a_c = 0.7, a_u = -0.2, rho = 0.3, b_c = 0.2, b_u = 0.5, tau = 0.1),
    c(a_c = 0.3, a_u = 0.4, rho = -0.5, b_c = -0.3, b_u = 0.3, tau = 0)
  )
  for (k in settings) {
    r <- fs_regime(dag, coef = c("U->C" = k[["rho"]], "C->X" = k[["a_c"]],
      "U->X" = k[["a_u"]], "X->Y" = k[["tau"]], "C->Y" = k[["b_c"]],
      "U->Y" = k[["b_u"]]))
    tab <- fs_adjustment(r)
    with(as.list(k), {
      expect_equal(tab$bias[tab$set == "{}"],
        a_c * b_c + a_u * b_u + a_c * rho * b_u + a_u * rho * b_c,
        tolerance = 1e-12)
      expect_equal(tab$bias[tab$set == "{C}"],
        a_u * b_u * (1 - rho^2) / (1 - (a_c + a_u * rho)^2),
        tolerance = 1e-12)
    })
    expect_false(r$identified)
    expect_null(attr(tab, "optimal"))
  }
})

test_that("adjusting for a confounder amplifies the hidden bias past Steiner and Kim's threshold (eq. 4)", {
  skip_if_not_installed("dagitty")
  # Uncorrelated confounders, same-sign biases: adjusting for C increases
  # the absolute bias iff |a_u b_u / (a_c b_c)| > (1 - a_c^2) / a_c^2.
  # At a_c = 0.9 the threshold is 0.19 / 0.81 = 0.2346 (printed .23, p.5).
  dag <- "dag { U [latent] C -> X U -> X X -> Y C -> Y U -> Y }"
  a_c <- 0.9
  b_c <- 0.2
  a_u <- 0.3
  threshold <- (1 - a_c^2) / a_c^2
  expect_equal(round(threshold, 2L), 0.23)
  for (ratio in c(0.5, 2) * threshold) {
    b_u <- ratio * a_c * b_c / a_u
    r <- fs_regime(dag, coef = c("C->X" = a_c, "U->X" = a_u, "X->Y" = 0.1,
      "C->Y" = b_c, "U->Y" = b_u))
    tab <- fs_adjustment(r)
    grew <- abs(tab$bias[tab$set == "{C}"]) > abs(tab$bias[tab$set == "{}"])
    expect_identical(grew, ratio > threshold, info = ratio)
  }
})


# Closed forms derived by hand -----------------------------------------------------

test_that("an instrument costs variance 1 / (1 - a^2) and no bias", {
  skip_if_not_installed("dagitty")
  # Cinelli model 9, Z -> X (a) -> Y (b). Hand algebra on unit-variance
  # nodes: sigma2_{Y.X} = 1 - b^2 and Z is independent of Y given X, so
  # avar({}) = 1 - b^2 and avar({Z}) = (1 - b^2) / (1 - a^2).
  for (a in c(0.3, 0.6, 0.9)) {
    b <- 0.4
    r <- fs_regime("cinelli_9", coef = c("Z->X" = a, "X->Y" = b))
    tab <- fs_adjustment(r, n = 100L)
    expect_equal(tab$avar[tab$set == "{}"], 1 - b^2, tolerance = 1e-12)
    expect_equal(tab$avar[tab$set == "{Z}"], (1 - b^2) / (1 - a^2),
      tolerance = 1e-12)
    expect_equal(tab$bias, c(0, 0), tolerance = 1e-12)
    expect_identical(tab$set[tab$optimal], "{}")
    expect_equal(tab$se[tab$set == "{Z}"],
      sqrt((1 - b^2) / (1 - a^2) / (100 - 1 - 3)), tolerance = 1e-12)
  }
})

test_that("a near-instrument trades bias for variance at a sample size found in closed form", {
  skip_if_not_installed("dagitty")
  # near_instrument: Z -> X (a), Z -> Y (c), X -> Y (b). Hand algebra:
  # bias({}) = a c (Wright's rules), avar({}) = 1 - (b + a c)^2,
  # avar({Z}) = (1 - b^2 - c^2 - 2 a b c) / (1 - a^2).
  a <- 0.8
  c0 <- 0.1
  b <- 0.5
  tab <- fs_adjustment("near_instrument")
  expect_equal(tab$bias[tab$set == "{}"], a * c0, tolerance = 1e-12)
  expect_equal(tab$avar[tab$set == "{}"], 1 - (b + a * c0)^2,
    tolerance = 1e-12)
  avar_z <- (1 - b^2 - c0^2 - 2 * a * b * c0) / (1 - a^2)
  expect_equal(tab$avar[tab$set == "{Z}"], avar_z, tolerance = 1e-12)
  # RMSE crossover: (a c)^2 + avar({}) / (n - 3) = avar({Z}) / (n - 4).
  gap <- function(n) {
    (a * c0)^2 + (1 - (b + a * c0)^2) / (n - 3) - avar_z / (n - 4)
  }
  n_star <- stats::uniroot(gap, c(10, 1e4))$root
  below <- fs_adjustment("near_instrument", n = floor(n_star) - 2L)
  above <- fs_adjustment("near_instrument", n = ceiling(n_star) + 2L)
  expect_lt(below$rmse[below$set == "{}"], below$rmse[below$set == "{Z}"])
  expect_gt(above$rmse[above$set == "{}"], above$rmse[above$set == "{Z}"])
  expect_gt(n_star, 150)
  expect_lt(n_star, 250)
})


# The optimal set, two ways ----------------------------------------------------------

test_that("the graph's optimal set is the exhaustive minimum over valid sets", {
  skip_if_not_installed("dagitty")
  brute <- function(r) {
    best <- Inf
    for (s in .fs_subsets(.fs_adjustment_controls(r))) {
      if (.fs_adjustment_valid(r, s)) {
        best <- min(best, .fs_regime_avar(r, s))
      }
    }
    best
  }
  for (nm in setdiff(names(.fs_regime_presets), "hahn_ric")) {
    r <- fs_regime(nm)
    if (r$estimand != "total" || !r$identified || length(r$latent) ||
        !is.null(r$select)) {
      next
    }
    o <- .fs_optimal_graph(r)
    expect_equal(.fs_regime_avar(r, o), brute(r), tolerance = 1e-12,
      info = nm)
  }
  # A richer graph, O derived by hand from Henckel et al.'s definition 1:
  # cn = {M, Y}, pa(cn) = {X, V, M, Z2, W}, forb = {X, M, Y}.
  dag <- paste("dag { Z2 -> Z1 Z1 -> X Z2 -> Y W -> Y I -> X X -> M",
    "M -> Y V -> M X -> Y }")
  coef <- c("Z2->Z1" = 0.4, "Z1->X" = 0.3, "Z2->Y" = 0.3, "W->Y" = 0.3,
    "I->X" = 0.4, "X->M" = 0.4, "M->Y" = 0.3, "V->M" = 0.3, "X->Y" = 0.2)
  r <- fs_regime(dag, coef = coef)
  expect_setequal(.fs_optimal_graph(r), c("V", "W", "Z2"))
  expect_equal(.fs_regime_avar(r, c("V", "W", "Z2")), brute(r),
    tolerance = 1e-12)
})

test_that("every set dagitty calls valid has no bias", {
  skip_if_not_installed("dagitty")
  for (nm in setdiff(names(.fs_regime_presets), "hahn_ric")) {
    tab <- fs_adjustment(nm)
    if (all(is.na(tab$valid))) {
      next
    }
    expect_equal(tab$bias[tab$valid], rep(0, sum(tab$valid)),
      tolerance = 1e-10, info = nm)
  }
})

test_that("a selection node is in every fit and the costs stay exact", {
  skip_if_not_installed("dagitty")
  # Cinelli model 15: rows kept in a band on W. Adjusting for Z blocks the
  # path opened by W.
  tab <- fs_adjustment("cinelli_15")
  expect_identical(tab$set, c("{}", "{Z}"))
  expect_identical(tab$valid, c(FALSE, TRUE))
  expect_equal(tab$bias[tab$set == "{Z}"], 0, tolerance = 1e-12)
  expect_identical(attr(tab, "optimal"), "Z")
})


# Simulation ---------------------------------------------------------------------------

test_that("simulated estimates match the exact bias and standard error", {
  skip_if_not_installed("dagitty")
  n <- 60L
  sims <- lapply(seq_len(400L), function(s) {
    fs_plant(regime = "near_instrument", n = n, seed = s)
  })
  tab <- fs_adjustment("near_instrument", n = n)
  for (set in list(character(0L), "Z")) {
    est <- if (length(set)) {
      fs_effect(sims, adjust = "selected",
        selections = rep(list(set), length(sims)))
    } else {
      fs_effect(sims, adjust = "none")
    }
    row <- tab[row_of(tab, set), ]
    mcse <- stats::sd(est$estimate) / sqrt(nrow(est))
    expect_lt(abs(mean(est$estimate) - row$slope), 4 * mcse)
    # The sample variance over 400 draws is within about 20% at 3 SE.
    ratio <- stats::var(est$estimate) / row$se^2
    expect_gt(ratio, 0.8)
    expect_lt(ratio, 1.25)
  }
})


# Role scoring carries the exact cost --------------------------------------------------

test_that("fs_score(by = 'role') reports the cost of each choice", {
  skip_if_not_installed("dagitty")
  sims <- lapply(1:5, function(s) {
    fs_plant(regime = "cinelli_9", n = 100L, seed = s)
  })
  sc <- fs_score(sims, rep(list("Z"), 5L), by = "role")
  # Default Z -> X is 0.5: no bias, variance 1 / (1 - 0.25) of the optimum.
  expect_equal(sc$cost$bias, rep(0, 5L), tolerance = 1e-12)
  expect_equal(sc$cost$var_ratio, rep(4 / 3, 5L), tolerance = 1e-12)
  m <- sc$summary[sc$summary$metric == "var_ratio", ]
  expect_equal(m$mean, 4 / 3, tolerance = 1e-12)

  # With the confounder hidden there is no valid set: the bias is Pearl's
  # amplified c1 c2 / (1 - c3^2) and the variance ratio is NA.
  sims <- lapply(1:3, function(s) {
    fs_plant(regime = "cinelli_10", n = 100L, seed = s)
  })
  sc <- fs_score(sims, rep(list("Z"), 3L), by = "role")
  expect_equal(sc$cost$bias, rep(0.25 / 0.75, 3L), tolerance = 1e-12)
  expect_true(all(is.na(sc$cost$var_ratio)))

  # Under selection on W, W is in every fit: choosing Z is the optimal set.
  sims <- lapply(1:3, function(s) {
    fs_plant(regime = "cinelli_15", n = 100L, seed = s)
  })
  sc <- fs_score(sims, rep(list("Z"), 3L), by = "role")
  expect_equal(sc$cost$bias, rep(0, 3L), tolerance = 1e-12)
  expect_equal(sc$cost$var_ratio, rep(1, 3L), tolerance = 1e-12)
})


# Arguments ------------------------------------------------------------------------------

test_that("fs_adjustment() checks its arguments", {
  skip_if_not_installed("dagitty")
  expect_error(fs_adjustment("cinelli_9", sets = list("Q")), "observed")
  expect_error(fs_adjustment("cinelli_9", n = 2.5), "whole")
  expect_error(fs_adjustment(list()), "fs_regime")
  tab <- fs_adjustment("vanderweele_moc")
  expect_true(all(is.na(tab$valid)))
  expect_true(all(is.na(tab$optimal)))
  expect_null(attr(tab, "optimal"))
  # A preset that brings its own coefficients lists them.
  reg <- fs_regimes()
  expect_match(reg$coef[reg$name == "near_instrument"], "Z->X = 0.8",
    fixed = TRUE)
})
