# The causal arm's M3a: the graph engine fs_regime() against the closed
# forms printed by Cinelli, Forney and Pearl (2024, Sociological Methods and
# Research 53(3), appendix pp.1092-1098), and against dagitty's adjustment
# sets.
#
# Layer 1. Every printed closed form lives here and only here: the package
# computes its answers from the implied covariance of the graph, never from
# these formulas. Each model is checked at three coefficient sets, exactly.
# The paper works with standardised variables; the generator scales each
# node to unit variance, so the paper's covariances are path products.
# Rows the paper prints only as covariances were re-derived from its
# single-control formula (A.2, p.1092),
#   beta_yx.z = (sigma_yx - sigma_xz sigma_yz) / (1 - sigma_xz^2),
# which by Frisch-Waugh is the slope of Y on X after both are residualised
# on the standardised Z. The derivations are given beside each row.
#
# Layer 3. dagitty either returns adjustment sets, and the population
# coefficient of the treatment under every one of them equals the
# estimand, or it returns none and the regime says it is not identified.
#
# What these tests read from an fs_regime object: .fs_regime_effect(r) is
# the estimand (the X, Y entry of (I - B)^-1 for the total effect, B[X, Y]
# for the direct effect); .fs_regime_slope(r, set) is the population
# coefficient of the treatment in the regression of the outcome on the
# treatment and `set`; r$identified is TRUE when dagitty finds a valid
# adjustment set.

cinelli_models <- list(
  "1" = list(edges = c("Z->X", "Z->Y", "X->Y")),
  "2" = list(edges = c("Z->X", "U->Z", "U->Y", "X->Y"), latent = "U"),
  "3" = list(edges = c("U->X", "U->Z", "Z->Y", "X->Y"), latent = "U"),
  "4" = list(edges = c("Z->X", "Z->M", "X->M", "M->Y")),
  "5" = list(edges = c("Z->X", "U->Z", "U->M", "X->M", "M->Y"), latent = "U"),
  "6" = list(edges = c("U->X", "U->Z", "Z->M", "X->M", "M->Y"), latent = "U"),
  "7" = list(edges = c("U1->X", "U1->Z", "U2->Z", "U2->Y", "X->Y"),
    latent = c("U1", "U2")),
  "7v" = list(edges = c("U1->X", "U1->Z", "U2->Z", "U2->Y", "X->Y", "Z->Y"),
    latent = c("U1", "U2")),
  "8" = list(edges = c("X->Y", "Z->Y")),
  "9" = list(edges = c("Z->X", "X->Y")),
  "10" = list(edges = c("Z->X", "U->X", "U->Y", "X->Y"), latent = "U"),
  "11" = list(edges = c("X->Z", "Z->Y")),
  "12" = list(edges = c("X->M", "M->Y", "M->Z")),
  "11v" = list(edges = c("X->Z", "Z->Y", "U->Z", "U->Y"), latent = "U"),
  "13" = list(edges = c("X->M", "M->Y", "Z->M")),
  "14" = list(edges = c("X->Y", "X->Z")),
  "15" = list(edges = c("X->Y", "X->Z", "Z->W", "U->W", "U->Y"), latent = "U"),
  "16" = list(edges = c("X->Y", "X->Z", "U->Z", "U->Y"), latent = "U"),
  "17" = list(edges = c("X->Y", "X->Z", "Y->Z")),
  "18" = list(edges = c("X->Y", "Y->Z"))
)

# Three coefficient sets, taken in edge order. Every node keeps a residual
# variance of at least 0.45 under each set on each graph above (checked
# before the tests were written), so no cell is infeasible.
cinelli_coef_sets <- list(
  c(0.5, 0.4, 0.3, 0.45, 0.35, 0.25, 0.4),
  c(-0.4, 0.3, 0.5, -0.25, 0.35, -0.3, 0.2),
  c(0.3, -0.5, -0.35, 0.4, -0.2, 0.45, -0.3)
)

cinelli_dag <- function(m) {
  stmt <- c(sub("->", " -> ", m$edges, fixed = TRUE),
    if (length(m$latent)) paste(m$latent, "[latent]"))
  paste0("dag {\n", paste(stmt, collapse = "\n"), "\n}")
}

cinelli_coef <- function(m, k) {
  stats::setNames(cinelli_coef_sets[[k]][seq_along(m$edges)], m$edges)
}

# The printed answers. `l` is the named coefficient vector, so l[["Z->X"]]
# is the paper's lambda_zx. `ace` is the estimand, `unadj` the coefficient
# of X in lm(Y ~ X) and `adj` the coefficient of X in lm(Y ~ X + Z).
cinelli_printed <- list(
  # A.3-A.10, p.1093.
  "1" = function(l) list(ace = l[["X->Y"]],
    unadj = l[["X->Y"]] + l[["Z->X"]] * l[["Z->Y"]],
    adj = l[["X->Y"]]),
  # A.11-A.13, p.1093.
  "2" = function(l) list(ace = l[["X->Y"]],
    unadj = l[["X->Y"]] + l[["Z->X"]] * l[["U->Z"]] * l[["U->Y"]],
    adj = l[["X->Y"]]),
  # A.14-A.16, p.1093.
  "3" = function(l) list(ace = l[["X->Y"]],
    unadj = l[["X->Y"]] + l[["U->X"]] * l[["U->Z"]] * l[["Z->Y"]],
    adj = l[["X->Y"]]),
  # A.17-A.19, pp.1093-1094.
  "4" = function(l) list(ace = l[["X->M"]] * l[["M->Y"]],
    unadj = l[["X->M"]] * l[["M->Y"]] +
      l[["Z->X"]] * l[["Z->M"]] * l[["M->Y"]],
    adj = l[["X->M"]] * l[["M->Y"]]),
  # A.20-A.22, p.1094.
  "5" = function(l) list(ace = l[["X->M"]] * l[["M->Y"]],
    unadj = l[["X->M"]] * l[["M->Y"]] +
      l[["Z->X"]] * l[["U->Z"]] * l[["U->M"]] * l[["M->Y"]],
    adj = l[["X->M"]] * l[["M->Y"]]),
  # A.23-A.25, p.1094.
  "6" = function(l) list(ace = l[["X->M"]] * l[["M->Y"]],
    unadj = l[["X->M"]] * l[["M->Y"]] +
      l[["U->X"]] * l[["U->Z"]] * l[["Z->M"]] * l[["M->Y"]],
    adj = l[["X->M"]] * l[["M->Y"]]),
  # A.26-A.28, p.1094. sigma_xz = a = lambda_u1x lambda_u1z,
  # sigma_yz = b + a lambda_xy with b = lambda_u2z lambda_u2y, so A.2 gives
  # (lambda_xy - a (b + a lambda_xy)) / (1 - a^2) = lambda_xy - a b / (1 - a^2).
  "7" = function(l) {
    a <- l[["U1->X"]] * l[["U1->Z"]]
    b <- l[["U2->Z"]] * l[["U2->Y"]]
    list(ace = l[["X->Y"]], unadj = l[["X->Y"]],
      adj = l[["X->Y"]] - a * b / (1 - a^2))
  },
  # A.29-A.31, p.1094, the printed fraction read from the page.
  # sigma_yx = lambda_xy + a lambda_zy, sigma_xz = a,
  # sigma_yz = lambda_zy + b + a lambda_xy, so A.2 gives
  # (lambda_xy + a lambda_zy - a lambda_zy - a b - a^2 lambda_xy) / (1 - a^2)
  # = lambda_xy - a b / (1 - a^2), as printed.
  "7v" = function(l) {
    a <- l[["U1->X"]] * l[["U1->Z"]]
    b <- l[["U2->Z"]] * l[["U2->Y"]]
    list(ace = l[["X->Y"]], unadj = l[["X->Y"]] + a * l[["Z->Y"]],
      adj = l[["X->Y"]] - a * b / (1 - a^2))
  },
  # p.1095.
  "8" = function(l) list(ace = l[["X->Y"]], unadj = l[["X->Y"]],
    adj = l[["X->Y"]]),
  # p.1095.
  "9" = function(l) list(ace = l[["X->Y"]], unadj = l[["X->Y"]],
    adj = l[["X->Y"]]),
  # p.1095. sigma_yx = lambda_xy + lambda_ux lambda_uy, sigma_xz = lambda_zx,
  # sigma_yz = lambda_zx lambda_xy, so A.2 gives
  # (lambda_xy (1 - lambda_zx^2) + lambda_ux lambda_uy) / (1 - lambda_zx^2).
  "10" = function(l) list(ace = l[["X->Y"]],
    unadj = l[["X->Y"]] + l[["U->X"]] * l[["U->Y"]],
    adj = l[["X->Y"]] + l[["U->X"]] * l[["U->Y"]] / (1 - l[["Z->X"]]^2)),
  # A.41-A.43, p.1095. Adjusting for the mediator leaves the direct effect,
  # which is 0 in this graph.
  "11" = function(l) list(ace = l[["X->Z"]] * l[["Z->Y"]],
    unadj = l[["X->Z"]] * l[["Z->Y"]], adj = 0),
  # pp.1095-1096. sigma_yx = lambda_xm lambda_my, sigma_xz = lambda_xm
  # lambda_mz, sigma_yz = lambda_my lambda_mz, so A.2 gives
  # lambda_xm lambda_my (1 - lambda_mz^2) / (1 - lambda_xm^2 lambda_mz^2).
  "12" = function(l) list(ace = l[["X->M"]] * l[["M->Y"]],
    unadj = l[["X->M"]] * l[["M->Y"]],
    adj = l[["X->M"]] * l[["M->Y"]] * (1 - l[["M->Z"]]^2) /
      (1 - l[["X->M"]]^2 * l[["M->Z"]]^2)),
  # A.47-A.49, p.1096. sigma_yx = lambda_xz lambda_zy, sigma_xz = lambda_xz,
  # sigma_yz = lambda_zy + lambda_uz lambda_uy, so A.2 gives
  # -lambda_xz lambda_uz lambda_uy / (1 - lambda_xz^2), against a direct
  # effect of 0.
  "11v" = function(l) list(ace = l[["X->Z"]] * l[["Z->Y"]],
    unadj = l[["X->Z"]] * l[["Z->Y"]],
    adj = -l[["X->Z"]] * l[["U->Z"]] * l[["U->Y"]] / (1 - l[["X->Z"]]^2)),
  # A.50-A.52, p.1096.
  "13" = function(l) list(ace = l[["X->M"]] * l[["M->Y"]],
    unadj = l[["X->M"]] * l[["M->Y"]], adj = l[["X->M"]] * l[["M->Y"]]),
  # A.53-A.55, p.1096.
  "14" = function(l) list(ace = l[["X->Y"]], unadj = l[["X->Y"]],
    adj = l[["X->Y"]]),
  # A.56-A.68, pp.1096-1098. W is always conditioned, so "unadj" holds W
  # and "adj" holds W and Z. sigma_xw = lambda_xz lambda_zw = c,
  # sigma_yw = lambda_xy c + lambda_uw lambda_uy, so A.2 with W as the
  # control gives lambda_xy - c lambda_uw lambda_uy / (1 - c^2).
  "15" = function(l) {
    c <- l[["X->Z"]] * l[["Z->W"]]
    list(ace = l[["X->Y"]],
      unadj = l[["X->Y"]] - c * l[["U->W"]] * l[["U->Y"]] / (1 - c^2),
      adj = l[["X->Y"]])
  },
  # p.1098. sigma_yx = lambda_xy, sigma_xz = lambda_xz,
  # sigma_yz = lambda_xz lambda_xy + lambda_uz lambda_uy, so A.2 gives
  # lambda_xy - lambda_xz lambda_uz lambda_uy / (1 - lambda_xz^2).
  "16" = function(l) list(ace = l[["X->Y"]], unadj = l[["X->Y"]],
    adj = l[["X->Y"]] - l[["X->Z"]] * l[["U->Z"]] * l[["U->Y"]] /
      (1 - l[["X->Z"]]^2)),
  # A.72-A.74, p.1098. sigma_xz = lambda_xz + lambda_xy lambda_yz = s,
  # sigma_yz = lambda_yz + lambda_xz lambda_xy, so A.2 gives
  # (lambda_xy (1 - lambda_xz s) - s lambda_yz) / (1 - s^2).
  "17" = function(l) {
    s <- l[["X->Z"]] + l[["X->Y"]] * l[["Y->Z"]]
    list(ace = l[["X->Y"]], unadj = l[["X->Y"]],
      adj = l[["X->Y"]] * (1 - l[["X->Z"]] * s) / (1 - s^2) -
        s * l[["Y->Z"]] / (1 - s^2))
  },
  # A.75-A.77, p.1098. sigma_xz = lambda_xy lambda_yz, sigma_yz = lambda_yz,
  # so A.2 gives lambda_xy (1 - lambda_yz^2) / (1 - lambda_xy^2 lambda_yz^2).
  "18" = function(l) list(ace = l[["X->Y"]], unadj = l[["X->Y"]],
    adj = l[["X->Y"]] * (1 - l[["Y->Z"]]^2) /
      (1 - l[["X->Y"]]^2 * l[["Y->Z"]]^2))
)

# The controls behind "unadj" and "adj": W is always held in Model 15.
cinelli_sets <- function(model) {
  if (identical(model, "15")) {
    list(unadj = "W", adj = c("W", "Z"))
  } else {
    list(unadj = character(0L), adj = "Z")
  }
}

# Models 11 and 11-variation score the adjusted coefficient against the
# direct effect (p.1079); every other model against the total effect.
cinelli_adj_estimand <- function(model) {
  if (model %in% c("11", "11v")) "direct" else "total"
}

test_that("every model and coefficient set has a printed answer", {
  expect_setequal(names(cinelli_printed), names(cinelli_models))
  expect_length(cinelli_models, 20L)
})

test_that("the population algebra reproduces the printed closed forms", {
  skip_if_not_installed("dagitty")
  for (model in names(cinelli_models)) {
    m <- cinelli_models[[model]]
    for (k in seq_along(cinelli_coef_sets)) {
      l <- cinelli_coef(m, k)
      printed <- cinelli_printed[[model]](l)
      sets <- cinelli_sets(model)
      r <- fs_regime(cinelli_dag(m), l)
      info <- sprintf("Model %s, coefficient set %d", model, k)
      expect_equal(.fs_regime_effect(r), printed$ace, tolerance = 1e-10,
        info = info)
      expect_equal(.fs_regime_slope(r, sets$unadj), printed$unadj,
        tolerance = 1e-10, info = info)
      expect_equal(.fs_regime_slope(r, sets$adj), printed$adj,
        tolerance = 1e-10, info = info)
    }
  }
})

test_that("the direct effect is the X -> Y coefficient, 0 where there is none", {
  skip_if_not_installed("dagitty")
  for (model in c("1", "11", "11v")) {
    m <- cinelli_models[[model]]
    l <- cinelli_coef(m, 1L)
    r <- fs_regime(cinelli_dag(m), l, estimand = "direct")
    expect_equal(.fs_regime_effect(r),
      if ("X->Y" %in% names(l)) l[["X->Y"]] else 0, tolerance = 1e-12,
      info = model)
  }
})

test_that("every dagitty adjustment set recovers the estimand, or none exists", {
  skip_if_not_installed("dagitty")
  for (model in names(cinelli_models)) {
    m <- cinelli_models[[model]]
    for (estimand in unique(c("total", cinelli_adj_estimand(model)))) {
      dag <- cinelli_dag(m)
      found <- dagitty::adjustmentSets(dagitty::dagitty(dag), "X", "Y",
        type = "minimal", effect = estimand)
      for (k in seq_along(cinelli_coef_sets)) {
        r <- fs_regime(dag, cinelli_coef(m, k), estimand = estimand)
        info <- sprintf("Model %s, %s effect, coefficient set %d",
          model, estimand, k)
        expect_identical(r$identified, length(found) > 0L, info = info)
        for (s in found) {
          expect_equal(.fs_regime_slope(r, as.character(s)),
            .fs_regime_effect(r), tolerance = 1e-10, info = info)
        }
      }
    }
  }
})

test_that("the known unidentified cells are marked as such", {
  skip_if_not_installed("dagitty")
  # Model 7-variation: no set blocks X <- U1 -> Z -> Y without opening
  # X <- U1 -> Z <- U2 -> Y (p.1076). Model 11-variation, direct effect:
  # holding the mediator opens X -> Z <- U -> Y and U is latent (p.1079).
  r7v <- fs_regime(cinelli_dag(cinelli_models[["7v"]]),
    cinelli_coef(cinelli_models[["7v"]], 1L))
  expect_false(r7v$identified)
  r11v <- fs_regime(cinelli_dag(cinelli_models[["11v"]]),
    cinelli_coef(cinelli_models[["11v"]], 1L), estimand = "direct")
  expect_false(r11v$identified)
  # Model 7 itself is identified by the empty set (p.1076).
  r7 <- fs_regime(cinelli_dag(cinelli_models[["7"]]),
    cinelli_coef(cinelli_models[["7"]], 1L))
  expect_true(r7$identified)
})
