# The causal arm's M3a presets and M3b literature cells. Each closed form
# here is typed from its source with the page or equation, and is checked
# against the population algebra of fs_regime(), which never contains it.
# The sources assume unit-variance variables; the generator scales every
# node to unit variance by its actual variance, not by the noise terms the
# sources print (Ding and Miratrix's printed noise terms give unit variance
# only when the parents of a node are uncorrelated).

regime_l <- function(r) as.list(r$coef)

test_that("fs_regimes() lists the 27 presets, each with a source and verdict", {
  tab <- fs_regimes()
  expect_identical(nrow(tab), 27L)
  expect_identical(tab$name, names(.fs_regime_presets))
  expect_false(anyNA(tab$source))
  expect_true(all(tab$verdict %in%
    c("good", "bad", "neutral", "undecidable")))
  expect_identical(sum(grepl("^cinelli_", tab$name)), 20L)
  expect_identical(tab$select[tab$name == "cinelli_15"], "W = 0 +/- 0.1")
})

test_that("default coefficients follow the stated rule", {
  # 0.5 into X and Y, 0.4 elsewhere, untouched where no node is overloaded.
  cf <- .fs_regime_default_coef(c("Z->X", "Z->Y", "X->Y"))
  expect_equal(cf, c("Z->X" = 0.5, "Z->Y" = 0.5, "X->Y" = 0.5))
  cf <- .fs_regime_default_coef(c("X->M", "M->Y", "M->Z"))
  expect_equal(cf, c("X->M" = 0.4, "M->Y" = 0.5, "M->Z" = 0.4))
  skip_if_not_installed("dagitty")
  # Where the parents of Y would explain 0.8 or more, they are scaled down
  # together until they explain exactly 0.75.
  for (nm in c("cinelli_7v", "pearl_2010_fig2", "vanderweele_moc")) {
    r <- fs_regime(nm)
    expect_equal(r$resid[["Y"]], 0.25, tolerance = 1e-12, info = nm)
  }
  # In the butterfly, W and M (covariance 0.4) explain 0.25 + 0.25 + 0.2 =
  # 0.70 of Y, under the 0.8 threshold, so nothing is scaled.
  r <- fs_regime("ding_miratrix_butterfly")
  expect_equal(r$resid[["Y"]], 0.30, tolerance = 1e-12)
  # Every preset is feasible with room to spare.
  for (nm in setdiff(names(.fs_regime_presets), "hahn_ric")) {
    r <- fs_regime(nm)
    expect_gt(min(r$resid), 0.2)
  }
})

test_that("a preset's coefficients can be replaced one by one", {
  skip_if_not_installed("dagitty")
  r <- fs_regime("cinelli_1", coef = c("Z->X" = 0.2))
  expected <- c("Z->X" = 0.2, "Z->Y" = 0.5, "X->Y" = 0.5)
  expect_setequal(names(r$coef), names(expected))
  expect_equal(r$coef[names(expected)], expected)
  expect_identical(r$name, "cinelli_1")
  expect_identical(r$roles$node, "Z")
  expect_identical(r$roles$role, "confounder")
})

test_that("every preset reproduces its source's verdict on its control", {
  skip_if_not_installed("dagitty")
  for (nm in setdiff(names(.fs_regime_presets), "hahn_ric")) {
    r <- fs_regime(nm)
    base <- if (is.null(r$select)) character(0L) else r$select$node
    with_z <- .fs_regime_slope(r, c(base, r$control))
    without <- .fs_regime_slope(r, base)
    eff <- .fs_regime_effect(r)
    switch(r$verdict,
      good = {
        expect_equal(with_z, eff, tolerance = 1e-10, info = nm)
        expect_gt(abs(without - eff), 1e-3)
      },
      bad = expect_gt(abs(with_z - eff), 1e-3),
      neutral = {
        expect_equal(with_z, eff, tolerance = 1e-10, info = nm)
        # Model 15: without Z, holding W leaves selection bias (p.1080).
        if (nm == "cinelli_15") {
          expect_gt(abs(without - eff), 1e-3)
        } else {
          expect_equal(without, eff, tolerance = 1e-10, info = nm)
        }
      },
      undecidable = expect_false(r$identified)
    )
  }
})

test_that("Pearl's amplification factor holds across the instrument's strength", {
  skip_if_not_installed("dagitty")
  # Pearl (2010), Fig. 1 and eq. (7): with c3 on Z -> X, c1 on U -> X and c2
  # on U -> Y, B0 = c1 c2 and Bz = c1 c2 / (1 - c3^2). Fig. 1 is Cinelli's
  # Model 10. Sweep as in plan v0.2 section 3.
  c1 <- 0.25
  c2 <- 0.4
  c0 <- 0.3
  for (c3 in c(0, 0.3, 0.6, 0.8, 0.95)) {
    r <- fs_regime("cinelli_10", coef = c("Z->X" = c3, "U->X" = c1,
      "U->Y" = c2, "X->Y" = c0))
    expect_equal(.fs_regime_slope(r) - c0, c1 * c2, tolerance = 1e-10)
    expect_equal(.fs_regime_slope(r, "Z") - c0, c1 * c2 / (1 - c3^2),
      tolerance = 1e-10, info = c3)
  }
  # Fig. 2 and eq. (8): Z also causes Y with c4. A2 = c0 + c2 c1 + c3 c4,
  # and Bz is unchanged.
  c3 <- 0.6
  c4 <- 0.3
  r <- fs_regime("pearl_2010_fig2", coef = c("Z->X" = c3, "U->X" = c1,
    "U->Y" = c2, "X->Y" = c0, "Z->Y" = c4))
  expect_equal(.fs_regime_slope(r), c0 + c2 * c1 + c3 * c4, tolerance = 1e-10)
  expect_equal(.fs_regime_slope(r, "Z") - c0, c1 * c2 / (1 - c3^2),
    tolerance = 1e-10)
})

test_that("Ding and Miratrix's M-bias formulas hold over their sweep", {
  skip_if_not_installed("dagitty")
  # Ding and Miratrix (2015), Fig. 2, manuscript pp.6-7: a on U -> T, b on
  # U -> M, c on W -> M, d on W -> Y, corr(U, W) = rho, no effect of T.
  # Unadjusted bias a d rho; adjusted
  #   [a d rho (1 - b^2 - c^2 - b c rho) - a b c d] / [1 - (a b + a c rho)^2].
  # Re-derived from A.2: sigma_TM = a b + a c rho, sigma_TY = a d rho,
  # sigma_MY = b d rho + c d, and the numerator
  # a d rho - (a b + a c rho)(b d rho + c d) expands to the printed one.
  grid <- list(c(0.2, 0.2, 0.2, 0.2), c(0.4, 0.5, 0.4, 0.5),
    c(0.6, 0.3, 0.5, 0.6))
  for (abcd in grid) {
    for (rho in c(0, 0.25, 0.5)) {
      a <- abcd[1L]; b <- abcd[2L]; c <- abcd[3L]; d <- abcd[4L]
      r <- fs_regime("ding_miratrix_m_rho", coef = c("C->U" = sqrt(rho),
        "C->W" = sqrt(rho), "U->X" = a, "U->M" = b, "W->M" = c, "W->Y" = d))
      info <- sprintf("a b c d = %s, rho = %s", paste(abcd, collapse = " "),
        rho)
      expect_equal(.fs_regime_effect(r), 0, info = info)
      expect_equal(.fs_regime_slope(r), a * d * rho, tolerance = 1e-10,
        info = info)
      expect_equal(.fs_regime_slope(r, "M"),
        (a * d * rho * (1 - b^2 - c^2 - b * c * rho) - a * b * c * d) /
          (1 - (a * b + a * c * rho)^2),
        tolerance = 1e-10, info = info)
    }
  }
  # The number printed for the exact M-structure (p.7): a = b = c = d = 0.3
  # gives an adjusted bias of -0.0082.
  r <- fs_regime("ding_miratrix_m", coef = c("U->X" = 0.3, "U->M" = 0.3,
    "W->M" = 0.3, "W->Y" = 0.3))
  expect_equal(round(.fs_regime_slope(r, "M"), 4L), -0.0082)
  expect_true(r$identified)
})

test_that("Ding and Miratrix's butterfly formulas hold", {
  skip_if_not_installed("dagitty")
  # Ding and Miratrix (2015), Fig. 6, manuscript p.11: M is a collider of
  # U and W and a confounder through e on M -> T and f on M -> Y.
  # Unadjusted bias a b f + c d e + e f; adjusted -a b c d / (1 - (a b + e)^2).
  # Re-derived from A.2: sigma_TM = a b + e, sigma_MY = c d + f, and the
  # numerator a b f + c d e + e f - (a b + e)(c d + f) = -a b c d.
  sets <- list(rep(0.2, 6L), c(0.4, 0.3, 0.5, 0.3, 0.4, 0.5),
    c(-0.3, 0.5, 0.4, -0.4, 0.3, 0.2))
  for (v in sets) {
    a <- v[1L]; b <- v[2L]; c <- v[3L]; d <- v[4L]; e <- v[5L]; f <- v[6L]
    r <- fs_regime("ding_miratrix_butterfly", coef = c("U->X" = a,
      "U->M" = b, "W->M" = c, "W->Y" = d, "M->X" = e, "M->Y" = f))
    expect_equal(.fs_regime_slope(r), a * b * f + c * d * e + e * f,
      tolerance = 1e-10)
    expect_equal(.fs_regime_slope(r, "M"), -a * b * c * d / (1 - (a * b + e)^2),
      tolerance = 1e-10)
    expect_false(r$identified)
  }
  # The numbers printed on p.12 for all six coefficients at 0.2.
  r <- fs_regime("ding_miratrix_butterfly", coef = c("U->X" = 0.2,
    "U->M" = 0.2, "W->M" = 0.2, "W->Y" = 0.2, "M->X" = 0.2, "M->Y" = 0.2))
  expect_equal(round(.fs_regime_slope(r), 3L), 0.056)
  expect_equal(round(.fs_regime_slope(r, "M"), 4L), -0.0017)
})

test_that("VanderWeele's delta-gamma bias holds for the direct effect", {
  skip_if_not_installed("dagitty")
  # VanderWeele (2010), Theorem 1 (p.544): with U independent of the
  # exposure, the bias of the mediator-adjusted estimate of the controlled
  # direct effect is gamma times the shift in E[U | a, m] per unit of a.
  # Corollary 1 states this as delta gamma for a binary U. In this linear
  # model gamma is the coefficient on U -> Y, and the coefficient of X in
  # the regression of U on X and M is
  # delta = (0 - lambda_xm lambda_um) / (1 - lambda_xm^2),
  # since cov(U, X) = 0, cov(U, M) = lambda_um and cov(X, M) = lambda_xm.
  sets <- list(c(0.5, 0.3, 0.4, 0.5, 0.2), c(0.3, -0.4, 0.5, 0.3, 0.4),
    c(0.6, 0.2, -0.3, 0.4, -0.3))
  for (v in sets) {
    l_xm <- v[1L]; l_my <- v[2L]; l_um <- v[3L]; l_uy <- v[4L]; l_xy <- v[5L]
    r <- fs_regime("vanderweele_moc", coef = c("X->M" = l_xm, "M->Y" = l_my,
      "U->M" = l_um, "U->Y" = l_uy, "X->Y" = l_xy))
    expect_equal(.fs_regime_effect(r), l_xy)
    delta <- -l_xm * l_um / (1 - l_xm^2)
    expect_equal(.fs_regime_slope(r, "M") - l_xy, delta * l_uy,
      tolerance = 1e-10)
    expect_false(r$identified)
  }
})

test_that("the Hahn et al. cell has the variance split it is built from", {
  skip_if_not_installed("dagitty")
  # Hahn, Carvalho, Puelz and He (2018), section 3.2 and eq. (9), p.170:
  # var(Z) = rho^2 + sigma_eps^2 and var(Y) = kappa^2 + phi^2 + sigma_nu^2
  # with kappa^2 = alpha^2 (1 - rho^2), both variances 1; the first 2k
  # controls are confounders, controls k+1 to 3k act on the outcome, p = 30.
  for (split in list(c(kappa2 = 0.05, phi2 = 0.7),
                     c(kappa2 = 0.05, phi2 = 0.05))) {
    for (rho2 in c(0.1, 0.3, 0.5, 0.7, 0.9)) {
      r <- fs_regime("hahn_ric", rho2 = rho2, kappa2 = split[["kappa2"]],
        phi2 = split[["phi2"]], k = 3L, p = 30L, seed = 1L)
      info <- sprintf("rho2 = %s, phi2 = %s", rho2, split[["phi2"]])
      expect_equal(1 - r$resid[["X"]], rho2, tolerance = 1e-10, info = info)
      expect_equal(1 - r$resid[["Y"]], split[["kappa2"]] + split[["phi2"]],
        tolerance = 1e-10, info = info)
      alpha <- sqrt(split[["kappa2"]] / (1 - rho2))
      expect_equal(.fs_regime_effect(r), alpha, tolerance = 1e-12, info = info)
      expect_equal(.fs_regime_slope(r, paste0("W", 1:6)), alpha,
        tolerance = 1e-10, info = info)
      expect_length(r$sets, 1L)
      expect_setequal(r$sets[[1L]], paste0("W", 1:6))
    }
  }
  r <- fs_regime("hahn_ric")
  expect_identical(nrow(r$roles), 30L)
  expect_identical(as.vector(table(r$roles$role)[c("confounder",
    "outcome_cause", "spurious")]), c(6L, 3L, 21L))
  expect_identical(fs_regime("hahn_ric", seed = 1L)$coef, r$coef)
  expect_false(identical(fs_regime("hahn_ric", seed = 2L)$coef, r$coef))
})

test_that("roles carry both label sets, and a mediator is kept for a direct effect", {
  skip_if_not_installed("dagitty")
  r <- fs_regime("cinelli_10")
  expect_identical(r$roles$disjunctive, "drop")
  expect_identical(r$roles$hahn, "keep")
  r <- fs_regime("cinelli_11")
  expect_identical(r$roles$disjunctive, "drop")
  r <- fs_regime("cinelli_11", estimand = "direct")
  expect_identical(r$roles$disjunctive, "keep")
  r <- fs_regime("dag { X -> Y\nZ -> Y }", c("X->Y" = 0.3, "Z->Y" = 0.4))
  expect_identical(r$roles$role, "unlabelled")
  expect_identical(r$roles$hahn, NA_character_)
  r <- fs_regime("dag { X -> Y\nZ -> Y }", c("X->Y" = 0.3, "Z->Y" = 0.4),
    roles = c(Z = "outcome_cause"))
  expect_identical(r$roles$disjunctive, "keep")
})

test_that("fs_regime() declines what it cannot read, with typed reasons", {
  skip_if_not_installed("dagitty")
  expect_reason <- function(expr, code) {
    err <- tryCatch(expr, error = identity)
    expect_s3_class(err, "error")
    expect_identical(err$reason_code, code)
  }
  invalid <- "causal_regime_invalid"
  expect_reason(fs_regime("dag { X -> Y\nY -> Z\nZ -> X }",
    c("X->Y" = 0.3, "Y->Z" = 0.3, "Z->X" = 0.3)), invalid)
  expect_reason(fs_regime("dag { X -> Y\nZ -> Y }", c("X->Y" = 0.3)), invalid)
  expect_reason(fs_regime("dag { X -> Y }", c("X->Y" = 0.3, "Z->Y" = 0.1)),
    invalid)
  expect_reason(fs_regime("dag { X -> Y }", c("X->Y" = NA_real_)), invalid)
  expect_reason(fs_regime("dag { A -> Y }", c("A->Y" = 0.3)), invalid)
  expect_reason(fs_regime("dag { X -> Y\nX <-> Y }", c("X->Y" = 0.3)),
    invalid)
  expect_reason(fs_regime("dag { X -> Y\nX [latent] }", c("X->Y" = 0.3)),
    invalid)
  expect_reason(fs_regime("cinelli_1", coef = c("Q->X" = 0.3)), invalid)
  expect_reason(fs_regime("cinelli_1", rho2 = 0.5), invalid)
  expect_reason(fs_regime("hahn_ric", rho2 = 1), invalid)
  expect_reason(fs_regime("hahn_ric", kappa2 = 0.5, phi2 = 0.5), invalid)
  expect_reason(fs_regime("dag { X -> Y\nZ -> Y }",
    c("X->Y" = 0.8, "Z->Y" = 0.7)), "causal_regime_infeasible")
  expect_reason(fs_regime("dag { X -> Y }", c("X->Y" = 1)),
    "causal_regime_infeasible")
})
