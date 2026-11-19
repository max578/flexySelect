# plmm (plmmr), checked against direct calls to cv_plmm().

direct_plmm <- function(problem, k, rule = "1se", seed = 7L, nfolds = 5L) {
  set.seed(seed)
  n <- length(problem$y)
  fold <- sample(rep_len(seq_len(nfolds), n))
  cv <- plmmr::cv_plmm(problem$x, problem$y, K = k, nfolds = nfolds,
    fold = fold, warn = FALSE)
  i <- cv$min
  if (rule == "1se") {
    i <- min(which(cv$cve <= cv$cve[cv$min] + cv$cvse[cv$min]))
  }
  b <- as.vector(cv$fit$beta_vals[-1L, i])
  list(selected = which(b != 0), beta = b)
}

# K written out from the stated form: the random part at mean diagonal 1
# plus a ridge of 0.01, rescaled to trace n.
ridge_k <- function(r) {
  (r / mean(diag(r)) + 0.01 * diag(nrow(r))) / 1.01
}

test_that("plmm matches a direct cv_plmm() call under one seed", {
  skip_if_not_installed("plmmr")
  skip_on_cran()  # about 8 s: four fits of a cross-validated path
  g <- fs_design(n = 150L, p = 10L, n_true = 3L, r2 = 0.5, n_groups = 8L,
    r2_group = 0.2, seed = 3L)
  lev <- as.integer(factor(g$problem$groups))
  k_group <- ridge_k(outer(lev, lev, "==") * 1)
  rl <- fs_design(n = 150L, p = 10L, n_true = 3L, r2 = 0.5,
    relmat = "linear", r2_relmat = 0.2, seed = 3L)
  xc <- sweep(rl$problem$x, 2L, colMeans(rl$problem$x))
  r <- tcrossprod(xc)
  k_rel <- ridge_k(r)
  pl <- fs_design(n = 150L, p = 10L, n_true = 3L, r2 = 0.5, seed = 3L)
  cases <- list(
    list(g$problem, k_group, "1se", "groups 1se"),
    list(g$problem, k_group, "min", "groups min"),
    list(rl$problem, k_rel, "1se", "relmat 1se"),
    list(pl$problem, diag(150L), "1se", "none 1se")
  )
  for (case in cases) {
    res <- fs_select(case[[1]], .fs_method_plmm(), rule = case[[3]],
      seed = 7L)
    ref <- direct_plmm(case[[1]], case[[2]], case[[3]])
    expect_identical(res$status, "selected", label = case[[4]])
    expect_identical(res$selected, ref$selected, label = case[[4]])
    expect_equal(res$estimates, ref$beta, label = case[[4]])
    expect_equal(res$scores, abs(ref$beta), label = case[[4]])
  }
})

test_that("the variance ratio plmm whitens with is the ML estimate", {
  skip_if_not_installed("plmmr")
  skip_if_not_installed("lme4")
  # plmmr's likelihood is the ML profile only when K has trace n; on an
  # unscaled K its estimate of eta sits at the upper end of (0.01, 0.99)
  # whatever the data. The oracle is lme4's ML fit of the same null model;
  # with groups R has diagonal 1, so the ratio is a / (1 - a), a = eta / 1.01.
  # Seed 3 keeps both designs inside plmmr's range (ratios 0.035 and 0.32);
  # below a ratio of about 0.01 plmmr stops at eta = 0.01 where ML goes on.
  for (r2g in c(0.05, 0.3)) {
    sim <- fs_design(n = 150L, p = 6L, n_true = 2L, n_groups = 10L,
      r2_group = r2g, seed = 3L)
    k <- .fs_plmm_similarity(sim$problem)
    fit <- plmmr::plmm(sim$problem$x, sim$problem$y, K = k, trace = FALSE)
    g <- factor(sim$problem$groups)
    y <- sim$problem$y
    vc <- as.data.frame(lme4::VarCorr(lme4::lmer(y ~ 1 + (1 | g),
      REML = FALSE)))$vcov
    a <- fit$eta / 1.01
    expect_lt(fit$eta, 0.98)
    expect_equal(a / (1 - a), vc[[1L]] / vc[[2L]], tolerance = 1e-3)
  }
})

test_that("the 1se point is no larger a model than the minimum", {
  skip_if_not_installed("plmmr")
  sim <- fs_design(n = 150L, p = 10L, n_true = 3L, r2 = 0.5, n_groups = 8L,
    r2_group = 0.2, seed = 3L)
  one <- fs_select(sim$problem, .fs_method_plmm(), rule = "1se", seed = 7L)
  mn <- fs_select(sim$problem, .fs_method_plmm(), rule = "min", seed = 7L)
  expect_lte(length(one$selected), length(mn$selected))
})

test_that("each declared structure runs and returns a selection", {
  skip_if_not_installed("plmmr")
  m <- .fs_method_plmm()
  expect_identical(m$carries, c("groups", "relmat"))
  expect_identical(m$families, "gaussian")
  expect_identical(m$route, "native")
  sims <- list(
    none = fs_design(n = 120L, p = 8L, n_true = 2L, seed = 1L),
    groups = fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 6L,
      r2_group = 0.2, seed = 1L),
    relmat = fs_design(n = 120L, p = 8L, n_true = 2L, relmat = "linear",
      r2_relmat = 0.2, seed = 1L)
  )
  for (nm in names(sims)) {
    res <- fs_select(sims[[nm]]$problem, m, seed = 4L)
    expect_identical(res$status, "selected", label = nm)
    expect_identical(res$score_type, "ranking", label = nm)
    expect_length(res$scores, 8L)
  }
})

test_that("slopes are declined as an unavailable route", {
  skip_if_not_installed("plmmr")
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 6L,
    r2_group = 0.2, slope = 2L, r2_slope = 0.1, seed = 1L)
  res <- fs_select(sim$problem, .fs_method_plmm(), seed = 4L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
})

test_that("groups and relmat together are refused, not half fitted", {
  skip_if_not_installed("plmmr")
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 6L,
    r2_group = 0.1, relmat = "linear", r2_relmat = 0.1, seed = 1L)
  res <- fs_select(sim$problem, .fs_method_plmm(), seed = 4L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_structures_combined")
  expect_match(res$message, "groups, relmat", fixed = TRUE)
})

test_that("bad tuning values stop with a message naming the argument", {
  skip_if_not_installed("plmmr")
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  m <- .fs_method_plmm()
  expect_error(fs_select(sim$problem, m, nfolds = 1L), "`nfolds`")
  expect_error(fs_select(sim$problem, m, nfolds = 2.5), "`nfolds`")
  expect_error(fs_select(sim$problem, m, nfolds = 101L), "`nfolds`")
  expect_error(fs_select(sim$problem, m, rule = "max"), "`rule`")
})
