# The rpql adapter: a direct call to rpql::rpqlseq written out by hand, the
# tuning checks, each declared family and random structure, and the decline
# of the structure the method does not carry.

rpql_sim <- function(family = "gaussian", n = 150L, p = 8L, slope = NULL,
                     relmat = NULL, seed = 2L) {
  fs_design(n = n, p = p, n_true = 3L, n_groups = 10L, r2_group = 0.2,
    family = family, slope = slope, r2_slope = if (is.null(slope)) 0 else 0.15,
    relmat = relmat, r2_relmat = if (is.null(relmat)) 0 else 0.1, seed = seed)
}

test_that("a Gaussian grouped run matches a direct rpqlseq call, same seed", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  sim <- rpql_sim()
  res <- fs_select(sim$problem, .fs_method_rpql(), seed = 7L)
  expect_identical(res$status, "selected")

  pr <- sim$problem
  set.seed(7L)
  sx <- apply(pr$x, 2L, sd)
  x <- scale(pr$x)
  sy <- sd(pr$y)
  y <- pr$y / sy
  g <- as.integer(pr$groups)
  xmat <- unname(cbind(1, x))
  zmat <- matrix(1, nrow(x), 1L)
  sat <- lme4::lmer(y ~ xmat - 1 + (zmat - 1 | g), data = data.frame(y = y, g = g))
  st <- rpql::build.start.fit(sat, gamma = c(2, 2))
  st$pen.weights$random[[1L]] <- 0
  lam <- cbind(exp(seq(log(1e-6), log(10), length.out = 40L)), 0)
  fit <- rpql::rpqlseq(y = y, X = xmat, Z = list(zmat), id = list(g),
    family = gaussian(), lambda = lam, pen.type = "adl",
    pen.weights = st$pen.weights, start = st)
  b <- fit$best.fits[[3L]]
  est <- unname(b$fixef[-1L]) * sy / sx
  est[!(2:(ncol(pr$x) + 1L)) %in% b$nonzero.fixef] <- 0

  expect_identical(res$selected, unname(which(est != 0)))
  expect_equal(unname(res$estimates), unname(est))
  expect_equal(unname(res$scores), unname(abs(est)))
  expect_true(all(sim$truth$support %in% res$selected))
})

test_that("a bad tuning value stops with a message naming the argument", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  pr <- rpql_sim()$problem
  bad <- function(...) .fs_run_rpql(pr, utils::modifyList(
    .fs_method_rpql()$tuning, list(...)))
  expect_error(bad(ic = "bic2"), "`ic`")
  expect_error(bad(ic = c("aic", "bic")), "`ic`")
  expect_error(bad(gamma = 0), "`gamma`")
  expect_error(bad(gamma = "2"), "`gamma`")
  expect_error(bad(n_lambda = 1), "`n_lambda`")
  expect_error(bad(n_lambda = 10.5), "`n_lambda`")
  expect_error(bad(lambda_range = c(1, 0.1)), "`lambda_range`")
  expect_error(bad(lambda_range = 1), "`lambda_range`")
})

test_that("the information criterion changes the chosen fit as declared", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  pr <- rpql_sim()$problem
  m <- .fs_method_rpql()
  aic <- fs_select(pr, m, ic = "aic", seed = 7L)
  bic <- fs_select(pr, m, ic = "bic", seed = 7L)
  expect_identical(aic$status, "selected")
  expect_gte(length(aic$selected), length(bic$selected))
})

test_that("each declared family returns a selected status", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  m <- .fs_method_rpql()
  expect_setequal(m$families, c("gaussian", "binomial", "poisson", "negbin"))
  for (fam in c("binomial", "poisson")) {
    # lme4 may report a convergence warning on the saturated fit
    res <- suppressWarnings(
      fs_select(rpql_sim(fam, n = 200L, p = 6L)$problem, m, seed = 7L))
    expect_identical(res$status, "selected", info = fam)
  }
})

test_that("the negative binomial family returns a selected status", {
  skip_on_cran()
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  res <- fs_select(rpql_sim("negbin", n = 200L, p = 6L)$problem,
    .fs_method_rpql(), seed = 7L)
  expect_identical(res$status, "selected")
})

test_that("each declared random structure returns a selected status", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  m <- .fs_method_rpql()
  expect_setequal(m$carries, c("groups", "slopes"))
  expect_identical(m$route, "native")
  grp <- fs_select(rpql_sim()$problem, m, seed = 7L)
  expect_identical(grp$status, "selected")
  slp <- suppressWarnings(
    fs_select(rpql_sim(slope = 2L, n = 200L)$problem, m, seed = 7L))
  expect_identical(slp$status, "selected")
})

test_that("a relationship matrix is declined as an uncarried structure", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  res <- fs_select(rpql_sim(relmat = "linear", n = 100L)$problem,
    .fs_method_rpql(), seed = 7L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
})

test_that("a problem without groups is declined, not run", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  expect_identical(.fs_method_rpql()$requires, "groups")
  res <- fs_select(sim$problem, .fs_method_rpql())
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_structure_absent")
})

test_that("a random-slope run matches a direct call with the slope in Z", {
  skip_if_not_installed("rpql")
  skip_if_not_installed("lme4")
  sim <- rpql_sim(slope = 2L, n = 200L)
  pr <- sim$problem
  res <- suppressWarnings(fs_select(pr, .fs_method_rpql(), seed = 7L))
  expect_identical(res$status, "selected")

  set.seed(7L)
  sx <- apply(pr$x, 2L, sd)
  x <- scale(pr$x)
  sy <- sd(pr$y)
  y <- pr$y / sy
  g <- as.integer(pr$groups)
  xmat <- unname(cbind(1, x))
  zmat <- unname(cbind(1, x[, pr$slopes]))
  sat <- suppressWarnings(
    lme4::lmer(y ~ xmat - 1 + (zmat - 1 | g), data = data.frame(y = y, g = g)))
  st <- rpql::build.start.fit(sat, gamma = c(2, 2))
  st$pen.weights$random[[1L]] <- rep(0, 2L)
  lam <- cbind(exp(seq(log(1e-6), log(10), length.out = 40L)), 0)
  fit <- rpql::rpqlseq(y = y, X = xmat, Z = list(zmat), id = list(g),
    family = gaussian(), lambda = lam, pen.type = "adl",
    pen.weights = st$pen.weights, start = st)
  b <- fit$best.fits[[3L]]
  est <- unname(b$fixef[-1L]) * sy / sx
  est[!(2:(ncol(pr$x) + 1L)) %in% b$nonzero.fixef] <- 0
  expect_equal(unname(res$estimates), unname(est))
  # the random slope is left unpenalised: both random effects stay in
  expect_identical(unname(b$nonzero.ranef[[1L]]), 1:2)
})
