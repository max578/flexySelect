# buildmer_step (buildmer, lme4 back end), checked against direct calls to
# buildmer::buildmer().

direct_buildmer <- function(problem, crit = "LRT") {
  x <- problem$x
  p <- ncol(x)
  d <- data.frame(yy = problem$y, x)
  names(d) <- c("yy", paste0("v", seq_len(p)))
  kept <- "1"
  if (!is.null(problem$groups)) {
    d$g <- problem$groups
    kept <- c(kept, "(1 | g)")
    for (s in match(problem$slopes, colnames(x))) {
      kept <- c(kept, paste0("(0 + v", s, " | g)"))
    }
  }
  fam <- switch(problem$family, gaussian = gaussian(), binomial = binomial(),
    poisson = poisson())
  fit <- buildmer::buildmer(
    stats::as.formula(paste("yy ~", paste0("v", seq_len(p), collapse = " + "))),
    data = d, family = fam,
    buildmerControl = buildmer::buildmerControl(
      direction = c("order", "backward"), crit = crit,
      include = paste(kept, collapse = " + "), quiet = TRUE,
      calc.summary = FALSE))
  b <- if (is.null(problem$groups)) stats::coef(fit@model) else
    lme4::fixef(fit@model)
  b <- b[names(b) != "(Intercept)"]
  idx <- as.integer(sub("^v", "", names(b)))
  est <- numeric(p)
  est[idx] <- b
  list(selected = sort(idx), beta = est)
}

test_that("buildmer_step matches a direct buildmer() call", {
  skip_on_cran()
  skip_if_not_installed("buildmer")
  skip_if_not_installed("lme4")
  sims <- list(
    plain = fs_design(n = 200L, p = 8L, n_true = 3L, seed = 3L),
    groups = fs_design(n = 200L, p = 8L, n_true = 3L, n_groups = 10L,
      r2_group = 0.2, seed = 3L),
    slopes = fs_design(n = 300L, p = 8L, n_true = 3L, n_groups = 10L,
      r2_group = 0.2, slope = 1L, r2_slope = 0.2, seed = 3L)
  )
  for (nm in names(sims)) {
    for (crit in c("LRT", "BIC")) {
      lab <- paste(nm, crit)
      res <- fs_select(sims[[nm]]$problem, .fs_method_buildmer(),
        criterion = crit, seed = 7L)
      ref <- direct_buildmer(sims[[nm]]$problem, crit)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$selected, ref$selected, label = lab)
      expect_equal(res$estimates, ref$beta, label = lab)
    }
  }
})

test_that("the random part is kept and estimates are the fixed effects", {
  skip_if_not_installed("buildmer")
  skip_if_not_installed("lme4")
  sim <- fs_design(n = 300L, p = 8L, n_true = 3L, n_groups = 10L,
    r2_group = 0.2, slope = 1L, r2_slope = 0.2, seed = 3L)
  res <- fs_select(sim$problem, .fs_method_buildmer(), seed = 1L)
  expect_identical(res$status, "selected")
  expect_true(all(res$estimates[-res$selected] == 0))
  expect_true(all(res$estimates[res$selected] != 0))
  # A strong, noise-free fixed effect keeps its sign and size.
  strong <- fs_design(n = 300L, p = 6L, n_true = 2L, r2 = 0.9, n_groups = 6L,
    r2_group = 0.05, seed = 5L)
  r2 <- fs_select(strong$problem, .fs_method_buildmer())
  true <- strong$truth$support
  expect_true(all(true %in% r2$selected))
  expect_equal(r2$estimates[true], strong$truth$beta[true], tolerance = 0.3)
})

test_that("each declared family runs and returns a selection", {
  skip_if_not_installed("buildmer")
  skip_if_not_installed("lme4")
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- fs_design(n = 200L, p = 6L, n_true = 2L, r2 = 0.5, family = fam,
      n_groups = 8L, r2_group = 0.1, seed = 2L)
    res <- fs_select(sim$problem, .fs_method_buildmer())
    expect_identical(res$status, "selected", label = fam)
  }
})

test_that("each declared structure runs and returns a selection", {
  skip_if_not_installed("buildmer")
  skip_if_not_installed("lme4")
  groups <- fs_design(n = 200L, p = 6L, n_true = 2L, n_groups = 8L,
    r2_group = 0.2, seed = 4L)
  slopes <- fs_design(n = 300L, p = 6L, n_true = 2L, n_groups = 8L,
    r2_group = 0.2, slope = 1L, r2_slope = 0.2, seed = 4L)
  expect_identical(
    fs_select(groups$problem, .fs_method_buildmer())$status, "selected")
  expect_identical(
    fs_select(slopes$problem, .fs_method_buildmer())$status, "selected")
})

test_that("an undeclared structure is declined", {
  skip_if_not_installed("buildmer")
  sim <- fs_design(n = 100L, p = 5L, n_true = 2L, relmat = "linear",
    r2_relmat = 0.2, seed = 1L)
  res <- fs_select(sim$problem, .fs_method_buildmer())
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
  expect_identical(.fs_method_buildmer()$carries, c("groups", "slopes"))
})

test_that("the method declares its families, route and backend", {
  m <- .fs_method_buildmer()
  expect_identical(m$id, "buildmer_step")
  expect_identical(m$families, c("gaussian", "binomial", "poisson"))
  expect_identical(m$backend, "buildmer")
  expect_identical(m$route, "native")
  expect_identical(m$output, "set")
})

test_that("bad tuning values stop with a message naming the argument", {
  skip_if_not_installed("buildmer")
  sim <- fs_design(n = 100L, p = 5L, n_true = 2L, seed = 1L)
  m <- .fs_method_buildmer()
  expect_error(fs_select(sim$problem, m, criterion = "p"), "`criterion`")
  expect_error(fs_select(sim$problem, m, criterion = 1), "`criterion`")
  expect_error(fs_select(sim$problem, m, criterion = c("AIC", "BIC")),
    "`criterion`")
})
