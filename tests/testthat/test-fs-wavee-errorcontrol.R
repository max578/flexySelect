# Stability selection (stabs, sharp) and knockoffs (knockoff), checked
# against direct calls to the backends under the same seed.

# knockoff::stat.glmnet_coefdiff() asks parallel::detectCores() even for
# cores = 1L and fails on a platform that cannot report a count (it returns
# NA there). Where that is so, report two cores for the length of the test;
# nothing else about the statistic changes.
local_cores_reported <- function(env = parent.frame()) {
  if (is.na(parallel::detectCores())) {
    testthat::local_mocked_bindings(detectCores = function(...) 2L,
      .package = "parallel", .env = env)
  }
  invisible(NULL)
}

# A design with enough true columns for knockoff+ at fdr = 0.1, which needs
# at least 1 / fdr = 10 positive statistics before it selects anything
strong_design <- function(family = "gaussian", seed = 3L) {
  fs_design(n = 400L, p = 30L, n_true = 12L, r2 = 0.8, family = family,
    seed = seed)
}

test_that("stability_stabs matches a direct stabsel() call under one seed", {
  skip_if_not_installed("stabs")
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 200L, p = 15L, n_true = 3L, r2 = 0.6, seed = 3L)
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_stability_stabs(), seed = 7L)
  set.seed(7L)
  ref <- stabs::stabsel(pr$x, pr$y, fitfun = stabs::glmnet.lasso,
    args.fitfun = list(family = "gaussian"), cutoff = 0.75, PFER = 1,
    B = 50L, verbose = FALSE, mc.cores = 1L)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, as.integer(unname(ref$selected)))
  expect_equal(res$scores, as.numeric(unname(ref$max)))
  expect_identical(res$score_type, "ranking")
  expect_true(length(res$selected) >= 1L)
})

test_that("stability_sharp matches a direct VariableSelection() call", {
  skip_if_not_installed("sharp")
  skip_if_not_installed("glmnet")
  sim <- fs_design(n = 200L, p = 15L, n_true = 3L, r2 = 0.6, seed = 3L)
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_stability_sharp(), seed = 7L)
  set.seed(7L)
  seed <- sample.int(.Machine$integer.max, 1L)
  fit <- sharp::VariableSelection(xdata = pr$x, ydata = pr$y,
    family = "gaussian", K = 100L, tau = 0.5, seed = seed, PFER_thr = 1,
    verbose = FALSE)
  id <- sharp::ArgmaxId(fit)
  sel <- which(fit$selprop[id[1L, 1L], ] >= fit$params$pi_list[id[1L, 2L]])
  expect_identical(res$status, "selected")
  expect_identical(res$selected, unname(sel))
  expect_equal(res$scores, as.numeric(fit$selprop[id[1L, 1L], ]))
  expect_true(length(res$selected) >= 1L)
})

test_that("knockoff matches a direct knockoff.filter() call", {
  skip_if_not_installed("knockoff")
  skip_if_not_installed("glmnet")
  local_cores_reported()
  sim <- strong_design()
  pr <- sim$problem
  res <- fs_select(pr, .fs_method_knockoff(), seed = 7L)
  set.seed(7L)
  ref <- knockoff::knockoff.filter(pr$x, pr$y,
    statistic = function(X, X_k, y) {
      knockoff::stat.glmnet_coefdiff(X, X_k, y, family = "gaussian",
        cores = 1L)
    }, fdr = 0.1, offset = 1)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, as.integer(unname(ref$selected)))
  expect_equal(res$scores, as.numeric(ref$statistic))
  expect_true(length(res$selected) >= 1L)
})

test_that("the sharp PFER target is passed on and binds", {
  skip_if_not_installed("sharp")
  skip_if_not_installed("glmnet")
  # On this design the constraint is active: PFER = 0.05 selects nothing
  # and PFER = 1 selects columns
  pr <- fs_design(n = 100L, p = 30L, n_true = 8L, r2 = 0.4, seed = 1L)$problem
  direct <- function(PFER) {
    set.seed(1L)
    seed <- sample.int(.Machine$integer.max, 1L)
    fit <- sharp::VariableSelection(xdata = pr$x, ydata = pr$y,
      family = "gaussian", K = 100L, tau = 0.5, seed = seed,
      PFER_thr = PFER, verbose = FALSE)
    unname(which(sharp::SelectedVariables(fit) == 1))
  }
  for (target in c(0.05, 1)) {
    res <- fs_select(pr, .fs_method_stability_sharp(), PFER = target,
      seed = 1L)
    expect_identical(res$selected, direct(target), label = target)
  }
  expect_lt(length(direct(0.05)), length(direct(1)))
})

test_that("the knockoff offset is passed on and changes the threshold", {
  skip_if_not_installed("knockoff")
  skip_if_not_installed("glmnet")
  local_cores_reported()
  # Design where knockoff (offset 0) selects columns and knockoff+ none
  pr <- fs_design(n = 200L, p = 30L, n_true = 8L, r2 = 0.5, seed = 2L)$problem
  direct <- function(offset) {
    set.seed(1L)
    ref <- knockoff::knockoff.filter(pr$x, pr$y,
      statistic = function(X, X_k, y) {
        knockoff::stat.glmnet_coefdiff(X, X_k, y, family = "gaussian",
          cores = 1L)
      }, fdr = 0.1, offset = offset)
    as.integer(unname(ref$selected))
  }
  for (offset in c(0L, 1L)) {
    res <- fs_select(pr, .fs_method_knockoff(), offset = offset, seed = 1L)
    expect_identical(res$selected, direct(offset), label = offset)
  }
  expect_lt(length(direct(1)), length(direct(0)))
})

test_that("the declared error control and its target are in the method", {
  expect_identical(.fs_method_stability_stabs()$controls, "PFER")
  expect_identical(.fs_method_stability_sharp()$controls, "PFER")
  expect_identical(.fs_method_knockoff()$controls, "FDR")
  expect_equal(.fs_method_stability_stabs()$tuning$PFER, 1)
  expect_equal(.fs_method_stability_sharp()$tuning$PFER, 1)
  expect_equal(.fs_method_knockoff()$tuning$fdr, 0.1)
  expect_identical(.fs_method_knockoff()$tuning$offset, 1L)
  # the tuning defaults are the backends' own where the backend has one
  expect_equal(.fs_method_stability_sharp()$tuning$K,
    formals(sharp::VariableSelection)$K)
  expect_equal(.fs_method_stability_sharp()$tuning$tau,
    formals(sharp::VariableSelection)$tau)
  expect_equal(.fs_method_knockoff()$tuning$fdr,
    formals(knockoff::knockoff.filter)$fdr)
  expect_equal(.fs_method_knockoff()$tuning$offset,
    formals(knockoff::knockoff.filter)$offset)
})

test_that("a tighter PFER target never selects more (stabs)", {
  skip_if_not_installed("stabs")
  skip_if_not_installed("glmnet")
  sim <- strong_design()
  loose <- fs_select(sim$problem, .fs_method_stability_stabs(), PFER = 5,
    seed = 2L)
  tight <- fs_select(sim$problem, .fs_method_stability_stabs(), PFER = 0.1,
    seed = 2L)
  expect_lte(length(tight$selected), length(loose$selected))
})

test_that("a strong-signal design selects the truth", {
  skip_if_not_installed("stabs")
  skip_if_not_installed("sharp")
  skip_if_not_installed("knockoff")
  skip_if_not_installed("glmnet")
  skip_on_cran()
  local_cores_reported()
  # Stability selection at PFER = 1 takes only a handful of columns per
  # fit, so its design has a few strong columns; knockoff+ needs the wider
  # design from strong_design()
  few <- fs_design(n = 400L, p = 30L, n_true = 4L, r2 = 0.8, seed = 1L)
  cases <- list(
    list(.fs_method_stability_stabs(), few),
    list(.fs_method_stability_sharp(), few),
    list(.fs_method_knockoff(), strong_design())
  )
  for (case in cases) {
    res <- fs_select(case[[2L]]$problem, case[[1L]], seed = 5L)
    truth <- case[[2L]]$truth$support
    lab <- case[[1L]]$id
    expect_identical(res$status, "selected", label = lab)
    # the whole support, and at most one extra column at these targets
    expect_true(all(truth %in% res$selected), label = lab)
    expect_lte(length(setdiff(res$selected, truth)), 1L, label = lab)
  }
})

test_that("a null design selects (almost) nothing", {
  skip_if_not_installed("stabs")
  skip_if_not_installed("knockoff")
  skip_if_not_installed("glmnet")
  local_cores_reported()
  sim <- fs_design(n = 200L, p = 15L, n_true = 0L, r2 = 0, seed = 3L)
  expect_lte(length(fs_select(sim$problem, .fs_method_stability_stabs(),
    seed = 1L)$selected), 1L)
  expect_identical(fs_select(sim$problem, .fs_method_knockoff(),
    seed = 1L)$selected, integer(0L))
})

test_that("bad tuning values stop with a message naming the argument", {
  sim <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  stabs_m <- .fs_method_stability_stabs()
  expect_error(fs_select(sim$problem, stabs_m, PFER = 0), "`PFER`")
  expect_error(fs_select(sim$problem, stabs_m, PFER = c(1, 2)), "`PFER`")
  expect_error(fs_select(sim$problem, stabs_m, PFER = "a"), "`PFER`")
  expect_error(fs_select(sim$problem, stabs_m, cutoff = 0.3), "`cutoff`")
  expect_error(fs_select(sim$problem, stabs_m, cutoff = 1), "`cutoff`")
  expect_error(fs_select(sim$problem, stabs_m, B = 0L), "`B`")
  expect_error(fs_select(sim$problem, stabs_m, B = 2.5), "`B`")
  sharp_m <- .fs_method_stability_sharp()
  expect_error(fs_select(sim$problem, sharp_m, PFER = -1), "`PFER`")
  expect_error(fs_select(sim$problem, sharp_m, K = 1L), "`K`")
  expect_error(fs_select(sim$problem, sharp_m, K = 10.5), "`K`")
  expect_error(fs_select(sim$problem, sharp_m, tau = 1), "`tau`")
  expect_error(fs_select(sim$problem, sharp_m, tau = 0), "`tau`")
  ko_m <- .fs_method_knockoff()
  expect_error(fs_select(sim$problem, ko_m, fdr = 0), "`fdr`")
  expect_error(fs_select(sim$problem, ko_m, fdr = 1.5), "`fdr`")
  expect_error(fs_select(sim$problem, ko_m, offset = 2), "`offset`")
  expect_error(fs_select(sim$problem, ko_m, offset = "a"), "`offset`")
})

test_that("each declared family returns a selection", {
  skip_if_not_installed("stabs")
  skip_if_not_installed("sharp")
  skip_if_not_installed("knockoff")
  skip_if_not_installed("glmnet")
  local_cores_reported()
  for (m in list(.fs_method_stability_stabs(), .fs_method_stability_sharp(),
    .fs_method_knockoff())) {
    for (fam in m$families) {
      sim <- fs_design(n = 200L, p = 10L, n_true = 3L, r2 = 0.5,
        family = fam, seed = 2L)
      res <- fs_select(sim$problem, m, seed = 4L)
      lab <- paste(m$id, fam)
      expect_identical(res$status, "selected", label = lab)
      expect_identical(res$score_type, "ranking", label = lab)
      expect_length(res$scores, 10L)
    }
  }
})

test_that("the methods declare their families, backend and route", {
  expect_identical(.fs_method_stability_stabs()$families,
    c("gaussian", "binomial", "poisson"))
  expect_identical(.fs_method_stability_sharp()$families,
    c("gaussian", "binomial"))
  expect_identical(.fs_method_knockoff()$families,
    c("gaussian", "binomial", "poisson"))
  for (m in list(.fs_method_stability_stabs(), .fs_method_stability_sharp(),
    .fs_method_knockoff())) {
    expect_identical(m$route, "whitened")
    expect_identical(m$carries, character(0L))
    expect_true(m$backend[[1L]] %in% c("stabs", "sharp", "knockoff"))
  }
})

test_that("a problem with groups is declined", {
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  for (m in list(.fs_method_stability_stabs(), .fs_method_stability_sharp(),
    .fs_method_knockoff())) {
    res <- fs_select(sim, m)
    expect_identical(res$status, "declined", label = m$id)
    expect_identical(res$reason_code, "selection_method_route_unavailable",
      label = m$id)
  }
})
