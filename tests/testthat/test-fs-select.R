# fs_method(), fs_methods(), fs_select() and fs_benchmark(): the registry,
# typed declines, and one status row for every method-by-simulation cell
# (criterion 4), tested with planted methods that fail in each way a method
# can fail.

sims_small <- function(k = 3L, ...) {
  lapply(seq_len(k), function(r) {
    fs_design(n = 120L, p = 12L, n_true = 3L, r2 = 0.6, seed = r, ...)
  })
}

method_first_two <- function() {
  fs_method("first_two", "Always the first two columns",
    run = function(problem, tuning) list(selected = 1:2))
}

method_stop <- function() {
  fs_method("planted_error", "Fails with an error",
    run = function(problem, tuning) stop("planted failure"))
}

method_malformed <- function() {
  fs_method("planted_malformed", "Returns a column that does not exist",
    run = function(problem, tuning) list(selected = ncol(problem$x) + 1L))
}

method_warns <- function() {
  fs_method("planted_warning", "Warns and still selects",
    run = function(problem, tuning) {
      warning("planted warning")
      list(selected = 1L)
    })
}


# Criterion 4: no silent loss -------------------------------------------------

test_that("every method-by-simulation cell returns a status row", {
  sims <- sims_small(3L)
  methods <- list(method_first_two(), method_stop(), method_malformed(),
    method_warns(), "marginal_bh")
  bm <- fs_benchmark(sims, methods, seed = 11L)
  st <- bm$status
  expect_s3_class(bm, "fs_benchmark")
  expect_identical(nrow(st), 15L)
  expect_setequal(paste(st$replicate, st$method),
    paste(rep(1:3, each = 5L), c("first_two", "planted_error",
      "planted_malformed", "planted_warning", "marginal_bh")))
  expect_false(anyNA(st$status))
  expect_true(all(st$status[st$method == "planted_error"] == "error"))
  expect_match(st$message[st$method == "planted_error"], "planted failure")
  expect_true(all(st$status[st$method == "planted_malformed"] == "error"))
  expect_match(st$message[st$method == "planted_malformed"], "column")
  expect_true(all(st$status[st$method == "planted_warning"] == "selected"))
  expect_true(all(st$n_warnings[st$method == "planted_warning"] == 1L))
  expect_true(all(st$status[st$method == "first_two"] == "selected"))
  expect_true(all(st$n_selected[st$method == "first_two"] == 2L))
  expect_length(bm$results, 15L)
})

test_that("a failing cell does not stop the cells after it", {
  bm <- fs_benchmark(sims_small(2L), list(method_stop(), method_first_two()),
    seed = 1L)
  expect_identical(bm$status$status,
    c("error", "selected", "error", "selected"))
})

test_that("a fit that did not converge keeps its set and is flagged", {
  unconverged <- fs_method("planted_unconverged", "Selects without converging",
    run = function(problem, tuning) list(selected = 1:2, converged = FALSE))
  converged <- fs_method("planted_converged", "Selects and converges",
    run = function(problem, tuning) list(selected = 1:2, converged = TRUE))
  sims <- sims_small(2L)
  res <- fs_select(sims[[1L]], unconverged)
  expect_identical(res$status, "selected")
  expect_identical(res$selected, 1:2)
  expect_false(res$converged)
  expect_true(fs_select(sims[[1L]], converged)$converged)
  # A method that does not report convergence carries NA.
  expect_identical(fs_select(sims[[1L]], method_first_two())$converged, NA)

  bm <- fs_benchmark(sims, list(unconverged, converged, method_first_two(),
    method_stop()), seed = 1L)
  st <- bm$status
  expect_type(st$converged, "logical")
  expect_identical(st$converged,
    rep(c(FALSE, TRUE, NA, NA), times = 2L))
  expect_true(all(st$status[st$method == "planted_unconverged"] == "selected"))
  expect_true("planted_unconverged" %in% bm$score$method)
})

test_that("a method must report convergence as a single TRUE or FALSE", {
  for (bad in list("yes", NA, c(TRUE, FALSE))) {
    m <- fs_method("planted_bad_flag", "Bad convergence flag",
      run = function(problem, tuning) list(selected = 1L, converged = bad))
    expect_error(fs_select(sims_small(1L)[[1L]], m), "`converged`")
  }
})

test_that("declines are rows with their reason code", {
  sims <- sims_small(2L, family = "negbin")
  bm <- fs_benchmark(sims, "marginal_bh", seed = 1L)
  expect_identical(bm$status$status, c("declined", "declined"))
  expect_identical(bm$status$reason_code,
    rep("selection_method_family_unsupported", 2L))
})

test_that("cells that selected are scored and the others are not", {
  bm <- fs_benchmark(sims_small(3L), list(method_first_two(), method_stop()),
    seed = 1L, truth_def = "exact")
  expect_identical(unique(bm$score$method), "first_two")
  tpr <- bm$score$mean[bm$score$metric == "tpr"]
  expect_length(tpr, 1L)
  expect_true(is.finite(tpr))
})


# Seeds -------------------------------------------------------------------------

test_that("a benchmark repeats from its seed and leaves the caller's stream", {
  noisy <- fs_method("noisy", "Two random columns",
    run = function(problem, tuning) {
      list(selected = sample.int(ncol(problem$x), 2L))
    })
  set.seed(99L)
  before <- .Random.seed
  a <- fs_benchmark(sims_small(2L), list(noisy), seed = 5L)
  expect_identical(.Random.seed, before)
  b <- fs_benchmark(sims_small(2L), list(noisy), seed = 5L)
  expect_identical(lapply(a$results, `[[`, "selected"),
    lapply(b$results, `[[`, "selected"))
  c <- fs_benchmark(sims_small(2L), list(noisy), seed = 6L)
  expect_false(identical(lapply(a$results, `[[`, "selected"),
    lapply(c$results, `[[`, "selected")))
})


# Typed declines from fs_select() ----------------------------------------------

test_that("a family outside the method's list is declined, not run", {
  ran <- FALSE
  m <- fs_method("gauss_only", "Gaussian only", families = "gaussian",
    run = function(problem, tuning) {
      ran <<- TRUE
      list(selected = 1L)
    })
  sim <- fs_design(n = 80L, p = 6L, n_true = 2L, family = "poisson",
    seed = 1L)
  res <- fs_select(sim$problem, m)
  expect_s3_class(res, "fs_result")
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_family_unsupported")
  expect_s3_class(res$condition, "flexybayes_refusal")
  expect_false(ran)
})

test_that("a missing backend is declined with its name and install line", {
  m <- fs_method("ghost", "Needs a package that is not there",
    backend = "notAPackage.flexySelect",
    run = function(problem, tuning) list(selected = 1L))
  res <- fs_select(sims_small(1L)[[1L]]$problem, m)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_backend_absent")
  expect_match(res$message, "notAPackage.flexySelect", fixed = TRUE)
  expect_match(res$message, "install.packages", fixed = TRUE)
})

test_that("random effects outside a native route are declined", {
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  res <- fs_select(sim$problem, "marginal_bh")
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
  native <- fs_method("native_stub", "Fits the groups itself",
    route = "native", carries = "groups",
    run = function(problem, tuning) list(selected = 1L))
  expect_identical(fs_select(sim$problem, native)$status, "selected")
})

test_that("a native method declines a structure it does not carry", {
  ran <- FALSE
  native <- fs_method("native_stub", "Fits grouped intercepts only",
    route = "native", carries = "groups",
    run = function(problem, tuning) {
      ran <<- TRUE
      list(selected = 1L)
    })
  sim <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, slope = 1L, r2_slope = 0.1, seed = 1L)
  expect_false(is.null(sim$problem$slopes))
  res <- fs_select(sim$problem, native)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_route_unavailable")
  expect_match(res$message, "slopes", fixed = TRUE)
  expect_false(ran)
  bare <- fs_method("native_bare", "Declares nothing",
    route = "native", run = function(problem, tuning) list(selected = 1L))
  grouped <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  expect_identical(fs_select(grouped$problem, bare)$reason_code,
    "selection_method_route_unavailable")
})

test_that("a method declines a problem without a structure it requires", {
  ran <- FALSE
  needs_groups <- fs_method("needs_groups", "Fits grouped intercepts only",
    route = "native", carries = "groups", requires = "groups",
    run = function(problem, tuning) {
      ran <<- TRUE
      list(selected = 1L)
    })
  flat <- fs_design(n = 100L, p = 6L, n_true = 2L, seed = 1L)
  res <- fs_select(flat$problem, needs_groups)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_structure_absent")
  expect_match(res$message, "groups", fixed = TRUE)
  expect_false(ran)
  grouped <- fs_design(n = 120L, p = 8L, n_true = 2L, n_groups = 10L,
    r2_group = 0.2, seed = 1L)
  expect_identical(fs_select(grouped$problem, needs_groups)$status, "selected")
  expect_true(ran)
})

test_that("`requires` names only structures the method carries", {
  run <- function(problem, tuning) list(selected = 1L)
  expect_error(fs_method("m", "M", run = run, route = "native",
    carries = "groups", requires = "relmat"), "`requires`")
  expect_error(fs_method("m", "M", run = run, route = "native",
    carries = "groups", requires = "clusters"), "`requires`")
  expect_identical(fs_method("m", "M", run = run)$requires, character(0L))
})

test_that("fs_select() lets a method's error through", {
  expect_error(fs_select(sims_small(1L)[[1L]]$problem, method_stop()),
    "planted failure")
})


# fs_method() and fs_methods() ---------------------------------------------------

test_that("fs_method() checks what a method declares", {
  run <- function(problem, tuning) list(selected = 1L)
  expect_error(fs_method("", "x", run = run), "id")
  expect_error(fs_method("a", "x", run = "not a function"), "run")
  expect_error(fs_method("a", "x", run = function(problem) NULL), "run")
  expect_error(fs_method("a", "x", run = run, families = "weibull"),
    "families")
  expect_error(fs_method("a", "x", run = run, route = "sideways"), "route")
  expect_error(fs_method("a", "x", run = run, tuning = list(1)), "tuning")
})

test_that("tuning given to fs_select() must be declared by the method", {
  sim <- sims_small(1L)[[1L]]
  expect_error(fs_select(sim$problem, "marginal_bh", nonsense = 1),
    "nonsense")
  strict <- fs_select(sim$problem, "marginal_bh", q = 1e-12)
  loose <- fs_select(sim$problem, "marginal_bh", q = 0.5)
  expect_lte(length(strict$selected), length(loose$selected))
  expect_identical(strict$provenance$tuning$q, 1e-12)
})

test_that("fs_methods() lists the registry with availability", {
  tab <- fs_methods()
  expect_s3_class(tab, "data.frame")
  expect_true("marginal_bh" %in% tab$id)
  expect_named(tab, c("id", "name", "route", "families", "output",
    "backend", "protects", "maturity", "available", "controls", "tuning"))
  expect_true(all(tab$available[tab$backend == ""]))
  expect_error(fs_select(sims_small(1L)[[1L]]$problem, "no_such_method"),
    "no_such_method")
})

test_that("fs_methods() lists experimental methods only under maturity = 'all'", {
  reg <- .fs_registry()[c("marginal_bh", "forward_stepwise")]
  reg$forward_stepwise$maturity <- "experimental"
  local_mocked_bindings(.fs_registry = function() reg)
  expect_identical(fs_methods()$id, "marginal_bh")
  expect_identical(fs_methods(maturity = "all")$id,
    c("marginal_bh", "forward_stepwise"))
  expect_error(fs_methods(maturity = "some"), "`maturity` must be one of")
})

test_that("fs_select() keeps a method's path and nested record", {
  sim <- sims_small(1L)[[1L]]
  plain <- fs_select(sim$problem, "marginal_bh", q = 0.05)
  expect_null(plain$path)
  expect_null(plain$nested)
  m <- fs_method(id = "with_path", name = "with path",
    families = "gaussian", output = "path",
    run = function(problem, tuning) {
      list(selected = 1L, path = list(1L, 1:2), nested = list(size = 1L))
    })
  res <- fs_select(sim$problem, m)
  expect_identical(res$path, list(1L, 1:2))
  expect_identical(res$nested, list(size = 1L))
})


# Marginal screening with false-discovery control --------------------------------

test_that("marginal_bh matches per-column tests and p.adjust()", {
  for (fam in c("gaussian", "binomial", "poisson")) {
    sim <- fs_design(n = 150L, p = 10L, n_true = 3L, r2 = 0.5, family = fam,
      seed = 3L)
    x <- sim$problem$x
    y <- sim$problem$y
    # the slope's t-test for a Gaussian response, the t-test of the
    # correlation for the others
    pval <- vapply(seq_len(ncol(x)), function(j) {
      if (fam == "gaussian") {
        return(summary(stats::lm(y ~ x[, j]))$coefficients[2L, 4L])
      }
      stats::cor.test(x[, j], y)$p.value
    }, numeric(1L))
    adj <- stats::p.adjust(pval, method = "BH")
    res <- fs_select(sim$problem, "marginal_bh", q = 0.1)
    expect_identical(res$selected, which(adj <= 0.1), label = fam)
    expect_equal(res$scores, -log10(pval), tolerance = 1e-6, label = fam)
    expect_identical(res$score_type, "ranking")
  }
})

test_that("marginal_bh finds strong independent signal and little noise", {
  strong <- fs_design(n = 400L, p = 40L, n_true = 4L, r2 = 0.8, seed = 4L)
  res <- fs_select(strong$problem, "marginal_bh")
  expect_true(all(strong$truth$support %in% res$selected))
  null <- fs_design(n = 400L, p = 40L, n_true = 1L, r2 = 1e-6, seed = 4L)
  expect_lte(length(fs_select(null$problem, "marginal_bh")$selected), 2L)
})

test_that("a method may return its path as a list of supports", {
  sim <- sims_small(1L)[[1L]]$problem
  p <- ncol(sim$x)
  with_path <- function(path) {
    fs_method("pathy", "Returns a path", output = "path",
      run = function(problem, tuning) list(selected = 1L, path = path))
  }
  expect_identical(fs_select(sim, with_path(list(1L, c(1L, 2L))))$status,
    "selected")
  expect_error(fs_select(sim, with_path(list(1L, p + 1L))), "`path`")
  expect_error(fs_select(sim, with_path(c(1L, 2L))), "`path`")
})

test_that("a method declares its maturity and fs_methods() lists it", {
  run <- function(problem, tuning) list(selected = 1L)
  expect_identical(fs_method("m", "M", run = run)$maturity, "established")
  expect_identical(fs_method("m", "M", run = run,
    maturity = "experimental")$maturity, "experimental")
  expect_error(fs_method("m", "M", run = run, maturity = "beta"), "`maturity`")
  expect_true("maturity" %in% names(fs_methods()))
})
