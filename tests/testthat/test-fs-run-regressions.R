# fs_run() and the plan of fs_study(): generator kinds, convergence flags,
# method names, plan hashes, draws that fail, and checkpoint directories.

no_runtime <- function(run) {
  run$runtime <- 0
  run
}

# Restore the caller's kinds at the end of the calling test.
with_kind <- function(kind, code) {
  old <- RNGkind()
  on.exit(suppressWarnings(do.call(RNGkind, as.list(old))))
  suppressWarnings(do.call(RNGkind, as.list(kind)))
  force(code)
}

# A selector whose choice depends on its random numbers.
noisy_method <- function() {
  fs_method("noisy", "Two largest noisy correlations",
    run = function(problem, tuning) {
      r <- abs(stats::cor(problem$x, problem$y))[, 1L]
      r <- r + stats::rnorm(length(r)) / 5
      list(selected = order(-r)[1:2], scores = r)
    })
}

seeded_study <- function() {
  fs_study("Seeds.", fs_grid(fs_design, n = 60L, p = 8L, n_true = 2L,
    r2 = c(0.2, 0.5)), noisy_method(), n_sim = 4L, seed = 11L)
}


# Generator kinds --------------------------------------------------------------

test_that("a study gives the same numbers under any generator of the caller", {
  study <- seeded_study()
  default <- with_kind(c("Mersenne-Twister", "Inversion", "Rejection"),
    fs_run(study))
  for (kind in list(c("L'Ecuyer-CMRG", "Inversion", "Rejection"),
    c("Mersenne-Twister", "Box-Muller", "Rounding"))) {
    other <- with_kind(kind, fs_run(study))
    expect_identical(no_runtime(other), no_runtime(default),
      label = kind[1L])
  }
})


test_that("a run resumed under another generator equals the whole run", {
  study <- seeded_study()
  whole <- fs_run(study)
  dir <- withr::local_tempdir()
  fs_run(study, dir = dir)
  unlink(file.path(dir, "mechanism_2.rds"))
  resumed <- with_kind(c("L'Ecuyer-CMRG", "Inversion", "Rejection"),
    suppressMessages(fs_run(study, dir = dir)))
  expect_identical(no_runtime(resumed), no_runtime(whole))
})


# Convergence ------------------------------------------------------------------

test_that("fits that did not converge are flagged, counted and printed", {
  # Reports no convergence, with a warning, when the first outcome is
  # positive, so the expected flags are known from the data.
  stuck <- fs_method("stuck", "Sometimes stuck",
    run = function(problem, tuning) {
      bad <- problem$y[1L] > 0
      if (bad) {
        warning("not converged")
      }
      list(selected = 1L, converged = !bad)
    })
  study <- fs_study("Convergence.", fs_grid(fs_design, n = 40L, p = 5L,
    n_true = 1L), stuck, n_sim = 12L, seed = 3L)
  run <- fs_run(study)
  m <- study$mechanisms[[1L]]
  bad <- vapply(.fs_study_seeds(study, 1L)$replicates, function(s) {
    do.call(fs_design, c(m$args, list(seed = s)))$problem$y[1L] > 0
  }, logical(1L))
  expect_true(any(bad) && !all(bad))
  expect_identical(run$status$converged, !bad)
  expect_identical(run$status$n_warnings, as.integer(bad))
  expect_identical(run$cells$not_converged, sum(bad))
  expect_identical(run$cells$selected, 12L)
  expect_output(print(run), paste("not in", sum(bad), "cells"))
})


# Method names -----------------------------------------------------------------

test_that("an effect study refuses a method named as a reference", {
  skip_if_not_installed("dagitty")
  grid <- fs_grid("near_instrument", n = 60L)
  for (id in c("none", "valid", "all", "optimal")) {
    mine <- fs_method(id, "Mine", protects = TRUE,
      run = function(problem, tuning) list(selected = 1L))
    expect_error(fs_study("Names.", grid, mine, target = "effect",
      n_sim = 3L, seed = 1L), paste0("name of a reference; rename: ", id))
  }
})


# The plan hash ----------------------------------------------------------------

test_that("a whole number typed with or without L gives one plan hash", {
  plan <- function(n, p, n_sim, seed) {
    fs_study("Typing.", fs_grid(fs_design, n = n, p = p, n_true = 2L),
      "marginal_bh", n_sim = n_sim, seed = seed)
  }
  whole <- plan(c(60L, 100000L), 8L, 5L, 11L)
  typed <- plan(c(60, 100000), 8, 5, 11)
  expect_identical(typed$hash, whole$hash)
  expect_identical(vapply(typed$mechanisms, `[[`, "", "label"),
    vapply(whole$mechanisms, `[[`, "", "label"))
  # Values that differ still give other hashes.
  expect_false(identical(plan(c(60, 100001), 8, 5, 11)$hash, whole$hash))
})


# Draws that fail --------------------------------------------------------------

test_that("a mechanism whose data cannot be drawn leaves the others to run", {
  # Nine true predictors out of eight cannot be drawn.
  grid <- fs_grid(fs_design, n = 60L, p = 8L, n_true = c(2L, 9L, 3L))
  study <- fs_study("Impossible.", grid, c("marginal_bh",
    "forward_stepwise"), n_sim = 3L, seed = 11L)
  dir <- withr::local_tempdir()
  run <- fs_run(study, dir = dir)
  expect_length(list.files(dir, pattern = "^mechanism_"), 3L)
  expect_identical(run$cells$failed, c(0L, 0L, 3L, 3L, 0L, 0L))
  expect_identical(run$cells$selected, c(3L, 3L, 0L, 0L, 3L, 3L))
  why <- tryCatch(fs_design(n = 60L, p = 8L, n_true = 9L, seed = 1L),
    error = conditionMessage)
  bad <- run$status$status == "failed"
  expect_true(all(endsWith(run$status$message[bad], why)))
  expect_false(study$mechanisms[[2L]]$label %in% run$performance$mechanism)
})


test_that("one draw that fails is a failed row and the rest keep their place", {
  skip_if_not_installed("dagitty")
  study <- fs_study("One draw.", fs_grid("near_instrument", n = 60L),
    target = "effect", references = c("none", "all"), n_sim = 4L, seed = 2L)
  whole <- fs_run(study)
  real <- .fs_run_draw
  lost <- .fs_study_seeds(study, 1L)$replicates[2L]
  local_mocked_bindings(.fs_run_draw = function(m, seed) {
    if (seed == lost) {
      stop("planted failure")
    }
    real(m, seed)
  })
  run <- fs_run(study)
  expect_identical(run$status$replicate, rep(1:4, 2L))
  expect_identical(which(run$status$status == "failed"), c(2L, 6L))
  kept <- whole$estimates[whole$estimates$replicate != 2L, ]
  expect_equal(run$estimates, kept, ignore_attr = TRUE)
  expect_identical(run$performance$n_sim, c(3L, 3L))
})


# Checkpoint directories -------------------------------------------------------

test_that("a hidden file in the directory does not stop a resume", {
  study <- seeded_study()
  dir <- withr::local_tempdir()
  whole <- fs_run(study, dir = dir)
  file.create(file.path(dir, ".DS_Store"))
  again <- suppressMessages(fs_run(study, dir = dir))
  expect_identical(no_runtime(again), no_runtime(whole))
  # Nor does one in a directory that holds nothing else.
  empty <- withr::local_tempdir()
  file.create(file.path(empty, ".DS_Store"))
  expect_identical(no_runtime(fs_run(study, dir = empty)),
    no_runtime(whole))
})


test_that("checkpoints of another version are read with a warning", {
  study <- seeded_study()
  dir <- withr::local_tempdir()
  whole <- fs_run(study, dir = dir)
  for (f in list.files(dir, full.names = TRUE)) {
    rec <- readRDS(f)
    rec$version <- "0.0.1"
    saveRDS(rec, f)
  }
  expect_warning(again <- suppressMessages(fs_run(study, dir = dir)),
    "run by flexySelect 0.0.1")
  expect_identical(no_runtime(again), no_runtime(whole))
})


test_that("checkpoints without the convergence columns are refused", {
  study <- seeded_study()
  dir <- withr::local_tempdir()
  fs_run(study, dir = dir)
  f <- file.path(dir, "mechanism_1.rds")
  rec <- readRDS(f)
  rec$part$status$converged <- NULL
  saveRDS(rec, f)
  expect_error(suppressMessages(fs_run(study, dir = dir)),
    "does not say which fits converged")
})


# Printing ---------------------------------------------------------------------

test_that("the print of a run uses the singular for counts of one", {
  one <- fs_method("one", "First column",
    run = function(problem, tuning) list(selected = 1L))
  study <- fs_study("Counts.", fs_grid(fs_design, n = 40L, p = 4L,
    n_true = 1L), one, n_sim = 2L, seed = 1L)
  run <- fs_run(study)
  expect_output(print(run), "1 mechanism, 1 arm, 2 cells")
})
