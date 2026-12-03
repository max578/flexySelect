# fs_run(dir =): checkpoints and resume. The oracle is the run without a
# directory: an interrupted run, resumed, must give the same object except
# for `runtime`. The interruption is a mocked .fs_run_mechanism() that stops
# at a chosen mechanism, as a killed session would.

support_study <- function(seed = 21L, r2 = c(0.2, 0.4, 0.6)) {
  fs_study(aims = "Checkpoints.",
    data = fs_grid(fs_design, n = 80L, p = 8L, n_true = 2L, r2 = r2),
    methods = c("marginal_bh", "forward_stepwise"), n_sim = 4L, seed = seed)
}

no_runtime <- function(run) {
  run$runtime <- 0
  run
}

# Run with a mechanism that stops at `stop_at`, counting the calls made.
interrupted <- function(study, dir, stop_at) {
  real <- .fs_run_mechanism
  local_mocked_bindings(.fs_run_mechanism = function(study, k) {
    if (k == stop_at) {
      stop("session killed")
    }
    real(study, k)
  })
  expect_error(fs_run(study, dir = dir), "session killed")
}

counting_run <- function(study, dir) {
  real <- .fs_run_mechanism
  calls <- integer(0L)
  local_mocked_bindings(.fs_run_mechanism = function(study, k) {
    calls <<- c(calls, k)
    real(study, k)
  })
  run <- suppressMessages(fs_run(study, dir = dir))
  list(run = run, calls = calls)
}


test_that("an interrupted run, resumed, equals the run without a directory", {
  study <- support_study()
  dir <- withr::local_tempdir()
  interrupted(study, dir, stop_at = 2L)
  expect_setequal(list.files(dir), c("plan.rds", "mechanism_1.rds"))

  expect_message(fs_run(study, dir = dir), "1 of 3 mechanisms read")
  resumed <- counting_run(study, dir)
  expect_identical(resumed$calls, integer(0L))
  expect_identical(no_runtime(resumed$run), no_runtime(fs_run(study)))
})


test_that("the resume runs only the mechanisms not yet written", {
  study <- support_study()
  dir <- withr::local_tempdir()
  interrupted(study, dir, stop_at = 3L)
  resumed <- counting_run(study, dir)
  expect_identical(resumed$calls, 3L)
  expect_identical(no_runtime(resumed$run), no_runtime(fs_run(study)))
})


test_that("an effect study over regimes resumes to the same result", {
  skip_if_not_installed("dagitty")
  study <- fs_study(aims = "Checkpoints, effect.",
    data = fs_grid("near_instrument", n = 80L, "Z->Y" = c(0, 0.2)),
    methods = "forward_stepwise", target = "effect", n_sim = 4L,
    seed = 22L)
  dir <- withr::local_tempdir()
  interrupted(study, dir, stop_at = 2L)
  resumed <- counting_run(study, dir)
  expect_identical(resumed$calls, 2L)
  expect_identical(no_runtime(resumed$run), no_runtime(fs_run(study)))
})


test_that("the plan is written whole and the directory is created", {
  study <- support_study()
  dir <- file.path(withr::local_tempdir(), "a", "b")
  run <- fs_run(study, dir = dir)
  expect_true(dir.exists(dir))
  expect_identical(sort(list.files(dir, all.files = TRUE, no.. = TRUE)),
    c("mechanism_1.rds", "mechanism_2.rds", "mechanism_3.rds", "plan.rds"))
  expect_identical(readRDS(file.path(dir, "plan.rds"))$hash, study$hash)
  rec <- readRDS(file.path(dir, "mechanism_2.rds"))
  expect_identical(rec$k, 2L)
  expect_identical(rec$label, study$mechanisms[[2L]]$label)
})


test_that("file names sort in run order past nine mechanisms", {
  study <- support_study(r2 = seq(0.1, 0.55, by = 0.05))
  expect_length(study$mechanisms, 10L)
  expect_identical(basename(.fs_run_dir_file("d", 3L, 10L)),
    "mechanism_03.rds")
  expect_identical(basename(.fs_run_dir_file("d", 10L, 10L)),
    "mechanism_10.rds")
})


test_that("a temporary file left by an interrupted write is not a result", {
  study <- support_study()
  dir <- withr::local_tempdir()
  interrupted(study, dir, stop_at = 3L)
  writeLines("half a file", file.path(dir, "mechanism_3.rds.tmp"))
  resumed <- counting_run(study, dir)
  expect_identical(resumed$calls, 3L)
  expect_false(file.exists(file.path(dir, "mechanism_3.rds.tmp")))
  expect_identical(no_runtime(resumed$run), no_runtime(fs_run(study)))
})


test_that("a directory holding another plan's run is refused", {
  dir <- withr::local_tempdir()
  fs_run(support_study(seed = 21L), dir = dir)
  expect_error(fs_run(support_study(seed = 99L), dir = dir),
    "holds the run of another plan")
})


test_that("a directory with files but no plan is refused", {
  dir <- withr::local_tempdir()
  writeLines("x", file.path(dir, "notes.txt"))
  expect_error(fs_run(support_study(), dir = dir), "no plan.rds")
})


test_that("files that are not the run's are refused", {
  study <- support_study()
  dir <- withr::local_tempdir()
  interrupted(study, dir, stop_at = 2L)
  writeLines("x", file.path(dir, "mechanism_9.rds"))
  expect_error(fs_run(study, dir = dir), "not this run's: mechanism_9.rds")
})


test_that("a mechanism file holding another mechanism is refused", {
  study <- support_study()
  dir <- withr::local_tempdir()
  interrupted(study, dir, stop_at = 3L)
  file.copy(file.path(dir, "mechanism_1.rds"),
    file.path(dir, "mechanism_2.rds"), overwrite = TRUE)
  expect_error(fs_run(study, dir = dir), "is not mechanism 2 of this plan")
})


test_that("`dir` must be NULL or one path", {
  study <- support_study()
  expect_error(fs_run(study, dir = c("a", "b")), "NULL or one path")
  expect_error(fs_run(study, dir = NA_character_), "NULL or one path")
  expect_error(fs_run(study, dir = ""), "NULL or one path")
  expect_error(fs_run(study, dir = 1), "NULL or one path")
})


test_that("a checkpoint is written under a temporary name first", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "mechanism_1.rds")
  # A directory where the temporary file would go makes that write fail:
  # the final name must then not exist, as no half file may carry it.
  dir.create(paste0(path, ".tmp"))
  expect_error(suppressWarnings(.fs_run_dir_write(list(1), path)))
  expect_false(file.exists(path))
})
