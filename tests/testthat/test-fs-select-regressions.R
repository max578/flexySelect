# fs_select(), fs_benchmark() and fs_methods(): output that cannot be scored
# stays in its own cell, a problem with nothing to select from is declined,
# loading a backend leaves the random stream, and the registry shows its
# tuning.

three_sims <- function() {
  lapply(1:3, function(r) {
    fs_design(n = 60L, p = 5L, n_true = 2L, r2 = 0.5, seed = r)
  })
}

# Returns `out` as it is, except in the replicate whose data are `odd`.
planted <- function(id, odd, bad, good) {
  fs_method(id, "One bad cell", output = "ranking",
    run = function(problem, tuning) {
      if (identical(problem$y, odd$problem$y)) bad else good
    })
}

bad_outputs <- list(
  missing_score = list(selected = 1L, scores = c(NA, 1, 1, 1, 1)),
  missing_estimate = list(selected = 1L, estimates = c(1, NaN, 0, 0, 0)),
  above_one = list(selected = 1L, scores = c(1 + 1e-9, 0, 0, 0, 0),
    score_type = "probability")
)

test_that("output that cannot be scored is an error row of its own cell", {
  sims <- three_sims()
  good <- list(selected = 1:2, scores = c(1, 1, 0, 0, 0),
    estimates = c(1, 1, 0, 0, 0), score_type = "probability")
  steady <- fs_method("steady", "Always the same",
    run = function(problem, tuning) good)
  for (what in names(bad_outputs)) {
    m <- planted(what, sims[[2L]], bad_outputs[[what]], good)
    expect_error(fs_select(sims[[2L]], m), what)
    bm <- fs_benchmark(sims, list(m, steady), seed = 1L)
    st <- bm$status
    expect_identical(st$status[st$method == what],
      c("selected", "error", "selected"))
    expect_match(st$message[st$method == what][[2L]], what)
    expect_identical(st$status[st$method == "steady"], rep("selected", 3L))
    expect_setequal(bm$score$method, c(what, "steady"))
  }
})

test_that("fs_run() keeps the other replicates of a method with a bad cell", {
  study <- fs_study(aims = "One bad replicate.",
    data = fs_grid(fs_design, n = 60L, p = 5L, n_true = 2L, r2 = 0.5),
    methods = list(fs_method("odd_cell", "Misses a score in some draws",
      run = function(problem, tuning) {
        # The first response is negative in some of the draws only.
        s <- c(if (problem$y[[1L]] < 0) NA else 1, 1, 0, 0, 0)
        list(selected = 1L, scores = s)
      })), n_sim = 8L, seed = 3L)
  st <- fs_run(study)$status
  expect_identical(nrow(st), 8L)
  expect_setequal(st$status, c("selected", "failed"))
  expect_match(st$message[st$status == "failed"], "odd_cell")
})

test_that("a method may score one cell by probability and another by rank", {
  sims <- three_sims()
  m <- planted("mixed", sims[[3L]],
    list(selected = 1L, scores = 5:1, score_type = "ranking"),
    list(selected = 1L, scores = c(1, 0, 0, 0, 0),
      score_type = "probability"))
  bm <- fs_benchmark(sims, list(m), seed = 1L)
  expect_identical(bm$status$status, rep("selected", 3L))
  brier <- bm$score$mean[bm$score$metric == "brier"]
  expect_true(all(is.na(brier)))
})

test_that("a problem whose candidate columns are all constant is declined", {
  ran <- FALSE
  own <- fs_method("own", "Records that it ran",
    run = function(problem, tuning) {
      ran <<- TRUE
      list(selected = 1L)
    })
  set.seed(1L)
  y <- stats::rnorm(40L)
  flat <- fs_problem(y, matrix(rep(c(0, 1, 3), each = 40L), 40L))
  for (m in list(own, "marginal_bh", "forward_stepwise",
    fs_nested("marginal_bh"))) {
    res <- fs_select(flat, m, seed = 1L)
    expect_identical(res$status, "declined")
    expect_identical(res$reason_code, "selection_method_columns_constant")
  }
  expect_false(ran)
  # One column that varies is enough to run.
  one <- fs_problem(y, cbind(0, stats::rnorm(40L), 3))
  expect_identical(fs_select(one, own)$status, "selected")
})

test_that("a malformed selection is described by what was returned", {
  sim <- three_sims()[[1L]]
  gives <- function(out) {
    fs_method("odd", "Returns something else",
      run = function(problem, tuning) out)
  }
  expect_error(fs_select(sim, gives(list(selected = c("x1", "x2")))),
    "`selected` as character")
  expect_error(fs_select(sim, gives(list(selected = c(TRUE, FALSE, TRUE)))),
    "`selected` as logical")
  expect_error(fs_select(sim, gives(list(selected = c(1, NA)))),
    "missing value in `selected`")
  expect_error(fs_select(sim, gives(1:2)), "class \"integer\"")
  # An element whose name only starts like `selected` is not it.
  expect_error(fs_select(sim, gives(list(selected_idx = 1:2))),
    "no `selected` element")
})

test_that("counts of one print in the singular", {
  sim <- three_sims()[[1L]]
  one <- fs_method("one", "One column",
    run = function(problem, tuning) list(selected = 1L))
  expect_output(print(fs_select(sim, one)), "one: 1 column selected (1)",
    fixed = TRUE)
  expect_output(print(fs_benchmark(sim, list(one), seed = 1L)),
    "1 method by 1 simulation\n", fixed = TRUE)
})

test_that("loading a backend for the first time leaves the random stream", {
  # A load hook that draws a number stands in for a backend that does so.
  spare <- setdiff(c("stats4", "splines", "tcltk", "hierNet", "glinternet",
    "varbvs", "knockoff", "SIS", "Boruta", "spikeslab", "grpreg", "ncvreg"),
    loadedNamespaces())
  spare <- Filter(function(pkg) nzchar(system.file(package = pkg)), spare)
  skip_if(length(spare) < 2L, "every candidate package is already loaded")
  withr::local_preserve_seed()
  drew <- 0L
  for (pkg in spare[1:2]) {
    event <- packageEvent(pkg, "onLoad")
    setHook(event, function(...) {
      drew <<- drew + 1L
      stats::runif(1L)
    })
    withr::defer(setHook(event, NULL, "replace"))
  }
  m <- function(pkg) {
    fs_method("loads", "Needs a package", backend = pkg,
      run = function(problem, tuning) list(selected = 1L))
  }
  sim <- three_sims()[[1L]]
  set.seed(42L)
  before <- .Random.seed
  fs_select(sim, m(spare[[1L]]), seed = 1L)
  expect_identical(drew, 1L)
  expect_identical(.Random.seed, before)
  # The listing loads backends as well.
  local_mocked_bindings(.fs_registry = function() {
    list(loads = m(spare[[2L]]))
  })
  fs_methods()
  expect_identical(drew, 2L)
  expect_identical(.Random.seed, before)
})

test_that("the listing shows every method's tuning defaults and error rate", {
  tab <- fs_methods("all")
  reg <- .fs_registry()
  expect_identical(tab$controls[tab$id == "marginal_bh"], "FDR")
  expect_identical(tab$controls[tab$id == "stability_stabs"], "PFER")
  expect_identical(tab$controls[tab$id == "lasso"], NA_character_)
  # The text is R code for the defaults.
  for (i in seq_len(nrow(tab))) {
    expect_equal(eval(parse(text = paste0("list(", tab$tuning[[i]], ")"))),
      reg[[tab$id[[i]]]]$tuning, info = tab$id[[i]])
  }
  expect_output(print(reg$marginal_bh),
    "tuning q = 0.1, adjust = \"BH\"\n  claims control of FDR", fixed = TRUE)
})
