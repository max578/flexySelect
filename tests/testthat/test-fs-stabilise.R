# fs_stabilise(): complementary-pairs stability selection round any method
# (Shah and Samworth 2013, Definition 1), checked through what the base
# method is shown and through selection probabilities known exactly.

# A Gaussian problem whose response is the row number, so a base method can
# record which rows each half holds.
rows_problem <- function(n, p = 4L, groups = NULL, relmat = NULL) {
  x <- matrix(stats::rnorm(n * p), nrow = n)
  fs_problem(as.numeric(seq_len(n)), x, groups = groups, relmat = relmat)
}

recorder <- function(route = "whitened", carries = character(0L)) {
  seen <- list()
  method <- fs_method("recorder", "Records the rows it is shown",
    route = route, carries = carries,
    run = function(problem, tuning) {
      seen[[length(seen) + 1L]] <<- list(rows = problem$y,
        groups = problem$groups, relmat = problem$relmat)
      list(selected = 1L)
    })
  list(method = method, seen = function() seen)
}

test_that("each pair is two disjoint halves of floor(n / 2) rows", {
  for (n in c(40L, 41L)) {
    rec <- recorder()
    res <- fs_select(rows_problem(n), fs_stabilise(rec$method, B = 7L),
      seed = 1L)
    seen <- rec$seen()
    expect_length(seen, 14L)
    for (b in seq_len(7L)) {
      a1 <- seen[[2L * b - 1L]]$rows
      a2 <- seen[[2L * b]]$rows
      expect_length(a1, n %/% 2L)
      expect_length(a2, n %/% 2L)
      expect_length(intersect(a1, a2), 0L)
      expect_false(anyDuplicated(a1) > 0L)
    }
    expect_false(identical(seen[[1L]]$rows, seen[[3L]]$rows))
  }
})

test_that("selection probabilities are shares of the 2B half selections", {
  # Column 1 is selected exactly when the half holds row 1. With n even, one
  # half of every pair holds it, so its probability is 1/2 for any draw.
  # Column 2 is always selected and column 3 never.
  half_holds_row_one <- fs_method("row_one", "Selects 1 when row 1 is in",
    run = function(problem, tuning) {
      list(selected = c(if (1 %in% problem$y) 1L, 2L))
    })
  for (s in 1:3) {
    res <- fs_select(rows_problem(30L),
      fs_stabilise(half_holds_row_one, B = 11L, cutoff = 0.5), seed = s)
    expect_identical(res$scores, c(0.5, 1, 0, 0))
    expect_identical(res$score_type, "probability")
    expect_identical(res$selected, 1:2)
  }
  above <- fs_select(rows_problem(30L),
    fs_stabilise(half_holds_row_one, B = 11L, cutoff = 0.51), seed = 1L)
  expect_identical(above$selected, 2L)
})

test_that("probabilities lie on the grid of 1 / (2B)", {
  sim <- fs_design(n = 120L, p = 15L, n_true = 3L, r2 = 0.4, seed = 2L)
  res <- fs_select(sim$problem, fs_stabilise("marginal_bh", B = 9L),
    seed = 3L)
  expect_true(all(abs(res$scores * 18 - round(res$scores * 18)) < 1e-12))
  expect_identical(res$selected, which(res$scores >= 0.75))
})

test_that("halves are drawn by whole groups when the problem has groups", {
  groups <- rep(seq_len(9L), each = 4L)
  rec <- recorder(route = "native", carries = "groups")
  fs_select(rows_problem(36L, groups = groups),
    fs_stabilise(rec$method, B = 5L), seed = 2L)
  for (half in rec$seen()) {
    held <- unique(groups[half$rows])
    expect_length(held, 4L)
    expect_setequal(half$rows, which(groups %in% held))
    expect_identical(nlevels(half$groups), 4L)
  }
})

test_that("a relationship matrix is cut to the half's rows", {
  n <- 20L
  rec <- recorder(route = "native", carries = "relmat")
  prob <- rows_problem(n, relmat = "linear")
  full <- .fs_relmat(prob)
  fs_select(prob, fs_stabilise(rec$method, B = 2L), seed = 1L)
  for (half in rec$seen()) {
    expect_identical(half$relmat, full[half$rows, half$rows])
  }
})

test_that("the wrapper keeps the base method's declarations and tuning", {
  wrapped <- fs_stabilise("marginal_bh")
  base <- .fs_resolve_method("marginal_bh")
  expect_s3_class(wrapped, "fs_method")
  expect_identical(wrapped$id, "marginal_bh_cpss")
  expect_identical(wrapped$families, base$families)
  expect_identical(wrapped$route, base$route)
  expect_identical(wrapped$backend, base$backend)
  expect_identical(wrapped$carries, base$carries)
  expect_identical(fs_stabilise("lasso")$carries,
    .fs_resolve_method("lasso")$carries)
  expect_identical(wrapped$output, "probability")
  expect_named(wrapped$tuning, c("q", "adjust", "B", "cutoff"))
  negbin <- fs_design(n = 80L, p = 5L, n_true = 2L, family = "negbin",
    seed = 1L)
  expect_identical(fs_select(negbin$problem, wrapped)$reason_code,
    "selection_method_family_unsupported")
  sim <- fs_design(n = 120L, p = 15L, n_true = 3L, r2 = 0.4, seed = 2L)
  strict <- fs_select(sim$problem, wrapped, q = 1e-8, seed = 1L)
  loose <- fs_select(sim$problem, wrapped, q = 0.5, seed = 1L)
  expect_true(all(strict$scores <= loose$scores))
  expect_lt(sum(strict$scores), sum(loose$scores))
})

test_that("fs_stabilise() checks its arguments", {
  expect_error(fs_stabilise("marginal_bh", B = 0L), "B")
  expect_error(fs_stabilise("marginal_bh", cutoff = 1.5), "cutoff")
  clash <- fs_method("clash", "Has a tuning parameter named B",
    tuning = list(B = 1), run = function(problem, tuning) list(selected = 1L))
  expect_error(fs_stabilise(clash), "B")
  rec <- recorder()
  expect_error(fs_select(rows_problem(3L), fs_stabilise(rec$method)),
    "two")
})

test_that("stability keeps strong signal and sheds noise the base keeps", {
  sim <- fs_design(n = 300L, p = 40L, n_true = 4L, r2 = 0.7, seed = 6L)
  res <- fs_select(sim$problem, fs_stabilise("forward_stepwise", B = 25L),
    seed = 1L)
  expect_true(all(sim$truth$support %in% res$selected))
  base <- fs_select(sim$problem, "forward_stepwise")
  expect_lte(length(setdiff(res$selected, sim$truth$support)),
    length(setdiff(base$selected, sim$truth$support)))
})

test_that("a wrapped method runs in fs_benchmark() and repeats from its seed", {
  sims <- lapply(1:2, function(r) {
    fs_design(n = 100L, p = 10L, n_true = 2L, r2 = 0.5, seed = r)
  })
  a <- fs_benchmark(sims, list(fs_stabilise("marginal_bh", B = 5L)),
    seed = 4L)
  b <- fs_benchmark(sims, list(fs_stabilise("marginal_bh", B = 5L)),
    seed = 4L)
  expect_identical(a$status$status, c("selected", "selected"))
  expect_identical(lapply(a$results, `[[`, "scores"),
    lapply(b$results, `[[`, "scores"))
})
