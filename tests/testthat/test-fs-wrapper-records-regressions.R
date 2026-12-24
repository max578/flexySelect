# What a wrapped method keeps of the method it wraps: the declarations
# fs_select() reads, and a record that tells two base methods apart.

test_that("a stabilised method declines where its base would", {
  ran <- FALSE
  base <- fs_method("needs_groups", "Fits grouped intercepts only",
    route = "native", carries = "groups", requires = "groups",
    run = function(problem, tuning) {
      ran <<- TRUE
      list(selected = 1L)
    })
  sim <- fs_design(n = 60L, p = 5L, n_true = 2L, seed = 1L)
  res <- fs_select(sim, fs_stabilise(base, B = 2L), seed = 1L)
  expect_identical(res$status, "declined")
  expect_identical(res$reason_code, "selection_method_structure_absent")
  expect_false(ran)
  expect_identical(fs_stabilise("rpql")$requires, "groups")
})

test_that("a stabilised experimental method is experimental", {
  run <- function(problem, tuning) list(selected = 1L)
  base <- fs_method("trial", "Trial", run = run, maturity = "experimental")
  expect_identical(fs_stabilise(base)$maturity, "experimental")
})

test_that("the plan hash tells wrappers of different methods apart", {
  hash <- function(method) {
    fs_study(aims = "One plan.", data = fs_grid(fs_design, n = 60L, p = 6L,
      n_true = 2L, r2 = 0.5), methods = list(method), n_sim = 2L,
      seed = 1L)$hash
  }
  first <- fs_method("picks", "Picks", output = "ranking",
    tuning = list(alpha = 0.5), run = function(problem, tuning) {
      list(selected = 1L, scores = seq_len(ncol(problem$x)))
    })
  second <- fs_method("picks", "Picks", output = "ranking",
    tuning = list(alpha = 0.5), run = function(problem, tuning) {
      list(selected = 2L, scores = seq_len(ncol(problem$x)))
    })
  for (wrap in list(fs_stabilise, fs_nested)) {
    expect_identical(hash(wrap(first)), hash(wrap(first)))
    expect_false(hash(wrap(first)) == hash(wrap(second)))
  }
  expect_false(hash(fs_nested(first, alpha = c(0.1, 0.2))) ==
    hash(fs_nested(first, alpha = c(0.9, 1))))
  expect_false(identical(fs_lift(first)$base, fs_lift(second)$base))
})
