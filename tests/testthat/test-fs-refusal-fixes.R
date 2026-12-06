# Modes check only the arguments they use, and a refusal of two arguments
# that must agree says how to fix the call.

refusal_table <- function(p = 8L, n = 40L) {
  x <- matrix(sin(seq_len(n * p) * 1.7), ncol = p,
    dimnames = list(NULL, paste0("c", seq_len(p))))
  list(x = x, y = cos(seq_len(n) * 0.9),
    groups = factor(rep(seq_len(4L), length.out = n)))
}

# The message of the error a call raises, or "no error".
refusal_message <- function(call, env = parent.frame()) {
  tryCatch({
    eval(call, env)
    "no error"
  }, error = conditionMessage)
}

test_that("null and decoys run on a table narrower than the default n_true", {
  tab <- refusal_table(p = 3L)
  for (m in c("null", "decoys")) {
    sim <- fs_implant(tab$x, tab$y, mode = m, seed = 1L)
    expect_s3_class(sim, "fs_sim")
    expect_false(any(c("r2", "n_true") %in% names(sim$truth$spec)))
  }
  sim <- fs_implant(tab$x, n_true = 1L, seed = 1L)
  expect_identical(sim$truth$spec$r2, 0.3)
  expect_identical(sim$truth$spec$n_true, 1L)
})

test_that("each fs_design() refusal of coupled arguments names the fix", {
  des <- function(...) fs_design(n = 50L, p = 10L, seed = 1L, ...)
  fixes <- list(
    list(quote(des(n_true = 3L, r2 = 0)), "Set `r2` above 0, for example 0.3"),
    list(quote(des(n_true = 0L)), "Set `r2 = 0`, or `n_true` to 1 or more"),
    list(quote(des(n_true = 2L, n_pairs = 1L)),
      "Set `r2_pair` above 0, for example 0.05"),
    list(quote(des(r2_pair = 0.1)), "Set `r2_pair = 0`, or set `n_pairs`"),
    list(quote(des(r2_group = 0.2)), "Set `n_groups`, for example 10"),
    list(quote(des(n_groups = 5L, slope = 1L)),
      "Set `r2_slope` above 0, for example 0.05"),
    list(quote(des(r2_slope = 0.1)), "Set `r2_slope = 0`, or name a column"),
    list(quote(des(relmat = "linear")),
      "Set `r2_relmat` above 0, for example 0.1"),
    list(quote(des(r2_relmat = 0.1)), "Set `r2_relmat = 0`, or give `relmat`"),
    list(quote(des(tail = 0.2)), "Set `support = \"first\"`, or `tail = 0`"),
    list(quote(des(slope = 1L, r2_slope = 0.1)),
      "Set `n_groups`, for example 10, or drop `slope`")
  )
  for (f in fixes) {
    expect_match(refusal_message(f[[1L]]), f[[2L]], fixed = TRUE)
  }
})

test_that("each fs_implant() refusal of coupled arguments names the fix", {
  tab <- refusal_table()
  imp <- function(...) {
    fs_implant(tab$x, tab$y, groups = tab$groups, seed = 1L, ...)
  }
  fixes <- list(
    list(quote(fs_implant(tab$x, mode = "null", seed = 1L)),
      "Give `y`, or use `mode = \"simulate\"`"),
    list(quote(imp(mode = "spike", family = "binomial")),
      "Use `family = \"gaussian\"`"),
    list(quote(imp(n_true = 9L)), "Set `n_true` to 8 or fewer"),
    list(quote(fs_implant(tab$x, tab$y, r2_group = 0.2, seed = 1L)),
      "Give `groups`, one value per row of `x`, or set `r2_group = 0`"),
    list(quote(imp(n_pairs = 1L)), "Set `r2_pair` above 0, for example 0.05"),
    list(quote(imp(r2_pair = 0.1)), "Set `r2_pair = 0`, or set `n_pairs`"),
    list(quote(imp(outcome = "dense", n_nonlinear = 1L)),
      "Set `outcome = \"sparse\"`, or `n_nonlinear = 0`"),
    list(quote(imp(n_true = 2L, n_nonlinear = 3L)),
      "Set `n_true` to 3 or more, or lower `n_nonlinear`"),
    list(quote(imp(outcome = "dense", r2_confounder = 0.1)),
      "Set `outcome = \"sparse\"`, or `r2_confounder = 0`"),
    list(quote(imp(n_true = 2L, r2_confounder = 0.1, confound = 3L)),
      "Lower `confound`, or raise `n_true`"),
    list(quote(imp(slope = 2L)), "Set `r2_slope` above 0, for example 0.05"),
    list(quote(imp(r2_slope = 0.1)), "Set `r2_slope = 0`, or name a column"),
    list(quote(imp(mode = "spike", slope = 2L, r2_slope = 0.1)),
      "Use `mode = \"simulate\"`, or drop `slope`"),
    list(quote(fs_implant(tab$x, tab$y, slope = 2L, r2_slope = 0.1,
      seed = 1L)), "or drop `slope`"),
    list(quote(imp(mode = "null", n_pairs = 1L, r2_pair = 0.1)),
      "Use `mode = \"simulate\"` or `\"spike\"`"),
    list(quote(imp(r2 = 0.5, n_pairs = 1L, r2_pair = 0.3,
      r2_confounder = 0.3)), "Lower one or more of them")
  )
  for (f in fixes) {
    expect_match(refusal_message(f[[1L]]), f[[2L]], fixed = TRUE)
  }
})
