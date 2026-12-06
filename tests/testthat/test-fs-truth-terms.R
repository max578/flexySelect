# The truth names its planted terms, and printing shows them.

terms_table <- function(n = 80L) {
  nm <- c("nitro", "nitro_sq", "bv", "topo_HT", "topo_LO", "topo_W",
    "year_2001", "nitro_x_LO", "nitro_x_HT", "nitro_x_bv", "c11", "c12")
  x <- matrix(sin(seq_len(n * length(nm)) * 0.37), nrow = n,
    dimnames = list(NULL, nm))
  x
}

test_that("terms names the support columns in every generator", {
  x <- terms_table()
  imp <- fs_implant(x, n_true = 3L, seed = 1L)
  expect_identical(imp$truth$terms, colnames(x)[imp$truth$support])
  des <- fs_design(n = 50L, p = 10L, n_true = 2L, seed = 1L)
  expect_identical(des$truth$terms, paste0("x", des$truth$support))
  pl <- fs_plant(x[, 1:2], rep(c(0, 1), 40L), effect = 0.3, seed = 1L)
  expect_identical(pl$truth$terms, character(0L))
})

test_that("printing names the planted terms, with their sizes", {
  x <- terms_table()
  imp <- fs_implant(x[, 1:10], n_true = 10L, seed = 2L)
  out <- utils::capture.output(print(imp))
  expect_true(any(grepl("nitro_x_LO", out, fixed = TRUE)))
  expect_true(any(grepl("share: variance of the term alone", out,
    fixed = TRUE)))

  one <- fs_implant(x, n_true = 1L, r2 = 0.3, seed = 3L)
  out <- utils::capture.output(print(one))
  term_line <- grep(paste0("^ +", one$truth$terms, " "), out, value = TRUE)
  expect_length(term_line, 1L)
  expect_match(term_line, " 0\\.3$")

  alone <- utils::capture.output(print(one$truth))
  expect_false(any(grepl("share", alone)))
  expect_true(any(grepl(one$truth$terms, alone, fixed = TRUE)))
})

test_that("more than ten terms print the ten largest and a count", {
  x <- terms_table()
  imp <- fs_implant(x, n_true = 12L, effects = "decreasing", seed = 4L)
  out <- utils::capture.output(print(imp))
  expect_true(any(grepl("^  and 2 more$", out)))
})

test_that("a shaped term prints its shape and its coefficient", {
  x <- terms_table()
  imp <- fs_implant(x, n_true = 2L, n_nonlinear = 1L, shape = "sine",
    seed = 5L)
  out <- utils::capture.output(print(imp))
  shaped <- imp$truth$terms[match(imp$truth$shapes$j, imp$truth$support)]
  line <- grep(paste0("^ +", shaped, " +sine "), out, value = TRUE)
  expect_length(line, 1L)
  expect_match(line, format(signif(imp$truth$shapes$coef, 3L)), fixed = TRUE)
})
