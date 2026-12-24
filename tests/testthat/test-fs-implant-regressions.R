# fs_implant(): columns of unequal scale, constant and group-level columns,
# the prevalence of a binary outcome, shapes on columns with few values,
# column names, decoys, and inputs that have no valid draw.

imp_x <- function(n = 120L, p = 4L, seed = 41L) {
  withr::with_seed(seed, matrix(stats::rnorm(n * p), ncol = p,
    dimnames = list(NULL, letters[seq_len(p)])))
}

test_that("true columns of very unequal scale are flagged at planting", {
  x <- imp_x()
  # Equal effects per unit: column b holds 1e-4 of the variance of column a.
  x[, "b"] <- x[, "b"] / 100
  expect_warning(
    fs_implant(x, n_true = 4L, r2 = 0.3, seed = 1L),
    "standard deviations.*from .*`b`.* to ", class = "fs_unequal_scales")
  expect_no_warning(fs_implant(scale(x), n_true = 4L, r2 = 0.3, seed = 1L))
  # Stated coefficients are the user's own choice of size.
  expect_no_warning(fs_implant(x, beta = c(a = 1, b = 1), seed = 1L))
})

test_that("a constant column is never a true predictor", {
  x <- cbind(imp_x(p = 3L), flat = 7)
  for (s in 1:10) {
    sim <- fs_implant(x, n_true = 3L, r2 = 0.3, seed = s)
    expect_identical(sim$truth$terms, c("a", "b", "c"))
  }
  dense <- fs_implant(x, outcome = "dense", r2 = 0.3, seed = 1L)
  expect_identical(dense$truth$support, 1:3)
  expect_identical(dense$truth$beta[4L], 0)
  expect_error(fs_implant(x, n_true = 4L, r2 = 0.3, seed = 1L),
    "`n_true` \\(4\\) is more than the 3 columns that vary")
  expect_error(fs_implant(x, beta = c(flat = 2, a = 1), seed = 1L),
    "`flat` is constant over the rows")
})

test_that("a binary outcome passes its prevalence to the new outcome", {
  x <- imp_x(n = 400L)
  y <- as.numeric(seq_len(400L) <= 20L)
  g <- rep(1:20, 20L)
  draws <- list(
    fs_implant(x, y, family = "binomial", n_true = 2L, r2 = 0.5, seed = 1L),
    fs_implant(x, y, family = "binomial", beta = c(a = 1.5), seed = 2L),
    fs_implant(x, y, family = "binomial", n_true = 2L, r2 = 0.3,
      groups = g, r2_group = 0.2, seed = 3L)
  )
  for (sim in draws) {
    expect_equal(mean(stats::plogis(sim$truth$eta)), 0.05, tolerance = 1e-8)
  }
})

test_that("permuting within groups leaves group-level columns unlabelled", {
  g <- rep(1:20, each = 6L)
  level <- withr::with_seed(42L, stats::rnorm(20L))[g]
  x <- cbind(level = level, imp_x(p = 2L))
  y <- 2 * level + imp_x(p = 1L, seed = 43L)[, 1L]
  sim <- fs_implant(x, y, mode = "null", groups = g, seed = 1L)
  # The relation to the group-level column survives the permutation, so
  # selecting it is neither right nor wrong.
  expect_equal(stats::cor(sim$problem$y, level), stats::cor(y, level))
  tab <- fs_score(sim, "level", truth_def = "exact")$table
  expect_identical(c(tab$n_selected, tab$fp), c(0L, 0L))
  expect_identical(sim$truth$beta, c(NA, 0, 0))
  tab <- fs_score(sim, "a", truth_def = "exact")$table
  expect_identical(tab$fp, 1L)
  expect_output(print(sim), "1 column without a label, left out of scoring")
  expect_error(fs_implant(x[, "level", drop = FALSE], y, mode = "null",
    groups = g, seed = 1L), "constant within every group")
})

test_that("a shape is planted only where it bends the column's effect", {
  n <- 120L
  x <- cbind(imp_x(n, p = 2L), two = rep(0:1, n / 2L),
    three = rep(0:2, n / 3L))
  # A sine over 0, 1, 2 is zero at each value; a square and a threshold are
  # not linear in it. Any term in a two-valued column is linear in it.
  can <- list(sine = 1:2, quadratic = c(1L, 2L, 4L),
    threshold = c(1L, 2L, 4L))
  for (shape in names(can)) {
    for (s in 1:12) {
      sim <- fs_implant(x, n_true = 4L, n_nonlinear = 2L, shape = shape,
        r2 = 0.3, seed = s)
      expect_true(all(sim$truth$shapes$j %in% can[[shape]]), label = shape)
    }
  }
  expect_error(fs_implant(x, n_true = 4L, n_nonlinear = 3L, shape = "sine",
    r2 = 0.3, seed = 1L), "`n_nonlinear` \\(3\\).*\"sine\" term")
})

test_that("expanded columns carry the table's own names", {
  d <- data.frame(imp_x(p = 2L), f = factor(rep(c("u", "v w", "z"), 40L)),
    g = factor(rep(c("p", "q"), 60L)))
  names(d) <- c("my col", "2nd", "f", "site id")
  sim <- fs_implant(d, beta = c("my col" = 1), seed = 1L)
  expect_identical(colnames(sim$problem$x),
    c("my col", "2nd", "fv w", "fz", "site idq"))
  expect_identical(sim$truth$terms, "my col")
  tab <- fs_score(sim, "my col", truth_def = "exact")$table
  expect_identical(tab$tp, 1L)
  expect_identical(names(sim$truth$sources), colnames(sim$problem$x))
})

test_that("two columns of one name are refused", {
  x <- imp_x(p = 2L)
  colnames(x) <- c("a", "a")
  expect_error(fs_implant(x, n_true = 1L, seed = 1L),
    "`x` has more than one column named `a`")
  d <- data.frame(f = factor(rep(c("0", "1"), 60L)), f1 = imp_x()[, 1L])
  expect_error(fs_implant(d, n_true = 1L, seed = 1L),
    "`x` has more than one column named `f1`")
})

test_that("decoys are distinct columns under names of their own", {
  x <- imp_x(p = 3L)
  colnames(x)[1L] <- "decoy1"
  sim <- fs_implant(x, x[, 2L], mode = "decoys", n_decoys = 8L, seed = 1L)
  out <- sim$problem$x
  expect_identical(colnames(out)[1:3], colnames(x))
  expect_identical(anyDuplicated(colnames(out)), 0L)
  expect_identical(anyDuplicated(t(unname(out))), 0L)
  # Every decoy is a reordered column of x.
  sorted <- apply(x, 2L, sort)
  for (j in 4:11) {
    expect_true(any(colSums(abs(sorted - sort(out[, j]))) == 0))
  }
})

test_that("the record of y is of the y given, before resampling", {
  x <- imp_x()
  y <- x[, 1L] + 10
  sim <- fs_implant(x, y, n_true = 1L, resample = TRUE, seed = 1L)
  expect_identical(summary(sim)$real_y[["mean"]], mean(y))
})

test_that("inputs with no valid draw are refused by name", {
  x <- imp_x()
  y <- x[, 1L]
  x_inf <- x
  x_inf[3L, 2L] <- Inf
  y_inf <- y
  y_inf[3L] <- Inf
  one <- function(...) fs_implant(..., n_true = 1L, seed = 1L)
  expect_error(one(x_inf), "`x` must hold finite numbers")
  expect_error(one(x, y_inf), "`y` must hold finite numbers")
  expect_error(one(x, y, groups = seq_len(120L)),
    "`groups` has one row in every group")
  expect_error(one(x, rep(0, 120L), family = "binomial"),
    "`y` must hold both 0 and 1")
  expect_error(one(x, y, family = "binomial"), "`y` must be coded 0 and 1")
  expect_error(one(x, rep(0, 120L), family = "poisson"),
    "`y` holds no count above 0")
  expect_error(one(x, y, family = "negbin"), "non-negative whole numbers")
})

test_that("noise that repeats a predictor is refused", {
  # The first draws under a seed are the same numbers wherever they are made.
  x <- withr::with_seed(7L, matrix(stats::rnorm(400L), ncol = 2L,
    dimnames = list(NULL, c("a", "b"))))
  expect_error(fs_implant(x, beta = c(b = 0.5), seed = 7L),
    "`seed`.*copy of column `a`")
  sim <- fs_implant(x, beta = c(b = 0.5), seed = 8L)
  expect_lt(max(abs(stats::cor(sim$problem$y - sim$truth$eta, x))), 0.3)
})

test_that("a dense outcome does not record a number of true predictors", {
  sim <- fs_implant(imp_x(), outcome = "dense", r2 = 0.3, seed = 1L)
  expect_false("n_true" %in% names(sim$truth$spec))
})

test_that("a bad choice, flag or whole number is refused under its own name", {
  x <- imp_x()
  expect_error(fs_implant(x, mode = "spkie", seed = 1L),
    "`mode` must be one of \"simulate\"")
  expect_error(fs_implant(x, heredity = 1, seed = 1L), "`heredity` must be")
  expect_error(fs_implant(x, resample = "a", seed = 1L),
    "`resample` must be TRUE or FALSE")
  expect_error(fs_implant(x, seed = 3e9), "`seed` must be")
})

test_that("a constant column is never a member of a planted pair", {
  set.seed(77L)
  x <- matrix(stats::rnorm(1200L), 200L, dimnames = list(NULL, letters[1:6]))
  x[, 5L] <- 1
  x[, 6L] <- 2
  for (heredity in c("none", "weak")) {
    for (form in c("xor", "product")) {
      members <- lapply(1:15, function(s) {
        pairs <- fs_implant(x, n_true = 2L, r2 = 0.3, n_pairs = 1L,
          r2_pair = 0.2, heredity = heredity, pair_form = form,
          seed = s)$truth$pairs
        c(pairs$j, pairs$k)
      })
      expect_true(all(unlist(members) <= 4L))
    }
  }
})
