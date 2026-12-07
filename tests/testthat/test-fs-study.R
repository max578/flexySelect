# fs_grid() and fs_study(): the plan of a simulation study. Expected values
# are built another way from the package's: the known-now costs and the
# replicate counts by hand algebra on the near-instrument regime, the
# optimal set by pcalg::optAdjSet() against an exhaustive search for the
# valid set of least variance, and the random-number streams by re-deriving
# the chain from the seed.

# The near-instrument regime with coefficients a = Z->X, g = Z->Y, b = X->Y
# and every node of unit variance: var(X | Z) = 1 - a^2 and
# var(Y | X, Z) = 1 - b^2 - g^2 - 2abg. Unadjusted, the slope is b + ag and
# var(Y | X) = 1 - (b + ag)^2.
near_instrument_hand <- function(n, a = 0.8, g = 0.1, b = 0.5) {
  slope_none <- b + a * g
  list(
    bias_none = slope_none - b,
    var_none = (1 - slope_none^2) / (n - 3),
    var_z = (1 - b^2 - g^2 - 2 * a * b * g) / ((n - 4) * (1 - a^2))
  )
}


# fs_grid() --------------------------------------------------------------------

test_that("fs_grid() crosses long arguments and keeps length-one ones fixed", {
  skip_if_not_installed("dagitty")
  g <- fs_grid("near_instrument", n = c(100L, 200L, 500L),
    "Z->Y" = c(0, 0.05, 0.1, 0.2))
  expect_s3_class(g, "fs_grid")
  expect_identical(nrow(g), 12L)
  expect_identical(length(attr(g, "mechanisms")), 12L)
  expect_identical(anyDuplicated(g$mechanism), 0L)
  expect_setequal(unique(g$n), c(100L, 200L, 500L))
  # Every pair of levels appears once.
  expect_identical(nrow(unique(g[, c("n", "Z->Y")])), 12L)
})


test_that("an edge argument sets that coefficient of the regime", {
  skip_if_not_installed("dagitty")
  g <- fs_grid("near_instrument", n = 100L, "Z->Y" = c(0.05, 0.2))
  mechs <- attr(g, "mechanisms")
  coefs <- vapply(mechs, function(m) m$regime$coef[["Z->Y"]], numeric(1L))
  expect_equal(coefs, c(0.05, 0.2))
  # The other edges keep the preset's values.
  expect_equal(mechs[[1L]]$regime$coef[["Z->X"]], 0.8)
  expect_equal(mechs[[1L]]$regime$coef[["X->Y"]], 0.5)
})


test_that("I() keeps a vector as one value and a list crosses its elements", {
  g1 <- fs_grid(fs_design, n = 100L, p = 10L, support = I(c(1L, 2L, 3L)))
  expect_identical(nrow(g1), 1L)
  expect_identical(attr(g1, "mechanisms")[[1L]]$args$support, 1:3)
  g2 <- fs_grid(fs_design, n = c(100L, 200L), p = 10L,
    support = list(1:3, 4:6))
  expect_identical(nrow(g2), 4L)
  supports <- lapply(attr(g2, "mechanisms"), function(m) m$args$support)
  expect_identical(supports, list(1:3, 4:6, 1:3, 4:6))
})


test_that("several preset names cross like a factor", {
  skip_if_not_installed("dagitty")
  g <- fs_grid(c("cinelli_1", "cinelli_9"), n = c(100L, 500L))
  expect_identical(nrow(g), 4L)
  expect_identical(g$source, rep(c("cinelli_1", "cinelli_9"), each = 2L))
})


test_that("fs_grid() refuses what it cannot build, by name", {
  skip_if_not_installed("dagitty")
  expect_error(fs_grid("no_such_preset", n = 100L), "not a preset")
  expect_error(fs_grid("near_instrument", "Z->Y" = 0.1), "needs the sample")
  expect_error(fs_grid("near_instrument", n = 100L, "Q->Y" = 0.1),
    "named by edges")
  expect_error(fs_grid(fs_design, n = 100L, seed = 1L), "belongs to the study")
  expect_error(fs_grid(fs_design, n = 100L, nope = 1L), "not arguments of")
  expect_error(fs_grid(fs_plant, regime = "cinelli_1", n = 100L),
    "take the regime as the source")
  expect_error(fs_grid(stats::rnorm, n = 100L), "must be a preset name")
  expect_error(fs_grid(fs_design, 100L), "must be named")
  expect_error(fs_grid(fs_design, n = integer(0L)), "no values")
})


# fs_study(): what is known now ------------------------------------------------

test_that("known-now costs match the near-instrument closed forms", {
  skip_if_not_installed("dagitty")
  s <- fs_study("near-instrument", fs_grid("near_instrument",
    n = c(100L, 500L)), methods = "marginal_bh", target = "effect",
    n_sim = 100L, seed = 1L)
  for (n in c(100L, 500L)) {
    h <- near_instrument_hand(n)
    k <- s$known[s$known$mechanism == paste0("near_instrument n=", n), ]
    none <- k[k$reference == "none", ]
    expect_equal(none$bias, h$bias_none, tolerance = 1e-12)
    expect_equal(none$se, sqrt(h$var_none), tolerance = 1e-12)
    for (ref in c("valid", "optimal", "all")) {
      row <- k[k$reference == ref, ]
      expect_identical(row$set, "{Z}")
      expect_equal(row$bias, 0, tolerance = 1e-12)
      expect_equal(row$se, sqrt(h$var_z), tolerance = 1e-12)
    }
  }
})


test_that("the valid and optimal references are unbiased where all is not", {
  skip_if_not_installed("dagitty")
  # cinelli_11: Z is a mediator, so adjusting for every control is biased
  # while the valid and optimal sets are not.
  s <- fs_study("mediator", fs_grid("cinelli_11", n = 200L),
    methods = "marginal_bh", target = "effect", n_sim = 10L, seed = 1L)
  k <- s$known
  expect_equal(k$bias[k$reference == "valid"], 0, tolerance = 1e-12)
  expect_equal(k$bias[k$reference == "optimal"], 0, tolerance = 1e-12)
  expect_gt(abs(k$bias[k$reference == "all"]), 0.01)
  expect_true(k$valid[k$reference == "valid"])
  expect_false(k$valid[k$reference == "all"])
})


test_that("pcalg's optimal set is the valid set of least variance (D7)", {
  skip_if_not_installed("dagitty")
  skip_if_not_installed("pcalg")
  checked <- 0L
  for (nm in fs_regimes()$name) {
    r <- fs_regime(nm)
    controls <- setdiff(r$roles$node, r$select$node)
    if (r$estimand != "total" || !r$identified || !is.null(r$select) ||
        length(r$latent) || length(controls) > 10L) {
      next
    }
    # pcalg reads an adjacency matrix with m[to, from] = 1 for from -> to.
    parts <- strsplit(names(r$coef), "->", fixed = TRUE)
    m <- matrix(0, length(r$nodes), length(r$nodes),
      dimnames = list(r$nodes, r$nodes))
    for (e in parts) {
      m[e[2L], e[1L]] <- 1
    }
    x <- match(r$treatment, r$nodes)
    y <- match(r$outcome, r$nodes)
    p <- pcalg::optAdjSet(m, x, y)
    # The exhaustive search: every subset, the valid one of least variance.
    cost <- fs_adjustment(r)
    valid <- cost[cost$valid, ]
    best <- valid$controls[[which.min(valid$avar)]]
    expect_setequal(r$nodes[p], best)
    expect_setequal(r$nodes[p], .fs_reference_sets(r, "optimal")$optimal)
    checked <- checked + 1L
  }
  expect_gte(checked, 5L)
})


# fs_study(): replicates -------------------------------------------------------

test_that("mcse sets n_sim to ceiling(V / mcse^2), V the largest variance", {
  skip_if_not_installed("dagitty")
  s <- fs_study("x", fs_grid("near_instrument", n = c(100L, 500L)),
    methods = "marginal_bh", target = "effect", mcse = 0.01, seed = 1L)
  expected <- vapply(c(100L, 500L), function(n) {
    h <- near_instrument_hand(n)
    as.integer(ceiling(max(h$var_none, h$var_z) / 0.01^2))
  }, integer(1L))
  expect_identical(s$n_sim, expected)
  # At n = 100 the hand value is 0.66 / (96 x 0.36) / 1e-4, just over 190.
  expect_identical(s$n_sim[1L], 191L)
})


test_that("with n_sim the plan prints the bias MCSE it implies", {
  skip_if_not_installed("dagitty")
  s <- fs_study("x", fs_grid("near_instrument", n = 100L),
    methods = "marginal_bh", target = "effect", n_sim = 1000L, seed = 1L)
  h <- near_instrument_hand(100L)
  worst <- signif(sqrt(h$var_z / 1000), 2L)
  expect_output(print(s), paste0("bias MCSE at most ", worst), fixed = TRUE)
})


# fs_study(): seeds ------------------------------------------------------------

test_that("each mechanism takes the next L'Ecuyer stream from the seed", {
  skip_if_not_installed("dagitty")
  s <- fs_study("x", fs_grid("near_instrument", n = c(100L, 200L, 500L)),
    methods = "marginal_bh", target = "effect", n_sim = 5L, seed = 42L)
  # Re-derived by hand, in a session whose generator is put back after.
  old_kind <- RNGkind()
  withr::with_seed(1L, {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(42L)
    hand <- list(.Random.seed)
    hand[[2L]] <- parallel::nextRNGStream(hand[[1L]])
    hand[[3L]] <- parallel::nextRNGStream(hand[[2L]])
  })
  do.call(RNGkind, as.list(old_kind))
  expect_identical(s$streams, hand)
  expect_identical(length(unique(s$streams)), 3L)
})


test_that("replicate seeds differ across mechanisms and replicates", {
  skip_if_not_installed("dagitty")
  s <- fs_study("x", fs_grid("near_instrument", n = c(100L, 200L)),
    methods = "marginal_bh", target = "effect", n_sim = 50L, seed = 7L)
  a <- .fs_study_seeds(s, 1L)
  b <- .fs_study_seeds(s, 2L)
  expect_identical(length(a$replicates), 50L)
  all_seeds <- c(a$bench, a$replicates, b$bench, b$replicates)
  expect_identical(anyDuplicated(all_seeds), 0L)
  expect_identical(.fs_study_seeds(s, 1L), a)
})


test_that("adding a method or a reference changes no seed", {
  skip_if_not_installed("dagitty")
  g <- fs_grid("near_instrument", n = c(100L, 200L))
  s1 <- fs_study("x", g, methods = "marginal_bh", target = "effect",
    n_sim = 20L, seed = 7L)
  s2 <- fs_study("x", g, methods = c("marginal_bh", "forward_stepwise"),
    references = c("none", "all"), target = "effect", n_sim = 20L, seed = 7L)
  expect_identical(s1$streams, s2$streams)
  expect_identical(.fs_study_seeds(s1, 2L), .fs_study_seeds(s2, 2L))
  expect_false(identical(s1$hash, s2$hash))
})


test_that("the caller's generator kind and state are left as they were", {
  g <- fs_grid(fs_design, n = 100L, p = 10L)
  for (kind in c("Mersenne-Twister", "Knuth-TAOCP-2002")) {
    old <- RNGkind()
    RNGkind(kind)
    set.seed(99L)
    before <- .Random.seed
    s <- fs_study("x", g, methods = "lasso", n_sim = 3L, seed = 5L)
    .fs_study_seeds(s, 1L)
    expect_identical(RNGkind()[1L], kind)
    expect_identical(.Random.seed, before)
    do.call(RNGkind, as.list(old))
  }
})


# fs_study(): the plan hash ----------------------------------------------------

test_that("the hash follows the plan's content and nothing else", {
  skip_if_not_installed("dagitty")
  study <- function(...) {
    fs_study("x", fs_grid(fs_design, ...), methods = "lasso", n_sim = 10L,
      seed = 3L)
  }
  base <- study(n = 100L, p = 10L, support = list(1:3, 4:6))
  # Same content: arguments in another order, and plain vectors in place of
  # compact sequences.
  same <- study(p = 10L, n = 100L,
    support = list(c(1L, 2L, 3L), c(4L, 5L, 6L)))
  # The two plans are identical in content but not in serialized bytes, so
  # a hash over serialize() would tell them apart.
  expect_identical(base$mechanisms, same$mechanisms)
  expect_false(identical(serialize(base$mechanisms, NULL),
    serialize(same$mechanisms, NULL)))
  expect_identical(base$hash, same$hash)
  expect_match(base$hash, "^[0-9a-f]{32}$")
  # Other content: a value, the seed.
  expect_false(identical(base$hash,
    study(n = 101L, p = 10L, support = list(1:3, 4:6))$hash))
  reseeded <- fs_study("x", fs_grid(fs_design, n = 100L, p = 10L,
    support = list(1:3, 4:6)), methods = "lasso", n_sim = 10L, seed = 4L)
  expect_false(identical(base$hash, reseeded$hash))
})


# fs_study(): refusals and print -----------------------------------------------

test_that("fs_study() refuses an incomplete or inconsistent plan, by name", {
  skip_if_not_installed("dagitty")
  g <- fs_grid("near_instrument", n = 100L)
  d <- fs_grid(fs_design, n = 100L, p = 10L)
  expect_error(fs_study("x", g, "marginal_bh", seed = 1L), "exactly one")
  expect_error(fs_study("x", g, "marginal_bh", n_sim = 10L, mcse = 0.1,
    seed = 1L), "exactly one")
  expect_error(fs_study("x", g, "marginal_bh", n_sim = 1L, seed = 1L),
    "at least 2")
  expect_error(fs_study("x", g, "marginal_bh", n_sim = 10L), "`seed`")
  expect_error(fs_study("x", g, "no_such_method", n_sim = 10L, seed = 1L),
    "not registered")
  expect_error(fs_study("x", g, "marginal_bh", references = "none",
    n_sim = 10L, seed = 1L), "for `target = \"effect\"` only")
  expect_error(fs_study("x", g, "marginal_bh", mcse = 0.01, seed = 1L),
    "needs an exact variance")
  expect_error(fs_study("x", d, "lasso", target = "effect", n_sim = 10L,
    seed = 1L), "needs a planted treatment")
  expect_error(fs_study("x", list(g, g), "marginal_bh", n_sim = 10L,
    seed = 1L), "must be unique")
  g2 <- fs_grid("near_instrument", n = c(100L, 200L))
  expect_error(fs_study("x", g2[1L, ], "marginal_bh", n_sim = 10L,
    seed = 1L), "subsetted grid")
  expect_error(fs_study(c("a", "b"), g, "marginal_bh", n_sim = 10L,
    seed = 1L), "one sentence")
  p <- fs_grid(fs_plant, x = data.frame(a = stats::rnorm(20L)),
    treatment = "a", effect = 0.5)
  expect_error(fs_study("x", p, "marginal_bh", references = "valid",
    target = "effect", n_sim = 10L, seed = 1L), "need every mechanism")
})


test_that("the plan prints its five headings, cell count and hash", {
  skip_if_not_installed("dagitty")
  s <- fs_study("When does adjusting for a near-instrument pay?",
    fs_grid("near_instrument", n = c(100L, 200L, 500L),
      "Z->Y" = c(0, 0.05, 0.1, 0.2)),
    methods = c("marginal_bh", "forward_stepwise"),
    references = c("none", "valid", "optimal"), target = "effect",
    n_sim = 1000L, seed = 20261128L)
  out <- paste(capture.output(print(s)), collapse = "\n")
  expect_match(out, "12 mechanisms from near_instrument", fixed = TRUE)
  expect_match(out, "total effect of X on Y, 0.5 in every mechanism",
    fixed = TRUE)
  expect_match(out, "12 x 5 x 1,000 = 60,000; seed 20261128", fixed = TRUE)
  expect_match(out, paste0("plan hash ", substr(s$hash, 1L, 8L)),
    fixed = TRUE)
})

test_that("fs_grid() takes data arguments as one value each", {
  x <- matrix(stats::rnorm(60L), 20L, 3L, dimnames = list(NULL, c("a", "b", "c")))
  y <- stats::rnorm(20L)
  g <- fs_grid(fs_implant, x = x, y = y, n_true = 1L, r2 = c(0.1, 0.3))
  expect_identical(nrow(g), 2L)
  expect_identical(g$r2, c(0.1, 0.3))
  expect_identical(attr(g, "mechanisms")[[1L]]$args$x, x)
  expect_identical(nrow(fs_grid(fs_implant, x = as.data.frame(x), r2 = 0.2)), 1L)
  expect_identical(nrow(fs_grid(fs_design, n = 50L, p = 5L,
    maf = c(0.1, 0.4), markers = TRUE)), 1L)
  expect_identical(nrow(fs_grid(fs_implant, x = list(x, x[, 1:2]),
    r2 = 0.2)), 2L)
})


# fs_study(): methods of the user's own ------------------------------------------

top_two_method <- function(id = "top_two", protects = FALSE, k = 2L) {
  fs_method(id, "Largest marginal correlations",
    run = function(problem, tuning) {
      r <- abs(stats::cor(problem$x, problem$y))[, 1L]
      list(selected = order(r, decreasing = TRUE)[seq_len(k)], scores = r)
    },
    output = "ranking", protects = protects)
}

test_that("methods take fs_method objects beside registered ids", {
  g <- fs_grid(fs_design, n = 60L, p = 6L)
  mine <- top_two_method()
  s <- fs_study("x", g, methods = list("marginal_bh", mine), n_sim = 3L,
    seed = 1L)
  expect_identical(s$methods, c("marginal_bh", "top_two"))
  expect_identical(names(s$user_methods), "top_two")
  expect_s3_class(s$user_methods$top_two, "fs_method")
  one <- fs_study("x", g, methods = mine, n_sim = 3L, seed = 1L)
  expect_identical(one$methods, "top_two")
  expect_output(print(s), "marginal_bh, top_two")
})

test_that("a plan of registered methods has no user methods and keeps its hash", {
  g <- fs_grid(fs_design, n = 60L, p = 6L)
  a <- fs_study("x", g, methods = "marginal_bh", n_sim = 3L, seed = 1L)
  b <- fs_study("x", g, methods = list("marginal_bh"), n_sim = 3L, seed = 1L)
  expect_null(a$user_methods)
  expect_identical(a$hash, b$hash)
})

test_that("a user method's code and declarations enter the hash", {
  g <- fs_grid(fs_design, n = 60L, p = 6L)
  hash <- function(m) fs_study("x", g, methods = m, n_sim = 3L,
    seed = 1L)$hash
  base <- hash(top_two_method())
  expect_identical(base, hash(top_two_method()))
  changed_code <- top_two_method()
  changed_code$run <- function(problem, tuning) list(selected = 1L)
  expect_false(identical(base, hash(changed_code)))
  expect_false(identical(base, hash(top_two_method(protects = TRUE))))
  expect_false(identical(base, hash(top_two_method(id = "top_two_b"))))
  # A registered id and a user object are different plans.
  expect_false(identical(base, fs_study("x", g, methods = "marginal_bh",
    n_sim = 3L, seed = 1L)$hash))
})

test_that("user methods are refused on a taken id, a repeat or a wrong type", {
  g <- fs_grid(fs_design, n = 60L, p = 6L)
  expect_error(fs_study("x", g, methods = top_two_method(id = "lasso"),
    n_sim = 3L, seed = 1L), "differ from the registered ones; taken: lasso")
  expect_error(fs_study("x", g,
    methods = list(top_two_method(), top_two_method()), n_sim = 3L,
    seed = 1L), "distinct ids; repeated: top_two")
  expect_error(fs_study("x", g, methods = list("lasso", "lasso"), n_sim = 3L,
    seed = 1L), "distinct ids")
  expect_error(fs_study("x", g, methods = list(1), n_sim = 3L, seed = 1L),
    "method ids, fs_method objects")
  expect_error(fs_study("x", g, methods = NA_character_, n_sim = 3L,
    seed = 1L), "method ids, fs_method objects")
  broken <- top_two_method()
  broken$protects <- NA
  expect_error(fs_study("x", g, methods = broken, n_sim = 3L, seed = 1L),
    "`protects` must be TRUE or FALSE")
})

test_that("registered experimental methods are taken by id", {
  g <- fs_grid(fs_design, n = 60L, p = 6L)
  s <- fs_study("x", g, methods = "vgate", n_sim = 3L, seed = 1L)
  expect_identical(s$methods, "vgate")
})

test_that("the declines line reads a user method's own `protects`", {
  skip_if_not_installed("dagitty")
  g <- fs_grid("cinelli_1", n = 60L)
  s <- fs_study("x", g, methods = list(top_two_method(),
    top_two_method("keeps", protects = TRUE)), target = "effect",
    n_sim = 3L, seed = 1L)
  expect_output(print(s), "Declines    1 of 2 selectors .*\\(top_two\\)")
})

test_that("planning a study loads no selector's package", {
  # fs_study() once called fs_methods(), whose `available` column loads every
  # backend: about 90 namespaces and 2.5 s before the first replicate.
  skip_if_not_installed("callr")
  skip_if_not_installed("glmnet")
  loaded <- callr::r(function(path) {
    if (file.exists(file.path(path, "DESCRIPTION"))) {
      pkgload::load_all(path, quiet = TRUE)
    } else {
      library(flexySelect)
    }
    before <- "glmnet" %in% loadedNamespaces()
    fs_study("x", fs_grid(fs_design, n = 60L, p = 6L),
      methods = "forward_stepwise", n_sim = 3L, seed = 1L)
    c(before = before, after = "glmnet" %in% loadedNamespaces())
  }, args = list(path = test_path("..", "..")))
  expect_false(loaded[["before"]])
  expect_false(loaded[["after"]])
})
