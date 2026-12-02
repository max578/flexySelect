# The orchestra manifest of a selection result, checked against the contract
# package's own verifier and consumer, and against the hashing rule of the
# federation reference recomputed by hand.
#
# REF_PROPERTIES and the hashing rule are vendored from
# ORCHESTRA_dev/integration/orchestra_manifest.R (contract "2.0.0-draft",
# read 2026-11-27): the payload is list(params, outputs, weights, obs_target,
# seed, summary), serialised in format 2 with its 14-byte header dropped, and
# hashed with SHA-256 under a "sha256:" prefix.

REF_PROPERTIES <- c(
  "manifest_version", "emitter_package", "emitter_version",
  "inferential_target", "run_id", "method", "seed", "params", "outputs",
  "weights", "obs_target", "obs_schema", "summary", "consumed_manifests",
  "metadata", "timestamp", "data_hash"
)

manifest_fixed <- fs_method("fixed_pick", "Fixed selection with scores",
  run = function(problem, tuning) {
    p <- ncol(problem$x)
    list(selected = c(3L, 1L), scores = rev(seq_len(p)) / p,
      estimates = c(0.5, rep(0, p - 2L), -0.25))
  })

manifest_decline <- fs_method("binomial_pick", "Fits binomial responses only",
  run = function(problem, tuning) list(selected = 1L),
  families = "binomial")

manifest_sim <- function() {
  fs_design(n = 60L, p = 6L, n_true = 2L, r2 = 0.5, seed = 3L)
}

test_that("the exported as_orchestra_manifest() is the contract's generic", {
  exported <- getExportedValue("flexySelect", "as_orchestra_manifest")
  expect_true(is.function(exported))
  expect_identical(exported, orchestraManifest::as_orchestra_manifest)
})

test_that("a selection emits a manifest that verifies and is consumed", {
  res <- fs_select(manifest_sim(), manifest_fixed, seed = 7L)
  m <- as_orchestra_manifest(res)
  expect_true(orchestraManifest::is_orchestra_manifest(m))
  expect_setequal(S7::prop_names(m), REF_PROPERTIES)
  expect_identical(m@manifest_version, orchestraManifest::manifest_version())
  expect_true(orchestraManifest::verify_manifest(m)$ok)
  expect_no_error(orchestraManifest::consume_manifest(m))
  expect_identical(m@inferential_target, "parameters")
  expect_identical(m@emitter_package, "flexySelect")
  expect_identical(m@method, "flexySelect:fixed_pick")
  expect_identical(m@seed, 7L)
})

test_that("the params table names the selected terms, one row per candidate", {
  sim <- manifest_sim()
  res <- fs_select(sim, manifest_fixed)
  m <- as_orchestra_manifest(res)
  pt <- m@params
  expect_identical(nrow(pt), ncol(sim$problem$x))
  expect_identical(pt$term, colnames(sim$problem$x))
  expect_identical(pt$term[pt$selected], colnames(sim$problem$x)[c(1L, 3L)])
  expect_identical(pt$score, res$scores)
  expect_identical(pt$estimate, res$estimates)
  expect_identical(m@obs_schema$params$name, names(pt))
  expect_identical(m@obs_schema$params$quantity[4L], "selection_score_ranking")
  expect_identical(m@summary$metrics$selected_terms,
    colnames(sim$problem$x)[c(1L, 3L)])
  expect_false(m@summary$abstained)
  expect_identical(m@summary$headline,
    "2 of 6 candidate terms selected by fixed_pick")
})

test_that("the hash is the reference rule recomputed by hand", {
  m <- as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed))
  payload <- list(m@params, m@outputs, m@weights, m@obs_target, m@seed,
    m@summary)
  raw <- serialize(payload, connection = NULL, version = 2L)[-seq_len(14L)]
  by_hand <- paste0("sha256:",
    digest::digest(raw, algo = "sha256", serialize = FALSE))
  expect_identical(m@data_hash, by_hand)
})

test_that("a tampered selection fails verification", {
  m <- as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed))
  pt <- m@params
  pt$selected[2L] <- TRUE
  S7::prop(m, "params") <- pt
  expect_false(orchestraManifest::verify_manifest(m)$ok)
  m2 <- as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed))
  s <- m2@summary
  s$metrics$n_selected <- 3L
  S7::prop(m2, "summary") <- s
  expect_false(orchestraManifest::verify_manifest(m2)$ok)
})

test_that("identical results share a run identifier, a given one is kept", {
  a <- as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed))
  b <- as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed))
  expect_identical(a@run_id, b@run_id)
  expect_match(a@run_id, "^flexySelect-[0-9a-f]{12}$")
  c1 <- as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed),
    run_id = "trial-1")
  expect_identical(c1@run_id, "trial-1")
  expect_error(
    as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed),
      run_id = ""),
    "`run_id` must be NULL or a single non-empty string"
  )
})

test_that("a decline emits an abstained manifest with its reason code", {
  res <- fs_select(manifest_sim(), manifest_decline)
  expect_identical(res$status, "declined")
  m <- as_orchestra_manifest(res)
  expect_true(orchestraManifest::verify_manifest(m)$ok)
  expect_true(m@summary$abstained)
  expect_identical(m@summary$abstain_reason, res$reason_code)
  expect_false(is.na(m@summary$abstain_reason))
  expect_identical(nrow(m@params), 0L)
  expect_identical(m@metadata$status, "declined")
  expect_null(m@obs_schema)
})

test_that("a failed benchmark cell emits an abstained manifest", {
  boom <- fs_method("always_error", "Fails on every problem",
    run = function(problem, tuning) stop("deliberate failure"))
  bm <- fs_benchmark(list(manifest_sim()), list(boom), seed = 1L)
  res <- bm$results[[1L]]
  expect_identical(res$status, "error")
  m <- as_orchestra_manifest(res)
  expect_true(m@summary$abstained)
  expect_identical(m@summary$abstain_reason, "error")
})

test_that("the grounding token is the unverified one", {
  m <- as_orchestra_manifest(fs_select(manifest_sim(), manifest_fixed))
  expect_identical(m@metadata$grounding,
    orchestraManifest::GROUNDING_UNVERIFIED)
  expect_false(m@metadata$derived)
})

test_that("a result without terms or of another class is refused", {
  res <- fs_select(manifest_sim(), manifest_fixed)
  res$terms <- NULL
  expect_error(as_orchestra_manifest(res), "carries no `terms`")
  expect_error(.fs_result_manifest(list()), "must be an fs_result")
})
