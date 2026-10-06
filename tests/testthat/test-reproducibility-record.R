# The reproducibility record of the fits selection makes: the per-fold
# Bayesian refit and the reference fit. The helpers are the core's.

.vr_silence <- function() {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_uniform_inla_approx = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE,
    flexyBayes.silence_auto_inla_missing_note = TRUE,
    flexyBayes.silence_high_missingness_warning = TRUE,
    flexyBayes.silence_sampler_arg_note = TRUE,
    .local_envir = parent.frame()
  )
}

.vr_version <- function(package) {
  as.character(utils::packageVersion(package))
}

.vr_omp <- function() {
  Sys.getenv("OMP_NUM_THREADS", unset = NA_character_)
}

# The CmdStan installation cmdstanr reports. cmdstanr is not a declared
# dependency, so it is reached by name at run time, behind
# skip_if_not_installed("cmdstanr") in every block that calls this.
.vr_cmdstan_version <- function() {
  as.character(getExportedValue("cmdstanr", "cmdstan_version")())
}

# The Gaussian and count design of test-prior-support-audit.R.
.vr_inla_data <- function(seed = 20260916L, n = 80L) {
  set.seed(seed)
  d <- data.frame(
    g = factor(rep(sprintf("g%02d", 1:8), length.out = n)),
    h = factor(rep(c("A", "B", "C", "D"), length.out = n)),
    x = stats::rnorm(n)
  )
  d$y <- 2 +
    0.5 * d$x +
    stats::rnorm(8L, sd = 1)[as.integer(d$g)] +
    stats::rnorm(n, sd = 0.7)
  d$cnt <- stats::rpois(n, exp(1 + stats::rnorm(8L, sd = 0.5)[as.integer(d$g)]))
  d
}

# A small clustered Gaussian design for brms. `p1` is the protected covariate
# and `x1`, `x2` the candidate columns of the selection reference fit.
.vr_brms_data <- function(seed = 20260917L, n = 36L) {
  set.seed(seed)
  d <- data.frame(
    site = factor(rep(sprintf("S%02d", 1:6), length.out = n)),
    p1 = stats::rnorm(n),
    x1 = stats::rnorm(n),
    x2 = stats::rnorm(n)
  )
  d$y <- 1 +
    0.5 * d$p1 +
    stats::rnorm(6L, sd = 0.7)[as.integer(d$site)] +
    stats::rnorm(n, sd = 0.5)
  d
}

# One chain of 100 draws: the record is under test here, not the posterior, so
# the sampler's small-sample convergence warnings are not.
.vr_brms_fit <- function(d, seed = NULL) {
  suppressWarnings(flexybayes(
    y ~ p1,
    random = ~site,
    data = d,
    backend = "brms",
    n_samples = 100L,
    warmup = 100L,
    chains = 1L,
    seed = seed,
    verbose = FALSE,
    mcmc_verbose = FALSE
  ))
}

.vr_skip_brms <- function() {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("cmdstanr")
  skip_if_not(
    identical(getOption("brms.backend"), "cmdstanr"),
    "the brms backend of record is not cmdstanr"
  )
}

# The fields a record of each engine carries (a brms record on cmdstanr).
.vr_fields <- list(
  inla = list(
    top = c(
      "r_version",
      "flexybayes_version",
      "engine",
      "engine_versions",
      "threads",
      "seed"
    ),
    engine_versions = "INLA",
    threads = c("num_threads", "omp_num_threads"),
    seed = c("supplied", "as_run")
  ),
  brms = list(
    top = c(
      "r_version",
      "flexybayes_version",
      "engine",
      "backend",
      "engine_versions",
      "threads",
      "seed"
    ),
    engine_versions = c("brms", "cmdstanr", "CmdStan"),
    threads = c("chains", "cores", "threads_per_chain", "omp_num_threads"),
    seed = c("supplied", "as_run")
  )
)

.vr_show <- function(x) {
  if (is.null(x)) "absent" else paste(format(x), collapse = ", ")
}

.vr_compare <- function(label, field, got, want) {
  if (identical(got, want)) {
    return(character(0))
  }
  sprintf(
    "%s: %s is %s, expected %s",
    label,
    field,
    .vr_show(got),
    .vr_show(want)
  )
}

# Every way the record of `fit` differs from what was read here, as text, so a
# failure names the entry point and the field.
.vr_record_problems <- function(
  fit,
  engine,
  seed = NULL,
  chains = 1L,
  label = "fit"
) {
  rec <- fit[["extras"]][["reproducibility"]]
  if (!is.list(rec)) {
    return(sprintf("%s: no record at $extras$reproducibility", label))
  }
  want <- .vr_fields[[engine]]
  out <- c(
    .vr_compare(label, "fields", sort(names(rec)), sort(want$top)),
    .vr_compare(
      label,
      "engine_versions names",
      sort(names(rec$engine_versions)),
      sort(want$engine_versions)
    ),
    .vr_compare(
      label,
      "threads names",
      sort(names(rec$threads)),
      sort(want$threads)
    ),
    .vr_compare(label, "seed names", sort(names(rec$seed)), sort(want$seed)),
    .vr_compare(label, "r_version", rec$r_version, R.version.string),
    .vr_compare(
      label,
      "flexybayes_version",
      rec$flexybayes_version,
      .vr_version("flexyBayes")
    ),
    .vr_compare(label, "engine", rec$engine, engine),
    .vr_compare(
      label,
      "omp_num_threads",
      rec$threads$omp_num_threads,
      .vr_omp()
    ),
    .vr_compare(
      label,
      "seed supplied",
      rec$seed$supplied,
      if (is.null(seed)) NA_integer_ else as.integer(seed)
    )
  )
  if (identical(engine, "inla")) {
    out <- c(
      out,
      .vr_compare(
        label,
        "INLA version",
        rec$engine_versions[["INLA"]],
        .vr_version("INLA")
      ),
      .vr_compare(
        label,
        "num_threads",
        rec$threads$num_threads,
        as.character(fit$inla$.args$num.threads)
      ),
      .vr_compare(label, "seed as_run", rec$seed$as_run, NA_integer_)
    )
  } else {
    stanfit <- fit$brms$fit
    out <- c(
      out,
      .vr_compare(
        label,
        "backend",
        rec$backend,
        getOption("brms.backend", "rstan")
      ),
      .vr_compare(
        label,
        "brms version",
        rec$engine_versions[["brms"]],
        .vr_version("brms")
      ),
      .vr_compare(
        label,
        "cmdstanr version",
        rec$engine_versions[["cmdstanr"]],
        .vr_version("cmdstanr")
      ),
      .vr_compare(
        label,
        "CmdStan version",
        rec$engine_versions[["CmdStan"]],
        .vr_cmdstan_version()
      ),
      .vr_compare(label, "chains", rec$threads$chains, as.integer(chains)),
      .vr_compare(
        label,
        "cores",
        rec$threads$cores,
        as.integer(getOption("mc.cores", 1L))
      ),
      .vr_compare(
        label,
        "threads_per_chain",
        rec$threads$threads_per_chain,
        as.integer(stanfit@stan_args[[1L]]$num_threads)
      ),
      if (is.null(seed)) {
        # A drawn seed has no value to compare with here; the refit in the
        # brms record test shows it is the seed that ran.
        if (
          is.integer(rec$seed$as_run) &&
            length(rec$seed$as_run) == 1L &&
            !is.na(rec$seed$as_run)
        ) {
          character(0)
        } else {
          sprintf(
            "%s: seed as_run is %s, expected one drawn seed",
            label,
            .vr_show(rec$seed$as_run)
          )
        }
      } else {
        .vr_compare(label, "seed as_run", rec$seed$as_run, as.integer(seed))
      }
    )
  }
  out
}

# What print() (or print(summary())) must show of the record.
.vr_print_problems <- function(fit, engine, label = "fit", summary = FALSE) {
  rec <- fit[["extras"]][["reproducibility"]]
  printed <- utils::capture.output(
    if (summary) print(summary(fit)) else print(fit)
  )
  omp <- .vr_omp()
  want <- c(
    R.version.string,
    paste("flexyBayes", .vr_version("flexyBayes")),
    paste("OMP_NUM_THREADS", if (is.na(omp)) "unset" else omp)
  )
  if (identical(engine, "inla")) {
    want <- c(
      want,
      paste("INLA", .vr_version("INLA")),
      paste("INLA num.threads", rec$threads$num_threads),
      "INLA takes no seed"
    )
  } else {
    want <- c(
      want,
      paste("brms", .vr_version("brms")),
      paste("CmdStan", .vr_cmdstan_version()),
      paste("Stan ran with", .vr_show(rec$seed$as_run))
    )
  }
  shown <- vapply(
    want,
    function(w) any(grepl(w, printed, fixed = TRUE)),
    logical(1L)
  )
  if (all(shown)) {
    return(character(0))
  }
  sprintf(
    "%s: %s lacks \"%s\"",
    label,
    if (summary) "summary()" else "print()",
    want[!shown]
  )
}

# Each field a record must carry, as a path into it.
.vr_paths <- function(engine) {
  want <- .vr_fields[[engine]]
  c(
    want$top,
    paste0("engine_versions$", want$engine_versions),
    paste0("threads$", want$threads),
    paste0("seed$", want$seed)
  )
}

.vr_drop <- function(fit, path) {
  parts <- strsplit(path, "$", fixed = TRUE)[[1L]]
  rec <- fit$extras$reproducibility
  if (length(parts) == 1L) {
    rec[[parts]] <- NULL
  } else {
    inner <- rec[[parts[[1L]]]]
    rec[[parts[[1L]]]] <- inner[setdiff(names(inner), parts[[2L]])]
  }
  fit$extras$reproducibility <- rec
  fit
}



# ---------------------------------------------------------------- #
# 1. The record on each engine                                       #
# ---------------------------------------------------------------- #


test_that("the fold refit and the reference fit carry the record", {
  .vr_skip_brms()
  skip_if_not_long_tier()
  .vr_silence()
  d <- .vr_brms_data()
  quiet <- function(expr) suppressWarnings(expr)

  per_row <- .vr_brms_fit(d, seed = 1L)
  fold <- quiet(.fb_sel_bayes_refit(per_row, d, y ~ p1, "brms", seed = 5L))
  blocks <- .fb_sel_test_blocks(c("x1", "x2"), family = "ridge")
  reference <- quiet(.fb_sel_reference_fit(
    per_row,
    ~ x1 + x2,
    prior = blocks$prior,
    stanvars = blocks$stanvars,
    column_map = .fb_sel_test_column_map(c("x1", "x2")),
    data = d,
    engine = list(chains = 1L, n_samples = 100L, warmup = 100L),
    seed = 6L
  ))

  fits <- list(fold_refit = fold, reference_fit = reference)
  seeds <- list(fold_refit = 5L, reference_fit = 6L)
  problems <- lapply(names(fits), function(nm) {
    c(
      .vr_record_problems(fits[[nm]], "brms", seed = seeds[[nm]], label = nm),
      .vr_print_problems(fits[[nm]], "brms", label = nm)
    )
  })
  expect_identical(unlist(problems), character(0))
})
