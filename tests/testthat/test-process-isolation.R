# =============================================================================
# Engine fits and fold loops in a separate R process.
#
# `options(flexyBayes.isolation = "process")` runs the engine fit behind
# flexybayes() -- and so behind fb(), fb_inla() and fb_brms() -- the fit
# behind proceed(), and each fold of fb_select()'s fold loops in a separate R
# process started through callr. This file holds that to five claims.
#
#   1. A process killed by a signal inside a fit ends in a typed refusal that
#      names the engine, the entry point and the signal, and the session goes
#      on: the next fit, isolated or not, returns.
#   2. The child fits what the session would have fitted: the namespace this
#      session loaded (not whichever build is installed), the same options,
#      engine settings, environment, random-number state and once-per-session
#      notes. Printed output, messages and warnings come back in the order
#      they were raised, and a refusal raised in the child arrives as itself.
#   3. INLA does not return bit-identical numbers for two identical calls in
#      one session on this build: over ten in-process fits of the fixture
#      below, 36 of 45 pairs differed, by at most 2.18e-5 relative to the
#      scale of the quantity (review/units/U-ISOLATE_2026-09-19, probe 03).
#      The engine's numbers are therefore held to bounds derived from the
#      measured in-process spread (probes 03 and 03b). What flexyBayes builds
#      around the engine is compared exactly, and the fields that differ only
#      because an object crossed a process boundary (its environment is a
#      copy) are named rather than skipped.
#   4. brms with a seed returns identical draws, and with no seed the draw
#      comes from the session's random-number stream in both places.
#   5. fb_select() under isolation is identical to a serial run on the
#      closed-form route, and its bookkeeping is identical on the Bayesian
#      route, where its scores sit inside a bound derived from repeated
#      serial runs of the same call (probe 05).
#
# How a process is killed here. A watcher process started by this file looks
# only at the children of this R session, skips itself and the helper process
# that supervises it, and sends SIGKILL to one PID: the first other child that
# is itself running a program (the engine), so the signal lands inside the
# fit, or, where no engine runs, the first other child. It never selects a
# process to kill by name. The fold-loop blocks use a fold function that sends
# the signal to its own PID, and only when it is not running in this session.
# =============================================================================

# --- fixtures ------------------------------------------------------------- #

fbiso_data <- function(seed = 20260919L, n_group = 12L, per = 8L) {
  .fb_sel_with_seed(seed, {
    n <- n_group * per
    d <- data.frame(
      g = factor(rep(sprintf("G%02d", seq_len(n_group)), each = per))
    )
    d$x <- stats::rnorm(n)
    d$z1 <- stats::rnorm(n)
    d$z2 <- stats::rnorm(n)
    u <- stats::rnorm(n_group, sd = 0.7)
    d$y <- 1 + 0.5 * d$x + 0.8 * d$z1 + u[as.integer(d$g)] +
      stats::rnorm(n, sd = 0.5)
    d
  })
}


# Run `expr` with the isolation option (and optionally the worker option)
# set, and put both back afterwards.
fbiso_with <- function(mode, expr, workers = NULL) {
  old <- options(
    flexyBayes.isolation = mode,
    flexySelect.workers = workers
  )
  on.exit(options(old), add = TRUE)
  force(expr)
}


fbiso_skip <- function() {
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if_not_installed("ps")
  if (!identical(.Platform$OS.type, "unix")) {
    skip("a signal is sent to one process ID on unix only")
  }
  invisible(NULL)
}


# The watcher. It returns the PID it signalled, or NA if it found none before
# its deadline. Only a child started after the watcher itself, and still
# running, is a candidate: an earlier block's finished process can still be
# listed as a child until it is reaped. `busy = TRUE` waits for a child that
# has a child of its own, which for an isolated fit is the engine running
# inside it.
fbiso_watcher <- function(busy = TRUE, timeout = 120) {
  callr::r_bg(
    function(target, busy, timeout) {
      me <- Sys.getpid()
      since <- ps::ps_create_time(ps::ps_handle(me))
      parent <- ps::ps_handle(target)
      deadline <- Sys.time() + timeout
      while (Sys.time() < deadline) {
        kids <- tryCatch(ps::ps_children(parent), error = function(e) list())
        for (k in kids) {
          pid <- ps::ps_pid(k)
          if (identical(as.integer(pid), as.integer(me))) {
            next
          }
          fresh <- tryCatch(
            ps::ps_create_time(k) >= since &&
              !identical(ps::ps_status(k), "zombie") &&
              # The helper process that `supervise = TRUE` starts for this
              # watcher is a child of the session too, and no fold runs in it.
              !identical(basename(ps::ps_exe(k)), "supervisor"),
            error = function(e) FALSE
          )
          if (!fresh) {
            next
          }
          running <- !busy || length(tryCatch(
            ps::ps_children(k),
            error = function(e) list()
          )) > 0L
          if (running) {
            tools::pskill(pid, tools::SIGKILL)
            return(as.integer(pid))
          }
        }
        Sys.sleep(0.02)
      }
      NA_integer_
    },
    args = list(target = Sys.getpid(), busy = busy, timeout = timeout),
    supervise = TRUE
  )
}


# What the watcher did: the PID it signalled, or NA. A watcher still running
# is stopped through its own handle.
fbiso_watcher_result <- function(watcher) {
  watcher$wait(5000)
  if (watcher$is_alive()) {
    watcher$kill()
    return(NA_integer_)
  }
  watcher$get_result()
}


# Every leaf at which two objects differ, as a path, with a label saying what
# kind of difference it is. A formula or a function whose text is identical
# and whose environment is not differs only in where it lives: "environment".
fbiso_diff <- function(a, b, path = "") {
  if (identical(a, b)) {
    return(character(0))
  }
  if (is.environment(a) || is.environment(b)) {
    return(paste0(path, " <environment>"))
  }
  if (
    (is.function(a) && is.function(b)) ||
      (inherits(a, "formula") && inherits(b, "formula"))
  ) {
    same_text <- identical(deparse(a), deparse(b))
    return(paste0(path, if (same_text) " <environment>" else " <value>"))
  }
  if (
    is.list(a) && is.list(b) && length(a) == length(b) &&
      identical(names(a), names(b))
  ) {
    nm <- names(a) %||% as.character(seq_along(a))
    nm[!nzchar(nm)] <- as.character(which(!nzchar(nm)))
    out <- unlist(lapply(seq_along(a), function(i) {
      fbiso_diff(a[[i]], b[[i]], paste0(path, "$", nm[[i]]))
    }))
    if (length(out) == 0L) {
      return(paste0(path, " <attributes>"))
    }
    return(out)
  }
  paste0(path, " <value>")
}


# The value at a path `fbiso_diff()` reported.
fbiso_get <- function(x, path) {
  keys <- strsplit(sub(" <[a-z]+>$", "", path), "$", fixed = TRUE)[[1L]]
  for (key in keys[nzchar(keys)]) {
    x <- x[[key]]
  }
  x
}


# The engine's numbers, and the scale-relative distance probe 03 measured.
fbiso_inla_numbers <- function(fit) {
  list(
    fixed_mean = fit$inla$summary.fixed$mean,
    fixed_sd = fit$inla$summary.fixed$sd,
    hyper_mean = fit$inla$summary.hyperpar$mean,
    random_mean = fit$inla$summary.random$g$mean,
    fitted_mean = fit$inla$summary.fitted.values$mean,
    mlik = as.numeric(fit$inla$mlik)
  )
}

fbiso_distance <- function(a, b) {
  x <- fbiso_inla_numbers(a)
  y <- fbiso_inla_numbers(b)
  vapply(names(x), function(nm) {
    max(abs(x[[nm]] - y[[nm]])) / max(abs(c(x[[nm]], y[[nm]])))
  }, numeric(1))
}

# Derived in probe 03 from ten in-process fits (45 pairs, largest 2.18e-5),
# about ten times the largest measured distance, and fixed before any
# isolated fit was compared with it.
FBISO_INLA_BOUND <- 2e-4

# The numbers flexyBayes derives from INLA's and keeps under $extras (the
# summary tables, the variance components, the manifest's evidence). Probe
# 03b measured their in-process spread over ten fits: largest 3.45e-4, on the
# approximation's own kld diagnostic, and at most 7.07e-5 on every other
# field. About ten times the largest. Probe 03 had not measured these fields,
# so the bound above was never derived for them (review/units/
# U-ISOLATE_2026-09-19, test correction 2).
FBISO_DERIVED_BOUND <- 3.5e-3


# A base object for the closed-form route, as the concurrency envelope builds
# one: no engine runs anywhere in the fold loop.
fbiso_stub_base <- function(d) {
  fb <- fb_from_asreml(y ~ x, random = ~g, data = d)
  fb$family <- "gaussian"
  fb$link <- "identity"
  structure(
    list(
      fb = fb,
      data = d,
      extras = list(call_info = list(
        fixed = y ~ x, random = ~g, family = "gaussian"
      ))
    ),
    class = c("flexybayes_inla", "flexybayes", "list")
  )
}

fbiso_optimizer_select <- function(base) {
  fb_select(
    base,
    candidates = ~ z1 + z2,
    penalty = fb_penalty(term(everything()) ~ laplace(scale = 0.4)),
    workflow = "penalized_optimizer",
    resamples = fb_resamples(unit = ~g, v = 3L),
    decision = fb_decision(method = "full", metric = "rmse"),
    seed = 1L
  )
}


# Count the child processes a call starts: one per job handed to
# fb_isolated_lapply(). The wrapper runs in this session only.
fbiso_count_starts <- function(expr) {
  real <- flexyBayes::fb_isolated_lapply
  starts <- 0L
  testthat::with_mocked_bindings(
    {
      value <- force(expr)
    },
    fb_isolated_lapply = function(jobs, fn, plan) {
      starts <<- starts + length(jobs)
      real(jobs, fn, plan)
    }
  )
  list(value = value, starts = starts)
}


# --- the option ------------------------------------------------------------ #


# --- what the child is ----------------------------------------------------- #


# --- a process that dies ---------------------------------------------------- #


test_that("a fold whose process dies is named, a fold's own refusal keeps its code, and folds come back in order", {
  fbiso_skip()
  skip_if_not_long_tier()
  me <- Sys.getpid()
  for (w in c(1L, 3L)) {
    fbiso_with("process", workers = w, {
      testthat::local_mocked_bindings(.fb_sel_worker_cores = function() 3L)
      plan <- .fb_sel_worker_plan(3L, provider = NULL)
      expect_identical(plan$workers, w)

      # The third fold finishes first and the first finishes last.
      out <- .fb_sel_fold_lapply(1:3, function(j) {
        Sys.sleep(c(0.4, 0.2, 0)[[j]])
        list(j = j, pid = Sys.getpid())
      }, plan)
      expect_identical(vapply(out, function(z) z$j, integer(1)), 1:3)
      expect_false(any(vapply(out, function(z) z$pid, integer(1)) == me))

      died <- tryCatch(
        .fb_sel_fold_lapply(1:3, function(j) {
          if (j == 2L && !identical(Sys.getpid(), me)) {
            tools::pskill(Sys.getpid(), tools::SIGKILL)
            Sys.sleep(5)
          }
          j
        }, plan),
        error = function(e) e
      )
      expect_s3_class(died, "flexybayes_refusal")
      expect_identical(died$reason_code, "isolated_process_died")
      expect_identical(died$entry_point, "fb_select()")
      expect_identical(died$fold, 2L)
      expect_identical(died$signal, 9L)
      expect_match(conditionMessage(died), "fold 2")

      # The lowest failing fold's own condition, as a serial run raises it.
      refused <- tryCatch(
        .fb_sel_fold_lapply(1:3, function(j) {
          if (j >= 2L) {
            stop(.fb_refusal_condition(
              reason_code = "selection_fold_not_usable",
              message = paste0("fold ", j, " refusing")
            ))
          }
          j
        }, plan),
        error = function(e) e
      )
      expect_identical(refused$reason_code, "selection_fold_not_usable")
      expect_match(conditionMessage(refused), "fold 2 refusing")
    })
  }
})


test_that("fb_select() names a fold whose process was killed, and the next call returns", {
  fbiso_skip()
  skip_if_not_long_tier()
  d <- fbiso_data()
  base <- fbiso_stub_base(d)

  watcher <- fbiso_watcher(busy = FALSE)
  refusal <- fbiso_with(
    "process",
    tryCatch(fbiso_optimizer_select(base), error = function(e) e)
  )
  killed <- fbiso_watcher_result(watcher)

  expect_false(is.na(killed))
  expect_s3_class(refusal, "flexybayes_refusal")
  expect_identical(refusal$reason_code, "isolated_process_died")
  expect_identical(refusal$entry_point, "fb_select()")
  expect_identical(refusal$signal, 9L)
  expect_true(refusal$fold %in% 1:3)

  again <- fbiso_with("process", fbiso_optimizer_select(base))
  expect_s3_class(again, "fb_select")
})


# --- the same answer ------------------------------------------------------- #


test_that("fb_select() under isolation is identical to a serial run on the closed-form route", {
  fbiso_skip()
  skip_if_not_long_tier()
  d <- fbiso_data()
  base <- fbiso_stub_base(d)
  serial <- fbiso_optimizer_select(base)
  counted <- fbiso_with(
    "process",
    fbiso_count_starts(fbiso_optimizer_select(base))
  )
  isolated <- counted$value
  # One child per fold of the three-fold loop.
  expect_identical(counted$starts, 3L)
  expect_identical(isolated$certificate, serial$certificate)
  expect_identical(isolated$selection, serial$selection)
  expect_identical(isolated$scores, serial$scores)
  expect_identical(isolated$folds, serial$folds)

  # The fold loop itself, whole, apart from the record of how it was run.
  cv <- function() {
    .fb_sel_cv(
      data = d,
      response = "y",
      protected = ~x,
      candidates = ~ z1 + z2,
      random = "g",
      resamples = fb_resamples(unit = ~g, v = 3L),
      seed = 1L,
      prediction = "new_cluster",
      metric = "rmse"
    )
  }
  serial_cv <- cv()
  isolated_cv <- fbiso_with("process", cv())
  expect_identical(isolated_cv$parallel$mechanism, "process")
  serial_cv$parallel <- NULL
  isolated_cv$parallel <- NULL
  expect_identical(isolated_cv, serial_cv)
})


test_that("fb_select() under isolation keeps the Bayesian route's bookkeeping and its scores inside the envelope", {
  fbiso_skip()
  skip_if_no_inla()
  skip_if_not_long_tier()
  old_threads <- INLA::inla.getOption("num.threads")
  on.exit(INLA::inla.setOption(num.threads = old_threads), add = TRUE)
  INLA::inla.setOption(num.threads = "1:1")
  withr::local_options(list(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_high_missingness_warning = TRUE
  ))
  d <- fbiso_data()
  base <- flexybayes(y ~ x, random = ~g, data = d, backend = "inla", verbose = FALSE)
  run <- function() {
    suppressWarnings(fb_select(
      base,
      candidates = ~ z1 + z2,
      penalty = NULL,
      resamples = fb_resamples(unit = ~g, v = 3L),
      decision = fb_decision(method = "full", metric = "elpd"),
      seed = 1L
    ))
  }
  serial <- run()
  counted <- fbiso_with("process", fbiso_count_starts(run()))
  isolated <- counted$value
  # At least one child per fold: the fold loops ran outside this session.
  expect_gte(counted$starts, 3L)

  expect_identical(isolated$folds, serial$folds)
  expect_identical(isolated$certificate, serial$certificate)
  expect_identical(isolated$selection$chosen_terms, serial$selection$chosen_terms)
  expect_identical(as.character(isolated$scores$model), as.character(serial$scores$model))
  expect_identical(isolated$scores$n_units, serial$scores$n_units)
  # INLA's posterior sampler is not bit-reproducible, so two serial runs of
  # this call differ too: six serial runs on this fixture, 15 pairs, differed
  # by at most 0.039 (probe 05). The bound is three times that, the margin the
  # concurrency envelope applies to its own measured range.
  expect_lte(max(abs(isolated$scores$score - serial$scores$score)), 0.12)
})


test_that("fb_select() refuses at its start when isolation needs callr", {
  testthat::local_mocked_bindings(
    .fb_sel_callr_available = function() FALSE
  )
  d <- fbiso_data()
  refusal <- fbiso_with("process", tryCatch(
    fbiso_optimizer_select(fbiso_stub_base(d)),
    error = function(e) e
  ))
  expect_s3_class(refusal, "flexybayes_refusal")
  expect_identical(refusal$reason_code, "isolation_requires_callr")

  # Without the option, nothing asks for callr.
  expect_s3_class(fbiso_optimizer_select(fbiso_stub_base(d)), "fb_select")
})
