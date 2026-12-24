# vignettes/_precompile.R
#
# Knit each `vignettes/*.Rmd.orig` into the `.Rmd` of the same name. The
# `.Rmd` holds the output, so building and checking the package run none of
# its code. flexySelect-selection.Rmd is made this way, because its models
# take minutes to fit and need Stan and INLA.
#
# Run from the package root after a change to a `.Rmd.orig`:
#
#   Rscript vignettes/_precompile.R                    # every .Rmd.orig
#   Rscript vignettes/_precompile.R --only selection   # those whose name matches
#
# `--only` takes a comma-separated list of parts of file names.
#
# It needs flexySelect installed from the current source, and flexyBayes,
# brms, cmdstanr with CmdStan, projpred and INLA.
#
# It writes `vignettes/<name>.Rmd` and the figures in
# `vignettes/<name>-figs/`. Both ship with the package. This script and the
# `.Rmd.orig` files are listed in `.Rbuildignore`.

vignettes_dir <- if (basename(getwd()) == "vignettes") {
  getwd()
} else if (dir.exists("vignettes")) {
  normalizePath("vignettes")
} else {
  stop(
    "Run from the package root or from the vignettes/ directory.",
    call. = FALSE
  )
}

orig_files <- list.files(
  vignettes_dir,
  pattern = "\\.Rmd\\.orig$",
  full.names = TRUE
)

if (length(orig_files) == 0L) {
  stop(
    "No .Rmd.orig files found in ",
    vignettes_dir,
    ". Did you cp the .Rmd files first?",
    call. = FALSE
  )
}

# --only <comma-list> keeps the vignettes whose name contains any of the
# parts given. A part that matches no vignette is an error.
.cli_args <- commandArgs(trailingOnly = TRUE)

# The vignettes are knitted with the installed flexySelect, not this source
# tree. Its build stamp is printed so that an old installation is noticed.
.installed_stamp <- utils::packageDescription("flexySelect")[["Packaged"]]
cat(sprintf(
  paste0(
    "[precompile] knitting against the INSTALLED flexySelect ",
    "(Packaged: %s).\n[precompile] If R/ has changed since that ",
    "install, STOP and reinstall first -- the bake would be stale.\n"
  ),
  if (is.null(.installed_stamp)) "unknown" else .installed_stamp
))
.only_idx <- which(.cli_args == "--only")
if (length(.only_idx) == 1L && .only_idx < length(.cli_args)) {
  tokens <- strsplit(.cli_args[.only_idx + 1L], ",", fixed = TRUE)[[1L]]
  tokens <- trimws(tokens)
  tokens <- tokens[nzchar(tokens)]
  if (length(tokens) == 0L) {
    stop("--only requires at least one comma-separated token.", call. = FALSE)
  }
  bases <- sub("\\.Rmd\\.orig$", "", basename(orig_files))
  keep <- vapply(
    bases,
    function(b) {
      any(vapply(
        tokens,
        function(tok) grepl(tok, b, fixed = TRUE),
        logical(1L)
      ))
    },
    logical(1L)
  )
  unmatched <- tokens[
    !vapply(
      tokens,
      function(tok) {
        any(grepl(tok, bases, fixed = TRUE))
      },
      logical(1L)
    )
  ]
  if (length(unmatched) > 0L) {
    stop(
      "--only token(s) matched no vignette: ",
      paste(unmatched, collapse = ", "),
      ". Available basenames: ",
      paste(bases, collapse = ", "),
      call. = FALSE
    )
  }
  orig_files <- orig_files[keep]
  cat(sprintf(
    "[precompile] --only filter: keeping %d of %d vignette(s)\n",
    length(orig_files),
    length(bases)
  ))
}

cat(sprintf(
  "[precompile] %d vignette source(s) found in %s\n",
  length(orig_files),
  vignettes_dir
))

# Chunk errors are failures, not output.
#
# `knitr::knit()` prints an error into the document and carries on by
# default. Here an error stops the knit of that vignette, unless its chunk
# declares `error = TRUE`.
knitr::opts_chunk$set(error = FALSE)

# .chunk_error_lines(): lines of the knitted page that show an error. Lines
# already in the `.Rmd.orig` are left out, and so is every line of a source
# with a chunk that declares `error = TRUE`.
.chunk_error_lines <- function(baked, source_file) {
  if (!file.exists(baked)) {
    return(character())
  }
  src <- readLines(source_file, warn = FALSE)
  if (any(grepl("error\\s*=\\s*TRUE", src))) {
    return(character())
  }
  out <- readLines(baked, warn = FALSE)
  hits <- out[grepl("^#>\\s*Error|Error in ", out)]
  setdiff(hits, src)
}

# Knit each .Rmd.orig in its own working directory so figure paths
# stay relative to vignettes/.
old_wd <- getwd()
on.exit(setwd(old_wd), add = TRUE)
setwd(vignettes_dir)

n_ok <- 0L
n_fail <- 0L
failures <- character()

for (f in basename(orig_files)) {
  out <- sub("\\.orig$", "", f)
  base <- sub("\\.Rmd\\.orig$", "", f)

  cat(sprintf("[precompile] %s -> %s\n", f, out))

  # Per-vignette fig.path keeps figure files namespaced.
  knitr::opts_chunk$set(fig.path = paste0(base, "-figs/"))

  t0 <- Sys.time()
  result <- tryCatch(
    knitr::knit(input = f, output = out, envir = new.env(), quiet = FALSE),
    error = function(e) {
      cat(sprintf(
        "[precompile] FAILED on %s: %s\n",
        f,
        conditionMessage(e)
      ))
      structure("error", condition_message = conditionMessage(e))
    }
  )
  dt <- Sys.time() - t0

  if (identical(unclass(result), "error")) {
    n_fail <- n_fail + 1L
    failures <- c(failures, f)
    next
  }

  bad <- .chunk_error_lines(out, f)
  if (length(bad) > 0L) {
    n_fail <- n_fail + 1L
    failures <- c(failures, f)
    cat(sprintf(
      "[precompile] FAILED on %s: %d chunk-error line(s) in %s\n",
      f,
      length(bad),
      out
    ))
    for (b in utils::head(bad, 5L)) {
      cat(sprintf("             %s\n", b))
    }
    next
  }

  n_ok <- n_ok + 1L
  # difftime() chooses its own units, so they are set here.
  cat(sprintf(
    "[precompile] OK %s (%.1f s)\n",
    out,
    as.numeric(dt, units = "secs")
  ))
}

cat(sprintf(
  "\n[precompile] done: %d OK, %d FAILED\n",
  n_ok,
  n_fail
))

if (n_fail > 0L) {
  cat("[precompile] failures:\n")
  for (fl in failures) {
    cat(sprintf("  - %s\n", fl))
  }
  quit(status = 1L)
}
