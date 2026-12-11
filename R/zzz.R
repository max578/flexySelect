# Package load hooks.

# The version of flexyBayes's extension API this package is written for.
.FS_EXTENSION_API <- 1L

.onLoad <- function(libname, pkgname) {
  .fs_check_extension_api(
    tryCatch(
      flexyBayes::fb_extension_api(),
      error = function(e) NA_integer_
    )
  )
  .populate_refusal_registry_flexyselect()
  S7::methods_register()
}

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    pkgname, " ", utils::packageVersion(pkgname), "\n",
    "  Development release: all exports are experimental, and it is not on CRAN. ",
    "See system.file(\"KNOWN_ISSUES.md\", package = \"flexySelect\")."
  )
}

# S7 (>= 1.0.0) leaves a placeholder under the name of each external generic
# given a method here; it is removed once every method is recorded.
S7::S7_on_build()

# .fs_check_extension_api() --- refuse to load against an extension API this
# package was not written for.
.fs_check_extension_api <- function(api) {
  if (identical(api, .FS_EXTENSION_API)) {
    return(invisible(TRUE))
  }
  stop(errorCondition(
    paste0(
      "flexySelect ", utils::packageVersion("flexySelect"), " needs version ",
      .FS_EXTENSION_API, " of flexyBayes's extension API, and the installed ",
      "flexyBayes ", utils::packageVersion("flexyBayes"), " provides ",
      if (is.na(api)) "none" else paste0("version ", api),
      ". Install the flexyBayes release this flexySelect was built for."
    ),
    class = "flexyselect_extension_api_mismatch",
    call = NULL
  ))
}
