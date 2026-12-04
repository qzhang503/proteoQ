#' Package Attach Hook for proteoQ
#'
#' Displays a startup banner summarizing key changes when the package is
#' attached.
#'
#' @param libname Library directory path where the package was loaded.
#' @param pkgname Name of the package.
#'
#' @noRd
.onAttach <- function(libname, pkgname) {
  msg <- paste0(
    "Welcome to proteoQ.\n\n",
    "=============================================================================\n",
    "New features in v2.1.2:\n",
    "[x] In prnSig and pepSig, default from flatten = TRUE to FALSE.\n",
    "    The change has an effect on data scope in assessing pVals.\n",
    # "[x] Discontinued support of non-standard evaluation (NSE)\n",
    "=============================================================================\n"
  )
  packageStartupMessage(msg, appendLF = FALSE)
  invisible(libname)
  invisible(pkgname)
}


