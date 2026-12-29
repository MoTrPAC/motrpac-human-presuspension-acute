# input_cache.R — keep a panel's slow-to-load inputs between runs, and ask
# before loading them again.
#
# For panels whose data step is a large download or a long computation (the
# consortium QC load behind FIG1BC, the 7.7 GB DA tables and the ORA behind
# FIG1DE). The first run builds the inputs and saves them under staging/derived
# (git-ignored). Later runs find that file, say when it was written, and ask
# whether to download again; the default is to use it.
#
# The question is skipped when the answer is already known:
#   <ENV_VAR>=1   always rebuild          <ENV_VAR>=0   always use the cache
# and when there is nobody to ask (no console and nothing on stdin), where the
# default is taken and said so.

#' Ask a yes/no question on the console, in RStudio or under Rscript.
#'
#' An empty answer takes the default. Under Rscript it reads one line of
#' stdin, so `echo y | Rscript ...` answers it; with nothing on stdin it takes
#' the default rather than waiting.
ask_yes_no <- function(question, default = FALSE) {
  hint <- if (default) "[Y/n]" else "[y/N]"
  prompt <- paste(question, hint, "")
  if (interactive()) {
    answer <- readline(prompt)
  } else {
    cat(prompt)
    con <- file("stdin")
    on.exit(close(con))
    answer <- readLines(con, n = 1, warn = FALSE)
    if (length(answer) == 0) {
      cat("\n")
      message("  (no answer on stdin; taking the default: ",
              if (default) "yes" else "no", ")")
      return(default)
    }
    cat(answer, "\n")
  }
  answer <- tolower(trimws(answer))
  if (!nzchar(answer)) return(default)
  startsWith(answer, "y")
}

#' A panel's inputs, from the cache when there is one and the user keeps it.
#'
#' @param path The .rds file to keep them in.
#' @param build A function of no arguments that downloads or computes them.
#' @param version A string recorded with the cache: the data package version
#'   the inputs came from. A cache written under another version is offered
#'   for rebuilding with "yes" as the default.
#' @param label Panel id for messages, e.g. "FIG1DE".
#' @param env_var The variable that answers the question in advance.
#' @param what A few words for what a rebuild does, for the question.
cached_inputs <- function(path, build, version, label, env_var,
                          what = "download and rebuild") {
  setting <- Sys.getenv(env_var, unset = "")
  rebuild <- NA
  if (setting %in% c("1", "true", "TRUE", "yes")) rebuild <- TRUE
  if (setting %in% c("0", "false", "FALSE", "no")) rebuild <- FALSE

  if (file.exists(path)) {
    cached <- readRDS(path)
    # Caches written before this helper existed: FIG1BC saved
    # list(vials, data_version), FIG1DE list(inputs, pkg_version).
    if (is.null(cached$version)) cached$version <- cached$data_version %||% cached$pkg_version
    if (is.null(cached$inputs)) cached$inputs <- cached$vials
    same <- identical(cached$version, version)
    message(sprintf("%s: found cached inputs in %s", label, path))
    message(sprintf("%s:   written %s from data package %s (installed: %s)",
                    label, format(cached$written, "%Y-%m-%d %H:%M"),
                    cached$version, version))
    if (is.na(rebuild)) {
      rebuild <- ask_yes_no(
        sprintf("%s: %s%s?", label, what,
                if (same) "" else " (the cache is from a different package version)"),
        default = !same)
    } else {
      message(sprintf("%s:   %s=%s, so %s", label, env_var, setting,
                      if (rebuild) "rebuilding" else "using the cache"))
    }
    if (!rebuild) {
      message(sprintf("%s: using the cached inputs", label))
      return(cached$inputs)
    }
  } else if (isFALSE(rebuild)) {
    stop(label, ": ", env_var, "=0 asks for the cache, but there is none at ", path,
         call. = FALSE)
  } else {
    message(sprintf("%s: no cached inputs yet; building them (%s)", label, path))
  }

  inputs <- build()
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(inputs = inputs, version = version, written = Sys.time()), path)
  message(sprintf("%s: saved inputs to %s", label, path))
  inputs
}
