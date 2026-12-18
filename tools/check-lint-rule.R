#!/usr/bin/env Rscript

# The package's slot_access_linter (.lintr) keeps every read and write of a
# data object's x, y, weights, offset, bases and active slots in
# R/dataAccess.R. A weakened rule passes lint_package() and the test suite, so
# this script holds it: in a temporary copy of the package it plants reads and
# writes of those slots in R/bart.R and asserts each is flagged, then plants
# the cases the rule must pass (other slots, and a sparse matrix's own @x in
# R/dataAccess.R) and asserts none is.
#
# Usage: Rscript tools/check-lint-rule.R [pkg-root]

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1L) args[1L] else ".")

tmp <- tempfile("lintrule")
dir.create(file.path(tmp, "R"), recursive = TRUE)
for (f in c("DESCRIPTION", "NAMESPACE", ".lintr")) {
  file.copy(file.path(root, f), file.path(tmp, f))
}
invisible(file.copy(
  list.files(file.path(root, "R"), full.names = TRUE),
  file.path(tmp, "R")
))

flagged <- function(code, file) {
  path <- file.path(tmp, "R", file)
  original <- readLines(path)
  on.exit(writeLines(original, path))
  writeLines(
    c(
      original,
      "",
      "plantedFn <- function(o, fit, d, obj, v, sparse, data) {",
      code,
      "}"
    ),
    path
  )
  hits <- Filter(
    function(l) identical(l$linter, "slot_access_linter"),
    lintr::lint(path)
  )
  length(hits) > 0L
}

mustFlag <- c(
  "o@x",
  "fit$data@y",
  "d@weights",
  "obj@offset",
  "o@offset <- v",
  "data@x <- v",
  "fit$data@bases",
  "d@active",
  "data@bases <- v",
  "o@active <- v"
)
mustPass <- list(
  list("o@x.test", "bart.R"),
  list("o@xinfo", "bart.R"),
  list("o@basis.levels", "bart.R"),
  list("o@x.sparse", "bart.R"),
  list("sparse@x", "dataAccess.R")
)

failures <- character()
for (code in mustFlag) {
  if (!flagged(code, "bart.R")) {
    failures <- c(failures, paste0("not flagged in R/bart.R: ", code))
  }
}
for (case in mustPass) {
  if (flagged(case[[1L]], case[[2L]])) {
    failures <- c(
      failures,
      paste0("flagged in R/", case[[2L]], ": ", case[[1L]])
    )
  }
}

if (length(failures) > 0L) {
  cat(paste0("FAIL: ", failures, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "check-lint-rule: OK (",
  length(mustFlag),
  " planted slot accesses flagged, ",
  length(mustPass),
  " allowed ones passed)\n",
  sep = ""
)
