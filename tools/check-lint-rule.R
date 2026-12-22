#!/usr/bin/env Rscript

# Two of the package's own lint rules (.lintr) name the files they allow. A
# weakened rule passes lint_package() and the test suite, so this script holds
# both: in a temporary copy of the package it plants code each must flag and
# code each must pass.
#
# slot_access_linter keeps every read and write of a data object's x, y,
# weights, offset, bases and active slots in R/dataAccess.R. It must pass other
# slots, and a sparse matrix's own @x in that file.
#
# reload_linter keeps saveRDS() and save() out of inst/tinytest, whose tests
# reload through reloadOf(). It must pass the files it names, and reading a
# stored fixture.
#
# Usage: Rscript tools/check-lint-rule.R [pkg-root]

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1L) args[1L] else ".")

tmp <- tempfile("lintrule")
dir.create(file.path(tmp, "R"), recursive = TRUE)
dir.create(file.path(tmp, "inst", "tinytest"), recursive = TRUE)
for (f in c("DESCRIPTION", "NAMESPACE", ".lintr")) {
  file.copy(file.path(root, f), file.path(tmp, f))
}
invisible(file.copy(
  list.files(file.path(root, "R"), full.names = TRUE),
  file.path(tmp, "R")
))
testFiles <- c("test-sampler-saveLoad.R", "test-sampler-trees.R")
invisible(file.copy(
  file.path(root, "inst", "tinytest", testFiles),
  file.path(tmp, "inst", "tinytest")
))

flagged <- function(code, file, linter = "slot_access_linter") {
  path <- file.path(tmp, file)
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
    function(l) identical(l$linter, linter),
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
  list("o@x.test", "R/bart.R"),
  list("o@xinfo", "R/bart.R"),
  list("o@basis.levels", "R/bart.R"),
  list("o@x.sparse", "R/bart.R"),
  list("sparse@x", "R/dataAccess.R")
)

failures <- character()
for (code in mustFlag) {
  if (!flagged(code, "R/bart.R")) {
    failures <- c(failures, paste0("not flagged in R/bart.R: ", code))
  }
}
for (case in mustPass) {
  if (flagged(case[[1L]], case[[2L]])) {
    failures <- c(
      failures,
      paste0("flagged in ", case[[2L]], ": ", case[[1L]])
    )
  }
}

ordinaryTest <- "inst/tinytest/test-sampler-trees.R"
mustFlagReload <- c(
  "saveRDS(o, v)",
  "base::saveRDS(o, file = v)",
  "do.call(saveRDS, list(o, v))",
  "save(o, file = v)"
)
mustPassReload <- list(
  list("saveRDS(o, v)", "inst/tinytest/test-sampler-saveLoad.R"),
  list("reloadOf(o)", ordinaryTest),
  list("readRDS(v)", ordinaryTest),
  list("saveRDS(o, v)", "R/bart.R")
)
for (code in mustFlagReload) {
  if (!flagged(code, ordinaryTest, "reload_linter")) {
    failures <- c(failures, paste0("not flagged in ", ordinaryTest, ": ", code))
  }
}
for (case in mustPassReload) {
  if (flagged(case[[1L]], case[[2L]], "reload_linter")) {
    failures <- c(
      failures,
      paste0("flagged in ", case[[2L]], ": ", case[[1L]])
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
  " planted slot accesses and ",
  length(mustFlagReload),
  " planted saves flagged, ",
  length(mustPass) + length(mustPassReload),
  " allowed cases passed)\n",
  sep = ""
)
