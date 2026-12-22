# Reads the counts test-shard.R wrote (the directory named by COUNTS) after
# every shard has run, and exits 1 unless every installed test file ran in
# exactly one shard and the suite made the number of assertions expected of it.

written <- unlist(lapply(
  list.files(Sys.getenv("COUNTS"), pattern = "^shard-", full.names = TRUE),
  readLines
))
byFile <- as.integer(sub("^.* ", "", written))
names(byFile) <- sub(" .*$", "", written)

fail <- FALSE
complain <- function(...) {
  cat("::error::", ..., "\n", sep = "")
  fail <<- TRUE
}

files <- dir(
  system.file("tinytest", package = "dbarts"),
  pattern = "^test.*[.][rR]$"
)
if (length(files) == 0L || !identical(sort(names(byFile)), sort(files))) {
  complain(
    "the shards ran ",
    length(byFile),
    " test files of the ",
    length(files),
    " installed; not run once: ",
    paste(
      union(
        setdiff(files, names(byFile)),
        names(byFile)[duplicated(names(byFile))]
      ),
      collapse = " "
    )
  )
}

# Total-count floor: guards against a refactor that silently empties whole
# test files (a passing suite of zero assertions looks green). The floor is
# 5200 - ~10% headroom under the suite size - so routine growth does not trip
# it and a file-emptying refactor does.
total <- sum(byFile)
cat(total, "assertions in", length(byFile), "files\n")
if (total < 5200L) {
  complain("tinytest produced only ", total, " results, expected >= 5200")
}

# Per-file floors for the highest-value files, each set at ~60-65% of its
# measured count so routine growth does not trip it but a file-emptying
# regression does. test-simd.R legitimately leaves early with zero assertions
# on a scalar-only host, and such a file is no different here from a broken
# one, so its floor is a documented no-op; real SIMD coverage is the
# NEON-forced arm64 leg in check-standard.yaml, which pins bitwise equality
# rather than a count.
floors <- c(
  "test-capi.R" = 80L,
  "test-simd.R" = 0L,
  "test-bcf-r5-surface.R" = 30L,
  "test-multinomial-surface.R" = 80L,
  "test-argument-surface.R" = 60L,
  "test-bartcore.R" = 160L
)
for (f in names(floors)) {
  n <- if (f %in% names(byFile)) byFile[[f]] else 0L
  if (n < floors[[f]]) {
    complain(f, " produced only ", n, " results, expected >= ", floors[[f]])
  }
}

if (fail) {
  quit(status = 1L, save = "no")
}
