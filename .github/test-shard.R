# Runs one shard of the installed package's test files in this process, whole
# files start to end: every SHARDS-th file from the SHARD-th on, so the shards
# together cover the files once.
#
# Settings, from the environment: SHARD and SHARDS; LIST, a file naming the
# test files to take, which must all be installed (unset or empty, every
# installed one); COUNTS, a directory that gets a file naming each test file of
# the shard with its number of assertions, written only when the run reached its
# end, for check-test-counts.R.
#
# Exits 1 when an assertion fails, a file stops, or the shard holds no
# assertion.

shard <- as.integer(Sys.getenv("SHARD"))
shards <- as.integer(Sys.getenv("SHARDS"))
stopifnot(shard >= 1L, shard <= shards)

files <- dir(
  system.file("tinytest", package = "dbarts"),
  pattern = "^test.*[.][rR]$"
)
if (nzchar(Sys.getenv("LIST"))) {
  listed <- trimws(sub("#.*$", "", readLines(Sys.getenv("LIST"))))
  listed <- listed[nzchar(listed)]
  absent <- setdiff(listed, files)
  if (length(absent) > 0L || length(listed) == 0L) {
    cat("listed test files not installed:", absent, "\n")
    quit(status = 1L, save = "no")
  }
  files <- listed
}
files <- files[(seq_along(files) - 1L) %% shards == shard - 1L]
if (length(files) == 0L) {
  cat("no test file in shard", shard, "of", shards, "\n")
  quit(status = 1L, save = "no")
}
cat("shard", shard, "of", shards, "runs", length(files), "files:\n")
cat(files, sep = "\n")

res <- tinytest::test_package(
  "dbarts",
  pattern = paste0(
    "^(",
    paste(gsub(".", "[.]", files, fixed = TRUE), collapse = "|"),
    ")$"
  )
)
print(res)

# a file that leaves early has no result, so it counts 0 here
if (nzchar(Sys.getenv("COUNTS"))) {
  from <- vapply(res, function(t) attr(t, "file"), character(1))
  counts <- vapply(files, function(f) sum(from == f), integer(1))
  writeLines(
    paste(files, counts),
    file.path(Sys.getenv("COUNTS"), paste0("shard-", shard))
  )
}

ok <- vapply(res, function(t) isTRUE(as.logical(t)[1L]), logical(1))
if (length(ok) == 0L || !all(ok)) {
  quit(status = 1L, save = "no")
}
