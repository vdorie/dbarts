if (requireNamespace("tinytest", quietly = TRUE)) {
  testPackage <- tinytest::test_package
  if (nzchar(Sys.getenv("CI", ""))) {
    # The same run, which also prints each file's seconds, slowest first. They
    # come before any failure, since R CMD check shows a failing run's last
    # lines only.
    timed <- new.env(parent = asNamespace("tinytest"))
    timed$seconds <- numeric()
    timed$run_test_file <- function(file, ...) {
      start <- proc.time()[["elapsed"]]
      result <- tinytest::run_test_file(file, ...)
      timed$seconds[[file]] <- proc.time()[["elapsed"]] - start
      result
    }
    runDirectory <- tinytest::run_test_dir
    environment(runDirectory) <- timed
    timed$run_test_dir <- function(...) {
      result <- runDirectory(...)
      seconds <- sort(timed$seconds, decreasing = TRUE)
      cat("seconds per test file:\n")
      cat(sprintf("%7.1f  %s\n", seconds, names(seconds)), sep = "")
      result
    }
    environment(testPackage) <- timed
  }
  testPackage("dbarts")
} else if (nzchar(Sys.getenv("CI", ""))) {
  stop("'tinytest' is not available: install it to run the test suite under CI")
} else {
  cat("package 'tinytest' not available; cannot run unit tests\n")
}
