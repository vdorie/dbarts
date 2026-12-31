#!/usr/bin/env Rscript

# Times the work a thread is worth, the 65536 rows of a tree for each in
# threadsFor (src/bartcore/workers.hpp): a chain's recorded sweeps by its number
# of test rows, and predict() by rows and draws, on one thread and on four.
#
# `threads` is the number the rule gave of the four. The share BINDS where four
# threads take longer than one, or where a larger job still on one thread would
# gain. To time another share, change it there, install into another library and
# run this again under that library.
#
# Usage: Rscript benchmarks/R/constant-thread-share.R [quick]
# No baseline, no pass/fail exit status: an informational sweep, run by hand
# when the share is revisited. Run it on a quiet machine.

suppressPackageStartupMessages(library(dbarts))

quick <- "quick" %in% commandArgs(trailingOnly = TRUE)
nTrees <- if (quick) 25L else 75L
nRounds <- if (quick) 2L else 7L
p <- 10L

set.seed(13)
makeX <- function(n) matrix(runif(n * p), n, p)
response <- function(x) {
  10 * sin(pi * x[, 1L] * x[, 2L]) + 10 * x[, 4L] + rnorm(nrow(x))
}

# milliseconds a call of f, the least of the rounds, each of at least 50 ms
timed <- function(f) {
  elapsed <- function(times) {
    start <- Sys.time()
    for (i in seq_len(times)) {
      f()
    }
    as.numeric(Sys.time() - start, units = "secs")
  }
  times <- max(1, ceiling(0.05 / max(elapsed(1L), 1e-6)))
  1000 * min(replicate(nRounds, elapsed(times))) / times
}

show <- function(job, rows, draws, threads, one, four) {
  cat(sprintf(
    "%-10s %8d %6d %8d %10.4f %10.4f %7.3f\n",
    job,
    rows,
    draws,
    threads,
    one,
    four,
    four / one
  ))
}

cat(sprintf(
  "%-10s %8s %6s %8s %10s %10s %7s\n",
  "job",
  "rows",
  "draws",
  "threads",
  "ms_1",
  "ms_4",
  "ratio"
))

nSweeps <- 50L
x <- makeX(1000L)
y <- response(x)
for (nTest in if (quick) {
  c(1000L, 65536L)
} else {
  c(100L, 1000L, 2000L, 5000L, 10000L, 65536L, 1000000L)
}) {
  xTest <- makeX(nTest)
  ms <- sapply(c(1L, 4L), function(n.threads) {
    control <- dbartsControl(
      n.chains = 1L,
      n.threads = n.threads,
      updateState = FALSE,
      seed = 7L
    )
    # the warning says that one chain has more threads than it samples with
    sampler <- suppressWarnings(
      dbarts(x, y, xTest, control = control, n.trees = nTrees)
    )
    invisible(sampler$run(200L, 1L))
    timed(function() sampler$run(0L, nSweeps)) / nSweeps
  })
  threads <- .Call(dbarts:::C_dbarts_bartcore_lastTestFitPartition)$n.workers
  show("test rows", nTest, 1L, threads, ms[1L], ms[2L])
}

for (nDraws in if (quick) 50L else c(1L, 400L)) {
  sampler <- dbarts(
    x,
    y,
    control = dbartsControl(
      n.chains = 4L,
      n.threads = 1L,
      n.samples = nDraws,
      n.burn = 0L,
      keepTrees = TRUE,
      updateState = FALSE,
      seed = 7L
    ),
    n.trees = nTrees
  )
  invisible(sampler$run(200L, nDraws))
  for (nNew in if (quick) c(1L, 1000L) else c(1L, 100L, 1000L, 10000L)) {
    xNew <- makeX(nNew)
    ms <- sapply(c(1L, 4L), function(n.threads) {
      timed(function() sampler$predict(xNew, n.threads = n.threads))
    })
    threads <- .Call(dbarts:::C_dbarts_bartcore_lastPredictPartition)$n.workers
    show("predict", nNew, 4L * nDraws, threads, ms[1L], ms[2L])
  }
}
