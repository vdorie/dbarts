#!/usr/bin/env Rscript

# Mixing gate for the negative-binomial shape r
# (docs/plans/nbinom-log-mean.md, Gates; docs/plans/check-shape-fixes.md).
# negbin-exact.R checks the stationary distribution on one tree and n = 50;
# it cannot see a chain that never leaves where it began. This gate fits the
# default forest at realistic n, with the two chains' shapes SET APART at the
# start, and checks that r moves, that the two chains agree, and that the
# predictive distribution covers fresh counts.
#
# Design: mu = 8 exp(x1), five uniform predictors, default bart() settings
# except n.chains = 2, on three cells: r0 = 0.5 at n = 400, where the counts are
# far from Poisson and r is known to about a tenth, and r0 = 8 at n = 400 and 10
# at n = 500, where its posterior is wide (central 95% from 7 to 12 and 9 to 14
# in the median data set). r0 = 30 is left out on purpose: at these means 30 and
# 50 are hard to tell apart, and the forest absorbs the variance difference.
#
# These widths and the false failures below were measured when r's prior was an
# exponential with rate 0.1. Under its prior now (NBShapePrior) the full gate has
# been run once, and passed.
#
# A chain keeps 2000 draws in quick mode and 4000 in full, not bart()'s 500.
#
# The sampler has no setter for the shape; its stored state carries one per
# chain and setState installs it, so the fit is built with samplerOnly, chain 1
# is set to 0.2 and chain 2 to 50, either side of every cell's r0, and the
# sampler is run. A sampler that does not move r leaves both where they were,
# which fails (i) and (ii), the set [0.2, 50] holding r0.
#
# Pass, per cell and seed:
#   (i)   each chain left its start: under half its draws at its start value;
#   (ii)  the chains agree: split-Rhat on r below 1.05 (undefined, from no
#         spread in any split half, fails). On log r it reads the same;
#   (iii) the pooled central 99.9% set of r contains r0;
#   (iv)  90% predictive coverage of 1000 fresh counts by randomized PIT,
#         u = F(y - 1) + V (F(y) - F(y - 1)) with F the ppd draws' ecdf and V
#         uniform, lies in [0.84, 0.95]. The randomization removes the
#         over-coverage of equal-tailed integer quantiles at small means. The
#         ppd is drawn here from the run's own test log means and shapes, as
#         predict(type = "ppd") draws it;
#   (v)   full only: the pooled central 95% set contains r0 in all but at most
#         2 of the 9 runs. It is read over the runs, not in each: the set can
#         miss the truth on a correct sampler, and does so above it (below).
# quick runs seed 1 of each cell and checks (i) to (iv); full runs seeds 1 to 3
# and adds (v).
#
# False failures, measured on the correct sampler. The coverage of a run is set
# by its data far more than by the engine's stream (sd 0.016 over data sets,
# 0.002 to 0.007 over streams), so its limits are the mean 0.899 of 135 fresh
# data sets plus and minus 3.5 sd, rounded; those lie between 0.853 and 0.940.
# Full mode, the nine pinned data sets on 14 fresh engine streams, 126 runs:
# none failed (i) to (iv), and no stream failed (v) (95% interval for a stream
# 0 to 23%). Largest split-Rhat 1.020, coverage 0.852 to 0.926. The 95% set
# missed r0 on one data set, seed 3 of r0 = 10, in all 14 streams, and on no
# other, so (v) needs two more. Quick mode, 100 fresh streams, 300 runs: none
# failed (0 to 3.6% a stream), largest split-Rhat 1.029.
#
# On data sets that are not pinned (iii) does fail a correct sampler: 2 of 45 at
# r0 = 8. The forest takes up part of the dispersion, so r reads high: the 95%
# set lay above r0 in 3, 8 and 7 of the 45 data sets a cell and below it in none.
# The sampler before this one, whose r was one of 13 whole numbers, gives the
# same posterior of r under its prior on 8 of these data sets, to 1% in the mean.
# So a new seed or cell is measured before it is pinned.
#
# What it catches, measured with the shape draw mutated in a build of its own,
# over 12 engine streams in quick mode and 4 in full:
#   - a shape that never moves: quick 12 of 12, by (i) and (ii), and by (iv) on
#     the two larger r0;
#   - a move applied one sweep in 100: quick 11 of 12, full 4 of 4, by split-Rhat;
#   - one sweep in 20: quick 0 of 12 (split-Rhat up to 1.045), full 0 of 4;
#   - every draw 20% too large: quick 0 of 12, full 4 of 4, by (iii),
#     (iv) and (v);
#   - every draw 10% too large: quick 0 of 12, full 4 of 4, by (v).
# So quick mode sees a shape that does not move or hardly does, and full mode a
# shift of a tenth or more upward as well.
# negbin-exact.R holds the stationary distribution at n = 50.
#
# A failure is a finding.
#
# Usage: Rscript negbin-mixing.R [quick]

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args

seeds <- if (quick) 1L else 1:3
cells <- list(
  list(r0 = 0.5, n = 400L),
  list(r0 = 8, n = 400L),
  list(r0 = 10, n = 500L)
)
# the shape each chain is set to before the run, either side of every cell's
startShapes <- c(0.2, 50)
numPredictors <- 5L
numTest <- 1000L
numSamples <- if (quick) 2000L else 4000L
rhatMax <- 1.05
coverageLow <- 0.84
coverageHigh <- 0.95
set95Misses <- 2L

simulate <- function(n, r0) {
  x <- matrix(runif(n * numPredictors), n, numPredictors)
  colnames(x) <- paste0("x", seq_len(numPredictors))
  mu <- 8 * exp(x[, 1L])
  list(x = x, y = rnbinom(n, size = r0, mu = mu))
}

# split-Rhat (BDA3) over the chains' halves; draws is samples x chains. NA when
# no half varies: the agreement of chains with no spread cannot be measured.
splitRhat <- function(draws) {
  half <- nrow(draws) %/% 2L
  halves <- cbind(draws[seq_len(half), ], draws[half + seq_len(half), ])
  within <- mean(apply(halves, 2L, var))
  if (within == 0) {
    return(NA_real_)
  }
  between <- half * var(colMeans(halves))
  sqrt(((half - 1) / half * within + between / half) / within)
}

# randomized PIT of each fresh count against its ppd draws (draws x rows)
randomizedPit <- function(ppd, y) {
  below <- colMeans(ppd < rep(y, each = nrow(ppd)))
  atOrBelow <- colMeans(ppd <= rep(y, each = nrow(ppd)))
  below + runif(length(y)) * (atOrBelow - below)
}

# one posterior-predictive count per kept draw and fresh row, drawn at the
# draw's own shape; test is rows x draws x chains of log means, shape is
# draws x chains. Returns (draws * chains) x rows.
posteriorPredictive <- function(test, shape) {
  do.call(
    rbind,
    lapply(seq_len(ncol(shape)), function(chain) {
      mu <- exp(t(test[,, chain]))
      matrix(
        rnbinom(
          length(mu),
          size = rep(shape[, chain], times = ncol(mu)),
          mu = mu
        ),
        nrow(mu)
      )
    })
  )
}

# one fit; returns the numbers the checks read. engineSeed seeds the sampler,
# seed the data.
runCell <- function(cell, seed, engineSeed = seed) {
  set.seed(seed)
  train <- simulate(cell$n, cell$r0)
  test <- simulate(numTest, cell$r0)
  sampler <- suppressMessages(bart(
    train$x,
    train$y,
    test = test$x,
    family = "nbinom",
    n.chains = 2L,
    seed = engineSeed,
    verbose = FALSE,
    samplerOnly = TRUE
  ))
  state <- sampler$state
  for (chain in seq_along(startShapes)) {
    state[[chain]]$shape <- startShapes[chain]
  }
  if (!isTRUE(sampler$setState(state))) {
    stop("the state with the shapes set apart was not installed")
  }
  if (!identical(as.numeric(sampler$getShape()), startShapes)) {
    stop("the chains' shapes were not set apart")
  }
  run <- sampler$run(sampler$control@n.burn, numSamples)
  r <- matrix(run$shape, ncol = 2L)
  u <- randomizedPit(posteriorPredictive(run$test, r), test$y)
  list(
    cell = cell,
    seed = seed,
    atStart = vapply(
      seq_along(startShapes),
      function(chain) mean(r[, chain] == startShapes[chain]),
      0
    ),
    rhat = splitRhat(r),
    wide = quantile(as.vector(r), c(0.0005, 0.9995), names = FALSE, type = 1L),
    set95 = quantile(as.vector(r), c(0.025, 0.975), names = FALSE, type = 1L),
    coverage = mean(u >= 0.05 & u <= 0.95),
    byChain = apply(r, 2L, quantile, c(0.025, 0.5, 0.975), names = FALSE)
  )
}

# the per-run checks; set95 is read in aggregate, not here
judge <- function(res) {
  c(
    moved = all(res$atStart < 0.5),
    rhat = !is.na(res$rhat) && res$rhat < rhatMax,
    wide = res$wide[1L] <= res$cell$r0 && res$cell$r0 <= res$wide[2L],
    coverage = res$coverage >= coverageLow && res$coverage <= coverageHigh
  )
}

report <- function(res, pass) {
  cat(sprintf(
    "r0 = %g, n = %d, seed %d, chains set to %s\n  r by chain, median and central 95%%: %s\n",
    res$cell$r0,
    res$cell$n,
    res$seed,
    paste(startShapes, collapse = "/"),
    paste(
      sprintf(
        "%.3g (%.3g, %.3g)",
        res$byChain[2L, ],
        res$byChain[1L, ],
        res$byChain[3L, ]
      ),
      collapse = " | "
    )
  ))
  flag <- function(name) if (pass[[name]]) "" else " <- FAIL"
  cat(sprintf(
    "  at start %s%s; split-Rhat %s%s; 99.9%% set [%.3g, %.3g]%s; 95%% set [%.3g, %.3g]; coverage %.3f%s\n",
    paste(sprintf("%.2f", res$atStart), collapse = "/"),
    flag("moved"),
    if (is.na(res$rhat)) "undefined (no spread)" else sprintf("%.3f", res$rhat),
    flag("rhat"),
    res$wide[1L],
    res$wide[2L],
    flag("wide"),
    res$set95[1L],
    res$set95[2L],
    res$coverage,
    flag("coverage")
  ))
}

if (sys.nframe() == 0L) {
  cat("Negative-binomial mixing gate (default forest, two chains set apart):\n")
  runs <- unlist(
    lapply(cells, function(cell) {
      lapply(seeds, function(seed) runCell(cell, seed))
    }),
    recursive = FALSE
  )
  passes <- lapply(runs, judge)
  for (i in seq_along(runs)) {
    report(runs[[i]], passes[[i]])
  }
  ok <- all(vapply(passes, all, TRUE))
  if (!quick) {
    held <- vapply(
      runs,
      function(res) {
        res$set95[1L] <= res$cell$r0 && res$cell$r0 <= res$set95[2L]
      },
      TRUE
    )
    cat(sprintf(
      "95%% set holds r0 in %d of %d runs (at least %d needed)\n",
      sum(held),
      length(held),
      length(held) - set95Misses
    ))
    ok <- ok && sum(!held) <= set95Misses
  }
  if (!ok) {
    quit(status = 1L)
  }
  cat(
    "\nOK: the shape moves and the chains agree on it, and the predictive ",
    "distribution covers fresh counts\n",
    sep = ""
  )
}
