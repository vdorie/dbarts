#!/usr/bin/env Rscript

# Study A5 of study firming: the swap move dropped from the default tree-move
# mixture, against 0.9-34's mixture. The design, the readings and the sizing
# are fixed in docs/plans/study-firming.md (Common to every study, A5,
# Sizing); this file runs the five components and summarizes them, and
# decides nothing.
#
# ARMS. Both on one library in shipped mode; an arm is a user-level setting,
# never a build. "shipped" is bart() as a user calls it, with no control;
# "old" passes dbartsControl(proposal.probs = ) with 0.9-34's mixture,
# birth_death 0.5, swap 0.1, change 0.4, birth 0.5. A job runs both arms of
# one replication on one data seed and one sampler seed, so every contrast is
# paired. The check action confirms that a control naming the shipped mixture
# draws as no control does, so the arms differ only in the mixture.
#
# COMPONENTS (cells are named <design> or <dataset>-<n>):
#   C1  the landed study's five designs at the defaults: friedman1,
#       friedman025, deep, sparse, probit
#   C2  Tan et al.'s six datasets at n 500 and 1000 at the defaults
#   C3  Tan's settings (200 trees, 8 chains, 1000 burn-in, 10000 kept) on
#       satellite-500, houses-500 and piecewiseLinear-500
#   C4  C1's designs, on C1's data, at 200 trees
#   C5  recovery after a response swap, the large shift at sigma 1 and 0.25
#   C6  one-tree and ten-tree forests on C1's friedman1 data, at the
#       defaults otherwise (queue rev, with the probit cells to 25)
#
# RUN DIRECTORY. SFA5_RUN holds data/ (the PMLB files, by fetch), fits/ (one
# rds per job), queue-<look>.txt and every summary. SFA5_SIZE=smoke shrinks
# every size for a laptop smoke and writes under SFA5_RUN/smoke instead.
#
# Usage (each action one process):
#   Rscript study-firming-a5.R fetch
#   Rscript study-firming-a5.R check
#   Rscript study-firming-a5.R queue <look or rev>
#   Rscript study-firming-a5.R job <component> <cell> <replication>
#   Rscript study-firming-a5.R summarize
#
# TEST ROWS. A fit's cost grows with its test rows, which it predicts at every
# kept draw: Tan's held-out sets (11664 rows for breastTumor, 10000 for the
# synthetic designs) cost about six times the rest of C2. Every test set is
# capped at 2000 rows, the first of its random order, the study's own choice;
# the training rows are still drawn from outside Tan's whole held-out set.

suppressPackageStartupMessages(library(dbarts))

## ---------------------------------------------------------------- settings

runRoot <- Sys.getenv("SFA5_RUN")
if (!nzchar(runRoot)) {
  stop("SFA5_RUN must name the run directory")
}
size <- Sys.getenv("SFA5_SIZE", "full")
if (!(size %in% c("full", "smoke"))) {
  stop("SFA5_SIZE must be full or smoke")
}
runDir <- if (size == "smoke") file.path(runRoot, "smoke") else runRoot
dataDir <- file.path(runRoot, "data")

if (dbarts:::buildInfo()$mode != "shipped") {
  stop("study A5 runs on a library in shipped mode")
}

shippedMixture <- c(
  birth_death = 0.6,
  swap = 0,
  change = 0.4,
  perturb = 0,
  rule_gibbs = 0,
  birth = 0.5
)
oldMixture <- c(birth_death = 0.5, swap = 0.1, change = 0.4, birth = 0.5)
if (!isTRUE(all.equal(dbartsControl()@proposal.probs, shippedMixture))) {
  stop("the library's default mixture is not the one this study compares")
}
armNames <- c("shipped", "old")

# nKeep is the sweeps after burn-in per chain (n.samples), thin keeps every
# thin-th of them.
settings <- if (size == "full") {
  list(
    default = list(nTrees = 75L, nChains = 4L, nBurn = 500L, nKeep = 500L),
    deep = list(nTrees = 200L, nChains = 4L, nBurn = 500L, nKeep = 500L),
    tan = list(
      nTrees = 200L,
      nChains = 8L,
      nBurn = 1000L,
      nKeep = 10000L,
      thin = 10L
    ),
    recovery = list(
      nTrees = 200L,
      nBurn = 1000L,
      post = 400L,
      window = 10L,
      targetFrom = 300L,
      essFrom = 200L,
      at = c(10L, 50L, 100L, 400L)
    ),
    nCap = Inf,
    testCap = 2000L,
    reps = c(C1 = 25L, C2 = 25L, C3 = 10L, C4 = 25L, C5 = 25L, C6 = 13L),
    firstLook = c(C1 = 13L, C2 = 13L, C3 = 5L, C4 = 13L, C5 = 13L, C6 = 13L)
  )
} else {
  list(
    default = list(nTrees = 10L, nChains = 2L, nBurn = 20L, nKeep = 30L),
    deep = list(nTrees = 20L, nChains = 2L, nBurn = 20L, nKeep = 30L),
    tan = list(
      nTrees = 20L,
      nChains = 3L,
      nBurn = 20L,
      nKeep = 200L,
      thin = 10L
    ),
    recovery = list(
      nTrees = 20L,
      nBurn = 50L,
      post = 40L,
      window = 4L,
      targetFrom = 30L,
      essFrom = 20L,
      at = c(4L, 10L, 20L, 40L)
    ),
    nCap = 120L,
    testCap = 200L,
    reps = c(C1 = 2L, C2 = 2L, C3 = 2L, C4 = 2L, C5 = 2L, C6 = 2L),
    firstLook = c(C1 = 1L, C2 = 1L, C3 = 1L, C4 = 1L, C5 = 1L, C6 = 1L)
  )
}

# The plan's sizing table, core-hours on the box.
plannedCost <- rbind(
  C1 = c(expected = 0.30, atMost = 0.45),
  C2 = c(expected = 0.69, atMost = 1.04),
  C3 = c(expected = 0.89, atMost = 1.34),
  C4 = c(expected = 0.55, atMost = 0.83),
  C5 = c(expected = 0.09, atMost = 0.14),
  C6 = c(expected = 0.05, atMost = 0.08)
)
# Targets for a paired difference's half-width, the project's own (Sizing):
# coverage within 0.02 in C1, C2 and C4; C5's recovery sweeps within 20
# percent of their mean; C3 has none and reports R-hat.
coverageTarget <- 0.02
recoveryTarget <- 0.20

designs <- c("friedman1", "friedman025", "deep", "sparse", "probit")
tanDatasets <- c(
  "breastTumor",
  "echoMonths",
  "satellite",
  "houses",
  "lowDimSmooth",
  "piecewiseLinear"
)
cells <- list(
  C1 = designs,
  C2 = paste0(rep(tanDatasets, each = 2L), "-", c(500L, 1000L)),
  C3 = c("satellite-500", "houses-500", "piecewiseLinear-500"),
  C4 = designs,
  C5 = c("large-1", "large-0.25"),
  # small forests on C1's Friedman sd 1 data, at the defaults otherwise
  C6 = c("trees-1", "trees-10")
)

pmlb <- data.frame(
  name = c("breastTumor", "echoMonths", "satellite", "houses"),
  file = c(
    "1201_BNG_breastTumor",
    "1199_BNG_echoMonths",
    "294_satellite_image",
    "537_houses"
  ),
  md5 = c(
    "179a351e02de29c55633f3ab502b7994",
    "9d612a22fb4cd92576ccc319ba8af2f1",
    "6efc6c9c4b82ad19b235f4388d091bf8",
    "f29e2aa274b59543a22ca91300dbb711"
  ),
  stringsAsFactors = FALSE
)

## ------------------------------------------------------------------- seeds

# Data seeds key on the component and cell (C4 on C1's, so it fits C1's
# data), sampler seeds on the replication, both shared by the two arms. Test
# sets are drawn once per design or dataset and shared by every component.
allNames <- c(designs, tanDatasets, "large")
testSeed <- function(name) 9000L + match(name, allNames)
dataSeed <- function(component, cell, rep) {
  key <- if (component == "C4") "C1" else component
  as.integer(
    100000L *
      match(key, names(cells)) +
      1000L * match(cell, cells[[component]]) +
      rep
  )
}

## -------------------------------------------------------------------- data

friedman <- function(x) {
  10 *
    sin(pi * x[, 1L] * x[, 2L]) +
    20 * (x[, 3L] - 0.5)^2 +
    10 * x[, 4L] +
    5 * x[, 5L]
}

# Population moments from one fixed draw, so no data seed depends on them.
withSeed <- function(seed, expr) {
  old <- if (exists(".Random.seed", globalenv())) {
    get(".Random.seed", globalenv())
  }
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  expr
}
friedmanMoments <- withSeed(1L, {
  f <- friedman(matrix(runif(1e6 * 5), ncol = 5L))
  c(mean = mean(f), sd = sd(f))
})

tanG <- function(x) 2 / (1 + exp(-12 * (x - 0.5)))
equicorrelated <- function(n, p) {
  sigma <- matrix(0.01, p, p)
  diag(sigma) <- 1
  matrix(rnorm(n * p), n, p) %*% chol(sigma)
}
# Signal to noise 3 read as the ratio of variances, the study's own reading.
lowDimSmoothSigma <- withSeed(2L, {
  x <- equicorrelated(5e5, 10L)
  sqrt(var(tanG(x[, 1L]) * tanG(x[, 2L])) / 3)
})
# One coefficient draw for every replication, as Tan's (14) states; rows are
# the lower, middle and upper pieces.
piecewiseBeta <- withSeed(3L, matrix(runif(60L, -15, 15), 3L, 20L))

# The training rows and the test rows of a synthetic design; f is the mean,
# the latent index under probit.
syntheticDraw <- function(name, n) {
  if (name %in% designs) {
    p <- if (name == "sparse") 100L else 10L
    x <- matrix(runif(n * p), n, p)
    f <- switch(
      name,
      friedman1 = ,
      friedman025 = ,
      sparse = friedman(x),
      deep = 10 *
        (x[, 1L] > 0.5) *
        (x[, 2L] > 0.5) *
        (x[, 3L] > 0.5) +
        5 * x[, 4L],
      probit = (friedman(x) - friedmanMoments[["mean"]]) /
        friedmanMoments[["sd"]]
    )
    if (name == "probit") {
      return(list(x = x, f = f, y = as.numeric(runif(n) < pnorm(f))))
    }
    sigma <- if (name == "friedman025") 0.25 else 1
    return(list(x = x, f = f, y = f + rnorm(n, 0, sigma)))
  }
  if (name == "lowDimSmooth") {
    x <- equicorrelated(n, 10L)
    f <- tanG(x[, 1L]) * tanG(x[, 2L])
    return(list(x = x, f = f, y = f + rnorm(n, 0, lowDimSmoothSigma)))
  }
  # piecewiseLinear: a Gaussian copula on 20 predictors. Tan's thresholds of
  # -0.4 and 0.4 are applied to the 20th predictor's normal score, before the
  # copula maps it into (0, 1), so that all three pieces occur (the study's
  # own reading; on the copula scale only two would).
  z <- equicorrelated(n, 20L)
  x <- pnorm(z)
  piece <- 1L + (z[, 20L] >= -0.4) + (z[, 20L] >= 0.4)
  columns <- list(1:5, 6:10, 11:15)
  f <- numeric(n)
  for (k in 1:3) {
    rows <- piece == k
    cols <- columns[[k]]
    f[rows] <- x[rows, cols, drop = FALSE] %*% piecewiseBeta[k, cols]
  }
  list(x = x, f = f, y = f + rnorm(n))
}

designSize <- function(name) {
  if (name == "sparse") 1000L else 2000L
}

readPmlb <- function(name) {
  row <- pmlb[pmlb$name == name, ]
  path <- file.path(dataDir, paste0(row$file, ".tsv.gz"))
  if (!file.exists(path)) {
    stop("run fetch first: ", path, " is missing")
  }
  if (unname(tools::md5sum(path)) != row$md5) {
    stop(path, " does not match the copy the study was built on")
  }
  d <- utils::read.delim(path)
  list(x = as.matrix(d[, names(d) != "target"]), y = d$target)
}

capRows <- function(d, cap) {
  if (nrow(d$xTest) <= cap) {
    return(d)
  }
  keep <- seq_len(cap)
  d$xTest <- d$xTest[keep, , drop = FALSE]
  d$yTest <- d$yTest[keep]
  if (!is.null(d$fTest)) {
    d$fTest <- d$fTest[keep]
  }
  d
}

# One replication's data: training rows, test rows, and for a synthetic
# design the true f at the test rows. Real datasets hold out a fixed 10
# percent and subsample the training rows from the rest; synthetic test sets
# are 10000 rows for Tan's designs and 1000 for the landed study's; then each
# is capped (TEST ROWS, above).
cellData <- function(component, cell, rep) {
  parts <- strsplit(cell, "-", fixed = TRUE)[[1L]]
  name <- parts[[1L]]
  n <- if (length(parts) == 2L) as.integer(parts[[2L]]) else designSize(name)
  n <- as.integer(min(n, settings$nCap))
  seed <- dataSeed(component, cell, rep)
  if (name %in% pmlb$name) {
    full <- readPmlb(name)
    nAll <- length(full$y)
    test <- withSeed(testSeed(name), sample.int(nAll, round(nAll / 10)))
    pool <- setdiff(seq_len(nAll), test)
    train <- withSeed(seed, pool[sample.int(length(pool), n)])
    d <- list(
      x = full$x[train, , drop = FALSE],
      y = full$y[train],
      xTest = full$x[test, , drop = FALSE],
      yTest = full$y[test],
      fTest = NULL,
      kind = "real"
    )
  } else {
    nTest <- if (name %in% designs) 1000L else 10000L
    testSet <- withSeed(testSeed(name), syntheticDraw(name, nTest))
    trainSet <- withSeed(seed, syntheticDraw(name, n))
    d <- list(
      x = trainSet$x,
      y = trainSet$y,
      xTest = testSet$x,
      yTest = testSet$y,
      fTest = testSet$f,
      kind = if (name == "probit") "binary" else "synthetic"
    )
  }
  d$seed <- seed
  capRows(d, settings$testCap)
}

## ---------------------------------------------------------------- readings

essRowsOf <- function(nTest) unique(round(seq(1, nTest, length.out = 25L)))

# Tan et al.'s L.1 R-hat in its classical form: sqrt(V / W), V = (n - 1) / n
# W + B / n, B = n / (m - 1) sum (zbar_j - zbar)^2, over draws x chains.
rhatTan <- function(trace) {
  n <- nrow(trace)
  means <- colMeans(trace)
  w <- mean(apply(trace, 2L, var))
  b <- n * var(means)
  sqrt(((n - 1) / n * w + b / n) / w)
}

intervalBounds <- function(draws, sigma, noiseSeed) {
  nRows <- ncol(draws)
  chunks <- split(seq_len(nRows), ceiling(seq_len(nRows) / 500L))
  f <- matrix(NA_real_, 2L, nRows)
  y <- if (!is.null(sigma)) matrix(NA_real_, 2L, nRows)
  probs <- c(0.025, 0.975)
  for (i in seq_along(chunks)) {
    cols <- chunks[[i]]
    block <- draws[, cols, drop = FALSE]
    f[, cols] <- apply(block, 2L, quantile, probs, names = FALSE)
    if (!is.null(sigma)) {
      # one standard normal per draw and row, the same for both arms
      z <- withSeed(noiseSeed + i, rnorm(length(block)))
      y[, cols] <- apply(block + z * sigma, 2L, quantile, probs, names = FALSE)
    }
  }
  list(f = f, y = y)
}

# A fit reduced to what is scored: the posterior mean at the test rows,
# draws pooled for the intervals with their sigmas, the
# draw-by-draw test RMSE (Tan's (130)) per chain against y and against f,
# the draws at 25 test rows and sigma per chain, and the seconds.
scoreFit <- function(red, d) {
  out <- list(seconds = red$seconds)
  bounds <- intervalBounds(red$qDraws, red$qSigma, d$seed * 10L)
  if (!is.null(d$fTest)) {
    out$rmse.f <- sqrt(mean((red$mean - d$fTest)^2))
    out$cover.f <- mean(bounds$f[1L, ] <= d$fTest & d$fTest <= bounds$f[2L, ])
    out$width.f <- mean(bounds$f[2L, ] - bounds$f[1L, ])
    out$bias.f <- mean(red$mean - d$fTest)
  }
  if (d$kind != "binary") {
    out$rmse.y <- sqrt(mean((red$mean - d$yTest)^2))
    out$cover.y <- mean(bounds$y[1L, ] <= d$yTest & d$yTest <= bounds$y[2L, ])
    out$width.y <- mean(bounds$y[2L, ] - bounds$y[1L, ])
    out$bias.y <- mean(red$mean - d$yTest)
  }
  # Tan's readings: against y on real data, f on synthetic (L.1).
  primary <- if (d$kind == "real") "y" else "f"
  out$rmse <- out[[paste0("rmse.", primary)]]
  out$cover <- out[[paste0("cover.", primary)]]
  out$width <- out[[paste0("width.", primary)]]
  # Tan's (130) is against y; a binary y is not on f's scale, so the probit
  # design's trace is against f.
  trace <- if (d$kind == "binary") red$traceF else red$traceY
  out$rhat.tan <- rhatTan(trace)
  out$rhat.rank <- posterior::rhat(trace)
  if (!is.null(red$traceF)) {
    out$rhat.tan.f <- rhatTan(red$traceF)
    out$rhat.rank.f <- posterior::rhat(red$traceF)
  }
  essF <- apply(red$essDraws, 3L, posterior::ess_bulk)
  out$ess.f <- median(essF)
  out$ess.f.basic <- median(apply(red$essDraws, 3L, posterior::ess_basic))
  out$ess.f.per.s <- out$ess.f / red$seconds
  if (!is.null(red$sigma)) {
    out$ess.sigma <- posterior::ess_bulk(red$sigma)
    out$ess.sigma.basic <- posterior::ess_basic(red$sigma)
    out$ess.sigma.per.s <- out$ess.sigma / red$seconds
  }
  list(
    readings = unlist(out),
    # the posterior mean's signed error at each test row, against f where
    # the design has one
    error = red$mean - if (!is.null(d$fTest)) d$fTest else d$yTest,
    trace = trace,
    traceF = red$traceF,
    sigma = red$sigma,
    essF = essF
  )
}

armControl <- function(arm) {
  if (arm == "old") list(control = dbartsControl(proposal.probs = oldMixture))
}

fitOnce <- function(d, arm, s, nChains, seed) {
  args <- c(
    list(
      d$x,
      d$y,
      test = d$xTest,
      n.trees = s$nTrees,
      n.chains = nChains,
      n.burn = s$nBurn,
      n.samples = s$nKeep,
      n.thin = if (is.null(s$thin)) 1L else s$thin,
      n.threads = 1L,
      seed = seed,
      combineChains = FALSE,
      keepTrainingFits = FALSE,
      verbose = FALSE
    ),
    armControl(arm)
  )
  seconds <- system.time(
    fit <- suppressMessages(do.call(bart, args))
  )[["elapsed"]]
  # draws as chains x draws x rows, sigma as draws x chains
  draws <- fit$yhat.test
  if (length(dim(draws)) == 2L) {
    dim(draws) <- c(1L, dim(draws))
  }
  sigma <- fit$sigma
  if (!is.null(sigma)) {
    sigma <- matrix(t(sigma), ncol = nChains)
  }
  list(draws = draws, sigma = sigma, seconds = seconds)
}

traceOf <- function(draws, truth) {
  # draws: chains x draws x rows; the RMSE of each draw, as draws x chains
  apply(draws, 1L, function(chain) sqrt(rowMeans(sweep(chain, 2L, truth)^2)))
}

# One bart() call: C1, C2 and C4 at the defaults; C3 at Tan's 8 chains of
# 1000 burn-in and 10000 sweeps, keeping every 10th sweep (the study's own: a
# fit predicts its test rows at every kept draw, which at all 10000 costs
# about 4.7 times as much and holds 0.8 GB a chain).
runDefault <- function(d, arm, s, seed) {
  fit <- fitOnce(d, arm, s, s$nChains, seed)
  nTest <- dim(fit$draws)[3L]
  qDraws <- matrix(aperm(fit$draws, c(2L, 1L, 3L)), ncol = nTest)
  red <- list(
    mean = colMeans(qDraws),
    qDraws = qDraws,
    qSigma = if (!is.null(fit$sigma)) as.vector(fit$sigma),
    traceY = if (d$kind != "binary") traceOf(fit$draws, d$yTest),
    traceF = if (!is.null(d$fTest)) traceOf(fit$draws, d$fTest),
    essDraws = aperm(
      fit$draws[,, essRowsOf(nTest), drop = FALSE],
      c(2L, 1L, 3L)
    ),
    sigma = fit$sigma,
    seconds = fit$seconds
  )
  rm(fit)
  scoreFit(red, d)
}

## ---------------------------------------------------------------- recovery

# The landed regime: burn in on y1 = Friedman(x1..x5) + e, then
# setResponse(y2, updateScale = FALSE) with y2 = Friedman(x6..x10) + e, the
# same noise draw, and read the fit after each of the following sweeps.
recoveryData <- function(cell, rep) {
  sigma <- as.numeric(strsplit(cell, "-", fixed = TRUE)[[1L]][[2L]])
  n <- as.integer(min(2000L, settings$nCap))
  seed <- dataSeed("C5", cell, rep)
  draw <- function(n) {
    x <- matrix(runif(n * 10L), n, 10L)
    list(x = x, f1 = friedman(x), f2 = friedman(x[, 6:10]))
  }
  train <- withSeed(seed, {
    d <- draw(n)
    d$e <- rnorm(n, 0, sigma)
    d
  })
  test <- withSeed(testSeed("large"), draw(min(1000L, settings$testCap)))
  list(
    x = train$x,
    y1 = train$f1 + train$e,
    y2 = train$f2 + train$e,
    f2 = train$f2,
    xTest = test$x,
    f2Test = test$f2,
    seed = seed
  )
}

runRecovery <- function(d, arm, s, seed) {
  control <- if (arm == "old") {
    dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.burn = 0L,
      n.samples = 1L,
      seed = seed,
      verbose = FALSE,
      proposal.probs = oldMixture
    )
  } else {
    dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.burn = 0L,
      n.samples = 1L,
      seed = seed,
      verbose = FALSE
    )
  }
  essRows <- essRowsOf(nrow(d$xTest))
  trainRmse <- testRmse <- sigma <- numeric(s$post)
  essDraws <- matrix(NA_real_, s$post, length(essRows))
  seconds <- system.time({
    sampler <- dbarts(
      d$x,
      d$y1,
      test = d$xTest,
      n.trees = s$nTrees,
      control = control
    )
    invisible(sampler$run(s$nBurn, 0L))
    sampler$setResponse(d$y2, updateScale = FALSE)
    for (t in seq_len(s$post)) {
      r <- sampler$run(0L, 1L)
      trainRmse[t] <- sqrt(mean((r$train - d$f2)^2))
      testRmse[t] <- sqrt(mean((r$test - d$f2Test)^2))
      sigma[t] <- r$sigma
      essDraws[t, ] <- r$test[essRows]
    }
  })[["elapsed"]]
  list(
    trainRmse = trainRmse,
    testRmse = testRmse,
    sigma = sigma,
    essDraws = essDraws,
    seconds = seconds
  )
}

# The first sweep t >= window whose window-sweep median RMSE is within 10
# percent of the target; post + 1 when none is.
recoverySweeps <- function(trajectory, target, window) {
  for (t in seq.int(window, length(trajectory))) {
    if (median(trajectory[(t - window + 1L):t]) <= 1.1 * target) {
      return(t)
    }
  }
  length(trajectory) + 1L
}

# Readings of both arms of one replication; the common target pools the two
# arms' means over the target window, the own target is each arm's.
recoveryReadings <- function(arms, s) {
  window <- seq.int(s$targetFrom, s$post)
  own <- vapply(arms, function(a) mean(a$trainRmse[window]), 0)
  common <- mean(own)
  out <- lapply(names(arms), function(name) {
    a <- arms[[name]]
    post <- seq.int(s$essFrom, s$post)
    recovered <- recoverySweeps(a$trainRmse, common, s$window)
    out <- c(
      recovery.common = recovered,
      recovery.own = recoverySweeps(a$trainRmse, own[[name]], s$window),
      # 1 when the common target is not reached within the sweeps read
      recovery.censored = as.numeric(recovered > s$post),
      stats::setNames(a$testRmse[s$at], paste0("rmse.at.", s$at)),
      ess.f = median(apply(
        a$essDraws[post, , drop = FALSE],
        2L,
        posterior::ess_basic
      )),
      ess.f.bulk = median(apply(
        a$essDraws[post, , drop = FALSE],
        2L,
        posterior::ess_bulk
      )),
      ess.sigma = posterior::ess_basic(a$sigma[post]),
      seconds = a$seconds
    )
    list(readings = out, trajectory = a$trainRmse, testTrajectory = a$testRmse)
  })
  stats::setNames(out, names(arms))
}

## -------------------------------------------------------------------- jobs

# A small fit of each arm before any timed one, so that loading and first-call
# costs fall on neither arm's seconds.
warmUp <- function() {
  d <- withSeed(1L, syntheticDraw("friedman1", 100L))
  for (arm in armNames) {
    args <- c(
      list(d$x, d$y, n.trees = 5L, n.burn = 5L, n.samples = 5L),
      list(n.chains = 1L, n.threads = 1L, seed = 1L, verbose = FALSE),
      armControl(arm)
    )
    invisible(suppressMessages(do.call(bart, args)))
  }
}

jobPath <- function(component, cell, rep) {
  file.path(runDir, "fits", component, cell, sprintf("rep-%03d.rds", rep))
}

runJob <- function(component, cell, rep) {
  if (!(component %in% names(cells)) || !(cell %in% cells[[component]])) {
    stop("unknown cell ", component, " ", cell)
  }
  if (rep < 1L || rep > settings$reps[[component]]) {
    stop("replication ", rep, " is outside ", component, "'s size")
  }
  path <- jobPath(component, cell, rep)
  if (file.exists(path)) {
    message("done already: ", path)
    return(invisible())
  }
  started <- proc.time()[["elapsed"]]
  warmUp()
  # the arms alternate which runs first, so neither carries the order
  order <- if (rep %% 2L == 1L) armNames else rev(armNames)
  if (component == "C5") {
    d <- recoveryData(cell, rep)
    s <- settings$recovery
    raw <- lapply(
      stats::setNames(order, order),
      function(arm) runRecovery(d, arm, s, rep)
    )
    arms <- recoveryReadings(raw[armNames], s)
  } else {
    d <- if (component == "C6") {
      cellData("C1", "friedman1", rep)
    } else {
      cellData(component, cell, rep)
    }
    s <- switch(
      component,
      C1 = ,
      C2 = settings$default,
      C3 = settings$tan,
      C4 = settings$deep,
      C6 = utils::modifyList(
        settings$default,
        list(nTrees = as.integer(sub("trees-", "", cell, fixed = TRUE)))
      )
    )
    arms <- lapply(
      stats::setNames(order, order),
      function(arm) runDefault(d, arm, s, rep)
    )[armNames]
    if (component == "C3") {
      # C3's ESS is of every 10th sweep, not a mixing reading comparable to
      # the other components'; its names say so in every table.
      for (arm in armNames) {
        r <- arms[[arm]]$readings
        names(r) <- sub("^ess[.]", "ess.thin10.", names(r))
        arms[[arm]]$readings <- r
      }
    }
  }
  result <- list(
    component = component,
    cell = cell,
    rep = rep,
    size = size,
    dataSeed = d$seed,
    samplerSeed = rep,
    settings = s,
    arms = arms,
    jobSeconds = proc.time()[["elapsed"]] - started,
    dbarts = as.character(utils::packageVersion("dbarts")),
    build = libraryIdentity(),
    R = R.version.string
  )
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, paste0(path, ".part"))
  file.rename(paste0(path, ".part"), path)
  message(sprintf(
    "%s %s rep %d: %.1f s",
    component,
    cell,
    rep,
    result$jobSeconds
  ))
}

# The library every fit ran on: its build mode, its install stamp and the
# MD5 of its compiled object, so fits from two builds are told apart.
libraryIdentity <- function() {
  object <- list.files(
    system.file("libs", package = "dbarts"),
    pattern = "^dbarts[.](so|dll)$",
    recursive = TRUE,
    full.names = TRUE
  )
  c(
    mode = dbarts:::buildInfo()$mode,
    built = utils::packageDescription("dbarts")$Built,
    object.md5 = unname(tools::md5sum(object[[1L]]))
  )
}

# One look's queue, the costliest components first so workers pack well. The
# revision queue takes the probit cells to their full size and runs C6.
writeQueue <- function(look) {
  if (look == "rev") {
    lines <- c(
      paste("job", "C4", "probit", seq_len(settings$reps[["C4"]])),
      paste("job", "C1", "probit", seq_len(settings$reps[["C1"]])),
      paste(
        "job",
        "C6",
        rep(cells$C6, each = settings$reps[["C6"]]),
        seq_len(settings$reps[["C6"]])
      )
    )
    dir.create(runDir, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(runDir, "queue-rev.txt")
    writeLines(lines, path)
    message(length(lines), " jobs in ", path)
    return(invisible())
  }
  look <- as.integer(look)
  lines <- character()
  for (component in c("C3", "C4", "C2", "C1", "C5")) {
    first <- settings$firstLook[[component]]
    reps <- if (look == 1L) {
      seq_len(first)
    } else {
      seq.int(first + 1L, settings$reps[[component]])
    }
    for (rep in reps) {
      lines <- c(lines, paste("job", component, cells[[component]], rep))
    }
  }
  dir.create(runDir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(runDir, sprintf("queue-%d.txt", look))
  writeLines(lines, path)
  message(length(lines), " jobs in ", path)
}

fetch <- function() {
  dir.create(dataDir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(pmlb))) {
    path <- file.path(dataDir, paste0(pmlb$file[[i]], ".tsv.gz"))
    if (!file.exists(path)) {
      url <- sprintf(
        "https://github.com/EpistasisLab/pmlb/raw/master/datasets/%s/%s.tsv.gz",
        pmlb$file[[i]],
        pmlb$file[[i]]
      )
      utils::download.file(url, path, mode = "wb", quiet = TRUE)
    }
    if (unname(tools::md5sum(path)) != pmlb$md5[[i]]) {
      stop(path, " does not match the copy the study was built on")
    }
    d <- utils::read.delim(path)
    message(
      pmlb$name[[i]],
      ": ",
      nrow(d),
      " rows, ",
      ncol(d) - 1L,
      " predictors"
    )
  }
}

# The arms differ only in the mixture: a control naming the shipped mixture
# draws as no control does, and the old mixture draws otherwise.
check <- function() {
  d <- withSeed(1L, syntheticDraw("friedman1", 200L))
  base <- list(
    d$x,
    d$y,
    n.trees = 20L,
    n.chains = 2L,
    n.burn = 20L,
    n.samples = 20L,
    n.threads = 1L,
    seed = 11L,
    verbose = FALSE
  )
  draw <- function(extra) {
    suppressMessages(do.call(bart, c(base, extra)))$yhat.train
  }
  none <- draw(list())
  named <- draw(list(control = dbartsControl(proposal.probs = shippedMixture)))
  old <- draw(list(control = dbartsControl(proposal.probs = oldMixture)))
  if (!identical(none, named)) {
    stop("a control naming the shipped mixture draws otherwise")
  }
  if (identical(none, old)) {
    stop("the old mixture draws as the shipped one")
  }
  message("check: arms differ only in the mixture")
}

## --------------------------------------------------------------- summaries

readFits <- function() {
  paths <- list.files(
    file.path(runDir, "fits"),
    pattern = "[.]rds$",
    recursive = TRUE,
    full.names = TRUE
  )
  lapply(paths, readRDS)
}

longTable <- function(fits) {
  rows <- lapply(fits, function(fit) {
    do.call(
      rbind,
      lapply(names(fit$arms), function(arm) {
        r <- fit$arms[[arm]]$readings
        data.frame(
          component = fit$component,
          cell = fit$cell,
          rep = fit$rep,
          arm = arm,
          reading = names(r),
          value = unname(r),
          stringsAsFactors = FALSE
        )
      })
    )
  })
  do.call(rbind, rows)
}

# Per cell and reading: each arm's mean with its Monte Carlo SE and the
# paired difference, shipped minus old, with its MCSE and a 95 percent
# interval of 1.96 MCSE (Morris et al., Table 6 and section 6.2).
pairedTable <- function(long) {
  keys <- unique(long[c("component", "cell", "reading")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    k <- keys[i, ]
    sub <- long[
      long$component == k$component &
        long$cell == k$cell &
        long$reading == k$reading,
    ]
    wide <- merge(
      sub[sub$arm == "shipped", c("rep", "value")],
      sub[sub$arm == "old", c("rep", "value")],
      by = "rep",
      suffixes = c(".shipped", ".old")
    )
    n <- nrow(wide)
    mcse <- function(v) if (n > 1L) sd(v) / sqrt(n) else NA_real_
    diff <- wide$value.shipped - wide$value.old
    target <- if (k$reading == "cover" && k$component != "C3") {
      coverageTarget
    } else if (k$reading == "recovery.common") {
      recoveryTarget * mean(c(wide$value.shipped, wide$value.old))
    } else {
      NA_real_
    }
    sdDiff <- if (n > 1L) sd(diff) else NA_real_
    data.frame(
      k,
      n = n,
      mean.shipped = mean(wide$value.shipped),
      mcse.shipped = mcse(wide$value.shipped),
      mean.old = mean(wide$value.old),
      mcse.old = mcse(wide$value.old),
      diff = mean(diff),
      mcse.diff = mcse(diff),
      lower = mean(diff) - 1.96 * mcse(diff),
      upper = mean(diff) + 1.96 * mcse(diff),
      sd.diff = sdDiff,
      target = target,
      n.for.target = ceiling((1.96 * sdDiff / target)^2),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  })
  do.call(rbind, rows)
}

# Core-hours used and, from the mean job time per cell, projected to each
# component's full size, against the plan's.
costTable <- function(fits) {
  jobs <- data.frame(
    component = vapply(fits, `[[`, "", "component"),
    cell = vapply(fits, `[[`, "", "cell"),
    seconds = vapply(fits, `[[`, 0, "jobSeconds"),
    stringsAsFactors = FALSE
  )
  rows <- lapply(names(cells), function(component) {
    sub <- jobs[jobs$component == component, ]
    perCell <- tapply(sub$seconds, sub$cell, mean)
    known <- perCell[intersect(cells[[component]], names(perCell))]
    filled <- if (length(known)) {
      ifelse(
        cells[[component]] %in% names(known),
        perCell[cells[[component]]],
        mean(known)
      )
    } else {
      NA_real_
    }
    data.frame(
      component = component,
      jobs = nrow(sub),
      used = sum(sub$seconds) / 3600,
      cells.timed = length(known),
      projected = sum(filled) * settings$reps[[component]] / 3600,
      expected = plannedCost[component, "expected"],
      atMost = plannedCost[component, "atMost"],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# Tan's Figure 14 form: a row of panels per reading and a column per design
# or dataset, the training size along the x axis where a dataset has two,
# each arm's mean with bars of 1.96 Monte Carlo SEs.
plotComponent <- function(paired, component, path) {
  readings <- c("rmse", "cover", "width", "rhat.tan", "rhat.rank", "ess.f")
  if (component == "C3") {
    readings[readings == "ess.f"] <- "ess.thin10.f"
  }
  if (component == "C5") {
    readings <- c("recovery.common", "recovery.own", "rmse.at.50", "ess.f")
  }
  own <- paired[paired$component == component, ]
  if (!nrow(own)) {
    return(invisible())
  }
  groups <- unique(sub("-.*", "", cells[[component]]))
  grDevices::pdf(
    path,
    width = 1.2 + 1.8 * length(groups),
    height = 1.2 + 1.6 * length(readings)
  )
  on.exit(grDevices::dev.off())
  graphics::par(
    mfrow = c(length(readings), length(groups)),
    mar = c(2.5, 3.5, 1.5, 0.5),
    mgp = c(2.2, 0.6, 0),
    oma = c(0, 0, 2, 0),
    cex = 0.6
  )
  for (reading in readings) {
    for (group in groups) {
      inGroup <- cells[[component]][sub("-.*", "", cells[[component]]) == group]
      r <- own[own$reading == reading, ]
      r <- r[match(intersect(inGroup, r$cell), r$cell), ]
      if (!nrow(r)) {
        graphics::plot.new()
        next
      }
      at <- seq_len(nrow(r))
      means <- cbind(r$mean.shipped, r$mean.old)
      half <- 1.96 * cbind(r$mcse.shipped, r$mcse.old)
      limits <- range(c(means - half, means + half, means), na.rm = TRUE)
      graphics::plot(
        NA,
        xlim = c(0.6, nrow(r) + 0.4),
        ylim = limits,
        xaxt = "n",
        xlab = "",
        ylab = if (group == groups[[1L]]) reading else "",
        main = if (reading == readings[[1L]]) group else ""
      )
      for (arm in 1:2) {
        x <- at + (arm - 1.5) * 0.15
        graphics::points(x, means[, arm], pch = c(19, 1)[arm])
        graphics::segments(
          x,
          means[, arm] - half[, arm],
          x,
          means[, arm] + half[, arm]
        )
      }
      labels <- sub("^[^-]*-?", "", r$cell)
      graphics::axis(1L, at = at, labels = ifelse(nzchar(labels), labels, NA))
      if (reading == "cover") {
        graphics::abline(h = 0.95, lty = 3)
      }
    }
  }
  graphics::mtext(
    paste(component, "- filled: shipped; open: 0.9-34"),
    outer = TRUE,
    cex = 0.8
  )
}

# C5's mean training-RMSE trajectory per arm and cell, as the landed study's
# transient table reads it.
plotTrajectories <- function(fits, path) {
  fits <- Filter(function(f) f$component == "C5", fits)
  if (!length(fits)) {
    return(invisible())
  }
  grDevices::pdf(path, width = 8, height = 4 * length(cells$C5))
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(length(cells$C5), 1L))
  for (cell in cells$C5) {
    sub <- Filter(function(f) f$cell == cell, fits)
    if (!length(sub)) {
      next
    }
    mean <- lapply(armNames, function(arm) {
      rowMeans(sapply(sub, function(f) f$arms[[arm]]$trajectory))
    })
    graphics::matplot(
      do.call(cbind, mean),
      type = "l",
      lty = 1:2,
      col = 1,
      log = "y",
      xlab = "sweep after the swap",
      ylab = "training RMSE against f2",
      main = paste("C5", cell, "-", length(sub), "replications")
    )
    graphics::legend("topright", c("shipped", "0.9-34"), lty = 1:2, bty = "n")
  }
}

summarize <- function() {
  fits <- readFits()
  if (!length(fits)) {
    stop("no fits under ", file.path(runDir, "fits"))
  }
  long <- longTable(fits)
  paired <- pairedTable(long)
  cost <- costTable(fits)
  utils::write.csv(
    long,
    file.path(runDir, "replications.csv"),
    row.names = FALSE
  )
  utils::write.csv(paired, file.path(runDir, "paired.csv"), row.names = FALSE)
  utils::write.csv(cost, file.path(runDir, "cost.csv"), row.names = FALSE)
  for (component in names(cells)) {
    plotComponent(
      paired,
      component,
      file.path(runDir, sprintf("figure-%s.pdf", component))
    )
  }
  plotTrajectories(fits, file.path(runDir, "figure-C5-trajectories.pdf"))
  # The stop rule's reading: a component meets its targets when every
  # targeted interval's half-width is within its target.
  targeted <- paired[!is.na(paired$target), ]
  met <- tapply(
    1.96 * targeted$mcse.diff <= targeted$target,
    targeted$component,
    all
  )
  shown <- paired[!is.na(paired$mcse.diff) & paired$reading != "seconds", ]
  excluding <- sum(shown$lower > 0 | shown$upper < 0)
  lines <- c(
    sprintf("study A5, size %s: %d jobs", size, length(fits)),
    sprintf(
      "%d paired intervals shown; %d exclude zero (about %.1f by chance at 95 percent)",
      nrow(shown),
      excluding,
      nrow(shown) / 20
    ),
    "targets met (every targeted half-width within its target):",
    paste(" ", names(met), ifelse(met, "met", "not met")),
    "core-hours: used, projected to full size, the plan's expected and at most:",
    utils::capture.output(print(cost, digits = 3, row.names = FALSE))
  )
  writeLines(lines, file.path(runDir, "summary.txt"))
  writeLines(lines)
}

## -------------------------------------------------------------------- main

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  stop(
    "usage: fetch | check | queue <look or rev> | job <component> <cell> <rep> | summarize"
  )
}
switch(
  args[[1L]],
  fetch = fetch(),
  check = check(),
  queue = writeQueue(args[[2L]]),
  job = runJob(args[[2L]], args[[3L]], as.integer(args[[4L]])),
  summarize = summarize(),
  stop("unknown action ", args[[1L]])
)
