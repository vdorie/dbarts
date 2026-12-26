#!/usr/bin/env Rscript

# Geweke (2004) joint-distribution test for the gaussian sampler at small
# ensemble size. Two simulators of the SAME joint p(theta, y), theta =
# (forest, sigma):
#
#   marginal-conditional  theta ~ p(theta), then y ~ p(y | theta); iid per draw
#   successive-conditional  theta_t ~ K(. | y_t-1), one dbarts sweep, then
#     y_t ~ p(y | theta_t) installed through the sampler's own between-sweep
#     setResponse
#
# The sweep leaves p(theta | y) invariant and the refresh draws y from the exact
# conditional, so the successive-conditional kernel preserves the joint: started
# at a marginal-conditional draw the chain is stationary FROM STEP 0 and every
# iterate is exactly joint-distributed. That is what makes the arm cheap where
# SBC is not - SBC buys near-independent posterior draws with a 72000-sweep
# burn-in per replication, this buys exactness at every step for nothing - and
# it is what makes the test valid without any convergence claim. Every
# functional of (theta, y) must then agree in distribution between the arms.
# Disagreement means the conditionals the sweep implements and the prior the
# marginal arm draws from are not two halves of one model.
#
# The recorded pair is (theta_t, y_t-1): AFTER the sweep, BEFORE the refresh.
# It is joint-distributed by the same argument and strictly more informative
# than the post-refresh pair, for which y | theta holds by construction. It is
# what lets two PIVOTS into the battery - sqrt(n) mean(y - f) / sigma is exactly
# N(0, 1) and sum((y - f)^2) / sigma^2 exactly chi-square(n) under the joint,
# whatever theta is - which read the sweep's draw of theta against the y that
# generated it, and mix at lag ~1 where every other functional does not.
#
# Self-consistency is the whole game. The forest prior is the ENGINE's own
# (sampleTreesFromPrior + sampleLeafParametersFromPrior, then predict), so a
# mismatch between the tree prior the initializer grows from and the one the
# Metropolis ratio prices shows up rather than canceling. sigma has no exposed
# prior draw and is transcribed from the model spec (sbc.R's sbcSigmaDraw:
# scaled-inverse-chi-squared on the REPORTED scale, calibrated so
# P(sigma < sigest) = quant); a wrong transcription would already have shown as
# a non-uniform sigma rank in the gaussian SBC arm, which is the corroboration
# this design leans on. The data scale is fixed at build and
# setResponse(updateScale = FALSE) keeps it, so both arms speak one scale and
# p(theta) does not move with y; the calibration is re-read after the run and
# must be bit-identical.
#
# Two tests per functional. The ecdf-difference simultaneous band (sbc.R
# rankUniformity, Bonferroni'd over the whole battery) reads the rank of each
# chain's FINAL iterate among that chain's OWN fresh block of iid
# marginal-conditional draws: exactly uniform and exactly independent across
# chains under the joint, so no thinning or mixing assumption enters, and
# discrete functionals go through sbc.R's tie-break. The z statistic compares
# marginal-conditional means against successive-conditional chain means over
# each chain's second half, with the standard error taken ACROSS the independent
# chains - no spectral estimate, valid whatever the within-chain correlation
# (reported as tau, the measured variance inflation over an iid run of the same
# length).
#
# A joint test names a disagreement, not a culprit, so a third arm does the
# adjudication the tree-shaped functionals need. Pinning sigma enormous
# (a fixed sigma prior) drives every structure move's marginal-likelihood ratio
# to 1 within ~1e-6, so the sweep's stationary tree distribution IS the forest
# prior the Metropolis ratio prices, with no response, no sigma draw and no leaf
# posterior in the way. Held against sampleTreesFromPrior's distribution on the
# same design, that is a prior-versus-prior statement between two ENGINE-side
# representations of one prior, and it separates the two readings of a
# tree-functional fire: a gap there puts the disagreement in the prior
# representations (the marginal arm's theta is then not the theta the sweep
# integrates over, which is an initializer-consistency finding and not a
# statement about the posterior), and no gap there leaves it in the sweep.
#
# Sensitivity, measured by poisoning the successive-conditional refresh
# (poison=<name>, graded on the sixteen response-side functionals of the two
# arms and inverting the exit status, so a poison that fails to move them is
# itself a failure) at quick size: scaling the refresh noise by 1.02 fires six,
# at z = +23.2 on log.sigma and +15.0 on the log.resid.ss pivot; reading the
# refresh's sigma one step stale fires four, at z = +8.3 on log.resid.ss;
# centering the refresh on 0.99 f fires seven, at z = -14.2 on f.sd, and leaves
# the pivots alone, which is the shape an error in the mean alone has.
# poison=skip is a NEGATIVE control - refreshing only every other step still
# leaves the joint invariant, since a posterior kernel applied twice to one y is
# still a posterior kernel - and it fires nothing at all, so the arms are not
# alarming at any perturbation whatever.
#
# Not seen here: anything the fixed build scale hides (setResponse never
# rescales, so a scale-update path is out of scope); the k hyperprior, held
# fixed at k = 2 because no R-level k prior draw is exposed; weights, offsets
# and test predictors, all absent; families other than gaussian; and a
# state-dependent disagreement between predict() and the recorded training fits,
# which the two arms read separately and a precondition only compares at one
# state. The null self-check shares the marginal-conditional code with the arm
# it validates, so it certifies the rank machinery and the functionals but NOT
# the transcribed sigma prior.
#
# The Polya-Gamma families (family=, below) run the same two simulators over
# (theta, omega, y), omega the latents: the marginal arm adds omega ~ PG(b, psi)
# at theta and y, drawn as the sum of b draws of PG(1, psi) by
# dbartsDrawLatents, which the sampler's accept-or-keep step shares nothing with
# but the unit draw. A fresh draw shares that; tests/cpp's pgunit suite holds it
# to PG(1, psi)'s distribution. Where b is not whole, its fraction is drawn from
# the gamma series of the Polya-Gamma, which the sampler does not use at all.
# Each refresh of y marks every row, and a marked row is drawn fresh, so the
# chain runs three sweeps between refreshes and the second and third take the
# step from the row's own omega: the method is forced to the step
# (setLatentMethod), except in binomial-rule, which runs the automatic rule with
# its step region scaled by 40 (setLatentTestSettings) so the binomial rows'
# trials straddle its edge. The step is lazy, keeping its row without proposing
# with chance keep= (0.5 by default; setLatentTestSettings' stepKeep): the lazy
# step keeps every distribution the step keeps, and a row stepped from a value
# that is not a draw of its conditional (a stale latent, a choice read from
# omega) stays there where the functionals see it, where the step's proposal,
# accepted nearly always, would replace it. The recorded triple is (theta_t,
# omega_t, y_t-1), omega_t being the values the last sweep's trees were drawn
# from, so its conditional at theta_t is PG(b, psi) exactly; omega.z, the rows'
# omega standardized by PG(b, psi)'s mean and sd and summed over sqrt(n), is the
# omega pivot. nbinom-r starts each chain at a prior draw of r installed through
# setState, so the chain is stationary from step 0 there too. The arms: logistic
# (b 1), binomial (trials 2 to 90), binomial-rule, nbinom (r fixed at 5) and
# nbinom-r (r under its prior, any positive number). An engine mutant that
# breaks the step's exactness (the mutation battery's Polya-Gamma entries) must
# fire one of the first four. In nbinom-r r moves on every sweep, so every row
# is drawn fresh on every sweep: that arm holds the step on r, the fresh draws
# at shapes that are not whole and their order.
#
# What nbinom-r catches, on x86-64 in full: an r 3% high at every step puts
# log.r at z = +13, and at +24 over the further seeds; the Jacobian of log r left
# out, or r moved after omega, lets r run off until the counts it draws are no
# numbers, and the script stops.
#
# A fire at the script's seed is not yet a failure. Each check, and each null
# self-check, is a test at 5%, so among a few arms one fires on a right sampler
# at some changes of draws. A check that fires is run again at the five
# furtherSeeds, and their chains are read as one test at 1% over its
# functionals, band and z together; it fails if that fires. What fires at one
# seed is no part of the second test, so a right sampler fails a check in fewer
# than one stream in a thousand, and a gap wide enough to fire at one seed is
# about twice the band of five. A run that stops (a precondition, a functional
# that is no number, latents not drawn as the arm requires) fails at once, at
# any seed. For nbinom-r on x86-64 the script's seed fires (n.leaves, .0569
# against a band of .0541), and so does seed 2 (log.r, .0663); both pass over the
# further seeds (.0068 and .0167 of .0280).
#
# Usage: Rscript geweke-mc.R [quick] [poison=noise|sigmalag|fshrink|skip]
#   [family=gaussian|logistic|binomial|binomial-rule|nbinom|nbinom-r]
#   [seed=<integer>]  (the stream's seed, 20260818 by default; none of the
#   furtherSeeds)
#   [keep=<0 to 1>]   (a latent family's lazy step, 0.5 by default)

suppressPackageStartupMessages(library(dbarts))

gewekeScriptDir <- function() {
  fileArg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(fileArg) == 0L) {
    "benchmarks/R"
  } else {
    dirname(sub("^--file=", "", fileArg[1L]))
  }
}
# rankUniformity, sbcDiscreteRank, sbcSigmaDraw, sbcCheckSigmaPrior,
# sbcShapeDraw, sbcCheckShapePrior
source(file.path(gewekeScriptDir(), "sbc.R"))

args <- commandArgs(trailingOnly = TRUE)
unknown <- args[!grepl("^(quick$|poison=|family=|seed=|keep=)", args)]
if (length(unknown) > 0L) {
  stop("unknown argument: ", paste(unknown, collapse = ", "))
}
quick <- "quick" %in% args
poisonArg <- grep("^poison=", args, value = TRUE)
poison <- if (length(poisonArg) == 0L) {
  "none"
} else {
  sub("^poison=", "", poisonArg[1L])
}
stopifnot(poison %in% c("none", "noise", "sigmalag", "fshrink", "skip"))
familyArg <- grep("^family=", args, value = TRUE)
gewekeFamily <- if (length(familyArg) == 0L) {
  "gaussian"
} else {
  sub("^family=", "", familyArg[1L])
}
stopifnot(
  gewekeFamily %in%
    c("gaussian", "logistic", "binomial", "binomial-rule", "nbinom", "nbinom-r")
)
latent <- gewekeFamily != "gaussian"
seedArg <- grep("^seed=", args, value = TRUE)
keepArg <- grep("^keep=", args, value = TRUE)
stepKeep <- if (length(keepArg) == 0L) {
  0.5
} else {
  as.numeric(sub("^keep=", "", keepArg[1L]))
}
if (latent && poison != "none") {
  stop("the poisons act on the gaussian refresh; a latent family takes none")
}

kLeaf <- 2
sigDf <- 3
sigQuant <- 0.9
sigest <- 1
zBound <- 4
fitTolerance <- 1e-12
poisonNoise <- 1.02 # refresh noise sd inflation under poison=noise
poisonShrink <- 0.99 # refresh center under poison=fshrink
# the prior probe's pinned residual sd: 2000 internal-scale units against a
# forest prior sd of 0.25, so the structure moves see a flat likelihood
flatSigma <- 1e4
gewekeSeed <- if (length(seedArg) == 0L) {
  20260818L
} else {
  as.integer(sub("^seed=", "", seedArg[1L]))
}

# where a check that fires is run again, and the level of that second test
furtherSeeds <- 20261001:20261005
furtherLevel <- 0.01
stopifnot(!is.na(gewekeSeed), !(gewekeSeed %in% furtherSeeds))

# chains and steps per chain; the second half of each chain feeds the moment
# test and the final iterate the band. nStep is set at a few times the slowest
# functional's measured autocorrelation time (~70 sweeps for the forest level in
# arm A) so a per-step discrepancy has saturated by the time it is read.
nChain <- if (quick) 300L else 2000L
nStep <- if (quick) 100L else 200L
if (latent) {
  # a step refreshes y after sweepsPerRefresh sweeps; tau, the measured
  # variance inflation, is reported in these steps
  nChain <- if (quick) 200L else 1000L
  nStep <- if (quick) 40L else 100L
}
sweepsPerRefresh <- 3L
nPool <- if (quick) 50L else 100L # marginal-conditional draws per rank block
nNull <- if (quick) 300L else 1000L # replications of the null self-check
nProbe <- if (quick) 20000L else 200000L # draws per distribution, prior probe
nBatch <- 100L # batches the prior probe's sweep series is read through

## The two configurations. Small n keeps the successive-conditional chain
## mixing (a tight posterior pins y to f and the pair random-walks) and is what
## gives the tree-shaped functionals their resolution: two forest priors can
## only be told apart where a prior-grown split is able to land a data-sparse
## child, and by 1600 observations at five trees the leaf-count gap is under
## 0.05% and invisible in 30000 draws. Small m is the mandated regime; arm B
## adds unused predictors and a design sparse enough that the cutpoint grid runs
## out inside the tree prior.
gewekeArms <- if (latent) {
  list(list(
    label = sprintf("%s: n=30 p=3 m=5", gewekeFamily),
    n = 30L,
    p = 3L,
    m = 5L,
    designSeed = 13L
  ))
} else {
  list(
    list(
      label = "A: n=100 p=3 m=8",
      n = 100L,
      p = 3L,
      m = 8L,
      designSeed = 11L
    ),
    list(label = "B: n=30 p=5 m=5", n = 30L, p = 5L, m = 5L, designSeed = 12L)
  )
}

gewekeFunctionalNames <- if (latent) {
  c(
    "f.mean",
    "f.row1",
    "f.sd",
    "y.mean",
    "y.sd",
    "resid.z",
    "log.omega",
    "log.omega.row1",
    "omega.z",
    if (gewekeFamily == "nbinom-r") "log.r",
    "n.leaves",
    "leaf.depth",
    "splits.x1"
  )
} else {
  c(
    "f.mean",
    "f.row1",
    "f.sd",
    "log.sigma",
    "y.mean",
    "log.y.sd",
    "resid.mean",
    "log.resid.ss",
    "n.leaves",
    "leaf.depth",
    "splits.x1"
  )
}
nFunctional <- length(gewekeFunctionalNames)
# every functional of every arm is one look; the band's level is corrected for
# all of them so a whole-battery pass has probability ~0.95
bandAlpha <- 0.05 / (nFunctional * length(gewekeArms))

## Fixed design and build response for one arm. The build response is
## deterministic: it fixes the internal scale (range 5, center 0) once, and
## every later setResponse leaves it alone.
gewekeDesign <- function(arm) {
  set.seed(arm$designSeed)
  x <- matrix(runif(arm$n * arm$p), arm$n, arm$p)
  colnames(x) <- paste0("x", seq_len(arm$p))
  arm$x <- x
  arm$yBuild <- seq(-2.5, 2.5, length.out = arm$n)
  arm
}

## The sampler both arms share. flat = TRUE instead pins sigma at flatSigma for
## the prior probe, which needs the likelihood out of the structure moves.
gewekeSampler <- function(arm, flat = FALSE) {
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 1L,
    n.thin = 1L,
    updateState = FALSE,
    verbose = FALSE,
    keepTrainingFits = TRUE
  )
  dbarts(
    arm$x,
    arm$yBuild,
    family = if (flat) {
      gaussian(sigma = dbartsPriors$fixed(flatSigma^2))
    } else {
      gaussian(sigma = dbartsPriors$chisq(sigDf, sigQuant))
    },
    leaf.prior = dbartsPriors$normal(kLeaf),
    # a fixed residual scale IS the estimate - the engine overwrites sigest
    # with its square root - so only the chisq arm names one
    sigma = if (flat) NA_real_ else sigest,
    control = control,
    n.trees = arm$m
  )
}

## Depth of every node of a pre-order forest block, resetting at each tree.
## Leaves carry var == -1 and every internal node has exactly two children, so
## one pass with an explicit stack of owed children settles it.
gewekeDepth <- function(isLeaf, tree) {
  depths <- integer(length(isLeaf))
  owed <- integer(length(isLeaf))
  top <- 0L
  depth <- 0L
  current <- -1L
  for (i in seq_along(isLeaf)) {
    if (tree[i] != current) {
      current <- tree[i]
      top <- 0L
      depth <- 0L
    }
    depths[i] <- depth
    if (isLeaf[i]) {
      while (top > 0L) {
        owed[top] <- owed[top] - 1L
        if (owed[top] > 0L) {
          break
        }
        top <- top - 1L
        depth <- depth - 1L
      }
    } else {
      top <- top + 1L
      owed[top] <- 2L
      depth <- depth + 1L
    }
  }
  depths
}

## The tree-shaped tail of the battery, split out so the prior probe measures
## exactly the quantities the joint arms do.
gewekeTreeStats <- function(trees) {
  isLeaf <- trees$var == -1L
  depths <- gewekeDepth(isLeaf, trees$tree)
  c(sum(isLeaf), mean(depths[isLeaf]), sum(trees$var == 1L))
}

## The battery, computed by ONE function from the same primitives in both arms:
## the fit vector, sigma, the response, and the live forest. Scale functionals
## are logged where the scaled-inverse-chi-squared tail would otherwise cost the
## moment test its finite variance; f.sd is left raw because an all-stump forest
## makes it exactly 0.
gewekeFunctionals <- function(f, sigma, y, trees, n) {
  resid <- y - f
  c(
    mean(f),
    f[1L],
    sd(f),
    log(sigma),
    mean(y),
    log(sd(y)),
    sqrt(n) * mean(resid) / sigma,
    log(sum(resid^2) / sigma^2),
    gewekeTreeStats(trees)
  )
}

## One marginal-conditional draw: forest from the engine's own prior, sigma from
## the transcribed prior, y from the gaussian likelihood at that theta.
gewekeMarginalDraw <- function(sampler, arm, drawSigma) {
  sampler$sampleTreesFromPrior()
  sampler$sampleLeafParametersFromPrior()
  f <- as.numeric(sampler$predict(arm$x))
  sigma <- drawSigma(1L)
  y <- f + sigma * rnorm(arm$n)
  gewekeFunctionals(f, sigma, y, sampler$getTrees(current = TRUE), arm$n)
}

gewekeMarginalPool <- function(sampler, arm, drawSigma, nDraw) {
  pool <- matrix(NA_real_, nDraw, nFunctional)
  for (i in seq_len(nDraw)) {
    pool[i, ] <- gewekeMarginalDraw(sampler, arm, drawSigma)
  }
  pool
}

## One successive-conditional chain, initialized at a marginal-conditional draw
## so that it is stationary immediately. Returns the recorded second half; its
## last row is the chain's final iterate. Poisons act on the refresh only, never
## on the sweep, so a fire under one is the oracle's two arms disagreeing about
## the same engine rather than a changed engine.
gewekeChain <- function(sampler, arm, drawSigma) {
  sampler$sampleTreesFromPrior()
  sampler$sampleLeafParametersFromPrior()
  f <- as.numeric(sampler$predict(arm$x))
  sigma <- drawSigma(1L)
  y <- f + sigma * rnorm(arm$n)
  sampler$setSigma(sigma)
  sampler$setResponse(y)

  firstKept <- nStep %/% 2L + 1L
  kept <- matrix(NA_real_, nStep - firstKept + 1L, nFunctional)
  lastSigma <- sigma
  for (t in seq_len(nStep)) {
    result <- sampler$run(0L, 1L)
    f <- result$train[, 1L]
    sigma <- result$sigma[1L]
    if (t >= firstKept) {
      kept[t - firstKept + 1L, ] <- gewekeFunctionals(
        f,
        sigma,
        y,
        sampler$getTrees(current = TRUE),
        arm$n
      )
    }
    if (!(poison == "skip" && t %% 2L == 0L)) {
      noiseSd <- switch(
        poison,
        noise = poisonNoise * sigma,
        sigmalag = lastSigma,
        sigma
      )
      center <- if (poison == "fshrink") poisonShrink * f else f
      y <- center + noiseSd * rnorm(arm$n)
      sampler$setResponse(y)
    }
    lastSigma <- sigma
  }
  kept
}

## The deterministic precondition, which fires before any distributional arm
## could. The arms read f through different accessors - predict() in the
## marginal arm, which has no run to read, and the recorded training fits in the
## chain - so those must be the same map, or the refresh is not conditioning on
## the f the likelihood uses.
gewekeFitGap <- function(sampler, arm, drawSigma) {
  sampler$sampleTreesFromPrior()
  sampler$sampleLeafParametersFromPrior()
  f <- as.numeric(sampler$predict(arm$x))
  sampler$setResponse(f + drawSigma(1L) * rnorm(arm$n))
  result <- sampler$run(0L, 1L)
  max(abs(result$train[, 1L] - as.numeric(sampler$predict(arm$x))))
}

## One check's draws at one seed: the marginal pool, nPool rows a chain, and each
## chain's mean and final iterate. nAverage is the number of iterates behind a
## mean, steps the chain's length.
gewekeDraws <- function(pool, chainMeans, finals, nAverage, steps, started) {
  if (!all(is.finite(pool), is.finite(chainMeans), is.finite(finals))) {
    stop("a functional is not a finite number")
  }
  list(
    pool = pool,
    chainMeans = chainMeans,
    finals = finals,
    nAverage = nAverage,
    steps = steps,
    elapsed = proc.time()[["elapsed"]] - started
  )
}

## The draws of one or more seeds read as one: ranks of each chain's final
## iterate in that chain's own block of the pool, plus the across-chain z. Every
## rank must be taken before any rankUniformity call, which re-seeds the stream
## for its own null simulation. tau is the chain-mean variance over that of an
## iid run.
gewekeCompare <- function(runs) {
  stacked <- function(name) do.call(rbind, lapply(runs, `[[`, name))
  pool <- stacked("pool")
  chainMeans <- stacked("chainMeans")
  finals <- stacked("finals")
  ranks <- matrix(NA_integer_, nrow(finals), nFunctional)
  for (i in seq_len(nrow(finals))) {
    block <- pool[((i - 1L) * nPool + 1L):(i * nPool), , drop = FALSE]
    for (j in seq_len(nFunctional)) {
      ranks[i, j] <- sbcDiscreteRank(block[, j], finals[i, j])
    }
  }
  poolVar <- apply(pool, 2L, var)
  chainVar <- apply(chainMeans, 2L, var)
  list(
    ranks = ranks,
    poolMean = colMeans(pool),
    chainMean = colMeans(chainMeans),
    z = (colMeans(chainMeans) - colMeans(pool)) /
      sqrt(chainVar / nrow(chainMeans) + poolVar / nrow(pool)),
    tau = chainVar * runs[[1L]]$nAverage / poolVar
  )
}

## Stops where predict() and the recorded fits disagree, a gap past rounding. The
## recorded fits are sums and differences with the working response, whose
## largest size is scale, and so carry its rounding.
gewekeRequireFits <- function(label, fitGap, scale = 1) {
  tolerance <- fitTolerance * max(1, scale)
  cat(sprintf(
    "\n%s precondition: predict vs recorded fits %.3g of %.3g -> %s\n",
    label,
    fitGap,
    tolerance,
    if (fitGap < tolerance) "PASS" else "FAIL"
  ))
  if (!(fitGap < tolerance)) {
    stop(
      "predict() and the recorded fits disagree, so the two arms read ",
      "different f and the comparison is meaningless"
    )
  }
}

## The adjudication arm: sampleTreesFromPrior's distribution against the
## distribution the sweep holds in stationarity once the likelihood is flat.
## Both are the engine's, so a gap is an inconsistency between two
## representations of the forest prior and nothing to do with the response. The
## sweep series is read through batches long against its ~20-sweep
## autocorrelation time, so the batch means are near-independent and their
## spread is the standard error.
gewekePriorProbe <- function(arm) {
  sampler <- gewekeSampler(arm, flat = TRUE)
  stopifnot(sampler$run(0L, 1L)$sigma[1L] == flatSigma)
  priorDraws <- matrix(NA_real_, nProbe, 3L)
  for (i in seq_len(nProbe)) {
    sampler$sampleTreesFromPrior()
    sampler$sampleLeafParametersFromPrior()
    priorDraws[i, ] <- gewekeTreeStats(sampler$getTrees(current = TRUE))
  }
  sweepDraws <- matrix(NA_real_, nProbe, 3L)
  for (i in seq_len(nProbe)) {
    sampler$run(0L, 1L)
    sweepDraws[i, ] <- gewekeTreeStats(sampler$getTrees(current = TRUE))
  }
  batches <- vapply(
    split(seq_len(nProbe), rep(seq_len(nBatch), each = nProbe %/% nBatch)),
    function(rows) colMeans(sweepDraws[rows, , drop = FALSE]),
    numeric(3L)
  )
  list(
    priorMean = colMeans(priorDraws),
    sweepMean = colMeans(sweepDraws),
    z = (colMeans(sweepDraws) - colMeans(priorDraws)) /
      sqrt(
        apply(batches, 1L, var) / nBatch + apply(priorDraws, 2L, var) / nProbe
      )
  )
}

gewekeColumns <- function(first, second) {
  cat(sprintf(
    "%-13s %9s %10s %7s %6s %8s %8s %7s\n",
    "functional",
    first,
    second,
    "z",
    "tau",
    "ecdfDiff",
    "band",
    "verdict"
  ))
}

gewekeReportProbe <- function(label, probe, elapsed) {
  cat(sprintf(
    paste0(
      "\n%s prior probe (sigma pinned at %g) | %d draws per distribution | ",
      "%.1fs\n"
    ),
    label,
    flatSigma,
    nProbe,
    elapsed
  ))
  gewekeColumns("initializer", "stationary")
  fired <- logical(3L)
  for (j in seq_len(3L)) {
    bad <- abs(probe$z[j]) > zBound
    fired[j] <- bad
    cat(sprintf(
      "%-13s %9.4f %10.4f %+7.2f %6s %8s %8s %7s\n",
      gewekeFunctionalNames[nFunctional - 3L + j],
      probe$priorMean[j],
      probe$sweepMean[j],
      probe$z[j],
      "-",
      "-",
      "-",
      if (bad) "FIRE" else "ok"
    ))
  }
  fired
}

## Prints the comparison of the runs' draws and returns which functionals fire,
## by a band at level alpha each or a z past zLimit.
gewekeReport <- function(label, runs, alpha, zLimit) {
  comparison <- gewekeCompare(runs)
  cat(sprintf(
    "\n%s | %d chains x %d steps, %d marginal draws | %.1fs\n",
    label,
    nrow(comparison$ranks),
    runs[[1L]]$steps,
    nrow(comparison$ranks) * nPool,
    sum(vapply(runs, `[[`, 0, "elapsed"))
  ))
  gewekeColumns("marginal", "successive")
  fired <- logical(nFunctional)
  for (j in seq_len(nFunctional)) {
    uniformity <- rankUniformity(
      comparison$ranks[, j],
      nPool,
      alpha = alpha
    )
    bad <- !isTRUE(uniformity$pass) || abs(comparison$z[j]) > zLimit
    fired[j] <- bad
    cat(sprintf(
      "%-13s %9.4f %10.4f %+7.2f %6.1f %8.4f %8.4f %7s\n",
      gewekeFunctionalNames[j],
      comparison$poolMean[j],
      comparison$chainMean[j],
      comparison$z[j],
      comparison$tau[j],
      uniformity$ecdfDiff,
      uniformity$ecdfBand,
      if (bad) "FIRE" else "ok"
    ))
  }
  fired
}

## Which functionals of a check fail. check(seed) returns its gewekeDraws; it is
## read at the script's seed and, where a functional fires there, at the further
## seeds as one test, whose answer stands.
gewekeRead <- function(label, check) {
  fired <- gewekeReport(label, list(check(gewekeSeed)), bandAlpha, zBound)
  if (!any(fired)) {
    return(fired)
  }
  cat(sprintf(
    "\n%s: fired at seed %d; run again at seeds %s, read as one test at %g%%\n",
    label,
    gewekeSeed,
    paste(furtherSeeds, collapse = ", "),
    100 * furtherLevel
  ))
  # a band and a z a functional
  level <- furtherLevel / (2 * nFunctional)
  gewekeReport(
    paste0(label, ", further seeds"),
    lapply(furtherSeeds, check),
    level,
    qnorm(1 - level / 2)
  )
}

## The null self-check: the chains replaced by marginal draws from the OTHER
## sampler, which is the nStep = 0 limit of the chain. Ranks are uniform there by
## construction, so a failure is the rank machinery, the tie-break or the
## functionals, never the sweep. makeSampler() builds one of the two samplers,
## and drawPool(sampler, n) draws n rows of the pool from it.
gewekeCheckNull <- function(makeSampler, drawPool) {
  failed <- gewekeRead("null self-check (both arms marginal)", function(seed) {
    set.seed(seed + 101L)
    generator <- makeSampler()
    other <- makeSampler()
    started <- proc.time()[["elapsed"]]
    pool <- drawPool(generator, nNull * nPool)
    draws <- drawPool(other, nNull)
    gewekeDraws(pool, draws, draws, 1L, 0L, started)
  })
  if (any(failed)) {
    stop(
      "null self-check fired: the rank machinery or the functionals are at ",
      "fault, so the check above cannot be adjudicated"
    )
  }
}

## ---- the Polya-Gamma families -------------------------------------------

fixedShape <- 5
# terms of the gamma series summed, the rest put at their mean
numSeriesTerms <- 200L

## PG(b, psi)'s mean and variance, by their series where |psi| is small.
pgMoments <- function(b, psi) {
  small <- abs(psi) < 1e-4
  safe <- ifelse(small, 1, psi)
  list(
    mean = ifelse(small, b / 4, b / (2 * safe) * tanh(safe / 2)),
    variance = ifelse(
      small,
      b / 24,
      b * (sinh(safe) - safe) / (4 * safe^3 * cosh(safe / 2)^2)
    )
  )
}

## One draw of PG(b, psi) per row: the whole part of b as the sum of as many
## draws of PG(1, psi), each a logistic row of weight 1, and what is left of b,
## where it is not 0, by the gamma series.
drawReferenceLatents <- function(b, psi) {
  whole <- floor(b)
  omega <- numeric(length(b))
  row <- rep(seq_along(b), whole)
  if (length(row) > 0L) {
    units <- dbartsDrawLatents("logistic", psi[row], rep(1, length(row)))
    omega[unique(row)] <- rowsum(as.vector(units), row)
  }
  part <- b > whole
  if (any(part)) {
    omega[part] <- omega[part] + drawSeries((b - whole)[part], psi[part])
  }
  omega
}

## PG(b, psi) as (1 / (2 pi^2)) sum_k g_k / ((k - 1/2)^2 + psi^2 / (4 pi^2)), g_k
## independent gamma(b, 1): the first numSeriesTerms terms drawn, the others put
## at their mean. What they would add in spread is under 1e-8 of the variance of
## the whole at log-odds near 0.
drawSeries <- function(b, psi) {
  k <- seq_len(numSeriesTerms)
  scale <- 1 / (2 * pi^2 * outer(psi^2 / (4 * pi^2), (k - 0.5)^2, `+`))
  terms <- matrix(
    rgamma(length(scale), shape = rep(b, numSeriesTerms)),
    length(b)
  )
  rowSums(terms * scale) + pgMoments(b, psi)$mean - b * rowSums(scale)
}

## The family's pieces: its response at build, its draws of y and r, each
## row's shape b and log-odds psi from the link fit f (the log mean, c
## included, for nbinom), and y's mean and variance.
latentSpec <- function(family) {
  binomialRows <- family %in% c("binomial", "binomial-rule")
  nbinomRows <- family %in% c("nbinom", "nbinom-r")
  list(
    binomialRows = binomialRows,
    nbinomRows = nbinomRows,
    estimatesShape = family == "nbinom-r",
    method = if (family == "binomial-rule") "rule" else "step",
    regionScale = if (family == "binomial-rule") 40 else 1,
    family = if (binomialRows) {
      binomial
    } else if (family == "nbinom") {
      dbartsFamilies$nbinom(shape = fixedShape)
    } else if (nbinomRows) {
      dbartsFamilies$nbinom()
    } else {
      "logistic"
    },
    drawShape = function() {
      if (family == "nbinom-r") {
        sbcShapeDraw(1L)
      } else if (nbinomRows) {
        fixedShape
      } else {
        NA_real_
      }
    },
    drawY = function(f, r, arm) {
      if (nbinomRows) {
        as.double(rnbinom(arm$n, size = r, mu = exp(f)))
      } else {
        as.double(rbinom(arm$n, arm$trials, plogis(f)))
      }
    },
    shape = function(y, r, arm) if (nbinomRows) y + r else arm$trials,
    logOdds = function(f, r) if (nbinomRows) f - log(r) else f,
    yMoments = function(f, r, arm) {
      if (nbinomRows) {
        mu <- exp(f)
        list(mean = mu, variance = mu + mu^2 / r)
      } else {
        p <- plogis(f)
        list(mean = arm$trials * p, variance = arm$trials * p * (1 - p))
      }
    }
  )
}

## Fixed design and build response: trials 2 to 90 for binomial rows, so
## binomial-rule's scaled edge near 25 splits them; nbinom's build counts set
## its center c once.
latentDesign <- function(arm, spec) {
  set.seed(arm$designSeed)
  x <- matrix(runif(arm$n * arm$p), arm$n, arm$p)
  colnames(x) <- paste0("x", seq_len(arm$p))
  arm$x <- x
  arm$trials <- if (spec$binomialRows) {
    rep(c(2, 6, 15, 40, 90), length.out = arm$n)
  } else {
    rep(1, arm$n)
  }
  arm$yBuild <- if (spec$binomialRows) {
    successes <- arm$trials %/% 2
    cbind(successes, arm$trials - successes)
  } else if (spec$nbinomRows) {
    rep(c(1, 3, 6), length.out = arm$n)
  } else {
    rep(c(0, 1), length.out = arm$n)
  }
  arm
}

latentSampler <- function(arm, spec) {
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 1L,
    n.thin = 1L,
    updateState = FALSE,
    verbose = FALSE,
    keepTrainingFits = TRUE,
    # the response drawn between refreshes reads no latent, so the step
    # stays exact on the rows it does not reach, and it is the step under test
    freshLatentsAfterChange = FALSE
  )
  dbarts(
    arm$x,
    arm$yBuild,
    family = spec$family,
    leaf.prior = dbartsPriors$normal(kLeaf),
    control = control,
    n.trees = arm$m
  )
}

latentFunctionals <- function(f, y, omega, r, trees, arm, spec) {
  moments <- spec$yMoments(f, r, arm)
  pg <- pgMoments(spec$shape(y, r, arm), spec$logOdds(f, r))
  c(
    mean(f),
    f[1L],
    sd(f),
    mean(y),
    sd(y),
    sum(y - moments$mean) / sqrt(sum(moments$variance)),
    mean(log(omega)),
    log(omega[1L]),
    sum((omega - pg$mean) / sqrt(pg$variance)) / sqrt(arm$n),
    if (spec$estimatesShape) log(r),
    gewekeTreeStats(trees)
  )
}

latentMarginalPool <- function(sampler, arm, spec, nDraw) {
  pool <- matrix(NA_real_, nDraw, nFunctional)
  for (i in seq_len(nDraw)) {
    sampler$sampleTreesFromPrior()
    sampler$sampleLeafParametersFromPrior()
    f <- as.numeric(sampler$predict(arm$x))
    r <- spec$drawShape()
    y <- spec$drawY(f, r, arm)
    pool[i, ] <- latentFunctionals(
      f,
      y,
      drawReferenceLatents(spec$shape(y, r, arm), spec$logOdds(f, r)),
      r,
      sampler$getTrees(current = TRUE),
      arm,
      spec
    )
  }
  pool
}

## Installs a drawn shape through a stored state: the trees as they stand, the
## shape replaced, every row marked by the install.
latentInstallShape <- function(sampler, r) {
  sampler$storeState()
  state <- sampler$state
  state[[1L]]$shape <- r
  stopifnot(isTRUE(sampler$setState(state)))
}

## One successive-conditional chain from a marginal-conditional draw of
## (theta, r, y); its first sweep draws omega fresh, every row being marked.
latentChain <- function(sampler, arm, spec) {
  sampler$sampleTreesFromPrior()
  sampler$sampleLeafParametersFromPrior()
  f <- as.numeric(sampler$predict(arm$x))
  r <- spec$drawShape()
  y <- spec$drawY(f, r, arm)
  if (spec$estimatesShape) {
    latentInstallShape(sampler, r)
  }
  sampler$setResponse(y, updateScale = FALSE)

  firstKept <- nStep %/% 2L + 1L
  kept <- matrix(NA_real_, nStep - firstKept + 1L, nFunctional)
  for (t in seq_len(nStep)) {
    result <- sampler$run(sweepsPerRefresh - 1L, 1L)
    f <- result$train[, 1L]
    if (spec$nbinomRows) {
      r <- sampler$getShape()
    }
    if (t >= firstKept) {
      kept[t - firstKept + 1L, ] <- latentFunctionals(
        f,
        y,
        sampler$getLatents(),
        r,
        sampler$getTrees(current = TRUE),
        arm,
        spec
      )
    }
    y <- spec$drawY(f, r, arm)
    sampler$setResponse(y, updateScale = FALSE)
  }
  kept
}

## A latent family's draws at one seed, in samplers of their own.
latentCheck <- function(arm, spec, seed) {
  set.seed(seed + 1L)
  generator <- latentSampler(arm, spec)
  chainSampler <- latentSampler(arm, spec)
  calibration <- chainSampler$getLeafPrior()
  stopifnot(
    identical(calibration, generator$getLeafPrior()),
    identical(calibration$leaf.prior@k, kLeaf)
  )
  if (spec$estimatesShape) {
    shapeCheck <- sbcCheckShapePrior(generator)
    cat(sprintf(
      "shape prior: ks P %.4f, median %.3f vs %.3f -> %s\n",
      shapeCheck$ksP,
      shapeCheck$medianEmpirical,
      shapeCheck$medianTheory,
      if (shapeCheck$pass) "PASS" else "FAIL"
    ))
    if (!shapeCheck$pass) {
      stop("the shape's prior here is not the sampler's; the arms cannot agree")
    }
  }
  dbarts:::setLatentMethod(chainSampler, spec$method)
  dbarts:::setLatentTestSettings(
    chainSampler,
    regionScale = spec$regionScale,
    stepKeep = stepKeep
  )

  # predict() feeds the marginal arm and the recorded fits the chain
  generator$sampleTreesFromPrior()
  generator$sampleLeafParametersFromPrior()
  f <- as.numeric(generator$predict(arm$x))
  y <- spec$drawY(f, spec$drawShape(), arm)
  generator$setResponse(y, updateScale = FALSE)
  recorded <- generator$run(0L, 1L)$train[, 1L]
  # the working response is (y - b / 2) / omega less an offset, omega ~ PG(b, .):
  # in the millions where the counts are nearly all 0 and r is drawn near 0
  r <- if (spec$nbinomRows) generator$getShape() else NA_real_
  gewekeRequireFits(
    arm$label,
    max(abs(recorded - as.numeric(generator$predict(arm$x)))),
    max(abs(y - spec$shape(y, r, arm) / 2) / generator$getLatents())
  )

  started <- proc.time()[["elapsed"]]
  pool <- latentMarginalPool(generator, arm, spec, nChain * nPool)
  chainMeans <- matrix(NA_real_, nChain, nFunctional)
  finals <- matrix(NA_real_, nChain, nFunctional)
  for (i in seq_len(nChain)) {
    kept <- latentChain(chainSampler, arm, spec)
    chainMeans[i, ] <- colMeans(kept)
    finals[i, ] <- kept[nrow(kept), ]
  }
  draws <- gewekeDraws(pool, chainMeans, finals, nStep %/% 2L, nStep, started)
  if (!identical(chainSampler$getLeafPrior(), calibration)) {
    stop("the build calibration moved during the run; p(theta) is not fixed")
  }

  # the step must have run, with no close call; under the automatic rule
  # some rows must have taken the units, which the counts do not hold, so
  # fewer steps than the step-eligible draws. Where r is drawn no row may step,
  # and the fractions of the shapes must have been drawn, by rejection
  counts <- chainSampler$getLatentStepCounts()
  eligible <- nChain * nStep * (sweepsPerRefresh - 1L) * arm$n
  cat(sprintf(
    paste0(
      "latent draws: steps %d of %d step-eligible row draws, rejections %d, ",
      "splits %d, close calls %d\n"
    ),
    counts[1L, "steps"],
    eligible,
    counts[1L, "rejections"],
    counts[1L, "rejection.splits"],
    counts[1L, "close.calls"]
  ))
  asRequired <- if (spec$estimatesShape) {
    counts[1L, "steps"] == 0 && counts[1L, "rejections"] > 0
  } else {
    counts[1L, "steps"] > 0 &&
      counts[1L, "close.calls"] == 0 &&
      (spec$method == "step" || counts[1L, "steps"] < eligible)
  }
  if (!asRequired) {
    stop("the latents were not drawn as the arm requires")
  }
  draws
}

gewekeLatent <- function() {
  spec <- latentSpec(gewekeFamily)
  cat(sprintf(
    paste0(
      "Geweke marginal-conditional check, family %s | %s | %d sweeps a ",
      "refresh, method %s, region scale %g, step keep %g | band alpha %.5f, ",
      "|z| < %g\n"
    ),
    gewekeFamily,
    if (quick) "quick" else "full",
    sweepsPerRefresh,
    spec$method,
    spec$regionScale,
    stepKeep,
    bandAlpha,
    zBound
  ))
  arm <- latentDesign(gewekeArms[[1L]], spec)
  fired <- gewekeRead(arm$label, function(seed) latentCheck(arm, spec, seed))
  gewekeCheckNull(
    function() latentSampler(arm, spec),
    function(sampler, n) latentMarginalPool(sampler, arm, spec, n)
  )
  if (any(fired)) {
    cat("\nFAIL: the two joint simulators disagree\n")
    quit(status = 1L)
  }
  cat("\nOK: marginal-conditional and successive-conditional agree\n")
  quit(status = 0L)
}

if (latent) {
  gewekeLatent()
}

## A gaussian arm's draws from one stream, in samplers of their own.
gewekeCheck <- function(arm, drawSigma, streamSeed) {
  set.seed(streamSeed)
  generator <- gewekeSampler(arm)
  chainSampler <- gewekeSampler(arm)
  calibration <- chainSampler$getLeafPrior()
  # one scale, one leaf prior, no k hyperprior: what the marginal arm assumes
  stopifnot(
    identical(calibration, generator$getLeafPrior()),
    identical(calibration$leaf.prior@k, kLeaf)
  )
  gewekeRequireFits(arm$label, gewekeFitGap(generator, arm, drawSigma))

  started <- proc.time()[["elapsed"]]
  pool <- gewekeMarginalPool(generator, arm, drawSigma, nChain * nPool)
  chainMeans <- matrix(NA_real_, nChain, nFunctional)
  finals <- matrix(NA_real_, nChain, nFunctional)
  for (i in seq_len(nChain)) {
    kept <- gewekeChain(chainSampler, arm, drawSigma)
    chainMeans[i, ] <- colMeans(kept)
    finals[i, ] <- kept[nrow(kept), ]
  }
  # the scale both arms speak must not have moved under the run's setResponse
  if (!identical(chainSampler$getLeafPrior(), calibration)) {
    stop("the build calibration moved during the run; p(theta) is not fixed")
  }
  gewekeDraws(pool, chainMeans, finals, nStep %/% 2L, nStep, started)
}

cat(sprintf(
  "Geweke marginal-conditional check | %s | band alpha %.5f, |z| < %g\n",
  if (quick) "quick" else "full",
  bandAlpha,
  zBound
))
if (poison != "none") {
  cat(sprintf(
    "POISON MODE (%s): an instrument, not a gate; here a FIRE is the pass\n",
    poison
  ))
}

set.seed(gewekeSeed)
drawSigma <- sbcSigmaDraw(sigest, sigDf, sigQuant)
sigmaCheck <- sbcCheckSigmaPrior(sigest, sigDf, sigQuant)
cat(sprintf(
  "sigma prior: P(sigma < sigest) %.4f vs %.4f; median %.4f vs %.4f -> %s\n",
  sigmaCheck$coverage,
  sigmaCheck$coverageTarget,
  sigmaCheck$medianEmpirical,
  sigmaCheck$medianTheory,
  if (isTRUE(sigmaCheck$pass)) "PASS" else "FAIL"
))
if (!isTRUE(sigmaCheck$pass)) {
  stop("transcribed sigma prior is miscalibrated; the marginal arm is invalid")
}

# a poisoned refresh is graded on the response side of the battery; the three
# tree-shaped functionals are the prior probe's business and the refresh is not
# in their path
responseIndex <- seq_len(nFunctional - 3L)
armFire <- FALSE
responseFire <- FALSE
probeFire <- FALSE
for (armIndex in seq_along(gewekeArms)) {
  arm <- gewekeDesign(gewekeArms[[armIndex]])
  fired <- gewekeRead(arm$label, function(seed) {
    gewekeCheck(arm, drawSigma, seed + armIndex)
  })
  armFire <- any(fired) || armFire
  responseFire <- any(fired[responseIndex]) || responseFire

  # the refresh is not in the probe's path, so a poisoned run has nothing to
  # learn from it
  if (poison == "none") {
    started <- proc.time()[["elapsed"]]
    probe <- gewekePriorProbe(arm)
    probeFire <- any(gewekeReportProbe(
      arm$label,
      probe,
      proc.time()[["elapsed"]] - started
    )) ||
      probeFire
  }
}

arm <- gewekeDesign(gewekeArms[[1L]])
gewekeCheckNull(
  function() gewekeSampler(arm),
  function(sampler, n) gewekeMarginalPool(sampler, arm, drawSigma, n)
)

if (poison != "none") {
  # skip is the negative control: it leaves the joint invariant and must NOT
  # move the pivots
  if (responseFire == (poison != "skip")) {
    cat(sprintf(
      "\nOK: the response-side functionals %s under poison=%s, as they must\n",
      if (responseFire) "fired" else "held",
      poison
    ))
    quit(status = 0L)
  }
  cat(sprintf(
    "\nFAIL: the response-side functionals %s under poison=%s\n",
    if (responseFire) "fired" else "held",
    poison
  ))
  quit(status = 1L)
}
if (probeFire) {
  cat(
    "\nFAIL: sampleTreesFromPrior's forest distribution and the distribution\n",
    "the sweep holds under a flat likelihood are not the same prior, so a\n",
    "tree-shaped fire above is that inconsistency and not the sweep\n",
    sep = ""
  )
  quit(status = 1L)
}
if (armFire) {
  cat("\nFAIL: the two joint simulators disagree\n")
  quit(status = 1L)
}
cat("\nOK: marginal-conditional and successive-conditional agree\n")
