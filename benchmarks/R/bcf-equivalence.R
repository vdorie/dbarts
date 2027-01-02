#!/usr/bin/env Rscript

# BCF bitwise-equivalence fixture. The single-forest anchor (equivalence.R)
# fits only through dbarts(), which never builds a two-forest BCF sampler, so
# it says nothing about the BCF path. This fixture is the BCF analog: record
# a baseline from build A, compare from a tree with build B installed, and
# every recorded channel must match to the bit (identical(), not tolerance).
# A neutral refactor of the BCF path is proven neutral only if this reports
# identical on every scenario.
#
# Each scenario drives the public dbarts(forests = list(forest(), forest(basis
# = ~ factor(z), ...))) two-forest surface (docs/design/bcf.md) at a fixed
# seed, single chain, one thread, and records:
#   - the raw per-forest fits of BOTH forests ($getForestFits(1L) and (2L)),
#   - the amplitudes ($getForestAmplitudes(): a, b0, b1),
#   - sigma,
#   - the reported result$train and result$varcount channels,
#   - the treatment forest's own split counts
#     ($getForestVariableCounts(2L)).
# train and varcount are the only bitwise guard on storeSample's BCF report
# branches; the per-forest fits and glue guard the combining math and the
# coupling draw. result$varcount carries a FOREST AXIS (p x n.forests x
# n.samples here, single chain), slab 1 the prognostic forest and slab 2 the
# treatment forest, so it guards both forests' tree structure per draw;
# varcount.tau stays as the live-read cross-check against slab 2's last draw.
# Before bcf-bartcause-relocation D3 this channel was the prognostic forest
# alone and varcount.tau was the only guard on tau's splits.
#
# A getState -> setState continuation is deliberately NOT recorded: restore is
# structural by contract (the dropped accumulation history is not reproduced,
# test-bcf.R), so a bitwise assertion there would be a false gate.
#
# A scenario whose bitwise compare fails falls through to equivalence.R's
# statistical mode (docs/design/core-generalization.md): per-summary Welch
# z-scores (ESS-adjusted: the draws are one autocorrelated chain) over each
# statChannels entry's draws, against the baseline's recorded draws, |z| >= 4
# fails. A channel with no draws axis (a forest's
# raw fit/amplitude/varcount snapshot, a transaction's accept/reject verdict)
# has no statistical fallback and gates its mismatch directly, same as today.
# The latent scenarios are gated by bcf-latent-exact; for them this fallback is
# advisory (ESS-adjusted, still anti-conservative at 40 one-chain draws) and does
# not adjudicate a seed change.
# A baseline recorded before this mode existed carries no summaries and
# degrades loudly rather than silently passing.
#
# Append '--bitwise' to remove that statistical fallback: a statChannels
# mismatch fails outright, whatever z it lands at, matching equivalence.R's
# --bitwise (c8ff7726). Snapshot channels already gate their mismatch
# directly with or without the flag, and a baseline scenario this run does
# not produce already fails unconditionally, so --bitwise only closes the
# drawn channels' statistical escape hatch. Default stays statistical, for a
# baseline recorded on another build.
#
# Usage:
#   Rscript bcf-equivalence.R record [out.rds]
#   Rscript bcf-equivalence.R compare baseline.rds [--bitwise] [--cross-host]
# Append 'quick' for a fast smoke pass (fewer draws; not comparable to a full
# baseline - the settings guard refuses the mixed comparison).
# Append '--cross-host' to compare a baseline recorded on ANOTHER machine;
# refuses to combine with --bitwise, since bitwise is unavailable there by
# construction: makeData builds y through sin(), which is the platform libm,
# so the input data already differ in the last ulp before any engine code
# runs. The flag exempts the point-in-time snapshot channels (one query of
# the live sampler after the last sweep, no draws axis to reduce over) and
# gates the draws-axis channels under a two-tier verdict - tier 1 a tight
# deviation bound that is the real gate, tier 2 a decoupled statistical
# fallback that adjudicates and never certifies. Compare only; a recording
# is host-local by definition.

suppressPackageStartupMessages(library(dbarts))

# drawMatrix, drawSummary, lag1Acf, toleranceRatio, essCompare,
# nonFiniteParts, compareCrossHost - shared with multinomial-equivalence.R.
source(file.path(
  dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))),
  "equivalence-common.R"
))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
args <- setdiff(args, "quick")
crossHost <- "--cross-host" %in% args
args <- setdiff(args, "--cross-host")
bitwise <- "--bitwise" %in% args
args <- setdiff(args, "--bitwise")
mode <- if (length(args) >= 1L) args[[1L]] else "record"
if (crossHost && mode != "compare") {
  stop("--cross-host applies to compare only; a recording is host-local")
}
if (bitwise && mode != "compare") {
  stop("--bitwise applies to compare only")
}
if (bitwise && crossHost) {
  stop(
    "--bitwise is incompatible with --cross-host: cross-host inputs already ",
    "differ in the last ulp before any engine code runs"
  )
}

# Global run knobs. These are pinned in the baseline meta and re-checked at
# compare; changing any invalidates a recorded baseline, so compare stops on a
# mismatch rather than silently comparing apples to oranges.
n.threads <- 1L
n.burn <- if (quick) 20L else 40L
n.samples <- if (quick) 20L else 40L
n.trees.mu <- 50L
n.trees.tau <- 25L

# Fixed per-scenario seeds. Pinned in the meta so a seed edit is caught as a
# settings change (the values themselves live here as ordinary code constants,
# as equivalence.R's scenario seeds do).
seeds <- c(
  default.data = 8001L,
  default.engine = 9001L,
  restricted.data = 8002L,
  restricted.engine = 9002L,
  glue.data = 8003L,
  glue.engine = 9003L,
  weighted.data = 8004L,
  weighted.weights = 8104L,
  weighted.engine = 9004L,
  treatment.data = 8005L,
  treatment.z2 = 8105L,
  treatment.engine = 9005L
)

# A modest two-forest problem: prognostic mu(x) plus a treatment effect
# z * tau(x), Gaussian noise. Small but nontrivial (both forests carry real
# structure, several predictors split).
makeData <- function(n, p, seed) {
  set.seed(seed)
  x <- matrix(runif(n * p), n, p)
  z <- rbinom(n, 1L, 0.5)
  mu <- 2 * sin(pi * x[, 1L]) + x[, 2L]
  tau <- 1 + 2 * x[, 3L]
  y <- mu + z * tau + rnorm(n, sd = 0.2)
  list(x = x, y = y, z = z)
}

# The latent analog: the same two-forest index, drawn through a link rather
# than observed with gaussian noise. The index is centered so neither class
# is rare (a rare-class draw would leave the treatment forest almost nothing
# to split on and the scenario little to guard). `link` is pnorm or plogis;
# `trials` returns a positive integer count per row, the frequency weight a
# logistic fit reads as that many copies of the row.
makeBinaryData <- function(n, p, seed, link) {
  set.seed(seed)
  x <- matrix(runif(n * p), n, p)
  z <- rbinom(n, 1L, 0.5)
  mu <- 2 * sin(pi * x[, 1L]) + x[, 2L]
  tau <- 1 + 2 * x[, 3L]
  index <- mu + z * tau - 2.5
  y <- rbinom(n, 1L, link(index))
  list(x = x, y = y, z = z)
}

makeControl <- function() {
  dbartsControl(
    n.chains = 1L,
    n.threads = n.threads,
    updateState = FALSE
  )
}

# Channels a statistical compare can Welch-z: each carries a trailing draws
# axis (result$sigma/train/varcount, per bartcore_run's channel shape).
# Everything else recordChannels stores is a POINT-IN-TIME state query (a
# forest's raw fit/amplitude/varcount snapshot, a transaction's accept/reject
# verdict) with no repeated-draw axis to summarize.
statChannels <- c("sigma", "train", "varcount")

# The complement: every channel with no draws axis, and the only channels
# --cross-host exempts. These two vectors must partition the recorded names
# (minus summaries), so a channel added to either list has to be absent from
# the other; the compare loop re-checks the partition against what the
# baseline actually holds, which is where a channel appended at a call site
# rather than in recordChannels gets caught.
snapshotChannels <- c(
  "mu",
  "tau",
  "glue",
  "varcount.tau",
  "accepted",
  "installed"
)
stopifnot(length(intersect(snapshotChannels, statChannels)) == 0L)

# Tier 1's relative tolerance. Under a locked RNG stream two builds agree to
# rounding, so this is a stream-lock detector rather than a posterior test:
# loose enough that cross-host libm differences pass, ~1e6 times tighter than
# the tier-2 bar and so non-vacuous against every defect class the fixture
# exists to catch. The worst deviation an arm64-recorded baseline shows
# against an x86_64 Linux build sits about five orders of magnitude inside it.
crossHostRtol <- 1e-8

# The full recorded channel set for one BCF sampler at its current state,
# plus the draws-axis summaries a statistical compare needs (statChannels
# entries only).
recordChannels <- function(bcSampler, result) {
  ch <- list(
    mu = bcSampler$getForestFits(1L),
    tau = bcSampler$getForestFits(2L),
    glue = bcSampler$getForestAmplitudes(),
    sigma = result$sigma,
    train = result$train,
    varcount = result$varcount,
    varcount.tau = bcSampler$getForestVariableCounts(2L)
  )
  ch$summaries <- lapply(ch[statChannels], drawSummary)
  ch
}

# The two-forest BCF declaration this file builds repeatedly. forest() is
# only in scope inside a forests = argument's own NSE, so this
# helper (built outside one) spells it out as dbartsForests$forest, as
# test-bcf-creation.R's own top-level twoForests does.
#
# A forest with no basis is held unless it states a prior, so where bcf's
# prognostic forest draws it states its half-Cauchy and `sdControl`: twice the
# response's standard deviation under gaussian, the link's latent scale under a
# latent family.
bcfForests <- function(
  z,
  n.trees.treatment,
  sdControl,
  moderators = NULL,
  update.a = TRUE,
  update.b = TRUE
) {
  list(
    dbarts::dbartsForests$forest(
      amplitude = if (update.a) {
        dbarts::dbartsPriors$student(1)
      } else {
        dbarts::dbartsPriors$fixed()
      },
      sd = if (update.a) sdControl
    ),
    dbarts::dbartsForests$forest(
      basis = ~ factor(z),
      n.trees = n.trees.treatment,
      vars = moderators,
      amplitude = if (update.b) NULL else dbarts::dbartsPriors$fixed()
    )
  )
}

runScenarios <- function() {
  n <- 200L
  p <- 4L
  result <- list()

  # (a) default two-forest BCF
  {
    d <- makeData(n, p, seeds[["default.data"]])
    set.seed(seeds[["default.engine"]])
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    result$default <- recordChannels(bc, res)
  }

  # (b) restricted-moderator BCF: the treatment forest reads only {x1, x3}
  {
    d <- makeData(n, p, seeds[["restricted.data"]])
    colnames(d$x) <- paste0("x", seq_len(p))
    set.seed(seeds[["restricted.engine"]])
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(
        d$z,
        n.trees.tau,
        2 * sd(d$y),
        moderators = c("x1", "x3")
      ),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    result$restricted <- recordChannels(bc, res)
  }

  # (c) asymmetric glue toggle: update.a on (a and its scale auxiliary
  # drawn), b held at (b0, b1) = (0, 1). Isolates the b-block-fixed routing
  # the both-on scenarios never exercise.
  {
    d <- makeData(n, p, seeds[["glue.data"]])
    set.seed(seeds[["glue.engine"]])
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(
        d$z,
        n.trees.tau,
        2 * sd(d$y),
        update.a = TRUE,
        update.b = FALSE
      ),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    result$glue_toggle <- recordChannels(bc, res)
  }

  # (d) weighted BCF: weights ~ U(0.5, 2) ride the data object into the
  # per-forest residual's w * m^2 weight channel and the glue draws, otherwise
  # unobserved by any gate.
  {
    d <- makeData(n, p, seeds[["weighted.data"]])
    set.seed(seeds[["weighted.weights"]])
    weights <- runif(n, 0.5, 2)
    set.seed(seeds[["weighted.engine"]])
    bc <- dbarts(
      d$x,
      d$y,
      weights = weights,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    result$weighted <- recordChannels(bc, res)
  }

  # (e) setForestBasis: run, swap the treatment forest's basis, run again,
  # record the post-mutation state - the only bitwise guard on the sole
  # basis-mutation route.
  {
    d <- makeData(n, p, seeds[["treatment.data"]])
    set.seed(seeds[["treatment.z2"]])
    z2 <- rbinom(n, 1L, 0.5)
    set.seed(seeds[["treatment.engine"]])
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    bc$setForestBasis(2L, factor(z2))
    res <- bc$run(n.burn, n.samples)
    result$set_treatment <- recordChannels(bc, res)
  }

  # (f) forced whole-matrix setPredictor: run, replace the entire design
  # through the FORCED path - the only predictor mutation a BCF sampler accepts
  # today, and the one that re-routes both forests and collapses any leaf the
  # new codes empty - then run again and record the post-swap state per forest
  # (docs/plans/multiforest-predictor-mutation.md, "The harness this arc
  # needs"). Nothing guarded that loop before. Its seeds are LITERALS kept out
  # of the guarded `seeds` vector above so settingsList() stays identical to
  # the c820227 baseline and the neutrality compare against it still runs (that
  # compare checks only the five scenarios it recorded); the k3counts precedent
  # in multinomial-equivalence.R. This scenario runs after the five above with
  # its own set.seed, so it perturbs none of them. local() rather than the bare
  # block above: it scopes the same reused names without an own-line brace.
  result$set_predictor <- local({
    d <- makeData(n, p, 8006L)
    set.seed(8106L)
    x2 <- matrix(runif(n * p), n, p)
    set.seed(9006L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    bc$setPredictor(x2, forceUpdate = TRUE)
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (g)-(i) the TRANSACTIONAL predictor paths, which a BCF sampler began
  # accepting when the two-phase revalidation widened across forests_
  # (docs/plans/multiforest-predictor-mutation.md, S1). New streams: these
  # paths were refused at the bridge before this tip, so they have no earlier
  # baseline and become the regression floor from here. Each records the
  # engine's verdict beside the draws, so a build that silently flipped an
  # accept into a rollback (or the reverse) fails on the flag rather than only
  # on the post-mutation state. Seeds are LITERALS kept out of the guarded
  # `seeds` vector, as (f)'s are, so settingsList() stays identical to the
  # 33f6fdc baseline and the neutrality compare against it still runs; each
  # runs after the scenarios above with its own set.seed and perturbs none.
  #
  # (g) transactional whole-matrix setPredictor: a jitter of the design sized
  # to be ACCEPTED, so every tree of BOTH forests re-routes against the new
  # codes and the fits rebuild from the recovered leaf parameters.
  result$set_predictor_txn <- local({
    d <- makeData(n, p, 8007L)
    set.seed(8107L)
    x2 <- pmin(pmax(d$x + matrix(rnorm(n * p, 0, 0.005), n, p), 0), 1)
    set.seed(9007L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    accepted <- bc$setPredictor(x2, forceUpdate = FALSE)
    res <- bc$run(n.burn, n.samples)
    c(recordChannels(bc, res), list(accepted = accepted))
  })

  # (h) transactional single-column updatePredictor: the subset the pruning
  # argument is stated over - only the trees splitting on column 3 can veto,
  # and only they are re-routed and rebuilt in the treatment forest. Column 3
  # is the moderator tau is a function of, so tau really does split on it.
  result$update_column_txn <- local({
    d <- makeData(n, p, 8008L)
    set.seed(8108L)
    v <- pmin(pmax(d$x[, 3L] + rnorm(n, 0, 0.02), 0), 1)
    set.seed(9008L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    accepted <- bc$setPredictor(v, 3L)
    res <- bc$run(n.burn, n.samples)
    c(recordChannels(bc, res), list(accepted = accepted))
  })

  # (i) a transactional proposal built to be ROLLED BACK: a two-level
  # replacement column collapses every observation onto two values of the
  # existing grid, which empties leaves in any tree splitting on it, so the
  # whole change reverts and the sampler continues from the pre-proposal
  # state. Gates that the rollback leaves a BCF run bitwise - the widened
  # revalidation touches both forests before it fails, and must leave both
  # as they were.
  result$update_column_reject <- local({
    d <- makeData(n, p, 8009L)
    set.seed(9009L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    accepted <- bc$setPredictor(
      ifelse(seq_len(n) %% 2L == 0L, 0.25, 0.75),
      1L
    )
    res <- bc$run(n.burn, n.samples)
    c(recordChannels(bc, res), list(accepted = accepted))
  })

  # (j)-(k) the PER-OBSERVATION session, which a BCF sampler began accepting
  # when the session's cell guard widened across forests_
  # (docs/plans/multiforest-predictor-mutation.md, S2). New streams, on the
  # same terms as (g)-(i): the path was refused at the bridge before this tip.
  # The verdict channel here is the install MASK itself - the session's answer
  # is per row, not per transaction - so a build that moved one row's decision
  # fails on `installed` rather than only on the post-mutation draws. This is
  # also the only BCF scenario that consumes the engine's scan permutation.
  # Seeds are LITERALS kept out of the guarded `seeds` vector, as (f)-(i)'s
  # are, so settingsList() stays identical to the 938eb81 baseline.
  #
  # (j) the ACCEPT shape: a jitter of the moderator tau is a function of,
  # sized so nearly every row installs, then a second leg so the carried-over
  # tree state matters.
  result$per_observation <- local({
    d <- makeData(n, p, 8010L)
    set.seed(8110L)
    v <- pmin(pmax(d$x[, 3L] + rnorm(n, 0, 0.02), 0), 1)
    set.seed(9010L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    installed <- bc$setPredictor(v, 3L, forceUpdate = "partial")
    res <- bc$run(n.burn, n.samples)
    c(recordChannels(bc, res), list(installed = installed))
  })

  # (k) the DECLINE shape: the two-level replacement (i) rolls a whole
  # transaction back on instead declines row by row, so the recorded mask is
  # the per-row rollback and the sampler continues from a partly installed
  # column - the state the whole-transaction scenarios cannot reach.
  result$per_observation_partial <- local({
    d <- makeData(n, p, 8011L)
    set.seed(9011L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    installed <- bc$setPredictor(
      ifelse(seq_len(n) %% 2L == 0L, 0.25, 0.75),
      1L,
      forceUpdate = "partial"
    )
    res <- bc$run(n.burn, n.samples)
    c(recordChannels(bc, res), list(installed = installed))
  })

  # (l) active-row mask (docs/plans/latent-subset-mask.md) on the shared
  # gaussian response: a BCF chain composes the mask into its
  # GaussianResponse (the sigma df recount) and into composeForestWeights'
  # fan-out across BOTH forests, with no combiner-level code of its own -
  # the base ForestCombiner's setActiveRows is a no-op by design. Exercised
  # mid-chain through $setActiveRows, same shape as (f)'s forced
  # setPredictor. Seeds are LITERAL, kept out of the guarded `seeds` vector
  # as (f)-(k)'s are, so settingsList() stays identical to the a825263
  # baseline and its neutrality compare still runs.
  result$masked <- local({
    d <- makeData(n, p, 8012L)
    set.seed(8112L)
    mask <- as.double(rbinom(n, 1L, 0.75))
    set.seed(9012L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 2 * sd(d$y)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    bc$setActiveRows(mask)
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (m)-(o) the LATENT sub-families (docs/plans/bcf-latent-evidence.md). Four
  # things a gaussian BCF never reaches are live under probit and logistic:
  # the latent refresh runs against the COMBINED location a mu + b_z tau
  # rather than one forest's fits, the amplitude draw consumes the working
  # response and weights (under logistic a Polya-Gamma precision redrawn every
  # sweep), sigma is pinned at exactly 1, and the calibration map's anchor is
  # the link's latent scale - 1 under probit, pi/sqrt(3) under logistic - at a
  # half-Cauchy scale of 1 rather than gaussian's 2. The recorded `sigma`
  # channel is therefore a constant here and pins the pinning: a build that
  # began drawing sigma under a latent family fails on it. Seeds are LITERALS
  # kept out of the guarded `seeds` vector, as (f)-(l)'s are, so settingsList()
  # stays identical to the 80b1c8d4 baseline and its neutrality compare still
  # runs; each runs after the scenarios above with its own set.seed and
  # perturbs none of them.
  #
  # (m) probit: the anchor-1 link, sigma fixed, glue drawn as under gaussian.
  result$latent_probit <- local({
    d <- makeBinaryData(n, p, 8013L, pnorm)
    set.seed(9013L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, 1),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (n) logistic: the anchor moves to pi/sqrt(3) and the amplitude draw's
  # precision becomes a Polya-Gamma variate redrawn every sweep, so this is
  # the only BCF scenario whose glue block consumes that stream. The family is
  # named at the internal route, which writes it into the model copy the
  # bridge reads.
  result$latent_logistic <- local({
    d <- makeBinaryData(n, p, 8014L, plogis)
    set.seed(9014L)
    bc <- dbarts(
      d$x,
      d$y,
      family = "logistic",
      forests = bcfForests(d$z, n.trees.tau, pi / sqrt(3)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (o) weighted logistic: integer counts read as copies, omega ~ PG(w, psi)
  # (docs/design/weighted-logistic.md). The trial-count path is the one latent
  # channel probit cannot reach at all - it refuses any weight other than 0/1
  # - and the one place a two-forest fit carries a non-unit shape parameter
  # into the Polya-Gamma draw and into both forests' residual weights. The
  # host sampler is built AT the logistic family rather than converted, since
  # the weights are validated against the family at creation.
  result$latent_logistic_weighted <- local({
    d <- makeBinaryData(n, p, 8015L, plogis)
    set.seed(8115L)
    weights <- as.double(rpois(n, 2) + 1L)
    set.seed(9015L)
    bc <- dbarts(
      d$x,
      d$y,
      weights = weights,
      family = "logistic",
      forests = bcfForests(d$z, n.trees.tau, pi / sqrt(3)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (o2) binomial rows of 20 to 2,000 trials: those of 100 and more take gamma
  # latents, so that the trees of each forest, and then its amplitudes, are
  # kept or refused as one.
  result$latent_logistic_large <- local({
    d <- makeBinaryData(n, p, 8020L, plogis)
    set.seed(8120L)
    trials <- round(exp(runif(n, log(20), log(2000))))
    successes <- rbinom(n, trials, plogis(2 * d$x[, 1L] - 1 + 0.5 * d$z))
    set.seed(9020L)
    bc <- dbarts(
      d$x,
      cbind(successes, trials - successes),
      family = "logistic",
      forests = bcfForests(d$z, n.trees.tau, pi / sqrt(3)),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (p)-(s) the numeric multiplier and a held forest with no basis
  # (docs/plans/forest-multiplier.md, push 2): a forest whose basis is a dose
  # takes its default from the dose's standard deviation, taken once at
  # creation and recorded with the data. These are the recorded draws a slice
  # that moves the forests' record or folds basis.scale into the data's other
  # records is gated bit for bit against: a scale taken twice, or a record
  # dropped, moves them. Seeds are literals kept out of the guarded `seeds`
  # vector, as (f)-(o)'s are, and each runs after the scenarios above.
  numericForests <- function(d, held = FALSE) {
    list(
      dbarts::dbartsForests$forest(
        amplitude = dbarts::dbartsPriors$student(1),
        sd = 2 * sd(d$y)
      ),
      dbarts::dbartsForests$forest(
        basis = d$dose,
        n.trees = n.trees.tau,
        amplitude = if (held) dbarts::dbartsPriors$fixed()
      )
    )
  }
  makeNumericData <- function(seed) {
    d <- makeData(n, p, seed)
    d$dose <- runif(n, 0, 0.1)
    d$y <- d$y + 20 * d$dose * (1 + 2 * d$x[, 3L])
    d
  }

  # (p) a numeric column at its default
  result$numeric_default <- local({
    d <- makeNumericData(8016L)
    set.seed(9016L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = numericForests(d),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (q) the same through a swap to ten times the column, a copy and a write
  # of twice the default: the copy is handed the recorded scale and runs on
  # it at the default before the write, so the draws read the record
  result$numeric_swap_write_copy <- local({
    d <- makeNumericData(8017L)
    set.seed(9017L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = numericForests(d),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    bc$run(n.burn, n.samples)
    bc$setForestBasis(2L, 10 * d$dose)
    copied <- bc$copy()
    copied$run(n.burn, n.samples)
    doubled <- 2 * unname(copied$getLeafPrior(2L)$sd)
    copied$setForest(2L, sd = doubled)
    res <- copied$run(n.burn, n.samples)
    recordChannels(copied, res)
  })

  # (r) a held numeric column, its coefficient 1
  result$numeric_held <- local({
    d <- makeNumericData(8018L)
    set.seed(9018L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = numericForests(d, held = TRUE),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (s) a held forest with no basis under gaussian, at its default of a
  # quarter of the response's range, beside a drawn factor
  result$held_plain <- local({
    d <- makeData(n, p, 8019L)
    set.seed(9019L)
    bc <- dbarts(
      d$x,
      d$y,
      forests = bcfForests(d$z, n.trees.tau, update.a = FALSE),
      control = makeControl(),
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  # (t) a numeric column of both signs with the residuals in single precision:
  # a forest's weights and working response change with the forest, and a row
  # whose dose is near 0 has a working response far from its fit
  result$numeric_single <- local({
    d <- makeData(n, p, 8020L)
    d$dose <- rnorm(n)
    d$y <- d$y + d$dose * (1 + 2 * d$x[, 3L])
    set.seed(9020L)
    control <- makeControl()
    control@storage <- "single"
    bc <- dbarts(
      d$x,
      d$y,
      forests = numericForests(d),
      control = control,
      n.trees = n.trees.mu
    )
    res <- bc$run(n.burn, n.samples)
    recordChannels(bc, res)
  })

  result
}

settingsList <- function() {
  list(
    quick = quick,
    n.threads = n.threads,
    n.burn = n.burn,
    n.samples = n.samples,
    n.trees.mu = n.trees.mu,
    n.trees.tau = n.trees.tau,
    seeds = seeds
  )
}

if (mode == "record") {
  out.file <- if (length(args) >= 2L) {
    args[[2L]]
  } else {
    "bcf-equivalence-baseline.rds"
  }
  results <- runScenarios()
  meta <- c(
    list(
      rev = system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE),
      date = format(Sys.Date())
    ),
    settingsList()
  )
  saveRDS(list(meta = meta, results = results), out.file)
  cat("wrote BCF baseline for", length(results), "scenarios to", out.file, "\n")
} else if (mode == "compare") {
  if (length(args) < 2L) {
    stop(
      "usage: bcf-equivalence.R compare baseline.rds [--bitwise] [--cross-host]"
    )
  }
  baseline <- readRDS(args[[2L]])
  guarded <- names(settingsList())
  if (!identical(baseline$meta[guarded], settingsList())) {
    stop(
      "baseline was recorded with different settings: ",
      paste(
        guarded,
        vapply(
          baseline$meta[guarded],
          function(v) paste(v, collapse = ","),
          ""
        ),
        sep = "=",
        collapse = "; "
      )
    )
  }

  results <- runScenarios()
  anyFailure <- FALSE
  usedStatistical <- FALSE
  nCompared <- 0L
  nSkipped <- 0L
  for (name in names(baseline$results)) {
    a <- baseline$results[[name]]
    b <- results[[name]]
    # a gate that compares nothing must not pass: a renamed or dropped scenario
    # leaves every channel the baseline recorded for it unchecked
    if (is.null(b)) {
      anyFailure <- TRUE
      nSkipped <- nSkipped + 1L
      cat(sprintf("%-14s skipped (not produced this run) <- FAIL\n", name))
      next
    }
    nCompared <- nCompared + 1L
    # statChannels and snapshotChannels have to partition what the baseline
    # holds. A channel appended at a call site rather than in recordChannels is
    # invisible to a check placed there, so the partition is re-asserted here
    # against the recorded names: a channel added later stops the compare and
    # forces the taxonomy decision instead of silently defaulting to
    # gated-and-red off-host.
    unclassified <- setdiff(
      names(a),
      c("summaries", statChannels, snapshotChannels)
    )
    if (length(unclassified) > 0L) {
      stop(
        "unclassified channel(s) in ",
        name,
        ": ",
        paste(unclassified, collapse = ", ")
      )
    }
    if (crossHost) {
      verdict <- compareCrossHost(
        name,
        a,
        b,
        snapshotChannels,
        crossHostRtol,
        14L
      )
      anyFailure <- anyFailure || verdict$fail
      usedStatistical <- usedStatistical || verdict$decoupled
      next
    }
    channels <- setdiff(names(a), "summaries")
    ok <- vapply(
      channels,
      # values only: row names on the outputs are not draws
      function(ch) identical(unname(a[[ch]]), unname(b[[ch]])),
      logical(1L)
    )
    if (all(ok)) {
      cat(sprintf(
        "%-14s identical (all %d channels: %s)\n",
        name,
        length(channels),
        paste(channels, collapse = ", ")
      ))
      next
    }
    usedStatistical <- TRUE
    # --bitwise removes the statistical fallback for the drawn channels only;
    # a snapshot-only mismatch still gates below via pointMismatch either way.
    statMismatch <- intersect(channels[!ok], statChannels)
    if (bitwise && length(statMismatch) > 0L) {
      anyFailure <- TRUE
      cat(sprintf("%-14s draws not bitwise identical <- FAIL\n", name))
    }
    # summaries is a pure, deterministic reduction of the raw draws-axis
    # channels, so a baseline that predates the field but stores those channels
    # at full shape can still be compared: derive what it did not record.
    aSummaries <- a[["summaries"]]
    if (is.null(aSummaries) && all(statChannels %in% names(a))) {
      aSummaries <- lapply(a[statChannels], drawSummary)
    }
    # Nothing to Welch-z against at all: degrade loudly rather than silently
    # passing a possibly-real divergence.
    if (is.null(aSummaries)) {
      anyFailure <- TRUE
      cat(sprintf(
        "%-14s statistical compare unsupported by this baseline (recorded before summaries)\n",
        name
      ))
      next
    }
    bSummaries <- lapply(b[statChannels], drawSummary)
    # The draws axis is one autocorrelated chain, so the nominal n understates
    # the Monte Carlo error and a seed-only change fails most runs. With both
    # arms' raw draws the z takes essCompare's effective sizes; a baseline
    # that kept only summaries falls back to the nominal denominator.
    haveRaw <- all(statChannels %in% names(a))
    z <- unlist(Map(
      function(sa, sb, ch) {
        # A channel whose shape changed would otherwise recycle into a garbage
        # z rather than erroring.
        stopifnot(length(sa$mean) == length(sb$mean))
        if (haveRaw) {
          essCompare(a[[ch]], b[[ch]])$z
        } else {
          (sa$mean - sb$mean) / sqrt(sa$var / sa$n + sb$var / sb$n)
        }
      },
      aSummaries,
      bSummaries,
      statChannels
    ))
    n.warn <- sum(abs(z) > 3, na.rm = TRUE)
    n.fail <- sum(abs(z) > 4, na.rm = TRUE)
    cat(sprintf(
      "%-14s %d summaries, ESS-adjusted max |z| = %.2f%s%s\n",
      name,
      length(z),
      max(abs(z), na.rm = TRUE),
      if (n.warn > 0L) sprintf(", %d with |z| > 3", n.warn) else "",
      if (n.fail > 0L) sprintf(", %d with |z| > 4 <- FAIL", n.fail) else ""
    ))
    if (n.fail > 0L) {
      anyFailure <- TRUE
      failed <- which(abs(z) > 4)
      cat(
        "  worst offenders:",
        paste0(
          names(z)[failed],
          " (z=",
          round(z[failed], 2L),
          ")",
          collapse = ", "
        ),
        "\n"
      )
    }
    # A NaN or Inf draw makes every z NaN and a max over NaNs report -Inf, so
    # the z-verdict above cannot see one at all. Count them directly.
    gated <- intersect(statChannels, names(a))
    nf <- vapply(
      gated,
      function(ch) c(sum(!is.finite(a[[ch]])), sum(!is.finite(b[[ch]]))),
      numeric(2L)
    )
    if (sum(nf) > 0) {
      anyFailure <- TRUE
      cat(sprintf(
        "%-14s NON-FINITE: %s <- FAIL\n",
        name,
        paste(nonFiniteParts(gated, nf), collapse = ", ")
      ))
    }
    # A mismatch outside statChannels (a point-in-time snapshot, or a
    # transaction's accept/reject verdict) has no draws to Welch-z, so it
    # gates independently of the z-verdict above - never let a clean z-score
    # silently pass a real divergence the z gate cannot see at all.
    pointMismatch <- setdiff(channels[!ok], statChannels)
    if (length(pointMismatch) > 0L) {
      anyFailure <- TRUE
      cat(sprintf(
        "%-14s also MISMATCH in %s (no statistical fallback) <- FAIL\n",
        name,
        paste(pointMismatch, collapse = ", ")
      ))
    }
  }

  cat(sprintf("%d compared / %d skipped\n", nCompared, nSkipped))
  if (anyFailure) {
    quit(status = 1L)
  }
  cat(
    if (crossHost && usedStatistical) {
      "\nOK: every gated BCF channel passed cross-host tier 1, or tier 2 could not distinguish it - a weak bar, so report any decoupled scenario\n"
    } else if (crossHost) {
      "\nOK: every gated BCF channel within the cross-host tier 1 bound (snapshot channels exempt)\n"
    } else if (usedStatistical) {
      "\nOK: every BCF channel identical, or statistically indistinguishable (ESS-adjusted |z| < 4)\n"
    } else {
      "\nOK: every BCF channel bitwise identical across every scenario\n"
    }
  )
} else {
  stop("unknown mode '", mode, "'; use record or compare")
}
