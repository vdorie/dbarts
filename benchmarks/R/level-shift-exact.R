#!/usr/bin/env Rscript

# Exact-posterior gate for the chain view's shared level move
# (drawSharedLevelShift), end to end through the flat C API. A consumer
# compiled against the installed header with the C API helper plays the code
# that runs the BART sampler inside a larger sampler: a random intercept and
# slope over three levels at a fixed covariance Sigma, its effects drawn from
# their Gaussian conditional given the forest's fit in the sweep hook, the
# chain's offset set to them, and then the move, which trades the forest's
# level against the intercepts. The forest's structure is frozen (the
# structure-freezing mixture, after a draw of every tree from the prior), and
# sigma and k are fixed, so the posterior of the occupied leaves on the
# response's scale and the effects b is Gaussian: with D = [A, Z] (A the
# occupied-leaf indicators, Z the effects' design),
#   Lambda = D'D / sigma^2 + blockdiag(1 / s^2 per leaf, Sigma^-1 per level),
#   mean   = Lambda^-1 D'(y - kappa) / sigma^2,
# s the leaf prior's sd in the response's units and kappa the response's
# shift. Compared: the forest's fit at one row, the three intercepts' means,
# and the four sds.
#
# What it checks. The composition: the factor the larger sampler passes, the
# move's draw along the orbit, the chain's offset lowered by S, and the sweep
# that follows. tests/cpp carries the power on the move alone (the orbit
# against its closed form at 4e4 calls); here a move that leaves the chain's
# offset unlowered, or a factor on the wrong scale, moves the joint off its
# posterior (a precision of K / Sigma_11 in place of K (Sigma^-1)_11 reads
# the sds 31 to 54 standard errors out). The larger sampler holds its
# effects on odd sweeps, an identity step, so a larger sampler that does not
# lower its intercepts by S writes an offset the move did not leave and reads
# the sds off too. A chain without the move would still be exact, so the run
# stops if any call after the first returns S = 0: the move must run. What
# it cannot see is the split of the shift across trees: the fit sums over
# them, and the zero-sum step that follows redraws the split. tests/cpp
# carries the split.
#
# The logistic arms. The same move on a logistic sampler, binomial with
# trials, whole counts, one masked row and a user offset centered at 3: one
# row of zero trials, one of count 0 and the masked one are out of the
# likelihood, and they alone fill one leaf, which still moves. Two trees
# drawn from the prior (the draw repeated until at most five leaves are
# occupied, both trees split and one leaf holds exactly the rows out of the
# likelihood) are then frozen, and k is fixed, so the collapsed rescaling
# move does not apply. The larger
# sampler holds random intercepts over three levels at a fixed prior sd and,
# by arm, steps them with three random-walk Metropolis proposals each under
# the exact binomial likelihood given the forest's fit ("logistic", the case
# of a larger sampler on the latents' marginal), or draws them from their
# Gaussian conditional given the Polya-Gamma latents the draw callback
# delivers ("logistic-latent"; every sweep is recorded, so those are the
# chain's current latents). The reference is the posterior of the occupied
# leaves and the intercepts with the latents integrated out, by importance
# sampling from a t_5 at its mode with the inverse Hessian inflated, 4e5
# points; the run stops if the effective sample size falls below 1e5, and
# the reference's own standard errors join the chain's in each z. The
# consumer sees the forest's fit and not its leaves, so the compared
# quantities are the fit of every occupied cell (each distinct pair of
# leaves the rows reach, the cell of the rows out of the likelihood
# included), each intercept and the intercepts' sum, means and sds. The
# offset's center puts the log-odds where the latents' mean moves with them:
# a chain that draws the latents after the trees, which in "logistic" leaves
# the trees conditioned on latents stale after the larger sampler's step,
# reads 13 or more standard errors out there, and 2.5 to 4 at a center of 0.
# In "logistic-latent" that order is valid, every step conditioning on the
# current latents, and the arm passes it.
#
# `logistic large` is the "logistic" arm with every row taking the gamma latents
# of rows of large totals, given which the draws of the trees are one block, kept
# or refused by a ratio. The shift comes ahead of the block and is no part of it,
# and the larger sampler's step conditions on the forest's fit alone, whichever
# trees stand. The table of normals is made worse until 4 to 9 blocks in 10 are
# refused (setGammaRowTestSettings), which leaves the posterior what it was.
# Under `logistic-latent large` the step conditions on the draw's latents. The
# sweep has given no row one: the draw takes each from its conditional at the
# fit that the block and the shift have left.
#
# Sizes. One chain, 20 batches; the standard errors are batch-means errors
# over them, and each statistic must lie within 5 of them: a t_19 tail of
# 8e-5 per statistic, about 6e-4 per run. The sds' errors come from the
# delta method on each batch's first and second moments. Quick mode runs
# the gaussian arm in batches of 2,500 draws after 1,000 of burn-in, in
# seconds; full mode in batches of 25,000. The logistic arms run batches of
# 25,000 in both modes, about 11 seconds each: at 2,500 the latents drawn
# after the trees read 3.7 to 8 standard errors out, not reliably past 5.
#
# Usage: Rscript level-shift-exact.R [quick]
#   [logistic | logistic-latent [large]]

suppressPackageStartupMessages(library(dbarts))
source(system.file("common", "capiConsumer.R", package = "dbarts"))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
large <- "large" %in% args
arm <- setdiff(args, c("quick", "large"))
if (length(arm) == 0L) {
  arm <- "gaussian"
}
if (
  length(arm) != 1L ||
    !arm %in% c("logistic", "logistic-latent", "gaussian") ||
    (large && arm == "gaussian")
) {
  stop(
    "usage: level-shift-exact.R [quick] [logistic | logistic-latent [large]]"
  )
}

numBatches <- 20L
batchSize <- if (quick && arm == "gaussian") 2500L else 25000L
burnIn <- 1000L
zBound <- 5
engineSeed <- 20261211L
hostSeed <- 20261212

# ---- shared by the arms ----

missingTool <- capiToolchainMissing()
if (!is.null(missingTool)) {
  stop("the gate's consumer cannot be built: ", missingTool)
}
# the consumer, compiled against the installed header
buildHost <- function(source) {
  buildDir <- tempfile("level-shift-exact")
  dir.create(buildDir)
  writeLines(source, file.path(buildDir, "host.c"))
  writeLines(
    sprintf(
      'PKG_CPPFLAGS = -I"%s"',
      system.file("include", package = "dbarts")
    ),
    file.path(buildDir, "Makevars")
  )
  dyn.load(compileCapiSource(buildDir, "host.c", "the gate's host"))
}

# each row's leaf in each tree, from the frozen structures
routeLeaves <- function(trees, x, numTrees) {
  leaves <- matrix(0L, nrow(x), numTrees)
  for (t in seq_len(numTrees)) {
    rows <- trees[trees$tree == t, ]
    descend <- function(pos, members) {
      if (rows$var[pos] == -1L) {
        leaves[members, t] <<- pos
        return(pos + 1L)
      }
      left <- x[members, rows$var[pos]] <= rows$value[pos]
      nextPos <- descend(pos + 1L, members[left])
      descend(nextPos, members[!left])
    }
    descend(1L, seq_len(nrow(x)))
  }
  leaves
}
structureOf <- function(trees) {
  internal <- trees$var != -1L
  list(trees$tree, trees$var, ifelse(internal, trees$value, 0))
}

# Each recorded quantity's mean and sd against the exact ones, z-scored on
# batch-means standard errors and, where the reference is itself a Monte
# Carlo estimate, its own standard errors too. Prints a line per quantity and
# returns whether any failed.
compareDraws <- function(
  record,
  labels,
  exactMean,
  exactSd,
  exactMeanSe = 0,
  exactSdSe = 0
) {
  batch <- rep(seq_len(numBatches), each = batchSize)
  exactMeanSe <- rep_len(exactMeanSe, length(labels))
  exactSdSe <- rep_len(exactSdSe, length(labels))
  anyFailure <- FALSE
  for (q in seq_along(labels)) {
    draws <- record[q, ]
    first <- tapply(draws, batch, mean)
    second <- tapply(draws^2, batch, mean)
    mean1 <- mean(first)
    sd1 <- sqrt(mean(second) - mean1^2)
    meanSe <- sd(first) / sqrt(numBatches)
    # the delta method: sd = sqrt(m2 - m1^2) moves by (dm2 - 2 m1 dm1) / (2 sd)
    sdSe <- sd((second - 2 * mean1 * first) / (2 * sd1)) / sqrt(numBatches)
    zMean <- (mean1 - exactMean[q]) / sqrt(meanSe^2 + exactMeanSe[q]^2)
    zSd <- (sd1 - exactSd[q]) / sqrt(sdSe^2 + exactSdSe[q]^2)
    failed <- abs(zMean) > zBound || abs(zSd) > zBound
    anyFailure <- anyFailure || failed
    cat(sprintf(
      "  %-22s mean %9.5f exact %9.5f z %6.2f | sd %8.5f exact %8.5f z %6.2f%s\n",
      labels[q],
      mean1,
      exactMean[q],
      zMean,
      sd1,
      exactSd[q],
      zSd,
      if (failed) "  FAIL" else ""
    ))
  }
  anyFailure
}

# ---- the logistic arms ----

logisticHostSource <- r"(
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#define DBARTS_USE_STUBS
#include <dbarts/dbarts.h>

#include <math.h>
#include <stdint.h>
#include <string.h>

/* Random intercepts b over K levels at a fixed prior sd on a logistic
 * sampler. A row is in the likelihood where inLikelihood is 1. offset is the
 * chain's offset as this sampler knows it, fit the forest's fit at the last
 * draw and omega the latents that draw carried. */
typedef struct {
  size_t n, K, burnIn, numDraws, numCells;
  int givenLatents;
  const int *level, *cellRow;
  const double *successes, *trials, *counts, *inLikelihood, *userOffset;
  double priorSd, stepSize;
  double *b, *offset, *fit, *omega, *record;
  int hasDraw, stalled;
  /* the first call that failed, 0 for none: 1 the offset write, 2 the
   * level move, 3 a draw without its latents; and the status it answered */
  int failed, failedStatus;
  size_t calls, proposed, accepted;
  uint64_t state;
} host;

static host theHost;

/* splitmix64, then Box-Muller: a generator of the host's own, so its draws
 * are the same on every platform */
static double uniform(host* h) {
  uint64_t z = (h->state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  z ^= z >> 31;
  return ((double) (z >> 11) + 0.5) / 9007199254740992.0;
}
static double normal(host* h) {
  double u = uniform(h), v = uniform(h);
  return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

static double logOnePlusExp(double x) {
  return x > 0.0 ? x + log1p(exp(-x)) : log1p(exp(x));
}

/* the binomial log-likelihood of level j's rows at intercept bj, less its
 * constants */
static double levelLogLikelihood(const host* h, size_t j, double bj) {
  double sum = 0.0;
  for (size_t i = 0; i < h->n; ++i) {
    if ((size_t) h->level[i] != j || h->inLikelihood[i] == 0.0) continue;
    double psi = h->fit[i] + h->userOffset[i] + bj;
    sum += h->counts[i] *
           (h->successes[i] * psi - h->trials[i] * logOnePlusExp(psi));
  }
  return sum;
}

static int hostSweep(void* context, dbarts_chain_view* view, size_t sweep,
                     int isBurnIn) {
  host* h = (host*) context;
  double priorPrecision = 1.0 / (h->priorSd * h->priorSd);
  double precision, location = 0.0, S;
  int status;
  /* odd sweeps hold the effects, an identity step, so the offset set below
   * is the one the last sweep left only if that sweep lowered them by S */
  int hold = sweep % 2 == 1;
  (void) isBurnIn;
  if (!h->hasDraw) return 0;
  for (size_t j = 0; j < h->K && !hold; ++j) {
    if (h->givenLatents) {
      /* given the latents, row i's term is exp(kappa_i psi_i - omega_i
       * psi_i^2 / 2) with kappa_i = q_i (y_i - n_i / 2): b_j is Gaussian,
       * precision 1 / sd^2 + sum omega_i and mean
       * sum (kappa_i - omega_i (fit_i + o_i)) over that */
      double p = priorPrecision, r = 0.0;
      for (size_t i = 0; i < h->n; ++i) {
        if ((size_t) h->level[i] != j || h->inLikelihood[i] == 0.0) continue;
        double kappa = h->counts[i] * (h->successes[i] - 0.5 * h->trials[i]);
        p += h->omega[i];
        r += kappa - h->omega[i] * (h->fit[i] + h->userOffset[i]);
      }
      h->b[j] = r / p + normal(h) / sqrt(p);
      continue;
    }
    /* random-walk Metropolis under the exact likelihood, the latents
     * integrated out */
    for (int step = 0; step < 3; ++step) {
      double current = h->b[j], proposal = current + h->stepSize * normal(h);
      double logRatio = levelLogLikelihood(h, j, proposal) -
                        levelLogLikelihood(h, j, current) -
                        0.5 * priorPrecision *
                          (proposal * proposal - current * current);
      ++h->proposed;
      if (log(uniform(h)) < logRatio) {
        h->b[j] = proposal;
        ++h->accepted;
      }
    }
  }
  for (size_t i = 0; i < h->n; ++i)
    h->offset[i] = h->userOffset[i] + h->b[h->level[i]];
  if ((status = view->setOffset(view, h->offset)) != DBARTS_OK) {
    h->failed = 1;
    h->failedStatus = status;
    return -1;
  }
  /* lowering every intercept by d: their prior gives d precision K / sd^2
   * and location the intercepts' mean */
  precision = (double) h->K * priorPrecision;
  for (size_t j = 0; j < h->K; ++j) location += h->b[j];
  location /= (double) h->K;
  status = view->drawSharedLevelShift(view, precision, location, &S);
  if (status != DBARTS_OK) {
    h->failed = 2;
    h->failedStatus = status;
    return -1;
  }
  /* a move that runs never returns exactly 0; the first call is spared */
  if (h->calls++ > 0 && S == 0.0) {
    h->stalled = 1;
    return 1;
  }
  for (size_t j = 0; j < h->K; ++j) h->b[j] -= S;
  for (size_t i = 0; i < h->n; ++i) h->offset[i] -= S;
  return 0;
}

static int hostDraw(void* context, const dbarts_draw* draw) {
  host* h = (host*) context;
  /* train is the log-odds, the chain's offset included */
  for (size_t i = 0; i < h->n; ++i) h->fit[i] = draw->train[i] - h->offset[i];
  if (h->givenLatents) {
    if (draw->latents == NULL) {
      h->failed = 3;
      return -1;
    }
    memcpy(h->omega, draw->latents, h->n * sizeof(double));
  }
  h->hasDraw = 1;
  if (draw->drawIndex >= h->burnIn) {
    double* out = h->record + (h->numCells + h->K) * (draw->drawIndex - h->burnIn);
    for (size_t c = 0; c < h->numCells; ++c) out[c] = h->fit[h->cellRow[c]];
    for (size_t j = 0; j < h->K; ++j) out[h->numCells + j] = h->b[j];
  }
  return 0;
}

/* burnIn + numDraws sweeps, each a saved draw, so the hook runs from the
 * first; levels and cell rows are 0-based, K the levels' count. The fit at
 * each cell's row and the K intercepts after each of the
 * last numDraws, (numCells + K) x numDraws, with attributes failed and
 * failedStatus (above), stalled and accepted (the Metropolis acceptance
 * rate) */
SEXP level_gate_logistic_run(SEXP ptrExpr, SEXP successesExpr,
                             SEXP trialsExpr, SEXP countsExpr,
                             SEXP inLikelihoodExpr, SEXP offsetExpr,
                             SEXP levelExpr, SEXP cellRowExpr,
                             SEXP priorSdExpr, SEXP stepSizeExpr,
                             SEXP givenLatentsExpr, SEXP burnInExpr,
                             SEXP numDrawsExpr, SEXP seedExpr) {
  dbarts_sampler* sampler = (dbarts_sampler*) R_ExternalPtrAddr(ptrExpr);
  host* h = &theHost;
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP record;
  h->n = (size_t) XLENGTH(successesExpr);
  h->level = INTEGER(levelExpr);
  h->K = 0;
  for (size_t i = 0; i < h->n; ++i)
    if ((size_t) h->level[i] + 1 > h->K) h->K = (size_t) h->level[i] + 1;
  h->numCells = (size_t) XLENGTH(cellRowExpr);
  h->burnIn = (size_t) Rf_asInteger(burnInExpr);
  h->numDraws = (size_t) Rf_asInteger(numDrawsExpr);
  h->givenLatents = Rf_asLogical(givenLatentsExpr);
  h->successes = REAL(successesExpr);
  h->trials = REAL(trialsExpr);
  h->counts = REAL(countsExpr);
  h->inLikelihood = REAL(inLikelihoodExpr);
  h->userOffset = REAL(offsetExpr);
  h->cellRow = INTEGER(cellRowExpr);
  h->priorSd = Rf_asReal(priorSdExpr);
  h->stepSize = Rf_asReal(stepSizeExpr);
  h->b = (double*) R_alloc(h->K, sizeof(double));
  h->offset = (double*) R_alloc(h->n, sizeof(double));
  h->fit = (double*) R_alloc(h->n, sizeof(double));
  h->omega = (double*) R_alloc(h->n, sizeof(double));
  for (size_t j = 0; j < h->K; ++j) h->b[j] = 0.0;
  for (size_t i = 0; i < h->n; ++i) h->offset[i] = h->userOffset[i];
  h->hasDraw = h->failed = h->failedStatus = h->stalled = 0;
  h->calls = h->proposed = h->accepted = 0;
  h->state = (uint64_t) Rf_asReal(seedExpr);
  record = PROTECT(Rf_allocMatrix(REALSXP, (int) (h->numCells + h->K),
                                  (int) h->numDraws));
  h->record = REAL(record);
  DBARTS_R_CHECK(dbarts_sampler_setSweepHook(sampler, &hostSweep, h));
  DBARTS_R_CHECK(dbarts_sampler_setDrawCallback(
    sampler, &hostDraw, h,
    DBARTS_DRAW_TRAIN | (h->givenLatents ? DBARTS_DRAW_LATENTS : 0u)));
  DBARTS_R_CHECK(
    dbarts_sampler_run(sampler, 0, h->burnIn + h->numDraws, &results));
  DBARTS_R_CHECK(dbarts_sampler_setSweepHook(sampler, NULL, NULL));
  DBARTS_R_CHECK(dbarts_sampler_setDrawCallback(sampler, NULL, NULL, 0));
  Rf_setAttrib(record, Rf_install("failed"), Rf_ScalarInteger(h->failed));
  Rf_setAttrib(record, Rf_install("failedStatus"),
               Rf_ScalarInteger(h->failedStatus));
  Rf_setAttrib(record, Rf_install("stalled"), Rf_ScalarLogical(h->stalled));
  Rf_setAttrib(record, Rf_install("accepted"),
               Rf_ScalarReal(h->proposed > 0 ? (double) h->accepted /
                                                 (double) h->proposed
                                             : NA_REAL));
  UNPROTECT(1);
  return record;
}
)"

# The omega-marginal posterior of the occupied leaves and the intercepts, by
# importance sampling: a t_5 proposal at the mode with covariance
# inflate^2 H^-1, H the negative Hessian there (the log posterior is
# concave, so Newton's method finds the mode). D is the design over the rows
# in the likelihood, y their successes, n their trials, q their counts and
# o their offsets; functionals holds one quantity per column. Returns each
# quantity's mean and sd and their standard errors, and the effective sample
# size.
importanceReference <- function(
  D,
  y,
  n,
  q,
  o,
  priorPrecision,
  functionals,
  numPoints = 400000L,
  inflate = 1.2,
  df = 5
) {
  theta <- rep(0, ncol(D))
  for (iteration in seq_len(100L)) {
    psi <- drop(D %*% theta) + o
    p <- plogis(psi)
    gradient <- drop(crossprod(D, q * (y - n * p))) - priorPrecision * theta
    H <- crossprod(D * (q * n * p * (1 - p)), D) + diag(priorPrecision)
    step <- solve(H, gradient)
    theta <- theta + step
    if (max(abs(step)) < 1e-12) break
  }
  stopifnot(max(abs(step)) < 1e-10)
  R <- chol(H) / inflate
  P <- ncol(D)
  chunk <- 50000L
  logRatio <- numeric(0L)
  values <- matrix(0, 0L, ncol(functionals))
  for (start in seq(1L, numPoints, by = chunk)) {
    m <- min(chunk, numPoints - start + 1L)
    z <- matrix(rnorm(P * m), P, m)
    scale <- sqrt(rchisq(m, df) / df)
    # theta = mode + R^-1 z / scale, R'R = H / inflate^2
    points <- theta + backsolve(R, z) / rep(scale, each = P)
    psi <- D %*% points + o
    logLik <- colSums(
      q * (y * psi - n * (pmax(psi, 0) + log1p(exp(-abs(psi)))))
    )
    logPrior <- -0.5 * colSums(priorPrecision * points^2)
    # the t_5 density up to its constant, in the whitened coordinates
    logProposal <- -0.5 * (df + P) * log1p(colSums(z^2) / scale^2 / df)
    logRatio <- c(logRatio, logLik + logPrior - logProposal)
    values <- rbind(values, crossprod(points, functionals))
  }
  w <- exp(logRatio - max(logRatio))
  w <- w / sum(w)
  ess <- 1 / sum(w^2)
  means <- colSums(w * values)
  centered <- sweep(values, 2L, means)
  sds <- sqrt(colSums(w * centered^2))
  # self-normalized estimates: var(sum w g) = sum w^2 (g - mean)^2
  meanSe <- sqrt(colSums(w^2 * centered^2))
  sdInfluence <- sweep(centered^2, 2L, sds^2) /
    rep(2 * sds, each = nrow(values))
  sdSe <- sqrt(colSums(w^2 * sdInfluence^2))
  list(mean = means, sd = sds, meanSe = meanSe, sdSe = sdSe, ess = ess)
}

runLogisticArm <- function(givenLatents) {
  hostLib <- buildHost(logisticHostSource)

  # ---- the design ----
  set.seed(20261213L)
  n <- 36L
  K <- 3L
  m <- 2L
  k <- 2
  priorSd <- 0.6
  out <- 34:36 # count 0, zero trials, masked
  x <- cbind(
    c(rep(c(0.05, 0.25, 0.45, 0.65, 0.85), length.out = 33L), rep(0.95, 3L)),
    runif(n)
  )
  level <- rep(seq_len(K), length.out = n)
  userOffset <- 3 + 0.3 * sin(seq_len(n))
  trials <- rep(c(1, 2, 3, 4), length.out = n)
  counts <- rep(c(1, 1, 2), length.out = n)
  counts[out[1L]] <- 0
  trials[out[2L]] <- 0
  active <- rep(1, n)
  active[out[3L]] <- 0
  inLikelihood <- as.double(counts > 0 & trials > 0 & active > 0)
  intercepts <- rnorm(K, 0, priorSd)
  truth <- 1.2 * (x[, 1L] > 0.5) - 0.6 + 0.5 * x[, 2L]
  successes <- rbinom(n, trials, plogis(truth + intercepts[level] + userOffset))

  sampler <- suppressWarnings(dbarts(
    x,
    cbind(successes, trials - successes),
    weights = counts,
    offset = userOffset,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = engineSeed,
      proposal.probs = c(
        birth_death = 0,
        swap = 0,
        change = 0,
        perturb = 0,
        rule_gibbs = 0,
        birth = 0.5
      )
    ),
    n.trees = m,
    leaf.prior = normal(k = k),
    family = "logistic",
    base = 0.95,
    power = 2
  ))
  sampler$setActiveRows(active)
  if (large) {
    dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = 2.5)
  }
  calibration <- sampler$getLeafPrior()
  stopifnot(
    all(sampler$getK() == k),
    calibration$response.scale == 1,
    calibration$response.shift == 0
  )
  leafSd <- calibration$k.scale / (k * sqrt(m))

  # the frozen structures: a prior draw of every tree, repeated until at most
  # five leaves are occupied, both trees split, and one leaf holds exactly
  # the rows out of the likelihood
  found <- FALSE
  for (attempt in seq_len(2000L)) {
    sampler$sampleTreesFromPrior(updateState = FALSE)
    treesBefore <- sampler$getTrees(current = TRUE)
    leaves <- routeLeaves(treesBefore, x, m)
    occupied <- vapply(
      seq_len(m),
      function(t) length(unique(leaves[, t])),
      integer(1L)
    )
    holdsOut <- any(vapply(
      seq_len(m),
      function(t) {
        any(vapply(
          unique(leaves[, t]),
          function(l) setequal(which(leaves[, t] == l), out),
          logical(1L)
        ))
      },
      logical(1L)
    ))
    if (sum(occupied) <= 5L && all(occupied >= 2L) && holdsOut) {
      found <- TRUE
      break
    }
  }
  if (!found) {
    stop("no prior draw of the trees met the design")
  }
  A <- do.call(
    cbind,
    lapply(seq_len(m), function(t) {
      outer(leaves[, t], sort(unique(leaves[, t])), "==") * 1
    })
  )
  L <- ncol(A)
  # the cells: each distinct pair of leaves the rows reach, at its first row
  cellRow <- which(!duplicated(leaves))
  numCells <- length(cellRow)

  # ---- the reference ----
  Z <- outer(level, seq_len(K), "==") * 1
  rowsIn <- inLikelihood == 1
  functionals <- cbind(
    rbind(t(A[cellRow, , drop = FALSE]), matrix(0, K, numCells)),
    rbind(matrix(0, L, K), diag(K)),
    c(rep(0, L), rep(1, K))
  )
  reference <- importanceReference(
    cbind(A, Z)[rowsIn, , drop = FALSE],
    successes[rowsIn],
    trials[rowsIn],
    counts[rowsIn],
    userOffset[rowsIn],
    c(rep(1 / leafSd^2, L), rep(1 / priorSd^2, K)),
    functionals
  )
  if (reference$ess < 1e5) {
    stop(sprintf(
      "the importance sample's effective size is %.0f, under 1e5",
      reference$ess
    ))
  }

  # ---- the run ----
  numDraws <- numBatches * batchSize
  started <- proc.time()[3L]
  record <- .Call(
    getNativeSymbolInfo("level_gate_logistic_run", hostLib),
    sampler$getPointer(),
    as.double(successes),
    as.double(trials),
    as.double(counts),
    inLikelihood,
    as.double(userOffset),
    as.integer(level - 1L),
    as.integer(cellRow - 1L),
    priorSd,
    1.0,
    givenLatents,
    burnIn,
    numDraws,
    hostSeed
  )
  elapsed <- proc.time()[3L] - started
  failed <- attr(record, "failed")
  if (failed == 3L) {
    stop("a draw carried no latents")
  }
  if (failed != 0L) {
    stop(sprintf(
      "%s answered status %d",
      c("the chain view's offset write", "the shared level move")[failed],
      attr(record, "failedStatus")
    ))
  }
  if (isTRUE(attr(record, "stalled"))) {
    stop(
      "the shared level move returned S = 0 after its first call: it never ran"
    )
  }
  treesAfter <- sampler$getTrees(current = TRUE)
  stopifnot(
    identical(structureOf(treesBefore), structureOf(treesAfter)),
    all(sampler$getK() == k)
  )
  acceptance <- attr(record, "accepted")
  if (large) {
    blocks <- dbarts:::gammaBlockCounts(sampler)
    refused <- blocks[, "refused"] / blocks[, "blocks"]
    cat(sprintf("blocks refused: %.3f\n", refused))
    if (!(refused > 0.4 && refused < 0.9)) {
      stop("the share of the blocks refused is not what the arm is for")
    }
  }
  record <- rbind(
    record,
    colSums(record[numCells + seq_len(K), , drop = FALSE])
  )

  # ---- the comparison ----
  labels <- c(
    sprintf("fit, cell at row %d", cellRow),
    sprintf("intercept, level %d", seq_len(K)),
    "intercepts' sum"
  )
  cat(sprintf(
    "level-shift-exact %s: %d occupied leaves over %d trees, %d cells (rows %s out of the likelihood alone in one leaf), %d batches x %d draws after %d, %.1f s%s; reference effective size %.0f\n",
    arm,
    L,
    m,
    numCells,
    paste(out, collapse = ", "),
    numBatches,
    batchSize,
    burnIn,
    elapsed,
    if (givenLatents) {
      ""
    } else {
      sprintf(", acceptance %.2f", acceptance)
    },
    reference$ess
  ))
  compareDraws(
    record,
    labels,
    reference$mean,
    reference$sd,
    reference$meanSe,
    reference$sdSe
  )
}

if (arm != "gaussian") {
  if (runLogisticArm(arm == "logistic-latent")) {
    cat("\nFAIL: the shared level move deviates from the exact posterior\n")
    quit(status = 1L)
  }
  cat("\nOK: the shared level move matches the exact posterior\n")
  quit(status = 0L)
}

# ---- the consumer: the larger sampler, in C against the installed header ----

hostSource <- r"(
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#define DBARTS_USE_STUBS
#include <dbarts/dbarts.h>

#include <math.h>
#include <stdint.h>

/* A random intercept and slope over K levels at a fixed covariance, the
 * effects b_j = (b_j0, b_j1) row-major in b. offset is the chain's offset as
 * this sampler knows it, fit the forest's fit at the last draw. */
typedef struct {
  size_t n, K, row, burnIn, numDraws;
  const int* level;
  const double *slope, *y;
  double sigma, Sinv[4];
  double *b, *offset, *fit, *record;
  int hasDraw, failed, stalled;
  size_t calls;
  uint64_t state;
} host;

static host theHost;

/* splitmix64, then Box-Muller: a generator of the host's own, so its draws
 * are the same on every platform */
static double uniform(host* h) {
  uint64_t z = (h->state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  z ^= z >> 31;
  return ((double) (z >> 11) + 0.5) / 9007199254740992.0;
}
static double normal(host* h) {
  double u = uniform(h), v = uniform(h);
  return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

static int hostSweep(void* context, dbarts_chain_view* view, size_t sweep,
                     int isBurnIn) {
  host* h = (host*) context;
  double s2 = h->sigma * h->sigma, precision, location = 0.0, S;
  /* odd sweeps hold the effects, an identity step, so the offset set below
   * is the one the last sweep left only if that sweep lowered them by S */
  int hold = sweep % 2 == 1;
  (void) isBurnIn;
  if (!h->hasDraw) return 0;
  /* each level's effects given the forest's fit: precision
   * P = Sigma^-1 + X'X / sigma^2, mean P^-1 X'r / sigma^2 */
  for (size_t j = 0; j < h->K && !hold; ++j) {
    double xx0 = 0.0, xx1 = 0.0, xx2 = 0.0, xr0 = 0.0, xr1 = 0.0;
    for (size_t i = 0; i < h->n; ++i) {
      if ((size_t) h->level[i] != j) continue;
      double r = h->y[i] - h->fit[i], s = h->slope[i];
      xx0 += 1.0;
      xx1 += s;
      xx2 += s * s;
      xr0 += r;
      xr1 += s * r;
    }
    double p00 = h->Sinv[0] + xx0 / s2, p01 = h->Sinv[1] + xx1 / s2,
           p11 = h->Sinv[3] + xx2 / s2;
    double det = p00 * p11 - p01 * p01;
    double m0 = (p11 * xr0 - p01 * xr1) / (s2 * det);
    double m1 = (p00 * xr1 - p01 * xr0) / (s2 * det);
    /* P = L L', b = m + L'^-1 e */
    double l00 = sqrt(p00), l10 = p01 / l00, l11 = sqrt(p11 - l10 * l10);
    double e0 = normal(h), e1 = normal(h);
    double u1 = e1 / l11, u0 = (e0 - l10 * u1) / l00;
    h->b[2 * j] = m0 + u0;
    h->b[2 * j + 1] = m1 + u1;
  }
  for (size_t i = 0; i < h->n; ++i)
    h->offset[i] = h->b[2 * h->level[i]] + h->b[2 * h->level[i] + 1] * h->slope[i];
  if (view->setOffset(view, h->offset) != DBARTS_OK) {
    h->failed = 1;
    return -1;
  }
  /* lowering every intercept by d: the effects' prior gives d precision
   * K e1'Sigma^-1 e1 and location sum_j e1'Sigma^-1 b_j over that */
  precision = (double) h->K * h->Sinv[0];
  for (size_t j = 0; j < h->K; ++j)
    location += h->Sinv[0] * h->b[2 * j] + h->Sinv[1] * h->b[2 * j + 1];
  location /= precision;
  if (view->drawSharedLevelShift(view, precision, location, &S) != DBARTS_OK) {
    h->failed = 1;
    return -1;
  }
  /* a move that runs never returns exactly 0; the first call is spared */
  if (h->calls++ > 0 && S == 0.0) {
    h->stalled = 1;
    return 1;
  }
  for (size_t j = 0; j < h->K; ++j) h->b[2 * j] -= S;
  for (size_t i = 0; i < h->n; ++i) h->offset[i] -= S;
  return 0;
}

static int hostDraw(void* context, const dbarts_draw* draw) {
  host* h = (host*) context;
  /* train carries the chain's offset */
  for (size_t i = 0; i < h->n; ++i) h->fit[i] = draw->train[i] - h->offset[i];
  h->hasDraw = 1;
  if (draw->drawIndex >= h->burnIn) {
    double* out = h->record + 4 * (draw->drawIndex - h->burnIn);
    out[0] = h->fit[h->row];
    for (size_t j = 0; j < 3; ++j) out[j + 1] = h->b[2 * j];
  }
  return 0;
}

/* burnIn + numDraws sweeps, each a saved draw, so the hook runs from the
 * first; the forest's fit at row and the three intercepts after each of the
 * last numDraws, 4 x numDraws, with attribute failed */
SEXP level_gate_run(SEXP ptrExpr, SEXP yExpr, SEXP levelExpr, SEXP slopeExpr,
                    SEXP sigmaExpr, SEXP SinvExpr, SEXP rowExpr,
                    SEXP burnInExpr, SEXP numDrawsExpr, SEXP seedExpr) {
  dbarts_sampler* sampler = (dbarts_sampler*) R_ExternalPtrAddr(ptrExpr);
  host* h = &theHost;
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP record;
  h->n = (size_t) XLENGTH(yExpr);
  h->K = 3;
  h->row = (size_t) Rf_asInteger(rowExpr);
  h->burnIn = (size_t) Rf_asInteger(burnInExpr);
  h->numDraws = (size_t) Rf_asInteger(numDrawsExpr);
  h->y = REAL(yExpr);
  h->level = INTEGER(levelExpr);
  h->slope = REAL(slopeExpr);
  h->sigma = Rf_asReal(sigmaExpr);
  for (int k = 0; k < 4; ++k) h->Sinv[k] = REAL(SinvExpr)[k];
  h->b = (double*) R_alloc(2 * h->K, sizeof(double));
  h->offset = (double*) R_alloc(h->n, sizeof(double));
  h->fit = (double*) R_alloc(h->n, sizeof(double));
  for (size_t k = 0; k < 2 * h->K; ++k) h->b[k] = 0.0;
  for (size_t i = 0; i < h->n; ++i) h->offset[i] = 0.0;
  h->hasDraw = h->failed = h->stalled = 0;
  h->calls = 0;
  h->state = (uint64_t) Rf_asReal(seedExpr);
  record = PROTECT(Rf_allocMatrix(REALSXP, 4, (int) h->numDraws));
  h->record = REAL(record);
  DBARTS_R_CHECK(dbarts_sampler_setSweepHook(sampler, &hostSweep, h));
  DBARTS_R_CHECK(
    dbarts_sampler_setDrawCallback(sampler, &hostDraw, h, DBARTS_DRAW_TRAIN));
  DBARTS_R_CHECK(
    dbarts_sampler_run(sampler, 0, h->burnIn + h->numDraws, &results));
  DBARTS_R_CHECK(dbarts_sampler_setSweepHook(sampler, NULL, NULL));
  DBARTS_R_CHECK(dbarts_sampler_setDrawCallback(sampler, NULL, NULL, 0));
  Rf_setAttrib(record, Rf_install("failed"), Rf_ScalarLogical(h->failed));
  Rf_setAttrib(record, Rf_install("stalled"), Rf_ScalarLogical(h->stalled));
  UNPROTECT(1);
  return record;
}
)"

hostLib <- buildHost(hostSource)

# ---- the design ----

set.seed(20261210L)
n <- 60L
K <- 3L
m <- 3L
k <- 2
sigma <- 0.5
nodeScale <- 0.5 # gaussian leaf.scale
x <- matrix(runif(n * 2L), n, 2L)
level <- rep(seq_len(K), length.out = n)
slope <- rnorm(n)
Sigma <- matrix(c(0.36, 0.12, 0.12, 0.16), 2L, 2L)
Sinv <- solve(Sigma)
effects <- t(chol(Sigma)) %*% matrix(rnorm(2L * K), 2L, K)
y <- 2 *
  x[, 1L] -
  x[, 2L]^2 +
  effects[1L, level] +
  effects[2L, level] * slope +
  rnorm(n, 0, sigma)

sampler <- dbarts(
  x,
  y,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = engineSeed,
    proposal.probs = c(
      birth_death = 0,
      swap = 0,
      change = 0,
      perturb = 0,
      rule_gibbs = 0,
      birth = 0.5
    )
  ),
  n.trees = m,
  leaf.prior = normal(k = k),
  # fixed() pins the residual variance
  family = gaussian(sigma = fixed(sigma^2)),
  base = 0.95,
  power = 0.8
)
sampler$sampleTreesFromPrior(updateState = FALSE)

# the transform and leaf prior in force are the ones the reference assumes
calibration <- sampler$getLeafPrior()
yRange <- max(y) - min(y)
kappa <- min(y) + 0.5 * yRange
stopifnot(
  all(sampler$getK() == k),
  isTRUE(all.equal(calibration$response.scale, yRange)),
  isTRUE(all.equal(calibration$response.shift, kappa)),
  isTRUE(all.equal(calibration$k.scale, nodeScale * yRange))
)
leafSd <- nodeScale * yRange / (k * sqrt(m))

treesBefore <- sampler$getTrees(current = TRUE)
leaves <- routeLeaves(treesBefore, x, m)
A <- do.call(
  cbind,
  lapply(seq_len(m), function(t) {
    occupied <- sort(unique(leaves[, t]))
    outer(leaves[, t], occupied, "==") * 1
  })
)
splitTrees <- sum(vapply(
  seq_len(m),
  function(t) length(unique(leaves[, t])) > 1L,
  logical(1L)
))
stopifnot(splitTrees >= 2L)

# ---- the closed form ----

Z <- matrix(0, n, 2L * K)
for (i in seq_len(n)) {
  Z[i, 2L * level[i] - 1L] <- 1
  Z[i, 2L * level[i]] <- slope[i]
}
D <- cbind(A, Z)
L <- ncol(A)
priorPrecision <- matrix(0, L + 2L * K, L + 2L * K)
diag(priorPrecision)[seq_len(L)] <- 1 / leafSd^2
priorPrecision[L + seq_len(2L * K), L + seq_len(2L * K)] <- kronecker(
  diag(K),
  Sinv
)
Lambda <- crossprod(D) / sigma^2 + priorPrecision
covariance <- solve(Lambda)
posteriorMean <- drop(covariance %*% crossprod(D, y - kappa)) / sigma^2
row <- 1L
leafRow <- c(A[row, ], rep(0, 2L * K))
intercepts <- L + 2L * seq_len(K) - 1L
exactMean <- c(
  kappa + sum(leafRow * posteriorMean),
  posteriorMean[intercepts]
)
exactSd <- sqrt(c(
  drop(leafRow %*% covariance %*% leafRow),
  diag(covariance)[intercepts]
))

# ---- the run ----

numDraws <- numBatches * batchSize
started <- proc.time()[3L]
record <- .Call(
  getNativeSymbolInfo("level_gate_run", hostLib),
  sampler$getPointer(),
  as.double(y),
  as.integer(level - 1L),
  as.double(slope),
  sigma,
  as.double(Sinv),
  as.integer(row - 1L),
  burnIn,
  numDraws,
  hostSeed
)
elapsed <- proc.time()[3L] - started
stopifnot(!isTRUE(attr(record, "failed")))
if (isTRUE(attr(record, "stalled"))) {
  stop(
    "the shared level move returned S = 0 after its first call: it never ran"
  )
}
treesAfter <- sampler$getTrees(current = TRUE)
stopifnot(identical(structureOf(treesBefore), structureOf(treesAfter)))

# ---- the comparison ----

labels <- c(
  sprintf("forest fit at row %d", row),
  sprintf("intercept, level %d", seq_len(K))
)
cat(sprintf(
  "level-shift-exact: %d occupied leaves over %d trees (%d split), %d batches x %d draws after %d, %.1f s\n",
  L,
  m,
  splitTrees,
  numBatches,
  batchSize,
  burnIn,
  elapsed
))
if (compareDraws(record, labels, exactMean, exactSd)) {
  cat("\nFAIL: the shared level move deviates from the exact posterior\n")
  quit(status = 1L)
}
cat("\nOK: the shared level move matches the exact posterior\n")
