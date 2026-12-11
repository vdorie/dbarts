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
# Sizes. One chain, 20 batches; the standard errors are batch-means errors
# over them, and each statistic must lie within 5 of them: a t_19 tail of
# 8e-5 per statistic, about 6e-4 per run. The sds' errors come from the
# delta method on each batch's first and second moments. Quick mode runs
# batches of 2,500 draws after 1,000 of burn-in, in seconds; full mode
# batches of 25,000.
#
# Usage: Rscript level-shift-exact.R [quick]

suppressPackageStartupMessages(library(dbarts))
source(system.file("common", "capiConsumer.R", package = "dbarts"))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args

numBatches <- 20L
batchSize <- if (quick) 2500L else 25000L
burnIn <- 1000L
zBound <- 5
engineSeed <- 20261211L
hostSeed <- 20261212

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
  if (dbarts_sampler_setSweepHook(sampler, &hostSweep, h) != 1)
    Rf_error("level_gate_run: the sweep hook did not register");
  dbarts_sampler_setDrawCallback(sampler, &hostDraw, h, DBARTS_DRAW_TRAIN);
  dbarts_sampler_run(sampler, 0, h->burnIn + h->numDraws, &results);
  dbarts_sampler_setSweepHook(sampler, NULL, NULL);
  dbarts_sampler_setDrawCallback(sampler, NULL, NULL, 0);
  Rf_setAttrib(record, Rf_install("failed"), Rf_ScalarLogical(h->failed));
  Rf_setAttrib(record, Rf_install("stalled"), Rf_ScalarLogical(h->stalled));
  UNPROTECT(1);
  return record;
}
)"

missingTool <- capiToolchainMissing()
if (!is.null(missingTool)) {
  stop("the gate's consumer cannot be built: ", missingTool)
}
buildDir <- tempfile("level-shift-exact")
dir.create(buildDir)
writeLines(hostSource, file.path(buildDir, "host.c"))
writeLines(
  sprintf('PKG_CPPFLAGS = -I"%s"', system.file("include", package = "dbarts")),
  file.path(buildDir, "Makevars")
)
hostLib <- dyn.load(compileCapiSource(buildDir, "host.c", "the gate's host"))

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

# each row's leaf in each tree, from the frozen structures
routeLeaves <- function(trees) {
  leaves <- matrix(0L, n, m)
  for (t in seq_len(m)) {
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
    descend(1L, seq_len(n))
  }
  leaves
}
structureOf <- function(trees) {
  internal <- trees$var != -1L
  list(trees$tree, trees$var, ifelse(internal, trees$value, 0))
}
treesBefore <- sampler$getTrees(current = TRUE)
leaves <- routeLeaves(treesBefore)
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

batch <- rep(seq_len(numBatches), each = batchSize)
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
  zMean <- (mean1 - exactMean[q]) / meanSe
  zSd <- (sd1 - exactSd[q]) / sdSe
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

if (anyFailure) {
  cat("\nFAIL: the shared level move deviates from the exact posterior\n")
  quit(status = 1L)
}
cat("\nOK: the shared level move matches the exact posterior\n")
