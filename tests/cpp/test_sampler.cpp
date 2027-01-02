#include "common.hpp"

#include <external/stats.h>

#include <atomic>
#include <chrono>
#include <functional>
#include <thread>

#include "bridge_core.hpp"  // ShippedSweepHook

/// Whether a run's callback asked it to stop.
static bool asked(const bartcore::CallbackStop& stop) {
  return stop.kind != bartcore::CallbackStop::Kind::none;
}
/// A record still holding an earlier run's stop, which a run replaces.
static bartcore::CallbackStop staleStop() {
  bartcore::CallbackStop stop;
  stop.record(bartcore::CallbackStop::Source::drawCallback, 3, 1);
  return stop;
}

static void testViewSamplerMatchesFull() {
  const size_t n = 300, p = 4;
  std::vector<double> x(n * p), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i)
    y[i] = std::sin(3.0 * x[i]) + x[i + n] + 0.5 * runif01();

  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 1234) != 0 ||
      ext_rng_setSeed(rngB, 1234) != 0) {
    check(false, "view sampler: rng creation");
    return;
  }

  SamplerOptions options;
  options.numTrees = 25;

  ConstantLeafSampler full(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0,
                      0.37804942330213542, options, &rngA);

  ColumnStore parent;
  built(parent.build(x.data(), n, p, options.maxNumCuts));
  std::vector<size_t> rows(n);
  for (size_t i = 0; i < n; ++i) rows[i] = i;
  ColumnStore store;
  store.buildFromParent(parent, rows.data(), n, nullptr, 0);
  ConstantLeafSampler view(std::move(store), y.data(), nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0,
                      0.37804942330213542, options, &rngB);

  const size_t numBurnIn = 30, numSamples = 40;
  std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
  std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
  Results resultsA, resultsB;
  resultsA.sigma = sigmaA.data();
  resultsA.trainingFits = fitsA.data();
  resultsB.sigma = sigmaB.data();
  resultsB.trainingFits = fitsB.data();
  full.run(numBurnIn, numSamples, resultsA);
  view.run(numBurnIn, numSamples, resultsB);

  bool identical = true;
  for (size_t s = 0; s < numSamples && identical; ++s)
    identical = sigmaA[s] == sigmaB[s];
  for (size_t i = 0; i < n * numSamples && identical; ++i)
    identical = fitsA[i] == fitsB[i];
  check(identical, "full-rows view sampler bitwise-matches the classic path");

  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);
  printf("ok: view sampler matches full\n");
}

static void testEndToEndGaussian(ext_rng* rng) {
  const size_t n = 500, p = 5;
  std::vector<double> x(n * p), f(n), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    f[i] = std::sin(3.0 * x[i]) + 2.0 * x[i + n] * x[i + 2 * n];
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y[i] = f[i] + 0.3 * normal;
  }

  double yMean = 0.0, ySd = 0.0;
  for (size_t i = 0; i < n; ++i) yMean += y[i];
  yMean /= (double) n;
  for (size_t i = 0; i < n; ++i) ySd += (y[i] - yMean) * (y[i] - yMean);
  ySd = std::sqrt(ySd / (double) (n - 1));

  SamplerOptions options;
  options.numTrees = 75;
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
                         ySd, 3.0, 0.37804942330213542 /* qchisq(0.1, 3)/3 */,
                         options, &rng);

  const size_t numBurnIn = 200, numSamples = 300;
  std::vector<double> sigmaDraws(numSamples);
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.sigma = sigmaDraws.data();
  results.trainingFits = trainingFits.data();
  sampler.run(numBurnIn, numSamples, results);

  // posterior mean fit should track f substantially better than the mean
  std::vector<double> posteriorMean(n, 0.0);
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i)
      posteriorMean[i] += trainingFits[i + s * n] / (double) numSamples;

  double sseFit = 0.0, sseMean = 0.0;
  for (size_t i = 0; i < n; ++i) {
    sseFit += (posteriorMean[i] - f[i]) * (posteriorMean[i] - f[i]);
    sseMean += (yMean - f[i]) * (yMean - f[i]);
  }
  check(sseFit < 0.2 * sseMean, "end-to-end: fit explains most signal");

  double sigmaPosteriorMean = 0.0;
  for (double s : sigmaDraws) sigmaPosteriorMean += s / (double) numSamples;
  check(sigmaPosteriorMean > 0.2 && sigmaPosteriorMean < 0.45,
        "end-to-end: sigma near truth (0.3)");

  printf("ok: end-to-end gaussian (sigma posterior mean %.3f, sse ratio %.3f)\n",
         sigmaPosteriorMean, sseFit / sseMean);
}

// The opt-in fp32 running-residual instantiation (Sampler<..., float>,
// docs/design/reduced-precision-storage.md sec 3b): the fp32 treeY roll and the
// float-input suffstat kernels must run cleanly (this is the ASAN-covered path
// for that new reachable code) and, since the divergence from fp64 sits far
// below the MCMC noise floor, must pass the same recovery bar as the fp64 run.
static void testEndToEndGaussianFp32(ext_rng* rng) {
  const size_t n = 500, p = 5;
  std::vector<double> x(n * p), f(n), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    f[i] = std::sin(3.0 * x[i]) + 2.0 * x[i + n] * x[i + 2 * n];
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y[i] = f[i] + 0.3 * normal;
  }

  double yMean = 0.0, ySd = 0.0;
  for (size_t i = 0; i < n; ++i) yMean += y[i];
  yMean /= (double) n;
  for (size_t i = 0; i < n; ++i) ySd += (y[i] - yMean) * (y[i] - yMean);
  ySd = std::sqrt(ySd / (double) (n - 1));

  SamplerOptions options;
  options.numTrees = 75;
  options.fp32Residual = true;
  Sampler<ConstantGaussianLeaf, float> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, options, &rng);

  const size_t numBurnIn = 200, numSamples = 300;
  std::vector<double> sigmaDraws(numSamples);
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.sigma = sigmaDraws.data();
  results.trainingFits = trainingFits.data();
  sampler.run(numBurnIn, numSamples, results);

  std::vector<double> posteriorMean(n, 0.0);
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i)
      posteriorMean[i] += trainingFits[i + s * n] / (double) numSamples;

  double sseFit = 0.0, sseMean = 0.0;
  bool allFinite = true;
  for (size_t i = 0; i < n; ++i) {
    allFinite = allFinite && std::isfinite(posteriorMean[i]);
    sseFit += (posteriorMean[i] - f[i]) * (posteriorMean[i] - f[i]);
    sseMean += (yMean - f[i]) * (yMean - f[i]);
  }
  check(allFinite, "fp32 end-to-end: fits are finite");
  check(sseFit < 0.2 * sseMean, "fp32 end-to-end: fit explains most signal");

  double sigmaPosteriorMean = 0.0;
  for (double s : sigmaDraws) sigmaPosteriorMean += s / (double) numSamples;
  check(sigmaPosteriorMean > 0.2 && sigmaPosteriorMean < 0.45,
        "fp32 end-to-end: sigma near truth (0.3)");

  printf("ok: end-to-end gaussian fp32 residual (sigma posterior mean %.3f, "
         "sse ratio %.3f)\n", sigmaPosteriorMean, sseFit / sseMean);
}

// The row passes of rollTreeResidual and finalizeTotalFits take rows in fours
// behind an n % 4 prologue, so only a shape whose n is not a multiple of 4 runs
// both halves; every other fixture here uses a round n. Two identities pin that
// the sweep hands the passes the right trees' fits in the right order:
//
//   totalFits[i] == sum_t mu_t[leafOf_t[i]]        (finalizeTotalFits)
//   treeY[i]     == y[i] - sum_{t < last} mu_t[leafOf_t[i]]   (the roll)
//
// The right-hand sides are gathered fresh through the dense export, a plain
// loop. The roll accumulates incrementally where the reference sums in one
// pass, so the comparison is to within accumulation error, not bitwise.
template <typename SamplerT>
static void checkGatherTailIdentities(SamplerT& sampler, size_t n,
                                      double tolerance, const char* fitLabel,
                                      const char* residualLabel) {
  size_t numTrees = sampler.chain(0).numTrees();
  std::vector<double> total = forestTotals(sampler, 0);
  std::vector<double> fits = TestPeer::treeFits(sampler.chain(0));
  const double* y = TestPeer::workingResponse(sampler.chain(0));
  const auto& resid = TestPeer::residual(sampler.chain(0));

  double worstFit = 0.0, worstResidual = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double allButLast = 0.0;
    for (size_t t = 0; t + 1 < numTrees; ++t) allButLast += fits[t * n + i];
    double gathered = allButLast + fits[(numTrees - 1) * n + i];
    worstFit = std::max(worstFit, std::fabs(total[i] - gathered));
    worstResidual =
      std::max(worstResidual,
               std::fabs(static_cast<double>(resid[i]) - (y[i] - allButLast)));
  }
  check(worstFit < tolerance, fitLabel);
  check(worstResidual < tolerance, residualLabel);
  printf("ok: %s (worst fit %.3g, worst residual %.3g)\n", fitLabel, worstFit,
         worstResidual);
}

static void testGatherTailShapes(ext_rng* rng) {
  const size_t n = 1001, p = 4;  // n % 4 == 1: a one-element prologue
  std::vector<double> x(n * p), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i)
    y[i] = std::sin(3.0 * x[i]) + 2.0 * x[i + n] * x[i + 2 * n] +
           0.3 * (runif01() - 0.5);

  SamplerOptions options;
  options.numTrees = 25;

  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  Results results;
  sampler.run(20, 5, results);
  checkGatherTailIdentities(sampler, n, 1e-10,
                            "n % 4 != 0: totalFits matches a fresh mu[leafOf] sum",
                            "n % 4 != 0: rolled residual matches a scalar sum");

  // the fp32 instantiation, at the looser tolerance a float residual carries
  options.fp32Residual = true;
  Sampler<ConstantGaussianLeaf, float> single(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0,
    3.0, 0.37804942330213542, options, &rng);
  Results fp32Results;
  single.run(20, 5, fp32Results);
  checkGatherTailIdentities(single, n, 1e-5,
                            "fp32 n % 4 != 0: totalFits matches a fresh mu[leafOf] sum",
                            "fp32 n % 4 != 0: rolled residual matches a scalar sum");
}

// Within a chain, the fused roll + suffstat pass stores the residual that
// rollTreeResidual stores and gives every bottom the sums the gather over its
// rows gives, to the bit. The two run the same row pass, so this pins what the
// chain hands it - the map, the weights, the nodes the sums go to - and
// test_rowpass.cpp the pass itself.
//
// n sweeps the rows a pass has left after its whole batches, plus the shapes
// too short to have one and one of several blocks (singleSumRows).
template <typename ResidT>
static void checkFusedSuffstatShape(size_t n, size_t numBurnIn, ext_rng* rng,
                                    bool weighted) {
  const size_t p = 3;
  std::vector<double> x(n * p), y(n), w(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    y[i] = std::sin(3.0 * x[i]) + 2.0 * x[i + n] * x[i + 2 * n] +
           0.3 * (runif01() - 0.5);
    // a wide spread, so a leaf's sum w is not near its member count and a
    // pass that silently counted instead of accumulating would show up
    w[i] = 0.05 + 4.0 * runif01();
  }

  SamplerOptions options;
  options.numTrees = 12;
  Sampler<ConstantGaussianLeaf, ResidT> sampler(
    x.data(), y.data(), n, p, weighted ? w.data() : nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(numBurnIn, 0, empty);

  FusedSuffstatCheck fused =
    TestPeer::checkFusedSuffstatAgainstStock(sampler.chain(0));
  char kind[40], label[160];
  std::snprintf(kind, sizeof(kind), "%s %s",
                std::is_same_v<ResidT, float> ? "fp32" : "fp64",
                weighted ? "weighted" : "unweighted");
  std::snprintf(label, sizeof(label),
                "%s n = %lu: fused roll matches the stock roll bitwise", kind,
                static_cast<unsigned long>(n));
  check(fused.residualsAgreeBitwise, label);
  std::snprintf(label, sizeof(label),
                "%s n = %lu: fused sums are those of each leaf's rows", kind,
                static_cast<unsigned long>(n));
  check(fused.sumsAgree, label);
  printf("ok: %s fused suffstat at n = %lu\n", kind,
         static_cast<unsigned long>(n));
}

static void testFusedSuffstatMatchesStock(ext_rng* rng) {
  for (bool weighted : {false, true}) {
    for (size_t n : {1000, 1003, 1005, 1007, 5003}) {
      checkFusedSuffstatShape<double>(n, 20, rng, weighted);
      checkFusedSuffstatShape<float>(n, 20, rng, weighted);
    }
    // too few rows for a whole batch
    for (size_t n : {1, 3, 7}) {
      checkFusedSuffstatShape<double>(n, 2, rng, weighted);
      checkFusedSuffstatShape<float>(n, 2, rng, weighted);
    }
  }
}

// A run of several sweeps and as many runs of one sweep draw the same to the
// bit, weighted or not: what a sweep reads is what the first sweep of a run
// would find, whoever took a leaf's sum of the weights. Under Student-t errors
// the weights are new every sweep.
template <typename ResidT>
static void checkRunsOfOneSweep(ext_rng* rng, bool weighted,
                                bool student = false) {
  const size_t n = 600, p = 3, numSweeps = 40;
  std::vector<double> x(n * p), y(n), w(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    y[i] = std::sin(3.0 * x[i]) + 0.3 * (runif01() - 0.5);
    w[i] = 0.05 + 4.0 * runif01();
  }
  SamplerOptions options;
  options.numTrees = 12;
  if (student) options.residualDf = 5.0;
  const auto fitsOver = [&](size_t numRuns) {
    ext_rng* own = cloneRng(rng);
    std::vector<double> fits(n * numSweeps);
    {
      Sampler<ConstantGaussianLeaf, ResidT> sampler(
        x.data(), y.data(), n, p, weighted ? w.data() : nullptr, nullptr,
        ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options, &own);
      const size_t length = numSweeps / numRuns;
      for (size_t run = 0; run < numRuns; ++run) {
        Results results;
        results.trainingFits = fits.data() + n * length * run;
        sampler.run(0, length, results);
      }
    }
    ext_rng_destroy(own);
    return fits;
  };
  char label[80];
  std::snprintf(label, sizeof label,
                "%s %s%s: runs of one sweep draw as one run",
                std::is_same_v<ResidT, float> ? "fp32" : "fp64",
                weighted ? "weighted" : "unweighted",
                student ? ", Student-t" : "");
  check(fitsOver(1) == fitsOver(numSweeps), label);
}

// Chains that share one copy of the weights draw to the bit what they draw under
// a sweep hook, where each takes its own every sweep: with weights, others set
// between two runs, a mask, and neither.
template <typename ResidT>
static void checkSharedWeights(ext_rng* rng) {
  const size_t n = 2500, p = 3, numChains = 3, numSweeps = 15, numRuns = 4;
  std::vector<double> x(n * p), y(n), w(n), others(n), mask(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    y[i] = std::sin(3.0 * x[i]) + 0.3 * (runif01() - 0.5);
    w[i] = 0.05 + 4.0 * runif01();
    others[i] = 0.05 + 9.0 * runif01();
    mask[i] = runif01() < 0.8 ? 1.0 : 0.0;
  }
  SamplerOptions options;
  options.numTrees = 12;
  options.numChains = numChains;
  options.numThreads = 2;
  auto goOn = [](ChainView&, size_t, size_t, bool) { return false; };
  const auto fitsOver = [&](const SweepHook& onSweep) {
    std::vector<ext_rng*> own(numChains);
    for (size_t c = 0; c < numChains; ++c) {
      own[c] = cloneRng(rng);
      for (size_t i = 0; i < c; ++i) ext_rng_simulateContinuousUniform(own[c]);
    }
    std::vector<double> fits(n * numSweeps * numChains * numRuns);
    {
      Sampler<ConstantGaussianLeaf, ResidT> sampler(
        x.data(), y.data(), n, p, w.data(), nullptr, ResponseFamily::gaussian,
        1.0, 3.0, 0.37804942330213542, options, own.data());
      for (size_t run = 0; run < numRuns; ++run) {
        if (run == 1) sampler.setWeights(others.data());
        if (run == 2) sampler.setActiveRows(mask.data());
        if (run == 3) {
          sampler.setWeights(nullptr);
          sampler.setActiveRows(nullptr);
        }
        Results results;
        results.trainingFits = fits.data() + n * numSweeps * numChains * run;
        static_cast<SamplerBase&>(sampler).run(0, numSweeps, results, {},
                                               onSweep);
      }
    }
    for (ext_rng* one : own) ext_rng_destroy(one);
    return fits;
  };
  check(fitsOver(SweepHook()) == fitsOver(sweepHookOf(goOn)),
        std::is_same_v<ResidT, float>
          ? "fp32: chains that share their weights draw as each alone"
          : "fp64: chains that share their weights draw as each alone");
}

// The cooperative cancellation the R interrupt handler drives: run() polls the
// supplied predicate and returns true when it stops early, on both the
// single-chain (inline poll) and multi-chain (worker cancel flag) paths.
static void oneHotCounts(const std::vector<int>& labels, size_t K,
                         std::vector<int>& counts, std::vector<double>& trials);

// The per-draw observer's own bookkeeping. Every write is addressed by the
// chain index the engine hands over, so concurrent chains touch disjoint slots,
// what they share is atomic, and the probe needs no lock - the discipline the
// engine documents in place of taking one itself. The single-chain fields
// below are written only when the fixture runs one chain.
struct DrawProbe {
  std::vector<size_t> calls, lastDraw;
  std::vector<char> orderBroken, shapeBroken, trainMoved;
  std::vector<const double*> firstTrain;
  size_t numObservations = 0;
  // draw index at which the observer asks for an abort, from chain 0 only:
  // any chain may run ahead of another, so a stop from whichever chain gets
  // there first would leave chain 0's count unpinned; never, by default
  size_t stopAtDraw = static_cast<size_t>(-1);
  // set, every other chain's observer waits at its draw stopAtDraw until chain
  // 0 has asked for its stop, and goes slowly from there, so that how the
  // threads are scheduled does not decide how far those chains get
  bool othersAwaitStop = false;
  std::atomic<bool> stopAsked{false};
  // single-chain observations
  size_t numVCForests = 0, numForests = 0, numAmplitudes = 0, locations = 0;
  std::vector<std::uint32_t> lastVarcount;
  char sawTest = 0, sawLogLikelihood = 0, sawForestFits = 0, sawGlue = 0;

  explicit DrawProbe(size_t numChains)
    : calls(numChains, 0), lastDraw(numChains, 0), orderBroken(numChains, 0),
      shapeBroken(numChains, 0), trainMoved(numChains, 0),
      firstTrain(numChains, nullptr) {}
};

/// Another chain's side of othersAwaitStop. The wait ends after some seconds
/// whatever chain 0 does. The engine tells the other chains of the stop only
/// after chain 0's observer has returned, which the pause at each later draw
/// leaves it hundreds of milliseconds to do.
static void holdForStop(const DrawProbe& probe, size_t drawIndex) {
  if (drawIndex < probe.stopAtDraw) return;
  if (drawIndex == probe.stopAtDraw) {
    auto limit = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (!probe.stopAsked.load() && std::chrono::steady_clock::now() < limit)
      std::this_thread::sleep_for(std::chrono::milliseconds(1));
  }
  std::this_thread::sleep_for(std::chrono::milliseconds(2));
}

static int drawProbeCallback(void* context, const DrawInfo* draw) {
  DrawProbe& probe = *static_cast<DrawProbe*>(context);
  size_t c = draw->chainIndex;
  if (c >= probe.calls.size()) return 1;
  // calls within a chain are ordered by drawIndex, counting this run's saved
  // draws from 0
  if (draw->drawIndex != probe.calls[c]) probe.orderBroken[c] = 1;
  if (draw->numObservations != probe.numObservations) probe.shapeBroken[c] = 1;
  if (probe.calls[c] == 0) probe.firstTrain[c] = draw->train;
  else if (draw->train != probe.firstTrain[c]) probe.trainMoved[c] = 1;
  probe.lastDraw[c] = draw->drawIndex;
  ++probe.calls[c];
  if (c == 0) {
    probe.numVCForests = draw->numVariableCountForests;
    probe.numForests = draw->numForests;
    probe.numAmplitudes = draw->numAmplitudes;
    probe.locations = draw->numReportedLocations;
    probe.sawTest = draw->test != nullptr;
    probe.sawLogLikelihood = draw->logLikelihood != nullptr;
    probe.sawForestFits = draw->forestFits != nullptr;
    probe.sawGlue = draw->glue != nullptr;
    if (draw->varcount != nullptr) {
      size_t width = draw->numPredictors * draw->numVariableCountForests;
      probe.lastVarcount.assign(draw->varcount, draw->varcount + width);
    }
  }
  bool stop = c == 0 && draw->drawIndex >= probe.stopAtDraw;
  if (stop) probe.stopAsked.store(true);
  else if (c != 0 && probe.othersAwaitStop) holdForStop(probe, draw->drawIndex);
  return stop ? 1 : 0;
}

/// A 0/1 treatment as the two-column, row-major basis of its levels.
static std::vector<double> treatmentIndicators(const double* z, size_t n) {
  std::vector<double> indicators(2 * n);
  for (size_t i = 0; i < n; ++i) {
    indicators[2 * i] = 1.0 - z[i];
    indicators[2 * i + 1] = z[i];
  }
  return indicators;
}

static std::vector<ext_rng*> makeDrawRngs(size_t numChains,
                                          uint_least32_t seedBase) {
  std::vector<ext_rng*> rngs(numChains);
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], seedBase + static_cast<uint_least32_t>(c));
  }
  return rngs;
}

static void destroyDrawRngs(std::vector<ext_rng*>& rngs) {
  for (size_t c = rngs.size(); c > 0; --c) ext_rng_destroy(rngs[c - 1]);
}

// The observer fires once per recorded draw per chain, in draw order, at one
// chain and at several running on their own worker threads.
static void testDrawCallbackFiring() {
  const size_t n = 200, numBurnIn = 15, numSamples = 12;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  const size_t chainCounts[3] = {1, 2, 4};
  for (size_t which = 0; which < 3; ++which) {
    size_t numChains = chainCounts[which];
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 4100);
    SamplerOptions options;
    options.numTrees = 20;
    options.numChains = numChains;
    // one worker per chain: the hook runs off the calling thread whenever
    // there is more than one
    options.numThreads = numChains;
    ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());

    std::vector<double> sigma(numSamples * numChains, 0.0);
    std::vector<double> fits(n * numSamples * numChains, 0.0);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();

    DrawProbe probe(numChains);
    probe.numObservations = n;
    DrawHook hook;
    hook.fn = &drawProbeCallback;
    hook.context = &probe;
    bartcore::CallbackStop stopped = staleStop();
    bool canceled =
      sampler.run(numBurnIn, numSamples, results, {}, {}, hook, &stopped);
    destroyDrawRngs(rngs);

    check(!canceled && !asked(stopped),
          "draw callback: an observer that never stops runs to completion");
    bool counts = true, ordered = true, shapes = true, strided = true;
    for (size_t c = 0; c < numChains; ++c) {
      counts &= probe.calls[c] == numSamples;
      ordered &= probe.orderBroken[c] == 0;
      shapes &= probe.shapeBroken[c] == 0;
      // the kept-fits layout moves the pointer one draw per call
      strided &= probe.trainMoved[c] == 1;
    }
    check(counts, "draw callback: one call per recorded draw per chain");
    check(ordered, "draw callback: draws arrive in order within a chain");
    check(shapes, "draw callback: the draw carries the chain's own shape");
    check(strided, "draw callback: a kept channel advances one draw per call");
  }
  printf("ok: per-draw callback firing at 1, 2 and 4 chains\n");
}

// A per-draw stride of zero gives each chain one draw's buffer, C of them
// contiguous: every draw of a chain lands in that chain's block and no chain
// writes outside its own. The blocks are a bare heap array so a stray write is
// a heap overflow ASan reports rather than a silently clobbered neighbor.
static void testDrawCallbackStride() {
  const size_t n = 150, numChains = 3, numBurnIn = 10, numSamples = 9;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  SamplerOptions options;
  options.numTrees = 20;
  options.numChains = numChains;
  options.numThreads = numChains;

  // reference: the same seeds keeping every draw
  std::vector<double> keptSigma(numSamples * numChains, 0.0);
  std::vector<double> keptFits(n * numSamples * numChains, 0.0);
  {
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 7700);
    ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    Results results;
    results.sigma = keptSigma.data();
    results.trainingFits = keptFits.data();
    sampler.run(numBurnIn, numSamples, results);
    destroyDrawRngs(rngs);
  }

  std::unique_ptr<double[]> scratch(new double[n * numChains]);
  for (size_t i = 0; i < n * numChains; ++i) scratch[i] = 0.0;
  std::vector<double> scratchSigma(numSamples * numChains, 0.0);
  DrawProbe probe(numChains);
  probe.numObservations = n;
  {
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 7700);
    ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    Results results;
    results.sigma = scratchSigma.data();
    results.trainingFits = scratch.get();
    results.trainingFitsStride = 0;
    DrawHook hook;
    hook.fn = &drawProbeCallback;
    hook.context = &probe;
    bartcore::CallbackStop stopped = staleStop();
    bool canceled =
      sampler.run(numBurnIn, numSamples, results, {}, {}, hook, &stopped);
    destroyDrawRngs(rngs);
    check(!canceled && !asked(stopped), "draw stride: scratch run completes");
  }

  bool pinned = true, counted = true;
  for (size_t c = 0; c < numChains; ++c) {
    counted &= probe.calls[c] == numSamples;
    // stride zero: the chain's pointer never moves, and it is that chain's
    // own block
    pinned &= probe.trainMoved[c] == 0 &&
              probe.firstTrain[c] == scratch.get() + c * n;
  }
  check(counted, "draw stride: every draw still fires the observer");
  check(pinned, "draw stride: each chain writes only its own one-draw block");

  // each block holds that chain's LAST draw, which is the kept run's final
  // slab for that chain: proof no chain overwrote a neighbor's block
  bool lastDraws = true;
  for (size_t c = 0; c < numChains; ++c) {
    const double* kept = keptFits.data() + (c * numSamples + numSamples - 1) * n;
    for (size_t i = 0; i < n; ++i) lastDraws &= scratch[c * n + i] == kept[i];
  }
  check(lastDraws, "draw stride: each block holds that chain's last draw");
  check(scratchSigma == keptSigma,
        "draw stride: dropping the fits channel moves no draw");
  printf("ok: per-draw stride scratch buffers\n");
}

// A nonzero return aborts the run, and the return path says the observer did
// it rather than the interrupt poll.
// A draw hook that THROWS. The bridge turns a host callback's R error into
// exactly this at the callback itself, so the run has to be transparent to it:
// the exception must reach the caller, every frame between the hook and the
// caller must unwind (the per-chain results vector and the cancel closure live
// there), and the sampler must be left usable. Multi-chain on one thread, so
// the throw comes out of the middle of the chain loop rather than its first
// iteration.
static int throwingDrawCallback(void* context, const DrawInfo* draw) {
  size_t& calls = *static_cast<size_t*>(context);
  ++calls;
  if (draw->drawIndex == 1) throw std::runtime_error("hook refused");
  return 0;
}

static void testDrawHookThrowUnwindsRun() {
  const size_t n = 150, numSamples = 6, numChains = 2;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 3700);
  SamplerOptions options;
  options.numTrees = 20;
  options.numChains = numChains;
  options.numThreads = 1; // inline: every call is on this thread
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, rngs.data());

  std::vector<double> sigma(numSamples * numChains, 0.0);
  Results results;
  results.sigma = sigma.data();

  size_t calls = 0;
  DrawHook hook;
  hook.fn = &throwingDrawCallback;
  hook.context = &calls;

  std::string message;
  try {
    sampler.run(2, numSamples, results, {}, {}, hook);
  } catch (const std::exception& error) {
    message = error.what();
  }
  check(message == "hook refused",
        "draw hook throw: the exception reaches the caller unchanged");
  check(calls == 2, "draw hook throw: the run stopped at the refused draw");

  // and the sampler still runs: the throw left its chains on settled draws and
  // advanced no cursor, exactly as a nonzero return does
  std::vector<double> after(numSamples * numChains, 0.0);
  Results afterResults;
  afterResults.sigma = after.data();
  sampler.run(0, numSamples, afterResults);
  bool usable = true;
  for (double value : after) usable &= std::isfinite(value) && value > 0.0;
  check(usable, "draw hook throw: the sampler is usable afterwards");

  destroyDrawRngs(rngs);
  printf("ok: draw hook throw unwinds the run\n");
}

static void testDrawCallbackStop() {
  const size_t n = 150, numSamples = 400, stopAt = 3;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  const size_t chainCounts[2] = {1, 4};
  for (size_t which = 0; which < 2; ++which) {
    size_t numChains = chainCounts[which];
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 3300);
    SamplerOptions options;
    options.numTrees = 20;
    options.numChains = numChains;
    options.numThreads = numChains;
    ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    std::vector<double> sigma(numSamples * numChains, 0.0);
    Results results;
    results.sigma = sigma.data();

    DrawProbe probe(numChains);
    probe.numObservations = n;
    probe.stopAtDraw = stopAt;
    probe.othersAwaitStop = true;
    DrawHook hook;
    hook.fn = &drawProbeCallback;
    hook.context = &probe;
    bartcore::CallbackStop stopped;
    bool canceled =
      sampler.run(0, numSamples, results, {}, {}, hook, &stopped);
    destroyDrawRngs(rngs);

    check(canceled, "draw stop: a nonzero return stops the run");
    check(asked(stopped) && stopped.chainIndex == 0,
          "draw stop: the return path names the observer, not a poll");
    size_t total = 0;
    for (size_t c = 0; c < numChains; ++c) total += probe.calls[c];
    // the other chains are held at their draw stopAt until chain 0 asks, and
    // each reads the flag at a sweep boundary soon after, so however the
    // threads are scheduled a run that heeds the stop ends far short. One that
    // does not makes every draw. The exact count is not pinned
    check(total < numChains * numSamples / 2,
          "draw stop: the run aborts well short of its samples");
    // chain 0 is the only chain that stops, and it stops itself on the draw
    // it refuses, so its count is exact whatever the other chains did
    check(probe.calls[0] == stopAt + 1,
          "draw stop: the stopping chain saw the draws up to its stop");
  }

  // a poll-driven cancel is NOT reported as an observer stop
  {
    std::vector<ext_rng*> rngs = makeDrawRngs(1, 3300);
    SamplerOptions options;
    options.numTrees = 20;
    ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    std::vector<double> sigma(numSamples, 0.0);
    Results results;
    results.sigma = sigma.data();
    DrawProbe probe(1);
    probe.numObservations = n;
    DrawHook hook;
    hook.fn = &drawProbeCallback;
    hook.context = &probe;
    std::function<bool()> always = []() { return true; };
    bartcore::CallbackStop stopped = staleStop();
    bool canceled =
      sampler.run(0, numSamples, results, always, {}, hook, &stopped);
    destroyDrawRngs(rngs);
    check(canceled && !asked(stopped),
          "draw stop: an interrupt is not reported as an observer stop");
  }
  printf("ok: per-draw callback stop path\n");
}

namespace {
/// Chain 0's observer stops the run at its draw stopAt; every other chain's
/// runs on.
struct RingStop {
  size_t stopAt = 0;
};
int ringStopCallback(void* context, const DrawInfo* draw) {
  const RingStop& stop = *static_cast<const RingStop*>(context);
  return draw->chainIndex == 0 && draw->drawIndex == stop.stopAt ? 1 : 0;
}

using ServedDraw = std::vector<std::vector<FlatNode>>;
/// The kept draws the store serves chain c, oldest first.
std::vector<ServedDraw> servedDraws(const ConstantLeafSampler& sampler,
                                    size_t c) {
  std::vector<ServedDraw> draws;
  for (size_t d = 0; d < sampler.filledSavedDraws(); ++d) {
    size_t slot = sampler.savedSlotForDraw(d);
    ServedDraw trees;
    for (size_t t = 0; t < sampler.chain(c).numTrees(); ++t)
      trees.push_back(sampler.savedTree(c, slot, t));
    draws.push_back(trees);
  }
  return draws;
}
bool sameServedDraw(const ServedDraw& a, const ServedDraw& b) {
  if (a.size() != b.size()) return false;
  for (size_t t = 0; t < a.size(); ++t) {
    if (a[t].size() != b[t].size()) return false;
    for (size_t i = 0; i < a[t].size(); ++i)
      if (a[t][i].variable != b[t][i].variable ||
          a[t][i].numMaskWords != b[t][i].numMaskWords ||
          a[t][i].mask != b[t][i].mask || a[t][i].flags != b[t][i].flags)
        return false;
  }
  return true;
}
/// Whether every chain is served exactly the newest of \p before's draws
/// that it still holds, oldest first.
bool servesNewestOf(const ConstantLeafSampler& sampler,
                    const std::vector<std::vector<ServedDraw>>& before) {
  for (size_t c = 0; c < before.size(); ++c) {
    std::vector<ServedDraw> after = servedDraws(sampler, c);
    if (after.size() > before[c].size()) return false;
    size_t skipped = before[c].size() - after.size();
    for (size_t d = 0; d < after.size(); ++d)
      if (!sameServedDraw(after[d], before[c][skipped + d])) return false;
  }
  return true;
}
}  // namespace

/// A run that stops early drops the saved trees it wrote, the slot of a
/// kept sweep it began included, and keeps the earlier runs' draws it did
/// not overwrite, in order: the newest min(R, C - K) behind an unmoved
/// cursor, K the most slots any chain began. A run cannot start inside a
/// run's sweep hook.
static void testStoppedRunKeepsEarlierDraws() {
  const size_t n = 120, capacity = 8;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  Results none;
  auto make = [&](size_t numChains, std::vector<ext_rng*>& rngs) {
    rngs = makeDrawRngs(numChains, 5100);
    SamplerOptions options;
    options.numTrees = 6;
    options.numChains = numChains;
    options.numThreads = numChains;
    options.keepTrees = true;
    options.numSamplesToStore = capacity;
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, 2, nullptr, nullptr, ResponseFamily::gaussian, 1.0,
      3.0, 0.37804942330213542, options, rngs.data());
  };
  auto served = [](const ConstantLeafSampler& sampler) {
    std::vector<std::vector<ServedDraw>> draws;
    for (size_t c = 0; c < sampler.numChains(); ++c)
      draws.push_back(servedDraws(sampler, c));
    return draws;
  };

  // two chains on two threads, one stopping itself at its draw 3: the other
  // stops when it sees the stop, so only the bound is fixed
  {
    std::vector<ext_rng*> rngs;
    auto sampler = make(2, rngs);
    sampler->run(10, capacity, none);
    std::vector<std::vector<ServedDraw>> before = served(*sampler);
    RingStop stop{3};
    DrawHook hook{&ringStopCallback, &stop};
    bool canceled = sampler->run(0, capacity, none, {}, {}, hook);
    check(canceled && before[0].size() == capacity &&
            sampler->filledSavedDraws() <= capacity - (stop.stopAt + 1),
          "stopped run: the slots the stopping chain began are dropped");
    check(servesNewestOf(*sampler, before),
          "stopped run on workers: every chain serves run 1's newest "
          "surviving draws, oldest first");
    destroyDrawRngs(rngs);
  }

  // inline: a stop in burn-in loses nothing, a stop at a kept sweep's top
  // drops the slots the sweeps before it wrote, and a ring not full keeps
  // every draw a stop leaves unwritten
  {
    std::vector<ext_rng*> rngs;
    auto sampler = make(1, rngs);
    sampler->run(10, capacity, none);
    std::vector<std::vector<ServedDraw>> before = served(*sampler);
    auto inBurnIn = [](ChainView&, size_t, size_t sweep, bool) {
      return sweep == 3;
    };
    check(sampler->run(10, capacity, none, {}, sweepHookOf(inBurnIn)) &&
            sampler->filledSavedDraws() == capacity &&
            servesNewestOf(*sampler, before),
          "stopped run: a stop in burn-in leaves every saved draw");
    auto atKept = [](ChainView&, size_t, size_t sweep, bool) {
      return sweep == 5;
    };
    check(sampler->run(0, capacity, none, {}, sweepHookOf(atKept)) &&
            sampler->filledSavedDraws() == capacity - 5 &&
            servesNewestOf(*sampler, before),
          "stopped run: a stop before kept sweep 5 keeps run 1's newest "
          "three draws");
    destroyDrawRngs(rngs);

    auto half = make(1, rngs);
    half->run(10, capacity / 2, none);
    std::vector<std::vector<ServedDraw>> halfBefore = served(*half);
    RingStop stop{2};
    DrawHook hook{&ringStopCallback, &stop};
    check(half->run(0, capacity, none, {}, {}, hook) &&
            half->filledSavedDraws() == capacity / 2 &&
            servesNewestOf(*half, halfBefore),
          "stopped run: a ring not full keeps the draws a stop of three "
          "draws leaves unwritten");
    // the cursor did not move: a full run now fills the ring from where
    // run 1 left it, the newest of its draws the ones it wrote
    half->run(0, capacity, none);
    check(half->filledSavedDraws() == capacity &&
            half->savedSlotForDraw(0) == capacity / 2,
          "stopped run: the write cursor stays where the stopped run found "
          "it");
    destroyDrawRngs(rngs);
  }

  // a run started inside a run's sweep hook is refused and changes nothing
  {
    std::vector<ext_rng*> rngs;
    auto sampler = make(1, rngs);
    sampler->run(10, capacity / 2, none);
    bool refused = false;
    ConstantLeafSampler& outer = *sampler;
    auto reenter = [&](ChainView&, size_t, size_t sweep, bool) {
      if (sweep == 1) {
        try {
          Results inner;
          outer.run(0, 1, inner);
        } catch (const std::logic_error&) {
          refused = true;
        }
      }
      return false;
    };
    bool canceled = sampler->run(0, 2, none, {}, sweepHookOf(reenter));
    check(!canceled && refused &&
            sampler->filledSavedDraws() == capacity / 2 + 2,
          "stopped run: a run inside a sweep hook is refused, and the outer "
          "run completes");
    destroyDrawRngs(rngs);
  }
  printf("ok: a stopped run keeps the earlier runs' draws\n");
}

// The neutrality pin: the observer consumes no generator draw and moves no
// state, so the recorded draws are what they are with no observer at all -
// and dropping the fits channel to a one-draw scratch does not move them
// either.
static void testDrawCallbackNeutrality() {
  const size_t n = 180, numChains = 2, numBurnIn = 20, numSamples = 15;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  SamplerOptions options;
  options.numTrees = 25;
  options.numChains = numChains;
  options.numThreads = numChains;
  const size_t p = 2;

  auto runOnce = [&](bool withHook, bool scratchFits,
                     std::vector<double>& sigma,
                     std::vector<std::uint32_t>& varcounts,
                     std::vector<double>& lastFits) {
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 5150);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    sigma.assign(numSamples * numChains, 0.0);
    varcounts.assign(p * numSamples * numChains, 0u);
    std::vector<double> fits(scratchFits ? n * numChains
                                         : n * numSamples * numChains, 0.0);
    Results results;
    results.sigma = sigma.data();
    results.variableCounts = varcounts.data();
    results.trainingFits = fits.data();
    if (scratchFits) results.trainingFitsStride = 0;

    DrawProbe probe(numChains);
    probe.numObservations = n;
    DrawHook hook;
    if (withHook) {
      hook.fn = &drawProbeCallback;
      hook.context = &probe;
    }
    sampler.run(numBurnIn, numSamples, results, {}, {}, hook);
    destroyDrawRngs(rngs);

    lastFits.assign(n * numChains, 0.0);
    for (size_t c = 0; c < numChains; ++c) {
      const double* src = scratchFits
        ? fits.data() + c * n
        : fits.data() + (c * numSamples + numSamples - 1) * n;
      for (size_t i = 0; i < n; ++i) lastFits[c * n + i] = src[i];
    }
  };

  std::vector<double> sigmaBare, sigmaHook, sigmaScratch;
  std::vector<std::uint32_t> countsBare, countsHook, countsScratch;
  std::vector<double> fitsBare, fitsHook, fitsScratch;
  runOnce(false, false, sigmaBare, countsBare, fitsBare);
  runOnce(true, false, sigmaHook, countsHook, fitsHook);
  runOnce(true, true, sigmaScratch, countsScratch, fitsScratch);

  check(sigmaBare == sigmaHook && countsBare == countsHook &&
          fitsBare == fitsHook,
        "draw neutrality: an observer moves no draw");
  check(sigmaBare == sigmaScratch && countsBare == countsScratch &&
          fitsBare == fitsScratch,
        "draw neutrality: keeping no fits moves no draw");
  printf("ok: per-draw callback draw neutrality\n");
}

// Multinomial widens the varcount channel on its own forest axis, so the draw
// must expose numPredictors * numVariableCountForests, forest-major, at the
// count the sampler clamped.
static void testDrawCallbackVarcountForests() {
  const size_t n = 300, p = 2, K = 3, numBurnIn = 20, numSamples = 10;
  std::vector<double> x(n * p);
  std::vector<int> labels(n);
  for (size_t i = 0; i < n; ++i) {
    double xi = runif01();
    x[i] = xi;
    x[i + n] = runif01();
    labels[i] = xi < 0.34 ? 0 : (xi < 0.67 ? 1 : 2);
  }
  std::vector<int> counts;
  std::vector<double> trials;
  oneHotCounts(labels, K, counts, trials);

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 8801);
  SamplerOptions options;
  options.numTrees = 20;
  MultinomialSpec spec;
  spec.numCategories = K;
  spec.counts = counts.data();
  spec.trials = trials.data();
  spec.forest.numTrees = 20;
  Sampler<ConstantGaussianLeaf> sampler(x.data(), n, p, options, spec, &rng);

  std::vector<double> fits(n * K * numSamples, 0.0);
  std::vector<std::uint32_t> varcounts(p * K * numSamples, 0u);
  Results results;
  results.trainingFits = fits.data();
  results.numReportedLocations = K;
  results.variableCounts = varcounts.data();
  results.numVariableCountForests = K;

  DrawProbe probe(1);
  probe.numObservations = n;
  DrawHook hook;
  hook.fn = &drawProbeCallback;
  hook.context = &probe;
  sampler.run(numBurnIn, numSamples, results, {}, {}, hook);
  ext_rng_destroy(rng);

  check(probe.calls[0] == numSamples, "multinomial draw: one call per draw");
  check(probe.numVCForests == K && probe.locations == K,
        "multinomial draw: K varcount forests and K reported locations");
  bool axis = probe.lastVarcount.size() == p * K;
  for (size_t j = 0; j < p * K && axis; ++j)
    axis = probe.lastVarcount[j] == varcounts[(numSamples - 1) * K * p + j];
  check(axis, "multinomial draw: varcount spans the forest axis, forest-major");
  printf("ok: per-draw callback varcount forest axis\n");
}

// A coupling that declares a channel undefined NaN-fills the slab; the draw
// hands the observer a NULL pointer instead, which is the only way it can tell
// absent from present-but-NaN. BCF declares its log-likelihood undefined, and
// defines the test fits and the per-forest pair.
static void testDrawCallbackBCFNullChannels() {
  const size_t n = 300, p = 3, nTest = 25, numBurnIn = 20, numSamples = 8;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    z[i] = runif01() < 0.5 ? 1.0 : 0.0;
    y[i] = x[i] + z[i] * (1.0 + x[i + 2 * n]) + 0.1 * runif01();
  }
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 6602);

  SamplerOptions options;
  options.numTrees = 20;
  AmplitudeSpec spec;
  spec.mu.numTrees = 20; spec.mu.base = 0.95; spec.mu.power = 2.0;
  spec.tau.numTrees = 10; spec.tau.base = 0.25; spec.tau.power = 3.0;
  spec.z = z.data();
  Sampler<ConstantGaussianLeaf> sampler(x.data(), y.data(), n, p, nullptr,
                                        nullptr, 1.0, 3.0,
                                        0.37804942330213542, options, spec,
                                        &rng);
  std::vector<double> xTest(nTest * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < nTest; ++i) xTest[i + j * nTest] = x[i + j * n];
  sampler.setTestPredictors(xTest.data(), nTest);
  const std::vector<double> testTreatment = treatmentIndicators(z.data(), nTest);
  sampler.setTestBasis(1, testTreatment.data(), 2);

  std::vector<double> sigma(numSamples), fits(n * numSamples),
    testFits(nTest * numSamples), logLik(n * numSamples),
    forestFits(n * 2 * numSamples), glue(3 * numSamples);
  Results results;
  results.sigma = sigma.data();
  results.trainingFits = fits.data();
  results.testFits = testFits.data();
  results.logLikelihood = logLik.data();
  results.forestFits = forestFits.data();
  results.glue = glue.data();

  DrawProbe probe(1);
  probe.numObservations = n;
  DrawHook hook;
  hook.fn = &drawProbeCallback;
  hook.context = &probe;
  sampler.run(numBurnIn, numSamples, results, {}, {}, hook);
  ext_rng_destroy(rng);

  check(probe.calls[0] == numSamples, "BCF draw: one call per draw");
  check(probe.sawTest, "BCF draw: the test channel is handed over");
  check(!probe.sawLogLikelihood,
        "BCF draw: the undefined log-likelihood channel is null");
  check(probe.sawForestFits && probe.sawGlue,
        "BCF draw: the defined per-forest channels are handed over");
  check(probe.numForests == 2 && probe.numAmplitudes == 3,
        "BCF draw: two forests and three amplitudes");
  // the R channels keep their NaN fill, their shape being part of the object
  bool nanKept = true;
  for (double v : logLik) nanKept &= std::isnan(v);
  check(nanKept, "BCF draw: the results slab still carries the NaN fill");
  printf("ok: per-draw callback null channels under BCF\n");
}

// What an observer saw: per chain, which channels were non-null on every call
// and a copy of each at one draw. Chains write only their own slot.
namespace {
enum ObservedChannel : unsigned {
  seenTrain = 1u << 0, seenTest = 1u << 1, seenVariance = 1u << 2,
  seenVarianceTest = 1u << 3, seenForestFits = 1u << 4, seenGlue = 1u << 5,
  seenSplit = 1u << 6, seenLogLikelihood = 1u << 7, seenThresholds = 1u << 8,
  seenVarcount = 1u << 9
};
struct ChannelCopy {
  unsigned mask = 0;
  bool maskSteady = true;
  // each non-null channel's block, [begin, end) in bytes, at the first call,
  // and whether every later call handed the same one
  std::vector<std::pair<std::uintptr_t, std::uintptr_t>> blocks;
  bool blocksSteady = true;
  size_t calls = 0;
  std::vector<double> train, test, variance, varianceTest, forestFits, glue,
    split, logLikelihood, thresholds;
  std::vector<std::uint32_t> varcount;
  double sigma = 0.0;
};
struct ChannelRecorder {
  size_t target = 1;
  std::vector<ChannelCopy> chains;
};
}  // namespace

static int channelRecorderCallback(void* context, const DrawInfo* draw) {
  ChannelRecorder& recorder = *static_cast<ChannelRecorder*>(context);
  if (draw->chainIndex >= recorder.chains.size()) return 1;
  ChannelCopy& copy = recorder.chains[draw->chainIndex];
  unsigned mask = (draw->train ? seenTrain : 0u) |
    (draw->test ? seenTest : 0u) | (draw->varianceFits ? seenVariance : 0u) |
    (draw->varianceTestFits ? seenVarianceTest : 0u) |
    (draw->forestFits ? seenForestFits : 0u) | (draw->glue ? seenGlue : 0u) |
    (draw->splitProbabilities ? seenSplit : 0u) |
    (draw->logLikelihood ? seenLogLikelihood : 0u) |
    (draw->ordinalThresholds ? seenThresholds : 0u) |
    (draw->varcount ? seenVarcount : 0u);
  size_t n = draw->numObservations, nTest = draw->numTestObservations;
  size_t locations = draw->numReportedLocations;
  std::vector<std::pair<std::uintptr_t, std::uintptr_t>> blocks;
  auto block = [&blocks](const void* from, size_t bytes) {
    if (from == nullptr || bytes == 0) return;
    std::uintptr_t begin = reinterpret_cast<std::uintptr_t>(from);
    blocks.emplace_back(begin, begin + bytes);
  };
  block(draw->train, n * locations * sizeof(double));
  block(draw->test, nTest * locations * sizeof(double));
  block(draw->varianceFits, n * sizeof(double));
  block(draw->varianceTestFits, nTest * sizeof(double));
  block(draw->forestFits, n * draw->numForests * sizeof(double));
  block(draw->glue, draw->numAmplitudes * sizeof(double));
  block(draw->splitProbabilities, draw->numPredictors * sizeof(double));
  block(draw->logLikelihood, n * sizeof(double));
  block(draw->ordinalThresholds, draw->numOrdinalThresholds * sizeof(double));
  block(draw->varcount, draw->numPredictors * draw->numVariableCountForests *
                          sizeof(std::uint32_t));
  if (copy.calls == 0) {
    copy.mask = mask;
    copy.blocks = blocks;
  } else {
    if (mask != copy.mask) copy.maskSteady = false;
    if (blocks != copy.blocks) copy.blocksSteady = false;
  }
  ++copy.calls;
  if (draw->drawIndex != recorder.target) return 0;
  auto take = [](std::vector<double>& to, const double* from, size_t extent) {
    if (from != nullptr) to.assign(from, from + extent);
  };
  take(copy.train, draw->train, n * locations);
  take(copy.test, draw->test, nTest * locations);
  take(copy.variance, draw->varianceFits, n);
  take(copy.varianceTest, draw->varianceTestFits, nTest);
  take(copy.forestFits, draw->forestFits, n * draw->numForests);
  take(copy.glue, draw->glue, draw->numAmplitudes);
  take(copy.split, draw->splitProbabilities, draw->numPredictors);
  take(copy.logLikelihood, draw->logLikelihood, n);
  take(copy.thresholds, draw->ordinalThresholds, draw->numOrdinalThresholds);
  if (draw->varcount != nullptr)
    copy.varcount.assign(draw->varcount,
                         draw->varcount +
                           draw->numPredictors * draw->numVariableCountForests);
  copy.sigma = draw->sigma;
  return 0;
}

// A registered observer receives every channel the fit carries whether or not
// the caller stores it: over an empty Results, on two chains running on two
// threads, each carried channel is non-null on every call, every other one is
// null, and each equals what a twin storing every channel recorded at the
// same draw. So storing or not moves no draw either. A variance forest's
// sigma is NaN in the draw and in the stored slab. The variance forest's
// moves and the negative binomial's log-likelihood take log-gammas on both
// workers, and the Student-t log-likelihood at a fixed df of 3.5 takes the t
// density where R's dt would reach the C library's lgamma, which a
// ThreadSanitizer build reports should any of them write a process-wide
// global.
static void testDrawCallbackCarriesEveryChannel() {
  const size_t n = 120, p = 3, nTest = 15, numChains = 2, numBurnIn = 5,
               numSamples = 3;
  std::uint64_t savedRngState = rngState;
  rngState = 20261107u;
  std::vector<double> x(n * p), y(n), z(n), ordinal(n), counts(n),
    xTest(nTest * p);
  for (double& v : x) v = runif01();
  for (double& v : xTest) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    z[i] = runif01() < 0.5 ? 1.0 : 0.0;
    y[i] = x[i] + z[i] * (1.0 + x[i + 2 * n]) +
      (0.2 + x[i + n]) * (runif01() - 0.5);
    double s = x[i] + 0.4 * (runif01() - 0.5);
    ordinal[i] = s < 0.35 ? 1.0 : s < 0.65 ? 2.0 : 3.0;
    counts[i] = std::floor(6.0 * x[i] * (1.0 + z[i]));
  }
  rngState = savedRngState;

  const std::vector<double> testTreatment = treatmentIndicators(z.data(), nTest);
  enum Arm { dartArm, ordinalArm, varianceArm, nbinomArm, studentArm, bcfArm };
  struct ArmSpec {
    Arm arm;
    const char* name;
    unsigned expected;
  };
  const unsigned always = seenTrain | seenVarcount;
  const ArmSpec arms[] = {
    {dartArm, "gaussian under DART",
     always | seenTest | seenSplit | seenLogLikelihood},
    {ordinalArm, "ordinal",
     always | seenTest | seenLogLikelihood | seenThresholds},
    {varianceArm, "variance forest",
     always | seenTest | seenVariance | seenVarianceTest | seenLogLikelihood},
    {nbinomArm, "negative binomial, drawn shape",
     always | seenTest | seenLogLikelihood},
    {studentArm, "Student-t, fixed df 3.5",
     always | seenTest | seenLogLikelihood},
    {bcfArm, "BCF", always | seenTest | seenForestFits | seenGlue}};

  for (const ArmSpec& spec : arms) {
    auto build = [&](std::vector<ext_rng*>& rngs)
      -> std::unique_ptr<ConstantLeafSampler> {
      rngs = makeDrawRngs(numChains, 9100);
      SamplerOptions options;
      options.numTrees = 10;
      options.numChains = numChains;
      options.numThreads = numChains;
      std::unique_ptr<ConstantLeafSampler> sampler;
      if (spec.arm == bcfArm) {
        AmplitudeSpec amplitude;
        amplitude.mu.numTrees = 10; amplitude.mu.base = 0.95;
        amplitude.mu.power = 2.0;
        amplitude.tau.numTrees = 5; amplitude.tau.base = 0.25;
        amplitude.tau.power = 3.0;
        amplitude.z = z.data();
        sampler = std::make_unique<ConstantLeafSampler>(
          x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
          0.37804942330213542, options, amplitude, rngs.data());
      } else {
        if (spec.arm == dartArm) options.useDart = true;
        if (spec.arm == ordinalArm) options.numCategories = 3;
        if (spec.arm == varianceArm) options.numVarianceTrees = 3;
        if (spec.arm == nbinomArm) options.shape = -1.0;
        if (spec.arm == studentArm) options.residualDf = 3.5;
        const double* response = spec.arm == ordinalArm ? ordinal.data()
          : spec.arm == nbinomArm                       ? counts.data()
                                                        : y.data();
        ResponseFamily family = spec.arm == ordinalArm ? ResponseFamily::ordinal
          : spec.arm == nbinomArm ? ResponseFamily::nbinom
                                  : ResponseFamily::gaussian;
        sampler = std::make_unique<ConstantLeafSampler>(
          x.data(), response, n, p, nullptr, nullptr, family, 1.0, 3.0,
          0.37804942330213542, options, rngs.data());
      }
      sampler->setTestPredictors(xTest.data(), nTest);
      if (spec.arm == bcfArm)
        sampler->setTestBasis(1, testTreatment.data(), 2);
      return sampler;
    };

    // the twin storing every channel
    std::vector<ext_rng*> storedRngs;
    std::unique_ptr<ConstantLeafSampler> stored = build(storedRngs);
    size_t draws = numSamples * numChains;
    size_t numForests = stored->numForests();
    size_t numAmplitudes = stored->totalAmplitudes();
    size_t numThresholds = stored->numOrdinalThresholds();
    std::vector<double> sigma(draws), train(n * draws), test(nTest * draws),
      variance(n * draws), varianceTest(nTest * draws),
      forestFits(n * numForests * draws), glue(numAmplitudes * draws),
      split(p * draws), logLikelihood(n * draws),
      thresholds(numThresholds * draws);
    std::vector<std::uint32_t> varcount(p * draws);
    Results all;
    all.sigma = sigma.data();
    all.trainingFits = train.data();
    all.testFits = test.data();
    all.varianceFits = variance.data();
    all.varianceTestFits = varianceTest.data();
    all.forestFits = forestFits.data();
    all.glue = numAmplitudes > 0 ? glue.data() : nullptr;
    all.splitProbabilities = split.data();
    all.logLikelihood = logLikelihood.data();
    all.ordinalThresholds = numThresholds > 0 ? thresholds.data() : nullptr;
    all.numOrdinalThresholds = numThresholds;
    all.variableCounts = varcount.data();
    stored->run(numBurnIn, numSamples, all);
    stored.reset();
    destroyDrawRngs(storedRngs);

    // the observer over an empty Results
    std::vector<ext_rng*> rngs;
    std::unique_ptr<ConstantLeafSampler> observed = build(rngs);
    ChannelRecorder recorder;
    recorder.chains.resize(numChains);
    DrawHook hook{&channelRecorderCallback, &recorder};
    Results none;
    bartcore::CallbackStop stopped = staleStop();
    bool canceled =
      observed->run(numBurnIn, numSamples, none, {}, {}, hook, &stopped);
    observed.reset();
    destroyDrawRngs(rngs);

    std::string what;
    auto label = [&](const char* text) {
      what = std::string("observer channels, ") + spec.name + ": " + text;
      return what.c_str();
    };
    check(!canceled && !asked(stopped), label("the run completes"));
    bool masks = true, values = true;
    for (size_t c = 0; c < numChains; ++c) {
      const ChannelCopy& copy = recorder.chains[c];
      masks &= copy.calls == numSamples && copy.maskSteady &&
               copy.mask == spec.expected;
      size_t slot = c * numSamples + recorder.target;
      auto slab = [slot](const std::vector<double>& from, size_t extent) {
        return std::vector<double>(from.begin() + slot * extent,
                                   from.begin() + (slot + 1) * extent);
      };
      auto agrees = [&](const std::vector<double>& seen, unsigned bit,
                        const std::vector<double>& from, size_t extent) {
        return !(spec.expected & bit) || sameBits(seen, slab(from, extent));
      };
      values &= agrees(copy.train, seenTrain, train, n);
      values &= agrees(copy.test, seenTest, test, nTest);
      values &= agrees(copy.variance, seenVariance, variance, n);
      values &= agrees(copy.varianceTest, seenVarianceTest, varianceTest,
                       nTest);
      values &= agrees(copy.forestFits, seenForestFits, forestFits,
                       n * numForests);
      values &= agrees(copy.glue, seenGlue, glue, numAmplitudes);
      values &= agrees(copy.split, seenSplit, split, p);
      values &= agrees(copy.logLikelihood, seenLogLikelihood, logLikelihood,
                       n);
      values &= agrees(copy.thresholds, seenThresholds, thresholds,
                       numThresholds);
      values &= copy.varcount ==
        std::vector<std::uint32_t>(varcount.begin() + slot * p,
                                   varcount.begin() + (slot + 1) * p);
      double storedSigma = sigma[slot];
      values &= spec.arm == varianceArm
        ? std::isnan(copy.sigma) && std::isnan(storedSigma)
        : copy.sigma == storedSigma;
    }
    check(masks, label("every carried channel is non-null on every call and "
                       "no other is"));
    check(values, label("each equals the stored twin's draw"));

    // each chain's scratch is one block per channel, the same on every call,
    // and no two blocks of any chain overlap
    std::vector<std::pair<std::uintptr_t, std::uintptr_t>> every;
    bool steady = true;
    for (const ChannelCopy& copy : recorder.chains) {
      steady &= copy.blocksSteady;
      every.insert(every.end(), copy.blocks.begin(), copy.blocks.end());
    }
    std::sort(every.begin(), every.end());
    bool disjoint = !every.empty();
    for (size_t k = 1; k < every.size(); ++k)
      disjoint &= every[k].first >= every[k - 1].second;
    check(steady && disjoint,
          label("each chain's scratch is its own, one block per channel"));
  }
  printf("ok: an observer receives every channel the fit carries\n");
}

static void testRunCancellation(ext_rng* rng) {
  const size_t n = 300, p = 3;
  std::vector<double> x(n * p), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) y[i] = x[i] + 0.1 * runif01();

  // a poll that never fires runs to completion and returns false, filling
  // the results as usual
  {
    SamplerOptions options;
    options.numTrees = 25;
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                           ResponseFamily::gaussian, 1.0, 3.0,
                           0.37804942330213542, options, &rng);
    const size_t numSamples = 20;
    std::vector<double> sigmaDraws(numSamples, 0.0);
    Results results;
    results.sigma = sigmaDraws.data();
    std::function<bool()> never = []() { return false; };
    bool canceled = sampler.run(10, numSamples, results, never);
    check(!canceled, "cancellation: non-firing poll completes");
    check(sigmaDraws[numSamples - 1] > 0.0,
          "cancellation: completed run filled results");
  }

  // a firing poll stops the single-chain run and returns true, after
  // consulting the predicate at least once
  {
    SamplerOptions options;
    options.numTrees = 25;
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                           ResponseFamily::gaussian, 1.0, 3.0,
                           0.37804942330213542, options, &rng);
    int calls = 0;
    std::function<bool()> always = [&calls]() { ++calls; return true; };
    std::vector<double> sigmaDraws(100000, 0.0);
    Results results;
    results.sigma = sigmaDraws.data();
    bool canceled = sampler.run(0, 100000, results, always);
    check(canceled, "cancellation: single-chain poll stops the run");
    check(calls >= 1, "cancellation: poll consulted");
  }

  // the worker-thread arms below all run four chains over four threads
  const size_t numChains = 4;
  SamplerOptions workerOptions;
  workerOptions.numTrees = 25;
  workerOptions.numChains = numChains;
  workerOptions.numThreads = numChains;
  auto makeRngs = [&](uint_least32_t seedBase) {
    std::vector<ext_rng*> rngs(numChains);
    for (size_t c = 0; c < numChains; ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], seedBase + static_cast<uint_least32_t>(c));
    }
    return rngs;
  };
  auto destroyRngs = [](std::vector<ext_rng*>& rngs) {
    for (size_t c = rngs.size(); c > 0; --c) ext_rng_destroy(rngs[c - 1]);
  };
  auto msecSince = [](std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double, std::milli>(
      std::chrono::steady_clock::now() - start).count();
  };

  // multi-chain: the poll fires, every worker stops, and run returns true.
  // The poll fires before the workers start and every worker tests the flag
  // once a sweep, so the run unwinds at once rather than at a fixed tick.
  //
  // This arm and the latency one below bound the return at 75ms, well under a
  // tick: the wait a tick regression would reintroduce costs its full 100ms
  // whatever the host does, while an honest return costs a thread spawn and a
  // sweep or two, which only scheduling delay on a small, loaded runner
  // inflates. Anything below 100ms discriminates the same; the margin is
  // there so CI noise does not.
  //
  // The bound is on the FASTEST of a few runs. A tick wait is charged to
  // every run, so the fastest still fails it, while a delay the machine adds
  // - the process's first thread spawn, which this arm pays, or a runner
  // with fewer cores than chains - has to land on every run to fail an honest
  // return.
  const size_t numTimedRuns = 5;
  {
    double fastest = HUGE_VAL;
    bool allCanceled = true;
    for (size_t r = 0; r < numTimedRuns; ++r) {
      std::vector<ext_rng*> rngs = makeRngs(2000);
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                             ResponseFamily::gaussian, 1.0, 3.0,
                             0.37804942330213542, workerOptions, rngs.data());
      std::function<bool()> always = []() { return true; };
      std::vector<double> sigmaDraws(numChains * 100000, 0.0);
      Results results;
      results.sigma = sigmaDraws.data();
      auto start = std::chrono::steady_clock::now();
      allCanceled &= sampler.run(0, 100000, results, always);
      fastest = std::min(fastest, msecSince(start));
      destroyRngs(rngs);
    }
    check(allCanceled, "cancellation: multi-chain poll stops all workers");
    check(fastest < 75.0, "cancellation: multi-chain cancel returns promptly");
  }

  // multi-chain latency: a run whose chains take a millisecond returns in a
  // millisecond, where the timer loop this replaced charged every call - the
  // single sweep an embedding host makes in an outer loop included - up to a
  // full 100ms tick, which no load could bring it under.
  {
    const size_t numSamples = 2;
    std::function<bool()> never = []() { return false; };
    double fastest = HUGE_VAL;
    bool anyCanceled = false, allFilled = true;
    for (size_t r = 0; r < numTimedRuns; ++r) {
      std::vector<ext_rng*> rngs = makeRngs(3000);
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                             ResponseFamily::gaussian, 1.0, 3.0,
                             0.37804942330213542, workerOptions, rngs.data());
      std::vector<double> sigmaDraws(numChains * numSamples, 0.0);
      Results results;
      results.sigma = sigmaDraws.data();
      auto start = std::chrono::steady_clock::now();
      anyCanceled |= sampler.run(0, numSamples, results, never);
      fastest = std::min(fastest, msecSince(start));
      allFilled &=
        sigmaDraws[(numChains - 1) * numSamples + numSamples - 1] > 0.0;
      destroyRngs(rngs);
    }
    check(!anyCanceled, "latency: short multi-chain run completes");
    check(allFilled, "latency: every chain filled its slab");
    check(fastest < 75.0,
          "latency: multi-chain run returns without a tick wait");
  }

  // a run polls once before any chain sweeps, on both paths, so a pending
  // interrupt stops even a one-sweep run however the threads are scheduled:
  // with workers, chains that finish before the main thread reaches its wait
  // would otherwise leave the run unpolled. The poll lingers before it
  // answers, so a poll made only once the workers had started would see the
  // sweep hook fire meanwhile. Nothing is drawn, so the sampler then draws
  // what a fresh one does. A run of no sweeps is polled too. Two threads run
  // two chains each, four one each.
  for (size_t numThreads : {size_t(1), size_t(2), numChains}) {
    std::string path =
      numThreads == 1 ? "inline" : std::to_string(numThreads) + " workers";
    SamplerOptions options = workerOptions;
    options.numThreads = numThreads;
    std::vector<ext_rng*> rngs = makeRngs(6000), freshRngs = makeRngs(6000);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    ConstantLeafSampler fresh(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, freshRngs.data());
    std::atomic<size_t> sweeps(0);
    SweepCallback countSweep = [](void* context, ChainView&, size_t, size_t,
                                  bool) {
      static_cast<std::atomic<size_t>*>(context)->fetch_add(1);
      return 0;
    };
    size_t polls = 0;
    std::function<bool()> pending = [&polls]() {
      if (++polls == 1)
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
      return true;
    };
    Results none;
    bool canceled =
      sampler.run(0, 1, none, pending, SweepHook{countSweep, &sweeps});
    check(canceled && polls == 1 && sweeps.load() == 0,
          (path + ": a pending interrupt stops a one-sweep run before any "
                  "chain sweeps").c_str());
    size_t zeroPolls = 0;
    std::function<bool()> pendingAtZero = [&zeroPolls]() {
      ++zeroPolls;
      return true;
    };
    check(sampler.run(0, 0, none, pendingAtZero) && zeroPolls == 1,
          (path + ": a pending interrupt stops a run of no sweeps").c_str());
    const size_t numSamples = 3;
    std::vector<double> after(numChains * numSamples),
      fromFresh(numChains * numSamples);
    Results afterResults, freshResults;
    afterResults.sigma = after.data();
    freshResults.sigma = fromFresh.data();
    sampler.run(0, numSamples, afterResults);
    fresh.run(0, numSamples, freshResults);
    check(after == fromFresh,
          (path + ": a run canceled before its first sweep draws nothing")
            .c_str());
    destroyRngs(freshRngs);
    destroyRngs(rngs);
  }

  // verbose: every chain's queued lines reach the console, whatever the
  // workers' interleaving - the flush after the join prints whatever the
  // ticks did not. Nothing here is timed.
  {
    SamplerOptions options = workerOptions;
    options.verbose = true;
    options.printEvery = 50;
    const size_t numSamples = 200;
    std::vector<ext_rng*> rngs = makeRngs(4000);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                           ResponseFamily::gaussian, 1.0, 3.0,
                           0.37804942330213542, options, rngs.data());
    std::vector<double> sigmaDraws(numChains * numSamples, 0.0);
    Results results;
    results.sigma = sigmaDraws.data();
    std::string text;
    beginPrintCapture(text);
    bool canceled = sampler.run(0, numSamples, results);
    endPrintCapture();
    size_t lines = 0;
    for (size_t at = text.find("iteration: "); at != std::string::npos;
         at = text.find("iteration: ", at + 1))
      ++lines;
    check(!canceled, "verbose: multi-chain run completes");
    check(lines == numChains * (numSamples / options.printEvery),
          "verbose: every chain's progress lines reach the console");
    destroyRngs(rngs);
  }

  // verbose: a line queued while the chains are running is flushed by the
  // wait's TIMEOUT rather than held until the join - bounding that flush is
  // why the wait keeps a timeout. The poll and every flush run on the main
  // thread, so the poll reads the capture and sees what has been printed.
  //
  // No wall clock is asserted on, because the clock is what made an earlier
  // form of this arm flaky: it grew a run until its MEASURED length passed a
  // tick, but the measurement covers setup and the post-join flush too, so a
  // run could clear 100ms with its chains finishing inside the first wait,
  // leaving nothing flushed before the join. Here the run asks for more
  // samples than any host draws in the time the arm takes, so every poll
  // happens with chains still running and the capture can only grow through a
  // flush the loop itself ran. The first poll comes before any worker starts,
  // so a line appearing after it was flushed by the loop - which flushes only
  // when wait_for times out, since the predicate re-tests the count under the
  // lock and the chains are nowhere near done. Load can only delay that
  // flush, never skip it. The poll cancels as soon as it sees the line, so
  // the arm costs one tick.
  {
    SamplerOptions options = workerOptions;
    options.verbose = true;
    options.printEvery = 10;
    const size_t numSamples = 100000;
    std::vector<ext_rng*> rngs = makeRngs(5000);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                           ResponseFamily::gaussian, 1.0, 3.0,
                           0.37804942330213542, options, rngs.data());
    std::vector<double> sigmaDraws(numChains * numSamples, 0.0);
    Results results;
    results.sigma = sigmaDraws.data();
    std::string text;
    size_t polls = 0, textAfterFirstFlush = 0;
    bool flushedByTimeout = false;
    std::function<bool()> watch = [&]() {
      if (++polls == 1) {
        textAfterFirstFlush = text.size();
        return false;
      }
      if (text.find("iteration: ", textAfterFirstFlush) != std::string::npos)
        flushedByTimeout = true;
      return flushedByTimeout;
    };
    beginPrintCapture(text);
    bool canceled = sampler.run(0, numSamples, results, watch);
    endPrintCapture();
    check(flushedByTimeout, "verbose: queued lines flush before the join");
    // the check above reports on a run that was still going: the poll that
    // saw the line is the one that stopped it
    check(canceled, "verbose: the flush was seen with chains still running");
    destroyRngs(rngs);
  }

  printf("ok: run cancellation\n");
}

static void testEndToEndProbit(ext_rng* rng) {
  const size_t n = 800, p = 3;
  std::vector<double> x(n * p), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double eta = 2.0 * (x[i] - 0.5);
    double probability = 0.5 * std::erfc(-eta / std::sqrt(2.0));
    y[i] = runif01() < probability ? 1.0 : 0.0;
  }

  SamplerOptions options;
  options.numTrees = 50;
  options.nodeScale = 3.0;
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::probit,
                         1.0, 3.0, 1.0, options, &rng);

  const size_t numBurnIn = 150, numSamples = 200;
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(numBurnIn, numSamples, results);

  // monotone signal in x1: mean latent fit should increase across quartiles
  double lowSum = 0.0, highSum = 0.0;
  size_t lowCount = 0, highCount = 0;
  for (size_t s = 0; s < numSamples; ++s) {
    for (size_t i = 0; i < n; ++i) {
      if (x[i] < 0.25) { lowSum += trainingFits[i + s * n]; ++lowCount; }
      if (x[i] > 0.75) { highSum += trainingFits[i + s * n]; ++highCount; }
    }
  }
  check(highSum / (double) highCount > lowSum / (double) lowCount + 0.3,
        "end-to-end probit: monotone signal recovered");

  printf("ok: end-to-end probit\n");
}

static void testEndToEndLogistic(ext_rng* rng) {
  const size_t n = 800, p = 3;
  std::vector<double> x(n * p), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double eta = 4.0 * (x[i] - 0.5);
    double probability = 1.0 / (1.0 + std::exp(-eta));
    y[i] = runif01() < probability ? 1.0 : 0.0;
  }

  SamplerOptions options;
  options.numTrees = 50;
  options.nodeScale = 3.0;
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                         ResponseFamily::logistic, 1.0, 3.0, 1.0, options,
                         &rng);

  const size_t numBurnIn = 150, numSamples = 200;
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(numBurnIn, numSamples, results);

  // monotone signal in x1 on the log-odds scale
  double lowSum = 0.0, highSum = 0.0;
  size_t lowCount = 0, highCount = 0;
  for (size_t s = 0; s < numSamples; ++s) {
    for (size_t i = 0; i < n; ++i) {
      if (x[i] < 0.25) { lowSum += trainingFits[i + s * n]; ++lowCount; }
      if (x[i] > 0.75) { highSum += trainingFits[i + s * n]; ++highCount; }
    }
  }
  double lowFit = lowSum / (double) lowCount;
  double highFit = highSum / (double) highCount;
  check(highFit > lowFit + 0.5, "end-to-end logistic: monotone signal recovered");

  // the fits should be calibrated to the quartiles' empirical log odds
  double lowRate = 0.0, highRate = 0.0;
  for (size_t i = 0; i < n; ++i) {
    if (x[i] < 0.25) lowRate += y[i] / ((double) lowCount / numSamples);
    if (x[i] > 0.75) highRate += y[i] / ((double) highCount / numSamples);
  }
  double lowProbability = 1.0 / (1.0 + std::exp(-lowFit));
  double highProbability = 1.0 / (1.0 + std::exp(-highFit));
  checkNear(lowProbability, lowRate, 0.1, "logistic low-quartile calibration");
  checkNear(highProbability, highRate, 0.1, "logistic high-quartile calibration");

  // omega latents are exposed and positive
  const double* omega = sampler.latents(0);
  bool omegaValid = omega != nullptr;
  for (size_t i = 0; i < n && omegaValid; ++i)
    omegaValid = omega[i] > 0.0 && std::isfinite(omega[i]);
  check(omegaValid, "logistic latents expose positive omega draws");

  printf("ok: end-to-end logistic\n");
}

// Integer frequency weights in the logistic family are exactly row
// replication: a weight-w observation's Polya-Gamma latent is PG(w, psi),
// drawn as the sum of w PG(1, psi) variates
// (docs/design/weighted-logistic.md),
// so its contribution to every leaf sufficient statistic equals that of w
// identical rows. The distinguishing consequence this case pins is that the
// fitted success probability in a region tracks the WEIGHTED empirical rate
// there, sum(w*y)/sum(w) - i.e. the empirical rate of the replicated data -
// not the unweighted rate. Outcome-tied weights (successes counted
// wSuccess-fold) separate the two, so honoring the weights pulls the fit
// materially above the unweighted curve; the loglik precedent (testLogLikelihood
// case 4) and inst/tinytest/test-weighted-logistic.R cover the rest.
static void testWeightedLogistic(ext_rng* rng) {
  const size_t n = 800, p = 3;
  const double wSuccess = 4.0, wFailure = 1.0;
  std::vector<double> x(n * p), y(n), w(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double eta = 4.0 * (x[i] - 0.5);
    double probability = 1.0 / (1.0 + std::exp(-eta));
    y[i] = runif01() < probability ? 1.0 : 0.0;
    w[i] = y[i] != 0.0 ? wSuccess : wFailure;
  }

  SamplerOptions options;
  options.numTrees = 50;
  options.nodeScale = 3.0;

  // (1) determinism: identical weights and seed reproduce the draw bit for
  // bit. This is an identical-construction comparison, so it is immune to the
  // heap-layout / SIMD-reduction-split sensitivity that makes cross-sampler
  // bitwise checks (e.g. weighted vs replicated) unreliable in this harness -
  // which is why the replication equivalence below is asserted statistically.
  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 908) != 0 ||
      ext_rng_setSeed(rngB, 908) != 0) {
    check(false, "weighted logistic: rng creation");
    return;
  }
  ConstantLeafSampler a(x.data(), y.data(), n, p, w.data(), nullptr,
                   ResponseFamily::logistic, 1.0, 3.0, 1.0, options, &rngA);
  ConstantLeafSampler b(x.data(), y.data(), n, p, w.data(), nullptr,
                   ResponseFamily::logistic, 1.0, 3.0, 1.0, options, &rngB);
  const size_t detBurnIn = 20, detSamples = 30;
  std::vector<double> fitsA(n * detSamples), fitsB(n * detSamples);
  Results rA, rB;
  rA.trainingFits = fitsA.data();
  rB.trainingFits = fitsB.data();
  a.run(detBurnIn, detSamples, rA);
  b.run(detBurnIn, detSamples, rB);
  bool identical = true;
  for (size_t i = 0; i < n * detSamples && identical; ++i)
    identical = fitsA[i] == fitsB[i];
  check(identical, "weighted logistic is deterministic under a fixed seed");
  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);

  // (2) a full weighted fit
  ConstantLeafSampler wsampler(x.data(), y.data(), n, p, w.data(), nullptr,
                          ResponseFamily::logistic, 1.0, 3.0, 1.0, options, &rng);
  const size_t numBurnIn = 150, numSamples = 200;
  std::vector<double> wfits(n * numSamples);
  Results wres;
  wres.trainingFits = wfits.data();
  wsampler.run(numBurnIn, numSamples, wres);

  // the log-odds fit stays monotone in x1
  double lowSum = 0.0, highSum = 0.0;
  size_t lowCount = 0, highCount = 0;
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i) {
      if (x[i] < 0.25) { lowSum += wfits[i + s * n]; ++lowCount; }
      if (x[i] > 0.75) { highSum += wfits[i + s * n]; ++highCount; }
    }
  double lowFit = lowSum / (double) lowCount;
  double highFit = highSum / (double) highCount;
  check(highFit > lowFit + 0.5, "weighted logistic recovers monotone signal");

  // the weight-specific claim: each quartile's fitted probability calibrates
  // to that quartile's WEIGHTED success rate sum(w*y)/sum(w), the rate the
  // replicated data would exhibit. Since successes are up-weighted, the
  // unweighted rate sum(y)/count is strictly lower - so calibrating to the
  // weighted rate is exactly what an honored weight does and a dropped or
  // miswired one does not.
  double lowNum = 0.0, lowDen = 0.0, highNum = 0.0, highDen = 0.0;
  for (size_t i = 0; i < n; ++i) {
    if (x[i] < 0.25) { lowNum += w[i] * y[i]; lowDen += w[i]; }
    if (x[i] > 0.75) { highNum += w[i] * y[i]; highDen += w[i]; }
  }
  double lowWeightedRate = lowNum / lowDen;
  double highWeightedRate = highNum / highDen;
  double lowProbability = 1.0 / (1.0 + std::exp(-lowFit));
  double highProbability = 1.0 / (1.0 + std::exp(-highFit));
  // 0.12 clears the ~0.1 Monte Carlo calibration error the unweighted analog
  // (testEndToEndLogistic) tolerates at this n, while staying well inside the
  // >=0.2 low-quartile gap that dropping the weights would open.
  checkNear(lowProbability, lowWeightedRate, 0.12,
            "weighted logistic calibrates to the low-quartile weighted rate");
  checkNear(highProbability, highWeightedRate, 0.12,
            "weighted logistic calibrates to the high-quartile weighted rate");

  // omega latents stay positive and finite
  const double* omega = wsampler.latents(0);
  bool omegaValid = omega != nullptr;
  for (size_t i = 0; i < n && omegaValid; ++i)
    omegaValid = omega[i] > 0.0 && std::isfinite(omega[i]);
  check(omegaValid, "weighted logistic omega positive and finite");

  // (3) the counts ARE the PG shape, yet a swap draws nothing: omega stands
  // until the next sweep, which draws it against the new counts before the
  // trees read it, so a swapped sampler runs BITWISE as one created with the
  // new counts.
  std::vector<double> w2(n);
  for (size_t i = 0; i < n; ++i) w2[i] = 1.0 + (double) (i % 3);
  ext_rng* rngC = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngD = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngC == NULL || rngD == NULL || ext_rng_setSeed(rngC, 5150) != 0 ||
      ext_rng_setSeed(rngD, 5150) != 0) {
    check(false, "weighted logistic: swap rng creation");
    return;
  }
  ConstantLeafSampler built(x.data(), y.data(), n, p, w2.data(), nullptr,
                   ResponseFamily::logistic, 1.0, 3.0, 1.0, options, &rngC);
  ConstantLeafSampler swapped(x.data(), y.data(), n, p, w.data(), nullptr,
                   ResponseFamily::logistic, 1.0, 3.0, 1.0, options, &rngD);
  swapped.setWeights(w2.data());
  bool swapKept = true;
  for (size_t i = 0; i < n; ++i)
    swapKept &= swapped.latents(0)[i] == 0.25 * w[i];
  check(swapKept, "a logistic weight swap keeps omega");
  std::vector<double> builtFits(n * 4), swappedFits(n * 4);
  Results builtResults, swappedResults;
  builtResults.trainingFits = builtFits.data();
  swappedResults.trainingFits = swappedFits.data();
  built.run(2, 4, builtResults);
  swapped.run(2, 4, swappedResults);
  bool swapMatches = builtFits == swappedFits;
  for (size_t i = 0; i < n; ++i)
    swapMatches &= swapped.latents(0)[i] == built.latents(0)[i];
  check(swapMatches, "a logistic weight swap runs as creation with the counts");
  ext_rng_destroy(rngD);
  ext_rng_destroy(rngC);

  printf("ok: weighted logistic\n");
}

// A cancel polled inside a Polya-Gamma latent refresh stops the sweep there.
// The rows are drawn by the sum of their units, forced, and the first three
// rows' counts are each about half InterruptPoll::pollDraws, so the cancel's
// second call - the first is the sweep's own - falls in the refresh's third row.
// Logistic and a fixed nbinom shape keep rows 0 and 1 at this sweep's draw and
// the rest at the previous one; a drawn nbinom shape puts the whole refresh
// back. That one's other counts are small, so that the shape is too and the
// cancel falls past its first row, which a twin never canceled shows. The
// chain runs on and its state restores, and a drawn shape past its end
// is refused at install.
static void testRefreshInterrupt() {
  const size_t n = 6;
  const double count = 30000.0;
  std::vector<double> x = {0.1, 0.5, 0.9, 0.3, 0.7, 0.2};
  std::vector<double> binary = {0, 1, 0, 1, 1, 0}, small = {0, 2, 1, 4, 3, 5};
  std::vector<double> spread = {count, count, count, 0, 2, 1},
                      weights(n, count);
  struct Case {
    const char* name;
    ResponseFamily family;
    const double* y;
    const double* w;
    double shape;
  };
  const Case cases[] = {
    {"logistic", ResponseFamily::logistic, binary.data(), weights.data(), -1.0},
    {"fixed nbinom", ResponseFamily::nbinom, small.data(), nullptr, count},
    {"drawn nbinom", ResponseFamily::nbinom, spread.data(), nullptr, -1.0}};
  for (const Case& c : cases) {
    std::string name(c.name);
    SamplerOptions options;
    options.numTrees = 5;
    options.shape = c.shape;
    ext_rng* rngs[2];
    std::unique_ptr<ConstantLeafSampler> twins[2];
    Results none;
    for (int k = 0; k < 2; ++k) {
      rngs[k] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[k], 20261004u);
      twins[k] = std::make_unique<ConstantLeafSampler>(
        x.data(), c.y, n, 1, c.w, nullptr, c.family, 1.0, 3.0, 1.0, options,
        &rngs[k]);
      twins[k]->setLatentMethod(LatentMethod::split);
      twins[k]->setGammaRowTestSettings(everyRowPolyaGamma);
      twins[k]->run(1, 0, none);
    }
    ConstantLeafSampler& sampler = *twins[0];
    std::vector<double> before(sampler.latents(0), sampler.latents(0) + n);
    const double* working = TestPeer::workingResponse(sampler.chain(0));
    std::vector<double> workingBefore(working, working + n);
    double shapeBefore = sampler.chain(0).shape();
    int calls = 0;
    std::function<bool()> cancel = [&calls]() { return ++calls >= 2; };
    bool stopped = sampler.chain(0).run(1, 0, none, nullptr, 0, &cancel);
    check(stopped && calls == 2,
          (name + ": a refresh stops at its own poll").c_str());
    size_t moved = 0;
    bool prefix = true, valid = true;
    for (size_t i = 0; i < n; ++i) {
      double omega = sampler.latents(0)[i];
      valid = valid && omega > 0.0 && std::isfinite(omega);
      if (omega == before[i]) continue;
      prefix = prefix && moved == i;
      ++moved;
    }
    check(valid, (name + ": every latent is finite and positive").c_str());
    if (c.shape > 0.0 || c.family == ResponseFamily::logistic)
      check(prefix && moved == 2,
            (name + ": the drawn rows lead and the rest are as they were")
              .c_str());
    else {
      // a shape drawn this small leaves rows 0 and 1 drawn at the cancel
      twins[1]->run(1, 0, none);
      double drawn = twins[1]->chain(0).shape();
      check(drawn != shapeBefore && drawn < 0.05 * count,
            (name + ": the canceled refresh drew rows before it stopped")
              .c_str());
      check(moved == 0 && sampler.chain(0).shape() == shapeBefore &&
              std::equal(workingBefore.begin(), workingBefore.end(),
                         TestPeer::workingResponse(sampler.chain(0))),
            (name + ": the shape, every latent and the working response are "
                    "put back").c_str());
    }
    sampler.run(1, 0, none);
    valid = true;
    for (size_t i = 0; i < n; ++i)
      valid = valid && sampler.latents(0)[i] > 0.0 &&
              std::isfinite(sampler.latents(0)[i]);
    SamplerStateData state;
    sampler.getState(state);
    check(valid && sampler.setState(state, nullptr),
          (name + ": the chain runs on and its state restores").c_str());
    if (c.shape < 0.0 && c.family == ResponseFamily::nbinom) {
      state.chains[0].shape = NBShapePrior::largest;
      check(sampler.setState(state, nullptr),
            "a drawn shape at its prior's end installs");
      state.chains[0].shape = NBShapePrior::largest + 1.0;
      check(!sampler.setState(state, nullptr),
            "a drawn shape past its prior's end is refused");
    }
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }
  printf("ok: latent refresh interrupt\n");
}

// The refresh poll's scope. A host hook's setWeights mid-run draws the same
// latents with no poll, since nothing between it and the host would catch the
// stop, and the sweep's own refresh then stops at its first poll. And a stop
// in a logistic refresh on a linear leaf drops the leaf's cached U'WU, so the
// next draws equal those of a fresh copy of the same state; its rows are
// drawn by the sum of their units, forced, so the refresh reaches a poll.
static void testRefreshInterruptScope() {
  {
    const size_t n = 6;
    std::vector<double> x = {0.1, 0.5, 0.9, 0.3, 0.7, 0.2};
    std::vector<double> y = {0, 1, 0, 1, 1, 0};
    std::vector<double> w(n, 30000.0), w2(n, 30001.0);
    SamplerOptions options;
    options.numTrees = 5;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20261005u);
    ConstantLeafSampler sampler(x.data(), y.data(), n, 1, w.data(), nullptr,
                                ResponseFamily::logistic, 1.0, 3.0, 1.0,
                                options, &rng);
    sampler.setGammaRowTestSettings(everyRowPolyaGamma);
    Results none;
    sampler.run(1, 0, none);
    int calls = 0;
    bool hookReturned = false;
    std::function<bool()> cancel = [&calls]() { return ++calls >= 2; };
    auto body = [&](ChainView&, size_t, size_t, bool) {
      sampler.setWeights(w2.data());
      hookReturned = true;
      return false;
    };
    SweepHook hook = sweepHookOf(body);
    bool stopped =
      sampler.chain(0).run(1, 0, none, nullptr, 0, &cancel, &hook);
    check(stopped && hookReturned && calls == 2,
          "a hook's setWeights draws unpolled, and the sweep's refresh stops");
    ext_rng_destroy(rng);
  }
  {
    const size_t n = 100, p = 2;
    std::vector<double> x(n * p), y(n), w(n, 2000.0);
    for (double& v : x) v = runif01();
    for (size_t i = 0; i < n; ++i) y[i] = runif01() < x[i] ? 1.0 : 0.0;
    const size_t columns[] = {1};
    SamplerOptions options;
    options.numTrees = 5;
    options.leafCovariateColumns = columns;
    options.numLeafCovariates = 1;
    auto make = [&](ext_rng*& rng) {
      rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, 20261006u);
      return std::make_unique<Sampler<LinearGaussianLeaf>>(
        x.data(), y.data(), n, p, w.data(), nullptr, ResponseFamily::logistic,
        1.0, 3.0, 1.0, options, &rng);
    };
    ext_rng *rngA, *rngB;
    auto a = make(rngA);
    auto b = make(rngB);
    for (auto* sampler : {a.get(), b.get()}) {
      sampler->setLatentMethod(LatentMethod::split);
      sampler->setGammaRowTestSettings(everyRowPolyaGamma);
    }
    Results none;
    a->run(5, 0, none);
    int calls = 0;
    std::function<bool()> cancel = [&calls]() { return ++calls >= 2; };
    bool stopped = a->chain(0).run(1, 0, none, nullptr, 0, &cancel);
    SamplerStateData state;
    a->getState(state);
    bool installed = b->setState(state, nullptr);
    const size_t numSamples = 3;
    std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
    Results ra, rb;
    ra.trainingFits = fitsA.data();
    rb.trainingFits = fitsB.data();
    a->run(0, numSamples, ra);
    b->run(0, numSamples, rb);
    double gap = 0.0;
    for (size_t i = 0; i < fitsA.size(); ++i)
      gap = std::max(gap, std::fabs(fitsA[i] - fitsB[i]));
    check(stopped && installed && gap < 1e-9,
          "a linear leaf's draws after a stopped refresh equal a fresh copy's");
    ext_rng_destroy(rngA);
    ext_rng_destroy(rngB);
  }
  printf("ok: refresh interrupt scope\n");
}

// A sweep draws its augmentation variables after the per-sweep hook and ahead
// of the trees. Per augmenting family and setter, a sampler runs one sweep
// whose hook applies the setter; a twin built and run alike applies it between
// sweeps, its generator checked equal to the sampler's at the hook's return,
// and draws the latents by hand. The sweep's latents, with the ordinal
// cutpoints, the drawn negative-binomial shape and the drawn Student-t nu,
// equal the twin's bit for bit. Probit holds k fixed, so the rescaling step,
// which scales z after the draw, declines.
static void testLatentsDrawnFirst() {
  std::uint64_t savedRngState = rngState;
  const size_t n = 60, p = 2;
  std::vector<double> x(n * p), x2, offset(n), mask(n, 1.0);
  for (double& v : x) v = runif01();
  x2 = x;
  for (size_t i = 0; i < n; i += 3) x2[i] = runif01();
  for (size_t i = 0; i < n; ++i) offset[i] = 0.4 * (runif01() - 0.5);
  for (size_t i = 0; i < n; i += 4) mask[i] = 0.0;
  auto column = [&](auto value) {
    std::vector<double> v(n);
    for (size_t i = 0; i < n; ++i) v[i] = value(x[i] + 0.4 * (runif01() - 0.5));
    return v;
  };
  auto binary = [](double s) { return s > 0.5 ? 1.0 : 0.0; };
  auto ordinal = [](double s) { return s < 0.35 ? 1.0 : s < 0.65 ? 2.0 : 3.0; };
  auto count = [](double s) { return std::floor(6.0 * std::max(s, 0.0)); };
  auto continuous = [](double s) { return 1.5 * s; };
  std::vector<double> binary1 = column(binary), binary2 = column(binary);
  std::vector<double> ordinal1 = column(ordinal), ordinal2 = column(ordinal);
  std::vector<double> count1 = column(count), count2 = column(count);
  std::vector<double> real1 = column(continuous), real2 = column(continuous);
  std::vector<double> status(n, 1.0), counts1(n), counts2(n), w1(n), w2(n);
  for (size_t i = 0; i < n; i += 5) status[i] = 0.0;
  for (size_t i = 0; i < n; ++i) {
    counts1[i] = 1.0 + std::floor(3.0 * runif01());
    counts2[i] = 1.0 + std::floor(3.0 * runif01());
    w1[i] = 0.5 + runif01();
    w2[i] = 0.5 + runif01();
  }

  enum class Setter { offset, predictor, response, activeRows, weights };
  struct Family {
    const char* name;
    ResponseFamily family;
    const double* y;
    const double* y2;
    const double* w;
    const double* w2;
    std::size_t numCategories;
    double shape, residualDf;
  };
  const double none = std::numeric_limits<double>::quiet_NaN();
  const Family families[] = {
    {"probit", ResponseFamily::probit, binary1.data(), binary2.data(), nullptr,
     nullptr, 0, none, none},
    {"ordinal", ResponseFamily::ordinal, ordinal1.data(), ordinal2.data(),
     nullptr, nullptr, 3, none, none},
    {"logistic", ResponseFamily::logistic, binary1.data(), binary2.data(),
     counts1.data(), counts2.data(), 0, none, none},
    {"nbinom", ResponseFamily::nbinom, count1.data(), count2.data(), nullptr,
     nullptr, 0, -1.0, none},
    {"Student-t", ResponseFamily::gaussian, real1.data(), real2.data(),
     w1.data(), w2.data(), 0, none, -1.0},
    {"aft", ResponseFamily::aft, real1.data(), real2.data(), nullptr, nullptr,
     0, none, none}};
  const std::pair<Setter, const char*> setters[] = {
    {Setter::offset, "setOffset"},
    {Setter::predictor, "setPredictor"},
    {Setter::response, "setResponse"},
    {Setter::activeRows, "setActiveRows"},
    {Setter::weights, "setWeights"}};

  auto serialized = [](ext_rng* rng) {
    std::vector<unsigned char> out(ext_rng_getSerializedStateLength(rng));
    ext_rng_writeSerializedState(rng, out.data());
    return out;
  };
  for (const Family& family : families) {
    for (const auto& [setter, setterName] : setters) {
      if (setter == Setter::weights && family.w == nullptr) continue;
      std::string name = std::string(family.name) + ", " + setterName;
      SamplerOptions options;
      options.numTrees = 5;
      options.numCategories = family.numCategories;
      options.shape = family.shape;
      options.residualDf = family.residualDf;
      if (family.family == ResponseFamily::aft)
        options.survivalStatus = status.data();
      auto make = [&](ext_rng*& rng) {
        rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
        ext_rng_setSeed(rng, 20261105u);
        return std::make_unique<ConstantLeafSampler>(
          x.data(), family.y, n, p, family.w, nullptr, family.family, 1.0, 3.0,
          0.37804942330213542, options, &rng);
      };
      auto apply = [&](ConstantLeafSampler& sampler) {
        switch (setter) {
        case Setter::offset: sampler.setOffset(offset.data(), false); break;
        case Setter::predictor:
          sampler.setPredictor(x2.data(), false, false);
          break;
        case Setter::response: sampler.setResponse(family.y2, false); break;
        case Setter::activeRows: sampler.setActiveRows(mask.data()); break;
        case Setter::weights: sampler.setWeights(family.w2); break;
        }
      };
      ext_rng *rngA, *rngB;
      auto a = make(rngA);
      auto b = make(rngB);
      Results results;
      a->run(5, 0, results);
      b->run(5, 0, results);

      std::vector<unsigned char> atHook;
      auto body = [&](ChainView&, size_t, size_t, bool) {
        apply(*a);
        atHook = serialized(rngA);
        return false;
      };
      SweepHook hook = sweepHookOf(body);
      a->chain(0).run(1, 0, results, nullptr, 0, nullptr, &hook);
      apply(*b);
      check(serialized(rngB) == atHook,
            (name + ": the twin's generator is the sweep's at the hook")
              .c_str());
      TestPeer::refreshLatents(b->chain(0));

      const ResponseModel& ra = TestPeer::response(a->chain(0));
      const ResponseModel& rb = TestPeer::response(b->chain(0));
      auto agree = [n](const double* u, const double* v) {
        return u == nullptr ? v == nullptr
                            : std::memcmp(u, v, n * sizeof(double)) == 0;
      };
      // a row of a large total has a weight in place of a latent
      bool same = agree(ra.latents(), rb.latents()) &&
                  agree(ra.workingWeights(), rb.workingWeights());
      if (ra.numOrdinalThresholds() > 0)
        same = same && std::equal(ra.ordinalThresholds(),
                                  ra.ordinalThresholds() +
                                    ra.numOrdinalThresholds(),
                                  rb.ordinalThresholds());
      same = same && ra.shape() == rb.shape();
      if (ra.drawsResidualDf())
        same = same && ra.residualDf() == rb.residualDf();
      check(same, (name + ": the sweep's latents are the twin's draw at the "
                          "hook's state").c_str());
      a.reset();
      b.reset();
      ext_rng_destroy(rngA);
      ext_rng_destroy(rngB);
    }
  }
  rngState = savedRngState;
  printf("ok: latents drawn first\n");
}

// A grow-from-root sweep takes the sweep's order too: on probit, ordinal and
// logistic, the latents after one grow sweep, with the ordinal cutpoints, equal
// a twin's drawn by hand at the state the sweep opens on, its generator the
// sampler's at the sweep's start; the grown trees, drawn after, leave them be.
static void testGrowFromRootDrawsFirst() {
  std::uint64_t savedRngState = rngState;
  const size_t n = 60, p = 2;
  std::vector<double> x(n * p), binary(n), ordinal(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double s = x[i] + 0.4 * (runif01() - 0.5);
    binary[i] = s > 0.5 ? 1.0 : 0.0;
    ordinal[i] = s < 0.35 ? 1.0 : s < 0.65 ? 2.0 : 3.0;
  }
  struct Family {
    const char* name;
    ResponseFamily family;
    const double* y;
    std::size_t numCategories;
  };
  const Family families[] = {
    {"probit", ResponseFamily::probit, binary.data(), 0},
    {"ordinal", ResponseFamily::ordinal, ordinal.data(), 3},
    {"logistic", ResponseFamily::logistic, binary.data(), 0}};
  for (const Family& family : families) {
    SamplerOptions options;
    options.numTrees = 5;
    options.numCategories = family.numCategories;
    auto make = [&](ext_rng*& rng) {
      rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, 20261105u);
      return std::make_unique<ConstantLeafSampler>(
        x.data(), family.y, n, p, nullptr, nullptr, family.family, 1.0, 3.0,
        0.37804942330213542, options, &rng);
    };
    ext_rng *rngA, *rngB;
    auto a = make(rngA);
    auto b = make(rngB);
    Results results;
    a->run(5, 0, results);
    b->run(5, 0, results);
    a->chain(0).growForestFromRoot(1);
    TestPeer::refreshLatents(b->chain(0));
    const ResponseModel& ra = TestPeer::response(a->chain(0));
    const ResponseModel& rb = TestPeer::response(b->chain(0));
    bool same = std::equal(ra.latents(), ra.latents() + n, rb.latents());
    if (ra.numOrdinalThresholds() > 0)
      same = same && std::equal(ra.ordinalThresholds(),
                                ra.ordinalThresholds() +
                                  ra.numOrdinalThresholds(),
                                rb.ordinalThresholds());
    check(same, (std::string(family.name) +
                 ": a grow sweep's latents are the twin's draw at its start")
                  .c_str());
    a.reset();
    b.reset();
    ext_rng_destroy(rngA);
    ext_rng_destroy(rngB);
  }
  rngState = savedRngState;
  printf("ok: grow from root draws first\n");
}

// A linear leaf's sweeps draw to the bit as those of a twin that holds no sums,
// which takes every leaf's over its listed rows as it reads them. What the sums
// are stated against changes on the way: the Polya-Gamma precisions each sweep
// of a logistic fit, and the weights and the rows in the likelihood between two
// runs. A vague prior puts leaves below the switch to the square-root factor,
// which read their rows though their sums are held.
static void testLinearLeafHeldSumsAcrossDraws() {
  struct Case {
    const char* name;
    size_t numRows, numCovariates;
    ResponseFamily family = ResponseFamily::gaussian;
    bool weighted = false;
    double leafScale = 1.0;
  };
  const Case cases[] = {
    {"one covariate", 400, 1},
    {"three covariates, few rows", 60, 3},
    {"six covariates", 400, 6},
    {"weights", 400, 2, ResponseFamily::gaussian, true},
    {"a wide prior", 200, 1, ResponseFamily::gaussian, false, 1e2},
    {"a vague prior", 200, 1, ResponseFamily::gaussian, false, 1e8},
    {"probit", 400, 1, ResponseFamily::probit},
    {"logistic", 400, 1, ResponseFamily::logistic, true}};
  constexpr size_t p = 6, numSamples = 12;
  const std::uint64_t savedRngState = rngState;
  for (const Case& c : cases) {
    const size_t n = c.numRows;
    std::vector<double> x(n * p), y(n), w(n), otherW(n), isActive(n);
    for (double& v : x) v = runif01();
    for (size_t i = 0; i < n; ++i) {
      y[i] = c.family == ResponseFamily::gaussian
               ? 3.0 * x[i] * x[n + i] + 0.3 * runif01()
               : (runif01() < 0.3 + 0.4 * x[i] ? 1.0 : 0.0);
      w[i] = std::floor(1.0 + 3.0 * runif01());
      otherW[i] = std::floor(1.0 + 3.0 * runif01());
      isActive[i] = runif01() < 0.7 ? 1.0 : 0.0;
    }
    const size_t columns[] = {0, 1, 2, 3, 4, 5};
    SamplerOptions options;
    options.numTrees = 5;
    options.leafCovariateColumns = columns;
    options.numLeafCovariates = c.numCovariates;
    options.nodeScale *= c.leafScale;
    const auto run = [&](bool holdsSums, std::vector<double>& fits) {
      ext_rng* rng =
        ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, 20261105u);
      {
        Sampler<LinearGaussianLeaf> sampler(
          x.data(), y.data(), n, p, c.weighted ? w.data() : nullptr, nullptr,
          c.family, 1.0, 3.0, 1.0, options, &rng);
        if (!holdsSums) TestPeer::holdNoSums(sampler.chain(0));
        fits.assign(3 * n * numSamples, 0.0);
        const auto runAt = [&](size_t part) {
          Results results;
          results.trainingFits = fits.data() + part * n * numSamples;
          sampler.run(3, numSamples, results);
        };
        runAt(0);
        if (c.weighted) {
          sampler.setWeights(otherW.data());
          runAt(1);
        }
        check(sampler.setActiveRows(isActive.data()), "the mask is taken");
        runAt(2);
        check((TestPeer::heldSumBytes(sampler.chain(0).leaf()) > 0) ==
                holdsSums,
              "a sampler holds its leaves' sums and its twin holds none");
      }
      ext_rng_destroy(rng);
    };
    std::vector<double> held, listed;
    run(true, held);
    run(false, listed);
    check(held == listed && held[0] != 0.0,
          (std::string("a linear leaf draws as a twin that holds no sums: ") +
           c.name)
            .c_str());
  }
  rngState = savedRngState;
  printf("ok: linear leaf held sums across draws\n");
}

// A cancel polled inside a multinomial glue draw stops the sweep ahead of
// that category's tree update. Each row carries 30000 trials, so with the
// first call the sweep's own, the second falls in category 0's draws and the
// fourth in category 1's: the categories before the stop keep this sweep's
// update and the rest are untouched. The chain runs on and its state
// restores.
static void testMultinomialRefreshInterrupt() {
  const size_t n = 6, K = 3;
  std::vector<double> x = {0.1, 0.5, 0.9, 0.3, 0.7, 0.2};
  std::vector<int> counts(n * K, 10000);
  std::vector<double> trials(n, 30000);
  MultinomialSpec spec;
  spec.numCategories = K;
  spec.counts = counts.data();
  spec.trials = trials.data();
  spec.forest.numTrees = 5;
  SamplerOptions options;
  options.numTrees = 5;
  auto fitsOf = [&](Sampler<ConstantGaussianLeaf>& sampler) {
    std::vector<double> fits(n * K);
    for (size_t k = 0; k < K; ++k)
      sampler.forestTotalFits(0, k, fits.data() + k * n);
    return fits;
  };
  for (int stopAt = 2; stopAt <= 4; stopAt += 2) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20261004u);
    Sampler<ConstantGaussianLeaf> sampler(x.data(), n, 1, options, spec, &rng);
    sampler.setGammaRowTestSettings(everyRowPolyaGamma);
    Results none;
    sampler.run(1, 0, none);
    std::vector<double> before = fitsOf(sampler);
    int calls = 0;
    std::function<bool()> cancel = [&]() { return ++calls >= stopAt; };
    bool stopped = sampler.chain(0).run(1, 0, none, nullptr, 0, &cancel);
    std::vector<double> after = fitsOf(sampler);
    size_t updated = stopAt == 2 ? 0 : 1;
    bool ok = stopped && calls == stopAt;
    for (size_t k = 0; k < K; ++k) {
      bool same = true;
      for (size_t i = 0; i < n; ++i)
        same = same && after[k * n + i] == before[k * n + i];
      ok = ok && same == (k >= updated);
    }
    check(ok, stopAt == 2 ? "multinomial glue cancel in category 0: no "
                            "category updated"
                          : "multinomial glue cancel in category 1: category 0 "
                            "updated, the rest untouched");
    sampler.run(1, 0, none);
    bool finite = true;
    for (double v : fitsOf(sampler)) finite = finite && std::isfinite(v);
    SamplerStateData state;
    sampler.getState(state);
    check(finite && sampler.setState(state, nullptr),
          "multinomial glue cancel: the chain runs on and its state restores");
    ext_rng_destroy(rng);
  }
  printf("ok: multinomial glue interrupt\n");
}

static void testMultiChain() {
  const size_t n = 300, numChains = 3, numSamples = 50;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  auto makeRngs = [](std::vector<ext_rng*>& rngs) {
    for (size_t c = 0; c < numChains; ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], 1000 + static_cast<uint_least32_t>(c));
    }
  };

  auto runSampler = [&](size_t numThreads, std::vector<double>& sigma,
                        std::vector<double>& fits) {
    std::vector<ext_rng*> rngs(numChains);
    makeRngs(rngs);

    SamplerOptions options;
    options.numTrees = 25;
    options.numChains = numChains;
    options.numThreads = numThreads;
    ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr, ResponseFamily::gaussian,
                           1.0, 3.0, 0.37804942330213542, options,
                           rngs.data());

    sigma.assign(numSamples * numChains, 0.0);
    fits.assign(n * numSamples * numChains, 0.0);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();
    sampler.run(100, numSamples, results);

    for (size_t c = numChains; c > 0; --c) ext_rng_destroy(rngs[c - 1]);
  };

  std::vector<double> sigmaSerial, fitsSerial, sigmaThreaded, fitsThreaded;
  runSampler(1, sigmaSerial, fitsSerial);
  runSampler(numChains, sigmaThreaded, fitsThreaded);

  // results depend only on the chain rngs, never on the thread count
  check(sigmaSerial == sigmaThreaded, "thread count does not change sigma");
  check(fitsSerial == fitsThreaded, "thread count does not change fits");

  bool sigmaSane = true;
  for (double s : sigmaSerial) sigmaSane &= std::isfinite(s) && s > 0.0;
  check(sigmaSane, "every chain draws finite positive sigma");

  // chains use distinct rngs, so their draws differ
  bool chainsIdentical = true;
  for (size_t s = 0; s < numSamples; ++s)
    chainsIdentical &= sigmaSerial[s] == sigmaSerial[s + numSamples];
  check(!chainsIdentical, "chains draw distinct samples");

  // every chain's posterior mean fit explains the signal
  for (size_t c = 0; c < numChains; ++c) {
    double sse = 0.0, sseMean = 0.0;
    double yMean = 0.0;
    for (size_t i = 0; i < n; ++i) yMean += y[i] / static_cast<double>(n);
    for (size_t i = 0; i < n; ++i) {
      double fitMean = 0.0;
      for (size_t s = 0; s < numSamples; ++s)
        fitMean += fitsSerial[i + (c * numSamples + s) * n] /
                   static_cast<double>(numSamples);
      sse += (fitMean - y[i]) * (fitMean - y[i]);
      sseMean += (yMean - y[i]) * (yMean - y[i]);
    }
    if (sse >= 0.5 * sseMean) {
      check(false, "multi-chain fit explains most signal");
      break;
    }
  }

  printf("ok: multi-chain run\n");
}

// Test-fit routing splits its rows across the thread budget above a size
// cutoff; routing draws no rng and each row owns its output slot, so the
// recorded test fits must be bitwise-identical at any thread count. nTest is
// well past the cutoff so numThreads = 8 engages every worker.
static void testTestFitThreadInvariance() {
  const size_t n = 300, nTest = 300000, numSamples = 8;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  std::uint_least32_t st = 20260707u;
  auto u01 = [&]() {
    st = st * 1664525u + 1013904223u;
    return static_cast<double>(st >> 8) * (1.0 / 16777216.0);
  };
  std::vector<double> xTest(nTest * 2);
  for (double& v : xTest) v = u01();

  auto runSampler = [&](size_t numThreads, std::vector<double>& testFits) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 2718);
    SamplerOptions options;
    options.numTrees = 25;
    options.numChains = 1;
    options.numThreads = numThreads;
    ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                           ResponseFamily::gaussian, 1.0, 3.0,
                           0.37804942330213542, options, &rng);
    sampler.setTestPredictors(xTest.data(), nTest);

    std::vector<double> sigma(numSamples);
    testFits.assign(nTest * numSamples, 0.0);
    Results results;
    results.sigma = sigma.data();
    results.testFits = testFits.data();
    sampler.run(50, numSamples, results);
    ext_rng_destroy(rng);
  };

  std::vector<double> serial, threaded2, threaded8;
  runSampler(1, serial);
  runSampler(2, threaded2);
  runSampler(8, threaded8);
  check(serial == threaded2, "2-thread test fits match serial bitwise");
  check(serial == threaded8, "8-thread test fits match serial bitwise");

  bool finite = true;
  for (double f : serial) finite &= std::isfinite(f);
  check(finite, "parallel test fits are finite");
  printf("ok: test-fit thread-count invariance\n");
}

// The replay fan-out's failure channel. A worker body that throws must not
// take the process down (an exception escaping a std::thread body is
// std::terminate) and must not be reported by raising through R either: R's
// longjmp would abandon this frame's worker buffers and whatever the caller
// built two frames up. It surfaces as a C++ exception naming the worker and
// carrying the body's own message, and every scope between the failure and the
// catch unwinds - which is the whole reason the engine reports it this way.
static void testPredictFanOutRethrowsWorkerFailure() {
  const size_t n = 120;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rng == NULL || ext_rng_setSeed(rng, 8812) != 0) {
    check(false, "fan-out failure: rng creation");
    return;
  }
  SamplerOptions options;
  options.numTrees = 10;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);

  // an owner in the frame BETWEEN the failure and the catch: its destructor is
  // the observable difference between an unwind and a longjmp
  struct Sentry {
    bool* destroyed;
    ~Sentry() { *destroyed = true; }
  };

  bool threw = false, unwound = false;
  std::string message;
  try {
    Sentry sentry{&unwound};
    sampler.fanOutPredictSlabs(
      4, 4, 65536, 1, {}, [](size_t slab, PredictScratch&) {
        if (slab == 3) throw std::runtime_error("slab refused");
      });
  } catch (const std::exception& error) {
    threw = true;
    message = error.what();
  }
  check(threw, "a worker failure leaves the fan-out as an exception");
  check(message.find("worker") == std::string::npos &&
          message.find("prediction failed") != std::string::npos &&
          message.find("slab refused") != std::string::npos,
        "the rethrow names no worker and carries the body's message");
  check(unwound, "the frames between the failure and the catch unwound");

  // and the inline arm propagates the body's own exception unchanged
  bool inlineThrew = false;
  std::string inlineMessage;
  try {
    sampler.fanOutPredictSlabs(1, 1, 1, 1, {}, [](size_t, PredictScratch&) {
      throw std::runtime_error("inline refused");
    });
  } catch (const std::exception& error) {
    inlineThrew = true;
    inlineMessage = error.what();
  }
  check(inlineThrew && inlineMessage == "inline refused",
        "a one-worker replay lets the body's own exception out");

  ext_rng_destroy(rng);
  printf("ok: predict fan-out worker failure\n");
}

/// Has the poll of a job on threads answer while a helper is at work, however
/// the threads are scheduled: in hold() a helper waits until the poll has
/// answered, and the caller, which would else do every body itself, until a
/// helper waits. Each does so for 10 seconds at most.
class PollInsideAJob {
public:
  void hold() {
    if (std::this_thread::get_id() != caller_) {
      held_.store(true);
      await(answered_);
    } else {
      await(held_);
    }
  }
  void answer() { answered_.store(true); }
  bool hasAnswered() const { return answered_.load(); }
  /// Has hold() wait for nothing, or from now on again.
  void setOpen(bool open) {
    held_.store(open);
    answered_.store(open);
  }

private:
  static void await(const std::atomic<bool>& flag) {
    const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (!flag.load() && std::chrono::steady_clock::now() < deadline)
      std::this_thread::sleep_for(std::chrono::milliseconds(1));
  }
  const std::thread::id caller_ = std::this_thread::get_id();
  std::atomic<bool> held_{false}, answered_{false};
};

// A replay that is told to stop: inline between two slabs, and on workers
// from the caller's thread, each worker stopping at its next slab.
static void testPredictFanOutInterrupt() {
  const size_t n = 120, numSlabs = 40;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 8813);
  SamplerOptions options;
  options.numTrees = 10;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  const std::thread::id caller = std::this_thread::get_id();
  for (size_t numThreads : {size_t(1), size_t(4)}) {
    int calls = 0;
    bool onCaller = true;
    PollInsideAJob job;
    std::atomic<size_t> replayed(0);
    const std::function<bool()> stopAtSecond = [&]() {
      onCaller = onCaller && std::this_thread::get_id() == caller;
      if (++calls < 2) return false;
      job.answer();
      return true;
    };
    bool stopped = false;
    try {
      // a slab of as many rows as go by between two polls
      sampler.fanOutPredictSlabs(
        numSlabs, numThreads, InterruptPoll::pollDraws, 1, stopAtSecond,
        [&](size_t, PredictScratch&) {
          if (numThreads > 1) job.hold();
          replayed.fetch_add(1);
        });
    } catch (const Interrupted& error) {
      stopped = std::strcmp(error.what(), "the prediction was interrupted") == 0;
    }
    const std::string where = numThreads == 1 ? "inline" : "on workers";
    check(stopped && calls == 2 && onCaller,
          ("a replay " + where + " stops at the poll that says so, asked on "
           "the caller's thread").c_str());
    check(numThreads == 1 ? replayed.load() == 1 : replayed.load() < numSlabs,
          ("a replay " + where + " that stops leaves slabs unread").c_str());
  }
  ext_rng_destroy(rng);
  printf("ok: predict fan-out interrupt\n");
}

/// A chain's generator that holds its first draw as PollInsideAJob does.
struct HeldUniforms {
  PollInsideAJob* job;
  std::uint_least32_t state;

  static double next(void* self) {
    HeldUniforms& held = *static_cast<HeldUniforms*>(self);
    held.job->hold();
    held.state = held.state * 1664525u + 1013904223u;
    return (held.state + 0.5) / 4294967296.0;
  }
};

// The poll takes the user's interrupt while the last body left, or the last tree
// of the last chain, is at work, so that nothing reads the flag again: what waits
// for it must still say that it was stopped.
static void testInterruptInLastBody() {
  PollInsideAJob job;
  std::atomic<bool> canceled(false);
  const std::function<bool()> stop = [&]() {
    job.answer();
    return true;
  };
  std::atomic<size_t> ended(0);
  WorkerPool pool(1);
  const bool stopped = runWorkers(
    pool, 2,
    [&](size_t, const std::function<bool()>&) {
      job.hold();
      ended.fetch_add(1);
    },
    canceled, stop, []() {});
  check(stopped && ended.load() == 2,
        "workers that end without reading the flag: the wait says it was set");

  const size_t n = 200, numChains = 2;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  job.setOpen(true);  // held from the grow on, not while it is made
  HeldUniforms held[numChains];
  std::vector<ext_rng*> rngs;
  for (size_t c = 0; c < numChains; ++c) {
    held[c] = {&job, 77u + static_cast<std::uint_least32_t>(c)};
    ext_rng_userFunction uniform;
    uniform.f.stateful = &HeldUniforms::next;
    uniform.state = &held[c];
    rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uniform));
  }
  SamplerOptions options;
  options.numTrees = 1;
  options.numChains = options.numThreads = numChains;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, rngs.data());
  job.setOpen(false);
  std::string message;
  try {
    sampler.growFromRoot(1, stop);
  } catch (const Interrupted& error) {
    message = error.what();
  }
  check(message == "the warm start was interrupted",
        "a grow whose every chain is on its last tree: the interrupt is raised");
  check(job.hasAnswered() && totalsAreTheTrees(sampler, 1e-9),
        "a grow stopped at its last trees: the chains are whole");
  Results none;
  sampler.run(1, 0, none);
  check(totalsAreTheTrees(sampler, 1e-9),
        "a grow stopped at its last trees: the sampler runs on");
  for (size_t c = numChains; c > 0; --c) ext_rng_destroy(rngs[c - 1]);
  printf("ok: interrupt in the last body\n");
}

// A body on the caller's thread that asks whether to stop has the poll and the
// caller's own work done there, while the other, on a helper, is told of the
// answer.
static void testCallerPollsInItsBody() {
  const std::thread::id caller = std::this_thread::get_id();
  std::atomic<bool> canceled(false);
  bool onCaller = true;
  int numPolls = 0, numWorks = 0;
  const std::function<bool()> stopAtSecond = [&]() {
    onCaller = onCaller && std::this_thread::get_id() == caller;
    return ++numPolls == 2;
  };
  std::atomic<size_t> numBegun(0), numTold(0);
  WorkerPool pool(1);
  const bool stopped = runWorkers(
    pool, 2,
    [&](size_t, const std::function<bool()>& stop) {
      ++numBegun;
      const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(10);
      while ((numBegun.load() < 2 || !stop()) &&
             std::chrono::steady_clock::now() < deadline)
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
      if (stop()) ++numTold;
    },
    canceled, stopAtSecond, [&]() { ++numWorks; });
  check(stopped && numTold.load() == 2 && onCaller && numPolls == 2 &&
          numWorks >= 3,
        "a caller at work on a body of its own polls there, and stops both");
}

// A body on a helper that asks whether to stop, for longer than goes by between
// two polls, neither polls nor does the caller's own work, both of which may
// call what only the caller's thread can.
static void testHelperNeverPolls() {
  const std::thread::id caller = std::this_thread::get_id();
  std::atomic<bool> canceled(false), helperDone(false);
  std::atomic<int> numByHelper(0), numAsked(0);
  const auto countByHelper = [&]() {
    if (std::this_thread::get_id() != caller) ++numByHelper;
    return false;
  };
  const auto within = [](std::chrono::milliseconds wait) {
    return [end = std::chrono::steady_clock::now() + wait]() {
      return std::chrono::steady_clock::now() < end;
    };
  };
  WorkerPool pool(1);
  static_cast<void>(runWorkers(
    pool, 2,
    [&](size_t, const std::function<bool()>& stop) {
      if (std::this_thread::get_id() == caller) {
        for (auto waits = within(std::chrono::seconds(10));
             !helperDone.load() && waits();)
          std::this_thread::yield();
      } else {
        for (auto asks = within(5 * hostPollInterval / 2); asks(); ++numAsked)
          static_cast<void>(stop());
        helperDone.store(true);
      }
    },
    canceled, countByHelper, countByHelper));
  check(numAsked.load() > 0 && numByHelper.load() == 0,
        "a helper that asks whether to stop leaves the poll to the caller");
}

/// Has each body of a job run on a thread of its own, waiting for the others to
/// begin, 10 seconds at most, and counts the jobs each thread has helped with.
/// The count is the thread's own: a thread's id may be used again.
class ThreadsAtAJob {
public:
  explicit ThreadsAtAJob(size_t numBodies) : numHelped_(numBodies, -1) {}
  /// What body \p w does.
  void meet(size_t w) {
    static thread_local int numByThread = 0;
    numHelped_[w] = std::this_thread::get_id() == caller_ ? 0 : ++numByThread;
    ++numBegun_;
    const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (numBegun_.load() < numHelped_.size() &&
           std::chrono::steady_clock::now() < deadline)
      std::this_thread::yield();
  }
  /// Whether the job just done had a body on the caller's thread and each other
  /// on one that has now helped with \p times jobs. Ready for the next job.
  bool eachHelped(int times) {
    std::sort(numHelped_.begin(), numHelped_.end());
    const bool each =
      numHelped_.front() == 0 &&
      std::count(numHelped_.begin() + 1, numHelped_.end(), times) ==
        static_cast<std::ptrdiff_t>(numHelped_.size() - 1);
    numBegun_.store(0);
    return each;
  }

private:
  const std::thread::id caller_ = std::this_thread::get_id();
  std::vector<int> numHelped_;  ///< By body, 0 on the caller's thread.
  std::atomic<size_t> numBegun_{0};
};

// The chains of a sampler with a thread for each run on threads that it keeps,
// and one of them on the caller's: one run's are the next one's, and a
// prediction's that wants no more, until it is told to let them go.
static void testChainThreadsAreKept() {
  const size_t n = 200, numChains = 3;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::vector<ext_rng*> rngs;
  for (size_t c = 0; c < numChains; ++c) {
    rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
    ext_rng_setSeed(rngs[c], 77u + static_cast<std::uint_least32_t>(c));
  }
  SamplerOptions options;
  options.numTrees = 5;
  options.numChains = options.numThreads = numChains;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, rngs.data());
  ThreadsAtAJob chains(numChains);
  auto countChains = [&](ChainView&, size_t c, size_t, bool) {
    chains.meet(c);
    return false;
  };
  Results none;
  auto bothHaveRun = [&](int times) {
    sampler.run(0, 1, none, {}, sweepHookOf(countChains));
    return chains.eachHelped(times);
  };
  const bool kept = bothHaveRun(1) && bothHaveRun(2);
  sampler.growFromRoot(1);
  check(kept && bothHaveRun(3),
        "chains on threads: three runs, a grow between them, have the same two "
        "and the caller's");
  check(sampler.releaseThreads() == 2 && sampler.releaseThreads() == 0,
        "chains on threads: a sampler told to lets its threads go");
  check(bothHaveRun(1) && sampler.releaseThreads() == 2,
        "chains on threads: a run after that has two others");
  sampler.run(0, 1, none);
  sampler.setNumThreads(1);
  check(sampler.releaseThreads() == 0,
        "chains on threads: fewer threads asked for lets those kept go");

  // a prediction by three threads, or by two, that leaves the sampler those it
  // had
  ThreadsAtAJob three(3), two(2);
  auto predictOn = [&](ThreadsAtAJob& threads, size_t numThreads) {
    sampler.fanOutPredictSlabs(
      numThreads, numThreads, 1u << 17, 1, {},
      [&](size_t slab, PredictScratch&) { threads.meet(slab); });
  };
  for (int time = 1; time <= 2; ++time) {
    predictOn(three, 3);
    check(three.eachHelped(1) && sampler.releaseThreads() == 0,
          "predictions: where none are kept each starts its own and ends them");
  }
  sampler.setNumThreads(numChains);
  const bool ran = bothHaveRun(1);
  predictOn(three, 3);
  check(ran && three.eachHelped(2),
        "predictions: one has the threads that a run left");
  predictOn(two, 2);
  check(two.eachHelped(3) && sampler.releaseThreads() == 2,
        "predictions: one that wants fewer has one of them and ends none");
  sampler.setNumThreads(2);
  sampler.run(0, 1, none);
  predictOn(three, 3);
  check(three.eachHelped(1) && sampler.releaseThreads() == 1,
        "predictions: one that wants more starts its own and leaves those kept");
  for (size_t c = numChains; c > 0; --c) ext_rng_destroy(rngs[c - 1]);
  printf("ok: a sampler keeps its chains' threads, and predictions borrow them\n");
}

// A body that fails has the other told to stop, and its failure is the one the
// caller hears of, though the other fails in its turn.
static void testFailureStopsTheOthers() {
  std::atomic<bool> canceled(false);
  WorkerPool pool(1);
  std::string message;
  bool told = false;
  try {
    static_cast<void>(runWorkers(
      pool, 2,
      [&](size_t w, const std::function<bool()>& stop) {
        if (w == 0) throw std::runtime_error("first");
        const auto deadline =
          std::chrono::steady_clock::now() + std::chrono::seconds(10);
        while (!(told = stop()) && std::chrono::steady_clock::now() < deadline)
          std::this_thread::yield();
        throw std::runtime_error("second");
      },
      canceled, {}, []() {}));
  } catch (const std::runtime_error& error) {
    message = error.what();
  }
  check(told, "workers that fail: one's failure stops the others");
  check(message == "first", "workers that fail: the first failure is raised");
}

// The prior draws and the grow from the root told to stop part way. Two
// chains of enough trees that the poll falls due inside the first: that chain
// is drawn in part, a serial call leaves the second as it was, and both are
// valid to read, to install and to run from. Asked and never told to stop, a
// call draws what it does unasked, its generators' states included.
static void testPriorDrawInterrupt() {
  const size_t n = 800, p = 2, numChains = 2;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  struct Step {
    const char* name;
    void (*call)(ConstantLeafSampler&, size_t numSweeps,
                 const std::function<bool()>&);
  };
  const Step steps[] = {
    {"tree draw from the prior",
     [](ConstantLeafSampler& s, size_t, const std::function<bool()>& poll) {
       s.sampleTreesFromPrior(poll);
     }},
    {"leaf draw from the prior",
     [](ConstantLeafSampler& s, size_t, const std::function<bool()>& poll) {
       s.sampleNodeParametersFromPrior(poll);
     }},
    {"variance forest draw from the prior",
     [](ConstantLeafSampler& s, size_t, const std::function<bool()>& poll) {
       s.sampleVarianceForestFromPrior(poll);
     }},
    {"grow from the root",
     [](ConstantLeafSampler& s, size_t numSweeps,
        const std::function<bool()>& poll) {
       s.growFromRoot(numSweeps, poll);
     }}};
  for (size_t numThreads : {size_t(1), numChains})
    for (const Step& step : steps) {
      std::vector<ext_rng*> rngs;
      auto make = [&]() {
        SamplerOptions options;
        options.numTrees = 150;
        options.numVarianceTrees = 150;
        options.numChains = numChains;
        options.numThreads = numThreads;
        const size_t first = rngs.size();
        for (size_t c = 0; c < numChains; ++c) {
          rngs.push_back(
            ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
          ext_rng_setSeed(rngs.back(),
                          5100 + static_cast<uint_least32_t>(c));
        }
        auto sampler = std::make_unique<ConstantLeafSampler>(
          x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
          1.0, 3.0, 0.37804942330213542, options, rngs.data() + first);
        Results none;
        sampler->run(3, 0, none);
        return sampler;
      };
      const std::string name =
        std::string(step.name) + (numThreads == 1 ? "" : ", two threads");
      auto unasked = make(), asked = make(), told = make();
      SamplerStateData before, after, expected;
      told->getState(before);
      step.call(*unasked, 2, {});
      step.call(*asked, 2, []() { return false; });
      unasked->getState(expected);
      asked->getState(after);
      check(statesIdentical(after, expected),
            (name + ": a poll that never stops it moves nothing").c_str());

      // the first poll of a draw from the prior is due inside the first chain,
      // and so is a serial grow's, made of enough sweeps to outlast the 0.1
      // seconds before it; both chains of a threaded one are then under way
      bool stopped = false;
      try {
        step.call(*told, 2000, []() { return true; });
      } catch (const Interrupted&) {
        stopped = true;
      }
      told->getState(after);
      const bool serial =
        numThreads == 1 || std::strcmp(step.name, "grow from the root") != 0;
      check(stopped, (name + ": the poll stops it").c_str());
      if (serial) {
        check(!sameFlatTrees(before.chains[0].forests[0].trees,
                             after.chains[0].forests[0].trees) ||
                !sameFlatTrees(before.chains[0].varianceTrees,
                               after.chains[0].varianceTrees),
              (name + ": the chain it stopped in is drawn in part").c_str());
        check(sameFlatTrees(before.chains[1].forests[0].trees,
                            after.chains[1].forests[0].trees) &&
                sameFlatTrees(before.chains[1].varianceTrees,
                              after.chains[1].varianceTrees),
              (name + ": the chain after it is as it was").c_str());
      }
      bool valid = totalsAreTheTrees(*told, 1e-9);
      for (size_t c = 0; c < numChains; ++c)
        valid = valid && TestPeer::leafTablesCoverTrees(told->chain(c)) &&
                TestPeer::everyLeafHoldsARow(told->chain(c)) &&
                TestPeer::treesRouteTheirRows(told->chain(c));
      check(valid, (name + ": what it leaves is each chain's own").c_str());
      check(make()->setState(after, nullptr),
            (name + ": the state it leaves installs").c_str());
      Results none;
      told->run(1, 0, none);
      check(totalsAreTheTrees(*told, 1e-9),
            (name + ": the sampler runs on").c_str());
      for (size_t c = rngs.size(); c > 0; --c) ext_rng_destroy(rngs[c - 1]);
    }
  printf("ok: prior draw and grow interrupt\n");
}

// The saved-tree replay's fan-out: the thread argument's effect on the
// partition, and the partition's effect on the answer (none).
static void testPredictThreadPartition() {
  // enough draws that a worker holds several, and that some counts below end a
  // worker's share with a part of a block, inside a chain; and enough rows that
  // the 1000 trees of the 50 draws are worth a thread a draw
  const size_t n = 200, nTest = 3300, numChains = 2, numSamples = 25;
  const size_t numSlabs = numChains * numSamples;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::vector<double> xTest(nTest * 2);
  std::uint_least32_t st = 20260824u;
  for (double& v : xTest) {
    st = st * 1664525u + 1013904223u;
    v = static_cast<double>(st >> 8) * (1.0 / 16777216.0);
  }

  std::vector<ext_rng*> rngs(numChains);
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 4400 + static_cast<uint_least32_t>(c));
  }
  SamplerOptions options;
  options.numTrees = 20;
  options.numChains = numChains;
  options.numThreads = 1;
  options.keepTrees = true;
  options.numSamplesToStore = numSamples;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, rngs.data());
  Results results;
  sampler.run(30, numSamples, results);

  const double sentinel = -9876.5;
  std::vector<double> serial(nTest * numSlabs, sentinel);
  sampler.predict(xTest.data(), nTest, 1, serial.data());
  bool serialWritten = true;
  for (double value : serial) serialWritten &= value != sentinel;
  check(serialWritten && predictPartition().numWorkers == 1,
        "a one-worker replay writes every slab");

  // 3 and 7 divide neither the slab count nor each other, so an
  // even-division assumption in the partition shows up as a gap
  const size_t counts[] = {1, 2, 3, 7, 64};
  bool identical = true, resolvedRight = true, mapRight = true,
       written = true, turned = true;
  for (size_t requested : counts) {
    std::vector<double> threaded(nTest * numSlabs, sentinel);
    sampler.predict(xTest.data(), nTest, requested, threaded.data());
    identical &= threaded == serial;
    for (double value : threaded) written &= value != sentinel;

    size_t expectedWorkers = requested < numSlabs ? requested : numSlabs;
    resolvedRight &= predictPartition().resolvedThreads == requested;
    resolvedRight &= predictPartition().numWorkers == expectedWorkers;

    // the map must be a contiguous block partition covering every slab: non-
    // decreasing, starting at worker 0, ending at the last worker, with block
    // sizes differing by at most one
    const std::vector<size_t>& map = predictPartition().workerForSlab;
    mapRight &= map.size() == numSlabs;
    if (map.size() != numSlabs) continue;
    std::vector<size_t> owned(expectedWorkers, 0);
    for (size_t slab = 0; slab < numSlabs; ++slab) {
      mapRight &= map[slab] < expectedWorkers;
      if (slab > 0) mapRight &= map[slab] >= map[slab - 1];
      if (map[slab] < expectedWorkers) ++owned[map[slab]];
    }
    size_t smallest = numSlabs, largest = 0;
    for (size_t count : owned) {
      if (count < smallest) smallest = count;
      if (count > largest) largest = count;
    }
    mapRight &= smallest > 0 && largest - smallest <= 1;
    mapRight &= map[0] == 0 && map[numSlabs - 1] == expectedWorkers - 1;

    // the same draws with each row's side by side, the chains merged or not
    const PredictorSource source = densePredictorSource(xTest.data(), nTest, 2);
    for (DrawLayout layout : {DrawLayout::byValue, DrawLayout::byValueMerged}) {
      sampler.predict(source, nTest, nullptr, false, requested, {}, layout,
                      threaded.data());
      for (size_t c = 0; c < numChains; ++c)
        for (size_t s = 0; s < numSamples; ++s)
          for (size_t i = 0; i < nTest; ++i)
            turned &= threaded[i * numSlabs +
                               (layout == DrawLayout::byValue
                                  ? s * numChains + c
                                  : c * numSamples + s)] ==
              serial[(c * numSamples + s) * nTest + i];
    }
  }
  check(turned, "a prediction by value holds the draws of one by draw");
  check(identical && written,
        "the replay is bitwise identical at every worker count");
  check(resolvedRight, "the requested count resolves to that many workers");
  check(mapRight, "every slab is owned by exactly one worker, in blocks");

  // 0 means the sampler's own count
  sampler.setNumThreads(5);
  std::vector<double> viaSampler(nTest * numSlabs, sentinel);
  sampler.predict(xTest.data(), nTest, 0, viaSampler.data());
  check(predictPartition().resolvedThreads == 5 && viaSampler == serial,
        "a zero argument takes the sampler's own count");

  // a sampler whose own count was stored as 0 must still write its output:
  // the floor is what keeps the worker count off zero
  sampler.setNumThreads(0);
  std::vector<double> viaZero(nTest * numSlabs, sentinel);
  sampler.predict(xTest.data(), nTest, 0, viaZero.data());
  check(predictPartition().resolvedThreads == 1 &&
          predictPartition().numWorkers == 1 && viaZero == serial,
        "a sampler count of zero floors to one worker, not to none");

  // the first rows alone, either side of each number of them at which 1000
  // trees are worth another thread
  const struct { size_t numRows, worth; } steps[] = {
    {99, 1}, {100, 2}, {164, 2}, {165, 3}, {230, 3}, {231, 4}};
  for (const auto& step : steps) {
    std::vector<double> x(step.numRows * 2), fits(step.numRows * numSlabs);
    for (size_t j = 0; j < 2; ++j)
      std::copy_n(xTest.data() + j * nTest, step.numRows,
                  x.data() + j * step.numRows);
    for (size_t requested = 1; requested <= 5; ++requested) {
      std::fill(fits.begin(), fits.end(), sentinel);
      sampler.predict(x.data(), step.numRows, requested, fits.data());
      bool same = true;
      for (size_t s = 0; s < numSlabs; ++s)
        same &= std::equal(fits.data() + s * step.numRows,
                           fits.data() + (s + 1) * step.numRows,
                           serial.data() + s * nTest);
      check(same &&
              predictPartition().numWorkers == std::min(requested, step.worth),
            ("a replay of " + std::to_string(step.numRows) + " rows asked for " +
             std::to_string(requested) + " threads takes those it is worth")
              .c_str());
    }
  }

  for (size_t c = numChains; c > 0; --c) ext_rng_destroy(rngs[c - 1]);
  printf("ok: predict thread partition (%lu slabs)\n",
         static_cast<unsigned long>(numSlabs));
}

static void testSetData(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  double sigmaBefore = sampler.sigma(0);
  std::vector<double> treeFitsBefore(TestPeer::treeFits(sampler.chain(0)));
  std::vector<xint_t> codesBefore(storageDigest(sampler.data()));

  // identity replacement: same values in new buffers; the rebuilt cuts equal
  // the old ones, every split remaps onto itself, and fits are recovered
  // exactly
  std::vector<double> xCopy(x), yCopy(y);
  check(sampler.setData(xCopy.data(), yCopy.data(), n, nullptr, nullptr,
                        nullptr, 0),
        "setData ingests the replacement");
  check(storageDigest(sampler.data()) == codesBefore,
        "identity setData preserves codes");
  check(TestPeer::treeFits(sampler.chain(0)) == treeFitsBefore,
        "identity setData preserves fits");
  check(sampler.sigma(0) == sigmaBefore, "identity setData preserves sigma");

  // a linear response transform doubles the data range and so halves the
  // internal sigma; on the original scale it must not move
  std::vector<double> yScaled(n);
  for (size_t i = 0; i < n; ++i) yScaled[i] = 2.0 * y[i] + 3.0;
  check(sampler.setData(xCopy.data(), yScaled.data(), n, nullptr, nullptr,
                        nullptr, 0),
        "setData ingests the replacement");
  checkNear(sampler.sigma(0), sigmaBefore, 1e-12 * sigmaBefore,
            "setData preserves sigma on the original scale");

  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "setData leaves no empty leaves");

  std::vector<double> sigmaDraws(5);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after setData");

  printf("ok: setData\n");
}

static void testSetResponseScaleLock(ext_rng* rng) {
  // setResponse defaults to locking the creation-time transform; updateScale
  // re-anchors it like setData does, holding sigma on the original scale
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  // a linear transform doubling the range: the re-anchored path must double
  // the transform width and halve the internal sigma, the locked path neither
  std::vector<double> yScaled(n);
  for (size_t i = 0; i < n; ++i) yScaled[i] = 2.0 * y[i] + 3.0;

  std::unique_ptr<ConstantLeafSampler> lockedPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& locked(*lockedPtr);
  SamplerStateData before;
  locked.getState(before);
  double widthBefore = before.chains[0].fitMax - before.chains[0].fitMin;
  double sigmaInternalBefore = before.chains[0].sigma;

  locked.setResponse(yScaled.data(), false);
  SamplerStateData afterLocked;
  locked.getState(afterLocked);
  checkNear(afterLocked.chains[0].fitMax - afterLocked.chains[0].fitMin,
            widthBefore, 1e-12, "locked setResponse keeps the transform");
  checkNear(afterLocked.chains[0].sigma, sigmaInternalBefore, 1e-12,
            "locked setResponse keeps internal sigma");

  std::unique_ptr<ConstantLeafSampler> scaledPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& scaled(*scaledPtr);
  SamplerStateData beforeScaled;
  scaled.getState(beforeScaled);
  double widthBeforeScaled =
    beforeScaled.chains[0].fitMax - beforeScaled.chains[0].fitMin;
  double sigmaOriginalBeforeScaled = scaled.sigma(0);
  scaled.setResponse(yScaled.data(), true);
  SamplerStateData afterScaled;
  scaled.getState(afterScaled);
  checkNear(afterScaled.chains[0].fitMax - afterScaled.chains[0].fitMin,
            2.0 * widthBeforeScaled, 1e-12 * widthBeforeScaled,
            "re-anchored setResponse doubles the transform");
  checkNear(scaled.sigma(0), sigmaOriginalBeforeScaled,
            1e-12 * sigmaOriginalBeforeScaled,
            "re-anchored setResponse preserves sigma on the original scale");

  printf("ok: setResponse scale lock\n");
}

static void testSetDataResize(ext_rng* rng) {
  const size_t n = 200, n2 = 320, nTest = 50, nTest2 = 30;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  std::vector<double> xTest(nTest * 2);
  for (double& v : xTest) v = runif01();
  sampler.setTestPredictors(xTest.data(), nTest);

  // replace everything at once: more observations, a smaller test set, and a
  // shifted predictor range so cut points genuinely move
  std::vector<double> x2, y2;
  makeMutationData(x2, y2, n2);
  for (double& v : x2) v = 2.0 * v + 1.0;
  std::vector<double> xTest2(nTest2 * 2);
  for (double& v : xTest2) v = 2.0 * runif01() + 1.0;

  check(sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr,
                        xTest2.data(), nTest2),
        "setData ingests the replacement");
  check(sampler.numObservations() == n2, "setData resizes observations");
  check(sampler.numTestObservations() == nTest2, "setData resizes test set");

  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "resized setData leaves no empty leaves");

  bool fitIdentity = true;
  std::vector<double> totals = forestTotals(sampler, 0);
  for (size_t i = 0; i < n2 && fitIdentity; i += 41) {
    double total = 0.0;
    for (size_t t = 0; t < 25; ++t)
      total += TestPeer::treeFits(sampler.chain(0))[t * n2 + i];
    fitIdentity = std::fabs(total - totals[i]) < 1e-10;
  }
  check(fitIdentity, "resized setData keeps the fit identity");

  std::vector<double> sigmaDraws(5), testFits(nTest2 * 5);
  Results results;
  results.sigma = sigmaDraws.data();
  results.testFits = testFits.data();
  sampler.run(0, 5, results);
  bool finite = true;
  for (double s : sigmaDraws) finite &= std::isfinite(s) && s > 0.0;
  for (double f : testFits) finite &= std::isfinite(f);
  check(finite, "sampler runs after resized setData");

  // dropping the test set entirely
  check(sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr, 0),
        "setData ingests the replacement");
  check(sampler.numTestObservations() == 0, "setData clears the test set");

  printf("ok: setData resize\n");
}

// E1 (docs/plans/variance-forest-mutation-routing.md, slice S4): a variance
// forest pins eight n-sized allocations at the creation count, so a
// replacement data set of a different length used to overrun them. setData
// itself returned cleanly and the fault landed on the FOLLOWING run, which
// segfaulted in 4 tries out of 5 and reported a non-finite variance in the
// fifth - which is why this probe belongs in the ASAN leg, where the
// out-of-bounds write is seen on the try that would have survived.
static void testSetDataVarianceForestResize(ext_rng* rng) {
  const size_t n = 200, nGrown = 5000;
  std::vector<double> x, y, xGrown, yGrown;
  makeMutationData(x, y, n);
  makeMutationData(xGrown, yGrown, nGrown);
  SamplerOptions options;
  options.numTrees = 25;
  options.numVarianceTrees = 10;
  ConstantLeafSampler sampler(x.data(), y.data(), n, size_t(2), nullptr,
                              nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(50, 0, empty);

  auto runAndCheck = [&](size_t count, const char* label) {
    std::vector<double> varianceDraws(count * 5);
    Results results;
    results.varianceFits = varianceDraws.data();
    sampler.run(0, 5, results);
    bool finite = true;
    for (double v : varianceDraws) finite &= std::isfinite(v) && v > 0.0;
    check(finite, label);
  };
  check(sampler.setData(xGrown.data(), yGrown.data(), nGrown, nullptr, nullptr,
                  nullptr, 0),
        "setData ingests the replacement");
  check(sampler.numObservations() == nGrown,
        "setData grows a heteroscedastic sampler");
  runAndCheck(nGrown, "s^2 stays finite and positive after setData grows n");
  check(sampler.setData(x.data(), y.data(), n, nullptr, nullptr, nullptr, 0),
        "setData ingests the replacement");
  check(sampler.numObservations() == n,
        "setData shrinks a heteroscedastic sampler");
  runAndCheck(n, "s^2 stays finite and positive after setData shrinks n");

  printf("ok: setData resize under a variance forest\n");
}

static void testSetDataQuantileShrink(ext_rng* rng) {
  const size_t n = 200;
  // 10 discrete levels induce 9 quantile cuts
  std::vector<double> x(n * 2), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 10);
    x[i + n] = runif01();
    y[i] = 0.5 * x[i] + 2.0 * x[i + n] + 0.2 * (runif01() - 0.5);
  }

  SamplerOptions options;
  options.numTrees = 25;
  options.useQuantiles = true;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr, ResponseFamily::gaussian,
                         1.0, 3.0, 0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(100, 0, empty);
  check(sampler.data().numCuts[0] == 9, "quantile sampler starts with 9 cuts");

  // a coarser column is refused by updatePredictor but legal here: the cut
  // count shrinks and out-of-range splits remap or collapse
  std::vector<double> x2(x);
  for (size_t i = 0; i < n; ++i) x2[i] = static_cast<double>(i % 4);
  check(sampler.setData(x2.data(), y.data(), n, nullptr, nullptr, nullptr, 0),
        "setData ingests the replacement");
  check(sampler.data().numCuts[0] == 3, "setData shrinks quantile cut counts");

  bool occupied = true, codesInRange = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  for (size_t i = 0; i < n; ++i)
    codesInRange &= sampler.data().codeAt(0, i) <= 3;
  check(occupied, "quantile shrink leaves no empty leaves");
  check(codesInRange, "quantile shrink re-quantizes codes");

  std::vector<double> sigmaDraws(5);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after quantile shrink");

  printf("ok: setData quantile shrink\n");
}

static void testSetDataProbit(ext_rng* rng) {
  const size_t n = 200, n2 = 150;
  std::vector<double> x, yContinuous;
  makeMutationData(x, yContinuous, n);
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i) y[i] = yContinuous[i] > 0.0 ? 1.0 : 0.0;

  SamplerOptions options;
  options.numTrees = 25;
  options.nodeScale = 3.0;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr, ResponseFamily::probit,
                         1.0, 3.0, 0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(50, 0, empty);

  std::vector<double> x2, y2Continuous;
  makeMutationData(x2, y2Continuous, n2);
  std::vector<double> y2(n2);
  for (size_t i = 0; i < n2; ++i) y2[i] = y2Continuous[i] > 0.0 ? 1.0 : 0.0;

  check(sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr, 0),
        "setData ingests the replacement");
  check(sampler.numObservations() == n2, "probit setData resizes");

  // latents cold-initialize to 2 y - 1
  bool latentsMatch = true;
  for (size_t i = 0; i < n2; ++i)
    latentsMatch &= sampler.latents(0)[i] == 2.0 * y2[i] - 1.0;
  check(latentsMatch, "probit setData cold-initializes latents");

  Results results;
  sampler.run(0, 5, results);
  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "probit sampler runs after setData");

  printf("ok: setData probit\n");
}

static void testMultiChainSetData() {
  const size_t n = 200, n2 = 260, numChains = 2;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  std::vector<ext_rng*> rngs(numChains);
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 3000 + static_cast<uint_least32_t>(c));
  }

  SamplerOptions options;
  options.numTrees = 25;
  options.numChains = numChains;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr, ResponseFamily::gaussian,
                         1.0, 3.0, 0.37804942330213542, options, rngs.data());
  Results empty;
  sampler.run(100, 0, empty);

  std::vector<double> x2, y2;
  makeMutationData(x2, y2, n2);
  check(sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr, 0),
        "setData ingests the replacement");

  bool occupied = true;
  for (size_t c = 0; c < numChains; ++c)
    for (size_t t = 0; t < 25; ++t)
      occupied &= sampler.chain(c).tree(t).bottomNodesAreOccupied();
  check(occupied, "multi-chain setData leaves every chain valid");

  std::vector<double> sigmaDraws(5 * numChains);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "multi-chain sampler runs after setData");

  for (size_t c = numChains; c > 0; --c) ext_rng_destroy(rngs[c - 1]);

  printf("ok: multi-chain setData\n");
}

static void testEndToEndCategorical(ext_rng* rng) {
  const size_t n = 400;
  // column 0: 4 categories with distinct means that are NOT ordered in
  // category-code order, so ordinal splits could not represent them
  // cheaply; column 1: continuous noise dimension
  std::vector<double> x(n * 2), y(n);
  const double categoryMeans[] = {2.0, -1.0, 3.0, 0.0};
  for (size_t i = 0; i < n; ++i) {
    size_t category = i % 4;
    x[i] = static_cast<double>(category);
    x[i + n] = runif01();
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) *
                    std::cos(6.283185307179586 * u2);
    y[i] = categoryMeans[category] + 0.3 * normal;
  }

  SamplerOptions options;
  options.numTrees = 50;
  options.predictors.columnTypes = nullptr;  // set via ctor path below
  ColumnKind types[] = {ColumnKind::categorical, ColumnKind::numeric};
  options.predictors.columnTypes = types;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);

  const size_t numBurnIn = 150, numSamples = 200;
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(numBurnIn, numSamples, results);

  bool meansRecovered = true;
  for (size_t category = 0; category < 4; ++category) {
    double sum = 0.0;
    size_t count = 0;
    for (size_t s = 0; s < numSamples; ++s)
      for (size_t i = category; i < n; i += 4) {
        sum += trainingFits[i + s * n];
        ++count;
      }
    meansRecovered &=
      std::fabs(sum / static_cast<double>(count) - categoryMeans[category]) < 0.2;
  }
  check(meansRecovered, "categorical splits recover category means");

  printf("ok: end-to-end categorical\n");
}

static void testWideCategorical(ext_rng* rng) {
  // an inline categorical column whose masks reach high bit positions (past
  // 31, past the old 53-category double-encoding boundary); the mask rides
  // the flattened node directly
  const size_t K = 53;
  const size_t n = 8 * K;
  std::vector<double> x(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    size_t category = i % K;
    x[i] = static_cast<double>(category);
    y[i] = (category >= 27 ? 2.0 : 0.0) + 0.3 * (runif01() - 0.5);
  }

  ColumnKind types[] = {ColumnKind::categorical};
  ColumnStore store;
  built(store.build(x.data(), n, 1, 10, false, types));
  check(store.categoryCounts[0] == K,
        "wide categorical column counts its categories");
  check(store.categoricalValueIsValid(0, 52.0) &&
          !store.categoricalValueIsValid(0, 53.0),
        "wide categorical value validity");

  // partition and reachability with direction bits past 31
  std::vector<index_t> indices(n);
  RowedTree tree;
  tree.initialize(n);
  Rule rule;
  rule.variableIndex = 0;
  rule.setCategoryDirections((1ull << 1) | (1ull << 40) | (1ull << 52));
  tree.birth(store, 0, rule, y.data(), nullptr);
  const Node& left(tree.at(tree.at(0).leftChild));
  const Node& right(tree.at(tree.at(0).leftChild + 1));
  check(right.numObservations == 8 * 3 &&
          left.numObservations == n - 8 * 3,
        "wide mask partitions by high bits");
  bool sidesMatch = true;
  for (index_t i : tree.rowsUnder(tree.at(0).leftChild + 1)) {
    size_t category = i % K;
    sidesMatch &= category == 1 || category == 40 || category == 52;
  }
  check(sidesMatch, "right side holds only right-bound categories");
  check(tree.reachableCategories(store, 0, 0) == (1ull << K) - 1ull,
        "root reaches all 53 categories");
  check(tree.reachableCategories(store, tree.at(0).leftChild + 1, 0) ==
          rule.categoryDirections(),
        "right child reaches the mask's categories");

  // equals must compare the full mask width (the swap move's same-rule
  // test); ordinal rules zero the high word at construction
  Rule wideA, wideB;
  wideA.variableIndex = wideB.variableIndex = 0;
  wideA.setCategoryDirections(1ull | (1ull << 40));
  wideB.setCategoryDirections(1ull);
  check(!wideA.equals(wideB), "equals sees high mask bits");
  Rule ordinalA, ordinalB;
  ordinalA.variableIndex = ordinalB.variableIndex = 1;
  ordinalA.setSplitIndex(5);
  ordinalB.setSplitIndex(5);
  check(ordinalA.equals(ordinalB), "fresh ordinal rules compare equal");

  // each pattern bit is marginally exactly 1/2 under the uniform prior on
  // nonempty assignments; guards against draw schemes that pin low bits
  // for wide masks
  RowedTree drawTree;
  drawTree.initialize(n);
  CGMTreePrior prior;
  const int numDraws = 20000;
  std::vector<int> bitCounts(K, 0);
  for (int d = 0; d < numDraws; ++d) {
    Rule drawn = prior.drawRuleForVariable(drawTree, store, rng, 0, 0);
    check(drawn.categoryDirections() > 0 &&
            drawn.categoryDirections() < (1ull << K) - 1ull,
          "wide draw leaves neither side empty");
    for (size_t bit = 0; bit < K; ++bit)
      bitCounts[bit] +=
        static_cast<int>((drawn.categoryDirections() >> bit) & 1);
  }
  bool marginsMatch = true;
  double tolerance = 5.0 * std::sqrt(0.25 * numDraws);
  for (size_t bit = 0; bit < K; ++bit)
    marginsMatch &=
      std::fabs(bitCounts[bit] - 0.5 * numDraws) < tolerance;
  check(marginsMatch, "wide draw direction bits are marginally uniform");
  checkNear(prior.ruleForVariableLogProbability(tree, store, 0),
            -std::log(std::pow(2.0, 53.0) - 2.0), 1e-13,
            "wide rule probability");

  // the widest valid mask round-trips through the inline flat payload
  std::vector<FlatNode> flat;
  std::vector<double> paramByNode(tree.nodes.size(), 0.0);
  tree.flatten(store, paramByNode.data(), flat);
  check(flatKindOf(flat[0]) == FlatKind::categoricalInline &&
          flat[0].mask == rule.categoryDirections(),
        "wide mask flattens exactly");
  flat[0].mask = ((1ull << K) - 1ull) & ~1ull;
  check(flatTreeIsWellFormed(store, flat.data(), flat.size()),
        "all-but-one mask is well formed");
  RowedTree rebuilt;
  rebuilt.initialize(n);
  std::vector<double> rebuiltParams;
  check(rebuilt.buildFromFlat(store, flat.data(), flat.size(), rebuiltParams),
        "wide mask rebuilds from flat");
  check(rebuilt.at(0).rule.categoryDirections() == (((1ull << K) - 1ull) & ~1ull),
        "wide mask round-trips exactly");
  flat[0].mask = 1ull << K;  // a bit past the K categories
  check(!flatTreeIsWellFormed(store, flat.data(), flat.size()),
        "a mask bit past the categories is rejected");

  // end to end: category codes carry no order, so recovering the two
  // groups requires subset splits over high codes
  SamplerOptions options;
  options.numTrees = 50;
  options.predictors.columnTypes = types;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 1, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);
  const size_t numSamples = 100;
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(100, numSamples, results);
  double lowSum = 0.0, highSum = 0.0;
  size_t lowCount = 0, highCount = 0;
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i) {
      if (i % K >= 27) { highSum += trainingFits[i + s * n]; ++highCount; }
      else             { lowSum += trainingFits[i + s * n]; ++lowCount; }
    }
  check(std::fabs(highSum / static_cast<double>(highCount) - 2.0) < 0.2 &&
          std::fabs(lowSum / static_cast<double>(lowCount)) < 0.2,
        "splits over wide categories recover group means");

  printf("ok: wide categorical\n");
}

// A test source whose factor columns arrive as int32 level codes replays
// exactly as the same values laid out as doubles do. The store carries both
// factor kinds - a categorical column whose declared level table names a level
// the training rows never show, and an ordered factor - beside a numeric
// column, and both factor columns carry missing values, so the trees learn
// missing directions the replay has to route on. The three arms differ only
// in how the test rows reach the reader: a plain block, a channel map with
// every column in the double half, and the same map with the factor columns
// in the code half.
static void testCodedTestSourceReplay(ext_rng* rng) {
  const size_t n = 400, p = 3, nTest = 64;
  const std::uint32_t declaredCategories = 6, numLevels = 4;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    // level 5 of the categorical column is declared but never observed
    double category = static_cast<double>((i * 7) % 5);
    double level = static_cast<double>((i * 3) % numLevels);
    x[i] = i % 23 == 0 ? std::numeric_limits<double>::quiet_NaN() : category;
    x[i + n] = i % 31 == 0 ? std::numeric_limits<double>::quiet_NaN() : level;
    x[i + 2 * n] = runif01();
    y[i] = (static_cast<size_t>(category) % 2 == 0 ? 1.5 : -1.5) +
           0.8 * level + 0.4 * (runif01() - 0.5);
  }

  const ColumnKind types[p] = { ColumnKind::categorical,
                                ColumnKind::orderedFactor,
                                ColumnKind::numeric };
  const std::uint32_t counts[p] = { declaredCategories, numLevels, 0 };

  const size_t numSamples = 3;
  SamplerOptions options;
  options.numTrees = 25;
  options.predictors.columnTypes = types;
  options.predictors.categoryCounts = counts;
  options.keepTrees = true;
  options.numSamplesToStore = numSamples;
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  std::vector<double> sigma(numSamples);
  Results results;
  results.sigma = sigma.data();
  sampler.run(60, numSamples, results);

  // the test rows: the unobserved declared level appears here, as do NAs in
  // both factor columns
  std::vector<double> xTest(nTest * p);
  std::vector<std::int32_t> codes(2 * nTest), channels(p);
  std::vector<double> testValues(nTest);
  for (size_t i = 0; i < nTest; ++i) {
    double category = static_cast<double>(i % declaredCategories);
    double level = static_cast<double>((i * 5) % numLevels);
    bool categoryMissing = i % 11 == 0, levelMissing = i % 13 == 0;
    xTest[i] = categoryMissing
      ? std::numeric_limits<double>::quiet_NaN() : category;
    xTest[i + nTest] = levelMissing
      ? std::numeric_limits<double>::quiet_NaN() : level;
    xTest[i + 2 * nTest] = runif01();
    codes[i] = categoryMissing
      ? naDenseCode : static_cast<std::int32_t>(category);
    codes[i + nTest] = levelMissing
      ? naDenseCode : static_cast<std::int32_t>(level);
    testValues[i] = xTest[i + 2 * nTest];
  }
  channels[0] = ~0;
  channels[1] = ~1;
  channels[2] = 0;

  size_t slab = nTest * numSamples;
  std::vector<double> blockFits(slab), doubleFits(slab), codedFits(slab);
  sampler.predict(xTest.data(), nTest, 1, blockFits.data());

  // the same rows through the reader, every column in the double channel
  std::vector<std::int32_t> doubleChannels{ 0, 1, 2 };
  PredictorSource doubleSource;
  doubleSource.numRows = nTest;
  doubleSource.numColumns = p;
  doubleSource.denseValues = xTest.data();
  doubleSource.denseChannels = doubleChannels.data();
  sampler.predict(doubleSource, nTest, nullptr, 1, doubleFits.data());
  check(doubleFits == blockFits,
        "a channel-mapped test source replays as the plain block does");

  PredictorSource codedSource;
  codedSource.numRows = nTest;
  codedSource.numColumns = p;
  codedSource.denseValues = testValues.data();
  codedSource.denseCodes = codes.data();
  codedSource.denseChannels = channels.data();
  sampler.predict(codedSource, nTest, nullptr, 1, codedFits.data());
  check(codedFits == blockFits,
        "a coded test source replays bitwise as its double spelling does");

  printf("ok: coded test source replay\n");
}

static void testPooledMaskSampler(ext_rng* rng) {
  // end to end over one pooled column (K = 70, side-channel masks) and one
  // inline column (K = 60, mask in the flat node), with keepTrees, saved-tree
  // replay, live prediction, and a bitwise state round trip mid-run
  const size_t K = 70, K2 = 60;
  const size_t n = 10 * K;
  std::vector<double> x(2 * n), y(n);
  for (size_t i = 0; i < n; ++i) {
    size_t category = (i * 37) % K;
    size_t category2 = (i * 13) % K2;
    x[i] = static_cast<double>(category);
    x[i + n] = static_cast<double>(category2);
    y[i] = (category % 3 == 0 ? 2.0 : 0.0) +
           (category2 >= 55 ? -1.5 : 0.0) + 0.3 * (runif01() - 0.5);
  }

  ColumnKind types[] = {ColumnKind::categorical, ColumnKind::categorical};
  {
    ColumnStore probe;
    built(probe.build(x.data(), n, 2, 10, false, types));
    check(!probe.columnIsPooled(1) && probe.columnIsPooled(0),
          "60 categories stay inline, 70 pool");
  }

  const size_t numSamples = 4, nTest = K;
  std::vector<double> xTest(2 * nTest);
  for (size_t i = 0; i < nTest; ++i) {
    xTest[i] = static_cast<double>(i % K);
    xTest[i + nTest] = static_cast<double>(i % K2);
  }

  SamplerOptions options;
  options.numTrees = 50;
  options.predictors.columnTypes = types;
  options.keepTrees = true;
  options.numSamplesToStore = numSamples;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);
  sampler.setTestPredictors(xTest.data(), nTest);

  const size_t numRecorded = 100;
  std::vector<double> trainingFits(n * numRecorded);
  Results burnResults;
  burnResults.trainingFits = trainingFits.data();
  sampler.run(100, numRecorded, burnResults);

  double lowSum = 0.0, highSum = 0.0;
  size_t lowCount = 0, highCount = 0;
  for (size_t s = 0; s < numRecorded; ++s)
    for (size_t i = 0; i < n; ++i) {
      double centered = trainingFits[i + s * n] -
                        ((i * 13) % K2 >= 55 ? -1.5 : 0.0);
      if ((i * 37) % K % 3 == 0) { highSum += centered; ++highCount; }
      else                       { lowSum += centered; ++lowCount; }
    }
  check(std::fabs(highSum / static_cast<double>(highCount) - 2.0) < 0.2 &&
          std::fabs(lowSum / static_cast<double>(lowCount)) < 0.2,
        "pooled subset splits recover group means");

  // saved-tree replay equals the recorded test fits exactly
  std::vector<double> sigma(numSamples), testFits(nTest * numSamples);
  Results results;
  results.sigma = sigma.data();
  results.testFits = testFits.data();
  sampler.run(0, numSamples, results);
  std::vector<double> predicted(nTest * numSamples);
  sampler.predict(xTest.data(), nTest, 1, predicted.data());
  check(predicted == testFits,
        "pooled saved-tree predictions equal the run's test fits");

  // a stored state restores to an equivalent continuation
  SamplerStateData state;
  sampler.getState(state);
  check(!state.chains[0].forests[0].treeMasks.empty(),
        "wide-column states carry mask channels");
  ext_rng* rng2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng2, 4242);
  ConstantLeafSampler restored(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rng2);
  restored.setTestPredictors(xTest.data(), nTest);
  check(restored.setState(state, nullptr), "a pooled state restores");

  checkStructuralRoundTrip(state, restored,
                           "restored pooled state reproduces the model");

  // live-tree prediction agrees with the final tree fits
  std::vector<double> livePredict(n);
  {
    ConstantLeafSampler live(x.data(), y.data(), n, 2, nullptr, nullptr,
                        ResponseFamily::gaussian, 1.0, 3.0,
                        0.37804942330213542, options, &rng2);
    Results liveResults;
    std::vector<double> liveSigma(1), liveTrain(n);
    liveResults.sigma = liveSigma.data();
    liveResults.trainingFits = liveTrain.data();
    live.setTreeStorage(false, 0);
    live.run(50, 1, liveResults);
    live.predict(x.data(), n, 1, livePredict.data());
    bool livePredictionMatches = true;
    for (size_t i = 0; i < n; ++i)
      livePredictionMatches &=
        std::fabs(livePredict[i] - liveTrain[i]) < 1e-10;
    check(livePredictionMatches,
          "live pooled prediction matches the last recorded fits");
  }
  ext_rng_destroy(rng2);

  printf("ok: pooled mask sampler\n");
}

// The active-row channel at the sampler surface, where the engine's own
// normalizer and value scan live: an all-ones mask installs NOTHING and is
// bitwise the unmasked run; a fractional or NaN element refuses the whole call
// and perturbs nothing; an all-zeros mask is ACCEPTED and runs with every
// forest at its prior; a family v1 does not build refuses. Closes with the
// vector-leaf arm: installing a mask mid-run must drop the linear leaf's U'WU
// cache, which re-validates on the ordered member list alone and so cannot see
// a weight change that moves no membership.
static void testActiveRows() {
  const size_t n = 200, numSamples = 8;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::vector<double> weights(n), active(n), composed(n), ones(n, 1.0),
    zeros(n, 0.0);
  for (size_t i = 0; i < n; ++i) {
    weights[i] = 0.5 + runif01();
    active[i] = i % 4 == 0 ? 0.0 : 1.0;
    composed[i] = weights[i] * active[i];
  }
  // the bad vectors are otherwise-valid masks, so a partial application would
  // install a real mask and show up in the draws
  std::vector<double> fractional(active), missing(active);
  fractional[n - 3] = 0.5;
  missing[n - 3] = std::nan("");

  SamplerOptions options;
  options.numTrees = 25;
  auto makeSeededRng = []() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20260816u);
    return rng;
  };
  auto makeSampler = [&](ext_rng*& rng, ResponseFamily family,
                         const double* response, const double* w) {
    rng = makeSeededRng();
    return std::make_unique<ConstantLeafSampler>(
      x.data(), response, n, 2, w, nullptr, family, 1.0, 3.0,
      0.37804942330213542, options, &rng);
  };

  // ---- the normalizer and the refusals, all against one unmasked twin ----
  std::vector<double> sigmaPlain(numSamples), trainPlain(n * numSamples);
  std::vector<double> sigmaOther(numSamples), trainOther(n * numSamples);
  Results resultsPlain, resultsOther;
  resultsPlain.sigma = sigmaPlain.data();
  resultsPlain.trainingFits = trainPlain.data();
  resultsOther.sigma = sigmaOther.data();
  resultsOther.trainingFits = trainOther.data();

  ext_rng* rngPlain;
  auto plain = makeSampler(rngPlain, ResponseFamily::gaussian, y.data(),
                           weights.data());
  plain->run(20, numSamples, resultsPlain);

  struct Degenerate { const double* values; const char* what; bool accepted; };
  const Degenerate degenerates[] = {
    {ones.data(), "an all-ones mask installs nothing", true},
    {fractional.data(), "a fractional element refuses the whole call", false},
    {missing.data(), "an NA element refuses the whole call", false}};
  for (const Degenerate& d : degenerates) {
    ext_rng* rng;
    auto sampler = makeSampler(rng, ResponseFamily::gaussian, y.data(),
                               weights.data());
    check(sampler->setActiveRows(d.values) == d.accepted, d.what);
    sampler->run(20, numSamples, resultsOther);
    check(sigmaPlain == sigmaOther && trainPlain == trainOther,
          "a normalized or refused mask leaves the draws bitwise unchanged");
    ext_rng_destroy(rng);
  }

  // ---- all zeros: accepted, finite, forest at its prior, fits reported ----
  {
    ext_rng* rng;
    auto sampler = makeSampler(rng, ResponseFamily::gaussian, y.data(),
                               weights.data());
    check(sampler->setActiveRows(zeros.data()),
          "an all-zeros mask is accepted, not refused");
    check(TestPeer::sigmaDegreesOfFreedom(sampler->chain(0)) == 3.0,
          "an all-zeros mask leaves the sigma posterior at the prior df");
    sampler->run(20, numSamples, resultsOther);
    bool finite = true;
    for (size_t s = 0; s < numSamples; ++s) finite = finite && sigmaOther[s] > 0.0;
    for (size_t i = 0; i < n * numSamples; ++i)
      finite = finite && std::isfinite(trainOther[i]);
    check(finite, "an all-zeros mask runs finite and still reports every fit");
    ext_rng_destroy(rng);
  }

  // ---- every family accepts, multinomial through its coupling ----
  // The multinomial response holds no precisions to compose a mask into, so it
  // advertises the channel and the combiner carries it (the K interleaved
  // Polya-Gamma precisions); the kernel arm is testActiveRowsMultinomialKernel.
  {
    std::vector<double> binary(n), counts(n);
    for (size_t i = 0; i < n; ++i) {
      binary[i] = y[i] > 0.0 ? 1.0 : 0.0;
      counts[i] = static_cast<double>(i % 5);
    }
    struct Reachable { ResponseFamily family; const double* response; };
    const Reachable reachable[] = {{ResponseFamily::probit, binary.data()},
                                   {ResponseFamily::logistic, binary.data()},
                                   {ResponseFamily::nbinom, counts.data()}};
    for (const Reachable& r : reachable) {
      ext_rng* rng;
      auto sampler = makeSampler(rng, r.family, r.response, nullptr);
      check(sampler->setActiveRows(active.data()),
            "a latent-family sampler accepts a mask though it refuses weights");
      ext_rng_destroy(rng);
    }

    // an all-zeros mask on logistic and nbinom also runs finite, exactly as
    // the gaussian arm above
    for (const Reachable& r : reachable) {
      if (r.family == ResponseFamily::probit) continue;
      ext_rng* rng;
      auto sampler = makeSampler(rng, r.family, r.response, nullptr);
      check(sampler->setActiveRows(zeros.data()),
            "an all-zeros mask is accepted on this family too");
      std::vector<double> sigmaZ(numSamples), trainZ(n * numSamples);
      Results resultsZ;
      resultsZ.sigma = sigmaZ.data();
      resultsZ.trainingFits = trainZ.data();
      sampler->run(10, numSamples, resultsZ);
      bool finiteZ = true;
      for (size_t s = 0; s < numSamples; ++s)
        finiteZ = finiteZ && sigmaZ[s] > 0.0;
      for (double v : trainZ) finiteZ = finiteZ && std::isfinite(v);
      check(finiteZ, "an all-zeros mask runs finite and reports every fit");
      ext_rng_destroy(rng);
    }

    // aft needs its own construction (survivalStatus), so it is not in
    // reachable above; same all-zeros claim
    SamplerOptions aftOptions = options;
    std::vector<double> statusAll(n, 1.0);  // no censoring; any finite y works
    aftOptions.survivalStatus = statusAll.data();
    ext_rng* rngAft = makeSeededRng();
    ConstantLeafSampler aftSampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                                   ResponseFamily::aft, 1.0, 3.0,
                                   0.37804942330213542, aftOptions, &rngAft);
    check(aftSampler.setActiveRows(zeros.data()),
          "an all-zeros mask is accepted on an aft sampler");
    std::vector<double> sigmaAftZ(numSamples), trainAftZ(n * numSamples);
    Results resultsAftZ;
    resultsAftZ.sigma = sigmaAftZ.data();
    resultsAftZ.trainingFits = trainAftZ.data();
    aftSampler.run(10, numSamples, resultsAftZ);
    bool finiteAftZ = true;
    for (size_t s = 0; s < numSamples; ++s)
      finiteAftZ = finiteAftZ && sigmaAftZ[s] > 0.0;
    for (double v : trainAftZ) finiteAftZ = finiteAftZ && std::isfinite(v);
    check(finiteAftZ, "an all-zeros mask runs finite on an aft sampler too");
    ext_rng_destroy(rngAft);

    const size_t K = 3;
    std::vector<int> categoryCounts(n * K, 0);
    std::vector<double> trials(n, 1);
    for (size_t i = 0; i < n; ++i) categoryCounts[(i % K) * n + i] = 1;
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = categoryCounts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 10;
    ext_rng* rngMultinomial = makeSeededRng();
    ConstantLeafSampler multinomial(x.data(), n, 2, options, spec,
                                    &rngMultinomial);
    check(multinomial.setActiveRows(active.data()) &&
            !multinomial.setActiveRows(fractional.data()),
          "a multinomial sampler takes the global mask and refuses a "
          "fractional one");
    // all zeros on a K-forest sampler: every category's forest sits at its
    // prior and the reported softmax probabilities stay a per-row simplex
    check(multinomial.setActiveRows(zeros.data()),
          "an all-zeros mask is accepted on a multinomial sampler");
    std::vector<double> softmax(n * K * numSamples);
    Results resultsMultinomial;
    resultsMultinomial.trainingFits = softmax.data();
    resultsMultinomial.numReportedLocations = K;
    multinomial.run(10, numSamples, resultsMultinomial);
    bool simplex = true;
    for (size_t s = 0; s < numSamples; ++s)
      for (size_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (size_t k = 0; k < K; ++k) sum += softmax[i + n * (k + K * s)];
        simplex = simplex && std::fabs(sum - 1.0) < 1e-12;
      }
    check(simplex,
          "an all-zeros multinomial mask runs and still reports every row's "
          "softmax");
    ext_rng_destroy(rngMultinomial);
  }
  ext_rng_destroy(rngPlain);

  // ---- the vector leaf: a mid-run install must drop the U'WU cache ----
  // Both arms move the same weights by the same values and both invalidate,
  // so their draws agree bitwise; the mask install moves no MEMBERSHIP, so a
  // cache that was not dropped would serve stale statistics and this comparison
  // would part.
  {
    const size_t columns[] = {1};
    SamplerOptions leafOptions = options;
    leafOptions.numTrees = 5;
    leafOptions.leafCovariateColumns = columns;
    leafOptions.numLeafCovariates = 1;

    ext_rng* rngMasked = makeSeededRng();
    ext_rng* rngWeighted = makeSeededRng();
    Sampler<LinearGaussianLeaf> masked(x.data(), y.data(), n, 2, weights.data(),
                                       nullptr, ResponseFamily::gaussian, 1.0,
                                       3.0, 0.37804942330213542, leafOptions,
                                       &rngMasked);
    Sampler<LinearGaussianLeaf> weighted(x.data(), y.data(), n, 2,
                                         weights.data(), nullptr,
                                         ResponseFamily::gaussian, 1.0, 3.0,
                                         0.37804942330213542, leafOptions,
                                         &rngWeighted);
    std::vector<double> sigmaWeighted(numSamples),
      trainWeighted(n * numSamples);
    Results resultsWeighted;
    resultsWeighted.sigma = sigmaWeighted.data();
    resultsWeighted.trainingFits = trainWeighted.data();
    masked.run(20, numSamples, resultsOther);  // warm the cache on both arms
    weighted.run(20, numSamples, resultsWeighted);
    check(masked.setActiveRows(active.data()),
          "a linear-leaf sampler accepts an active-row mask");
    weighted.setWeights(composed.data());
    masked.run(0, numSamples, resultsOther);
    weighted.run(0, numSamples, resultsWeighted);
    check(sigmaOther == sigmaWeighted && trainOther == trainWeighted,
          "a mid-run mask install on a vector leaf equals setWeights(w * a)");
    ext_rng_destroy(rngWeighted);
    ext_rng_destroy(rngMasked);
  }

  printf("ok: active rows at the sampler surface\n");
}

// The mask installed on a GROWN forest: masking rows a tree already split on
// leaves leaves no likelihood term reaches, which are legal. The forest must
// keep moving there (the promise setActiveRows makes: it sits at its PRIOR,
// which is a distribution, not a freeze) and must never install a member-empty
// leaf while it does - the state rule export and restore require.
static void testActiveRowsOnGrownForest() {
  const size_t n = 300, numSamples = 4;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::vector<double> zeros(n, 0.0), partial(n, 1.0);
  for (size_t i = 0; i < n; ++i)
    if (x[i] < 0.5) partial[i] = 0.0;  // a half-space of x0, so leaves fall in

  SamplerOptions options;
  options.numTrees = 25;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20260818u);
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  std::vector<double> sigma(numSamples), train(n * numSamples);
  Results results;
  results.sigma = sigma.data();
  results.trainingFits = train.data();
  sampler.run(100, 0, results);  // grow the forest under no mask at all

  auto forestSignature = [&]() {
    std::uint64_t hash = 0;
    for (size_t t = 0; t < options.numTrees; ++t)
      hash ^= treeStructureSignature(sampler.chain(0).tree(t)) +
              static_cast<std::uint64_t>(t);
    return hash;
  };
  // leaves every member of which the mask switches off
  auto countInactiveOnly = [&](const double* mask) {
    size_t inactiveOnly = 0;
    for (size_t t = 0; t < options.numTrees; ++t)
      inactiveOnly += countWeightlessLeaves(
        sampler.chain(0).tree(t), TestPeer::leafOfRows(sampler.chain(0), 0, t),
        mask);
    return inactiveOnly;
  };
  auto occupied = [&]() {
    bool all = true;
    for (size_t t = 0; t < options.numTrees; ++t)
      all = all && sampler.chain(0).tree(t).bottomNodesAreOccupied();
    return all;
  };

  // ---- every row switched off ----
  check(sampler.setActiveRows(zeros.data()), "an all-zeros mask installs");
  size_t maskedLeaves = countInactiveOnly(zeros.data());
  std::uint64_t before = forestSignature();
  sampler.run(100, numSamples, results);
  check(forestSignature() != before,
        "a fully masked grown forest keeps moving, rather than freezing");
  check(occupied(),
        "no move installs a member-empty leaf while the forest is masked");
  bool finite = true;
  for (double v : train) finite = finite && std::isfinite(v);
  for (double v : sigma) finite = finite && v > 0.0;
  check(finite, "a fully masked grown forest reports finite draws throughout");

  // the state rule is what export and restore gate on, and it still holds
  SamplerStateData state;
  sampler.getState(state);
  ext_rng* rng2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng2, 4242);
  ConstantLeafSampler restored(x.data(), y.data(), n, 2, nullptr, nullptr,
                               ResponseFamily::gaussian, 1.0, 3.0,
                               0.37804942330213542, options, &rng2);
  check(restored.setState(state, nullptr),
        "a state drawn under a full mask restores");
  checkStructuralRoundTrip(state, restored,
                           "the masked state reproduces the model");
  ext_rng_destroy(rng2);

  // ---- the mask lifts ----
  check(sampler.setActiveRows(nullptr), "the mask clears");
  sampler.run(0, numSamples, results);
  check(occupied(), "the forest holds no empty leaf once the mask lifts");

  // ---- a PARTIAL mask on the grown forest: leaves of only inactive rows are
  // legal, so the forest goes on holding some and goes on moving ----
  check(sampler.setActiveRows(partial.data()), "a partial mask installs");
  size_t maskedPartial = countInactiveOnly(partial.data());
  check(maskedPartial > 0,
        "non-vacuity: the partial mask leaves leaves of only inactive rows");
  before = forestSignature();
  size_t heldPartial = 0;
  for (int sweep = 0; sweep < 200; ++sweep) {
    sampler.run(1, 0, results);
    heldPartial += countInactiveOnly(partial.data()) > 0 ? 1 : 0;
  }
  check(forestSignature() != before,
        "the partially masked forest keeps moving");
  check(heldPartial > 0,
        "and holds leaves of only inactive rows, which the moves admit");
  check(occupied(), "while installing no member-empty leaf");

  ext_rng_destroy(rng);
  printf("ok: active rows on a grown forest (%zu leaves of only inactive rows "
         "under the full mask, %zu under the partial one, some held in %zu of "
         "200 sweeps)\n",
         maskedLeaves, maskedPartial, heldPartial);
}

// The membership rule on the paths one forest of a gaussian response does not
// reach: the variance forest's prior draw and a coupled sweep whose composed
// precisions zero some rows in one forest; and the setters that bring a row
// back into the likelihood drawing nothing, under a coupling and an offset
// and on Student-t's scales.
static void testMembershipAcrossForests() {
  const size_t n = 120, p = 2;
  std::uint64_t state = 20261006u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  std::vector<double> x(n * p), y(n), z(n), binary(n), offset(n);
  std::vector<double> half(n), zeros(n, 0.0);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    z[i] = i % 2 == 0 ? 1.0 : 0.0;
    y[i] = std::sin(3.0 * x[i]) + z[i] * (1.0 + x[i + n]) + 0.3 * (unif() - 0.5);
    binary[i] = y[i] > 1.0 ? 1.0 : 0.0;
    offset[i] = 0.4 * (unif() - 0.5);
    half[i] = x[i] <= 0.5 ? 1.0 : 0.0;
  }
  const double rawScale = 0.37804942330213542;
  auto seeded = [](unsigned seed) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed);
    return rng;
  };

  // ---- the variance forest's prior draw does not read weights or mask ----
  {
    SamplerOptions options;
    options.numTrees = 10;
    options.numVarianceTrees = 10;
    auto drawn = [&](int arm) {
      ext_rng* rng = seeded(41u);
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  ResponseFamily::gaussian, 1.0, 3.0, rawScale,
                                  options, &rng);
      if (arm == 1) sampler.setWeights(half.data());
      if (arm == 2) sampler.setActiveRows(zeros.data());
      sampler.sampleVarianceForestFromPrior();
      SamplerStateData out;
      sampler.getState(out);
      ext_rng_destroy(rng);
      return out.chains[0].varianceTrees;
    };
    std::vector<std::vector<FlatNode>> plain = drawn(0);
    size_t numNodes = 0;
    for (const std::vector<FlatNode>& tree : plain) numNodes += tree.size();
    check(numNodes > 2 * options.numVarianceTrees,
          "the variance forest's prior draw grows past its roots");
    check(sameFlatTrees(plain, drawn(1)),
          "a zero-weight half leaves the variance forest's prior draw as it is");
    check(sameFlatTrees(plain, drawn(2)),
          "and so does an all-zeros mask, which gives no bare roots");
  }

  // ---- a coupled sweep holds treatment leaves no weighted row reaches ----
  // Amplitudes held at (1, 0, 1) leave every control row weightless in the
  // treatment forest; a per-forest weight does the same to the rows it zeroes.
  // From bare roots, only a move can make such a leaf.
  for (bool byForestWeight : {false, true}) {
    SamplerOptions options;
    AmplitudeSpec spec;
    spec.mu.numTrees = 10; spec.mu.base = 0.95; spec.mu.power = 2.0;
    spec.tau.numTrees = 10; spec.tau.base = 0.95; spec.tau.power = 0.5;
    spec.z = z.data();
    spec.updateB = byForestWeight;
    ext_rng* rng = seeded(42u);
    Sampler<ConstantGaussianLeaf> sampler(x.data(), y.data(), n, p, nullptr,
                                          nullptr, 1.0, 3.0, rawScale, options,
                                          spec, &rng);
    if (byForestWeight) sampler.setForestWeights(1, half.data());
    const double* weighted = byForestWeight ? half.data() : z.data();
    Results results;
    size_t held = 0;
    bool occupied = true;
    for (int sweep = 0; sweep < 100; ++sweep) {
      sampler.run(1, 0, results);
      for (size_t t = 0; t < spec.tau.numTrees; ++t) {
        const Tree& tree(TestPeer::forestTree(sampler.chain(0), 1, t));
        held += countWeightlessLeaves(
          tree, TestPeer::leafOfRows(sampler.chain(0), 1, t), weighted);
        occupied = occupied && tree.bottomNodesAreOccupied();
      }
    }
    check(held > 0, byForestWeight
            ? "moves leave treatment leaves of only rows a forest weight zeroes"
            : "moves leave treatment leaves of only control rows under a held "
              "zero multiplier");
    check(occupied, "and none that no row reaches");
    ext_rng_destroy(rng);
  }

  // ---- a cleared mask draws nothing under a coupling and an offset ----
  // A two-forest probit with an offset: the rows a cleared mask brings back
  // keep their latents, and the chain's generator does not move; the next
  // sweep draws them at the combined location before the trees read them.
  {
    SamplerOptions options;
    options.nodeScale = 3.0;
    AmplitudeSpec spec;
    spec.family = ResponseFamily::probit;
    spec.mu.numTrees = 10; spec.mu.base = 0.95; spec.mu.power = 2.0;
    spec.tau.numTrees = 5; spec.tau.base = 0.25; spec.tau.power = 3.0;
    spec.z = z.data();
    ext_rng* rng = seeded(43u);
    Sampler<ConstantGaussianLeaf> sampler(x.data(), binary.data(), n, p,
                                          nullptr, offset.data(), 1.0, 3.0, 1.0,
                                          options, spec, &rng);
    Results results;
    sampler.run(30, 0, results);
    sampler.setActiveRows(half.data());
    sampler.run(10, 0, results);
    std::vector<double> held(sampler.latents(0), sampler.latents(0) + n);
    ext_rng* reference = cloneRng(sampler.rng());
    sampler.setActiveRows(nullptr);
    check(std::equal(held.begin(), held.end(), sampler.latents(0)) &&
            rngStreamsAgree(reference, sampler.rng()),
          "a cleared mask keeps every latent and draws nothing");
    ext_rng_destroy(reference);
    ext_rng_destroy(rng);
  }

  // ---- a Student-t weight change and restore draw nothing ----
  // Precision weights and an offset in force. setWeights, setActiveRows and a
  // state installed under other weights keep every scale and leave the
  // chain's generator where it was; the precisions the trees read are
  // composed from the scales in force.
  {
    const double nu = 5.0;
    SamplerOptions options;
    options.numTrees = 10;
    options.residualDf = nu;
    std::vector<double> precision(n), zeroed(n), other(n), mask(n);
    for (size_t i = 0; i < n; ++i) {
      precision[i] = 0.5 + 0.25 * static_cast<double>(i % 4);
      zeroed[i] = half[i] * precision[i];
      other[i] = i % 5 == 0 ? 0.0 : precision[i];
      mask[i] = i % 7 == 3 ? 0.0 : 1.0;
    }
    ext_rng* rng = seeded(44u);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, zeroed.data(),
                                offset.data(), ResponseFamily::gaussian, 1.0,
                                3.0, rawScale, options, &rng);
    Results results;
    sampler.run(30, 0, results);

    auto scales = [&]() {
      return std::vector<double>(sampler.latents(0), sampler.latents(0) + n);
    };
    // whether the working precisions are weights x scales (x mask) at every row
    auto composed = [&](const std::vector<double>& weights,
                        const double* active) {
      const double* precisions = TestPeer::workingWeights(sampler.chain(0));
      std::vector<double> lambda = scales();
      for (size_t i = 0; i < n; ++i)
        if (precisions[i] !=
            weights[i] * lambda[i] * (active != nullptr ? active[i] : 1.0))
          return false;
      return true;
    };
    // the call keeps every scale and consumes no variate
    auto drawsNothing = [&](auto&& call) {
      std::vector<double> held = scales();
      ext_rng* reference = cloneRng(sampler.rng());
      call();
      bool same = scales() == held && rngStreamsAgree(reference, sampler.rng());
      ext_rng_destroy(reference);
      return same;
    };

    check(drawsNothing([&]() { sampler.setWeights(precision.data()); }) &&
            composed(precision, nullptr),
          "a student-t weight leaving zero keeps the scales and draws nothing");

    ext_rng* sourceRng = seeded(45u);
    ConstantLeafSampler source(x.data(), y.data(), n, p, zeroed.data(),
                               offset.data(), ResponseFamily::gaussian, 1.0,
                               3.0, rawScale, options, &sourceRng);
    source.run(30, 0, results);
    SamplerStateData stored;
    source.getState(stored);

    sampler.setWeights(other.data());
    sampler.setActiveRows(mask.data());
    sampler.run(5, 0, results);
    // the install takes the stored generator, the source's as it stood
    ext_rng* reference = cloneRng(source.rng());
    check(sampler.setState(stored, nullptr) &&
            scales() == stored.chains[0].latents &&
            composed(other, mask.data()) &&
            rngStreamsAgree(reference, sampler.rng()),
          "a student-t state stored under other weights installs its scales "
          "as stored, composed under the weights and mask in force, and "
          "draws nothing");
    ext_rng_destroy(reference);
    check(drawsNothing([&]() { sampler.setActiveRows(nullptr); }) &&
            composed(other, nullptr),
          "a lifted mask keeps the scales and draws nothing");
    check(drawsNothing([&]() { sampler.setWeights(precision.data()); }) &&
            composed(precision, nullptr),
          "and so does a weight leaving zero after the install");
    ext_rng_destroy(sourceRng);
    ext_rng_destroy(rng);
  }

  printf("ok: membership rule across forests; setters draw nothing\n");
}

// No setter draws: every between-run mutation a host can make - the
// response, offset, weights, mask, predictors, sigma, a whole-data swap, a new
// df or shape, and a state installed under other weights or another censoring
// status - leaves each chain's generator where it was, on every family that
// augments its likelihood and on gaussian. The next sweep draws the latents
// first. A state install takes the stored generator, so there the check is
// against the source's as it stood.
static void testSettersConsumeNoVariate() {
  std::uint64_t savedRngState = rngState;
  rngState = 20261105u;
  const size_t n = 60, p = 2, numChains = 2;
  const double rawScale = 0.37804942330213542;
  std::vector<double> x(n * p), x2(n * p), continuous(n), continuous2(n);
  std::vector<double> binary(n), binary2(n), category(n), category2(n);
  std::vector<double> count(n), count2(n), status(n), status2(n);
  std::vector<double> offset(n), weights(n), weights2(n), counts(n);
  std::vector<double> counts2(n), mask(n);
  for (double& v : x) v = runif01();
  for (double& v : x2) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    continuous[i] = 2.0 * x[i] - x[i + n] + 0.3 * (runif01() - 0.5);
    continuous2[i] = continuous[n - 1 - i];
    binary[i] = continuous[i] > 0.5 ? 1.0 : 0.0;
    binary2[i] = 1.0 - binary[i];
    category[i] = 1.0 + static_cast<double>(i % 3);
    category2[i] = 1.0 + static_cast<double>((i / 2) % 3);
    count[i] = static_cast<double>(i % 5);
    count2[i] = static_cast<double>((i + 2) % 6);
    status[i] = i % 3 == 0 ? 0.0 : 1.0;
    status2[i] = i % 4 == 1 ? 0.0 : 1.0;
    offset[i] = 0.2 * (runif01() - 0.5);
    weights[i] = i % 6 == 0 ? 0.0 : 0.5 + runif01();
    weights2[i] = i % 5 == 2 ? 0.0 : 0.5 + runif01();
    counts[i] = 1.0 + static_cast<double>(i % 3);
    counts2[i] = 2.0 + static_cast<double>(i % 2);
    mask[i] = i % 4 == 3 ? 0.0 : 1.0;
  }

  struct Arm {
    const char* name;
    ResponseFamily family;
    const std::vector<double>* y;
    const std::vector<double>* y2;
    const std::vector<double>* w;   // null: the family takes no weights
    const std::vector<double>* w2;
    bool studentT;
    bool hasSigma;
  };
  const Arm arms[] = {
    {"gaussian", ResponseFamily::gaussian, &continuous, &continuous2, &weights,
     &weights2, false, true},
    {"student-t", ResponseFamily::gaussian, &continuous, &continuous2,
     &weights, &weights2, true, true},
    {"probit", ResponseFamily::probit, &binary, &binary2, nullptr, nullptr,
     false, false},
    {"ordinal", ResponseFamily::ordinal, &category, &category2, nullptr,
     nullptr, false, false},
    {"logistic", ResponseFamily::logistic, &binary, &binary2, &counts,
     &counts2, false, false},
    {"nbinom", ResponseFamily::nbinom, &count, &count2, nullptr, nullptr,
     false, false},
    {"aft", ResponseFamily::aft, &continuous, &continuous2, nullptr, nullptr,
     false, true},
  };
  char what[160];
  for (const Arm& arm : arms) {
    SamplerOptions options;
    options.numTrees = 10;
    options.numChains = numChains;
    if (arm.studentT) options.residualDf = -1.0;  // nu drawn
    if (arm.family == ResponseFamily::ordinal) options.numCategories = 3;
    if (arm.family == ResponseFamily::aft)
      options.survivalStatus = status.data();
    double scale = arm.family == ResponseFamily::gaussian ||
                       arm.family == ResponseFamily::aft
                     ? rawScale : 1.0;
    std::vector<ext_rng*> rngs;
    auto make = [&](std::uint32_t seed) {
      ext_rng* pair[numChains];
      for (size_t c = 0; c < numChains; ++c) {
        pair[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
        ext_rng_setSeed(pair[c], seed + static_cast<std::uint32_t>(c));
        rngs.push_back(pair[c]);
      }
      return std::make_unique<ConstantLeafSampler>(
        x.data(), arm.y->data(), n, p,
        arm.w != nullptr ? arm.w->data() : nullptr, offset.data(), arm.family,
        1.0, 3.0, scale, options, pair);
    };
    auto sampler = make(31u);
    Results none;
    sampler->run(10, 0, none);

    // every chain's generator still where the clones were taken
    auto drawsNothing = [&](const char* setter, auto&& call) {
      std::vector<ext_rng*> clones;
      for (size_t c = 0; c < numChains; ++c)
        clones.push_back(cloneRng(sampler->chain(c).rng()));
      call();
      bool same = true;
      for (size_t c = 0; c < numChains; ++c) {
        same = rngStreamsAgree(clones[c], sampler->chain(c).rng()) && same;
        ext_rng_destroy(clones[c]);
      }
      std::snprintf(what, sizeof what, "%s: %s consumes no variate", arm.name,
                    setter);
      check(same, what);
    };
    drawsNothing("setResponse", [&]() {
      sampler->setResponse(arm.y2->data(), false);
      sampler->setResponse(arm.y->data(), true);
    });
    drawsNothing("setOffset", [&]() {
      sampler->setOffset(nullptr, false);
      sampler->setOffset(offset.data(), true);
    });
    if (arm.w != nullptr)
      drawsNothing("setWeights", [&]() {
        sampler->setWeights(arm.w2->data());
        sampler->setWeights(arm.w->data());
      });
    drawsNothing("setActiveRows", [&]() {
      sampler->setActiveRows(mask.data());
    });
    sampler->run(2, 0, none);
    drawsNothing("setActiveRows reactivating rows", [&]() {
      sampler->setActiveRows(nullptr);
    });
    drawsNothing("setPredictor", [&]() {
      sampler->setPredictor(x2.data(), true, false);
      sampler->setPredictor(x.data(), true, false);
    });
    if (arm.hasSigma)
      drawsNothing("setSigma", [&]() { sampler->setSigma(0.7); });
    if (arm.studentT)
      drawsNothing("setResidualDf", [&]() {
        sampler->setResidualDf(7.0);
        sampler->setResidualDf(0.0);
      });
    if (arm.family == ResponseFamily::nbinom)
      drawsNothing("setNegativeBinomialShape", [&]() {
        sampler->setNegativeBinomialShape(6.0);
        sampler->setNegativeBinomialShape(-1.0);
      });
    if (arm.family == ResponseFamily::aft)
      drawsNothing("setSurvivalStatus", [&]() {
        sampler->setSurvivalStatus(status2.data());
        sampler->setResponse(arm.y->data(), false);
      });
    sampler->run(3, 0, none);
    if (arm.family != ResponseFamily::aft)
      drawsNothing("setData", [&]() {
        check(sampler->setData(x2.data(), arm.y2->data(), n,
                               arm.w != nullptr ? arm.w2->data() : nullptr,
                               offset.data(), nullptr, 0),
              "the data swap is taken");
      });

    // a state stored under other weights or censoring, installed: the
    // generator is the stored one and nothing is drawn on top of it
    if (arm.w != nullptr || arm.family == ResponseFamily::aft) {
      auto source = make(77u);
      source->run(10, 0, none);
      SamplerStateData stored;
      source->getState(stored);
      // the aft sampler holds status2 from above
      if (arm.w != nullptr) sampler->setWeights(arm.w2->data());
      std::vector<ext_rng*> clones;
      for (size_t c = 0; c < numChains; ++c)
        clones.push_back(cloneRng(source->chain(c).rng()));
      // the swap above moved the grid, which the install re-quantizes under
      const double* current =
        arm.family != ResponseFamily::aft ? x2.data() : x.data();
      bool installed = sampler->setState(stored, current);
      bool same = installed;
      for (size_t c = 0; c < numChains; ++c) {
        same = rngStreamsAgree(clones[c], sampler->chain(c).rng()) && same;
        ext_rng_destroy(clones[c]);
      }
      std::snprintf(what, sizeof what,
                    "%s: setState under other %s draws nothing", arm.name,
                    arm.w != nullptr ? "weights" : "censoring");
      check(same, what);
    }
    sampler.reset();
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }
  rngState = savedRngState;
  printf("ok: setters consume no variate\n");
}

static void testSetWeightsAndTestOffset() {
  const size_t n = 200, nTest = 20;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::vector<double> xTest(nTest * 2);
  for (double& v : xTest) v = runif01();
  std::vector<double> w1(n), w2(n);
  for (double& v : w1) v = 0.5 + runif01();
  for (double& v : w2) v = 0.5 + runif01();
  std::vector<double> testOffset(nTest);
  for (size_t i = 0; i < nTest; ++i)
    testOffset[i] = static_cast<double>(i) - 10.0;

  SamplerOptions options;
  options.numTrees = 25;

  auto makeSeededRng = []() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 314);
    return rng;
  };

  // setWeights before any run is indistinguishable from creating with the
  // new weights: a bare pointer swap, nothing rescales
  ext_rng* rngA = makeSeededRng();
  ConstantLeafSampler samplerA(x.data(), y.data(), n, 2, w2.data(), nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rngA);
  ext_rng* rngB = makeSeededRng();
  ConstantLeafSampler samplerB(x.data(), y.data(), n, 2, w1.data(), nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rngB);
  samplerB.setWeights(w2.data());

  std::vector<double> sigmaA(5), sigmaB(5), trainA(n * 5), trainB(n * 5);
  Results resultsA, resultsB;
  resultsA.sigma = sigmaA.data();
  resultsA.trainingFits = trainA.data();
  resultsB.sigma = sigmaB.data();
  resultsB.trainingFits = trainB.data();
  samplerA.run(30, 5, resultsA);
  samplerB.run(30, 5, resultsB);
  check(sigmaA == sigmaB && trainA == trainB,
        "setWeights equals creation with the new weights");

  // a test offset shifts recorded test fits by exactly itself and leaves
  // everything else alone
  ext_rng* rngC = makeSeededRng();
  ConstantLeafSampler samplerC(x.data(), y.data(), n, 2, w2.data(), nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rngC);
  samplerC.setTestPredictors(xTest.data(), nTest);
  samplerC.setTestOffset(testOffset.data());

  ext_rng* rngD = makeSeededRng();
  ConstantLeafSampler samplerD(x.data(), y.data(), n, 2, w2.data(), nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rngD);
  samplerD.setTestPredictors(xTest.data(), nTest);

  std::vector<double> trainC(n * 5), trainD(n * 5);
  std::vector<double> testC(nTest * 5), testD(nTest * 5);
  Results resultsC, resultsD;
  resultsC.trainingFits = trainC.data();
  resultsC.testFits = testC.data();
  resultsD.trainingFits = trainD.data();
  resultsD.testFits = testD.data();
  samplerC.run(30, 5, resultsC);
  samplerD.run(30, 5, resultsD);

  check(trainC == trainD, "a test offset leaves training fits alone");
  bool shifted = true;
  for (size_t s = 0; s < 5; ++s)
    for (size_t i = 0; i < nTest; ++i)
      shifted &= testC[s * nTest + i] == testD[s * nTest + i] + testOffset[i];
  check(shifted, "a test offset shifts recorded test fits by itself");

  // clearing restores the unshifted fits, and the offset survives a
  // same-length predictor replacement
  samplerC.setTestOffset(nullptr);
  check(samplerC.data().testOffset == nullptr, "a null test offset clears");
  samplerC.setTestOffset(testOffset.data());
  samplerC.setTestPredictors(xTest.data(), nTest);
  check(samplerC.data().testOffset == testOffset.data(),
        "the test offset survives a predictor replacement");

  ext_rng_destroy(rngD);
  ext_rng_destroy(rngC);
  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);
  printf("ok: setWeights and test offsets\n");
}

static void testSetControlAndModel() {
  const size_t n = 200, nTest = 20;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::vector<double> xTest(nTest * 2);
  for (double& v : xTest) v = runif01();

  auto makeSeededRng = []() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 271828);
    return rng;
  };

  // setModel before any run is indistinguishable from creating with the new
  // model: fixed-k full swap
  double splitProbabilities[2] = {0.7, 0.3};
  SamplerOptions optionsA;
  optionsA.numTrees = 25;
  optionsA.k = 3.0;
  optionsA.nodeScale = 0.7;
  optionsA.base = 0.8;
  optionsA.power = 1.5;
  optionsA.birthOrDeathProbability = 0.6;
  optionsA.swapProbability = 0.1;
  optionsA.changeProbability = 0.3;
  optionsA.birthProbability = 0.4;
  optionsA.splitProbabilities = splitProbabilities;
  ext_rng* rngA = makeSeededRng();
  ConstantLeafSampler samplerA(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 5.0, 0.9, optionsA,
                          &rngA);

  SamplerOptions optionsB;
  optionsB.numTrees = 25;
  ext_rng* rngB = makeSeededRng();
  ConstantLeafSampler samplerB(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, optionsB, &rngB);
  ModelParameters model;
  model.base = 0.8;
  model.power = 1.5;
  model.birthOrDeathProbability = 0.6;
  model.swapProbability = 0.1;
  model.changeProbability = 0.3;
  model.birthProbability = 0.4;
  model.nodeScale = 0.7;
  model.k = 3.0;
  model.sigmaEstimate = 1.0;
  model.sigmaDf = 5.0;
  model.sigmaRawScale = 0.9;
  model.splitProbabilities = splitProbabilities;
  samplerB.setModel(model);

  std::vector<double> sigmaA(5), sigmaB(5), trainA(n * 5), trainB(n * 5);
  Results resultsA, resultsB;
  resultsA.sigma = sigmaA.data();
  resultsA.trainingFits = trainA.data();
  resultsB.sigma = sigmaB.data();
  resultsB.trainingFits = trainB.data();
  samplerA.run(30, 5, resultsA);
  samplerB.run(30, 5, resultsB);
  check(sigmaA == sigmaB && trainA == trainB,
        "setModel equals creation with the new model");

  // the same when swapping in the chi hyperprior on k
  SamplerOptions optionsC;
  optionsC.numTrees = 25;
  optionsC.updateK = true;
  optionsC.kHyperprior.degreesOfFreedom = 2.0;
  optionsC.kHyperprior.scale = 5.0;
  ext_rng* rngC = makeSeededRng();
  ConstantLeafSampler samplerC(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, optionsC, &rngC);

  ext_rng* rngD = makeSeededRng();
  ConstantLeafSampler samplerD(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, optionsB, &rngD);
  ModelParameters modelK;
  modelK.sigmaEstimate = 1.0;
  modelK.sigmaDf = 3.0;
  modelK.sigmaRawScale = 0.37804942330213542;
  modelK.updateK = true;
  modelK.kHyperprior.degreesOfFreedom = 2.0;
  modelK.kHyperprior.scale = 5.0;
  samplerD.setModel(modelK);

  std::vector<double> kC(5), kD(5);
  Results resultsC, resultsD;
  resultsC.sigma = sigmaA.data();
  resultsC.k = kC.data();
  resultsD.sigma = sigmaB.data();
  resultsD.k = kD.data();
  samplerC.run(30, 5, resultsC);
  samplerD.run(30, 5, resultsD);
  check(sigmaA == sigmaB && kC == kD,
        "setModel swaps in the k hyperprior");

  // tree storage toggles on and off between runs, the classic setControl's
  // keepTrees flip: saved predictions reproduce the recorded test fits
  samplerB.setTestPredictors(xTest.data(), nTest);
  check(samplerB.savedTreeCapacity() == 0, "storage starts off");
  samplerB.setTreeStorage(true, 4);
  check(samplerB.savedTreeCapacity() == 4 && samplerB.currentSampleNum() == 0,
        "enabling storage allocates the slots");

  std::vector<double> testFits(nTest * 4);
  Results keepResults;
  keepResults.testFits = testFits.data();
  samplerB.run(0, 4, keepResults);
  std::vector<double> predicted(nTest * 4);
  samplerB.predict(xTest.data(), nTest, 1, predicted.data());
  check(predicted == testFits,
        "post-toggle saved predictions equal the recorded test fits");

  samplerB.setTreeStorage(true, 4);
  check(samplerB.savedTreeCapacity() == 4,
        "an unchanged toggle preserves the storage");
  samplerB.setTreeStorage(false, 0);
  check(samplerB.savedTreeCapacity() == 0, "disabling storage frees it");
  std::vector<double> livePredictions(nTest);
  samplerB.predict(xTest.data(), nTest, 1, livePredictions.data());
  bool liveFinite = true;
  for (double v : livePredictions) liveFinite &= std::isfinite(v);
  check(liveFinite, "live predictions work after disabling storage");

  // setNumThin matches creating with the thinning rate
  SamplerOptions optionsE;
  optionsE.numTrees = 25;
  optionsE.numThin = 3;
  ext_rng* rngE = makeSeededRng();
  ConstantLeafSampler samplerE(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, optionsE, &rngE);
  ext_rng* rngF = makeSeededRng();
  ConstantLeafSampler samplerF(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, optionsB, &rngF);
  samplerF.setNumThin(3);
  samplerF.setNumThreads(4);  // min(numThreads, numChains) still runs inline

  std::vector<double> sigmaE(3), sigmaF(3);
  Results resultsE, resultsF;
  resultsE.sigma = sigmaE.data();
  resultsF.sigma = sigmaF.data();
  samplerE.run(2, 3, resultsE);
  samplerF.run(2, 3, resultsF);
  check(sigmaE == sigmaF, "setNumThin equals creation with the rate");

  // sums of squared residuals descale exactly: the last recorded sample's
  // fits are the current state
  std::vector<double> offset(n);
  for (size_t i = 0; i < n; ++i) offset[i] = 0.5 + 0.01 * static_cast<double>(i);
  SamplerOptions optionsG;
  optionsG.numTrees = 25;
  ext_rng* rngG = makeSeededRng();
  ConstantLeafSampler samplerG(x.data(), y.data(), n, 2, nullptr, offset.data(),
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, optionsG, &rngG);
  std::vector<double> train(n);
  Results resultsG;
  resultsG.trainingFits = train.data();
  samplerG.run(10, 1, resultsG);

  double manual = 0.0;
  for (size_t i = 0; i < n; ++i) {
    // recorded training fits include the offset (original-scale convention)
    double residual = y[i] - train[i];
    manual += residual * residual;
  }
  double reported = samplerG.sumOfSquaredResiduals(0);
  check(std::fabs(reported - manual) <= 1.0e-8 * manual,
        "sums of squared residuals descale to the original scale");

  ext_rng_destroy(rngG);
  ext_rng_destroy(rngF);
  ext_rng_destroy(rngE);
  ext_rng_destroy(rngD);
  ext_rng_destroy(rngC);
  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);
  printf("ok: setControl and setModel\n");
}

static void testMissingEndToEnd() {
  // a fit on data with NAs learns a signal carried by missingness, routes
  // NaN test rows, and its state round-trips bitwise
  const size_t n = 300, numSamples = 4;
  double na = std::nan("");
  std::vector<double> x(n * 2), y(n);
  std::vector<bool> missing(n);
  for (size_t i = 0; i < n; ++i) {
    missing[i] = runif01() < 0.3;
    x[i] = missing[i] ? na : runif01();
    x[i + n] = runif01();
    y[i] = (missing[i] ? 2.0 : 0.0) + 0.25 * x[i + n] +
           0.1 * (runif01() - 0.5);
  }

  SamplerOptions options;
  options.numTrees = 25;
  options.numChains = 1;
  options.keepTrees = true;
  options.numSamplesToStore = numSamples;

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 5150);
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);
  std::vector<double> sigma(numSamples), train(n * numSamples);
  Results results;
  results.sigma = sigma.data();
  results.trainingFits = train.data();
  sampler.run(150, numSamples, results);

  double missingMean = 0.0, observedMean = 0.0;
  size_t numMissing = 0;
  const double* lastFits = train.data() + n * (numSamples - 1);
  for (size_t i = 0; i < n; ++i) {
    if (missing[i]) { missingMean += lastFits[i]; ++numMissing; }
    else observedMean += lastFits[i];
  }
  missingMean /= static_cast<double>(numMissing);
  observedMean /= static_cast<double>(n - numMissing);
  check(missingMean - observedMean > 1.0,
        "the fit recovers a signal carried by missingness");

  // saved-tree prediction routes NaN rows to the missing side
  double xTest[] = {na, 0.5, 0.5, 0.5};  // column-major, two rows
  size_t capacity = sampler.savedTreeCapacity();
  std::vector<double> predictions(2 * capacity);
  sampler.predict(xTest, 2, 1, predictions.data());
  double missingFit = 0.0, observedFit = 0.0;
  for (size_t k = 0; k < capacity; ++k) {
    missingFit += predictions[2 * k];
    observedFit += predictions[2 * k + 1];
  }
  check(missingFit / static_cast<double>(capacity) -
          observedFit / static_cast<double>(capacity) > 1.0,
        "prediction routes NaN rows by the learned directions");

  // the state round trip carries the missing directions along
  SamplerStateData state;
  sampler.getState(state);
  ext_rng* rng2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng2, 999);
  ConstantLeafSampler restored(x.data(), y.data(), n, 2, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rng2);
  check(restored.setState(state, nullptr), "a state with missing directions restores");

  checkStructuralRoundTrip(state, restored,
                           "restored state reproduces the missing directions");

  ext_rng_destroy(rng);
  ext_rng_destroy(rng2);
  printf("ok: missing end to end\n");
}

// A column that holds one code comes to vary with an update that is taken, and
// not with one that is refused, by column or by whole matrix, nor with a state
// whose grid would part its values. Does not touch the shared generator.
static void testVariationRolledBack() {
  const std::size_t n = 100, p = 2;
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i);
    x[i + n] = i % 2 == 0 ? 1.0 : 2.0;
    y[i] = i < n / 2 ? -1.0 : 1.0;
  }
  // the second column's one cut lies above all its values
  const double above = 5.0, apart = 1.5;
  const double* const cuts[] = {&above};
  const double* const otherCuts[] = {&apart};
  const std::uint32_t one = 1;
  const std::size_t second = 1;
  std::vector<double> constant(x);
  std::fill(constant.begin() + n, constant.end(), 1.0);

  using S = Sampler<ConstantGaussianLeaf>;
  ext_rng* rngs[2];
  std::unique_ptr<S> samplers[2];
  SamplerOptions options;
  options.numTrees = 5;
  for (int k = 0; k < 2; ++k) {
    rngs[k] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[k], 11u);
    samplers[k] = std::make_unique<S>(
      constant.data(), y.data(), n, p, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rngs[k]);
  }
  S& sampler = *samplers[0];
  Results none;
  sampler.run(50, 0, none);
  auto varies = [&] { return sampler.data().hasVaried[1] != 0; };
  check(!varies() && sampler.data().hasVaried[0] != 0,
        "variation: the second column starts constant");

  // the first column made constant empties a leaf, so neither is taken
  std::vector<double> emptying(x);
  std::fill(emptying.begin(), emptying.begin() + n, 0.0);
  const std::size_t both[] = {1, 0};
  std::vector<double> swapped(emptying.begin() + n, emptying.end());
  swapped.insert(swapped.end(), emptying.begin(), emptying.begin() + n);
  check(sampler.updatePredictor(swapped.data(), both, 2, false, true) ==
            PredictorUpdateResult::rolledBack &&
          !varies(),
        "variation: a refused column update leaves the flag down");
  check(sampler.setPredictor(emptying.data(), false, true) ==
            PredictorUpdateResult::rolledBack &&
          !varies(),
        "variation: a refused whole-matrix update leaves the flag down");

  // a state on the grid that parts the values, installed over one that does
  // not; its trees split the first column, at other values than the ones held,
  // so the grid installed is the state's
  sampler.setCutPoints(cuts, &one, &second, 1, constant.data());
  check(sampler.updatePredictor(x.data() + n, &second, 1, false, false) ==
            PredictorUpdateResult::accepted &&
          !varies(),
        "variation: values under one code do not raise the flag");
  const double middle = 49.25;
  const double* const firstCuts[] = {&middle};
  const std::size_t first = 0;
  samplers[1]->setCutPoints(firstCuts, &one, &first, 1, constant.data());
  samplers[1]->setCutPoints(otherCuts, &one, &second, 1, constant.data());
  samplers[1]->run(50, 0, none);
  SamplerStateData parted;
  samplers[1]->getState(parted);
  check(sampler.setState(parted, x.data()) && !varies(),
        "variation: a state's grid leaves the flag as it was");
  check(sampler.updatePredictor(x.data() + n, &second, 1, false, true) ==
            PredictorUpdateResult::accepted &&
          varies(),
        "variation: an update that is taken raises the flag");

  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  printf("ok: a refused update leaves what has varied\n");
}

// The levels a factor has held go back with an update that is refused, by
// column or by whole matrix. New data without the last levels of an ordered
// factor leave no split on a cut past them, though missing values occupy its
// far side. Does not touch the shared generator.
static void testLevelsSeenRolledBack() {
  const std::size_t n = 120, p = 3;
  const double na = std::nan("");
  static const ColumnKind kinds[p] = {ColumnKind::numeric,
                                      ColumnKind::categorical,
                                      ColumnKind::orderedFactor};
  static const std::uint32_t counts[p] = {0, 8, 8};
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i);
    x[i + n] = static_cast<double>(i % 4);
    x[i + 2 * n] = i % 7 == 0 ? na : static_cast<double>(i % 6);
    y[i] = (i < n / 2 ? -1.0 : 1.0) + (i % 7 == 0 ? 3.0 : 0.0);
  }
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 11u);
  SamplerOptions options;
  options.numTrees = 10;
  options.predictors.columnTypes = kinds;
  options.predictors.categoryCounts = counts;
  auto sampler = std::make_unique<Sampler<ConstantGaussianLeaf>>(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0,
    3.0, 0.1, options, &rng);
  Results none;
  sampler->run(50, 0, none);
  using Seen = std::vector<std::vector<std::uint64_t>>;
  const Seen before = {{}, {0xfu}, {0x3fu}};
  check(sampler->data().levelsSeen == before, "levels held: the data's");

  // the first column made constant empties a leaf, so neither is taken
  std::vector<double> emptying(x);
  std::fill(emptying.begin(), emptying.begin() + n, 0.0);
  emptying[n + 3] = 7.0;
  emptying[2 * n + 3] = 7.0;
  const std::size_t all[] = {0, 1, 2}, factors[] = {1, 2};
  check(sampler->updatePredictor(emptying.data(), all, p, false, true) ==
            PredictorUpdateResult::rolledBack &&
          sampler->data().levelsSeen == before,
        "levels held: a refused column update adds none");
  check(sampler->setPredictor(emptying.data(), false, true) ==
            PredictorUpdateResult::rolledBack &&
          sampler->data().levelsSeen == before,
        "levels held: a refused whole-matrix update adds none");
  sampler->updatePredictor(emptying.data() + n, factors, 2, true, true);
  check(sampler->data().levelsSeen == Seen{{}, {0x8fu}, {0xbfu}},
        "levels held: an update that is taken adds its rows'");

  std::vector<double> fewer(x);
  for (std::size_t i = 0; i < n; ++i)
    if (i % 7 != 0) fewer[i + 2 * n] = static_cast<double>(i % 2);
  auto cutsPastSeen = [&]() {
    std::size_t count = 0;
    for (std::size_t t = 0; t < options.numTrees; ++t) {
      const auto& tree = sampler->chain(0).tree(t);
      std::vector<std::int32_t> splits;
      tree.fillNotBottom(0, splits);
      for (std::int32_t i : splits)
        count += tree.at(i).rule.variableIndex == 2 &&
                 tree.at(i).rule.splitIndex() > 0;
    }
    return count;
  };
  const bool hadSome = cutsPastSeen() > 0;
  check(sampler->setData(fewer.data(), y.data(), n, nullptr, nullptr, nullptr,
                         0) &&
          hadSome && cutsPastSeen() == 0,
        "levels held: new data merge a cut past the last level they hold");
  sampler->run(50, 0, none);
  check(cutsPastSeen() == 0, "levels held: and none is drawn there");

  sampler.reset();
  ext_rng_destroy(rng);
  printf("ok: a refused update adds no level held\n");
}

// A rejected subset update puts the column's missingness flag back: a
// replacement that brings a missing value into a complete column AND empties a
// leaf is rolled back, leaving the flags as an untouched twin's. An accepted
// one of the same kind, without the emptying, raises the flag. Own rng;
// restores the runif01 stream. testMissingFirstSeen holds the directions and
// the generators to the same.
static void testSubsetRollbackMissingness() {
  std::uint64_t savedRngState = rngState;
  const size_t n = 200;
  std::vector<double> x(n * 2), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = runif01();
    y[i] = (x[i] > 0.5 ? 2.0 : 0.0) + 0.1 * (runif01() - 0.5);
  }
  SamplerOptions options;
  options.numTrees = 10;
  options.numChains = 1;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 74);
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  Results none;
  sampler.run(100, 0, none);
  check(sampler.data().hasMissing[0] == 0,
        "subset rollback: the column starts complete");

  // a constant column empties a side of every split on it that the one missing
  // cell does not reach, and it reaches one split at most of a tree's two
  const auto splitsTwiceOnColumn = [&] {
    SamplerStateData state;
    sampler.getState(state);
    for (const std::vector<FlatNode>& tree : state.chains[0].forests[0].trees)
      if (std::count_if(tree.begin(), tree.end(), [](const FlatNode& node) {
            return node.variable == 0;
          }) > 1)
        return true;
    return false;
  };
  for (int sweep = 0; sweep < 1000 && !splitsTwiceOnColumn(); ++sweep)
    sampler.run(1, 0, none);
  check(splitsTwiceOnColumn(),
        "subset rollback: a tree splits on the column twice");
  std::vector<double> column(n, 0.5);
  column[3] = std::nan("");
  const size_t which = 0;
  check(sampler.updatePredictor(column.data(), &which, 1, false, false) ==
          PredictorUpdateResult::rolledBack,
        "subset rollback: an emptying update with a missing cell is refused");
  check(sampler.data().hasMissing[0] == 0,
        "subset rollback: the refused update leaves the column complete");

  // the same missing cell without the emptying is kept and flagged
  std::vector<double> kept(x.begin(), x.begin() + n);
  kept[3] = std::nan("");
  check(sampler.updatePredictor(kept.data(), &which, 1, false, false) ==
            PredictorUpdateResult::accepted &&
          sampler.data().hasMissing[0] != 0,
        "subset rollback: an accepted missing cell flags the column");

  ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: subset rollback missingness\n");
}

namespace {

// The fixture of the first-missing-value test: x0 numeric, x1 a 4-level
// factor, x2 numeric and never missing, x3 a 70-level factor whose rules
// hold pooled masks; two chains of mean and variance trees over a wrapped
// ring of kept draws.
struct FirstSeenSampler {
  static constexpr size_t n = 420, p = 4, numTrees = 20, numVarianceTrees = 12;
  static constexpr size_t numChains = 2, capacity = 6;
  std::vector<ext_rng*> rngs;
  std::unique_ptr<ConstantLeafSampler> sampler;

  FirstSeenSampler(const std::vector<double>& x, const std::vector<double>& y,
                   const std::uint8_t* seen = nullptr,
                   size_t storeCapacity = capacity) {
    static const ColumnKind kinds[p] = {
        ColumnKind::numeric, ColumnKind::categorical, ColumnKind::numeric,
        ColumnKind::categorical};
    for (size_t c = 0; c < numChains; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), 5150u + static_cast<std::uint32_t>(c));
    }
    SamplerOptions options;
    options.numTrees = numTrees;
    options.numVarianceTrees = numVarianceTrees;
    options.numChains = numChains;
    options.numThreads = 1;
    options.keepTrees = true;
    options.numSamplesToStore = storeCapacity;
    options.predictors.columnTypes = kinds;
    options.missingSeen = seen;
    sampler = std::make_unique<ConstantLeafSampler>(
        x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
        1.0, 3.0, 0.37804942330213542, options, rngs.data());
  }
  ~FirstSeenSampler() {
    sampler.reset();
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }
  ConstantLeafSampler& operator*() { return *sampler; }
  ConstantLeafSampler* operator->() { return sampler.get(); }
  SamplerStateData state() {
    SamplerStateData result;
    sampler->getState(result);
    return result;
  }
};

// The fixture's data, drawn from the runif01 stream: the complete matrix,
// the response, and the matrix with a missing value in x0, x1 and x3, in
// rows spread over the levels.
const size_t firstSeenHoles[3][3] = {
    {11, 150, 301}, {23, 164, 317}, {40, 181, 333}};
void makeFirstSeenData(std::vector<double>& x, std::vector<double>& y,
                       std::vector<double>& withMissing) {
  const size_t n = FirstSeenSampler::n;
  x.resize(n * FirstSeenSampler::p);
  y.resize(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[n + i] = static_cast<double>(i % 4);
    x[2 * n + i] = runif01();
    x[3 * n + i] = static_cast<double>(i % 70);
    y[i] = (x[i] > 0.5 ? 2.0 : 0.0) + (i % 4 < 2 ? -1.0 : 1.0) +
           (x[2 * n + i] > 0.4 ? 1.5 : 0.0) + (i % 70 < 30 ? 1.0 : -1.0) +
           (x[i] > 0.3 ? 0.6 : 0.1) * (runif01() - 0.5);
  }
  withMissing = x;
  const size_t holed[3] = {0, 1, 3};
  for (int k = 0; k < 3; ++k)
    for (size_t row : firstSeenHoles[k])
      withMissing[holed[k] * n + row] = std::nan("");
}

// A rule's record: its variable, its kind, the mask or zero, its direction.
FlatNode rule(int variable, FlatKind kind, std::uint64_t mask, bool right) {
  FlatNode node;
  node.variable = variable;
  setFlatKind(node, kind);
  node.mask = mask;
  if (right) node.flags |= flatMissingGoesRight;
  return node;
}

// How many rules of flat trees send a missing value right.
size_t numRight(const std::vector<std::vector<FlatNode>>& trees) {
  size_t count = 0;
  for (const std::vector<FlatNode>& tree : trees)
    for (const FlatNode& node : tree)
      count += (node.flags & flatMissingGoesRight) != 0 ? 1u : 0u;
  return count;
}

// The directions a first missing value draws over one flat tree, written
// from the rule and not from the engine: pre-order, a coin for every rule on
// a raised threshold column, and for a rule on a raised factor column only
// where a missing value reaches it under the coins drawn above it, the rule
// being sent left elsewhere. `reaches` is a byte per predictor. Returns the
// number of records consumed; `expected` receives one entry per rule on a
// raised column.
size_t replayFirstSight(const FlatNode* nodes, const bool* isFactor,
                        const std::uint8_t* raised,
                        std::vector<std::uint8_t> reaches, ext_rng* rng,
                        std::vector<std::uint8_t>& expected) {
  if (nodes[0].variable == invalidVariable) return 1;
  size_t j = static_cast<size_t>(nodes[0].variable);
  std::vector<std::uint8_t> onLeft(reaches), onRight(reaches);
  if (raised[j]) {
    bool draws = !isFactor[j] || reaches[j] != 0;
    bool right = draws && ext_rng_simulateBernoulli(rng, 0.5) == 1;
    expected.push_back(right ? 1 : 0);
    if (isFactor[j]) {
      onLeft[j] = reaches[j] != 0 && !right ? 1 : 0;
      onRight[j] = reaches[j] != 0 && right ? 1 : 0;
    }
  }
  size_t numOnLeft =
      replayFirstSight(nodes + 1, isFactor, raised, onLeft, rng, expected);
  size_t numOnRight = replayFirstSight(nodes + 1 + numOnLeft, isFactor, raised,
                                       onRight, rng, expected);
  return 1 + numOnLeft + numOnRight;
}

// The directions a state's rules on the raised columns hold, in the order
// the draw visits them for chain c: the live mean trees, the live variance
// trees, then each kept draw oldest first, its mean trees and its variance
// trees. `other`, when not null, receives the flags of every other rule.
std::vector<std::uint8_t> directionsHeld(const SamplerStateData& state,
                                         size_t c, const std::uint8_t* raised,
                                         const std::vector<size_t>& slots,
                                         std::vector<std::uint8_t>* other) {
  std::vector<std::uint8_t> held;
  auto read = [&](const std::vector<FlatNode>& tree) {
    for (const FlatNode& node : tree) {
      if (node.variable == invalidVariable) continue;
      std::uint8_t right = (node.flags & flatMissingGoesRight) != 0 ? 1 : 0;
      if (raised[static_cast<size_t>(node.variable)]) held.push_back(right);
      else if (other != nullptr) other->push_back(right);
    }
  };
  const ChainStateData& chain(state.chains[c]);
  const ForestStateData& forest(chain.forests[0]);
  size_t numTrees = FirstSeenSampler::numTrees;
  size_t numVarianceTrees = FirstSeenSampler::numVarianceTrees;
  for (const std::vector<FlatNode>& tree : forest.trees) read(tree);
  for (const std::vector<FlatNode>& tree : chain.varianceTrees) read(tree);
  for (size_t slot : slots) {
    for (size_t t = 0; t < numTrees; ++t)
      read(forest.savedTrees[slot * numTrees + t]);
    for (size_t j = 0; j < numVarianceTrees; ++j)
      read(chain.savedVarianceTrees[slot * numVarianceTrees + j]);
  }
  return held;
}

// What chain c's generator, in the state `before` holds it in, draws for the
// same rules in the same order, after `numScanned` rows of scan order where
// the update is row by row; `after` receives the generator's state past the
// draw.
std::vector<std::uint8_t> directionsDrawn(const SamplerStateData& before,
                                          size_t c, const std::uint8_t* raised,
                                          const std::vector<size_t>& slots,
                                          size_t numScanned,
                                          std::vector<unsigned char>& after) {
  static const bool isFactor[FirstSeenSampler::p] = {false, true, false, true};
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_readSerializedState(rng, before.chains[c].rngState.data());
  if (numScanned > 0) {
    std::vector<size_t> order(numScanned);
    ext_rng_drawPermutation(rng, order.data(), numScanned);
  }
  std::vector<std::uint8_t> expected;
  std::vector<std::uint8_t> reaches(FirstSeenSampler::p, 1);
  auto replay = [&](const std::vector<FlatNode>& tree) {
    replayFirstSight(tree.data(), isFactor, raised, reaches, rng, expected);
  };
  const ChainStateData& chain(before.chains[c]);
  const ForestStateData& forest(chain.forests[0]);
  size_t numTrees = FirstSeenSampler::numTrees;
  size_t numVarianceTrees = FirstSeenSampler::numVarianceTrees;
  for (const std::vector<FlatNode>& tree : forest.trees) replay(tree);
  for (const std::vector<FlatNode>& tree : chain.varianceTrees) replay(tree);
  for (size_t slot : slots) {
    for (size_t t = 0; t < numTrees; ++t)
      replay(forest.savedTrees[slot * numTrees + t]);
    for (size_t j = 0; j < numVarianceTrees; ++j)
      replay(chain.savedVarianceTrees[slot * numVarianceTrees + j]);
  }
  after.resize(ext_rng_getSerializedStateLength(rng));
  ext_rng_writeSerializedState(rng, after.data());
  ext_rng_destroy(rng);
  return expected;
}

}  // namespace

// A column's first missing value. Every rule already on the column, in the
// live mean and variance trees and in every kept draw, takes a direction from
// its chain's own generator: forced and unforced, by column and whole matrix,
// row by row and through setData, each held to the coins the generator gives
// in the order the draw is stated in, the generator left where those coins
// leave it, and rules on other columns untouched. A second missing value
// draws nothing. A refused update that brought a first one leaves the
// directions, the kept draws and the generators as they were. Filling the
// column lowers no flag and moves no direction; a sampler created with the
// flags holds them. Own generators; restores the runif01 stream.
static void testMissingFirstSeen() {
  std::uint64_t savedRngState = rngState;
  rngState = 0x51C7F1A5ull;
  const size_t n = FirstSeenSampler::n, p = FirstSeenSampler::p;
  const size_t numChains = FirstSeenSampler::numChains;
  const double na = std::nan("");
  std::vector<double> x, y, withMissing;
  makeFirstSeenData(x, y, withMissing);
  std::vector<double> moreMissing(withMissing);
  moreMissing[5] = na;
  moreMissing[n + 6] = na;
  moreMissing[3 * n + 7] = na;
  // the same holes beside an x2 that sends every row one way
  std::vector<double> emptying(withMissing);
  for (size_t i = 0; i < n; ++i) emptying[2 * n + i] = 0.5;
  const std::uint8_t raised[p] = {1, 1, 0, 1};
  const size_t holedAndConstant[4] = {0, 1, 3, 2};
  std::vector<double> emptyingBlock;
  for (size_t j : holedAndConstant)
    emptyingBlock.insert(emptyingBlock.end(), emptying.begin() + j * n,
                         emptying.begin() + (j + 1) * n);

  // every form starts from the same sampler: burned in, its ring wrapped
  Results none;
  auto fresh = [&](const std::uint8_t* seen = nullptr) {
    auto made = std::make_unique<FirstSeenSampler>(x, y, seen);
    (*made)->run(120, 10, none);
    return made;
  };
  auto slotsOf = [](ConstantLeafSampler& sampler) {
    std::vector<size_t> slots;
    for (size_t d = 0; d < sampler.filledSavedDraws(); ++d)
      slots.push_back(sampler.savedSlotForDraw(d));
    return slots;
  };
  auto twin = fresh();
  SamplerStateData start = twin->state();
  std::vector<size_t> slots = slotsOf(**twin);
  check(slots.size() == FirstSeenSampler::capacity && slots[0] != 0,
        "first seen: the ring of kept draws is full and wrapped");
  size_t numLive[2] = {0, 0}, numKept[2] = {0, 0}, numPooled = 0;
  bool noneRight = true;
  for (size_t c = 0; c < numChains; ++c) {
    const ChainStateData& chain(start.chains[c]);
    auto tally = [&](const std::vector<std::vector<FlatNode>>& trees,
                     size_t* counts, size_t which) {
      for (const std::vector<FlatNode>& tree : trees)
        for (const FlatNode& node : tree) {
          if (node.variable == invalidVariable) continue;
          noneRight = noneRight && (node.flags & flatMissingGoesRight) == 0;
          if (raised[static_cast<size_t>(node.variable)]) ++counts[which];
          if (node.variable == 3) ++numPooled;
        }
    };
    tally(chain.forests[0].trees, numLive, 0);
    tally(chain.forests[0].savedTrees, numKept, 0);
    tally(chain.varianceTrees, numLive, 1);
    tally(chain.savedVarianceTrees, numKept, 1);
  }
  bool flagsDown = true;
  for (std::uint8_t flag : (*twin)->data().hasMissing)
    flagsDown = flagsDown && flag == 0;
  check(flagsDown && noneRight && numLive[0] >= 20 && numLive[1] >= 4 &&
          numKept[0] >= 60 && numKept[1] >= 12 && numPooled >= 10,
        "first seen: the trees split on the columns and hold no direction");

  // refused: the holes arrive with an update that empties a leaf
  for (int form = 0; form < 2; ++form) {
    auto refused = fresh();
    PredictorUpdateResult result = form == 0
      ? (*refused)->updatePredictor(emptyingBlock.data(), holedAndConstant, 4,
                                    false, false)
      : (*refused)->setPredictor(emptying.data(), false, false);
    bool rolledBack = result == PredictorUpdateResult::rolledBack;
    bool flagsBack = (*refused)->data().hasMissing == (*twin)->data().hasMissing;
    SamplerStateData left = refused->state();
    bool generators = true;
    for (size_t c = 0; c < numChains; ++c)
      generators =
        generators && left.chains[c].rngState == start.chains[c].rngState;
    check(rolledBack && flagsBack && generators && statesAgree(start, left),
          form == 0
            ? "first seen: a refused column update leaves directions, kept "
              "draws and generators as they were"
            : "first seen: a refused whole-matrix update leaves directions, "
              "kept draws and generators as they were");
    // the pool words the draw took are given back with it
    bool poolsBack = true;
    for (size_t c = 0; c < numChains; ++c)
      for (size_t t = 0; t < FirstSeenSampler::numTrees; ++t)
        poolsBack = poolsBack &&
          (*refused)->chain(c).tree(t).maskPool.size() ==
            (*twin)->chain(c).tree(t).maskPool.size();
    check(poolsBack, "first seen: a refused update gives back its mask words");
  }

  // taken: each form against the coins its generators hold
  static const char* const forms[6] = {
      "forced by column", "forced whole matrix", "unforced by column",
      "unforced whole matrix", "setData", "row by row"};
  const size_t holedColumns[3] = {0, 1, 3};
  for (int form = 0; form < 6; ++form) {
    auto taken = fresh();
    ConstantLeafSampler& sampler(**taken);
    std::vector<double> block;
    for (size_t j : holedColumns)
      block.insert(block.end(), withMissing.begin() + j * n,
                   withMissing.begin() + (j + 1) * n);
    bool accepted = true;
    std::uint8_t raisedHere[p] = {1, 1, 0, 1};
    size_t numScanned = 0;
    if (form == 0 || form == 2)
      accepted = sampler.updatePredictor(block.data(), holedColumns, 3,
                                         form == 0, false) ==
                 PredictorUpdateResult::accepted;
    else if (form == 1 || form == 3)
      accepted = sampler.setPredictor(withMissing.data(), form == 1, false) ==
                 PredictorUpdateResult::accepted;
    else if (form == 4)
      accepted = sampler.setData(withMissing.data(), y.data(), n, nullptr,
                                 nullptr, nullptr, 0);
    else {
      // one column a session: the numeric one
      std::unique_ptr<bool[]> installed(new bool[n]);
      accepted = sampler.updatePredictorPerObservation(withMissing.data(), 0,
                                                       installed.get());
      for (size_t row : firstSeenHoles[0])
        accepted = accepted && installed[row];
      raisedHere[1] = raisedHere[3] = 0;
      numScanned = n;
    }
    SamplerStateData after = taken->state();
    bool flagsUp = true;
    for (size_t j = 0; j < p; ++j)
      flagsUp = flagsUp &&
        (sampler.data().hasMissing[j] != 0) == (raisedHere[j] != 0);
    bool asDrawn = true, othersKept = true, generators = true, mixed = true;
    for (size_t c = 0; c < numChains; ++c) {
      std::vector<unsigned char> generatorAfter;
      std::vector<std::uint8_t> othersBefore, othersAfter;
      std::vector<std::uint8_t> expected = directionsDrawn(
        start, c, raisedHere, slots, c == 0 ? numScanned : 0, generatorAfter);
      std::vector<std::uint8_t> held =
        directionsHeld(after, c, raisedHere, slots, &othersAfter);
      directionsHeld(start, c, raisedHere, slots, &othersBefore);
      asDrawn = asDrawn && held == expected;
      othersKept = othersKept && othersAfter == othersBefore;
      generators = generators && after.chains[c].rngState == generatorAfter;
      size_t numRight = 0;
      for (std::uint8_t right : held) numRight += right;
      mixed = mixed && numRight > 0 && numRight < held.size();
    }
    std::string label = std::string("first seen, ") + forms[form] + ": ";
    check(accepted && flagsUp, (label + "taken, the flags raised").c_str());
    check(asDrawn && mixed,
          (label + "live and kept rules hold the coins of their chain's "
                   "generator, in order").c_str());
    check(othersKept && generators,
          (label + "no other rule moves and the generator ends past the "
                   "coins").c_str());
    check(restoresExactly(sampler, after, form == 4 ? withMissing.data()
                                                    : nullptr),
          (label + "the sampler restores its own state").c_str());

    // a second missing value in each column draws nothing, and filling the
    // columns lowers no flag and moves no direction
    if (form == 5) continue;
    std::vector<std::uint8_t> flags(sampler.data().hasMissing);
    bool second = form == 4
      ? sampler.setData(moreMissing.data(), y.data(), n, nullptr, nullptr,
                        nullptr, 0)
      : sampler.setPredictor(moreMissing.data(), form < 2, false) ==
          PredictorUpdateResult::accepted;
    SamplerStateData again = taken->state();
    bool nothingDrawn = second;
    for (size_t c = 0; c < numChains; ++c)
      nothingDrawn = nothingDrawn &&
        again.chains[c].rngState == after.chains[c].rngState &&
        directionsHeld(again, c, raisedHere, slots, nullptr) ==
          directionsHeld(after, c, raisedHere, slots, nullptr);
    check(nothingDrawn,
          (label + "a second missing value draws nothing").c_str());
    bool filledIn = form == 4
      ? sampler.setData(x.data(), y.data(), n, nullptr, nullptr, nullptr, 0)
      : sampler.setPredictor(x.data(), true, false) ==
          PredictorUpdateResult::accepted;
    SamplerStateData filled = taken->state();
    bool keptAll = filledIn && sampler.data().hasMissing == flags;
    size_t liveRight = 0;
    for (size_t c = 0; c < numChains; ++c) {
      keptAll = keptAll &&
        filled.chains[c].rngState == after.chains[c].rngState &&
        sameFlatTrees(filled.chains[c].forests[0].savedTrees,
                      again.chains[c].forests[0].savedTrees) &&
        sameFlatTrees(filled.chains[c].savedVarianceTrees,
                      again.chains[c].savedVarianceTrees);
      for (const std::vector<FlatNode>& tree : filled.chains[c].forests[0].trees)
        for (const FlatNode& node : tree)
          liveRight += (node.flags & flatMissingGoesRight) != 0 ? 1u : 0u;
    }
    check(keptAll && liveRight > 0 &&
            restoresExactly(sampler, filled, form == 4 ? x.data() : nullptr),
          (label + "filling the columns keeps the flags and the directions")
            .c_str());
    if (form != 1) continue;
    // a sampler created over the filled rows with those flags holds them, and
    // takes the state as its own
    FirstSeenSampler created(x, y, flags.data());
    check(created->data().hasMissing == flags &&
            restoresExactly(*created, filled, x.data()),
          "first seen: a sampler created with the flags holds them and takes "
          "the filled sampler's state unaltered");
  }

  rngState = savedRngState;
  printf("ok: a column's first missing value (%zu live and %zu kept mean "
         "rules, %zu and %zu variance rules on the columns)\n",
         numLive[0], numKept[0], numLive[1], numKept[1]);
}

// A state records the columns that could hold a missing value where it was
// stored, the store's flags and not its content. Installed into a sampler
// where a further column can, every rule on that column, live and kept,
// takes the direction a first missing value would have drawn for it, from
// the state's own generators: the state stored before one whole-matrix
// update that raised the columns, installed after it, is the state that
// update left, into a store of its own size or another and on two forests.
// A state with no record draws nothing. A kept rule that splits the missing
// value alone takes no coin from either draw. A state without generator
// bytes draws from the chain's position, and a decline or a refusal after
// the draw leaves the sampler, generators included. No state raises a flag.
// Own generators; restores the runif01 stream.
static void testStateMissingRecord() {
  std::uint64_t savedRngState = rngState;
  rngState = 0x51C7F1A5ull;
  const size_t p = FirstSeenSampler::p, numChains = FirstSeenSampler::numChains;
  const size_t numTrees = FirstSeenSampler::numTrees;
  const size_t numVarianceTrees = FirstSeenSampler::numVarianceTrees;
  const size_t capacity = FirstSeenSampler::capacity;
  std::vector<double> x, y, withMissing;
  makeFirstSeenData(x, y, withMissing);
  const std::vector<std::uint8_t> noFlags(p, 0), flags = {1, 1, 0, 1};
  Results none;
  // burned in, its ring wrapped; `holed` after the update that brings the
  // missing values, unforced and taken
  auto fresh = [&](bool holed,
                   size_t storeCapacity = FirstSeenSampler::capacity) {
    auto made =
      std::make_unique<FirstSeenSampler>(x, y, nullptr, storeCapacity);
    (*made)->run(120, 10, none);
    if (holed)
      check((*made)->setPredictor(withMissing.data(), false, false) ==
              PredictorUpdateResult::accepted,
            "missing record: the update that brings the values is taken");
    return made;
  };
  using Trees = std::vector<std::vector<FlatNode>>;
  auto draws = [](const Trees& trees, size_t first, size_t count) {
    return Trees(trees.begin() + first, trees.begin() + first + count);
  };

  auto source = fresh(false);
  const SamplerStateData before = source->state();
  check((*source)->setPredictor(withMissing.data(), false, false) ==
          PredictorUpdateResult::accepted,
        "missing record: the update that brings the values is taken");
  const SamplerStateData after = source->state();
  bool drewEverywhere = true;
  for (size_t c = 0; c < numChains; ++c) {
    const ChainStateData& chain(after.chains[c]);
    drewEverywhere = drewEverywhere && numRight(chain.forests[0].trees) > 0 &&
      numRight(chain.varianceTrees) > 0 &&
      numRight(chain.forests[0].savedTrees) > 0 &&
      numRight(chain.savedVarianceTrees) > 0 &&
      numRight(before.chains[c].forests[0].savedTrees) == 0;
  }
  (*source)->setPredictor(x.data(), true, false);
  check(before.missingColumns == noFlags && after.missingColumns == flags &&
          source->state().missingColumns == flags,
        "missing record: a state holds the store's flags, whatever the "
        "columns then hold");
  check(drewEverywhere && before.currentSampleNum % capacity != 0,
        "missing record: the update drew in every block of each chain, over "
        "a wrapped ring");

  // the state from before the values, installed after them
  {
    auto sampler = fresh(true);
    bool clean = installsClean(**sampler, before);
    check(clean && samplerStatesAgree(sampler->state(), after),
          "missing record: the earlier state installs clean as the state the "
          "update left, trees, kept draws and generators");
    check(restoresExactly(**sampler, after),
          "missing record: a state that records the columns draws nothing");

    // into a store of four: every recorded draw draws, then the newest go in
    auto small = fresh(true, 4);
    clean = installsClean(**small, before);
    SamplerStateData got = small->state();
    bool asDrawn = clean;
    for (size_t c = 0; c < numChains; ++c) {
      const ChainStateData& a(got.chains[c]);
      const ChainStateData& b(after.chains[c]);
      asDrawn = asDrawn && a.rngState == b.rngState &&
        sameFlatTrees(a.forests[0].trees, b.forests[0].trees) &&
        sameFlatTrees(a.varianceTrees, b.varianceTrees);
      for (size_t d = 0; d < 4; ++d) {
        size_t slot = (after.currentSampleNum + capacity - 4 + d) % capacity;
        asDrawn = asDrawn &&
          sameFlatTrees(
            draws(a.forests[0].savedTrees, d * numTrees, numTrees),
            draws(b.forests[0].savedTrees, slot * numTrees, numTrees)) &&
          sameFlatTrees(
            draws(a.savedVarianceTrees, d * numVarianceTrees, numVarianceTrees),
            draws(b.savedVarianceTrees, slot * numVarianceTrees,
                  numVarianceTrees));
      }
    }
    check(asDrawn, "missing record: a store of another size keeps the newest "
                   "draws as the state's own ring drew them");
  }

  // no record, and a record of another length
  {
    auto sampler = fresh(true);
    SamplerStateData unrecorded(before), shorter(before);
    unrecorded.missingColumns.clear();
    shorter.missingColumns.pop_back();
    bool refused = refusesUntouched(**sampler, shorter);
    bool clean = installsClean(**sampler, unrecorded);
    check(refused && clean && statesAgree(sampler->state(), before),
          "missing record: a record of another length is refused, and a "
          "state with none installs as stored, its generators too");
  }

  // a sampler that has never seen the columns missing takes no flag from a
  // state that has, and no draw
  {
    auto complete = fresh(false);
    bool declined = declinesUntouched(**complete, after);
    bool forced = restoresAltered(**complete, after);
    check(declined && forced && (*complete)->data().hasMissing == noFlags &&
            complete->state().missingColumns == noFlags,
          "missing record: a state raises no flag");
  }

  // a state without generator bytes draws from the chain's own position,
  // which a declined one leaves; a decline and a refusal after the draw
  // leave the sampler, generators and grid included
  {
    SamplerStateData bare(before), positioned(before), dirty(before);
    SamplerStateData broken(before);
    for (size_t c = 0; c < numChains; ++c) {
      bare.chains[c].rngState.clear();
      positioned.chains[c].rngState = after.chains[c].rngState;
    }
    // a direction on x2, which no sampler here has seen missing, and a split
    // value off the grid, which builds on none
    bool marked = false, moved = false;
    for (std::vector<FlatNode>& tree : dirty.chains[1].forests[0].trees)
      for (FlatNode& node : tree)
        if (node.variable == 2 && !marked) {
          node.flags |= flatMissingGoesRight;
          marked = true;
        }
    for (std::vector<FlatNode>& tree : broken.chains[1].forests[0].trees)
      for (FlatNode& node : tree)
        if (node.variable == 0 && !moved) {
          node.value += 1e-7;
          moved = true;
        }
    SamplerStateData bareDirty(dirty);
    for (ChainStateData& chain : bareDirty.chains) chain.rngState.clear();
    auto a = fresh(true), b = fresh(true), c = fresh(true);
    bool clean = installsClean(**a, bare) && installsClean(**b, positioned);
    SamplerStateData fromOwn = a->state();
    check(clean && samplerStatesAgree(fromOwn, b->state()) &&
            fromOwn.chains[0].rngState != after.chains[0].rngState &&
            !sameFlatTrees(fromOwn.chains[0].forests[0].savedTrees,
                           after.chains[0].forests[0].savedTrees),
          "missing record: a state without generator bytes draws from the "
          "chain's position and leaves it past the coins");
    check(marked && declinesUntouched(**c, bareDirty) &&
            declinesUntouched(**c, dirty) && restoresAltered(**c, dirty),
          "missing record: a state declined after the draw leaves the "
          "generators, with bytes of its own or without");
    check(moved && refusesUntouched(**c, broken),
          "missing record: a state refused after the draw leaves the "
          "generators");
    // a rule with no children, in each block of trees, and a mask block one
    // entry short, allocated at that length: the draw, which walks by the
    // records alone, is not made. The form check refuses each either way,
    // so only the sanitizer builds hold that the draw stayed out: made, it
    // reads past the block's end
    const std::vector<FlatNode> childless(
      1, rule(0, FlatKind::ordinal, 0, false));
    bool unwalked = true;
    for (int block = 0; block < 5; ++block) {
      SamplerStateData truncated(before);
      ChainStateData& chain(truncated.chains[1]);
      auto& masks(chain.forests[0].treeMasks);
      if (block == 0) chain.forests[0].trees.back() = childless;
      else if (block == 1) chain.forests[0].savedTrees.back() = childless;
      else if (block == 2) chain.varianceTrees.back() = childless;
      else if (block == 3) chain.savedVarianceTrees.back() = childless;
      else masks = std::vector<std::vector<std::uint64_t>>(masks.begin(),
                                                           masks.end() - 1);
      unwalked = unwalked && refusesUntouched(**c, truncated);
    }
    check(unwalked && !before.chains[1].forests[0].treeMasks.empty(),
          "missing record: a state the draw cannot walk is refused, whichever "
          "block of trees or masks it fails in");
  }

  // The verdict is read off the drawn sides. One rule, on x0 beneath every
  // value but a row's that the update then takes away, in a state stored
  // before it: sent left, the rows missing x0 hold the left leaf and the
  // state is clean; sent right, no row does, and it is declined and
  // repaired. The coin is the chain's first, by the generator the state names
  {
    std::vector<double> low(x);
    low[firstSeenHoles[0][0]] = -5.0;
    FirstSeenSampler sampler(low, y);
    SamplerStateData lone = sampler.state();
    FlatNode below = rule(0, FlatKind::ordinal, 0, false);
    below.value = lone.cutPoints[0][0];
    lone.chains[0].forests[0].trees[0] = {below, FlatNode(), FlatNode()};
    bool asDrawn = below.value > -5.0 && below.value < 0.0 &&
      sampler->setPredictor(withMissing.data(), true, false) ==
        PredictorUpdateResult::accepted;
    bool emptied = false, keptLeft = false;
    // sixteen positions of one generator, among which both sides come up
    FirstSeenSampler positions(x, y);
    for (int i = 0; i < 16; ++i) {
      positions->run(1, 0, none);
      lone.chains[0].rngState = positions.state().chains[0].rngState;
      std::vector<unsigned char> unused;
      bool right =
        directionsDrawn(lone, 0, flags.data(), {}, 0, unused)[0] != 0;
      asDrawn = asDrawn && restoresWithStatus(*sampler, lone, nullptr, right);
      (right ? emptied : keptLeft) = true;
    }
    check(asDrawn && emptied && keptLeft,
          "missing record: a state is judged with the sides drawn for it");
  }

  // Kept rules that split the missing value alone, which only another
  // sampler's state brings to a column never missing: one on x1 over a rule
  // out of a missing value's reach and one in it, a second beneath the rule
  // out of reach and so out of reach itself, and a pooled one on x3.
  // Beside a twin whose kept draw holds the one rule in reach and a bare
  // leaf, both draws leave the same generators and every other rule alike:
  // the first-sight draw's kept loop (form 0) and the completion (form 1)
  {
    const FlatNode leaf{};
    const FlatNode alone = rule(1, FlatKind::categoricalInline, 0, true);
    const FlatNode inReach = rule(1, FlatKind::categoricalInline, 5, false);
    const FlatNode outOfReach = rule(1, FlatKind::categoricalInline, 3, false);
    FlatNode pooledAlone = rule(3, FlatKind::categoricalPooled, 0, true);
    pooledAlone.numMaskWords = 2;
    const std::vector<FlatNode> nested = {alone, outOfReach, alone, leaf, leaf,
                                          leaf, inReach, leaf, leaf};
    size_t slot =
      (before.currentSampleNum + capacity - before.recordedDraws) % capacity;
    auto withHandTrees = [&](bool exempt) {
      SamplerStateData state(before);
      for (ChainStateData& chain : state.chains) {
        ForestStateData& forest(chain.forests[0]);
        size_t first = slot * numTrees;
        forest.savedTrees[first] =
          exempt ? nested : std::vector<FlatNode>{inReach, leaf, leaf};
        forest.savedTreeMasks[first].clear();
        forest.savedTrees[first + 1] =
          exempt ? std::vector<FlatNode>{pooledAlone, leaf, leaf}
                 : std::vector<FlatNode>{leaf};
        forest.savedTreeMasks[first + 1].assign(exempt ? 2 : 0, 0);
      }
      return state;
    };
    const SamplerStateData exempt = withHandTrees(true);
    const SamplerStateData plain = withHandTrees(false);
    for (int form = 0; form < 2; ++form) {
      SamplerStateData got[2];
      bool installed = true;
      for (int k = 0; k < 2; ++k) {
        auto sampler = fresh(form == 1);
        installed = installed &&
          installsClean(**sampler, k == 0 ? exempt : plain) &&
          (form == 1 ||
           (*sampler)->setPredictor(withMissing.data(), false, false) ==
             PredictorUpdateResult::accepted);
        got[k] = sampler->state();
      }
      bool kept = installed;
      for (size_t c = 0; c < numChains; ++c) {
        ForestStateData& forest(got[0].chains[c].forests[0]);
        const ForestStateData& twin(got[1].chains[c].forests[0]);
        size_t first = slot * numTrees;
        const std::vector<FlatNode>& tree(forest.savedTrees[first]);
        // the rule in reach holds the twin's coin, the others what they held
        kept = kept && tree.size() == 9 &&
          tree[0].flags == alone.flags && tree[1].flags == outOfReach.flags &&
          tree[2].flags == alone.flags &&
          tree[6].flags == twin.savedTrees[first][0].flags &&
          forest.savedTrees[first + 1][0].flags == pooledAlone.flags;
        forest.savedTrees[first] = twin.savedTrees[first];
        forest.savedTrees[first + 1] = twin.savedTrees[first + 1];
        forest.savedTreeMasks[first + 1].clear();
      }
      check(kept && samplerStatesAgree(got[0], got[1]) &&
              numRight(got[1].chains[0].forests[0].savedTrees) > 0,
            form == 0
              ? "missing record: a first missing value takes no coin for a "
                "kept rule that splits the missing value alone"
              : "missing record: nor does an install that draws");
    }
  }

  // two forests: each forest's rules, live and kept, as the update drew them
  {
    const size_t n = FirstSeenSampler::n;
    static const ColumnKind kinds[p] = {
        ColumnKind::numeric, ColumnKind::categorical, ColumnKind::numeric,
        ColumnKind::categorical};
    std::vector<double> z(n);
    for (size_t i = 0; i < n; ++i) z[i] = i % 2 == 0 ? 1.0 : 0.0;
    SamplerOptions options;
    options.keepTrees = true;
    options.numSamplesToStore = capacity;
    options.predictors.columnTypes = kinds;
    AmplitudeSpec spec;
    spec.mu.numTrees = 12;
    spec.tau.numTrees = 8;
    spec.z = z.data();
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 6161u);
    {
      Sampler<ConstantGaussianLeaf> sampler(
        x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
        0.37804942330213542, options, spec, &rng);
      sampler.run(120, 10, none);
      SamplerStateData earlier, later, got;
      sampler.getState(earlier);
      bool taken = sampler.setPredictor(withMissing.data(), false, false) ==
                   PredictorUpdateResult::accepted;
      sampler.getState(later);
      bool clean = installsClean(sampler, earlier);
      sampler.getState(got);
      bool drew = true;
      for (const ForestStateData& forest : later.chains[0].forests)
        drew = drew && numRight(forest.trees) > 0 &&
               numRight(forest.savedTrees) > 0;
      check(taken && clean && drew && samplerStatesAgree(got, later),
            "missing record: on two forests the earlier state installs as "
            "the state the update left");
    }
    ext_rng_destroy(rng);
  }

  rngState = savedRngState;
  printf("ok: a state's record of the columns that could hold a missing "
         "value\n");
}

// A warm start from a donor whose record of missable columns lacks one this
// sampler can hold a missing value in. Every rule on such a column in the
// trees a chain takes draws its direction from that chain's own generator,
// its mean trees in order and then its variance trees: two chains given one
// donor draw hold the coins of their own generators and so differ. A rule
// that splits the missing value alone takes no coin. A donor with no record,
// or whose record names the columns, draws nothing, and a start refused
// after the draw leaves trees and generators as they were. Own generators;
// restores the runif01 stream.
static void testWarmStartMissingDirections() {
  std::uint64_t savedRngState = rngState;
  rngState = 0x51C7F1A5ull;
  const size_t p = FirstSeenSampler::p, numChains = FirstSeenSampler::numChains;
  const size_t numTrees = FirstSeenSampler::numTrees;
  const size_t numVarianceTrees = FirstSeenSampler::numVarianceTrees;
  std::vector<double> x, y, withMissing;
  makeFirstSeenData(x, y, withMissing);
  const std::uint8_t raised[p] = {1, 1, 0, 1};
  using Trees = std::vector<std::vector<FlatNode>>;
  Results none;
  FirstSeenSampler grown(x, y);
  grown->run(120, 10, none);
  const SamplerStateData donor = grown.state();
  // every chain from the oldest kept draw of the donor's first chain
  size_t slot = grown->savedSlotForDraw(0);
  const std::vector<std::pair<size_t, int>> map(
    numChains, {size_t(0), static_cast<int>(slot)});
  const ForestStateData& kept(donor.chains[0].forests[0]);
  const Trees meanTrees(kept.savedTrees.begin() + slot * numTrees,
                        kept.savedTrees.begin() + (slot + 1) * numTrees);
  const Trees varianceTrees(
    donor.chains[0].savedVarianceTrees.begin() + slot * numVarianceTrees,
    donor.chains[0].savedVarianceTrees.begin() +
      (slot + 1) * numVarianceTrees);

  // a recipient that can hold a missing value in the three columns and
  // holds none, so that no direction moves a row and nothing collapses
  {
    FirstSeenSampler recipient(x, y, raised);
    SamplerStateData given = recipient.state();
    bool ok = recipient->installForests(donor, map, x.data()) ==
      WarmStartResult::ok;
    SamplerStateData got = recipient.state();
    bool asDrawn = ok, generators = ok, othersKept = ok, mixed = ok;
    std::vector<std::uint8_t> held[2];
    for (size_t c = 0; c < numChains; ++c) {
      // the trees the chain is given, under its own generator
      given.chains[c].forests[0].trees = meanTrees;
      given.chains[c].varianceTrees = varianceTrees;
      std::vector<unsigned char> generatorAfter;
      std::vector<std::uint8_t> othersBefore, othersAfter;
      std::vector<std::uint8_t> expected =
        directionsDrawn(given, c, raised, {}, 0, generatorAfter);
      held[c] = directionsHeld(got, c, raised, {}, &othersAfter);
      directionsHeld(given, c, raised, {}, &othersBefore);
      asDrawn = asDrawn && held[c] == expected;
      generators = generators && got.chains[c].rngState == generatorAfter;
      othersKept = othersKept && othersAfter == othersBefore;
      size_t right = 0;
      for (std::uint8_t side : held[c]) right += side;
      mixed = mixed && 4 * right > held[c].size() &&
              4 * right < 3 * held[c].size() &&
              numRight(got.chains[c].varianceTrees) > 0;
    }
    check(asDrawn && mixed && held[0] != held[1],
          "warm start: each chain's rules hold the coins of its own "
          "generator, mean trees and then variance trees");
    check(generators && othersKept,
          "warm start: no other rule moves and each generator ends past its "
          "coins");
  }

  // nothing to draw, and a start refused after the draw
  {
    SamplerStateData unrecorded(donor), agreeing(donor), broken(donor);
    SamplerStateData shorter(donor);
    unrecorded.missingColumns.clear();
    agreeing.missingColumns.assign(raised, raised + p);
    shorter.missingColumns.pop_back();
    bool moved = false;
    for (size_t t = slot * numTrees; t < (slot + 1) * numTrees; ++t)
      for (FlatNode& node : broken.chains[0].forests[0].savedTrees[t])
        if (node.variable == 0 && !moved) {
          node.value += 1e-7;
          moved = true;
        }
    bool undrawn = true;
    for (const SamplerStateData* state : {&unrecorded, &agreeing}) {
      FirstSeenSampler recipient(x, y, raised);
      SamplerStateData before = recipient.state();
      undrawn = undrawn &&
        recipient->installForests(*state, map, x.data()) == WarmStartResult::ok;
      SamplerStateData after = recipient.state();
      for (size_t c = 0; c < numChains; ++c)
        undrawn = undrawn &&
          after.chains[c].rngState == before.chains[c].rngState &&
          numRight(after.chains[c].forests[0].trees) == 0 &&
          numRight(after.chains[c].varianceTrees) == 0 &&
          sameFlatTrees(after.chains[c].forests[0].trees, meanTrees);
    }
    check(undrawn, "warm start: a donor with no record, or one that names "
                   "the columns, draws nothing");
    FirstSeenSampler recipient(x, y, raised);
    SamplerStateData before = recipient.state();
    bool refused =
      recipient->installForests(broken, map, x.data()) ==
        WarmStartResult::rebuildFailed &&
      recipient->installForests(shorter, map, x.data()) ==
        WarmStartResult::shapeMismatch;
    check(moved && refused && samplerStatesAgree(before, recipient.state()),
          "warm start: a start refused after the draw leaves trees and "
          "generators");
  }

  // a rule that splits the missing value alone, in the donor's kept draw:
  // over a rule on its column, out of a missing value's reach, and pooled.
  // Beside a twin whose draw holds two leaves in their place the generators
  // end alike. The recipient holds missing values, so the rules stand
  {
    const FlatNode leaf{};
    const FlatNode alone = rule(1, FlatKind::categoricalInline, 0, true);
    const FlatNode beneath = rule(1, FlatKind::categoricalInline, 3, false);
    FlatNode pooledAlone = rule(3, FlatKind::categoricalPooled, 0, true);
    pooledAlone.numMaskWords = 2;
    SamplerStateData got[2];
    bool installed = true;
    for (int k = 0; k < 2; ++k) {
      SamplerStateData state(donor);
      ForestStateData& forest(state.chains[0].forests[0]);
      size_t first = slot * numTrees;
      forest.savedTrees[first] =
        k == 0 ? std::vector<FlatNode>{alone, beneath, leaf, leaf, leaf}
               : std::vector<FlatNode>{leaf};
      forest.savedTreeMasks[first].clear();
      forest.savedTrees[first + 1] =
        k == 0 ? std::vector<FlatNode>{pooledAlone, leaf, leaf}
               : std::vector<FlatNode>{leaf};
      forest.savedTreeMasks[first + 1].assign(k == 0 ? 2 : 0, 0);
      FirstSeenSampler recipient(withMissing, y);
      installed = installed &&
        recipient->installForests(state, map, withMissing.data()) ==
          WarmStartResult::ok;
      got[k] = recipient.state();
    }
    bool kept = installed;
    for (size_t c = 0; c < numChains; ++c) {
      const Trees& trees(got[0].chains[c].forests[0].trees);
      const Trees& twin(got[1].chains[c].forests[0].trees);
      kept = kept && trees[0].size() == 5 && trees[0][0].flags == alone.flags &&
        trees[0][1].flags == beneath.flags && trees[1].size() == 3 &&
        trees[1][0].flags == pooledAlone.flags &&
        got[0].chains[c].rngState == got[1].chains[c].rngState &&
        sameFlatTrees(Trees(trees.begin() + 2, trees.end()),
                      Trees(twin.begin() + 2, twin.end())) &&
        numRight(twin) > 0;
    }
    check(kept, "warm start: a rule that splits the missing value alone "
                "keeps its direction and takes no coin");
  }

  rngState = savedRngState;
  printf("ok: a warm start draws the directions its donor's trees lack\n");
}

// BCF two-forest sampler: creation, a short run moving both forests, sane
// glue (finite, b0 != b1), setTreatment refresh. Statistical validation is
// benchmarks/R/bcf-exact.R; this is sanity only.
static void testBCFTwoForest(ext_rng* rng) {
  const size_t n = 400, p = 3;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    z[i] = runif01() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + 2 * n];
    y[i] = mu + z[i] * tau + 0.2 * (runif01() - 0.5);
  }

  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = 50; spec.mu.base = 0.95; spec.mu.power = 2.0;
  spec.tau.numTrees = 25; spec.tau.base = 0.25; spec.tau.power = 3.0;
  spec.z = z.data();

  Sampler<ConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &rng);
  check(sampler.numForests() == 2, "BCF builds two forests");

  // the first training rows again, with their treatment
  const size_t nTest = 40;
  std::vector<double> xTest(nTest * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < nTest; ++i)
      xTest[i + j * nTest] = x[i + j * n];
  sampler.setTestPredictors(xTest.data(), nTest);
  const std::vector<double> testTreatment = treatmentIndicators(z.data(), nTest);
  sampler.setTestBasis(1, testTreatment.data(), 2);

  const size_t numBurnIn = 200, numSamples = 200;
  std::vector<double> sigma(numSamples), fits(n * numSamples),
    testFits(nTest * numSamples);
  Results results;
  results.sigma = sigma.data();
  results.trainingFits = fits.data();
  results.testFits = testFits.data();
  sampler.run(numBurnIn, numSamples, results);

  double worstTestFit = 0.0;
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < nTest; ++i)
      worstTestFit = std::max(
        worstTestFit, std::fabs(testFits[i + s * nTest] - fits[i + s * n]));
  check(worstTestFit < 1.0e-12, "BCF test fits are the training rows' own");

  std::vector<double> muFits(n), tauFits(n);
  sampler.forestTotalFits(0, 0, muFits.data());
  sampler.forestTotalFits(0, 1, tauFits.data());
  double muSS = 0.0, tauSS = 0.0;
  for (size_t i = 0; i < n; ++i) {
    muSS += muFits[i] * muFits[i];
    tauSS += tauFits[i] * tauFits[i];
  }
  check(muSS > 0.0 && tauSS > 0.0, "both BCF forests move off zero");

  double a, b0, b1;
  bool haveGlue = TestPeer::bcfGlue(sampler.chain(0), a, b0, b1);
  check(haveGlue && std::isfinite(a) && std::isfinite(b0) &&
          std::isfinite(b1),
        "BCF glue is finite");
  check(b0 != b1, "BCF treatment scales separate");

  bool sane = true;
  for (size_t i = 0; i < n * numSamples && sane; ++i)
    sane = std::isfinite(fits[i]);
  for (size_t s = 0; s < numSamples && sane; ++s) sane = sigma[s] > 0.0;
  check(sane, "BCF fits finite and sigma positive");

  // The final recorded training fits must be the fitScale * (a * mu + b_z * tau)
  // + shift blend, not the bare mu forest: recover the shift from one row and
  // confirm the linear structure over the rest against the current per-forest
  // fits and glue (the last sample reflects the post-run state).
  double fitScale = sampler.fitScale();
  const double* lastFit = fits.data() + (numSamples - 1) * n;
  auto blend = [&](size_t i) {
    return fitScale * (a * muFits[i] + (z[i] != 0.0 ? b1 : b0) * tauFits[i]);
  };
  double blendShift = lastFit[0] - blend(0);
  bool blendOk = true;
  for (size_t i = 0; i < n && blendOk; ++i)
    blendOk = std::fabs(lastFit[i] - (blend(i) + blendShift)) < 1.0e-8;
  check(blendOk, "BCF training fits are the a*mu + b_z*tau blend");

  // the all-control basis, ROW-major (1, 0) per row: setForestBasis is the sole
  // basis-mutation route, so what was a treatment swap is an install
  std::vector<double> controlBasis(2 * n, 0.0);
  for (size_t i = 0; i < n; ++i) controlBasis[2 * i] = 1.0;
  check(sampler.setForestBasis(1, controlBasis.data(), 2),
        "the sole basis-mutation route installs on the treatment forest");
  std::vector<double> sigma2(10), fits2(n * 10);
  Results r2;
  r2.sigma = sigma2.data();
  r2.trainingFits = fits2.data();
  sampler.run(0, 10, r2);
  bool refreshed = true;
  for (size_t i = 0; i < n * 10 && refreshed; ++i)
    refreshed = std::isfinite(fits2[i]);
  check(refreshed, "BCF setForestBasis refresh runs");

  printf("ok: BCF two-forest sampler\n");
}

// A BCF sampler admits a whole-response swap at updateScale = false: the
// gaussian response re-maps y through the pinned (min_, range_) and touches no
// forest, and the combiner re-derives every per-forest residual from y each
// sweep, so nothing per-forest is stale afterwards. Two arms - the pins hold
// and both forests stay self-consistent, and the swap is bitwise the same
// chain as the already-permitted setOffset(yBuild - yNew), which re-maps to
// the same working response through the same transform.
static void testBCFResponseSwap() {
  const size_t n = 300, p = 3, muTrees = 30, tauTrees = 15;
  std::vector<double> x(n * p), z(n), yBuild(n), yNew(n), delta(n);
  // A local stream, so adding this test does not shift the shared runif01()
  // state the hardcoded characteristic values downstream depend on.
  std::uint64_t state = 20260805u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + 2 * n];
    yBuild[i] = mu + z[i] * tau + 0.2 * (unif() - 0.5);
    // The offset arm reaches its working response by subtraction, so yNew must
    // be exactly what that subtraction produces; without this round trip the
    // two arms differ in the last ulp and the comparison measures fp rounding.
    delta[i] = yBuild[i] - (0.5 * mu - z[i] * tau + 0.3 * (unif() - 0.5));
    yNew[i] = yBuild[i] - delta[i];
  }

  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = muTrees; spec.mu.base = 0.95; spec.mu.power = 2.0;
  spec.tau.numTrees = tauTrees; spec.tau.base = 0.25; spec.tau.power = 3.0;
  spec.z = z.data();

  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rngA, 20260805u);
  ext_rng_setSeed(rngB, 20260805u);
  Sampler<ConstantGaussianLeaf> samplerA(
    x.data(), yBuild.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &rngA);
  Sampler<ConstantGaussianLeaf> samplerB(
    x.data(), yBuild.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &rngB);
  check(samplerA.supportsResponseMutation(),
        "a BCF sampler opts into multi-forest response mutation");

  const size_t numWarm = 60, numAfter = 40;
  std::vector<double> warmSigma(numWarm), warmFits(n * numWarm);
  Results warm;
  warm.sigma = warmSigma.data();
  warm.trainingFits = warmFits.data();
  samplerA.run(0, numWarm, warm);
  samplerB.run(0, numWarm, warm);

  double fitScale = samplerA.fitScale(),
         leafScale = samplerA.chain(0).leaf().scale, sigma = samplerA.sigma(0);
  samplerA.setResponse(yNew.data(), false);
  samplerB.setOffset(delta.data(), false);
  check(samplerA.fitScale() == fitScale &&
          samplerA.chain(0).leaf().scale == leafScale,
        "BCF response swap pins the response transform and the leaf scale");
  check(samplerA.sigma(0) == sigma,
        "BCF response swap leaves sigma continuous");

  std::vector<double> sigmaA(numAfter), fitsA(n * numAfter), sigmaB(numAfter),
    fitsB(n * numAfter);
  Results rA, rB;
  rA.sigma = sigmaA.data();
  rA.trainingFits = fitsA.data();
  rB.sigma = sigmaB.data();
  rB.trainingFits = fitsB.data();
  samplerA.run(0, numAfter, rA);
  samplerB.run(0, numAfter, rB);

  // Every forest's cached total still sums its own trees' fits, and both
  // forests are still moving off zero. The tolerance is relative rather than
  // ulp-level because finalizeTotalFits reaches the total by canceling the
  // running residual against the forest response, which BCF divides by b_z:
  // with b0 near its 1e-9 multiplier floor that division carries ~1e-8 of
  // absolute slop into the tau total (present in an unswapped chain too, and
  // unchanged by the swap). A forest left stale would be off by O(1).
  std::vector<double> totals(n), treeFits(n * muTrees), totalsB(n);
  bool consistent = true, moves = true;
  for (size_t f = 0; f < 2; ++f) {
    size_t numTrees = f == 0 ? muTrees : tauTrees;
    samplerA.chain(0).forestTotalFits(f, totals.data());
    TestPeer::forestTreeFits(samplerA.chain(0), f, treeFits.data());
    double worst = 0.0, largest = 0.0, ss = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double sum = 0.0;
      for (size_t t = 0; t < numTrees; ++t) sum += treeFits[i + t * n];
      worst = std::max(worst, std::fabs(totals[i] - sum));
      largest = std::max(largest, std::fabs(totals[i]));
      ss += totals[i] * totals[i];
    }
    consistent &= worst <= 1.0e-5 * std::max(1.0, largest);
    moves &= ss > 0.0;
  }
  check(consistent, "BCF forest totals still sum their trees after the swap");
  check(moves, "both BCF forests still move after the response swap");

  // The strongest assertion: the swap is the already-permitted offset re-map
  // with a different pointer. Draws, both forests and the glue must agree to
  // the bit. Reported fits are excluded on purpose - storeSample adds the
  // offset back, so the offset arm reports fit + delta by design.
  bool identical = true;
  for (size_t s = 0; s < numAfter; ++s) identical &= sigmaA[s] == sigmaB[s];
  for (size_t f = 0; f < 2; ++f) {
    samplerA.chain(0).forestTotalFits(f, totals.data());
    samplerB.chain(0).forestTotalFits(f, totalsB.data());
    for (size_t i = 0; i < n; ++i) identical &= totals[i] == totalsB[i];
  }
  double a, b0, b1, a2, b02, b12;
  TestPeer::bcfGlue(samplerA.chain(0), a, b0, b1);
  TestPeer::bcfGlue(samplerB.chain(0), a2, b02, b12);
  identical &= a == a2 && b0 == b02 && b1 == b12;
  check(identical, "BCF setResponse(yNew, false) is bitwise the "
                   "setOffset(yBuild - yNew) chain");

  ext_rng_destroy(rngA);
  ext_rng_destroy(rngB);
  printf("ok: BCF scale-pinned response swap\n");
}

// Regression (heap-use-after-free): a BCF mu-forest interaction constraint must
// not dangle. mu's trees borrow the address of forest.interaction; building the
// tau forest reallocates forests_ and relocates mu, so a value-member constraint
// would leave every mu tree's interaction_ pointing at freed memory - a UAF that
// only ASAN (and non-macOS allocators) expose, which shipped past the single-
// forest tests/cpp gate. The heap-allocated constraint keeps its address across
// the move. Build with a mu order cap, run, and require clean finite fits; under
// -fsanitize=address this aborts on the old bug.
static void testBCFInteractionLifetime() {
  uint64_t savedRngState = rngState;  // RNG-neutral: no downstream snapshot shift
  const size_t n = 300, p = 4;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    z[i] = runif01() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + 2 * n];
    y[i] = mu + z[i] * tau + 0.2 * (runif01() - 0.5);
  }

  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = 40; spec.mu.base = 0.95; spec.mu.power = 2.0;
  spec.mu.interactionMaxOrder = 1;  // constrains the FIRST-built (mu) forest
  spec.tau.numTrees = 20; spec.tau.base = 0.25; spec.tau.power = 3.0;
  spec.z = z.data();

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 90210u);
  Sampler<ConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &localRng);

  const size_t numBurnIn = 100, numSamples = 100;
  std::vector<double> sigma(numSamples), fits(n * numSamples);
  Results results;
  results.sigma = sigma.data();
  results.trainingFits = fits.data();
  sampler.run(numBurnIn, numSamples, results);

  std::vector<double> muFits(n);
  sampler.forestTotalFits(0, 0, muFits.data());
  bool clean = true;
  double muSS = 0.0;
  for (size_t i = 0; i < n; ++i) {
    clean &= std::isfinite(muFits[i]);
    muSS += muFits[i] * muFits[i];
  }
  check(clean && muSS > 0.0,
        "BCF mu-interaction constraint survives the tau-forest realloc");

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: BCF mu-interaction constraint lifetime (tau-forest realloc)\n");
}

// updateA/updateB false hold the glue fixed at (a, b0, b1) = (1, 0, 1)
// across a run, so the forests fit the a = 1, b_z = z model unchanged.
static void testBCFFixedGlue(ext_rng* rng) {
  const size_t n = 300, p = 2;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    z[i] = runif01() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + n];
    y[i] = mu + z[i] * tau + 0.2 * (runif01() - 0.5);
  }

  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = 20; spec.mu.base = 0.95; spec.mu.power = 2.0;
  spec.tau.numTrees = 10; spec.tau.base = 0.25; spec.tau.power = 3.0;
  spec.updateA = false; spec.updateB = false;
  spec.z = z.data();

  Sampler<ConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &rng);

  Results results;
  sampler.run(50, 50, results);

  double a, b0, b1;
  TestPeer::bcfGlue(sampler.chain(0), a, b0, b1);
  check(a == 1.0 && b0 == 0.0 && b1 == 1.0, "BCF fixed glue holds");

  std::vector<double> tauFits(n);
  sampler.forestTotalFits(0, 1, tauFits.data());
  double tauSS = 0.0;
  for (size_t i = 0; i < n; ++i) tauSS += tauFits[i] * tauFits[i];
  check(tauSS > 0.0, "BCF treatment forest moves under fixed glue");

  printf("ok: BCF fixed glue\n");
}

// growForestFromRoot on a BCF sampler exercises the grow-from-root sweep's own
// two-forest branch (per-forest residual formation, the glue draw); the
// bridge's growFromRoot entry point places no multi-forest guard, so this path
// is R-reachable, not engine-internal only. The fuzz mutation suite now walks
// it too, but only against consistency oracles - this is the only gate that
// pins a hardcoded characteristic value: build the two-forest sampler, grow
// every forest from the root, and pin the combined output - both forests
// finite and off zero, glue finite, and a recorded characteristic value of the
// combined internal fit a*mu + b_z*tau.
static void testBCFGrowForestFromRoot() {
  // A local stream and locally owned generator, so this test neither reads nor
  // shifts the shared runif01() state: its fixture, and so its hardcoded
  // characteristic value, is the same whether or not earlier suites ran.
  std::uint64_t state = 20260819u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };

  const size_t n = 400, p = 3;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + 2 * n];
    y[i] = mu + z[i] * tau + 0.2 * (unif() - 0.5);
  }

  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = 50; spec.mu.base = 0.95; spec.mu.power = 2.0;
  spec.tau.numTrees = 25; spec.tau.base = 0.25; spec.tau.power = 3.0;
  spec.z = z.data();

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 90210u);
  Sampler<ConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &localRng);
  check(sampler.numForests() == 2, "BCF grow-from-root builds two forests");

  sampler.chain(0).growForestFromRoot(5);

  std::vector<double> muFits(n), tauFits(n);
  sampler.forestTotalFits(0, 0, muFits.data());
  sampler.forestTotalFits(0, 1, tauFits.data());
  double muSS = 0.0, tauSS = 0.0;
  bool finite = true;
  for (size_t i = 0; i < n; ++i) {
    finite &= std::isfinite(muFits[i]) && std::isfinite(tauFits[i]);
    muSS += muFits[i] * muFits[i];
    tauSS += tauFits[i] * tauFits[i];
  }
  check(finite, "BCF grow-from-root fits are finite");
  check(muSS > 0.0 && tauSS > 0.0, "both grown BCF forests move off zero");

  double a, b0, b1;
  bool haveGlue = TestPeer::bcfGlue(sampler.chain(0), a, b0, b1);
  check(haveGlue && std::isfinite(a) && std::isfinite(b0) &&
          std::isfinite(b1),
        "BCF grow-from-root glue is finite");

  // characteristic value: the mean combined internal fit over the grown
  // two-forest state. Deterministic given the local fixture stream and
  // localRng seed 90210, in a filtered run as in a full one; a relocation
  // that shifts the grow sweep's draw order or the coupling moves it far past
  // the tolerance, while it survives benign cross-build FP reassociation. The
  // creation glue holds b0 at 0, so the first grow sweep scans the treatment
  // forest with every control row weightless: the value is the one a scan
  // admitting children of only such rows draws.
  double combinedMean = 0.0;
  for (size_t i = 0; i < n; ++i)
    combinedMean += a * muFits[i] + (z[i] != 0.0 ? b1 : b0) * tauFits[i];
  combinedMean /= static_cast<double>(n);
  checkNear(combinedMean, -0.0263411295341884, 1e-6,
            "BCF grow-from-root combined fit characteristic value");

  ext_rng_destroy(localRng);
  printf("ok: BCF grow-from-root sweep\n");
}

// Per-forest replay: predictPerForest at the TRAINING rows reproduces each
// forest's own resident totalFits (forestTotalFits), forest by forest. That is
// the whole contract - RAW, forest-major, no fitScale, no fitShift, no offset -
// and it is stated as a tolerance rather than an equality on purpose: the
// resident total is kept by difference updates and carries their additive
// rounding, while the replay sums the saved leaves afresh.
//
// Both replay routes are gated: the saved-slot one under keepTrees, whose LAST
// slot is the run's final recorded sweep and so the live position, and the
// live-tree one without it. A local fixture stream plus a locally owned
// generator keep this neutral to the shared runif01() state.
static void testAmplitudePerForestReplay() {
  std::uint64_t state = 20260820u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };

  const size_t n = 250, p = 3, numSamples = 4;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + 2 * n];
    y[i] = mu + z[i] * tau + 0.2 * (unif() - 0.5);
  }

  AmplitudeSpec spec;
  spec.mu.numTrees = 30;
  spec.tau.numTrees = 15;  // ragged tree counts: each forest drives its own loop
  spec.z = z.data();

  // the two forests' resident totals, and the replayed channels to match them
  std::vector<double> live(n), replayed(n * 2 * numSamples);

  auto maxPerForestGap = [&](Sampler<ConstantGaussianLeaf>& sampler,
                             const double* slab) {
    double worst = 0.0;
    for (size_t f = 0; f < 2; ++f) {
      sampler.forestTotalFits(0, f, live.data());
      for (size_t i = 0; i < n; ++i)
        worst = std::max(worst, std::fabs(slab[i + f * n] - live[i]));
    }
    return worst;
  };

  {
    SamplerOptions options;
    options.keepTrees = true;
    options.numSamplesToStore = numSamples;
    ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(localRng, 5150u);
    Sampler<ConstantGaussianLeaf> sampler(
      x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
      0.37804942330213542, options, spec, &localRng);

    Results results;
    sampler.run(120, numSamples, results);
    sampler.predictPerForest(
      densePredictorSource(x.data(), n, p), n, 1, replayed.data());

    const double* lastSlot = replayed.data() + (numSamples - 1) * n * 2;
    check(maxPerForestGap(sampler, lastSlot) < 1.0e-12,
          "saved-slot per-forest replay reproduces each forest's own total");

    // the RAW convention, pinned against the one channel that does carry the
    // transform: predict replays forest 0 as fitScale * mu + fitShift, so its
    // difference from the raw forest-0 replay is a constant (the shift) for
    // every row. A scale applied inside the per-forest entry would make that
    // difference row-dependent.
    std::vector<double> combined(n * numSamples);
    sampler.predict(x.data(), n, 1, combined.data());
    double scale = sampler.fitScale();
    const double* lastCombined = combined.data() + (numSamples - 1) * n;
    double shift = lastCombined[0] - scale * lastSlot[0];
    double maxShiftSpread = 0.0;
    for (size_t i = 0; i < n; ++i)
      maxShiftSpread = std::max(
        maxShiftSpread,
        std::fabs((lastCombined[i] - scale * lastSlot[i]) - shift));
    check(maxShiftSpread < 1.0e-12,
          "the per-forest channel carries no fit scale of its own");

    bool slotsFinite = true;
    for (double v : replayed) slotsFinite &= std::isfinite(v);
    check(slotsFinite, "every saved per-forest slot is finite");

    ext_rng_destroy(localRng);
  }

  {
    SamplerOptions options;  // keepTrees off: the live-tree route
    ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(localRng, 5151u);
    Sampler<ConstantGaussianLeaf> sampler(
      x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
      0.37804942330213542, options, spec, &localRng);

    Results results;
    sampler.run(120, 1, results);
    sampler.predictPerForest(
      densePredictorSource(x.data(), n, p), n, 1, replayed.data());
    check(maxPerForestGap(sampler, replayed.data()) < 1.0e-12,
          "live-tree per-forest replay reproduces each forest's own total");

    ext_rng_destroy(localRng);
  }

  printf("ok: amplitude per-forest replay\n");
}

// Several forests' test fits. The test rows are training rows, some of them,
// one twice, in another order, each with its own basis, so every draw's test
// fit is that row's training fit, on one, two and three forests, a two-column
// basis, forests that share one total, and an offset; and each forest's own
// test channel is its own fits there.
static void testAmplitudeTestFits() {
  std::uint64_t savedRngState = rngState;
  rngState = 20261229u;
  const size_t n = 120, p = 3, numChains = 2, numBurnIn = 30, numSamples = 4;
  const std::vector<size_t> rows = {71, 9, 3, 3, 40, 118, 0};
  const size_t nTest = rows.size();
  std::vector<double> x(n * p), y(n), offset(n), column(n), levels(2 * n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    column[i] = 2.0 * runif01() - 1.0;
    const bool second = runif01() < 0.5;
    levels[2 * i] = second ? 0.0 : 1.0;
    levels[2 * i + 1] = second ? 1.0 : 0.0;
    offset[i] = 0.5 * runif01();
    y[i] = x[i] + column[i] * (1.0 + x[i + n]) + (second ? 0.7 : -0.2) +
      offset[i] + 0.2 * runif01();
  }
  auto atRows = [&](const std::vector<double>& values, size_t numColumns) {
    std::vector<double> taken;
    for (size_t row : rows)
      for (size_t j = 0; j < numColumns; ++j)
        taken.push_back(values[row * numColumns + j]);
    return taken;
  };
  std::vector<double> xTest(nTest * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < nTest; ++i) xTest[i + j * nTest] = x[rows[i] + j * n];
  const std::vector<double> testColumn = atRows(column, 1),
    testLevels = atRows(levels, 2), testOffset = atRows(offset, 1);

  using Kind = ForestKind;
  const struct {
    const char* name;
    std::vector<Kind> kinds;
  } arms[] = {
    {"one forest", {Kind::numeric}},
    {"two forests", {Kind::none, Kind::numeric}},
    {"three forests", {Kind::levels, Kind::none, Kind::numeric}},
    {"a shared total", {Kind::none, Kind::none, Kind::levels}}};
  for (const auto& arm : arms) {
    AmplitudeSpec spec;
    const size_t numForests = arm.kinds.size();
    spec.forests.resize(numForests);
    for (size_t f = 0; f < numForests; ++f) {
      ForestSpec& forest = spec.forests[f];
      forest.forest.numTrees = 5 + 3 * f;
      forest.kind = arm.kinds[f];
      if (forest.kind == Kind::numeric) forest.basis = column.data();
      if (forest.kind == Kind::levels) {
        forest.basis = levels.data();
        forest.numBasisColumns = 2;
      }
    }
    SamplerOptions options;
    options.numChains = numChains;
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 4100);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr,
                                offset.data(), 1.0, 3.0, 0.37804942330213542,
                                options, spec, rngs.data());
    sampler.setTestPredictors(xTest.data(), nTest);
    sampler.setTestOffset(testOffset.data());
    for (size_t f = 0; f < numForests; ++f) {
      if (arm.kinds[f] == Kind::numeric)
        sampler.setTestBasis(f, testColumn.data(), 1);
      if (arm.kinds[f] == Kind::levels)
        sampler.setTestBasis(f, testLevels.data(), 2);
    }

    const size_t draws = numSamples * numChains;
    std::vector<double> train(n * draws), test(nTest * draws),
      forestTrain(n * numForests * draws), forestTest(nTest * numForests * draws);
    Results results;
    results.trainingFits = train.data();
    results.testFits = test.data();
    results.forestFits = forestTrain.data();
    results.forestTestFits = forestTest.data();
    sampler.run(numBurnIn, numSamples, results);

    // draw s's fits at the test rows against those at the training rows
    auto worstGap = [&](const std::vector<double>& atTest,
                        const std::vector<double>& atTrain, size_t numSlabs) {
      double worst = 0.0;
      for (size_t s = 0; s < numSlabs; ++s)
        for (size_t i = 0; i < nTest; ++i)
          worst = std::max(worst, std::fabs(atTest[i + s * nTest] -
                                            atTrain[rows[i] + s * n]));
      return worst;
    };
    const std::string name = std::string("amplitude test fits, ") + arm.name;
    check(worstGap(test, train, draws) < 1.0e-12,
          (name + ": the sum is the training rows' own").c_str());
    check(worstGap(forestTest, forestTrain, draws * numForests) < 1.0e-12,
          (name + ": each forest's are its own").c_str());

    // the forests' channel alone has the test rows predicted as well
    Results onlyForests;
    onlyForests.forestFits = forestTrain.data();
    onlyForests.forestTestFits = forestTest.data();
    sampler.run(0, numSamples, onlyForests);
    check(worstGap(forestTest, forestTrain, draws * numForests) < 1.0e-12,
          (name + ": each forest's are recorded without the sum").c_str());

    // an observer has them where no array is given
    bool observed = false;
    const DrawHook hook{[](void* context, const DrawInfo* draw) {
                          *static_cast<bool*>(context) =
                            draw->forestTestFits != nullptr;
                          return 0;
                        },
                        &observed, drawForestTestFits};
    Results none;
    sampler.run(0, 1, none, {}, {}, hook);
    check(observed, (name + ": an observer sees each forest's").c_str());
    destroyDrawRngs(rngs);
  }
  // the bases are of the test rows, and go with them
  ColumnStore store;
  store.testBases.resize(2);
  store.resetTestStorage();
  check(store.testBases.empty(), "test rows that go take their bases along");
  rngState = savedRngState;
  printf("ok: several forests' fits at test rows\n");
}

// Current trees of a sampler that keeps its draws' as well: the replay of a
// twin that keeps none, bit for bit, for the fits, the forests and a variance.
static void testPredictCurrent() {
  std::uint64_t savedRngState = rngState;
  rngState = 20261230u;
  const size_t n = 100, p = 3, nNew = 21, numChains = 2, numSamples = 3;
  std::vector<double> x(n * p), y(n), z(n), xNew(nNew * p);
  for (double& v : x) v = runif01();
  for (double& v : xNew) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    z[i] = runif01() < 0.5 ? 1.0 : 0.0;
    y[i] = x[i] + z[i] * (1.0 + x[i + n]) + 0.3 * runif01();
  }
  rngState = savedRngState;
  const PredictorSource source = densePredictorSource(xNew.data(), nNew, p);
  for (bool amplitudes : {true, false}) {
    auto replay = [&](bool keepTrees, bool current) {
      SamplerOptions options;
      options.numTrees = 10;
      options.numChains = numChains;
      options.keepTrees = keepTrees;
      options.numSamplesToStore = numSamples;
      if (!amplitudes) options.numVarianceTrees = 4;
      std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 4200);
      AmplitudeSpec spec;
      spec.mu.numTrees = 8;
      spec.tau.numTrees = 5;
      spec.z = z.data();
      auto sampler = amplitudes
        ? std::make_unique<ConstantLeafSampler>(
            x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
            0.37804942330213542, options, spec, rngs.data())
        : std::make_unique<ConstantLeafSampler>(
            x.data(), y.data(), n, p, nullptr, nullptr,
            ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
            rngs.data());
      Results none;
      sampler->run(10, numSamples, none);
      const SamplerCapabilities can = sampler->capabilities();
      std::vector<double> fits(2 * nNew * numChains);
      if (amplitudes) {
        can.amplitudeCoupling->predictPerForest(
          source, nNew, current, 1, {}, DrawLayout::byDraw, fits.data());
      } else {
        sampler->predict(source, nNew, nullptr, current, 1, {},
                         DrawLayout::byDraw, fits.data());
        can.varianceForest->predictVariance(source, nNew, current, 1, {},
                                            DrawLayout::byDraw,
                                            fits.data() + nNew * numChains);
      }
      sampler.reset();
      destroyDrawRngs(rngs);
      return fits;
    };
    const std::vector<double> live = replay(false, false);
    check(sameBits(replay(true, true), live) &&
            sameBits(replay(false, true), live),
          amplitudes ? "current forests are those of a twin that keeps none"
                     : "current fits and variances are those of a twin that "
                       "keeps none");
  }
  printf("ok: predictions from the current trees\n");
}

// A forest multiplier that is zero - or indistinguishable from zero at the
// tolerance R's own almost-equal comparisons default to - excludes the row from
// that forest's leaf conditionals exactly. A constructed BCF combiner carries
// the neutral glue (a, b0, b1) = (1, 0, 1), so forest 1's control rows have a
// multiplier of exactly zero and must come back with exactly zero weight AND
// exactly zero response; the response half is load-bearing, since the chain
// reads that buffer arithmetically and the node kernels accumulate w * y. The
// snap band is pinned from BOTH sides so the constant cannot drift silently,
// and the treated rows pin that an ordinary multiplier is untouched.
static void testBCFZeroMultiplierSnap() {
  const size_t n = 8;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));

  std::vector<double> z(n), y(n), w(n), muFits(n), tauFits(n);
  for (size_t i = 0; i < n; ++i) {
    double t = static_cast<double>(i);
    z[i] = i % 2 == 0 ? 0.0 : 1.0;
    y[i] = 0.5 * t - 1.5;
    w[i] = 0.75 + 0.25 * t;
    muFits[i] = 0.3 * t - 0.7;
    tauFits[i] = 0.9 - 0.2 * t;
  }

  AmplitudeSpec spec;
  spec.z = z.data();
  AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
    data, spec, amplitudePriors(spec));

  std::vector<Forest<ConstantGaussianLeaf>> forests(2);
  for (size_t f = 0; f < 2; ++f) {
    forests[f].numTrees = 1;
    forests[f].leaf.scale = 1.0;
    forests[f].k = 2.0;
    forests[f].treeFits.assign(n, 0.0);
  }
  forests[0].totalFits = muFits;
  forests[1].totalFits = tauFits;

  double a, b0, b1;
  TestPeer::bcfGlue(combiner, a, b0, b1);
  check(a == 1.0 && b0 == 0.0 && b1 == 1.0,
        "a constructed BCF combiner holds the neutral (1, 0, 1) glue");

  ForestResponse fr =
    combiner.formForestResponse(1, forests, y.data(), w.data());
  bool excluded = true, treated = true, capped = true;
  for (size_t i = 0; i < n; ++i) {
    double resid = y[i] - a * muFits[i];
    if (z[i] == 0.0)
      excluded &= fr.response[i] == 0.0 && fr.weights[i] == 0.0;
    else
      treated &= fr.response[i] == resid && fr.weights[i] == w[i];
    // the condition cap the tolerance buys, on every row and every path; NaN
    // from a zero weight meeting an amplified response fails this comparison
    capped &= std::fabs(fr.response[i]) <= std::fabs(resid) * 0x1p26;
  }
  check(excluded,
        "a zero treatment multiplier gives exactly zero weight and response");
  check(treated, "a unit treatment multiplier passes the residual through");
  check(capped, "no reparameterized response exceeds the condition cap");

  // Both band edges, through the glue restore: 2^-27 is inside the band and
  // snaps whichever sign it carries, 2^-26 is the band itself and 2^-25 is
  // outside it, where the reparameterization is the plain division.
  ChainStateData glued;
  glued.hasAmplitudes = true;
  glued.a = 1.0;
  glued.b1 = 1.0;
  for (int sign = -1; sign <= 1; sign += 2) {
    glued.b0 = sign * 0x1p-27;
    combiner.restoreGlue(glued);
    ForestResponse edge =
      combiner.formForestResponse(1, forests, y.data(), w.data());
    bool inside = true;
    for (size_t i = 0; i < n; ++i)
      if (z[i] == 0.0)
        inside &= edge.response[i] == 0.0 && edge.weights[i] == 0.0;
    check(inside, "a multiplier inside the band snaps regardless of sign");
  }

  glued.b0 = 0x1p-25;
  combiner.restoreGlue(glued);
  ForestResponse outside =
    combiner.formForestResponse(1, forests, y.data(), w.data());
  bool divides = true;
  for (size_t i = 0; i < n; ++i) {
    if (z[i] != 0.0) continue;
    double resid = y[i] - muFits[i];
    divides &= outside.response[i] == resid / 0x1p-25 &&
               outside.weights[i] == w[i] * 0x1p-25 * 0x1p-25;
  }
  check(divides, "a multiplier outside the band still divides exactly");

  // The constant-leaf marginal a control-only leaf now feeds, accumulated from
  // the combiner's own output at the zero multiplier rather than from
  // hand-written zeros. Such a leaf carries no weight at all, so its marginal is
  // the honest zero of an uninformative leaf rather than a cancellation of two
  // O(1) terms - and it is zero on BOTH sides of a birth, so a control-only
  // split decision is exactly the prior's instead of the prior's to within a
  // contaminated 1e-15.
  {
    glued.b0 = 0.0;
    combiner.restoreGlue(glued);
    ForestResponse zeroed =
      combiner.formForestResponse(1, forests, y.data(), w.data());
    ConstantGaussianLeaf leaf{1.0 / std::sqrt(25.0)};
    double swP = 0.0, swrP = 0.0, swL = 0.0, swrL = 0.0, swR = 0.0, swrR = 0.0;
    for (size_t i = 0; i < n; ++i) {
      if (z[i] != 0.0) continue;
      double wi = zeroed.weights[i], wri = wi * zeroed.response[i];
      swP += wi;
      swrP += wri;
      if (i < n / 2) { swL += wi; swrL += wri; }
      else           { swR += wi; swrR += wri; }
    }
    double parent = leaf.logIntegratedLikelihood(2.0, 1.0, swP, swrP);
    double left = leaf.logIntegratedLikelihood(2.0, 1.0, swL, swrL);
    double right = leaf.logIntegratedLikelihood(2.0, 1.0, swR, swrR);
    check(parent == 0.0 && left == 0.0 && right == 0.0,
          "a control-only leaf's marginal is exactly zero");
    check(left + right - parent == 0.0,
          "a control-only birth's log MH delta is exactly zero");
  }

  printf("ok: BCF zero multiplier snaps to an exact exclusion\n");
}

// Two generators sit at the same stream position when their serialized states
// agree: the reading that says a pinned draw sequence was consumed exactly,
// with nothing taken, skipped or reordered around it.
static bool sameStreamPosition(const ext_rng* a, const ext_rng* b) {
  size_t length = ext_rng_getSerializedStateLength(a);
  std::vector<unsigned char> stateA(length), stateB(length);
  ext_rng_writeSerializedState(a, stateA.data());
  ext_rng_writeSerializedState(b, stateB.data());
  return stateA == stateB;
}

static ext_rng* makeSeamRng(unsigned int seed = 20260813u) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, seed);
  return rng;
}

// The combiner at the seam a general per-forest basis family generalizes
// (docs/plans/multiforest-extension-surface.md, M4.0): forestMultiplier's two
// values at both of its call sites, combinedFits' blend, drawGlue's four-draw
// conditional order, and an afterCombine that moves nothing.
// These are pins, not derivations - the point is that a generalization which
// reaches the same quantity by another route still has to land the same bits.
// Every fixture value is dyadic, so the reference arithmetic is exact and the
// comparisons can be bitwise without a tolerance to hide a wrong wiring.
static void testBCFCombinerSeam() {
  // ---- forestMultiplier's two values, at both call sites ----
  {
    const size_t n = 6;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));

    std::vector<double> z = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
    std::vector<double> mu = {0.5, -1.5, 2.0, 0.25, -0.75, 1.0};
    std::vector<double> tau = {1.0, 0.5, -2.0, 1.5, 0.25, -0.5};
    std::vector<double> y = {2.0, -1.0, 0.5, 3.0, -2.5, 1.25};
    std::vector<double> w = {0.5, 1.0, 2.0, 0.25, 4.0, 1.5};
    // three DISTINCT multipliers, so a wiring that reuses one forest's for the
    // other, or swaps the treated and control coefficients, cannot pass
    const double a = 1.5, b0 = -0.5, b1 = 0.25;

    AmplitudeSpec spec;
    spec.z = z.data();
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec));
    ChainStateData glue;
    glue.hasAmplitudes = true;
    glue.a = a;
    glue.b0 = b0;
    glue.b1 = b1;
    combiner.restoreGlue(glue);

    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    forests[0].totalFits = mu;
    forests[1].totalFits = tau;

    size_t numTreated = 0;
    for (size_t i = 0; i < n; ++i) numTreated += z[i] != 0.0 ? 1 : 0;
    check(numTreated > 0 && numTreated < n,
          "the seam fixture carries both treated and control rows");

    // forest 0's multiplier is a on EVERY row (row-independent), and the
    // residual it divides is y net of the OTHER forest's b_z tau - the second
    // call site, which a generalization can miswire on its own
    ForestResponse prognostic =
      combiner.formForestResponse(0, forests, y.data(), w.data());
    bool muPair = true;
    for (size_t i = 0; i < n; ++i) {
      double bz = z[i] != 0.0 ? b1 : b0;
      muPair &= prognostic.response[i] == (y[i] - bz * tau[i]) / a &&
                prognostic.weights[i] == w[i] * a * a;
    }
    check(muPair,
          "the prognostic multiplier is a on every row, against a residual net "
          "of b_z tau");

    ForestResponse treatment =
      combiner.formForestResponse(1, forests, y.data(), w.data());
    bool tauPair = true;
    for (size_t i = 0; i < n; ++i) {
      double m = z[i] != 0.0 ? b1 : b0;
      tauPair &= treatment.response[i] == (y[i] - a * mu[i]) / m &&
                 treatment.weights[i] == w[i] * m * m;
    }
    check(tauPair,
          "the treatment multiplier is b1 on treated rows and b0 on control "
          "rows, against a residual net of a mu");

    const double* combined = combiner.combinedFits(forests);
    bool blend = true;
    for (size_t i = 0; i < n; ++i)
      blend &= combined[i] == a * mu[i] + (z[i] != 0.0 ? b1 : b0) * tau[i];
    check(blend, "the combined location is a mu + b_z tau, bitwise");

    // the snap belongs to formForestResponse's REPARAMETERIZATION, not to the
    // model: at a multiplier inside the zero band the treatment pair is
    // exactly zero on the control rows while the blend still carries the exact
    // b0 tau. A generalization that snaps once, in a shared effective-
    // multiplier helper both readers call, fails here and nowhere else. The
    // band is 2^-26 of the forest's largest multiplier, b1 = 0.25.
    glue.b0 = 0x1p-29;
    combiner.restoreGlue(glue);
    ForestResponse snapped =
      combiner.formForestResponse(1, forests, y.data(), w.data());
    const double* exactBlend = combiner.combinedFits(forests);
    bool kept = true;
    for (size_t i = 0; i < n; ++i) {
      if (z[i] != 0.0) continue;
      kept &= snapped.response[i] == 0.0 && snapped.weights[i] == 0.0 &&
              exactBlend[i] == a * mu[i] + 0x1p-29 * tau[i];
    }
    check(kept,
          "the blend keeps the exact multiplier the reparameterization snaps");
  }

  // ---- drawGlue draws a, aVariance, b0, b1 in that order, and nothing else --
  // Zero fits and a unit prior variance leave every conditional mean at 0 and
  // every precision at exactly 1, so each drawn scalar IS its own draw from the
  // stream and the order is read off directly, with no reference arithmetic to
  // go stale.
  {
    const size_t n = 4;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));
    std::vector<double> z = {0.0, 1.0, 0.0, 1.0};
    std::vector<double> y = {0.5, -0.25, 1.0, 0.75};
    std::vector<double> zeros(n, 0.0);

    AmplitudeSpec spec;
    spec.z = z.data();

    auto zeroForests = [&](std::vector<Forest<ConstantGaussianLeaf>>& forests) {
      forests.clear();
      forests.resize(2);
      forests[0].totalFits = zeros;
      forests[1].totalFits = zeros;
    };

    {
      AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
        data, spec, amplitudePriors(spec, 1.0));
      std::vector<Forest<ConstantGaussianLeaf>> forests;
      zeroForests(forests);
      ext_rng* live = makeSeamRng();
      ext_rng* reference = makeSeamRng();
      combiner.drawGlue(live, 1.0, y.data(), nullptr, forests, nullptr);

      // with no fits a's variance is the mixture's start, 1 / 2^2
      double refA = 0.5 * ext_rng_simulateStandardNormal(reference);
      double rate =
        0.5 * refA * refA + 0.5;
      double refAVariance =
        1.0 / ext_rng_simulateGamma(reference, 1.0, 1.0 / rate);
      double refB0 = ext_rng_simulateStandardNormal(reference);
      double refB1 = ext_rng_simulateStandardNormal(reference);

      ChainStateData drawn;
      combiner.serializeGlue(drawn);
      check(drawn.a == refA && drawn.aVariance == refAVariance &&
              drawn.b0 == refB0 && drawn.b1 == refB1,
            "drawGlue draws a, then aVariance, then b0, then b1");
      check(sameStreamPosition(live, reference),
            "drawGlue consumes those four draws and no others");
      ext_rng_destroy(reference);
      ext_rng_destroy(live);
    }

    // the a block's skip takes NO draws, so b0 and b1 are the stream's first
    // two normals; the b block's skip stops the stream after aVariance
    {
      AmplitudeSpec noA = spec;
      noA.updateA = false;
      AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
        data, noA, amplitudePriors(noA, 1.0));
      std::vector<Forest<ConstantGaussianLeaf>> forests;
      zeroForests(forests);
      ext_rng* live = makeSeamRng();
      ext_rng* reference = makeSeamRng();
      combiner.drawGlue(live, 1.0, y.data(), nullptr, forests, nullptr);
      double refB0 = ext_rng_simulateStandardNormal(reference);
      double refB1 = ext_rng_simulateStandardNormal(reference);
      ChainStateData drawn;
      combiner.serializeGlue(drawn);
      check(drawn.a == 1.0 && drawn.aVariance == 1.0 && drawn.b0 == refB0 &&
              drawn.b1 == refB1 && sameStreamPosition(live, reference),
            "a pinned a block holds its two scalars and takes no draw");
      ext_rng_destroy(reference);
      ext_rng_destroy(live);
    }
    {
      AmplitudeSpec noB = spec;
      noB.updateB = false;
      AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
        data, noB, amplitudePriors(noB, 1.0));
      std::vector<Forest<ConstantGaussianLeaf>> forests;
      zeroForests(forests);
      ext_rng* live = makeSeamRng();
      ext_rng* reference = makeSeamRng();
      combiner.drawGlue(live, 1.0, y.data(), nullptr, forests, nullptr);
      // with no fits a's variance is the mixture's start, 1 / 2^2
      double refA = 0.5 * ext_rng_simulateStandardNormal(reference);
      double rate =
        0.5 * refA * refA + 0.5;
      (void) ext_rng_simulateGamma(reference, 1.0, 1.0 / rate);
      ChainStateData drawn;
      combiner.serializeGlue(drawn);
      check(drawn.a == refA && drawn.b0 == 0.0 && drawn.b1 == 1.0 &&
              sameStreamPosition(live, reference),
            "a pinned b block holds its two scalars and takes no draw");
      ext_rng_destroy(reference);
      ext_rng_destroy(live);
    }
    // a hand-written bcf-shaped state, the four named scalars and no widths,
    // installs a drawn a and leaves a held b at its (0, 1)
    {
      AmplitudeSpec noB = spec;
      noB.updateB = false;
      AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
        data, noB, amplitudePriors(noB, 1.0));
      ChainStateData handWritten;
      handWritten.hasAmplitudes = true;
      handWritten.a = 1.5;
      handWritten.aVariance = 4.0;
      handWritten.b0 = -0.5;
      handWritten.b1 = 0.25;
      combiner.restoreGlue(handWritten);
      ChainStateData restored;
      combiner.serializeGlue(restored);
      check(restored.a == 1.5 && restored.b0 == 0.0 && restored.b1 == 1.0,
            "a hand-written bcf state installs a drawn a and not a held b");
    }
  }

  // ---- afterCombine moves nothing: no draw, no amplitude, no leaf, no fit ----
  // The amplitude coupling has no post-combine move, so the base no-op must
  // stand: a move added there changes every amplitude-coupled chain's draws
  // and owns the forest cache rule ForestCombiner::afterCombine states.
  {
    const size_t n = 4;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));
    std::vector<double> z = {0.0, 1.0, 0.0, 1.0};
    std::vector<double> muFits = {0.75, -0.5, 1.25, 0.5};
    std::vector<double> tauFits = {1.0, -0.25, 0.5, 2.0};
    const double leafA = 0.5, leafB = 0.25;

    AmplitudeSpec spec;
    spec.z = z.data();
    ChainStateData glue;
    glue.hasAmplitudes = true;
    glue.a = 1.5;
    glue.aVariance = 4.0;
    glue.b0 = -0.5;
    glue.b1 = 0.25;
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec));
    combiner.restoreGlue(glue);

    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    forests[0].numTrees = 2;
    forests[0].totalFits = muFits;
    forests[0].muByTree = {{leafA}, {leafB}};
    forests[1].numTrees = 1;
    forests[1].totalFits = tauFits;
    forests[1].muByTree = {{0.125}};

    ext_rng* live = makeSeamRng();
    ext_rng* reference = makeSeamRng();
    combiner.afterCombine(forests, true, 0, live);
    ChainStateData held;
    combiner.serializeGlue(held);
    bool inert = held.a == glue.a && held.aVariance == glue.aVariance &&
                 held.b0 == glue.b0 && held.b1 == glue.b1 &&
                 forests[0].muByTree[0][0] == leafA &&
                 forests[0].muByTree[1][0] == leafB &&
                 forests[1].muByTree[0][0] == 0.125 &&
                 forests[0].totalFits == muFits &&
                 forests[1].totalFits == tauFits &&
                 sameStreamPosition(live, reference);
    check(inert, "afterCombine on the amplitude coupling takes no draw and "
                 "moves nothing");
    ext_rng_destroy(reference);
    ext_rng_destroy(live);
  }

  printf("ok: BCF combiner seam pins\n");
}

// M4.1's own two facts, beside the seam pins rather than inside them.
//
// (1) The row sum's ASSOCIATION is observable. Under fused multiply-add
// contraction exactly one product in a sum escapes its own rounding - the one
// the closing add absorbs - and combinedFits absorbs FOREST 0's, which is what
// makes the K loop bitwise with the two-forest blend it replaces. The seam
// pin's reference is written as an ordinary expression and so inherits the test
// compiler's own contraction choice; this one spells both candidate
// associations with std::fma, so it states the association instead of assuming
// it, and counts the rows on which the two actually separate.
static void testCombinedFitsAssociation() {
  const size_t n = 64;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));

  std::uint64_t state = 20260813u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  std::vector<double> z(n), mu(n), tau(n);
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    mu[i] = 4.0 * (unif() - 0.5);
    tau[i] = 4.0 * (unif() - 0.5);
  }
  // deliberately NOT dyadic: a product's low bits have to be live or the two
  // associations agree everywhere and the pin says nothing
  const double a = 1.0834712, b0 = -0.31274, b1 = 0.9124367;

  AmplitudeSpec spec;
  spec.z = z.data();
  AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
    data, spec, amplitudePriors(spec));
  ChainStateData glue;
  glue.hasAmplitudes = true;
  glue.a = a;
  glue.b0 = b0;
  glue.b1 = b1;
  combiner.restoreGlue(glue);

  std::vector<Forest<ConstantGaussianLeaf>> forests(2);
  forests[0].totalFits = mu;
  forests[1].totalFits = tau;

  const double* combined = combiner.combinedFits(forests);
  bool absorbsPrognostic = true;
  size_t discriminating = 0, fusionVisible = 0, twiceRounded = 0,
         absorbsTreatment = 0;
  for (size_t i = 0; i < n; ++i) {
    double bz = z[i] != 0.0 ? b1 : b0;
    // lone multiplies, so each is its own correctly rounded product and the
    // twice-rounded sum below has no multiply left in it to contract
    double prognosticTerm = a * mu[i];
    double treatmentTerm = bz * tau[i];
    double twiceRoundedSum = prognosticTerm + treatmentTerm;
    double absorbsForest0 = std::fma(a, mu[i], treatmentTerm);
    double absorbsForest1 = std::fma(bz, tau[i], prognosticTerm);
    absorbsPrognostic &= combined[i] == absorbsForest0;
    discriminating += absorbsForest0 != absorbsForest1 ? 1 : 0;
    // a row where fusing forest 0's product changes the answer at all: only
    // there can this fixture see whether the target contracts
    if (absorbsForest0 == twiceRoundedSum) continue;
    ++fusionVisible;
    twiceRounded += combined[i] == twiceRoundedSum ? 1 : 0;
    absorbsTreatment +=
      combined[i] == absorbsForest1 && absorbsForest1 != absorbsForest0 ? 1 : 0;
  }
  check(fusionVisible > 0,
        "the association fixture puts forest 0's fused product to work on some "
        "row");

  // The DIRECTION is only a question where the target fuses at all. A build
  // with no fused multiply-add - an x86-64 baseline without FMA, or any
  // -ffp-contract=off build - rounds both products on every row and would fail
  // a direction assertion for a reason that says nothing about this code, so
  // the assertion is skipped rather than reported red. What is NOT skipped is
  // the wiring regression it exists for: absorbing the LAST forest's product.
  if (fusionVisible > 0 && twiceRounded == fusionVisible) {
    printf("ok: combined fits association (no fused multiply-add on this "
           "target; direction assertion skipped, %zu of %zu rows "
           "discriminating)\n", discriminating, n);
    return;
  }

  check(discriminating > 0,
        "the association fixture separates the two roundings on some row");
  check(absorbsTreatment == 0,
        "the combination never absorbs the last forest's product");
  check(absorbsPrognostic,
        "the combination absorbs forest 0's product into the closing add");

  printf("ok: combined fits association (%zu of %zu rows discriminating)\n",
         discriminating, n);
}

// (2) The ORDERING contract on the sole basis-mutation route (M4.3's SUBSUME:
// synthesis is construction-only, setForestBasis is the only operation, so
// LAST INSTALL WINS per forest and the two orderings of a widen and a swap
// commute). Five arms, each red against a different wrong wiring: a route that
// re-synthesizes on install (1, 2), one that rebuilds the amplitudes rather
// than carrying them (2, 3), one that keeps a borrowed z beside the basis (4),
// and one that selects the draw path on widths rather than values (5).
static void testForestBasisOrdering() {
  const size_t n = 6;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));

  std::vector<double> z = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  // the COMPLEMENT, so a stale basis is wrong on all six rows rather than some
  std::vector<double> swapped(2 * n);
  for (size_t i = 0; i < n; ++i) {
    swapped[2 * i] = z[i];
    swapped[2 * i + 1] = 1.0 - z[i];
  }
  // a DISCRIMINATING second prognostic column: nonzero and row-varying, so a
  // multiplier that dropped it moves every row (unit values vacate pins)
  std::vector<double> wide(2 * n);
  for (size_t i = 0; i < n; ++i) {
    wide[2 * i] = 1.0;
    wide[2 * i + 1] = 0.5 + 0.25 * static_cast<double>(i);
  }
  std::vector<double> mu = {0.5, -1.5, 2.0, 0.25, -0.75, 1.0};
  std::vector<double> tau = {1.0, 0.5, -2.0, 1.5, 0.25, -0.5};
  std::vector<double> y = {2.0, -1.0, 0.5, 3.0, -2.5, 1.25};
  const double a = 1.5, b0 = -0.5, b1 = 0.25;

  auto build = [&](AmplitudeForestCombiner<ConstantGaussianLeaf>& combiner) {
    ChainStateData glue;
    glue.hasAmplitudes = true;
    glue.a = a;
    glue.b0 = b0;
    glue.b1 = b1;
    combiner.restoreGlue(glue);
  };

  std::vector<Forest<ConstantGaussianLeaf>> forests(2);
  forests[0].totalFits = mu;
  forests[1].totalFits = tau;

  AmplitudeSpec spec;
  spec.z = z.data();

  // --- Arm 1, widen then swap. The widening survives the swap, the prognostic
  // multiplier still reads its second column on every row, and the swapped
  // forest's own block is bitwise what it was. RED under a route that
  // re-synthesizes forest 0 on any install.
  {
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec));
    build(combiner);
    check(combiner.setForestBasis(0, wide.data(), 2),
          "a wider prognostic basis installs");
    ChainStateData widened;
    combiner.serializeGlue(widened);
    // the layout moved, so the added coordinate entered at the neutral 1.0
    check(widened.amplitudeWidths == std::vector<size_t>{2, 2} &&
            widened.amplitudes[0] == a && widened.amplitudes[1] == 1.0 &&
            widened.amplitudes[2] == b0 && widened.amplitudes[3] == b1,
          "a widening carries every block and enters the new coordinate at 1");

    check(combiner.setForestBasis(1, swapped.data(), 2),
          "the swap installs on the widened combiner");
    ChainStateData after;
    combiner.serializeGlue(after);
    check(after.amplitudeWidths == std::vector<size_t>{2, 2} &&
            after.amplitudes == widened.amplitudes,
          "a width-preserving swap leaves every amplitude bitwise");

    const double* combined = combiner.combinedFits(forests);
    bool reads = true;
    for (size_t i = 0; i < n; ++i) {
      double m0 = a * wide[2 * i] + 1.0 * wide[2 * i + 1];
      double bz = swapped[2 * i + 1] != 0.0 ? b1 : b0;
      reads &= combined[i] == m0 * mu[i] + bz * tau[i];
    }
    check(reads, "the widened prognostic basis survives the swap on every row");
  }

  // --- Arm 2, swap then widen. The swapped values survive the layout move and
  // the swapped forest's coordinates are carried bitwise to their new offsets.
  {
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec));
    build(combiner);
    check(combiner.setForestBasis(1, swapped.data(), 2),
          "the swap installs first");
    check(combiner.setForestBasis(0, wide.data(), 2),
          "the widening follows it");
    ChainStateData after;
    combiner.serializeGlue(after);
    check(after.amplitudeWidths == std::vector<size_t>{2, 2} &&
            after.amplitudes[0] == a && after.amplitudes[1] == 1.0 &&
            after.amplitudes[2] == b0 && after.amplitudes[3] == b1,
          "the widening carries the swapped forest's block to its new offset");

    const double* combined = combiner.combinedFits(forests);
    bool reads = true;
    for (size_t i = 0; i < n; ++i) {
      double m0 = a * wide[2 * i] + 1.0 * wide[2 * i + 1];
      double bz = swapped[2 * i + 1] != 0.0 ? b1 : b0;
      reads &= combined[i] == m0 * mu[i] + bz * tau[i];
    }
    check(reads, "both orderings leave the same combination");
  }

  // --- Arm 3, a width-preserving CANONICAL reinstall is the bitwise identity
  // on every amplitude. This is the pin between M4.3 and a bcf-equivalence
  // re-record: the shipped mid-life z swap is exactly this install.
  {
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec));
    build(combiner);
    ChainStateData before;
    combiner.serializeGlue(before);
    check(combiner.setForestBasis(1, swapped.data(), 2),
          "the canonical reinstall runs");
    ChainStateData after;
    combiner.serializeGlue(after);
    check(before.amplitudes == after.amplitudes &&
            before.amplitudeWidths == after.amplitudeWidths &&
            before.amplitudeVariances == after.amplitudeVariances,
          "a width-preserving install is the bitwise identity on the glue");

    // and the reparameterization reads the NEW basis, not the constructed one
    ForestResponse treatment =
      combiner.formForestResponse(1, forests, y.data(), nullptr);
    bool pair = true;
    for (size_t i = 0; i < n; ++i) {
      double m = swapped[2 * i + 1] != 0.0 ? b1 : b0;
      pair &= treatment.response[i] == (y[i] - a * mu[i]) / m &&
              treatment.weights[i] == m * m;
    }
    check(pair, "the reparameterization reads the installed basis");
  }

  // --- Arm 4, the z divergence: the leg Arm 3 structurally cannot see, since
  // Arm 3 asserts amplitudes and the defect is in the NEXT draw. A
  // width-preserving swap to a DIFFERENT complementary pair must change that
  // draw's PARTITION. RED against a retained glue_.z (old z, new basis), green
  // once the amplitude conditional contracts basis[1] itself.
  {
    // an ASYMMETRIC fit surface, so the two groups' conditionals differ and a
    // mis-grouped draw is visible in the values rather than only in the stream
    std::vector<Forest<ConstantGaussianLeaf>> drawForests(2);
    drawForests[0].totalFits = std::vector<double>(n, 0.0);
    drawForests[1].totalFits = {1.0, 1.0, 1.0, 4.0, 4.0, 4.0};
    std::vector<double> drawY = {1.0, 1.0, 1.0, 8.0, 8.0, 8.0};
    // rows 0-2 control, rows 3-5 treated under the constructed indicator
    std::vector<double> grouped = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    std::vector<double> groupedBasis(2 * n), flippedBasis(2 * n);
    for (size_t i = 0; i < n; ++i) {
      groupedBasis[2 * i] = 1.0 - grouped[i];
      groupedBasis[2 * i + 1] = grouped[i];
      flippedBasis[2 * i] = grouped[i];
      flippedBasis[2 * i + 1] = 1.0 - grouped[i];
    }
    AmplitudeSpec groupedSpec;
    groupedSpec.z = grouped.data();
    groupedSpec.updateA = false;  // isolate the b block

    auto drawPair = [&](const std::vector<double>& basis, double& out0,
                        double& out1) {
      AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
        data, groupedSpec, amplitudePriors(groupedSpec));
      build(combiner);
      check(combiner.setForestBasis(1, basis.data(), 2),
            "the grouped basis installs");
      ext_rng* rng = makeSeamRng();
      combiner.drawGlue(rng, 1.0, drawY.data(), nullptr, drawForests, nullptr);
      ext_rng_destroy(rng);
      double aOut = 0.0;
      check(TestPeer::bcfGlue(combiner, aOut, out0, out1),
            "the K = 2 reading holds");
    };

    double keptB0 = 0.0, keptB1 = 0.0, flippedB0 = 0.0, flippedB1 = 0.0;
    drawPair(groupedBasis, keptB0, keptB1);
    drawPair(flippedBasis, flippedB0, flippedB1);
    // the SAME rng, the same data, the complementary grouping: the two blocks
    // must trade places rather than reproduce
    check(keptB0 != flippedB0 && keptB1 != flippedB1,
          "a width-preserving swap to a different pair changes the partition");
  }

  // --- Arm 5, the conditional reads the whole basis, not a shape. Two
  // discriminators, one per half, each keyed on something a two-scalar draw
  // over (a, b0, b1) structurally CANNOT do.
  //
  // (i) it cannot write a second prognostic coordinate at all: it addresses
  // three amplitudes and nothing else, so under q0 = 2 the added coordinate
  // would stay at the neutral 1.0 the widening entered it at.
  //
  // (ii) it never reads basis[1] beyond the treated indicator - it forms two
  // disjoint group accumulators keyed on it - so changing the CONTROL column
  // alone would leave its draw bitwise unmoved. The q-variate conditional
  // contracts the whole design row, so it must move; a 0.25/0.75 pair carries
  // exactly the widths an indicator pair has and a different model.
  {
    std::vector<double> weights = {0.5, 1.5, 2.0, 0.25, 1.0, 3.0};
    auto draw = [&](const std::vector<double>* prognostic,
                    const std::vector<double>* treatment) {
      AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
        data, spec, amplitudePriors(spec));
      build(combiner);
      if (prognostic != nullptr)
        check(combiner.setForestBasis(0, prognostic->data(), 2),
              "the q0 = 2 basis installs");
      if (treatment != nullptr)
        check(combiner.setForestBasis(1, treatment->data(), 2),
              "the continuous width-2 basis installs");
      ext_rng* rng = makeSeamRng();
      combiner.drawGlue(rng, 1.0, y.data(), weights.data(), forests, nullptr);
      ext_rng_destroy(rng);
      ChainStateData drawn;
      combiner.serializeGlue(drawn);
      return drawn.amplitudes;
    };

    std::vector<double> widened = draw(&wide, nullptr);
    check(widened.size() == 4 && widened[1] != 1.0,
          "a q0 = 2 basis has its second prognostic coordinate drawn, which a "
          "three-amplitude specialization could not write");

    std::vector<double> continuousA(2 * n), continuousB(2 * n);
    for (size_t i = 0; i < n; ++i) {
      continuousA[2 * i] = 0.25;
      continuousA[2 * i + 1] = 0.75;
      // the SAME treated column, a different control column: invisible to the
      // two-scalar path, load-bearing for the general one
      continuousB[2 * i] = 3.0 + static_cast<double>(i);
      continuousB[2 * i + 1] = 0.75;
    }
    std::vector<double> drawnA = draw(nullptr, &continuousA);
    std::vector<double> drawnB = draw(nullptr, &continuousB);
    check(drawnA.size() == 3 && drawnB.size() == 3 && drawnA != drawnB,
          "the control column moves the draw, which a group accumulator keyed "
          "on the treated column never reads");
  }

  printf("ok: forest basis ordering\n");
}

// (3) The q-variate amplitude conditional, which is the only one there is.
// Four arms: it recovers a known closed-form Gaussian posterior over a
// CONTINUOUS, non-orthogonal basis (the case the factorization exists for); on
// a K = 2 indicator shape it agrees with the two-scalar conditional that shape
// implies, which is what lets one path serve both; a scale mixture declared
// past forest 0 is drawn rather than frozen; and at K = 3 every per-forest
// array is sized by the forest count, which is the read that went out of
// bounds before.
static void testGeneralAmplitudeConditional() {
  const size_t n = 40;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));

  std::uint64_t state = 20260814u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  std::vector<double> z(n), y(n), w(n), mu(n), tau(n), other(n), wide(2 * n);
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    y[i] = 4.0 * (unif() - 0.5);
    w[i] = 0.5 + unif();
    mu[i] = 2.0 * (unif() - 0.5);
    tau[i] = 2.0 * (unif() - 0.5);
    other[i] = 2.0 * (unif() - 0.5);
    // an intercept and a continuous modifier: the crossproduct's off-diagonal
    // is then nonzero, so the unit triangles are NOT identity and the solve is
    // the general one rather than two scalar draws in disguise
    wide[2 * i] = 1.0;
    wide[2 * i + 1] = 3.0 * unif() - 1.0;
  }
  const double sigma = 0.8, aFixed = 1.25, priorVariance = 0.75;
  const double invSigmaSq = 1.0 / (sigma * sigma);

  // ---- the conditional recovers its own closed form ----
  {
    AmplitudeSpec spec;
    spec.z = z.data();
    spec.updateA = false;  // pin forest 0, so forest 1's block is all that moves
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec, priorVariance));
    combiner.setForestBasis(1, wide.data(), 2);
    TestPeer::setBcfGlue(combiner, aFixed, 0.0, 0.0);

    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    forests[0].totalFits = mu;
    forests[1].totalFits = tau;

    // P = I / priorVariance + sum_i w_i x_i x_i' / sigma^2 and
    // num = sum_i w_i x_i r_i / sigma^2, with x_i the basis row scaled by the
    // forest's own fit and r_i the residual net of a mu
    double p00 = 1.0 / priorVariance, p11 = p00, p01 = 0.0;
    double num0 = 0.0, num1 = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double x0 = wide[2 * i] * tau[i], x1 = wide[2 * i + 1] * tau[i];
      double r = y[i] - aFixed * mu[i];
      p00 += w[i] * x0 * x0 * invSigmaSq;
      p01 += w[i] * x0 * x1 * invSigmaSq;
      p11 += w[i] * x1 * x1 * invSigmaSq;
      num0 += w[i] * x0 * r * invSigmaSq;
      num1 += w[i] * x1 * r * invSigmaSq;
    }
    double det = p00 * p11 - p01 * p01;
    check(det > 0.0 && std::fabs(p01) > 1e-3,
          "the conditional fixture is positive definite and NOT orthogonal");
    double v00 = p11 / det, v11 = p00 / det, v01 = -p01 / det;
    double mean0 = v00 * num0 + v01 * num1, mean1 = v01 * num0 + v11 * num1;

    const size_t draws = 160000;
    double sum0 = 0.0, sum1 = 0.0, sq0 = 0.0, sq1 = 0.0, cross = 0.0;
    ext_rng* rng = makeSeamRng();
    double aOut = 0.0, b0Out = 0.0, b1Out = 0.0;
    for (size_t d = 0; d < draws; ++d) {
      combiner.drawGlue(rng, sigma, y.data(), w.data(), forests, nullptr);
      TestPeer::bcfGlue(combiner, aOut, b0Out, b1Out);
      sum0 += b0Out; sum1 += b1Out;
      sq0 += b0Out * b0Out; sq1 += b1Out * b1Out; cross += b0Out * b1Out;
    }
    ext_rng_destroy(rng);
    double scale = 1.0 / static_cast<double>(draws);
    double m0 = sum0 * scale, m1 = sum1 * scale;
    double c00 = sq0 * scale - m0 * m0, c11 = sq1 * scale - m1 * m1;
    double c01 = cross * scale - m0 * m1;
    // 4 Monte Carlo standard errors on each mean and each second moment; the
    // off-diagonal's, the widest, is 1% of it
    double se0 = std::sqrt(v00 * scale), se1 = std::sqrt(v11 * scale);
    double se00 = v00 * std::sqrt(2.0 * scale),
           se11 = v11 * std::sqrt(2.0 * scale),
           se01 = std::sqrt((v00 * v11 + v01 * v01) * scale);
    check(std::fabs(m0 - mean0) < 4.0 * se0 &&
            std::fabs(m1 - mean1) < 4.0 * se1,
          "the q-variate draw's mean is the conditional's mean");
    check(std::fabs(c00 - v00) < 4.0 * se00 &&
            std::fabs(c11 - v11) < 4.0 * se11 &&
            std::fabs(c01 - v01) < 4.0 * se01,
          "the q-variate draw's covariance is the conditional's inverse "
          "precision, off-diagonal included");
    check(aOut == aFixed, "a pinned block takes no draw and does not move");
    printf("ok: general amplitude conditional (rho %.3f, mean %.4f/%.4f "
           "against %.4f/%.4f)\n", c01 / std::sqrt(c00 * c11), m0, m1, mean0,
           mean1);
  }

  // ---- on an indicator shape it IS the two-scalar conditional ----
  // The two-scalar arithmetic that shape implies is written out here against
  // the same stream: a from the residual net of b_z tau, its scale-mixture
  // variance, then b0 and b1 from the residual net of the NEW a.
  //
  // The fixture is INTEGER-valued at unit sigma so that every accumulator is
  // exact: with no rounding in the sums, neither the compiler's fusion nor a
  // vectorized reduction can separate the two spellings, and what the a block
  // then compares is the SOLVE alone. The b blocks still take a rounded
  // residual (the new a is not exact), so they are asserted to rounding - the
  // strongest statement true of them, since the group accumulators form their
  // per-row products before a branch and the design-row loop does not.
  {
    const double aScale = 1.0;  // the mixture's
    std::vector<double> yE(n), wE(n), muE(n), tauE(n);
    for (size_t i = 0; i < n; ++i) {
      yE[i] = static_cast<double>(i % 9) - 4.0;
      wE[i] = 1.0 + static_cast<double>(i % 3);
      muE[i] = static_cast<double>(i % 5) - 2.0;
      tauE[i] = 2.0 - static_cast<double>(i % 4);
    }
    AmplitudeSpec shipped;
    shipped.z = z.data();
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, shipped, amplitudePriors(shipped, priorVariance));
    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    forests[0].totalFits = muE;
    forests[1].totalFits = tauE;

    ChainStateData before;
    combiner.serializeGlue(before);
    ext_rng* rng = makeSeamRng();
    combiner.drawGlue(rng, 1.0, yE.data(), wE.data(), forests, nullptr);
    ext_rng_destroy(rng);
    ChainStateData out;
    combiner.serializeGlue(out);

    ext_rng* replay = makeSeamRng();
    double aPrec = 1.0 / before.aVariance, aNum = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double bz = z[i] != 0.0 ? before.b1 : before.b0;
      double r = yE[i] - bz * tauE[i];
      aPrec += wE[i] * muE[i] * muE[i];
      aNum += wE[i] * muE[i] * r;
    }
    double aWant =
      aNum / aPrec + ext_rng_simulateStandardNormal(replay) / std::sqrt(aPrec);
    double rate = 0.5 * (aWant * aWant) + 0.5 * (aScale * aScale);
    double aVarianceWant = 1.0 / ext_rng_simulateGamma(replay, 1.0, 1.0 / rate);
    double p0 = 1.0 / priorVariance, p1 = p0, num0 = 0.0, num1 = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double r = yE[i] - aWant * muE[i];
      double prec = wE[i] * tauE[i] * tauE[i];
      double num = wE[i] * tauE[i] * r;
      if (z[i] != 0.0) { p1 += prec; num1 += num; }
      else { p0 += prec; num0 += num; }
    }
    double b0Want =
      num0 / p0 + ext_rng_simulateStandardNormal(replay) / std::sqrt(p0);
    double b1Want =
      num1 / p1 + ext_rng_simulateStandardNormal(replay) / std::sqrt(p1);
    ext_rng_destroy(replay);

    check(std::fabs(out.aVariance - aVarianceWant) <=
            1e-12 * std::fabs(aVarianceWant) &&
            std::fabs(out.b0 - b0Want) <= 1e-12 * std::fabs(b0Want) &&
            std::fabs(out.b1 - b1Want) <= 1e-12 * std::fabs(b1Want),
          "the q-variate sweep reproduces the two-scalar conditional on an "
          "indicator shape, off the same rng stream in the same order");
    // The a block is BITWISE on this fixture, which pins the solve end to end:
    // at q = 1 the square-root-free route divides the moment by the pivot ONCE
    // and lands on n / P + e / sqrt(P) exactly. Swapping in the Cholesky the
    // leaf models use divides twice by sqrt(P) instead and moves this by an
    // ulp - the one assertion in the suite that sees such a substitution
    // through the engine rather than in the helper (test_model.cpp).
    check(out.a == aWant,
          "the scalar block is BITWISE n / P + e / sqrt(P), which is what the "
          "square-root-free solve buys");
    printf("ok: the q-variate sweep is the two-scalar conditional on an "
           "indicator shape\n");
  }

  // ---- a scale mixture declared past forest 0 is drawn, not frozen ----
  // A K = 2 pair whose forest 1 declares a positive half-Cauchy scale is a
  // scale MIXTURE on that block: its prior variance is a live auxiliary, and
  // the sweep refreshes it straight after its own block, at every forest that
  // declares a scale. A path refreshing forest 0's alone would hold this at
  // its declared value for every sweep - a different model, not a different
  // rounding.
  {
    std::vector<double> indicator(2 * n);
    for (size_t i = 0; i < n; ++i) {
      indicator[2 * i] = 1.0 - z[i];
      indicator[2 * i + 1] = z[i];
    }
    // the calibration map gives no forest with a basis a scale mixture, so
    // the priors are handed to the combiner as they are
    const double declared = 0.5;
    AmplitudeSpec mixed;
    mixed.forests.resize(2);
    mixed.forests[1].kind = ForestKind::levels;
    mixed.forests[1].basis = indicator.data();
    mixed.forests[1].numBasisColumns = 2;
    std::vector<ForestAmplitudePrior> mixedPriors = {
      {1.0, 2.0, true}, {declared, 1.5, true}};

    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(data, mixed,
                                                           mixedPriors);
    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    forests[0].totalFits = mu;
    forests[1].totalFits = tau;
    ext_rng* rng = makeSeamRng();
    for (size_t sweep = 0; sweep < 40; ++sweep)
      combiner.drawGlue(rng, sigma, y.data(), w.data(), forests, nullptr);
    ChainStateData out;
    combiner.serializeGlue(out);
    ext_rng_destroy(rng);

    check(out.amplitudeVariances[1] != declared &&
            std::isfinite(out.amplitudeVariances[1]) &&
            out.amplitudeVariances[1] > 0.0,
          "a scale mixture declared past forest 0 is drawn, not frozen at the "
          "variance it was declared with");
    printf("ok: a second scale mixture is drawn (forest 1 variance %.4f "
           "against a declared %.4f)\n", out.amplitudeVariances[1], declared);
  }

  // ---- K = 3: every per-forest array is sized by the forest count ----
  // Before the K-length sizing the basis vector held bcf's two entries however
  // many forests the chain carried, and forest 2's multiplier read past it.
  {
    AmplitudeSpec spec;
    spec.z = z.data();
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec, priorVariance), 3);
    std::vector<Forest<ConstantGaussianLeaf>> forests(3);
    forests[0].totalFits = mu;
    forests[1].totalFits = tau;
    forests[2].totalFits = other;

    ext_rng* rng = makeSeamRng();
    combiner.drawGlue(rng, sigma, y.data(), w.data(), forests, nullptr);
    ext_rng_destroy(rng);

    const double* combined = combiner.combinedFits(forests);
    ForestResponse third =
      combiner.formForestResponse(2, forests, y.data(), w.data());
    bool finite = true;
    for (size_t i = 0; i < n; ++i)
      finite &= std::isfinite(combined[i]) && std::isfinite(third.response[i]) &&
                std::isfinite(third.weights[i]);
    check(finite,
          "a third forest combines, reparameterizes and draws its amplitude");
    printf("ok: general amplitude conditional at K = 3\n");
  }
}

// The forest cache rule (forestCacheGapRatio, common.hpp), pinned on the
// amplitude coupling, whose forests' working responses are reparameterized
// residuals over a redrawn multiplier: after every sweep, every forest's
// cached totalFits is within the additive-rounding bound of its leaves
// gathered in tree order. The shapes are the latent exact gate's (one
// predictor, two cells, one tree per forest) and an ensemble.
namespace {

struct CacheDriftShape {
  const char* name;
  std::size_t n, muTrees, tauTrees;
  bool twoCells;
};

struct CacheDriftFixture {
  std::vector<double> x, y, z;
  std::size_t p = 0;
};

// Data for one shape and family from a local xorshift stream, so the pins
// neither read nor shift the shared runif01() state.
CacheDriftFixture makeCacheDriftFixture(const CacheDriftShape& shape,
                                        ResponseFamily family,
                                        std::uint64_t seed) {
  std::uint64_t state = seed * 0x9E3779B97F4A7C15ULL + 1u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  auto normal = [&]() {
    double u = unif(), v = unif();
    return std::sqrt(-2.0 * std::log(u + 0x1.0p-60)) *
           std::cos(6.283185307179586 * v);
  };
  CacheDriftFixture out;
  std::size_t n = shape.n;
  out.p = shape.twoCells ? 1 : 3;
  out.x.resize(n * out.p);
  out.y.resize(n);
  out.z.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    double eta;
    if (shape.twoCells) {
      // z balanced within each cell, as the gate lays it out
      out.x[i] = static_cast<double>(i % 2);
      out.z[i] = static_cast<double>((i / 2) % 2);
      eta = (out.x[i] - 0.5) + out.z[i] * (0.5 + out.x[i]);
    } else {
      for (std::size_t j = 0; j < out.p; ++j) out.x[i + j * n] = unif();
      out.z[i] = unif() < 0.5 ? 1.0 : 0.0;
      eta = 2.0 * std::sin(3.0 * out.x[i]) + out.x[i + n] - 1.0 +
            out.z[i] * (0.5 + out.x[i + 2 * n]);
    }
    if (family == ResponseFamily::gaussian)
      out.y[i] = eta + 0.3 * normal();
    else if (family == ResponseFamily::probit)
      out.y[i] = eta + normal() > 0.0 ? 1.0 : 0.0;
    else
      out.y[i] = unif() < 1.0 / (1.0 + std::exp(-eta)) ? 1.0 : 0.0;
  }
  return out;
}

std::unique_ptr<Sampler<ConstantGaussianLeaf>> makeCacheDriftSampler(
    const CacheDriftShape& shape, ResponseFamily family,
    const CacheDriftFixture& data, ext_rng** rng) {
  SamplerOptions options;
  AmplitudeSpec spec;
  spec.family = family;
  spec.mu.numTrees = shape.muTrees;
  spec.tau.numTrees = shape.tauTrees;
  // the R default the fixture default shadows: 1 on a latent scale
  if (family != ResponseFamily::gaussian) spec.aPriorScale = 1.0;
  spec.z = data.z.data();
  return std::make_unique<Sampler<ConstantGaussianLeaf>>(
    data.x.data(), data.y.data(), shape.n, data.p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, rng);
}

const CacheDriftShape cacheDriftShapes[] = {
  {"gate shape", 400, 1, 1, true},
  {"ensemble shape", 200, 50, 25, false},
};

struct CacheDriftFamily {
  const char* name;
  ResponseFamily family;
};
const CacheDriftFamily cacheDriftFamilies[] = {
  {"probit", ResponseFamily::probit},
  {"logistic", ResponseFamily::logistic},
  {"gaussian", ResponseFamily::gaussian},
};

}  // namespace

// Sweeps per shape: at the gate's shape the rescaling move's gap passed the
// bound in every latent configuration long before 5000, and the ensemble's
// worst ratio is reached within its first few hundred sweeps.
static const std::size_t cacheDriftSweeps[] = {5000, 500};

static void testAmplitudeCacheDrift() {
  const std::uint64_t seeds[] = {11u, 12u, 13u};
  double worstOverall = 0.0;
  for (std::size_t s = 0; s < 2; ++s) {
    const CacheDriftShape& shape = cacheDriftShapes[s];
    for (const CacheDriftFamily& family : cacheDriftFamilies) {
      double worst = 0.0;
      std::size_t firstOver = 0;
      for (std::uint64_t seed : seeds) {
        CacheDriftFixture data =
          makeCacheDriftFixture(shape, family.family, seed);
        ext_rng* rng = makeSeamRng(static_cast<unsigned int>(seed));
        auto sampler = makeCacheDriftSampler(shape, family.family, data, &rng);
        const auto& chain = sampler->chain(0);
        std::vector<double> scaleMax(chain.numForests(), 1.0);
        Results results;
        for (std::size_t sweep = 1; sweep <= cacheDriftSweeps[s]; ++sweep) {
          sampler->run(1, 0, results);
          for (std::size_t f = 0; f < chain.numForests(); ++f) {
            double ratio = forestCacheGapRatio(chain, f, sweep, scaleMax[f]);
            if (ratio > forestCacheGapBound && firstOver == 0) firstOver = sweep;
            worst = std::max(worst, ratio);
          }
        }
        ext_rng_destroy(rng);
      }
      worstOverall = std::max(worstOverall, worst);
      if (worst > forestCacheGapBound)
        printf("  %s %s: worst ratio %.3g, first over the bound at sweep %zu\n",
               family.name, shape.name, worst, firstOver);
      std::string label = std::string("the amplitude coupling's cached fits "
                                      "carry additive rounding only (") +
                          family.name + ", " + shape.name + ")";
      check(worst <= forestCacheGapBound, label.c_str());
    }
  }
  printf("ok: amplitude cache drift (worst %.3g of bound %.3g)\n",
         worstOverall, forestCacheGapBound);
}

// A restore at a sweep boundary re-derives every forest's cache from its
// leaves in tree order, so it reproduces the gather bitwise. Its distance from
// the cache the run carried is then that cache's own gap, which
// testAmplitudeCacheDrift bounds after every sweep; a gap a transform had
// multiplied would be dropped here without warning.
static void testAmplitudeCacheRestore() {
  bool rederived = true;
  for (std::size_t s = 0; s < 2; ++s) {
    const CacheDriftShape& shape = cacheDriftShapes[s];
    for (const CacheDriftFamily& family : cacheDriftFamilies) {
      CacheDriftFixture data =
        makeCacheDriftFixture(shape, family.family, 21u);
      ext_rng* rng = makeSeamRng(21u);
      auto sampler = makeCacheDriftSampler(shape, family.family, data, &rng);
      const auto& before = sampler->chain(0);
      Results results;
      sampler->run(cacheDriftSweeps[s], 0, results);

      SamplerStateData state;
      sampler->getState(state);
      ext_rng* rng2 = makeSeamRng(22u);
      auto restored = makeCacheDriftSampler(shape, family.family, data, &rng2);
      check(restored->setState(state, nullptr),
            "an amplitude-coupled state restores");

      // the restored cache is the live leaves gathered in tree order, bitwise
      for (std::size_t f = 0; f < before.numForests(); ++f) {
        std::size_t numTrees = before.numTreesInForest(f);
        std::vector<double> fits(shape.n * numTrees);
        TestPeer::forestTreeFits(before, f, fits.data());
        std::vector<double> rebuilt = forestTotals(*restored, 0, f);
        for (std::size_t i = 0; i < shape.n; ++i) {
          double gather = 0.0;
          for (std::size_t t = 0; t < numTrees; ++t)
            gather += fits[t * shape.n + i];
          rederived &= rebuilt[i] == gather;
        }
      }
      ext_rng_destroy(rng2);
      ext_rng_destroy(rng);
    }
  }
  check(rederived, "a restore re-derives every forest's cache from its leaves");
  printf("ok: amplitude cache restore\n");
}

// keepTrees slot addressing under thinning: a slot is (savedSlotBase +
// sampleNum), sampleNum = iteration / numThin - numBurnIn, a thinned counter
// numThin = 1 cannot exercise. Four slots at thin 3 are kept; the last is
// recorded on the final sweep, so predicting from it reconstructs the live
// prognostic fit up to the cache's additive rounding, where a misaddressed
// store would leave it an earlier draw. Local generators, so the shared
// runif01 stream neither shifts nor is shifted.
static void testAmplitudeKeepTreesThinnedSlot() {
  std::uint64_t state = 20260925u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const std::size_t n = 300, p = 3, numSlots = 4, thin = 3;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = unif();
  for (std::size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + 2 * n];
    y[i] = mu + z[i] * tau + 0.2 * (unif() - 0.5);
  }

  SamplerOptions options;
  options.keepTrees = true;
  options.numSamplesToStore = numSlots;
  options.numThin = thin;
  AmplitudeSpec spec;
  spec.mu.numTrees = 40;
  spec.tau.numTrees = 20;
  spec.z = z.data();
  ext_rng* rng = makeSeamRng(24601u);
  Sampler<ConstantGaussianLeaf> sampler(x.data(), y.data(), n, p, nullptr,
                                        nullptr, 1.0, 3.0, 0.37804942330213542,
                                        options, spec, &rng);
  Results results;
  sampler.run(50, numSlots, results);

  // predict reads the saved prognostic slots: scale * mu_saved + shift
  double scale = sampler.fitScale();
  std::vector<double> muLive(n), pred(n * numSlots);
  sampler.forestTotalFits(0, 0, muLive.data());
  sampler.predict(x.data(), n, 1, pred.data());

  const double* last = pred.data() + (numSlots - 1) * n;
  const double* previous = pred.data() + (numSlots - 2) * n;
  double d0 = last[0] - scale * muLive[0];
  double dPrevious = previous[0] - scale * muLive[0];
  double spread = 0.0, spreadPrevious = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    spread = std::max(spread, std::fabs((last[i] - scale * muLive[i]) - d0));
    spreadPrevious =
      std::max(spreadPrevious,
               std::fabs((previous[i] - scale * muLive[i]) - dPrevious));
  }
  bool finite = true;
  for (double v : pred) finite &= std::isfinite(v);
  printf("  thinned slot spread %.3g (previous slot %.3g)\n", spread,
         spreadPrevious);
  check(finite, "keepTrees numThin > 1 stored slots stay finite");
  check(spread < 1.0e-12,
        "keepTrees numThin > 1 last saved slot tracks the live prognostic fit");
  check(spreadPrevious > 1.0e-6,
        "keepTrees numThin > 1 earlier slot holds an earlier draw");
  ext_rng_destroy(rng);
  printf("ok: amplitude keepTrees thinned slot\n");
}

// (4) The amplitude blocks are addressed THROUGH the per-forest offsets. With a
// two-column prognostic basis the layout is (a0, a1)(b0, b1), so the wire
// format's b0/b1 live at 2 and 3; the retired accessors read 1 and 2 - forest
// 0's second coordinate and forest 1's first. Unconstructible while every
// prognostic basis was one all-ones column, which is why nothing above catches
// it.
static void testAmplitudeOffsetIndexing() {
  const size_t n = 6;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));

  std::vector<double> z = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  std::vector<double> mu = {0.5, -1.5, 2.0, 0.25, -0.75, 1.0};
  std::vector<double> tau = {1.0, 0.5, -2.0, 1.5, 0.25, -0.5};
  std::vector<double> wide(2 * n);
  for (size_t i = 0; i < n; ++i) {
    wide[2 * i] = 1.0;
    wide[2 * i + 1] = 0.5 * static_cast<double>(i) - 1.0;
  }
  // four DISTINCT amplitudes, so an accessor off by one coordinate cannot pass
  const double a = 1.5, b0 = -0.5, b1 = 0.25;

  AmplitudeSpec spec;
  spec.z = z.data();
  AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
    data, spec, amplitudePriors(spec));
  combiner.setForestBasis(0, wide.data(), 2);

  // the RAGGED spelling, which is the only one that can name this layout: the
  // widened prognostic block's second coordinate is where the retired
  // three-scalar reading put b0
  ChainStateData glue;
  glue.hasAmplitudes = true;
  glue.amplitudeWidths = {2, 2};
  glue.amplitudes = {a, 1.0, b0, b1};
  glue.amplitudeVariances = {1.0, 1.0};
  combiner.restoreGlue(glue);

  // The round trip alone is NOT the guard: restore and report went through the
  // same accessors, so the retired pair aliased both together and reads its own
  // writes back (measured). The multiplier arm below is what catches it, by
  // reading the blocks through a third path that always used the offsets.
  ChainStateData reported;
  combiner.serializeGlue(reported);
  check(reported.amplitudeWidths == std::vector<size_t>{2, 2} &&
          reported.amplitudes == glue.amplitudes,
        "the glue channel reads the treatment block at its own offset under a "
        "wide prognostic basis");
  // the bcf-shaped reading REFUSES this layout rather than answering for it,
  // which is what keeps a K = 2, q = (1, 2) reader off a wider model
  double aOut = 0.0, b0Out = 0.0, b1Out = 0.0;
  check(!TestPeer::bcfGlue(combiner, aOut, b0Out, b1Out),
        "the three-scalar reading refuses a layout that is not bcf's");

  // the same basis installs again, and a zero-width or non-finite one is
  // refused
  check(combiner.setForestBasis(0, wide.data(), 2),
        "the same wide basis installs again");
  check(!combiner.setForestBasis(0, wide.data(), 0),
        "a zero-width basis is refused");
  check(!combiner.setForestBasis(2, wide.data(), 1),
        "a forest index past the last is refused");
  std::vector<double> nonFinite(n, std::numeric_limits<double>::infinity());
  check(!combiner.setForestBasis(1, nonFinite.data(), 1),
        "a non-finite basis value is refused");
  combiner.restoreGlue(glue);

  std::vector<Forest<ConstantGaussianLeaf>> forests(2);
  forests[0].totalFits = mu;
  forests[1].totalFits = tau;
  const double* combined = combiner.combinedFits(forests);
  bool blend = true;
  for (size_t i = 0; i < n; ++i) {
    // the widening enters at the neutral amplitude 1.0, so the prognostic
    // multiplier is a + 1.0 * wide_i; an accessor that wrote b0 there instead
    // would move it on every row
    double m0 = a * wide[2 * i] + 1.0 * wide[2 * i + 1];
    double bz = z[i] != 0.0 ? b1 : b0;
    blend &= combined[i] == std::fma(m0, mu[i], bz * tau[i]);
  }
  check(blend,
        "a glue restore under a wide prognostic basis leaves the prognostic "
        "multiplier's own coordinates alone");

  printf("ok: amplitude offset indexing\n");
}

// The caller-supplied per-forest observation weight, on the three questions
// only the engine can answer: the refusal is a returned false and it perturbs
// nothing; the zeroed rows' sufficient statistics are invariant to their own
// responses; and the sigma posterior's degrees of freedom never see the
// channel. The end-to-end null gate, the consumer case and the surface
// refusals are the R suite's (inst/tinytest/test-forest-weights.R).
static void testForestWeights() {
  // A local stream, so adding this test does not shift the shared runif01()
  // state the hardcoded characteristic values downstream depend on.
  std::uint64_t state = 20260810u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };

  // ---- the zeroed rows' node statistics are invariant to their responses ----
  // With s_i = 0 on a subset S, forest 1's sumWeights and sumWeightedResponse
  // must be BITWISE unchanged when S's RESPONSES are replaced by arbitrary
  // other finite values. NOT stated as "zeroed equals dropped": the suffstat
  // kernel sums 5-wide groups after a length % 5 prologue, so physically
  // removing rows re-associates the sum and moves the last ulp. Every row here
  // is TREATED, whose multiplier is exactly one, so the exclusion is the weight
  // channel's alone - on a control row the zero multiplier would already zero
  // both quantities and the check would be vacuous. The substituted values are
  // enormous, so this doubles as the probe that a zero weight never meets an
  // amplified response and yields NaN.
  {
    const size_t m = 64;
    std::vector<double> xs(m), ys(m), yAlt(m), w(m), sMask(m), muFits(m),
      tauFits(m), zs(m, 1.0);
    for (size_t i = 0; i < m; ++i) {
      xs[i] = unif();
      ys[i] = 0.8 * unif() - 0.4;
      w[i] = 0.5 + unif();
      muFits[i] = 0.3 * unif();
      tauFits[i] = 0.2 * unif();
      sMask[i] = i % 5 == 0 ? 0.0 : 1.0;
      yAlt[i] = sMask[i] == 0.0 ? (i % 2 == 0 ? 1.0e300 : -1.0e300) : ys[i];
    }

    ColumnStore store;
    built(store.build(xs.data(), m, 1, 20));
    AmplitudeSpec spec;
    spec.z = zs.data();
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      store, spec, amplitudePriors(spec));
    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    forests[0].totalFits = muFits;
    forests[1].totalFits = tauFits;

    // the combiner's pair, composed with s exactly as the chain composes it the
    // moment formForestResponse returns; the returned pointers alias combiner
    // scratch, so each pair is copied out before the next call
    std::vector<double> yBase, wBase, ySub, wSub;
    auto formPair = [&](const double* response, std::vector<double>& outY,
                        std::vector<double>& outW) {
      ForestResponse fr =
        combiner.formForestResponse(1, forests, response, w.data());
      outY.assign(fr.response, fr.response + m);
      outW.resize(m);
      for (size_t i = 0; i < m; ++i) outW[i] = fr.weights[i] * sMask[i];
    };
    formPair(ys.data(), yBase, wBase);
    formPair(yAlt.data(), ySub, wSub);

    bool substituted = false;
    for (size_t i = 0; i < m; ++i)
      if (sMask[i] == 0.0 && std::fabs(ySub[i]) > 1.0e200) substituted = true;
    check(substituted, "the excluded rows really carry substituted responses");

    RowedTree treeA, treeB;
    treeA.initialize(m);
    treeB.initialize(m);
    Rule rule;
    rule.variableIndex = 0;
    rule.setSplitIndex(static_cast<int32_t>(store.numCuts[0] / 2));
    treeA.birth(store, 0, rule, yBase.data(), wBase.data());
    treeB.birth(store, 0, rule, ySub.data(), wSub.data());
    treeA.sumLeavesUnder(0, yBase.data(), wBase.data());
    treeB.sumLeavesUnder(0, ySub.data(), wSub.data());
    treeA.bottomScratch.clear();
    treeA.fillBottom(0, treeA.bottomScratch);
    treeB.bottomScratch.clear();
    treeB.fillBottom(0, treeB.bottomScratch);

    bool invariant = treeA.bottomScratch.size() == 2 &&
                     treeB.bottomScratch.size() == 2;
    for (size_t b = 0; b < treeA.bottomScratch.size() && invariant; ++b) {
      const Node& na(treeA.at(treeA.bottomScratch[b]));
      const Node& nb(treeB.at(treeB.bottomScratch[b]));
      invariant = na.numObservations > 0 &&
                  na.sumWeights == nb.sumWeights &&
                  na.sumWeightedResponse == nb.sumWeightedResponse &&
                  std::isfinite(nb.sumWeightedResponse);
    }
    check(invariant,
          "zero-weight rows leave the node statistics bitwise untouched");
  }

  const size_t n = 240, p = 3;
  std::vector<double> x(n * p), y(n), z(n), unitWeights(n, 1.0), zeros(n, 0.0);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    double mu = std::sin(3.0 * x[i]) + x[i + n];
    double tau = 1.0 + 2.0 * x[i + 2 * n];
    y[i] = mu + z[i] * tau + 0.2 * (unif() - 0.5);
  }

  SamplerOptions options;
  options.numTrees = 20;
  AmplitudeSpec spec;
  spec.mu.numTrees = 20;
  spec.tau.numTrees = 10;
  spec.z = z.data();

  // ---- the refusal is the engine's, and it installs and perturbs nothing ----
  // A single-forest chain handed a non-null per-forest pointer would take the
  // composed path and draw a different chain, so the refusal must land before
  // anything is stored; a multinomial carries K forests, so a forest-count
  // probe in place of the capability probe would let it through.
  ext_rng* rngRefused = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER,
                                       nullptr);
  ext_rng* rngPlain = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER,
                                     nullptr);
  ext_rng_setSeed(rngRefused, 20260810u);
  ext_rng_setSeed(rngPlain, 20260810u);
  ConstantLeafSampler refused(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rngRefused);
  ConstantLeafSampler plain(x.data(), y.data(), n, p, nullptr, nullptr,
                            ResponseFamily::gaussian, 1.0, 3.0,
                            0.37804942330213542, options, &rngPlain);
  check(refused.capabilities().amplitudeCoupling == nullptr,
        "a single-forest sampler admits no per-forest weight");
  check(!refused.setForestWeights(0, unitWeights.data()),
        "a single-forest sampler refuses a per-forest weight");

  const size_t numSamples = 20;
  std::vector<double> sigmaRefused(numSamples), sigmaPlain(numSamples),
    fitsRefused(n * numSamples), fitsPlain(n * numSamples);
  Results resultsRefused, resultsPlain;
  resultsRefused.sigma = sigmaRefused.data();
  resultsRefused.trainingFits = fitsRefused.data();
  resultsPlain.sigma = sigmaPlain.data();
  resultsPlain.trainingFits = fitsPlain.data();
  refused.run(10, numSamples, resultsRefused);
  plain.run(10, numSamples, resultsPlain);
  bool unperturbed = true;
  for (size_t s = 0; s < numSamples && unperturbed; ++s)
    unperturbed = sigmaRefused[s] == sigmaPlain[s];
  for (size_t i = 0; i < n * numSamples && unperturbed; ++i)
    unperturbed = fitsRefused[i] == fitsPlain[i];
  check(unperturbed, "a refused per-forest weight leaves the draws bitwise");
  ext_rng_destroy(rngPlain);
  ext_rng_destroy(rngRefused);

  {
    const size_t K = 3;
    std::vector<int> counts(n * K, 0);
    std::vector<double> trials(n, 1);
    for (size_t i = 0; i < n; ++i) counts[(i % K) * n + i] = 1;
    MultinomialSpec multinomialSpec;
    multinomialSpec.numCategories = K;
    multinomialSpec.counts = counts.data();
    multinomialSpec.trials = trials.data();
    multinomialSpec.forest.numTrees = 10;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(rng, 20260811u);
    ConstantLeafSampler multinomial(x.data(), n, p, options, multinomialSpec,
                                    &rng);
    check(multinomial.numForests() == K &&
            multinomial.capabilities().amplitudeCoupling == nullptr,
          "a multinomial sampler admits no per-forest weight despite K forests");
    check(!multinomial.setForestWeights(1, unitWeights.data()),
          "a multinomial sampler refuses a per-forest weight");
    ext_rng_destroy(rng);
  }

  // ---- BCF installs, refuses an out-of-range forest, and keeps the df ----
  // The sigma posterior's degrees of freedom are nu_0 + #{w_i > 0} over the
  // RESPONSE model's own precisions, so pinning those pins the df; a per-forest
  // weight lives on the chain and must never reach them.
  ext_rng* rngBCF = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rngBCF, 20260812u);
  ConstantLeafSampler bcf(x.data(), y.data(), n, p, unitWeights.data(), nullptr,
                          1.0, 3.0, 0.37804942330213542, options, spec,
                          &rngBCF);
  check(bcf.capabilities().amplitudeCoupling != nullptr,
        "a BCF sampler admits a per-forest weight");
  check(!bcf.setForestWeights(2, zeros.data()),
        "a per-forest weight on a forest index out of range is refused");
  check(bcf.setForestWeights(1, zeros.data()) &&
          bcf.setForestWeights(1, nullptr) &&
          bcf.setForestWeights(1, zeros.data()),
        "a per-forest weight installs, clears, and reinstalls");

  // the df itself, not the draw it feeds: nu_0 = 3 plus the count of positive
  // OBSERVATION weights, all n of which are one here
  double dfBefore = TestPeer::sigmaDegreesOfFreedom(bcf.chain(0));
  std::vector<double> sigmaBCF(numSamples), fitsBCF(n * numSamples);
  Results resultsBCF;
  resultsBCF.sigma = sigmaBCF.data();
  resultsBCF.trainingFits = fitsBCF.data();
  bcf.run(10, numSamples, resultsBCF);
  check(dfBefore == 3.0 + static_cast<double>(n) &&
          TestPeer::sigmaDegreesOfFreedom(bcf.chain(0)) == dfBefore,
        "an all-zero per-forest weight leaves the sigma posterior df at nu + n");
  bool finite = true;
  for (size_t s = 0; s < numSamples && finite; ++s) finite = sigmaBCF[s] > 0.0;
  for (size_t i = 0; i < n * numSamples && finite; ++i)
    finite = std::isfinite(fitsBCF[i]);
  check(finite, "an all-zero per-forest weight keeps the run finite");
  ext_rng_destroy(rngBCF);

  printf("ok: per-forest observation weights\n");
}

// Build a one-hot n x K category-major count matrix and unit trials from
// single-trial labels - the count-native combiner's single-trial input, whose
// draw stream and working response reduce byte-for-byte to the label path.
static void oneHotCounts(const std::vector<int>& labels, size_t K,
                         std::vector<int>& counts, std::vector<double>& trials) {
  size_t n = labels.size();
  counts.assign(n * K, 0);
  trials.assign(n, 1);
  for (size_t i = 0; i < n; ++i)
    counts[static_cast<size_t>(labels[i]) * n + i] = 1;
}

/// \p numSweeps sweeps' training fits, those of every chain.
static std::vector<double> creationDraws(SamplerBase& sampler,
                                         size_t numSweeps) {
  SamplerShape shape = sampler.shape();
  std::vector<double> fits(shape.numObservations * shape.numReportedLocations *
                           shape.numChains * numSweeps);
  Results results;
  results.trainingFits = fits.data();
  sampler.run(0, numSweeps, results);
  return fits;
}

// Every factory's sampler reads a sparse design through its CSC arrays, and its
// draws are the dense block's bit for bit, whether the store densifies the
// columns or keeps them in rank storage.
static void testCreationsReadSparsePredictors() {
  std::uint64_t savedRngState = rngState;
  CreationFixture fixture;
  const size_t numChains = 2, numSweeps = 12;
  for (CreationRoute route : creationRoutes) {
    for (double threshold : {0.0, sparseDensityThreshold}) {
      SamplerOptions options;
      options.numTrees = 6;
      options.numChains = numChains;
      options.sparseDensityThreshold = threshold;
      SamplerOptions sparse = options;
      sparse.predictors = fixture.sparseSource();
      std::vector<ext_rng*> denseRngs = makeDrawRngs(numChains, 6400);
      std::vector<ext_rng*> sparseRngs = makeDrawRngs(numChains, 6400);
      std::unique_ptr<SamplerBase> ofDense = fixture.create(
        route, fixture.design.dense.data(), options, denseRngs.data());
      std::unique_ptr<SamplerBase> ofSparse =
        fixture.create(route, nullptr, sparse, sparseRngs.data());
      std::string name = std::string("sparse creation, ") + nameOf(route);
      bool rank = threshold > 0.0;
      bool made = ofDense != nullptr && ofSparse != nullptr;
      check(made && ofSparse->data().columnIsCscBacked(0) &&
              ofSparse->data().columnIsSparse(0) == rank &&
              !ofSparse->data().columnIsSparse(3),
            (name + ": the store holds the CSC columns").c_str());
      if (made) {
        std::vector<double> dense = creationDraws(*ofDense, numSweeps);
        std::vector<double> csc = creationDraws(*ofSparse, numSweeps);
        check(dense == csc,
              (name + (rank ? ": rank storage draws the dense block's"
                            : ": densified columns draw the dense block's"))
                .c_str());
      }
      ofSparse.reset();
      ofDense.reset();
      destroyDrawRngs(sparseRngs);
      destroyDrawRngs(denseRngs);
    }
  }
  rngState = savedRngState;
  printf("ok: every creation reads sparse predictors\n");
}

// Which compositions each factory builds, one row an option and one column a
// route: what a factory cannot honor it refuses, and none is dropped. A refused
// creation takes no store: the one over a store builds a fresh one each time.
static void testFactoriesRefuseAlike() {
  std::uint64_t savedRngState = rngState;
  const CreationFixture fixture;
  CreationFixture binary = fixture;
  binary.family = ResponseFamily::probit;
  for (double& y : binary.y) y = y > 0.0 ? 1.0 : 0.0;
  const std::int8_t rising[] = {1, 0, 0, 0}, none[] = {0, 0, 0, 0};
  const size_t covariate[] = {2}, first[] = {0};
  const std::vector<double> trials(CreationFixture::n, 2.0);
  const ColumnKind categorical[] = {ColumnKind::categorical,
                                    ColumnKind::numeric, ColumnKind::numeric,
                                    ColumnKind::numeric};
  const std::uint32_t levels[] = {3, 0, 0, 0};
  std::vector<double> x = fixture.design.dense;
  for (size_t i = 0; i < CreationFixture::n; ++i)
    x[i] = static_cast<double>(i % 3);
  using Edit = std::function<void(SamplerOptions&)>;
  auto linear = [&](SamplerOptions& o) {
    o.leafCovariateColumns = covariate;
    o.numLeafCovariates = 1;
  };
  auto categoricalFirst = [&](SamplerOptions& o) {
    o.predictors.columnTypes = categorical;
    o.predictors.categoryCounts = levels;
  };
  auto monotone = [&](SamplerOptions& o) { o.monotoneDirections = rising; };
  auto variance = [](SamplerOptions& o) { o.numVarianceTrees = 2; };
  auto single = [](SamplerOptions& o) { o.fp32Residual = true; };
  auto both = [](Edit a, Edit b) {
    return [a, b](SamplerOptions& o) { a(o); b(o); };
  };
  struct Row {
    const char* name;
    Edit edit;
    bool built[4];  // in creationRoutes' order
    const CreationFixture* response = nullptr;  // the gaussian one's where null
  };
  const Row rows[] = {
    {"nothing more", [](SamplerOptions&) {}, {true, true, true, true}},
    {"trials", [&](SamplerOptions& o) { o.trials = trials.data(); },
     {false, false, false, false}},
    {"a monotone constraint", monotone, {true, true, false, false}},
    {"directions all 0",
     [&](SamplerOptions& o) { o.monotoneDirections = none; },
     {true, true, true, true}},
    {"a linear leaf", linear, {true, true, false, false}},
    {"a linear leaf under a constraint", both(linear, monotone),
     {false, false, false, false}},
    {"a linear leaf on a categorical column",
     both(categoricalFirst,
          [&](SamplerOptions& o) {
            o.leafCovariateColumns = first;
            o.numLeafCovariates = 1;
          }),
     {false, false, false, false}},
    {"a variance forest", variance, {true, true, false, false}},
    {"a variance forest beside a linear leaf", both(linear, variance),
     {false, false, false, false}},
    {"a variance forest under a constraint", both(monotone, variance),
     {false, false, false, false}},
    {"single precision", single, {true, true, true, false}},
    {"a probit response", [](SamplerOptions&) {}, {true, true, true, true},
     &binary},
    {"single precision under a probit response", single,
     {true, true, true, false}, &binary},
    {"Student-t errors", [](SamplerOptions& o) { o.residualDf = 4.0; },
     {true, true, false, true}},
    {"single precision with a linear leaf", both(linear, single),
     {false, false, false, false}},
    {"single precision under a constraint", both(monotone, single),
     {true, true, false, false}},
    {"single precision with a variance forest", both(variance, single),
     {true, true, false, false}},
    {"a categorical column", categoricalFirst, {true, true, true, true}},
    {"a constraint on a categorical column", both(monotone, categoricalFirst),
     {false, false, false, false}},
  };
  std::vector<ext_rng*> rngs = makeDrawRngs(1, 6600);
  for (const Row& row : rows) {
    SamplerOptions options;
    options.numTrees = 4;
    row.edit(options);
    for (size_t r = 0; r < 4; ++r) {
      const CreationFixture& made = row.response ? *row.response : fixture;
      std::unique_ptr<SamplerBase> sampler =
        made.create(creationRoutes[r], x.data(), options, rngs.data());
      check((sampler != nullptr) == row.built[r],
            (std::string(nameOf(creationRoutes[r])) + ", " + row.name +
             (row.built[r] ? ": built" : ": refused"))
              .c_str());
      if (sampler == nullptr) continue;
      const bool isSingle =
        dynamic_cast<Sampler<ConstantGaussianLeaf, float>*>(sampler.get()) ||
        dynamic_cast<Sampler<MonotoneConstantGaussianLeaf, float>*>(
          sampler.get());
      check(isSingle == options.fp32Residual,
            (std::string(nameOf(creationRoutes[r])) + ", " + row.name +
             ": the residual is in the precision asked for")
              .c_str());
    }
  }
  destroyDrawRngs(rngs);
  rngState = savedRngState;
  printf("ok: every factory refuses what it cannot honor\n");
}

// A single-precision sampler over a store built beforehand draws what one that
// builds the same store draws.
static void testSinglePrecisionOverStore() {
  std::uint64_t savedRngState = rngState;
  const CreationFixture fixture;
  std::vector<std::vector<double>> draws;
  for (CreationRoute route :
       {CreationRoute::ingesting, CreationRoute::overStore}) {
    SamplerOptions options;
    options.numTrees = 6;
    options.numChains = 2;
    options.fp32Residual = true;
    std::vector<ext_rng*> rngs = makeDrawRngs(2, 6700);
    std::unique_ptr<SamplerBase> sampler = fixture.create(
      route, fixture.design.dense.data(), options, rngs.data());
    check(dynamic_cast<Sampler<ConstantGaussianLeaf, float>*>(
            sampler.get()) != nullptr,
          "single precision: the residual is held in it");
    if (sampler != nullptr) draws.push_back(creationDraws(*sampler, 12));
    sampler.reset();
    destroyDrawRngs(rngs);
  }
  check(draws.size() == 2 && draws[0] == draws[1],
        "single precision: a sampler over a store draws what one that builds "
        "it draws");
  rngState = savedRngState;
  printf("ok: single precision over a store\n");
}

// A sampler created under a mask runs under it, in every chain and through
// every factory: what the rows out hold moves nothing it draws, installing the
// same mask again moves nothing, and without the mask they do move it. A mask
// with a value other than 0 and 1 makes no sampler.
static void testCreationsInstallTheMask() {
  std::uint64_t savedRngState = rngState;
  const CreationFixture gaussian;
  const size_t n = CreationFixture::n, numChains = 2, numSweeps = 8;
  std::vector<double> mask(n, 1.0);
  for (size_t i = 3; i < n; i += 7) mask[i] = 0.0;
  auto draws = [&](CreationRoute route, const CreationFixture& data,
                   const double* active, bool again) {
    SamplerOptions options;
    options.numTrees = 6;
    options.numChains = numChains;
    options.activeRows = active;
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 6500);
    std::unique_ptr<SamplerBase> sampler =
      data.create(route, data.design.dense.data(), options, rngs.data());
    std::vector<double> fits;
    if (sampler != nullptr) {
      if (again)
        check(sampler->setActiveRows(active), "the same mask installs again");
      // of the rows in: a row out keeps its fit to the rounding its response
      // brings, and its multiplier
      for (size_t i = 0; double fit : creationDraws(*sampler, numSweeps))
        if (mask[i++ % n] != 0.0) fits.push_back(fit);
    }
    sampler.reset();
    destroyDrawRngs(rngs);
    return fits;
  };
  std::vector<double> fractional = mask;
  fractional[5] = 0.5;
  // the gaussian response takes the mask as it is constructed and the binary
  // ones as the chain does, so each stands for its kind
  const std::pair<const char*, ResponseFamily> families[] = {
    {"gaussian", ResponseFamily::gaussian},
    {"probit", ResponseFamily::probit},
    {"logistic", ResponseFamily::logistic}};
  for (auto [familyName, family] : families) {
    const bool binary = family != ResponseFamily::gaussian;
    CreationFixture fixture = gaussian;
    fixture.family = family;
    if (binary)
      for (double& y : fixture.y) y = y > 0.0 ? 1.0 : 0.0;
    CreationFixture other = fixture;
    for (size_t i = 3; i < n; i += 7) {
      other.y[i] =
        binary ? 1.0 - fixture.y[i] : 500.0 + static_cast<double>(i);
      other.basis[i] = -80.0;
      for (size_t k = 0; k < CreationFixture::numCategories; ++k)
        other.counts[k * n + i] = 0;
      other.counts[i] = other.trials[i] = 9;
    }
    for (CreationRoute route : creationRoutes) {
      if (binary && route == CreationRoute::multinomial) continue;
      std::string name = std::string("creation mask, ") + nameOf(route) +
                         ", " + familyName;
      std::vector<double> masked = draws(route, fixture, mask.data(), false);
      check(!masked.empty() &&
              masked == draws(route, other, mask.data(), false),
            (name + ": the rows out move no chain's draws").c_str());
      check(masked == draws(route, fixture, mask.data(), true),
            (name + ": the mask is already in force").c_str());
      check(draws(route, fixture, nullptr, false) !=
              draws(route, other, nullptr, false),
            (name + ": without it those rows move the draws").c_str());
      check(draws(route, fixture, fractional.data(), false).empty(),
            (name + ": a value other than 0 and 1 is refused").c_str());
    }
  }
  rngState = savedRngState;
  printf("ok: every creation installs its mask\n");
}

// The margins against sums in long double, the fits moving inside the sweep as
// the trees move them. A row's successes are half its trials here, so its
// working response is its margin. The rows are ordinary ones and those whose
// sum has no digits left: the others far below the category's own fit, or far
// above the fits the sweep began with. With two categories the margin is the
// other's fit to the bit. Under category offsets the margins are of the fits
// with their offsets, as each category's update has just left them, and the
// working response is short of the category's own.
static void testMultinomialMargins() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 13580u);
  // each row's fits, repeated over the categories, as the sweep starts and
  // after their own update
  std::vector<std::vector<double>> before = {
    {0.3, -1.2, 0.9, 0.0},
    {0.0, -800.0, -801.0, -800.5},
    {-800.0, -900.0, 2.0, -810.0},
    {0.0, -738.0, -739.0, -738.5},
    {1.0, 2.0, 3.0, 4.0},
    {-3.0, -3.0, -3.0, -3.0},
    {500.0, 700.0, -700.0, 0.0}
  };
  std::vector<std::vector<double>> moves = {
    {0.4, 0.1, -0.6, 0.2},
    {0.5, 0.25, 1.0, -0.5},
    {0.0, 1.0, -900.0, 2.0},
    {1.0, 2.0, 3.0, 4.0},
    {900.0, 650.0, -20.0, 720.0},
    {-800.0, -750.0, -900.0, -770.0},
    {1.0, -1500.0, 2.0, 0.0}
  };
  for (auto* rows : {&before, &moves})
    for (int i = 0; i < 40; ++i) {
      std::vector<double> row(4);
      for (double& value : row)
        value = 6.0 * ext_rng_simulateContinuousUniform(rng) - 3.0;
      rows->push_back(std::move(row));
    }
  const size_t n = before.size();
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));
  auto checkMargins = [&](size_t K, bool offset) {
    const std::vector<int> counts(n * K, 1);
    const std::vector<double> trials(n, 2);
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);
    std::vector<Forest<ConstantGaussianLeaf>> forests(K);
    for (size_t k = 0; k < K; ++k) {
      forests[k].totalFits.resize(n);
      for (size_t i = 0; i < n; ++i)
        forests[k].totalFits[i] = before[i][k % 4] + 0.01 * k;
    }
    std::vector<double> offsets(n * K, 0.0);
    if (offset) {
      for (size_t k = 0; k < K; ++k)
        for (size_t i = 0; i < n; ++i)
          offsets[k * n + i] = 0.75 * static_cast<double>((k + i) % 5) - 1.5;
      combiner.setCategoryOffset(offsets.data());
    }
    // category j's fit with its offset at row i, as the forests hold it now
    auto fitOf = [&](size_t j, size_t i) {
      return forests[j].totalFits[i] + offsets[j * n + i];
    };

    bool same = true;
    // two sweeps in order, then an entry in the middle
    std::vector<size_t> visits;
    for (size_t k = 0; k < 2 * K; ++k)
      visits.push_back(k % K);
    visits.push_back(K / 2);
    for (size_t f : visits) {
      combiner.drawForestGlue(f, rng, forests);
      const ForestResponse formed =
        combiner.formForestResponse(f, forests, nullptr, nullptr);
      for (size_t i = 0; i < n; ++i) {
        long double top = -HUGE_VALL, sum = 0.0L;
        for (size_t j = 0; j < K; ++j)
          if (j != f)
            top = std::max(top, static_cast<long double>(fitOf(j, i)));
        for (size_t j = 0; j < K; ++j)
          if (j != f)
            sum += std::exp(fitOf(j, i) - top);
        const double margin = static_cast<double>(top + std::log(sum));
        const double tolerance = K == 2 ? 0.0 : 1e-12;
        same = same &&
               std::fabs(formed.response[i] - (margin - offsets[f * n + i])) <=
                 tolerance;
      }
      for (size_t i = 0; i < n; ++i)
        forests[f].totalFits[i] += moves[i][f % 4];
    }
    check(
      same,
      offset
        ? "multinomial margins under category offsets are the others' log "
          "sums, each offset fit as its category's update left it"
        : "multinomial margins are the others' log sums, however far apart the "
          "fits and however far they move"
    );
  };
  for (size_t K : {size_t(2), size_t(3), size_t(5), size_t(10)})
    for (bool offset : {false, true})
      checkMargins(K, offset);
  ext_rng_destroy(rng);
}

// The multinomial (softmax) combiner: the interleaved one-vs-rest Polya-Gamma
// draw (positivity, its moment against the current margin, and the K = 2
// reduction to the logistic working-response construction), the K >= 3
// log-sum-exp margin, the softmax combined output and its level-centering
// invariance, the count-native path (PG(n_i) summing, the binomial(n_i, .)
// working response, the byte-identical single-trial reduction), an end-to-end
// monotone K = 3 recovery, and a structural state round-trip.
static void testMultinomial(ext_rng* rng) {
  // ---- isolated combiner: interleaved PG draw and the K = 2 reduction ----
  {
    const size_t n = 6;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));

    // K = 2: the margin C_i0 is exactly forest 1's fit, so category 0's
    // one-vs-rest is binary logistic with eta = f0 - f1 - the reduction pinned.
    std::vector<int> labels = {0, 1, 0, 1, 0, 1};
    std::vector<int> counts;
    std::vector<double> trials;
    oneHotCounts(labels, 2, counts, trials);
    MultinomialSpec spec;
    spec.numCategories = 2;
    spec.counts = counts.data();
    spec.trials = trials.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);

    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    std::vector<double> f0 = {-1.0, 0.5, 1.2, -0.3, 0.0, 0.8};
    std::vector<double> f1 = {0.4, -0.6, 0.2, 1.1, -0.9, 0.3};
    for (size_t k = 0; k < 2; ++k) {
      forests[k].numTrees = 1;
      forests[k].leaf.scale = 3.0;
      forests[k].k = 2.0;
      forests[k].treeFits.assign(n, 0.0);
    }
    forests[0].totalFits = f0;
    forests[1].totalFits = f1;

    combiner.drawForestGlue(0, rng, forests);
    ForestResponse fr =
      combiner.formForestResponse(0, forests, nullptr, nullptr);
    bool positive = true, reduction = true;
    for (size_t i = 0; i < n; ++i) {
      double yi0 = labels[i] == 0 ? 1.0 : 0.0;
      double omega = fr.weights[i];
      positive &= omega > 0.0 && std::isfinite(omega);
      // the logistic path's working response: (y - 1/2)/omega + offset, offset
      // the category margin (f1 for K = 2)
      double expected = (yi0 - 0.5) / omega + f1[i];
      reduction &= std::fabs(fr.response[i] - expected) < 1e-12;
    }
    check(positive, "multinomial interleaved omega positive and finite");
    check(reduction,
          "K = 2 multinomial reproduces the logistic working-response form");

    // the interleaved draw targets PG(1, eta_i0) against the CURRENT margin
    double eta0 = f0[0] - f1[0];
    double pgMean = std::tanh(0.5 * eta0) / (2.0 * eta0);
    const int numDraws = 40000;
    double sum = 0.0;
    for (int d = 0; d < numDraws; ++d) {
      combiner.drawForestGlue(0, rng, forests);
      ForestResponse s =
        combiner.formForestResponse(0, forests, nullptr, nullptr);
      sum += s.weights[0];
    }
    checkNear(sum / numDraws, pgMean, 0.02,
              "interleaved PG(1, eta) mean matches the theoretical moment");

    // combinedTestFits' K = 2 reduction: with the test rows' totalTestFits set
    // to the train totalFits, softmax(f0, f1)_1 = logistic(f1 - f0) and the two
    // channels sum to one per row
    std::vector<double> xTestDummy(n, 0.0);
    built(data.buildTest(xTestDummy.data(), n));
    forests[0].totalTestFits = f0;
    forests[1].totalTestFits = f1;
    const double* testProbs = combiner.combinedTestFits(forests);
    bool k2reduce = true;
    for (size_t i = 0; i < n; ++i) {
      double p1 = 1.0 / (1.0 + std::exp(f0[i] - f1[i]));
      k2reduce &= std::fabs(testProbs[n + i] - p1) < 1e-12 &&
                  std::fabs(testProbs[i] + testProbs[n + i] - 1.0) < 1e-12;
    }
    check(k2reduce, "combinedTestFits K = 2 reduces to the logistic probability");
  }

  // ---- isolated combiner: K = 3 log-sum-exp margin and softmax output ----
  {
    const size_t n = 4;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));
    std::vector<int> labels = {0, 1, 2, 1};
    std::vector<int> counts;
    std::vector<double> trials;
    oneHotCounts(labels, 3, counts, trials);
    MultinomialSpec spec;
    spec.numCategories = 3;
    spec.counts = counts.data();
    spec.trials = trials.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);

    std::vector<Forest<ConstantGaussianLeaf>> forests(3);
    std::vector<std::vector<double>> f = {
      {0.2, -0.5, 1.0, 0.1}, {-0.3, 0.8, -0.2, 0.4}, {0.5, 0.0, 0.6, -0.7}};
    // real single-node trees with sized leaf tables: level-centering accumulates
    // its conditional over OCCUPIED leaves, so a fixture with no trees would make
    // the move a no-op that consumes no draw
    std::vector<double> leafValue = {0.3, -0.4, 0.7};
    for (size_t k = 0; k < 3; ++k) {
      forests[k].numTrees = 1;
      forests[k].leaf.scale = 3.0;
      forests[k].k = 2.0;
      forests[k].treeFits.assign(n, 0.0);
      forests[k].totalFits = f[k];
      forests[k].leafOf.reset(n, 1);
      forests[k].trees.resize(1);
      forests[k].trees[0].initialize(n);
      forests[k].muByTree.assign(1, std::vector<double>(1, leafValue[k]));
    }

    combiner.drawForestGlue(1, rng, forests);
    ForestResponse fr =
      combiner.formForestResponse(1, forests, nullptr, nullptr);
    bool marginOk = true;
    for (size_t i = 0; i < n; ++i) {
      double margin = std::log(std::exp(f[0][i]) + std::exp(f[2][i]));
      double yi1 = labels[i] == 1 ? 1.0 : 0.0;
      double expected = (yi1 - 0.5) / fr.weights[i] + margin;
      marginOk &= std::fabs(fr.response[i] - expected) < 1e-10;
    }
    check(marginOk, "K = 3 log-sum-exp margin enters the working response");

    std::vector<double> before(n * 3);
    std::memcpy(before.data(), combiner.combinedFits(forests),
                n * 3 * sizeof(double));
    bool simplex = true;
    for (size_t i = 0; i < n; ++i) {
      double s = 0.0;
      for (size_t k = 0; k < 3; ++k) {
        double pr = before[k * n + i];
        simplex &= pr > 0.0 && pr < 1.0;
        s += pr;
      }
      simplex &= std::fabs(s - 1.0) < 1e-12;
    }
    check(simplex, "multinomial combined output is a per-observation simplex");

    // the level-centering move leaves the softmax invariant (softmax(f + delta)
    // = softmax(f)), pinning only the non-identified flat direction
    combiner.afterCombine(forests, false, 0, rng);
    const double* after = combiner.combinedFits(forests);
    bool invariant = true;
    for (size_t i = 0; i < n * 3; ++i)
      invariant &= std::fabs(after[i] - before[i]) < 1e-10;
    check(invariant,
          "level-centering leaves the softmax probabilities invariant");

    // and the invariance is not vacuous: one shift c really moved every fit, and
    // the single tree of each forest absorbed all of it (c/m at m = 1)
    double shift = forests[0].totalFits[0] - f[0][0];
    bool shifted = std::fabs(shift) > 1e-8;
    for (size_t k = 0; k < 3; ++k) {
      for (size_t i = 0; i < n; ++i)
        shifted &= std::fabs(forests[k].totalFits[i] - f[k][i] - shift) < 1e-12;
      shifted &=
        std::fabs(forests[k].muByTree[0][0] - leafValue[k] - shift) < 1e-12;
    }
    check(shifted, "level-centering shifts every fit and leaf by the same c");

    // combinedTestFits is combinedFits' totalTestFits analog: with the test
    // rows' totalTestFits set to the pre-shift train totalFits `f`, it must be a
    // per-observation simplex AND equal the pre-shift combinedFits (`before`) -
    // the softmax-invariance fact that lets afterCombine leave totalTestFits
    // untouched (the level shift c is common to all K forests)
    std::vector<double> xTestDummy(n, 0.0);
    built(data.buildTest(xTestDummy.data(), n));
    for (size_t k = 0; k < 3; ++k) forests[k].totalTestFits = f[k];
    const double* testProbs = combiner.combinedTestFits(forests);
    bool testSimplex = true, testMatches = true;
    for (size_t i = 0; i < n; ++i) {
      double s = 0.0;
      for (size_t k = 0; k < 3; ++k) {
        double pr = testProbs[k * n + i];
        testSimplex &= pr > 0.0 && pr < 1.0;
        s += pr;
        testMatches &= std::fabs(pr - before[k * n + i]) < 1e-12;
      }
      testSimplex &= std::fabs(s - 1.0) < 1e-12;
    }
    check(testSimplex, "combinedTestFits is a per-observation test simplex");
    check(testMatches,
          "combinedTestFits equals combinedFits when test rows equal train");
  }

  // ---- count-native combiner: the binomial(n_i, .) working response and the
  //      PG(n_i) = sum-of-n_i-PG(1) mean moment (K = 2, n_i > 1) ----
  {
    const size_t n = 5;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));

    // K = 2 grouped counts: category 0's one-vs-rest is binomial(n_i, .) with
    // margin exactly forest 1's fit (eta = f0 - f1). Category-major counts.
    std::vector<double> trials = {1, 2, 3, 4, 5};
    std::vector<int> y0 = {1, 1, 2, 0, 3};  // category-0 successes, y0 <= trials
    std::vector<int> counts(n * 2);
    for (size_t i = 0; i < n; ++i) {
      counts[i] = y0[i];
      counts[n + i] = trials[i] - y0[i];
    }
    MultinomialSpec spec;
    spec.numCategories = 2;
    spec.counts = counts.data();
    spec.trials = trials.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);

    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    std::vector<double> f0 = {-0.4, 0.3, 0.9, -0.1, 0.5};
    std::vector<double> f1 = {0.2, -0.5, 0.1, 0.7, -0.3};
    for (size_t k = 0; k < 2; ++k) {
      forests[k].numTrees = 1;
      forests[k].leaf.scale = 3.0;
      forests[k].k = 2.0;
      forests[k].treeFits.assign(n, 0.0);
    }
    forests[0].totalFits = f0;
    forests[1].totalFits = f1;

    combiner.drawForestGlue(0, rng, forests);
    ForestResponse fr = combiner.formForestResponse(0, forests, nullptr, nullptr);
    bool positive = true, binomialForm = true;
    for (size_t i = 0; i < n; ++i) {
      double omega = fr.weights[i];
      positive &= omega > 0.0 && std::isfinite(omega);
      // binomial(n_i, .) working response: (y - n_i/2)/omega + margin (f1)
      double expected =
        (static_cast<double>(y0[i]) - trials[i] * 0.5) / omega + f1[i];
      binomialForm &= std::fabs(fr.response[i] - expected) < 1e-12;
    }
    check(positive, "count-native omega positive and finite");
    check(binomialForm,
          "K = 2 count fit forms the binomial(n_i, .) working response");

    // PG(n, eta) is a sum of n PG(1, eta), so its mean is n times the PG(1)
    // moment; match it on a fixed row (weighted-logistic's moment style)
    const size_t row = 4;  // 5 trials
    double eta = f0[row] - f1[row];
    double pgnMean = static_cast<double>(trials[row]) *
                     std::tanh(0.5 * eta) / (2.0 * eta);
    const int numDraws = 40000;
    double sum = 0.0;
    for (int d = 0; d < numDraws; ++d) {
      combiner.drawForestGlue(0, rng, forests);
      ForestResponse s = combiner.formForestResponse(0, forests, nullptr, nullptr);
      sum += s.weights[row];
    }
    checkNear(sum / numDraws, pgnMean, 0.03,
              "PG(n, eta) mean matches n times the PG(1, eta) moment");
  }

  // ---- the byte-identical single-trial reduction: a one-hot count fit draws
  //      the SAME PG stream and forms the SAME working response as the label
  //      path, bit-for-bit at a fixed seed (the in-process neutrality proof) ----
  {
    const size_t n = 8, K = 3;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));
    std::vector<int> labels = {0, 2, 1, 0, 2, 1, 0, 1};
    std::vector<int> counts;
    std::vector<double> trials;
    oneHotCounts(labels, K, counts, trials);
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);

    std::vector<Forest<ConstantGaussianLeaf>> forests(K);
    std::vector<std::vector<double>> f = {
      {0.3, -0.4, 0.8, 0.1, -0.6, 0.5, 0.2, -0.1},
      {-0.2, 0.6, -0.3, 0.4, 0.7, -0.5, 0.0, 0.3},
      {0.5, 0.1, -0.7, 0.2, -0.1, 0.6, -0.4, 0.8}};
    for (size_t k = 0; k < K; ++k) {
      forests[k].numTrees = 1;
      forests[k].leaf.scale = 3.0;
      forests[k].k = 2.0;
      forests[k].treeFits.assign(n, 0.0);
      forests[k].totalFits = f[k];
    }

    // Two rngs seeded identically: the combiner (count path) and a hand-rolled
    // reference replaying the label path (one PG(1, psi) per observation,
    // psi = f_if - C_if, working response (indicator - 0.5)/omega + C_if). Same
    // per-forest draw order, so equal draw streams; every omega and response
    // must be bitwise equal, not merely close - the n_i = 1 reduction. The
    // margin mirrors the engine's sums of exponentials below the row's largest
    // fit (symmetric, so at K = 3 it is one sum of the two others).
    ext_rng* refRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(refRng, 13579u);
    ext_rng* combRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(combRng, 13579u);

    bool reductionExact = true;
    for (size_t fk = 0; fk < K; ++fk) {
      combiner.drawForestGlue(fk, combRng, forests);
      ForestResponse fr =
        combiner.formForestResponse(fk, forests, nullptr, nullptr);
      for (size_t i = 0; i < n; ++i) {
        double other[2];
        size_t c = 0;
        for (size_t j = 0; j < K; ++j)
          if (j != fk) other[c++] = f[j][i];
        double shift = std::max({f[0][i], f[1][i], f[2][i]});
        double margin =
          shift +
          std::log(std::exp(other[0] - shift) + std::exp(other[1] - shift));
        double omegaRef = ext_rng_simulatePolyaGamma(refRng, f[fk][i] - margin);
        double yif = labels[i] == static_cast<int>(fk) ? 1.0 : 0.0;
        double respRef = (yif - 0.5) / omegaRef + margin;
        reductionExact &=
          fr.weights[i] == omegaRef && fr.response[i] == respRef;
      }
    }
    check(reductionExact,
          "single-trial one-hot count fit reduces to the label path bit-for-bit");
    ext_rng_destroy(refRng);
    ext_rng_destroy(combRng);
  }

  // ---- end-to-end: recover a monotone K = 3 signal ----
  {
    const size_t n = 600, p = 1, K = 3;
    std::vector<double> x(n);
    std::vector<int> labels(n);
    for (size_t i = 0; i < n; ++i) {
      double xi = runif01();
      x[i] = xi;
      double e0 = 2.0 * (0.5 - xi), e2 = 2.0 * (xi - 0.5);  // e1 = 0
      double m = std::max(e0, std::max(0.0, e2));
      double s = std::exp(e0 - m) + std::exp(-m) + std::exp(e2 - m);
      double p0 = std::exp(e0 - m) / s, p1 = std::exp(-m) / s;
      double u = runif01();
      labels[i] = u < p0 ? 0 : (u < p0 + p1 ? 1 : 2);
    }

    std::vector<int> counts;
    std::vector<double> trials;
    oneHotCounts(labels, K, counts, trials);
    SamplerOptions options;
    options.numTrees = 50;
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 50;

    Sampler<ConstantGaussianLeaf> sampler(x.data(), n, p, options, spec, &rng);
    check(sampler.numForests() == K, "multinomial builds K forests");
    check(sampler.numReportedLocations() == K,
          "multinomial reports K locations");
    check(sampler.numVariableCountForests() == K,
          "multinomial reports K variable-count forests");

    const size_t numBurnIn = 200, numSamples = 200;
    std::vector<double> fits(n * K * numSamples);
    std::vector<std::uint32_t> varcounts(p * K * numSamples);
    Results results;
    results.trainingFits = fits.data();
    results.numReportedLocations = K;
    results.variableCounts = varcounts.data();
    results.numVariableCountForests = K;
    sampler.run(numBurnIn, numSamples, results);

    std::vector<double> meanProb(n * K, 0.0);
    bool valid = true;
    for (size_t s = 0; s < numSamples; ++s)
      for (size_t k = 0; k < K; ++k)
        for (size_t i = 0; i < n; ++i) {
          double pr = fits[i + n * (k + K * s)];
          valid &= pr >= 0.0 && pr <= 1.0;
          meanProb[i + n * k] += pr / numSamples;
        }
    check(valid, "multinomial probabilities are in [0, 1]");

    double lowP0 = 0.0, lowP2 = 0.0, highP0 = 0.0, highP2 = 0.0;
    size_t lowN = 0, highN = 0;
    for (size_t i = 0; i < n; ++i) {
      if (x[i] < 0.25) {
        lowP0 += meanProb[i]; lowP2 += meanProb[i + 2 * n]; ++lowN;
      } else if (x[i] > 0.75) {
        highP0 += meanProb[i]; highP2 += meanProb[i + 2 * n]; ++highN;
      }
    }
    check(lowP0 / lowN > lowP2 / lowN, "category 0 dominates at low x");
    check(highP2 / highN > highP0 / highN, "category 2 dominates at high x");

    // per-category varcount: the widened storeSample write lays K forest-major
    // varcount slabs (p each) per sample, slot k = category k's forest. The
    // last sample's slab k must equal forestVariableCounts(k) on the live trees
    // (storeSample is a sweep's final act, so the trees are unchanged since it
    // wrote the counts), the K-forest generalization of the single-forest case.
    bool perCategoryVarcount = true;
    std::vector<std::uint32_t> liveCounts(p);
    for (size_t k = 0; k < K; ++k) {
      sampler.forestVariableCounts(0, k, liveCounts.data());
      const std::uint32_t* slab =
        varcounts.data() + ((numSamples - 1) * K + k) * p;
      for (size_t j = 0; j < p; ++j)
        perCategoryVarcount &= slab[j] == liveCounts[j];
    }
    check(perCategoryVarcount,
          "multinomial storeSample writes each category forest's varcount");

    // structural state round-trip: the K forests serialize through the
    // per-forest list, and the softmax combiner carries no wire state (omega is
    // redrawn on the first restored sweep)
    SamplerStateData state;
    sampler.getState(state);
    check(state.chains[0].forests.size() == K,
          "multinomial state serializes K forests");
    ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngB, 4321);
    Sampler<ConstantGaussianLeaf> restored(x.data(), n, p, options, spec, &rngB);
    check(restored.setState(state, nullptr), "multinomial state restores");
    checkStructuralRoundTrip(state, restored,
                             "multinomial restore reproduces the K-forest model");
    ext_rng_destroy(rngB);
  }

  // ---- keepTrees: K-forest saved-tree replay reproduces the recorded test
  // channel bit for bit. predict sums every forest's saved trees at the test
  // rows and softmaxes them; the run accumulated the same forests' totalTestFits
  // and blended them the same way, and neither carries the level-centering shift
  // (afterCombine leaves totalTestFits and the saved leaves alone), so the two
  // agree exactly. A local rng plus a runif01 snapshot keep this neutral to the
  // shared streams the sequenced tests draw from. ----
  {
    uint64_t savedRngState = rngState;
    const size_t n = 200, p = 2, K = 3, numSamples = 6;
    std::vector<double> x(n * p);
    std::vector<int> labels(n);
    for (double& v : x) v = runif01();
    for (size_t i = 0; i < n; ++i) {
      double e0 = 1.5 * (x[i] - 0.5), e1 = x[i + n] - 0.5,
             e2 = 0.5 * (x[i] - x[i + n]);
      double m = std::max(e0, std::max(e1, e2));
      double s = std::exp(e0 - m) + std::exp(e1 - m) + std::exp(e2 - m);
      double p0 = std::exp(e0 - m) / s, p1 = std::exp(e1 - m) / s;
      double u = runif01();
      labels[i] = u < p0 ? 0 : (u < p0 + p1 ? 1 : 2);
    }
    // test rows: a held-out slice of the training design
    const size_t nTest = 25;
    std::vector<double> xTest(nTest * p);
    for (size_t i = 0; i < nTest; ++i)
      for (size_t j = 0; j < p; ++j) xTest[i + j * nTest] = x[i + j * n];

    std::vector<int> counts;
    std::vector<double> trials;
    oneHotCounts(labels, K, counts, trials);
    SamplerOptions options;
    options.numTrees = 30;
    options.keepTrees = true;
    options.numSamplesToStore = numSamples;
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 30;

    ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(localRng, 20260716u);
    Sampler<ConstantGaussianLeaf> sampler(x.data(), n, p, options, spec,
                                          &localRng);
    sampler.setTestPredictors(xTest.data(), nTest);

    std::vector<double> testFits(nTest * K * numSamples);
    Results results;
    results.testFits = testFits.data();
    results.numReportedLocations = K;
    sampler.run(80, numSamples, results);

    std::vector<double> predicted(nTest * K * numSamples);
    sampler.predict(xTest.data(), nTest, 1, predicted.data());
    check(predicted == testFits,
          "multinomial K-forest saved-tree replay equals the recorded test "
          "channel");

    bool simplex = true;
    for (size_t sm = 0; sm < numSamples; ++sm)
      for (size_t i = 0; i < nTest; ++i) {
        double sum = 0.0;
        for (size_t k = 0; k < K; ++k) {
          double pr = predicted[i + nTest * (k + K * sm)];
          simplex &= pr > 0.0 && pr < 1.0;
          sum += pr;
        }
        simplex &= std::fabs(sum - 1.0) < 1e-12;
      }
    check(simplex, "multinomial replayed predictions are per-row simplices");

    ext_rng_destroy(localRng);
    rngState = savedRngState;
  }

  printf("ok: multinomial softmax sampler\n");
}

// K constant-leaf forests for the level-centering seam: forest k gets
// leaves[k].size() stump trees carrying one occupied leaf apiece at the given
// value, a shared leaf scale and leaf k, and the supplied per-row total fits.
// Each tree points into its forest's own index buffer, so the forests are
// filled in place rather than returned by value.
static void buildSeamForests(std::vector<Forest<ConstantGaussianLeaf>>& forests,
                             const std::vector<std::vector<double>>& leaves,
                             const std::vector<std::vector<double>>& fits,
                             double scale, double leafK, size_t n) {
  size_t K = leaves.size();
  forests.clear();
  forests.resize(K);
  for (size_t k = 0; k < K; ++k) {
    size_t numTrees = leaves[k].size();
    forests[k].numTrees = numTrees;
    forests[k].leaf.scale = scale;
    forests[k].k = leafK;
    forests[k].totalFits = fits[k];
    forests[k].trees.resize(numTrees);
    forests[k].muByTree.assign(numTrees, std::vector<double>(1, 0.0));
    for (size_t t = 0; t < numTrees; ++t) {
      forests[k].trees[t].initialize(n);
      forests[k].muByTree[t][0] = leaves[k][t];
    }
  }
}

// The SECOND live override of the same post-combine virtual (combiner.hpp,
// MultinomialForestCombiner::afterCombine), pinned at the same seam as BCF's
// because M4.2 redefines the virtual for both. Its convention is the opposite
// one: the move is a dataset-wide ADDITIVE shift, drawn from a single standard
// normal, and the returned 1.0 is a constant that says nothing about whether a
// move was made - the base virtual's "the scale its move applied" is already
// false here. Dyadic fixture values, so the reference arithmetic is exact.
//
// Both conditional arms carry a reference the routine cannot supply: arm A the
// documented closed form (docs/design/multinomial.md - at the intercept-only
// configuration the move is an exact independence sampler from the level's
// marginal N(0, tau^2/K)), arm B a precision and numerator computed BY HAND off
// the fixture. Re-deriving the routine's own per-leaf sd here would pin
// nothing: the fixture sets leaf.scale directly, so an oracle written that way
// shares with the routine whatever it does with that scale.
static void testMultinomialCombinerSeam() {
  const size_t n = 4, K = 3;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));
  std::vector<int> labels = {0, 1, 2, 1};
  std::vector<int> counts;
  std::vector<double> trials;
  oneHotCounts(labels, K, counts, trials);
  MultinomialSpec spec;
  spec.numCategories = K;
  spec.counts = counts.data();
  spec.trials = trials.data();
  MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);

  // Arm A, the documented identity. Every forest is a stump ensemble of m = 4
  // trees at leaf scale 1 and leaf k 2, so the per-leaf sd is s = 1/2 and the
  // per-forest total-fit sd is tau = s sqrt(m) = 1: the move must land the
  // grand level at exactly z tau/sqrt(K) for its one standard normal z,
  // WHATEVER the level was before. Each forest's totalFits is seeded to its own
  // leaf sum, which is what a stump ensemble actually fits, because the
  // conditional's mean is built from leaf sums and any other seeding reads a
  // level the identity does not describe; and the pre-move level is
  // deliberately NONZERO, so the single assertion pins the conditional's mean
  // and its sd together.
  {
    const std::vector<std::vector<double>> leaves = {{0.5, -0.25, 0.125, 0.0625},
                                                     {-0.75, 0.25, 0.5, -0.125},
                                                     {1.0, -0.5, 0.25, 0.375}};
    std::vector<std::vector<double>> fits(K);
    double preLevel = 0.0;
    for (size_t k = 0; k < K; ++k) {
      double leafSum = 0.0;
      for (double value : leaves[k]) leafSum += value;
      fits[k].assign(n, leafSum);
      preLevel += leafSum / static_cast<double>(K);
    }
    std::vector<Forest<ConstantGaussianLeaf>> forests;
    buildSeamForests(forests, leaves, fits, 1.0, 2.0, n);
    ext_rng* live = makeSeamRng();
    ext_rng* reference = makeSeamRng();
    combiner.afterCombine(forests, false, 0, live);
    double z = ext_rng_simulateStandardNormal(reference);
    double tau = 1.0;  // (leaf scale / leaf k) * sqrt(m) = (1/2) * 2
    double level = 0.0;
    for (size_t k = 0; k < K; ++k)
      level += forests[k].totalFits[0] / static_cast<double>(K);
    check(std::fabs(preLevel) > 0.1,
          "the identity arm enters at a level the move has to remove");
    checkNear(level, z * tau / std::sqrt(static_cast<double>(K)), 1e-13,
              "the intercept-only move draws the level from N(0, tau^2/K), "
              "independent of the level it found");
    ext_rng_destroy(reference);
    ext_rng_destroy(live);
  }

  // Arm B, the asymmetric conditional. Forest 0 carries TWO trees on purpose:
  // the move's per-tree factors - the conditional's m^2 and m divisors and the
  // uniform c/m absorption - are all invisible at a fixture where every m is 1,
  // and only unequal m makes the MEAN sensitive to a per-forest mis-scaling.
  // HAND-COMPUTED at leaf scale 2 and leaf k 2, so the per-leaf sd is s = 1:
  //   prec = 2/(2^2 * 1) + 1/(1 * 1) + 1/(1 * 1)         = 2.5,
  //   num  = (0.5 - 0.125)/2 + (-0.25)/1 + 0.75/1        = 0.6875,
  //   mean = -num/prec = -0.275,   sd = 1/sqrt(2.5) = 0.6324555.
  // Two seams at two seeds solve the mean and the sd out of the OUTPUT shift,
  // against those decimal targets, in a shape that shares no expression with
  // the routine; the exact reference below then pins the absorption bitwise.
  const std::vector<std::vector<double>> leaves = {{0.5, -0.125},
                                                   {-0.25},
                                                   {0.75}};
  const std::vector<std::vector<double>> fits = {{0.25, -0.5, 1.0, 0.125},
                                                 {0.5, 0.25, -0.75, 1.5},
                                                 {-1.0, 0.75, 0.5, -0.25}};
  check(leaves[0].size() > 1 && leaves[1].size() == 1,
        "the seam fixture carries forests of unequal tree count");
  // the second seam's seed is the first whose normal lies apart from the
  // first's: the two draws are solved for the conditional's mean and sd
  auto firstNormal = [](unsigned int seed) {
    ext_rng* rng = makeSeamRng(seed);
    double value = ext_rng_simulateStandardNormal(rng);
    ext_rng_destroy(rng);
    return value;
  };
  unsigned int seamSeeds[2] = {20260813u, 20260901u};
  while (std::fabs(firstNormal(seamSeeds[1]) - firstNormal(seamSeeds[0])) < 0.5)
    ++seamSeeds[1];
  double shift[2] = {0.0, 0.0}, normal[2] = {0.0, 0.0};
  double c = 0.0;
  bool streamPinned = true, additive = true;
  std::vector<Forest<ConstantGaussianLeaf>> forests;
  for (size_t r = 0; r < 2; ++r) {
    buildSeamForests(forests, leaves, fits, 2.0, 2.0, n);
    ext_rng* live = makeSeamRng(seamSeeds[r]);
    ext_rng* reference = makeSeamRng(seamSeeds[r]);
    combiner.afterCombine(forests, false, 0, live);
    normal[r] = ext_rng_simulateStandardNormal(reference);
    streamPinned &= sameStreamPosition(live, reference);
    shift[r] = forests[0].totalFits[0] - fits[0][0];
    c = -0.6875 / 2.5 + normal[r] / std::sqrt(2.5);
    for (size_t k = 0; k < K; ++k) {
      double perTree = c / static_cast<double>(leaves[k].size());
      for (size_t t = 0; t < leaves[k].size(); ++t)
        additive &= forests[k].muByTree[t][0] == leaves[k][t] + perTree;
      for (size_t i = 0; i < n; ++i)
        additive &= forests[k].totalFits[i] == fits[k][i] + c;
    }
    ext_rng_destroy(reference);
    ext_rng_destroy(live);
  }
  check(streamPinned,
        "the level-centering shift is one standard normal and nothing else");
  check(additive,
        "every forest's fits take the whole c while its leaves absorb c/m");
  double sd = (shift[0] - shift[1]) / (normal[0] - normal[1]);
  double mean = shift[0] - sd * normal[0];
  checkNear(mean, -0.275, 1e-12,
            "the asymmetric conditional centers at -num/prec");
  checkNear(sd, 0.632455532033676, 1e-12,
            "the asymmetric conditional's sd is 1/sqrt(prec)");

  // with no occupied leaf the move takes no draw and moves nothing
  for (size_t k = 0; k < K; ++k) forests[k].numTrees = 0;
  ext_rng* skipRng = makeSeamRng();
  ext_rng* skipReference = makeSeamRng();
  combiner.afterCombine(forests, false, 0, skipRng);
  bool inert = sameStreamPosition(skipRng, skipReference);
  for (size_t k = 0; k < K; ++k)
    for (size_t i = 0; i < n; ++i)
      inert &= forests[k].totalFits[i] == fits[k][i] + c;
  check(inert,
        "a post-combine move with no occupied leaf takes no draw");
  ext_rng_destroy(skipReference);
  ext_rng_destroy(skipRng);

  printf("ok: multinomial combiner seam pins\n");
}

// growForestFromRoot on a multinomial sampler exercises the grow-from-root
// sweep's own combiner branch (the interleaved per-forest PG draw, the
// per-forest working response, and the level-centering move), which no R path
// reaches - growForestFromRoot is engine-internal (the BCF lesson). A local rng
// plus a snapshot/restore of the shared runif01 stream keep this test neutral.
static void testMultinomialGrowForestFromRoot() {
  uint64_t savedRngState = rngState;
  const size_t n = 400, p = 2, K = 3;
  std::vector<double> x(n * p);
  std::vector<int> labels(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double e0 = 1.5 * x[i], e1 = -1.0 + x[i + n], e2 = 0.5 * (x[i] - x[i + n]);
    double m = std::max(e0, std::max(e1, e2));
    double s = std::exp(e0 - m) + std::exp(e1 - m) + std::exp(e2 - m);
    double p0 = std::exp(e0 - m) / s, p1 = std::exp(e1 - m) / s;
    double u = runif01();
    labels[i] = u < p0 ? 0 : (u < p0 + p1 ? 1 : 2);
  }

  std::vector<int> counts;
  std::vector<double> trials;
  oneHotCounts(labels, K, counts, trials);
  SamplerOptions options;
  options.numTrees = 40;
  MultinomialSpec spec;
  spec.numCategories = K;
  spec.counts = counts.data();
  spec.trials = trials.data();
  spec.forest.numTrees = 40;

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 90210u);
  Sampler<ConstantGaussianLeaf> sampler(x.data(), n, p, options, spec,
                                        &localRng);
  check(sampler.numForests() == K, "multinomial grow-from-root builds K forests");

  sampler.chain(0).growForestFromRoot(5);

  std::vector<std::vector<double>> fits(K, std::vector<double>(n));
  bool finite = true, offZero = true;
  for (size_t k = 0; k < K; ++k) {
    sampler.forestTotalFits(0, k, fits[k].data());
    double ss = 0.0;
    for (size_t i = 0; i < n; ++i) {
      finite &= std::isfinite(fits[k][i]);
      ss += fits[k][i] * fits[k][i];
    }
    offZero &= ss > 0.0;
  }
  check(finite, "multinomial grow-from-root fits are finite");
  check(offZero, "every grown multinomial forest moves off zero");

  bool simplex = true;
  for (size_t i = 0; i < n; ++i) {
    double m = fits[0][i];
    for (size_t k = 1; k < K; ++k) m = std::max(m, fits[k][i]);
    double s = 0.0;
    for (size_t k = 0; k < K; ++k) s += std::exp(fits[k][i] - m);
    double total = 0.0;
    for (size_t k = 0; k < K; ++k) total += std::exp(fits[k][i] - m) / s;
    simplex &= std::fabs(total - 1.0) < 1e-10;
  }
  check(simplex, "grown multinomial softmax is a per-observation simplex");

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: multinomial grow-from-root sweep\n");
}

// growForestFromRoot on a GROUPED-COUNT multinomial sampler: the count branch's
// PG(n_i) summing draw and (y - n_i/2) working response are unreachable from R
// through grow-from-root, so the engine test is the only cover (the G4 lesson).
// A local rng plus a snapshot/restore of the shared runif01 stream keep this
// neutral to the sequenced tests.
static void testMultinomialCountGrowForestFromRoot() {
  uint64_t savedRngState = rngState;
  const size_t n = 300, p = 2, K = 3;
  std::vector<double> x(n * p);
  std::vector<int> counts(n * K, 0);
  std::vector<double> trials(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double e0 = 1.5 * x[i], e1 = -1.0 + x[i + n], e2 = 0.5 * (x[i] - x[i + n]);
    double m = std::max(e0, std::max(e1, e2));
    double s = std::exp(e0 - m) + std::exp(e1 - m) + std::exp(e2 - m);
    double pr0 = std::exp(e0 - m) / s, pr1 = std::exp(e1 - m) / s;
    size_t ni = 2 + static_cast<size_t>(runif01() * 4.0);  // 2..5 trials
    trials[i] = static_cast<int>(ni);
    for (size_t t = 0; t < ni; ++t) {
      double u = runif01();
      size_t k = u < pr0 ? 0 : (u < pr0 + pr1 ? 1 : 2);
      ++counts[k * n + i];
    }
  }

  SamplerOptions options;
  options.numTrees = 40;
  MultinomialSpec spec;
  spec.numCategories = K;
  spec.counts = counts.data();
  spec.trials = trials.data();
  spec.forest.numTrees = 40;

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 24680u);
  Sampler<ConstantGaussianLeaf> sampler(x.data(), n, p, options, spec, &localRng);
  check(sampler.numForests() == K,
        "multinomial count grow-from-root builds K forests");

  sampler.chain(0).growForestFromRoot(5);

  std::vector<std::vector<double>> fits(K, std::vector<double>(n));
  bool finite = true, offZero = true, simplex = true;
  for (size_t k = 0; k < K; ++k) {
    sampler.forestTotalFits(0, k, fits[k].data());
    double ss = 0.0;
    for (size_t i = 0; i < n; ++i) {
      finite &= std::isfinite(fits[k][i]);
      ss += fits[k][i] * fits[k][i];
    }
    offZero &= ss > 0.0;
  }
  for (size_t i = 0; i < n; ++i) {
    double m = fits[0][i];
    for (size_t k = 1; k < K; ++k) m = std::max(m, fits[k][i]);
    double se = 0.0;
    for (size_t k = 0; k < K; ++k) se += std::exp(fits[k][i] - m);
    double total = 0.0;
    for (size_t k = 0; k < K; ++k) total += std::exp(fits[k][i] - m) / se;
    simplex &= std::fabs(total - 1.0) < 1e-10;
  }
  check(finite, "multinomial count grow-from-root fits are finite");
  check(offZero, "every grown count multinomial forest moves off zero");
  check(simplex, "grown count multinomial softmax is a per-observation simplex");

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: multinomial count grow-from-root sweep\n");
}

// The counts channel on the combiner: a live multinomial combiner's count
// response is replaceable at fixed n and K. Two facts are under test. A
// combiner built over A and swapped to B must form exactly what one built over
// B forms from the same seeded rng - bitwise, since nothing about the swap is
// approximate. And the swap must carry the TRIALS as well as the successes:
// n_i drives the PG draw COUNT and the (y - n_i/2) numerator, so a swap that
// installed only the count matrix would still form the wrong response against
// the wrong-length draw stream.
//
// The burned-in arm is the one with no create-side twin: a combiner several
// glue/form cycles in carries a live omega column set and a running prefix mix,
// and no freshly built combiner can be put in that state. It is checked against
// itself (a self-swap must be inert) and against the count formula (the new
// counts and trials are both in force after the burn).
static void testMultinomialSetCounts() {
  const size_t n = 7, K = 3;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));

  // two count matrices over the same rows, differing in successes AND in row
  // totals, category-major (column k at k*n)
  std::vector<double> trialsA = {1, 2, 1, 3, 1, 2, 1};
  std::vector<double> trialsB = {2, 1, 3, 1, 4, 1, 2};
  std::vector<int> countsA(n * K, 0), countsB(n * K, 0);
  for (size_t i = 0; i < n; ++i) {
    countsA[(i % K) * n + i] = trialsA[i];
    countsB[((i + 1) % K) * n + i] = trialsB[i];
  }

  // static fits: the combiner is driven directly, so no tree update moves them
  std::vector<Forest<ConstantGaussianLeaf>> forests(K);
  std::vector<std::vector<double>> f = {
    {0.3, -0.4, 0.8, 0.1, -0.6, 0.5, 0.2},
    {-0.2, 0.6, -0.3, 0.4, 0.7, -0.5, 0.0},
    {0.5, 0.1, -0.7, 0.2, -0.1, 0.6, -0.4}};
  for (size_t k = 0; k < K; ++k) {
    forests[k].numTrees = 1;
    forests[k].leaf.scale = 3.0;
    forests[k].k = 2.0;
    forests[k].treeFits.assign(n, 0.0);
    forests[k].totalFits = f[k];
  }

  MultinomialSpec specA, specB;
  specA.numCategories = specB.numCategories = K;
  specA.counts = countsA.data();
  specA.trials = trialsA.data();
  specB.counts = countsB.data();
  specB.trials = trialsB.data();

  // one pass of the sweep's per-forest pair, recording every response and
  // weight when asked; sweeps of them replay the interleaving
  auto cycle = [&](MultinomialForestCombiner<ConstantGaussianLeaf>& combiner,
                   ext_rng* rng, size_t sweeps, std::vector<double>* out) {
    for (size_t s = 0; s < sweeps; ++s)
      for (size_t fk = 0; fk < K; ++fk) {
        combiner.drawForestGlue(fk, rng, forests);
        ForestResponse fr =
          combiner.formForestResponse(fk, forests, nullptr, nullptr);
        if (out == NULL) continue;
        for (size_t i = 0; i < n; ++i) {
          out->push_back(fr.response[i]);
          out->push_back(fr.weights[i]);
        }
      }
  };
  auto seeded = [](std::uint32_t seed) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed);
    return rng;
  };

  // (1) swap-vs-build parity, and its non-vacuity arm
  std::vector<double> recSwap, recBuild, recA;
  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, specA);
    check(combiner.supportsCountsMutation(),
          "the multinomial combiner owns a replaceable count response");
    combiner.setCounts(countsB.data(), trialsB.data());
    ext_rng* rng = seeded(9001u);
    cycle(combiner, rng, 2, &recSwap);
    ext_rng_destroy(rng);
  }
  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, specB);
    ext_rng* rng = seeded(9001u);
    cycle(combiner, rng, 2, &recBuild);
    ext_rng_destroy(rng);
  }
  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, specA);
    ext_rng* rng = seeded(9001u);
    cycle(combiner, rng, 2, &recA);
    ext_rng_destroy(rng);
  }
  check(recSwap.size() == recBuild.size() && recSwap == recBuild,
        "a swapped combiner forms what one built over the new counts forms");
  check(recA != recBuild,
        "and the two count matrices are not the same problem");

  // (2) burned-in: a self-swap is inert, and a swap after the burn installs
  //     both halves of the response
  std::vector<double> recSelf, recControl;
  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, specA);
    ext_rng* rng = seeded(9002u);
    cycle(combiner, rng, 3, NULL);
    combiner.setCounts(countsA.data(), trialsA.data());
    cycle(combiner, rng, 1, &recSelf);
    ext_rng_destroy(rng);
  }
  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, specA);
    ext_rng* rng = seeded(9002u);
    cycle(combiner, rng, 3, NULL);
    cycle(combiner, rng, 1, &recControl);
    ext_rng_destroy(rng);
  }
  check(recSelf == recControl,
        "a self-swap on a burned-in combiner changes nothing");

  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, specA);
    ext_rng* rng = seeded(9003u);
    cycle(combiner, rng, 3, NULL);
    combiner.setCounts(countsB.data(), trialsB.data());
    bool formed = true;
    for (size_t fk = 0; fk < K; ++fk) {
      combiner.drawForestGlue(fk, rng, forests);
      ForestResponse fr =
        combiner.formForestResponse(fk, forests, nullptr, nullptr);
      for (size_t i = 0; i < n; ++i) {
        // the margin over the other categories, this fixture's fits being
        // static; the response must be B's (y - n_i/2)/omega + C
        double margin = -HUGE_VAL;
        for (size_t j = 0; j < K; ++j) {
          if (j == fk) continue;
          margin = margin == -HUGE_VAL
            ? f[j][i]
            : std::max(margin, f[j][i]) +
                std::log1p(std::exp(-std::fabs(f[j][i] - margin)));
        }
        double expected =
          (static_cast<double>(countsB[fk * n + i]) - trialsB[i] * 0.5) /
            fr.weights[i] + margin;
        formed &= std::fabs(fr.response[i] - expected) < 1e-12;
      }
    }
    check(formed,
          "a burned-in swap forms the new counts against the new trials");
    ext_rng_destroy(rng);
  }

  printf("ok: multinomial counts channel\n");
}

// ---- multinomial whole-data replacement (Sampler::setData with counts) ----

/// Rows for the multinomial replacement suite: n rows of two uniform
/// predictors, 1 to 3 trials a row drawn from a softmax in x, nTest test rows
/// and, at \p extras, whole weights of 1 to 3, an n x K category offset and an
/// nTest x K test offset that vary by row and are not symmetric in the
/// categories. Draws from the shared runif01 stream.
struct MultinomialRows {
  static constexpr std::size_t K = 3, p = 2;
  std::size_t n, nTest;
  std::vector<double> x, xTest, weights, offset, testOffset;
  std::vector<int> counts;
  std::vector<double> trials;

  MultinomialRows(std::size_t n_, std::size_t nTest_, bool extras)
      : n(n_), nTest(nTest_), x(n_ * p), xTest(nTest_ * p), counts(n_ * K, 0),
        trials(n_, 0) {
    for (double& v : x) v = runif01();
    for (double& v : xTest) v = runif01();
    for (std::size_t i = 0; i < n; ++i) {
      double eta[K] = {2.0 * x[i], 2.0 * x[i + n] - 1.0, 0.0};
      double total = 0.0;
      for (double e : eta) total += std::exp(e);
      trials[i] = 1 + static_cast<int>(3.0 * runif01());
      for (int r = 0; r < trials[i]; ++r) {
        double u = runif01() * total, mass = 0.0;
        std::size_t k = 0;
        while (k + 1 < K && (mass += std::exp(eta[k])) <= u) ++k;
        ++counts[k * n + i];
      }
    }
    if (!extras) return;
    weights.resize(n);
    offset.resize(n * K);
    testOffset.resize(nTest * K);
    for (std::size_t i = 0; i < n; ++i) {
      weights[i] = static_cast<double>(1 + i % 3);
      for (std::size_t k = 0; k < K; ++k)
        offset[k * n + i] = 0.3 * static_cast<double>(k * k) -
                            0.2 * static_cast<double>(i % 5);
    }
    for (std::size_t i = 0; i < nTest; ++i)
      for (std::size_t k = 0; k < K; ++k)
        testOffset[k * nTest + i] = 0.5 * static_cast<double>(k) -
                                    0.1 * static_cast<double>(i % 4);
  }
  static const double* orNull(const std::vector<double>& v) {
    return v.empty() ? nullptr : v.data();
  }
  CategoryCounts view() const {
    return {counts.data(), trials.data(), orNull(offset), orNull(testOffset)};
  }
  /// Overwrites every buffer a sampler may borrow but the predictors, so a
  /// read of one after the rows are replaced shows.
  void scribble() {
    std::fill(counts.begin(), counts.end(), -1);
    std::fill(trials.begin(), trials.end(), -1);
    for (std::vector<double>* v : {&weights, &offset, &testOffset})
      std::fill(v->begin(), v->end(), std::nan(""));
  }
};

using MultinomialSwapSampler = Sampler<ConstantGaussianLeaf>;

/// A sampler of six trees a category, keeping three draws, on \p rows, with
/// the grid and the missing-value flags a twin is created under.
static std::unique_ptr<MultinomialSwapSampler> makeMultinomialSwapSampler(
    const MultinomialRows& rows, ext_rng** rng,
    const SuppliedCutGrid& grid = {},
    const std::uint8_t* missingSeen = nullptr) {
  SamplerOptions options;
  options.keepTrees = true;
  options.numSamplesToStore = 3;
  options.suppliedCutGrid = grid;
  options.missingSeen = missingSeen;
  MultinomialSpec spec;
  spec.numCategories = MultinomialRows::K;
  spec.counts = rows.counts.data();
  spec.trials = rows.trials.data();
  spec.weights = MultinomialRows::orNull(rows.weights);
  spec.offset = MultinomialRows::orNull(rows.offset);
  spec.forest.numTrees = 6;
  auto sampler = std::make_unique<MultinomialSwapSampler>(
    rows.x.data(), rows.n, MultinomialRows::p, options, spec, rng);
  if (rows.nTest > 0) {
    sampler->setTestPredictors(rows.xTest.data(), rows.nTest);
    (void) sampler->setCategoryTestOffset(
      MultinomialRows::orNull(rows.testOffset));
  }
  return sampler;
}

/// \p rows into \p sampler by setData, as \p replacement says.
static bool swapMultinomialRows(MultinomialSwapSampler& sampler,
                                const MultinomialRows& rows,
                                DataReplacement replacement = {}) {
  CategoryCounts view = rows.view();
  replacement.categoryCounts = &view;
  return sampler.setData(rows.x.data(), nullptr, rows.n,
                         MultinomialRows::orNull(rows.weights), nullptr,
                         rows.nTest > 0 ? rows.xTest.data() : nullptr,
                         rows.nTest, nullptr, replacement);
}

/// \p numSamples recorded draws, the training probabilities followed by the
/// test ones.
static std::vector<double> multinomialSwapDraws(
    MultinomialSwapSampler& sampler, const MultinomialRows& rows,
    std::size_t numSamples) {
  const std::size_t K = MultinomialRows::K;
  std::vector<double> train(rows.n * K * numSamples),
    test(rows.nTest * K * numSamples);
  Results results;
  results.numReportedLocations = K;
  results.trainingFits = train.data();
  if (rows.nTest > 0) results.testFits = test.data();
  sampler.run(0, numSamples, results);
  train.insert(train.end(), test.begin(), test.end());
  return train;
}

/// Sampler A runs on \p first and takes each of \p later in turn by setData
/// with a derived grid, running between; twin B, created on the last rows
/// with A's grid and missing-value flags, takes A's state at the last switch,
/// its totals summed from the leaves. Every row set A leaves is overwritten
/// before A runs on, so a buffer A still borrows from one shows. Whether the
/// two then draw, and end, bit for bit alike.
static bool multinomialSwapMatchesTwin(MultinomialRows first,
                                       std::vector<MultinomialRows> later,
                                       unsigned int seed) {
  ext_rng* rngA = makeSeamRng(seed);
  ext_rng* rngB = makeSeamRng(seed + 1u);
  auto a = makeMultinomialSwapSampler(first, &rngA);
  (void) multinomialSwapDraws(*a, first, 5);
  bool took = true;
  MultinomialRows* left = &first;
  for (std::size_t s = 0; s < later.size(); ++s) {
    took = swapMultinomialRows(*a, later[s]) && took;
    left->scribble();
    left = &later[s];
    if (s + 1 < later.size()) (void) multinomialSwapDraws(*a, later[s], 2);
  }
  const MultinomialRows& last = later.back();
  DerivedRecords records;
  a->derivedRecords(records);
  std::vector<std::uint8_t> seen(a->data().hasMissing);
  SamplerStateData state;
  a->getState(state);
  auto b = makeMultinomialSwapSampler(
    last, &rngB, SuppliedCutGrid{&records.cutPoints, &records.cutMass},
    seen.data());
  bool installed = b->setState(state, last.x.data());
  bool same = sameBits(multinomialSwapDraws(*a, last, 6),
                       multinomialSwapDraws(*b, last, 6));
  SamplerStateData endA, endB;
  a->getState(endA);
  b->getState(endB);
  ext_rng_destroy(rngA);
  ext_rng_destroy(rngB);
  return took && installed && same && statesIdentical(endA, endB);
}

/// Whether two flat trees are the same to the bit: rules, payloads (a leaf's
/// value or a rule's cut or mask word) and flags.
static bool sameFlatBits(const std::vector<std::vector<FlatNode>>& a,
                         const std::vector<std::vector<FlatNode>>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t t = 0; t < a.size(); ++t) {
    if (a[t].size() != b[t].size()) return false;
    for (std::size_t i = 0; i < a[t].size(); ++i)
      if (a[t][i].variable != b[t][i].variable ||
          a[t][i].numMaskWords != b[t][i].numMaskWords ||
          a[t][i].flags != b[t][i].flags || a[t][i].mask != b[t][i].mask)
        return false;
  }
  return true;
}

/// A multinomial sampler takes new rows, their number free, each category
/// forest replaced as a one-forest sampler's forest is (E1 to E10 of the
/// plan): a swapped sampler draws as a twin created on the new rows and
/// given its state, through one swap at more rows, the same rows back, and a
/// grow then a shrink with weights and both category offsets; live splits
/// move by value while saved ones and what the saved draws predict stay; new
/// rows that empty every node collapse every forest; a zero-trial row and a
/// row of weight 0 past the old rows draw finite fits; a mask goes with the
/// rows; a column's first missing value draws its directions once over all
/// forests; and a replacement the sampler cannot take is refused untouched.
static void testMultinomialSetData() {
  std::uint64_t savedRngState = rngState;
  rngState = 20261211u;
  const std::size_t K = MultinomialRows::K, p = MultinomialRows::p;

  // E1, E5: more rows, with a missing value the old rows hold and the new do
  // not, so the twin needs the flags; the left rows overwritten
  {
    MultinomialRows first(40, 10, true), more(57, 12, true);
    first.x[3 + first.n] = std::nan("");
    check(multinomialSwapMatchesTwin(first, {more}, 81u),
          "multinomial setData: a swap to more rows draws as a twin created "
          "on them, the old buffers overwritten");
  }
  // E2: the same rows back, into one of two samplers that start from an install
  // of one state
  {
    MultinomialRows rows(40, 10, true);
    ext_rng* rngRun = makeSeamRng(82u);
    ext_rng* rngA = makeSeamRng(1u);
    ext_rng* rngB = makeSeamRng(2u);
    auto run = makeMultinomialSwapSampler(rows, &rngRun);
    (void) multinomialSwapDraws(*run, rows, 5);
    SamplerStateData state, endA, endB;
    run->getState(state);
    auto a = makeMultinomialSwapSampler(rows, &rngA);
    auto b = makeMultinomialSwapSampler(rows, &rngB);
    bool installed = a->setState(state, rows.x.data()) &&
                     b->setState(state, rows.x.data());
    bool took = swapMultinomialRows(*a, rows);
    bool same = sameBits(multinomialSwapDraws(*a, rows, 6),
                         multinomialSwapDraws(*b, rows, 6));
    a->getState(endA);
    b->getState(endB);
    check(installed && took && same && statesIdentical(endA, endB),
          "multinomial setData: the same rows back draw as the state they "
          "left");
    ext_rng_destroy(rngRun);
    ext_rng_destroy(rngA);
    ext_rng_destroy(rngB);
  }
  // E8: more rows then fewer, under weights and both category offsets
  {
    MultinomialRows first(40, 10, true), more(70, 15, true),
      fewer(25, 6, true);
    check(multinomialSwapMatchesTwin(first, {more, fewer}, 83u),
          "multinomial setData: a grow then a shrink, with weights and both "
          "offsets, draws as a twin created on the last rows");
  }

  // E3, E10: a grid the new rows move; live root splits go to the new cut
  // nearest in value, saved splits stay to the bit, and the saved draws
  // predict what they predicted
  {
    MultinomialRows first(60, 0, false), moved(45, 0, false);
    for (double& v : moved.x) v *= v;
    std::vector<double> xNew(20 * p);
    for (double& v : xNew) v = runif01();
    ext_rng* rng = makeSeamRng(84u);
    auto sampler = makeMultinomialSwapSampler(first, &rng);
    (void) multinomialSwapDraws(*sampler, first, 6);
    std::size_t numDraws = sampler->filledSavedDraws();
    std::vector<double> before(20 * K * numDraws), after(before.size());
    sampler->predict(xNew.data(), 20, 1, before.data());
    SamplerStateData was, now;
    sampler->getState(was);
    bool took = swapMultinomialRows(*sampler, moved);
    sampler->getState(now);
    sampler->predict(xNew.data(), 20, 1, after.data());
    const std::vector<std::vector<double>>& grid = sampler->data().cutPoints;
    bool savedKept = true, liveByValue = true;
    std::size_t movedPast0 = 0;
    for (std::size_t f = 0; f < K; ++f) {
      const ForestStateData& old = was.chains[0].forests[f];
      const ForestStateData& cur = now.chains[0].forests[f];
      savedKept = savedKept && sameFlatBits(old.savedTrees, cur.savedTrees);
      for (std::size_t t = 0; t < old.trees.size(); ++t) {
        const FlatNode& root = old.trees[t][0];
        if (root.variable == invalidVariable || cur.trees[t].size() < 2)
          continue;
        const std::vector<double>& cuts =
          grid[static_cast<std::size_t>(root.variable)];
        double nearest = cuts[0];
        for (double c : cuts)
          if (std::fabs(c - root.value) < std::fabs(nearest - root.value))
            nearest = c;
        double gap = std::fabs(nearest - root.value);
        double value = cur.trees[t][0].value;
        liveByValue = liveByValue &&
                      cur.trees[t][0].variable == root.variable &&
                      std::fabs(value - root.value) == gap;
        if (f > 0 && value != root.value) ++movedPast0;
      }
    }
    check(took && numDraws > 0 && savedKept,
          "multinomial setData: every forest's saved splits stay to the bit");
    check(liveByValue && movedPast0 > 0,
          "multinomial setData: every forest's live root splits go to the new "
          "cut nearest in value, past forest 0 among them");
    check(sameBits(before, after),
          "multinomial setData: the saved draws predict across a changed grid "
          "what they predicted");
    ext_rng_destroy(rng);
  }

  // E4: the grid kept and every row at each column's least value, so every
  // rule sends every row left: every tree of every forest collapses to a leaf
  {
    MultinomialRows first(50, 0, false);
    MultinomialRows corner = first;
    for (std::size_t j = 0; j < p; ++j) {
      double least = *std::min_element(first.x.begin() + j * first.n,
                                       first.x.begin() + (j + 1) * first.n);
      std::fill(corner.x.begin() + j * first.n,
                corner.x.begin() + (j + 1) * first.n, least);
    }
    ext_rng* rng = makeSeamRng(85u);
    auto sampler = makeMultinomialSwapSampler(first, &rng);
    (void) multinomialSwapDraws(*sampler, first, 6);
    SamplerStateData was, now;
    sampler->getState(was);
    std::size_t splitPast0 = 0;
    for (std::size_t f = 1; f < K; ++f)
      for (const std::vector<FlatNode>& tree : was.chains[0].forests[f].trees)
        splitPast0 += tree.size() > 1 ? 1 : 0;
    DataReplacement keep;
    keep.grid = DerivedValueChoice::keep;
    bool took = swapMultinomialRows(*sampler, corner, keep);
    sampler->getState(now);
    bool leaves = true;
    for (std::size_t f = 0; f < K; ++f)
      for (const std::vector<FlatNode>& tree : now.chains[0].forests[f].trees)
        leaves = leaves && tree.size() == 1;
    check(took && splitPast0 > 0 && leaves,
          "multinomial setData: rows that empty every node collapse every "
          "forest's trees to one leaf, past forest 0 among them");
    ext_rng_destroy(rng);
  }

  // E6: a row of no trials and a row of weight 0, both past the old rows
  {
    MultinomialRows first(30, 0, true), more(48, 0, true);
    for (std::size_t k = 0; k < K; ++k) more.counts[k * more.n + 40] = 0;
    more.trials[40] = 0;
    more.weights[44] = 0.0;
    ext_rng* rng = makeSeamRng(86u);
    auto sampler = makeMultinomialSwapSampler(first, &rng);
    (void) multinomialSwapDraws(*sampler, first, 3);
    bool took = swapMultinomialRows(*sampler, more);
    std::vector<double> draws = multinomialSwapDraws(*sampler, more, 4);
    bool finite = true;
    for (double v : draws) finite = finite && std::isfinite(v);
    for (std::size_t f = 0; f < K; ++f)
      for (double v : TestPeer::totalFitsInForest(sampler->chain(0), f))
        finite = finite && std::isfinite(v);
    check(took && finite,
          "multinomial setData: a row of no trials and one of weight 0 past "
          "the old rows draw finite fits");
    ext_rng_destroy(rng);
  }

  // E7: a mask installed before a swap at the same row count goes with it
  {
    MultinomialRows first(40, 0, false), next(40, 0, false);
    std::vector<double> mask(first.n, 1.0);
    for (std::size_t i = 0; i < first.n; i += 3) mask[i] = 0.0;
    ext_rng* rngMasked = makeSeamRng(87u);
    ext_rng* rngPlain = makeSeamRng(87u);
    auto masked = makeMultinomialSwapSampler(first, &rngMasked);
    auto plain = makeMultinomialSwapSampler(first, &rngPlain);
    (void) multinomialSwapDraws(*masked, first, 3);
    (void) multinomialSwapDraws(*plain, first, 3);
    bool installed = masked->setActiveRows(mask.data());
    bool took = swapMultinomialRows(*masked, next) &&
                swapMultinomialRows(*plain, next);
    check(installed && took &&
            sameBits(multinomialSwapDraws(*masked, next, 4),
                     multinomialSwapDraws(*plain, next, 4)),
          "multinomial setData: a mask in force before a swap at the same "
          "row count goes with the old rows");
    ext_rng_destroy(rngMasked);
    ext_rng_destroy(rngPlain);
  }

  // E9: the swap first gives column 0 a missing value; its directions are
  // drawn once over every forest, live and saved, as one draw of the chain's
  // over all of them draws them
  {
    MultinomialRows first(50, 0, false);
    MultinomialRows holed = first;
    holed.x[7] = std::nan("");
    ext_rng* rngSwap = makeSeamRng(88u);
    ext_rng* rngOnce = makeSeamRng(88u);
    auto swapped = makeMultinomialSwapSampler(first, &rngSwap);
    auto once = makeMultinomialSwapSampler(first, &rngOnce);
    (void) multinomialSwapDraws(*swapped, first, 6);
    (void) multinomialSwapDraws(*once, first, 6);
    DataReplacement keep;
    keep.grid = DerivedValueChoice::keep;
    bool took = swapMultinomialRows(*swapped, holed, keep);
    const std::uint8_t raised[p] = {1, 0};
    Chain<ConstantGaussianLeaf>& onceChain = once->chain(0);
    onceChain.drawMissingDirections(raised, once->savedDrawSlots());
    SamplerStateData a, b;
    swapped->getState(a);
    once->getState(b);
    bool sameDirections = true;
    std::size_t rulesPast0 = 0;
    for (std::size_t f = 0; f < K; ++f) {
      const ForestStateData& fa = a.chains[0].forests[f];
      const ForestStateData& fb = b.chains[0].forests[f];
      sameDirections =
        sameDirections && sameFlatBits(fa.savedTrees, fb.savedTrees);
      for (std::size_t t = 0; t < fa.trees.size(); ++t) {
        if (fa.trees[t].size() != fb.trees[t].size()) continue;
        for (std::size_t i = 0; i < fa.trees[t].size(); ++i) {
          if (fa.trees[t][i].variable != 0) continue;
          sameDirections =
            sameDirections && fa.trees[t][i].flags == fb.trees[t][i].flags;
          if (f > 0) ++rulesPast0;
        }
      }
    }
    check(took && rulesPast0 > 0 && sameDirections &&
            sameStreamPosition(TestPeer::rng(onceChain),
                               TestPeer::rng(swapped->chain(0))),
          "multinomial setData: a column's first missing value draws its "
          "directions once over every forest, live and saved");
    ext_rng_destroy(rngSwap);
    ext_rng_destroy(rngOnce);
  }

  // the refusals, each leaving the sampler as it was: a multinomial sampler
  // given no counts, a one-forest sampler given counts, and a sampler whose
  // coupling carries amplitudes, with or without them
  {
    MultinomialRows rows(40, 0, false), other(30, 0, false);
    ext_rng* rng = makeSeamRng(89u);
    auto sampler = makeMultinomialSwapSampler(rows, &rng);
    (void) multinomialSwapDraws(*sampler, rows, 3);
    SamplerStateData was, now;
    sampler->getState(was);
    bool refused = !sampler->setData(other.x.data(), nullptr, other.n,
                                     nullptr, nullptr, nullptr, 0);
    sampler->getState(now);
    check(refused && sampler->numObservations() == rows.n &&
            statesIdentical(was, now),
          "multinomial setData: a replacement without counts is refused, the "
          "sampler untouched");

    std::vector<double> y(other.n);
    for (std::size_t i = 0; i < other.n; ++i) y[i] = other.x[i];
    CategoryCounts view = other.view();
    DataReplacement withCounts;
    withCounts.categoryCounts = &view;
    ext_rng* rngOne = makeSeamRng(90u);
    MultinomialSwapSampler one(other.x.data(), y.data(), other.n, p, nullptr,
                               nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                               1.0, SamplerOptions(), &rngOne);
    one.getState(was);
    refused = !one.setData(other.x.data(), y.data(), other.n, nullptr, nullptr,
                           nullptr, 0, nullptr, withCounts);
    one.getState(now);
    check(refused && statesIdentical(was, now),
          "multinomial setData: counts given to a one-forest sampler are "
          "refused, the sampler untouched");

    std::vector<double> z(other.n);
    for (std::size_t i = 0; i < other.n; ++i) z[i] = i % 2 == 0 ? 1.0 : 0.0;
    AmplitudeSpec bcf;
    bcf.mu.numTrees = 4;
    bcf.tau.numTrees = 3;
    bcf.z = z.data();
    ext_rng* rngBCF = makeSeamRng(91u);
    MultinomialSwapSampler amplitudes(other.x.data(), y.data(), other.n, p,
                                      nullptr, nullptr, 1.0, 3.0, 1.0,
                                      SamplerOptions(), bcf, &rngBCF);
    amplitudes.getState(was);
    refused = !amplitudes.setData(other.x.data(), y.data(), other.n, nullptr,
                                  nullptr, nullptr, 0) &&
              !amplitudes.setData(other.x.data(), y.data(), other.n, nullptr,
                                  nullptr, nullptr, 0, nullptr, withCounts);
    amplitudes.getState(now);
    check(refused && statesIdentical(was, now),
          "multinomial setData: a sampler whose coupling carries amplitudes "
          "refuses a replacement, untouched");
    ext_rng_destroy(rng);
    ext_rng_destroy(rngOne);
    ext_rng_destroy(rngBCF);
  }

  rngState = savedRngState;
  printf("ok: multinomial setData\n");
}

// The category offset on the combiner: the latent is f_ik + o_ik, so the offset
// enters the margin, is SUBTRACTED back out of the working response, and rides
// the reported blend. Four facts are under test, each of which a plausible
// wrong implementation would break.
//
// The formed response is checked against the formula directly, so a sign or a
// placement error shows here rather than as a shifted posterior. An all-zero
// offset must reproduce the offset-free stream bitwise, and so must clearing
// one, which is what makes the null path structurally today's path rather than
// today's path plus a rounding argument. And the blend must be same-vintage:
// fits written between sweeps - which is what a predictor mutation's tree
// revalidation does, outside the combiner entirely - must appear in the very
// next reported blend, not one sweep later.
static void testMultinomialCategoryOffset() {
  const size_t n = 6, K = 3;
  std::vector<double> xDummy(n, 0.0);
  ColumnStore data;
  built(data.build(xDummy.data(), n, 1, 100));

  std::vector<double> trials = {1, 2, 1, 3, 2, 1};
  std::vector<int> counts(n * K, 0);
  for (size_t i = 0; i < n; ++i) counts[(i % K) * n + i] = trials[i];

  std::vector<Forest<ConstantGaussianLeaf>> forests(K);
  std::vector<std::vector<double>> f = {
    {0.3, -0.4, 0.8, 0.1, -0.6, 0.5},
    {-0.2, 0.6, -0.3, 0.4, 0.7, -0.5},
    {0.5, 0.1, -0.7, 0.2, -0.1, 0.6}};
  for (size_t k = 0; k < K; ++k) {
    forests[k].numTrees = 1;
    forests[k].leaf.scale = 3.0;
    forests[k].k = 2.0;
    forests[k].treeFits.assign(n, 0.0);
    forests[k].totalFits = f[k];
  }

  // a per-category, per-observation offset with no common row component, so
  // nothing about it lies along the softmax's null direction
  std::vector<double> offset(n * K), zeros(n * K, 0.0);
  for (size_t k = 0; k < K; ++k)
    for (size_t i = 0; i < n; ++i)
      offset[k * n + i] = 0.4 * static_cast<double>(k) -
                          0.15 * static_cast<double>(i % 4);

  MultinomialSpec spec;
  spec.numCategories = K;
  spec.counts = counts.data();
  spec.trials = trials.data();

  auto seeded = [](std::uint32_t seed) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed);
    return rng;
  };
  auto cycle = [&](MultinomialForestCombiner<ConstantGaussianLeaf>& combiner,
                   ext_rng* rng, size_t sweeps, std::vector<double>* out) {
    for (size_t s = 0; s < sweeps; ++s)
      for (size_t fk = 0; fk < K; ++fk) {
        combiner.drawForestGlue(fk, rng, forests);
        ForestResponse fr =
          combiner.formForestResponse(fk, forests, nullptr, nullptr);
        if (out == NULL) continue;
        for (size_t i = 0; i < n; ++i) {
          out->push_back(fr.response[i]);
          out->push_back(fr.weights[i]);
        }
      }
  };

  // (1) the formula: the margin is the log-sum-exp over the OTHER categories'
  //     offset fits, and the response carries - o_if
  {
    MultinomialSpec withOffset = spec;
    withOffset.offset = offset.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, withOffset);
    ext_rng* rng = seeded(9101u);
    bool formed = true;
    for (size_t fk = 0; fk < K; ++fk) {
      combiner.drawForestGlue(fk, rng, forests);
      ForestResponse fr =
        combiner.formForestResponse(fk, forests, nullptr, nullptr);
      for (size_t i = 0; i < n; ++i) {
        double margin = -HUGE_VAL;
        for (size_t j = 0; j < K; ++j) {
          if (j == fk) continue;
          double raw = f[j][i] + offset[j * n + i];
          margin = margin == -HUGE_VAL
            ? raw
            : std::max(margin, raw) +
                std::log1p(std::exp(-std::fabs(raw - margin)));
        }
        double expected =
          (static_cast<double>(counts[fk * n + i]) - trials[i] * 0.5) /
            fr.weights[i] + margin - offset[fk * n + i];
        formed &= std::fabs(fr.response[i] - expected) < 1e-12;
      }
    }
    check(formed,
          "an offset combiner forms (y - n/2)/omega + C - o against the "
          "offset margin");
    ext_rng_destroy(rng);
  }

  // (2) an all-zero offset is the null path, bitwise, and so is a cleared one;
  //     an installed offset is not (the non-vacuity arm)
  std::vector<double> recNull, recZero, recCleared, recOffset, recSwapped;
  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);
    ext_rng* rng = seeded(9102u);
    cycle(combiner, rng, 2, &recNull);
    ext_rng_destroy(rng);
  }
  {
    MultinomialSpec zeroed = spec;
    zeroed.offset = zeros.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, zeroed);
    ext_rng* rng = seeded(9102u);
    cycle(combiner, rng, 2, &recZero);
    ext_rng_destroy(rng);
  }
  {
    MultinomialSpec withOffset = spec;
    withOffset.offset = offset.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, withOffset);
    ext_rng* rng = seeded(9102u);
    cycle(combiner, rng, 2, &recOffset);
    ext_rng_destroy(rng);
  }
  {
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);
    combiner.setCategoryOffset(offset.data());
    ext_rng* rng = seeded(9102u);
    cycle(combiner, rng, 2, &recSwapped);
    ext_rng_destroy(rng);
  }
  {
    MultinomialSpec withOffset = spec;
    withOffset.offset = offset.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, withOffset);
    combiner.setCategoryOffset(nullptr);
    ext_rng* rng = seeded(9102u);
    cycle(combiner, rng, 2, &recCleared);
    ext_rng_destroy(rng);
  }
  check(recZero == recNull, "an all-zero category offset is the null path");
  check(recCleared == recNull, "clearing a category offset restores it");
  check(recSwapped == recOffset,
        "installing an offset matches building with it");
  check(recOffset != recNull, "and the offset is not inert");

  // (3) the reported blend is softmax(f + o) and is SAME-VINTAGE: a totalFits
  //     write between sweeps - what a predictor mutation's revalidation does,
  //     never entering the combiner - must show in the next blend
  {
    MultinomialSpec withOffset = spec;
    withOffset.offset = offset.data();
    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, withOffset);
    ext_rng* rng = seeded(9103u);
    cycle(combiner, rng, 1, NULL);
    for (size_t i = 0; i < n; ++i) forests[K - 1].totalFits[i] += 0.75;
    const double* blended = combiner.combinedFits(forests);
    bool current = true;
    for (size_t i = 0; i < n; ++i) {
      double maxRaw = -HUGE_VAL, sumExp = 0.0;
      for (size_t k = 0; k < K; ++k)
        maxRaw = std::max(maxRaw, forests[k].totalFits[i] + offset[k * n + i]);
      for (size_t k = 0; k < K; ++k)
        sumExp +=
          std::exp(forests[k].totalFits[i] + offset[k * n + i] - maxRaw);
      for (size_t k = 0; k < K; ++k) {
        double p =
          std::exp(forests[k].totalFits[i] + offset[k * n + i] - maxRaw) /
          sumExp;
        current &= std::fabs(blended[k * n + i] - p) < 1e-14;
      }
    }
    check(current,
          "the reported blend is the softmax of every category's CURRENT "
          "offset fit");
    for (size_t i = 0; i < n; ++i) forests[K - 1].totalFits[i] -= 0.75;
    ext_rng_destroy(rng);
  }

  // (4) the test blend's own offset: a SEPARATE nTest x K object over the test
  //     rows, entering the reported test softmax where the train offset enters
  //     the train one. Its slab is sized off the test store, so this is also
  //     the arm that walks that buffer under the sanitizers.
  {
    const size_t nTest = 5;
    std::vector<double> xTestDummy(nTest, 0.0);
    built(data.buildTest(xTestDummy.data(), nTest));
    std::vector<double> testOffset(nTest * K), testZeros(nTest * K, 0.0);
    for (size_t k = 0; k < K; ++k)
      for (size_t i = 0; i < nTest; ++i) {
        forests[k].totalTestFits.resize(nTest);
        forests[k].totalTestFits[i] =
          0.2 * static_cast<double>(k) - 0.35 * static_cast<double>(i % 3);
        testOffset[k * nTest + i] =
          0.5 - 0.3 * static_cast<double>(k) + 0.1 * static_cast<double>(i);
      }

    MultinomialForestCombiner<ConstantGaussianLeaf> combiner(data, spec);
    const double* plain = combiner.combinedTestFits(forests);
    std::vector<double> recPlain(plain, plain + nTest * K);
    combiner.setCategoryTestOffset(testZeros.data());
    const double* zeroed = combiner.combinedTestFits(forests);
    bool zeroIsNull = true;
    for (size_t j = 0; j < nTest * K; ++j)
      zeroIsNull &= zeroed[j] == recPlain[j];
    check(zeroIsNull, "an all-zero category TEST offset is the null path");

    combiner.setCategoryTestOffset(testOffset.data());
    const double* blended = combiner.combinedTestFits(forests);
    bool formed = true, moved = false;
    for (size_t i = 0; i < nTest; ++i) {
      double maxRaw = -HUGE_VAL, sumExp = 0.0;
      for (size_t k = 0; k < K; ++k)
        maxRaw = std::max(maxRaw, forests[k].totalTestFits[i] +
                                    testOffset[k * nTest + i]);
      for (size_t k = 0; k < K; ++k)
        sumExp += std::exp(forests[k].totalTestFits[i] +
                           testOffset[k * nTest + i] - maxRaw);
      for (size_t k = 0; k < K; ++k) {
        double p = std::exp(forests[k].totalTestFits[i] +
                            testOffset[k * nTest + i] - maxRaw) / sumExp;
        formed &= std::fabs(blended[k * nTest + i] - p) < 1e-14;
        moved |= blended[k * nTest + i] != recPlain[k * nTest + i];
      }
    }
    check(formed, "the test blend is the softmax of the offset TEST fits");
    check(moved, "and the test offset is not inert");

    // the test blend follows the test fits, not a snapshot: a totalTestFits
    // write between reports shows in the next one
    for (size_t i = 0; i < nTest; ++i) forests[K - 1].totalTestFits[i] += 0.9;
    const double* after = combiner.combinedTestFits(forests);
    bool current = true;
    for (size_t i = 0; i < nTest; ++i) {
      double maxRaw = -HUGE_VAL, sumExp = 0.0;
      for (size_t k = 0; k < K; ++k)
        maxRaw = std::max(maxRaw, forests[k].totalTestFits[i] +
                                    testOffset[k * nTest + i]);
      for (size_t k = 0; k < K; ++k)
        sumExp += std::exp(forests[k].totalTestFits[i] +
                           testOffset[k * nTest + i] - maxRaw);
      for (size_t k = 0; k < K; ++k)
        current &= std::fabs(after[k * nTest + i] -
                             std::exp(forests[k].totalTestFits[i] +
                                      testOffset[k * nTest + i] - maxRaw) /
                               sumExp) < 1e-14;
    }
    check(current, "the test blend reads every category's CURRENT test fit");

    // clearing returns to the offset-free test path, pointer for pointer
    for (size_t i = 0; i < nTest; ++i) forests[K - 1].totalTestFits[i] -= 0.9;
    combiner.setCategoryTestOffset(nullptr);
    const double* cleared = combiner.combinedTestFits(forests);
    bool restored = true;
    for (size_t j = 0; j < nTest * K; ++j)
      restored &= cleared[j] == recPlain[j];
    check(restored, "clearing a category test offset restores the null path");

    // the TRAIN offset is untouched by any of it
    check(combiner.combinedFits(forests) != nullptr,
          "the train blend survives a test-offset cycle");
  }

  printf("ok: multinomial category offset\n");
}

// The active-row mask on the softmax coupling, at the kernel. The mask is
// GLOBAL, so a masked combiner over n rows is the SAME combiner over the
// compacted active rows: bit for bit in the working response and the composed
// precision at every active row, and variate for variate in the Polya-Gamma
// stream. The comparison is well posed because the margin C_if is row-local (a
// log-sum-exp across the categories AT THAT ROW), so deleting a row changes no
// other row's conditional.
//
// This is the arm that pins the SKIP semantics. The Polya-Gamma sampler is a
// rejection sampler whose consumption depends on psi, so an implementation that
// draws an inactive row's K latents and discards them desynchronizes the two
// streams and every later active row parts. Two further pins ride along: an
// inactive row's composed precision is EXACTLY zero (it leaves every leaf
// sufficient statistic, branch score and leaf draw of every forest), and its
// working response stays finite, because the zero goes into the precision and
// never into omega, which the response divides by.
static void testActiveRowsMultinomialKernel() {
  const size_t n = 12, K = 3;
  std::vector<double> active(n);
  std::vector<size_t> kept;
  for (size_t i = 0; i < n; ++i) {
    active[i] = (i == 0 || i % 5 == 1) ? 0.0 : 1.0;
    if (active[i] != 0.0) kept.push_back(i);
  }
  const size_t m = kept.size();

  // multi-trial rows, so the arm also covers PG(n_i, .)'s variate summing: a
  // skipped row must consume none of its n_i draws
  std::vector<int> counts(n * K, 0);
  std::vector<double> trials(n);
  std::vector<double> fits(n * K);
  for (size_t i = 0; i < n; ++i) {
    trials[i] = 1 + static_cast<int>(i % 3);
    counts[((3 * i + 1) % K) * n + i] = trials[i];
    for (size_t k = 0; k < K; ++k)
      fits[k * n + i] =
        0.4 * static_cast<double>(i) - 1.1 * static_cast<double>(k);
  }
  std::vector<int> countsKept(m * K, 0);
  std::vector<double> trialsKept(m);
  std::vector<double> fitsKept(m * K);
  for (size_t j = 0; j < m; ++j) {
    trialsKept[j] = trials[kept[j]];
    for (size_t k = 0; k < K; ++k) {
      countsKept[k * m + j] = counts[k * n + kept[j]];
      fitsKept[k * m + j] = fits[k * n + kept[j]];
    }
  }

  auto build = [](size_t rows, const int* c, const double* t, const double* f,
                  size_t categories, ColumnStore& data,
                  std::vector<double>& xDummy,
                  std::vector<Forest<ConstantGaussianLeaf>>& forests) {
    xDummy.assign(rows, 0.0);
    built(data.build(xDummy.data(), rows, 1, 100));
    forests.resize(categories);
    for (size_t k = 0; k < categories; ++k) {
      forests[k].numTrees = 1;
      forests[k].leaf.scale = 3.0;
      forests[k].k = 2.0;
      forests[k].treeFits.assign(rows, 0.0);
      forests[k].totalFits.assign(f + k * rows, f + (k + 1) * rows);
    }
    MultinomialSpec spec;
    spec.numCategories = categories;
    spec.counts = c;
    spec.trials = t;
    return spec;
  };

  ColumnStore dataMasked, dataKept;
  std::vector<double> xMasked, xKept;
  std::vector<Forest<ConstantGaussianLeaf>> forestsMasked, forestsKept;
  MultinomialSpec specMasked = build(n, counts.data(), trials.data(),
                                     fits.data(), K, dataMasked, xMasked,
                                     forestsMasked);
  MultinomialSpec specKept = build(m, countsKept.data(), trialsKept.data(),
                                   fitsKept.data(), K, dataKept, xKept,
                                   forestsKept);
  MultinomialForestCombiner<ConstantGaussianLeaf> masked(dataMasked,
                                                         specMasked);
  MultinomialForestCombiner<ConstantGaussianLeaf> compacted(dataKept, specKept);
  masked.setActiveRows(active.data());

  ext_rng* rngMasked = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngCompacted = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER,
                                         NULL);
  ext_rng_setSeed(rngMasked, 20260813u);
  ext_rng_setSeed(rngCompacted, 20260813u);

  bool agrees = true, zeroed = true, finite = true;
  for (size_t f = 0; f < K; ++f) {
    masked.drawForestGlue(f, rngMasked, forestsMasked);
    ForestResponse mf = masked.formForestResponse(f, forestsMasked, nullptr,
                                                  nullptr);
    compacted.drawForestGlue(f, rngCompacted, forestsKept);
    ForestResponse cf = compacted.formForestResponse(f, forestsKept, nullptr,
                                                     nullptr);
    for (size_t j = 0; j < m; ++j)
      agrees = agrees && mf.response[kept[j]] == cf.response[j] &&
               mf.weights[kept[j]] == cf.weights[j];
    for (size_t i = 0; i < n; ++i)
      if (active[i] == 0.0) {
        zeroed = zeroed && mf.weights[i] == 0.0;
        finite = finite && std::isfinite(mf.response[i]);
      }
  }
  check(agrees,
        "a masked multinomial coupling is bitwise the compacted one at every "
        "active row");
  check(zeroed, "an inactive row's composed precision is exactly zero");
  check(finite,
        "an inactive row's working response stays finite (omega is never "
        "zeroed)");
  check(ext_rng_simulateContinuousUniform(rngMasked) ==
          ext_rng_simulateContinuousUniform(rngCompacted),
        "an inactive row's K Polya-Gamma draws are skipped, not discarded");

  // clearing restores the unmasked kernel exactly, which is what makes the
  // engine's all-ones normalization a no-op rather than a near-no-op
  masked.setActiveRows(nullptr);
  ext_rng* rngCleared = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER,
                                       NULL);
  ext_rng* rngNever = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngCleared, 20260814u);
  ext_rng_setSeed(rngNever, 20260814u);
  ColumnStore dataNever;
  std::vector<double> xNever;
  std::vector<Forest<ConstantGaussianLeaf>> forestsNever;
  MultinomialSpec specNever = build(n, counts.data(), trials.data(),
                                    fits.data(), K, dataNever, xNever,
                                    forestsNever);
  MultinomialForestCombiner<ConstantGaussianLeaf> never(dataNever, specNever);
  bool restored = true;
  for (size_t f = 0; f < K; ++f) {
    masked.drawForestGlue(f, rngCleared, forestsMasked);
    ForestResponse mf = masked.formForestResponse(f, forestsMasked, nullptr,
                                                  nullptr);
    never.drawForestGlue(f, rngNever, forestsNever);
    ForestResponse nf = never.formForestResponse(f, forestsNever, nullptr,
                                                 nullptr);
    for (size_t i = 0; i < n; ++i)
      restored = restored && mf.response[i] == nf.response[i] &&
                 mf.weights[i] == nf.weights[i];
  }
  check(restored, "clearing the mask restores the unmasked coupling bitwise");

  ext_rng_destroy(rngNever);
  ext_rng_destroy(rngCleared);
  ext_rng_destroy(rngCompacted);
  ext_rng_destroy(rngMasked);
  printf("ok: multinomial active-row mask kernel\n");
}

// A zero-trial row at the kernel. Its likelihood factor is the constant 1
// (PG(0, .) is the point mass at 0 and kappa = 0), so it is exactly an inactive
// row: the combiner over n rows, some empty, is bitwise the combiner over the
// compacted non-empty rows in the working response and the composed precision,
// and variate for variate in the Polya-Gamma stream. The mask arm above pins
// the same three properties; this one pins that the empty rows reach them with
// no mask installed, and composed with a caller's mask over other rows. A
// count swap that fills the empty rows re-admits them: the kernel is then
// bitwise one built over the filled counts.
static void testZeroTrialsMultinomialKernel() {
  const size_t n = 12, K = 3;
  std::vector<int> counts(n * K, 0);
  std::vector<double> trials(n, 0);
  std::vector<int> countsFilled(n * K, 0);
  std::vector<double> trialsFilled(n);
  std::vector<double> fits(n * K), active(n, 1.0);
  for (size_t i = 0; i < n; ++i) {
    bool empty = i == 2 || i % 4 == 3;
    trialsFilled[i] = 1 + static_cast<int>(i % 3);
    countsFilled[((2 * i + 1) % K) * n + i] = trialsFilled[i];
    if (!empty) {
      trials[i] = trialsFilled[i];
      counts[((2 * i + 1) % K) * n + i] = trials[i];
    }
    for (size_t k = 0; k < K; ++k)
      fits[k * n + i] =
        0.3 * static_cast<double>(i) - 0.9 * static_cast<double>(k);
  }
  active[0] = active[5] = 0.0;  // a caller's mask over two non-empty rows

  struct Fixture {
    ColumnStore data;
    std::vector<double> x;
    std::vector<Forest<ConstantGaussianLeaf>> forests;
    std::vector<int> counts;
    std::vector<double> trials;
    std::unique_ptr<MultinomialForestCombiner<ConstantGaussianLeaf>> combiner;
  };
  // the fixture over the rows in keep, with their counts, trials and fits
  auto build = [&](const std::vector<size_t>& keep, const int* c,
                   const double* t, Fixture& fixture) {
    size_t m = keep.size();
    fixture.x.assign(m, 0.0);
    built(fixture.data.build(fixture.x.data(), m, 1, 100));
    fixture.counts.assign(m * K, 0);
    fixture.trials.assign(m, 0);
    fixture.forests.resize(K);
    for (size_t k = 0; k < K; ++k) {
      fixture.forests[k].numTrees = 1;
      fixture.forests[k].leaf.scale = 3.0;
      fixture.forests[k].k = 2.0;
      fixture.forests[k].treeFits.assign(m, 0.0);
      fixture.forests[k].totalFits.resize(m);
      for (size_t j = 0; j < m; ++j) {
        fixture.forests[k].totalFits[j] = fits[k * n + keep[j]];
        fixture.counts[k * m + j] = c[k * n + keep[j]];
      }
    }
    for (size_t j = 0; j < m; ++j) fixture.trials[j] = t[keep[j]];
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = fixture.counts.data();
    spec.trials = fixture.trials.data();
    fixture.combiner =
      std::make_unique<MultinomialForestCombiner<ConstantGaussianLeaf>>(
        fixture.data, spec);
  };
  // one K-category pass over both fixtures from one seed: kept[j] is the row
  // of full that compacted row j is; every other row of full must be out
  auto compare = [&](Fixture& full, Fixture& compacted,
                     const std::vector<size_t>& kept, unsigned int seed,
                     const char* what) {
    ext_rng* rngFull = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng* rngCompacted =
      ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngFull, seed);
    ext_rng_setSeed(rngCompacted, seed);
    std::vector<bool> isKept(n, false);
    for (size_t row : kept) isKept[row] = true;
    bool agrees = true, zeroed = true, finite = true;
    for (size_t f = 0; f < K; ++f) {
      full.combiner->drawForestGlue(f, rngFull, full.forests);
      ForestResponse ff = full.combiner->formForestResponse(f, full.forests,
                                                            nullptr, nullptr);
      compacted.combiner->drawForestGlue(f, rngCompacted, compacted.forests);
      ForestResponse cf = compacted.combiner->formForestResponse(
        f, compacted.forests, nullptr, nullptr);
      for (size_t j = 0; j < kept.size(); ++j)
        agrees = agrees && ff.response[kept[j]] == cf.response[j] &&
                 ff.weights[kept[j]] == cf.weights[j];
      for (size_t i = 0; i < n; ++i)
        if (!isKept[i]) {
          zeroed = zeroed && ff.weights[i] == 0.0;
          finite = finite && std::isfinite(ff.response[i]);
        }
    }
    bool sameStream = ext_rng_simulateContinuousUniform(rngFull) ==
                      ext_rng_simulateContinuousUniform(rngCompacted);
    ext_rng_destroy(rngCompacted);
    ext_rng_destroy(rngFull);
    if (!(agrees && zeroed && finite && sameStream))
      printf("  %s: agrees %d, zeroed %d, finite %d, stream %d\n", what,
             agrees, zeroed, finite, sameStream);
    return agrees && zeroed && finite && sameStream;
  };

  std::vector<size_t> all(n), nonEmpty, neither;
  for (size_t i = 0; i < n; ++i) {
    all[i] = i;
    if (trials[i] != 0) {
      nonEmpty.push_back(i);
      if (active[i] != 0.0) neither.push_back(i);
    }
  }

  Fixture withEmpty, compacted;
  build(all, counts.data(), trials.data(), withEmpty);
  build(nonEmpty, counts.data(), trials.data(), compacted);
  check(compare(withEmpty, compacted, nonEmpty, 20260928u, "unmasked"),
        "zero-trial rows are bitwise the compacted multinomial kernel: zero "
        "precision, finite response, no variate drawn");

  // composed with a caller's mask over other rows, and the clear keeps the
  // empty rows out
  Fixture compactedMasked;
  build(neither, counts.data(), trials.data(), compactedMasked);
  withEmpty.combiner->setActiveRows(active.data());
  check(compare(withEmpty, compactedMasked, neither, 20260929u, "masked"),
        "zero-trial rows compose with a mask over other rows");
  withEmpty.combiner->setActiveRows(nullptr);
  Fixture compactedAgain;
  build(nonEmpty, counts.data(), trials.data(), compactedAgain);
  check(compare(withEmpty, compactedAgain, nonEmpty, 20260930u, "cleared"),
        "clearing the mask leaves the zero-trial rows out");

  // filling the empty rows re-admits them
  withEmpty.combiner->setCounts(countsFilled.data(), trialsFilled.data());
  Fixture filled;
  build(all, countsFilled.data(), trialsFilled.data(), filled);
  check(compare(withEmpty, filled, all, 20261001u, "filled"),
        "a count swap that fills a zero-trial row re-admits it");

  printf("ok: multinomial zero-trial kernel\n");
}

// The per-observation log-likelihood channel: requesting it draws no rng and
// mutates no state (computed post-hoc at storeSample), so sigma/train are
// bitwise unchanged, and each family's values equal the closed-form density of
// the recorded fit and sigma on a tiny fixed input.
static void testLogLikelihood() {
  const size_t n = 200, p = 3;
  std::vector<double> x(n * p), yGaussian(n), yBinary(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double eta = 2.0 * (x[i] - 0.5) + x[i + n];
    yGaussian[i] = eta + 0.3 * (runif01() - 0.5);
    yBinary[i] =
      runif01() < 0.5 * std::erfc(-eta / std::sqrt(2.0)) ? 1.0 : 0.0;
  }

  SamplerOptions options;
  options.numTrees = 25;
  const size_t numBurnIn = 30, numSamples = 20;

  // (1) NULL costs nothing: an identical seeded run with the channel off draws
  // the same sigma/train as one with it on
  auto runGaussian = [&](bool withLogLik, std::vector<double>& sigma,
                         std::vector<double>& fits,
                         std::vector<double>& loglik) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 4242);
    ConstantLeafSampler sampler(x.data(), yGaussian.data(), n, p, nullptr,
                                nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, options, &rng);
    sigma.assign(numSamples, 0.0);
    fits.assign(n * numSamples, 0.0);
    loglik.assign(n * numSamples, 0.0);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();
    if (withLogLik) results.logLikelihood = loglik.data();
    sampler.run(numBurnIn, numSamples, results);
    ext_rng_destroy(rng);
  };

  std::vector<double> sigmaOff, fitsOff, llOff, sigmaOn, fitsOn, llOn;
  runGaussian(false, sigmaOff, fitsOff, llOff);
  runGaussian(true, sigmaOn, fitsOn, llOn);
  check(sigmaOff == sigmaOn && fitsOff == fitsOn,
        "requesting logLikelihood leaves sigma and train bitwise unchanged");

  // (2) gaussian: dnorm(y, fit, sigma, log)
  const double logSqrt2Pi = 0.5 * std::log(2.0 * 3.141592653589793);
  bool gaussianOk = true;
  for (size_t s = 0; s < numSamples && gaussianOk; ++s)
    for (size_t i = 0; i < n; ++i) {
      double z = (yGaussian[i] - fitsOn[i + s * n]) / sigmaOn[s];
      double expected = -logSqrt2Pi - std::log(sigmaOn[s]) - 0.5 * z * z;
      if (std::fabs(llOn[i + s * n] - expected) > 1e-9) {
        gaussianOk = false;
        break;
      }
    }
  check(gaussianOk, "gaussian logLikelihood equals the normal log density");

  // (3) probit: log dbinom(y, 1, Phi(eta)); the fit is the latent location
  {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 909);
    ConstantLeafSampler sampler(x.data(), yBinary.data(), n, p, nullptr,
                                nullptr, ResponseFamily::probit, 1.0, 3.0, 1.0,
                                options, &rng);
    std::vector<double> fits(n * numSamples), loglik(n * numSamples);
    Results results;
    results.trainingFits = fits.data();
    results.logLikelihood = loglik.data();
    sampler.run(numBurnIn, numSamples, results);
    ext_rng_destroy(rng);

    const double sqrtHalf = 1.0 / std::sqrt(2.0);
    bool probitOk = true;
    for (size_t s = 0; s < numSamples && probitOk; ++s)
      for (size_t i = 0; i < n; ++i) {
        double eta = fits[i + s * n];
        double expected = yBinary[i] != 0.0
          ? std::log(0.5 * std::erfc(-eta * sqrtHalf))
          : std::log(0.5 * std::erfc(eta * sqrtHalf));
        if (std::fabs(loglik[i + s * n] - expected) > 1e-8) {
          probitOk = false;
          break;
        }
      }
    check(probitOk, "probit logLikelihood equals log dbinom(y, 1, Phi(eta))");
  }

  // (4) weighted logistic: w * log dbinom(y, 1, plogis(eta))
  {
    std::vector<double> w(n);
    for (size_t i = 0; i < n; ++i) w[i] = static_cast<double>(1 + (i % 3));
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 707);
    // the constructor takes (x, y, n, p, weights, offset, family, ...)
    ConstantLeafSampler sampler(x.data(), yBinary.data(), n, p, w.data(),
                                nullptr, ResponseFamily::logistic, 1.0, 3.0,
                                1.0, options, &rng);
    std::vector<double> fits(n * numSamples), loglik(n * numSamples);
    Results results;
    results.trainingFits = fits.data();
    results.logLikelihood = loglik.data();
    sampler.run(numBurnIn, numSamples, results);
    ext_rng_destroy(rng);

    // stable per-trial log-prob: -log(1 + exp(-eta)) for a success,
    // -log(1 + exp(eta)) for a failure; the weighted channel is w times it
    bool logisticOk = true;
    for (size_t s = 0; s < numSamples && logisticOk; ++s)
      for (size_t i = 0; i < n; ++i) {
        double eta = fits[i + s * n];
        if (std::fabs(eta) > 30.0) continue; // avoid exp overflow in the ref
        double perTrial = -std::log1p(std::exp(yBinary[i] != 0.0 ? -eta : eta));
        double expected = w[i] * perTrial;
        if (std::fabs(loglik[i + s * n] - expected) > 1e-8) {
          logisticOk = false;
          break;
        }
      }
    check(logisticOk,
          "weighted logistic logLikelihood equals w * log dbinom(y, 1, p)");
  }

  printf("ok: per-observation log-likelihood channel\n");
}

// A BCF treatment forest handed a moderator subset must never split outside it,
// while the prognostic forest keeps reading the full store. Signal sits in a
// column tau is forbidden to use, so an unrestricted tau would split there.
static void testBCFTauModeratorRestriction(ext_rng* rng) {
  const size_t n = 400, p = 4;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    z[i] = runif01() < 0.5 ? 1.0 : 0.0;
    double mu = 3.0 * x[i + 2 * n] + x[i + 1 * n];  // strongest in col 2
    double tau = 2.0 * x[i] + 3.0 * x[i + 2 * n];   // col 0 allowed, col 2 not
    y[i] = mu + z[i] * tau + 0.2 * (runif01() - 0.5);
  }

  const std::vector<size_t> allowed = {0};
  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = 50; spec.mu.base = 0.95; spec.mu.power = 2.0;
  spec.tau.numTrees = 40; spec.tau.base = 0.95; spec.tau.power = 2.0;
  spec.tau.columns = allowed.data();
  spec.tau.numColumns = allowed.size();
  spec.z = z.data();

  Sampler<ConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &rng);
  Results empty;
  sampler.run(120, 120, empty);

  SamplerStateData state;
  sampler.getState(state);
  size_t tauSplits = 0;
  bool tauContained = true;
  for (const std::vector<FlatNode>& tree : state.chains[0].forests[1].trees)
    for (const FlatNode& node : tree)
      if (node.variable != invalidVariable) {
        ++tauSplits;
        if (node.variable != 0) tauContained = false;
      }
  check(tauContained, "BCF tau never splits outside its moderator subset");
  check(tauSplits > 0, "BCF tau still splits on its allowed moderators");

  bool muUsesForbidden = false;
  for (const std::vector<FlatNode>& tree : state.chains[0].forests[0].trees)
    for (const FlatNode& node : tree)
      if (node.variable != invalidVariable && node.variable != 0)
        muUsesForbidden = true;
  check(muUsesForbidden, "BCF mu reads the full store while tau is restricted");

  printf("ok: BCF tau moderator restriction (%lu tau splits, all in subset)\n",
         static_cast<unsigned long>(tauSplits));
}

// The info dump names its forest. The widened printers must reach forest 1 of
// a BCF sampler on BOTH branches - saved slots under keepTrees, live trees
// without it - while forest 0 renders exactly what it always did. tau is
// restricted to one moderator column, so the forest a dump came from is
// legible in the dump itself: every split tau prints names column 0, and mu
// names others.
static void testPrintTreesForest() {
  // A local stream and locally owned generator, so adding this test shifts
  // neither the shared runif01() state nor the shared rng the hardcoded
  // characteristic values downstream depend on.
  std::uint64_t state = 20260814u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };

  const size_t n = 300, p = 4;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    y[i] = 3.0 * x[i + 2 * n] + x[i + n] + z[i] * 4.0 * x[i] +
           0.2 * (unif() - 0.5);
  }

  const std::vector<size_t> moderators = {0};
  SamplerOptions options;
  options.keepTrees = true;
  options.numSamplesToStore = 2;
  AmplitudeSpec spec;
  spec.mu.numTrees = 30;
  spec.tau.numTrees = 20;
  spec.tau.columns = moderators.data();
  spec.tau.numColumns = moderators.size();
  spec.z = z.data();

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 9310u);
  Sampler<ConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, &rng);
  Results empty;
  sampler.run(150, 2, empty);

  // ten trees, so that some rule of forest 0 is off the moderator
  const size_t chain = 0, slot = 0,
               trees[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
  auto dump = [&](size_t forestIndex, size_t numSampleIndices) {
    std::string text;
    beginPrintCapture(text);
    sampler.printTrees(&chain, 1, &slot, numSampleIndices, trees,
                       std::size(trees), forestIndex, false);
    endPrintCapture();
    return text;
  };
  auto splitVariables = [](const std::string& text) {
    std::vector<long> variables;
    for (size_t at = text.find("var: "); at != std::string::npos;
         at = text.find("var: ", at + 1))
      variables.push_back(std::strtol(text.c_str() + at + 5, nullptr, 10));
    return variables;
  };

  for (int saved = 1; saved >= 0; --saved) {
    if (saved == 0) sampler.setTreeStorage(false, 0);
    std::string branch(saved ? "saved " : "live ");
    std::string mu = dump(0, saved ? 1 : 0), tau = dump(1, saved ? 1 : 0);
    // forest 0's head is the rendering the R surface's format tests pin
    check(mu.compare(0, saved ? 6 : 12, saved ? "TBN: 1" : "n: 300 TBN: ") == 0,
          (branch + "dump of forest 0 opens in its branch's format").c_str());
    check(!tau.empty() && mu != tau,
          (branch + "dump of forest 1 is its own").c_str());
    std::vector<long> muVariables = splitVariables(mu),
                      tauVariables = splitVariables(tau);
    bool tauContained = !tauVariables.empty();
    // the dump counts the variable from 1: the moderator, column 0, prints 1
    for (long variable : tauVariables) tauContained &= variable == 1;
    check(tauContained, (branch + "dump of forest 1 is tau's, splitting only "
                                  "on its moderator").c_str());
    bool muBeyond = false;
    for (long variable : muVariables) muBeyond |= variable != 1;
    check(muBeyond,
          (branch + "dump of forest 0 is mu's, reading the full store").c_str());
  }

  ext_rng_destroy(rng);
  printf("ok: printTrees forest index\n");
}

// The mid-chain calibration surface at the engine boundary. Four claims the R
// tests can only see through the bridge: the reported prior scale is the leaf
// scale carried into response units by an independently computed factor; a
// named sd lands on EVERY chain as k against that scale, the leaf scale
// standing; a write of the sd held is bitwise inert; and a combiner refuses
// the write while the reader still serves each of its forests.
static void testForestCalibration() {
  // A local stream and locally owned generators, so adding this test shifts
  // neither the shared runif01() state nor the shared rng the hardcoded
  // characteristic values downstream depend on.
  std::uint64_t state = 20260813u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };

  const size_t n = 300, p = 3, numChains = 3, numTrees = 40;
  std::vector<double> x(n * p), y(n), z(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    z[i] = unif() < 0.5 ? 1.0 : 0.0;
    y[i] = 7.0 * (x[i] - x[i + n]) + z[i] + 0.4 * (unif() - 0.5);
  }

  ext_rng* rngs[numChains];
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 9200 + static_cast<std::uint32_t>(c));
  }

  SamplerOptions options;
  options.numTrees = numTrees;
  options.numChains = numChains;
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, rngs);

  // the reported scale against the factor recomputed from the response
  // transform and the tree count alone
  double factor = sampler.fitScale() * std::sqrt(static_cast<double>(numTrees));
  ForestCalibration calibration = sampler.forestCalibration(0, 0);
  check(calibration.responseScale == sampler.fitScale(),
        "calibration: the reported transform is the response's own");
  check(calibration.priorScale ==
          sampler.chain(0).leaf().scale * factor,
        "calibration: prior scale is the leaf scale in response units");
  check(calibration.priorSd == calibration.priorScale / calibration.k,
        "calibration: prior sd is prior scale over k");
  check(calibration.priorMean == calibration.responseShift,
        "calibration: prior mean is the transform's shift");
  check(!calibration.kHasHyperprior,
        "calibration: a fixed k reports no hyperprior");
  // the default is the family-keyed node scale carried out, so the surface is
  // reading the engine rather than echoing a stored name
  check(std::fabs(calibration.priorScale / (0.5 * sampler.fitScale()) - 1.0) <
          1.0e-12,
        "calibration: an unnamed model reports the node scale in response "
        "units");

  // a named sd lands on every chain as the fixed k that states it against
  // the reported scale, to the bit, and the internal leaf scale stands
  double leafScale = sampler.chain(0).leaf().scale;
  check(std::isnan(calibration.namedSd) && std::isnan(calibration.kPriorScale),
        "calibration: a k-named fixed prior holds no sd and no chi scale");
  check(sampler.setForestNamedSd(0, 0.7),
        "calibration: a single-forest write is accepted");
  for (size_t c = 0; c < numChains; ++c) {
    ForestCalibration named = sampler.forestCalibration(c, 0);
    check(named.namedSd == 0.7 && named.k == named.priorScale / 0.7 &&
            named.priorScale == calibration.priorScale &&
            sampler.chain(c).leaf().scale == leafScale,
          "calibration: the named sd reaches every chain as k, the leaf "
          "scale standing");
  }
  // a write of the sd held is skipped: a k written over the translation
  // would be restated by a write that ran
  double translated = sampler.k(0);
  check(sampler.setForestFixedK(0, 5.0) && sampler.setForestNamedSd(0, 0.7) &&
          sampler.k(0) == 5.0,
        "calibration: a write of the sd held is skipped");
  // and the skip is not vacuous - another sd writes
  check(sampler.setForestNamedSd(0, 0.7 * (1.0 + 1.0e-9)) &&
          sampler.k(0) != 5.0 && sampler.k(0) != translated,
        "calibration: a different sd restates k");

  // an out-of-range forest is a capability answer, not a raise
  check(!sampler.setForestNamedSd(1, 0.7),
        "calibration: an out-of-range forest refuses the write");
  // and the READER, which has no refusal channel of its own, answers with a
  // default-constructed calibration rather than reading past the last forest -
  // the flat C getter turns that into its own "0, touching nothing"
  ForestCalibration missing = sampler.forestCalibration(0, 1);
  check(missing.priorScale == 0.0 && missing.priorSd == 0.0 &&
          missing.priorMean == 0.0 && missing.k == 0.0 &&
          missing.responseScale == 0.0 && missing.responseShift == 0.0 &&
          !missing.kHasHyperprior,
        "calibration: an out-of-range forest reads as the empty calibration");
  // and the five map quantities are NaN there and on the forest that DOES
  // exist: a single-forest sampler's scale is not map-derived, which is a
  // positive signal rather than a plausible 1.0 a caller would multiply by
  check(std::isnan(missing.amplitudePriorVariance) &&
          std::isnan(missing.amplitudePriorScale) &&
          std::isnan(missing.basisScale) && std::isnan(missing.mapAnchor),
        "calibration: the empty calibration carries no map quantities");
  ForestCalibration offMap = sampler.forestCalibration(0, 0);
  check(std::isnan(offMap.amplitudePriorVariance) &&
          std::isnan(offMap.amplitudePriorScale) &&
          std::isnan(offMap.basisScale) && std::isnan(offMap.mapAnchor),
        "calibration: a single-forest sampler reports no map quantities");

  {
    ext_rng* bcfRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(bcfRng, 9210);
    SamplerOptions bcfOptions;
    AmplitudeSpec spec;
    spec.mu.numTrees = 30;
    spec.tau.numTrees = 15;
    spec.z = z.data();
    Sampler<ConstantGaussianLeaf> bcf(x.data(), y.data(), n, p, nullptr,
                                      nullptr, 1.0, 3.0, 0.37804942330213542,
                                      bcfOptions, spec, &bcfRng);
    check(bcf.numForests() == 2, "calibration: the BCF fixture has two forests");
    // the reader is total over a combiner's forests, each against its own tree
    // count, so the map's ratio is visible rather than hidden
    ForestCalibration mu = bcf.forestCalibration(0, 0);
    ForestCalibration tau = bcf.forestCalibration(0, 1);
    check(mu.priorScale > 0.0 && tau.priorScale > 0.0,
          "calibration: both BCF forests report a positive prior scale");
    check(mu.k == 1.0 && !mu.kHasHyperprior,
          "calibration: the BCF map pins k at one");
    check(mu.priorScale ==
            bcf.chain(0).leaf().scale * bcf.fitScale() * std::sqrt(30.0),
          "calibration: the BCF prognostic scale carries its own tree count");
    // the writer refuses, because the map owns both halves
    check(!bcf.setForestNamedSd(0, 2.5) && !bcf.setForestNamedSd(1, 2.5) &&
            std::isnan(bcf.forestCalibration(0, 0).namedSd),
          "calibration: a combiner refuses the write on every forest");
    ext_rng_destroy(bcfRng);
  }

  for (size_t c = 0; c < numChains; ++c) ext_rng_destroy(rngs[c]);
  printf("ok: forest calibration read/write (prior scale %.4f)\n",
         calibration.priorScale);
}

// The every-row unit, as the engine has always computed it: the sample sd of
// a working response in two passes. Kept statement for statement, so the
// compiler treats it as it treats the engine's.
static double everyRowSd(const double* yScaled, size_t n) {
  double mean = 0.0;
  for (size_t i = 0; i < n; ++i) mean += yScaled[i];
  mean /= static_cast<double>(n);
  double sumSquares = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double d = yScaled[i] - mean;
    sumSquares += d * d;
  }
  return std::sqrt(sumSquares / static_cast<double>(n - 1));
}

// The unit a forest's sd is stated in, for a gaussian model of several
// forests: the sample sd of the working response over the rows its range was
// read from. With a row out that is the sd of the rows in, one less than
// their count in the divisor; with none out it is the every-row loop's value
// to the last bit, at sizes that would show a reordered sum. A carried anchor
// replaces either.
static void testForestUnitRowsIn() {
  std::uint64_t state = 20261016u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t p = 2, numChains = 2;
  SamplerOptions options;
  options.numChains = numChains;
  struct Built {
    std::unique_ptr<ConstantLeafSampler> sampler;
    std::vector<ext_rng*> rngs;
    Built() = default;
    Built(Built&&) = default;
    ~Built() {
      sampler.reset();
      destroyDrawRngs(rngs);
    }
  };
  std::vector<double> x, y, basis;
  auto build = [&](size_t n, const double* weights, double anchor) {
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 12;
    spec.forests[1].forest.numTrees = 8;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = basis.data();
    spec.forests[1].numBasisColumns = 2;
    spec.anchor = anchor;
    Built built;
    built.rngs = makeDrawRngs(numChains, 9400);
    built.sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, weights, nullptr, 1.0, 3.0,
      0.37804942330213542, options, spec, built.rngs.data());
    return built;
  };
  auto fill = [&](size_t n) {
    x.resize(n * p);
    y.resize(n);
    basis.resize(2 * n);
    for (double& v : x) v = unif();
    for (size_t i = 0; i < n; ++i) {
      double zi = unif() < 0.5 ? 1.0 : 0.0;
      basis[2 * i] = 1.0 - zi;
      basis[2 * i + 1] = zi;
      y[i] = 5.0 * x[i] + zi * (1.0 + x[i + n]) + 0.3 * (unif() - 0.5);
    }
  };
  double nan = std::numeric_limits<double>::quiet_NaN();

  // no row out: the every-row loop over the engine's own working response
  for (size_t n : {64u, 100u, 137u, 250u}) {
    fill(n);
    std::vector<double> positive(n);
    for (double& w : positive) w = 0.25 + 1.5 * unif();
    Built bare = build(n, nullptr, nan);
    Built weighted = build(n, positive.data(), nan);
    double expected =
      everyRowSd(TestPeer::workingResponse(bare.sampler->chain(0)), n);
    bool same = true;
    for (size_t c = 0; c < numChains; ++c)
      for (size_t f = 0; f < 2; ++f)
        if (bare.sampler->forestCalibration(c, f).mapAnchor != expected ||
            weighted.sampler->forestCalibration(c, f).mapAnchor != expected)
          same = false;
    check(same && expected > 0.0,
          "with no row out the unit is the every-row loop's, bit for bit");
  }

  // rows out, holding the response's extremes, the rows in at fractional
  // weights: the unweighted sd of the rows in over their own range
  const size_t n = 137;
  fill(n);
  std::vector<double> weights(n);
  double lo = 0.0, hi = 0.0, mean = 0.0, sumSquares = 0.0, numIn = 0.0;
  for (size_t i = 0; i < n; ++i) {
    bool in = i % 3 != 0;
    weights[i] = in ? 0.25 + 1.5 * unif() : 0.0;
    if (!in) {
      y[i] += i % 2 == 0 ? 50.0 : -50.0;
      continue;
    }
    if (numIn == 0.0 || y[i] < lo) lo = y[i];
    if (numIn == 0.0 || y[i] > hi) hi = y[i];
    mean += y[i];
    numIn += 1.0;
  }
  mean /= numIn;
  for (size_t i = 0; i < n; ++i)
    if (weights[i] > 0.0) sumSquares += (y[i] - mean) * (y[i] - mean);
  double literal = std::sqrt(sumSquares / (numIn - 1.0)) / (hi - lo);
  {
    Built out = build(n, weights.data(), nan);
    bool same = out.sampler->fitScale() == hi - lo;
    for (size_t c = 0; c < numChains; ++c)
      for (size_t f = 0; f < 2; ++f)
        if (std::fabs(out.sampler->forestCalibration(c, f).mapAnchor /
                        literal - 1.0) > 1.0e-14)
          same = false;
    check(same, "with rows out the unit is the sd of the rows in");
    double everyRow =
      everyRowSd(TestPeer::workingResponse(out.sampler->chain(0)), n);
    check(everyRow > 10.0 * literal,
          "which the sd over every row is far from, so the literal can fail");
    Built carried = build(n, weights.data(), 0.125);
    check(carried.sampler->forestCalibration(0, 0).mapAnchor == 0.125 &&
            carried.sampler->forestCalibration(1, 1).mapAnchor == 0.125,
          "a carried anchor replaces the unit, rows out or not");
  }

  // a response with one value over the rows read, every row here: the
  // response model scales it by a window of width one, and the anchor is a
  // quarter of that window, what the one forest of a single-forest chain gets
  // there, so the unit is a quarter of the window too, a stated sd is taken,
  // and the map's leaf scales are those of that unit
  {
    fill(n);
    for (double& v : y) v = 3.0;
    Built flat = build(n, nullptr, nan);
    ForestCalibration plain = flat.sampler->forestCalibration(0, 0);
    ForestCalibration level = flat.sampler->forestCalibration(1, 1);
    check(flat.sampler->fitScale() == 1.0 && plain.mapAnchor == 0.25 &&
            plain.mapUnit == 0.25 && level.mapAnchor == 0.25,
          "a constant response has anchor and unit a quarter of its window");
    check(plain.mapSd == 0.25 && level.mapSd == 0.25 &&
            TestPeer::leafScale(flat.sampler->chain(0), 1) ==
              1.0 * 0.25 / std::sqrt(8.0),
          "and the forests' defaults are those of that unit");
    check(flat.sampler->setForestMapSd(1, 0.4) &&
            flat.sampler->forestCalibration(0, 1).mapSd == 0.4,
          "a stated sd is taken on a constant response");
    // one value over the rows in, spread over the rest: the rows in hold
    // fewer than two values, so the response's range and the anchor are read
    // over every row, which has spread
    fill(n);
    std::vector<double> onlyOne(n, 0.0);
    onlyOne[5] = 1.0;
    Built one = build(n, onlyOne.data(), nan);
    double everyRow =
      everyRowSd(TestPeer::workingResponse(one.sampler->chain(0)), n);
    check(one.sampler->forestCalibration(0, 0).mapAnchor == everyRow &&
            everyRow > 0.0,
          "a response with spread keeps its anchor, read over every row");
  }
  printf("ok: forest unit over the rows in the likelihood\n");
}

// A re-derivation that finds too little to read - a row out of the
// likelihood and the rows in at fewer than two distinct values - KEEPS the
// transform: the sampler answers scaleKept and every chain is where the
// same swap with updateScale false leaves it, to the bit, in its transform,
// its working response, its state and the 20 sweeps that follow. That holds
// under a variance forest, with kept draws, with a named sd, which the keep
// does not restate, and under Student-t errors, whose rows in are its own
// marks. The vectors that come in span another range than
// creation's, so a sampler that re-derived from every row instead fails each
// comparison. With enough to read the answer is accepted and the transform
// the rows-in one; a constant response with every row in is accepted too.
static void testScaleKeptStatus() {
  std::uint64_t state = 20261017u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 90, p = 2, numChains = 2, numSweeps = 20;
  const size_t four[] = {3, 11, 20, 41};
  std::vector<double> x(n * p), y(n), yNew(n), offsetNew(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    y[i] = 3.0 * x[i] - 2.0 * x[i + n] + 0.3 * unif();
    yNew[i] = 1.5 * y[i] + 4.0 + unif();
    offsetNew[i] = 2.0 * unif() - 3.0 * x[i];
  }
  // the four rows hold one value of the incoming response, and one of the
  // response less the incoming offset; quarters, so the difference is exact
  const double quarters[] = {1.25, 2.5, 0.75, 3.0};
  for (size_t k = 0; k < 4; ++k) {
    y[four[k]] = quarters[k];
    yNew[four[k]] = 2.0;
    offsetNew[four[k]] = quarters[k] - 0.5;
  }
  std::vector<double> none(n, 0.0), one(n, 0.0), fourIn(n, 0.0), two(n, 0.0);
  one[7] = 0.6;
  for (size_t k = 0; k < 4; ++k)
    fourIn[four[k]] = 0.4 + 0.3 * static_cast<double>(k);
  two[7] = 0.6;
  two[9] = 1.7;

  struct Variant {
    const char* name;
    size_t numVarianceTrees;
    bool keepTrees, namedSd;
    double residualDf;  // NaN for gaussian errors
  };
  const double gaussianErrors = std::numeric_limits<double>::quiet_NaN();
  const Variant variants[] = {
    {"plain", 0, false, false, gaussianErrors},
    {"variance forest", 5, false, false, gaussianErrors},
    {"kept draws", 0, true, false, gaussianErrors},
    {"named sd", 0, false, true, gaussianErrors},
    {"Student-t", 0, false, false, 5.0}};
  struct Built {
    std::unique_ptr<ConstantLeafSampler> sampler;
    std::vector<ext_rng*> rngs;
    Built() = default;
    Built(Built&&) = default;
    ~Built() {
      sampler.reset();
      destroyDrawRngs(rngs);
    }
  };
  // burned in and holding recorded draws, every row in
  auto build = [&](const Variant& variant, const double* response) {
    SamplerOptions options;
    options.numTrees = 15;
    options.numChains = numChains;
    options.numVarianceTrees = variant.numVarianceTrees;
    options.keepTrees = variant.keepTrees;
    options.residualDf = variant.residualDf;
    Built built;
    built.rngs = makeDrawRngs(numChains, 9500);
    built.sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), response, n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, built.rngs.data());
    if (variant.keepTrees) built.sampler->setTreeStorage(true, 4);
    if (variant.namedSd) built.sampler->setForestNamedSd(0, 0.7);
    std::vector<double> sigma(4 * numChains), fits(n * 4 * numChains);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();
    built.sampler->run(5, 4, results);
    return built;
  };
  auto sweeps = [&](ConstantLeafSampler& sampler) {
    std::vector<double> out(numSweeps * numChains * (1 + n));
    Results results;
    results.sigma = out.data();
    results.trainingFits = out.data() + numSweeps * numChains;
    sampler.run(0, numSweeps, results);
    return out;
  };

  size_t numKept = 0;
  for (const Variant& variant : variants) {
    for (const std::vector<double>* weights : {&none, &one, &fourIn}) {
      for (bool response : {true, false}) {
        Built a = build(variant, y.data()), b = build(variant, y.data());
        a.sampler->setWeights(weights->data());
        b.sampler->setWeights(weights->data());
        double lo = 0.0, hi = 0.0, loAfter = 0.0, hiAfter = 0.0;
        a.sampler->getAnchor(lo, hi);
        double kBefore = a.sampler->forestCalibration(1, 0).k;
        ResponseUpdateResult kept =
          response ? a.sampler->setResponse(yNew.data(), true)
                   : a.sampler->setOffset(offsetNew.data(), true);
        ResponseUpdateResult twin =
          response ? b.sampler->setResponse(yNew.data(), false)
                   : b.sampler->setOffset(offsetNew.data(), false);
        a.sampler->getAnchor(loAfter, hiAfter);
        bool same = kept == ResponseUpdateResult::scaleKept &&
                    twin == ResponseUpdateResult::accepted && lo == loAfter &&
                    hi == hiAfter;
        for (size_t c = 0; c < numChains; ++c) {
          double chainLo = 0.0, chainHi = 0.0;
          a.sampler->chain(c).getScale(chainLo, chainHi);
          ForestCalibration ca = a.sampler->forestCalibration(c, 0);
          ForestCalibration cb = b.sampler->forestCalibration(c, 0);
          if (chainLo != lo || chainHi != hi || ca.k != cb.k ||
              ca.k != kBefore || ca.priorScale != cb.priorScale ||
              TestPeer::workingSigma(a.sampler->chain(c)) !=
                TestPeer::workingSigma(b.sampler->chain(c)) ||
              std::memcmp(TestPeer::workingResponse(a.sampler->chain(c)),
                          TestPeer::workingResponse(b.sampler->chain(c)),
                          n * sizeof(double)) != 0)
            same = false;
        }
        SamplerStateData stateA, stateB;
        a.sampler->getState(stateA);
        b.sampler->getState(stateB);
        if (!samplerStatesAgree(stateA, stateB)) same = false;
        if (!sameBits(sweeps(*a.sampler), sweeps(*b.sampler))) same = false;
        check(same, variant.name);
        ++numKept;
      }
    }
  }
  check(numKept == 30, "every keep arm ran");

  // enough to read: two rows in at two values
  {
    Built a = build(variants[0], y.data());
    a.sampler->setWeights(two.data());
    double lo = 0.0, hi = 0.0;
    check(a.sampler->setResponse(yNew.data(), true) ==
            ResponseUpdateResult::accepted,
          "two rows in at two values re-derive");
    a.sampler->getAnchor(lo, hi);
    check(lo == std::min(yNew[7], yNew[9]) && hi == std::max(yNew[7], yNew[9]),
          "onto the range of the rows in");
    check(a.sampler->setOffset(offsetNew.data(), true) ==
            ResponseUpdateResult::accepted,
          "and through setOffset");
    a.sampler->getAnchor(lo, hi);
    double d7 = yNew[7] - offsetNew[7], d9 = yNew[9] - offsetNew[9];
    check(lo == std::min(d7, d9) && hi == std::max(d7, d9),
          "onto the range of the rows in, less the offset");
  }
  // every row in at a constant response: the window, and no keep
  {
    std::vector<double> constant(n, 3.0), positive(n);
    for (double& w : positive) w = 0.25 + unif();
    Built a = build(variants[0], y.data());
    a.sampler->setWeights(positive.data());
    double lo = 0.0, hi = 0.0;
    check(a.sampler->setResponse(constant.data(), true) ==
            ResponseUpdateResult::accepted,
          "a constant response with every row in is accepted");
    a.sampler->getAnchor(lo, hi);
    check(lo == 3.0 && hi == 3.0 && a.sampler->fitScale() == 1.0,
          "and takes the window of width one about its value");
  }
  // without updateScale nothing is asked, so nothing is kept
  {
    Built a = build(variants[0], y.data());
    a.sampler->setWeights(one.data());
    check(a.sampler->setResponse(yNew.data(), false) ==
              ResponseUpdateResult::accepted &&
            a.sampler->setOffset(offsetNew.data(), false) ==
              ResponseUpdateResult::accepted,
          "a swap that does not ask for the scale reports no keep");
  }
  // a count sampler under a mask keeping rows of one count
  {
    std::vector<double> counts(n), mask(n, 0.0), exposure(n);
    for (size_t i = 0; i < n; ++i) {
      counts[i] = std::floor(4.0 * unif());
      exposure[i] = 0.5 * unif();
    }
    counts[7] = counts[9] = 2.0;
    mask[7] = mask[9] = 1.0;
    SamplerOptions options;
    options.numTrees = 10;
    options.numChains = numChains;
    options.shape = 3.0;
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 9600);
    ConstantLeafSampler sampler(x.data(), counts.data(), n, p, nullptr,
                                nullptr, ResponseFamily::nbinom, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    double lo = 0.0, hi = 0.0, loAfter = 0.0, hiAfter = 0.0;
    sampler.getAnchor(lo, hi);
    check(sampler.setActiveRows(mask.data()) &&
            sampler.setOffset(exposure.data(), true) ==
              ResponseUpdateResult::scaleKept,
          "a count sampler keeps its center under a mask of one count");
    sampler.getAnchor(loAfter, hiAfter);
    double chainLo = 0.0, chainHi = 0.0;
    sampler.chain(1).getScale(chainLo, chainHi);
    check(lo == loAfter && hi == hiAfter && chainLo == lo,
          "and its center is where it was");
    counts[9] = 5.0;
    check(sampler.setResponse(counts.data(), true) ==
            ResponseUpdateResult::accepted,
          "and re-derives once the kept rows hold two counts");
    sampler.getAnchor(loAfter, hiAfter);
    check(loAfter != lo, "moving the center");
    destroyDrawRngs(rngs);
  }
  // an aft sampler after sweeps, under a mask keeping two rows at one
  // observed log-time, one of them censored. Its latent has been drawn above
  // that time by then, and the read is of the observed time
  {
    std::vector<double> logTime(y), status(n, 1.0), mask(n, 0.0);
    logTime[9] = logTime[7];
    status[9] = 0.0;
    mask[7] = mask[9] = 1.0;
    offsetNew[9] = offsetNew[7];
    SamplerOptions options;
    options.numTrees = 10;
    options.numChains = numChains;
    options.survivalStatus = status.data();
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 9700);
    ConstantLeafSampler sampler(x.data(), logTime.data(), n, p, nullptr,
                                nullptr, ResponseFamily::aft, 1.0, 3.0,
                                0.37804942330213542, options, rngs.data());
    Results results;
    sampler.run(5, 0, results);
    check(sampler.latents(0)[9] > logTime[9],
          "a censored row's latent leaves its censoring time");
    double lo = 0.0, hi = 0.0, loAfter = 0.0, hiAfter = 0.0;
    sampler.getAnchor(lo, hi);
    check(sampler.setActiveRows(mask.data()) &&
            sampler.setOffset(offsetNew.data(), true) ==
              ResponseUpdateResult::scaleKept,
          "an aft sampler keeps its scale under a mask of one observed time");
    sampler.getAnchor(loAfter, hiAfter);
    double chainLo = 0.0, chainHi = 0.0;
    sampler.chain(1).getScale(chainLo, chainHi);
    check(lo == loAfter && hi == hiAfter && chainLo == lo && chainHi == hi,
          "and its range is where it was");
    destroyDrawRngs(rngs);
  }
  printf("ok: a re-derivation with too little to read keeps the scale\n");
}

// rederiveScale after setWeights or setActiveRows. It leaves the sampler,
// to the bit, where setOffset at updateScale true with the offset in force
// leaves a twin given the same install: the transform, the working response,
// the anchor, the state with its kept draws and generators, and the 20 sweeps
// that follow. The transform is the literal over the rows in after the
// install, under weights, under a mask and under both, on samplers whose
// range in force was read from other rows. A latent moves at the install,
// for a row it brings in, and never at the re-derivation. With too little to
// read the answer is scaleKept and the sampler is the one given the install
// alone; every keep starts from a range that is neither every row's nor the
// rows in's, so a keep that re-derived from either fails. A family with no
// units answers accepted and is the install alone.
static void testRederiveScale() {
  std::uint64_t state = 20261011u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 90, p = 2, numChains = 2, numSweeps = 20;
  const size_t four[] = {11, 20, 26, 47};
  std::vector<double> x(n * p), y(n), offset(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    y[i] = 3.0 * x[i] - 2.0 * x[i + n] + 0.3 * unif();
    offset[i] = 0.5 * unif() - x[i];
  }
  // rows 0 to 7 hold the extremes in pairs, so each set of rows out below
  // leaves a range of its own
  const double extremes[] = {40.0, -40.0, 20.0, -20.0, 10.0, -10.0, 8.0, -8.0};
  for (size_t i = 0; i < 8; ++i) y[i] = extremes[i];
  // the four rows hold one value of the response less the offset, as rows 60
  // and 61 do; quarters, so the difference is exact
  const double quarters[] = {1.25, 2.5, 0.75, 3.0};
  for (size_t k = 0; k < 4; ++k) {
    y[four[k]] = quarters[k];
    offset[four[k]] = quarters[k] - 0.5;
  }
  y[61] = y[60];
  offset[61] = offset[60];

  // prev leaves rows 0, 1 and 30 to 44 out; next rows 0 to 3 and 50 to 59,
  // bringing 30 to 44 in; the masks are 0 and 1 on those supports
  auto vectorOut = [&](std::initializer_list<std::pair<size_t, size_t>> out,
                       bool fractional) {
    std::vector<double> v(n);
    for (double& w : v) w = fractional ? 0.25 + unif() : 1.0;
    for (const auto& range : out)
      for (size_t i = range.first; i < range.second; ++i) v[i] = 0.0;
    return v;
  };
  auto vectorIn = [&](std::initializer_list<size_t> in, double value) {
    std::vector<double> v(n, 0.0);
    for (size_t i : in) v[i] = value;
    return v;
  };
  std::vector<double> prev = vectorOut({{0, 2}, {30, 45}}, true),
                      next = vectorOut({{0, 4}, {50, 60}}, true),
                      positive = vectorOut({}, true),
                      maskNext = vectorOut({{2, 4}, {50, 60}}, false),
                      maskBoth = vectorOut({{4, 6}}, false);
  const std::vector<double> keepWeights[] = {
    vectorIn({}, 0.0), vectorIn({7}, 0.6), vectorIn({11, 20, 26, 47}, 0.4)};
  const std::vector<double> keepMasks[] = {
    vectorIn({}, 0.0), vectorIn({7}, 1.0), vectorIn({11, 20, 26, 47}, 1.0)};
  // the range of response less offset over the rows weights and mask keep
  auto literal = [&](const std::vector<double>& response, const double* offs,
                     const double* weights, const double* mask) {
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (size_t i = 0; i < n; ++i) {
      if ((weights != nullptr && weights[i] == 0.0) ||
          (mask != nullptr && mask[i] == 0.0))
        continue;
      double value = offs != nullptr ? response[i] - offs[i] : response[i];
      lo = std::min(lo, value);
      hi = std::max(hi, value);
    }
    return std::make_pair(lo, hi);
  };
  auto anchorOf = [](ConstantLeafSampler& sampler) {
    double lo = 0.0, hi = 0.0;
    sampler.getAnchor(lo, hi);
    return std::make_pair(lo, hi);
  };

  struct Variant {
    const char* name;
    size_t numVarianceTrees;
    bool keepTrees, namedSd;
    double residualDf;  // NaN for gaussian errors
  };
  const double gaussianErrors = std::numeric_limits<double>::quiet_NaN();
  const Variant variants[] = {
    {"plain", 0, false, false, gaussianErrors},
    {"variance forest", 5, false, false, gaussianErrors},
    {"kept draws", 0, true, false, gaussianErrors},
    {"named sd", 0, false, true, gaussianErrors},
    {"Student-t", 0, false, false, 5.0}};
  struct Built {
    std::unique_ptr<ConstantLeafSampler> sampler;
    std::vector<ext_rng*> rngs;
    Built() = default;
    Built(Built&&) = default;
    ~Built() {
      sampler.reset();
      destroyDrawRngs(rngs);
    }
  };
  // burned in and holding recorded draws, created under prev: its range is
  // that of prev's rows in
  auto build = [&](const Variant& variant, const double* offs) {
    SamplerOptions options;
    options.numTrees = 15;
    options.numChains = numChains;
    options.numVarianceTrees = variant.numVarianceTrees;
    options.keepTrees = variant.keepTrees;
    options.residualDf = variant.residualDf;
    Built built;
    built.rngs = makeDrawRngs(numChains, 9800);
    built.sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, prev.data(), offs, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, built.rngs.data());
    if (variant.keepTrees) built.sampler->setTreeStorage(true, 4);
    if (variant.namedSd) built.sampler->setForestNamedSd(0, 0.7);
    std::vector<double> sigma(4 * numChains), fits(n * 4 * numChains);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();
    built.sampler->run(5, 4, results);
    return built;
  };
  // burned in, every row in
  auto buildFamily = [&](ResponseFamily family, const double* response,
                         const double* offs, const double* status) {
    SamplerOptions options;
    options.numTrees = 10;
    options.numChains = numChains;
    if (family == ResponseFamily::nbinom) options.shape = 3.0;
    options.survivalStatus = status;
    Built built;
    built.rngs = makeDrawRngs(numChains, 9900);
    built.sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), response, n, p, nullptr, offs, family, 1.0, 3.0,
      0.37804942330213542, options, built.rngs.data());
    Results results;
    built.sampler->run(5, 0, results);
    return built;
  };
  auto sweeps = [&](ConstantLeafSampler& sampler) {
    std::vector<double> out(numSweeps * numChains * (1 + n));
    Results results;
    results.sigma = out.data();
    results.trainingFits = out.data() + numSweeps * numChains;
    sampler.run(0, numSweeps, results);
    return out;
  };
  // one sampler now: the anchor, each chain's transform, calibration, sigma
  // and working response, and the state
  auto sameNow = [&](ConstantLeafSampler& a, ConstantLeafSampler& b) {
    bool same = anchorOf(a) == anchorOf(b);
    for (size_t c = 0; c < numChains; ++c) {
      double loA = 0.0, hiA = 0.0, loB = 0.0, hiB = 0.0;
      a.chain(c).getScale(loA, hiA);
      b.chain(c).getScale(loB, hiB);
      ForestCalibration ca = a.forestCalibration(c, 0);
      ForestCalibration cb = b.forestCalibration(c, 0);
      if (loA != loB || hiA != hiB || ca.k != cb.k ||
          ca.priorScale != cb.priorScale ||
          TestPeer::workingSigma(a.chain(c)) !=
            TestPeer::workingSigma(b.chain(c)) ||
          std::memcmp(TestPeer::workingResponse(a.chain(c)),
                      TestPeer::workingResponse(b.chain(c)),
                      n * sizeof(double)) != 0)
        same = false;
    }
    SamplerStateData stateA, stateB;
    a.getState(stateA);
    b.getState(stateB);
    return same && samplerStatesAgree(stateA, stateB);
  };
  auto latentsOf = [&](ConstantLeafSampler& sampler) {
    std::vector<double> out;
    for (size_t c = 0; c < numChains; ++c)
      out.insert(out.end(), sampler.latents(c), sampler.latents(c) + n);
    return out;
  };
  const ResponseUpdateResult accepted = ResponseUpdateResult::accepted,
                             scaleKept = ResponseUpdateResult::scaleKept;
  char what[160];
  auto label = [&](const char* name, const char* text) {
    std::snprintf(what, sizeof what, "rederiveScale, %s: %s", name, text);
    return what;
  };

  const std::pair<double, double> everyRow =
    literal(y, offset.data(), nullptr, nullptr);
  size_t numTwins = 0, numKept = 0;
  for (const Variant& variant : variants) {
    bool studentT = !std::isnan(variant.residualDf);
    // the twins: by weights, which bring rows 30 to 44 in, and by a mask
    for (bool byWeights : {true, false}) {
      Built a = build(variant, offset.data()),
            b = build(variant, offset.data());
      std::pair<double, double> before = anchorOf(*a.sampler);
      check(before == literal(y, offset.data(), prev.data(), nullptr) &&
              before != everyRow,
            label(variant.name, "created on the range of its rows in"));
      std::vector<double> latentsBefore, latentsInstalled;
      if (studentT) latentsBefore = latentsOf(*a.sampler);
      for (Built* built : {&a, &b}) {
        if (byWeights) built->sampler->setWeights(next.data());
        else built->sampler->setActiveRows(maskNext.data());
      }
      if (studentT) latentsInstalled = latentsOf(*a.sampler);
      check(a.sampler->rederiveScale() == accepted &&
              b.sampler->setOffset(offset.data(), true) == accepted,
            label(variant.name, "rows in at two values re-derive"));
      std::pair<double, double> rowsIn =
        byWeights ? literal(y, offset.data(), next.data(), nullptr)
                  : literal(y, offset.data(), prev.data(), maskNext.data());
      check(anchorOf(*a.sampler) == rowsIn && rowsIn != before,
            label(variant.name, "onto the range of the rows now in"));
      if (studentT)
        check(latentsInstalled == latentsBefore &&
                latentsInstalled == latentsOf(*a.sampler),
              label(variant.name, "no latent moves at the install or the "
                                  "re-derivation"));
      check(sameNow(*a.sampler, *b.sampler) &&
              sameBits(sweeps(*a.sampler), sweeps(*b.sampler)),
            label(variant.name, "the offset entry's twin, to the bit"));
      ++numTwins;
      if (!byWeights) continue;
      // weights and a mask together: the rows both keep
      check(a.sampler->setActiveRows(maskBoth.data()) &&
              a.sampler->rederiveScale() == accepted &&
              anchorOf(*a.sampler) ==
                literal(y, offset.data(), next.data(), maskBoth.data()),
            label(variant.name, "weights and a mask: the rows both keep"));
    }
    // the keep: none in, one in, four in at one value, by weights and by a
    // mask over prev's weights
    for (size_t k = 0; k < 3; ++k) {
      for (bool byWeights : {true, false}) {
        Built a = build(variant, offset.data()),
              b = build(variant, offset.data());
        std::pair<double, double> before = anchorOf(*a.sampler);
        for (Built* built : {&a, &b}) {
          if (byWeights) built->sampler->setWeights(keepWeights[k].data());
          else built->sampler->setActiveRows(keepMasks[k].data());
        }
        check(a.sampler->rederiveScale() == scaleKept &&
                anchorOf(*a.sampler) == before &&
                sameNow(*a.sampler, *b.sampler) &&
                sameBits(sweeps(*a.sampler), sweeps(*b.sampler)),
              label(variant.name, "a keep is the install alone, to the bit"));
        ++numKept;
        // rows back in: read again
        if (byWeights) a.sampler->setWeights(next.data());
        else a.sampler->setActiveRows(maskNext.data());
        check(a.sampler->rederiveScale() == accepted &&
                anchorOf(*a.sampler) ==
                  (byWeights
                     ? literal(y, offset.data(), next.data(), nullptr)
                     : literal(y, offset.data(), prev.data(), maskNext.data())),
              label(variant.name, "rows back in re-derive"));
      }
    }
  }
  check(numTwins == 10 && numKept == 30, "rederiveScale: every arm ran");

  // every row in: every row's range
  {
    Built a = build(variants[0], offset.data());
    a.sampler->setWeights(positive.data());
    check(a.sampler->rederiveScale() == accepted &&
            anchorOf(*a.sampler) == everyRow,
          "rederiveScale: every row in gives every row's range");
  }
  // a constant response with every row in, and no offset: the window
  {
    std::vector<double> constant(n, 3.0);
    Built a = build(variants[0], nullptr);
    a.sampler->setResponse(constant.data(), false);
    a.sampler->setWeights(positive.data());
    check(a.sampler->rederiveScale() == accepted &&
            anchorOf(*a.sampler) == std::make_pair(3.0, 3.0) &&
            a.sampler->fitScale() == 1.0,
          "rederiveScale: a constant response takes the window, accepted");
  }

  // A latent family under masks: maskA leaves rows 0 to 29 out and is
  // re-derived under, so the range in force is its rows'; maskB brings rows
  // 6 to 29 in; the keep mask holds two rows at one value. derive is the
  // literal under a mask. No latent moves at an install.
  std::vector<double> maskA = vectorOut({{0, 30}}, false),
                      maskB = vectorOut({{0, 6}}, false);
  auto maskedFamily = [&](const char* name, ResponseFamily family,
                          const std::vector<double>& response,
                          const std::vector<double>& offs,
                          const double* status,
                          const std::vector<double>& keepMask,
                          std::pair<double, double> (*derive)(
                            const std::vector<double>&,
                            const std::vector<double>&, const double*)) {
    Results none;
    auto underMaskA = [&]() {
      Built built = buildFamily(family, response.data(), offs.data(), status);
      check(built.sampler->setActiveRows(maskA.data()) &&
              built.sampler->rederiveScale() == accepted &&
              anchorOf(*built.sampler) == derive(response, offs, maskA.data()),
            label(name, "re-derived under its first mask"));
      built.sampler->run(3, 0, none);
      return built;
    };
    Built a = underMaskA(), b = underMaskA();
    std::pair<double, double> before = anchorOf(*a.sampler);
    std::vector<double> latentsBefore = latentsOf(*a.sampler);
    check(a.sampler->setActiveRows(maskB.data()) &&
            b.sampler->setActiveRows(maskB.data()),
          label(name, "the second mask installs"));
    std::vector<double> latentsInstalled = latentsOf(*a.sampler);
    check(a.sampler->rederiveScale() == accepted &&
            b.sampler->setOffset(offs.data(), true) == accepted &&
            anchorOf(*a.sampler) == derive(response, offs, maskB.data()) &&
            anchorOf(*a.sampler) != before,
          label(name, "rows back in re-derive over the rows in"));
    check(latentsInstalled == latentsBefore &&
            latentsInstalled == latentsOf(*a.sampler),
          label(name, "no latent moves at the install or the re-derivation"));
    check(sameNow(*a.sampler, *b.sampler) &&
            sameBits(sweeps(*a.sampler), sweeps(*b.sampler)),
          label(name, "the offset entry's twin, to the bit"));
    Built c = underMaskA(), d = underMaskA();
    before = anchorOf(*c.sampler);
    check(c.sampler->setActiveRows(keepMask.data()) &&
            d.sampler->setActiveRows(keepMask.data()) &&
            c.sampler->rederiveScale() == scaleKept &&
            anchorOf(*c.sampler) == before &&
            before != derive(response, offs, nullptr) &&
            sameNow(*c.sampler, *d.sampler) &&
            sweeps(*c.sampler) == sweeps(*d.sampler),
          label(name, "a keep is the install alone, to the bit"));
  };
  {
    std::vector<double> counts(n), exposure(n);
    for (size_t i = 0; i < n; ++i) {
      counts[i] = std::floor(4.0 * unif());
      exposure[i] = 0.5 * unif();
    }
    for (size_t i = 0; i < 30; ++i) counts[i] += 6.0;  // the rows out differ
    counts[41] = counts[40];
    maskedFamily(
      "count", ResponseFamily::nbinom, counts, exposure, nullptr,
      vectorIn({40, 41}, 1.0),
      [](const std::vector<double>& response, const std::vector<double>& offs,
         const double* mask) {
        double c = NBResponse::computeShift(response.data(), offs.data(),
                                            response.size(), mask);
        return std::make_pair(c, c + 1.0);
      });
  }
  {
    // rows 12 to 14 and 60 are censored; 60 and 61 hold one observed time
    std::vector<double> status(n, 1.0);
    status[12] = status[13] = status[14] = status[60] = 0.0;
    maskedFamily(
      "survival", ResponseFamily::aft, y, offset, status.data(),
      vectorIn({60, 61}, 1.0),
      [](const std::vector<double>& response, const std::vector<double>& offs,
         const double* mask) {
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        for (size_t i = 0; i < response.size(); ++i) {
          if (mask != nullptr && mask[i] == 0.0) continue;
          lo = std::min(lo, response[i] - offs[i]);
          hi = std::max(hi, response[i] - offs[i]);
        }
        return std::make_pair(lo, hi);
      });
  }
  // a probit sampler has nothing to read: accepted, and the install alone,
  // which is also what the offset entry leaves
  {
    std::vector<double> binary(n);
    for (size_t i = 0; i < n; ++i) binary[i] = x[i] > 0.5 ? 1.0 : 0.0;
    Results none;
    std::vector<Built> built;
    for (size_t i = 0; i < 3; ++i) {
      built.push_back(buildFamily(ResponseFamily::probit, binary.data(),
                                  offset.data(), nullptr));
      Built& one = built.back();
      check(one.sampler->setActiveRows(maskA.data()), "probit mask");
      one.sampler->run(3, 0, none);
      check(one.sampler->setActiveRows(maskB.data()), "probit mask");
    }
    check(built[0].sampler->rederiveScale() == accepted &&
            built[2].sampler->setOffset(offset.data(), true) == accepted &&
            sameNow(*built[0].sampler, *built[1].sampler) &&
            sameNow(*built[0].sampler, *built[2].sampler),
          "rederiveScale: a probit sampler is the install alone, to the bit");
    std::vector<double> ahead = sweeps(*built[0].sampler);
    check(ahead == sweeps(*built[1].sampler) &&
            ahead == sweeps(*built[2].sampler),
          "rederiveScale: and draws what the install alone draws");
  }
  printf("ok: a re-derivation after setWeights or setActiveRows\n");
}

/// The leaf prior's named sd inside the engine. A fixed sd is the k that
/// states it against the data's scale, and a prior on the sd is the chi
/// prior on k at that scale, so each is checked against the reader's own
/// quotient to the bit and against the k-spelled twin draw for draw. Then
/// the invariant after every call that moves the response transform, a drawn
/// k standing through each; setModel across a change of sd and of spelling;
/// and the writer under a drawn k.
static void testNamedSd() {
  std::uint64_t state = 20261010u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 200, p = 2, numTrees = 20, numChains = 2;
  const double sd = 0.7;
  std::vector<double> x(n * p), y(n), wide(n), offset(n), other(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    y[i] = 3.0 * std::sin(3.0 * x[i]) + x[i + n] + 0.3 * (unif() - 0.5);
    wide[i] = 3.0 * y[i] + 1.0;
    offset[i] = 2.0 * x[i + n] + 0.5;
    other[i] = 5.0 * x[i] * x[i + n] - 2.0 + 0.2 * (unif() - 0.5);
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();

  std::vector<ext_rng*> owned;
  auto make = [&](double namedSd, bool drawn, double k, double chiScale,
                  std::uint32_t seed) {
    SamplerOptions options;
    options.numTrees = numTrees;
    options.numChains = numChains;
    options.namedSd = namedSd;
    options.updateK = drawn;
    options.k = k;
    options.kHyperprior.degreesOfFreedom = 3.0;
    options.kHyperprior.scale = chiScale;
    ext_rng* rngs[numChains];
    for (size_t c = 0; c < numChains; ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], seed + static_cast<std::uint32_t>(c));
      owned.push_back(rngs[c]);
    }
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, rngs);
  };
  auto draws = [&](ConstantLeafSampler& sampler, size_t numSamples) {
    std::vector<double> fits(n * numSamples * numChains);
    Results results;
    results.trainingFits = fits.data();
    sampler.run(0, numSamples, results);
    return fits;
  };
  // the invariant: what the forest holds is the named sd's statement against
  // the scale the reader reports, to the bit, on every chain
  auto holds = [&](const ConstantLeafSampler& sampler, double namedSd,
                   bool drawn) {
    bool all = true;
    for (size_t c = 0; c < numChains; ++c) {
      ForestCalibration cal = sampler.forestCalibration(c, 0);
      double translated = cal.priorScale / namedSd;
      all = all && cal.namedSd == namedSd &&
            (drawn ? cal.kPriorScale == translated && cal.kHasHyperprior
                   : cal.k == translated && std::isnan(cal.kPriorScale));
    }
    return all;
  };

  // creation
  auto plain = make(nan, false, 2.0, 2.0, 100);
  auto fixedSd = make(sd, false, 2.0, 2.0, 100);
  auto drawnSd = make(sd, true, 2.0, 2.0, 100);
  double kScale = plain->forestCalibration(0, 0).priorScale;
  check(fixedSd->chain(0).leaf().scale == plain->chain(0).leaf().scale &&
          drawnSd->chain(1).leaf().scale == plain->chain(1).leaf().scale &&
          fixedSd->forestCalibration(0, 0).priorScale == kScale &&
          drawnSd->forestCalibration(0, 0).priorScale == kScale,
        "named sd: the leaf scale and the reported scale are the k-named "
        "sampler's");
  check(holds(*fixedSd, sd, false) && fixedSd->k(0) == kScale / sd,
        "named sd: a fixed sd is created as k = scale / sd, to the bit");
  check(holds(*drawnSd, sd, true) && drawnSd->k(0) == kScale / sd &&
          drawnSd->k(1) == kScale / sd,
        "named sd: a drawn sd's chi scale and starting k are scale / sd");

  // the k-spelled twin, draw for draw
  {
    auto twin = make(nan, false, kScale / sd, 2.0, 100);
    check(draws(*fixedSd, 1000) == draws(*twin, 1000),
          "named sd: a fixed sd draws what k = scale / sd draws, bit for bit");
    auto drawnTwin = make(nan, true, kScale / sd, kScale / sd, 100);
    check(draws(*drawnSd, 1000) == draws(*drawnTwin, 1000) &&
            drawnSd->k(0) == drawnTwin->k(0) &&
            drawnSd->k(1) == drawnTwin->k(1),
          "named sd: a drawn sd draws what k ~ chi(df, scale / sd) started "
          "there draws, bit for bit");
    check(drawnSd->k(0) != kScale / sd && drawnSd->k(0) != drawnSd->k(1),
          "named sd: the drawn k has left its start on each chain");
  }

  // every call that moves the response transform restates a fixed k and a
  // chi scale, and leaves a drawn k; one that does not move it writes nothing
  auto moves = [&](const char* what, auto&& mutate, bool expectMove) {
    for (int drawn = 0; drawn < 2; ++drawn) {
      auto sampler = make(sd, drawn != 0, 2.0, 2.0, 200);
      draws(*sampler, 20);
      ForestCalibration before[numChains];
      for (size_t c = 0; c < numChains; ++c)
        before[c] = sampler->forestCalibration(c, 0);
      mutate(*sampler);
      bool moved = true, lagged = true, untouched = true;
      for (size_t c = 0; c < numChains; ++c) {
        ForestCalibration after = sampler->forestCalibration(c, 0);
        moved = moved && after.priorScale != before[c].priorScale;
        untouched = untouched && after.priorScale == before[c].priorScale &&
                    after.k == before[c].k &&
                    (drawn == 0 || after.kPriorScale == before[c].kPriorScale);
        lagged = lagged && (drawn == 0 || after.k == before[c].k);
      }
      std::string label = std::string("named sd: ") + what +
                          (drawn ? ", drawn" : ", fixed");
      if (expectMove) {
        check(moved, (label + ": the data's scale moved").c_str());
        check(holds(*sampler, sd, drawn != 0),
              (label + ": the sd is restated against the new scale").c_str());
        check(lagged, (label + ": a drawn k is the value before").c_str());
      } else {
        check(untouched, (label + ": nothing is written").c_str());
      }
    }
  };
  moves("setResponse at updateScale",
        [&](ConstantLeafSampler& s) { s.setResponse(wide.data(), true); },
        true);
  moves("setOffset at updateScale",
        [&](ConstantLeafSampler& s) { s.setOffset(offset.data(), true); },
        true);
  moves("setData",
        [&](ConstantLeafSampler& s) {
          check(s.setData(x.data(), other.data(), n, nullptr, nullptr, nullptr,
                          0),
                "named sd: the replacement data installs");
        },
        true);
  moves("setResponse without updateScale",
        [&](ConstantLeafSampler& s) { s.setResponse(wide.data(), false); },
        false);
  moves("setOffset without updateScale",
        [&](ConstantLeafSampler& s) { s.setOffset(offset.data(), false); },
        false);
  moves("setAnchor",
        [&](ConstantLeafSampler& s) {
          double min, max;
          s.getAnchor(min, max);
          s.setAnchor(min - 1.0, max + 2.0);
          check(s.forestCalibration(1, 0).responseScale ==
                  (max + 2.0) - (min - 1.0),
                "named sd: setAnchor: the scale is the stated range's");
        },
        true);

  // setModel: a drawn k stands across a change of named sd and of spelling,
  // so the spread in force is kept; a fixed k is the model's or its sd's
  {
    auto sampler = make(sd, true, 2.0, 2.0, 400);
    draws(*sampler, 20);
    double k0 = sampler->k(0), k1 = sampler->k(1);
    ModelParameters model;
    model.updateK = true;
    model.kHyperprior.degreesOfFreedom = 3.0;
    model.kHyperprior.scale = 2.0;
    model.sigmaEstimate = 1.0;
    model.sigmaRawScale = 0.37804942330213542;
    model.namedSd = 2.0 * sd;
    sampler->setModel(model);
    check(sampler->k(0) == k0 && sampler->k(1) == k1 &&
            holds(*sampler, 2.0 * sd, true),
          "named sd: setModel into another sd keeps a drawn k and restates "
          "the chi scale");
    model.namedSd = nan;
    model.kHyperprior.scale = 4.0;
    sampler->setModel(model);
    ForestCalibration cal = sampler->forestCalibration(0, 0);
    check(sampler->k(0) == k0 && sampler->k(1) == k1 &&
            std::isnan(cal.namedSd) && cal.kPriorScale == 4.0,
          "named sd: setModel into a k-named prior keeps a drawn k and takes "
          "the model's chi scale");
    model.namedSd = sd;
    model.kHyperprior.scale = 2.0;
    sampler->setModel(model);
    check(sampler->k(0) == k0 && sampler->k(1) == k1 &&
            holds(*sampler, sd, true),
          "named sd: setModel back into an sd keeps a drawn k");
    model.updateK = false;
    model.k = 2.0;
    sampler->setModel(model);
    check(holds(*sampler, sd, false),
          "named sd: setModel into a fixed sd is k = scale / sd");
    model.namedSd = nan;
    model.k = 3.0;
    sampler->setModel(model);
    check(sampler->k(0) == 3.0 && sampler->k(1) == 3.0 &&
            std::isnan(sampler->forestCalibration(0, 0).namedSd),
          "named sd: setModel into a fixed k is the model's k");
  }

  // the writer under a drawn k: the chi scale moves, k does not
  {
    auto sampler = make(sd, true, 2.0, 2.0, 500);
    draws(*sampler, 20);
    double k0 = sampler->k(0), k1 = sampler->k(1);
    check(sampler->setForestNamedSd(0, 1.3) && sampler->k(0) == k0 &&
            sampler->k(1) == k1 && holds(*sampler, 1.3, true),
          "named sd: the writer restates a chi scale and leaves a drawn k");
    ForestCalibration before = sampler->forestCalibration(0, 0);
    check(sampler->setForestNamedSd(0, 1.3) &&
            sampler->forestCalibration(0, 0).kPriorScale ==
              before.kPriorScale &&
            sampler->k(0) == k0,
          "named sd: an equal write under a drawn k moves no bit");
  }

  for (ext_rng* rng : owned) ext_rng_destroy(rng);
  printf("ok: named leaf-prior sd (scale %.4f, k %.4f)\n", kScale, kScale / sd);
}

/// The two multi-forest leaf-prior writers. The oracle is the twin: a sampler
/// built with P that writes P' before running is bitwise the sampler built
/// with P', on both writers and both map channels. Then the anchor override,
/// equal-write inertness, and each refusal.
static void testForestMapWriters() {
  std::uint64_t state = 20260929u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 160, p = 3, K = 3, numSamples = 4;
  std::vector<double> x(n * p), y(n), y2(n), basis(2 * n);
  std::vector<int> labels(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    double zi = unif() < 0.5 ? 1.0 : 0.0;
    basis[2 * i] = 1.0 - zi;
    basis[2 * i + 1] = zi;
    y[i] = 5.0 * x[i] + zi * (1.0 + x[i + n]) + 0.3 * (unif() - 0.5);
    y2[i] = y[i] + 4.0 * x[i + 2 * n] * x[i + 2 * n];
    labels[i] = static_cast<int>(3.0 * unif());
  }
  std::vector<int> counts;
  std::vector<double> trials;
  oneHotCounts(labels, K, counts, trials);

  SamplerOptions options;
  options.numChains = 2;
  std::vector<ext_rng*> rngs;
  auto seeded = [&]() {
    ext_rng* const* first = nullptr;
    for (std::uint32_t c = 0; c < 2; ++c) {
      ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, 9300 + c);
      rngs.push_back(rng);
    }
    first = rngs.data() + rngs.size() - 2;
    return first;
  };
  rngs.reserve(64);
  // each forest's sd in the response's units, not a number where it states
  // none: forest 0 has no basis and forest 1 a two-level block
  auto amplitudeSpec = [&](double sd0, double sd1, double anchor) {
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 20;
    spec.forests[0].sd = sd0;
    spec.forests[1].forest.numTrees = 10;
    spec.forests[1].sd = sd1;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = basis.data();
    spec.forests[1].numBasisColumns = 2;
    spec.anchor = anchor;
    return spec;
  };
  using AmplitudeSampler = Sampler<ConstantGaussianLeaf>;
  auto amplitude = [&](double sd0, double sd1, const double* response,
                       double anchor) {
    return std::make_unique<AmplitudeSampler>(
      x.data(), response, n, p, nullptr, nullptr, 1.0, 3.0,
      0.37804942330213542, options, amplitudeSpec(sd0, sd1, anchor),
      seeded());
  };
  auto multinomial = [&](double k) {
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 12;
    spec.k = k;
    return std::make_unique<AmplitudeSampler>(x.data(), n, p, options, spec,
                                              seeded());
  };
  // every recorded channel the fixture reports, both chains
  auto draws = [&](AmplitudeSampler& sampler, size_t locations) {
    std::vector<double> out(numSamples * 2 * (1 + n * locations));
    Results results;
    results.sigma = out.data();
    results.trainingFits = out.data() + numSamples * 2;
    results.numReportedLocations = locations;
    sampler.run(3, numSamples, results);
    return out;
  };
  double nan = std::numeric_limits<double>::quiet_NaN();

  // both channels in one call and each alone, against the constructed twin;
  // not a number leaves the forest unwritten and its twin's unstated
  const double writes[][2] = {{1.7, 0.6}, {1.7, nan}, {nan, 0.6}};
  for (const auto& write : writes) {
    auto a = amplitude(nan, nan, y.data(), nan);
    auto b = amplitude(write[0], write[1], y.data(), nan);
    bool taken = true;
    for (size_t f = 0; f < 2; ++f)
      if (!std::isnan(write[f])) taken = taken && a->setForestMapSd(f, write[f]);
    check(taken, "map writers: both channels take a write");
    for (size_t f = 0; f < 2; ++f) {
      ForestCalibration ca = a->forestCalibration(1, f);
      ForestCalibration cb = b->forestCalibration(1, f);
      check(ca.priorScale == cb.priorScale &&
              TestPeer::mapEntry(a->chain(1), f).nodeScaleFactor ==
                TestPeer::mapEntry(b->chain(1), f).nodeScaleFactor &&
              std::memcmp(&ca.amplitudePriorScale, &cb.amplitudePriorScale,
                          sizeof(double)) == 0,
            "map writers: the written calibration is the constructed one");
    }
    check(draws(*a, 1) == draws(*b, 1),
          "map writers: a written twin draws bitwise as the constructed one");
  }
  {
    auto a = multinomial(2.0);
    auto b = multinomial(3.0);
    for (size_t f = 0; f < K; ++f)
      check(a->setForestFixedK(f, 3.0), "map writers: a category k is taken");
    check(draws(*a, K) == draws(*b, K),
          "map writers: a written k draws bitwise as the constructed one");
  }

  // equal writes are inert, and different ones are not
  {
    auto a = amplitude(nan, nan, y.data(), nan);
    auto b = amplitude(nan, nan, y.data(), nan);
    check(a->setForestMapSd(0, a->forestCalibration(0, 0).mapSd) &&
            a->setForestMapSd(1, a->forestCalibration(0, 1).mapSd),
          "map writers: an equal write is accepted");
    check(!std::isnan(a->forestCalibration(1, 0).namedSd) &&
            !std::isnan(a->forestCalibration(1, 1).namedSd) &&
            std::isnan(b->forestCalibration(1, 0).namedSd),
          "map writers: an equal write leaves the forest a stated one");
    check(draws(*a, 1) == draws(*b, 1), "map writers: an equal write is inert");
    check(a->setForestMapSd(1, 0.6) && draws(*a, 1) != draws(*b, 1),
          "map writers: a different write moves the draws");
    auto c = multinomial(2.0);
    auto d = multinomial(2.0);
    for (size_t f = 0; f < K; ++f) c->setForestFixedK(f, 2.0);
    check(draws(*c, K) == draws(*d, K), "map writers: an equal k is inert");
  }

  // the anchor override: the construction's own s reproduces it bitwise, and
  // over another response it replaces the s that response would give
  {
    auto a = amplitude(nan, nan, y.data(), nan);
    double s = a->forestCalibration(0, 0).mapAnchor;
    check(s > 0.0 && s == a->forestCalibration(1, 1).mapAnchor,
          "map writers: every chain and forest reports one anchor");
    auto b = amplitude(nan, nan, y.data(), s);
    check(draws(*a, 1) == draws(*b, 1),
          "map writers: the recorded anchor rebuilds bitwise");
    auto fresh = amplitude(nan, nan, y2.data(), nan);
    auto carried = amplitude(nan, nan, y2.data(), s);
    check(fresh->forestCalibration(0, 1).mapAnchor != s &&
            carried->forestCalibration(0, 1).mapAnchor == s,
          "map writers: an override replaces the response's own anchor");
    check(std::isnan(multinomial(2.0)->forestCalibration(0, 0).mapAnchor),
          "map writers: a forest off any map reports no anchor");
  }

  // each refusal writes nothing
  {
    auto a = amplitude(nan, nan, y.data(), nan);
    auto m = multinomial(2.0);
    std::vector<ext_rng*> single = {seeded()[0]};
    SamplerOptions singleOptions;
    ConstantLeafSampler plain(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, singleOptions,
                              single.data());
    check(!a->setForestFixedK(0, 3.0) && !a->setForestFixedK(1, 3.0) &&
            !m->setForestFixedK(K, 3.0),
          "map writers: a map forest and an absent forest refuse a k");
    check(!m->setForestMapSd(0, 0.5) && !plain.setForestMapSd(0, 0.5) &&
            !a->setForestMapSd(2, 0.5),
          "map writers: a forest off any map refuses an sd");
    check(a->forestCalibration(0, 1).k == 1.0 &&
            m->forestCalibration(0, 0).k == 2.0,
          "map writers: a refusal writes nothing");
  }

  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  printf("ok: multi-forest leaf-prior writers\n");
}

/// The defaults the calibration map holds, for a forest that states nothing:
/// at K = 2, 3 and 4 under each family, a forest with no basis, one with a
/// two-level block and one with a numeric column have the leaf scale, the
/// amplitude variance and the half-Cauchy median of the expressions written
/// out here with literals, to the bit, a forest with a basis one unit at every
/// K (dec-B291). The reader says none is stated and reports each default as
/// its multiple times the unit.
static void testForestMapStatements() {
  std::uint64_t state = 20261101u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 90, p = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), block(2 * n), dose(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    double zi = unif() < 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - zi;
    block[2 * i + 1] = zi;
    dose[i] = 0.25 + 3.0 * unif();
    y[i] = 12.0 + 7.0 * x[i] + 3.0 * zi * x[i + n] + unif();
    yBinary[i] = unif() < 0.4 ? 1.0 : 0.0;
  }
  // the dose's sample standard deviation, the scale of its column
  double doseMean = 0.0, doseSquares = 0.0;
  for (double v : dose) doseMean += v;
  doseMean /= static_cast<double>(n);
  for (double v : dose) doseSquares += (v - doseMean) * (v - doseMean);
  const double doseScale =
    std::sqrt(doseSquares / static_cast<double>(n - 1));
  auto ulps = [](double actual, double expected, double count) {
    return std::fabs(actual - expected) <=
           count * std::numeric_limits<double>::epsilon() * std::fabs(expected);
  };
  const size_t trees[4] = {12, 7, 5, 6};
  const ResponseFamily families[3] = {
    ResponseFamily::gaussian, ResponseFamily::probit, ResponseFamily::logistic};
  for (ResponseFamily family : families) {
    bool gaussian = family == ResponseFamily::gaussian;
    for (size_t K : {2u, 3u, 4u}) {
      AmplitudeSpec spec;
      spec.family = family;
      spec.forests.resize(K);
      // forest 2 multiplies the dose and the others with a basis the block
      for (size_t f = 0; f < K; ++f) {
        spec.forests[f].forest.numTrees = trees[f];
        if (f == 0) continue;
        bool numeric = f == 2;
        spec.forests[f].kind = numeric ? ForestKind::numeric : ForestKind::levels;
        spec.forests[f].basis = numeric ? dose.data() : block.data();
        spec.forests[f].numBasisColumns = numeric ? 1 : 2;
      }
      std::vector<ext_rng*> rngs = makeDrawRngs(1, 9500);
      SamplerOptions options;
      options.numChains = 1;
      {
        ConstantLeafSampler sampler(
          x.data(), gaussian ? y.data() : yBinary.data(), n, p, nullptr,
          nullptr, 1.0, 3.0, 0.37804942330213542, options, spec, rngs.data());
        // the anchor: the engine's own under gaussian, the link's literal
        // under a latent family
        double s = sampler.forestCalibration(0, 0).mapAnchor;
        if (family == ResponseFamily::probit)
          check(s == 1.0, "map statements: the probit anchor is 1");
        if (family == ResponseFamily::logistic)
          check(s == std::numbers::pi / std::sqrt(3.0),
                "map statements: the logistic anchor is pi / sqrt(3)");
        double unit = sampler.forestCalibration(0, 0).mapUnit;
        check(unit == (gaussian ? s * sampler.fitScale() : s),
              "map statements: the unit is the anchor in response units");

        // the options' leaf prior: node scale 0.5 at k 2, under every family
        ForestCalibration plain = sampler.forestCalibration(0, 0);
        double size = 0.25 / s;
        check(plain.amplitudeHeld && std::isnan(plain.amplitudePriorScale) &&
                plain.k == 2.0 && plain.share == 1.0 &&
                TestPeer::mapEntry(sampler.chain(0), 0).nodeScaleFactor ==
                  size,
              "map statements: a forest with no basis is held at the leaf "
              "prior's size, and reads the group's k");
        check(TestPeer::leafScale(sampler.chain(0), 0) ==
                size * s / (1.0 * 1.0) /
                  std::sqrt(static_cast<double>(trees[0])),
              "map statements: its leaf scale is the size over sqrt(m)");
        check(std::isnan(plain.namedSd) && plain.mapSd == size * unit,
              "map statements: its default reads as not stated, the size "
              "times the unit");

        for (size_t f = 1; f < K; ++f) {
          ForestCalibration multiplied = sampler.forestCalibration(0, f);
          const ForestMapEntry& entry = TestPeer::mapEntry(sampler.chain(0), f);
          bool numeric = f == 2;
          // a factor takes one unit, a number one unit for one sd of it
          double multiple = numeric ? 1.0 / multiplied.basisScale : 1.0;
          check(entry.nodeScaleFactor == multiple &&
                  multiplied.amplitudePriorVariance ==
                    (numeric ? 1.0 : 0.5) / (0.674 * 0.674) &&
                  std::isnan(multiplied.amplitudePriorScale) &&
                  (numeric ? ulps(multiplied.basisScale, doseScale, 4.0)
                           : std::isnan(multiplied.basisScale)),
                "map statements: a factor takes one unit under the variance "
                "1/2 over 0.674^2, a number one unit per sd of it under "
                "variance 1 over 0.674^2, whatever K");
          check(TestPeer::leafScale(sampler.chain(0), f) ==
                  multiple * s / std::sqrt(static_cast<double>(trees[f])),
                "map statements: its leaf scale is the expression's bits");
          check(std::isnan(multiplied.namedSd) &&
                  multiplied.mapSd == multiple * unit,
                "map statements: its default reads as not stated, one unit, "
                "or one unit per sd of the column");
        }
      }
      destroyDrawRngs(rngs);
    }
  }
  printf("ok: calibration map defaults, K = 2, 3 and 4 under each family\n");
}

/// A held coefficient goes by what the forest multiplies and never by where
/// it stands (dec-B354): three forests, one with no basis, a two-level block
/// and a drawn numeric column, in each of their six orders with the first two
/// held, hold 1 and (0, 1) before and after a run, and each held forest's sd
/// is its own leaf scale's, exactly: sd over the unit times the anchor, with
/// no divisor and no mixture. A held forest with no basis that states none
/// has the size the one forest of a single-forest chain has (dec-B290) under
/// gaussian and one unit under probit (dec-B293). The drawn numeric forest
/// keeps the base build's expression to the bit. A held block with no value,
/// and a kind that does not fit its basis, throw where the combiner is built;
/// a swap of a held block to another of its width, a state from a twin that
/// draws and a write to the forest with no basis each leave the hold.
static void testHeldCoefficients() {
  std::uint64_t state = 20261017u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 80, p = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), block(2 * n), other(2 * n),
    dose(n), three(3 * n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    double zi = unif() < 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - zi;
    block[2 * i + 1] = zi;
    double wi = unif() < 0.5 ? 1.0 : 0.0;
    other[2 * i] = 1.0 - wi;
    other[2 * i + 1] = wi;
    size_t level = i % 3;
    for (size_t j = 0; j < 3; ++j) three[3 * i + j] = j == level ? 1.0 : 0.0;
    dose[i] = 0.5 + 2.5 * unif();
    y[i] = 20.0 + 6.0 * x[i] + 3.0 * zi * x[i + n] + 0.4 * dose[i] +
           2.0 * (unif() - 0.5);
    yBinary[i] = unif() < 0.45 ? 1.0 : 0.0;
  }
  auto ulps = [](double actual, double expected, double count) {
    return std::fabs(actual - expected) <=
           count * std::numeric_limits<double>::epsilon() * std::fabs(expected);
  };
  const ForestKind kinds[3] = {ForestKind::none, ForestKind::levels,
                               ForestKind::numeric};
  const size_t widths[3] = {1, 2, 1};
  const size_t trees[3] = {9, 6, 5};
  // the held sds, in the response's units: unlike each other, the unit and 1
  const double heldSds[2] = {0.9, 0.45};
  SamplerOptions options;
  options.numChains = 1;

  // order[i] is the kind standing at position i; sds[kind] the statement
  auto build = [&](ResponseFamily family, const size_t* order,
                   const double* sds, bool holdLevels, unsigned seed) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(3);
    for (size_t f = 0; f < 3; ++f) {
      size_t kind = order[f];
      ForestSpec& forest = spec.forests[f];
      forest.forest.numTrees = trees[kind];
      forest.kind = kinds[kind];
      forest.basis = kind == 0 ? nullptr
                     : kind == 1 ? block.data()
                                 : dose.data();
      forest.numBasisColumns = widths[kind];
      forest.updateAmplitude = kind == 2 || (kind == 1 && !holdLevels);
      if (sds != nullptr && kind < 2) forest.sd = sds[kind];
    }
    std::vector<ext_rng*> rngs = makeDrawRngs(1, seed);
    auto sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), family == ResponseFamily::gaussian ? y.data() : yBinary.data(),
      n, p, nullptr, nullptr, 1.0, 3.0, 0.37804942330213542, options, spec,
      rngs.data());
    return std::make_pair(std::move(sampler), rngs);
  };
  auto blockOf = [&](ConstantLeafSampler& sampler, const size_t* order,
                     size_t kind) {
    std::vector<double> all(sampler.totalAmplitudes());
    sampler.amplitudes(0, all.data());
    size_t offset = 0;
    for (size_t f = 0; order[f] != kind; ++f) offset += widths[order[f]];
    return std::vector<double>(all.begin() + offset,
                               all.begin() + offset + widths[kind]);
  };
  auto positionOf = [](const size_t* order, size_t kind) {
    size_t f = 0;
    while (order[f] != kind) ++f;
    return f;
  };

  // (a) the six orders, held by kind at every position, and exact
  size_t orders[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                         {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  bool byKind = true, kept = true, exact = true, drawnBits = true;
  for (auto& order : orders) {
    auto built = build(ResponseFamily::gaussian, order, heldSds, true, 9700);
    ConstantLeafSampler& sampler = *built.first;
    bool start = blockOf(sampler, order, 0) == std::vector<double>{1.0} &&
                 blockOf(sampler, order, 1) == std::vector<double>{0.0, 1.0};
    Results results;
    sampler.run(0, 50, results);
    byKind = byKind && start;
    kept = kept && blockOf(sampler, order, 0) == std::vector<double>{1.0} &&
           blockOf(sampler, order, 1) == std::vector<double>{0.0, 1.0};
    ForestCalibration calibration = sampler.forestCalibration(0, 0);
    double s = calibration.mapAnchor, unit = calibration.mapUnit;
    for (size_t kind = 0; kind < 2; ++kind) {
      size_t f = positionOf(order, kind);
      exact = exact &&
              ulps(TestPeer::leafScale(sampler.chain(0), f),
                   heldSds[kind] / unit * s /
                     std::sqrt(static_cast<double>(trees[kind])),
                   4.0) &&
              sampler.forestCalibration(0, f).amplitudeHeld &&
              sampler.forestCalibration(0, f).kind == kinds[kind];
    }
    size_t g = positionOf(order, 2);
    drawnBits = drawnBits &&
                TestPeer::leafScale(sampler.chain(0), g) ==
                  1.0 / sampler.forestCalibration(0, g).basisScale * s /
                    std::sqrt(static_cast<double>(trees[2])) &&
                !sampler.forestCalibration(0, g).amplitudeHeld;
    destroyDrawRngs(built.second);
  }
  check(byKind, "held coefficients: 1 with no basis and (0, 1) for two "
                "levels, wherever the forest stands");
  check(kept, "held coefficients: and no sweep moves them");
  check(exact, "held coefficients: a held forest's leaf scale is its sd over "
               "the unit times the anchor, with no divisor");
  check(drawnBits, "held coefficients: the drawn numeric forest beside them "
                   "takes one unit for one sd of its column");

  // (b) a held forest with no basis that states no sd: the leaf prior's size
  // under every family, by the one expression
  {
    const size_t order[3] = {0, 1, 2};
    auto gaussian = build(ResponseFamily::gaussian, order, nullptr, true, 9701);
    ForestCalibration plain = gaussian.first->forestCalibration(0, 0);
    double s = plain.mapAnchor;
    check(TestPeer::leafScale(gaussian.first->chain(0), 0) ==
              singleForestDefaultSize() / s * s / (1.0 * 1.0) /
                std::sqrt(static_cast<double>(trees[0])) &&
            ulps(plain.mapSd,
                 singleForestDefaultSize() * gaussian.first->fitScale(), 4.0) &&
            std::isnan(plain.namedSd),
          "held coefficients: a held forest with no basis defaults to a "
          "quarter of the response's range under gaussian");
    ForestCalibration level = gaussian.first->forestCalibration(0, 1);
    check(level.mapSd == level.mapUnit &&
            TestPeer::leafScale(gaussian.first->chain(0), 1) ==
              1.0 * s / (1.0 * 1.0) / std::sqrt(static_cast<double>(trees[1])),
          "held coefficients: a held factor defaults to one unit, exactly");
    auto probit = build(ResponseFamily::probit, order, nullptr, true, 9702);
    check(TestPeer::leafScale(probit.first->chain(0), 0) ==
              0.25 * 1.0 / (1.0 * 1.0) /
                std::sqrt(static_cast<double>(trees[0])) &&
            probit.first->forestCalibration(0, 0).mapSd == 0.25,
          "held coefficients: and under probit, the options' node scale over "
          "their k");
    destroyDrawRngs(gaussian.second);
    destroyDrawRngs(probit.second);
  }

  // (c) the throws: a held block with no value, a kind that does not fit
  auto throws = [&](auto edit) {
    const size_t order[3] = {0, 1, 2};
    AmplitudeSpec spec;
    spec.forests.resize(3);
    for (size_t f = 0; f < 3; ++f) {
      spec.forests[f].forest.numTrees = trees[order[f]];
      spec.forests[f].kind = kinds[order[f]];
      spec.forests[f].numBasisColumns = widths[order[f]];
    }
    spec.forests[1].basis = block.data();
    spec.forests[2].basis = dose.data();
    edit(spec);
    std::vector<ext_rng*> rngs = makeDrawRngs(1, 9703);
    bool threw = false;
    try {
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.37804942330213542, options, spec,
                                  rngs.data());
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    destroyDrawRngs(rngs);
    return threw;
  };
  check(throws([&](AmplitudeSpec& spec) {
          spec.forests[1].basis = three.data();
          spec.forests[1].numBasisColumns = 3;
          spec.forests[1].updateAmplitude = false;
        }),
        "held coefficients: a held block of three levels throws");
  check(!throws([&](AmplitudeSpec& spec) {
          spec.forests[2].updateAmplitude = false;
        }),
        "held coefficients: a held numeric column builds, held at 1");
  check(throws([&](AmplitudeSpec& spec) { spec.forests[0].basis = dose.data(); }),
        "held coefficients: a forest stated to have no basis handed one "
        "throws");
  check(throws([&](AmplitudeSpec& spec) { spec.forests[1].basis = nullptr; }) &&
          throws([&](AmplitudeSpec& spec) { spec.forests[2].basis = nullptr; }),
        "held coefficients: a forest of levels or numbers handed none throws");
  check(!throws([](AmplitudeSpec&) {}),
        "held coefficients: and the fixture itself builds");

  // (d) a swap, a state from a twin that draws, and a write
  {
    const size_t order[3] = {2, 0, 1};
    auto held = build(ResponseFamily::gaussian, order, heldSds, true, 9704);
    ConstantLeafSampler& sampler = *held.first;
    check(sampler.setForestBasis(2, other.data(), 2) &&
            blockOf(sampler, order, 1) == std::vector<double>{0.0, 1.0},
          "held coefficients: a swap to another two-level block leaves (0, 1)");
    auto drawn = build(ResponseFamily::gaussian, order, heldSds, false, 9705);
    Results results;
    drawn.first->run(0, 10, results);
    SamplerStateData twinState;
    drawn.first->getState(twinState);
    check(blockOf(*drawn.first, order, 1) != std::vector<double>{0.0, 1.0} &&
            sampler.setState(twinState, nullptr) &&
            blockOf(sampler, order, 1) == std::vector<double>{0.0, 1.0} &&
            blockOf(sampler, order, 0) == std::vector<double>{1.0},
          "held coefficients: a state from a twin that draws installs and "
          "leaves the hold");
    const double written = 1.3;
    check(sampler.setForestMapSd(1, written),
          "held coefficients: a held forest with no basis takes a write");
    double sdsAt[2] = {written, heldSds[1]};
    auto created = build(ResponseFamily::gaussian, order, sdsAt, true, 9706);
    check(TestPeer::leafScale(sampler.chain(0), 1) ==
              TestPeer::leafScale(created.first->chain(0), 1) &&
            std::isnan(sampler.forestCalibration(0, 1).amplitudePriorScale),
          "held coefficients: a write gives the leaf scale of one created at "
          "that sd, and no half-Cauchy median");
    destroyDrawRngs(held.second);
    destroyDrawRngs(drawn.second);
    destroyDrawRngs(created.second);
  }
  printf("ok: held coefficients by kind, six orders, exact sds and throws\n");
}

/// The bound under which a row leaves a forest's update is relative to the
/// largest absolute multiplier the forest has in the sweep, so a numeric
/// column in other units is the same forest: w and 2^-40 w give the same
/// draws, the rows of 2^-40 w being far under any absolute bound.
static void testRelativeRowBound() {
  std::uint64_t state = 20261018u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 90, p = 2;
  std::vector<double> x(n * p), y(n), dose(n), small(n), block(2 * n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    double zi = unif() < 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - zi;
    block[2 * i + 1] = zi;
    dose[i] = 0.5 + 2.5 * unif();
    small[i] = 0x1p-40 * dose[i];
    y[i] = 10.0 + 4.0 * x[i] + 1.5 * dose[i] * x[i + n] + (unif() - 0.5);
  }
  SamplerOptions options;
  options.numChains = 1;

  // (a) the twin: a drawn numeric forest over dose and over 2^-40 dose
  auto draws = [&](const double* basis) {
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 7;
    spec.forests[0].kind = ForestKind::numeric;
    spec.forests[0].basis = basis;
    spec.forests[1].forest.numTrees = 9;
    std::vector<ext_rng*> rngs = makeDrawRngs(1, 9800);
    std::vector<double> out;
    {
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.37804942330213542, options,
                                  spec, rngs.data());
      const size_t numSamples = 50;
      out.resize(numSamples * (1 + n));
      Results results;
      results.sigma = out.data();
      results.trainingFits = out.data() + numSamples;
      sampler.run(0, numSamples, results);
    }
    destroyDrawRngs(rngs);
    return out;
  };
  check(draws(dose.data()) == draws(small.data()),
        "relative row bound: a numeric column and 2^-40 of it give identical "
        "draws");

  // (b) the combiner itself
  ColumnStore data;
  built(data.build(x.data(), n, p, 100));
  std::vector<double> zeros(n, 0.0), fits(n), weights(n);
  for (size_t i = 0; i < n; ++i) {
    fits[i] = 0.25 * static_cast<double>(i % 5) - 0.5;
    weights[i] = 0.5 + 0.25 * static_cast<double>(i % 3);
  }
  auto forestsOf = [&](size_t numForests) {
    std::vector<Forest<ConstantGaussianLeaf>> forests(numForests);
    for (auto& forest : forests) forest.totalFits = fits;
    return forests;
  };
  // a column of 2^-40 with one row at 2^-30 of it and one at 2^-20
  std::vector<double> column(n, 0x1p-40);
  column[3] = 0x1p-70;
  column[4] = 0x1p-60;
  {
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].kind = ForestKind::numeric;
    spec.forests[0].basis = column.data();
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec), 2);
    std::vector<double> start(combiner.totalAmplitudes());
    combiner.amplitudes(start.data());
    auto forests = forestsOf(2);
    ForestResponse fr =
      combiner.formForestResponse(0, forests, y.data(), weights.data());
    bool others = true;
    for (size_t i = 0; i < n; ++i)
      if (i != 3) others = others && fr.weights[i] > 0.0;
    check(start[0] == 1.0 && fr.weights[3] == 0.0 && fr.response[3] == 0.0 &&
            others,
          "relative row bound: a row at 2^-30 of the forest's largest leaves "
          "and one at 2^-20 stays, far under 2^-26 in absolute value");

    // a coefficient of exactly zero: every row leaves, every sum finite
    ChainStateData glued;
    combiner.serializeGlue(glued);
    glued.amplitudes[0] = 0.0;
    combiner.restoreGlue(glued);
    ForestResponse zero =
      combiner.formForestResponse(0, forests, y.data(), weights.data());
    bool none = true;
    double sumWeights = 0.0, sumResponse = 0.0;
    for (size_t i = 0; i < n; ++i) {
      none = none && zero.weights[i] == 0.0 && zero.response[i] == 0.0;
      sumWeights += zero.weights[i];
      sumResponse += zero.weights[i] * zero.response[i];
    }
    check(none && sumWeights == 0.0 && sumResponse == 0.0,
          "relative row bound: a coefficient of zero gives every row zero "
          "weight and the sums are finite");
  }
  {
    // a held (0, 1) block: the first level's rows still leave
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = block.data();
    spec.forests[1].numBasisColumns = 2;
    spec.forests[1].updateAmplitude = false;
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
      data, spec, amplitudePriors(spec), 2);
    auto forests = forestsOf(2);
    ForestResponse fr =
      combiner.formForestResponse(1, forests, y.data(), weights.data());
    bool levels = true;
    for (size_t i = 0; i < n; ++i)
      levels = levels && (block[2 * i + 1] == 0.0
                            ? fr.weights[i] == 0.0 && fr.response[i] == 0.0
                            : fr.weights[i] == weights[i]);
    check(levels, "relative row bound: a held (0, 1) block gives its first "
                  "level's rows zero weight");
  }
  {
    // the largest is over the rows of positive weight, every row where none
    // has one: a row of weight zero at 1e9 moves no weighted row out, a column
    // of zeros on every weighted row loses every row, and every weight zero
    // reads the rows as no weights do
    std::vector<double> out(weights), sentinel(n), absent(n), zeroWeights(n);
    for (size_t i = 0; i < n; ++i) {
      bool zeroed = i % 9 == 0;
      if (zeroed) out[i] = 0.0;
      sentinel[i] = zeroed ? 1e9 : dose[i];
      absent[i] = zeroed ? dose[i] : 0.0;
    }
    auto formed = [&](const std::vector<double>& basis, const double* w) {
      AmplitudeSpec spec;
      spec.forests.resize(2);
      spec.forests[0].kind = ForestKind::numeric;
      spec.forests[0].basis = basis.data();
      spec.forests[0].basisScale = 1.0;
      AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(
        data, spec, amplitudePriors(spec), 2);
      auto forests = forestsOf(2);
      ForestResponse fr = combiner.formForestResponse(0, forests, y.data(), w);
      return std::make_pair(
        std::vector<double>(fr.response, fr.response + n),
        std::vector<double>(fr.weights, fr.weights + n));
    };
    auto withSentinel = formed(sentinel, out.data());
    auto withAbsent = formed(absent, out.data());
    auto allZero = formed(column, zeroWeights.data());
    auto unweighted = formed(column, nullptr);
    bool kept = true, lost = true, zeroWeight = true;
    for (size_t i = 0; i < n; ++i) {
      kept = kept && (out[i] == 0.0 || withSentinel.second[i] > 0.0);
      lost = lost && withAbsent.first[i] == 0.0 && withAbsent.second[i] == 0.0;
      zeroWeight = zeroWeight && allZero.second[i] == 0.0;
    }
    check(kept, "relative row bound: a row of weight zero at 1e9 moves no "
                "row of positive weight out");
    check(lost, "relative row bound: a column of zeros on every row of "
                "positive weight loses every row");
    check(zeroWeight && allZero.first == unweighted.first &&
            unweighted.first[3] == 0.0 && unweighted.first[4] != 0.0,
          "relative row bound: with every weight zero the rows leave as "
          "with no weights");
  }
  printf("ok: the row bound is relative to the forest's largest multiplier\n");
}

/// A numeric column's scale, basisColumnScale: the sample standard deviation
/// over the rows handed, as R's sd() gives it, and a throw where the column
/// has none there. The chain hands it the rows the response's scale was read
/// from, or under probit the rows the active-row mask keeps in.
static void testBasisColumnScale() {
  auto ulps = [](double actual, double expected, double count) {
    return std::fabs(actual - expected) <=
           count * std::numeric_limits<double>::epsilon() * std::fabs(expected);
  };
  auto sampleSd = [](const std::vector<double>& v,
                     const std::vector<unsigned char>* rows) {
    double mean = 0.0, count = 0.0, squares = 0.0;
    for (size_t i = 0; i < v.size(); ++i)
      if (rows == nullptr || (*rows)[i] != 0) { mean += v[i]; count += 1.0; }
    mean /= count;
    for (size_t i = 0; i < v.size(); ++i)
      if (rows == nullptr || (*rows)[i] != 0)
        squares += (v[i] - mean) * (v[i] - mean);
    return std::sqrt(squares / (count - 1.0));
  };
  auto throwsScale = [](const std::vector<double>& v,
                        const unsigned char* rows, bool constant) {
    try {
      basisColumnScale(v.data(), v.size(), rows);
    } catch (const BasisScaleError& error) {
      return constant ? !std::isnan(error.value) && std::isnan(error.ratio)
                      : std::isnan(error.value) && !std::isnan(error.ratio);
    }
    return false;
  };

  // nine rows whose sd is c exactly: four at m - c, one at m, four at m + c
  auto exactly = [](double m, double c) {
    std::vector<double> v(9, m);
    for (size_t i = 0; i < 4; ++i) { v[i] = m - c; v[8 - i] = m + c; }
    return v;
  };
  check(basisColumnScale(exactly(1.5, 0.25).data(), 9, nullptr) == 0.25 &&
          basisColumnScale(exactly(-3.0, 8.0).data(), 9, nullptr) == 8.0,
        "basis scale: columns of sd 0.25 and 8 give exactly those");
  const size_t n = 150;
  std::vector<double> treated(n, 0.0), halfZero(n), tail(n);
  std::vector<unsigned char> in(n, 1);
  for (size_t i = 0; i < n; ++i) {
    treated[i] = i % 5 == 0 ? 1.0 : 0.0;
    halfZero[i] = i % 2 == 0 ? 0.0 : 0.5 + 0.01 * static_cast<double>(i);
    tail[i] = 1e7 + static_cast<double>(i + 1);
  }
  check(std::fabs(basisColumnScale(treated.data(), n, nullptr) /
                    std::sqrt(24.0 / 149.0) -
                  1.0) < 1e-14,
        "basis scale: a 0/1 column at 20 percent");
  check(ulps(basisColumnScale(halfZero.data(), n, nullptr),
             sampleSd(halfZero, nullptr), 4.0),
        "basis scale: a column half zeros is read over every row handed");
  // R: sd(1e7 + 1:150) is sqrt(150 * 151 / 12)
  check(std::fabs(basisColumnScale(tail.data(), n, nullptr) /
                    std::sqrt(150.0 * 151.0 / 12.0) -
                  1.0) < 1e-10,
        "basis scale: 1e7 + i is R's sd to 1e-10");
  for (double value : {1.0, 0.5, 0.1, 61.7, 1e8 + 0.1})
    check(throwsScale(std::vector<double>(n, value), nullptr, true),
          "basis scale: a constant column throws, by its values");
  std::vector<double> wiggle(n);
  for (size_t i = 0; i < n; ++i)
    wiggle[i] = 61.7 + 1e-9 * std::sin(static_cast<double>(i + 1));
  check(throwsScale(wiggle, nullptr, false),
        "basis scale: a column constant to rounding throws");
  std::vector<unsigned char> oneRow(n, 0);
  oneRow[7] = 1;
  check(throwsScale(halfZero, oneRow.data(), true),
        "basis scale: one row throws");
  // varies over every row, constant over the rows handed
  std::vector<double> outside(n, 2.5);
  std::vector<unsigned char> inside(n, 1);
  for (size_t i = 0; i < n; i += 5) { outside[i] = 40.0 + i; inside[i] = 0; }
  check(throwsScale(outside, inside.data(), true) &&
          basisColumnScale(outside.data(), n, nullptr) > 1.0,
        "basis scale: constant over the rows handed throws, though it varies "
        "over the others");

  // the rows a chain hands it: a fifth of the rows out, their values far off
  std::uint64_t state = 20261019u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t p = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), dose(n), weights(n),
    mask(n), flat(n);
  std::vector<unsigned char> positive(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    bool out = i % 5 == 2;
    weights[i] = out ? 0.0 : 0.5 + unif();
    mask[i] = out ? 0.0 : 1.0;
    positive[i] = out ? 0 : 1;
    dose[i] = out ? 50.0 + unif() : 0.02 * unif();
    y[i] = 5.0 + 3.0 * x[i] + unif();
    yBinary[i] = unif() < 0.4 ? 1.0 : 0.0;
    flat[i] = out ? y[i] : 7.25;
  }
  SamplerOptions options;
  options.numChains = 1;
  auto scaleOf = [&](ResponseFamily family, const double* response,
                     const double* w, const double* active,
                     const std::vector<double>& column, bool* allRows) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::numeric;
    spec.forests[1].basis = column.data();
    SamplerOptions underMask = options;
    underMask.activeRows = active;
    std::vector<ext_rng*> rngs = makeDrawRngs(1, 9900);
    double scale = std::numeric_limits<double>::quiet_NaN();
    try {
      ConstantLeafSampler sampler(x.data(), response, n, p, w, nullptr, 1.0,
                                  3.0, 0.37804942330213542, underMask, spec,
                                  rngs.data());
      scale = sampler.forestCalibration(0, 1).basisScale;
      if (allRows != nullptr)
        *allRows = sampler.forestCalibration(0, 1).basisScaleFromAllRows;
    } catch (const BasisScaleError& error) {
      check(error.forest == 1, "basis scale: the throw names its forest");
    }
    destroyDrawRngs(rngs);
    return scale;
  };
  bool allRows = true;
  double literal = sampleSd(dose, &positive);
  check(ulps(scaleOf(ResponseFamily::gaussian, y.data(), weights.data(),
                     nullptr, dose, &allRows),
             literal, 4.0) &&
          !allRows && sampleSd(dose, nullptr) > 100.0 * literal,
        "basis scale: under gaussian, the rows of positive weight");
  allRows = true;
  check(ulps(scaleOf(ResponseFamily::probit, yBinary.data(), nullptr,
                     mask.data(), dose, &allRows),
             literal, 4.0) &&
          !allRows,
        "basis scale: under probit, the rows the mask keeps in");
  allRows = true;
  check(ulps(scaleOf(ResponseFamily::gaussian, y.data(), nullptr, mask.data(),
                     dose, &allRows),
             literal, 4.0) &&
          !allRows,
        "basis scale: under gaussian, the rows the mask keeps in");
  allRows = false;
  check(ulps(scaleOf(ResponseFamily::gaussian, flat.data(), nullptr,
                     mask.data(), dose, &allRows),
             sampleSd(dose, nullptr), 4.0) &&
          allRows,
        "basis scale: under gaussian, every row where the rows the mask keeps "
        "hold one response value");
  std::vector<double> none(n, 0.0);
  allRows = false;
  check(ulps(scaleOf(ResponseFamily::gaussian, y.data(), none.data(), nullptr,
                     dose, &allRows),
             sampleSd(dose, nullptr), 4.0) &&
          allRows,
        "basis scale: under gaussian with no row in, every row and the "
        "status");
  allRows = false;
  check(ulps(scaleOf(ResponseFamily::probit, yBinary.data(), nullptr,
                     none.data(), dose, &allRows),
             sampleSd(dose, nullptr), 4.0) &&
          allRows,
        "basis scale: under probit with no row in, every row and the status");
  // one row in: the gaussian response reads every row, and so the column;
  // a probit chain reads every row too, fewer than two being in, and two
  // rows in are read
  std::vector<double> single(n, 0.0);
  single[3] = 1.0;
  allRows = false;
  check(ulps(scaleOf(ResponseFamily::gaussian, y.data(), single.data(),
                     nullptr, dose, &allRows),
             sampleSd(dose, nullptr), 4.0) &&
          allRows,
        "basis scale: under gaussian with one row in, every row");
  allRows = false;
  check(ulps(scaleOf(ResponseFamily::probit, yBinary.data(), nullptr,
                     single.data(), dose, &allRows),
             sampleSd(dose, nullptr), 4.0) &&
          allRows,
        "basis scale: under probit with one row in, every row and the status");
  std::vector<double> pair(n, 0.0);
  std::vector<unsigned char> pairRows(n, 0);
  pair[3] = pair[8] = 1.0;
  pairRows[3] = pairRows[8] = 1;
  allRows = true;
  check(ulps(scaleOf(ResponseFamily::probit, yBinary.data(), nullptr,
                     pair.data(), dose, &allRows),
             sampleSd(dose, &pairRows), 4.0) &&
          !allRows,
        "basis scale: under probit with two rows in, those rows");
  // rows in holding one response value: the response's fallback
  allRows = false;
  check(ulps(scaleOf(ResponseFamily::gaussian, flat.data(), weights.data(),
                     nullptr, dose, &allRows),
             sampleSd(dose, nullptr), 4.0) &&
          allRows,
        "basis scale: where the response reads every row, so does the column");
  printf("ok: a numeric column's scale over the rows in the likelihood\n");
}

/// The rule for a numeric multiplier: the column as given, its coefficient
/// N(0, 1) and starting at 1 where drawn, held at 1, and with no sd stated
/// one unit for one standard deviation of the column. A default fit is the
/// same fit whatever the column's units.
static void testNumericMultiplierRule() {
  std::uint64_t state = 20261020u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  auto ulps = [](double actual, double expected, double count) {
    return std::fabs(actual - expected) <=
           count * std::numeric_limits<double>::epsilon() * std::fabs(expected);
  };
  // 99 rows, a column of sd 0.25 exactly: 49 at 0.75, one at 1, 49 at 1.25
  const size_t n = 99, p = 2, K = 3;
  std::vector<double> x(n * p), y(n), yBinary(n), block(2 * n), w(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    double zi = i % 3 == 0 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - zi;
    block[2 * i + 1] = zi;
    w[i] = i < 49 ? 0.75 : i == 49 ? 1.0 : 1.25;
    y[i] = 2.0 + 3.0 * x[i] + 2.0 * zi + 4.0 * w[i] * x[i + n] + unif();
    yBinary[i] = unif() < 0.45 ? 1.0 : 0.0;
  }
  std::vector<double> wide(n), tiny(n), tenfold(n);
  for (size_t i = 0; i < n; ++i) {
    wide[i] = 1024.0 * w[i];
    tiny[i] = 0x1p-40 * w[i];
    tenfold[i] = 10.0 * w[i];
  }
  const size_t trees[K] = {8, 6, 5};
  SamplerOptions options;
  options.numChains = 1;
  auto make = [&](ResponseFamily family, const double* column, bool held,
                  double sd, double basisScale, unsigned seed) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(K);
    for (size_t f = 0; f < K; ++f) spec.forests[f].forest.numTrees = trees[f];
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = block.data();
    spec.forests[1].numBasisColumns = 2;
    spec.forests[2].kind = ForestKind::numeric;
    spec.forests[2].basis = column;
    spec.forests[2].updateAmplitude = !held;
    spec.forests[2].sd = sd;
    spec.forests[2].basisScale = basisScale;
    std::vector<ext_rng*> rngs = makeDrawRngs(1, seed);
    auto sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), family == ResponseFamily::gaussian ? y.data() : yBinary.data(),
      n, p, nullptr, nullptr, 1.0, 3.0, 0.37804942330213542, options, spec,
      rngs.data());
    return std::make_pair(std::move(sampler), rngs);
  };
  auto draws = [&](ConstantLeafSampler& sampler, size_t numSamples) {
    std::vector<double> out(numSamples * (1 + n));
    Results results;
    results.sigma = out.data();
    results.trainingFits = out.data() + numSamples;
    sampler.run(0, numSamples, results);
    return out;
  };
  double nan = std::numeric_limits<double>::quiet_NaN();

  // (a) literals, K = 3 under each family, drawn and held
  const ResponseFamily families[3] = {
    ResponseFamily::gaussian, ResponseFamily::probit, ResponseFamily::logistic};
  for (ResponseFamily family : families) {
    for (bool held : {false, true}) {
      auto built = make(family, w.data(), held, nan, nan, 9910);
      ConstantLeafSampler& sampler = *built.first;
      ForestCalibration numeric = sampler.forestCalibration(0, 2);
      double s = numeric.mapAnchor, unit = numeric.mapUnit;
      const ForestMapEntry& entry = TestPeer::mapEntry(sampler.chain(0), 2);
      std::vector<double> amplitudes(sampler.totalAmplitudes());
      sampler.amplitudes(0, amplitudes.data());
      double quartile = held ? 1.0 : 0.674;
      check(numeric.basisScale == 0.25 && entry.nodeScaleFactor == 4.0 &&
              ulps(TestPeer::leafScale(sampler.chain(0), 2),
                   4.0 * s / std::sqrt(5.0), 4.0) &&
              numeric.amplitudePriorVariance == 1.0 / (quartile * quartile) &&
              amplitudes[3] == 1.0 / quartile &&
              ulps(numeric.mapSd, 4.0 * unit, 4.0) &&
              numeric.amplitudeHeld == held,
            "numeric rule: one unit per sd of 0.25 is four per unit of the "
            "column, under variance 1 and starting at 1, over 0.674 where "
            "drawn");
      ForestCalibration level = sampler.forestCalibration(0, 1);
      check(level.amplitudePriorVariance == 0.5 / (0.674 * 0.674) &&
              TestPeer::mapEntry(sampler.chain(0), 1).nodeScaleFactor == 1.0 &&
              amplitudes[1] == 0.0 && amplitudes[2] == 1.0 / 0.674,
            "numeric rule: the factor beside it keeps its rule and start");
      destroyDrawRngs(built.second);
    }
  }

  // (a') a drawn numeric coefficient starts at 1 wherever it stands, the
  // second forest's first included
  {
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::numeric;
    spec.forests[1].basis = w.data();
    std::vector<ext_rng*> rngs = makeDrawRngs(1, 9917);
    {
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.37804942330213542, options,
                                  spec, rngs.data());
      std::vector<double> amplitudes(sampler.totalAmplitudes());
      sampler.amplitudes(0, amplitudes.data());
      check(amplitudes.size() == 2 && amplitudes[0] == 1.0 &&
              amplitudes[1] == 1.0 / 0.674,
            "numeric rule: a drawn numeric coefficient standing second "
            "starts at 1 over 0.674");
    }
    destroyDrawRngs(rngs);
  }

  // (b) the twin: the column, 1024 of it and 2^-40 of it, at the default
  for (ResponseFamily family :
       {ResponseFamily::gaussian, ResponseFamily::probit}) {
    for (bool held : {false, true}) {
      auto base = make(family, w.data(), held, nan, nan, 9911);
      auto big = make(family, wide.data(), held, nan, nan, 9911);
      auto small = make(family, tiny.data(), held, nan, nan, 9911);
      std::vector<double> reference = draws(*base.first, 30);
      check(draws(*big.first, 30) == reference &&
              draws(*small.first, 30) == reference,
            "numeric rule: a default fit on w, 1024 w and 2^-40 w is the "
            "same fit");
      destroyDrawRngs(base.second);
      destroyDrawRngs(big.second);
      destroyDrawRngs(small.second);
    }
  }

  // (c) a default against its own number stated
  {
    auto unstated = make(ResponseFamily::gaussian, w.data(), false, nan, nan,
                         9912);
    double inForce = unstated.first->forestCalibration(0, 2).mapSd;
    auto stated = make(ResponseFamily::gaussian, w.data(), false, inForce, nan,
                       9912);
    check(std::isnan(stated.first->forestCalibration(0, 2).basisScale) &&
            draws(*unstated.first, 50) == draws(*stated.first, 50),
          "numeric rule: a default and its number stated draw the same");
    destroyDrawRngs(unstated.second);
    destroyDrawRngs(stated.second);
  }

  // (d) the coefficient's prior: its conditional given the forests' fits,
  // against the closed form whose prior precision is 0.674 squared
  {
    ColumnStore data;
    built(data.build(x.data(), n, p, 100));
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].updateAmplitude = false;
    spec.forests[1].kind = ForestKind::numeric;
    spec.forests[1].basis = w.data();
    std::vector<ForestAmplitudePrior> priors(2);
    for (size_t f = 0; f < 2; ++f)
      priors[f] = forestMapEntry(spec.forests[f], spec.forests[f].kind, 1.0,
                                 0.25, 0.25)
                    .amplitudePrior;
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(data, spec, priors,
                                                           2);
    std::vector<Forest<ConstantGaussianLeaf>> forests(2);
    std::vector<double> fit(n), response(n);
    for (size_t i = 0; i < n; ++i) {
      fit[i] = 0.1 * (static_cast<double>(i % 7) - 3.0);
      response[i] = 0.3 + 0.8 * w[i] * fit[i] + 0.2 * (unif() - 0.5);
    }
    forests[0].totalFits.assign(n, 0.3);
    forests[1].totalFits = fit;
    const double sigma = 1.0;
    double precision = 0.674 * 0.674, moment = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double design = w[i] * fit[i];
      precision += design * design / (sigma * sigma);
      moment += design * (response[i] - 0.3) / (sigma * sigma);
    }
    double mean = moment / precision, variance = 1.0 / precision;
    ext_rng* rng = makeSeamRng(9913u);
    const size_t numDraws = 4000;
    double sum = 0.0, sumSquares = 0.0;
    std::vector<double> amplitudes(combiner.totalAmplitudes());
    for (size_t d = 0; d < numDraws; ++d) {
      combiner.drawGlue(rng, sigma, response.data(), nullptr, forests, nullptr);
      combiner.amplitudes(amplitudes.data());
      sum += amplitudes[1];
      sumSquares += amplitudes[1] * amplitudes[1];
    }
    ext_rng_destroy(rng);
    double drawnMean = sum / numDraws;
    double drawnVariance = sumSquares / numDraws - drawnMean * drawnMean;
    check(std::fabs(drawnMean - mean) < 4.0 * std::sqrt(variance / numDraws) &&
            std::fabs(drawnVariance / variance - 1.0) <
              4.0 * std::sqrt(2.0 / numDraws),
          "numeric rule: the coefficient's conditional has prior precision "
          "0.674 squared");
  }

  // (e) paths: the scale handed back, a swap and a write
  {
    auto first = make(ResponseFamily::gaussian, w.data(), false, nan, nan,
                      9914);
    double scale = first.first->forestCalibration(0, 2).basisScale;
    double leaf = TestPeer::leafScale(first.first->chain(0), 2);
    check(!first.first->setForestBasis(2, block.data(), 2),
          "numeric rule: a numeric forest refuses a swap of two columns");
    check(first.first->setForestBasis(2, tenfold.data(), 1) &&
            TestPeer::leafScale(first.first->chain(0), 2) == leaf &&
            first.first->forestCalibration(0, 2).basisScale == scale,
          "numeric rule: a swap to ten times the column moves no prior");
    auto handed = make(ResponseFamily::gaussian, tenfold.data(), false, nan,
                       scale, 9914);
    auto taken = make(ResponseFamily::gaussian, tenfold.data(), false, nan,
                      nan, 9914);
    check(TestPeer::leafScale(handed.first->chain(0), 2) == leaf &&
            handed.first->forestCalibration(0, 2).basisScale == scale &&
            TestPeer::leafScale(taken.first->chain(0), 2) != leaf,
          "numeric rule: made again with the scale handed back, the leaf "
          "scale is the first one's; with none handed, it is not");
    auto agrees = [&](ConstantLeafSampler& sampler, bool held) {
      ForestCalibration c = sampler.forestCalibration(0, 2);
      (void)held;
      return ulps(TestPeer::leafScale(sampler.chain(0), 2) * std::sqrt(5.0) /
                    c.mapAnchor * c.mapUnit,
                  c.mapSd, 4.0);
    };
    check(agrees(*first.first, false),
          "numeric rule: after a swap the leaf scale is the sd the reader "
          "reports");
    check(first.first->setForestMapSd(2, 3.7) && agrees(*first.first, false) &&
            first.first->forestCalibration(0, 2).basisScale == scale,
          "numeric rule: after a write too, and the scale stays");
    auto held = make(ResponseFamily::gaussian, w.data(), true, nan, nan, 9915);
    check(held.first->setForestMapSd(2, 0.6) && agrees(*held.first, true),
          "numeric rule: a held column's leaf scale is its sd, exactly");
    destroyDrawRngs(first.second);
    destroyDrawRngs(handed.second);
    destroyDrawRngs(taken.second);
    destroyDrawRngs(held.second);
  }

  // (f) the throws: two numeric columns, a constant column stating no sd;
  // and the same constant stating one builds
  {
    std::vector<double> two(2 * n), constant(n, 61.7);
    for (size_t i = 0; i < n; ++i) { two[2 * i] = w[i]; two[2 * i + 1] = 1.0; }
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::numeric;
    spec.forests[1].basis = two.data();
    spec.forests[1].numBasisColumns = 2;
    std::vector<ext_rng*> rngs = makeDrawRngs(1, 9916);
    bool several = false, refused = false, stated = false;
    try {
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.37804942330213542, options, spec,
                                  rngs.data());
    } catch (const std::invalid_argument&) {
      several = true;
    }
    spec.forests[1].basis = constant.data();
    spec.forests[1].numBasisColumns = 1;
    try {
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.37804942330213542, options, spec,
                                  rngs.data());
    } catch (const BasisScaleError& error) {
      refused = error.value == 61.7 && error.forest == 1;
    }
    spec.forests[1].sd = 2.0;
    try {
      ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.37804942330213542, options, spec,
                                  rngs.data());
      stated = std::isnan(sampler.forestCalibration(0, 1).basisScale);
    } catch (...) {
    }
    destroyDrawRngs(rngs);
    check(several, "numeric rule: a numeric basis of two columns throws");
    check(refused, "numeric rule: a constant column stating no sd throws, "
                   "with its value and forest");
    check(stated, "numeric rule: and stating an sd it builds");
  }
  printf("ok: the numeric multiplier's rule\n");
}

/// A swap that takes a numeric forest's default scale again from the column it
/// installs (Sampler::setForestBasisRescaled): every chain then holds the leaf
/// scale and calibration of a sampler created on that column, the rows read
/// are those in the likelihood at the call, too few rows or a column with no
/// scale over them installs the column and keeps the scale, and a forest that
/// takes no default from its column is refused with nothing written. One
/// fixture of two forests, the second numeric, two chains.
static void testBasisScaleUpdate() {
  std::uint64_t state = 20261029u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  auto ulps = [](double actual, double expected, double count) {
    return std::fabs(actual - expected) <=
           count * std::numeric_limits<double>::epsilon() * std::fabs(expected);
  };
  auto bits = [](double a, double b) {
    return std::memcmp(&a, &b, sizeof a) == 0;
  };
  auto sameCalibration = [&](const ForestCalibration& a,
                             const ForestCalibration& b) {
    return bits(a.priorScale, b.priorScale) && bits(a.priorSd, b.priorSd) &&
           bits(a.priorMean, b.priorMean) && bits(a.k, b.k) &&
           bits(a.responseScale, b.responseScale) &&
           bits(a.responseShift, b.responseShift) &&
           a.kHasHyperprior == b.kHasHyperprior &&
           bits(a.kPriorScale, b.kPriorScale) && bits(a.namedSd, b.namedSd) &&
           a.kind == b.kind && a.amplitudeHeld == b.amplitudeHeld &&
           bits(a.amplitudePriorVariance, b.amplitudePriorVariance) &&
           bits(a.amplitudePriorScale, b.amplitudePriorScale) &&
           bits(a.basisScale, b.basisScale) &&
           a.basisScaleFromAllRows == b.basisScaleFromAllRows &&
           bits(a.mapAnchor, b.mapAnchor) && bits(a.mapUnit, b.mapUnit) &&
           bits(a.mapSd, b.mapSd);
  };
  auto sampleSd = [](const std::vector<double>& v,
                     const std::vector<unsigned char>* rows) {
    double mean = 0.0, count = 0.0, squares = 0.0;
    for (size_t i = 0; i < v.size(); ++i)
      if (rows == nullptr || (*rows)[i] != 0) { mean += v[i]; count += 1.0; }
    mean /= count;
    for (size_t i = 0; i < v.size(); ++i)
      if (rows == nullptr || (*rows)[i] != 0)
        squares += (v[i] - mean) * (v[i] - mean);
    return std::sqrt(squares / (count - 1.0));
  };

  // 120 rows; a fifth out by weight or mask, the column far off on them
  const size_t n = 120, p = 2, numChains = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), w(n), tenfold(n), dose(n),
    weights(n), zeroed(n), mask(n), onlyOne(n, 0.0), none(n, 0.0),
    flatInside(n), yFlat(n);
  std::vector<unsigned char> in(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    bool out = i % 5 == 2;
    w[i] = 0.5 + unif();
    tenfold[i] = 10.0 * w[i];
    dose[i] = out ? 50.0 + unif() : 0.02 * unif();
    weights[i] = 1.0;
    zeroed[i] = out ? 0.0 : 1.0;
    mask[i] = out ? 0.0 : 1.0;
    in[i] = out ? 0 : 1;
    flatInside[i] = out ? 40.0 + static_cast<double>(i) : 2.5;
    y[i] = 2.0 + 3.0 * x[i] + 2.0 * w[i] * x[i + n] + unif();
    yBinary[i] = unif() < 0.45 ? 1.0 : 0.0;
    yFlat[i] = out ? y[i] : 4.0;
  }
  onlyOne[7] = 1.0;
  SamplerOptions options;
  options.numChains = numChains;
  double nan = std::numeric_limits<double>::quiet_NaN();
  struct Made {
    std::unique_ptr<ConstantLeafSampler> sampler;
    std::vector<ext_rng*> rngs;
    ~Made() { destroyDrawRngs(rngs); }
  };
  auto make = [&](ResponseFamily family, const double* response,
                  const double* caseWeights, const double* column, double sd,
                  double sdMultiple, unsigned seed) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 6;
    spec.forests[1].forest.numTrees = 5;
    spec.forests[1].kind = ForestKind::numeric;
    spec.forests[1].basis = column;
    spec.forests[1].sd = sd;
    spec.forests[1].sdMultiple = sdMultiple;
    auto made = std::make_unique<Made>();
    made->rngs = makeDrawRngs(numChains, seed);
    made->sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), response, n, p, caseWeights, nullptr, 1.0, 3.0,
      0.37804942330213542, options, spec, made->rngs.data());
    return made;
  };
  auto draws = [&](ConstantLeafSampler& sampler, size_t numSamples) {
    std::vector<double> out(numSamples * numChains * (1 + n));
    Results results;
    results.sigma = out.data();
    results.trainingFits = out.data() + numSamples * numChains;
    sampler.run(0, numSamples, results);
    return out;
  };
  // every chain's map, leaf scales, forest fits and coefficients
  struct Snapshot {
    std::vector<ForestCalibration> calibration;
    std::vector<double> leafScale, fits, amplitudes, combined;
  };
  auto snapshot = [&](ConstantLeafSampler& sampler) {
    Snapshot s;
    std::vector<double> buffer(n), amplitudes(sampler.totalAmplitudes());
    for (size_t c = 0; c < numChains; ++c) {
      for (size_t f = 0; f < 2; ++f) {
        s.calibration.push_back(sampler.forestCalibration(c, f));
        s.leafScale.push_back(TestPeer::leafScale(sampler.chain(c), f));
        sampler.forestTotalFits(c, f, buffer.data());
        s.fits.insert(s.fits.end(), buffer.begin(), buffer.end());
      }
      sampler.amplitudes(c, amplitudes.data());
      s.amplitudes.insert(s.amplitudes.end(), amplitudes.begin(),
                          amplitudes.end());
      const double* combined = TestPeer::combinedFits(sampler.chain(c));
      s.combined.insert(s.combined.end(), combined, combined + n);
    }
    return s;
  };
  auto samePrior = [&](const Snapshot& a, const Snapshot& b) {
    bool same = a.calibration.size() == b.calibration.size();
    for (size_t i = 0; same && i < a.calibration.size(); ++i)
      same = sameCalibration(a.calibration[i], b.calibration[i]) &&
             bits(a.leafScale[i], b.leafScale[i]);
    return same;
  };
  // the coefficients and the trees: per-forest fits and amplitudes
  auto sameState = [&](const Snapshot& a, const Snapshot& b) {
    return a.fits == b.fits && a.amplitudes == b.amplitudes;
  };
  // whether the column installed is the one handed: a combined fit after
  // the call that differs from the one before it
  auto moved = [&](const Snapshot& before, ConstantLeafSampler& sampler) {
    return snapshot(sampler).combined != before.combined;
  };
  auto runSome = [&](ConstantLeafSampler& sampler) {
    Results results;
    sampler.run(5, 0, results);
  };

  // the twin: created on w and rescaled to 10 w before any sweep, against
  // one created on 10 w; and a plain swap moves no prior
  {
    auto swapped = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(),
                        nan, nan, 9921);
    auto plain = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(),
                      nan, nan, 9921);
    auto twin = make(ResponseFamily::gaussian, y.data(), nullptr,
                     tenfold.data(), nan, nan, 9921);
    Snapshot created = snapshot(*plain->sampler);
    check(plain->sampler->setForestBasis(1, tenfold.data(), 1) &&
            samePrior(snapshot(*plain->sampler), created),
          "basis rescale: a plain swap moves no prior on any chain");
    check(swapped->sampler->setForestBasisRescaled(1, tenfold.data(), 1) ==
            BasisRescaleResult::rescaled,
          "basis rescale: a numeric default forest is rescaled");
    check(samePrior(snapshot(*swapped->sampler), snapshot(*twin->sampler)),
          "basis rescale: every chain's leaf scale and calibration are a "
          "creation's on the new column, bitwise");
    check(swapped->sampler->forestCalibration(1, 1).basisScale ==
            twin->sampler->forestCalibration(1, 1).basisScale &&
          swapped->sampler->forestCalibration(1, 1).basisScale !=
            created.calibration[3].basisScale,
          "basis rescale: the second chain holds the new scale");
    check(draws(*swapped->sampler, 20) == draws(*twin->sampler, 20),
          "basis rescale: the rescaled sampler draws as its twin");
    check(draws(*plain->sampler, 20) != draws(*twin->sampler, 20),
          "basis rescale: a plain swap draws as before, not as the twin");
  }

  // after sweeps: trees, coefficients and the other forest are untouched,
  // and the scale is the new column's over every row
  {
    auto made = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(),
                     nan, nan, 9922);
    ConstantLeafSampler& sampler = *made->sampler;
    runSome(sampler);
    Snapshot before = snapshot(sampler);
    check(sampler.setForestBasisRescaled(1, dose.data(), 1) ==
            BasisRescaleResult::rescaled,
          "basis rescale: rescaled after sweeps");
    Snapshot after = snapshot(sampler);
    check(sameState(before, after),
          "basis rescale: the trees and coefficients are untouched");
    check(sameCalibration(before.calibration[0], after.calibration[0]) &&
            sameCalibration(before.calibration[2], after.calibration[2]) &&
            bits(before.leafScale[0], after.leafScale[0]) &&
            bits(before.leafScale[2], after.leafScale[2]),
          "basis rescale: the other forest's calibration is untouched");
    check(ulps(after.calibration[1].basisScale, sampleSd(dose, nullptr), 4.0) &&
            after.calibration[3].basisScale == after.calibration[1].basisScale,
          "basis rescale: the scale is the new column's, over every row");
    check(moved(before, sampler), "basis rescale: the column is installed");
  }

  // rows: a weight of zero and a mask entry each take their rows out
  {
    auto made = make(ResponseFamily::gaussian, y.data(), weights.data(),
                     w.data(), nan, nan, 9923);
    made->sampler->setWeights(zeroed.data());
    check(made->sampler->setForestBasisRescaled(1, dose.data(), 1) ==
              BasisRescaleResult::rescaled &&
            ulps(made->sampler->forestCalibration(1, 1).basisScale,
                 sampleSd(dose, &in), 4.0),
          "basis rescale: rows of weight zero are not read");
    auto masked = make(ResponseFamily::probit, yBinary.data(), nullptr,
                       w.data(), nan, nan, 9924);
    check(masked->sampler->setActiveRows(mask.data()) &&
            masked->sampler->setForestBasisRescaled(1, dose.data(), 1) ==
              BasisRescaleResult::rescaled &&
            ulps(masked->sampler->forestCalibration(1, 1).basisScale,
                 sampleSd(dose, &in), 4.0),
          "basis rescale: rows the mask leaves out are not read");
    // a forest's own weights are not read
    auto own = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(), nan,
                    nan, 9925);
    check(own->sampler->setForestWeights(1, zeroed.data()) &&
            own->sampler->setForestBasisRescaled(1, dose.data(), 1) ==
              BasisRescaleResult::rescaled &&
            ulps(own->sampler->forestCalibration(1, 1).basisScale,
                 sampleSd(dose, nullptr), 4.0),
          "basis rescale: a forest's own weights are not read");
    // rows in holding one response value, and a column varying over them
    auto flat = make(ResponseFamily::gaussian, yFlat.data(), weights.data(),
                     w.data(), nan, nan, 9926);
    flat->sampler->setWeights(zeroed.data());
    std::vector<double> varying(n);
    for (size_t i = 0; i < n; ++i) varying[i] = w[i] + 3.0;
    check(flat->sampler->setForestBasisRescaled(1, varying.data(), 1) ==
              BasisRescaleResult::rescaled &&
            ulps(flat->sampler->forestCalibration(1, 1).basisScale,
                 sampleSd(varying, &in), 4.0),
          "basis rescale: rows in holding one response value re-derive");
  }

  // keeps: no row in, one row in, a column constant over the rows in
  {
    struct Keep {
      const double* caseWeights;
      const double* column;
      BasisRescaleResult outcome;
      const char* what;
    };
    const Keep keeps[] = {
      {none.data(), dose.data(), BasisRescaleResult::keptTooFewRows,
       "basis rescale: no row in keeps the scale and installs the column"},
      {onlyOne.data(), dose.data(), BasisRescaleResult::keptTooFewRows,
       "basis rescale: one row in keeps the scale and installs the column"},
      {zeroed.data(), flatInside.data(), BasisRescaleResult::keptConstant,
       "basis rescale: a column constant over the rows in keeps the scale "
       "and installs the column"}};
    for (const Keep& keep : keeps) {
      auto made = make(ResponseFamily::gaussian, y.data(), weights.data(),
                       w.data(), nan, nan, 9927);
      ConstantLeafSampler& sampler = *made->sampler;
      runSome(sampler);
      sampler.setWeights(keep.caseWeights);
      Snapshot before = snapshot(sampler);
      check(sampler.setForestBasisRescaled(1, keep.column, 1) ==
                keep.outcome &&
              samePrior(before, snapshot(sampler)) && moved(before, sampler),
            keep.what);
    }
  }

  // refusals write nothing on any chain
  {
    std::vector<double> levels(2 * n);
    for (size_t i = 0; i < n; ++i) {
      levels[2 * i] = i % 3 == 0 ? 1.0 : 0.0;
      levels[2 * i + 1] = 1.0 - levels[2 * i];
    }
    auto refusedCleanly = [&](ConstantLeafSampler& sampler, size_t f,
                              const double* values, size_t numColumns) {
      Snapshot before = snapshot(sampler);
      return sampler.setForestBasisRescaled(f, values, numColumns) ==
               BasisRescaleResult::refused &&
             samePrior(before, snapshot(sampler)) &&
             !moved(before, sampler);
    };
    auto stated = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(),
                       0.4, nan, 9928);
    runSome(*stated->sampler);
    check(refusedCleanly(*stated->sampler, 1, dose.data(), 1),
          "basis rescale: a forest stated at creation is refused");
    auto written = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(),
                        nan, nan, 9929);
    runSome(*written->sampler);
    check(written->sampler->setForestMapSd(1, 0.4) &&
            refusedCleanly(*written->sampler, 1, dose.data(), 1),
          "basis rescale: a forest stated by a later write is refused");
    auto multiple = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(),
                         nan, 1.5, 9930);
    runSome(*multiple->sampler);
    check(refusedCleanly(*multiple->sampler, 1, dose.data(), 1),
          "basis rescale: a fixture's multiple is a statement, refused");
    check(refusedCleanly(*written->sampler, 0, dose.data(), 1),
          "basis rescale: a forest with no basis is refused");
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = levels.data();
    spec.forests[1].numBasisColumns = 2;
    std::vector<ext_rng*> rngs = makeDrawRngs(numChains, 9931);
    {
      ConstantLeafSampler factor(x.data(), y.data(), n, p, nullptr, nullptr,
                                 1.0, 3.0, 0.37804942330213542, options, spec,
                                 rngs.data());
      runSome(factor);
      check(refusedCleanly(factor, 1, levels.data(), 2) &&
              refusedCleanly(factor, 1, dose.data(), 1),
            "basis rescale: a factor forest is refused");
    }
    destroyDrawRngs(rngs);
    auto wide = make(ResponseFamily::gaussian, y.data(), nullptr, w.data(),
                     nan, nan, 9932);
    runSome(*wide->sampler);
    std::vector<double> nonFinite(dose);
    nonFinite[3] = std::numeric_limits<double>::infinity();
    check(refusedCleanly(*wide->sampler, 1, levels.data(), 2) &&
            refusedCleanly(*wide->sampler, 1, nonFinite.data(), 1),
          "basis rescale: two columns and a value that is not finite are "
          "refused");
  }
  printf("ok: a basis swap that takes a numeric forest's scale again\n");
}

/// A forest's stated sd is in the response's units, divided by the unit once
/// at each construction and each restatement. One fixture of three forests
/// (none, a two-level block, a column of numbers) per family, over a response
/// whose sd is neither 1 nor its range. A basis swapped under a stated sd
/// moves the row norm and leaves the quotient.
static void testForestSdUnit() {
  std::uint64_t state = 20261102u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  const size_t n = 151, p = 2, K = 3, numChains = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), block(2 * n), dose(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    double zi = unif() < 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - zi;
    block[2 * i + 1] = zi;
    dose[i] = 4.0 + 26.0 * unif();
    y[i] = 40.0 + 9.0 * x[i] + 5.0 * zi * x[i + n] + 0.1 * dose[i] +
           2.0 * (unif() - 0.5);
    yBinary[i] = unif() < 0.35 ? 1.0 : 0.0;
  }
  const size_t trees[K] = {14, 9, 6};
  double nan = std::numeric_limits<double>::quiet_NaN();
  // the bases a swap installs, in other units than creation's: the block
  // four times over and the column at 3 * dose + 1
  std::vector<double> wideBlock(2 * n), wideDose(n);
  for (size_t i = 0; i < 2 * n; ++i) wideBlock[i] = 4.0 * block[i];
  for (size_t i = 0; i < n; ++i) wideDose[i] = 3.0 * dose[i] + 1.0;
  // the basis the forests of numbers and of the block are built over
  const double* blockBasis = block.data();
  const double* doseBasis = dose.data();
  // the sample sd of the rows \p in marks, one less than their count below
  auto sampleSd = [&](const std::vector<double>& response,
                      const std::vector<double>* in) {
    double mean = 0.0, sumSquares = 0.0, count = 0.0;
    for (size_t i = 0; i < n; ++i)
      if (in == nullptr || (*in)[i] > 0.0) { mean += response[i]; count += 1.0; }
    mean /= count;
    for (size_t i = 0; i < n; ++i)
      if (in == nullptr || (*in)[i] > 0.0)
        sumSquares += (response[i] - mean) * (response[i] - mean);
    return std::sqrt(sumSquares / (count - 1.0));
  };
  auto ulps = [](double actual, double expected, double count) {
    return std::fabs(actual - expected) <=
           count * std::numeric_limits<double>::epsilon() * std::fabs(expected);
  };

  struct Built {
    std::unique_ptr<ConstantLeafSampler> sampler;
    std::vector<ext_rng*> rngs;
    Built() = default;
    Built(Built&&) = default;
    ~Built() {
      sampler.reset();
      destroyDrawRngs(rngs);
    }
  };
  SamplerOptions options;
  options.numChains = numChains;
  // sds are response units and multiples the base spelling, not a number
  // leaving either unstated
  auto build = [&](ResponseFamily family, const double* response,
                   const double* weights, const double* sds,
                   const double* multiples, double anchor, double unit) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(K);
    for (size_t f = 0; f < K; ++f) {
      spec.forests[f].forest.numTrees = trees[f];
      if (sds != nullptr) spec.forests[f].sd = sds[f];
      if (multiples != nullptr) spec.forests[f].sdMultiple = multiples[f];
    }
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = blockBasis;
    spec.forests[1].numBasisColumns = 2;
    spec.forests[2].kind = ForestKind::numeric;
    spec.forests[2].basis = doseBasis;
    spec.forests[0].amplitudeDf = 1.0;
    spec.forests[2].numBasisColumns = 1;
    spec.anchor = anchor;
    spec.unit = unit;
    Built built;
    built.rngs = makeDrawRngs(numChains, 9600);
    built.sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), response, n, p, weights, nullptr, 1.0, 3.0,
      0.37804942330213542, options, spec, built.rngs.data());
    return built;
  };
  auto leafScales = [&](const Built& built) {
    std::vector<double> scales;
    for (size_t c = 0; c < numChains; ++c)
      for (size_t f = 0; f < K; ++f)
        scales.push_back(TestPeer::leafScale(built.sampler->chain(c), f));
    return scales;
  };
  auto draws = [&](ConstantLeafSampler& sampler, size_t numSamples) {
    std::vector<double> out(numSamples * numChains * (1 + n));
    Results results;
    results.sigma = out.data();
    results.trainingFits = out.data() + numSamples * numChains;
    sampler.run(0, numSamples, results);
    return out;
  };

  const ResponseFamily families[3] = {
    ResponseFamily::gaussian, ResponseFamily::probit, ResponseFamily::logistic};
  for (ResponseFamily family : families) {
    bool gaussian = family == ResponseFamily::gaussian;
    const double* response = gaussian ? y.data() : yBinary.data();
    double literal = gaussian ? sampleSd(y, nullptr)
                              : family == ResponseFamily::probit
                                  ? 1.0
                                  : std::numbers::pi / std::sqrt(3.0);

    // (a) the derived unit
    Built unstated = build(family, response, nullptr, nullptr, nullptr, nan,
                           nan);
    // forest 0, stating a df, takes the leaf prior's size
    const double median =
      0.25 / unstated.sampler->forestCalibration(0, 0).mapAnchor;
    // one unit for a factor at K = 3 (dec-B291), and one unit for one sd of
    // the column for a number
    const double defaults[K] = {
      median, 1.0, 1.0 / unstated.sampler->forestCalibration(0, 2).basisScale};
    double unit = unstated.sampler->forestCalibration(0, 0).mapUnit;
    check(ulps(unit, literal, 4.0) &&
            unit == unstated.sampler->forestCalibration(1, 2).mapUnit,
          "sd unit: the unit is the response's sd, or the link's error sd");
    if (gaussian)
      check(std::fabs(unit - 1.0) > 0.5 &&
              std::fabs(unit / unstated.sampler->fitScale() - 1.0) > 0.5,
            "sd unit: which is neither 1 nor the response's range");

    // (b) a stated sd is the base spelling at sd over the literal unit, and
    // a forest stating none has the base spelling's bits
    const double stated[K] = {0.9, 2.3, 0.07};
    const double quotients[K] = {stated[0] / literal, stated[1] / literal,
                                 stated[2] / literal};
    Built created = build(family, response, nullptr, stated, nullptr, nan, nan);
    Built spelled = build(family, response, nullptr, nullptr, quotients, nan,
                          nan);
    bool near = true;
    for (size_t f = 0; f < K; ++f) {
      ForestCalibration a = created.sampler->forestCalibration(1, f);
      ForestCalibration b = spelled.sampler->forestCalibration(1, f);
      near = near && ulps(a.priorScale, b.priorScale, 4.0) &&
             ulps(TestPeer::mapEntry(created.sampler->chain(1), f)
                    .nodeScaleFactor,
                  TestPeer::mapEntry(spelled.sampler->chain(1), f)
                    .nodeScaleFactor,
                  4.0);
    }
    check(near, "sd unit: a stated sd is its quotient by the unit, in the "
                "trees on every kind");
    check(TestPeer::mapEntry(created.sampler->chain(0), 0).nodeScaleFactor ==
              stated[0] / unit &&
            TestPeer::mapEntry(created.sampler->chain(0), 1).nodeScaleFactor ==
              stated[1] / unit &&
            TestPeer::mapEntry(created.sampler->chain(0), 2).nodeScaleFactor ==
              stated[2] / unit,
          "sd unit: divided once, by the unit the chain reports");
    check(TestPeer::leafScale(created.sampler->chain(0), 2) !=
            TestPeer::leafScale(unstated.sampler->chain(0), 2) &&
            TestPeer::leafScale(created.sampler->chain(0), 0) !=
              TestPeer::leafScale(unstated.sampler->chain(0), 0) &&
            created.sampler->forestCalibration(0, 0).amplitudePriorScale ==
              unstated.sampler->forestCalibration(0, 0).amplitudePriorScale,
          "sd unit: a forest carries it in its leaf scale, with a basis or "
          "with none, and no coefficient's prior reads it");
    Built spelledDefaults = build(family, response, nullptr, nullptr, defaults,
                                  nan, nan);
    check(leafScales(unstated) == leafScales(spelledDefaults) &&
            TestPeer::mapEntry(unstated.sampler->chain(0), 0).nodeScaleFactor ==
              median,
          "sd unit: a forest stating none has the base spelling's bits");

    // (c) the reader: the stated number itself, a default as its multiple
    bool reads = true;
    for (size_t f = 0; f < K; ++f) {
      ForestCalibration a = created.sampler->forestCalibration(0, f);
      ForestCalibration b = unstated.sampler->forestCalibration(0, f);
      reads = reads && a.namedSd == stated[f] && a.mapSd == stated[f] &&
              std::isnan(b.namedSd) && b.mapSd == defaults[f] * unit;
    }
    check(reads, "sd unit: the reader returns a stated sd as written and a "
                 "default as its multiple times the unit, not stated");
    // and bit for bit: each number here differs in the last place from its
    // quotient by the unit times the unit. No such number exists at a unit
    // of 1, which is probit's.
    if (unit != 1.0) {
      double inexact[K];
      bool found = true;
      for (size_t f = 0; f < K; ++f) {
        inexact[f] = nan;
        for (double candidate = 0.37 + 0.3 * static_cast<double>(f);
             candidate < 9.0 && std::isnan(inexact[f]); candidate += 0.11)
          if (forestSdInForce(candidate / unit, unit) != candidate)
            inexact[f] = candidate;
        found = found && !std::isnan(inexact[f]);
      }
      check(found, "sd unit: numbers the unit and back do not return exist");
      if (found) {
        Built stating = build(family, response, nullptr, inexact, nullptr, nan,
                              nan);
        Built writing = build(family, response, nullptr, nullptr, nullptr, nan,
                              nan);
        bool asCreated = true, asWritten = true;
        for (size_t f = 0; f < K; ++f)
          asWritten = asWritten &&
                      writing.sampler->setForestMapSd(f, inexact[f]);
        for (size_t c = 0; c < numChains; ++c) {
          for (size_t f = 0; f < K; ++f) {
            ForestCalibration a = stating.sampler->forestCalibration(c, f);
            ForestCalibration b = writing.sampler->forestCalibration(c, f);
            asCreated = asCreated && a.mapSd == inexact[f] &&
                        a.namedSd == inexact[f];
            asWritten = asWritten && b.mapSd == inexact[f] &&
                        b.namedSd == inexact[f];
          }
        }
        check(asCreated, "sd unit: the reader returns bit for bit a stated "
                         "number its quotient times the unit is not");
        check(asWritten, "sd unit: the reader returns bit for bit a written "
                         "number its quotient times the unit is not");
      }
    }

    // (d) a write of the value read moves no bit and states the forest; a
    // write of another value is a creation with it
    {
      Built twin = build(family, response, nullptr, nullptr, nullptr, nan, nan);
      Built written = build(family, response, nullptr, nullptr, nullptr, nan,
                            nan);
      draws(*twin.sampler, 5);
      draws(*written.sampler, 5);
      bool taken = true, statedNow = true;
      for (size_t f = 0; f < K; ++f) {
        double inForce = written.sampler->forestCalibration(0, f).mapSd;
        taken = taken && written.sampler->setForestMapSd(f, inForce);
        statedNow = statedNow &&
                    written.sampler->forestCalibration(1, f).namedSd == inForce;
      }
      check(taken && statedNow && leafScales(written) == leafScales(twin),
            "sd unit: a write of the sd in force states the forest and moves "
            "no leaf scale");
      check(draws(*written.sampler, 20) == draws(*twin.sampler, 20),
            "sd unit: and the next 20 sweeps are the untouched twin's");
      // a re-creation from that statement resolves as the write did
      double inForce[K];
      for (size_t f = 0; f < K; ++f)
        inForce[f] = unstated.sampler->forestCalibration(0, f).mapSd;
      Built again = build(family, response, nullptr, inForce, nullptr, nan,
                          nan);
      check(leafScales(again) == leafScales(unstated) &&
              TestPeer::mapEntry(again.sampler->chain(0), 0).nodeScaleFactor ==
                median &&
              TestPeer::mapEntry(again.sampler->chain(0), 1).nodeScaleFactor ==
                1.0,
            "sd unit: a default's number stated at creation is the default's "
            "multiple, bit for bit");

      Built other = build(family, response, nullptr, nullptr, nullptr, nan,
                          nan);
      bool moved = true;
      for (size_t f = 0; f < K; ++f)
        moved = moved && other.sampler->setForestMapSd(f, stated[f]);
      bool same = leafScales(other) == leafScales(created);
      for (size_t f = 0; f < K; ++f) {
        ForestCalibration a = other.sampler->forestCalibration(1, f);
        ForestCalibration b = created.sampler->forestCalibration(1, f);
        same = same && a.namedSd == b.namedSd && a.mapSd == b.mapSd &&
               std::memcmp(&a.amplitudePriorScale, &b.amplitudePriorScale,
                           sizeof(double)) == 0;
      }
      check(moved && same,
            "sd unit: a write of another value is the chain created with it");
      // draw for draw on the forests whose start does not read the sd, those
      // with a basis: the start of forest 0 is set once, at creation
      {
        const double besideFirst[K] = {nan, stated[1], stated[2]};
        Built basisCreated = build(family, response, nullptr, besideFirst,
                                   nullptr, nan, nan);
        Built basisWritten = build(family, response, nullptr, nullptr, nullptr,
                                   nan, nan);
        bool written = basisWritten.sampler->setForestMapSd(1, stated[1]) &&
                       basisWritten.sampler->setForestMapSd(2, stated[2]);
        check(written && draws(*basisWritten.sampler, 20) ==
                           draws(*basisCreated.sampler, 20),
              "sd unit: draw for draw");
      }
      check(!other.sampler->setForestMapSd(0, -1.0) &&
              !other.sampler->setForestMapSd(
                1, std::numeric_limits<double>::infinity()) &&
              !other.sampler->setForestMapSd(2, nan) &&
              !other.sampler->setForestMapSd(K, 1.0) &&
              leafScales(other) == leafScales(created),
            "sd unit: a write that is not a positive finite sd is refused and "
            "writes nothing");
    }

    // (e) a chain made again over another response, handed the first one's
    // anchor and unit, has every leaf scale of the first
    if (gaussian) {
      std::vector<double> moved(n);
      for (size_t i = 0; i < n; ++i) moved[i] = 10.0 * y[i] + 5.0;
      double anchor = created.sampler->forestCalibration(0, 0).mapAnchor;
      Built carried = build(family, moved.data(), nullptr, stated, nullptr,
                            anchor, unit);
      Built derived = build(family, moved.data(), nullptr, stated, nullptr,
                            nan, nan);
      check(leafScales(carried) == leafScales(created) &&
              carried.sampler->forestCalibration(0, 1).mapUnit == unit,
            "sd unit: a re-creation handed the anchor and the unit keeps "
            "every leaf scale, bit for bit");
      check(ulps(derived.sampler->forestCalibration(0, 1).mapUnit,
                 10.0 * literal, 8.0) &&
              leafScales(derived) != leafScales(created),
            "sd unit: which a unit derived again would not");
    }

    // (g) a basis swapped under stated sds: nothing of the prior moves, and
    // the chain is the one created over the new basis, a stated sd reading
    // nothing from its column
    {
      Built swapped = build(family, response, nullptr, stated, nullptr, nan,
                            nan);
      blockBasis = wideBlock.data();
      doseBasis = wideDose.data();
      Built over = build(family, response, nullptr, stated, nullptr, nan, nan);
      blockBasis = block.data();
      doseBasis = dose.data();
      double s = swapped.sampler->forestCalibration(0, 0).mapAnchor;
      std::vector<double> before = leafScales(swapped);
      check(swapped.sampler->setForestBasis(1, wideBlock.data(), 2) &&
              swapped.sampler->setForestBasis(2, wideDose.data(), 1),
            "sd unit: a block and a column in other units are installed");
      bool quotient = true, product = true,
           same = leafScales(swapped) == leafScales(over) &&
                  leafScales(swapped) == before;
      for (size_t c = 0; c < numChains; ++c) {
        for (size_t f = 1; f < K; ++f) {
          ForestCalibration a = swapped.sampler->forestCalibration(c, f);
          ForestCalibration b = over.sampler->forestCalibration(c, f);
          const ForestMapEntry& entry =
            TestPeer::mapEntry(swapped.sampler->chain(c), f);
          quotient = quotient && entry.nodeScaleFactor == stated[f] / unit &&
                     a.namedSd == stated[f] && a.mapSd == stated[f] &&
                     std::isnan(a.basisScale);
          product = product &&
                    TestPeer::leafScale(swapped.sampler->chain(c), f) ==
                      stated[f] / unit * s /
                        std::sqrt(static_cast<double>(trees[f]));
          same = same && a.priorScale == b.priorScale;
        }
      }
      check(quotient, "sd unit: a swapped basis leaves a stated sd its "
                      "quotient by the unit, and the reader its number");
      check(product, "sd unit: the leaf scale after a swap is the quotient "
                     "on the anchor");
      check(same, "sd unit: a swap moves no leaf scale, and the swapped "
                  "chain has the calibration of the one created over the "
                  "new basis");
    }

    // (h) a chain spelled in multiples of the anchor and written the sd it
    // has in force keeps the multiple it was built with, which that sd over
    // the unit is not: each multiple here differs from it in the last place.
    // No such multiple exists at a unit of 1, which is probit's.
    if (unit != 1.0) {
      double multiples[K];
      bool found = true;
      for (size_t f = 0; f < K; ++f) {
        multiples[f] = nan;
        for (double candidate = 0.31 + 0.2 * static_cast<double>(f);
             candidate < 9.0 && std::isnan(multiples[f]); candidate += 0.17)
          if (forestSdInForce(candidate, unit) / unit != candidate)
            multiples[f] = candidate;
        found = found && !std::isnan(multiples[f]);
      }
      check(found, "sd unit: multiples the unit and back do not return exist");
      if (found) {
        Built twin = build(family, response, nullptr, nullptr, multiples, nan,
                           nan);
        Built written = build(family, response, nullptr, nullptr, multiples,
                              nan, nan);
        draws(*twin.sampler, 5);
        draws(*written.sampler, 5);
        bool taken = true, stood = true;
        for (size_t f = 0; f < K; ++f) {
          ForestCalibration before = written.sampler->forestCalibration(0, f);
          taken = taken && std::isnan(before.namedSd) &&
                  written.sampler->setForestMapSd(f, before.mapSd);
          for (size_t c = 0; c < numChains; ++c) {
            ForestCalibration after = written.sampler->forestCalibration(c, f);
            stood = stood && after.namedSd == before.mapSd &&
                    after.mapSd == before.mapSd &&
                    TestPeer::mapEntry(written.sampler->chain(c), f)
                        .nodeScaleFactor == multiples[f];
          }
        }
        check(taken && stood,
              "sd unit: a write of the sd in force on a chain spelled in "
              "multiples states the forest and keeps its multiple");
        check(leafScales(written) == leafScales(twin),
              "sd unit: a write of the sd in force on a chain spelled in "
              "multiples moves no leaf scale");
        check(draws(*written.sampler, 20) == draws(*twin.sampler, 20),
              "sd unit: a write of the sd in force on a chain spelled in "
              "multiples leaves the next 20 sweeps the untouched twin's");
      }
    }

    // (i) the anchor handed and the unit not: the unit is derived from the
    // response in force, never from the handed anchor. Gaussian hands the
    // anchor of the chain over y to a response of another shape, and a latent
    // family a number that is not its link's.
    {
      std::vector<double> bent(n);
      for (size_t i = 0; i < n; ++i)
        bent[i] = y[i] + 30.0 * x[i + n] * x[i + n];
      const double* other = gaussian ? bent.data() : response;
      Built fresh = build(family, other, nullptr, stated, nullptr, nan, nan);
      double ownAnchor = fresh.sampler->forestCalibration(0, 0).mapAnchor;
      double ownUnit = fresh.sampler->forestCalibration(0, 0).mapUnit;
      double handed =
        gaussian ? created.sampler->forestCalibration(0, 0).mapAnchor
                 : 1.5 * ownAnchor;
      Built anchored = build(family, other, nullptr, stated, nullptr, handed,
                             nan);
      check(handed != ownAnchor &&
              ulps(ownUnit, gaussian ? sampleSd(bent, nullptr) : literal, 4.0) &&
              anchored.sampler->forestCalibration(0, 0).mapAnchor == handed &&
              anchored.sampler->forestCalibration(0, 0).mapUnit == ownUnit &&
              anchored.sampler->forestCalibration(1, 2).mapUnit == ownUnit,
            "sd unit: with the anchor handed and the unit not, the unit is "
            "the one the response in force gives");
      bool divided = true;
      for (size_t c = 0; c < numChains; ++c) {
        for (size_t f = 0; f < K; ++f) {
          divided = divided &&
                    TestPeer::mapEntry(anchored.sampler->chain(c), f)
                        .nodeScaleFactor == stated[f] / ownUnit;
        }
      }
      check(divided, "sd unit: with the anchor handed and the unit not, a "
                     "stated sd is divided by the response's own unit");
      check(TestPeer::leafScale(anchored.sampler->chain(1), 1) ==
              stated[1] / ownUnit * handed /
                std::sqrt(static_cast<double>(trees[1])),
            "sd unit: with the anchor handed and the unit not, the leaf scale "
            "is that quotient on the handed anchor");
    }
  }

  // (a) over the rows in the likelihood, gaussian: rows of weight zero that
  // hold the response's extremes are not read, and where the rows in hold one
  // value every row is
  {
    std::vector<double> weights(n), extreme = y;
    for (size_t i = 0; i < n; ++i) {
      weights[i] = i % 4 == 0 ? 0.0 : 0.5 + unif();
      if (weights[i] == 0.0) extreme[i] += i % 8 == 0 ? 400.0 : -400.0;
    }
    double rowsIn = sampleSd(extreme, &weights);
    double everyRow = sampleSd(extreme, nullptr);
    Built out = build(ResponseFamily::gaussian, extreme.data(), weights.data(),
                      nullptr, nullptr, nan, nan);
    check(ulps(out.sampler->forestCalibration(0, 0).mapUnit, rowsIn, 8.0) &&
            everyRow > 10.0 * rowsIn,
          "sd unit: with rows out the unit is the sd of the rows in, far from "
          "the every-row one");
    std::vector<double> flat = extreme;
    for (size_t i = 0; i < n; ++i)
      if (weights[i] > 0.0) flat[i] = 41.0;
    Built fallback = build(ResponseFamily::gaussian, flat.data(),
                           weights.data(), nullptr, nullptr, nan, nan);
    check(ulps(fallback.sampler->forestCalibration(0, 0).mapUnit,
               sampleSd(flat, nullptr), 8.0),
          "sd unit: with the rows in at one value it is the every-row one");
  }

  // the map itself: a default's number is the default's multiple, and a
  // fixture's multiple never meets the unit
  {
    ForestStatement statement;
    statement.sd = forestSdInForce(1.0, 1.7);
    check(forestMapEntry(statement, ForestKind::levels, 1.7, 0.25, 1.0)
            .nodeScaleFactor == 1.0,
          "sd unit: a default's own number resolves to the default's multiple");
    // a held forest with no basis defaults to a multiple a unit and back need
    // not return, and its own number still resolves to it
    double held = 0.25 / 1.37, unit = 0.0;
    for (double candidate = 1.1; candidate < 40.0 && unit == 0.0;
         candidate += 0.7)
      if (held * candidate / candidate != held) unit = candidate;
    check(unit > 0.0, "sd unit: a unit the held default does not survive "
                      "exists");
    statement.sd = forestSdInForce(held, unit);
    statement.updateAmplitude = false;
    check(forestMapEntry(statement, ForestKind::none, unit, held, 1.0)
            .nodeScaleFactor == held,
          "sd unit: the held default's own number resolves to its multiple");
    statement.updateAmplitude = true;
    statement.amplitudeDf = 1.0;
    statement.sd = nan;
    statement.sdMultiple = 1.25;
    check(forestMapEntry(statement, ForestKind::none, nan, 0.25, 1.0)
            .nodeScaleFactor == 1.25,
          "sd unit: a multiple of the anchor is taken as it is");
  }

  // (f) the two throws: an sd with no unit to read it in, which only a
  // handed unit of 0 reaches now that a response with no spread has one, and
  // an sd that is not positive and finite
  {
    const double stated[K] = {0.9, nan, nan};
    bool noUnit = false, created = false;
    try {
      build(ResponseFamily::gaussian, y.data(), nullptr, stated, nullptr, nan,
            0.0);
    } catch (const ForestSdUnitError&) {
      noUnit = true;
    }
    try {
      Built none = build(ResponseFamily::gaussian, y.data(), nullptr, nullptr,
                         nullptr, nan, 0.0);
      created = none.sampler->forestCalibration(0, 0).mapUnit == 0.0 &&
                !none.sampler->setForestMapSd(0, 0.9);
    } catch (const std::exception&) {
    }
    check(noUnit && created,
          "sd unit: an sd stated against a unit of 0 throws, and the "
          "same response stating none is created and refuses the write");
    for (double bad : {0.0, -2.0, std::numeric_limits<double>::infinity()}) {
      const double invalid[K] = {nan, bad, nan};
      bool thrown = false;
      try {
        build(ResponseFamily::gaussian, y.data(), nullptr, invalid, nullptr,
              nan, nan);
      } catch (const std::invalid_argument&) {
        thrown = true;
      }
      check(thrown, "sd unit: an sd that is not positive and finite throws");
    }
  }
  printf("ok: forest sd in the response's units\n");
}

/// The calibration map's PRODUCT: a forest's node scale is
/// nodeScaleFactor * s, and under a latent family
/// forestCalibration reports it exactly - fitScale is 1 and priorScale's
/// sqrt(m) cancels the map's, so the reported number IS the map's node scale
/// rather than a transform of it. A basis multiplies the forest as it is
/// given: no basis's units enter the product.
///
/// The fixture states each forest as the engine is handed it: forest 0 has no
/// basis and states its half-Cauchy median, forests 1 to 3 a basis each (one
/// numeric column of 3s, a two-level block of 5s, a two-level block whose
/// rows are (3.6, 4.8)) and the multiple of s their node scale carries. The
/// stated multiples {2.5, 0.4, 1.75}, the median 1.5 and the variances are
/// distinct and none is 1. Tree counts differ per forest, so the sqrt(m)
/// cancellation is read per forest rather than off forest 0's.
///
/// BOTH latent families, because probit ALONE CANNOT SEE A DROPPED ANCHOR:
/// s = 1 there, so factor * s and factor are the same number. Under logistic they differ by 81 percent.
static void testBCFCalibrationMap() {
  const size_t n = 24, p = 2;
  std::vector<double> x(n * p), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) y[i] = i % 2 == 0 ? 1.0 : 0.0;

  std::vector<double> b0(n, 3.0), b1(2 * n, 0.0), b2(2 * n);
  for (size_t i = 0; i < n; ++i) {
    b1[2 * i + i % 2] = 5.0;
    b2[2 * i] = 3.6;
    b2[2 * i + 1] = 4.8;
  }
  // a column of zeros, which a numeric forest stating its size takes
  std::vector<double> zeros(n, 0.0);

  const size_t K = 4;
  const double factors[K] = {1.0, 2.5, 0.4, 1.75};
  // the amplitude prior each forest carries, EXCLUSIVE per forest: forest 0
  // takes the half-Cauchy scale mixture and reports a NaN variance, the
  // others a fixed variance and a NaN scale, 1 for the numeric column and
  // 1/2 for a level, each over 0.674^2, so a reader wired to the wrong member
  // of the pair cannot pass.
  const double multipleNone = 1.5;
  const double quartile = 0.674 * 0.674;
  const double variances[K] = {0.0, 1.0 / quartile, 0.5 / quartile,
                               0.5 / quartile};
  const size_t trees[K] = {30, 15, 40, 25};
  const double* bases[K] = {nullptr, b0.data(), b1.data(), b2.data()};
  const size_t widths[K] = {1, 1, 2, 2};
  const ForestKind kinds[K] = {ForestKind::none, ForestKind::numeric,
                               ForestKind::levels, ForestKind::levels};

  const ResponseFamily families[2] = {ResponseFamily::probit,
                                      ResponseFamily::logistic};
  for (ResponseFamily family : families) {
    const double s = family == ResponseFamily::probit
                       ? 1.0
                       : std::numbers::pi / std::sqrt(3.0);
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 9310);
    SamplerOptions options;
    options.numChains = 1;

    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(K);
    for (size_t f = 0; f < K; ++f) {
      spec.forests[f].forest.numTrees = trees[f];
      spec.forests[f].kind = kinds[f];
      spec.forests[f].basis = bases[f];
      spec.forests[f].numBasisColumns = widths[f];
      spec.forests[f].sdMultiple = f == 0 ? multipleNone : factors[f];
    }
    spec.forests[0].amplitudeDf = 1.0;
    std::unique_ptr<SamplerBase> sampler =
      createAmplitudeSampler(x.data(), y.data(), n, p, nullptr, nullptr, 1.0,
                             3.0, 0.37804942330213542, options, spec, &rng);
    check(sampler != nullptr, "calibration map: the K = 4 fixture builds");
    if (sampler != nullptr) {
      for (size_t f = 0; f < K; ++f) {
        ForestCalibration calibration = sampler->forestCalibration(0, f);
        checkNear(calibration.priorScale,
                  (f == 0 ? multipleNone : factors[f]) * s, 1.0e-12,
                  "calibration map: the reported scale is the map's product, "
                  "whatever the basis's units");
        // and what makes that read exact rather than up to a transform
        check(calibration.responseScale == 1.0 && calibration.k == 1.0,
              "calibration map: a latent family reports the identity transform "
              "and k pinned at one");
        // a forest stating a multiple takes no scale from its column
        check(std::isnan(calibration.basisScale) &&
                calibration.mapAnchor == s,
              "calibration map: a stated forest holds no scale, and every "
              "forest the anchor");
        // and the amplitude prior, in whichever of its two exclusive spellings
        // the forest carries
        if (f == 0)
          check(calibration.amplitudePriorScale == 1.0 &&
                  std::isnan(calibration.amplitudePriorVariance),
                "calibration map: a scale-mixture forest reports its "
                "half-Cauchy scale, 1, and no variance");
        else
          check(calibration.amplitudePriorVariance == variances[f] &&
                  std::isnan(calibration.amplitudePriorScale),
                "calibration map: a fixed-variance forest reports its variance "
                "and no half-Cauchy median");
      }
    }

    ext_rng* zeroRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(zeroRng, 9311);
    AmplitudeSpec zeroSpec;
    zeroSpec.family = family;
    zeroSpec.forests.resize(2);
    zeroSpec.forests[0].forest.numTrees = 20;
    zeroSpec.forests[1].forest.numTrees = 10;
    zeroSpec.forests[1].sdMultiple = 0.9;
    zeroSpec.forests[1].kind = ForestKind::numeric;
    zeroSpec.forests[1].basis = zeros.data();
    std::unique_ptr<SamplerBase> zero = createAmplitudeSampler(
      x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0, 0.37804942330213542,
      options, zeroSpec, &zeroRng);
    check(zero != nullptr &&
            std::fabs(zero->forestCalibration(0, 1).priorScale - 0.9 * s) <=
              1e-14 * s,
          "calibration map: a numeric column of zeros that states its size "
          "builds and reports a finite scale");
    ext_rng_destroy(zeroRng);
    ext_rng_destroy(rng);
  }
  printf("ok: BCF calibration map product\n");
}

// Chain::fitsWithoutOffset against a hand-built fitScale * combined +
// fitShift, and the recorded training write against that plus the offset.
// SINGLE-FOREST necessarily: combinedFits stays private and the public
// forestTotalFits equals it only off a combiner (the BCF leg of this gate is
// the R recombination cell). This is one of the two ARITHMETIC gates - the R
// identity cells cannot see inside the accessor, since the storeSample
// refactor puts both sides of their identity on it - so the fixture carries a
// NON-UNIT response range: at fitScale == 1 an accessor returning the internal
// scale would pass here.
static void testFitsWithoutOffset() {
  // a local stream, so adding this test shifts neither the shared runif01()
  // state nor the shared rng the hardcoded values downstream depend on
  std::uint64_t state = 20260815u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };

  const size_t n = 200, p = 3, numChains = 2, numTrees = 25;
  std::vector<double> x(n * p), y(n), offset(n);
  for (double& v : x) v = unif();
  for (size_t i = 0; i < n; ++i) {
    y[i] = 100.0 + 40.0 * x[i] + 20.0 * x[i + n] + 2.0 * (unif() - 0.5);
    offset[i] = 3.0 * (unif() - 0.5);
  }

  ext_rng* rngs[numChains];
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 4400 + static_cast<std::uint32_t>(c));
  }

  SamplerOptions options;
  options.numTrees = numTrees;
  options.numChains = numChains;
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, offset.data(),
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, rngs);

  std::vector<double> trainingFits(n * numChains);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(5, 1, results);

  check(std::fabs(sampler.fitScale() - 1.0) > 0.1,
        "fitsWithoutOffset: the fixture's response scale is not 1");

  std::vector<double> totals(n), actual(n);
  for (size_t c = 0; c < numChains; ++c) {
    ForestCalibration calibration = sampler.forestCalibration(c, 0);
    sampler.forestTotalFits(c, 0, totals.data());
    check(sampler.fitsWithoutOffset(c, actual.data()),
          "fitsWithoutOffset: a single-location sampler reports");
    bool matchesArithmetic = true, matchesRecorded = true;
    for (size_t i = 0; i < n; ++i) {
      double expected =
        calibration.responseScale * totals[i] + calibration.responseShift;
      if (actual[i] != expected) matchesArithmetic = false;
      if (trainingFits[i + c * n] != expected + offset[i])
        matchesRecorded = false;
    }
    check(matchesArithmetic,
          "fitsWithoutOffset: response scale times the combined fit, shifted");
    check(matchesRecorded,
          "fitsWithoutOffset: the recorded training write is it plus offset");
  }

  for (size_t c = 0; c < numChains; ++c) ext_rng_destroy(rngs[c]);
  printf("ok: fitsWithoutOffset (scale %.4f)\n", sampler.fitScale());
}

/// A Student-t coefficient (ForestStatement::amplitudeDf). The map: a forest
/// stating no df resolves as it always has; a drawn forest with a basis
/// stating nu keeps its node scale and variance kappa and takes the mixture
/// scale sqrt(kappa) z_.75 / t_nu,.75; one with no basis takes its median over
/// t_nu,.75, and at nu = 1 the unstated entry itself; a held forest ignores a
/// df; a df below 1 or not finite throws. The draw: one inverse-gamma v a
/// block, IG((nu + q) / 2, (nu c^2 + |a|^2) / 2), replayed off the stream, v
/// starting at kappa. The state: v rides where the recipient mixes.
static void testForestAmplitudeStudent() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double zQuartile = 0.6744897501960817, tQuartile3 = 0.76489232840434518;
  auto sameEntry = [](const ForestMapEntry& x, const ForestMapEntry& y) {
    const ForestAmplitudePrior &a = x.amplitudePrior, &b = y.amplitudePrior;
    return x.nodeScaleFactor == y.nodeScaleFactor &&
           x.sdMultiple == y.sdMultiple && a.variance == b.variance &&
           a.mixtureScale == b.mixtureScale && a.update == b.update &&
           std::isnan(a.mixtureDf) == std::isnan(b.mixtureDf) &&
           (std::isnan(a.mixtureDf) || a.mixtureDf == b.mixtureDf);
  };
  auto entryOf = [](ForestKind kind, bool held, double df) {
    ForestStatement statement;
    statement.updateAmplitude = !held;
    statement.amplitudeDf = df;
    return forestMapEntry(statement, kind, 1.3, 0.25, 0.8);
  };

  // ---- the map ----
  const ForestKind kinds[3] = {ForestKind::none, ForestKind::levels,
                               ForestKind::numeric};
  for (ForestKind kind : kinds) {
    for (bool held : {false, true}) {
      ForestMapEntry unstated = entryOf(kind, held, nan);
      // field by field; a forest with no basis stating no df is held, whatever
      // its statement of the amplitude says
      double multiple = kind == ForestKind::numeric ? 1.0 / 0.8
                        : kind == ForestKind::levels ? 1.0
                                                     : 0.25;
      bool drawn = kind != ForestKind::none && !held;
      double quartile = drawn ? 0.674 : 1.0;
      check(unstated.sdMultiple == multiple &&
              unstated.nodeScaleFactor == multiple &&
              unstated.amplitudePrior.update == drawn &&
              unstated.amplitudePrior.variance ==
                (kind == ForestKind::levels ? 0.5 : 1.0) /
                  (quartile * quartile) &&
              unstated.amplitudePrior.mixtureScale == 0.0 &&
              std::isnan(unstated.amplitudePrior.mixtureDf),
            "student: a forest stating no df resolves to its kind's entry");
      if (held)
        check(sameEntry(entryOf(kind, true, 3.0), unstated),
              "student: a held forest ignores a df");
    }
  }
  for (ForestKind kind : {ForestKind::levels, ForestKind::numeric}) {
    ForestMapEntry unstated = entryOf(kind, false, nan);
    double root = kind == ForestKind::levels ? std::sqrt(0.5) : 1.0;
    for (double nu : {1.0, 3.0}) {
      ForestMapEntry stated = entryOf(kind, false, nu);
      check(stated.nodeScaleFactor == unstated.nodeScaleFactor &&
              stated.amplitudePrior.variance ==
                unstated.amplitudePrior.variance &&
              stated.amplitudePrior.mixtureDf == nu,
            "student: a forest with a basis keeps its node scale and starts v "
            "at the normal's variance");
    }
    checkNear(entryOf(kind, false, 1.0).amplitudePrior.mixtureScale,
              root * zQuartile / 0.674, 1e-15,
              "student: at df 1 the scale is sqrt(kappa) z_.75 / 0.674");
    checkNear(entryOf(kind, false, 3.0).amplitudePrior.mixtureScale,
              root * 0.88181006025141628 / 0.674, 1e-12,
              "student: at df 3 the scale is sqrt(kappa) z_.75 / t_3,.75 / "
              "0.674");
  }
  // The t quartile at df 1 is 1, but R's qt reaches it through the C
  // library's tanpi where there is one, and glibc's tanpi(1/4) is 1 ulp
  // under 1: the exact claim is on the map's own arithmetic, against the
  // quartile the library gives.
  check(entryOf(ForestKind::numeric, false, 1.0).amplitudePrior.mixtureScale ==
          zQuartile / ext_quantileOfStudentT(0.75, 1.0) / 0.674,
        "student: the median matched is the normal's own quartile over the "
        "library's t quartile, to the last place");
  {
    ForestMapEntry one = entryOf(ForestKind::none, false, 1.0);
    check(one.amplitudePrior.update && one.nodeScaleFactor == 0.25 &&
            one.amplitudePrior.mixtureScale == 1.0 &&
            std::isnan(one.amplitudePrior.mixtureDf),
          "student: df 1 on a forest with no basis draws, its trees at the leaf "
          "prior's size and the coefficient's median 1, with no df to carry");
  }
  {
    ForestMapEntry three = entryOf(ForestKind::none, false, 3.0);
    check(three.nodeScaleFactor == 0.25 &&
            three.amplitudePrior.variance == 1.0 / (0.25 * 0.25) &&
            three.amplitudePrior.mixtureDf == 3.0,
          "student: a forest with no basis has its leaf scale at its sd");
    checkNear(three.amplitudePrior.mixtureScale, 1.0 / tQuartile3, 1e-12,
              "student: a forest with no basis has the scale one over "
              "t_nu,.75");
  }
  for (double bad : {0.0, -1.0, 0.5, -inf}) {
    for (ForestKind kind : kinds) {
      bool thrown = false;
      try {
        entryOf(kind, false, bad);
      } catch (const std::invalid_argument&) {
        thrown = true;
      }
      check(thrown, "student: a df below 1 throws");
    }
  }

  // ---- the draw, replayed off the stream ----
  // bcf's shape with both forests stating df 3: a and its v, then (b0, b1),
  // whose indicator basis makes the block two scalar draws, and their one v
  {
    const size_t n = 40;
    std::vector<double> xDummy(n, 0.0);
    ColumnStore data;
    built(data.build(xDummy.data(), n, 1, 100));
    std::vector<double> z(n), y(n), w(n), mu(n), tau(n);
    for (size_t i = 0; i < n; ++i) {
      z[i] = i % 3 == 0 ? 1.0 : 0.0;
      y[i] = static_cast<double>(i % 9) - 4.0;
      w[i] = 1.0 + static_cast<double>(i % 3);
      mu[i] = 0.25 * (static_cast<double>(i % 5) - 2.0);
      tau[i] = 0.5 * (2.0 - static_cast<double>(i % 4));
    }
    const double nu = 3.0, sigma = 1.5;
    AmplitudeSpec spec;
    spec.z = z.data();
    std::vector<ForestSpec> forests = expandForestSpecs(spec);
    std::vector<ForestAmplitudePrior> priors(2);
    for (size_t f = 0; f < 2; ++f) {
      forests[f].amplitudeDf = nu;
      priors[f] = forestMapEntry(forests[f], forests[f].kind, nan, 0.25, 1.0)
                    .amplitudePrior;
    }
    AmplitudeForestCombiner<ConstantGaussianLeaf> combiner(data, spec, priors);
    std::vector<Forest<ConstantGaussianLeaf>> fits(2);
    fits[0].totalFits = mu;
    fits[1].totalFits = tau;

    ChainStateData start;
    combiner.serializeGlue(start);
    check(start.amplitudeVariances[0] == priors[0].variance &&
            start.amplitudeVariances[1] == priors[1].variance,
          "student: v starts at the variance the map gives the block");

    double worst = 0.0;
    double invSigmaSq = 1.0 / (sigma * sigma);
    for (unsigned int sweep = 0; sweep < 6; ++sweep) {
      ChainStateData before;
      combiner.serializeGlue(before);
      ext_rng* rng = makeSeamRng(4100u + sweep);
      combiner.drawGlue(rng, sigma, y.data(), w.data(), fits, nullptr);
      ext_rng_destroy(rng);
      ChainStateData out;
      combiner.serializeGlue(out);

      ext_rng* replay = makeSeamRng(4100u + sweep);
      double aPrec = 1.0 / before.amplitudeVariances[0], aNum = 0.0;
      for (size_t i = 0; i < n; ++i) {
        double r = y[i] - (z[i] != 0.0 ? before.b1 : before.b0) * tau[i];
        aPrec += w[i] * mu[i] * mu[i] * invSigmaSq;
        aNum += w[i] * mu[i] * r * invSigmaSq;
      }
      double a = aNum / aPrec +
                 ext_rng_simulateStandardNormal(replay) / std::sqrt(aPrec);
      double cA = priors[0].mixtureScale, cB = priors[1].mixtureScale;
      double vA = 1.0 / ext_rng_simulateGamma(
                          replay, 0.5 * (nu + 1.0),
                          1.0 / (0.5 * a * a + 0.5 * nu * cA * cA));
      double p0 = 1.0 / before.amplitudeVariances[1], p1 = p0;
      double num0 = 0.0, num1 = 0.0;
      for (size_t i = 0; i < n; ++i) {
        double r = y[i] - a * mu[i];
        double prec = w[i] * tau[i] * tau[i] * invSigmaSq;
        double num = w[i] * tau[i] * r * invSigmaSq;
        if (z[i] != 0.0) { p1 += prec; num1 += num; }
        else { p0 += prec; num0 += num; }
      }
      double b0 =
        num0 / p0 + ext_rng_simulateStandardNormal(replay) / std::sqrt(p0);
      double b1 =
        num1 / p1 + ext_rng_simulateStandardNormal(replay) / std::sqrt(p1);
      double vB = 1.0 / ext_rng_simulateGamma(
                          replay, 0.5 * (nu + 2.0),
                          1.0 / (0.5 * (b0 * b0 + b1 * b1) +
                                 0.5 * nu * cB * cB));
      ext_rng_destroy(replay);
      auto gap = [](double got, double want) {
        return std::fabs(got - want) / std::max(std::fabs(want), 1e-300);
      };
      worst = std::max({worst, gap(out.a, a), gap(out.amplitudeVariances[0], vA),
                        gap(out.b0, b0), gap(out.b1, b1),
                        gap(out.amplitudeVariances[1], vB)});
    }
    check(worst < 1e-12,
          "student: each v is IG((nu + q) / 2, (nu c^2 + |a|^2) / 2), one a "
          "block, off the stream in the sweep's order");

    // the heaviest tail stays finite over a long run
    std::vector<ForestAmplitudePrior> cauchy = priors;
    for (size_t f = 0; f < 2; ++f) {
      forests[f].amplitudeDf = 1.0;
      cauchy[f] = forestMapEntry(forests[f], forests[f].kind, nan, 0.25, 1.0)
                    .amplitudePrior;
    }
    AmplitudeForestCombiner<ConstantGaussianLeaf> heavy(data, spec, cauchy);
    ext_rng* rng = makeSeamRng(4200u);
    bool finite = true;
    for (size_t sweep = 0; sweep < 10000 && finite; ++sweep) {
      heavy.drawGlue(rng, sigma, y.data(), w.data(), fits, nullptr);
      ChainStateData out;
      heavy.serializeGlue(out);
      for (double value : out.amplitudes) finite &= std::isfinite(value);
      for (double value : out.amplitudeVariances)
        finite &= std::isfinite(value) && value > 0.0;
    }
    ext_rng_destroy(rng);
    check(finite, "student: at df 1, 10000 sweeps leave every a and v finite");
  }

  // ---- the sampler: K = 3, a forest with no basis, a factor, a number ----
  const size_t n = 60, p = 2, K = 3;
  std::vector<double> x(n * p), y(n), levels(2 * n), numbers(n);
  std::uint64_t state = 20261029u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  for (double& value : x) value = unif();
  for (size_t i = 0; i < n; ++i) {
    bool treated = unif() < 0.5;
    levels[2 * i] = treated ? 0.0 : 1.0;
    levels[2 * i + 1] = treated ? 1.0 : 0.0;
    numbers[i] = 4.0 * unif() - 1.0;
    y[i] = std::sin(3.0 * x[i]) + (treated ? 0.8 : 0.0) +
           0.5 * numbers[i] * x[i + n] + 0.3 * (unif() - 0.5);
  }
  auto build = [&](const double* dfs, const bool* held, unsigned int seed,
                   ext_rng** rng) {
    *rng = makeSeamRng(seed);
    SamplerOptions options;
    options.numChains = 1;
    AmplitudeSpec spec;
    spec.forests.resize(K);
    const double* bases[K] = {nullptr, levels.data(), numbers.data()};
    const ForestKind forestKinds[K] = {ForestKind::none, ForestKind::levels,
                                       ForestKind::numeric};
    const size_t widths[K] = {1, 2, 1};
    for (size_t f = 0; f < K; ++f) {
      spec.forests[f].forest.numTrees = 12;
      spec.forests[f].kind = forestKinds[f];
      spec.forests[f].basis = bases[f];
      spec.forests[f].numBasisColumns = widths[f];
      if (dfs != nullptr) spec.forests[f].amplitudeDf = dfs[f];
      if (held != nullptr) spec.forests[f].updateAmplitude = !held[f];
    }
    return createAmplitudeSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.37804942330213542, options, spec,
                                  rng);
  };
  auto draw = [&](SamplerBase& sampler, size_t sweeps) {
    std::vector<double> sigma(sweeps), fits(n * sweeps);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();
    sampler.run(0, sweeps, results);
    std::vector<double> amplitudes(sampler.shape().numAmplitudes);
    sampler.capabilities().amplitudeCoupling->amplitudes(0, amplitudes.data());
    fits.insert(fits.end(), sigma.begin(), sigma.end());
    fits.insert(fits.end(), amplitudes.begin(), amplitudes.end());
    return fits;
  };
  {
    const double one[K] = {1.0, nan, nan};
    ext_rng *rngA = nullptr, *rngB = nullptr;
    auto unstated = build(nullptr, nullptr, 77u, &rngA);
    auto stated = build(one, nullptr, 77u, &rngB);
    check(unstated != nullptr && stated != nullptr &&
            draw(*unstated, 30) != draw(*stated, 30),
          "student: df 1 on a forest with no basis draws where the unstated "
          "fixture holds");
    std::vector<double> amplitudes(unstated->shape().numAmplitudes);
    unstated->capabilities().amplitudeCoupling->amplitudes(0,
                                                           amplitudes.data());
    check(amplitudes[0] == 1.0 && unstated->forestCalibration(0, 0).amplitudeHeld,
          "student: the forest stating no df held its 1 through the sweeps");
    check(std::isnan(unstated->forestCalibration(0, 0).amplitudeDf) &&
            stated->forestCalibration(0, 0).amplitudeDf == 1.0,
          "student: the calibration reports a stated df 1 and NaN for none");
    ext_rng_destroy(rngA);
    ext_rng_destroy(rngB);
  }
  {
    const double dfs[K] = {3.0, 3.0, 1.0};
    const bool held[K] = {false, false, true};
    ext_rng* rng = nullptr;
    auto sampler = build(dfs, held, 78u, &rng);
    bool reads = sampler != nullptr;
    for (size_t f = 0; reads && f < K; ++f) {
      ForestCalibration calibration = sampler->forestCalibration(0, f);
      if (f < 2)
        reads &= calibration.amplitudeDf == 3.0 &&
                 calibration.amplitudePriorScale > 0.0 &&
                 std::isnan(calibration.amplitudePriorVariance);
      else
        reads &= std::isnan(calibration.amplitudeDf) &&
                 std::isnan(calibration.amplitudePriorScale) &&
                 calibration.amplitudePriorVariance == 1.0;
    }
    if (reads)
      checkNear(sampler->forestCalibration(0, 1).amplitudePriorScale,
                std::sqrt(0.5) * 0.88181006025141628 / 0.674, 1e-12,
                "student: the calibration reports the mixture scale");
    check(reads, "student: the calibration reports the stated df and the "
                 "mixture scale, NaN on a held forest");
    ext_rng_destroy(rng);
  }

  // ---- the state ----
  {
    const double student[K] = {nan, 3.0, 3.0};
    ext_rng *rngD = nullptr, *rngR = nullptr, *rngN = nullptr;
    auto donor = build(student, nullptr, 79u, &rngD);
    auto recipient = build(student, nullptr, 80u, &rngR);
    auto normal = build(nullptr, nullptr, 81u, &rngN);
    draw(*donor, 25);
    draw(*recipient, 5);
    draw(*normal, 25);
    SamplerStateData fromStudent, fromNormal, read;
    donor->getState(fromStudent);
    normal->getState(fromNormal);
    const std::vector<double>& vDonor = fromStudent.chains[0].amplitudeVariances;
    check(vDonor[1] != 0.5 / (0.674 * 0.674) &&
            vDonor[2] != 1.0 / (0.674 * 0.674),
          "student: the donor's v has moved off its start");

    check(recipient->setState(fromStudent, nullptr), "student: a state "
                                                     "installs");
    recipient->getState(read);
    check(read.chains[0].amplitudeVariances == vDonor,
          "student: a restore carries v on a student forest");

    check(recipient->setState(fromNormal, nullptr), "student: a normal "
                                                    "state installs");
    recipient->getState(read);
    check(read.chains[0].amplitudeVariances[1] == 0.5 / (0.674 * 0.674) &&
            read.chains[0].amplitudeVariances[2] == 1.0 / (0.674 * 0.674),
          "student: a normal donor's variance installs as v");

    check(normal->setState(fromStudent, nullptr), "student: a student state "
                                                  "installs on a normal one");
    normal->getState(read);
    check(read.chains[0].amplitudeVariances[1] == 0.5 / (0.674 * 0.674) &&
            read.chains[0].amplitudeVariances[2] == 1.0 / (0.674 * 0.674),
          "student: a student donor's v does not reach a normal recipient");
    ext_rng_destroy(rngD);
    ext_rng_destroy(rngR);
    ext_rng_destroy(rngN);
  }
  printf("ok: a Student-t coefficient\n");
}

/// The calibration map's rule on every kind: the trees carry the forest's sd, a
/// drawn coefficient is a multiplier with prior median 1 whose prior does not
/// read the sd, its start is set once, at creation, and a live write moves the
/// trees' scale and nothing drawn. And forest(amplitude = normal()) on a forest
/// with no basis, stated to the engine as a df of +inf.
static void testForestAmplitudeNormal() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double c = 0.674, z = 0.6744897501960817, t3 = 0.76489232840434518;
  const double unit = 1.3, leafSize = 0.25, basisScale = 0.8;
  auto sameEntry = [](const ForestMapEntry& x, const ForestMapEntry& y) {
    const ForestAmplitudePrior &a = x.amplitudePrior, &b = y.amplitudePrior;
    return x.nodeScaleFactor == y.nodeScaleFactor &&
           x.sdMultiple == y.sdMultiple && x.startScale == y.startScale &&
           a.variance == b.variance && a.mixtureScale == b.mixtureScale &&
           a.update == b.update &&
           std::isnan(a.mixtureDf) == std::isnan(b.mixtureDf) &&
           (std::isnan(a.mixtureDf) || a.mixtureDf == b.mixtureDf);
  };
  auto entryAt = [&](ForestKind kind, bool held, double df, double sd) {
    ForestStatement statement;
    statement.updateAmplitude = !held;
    statement.amplitudeDf = df;
    statement.sd = sd;
    return forestMapEntry(statement, kind, unit, leafSize, basisScale);
  };
  auto entryOf = [&](ForestKind kind, bool held, double df) {
    return entryAt(kind, held, df, nan);
  };

  // ---- the map: every row, by what the rule says and not by the code ----
  for (double sd : {nan, 0.91}) {
    const bool stated = !std::isnan(sd);
    const double none = stated ? sd / unit : leafSize;
    const double levels = stated ? sd / unit : 1.0;
    const double numeric = stated ? sd / unit : 1.0 / basisScale;
    // held, on each kind: the trees at m, the kind's variance, no mixture, no
    // start scale, whatever df is stated
    for (double df : {nan, 3.0, inf}) {
      ForestMapEntry row = entryAt(ForestKind::none, true, df, sd);
      check(row.nodeScaleFactor == none && !row.amplitudePrior.update &&
              row.amplitudePrior.variance == 1.0 &&
              row.amplitudePrior.mixtureScale == 0.0 && row.startScale == 1.0,
            "map: a held forest with no basis");
      row = entryAt(ForestKind::levels, true, df, sd);
      check(row.nodeScaleFactor == levels && !row.amplitudePrior.update &&
              row.amplitudePrior.variance == 0.5 &&
              row.amplitudePrior.mixtureScale == 0.0 && row.startScale == 1.0,
            "map: a held factor");
      row = entryAt(ForestKind::numeric, true, df, sd);
      check(row.nodeScaleFactor == numeric && !row.amplitudePrior.update &&
              row.amplitudePrior.variance == 1.0 &&
              row.amplitudePrior.mixtureScale == 0.0 && row.startScale == 1.0,
            "map: a held numeric forest");
    }
    // a forest with no basis stating no df is held whatever it says
    check(!entryAt(ForestKind::none, false, nan, sd).amplitudePrior.update,
          "map: no basis and no df is held");
    // a basis forest, drawn: the trees at m, 0.674 in the prior and the start
    for (double df : {nan, inf}) {
      ForestMapEntry row = entryAt(ForestKind::levels, false, df, sd);
      check(row.nodeScaleFactor == levels && row.amplitudePrior.update &&
              row.amplitudePrior.variance == 0.5 / (0.674 * 0.674) &&
              row.amplitudePrior.mixtureScale == 0.0 &&
              std::isnan(row.amplitudePrior.mixtureDf) &&
              row.startScale == 1.0 / 0.674,
            "map: a drawn factor");
      row = entryAt(ForestKind::numeric, false, df, sd);
      check(row.nodeScaleFactor == numeric && row.amplitudePrior.update &&
              row.amplitudePrior.variance == 1.0 / (0.674 * 0.674) &&
              row.amplitudePrior.mixtureScale == 0.0 &&
              std::isnan(row.amplitudePrior.mixtureDf) &&
              row.startScale == 1.0 / 0.674,
            "map: a drawn numeric forest");
    }
    for (double nu : {1.0, 3.0}) {
      const double t = nu == 1.0 ? 1.0 : t3;
      ForestMapEntry row = entryAt(ForestKind::levels, false, nu, sd);
      check(row.nodeScaleFactor == levels &&
              row.amplitudePrior.variance == 0.5 / (0.674 * 0.674) &&
              row.amplitudePrior.mixtureDf == nu &&
              row.startScale == 1.0 / 0.674,
            "map: a factor under student(df)");
      checkNear(row.amplitudePrior.mixtureScale, std::sqrt(0.5) * z / t / 0.674,
                1e-12, "map: a factor's mixture scale");
      row = entryAt(ForestKind::numeric, false, nu, sd);
      check(row.nodeScaleFactor == numeric &&
              row.amplitudePrior.variance == 1.0 / (0.674 * 0.674) &&
              row.amplitudePrior.mixtureDf == nu &&
              row.startScale == 1.0 / 0.674,
            "map: a numeric forest under student(df)");
      checkNear(row.amplitudePrior.mixtureScale, z / t / 0.674, 1e-12,
                "map: a numeric forest's mixture scale");
    }
    // no basis: the normal's exact quartile, the median exactly 1
    {
      ForestMapEntry row = entryAt(ForestKind::none, false, inf, sd);
      check(row.nodeScaleFactor == none && row.amplitudePrior.update &&
              row.amplitudePrior.variance == 1.0 / (z * z) &&
              row.amplitudePrior.mixtureScale == 0.0 &&
              std::isnan(row.amplitudePrior.mixtureDf) &&
              row.startScale == 1.0 / none,
            "map: no basis under the normal");
      row = entryAt(ForestKind::none, false, 1.0, sd);
      check(row.nodeScaleFactor == none && row.amplitudePrior.update &&
              row.amplitudePrior.variance == 1.0 / (none * none) &&
              row.amplitudePrior.mixtureScale == 1.0 &&
              std::isnan(row.amplitudePrior.mixtureDf) &&
              row.startScale == 1.0 / none,
            "map: no basis at df 1, the half-Cauchy");
      row = entryAt(ForestKind::none, false, 3.0, sd);
      check(row.nodeScaleFactor == none && row.amplitudePrior.update &&
              row.amplitudePrior.variance == 1.0 / (none * none) &&
              row.amplitudePrior.mixtureDf == 3.0 &&
              row.startScale == 1.0 / none,
            "map: no basis at df 3");
      checkNear(row.amplitudePrior.mixtureScale, 1.0 / t3, 1e-12,
                "map: no basis at df 3, one over the t's quartile");
    }
  }
  // no field of a drawn entry's prior moves with sd: only v's start and the
  // start scale read it, and on a basis forest neither does
  for (double df : {inf, 1.0, 3.0}) {
    ForestMapEntry at = entryAt(ForestKind::none, false, df, 0.91);
    ForestMapEntry other = entryAt(ForestKind::none, false, df, 4.2);
    check(at.amplitudePrior.mixtureScale == other.amplitudePrior.mixtureScale &&
            at.startScale != other.startScale,
          "map: no basis, the prior's scale does not read the sd");
    if (df == inf)
      check(at.amplitudePrior.variance == other.amplitudePrior.variance,
            "map: no basis, the normal's variance does not read the sd");
  }
  for (ForestKind kind : {ForestKind::levels, ForestKind::numeric}) {
    for (double df : {nan, inf, 3.0}) {
      ForestMapEntry at = entryAt(kind, false, df, 0.91);
      ForestMapEntry other = entryAt(kind, false, df, 4.2);
      check(at.nodeScaleFactor != other.nodeScaleFactor &&
              at.amplitudePrior.variance == other.amplitudePrior.variance &&
              at.amplitudePrior.mixtureScale ==
                other.amplitudePrior.mixtureScale &&
              at.startScale == other.startScale,
            "map: a basis forest's coefficient reads nothing of the sd");
    }
  }

  // ---- the normal's code ----
  for (ForestKind kind : {ForestKind::levels, ForestKind::numeric}) {
    check(sameEntry(entryOf(kind, false, inf), entryOf(kind, false, nan)),
          "normal: a basis keeps its own entry, 0.674 and not the quartile");
    check(sameEntry(entryAt(kind, false, inf, 0.91),
                    entryAt(kind, false, nan, 0.91)),
          "normal: a basis keeps its own entry at a stated sd");
  }
  for (ForestKind kind :
       {ForestKind::none, ForestKind::levels, ForestKind::numeric})
    check(sameEntry(entryOf(kind, true, inf), entryOf(kind, true, nan)),
          "normal: a held forest ignores it");
  for (double bad : {-inf, 0.0, 0.5, -1.0}) {
    for (ForestKind kind :
         {ForestKind::none, ForestKind::levels, ForestKind::numeric}) {
      bool thrown = false;
      try {
        entryOf(kind, false, bad);
      } catch (const std::invalid_argument&) {
        thrown = true;
      }
      check(thrown, "normal: what is refused");
    }
  }

  // ---- the sampler's fixture ----
  const size_t n = 60, p = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), levels(2 * n), numbers(n),
    ones(n, 1.0);
  std::uint64_t state = 20261031u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  for (double& value : x) value = unif();
  for (size_t i = 0; i < n; ++i) {
    bool treated = unif() < 0.5;
    levels[2 * i] = treated ? 0.0 : 1.0;
    levels[2 * i + 1] = treated ? 1.0 : 0.0;
    numbers[i] = 4.0 * unif() - 1.0;
    y[i] = std::sin(3.0 * x[i]) + (treated ? 0.8 : 0.0) +
           0.5 * numbers[i] * x[i + n] + 0.3 * (unif() - 0.5);
    yBinary[i] = y[i] > 0.6 ? 1.0 : 0.0;
  }
  struct Stated {
    ForestKind kind;
    bool held;
    double df, multiple;
  };
  using Sampler = ConstantLeafSampler;
  struct Built {
    std::unique_ptr<Sampler> sampler;
    std::vector<ext_rng*> rngs;
    Built() = default;
    Built(Built&&) = default;
    ~Built() {
      if (!rngs.empty()) destroyDrawRngs(rngs);
    }
  };
  auto build = [&](ResponseFamily family, const std::vector<Stated>& stated,
                   unsigned seed, size_t numTrees = 12,
                   const double* numericBasis = nullptr) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(stated.size());
    for (size_t f = 0; f < stated.size(); ++f) {
      ForestSpec& forest = spec.forests[f];
      forest.forest.numTrees = numTrees;
      forest.kind = stated[f].kind;
      if (stated[f].kind == ForestKind::levels) {
        forest.basis = levels.data();
        forest.numBasisColumns = 2;
      } else if (stated[f].kind == ForestKind::numeric) {
        forest.basis = numericBasis != nullptr ? numericBasis : numbers.data();
        forest.numBasisColumns = 1;
      }
      forest.updateAmplitude = !stated[f].held;
      forest.amplitudeDf = stated[f].df;
      forest.sdMultiple = stated[f].multiple;
    }
    SamplerOptions options;
    options.numChains = 1;
    Built built;
    built.rngs = makeDrawRngs(1, seed);
    built.sampler = std::make_unique<Sampler>(
      x.data(), family == ResponseFamily::gaussian ? y.data() : yBinary.data(),
      n, p, nullptr, nullptr, 1.0, 3.0, 0.37804942330213542, options, spec,
      built.rngs.data());
    return built;
  };
  auto block = [](Sampler& sampler) {
    std::vector<double> out(sampler.totalAmplitudes());
    sampler.amplitudes(0, out.data());
    return out;
  };
  auto auxiliaries = [](Sampler& sampler) {
    SamplerStateData read;
    sampler.getState(read);
    return read.chains[0].amplitudeVariances;
  };
  auto fitsOf = [&](Sampler& sampler, size_t f) {
    std::vector<double> out(n);
    sampler.forestTotalFits(0, f, out.data());
    return out;
  };
  auto draws = [&](Sampler& sampler, size_t sweeps) {
    std::vector<double> sigma(sweeps), fits(n * sweeps);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();
    sampler.run(0, sweeps, results);
    fits.insert(fits.end(), sigma.begin(), sigma.end());
    return fits;
  };
  auto largestGap = [inf](const std::vector<double>& a,
                       const std::vector<double>& b) {
    double gap = a.size() == b.size() ? 0.0 : inf;
    for (size_t i = 0; i < a.size() && i < b.size(); ++i)
      gap = std::max(gap, std::fabs(a[i] - b[i]));
    return gap;
  };
  const Stated noneHeld = {ForestKind::none, true, nan, 1.0};
  const Stated factorDrawn = {ForestKind::levels, false, nan, 1.0};
  const Stated numberDrawn = {ForestKind::numeric, false, nan, 1.0};
  const Stated numberUnstated = {ForestKind::numeric, false, nan, nan};

  // ---- the start: every row, through the chain ----
  {
    const double m = 0.7;
    for (double df : {inf, 1.0, 3.0}) {
      const Stated none = {ForestKind::none, false, df, m};
      const bool mixes = df != inf;
      // standing first
      Built first = build(ResponseFamily::gaussian, {none, factorDrawn}, 7001);
      std::vector<double> a = block(*first.sampler);
      check(a[0] == 1.0 / m, "start: no basis standing first, one over m");
      check(a[1] == 0.0 && a[2] == 1.0 / c,
            "start: a factor standing second, (0, 1 / c)");
      if (mixes)
        check(auxiliaries(*first.sampler)[0] == 1.0 / (m * m),
              "start: no basis, v at one over m squared");
      // a basis forest first, the only forest with no basis: 0 stays 0
      Built second = build(ResponseFamily::gaussian, {factorDrawn, none}, 7002);
      a = block(*second.sampler);
      check(a[0] == 1.0 / c && a[1] == 1.0 / c,
            "start: a factor standing first, (1 / c, 1 / c)");
      check(a[2] == 0.0, "start: no basis behind a basis forest, the only "
                         "one with none, 0");
      // two forests with no basis
      Built two = build(ResponseFamily::gaussian, {noneHeld, none, factorDrawn},
                        7003);
      a = block(*two.sampler);
      check(a[0] == 1.0 && a[1] == 1.0 / m,
            "start: no basis beside another with none, one over m");
    }
    Built third = build(ResponseFamily::gaussian,
                        {noneHeld, factorDrawn, factorDrawn}, 7004);
    std::vector<double> a = block(*third.sampler);
    check(a[1] == 0.0 && a[2] == 1.0 / c && a[3] == 1.0 / c && a[4] == 1.0 / c,
          "start: a factor standing second and third");
    Built numeric = build(ResponseFamily::gaussian, {noneHeld, numberDrawn},
                          7005);
    a = block(*numeric.sampler);
    check(a[0] == 1.0 && a[1] == 1.0 / c, "start: a numeric forest, 1 / c");
    Built student = build(ResponseFamily::gaussian,
                          {{ForestKind::numeric, false, 3.0, 1.0},
                           {ForestKind::levels, false, 3.0, 1.0}},
                          7006);
    a = block(*student.sampler);
    std::vector<double> v = auxiliaries(*student.sampler);
    check(a[0] == 1.0 / c && a[1] == 0.0 && a[2] == 1.0 / c,
          "start: under student(df), the same blocks");
    check(v[0] == 1.0 / (c * c) && v[1] == 0.5 / (c * c),
          "start: a basis forest's v at kappa over c squared");
    Built held = build(ResponseFamily::gaussian,
                       {{ForestKind::numeric, true, nan, 1.0},
                        {ForestKind::levels, true, nan, 1.0},
                        noneHeld},
                       7007);
    a = block(*held.sampler);
    check(a[0] == 1.0 && a[1] == 0.0 && a[2] == 1.0 && a[3] == 1.0,
          "start: a held forest, its kind's value");

    // a combiner built directly takes no scale, and one handed some keeps none
    ColumnStore data;
    built(data.build(x.data(), n, p, 100));
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = levels.data();
    spec.forests[1].numBasisColumns = 2;
    std::vector<ForestAmplitudePrior> priors(2);
    priors[0].update = true;
    priors[1].update = true;
    AmplitudeForestCombiner<ConstantGaussianLeaf> neutral(data, spec, priors, 2);
    std::vector<double> out(neutral.totalAmplitudes());
    neutral.amplitudes(out.data());
    check(out[0] == 1.0 && out[1] == 0.0 && out[2] == 1.0,
          "start: a combiner built directly is neutral");
    AmplitudeForestCombiner<ConstantGaussianLeaf> scaled(
      data, spec, priors, 2, std::vector<double>{2.0, 4.0});
    scaled.amplitudes(out.data());
    check(out[0] == 2.0 && out[1] == 0.0 && out[2] == 4.0,
          "start: a scale reaches a drawn block");
    priors[1].update = false;
    AmplitudeForestCombiner<ConstantGaussianLeaf> notHeld(
      data, spec, priors, 2, std::vector<double>{1.0, 4.0});
    notHeld.amplitudes(out.data());
    check(out[1] == 0.0 && out[2] == 1.0,
          "start: a scale does not reach a held block");
  }

  // ---- the start: the chain stays. The units a chain was stated in by hand
  // (the trees at m / c and variance kappa on a basis forest; the trees at the
  // anchor and a mixture scale of m with none, v at 1) against the map's ----
  {
    const double m = 0.7, nu = 3.0;
    const double root = std::sqrt(0.5);
    for (double df : {nan, nu}) {
      for (ForestKind kind :
           {ForestKind::none, ForestKind::levels, ForestKind::numeric}) {
        double stated = kind == ForestKind::none && std::isnan(df) ? 1.0 : df;
        std::vector<Stated> forests = {
          {kind, false, stated, m},
          kind == ForestKind::levels ? numberDrawn : factorDrawn};
        Built mapped = build(ResponseFamily::gaussian, forests, 7101);
        Built hand = build(ResponseFamily::gaussian, forests, 7101);
        auto& chain = hand.sampler->chain(0);
        double s = hand.sampler->forestCalibration(0, 0).mapAnchor;
        double trees = std::sqrt(12.0);
        for (size_t f = 0; f < 2; ++f) {
          ForestKind other = f == 0 ? kind : forests[1].kind;
          double multiple = f == 0 ? m : 1.0;
          double dfHere = f == 0 ? stated : nan;
          ForestAmplitudePrior prior;
          prior.update = true;
          double scale;
          std::vector<double> start;
          if (other == ForestKind::none) {
            scale = s / trees;
            prior.variance = 1.0;
            prior.mixtureScale = dfHere == 1.0 ? multiple : multiple / t3;
            if (dfHere != 1.0) prior.mixtureDf = dfHere;
            start = {1.0};
          } else {
            double kappa = other == ForestKind::levels ? 0.5 : 1.0;
            scale = multiple * s / 0.674 / trees;
            prior.variance = kappa;
            if (!std::isnan(dfHere)) {
              prior.mixtureDf = dfHere;
              prior.mixtureScale = (other == ForestKind::levels ? root : 1.0) *
                                   z / t3;
            }
            if (other == ForestKind::numeric) start = {1.0};
            else if (f == 1) start = {0.0, 1.0};
            else start = {1.0, 1.0};
          }
          TestPeer::setForestUnits(chain, f, scale, prior, start);
        }
        double gap = largestGap(draws(*mapped.sampler, 30),
                                draws(*hand.sampler, 30));
        check(gap < 1e-9, "start: the chain stays, to rounding");
      }
    }
  }

  // ---- a write moves the trees' scale and nothing drawn ----
  const std::vector<std::vector<Stated>> writeCases = {
    {{ForestKind::none, false, inf, 0.7}, factorDrawn},
    {{ForestKind::none, false, 3.0, 0.7}, factorDrawn},
    {{ForestKind::none, false, 1.0, 0.7}, factorDrawn},
    {noneHeld, {ForestKind::levels, false, nan, 0.7}},
    {noneHeld, {ForestKind::levels, false, 3.0, 0.7}},
    {noneHeld, {ForestKind::numeric, false, nan, 0.7}},
    {noneHeld, {ForestKind::numeric, false, 3.0, 0.7}},
    {{ForestKind::none, true, nan, 0.7}, factorDrawn},
    {noneHeld, {ForestKind::levels, true, nan, 0.7}},
    {noneHeld, {ForestKind::numeric, true, nan, 0.7}}};
  for (const std::vector<Stated>& forests : writeCases) {
    const size_t f = forests[0].kind == ForestKind::none &&
                         forests[0].multiple == 0.7
                       ? 0
                       : 1;
    enum class When { unswept, priorDrawn, swept };
    for (When when : {When::unswept, When::priorDrawn, When::swept}) {
      Built written = build(ResponseFamily::gaussian, forests, 7201);
      if (when == When::priorDrawn) written.sampler->sampleTreesFromPrior();
      if (when == When::swept) draws(*written.sampler, 10);
      std::vector<double> a = block(*written.sampler);
      std::vector<double> v = auxiliaries(*written.sampler);
      std::vector<double> first = fitsOf(*written.sampler, 0);
      std::vector<double> other = fitsOf(*written.sampler, 1);
      ForestCalibration before = written.sampler->forestCalibration(0, f);
      const double sd = 3.1;
      check(written.sampler->setForestMapSd(f, sd),
            "write: the sd is taken");
      check(block(*written.sampler) == a, "write: no coefficient moves");
      check(auxiliaries(*written.sampler) == v, "write: no auxiliary moves");
      check(fitsOf(*written.sampler, 0) == first &&
              fitsOf(*written.sampler, 1) == other,
            "write: no leaf moves");
      ForestCalibration after = written.sampler->forestCalibration(0, f);
      check(after.mapSd == sd && after.namedSd == sd,
            "write: the reader takes it");
      std::vector<Stated> at = forests;
      at[f].multiple = sd / before.mapUnit;
      Built created = build(ResponseFamily::gaussian, at, 7201);
      check(TestPeer::leafScale(written.sampler->chain(0), f) ==
              TestPeer::leafScale(created.sampler->chain(0), f),
            "write: the leaf scale is a creation's, to the bit");
      check(std::memcmp(&after.amplitudePriorScale,
                        &before.amplitudePriorScale, sizeof(double)) == 0 &&
              std::memcmp(&after.amplitudePriorVariance,
                          &before.amplitudePriorVariance, sizeof(double)) == 0,
            "write: the prior stands");
    }

    // the sd in force: no bit moves
    {
      Built twin = build(ResponseFamily::gaussian, forests, 7202);
      Built written = build(ResponseFamily::gaussian, forests, 7202);
      draws(*twin.sampler, 5);
      draws(*written.sampler, 5);
      double inForce = written.sampler->forestCalibration(0, f).mapSd;
      check(written.sampler->setForestMapSd(f, inForce) &&
              TestPeer::leafScale(written.sampler->chain(0), f) ==
                TestPeer::leafScale(twin.sampler->chain(0), f),
            "write: the sd in force moves no leaf scale");
      check(draws(*written.sampler, 15) == draws(*twin.sampler, 15),
            "write: the sd in force, the untouched twin's draws");
    }
    // stated at creation and written back: the same bits
    {
      Built twin = build(ResponseFamily::gaussian, forests, 7203);
      Built written = build(ResponseFamily::gaussian, forests, 7203);
      double inForce = written.sampler->forestCalibration(0, f).mapSd;
      check(twin.sampler->setForestMapSd(f, inForce), "write: in force taken");
      check(written.sampler->setForestMapSd(f, 2.0 * inForce) &&
              written.sampler->setForestMapSd(f, inForce),
            "write: there and back taken");
      check(TestPeer::leafScale(written.sampler->chain(0), f) ==
              TestPeer::leafScale(twin.sampler->chain(0), f),
            "write: there and back, the same leaf scale");
      check(draws(*written.sampler, 15) == draws(*twin.sampler, 15),
            "write: there and back, the same draws");
    }
    // store, write, sweep, restore, write back: the stored block and v
    {
      Built written = build(ResponseFamily::gaussian, forests, 7204);
      draws(*written.sampler, 10);
      SamplerStateData stored;
      written.sampler->getState(stored);
      std::vector<double> a = block(*written.sampler);
      std::vector<double> v = auxiliaries(*written.sampler);
      double inForce = written.sampler->forestCalibration(0, f).mapSd;
      check(written.sampler->setForestMapSd(f, 10.0 * inForce),
            "write: restore's write taken");
      draws(*written.sampler, 10);
      check(written.sampler->setState(stored, nullptr),
            "write: the state restores");
      check(written.sampler->setForestMapSd(f, inForce),
            "write: restore's write back taken");
      check(block(*written.sampler) == a && auxiliaries(*written.sampler) == v,
            "write: restore commutes");
    }
  }
  // the restate: the leaf scale only, as a creation on a column of that scale
  {
    Built restated = build(ResponseFamily::gaussian, {noneHeld, numberUnstated},
                           7301);
    Built made = build(ResponseFamily::gaussian, {noneHeld, numberUnstated},
                       7301);
    double scale = 2.0 * made.sampler->forestCalibration(0, 1).basisScale;
    std::vector<double> a = block(*restated.sampler);
    check(restated.sampler->chain(0).restateForestBasisScale(1, scale) &&
            block(*restated.sampler) == a,
          "write: restate leaves the block");
    check(made.sampler->chain(0).restateForestBasisScale(1, scale),
          "write: restate on the twin");
    std::vector<double> doubled(n);
    for (size_t i = 0; i < n; ++i) doubled[i] = 2.0 * numbers[i];
    Built created = build(ResponseFamily::gaussian, {noneHeld, numberUnstated},
                          7301, 12, doubled.data());
    checkNear(TestPeer::leafScale(restated.sampler->chain(0), 1),
              TestPeer::leafScale(created.sampler->chain(0), 1), 1e-12,
          "write: restate, the leaf scale of a sampler made at that scale");
    check(draws(*restated.sampler, 15) == draws(*made.sampler, 15),
          "write: restate twins draw equal, the start not reading the scale");
  }
  // a chain re-created at the written sd is a creation: the sharers' absence
  // and the size read through the map
  {
    AmplitudeSpec spec;
    spec.forests.resize(3);
    spec.forests[0].amplitudeDf = inf;
    spec.forests[1].amplitudeDf = inf;
    spec.forests[1].sdMultiple = 0.7;
    spec.forests[2].amplitudeDf = nan;
    std::vector<ForestSpec> forests = spec.forests;
    std::vector<std::size_t> sharers = forestSharers(forests);
    check(sharers.size() == 1 && sharers[0] == 2,
          "normal: no sharer, with sd and without");
  }

  // ---- the same chain as a column of ones ----
  // the coefficient's prior and the trees' scale in the gauge g = z / c, at the
  // one multiple where the two starts agree: forest(amplitude = normal()) at m
  // against a numeric column of ones at m c / z, drawn under its own prior
  for (ResponseFamily family :
       {ResponseFamily::gaussian, ResponseFamily::probit,
        ResponseFamily::logistic}) {
    Built plain = build(family, {{ForestKind::none, false, inf, z}, factorDrawn},
                        7401);
    Built column = build(family, {{ForestKind::numeric, false, nan, c},
                                  factorDrawn},
                         7401, 12, ones.data());
    check(largestGap(draws(*plain.sampler, 30), draws(*column.sampler, 30)) <
            1e-9,
          "normal: the same chain as a column of ones");
  }

  // ---- an extreme sd: the start stays in a double's normal range ----
  for (double multiple : {1e-160, 1e300}) {
    for (double df : {inf, 1.0, 3.0}) {
      ForestStatement statement;
      statement.amplitudeDf = df;
      statement.sdMultiple = multiple;
      ForestMapEntry entry =
        forestMapEntry(statement, ForestKind::none, unit, leafSize, basisScale);
      check(std::isfinite(entry.startScale) && entry.startScale > 0.0 &&
              std::isfinite(entry.amplitudePrior.variance) &&
              entry.amplitudePrior.variance > 0.0,
            "extreme sd: the start is finite and positive");
      Built built = build(ResponseFamily::gaussian,
                          {{ForestKind::none, false, df, multiple}, factorDrawn},
                          7501);
      bool finite = true;
      for (double value : draws(*built.sampler, 20))
        finite = finite && std::isfinite(value);
      check(finite, "extreme sd: a sweep's fit and sigma are finite");
    }
  }

  // ---- the size with no sd, and the reader ----
  {
    SamplerOptions held;
    held.numChains = 1;
    held.k = 2.0;
    SamplerOptions drawn = held;
    drawn.updateK = true;
    drawn.kHyperprior.degreesOfFreedom = 1.5;
    drawn.kHyperprior.scale = 2.0;
    SamplerOptions named = held;
    named.namedSd = 0.7;
    for (const SamplerOptions* options : {&held, &drawn, &named}) {
      auto makeBeside = [&](double df, unsigned seed,
                            std::vector<ext_rng*>& rngs) {
        AmplitudeSpec spec;
        spec.forests.resize(2);
        spec.forests[0].amplitudeDf = df;
        spec.forests[0].forest.numTrees = 12;
        spec.forests[1].forest.numTrees = 6;
        spec.forests[1].kind = ForestKind::levels;
        spec.forests[1].basis = levels.data();
        spec.forests[1].numBasisColumns = 2;
        rngs = makeDrawRngs(1, seed);
        return std::make_unique<ConstantLeafSampler>(
          x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
          0.37804942330213542, *options, spec, rngs.data());
      };
      std::vector<ext_rng*> rngsA, rngsB;
      auto normal = makeBeside(inf, 7601, rngsA);
      auto student = makeBeside(3.0, 7601, rngsB);
      check(TestPeer::mapEntry(normal->chain(0), 0).sdMultiple ==
              TestPeer::mapEntry(student->chain(0), 0).sdMultiple &&
              TestPeer::leafScale(normal->chain(0), 0) ==
                TestPeer::leafScale(student->chain(0), 0),
            "normal: the no-sd size is df 3's");
      ForestCalibration read = normal->forestCalibration(0, 0);
      check(read.amplitudePriorVariance == 1.0 / (z * z) &&
              std::isnan(read.amplitudePriorScale) && read.amplitudeDf == inf &&
              !read.amplitudeHeld,
            "normal: the calibration reader");
      destroyDrawRngs(rngsA);
      destroyDrawRngs(rngsB);
    }
  }
  printf("ok: the trees carry a forest's sd, and a normal coefficient\n");
}

/// A forest's size, measured: at a stated sd v, the prior median of the
/// absolute multiplier times the prior sd of its trees' fit is v, in the
/// response's units. The multiplier is the coefficient, on a factor the
/// difference of its two levels' coefficients. Each draw takes the trees and
/// leaves from their prior and the coefficients from a sweep with every row
/// out of the likelihood.
static void testForestSizeFromPriorDraws() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const size_t n = 40, p = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), levels(2 * n), numbers(n);
  std::uint64_t state = 20261222u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  for (double& value : x) value = unif();
  for (size_t i = 0; i < n; ++i) {
    levels[2 * i] = i % 2 == 0 ? 1.0 : 0.0;
    levels[2 * i + 1] = 1.0 - levels[2 * i];
    numbers[i] = 4.0 * unif() - 1.0;
    y[i] = 30.0 + 20.0 * x[i] + 5.0 * unif();
    yBinary[i] = y[i] > 42.0 ? 1.0 : 0.0;
  }

  struct Case {
    ResponseFamily family;
    ForestKind second;  // beside a first forest with no basis
    bool held;
    double df;
  };
  const Case cases[] = {
    {ResponseFamily::gaussian, ForestKind::levels, true, nan},
    {ResponseFamily::gaussian, ForestKind::levels, false, inf},
    {ResponseFamily::gaussian, ForestKind::levels, false, 3.0},
    {ResponseFamily::gaussian, ForestKind::numeric, true, nan},
    {ResponseFamily::gaussian, ForestKind::numeric, false, inf},
    {ResponseFamily::gaussian, ForestKind::numeric, false, 3.0},
    {ResponseFamily::probit, ForestKind::levels, false, inf},
    {ResponseFamily::logistic, ForestKind::levels, false, inf}};
  const size_t numDraws = 16000;
  double worst = 0.0;
  for (const Case& at : cases) {
    // in the response's units: tens under gaussian
    const double unit = at.family == ResponseFamily::gaussian ? 10.0 : 1.0;
    const double stated[2] = {0.9 * unit, 0.35 * unit};
    AmplitudeSpec spec;
    spec.family = at.family;
    spec.forests.resize(2);
    for (size_t f = 0; f < 2; ++f) {
      ForestSpec& forest = spec.forests[f];
      forest.forest.numTrees = 10;
      forest.sd = stated[f];
      forest.updateAmplitude = !at.held;
      forest.amplitudeDf = at.df;
    }
    spec.forests[1].kind = at.second;
    spec.forests[1].basis =
      at.second == ForestKind::levels ? levels.data() : numbers.data();
    spec.forests[1].numBasisColumns = at.second == ForestKind::levels ? 2 : 1;
    SamplerOptions options;
    std::vector<ext_rng*> rngs = makeDrawRngs(1, 7701);
    {
      ConstantLeafSampler sampler(
        x.data(),
        at.family == ResponseFamily::gaussian ? y.data() : yBinary.data(), n, p,
        nullptr, nullptr, 1.0, 3.0, 0.37804942330213542, options, spec,
        rngs.data());
      std::vector<double> none(n, 0.0);
      check(sampler.setActiveRows(none.data()), "size: every row goes out");

      std::vector<double> sums(2 * n, 0.0), sumSquares(2 * n, 0.0), fits(n),
        coefficients(sampler.totalAmplitudes()), multipliers[2];
      Results nothing;
      for (size_t draw = 0; draw < numDraws; ++draw) {
        sampler.run(0, 1, nothing);
        sampler.amplitudes(0, coefficients.data());
        multipliers[0].push_back(std::fabs(coefficients[0]));
        multipliers[1].push_back(std::fabs(
          at.second == ForestKind::levels ? coefficients[2] - coefficients[1]
                                          : coefficients[1]));
        sampler.sampleTreesFromPrior();
        sampler.sampleNodeParametersFromPrior();
        for (size_t f = 0; f < 2; ++f) {
          sampler.forestTotalFits(0, f, fits.data());
          for (size_t i = 0; i < n; ++i) {
            sums[f * n + i] += fits[i];
            sumSquares[f * n + i] += fits[i] * fits[i];
          }
        }
      }
      for (size_t f = 0; f < 2; ++f) {
        double sd = 0.0;
        for (size_t i = 0; i < n; ++i) {
          double mean = sums[f * n + i] / numDraws;
          sd += std::sqrt(sumSquares[f * n + i] / numDraws - mean * mean) / n;
        }
        std::nth_element(multipliers[f].begin(),
                         multipliers[f].begin() + numDraws / 2,
                         multipliers[f].end());
        double size = multipliers[f][numDraws / 2] * sd *
                      sampler.forestCalibration(0, f).responseScale;
        worst = std::max(worst, std::fabs(size / stated[f] - 1.0));
      }
    }
    destroyDrawRngs(rngs);
  }
  // a drawn forest's estimate has a relative standard error near 0.011
  check(worst < 0.06, "size: a forest's prior draws have the sd it states");
  printf("ok: a forest's size from prior draws (worst error %.3f)\n", worst);
}

// The frozen mixture: all five structural probabilities exactly zero, so no
// move is proposed and the trees stand at whatever structure they were left
// with while the leaf values and sigma keep being drawn.
static void testFrozenForest() {
  check(structureIsFrozen(0.0, 0.0, 0.0, 0.0, 0.0), "all-zero is frozen");
  check(!structureIsFrozen(0.6, 0.0, 0.4, 0.0, 0.0),
        "the shipped mixture is not");
  check(!structureIsFrozen(0.0, 0.0, 1.0, 0.0, 0.0), "change-only is not");
  check(!structureIsFrozen(0.0, 0.0, 0.0, 1.0, 0.0), "perturb-only is not");
  check(!structureIsFrozen(0.0, 0.0, 0.0, 0.0, 1.0), "rule_gibbs-only is not");

  const size_t n = 200, p = 2, numTrees = 10;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 314159);
  SamplerOptions options;
  options.numTrees = numTrees;
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);

  const size_t numSamples = 20;
  std::vector<double> sigma(numSamples), train(n * numSamples);
  Results results;
  results.sigma = sigma.data();
  results.trainingFits = train.data();

  // grow structure under the shipped mixture, and confirm it is a mixture
  // that moves: the guard must not fire on it
  sampler.run(100, numSamples, results);
  std::vector<std::uint64_t> grown(numTrees);
  for (size_t t = 0; t < numTrees; ++t)
    grown[t] = treeStructureSignature(sampler.chain(0).tree(t));
  sampler.run(0, numSamples, results);
  bool moved = false;
  for (size_t t = 0; t < numTrees; ++t)
    moved |= treeStructureSignature(sampler.chain(0).tree(t)) != grown[t];
  check(moved, "the shipped mixture still moves structure");

  std::vector<std::uint64_t> frozen(numTrees);
  for (size_t t = 0; t < numTrees; ++t)
    frozen[t] = treeStructureSignature(sampler.chain(0).tree(t));

  ModelParameters model;
  model.birthOrDeathProbability = 0.0;
  model.swapProbability = 0.0;
  model.changeProbability = 0.0;
  model.perturbProbability = 0.0;
  model.ruleGibbsProbability = 0.0;
  model.sigmaEstimate = 1.0;
  model.sigmaDf = 3.0;
  model.sigmaRawScale = 0.37804942330213542;
  sampler.setModel(model);

  // every sweep leaves every structure exactly where it was
  for (size_t s = 0; s < 5; ++s) {
    sampler.run(0, numSamples, results);
    for (size_t t = 0; t < numTrees; ++t)
      check(treeStructureSignature(sampler.chain(0).tree(t)) == frozen[t],
            "a frozen sweep leaves the structure alone");
  }

  // the leaf values and sigma are still being drawn
  bool sigmaMoved = false, fitsMoved = false;
  for (size_t s = 1; s < numSamples; ++s) {
    sigmaMoved |= sigma[s] != sigma[0];
    for (size_t i = 0; i < n; ++i)
      fitsMoved |= train[i + s * n] != train[i];
  }
  check(sigmaMoved, "a frozen chain still draws sigma");
  check(fitsMoved, "a frozen chain still draws leaf values");

  ext_rng_destroy(rng);
  printf("ok: frozen forest\n");
}

// setModel's tree-move probabilities and perturb width on a heteroscedastic
// sampler: the variance forest takes both, as it takes the options' when the
// sampler is created, and keeps its own tree prior. The mean-only sampler is
// the twin that has no second forest to reach.
static void testVarianceForestMixtureInstall() {
  const size_t n = 200, p = 2, numTrees = 10, numVarianceTrees = 6;
  const size_t numSamples = 5;
  const double sigmaDf = 3.0, sigmaRawScale = 0.37804942330213542;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  auto makeSeededRng = []() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 161803);
    return rng;
  };
  auto makeSampler = [&](const SamplerOptions& options, ext_rng** rng) {
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, sigmaDf, sigmaRawScale, options, rng);
  };

  // every move proposed, and none at its shipped probability or width
  ModelParameters model;
  model.birthOrDeathProbability = 0.3;
  model.swapProbability = 0.1;
  model.changeProbability = 0.2;
  model.perturbProbability = 0.3;
  model.perturbWidth = 3;
  model.ruleGibbsProbability = 0.1;
  model.birthProbability = 0.4;
  model.sigmaEstimate = 1.0;
  model.sigmaDf = sigmaDf;
  model.sigmaRawScale = sigmaRawScale;

  for (bool heteroscedastic : {true, false}) {
    SamplerOptions shipped;
    shipped.numTrees = numTrees;
    if (heteroscedastic) {
      shipped.numVarianceTrees = numVarianceTrees;
      shipped.varianceBase = 0.7;
      shipped.variancePower = 1.2;
    }
    SamplerOptions created = shipped;
    created.birthOrDeathProbability = model.birthOrDeathProbability;
    created.swapProbability = model.swapProbability;
    created.changeProbability = model.changeProbability;
    created.perturbProbability = model.perturbProbability;
    created.perturbWidth = model.perturbWidth;
    created.ruleGibbsProbability = model.ruleGibbsProbability;
    created.birthProbability = model.birthProbability;

    ext_rng* rngCreated = makeSeededRng();
    ext_rng* rngInstalled = makeSeededRng();
    auto samplerCreated = makeSampler(created, &rngCreated);
    auto samplerInstalled = makeSampler(shipped, &rngInstalled);

    if (heteroscedastic) {
      const VarianceForest& before =
        TestPeer::varianceForest(samplerInstalled->chain(0));
      check(before.birthOrDeathProbability == 0.6 &&
              before.swapProbability == 0.0 &&
              before.changeProbability == 0.4 &&
              before.perturbProbability == 0.0 &&
              before.ruleGibbsProbability == 0.0 &&
              before.birthProbability == 0.5 && before.perturbWidth == 1,
            "variance forest: creation installs the options' mixture and "
            "width");
    }

    samplerInstalled->setModel(model);

    if (heteroscedastic) {
      const VarianceForest& vf =
        TestPeer::varianceForest(samplerInstalled->chain(0));
      check(vf.birthOrDeathProbability == model.birthOrDeathProbability,
            "variance forest: setModel installs the birth/death probability");
      check(vf.swapProbability == model.swapProbability,
            "variance forest: setModel installs the swap probability");
      check(vf.changeProbability == model.changeProbability,
            "variance forest: setModel installs the change probability");
      check(vf.perturbProbability == model.perturbProbability,
            "variance forest: setModel installs the perturb probability");
      check(vf.ruleGibbsProbability == model.ruleGibbsProbability,
            "variance forest: setModel installs the rule_gibbs probability");
      check(vf.birthProbability == model.birthProbability,
            "variance forest: setModel installs the birth probability");
      check(vf.perturbWidth == model.perturbWidth,
            "variance forest: setModel installs the perturb width");
      check(vf.treePrior.base == 0.7 && vf.treePrior.power == 1.2,
            "variance forest: setModel leaves its own tree prior");
    }

    // installing before any run is creating with the model, on both forests
    std::vector<double> trainCreated(n * numSamples),
      trainInstalled(n * numSamples);
    std::vector<double> varianceCreated(heteroscedastic ? n * numSamples : 0),
      varianceInstalled(varianceCreated.size());
    Results resultsCreated, resultsInstalled;
    resultsCreated.trainingFits = trainCreated.data();
    resultsInstalled.trainingFits = trainInstalled.data();
    if (heteroscedastic) {
      resultsCreated.varianceFits = varianceCreated.data();
      resultsInstalled.varianceFits = varianceInstalled.data();
    }
    samplerCreated->run(40, numSamples, resultsCreated);
    samplerInstalled->run(40, numSamples, resultsInstalled);
    check(trainCreated == trainInstalled &&
            varianceCreated == varianceInstalled,
          heteroscedastic
            ? "variance forest: setModel before any run is creation with the "
              "model"
            : "mean only: setModel before any run is creation with the model");

    if (heteroscedastic) {
      // the frozen mixture holds the variance trees as it holds the mean
      // trees, while the surface's factors keep being drawn
      const auto& chain = samplerInstalled->chain(0);
      auto holdsSplit = [&] {
        for (size_t j = 0; j < numVarianceTrees; ++j)
          if (!chain.varianceTree(j).at(0).isBottom()) return true;
        return false;
      };
      for (size_t s = 0; s < 1000 && !holdsSplit(); ++s)
        samplerInstalled->run(0, numSamples, resultsInstalled);
      check(holdsSplit(),
            "variance forest: the grown forest holds a split to keep");
      std::vector<std::uint64_t> meanStructure(numTrees),
        varianceStructure(numVarianceTrees);
      for (size_t t = 0; t < numTrees; ++t)
        meanStructure[t] = treeStructureSignature(chain.tree(t));
      for (size_t j = 0; j < numVarianceTrees; ++j)
        varianceStructure[j] = treeStructureSignature(chain.varianceTree(j));

      ModelParameters frozen = model;
      frozen.birthOrDeathProbability = 0.0;
      frozen.swapProbability = 0.0;
      frozen.changeProbability = 0.0;
      frozen.perturbProbability = 0.0;
      frozen.ruleGibbsProbability = 0.0;
      samplerInstalled->setModel(frozen);
      bool meanHeld = true, varianceHeld = true;
      for (size_t s = 0; s < 5; ++s) {
        samplerInstalled->run(0, numSamples, resultsInstalled);
        for (size_t t = 0; t < numTrees; ++t)
          meanHeld &= treeStructureSignature(chain.tree(t)) == meanStructure[t];
        for (size_t j = 0; j < numVarianceTrees; ++j)
          varianceHeld &= treeStructureSignature(chain.varianceTree(j)) ==
                          varianceStructure[j];
      }
      check(meanHeld, "variance forest: a frozen install holds the mean trees");
      check(varianceHeld,
            "variance forest: a frozen install holds the variance trees");
      bool surfaceMoved = false;
      for (size_t i = 0; i < n; ++i)
        surfaceMoved |= varianceInstalled[i + n] != varianceInstalled[i];
      check(surfaceMoved,
            "variance forest: a frozen forest still draws its factors");
    }

    ext_rng_destroy(rngInstalled);
    ext_rng_destroy(rngCreated);
  }
  printf("ok: setModel's mixture on the variance forest\n");
}

// The level-fiber step's AUTOMATIC mode: it runs for a forest exactly where
// that forest's structural mixture is frozen. The mixture is mutable between
// sweeps (setModel) while the mode is fixed when the sampler is created, so
// the decision is taken per sweep and per forest, and the reading below is
// against a GROWN forest reached the same way twice rather than against a
// stump: one automatic sampler grows it, and its state is handed to a sampler
// created under each mode, so every arm starts its tail bitwise the same and
// the modes part only after it.
static void testLevelGibbsAutomatic() {
  check(SamplerOptions().levelGibbs == LevelGibbsMode::automatic,
        "automatic is the shipped mode");

  const size_t n = 200, p = 2, numTrees = 10, numSamples = 20;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  ModelParameters frozenModel;
  frozenModel.birthOrDeathProbability = 0.0;
  frozenModel.swapProbability = 0.0;
  frozenModel.changeProbability = 0.0;
  frozenModel.perturbProbability = 0.0;
  frozenModel.ruleGibbsProbability = 0.0;
  frozenModel.sigmaEstimate = 1.0;
  frozenModel.sigmaDf = 3.0;
  frozenModel.sigmaRawScale = 0.37804942330213542;

  // One arm: grow 100 sweeps under the shipped mixture at the automatic
  // default, hand the state to a sampler created under `mode`, freeze if
  // asked, and record the next 20 draws. The growth phase is identical across
  // arms, which is what makes the tails comparable.
  struct Arm {
    std::vector<double> sigma, train;
  };
  auto makeSampler = [&](LevelGibbsMode mode, ext_rng** rng) {
    SamplerOptions options;
    options.numTrees = numTrees;
    options.levelGibbs = mode;
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, rng);
  };
  auto runArm = [&](LevelGibbsMode mode, bool freeze) {
    Arm arm;
    arm.sigma.assign(numSamples, 0.0);
    arm.train.assign(n * numSamples, 0.0);
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 271828);
    Results results;
    results.sigma = arm.sigma.data();
    results.trainingFits = arm.train.data();
    SamplerStateData grown;
    auto grower = makeSampler(LevelGibbsMode::automatic, &rng);
    grower->run(100, 0, results);
    grower->getState(grown);
    auto sampler = makeSampler(mode, &rng);
    check(sampler->setState(grown, nullptr), "the grown state restores");
    if (freeze) sampler->setModel(frozenModel);
    sampler->run(0, numSamples, results);
    ext_rng_destroy(rng);
    return arm;
  };
  auto same = [](const Arm& a, const Arm& b) {
    return a.sigma == b.sigma && a.train == b.train;
  };

  // still proposing structure: automatic is off, byte for byte
  Arm liveAuto = runArm(LevelGibbsMode::automatic, false);
  Arm liveOff = runArm(LevelGibbsMode::off, false);
  Arm liveOn = runArm(LevelGibbsMode::on, false);
  check(same(liveAuto, liveOff), "automatic is off where structure moves");
  check(!same(liveAuto, liveOn), "on is not, at the same mixture");

  // frozen: automatic is on, byte for byte
  Arm frozenAuto = runArm(LevelGibbsMode::automatic, true);
  Arm frozenOff = runArm(LevelGibbsMode::off, true);
  Arm frozenOn = runArm(LevelGibbsMode::on, true);
  check(same(frozenAuto, frozenOn), "automatic is on where structure is not");
  check(!same(frozenAuto, frozenOff), "off is not, at the same mixture");

  // the mixture is what decides, not the sweep count: the frozen tail is a
  // different path from the live one under every mode, and every arm is
  // finite and moving
  bool finite = true, moving = false;
  for (size_t s = 0; s < numSamples; ++s) {
    finite = finite && std::isfinite(frozenAuto.sigma[s]);
    for (size_t i = 0; i < n; ++i) {
      finite = finite && std::isfinite(frozenAuto.train[i + s * n]);
      moving = moving || frozenAuto.train[i + s * n] != frozenAuto.train[i];
    }
  }
  check(finite && moving, "the automatic frozen tail is finite and moving");

  printf("ok: level gibbs automatic\n");
}

// Per-forest move settings. Three sampler kinds carry more than one set of
// move fields: one forest with a variance forest, two forests (bcf's pair) and
// a multinomial sampler of K category forests. Each is built here over the
// same data, two chains for the install's writes and one for its draws.
namespace {

enum class MoveKind { variance, twoForests, multinomial };

struct MoveFixtureData {
  static constexpr std::size_t n = 120, p = 2, K = 3;
  std::vector<double> x, y, z;
  std::vector<int> counts;
  std::vector<double> trials;
  MoveFixtureData() {
    makeMutationData(x, y, n);
    z.resize(n);
    std::vector<int> labels(n);
    for (std::size_t i = 0; i < n; ++i) {
      z[i] = runif01() < 0.5 ? 1.0 : 0.0;
      labels[i] = x[i] < 0.34 ? 0 : (x[i] < 0.67 ? 1 : 2);
    }
    oneHotCounts(labels, K, counts, trials);
  }
};

template <typename Spec>
void copyMixture(Spec& spec, const MoveSettings& s) {
  spec.birthOrDeathProbability = s.birthOrDeathProbability;
  spec.swapProbability = s.swapProbability;
  spec.changeProbability = s.changeProbability;
  spec.perturbProbability = s.perturbProbability;
  spec.perturbWidth = s.perturbWidth;
  spec.ruleGibbsProbability = s.ruleGibbsProbability;
  spec.birthProbability = s.birthProbability;
}

/// A sampler of `kind` whose chains are seeded from seed, seed + 1, ...;
/// `created`, where non-null, is built in at creation: the options' mixture
/// and mode (both of the variance kind's forests), the mu and tau specs'
/// mixtures (created[0] and created[1]) or the category forests' (created[0]).
std::unique_ptr<ConstantLeafSampler>
makeMoveSampler(MoveKind kind, const MoveFixtureData& d, std::size_t numChains,
                std::uint_least32_t seed, std::vector<ext_rng*>& rngs,
                const MoveSettings* created = nullptr,
                LevelGibbsMode mode = LevelGibbsMode::automatic) {
  for (std::size_t c = 0; c < numChains; ++c) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed + static_cast<std::uint_least32_t>(c));
    rngs.push_back(rng);
  }
  ext_rng** chainRngs = rngs.data() + (rngs.size() - numChains);
  SamplerOptions options;
  options.numTrees = 8;
  options.numChains = numChains;
  options.levelGibbs = mode;
  if (kind == MoveKind::variance) {
    options.numVarianceTrees = 5;
    if (created != nullptr) {
      options.birthOrDeathProbability = created[0].birthOrDeathProbability;
      options.swapProbability = created[0].swapProbability;
      options.changeProbability = created[0].changeProbability;
      options.perturbProbability = created[0].perturbProbability;
      options.perturbWidth = created[0].perturbWidth;
      options.ruleGibbsProbability = created[0].ruleGibbsProbability;
      options.birthProbability = created[0].birthProbability;
    }
    return std::make_unique<ConstantLeafSampler>(
      d.x.data(), d.y.data(), d.n, d.p, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
      chainRngs);
  }
  if (kind == MoveKind::twoForests) {
    AmplitudeSpec spec;
    spec.mu.numTrees = 8;
    spec.tau.numTrees = 6;
    spec.tau.base = 0.25;
    spec.tau.power = 3.0;
    spec.z = d.z.data();
    if (created != nullptr) {
      copyMixture(spec.mu, created[0]);
      copyMixture(spec.tau, created[1]);
    }
    return std::make_unique<ConstantLeafSampler>(
      d.x.data(), d.y.data(), d.n, d.p, nullptr, nullptr, 1.0, 3.0,
      0.37804942330213542, options, spec, chainRngs);
  }
  MultinomialSpec spec;
  spec.numCategories = d.K;
  spec.counts = d.counts.data();
  spec.trials = d.trials.data();
  spec.forest.numTrees = 6;
  if (created != nullptr) copyMixture(spec.forest, created[0]);
  return std::make_unique<ConstantLeafSampler>(d.x.data(), d.n, d.p, options,
                                               spec, chainRngs);
}

bool sameMoveSettings(const MoveSettings& a, const MoveSettings& b,
                      bool readsMode = true) {
  return a.birthOrDeathProbability == b.birthOrDeathProbability &&
         a.swapProbability == b.swapProbability &&
         a.changeProbability == b.changeProbability &&
         a.perturbProbability == b.perturbProbability &&
         a.perturbWidth == b.perturbWidth &&
         a.ruleGibbsProbability == b.ruleGibbsProbability &&
         a.birthProbability == b.birthProbability &&
         (!readsMode || a.levelGibbs == b.levelGibbs);
}

/// Every forest total and the variance surface of chain 0, the bitwise
/// record two arms are compared on.
std::vector<double> moveRecordOf(ConstantLeafSampler& sampler) {
  Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
  std::vector<double> out;
  for (std::size_t f = 0; f < chain.numForests(); ++f) {
    const std::vector<double>& total = TestPeer::totalFitsInForest(chain, f);
    out.insert(out.end(), total.begin(), total.end());
  }
  if (const double* variance = TestPeer::varianceFits(chain))
    out.insert(out.end(), variance, variance + MoveFixtureData::n);
  return out;
}

void destroyRngs(std::vector<ext_rng*>& rngs) {
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  rngs.clear();
}

}  // namespace

// The move install writes each forest's seven move fields and its mode, and
// the variance forest's fields, on every chain; a count that is not the
// sampler's is refused and leaves every chain as it was. A forest is built
// with the options' mode at each of its three build sites.
static void testMoveSettingsInstall() {
  std::uint64_t savedRngState = rngState;
  MoveFixtureData d;
  MoveSettings a, b, c;
  a.birthOrDeathProbability = 0.3; a.swapProbability = 0.1;
  a.changeProbability = 0.2; a.perturbProbability = 0.3;
  a.ruleGibbsProbability = 0.1; a.birthProbability = 0.4;
  a.perturbWidth = 3; a.levelGibbs = LevelGibbsMode::on;
  b.birthOrDeathProbability = 0.0; b.changeProbability = 0.0;
  b.perturbWidth = 5; b.levelGibbs = LevelGibbsMode::off;
  c.perturbProbability = 0.4; c.changeProbability = 0.0;
  c.perturbWidth = 2;

  for (MoveKind kind : {MoveKind::variance, MoveKind::twoForests,
                        MoveKind::multinomial}) {
    const char* name = kind == MoveKind::variance
      ? "variance"
      : (kind == MoveKind::twoForests ? "two forests" : "multinomial");
    std::vector<ext_rng*> rngs;
    std::string message;
    auto what = [&](const char* text) {
      message = std::string(name) + ": " + text;
      return message.c_str();
    };

    // the options' mode at every build site, a non-default one each way
    for (LevelGibbsMode mode : {LevelGibbsMode::on, LevelGibbsMode::off}) {
      auto built = makeMoveSampler(kind, d, 2, 41u, rngs, nullptr, mode);
      bool modeBuilt = true;
      for (std::size_t ch = 0; ch < 2; ++ch)
        for (std::size_t f = 0; f < built->numForests(); ++f)
          modeBuilt &= TestPeer::forestMoveSettings(built->chain(ch), f)
                         .levelGibbs == mode;
      check(modeBuilt,
          what("every forest is built with the options' mode"));
    }

    auto sampler = makeMoveSampler(kind, d, 2, 43u, rngs);
    const std::size_t numForests = sampler->numForests();
    const bool hasVariance = kind == MoveKind::variance;
    std::vector<MoveSettings> wanted(numForests, a);
    if (numForests > 1) wanted[1] = b;
    if (numForests > 2) wanted[2] = c;

    // refusals first: the wrong forest count, and a variance setting given
    // or withheld against the sampler; every chain stays at creation's
    std::vector<MoveSettings> tooMany(numForests + 1, a);
    check(!sampler->setMoveSettings(tooMany, hasVariance ? &b : nullptr),
          what("a forest count that is not the sampler's is refused"));
    check(!sampler->setMoveSettings(wanted, hasVariance ? nullptr : &b),
          what(
            "a variance setting that does not fit the sampler is refused"));
    bool untouched = true;
    for (std::size_t ch = 0; ch < 2; ++ch) {
      for (std::size_t f = 0; f < numForests; ++f)
        untouched &= sameMoveSettings(
          TestPeer::forestMoveSettings(sampler->chain(ch), f), MoveSettings{});
      if (hasVariance)
        untouched &= sameMoveSettings(
          TestPeer::varianceMoveSettings(sampler->chain(ch)), MoveSettings{},
          false);
    }
    check(untouched,
          what("a refused install leaves every chain as it was"));

    check(sampler->setMoveSettings(wanted, hasVariance ? &b : nullptr),
          what("the sampler's own counts are taken"));
    bool written = true;
    for (std::size_t ch = 0; ch < 2; ++ch) {
      for (std::size_t f = 0; f < numForests; ++f)
        written &= sameMoveSettings(
          TestPeer::forestMoveSettings(sampler->chain(ch), f), wanted[f]);
      if (hasVariance)
        written &= sameMoveSettings(
          TestPeer::varianceMoveSettings(sampler->chain(ch)), b, false);
    }
    check(written,
          what("every forest of every chain takes its own settings"));
    sampler.reset();
    destroyRngs(rngs);
  }
  rngState = savedRngState;
  printf("ok: per-forest move install\n");
}

// Installed before any run, the move install is creating with the settings:
// the same draws, bitwise, on every kind. Creation can state one mixture for
// both of the variance kind's forests and one mode for every forest, so the
// install states those.
static void testMoveSettingsMatchCreation() {
  std::uint64_t savedRngState = rngState;
  MoveFixtureData d;
  MoveSettings x, y;
  x.birthOrDeathProbability = 0.4; x.swapProbability = 0.1;
  x.changeProbability = 0.2; x.perturbProbability = 0.2;
  x.ruleGibbsProbability = 0.1; x.birthProbability = 0.45;
  x.perturbWidth = 3;
  y.birthOrDeathProbability = 0.5; y.changeProbability = 0.2;
  y.perturbProbability = 0.3; y.perturbWidth = 65533;
  for (LevelGibbsMode mode : {LevelGibbsMode::on, LevelGibbsMode::off}) {
    x.levelGibbs = mode;
    y.levelGibbs = mode;
    for (MoveKind kind : {MoveKind::variance, MoveKind::twoForests,
                          MoveKind::multinomial}) {
      const MoveSettings created[2] = {x, y};
      std::vector<ext_rng*> rngs;
      auto withSettings = makeMoveSampler(kind, d, 1, 77u, rngs, created, mode);
      auto installed = makeMoveSampler(kind, d, 1, 77u, rngs);
      std::vector<MoveSettings> forests(installed->numForests(), x);
      if (kind == MoveKind::twoForests) forests[1] = y;
      check(installed->setMoveSettings(
              forests, kind == MoveKind::variance ? &x : nullptr),
            "the install before any run is taken");
      Results results;
      withSettings->run(15, 5, results);
      installed->run(15, 5, results);
      check(moveRecordOf(*withSettings) == moveRecordOf(*installed),
            "installed before any run, the settings draw what creating with "
            "them draws");
      withSettings.reset();
      installed.reset();
      destroyRngs(rngs);
    }
  }
  rngState = savedRngState;
  printf("ok: per-forest move install matches creation\n");
}

// The level step reads each forest's own mode: on two forests, the second
// frozen after a common growth, (off, on) draws what (auto, auto) draws, auto
// being off on the growing forest and on on the frozen one, and (on, on) and
// (off, off) each differ. The step's place in the sweep is pinned against a
// hand-taken one: a sampler whose forests are all off, given each forest's
// step through TestPeer ahead of every one-sweep run, draws what the same
// sampler draws with every forest on - on two gaussian forests, where a step
// taken in the forest loop would follow the first forest's sweep. A drawn-k
// probit forest's step follows the augmentation draw that opens the sweep,
// so there the hand-taken step, ahead of the draw, draws differently. That
// arm does not pin the level step ahead of the rescaling step: both follow
// the draw, between it and the trees, where no hand-taken step reaches, so
// the two steps swapped, a valid kernel either way, pass it.
static void testLevelGibbsPerForest() {
  std::uint64_t savedRngState = rngState;
  MoveFixtureData d;
  MoveSettings frozen;
  frozen.birthOrDeathProbability = 0.0;
  frozen.changeProbability = 0.0;
  auto arm = [&](LevelGibbsMode first, LevelGibbsMode second) {
    std::vector<ext_rng*> rngs;
    auto sampler = makeMoveSampler(MoveKind::twoForests, d, 1, 91u, rngs);
    Results results;
    sampler->run(30, 0, results);
    MoveSettings growing;
    growing.levelGibbs = first;
    frozen.levelGibbs = second;
    check(sampler->setMoveSettings({growing, frozen}, nullptr),
          "the level arm's install is taken");
    sampler->run(20, 0, results);
    std::vector<double> record = moveRecordOf(*sampler);
    sampler.reset();
    destroyRngs(rngs);
    return record;
  };
  const LevelGibbsMode off = LevelGibbsMode::off, on = LevelGibbsMode::on,
                       automatic = LevelGibbsMode::automatic;
  std::vector<double> autoAuto = arm(automatic, automatic);
  check(arm(off, on) == autoAuto,
        "two forests: (off, on) draws what (auto, auto) draws, the second "
        "frozen");
  check(arm(on, on) != autoAuto, "two forests: (on, on) is not (auto, auto)");
  check(arm(off, off) != autoAuto,
        "two forests: (off, off) is not (auto, auto)");

  // the step's place: ahead of the forest loop and of the rescaling step
  for (bool probit : {false, true}) {
    auto pinned = [&](bool byHand) {
      std::vector<ext_rng*> rngs;
      std::unique_ptr<ConstantLeafSampler> sampler;
      std::vector<double> yBinary(d.n);
      if (probit) {
        for (std::size_t i = 0; i < d.n; ++i)
          yBinary[i] = d.y[i] > 1.0 ? 1.0 : 0.0;
        ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
        ext_rng_setSeed(rng, 93u);
        rngs.push_back(rng);
        SamplerOptions options;
        options.numTrees = 8;
        options.nodeScale = 3.0;
        options.updateK = true;
        options.kHyperprior.degreesOfFreedom = 1.5;
        options.kHyperprior.scale = 2.0;
        sampler = std::make_unique<ConstantLeafSampler>(
          d.x.data(), yBinary.data(), d.n, d.p, nullptr, nullptr,
          ResponseFamily::probit, 1.0, 3.0, 0.37804942330213542, options,
          rngs.data());
      } else {
        sampler = makeMoveSampler(MoveKind::twoForests, d, 1, 93u, rngs);
      }
      Results results;
      sampler->run(30, 0, results);
      MoveSettings mode;
      mode.levelGibbs = byHand ? LevelGibbsMode::off : LevelGibbsMode::on;
      check(sampler->setMoveSettings(
              std::vector<MoveSettings>(sampler->numForests(), mode), nullptr),
            "the pinning arm's install is taken");
      if (probit)
        check(TestPeer::forestRescaleApplies(sampler->chain(0)),
              "the pinning probit forest takes the rescaling step");
      for (std::size_t sweep = 0; sweep < 10; ++sweep) {
        if (byHand)
          for (std::size_t f = 0; f < sampler->numForests(); ++f)
            TestPeer::drawForestLevelShift(sampler->chain(0), f);
        sampler->run(1, 0, results);
      }
      std::vector<double> record = moveRecordOf(*sampler);
      sampler.reset();
      destroyRngs(rngs);
      return record;
    };
    if (probit)
      check(pinned(true) != pinned(false),
            "the probit level step follows the augmentation draw");
    else
      check(pinned(true) == pinned(false),
            "every forest's level step is taken ahead of the forest loop");
  }
  rngState = savedRngState;
  printf("ok: level gibbs per forest\n");
}

// ---------------------------------------------------------------------------
// The fitting function's leaf prior written after creation
// (Sampler::setFittingLeafPrior): on two chains, every sharer takes the k, its
// drawn flag and chi prior, each keeping its own leaf scale, and nothing else
// moves; a named sd is stated against the group's node scale; held to drawn
// starts at the k in force; a chain with no sharer refuses with nothing
// written; before any run the install draws what creation with it draws; the
// lone sharer moves between the map's held entry and the k path both ways, the
// one candidate stating an sd joins the k path, and one stating a df takes the
// size creation gives it. RNG-neutral (restores rngState; local seeded
// generators).
// ---------------------------------------------------------------------------
static void testFittingLeafPriorInstall() {
  std::uint64_t savedRngState = rngState;
  rngState = 616161u;
  const size_t n = 120, p = 3;
  std::vector<double> x(n * p), y(n), block(2 * n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    y[i] = std::sin(3.0 * x[i]) + x[i + n] + 0.3 * (runif01() - 0.5);
    double level = x[i + 2 * n] > 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - level;
    block[2 * i + 1] = level;
  }
  const double rawScale = 0.37804942330213542;
  std::vector<ext_rng*> allRngs;
  // forests with no basis of the counts given, each stating `sd` (NaN for
  // none) and `df`, beside a factor forest
  auto build = [&](const std::vector<size_t>& counts, double sd, double df,
                   const SamplerOptions& options, unsigned seed) {
    AmplitudeSpec spec;
    spec.family = ResponseFamily::gaussian;
    spec.forests.resize(counts.size() + 1);
    for (size_t f = 0; f < counts.size(); ++f) {
      spec.forests[f].forest.numTrees = counts[f];
      spec.forests[f].sd = sd;
      spec.forests[f].amplitudeDf = df;
    }
    ForestSpec& factor = spec.forests.back();
    factor.forest.numTrees = 6;
    factor.kind = ForestKind::levels;
    factor.basis = block.data();
    factor.numBasisColumns = 2;
    std::vector<ext_rng*> rngs = makeDrawRngs(2, seed);
    allRngs.insert(allRngs.end(), rngs.begin(), rngs.end());
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0, rawScale, options,
      spec, rngs.data());
  };
  auto optionsWith = [](double k) {
    SamplerOptions options;
    options.numChains = 2;
    options.nodeScale = 0.5;
    options.k = k;
    return options;
  };
  const double nan = std::numeric_limits<double>::quiet_NaN();
  auto record = [](ConstantLeafSampler& sampler) {
    Results results;
    sampler.run(5, 0, results);
    std::vector<double> out;
    for (std::size_t c = 0; c < 2; ++c) {
      Chain<ConstantGaussianLeaf>& chain = sampler.chain(c);
      for (std::size_t f = 0; f < chain.numForests(); ++f) {
        const std::vector<double>& total =
          TestPeer::totalFitsInForest(chain, f);
        out.insert(out.end(), total.begin(), total.end());
      }
    }
    return out;
  };
  const std::vector<size_t> pair = {38, 37};

  // ---- the group: k, drawn flag and chi prior on every sharer, each its own
  // leaf scale, the factor forest unmoved ----
  {
    auto sampler = build(pair, nan, nan, optionsWith(2.0), 61001u);
    ForestCalibration factor = sampler->forestCalibration(1, 2);
    double scale0 = sampler->forestCalibration(1, 0).priorScale;
    double scale1 = sampler->forestCalibration(1, 1).priorScale;
    FittingLeafPrior held;
    held.k = 3.0;
    check(sampler->setFittingLeafPrior(held), "fitting leaf prior: taken");
    bool written = true;
    for (std::size_t c = 0; c < 2; ++c)
      for (std::size_t f = 0; f < 2; ++f) {
        ForestCalibration calibration = sampler->forestCalibration(c, f);
        written = written && calibration.k == 3.0 &&
                  !calibration.kHasHyperprior;
      }
    check(written, "fitting leaf prior: every sharer on both chains holds k");
    check(sampler->forestCalibration(1, 0).priorScale == scale0 &&
            sampler->forestCalibration(1, 1).priorScale == scale1,
          "fitting leaf prior: sharers of 38 and 37 trees keep their own "
          "leaf scales");
    ForestCalibration after = sampler->forestCalibration(1, 2);
    check(after.k == factor.k && after.priorScale == factor.priorScale,
          "fitting leaf prior: the factor forest is not written");
    FittingLeafPrior drawn;
    drawn.updateK = true;
    drawn.kHyperprior.degreesOfFreedom = 3.0;
    drawn.kHyperprior.scale = 2.5;
    check(sampler->setFittingLeafPrior(drawn), "fitting leaf prior: drawn");
    bool fromInForce = true;
    for (std::size_t c = 0; c < 2; ++c)
      for (std::size_t f = 0; f < 2; ++f) {
        ForestCalibration calibration = sampler->forestCalibration(c, f);
        fromInForce = fromInForce && calibration.k == 3.0 &&
                      calibration.kHasHyperprior &&
                      calibration.kPriorScale == 2.5;
      }
    check(fromInForce, "fitting leaf prior: held to drawn starts at the k in "
                       "force, under the chi prior given");
    FittingLeafPrior named;
    named.namedSd = 0.8;
    check(sampler->setFittingLeafPrior(named), "fitting leaf prior: an sd");
    ForestCalibration first = sampler->forestCalibration(0, 0);
    double expected = 0.5 * first.responseScale / 0.8;
    check(first.k == expected &&
            sampler->forestCalibration(0, 1).k == expected,
          "fitting leaf prior: a named sd is stated against the group's node "
          "scale, not a sharer's leaf scale");
  }

  // ---- before any run, the install draws what creation draws ----
  {
    auto installed = build(pair, nan, nan, optionsWith(2.0), 61002u);
    FittingLeafPrior held;
    held.k = 3.0;
    installed->setFittingLeafPrior(held);
    auto created = build(pair, nan, nan, optionsWith(3.0), 61002u);
    check(record(*installed) == record(*created),
          "fitting leaf prior: an install before any run draws as creation");
  }

  // ---- no sharer: refused, nothing written ----
  {
    auto sampler = build(pair, 0.6, nan, optionsWith(2.0), 61003u);
    ForestCalibration before = sampler->forestCalibration(1, 0);
    FittingLeafPrior held;
    held.k = 3.0;
    check(!sampler->setFittingLeafPrior(held) &&
            sampler->forestCalibration(1, 0).k == before.k &&
            sampler->forestCalibration(1, 0).priorScale == before.priorScale,
          "fitting leaf prior: forests all stating sd refuse, writing "
          "nothing");
  }

  // ---- the lone sharer, both ways ----
  {
    const std::vector<size_t> one = {20};
    auto sampler = build(one, nan, nan, optionsWith(2.0), 61004u);
    double heldScale = sampler->forestCalibration(1, 0).priorScale;
    // the held entry reads as the sharer it is, at the default k
    check(TestPeer::sharers(sampler->chain(1)).empty() &&
            sampler->forestCalibration(1, 0).k == 2.0,
          "fitting leaf prior: the lone forest starts on the held entry");
    FittingLeafPrior three;
    three.k = 3.0;
    sampler->setFittingLeafPrior(three);
    check(TestPeer::sharers(sampler->chain(1)).size() == 1 &&
            sampler->forestCalibration(1, 0).k == 3.0 &&
            sampler->forestCalibration(1, 0).share == 1.0,
          "fitting leaf prior: a held 3 moves the lone forest to the k path");
    FittingLeafPrior two;
    sampler->setFittingLeafPrior(two);
    check(TestPeer::sharers(sampler->chain(1)).empty() &&
            sampler->forestCalibration(1, 0).k == 2.0 &&
            sampler->forestCalibration(1, 0).priorScale == heldScale,
          "fitting leaf prior: a held 2 moves it back, bitwise");
    auto installed = build(one, nan, nan, optionsWith(2.0), 61005u);
    installed->setFittingLeafPrior(three);
    auto created = build(one, nan, nan, optionsWith(3.0), 61005u);
    check(record(*installed) == record(*created),
          "fitting leaf prior: the lone forest at a held 3 draws as creation");
  }

  // ---- the one candidate stating an sd joins the k path ----
  {
    const std::vector<size_t> one = {20};
    auto sampler = build(one, 0.6, nan, optionsWith(2.0), 61006u);
    FittingLeafPrior three;
    three.k = 3.0;
    check(sampler->setFittingLeafPrior(three) &&
            sampler->forestCalibration(1, 0).share == 1.0 &&
            sampler->forestCalibration(1, 0).k == 3.0 &&
            std::isnan(sampler->forestCalibration(1, 0).namedSd),
          "fitting leaf prior: the one candidate's sd goes and it takes k");
    auto created = build(one, nan, nan, optionsWith(3.0), 61006u);
    check(sampler->forestCalibration(1, 0).priorScale ==
            created->forestCalibration(1, 0).priorScale,
          "fitting leaf prior: at creation's leaf scale");
  }

  // ---- the one candidate stating a df takes creation's size, no k ----
  {
    const std::vector<size_t> one = {20};
    auto sampler = build(one, nan, 3.0, optionsWith(2.0), 61007u);
    Results results;
    sampler->run(3, 0, results);
    std::vector<double> amplitudes(sampler->chain(0).totalAmplitudes());
    sampler->chain(0).amplitudes(amplitudes.data());
    FittingLeafPrior three;
    three.k = 3.0;
    check(sampler->setFittingLeafPrior(three),
          "fitting leaf prior: the df candidate takes it");
    auto created = build(one, nan, 3.0, optionsWith(3.0), 61007u);
    std::vector<double> after(amplitudes.size());
    sampler->chain(0).amplitudes(after.data());
    check(sampler->forestCalibration(0, 0).mapSd ==
              created->forestCalibration(0, 0).mapSd &&
            sampler->forestCalibration(0, 0).k == 1.0 &&
            std::isnan(sampler->forestCalibration(0, 0).namedSd) &&
            after == amplitudes,
          "fitting leaf prior: the df candidate's size is creation's, its "
          "coefficient and k unmoved");
    FittingLeafPrior none;
    none.k = std::numeric_limits<double>::infinity();
    check(!sampler->setFittingLeafPrior(none) &&
            sampler->forestCalibration(1, 0).mapSd ==
              created->forestCalibration(1, 0).mapSd,
          "fitting leaf prior: a prior giving no size is refused, writing "
          "nothing");
  }

  for (ext_rng* rng : allRngs) ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: fitting leaf prior install\n");
}

// ---------------------------------------------------------------------------
// Forests that share one prior total (forestSharers): one or more forests with
// no basis that state no sd take the single-forest chain's leaf prior, each an
// equal part of its variance, so a sharer's node scale is the lone forest's
// times sqrt(1 / K) whatever its tree count; one k for the group, drawn from
// every sharer's leaves standardized by its own scale; the probit rescaling
// step and the logistic collapsed rescaling move scaling the sharers alone and
// reading every other forest's fit as offset; drawn coefficients on forests
// with no basis starting at 1 where two or more have none. A forest stating
// sd, and a lone forest with no basis, keep the map's own entry. RNG-neutral
// (restores rngState; local seeded generators).
// ---------------------------------------------------------------------------
static void testForestsSharedTotal() {
  std::uint64_t savedRngState = rngState;
  rngState = 515151u;
  const size_t n = 160, p = 3;
  auto normal = [] {
    double u1 = runif01(), u2 = runif01();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
  };
  std::vector<double> x(n * p), y(n), yBinary(n), offset(n), block(2 * n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double eta = std::sin(3.0 * x[i]) + x[i + n] - 0.5 * x[i + 2 * n];
    y[i] = eta + 0.3 * normal();
    yBinary[i] = eta - 0.2 + normal() > 0.0 ? 1.0 : 0.0;
    offset[i] = 0.4 * (x[i + 2 * n] - 0.5);
    double level = x[i + 2 * n] > 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - level;
    block[2 * i + 1] = level;
  }
  const double rawScale = 0.37804942330213542;
  auto ulps = [](double actual, double expected, double count) {
    return std::fabs(actual - expected) <=
           count * std::numeric_limits<double>::epsilon() * std::fabs(expected);
  };
  std::vector<ext_rng*> allRngs;
  auto rngsFor = [&](unsigned seed) {
    std::vector<ext_rng*> rngs = makeDrawRngs(1, seed);
    allRngs.push_back(rngs[0]);
    return rngs;
  };
  auto optionsFor = [](ResponseFamily family, bool drawn) {
    SamplerOptions options;
    options.numChains = 1;
    options.nodeScale = family == ResponseFamily::gaussian ? 0.5 : 3.0;
    options.updateK = drawn;
    options.kHyperprior.degreesOfFreedom = 1.5;
    options.kHyperprior.scale = 2.0;
    return options;
  };
  // the sharers' counts, then what stands beside them: nothing, a forest with
  // no basis stating sd 0.6, or a drawn two-level factor forest
  enum class Beside { alone, statedSd, factor };
  auto build = [&](ResponseFamily family, const std::vector<size_t>& counts,
                   Beside beside, const SamplerOptions& options, unsigned seed,
                   const double* offsetIn = nullptr) {
    AmplitudeSpec spec;
    spec.family = family;
    size_t K = counts.size();
    spec.forests.resize(K + (beside == Beside::alone ? 0 : 1));
    for (size_t f = 0; f < K; ++f) spec.forests[f].forest.numTrees = counts[f];
    if (beside != Beside::alone) {
      ForestSpec& extra = spec.forests[K];
      extra.forest.numTrees = 6;
      if (beside == Beside::statedSd) {
        extra.sd = 0.6;
      } else {
        extra.kind = ForestKind::levels;
        extra.basis = block.data();
        extra.numBasisColumns = 2;
      }
    }
    std::vector<ext_rng*> rngs = rngsFor(seed);
    return std::make_unique<ConstantLeafSampler>(
      x.data(),
      family == ResponseFamily::gaussian ? y.data() : yBinary.data(), n, p,
      nullptr, offsetIn, 1.0, 3.0, rawScale, options, spec, rngs.data());
  };
  auto buildLone = [&](ResponseFamily family, size_t numTrees,
                       SamplerOptions options, unsigned seed) {
    options.numTrees = numTrees;
    std::vector<ext_rng*> rngs = rngsFor(seed);
    return std::make_unique<ConstantLeafSampler>(
      x.data(),
      family == ResponseFamily::gaussian ? y.data() : yBinary.data(), n, p,
      nullptr, nullptr, family, 1.0, 3.0, rawScale, options, rngs.data());
  };
  Results empty;

  // ---- which forests share ----
  {
    std::vector<ForestSpec> specs(3);
    bool chosen = forestSharers(specs) == std::vector<std::size_t>{0, 1, 2};
    specs[1].sd = 0.5;
    chosen = chosen && forestSharers(specs) == std::vector<std::size_t>{0, 2};
    specs[2].kind = ForestKind::levels;
    chosen = chosen && forestSharers(specs) == std::vector<std::size_t>{0};
    specs[1].sd = std::numeric_limits<double>::quiet_NaN();
    specs[1].sdMultiple = 1.5;
    chosen = chosen && forestSharers(specs) == std::vector<std::size_t>{0};
    specs[0].sd = 0.5;
    chosen = chosen && forestSharers(specs).empty();
    std::vector<ForestSpec> withDf(3);
    withDf[1].amplitudeDf = 3.0;
    chosen = chosen && forestSharers(withDf) == std::vector<std::size_t>{0, 2};
    check(chosen, "shared total: the sharers are the forests with no basis "
                  "stating no sd and no df, a lone one among them");
  }

  // ---- which forests take the leaf prior: the bridge's backstop ----
  {
    std::vector<ForestSpec> specs(2);
    bool takes = forestsTakeLeafPrior(specs);
    specs[0].sd = 0.5;
    takes = takes && forestsTakeLeafPrior(specs);
    specs[1].sdMultiple = 1.5;
    bool stated = !forestsTakeLeafPrior(specs);
    specs[1].sdMultiple = std::numeric_limits<double>::quiet_NaN();
    specs[1].kind = ForestKind::levels;
    stated = stated && !forestsTakeLeafPrior(specs);
    // a df and no sd takes the leaf prior's size as its median, sharing none
    std::vector<ForestSpec> withDf(1);
    withDf[0].amplitudeDf = 1.0;
    takes = takes && forestsTakeLeafPrior(withDf);
    check(takes, "takes the leaf prior: a forest with no basis stating no sd, "
                 "with or without a df");
    check(stated, "takes the leaf prior: not a forest stating its size, nor a "
                  "forest with a basis");
  }

  // ---- the map: the lone forest's node scale times sqrt(1 / K) ----
  const std::vector<std::vector<size_t>> countSets = {
    {10, 10}, {5, 15}, {7, 7, 6}};
  bool scaled = true, priors = true, held = true;
  unsigned seed = 6100;
  for (ResponseFamily family :
       {ResponseFamily::gaussian, ResponseFamily::probit}) {
    for (bool drawn : {false, true}) {
      SamplerOptions options = optionsFor(family, drawn);
      auto lone = buildLone(family, 20, options, seed++);
      ForestCalibration loneCalibration = lone->forestCalibration(0, 0);
      for (const std::vector<size_t>& counts : countSets) {
        auto sampler = build(family, counts, Beside::alone, options, seed++);
        Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
        double K = static_cast<double>(counts.size());
        scaled = scaled && TestPeer::sharers(chain).size() == counts.size();
        for (size_t f = 0; f < counts.size(); ++f) {
          ForestCalibration calibration = sampler->forestCalibration(0, f);
          double m = static_cast<double>(counts[f]);
          scaled = scaled &&
                   ulps(TestPeer::leafScale(chain, f),
                        options.nodeScale * std::sqrt(1.0 / K) / std::sqrt(m),
                        4.0) &&
                   ulps(calibration.priorScale,
                        loneCalibration.priorScale * std::sqrt(1.0 / K), 8.0) &&
                   calibration.share == 1.0 / K;
          priors = priors && calibration.k == loneCalibration.k &&
                   calibration.kHasHyperprior == drawn &&
                   (!drawn || calibration.kPriorScale ==
                                loneCalibration.kPriorScale);
          held = held && calibration.amplitudeHeld;
        }
      }
    }
  }
  check(scaled, "shared total: each sharer's node scale is the lone forest's "
                "times sqrt(1 / K), at equal and unequal counts");
  check(priors, "shared total: the sharers take the lone forest's k and k "
                "prior, held and drawn");
  check(held, "shared total: every sharer's coefficient is held");

  // ---- a forest stating sd beside sharers, and a lone forest, keep the map
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false);
    auto sampler = build(ResponseFamily::gaussian, {10, 10}, Beside::statedSd,
                         options, 6201);
    Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
    ForestCalibration stated = sampler->forestCalibration(0, 2);
    ForestStatement statement;
    statement.sd = 0.6;
    double oneForestSize = singleForestDefaultSize() / stated.mapAnchor;
    ForestMapEntry entry =
      forestMapEntry(statement, ForestKind::none,
                     stated.mapUnit, oneForestSize,
                     std::numeric_limits<double>::quiet_NaN());
    check(TestPeer::sharers(chain) == std::vector<std::size_t>{0, 1} &&
            sampler->forestCalibration(0, 0).share == 0.5 &&
            sampler->forestCalibration(0, 1).share == 0.5,
          "shared total: a forest stating sd is outside the share");
    check(std::isnan(stated.share) && stated.k == 1.0 &&
            TestPeer::leafScale(chain, 2) ==
              entry.nodeScale(stated.mapAnchor) / std::sqrt(6.0),
          "shared total: a forest stating sd keeps its own map entry");

    auto single = build(ResponseFamily::gaussian, {12}, Beside::factor,
                        options, 6202);
    Chain<ConstantGaussianLeaf>& singleChain = single->chain(0);
    ForestCalibration plain = single->forestCalibration(0, 0);
    ForestMapEntry heldEntry =
      forestMapEntry(ForestStatement{}, ForestKind::none, plain.mapUnit,
                     singleForestDefaultSize() / plain.mapAnchor,
                     std::numeric_limits<double>::quiet_NaN());
    check(TestPeer::sharers(singleChain).empty() && plain.share == 1.0 &&
            plain.k == 2.0 && !plain.kHasHyperprior && plain.amplitudeHeld &&
            ulps(plain.priorScale / plain.k, plain.mapSd, 4.0) &&
            TestPeer::leafScale(singleChain, 0) ==
              heldEntry.nodeScale(plain.mapAnchor) / std::sqrt(12.0),
          "shared total: a lone forest with no basis at a held k of 2 keeps "
          "the map's held entry, operand for operand, and reads k 2");
    check(sampler->setForestMapSd(2, 0.7) &&
            !sampler->setForestMapSd(2, -1.0) &&
            !sampler->setForestMapSd(3, 0.7),
          "shared total: a stated forest's sd is restated, a bad sd and a "
          "forest past the last refused");

    SamplerOptions named = optionsFor(ResponseFamily::gaussian, false);
    named.namedSd = 0.7;
    auto namedSampler = build(ResponseFamily::gaussian, {10, 10},
                              Beside::statedSd, named, 6203);
    check(namedSampler->forestCalibration(0, 0).namedSd == 0.7 &&
            namedSampler->forestCalibration(0, 1).namedSd == 0.7 &&
            namedSampler->forestCalibration(0, 2).namedSd != 0.7,
          "shared total: a sharer reads the group's named sd");
  }

  // ---- a drawn k is recorded and delivered wherever the sharers stand ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, true);
    AmplitudeSpec spec;
    spec.family = ResponseFamily::gaussian;
    spec.forests.resize(3);
    spec.forests[0].sd = 0.6;
    for (ForestSpec& forest : spec.forests) forest.forest.numTrees = 5;
    std::vector<ext_rng*> rngs = rngsFor(6210);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr, 1.0,
                                3.0, rawScale, options, spec, rngs.data());
    std::vector<double> recorded(4), delivered;
    Results results;
    results.k = recorded.data();
    DrawHook hook;
    hook.fn = [](void* context, const DrawInfo* draw) {
      static_cast<std::vector<double>*>(context)->push_back(draw->k);
      return 0;
    };
    hook.context = &delivered;
    sampler.run(3, 4, results, {}, {}, hook, nullptr);
    Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
    double groupK = TestPeer::forestKAt(chain, 1);
    check(TestPeer::forestKAt(chain, 0) == 1.0 && recorded[3] == groupK &&
            recorded[0] != 1.0,
          "shared total: the fit records the group's k with a stated forest "
          "first");
    check(delivered == recorded,
          "shared total: the draw hook delivers the group's k with a stated "
          "forest first");
  }

  // ---- one k for the group, drawn from every sharer's leaves ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, true);
    auto sampler =
      build(ResponseFamily::gaussian, {5, 15}, Beside::alone, options, 6301);
    Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
    bool oneK = true;
    std::vector<double> kDraws(4);
    Results results;
    results.k = kDraws.data();
    for (size_t r = 0; r < 5; ++r) {
      sampler->run(3, 4, results);
      oneK = oneK && TestPeer::forestKAt(chain, 0) ==
                       TestPeer::forestKAt(chain, 1) &&
             kDraws[3] == TestPeer::forestKAt(chain, 0);
    }
    check(oneK, "shared total: every sharer carries the one k, the k the "
                "fit records");

    double pooled = 0.0, leaves = 0.0, firstScaleOnly = 0.0, firstOnly = 0.0;
    bool statistics = true;
    for (size_t f = 0; f < 2; ++f) {
      double sumSquares = 0.0, count = 0.0;
      for (size_t t = 0; t < (f == 0 ? 5u : 15u); ++t) {
        const Tree& tree = TestPeer::forestTree(chain, f, t);
        const std::vector<double>& mu = TestPeer::forestMuByTree(chain, f, t);
        std::vector<int32_t> bottoms;
        tree.fillBottom(0, bottoms);
        for (int32_t b : bottoms) {
          if (tree.at(b).numObservations == 0) continue;
          sumSquares += mu[static_cast<size_t>(b)] * mu[static_cast<size_t>(b)];
          count += 1.0;
        }
      }
      std::pair<double, double> stat = TestPeer::kStatistic(chain, f);
      statistics = statistics &&
                   std::fabs(stat.first - sumSquares) <= 1e-12 * sumSquares &&
                   stat.second == count;
      double scale = TestPeer::leafScale(chain, f);
      double firstScale = TestPeer::leafScale(chain, 0);
      pooled += sumSquares / (scale * scale);
      firstScaleOnly += sumSquares / (firstScale * firstScale);
      if (f == 0) firstOnly = sumSquares / (scale * scale);
      leaves += count;
    }
    ext_rng* rng = TestPeer::rng(chain);
    ext_rng* reference = cloneRng(rng);
    double expected = TestPeer::kHyperpriorAt(chain, 0).draw(reference, pooled,
                                                            leaves, 1.0);
    TestPeer::drawSharedK(chain);
    ext_rng_destroy(reference);
    double k = TestPeer::forestKAt(chain, 0);
    check(statistics && std::fabs(k - expected) <= 1e-12 * expected &&
            TestPeer::forestKAt(chain, 1) == k &&
            std::fabs(firstScaleOnly - pooled) > 1e-3 * pooled &&
            std::fabs(firstOnly - pooled) > 1e-3 * pooled,
          "shared total: the group's k draws from every sharer's leaves, each "
          "over its own leaf scale");

    // the single-forest blocks() chain of the same counts: equal leaf scales
    // tree for tree, and the same standardized statistic on these leaves
    const std::vector<std::int32_t> blockOfColumn = {0, 1, 1};
    const std::vector<size_t> treeCounts = {5, 15};
    SamplerOptions blocksOptions = optionsFor(ResponseFamily::gaussian, true);
    blocksOptions.numTrees = 20;
    blocksOptions.numBlocks = 2;
    blocksOptions.blockOfColumn = blockOfColumn.data();
    blocksOptions.blockTreeCounts = treeCounts.data();
    std::vector<ext_rng*> blocksRngs = rngsFor(6302);
    auto blocks = std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, rawScale, blocksOptions, blocksRngs.data());
    Chain<ConstantGaussianLeaf>& blocksChain = blocks->chain(0);
    const std::vector<double>& factors =
      TestPeer::blockScaleFactor(blocksChain, 0);
    double blocksScale = TestPeer::leafScale(blocksChain, 0);
    bool equalScales = factors.size() == 2;
    for (size_t g = 0; equalScales && g < 2; ++g)
      equalScales = ulps(blocksScale * factors[g],
                         TestPeer::leafScale(chain, g), 8.0);
    double blocksStatistic = 0.0;
    for (size_t f = 0; equalScales && f < 2; ++f) {
      double sumSquares = TestPeer::kStatistic(chain, f).first;
      blocksStatistic += sumSquares / (factors[f] * factors[f]) /
                         (blocksScale * blocksScale);
    }
    check(equalScales &&
            std::fabs(blocksStatistic - pooled) <= 1e-12 * pooled,
          "shared total: sharers and the blocks() groups of the same counts "
          "have equal leaf scales and k statistics");
  }

  // ---- the moves along the scale orbit on the sharers: the probit step and,
  // under logistic, the collapsed move ----
  for (ResponseFamily family :
       {ResponseFamily::probit, ResponseFamily::logistic})
    for (Beside beside : {Beside::alone, Beside::statedSd, Beside::factor}) {
      const bool probit = family == ResponseFamily::probit;
      const std::string label =
        std::string(probit ? "the rescaling step, " : "the collapsed move, ") +
        (beside == Beside::alone      ? "alone"
         : beside == Beside::statedSd ? "beside a stated sd"
                                      : "beside a factor");
      SamplerOptions options = optionsFor(family, true);
      auto sampler = build(family, {6, 6}, beside, options,
                           (probit ? 6400 : 6450) +
                             static_cast<unsigned>(beside),
                           offset.data());
      Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
      sampler->run(30, 0, empty);
      std::size_t numForests = sampler->numForests();
      bool admitted = probit ? TestPeer::forestRescaleApplies(chain)
                             : TestPeer::collapsedRescaleApplies(chain);

      auto forestFit = [&](size_t f, size_t i) {
        double fit = 0.0;
        for (size_t t = 0; t < 6; ++t)
          fit += TestPeer::forestMuByTree(chain, f, t)
                   [TestPeer::forestLeafOf(chain, f, t)[i]];
        return fit;
      };
      // the other forest's fit is the one the chain holds, which the move only
      // reads: a coefficient drawn near 0 leaves it further from its leaves
      std::vector<std::vector<double>> otherMu;
      std::vector<double> otherFits;
      if (numForests > 2) {
        for (size_t t = 0; t < 6; ++t)
          otherMu.push_back(TestPeer::forestMuByTree(chain, 2, t));
        otherFits = TestPeer::totalFitsInForest(chain, 2);
      }
      std::vector<double> amplitudes(sampler->totalAmplitudes());
      sampler->amplitudes(0, amplitudes.data());
      auto otherFit = [&](size_t i) {
        if (beside == Beside::alone) return 0.0;
        double multiplier = beside == Beside::statedSd
          ? amplitudes[2]
          : amplitudes[2] * block[2 * i] + amplitudes[3] * block[2 * i + 1];
        return multiplier * otherFits[i];
      };
      // the target read off the leaves, the latents or the response, and the
      // offset: the sharers' summed fit scaled, every other forest's fit and
      // the offset held, and k's prior along the orbit
      const KHyperprior& prior = TestPeer::kHyperpriorAt(chain, 0);
      const double k = TestPeer::forestKAt(chain, 0);
      const double* z = TestPeer::latents(chain);
      std::vector<double> scaledFit(n), heldFit(n), zBefore(z, z + n);
      double residualSquares = 0.0, offsetCross = 0.0;
      for (size_t i = 0; i < n; ++i) {
        scaledFit[i] = forestFit(0, i) + forestFit(1, i);
        heldFit[i] = otherFit(i) + offset[i];
        double residual = z[i] - scaledFit[i];
        residualSquares += residual * residual;
        offsetCross += heldFit[i] * residual;
      }
      double power = static_cast<double>(n) - prior.degreesOfFreedom;
      auto logDensity = [&](double v) {
        double e = std::exp(v);
        if (probit)
          return power * v - 0.5 * residualSquares * e * e + offsetCross * e -
                 k * k / (2.0 * prior.scale * prior.scale) / (e * e);
        double sum = 0.0;
        for (size_t i = 0; i < n; ++i)
          sum += logisticRowLogLikelihood(yBinary[i], 1.0, 1.0,
                                          e * scaledFit[i] + heldFit[i]);
        double kTerm = k / e / prior.scale;
        return -prior.degreesOfFreedom * v - 0.5 * kTerm * kTerm + sum;
      };
      ext_rng* reference = cloneRng(TestPeer::rng(chain));
      double expected = std::exp(sliceFromZero(
        reference,
        logDensity,
        probit ? rescaleSliceWidth : collapsedRescaleSliceWidth,
        rescaleSliceStepLimit
      ));
      ext_rng_destroy(reference);

      double factor = 1.0;
      bool taken = probit ? TestPeer::drawForestRescale(chain, &factor)
                          : TestPeer::drawCollapsedRescale(chain, &factor);
      check(admitted && taken && factor != 1.0 &&
              std::fabs(factor - expected) <= 1e-9 * expected,
            ("shared total: the move is admitted and draws from its "
             "conditional with the other forests' fit held beside the "
             "offset, " + label).c_str());

      // the probit step scales the latents with the leaves; the collapsed
      // move reads none and leaves them
      bool scaledState = TestPeer::forestKAt(chain, 0) == k / factor &&
                         TestPeer::forestKAt(chain, 1) == k / factor;
      for (size_t i = 0; i < n; ++i)
        scaledState = scaledState &&
          (probit ? ulps(TestPeer::latents(chain)[i], factor * zBefore[i], 2.0)
                  : TestPeer::latents(chain)[i] == zBefore[i]);
      double largest = 0.0;
      for (size_t i = 0; i < n; ++i)
        for (size_t f = 0; f < 2; ++f) {
          double cached = TestPeer::totalFitsInForest(chain, f)[i];
          largest = std::max(largest, std::fabs(cached - forestFit(f, i)));
        }
      const double* combined = TestPeer::combinedFits(chain);
      double combinedGap = 0.0, scaledGap = 0.0;
      for (size_t i = 0; i < n; ++i) {
        double sharersFit = forestFit(0, i) + forestFit(1, i);
        combinedGap = std::max(combinedGap,
                               std::fabs(combined[i] - (sharersFit + otherFit(i))) /
                                 (1.0 + std::fabs(combined[i])));
        scaledGap = std::max(scaledGap,
                             std::fabs(sharersFit - factor * scaledFit[i]));
      }
      check(scaledState && largest <= 1e-12 && combinedGap <= 1e-12 &&
              scaledGap <= 1e-12 * (1.0 + factor),
            ("shared total: after the move every sharer's leaves are scaled "
             "and k divided, their fits and the combined fits equal a "
             "re-derivation, " + label).c_str());
      bool othersStill = true;
      if (numForests > 2) {
        std::vector<double> after(sampler->totalAmplitudes());
        sampler->amplitudes(0, after.data());
        for (size_t t = 0; t < 6; ++t)
          othersStill = othersStill &&
                        TestPeer::forestMuByTree(chain, 2, t) == otherMu[t];
        othersStill = othersStill && after == amplitudes &&
                      TestPeer::totalFitsInForest(chain, 2) == otherFits;
      }
      check(othersStill,
            ("shared total: no other forest's leaves, coefficient or fits "
             "move, " + label).c_str());
    }

  // ---- held sharers, and the starts ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false);
    auto sampler = build(ResponseFamily::gaussian, {8, 8}, Beside::factor,
                         options, 6501);
    sampler->run(10, 0, empty);
    std::vector<double> amplitudes(sampler->totalAmplitudes());
    sampler->amplitudes(0, amplitudes.data());
    check(amplitudes[0] == 1.0 && amplitudes[1] == 1.0,
          "shared total: the sharers' coefficients stay at 1");

    // two forests with no basis, each stating sd and drawing its coefficient:
    // both start at 1; one, second after a factor, starts by position
    auto startsOf = [&](std::vector<ForestSpec> forests, unsigned seedIn) {
      AmplitudeSpec spec;
      spec.forests = std::move(forests);
      std::vector<ext_rng*> rngs = rngsFor(seedIn);
      ConstantLeafSampler starts(x.data(), y.data(), n, p, nullptr, nullptr,
                                 1.0, 3.0, rawScale, options, spec,
                                 rngs.data());
      std::vector<double> values(starts.totalAmplitudes());
      starts.amplitudes(0, values.data());
      return values;
    };
    ForestSpec plain, factorSpec;
    plain.forest.numTrees = 5;
    plain.sdMultiple = 0.5;
    plain.amplitudeDf = 1.0;
    factorSpec.forest.numTrees = 5;
    factorSpec.kind = ForestKind::levels;
    factorSpec.basis = block.data();
    factorSpec.numBasisColumns = 2;
    std::vector<double> two = startsOf({plain, factorSpec, plain}, 6502);
    std::vector<double> one = startsOf({factorSpec, plain}, 6503);
    std::vector<double> adjacent = startsOf({plain, plain}, 6504);
    check(two.size() == 4 && two[0] == 2.0 && two[3] == 2.0 &&
            adjacent.size() == 2 && adjacent[0] == 2.0 && adjacent[1] == 2.0,
          "shared total: with two forests with no basis each drawn "
          "coefficient starts at 1 over its size");
    check(one.size() == 3 && one[2] == 0.0,
          "shared total: with one, its drawn coefficient starts by position");
  }

  // ---- a lone forest with no basis beside a factor, and what it states ----
  auto beside = [&](ResponseFamily family, const SamplerOptions& options,
                    const ForestStatement& statement, unsigned seed) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(2);
    static_cast<ForestStatement&>(spec.forests[0]) = statement;
    spec.forests[0].forest.numTrees = 12;
    spec.forests[1].forest.numTrees = 6;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = block.data();
    spec.forests[1].numBasisColumns = 2;
    std::vector<ext_rng*> rngs = rngsFor(seed);
    return std::make_unique<ConstantLeafSampler>(
      x.data(),
      family == ResponseFamily::gaussian ? y.data() : yBinary.data(), n, p,
      nullptr, nullptr, 1.0, 3.0, rawScale, options, spec, rngs.data());
  };
  auto drawsOf = [&](ConstantLeafSampler& sampler, size_t sweeps) {
    std::vector<double> sigma(sweeps), fits(n * sweeps);
    Results results;
    results.sigma = sigma.data();
    results.trainingFits = fits.data();
    sampler.run(0, sweeps, results);
    fits.insert(fits.end(), sigma.begin(), sigma.end());
    return fits;
  };
  const double noScale = std::numeric_limits<double>::quiet_NaN();
  const double chiMedian = 2.0 * std::sqrt(ext_quantileOfChiSquared(0.5, 1.5));
  {
    // at a held k of 2, the bits of the held entry stated as a multiple
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false);
    auto lone = beside(ResponseFamily::gaussian, options, ForestStatement{}, 6601);
    ForestStatement spelled;
    spelled.updateAmplitude = false;
    spelled.sdMultiple =
      singleForestDefaultSize() / lone->forestCalibration(0, 0).mapAnchor;
    auto twin = beside(ResponseFamily::gaussian, options, spelled, 6601);
    check(drawsOf(*lone, 25) == drawsOf(*twin, 25),
          "lone sharer: at a held k of 2 it draws bitwise the map's held entry");

    // a k other than 2 takes the group's path, its leaf scale the lone
    // forest's
    options.k = 3.0;
    auto three = beside(ResponseFamily::gaussian, options, ForestStatement{}, 6602);
    ForestCalibration read = three->forestCalibration(0, 0);
    check(TestPeer::sharers(three->chain(0)) == std::vector<std::size_t>{0} &&
            read.share == 1.0 && read.k == 3.0 && read.amplitudeHeld &&
            TestPeer::leafScale(three->chain(0), 0) == 0.5 / std::sqrt(12.0),
          "lone sharer: at a held k of 3 it takes that k on the lone forest's "
          "leaf scale");

    // a drawn k under probit: the k moves, and the rescaling step is admitted
    SamplerOptions drawn = optionsFor(ResponseFamily::probit, true);
    auto probit = beside(ResponseFamily::probit, drawn, ForestStatement{}, 6603);
    ForestCalibration before = probit->forestCalibration(0, 0);
    check(before.share == 1.0 && before.kHasHyperprior && before.amplitudeHeld &&
            TestPeer::leafScale(probit->chain(0), 0) == 3.0 / std::sqrt(12.0),
          "lone sharer: under probit it draws k on the lone forest's scale");
    drawsOf(*probit, 10);
    check(probit->forestCalibration(0, 0).k != before.k &&
            TestPeer::forestRescaleApplies(probit->chain(0)) &&
            probit->forestCalibration(0, 1).k == 1.0,
          "lone sharer: its k moves, the step is admitted, the factor's k is 1");

    // a write of its sd takes it out of the leaf prior: a creation at that sd
    ForestStatement statedSd;
    statedSd.sd = 0.7;
    for (ResponseFamily family :
         {ResponseFamily::gaussian, ResponseFamily::probit}) {
      bool isGaussian = family == ResponseFamily::gaussian;
      SamplerOptions writeOptions = optionsFor(family, !isGaussian);
      auto written = beside(family, writeOptions, ForestStatement{}, 6604);
      auto created = beside(family, writeOptions, statedSd, 6604);
      check(written->setForestMapSd(0, 0.7),
            "lone sharer: a write of its sd is taken");
      ForestCalibration after = written->forestCalibration(0, 0);
      check(std::isnan(after.share) && after.k == 1.0 &&
              !after.kHasHyperprior && after.namedSd == 0.7 &&
              after.mapSd == 0.7 &&
              TestPeer::sharers(written->chain(0)).empty() &&
              TestPeer::leafScale(written->chain(0), 0) ==
                TestPeer::leafScale(created->chain(0), 0),
            "lone sharer: which leaves the leaf prior, its k pinned");
      check(drawsOf(*written, 15) == drawsOf(*created, 15),
            "lone sharer: and the sweeps are a creation's at that sd");
    }
  }

  // ---- a forest with no basis stating a df and no sd: the size ----
  {
    ForestStatement statement;
    statement.amplitudeDf = 1.0;
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false);
    auto held2 = beside(ResponseFamily::gaussian, options, statement, 6701);
    ForestCalibration read = held2->forestCalibration(0, 0);
    check(!read.amplitudeHeld && std::isnan(read.share) && read.k == 1.0 &&
            TestPeer::mapEntry(held2->chain(0), 0).nodeScaleFactor ==
              0.25 / read.mapAnchor &&
            read.amplitudePriorScale == 1.0 &&
            TestPeer::sharers(held2->chain(0)).empty(),
          "median: at a held k of 2 the size that k gives, the forest with no "
          "k of its own and no sharer");
    options.k = 4.0;
    auto held4 = beside(ResponseFamily::gaussian, options, statement, 6702);
    check(TestPeer::mapEntry(held4->chain(0), 0).nodeScaleFactor ==
            0.5 / 4.0 / read.mapAnchor,
          "median: at a held k of 4 the size that k gives");

    // the chi prior's median k, at df 1.5 and scale 2: 1.906
    checkNear(chiMedian, 1.906131, 1.0e-6,
              "median: the chi prior's median k, scale times root chi-square");
    SamplerOptions drawn = optionsFor(ResponseFamily::probit, true);
    auto probit = beside(ResponseFamily::probit, drawn, statement, 6703);
    read = probit->forestCalibration(0, 0);
    checkNear(read.mapSd, 3.0 / chiMedian, 1.0e-12,
              "median: under probit node scale over the chi median");
    checkNear(read.mapSd, 1.574, 5.0e-4, "median: 1.574 under probit");
    check(read.k == 1.0 && !read.kHasHyperprior && !read.amplitudeHeld,
          "median: a drawn k leaves the forest with no k");
    SamplerOptions drawnLogistic = optionsFor(ResponseFamily::logistic, true);
    drawnLogistic.nodeScale = 3.0 * std::numbers::pi / std::sqrt(3.0);
    auto logistic =
      beside(ResponseFamily::logistic, drawnLogistic, statement, 6704);
    checkNear(logistic->forestCalibration(0, 0).mapSd, 2.8547, 5.0e-4,
              "median: 2.85 under logistic, in the link's units");

    // a named sd as given where fixed; under a drawn k it is the scale of an
    // inverse chi prior, whose median is that scale over the chi's median
    SamplerOptions named = optionsFor(ResponseFamily::gaussian, false);
    named.namedSd = 0.7;
    auto namedFixed = beside(ResponseFamily::gaussian, named, statement, 6705);
    check(ulps(namedFixed->forestCalibration(0, 0).mapSd, 0.7, 4.0),
          "median: a named sd as given");
    named.updateK = true;
    auto namedDrawn = beside(ResponseFamily::gaussian, named, statement, 6706);
    check(ulps(namedDrawn->forestCalibration(0, 0).mapSd,
               0.7 / named.kHyperprior.medianAtUnitScale(), 4.0),
          "median: and under a drawn k");

    // a prior on k with no median gives no size
    SamplerOptions flat = optionsFor(ResponseFamily::probit, true);
    flat.kHyperprior.scale = HUGE_VAL;
    bool refused = false;
    try {
      beside(ResponseFamily::probit, flat, statement, 6707);
    } catch (const std::invalid_argument&) {
      refused = true;
    }
    check(refused, "median: a flat prior on k has no median to take");
    // the hold reads the statement: a df that is stated is never held, +inf
    // included, which states a normal coefficient
    {
      ForestStatement infinite;
      infinite.amplitudeDf = std::numeric_limits<double>::infinity();
      check(forestMapEntry(infinite, ForestKind::none, 1.0, 1.0, 1.0)
              .amplitudePrior.update,
            "hold: an infinite df is stated, and draws");
    }

    // a stated sd leaves the leaf prior out of it
    statement.sd = 0.9;
    auto statedSd = beside(ResponseFamily::probit, drawn, statement, 6708);
    check(statedSd->forestCalibration(0, 0).mapSd == 0.9,
          "median: a stated sd is the median, whatever the leaf prior");
  }

  // ---- bcf's K = 2 shape is a pure re-spelling: df 1 on mu where it draws ----
  {
    AmplitudeSpec spec;
    bool updates = true;
    std::vector<ForestSpec> drawnShape = expandForestSpecs(spec);
    spec.updateA = false;
    std::vector<ForestSpec> heldShape = expandForestSpecs(spec);
    updates = drawnShape[0].amplitudeDf == 1.0 &&
              std::isnan(drawnShape[1].amplitudeDf) &&
              std::isnan(heldShape[0].amplitudeDf);
    check(updates, "bcf shape: mu states df 1 where it draws, and no other");
    ForestMapEntry mu = forestMapEntry(drawnShape[0], ForestKind::none, 1.0,
                                       0.25, noScale);
    check(mu.amplitudePrior.update && mu.amplitudePrior.mixtureScale == 1.0 &&
            std::isnan(mu.amplitudePrior.mixtureDf) &&
            mu.nodeScaleFactor == 2.0 && mu.startScale == 0.5,
          "bcf shape: which resolves to a half-Cauchy at median 1 on trees at "
          "2, the chain of bcf's half-Cauchy at median 2");
  }

  for (ext_rng* r : allRngs) ext_rng_destroy(r);
  rngState = savedRngState;
  printf("ok: forests sharing one total\n");
}

namespace {

/// A tree prior as a chain carries it, for the install pins below.
struct TreePriorValues {
  double base = 0.95, power = 2.0;
  bool operator==(const TreePriorValues&) const = default;
};

TreePriorValues valuesOf(const CGMTreePrior& prior) {
  return {prior.base, prior.power};
}

/// Three forests multiplying nothing, of unequal tree counts, over the move
/// fixture's data on chains seeded from seed, seed + 1, ...; \p created, where
/// non-null, gives each forest's tree prior at creation.
std::unique_ptr<ConstantLeafSampler>
makeThreeForestSampler(const MoveFixtureData& d, std::size_t numChains,
                       std::uint_least32_t seed, std::vector<ext_rng*>& rngs,
                       const TreePriorValues* created = nullptr) {
  for (std::size_t c = 0; c < numChains; ++c) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed + static_cast<std::uint_least32_t>(c));
    rngs.push_back(rng);
  }
  ext_rng** chainRngs = rngs.data() + (rngs.size() - numChains);
  SamplerOptions options;
  options.numChains = numChains;
  AmplitudeSpec spec;
  spec.forests.resize(3);
  const std::size_t trees[3] = {7, 5, 4};
  for (std::size_t f = 0; f < 3; ++f) {
    spec.forests[f].forest.numTrees = trees[f];
    if (created != nullptr) {
      spec.forests[f].forest.base = created[f].base;
      spec.forests[f].forest.power = created[f].power;
    }
  }
  return std::make_unique<ConstantLeafSampler>(
    d.x.data(), d.y.data(), d.n, d.p, nullptr, nullptr, 1.0, 3.0,
    0.37804942330213542, options, spec, chainRngs);
}

/// A gaussian sampler with a variance forest whose tree prior is \p variance.
std::unique_ptr<ConstantLeafSampler>
makeVarianceTreePriorSampler(const MoveFixtureData& d, std::size_t numChains,
                             std::uint_least32_t seed,
                             std::vector<ext_rng*>& rngs,
                             TreePriorValues variance = {}) {
  for (std::size_t c = 0; c < numChains; ++c) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed + static_cast<std::uint_least32_t>(c));
    rngs.push_back(rng);
  }
  ext_rng** chainRngs = rngs.data() + (rngs.size() - numChains);
  SamplerOptions options;
  options.numTrees = 8;
  options.numChains = numChains;
  options.numVarianceTrees = 5;
  options.varianceBase = variance.base;
  options.variancePower = variance.power;
  return std::make_unique<ConstantLeafSampler>(
    d.x.data(), d.y.data(), d.n, d.p, nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
    chainRngs);
}

/// Chain chainNum's mean forests' tree priors, in forest order.
std::vector<TreePriorValues> meanTreePriors(ConstantLeafSampler& sampler,
                                            std::size_t chainNum) {
  std::vector<TreePriorValues> out;
  for (std::size_t f = 0; f < sampler.numForests(); ++f)
    out.push_back(valuesOf(
      TestPeer::forestTreePrior(sampler.chain(chainNum), f)));
  return out;
}

}  // namespace

// ---------------------------------------------------------------------------
// A sharer leaving its group (Chain::setForestMapSd on a sharer of several):
// it takes the sd stated, its k pinned at 1, and the forests still sharing
// keep their shares, leaf scales and k, a group of one included; a share
// handed at construction (ForestSpec::share) rebuilds that group, so a
// re-creation from what the live sampler records draws what it draws. Three
// sharers at unequal counts beside a factor forest, on two chains.
// RNG-neutral (restores rngState; local seeded generators).
// ---------------------------------------------------------------------------
static void testSharerLeave() {
  std::uint64_t savedRngState = rngState;
  rngState = 525252u;
  const size_t n = 160, p = 3, numChains = 2;
  const std::vector<size_t> counts = {38, 37, 37};
  auto normal = [] {
    double u1 = runif01(), u2 = runif01();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
  };
  std::vector<double> x(n * p), y(n), yBinary(n), block(2 * n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double eta = std::sin(3.0 * x[i]) + x[i + n] - 0.5 * x[i + 2 * n];
    y[i] = eta + 0.3 * normal();
    yBinary[i] = eta - 0.2 + normal() > 0.0 ? 1.0 : 0.0;
    double level = x[i + 2 * n] > 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - level;
    block[2 * i + 1] = level;
  }
  const double rawScale = 0.37804942330213542;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<std::vector<ext_rng*>> allRngs;
  auto optionsFor = [&](ResponseFamily family, bool drawn) {
    SamplerOptions options;
    options.numChains = numChains;
    options.nodeScale = family == ResponseFamily::gaussian ? 0.5 : 3.0;
    options.updateK = drawn;
    options.kHyperprior.degreesOfFreedom = 1.5;
    options.kHyperprior.scale = 2.0;
    return options;
  };
  // sds[f] states forest f's sd where not NaN, shares[f] hands its share
  auto build = [&](ResponseFamily family, const SamplerOptions& options,
                   const std::vector<double>& sds,
                   const std::vector<double>& shares, unsigned seed) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(counts.size() + 1);
    for (size_t f = 0; f < counts.size(); ++f) {
      spec.forests[f].forest.numTrees = counts[f];
      if (f < sds.size()) spec.forests[f].sd = sds[f];
      if (f < shares.size()) spec.forests[f].share = shares[f];
    }
    ForestSpec& factor = spec.forests.back();
    factor.forest.numTrees = 6;
    factor.kind = ForestKind::levels;
    factor.basis = block.data();
    factor.numBasisColumns = 2;
    allRngs.push_back(makeDrawRngs(numChains, seed));
    return std::make_unique<ConstantLeafSampler>(
      x.data(),
      family == ResponseFamily::gaussian ? y.data() : yBinary.data(), n, p,
      nullptr, nullptr, 1.0, 3.0, rawScale, options, spec,
      allRngs.back().data());
  };
  auto drawsOf = [&](ConstantLeafSampler& sampler, size_t sweeps) {
    std::vector<double> sigma(numChains * sweeps), k(numChains * sweeps),
      fits(numChains * n * sweeps);
    Results results;
    results.sigma = sigma.data();
    results.k = k.data();
    results.trainingFits = fits.data();
    sampler.run(0, sweeps, results);
    fits.insert(fits.end(), sigma.begin(), sigma.end());
    fits.insert(fits.end(), k.begin(), k.end());
    return fits;
  };
  // the spread every leaf of forest f is drawn under, on chain c
  auto spread = [](ConstantLeafSampler& sampler, size_t c, size_t f) {
    return TestPeer::leafScale(sampler.chain(c), f) /
           TestPeer::forestKAt(sampler.chain(c), f);
  };
  auto sharerScale = [&](const SamplerOptions& options, double share,
                         size_t f) {
    return options.nodeScale * std::sqrt(share) /
           std::sqrt(static_cast<double>(counts[f]));
  };
  auto everyChain = [&](ConstantLeafSampler& sampler, auto predicate) {
    bool all = true;
    for (size_t c = 0; c < numChains; ++c)
      all = all && predicate(sampler.chain(c), c);
    return all;
  };
  const double third = 1.0 / 3.0;
  const std::vector<double> thirds = {third, third, third};
  struct Setting {
    ResponseFamily family;
    bool drawn;
    const char* label;
  };
  const Setting settings[] = {{ResponseFamily::gaussian, false, "held"},
                              {ResponseFamily::gaussian, true, "drawn"},
                              {ResponseFamily::probit, true, "probit"}};

  // ---- which forests share, where shares are handed ----
  {
    std::vector<ForestSpec> specs(4);
    specs[3].kind = ForestKind::levels;
    bool chosen = forestSharers(specs) == std::vector<std::size_t>{0, 1, 2};
    specs[1].share = third;
    chosen = chosen && forestSharers(specs) == std::vector<std::size_t>{1};
    specs[2].share = third;
    chosen = chosen && forestSharers(specs) == std::vector<std::size_t>{1, 2};
    specs[0].sd = 0.4;
    specs[0].share = third;
    chosen = chosen && forestSharers(specs) == std::vector<std::size_t>{1, 2};
    check(chosen, "sharer leave: a handed share names the group, one "
                  "included; a forest stating sd is outside it whatever it "
                  "carries");
  }

  for (const Setting& setting : settings) {
    std::string label = std::string(" (") + setting.label + ")";
    SamplerOptions options = optionsFor(setting.family, setting.drawn);
    std::string message;
    auto say = [&](const char* text) {
      message = text + label;
      return message.c_str();
    };

    // ---- one leaving, before any run: the recorded twin ----
    {
      auto live = build(setting.family, options, {}, {}, 7102);
      std::vector<double> kBefore(numChains);
      for (size_t c = 0; c < numChains; ++c)
        kBefore[c] = TestPeer::forestKAt(live->chain(c), 1);
      check(live->setForestMapSd(0, 0.4), say("sharer leave: taken"));
      bool left = everyChain(*live, [&](Chain<ConstantGaussianLeaf>& chain,
                                        size_t c) {
        ForestCalibration leaver = live->forestCalibration(c, 0);
        return TestPeer::sharers(chain) == std::vector<std::size_t>{1, 2} &&
               std::isnan(leaver.share) && leaver.k == 1.0 &&
               !leaver.kHasHyperprior && leaver.mapSd == 0.4 &&
               live->forestCalibration(c, 1).share == third &&
               live->forestCalibration(c, 2).share == third &&
               TestPeer::leafScale(chain, 1) == sharerScale(options, third, 1) &&
               TestPeer::leafScale(chain, 2) == sharerScale(options, third, 2) &&
               TestPeer::forestKAt(chain, 1) == kBefore[c] &&
               TestPeer::forestKAt(chain, 2) == kBefore[c] &&
               TestPeer::forestUpdateKAt(chain, 1) == setting.drawn;
      });
      check(left, say("sharer leave: the leaver is out at its sd with k 1, "
                      "the others keep their shares, scales and k"));
      auto recorded =
        build(setting.family, options, {0.4}, {nan, third, third}, 7102);
      auto rederived = build(setting.family, options, {0.4}, {}, 7102);
      check(TestPeer::leafScale(rederived->chain(0), 1) !=
              TestPeer::leafScale(live->chain(0), 1),
            say("sharer leave: a constructor deriving the share from who is "
                "left gives another scale"));
      check(drawsOf(*live, 12) == drawsOf(*recorded, 12),
            say("sharer leave: one leaving draws bitwise as a creation from "
                "its record, two chains"));
    }

    // ---- two leaving: one left of the group ----
    {
      auto live = build(setting.family, options, {}, {}, 7103);
      check(live->setForestMapSd(0, 0.4) && live->setForestMapSd(2, 0.3),
            say("sharer leave: two taken"));
      bool one = everyChain(*live, [&](Chain<ConstantGaussianLeaf>& chain,
                                       size_t c) {
        return TestPeer::sharers(chain) == std::vector<std::size_t>{1} &&
               live->forestCalibration(c, 1).share == third &&
               TestPeer::leafScale(chain, 1) == sharerScale(options, third, 1) &&
               TestPeer::forestUpdateKAt(chain, 1) == setting.drawn;
      });
      check(one, say("sharer leave: one left keeps its share on the k path"));
      auto recorded =
        build(setting.family, options, {0.4, nan, 0.3}, {nan, third, nan},
              7103);
      check(everyChain(*recorded,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t c) {
                         return TestPeer::sharers(chain) ==
                                  std::vector<std::size_t>{1} &&
                                recorded->forestCalibration(c, 1).share ==
                                  third;
                       }),
            say("sharer leave: a group of one rebuilt from its share stays "
                "one, at a held 2 too"));
      check(drawsOf(*live, 12) == drawsOf(*recorded, 12),
            say("sharer leave: two leaving draws bitwise as a creation from "
                "the records"));
    }

    // ---- all leaving: the creation twin proper ----
    {
      auto live = build(setting.family, options, {}, {}, 7104);
      check(live->setForestMapSd(1, 0.5) && live->setForestMapSd(0, 0.4) &&
              live->setForestMapSd(2, 0.3),
            say("sharer leave: all taken"));
      auto created = build(setting.family, options, {0.4, 0.5, 0.3}, {}, 7104);
      check(everyChain(*live,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
                         return TestPeer::sharers(chain).empty() &&
                                !TestPeer::forestRescaleApplies(chain);
                       }),
            say("sharer leave: none left, and no rescaling step"));
      std::vector<double> liveDraws = drawsOf(*live, 12);
      check(liveDraws == drawsOf(*created, 12),
            say("sharer leave: all leaving draws bitwise as a creation "
                "stating every sd"));
      check(liveDraws.back() == 1.0 &&
              liveDraws[liveDraws.size() - 12 * numChains] == 1.0,
            say("sharer leave: none left records forest 1's k of 1"));
    }
  }

  // ---- the stated-sizes twin: the parts in force, stated ----
  for (double k : {2.0, 3.0}) {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false);
    options.k = k;
    for (int numLeaving : {1, 2}) {
      // the parts creation gave, read before any leave
      auto live = build(ResponseFamily::gaussian, options, {}, {}, 7201);
      std::vector<double> sds = {0.4, live->forestCalibration(0, 1).mapSd,
                                 numLeaving == 2
                                   ? 0.3
                                   : live->forestCalibration(0, 2).mapSd};
      live->setForestMapSd(0, 0.4);
      if (numLeaving == 2) live->setForestMapSd(2, 0.3);
      auto stated = build(ResponseFamily::gaussian, options, sds, {}, 7201);
      bool scales = true;
      for (size_t c = 0; c < numChains; ++c)
        for (size_t f = 0; f < 3; ++f)
          scales = scales && std::fabs(spread(*live, c, f) -
                                       spread(*stated, c, f)) <=
                               1e-12 * spread(*stated, c, f);
      std::vector<double> a = drawsOf(*live, 10), b = drawsOf(*stated, 10);
      // the k channel, last, differs by what it reports: the group's k,
      // against forest 1's 1
      double gap = 0.0;
      for (size_t i = 0; i + 10 * numChains < a.size(); ++i)
        gap = std::max(gap, std::fabs(a[i] - b[i]) /
                              std::max(1.0, std::fabs(b[i])));
      check(scales && gap <= 1e-8,
            (std::string("sharer leave: the parts left stated reach the same "
                         "sizes, k ") +
             std::to_string(static_cast<int>(k)) + ", " +
             std::to_string(numLeaving) + " leaving")
              .c_str());
    }
  }

  // ---- the group's k draw over what is left, the leaver first ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, true);
    auto live = build(ResponseFamily::gaussian, options, {}, {}, 7301);
    drawsOf(*live, 4);
    live->setForestMapSd(0, 0.4);
    std::vector<double> drawn = drawsOf(*live, 4);
    bool moved = everyChain(*live, [&](Chain<ConstantGaussianLeaf>& chain,
                                       size_t c) {
      double k = TestPeer::forestKAt(chain, 1);
      return TestPeer::forestKAt(chain, 0) == 1.0 &&
             TestPeer::forestKAt(chain, 2) == k &&
             drawn[n * 4 * numChains + 4 * numChains + 4 * c + 3] == k;
    });
    check(moved, "sharer leave: the next sharer draws the group's k, the "
                 "leaver held at 1, the fit recording it");
    Chain<ConstantGaussianLeaf>& chain = live->chain(0);
    double pooled = 0.0, leaves = 0.0;
    for (size_t f : {size_t(1), size_t(2)}) {
      std::pair<double, double> stat = TestPeer::kStatistic(chain, f);
      double scale = TestPeer::leafScale(chain, f);
      pooled += stat.first / (scale * scale);
      leaves += stat.second;
    }
    ext_rng* reference = cloneRng(TestPeer::rng(chain));
    double expected =
      TestPeer::kHyperpriorAt(chain, 1).draw(reference, pooled, leaves, 1.0);
    ext_rng_destroy(reference);
    TestPeer::drawSharedK(chain);
    check(std::fabs(TestPeer::forestKAt(chain, 1) - expected) <=
              1e-12 * expected &&
            TestPeer::forestKAt(chain, 2) == TestPeer::forestKAt(chain, 1) &&
            TestPeer::forestKAt(chain, 0) == 1.0,
          "sharer leave: the k draw reads the leaves of the forests left");
  }

  // ---- the rescaling step over one forest left, and over none ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::probit, true);
    auto live = build(ResponseFamily::probit, options, {}, {}, 7401);
    drawsOf(*live, 5);
    live->setForestMapSd(0, 0.6);
    live->setForestMapSd(1, 0.5);
    drawsOf(*live, 20);
    Chain<ConstantGaussianLeaf>& chain = live->chain(0);
    bool admitted = TestPeer::forestRescaleApplies(chain);
    const double* z = TestPeer::latents(chain);
    const double* combined = TestPeer::combinedFits(chain);
    const std::vector<double>& scaled = TestPeer::totalFitsInForest(chain, 2);
    double residualSquares = 0.0, offsetCross = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double residual = z[i] - scaled[i];
      residualSquares += residual * residual;
      offsetCross += (combined[i] - scaled[i]) * residual;
    }
    const KHyperprior& prior = TestPeer::kHyperpriorAt(chain, 2);
    double k = TestPeer::forestKAt(chain, 2);
    double kTerm = k * k / (2.0 * prior.scale * prior.scale);
    double power = static_cast<double>(n) - prior.degreesOfFreedom;
    auto logDensity = [=](double v) {
      double e = std::exp(v);
      return power * v - 0.5 * residualSquares * e * e + offsetCross * e -
             kTerm / (e * e);
    };
    ext_rng* reference = cloneRng(TestPeer::rng(chain));
    double expected = std::exp(sliceFromZero(
      reference, logDensity, rescaleSliceWidth, rescaleSliceStepLimit));
    ext_rng_destroy(reference);
    std::vector<std::vector<double>> leaverMu;
    for (size_t t = 0; t < counts[0]; ++t)
      leaverMu.push_back(TestPeer::forestMuByTree(chain, 0, t));
    double alpha = 1.0;
    bool taken = TestPeer::drawForestRescale(chain, &alpha);
    bool leaverStill = TestPeer::forestKAt(chain, 0) == 1.0 &&
                       TestPeer::forestKAt(chain, 1) == 1.0 &&
                       TestPeer::forestKAt(chain, 2) == k / alpha;
    for (size_t t = 0; t < counts[0]; ++t)
      leaverStill =
        leaverStill && TestPeer::forestMuByTree(chain, 0, t) == leaverMu[t];
    check(admitted && taken && alpha != 1.0 &&
            std::fabs(alpha - expected) <= 1e-9 * expected && leaverStill,
          "sharer leave: the rescaling step scales the one forest left, the "
          "leavers read as offset and unscaled");

    live->setForestMapSd(2, 0.4);
    Chain<ConstantGaussianLeaf>& emptied = live->chain(1);
    ext_rng* before = cloneRng(TestPeer::rng(emptied));
    alpha = 0.0;
    bool declined = !TestPeer::forestRescaleApplies(emptied) &&
                    !TestPeer::drawForestRescale(emptied, &alpha) &&
                    alpha == 1.0;
    double next = ext_rng_simulateContinuousUniform(TestPeer::rng(emptied));
    double untouched = ext_rng_simulateContinuousUniform(before);
    ext_rng_destroy(before);
    check(declined && next == untouched,
          "sharer leave: with none left the step declines and draws nothing");
  }

  // ---- a named sd: the forests left keep the group's k against it ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false);
    options.namedSd = 0.7;
    auto live = build(ResponseFamily::gaussian, options, {}, {}, 7501);
    ForestCalibration before = live->forestCalibration(1, 2);
    live->setForestMapSd(0, 0.4);
    ForestCalibration after = live->forestCalibration(1, 2);
    check(after.namedSd == 0.7 && after.k == before.k &&
            after.priorSd == before.priorSd && after.share == third,
          "sharer leave: a named sd stays the group's, the k of those left "
          "unmoved");
  }

  // ---- the state, captured on one side of a leave, installed on the other ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, true);
    auto left = build(ResponseFamily::gaussian, options, {}, {}, 7601);
    drawsOf(*left, 5);
    left->setForestMapSd(0, 0.4);
    drawsOf(*left, 5);
    SamplerStateData afterLeave;
    left->getState(afterLeave);
    bool absent = true;
    for (size_t c = 0; c < numChains; ++c)
      absent = absent && std::isnan(afterLeave.chains[c].forests[0].k) &&
               !std::isnan(afterLeave.chains[c].forests[1].k);
    auto sharing = build(ResponseFamily::gaussian, options, {}, {}, 7602);
    drawsOf(*sharing, 3);
    bool installed = sharing->setState(afterLeave, nullptr);
    auto oneK = [&](ConstantLeafSampler& sampler, const SamplerStateData& state,
                    size_t from) {
      return everyChain(sampler, [&](Chain<ConstantGaussianLeaf>& chain,
                                     size_t c) {
        double k = state.chains[c].forests[from].k;
        return TestPeer::forestKAt(chain, 0) == k &&
               TestPeer::forestKAt(chain, 1) == k &&
               TestPeer::forestKAt(chain, 2) == k;
      });
    };
    check(absent && installed && oneK(*sharing, afterLeave, 1),
          "sharer leave: a state from after a leave gives every sharer of a "
          "sampler where all share the one k it holds");
    auto warm = build(ResponseFamily::gaussian, options, {}, {}, 7603);
    drawsOf(*warm, 3);
    const std::vector<std::pair<size_t, int>> liveMap = {{0, -1}, {1, -1}};
    check(warm->installForests(afterLeave, liveMap, x.data()) ==
              WarmStartResult::ok &&
            oneK(*warm, afterLeave, 1),
          "sharer leave: so does a warm start from it");

    SamplerStateData allShare;
    sharing->getState(allShare);
    auto leaving = build(ResponseFamily::gaussian, options, {}, {}, 7604);
    leaving->setForestMapSd(0, 0.4);
    bool back = leaving->setState(allShare, nullptr) &&
                everyChain(*leaving, [&](Chain<ConstantGaussianLeaf>& chain,
                                         size_t c) {
                  double k = allShare.chains[c].forests[0].k;
                  return TestPeer::forestKAt(chain, 0) == 1.0 &&
                         !TestPeer::forestUpdateKAt(chain, 0) &&
                         TestPeer::forestKAt(chain, 1) == k &&
                         TestPeer::forestKAt(chain, 2) == k;
                });
    check(back, "sharer leave: a state from before a leave gives those left "
                "its k and the leaver keeps 1");
  }

  // ---- the fitting function's leaf prior after a leave ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false);
    auto live = build(ResponseFamily::gaussian, options, {}, {}, 7701);
    live->setForestMapSd(0, 0.4);
    live->setForestMapSd(1, 0.5);
    FittingLeafPrior three;
    three.k = 3.0;
    check(live->setFittingLeafPrior(three) &&
            everyChain(*live,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t c) {
                         return TestPeer::sharers(chain) ==
                                  std::vector<std::size_t>{2} &&
                                live->forestCalibration(c, 2).share == third &&
                                TestPeer::leafScale(chain, 2) ==
                                  sharerScale(options, third, 2) &&
                                TestPeer::forestKAt(chain, 2) == 3.0 &&
                                TestPeer::forestKAt(chain, 0) == 1.0 &&
                                TestPeer::forestKAt(chain, 1) == 1.0;
                       }),
          "sharer leave: a total stated after it reaches the one left at its "
          "share, not divided again");
    FittingLeafPrior two;
    check(live->setFittingLeafPrior(two) &&
            everyChain(*live,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t c) {
                         return TestPeer::sharers(chain) ==
                                  std::vector<std::size_t>{2} &&
                                live->forestCalibration(c, 2).share == third &&
                                TestPeer::forestKAt(chain, 2) == 2.0;
                       }),
          "sharer leave: a held 2 keeps the one left on its share");
    live->setForestMapSd(2, 0.3);
    std::vector<double> scales(3);
    for (size_t f = 0; f < 3; ++f)
      scales[f] = TestPeer::leafScale(live->chain(0), f);
    check(!live->setFittingLeafPrior(three) &&
            TestPeer::leafScale(live->chain(0), 2) == scales[2] &&
            TestPeer::forestKAt(live->chain(0), 2) == 1.0,
          "sharer leave: with none left the fitting function's leaf prior "
          "reaches no forest and writes nothing");
  }

  for (std::vector<ext_rng*>& rngs : allRngs) destroyDrawRngs(rngs);
  rngState = savedRngState;
  printf("ok: sharer leave\n");
}

// A map forest's coefficient written live (Chain::setForestCoefficientPrior):
// each transition on each kind against a creation twin, the forests the
// fitting function's leaf prior sizes released and held again, the last left
// of a group released, the rescaling step and later writes after each route,
// the refusals, an sd with a release in one call, and a state across a call.
static void testCoefficientPriorLive() {
  std::uint64_t savedRngState = rngState;
  rngState = 511511u;
  const size_t n = 160, p = 3, numChains = 2;
  auto normal = [] {
    double u1 = runif01(), u2 = runif01();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
  };
  std::vector<double> x(n * p), y(n), yBinary(n), block(2 * n), column(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double eta = std::sin(3.0 * x[i]) + x[i + n] - 0.5 * x[i + 2 * n];
    y[i] = eta + 0.3 * normal();
    yBinary[i] = eta - 0.2 + normal() > 0.0 ? 1.0 : 0.0;
    double level = x[i + 2 * n] > 0.5 ? 1.0 : 0.0;
    block[2 * i] = 1.0 - level;
    block[2 * i + 1] = level;
    column[i] = 0.5 + x[i + n];
  }
  const double rawScale = 0.37804942330213542;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double third = 1.0 / 3.0;
  const double z = 0.6744897501960817;
  std::vector<std::vector<ext_rng*>> allRngs;
  struct Stated {
    ForestKind kind = ForestKind::none;
    size_t numTrees = 20;
    double sd = std::numeric_limits<double>::quiet_NaN();
    double df = std::numeric_limits<double>::quiet_NaN();
    bool held = false;
    double share = std::numeric_limits<double>::quiet_NaN();
  };
  using Model = std::vector<Stated>;
  auto optionsFor = [&](ResponseFamily family, bool drawn, double k) {
    SamplerOptions options;
    options.numChains = numChains;
    options.nodeScale = family == ResponseFamily::gaussian ? 0.5 : 3.0;
    options.updateK = drawn;
    options.k = k;
    options.kHyperprior.degreesOfFreedom = 1.5;
    options.kHyperprior.scale = 2.0;
    return options;
  };
  auto build = [&](ResponseFamily family, const SamplerOptions& options,
                   const Model& model, unsigned seed) {
    AmplitudeSpec spec;
    spec.family = family;
    spec.forests.resize(model.size());
    for (size_t f = 0; f < model.size(); ++f) {
      ForestSpec& forest = spec.forests[f];
      forest.forest.numTrees = model[f].numTrees;
      forest.kind = model[f].kind;
      forest.sd = model[f].sd;
      forest.amplitudeDf = model[f].df;
      forest.updateAmplitude = !model[f].held;
      forest.share = model[f].share;
      if (forest.kind == ForestKind::levels) {
        forest.basis = block.data();
        forest.numBasisColumns = 2;
      } else if (forest.kind == ForestKind::numeric) {
        forest.basis = column.data();
      }
    }
    allRngs.push_back(makeDrawRngs(numChains, seed));
    return std::make_unique<ConstantLeafSampler>(
      x.data(),
      family == ResponseFamily::gaussian ? y.data() : yBinary.data(), n, p,
      nullptr, nullptr, 1.0, 3.0, rawScale, options, spec,
      allRngs.back().data());
  };
  auto drawsOf = [&](ConstantLeafSampler& sampler, size_t sweeps) {
    std::vector<double> sigma(numChains * sweeps), k(numChains * sweeps),
      fits(numChains * n * sweeps);
    Results results;
    results.sigma = sigma.data();
    results.k = k.data();
    results.trainingFits = fits.data();
    sampler.run(0, sweeps, results);
    fits.insert(fits.end(), sigma.begin(), sigma.end());
    fits.insert(fits.end(), k.begin(), k.end());
    return fits;
  };
  auto sameBits = [](const std::vector<double>& a,
                     const std::vector<double>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
      if (!(a[i] == b[i] || (std::isnan(a[i]) && std::isnan(b[i]))))
        return false;
    return true;
  };
  // the fields structure() gives each forest, after the group and its -1;
  // the leaf scale first, the node factor third
  const size_t fields = 17;
  // what the model holds of each forest on every chain: the group, the leaf
  // scale, whether k is drawn, the entry, the statement and the coefficient's
  // prior but a mixing variance
  auto structure = [&](ConstantLeafSampler& sampler, size_t numForests) {
    std::vector<double> out;
    for (size_t c = 0; c < numChains; ++c) {
      Chain<ConstantGaussianLeaf>& chain = sampler.chain(c);
      for (size_t f : TestPeer::sharers(chain))
        out.push_back(static_cast<double>(f));
      out.push_back(-1.0);
      for (size_t f = 0; f < numForests; ++f) {
        const ForestMapEntry& entry = TestPeer::mapEntry(chain, f);
        const ForestStatement& statement = TestPeer::mapStatement(chain, f);
        const ForestAmplitudePrior& prior = TestPeer::amplitudePrior(chain, f);
        bool mixing = prior.update && prior.mixtureScale > 0.0;
        out.insert(out.end(),
                   {TestPeer::leafScale(chain, f),
                    static_cast<double>(TestPeer::forestUpdateKAt(chain, f)),
                    entry.nodeScaleFactor, entry.sdMultiple, entry.share,
                    statement.sd, statement.amplitudeDf,
                    static_cast<double>(statement.updateAmplitude),
                    static_cast<double>(TestPeer::heldAtDefaultK(chain, f)),
                    mixing ? -1.0 : prior.variance, prior.mixtureScale,
                    static_cast<double>(prior.update), prior.mixtureDf,
                    entry.amplitudePrior.variance,
                    entry.amplitudePrior.mixtureScale,
                    static_cast<double>(entry.amplitudePrior.update),
                    entry.amplitudePrior.mixtureDf});
      }
    }
    return out;
  };
  // where the chain stands: k, the blocks, a mixing variance and the leaves
  auto standing = [&](ConstantLeafSampler& sampler, const Model& model) {
    std::vector<double> out;
    for (size_t c = 0; c < numChains; ++c) {
      Chain<ConstantGaussianLeaf>& chain = sampler.chain(c);
      for (size_t f = 0; f < model.size(); ++f) {
        out.push_back(TestPeer::forestKAt(chain, f));
        out.push_back(TestPeer::amplitudePrior(chain, f).variance);
        std::vector<double> values = TestPeer::amplitudeBlock(chain, f);
        out.insert(out.end(), values.begin(), values.end());
        for (size_t t = 0; t < model[f].numTrees; ++t) {
          const std::vector<double>& mu =
            TestPeer::forestMuByTree(chain, f, t);
          out.insert(out.end(), mu.begin(), mu.end());
        }
      }
    }
    return out;
  };
  auto leavesOf = [&](ConstantLeafSampler& sampler, const Model& model) {
    std::vector<double> out;
    for (size_t c = 0; c < numChains; ++c)
      for (size_t f = 0; f < model.size(); ++f)
        for (size_t t = 0; t < model[f].numTrees; ++t) {
          const std::vector<double>& mu =
            TestPeer::forestMuByTree(sampler.chain(c), f, t);
          out.insert(out.end(), mu.begin(), mu.end());
        }
    return out;
  };
  auto everyChain = [&](ConstantLeafSampler& sampler, auto predicate) {
    bool all = true;
    for (size_t c = 0; c < numChains; ++c)
      all = all && predicate(sampler.chain(c), c);
    return all;
  };
  auto blockIs = [&](ConstantLeafSampler& sampler, size_t f,
                     const std::vector<double>& values) {
    return everyChain(sampler, [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
      return TestPeer::amplitudeBlock(chain, f) == values;
    });
  };
  auto varianceIs = [&](ConstantLeafSampler& sampler, size_t f, double v) {
    return everyChain(sampler, [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
      return TestPeer::amplitudePrior(chain, f).variance == v;
    });
  };
  const Stated plain{ForestKind::none, 30};
  auto with = [](Stated forest, double sd, double df, bool held) {
    forest.sd = sd;
    forest.df = df;
    forest.held = held;
    return forest;
  };
  std::string message;
  auto say = [&](const std::string& text) {
    message = text;
    return message.c_str();
  };

  // ---- each transition on each kind, against its creation twin ----
  {
    const Model base = {with(plain, 0.5, nan, false),
                        {ForestKind::numeric, 20}, {ForestKind::levels, 12}};
    // the normal's variance on each kind: 1 / z^2 with no basis, kappa /
    // 0.674^2 with one
    const double normalVariance[3] = {1.0 / (z * z), 1.0 / (0.674 * 0.674),
                                      0.5 / (0.674 * 0.674)};
    const std::vector<double> heldBlock[3] = {{1.0}, {1.0}, {0.0, 1.0}};
    const char* kindName[3] = {"no basis", "numeric", "factor"};
    check(std::fabs(normalVariance[0] - 2.1981) < 1e-4 &&
            std::fabs(normalVariance[1] - 2.2013) < 1e-4 &&
            std::fabs(normalVariance[2] - 1.1007) < 1e-4,
          "coefficient live: the normal's variances");
    struct Transition {
      bool fromHeld;
      double fromDf;  // NaN: the kind's normal
      bool toHeld;
      double toDf;
      const char* label;
    };
    const Transition transitions[] = {
      {false, nan, true, nan, "hold"},
      {true, nan, false, nan, "release to normal()"},
      {true, nan, false, 3.0, "release to student(3)"},
      {false, nan, false, 3.0, "normal() to student(3)"},
      {false, 3.0, false, nan, "student(3) to normal()"},
      {false, 3.0, false, 5.0, "student(3) to student(5)"}};
    for (ResponseFamily family :
         {ResponseFamily::gaussian, ResponseFamily::probit}) {
      SamplerOptions options = optionsFor(family, false, 2.0);
      for (size_t f = 0; f < 3; ++f) {
        double normalDf = f == 0 ? inf : nan;
        for (const Transition& move : transitions) {
          std::string label =
            std::string(" (") + kindName[f] + ", " + move.label +
            (family == ResponseFamily::probit ? ", probit)" : ")");
          Model from = base, to = base;
          from[f] = with(base[f], base[f].sd,
                         std::isnan(move.fromDf) ? normalDf : move.fromDf,
                         move.fromHeld);
          if (move.fromHeld) from[f].df = nan;
          to[f] = with(base[f], base[f].sd,
                       move.toHeld ? nan
                       : std::isnan(move.toDf) ? normalDf
                                               : move.toDf,
                       move.toHeld);
          auto live = build(family, options, from, 9100 + f);
          auto twin = build(family, options, to, 9100 + f);
          std::vector<double> before = structure(*live, 3),
                              leaves = leavesOf(*live, from);
          std::vector<double> blockBefore =
            TestPeer::amplitudeBlock(live->chain(1), f);
          check(live->setForestCoefficientPrior(f, move.toHeld, to[f].df, nan),
                say("coefficient live: taken" + label));
          std::vector<double> after = structure(*live, 3);
          check(sameBits(after, structure(*twin, 3)),
                say("coefficient live: the model is the creation twin's" +
                    label));
          bool scales = everyChain(
            *live, [&](Chain<ConstantGaussianLeaf>& chain, size_t c) {
              const ForestMapEntry& entry = TestPeer::mapEntry(chain, f);
              const ForestMapEntry& was = TestPeer::mapEntry(twin->chain(c), f);
              return entry.nodeScaleFactor == was.nodeScaleFactor &&
                     entry.sdMultiple == was.sdMultiple &&
                     TestPeer::leafScale(chain, f) ==
                       TestPeer::leafScale(twin->chain(c), f);
            });
          // the leaf scale and node factor ahead of the prior's own fields
          check(scales && before[1 + fields * f] == after[1 + fields * f] &&
                  before[3 + fields * f] == after[3 + fields * f] &&
                  sameBits(leaves, leavesOf(*live, from)),
                say("coefficient live: no leaf, node factor or leaf scale "
                    "moves" + label));
          bool releases = move.fromHeld && !move.toHeld;
          bool exempt = releases || (f == 0 && !move.fromHeld &&
                                     std::isnan(move.fromDf) &&
                                     !std::isnan(move.toDf));
          if (move.toHeld)
            check(blockIs(*live, f, heldBlock[f]),
                  say("coefficient live: a hold sets the block at once" +
                      label));
          if (releases)
            check(blockIs(*live, f, heldBlock[f]) &&
                    varianceIs(*live, f, normalVariance[f]),
                  say("coefficient live: a release starts the block at the "
                      "held value and the variance at the normal's" + label));
          if (!move.fromHeld && !move.toHeld)
            check(TestPeer::amplitudeBlock(live->chain(1), f) == blockBefore,
                  say("coefficient live: a df changed leaves the block" +
                      label));
          if (!move.fromHeld && std::isnan(move.fromDf) &&
              !std::isnan(move.toDf))
            check(varianceIs(*live, f, normalVariance[f]),
                  say("coefficient live: a t's variance starts at the "
                      "normal's" + label));
          if (!exempt)
            check(drawsOf(*live, 8) == drawsOf(*twin, 8),
                  say("coefficient live: draws bitwise as the creation "
                      "twin, two chains" + label));
        }

        // after a run: student(df) to normal() resets the variance, a df
        // changed keeps it, normal() to student(df) starts it at the
        // normal's
        Model studentModel = base;
        studentModel[f].df = 3.0;
        auto live = build(family, options, studentModel, 9200 + f);
        drawsOf(*live, 4);
        std::vector<double> drawn(numChains);
        for (size_t c = 0; c < numChains; ++c)
          drawn[c] = TestPeer::amplitudePrior(live->chain(c), f).variance;
        bool kept = live->setForestCoefficientPrior(f, false, 5.0, nan) &&
                    everyChain(*live, [&](Chain<ConstantGaussianLeaf>& chain,
                                          size_t c) {
                      const ForestAmplitudePrior& prior =
                        TestPeer::amplitudePrior(chain, f);
                      return prior.variance == drawn[c] &&
                             prior.mixtureDf == 5.0 && drawn[c] != 1.0;
                    });
        check(kept, say(std::string("coefficient live: a df changed keeps "
                                    "the drawn variance (") +
                        kindName[f] + ")"));
        check(live->setForestCoefficientPrior(f, false, normalDf, nan) &&
                varianceIs(*live, f, normalVariance[f]),
              say(std::string("coefficient live: student(df) to normal() "
                              "resets the variance (") +
                  kindName[f] + ")"));
        drawsOf(*live, 2);
        check(live->setForestCoefficientPrior(f, false, 3.0, nan) &&
                varianceIs(*live, f, normalVariance[f]),
              say(std::string("coefficient live: normal() to student(df) "
                              "after a run starts at the normal's (") +
                  kindName[f] + ")"));
      }
    }
  }

  // ---- a forest the leaf prior sizes whole, released and held again ----
  {
    struct Setting {
      ResponseFamily family;
      bool drawn;
      double k;
      double namedSd;
      const char* label;
    };
    const Setting settings[] = {
      {ResponseFamily::gaussian, false, 2.0, nan, "held k 2"},
      {ResponseFamily::gaussian, false, 3.0, nan, "held k 3"},
      {ResponseFamily::gaussian, false, 2.0, 0.7, "named sd"},
      {ResponseFamily::gaussian, true, 2.0, nan, "drawn k"},
      {ResponseFamily::probit, true, 2.0, nan, "probit"}};
    const Model models[] = {
      {plain, {ForestKind::numeric, 20}},
      {plain, with({ForestKind::none, 20}, 0.5, nan, false)},
      {plain, with({ForestKind::none, 20}, 0.5, nan, false),
       {ForestKind::levels, 12}}};
    const char* modelName[3] = {"beside a basis forest",
                                "beside a forest stating sd",
                                "beside both"};
    for (const Setting& setting : settings) {
      SamplerOptions options =
        optionsFor(setting.family, setting.drawn, setting.k);
      options.namedSd = setting.namedSd;
      bool heldEntry = !setting.drawn && setting.k == 2.0 &&
                       std::isnan(setting.namedSd);
      for (size_t m = 0; m < 3; ++m) {
        const Model& model = models[m];
        std::string label = std::string(" (") + modelName[m] + ", " +
                            setting.label + ")";
        auto live = build(setting.family, options, model, 9300 + m);
        check(everyChain(*live,
                         [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
                           return TestPeer::heldAtDefaultK(chain, 0) ==
                                    heldEntry &&
                                  TestPeer::sharers(chain).size() ==
                                    (heldEntry ? 0u : 1u);
                         }),
              say("coefficient live: the whole-total forest at creation" +
                  label));
        Model released = model;
        released[0].df = 3.0;
        auto releasedTwin = build(setting.family, options, released, 9300 + m);
        check(live->setForestCoefficientPrior(0, false, 3.0, nan) &&
                sameBits(structure(*live, model.size()),
                         structure(*releasedTwin, model.size())),
              say("coefficient live: released, it takes creation's size "
                  "off the k path" + label));
        check(everyChain(*live,
                         [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
                           return TestPeer::sharers(chain).empty() &&
                                  TestPeer::forestKAt(chain, 0) == 1.0 &&
                                  !TestPeer::forestUpdateKAt(chain, 0) &&
                                  !TestPeer::heldAtDefaultK(chain, 0) &&
                                  TestPeer::amplitudeBlock(chain, 0) ==
                                    std::vector<double>{1.0} &&
                                  TestPeer::amplitudePrior(chain, 0).variance ==
                                    1.0 / (z * z);
                         }),
              say("coefficient live: released, out of the group, k pinned at "
                  "1, the block at 1 and the variance the normal's" + label));
        std::vector<double> sdWas(numChains);
        for (size_t c = 0; c < numChains; ++c)
          sdWas[c] = live->forestCalibration(c, 0).mapSd;
        Model heldAgain = model;
        heldAgain[0].held = true;
        auto heldTwin = build(setting.family, options, heldAgain, 9300 + m);
        check(live->setForestCoefficientPrior(0, true, nan, nan) &&
                sameBits(structure(*live, model.size()),
                         structure(*heldTwin, model.size())),
              say("coefficient live: held again, placed as creation places "
                  "it" + label));
        bool kStart = everyChain(
          *live, [&](Chain<ConstantGaussianLeaf>& chain, size_t c) {
            if (!setting.drawn)
              return TestPeer::forestKAt(chain, 0) ==
                     TestPeer::forestKAt(heldTwin->chain(c), 0);
            ForestCalibration read = live->forestCalibration(c, 0);
            double expected =
              TestPeer::leafScale(chain, 0) *
              (read.responseScale * std::sqrt(30.0)) / sdWas[c];
            return TestPeer::forestKAt(chain, 0) == expected;
          });
        check(kStart, say("coefficient live: held again, k the creation "
                          "twin's where held and the spread in force's "
                          "where drawn" + label));
        if (!setting.drawn)
          check(drawsOf(*live, 8) == drawsOf(*heldTwin, 8),
                say("coefficient live: released and held again before a "
                    "run draws bitwise as the creation twin" + label));
      }
    }

    // the run's k column goes off with the last forest on the k path
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, true, 2.0);
    auto live = build(ResponseFamily::gaussian, options, models[1], 9310);
    std::vector<double> on = drawsOf(*live, 3);
    live->setForestCoefficientPrior(0, false, inf, nan);
    std::vector<double> off = drawsOf(*live, 3);
    check(on.back() != 1.0 && off.back() == 1.0 &&
            off[off.size() - 3 * numChains] == 1.0,
          "coefficient live: released, no forest draws k and the run "
          "records forest 1's k of 1");
  }

  // ---- the last left of a group of three, released ----
  {
    const Model model = {plain, {ForestKind::none, 20}, {ForestKind::none, 16},
                         {ForestKind::levels, 12}};
    struct Setting {
      ResponseFamily family;
      bool drawn;
      const char* label;
    };
    const Setting settings[] = {{ResponseFamily::gaussian, false, "held"},
                                {ResponseFamily::gaussian, true, "drawn"},
                                {ResponseFamily::probit, true, "probit"}};
    for (const Setting& setting : settings) {
      std::string label = std::string(" (") + setting.label + ")";
      SamplerOptions options = optionsFor(setting.family, setting.drawn, 2.0);
      auto live = build(setting.family, options, model, 9400);
      check(live->setForestMapSd(0, 0.4) && live->setForestMapSd(1, 0.3),
            say("coefficient live: two leave" + label));
      std::vector<double> scaleWas(numChains), kWas(numChains);
      for (size_t c = 0; c < numChains; ++c) {
        scaleWas[c] = TestPeer::leafScale(live->chain(c), 2);
        kWas[c] = setting.drawn
                    ? TestPeer::kHyperpriorAt(live->chain(c), 2).median()
                    : TestPeer::forestKAt(live->chain(c), 2);
      }
      std::vector<double> others = structure(*live, 4);
      check(live->setForestCoefficientPrior(2, false, 3.0, nan),
            say("coefficient live: the last left released" + label));
      double part = live->forestCalibration(0, 2).mapSd;
      bool stated = everyChain(
        *live, [&](Chain<ConstantGaussianLeaf>& chain, size_t c) {
          double spread = TestPeer::leafScale(chain, 2) /
                          TestPeer::forestKAt(chain, 2);
          return TestPeer::sharers(chain).empty() &&
                 TestPeer::mapStatement(chain, 2).sd == part &&
                 live->forestCalibration(c, 2).mapSd == part &&
                 TestPeer::forestKAt(chain, 2) == 1.0 &&
                 std::fabs(spread - scaleWas[c] / kWas[c]) <=
                   1e-12 * spread;
        });
      check(stated, say("coefficient live: its part in force stated as its "
                        "sd, at the median k where drawn" + label));
      Model twinModel = model;
      twinModel[0].sd = 0.4;
      twinModel[1].sd = 0.3;
      twinModel[2].sd = part;
      twinModel[2].df = 3.0;
      auto twin = build(setting.family, options, twinModel, 9400);
      std::vector<double> after = structure(*live, 4);
      check(sameBits(after, structure(*twin, 4)),
            say("coefficient live: the last left released is the creation "
                "of its statement as read" + label));
      // forests 0, 1 and 3 hold what they held: everything but forest 2's
      // fields and the group
      bool untouched = true;
      for (size_t c = 0; c < numChains; ++c) {
        size_t was = c * (2 + fields * 4) + 2, is = c * (1 + fields * 4) + 1;
        for (size_t f : {size_t(0), size_t(1), size_t(3)})
          for (size_t j = 0; j < fields; ++j) {
            double a = others[was + fields * f + j],
                   b = after[is + fields * f + j];
            untouched = untouched && (a == b || (std::isnan(a) && std::isnan(b)));
          }
      }
      check(untouched, say("coefficient live: the forests that left and the "
                           "factor untouched" + label));
    }
  }

  // ---- the rescaling step after a forest leaves the k path and returns ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::probit, true, 2.0);
    const Model model = {plain, {ForestKind::numeric, 20}};
    auto live = build(ResponseFamily::probit, options, model, 9500);
    drawsOf(*live, 5);
    live->setForestCoefficientPrior(0, false, 3.0, nan);
    drawsOf(*live, 3);
    auto declines = [&](ConstantLeafSampler& sampler) {
      return everyChain(sampler, [&](Chain<ConstantGaussianLeaf>& chain,
                                     size_t) {
        ext_rng* before = cloneRng(TestPeer::rng(chain));
        double alpha = 0.0;
        bool declined = !TestPeer::forestRescaleApplies(chain) &&
                        !TestPeer::drawForestRescale(chain, &alpha) &&
                        alpha == 1.0;
        double next = ext_rng_simulateContinuousUniform(TestPeer::rng(chain));
        double untouched = ext_rng_simulateContinuousUniform(before);
        ext_rng_destroy(before);
        return declined && next == untouched;
      });
    };
    check(declines(*live), "coefficient live: released, no forest is on the "
                           "k path and the step declines, drawing nothing");

    check(live->setForestCoefficientPrior(0, true, nan, nan),
          "coefficient live: held again under probit");
    drawsOf(*live, 5);
    Chain<ConstantGaussianLeaf>& chain = live->chain(1);
    bool admitted = TestPeer::sharers(chain) == std::vector<std::size_t>{0} &&
                    TestPeer::forestRescaleApplies(chain);
    double k = TestPeer::forestKAt(chain, 0);
    std::vector<std::vector<double>> mu0, mu1;
    for (size_t t = 0; t < 30; ++t)
      mu0.push_back(TestPeer::forestMuByTree(chain, 0, t));
    for (size_t t = 0; t < 20; ++t)
      mu1.push_back(TestPeer::forestMuByTree(chain, 1, t));
    double alpha = 1.0;
    bool taken = TestPeer::drawForestRescale(chain, &alpha);
    bool scaled = TestPeer::forestKAt(chain, 0) == k / alpha;
    for (size_t t = 0; t < 30; ++t) {
      const std::vector<double>& now = TestPeer::forestMuByTree(chain, 0, t);
      for (size_t j = 0; j < now.size(); ++j)
        scaled = scaled && std::fabs(now[j] - alpha * mu0[t][j]) <=
                             1e-15 * std::fabs(alpha * mu0[t][j]);
    }
    for (size_t t = 0; t < 20; ++t)
      scaled = scaled && TestPeer::forestMuByTree(chain, 1, t) == mu1[t];
    check(admitted && taken && alpha != 1.0 && scaled,
          "coefficient live: held again, the step scales the forest back on "
          "the k path, its k and leaves, the basis forest read as offset");

    const Model group = {plain, {ForestKind::none, 20},
                         {ForestKind::levels, 12}};
    auto lastLeft = build(ResponseFamily::probit, options, group, 9501);
    drawsOf(*lastLeft, 3);
    lastLeft->setForestMapSd(0, 0.5);
    check(lastLeft->setForestCoefficientPrior(1, false, inf, nan),
          "coefficient live: the last left released under probit");
    drawsOf(*lastLeft, 3);
    check(declines(*lastLeft), "coefficient live: the last left released, "
                               "the step declines, drawing nothing");
  }

  // ---- later writes after each route read the statement written ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false, 2.0);
    FittingLeafPrior three;
    three.k = 3.0;
    auto later = [&](const Model& from, size_t f,
                     const std::function<void(ConstantLeafSampler&)>& call,
                     const std::function<Model(ConstantLeafSampler&)>& twinOf,
                     const char* label) {
      size_t numForests = from.size();
      for (int write = 0; write < 2; ++write) {
        auto live = build(ResponseFamily::gaussian, options, from, 9600);
        call(*live);
        auto twin =
          build(ResponseFamily::gaussian, options, twinOf(*live), 9600);
        bool liveTaken = write == 0 ? live->setFittingLeafPrior(three)
                                    : live->setForestMapSd(f, 0.6);
        bool twinTaken = write == 0 ? twin->setFittingLeafPrior(three)
                                    : twin->setForestMapSd(f, 0.6);
        check(liveTaken == twinTaken &&
                sameBits(structure(*live, numForests),
                         structure(*twin, numForests)),
              say(std::string("coefficient live: ") +
                  (write == 0 ? "the fitting function's leaf prior" : "an sd") +
                  " written after " + label + " as on its creation twin"));
      }
    };
    const Stated numeric{ForestKind::numeric, 20};
    const Stated stating = with({ForestKind::none, 20}, 0.5, nan, false);
    later({with(plain, 0.5, inf, false), numeric}, 0,
          [&](ConstantLeafSampler& s) {
            s.setForestCoefficientPrior(0, false, 3.0, nan);
          },
          [&](ConstantLeafSampler&) {
            return Model{with(plain, 0.5, 3.0, false), numeric};
          },
          "a df changed on a forest stating sd");
    later({plain, numeric}, 0,
          [&](ConstantLeafSampler& s) {
            s.setForestCoefficientPrior(0, false, 3.0, nan);
          },
          [&](ConstantLeafSampler&) {
            return Model{with(plain, nan, 3.0, false), numeric};
          },
          "a whole-total forest released");
    later({stating, with(plain, nan, 3.0, false), numeric}, 1,
          [&](ConstantLeafSampler& s) {
            s.setForestCoefficientPrior(1, true, nan, nan);
          },
          [&](ConstantLeafSampler&) {
            return Model{stating, with(plain, nan, nan, true), numeric};
          },
          "a forest held again beside one stating sd");
    later({plain, {ForestKind::none, 20}, {ForestKind::levels, 12}}, 1,
          [&](ConstantLeafSampler& s) {
            s.setForestMapSd(0, 0.4);
            s.setForestCoefficientPrior(1, false, 3.0, nan);
          },
          [&](ConstantLeafSampler& s) {
            return Model{with(plain, 0.4, nan, false),
                         with({ForestKind::none, 20},
                              s.forestCalibration(0, 1).mapSd, 3.0, false),
                         {ForestKind::levels, 12}};
          },
          "the last left released");
  }

  // ---- refusals, every chain as it was ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false, 2.0);
    const Model group = {plain, {ForestKind::none, 20},
                         {ForestKind::levels, 12}};
    auto live = build(ResponseFamily::gaussian, options, group, 9700);
    drawsOf(*live, 2);
    std::vector<double> was = structure(*live, 3),
                        at = standing(*live, group);
    bool refused = !live->setForestCoefficientPrior(0, false, 3.0, nan) &&
                   !live->setForestCoefficientPrior(1, false, inf, nan) &&
                   !live->setForestCoefficientPrior(2, false, 0.5, nan) &&
                   !live->setForestCoefficientPrior(2, false, -inf, nan) &&
                   !live->setForestCoefficientPrior(0, false, 3.0, -1.0) &&
                   !live->setForestCoefficientPrior(0, false, 3.0, inf) &&
                   !live->setForestCoefficientPrior(0, false, 0.5, 0.4) &&
                   !live->setForestCoefficientPrior(3, true, nan, nan);
    check(refused && sameBits(was, structure(*live, 3)) &&
            sameBits(at, standing(*live, group)),
          "coefficient live: a sharer of two released with no sd, a df "
          "below 1, an sd not positive and finite, a bad df beside a good sd "
          "and an absent forest are refused, writing nothing");

    SamplerOptions flat = optionsFor(ResponseFamily::gaussian, true, 2.0);
    flat.kHyperprior.scale = inf;
    auto noSize = build(ResponseFamily::gaussian, flat,
                        {plain, {ForestKind::numeric, 20}}, 9701);
    auto noPart = build(ResponseFamily::gaussian, flat, group, 9702);
    noPart->setForestMapSd(0, 0.4);
    check(!noSize->setForestCoefficientPrior(0, false, 3.0, nan) &&
            !noPart->setForestCoefficientPrior(1, false, 3.0, nan) &&
            noSize->setForestCoefficientPrior(0, false, 3.0, 0.4),
          "coefficient live: a leaf prior giving no size refuses a release "
          "that would take it, whole or in part, and not one stating sd");

    auto beside = build(ResponseFamily::gaussian, options,
                        {with(plain, nan, 3.0, false), {ForestKind::none, 20}},
                        9703);
    check(!beside->setForestCoefficientPrior(0, true, nan, nan),
          "coefficient live: a hold onto the leaf prior where another forest "
          "takes it is refused");
  }

  // ---- an sd and a release in one call on a sharer of three ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false, 2.0);
    const Model model = {plain, {ForestKind::none, 20}, {ForestKind::none, 16},
                         {ForestKind::levels, 12}};
    auto live = build(ResponseFamily::gaussian, options, model, 9800);
    check(live->setForestCoefficientPrior(0, false, 3.0, 0.4),
          "coefficient live: an sd and a release on a sharer taken");
    Model recorded = model;
    recorded[0] = with(plain, 0.4, 3.0, false);
    recorded[1].share = third;
    recorded[2].share = third;
    auto twin = build(ResponseFamily::gaussian, options, recorded, 9800);
    check(sameBits(structure(*live, 4), structure(*twin, 4)) &&
            everyChain(*live,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
                         return TestPeer::sharers(chain) ==
                                  std::vector<std::size_t>{1, 2} &&
                                TestPeer::amplitudeBlock(chain, 0) ==
                                  std::vector<double>{1.0} &&
                                TestPeer::amplitudePrior(chain, 0).variance ==
                                  1.0 / (z * z);
                       }),
          "coefficient live: it leaves at its sd and is drawn, the others "
          "keeping their shares, as the recorded twin");
  }

  // ---- a state stored on one side of a call, installed on the other ----
  {
    SamplerOptions options = optionsFor(ResponseFamily::gaussian, false, 2.0);
    const Model drawnFactor = {with(plain, 0.5, nan, false),
                               {ForestKind::numeric, 20},
                               {ForestKind::levels, 12}};
    Model heldFactor = drawnFactor;
    heldFactor[2].held = true;
    auto held = build(ResponseFamily::gaussian, options, heldFactor, 9900);
    drawsOf(*held, 5);
    SamplerStateData whileHeld;
    held->getState(whileHeld);
    check(held->setForestCoefficientPrior(2, false, 3.0, nan) &&
            held->setState(whileHeld, nullptr) &&
            everyChain(*held,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
                         const ForestAmplitudePrior& prior =
                           TestPeer::amplitudePrior(chain, 2);
                         return TestPeer::amplitudeBlock(chain, 2) ==
                                  std::vector<double>{0.0, 1.0} &&
                                prior.update && prior.mixtureDf == 3.0 &&
                                prior.variance == 0.5;
                       }),
          "coefficient live: a state stored while held, installed after a "
          "release: the held block and variance, the call's prior");

    auto drawn = build(ResponseFamily::gaussian, options, drawnFactor, 9901);
    drawsOf(*drawn, 5);
    SamplerStateData whileDrawn;
    drawn->getState(whileDrawn);
    check(drawn->setForestCoefficientPrior(2, true, nan, nan) &&
            drawn->setState(whileDrawn, nullptr) &&
            blockIs(*drawn, 2, {0.0, 1.0}) &&
            everyChain(*drawn,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t) {
                         return !TestPeer::amplitudePrior(chain, 2).update;
                       }),
          "coefficient live: a state stored while drawn, installed after a "
          "hold, leaves the block held");

    SamplerOptions drawnK = optionsFor(ResponseFamily::gaussian, true, 2.0);
    const Model whole = {plain, {ForestKind::numeric, 20}};
    auto released = build(ResponseFamily::gaussian, drawnK, whole, 9902);
    drawsOf(*released, 3);
    released->setForestCoefficientPrior(0, false, 3.0, nan);
    drawsOf(*released, 5);
    SamplerStateData whileReleased;
    released->getState(whileReleased);
    released->setForestCoefficientPrior(0, true, nan, nan);
    std::vector<double> kStart(numChains);
    for (size_t c = 0; c < numChains; ++c)
      kStart[c] = TestPeer::forestKAt(released->chain(c), 0);
    check(released->setState(whileReleased, nullptr) &&
            everyChain(*released,
                       [&](Chain<ConstantGaussianLeaf>& chain, size_t c) {
                         return std::isnan(
                                  whileReleased.chains[c].forests[0].k) &&
                                TestPeer::forestUpdateKAt(chain, 0) &&
                                TestPeer::forestKAt(chain, 0) == kStart[c];
                       }),
          "coefficient live: a state stored while released holds no k, so "
          "installed after a hold-again it leaves k at its start");
  }

  for (std::vector<ext_rng*>& rngs : allRngs) destroyDrawRngs(rngs);
  rngState = savedRngState;
  printf("ok: coefficient prior live\n");
}

// The tree prior install writes the named forest's base and power on every
// chain and nothing else; every refusal - an index naming no forest, a base
// outside (0, 1), a power not positive - writes no chain.
static void testForestTreePriorInstall() {
  std::uint64_t savedRngState = rngState;
  MoveFixtureData d;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const TreePriorValues moved{0.5, 3.0};
  const TreePriorValues defaults{};
  {
    std::vector<ext_rng*> rngs;
    auto sampler = makeThreeForestSampler(d, 2, 61u, rngs);
    const std::vector<TreePriorValues> created(3, defaults);
    const struct { std::size_t forest; double base, power; } refused[] = {
      {3, 0.5, 3.0}, {varianceForestIndex, 0.5, 3.0}, {1, 0.0, 3.0},
      {1, 1.0, 3.0}, {1, -0.5, 3.0}, {1, nan, 3.0}, {1, 0.5, 0.0},
      {1, 0.5, -1.0}, {1, 0.5, nan}};
    bool allRefused = true, untouched = true;
    for (const auto& r : refused) {
      allRefused &= !sampler->setForestTreePrior(r.forest, r.base, r.power);
      for (std::size_t c = 0; c < 2; ++c)
        untouched &= meanTreePriors(*sampler, c) == created;
    }
    check(allRefused, "tree prior install: an index naming no forest, a base "
                      "outside (0, 1) and a power not positive are refused");
    check(untouched, "tree prior install: a refusal writes no chain");

    check(sampler->setForestTreePrior(1, moved.base, moved.power),
          "tree prior install: the middle forest's install is taken");
    const std::vector<TreePriorValues> wanted{defaults, moved, defaults};
    bool written = true;
    for (std::size_t c = 0; c < 2; ++c)
      written &= meanTreePriors(*sampler, c) == wanted;
    check(written, "tree prior install: the middle forest alone moves, on "
                   "every chain");
    sampler.reset();
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs;
    auto sampler = makeVarianceTreePriorSampler(d, 2, 63u, rngs);
    check(!sampler->setForestTreePrior(1, moved.base, moved.power) &&
            !sampler->setForestTreePrior(varianceForestIndex, 1.5,
                                         moved.power),
          "variance tree prior install: a second mean forest and a bad base "
          "are refused");
    bool untouched = true;
    for (std::size_t c = 0; c < 2; ++c)
      untouched &=
        valuesOf(TestPeer::varianceForest(sampler->chain(c)).treePrior) ==
        defaults;
    check(untouched, "variance tree prior install: a refusal writes nothing");
    check(sampler->setForestTreePrior(varianceForestIndex, moved.base,
                                      moved.power),
          "variance tree prior install: the variance forest's is taken");
    bool written = true;
    for (std::size_t c = 0; c < 2; ++c)
      written &=
        valuesOf(TestPeer::varianceForest(sampler->chain(c)).treePrior) ==
          moved &&
        meanTreePriors(*sampler, c) ==
          std::vector<TreePriorValues>{defaults};
    check(written, "variance tree prior install: the variance forest alone "
                   "moves, on every chain");
    sampler.reset();
    destroyRngs(rngs);
  }
  rngState = savedRngState;
  printf("ok: per-forest tree prior install\n");
}

// Installed before any run, the tree prior install is creating with the
// values: the same draws, bitwise, on two chains, for the middle of three
// forests, for the variance forest and for a single forest choosing its split
// variables by stated weights or by DART, where creating with the values
// draws otherwise than the defaults do.
static void testForestTreePriorMatchesCreation() {
  std::uint64_t savedRngState = rngState;
  MoveFixtureData d;
  const TreePriorValues moved{0.5, 3.0};
  auto bothChains = [](ConstantLeafSampler& sampler) {
    std::vector<double> out;
    for (std::size_t c = 0; c < sampler.numChains(); ++c) {
      Chain<ConstantGaussianLeaf>& chain = sampler.chain(c);
      for (std::size_t f = 0; f < chain.numForests(); ++f) {
        const std::vector<double>& total =
          TestPeer::totalFitsInForest(chain, f);
        out.insert(out.end(), total.begin(), total.end());
      }
      if (const double* variance = TestPeer::varianceFits(chain))
        out.insert(out.end(), variance, variance + MoveFixtureData::n);
    }
    return out;
  };
  {
    std::vector<ext_rng*> rngs;
    const TreePriorValues created[3] = {{}, moved, {}};
    auto withValues = makeThreeForestSampler(d, 2, 71u, rngs, created);
    auto installed = makeThreeForestSampler(d, 2, 71u, rngs);
    auto plain = makeThreeForestSampler(d, 2, 71u, rngs);
    check(installed->setForestTreePrior(1, moved.base, moved.power),
          "tree prior twin: the install before any run is taken");
    Results results;
    withValues->run(20, 5, results);
    installed->run(20, 5, results);
    plain->run(20, 5, results);
    check(bothChains(*withValues) == bothChains(*installed),
          "tree prior twin: installed before any run, the middle forest's "
          "values draw what creating with them draws");
    check(bothChains(*withValues) != bothChains(*plain),
          "tree prior twin: the values move the draws");
    withValues.reset();
    installed.reset();
    plain.reset();
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs;
    auto withValues = makeVarianceTreePriorSampler(d, 2, 73u, rngs, moved);
    auto installed = makeVarianceTreePriorSampler(d, 2, 73u, rngs);
    auto plain = makeVarianceTreePriorSampler(d, 2, 73u, rngs);
    check(installed->setForestTreePrior(varianceForestIndex, moved.base,
                                        moved.power),
          "variance tree prior twin: the install before any run is taken");
    Results results;
    withValues->run(20, 5, results);
    installed->run(20, 5, results);
    plain->run(20, 5, results);
    check(bothChains(*withValues) == bothChains(*installed),
          "variance tree prior twin: installed before any run, the values "
          "draw what creating with them draws");
    check(bothChains(*withValues) != bothChains(*plain),
          "variance tree prior twin: the values move the draws");
    withValues.reset();
    installed.reset();
    plain.reset();
    destroyRngs(rngs);
  }
  // a single forest choosing its split variables by stated weights or by
  // DART: the install moves the depth alone, the selector kept
  const double splitProbabilities[MoveFixtureData::p] = {0.8, 0.2};
  for (bool dart : {false, true}) {
    auto build = [&](std::vector<ext_rng*>& rngs, TreePriorValues prior) {
      for (std::uint_least32_t c = 0; c < 2; ++c) {
        ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
        ext_rng_setSeed(rng, 79u + c);
        rngs.push_back(rng);
      }
      SamplerOptions options;
      options.numTrees = 8;
      options.numChains = 2;
      options.base = prior.base;
      options.power = prior.power;
      if (dart)
        options.useDart = true;
      else
        options.splitProbabilities = splitProbabilities;
      return std::make_unique<ConstantLeafSampler>(
        d.x.data(), d.y.data(), d.n, d.p, nullptr, nullptr,
        ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
        rngs.data() + (rngs.size() - 2));
    };
    const char* name = dart ? "DART" : "split probabilities";
    std::string message;
    auto what = [&](const char* text) {
      message = std::string(name) + " tree prior twin: " + text;
      return message.c_str();
    };
    std::vector<ext_rng*> rngs;
    auto withValues = build(rngs, moved);
    auto installed = build(rngs, {});
    auto plain = build(rngs, {});
    check(installed->setForestTreePrior(0, moved.base, moved.power),
          what("the install before any run is taken"));
    Results results;
    withValues->run(20, 5, results);
    installed->run(20, 5, results);
    plain->run(20, 5, results);
    check(bothChains(*withValues) == bothChains(*installed),
          what("installed before any run, the values draw what creating "
               "with them draws"));
    check(bothChains(*withValues) != bothChains(*plain),
          what("the values move the draws"));
    withValues.reset();
    installed.reset();
    plain.reset();
    destroyRngs(rngs);
  }
  rngState = savedRngState;
  printf("ok: per-forest tree prior install matches creation\n");
}

namespace {
// The sweep hook through the chain view: the per-sweep conditioning a larger
// sampler does on dbarts' own threads, one chain at a time.

/// The fixture the hook tests share: four chains over the mutation data with
/// test rows, gaussian or probit, generated from a private stream so the
/// suites after this one draw what they drew before it existed.
struct HookData {
  static constexpr size_t n = 120, nTest = 20, numChains = 4;
  std::vector<double> x, y, binary, xTest;
  HookData() {
    std::uint64_t saved = rngState;
    rngState = 0x2545f4914f6cdd1dull;
    makeMutationData(x, y, n);
    std::vector<double> unused;
    makeMutationData(xTest, unused, nTest);
    rngState = saved;
    binary.resize(n);
    for (size_t i = 0; i < n; ++i) binary[i] = y[i] > 1.0 ? 1.0 : 0.0;
  }
};

/// A sampler over HookData and the generators it borrows, released in that
/// order.
struct HookSampler {
  std::vector<ext_rng*> rngs;
  std::unique_ptr<ConstantLeafSampler> sampler;
  HookSampler(const HookData& data, ResponseFamily family, size_t numThreads,
              size_t capacity = 0) {
    rngs = makeDrawRngs(HookData::numChains, 6100);
    SamplerOptions options;
    options.numTrees = 15;
    options.numChains = HookData::numChains;
    options.numThreads = numThreads;
    options.keepTrees = capacity > 0;
    options.numSamplesToStore = capacity;
    const double* y = family == ResponseFamily::probit ? data.binary.data()
                                                        : data.y.data();
    sampler = std::make_unique<ConstantLeafSampler>(
      data.x.data(), y, HookData::n, 2, nullptr, nullptr, family, 1.0, 3.0,
      0.37804942330213542, options, rngs.data());
    sampler->setTestPredictors(data.xTest.data(), HookData::nTest);
  }
  ~HookSampler() {
    sampler.reset();
    destroyDrawRngs(rngs);
  }
};

/// Every per-draw channel a run records, chain-major, numDraws per chain.
struct HookChannels {
  size_t numDraws;
  std::vector<double> sigma, train, test, logLikelihood;
  std::vector<std::uint32_t> varcount;
  explicit HookChannels(size_t numDraws)
    : numDraws(numDraws),
      sigma(HookData::numChains * numDraws),
      train(HookData::numChains * numDraws * HookData::n),
      test(HookData::numChains * numDraws * HookData::nTest),
      logLikelihood(HookData::numChains * numDraws * HookData::n),
      varcount(HookData::numChains * numDraws * 2) {}
  Results results() {
    Results r;
    r.sigma = sigma.data();
    r.trainingFits = train.data();
    r.testFits = test.data();
    r.logLikelihood = logLikelihood.data();
    r.variableCounts = varcount.data();
    return r;
  }
  /// Copies a one-draw run's channels in as draw \p d of every chain.
  void place(const HookChannels& one, size_t d) {
    auto put = [&](const auto& from, auto& to, size_t width) {
      for (size_t c = 0; c < HookData::numChains; ++c)
        std::copy(from.begin() + c * width, from.begin() + (c + 1) * width,
                  to.begin() + (c * numDraws + d) * width);
    };
    put(one.sigma, sigma, 1);
    put(one.train, train, HookData::n);
    put(one.test, test, HookData::nTest);
    put(one.logLikelihood, logLikelihood, HookData::n);
    put(one.varcount, varcount, 2);
  }
  bool operator==(const HookChannels& other) const {
    return sameBits(sigma, other.sigma) && sameBits(train, other.train) &&
           sameBits(test, other.test) &&
           sameBits(logLikelihood, other.logLikelihood) &&
           varcount == other.varcount;
  }
};

/// A toy Gibbs step outside the sampler, one per chain: each chain's next
/// offset and sigma are a fixed function of its own last draw, which the
/// draw callback records on the chain's own thread.
struct ToyGibbs {
  bool setsSigma;
  std::vector<std::vector<double>> lastTrain, offset;
  std::vector<double> lastSigma;
  std::vector<char> hasDraw;
  explicit ToyGibbs(bool setsSigma)
    : setsSigma(setsSigma),
      lastTrain(HookData::numChains, std::vector<double>(HookData::n)),
      offset(HookData::numChains, std::vector<double>(HookData::n)),
      lastSigma(HookData::numChains), hasDraw(HookData::numChains, 0) {}
  /// Fills chain c's offset buffer and returns its next sigma.
  double step(size_t c) {
    for (size_t i = 0; i < HookData::n; ++i)
      offset[c][i] = 0.3 * lastTrain[c][i] - 0.05 * static_cast<double>(c + 1);
    return 0.5 * lastSigma[c] + 0.2;
  }
};
int toyGibbsDraw(void* context, const DrawInfo* draw) {
  ToyGibbs& gibbs = *static_cast<ToyGibbs*>(context);
  size_t c = draw->chainIndex;
  std::copy(draw->train, draw->train + HookData::n, gibbs.lastTrain[c].begin());
  gibbs.lastSigma[c] = draw->sigma;
  gibbs.hasDraw[c] = 1;
  return 0;
}
int toyGibbsSweep(void* context, ChainView& chain, size_t c, size_t, bool) {
  ToyGibbs& gibbs = *static_cast<ToyGibbs*>(context);
  if (!gibbs.hasDraw[c]) return 0;
  double sigma = gibbs.step(c);
  chain.setOffsetHoldingScale(gibbs.offset[c].data());
  if (gibbs.setsSigma) chain.setSigma(sigma);
  return 0;
}
/// The same step through the flat API's chain view, which stops the run on
/// any status but the one the family warrants: a write, or a pinned sigma.
int toyGibbsViewSweep(void* context, dbarts_chain_view* view, size_t, int) {
  ToyGibbs& gibbs = *static_cast<ToyGibbs*>(context);
  size_t c = view->chainIndex;
  if (!gibbs.hasDraw[c]) return 0;
  double sigma = gibbs.step(c);
  int sigmaStatus = gibbs.setsSigma ? DBARTS_OK : DBARTS_UNSUPPORTED;
  return view->setOffset(view, gibbs.offset[c].data()) != DBARTS_OK ||
         view->setSigma(view, sigma) != sigmaStatus;
}
}  // namespace

/// The toy Gibbs step made inside one run through the sweep hook equals the
/// same step made between one-sweep runs through Chain::setOffset and
/// Chain::setSigma, in every channel, at 1, 2, 3 and 4 threads (3 leaves one
/// worker two chains). Probit carries the offset into its latents, which the
/// sweep draws after the hook.
static void testSweepHookMatchesOneSweepRuns() {
  const HookData data;
  const size_t numSweeps = 6;
  const ResponseFamily families[] = {ResponseFamily::gaussian,
                                     ResponseFamily::probit};
  for (ResponseFamily family : families) {
    bool gaussian = family == ResponseFamily::gaussian;
    const char* label = gaussian ? "gaussian" : "probit";

    HookChannels reference(numSweeps);
    {
      HookSampler fixture(data, family, 1);
      ToyGibbs gibbs(gaussian);
      DrawHook record{&toyGibbsDraw, &gibbs};
      for (size_t s = 0; s < numSweeps; ++s) {
        for (size_t c = 0; c < HookData::numChains; ++c) {
          if (!gibbs.hasDraw[c]) continue;
          double sigma = gibbs.step(c);
          fixture.sampler->chain(c).setOffset(gibbs.offset[c].data(), false);
          if (gibbs.setsSigma) fixture.sampler->chain(c).setSigma(sigma);
        }
        HookChannels one(1);
        Results results = one.results();
        fixture.sampler->run(0, 1, results, {}, {}, record);
        reference.place(one, s);
      }
    }

    HookChannels unhooked(numSweeps);
    {
      HookSampler fixture(data, family, 1);
      Results results = unhooked.results();
      fixture.sampler->run(0, numSweeps, results);
    }
    check(!(unhooked == reference),
          (std::string("sweep hook (") + label +
           "): the toy step moves the draws it is checked by").c_str());

    for (size_t numThreads = 1; numThreads <= 4; ++numThreads) {
      HookSampler fixture(data, family, numThreads);
      ToyGibbs gibbs(gaussian);
      HookChannels hooked(numSweeps);
      Results results = hooked.results();
      bartcore::CallbackStop stopped = staleStop();
      bool canceled = fixture.sampler->run(
        0, numSweeps, results, {}, SweepHook{&toyGibbsSweep, &gibbs},
        DrawHook{&toyGibbsDraw, &gibbs}, &stopped);
      check(!canceled && !asked(stopped) && hooked == reference,
            (std::string("sweep hook (") + label + ", " +
             std::to_string(numThreads) +
             " threads): every channel equals the one-sweep runs'").c_str());

      // and through the flat API's shipped hook, each chain's view writing
      // the chain's own buffer
      HookSampler viewFixture(data, family, numThreads);
      ToyGibbs viewGibbs(gaussian);
      bartcore_bridge::ShippedSweepHook shipped;
      shipped.set(&toyGibbsViewSweep, &viewGibbs, HookData::numChains,
                  HookData::n);
      HookChannels viaView(numSweeps);
      Results viewResults = viaView.results();
      canceled = viewFixture.sampler->run(
        0, numSweeps, viewResults, {},
        shipped.prepareRun(HookData::numChains, HookData::n, !gaussian),
        DrawHook{&toyGibbsDraw, &viewGibbs});
      bool ownBuffers = true;
      for (size_t c = 0; c < HookData::numChains; ++c)
        ownBuffers &= viewFixture.sampler->chain(c).offset() ==
                      shipped.chainOffsets[c].data();
      check(!canceled && ownBuffers && viaView == reference,
            (std::string("sweep hook view (") + label + ", " +
             std::to_string(numThreads) +
             " threads): every channel equals the one-sweep runs', each "
             "chain on its own buffer").c_str());
    }
  }
  printf("ok: a sweep hook equals one-sweep runs at 1 to 4 threads\n");
}

namespace {
/// Stops chain \p chain at sweep \p sweep, or throws there.
struct HookStop {
  size_t chain = 1, sweep = 3;
  bool throws = false;
};
int hookStopSweep(void* context, ChainView&, size_t c, size_t sweep, bool) {
  const HookStop& stop = *static_cast<const HookStop*>(context);
  if (c != stop.chain || sweep != stop.sweep) return 0;
  if (stop.throws) throw std::runtime_error("sweep hook refused");
  return 1;
}
/// Holds each chain at its first sweep until the run's interrupt poll has run,
/// so a poll lands inside the run however the threads are scheduled.
struct PollGate {
  std::atomic<bool> polled{false};
};
int waitForPollSweep(void* context, ChainView&, size_t, size_t, bool) {
  const PollGate& gate = *static_cast<const PollGate*>(context);
  while (!gate.polled.load(std::memory_order_acquire))
    std::this_thread::yield();
  return 0;
}
/// The draw callback's stop at the same place: after chain's draw sweep - 1,
/// which is the last one a hook stop before sweep lets it make.
int hookStopDraw(void* context, const DrawInfo* draw) {
  const HookStop& stop = *static_cast<const HookStop*>(context);
  return draw->chainIndex == stop.chain && draw->drawIndex + 1 == stop.sweep
           ? 1 : 0;
}
}  // namespace

/// A hook's nonzero return stops the run as a draw callback's does, and is
/// reported as a callback's stop, not an interrupt; a hook's exception comes
/// back to the caller after the join, inline and from a worker, and leaves the
/// store as a stop does.
static void testSweepHookStopAndThrow() {
  const HookData data;
  const size_t capacity = 8;
  Results none;
  auto served = [](const ConstantLeafSampler& sampler) {
    std::vector<std::vector<ServedDraw>> draws;
    for (size_t c = 0; c < sampler.numChains(); ++c)
      draws.push_back(servedDraws(sampler, c));
    return draws;
  };

  // inline: chain 0 runs its four sweeps whole, chain 1 stops before sweep
  // 3, chains 2 and 3 never start - the store exactly as a draw callback's
  // stop leaves it, the four slots chain 0 wrote dropped
  {
    HookStop stop;
    const size_t numSweeps = 4;
    HookSampler byHook(data, ResponseFamily::gaussian, 1, capacity);
    HookSampler byDraw(data, ResponseFamily::gaussian, 1, capacity);
    byHook.sampler->run(5, capacity, none);
    byDraw.sampler->run(5, capacity, none);
    bartcore::CallbackStop stopped;
    bool canceled =
      byHook.sampler->run(0, numSweeps, none, []() { return false; },
                          SweepHook{&hookStopSweep, &stop}, DrawHook(),
                          &stopped);
    bartcore::CallbackStop drawStopped;
    byDraw.sampler->run(0, numSweeps, none, {}, SweepHook(),
                        DrawHook{&hookStopDraw, &stop}, &drawStopped);
    check(canceled && asked(stopped) && asked(drawStopped) &&
            stopped.source == bartcore::CallbackStop::Source::sweepHook &&
            drawStopped.source == bartcore::CallbackStop::Source::drawCallback,
          "sweep hook stop: reported as a callback's stop");
    check(byHook.sampler->filledSavedDraws() ==
              byDraw.sampler->filledSavedDraws() &&
            byHook.sampler->currentSampleNum() ==
              byDraw.sampler->currentSampleNum() &&
            byHook.sampler->filledSavedDraws() == capacity - numSweeps,
          "sweep hook stop: the store's cursor and counts are a draw "
          "callback's stop's");
    bool same = true;
    for (size_t c = 0; c < HookData::numChains; ++c) {
      std::vector<ServedDraw> a = servedDraws(*byHook.sampler, c);
      std::vector<ServedDraw> b = servedDraws(*byDraw.sampler, c);
      same &= a.size() == b.size();
      for (size_t d = 0; same && d < a.size(); ++d)
        same &= sameServedDraw(a[d], b[d]);
    }
    check(same, "sweep hook stop: the store serves a draw callback's stop's "
                "draws");
  }

  // on workers: every chain stops at its next boundary, the cursor stays and
  // the slots chain 1 began are dropped
  {
    HookStop stop;
    HookSampler fixture(data, ResponseFamily::gaussian, 4, capacity);
    fixture.sampler->run(5, capacity, none);
    std::vector<std::vector<ServedDraw>> before = served(*fixture.sampler);
    size_t cursor = fixture.sampler->currentSampleNum();
    bartcore::CallbackStop stopped;
    bool canceled = fixture.sampler->run(0, capacity, none, {},
                                         SweepHook{&hookStopSweep, &stop},
                                         DrawHook(), &stopped);
    check(canceled && asked(stopped) &&
            fixture.sampler->currentSampleNum() == cursor &&
            fixture.sampler->filledSavedDraws() <= capacity - stop.sweep &&
            servesNewestOf(*fixture.sampler, before),
          "sweep hook stop on workers: reported as a callback's stop, and the "
          "store keeps the earlier run's newest draws");
  }

  // an interrupt with a hook registered is not reported as the hook's stop
  {
    PollGate gate;
    HookSampler fixture(data, ResponseFamily::gaussian, 2);
    bartcore::CallbackStop stopped = staleStop();
    auto poll = [&gate]() {
      gate.polled.store(true, std::memory_order_release);
      return true;
    };
    bool canceled = fixture.sampler->run(0, 4, none, poll,
                                         SweepHook{&waitForPollSweep, &gate},
                                         DrawHook(), &stopped);
    check(canceled && !asked(stopped),
          "sweep hook stop: an interrupt is not reported as the hook's stop");
  }

  // a throw comes back after the join, inline and from a worker, and leaves
  // the store as a stop does and the sampler running on
  for (size_t numThreads : {size_t(1), size_t(4)}) {
    HookStop thrower;
    thrower.chain = 2;
    thrower.sweep = 2;
    thrower.throws = true;
    HookSampler fixture(data, ResponseFamily::gaussian, numThreads, capacity);
    fixture.sampler->run(5, capacity, none);
    std::vector<std::vector<ServedDraw>> before = served(*fixture.sampler);
    size_t cursor = fixture.sampler->currentSampleNum();
    std::string message;
    try {
      fixture.sampler->run(0, capacity, none, {},
                           SweepHook{&hookStopSweep, &thrower});
    } catch (const std::runtime_error& error) {
      message = error.what();
    }
    std::string label = std::string("sweep hook throw (") +
                        std::to_string(numThreads) + " threads): ";
    check(message == "sweep hook refused" && !fixture.sampler->isRunning(),
          (label + "the exception reaches the caller").c_str());
    check(fixture.sampler->currentSampleNum() == cursor &&
            servesNewestOf(*fixture.sampler, before),
          (label + "the store is a stop's").c_str());
    std::vector<double> sigma(HookData::numChains * 3);
    Results after;
    after.sigma = sigma.data();
    bool canceled = fixture.sampler->run(0, 3, after);
    bool finite = true;
    for (double s : sigma) finite &= std::isfinite(s) && s > 0.0;
    check(!canceled && finite, (label + "the sampler runs on").c_str());
  }
  printf("ok: a sweep hook's stop and throw\n");
}

namespace {
/// Writes chain \p target's offset through the view and nothing else, and
/// records whether the sampler read as running inside every call.
struct OneChainOffset {
  size_t target = 2;
  std::vector<double> offset;
  const ConstantLeafSampler* sampler = nullptr;
  std::atomic<bool> sawIdle{false};
};
int oneChainOffsetSweep(void* context, ChainView& chain, size_t c, size_t,
                        bool) {
  OneChainOffset& write = *static_cast<OneChainOffset*>(context);
  if (!write.sampler->isRunning())
    write.sawIdle.store(true, std::memory_order_relaxed);
  if (c == write.target) chain.setOffsetHoldingScale(write.offset.data());
  return 0;
}
}  // namespace

/// Chain c's offset write through its view leaves every other chain's working
/// response and draws bit for bit, and moves chain c's.
static void testSweepHookChainIsolation() {
  const HookData data;
  const size_t numSweeps = 3;
  OneChainOffset write;
  write.offset.resize(HookData::n);
  for (size_t i = 0; i < HookData::n; ++i)
    write.offset[i] = 0.4 * std::sin(static_cast<double>(i));

  HookSampler hooked(data, ResponseFamily::gaussian, 2);
  HookSampler plain(data, ResponseFamily::gaussian, 2);
  write.sampler = hooked.sampler.get();
  HookChannels withWrite(numSweeps), without(numSweeps);
  Results a = withWrite.results(), b = without.results();
  hooked.sampler->run(0, numSweeps, a, {},
                      SweepHook{&oneChainOffsetSweep, &write});
  plain.sampler->run(0, numSweeps, b);

  bool othersKept = true, targetMoved = false;
  const size_t width = numSweeps * HookData::n;
  for (size_t c = 0; c < HookData::numChains; ++c) {
    const double* wa = TestPeer::workingResponse(hooked.sampler->chain(c));
    const double* wb = TestPeer::workingResponse(plain.sampler->chain(c));
    bool sameWorking =
      std::memcmp(wa, wb, HookData::n * sizeof(double)) == 0;
    bool sameFits = std::memcmp(withWrite.train.data() + c * width,
                                without.train.data() + c * width,
                                width * sizeof(double)) == 0 &&
                    withWrite.sigma[c * numSweeps] ==
                      without.sigma[c * numSweeps];
    if (c == write.target) targetMoved = !sameWorking && !sameFits;
    else othersKept &= sameWorking && sameFits;
  }
  check(othersKept, "sweep hook isolation: chain 2's offset write leaves every "
                    "other chain's working response and draws");
  check(targetMoved, "sweep hook isolation: and moves chain 2's");
  check(!write.sawIdle.load(),
        "sweep hook isolation: the sampler reads as running inside the hook, "
        "on a worker");

  // the write is chain 2's own until the sampler-wide offset is restored,
  // which equals a sampler-wide install of the offset in force
  HookSampler reinstalled(data, ResponseFamily::gaussian, 2);
  HookChannels discarded(numSweeps);
  Results d = discarded.results();
  write.sampler = reinstalled.sampler.get();
  reinstalled.sampler->run(0, numSweeps, d, {},
                           SweepHook{&oneChainOffsetSweep, &write});
  check(hooked.sampler->chainsHoldOwnOffsets() &&
          !plain.sampler->chainsHoldOwnOffsets(),
        "sweep hook isolation: the hooked sampler's chains hold their own "
        "offsets, the plain one's do not");
  hooked.sampler->restoreSharedOffset();
  reinstalled.sampler->setOffset(nullptr, false);
  HookChannels restored(2), installed(2);
  Results r = restored.results(), i = installed.results();
  hooked.sampler->run(0, 2, r);
  reinstalled.sampler->run(0, 2, i);
  check(!hooked.sampler->chainsHoldOwnOffsets() &&
          restored.train == installed.train &&
          restored.sigma == installed.sigma,
        "sweep hook isolation: restoring the sampler-wide offset equals "
        "installing it");
  printf("ok: a sweep hook's write reaches its chain alone\n");
}

/// Test rows that are the training rows twice over, the first predictor
/// changed, and whose offset follows the training rows'. After each way the
/// training offset changes, each recorded draw of each chain is to the bit the
/// fit a twin of no test offset records plus the offset worked out by hand,
/// and its training fits are the twin's.
static void testLinkedTestOffset() {
  constexpr size_t n = HookData::n, numTest = 2 * n, numDraws = 2;
  constexpr size_t numChains = HookData::numChains;
  const HookData data;
  std::vector<double> xTest(2 * numTest), change(numTest), offset(n),
    later(n), given(numTest);
  for (size_t t = 0; t < numTest; ++t) {
    xTest[t] = t < n ? 1.0 - data.x[t] : 0.5;
    xTest[t + numTest] = data.x[t % n + n];
    change[t] = 0.3 * xTest[t] - 0.3 * data.x[t % n];
    given[t] = std::cos(static_cast<double>(t));
  }
  std::vector<std::vector<double>> own(numChains, std::vector<double>(n));
  for (size_t i = 0; i < n; ++i) {
    offset[i] = 0.7 * std::sin(static_cast<double>(i));
    later[i] = -0.2 * offset[i] + 0.1;
    for (size_t c = 0; c < numChains; ++c)
      own[c][i] = offset[i] / static_cast<double>(c + 3);
  }

  HookSampler linkedFixture(data, ResponseFamily::gaussian, 2);
  HookSampler plainFixture(data, ResponseFamily::gaussian, 2);
  ConstantLeafSampler& linked = *linkedFixture.sampler;
  ConstantLeafSampler& plain = *plainFixture.sampler;
  linked.setTestPredictors(xTest.data(), numTest);
  plain.setTestPredictors(xTest.data(), numTest);

  // runs both, and holds chain c's test rows to trainingOffset(c) + testChange
  auto holds = [&](const char* what, auto trainingOffset,
                   const double* testChange, const SweepHook& hook = {}) {
    const size_t size = numChains * numDraws;
    std::vector<double> linkedTrain(size * n), plainTrain(size * n),
      linkedTest(size * numTest), expected(size * numTest);
    Results a, b;
    a.trainingFits = linkedTrain.data();
    a.testFits = linkedTest.data();
    b.trainingFits = plainTrain.data();
    b.testFits = expected.data();
    linked.run(0, numDraws, a, {}, hook);
    plain.run(0, numDraws, b, {}, hook);
    for (size_t k = 0; k < size * numTest; ++k) {
      const size_t t = k % numTest;
      const double* base = trainingOffset(k / (numDraws * numTest));
      if (base != nullptr && testChange != nullptr)
        expected[k] += base[t % n] + testChange[t];
      else if (base != nullptr)
        expected[k] += base[t % n];
      else if (testChange != nullptr)
        expected[k] += testChange[t];
    }
    check(sameBits(linkedTrain, plainTrain) && sameBits(linkedTest, expected),
          (std::string("linked test offset: ") + what).c_str());
  };
  auto none = [](size_t) { return static_cast<const double*>(nullptr); };
  auto shared = [&](size_t) { return linked.offset(); };
  auto ofChain = [&](size_t c) { return linked.chain(c).offset(); };
  auto setBoth = [&](const double* values) {
    linked.setOffset(values, false);
    plain.setOffset(values, false);
  };

  linked.linkTestOffset(nullptr);
  holds("nothing where neither the training rows nor the settings have one",
        none, nullptr);
  setBoth(offset.data());
  holds("the training rows' own", shared, nullptr);
  linked.linkTestOffset(change.data());
  holds("with each row's change", shared, change.data());
  setBoth(later.data());
  holds("after a sampler-wide set", shared, change.data());
  setBoth(nullptr);
  holds("the change alone once the training offset is removed", none,
        change.data());

  setBoth(offset.data());
  auto writeOwn = [&](ChainView& chain, size_t c, size_t, bool) {
    chain.setOffsetHoldingScale(own[c].data());
    return false;
  };
  holds("each chain's own after a sweep hook's set",
        [&](size_t c) { return own[c].data(); }, change.data(),
        sweepHookOf(writeOwn));
  // the shift moves the chain's offset at the first sweep, and both kept draws
  // are made under it
  std::vector<std::vector<double>> levels(numChains, std::vector<double>(n));
  std::vector<double> shifts(numChains, 0.0);
  auto shiftLevel = [&](ChainView& chain, size_t c, size_t sweep, bool) {
    if (sweep != 0) return false;
    return chain.drawSharedLevelShift(1.0, 0.0, levels[c].data(),
                                      &shifts[c]) != LevelShiftOutcome::done;
  };
  // the twin runs second and draws the same shifts into the same buffers
  holds("each chain's own after a level shift", ofChain, change.data(),
        sweepHookOf(shiftLevel));
  bool moved = true;
  for (size_t c = 0; c < numChains; ++c)
    moved &= shifts[c] != 0.0 && levels[c][0] != own[c][0];
  check(moved, "linked test offset: the level shift moves every chain's");
  linked.restoreSharedOffset();
  plain.restoreSharedOffset();
  holds("the sampler-wide one once it is restored", shared, change.data());

  linked.setTestPredictors(xTest.data(), numTest);
  holds("after new values of the test rows", shared, change.data());
  // what a caller asks before it gives new rows alone, whose number an offset
  // fixes: rows that follow have one though they hold no change
  linked.linkTestOffset(nullptr);
  bool counted = linked.data().hasTestOffset();
  linked.setTestOffset(nullptr);
  counted &= !linked.data().hasTestOffset();
  check(counted, "linked test offset: rows that follow have an offset");
  linked.setTestOffset(given.data());
  setBoth(later.data());
  holds("not after a test offset is given", none, given.data());
  linked.linkTestOffset(change.data());
  bool installed = true;
  for (ConstantLeafSampler* sampler : {&linked, &plain})
    installed &= sampler->setData(data.x.data(), data.y.data(), n, nullptr,
                                  offset.data(), xTest.data(), numTest,
                                  nullptr);
  holds("nor after new data", none, nullptr);
  linked.linkTestOffset(change.data());
  holds("until they are linked again", shared, change.data());
  check(installed, "linked test offset: the new data are taken");
  printf("ok: a linked test offset follows the training rows'\n");
}

// The test offset goes in with the scale and shift, in one pass: the bits of a
// fit recorded without one with the offset added after.
static void testTestOffsetOnePass() {
  const HookData data;
  const size_t n = HookData::n, numDraws = 3;
  std::vector<double> testOffset(n);
  for (size_t i = 0; i < n; ++i) testOffset[i] = 0.1 * static_cast<double>(i);
  auto testFitsUnder = [&](const double* offset) {
    HookSampler fixture(data, ResponseFamily::gaussian, 1);
    fixture.sampler->setTestPredictors(data.x.data(), n);
    fixture.sampler->setTestOffset(offset);
    std::vector<double> fits(n * numDraws * HookData::numChains);
    Results results;
    results.testFits = fits.data();
    fixture.sampler->run(4, numDraws, results);
    return fits;
  };
  std::vector<double> expected = testFitsUnder(nullptr);
  for (size_t k = 0; k < expected.size(); ++k) expected[k] += testOffset[k % n];
  check(sameBits(testFitsUnder(testOffset.data()), expected),
        "a test offset is added to the bits recorded without it");
  printf("ok: the test offset's one pass\n");
}

// Trees drawn from the prior start from fits of 0, so the sweep after them
// records what its trees give.
static void testTotalsAfterPriorDraw() {
  const HookData data;
  const size_t n = HookData::n;
  HookSampler fixture(data, ResponseFamily::gaussian, 1);
  ConstantLeafSampler& sampler = *fixture.sampler;
  Results none;
  sampler.run(10, 0, none);
  sampler.sampleTreesFromPrior();
  std::vector<double> recorded(n * HookData::numChains),
    replayed(recorded.size());
  Results results;
  results.trainingFits = recorded.data();
  sampler.run(0, 1, results);
  sampler.predict(data.x.data(), n, 1, replayed.data());
  double worst = 0.0;
  for (size_t k = 0; k < recorded.size(); ++k)
    worst = std::max(worst, std::fabs(recorded[k] - replayed[k]));
  check(worst < 1.0e-12, "the training fits after a prior draw are its trees'");
  printf("ok: the training totals after a prior draw\n");
}

namespace {
/// Each chain's draw latents, copied at its last draw, and the draws that
/// carried train and the log-likelihood.
struct LatentCopy {
  std::vector<std::vector<double>> latents =
    std::vector<std::vector<double>>(HookData::numChains);
  std::atomic<int> nullDraws{0}, trainDraws{0}, logLikelihoodDraws{0};
};
int latentCopyDraw(void* context, const DrawInfo* draw) {
  LatentCopy& copy = *static_cast<LatentCopy*>(context);
  if (draw->train != nullptr)
    copy.trainDraws.fetch_add(1, std::memory_order_relaxed);
  if (draw->logLikelihood != nullptr)
    copy.logLikelihoodDraws.fetch_add(1, std::memory_order_relaxed);
  if (draw->latents == nullptr) {
    copy.nullDraws.fetch_add(1, std::memory_order_relaxed);
    return 0;
  }
  copy.latents[draw->chainIndex].assign(draw->latents,
                                        draw->latents + draw->numObservations);
  return 0;
}
}  // namespace

/// DrawInfo's latents are the chain's own augmentation values, the ones the
/// sampler reports after the run; null where the family augments none.
static void testDrawInfoLatents() {
  const HookData data;
  {
    HookSampler fixture(data, ResponseFamily::probit, 2);
    Results none;
    fixture.sampler->run(3, 0, none);
    LatentCopy copy;
    fixture.sampler->run(0, 1, none, {}, SweepHook(),
                         DrawHook{&latentCopyDraw, &copy});
    bool equal = copy.nullDraws.load() == 0, distinct = true;
    for (size_t c = 0; c < HookData::numChains; ++c) {
      const double* live = fixture.sampler->latents(c);
      equal &= copy.latents[c].size() == HookData::n &&
               std::equal(copy.latents[c].begin(), copy.latents[c].end(),
                          live);
      if (c > 0) distinct &= copy.latents[c] != copy.latents[0];
    }
    check(equal && distinct &&
            copy.logLikelihoodDraws.load() ==
              static_cast<int>(HookData::numChains),
          "draw latents: each chain's draw carries the latents the sampler "
          "reports for that chain");
  }
  {
    // an observer naming train alone gets neither the log-likelihood, which
    // then has no scratch to be computed into, nor the latents
    HookSampler fixture(data, ResponseFamily::probit, 2);
    Results none;
    LatentCopy copy;
    fixture.sampler->run(0, 1, none, {}, SweepHook(),
                         DrawHook{&latentCopyDraw, &copy, drawTrain});
    int chains = static_cast<int>(HookData::numChains);
    check(copy.trainDraws.load() == chains &&
            copy.logLikelihoodDraws.load() == 0 &&
            copy.nullDraws.load() == chains,
          "draw channels: an observer gets the channels it names and no "
          "other");
  }
  {
    HookSampler fixture(data, ResponseFamily::gaussian, 2);
    Results none;
    LatentCopy copy;
    fixture.sampler->run(0, 1, none, {}, SweepHook(),
                         DrawHook{&latentCopyDraw, &copy});
    check(copy.nullDraws.load() == static_cast<int>(HookData::numChains),
          "draw latents: null where the family augments none");
  }
  printf("ok: a draw carries its chain's latents\n");
}

namespace {

/// Two-chain samplers of unequal chains and forests, with a saved-tree store
/// that is partly filled, so that a call which reads or writes the wrong chain,
/// forest, slot or tree answers with another value.
struct TwoChains {
  static constexpr std::size_t n = 120, p = 2, numChains = 2;

  std::vector<double> x, xPooled, y, binary, weights, basis;
  std::vector<double> edgeWeights, edgeOffset;
  std::vector<int> counts;
  std::vector<double> trials;
  std::vector<ext_rng*> rngs;

  TwoChains() {
    for (std::size_t i = 0; i < n * p; ++i) x.push_back(runif01());
    xPooled = x;
    counts.assign(3 * n, 0);
    trials.assign(n, 1);
    edgeOffset.assign(n, pgdensity::kRejectionAbsPsi);
    for (std::size_t i = 0; i < n; ++i) {
      // 70 levels, so the column pools its masks
      xPooled[n + i] = static_cast<double>(i % 70);
      y.push_back(2.0 * x[i] - x[n + i] + 0.3 * (runif01() - 0.5));
      binary.push_back(y[i] > 0.0 ? 1.0 : 0.0);
      weights.push_back(1.0 + static_cast<double>(i % 3));
      edgeWeights.push_back(25.0 + static_cast<double>(i % 3));
      basis.push_back(1.0);
      basis.push_back(x[i] > 0.5 ? 1.0 : 0.0);
      counts[(i % 3) * n + i] = 1;
    }
  }
  ~TwoChains() {
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }

  /// numChains generators of their own, seeded from \p seed.
  ext_rng* const* seeded(std::uint32_t seed) {
    for (std::size_t c = 0; c < numChains; ++c) {
      rngs.push_back(
        ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr));
      ext_rng_setSeed(rngs.back(), seed + static_cast<std::uint32_t>(c));
    }
    return rngs.data() + rngs.size() - numChains;
  }

  static SamplerOptions options(std::size_t numTrees) {
    SamplerOptions options;
    options.numTrees = numTrees;
    options.numChains = numChains;
    options.keepTrees = true;
    options.numSamplesToStore = 3;
    return options;
  }

  template <typename L = ConstantGaussianLeaf>
  std::unique_ptr<Sampler<L>> single(const std::vector<double>& predictors,
                                     const std::vector<double>& response,
                                     ResponseFamily family,
                                     const SamplerOptions& options,
                                     std::uint32_t seed,
                                     const double* weights = nullptr,
                                     const double* offset = nullptr) {
    return std::make_unique<Sampler<L>>(
      predictors.data(), response.data(), n, p, weights, offset, family, 1.0,
      3.0, 0.37804942330213542, options, seeded(seed));
  }

  /// Two forests of 6 and 4 trees whose amplitudes are 1 and 2 wide.
  std::unique_ptr<ConstantLeafSampler> amplitude(std::uint32_t seed) {
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 6;
    spec.forests[1].forest.numTrees = 4;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = basis.data();
    spec.forests[1].numBasisColumns = 2;
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
      0.37804942330213542, options(6), spec, seeded(seed));
  }

  std::unique_ptr<ConstantLeafSampler> multinomial(std::uint32_t seed) {
    MultinomialSpec spec;
    spec.numCategories = 3;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 5;
    return std::make_unique<ConstantLeafSampler>(
      x.data(), n, p, options(5), spec, seeded(seed));
  }

  /// Logistic, not yet run, its rows at shapes that take the rejection draws
  /// past a log-odds, and near that log-odds: each chain's fit puts other rows
  /// past it.
  std::unique_ptr<ConstantLeafSampler> edgeLogistic(std::uint32_t seed) {
    return single(
      x,
      binary,
      ResponseFamily::logistic,
      options(6),
      seed,
      edgeWeights.data(),
      edgeOffset.data()
    );
  }
};

/// Whether \p read, handed a chain number, answers for that chain as
/// \p expected does and answers otherwise for the other one.
template <typename Read, typename Expected>
bool answersPerChain(Read read, Expected expected) {
  return read(0) == expected(0) && read(1) == expected(1) && read(0) != read(1);
}

/// Records sweeps, one at a time, until \p ready answers yes, so that a read
/// which could not tell the chains apart is not asked. Returns whether it did
/// within a number that chance does not reach.
template <typename L, typename Ready>
bool recordUntil(Sampler<L>& sampler, Ready ready) {
  Results none;
  for (std::size_t sweep = 0; sweep < 1000 && !ready(); ++sweep)
    sampler.run(0, 1, none);
  return ready();
}

/// After a recorded sweep the newest saved draw is the live trees: each saved
/// tree, its slopes and its masks are those the live tree flattens to, at every
/// chain, forest and tree.
template <typename L>
void checkSavedMatchLive(Sampler<L>& sampler, const char* label) {
  const std::size_t slot =
    sampler.savedSlotForDraw(sampler.filledSavedDraws() - 1);
  bool nodesMatch = true, channelsMatch = true;
  std::vector<std::vector<FlatNode>> seen;
  for (std::size_t c = 0; c < sampler.numChains(); ++c)
    for (std::size_t f = 0; f < sampler.numForests(); ++f)
      for (std::size_t t = 0; t < sampler.numTreesInForest(f); ++t) {
        std::vector<FlatNode> nodes;
        std::vector<std::uint32_t> counts;
        std::vector<double> slopes;
        std::vector<std::uint64_t> masks;
        sampler.flattenTree(c, t, nodes, counts, &slopes, &masks, f);
        nodesMatch &=
          sameFlatTrees({nodes}, {sampler.savedTree(c, slot, t, f)});
        if (!slopes.empty())
          channelsMatch &=
            sameBits(slopes, sampler.savedTreeSlopes(c, slot, t, f));
        if (!masks.empty())
          channelsMatch &= masks == sampler.savedTreeMasks(c, slot, t, f);
        seen.push_back(nodes);
      }
  bool differ = false;
  for (std::size_t i = 1; i < seen.size(); ++i)
    differ |= !sameFlatTrees({seen[0]}, {seen[i]});
  check(nodesMatch && channelsMatch && differ, label);
}

}  // namespace

/// Every read that takes a chain, a forest, a slot or a tree answers for the
/// one named.
static void testReadsAnswerForTheNamed() {
  std::uint64_t savedRngState = rngState;
  rngState = 0xd1b54a32d192ed03ull;
  TwoChains data;
  const std::size_t n = TwoChains::n;
  Results none;

  auto sampler = data.single(data.x, data.y, ResponseFamily::gaussian,
                             TwoChains::options(8), 51001u);
  sampler->run(10, 2, none);
  check(answersPerChain(
          [&](std::size_t c) { return sampler->sigma(c); },
          [&](std::size_t c) { return sampler->chain(c).sigma(); }),
        "named reads: sigma is the named chain's");
  check(answersPerChain(
          [&](std::size_t c) { return sampler->sumOfSquaredResiduals(c); },
          [&](std::size_t c) {
            return sampler->chain(c).sumOfSquaredResiduals();
          }),
        "named reads: the sum of squared residuals is the named chain's");
  checkSavedMatchLive(*sampler, "named reads: a gaussian sampler's saved trees "
                                "are the live ones at every chain and tree");

  auto amplitude = data.amplitude(51004u);
  amplitude->run(10, 2, none);
  auto splitCounts = [&](std::size_t c, std::size_t f) {
    std::vector<std::uint32_t> out(TwoChains::p);
    amplitude->forestVariableCounts(c, f, out.data());
    return out;
  };
  check(recordUntil(*amplitude,
                    [&] {
                      return splitCounts(0, 0) != splitCounts(1, 0) &&
                             splitCounts(0, 1) != splitCounts(1, 1);
                    }),
        "named reads: the chains' split counts differ in both forests");
  checkSavedMatchLive(*amplitude, "named reads: two forests' saved trees are "
                                  "the live ones at every chain and forest");
  bool perChain = true, perForest = true;
  for (std::size_t f = 0; f < 2; ++f) {
    auto fits = [&](std::size_t c) {
      std::vector<double> out(n);
      amplitude->forestTotalFits(c, f, out.data());
      return out;
    };
    perChain &= answersPerChain(fits, [&](std::size_t c) {
      std::vector<double> out(n);
      amplitude->chain(c).forestTotalFits(f, out.data());
      return out;
    });
    perChain &= answersPerChain(
      [&](std::size_t c) { return splitCounts(c, f); },
      [&](std::size_t c) {
        std::vector<std::uint32_t> out(TwoChains::p);
        amplitude->chain(c).forestVariableCounts(f, out.data());
        return out;
      });
  }
  for (std::size_t c = 0; c < 2; ++c)
    perForest &= amplitude->forestCalibration(c, 0).mapSd ==
                   amplitude->chain(c).forestCalibration(0).mapSd &&
                 amplitude->forestCalibration(c, 1).mapSd ==
                   amplitude->chain(c).forestCalibration(1).mapSd;
  perForest &= amplitude->forestCalibration(0, 0).mapSd !=
               amplitude->forestCalibration(0, 1).mapSd;
  check(perChain, "named reads: a forest's fits and split counts are the named "
                  "chain's");
  check(perForest, "named reads: a calibration is the named forest's");
  check(amplitude->numForestAmplitudes(0) == 1 &&
          amplitude->numForestAmplitudes(1) == 2 &&
          amplitude->numTreesInForest(0) == 6 &&
          amplitude->numTreesInForest(1) == 4,
        "named reads: the amplitude widths and tree counts are the forest's");

  const std::size_t leafCovariate = 0;
  const ColumnKind kinds[] = {ColumnKind::numeric, ColumnKind::categorical};
  SamplerOptions linearOptions = TwoChains::options(4);
  linearOptions.leafCovariateColumns = &leafCovariate;
  linearOptions.numLeafCovariates = 1;
  linearOptions.predictors.columnTypes = kinds;
  // a level's parity moves the response, so the trees split on the levels
  std::vector<double> byLevel(data.y);
  for (std::size_t i = 0; i < n; ++i) byLevel[i] += i % 2 == 0 ? 2.0 : -2.0;
  auto linear = data.single<LinearGaussianLeaf>(
    data.xPooled, byLevel, ResponseFamily::gaussian, linearOptions, 51011u);
  linear->run(40, 2, none);
  auto pooledMasks = [&](std::size_t c) {
    const std::size_t slot =
      linear->savedSlotForDraw(linear->filledSavedDraws() - 1);
    std::size_t numWords = 0;
    for (std::size_t t = 0; t < 4; ++t)
      numWords += linear->savedTreeMasks(c, slot, t, 0).size();
    return numWords;
  };
  check(recordUntil(*linear,
                    [&] { return pooledMasks(0) > 0 && pooledMasks(1) > 0; }),
        "named reads: the linear fixture saves pooled masks in both chains");
  checkSavedMatchLive(*linear, "named reads: saved slopes and masks are the "
                               "live ones at every chain and tree");

  auto logistic = data.edgeLogistic(51030u);
  logistic->run(0, 6, none);
  check(logistic->latents(0) != logistic->latents(1) &&
          logistic->latents(1) == logistic->chain(1).latents(),
        "named reads: the latents are the named chain's");
  rngState = savedRngState;
  printf("ok: a read answers for the chain, forest, slot and tree named\n");
}

/// A sampler-wide setting reaches both chains, and the sampler-wide values are
/// read back as they were given.
static void testInstallsReachBothChains() {
  std::uint64_t savedRngState = rngState;
  rngState = 0xd1b54a32d192ed03ull;
  TwoChains data;
  const std::size_t n = TwoChains::n;
  Results none;
  auto onBoth = [](auto& sampler, auto holds) {
    return holds(sampler.chain(0)) && holds(sampler.chain(1));
  };

  auto sampler = data.single(data.x, data.y, ResponseFamily::gaussian,
                             TwoChains::options(8), 51101u);
  sampler->run(5, 1, none);

  sampler->setWeights(data.weights.data());
  bool held = sampler->weights() == data.weights.data() &&
              onBoth(*sampler, [&](const Chain<ConstantGaussianLeaf>& chain) {
                const double* working = TestPeer::workingWeights(chain);
                return working != nullptr &&
                       std::equal(working, working + n, data.weights.begin());
              });
  sampler->setWeights(nullptr);
  check(held && sampler->weights() == nullptr &&
          onBoth(*sampler, [](const Chain<ConstantGaussianLeaf>& chain) {
            return TestPeer::workingWeights(chain) == nullptr;
          }),
        "installs: weights reach both chains and are read back, null once "
        "cleared");

  // chain 0 comes to hold an offset of its own, which the sampler-wide read
  // never reports
  std::vector<double> own(n, 0.25);
  sampler->setOffset(data.edgeOffset.data(), false);
  auto write = [&](ChainView& chain, std::size_t c, std::size_t, bool) {
    if (c == 0) chain.setOffsetHoldingScale(own.data());
    return false;
  };
  sampler->run(1, 0, none, {}, sweepHookOf(write));
  check(sampler->chainsHoldOwnOffsets() &&
          sampler->offset() == data.edgeOffset.data(),
        "installs: the offset read is the sampler-wide one");
  sampler->setOffset(nullptr, false);
  check(!sampler->chainsHoldOwnOffsets() && sampler->offset() == nullptr,
        "installs: and null once the offset is removed");

  sampler->setSigma(2.5);
  checkNear(sampler->sigma(0), 2.5, 1.0e-12, "installs: chain 0 holds sigma");
  checkNear(sampler->sigma(1), 2.5, 1.0e-12, "installs: chain 1 holds sigma");

  ModelParameters fixed;
  fixed.sigmaIsFixed = true;
  fixed.sigmaEstimate = 1.7;
  fixed.power = 3.0;
  sampler->setResidualPrior(fixed);
  checkNear(sampler->sigma(0), 1.7, 1.0e-12,
            "installs: chain 0 holds the residual prior's sigma");
  checkNear(sampler->sigma(1), 1.7, 1.0e-12,
            "installs: chain 1 holds the residual prior's sigma");
  check(onBoth(*sampler, [](Chain<ConstantGaussianLeaf>& chain) {
          return TestPeer::forestTreePrior(chain, 0).power == 2.0;
        }),
        "installs: the residual prior writes no tree prior");

  bool toggled = true;
  for (bool value : {false, true}) {
    sampler->setRescaleTrees(value);
    toggled &= onBoth(*sampler, [&](Chain<ConstantGaussianLeaf>& chain) {
      return TestPeer::rescaleTrees(chain) == value;
    });
  }
  check(toggled, "installs: the rescaling step is turned off and on in both "
                 "chains");

  auto printed = [&]() {
    std::string text;
    beginPrintCapture(text);
    sampler->run(0, 1, none);
    endPrintCapture();
    return text;
  };
  bool quiet = printed().empty();
  sampler->setVerbose(true, 1);
  bool loud = !printed().empty();
  sampler->setVerbose(false, 100);
  check(quiet && loud && printed().empty(),
        "installs: progress is printed exactly while verbose");

  // a leaf with no covariate has no standardization to derive again
  SamplerStateData before, after;
  sampler->getState(before);
  std::vector<std::uint8_t> kept = sampler->rederiveStandardization();
  sampler->getState(after);
  check(kept.empty() && samplerStatesAgree(before, after),
        "installs: constant leaves have no standardization, and nothing moves");

  // widened, some decisions of either chain are close calls, which a fit's never
  // are; split, no row takes the rejection draws the rule gives some of them
  auto rule = data.edgeLogistic(51130u), widened = data.edgeLogistic(51130u),
       split = data.edgeLogistic(51130u);
  widened->setLatentTestWidening(0.05);
  split->setLatentMethod(LatentMethod::split);
  for (auto* logistic : {rule.get(), widened.get(), split.get()})
    logistic->run(0, 6, none);
  check(rule->closeCalls() == 0 && widened->chain(0).closeCalls() > 0 &&
          widened->chain(1).closeCalls() > 0 &&
          widened->closeCalls() == widened->chain(0).closeCalls() +
                                     widened->chain(1).closeCalls(),
        "installs: both chains' latent decisions widen, their close calls "
        "added up");
  bool bothSplit = true;
  for (std::size_t c = 0; c < 2; ++c)
    bothSplit &= !std::equal(rule->latents(c), rule->latents(c) + n,
                             split->latents(c));
  check(bothSplit, "installs: both chains draw their latents by the split");
  rngState = savedRngState;
  printf("ok: an install reaches both chains\n");
}

/// What a sampler reports of its data and its units, by coupling: a gaussian
/// sampler's transform and no map, a multinomial one's neither, an amplitude
/// one's transform and its map's anchor and unit.
static void testDerivedRecordsByCoupling() {
  std::uint64_t savedRngState = rngState;
  rngState = 0xd1b54a32d192ed03ull;
  TwoChains data;
  auto gaussian = data.single(data.x, data.y, ResponseFamily::gaussian,
                              TwoChains::options(8), 51201u);
  auto multinomial = data.multinomial(51203u);
  auto amplitude = data.amplitude(51205u);

  DerivedRecords plain, rangeOnly, softmax, mapped;
  rangeOnly.withGrids = false;
  gaussian->derivedRecords(plain);
  gaussian->derivedRecords(rangeOnly);
  multinomial->derivedRecords(softmax);
  amplitude->derivedRecords(mapped);

  double lo, hi;
  gaussian->getAnchor(lo, hi);
  auto carriesRange = [&](const DerivedRecords& records) {
    return records.hasRange && records.rangeMin == lo && records.rangeMax == hi;
  };
  check(carriesRange(plain) && plain.cutPoints == gaussian->data().cutPoints &&
          plain.cutMass == gaussian->data().cutMass &&
          std::isnan(plain.forestAnchor) && std::isnan(plain.forestUnit),
        "derived records: a gaussian sampler's grid and transform, and no map");
  check(carriesRange(rangeOnly) && rangeOnly.cutPoints.empty() &&
          rangeOnly.cutMass.empty(),
        "derived records: read without the grids, the transform alone");
  check(softmax.cutPoints == multinomial->data().cutPoints &&
          !softmax.hasRange && std::isnan(softmax.forestAnchor),
        "derived records: a multinomial sampler has no transform and no map");
  ForestCalibration calibration = amplitude->forestCalibration(0, 0);
  check(mapped.hasRange && std::isfinite(mapped.forestAnchor) &&
          mapped.forestAnchor == calibration.mapAnchor &&
          mapped.forestUnit == calibration.mapUnit,
        "derived records: an amplitude sampler's map anchor and unit");
  rngState = savedRngState;
  printf("ok: derived records by coupling\n");
}

/// New values for a leaf covariate must gather to finite numbers under the
/// standardization the update leaves in force: the one held, or the one a
/// re-derivation takes.
static void testLeafCovariateRefusal() {
  std::uint64_t savedRngState = rngState;
  rngState = 0xd1b54a32d192ed03ull;
  TwoChains data;
  const std::size_t n = TwoChains::n, p = TwoChains::p, leafCovariate = 0;
  SamplerOptions options = TwoChains::options(4);
  options.leafCovariateColumns = &leafCovariate;
  options.numLeafCovariates = 1;
  auto sampler = data.single<LinearGaussianLeaf>(
    data.x, data.y, ResponseFamily::gaussian, options, 51301u);

  auto reasonOf = [](auto&& call) {
    std::optional<LeafStandardizationError> refusal;
    try {
      call();
    } catch (const LeafStandardizationError& error) {
      refusal = error;
    }
    return refusal;
  };
  using Reason = LeafStandardizationError::Reason;

  std::vector<double> column(data.x.begin(), data.x.begin() + n);
  sampler->refuseLeafCovariateColumn(column.data(), leafCovariate);
  column[7] = INFINITY;
  sampler->refuseLeafCovariateColumn(column.data(), 1);
  auto infinite = reasonOf([&] {
    sampler->refuseLeafCovariateColumn(column.data(), leafCovariate);
  });
  check(infinite && infinite->reason == Reason::infinite &&
          infinite->row == 7 && infinite->column == leafCovariate,
        "leaf covariate: an infinite value is refused on its column alone");

  // times 1e308 the values overflow under the scale in force and not under
  // the one read from them
  std::vector<double> far(data.x);
  for (std::size_t i = 0; i < n; ++i) far[i] *= 1.0e308;
  PredictorSource source = densePredictorSource(far.data(), n, p);
  std::vector<xint_t> held = storageDigest(sampler->data());
  auto overflow =
    reasonOf([&] { (void) sampler->setPredictor(source, true, true); });
  check(overflow && overflow->reason == Reason::overflow &&
          storageDigest(sampler->data()) == held,
        "leaf covariate: refused under the scale held, nothing moved");
  StandardizationUpdate rederive;
  rederive.rederive = true;
  check(sampler->setPredictor(source, true, true, SplitPlacement::byPosition,
                              rederive) == PredictorUpdateResult::accepted,
        "leaf covariate: taken where the caller derives the scale again");
  rngState = savedRngState;
  printf("ok: a leaf covariate's new values are held to its scale\n");
}

/// The shorter spellings of a predictor change leave the splits at their cut
/// positions, as the full one told to does and one told to place them by value
/// does not.
static void testShortSpellingsPlaceByPosition() {
  std::uint64_t savedRngState = rngState;
  rngState = 0xd1b54a32d192ed03ull;
  TwoChains data;
  const std::size_t n = TwoChains::n, p = TwoChains::p;
  // column 0 doubled, and with it the range its cuts are spaced over, so a
  // position and a value name different cuts
  std::vector<double> stretched(data.x);
  for (std::size_t i = 0; i < n; ++i) stretched[i] *= 2.0;
  const PredictorSource whole = densePredictorSource(stretched.data(), n, p),
                        first = densePredictorSource(stretched.data(), n, 1);
  const std::size_t column = 0;
  std::vector<double> cuts = {0.05, 0.1, 0.2, 0.6};
  const double* newCuts[] = {cuts.data()};
  const std::uint32_t numCuts[] = {4};
  const StandardizationUpdate held;

  using Change = std::function<void(SamplerBase&)>;
  std::size_t numSweeps = 0;
  auto stateAfter = [&](const Change& change) {
    auto sampler = data.single(data.x, data.y, ResponseFamily::gaussian,
                               TwoChains::options(8), 51401u);
    Results none;
    sampler->run(numSweeps, 1, none);
    change(*sampler);
    SamplerStateData state;
    sampler->getState(state);
    return state;
  };
  // on the first trees, 20 sweeps apart, that the two placements tell apart
  auto checkShort = [&](const Change& shorter,
                        const std::function<void(SamplerBase&, SplitPlacement)>&
                          full,
                        const char* label) {
    auto placed = [&](SplitPlacement placement) {
      return stateAfter(
        [&](SamplerBase& sampler) { full(sampler, placement); });
    };
    for (numSweeps = 20; numSweeps <= 500; numSweeps += 20) {
      SamplerStateData position = placed(SplitPlacement::byPosition);
      if (samplerStatesAgree(position, placed(SplitPlacement::byValue)))
        continue;
      check(samplerStatesAgree(stateAfter(shorter), position), label);
      return;
    }
    check(false, "short spellings: a split its position and its value place "
                 "apart");
  };

  auto setWhole = [&](SamplerBase& s, SplitPlacement placement) {
    (void) s.setPredictor(whole, true, true, placement, held);
  };
  auto setColumn = [&](SamplerBase& s, SplitPlacement placement) {
    (void) s.updatePredictor(first, &column, 1, true, true, placement, held);
  };
  checkShort([&](SamplerBase& s) { (void) s.setPredictor(whole, true, true); },
             setWhole, "short spellings: setPredictor of a view");
  checkShort(
    [&](SamplerBase& s) {
      (void) s.setPredictor(stretched.data(), true, true);
    },
    setWhole, "short spellings: setPredictor of a matrix");
  checkShort(
    [&](SamplerBase& s) {
      (void) s.updatePredictor(first, &column, 1, true, true);
    },
    setColumn, "short spellings: updatePredictor of a view");
  checkShort(
    [&](SamplerBase& s) {
      (void) s.updatePredictor(stretched.data(), &column, 1, true, true);
    },
    setColumn, "short spellings: updatePredictor of a column");
  checkShort(
    [&](SamplerBase& s) {
      s.setCutPoints(newCuts, numCuts, &column, 1, data.x.data());
    },
    [&](SamplerBase& s, SplitPlacement placement) {
      s.setCutPoints(newCuts, numCuts, &column, 1, data.x.data(), placement);
    },
    "short spellings: setCutPoints");
  rngState = savedRngState;
  printf("ok: the short spellings place splits by position\n");
}

/// A change of one column, forced or accepted, and a new grid for one, places
/// the rows of the trees that split on it, mean and variance, and of no other:
/// the rest keep their nodes' rows and their fits, and the totals are the sum
/// of the fits. A tree placed again has new marks on its nodes, so one with its
/// marks was left alone. Under a linear leaf that reads the column every tree
/// is given new fits, and still no other tree's rows are placed.
static void testColumnChangeLeavesOtherTrees() {
  std::uint64_t savedRngState = rngState;
  rngState = 0x8f1bbcdc6ed9eba1ull;
  TwoChains data;
  const std::size_t n = TwoChains::n, p = TwoChains::p;
  std::size_t numLeft = 0, numFitsAlone = 0, numAccepted = 0;
  std::size_t numSummedAnew = 0, numPatched = 0;

  auto usesColumn = [&](const Tree& tree, std::size_t column) {
    std::vector<std::uint32_t> uses(p, 0);
    tree.countVariableUses(uses.data());
    return uses[column] != 0;
  };
  struct TreeRead {
    bool splits;
    std::vector<std::uint64_t> marks;
  };
  auto readTree = [&](const Tree& tree, bool splits) {
    TreeRead read{splits, {}};
    for (const Node& node : tree.nodes) read.marks.push_back(node.rowsMark);
    return read;
  };

  auto checkLeaf = [&](auto leafKind, bool leafReads, SamplerOptions options,
                       const char* label) {
    using L = typename decltype(leafKind)::type;
    options.numChains = 1;
    for (std::size_t column = 0; column < p; ++column) {
      const double cuts[] = {0.13, 0.31, 0.52, 0.77};
      const double* const newCuts[] = {cuts};
      const std::uint32_t numCuts[] = {4};
      std::vector<double> values(n), near(n);
      for (std::size_t i = 0; i < n; ++i) {
        values[i] = 0.8 * data.x[column * n + i] + 0.2 * runif01();
        near[i] = data.x[column * n + i] + 0.004 * (runif01() - 0.5);
      }
      struct Change {
        bool forced;
        std::function<bool(Sampler<L>&)> make;  // whether it is taken
      };
      const auto update = [&](const std::vector<double>& to, bool force,
                              bool updateCutPoints) {
        return Change{force, [&column, &to, force, updateCutPoints](
                               Sampler<L>& s) {
          return s.updatePredictor(to.data(), &column, 1, force,
                                   updateCutPoints) ==
            PredictorUpdateResult::accepted;
        }};
      };
      const Change changes[] = {
        update(near, false, false), update(values, true, false),
        update(values, true, true), {true, [&](Sampler<L>& s) {
          s.setCutPoints(newCuts, numCuts, &column, 1, data.x.data());
          return true;
        }}};
      for (const Change& change : changes) {
        auto sampler = data.single<L>(data.x, data.y, ResponseFamily::gaussian,
                                      options, 77003u);
        const Chain<L>& chain = sampler->chain(0);
        Results none;
        sampler->run(30, 0, none);

        const bool readsAll = leafReads && column == 0;
        std::vector<TreeRead> before;
        std::size_t numReached = 0;
        for (std::size_t t = 0; t < options.numTrees; ++t) {
          before.push_back(
            readTree(chain.tree(t), usesColumn(chain.tree(t), column)));
          numReached += readsAll || before.back().splits;
        }
        for (std::size_t j = 0; j < options.numVarianceTrees; ++j)
          before.push_back(readTree(chain.varianceTree(j),
                                    usesColumn(chain.varianceTree(j), column)));
        const std::vector<double> fitsBefore = TestPeer::treeFits(chain);

        const bool isTaken = change.make(*sampler);
        check(isTaken || !change.forced, label);
        if (!isTaken) continue;

        const std::vector<double> fits = TestPeer::treeFits(chain);
        for (std::size_t t = 0; t < before.size(); ++t) {
          const Tree& tree = t < options.numTrees
            ? chain.tree(t) : chain.varianceTree(t - options.numTrees);
          check((readTree(tree, false).marks == before[t].marks) ==
                  !before[t].splits, label);
          if (before[t].splits || t >= options.numTrees) continue;
          ++(readsAll ? numFitsAlone : numLeft);
          check(readsAll ||
                  std::equal(fits.begin() + static_cast<long>(t * n),
                             fits.begin() + static_cast<long>((t + 1) * n),
                             fitsBefore.begin() + static_cast<long>(t * n)),
                label);
        }
        check(TestPeer::treesRouteTheirRows(chain), label);
        const std::vector<double>& totals =
          TestPeer::totalFitsInForest(chain, 0);
        double worst = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
          double sum = 0.0;
          for (std::size_t t = 0; t < options.numTrees; ++t)
            sum += fits[t * n + i];
          worst = std::max(worst, std::fabs(sum - totals[i]));
        }
        check(worst < 1.0e-12, label);
        ++(!change.forced                       ? numAccepted
             : 2 * numReached >= options.numTrees ? numSummedAnew
                                                  : numPatched);
      }
    }
  };

  SamplerOptions constant = TwoChains::options(20);
  constant.numVarianceTrees = 6;
  checkLeaf(std::type_identity<ConstantGaussianLeaf>{}, false, constant,
            "column change: constant leaves and a variance forest");
  const std::size_t leafCovariate = 0;
  SamplerOptions covariates = TwoChains::options(20);
  covariates.leafCovariateColumns = &leafCovariate;
  covariates.numLeafCovariates = 1;
  checkLeaf(std::type_identity<LinearGaussianLeaf>{}, true, covariates,
            "column change: linear leaves");
  check(numLeft > 0 && numFitsAlone > 0 && numAccepted > 0 &&
          numSummedAnew > 0 && numPatched > 0,
        "column change: trees are left alone or given new fits alone, changes "
        "are accepted as well as forced, and the totals both summed anew and "
        "patched");
  rngState = savedRngState;
  printf("ok: a change of a column leaves the rows of the trees that do not "
         "split on it (%zu left, %zu given new fits, %zu changes accepted, "
         "%zu totals patched, %zu summed anew)\n",
         numLeft, numFitsAlone, numAccepted, numPatched, numSummedAnew);
}

// The prior is told once a sweep which columns can split at a root. A twin whose
// interaction constraint forbids two columns that can never split anyway draws
// from the same prior but is never told, so it asks the trees each time. After
// every setter that opens or closes a column both draw the same, so the first
// was told of the columns as the setter left them. A generator of its own for
// each sampler.
static void testOpenColumnsFollowSetters() {
  const std::size_t n = 150, p = 7;
  const ColumnKind kinds[p] = {ColumnKind::numeric,     ColumnKind::numeric,
                               ColumnKind::numeric,     ColumnKind::categorical,
                               ColumnKind::categorical, ColumnKind::numeric,
                               ColumnKind::numeric};
  const std::uint32_t categoryCounts[p] = {0, 0, 0, 3, 1, 0, 0};
  ext_rng* dataRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(dataRng, 31u);
  std::vector<double> x(n * p, 0.0), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = ext_rng_simulateContinuousUniform(dataRng);
    x[i + n] = ext_rng_simulateContinuousUniform(dataRng);
    x[i + 2 * n] = static_cast<double>(i % 4);
    x[i + 3 * n] = static_cast<double>((i / 4) % 3);
    y[i] = 2.0 * x[i] + (x[i + 3 * n] == 1.0 ? 1.0 : 0.0) +
      0.3 * ext_rng_simulateStandardNormal(dataRng);
  }
  ext_rng_destroy(dataRng);
  std::vector<double> narrow(x), firstMissing(x), replaced(x);
  for (std::size_t i = 0; i < n; ++i) {
    narrow[i + n] = 0.5;
    if (i % 5 == 0) firstMissing[i + 4 * n] = std::nan("");
    replaced[i] = 0.25;
  }

  const std::size_t neverSplit[] = {5, 6};
  const double oneCut[] = {0.5};
  const double* const cuts[] = {oneCut};
  const std::uint32_t numCuts[] = {1};
  const std::size_t cutColumn[] = {0};
  using S = Sampler<ConstantGaussianLeaf>;
  ext_rng* rngs[3];
  std::unique_ptr<S> samplers[3];  // told, never told, a donor
  for (int k = 0; k < 3; ++k) {
    rngs[k] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[k], k < 2 ? 977u : 978u);
    SamplerOptions options;
    options.numTrees = 20;
    options.numVarianceTrees = 5;
    options.predictors.columnTypes = kinds;
    options.predictors.categoryCounts = categoryCounts;
    if (k == 1) {
      options.interactionForbiddenPairs = neverSplit;
      options.interactionNumForbiddenPairs = 1;
    }
    samplers[k] = std::make_unique<S>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0,
      3.0, 0.1, options, &rngs[k]);
  }
  SamplerStateData atStart, donor;
  Results none;
  samplers[0]->run(20, 0, none);
  samplers[1]->run(20, 0, none);
  samplers[0]->getState(atStart);
  samplers[2]->setCutPoints(cuts, numCuts, cutColumn, 1, x.data());
  samplers[2]->run(20, 0, none);
  samplers[2]->getState(donor);

  struct Setter {
    const char* name;
    std::function<bool(S&)> call;
    /// Whether it moves the cuts or categories, not the trees alone.
    bool movesColumns = true;
  };
  const Setter setters[] = {
    {"cut points", [&](S& s) {
       s.setCutPoints(cuts, numCuts, cutColumn, 1, x.data());
       return true; }},
    {"a restored state", [&](S& s) { return s.setState(atStart, x.data()); },
     false},
    {"a column made constant", [&](S& s) {
       return s.setPredictor(narrow.data(), true, true) !=
         PredictorUpdateResult::rolledBack; }},
    {"a column given its values back", [&](S& s) {
       return s.setPredictor(x.data(), true, true) !=
         PredictorUpdateResult::rolledBack; }},
    {"a factor's first missing values", [&](S& s) {
       return s.setPredictor(firstMissing.data(), true, false) !=
         PredictorUpdateResult::rolledBack; }},
    {"a warm start", [&](S& s) {
       return s.installForests(donor, {{0, -1}}, x.data()) ==
         WarmStartResult::ok; }, false},
    {"new data", [&](S& s) {
       return s.setData(replaced.data(), y.data(), n, nullptr, nullptr, nullptr,
                        0); }},
    {"the first data", [&](S& s) {
       return s.setData(x.data(), y.data(), n, nullptr, nullptr, nullptr, 0); }},
  };
  auto cutsAndCategories = [](const S& s) {
    return std::make_tuple(s.data().numCuts, s.data().categoryCounts,
                           s.data().hasMissing);
  };
  auto draws = [&](S& s) {
    std::vector<double> fits(2 * n * 6);
    Results results;
    results.trainingFits = fits.data();
    results.varianceFits = fits.data() + n * 6;
    s.run(4, 6, results);
    return fits;
  };
  check(draws(*samplers[0]) == draws(*samplers[1]),
        "open columns: the twins draw alike before any setter");
  for (const Setter& setter : setters) {
    const auto before = cutsAndCategories(*samplers[0]);
    const std::string name = setter.name;
    check(setter.call(*samplers[0]) && setter.call(*samplers[1]),
          ("open columns: " + name + " is taken").c_str());
    check((before != cutsAndCategories(*samplers[0])) == setter.movesColumns,
          ("open columns: " + name + " moves the columns, or the trees alone").c_str());
    check(draws(*samplers[0]) == draws(*samplers[1]),
          ("open columns: after " + name +
           " the draws are those of a sampler that asks each tree").c_str());
  }
  for (int k = 0; k < 3; ++k) {
    samplers[k].reset();
    ext_rng_destroy(rngs[k]);
  }
  printf("ok: the columns that can split, after every setter that moves them\n");
}

void runSamplerTests(ext_rng* rng) {
  testCreationsReadSparsePredictors();
  testCreationsInstallTheMask();
  testFactoriesRefuseAlike();
  testSinglePrecisionOverStore();
  testFitsWithoutOffset();
  testBCFTauModeratorRestriction(rng);
  testPrintTreesForest();
  testBCFTwoForest(rng);
  testBCFResponseSwap();
  testBCFInteractionLifetime();
  testBCFFixedGlue(rng);
  testBCFGrowForestFromRoot();
  testAmplitudePerForestReplay();
  testAmplitudeTestFits();
  testTestOffsetOnePass();
  testPredictCurrent();
  testTotalsAfterPriorDraw();
  testBCFZeroMultiplierSnap();
  testBCFCombinerSeam();
  testCombinedFitsAssociation();
  testForestBasisOrdering();
  testGeneralAmplitudeConditional();
  testAmplitudeOffsetIndexing();
  testAmplitudeCacheDrift();
  testAmplitudeCacheRestore();
  testAmplitudeKeepTreesThinnedSlot();
  testForestWeights();
  testMultinomial(rng);
  testMultinomialMargins();
  testMultinomialCombinerSeam();
  testMultinomialGrowForestFromRoot();
  testMultinomialCountGrowForestFromRoot();
  testMultinomialSetCounts();
  testMultinomialSetData();
  testMultinomialCategoryOffset();
  testActiveRowsMultinomialKernel();
  testZeroTrialsMultinomialKernel();
  testViewSamplerMatchesFull();
  testEndToEndGaussian(rng);
  testEndToEndGaussianFp32(rng);
  testGatherTailShapes(rng);
  testFusedSuffstatMatchesStock(rng);
  for (bool weighted : {false, true}) {
    checkRunsOfOneSweep<double>(rng, weighted);
    checkRunsOfOneSweep<float>(rng, weighted);
    checkRunsOfOneSweep<float>(rng, weighted, true);
  }
  checkSharedWeights<double>(rng);
  checkSharedWeights<float>(rng);
  testRunCancellation(rng);
  testDrawCallbackFiring();
  testDrawCallbackStride();
  testDrawCallbackStop();
  testStoppedRunKeepsEarlierDraws();
  testDrawHookThrowUnwindsRun();
  testDrawCallbackNeutrality();
  testDrawCallbackVarcountForests();
  testDrawCallbackBCFNullChannels();
  testDrawCallbackCarriesEveryChannel();
  testSweepHookMatchesOneSweepRuns();
  testSweepHookStopAndThrow();
  testSweepHookChainIsolation();
  testLinkedTestOffset();
  testDrawInfoLatents();
  testEndToEndProbit(rng);
  testMultiChain();
  testTestFitThreadInvariance();
  testPredictThreadPartition();
  testPredictFanOutRethrowsWorkerFailure();
  testPredictFanOutInterrupt();
  testInterruptInLastBody();
  testCallerPollsInItsBody();
  testHelperNeverPolls();
  testChainThreadsAreKept();
  testFailureStopsTheOthers();
  testPriorDrawInterrupt();
  testSetData(rng);
  testSetResponseScaleLock(rng);
  testSetDataResize(rng);
  testSetDataVarianceForestResize(rng);
  testSetDataQuantileShrink(rng);
  testSetDataProbit(rng);
  testMultiChainSetData();
  testEndToEndLogistic(rng);
  testWeightedLogistic(rng);
  testRefreshInterrupt();
  testMultinomialRefreshInterrupt();
  testRefreshInterruptScope();
  testLatentsDrawnFirst();
  testGrowFromRootDrawsFirst();
  testLinearLeafHeldSumsAcrossDraws();
  testEndToEndCategorical(rng);
  testWideCategorical(rng);
  testPooledMaskSampler(rng);
  testCodedTestSourceReplay(rng);
  testActiveRows();
  testActiveRowsOnGrownForest();
  testMembershipAcrossForests();
  testSettersConsumeNoVariate();
  testSetWeightsAndTestOffset();
  testSetControlAndModel();
  testFrozenForest();
  testVarianceForestMixtureInstall();
  testLevelGibbsAutomatic();
  testMissingEndToEnd();
  testVariationRolledBack();
  testLevelsSeenRolledBack();
  testSubsetRollbackMissingness();
  testMissingFirstSeen();
  testStateMissingRecord();
  testWarmStartMissingDirections();
  testLogLikelihood();
  testForestCalibration();
  testForestUnitRowsIn();
  testScaleKeptStatus();
  testRederiveScale();
  testNamedSd();
  testForestMapWriters();
  testForestMapStatements();
  testHeldCoefficients();
  testRelativeRowBound();
  testBasisColumnScale();
  testNumericMultiplierRule();
  testBasisScaleUpdate();
  testForestSdUnit();
  testBCFCalibrationMap();
  testForestAmplitudeStudent();
  testForestAmplitudeNormal();
  testForestSizeFromPriorDraws();
  testMoveSettingsInstall();
  testMoveSettingsMatchCreation();
  testLevelGibbsPerForest();
  testForestsSharedTotal();
  testSharerLeave();
  testCoefficientPriorLive();
  testFittingLeafPriorInstall();
  testForestTreePriorInstall();
  testForestTreePriorMatchesCreation();
  testReadsAnswerForTheNamed();
  testInstallsReachBothChains();
  testDerivedRecordsByCoupling();
  testLeafCovariateRefusal();
  testShortSpellingsPlaceByPosition();
  testColumnChangeLeavesOtherTrees();
  testOpenColumnsFollowSetters();
}
