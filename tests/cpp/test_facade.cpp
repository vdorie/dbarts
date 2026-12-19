// Conformance gate for the type-erased boundary (bartcore/facade.hpp).
//
// SamplerBase is the one dispatch layer between the shipped flat C API and the
// engine: its pure virtuals, each forwarded by SamplerFacade<L> to a Sampler<L>
// method of the same name. Every other test in this suite drives Sampler<L>
// DIRECTLY, so a forwarder that drops an argument, inverts a flag, or reads the
// wrong forest/chain/slot is invisible to them - the engine twin it should have
// reached is tested, and the hop is not.
//
// This file calls every virtual THROUGH a SamplerBase reference and checks the
// answer against the concrete sampler's own state or against a direct call on
// its Sampler<L>. Three properties make a defective forwarder fail here:
//
//  - the fixtures make confusable quantities DIFFER. The saved-tree store is
//    partly filled (retained draws != capacity) and, where a row needs it,
//    wrapped (slot != draw index); samplers carry two chains, the combining
//    fixture two forests of unequal tree count and unequal amplitude width. A
//    forwarder that answers with the neighboring quantity therefore answers
//    with a different value, not the same one.
//  - the table carries one row per virtual and the spy below records which
//    virtual each row reached, so a row wired to the wrong member fails on its
//    own coverage line rather than passing vacuously.
//  - the spy overrides EVERY pure virtual. A virtual added to SamplerBase makes
//    it abstract - a compile error - until it is named here, and the coverage
//    gate then fails until the table carries a row that calls it.
//
// The suite owns its generators and restores the shared runif01 stream, so it
// neither shifts nor is shifted by any other suite's draws.

#include "common.hpp"

namespace {

/// One enumerator per SamplerBase pure virtual, in declaration order.
enum class FacadeVirtual {
  shape, run, isRunning, setOffset, setResponse, chainsHoldOwnOffsets,
  restoreSharedOffset, offset, setWeights, weights, setSurvivalStatus,
  setSigma, setTestData, setTestOffset, setData, rederiveStandardization,
  setPredictor,
  updatePredictor, setCutPoints, updatePredictorPerObservation,
  beginPredictorUpdate, refuseLeafCovariateColumn, currentSampleNum,
  savedSlotForDraw, savedTree,
  savedTreeSlopes, savedTreeMasks, flattenTree, predict, predictPerForest,
  predictVariance, getState, setState, setAnchor, getAnchor, derivedRecords,
  installForests,
  sampleTreesFromPrior,
  sampleNodeParametersFromPrior, sampleVarianceForestFromPrior,
  sampleHyperparametersFromPrior, growFromRoot, setNumThreads, setNumThin,
  setVerbose, setRescaleTrees, fitScale, gpFallbackTally, slowCountTally,
  kDivergence, latentStepCounts, setLatentMethod, setLatentTestSettings,
  setFreshLatentsAfterChange, setTreeStorage,
  setModel, setForestTreePrior, liveSplitOnZeroProbability,
  setResidualPrior, setFittingLeafPrior, setResidualDf,
  setNegativeBinomialShape, setLeafLengthscales, setDart, setMoveSettings,
  sumOfSquaredResiduals,
  printTrees, rng, data, latents, sigma, shapeParameter, setForestBasis,
  setForestBasisRescaled, setForestWeights, forestCalibration, setForestNamedSd, setForestFixedK,
  setForestMapSd, setForestCoefficientPrior, setActiveRows, rederiveScale,
  setCounts, setBinomialCounts, setCategoryOffset, setCategoryTestOffset,
  totalAmplitudes,
  numForestAmplitudes, amplitudes, forestTotalFits, fitsWithoutOffset,
  currentVarianceFits, forestVariableCounts, numTreesInForest,
  count
};

constexpr std::size_t numFacadeVirtuals =
  static_cast<std::size_t>(FacadeVirtual::count);

/// The shared record of which virtual each row reached. Shared rather than
/// per-spy so a row that REBUILDS its fixture (setData replaces the store) does
/// not throw away its own evidence.
struct CallLog {
  std::vector<int> lastRow = std::vector<int>(numFacadeVirtuals, -1);
  int currentRow = -1;

  void mark(FacadeVirtual which) {
    lastRow[static_cast<std::size_t>(which)] = currentRow;
  }
  bool calledInRow(FacadeVirtual which, int row) const {
    return lastRow[static_cast<std::size_t>(which)] == row;
  }
  bool everCalled(FacadeVirtual which) const {
    return lastRow[static_cast<std::size_t>(which)] >= 0;
  }
};

/// A pass-through SamplerBase that records which virtual a row reached and
/// forwards the call unchanged to the facade under test. It exists for the
/// coverage gate, not to intercept anything: every argument and every return
/// value travels verbatim, so a row observes the facade's own behavior.
class SpySampler final : public SamplerBase {
public:
  SpySampler(SamplerBase& inner, CallLog& log) : inner_(inner), log_(log) {}

#define SPY_VOID(name, params, args)                                          \
  void name params override {                                                 \
    record(FacadeVirtual::name);                                              \
    inner_.name args;                                                         \
  }
#define SPY_RET(type, name, params, args)                                     \
  type name params override {                                                 \
    record(FacadeVirtual::name);                                              \
    return inner_.name args;                                                  \
  }

  SPY_RET(SamplerShape, shape, () const, ())
  SPY_RET(bool, run,
          (std::size_t b, std::size_t s, Results& r,
           const std::function<bool()>& p, const SweepHook& c,
           const DrawHook& d, bool* stopped),
          (b, s, r, p, c, d, stopped))
  SPY_RET(bool, isRunning, () const, ())
  SPY_RET(ResponseUpdateResult, setOffset, (const double* o, bool u), (o, u))
  SPY_RET(ResponseUpdateResult, setResponse, (const double* y, bool u),
          (y, u))
  SPY_RET(bool, chainsHoldOwnOffsets, () const, ())
  SPY_VOID(restoreSharedOffset, (), ())
  SPY_RET(const double*, offset, () const, ())
  SPY_VOID(setWeights, (const double* w), (w))
  SPY_RET(const double*, weights, () const, ())
  SPY_VOID(setSurvivalStatus, (const double* s), (s))
  SPY_VOID(setSigma, (double s), (s))
  SPY_RET(bool, setTestData, (const PredictorSource& s), (s))
  SPY_VOID(setTestOffset, (const double* o), (o))
  SPY_RET(bool, setData,
          (const double* x, const double* y, std::size_t n, const double* w,
           const double* o, const double* xt, std::size_t nt,
           const double* ot, const DataReplacement& r),
          (x, y, n, w, o, xt, nt, ot, r))
  SPY_RET(std::vector<std::uint8_t>, rederiveStandardization,
          (const std::uint8_t* replaced, bool tooFewUnitsIn),
          (replaced, tooFewUnitsIn))
  SPY_RET(PredictorUpdateResult, setPredictor,
          (const PredictorSource& s, bool f, bool u, SplitPlacement sp,
           const StandardizationUpdate& su),
          (s, f, u, sp, su))
  SPY_RET(PredictorUpdateResult, updatePredictor,
          (const PredictorSource& s, const std::size_t* c, std::size_t nc,
           bool f, bool u, SplitPlacement sp, const StandardizationUpdate& su),
          (s, c, nc, f, u, sp, su))
  SPY_VOID(setCutPoints,
           (const double* const* nc, const std::uint32_t* n,
            const std::size_t* c, std::size_t ncol, const double* cur,
            SplitPlacement sp),
           (nc, n, c, ncol, cur, sp))
  SPY_RET(bool, updatePredictorPerObservation,
          (const double* c, std::size_t j, bool* i), (c, j, i))
  SPY_RET(std::unique_ptr<PredictorUpdateSession>, beginPredictorUpdate,
          (const double* c, std::size_t j), (c, j))
  SPY_VOID(refuseLeafCovariateColumn, (const double* c, std::size_t j) const,
           (c, j))
  SPY_RET(std::size_t, currentSampleNum, () const, ())
  SPY_RET(std::size_t, savedSlotForDraw, (std::size_t d) const, (d))
  SPY_RET(const std::vector<FlatNode>&, savedTree,
          (std::size_t c, std::size_t s, std::size_t t, std::size_t f) const,
          (c, s, t, f))
  SPY_RET(const std::vector<double>&, savedTreeSlopes,
          (std::size_t c, std::size_t s, std::size_t t, std::size_t f) const,
          (c, s, t, f))
  SPY_RET(const std::vector<std::uint64_t>&, savedTreeMasks,
          (std::size_t c, std::size_t s, std::size_t t, std::size_t f) const,
          (c, s, t, f))
  SPY_VOID(flattenTree,
           (std::size_t c, std::size_t t, std::vector<FlatNode>& n,
            std::vector<std::uint32_t>& ct, std::vector<double>* sl,
            std::vector<std::uint64_t>* m, std::size_t f),
           (c, t, n, ct, sl, m, f))
  // The three replay virtuals are spelled out rather than macro-generated so
  // the spy can RECORD the numThreads it was handed. Recording it here proves
  // the argument survives the type-erased hop; the engine-side worker count
  // (bartcore::predictPartition) proves the facade then forwarded it rather
  // than passing a constant of its own.
  void predict(const PredictorSource& s, std::size_t nt, const double* co,
               std::size_t numThreads, double* o) override {
    record(FacadeVirtual::predict);
    predictThreads = numThreads;
    inner_.predict(s, nt, co, numThreads, o);
  }
  void predictPerForest(const PredictorSource& s, std::size_t nt,
                        std::size_t numThreads, double* o) override {
    record(FacadeVirtual::predictPerForest);
    predictPerForestThreads = numThreads;
    inner_.predictPerForest(s, nt, numThreads, o);
  }
  void predictVariance(const PredictorSource& s, std::size_t nt,
                       std::size_t numThreads, double* o) override {
    record(FacadeVirtual::predictVariance);
    predictVarianceThreads = numThreads;
    inner_.predictVariance(s, nt, numThreads, o);
  }

  std::size_t predictThreads = 0;
  std::size_t predictPerForestThreads = 0;
  std::size_t predictVarianceThreads = 0;
  SPY_VOID(getState, (SamplerStateData& s), (s))
  SPY_RET(bool, setState,
          (const SamplerStateData& s, const double* cp, bool* l, bool* e,
           std::size_t a, bool f, bool* n, bool* d),
          (s, cp, l, e, a, f, n, d))
  SPY_VOID(setAnchor, (double lo, double hi), (lo, hi))
  SPY_VOID(getAnchor, (double& lo, double& hi) const, (lo, hi))
  SPY_VOID(derivedRecords, (DerivedRecords& r) const, (r))
  SPY_RET(WarmStartResult, installForests,
          (const SamplerStateData& d,
           const std::vector<std::pair<std::size_t, int>>& m, const double* cp,
           bool f, bool* a, WarmStartReport* r, const DonorLeafShape* u,
           const DonorRelabeling* l),
          (d, m, cp, f, a, r, u, l))
  SPY_VOID(sampleTreesFromPrior, (), ())
  SPY_VOID(sampleNodeParametersFromPrior, (), ())
  SPY_VOID(sampleVarianceForestFromPrior, (), ())
  SPY_RET(PriorHyperparameterDraw, sampleHyperparametersFromPrior,
          (std::size_t m), (m))
  SPY_VOID(growFromRoot, (std::size_t s), (s))
  SPY_VOID(setNumThreads, (std::size_t t), (t))
  SPY_VOID(setNumThin, (std::size_t t), (t))
  SPY_VOID(setVerbose, (bool v, std::size_t e), (v, e))
  SPY_VOID(setRescaleTrees, (bool r), (r))
  SPY_RET(double, fitScale, () const, ())
  SPY_RET(GPFallbackTally, gpFallbackTally, () const, ())
  SPY_RET(SlowCountTally, slowCountTally, () const, ())
  SPY_RET(KDivergenceReport, kDivergence, () const, ())
  SPY_RET(LatentStepCounts, latentStepCounts, (std::size_t c) const, (c))
  SPY_VOID(setLatentMethod, (LatentMethod m), (m))
  SPY_VOID(setLatentTestSettings, (const LatentTestSettings& s), (s))
  SPY_VOID(setFreshLatentsAfterChange, (bool b), (b))
  SPY_VOID(setTreeStorage, (bool k, std::size_t n), (k, n))
  SPY_VOID(setModel, (const ModelParameters& m), (m))
  SPY_RET(bool, setForestTreePrior, (std::size_t f, double b, double p),
          (f, b, p))
  SPY_RET(std::int32_t, liveSplitOnZeroProbability, (const double* p) const,
          (p))
  SPY_VOID(setResidualPrior, (const ModelParameters& m), (m))
  SPY_RET(bool, setFittingLeafPrior, (const FittingLeafPrior& p), (p))
  SPY_RET(bool, setResidualDf, (double d), (d))
  SPY_RET(bool, setNegativeBinomialShape, (double s), (s))
  SPY_RET(bool, setLeafLengthscales,
          (const double* l, std::size_t c, bool* h), (l, c, h))
  SPY_RET(bool, setDart, (const DartPrior& d), (d))
  SPY_RET(bool, setMoveSettings,
          (const std::vector<MoveSettings>& f, const MoveSettings* v), (f, v))
  SPY_RET(double, sumOfSquaredResiduals, (std::size_t c), (c))
  SPY_VOID(printTrees,
           (const std::size_t* ci, std::size_t nci, const std::size_t* si,
            std::size_t nsi, const std::size_t* ti, std::size_t nti,
            std::size_t f, bool live),
           (ci, nci, si, nsi, ti, nti, f, live))
  SPY_RET(ext_rng*, rng, () const, ())
  SPY_RET(const ColumnStore&, data, () const, ())
  SPY_RET(const double*, latents, (std::size_t c) const, (c))
  SPY_RET(double, sigma, (std::size_t c) const, (c))
  SPY_RET(double, shapeParameter, (std::size_t c) const, (c))
  SPY_RET(bool, setForestBasis,
          (std::size_t f, const double* v, std::size_t n), (f, v, n))
  SPY_RET(BasisRescaleResult, setForestBasisRescaled,
          (std::size_t f, const double* v, std::size_t n), (f, v, n))
  SPY_RET(bool, setForestWeights, (std::size_t f, const double* w), (f, w))
  SPY_RET(ForestCalibration, forestCalibration,
          (std::size_t c, std::size_t f) const, (c, f))
  SPY_RET(bool, setForestNamedSd, (std::size_t f, double s), (f, s))
  SPY_RET(bool, setForestFixedK, (std::size_t f, double k), (f, k))
  SPY_RET(bool, setForestMapSd, (std::size_t f, double s), (f, s))
  SPY_RET(bool, setForestCoefficientPrior,
          (std::size_t f, bool h, double d, double s), (f, h, d, s))
  SPY_RET(bool, setActiveRows, (const double* a), (a))
  SPY_RET(ResponseUpdateResult, rederiveScale, (), ())
  SPY_RET(bool, setCounts, (const int* c, const int* t), (c, t))
  SPY_RET(bool, setBinomialCounts, (const double* k, const double* t), (k, t))
  SPY_RET(bool, setCategoryOffset, (const double* o), (o))
  SPY_RET(bool, setCategoryTestOffset, (const double* o), (o))
  SPY_RET(std::size_t, totalAmplitudes, () const, ())
  SPY_RET(std::size_t, numForestAmplitudes, (std::size_t f) const, (f))
  SPY_RET(bool, amplitudes, (std::size_t c, double* o) const, (c, o))
  SPY_VOID(forestTotalFits,
           (std::size_t c, std::size_t f, double* o) const, (c, f, o))
  SPY_RET(bool, fitsWithoutOffset, (std::size_t c, double* o), (c, o))
  SPY_RET(bool, currentVarianceFits, (std::size_t c, bool t, double* o),
          (c, t, o))
  SPY_VOID(forestVariableCounts,
           (std::size_t c, std::size_t f, std::uint32_t* o) const, (c, f, o))
  SPY_RET(std::size_t, numTreesInForest, (std::size_t f) const, (f))

#undef SPY_VOID
#undef SPY_RET

private:
  /// Marks the row in force; const because most of the boundary is.
  void record(FacadeVirtual which) const { log_.mark(which); }

  SamplerBase& inner_;
  CallLog& log_;
};

CallLog callLog;


/// One sampler held three ways: the concrete facade, the spy the rows call
/// through, and the typed impl they check the answer against.
template <typename L = ConstantGaussianLeaf>
struct FixtureT {
  std::unique_ptr<SamplerFacade<L>> facade;
  std::unique_ptr<SpySampler> spy;

  template <typename... Args>
  void build(Args&&... args) {
    facade = std::make_unique<SamplerFacade<L>>(std::forward<Args>(args)...);
    spy = std::make_unique<SpySampler>(*facade, callLog);
  }
  SamplerBase& base() { return *spy; }
  Sampler<L>& impl() { return facade->impl(); }
};

using Fixture = FixtureT<ConstantGaussianLeaf>;

/// The samplers the rows share. Each is built so that the quantities a
/// forwarder could confuse DIFFER: two chains, a partly filled saved-tree store
/// (retained draws 2, capacity 3), a combining fixture whose two forests carry
/// unequal tree counts (6 and 4) and unequal amplitude widths (1 and 2), and a
/// family fixture for every capability the boundary gates on.
struct Fixtures {
  static constexpr std::size_t n = 120, p = 2, nTest = 6, K = 3, capacity = 3;

  std::vector<double> x, y, y3, xTest, xTest2, offset, offset3, weights,
    zeroedWeights, yBinary, yCount, logTime, survivalStatus, survivalStatus2, unitBasis, wideBasis, wideBasis2, categoryOffset,
    testCategoryOffset, testOffset, newColumn, replacement, successes,
    binomialTrials, successes2, binomialTrials2;
  std::vector<int> counts, trials, counts0;
  std::vector<double> xPooled, newColumn2, edgeOffset;
  std::vector<ext_rng*> rngs;
  Fixture g, gt, d, b, m, v, l, nb, af, t, bn;
  FixtureT<LinearGaussianLeaf> lin;
  std::size_t leafCovariate = 0;
  SamplerOptions gaussianOptions;

  ext_rng* newRng(std::uint_least32_t seed) {
    ext_rng* r = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(r, seed);
    rngs.push_back(r);
    return r;
  }

  Fixtures() {
    x.resize(n * p);
    y.resize(n);
    y3.resize(n);
    xTest.resize(nTest * p);
    xTest2.resize(4 * p);
    offset.resize(n);
    offset3.resize(n);
    weights.resize(n);
    zeroedWeights.resize(n);
    yBinary.resize(n);
    yCount.resize(n);
    logTime.resize(n);
    survivalStatus.resize(n);
    survivalStatus2.resize(n);
    unitBasis.assign(n, 1.0);
    wideBasis.resize(2 * n);
    wideBasis2.assign(2 * n, 3.0);
    categoryOffset.assign(n * K, 0.0);
    testCategoryOffset.assign(nTest * K, 0.0);
    testOffset.assign(nTest, 1.0e6);
    newColumn.resize(n);
    newColumn2.resize(n);
    xPooled.resize(n * p);
    replacement.resize(n * p);
    counts.assign(n * K, 0);
    counts0.assign(n * K, 0);
    trials.assign(n, 1);
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = runif01();
      x[i + n] = runif01();
      y[i] = 2.0 * x[i] - x[i + n] + 0.3 * (runif01() - 0.5);
      y3[i] = 3.0 * y[i];
      offset[i] = 0.1 * static_cast<double>(i % 7);
      offset3[i] = 4.0 * std::sin(0.2 * static_cast<double>(i));
      weights[i] = 1.0 + static_cast<double>(i % 3);
      zeroedWeights[i] = i % 4 == 0 ? 0.0 : weights[i];  // every fourth out
      yBinary[i] = y[i] > 0.0 ? 1.0 : 0.0;
      yCount[i] = static_cast<double>(i % 4);
      logTime[i] = y[i];
      survivalStatus[i] = i % 5 == 0 ? 0.0 : 1.0;   // every fifth censored
      survivalStatus2[i] = i % 3 == 0 ? 0.0 : 1.0;  // a different structure
      newColumn[i] = runif01();
      newColumn2[i] = runif01();
      xPooled[i] = runif01();
      // 70 levels, so the column pools its masks and the saved-tree mask
      // channel exists at all
      xPooled[i + n] = static_cast<double>(i % 70);
      replacement[i] = runif01();
      replacement[i + n] = runif01();
      wideBasis[2 * i] = 1.0;
      wideBasis[2 * i + 1] = x[i] > 0.5 ? 1.0 : 0.0;
      counts[(i % K) * n + i] = 1;
      counts0[i] = 1;  // every observation in category 0
      binomialTrials.push_back(static_cast<double>(1 + i % 5));
      successes.push_back(yBinary[i] * binomialTrials.back());
      binomialTrials2.push_back(static_cast<double>(4 + i % 3));
      successes2.push_back(binomialTrials2.back());  // every trial a success
    }
    for (double& value : xTest) value = runif01();
    for (double& value : xTest2) value = runif01();

    gaussianOptions.numTrees = 8;
    gaussianOptions.numChains = 2;
    gaussianOptions.keepTrees = true;
    gaussianOptions.numSamplesToStore = capacity;

    buildGaussian(g, 51001u);
    buildGaussian(gt, 51002u);
    buildDisposable();
    buildCombining();
    buildMultinomial();
    buildVariance();
    buildLogistic();
    buildBinomial();
    buildNegativeBinomial();
    buildSurvival();
    buildVectorLeaf();
    buildStudentT();
  }

  ~Fixtures() {
    for (ext_rng* r : rngs) ext_rng_destroy(r);
  }

  /// The main fixture: two chains, a saved-tree store of capacity 3 holding
  /// two recorded draws, so retained draws and capacity differ from the first
  /// row on.
  void buildGaussian(Fixture& fixture, std::uint_least32_t seed) {
    ext_rng* pair[2] = {newRng(seed), newRng(seed + 100u)};
    fixture.build(x.data(), y.data(), n, p, nullptr, nullptr,
                  ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542,
                  gaussianOptions, pair);
    fixture.impl().setTestPredictors(xTest.data(), nTest);
    Results results;
    fixture.impl().run(10, 2, results);
  }

  /// A single-chain sampler the destructive rows (the predictor conduit, the
  /// model and thread/thin/verbose settings, setData) work on, so the saved
  /// store the read rows depend on is never disturbed.
  void buildDisposable() {
    SamplerOptions options;
    options.numTrees = 4;
    ext_rng* one = newRng(51003u);
    d.build(x.data(), y.data(), n, p, nullptr, nullptr,
            ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
            &one);
    Results results;
    d.impl().run(5, 1, results);
  }

  void buildCombining() {
    SamplerOptions options;
    options.numChains = 2;
    options.keepTrees = true;
    options.numSamplesToStore = 2;
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 6;
    spec.forests[0].kind = ForestKind::numeric;
    spec.forests[0].basis = unitBasis.data();
    spec.forests[0].numBasisColumns = 1;
    spec.forests[0].sdMultiple = 1.25;
    spec.forests[1].forest.numTrees = 4;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = wideBasis.data();
    spec.forests[1].numBasisColumns = 2;
    spec.forests[1].sdMultiple = 0.75;
    ext_rng* pair[2] = {newRng(51004u), newRng(51005u)};
    b.build(x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
            0.37804942330213542, options, spec, pair);
    Results results;
    b.impl().run(10, 2, results);
  }

  void buildMultinomial() {
    SamplerOptions options;
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 5;
    ext_rng* one = newRng(51006u);
    m.build(x.data(), n, p, options, spec, &one);
    m.impl().setTestPredictors(xTest.data(), nTest);
    Results results;
    m.impl().run(5, 1, results);
  }

  void buildVariance() {
    SamplerOptions options;
    options.numTrees = 6;
    options.numVarianceTrees = 6;
    options.keepTrees = true;
    options.numSamplesToStore = 2;
    ext_rng* one = newRng(51007u);
    v.build(x.data(), y.data(), n, p, nullptr, nullptr,
            ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
            &one);
    Results results;
    v.impl().run(10, 2, results);
  }

  /// Student-t errors under weights with zeros: the one family whose state
  /// names its zero-weight rows.
  void buildStudentT() {
    SamplerOptions options;
    options.numTrees = 6;
    options.residualDf = 5.0;
    ext_rng* one = newRng(51013u);
    t.build(x.data(), y.data(), n, p, zeroedWeights.data(), nullptr,
            ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
            &one);
    Results results;
    t.impl().run(5, 1, results);
  }

  void buildLogistic() {
    SamplerOptions options;
    options.numTrees = 6;
    options.numChains = 2;
    ext_rng* pair[2] = {newRng(51008u), newRng(51009u)};
    l.build(x.data(), yBinary.data(), n, p, weights.data(), nullptr,
            ResponseFamily::logistic, 1.0, 3.0, 0.37804942330213542, options,
            pair);
    Results results;
    l.impl().run(5, 1, results);
  }

  /// A logistic sampler of two chains, not yet run, whose rows sit near the
  /// edge of the Polya-Gamma draw's region of one exact draw of the whole
  /// shape: each chain's fit puts a different set of rows past it.
  Fixture edgeLogistic() {
    SamplerOptions options;
    options.numTrees = 6;
    options.numChains = 2;
    edgeOffset.assign(n, 5.3);
    ext_rng* pair[2] = {newRng(51030u), newRng(51031u)};
    Fixture edge;
    edge.build(x.data(), yBinary.data(), n, p, weights.data(),
               edgeOffset.data(), ResponseFamily::logistic, 1.0, 3.0,
               0.37804942330213542, options, pair);
    return edge;
  }

  void buildBinomial() {
    SamplerOptions options;
    options.numTrees = 6;
    options.trials = binomialTrials.data();
    ext_rng* one = newRng(51020u);
    bn.build(x.data(), successes.data(), n, p, nullptr, nullptr,
             ResponseFamily::logistic, 1.0, 3.0, 0.37804942330213542, options,
             &one);
    Results results;
    bn.impl().run(5, 1, results);
  }

  /// The one fixture whose saved store carries the two side channels: a vector
  /// leaf sizes the slopes, a pooled categorical column the masks. Without it
  /// those two readers have nothing to address.
  void buildVectorLeaf() {
    SamplerOptions options;
    options.numTrees = 4;
    options.keepTrees = true;
    options.numSamplesToStore = 2;
    options.leafCovariateColumns = &leafCovariate;
    options.numLeafCovariates = 1;
    std::vector<ColumnKind> types = {ColumnKind::numeric,
                                     ColumnKind::categorical};
    options.predictors.columnTypes = types.data();
    ext_rng* one = newRng(51011u);
    lin.build(xPooled.data(), y.data(), n, p, nullptr, nullptr,
              ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options,
              &one);
    Results results;
    lin.impl().run(5, 2, results);
  }

  /// The one fixture carrying a censoring structure, which is what gives the
  /// status setter something to move.
  void buildSurvival() {
    SamplerOptions options;
    options.numTrees = 6;
    options.survivalStatus = survivalStatus.data();
    ext_rng* one = newRng(51012u);
    af.build(x.data(), logTime.data(), n, p, nullptr, nullptr,
             ResponseFamily::aft, 1.0, 3.0, 0.37804942330213542, options, &one);
    Results results;
    af.impl().run(5, 1, results);
  }

  void buildNegativeBinomial() {
    SamplerOptions options;
    options.numTrees = 6;
    options.shape = 2.5;  // positive: r is fixed there
    ext_rng* one = newRng(51010u);
    nb.build(x.data(), yCount.data(), n, p, nullptr, nullptr,
             ResponseFamily::nbinom, 1.0, 3.0, 0.37804942330213542, options,
             &one);
    Results results;
    nb.impl().run(5, 1, results);
  }
};

/// One virtual, the row that exercises it, and the name its failures carry.
struct Row {
  FacadeVirtual which;
  const char* name;
  void (*body)(Fixtures&);
};

/// Every tree of forest 0, chain 0, in one fingerprint: a structural row wants
/// "some tree moved", which one tree alone does not answer.
std::uint64_t forestSignature(Fixture& fixture) {
  std::uint64_t hash = 0;
  for (std::size_t t = 0; t < fixture.impl().numTrees(); ++t)
    hash = hash * 31u +
           treeStructureSignature(fixture.impl().chain(0).tree(t));
  return hash;
}

/// One tree's dump through whichever SamplerBase the caller hands over, so a
/// row can compare the boundary's rendering with the impl's own.
std::string dumpTrees(SamplerBase& sampler, std::size_t forestIndex) {
  const std::size_t chain = 0, slot = 0, tree = 0;
  std::string text;
  beginPrintCapture(text);
  sampler.printTrees(&chain, 1, &slot, 1, &tree, 1, forestIndex, false);
  endPrintCapture();
  return text;
}

/// The table. Rows run in order and each leaves the fixture it touched usable
/// by the rows after it; where a row needs a particular store state (a partly
/// filled store, a wrapped one) it says so and arranges it itself.
const Row rows[] = {
  {FacadeVirtual::shape, "shape", [](Fixtures& f) {
    // the four fields test_shape.cpp's oracle does not carry, each read where
    // it differs from the quantity a mis-fill would take it from
    SamplerShape s = f.g.base().shape();
    check(s.numSavedDraws == f.g.impl().filledSavedDraws() &&
            s.numSavedDraws != s.savedTreeCapacity,
          "facade shape: the retained draw count is not the store capacity");
    check(f.b.base().shape().numAmplitudes == f.b.impl().totalAmplitudes() &&
            f.b.base().shape().numAmplitudes == 3,
          "facade shape: the amplitude total is the combiner's");
    check(f.nb.base().shape().carriesShape &&
            !f.g.base().shape().carriesShape,
          "facade shape: the shape flag is the family's");
    check(f.l.base().shape().holdsPolyaGammaLatents &&
            f.nb.base().shape().holdsPolyaGammaLatents &&
            !f.g.base().shape().holdsPolyaGammaLatents,
          "facade shape: logistic and nbinom hold Polya-Gamma latents");
    check(f.b.base().shape().forestReportingIsDefined &&
            !f.g.base().shape().forestReportingIsDefined,
          "facade shape: the per-forest reporting flag is the coupling's");
  }},
  {FacadeVirtual::run, "run", [](Fixtures& f) {
    std::size_t filled = f.g.impl().filledSavedDraws();
    std::size_t cursor = f.g.impl().currentSampleNum();
    std::size_t sweeps = 0;
    Results results;
    // the callback and the interrupt poll are arguments of this virtual too:
    // one fires per sweep, the other never asks to stop
    auto count = [&sweeps](ChainView&, std::size_t, std::size_t, bool) {
      ++sweeps;
      return false;
    };
    bool stoppedEarly = f.g.base().run(
      1, 1, results, []() { return false; }, sweepHookOf(count));
    check(!stoppedEarly && sweeps == 2 * f.g.impl().numChains(),
          "facade run: every chain sweeps twice and nothing stops early");
    check(f.g.impl().filledSavedDraws() == filled + 1 &&
            f.g.impl().currentSampleNum() ==
              (cursor + 1) % Fixtures::capacity,
          "facade run: the recorded draw lands in the impl's own store");
  }},
  {FacadeVirtual::isRunning, "isRunning", [](Fixtures& f) {
    // read from inside a run's sweep hook, which is where a run is in flight;
    // a burn-in sweep saves nothing, so the store the later rows read is kept
    bool inside = false;
    auto probe = [&](ChainView&, std::size_t, std::size_t, bool) {
      inside = f.g.base().isRunning();
      return false;
    };
    Results results;
    f.g.base().run(1, 0, results, {}, sweepHookOf(probe));
    check(inside && !f.g.base().isRunning(),
          "facade isRunning: true inside a run's hook, false after it");
  }},
  {FacadeVirtual::setOffset, "setOffset", [](Fixtures& f) {
    double scale = f.g.impl().fitScale();
    double residuals = f.g.impl().sumOfSquaredResiduals(0);
    f.g.base().setOffset(f.offset.data(), false);
    check(f.g.impl().fitScale() == scale &&
            f.g.impl().sumOfSquaredResiduals(0) != residuals,
          "facade setOffset: at updateScale false the offset moves the "
          "residual and not the transform");
    check(f.g.base().setOffset(f.offset3.data(), true) ==
              ResponseUpdateResult::accepted &&
            f.g.impl().fitScale() != scale,
          "facade setOffset: at updateScale true the transform re-anchors");
    // one row in: the impl keeps the scale, and the boundary says so
    std::vector<double> oneRow(Fixtures::n, 0.0);
    oneRow[1] = 1.0;
    scale = f.g.impl().fitScale();
    f.g.impl().setActiveRows(oneRow.data());
    check(f.g.base().setOffset(nullptr, true) ==
              ResponseUpdateResult::scaleKept &&
            f.g.impl().fitScale() == scale,
          "facade setOffset: a kept scale is reported as kept");
    f.g.impl().setActiveRows(nullptr);
    f.g.base().setOffset(nullptr, true);
  }},
  {FacadeVirtual::setResponse, "setResponse", [](Fixtures& f) {
    double scale = f.g.impl().fitScale();
    double residuals = f.g.impl().sumOfSquaredResiduals(0);
    f.g.base().setResponse(f.y3.data(), false);
    check(f.g.impl().fitScale() == scale &&
            f.g.impl().sumOfSquaredResiduals(0) != residuals,
          "facade setResponse: at updateScale false the response moves the "
          "residual and not the transform");
    check(f.g.base().setResponse(f.y3.data(), true) ==
              ResponseUpdateResult::accepted &&
            f.g.impl().fitScale() != scale,
          "facade setResponse: at updateScale true the transform re-anchors");
    std::vector<double> oneRow(Fixtures::n, 0.0);
    oneRow[1] = 1.0;
    scale = f.g.impl().fitScale();
    f.g.impl().setActiveRows(oneRow.data());
    check(f.g.base().setResponse(f.y.data(), true) ==
              ResponseUpdateResult::scaleKept &&
            f.g.impl().fitScale() == scale,
          "facade setResponse: a kept scale is reported as kept");
    f.g.impl().setActiveRows(nullptr);
    f.g.base().setResponse(f.y.data(), true);
  }},
  {FacadeVirtual::chainsHoldOwnOffsets, "chainsHoldOwnOffsets", [](Fixtures& f) {
    // a sweep hook's write through chain 0's view is the one way a chain
    // comes to hold its own; a burn-in sweep keeps the store later rows read
    check(!f.g.base().chainsHoldOwnOffsets(),
          "facade chainsHoldOwnOffsets: false on the sampler-wide offset");
    auto write = [&](ChainView& chain, std::size_t c, std::size_t, bool) {
      if (c == 0) chain.setOffsetHoldingScale(f.offset.data());
      return false;
    };
    Results results;
    f.g.base().run(1, 0, results, {}, sweepHookOf(write));
    check(f.g.base().chainsHoldOwnOffsets(),
          "facade chainsHoldOwnOffsets: true once a hook wrote chain 0's");
  }},
  {FacadeVirtual::restoreSharedOffset, "restoreSharedOffset", [](Fixtures& f) {
    double residuals = f.g.impl().sumOfSquaredResiduals(0);
    f.g.base().restoreSharedOffset();
    check(!f.g.base().chainsHoldOwnOffsets() &&
            f.g.impl().sumOfSquaredResiduals(0) != residuals,
          "facade restoreSharedOffset: chain 0 leaves the offset its hook "
          "wrote for the sampler-wide one");
  }},
  {FacadeVirtual::offset, "offset", [](Fixtures& f) {
    f.g.base().setOffset(f.offset3.data(), false);
    auto write = [&](ChainView& chain, std::size_t c, std::size_t, bool) {
      if (c == 0) chain.setOffsetHoldingScale(f.offset.data());
      return false;
    };
    Results results;
    f.g.base().run(1, 0, results, {}, sweepHookOf(write));
    check(f.g.base().chainsHoldOwnOffsets() &&
            f.g.base().offset() == f.offset3.data(),
          "facade offset: the sampler-wide offset while chain 0 holds its own");
    f.g.base().restoreSharedOffset();
    f.g.base().setOffset(nullptr, false);
    check(f.g.base().offset() == nullptr,
          "facade offset: null once the offset is removed");
  }},
  {FacadeVirtual::setWeights, "setWeights", [](Fixtures& f) {
    f.g.base().setWeights(f.weights.data());
    const double* served = TestPeer::workingWeights(f.g.impl().chain(0));
    bool carried = served != nullptr;
    for (std::size_t i = 0; carried && i < Fixtures::n; ++i)
      carried = served[i] == f.weights[i];
    check(carried, "facade setWeights: the impl carries the installed weights");
    f.g.base().setWeights(nullptr);
    check(TestPeer::workingWeights(f.g.impl().chain(0)) == nullptr,
          "facade setWeights: clearing restores the unweighted sampler");
  }},
  {FacadeVirtual::weights, "weights", [](Fixtures& f) {
    f.g.base().setWeights(f.weights.data());
    bool served = f.g.base().weights() == f.weights.data();
    f.g.base().setWeights(nullptr);
    check(served && f.g.base().weights() == nullptr,
          "facade weights: the weights in force, null once cleared");
  }},
  {FacadeVirtual::setSurvivalStatus, "setSurvivalStatus", [](Fixtures& f) {
    // a row's log-likelihood is a density as an event and a tail censored
    auto logLikelihood = [&]() {
      std::vector<double> fits(Fixtures::n, 0.0), out(Fixtures::n, 0.0);
      TestPeer::response(f.af.impl().chain(0))
        .computeLogLikelihood(fits.data(), 1.0, Fixtures::n, out.data());
      return out;
    };
    std::vector<double> before = logLikelihood();
    f.af.base().setSurvivalStatus(f.survivalStatus2.data());
    check(logLikelihood() != before,
          "facade setSurvivalStatus: the impl carries the installed status");
    f.af.base().setSurvivalStatus(f.survivalStatus.data());
    check(logLikelihood() == before,
          "facade setSurvivalStatus: restoring it restores the structure");
  }},
  {FacadeVirtual::setSigma, "setSigma", [](Fixtures& f) {
    f.g.base().setSigma(2.5);
    checkNear(f.g.impl().sigma(0), 2.5, 1.0e-12,
              "facade setSigma: chain 0 carries the installed sigma");
    checkNear(f.g.impl().sigma(1), 2.5, 1.0e-12,
              "facade setSigma: chain 1 carries it too");
  }},
  {FacadeVirtual::setTestData, "setTestData", [](Fixtures& f) {
    check(f.g.base().setTestData(
            densePredictorSource(f.xTest2.data(), 4, Fixtures::p)) &&
            f.g.impl().numTestObservations() == 4,
          "facade setTestData: the impl's test store takes the new rows");
    f.g.base().setTestData(
      densePredictorSource(f.xTest.data(), Fixtures::nTest, Fixtures::p));
    check(f.g.impl().numTestObservations() == Fixtures::nTest,
          "facade setTestData: and takes them back");
  }},
  {FacadeVirtual::setTestOffset, "setTestOffset", [](Fixtures& f) {
    // 1e6 dominates any fit, so one recorded draw separates an installed
    // offset from a dropped one without a twin sampler
    std::vector<double> testFits(Fixtures::nTest * 2, 0.0);
    Results results;
    results.testFits = testFits.data();
    f.g.base().setTestOffset(f.testOffset.data());
    f.g.impl().run(0, 1, results);
    bool shifted = true;
    for (double value : testFits) shifted &= value > 1.0e5;
    check(shifted, "facade setTestOffset: the recorded test fits carry it");
    f.g.base().setTestOffset(nullptr);
  }},
  {FacadeVirtual::setData, "setData", [](Fixtures& f) {
    check(f.d.base().setData(f.x.data(), f.y.data(), Fixtures::n / 2, nullptr,
                             nullptr, nullptr, 0, nullptr),
          "facade setData: the replacement is ingested");
    check(f.d.impl().numObservations() == Fixtures::n / 2 &&
            f.d.impl().data().numObservations == Fixtures::n / 2,
          "facade setData: the impl's store takes the replacement");
    f.buildDisposable();  // the rows after this one want the full store
  }},
  {FacadeVirtual::rederiveStandardization, "rederiveStandardization",
   [](Fixtures& f) {
    // constant leaves take no covariate, so the call reaches the impl and
    // moves nothing
    SamplerStateData before, after;
    f.d.impl().getState(before);
    f.d.base().rederiveStandardization();
    f.d.impl().getState(after);
    check(statesAgree(before, after),
          "facade rederiveStandardization: constant leaves hold their state");
  }},
  {FacadeVirtual::setPredictor, "setPredictor", [](Fixtures& f) {
    std::vector<xint_t> codes = storageDigest(f.d.impl().data());
    check(f.d.base().setPredictor(
            densePredictorSource(f.replacement.data(), Fixtures::n,
                                 Fixtures::p),
            true, true) == PredictorUpdateResult::accepted,
          "facade setPredictor: the replacement is accepted");
    check(storageDigest(f.d.impl().data()) != codes,
          "facade setPredictor: the impl's codes are the new ones");
    // the leaf covariate times 1e308 overflows under the scale in force and
    // not under the one a re-derivation takes, so the update's
    // standardization decides it: refused keeping it, nothing moved, and
    // accepted re-deriving it; the host's re-derivation follows, and the
    // values and constants are put back the same way
    std::vector<double> far(f.xPooled);
    for (std::size_t i = 0; i < Fixtures::n; ++i) far[i] *= 1.0e308;
    PredictorSource farSource =
      densePredictorSource(far.data(), Fixtures::n, Fixtures::p);
    std::vector<xint_t> held = storageDigest(f.lin.impl().data());
    bool refused = false;
    try {
      (void) f.lin.base().setPredictor(farSource, true, true);
    } catch (const LeafStandardizationError& error) {
      refused = error.reason == LeafStandardizationError::Reason::overflow;
    }
    StandardizationUpdate rederive;
    rederive.rederive = true;
    check(refused && storageDigest(f.lin.impl().data()) == held &&
            f.lin.base().setPredictor(farSource, true, true,
                                      SplitPlacement::byPosition,
                                      rederive) ==
              PredictorUpdateResult::accepted,
          "facade setPredictor: the update's standardization reaches the "
          "impl's test");
    f.lin.base().rederiveStandardization();
    (void) f.lin.base().setPredictor(
      densePredictorSource(f.xPooled.data(), Fixtures::n, Fixtures::p), true,
      true, SplitPlacement::byPosition, rederive);
    f.lin.base().rederiveStandardization();
  }},
  {FacadeVirtual::updatePredictor, "updatePredictor", [](Fixtures& f) {
    std::vector<xint_t> codes = storageDigest(f.d.impl().data());
    const std::size_t columns[] = {1};
    check(f.d.base().updatePredictor(
            densePredictorSource(f.newColumn.data(), Fixtures::n, 1), columns,
            1, true, true) == PredictorUpdateResult::accepted,
          "facade updatePredictor: the named column is accepted");
    std::vector<xint_t> updated = storageDigest(f.d.impl().data());
    bool columnZeroHeld = true, columnOneMoved = false;
    for (std::size_t i = 0; i < Fixtures::n; ++i) {
      columnZeroHeld &= updated[i] == codes[i];
      columnOneMoved |= updated[i + Fixtures::n] != codes[i + Fixtures::n];
    }
    check(columnZeroHeld && columnOneMoved,
          "facade updatePredictor: column 1 moves and column 0 does not");
  }},
  {FacadeVirtual::setCutPoints, "setCutPoints", [](Fixtures& f) {
    const double cuts[] = {0.2, 0.5, 0.8};
    const double* cutPointers[] = {cuts};
    const std::uint32_t numCuts[] = {3};
    const std::size_t columns[] = {0};
    f.d.base().setCutPoints(cutPointers, numCuts, columns, 1,
                            f.replacement.data());
    check(f.d.impl().data().numCuts[0] == 3 &&
            f.d.impl().data().cutPoints[0] ==
              std::vector<double>(cuts, cuts + 3),
          "facade setCutPoints: the impl's grid takes the named column");
  }},
  {FacadeVirtual::updatePredictorPerObservation, "perObservation",
   [](Fixtures& f) {
    std::vector<xint_t> codes = storageDigest(f.d.impl().data());
    std::unique_ptr<bool[]> installed(new bool[Fixtures::n]);
    check(f.d.base().updatePredictorPerObservation(f.newColumn2.data(), 1,
                                                   installed.get()),
          "facade perObservation: the sweep finalizes");
    std::size_t numInstalled = 0;
    for (std::size_t i = 0; i < Fixtures::n; ++i)
      numInstalled += installed[i] ? 1 : 0;
    check(numInstalled > 0 && storageDigest(f.d.impl().data()) != codes,
          "facade perObservation: the installed rows reach the impl's codes");
  }},
  {FacadeVirtual::refuseLeafCovariateColumn, "refuseLeafCovariateColumn",
   [](Fixtures& f) {
    // an infinite value refused on the leaf's covariate column, and taken on
    // a column no leaf takes
    std::vector<double> column(f.xPooled.begin(),
                               f.xPooled.begin() + Fixtures::n);
    f.lin.base().refuseLeafCovariateColumn(column.data(), f.leafCovariate);
    column[7] = INFINITY;
    f.lin.base().refuseLeafCovariateColumn(column.data(), 1);
    bool refused = false;
    try {
      f.lin.base().refuseLeafCovariateColumn(column.data(), f.leafCovariate);
    } catch (const LeafStandardizationError& error) {
      refused = error.reason == LeafStandardizationError::Reason::infinite &&
                error.row == 7 && error.column == f.leafCovariate;
    }
    check(refused, "facade refuseLeafCovariateColumn: the impl refuses an "
                   "infinite value on its leaf covariate");
  }},
  {FacadeVirtual::beginPredictorUpdate, "beginPredictorUpdate",
   [](Fixtures& f) {
    std::unique_ptr<PredictorUpdateSession> session =
      f.d.base().beginPredictorUpdate(f.newColumn.data(), 1);
    check(session != nullptr,
          "facade beginPredictorUpdate: the boundary hands back a session");
    std::vector<xint_t> codes = storageDigest(f.d.impl().data());
    std::size_t committed = 0;
    for (std::size_t i = 0; i < Fixtures::n; ++i)
      if (session->observationWouldRemainValid(i)) {
        session->commitObservation(i);
        ++committed;
      }
    check(session->finalize() && committed > 0 &&
            storageDigest(f.d.impl().data()) != codes,
          "facade beginPredictorUpdate: the session drives the impl's store");
  }},
  {FacadeVirtual::currentSampleNum, "currentSampleNum", [](Fixtures& f) {
    Results results;
    // off zero, so a forwarder answering with a constant differs
    while (f.g.impl().currentSampleNum() == 0) f.g.impl().run(0, 1, results);
    check(f.g.base().currentSampleNum() == f.g.impl().currentSampleNum() &&
            f.g.base().currentSampleNum() != 0,
          "facade currentSampleNum: the boundary reports the write cursor");
  }},
  {FacadeVirtual::savedSlotForDraw, "savedSlotForDraw", [](Fixtures& f) {
    Results results;
    // a full store read from a nonzero cursor: the map is not the identity
    while (f.g.impl().currentSampleNum() == 0) f.g.impl().run(0, 1, results);
    check(f.g.impl().filledSavedDraws() == Fixtures::capacity,
          "facade savedSlotForDraw: the store is full for this read");
    bool agrees = true, identity = true;
    for (std::size_t i = 0; i < f.g.impl().filledSavedDraws(); ++i) {
      agrees &= f.g.base().savedSlotForDraw(i) == f.g.impl().savedSlotForDraw(i);
      identity &= f.g.base().savedSlotForDraw(i) == i;
    }
    check(agrees && !identity,
          "facade savedSlotForDraw: the ring map is the impl's, not identity");
  }},
  {FacadeVirtual::savedTree, "savedTree", [](Fixtures& f) {
    std::size_t slot = f.g.impl().savedSlotForDraw(0);
    check(&f.g.base().savedTree(1, slot, 0, 0) ==
            &f.g.impl().savedTree(1, slot, 0, 0),
          "facade savedTree: the named chain's slot is read");
    check(&f.b.base().savedTree(0, 0, 0, 1) ==
            &f.b.impl().savedTree(0, 0, 0, 1) &&
            &f.b.base().savedTree(0, 0, 0, 1) !=
              &f.b.base().savedTree(0, 0, 0, 0),
          "facade savedTree: the named forest is read, not forest 0");
  }},
  {FacadeVirtual::savedTreeSlopes, "savedTreeSlopes", [](Fixtures& f) {
    // only a vector-leaf store sizes this channel, so the vector-leaf fixture
    // is where a slot and tree index mean anything
    check(&f.lin.base().savedTreeSlopes(0, 1, 2, 0) ==
            &f.lin.impl().savedTreeSlopes(0, 1, 2, 0) &&
            &f.lin.base().savedTreeSlopes(0, 1, 2, 0) !=
              &f.lin.base().savedTreeSlopes(0, 0, 2, 0) &&
            &f.lin.base().savedTreeSlopes(0, 1, 2, 0) !=
              &f.lin.base().savedTreeSlopes(0, 1, 0, 0),
          "facade savedTreeSlopes: the named slot and tree are read");
  }},
  {FacadeVirtual::savedTreeMasks, "savedTreeMasks", [](Fixtures& f) {
    // and only a pooled categorical store sizes this one
    check(&f.lin.base().savedTreeMasks(0, 1, 2, 0) ==
            &f.lin.impl().savedTreeMasks(0, 1, 2, 0) &&
            &f.lin.base().savedTreeMasks(0, 1, 2, 0) !=
              &f.lin.base().savedTreeMasks(0, 0, 2, 0) &&
            &f.lin.base().savedTreeMasks(0, 1, 2, 0) !=
              &f.lin.base().savedTreeMasks(0, 1, 0, 0),
          "facade savedTreeMasks: the named slot and tree are read");
  }},
  {FacadeVirtual::flattenTree, "flattenTree", [](Fixtures& f) {
    std::vector<FlatNode> viaBase, viaImpl, forestZero;
    std::vector<std::uint32_t> countsBase, countsImpl, countsZero;
    f.b.base().flattenTree(0, 0, viaBase, countsBase, nullptr, nullptr, 1);
    f.b.impl().flattenTree(0, 0, viaImpl, countsImpl, nullptr, nullptr, 1);
    f.b.base().flattenTree(0, 0, forestZero, countsZero, nullptr, nullptr, 0);
    check(countsBase == countsImpl && viaBase.size() == viaImpl.size(),
          "facade flattenTree: the boundary flattens what the impl does");
    check(countsBase != countsZero || viaBase.size() != forestZero.size(),
          "facade flattenTree: the named forest is flattened, not forest 0");
  }},
  // The replay rows check two things at once: the fits agree with a direct
  // call on the impl, AND the thread count they were handed - a value chosen
  // to differ from every default and from the fixtures' own count - arrives at
  // the engine. A forwarder that drops the argument leaves the engine
  // resolving the sampler's own count instead, which the resolved-count check
  // catches; a boundary that never passed it on leaves the spy's record wrong.
  {FacadeVirtual::predict, "predict", [](Fixtures& f) {
    std::size_t slab = Fixtures::nTest * f.g.impl().filledSavedDraws() *
                       f.g.impl().numChains();
    std::vector<double> viaBase(slab, 0.0), viaImpl(slab, 1.0);
    PredictorSource source =
      densePredictorSource(f.xTest.data(), Fixtures::nTest, Fixtures::p);
    f.g.base().predict(source, Fixtures::nTest, nullptr, 5, viaBase.data());
    std::size_t resolved = predictPartition.resolvedThreads;
    f.g.impl().predict(source, Fixtures::nTest, nullptr, 5, viaImpl.data());
    check(viaBase == viaImpl,
          "facade predict: the boundary's fits are the impl's");
    check(f.g.spy->predictThreads == 5 && resolved == 5,
          "facade predict: the thread count crosses the boundary intact");
  }},
  {FacadeVirtual::predictPerForest, "predictPerForest", [](Fixtures& f) {
    std::size_t slab = Fixtures::nTest * f.b.impl().numForests() *
                       f.b.impl().filledSavedDraws() * f.b.impl().numChains();
    std::vector<double> viaBase(slab, 0.0), viaImpl(slab, 1.0);
    PredictorSource source =
      densePredictorSource(f.xTest.data(), Fixtures::nTest, Fixtures::p);
    f.b.base().predictPerForest(source, Fixtures::nTest, 5, viaBase.data());
    std::size_t resolved = predictPartition.resolvedThreads;
    f.b.impl().predictPerForest(source, Fixtures::nTest, 5, viaImpl.data());
    check(viaBase == viaImpl,
          "facade predictPerForest: the boundary's per-forest fits are the "
          "impl's");
    check(f.b.spy->predictPerForestThreads == 5 && resolved == 5,
          "facade predictPerForest: the thread count crosses the boundary "
          "intact");
  }},
  {FacadeVirtual::predictVariance, "predictVariance", [](Fixtures& f) {
    std::size_t slab = Fixtures::nTest * f.v.impl().filledSavedDraws();
    std::vector<double> viaBase(slab, 0.0), viaImpl(slab, 1.0);
    PredictorSource source =
      densePredictorSource(f.xTest.data(), Fixtures::nTest, Fixtures::p);
    f.v.base().predictVariance(source, Fixtures::nTest, 5, viaBase.data());
    std::size_t resolved = predictPartition.resolvedThreads;
    f.v.impl().predictVariance(source, Fixtures::nTest, 5, viaImpl.data());
    bool positive = true;
    for (double value : viaBase) positive &= value > 0.0;
    check(viaBase == viaImpl && positive,
          "facade predictVariance: the boundary's surface is the impl's");
    check(f.v.spy->predictVarianceThreads == 5 && resolved == 5,
          "facade predictVariance: the thread count crosses the boundary "
          "intact");
  }},
  {FacadeVirtual::getState, "getState", [](Fixtures& f) {
    SamplerStateData viaBase, viaImpl;
    f.g.base().getState(viaBase);
    f.g.impl().getState(viaImpl);
    check(statesAgree(viaBase, viaImpl),
          "facade getState: the boundary captures the impl's own state");
  }},
  {FacadeVirtual::setState, "setState", [](Fixtures& f) {
    SamplerStateData donor;
    f.g.impl().getState(donor);
    bool lengthscaleRefused = true;
    check(f.gt.base().setState(donor, nullptr, &lengthscaleRefused) &&
            !lengthscaleRefused,
          "facade setState: the donor installs and the refusal flag is "
          "written");
    SamplerStateData restored;
    f.gt.impl().getState(restored);
    check(statesAgree(donor, restored),
          "facade setState: the twin now reproduces the donor's state");
    // a direction the columns cannot route is dropped on the way in
    SamplerStateData flagged(donor);
    check(restoresExactly(f.gt.base(), donor) &&
            sendFirstOrdinalRuleMissingRight(
              flagged.chains[0].forests[0].trees) &&
            restoresAltered(f.gt.base(), flagged),
          "facade setState: the altered flag crosses the boundary both ways");
    // and without force the same state is declined, the twin left alone
    check(installsClean(f.gt.base(), donor) &&
            declinesUntouched(f.gt.base(), flagged),
          "facade setState: force and the verdict cross the boundary");
    // a state recording a grid with one more point: the twin's grid stays
    // and the difference is reported
    SamplerStateData finer(donor);
    finer.cutPoints[0].insert(
      finer.cutPoints[0].begin() + 1,
      0.5 * (finer.cutPoints[0][0] + finer.cutPoints[0][1]));
    bool gridDiffers = false;
    check(f.gt.base().setState(finer, f.x.data(), nullptr, nullptr,
                               keepStoreCapacity, false, nullptr,
                               &gridDiffers) &&
            gridDiffers && f.gt.impl().data().cutPoints == donor.cutPoints,
          "facade setState: an install that keeps the grid crosses the "
          "boundary and reports the difference");
    gridDiffers = true;
    check(f.gt.base().setState(donor, f.x.data(), nullptr, nullptr,
                               keepStoreCapacity, false, nullptr,
                               &gridDiffers) &&
            !gridDiffers && f.gt.impl().data().cutPoints == donor.cutPoints,
          "facade setState: an install on the state's own grid reports "
          "none");
  }},
  {FacadeVirtual::setAnchor, "setAnchor", [](Fixtures& f) {
    // the count family's pair is its shift, which a move carries exactly,
    // so the fixture is put back where it was
    double lo, hi;
    f.nb.impl().getAnchor(lo, hi);
    f.nb.base().setAnchor(lo + 0.5, hi + 0.5);
    double movedLo, movedHi;
    f.nb.impl().getAnchor(movedLo, movedHi);
    double shift = f.nb.impl().forestCalibration(0, 0).responseShift;
    check(movedLo == lo + 0.5 && movedHi == hi + 0.5 && shift == lo + 0.5,
          "facade setAnchor: the impl takes the pair and moves its chains");
    f.nb.base().setAnchor(lo, hi);
  }},
  {FacadeVirtual::getAnchor, "getAnchor", [](Fixtures& f) {
    double lo, hi;
    f.g.base().getAnchor(lo, hi);
    SamplerStateData state;
    f.g.impl().getState(state);
    check(hi > lo && lo == state.chains[0].fitMin &&
            hi == state.chains[0].fitMax,
          "facade getAnchor: the boundary reports the transform in force");
  }},
  {FacadeVirtual::derivedRecords, "derivedRecords", [](Fixtures& f) {
    // a gaussian sampler's grid, weights and transform, no map; a
    // multinomial one's grid, and neither a transform nor a map; a
    // combining one's map anchor and unit
    DerivedRecords records;
    f.g.base().derivedRecords(records);
    double lo, hi;
    f.g.impl().getAnchor(lo, hi);
    bool gaussian = records.cutPoints == f.g.impl().data().cutPoints &&
      records.cutMass == f.g.impl().data().cutMass && records.hasRange &&
      records.rangeMin == lo && records.rangeMax == hi &&
      std::isnan(records.forestAnchor) && std::isnan(records.forestUnit);
    // a read without the grids gives the same transform and none of them
    DerivedRecords rangeOnly;
    rangeOnly.withGrids = false;
    f.g.base().derivedRecords(rangeOnly);
    gaussian = gaussian && rangeOnly.cutPoints.empty() &&
      rangeOnly.cutMass.empty() && rangeOnly.hasRange &&
      rangeOnly.rangeMin == lo && rangeOnly.rangeMax == hi;
    DerivedRecords softmax;
    f.m.base().derivedRecords(softmax);
    bool multinomial = softmax.cutPoints == f.m.impl().data().cutPoints &&
      !softmax.hasRange && std::isnan(softmax.forestAnchor);
    DerivedRecords combined;
    f.b.base().derivedRecords(combined);
    ForestCalibration calibration = f.b.impl().forestCalibration(0, 0);
    bool mapped = combined.hasRange &&
      combined.forestAnchor == calibration.mapAnchor &&
      combined.forestUnit == calibration.mapUnit &&
      std::isfinite(combined.forestAnchor);
    check(gaussian && multinomial && mapped,
          "facade derivedRecords: the boundary reports the grids, the "
          "transform and the map's anchor and unit in force");
  }},
  {FacadeVirtual::installForests, "installForests", [](Fixtures& f) {
    Results results;
    SamplerStateData donor;
    f.g.impl().getState(donor);
    std::uint64_t target = treeStructureSignature(f.g.impl().chain(1).tree(0));
    // move the twin off the donor first; how many sweeps that takes is a
    // property of the proposal mixture, so sweep until it moves rather than
    // pinning a count that a mixture change would silently invalidate
    for (int sweep = 0; sweep < 50 &&
         treeStructureSignature(f.gt.impl().chain(1).tree(0)) == target;
         ++sweep)
      f.gt.impl().run(0, 1, results);
    check(treeStructureSignature(f.gt.impl().chain(1).tree(0)) != target,
          "facade installForests: the twin's trees start elsewhere");
    std::vector<std::pair<std::size_t, int>> map = {{0, -1}, {1, -1}};
    check(f.gt.base().installForests(donor, map, f.x.data()) ==
              WarmStartResult::ok &&
            treeStructureSignature(f.gt.impl().chain(1).tree(0)) == target,
          "facade installForests: the donor's live trees seed the twin");
  }},
  {FacadeVirtual::sampleTreesFromPrior, "sampleTreesFromPrior",
   [](Fixtures& f) {
    std::uint64_t before = forestSignature(f.d);
    f.d.base().sampleTreesFromPrior();
    check(forestSignature(f.d) != before,
          "facade sampleTreesFromPrior: the impl's trees are redrawn");
  }},
  {FacadeVirtual::sampleNodeParametersFromPrior, "nodeParametersFromPrior",
   [](Fixtures& f) {
    std::uint64_t structure = forestSignature(f.d);
    std::vector<double> before = TestPeer::treeFits(f.d.impl().chain(0));
    f.d.base().sampleNodeParametersFromPrior();
    check(TestPeer::treeFits(f.d.impl().chain(0)) != before &&
            forestSignature(f.d) == structure,
          "facade nodeParametersFromPrior: the leaf values move and the "
          "structure does not");
  }},
  {FacadeVirtual::sampleVarianceForestFromPrior, "varianceForestFromPrior",
   [](Fixtures& f) {
    std::vector<double> before(TestPeer::varianceFits(f.v.impl().chain(0)),
                              TestPeer::varianceFits(f.v.impl().chain(0)) +
                                Fixtures::n);
    f.v.base().sampleVarianceForestFromPrior();
    std::vector<double> after(TestPeer::varianceFits(f.v.impl().chain(0)),
                             TestPeer::varianceFits(f.v.impl().chain(0)) +
                               Fixtures::n);
    check(after != before,
          "facade sampleVarianceForestFromPrior: the impl's scale surface is "
          "redrawn");
  }},
  {FacadeVirtual::sampleHyperparametersFromPrior, "hyperparametersFromPrior",
   [](Fixtures& f) {
    PriorHyperparameterDraw draw = f.d.base().sampleHyperparametersFromPrior(0);
    check(draw.k.size() == 1 &&
            draw.k[0] == TestPeer::forestK(f.d.impl().chain(0)) &&
            !draw.forestsDrawn,
          "facade sampleHyperparametersFromPrior: the impl reports its k");
  }},
  {FacadeVirtual::growFromRoot, "growFromRoot", [](Fixtures& f) {
    std::uint64_t before = forestSignature(f.d);
    f.d.base().growFromRoot(2);
    check(forestSignature(f.d) != before,
          "facade growFromRoot: the impl's forest is grown");
  }},
  {FacadeVirtual::setNumThreads, "setNumThreads", [](Fixtures& f) {
    f.d.base().setNumThreads(2);
    check(f.d.impl().numThreads() == 2,
          "facade setNumThreads: the impl holds the thread count");
    f.d.base().setNumThreads(1);
  }},
  {FacadeVirtual::setNumThin, "setNumThin", [](Fixtures& f) {
    // the sweep hook counts iterations, which is what thinning multiplies
    std::size_t sweeps = 0;
    Results results;
    auto count = [&sweeps](ChainView&, std::size_t, std::size_t, bool) {
      ++sweeps;
      return false;
    };
    f.d.base().setNumThin(3);
    f.d.base().run(0, 1, results, {}, sweepHookOf(count));
    check(sweeps == 3, "facade setNumThin: one kept draw costs three sweeps");
    f.d.base().setNumThin(1);
    sweeps = 0;
    f.d.base().run(0, 1, results, {}, sweepHookOf(count));
    check(sweeps == 1, "facade setNumThin: and one again when it is reset");
  }},
  {FacadeVirtual::setVerbose, "setVerbose", [](Fixtures& f) {
    Results results;
    std::string quiet, loud;
    beginPrintCapture(quiet);
    f.d.impl().run(0, 1, results);
    endPrintCapture();
    f.d.base().setVerbose(true, 1);
    beginPrintCapture(loud);
    f.d.impl().run(0, 1, results);
    endPrintCapture();
    check(quiet.empty() && !loud.empty(),
          "facade setVerbose: the impl's progress reporting turns on");
    f.d.base().setVerbose(false, 100);
  }},
  {FacadeVirtual::setRescaleTrees, "setRescaleTrees", [](Fixtures& f) {
    // the two-chain logistic fixture: the toggle reaches every chain, off and
    // back on
    auto everyChain = [&f](bool value) {
      return TestPeer::rescaleTrees(f.l.impl().chain(0)) == value &&
             TestPeer::rescaleTrees(f.l.impl().chain(1)) == value;
    };
    f.l.base().setRescaleTrees(false);
    bool off = everyChain(false);
    f.l.base().setRescaleTrees(true);
    check(off && everyChain(true),
          "facade setRescaleTrees: every chain of the impl takes the toggle");
  }},
  {FacadeVirtual::fitScale, "fitScale", [](Fixtures& f) {
    check(f.g.base().fitScale() == f.g.impl().fitScale() &&
            f.g.base().fitScale() != 1.0,
          "facade fitScale: the boundary reports the impl's transform");
  }},
  {FacadeVirtual::gpFallbackTally, "gpFallbackTally", [](Fixtures& f) {
    // a constant leaf has no size cap to fall back from, so the census is
    // empty and the boundary reports the impl's own
    GPFallbackTally tally = f.g.base().gpFallbackTally();
    check(tally.evaluations == f.g.impl().gpFallbackTally().evaluations &&
            tally.fallbacks == 0 && tally.evaluations == 0,
          "facade gpFallbackTally: the boundary reports the impl's census");
  }},
  {FacadeVirtual::slowCountTally, "slowCountTally", [](Fixtures& f) {
    // a constant leaf counts no order, so the tally is empty and the
    // boundary reports the impl's own
    SlowCountTally tally = f.g.base().slowCountTally();
    check(tally.slowCounts == f.g.impl().slowCountTally().slowCounts &&
            tally.slowCounts == 0,
          "facade slowCountTally: the boundary reports the impl's tally");
  }},
  {FacadeVirtual::kDivergence, "kDivergence", [](Fixtures& f) {
    // no run of the gaussian fixture leaves its leaves all 0 under an
    // infinite-scale prior, so no chain is flagged and the boundary reports
    // the impl's own report
    KDivergenceReport report = f.g.base().kDivergence();
    check(report.chains == f.g.impl().kDivergence().chains &&
            report.chains.empty() &&
            report.priorRevision == f.g.impl().kDivergence().priorRevision,
          "facade kDivergence: the boundary reports the impl's report");
  }},
  {FacadeVirtual::latentStepCounts, "latentStepCounts", [](Fixtures& f) {
    Fixture edge = f.edgeLogistic();
    Results results;
    edge.impl().run(0, 6, results);
    LatentStepCounts first = edge.base().latentStepCounts(0),
                     second = edge.base().latentStepCounts(1);
    check(first.rejections == edge.impl().latentStepCounts(0).rejections &&
            second.rejections ==
              edge.impl().latentStepCounts(1).rejections &&
            first.rejections > 0 && first.rejections != second.rejections,
          "facade latentStepCounts: the named chain's counts answer");
  }},
  {FacadeVirtual::setLatentMethod, "setLatentMethod", [](Fixtures& f) {
    // forced, the split counts nothing on either chain
    Fixture edge = f.edgeLogistic();
    edge.base().setLatentMethod(LatentMethod::split);
    Results results;
    edge.impl().run(0, 6, results);
    check(TestPeer::response(edge.impl().chain(1)).polyaGammaRows()->method() ==
              LatentMethod::split &&
            edge.impl().latentStepCounts(0).rejections == 0 &&
            edge.impl().latentStepCounts(1).rejections == 0,
          "facade setLatentMethod: every chain draws by the forced method");
  }},
  {FacadeVirtual::setLatentTestSettings, "setLatentTestSettings",
   [](Fixtures& f) {
    // widened, every exact draw of the region is a close call
    Fixture edge = f.edgeLogistic();
    edge.base().setLatentTestSettings(LatentTestSettings{.widen = 1e300});
    Results results;
    edge.impl().run(0, 6, results);
    for (std::size_t c = 0; c < 2; ++c) {
      LatentStepCounts counts = edge.impl().latentStepCounts(c);
      check(counts.closeCalls > 0 && counts.closeCalls == counts.rejections,
            "facade setLatentTestSettings: every chain's decisions widen");
    }
  }},
  {FacadeVirtual::setFreshLatentsAfterChange, "setFreshLatentsAfterChange",
   [](Fixtures& f) {
    // the step forced, an offset set between sweeps: off, the sweeps after
    // the one that redraws the changed rows step again on both chains
    Fixture edge = f.edgeLogistic();
    edge.base().setLatentMethod(LatentMethod::step);
    edge.base().setFreshLatentsAfterChange(false);
    Results results;
    edge.impl().run(0, 2, results);
    edge.base().setOffset(f.edgeOffset.data(), false);
    std::uint64_t before[2] = {edge.impl().latentStepCounts(0).steps,
                             edge.impl().latentStepCounts(1).steps};
    edge.impl().run(0, 3, results);
    for (std::size_t c = 0; c < 2; ++c)
      check(edge.impl().latentStepCounts(c).steps > before[c],
            "facade setFreshLatentsAfterChange: off, every chain steps "
            "after a change");
  }},
  {FacadeVirtual::setTreeStorage, "setTreeStorage", [](Fixtures& f) {
    check(f.d.impl().savedTreeCapacity() == 0,
          "facade setTreeStorage: the disposable fixture starts without a "
          "store");
    f.d.base().setTreeStorage(true, 5);
    check(f.d.impl().savedTreeCapacity() == 5 &&
            f.d.impl().filledSavedDraws() == 0,
          "facade setTreeStorage: the impl takes the named capacity");
  }},
  {FacadeVirtual::setModel, "setModel", [](Fixtures& f) {
    ModelParameters model;
    model.k = 5.0;
    check(f.d.impl().k(0) != 5.0,
          "facade setModel: the fixture does not already carry the model");
    f.d.base().setModel(model);
    check(f.d.impl().k(0) == 5.0,
          "facade setModel: the impl's chains take the replacement prior");
  }},
  {FacadeVirtual::setForestTreePrior, "setForestTreePrior", [](Fixtures& f) {
    // the named forest alone, on every chain, base and power unswapped
    check(!f.b.base().setForestTreePrior(2, 0.5, 3.0),
          "facade setForestTreePrior: an index past the forests is refused");
    check(f.b.base().setForestTreePrior(1, 0.5, 3.0),
          "facade setForestTreePrior: a mean forest's install is taken");
    bool taken = true;
    for (std::size_t c = 0; c < 2; ++c) {
      const CGMTreePrior& first =
        TestPeer::forestTreePrior(f.b.impl().chain(c), 0);
      const CGMTreePrior& second =
        TestPeer::forestTreePrior(f.b.impl().chain(c), 1);
      taken &= second.base == 0.5 && second.power == 3.0 &&
               first.base == 0.95 && first.power == 2.0;
    }
    check(taken, "facade setForestTreePrior: the named forest of every chain "
                 "takes the values");
    check(!f.d.base().setForestTreePrior(varianceForestIndex, 0.5, 3.0),
          "facade setForestTreePrior: a variance install off a variance "
          "forest is refused");
    check(f.v.base().setForestTreePrior(varianceForestIndex, 0.5, 3.0),
          "facade setForestTreePrior: the variance forest's install is taken");
    const CGMTreePrior& variance =
      TestPeer::varianceForest(f.v.impl().chain(0)).treePrior;
    const CGMTreePrior& mean = TestPeer::forestTreePrior(f.v.impl().chain(0), 0);
    check(variance.base == 0.5 && variance.power == 3.0 &&
            mean.base == 0.95 && mean.power == 2.0,
          "facade setForestTreePrior: the variance forest alone takes them");
    // back to creation's, so later rows on the fixtures draw as before
    check(f.b.base().setForestTreePrior(1, 0.95, 2.0) &&
            f.v.base().setForestTreePrior(varianceForestIndex, 0.95, 2.0),
          "facade setForestTreePrior: creation's values go back");
  }},
  {FacadeVirtual::liveSplitOnZeroProbability, "liveSplitOnZeroProbability",
   [](Fixtures& f) {
    Results results;
    f.d.impl().run(0, 5, results);
    const double positive[] = {0.5, 0.5}, zeroFirst[] = {0.0, 1.0},
                 zeroSecond[] = {1.0, 0.0};
    SamplerBase& base = f.d.base();
    check(base.liveSplitOnZeroProbability(positive) == -1,
          "facade liveSplitOnZeroProbability: no zero names no column");
    check(base.liveSplitOnZeroProbability(zeroFirst) ==
              f.d.impl().liveSplitOnZeroProbability(zeroFirst) &&
            base.liveSplitOnZeroProbability(zeroSecond) ==
              f.d.impl().liveSplitOnZeroProbability(zeroSecond),
          "facade liveSplitOnZeroProbability: the boundary reports the "
          "impl's answer");
    check(base.liveSplitOnZeroProbability(zeroFirst) == 0 ||
            base.liveSplitOnZeroProbability(zeroSecond) == 1,
          "facade liveSplitOnZeroProbability: a column the trees split on is "
          "named");
  }},
  {FacadeVirtual::setResidualPrior, "setResidualPrior", [](Fixtures& f) {
    ModelParameters held;
    held.sigmaIsFixed = true;
    held.sigmaEstimate = 1.7;
    f.d.base().setResidualPrior(held);
    checkNear(f.d.impl().sigma(0), 1.7, 1.0e-12,
              "facade setResidualPrior: the impl holds the stated sigma");
    check(TestPeer::forestTreePrior(f.d.impl().chain(0), 0).power == 2.0,
          "facade setResidualPrior: the tree prior is not written");
  }},
  {FacadeVirtual::setFittingLeafPrior, "setFittingLeafPrior", [](Fixtures& f) {
    FittingLeafPrior prior;
    prior.k = 3.0;
    check(!f.g.base().setFittingLeafPrior(prior) &&
            !f.m.base().setFittingLeafPrior(prior) &&
            !f.b.base().setFittingLeafPrior(prior),
          "facade setFittingLeafPrior: one forest, the category forests and "
          "forests that all have a basis refuse");
    // a forest with no basis beside a numeric one, at the held default
    SamplerOptions options;
    options.numChains = 2;
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::numeric;
    spec.forests[1].basis = f.newColumn.data();
    ext_rng* pair[2] = {f.newRng(51201u), f.newRng(51202u)};
    Fixture lone;
    lone.build(f.x.data(), f.y.data(), Fixtures::n, Fixtures::p, nullptr,
               nullptr, 1.0, 3.0, 0.37804942330213542, options, spec, pair);
    double basisScale = lone.impl().forestCalibration(1, 1).priorScale;
    check(lone.base().setFittingLeafPrior(prior),
          "facade setFittingLeafPrior: the lone forest with no basis takes it");
    check(lone.impl().forestCalibration(0, 0).k == 3.0 &&
            lone.impl().forestCalibration(1, 0).k == 3.0 &&
            lone.impl().forestCalibration(1, 0).share == 1.0 &&
            lone.impl().forestCalibration(1, 1).priorScale == basisScale,
          "facade setFittingLeafPrior: the impl's chains hold the k, the "
          "basis forest unmoved");
  }},
  {FacadeVirtual::setResidualDf, "setResidualDf", [](Fixtures& f) {
    check(!f.d.base().setResidualDf(7.0),
          "facade setResidualDf: a family carrying no df is refused");
    check(f.t.base().setResidualDf(7.0) &&
            TestPeer::response(f.t.impl().chain(0)).residualDf() == 7.0,
          "facade setResidualDf: the impl's chain takes the df");
    check(f.t.base().setResidualDf(5.0),
          "facade setResidualDf: creation's df goes back");
  }},
  {FacadeVirtual::setNegativeBinomialShape, "setNegativeBinomialShape",
   [](Fixtures& f) {
    check(!f.d.base().setNegativeBinomialShape(3.0) &&
            !f.nb.base().setNegativeBinomialShape(3.5),
          "facade setNegativeBinomialShape: another family, and a shape not "
          "whole, are refused");
    check(f.nb.impl().shape(0) == 2.5,
          "facade setNegativeBinomialShape: a refusal writes nothing");
    // drawn from here, starting at the shape in force, which the
    // shapeParameter row reads
    check(f.nb.base().setNegativeBinomialShape(-1.0) &&
            TestPeer::response(f.nb.impl().chain(0)).drawsShape() &&
            f.nb.impl().shape(0) == 2.5,
          "facade setNegativeBinomialShape: the impl's chain takes the shape");
  }},
  {FacadeVirtual::setLeafLengthscales, "setLeafLengthscales", [](Fixtures& f) {
    const double lengthscale = 0.5;
    bool held = true;
    check(!f.d.base().setLeafLengthscales(&lengthscale, 1, &held) && !held,
          "facade setLeafLengthscales: a leaf without a kernel is refused");
  }},
  {FacadeVirtual::setDart, "setDart", [](Fixtures& f) {
    DartPrior stated;
    check(!f.d.base().setDart(stated),
          "facade setDart: a sampler without DART is refused");
  }},
  {FacadeVirtual::setMoveSettings, "setMoveSettings", [](Fixtures& f) {
    MoveSettings moved;
    moved.perturbProbability = 0.2;
    moved.changeProbability = 0.2;
    moved.perturbWidth = 7;
    moved.levelGibbs = LevelGibbsMode::on;
    check(!f.d.base().setMoveSettings({moved, moved}, nullptr),
          "facade setMoveSettings: a count that is not the sampler's is "
          "refused");
    check(TestPeer::forestMoveSettings(f.d.impl().chain(0), 0).perturbWidth ==
            1,
          "facade setMoveSettings: a refusal writes nothing");
    check(f.d.base().setMoveSettings({moved}, nullptr),
          "facade setMoveSettings: the sampler's count is taken");
    MoveSettings taken = TestPeer::forestMoveSettings(f.d.impl().chain(0), 0);
    check(taken.perturbWidth == 7 && taken.perturbProbability == 0.2 &&
            taken.levelGibbs == LevelGibbsMode::on,
          "facade setMoveSettings: the impl's forest takes the settings");
    // back to creation's, so later rows on the fixture draw as before
    check(f.d.base().setMoveSettings({MoveSettings{}}, nullptr),
          "facade setMoveSettings: the defaults go back");
  }},
  {FacadeVirtual::sumOfSquaredResiduals, "sumOfSquaredResiduals",
   [](Fixtures& f) {
    check(f.g.base().sumOfSquaredResiduals(1) ==
            f.g.impl().sumOfSquaredResiduals(1) &&
            f.g.base().sumOfSquaredResiduals(0) !=
              f.g.base().sumOfSquaredResiduals(1),
          "facade sumOfSquaredResiduals: the named chain answers");
  }},
  {FacadeVirtual::printTrees, "printTrees", [](Fixtures& f) {
    std::string viaBase = dumpTrees(f.b.base(), 1);
    std::string viaImpl = dumpTrees(*f.b.facade, 1);
    check(!viaBase.empty() && viaBase == viaImpl,
          "facade printTrees: the boundary's dump is the facade's own");
    check(viaBase != dumpTrees(f.b.base(), 0),
          "facade printTrees: the named forest is dumped, not forest 0");
  }},
  {FacadeVirtual::rng, "rng", [](Fixtures& f) {
    check(f.g.base().rng() == f.g.impl().rng() && f.g.base().rng() != nullptr,
          "facade rng: the boundary hands back the impl's generator");
  }},
  {FacadeVirtual::data, "data", [](Fixtures& f) {
    check(&f.g.base().data() == &f.g.impl().data(),
          "facade data: the boundary hands back the impl's store");
  }},
  {FacadeVirtual::latents, "latents", [](Fixtures& f) {
    check(f.l.base().latents(1) == f.l.impl().latents(1) &&
            f.l.base().latents(0) != f.l.base().latents(1),
          "facade latents: the named chain's latents answer");
  }},
  {FacadeVirtual::sigma, "sigma", [](Fixtures& f) {
    check(f.g.base().sigma(1) == f.g.impl().sigma(1) &&
            f.g.base().sigma(0) != f.g.base().sigma(1),
          "facade sigma: the named chain's sigma answers");
  }},
  {FacadeVirtual::shapeParameter, "shapeParameter", [](Fixtures& f) {
    check(f.nb.base().shapeParameter(0) == f.nb.impl().shape(0) &&
            f.nb.base().shapeParameter(0) == 2.5 &&
            f.g.base().shapeParameter(0) == 0.0,
          "facade shape: the family that carries one reports it");
  }},
  {FacadeVirtual::setForestBasis, "setForestBasis", [](Fixtures& f) {
    double priors[2] = {f.b.impl().forestCalibration(0, 0).priorScale,
                        f.b.impl().forestCalibration(0, 1).priorScale};
    const double* combined = TestPeer::combinedFits(f.b.impl().chain(0));
    std::vector<double> before(combined, combined + Fixtures::n);
    check(!f.b.base().setForestBasis(2, f.wideBasis2.data(), 2) &&
            !f.g.base().setForestBasis(0, f.unitBasis.data(), 1),
          "facade setForestBasis: an absent forest and an amplitude-free "
          "sampler refuse");
    check(f.b.base().setForestBasis(1, f.wideBasis2.data(), 2),
          "facade setForestBasis: the named forest installs");
    combined = TestPeer::combinedFits(f.b.impl().chain(0));
    check(std::vector<double>(combined, combined + Fixtures::n) != before &&
            f.b.impl().forestCalibration(0, 0).priorScale == priors[0] &&
            f.b.impl().forestCalibration(0, 1).priorScale == priors[1],
          "facade setForestBasis: the basis moves the combination and no "
          "forest's prior");
  }},
  {FacadeVirtual::setForestBasisRescaled, "setForestBasisRescaled",
   [](Fixtures& f) {
    // the combining fixture's forest 0 states a multiple and its forest 1 is
    // of levels: both refused, with nothing installed
    const double* combined = TestPeer::combinedFits(f.b.impl().chain(0));
    std::vector<double> before(combined, combined + Fixtures::n);
    check(f.b.base().setForestBasisRescaled(0, f.newColumn.data(), 1) ==
              BasisRescaleResult::refused &&
            f.b.base().setForestBasisRescaled(1, f.wideBasis2.data(), 2) ==
              BasisRescaleResult::refused &&
            f.g.base().setForestBasisRescaled(0, f.newColumn.data(), 1) ==
              BasisRescaleResult::refused,
          "facade setForestBasisRescaled: a stated forest, a forest of "
          "levels and an amplitude-free sampler refuse");
    combined = TestPeer::combinedFits(f.b.impl().chain(0));
    check(std::vector<double>(combined, combined + Fixtures::n) == before,
          "facade setForestBasisRescaled: a refusal installs nothing");
    // a numeric forest stating no sd, two chains, at a scale the new column
    // does not share
    SamplerOptions options;
    options.numChains = 2;
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[1].kind = ForestKind::numeric;
    spec.forests[1].basis = f.newColumn.data();
    std::vector<double> wider(Fixtures::n);
    for (std::size_t i = 0; i < Fixtures::n; ++i)
      wider[i] = 4.0 * f.newColumn2[i];
    ext_rng* pair[2] = {f.newRng(51101u), f.newRng(51102u)};
    Fixture numeric;
    numeric.build(f.x.data(), f.y.data(), Fixtures::n, Fixtures::p, nullptr,
                  nullptr, 1.0, 3.0, 0.37804942330213542, options, spec, pair);
    double scale = numeric.impl().forestCalibration(1, 1).basisScale;
    check(numeric.base().setForestBasisRescaled(1, wider.data(), 1) ==
            BasisRescaleResult::rescaled,
          "facade setForestBasisRescaled: the named numeric forest rescales");
    check(numeric.impl().forestCalibration(1, 1).basisScale ==
              basisColumnScale(wider.data(), Fixtures::n, nullptr) &&
            numeric.impl().forestCalibration(1, 1).basisScale != scale,
          "facade setForestBasisRescaled: the impl holds the new column's "
          "scale on the second chain");
  }},
  {FacadeVirtual::setForestWeights, "setForestWeights", [](Fixtures& f) {
    std::vector<double> zeros(Fixtures::n, 0.0);
    check(!f.b.base().setForestWeights(2, zeros.data()) &&
            !f.g.base().setForestWeights(0, zeros.data()),
          "facade setForestWeights: an absent forest and a coupling-free "
          "sampler refuse");
    check(f.b.base().setForestWeights(1, zeros.data()),
          "facade setForestWeights: the named forest installs");
    check(TestPeer::forestWeights(f.b.impl().chain(0), 1) == zeros.data() &&
            TestPeer::forestWeights(f.b.impl().chain(0), 0) == nullptr,
          "facade setForestWeights: the weight lands on forest 1, not on "
          "forest 0");
    f.b.base().setForestWeights(1, nullptr);
  }},
  {FacadeVirtual::forestCalibration, "forestCalibration", [](Fixtures& f) {
    ForestCalibration viaBase = f.b.base().forestCalibration(1, 1);
    ForestCalibration viaImpl = f.b.impl().forestCalibration(1, 1);
    check(viaBase.priorScale == viaImpl.priorScale &&
            viaBase.mapSd == viaImpl.mapSd,
          "facade forestCalibration: the named chain and forest answer");
    check(viaBase.mapSd != f.b.base().forestCalibration(1, 0).mapSd,
          "facade forestCalibration: the two forests report their own");
  }},
  {FacadeVirtual::setForestNamedSd, "setForestNamedSd", [](Fixtures& f) {
    check(!f.g.base().setForestNamedSd(1, 0.7) &&
            !f.b.base().setForestNamedSd(0, 0.7),
          "facade setForestNamedSd: an absent forest and a combiner-owned "
          "calibration refuse");
    check(f.g.base().setForestNamedSd(0, 0.7),
          "facade setForestNamedSd: the single forest takes it");
    ForestCalibration named = f.g.impl().forestCalibration(0, 0);
    check(named.namedSd == 0.7 && named.k == named.priorScale / 0.7,
          "facade setForestNamedSd: the impl holds the sd and its k");
  }},
  {FacadeVirtual::setForestFixedK, "setForestFixedK", [](Fixtures& f) {
    check(!f.b.base().setForestFixedK(0, 3.0) &&
            !f.m.base().setForestFixedK(Fixtures::K, 3.0),
          "facade setForestFixedK: a map forest and an absent forest refuse");
    double k = f.m.impl().forestCalibration(0, 1).k;
    check(f.m.base().setForestFixedK(1, 3.0),
          "facade setForestFixedK: a category forest takes it");
    check(f.m.impl().forestCalibration(0, 1).k == 3.0,
          "facade setForestFixedK: the impl reports the new k");
    f.m.base().setForestFixedK(1, k);
  }},
  {FacadeVirtual::setForestMapSd, "setForestMapSd", [](Fixtures& f) {
    check(!f.g.base().setForestMapSd(0, 0.7) &&
            !f.m.base().setForestMapSd(0, 0.7),
          "facade setForestMapSd: a forest off any map refuses");
    check(f.b.base().setForestMapSd(1, 0.7),
          "facade setForestMapSd: a map forest takes it");
    check(f.b.impl().forestCalibration(0, 1).namedSd == 0.7 &&
            f.b.impl().forestCalibration(0, 1).mapSd == 0.7,
          "facade setForestMapSd: the impl reports the stated sd");
  }},
  {FacadeVirtual::setForestCoefficientPrior, "setForestCoefficientPrior",
   [](Fixtures& f) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    check(!f.g.base().setForestCoefficientPrior(0, true, nan, nan) &&
            !f.m.base().setForestCoefficientPrior(0, true, nan, nan) &&
            !f.b.base().setForestCoefficientPrior(1, false, 0.5, nan) &&
            !f.b.base().setForestCoefficientPrior(2, true, nan, nan),
          "facade setForestCoefficientPrior: a forest off any map, a df "
          "below 1 and an absent forest refuse");
    double variance =
      f.b.impl().forestCalibration(0, 1).amplitudePriorVariance;
    check(f.b.base().setForestCoefficientPrior(1, false, nan, nan) &&
            !f.b.impl().forestCalibration(0, 1).amplitudeHeld &&
            f.b.impl().forestCalibration(0, 1).amplitudePriorVariance ==
              variance,
          "facade setForestCoefficientPrior: a map forest takes the prior in "
          "force, which the impl reports unchanged");
  }},
  {FacadeVirtual::setActiveRows, "setActiveRows", [](Fixtures& f) {
    std::vector<double> mask(Fixtures::n, 1.0);
    mask[0] = 0.0;
    std::vector<double> refused(Fixtures::n, 0.5);
    check(!f.l.base().setActiveRows(refused.data()),
          "facade setActiveRows: a non-binary mask is refused");
    check(f.l.base().setActiveRows(mask.data()),
          "facade setActiveRows: a binary mask installs");
    // an inactive row is out of the model, so the sweep draws no latent for it
    // where every active row's moves
    double masked = f.l.impl().latents(0)[0], active = f.l.impl().latents(0)[1];
    Results results;
    f.l.impl().run(0, 1, results);
    check(f.l.impl().latents(0)[0] == masked &&
            f.l.impl().latents(0)[1] != active,
          "facade setActiveRows: the mask reaches the impl's own sweep");
    check(f.l.base().setActiveRows(nullptr),
          "facade setActiveRows: and clears");
  }},
  {FacadeVirtual::rederiveScale, "rederiveScale", [](Fixtures& f) {
    // two rows in: the transform is read from them
    std::vector<double> mask(Fixtures::n, 0.0);
    mask[1] = mask[2] = 1.0;
    double scale = f.g.impl().fitScale();
    f.g.impl().setActiveRows(mask.data());
    check(f.g.base().rederiveScale() == ResponseUpdateResult::accepted &&
            f.g.impl().fitScale() != scale,
          "facade rederiveScale: the transform is read from the rows in");
    // one row in: the impl keeps the scale, and the boundary says so
    mask[2] = 0.0;
    scale = f.g.impl().fitScale();
    f.g.impl().setActiveRows(mask.data());
    check(f.g.base().rederiveScale() == ResponseUpdateResult::scaleKept &&
            f.g.impl().fitScale() == scale,
          "facade rederiveScale: a kept scale is reported as kept");
    f.g.impl().setActiveRows(nullptr);
    f.g.base().rederiveScale();
  }},
  {FacadeVirtual::setCounts, "setCounts", [](Fixtures& f) {
    check(!f.g.base().setCounts(f.counts0.data(), f.trials.data()),
          "facade setCounts: a sampler owning no counts refuses");
    check(f.m.base().setCounts(f.counts0.data(), f.trials.data()),
          "facade setCounts: the counts-owning coupling takes them");
    std::vector<double> fits(Fixtures::n * Fixtures::K, 0.0);
    Results results;
    results.trainingFits = fits.data();
    f.m.impl().run(20, 1, results);
    double first = 0.0, second = 0.0;
    for (std::size_t i = 0; i < Fixtures::n; ++i) {
      first += fits[i];
      second += fits[i + Fixtures::n];
    }
    check(first > 2.0 * second,
          "facade setCounts: the replacement counts move the fitted softmax");
  }},
  {FacadeVirtual::setBinomialCounts, "setBinomialCounts", [](Fixtures& f) {
    check(!f.l.base().setBinomialCounts(f.yBinary.data(), f.unitBasis.data()),
          "facade setBinomialCounts: a response holding no trials refuses");
    check(!f.l.base().shape().holdsTrials && f.bn.base().shape().holdsTrials,
          "facade setBinomialCounts: the shape reports the trials");
    check(f.bn.base().setBinomialCounts(f.successes2.data(),
                                        f.binomialTrials2.data()),
          "facade setBinomialCounts: a binomial response takes them");
    std::vector<double> fits(Fixtures::n, 0.0);
    Results results;
    results.trainingFits = fits.data();
    f.bn.impl().run(20, 1, results);
    double mean = 0.0;
    for (double fit : fits) mean += fit / static_cast<double>(Fixtures::n);
    check(mean > 1.0,
          "facade setBinomialCounts: every trial a success moves the fit up");
  }},
  {FacadeVirtual::setCategoryOffset, "setCategoryOffset", [](Fixtures& f) {
    check(!f.g.base().setCategoryOffset(f.categoryOffset.data()),
          "facade setCategoryOffset: a sampler owning no counts refuses");
    for (std::size_t i = 0; i < Fixtures::n; ++i)
      f.categoryOffset[i + 2 * Fixtures::n] = 1.0e3;  // category 2 saturates
    check(f.m.base().setCategoryOffset(f.categoryOffset.data()),
          "facade setCategoryOffset: the coupling takes it");
    std::vector<double> fits(Fixtures::n * Fixtures::K, 0.0);
    Results results;
    results.trainingFits = fits.data();
    f.m.impl().run(0, 1, results);
    bool saturated = true;
    for (std::size_t i = 0; i < Fixtures::n; ++i)
      saturated &= fits[i + 2 * Fixtures::n] > 0.99;
    check(saturated,
          "facade setCategoryOffset: the offset enters the reported softmax");
    f.m.base().setCategoryOffset(nullptr);
  }},
  {FacadeVirtual::setCategoryTestOffset, "setCategoryTestOffset",
   [](Fixtures& f) {
    check(!f.g.base().setCategoryTestOffset(f.testCategoryOffset.data()),
          "facade setCategoryTestOffset: a sampler owning no counts refuses");
    for (std::size_t i = 0; i < Fixtures::nTest; ++i)
      f.testCategoryOffset[i + Fixtures::nTest] = 1.0e3;  // category 1
    check(f.m.base().setCategoryTestOffset(f.testCategoryOffset.data()),
          "facade setCategoryTestOffset: the coupling takes it");
    std::vector<double> testFits(Fixtures::nTest * Fixtures::K, 0.0);
    Results results;
    results.testFits = testFits.data();
    f.m.impl().run(0, 1, results);
    bool saturated = true;
    for (std::size_t i = 0; i < Fixtures::nTest; ++i)
      saturated &= testFits[i + Fixtures::nTest] > 0.99;
    check(saturated,
          "facade setCategoryTestOffset: the offset enters the reported test "
          "blend");
    f.m.base().setCategoryTestOffset(nullptr);
  }},
  {FacadeVirtual::totalAmplitudes, "totalAmplitudes", [](Fixtures& f) {
    check(f.b.base().totalAmplitudes() == f.b.impl().totalAmplitudes() &&
            f.b.base().totalAmplitudes() == 3 &&
            f.g.base().totalAmplitudes() == 0,
          "facade totalAmplitudes: the coupling's ragged total answers");
  }},
  {FacadeVirtual::numForestAmplitudes, "numForestAmplitudes", [](Fixtures& f) {
    check(f.b.base().numForestAmplitudes(1) ==
            f.b.impl().numForestAmplitudes(1) &&
            f.b.base().numForestAmplitudes(0) == 1 &&
            f.b.base().numForestAmplitudes(1) == 2,
          "facade numForestAmplitudes: each forest's own width answers");
  }},
  {FacadeVirtual::amplitudes, "amplitudes", [](Fixtures& f) {
    std::size_t width = f.b.impl().totalAmplitudes();
    std::vector<double> viaBase(width, 0.0), viaImpl(width, 1.0),
      otherChain(width, 2.0);
    check(f.b.base().amplitudes(1, viaBase.data()) &&
            f.b.impl().amplitudes(1, viaImpl.data()) &&
            f.b.base().amplitudes(0, otherChain.data()),
          "facade amplitudes: the coupling writes the channel");
    check(viaBase == viaImpl && viaBase != otherChain,
          "facade amplitudes: the named chain's block is written");
  }},
  {FacadeVirtual::forestTotalFits, "forestTotalFits", [](Fixtures& f) {
    std::vector<double> viaBase(Fixtures::n, 0.0), viaImpl(Fixtures::n, 1.0),
      otherForest(Fixtures::n, 2.0);
    f.b.base().forestTotalFits(1, 1, viaBase.data());
    f.b.impl().forestTotalFits(1, 1, viaImpl.data());
    f.b.base().forestTotalFits(1, 0, otherForest.data());
    check(viaBase == viaImpl && viaBase != otherForest,
          "facade forestTotalFits: the named chain and forest are written");
  }},
  {FacadeVirtual::fitsWithoutOffset, "fitsWithoutOffset", [](Fixtures& f) {
    std::vector<double> viaBase(Fixtures::n, 0.0), viaImpl(Fixtures::n, 1.0);
    check(f.g.base().fitsWithoutOffset(1, viaBase.data()) &&
            f.g.impl().fitsWithoutOffset(1, viaImpl.data()) &&
            viaBase == viaImpl,
          "facade fitsWithoutOffset: the named chain's location is written");
    check(!f.m.base().fitsWithoutOffset(0, viaBase.data()),
          "facade fitsWithoutOffset: a multi-location coupling refuses");
  }},
  {FacadeVirtual::currentVarianceFits, "currentVarianceFits", [](Fixtures& f) {
    std::vector<double> viaBase(Fixtures::n, 0.0), viaImpl(Fixtures::n, 1.0);
    check(f.v.base().currentVarianceFits(0, false, viaBase.data()) &&
            f.v.impl().currentVarianceFits(0, false, viaImpl.data()) &&
            viaBase == viaImpl,
          "facade currentVarianceFits: the named chain's surface is written");
    check(!f.g.base().currentVarianceFits(0, false, viaBase.data()),
          "facade currentVarianceFits: a homoscedastic sampler refuses");
  }},
  {FacadeVirtual::forestVariableCounts, "forestVariableCounts",
   [](Fixtures& f) {
    std::vector<std::uint32_t> viaBase(Fixtures::p, 0), viaImpl(Fixtures::p, 1),
      otherForest(Fixtures::p, 2);
    f.b.base().forestVariableCounts(1, 1, viaBase.data());
    f.b.impl().forestVariableCounts(1, 1, viaImpl.data());
    f.b.base().forestVariableCounts(1, 0, otherForest.data());
    check(viaBase == viaImpl && viaBase != otherForest,
          "facade forestVariableCounts: the named chain and forest answer");
  }},
  {FacadeVirtual::numTreesInForest, "numTreesInForest", [](Fixtures& f) {
    check(f.b.base().numTreesInForest(1) == f.b.impl().numTreesInForest(1) &&
            f.b.base().numTreesInForest(0) == 6 &&
            f.b.base().numTreesInForest(1) == 4,
          "facade numTreesInForest: each forest's own count answers");
  }},
};

static_assert(std::size(rows) == numFacadeVirtuals,
              "the conformance table carries one row per SamplerBase virtual");

}  // namespace

void runFacadeTests() {
  // own runif01 stream, restored on the way out, so the suite reads the same
  // under a filter as it does in the full run
  std::uint64_t savedRngState = rngState;
  rngState = 0xd1b54a32d192ed03ull;

  Fixtures fixtures;
  for (int index = 0; index < static_cast<int>(std::size(rows)); ++index) {
    const Row& row = rows[index];
    callLog.currentRow = index;
    row.body(fixtures);
    bool reached = callLog.calledInRow(row.which, index);
    char what[128];
    std::snprintf(what, sizeof what,
                  "facade conformance: row %s calls the virtual it names",
                  row.name);
    check(reached, what);
  }

  // and no virtual is left to a duplicate row: every enumerator was reached
  bool covered = true;
  for (std::size_t i = 0; i < numFacadeVirtuals; ++i)
    covered &= callLog.everCalled(static_cast<FacadeVirtual>(i));
  check(covered, "facade conformance: every virtual is called by a row");

  rngState = savedRngState;
  printf("ok: facade conformance, %zu virtuals through the base pointer\n",
         numFacadeVirtuals);
}
