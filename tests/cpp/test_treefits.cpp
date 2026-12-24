// A tree's fits by row, over every leaf model: what the engine adds to a
// forest's total, takes from it and sums it from off the sweep; and the fits at
// the test rows, gathered through each tree's map of the leaves they reach, at
// every door that can leave a map behind its tree or its rows.

#include "common.hpp"

#include <functional>
#include <initializer_list>
#include <map>
#include <memory>

namespace {

/// A step function and a slope over two uniform predictors, with noise.
struct Rows {
  std::size_t n;
  std::vector<double> x, y;

  Rows(std::size_t numRows, ext_rng* rng)
    : n(numRows), x(2 * numRows), y(numRows) {
    for (double& v : x) v = ext_rng_simulateContinuousUniform(rng);
    for (std::size_t i = 0; i < n; ++i)
      y[i] = (x[i] < 0.4 ? -1.0 : 1.0) + 2.0 * x[n + i] +
        0.2 * ext_rng_simulateStandardNormal(rng);
  }
};

/// Whether two vectors hold the same bits.
bool sameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() &&
    (a.empty() ||
     std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

/// The sites off the sweep that read a tree's fits, each against a loop over
/// the values its leaf model holds, to the bit.
template <IntegrableLeafModel L, typename R = double>
void testOffTheSweep(SamplerOptions options, const char* leaf) {
  auto label = [&](const char* what) {
    static std::string text;
    text = std::string("tree fits, ") + leaf + " leaf: " + what;
    return text.c_str();
  };
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261223);
  const std::size_t n = 203;
  const Rows rows(n, rng);
  options.numTrees = 7;  // four a pass, then three alone
  options.numChains = 1;
  options.numThreads = 1;
  Sampler<L, R> sampler(rows.x.data(), rows.y.data(), n, 2, nullptr, nullptr,
                        ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rng);
  auto& chain = sampler.chain(0);
  Results none;

  auto treeFits = [&]() {
    std::vector<double> fits(n * options.numTrees);
    for (std::size_t t = 0; t < options.numTrees; ++t)
      for (std::size_t i = 0; i < n; ++i)
        fits[t * n + i] = TestPeer::heldTreeFit(chain, 0, t, i);
    return fits;
  };
  // from zero and in tree order, as the prior draw adds and a settled chain
  // sums
  auto summed = [&](const std::vector<double>& fits) {
    std::vector<double> total(n, 0.0);
    for (std::size_t t = 0; t < options.numTrees; ++t)
      for (std::size_t i = 0; i < n; ++i) total[i] += fits[t * n + i];
    return total;
  };

  bool reads = true, adds = true, subtracts = true, sums = true;
  bool adjusted = false;
  for (std::size_t sweep = 0; sweep < 6; ++sweep) {
    sampler.run(0, 1, none);
    const std::vector<double> fits = treeFits();
    std::vector<double> read(fits.size());
    TestPeer::forestTreeFits(chain, 0, read.data());
    reads = reads && sameBits(read, fits);
    for (std::size_t t = 0; t < options.numTrees; ++t) {
      std::vector<double> expected = TestPeer::totalFitsInForest(chain, 0);
      for (std::size_t i = 0; i < n; ++i) expected[i] -= fits[t * n + i];
      TestPeer::subtractTreeFits(chain, 0, t);
      subtracts =
        subtracts && sameBits(TestPeer::totalFitsInForest(chain, 0), expected);
      for (std::size_t i = 0; i < n; ++i) expected[i] += fits[t * n + i];
      TestPeer::addTreeFits(chain, 0, t);
      adds = adds && sameBits(TestPeer::totalFitsInForest(chain, 0), expected);
      for (std::size_t i = 1; i < n; ++i)
        adjusted = adjusted || fits[t * n + i] != fits[t * n];
    }
    TestPeer::rebuildTotalFits(chain);
    sums = sums &&
      sameBits(TestPeer::totalFitsInForest(chain, 0), summed(fits));
  }
  check(adjusted, label("some tree's fits differ by row"));
  check(reads, label("the read of every tree's fits"));
  check(subtracts, label("a tree's fits taken from the total"));
  check(adds, label("a tree's fits added to the total"));
  check(sums, label("the total summed from the trees"));

  sampler.sampleNodeParametersFromPrior();
  check(sameBits(TestPeer::totalFitsInForest(chain, 0), summed(treeFits())),
        label("the total of a draw from the prior"));
  ext_rng_destroy(rng);
}

// ---- the test rows' maps ---------------------------------------------------

/// Predictors, a response and test rows for the doors below: three columns, a
/// few test cells missing where no training cell is.
struct DoorData {
  static constexpr std::size_t n = 240, p = 3;
  std::size_t numTest;
  std::vector<double> x, y, xTest, testOffset;
  std::vector<int> counts, trials;

  DoorData(std::size_t numTestRows, ext_rng* rng)
    : numTest(numTestRows), x(n * p), y(n), xTest(testRows(numTestRows, rng)),
      testOffset(2 * numTestRows + 7, 0.25), counts(3 * n, 0), trials(n, 1) {
    for (double& v : x) v = ext_rng_simulateContinuousUniform(rng);
    for (std::size_t i = 0; i < n; ++i) {
      y[i] = (x[i] < 0.4 ? -1.0 : 1.0) + std::sin(5.0 * x[n + i]) +
        x[2 * n + i] + 0.2 * ext_rng_simulateStandardNormal(rng);
      counts[(x[i] < 0.4 ? 0 : x[n + i] < 0.5 ? 1 : 2) * n + i] = 1;
    }
  }

  /// numRows fresh test rows, one cell in 20 missing.
  static std::vector<double> testRows(std::size_t numRows, ext_rng* rng) {
    std::vector<double> rows(numRows * p);
    for (double& v : rows) {
      v = ext_rng_simulateContinuousUniform(rng);
      if (ext_rng_simulateContinuousUniform(rng) < 0.05)
        v = std::numeric_limits<double>::quiet_NaN();
    }
    return rows;
  }
};

/// What a recorded run reports at the test rows, and how it went: the workers
/// its last sum over the test rows was split across and whether it was stopped.
struct TestDraws {
  std::vector<double> fits, variances;
  std::size_t numWorkers = 0;
  bool stopped = false;
  /// Whether the two report the same bits.
  bool operator==(const TestDraws& other) const {
    return sameBits(fits, other.fits) && sameBits(variances, other.variances);
  }
};

template <typename S>
TestDraws recordTestDraws(S& sampler, std::size_t numBurnIn,
                          std::size_t numSamples,
                          const SweepHook& hook = SweepHook()) {
  const std::size_t m = sampler.data().numTestObservations;
  Results results;
  results.numReportedLocations = sampler.chain(0).numReportedLocations();
  TestDraws draws;
  draws.fits.assign(m * results.numReportedLocations * numSamples, 0.0);
  if (m > 0) results.testFits = draws.fits.data();
  if (sampler.chain(0).hasVarianceForest()) {
    draws.variances.assign(m * numSamples, 0.0);
    if (m > 0) results.varianceTestFits = draws.variances.data();
  }
  draws.stopped = sampler.run(numBurnIn, numSamples, results, {}, hook,
                              DrawHook(), nullptr);
  draws.numWorkers = testFitPartition.numWorkers.load();
  return draws;
}

/// The door and its twin: two samplers alike, given every call in step.
template <typename S>
struct Door {
  const char* name;
  std::function<void(S&)> go;
  /// Whether it is meant to change where some test row falls, or what the maps
  /// are sized for.
  bool moves = true;
};

/// Whether each door meant to move a test row has, by name. It is asked over
/// every model and round together: whether one does in a model of few trees or
/// few test rows is a matter of the seed.
using DoorsThatMoved = std::map<std::string, bool>;

/// Drives two samplers alike through \p doors, over and over. One keeps its
/// maps and has \p numThreads threads; the other has one thread and every tree
/// marked before each recorded run, and so routes every test row, as a sampler
/// without maps would. After each door every unmarked map of the first is the
/// leaves its trees send the rows to, each row taken down by itself, and the
/// runs that follow, some with burn-in and some thinned, report the same bits
/// at the test rows from both.
template <typename S>
void driveDoors(S& kept, S& routed, const std::vector<Door<S>>& doors,
                const std::string& model, std::size_t numThreads,
                DoorsThatMoved& moved) {
  routed.setNumThreads(1);
  std::size_t mostWorkers = 0;
  bool twinRunsAlone = true;
  std::vector<std::string> behind, differ, notLeaves;
  std::size_t numRuns = 0;
  bool routesNone = true;
  for (int round = 0; round < 4; ++round)
    for (std::size_t d = 0; d < doors.size(); ++d) {
      const auto before = TestPeer::routedTestLeaves(kept.chain(0));
      doors[d].go(kept);
      doors[d].go(routed);
      if (doors[d].moves)
        moved[doors[d].name] |=
          TestPeer::routedTestLeaves(kept.chain(0)) != before;
      const std::string at =
        std::string(doors[d].name) + " (round " + std::to_string(round) + ")";
      if (!TestPeer::testLeavesHold(kept.chain(0))) {
        behind.push_back(at);
        TestPeer::markTestLeaves(kept.chain(0));  // so the next door is judged
      }
      const std::size_t numBurnIn = numRuns % 3 == 1 ? 2 : 0;
      const std::size_t numThin = numRuns % 4 == 2 ? 5 : 1;
      ++numRuns;
      kept.setNumThin(numThin);
      routed.setNumThin(numThin);
      TestPeer::markTestLeaves(routed.chain(0));
      const TestDraws draws = recordTestDraws(kept, numBurnIn, 2);
      const TestDraws twin = recordTestDraws(routed, numBurnIn, 2);
      if (!(draws == twin)) differ.push_back(at);
      mostWorkers = std::max(mostWorkers, draws.numWorkers);
      twinRunsAlone = twinRunsAlone && twin.numWorkers <= 1;
      if (kept.chain(0).numForests() == 1 &&
          !TestPeer::testTotalsAreTheLeaves(kept.chain(0)))
        notLeaves.push_back(at);
      routesNone = routesNone &&
        TestPeer::numTestLeavesStale(kept.chain(0)) == 0;
    }
  const auto named = [&](const char* what, const std::vector<std::string>& at) {
    std::string text = "test rows, " + model + ": " + what;
    for (const std::string& door : at) text += "; not after " + door;
    return text;
  };
  check(behind.empty(),
        named("each unmarked tree sends the test rows where its map says",
              behind).c_str());
  check(differ.empty(),
        named("the test draws are those of a sampler that routes every row",
              differ).c_str());
  check(notLeaves.empty(),
        named("the test fits are the leaves each row reaches by itself",
              notLeaves).c_str());
  check(routesNone,
        named("a recorded sweep leaves no tree to route again", {}).c_str());
  check(mostWorkers == numThreads && twinRunsAlone,
        named("the maps are read by as many workers as there are threads, the "
              "twin's by one", {}).c_str());
}

/// Every door of one model: \p make builds a sampler on a generator it is
/// given, over the data's training rows and no test rows.
template <typename S, typename Make>
void testDoors(const DoorData& data, const std::string& model,
               std::size_t numThreads, DoorsThatMoved& moved, Make&& make,
               bool takesData = true) {
  constexpr std::size_t n = DoorData::n, p = DoorData::p;
  const std::size_t m = data.numTest;
  ext_rng* rngs[3];
  for (int k = 0; k < 3; ++k) {
    rngs[k] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[k], k < 2 ? 20261223u : 7u);
  }
  std::unique_ptr<S> kept = make(&rngs[0]), routed = make(&rngs[1]);

  // what the doors hand over, drawn once so that both samplers get the same
  const std::vector<double> more = DoorData::testRows(2 * m + 7, rngs[2]);
  const std::vector<double> fewer = DoorData::testRows(m / 2 + 1, rngs[2]);
  std::vector<double> oneColumn(data.xTest);
  for (std::size_t i = 0; i < m; ++i) oneColumn[i] = more[i];
  std::vector<double> shifted(data.x), narrowed(data.x), constant(data.x);
  for (std::size_t i = 0; i < n * p; ++i) {
    shifted[i] += 0.004 * (static_cast<double>(i % 3) - 1.0);
    narrowed[i] = 0.05 + 0.9 * data.x[i];
  }
  for (std::size_t i = 0; i < n; ++i) {
    constant[i] = 0.5;
  }
  std::vector<double> missing(narrowed);
  for (std::size_t i = 3; i < n; i += 40)
    missing[i] = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> replaced(data.x);
  for (std::size_t i = 0; i < n; ++i) replaced[i] = 1.0 - data.x[i];
  std::vector<double> cuts;
  for (int k = 1; k < 9; ++k) cuts.push_back(k / 9.0 + 0.013);
  const double* newCuts[] = {cuts.data()};
  const std::uint32_t numNewCuts[] = {8};
  const std::size_t cutColumn[] = {0};
  SamplerStateData stored, donor, otherGrid;
  bool refusedOnce = false, restored = true, stopped = true;

  const auto everyRow = [&](S& s) {
    s.setTestPredictors(data.xTest.data(), m);
  };
  for (S* s : {kept.get(), routed.get()}) {
    everyRow(*s);
    (void) recordTestDraws(*s, 3, 1);
  }
  {
    // a state of another run, and one of a run on another grid
    std::unique_ptr<S> other = make(&rngs[2]);
    Results none;
    other->run(12, 0, none);
    other->getState(donor);
    other->setCutPoints(newCuts, numNewCuts, cutColumn, 1, data.x.data());
    other->run(4, 0, none);
    other->getState(otherGrid);
  }

  std::vector<Door<S>> doors = {
    {"sweeps that record nothing",
     [](S& s) { Results none; s.run(3, 0, none); }},
    {"a state stored", [&](S& s) { s.getState(stored); }, false},
    {"a run that is stopped",
     [&](S& s) {
       const SweepHook afterThree = {
         [](void*, ChainView&, std::size_t, std::size_t sweep, bool) {
           return sweep == 3 ? 1 : 0; }, nullptr};
       stopped = recordTestDraws(s, 1, 6, afterThree).stopped && stopped;
     }},
    {"every column of the test rows", [&](S& s) {
       s.setTestPredictors(more.data(), m); }},
    {"one column of the test rows", [&](S& s) {
       everyRow(s); s.setTestPredictors(oneColumn.data(), m); }},
    {"fewer test rows", [&](S& s) {
       s.setTestPredictors(fewer.data(), m / 2 + 1); }},
    {"more test rows", [&](S& s) {
       s.setTestPredictors(more.data(), 2 * m + 7); }},
    {"new test rows with an offset", [&](S& s) {
       everyRow(s); s.setTestOffset(data.testOffset.data()); }},
    {"a test offset", [&](S& s) { s.setTestOffset(nullptr); }, false},
    {"no test rows", [&](S& s) { s.setTestPredictors(nullptr, 0); }},
    {"test rows again", everyRow},
    {"the state restored", [&](S& s) {
       restored = s.setState(stored, data.x.data()) && restored; }},
    {"a predictor swap", [&](S& s) {
       (void) s.setPredictor(shifted.data(), false, false); }, false},
    {"a predictor swap refused", [&](S& s) {
       refusedOnce |= s.setPredictor(constant.data(), false, false) ==
         PredictorUpdateResult::rolledBack; }, false},
    {"a predictor swap that moves the cuts", [&](S& s) {
       (void) s.setPredictor(narrowed.data(), false, true); }},
    {"a forced predictor swap", [&](S& s) {
       (void) s.setPredictor(constant.data(), true, false); }},
    {"a forced predictor swap that moves the cuts", [&](S& s) {
       (void) s.setPredictor(shifted.data(), true, true); }},
    {"cut points", [&](S& s) {
       s.setCutPoints(newCuts, numNewCuts, cutColumn, 1, shifted.data()); }},
    {"a state across grids", [&](S& s) {
       restored = s.setState(otherGrid, shifted.data()) && restored; }},
    {"a warm start", [&](S& s) {
       (void) s.installForests(donor, {{0, -1}}, shifted.data()); }},
    {"a predictor's first missing values", [&](S& s) {
       (void) s.setPredictor(missing.data(), true, false); }},
    {"trees drawn from the prior", [](S& s) { s.sampleTreesFromPrior(); }},
    {"leaves drawn from the prior",
     [](S& s) { s.sampleNodeParametersFromPrior(); }, false},
    {"variance trees drawn from the prior",
     [](S& s) { s.sampleVarianceForestFromPrior(); },
     kept->chain(0).hasVarianceForest()},
    {"weights and trees drawn from the prior",
     [](S& s) { (void) s.sampleHyperparametersFromPrior(1); },
     kept->chain(0).usesDart()},
    {"trees grown from the root", [](S& s) { s.growFromRoot(1); },
     std::remove_cvref_t<decltype(kept->chain(0))>::leafIsConstant},
  };
  // called on the chain itself: a warm start that ends in it has installed, and
  // so marked, every variance tree already
  if (kept->chain(0).hasVarianceForest())
    doors.push_back({"the variance forest started fresh", [](S& s) {
      s.chain(0).startVarianceForestFresh(); }});
  if (takesData) {
    doors.push_back({"new data and test rows", [&](S& s) {
      check(s.setData(replaced.data(), data.y.data(), n, nullptr, nullptr,
                      fewer.data(), m / 2 + 1),
            "test rows: the data replacement is taken"); }});
    doors.push_back({"fewer rows of data, the test rows as many", [&](S& s) {
      std::vector<double> rows((n - 40) * p);
      for (std::size_t j = 0; j < p; ++j)
        std::copy_n(data.x.data() + j * n, n - 40, rows.data() + j * (n - 40));
      check(s.setData(rows.data(), data.y.data(), n - 40, nullptr, nullptr,
                      more.data(), m / 2 + 1),
            "test rows: the shorter data are taken");
      check(s.setData(data.x.data(), data.y.data(), n, nullptr, nullptr,
                      data.xTest.data(), m),
            "test rows: the first data are taken back"); }});
  } else {
    doors.push_back({"the first rows again", [&](S& s) {
      (void) s.setPredictor(data.x.data(), true, true);
      everyRow(s); }});
  }
  driveDoors(*kept, *routed, doors, model, numThreads, moved);
  check(stopped,
        ("test rows, " + model + ": a run told to stop does").c_str());
  check(refusedOnce,
        ("test rows, " + model + ": a predictor swap is refused").c_str());
  check(restored,
        ("test rows, " + model + ": every state goes back in").c_str());
  kept.reset();
  routed.reset();
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

template <typename L, typename R = double>
void testLeafDoors(const DoorData& data, SamplerOptions options,
                   const std::string& model, DoorsThatMoved& moved) {
  using S = Sampler<L, R>;
  testDoors<S>(data, model, options.numThreads, moved, [&](ext_rng** rng) {
    return std::make_unique<S>(data.x.data(), data.y.data(), DoorData::n,
                               DoorData::p, nullptr, nullptr,
                               ResponseFamily::gaussian, 1.0, 3.0, 0.1, options,
                               rng);
  });
}

void testTestRowMaps() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 411);
  // more than a block of rows, and no whole number of blocks
  const DoorData data(routeBlock + 61, rng);
  const DoorData few(90, rng);  // a gp leaf's fit reads every row of its leaf
  const std::size_t covariates[] = {1};
  const std::int8_t directions[] = {1, 0, 0};

  DoorsThatMoved moved;
  SamplerOptions options;
  options.numTrees = 6;
  options.numChains = 1;
  options.testFitParallelCutoff = 1000;
  for (std::size_t numThreads : {1, 2}) {
    options.numThreads = numThreads;
    const std::string threads =
      numThreads == 1 ? "" : ", two threads";
    testLeafDoors<ConstantGaussianLeaf>(data, options, "constant" + threads,
                                        moved);
    SamplerOptions linear = options;
    linear.leafCovariateColumns = covariates;
    linear.numLeafCovariates = 1;
    testLeafDoors<LinearGaussianLeaf>(data, linear, "linear" + threads, moved);
    SamplerOptions gp = linear;
    gp.gpMaxLeafSize = 300;
    gp.testFitParallelCutoff = 40;
    testLeafDoors<GPGaussianLeaf>(few, gp, "gp" + threads, moved);
    SamplerOptions variance = options;
    variance.numVarianceTrees = 5;
    testLeafDoors<ConstantGaussianLeaf>(data, variance,
                                        "variance forest" + threads, moved);
  }
  options.numThreads = 1;
  testLeafDoors<ConstantGaussianLeaf, float>(data, options,
                                             "constant, fp32", moved);
  SamplerOptions monotone = options;
  monotone.monotoneDirections = directions;
  testLeafDoors<MonotoneConstantGaussianLeaf>(few, monotone, "monotone", moved);
  // enough trees that a joint draw of them all at one attempt is refused, which
  // sends every tree back to a root
  SamplerOptions dart = options;
  dart.useDart = true;
  dart.numTrees = 60;
  testLeafDoors<ConstantGaussianLeaf>(few, dart, "dart", moved);
  dart.numTrees = 2;  // and so few that the joint draw is taken
  testLeafDoors<ConstantGaussianLeaf>(few, dart, "dart, two trees", moved);

  using S = Sampler<ConstantGaussianLeaf>;
  MultinomialSpec spec;
  spec.numCategories = 3;
  spec.counts = data.counts.data();
  spec.trials = data.trials.data();
  spec.forest.numTrees = 5;
  testDoors<S>(data, "multinomial", options.numThreads, moved,
               [&](ext_rng** rng) {
    return std::make_unique<S>(data.x.data(), DoorData::n, DoorData::p, options,
                               spec, rng);
  }, false);
  std::string vacuous = "test rows: each door meant to move a test row does";
  bool eachMoved = true;
  for (const auto& [name, did] : moved)
    if (!did) {
      eachMoved = false;
      vacuous += "; not " + name;
    }
  check(eachMoved, vacuous.c_str());
  ext_rng_destroy(rng);
}

/// A predictor update that is not forced and leaves the grids alone draws where
/// missing rows go when it brings a predictor's first, and marks the trees it
/// drew in, mean and variance. A predictor has its first only once, so there
/// are trees enough that some of each split on it.
void testFirstMissingValues() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7);
  const DoorData data(400, rng);
  std::vector<double> missing(data.x);
  for (std::size_t j = 0; j < DoorData::p; ++j)
    missing[j * DoorData::n + 5] = std::numeric_limits<double>::quiet_NaN();
  SamplerOptions options;
  options.numTrees = 30;
  options.numVarianceTrees = 30;
  options.numChains = 1;
  options.numThreads = 1;
  Sampler<ConstantGaussianLeaf> sampler(
    data.x.data(), data.y.data(), DoorData::n, DoorData::p, nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rng);
  auto& chain = sampler.chain(0);
  sampler.setTestPredictors(data.xTest.data(), data.numTest);
  (void) recordTestDraws(sampler, 20, 1);
  std::vector<std::vector<std::uint32_t>> before;
  bool taken = false;
  // refused where a leaf holds the one row alone, and then nothing has changed
  for (int attempt = 0; attempt < 50 && !taken; ++attempt) {
    (void) recordTestDraws(sampler, 0, 1);
    before = TestPeer::routedTestLeaves(chain);
    taken = sampler.setPredictor(missing.data(), false, false) ==
      PredictorUpdateResult::accepted;
  }
  const auto after = TestPeer::routedTestLeaves(chain);
  const auto firstVariance = static_cast<std::ptrdiff_t>(options.numTrees);
  check(taken &&
          !std::equal(before.begin(), before.begin() + firstVariance,
                      after.begin()) &&
          !std::equal(before.begin() + firstVariance, before.end(),
                      after.begin() + firstVariance),
        "test rows: a predictor's first missing values move some in a mean "
        "tree and in a variance tree");
  check(TestPeer::testLeavesHold(chain),
        "test rows: a predictor's first missing values mark the trees they "
        "move rows in");
  ext_rng_destroy(rng);
}

/// As many new test rows are given the room the maps have, with no pass over
/// it: the maps hold what they held and every tree is marked. Fewer rows give
/// back what they do not need.
void testNewRowsKeepTheRoom() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 6);
  const DoorData data(50, rng);
  const std::vector<double> more = DoorData::testRows(data.numTest, rng);
  SamplerOptions options;
  options.numTrees = 5;
  options.numVarianceTrees = 3;
  options.numChains = 1;
  options.numThreads = 1;
  Sampler<ConstantGaussianLeaf> sampler(
    data.x.data(), data.y.data(), DoorData::n, DoorData::p, nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rng);
  sampler.setTestPredictors(data.xTest.data(), data.numTest);
  (void) recordTestDraws(sampler, 8, 1);
  const auto held = TestPeer::heldTestLeaves(sampler.chain(0));
  sampler.setTestPredictors(more.data(), data.numTest);
  check(std::any_of(held.begin(), held.end(),
                    [](std::uint32_t leaf) { return leaf != 0; }) &&
          TestPeer::heldTestLeaves(sampler.chain(0)) == held,
        "test rows: as many new ones are given the maps as they are");
  check(TestPeer::numTestLeavesStale(sampler.chain(0)) == 8,
        "test rows: as many new ones mark every tree");
  sampler.setTestPredictors(more.data(), 20);
  check(TestPeer::testLeafMapBytes(sampler.chain(0)) ==
          20 * 8 * sizeof(std::uint32_t),
        "test rows: fewer of them give back the room they do not need");
  ext_rng_destroy(rng);
}

/// A coupling that defines no test fits keeps no map: none would be read.
void testNoMapWithoutTestFits() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 5);
  const DoorData data(50, rng);
  std::vector<double> z(DoorData::n);
  for (std::size_t i = 0; i < z.size(); ++i) z[i] = i % 2 == 0 ? 1.0 : 0.0;
  AmplitudeSpec spec;
  spec.mu.numTrees = 5;
  spec.tau.numTrees = 3;
  spec.z = z.data();
  SamplerOptions options;
  options.numChains = 1;
  options.numThreads = 1;
  ConstantLeafSampler sampler(data.x.data(), data.y.data(), DoorData::n,
                              DoorData::p, nullptr, nullptr, 1.0, 3.0, 0.1,
                              options, spec, &rng);
  sampler.setTestPredictors(data.xTest.data(), data.numTest);
  Results none;
  sampler.run(0, 3, none);
  check(TestPeer::testLeafMapBytes(sampler.chain(0)) == 0,
        "test rows: a coupling with no test fits keeps no map of their leaves");
  ext_rng_destroy(rng);
}

}  // namespace

void runTreeFitsTests() {
  const std::size_t covariates[] = {1};
  const std::int8_t directions[] = {1, 0};
  SamplerOptions plain;
  SamplerOptions monotone;
  monotone.monotoneDirections = directions;
  SamplerOptions linear;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  SamplerOptions gp = linear;
  gp.gpMaxLeafSize = 210;

  testOffTheSweep<ConstantGaussianLeaf>(plain, "constant");
  testOffTheSweep<ConstantGaussianLeaf, float>(plain, "constant, fp32");
  testOffTheSweep<MonotoneConstantGaussianLeaf>(monotone, "monotone");
  testOffTheSweep<LinearGaussianLeaf>(linear, "linear");
  testOffTheSweep<GPGaussianLeaf>(gp, "gp");
  printf("ok: a tree's fits off the sweep, over every leaf model\n");
  testTestRowMaps();
  testFirstMissingValues();
  testNewRowsKeepTheRoom();
  testNoMapWithoutTestFits();
  printf("ok: the test rows' maps, at every door that can change them\n");
}
