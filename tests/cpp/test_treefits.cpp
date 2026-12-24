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

  const auto largest = [](const std::vector<double>& values,
                          std::size_t first, std::size_t length) {
    double result = 0.0;
    for (std::size_t i = first; i < first + length; ++i)
      result = std::max(result, std::fabs(values[i]));
    return result;
  };

  bool reads = true, adds = true, subtracts = true, sums = true;
  bool addReaches = true, sumReaches = true;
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
      TestPeer::totalFitsReach(chain, 0) = 0.0;
      TestPeer::addTreeFits(chain, 0, t);
      addReaches = addReaches &&
        TestPeer::totalFitsReach(chain, 0) == largest(fits, t * n, n);
      adds = adds && sameBits(TestPeer::totalFitsInForest(chain, 0), expected);
      for (std::size_t i = 1; i < n; ++i)
        adjusted = adjusted || fits[t * n + i] != fits[t * n];
    }
    TestPeer::rebuildTotalFits(chain);
    sums = sums &&
      sameBits(TestPeer::totalFitsInForest(chain, 0), summed(fits));
    const double reach = TestPeer::totalFitsReach(chain, 0);
    sumReaches = sumReaches && reach >= largest(fits, 0, fits.size()) &&
      reach >= largest(TestPeer::totalFitsInForest(chain, 0), 0, n) &&
      reach < 2.0;
  }
  // one tree's fits enlarged and its neighbor's their opposite: the total does
  // not show them, and what sums it must
  if constexpr (std::is_same_v<L, ConstantGaussianLeaf>) {
    for (double& value : TestPeer::muByTree(chain, 0)) value = 0x1p20;
    for (double& value : TestPeer::muByTree(chain, 1)) value = -0x1p20;
    TestPeer::rebuildTotalFits(chain);
    sumReaches = sumReaches && TestPeer::totalFitsReach(chain, 0) == 0x1p20 &&
      largest(TestPeer::totalFitsInForest(chain, 0), 0, n) < 2.0;
    TestPeer::totalFitsReach(chain, 0) = 0.0;
    check(sampler.setPredictor(rows.x.data(), false, false) ==
              PredictorUpdateResult::accepted &&
            TestPeer::totalFitsReach(chain, 0) == 0x1p20,
          label("a predictor update raises the reach to the fits it adds"));
  }
  check(adjusted, label("some tree's fits differ by row"));
  check(reads, label("the read of every tree's fits"));
  check(subtracts, label("a tree's fits taken from the total"));
  check(adds, label("a tree's fits added to the total"));
  check(sums, label("the total summed from the trees"));
  check(addReaches, label("the reach rises to the fits added"));
  check(sumReaches, label("the reach of a sum is the largest it was formed of"));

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

// ---- the total after a far larger sweep ------------------------------------

/// How far forest f's total is from its trees' fits summed in tree order, over
/// the rows, and the largest of the total and those fits.
struct TotalGap {
  double gap = 0.0, largest = 0.0;
};
template <typename L, typename R>
TotalGap totalGap(const Chain<L, R>& chain, std::size_t f) {
  const std::vector<double>& total = TestPeer::totalFitsInForest(chain, f);
  TotalGap result;
  for (std::size_t i = 0; i < total.size(); ++i) {
    double sum = 0.0;
    for (std::size_t t = 0; t < chain.numTreesInForest(f); ++t) {
      const double fit = TestPeer::heldTreeFit(chain, f, t, i);
      sum += fit;
      result.largest = std::max(result.largest, std::fabs(fit));
    }
    result.gap = std::max(result.gap, std::fabs(total[i] - sum));
    result.largest = std::max(result.largest, std::fabs(total[i]));
  }
  return result;
}

/// Half the digits of what \p R stores, as a fraction: what rounding may take
/// of a total before it is summed again.
template <typename R>
constexpr double halfDigits = std::is_same_v<R, float> ? 0x1p-12 : 0x1p-26;

/// A response's offset, or a category's, of one far larger size for some rows
/// than the data's, and of none.
struct FarOffsets {
  std::vector<double> far, none;

  FarOffsets(std::size_t length, double size) : far(length), none(length, 0.0) {
    for (std::size_t i = 0; i < length; ++i)
      far[i] = size * std::sin(1.0 + static_cast<double>(i));
  }
};

/// A sampler by way of a sweep at an offset of 1e16 or 1e10 and back: \p
/// make builds one, \p install gives it an offset. At every sweep the total is
/// its trees' sum to within half its digits, and ten sweeps after the return to
/// within \p rounding, what a sampler that was never there carries, the trees
/// having been summed on the way and not at every sweep since. So too
/// where the sampler is stored at the far sweep and another takes its state.
template <typename R, typename Make, typename Install>
void testReturn(const std::string& model, std::size_t offsetLength,
                double rounding, Make&& make, Install&& install) {
  const auto label = [&](const char* what) {
    return "the total after a far sweep, " + model + ": " + what;
  };
  Results none;
  bool withinHalf = true, returns = true, wasFar = false, neverSums = true,
       sumsOnce = true;
  double worst = 0.0;
  const auto run = [&](auto& s, std::size_t numSweeps) {
    for (std::size_t sweep = 0; sweep < numSweeps; ++sweep) {
      s.run(1, 0, none);
      for (std::size_t f = 0; f < s.chain(0).numForests(); ++f) {
        const TotalGap now = totalGap(s.chain(0), f);
        withinHalf = withinHalf &&
          now.gap <= halfDigits<R> * std::max(1.0, now.largest);
      }
    }
  };
  const auto expectRounding = [&](auto& s) {
    for (std::size_t f = 0; f < s.chain(0).numForests(); ++f) {
      const double gap = totalGap(s.chain(0), f).gap;
      worst = std::max(worst, gap);
      returns = returns && gap <= rounding;
    }
  };
  for (double size : {1e16, 1e10}) {
    const FarOffsets offsets(offsetLength, size);
    ext_rng* rngs[2];
    for (unsigned k = 0; k < 2; ++k) {
      rngs[k] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[k], 20261224u + k);
    }
    {
      auto s = make(&rngs[0]);
      auto restored = make(&rngs[1]);
      run(*s, 60);
      expectRounding(*s);
      neverSums = neverSums && TestPeer::totalFitsResums(s->chain(0)) == 0;

      install(*s, offsets.far.data());
      run(*s, 1);
      wasFar = wasFar || totalGap(s->chain(0), 0).largest > 1e5;
      SamplerStateData state;
      s->getState(state);
      check(restored->setState(state, nullptr),
            label("the state at the far sweep goes in").c_str());
      for (auto* each : {s.get(), restored.get()}) {
        install(*each, offsets.none.data());
        run(*each, 10);
        expectRounding(*each);
        const std::size_t numSums = TestPeer::totalFitsResums(each->chain(0));
        run(*each, 20);
        expectRounding(*each);
        sumsOnce = sumsOnce && numSums > 0 &&
          TestPeer::totalFitsResums(each->chain(0)) == numSums;
      }
    }
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }
  if (!returns) printf("  %s: %.3g off\n", model.c_str(), worst);
  check(neverSums, label("no sweep before it sums the trees").c_str());
  check(sumsOnce, label("the sweeps after it sum them, and then stop").c_str());
  check(wasFar, label("the far sweep fits the offset").c_str());
  check(withinHalf, label("half the digits hold at every sweep").c_str());
  check(returns, label("the total is the trees' sum again").c_str());
}

/// testReturn for a leaf model or a family, over the doors' rows.
template <typename L, typename R = double>
void testLeafReturn(const DoorData& data, const SamplerOptions& options,
                    const std::string& model, double rounding = 1e-12) {
  testReturn<R>(
    model, DoorData::n, rounding,
    [&](ext_rng** rng) {
      return std::make_unique<Sampler<L, R>>(
        data.x.data(), data.y.data(), DoorData::n, DoorData::p, nullptr,
        nullptr, ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, rng);
    },
    [](auto& s, const double* offset) { s.setOffset(offset, false); });
}

void testReturns() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 5);
  const DoorData data(1, rng);
  constexpr std::size_t n = DoorData::n, p = DoorData::p;
  const std::size_t covariates[] = {1};
  const std::int8_t directions[] = {1, 0, 0};
  SamplerOptions options;
  options.numTrees = 21;
  options.numChains = 1;
  options.numThreads = 1;
  testLeafReturn<ConstantGaussianLeaf>(data, options, "constant");
  testLeafReturn<ConstantGaussianLeaf, float>(data, options, "constant, fp32",
                                              4e-6);
  SamplerOptions monotone = options;
  monotone.monotoneDirections = directions;
  testLeafReturn<MonotoneConstantGaussianLeaf>(data, monotone, "monotone");
  SamplerOptions linear = options;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  testLeafReturn<LinearGaussianLeaf>(data, linear, "linear");
  SamplerOptions gp = linear;
  gp.numTrees = 5;
  gp.gpMaxLeafSize = 300;
  testLeafReturn<GPGaussianLeaf>(data, gp, "gp");
  SamplerOptions variance = options;
  variance.numVarianceTrees = 5;
  testLeafReturn<ConstantGaussianLeaf>(data, variance, "variance forest");

  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<double> z(n);
  for (std::size_t i = 0; i < n; ++i) z[i] = static_cast<double>(i % 2);
  AmplitudeSpec amplitude;
  amplitude.mu.numTrees = 21;
  amplitude.tau.numTrees = 10;
  amplitude.z = z.data();
  testReturn<double>(
    "two forests", n, 1e-12,
    [&](ext_rng** each) {
      return std::make_unique<S>(data.x.data(), data.y.data(), n, p, nullptr,
                                 nullptr, 1.0, 3.0, 0.1, options, amplitude,
                                 each);
    },
    [](S& s, const double* offset) { s.setOffset(offset, false); });

  // the softmax's own fits stay near its prior's size at any offset, its
  // working response alone being far, so the far sweep itself is summed
  MultinomialSpec multinomial;
  multinomial.numCategories = 3;
  multinomial.counts = data.counts.data();
  multinomial.trials = data.trials.data();
  multinomial.forest.numTrees = 21;
  S softmax(data.x.data(), n, p, options, multinomial, &rng);
  const FarOffsets offsets(3 * n, 1e16);
  Results none;
  softmax.run(60, 0, none);
  bool sums = TestPeer::totalFitsResums(softmax.chain(0)) == 0;
  double worst = 0.0;
  const auto measure = [&]() {
    for (std::size_t f = 0; f < 3; ++f)
      worst = std::max(worst, totalGap(softmax.chain(0), f).gap);
  };
  softmax.setCategoryOffset(offsets.far.data());
  softmax.run(1, 0, none);
  measure();
  sums = sums && TestPeer::totalFitsResums(softmax.chain(0)) == 3;
  softmax.setCategoryOffset(offsets.none.data());
  softmax.run(10, 0, none);
  measure();
  check(sums && worst <= 1e-12,
        "the total at and after a far sweep, multinomial: each category's is "
        "its trees' sum");
  ext_rng_destroy(rng);
}

/// The same inside one run, the offset installed by a sweep hook, as the code
/// that runs the sampler inside a larger one does; what the run reports at each
/// later draw is the trees' sum.
void testReturnInsideARun() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 6);
  const DoorData data(1, rng);
  SamplerOptions options;
  options.numTrees = 21;
  options.numChains = 1;
  options.numThreads = 1;
  Sampler<ConstantGaussianLeaf> s(
    data.x.data(), data.y.data(), DoorData::n, DoorData::p, nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rng);
  FarOffsets offsets(DoorData::n, 1e16);
  const SweepHook hook = {
    [](void* context, ChainView& chain, std::size_t, std::size_t sweep, bool) {
      const FarOffsets& given = *static_cast<const FarOffsets*>(context);
      if (sweep == 20) chain.setOffsetHoldingScale(given.far.data());
      if (sweep == 21) chain.setOffsetHoldingScale(given.none.data());
      return 0;
    }, &offsets};
  Results none;
  s.run(40, 0, none, nullptr, hook, {}, nullptr);
  check(TestPeer::totalFitsResums(s.chain(0)) >= 1 &&
          totalGap(s.chain(0), 0).gap <= 1e-12,
        "the total after a far sweep inside a run is the trees' sum again");
  ext_rng_destroy(rng);
}

/// The reach past which a sweep's end sums the trees, from both sides. Three
/// samplers alike take one sweep: one as it stands, one with a forest's reach
/// put just at the bound and one the next double above. The first two keep the
/// same bits; the third holds the trees' sum, which is not those bits. \p
/// unitOf(s, f) is the least size forest f's fits are taken to have. Returns
/// whether each forest's fits pass it, which side of the bound's maximum was
/// tested.
template <typename R, typename Make, typename UnitOf>
std::vector<bool> testReachBound(const std::string& model, Make&& make,
                                 UnitOf&& unitOf) {
  std::vector<bool> fitsPassTheUnit;
  Results none;
  bool ordinary = true, holds = true, sums = true, rounds = false;
  std::size_t numForests = 1;
  for (std::size_t f = 0; f < numForests; ++f) {
    std::vector<double> plain, bound;
    double reach = 0.0;
    for (int which = 0; which < 3; ++which) {
      ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, 91);
      {
        auto s = make(&rng);
        s->run(200, 0, none);
        auto& chain = s->chain(0);
        numForests = chain.numForests();
        const double unit = unitOf(*s, f);
        const std::size_t before = TestPeer::totalFitsResums(chain);
        if (which > 0) TestPeer::totalFitsReach(chain, f) = reach;
        s->run(1, 0, none);
        const std::vector<double>& total =
          TestPeer::totalFitsInForest(chain, f);
        const std::size_t numSums = TestPeer::totalFitsResums(chain) - before;
        if (which == 0) {
          plain = total;
          double largest = 0.0;
          for (double value : total)
            largest = std::max(largest, std::fabs(value));
          ordinary = ordinary && numSums == 0;
          fitsPassTheUnit.push_back(largest > unit);
          reach = std::max(largest, unit) / halfDigits<R>;
        } else if (which == 1) {
          holds = holds && numSums == 0 && sameBits(total, plain);
          reach = std::nextafter(reach, 2.0 * reach);
        } else {
          sums = sums && numSums == 1 && totalGap(chain, f).gap == 0.0;
          rounds = rounds || !sameBits(total, plain);
        }
      }
      ext_rng_destroy(rng);
    }
  }
  const auto label = [&](const char* what) {
    return "the reach's bound, " + model + ": " + what;
  };
  check(ordinary, label("the sweep is an ordinary one").c_str());
  check(holds, label("at it the total is kept").c_str());
  check(sums && rounds, label("above it the trees are summed").c_str());
  return fitsPassTheUnit;
}

void testReachBounds() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 8);
  const DoorData data(1, rng);
  constexpr std::size_t n = DoorData::n, p = DoorData::p;
  SamplerOptions options;
  options.numTrees = 21;
  options.numChains = 1;
  options.numThreads = 1;
  const std::vector<double> level(n, -200.0);
  const auto one = [](auto&, std::size_t) { return 1.0; };
  const auto test = [&]<typename R>(R, const char* storage) {
    using S = Sampler<ConstantGaussianLeaf, R>;
    for (const double* offset : {static_cast<const double*>(nullptr),
                                 level.data()}) {
      const std::string model = std::string(storage) +
        (offset == nullptr ? ", fits below 1" : ", fits above 1");
      const std::vector<bool> above = testReachBound<R>(
        model, [&](ext_rng** each) {
        auto s = std::make_unique<S>(
          data.x.data(), data.y.data(), n, p, nullptr, nullptr,
          ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, each);
        if (offset != nullptr) s->setOffset(offset, false);
        return s;
      }, one);
      check(above == std::vector<bool>{offset != nullptr},
            ("the reach's bound: " + model).c_str());
    }
  };
  test(0.0, "fp64");
  test(0.0f, "fp32");

  // a response the offset takes away entirely, over trees not yet back from it:
  // the total is the larger of the two, and the reach is no less
  {
    Sampler<ConstantGaussianLeaf> s(
      data.x.data(), data.y.data(), n, p, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rng);
    Results none;
    s.run(50, 0, none);
    const auto [low, high] = std::minmax_element(data.y.begin(), data.y.end());
    std::vector<double> away(data.y);
    for (double& value : away) value -= 0.5 * (*low + *high);
    s.setOffset(away.data(), false);
    TestPeer::totalFitsReach(s.chain(0), 0) = 0.0;
    s.run(1, 0, none);
    double largest = 0.0;
    for (double value : TestPeer::totalFitsInForest(s.chain(0), 0))
      largest = std::max(largest, std::fabs(value));
    check(largest > halfDigits<double> &&
            TestPeer::totalFitsReach(s.chain(0), 0) == largest,
          "the reach's bound: the reach is no less than the total formed");

    // and one the trees have not caught up with: the response is the larger
    std::vector<double> ahead(n);
    for (std::size_t i = 0; i < n; ++i) ahead[i] = i % 2 == 0 ? 1e3 : -1e3;
    s.setOffset(ahead.data(), false);
    TestPeer::totalFitsReach(s.chain(0), 0) = 0.0;
    s.run(1, 0, none);
    double largestTotal = 0.0, largestResponse = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      largestTotal = std::max(
        largestTotal,
        std::fabs(TestPeer::totalFitsInForest(s.chain(0), 0)[i]));
      largestResponse = std::max(
        largestResponse, std::fabs(TestPeer::workingResponse(s.chain(0))[i]));
    }
    check(largestResponse > largestTotal &&
            TestPeer::totalFitsReach(s.chain(0), 0) == largestResponse,
          "the reach's bound: the reach is no less than the response");

    // trees put in place of others: the reach is that of the new ones alone
    SamplerStateData state;
    s.getState(state);
    TestPeer::totalFitsReach(s.chain(0), 0) = 1e20;
    check(s.setState(state, nullptr) &&
            TestPeer::totalFitsReach(s.chain(0), 0) < 1e3,
          "the reach's bound: a state installed forgets the reach before it");
  }

  // two forests, whose units are one over their largest multipliers
  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<double> z(n);
  for (std::size_t i = 0; i < n; ++i) z[i] = static_cast<double>(i % 2);
  AmplitudeSpec amplitude;
  amplitude.mu.numTrees = 21;
  amplitude.tau.numTrees = 10;
  amplitude.z = z.data();
  const std::vector<bool> above =
    testReachBound<double>("two forests", [&](ext_rng** each) {
    return std::make_unique<S>(data.x.data(), data.y.data(), n, p, nullptr,
                               nullptr, 1.0, 3.0, 0.1, options, amplitude,
                               each);
  }, [](S& s, std::size_t f) {
    double amplitudes[3];
    s.amplitudes(0, amplitudes);
    return f == 0
      ? 1.0 / std::fabs(amplitudes[0])
      : 1.0 / std::max(std::fabs(amplitudes[1]), std::fabs(amplitudes[2]));
  });
  check(above.size() == 2 && !(above[0] && above[1]),
        "the reach's bound, two forests: one is held to its unit");
  ext_rng_destroy(rng);
}

/// An offset of 1e16 at the rows of weight zero alone: the trees and the total
/// at every other row are, bit for bit, those of a sampler without it, the
/// total at the rows out is the trees' sum too, and so it stays once they are
/// back in.
template <typename R>
void testRowsOut(const char* storage) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 12);
  const DoorData data(1, rng);
  constexpr std::size_t n = DoorData::n;
  SamplerOptions options;
  options.numTrees = 21;
  options.numChains = 1;
  options.numThreads = 1;
  std::vector<double> weights(n), far(n), none(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    weights[i] = i % 3 == 0 ? 0.0 : 1.0 + static_cast<double>(i % 2);
    if (i % 3 == 0) far[i] = i % 2 == 0 ? 1e16 : -1e16;
  }
  const auto label = [&](const char* what) {
    return std::string("rows out, ") + storage + ": " + what;
  };
  {
    ext_rng* rngs[2];
    std::unique_ptr<Sampler<ConstantGaussianLeaf, R>> samplers[2];
    for (int which = 0; which < 2; ++which) {
      rngs[which] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[which], 77);
      samplers[which] = std::make_unique<Sampler<ConstantGaussianLeaf, R>>(
        data.x.data(), data.y.data(), n, DoorData::p, nullptr, nullptr,
        ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rngs[which]);
      samplers[which]->setWeights(weights.data());
      samplers[which]->setOffset((which == 0 ? none : far).data(), false);
    }
    auto& plain = samplers[0]->chain(0);
    auto& moved = samplers[1]->chain(0);
    Results results;
    bool sameTrees = true, sameTotals = true, summed = true;
    for (int sweep = 0; sweep < 40; ++sweep) {
      for (auto& each : samplers) each->run(1, 0, results);
      for (std::size_t t = 0; t < options.numTrees; ++t)
        sameTrees = sameTrees &&
          sameBits(TestPeer::muByTree(plain, t), TestPeer::muByTree(moved, t));
      for (std::size_t i = 0; i < n; ++i)
        sameTotals = sameTotals &&
          (weights[i] == 0.0 ||
           TestPeer::totalFitsInForest(plain, 0)[i] ==
             TestPeer::totalFitsInForest(moved, 0)[i]);
      const TotalGap now = totalGap(moved, 0);
      summed = summed &&
        now.gap <= (std::is_same_v<R, float> ? 4e-6 : 1e-12);
    }
    check(sameTrees && sameTotals, label("they move no row in").c_str());
    check(summed, label("the total there is the trees' sum").c_str());
    check(TestPeer::totalFitsResums(plain) == 0 &&
            TestPeer::totalFitsResums(moved) == 40,
          label("only they ask for it, at every sweep").c_str());

    // back in, with what their totals were formed from
    samplers[1]->setWeights(nullptr);
    samplers[1]->setOffset(none.data(), false);
    TestPeer::totalFitsReachOut(moved, 0) = 1e20;
    samplers[1]->run(1, 0, results);
    check(TestPeer::totalFitsResums(moved) == 41 &&
            totalGap(moved, 0).gap == 0.0 &&
            TestPeer::totalFitsReachOut(moved, 0) < 2.0,
          label("back in, they bring the size they had").c_str());

    // two trees whose fits cancel: the total does not show them, and the reach
    // of the sum that is taken must
    for (double& value : TestPeer::muByTree(moved, 0)) value = 0x1p20;
    for (double& value : TestPeer::muByTree(moved, 1)) value = -0x1p20;
    TestPeer::totalFitsReach(moved, 0) = 3.0;
    TestPeer::totalFitsReachOut(moved, 0) = 1e20;
    TestPeer::rebuildTotalFitsOfRowsOut(moved, weights.data());
    check(TestPeer::totalFitsReachOut(moved, 0) == 0x1p20 &&
            TestPeer::totalFitsReach(moved, 0) == 3.0,
          label("their reach is of what their sum was formed of").c_str());
    for (ext_rng* each : rngs) ext_rng_destroy(each);
  }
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
  testReturns();
  testReturnInsideARun();
  testReachBounds();
  testRowsOut<double>("fp64");
  testRowsOut<float>("fp32");
  printf("ok: the total is the trees' sum after a far larger sweep\n");
}
