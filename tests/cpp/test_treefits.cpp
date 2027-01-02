// A tree's fits by row, over every leaf model: what the engine adds to a
// forest's total, takes from it and sums it from off the sweep; and the fits at
// the test rows, gathered through each tree's map of the leaves they reach, at
// every door that can leave a map behind its tree or its rows, and on every
// number of threads.

#include "common.hpp"

#include <chrono>
#include <functional>
#include <initializer_list>
#include <map>
#include <memory>
#include <thread>
#include <type_traits>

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
  std::vector<int> counts;
  std::vector<double> trials;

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
  const std::size_t numDraws = numSamples * sampler.numChains();
  draws.fits.assign(m * results.numReportedLocations * numDraws, 0.0);
  if (m > 0) results.testFits = draws.fits.data();
  if (sampler.chain(0).hasVarianceForest()) {
    draws.variances.assign(m * numDraws, 0.0);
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
  const DoorData few(90, rng);  // and part of one block alone
  const std::size_t covariates[] = {1};
  const std::int8_t directions[] = {1, 0, 0};

  DoorsThatMoved moved;
  SamplerOptions options;
  options.numTrees = 6;
  options.numChains = 1;
  for (std::size_t numThreads : {1, 2}) {
    options.numThreads = numThreads;
    // enough of them that the rows are worth two threads
    options.numTrees = numThreads == 1 ? 6 : 32;
    const std::string threads =
      numThreads == 1 ? "" : ", two threads";
    testLeafDoors<ConstantGaussianLeaf>(data, options, "constant" + threads,
                                        moved);
    SamplerOptions linear = options;
    linear.leafCovariateColumns = covariates;
    linear.numLeafCovariates = 1;
    testLeafDoors<LinearGaussianLeaf>(data, linear, "linear" + threads, moved);
    SamplerOptions variance = options;
    variance.numVarianceTrees = options.numTrees;
    testLeafDoors<ConstantGaussianLeaf>(data, variance,
                                        "variance forest" + threads, moved);
  }
  options.numThreads = 1;
  options.numTrees = 6;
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
  check(TestPeer::testLeafMapBytes(sampler.chain(0)) == 0,
        "test rows: fewer of them give back the room");
  (void) recordTestDraws(sampler, 0, 1);
  check(TestPeer::testLeafMapBytes(sampler.chain(0)) == 20 * 8,
        "test rows: fewer of them take a byte a tree once they are recorded");
  ext_rng_destroy(rng);
}

/// The test rows' maps take no room before a run records the test fits they
/// are for: not for test rows given, nor a run of burn-in, nor one that records
/// no test fit. The mean forest's map and the variance forest's wait each for
/// its own.
void testRowsTakeRoomOnceRecorded() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 8);
  const DoorData data(50, rng);
  SamplerOptions options;
  options.numTrees = 5;
  options.numVarianceTrees = 3;
  options.numChains = 1;
  options.numThreads = 1;
  Sampler<ConstantGaussianLeaf> sampler(
    data.x.data(), data.y.data(), DoorData::n, DoorData::p, nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rng);
  const auto held = [&] {
    return TestPeer::testLeafMapBytes(sampler.chain(0));
  };
  sampler.setTestPredictors(data.xTest.data(), data.numTest);
  std::vector<double> sigma(2), fits(data.numTest);
  Results results;
  results.testFits = fits.data();
  sampler.run(5, 0, results);
  results.testFits = nullptr;
  results.sigma = sigma.data();
  sampler.run(0, 2, results);
  check(held() == 0,
        "test rows: no map of them is held until a run records their fits");
  results.testFits = fits.data();
  sampler.run(0, 1, results);
  check(held() == 5 * data.numTest,
        "test rows: a run that records the mean alone takes the mean's map");
  results.testFits = nullptr;
  results.varianceTestFits = fits.data();
  sampler.run(0, 1, results);
  check(held() == 8 * data.numTest,
        "test rows: a run that records the variance takes the variance's");
  ext_rng_destroy(rng);
}

// ---- the threads the test rows are split over ------------------------------

/// Jobs one after another, of no piece up to more than there are threads, call
/// each piece of the job at hand once and no other.
void testPoolRunsEachPieceOnce() {
  constexpr std::size_t most = 8;
  for (std::size_t numHelpers : {0, 1, 3}) {
    WorkerPool pool(numHelpers);
    std::vector<std::size_t> taken(most, 0);
    bool once = true;
    for (std::size_t job = 1; job <= 10000; ++job) {
      const std::size_t numPieces = job % (most + 1);
      pool.run(numPieces, [&](std::size_t k) { taken[k] += job; });
      for (std::size_t k = 0; k < most; ++k) {
        once = once && taken[k] == (k < numPieces ? job : 0);
        taken[k] = 0;
      }
    }
    check(once, ("worker pool, " + std::to_string(numHelpers) +
                 " helpers: 10000 jobs run each of their pieces once")
                  .c_str());
  }
}

/// Counts a piece of two as begun and waits, 10 seconds at most, for the other,
/// which another thread has then to run.
void awaitBoth(std::atomic<int>& numBegun) {
  ++numBegun;
  const auto deadline =
    std::chrono::steady_clock::now() + std::chrono::seconds(10);
  while (numBegun.load() < 2 && std::chrono::steady_clock::now() < deadline)
    std::this_thread::yield();
}

/// A job of two pieces, each waiting for the other to begin, is run by two
/// threads, and is over once the slower of them is.
void testPoolWaitsForItsHelper() {
  WorkerPool pool(1);
  const auto caller = std::this_thread::get_id();
  std::atomic<int> numBegun(0);
  int ended[2] = {0, 0};
  pool.run(2, [&](std::size_t k) {
    awaitBoth(numBegun);
    if (std::this_thread::get_id() != caller)
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
    ended[k] = 1;
  });
  check(numBegun.load() == 2 && ended[0] == 1 && ended[1] == 1,
        "worker pool: a job ends with the helper that is still at it");
}

/// A Ctrl-C is the calling thread's to take: its helpers block the signal, and
/// it does not.
void testHelpersBlockInterrupt() {
#ifndef _WIN32
  auto isBlocked = []() {
    sigset_t blocked;
    pthread_sigmask(SIG_BLOCK, nullptr, &blocked);
    return sigismember(&blocked, SIGINT) == 1;
  };
  WorkerPool pool(1);
  const auto caller = std::this_thread::get_id();
  std::atomic<int> numBegun(0);
  bool byHelper = false;
  pool.run(2, [&](std::size_t) {
    awaitBoth(numBegun);
    if (std::this_thread::get_id() != caller) byHelper = isBlocked();
  });
  check(byHelper && !isBlocked(),
        "worker pool: an interrupt is blocked in a helper and not in the caller");
#endif
}

/// A caller that has done its piece does its own work while a helper is still at
/// the other.
void testPoolLeavesTheCallerFree() {
  WorkerPool pool(1);
  const auto caller = std::this_thread::get_id();
  std::atomic<int> numBegun(0);
  std::atomic<bool> answered(false);
  bool heard = false;
  pool.run(
    2,
    [&](std::size_t) {
      awaitBoth(numBegun);
      if (std::this_thread::get_id() == caller) return;
      const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(10);
      while (!answered.load() && std::chrono::steady_clock::now() < deadline)
        std::this_thread::yield();
      heard = answered.load();
    },
    [&]() { answered.store(true); });
  check(heard, "worker pool: a caller works while it waits for its helper");
}

/// Runs a job of two pieces, one of them on a helper, and returns how many such
/// jobs that thread has now helped with, 0 where the caller ran both. The count
/// is the thread's own: a thread's id, or a pool's address, may be used again.
int jobsHelped(WorkerPool& pool) {
  const auto caller = std::this_thread::get_id();
  std::atomic<int> numBegun(0);
  int helped = 0;
  pool.run(2, [&](std::size_t) {
    static thread_local int numJobs = 0;
    awaitBoth(numBegun);
    if (std::this_thread::get_id() != caller) helped = ++numJobs;
  });
  return helped;
}

/// A kept pool has the same threads from one job to the next, and others only
/// where their number changes. Asked for more than can be had it leaves the job
/// to its caller, and serves again.
void testPoolIsKept() {
  KeptWorkerPool kept;
  const int first = jobsHelped(kept.withHelpers(1));
  const int second = jobsHelped(kept.withHelpers(1));
  check(first == 1 && second == 2,
        "kept pool: a second job has the first one's thread");
  check(kept.withHelpers(2).numHelpers() == 2 &&
          jobsHelped(kept.withHelpers(1)) == 1,
        "kept pool: another number of helpers makes another pool");
  WorkerPool& refused =
    kept.withHelpers(std::vector<std::thread>().max_size() + 1);
  const auto caller = std::this_thread::get_id();
  int numByCaller = 0;
  refused.run(3, [&](std::size_t) {
    numByCaller += std::this_thread::get_id() == caller;
  });
  check(refused.numHelpers() == 0 && numByCaller == 3 && kept.release() == 0 &&
          jobsHelped(kept.withHelpers(1)) == 1,
        "kept pool: refused its helpers it leaves the job to its caller, and "
        "serves again");
}

/// The number of threads a job is worth, at the edges of its rule.
void testThreadsForWork() {
  check(threadsFor(131039, 1, 4) == 1 && threadsFor(131040, 1, 4) == 2 &&
          threadsFor(196575, 1, 4) == 2 && threadsFor(196576, 1, 4) == 3,
        "threads for work: another for each 65536 rows of a tree, 32 of them "
        "for the tree itself");
  check(threadsFor(131040 / 2 - 16, 2, 4) == 2 &&
          threadsFor(131040 / 2 - 17, 2, 4) == 1,
        "threads for work: the rows count once a tree");
  check(threadsFor(0, 4095, 4) == 1 && threadsFor(0, 4096, 4) == 2,
        "threads for work: a tree of no row costs what 32 rows do");
  check(threadsFor(1u << 30, 200, 4) == 4,
        "threads for work: no more than are allowed");
  check(threadsFor(1u << 30, 200, 0) == 1 && threadsFor(0, 0, 4) == 1,
        "threads for work: one where none is allowed or there is no work");
}

/// The fits at \p numTest test rows are those of one thread to the bit, for a
/// chain and for two at once, each with threads of its own; and forests of 150
/// trees split them over \p worth threads where as many are allowed.
template <typename L>
void testThreadsMoveNoBit(const DoorData& data, std::size_t numTest,
                          std::size_t worth, SamplerOptions options,
                          const std::string& model) {
  options.numTrees = 150;
  std::vector<double> xTest(numTest * DoorData::p);
  for (std::size_t j = 0; j < DoorData::p; ++j)
    std::copy_n(data.xTest.data() + j * data.numTest, numTest,
                xTest.data() + j * numTest);
  for (std::size_t numChains : {1, 2}) {
    options.numChains = numChains;
    TestDraws alone;
    for (std::size_t numThreads = 1; numThreads <= 4; ++numThreads) {
      options.numThreads = numThreads * numChains;
      std::vector<ext_rng*> rngs;
      for (std::size_t c = 0; c < numChains; ++c) {
        rngs.push_back(
          ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
        ext_rng_setSeed(rngs.back(), 20261231u + static_cast<unsigned>(c));
      }
      Sampler<L> sampler(data.x.data(), data.y.data(), DoorData::n, DoorData::p,
                         nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                         0.1, options, rngs.data());
      sampler.setTestPredictors(xTest.data(), numTest);
      const TestDraws draws = recordTestDraws(sampler, 2, 3);
      if (numThreads == 1) alone = draws;
      check(draws.numWorkers == std::min(numThreads, worth) && draws == alone,
            (std::to_string(numTest) + " test rows, " + model + ", " +
             std::to_string(numChains) + " chains: " +
             std::to_string(numThreads) + " threads each give the fits of one")
              .c_str());
      for (ext_rng* rng : rngs) ext_rng_destroy(rng);
    }
  }
}

void testTestRowThreads() {
  testPoolRunsEachPieceOnce();
  testPoolWaitsForItsHelper();
  testPoolLeavesTheCallerFree();
  testHelpersBlockInterrupt();
  testPoolIsKept();
  testThreadsForWork();
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 13);
  const DoorData data(1717, rng);
  ext_rng_destroy(rng);
  const std::size_t covariates[] = {1};
  const SamplerOptions constant;
  SamplerOptions linear, variance;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  variance.numVarianceTrees = 150;
  // either side of each number of rows at which 150 trees are worth another
  // thread, and a number that 4 does not divide
  const struct { std::size_t numTest, worth; } steps[] = {
    {841, 1}, {842, 2}, {1278, 2}, {1279, 3}, {1715, 3}, {1716, 4}, {1717, 4}};
  for (const auto& [numTest, worth] : steps) {
    testThreadsMoveNoBit<ConstantGaussianLeaf>(data, numTest, worth, constant,
                                               "constant");
    testThreadsMoveNoBit<LinearGaussianLeaf>(data, numTest, worth, linear,
                                             "linear");
    testThreadsMoveNoBit<ConstantGaussianLeaf>(data, numTest, worth, variance,
                                               "variance forest");
  }
}

// ---- the sum of the trees every totalFitsSumInterval sweeps ----------------

/// How far forest f's total is from its trees' fits summed in tree order, the
/// largest over the rows: exactly 0 where a sum has just been taken.
template <typename L, typename R>
double totalGap(const Chain<L, R>& chain, std::size_t f) {
  const std::vector<double>& total = TestPeer::totalFitsInForest(chain, f);
  double gap = 0.0;
  for (std::size_t i = 0; i < total.size(); ++i) {
    double sum = 0.0;
    for (std::size_t t = 0; t < chain.numTreesInForest(f); ++t)
      sum += TestPeer::heldTreeFit(chain, f, t, i);
    gap = std::max(gap, std::fabs(total[i] - sum));
  }
  return gap;
}

/// The largest totalGap over a chain's forests, and the smallest.
template <typename L, typename R>
std::pair<double, double> totalGaps(const Chain<L, R>& chain) {
  std::pair<double, double> gaps{0.0, HUGE_VAL};
  for (std::size_t f = 0; f < chain.numForests(); ++f) {
    const double gap = totalGap(chain, f);
    gaps.first = std::max(gaps.first, gap);
    gaps.second = std::min(gaps.second, gap);
  }
  return gaps;
}

/// Offsets of \p size, of either sign by row, or of none.
std::vector<double> farOffset(std::size_t length, double size) {
  std::vector<double> offset(length);
  for (std::size_t i = 0; i < length; ++i)
    offset[i] = size * std::sin(1.0 + static_cast<double>(i));
  return offset;
}

/// A model's sampler a sweep at a time: every forest's total is its trees' sum
/// to the bit after the chain's 100th and 200th sweeps and after no sweep
/// beside them, whatever was fitted in between. A sweep at an offset of 1e16
/// leaves an error past 1e-6 in the total, which is there until the next sum
/// and gone from it on, to within \p rounding; the debug cache check allows for
/// that offset until then and no longer. A coupling that moves its forests'
/// levels after the sum (\p movesLevels) adds to total and leaves apart, so
/// there the sum shows only in what it clears. In single precision
/// (\p sumsFarRows) the far sweep sums every row's trees itself, and leaves no
/// error.
template <typename Make, typename Install>
void testSchedule(const std::string& model, std::size_t offsetLength,
                  double rounding, bool movesLevels, bool sumsFarRows,
                  Make&& make, Install&& install) {
  const auto label = [&](const char* what) {
    return "the total's sums, " + model + ": " + what;
  };
  static_assert(totalFitsSumInterval == 100, "the sweeps below are stated");
  const std::vector<double> far = farOffset(offsetLength, 1e16);
  const std::vector<double> none(offsetLength, 0.0);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261224u);
  {
    auto sampler = make(&rng);
    const auto& chain = sampler->chain(0);
    Results results;
    bool sums = true, onlyThen = true, afterFar = true, recovers = true,
         tightens = true;
    for (std::size_t sweep = 1; sweep <= 210; ++sweep) {
      if (sweep == 130) install(*sampler, far.data());
      if (sweep == 131) install(*sampler, none.data());
      sampler->run(1, 0, results);
      const auto [largest, smallest] = totalGaps(chain);
      if (sweep == 100 || sweep == 200)
        sums = sums && (movesLevels || largest == 0.0);
      if (sweep == 99 || sweep == 101 || sweep == 199 || sweep == 201)
        onlyThen = onlyThen && smallest > 0.0;
      if (sumsFarRows) {
        if (sweep == 130) afterFar = largest == 0.0;
      } else if (sweep == 199) {
        afterFar = largest > 1e-6;
      }
      if (sweep < 130 || sweep >= 200)
        recovers = recovers && largest <= rounding;
      if (sweep == 200 || sweep == 201)
        for (std::size_t f = 0; f < chain.numForests(); ++f)
          tightens = tightens && (TestPeer::responseScaleSeen(chain, f) >
                                  1e6) == (sweep == 200);
    }
    check(sums, label("sweeps 100 and 200 sum every forest's trees").c_str());
    check(onlyThen, label("the sweeps beside them do not").c_str());
    check(afterFar,
          label(sumsFarRows ? "a far sweep sums them too"
                            : "a far sweep's rounding is there until then")
            .c_str());
    check(recovers, label("and gone after it").c_str());
    check(tightens, label("the cache check forgets it then too").c_str());
  }
  ext_rng_destroy(rng);
}

/// A single-precision sampler some of whose rows are off every fit and weigh
/// next to nothing, as where a forest's basis is near 0. The response and the
/// leaf values are in \p unit, a power of two, the rows off the fits at even
/// steps from half of \p far to all of it, on both sides, and the others weigh
/// \p weight. With \p hasBasis the response is in units of 1 and the forest read
/// is the second of two, whose basis is 1 / \p unit in size and of either sign:
/// its leaf values and its residual are then in \p unit.
struct FarRows {
  using Single = Sampler<ConstantGaussianLeaf, float>;
  static constexpr std::size_t n = 1001, p = 3, numTrees = 21, every = 20;
  static constexpr double leafScale = 0.5, sigma = 0.1;
  std::vector<double> x, y, w, totals, sums;
  std::size_t numOff = 0, numPast = 0, numSummed = 0;
  double worst = 0.0;
  bool othersFromResidual = true;

  FarRows(double far, double unit, double weight = 1.0, bool hasBasis = false)
      : x(n * p), y(n), w(n, weight) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 41);
    for (double& v : x) v = ext_rng_simulateContinuousUniform(rng);
    for (std::size_t i = 0; i < n; ++i) y[i] = x[i] - 0.5;
    // a range of 1 about 0, which the chain's own scale then is
    y[1] = -0.5;
    y[2] = 0.5;
    SamplerOptions options;
    options.numTrees = numTrees;
    options.nodeScale = leafScale * unit;
    options.sigmaIsFixed = true;
    std::vector<double> basis(n);
    for (std::size_t i = 0; i < n; ++i)
      basis[i] = (i % 2 == 0 ? 1.0 : -1.0) / unit;
    AmplitudeSpec two;
    two.forests.resize(2);
    two.forests[0].forest.numTrees = 5;
    two.forests[1].forest.numTrees = numTrees;
    two.forests[1].kind = ForestKind::numeric;
    two.forests[1].basis = basis.data();
    for (ForestSpec& forest : two.forests) forest.updateAmplitude = false;
    {
      // the response is mapped as one within range, then put in its unit
      auto sampler = hasBasis
        ? std::make_unique<Single>(x.data(), y.data(), n, p, nullptr, nullptr,
                                   0.1, 3.0, 0.1, options, two, &rng)
        : std::make_unique<Single>(x.data(), y.data(), n, p, nullptr, nullptr,
                                   ResponseFamily::gaussian, 0.1, 3.0, 0.1,
                                   options, &rng);
      if (hasBasis) {
        ForestAmplitudePrior held;
        held.update = false;
        TestPeer::setForestUnits(sampler->chain(0), 1,
                                 leafScale * unit / std::sqrt(21.0), held,
                                 {1.0});
      }
      for (std::size_t i = 0; i < n; i += every) {
        const double size = far * (0.5 + 0.5 * static_cast<double>(i) / n);
        y[i] = i % (2 * every) == 0 ? size : -size;
        w[i] = weight * std::min(1e-6, 1.0 / (far * far));
      }
      const double responseUnit = hasBasis ? 1.0 : unit;
      for (double& v : y) v *= responseUnit;
      sampler->setResponse(y.data(), false);
      sampler->setWeights(w.data());
      sampler->setSigma(sigma * responseUnit);
      Results results;
      sampler->run(30, 0, results);
      auto& chain = sampler->chain(0);
      if (hasBasis)
        read(chain, 1, TestPeer::lastForestResponse(chain).data(), unit);
      else
        read(chain, 0, TestPeer::workingResponse(chain), unit);
    }
    ext_rng_destroy(rng);
  }

  /// The size in \p unit past which a row's residual has its trees summed: 64
  /// prior standard deviations, or where the rounding of 21 trees over 100
  /// sweeps, and of their leaf values, is a twentieth of sigma / sqrt(W).
  double limit(double unit) const {
    double sumWeights = 0.0;
    for (double each : w) sumWeights += each;
    const double rounding =
      std::ldexp(1.0, -24) * std::sqrt(21.0 * 100.0 / 3.0);
    const double byData = 0.05 * sigma / std::sqrt(sumWeights) / rounding -
      leafScale / std::sqrt(21.0);
    return unit * std::min(64.0 * leafScale, byData);
  }

  /// Each row's total beside the sum of its trees in tree order, and whether
  /// the rows within the limit take theirs from the residual.
  template <typename C>
  void read(C& chain, std::size_t f, const double* response, double unit) {
    const double past = limit(unit);
    totals = TestPeer::totalFitsInForest(chain, f);
    sums.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t t = 0; t < numTrees; ++t)
        sums[i] += TestPeer::heldTreeFit(chain, f, t, i);
      const double residual = TestPeer::residual(chain, f)[i];
      const bool isFar = std::fabs(residual) > past;
      numOff += i % every == 0;
      numPast += isFar;
      numSummed += isFar && totals[i] == sums[i];
      if (!isFar)
        othersFromResidual &=
          totals[i] == response[i] - residual +
                         TestPeer::heldTreeFit(chain, f, numTrees - 1, i);
      worst = std::max(worst,
                       std::fabs(totals[i] - sums[i]) / (leafScale * unit));
    }
  }
};

/// In single precision a far row's total is the sum of its trees, whatever the
/// row's distance and the unit it is in, and every other row's is what its own
/// residual leaves it. What makes a row far is its residual, past the smaller
/// of 64 prior standard deviations at k = 1 and what the weights and sigma
/// leave the rounding.
void testFarRowsAreSummed() {
  for (double far : {1e3, 1e5, 1e8}) {
    const FarRows one(far, 1.0);
    const auto label = [&](const char* what) {
      char text[120];
      std::snprintf(text, sizeof text, "far rows at %.0e: %s", far, what);
      return std::string(text);
    };
    check(one.numPast == one.numOff && one.numSummed == one.numOff,
          label("each has the sum of its trees").c_str());
    check(one.othersFromResidual,
          label("no other row's total is moved").c_str());
    check(one.worst < 1e-5, label("no total leaves its trees").c_str());
    for (double unit : {1.0 / 1024.0, 1024.0}) {
      const FarRows scaled(far, unit);
      bool same = true;
      for (std::size_t i = 0; i < FarRows::n; ++i)
        same = same && scaled.totals[i] == unit * one.totals[i];
      check(same, label("the totals scale with the unit").c_str());
    }
  }
  // residuals on both sides of 64 prior standard deviations
  const FarRows byPrior(80.0 * FarRows::leafScale, 1.0);
  check(byPrior.limit(1.0) == 64.0 * FarRows::leafScale &&
          byPrior.numPast > 0 && byPrior.numPast < byPrior.numOff,
        "far rows by the prior: the fixture has rows on both sides of it");
  check(byPrior.numSummed == byPrior.numPast && byPrior.othersFromResidual,
        "far rows by the prior: those past it are summed and no others");
  // and of what the weights leave, here about three leaf scales, so that one
  // more or less moves rows across
  const FarRows byData(1.0, 1.0, 5e4);
  check(byData.limit(1.0) < FarRows::leafScale && byData.numPast > 0 &&
          byData.numPast < byData.numOff,
        "far rows by the data: the fixture has rows on both sides of it");
  check(byData.numSummed == byData.numPast && byData.othersFromResidual,
        "far rows by the data: those past it are summed and no others");
  const FarRows nothingLeft(1.0, 1.0, 1e8);
  check(nothingLeft.limit(1.0) < 0.0 && nothingLeft.numSummed == FarRows::n,
        "far rows by the data: where it leaves nothing every row is summed");
  // the weights are the forest's own, in its units: the response's in their
  // place would sum every row
  const FarRows underBasis(1.0, 1024.0, 5e4, true);
  check(underBasis.numPast > 0 && underBasis.numPast < underBasis.numOff,
        "far rows of a forest with a basis: the fixture has rows on both sides");
  check(underBasis.numSummed == underBasis.numPast &&
          underBasis.othersFromResidual,
        "far rows of a forest with a basis: those past the limit are summed "
        "and no others");
  printf("ok: single precision sums the trees of far rows\n");
}

/// The options every sampler below starts from: one chain of 21 trees.
SamplerOptions sumOptions() {
  SamplerOptions options;
  options.numTrees = 21;
  options.numChains = 1;
  options.numThreads = 1;
  return options;
}

/// testSchedule over the leaf models, both storages, a variance forest and the
/// two couplings.
void testSchedules() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 5);
  const DoorData data(1, rng);
  constexpr std::size_t n = DoorData::n, p = DoorData::p;
  const std::size_t covariates[] = {1};
  const std::int8_t directions[] = {1, 0, 0};
  const auto testLeaf = [&]<typename L, typename R>(
                          std::type_identity<Sampler<L, R>>,
                          const SamplerOptions& options, const char* model,
                          double rounding) {
    testSchedule(
      model, n, rounding, false, std::is_same_v<R, float>,
      [&](ext_rng** each) {
        return std::make_unique<Sampler<L, R>>(
          data.x.data(), data.y.data(), n, p, nullptr, nullptr,
          ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, each);
      },
      [](auto& s, const double* offset) { s.setOffset(offset, false); });
  };
  const SamplerOptions plain = sumOptions();
  testLeaf(std::type_identity<Sampler<ConstantGaussianLeaf>>(), plain,
           "constant", 1e-12);
  testLeaf(std::type_identity<Sampler<ConstantGaussianLeaf, float>>(), plain,
           "constant, fp32", 1e-5);
  SamplerOptions monotone = plain;
  monotone.monotoneDirections = directions;
  testLeaf(std::type_identity<Sampler<MonotoneConstantGaussianLeaf>>(),
           monotone, "monotone", 1e-12);
  SamplerOptions linear = plain;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  testLeaf(std::type_identity<Sampler<LinearGaussianLeaf>>(), linear, "linear",
           1e-12);
  SamplerOptions variance = plain;
  variance.numVarianceTrees = 5;
  testLeaf(std::type_identity<Sampler<ConstantGaussianLeaf>>(), variance,
           "variance forest", 1e-12);

  std::vector<double> z(n);
  for (std::size_t i = 0; i < n; ++i) z[i] = static_cast<double>(i % 2);
  AmplitudeSpec amplitude;
  amplitude.mu.numTrees = 21;
  amplitude.tau.numTrees = 10;
  amplitude.z = z.data();
  testSchedule(
    "two forests", n, 1e-12, false, false,
    [&](ext_rng** each) {
      return std::make_unique<ConstantLeafSampler>(
        data.x.data(), data.y.data(), n, p, nullptr, nullptr, 1.0, 3.0, 0.1,
        plain, amplitude, each);
    },
    [](auto& s, const double* offset) { s.setOffset(offset, false); });

  MultinomialSpec multinomial;
  multinomial.numCategories = 3;
  multinomial.counts = data.counts.data();
  multinomial.trials = data.trials.data();
  multinomial.forest.numTrees = 21;
  testSchedule(
    "multinomial", 3 * n, 1e-12, true, false,
    [&](ext_rng** each) {
      return std::make_unique<ConstantLeafSampler>(data.x.data(), n, p, plain,
                                                   multinomial, each);
    },
    [](auto& s, const double* offset) { s.setCategoryOffset(offset); });
  ext_rng_destroy(rng);
}

/// A constant-leaf sampler of \p numChains chains on generators of its own.
struct SeededSampler {
  std::vector<ext_rng*> rngs;
  std::unique_ptr<ConstantLeafSampler> sampler;

  SeededSampler(const DoorData& data, std::size_t numChains,
                std::size_t numThreads, unsigned seed) {
    SamplerOptions options = sumOptions();
    options.numChains = numChains;
    options.numThreads = numThreads;
    for (std::size_t c = 0; c < numChains; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), seed + static_cast<unsigned>(c));
    }
    sampler = std::make_unique<ConstantLeafSampler>(
      data.x.data(), data.y.data(), DoorData::n, DoorData::p, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, rngs.data());
  }
  ~SeededSampler() {
    sampler.reset();
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }

  void run(std::size_t numSweeps) {
    Results none;
    sampler->run(numSweeps, 0, none);
  }
  /// Every chain's total and sigma, chain after chain.
  std::vector<double> values() const {
    std::vector<double> all;
    for (std::size_t c = 0; c < rngs.size(); ++c) {
      const auto& total = TestPeer::totalFitsInForest(sampler->chain(c), 0);
      all.insert(all.end(), total.begin(), total.end());
      all.push_back(sampler->chain(c).sigma());
    }
    return all;
  }
};

/// The count is the chain's: the runs its sweeps are cut into and the threads
/// they are given move no bit, and an offset put in from the sweep hook at
/// every sweep leaves it alone. A state set starts it again, its trees summed
/// as they go in, so two samplers given one state agree to the bit wherever
/// each was before; the chain the state was read from, which kept its rounding
/// and its count, agrees with them to rounding.
void testCountIsTheChains() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 9);
  const DoorData data(1, rng);
  ext_rng_destroy(rng);

  SeededSampler whole(data, 2, 1, 31), single(data, 2, 1, 31),
    threaded(data, 2, 2, 31);
  whole.run(230);
  for (int sweep = 0; sweep < 230; ++sweep) single.run(1);
  for (std::size_t numSweeps : {70, 95, 65}) threaded.run(numSweeps);
  check(sameBits(whole.values(), single.values()),
        "the total's sums: one run is its sweeps run one by one");
  check(sameBits(whole.values(), threaded.values()),
        "the total's sums: runs of other lengths on two threads are the same");

  SeededSampler hooked(data, 1, 1, 52);
  const std::vector<double> offset = farOffset(DoorData::n, 0.1);
  auto install = [&](ChainView& view, std::size_t, std::size_t, bool) {
    view.setOffsetHoldingScale(offset.data());
    return false;
  };
  Results none;
  hooked.sampler->run(99, 0, none, {}, sweepHookOf(install));
  const bool apart = totalGap(hooked.sampler->chain(0), 0) > 0.0;
  hooked.sampler->run(1, 0, none, {}, sweepHookOf(install));
  check(apart && totalGap(hooked.sampler->chain(0), 0) == 0.0,
        "the total's sums: an offset installed at every sweep's hook moves "
        "none");

  SamplerStateData state;
  whole.sampler->getState(state);
  SeededSampler fresh(data, 2, 1, 77), used(data, 2, 1, 78);
  used.run(37);
  check(fresh.sampler->setState(state, nullptr) &&
          used.sampler->setState(state, nullptr) &&
          totalGap(fresh.sampler->chain(1), 0) == 0.0,
        "the total's sums: a state set sums the trees");
  fresh.run(99);
  used.run(99);
  const bool before = totalGap(fresh.sampler->chain(1), 0) > 0.0;
  fresh.run(1);
  used.run(1);
  check(before && totalGap(fresh.sampler->chain(1), 0) == 0.0,
        "the total's sums: the first after a state set is at its 100th sweep");
  fresh.run(50);
  used.run(50);
  whole.run(150);
  const std::vector<double> continued = whole.values(),
                            restored = fresh.values();
  check(sameBits(restored, used.values()),
        "the total's sums: two samplers given one state draw the same");
  double off = 0.0;
  for (std::size_t i = 0; i < restored.size(); ++i)
    off = std::max(off, std::fabs(restored[i] - continued[i]));
  check(off < 1e-9,
        "the total's sums: the chain a state was read from draws what the "
        "restored one does, to rounding");
}

/// Growing sweeps, whose number has no part in the count, leave the trees' sum
/// each time.
void testGrowingSweepsSum() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 10);
  const DoorData data(1, rng);
  ext_rng_destroy(rng);
  SeededSampler grown(data, 1, 1, 41);
  grown.sampler->growFromRoot(3);
  check(totalGap(grown.sampler->chain(0), 0) == 0.0,
        "the total's sums: a growing sweep sums the trees");
}

/// A negative binomial shape near 0 puts the working response of a row of
/// count 0 near its inverse, so a sweep there sums the trees itself; one at an
/// ordinary shape leaves them to the count.
void testShapeNearZeroSums() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 11);
  const DoorData data(1, rng);
  std::vector<double> counts(DoorData::n, 0.0);
  for (std::size_t i = 0; i < DoorData::n; i += 40) counts[i] = 3.0;
  for (const double shape : {1e-9, 1.0}) {
    SamplerOptions options = sumOptions();
    options.shape = shape;
    ConstantLeafSampler sampler(data.x.data(), counts.data(), DoorData::n,
                                DoorData::p, nullptr, nullptr,
                                ResponseFamily::nbinom, 1.0, 3.0, 1.0, options,
                                &rng);
    Results none;
    bool sums = true, leaves = true;
    for (int sweep = 0; sweep < 20; ++sweep) {
      sampler.run(1, 0, none);
      const double gap = totalGap(sampler.chain(0), 0);
      sums = sums && gap == 0.0;
      leaves = leaves && gap > 0.0;
    }
    check(shape < 1e-6 ? sums : leaves,
          shape < 1e-6 ? "the total's sums: a shape near 0 sums at every sweep"
                       : "the total's sums: an ordinary shape does not");
  }
  ext_rng_destroy(rng);
}

/// An offset of 1e16 at the rows of weight zero alone: through two sums, the
/// trees, sigma and the total at every other row are, bit for bit, those of a
/// sampler without it, for one forest and for two.
template <typename R>
void testRowsOut(const char* storage) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 12);
  const DoorData data(1, rng);
  ext_rng_destroy(rng);
  constexpr std::size_t n = DoorData::n;
  using S = Sampler<ConstantGaussianLeaf, R>;
  std::vector<double> weights(n), far(n), none(n, 0.0), z(n);
  for (std::size_t i = 0; i < n; ++i) {
    weights[i] = i % 3 == 0 ? 0.0 : 1.0 + static_cast<double>(i % 2);
    if (i % 3 == 0) far[i] = i % 2 == 0 ? 1e16 : -1e16;
    z[i] = static_cast<double>(i % 2);
  }
  AmplitudeSpec amplitude;
  amplitude.mu.numTrees = 21;
  amplitude.tau.numTrees = 10;
  amplitude.z = z.data();
  const SamplerOptions options = sumOptions();
  for (std::size_t numForests = 1; numForests <= 2; ++numForests) {
    ext_rng* rngs[2];
    std::unique_ptr<S> samplers[2];
    for (int which = 0; which < 2; ++which) {
      rngs[which] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[which], 77);
      samplers[which] = numForests == 1
        ? std::make_unique<S>(data.x.data(), data.y.data(), n, DoorData::p,
                              nullptr, nullptr, ResponseFamily::gaussian, 1.0,
                              3.0, 0.1, options, &rngs[which])
        : std::make_unique<S>(data.x.data(), data.y.data(), n, DoorData::p,
                              nullptr, nullptr, 1.0, 3.0, 0.1, options,
                              amplitude, &rngs[which]);
      samplers[which]->setWeights(weights.data());
      samplers[which]->setOffset((which == 0 ? none : far).data(), false);
    }
    const auto& plain = samplers[0]->chain(0);
    const auto& moved = samplers[1]->chain(0);
    Results results;
    bool same = true;
    for (int sweep = 0; sweep < 210; ++sweep) {
      for (auto& each : samplers) each->run(1, 0, results);
      same = same && plain.sigma() == moved.sigma();
      for (std::size_t f = 0; f < numForests; ++f)
        for (std::size_t i = 0; i < n; ++i) {
          if (weights[i] == 0.0) continue;
          same = same &&
            TestPeer::totalFitsInForest(plain, f)[i] ==
              TestPeer::totalFitsInForest(moved, f)[i];
          for (std::size_t t = 0; t < plain.numTreesInForest(f); ++t)
            same = same && TestPeer::heldTreeFit(plain, f, t, i) ==
                TestPeer::heldTreeFit(moved, f, t, i);
        }
    }
    check(same,
          (std::string("the total's sums, rows out, ") + storage +
           (numForests == 1 ? ", one forest" : ", two forests") +
           ": a value there moves no row in")
            .c_str());
    for (auto& each : samplers) each.reset();
    for (ext_rng* each : rngs) ext_rng_destroy(each);
  }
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

  testOffTheSweep<ConstantGaussianLeaf>(plain, "constant");
  testOffTheSweep<ConstantGaussianLeaf, float>(plain, "constant, fp32");
  testOffTheSweep<MonotoneConstantGaussianLeaf>(monotone, "monotone");
  testOffTheSweep<LinearGaussianLeaf>(linear, "linear");
  printf("ok: a tree's fits off the sweep, over every leaf model\n");
  testTestRowMaps();
  testFirstMissingValues();
  testNewRowsKeepTheRoom();
  testRowsTakeRoomOnceRecorded();
  printf("ok: the test rows' maps, at every door that can change them\n");
  testTestRowThreads();
  printf("ok: the test rows split over threads\n");
  testSchedules();
  testFarRowsAreSummed();
  testCountIsTheChains();
  testGrowingSweepsSum();
  testShapeNearZeroSums();
  testRowsOut<double>("fp64");
  testRowsOut<float>("fp32");
  printf("ok: a forest's trees are summed again every 100 sweeps\n");
}
