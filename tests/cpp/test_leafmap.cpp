// The map of the leaf each row is in (leaf_map.hpp): a byte a row a tree until
// a tree passes 256 nodes. A chain draws the same at either width, and every
// route that installs a tree too large for a byte widens the map first. The
// limit is lowered to see small trees do it; allocations refused there are
// test_alloc.cpp's.

#include "common.hpp"

#include <array>
#include <functional>
#include <memory>

namespace {

/// The leaf rows i of tree t is put in below: every id up to \p numNodes.
std::size_t leafAt(std::size_t t, std::size_t i, std::size_t numNodes) {
  return (31 * t + i) % numNodes;
}

/// Whether \p map has each row of 3 trees where leafAt puts it.
bool mapHolds(const LeafMap& map, std::size_t numNodes) {
  bool same = true;
  for (std::size_t t = 0; t < 3; ++t)
    for (std::size_t i = 0; i < map.numRows(); ++i)
      same = same && map.at(t, i) == leafAt(t, i, numNodes);
  return same;
}

/// The byte holds 256 nodes, the widening keeps every row's leaf and happens
/// once, and new rows keep the width.
void testTheMap() {
  constexpr std::size_t numRows = 1003, numTrees = 3;
  LeafMap map;
  map.reset(numRows, numTrees);
  check(TestPeer::leafMapBytes(map) == numRows * numTrees,
        "a leaf map: a byte a row a tree");
  const auto fill = [&](std::size_t numNodes) {
    map.withRows([&](const auto& rowsOf) {
      for (std::size_t t = 0; t < numTrees; ++t) {
        const RecordLeaf record{rowsOf(t)};
        for (std::size_t i = 0; i < numRows; ++i) {
          const index_t row = static_cast<index_t>(i);
          record(static_cast<std::int32_t>(leafAt(t, i, numNodes)), &row, 1);
        }
      }
    });
  };
  map.provideFor(256);
  check(map.holds(256) && !map.holds(257) && !TestPeer::leafMapIsWide(map),
        "a leaf map: a byte names 256 nodes and no more");
  fill(256);
  check(mapHolds(map, 256), "a leaf map: every node a byte names is read back");
  map.provideFor(257);
  check(map.holds(257) && TestPeer::leafMapIsWide(map) &&
          TestPeer::leafMapBytes(map) == 4 * numRows * numTrees,
        "a leaf map: four bytes a row a tree past 256 nodes");
  check(mapHolds(map, 256), "a leaf map: widening moves no row");
  fill(1000);
  map.provideFor(3);
  check(mapHolds(map, 1000), "a leaf map: every node four bytes name is read "
                             "back, and a small tree does not narrow it");
  map.reset(numRows / 2, numTrees);
  check(TestPeer::leafMapIsWide(map) && map.numRows() == numRows / 2 &&
          mapHolds(map, 1),
        "a leaf map: new rows start in node 0 at the width there was");
}

/// The leaves of a batch's rows, read as this machine reads them and as a
/// big-endian one does, are those read a row at a time, up to the last row the
/// map has.
void testTheBatch() {
  std::vector<ByteLeaf> leaves(259);
  for (std::size_t i = 0; i < leaves.size(); ++i)
    leaves[i] = static_cast<ByteLeaf>((67 * i + 5) % 256);
  const LeafOfRow leafOf{leaves.data()};
  const auto agree = [&]<std::size_t Width, std::endian order>() {
    bool same = true;
    for (std::size_t first = 0; first + Width <= leaves.size(); ++first) {
      const auto batch = leafOf.template overBatch<Width, order>(first);
      for (std::size_t i = first; i < first + Width; ++i)
        same = same && batch(i) == static_cast<std::size_t>(leaves[i]);
    }
    return same;
  };
  check(agree.operator()<4, std::endian::native>() &&
          agree.operator()<8, std::endian::native>() &&
          agree.operator()<4, std::endian::big>() &&
          agree.operator()<8, std::endian::big>(),
        "a leaf map: a batch's leaves are its rows', in either byte order");
}

/// Two uniform predictors and a response both of them move, and as many rows
/// to replace them with and to test at.
struct Rows {
  std::size_t n;
  std::vector<double> x, y, weights, moved, test;

  Rows(std::size_t numRows, ext_rng* rng)
    : n(numRows), x(2 * numRows), y(numRows), weights(numRows),
      moved(2 * numRows), test(2 * numRows) {
    for (double& v : x) v = ext_rng_simulateContinuousUniform(rng);
    for (double& v : test) v = ext_rng_simulateContinuousUniform(rng);
    for (std::size_t i = 0; i < n; ++i) {
      y[i] = std::sin(9.0 * x[i]) + (x[n + i] < 0.4 ? -1.0 : 1.0) +
        0.1 * ext_rng_simulateStandardNormal(rng);
      weights[i] = 0.5 + ext_rng_simulateContinuousUniform(rng);
      moved[i] = 0.9 * x[i] + 0.1 * x[n + i];
      moved[n + i] = x[n + i];
    }
  }
};

/// A sampler with the generators it draws from.
template <typename S>
struct Owned {
  std::vector<ext_rng*> rngs;
  std::unique_ptr<S> sampler;

  Owned() = default;
  Owned(Owned&&) = default;
  ~Owned() {
    sampler.reset();
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }
  S* operator->() const { return sampler.get(); }
  S& operator*() const { return *sampler; }
};

/// A sampler over \p rows whose maps take four bytes from the first tree of
/// more than \p maxByteNodes nodes.
template <typename S>
Owned<S> samplerWith(const Rows& rows, SamplerOptions options,
                     std::size_t maxByteNodes, const double* weights = nullptr) {
  Owned<S> made;
  for (std::size_t c = 0; c < options.numChains; ++c) {
    made.rngs.push_back(
      ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
    ext_rng_setSeed(made.rngs.back(), static_cast<std::uint32_t>(701 + c));
  }
  made.sampler = std::make_unique<S>(
    rows.x.data(), rows.y.data(), rows.n, 2, nullptr, weights,
    ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, made.rngs.data());
  made.sampler->setTestPredictors(rows.test.data(), rows.n);
  for (std::size_t c = 0; c < options.numChains; ++c)
    TestPeer::setMaxByteNodes(made.sampler->chain(c), maxByteNodes);
  return made;
}

/// How many of the sampler's maps take four bytes, of how many.
struct Widths {
  std::size_t numWide = 0, numMaps = 0;
};
template <typename S>
Widths widthsOf(S& sampler) {
  Widths widths;
  for (std::size_t c = 0; c < sampler.numChains(); ++c)
    TestPeer::eachLeafMap(sampler.chain(c), [&](LeafMap& map) {
      widths.numWide += TestPeer::leafMapIsWide(map) ? 1 : 0;
      ++widths.numMaps;
    });
  return widths;
}

/// Whether every row, training and test, is where its map says.
template <typename S>
bool everyMapHolds(S& sampler) {
  bool hold = true;
  for (std::size_t c = 0; c < sampler.numChains(); ++c)
    hold = hold && TestPeer::treesRouteTheirRows(sampler.chain(c)) &&
      TestPeer::testLeavesHold(sampler.chain(c));
  return hold;
}

/// A run's fits at the training and the test rows, a sweep at a time.
template <typename S>
std::vector<double> recordRun(S& sampler, std::size_t numSweeps) {
  const std::size_t numDraws = numSweeps * sampler.numChains();
  const std::size_t numRows = sampler.numObservations();
  const std::size_t numTestRows = sampler.data().numTestObservations;
  std::vector<double> train(numDraws * numRows), test(numDraws * numTestRows),
    variances;
  Results results;
  results.trainingFits = train.data();
  results.testFits = test.data();
  if (sampler.chain(0).hasVarianceForest()) {
    variances.resize(numDraws * numTestRows);
    results.varianceTestFits = variances.data();
  }
  sampler.run(0, numSweeps, results);
  train.insert(train.end(), test.begin(), test.end());
  train.insert(train.end(), variances.begin(), variances.end());
  return train;
}

/// What can install trees, move them or give them other rows.
template <typename S>
struct Route {
  const char* name;
  std::function<void(S&)> take;
  /// Whether it can leave a tree with more nodes than it had.
  bool grows;
};

template <typename S>
std::vector<Route<S>> routesOver(const Rows& rows,
                                 const SamplerStateData& grown) {
  std::vector<Route<S>> routes = {
    {"sweeps", [](S& s) { (void) recordRun(s, 25); }, true},
    {"a prior draw of the trees", [](S& s) { s.sampleTreesFromPrior(); }, true},
    {"an install of a state",
     [&](S& s) {
       check(s.setState(grown, nullptr), "leaf maps: the state installs");
     },
     true},
    {"a warm start",
     [&](S& s) {
       std::vector<std::pair<std::size_t, int>> live;
       for (std::size_t c = 0; c < s.numChains(); ++c) live.push_back({c, -1});
       check(s.installForests(grown, live, rows.x.data()) ==
               WarmStartResult::ok,
             "leaf maps: the warm start installs");
     },
     true},
    {"new predictors",
     [&](S& s) { (void) s.setPredictor(rows.moved.data(), true, false); },
     false},
    {"new predictors and grids",
     [&](S& s) { (void) s.setPredictor(rows.x.data(), true, true); }, false},
    {"new data",
     [&](S& s) {
       (void) s.setData(rows.moved.data(), rows.y.data(), rows.n, nullptr,
                        nullptr, rows.x.data(), rows.n);
     },
     false},
    {"fewer rows",
     [&](S& s) {
       std::vector<double> x(rows.n);
       const std::size_t half = rows.n / 2;
       for (std::size_t i = 0; i < half; ++i) {
         x[i] = rows.x[i];
         x[half + i] = rows.x[rows.n + i];
       }
       (void) s.setData(x.data(), rows.y.data(), half, nullptr, nullptr,
                        x.data(), half);
     },
     false}};
  return routes;
}

/// The same draws whether a map takes a byte throughout, widens midway or
/// takes four bytes from the start, over every route in turn.
template <typename S>
void testWidthsAgree(SamplerOptions options, bool weighted, const char* name) {
  const auto label = [&](const std::string& what) {
    return "leaf maps, " + std::string(name) + ": " + what;
  };
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261226);
  const Rows rows(403, rng);
  ext_rng_destroy(rng);
  options.numTrees = 9;
  options.numChains = 2;
  options.numThreads = 2;
  const double* weights = weighted ? rows.weights.data() : nullptr;
  auto narrow = samplerWith<S>(rows, options, 256, weights);
  auto midway = samplerWith<S>(rows, options, 8, weights);
  auto wide = samplerWith<S>(rows, options, 0, weights);
  const std::size_t numMaps = widthsOf(*wide).numMaps;
  check(widthsOf(*narrow).numWide == 0 && widthsOf(*midway).numWide == 0 &&
          widthsOf(*wide).numWide == numMaps,
        label("the widths to start with").c_str());

  SamplerStateData grown;
  {
    auto donor = samplerWith<S>(rows, options, 256, weights);
    (void) recordRun(*donor, 30);
    donor->getState(grown);
  }
  for (const Route<S>& route : routesOver<S>(rows, grown)) {
    SamplerStateData states[3];
    std::vector<double> fits[3];
    S* const samplers[] = {&*narrow, &*midway, &*wide};
    bool hold = true;
    for (int k = 0; k < 3; ++k) {
      route.take(*samplers[k]);
      hold = hold && everyMapHolds(*samplers[k]);
      fits[k] = recordRun(*samplers[k], 3);
      samplers[k]->getState(states[k]);
    }
    check(hold, label(std::string(route.name) +
                      ": every row is where its map says").c_str());
    check(sameBits(fits[0], fits[2]) && sameBits(fits[1], fits[2]) &&
            statesIdentical(states[0], states[2]) &&
            statesIdentical(states[1], states[2]),
          label(std::string(route.name) + ": the same draws at every width")
            .c_str());
  }
  check(widthsOf(*narrow).numWide == 0 &&
          widthsOf(*midway).numWide == numMaps,
        label("the widths to end with").c_str());
}

/// Each route that can give a tree more nodes widens the maps of a sampler of
/// single leaves that it leaves with a split, and those alone.
template <typename S>
void testEveryRouteWidens(SamplerOptions options, const char* name) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261227);
  const Rows rows(200, rng);
  ext_rng_destroy(rng);
  options.numTrees = 6;
  options.numChains = 2;
  options.numThreads = 1;
  SamplerStateData grown;
  {
    auto donor = samplerWith<S>(rows, options, 256);
    (void) recordRun(*donor, 30);
    donor->getState(grown);
  }
  std::vector<Route<S>> routes = routesOver<S>(rows, grown);
  if (options.numLeafCovariates == 0)
    routes.push_back(
      {"a grow from the root", [](S& s) { s.growFromRoot(2); }, true});
  for (const Route<S>& route : routes) {
    if (!route.grows) continue;
    auto sampler = samplerWith<S>(rows, options, 2);
    route.take(*sampler);
    const bool held = everyMapHolds(*sampler);
    (void) recordRun(*sampler, 1);
    const Widths widths = widthsOf(*sampler);
    check(held && everyMapHolds(*sampler) && widths.numWide == widths.numMaps,
          ("leaf maps, " + std::string(name) + ": widened by " + route.name)
            .c_str());
  }
}

/// Appends to \p tree, in preorder, the full subtree of \p depth levels of
/// splits over a cell of the grid, each split the middle cut of the columns in
/// turn. The cell holds cuts [first[j], last[j]) of column j.
void appendFullSubtree(const ColumnStore& data, std::size_t depth,
                       std::array<std::size_t, 2> first,
                       std::array<std::size_t, 2> last,
                       std::vector<FlatNode>& tree) {
  tree.emplace_back();
  if (depth == 0) return;
  const std::size_t j = depth % 2, middle = (first[j] + last[j]) / 2;
  tree.back().variable = static_cast<std::int32_t>(j);
  setFlatKind(tree.back(), FlatKind::ordinal);
  tree.back().value = data.cutPoints[j][middle];
  std::array<std::size_t, 2> lastLeft = last, firstRight = first;
  lastLeft[j] = middle;
  firstRight[j] = middle + 1;
  appendFullSubtree(data, depth - 1, first, lastLeft, tree);
  appendFullSubtree(data, depth - 1, firstRight, last, tree);
}

/// A tree of 511 nodes beside a small one, at the limit a sampler has: the
/// forest's map widens by itself, names the nodes past 256, and gives the
/// draws four bytes from the start give.
void testLargeTree() {
  using S = Sampler<ConstantGaussianLeaf>;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261228);
  const Rows rows(6000, rng);
  ext_rng_destroy(rng);
  SamplerOptions options;
  options.numTrees = 2;
  options.numChains = 1;
  options.numThreads = 1;
  options.base = 0.999;
  options.power = 0.05;
  auto bytes = samplerWith<S>(rows, options, 256);
  auto wide = samplerWith<S>(rows, options, 0);
  SamplerStateData large;
  bytes->getState(large);
  std::vector<FlatNode>& tree = large.chains[0].forests[0].trees[0];
  tree.clear();
  const ColumnStore& data = bytes->data();
  appendFullSubtree(data, 8, {0, 0}, {data.numCuts[0], data.numCuts[1]}, tree);
  check(tree.size() == 511 && restoresExactly(*bytes, large) &&
          restoresExactly(*wide, large),
        "leaf maps: a state with a tree of 511 nodes installs");
  std::size_t largest = 0;
  for (std::size_t i = 0; i < rows.n; ++i)
    largest = std::max<std::size_t>(largest,
                                    TestPeer::leafOf(bytes->chain(0), 0)[i]);
  check(largest > 255 && everyMapHolds(*bytes),
        "leaf maps: a row past node 256 is where its map says");
  const std::vector<double> drawn = recordRun(*bytes, 5);
  check(bytes->chain(0).tree(0).nodes.size() > 256 &&
          sameBits(drawn, recordRun(*wide, 5)) && everyMapHolds(*bytes) &&
          widthsOf(*bytes).numWide == widthsOf(*bytes).numMaps,
        "leaf maps: a tree of more than 256 nodes draws the same at the width "
        "it takes as at four bytes from the start");
}

}  // namespace

void runLeafMapTests() {
  testTheMap();
  testTheBatch();
  const std::size_t covariates[] = {1};
  const std::int8_t directions[] = {1, 0};
  const SamplerOptions plain;
  SamplerOptions variance;
  variance.numVarianceTrees = 5;
  SamplerOptions monotone;
  monotone.monotoneDirections = directions;
  SamplerOptions linear;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  testWidthsAgree<Sampler<ConstantGaussianLeaf>>(plain, false, "constant");
  testWidthsAgree<Sampler<ConstantGaussianLeaf>>(plain, true,
                                                 "constant, weighted");
  testWidthsAgree<Sampler<ConstantGaussianLeaf, float>>(plain, true,
                                                        "constant, fp32");
  testWidthsAgree<Sampler<ConstantGaussianLeaf>>(variance, false,
                                                 "variance forest");
  testWidthsAgree<Sampler<MonotoneConstantGaussianLeaf>>(monotone, false,
                                                         "monotone");
  testWidthsAgree<Sampler<LinearGaussianLeaf>>(linear, false, "linear");
  testEveryRouteWidens<Sampler<ConstantGaussianLeaf>>(plain, "constant");
  testEveryRouteWidens<Sampler<ConstantGaussianLeaf>>(variance,
                                                      "variance forest");
  testEveryRouteWidens<Sampler<MonotoneConstantGaussianLeaf>>(monotone,
                                                              "monotone");
  testEveryRouteWidens<Sampler<LinearGaussianLeaf>>(linear, "linear");
  testLargeTree();
  printf("ok: the map of each row's leaf, in one byte and in four\n");
}
