// Component tests for grow-from-root (grow.hpp + Chain::growForestFromRoot):
// seeded determinism and the documented per-node draw count, the well-formed /
// legal-chain-state invariants of a grown tree, the categorical rules it now
// places and their gauge, the rows an enumerated cut candidate's likelihood
// covers on a column with missing values, the distribution the categorical
// root draw realizes in both enumeration branches and the closed-form mass
// invariant behind it, the 1 + A coins a categorical rule assembly spends, the
// column taken by unequal weights where one is used up, and grow-then-MH
// continuation through a live sampler.
#include "common.hpp"

#include <ctime>
#include <numeric>

namespace {

// deterministic grows allocate nodes in the same order, so the arenas compare
// index by index
bool treeStructureEqual(const Tree& a, const Tree& b) {
  if (a.nodes.size() != b.nodes.size()) return false;
  for (size_t i = 0; i < a.nodes.size(); ++i) {
    const Node& x(a.nodes[i]);
    const Node& y(b.nodes[i]);
    if (x.leftChild != y.leftChild || x.parent != y.parent) return false;
    if (!x.isBottom() &&
        (x.rule.variableIndex != y.rule.variableIndex || x.rule.bits != y.rule.bits))
      return false;
  }
  return true;
}

// every node the recursion draws at has positive prior growth probability; on a
// no-missing, all-ordinal build there are no missing coins and no categorical
// orientation or absent-position coins, so this is the exact uniform count
size_t positiveGrowthNodeCount(const Tree& tree, const ColumnStore& store,
                               const CGMTreePrior& prior) {
  size_t count = 0;
  for (size_t i = 0; i < tree.nodes.size(); ++i)
    if (prior.growthProbability(tree, store,
                                static_cast<int32_t>(i)) > 0.0)
      ++count;
  return count;
}

/// growTreeFromRoot() from a single leaf whose sums are taken, every row put
/// where the grown tree has it.
void growFromRoot(const ColumnStore& store, const CGMTreePrior& prior,
                  const ConstantGaussianLeaf& leaf, ext_rng* rng,
                  RowedTree& tree, const double* y, const double* weights,
                  double k, double sigma, GrowScratch& scratch) {
  MappedRows& rows = tree.rows();
  rows.choose(tree, 0);
  index_t* const list = rows.split(store, tree);
  growTreeFromRoot(store, prior, leaf, rng, tree, 0, list,
                   rowScratch(store.numObservations).spare(), y, weights, k,
                   sigma, scratch);
  tree.keep(store);
}

void growOnce(const ColumnStore& store, const CGMTreePrior& prior,
              const ConstantGaussianLeaf& leaf, ext_rng* rng, RowedTree& tree,
              const double* y, size_t n) {
  tree.initialize(n);
  tree.sumLeavesUnder(0, y, nullptr);
  GrowScratch scratch;
  growFromRoot(store, prior, leaf, rng, tree, y, nullptr, 2.0, 0.9,
                   scratch);
}

void makeStepData(std::vector<double>& x, std::vector<double>& y, size_t n) {
  x.resize(n);
  y.resize(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    y[i] = (x[i] < 0.4 ? -2.0 : (x[i] < 0.7 ? 0.5 : 3.0)) + 0.1 * (runif01() - 0.5);
  }
}

void testDeterminismAndDrawCount() {
  const size_t n = 300;
  std::vector<double> x, y;
  makeStepData(x, y, n);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 50));
  check(store.hasMissing[0] == 0 && store.types[0] == ColumnKind::numeric,
        "no-missing, all-ordinal build for the draw-count census");

  CGMTreePrior prior;  // base 0.95, power 2
  ConstantGaussianLeaf leaf{0.5};

  RowedTree treeA, treeB, treeC;

  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng* rngC = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rngA, 20260710u);
  ext_rng_setSeed(rngB, 20260710u);
  ext_rng_setSeed(rngC, 99u);

  growOnce(store, prior, leaf, rngA, treeA, y.data(), n);
  growOnce(store, prior, leaf, rngB, treeB, y.data(), n);
  growOnce(store, prior, leaf, rngC, treeC, y.data(), n);

  check(treeStructureEqual(treeA, treeB),
        "same seed grows the same tree (determinism)");
  check(treeA.nodes.size() > 1, "the strong signal grows past the root");

  // exact draw count: replay the census many continuous uniforms on a fresh
  // generator and confirm it reaches the same serialized state as the grow.
  // One uniform per positive-growth node is the WHOLE count only because this
  // fixture spends no post-draw coin of either kind
  size_t expectedDraws = positiveGrowthNodeCount(treeA, store, prior);
  ext_rng* replay = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(replay, 20260710u);
  for (size_t d = 0; d < expectedDraws; ++d)
    (void) ext_rng_simulateContinuousUniform(replay);

  size_t len = ext_rng_getSerializedStateLength(rngA);
  std::vector<unsigned char> stateGrow(len), stateReplay(len);
  ext_rng_writeSerializedState(rngA, stateGrow.data());
  ext_rng_writeSerializedState(replay, stateReplay.data());
  check(stateGrow == stateReplay,
        "grow spends exactly one uniform per positive-growth node");

  ext_rng_destroy(rngA);
  ext_rng_destroy(rngB);
  ext_rng_destroy(rngC);
  ext_rng_destroy(replay);
  printf("ok: grow determinism and draw count\n");
}

void testVetoDrawsNothing() {
  const size_t n = 40;
  std::vector<double> x(n), y(n);
  for (size_t i = 0; i < n; ++i) { x[i] = runif01(); y[i] = runif01(); }
  ColumnStore store;
  built(store.build(x.data(), n, 1, 20));

  // base 0 -> growthProbability is zero at every node, so the root draws
  // nothing and stays a single leaf
  CGMTreePrior prior;
  prior.base = 0.0;
  ConstantGaussianLeaf leaf{0.5};

  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 7u);
  size_t len = ext_rng_getSerializedStateLength(rng);
  std::vector<unsigned char> before(len), after(len);
  ext_rng_writeSerializedState(rng, before.data());

  GrowScratch scratch;
  growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, 2.0, 0.9,
                   scratch);
  ext_rng_writeSerializedState(rng, after.data());

  check(tree.hasSingleNode(), "a growth-vetoed root stays a leaf");
  check(before == after, "a growth-vetoed node draws nothing");

  ext_rng_destroy(rng);
  printf("ok: grow veto draws nothing\n");
}

void testGrownTreeWellFormed() {
  const size_t n = 400;
  std::vector<double> x, y;
  makeStepData(x, y, n);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 40));

  CGMTreePrior prior;
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 123u);
  growOnce(store, prior, leaf, rng, tree, y.data(), n);
  ext_rng_destroy(rng);

  check(tree.nodes.size() > 1, "the tree grew");
  check(tree.bottomNodesAreOccupied(), "no grown leaf is empty (occupancy)");

  // partitions cover all observations exactly once and every ordinal rule is in
  // gauge (its split index within the ancestor-constrained interval)
  std::vector<int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  size_t covered = 0;
  bool occupied = true;
  for (int32_t b : bottoms) {
    covered += tree.at(b).numObservations;
    occupied &= tree.at(b).numObservations > 0;
  }
  check(covered == n && occupied, "leaves partition every observation");

  std::vector<int32_t> internal;
  tree.fillNotBottom(0, internal);
  bool inGauge = true;
  for (int32_t node : internal) {
    int32_t var = tree.at(node).rule.variableIndex;
    int32_t left, right;
    tree.splitInterval(store, node, var, &left, &right);
    int32_t split = tree.at(node).rule.splitIndex();
    inGauge &= split >= left && split <= right;
  }
  check(inGauge, "every grown ordinal rule is in gauge");

  printf("ok: grown tree well-formed\n");
}

// The same legality contract, DEEP and on a missing-bearing column. Below the
// root a node's non-missing members are routinely one-sided at some cut, which
// is the branch the shallow fixtures never reach: the scan must sentinel BOTH
// directions there, since a candidate scoring a rule outside the ancestor
// interval is drawable and would place a rule the gauge rejects and a child the
// occupancy rule forbids.
void testDeepGrowWithMissing() {
  // a saved snapshot of the shared runif01 stream keeps the seed-pinned suites
  // downstream of this TU bitwise intact
  uint64_t savedRngState = rngState;
  const size_t n = 400;
  std::vector<double> x(n), y(n);
  size_t numMissing = 0;
  for (size_t i = 0; i < n; ++i) {
    bool isMissing = i % 7 == 0;
    x[i] = isMissing ? std::nan("") : runif01();
    // the missing rows carry their own level, so routing them is worth doing
    // and the grown trees keep splitting on the column
    y[i] = (isMissing ? 3.0 : 2.0 * x[i]) + 0.2 * (runif01() - 0.5);
    numMissing += isMissing ? 1 : 0;
  }
  ColumnStore store;
  built(store.build(x.data(), n, 1, 50));
  check(store.hasMissing[0] == 1 && numMissing > 0,
        "the deep-grow fixture's only column carries missing values");

  CGMTreePrior prior;
  prior.power = 0.5;  // shallow decay: the grows run deep
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20260824u);

  size_t numNodes = 0, numInternal = 0, maxDepth = 0;
  bool legal = true, inGauge = true;
  std::vector<int32_t> bottoms, internal;
  for (int iteration = 0; iteration < 300; ++iteration) {
    growOnce(store, prior, leaf, rng, tree, y.data(), n);
    numNodes += tree.nodes.size();
    bottoms.clear();
    tree.fillBottom(0, bottoms);
    size_t covered = 0;
    for (int32_t b : bottoms) {
      covered += tree.at(b).numObservations;
      legal &= tree.at(b).numObservations > 0 && tree.at(b).sumWeights > 0.0;
    }
    legal &= covered == n && tree.bottomNodesAreOccupied();
    internal.clear();
    tree.fillNotBottom(0, internal);
    numInternal += internal.size();
    for (int32_t node : internal) {
      int32_t var = tree.at(node).rule.variableIndex;
      int32_t left, right;
      tree.splitInterval(store, node, var, &left, &right);
      int32_t split = tree.at(node).rule.splitIndex();
      inGauge &= split >= left && split <= right;
      size_t depth = static_cast<size_t>(tree.depthOf(node));
      if (depth > maxDepth) maxDepth = depth;
    }
  }
  ext_rng_destroy(rng);

  check(numInternal > 300 && maxDepth >= 3,
        "the deep-grow probe reaches nodes below the root");
  check(legal, "every deeply grown tree is a legal chain state");
  check(inGauge,
        "every deeply grown ordinal rule sits inside its ancestor interval");

  rngState = savedRngState;
  printf("ok: deep grow on a missing-bearing column (%zu nodes, %zu rules, "
         "depth %zu)\n", numNodes, numInternal, maxDepth);
}

// Has row 0 of factor column j, which holds \p held, hold each level in turn
// and then its own again: every level has been seen, so that rules part it, and
// one that no other row has is absent from every node.
void showEveryLevel(ColumnStore& store, size_t j, double held) {
  for (uint32_t c = 0; c < store.categoryCounts[j]; ++c)
    store.setCell(0, j, static_cast<double>(c));
  store.setCell(0, j, held);
}

// The v1 "categorical predictors are never split here" contract, inverted: a
// categorical column is scanned and split like any other. The fixture keeps the
// signal ORDINAL, so categorical rules appear only because they carry their
// family's prior mass - the weaker and more informative direction. Every one
// must be in gauge (nonzero, a strict subset of the node's reachable set,
// unequal to it) so buildFromFlat would accept the grown tree.
void testCategoricalSplits() {
  const size_t n = 300;
  const uint32_t numLevels = 5, numObserved = 4;
  // column 0 categorical, column 1 ordinal with the signal
  std::vector<double> x(n * 2), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % numObserved);
    x[i + n] = runif01();
    y[i] = (x[i + n] < 0.5 ? -2.0 : 2.0) + 0.1 * (runif01() - 0.5);
  }
  ColumnKind types[] = {ColumnKind::categorical, ColumnKind::numeric};
  // one level that a row has had and none has: reachable everywhere, present
  // nowhere, so A = 1 at the root and the absent-position coin runs
  uint32_t categoryCounts[] = {numLevels, 0};
  ColumnStore store;
  built(store.build(x.data(), n, 2, 20, false, types, nullptr, 0, categoryCounts));
  showEveryLevel(store, 0, x[0]);
  check(store.categoryCounts[0] == numLevels && !store.columnIsPooled(0),
        "the categorical fixture declares five inline levels");

  CGMTreePrior prior;
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 555u);
  GrowScratch scratch;

  size_t numCategorical = 0, numGrown = 0, absentRight = 0, absentSeen = 0;
  bool inGauge = true, occupied = true, everOrdinal = false;
  for (int iter = 0; iter < 200; ++iter) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, 2.0,
                     0.9, scratch);
    occupied &= tree.bottomNodesAreOccupied();
    std::vector<int32_t> internal;
    tree.fillNotBottom(0, internal);
    if (!internal.empty()) ++numGrown;
    for (int32_t node : internal) {
      if (tree.at(node).rule.variableIndex != 0) { everOrdinal = true; continue; }
      ++numCategorical;
      uint64_t mask = tree.at(node).rule.categoryDirections();
      uint64_t reachable = tree.reachableCategories(store, node, 0);
      inGauge &= mask != 0 && (mask & ~reachable) == 0 && mask != reachable;
      if ((reachable >> (numLevels - 1)) & 1ull) {
        ++absentSeen;  // the level in no row, drawn by its own coin
        if ((mask >> (numLevels - 1)) & 1ull) ++absentRight;
      }
    }
  }
  ext_rng_destroy(rng);

  check(numGrown > 0 && everOrdinal, "the ordinal signal grew the tree");
  check(numCategorical > 0,
        "grow-from-root places categorical rules (the v1 contract inverted)");
  check(inGauge, "every grown categorical mask is in gauge");
  check(occupied, "categorical grow keeps every leaf occupied");
  check(absentSeen > 0 && absentRight > 0 && absentRight < absentSeen,
        "an absent reachable category is drawn, not pinned to one side");

  printf("ok: grow categorical splits (%zu rules over %zu grown trees)\n",
         numCategorical, numGrown);
}

// The pooled tier: past 63 categories a mask no longer fits the rule word, so
// grow allocates it in the tree's own pool and writes it through
// mutableMaskWordsFor. Same gauge, read through reachableCategoryWords. Its
// missing pseudo-category sits at position K rather than 63, and the fixture
// leaves categories reachable but ABSENT at every node, so the absent-position
// coins run.
void testPooledCategoricalGrow() {
  // a private generator and a saved global-rng snapshot keep the shared stream
  // (and the seed-pinned suites that follow) bitwise intact
  uint64_t savedRngState = rngState;
  rngState = 31415u;
  const size_t n = 420;
  const uint32_t numLevels = 70, numObserved = 60;
  std::vector<double> x(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % numObserved);
    y[i] = (i % numObserved < 30 ? -1.5 : 1.5) + 0.1 * (runif01() - 0.5);
  }
  x[5] = std::nan("");
  ColumnKind types[] = {ColumnKind::categorical};
  // ten levels are in no row now, so they are reachable but absent at every
  // node and their coins really run
  uint32_t categoryCounts[] = {numLevels};
  ColumnStore store;
  built(store.build(x.data(), n, 1, 10, false, types, nullptr, 0, categoryCounts));
  showEveryLevel(store, 0, x[0]);
  check(store.columnIsPooled(0) && store.hasMissing[0] == 1 &&
          store.categoryCounts[0] == numLevels,
        "the wide fixture pools its mask and carries a missing value");

  CGMTreePrior prior;
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 8080u);
  GrowScratch scratch;
  size_t numWords = maskWordsForCount(numLevels);
  std::vector<uint64_t> reachable(numWords);

  size_t numRules = 0, absentRight = 0, absentSeen = 0;
  bool inGauge = true, occupied = true;
  for (int iter = 0; iter < 40; ++iter) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, 2.0,
                     0.9, scratch);
    occupied &= tree.bottomNodesAreOccupied();
    std::vector<int32_t> internal;
    tree.fillNotBottom(0, internal);
    for (int32_t node : internal) {
      ++numRules;
      const uint64_t* mask = tree.maskWordsFor(tree.at(node).rule);
      tree.reachableCategoryWords(store, node, 0, reachable);
      inGauge &= !maskIsZero(mask, numWords) &&
                 maskIsSubsetOf(mask, reachable.data(), numWords) &&
                 !maskEquals(mask, reachable.data(), numWords);
      // the levels in no row: a coin each, so both directions appear
      for (uint32_t c = numObserved; c < numLevels; ++c)
        if (maskTestBit(reachable.data(), c)) {
          ++absentSeen;
          if (maskTestBit(mask, c)) ++absentRight;
        }
    }
  }
  ext_rng_destroy(rng);

  check(numRules > 0, "the pooled column grows past the root");
  check(inGauge, "every grown pooled mask is in gauge");
  check(occupied, "pooled grow keeps every leaf occupied");
  check(absentSeen > 0 && absentRight > 0 && absentRight < absentSeen,
        "absent reachable categories are drawn, not pinned to one side");

  rngState = savedRngState;
  printf("ok: grow pooled categorical (%zu rules)\n", numRules);
}

// grow in place through a live sampler, then confirm the forest is a legal
// chain state MH continues from with coherent fits
void testGrowThenContinue(ext_rng* rng) {
  const size_t n = 250;
  std::vector<double> x, f;
  makeMutationData(x, f, n);

  SamplerOptions options;
  options.numTrees = 20;
  options.nodeScale = 3.0;
  ConstantLeafSampler sampler(x.data(), f.data(), n, 2, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);

  sampler.chain(0).growForestFromRoot(3);

  bool occupied = true, grew = false;
  for (size_t t = 0; t < options.numTrees; ++t) {
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
    grew |= sampler.chain(0).tree(t).nodes.size() > 1;
  }
  check(occupied, "grown forest has no empty leaves");
  check(grew, "grow produced structure");

  std::vector<double> total = forestTotals(sampler, 0);
  bool finiteTotal = true;
  for (double v : total) finiteTotal &= std::isfinite(v);
  check(finiteTotal, "grown forest total fits are finite");
  check(std::isfinite(sampler.chain(0).sumOfSquaredResiduals()),
        "grown forest residual is finite");

  // the exact MH sweeps own the forest from here
  std::vector<double> trainingFits(n * 5);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(0, 5, results);
  bool finite = true;
  for (double v : trainingFits) finite &= std::isfinite(v);
  check(finite, "MH continues from the grown forest with finite fits");

  bool stillOccupied = true;
  for (size_t t = 0; t < options.numTrees; ++t)
    stillOccupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(stillOccupied, "post-continuation forest stays occupied");

  printf("ok: grow then continue\n");
}

// grow-from-root is a FIFTH split generator (design "Containment"); it routes
// availability through collectAvailableVariables, so it is correct-by-
// construction ONCE the predicate carries the constraint - but that must be
// named and tested. Under a max-order cap + a forbidden pair, every grown tree
// must satisfy the whole-subtree feasibility walk and honor the order cap.
void testGrowHonorsInteraction() {
  // a private generator and a saved global-rng snapshot keep the shared stream
  // (and the seed-pinned suites that follow) bitwise intact
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 4242);
  std::uint64_t savedRngState = rngState;
  rngState = 271828u;
  const size_t n = 400, p = 4;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < p; ++j)
      x[i + j * n] = static_cast<double>((i * (2 * j + 1) + j) % 13) / 13.0;
    // a multi-way signal so the free grow would reach for several variables
    y[i] = (x[i] > 0.5 ? 1.0 : -1.0) + (x[i + n] > 0.5 ? 0.7 : -0.7) +
           (x[i + 2 * n] > 0.5 ? 0.5 : -0.5) + 0.1 * (runif01() - 0.5);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 12));

  size_t forbiddenPair[] = {0, 1};       // x0 and x1 may not co-occur
  InteractionConstraint constraint;
  constraint.build(p, 2, forbiddenPair, 1);  // max.order 2 AND forbid(x0, x1)

  CGMTreePrior prior;
  prior.base = 0.95;
  prior.power = 1.5;  // encourage deeper trees so the cap actually bites
  ConstantGaussianLeaf leaf{0.5};

  RowedTree tree;
  bool allFeasible = true, everSplit = false, everDeep = false;
  for (int iter = 0; iter < 400; ++iter) {
    tree.initialize(n);
    tree.setInteractionConstraint(&constraint);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    GrowScratch scratch;
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, 2.0,
                     0.5, scratch);
    allFeasible &= tree.interactionSubtreeIsValid(0);
    everSplit |= !tree.at(0).isBottom();
    if (tree.nodes.size() > 3) everDeep = true;
  }
  tree.setInteractionConstraint(nullptr);
  check(allFeasible, "grow-from-root: every grown tree is interaction-feasible");
  check(everSplit && everDeep,
        "grow-from-root: the constrained grow still builds non-trivial trees");
  ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: grow-from-root honors the interaction predicate\n");
}

// ---------------------------------------------------------------------------
// What an enumerated cut candidate stands for on a column with missing values,
// and which rows its likelihood covers.
//
// Under MIA a rule routes a missing row by its own missing direction, so a
// candidate's two children partition the WHOLE member set - the same set the
// no-split term covers. growTreeFromRoot therefore enumerates both directions
// of every cut wherever a node holds missing members, scores each with those
// rows in the child it names, gives each CGM's mass for ONE rule, and spends no
// post-draw coin. This measures that the realized distribution is really so, by
// comparing three distributions over the outcome space {no-split} U {(cut,
// missing side)}:
//
//   exact    all 2 * numCuts rules enumerated separately, each carrying its own
//            likelihood with the missing rows PLACED on the side its rule
//            names. This is the distribution the CGM prior and the leaf
//            marginal define, reconstructed here from the raw fixture and not
//            from the kernel, and it is what the kernel must realize. Support:
//            every cut of these fixtures is occupancy-nonempty (asserted
//            below), so the enumeration is the whole rule set here; where a
//            cut's non-missing members are one-sided the scan sentinels both
//            its directions and the kernel's support is the smaller one
//            (test_scan.cpp pins the pairing).
//   dropped  each cut's two rules sharing one likelihood that omits the missing
//            rows while the no-split term counts them - the convention the scan
//            implemented until this fix, and the arm the realized draws must
//            REJECT.
//   halved   dropped with a candidate carrying the mass of ONE of its two rules
//            while standing for both, the convention that shipped before
//            2026-08-12; kept as a second arm the realized draws must reject.
//
// Decision rule, fixed before the run: chi-square goodness of fit at
// alpha = 1e-3, df = cells - 1, over 2e5 grows per fixture. Realized root rules
// matching the exact distribution while REJECTING both others confirms that a
// candidate covers its missing rows; matching the dropped distribution instead
// would mean the scan is skipping them again. The exact distribution's own
// draws are the calibration control and must not reject.
//
// The fixture is swept in the quantity the defect is monotone in: the missing
// rows' weighted sum of squared responses. At zero the dropped distribution is
// off only by the child precision those rows never inflated - the floor - and
// the two distributions sit a total variation of ~0.017 apart; at 32 the
// omitted sum of squares no longer cancels split-against-no-split and the
// distance is ~0.59. The realized distribution must sit at the exact
// distribution at BOTH ends, the dose-response curve being what tells a
// scoring fix from a coincidence at one fixture.

// deterministic fixture noise from a local counter generator, so the fixture
// disturbs neither the shared ext_rng stream nor the global rngState the
// seed-pinned suites depend on
double fixtureUniform(std::uint64_t& state) {
  state = state * 6364136223846793005ull + 1442695040888963407ull;
  return static_cast<double>((state >> 11) & ((1ull << 53) - 1)) *
         (1.0 / 9007199254740992.0);
}

double totalVariation(const std::vector<double>& p,
                      const std::vector<double>& q) {
  double distance = 0.0;
  for (size_t i = 0; i < p.size(); ++i) distance += std::fabs(p[i] - q[i]);
  return 0.5 * distance;
}

// One fixture of the sweep: build it, reconstruct the three distributions,
// grow 2e5 roots against it, and check the realized frequencies.
// `missingResponse` is the common response the missing rows carry, so their
// weighted sum of squares is numMissing * missingResponse^2 - the dose.
double measureOrdinalMissingDistribution(double missingResponse,
                                         size_t numDraws, double alpha) {
  const size_t n = 64, numMissing = 8;
  const double k = 2.0, sigma = 0.9;
  double residualVariance = sigma * sigma;

  std::vector<double> x(n), y(n);
  std::uint64_t generator = 20260812u;
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 5);
    y[i] = 0.6 * (2.0 * fixtureUniform(generator) - 1.0);  // no signal
  }
  for (size_t m = 0; m < numMissing; ++m) {
    x[m * (n / numMissing)] = std::nan("");
    y[m * (n / numMissing)] = missingResponse;
  }

  ColumnStore store;
  built(store.build(x.data(), n, 1, 4));
  size_t numCuts = store.numCuts[0];
  check(store.hasMissing[0] == 1,
        "the measured fixture's only splittable column carries missing values");
  check(numCuts == 4, "the measured fixture has four ordinal cuts");

  // the node's suffstats, per code and over the missing rows
  const xint_t* codes = store.column(0);
  std::vector<ConstantLeafScanBin> bins(numCuts + 1);
  ConstantLeafScanBin missing, nodeTotal, observedTotal;
  double missingSumWeightedSquares = 0.0;
  for (size_t i = 0; i < n; ++i) {
    nodeTotal.addObservation(1.0, y[i]);
    if (codes[i] == naCode) {
      missing.addObservation(1.0, y[i]);
      missingSumWeightedSquares += y[i] * y[i];
    } else {
      bins[codes[i]].addObservation(1.0, y[i]);
    }
  }
  for (const ConstantLeafScanBin& bin : bins) observedTotal.addBin(bin);
  check(missing.count == static_cast<double>(numMissing),
        "every missing row reaches the node as naCode");

  CGMTreePrior prior;
  prior.power = 8.0;  // depth-1 growth ~ 0.004: the root draw is the measurement
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  double growth = prior.growthProbability(tree, store, 0);
  double logGrowth = std::log(growth);
  // CGM's uniform over the 2 * numCuts rules of a missing-bearing column: ONE
  // rule's mass, which is what a candidate carries now that the two directions
  // are separate candidates
  double logRule = -std::log(static_cast<double>(2 * numCuts));

  auto marginal = [&](const ConstantLeafScanBin& bin) {
    return leaf.logIntegratedLikelihood(k, residualVariance, bin.sumWeights,
                                        bin.sumWeightedResponse);
  };

  size_t numCells = 1 + 2 * numCuts;
  std::vector<double> logExact(numCells), logDropped(numCells);
  std::vector<double> logHalved(numCells);
  double noSplit = std::log(1.0 - growth) + marginal(nodeTotal);
  logExact[0] = logDropped[0] = logHalved[0] = noSplit;

  ConstantLeafScanBin left;
  for (size_t cut = 0; cut < numCuts; ++cut) {
    left.addBin(bins[cut]);
    ConstantLeafScanBin right;
    right.count = observedTotal.count - left.count;
    right.sumWeights = observedTotal.sumWeights - left.sumWeights;
    right.sumWeightedResponse =
      observedTotal.sumWeightedResponse - left.sumWeightedResponse;
    check(left.count > 0.0 && right.count > 0.0,
          "every cut of the measured fixture is occupancy-nonempty");
    double dropped = marginal(left) + marginal(right);
    for (size_t side = 0; side < 2; ++side) {
      ConstantLeafScanBin exactLeft(left), exactRight(right);
      (side == 0 ? exactLeft : exactRight).addBin(missing);
      size_t cell = 1 + 2 * cut + side;
      logExact[cell] =
        logGrowth + logRule + marginal(exactLeft) + marginal(exactRight);
      logDropped[cell] = logGrowth + logRule + dropped;
      logHalved[cell] = logGrowth + logRule + dropped - std::log(2.0);
    }
  }

  std::vector<double> exact(normalizedFromLogWeights(logExact));
  std::vector<double> dropped(normalizedFromLogWeights(logDropped));
  std::vector<double> halved(normalizedFromLogWeights(logHalved));

  // realized root rules: the shipped kernel, then draws from the exact one
  std::vector<double> shippedCounts(numCells, 0.0), exactCounts(numCells, 0.0);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20260812u);
  GrowScratch scratch;
  for (size_t draw = 0; draw < numDraws; ++draw) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, k,
                     sigma, scratch);
    size_t cell = 0;
    if (!tree.at(0).isBottom())
      cell = 1 + 2 * static_cast<size_t>(tree.at(0).rule.splitIndex()) +
             (tree.at(0).rule.missingGoesRight() ? 1u : 0u);
    shippedCounts[cell] += 1.0;
  }
  for (size_t draw = 0; draw < numDraws; ++draw)
    exactCounts[ext_rng_drawFromDiscreteDistribution(rng, exact.data(),
                                                     numCells)] += 1.0;
  ext_rng_destroy(rng);

  double total = static_cast<double>(numDraws);
  double df = static_cast<double>(numCells - 1);
  double x2ShippedVsExact = chiSquareStatistic(shippedCounts, exact, total);
  double x2ShippedVsDropped = chiSquareStatistic(shippedCounts, dropped, total);
  double x2ShippedVsHalved = chiSquareStatistic(shippedCounts, halved, total);
  double x2ExactVsExact = chiSquareStatistic(exactCounts, exact, total);
  auto pValue = [df](double statistic) {
    return chiSquareUpperTail(statistic, df);
  };
  double minExpected = total;
  for (double probability : exact)
    minExpected = std::min(minExpected, total * probability);
  double distance = totalVariation(dropped, exact);

  printf("  missing rows carrying sum w y^2 = %.1f, %zu cells, df %.0f, "
         "%zu grows\n", missingSumWeightedSquares, numCells, df, numDraws);
  printf("    no-split probability: exact %.5f dropped %.5f halved %.5f, "
         "realized %.5f\n", exact[0], dropped[0], halved[0],
         shippedCounts[0] / total);
  printf("    chi2 shipped draws vs exact distribution    %.2f (p %.3g)\n",
         x2ShippedVsExact, pValue(x2ShippedVsExact));
  printf("    chi2 shipped draws vs dropped distribution  %.2f (p %.3g)\n",
         x2ShippedVsDropped, pValue(x2ShippedVsDropped));
  printf("    chi2 shipped draws vs halved distribution   %.2f (p %.3g)\n",
         x2ShippedVsHalved, pValue(x2ShippedVsHalved));
  printf("    chi2 exact draws vs exact distribution      %.2f (p %.3g)\n",
         x2ExactVsExact, pValue(x2ExactVsExact));
  printf("    total variation dropped-exact %.5f; smallest expected cell "
         "%.0f\n", distance, minExpected);

  check(minExpected >= 100.0,
        "every cell of the exact distribution is measurable at this draw "
        "count");
  // the calibration control: the chi-square is calibrated at this cell count
  // and draw count
  check(pValue(x2ExactVsExact) >= alpha,
        "the exact distribution's own draws match it (chi-square "
        "calibration)");
  // the measurement: a candidate carries its missing rows into the child its
  // own direction names, so the realized distribution is the exact
  // distribution on the full rule set and neither of the distributions that
  // drop those rows from a split likelihood
  check(pValue(x2ShippedVsExact) >= alpha,
        "realized root rules match the exact distribution over the enumerated "
        "rules");
  check(pValue(x2ShippedVsDropped) < alpha,
        "the realized distribution is not the one that drops the missing rows "
        "from a split likelihood");
  check(pValue(x2ShippedVsHalved) < alpha,
        "the realized distribution is not the one that also halves the "
        "candidate to one of its two rules");
  return distance;
}

void testOrdinalMissingRowsAreRouted() {
  const size_t numDraws = 200000;
  const double alpha = 1e-3;
  printf("  ordinal missing-row routing, swept in the omitted sum of squares\n");
  double floorDistance =
    measureOrdinalMissingDistribution(0.0, numDraws, alpha);
  double loadedDistance =
    measureOrdinalMissingDistribution(2.0, numDraws, alpha);
  // the dose-response the defect was monotone in, pinned at both ends: the
  // dropped distribution's distance from the exact one is the missing rows'
  // never- inflated child precision at the floor and grows with their weighted
  // sum of squares, while the realized distribution sits on the exact one
  // throughout
  checkNear(floorDistance, 0.01691, 1e-3,
            "the dropped distribution's floor is the child precision those "
            "rows never inflated");
  checkNear(loadedDistance, 0.59012, 1e-3,
            "the dropped distribution's distance grows with the missing rows' "
            "weighted sum of squares");
  printf("ok: grow ordinal missing rows routed into a named child\n");
}

// ---------------------------------------------------------------------------
// What a categorical candidate carries, and where the orientation coin puts it.
//
// At P = R - every declared category present at the node - with no missing
// values the enumerated candidate set covers the WHOLE categorical rule space:
// the counter emits each unordered partition of the present set exactly once,
// the orientation coin picks between that partition's two direction masks, and
// no reachable position is left absent to need a coin of its own. The realized
// root rule must then follow the ideal distribution
//
//   no-split   (1 - growth) L(node)
//   mask m     growth / (2^R - 2) * L(left of m) L(right of m)
//
// whose rule factor is the CGM prior's OWN uniform over the non-degenerate
// direction assignments, written here from that definition rather than from
// categoricalGroupLogProbability, and whose likelihood is exact - unlike the
// ordinal path a categorical scan drops no member. One statistic falsifies the
// group mass (it sets the split-to-no-split odds), the orientation coin (a
// partition's two masks must appear equally often) and any disagreement
// between the candidate that was SCORED and the mask that was ASSEMBLED.

// per-category (count, sum w, sum wz) over the raw rows, plus the node total
void categoryBinsFromRaw(const ColumnStore& store, size_t variable,
                         const double* y, size_t n,
                         std::vector<ConstantLeafScanBin>& bins,
                         ConstantLeafScanBin& total) {
  bins.assign(static_cast<size_t>(store.categoryCounts[variable]),
              ConstantLeafScanBin{});
  for (size_t i = 0; i < n; ++i) {
    bins[store.codeAt(variable, i)].addObservation(1.0, y[i]);
    total.addObservation(1.0, y[i]);
  }
}

void testCategoricalExactDrawDistribution() {
  const size_t n = 64, numDraws = 200000;
  const std::uint32_t numLevels = 4;
  const double alpha = 1e-3, k = 2.0, sigma = 0.9;
  double residualVariance = sigma * sigma;

  std::vector<double> x(n), y(n);
  std::uint64_t generator = 20260813u;
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % numLevels);
    // a mild per-category shift: enough that the seven partitions carry
    // visibly different weight, so a scrambled decode would show; not so much
    // that a cell's expected count stops supporting the chi-square
    y[i] = 0.3 * (x[i] - 1.5) + 1.2 * (fixtureUniform(generator) - 0.5);
  }
  ColumnKind types[] = {ColumnKind::categorical};
  ColumnStore store;
  built(store.build(x.data(), n, 1, 10, false, types));
  check(store.categoryCounts[0] == numLevels && store.hasMissing[0] == 0 &&
          !store.columnIsPooled(0),
        "the exact-branch fixture is one inline four-level column, no missing");

  CGMTreePrior prior;
  prior.power = 8.0;  // depth-1 growth ~ 0.004: the root draw is the measurement
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  check(std::popcount(tree.reachableCategories(store, 0, 0)) ==
          static_cast<int>(numLevels),
        "every declared category reaches the root, so P = R and A = 0");

  std::vector<ConstantLeafScanBin> bins;
  ConstantLeafScanBin nodeTotal;
  categoryBinsFromRaw(store, 0, y.data(), n, bins, nodeTotal);
  auto marginal = [&](const ConstantLeafScanBin& bin) {
    return leaf.logIntegratedLikelihood(k, residualVariance, bin.sumWeights,
                                        bin.sumWeightedResponse);
  };

  // cell 0 is no-split, cell m the direction mask m over 1 .. 2^R - 2. The
  // one predictor is the only available one, so the split-variable factor is
  // log 1 and does not appear.
  double growth = prior.growthProbability(tree, store, 0);
  size_t numCells = (static_cast<size_t>(1) << numLevels) - 1;
  std::vector<double> logWeight(numCells, 0.0);
  logWeight[0] = std::log(1.0 - growth) + marginal(nodeTotal);
  double logRule =
    -std::log(std::pow(2.0, static_cast<double>(numLevels)) - 2.0);
  for (size_t mask = 1; mask < numCells; ++mask) {
    ConstantLeafScanBin left, right;
    for (std::uint32_t c = 0; c < numLevels; ++c)
      (((mask >> c) & 1u) != 0 ? right : left).addBin(bins[c]);
    logWeight[mask] =
      std::log(growth) + logRule + marginal(left) + marginal(right);
  }
  std::vector<double> dist(normalizedFromLogWeights(logWeight));

  std::vector<double> counts(numCells, 0.0), control(numCells, 0.0);
  size_t offGauge = 0;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20260813u);
  GrowScratch scratch;
  for (size_t draw = 0; draw < numDraws; ++draw) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, k,
                     sigma, scratch);
    size_t cell = 0;
    if (!tree.at(0).isBottom()) {
      std::uint64_t mask = tree.at(0).rule.categoryDirections();
      if (mask == 0 || mask >= numCells) ++offGauge;
      else cell = static_cast<size_t>(mask);
    }
    counts[cell] += 1.0;
  }
  // the calibration control: the distribution's own draws, same cell and count
  for (size_t draw = 0; draw < numDraws; ++draw)
    control[ext_rng_drawFromDiscreteDistribution(rng, dist.data(), numCells)] +=
      1.0;
  ext_rng_destroy(rng);

  double total = static_cast<double>(numDraws);
  double df = static_cast<double>(numCells - 1);
  double x2Grown = chiSquareStatistic(counts, dist, total);
  double x2Control = chiSquareStatistic(control, dist, total);
  double minExpected = total;
  for (double probability : dist)
    if (total * probability < minExpected) minExpected = total * probability;

  printf("  categorical exact branch, P = R = %u, %zu cells, df %.0f, %zu "
         "grows\n", numLevels, numCells, df, numDraws);
  printf("    no-split probability: exact %.5f realized %.5f; smallest "
         "expected cell %.0f\n", dist[0], counts[0] / total, minExpected);
  printf("    chi2 grown root rules vs the exact CGM distribution %.2f "
         "(p %.3g)\n", x2Grown, chiSquareUpperTail(x2Grown, df));
  printf("    chi2 the distribution's own draws vs itself         %.2f "
         "(p %.3g)\n", x2Control, chiSquareUpperTail(x2Control, df));

  check(offGauge == 0,
        "every grown root mask is a non-degenerate assignment of the four "
        "categories");
  check(minExpected >= 20.0,
        "every cell of the exact distribution is measurable at this draw "
        "count");
  check(chiSquareUpperTail(x2Control, df) >= alpha,
        "the exact distribution's own draws match it (chi-square "
        "calibration)");
  check(chiSquareUpperTail(x2Grown, df) >= alpha,
        "grown categorical root rules follow the exact CGM distribution at "
        "P = R");

  printf("ok: grow categorical exact-branch draw distribution\n");
}

// ---------------------------------------------------------------------------
// The same measurement above the cap, where the enumeration is a sorted-prefix
// family of P - 1 candidates rather than all 2^(P-1) - 1 partitions. The
// family's TOTAL prior mass is unchanged - that is the mass repair - so each
// retained prefix carries (2^P - 2)/(2^R - 2) / (P - 1), and the orientation
// coin halves it onto the prefix's two masks. The emitted set now depends on
// the sort order, so the test rebuilds that order from the raw rows: a wrong
// key, a wrong tie-break or a prefix decode that disagrees with the assembly
// all move the realized mask frequencies.
void testCategoricalPrefixDrawDistribution() {
  const size_t n = 120, numDraws = 200000;
  const std::uint32_t numLevels = 12;
  const double alpha = 1e-3, k = 2.0, sigma = 0.9;
  double residualVariance = sigma * sigma;

  std::vector<double> x(n), y(n);
  std::uint64_t generator = 20260814u;
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % numLevels);
    y[i] = 0.04 * (x[i] - 5.5) + 1.2 * (fixtureUniform(generator) - 0.5);
  }
  ColumnKind types[] = {ColumnKind::categorical};
  ColumnStore store;
  built(store.build(x.data(), n, 1, 20, false, types));
  check(store.categoryCounts[0] == numLevels && store.hasMissing[0] == 0 &&
          numLevels > categoricalExhaustiveCap,
        "the prefix-branch fixture declares twelve levels, past the cap");

  CGMTreePrior prior;
  prior.power = 8.0;
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);

  std::vector<ConstantLeafScanBin> bins;
  ConstantLeafScanBin nodeTotal;
  categoryBinsFromRaw(store, 0, y.data(), n, bins, nodeTotal);
  auto marginal = [&](const ConstantLeafScanBin& bin) {
    return leaf.logIntegratedLikelihood(k, residualVariance, bin.sumWeights,
                                        bin.sumWeightedResponse);
  };

  // the enumeration's order, rebuilt here: the singleton-category leaf
  // posterior mean, ties broken on the code
  double priorVariance = (k / leaf.scale) * (k / leaf.scale) * residualVariance;
  std::vector<std::uint32_t> order(numLevels);
  for (std::uint32_t c = 0; c < numLevels; ++c) order[c] = c;
  auto sortKey = [&](std::uint32_t c) {
    return bins[c].sumWeightedResponse / (priorVariance + bins[c].sumWeights);
  };
  std::sort(order.begin(), order.end(),
            [&](std::uint32_t a, std::uint32_t b) {
              return sortKey(a) != sortKey(b) ? sortKey(a) < sortKey(b) : a < b;
            });
  bool strictOrder = true;
  for (size_t c = 0; c + 1 < numLevels; ++c)
    strictOrder &= sortKey(order[c]) < sortKey(order[c + 1]);
  check(strictOrder, "the prefix fixture's category keys are strictly ordered");

  // cell 0 is no-split; cells 1 + 2c and 2 + 2c are prefix c's two masks
  double growth = prior.growthProbability(tree, store, 0);
  size_t numEmitted = numLevels - 1;
  size_t numCells = 1 + 2 * numEmitted;
  // the family's whole mass - the 2^P - 2 masks that induce a non-degenerate
  // partition of the present set, out of the 2^R - 2 the prior counts - spread
  // over what the enumeration keeps, then halved by the orientation coin
  double numPresent = static_cast<double>(numLevels);
  double numReachable = static_cast<double>(numLevels);  // A = 0 at the root
  double family = (std::pow(2.0, numPresent) - 2.0) /
                  (std::pow(2.0, numReachable) - 2.0);
  double logRule = std::log(family / static_cast<double>(numEmitted)) -
                   std::log(2.0);
  std::vector<double> logWeight(numCells, 0.0);
  std::vector<std::uint64_t> cellMask(numCells, 0);
  logWeight[0] = std::log(1.0 - growth) + marginal(nodeTotal);
  for (size_t c = 0; c + 1 < numLevels; ++c) {
    ConstantLeafScanBin left, right;
    std::uint64_t prefix = 0, complement = 0;
    for (size_t position = 0; position < numLevels; ++position) {
      bool held = position <= c;
      (held ? left : right).addBin(bins[order[position]]);
      (held ? prefix : complement) |= 1ull << order[position];
    }
    logWeight[1 + 2 * c] = logWeight[2 + 2 * c] =
      std::log(growth) + logRule + marginal(left) + marginal(right);
    cellMask[1 + 2 * c] = prefix;
    cellMask[2 + 2 * c] = complement;
  }
  std::vector<double> dist(normalizedFromLogWeights(logWeight));

  std::vector<double> counts(numCells, 0.0), control(numCells, 0.0);
  size_t unexpectedMask = 0;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20260814u);
  GrowScratch scratch;
  for (size_t draw = 0; draw < numDraws; ++draw) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, k,
                     sigma, scratch);
    size_t cell = 0;
    if (!tree.at(0).isBottom()) {
      std::uint64_t mask = tree.at(0).rule.categoryDirections();
      cell = numCells;
      for (size_t candidate = 1; candidate < numCells; ++candidate)
        if (cellMask[candidate] == mask) cell = candidate;
      if (cell == numCells) { ++unexpectedMask; cell = 0; }
    }
    counts[cell] += 1.0;
  }
  for (size_t draw = 0; draw < numDraws; ++draw)
    control[ext_rng_drawFromDiscreteDistribution(rng, dist.data(), numCells)] +=
      1.0;
  ext_rng_destroy(rng);

  double total = static_cast<double>(numDraws);
  double df = static_cast<double>(numCells - 1);
  double x2Grown = chiSquareStatistic(counts, dist, total);
  double x2Control = chiSquareStatistic(control, dist, total);
  double minExpected = total;
  for (double probability : dist)
    if (total * probability < minExpected) minExpected = total * probability;

  printf("  categorical prefix branch, P = R = %u over a cap of %zu, %zu "
         "cells, df %.0f, %zu grows\n", numLevels, categoricalExhaustiveCap,
         numCells, df, numDraws);
  printf("    no-split probability: prefix %.5f realized %.5f; smallest "
         "expected cell %.0f\n", dist[0], counts[0] / total, minExpected);
  printf("    chi2 grown root rules vs the prefix distribution %.2f "
         "(p %.3g)\n", x2Grown, chiSquareUpperTail(x2Grown, df));
  printf("    chi2 the distribution's own draws vs itself      %.2f "
         "(p %.3g)\n", x2Control, chiSquareUpperTail(x2Control, df));

  check(unexpectedMask == 0,
        "every grown root mask is a sorted prefix or its complement");
  check(minExpected >= 20.0,
        "every cell of the prefix distribution is measurable at this draw "
        "count");
  check(chiSquareUpperTail(x2Control, df) >= alpha,
        "the prefix distribution's own draws match it (chi-square "
        "calibration)");
  check(chiSquareUpperTail(x2Grown, df) >= alpha,
        "grown categorical root rules follow the mass-spread prefix "
        "distribution");

  printf("ok: grow categorical prefix-branch draw distribution\n");
}

// ---------------------------------------------------------------------------
// The same weight in closed form, with no sampling: the invariant that keeps a
// variable's realized split mass continuous across the cap.
//
// Grouping the 2^R - 2 direction masks by the partition they induce on the P
// present categories leaves 2^(A + 1) masks per unordered partition, so the
// enumerable family carries M(R, P) = (2^P - 2) 2^A / (2^R - 2) whatever the
// enumeration keeps of it. Below the cap that spreads over 2^(P-1) - 1
// candidates and must reproduce ONE partition's group mass exactly; above it,
// over the P - 1 prefixes, where only the total is pinned. The reference
// spellings are deliberately not the kernel's: expm1 rather than
// log1p/exp2, and the elementary 2^R - 2 ratio wherever that is still exact.
void testCategoricalGroupMassClosedForm() {
  auto oneMinusHalfPower = [](double count) {  // 1 - 2^(1 - count)
    return -std::expm1(-(count - 1.0) * std::log(2.0));
  };
  const std::size_t presentGrid[] = {2, 3, 4, 9, 10, 11, 12, 16, 24};
  const std::size_t absentGrid[] = {0, 1, 2, 7};
  const std::size_t wideGrid[] = {64, 1024, 65537};
  double worstTotal = 0.0, worstGroup = 0.0;
  std::size_t numGridCells = 0, numGroupCells = 0;
  for (std::size_t numPresent : presentGrid) {
    std::vector<std::size_t> reaches;
    for (std::size_t absent : absentGrid) reaches.push_back(numPresent + absent);
    for (std::size_t wide : wideGrid)
      if (wide >= numPresent) reaches.push_back(wide);
    for (std::size_t numReachable : reaches) {
      double emitted =
        static_cast<double>(categoricalNumEmitted(numPresent));
      double perCandidate = std::exp(
        CGMTreePrior::categoricalGroupLogProbability(numReachable, numPresent,
                                                     emitted));
      double family = oneMinusHalfPower(static_cast<double>(numPresent)) /
                      oneMinusHalfPower(static_cast<double>(numReachable));
      double relative =
        std::fabs(emitted * perCandidate - family) / family;
      if (relative > worstTotal) worstTotal = relative;
      ++numGridCells;
      // below the cap a candidate IS one partition, so it must carry the
      // 2^(A + 1) masks it groups over the 2^R - 2 the prior counts
      if (numPresent <= categoricalExhaustiveCap && numReachable <= 40) {
        double group =
          std::pow(2.0, static_cast<double>(numReachable - numPresent + 1)) /
          (std::pow(2.0, static_cast<double>(numReachable)) - 2.0);
        double relativeGroup = std::fabs(perCandidate - group) / group;
        if (relativeGroup > worstGroup) worstGroup = relativeGroup;
        ++numGroupCells;
      }
    }
  }

  // A = 0: the family is every non-degenerate mask, so a partition's group
  // mass is exactly TWICE one mask's - the quantity
  // ruleForVariableLogProbability returns. Relative rather than bitwise
  // because one path goes through pow(2, R) - 2 and the other through
  // log1p(-exp2(1 - R)); R = 63 and 70 cross the R > 54 branch, and 70 is
  // pooled, so the cross-check meets both spellings and both mask tiers.
  const std::uint32_t crossCheckGrid[] = {3, 4, 10, 12, 20, 63, 70};
  CGMTreePrior prior;
  double worstCrossCheck = 0.0;
  for (std::uint32_t numReachable : crossCheckGrid) {
    std::vector<double> x(numReachable);
    for (std::uint32_t code = 0; code < numReachable; ++code)
      x[code] = static_cast<double>(code);
    ColumnKind types[] = {ColumnKind::categorical};
    ColumnStore store;
    built(store.build(x.data(), numReachable, 1, 10, false, types));
    check(store.categoryCounts[0] == numReachable &&
            store.columnIsPooled(0) == (numReachable > 63),
          "the cross-check store declares every category at its own tier");
    RowedTree tree;
    tree.initialize(numReachable);
    tree.at(0).rule.variableIndex = 0;
    double oneMask = prior.ruleForVariableLogProbability(tree, store, 0);
    double group = CGMTreePrior::categoricalGroupLogProbability(
      numReachable, numReachable,
      std::ldexp(1.0, static_cast<int>(numReachable) - 1) - 1.0);
    double relative =
      std::fabs((group - oneMask) / std::log(2.0) - 1.0);
    if (relative > worstCrossCheck) worstCrossCheck = relative;
  }

  printf("  categorical group mass over %zu (R, P) cells spanning both "
         "branches and the cap, %zu of them below it\n", numGridCells,
         numGroupCells);
  printf("    worst relative error: family total %.2e, per-partition group "
         "%.2e, A = 0 cross-check %.2e\n", worstTotal, worstGroup,
         worstCrossCheck);

  check(worstTotal <= 1e-12,
        "the emitted candidates' masses sum to the family's total, both "
        "branches");
  // the below-cap arm is the family total's only independent anchor, so its
  // reach is asserted rather than assumed: 5 present counts at or under the
  // cap against the 4 reaches the absent grid supplies (the three wide reaches
  // are past 40). A grid that drifted off the cap would otherwise pass here
  // silently, having measured nothing.
  check(numGroupCells == 20,
        "the per-partition arm runs on every below-cap cell of the grid");
  check(worstGroup <= 1e-12,
        "below the cap a candidate carries exactly its partition's group mass");
  check(worstCrossCheck <= 1e-12,
        "at A = 0 a group is exactly two of the rule prior's own masks");

  printf("ok: grow categorical group mass closed form\n");
}

// ---------------------------------------------------------------------------
// Gauge, legality and the draw count of a categorical grow, on an inline and a
// pooled fixture in a no-missing and an NA-bearing variant. Deliberately NOT
// testGrownTreeWellFormed's loop, which reads splitInterval/splitIndex
// unguarded by column type - meaningless on a rule whose bits are a mask or a
// pool offset.
//
// Per internal node: the mask is nonzero, a strict subset of the node's
// reachable set and unequal to it, and both children are occupied. Per grow:
// the generator advances by exactly one uniform per positive-growth node plus
// 1 + A per categorical rule placed (one orientation coin, then one per
// category reachable at the node but absent from its members), which is the
// only oracle that contract has. Both mask tiers route their missing
// pseudo-category as a real category - present at a node it is a histogram bin
// the partition places, absent from one it is another absent-position coin.
struct CategoricalGrowFixture {
  const char* name;
  std::uint32_t numLevels;    // declared
  std::uint32_t numObserved;  // fewer, so categories stay reachable but absent
  bool missing;
  size_t numIterations;
  // every row of category 0 leaves with weight zero. The category is PRESENT
  // at every node holding one of its rows - a histogram bin the partition
  // places and never an absent position - so a whole side of that partition
  // can carry members and no mass at all. Occupancy admits that side,
  // emptiness being membership, and the coin census must count the category
  // exactly as it does under uniform weights.
  bool zeroWeightCategory = false;
};

// Gauge and coin bookkeeping for one grown internal node, returning the coins
// its rule assembly must have spent.
struct GaugeTally {
  size_t nodes = 0, absentSeen = 0, absentRight = 0;
  size_t missingPresent = 0, missingAbsent = 0;
  // nodes whose present count sits at or under the exhaustive cap, i.e. the
  // ones scanned by enumerating partitions rather than sorted prefixes. Both
  // branches must be met, and on a pooled column that is a property of the
  // recursion (P falls with depth), not of the fixture's declared level count.
  size_t belowCap = 0;
  bool inGauge = true, occupied = true, roundTrip = true;
};

size_t tallyCategoricalNode(const RowedTree& tree, const ColumnStore& store,
                            size_t variable, std::int32_t nodeIndex,
                            GaugeTally& tally,
                            std::vector<std::uint64_t>& reachable,
                            std::vector<std::uint8_t>& present) {
  std::int32_t column = static_cast<std::int32_t>(variable);
  size_t numWords = maskWordsForCount(store.categoryCounts[variable]);
  reachable.assign(numWords, 0);
  std::uint64_t inlineMask = 0;
  const std::uint64_t* mask = &inlineMask;
  if (store.columnIsPooled(variable)) {
    tree.reachableCategoryWords(store, nodeIndex, column, reachable);
    mask = tree.maskWordsFor(tree.at(nodeIndex).rule);
  } else {
    reachable[0] = tree.reachableCategories(store, nodeIndex, column);
    inlineMask = tree.at(nodeIndex).rule.categoryDirections();
  }
  tally.inGauge &= !maskIsZero(mask, numWords) &&
                   maskIsSubsetOf(mask, reachable.data(), numWords) &&
                   !maskEquals(mask, reachable.data(), numWords);

  std::uint32_t missingCode =
    missingCategoryCode(store.categoryCounts[variable]);
  present.assign(static_cast<size_t>(missingCode) + 1, 0);
  size_t numPresent = 0;
  for (index_t i : tree.rowsUnder(nodeIndex)) {
    size_t code = store.codeAt(variable, i);
    if (present[code] == 0) { present[code] = 1; ++numPresent; }
  }
  size_t numReachable = maskPopcount(reachable.data(), numWords);
  for (std::uint32_t category = 0; category <= missingCode; ++category) {
    if (!maskTestBit(reachable.data(), category)) continue;
    if (present[category] != 0) {
      if (category == missingCode) ++tally.missingPresent;
      continue;
    }
    ++tally.absentSeen;
    if (maskTestBit(mask, category)) ++tally.absentRight;
    if (category == missingCode) ++tally.missingAbsent;
  }
  ++tally.nodes;
  if (numPresent <= categoricalExhaustiveCap) ++tally.belowCap;
  return 1 + (numReachable - numPresent);  // orientation, then one per absent
}

void testCategoricalGrowGaugeAndCoins() {
  const CategoricalGrowFixture fixtures[] = {
    {"inline K = 6", 6, 5, false, 400},
    {"inline K = 6 with NA", 6, 5, true, 400},
    {"pooled K = 70", 70, 62, false, 200},
    {"pooled K = 70 with NA", 70, 60, true, 200},
    {"inline K = 6, category 0 weightless", 6, 5, false, 400, true},
  };
  const size_t n = 420;

  for (const CategoricalGrowFixture& fixture : fixtures) {
    std::uint64_t generator = 20260815u;
    std::vector<double> x(n * 2), y(n);
    for (size_t i = 0; i < n; ++i) {
      x[i] = static_cast<double>(i % fixture.numObserved);
      x[i + n] = static_cast<double>(i % 7) / 7.0;  // a companion ordinal
      // a per-category mean, so the recursion keeps finding structure and the
      // deep nodes - where A grows as P falls - are really reached
      y[i] = 2.0 * x[i] / static_cast<double>(fixture.numObserved - 1) - 1.0 +
             (x[i + n] < 0.5 ? -0.6 : 0.6) +
             0.4 * (fixtureUniform(generator) - 0.5);
      // the missing rows all sit high in the ordinal column, so a node under a
      // low ordinal cut holds none of them while the missing pseudo-category
      // is still reachable there: the position is then drawn by its own coin
      if (fixture.missing && i % 7 >= 5 && i % 3 == 0) x[i] = std::nan("");
    }

    std::vector<double> weightStorage;
    if (fixture.zeroWeightCategory) {
      weightStorage.assign(n, 1.0);
      size_t zeroed = 0;
      for (size_t i = 0; i < n; ++i)
        if (x[i] == 0.0) { weightStorage[i] = 0.0; ++zeroed; }
      check(zeroed > 0,
            "the weightless fixture really zeroes a present category");
    }
    const double* weights =
      weightStorage.empty() ? nullptr : weightStorage.data();

    ColumnKind types[] = {ColumnKind::categorical, ColumnKind::numeric};
    std::uint32_t categoryCounts[] = {fixture.numLevels, 0};
    ColumnStore store;
    built(store.build(x.data(), n, 2, 10, false, types, nullptr, 0, categoryCounts));
    showEveryLevel(store, 0, x[0]);
    check(store.categoryCounts[0] == fixture.numLevels &&
            (store.hasMissing[0] != 0) == fixture.missing &&
            store.hasMissing[1] == 0 &&
            store.columnIsPooled(0) == (fixture.numLevels > 63),
          "the gauge fixture builds at its declared tier");

    CGMTreePrior prior;
    prior.power = 1.5;  // deeper trees, so A varies down the recursion
    ConstantGaussianLeaf leaf{0.5};
    RowedTree tree, rebuilt;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(rng, 606u);
    GrowScratch scratch;
    GaugeTally tally;
    std::vector<std::uint64_t> reachable, masks;
    std::vector<std::uint8_t> presentScratch;
    std::vector<double> params, rebuiltParams;
    std::vector<FlatNode> flat;
    std::vector<std::int32_t> internal;
    size_t expectedUniforms = 0, weightlessLeaves = 0, mixedLeaves = 0;
    std::vector<std::int32_t> bottom;
    std::clock_t started = std::clock();

    for (size_t iteration = 0; iteration < fixture.numIterations; ++iteration) {
      tree.initialize(n);
      tree.sumLeavesUnder(0, y.data(), weights);
      growFromRoot(store, prior, leaf, rng, tree, y.data(), weights, 2.0,
                       0.9, scratch);
      expectedUniforms += positiveGrowthNodeCount(tree, store, prior);
      tally.occupied &= tree.bottomNodesAreOccupied();
      if (weights != nullptr) {
        // a side occupancy admits: occupied, so not member-empty, and
        // carrying no mass at all. mixedLeaves says the weightless rows also
        // share leaves with rows that carry weight
        bottom.clear();
        tree.fillBottom(0, bottom);
        for (std::int32_t node : bottom) {
          if (tree.at(node).numObservations == 0) continue;
          if (tree.at(node).sumWeights == 0.0) { ++weightlessLeaves; continue; }
          for (const index_t i : tree.rowsUnder(node))
            if (weights[i] == 0.0) { ++mixedLeaves; break; }
        }
      }
      internal.clear();  // fillNotBottom appends
      tree.fillNotBottom(0, internal);
      for (std::int32_t node : internal) {
        std::int32_t left = tree.at(node).leftChild;
        tally.occupied &= tree.at(left).numObservations > 0 &&
                          tree.at(left + 1).numObservations > 0;
        // the companion ordinal carries no missing values, so an ordinal rule
        // here spends nothing beyond the node's own discrete draw
        if (tree.at(node).rule.variableIndex != 0) continue;
        expectedUniforms += tallyCategoricalNode(tree, store, 0, node, tally,
                                                 reachable, presentScratch);
      }
      // the round trip re-checks every mask against the reachable set it was
      // drawn from and refuses a rule out of gauge, pooled words included
      params.assign(tree.nodes.size(), 0.0);
      tree.flatten(store, params.data(), flat, nullptr, 1, nullptr, &masks);
      rebuilt.initialize(n);
      tally.roundTrip &=
        rebuilt.buildFromFlat(store, flat.data(), flat.size(), rebuiltParams, 1,
                              nullptr, masks.data(), masks.size());
    }
    double elapsed = static_cast<double>(std::clock() - started) /
                     static_cast<double>(CLOCKS_PER_SEC);

    // every consumer on this path takes exactly one continuous uniform, so a
    // census of the discrete draws and the coins replays the whole stream
    size_t len = ext_rng_getSerializedStateLength(rng);
    std::vector<unsigned char> grownState(len), replayState(len);
    ext_rng_writeSerializedState(rng, grownState.data());
    ext_rng* replay = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER,
                                     nullptr);
    ext_rng_setSeed(replay, 606u);
    for (size_t draw = 0; draw < expectedUniforms; ++draw)
      (void) ext_rng_simulateContinuousUniform(replay);
    ext_rng_writeSerializedState(replay, replayState.data());
    ext_rng_destroy(replay);
    ext_rng_destroy(rng);

    printf("  %s: %zu rules over %zu grows (%zu below the cap), %zu absent "
           "positions drawn (%zu right), missing bin present/absent %zu/%zu, "
           "%.3f ms per grow\n",
           fixture.name, tally.nodes, fixture.numIterations, tally.belowCap,
           tally.absentSeen, tally.absentRight, tally.missingPresent,
           tally.missingAbsent,
           1000.0 * elapsed / static_cast<double>(fixture.numIterations));

    check(tally.nodes > 0, "the categorical fixture grows past the root");
    // both scan branches are met, and on the pooled column that is the claim
    // with content: a declared K = 70 still recurses down to nodes the
    // enumeration scans, so the pooled tier is not a prefix-only path
    if (store.columnIsPooled(0))
      check(tally.belowCap > 0 && tally.belowCap < tally.nodes,
            "a pooled column reaches both the enumerated and the prefix scan");
    else
      check(tally.belowCap == tally.nodes,
            "every node of an inline fixture under the cap is enumerated");
    check(tally.inGauge, "every grown categorical mask is in gauge");
    check(tally.occupied, "every child of a grown categorical rule is occupied");
    check(tally.absentSeen > 0 && tally.absentRight > 0 &&
            tally.absentRight < tally.absentSeen,
          "reachable-but-absent categories are drawn, not pinned to one side");
    check(tally.roundTrip, "every grown tree rebuilds from its flattened form");
    check(grownState == replayState,
          "a categorical grow spends one uniform per positive-growth node plus "
          "1 + A per rule");
    if (fixture.missing)
      check(tally.missingPresent > 0 && tally.missingAbsent > 0,
            "the missing pseudo-category is placed as a bin at some nodes and "
            "drawn as an absent position at others");
    if (fixture.zeroWeightCategory) {
      check(weightlessLeaves > 0,
            "a grown tree may hold a weightless present category alone: the "
            "leaf is occupied, which is all legality asks");
      check(mixedLeaves > 0,
            "the weightless rows are in the grown trees, sharing leaves with "
            "rows that carry weight");
    }
  }

  printf("ok: grow categorical gauge, legality and coin count\n");
}

// The interaction constraint is the FIFTH split generator's veto (design
// "Containment"), and grow reaches it only through
// collectAvailableVariables - which is exactly why a categorical column under
// a constraint needs its own assertion: the availability predicate is the only
// thing standing between a categorical scan and a forbidden co-occurrence.
void testCategoricalGrowHonorsInteraction() {
  const size_t n = 360, p = 3;
  std::uint64_t generator = 20260816u;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 5);            // categorical
    x[i + n] = static_cast<double>((i / 5) % 4);  // categorical
    x[i + 2 * n] = fixtureUniform(generator);     // ordinal
    y[i] = (x[i] < 2.0 ? -1.0 : 1.0) + (x[i + n] < 2.0 ? 0.8 : -0.8) +
           (x[i + 2 * n] < 0.5 ? 0.5 : -0.5) +
           0.2 * (fixtureUniform(generator) - 0.5);
  }
  ColumnKind types[] = {ColumnKind::categorical, ColumnKind::categorical,
                        ColumnKind::numeric};
  ColumnStore store;
  built(store.build(x.data(), n, p, 12, false, types));

  size_t forbiddenPair[] = {0, 1};  // the two categorical columns
  InteractionConstraint constraint;
  constraint.build(p, 2, forbiddenPair, 1);  // max.order 2 AND forbid(x0, x1)

  CGMTreePrior prior;
  prior.power = 1.5;
  ConstantGaussianLeaf leaf{0.5};
  RowedTree tree;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 909u);
  GrowScratch scratch;
  bool allFeasible = true;
  size_t numCategorical = 0, numDeep = 0;
  std::vector<std::int32_t> internal;
  for (int iteration = 0; iteration < 300; ++iteration) {
    tree.initialize(n);
    tree.setInteractionConstraint(&constraint);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, 2.0,
                     0.5, scratch);
    allFeasible &= tree.interactionSubtreeIsValid(0);
    if (tree.nodes.size() > 3) ++numDeep;
    internal.clear();  // fillNotBottom appends
    tree.fillNotBottom(0, internal);
    for (std::int32_t node : internal)
      if (store.types[static_cast<size_t>(tree.at(node).rule.variableIndex)] ==
          ColumnKind::categorical)
        ++numCategorical;
  }
  tree.setInteractionConstraint(nullptr);
  ext_rng_destroy(rng);

  check(allFeasible && numCategorical > 0 && numDeep > 0,
        "a constrained grow places categorical rules and every grown tree "
        "stays interaction-feasible");
  printf("ok: grow categorical under an interaction constraint (%zu rules)\n",
         numCategorical);
}

// ---------------------------------------------------------------------------
// The conditional distribution BELOW the root.
//
// Every other distribution test here measures a ROOT draw, where every
// variable is available and the ancestor interval is the whole grid - the two
// places the split-variable normalizer and the cut normalizer are
// indistinguishable from their global counterparts. Below the root they are
// not: the normalizer is 1 / numAvailable over the variables the node can
// still split on, and a variable whose cuts an ancestor has exhausted is not
// one of them.
//
// The fixture makes those two counts differ. Column 0 carries two values, so
// it has ONE cut; the root spends it, and at either child column 0 is
// unavailable while column 1 still is. numAvailable is therefore 1 against 2
// predictors, and the distribution that reads numPredictors instead
// multiplies every split candidate by 1/2 relative to no-split - which is
// what the second reference distribution below is, and what the chi-square
// must reject.
void testConditionalDistributionBelowRoot() {
  const size_t n = 512, numDraws = 60000;
  const double alpha = 1e-3, k = 2.0, sigma = 0.9;
  double residualVariance = sigma * sigma;

  std::vector<double> x(n * 2), y(n);
  std::uint64_t generator = 20260824u;
  for (size_t i = 0; i < n; ++i) {
    // two values, so the root's cut exhausts the column for its left child
    x[i] = static_cast<double>(i % 2);
    x[i + n] = static_cast<double>((i / 2) % 5);  // every cut occupied
    y[i] = 0.55 * (2.0 * fixtureUniform(generator) - 1.0);
  }

  ColumnStore store;
  // four cuts asked: one on the 0/1 column, and four, every cell measurable,
  // on the five-value one
  built(store.build(x.data(), n, 2, 4));
  check(store.numCuts[0] == 1 && store.numCuts[1] == 4,
        "the conditional fixture carries one cut on column 0, four on 1");

  RowedTree tree;
  CGMTreePrior prior;
  ConstantGaussianLeaf leaf{0.5};
  Rule rootRule;
  rootRule.variableIndex = 0;
  rootRule.setSplitIndex(0);
  auto reset = [&]() {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    tree.birth(store, 0, rootRule, y.data(), nullptr);
    return tree.at(0).leftChild;
  };
  int32_t child = reset();

  // the premise, asserted rather than assumed: one of two predictors is
  // available at the child, so the two normalizers are different numbers
  std::vector<std::uint8_t> available(2);
  check(tree.collectAvailableVariables(store, child, available.data()) == 1 &&
          available[0] == 0 && available[1] == 1,
        "the child can still split on column 1 alone");

  // the child's own suffstats, per cut of column 1, off the raw rows
  size_t numCuts = store.numCuts[1];
  std::vector<ConstantLeafScanBin> bins(numCuts + 1);
  ConstantLeafScanBin nodeTotal;
  for (size_t i = 0; i < n; ++i) {
    if (store.codeAt(0, i) > 0) continue;  // the right child's rows
    bins[store.codeAt(1, i)].addObservation(1.0, y[i]);
    nodeTotal.addObservation(1.0, y[i]);
  }

  double growth = prior.growthProbability(tree, store, child);
  checkNear(growth, 0.95 / 4.0, 1e-15, "the child sits at depth 1");
  auto marginal = [&](const ConstantLeafScanBin& bin) {
    return leaf.logIntegratedLikelihood(k, residualVariance, bin.sumWeights,
                                        bin.sumWeightedResponse);
  };

  size_t numCells = 1 + numCuts;
  std::vector<double> logExact(numCells), logGlobal(numCells);
  logExact[0] = logGlobal[0] = std::log(1.0 - growth) + marginal(nodeTotal);
  double logCut = -std::log(static_cast<double>(numCuts));
  ConstantLeafScanBin left;
  for (size_t cut = 0; cut < numCuts; ++cut) {
    left.addBin(bins[cut]);
    ConstantLeafScanBin right;
    right.count = nodeTotal.count - left.count;
    right.sumWeights = nodeTotal.sumWeights - left.sumWeights;
    right.sumWeightedResponse =
      nodeTotal.sumWeightedResponse - left.sumWeightedResponse;
    check(left.count > 0.0 && right.count > 0.0,
          "every cut of the child is occupancy-nonempty");
    double base = std::log(growth) + logCut + marginal(left) + marginal(right);
    logExact[1 + cut] = base;                      // -log(1 available)
    logGlobal[1 + cut] = base - std::log(2.0);     // -log(2 predictors)
  }
  std::vector<double> exact(normalizedFromLogWeights(logExact));
  std::vector<double> global(normalizedFromLogWeights(logGlobal));

  std::vector<double> realized(numCells, 0.0), control(numCells, 0.0);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20260824u);
  GrowScratch scratch;
  for (size_t draw = 0; draw < numDraws; ++draw) {
    child = reset();
    std::vector<index_t> members = tree.rowsUnder(child);
    growTreeFromRoot(store, prior, leaf, rng, tree, child, members.data(),
                     rowScratch(n).spare(), y.data(), nullptr, k, sigma,
                     scratch);
    size_t cell = 0;
    if (!tree.at(child).isBottom()) {
      check(tree.at(child).rule.variableIndex == 1,
            "the child splits on the only variable left to it");
      cell = 1 + static_cast<size_t>(tree.at(child).rule.splitIndex());
    }
    realized[cell] += 1.0;
  }
  for (size_t draw = 0; draw < numDraws; ++draw)
    control[ext_rng_drawFromDiscreteDistribution(rng, exact.data(),
                                                 numCells)] += 1.0;
  ext_rng_destroy(rng);

  double total = static_cast<double>(numDraws);
  double df = static_cast<double>(numCells - 1);
  auto pValue = [df](double statistic) {
    return chiSquareUpperTail(statistic, df);
  };
  double vsExact = pValue(chiSquareStatistic(realized, exact, total));
  double vsGlobal = pValue(chiSquareStatistic(realized, global, total));
  double calibration = pValue(chiSquareStatistic(control, exact, total));
  double minExpected = total;
  for (double probability : exact) minExpected = std::min(minExpected,
                                                          total * probability);

  printf("  depth-1 conditional distribution, %zu cells, %zu draws: no-split "
         "exact %.5f global %.5f realized %.5f\n", numCells, numDraws,
         exact[0], global[0], realized[0] / total);
  printf("    p(realized vs exact) %.3g, p(realized vs numPredictors "
         "distribution) %.3g, p(control) %.3g\n", vsExact, vsGlobal,
         calibration);
  check(minExpected >= 100.0,
        "every cell of the conditional distribution is measurable at this "
        "draw count");
  check(calibration >= alpha,
        "the conditional distribution's own draws match it (chi-square "
        "calibration)");
  check(vsExact >= alpha,
        "realized child rules match the exact distribution over the "
        "available variable");
  check(vsGlobal < alpha,
        "the realized distribution is not the one normalizing over every "
        "predictor");
  printf("ok: grow conditional distribution below the root\n");
}

// Grow-from-root's root draw on a weighted column: each cut's prior is its
// weight over the sum, so the realized root rules follow the exact
// distribution with log w_c - log W in each candidate and not the uniform one.
void testWeightedGrowDistribution() {
  const size_t n = 80, numDraws = 40000;
  const double k = 2.0, sigma = 0.9, alpha = 1e-3;
  const double values[] = {0.0, 1.0, 3.0, 10.0};  // widths 1, 2, 7
  std::vector<double> x(n), y(n);
  std::uint64_t generator = 20261009u;
  for (size_t i = 0; i < n; ++i) {
    x[i] = values[i % 4];
    y[i] = 0.5 * (2.0 * fixtureUniform(generator) - 1.0);  // no signal
  }
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));
  check(store.numCuts[0] == 3 && store.cutsWeighted(0),
        "the grow fixture's column holds three weighted cuts");

  CGMTreePrior prior;
  ConstantGaussianLeaf leaf{0.5};
  auto marginal = [&](const ConstantLeafScanBin& bin) {
    return leaf.logIntegratedLikelihood(k, sigma * sigma, bin.sumWeights,
                                        bin.sumWeightedResponse);
  };
  std::vector<ConstantLeafScanBin> bins(4);
  ConstantLeafScanBin total;
  for (size_t i = 0; i < n; ++i) {
    bins[store.codeAt(0, i)].addObservation(1.0, y[i]);
    total.addObservation(1.0, y[i]);
  }
  std::vector<double> logExact(4), logUniform(4);
  logExact[0] = logUniform[0] = std::log(1.0 - 0.95) + marginal(total);
  ConstantLeafScanBin left;
  for (size_t cut = 0; cut < 3; ++cut) {
    left.addBin(bins[cut]);
    ConstantLeafScanBin right;
    right.count = total.count - left.count;
    right.sumWeights = total.sumWeights - left.sumWeights;
    right.sumWeightedResponse =
      total.sumWeightedResponse - left.sumWeightedResponse;
    double base = std::log(0.95) + marginal(left) + marginal(right);
    logExact[1 + cut] =
      base + std::log(store.cutWeight(0, static_cast<int32_t>(cut)) / 10.0);
    logUniform[1 + cut] = base - std::log(3.0);
  }
  std::vector<double> exact(normalizedFromLogWeights(logExact));
  std::vector<double> uniform(normalizedFromLogWeights(logUniform));

  RowedTree tree;
  GrowScratch scratch;
  std::vector<double> realized(4, 0.0);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261009u);
  for (size_t draw = 0; draw < numDraws; ++draw) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    growFromRoot(store, prior, leaf, rng, tree, y.data(), nullptr, k,
                     sigma, scratch);
    realized[tree.at(0).isBottom()
               ? 0
               : 1 + static_cast<size_t>(tree.at(0).rule.splitIndex())] += 1.0;
  }
  ext_rng_destroy(rng);
  double count = static_cast<double>(numDraws);
  double vsExact =
    chiSquareUpperTail(chiSquareStatistic(realized, exact, count), 3.0);
  double vsUniform =
    chiSquareUpperTail(chiSquareStatistic(realized, uniform, count), 3.0);
  check(vsExact >= alpha && vsUniform < alpha,
        "grown root rules follow the weighted distribution, not the "
        "uniform one");
  printf("ok: grow on a weighted column (p %.3g exact, %.3g uniform)\n",
         vsExact, vsUniform);
}

// Unequal column weights, dart()'s or a stated vector: a node takes column j
// with probability w_j over the sum of the weights of the columns that can
// still split there. At the root that is every column and the sum is 1; at the
// root's left child column 0, which has one cut, is used up, and the sum is
// that of the other two. The realized rules follow the exact distribution at
// both, and at the child neither the one whose sum is over every column nor the
// one that takes the two alike.
void testColumnWeightsDistribution() {
  const size_t n = 512, numDraws = 60000, numPredictors = 3;
  const double k = 2.0, sigma = 0.9, alpha = 1e-3;
  const std::vector<double> weights{0.6, 0.3, 0.1};
  const size_t numValues[numPredictors] = {2, 4, 4};

  std::vector<double> x(n * numPredictors), y(n);
  std::uint64_t generator = 20261229u;
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 2);
    x[i + n] = static_cast<double>((i / 2) % 4);
    x[i + 2 * n] = static_cast<double>((i / 8) % 4);
    y[i] = 0.35 * (2.0 * fixtureUniform(generator) - 1.0);  // no signal
  }
  ColumnStore store;
  built(store.build(x.data(), n, numPredictors, 3));
  for (size_t j = 0; j < numPredictors; ++j)
    check(store.numCuts[j] == numValues[j] - 1,
          "the weighted columns' fixture has every cut between its values");

  CGMTreePrior prior;
  prior.splitProbabilities = weights.data();
  ConstantGaussianLeaf leaf{0.5};
  auto marginal = [&](const ConstantLeafScanBin& bin) {
    return leaf.logIntegratedLikelihood(k, sigma * sigma, bin.sumWeights,
                                        bin.sumWeightedResponse);
  };
  Rule rootRule;
  rootRule.variableIndex = 0;
  rootRule.setSplitIndex(0);
  RowedTree tree;
  auto nodeAtDepth = [&](size_t depth) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    if (depth == 0) return static_cast<int32_t>(0);
    tree.birth(store, 0, rootRule, y.data(), nullptr);
    return tree.at(0).leftChild;
  };

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261229u);
  GrowScratch scratch;
  for (size_t depth = 0; depth < 2; ++depth) {
    // one distribution for each way to weigh the columns from firstColumn on
    const size_t firstColumn = depth;
    const double growth = 0.95 / static_cast<double>((1 + depth) * (1 + depth));
    const double sumAvailable =
      std::accumulate(weights.begin() + firstColumn, weights.end(), 0.0);
    auto distribution = [&](auto columnProbability) {
      std::vector<double> logWeights(1);
      for (size_t j = firstColumn; j < numPredictors; ++j) {
        std::vector<ConstantLeafScanBin> bins(numValues[j]);
        ConstantLeafScanBin total, left;
        for (size_t i = 0; i < n; ++i) {
          if (depth == 1 && store.codeAt(0, i) > 0) continue;
          bins[store.codeAt(j, i)].addObservation(1.0, y[i]);
          total.addObservation(1.0, y[i]);
        }
        logWeights[0] = std::log(1.0 - growth) + marginal(total);
        for (size_t cut = 0; cut + 1 < numValues[j]; ++cut) {
          left.addBin(bins[cut]);
          ConstantLeafScanBin right;
          right.count = total.count - left.count;
          right.sumWeights = total.sumWeights - left.sumWeights;
          right.sumWeightedResponse =
            total.sumWeightedResponse - left.sumWeightedResponse;
          logWeights.push_back(std::log(growth * columnProbability(j) /
                                        static_cast<double>(store.numCuts[j])) +
                               marginal(left) + marginal(right));
        }
      }
      return normalizedFromLogWeights(logWeights);
    };
    std::vector<double> exact(
      distribution([&](size_t j) { return weights[j] / sumAvailable; }));

    std::vector<double> realized(exact.size(), 0.0);
    for (size_t draw = 0; draw < numDraws; ++draw) {
      int32_t node = nodeAtDepth(depth);
      std::vector<index_t> members = tree.rowsUnder(node);
      growTreeFromRoot(store, prior, leaf, rng, tree, node, members.data(),
                       rowScratch(n).spare(), y.data(), nullptr, k, sigma,
                       scratch);
      size_t cell = 0;
      if (!tree.at(node).isBottom()) {
        const Rule& rule(tree.at(node).rule);
        size_t column = static_cast<size_t>(rule.variableIndex);
        check(column >= firstColumn, "a used-up column is not split on");
        cell = 1 + static_cast<size_t>(rule.splitIndex());
        for (size_t j = firstColumn; j < column; ++j) cell += store.numCuts[j];
      }
      realized[cell] += 1.0;
    }

    auto pValue = [&](const std::vector<double>& expected) {
      return chiSquareUpperTail(
        chiSquareStatistic(realized, expected, static_cast<double>(numDraws)),
        static_cast<double>(expected.size() - 1));
    };
    double vsExact = pValue(exact);
    check(vsExact >= alpha,
          "grown rules take a column by its weight among those available");
    printf("  column weights at depth %zu: p %.3g exact", depth, vsExact);
    if (depth == 1) {
      double vsEvery =
        pValue(distribution([&](size_t j) { return weights[j]; }));
      double vsAlike = pValue(distribution([](size_t) { return 0.5; }));
      check(vsEvery < alpha && vsAlike < alpha,
            "the draw below the root tells the sum over every column and equal "
            "weights apart");
      printf(", %.3g summed over every column, %.3g equal weights", vsEvery,
             vsAlike);
    }
    printf("\n");
  }
  ext_rng_destroy(rng);
  printf("ok: grow with column weights\n");
}

}  // namespace

void runGrowTests(ext_rng* rng) {
  testDeterminismAndDrawCount();
  testVetoDrawsNothing();
  testGrownTreeWellFormed();
  testDeepGrowWithMissing();
  testCategoricalSplits();
  testPooledCategoricalGrow();
  testGrowThenContinue(rng);
  testGrowHonorsInteraction();
  testOrdinalMissingRowsAreRouted();
  testCategoricalExactDrawDistribution();
  testCategoricalPrefixDrawDistribution();
  testCategoricalGroupMassClosedForm();
  testCategoricalGrowGaugeAndCoins();
  testCategoricalGrowHonorsInteraction();
  testConditionalDistributionBelowRoot();
  testWeightedGrowDistribution();
  testColumnWeightsDistribution();
}
