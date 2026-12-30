// Needs the data/tree/model layers (CGMTreePrior) but not moves/chain/
// sampler/facade, so a touch there does not force this TU to recompile.
#include "assert.hpp"
#include "rowed_tree.hpp"

#include <external/random.h>

#include <bartcore/data.hpp>
#include <bartcore/tree.hpp>
#include <bartcore/model.hpp>

using namespace bartcore;

// the shared distribution checks (common.cpp), declared here so this TU stays
// off common.hpp and the layers it pulls in
double chiSquareStatistic(const std::vector<double>& counts,
                          const std::vector<double>& probabilities,
                          double numDraws);
double chiSquareUpperTail(double statistic, double df);

// Build x with a known partition structure and verify splitting mechanics.
static void testTreeMechanics() {
  const size_t n = 100;
  std::vector<double> x(n);
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = (double) i / (double) (n - 1);
    y[i] = x[i] < 0.5 ? 1.0 : 3.0;
  }

  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));

  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  checkNear(tree.at(0).sumWeightedResponse / tree.at(0).sumWeights, 2.0, 1e-12,
            "root average");

  // split at the median cut
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(49);
  tree.birth(store, 0, rule, y.data(), nullptr);

  const Node& left(tree.at(tree.at(0).leftChild));
  const Node& right(tree.at(tree.at(0).leftChild + 1));
  check(left.numObservations + right.numObservations == n,
        "birth partitions all observations");

  // verify against a direct count with the store's own codes
  size_t expectedLeft = 0;
  for (size_t i = 0; i < n; ++i)
    if (store.train.codes[i] <= 49) ++expectedLeft;
  check(left.numObservations == expectedLeft, "partition count matches codes");

  double leftSum = 0.0, rightSum = 0.0;
  for (size_t i = 0; i < n; ++i)
    (store.train.codes[i] <= 49 ? leftSum : rightSum) += y[i];
  checkNear(left.sumWeightedResponse, leftSum, 1e-12, "left child sum wz");
  checkNear(right.sumWeightedResponse, rightSum, 1e-12, "right child sum wz");

  // split interval of the left child is bounded by the parent's rule
  int32_t lo, hi;
  tree.splitInterval(store, tree.at(0).leftChild, 0, &lo, &hi);
  check(lo == 0 && hi == 48, "left child split interval");
  tree.splitInterval(store, tree.at(0).leftChild + 1, 0, &lo, &hi);
  check(lo == 50 && hi == 99, "right child split interval");

  // orphanChildren sums the children's sufficient statistics
  double mergedSumWZ = left.sumWeightedResponse + right.sumWeightedResponse;
  tree.orphanChildren(0);
  checkNear(tree.at(0).sumWeightedResponse, mergedSumWZ, 1e-12,
            "orphan merge sum wz");
  check(tree.at(0).isBottom(), "orphan clears children");

  printf("ok: tree mechanics\n");
}

static void testTreePriorMath() {
  // as many distinct values as cuts asked, so the grid is the evenly spaced 100
  const size_t n = 100;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = (double) i / (double) (n - 1);

  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));

  RowedTree tree;
  tree.initialize(n);

  CGMTreePrior prior;  // base 0.95, power 2

  checkNear(prior.growthProbability(tree, store, 0), 0.95, 1e-15,
            "root growth probability");

  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(49);
  tree.birth(store, 0, rule, y.data(), nullptr);
  int32_t left = tree.at(0).leftChild;

  checkNear(prior.growthProbability(tree, store, left), 0.95 / 4.0, 1e-15,
            "depth-1 growth probability");

  // single-split tree: log p = log(g0) + log(1/p) + log(1/numCuts)
  //                          + 2 log(1 - g1)
  double expected = std::log(0.95) + std::log(1.0) - std::log(100.0) +
                    2.0 * std::log(1.0 - 0.95 / 4.0);
  checkNear(prior.treeLogProbability(tree, store), expected, 1e-12,
            "tree log probability");

  printf("ok: tree prior math\n");
}

/// A node's growth probability and its two logs are read from a table of the
/// first depths. At every depth, past the table's end too, they are the bits
/// the formula gives, and still are after the base or the power is set again.
static void testGrowthTable() {
  const size_t n = 100, depth = 20;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = (double) i / (double) (n - 1);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));
  RowedTree tree;
  tree.initialize(n);
  std::vector<int32_t> path = {0};
  Rule rule;
  rule.variableIndex = 0;
  for (size_t d = 0; d < depth; ++d) {
    rule.setSplitIndex(static_cast<int32_t>(90 - d));
    tree.birth(store, path[d], rule, y.data(), nullptr);
    path.push_back(tree.at(path[d]).leftChild);
  }

  CGMTreePrior prior;
  const double settings[][2] = {{0.95, 2.0}, {0.95, 1.1}, {0.6, 1.1},
                                {0.95, 2.0}, {0.0, 2.0},  {1.0, 0.0}};
  bool same = true;
  for (const auto& [base, power] : settings) {
    prior.base = base;
    prior.power = power;
    for (size_t d = 0; d <= depth; ++d) {
      const double p = base / std::pow(1.0 + static_cast<double>(d), power);
      const CGMTreePrior::Growth growth = prior.growth(tree, store, path[d]);
      same = same && growth.probability == p &&
        growth.logProbability == std::log(p) &&
        growth.logComplement == std::log(1.0 - p) &&
        prior.growthProbability(tree, store, path[d]) == p;
    }
  }
  check(same, "a node grows with the probability the prior now set gives");

  // the split on cut 0 leaves its left child no cut
  rule.setSplitIndex(0);
  tree.birth(store, path[depth], rule, y.data(), nullptr);
  const CGMTreePrior::Growth none =
    prior.growth(tree, store, tree.at(path[depth]).leftChild);
  check(none.probability == 0.0 && none.logProbability == -HUGE_VAL &&
          none.logComplement == 0.0,
        "a node no column can split does not grow");
  printf("ok: the growth probabilities by depth\n");
}

/// test_split_probs_runout: two 0/1 columns of one cut each and a third of
/// split probability zero. Below a split on each, only the third is
/// available: drawSplitVariable called there directly names no column, and
/// with the column mask that clears the third the node cannot grow.
static void testSplitProbsRunout(ext_rng* rng) {
  const size_t n = 100;
  std::vector<double> x(n * 3), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 2);
    x[i + n] = static_cast<double>((i / 2) % 2);
    x[i + 2 * n] = static_cast<double>(i) / static_cast<double>(n - 1);
  }
  ColumnStore store;
  built(store.build(x.data(), n, 3, 100));

  RowedTree tree;
  tree.initialize(n);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(0);
  tree.birth(store, 0, rule, y.data(), nullptr);
  int32_t left = tree.at(0).leftChild;
  rule.variableIndex = 1;
  tree.birth(store, left, rule, y.data(), nullptr);
  int32_t runOut = tree.at(left).leftChild;

  const double probabilities[] = {0.5, 0.5, 0.0};
  CGMTreePrior prior;
  prior.splitProbabilities = probabilities;
  bool noColumn = true;
  for (int i = 0; i < 20; ++i)
    noColumn = noColumn &&
      prior.drawSplitVariable(tree, store, rng, runOut) == invalidVariable;
  check(noColumn, "split probs run-out: no column of positive probability "
                  "is left to draw");

  const std::uint8_t mask[] = {1, 1, 0};
  tree.setColumnMask(mask);
  check(prior.growthProbability(tree, store, runOut) == 0.0 &&
          prior.growthProbability(tree, store, 0) > 0.0,
        "split probs run-out: under the mask the node cannot grow");
  printf("ok: split probs run-out\n");
}

static void testCategoricalMechanics() {
  const size_t n = 120;
  // column 0: categorical with 4 levels; column 1: continuous
  std::vector<double> x(n * 2), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 4);
    x[i + n] = runif01();
    y[i] = static_cast<double>(i % 4);
  }

  ColumnKind types[] = {ColumnKind::categorical, ColumnKind::numeric};
  ColumnStore store;
  built(store.build(x.data(), n, 2, 10, false, types));

  check(store.categoryCounts[0] == 4,
        "categorical column counts its categories");
  check(store.cutPoints[0].empty(), "categorical column keeps no cut points");
  bool codesMatch = true;
  for (size_t i = 0; i < n; ++i)
    codesMatch &= store.train.codes[i] == static_cast<xint_t>(i % 4);
  check(codesMatch, "categorical codes are the values");
  check(store.categoricalValueIsValid(0, 3.0) &&
          !store.categoricalValueIsValid(0, 4.0) &&
          !store.categoricalValueIsValid(0, 1.5),
        "categorical value validity");

  // rule sending {1, 3} right partitions by bit test
  std::vector<index_t> indices(n);
  RowedTree tree;
  tree.initialize(n);
  Rule rule;
  rule.variableIndex = 0;
  rule.setCategoryDirections((1u << 1) | (1u << 3));
  tree.birth(store, 0, rule, y.data(), nullptr);

  const Node& left(tree.at(tree.at(0).leftChild));
  const Node& right(tree.at(tree.at(0).leftChild + 1));
  check(left.numObservations == n / 2 && right.numObservations == n / 2,
        "categorical partition splits by mask");
  bool sidesMatch = true;
  for (index_t i : tree.rowsUnder(tree.at(0).leftChild)) {
    size_t category = i % 4;
    sidesMatch &= category == 0 || category == 2;
  }
  check(sidesMatch, "left side holds only left-bound categories");
  checkNear(left.sumWeightedResponse / left.sumWeights, (0.0 + 2.0) / 2.0, 1e-12,
            "left average by category");

  // reachability filters through nested rules
  check(tree.reachableCategories(store, 0, 0) == 0xfu,
        "root reaches all categories");
  check(tree.reachableCategories(store, tree.at(0).leftChild, 0) ==
          ((1u << 0) | (1u << 2)),
        "left child reaches left-bound categories");
  check(tree.reachableCategories(store, tree.at(0).leftChild + 1, 0) ==
          ((1u << 1) | (1u << 3)),
        "right child reaches right-bound categories");
  check(tree.variableAvailable(store, tree.at(0).leftChild, 0),
        "two reachable categories keep the variable available");

  // a second split below exhausts one side
  Rule childRule;
  childRule.variableIndex = 0;
  childRule.setCategoryDirections(1u << 2);
  tree.birth(store, tree.at(0).leftChild, childRule, y.data(), nullptr);
  int32_t grandLeft = tree.at(tree.at(0).leftChild).leftChild;
  check(tree.reachableCategories(store, grandLeft, 0) == (1u << 0),
        "grandchild reaches a single category");
  check(!tree.variableAvailable(store, grandLeft, 0),
        "one reachable category exhausts the variable");

  // routing agrees with the partitions, including a code override
  bool routesMatch = true;
  for (size_t i = 0; i < n; i += 7) {
    int32_t leaf = tree.findBottomNodeForObservation(store, i);
    const std::vector<index_t> held = tree.rowsUnder(leaf);
    routesMatch &= std::find(held.begin(), held.end(), i) != held.end();
  }
  check(routesMatch, "categorical routing matches partitions");
  int32_t overridden = tree.findBottomNodeForObservation(
    store, 0, 0, static_cast<xint_t>(3));
  check(overridden == tree.at(0).leftChild + 1,
        "code override routes to the right side");

  printf("ok: categorical mechanics\n");
}

static void testCategoricalPriorMath(ext_rng* rng) {
  const size_t n = 120;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i % 5);

  ColumnKind types[] = {ColumnKind::categorical};
  ColumnStore store;
  built(store.build(x.data(), n, 1, 10, false, types));

  RowedTree tree;
  tree.initialize(n);

  CGMTreePrior prior;

  // R = 5 reachable: 2^5 - 2 = 30 valid assignments, drawn uniformly with
  // unreachable bits (none here) zero and neither side empty
  const int numDraws = 60000;
  std::vector<int> patternCounts(1u << 5, 0);
  for (int i = 0; i < numDraws; ++i) {
    Rule rule = prior.drawRuleForVariable(tree, store, rng, 0, 0);
    check(rule.categoryDirections() > 0 && rule.categoryDirections() < 31u + 1u &&
            rule.categoryDirections() != 31u,
          "categorical draw leaves neither side empty");
    ++patternCounts[rule.categoryDirections()];
  }
  bool uniform = patternCounts[0] == 0 && patternCounts[31] == 0;
  double expected = static_cast<double>(numDraws) / 30.0;
  for (std::uint32_t pattern = 1; pattern < 31; ++pattern)
    uniform = uniform &&
      std::fabs(patternCounts[pattern] - expected) < 5.0 * std::sqrt(expected);
  check(uniform, "categorical rule draw is uniform over valid assignments");

  Rule rootRule;
  rootRule.variableIndex = 0;
  rootRule.setCategoryDirections((1u << 3) | (1u << 4));
  tree.birth(store, 0, rootRule, y.data(), nullptr);
  checkNear(prior.ruleForVariableLogProbability(tree, store, 0),
            -std::log(30.0), 1e-13, "root categorical rule probability");

  // left child reaches {0, 1, 2}: R = 3 gives 2^3 - 2 = 6
  Rule childRule;
  childRule.variableIndex = 0;
  childRule.setCategoryDirections(1u << 1);
  tree.birth(store, tree.at(0).leftChild, childRule, y.data(), nullptr);
  checkNear(prior.ruleForVariableLogProbability(tree, store, tree.at(0).leftChild),
            -std::log(6.0), 1e-13, "child categorical rule probability");

  // full tree log probability: root splits (g0), children of root: left
  // splits (g1), right leaf (1 - g1'); right of root reaches {3,4} so g1'
  // uses availability; grandchildren reach single categories, forced leaves
  double g0 = prior.growthProbability(tree, store, 0);
  double g1 = prior.growthProbability(tree, store, tree.at(0).leftChild);
  double gRight = prior.growthProbability(tree, store, tree.at(0).leftChild + 1);
  int32_t leftChild = tree.at(0).leftChild;
  double gGrandLeft = prior.growthProbability(tree, store, tree.at(leftChild).leftChild);
  double gGrandRight = prior.growthProbability(tree, store, tree.at(leftChild).leftChild + 1);
  // the left child's rule sends category 1 right: its left grandchild
  // reaches {0, 2} and can grow, the right reaches only {1} and cannot
  check(gGrandLeft != 0.0, "two-category node can grow");
  check(gGrandRight == 0.0, "single-category node cannot grow");
  double expectedLogProbability =
    std::log(g0) - std::log(30.0) +
    std::log(g1) - std::log(6.0) +
    std::log(1.0 - gRight) +
    std::log(1.0 - gGrandLeft) + std::log(1.0 - gGrandRight);
  checkNear(prior.treeLogProbability(tree, store), expectedLogProbability,
            1e-12, "categorical tree log probability");

  printf("ok: categorical prior math\n");
}

static void testPooledMaskMechanics(ext_rng* rng) {
  // columns past 63 categories store per-tree pooled mask words; exercise
  // the partition kernel, reachability, draws, the pool's compaction, and
  // the flattened side channel (docs/design/pooled-masks.md)
  const size_t K = 70;  // ceil(71 / 64) = 2 words
  const size_t n = 10 * K;
  std::vector<double> x(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    size_t category = (i * 37) % K;
    x[i] = static_cast<double>(category);
    y[i] = (category % 3 == 0 ? 2.0 : 0.0) + 0.3 * (runif01() - 0.5);
  }

  ColumnKind types[] = {ColumnKind::categorical};
  ColumnStore store;
  built(store.build(x.data(), n, 1, 10, false, types));
  check(store.categoryCounts[0] == K, "pooled column counts its categories");
  check(store.columnIsPooled(0) && store.hasPooledCategorical,
        "pooled tier predicates");
  check(maskWordsForCount(K) == 2, "70 categories need two words");
  check(missingCategoryCode(K) == 70 &&
          store.codeFor(0, std::nan("")) == 70,
        "a pooled column's missing code is K");

  // a hand-built rule whose direction bits straddle both words
  std::vector<index_t> indices(n);
  RowedTree tree;
  tree.initialize(n);
  size_t offset = tree.allocateMask(2);
  {
    std::uint64_t* words = tree.mutableMaskWordsFor(offset);
    maskSetBit(words, 1);
    maskSetBit(words, 40);
    maskSetBit(words, 64);
    maskSetBit(words, 69);
  }
  Rule rule;
  rule.variableIndex = 0;
  rule.setMaskOffset(offset);
  tree.birth(store, 0, rule, y.data(), nullptr);
  const Node& left(tree.at(tree.at(0).leftChild));
  const Node& right(tree.at(tree.at(0).leftChild + 1));
  size_t expectedRight = 0;
  for (size_t i = 0; i < n; ++i) {
    size_t category = (i * 37) % K;
    if (category == 1 || category == 40 || category == 64 || category == 69)
      ++expectedRight;
  }
  check(right.numObservations == expectedRight &&
          left.numObservations == n - expectedRight,
        "pooled mask partitions across words");
  bool sidesMatch = true;
  for (index_t i : tree.rowsUnder(tree.at(0).leftChild + 1)) {
    size_t category = (i * 37) % K;
    sidesMatch &= category == 1 || category == 40 || category == 64 ||
                  category == 69;
  }
  check(sidesMatch, "right side holds only right-bound categories");

  std::vector<std::uint64_t> reachable;
  tree.reachableCategoryWords(store, tree.at(0).leftChild + 1, 0, reachable);
  check(maskEquals(reachable.data(), tree.maskWordsFor(tree.at(0).rule), 2),
        "right child reaches the mask's categories");
  tree.reachableCategoryWords(store, tree.at(0).leftChild, 0, reachable);
  check(maskPopcount(reachable.data(), 2) == K - 4 &&
          !maskTestBit(reachable.data(), 40) &&
          maskTestBit(reachable.data(), 0) &&
          maskTestBit(reachable.data(), 68),
        "left child reaches the complement");

  // each pooled direction bit is marginally 1/2 under the uniform prior on
  // assignments that leave neither side empty
  RowedTree drawTree;
  drawTree.initialize(n);
  CGMTreePrior prior;
  const int numDraws = 20000;
  std::vector<int> bitCounts(K, 0);
  bool neverEmpty = true;
  for (int d = 0; d < numDraws; ++d) {
    size_t mark = drawTree.maskPoolMark();
    Rule drawn = prior.drawRuleForVariable(drawTree, store, rng, 0, 0);
    const std::uint64_t* words = drawTree.maskWordsFor(drawn);
    size_t numRight = maskPopcount(words, 2);
    neverEmpty &= numRight > 0 && numRight < K;
    for (size_t bit = 0; bit < K; ++bit)
      bitCounts[bit] += maskTestBit(words, static_cast<std::uint32_t>(bit))
        ? 1 : 0;
    drawTree.truncateMaskPool(mark);
  }
  check(neverEmpty, "pooled draws leave neither side empty");
  bool marginsMatch = true;
  double tolerance = 5.0 * std::sqrt(0.25 * numDraws);
  for (size_t bit = 0; bit < K; ++bit)
    marginsMatch &= std::fabs(bitCounts[bit] - 0.5 * numDraws) < tolerance;
  check(marginsMatch, "pooled draw direction bits are marginally uniform");
  checkNear(prior.ruleForVariableLogProbability(tree, store, 0),
            -(70.0 * std::log(2.0) + std::log1p(-std::pow(2.0, -69.0))),
            1e-13, "pooled rule probability uses the closed form");

  // compaction: strand garbage past the high-water mark, then verify the
  // live rule's words survive at a fresh offset and still partition
  std::vector<std::uint64_t> liveMask(tree.maskWordsFor(tree.at(0).rule),
                                      tree.maskWordsFor(tree.at(0).rule) + 2);
  for (int g = 0; g < 200; ++g) tree.allocateMask(2);
  tree.compactMaskPoolIfNeeded(store);
  check(tree.maskPool.size() == 2, "compaction keeps only live masks");
  check(maskEquals(tree.maskWordsFor(tree.at(0).rule), liveMask.data(), 2),
        "compaction preserves mask contents");
  tree.place(store);
  check(tree.at(tree.at(0).leftChild + 1).numObservations == expectedRight,
        "compacted rules still partition");

  // the flattened side channel: offsets sequential in pre-order, category
  // bits only, gauge re-checked on rebuild
  std::vector<FlatNode> flat;
  std::vector<std::uint64_t> flatMasks;
  std::vector<double> paramByNode(tree.nodes.size(), 0.0);
  tree.flatten(store, paramByNode.data(), flat, nullptr, 1, nullptr,
               &flatMasks);
  check(flat.size() == 3 && flatMasks.size() == 2 &&
          flatKindOf(flat[0]) == FlatKind::categoricalPooled &&
          flat[0].maskOffset == 0 && flat[0].numMaskWords == 2,
        "pooled flatten emits the side channel");
  check(maskEquals(flatMasks.data(), liveMask.data(), 2),
        "flattened words match the live mask");
  check(flatTreeIsWellFormed(store, flat.data(), flat.size(),
                             flatMasks.data(), flatMasks.size()),
        "pooled flat tree is well formed");
  check(!flatTreeIsWellFormed(store, flat.data(), flat.size()),
        "a missing mask channel is rejected");

  std::vector<double> rebuiltParams;
  RowedTree rebuilt;
  rebuilt.initialize(n);
  check(rebuilt.buildFromFlat(store, flat.data(), flat.size(), rebuiltParams,
                              1, nullptr, flatMasks.data(), flatMasks.size()),
        "pooled tree rebuilds from flat");
  check(maskEquals(rebuilt.maskWordsFor(rebuilt.at(0).rule),
                   liveMask.data(), 2),
        "pooled mask round-trips exactly");

  flat[0].maskOffset = 1;  // offsets must be the running cursor
  rebuilt.initialize(n);
  check(!rebuilt.buildFromFlat(store, flat.data(), flat.size(), rebuiltParams,
                               1, nullptr, flatMasks.data(),
                               flatMasks.size()),
        "a non-sequential mask offset is rejected");
  flat[0].maskOffset = 0;
  std::vector<std::uint64_t> badMasks(flatMasks);
  maskSetBit(badMasks.data(), 70);  // the missing position must stay clear
  rebuilt.initialize(n);
  check(!rebuilt.buildFromFlat(store, flat.data(), flat.size(), rebuiltParams,
                               1, nullptr, badMasks.data(), badMasks.size()),
        "mask bits past the categories are rejected");

  // missing values compose: the NA pseudo-category is bit K
  std::vector<double> xMissing(x);
  xMissing[0] = std::nan("");
  xMissing[7] = std::nan("");
  ColumnStore storeMissing;
  built(storeMissing.build(xMissing.data(), n, 1, 10, false, types));
  check(storeMissing.categoryCounts[0] == K &&
          storeMissing.hasMissing[0] == 1 &&
          storeMissing.train.codes[0] == 70,
        "pooled NA takes code K");
  RowedTree missingTree;
  missingTree.initialize(n);
  missingTree.reachableCategoryWords(storeMissing, 0, 0, reachable);
  check(maskPopcount(reachable.data(), 2) == K + 1 &&
          maskTestBit(reachable.data(), 70),
        "the missing pseudo-category enters the reachable set");

  printf("ok: pooled mask mechanics\n");
}

static void testMissingMechanics() {
  const size_t n = 90;
  double na = std::nan("");
  std::vector<double> x(n * 2), y(n);
  size_t numMissingOrdinal = 0, numMissingCategorical = 0;
  for (size_t i = 0; i < n; ++i) {
    if (i % 3 == 0) { x[i] = na; ++numMissingOrdinal; }
    else x[i] = runif01();
    if (i % 5 == 0) { x[i + n] = na; ++numMissingCategorical; }
    else x[i + n] = static_cast<double>(i % 4);
    y[i] = runif01();
  }
  ColumnKind types[] = {ColumnKind::numeric, ColumnKind::categorical};
  ColumnStore store;
  built(store.build(x.data(), n, 2, 10, false, types));

  // an ordinal rule routes the reserved code by its missing direction
  std::vector<index_t> indices(n);
  RowedTree tree;
  tree.initialize(n);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(4);
  rule.setMissingGoesRight(true);
  check(rule.splitIndex() == 4 && rule.missingGoesRight(),
        "rule accessors pack the split index and missing direction");
  tree.birth(store, 0, rule, y.data(), nullptr);

  size_t missingOnRight = 0;
  for (index_t i : tree.rowsUnder(tree.at(0).leftChild + 1))
    if (store.train.codes[i] == naCode) ++missingOnRight;
  size_t missingOnLeft = 0;
  for (index_t i : tree.rowsUnder(tree.at(0).leftChild))
    if (store.train.codes[i] == naCode) ++missingOnLeft;
  check(missingOnRight == numMissingOrdinal && missingOnLeft == 0,
        "missing ordinal rows all route by the rule's direction");

  RowedTree treeLeft;
  treeLeft.initialize(n);
  Rule ruleLeft;
  ruleLeft.variableIndex = 0;
  ruleLeft.setSplitIndex(4);
  treeLeft.birth(store, 0, ruleLeft, y.data(), nullptr);
  size_t missingOnLeft2 = 0;
  for (index_t i : treeLeft.rowsUnder(treeLeft.at(0).leftChild))
    if (store.train.codes[i] == naCode) ++missingOnLeft2;
  check(missingOnLeft2 == numMissingOrdinal,
        "the canonical zero direction sends missing rows left");

  // a categorical rule treats missing as one more category: the reachable
  // mask seeds it and a rule can isolate it
  RowedTree catTree;
  catTree.initialize(n);
  check(catTree.reachableCategories(store, 0, 1) ==
          (0xfull | Rule::missingDirectionBit),
        "the reachable mask includes the missing category");
  Rule catRule;
  catRule.variableIndex = 1;
  catRule.setCategoryDirections(Rule::missingDirectionBit);
  catTree.birth(store, 0, catRule, y.data(), nullptr);
  const Node& catRight(catTree.at(catTree.at(0).leftChild + 1));
  check(catRight.numObservations == numMissingCategorical,
        "a mask can send exactly the missing rows down one side");
  check(catTree.reachableCategories(store, catTree.at(0).leftChild, 1) ==
          0xfull &&
        catTree.reachableCategories(store, catTree.at(0).leftChild + 1, 1) ==
          Rule::missingDirectionBit,
        "children inherit the filtered missing category");

  // the flat format moves the missing direction out of the value
  std::vector<double> params(tree.nodes.size(), 0.0);
  std::vector<FlatNode> flat;
  tree.flatten(store, params.data(), flat);
  check((flat[0].flags & flatMissingGoesRight) != 0 &&
          flatKindOf(flat[0]) == FlatKind::ordinal &&
          flat[0].value == store.cutPoints[0][4],
        "an ordinal flat node carries its missing direction in flags");

  std::vector<double> catParams(catTree.nodes.size(), 0.0);
  std::vector<FlatNode> catFlat;
  catTree.flatten(store, catParams.data(), catFlat);
  check(flatKindOf(catFlat[0]) == FlatKind::categoricalInline &&
          catFlat[0].mask == 0 &&
          (catFlat[0].flags & flatMissingGoesRight) != 0,
        "a missing-only mask flattens to an empty mask plus the flag");
  check(flatTreeIsWellFormed(store, catFlat.data(), catFlat.size()),
        "the missing-only mask is well formed");

  RowedTree rebuilt;
  rebuilt.initialize(n);
  std::vector<double> rebuiltParams;
  check(rebuilt.buildFromFlat(store, catFlat.data(), catFlat.size(),
                              rebuiltParams),
        "a flat tree with a missing direction rebuilds");
  check(rebuilt.at(0).rule.categoryDirections() == Rule::missingDirectionBit,
        "the rebuilt rule recovers the missing direction");

  // the tag is the MECHANIC axis: an ordered factor splits by threshold, so
  // its rules tag ordinal and round-trip through the ordinal payload arm
  ColumnKind orderedTypes[] = {ColumnKind::numeric, ColumnKind::orderedFactor};
  ColumnStore orderedStore;
  built(orderedStore.build(x.data(), n, 2, 10, false, orderedTypes));
  RowedTree orderedTree;
  orderedTree.initialize(n);
  Rule orderedRule;
  orderedRule.variableIndex = 1;
  orderedRule.setSplitIndex(1);
  orderedTree.birth(orderedStore, 0, orderedRule, y.data(), nullptr);
  std::vector<double> orderedParams(orderedTree.nodes.size(), 0.0);
  std::vector<FlatNode> orderedFlat;
  orderedTree.flatten(orderedStore, orderedParams.data(), orderedFlat);
  check(expectedFlatKind(orderedStore, 1) == FlatKind::ordinal &&
          flatKindOf(orderedFlat[0]) == FlatKind::ordinal &&
          orderedFlat[0].value == orderedStore.cutPoints[1][1],
        "an ordered-factor rule flattens with the ordinal tag");
  check(flatTreeIsWellFormed(orderedStore, orderedFlat.data(),
                             orderedFlat.size()),
        "an ordered-factor flat tree is well formed");
  // and a mis-tagged node is refused by the one shared predicate
  std::vector<FlatNode> misTagged(orderedFlat);
  setFlatKind(misTagged[0], FlatKind::categoricalInline);
  check(!flatTreeIsWellFormed(orderedStore, misTagged.data(),
                              misTagged.size()),
        "a categorical tag on an ordered-factor column is refused");
  RowedTree orderedRebuilt;
  orderedRebuilt.initialize(n);
  std::vector<double> orderedRebuiltParams;
  check(orderedRebuilt.buildFromFlat(orderedStore, orderedFlat.data(),
                                     orderedFlat.size(), orderedRebuiltParams) &&
          orderedRebuilt.at(0).rule.splitIndex() == 1,
        "an ordered-factor flat tree rebuilds onto its cut grid");
  check(!orderedRebuilt.buildFromFlat(orderedStore, misTagged.data(),
                                      misTagged.size(), orderedRebuiltParams),
        "the rebuild refuses the mis-tagged node too");

  // raw-value replay routes NaN by the flag
  std::vector<std::uint32_t> counts(flat.size());
  countFlatRows(FlatTree{{flat.data(), flat.size()}},
                DenseColumns{x.data(), n}, n, counts.data());
  size_t expectedRight = 0;
  for (size_t i = 0; i < n; ++i)
    if (isNA(x[i]) || x[i] > store.cutPoints[0][4]) ++expectedRight;
  check(counts[2] == expectedRight,
        "replay against raw values routes NaN by the stored direction");

  FlatNode bad = catFlat[0];
  bad.flags |= 0x8u;  // a bit outside the missing flag and the kind field
  std::vector<FlatNode> badTree(catFlat);
  badTree[0] = bad;
  check(!flatTreeIsWellFormed(store, badTree.data(), badTree.size()),
        "unknown flag bits are malformed");
  std::vector<FlatNode> badLeaf(catFlat);
  badLeaf[1].flags = flatMissingGoesRight;
  check(!flatTreeIsWellFormed(store, badLeaf.data(), badLeaf.size()),
        "a flagged leaf is malformed");
  printf("ok: missing mechanics\n");
}

namespace {

// A predictor source that presents store column j at some other column of a
// dense block - the shape any mapped source has. Every read the flat replay
// makes must come through column(): the routing hoist and, just as much, the
// leaf covariate loads, which index by the STORE column. A read that bypasses
// the reader lands on whichever column happens to sit at that block position,
// which is a wrong prediction rather than a crash.
struct MappedColumns {
  const double* values;
  size_t numRows;
  const size_t* positions;
  DenseColumnReader column(size_t j) const {
    return DenseColumnReader{values + positions[j] * numRows};
  }
};

}  // namespace

// A mapped source must reach the dense block's fits for every leaf shape the
// flat replay knows. Two mappings: one that moves every column, and one that
// leaves both split variables in place so that only the leaf covariate reads
// can tell the mapped source from the raw block underneath it. Column 4 is a
// POOLED categorical, whose direction bits live in the side channel rather
// than the record: grow-from-root now places such rules, so the tier is
// load-bearing on every path a saved forest is replayed through.
static void testMappedSourceReplay() {
  const size_t n = 40, p = 5;
  std::vector<double> storeBlock(n * p);
  for (size_t i = 0; i < n; ++i) {
    double t = static_cast<double>(i);
    storeBlock[i] = t / static_cast<double>(n - 1);
    storeBlock[n + i] = std::sin(t);
    storeBlock[2 * n + i] = static_cast<double>(i % 4);
    storeBlock[3 * n + i] = std::cos(0.5 * t);
    storeBlock[4 * n + i] = static_cast<double>((i * 11) % 70);  // 70 levels
  }
  // missing routes by the flag and enters a leaf at the standardized mean
  storeBlock[7] = std::nan("");
  storeBlock[n + 11] = std::nan("");
  storeBlock[2 * n + 3] = std::nan("");
  storeBlock[4 * n + 25] = std::nan("");  // a row that reaches the pooled rule

  const size_t positionsA[p] = {2, 3, 4, 1, 0};  // every column moves
  const size_t positionsB[p] = {0, 3, 2, 1, 4};  // only the leaf covariates move
  std::vector<double> blockA(n * p), blockB(n * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < n; ++i) {
      blockA[positionsA[j] * n + i] = storeBlock[j * n + i];
      blockB[positionsB[j] * n + i] = storeBlock[j * n + i];
    }
  MappedColumns mappedA{blockA.data(), n, positionsA};
  MappedColumns mappedB{blockB.data(), n, positionsB};

  // root: ordinal split on store column 0, missing right; left child: inline
  // categorical split on store column 2, missing left; right child: pooled
  // categorical split on store column 4, whose directions live in the side
  // channel; four leaves
  std::vector<FlatNode> flat(7);
  flat[0].variable = 0;
  flat[0].value = 0.5;
  setFlatKind(flat[0], FlatKind::ordinal);
  flat[0].flags |= flatMissingGoesRight;
  flat[1].variable = 2;
  flat[1].mask = 0x6ull;
  setFlatKind(flat[1], FlatKind::categoricalInline);
  flat[2].value = 1.5;
  flat[3].value = -0.75;
  flat[4].variable = 4;
  flat[4].maskOffset = 0;
  flat[4].numMaskWords = 2;
  setFlatKind(flat[4], FlatKind::categoricalPooled);
  flat[5].value = 0.25;
  flat[6].value = -1.25;
  // codes the pooled subtree really holds; category 68 lands in the second
  // word, so the channel spans both
  const std::uint64_t maskChannel[2] = {
    (1ull << 21) | (1ull << 43) | (1ull << 61), 1ull << 4};

  // leaf covariates are store columns 1 and 3, which both mappings move
  const size_t covariates[2] = {1, 3};
  const double means[2] = {0.1, -0.2};
  const double sds[2] = {0.8, 1.25};
  const double slopes[8] = {0.5, -1.5, 2.0, 0.25, -0.75, 1.0, 0.3, -0.6};

  // every replay a source reaches, run over one source
  struct Replay {
    std::vector<std::uint32_t> counts;
    std::vector<double> scalar, linear;
    bool operator==(const Replay&) const = default;
  };
  auto replayWith = [&]<typename Columns>(const Columns& source,
                                          const std::uint64_t* masks,
                                          size_t numRows) {
    Replay out{std::vector<std::uint32_t>(flat.size()),
               std::vector<double>(numRows, 0.0),
               std::vector<double>(numRows, 0.0)};
    const std::span<const FlatNode> nodes(flat.data(), flat.size());
    countFlatRows(FlatTree{nodes, masks}, source, numRows, out.counts.data());
    replayConstantLeaves(FlatTree{nodes, masks}, source, numRows,
                         Add{out.scalar.data()});
    // linear leaves a part of the rows at a time, on that part's covariates
    const size_t part = routeBlock - 5;
    std::vector<double> u(part * 2);
    for (size_t begin = 0; begin < numRows; begin += part) {
      const size_t end = std::min(begin + part, numRows);
      for (size_t j = 0; j < 2; ++j)
        standardizeColumn(source.column(covariates[j]), begin, end, means[j],
                          sds[j], 2, u.data() + j);
      replayLinearLeaves(FlatTree{nodes, masks, slopes}, source, u,
                         std::size_t(2), begin, end, Add{out.linear.data()});
    }
    return out;
  };
  auto replay = [&](const auto& source) {
    return replayWith(source, maskChannel, n);
  };

  Replay dense = replay(DenseColumns{storeBlock.data(), n});
  check(replay(mappedA) == dense, "a mapped source replays like its block");
  check(replay(mappedB) == dense,
        "a split-stable mapping replays like its block");
  // the pooled rule's directions are in the channel and nowhere else: replayed
  // against an empty one every row of that subtree goes left instead
  const std::uint64_t emptyChannel[2] = {0, 0};
  check(replayWith(DenseColumns{storeBlock.data(), n}, emptyChannel, n)
            .counts != dense.counts,
        "the pooled rule routes by its side channel, not by the record");

  // the block over and over, which takes the replay more than one block of
  // rows and leaves it a partial one: each copy replays as the first
  const size_t numCopied = 2 * routeBlock + 9;
  std::vector<double> copied(numCopied * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < numCopied; ++i)
      copied[j * numCopied + i] = storeBlock[j * n + i % n];
  const Replay many =
    replayWith(DenseColumns{copied.data(), numCopied}, maskChannel, numCopied);
  bool copiesAgree = many.counts[0] == numCopied &&
                     many.counts[1] + many.counts[4] == numCopied &&
                     many.counts[2] + many.counts[3] == many.counts[1];
  for (size_t i = 0; i < numCopied; ++i)
    copiesAgree &= many.scalar[i] == dense.scalar[i % n] &&
                   many.linear[i] == dense.linear[i % n];
  check(copiesAgree, "a replay of several blocks of rows replays each alike");

  // reading mapping A's block at the store index moves the routing, since A
  // moves both split variables
  Replay bypassedA = replay(DenseColumns{blockA.data(), n});
  check(bypassedA.counts != dense.counts,
        "the routing hoist follows the store column");
  // mapping B leaves both split variables in place, so it routes identically
  // to its own block: these inequalities are the leaf covariate reads alone,
  // and they fail the moment one of them bypasses the reader
  Replay bypassedB = replay(DenseColumns{blockB.data(), n});
  check(bypassedB.counts == dense.counts && bypassedB.scalar == dense.scalar,
        "the split-stable mapping does not move the routing");
  check(bypassedB.linear != dense.linear,
        "the linear leaf's covariate reads follow the store column");

  printf("ok: mapped source replay\n");
}

// CGM's rule mass for one split variable, on both column kinds. A column that
// carries missing values doubles its rule space: under MIA every cut comes in
// two rules, one sending the missing rows left and one right, so the uniform
// over rules owes an extra log 2 that a plain column does not. The factor
// enters treeLogProbability and so both MH ratios, but it CANCELS whenever a
// proposal redraws a rule on the same variable - which is every proposal the
// suite's structural checks can see. Only a ratio moving BETWEEN a
// missing-bearing column and a plain one carries it, so it is pinned directly
// here, against the closed form, at a root and below one.
static void testRuleMassByColumnKind() {
  const size_t n = 64, p = 2;
  std::vector<double> x(n * p), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) {
    double value = (double) (i % 8) / 7.0;
    x[i] = value;          // column 0 carries missing values
    x[i + n] = value;      // column 1 does not
  }
  // missing in one row of each value, so both columns keep their eight
  for (size_t i = 0; i < 8; ++i) x[i] = std::nan("");

  ColumnStore store;
  built(store.build(x.data(), n, p, 8));
  check(store.hasMissing[0] == 1 && store.hasMissing[1] == 0,
        "one column of the rule-mass fixture carries missing values");
  check(store.numCuts[0] == store.numCuts[1],
        "and both columns carry the same cut grid");
  double numCuts = (double) store.numCuts[0];

  RowedTree tree;
  CGMTreePrior prior;
  Rule rule;

  auto ruleMass = [&](int32_t variable, int32_t splitIndex) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), nullptr);
    rule.variableIndex = variable;
    rule.setSplitIndex(splitIndex);
    tree.birth(store, 0, rule, y.data(), nullptr);
    return prior.ruleForVariableLogProbability(tree, store, 0);
  };
  int32_t middle = (int32_t) store.numCuts[0] / 2;
  checkNear(ruleMass(1, middle), -std::log(numCuts), 1e-14,
            "a plain ordinal column spreads its mass over its cuts");
  checkNear(ruleMass(0, middle), -std::log(2.0 * numCuts), 1e-14,
            "a missing-bearing column owes the log 2 its two directions cost");

  // below the root the interval narrows, and the doubling still applies to it
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  rule.variableIndex = 0;
  rule.setSplitIndex(middle);
  tree.birth(store, 0, rule, y.data(), nullptr);
  int32_t left = tree.at(0).leftChild;
  Rule childRule;
  childRule.variableIndex = 0;
  childRule.setSplitIndex(0);
  tree.birth(store, left, childRule, y.data(), nullptr);
  checkNear(prior.ruleForVariableLogProbability(tree, store, left),
            -std::log(2.0 * (double) middle), 1e-14,
            "and owes it against the ancestor-narrowed interval too");

  printf("ok: rule mass by column kind\n");
}

/// A flat tree no sampler writes: a parent and its left child split one
/// column at one value. Beside missing values both sides of the child stay
/// occupied - the parent sends them left with the present rows at or below
/// the value, the child sends them right - so the empty-side test spares it.
/// The build marks the tree, the collapse merges the child and clears the
/// mark, and the same nodes on distinct values in order build unmarked.
// A weighted column's rule mass is its cut's weight over the interval's sum,
// at the root and against an ancestor-narrowed interval, and the tree's log
// probability sums those; the draw realizes the same shares.
static void testWeightedRuleMass() {
  const size_t n = 40;
  const double values[] = {0.0, 1.0, 3.0, 10.0};  // widths 1, 2, 7
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = values[i % 4];
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));
  check(store.numCuts[0] == 3 && store.cutsWeighted(0) &&
          store.cutIntervalMass(0, 0, 2) == 10.0,
        "the weighted fixture holds three cuts of total weight 10");

  RowedTree tree;
  CGMTreePrior prior;
  auto split = [&](int32_t node, int32_t index) {
    Rule rule;
    rule.variableIndex = 0;
    rule.setSplitIndex(index);
    tree.birth(store, node, rule, y.data(), nullptr);
  };
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  split(0, 2);
  int32_t left = tree.at(0).leftChild;
  split(left, 1);
  checkNear(prior.ruleForVariableLogProbability(tree, store, 0),
            std::log(7.0 / 10.0), 1e-15, "a root rule weighs w over the sum");
  checkNear(prior.ruleForVariableLogProbability(tree, store, left),
            std::log(2.0 / 3.0), 1e-15,
            "and against the ancestor-narrowed interval");
  // the left child's left child still holds cut 0; its right child and the
  // root's right child hold none
  double g1 = 0.95 / 4.0, g2 = 0.95 / 9.0;
  double expected = std::log(0.95) + std::log(0.7) + std::log(g1) +
                    std::log(2.0 / 3.0) + std::log(1.0 - g2) + 0.0;
  checkNear(prior.treeLogProbability(tree, store), expected, 1e-12,
            "the tree's log probability sums the weighted rule masses");

  // the draws: 0.1, 0.2, 0.7 at the root, 1/3 and 2/3 below it, from a
  // generator of the test's own so no other suite's stream shifts
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261009u);
  const size_t numDraws = 30000;
  std::vector<double> atRoot(3, 0.0), below(2, 0.0);
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  for (size_t d = 0; d < numDraws; ++d)
    atRoot[static_cast<size_t>(
      prior.drawRuleForVariable(tree, store, rng, 0, 0).splitIndex())] += 1.0;
  split(0, 2);
  for (size_t d = 0; d < numDraws; ++d) {
    int32_t index =
      prior.drawRuleForVariable(tree, store, rng, tree.at(0).leftChild, 0)
        .splitIndex();
    check(index >= 0 && index <= 1, "a draw stays inside its interval");
    below[static_cast<size_t>(index)] += 1.0;
  }
  ext_rng_destroy(rng);
  double pRoot = chiSquareUpperTail(
    chiSquareStatistic(atRoot, {0.1, 0.2, 0.7}, numDraws), 2.0);
  double pBelow = chiSquareUpperTail(
    chiSquareStatistic(below, {1.0 / 3.0, 2.0 / 3.0}, numDraws), 1.0);
  check(pRoot > 1e-3 && pBelow > 1e-3,
        "the draw realizes the weights' shares, at the root and below it");
  printf("ok: weighted rule mass (draw p %.3g at the root, %.3g below)\n",
         pRoot, pBelow);
}

/// A prior told which columns can split at a root answers as one that walks the
/// tree for every column, at every node of random trees more than 16 deep:
/// there the told prior walks too. The trees restrict their columns alike, by
/// one mask or none, or it is told nothing.
static void testOpenColumnsPrior() {
  const size_t n = 300, p = 7;
  const ColumnKind types[p] = {ColumnKind::numeric,     ColumnKind::numeric,
                               ColumnKind::numeric,     ColumnKind::categorical,
                               ColumnKind::categorical, ColumnKind::numeric,
                               ColumnKind::numeric};
  ext_rng* rngs[3];  // the trees', and one for the draws of each prior
  for (ext_rng*& rng : rngs)
    rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngs[0], 1217u);
  auto uniform = [&]() { return ext_rng_simulateContinuousUniform(rngs[0]); };
  std::vector<double> x(n * p), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) {
    x[i] = uniform();                                    // many cuts
    x[i + n] = static_cast<double>(i % 2);               // one cut
    x[i + 2 * n] = static_cast<double>(i % 3);           // two
    x[i + 3 * n] = static_cast<double>((i / 2) % 4);     // a factor
    x[i + 4 * n] = static_cast<double>(i % 70);          // a pooled one
    x[i + 5 * n] = 1.0;                                  // none
    x[i + 6 * n] = static_cast<double>((i / 3) % 2);     // one
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 100, false, types));

  const std::uint8_t mask[p] = {1, 1, 0, 1, 1, 1, 1};
  const std::uint8_t otherMask[p] = {1, 0, 1, 1, 1, 1, 1};
  InteractionConstraint atMostFive;
  atMostFive.build(p, 5, nullptr, 0);
  struct Restriction {
    const char* name;
    const std::uint8_t* masks[2];
    const InteractionConstraint* interaction;
    bool isTold;
  };
  const Restriction restrictions[] = {
    {"no restriction", {nullptr, nullptr}, nullptr, true},
    {"one column mask", {mask, mask}, nullptr, true},
    {"masks that differ", {mask, otherMask}, nullptr, false},
    {"an interaction constraint", {nullptr, nullptr}, &atMostFive, false}};
  for (const Restriction& restriction : restrictions) {
    const std::string name =
      std::string("open columns, ") + restriction.name + ": ";
    size_t numDeep = 0;
    bool grows = true, counts = true, draws = true, isTold = true;
    for (int repeat = 0; repeat < 20; ++repeat) {
      CGMTreePrior walks, told;
      std::vector<std::vector<index_t>> indices(2, std::vector<index_t>(n));
      std::vector<Tree> trees(2);
      for (size_t t = 0; t < 2; ++t) {
        Tree& tree(trees[t]);
        tree.initialize(n);
        tree.setColumnMask(restriction.masks[t]);
        tree.setInteractionConstraint(restriction.interaction);
        int32_t node = 0;
        for (int depth = 0;
             depth < 22 && tree.hasAnyAvailableVariable(store, node); ++depth) {
          // mostly the first cut left of the column with many, going right
          int32_t j = walks.drawSplitVariable(tree, store, rngs[0], node);
          if (tree.variableAvailable(store, node, 0) && uniform() < 0.7) j = 0;
          Rule rule =
            walks.drawRuleForVariable(tree, store, rngs[0], node, j);
          bool right = uniform() < 0.5;
          if (j == 0) {
            int32_t first, last;
            tree.splitInterval(store, node, j, &first, &last);
            rule.setSplitIndex(first);
            right = true;
          }
          tree.splitLeaf(node, rule);
          node = tree.at(node).leftChild + (right ? 1 : 0);
        }
      }

      const OpenColumnsScope openColumns(told, trees, store);
      RowedTree stump;
      stump.initialize(n);
      isTold = isTold && told.everyNodeCanSplit(stump) == restriction.isTold;
      for (const Tree& tree : trees) {
        std::vector<int32_t> nodes;
        tree.fillSubtree(0, nodes);
        for (int32_t i : nodes) {
          grows = grows && walks.growthProbability(tree, store, i) ==
                             told.growthProbability(tree, store, i);
          std::vector<std::uint8_t> available(p);
          const size_t numAvailable =
            tree.collectAvailableVariables(store, i, available.data());
          if (numAvailable == 0) continue;
          numDeep += tree.depthOf(i) > 16 && numAvailable < p - 1;
          counts = counts && walks.splitVariableLogProbability(tree, store, i) ==
                               told.splitVariableLogProbability(tree, store, i);
          for (std::uint_least32_t seed = 0; seed < 8; ++seed) {
            ext_rng_setSeed(rngs[1], seed);
            ext_rng_setSeed(rngs[2], seed);
            draws = draws &&
              walks.drawSplitVariable(tree, store, rngs[1], i) ==
                told.drawSplitVariable(tree, store, rngs[2], i);
          }
        }
      }
    }
    check(numDeep > 0,
          (name + "some node past depth 16 has used a column up").c_str());
    check(isTold, (name + "the prior is told, or not").c_str());
    check(grows, (name + "a node grows as likely").c_str());
    check(counts, (name + "a column is as likely").c_str());
    check(draws, (name + "the same column is drawn").c_str());
  }
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  printf("ok: a prior told which columns can split, past the depth it asks\n");
}

// A column whose rows hold one code splits at no node, whichever of the two
// availability queries asks and whatever cuts or levels it has, and does once
// a row differs.
static void testConstantColumnsUnavailable() {
  const size_t n = 60, p = 5;
  const ColumnKind kinds[p] = {ColumnKind::numeric, ColumnKind::numeric,
                               ColumnKind::orderedFactor,
                               ColumnKind::categorical, ColumnKind::categorical};
  const std::uint32_t counts[p] = {0, 0, 4, 4, 70};
  std::vector<double> x(n * p, 1.0), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i);
  ColumnStore store;
  built(store.build(x.data(), n, p, 10, false, kinds, nullptr, 0, counts));

  RowedTree tree;
  tree.initialize(n);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(4);
  tree.birth(store, 0, rule, y.data(), nullptr);
  auto availableAre = [&](const std::vector<std::uint8_t>& expected) {
    bool same = true;
    for (int32_t node : {0, tree.at(0).leftChild, tree.at(0).leftChild + 1}) {
      std::vector<std::uint8_t> collected(p), asked(p);
      tree.collectAvailableVariables(store, node, collected.data());
      for (size_t j = 0; j < p; ++j)
        asked[j] = tree.variableAvailable(store, node, static_cast<int32_t>(j));
      same = same && collected == expected && asked == expected;
    }
    return same;
  };
  check(availableAre({1, 0, 0, 0, 0}), "a constant column can split nowhere");
  for (size_t j = 1; j < p; ++j) store.setCell(3, j, 2.0);
  check(availableAre({1, 1, 1, 1, 1}),
        "a column that has come to vary can split");
  printf("ok: constant columns are not available\n");
}

// A level no row has had is no part of a split: a subset rule's categories and
// an ordered factor's cuts are those of the levels seen, by each query and
// below a split, until a row has the level.
static void testUnseenLevelsNotParted() {
  const size_t n = 60, p = 4;
  const ColumnKind kinds[p] = {ColumnKind::categorical, ColumnKind::categorical,
                               ColumnKind::orderedFactor, ColumnKind::numeric};
  const std::uint32_t counts[p] = {9, 70, 9, 0};
  // levels 2, 3 and 6
  std::vector<double> x(n * p), y(n, 0.0);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < n; ++i)
      x[i + j * n] = i % 3 == 0 ? 2.0 : (i % 3 == 1 ? 3.0 : 6.0);
  ColumnStore store;
  built(store.build(x.data(), n, p, 10, false, kinds, nullptr, 0, counts));

  RowedTree tree;
  tree.initialize(n);
  std::vector<std::uint64_t> words;
  auto interval = [&](int32_t node) {
    int32_t left, right;
    tree.splitInterval(store, node, 2, &left, &right);
    return std::pair<int32_t, int32_t>(left, right);
  };
  check(tree.reachableCategories(store, 0, 0) == 0x4cu &&
          tree.reachableCategoryWords(store, 0, 1, words) == 2 &&
          words == std::vector<std::uint64_t>{0x4cu, 0u} &&
          interval(0) == std::pair<int32_t, int32_t>(2, 5),
        "a split parts the levels seen");

  // levels 3 and 6 go right on every column in turn, 4 and 5 lying between
  // them; then either side holds one level or two
  for (int32_t j : {0, 1, 2}) {
    tree.initialize(n);
    Rule rule;
    rule.variableIndex = j;
    if (j == 0) {
      rule.setCategoryDirections(0x48u);
    } else if (j == 1) {
      const size_t offset = tree.allocateMask(2);
      maskSetBit(tree.mutableMaskWordsFor(offset), 3);
      maskSetBit(tree.mutableMaskWordsFor(offset), 6);
      rule.setMaskOffset(offset);
    } else {
      rule.setSplitIndex(2);
    }
    tree.birth(store, 0, rule, y.data(), nullptr);
    bool same = true;
    for (int32_t side : {0, 1}) {
      std::vector<std::uint8_t> collected(p), asked(p),
        expected = {1, 1, 1, 1};
      expected[static_cast<size_t>(j)] = side == 1;
      const int32_t node = tree.at(0).leftChild + side;
      tree.collectAvailableVariables(store, node, collected.data());
      for (size_t v = 0; v < p; ++v)
        asked[v] = tree.variableAvailable(store, node, static_cast<int32_t>(v));
      same = same && collected == expected && asked == expected;
    }
    check(same, "a side with one level seen has no split left on the factor");
  }
  check(interval(tree.at(0).leftChild + 1) == std::pair<int32_t, int32_t>(3, 5),
        "the cuts below a split run from the first level seen to the last");

  tree.initialize(n);
  for (size_t j = 0; j < 3; ++j) store.setCell(3, j, 7.0);
  check(tree.reachableCategories(store, 0, 0) == 0xccu &&
          tree.reachableCategoryWords(store, 0, 1, words) == 2 &&
          words == std::vector<std::uint64_t>{0xccu, 0u} &&
          interval(0) == std::pair<int32_t, int32_t>(2, 6),
        "a level is parted once a row has had it");
  printf("ok: a split parts no level that no row has had\n");
}

// A flat tree of a sampler whose factor held levels that this store's never has
// builds with the side it gives them, which prediction reads. An ordered
// factor's split past the last level seen is marked and merged, though missing
// values occupy its far side.
static void testBuildWithUnseenLevels() {
  const size_t n = 60;
  const double na = std::nan("");
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) x[i] = i % 3 == 2 ? na : 1.0 + (i % 3);
  auto leaf = [](double value) {
    FlatNode node;
    node.value = value;
    return node;
  };
  FlatNode split;
  split.variable = 0;
  std::vector<double> params;

  for (std::uint32_t numLevels : {6u, 70u}) {
    const ColumnKind kind = ColumnKind::categorical;
    ColumnStore store;
    built(store.build(x.data(), n, 1, 10, false, &kind, nullptr, 0,
                      &numLevels));
    // levels 2 and 4 right, of which rows have 1 and 2
    const std::uint64_t masks[2] = {0x14u, 0u};
    const bool pooled = numLevels > 63;
    setFlatKind(split, expectedFlatKind(store, 0));
    if (pooled) {
      split.maskOffset = 0;
      split.numMaskWords = 2;
    } else {
      split.mask = masks[0];
    }
    const FlatNode nodes[] = {split, leaf(1.0), leaf(2.0)};
    RowedTree tree;
    tree.initialize(n);
    const bool isBuilt =
      tree.buildFromFlat(store, nodes, 3, params, 1, nullptr,
                         pooled ? masks : nullptr, pooled ? 2 : 0);
    check(isBuilt && (pooled ? tree.maskWordsFor(tree.at(0).rule)[0]
                             : tree.at(0).rule.categoryDirections()) == 0x14u,
          "a rule keeps the side of a level that no row here has had");
  }

  const ColumnKind kind = ColumnKind::orderedFactor;
  const std::uint32_t numLevels = 6;
  ColumnStore store;
  built(store.build(x.data(), n, 1, 10, false, &kind, nullptr, 0, &numLevels));
  FlatNode cut;
  cut.variable = 0;
  cut.value = store.cutPoints[0][3];
  cut.flags = flatMissingGoesRight;
  setFlatKind(cut, FlatKind::ordinal);
  const FlatNode nodes[] = {cut, leaf(1.0), leaf(4.0)};
  RowedTree tree;
  tree.initialize(n);
  const bool marked = tree.buildFromFlat(store, nodes, 3, params) &&
                      tree.holdsSplitOutsideInterval();
  tree.place(store);
  const bool occupied = tree.bottomNodesAreOccupied();
  tree.collapse(store, nullptr, params);
  check(marked && occupied && tree.at(0).isBottom() &&
          std::fabs(params[0] - 2.0) < 1e-12,
        "a cut past the last level seen is merged");
  printf("ok: a build with levels no row has had\n");
}

static void testBuildOutsideInterval() {
  const size_t n = 90;
  std::vector<double> x(n);
  size_t numMissing = 0, numAtOrBelow = 0;
  for (size_t i = 0; i < n; ++i) {
    if (i % 3 == 0) { x[i] = std::nan(""); ++numMissing; }
    else x[i] = static_cast<double>(i) / static_cast<double>(n);
  }
  ColumnKind types[] = {ColumnKind::numeric};
  ColumnStore store;
  built(store.build(x.data(), n, 1, 10, false, types));
  const std::vector<double>& cuts = store.cutPoints[0];
  for (size_t i = 0; i < n; ++i)
    if (!isNA(x[i]) && x[i] <= cuts[4]) ++numAtOrBelow;

  auto split = [&](double value, bool missingGoesRight) {
    FlatNode node;
    node.variable = 0;
    setFlatKind(node, FlatKind::ordinal);
    node.value = value;
    if (missingGoesRight) node.flags |= flatMissingGoesRight;
    return node;
  };
  auto leaf = [](double value) {
    FlatNode node;
    node.value = value;
    return node;
  };
  // pre-order: parent, its left child, that child's leaves, the right leaf
  std::vector<FlatNode> stacked = {split(cuts[4], false), split(cuts[4], true),
                                   leaf(1.0), leaf(3.0), leaf(7.0)};

  RowedTree tree;
  tree.initialize(n);
  std::vector<double> params;
  check(tree.buildFromFlat(store, stacked.data(), stacked.size(), params) &&
          tree.holdsSplitOutsideInterval(),
        "a child stacked on its parent's value builds, marked");
  int32_t child = tree.at(0).leftChild;
  check(!tree.splitIsOutsideInterval(store, 0) &&
          tree.splitIsOutsideInterval(store, child),
        "the child is the split outside its interval, the parent is not");
  tree.place(store);
  check(tree.bottomNodesAreOccupied() &&
          tree.at(tree.at(child).leftChild).numObservations == numAtOrBelow &&
          tree.at(tree.at(child).leftChild + 1).numObservations == numMissing,
        "missing values keep both sides of the stacked child occupied");
  tree.collapse(store, nullptr, params);
  check(!tree.holdsSplitOutsideInterval() && !tree.at(0).isBottom() &&
          tree.at(tree.at(0).leftChild).isBottom() &&
          tree.at(tree.at(0).leftChild + 1).isBottom(),
        "the collapse merges the stacked child and clears the mark");
  double merged = (1.0 * static_cast<double>(numAtOrBelow) +
                   3.0 * static_cast<double>(numMissing)) /
    static_cast<double>(numAtOrBelow + numMissing);
  check(std::fabs(params[static_cast<size_t>(tree.at(0).leftChild)] - merged) <
          1e-12 &&
          params[static_cast<size_t>(tree.at(0).leftChild) + 1] == 7.0,
        "the merged leaf is the row-weighted mean of the two it replaces");
  std::vector<FlatNode> flat;
  tree.flatten(store, params.data(), flat);
  check(flat.size() == 3 && flat[0].value == cuts[4] &&
          flat[1].variable == invalidVariable &&
          flat[2].variable == invalidVariable,
        "flattened again, no split lies outside its interval");

  // a marked tree whose collapse was never run is unmarked by the next build
  std::vector<FlatNode> ordered = {split(cuts[4], false), split(cuts[2], true),
                                   leaf(1.0), leaf(3.0), leaf(7.0)};
  RowedTree scratch;
  scratch.initialize(n);
  check(scratch.buildFromFlat(store, stacked.data(), stacked.size(), params) &&
          scratch.holdsSplitOutsideInterval(),
        "a scratch build of the stacked tree is marked");
  scratch.initialize(n);
  check(scratch.buildFromFlat(store, ordered.data(), ordered.size(), params) &&
          !scratch.holdsSplitOutsideInterval(),
        "the same nodes on distinct values in order build unmarked");
  scratch.place(store);
  scratch.collapse(store, nullptr, params);
  std::vector<FlatNode> orderedFlat;
  scratch.flatten(store, params.data(), orderedFlat);
  check(orderedFlat.size() == 5 && orderedFlat[1].value == cuts[2],
        "and the collapse leaves them as built");

  // a right child at or below its parent, and a left child above it
  std::vector<FlatNode> below = {split(cuts[4], false), leaf(1.0),
                                 split(cuts[3], true), leaf(3.0), leaf(7.0)};
  std::vector<FlatNode> above = {split(cuts[4], false), split(cuts[6], true),
                                 leaf(1.0), leaf(3.0), leaf(7.0)};
  scratch.initialize(n);
  bool belowMarked =
    scratch.buildFromFlat(store, below.data(), below.size(), params) &&
    scratch.holdsSplitOutsideInterval();
  scratch.initialize(n);
  bool aboveMarked =
    scratch.buildFromFlat(store, above.data(), above.size(), params) &&
    scratch.holdsSplitOutsideInterval();
  check(belowMarked && aboveMarked,
        "a child on the far side of its parent's value is marked on each side");
  printf("ok: a build marks a split outside its interval\n");
}

void runTreeTests(ext_rng* rng) {
  testTreeMechanics();
  testTreePriorMath();
  testGrowthTable();
  testSplitProbsRunout(rng);
  testCategoricalMechanics();
  testCategoricalPriorMath(rng);
  testPooledMaskMechanics(rng);
  testMissingMechanics();
  testBuildOutsideInterval();
  testMappedSourceReplay();
  testRuleMassByColumnKind();
  testWeightedRuleMass();
  testOpenColumnsPrior();
  testConstantColumnsUnavailable();
  testUnseenLevelsNotParted();
  testBuildWithUnseenLevels();
}
