// The loops of misc/leafLoops.h, which take many rows at a time, against the
// loops written out here that take one: every number of leaves, node numbers on
// either side of what a table or a byte's half holds, lengths on either side of
// what the loops take at once and of a block, and values whose sums show a row
// that was added to the wrong one, left out or added as more than it is. Every
// comparison is to the bit. A processor without the loops has nothing to hold.

#include "common.hpp"

#include <array>
#include <random>
#include <string>

#include <misc/leafLoops.h>

namespace {

std::mt19937 gen;

std::size_t below(std::size_t n) { return gen() % n; }

/// The lengths a loop of 4, 8 or 32 rows at a time can go wrong at.
std::vector<std::size_t> lengths() {
  std::vector<std::size_t> result;
  for (std::size_t n = 0; n <= 70; ++n) result.push_back(n);
  for (const std::size_t n : {2047u, 2048u, 2049u}) result.push_back(n);
  return result;
}

/// \p n bytes that end where their allocation does, so that a read past the last
/// is one past the allocation, and begin \p offset bytes into it.
template <typename Value>
class Row {
public:
  Row(std::size_t n, std::size_t offset) : held_(offset + n), offset_(offset) {}
  Value* data() { return held_.data() + offset_; }
  const Value* data() const { return held_.data() + offset_; }
  Value& operator[](std::size_t i) { return data()[i]; }
  const Value& operator[](std::size_t i) const { return data()[i]; }
  bool operator==(const Row&) const = default;

private:
  std::vector<Value> held_;
  std::size_t offset_;
};

/// \p count different nodes below \p numNodes.
std::vector<std::uint8_t> drawNodes(std::size_t count, std::size_t numNodes) {
  std::vector<std::uint8_t> nodes(numNodes);
  for (std::size_t j = 0; j < numNodes; ++j)
    nodes[j] = static_cast<std::uint8_t>(j);
  std::shuffle(nodes.begin(), nodes.end(), gen);
  nodes.resize(count);
  return nodes;
}

/// A value of any size that is sometimes one a sum could mistake: nothing of
/// either sign, the smallest there is, one with no end.
template <typename Real>
Real drawValue(bool finite) {
  using Limits = std::numeric_limits<Real>;
  switch (below(24)) {
  case 0: return Real(0);
  case 1: return -Real(0);
  case 2: return Limits::denorm_min();
  case 3: return finite ? Real(1) : Limits::infinity();
  default:
    return static_cast<Real>(std::ldexp(
      std::uniform_real_distribution<>(-1.0, 1.0)(gen),
      static_cast<int>(below(24)) - 12));
  }
}

/// The same number to the bit, or both none.
template <typename Real>
bool same(Real a, Real b) {
  return (a == b && std::signbit(a) == std::signbit(b)) ||
         (std::isnan(a) && std::isnan(b));
}
template <typename Real>
bool same(const std::vector<Real>& a, const std::vector<Real>& b) {
  return std::equal(a.begin(), a.end(), b.begin(), b.end(),
                    [](Real x, Real y) { return same(x, y); });
}

void testMergeNodes(const misc_leafLoopTable& loops) {
  bool apart = true, inPlace = true;
  for (const std::size_t n : lengths())
    for (std::size_t offset = 0; offset < 8; ++offset) {
      const std::vector<std::uint8_t> merged =
        drawNodes(below(MISC_LEAF_LOOP_NODES + 1), MISC_LEAF_LOOP_NODES);
      std::uint8_t isMerged[MISC_LEAF_LOOP_NODES] = {};
      for (const std::uint8_t node : merged) isMerged[node] = 255;
      const std::uint8_t into = static_cast<std::uint8_t>(below(256));
      Row<std::uint8_t> nodeOf(n, offset), out(n, offset), expected(n, offset);
      for (std::size_t i = 0; i < n; ++i) {
        nodeOf[i] = static_cast<std::uint8_t>(below(below(4) == 0 ? 256 : 34));
        expected[i] = nodeOf[i] < MISC_LEAF_LOOP_NODES &&
                          isMerged[nodeOf[i]] != 0
                        ? into
                        : nodeOf[i];
      }
      loops.mergeNodes(nodeOf.data(), n, isMerged, into, out.data());
      apart = apart && out == expected;
      loops.mergeNodes(nodeOf.data(), n, isMerged, into, nodeOf.data());
      inPlace = inPlace && nodeOf == expected;
    }
  check(apart, "mergeNodes: the merged nodes' rows and no others");
  check(inPlace, "mergeNodes: the same where it writes over what it reads");
}

void testSplitNode(const misc_leafLoopTable& loops) {
  bool rows = true, counts = true;
  for (const std::size_t n : lengths())
    for (std::size_t offset = 0; offset < 8; ++offset)
      for (const std::uint16_t cut : {0, 1, 99, 0x7fff, 0x8000, 0xfffd, 0xfffe})
        for (const bool missingGoesLeft : {false, true}) {
          const std::uint8_t node = static_cast<std::uint8_t>(below(255)),
                             leftChild = static_cast<std::uint8_t>(below(254));
          Row<std::uint8_t> nodeOf(n, offset), expected(n, offset);
          Row<std::uint16_t> codes(n, offset);
          std::size_t numOnRight = 0;
          for (std::size_t i = 0; i < n; ++i) {
            nodeOf[i] =
              below(2) == 0 ? node : static_cast<std::uint8_t>(below(256));
            // on either side of the cut, missing, or any at all
            const std::size_t which = below(6);
            codes[i] = static_cast<std::uint16_t>(
              which < 3 ? cut + which : which < 4 ? 0xffff : below(0x10000));
            const bool goesRight =
              codes[i] == 0xffff ? !missingGoesLeft : codes[i] > cut;
            expected[i] = nodeOf[i] != node
              ? nodeOf[i]
              : static_cast<std::uint8_t>(leftChild + goesRight);
            numOnRight += nodeOf[i] == node && goesRight;
          }
          counts = counts &&
                   loops.splitNode(nodeOf.data(), codes.data(), n, node, cut,
                                   missingGoesLeft, leftChild) == numOnRight;
          rows = rows && nodeOf == expected;
        }
  check(rows, "splitNode: each row of the node goes to its child, no other");
  check(counts, "splitNode: how many go right");
}

/// sum + w * z as a pass over the rows adds it.
template <typename Real>
Real addedTo(Real sum, const Real* w, Real z) {
  return w == nullptr ? sum + z : addProduct(sum, *w, z);
}

/// A loop that sums z, held as \p Held, in double.
template <typename Held, typename Loop>
void testSums(Loop* loop, std::size_t numSums, const char* name) {
  bool sumsAgree = true, weightsAgree = true;
  for (std::size_t numLeaves = 1; numLeaves <= MISC_LEAF_LOOP_LEAVES;
       ++numLeaves)
    for (const std::size_t n : lengths()) {
      const std::size_t offset = below(8);
      const bool finite = below(4) != 0, isWeighted = below(2) != 0;
      const std::vector<std::uint8_t> leaves =
        drawNodes(numLeaves, below(2) == 0 ? 2 * numLeaves + 1 : 256);
      Row<std::uint8_t> leafOf(n, offset);
      Row<Held> z(n, offset);
      Row<double> w(n, offset);
      // the sums so far, which the rows are to be added to: whatever they are
      // of, they began at 0 and so are never -0
      std::vector<double> sums(numSums * numLeaves),
        weightSums(numSums * numLeaves);
      for (double& sum : sums) sum = 0.0 + drawValue<double>(true);
      for (double& sum : weightSums) sum = 0.0 + drawValue<double>(true);
      std::vector<double> expected(sums), expectedWeights(weightSums);
      for (std::size_t i = 0; i < n; ++i) {
        leafOf[i] = below(8) == 0 ? static_cast<std::uint8_t>(below(256))
                                  : leaves[below(numLeaves)];
        z[i] = drawValue<Held>(finite);
        w[i] = std::fabs(drawValue<double>(finite));
        for (std::size_t k = 0; k < numLeaves; ++k) {
          if (leafOf[i] != leaves[k]) continue;
          double& sum = expected[numSums * k + i % numSums];
          sum = addedTo(sum, isWeighted ? &w[i] : nullptr,
                        static_cast<double>(z[i]));
          if (isWeighted) expectedWeights[numSums * k + i % numSums] += w[i];
        }
      }
      loop(z.data(), isWeighted ? w.data() : nullptr, leafOf.data(), n,
           leaves.data(), numLeaves, sums.data(),
           isWeighted ? weightSums.data() : nullptr);
      sumsAgree = sumsAgree && same(sums, expected);
      weightsAgree = weightsAgree && same(weightSums, expectedWeights);
    }
  check(sumsAgree, (std::string(name) + ": each leaf's sums of z").c_str());
  check(weightsAgree, (std::string(name) + ": its sums of w").c_str());
}

/// A tree's leaves and values, and a map of rows to them.
struct MappedTree {
  MappedTree(std::size_t numLeaves, std::size_t numNodes, std::size_t numRows,
             std::size_t offset)
      : values(numNodes), leafOf(numRows, offset) {
    for (const std::uint8_t leaf : drawNodes(numLeaves, numNodes))
      leaves.push_back(leaf);
    for (double& value : values) value = drawValue<double>(true);
    for (std::size_t i = 0; i < numRows; ++i)
      leafOf[i] = static_cast<ByteLeaf>(leaves[below(numLeaves)]);
  }

  std::vector<std::int32_t> leaves;
  std::vector<double> values;
  Row<ByteLeaf> leafOf;
};

/// rollAndSum() of one kind of sum against the pass it stands for, forEachRow()
/// over trees of these leaves.
template <LeafSum kind, typename Held>
bool rollsAsRowByRow(std::size_t numLeaves, std::size_t numPreviousLeaves,
                     std::size_t n) {
  constexpr std::size_t numSums = sumsPerNode<Held>;
  using Sums = NodeSums<kind, numSums, anyNumNodes, Held>;
  // the nodes one lookup of 16 holds, as most trees have, one more, or the most
  const std::size_t most = rollLimits<Held>().numNodes;
  const std::size_t numNodes =
    std::min(most, std::array<std::size_t, 3>{16, 17, most}[below(3)]);
  const std::size_t offset = below(8);
  const bool finite = below(4) != 0;
  const MappedTree tree(numLeaves, numNodes, n, offset),
    previous(numPreviousLeaves, numNodes, n, offset);

  Row<Held> resid(n, offset), w(n, offset);
  for (std::size_t i = 0; i < n; ++i) {
    resid[i] = drawValue<Held>(finite);
    w[i] = std::fabs(drawValue<Held>(finite));
  }
  Row<Held> expected(resid);
  const auto weights = [&] {
    if constexpr (kind == LeafSum::response) return RowWeights<kind, Held>{};
    else if constexpr (std::is_same_v<Held, float>)
      return RowWeights<kind, Held>{w.data(), 0.25};
    else return RowWeights<kind, Held>{w.data()};
  }();

  Sums sums, expectedSums;
  for (Sums* const each : {&sums, &expectedSums})
    each->reset(numNodes, spanOf(tree.leaves));
  LeafValues fit, previousFit;
  if (!fit.assign(tree.leaves, tree.values.data(), numLeaves, numNodes) ||
      !previousFit.assign(previous.leaves, previous.values.data(),
                          numPreviousLeaves, numNodes))
    return false;
  rollAndSum(n, resid.data(), weights, tree.leafOf.data(), fit,
             previous.leafOf.data(), previousFit, sums);

  const auto held = [](const std::vector<double>& values) {
    return std::vector<Held>(values.begin(), values.end());
  };
  const std::vector<Held> values = held(tree.values),
                          previousValues = held(previous.values);
  const LeafOfRow leafOf{tree.leafOf.data()};
  forEachRow<Held>(
    n,
    ResidualRolled{
      expected.data(), GatheredFit{values.data(), leafOf, values.size()},
      GatheredFit{previousValues.data(), LeafOfRow{previous.leafOf.data()},
                  previousValues.size()}},
    StoreRow{expected.data()}, AddToNode{leafOf, weights, expectedSums});

  bool agree = std::equal(
    resid.data(), resid.data() + n, expected.data(),
    [](Held a, Held b) { return same(a, b); });
  for (const std::int32_t leaf : tree.leaves) {
    const std::size_t node = static_cast<std::size_t>(leaf);
    agree = agree && same(sums.response(node), expectedSums.response(node));
    if constexpr (kind == LeafSum::weightAndResponse)
      agree = agree && same(sums.weight(node), expectedSums.weight(node));
  }
  return agree;
}

template <typename Held>
void testRoll(const char* name) {
  bool unweighted = true, weighted = true, both = true;
  for (std::size_t numLeaves = 1; numLeaves <= rollLimits<Held>().numLeaves;
       ++numLeaves)
    for (const std::size_t n : lengths()) {
      const std::size_t numPrevious = 1 + below(MISC_LEAF_LOOP_LEAVES);
      unweighted = unweighted && rollsAsRowByRow<LeafSum::response, Held>(
                                   numLeaves, numPrevious, n);
      weighted = weighted && rollsAsRowByRow<LeafSum::weightedResponse, Held>(
                               numLeaves, numPrevious, n);
      both = both && rollsAsRowByRow<LeafSum::weightAndResponse, Held>(
                       numLeaves, numPrevious, n);
    }
  const auto named = [&](const char* of) { return std::string(name) + of; };
  check(unweighted, named(": the residual and its sums").c_str());
  check(weighted, named(": and weighted sums").c_str());
  check(both, named(": and those of the weights").c_str());
}

/// A processor that lacks AVX2 is not given the loops, whichever of the older
/// instruction sets it has.
void testLevels() {
#if defined(__i386) || defined(__x86_64__)
  bool without = true;
  for (int level = MISC_INST_C; level < MISC_INST_AVX2; ++level) {
    misc_simd_setSIMDInstructionSet(
      static_cast<misc_simd_instructionSet>(level));
    without = without && leafLoops() == nullptr;
  }
  misc_simd_setSIMDInstructionSet(misc_simd_getMaxSIMDInstructionSet());
  check(without, "no loops for a processor without AVX2");
#endif
}

/// LeafValues takes what it is told to and no tree past it.
void testLeafValues() {
  const std::vector<double> values(64);
  LeafValues taken;
  check(taken.assign({0, 5, 31}, values.data(), 3, 32),
        "LeafValues: the most leaves, and the last node");
  check(!taken.assign({0, 5, 32}, values.data(), 3, 32), "and none past it");
  check(!taken.assign({0, 5, 6, 7}, values.data(), 3, 32), "nor one more");
}

}  // namespace

void runLeafLoopTests() {
  if (leafLoops() == nullptr) {
    printf("ok: no loops over the leaves for this processor\n");
    return;
  }
  gen.seed(20270101);
  testLevels();
  testMergeNodes(*misc_leafLoops);
  testSplitNode(*misc_leafLoops);
  testSums<float>(misc_leafLoops->sumFloat, MISC_LEAF_LOOP_FLOAT_SUMS,
                  "sumFloat");
  testSums<double>(misc_leafLoops->sumDouble, MISC_LEAF_LOOP_DOUBLE_SUMS,
                   "sumDouble");
  testLeafValues();
  testRoll<float>("rollFloat");
  testRoll<double>("rollDouble");
  printf("ok: the loops over the leaves, many rows at a time\n");
}
