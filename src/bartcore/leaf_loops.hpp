#ifndef BARTCORE_LEAF_LOOPS_HPP
#define BARTCORE_LEAF_LOOPS_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <misc/leafLoops.h>

#include "data.hpp"
#include "leaf_map.hpp"
#include "rowpass.hpp"
#include "rowtest.hpp"
#include "tree.hpp"

/// \file
/// What src/misc's loops over many rows at a time are handed of a tree, for the
/// processors that have them. They take trees of few leaves whose rules are cuts
/// of densely stored columns, over a map of bytes, and give what the loops of
/// rowpass.hpp and rowtest.hpp do to the bit, which take all the others.

namespace bartcore {

/// The loops of the processor, null where it has none. The reference build,
/// whose draws are compared between processors, takes the plain ones everywhere:
/// its sums are spread as no vector loop's are (sumsPerNode).
inline const misc_leafLoopTable* leafLoops() {
#ifdef DBARTS_REFERENCE_BUILD
  return nullptr;
#else
  return misc_leafLoops;
#endif
}

/// The loops of a table for a residual held in \p Held.
template <typename Held>
struct LoopsFor;
template <>
struct LoopsFor<float> {
  static constexpr auto sum = &misc_leafLoopTable::sumFloat;
  static constexpr auto roll = &misc_leafLoopTable::rollFloat;
  static constexpr auto rollLimits = &misc_leafLoopTable::rollFloatLimits;
};
template <>
struct LoopsFor<double> {
  static constexpr auto sum = &misc_leafLoopTable::sumDouble;
  static constexpr auto roll = &misc_leafLoopTable::rollDouble;
  static constexpr auto rollLimits = &misc_leafLoopTable::rollDoubleLimits;
};

// Neither the reference build nor arm64 has the loops, and both spread a node's
// sums otherwise.
#if !defined(DBARTS_REFERENCE_BUILD) && !defined(__aarch64__)
static_assert(sumsPerNode<float> == MISC_LEAF_LOOP_FLOAT_SUMS &&
                sumsPerNode<double> == MISC_LEAF_LOOP_DOUBLE_SUMS,
              "the loops spread a leaf's sums as NodeSums does");
#endif

/// The rules below one node of a tree, for the loops to take the node's rows to
/// its leaves by, a block of rows at a time.
///
/// A row is named by the node it has come to. Those the map has in one of the
/// node's leaves are put in the node itself, and each rule in turn, a node's
/// before its children's, sends those in its node to a child. No row outside is
/// in any of these nodes, so it stays named by its leaf throughout.
class BranchRoute {
public:
  /// Takes the rules below \p node, \p leaves being those the map has the node's
  /// rows in. Returns whether the loops can go by them; where not, only
  /// another call of this may follow.
  bool assign(const ColumnStore& data, const Tree& tree, std::int32_t node,
              const std::vector<std::int32_t>& leaves) {
    if (leafLoops() == nullptr) return false;
    node_ = static_cast<std::uint8_t>(node);
    isMerged_.fill(0);
    for (const std::int32_t leaf : leaves) {
      if (leaf == node) continue;
      if (leaf >= MISC_LEAF_LOOP_NODES) return false;
      isMerged_[static_cast<std::size_t>(leaf)] = 255;
    }
    numRules_ = numLeaves_ = 0;
    return addBelow(data, tree, node);
  }

  /// Writes the node each of \p count rows from \p first on reaches to \p out,
  /// \p leafOf being the map's rows, which out may point into.
  void route(const ByteLeaf* leafOf, std::size_t first, std::size_t count,
             std::uint8_t* out) {
    const misc_leafLoopTable& loops = *leafLoops();
    loops.mergeNodes(reinterpret_cast<const std::uint8_t*>(leafOf + first),
                     count, isMerged_.data(), node_, out);
    for (std::size_t r = 0; r < numRules_; ++r) {
      Rule& rule = rules_[r];
      rule.numOnRight +=
        loops.splitNode(out, rule.by.codes + first, count, rule.node,
                        rule.by.cut, rule.by.missingGoesLeft, rule.leftChild);
    }
  }

  /// Gives the nodes of \p tree below the node their counts, every row having
  /// been routed once.
  void setCounts(Tree& tree) const {
    for (std::size_t r = 0; r < numRules_; ++r) {
      const std::int32_t node = rules_[r].node;
      tree.setChildCounts(node,
                          tree.at(node).numObservations - rules_[r].numOnRight);
    }
  }

  /// The leaves below the node, the left first.
  const std::uint8_t* leaves() const { return leaves_.data(); }
  std::size_t numLeaves() const { return numLeaves_; }

private:
  struct Rule {
    DenseCut by;
    std::uint8_t node, leftChild;
    std::size_t numOnRight;
  };

  bool addBelow(const ColumnStore& data, const Tree& tree, std::int32_t node) {
    const Node& at(tree.at(node));
    if (at.isBottom()) {
      if (numLeaves_ == leaves_.size()) return false;
      leaves_[numLeaves_++] = static_cast<std::uint8_t>(node);
      return true;
    }
    const std::optional<DenseCut> cut =
      tree.withRowTest(data, data.train, at.rule,
                       [](const auto& test) { return denseCutOf(test); });
    if (!cut || numRules_ == rules_.size()) return false;
    rules_[numRules_++] = {*cut, static_cast<std::uint8_t>(node),
                           static_cast<std::uint8_t>(at.leftChild), 0};
    return addBelow(data, tree, at.leftChild) &&
           addBelow(data, tree, at.leftChild + 1);
  }

  std::uint8_t node_ = 0;
  std::array<std::uint8_t, MISC_LEAF_LOOP_NODES> isMerged_;
  std::array<Rule, MISC_LEAF_LOOP_LEAVES - 1> rules_;
  std::array<std::uint8_t, MISC_LEAF_LOOP_LEAVES> leaves_;
  std::size_t numRules_ = 0, numLeaves_ = 0;
};

/// The sums of the leaves of a BranchRoute as the loops add to them, each leaf's
/// side by side, in the order NodeSums has for a residual held in \p Held: \p y
/// and \p weights, a value for every row.
template <LeafSum kind, typename Held>
class BranchSums {
  static_assert(kind != LeafSum::weightedResponse);

public:
  BranchSums(const BranchRoute& route, const Held* y,
             RowWeights<kind, Held> weights)
    : route_(route), y_(y), weights_(weights) {
    clear();
  }

  /// Adds the \p count rows from \p first on, \p leafOf being the leaf each of
  /// them is in. first is a multiple of singleSumRows, and count is that unless
  /// these are the last rows.
  void add(std::size_t first, std::size_t count, const std::uint8_t* leafOf) {
    const Held* w = nullptr;
    if constexpr (kind != LeafSum::response) w = weights_.values + first;
    (leafLoops()->*LoopsFor<Held>::sum)(
      y_ + first, w, leafOf, count, route_.leaves(), route_.numLeaves(),
      response_.data(), w == nullptr ? nullptr : weight_.data());
    if constexpr (sumsInSingle<Held>) endBlock();
  }

  /// Gives the leaves their sums, which have their counts.
  void setSums(Tree& tree) {
    if constexpr (!sumsInSingle<Held>) endBlock();
    for (std::size_t k = 0; k < route_.numLeaves(); ++k) {
      Node& leaf(tree.at(route_.leaves()[k]));
      if constexpr (kind == LeafSum::response)
        totals_[k].weight = static_cast<double>(leaf.numObservations);
      leaf.setSums(totals_[k]);
    }
  }

private:
  static constexpr std::size_t numSums = sumsPerNode<Held>;
  using Sums = std::array<Held, numSums * MISC_LEAF_LOOP_LEAVES>;

  void clear() {
    std::fill_n(response_.begin(), numSums * route_.numLeaves(), Held(0));
    std::fill_n(weight_.begin(), numSums * route_.numLeaves(), Held(0));
  }

  /// Adds what has been summed to the leaves' totals and begins again at 0.
  void endBlock() {
    for (std::size_t k = 0; k < route_.numLeaves(); ++k) {
      const auto sumOf = [&](const Sums& sums) {
        return addInTurn<numSums>(
          [&](std::size_t s) -> double { return sums[numSums * k + s]; });
      };
      totals_[k].response += weights_.unit * sumOf(response_);
      totals_[k].weight += weights_.unit * sumOf(weight_);
    }
    clear();
  }

  const BranchRoute& route_;
  const Held* y_;
  [[no_unique_address]] RowWeights<kind, Held> weights_;
  Sums response_, weight_;
  std::array<RowSums, MISC_LEAF_LOOP_LEAVES> totals_;
};

/// The trees the loop that rolls a residual held in \p Held takes.
template <typename Held>
misc_leafLoopLimits rollLimits() {
  return leafLoops()->*LoopsFor<Held>::rollLimits;
}

/// The leaves of a tree and their values, as the loops that roll a residual take
/// them.
class LeafValues {
public:
  /// Takes \p leaves, unless there are more than \p mostLeaves,
  /// MISC_LEAF_LOOP_LEAVES at most, or one is \p numNodes or over, and
  /// \p values, a value a node. Returns whether it took them.
  bool assign(const std::vector<std::int32_t>& leaves, const double* values,
              std::size_t mostLeaves, std::size_t numNodes) {
    assert(mostLeaves <= leaves_.size());
    const auto isHeld = [&](std::int32_t leaf) {
      return static_cast<std::size_t>(leaf) < numNodes;
    };
    if (leaves.size() > mostLeaves ||
        !std::all_of(leaves.begin(), leaves.end(), isHeld))
      return false;
    std::transform(
      leaves.begin(), leaves.end(), leaves_.begin(),
      [](std::int32_t leaf) { return static_cast<std::uint8_t>(leaf); });
    numLeaves_ = leaves.size();
    values_ = values;
    return true;
  }

  std::size_t numLeaves() const { return numLeaves_; }
  std::size_t leaf(std::size_t k) const { return leaves_[k]; }
  misc_leafValues get() const { return {leaves_.data(), numLeaves_, values_}; }

private:
  std::array<std::uint8_t, MISC_LEAF_LOOP_LEAVES> leaves_;
  std::size_t numLeaves_ = 0;
  const double* values_ = nullptr;
};

/// What forEachRow() does with a ResidualRolled over the two fits, a StoreRow
/// into \p resid and an AddToNode into \p sums, to the bit, \p sums having been
/// reset. \p leafOf is the map of the tree of \p fit and \p previousLeafOf that of
/// previousFit's, both within rollLimits().
template <typename Held, LeafSum kind, std::size_t numSums>
void rollAndSum(std::size_t n, Held* resid, RowWeights<kind, Held> weights,
                const ByteLeaf* leafOf, const LeafValues& fit,
                const ByteLeaf* previousLeafOf, const LeafValues& previousFit,
                NodeSums<kind, numSums, anyNumNodes, Held>& sums) {
  using Sums = NodeSums<kind, numSums, anyNumNodes, Held>;
  constexpr bool inBlocks = Sums::block != 0;
  constexpr std::size_t block = inBlocks ? Sums::block : singleSumRows;
  const auto roll = leafLoops()->*LoopsFor<Held>::roll;
  const auto* const nodeOf = reinterpret_cast<const std::uint8_t*>(leafOf);
  const auto* const previousNodeOf =
    reinterpret_cast<const std::uint8_t*>(previousLeafOf);
  const misc_leafValues values = fit.get(), previousValues = previousFit.get();

  std::array<Held, numSums * MISC_LEAF_LOOP_LEAVES> response, weight;
  const auto clear = [&] {
    std::fill_n(response.begin(), numSums * fit.numLeaves(), Held(0));
    std::fill_n(weight.begin(), numSums * fit.numLeaves(), Held(0));
  };
  const auto handOver = [&] {
    for (std::size_t k = 0; k < fit.numLeaves(); ++k)
      sums.set(fit.leaf(k), &response[numSums * k], &weight[numSums * k]);
  };
  // sums held in single precision are of one block, and others run on
  if constexpr (!inBlocks) clear();
  for (std::size_t first = 0; first < n; first += block) {
    if constexpr (inBlocks) clear();
    const Held* w = nullptr;
    if constexpr (kind != LeafSum::response) w = weights.values + first;
    roll(resid + first, w, nodeOf + first, previousNodeOf + first,
         std::min(block, n - first), &values, &previousValues, response.data(),
         kind == LeafSum::weightAndResponse ? weight.data() : nullptr);
    if constexpr (inBlocks) {
      handOver();
      sums.endBlock(weights.unit);
    }
  }
  if constexpr (!inBlocks) handOver();
}

}  // namespace bartcore

#endif  // BARTCORE_LEAF_LOOPS_HPP
