#ifndef BARTCORE_LEAF_LOOPS_HPP
#define BARTCORE_LEAF_LOOPS_HPP

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <type_traits>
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
/// side by side, in the order NodeSums has for a residual held in \p Held.
template <typename Held>
class BranchSums {
public:
  explicit BranchSums(const BranchRoute& route) : route_(route) {
    std::fill_n(response_.begin(), numSums * route.numLeaves(), 0.0);
    std::fill_n(weight_.begin(), numSums * route.numLeaves(), 0.0);
  }

  /// Adds \p count rows of \p y and \p weights, which may be null, \p leafOf
  /// being the leaf each is in. The first row's number is a multiple of numSums.
  void add(const Held* y, const double* weights, const std::uint8_t* leafOf,
           std::size_t count) {
    const auto sum = [&](auto* loop) {
      loop(y, weights, leafOf, count, route_.leaves(), route_.numLeaves(),
           response_.data(), weight_.data());
    };
    if constexpr (std::is_same_v<Held, float>) sum(leafLoops()->sumFloat);
    else sum(leafLoops()->sumDouble);
  }

  /// Gives the leaves their sums, which have their counts.
  void setSums(Tree& tree, bool weighted) const {
    for (std::size_t k = 0; k < route_.numLeaves(); ++k) {
      Node& leaf(tree.at(route_.leaves()[k]));
      const auto sumOf = [&](const auto& sums) {
        return addInTurn<numSums>(
          [&](std::size_t s) { return sums[numSums * k + s]; });
      };
      leaf.setSums({weighted ? sumOf(weight_)
                             : static_cast<double>(leaf.numObservations),
                    sumOf(response_)});
    }
  }

private:
  static constexpr std::size_t numSums = sumsPerNode<Held>;
  using Sums = std::array<double, numSums * MISC_LEAF_LOOP_LEAVES>;

  const BranchRoute& route_;
  Sums response_, weight_;
};

}  // namespace bartcore

#endif  // BARTCORE_LEAF_LOOPS_HPP
