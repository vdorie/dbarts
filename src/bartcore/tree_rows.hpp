#ifndef BARTCORE_TREE_ROWS_HPP
#define BARTCORE_TREE_ROWS_HPP

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

#include <misc/linearAlgebra.h>

#include "compiler.hpp"
#include "data.hpp"
#include "leaf_loops.hpp"
#include "leaf_map.hpp"
#include "rowpass.hpp"
#include "rowtest.hpp"
#include "tree.hpp"

/// \file
/// Where the rows of a tree are. A Tree holds its splits and how many rows each
/// node has; which they are is held beside it, in the forest's map of rows to
/// leaves (MappedRows).
///
/// reset() and place() put every row where the tree has it. A move works on the
/// rows under one node: it calls choose() while the tree and its rows agree, may
/// ask listLeaves() for the rows of each leaf there, changes the tree, has
/// split() part the rows by the rules as they then stand, and calls keep() if
/// the change is taken. Until then nothing of where the rows are has changed, so
/// a move that is not taken has its nodes to put back and nothing else, and
/// keep() allocates nothing.

namespace bartcore {

/// What a chain lends the tree at hand to move its rows with: two lists of
/// every row, and the notes of a search of the map. Nothing in it outlasts the
/// tree's turn.
class RowScratch {
public:
  /// Room for trees over \p numRows rows.
  explicit RowScratch(std::size_t numRows) { resize(numRows); }

  /// Makes room for trees over \p numRows rows instead.
  void resize(std::size_t numRows) {
    list_.resize(numRows + LeafSet::slack);
    spare_.resize(numRows + LeafSet::slack);
  }

  std::size_t numRows() const { return list_.size() - LeafSet::slack; }

  index_t* list() { return list_.data(); }
  index_t* spare() { return spare_.data(); }

private:
  friend class MappedRows;

  std::vector<index_t> list_, spare_;
  LeafSet chosen_;
  std::vector<std::int32_t> leaves_;
};

/// The rows of tree t of a forest, each held as the leaf it is in and nowhere
/// else. Made for the tree's turn and thrown away after.
///
/// A leaf's rows are found by a search of the whole map, in ascending order:
/// their sums are taken a block of the map at a time, the rows of a block
/// staying in the nearest cache, and only a move that has to put rows in order
/// by leaf lists them all.
class MappedRows {
public:
  MappedRows(LeafMap& map, std::size_t t, RowScratch& scratch)
    : map_(map), t_(t), scratch_(scratch), list_(scratch.list()),
      spare_(scratch.spare()) {
    assert(scratch.numRows() >= map.numRows());
  }

  /// Puts every row in the root.
  void reset() noexcept {
    map_.withRows([&](auto rowsOf) {
      auto* const leafOf = rowsOf(t_);
      std::fill_n(leafOf, numRows(),
                  std::remove_reference_t<decltype(*leafOf)>{0});
    });
  }

  /// Puts every row in the leaf the tree takes it to and counts them
  /// (Tree::placeRows). The map is made able to name the tree's nodes first,
  /// which allocates only where the tree has grown.
  void place(const ColumnStore& data, Tree& tree) {
    map_.provideFor(tree.nodes.size());
    map_.withRows([&](auto rowsOf) {
      tree.placeRows(data, RecordLeaf{rowsOf(t_)});
    });
  }

  /// Takes the rows under \p nodeIndex for the calls below.
  void choose(const Tree& tree, std::int32_t nodeIndex) {
    node_ = nodeIndex;
    split_ = false;
    inOrder_ = false;
    std::vector<std::int32_t>& leaves = scratch_.leaves_;
    leaves.clear();
    tree.fillBottom(nodeIndex, leaves);
    map_.withRows([&](auto rowsOf) {
      using Leaf = std::remove_reference_t<decltype(*rowsOf(t_))>;
      scratch_.chosen_.assign<Leaf>(leaves, tree.nodes.size());
    });
  }

  /// The chosen rows leaf after leaf, as Tree::forEachLeaf() takes them, the
  /// tree and its rules being as they were when the rows were chosen. The list
  /// stands until the next is asked for.
  const index_t* listLeaves(const ColumnStore& data, const Tree& tree) {
    const std::size_t count = listInOrder(list_);
    inOrder_ = scratch_.leaves_.size() == 1;
    // by the rules, which say what the map does: to part a list at each split
    // costs a fraction of counting it by the leaves the map has
    tree.routeRows(data, data.train, list_, count, spare_,
                   [](std::int32_t, const index_t*, std::size_t) {}, node_);
    return list_;
  }

  /// The chosen rows parted among the leaves now below their node, which get
  /// their counts (Tree::partitionBelow). The list stands until the next is
  /// asked for, and is for the caller to part further.
  index_t* split(const ColumnStore& data, Tree& tree) {
    // a split root's rows are all there are, and nothing reads their list
    if (!inOrder_ && (node_ != 0 || tree.at(0).isBottom())) listInOrder(list_);
    tree.partitionBelow(data, node_, list_, spare_);
    split_ = true;
    inOrder_ = false;
    return list_;
  }

  /// Room for as many rows as split() lists, to part them further with.
  index_t* spare() { return spare_; }

  /// Gives the children of the chosen rows' node, both leaves, their counts and
  /// sums, and lists no row: what split() and Tree::sumLeaves() would, to the
  /// bit.
  template <typename ResidT, typename Weights>
  void sumChildren(const ColumnStore& data, Tree& tree, const ResidT* y,
                   const Weights& weights) {
    const Node& node(tree.at(node_));
    const SplitSums sums = withRowWeights(weights, [&](auto rowWeights) {
      return tree.withRowTest(data, data.train, node.rule, [&](auto goesRight) {
        return withLists([&](const auto& lists) {
          return sumSplit(y, lists, rowWeights, goesRight);
        });
      });
    });
    tree.setChildCounts(node_, sums.numOnLeft);
    tree.at(node.leftChild).setSums(sums.left);
    tree.at(node.leftChild + 1).setSums(sums.right);
    assert(leavesHoldTheirRows(data, tree, node_, y, weights));
  }

  /// Gives the nodes below the chosen rows' node their counts and its leaves
  /// their sums, many rows at a time, and lists no row: what split() and
  /// Tree::sumLeaves() would, to the bit. Returns false, and does nothing, where
  /// the rows are to be gone over by themselves (routeOf).
  template <typename ResidT, typename Weights>
  bool sumBelow(const ColumnStore& data, Tree& tree, const ResidT* y,
                const Weights& weights) {
    BranchRoute route;
    const ByteLeaf* const leafOf = routeOf(data, tree, route);
    if (leafOf == nullptr) return false;
    withRowWeights(weights, [&](auto rowWeights) {
      BranchSums sums(route, y, rowWeights);
      for (std::size_t first = 0; first < numRows(); first += blockRows) {
        const std::size_t count = std::min(blockRows, numRows() - first);
        std::uint8_t reached[blockRows];
        route.route(leafOf, first, count, reached);
        sums.add(first, count, reached);
      }
      route.setCounts(tree);
      sums.setSums(tree);
    });
    assert(leavesHoldTheirRows(data, tree, node_, y, weights));
    return true;
  }

  /// The sum of \p weights, a value a row, over the chosen rows, to the bit what
  /// sumRows() gives for them beside a response, in the weights' unit.
  template <typename Value>
  double sumOfWeights(const Value* weights) const {
    return withLists([&](const auto& lists) {
      return sumRows(weights, lists, RowWeights<LeafSum::response, Value>{})
        .response;
    });
  }

  /// Puts the chosen rows where the tree now has them: as split() parted them,
  /// or, where it was not asked, by the rules, a block at a time.
  void keep(const ColumnStore& data, const Tree& tree) noexcept {
    assert(map_.holds(tree.nodes.size()));
    BranchRoute route;
    ByteLeaf* const held = split_ ? nullptr : routeOf(data, tree, route);
    if (held != nullptr) {
      for (std::size_t first = 0; first < numRows(); first += blockRows)
        route.route(held, first, std::min(blockRows, numRows() - first),
                    reinterpret_cast<std::uint8_t*>(held + first));
      return;
    }
    map_.withRows([&](auto rowsOf) {
      auto* const leafOf = rowsOf(t_);
      const RecordLeaf record{leafOf};
      if (split_)
        tree.forEachLeaf(node_, list_, record);
      else
        forEachBlockOf(leafOf, [&](index_t* rows, std::size_t count,
                                   index_t* spare) {
          tree.routeRows(data, data.train, rows, count, spare, record, node_);
        });
    });
  }

  /// The rows the map has in \p leaf, whatever has become of the tree above
  /// since they were placed. The list stands until the next is asked for.
  OneList rowsOfLeaf(const Tree& tree, std::int32_t leaf) {
    choose(tree, leaf);
    const std::size_t count = listInOrder(list_);
    return {list_, count};
  }

private:
  /// The rows of the map searched at a time: few enough that those found, their
  /// residuals and one column's codes stay in the nearest cache.
  static constexpr std::size_t blockRows = 2048;
  static_assert(blockRows == singleSumRows,
                "no two lists of rows share a block of the sums (OneList)");

  /// The chosen rows are routed many at a time where they are at least one in
  /// this many of the map's. The loops that do it go by every row of the map
  /// whoever holds it, and for fewer the search for the rows, which reads the map
  /// alone, and a few rows by themselves are quicker.
  static constexpr std::size_t leastShareRouted = 32;

  std::size_t numRows() const { return map_.numRows(); }

  /// Takes the rules below the chosen rows' node into \p route and returns the
  /// tree's part of the map, for the rows to be routed many at a time; null where
  /// they cannot be (BranchRoute::assign), a leaf takes more than a byte or the
  /// rows are too few for it (leastShareRouted).
  ByteLeaf* routeOf(const ColumnStore& data, const Tree& tree,
                    BranchRoute& route) const noexcept {
    if (tree.at(node_).numObservations * leastShareRouted < numRows())
      return nullptr;
    return map_.withRows([&](auto rowsOf) -> ByteLeaf* {
      if constexpr (std::is_same_v<decltype(rowsOf(t_)), ByteLeaf*>)
        if (route.assign(data, tree, node_, scratch_.leaves_))
          return rowsOf(t_);
      return nullptr;
    });
  }

  /// Calls take(rows, count, spare) for the chosen rows in order, those of
  /// blockRows rows of the map at a time, rows holding their numbers and spare
  /// room for as many, both for take to write as it likes. A take that moves
  /// rows moves none that are still to be found.
  template <typename Leaf, typename Take>
  void forEachBlockOf(const Leaf* leafOf, const Take& take) const {
    if (node_ == 0) {
      forEachRowBlock(0, numRows(), take);
      return;
    }
    index_t rows[blockRows + LeafSet::slack], spare[blockRows];
    for (std::size_t first = 0; first < numRows(); first += blockRows) {
      const std::size_t last = std::min(first + blockRows, numRows());
      take(rows, scratch_.chosen_.find(leafOf, first, last, rows), spare);
    }
  }

  /// Returns use(lists), lists being the chosen rows as sumRows() takes them.
  template <typename Use>
  auto withLists(const Use& use) const {
    if (node_ == 0) return use(OneList{nullptr, numRows()});
    return map_.withRows([&](auto rowsOf) {
      return use([&](const auto& take) {
        forEachBlockOf(rowsOf(t_), [&](const index_t* rows, std::size_t count,
                                       index_t*) { take(rows, count); });
      });
    });
  }

  /// Writes the chosen rows to \p list, ascending, and returns their number.
  std::size_t listInOrder(index_t* list) const {
    if (node_ == 0) {
      std::iota(list, list + numRows(), index_t{0});
      return numRows();
    }
    return map_.withRows([&](auto rowsOf) {
      return scratch_.chosen_.find(rowsOf(t_), 0, numRows(), list);
    });
  }

  /// Whether each leaf at or below \p node, the chosen rows' or one below it,
  /// has the count and, to the bit, the sums of the rows the rules send it, asked
  /// row by row without a row test.
  template <typename ResidT, typename Weights>
  bool leavesHoldTheirRows(const ColumnStore& data, const Tree& tree,
                           std::int32_t node, const ResidT* y,
                           const Weights& weights) const {
    const Node& at(tree.at(node));
    if (!at.isBottom())
      return leavesHoldTheirRows(data, tree, at.leftChild, y, weights) &&
             leavesHoldTheirRows(data, tree, at.leftChild + 1, y, weights);
    std::size_t numReaching = 0;
    const auto itsRows = [&](const auto& take) {
      map_.withRows([&](auto rowsOf) {
        forEachBlockOf(
          rowsOf(t_), [&](index_t* rows, std::size_t count, index_t*) {
            index_t* const end =
              std::remove_if(rows, rows + count, [&](index_t i) {
                return tree.findBottomNodeForObservation(data, i) != node;
              });
            numReaching += static_cast<std::size_t>(end - rows);
            take(rows, static_cast<std::size_t>(end - rows));
          });
      });
    };
    const RowSums own = withRowWeights(weights, [&](auto rowWeights) {
      return sumRows(y, itsRows, rowWeights);
    });
    return at.numObservations == numReaching && at.holdsSums(own);
  }

  LeafMap& map_;
  std::size_t t_;
  RowScratch& scratch_;
  index_t* list_;  // the scratch's two lists
  index_t* spare_;
  std::int32_t node_ = invalidNode;
  bool split_ = false;  // whether list_ is what split() made
  // whether list_ holds the chosen rows in ascending order, as listLeaves()
  // leaves those of one leaf and the split of a leaf wants them
  bool inOrder_ = false;
};

/// The weight a merge gives a leaf: the number of its rows, or, where weights
/// is not null, the sum of theirs.
struct WeightOfRows {
  const Tree& tree;
  MappedRows& rows;
  const double* weights;

  double operator()(std::int32_t leaf) const {
    if (weights == nullptr)
      return static_cast<double>(tree.at(leaf).numObservations);
    const OneList its = rows.rowsOfLeaf(tree, leaf);
    return misc_sumIndexedVectorElements(weights, its.rows, its.n);
  }
};

/// The weight a merge gives a leaf whose rows are no longer to be had: the sum
/// of theirs it holds.
struct WeightHeld {
  const Tree& tree;

  double operator()(std::int32_t leaf) const {
    return tree.at(leaf).sumWeights;
  }
};

}  // namespace bartcore

#endif  // BARTCORE_TREE_ROWS_HPP
