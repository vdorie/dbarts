#ifndef BARTCORE_TREE_ROWS_HPP
#define BARTCORE_TREE_ROWS_HPP

#include <algorithm>
#include <bit>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

#include <misc/linearAlgebra.h>

#include "compiler.hpp"
#include "data.hpp"
#include "leaf_map.hpp"
#include "rowpass.hpp"
#include "rowtest.hpp"
#include "tree.hpp"

/// \file
/// Where the rows of a tree are. A Tree holds its splits and how many rows each
/// node has; which they are is held beside it: by MappedRows in the forest's
/// map of rows to leaves, or, for the trees of the variance forest alone, by
/// StoredRows in lists.
///
/// Both answer the same calls (TreeRows). reset() and place() put every row
/// where the tree has it. A move works on the rows under one node: it calls
/// choose() while the tree and its rows agree, may ask listLeaves() for the
/// rows of each leaf there, changes the tree, has split() part the rows by the
/// rules as they then stand, and calls keep() if the change is taken. Until
/// then nothing of where the rows are has changed, so a move that is not taken
/// has its nodes to put back and nothing else, and keep() allocates nothing.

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
  std::vector<index_t> nextOfLeaf_;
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
  /// (Tree::placeRows), handing them on to \p atLeaf. The map is made able to
  /// name the tree's nodes first, which allocates only where the tree has
  /// grown.
  template <typename AtLeaf>
  void place(const ColumnStore& data, Tree& tree, const AtLeaf& atLeaf) {
    map_.provideFor(tree.nodes.size());
    map_.withRows([&](auto rowsOf) {
      const RecordLeaf record{rowsOf(t_)};
      tree.placeRows(data, [&](std::int32_t leaf, const index_t* rows,
                               std::size_t count) {
        record(leaf, rows, count);
        atLeaf(leaf, rows, count);
      });
    });
  }
  void place(const ColumnStore& data, Tree& tree) {
    place(data, tree, [](std::int32_t, const index_t*, std::size_t) {});
  }

  /// Takes the rows under \p nodeIndex for the calls below.
  void choose(const Tree& tree, std::int32_t nodeIndex) {
    node_ = nodeIndex;
    split_ = false;
    inOrder_ = nullptr;
    std::vector<std::int32_t>& leaves = scratch_.leaves_;
    leaves.clear();
    tree.fillBottom(nodeIndex, leaves);
    map_.withRows([&](auto rowsOf) {
      using Leaf = std::remove_reference_t<decltype(*rowsOf(t_))>;
      scratch_.chosen_.assign<Leaf>(leaves, tree.nodes.size());
    });
  }

  /// The chosen rows leaf after leaf, as Tree::forEachLeaf() takes them, the
  /// tree being as it was when they were chosen. The list stands until the next
  /// is asked for.
  const index_t* listLeaves(const Tree& tree) {
    const std::vector<std::int32_t>& leaves = scratch_.leaves_;
    if (leaves.size() == 1) {
      listInOrder(list_);
      return inOrder_ = list_;
    }
    std::vector<index_t>& next = scratch_.nextOfLeaf_;
    next.resize(tree.nodes.size());
    std::size_t first = 0;
    for (const std::int32_t leaf : leaves) {
      next[static_cast<std::size_t>(leaf)] = static_cast<index_t>(first);
      first += tree.at(leaf).numObservations;
    }
    map_.withRows([&](auto rowsOf) {
      const LeafOfRow leafOf{rowsOf(t_)};
      const auto put = [&](std::size_t i) BARTCORE_ALWAYS_INLINE {
        list_[next[leafOf(i)]++] = static_cast<index_t>(i);
      };
      if (node_ == 0) {
        for (std::size_t i = 0; i < numRows(); ++i) put(i);
      } else {
        const std::size_t count = listInOrder(spare_);
        for (std::size_t k = 0; k < count; ++k) put(spare_[k]);
        inOrder_ = spare_;
      }
    });
    return list_;
  }

  /// The chosen rows parted among the leaves now below their node, which get
  /// their counts (Tree::partitionBelow). The list stands until the next is
  /// asked for, and is for the caller to part further.
  index_t* split(const ColumnStore& data, Tree& tree) {
    // a split root's rows are all there are, and nothing reads their list
    if (node_ != 0 || tree.at(0).isBottom()) {
      if (inOrder_ == spare_)
        std::swap(list_, spare_);
      else if (inOrder_ == nullptr)
        listInOrder(list_);
    }
    inOrder_ = nullptr;
    tree.partitionBelow(data, node_, list_, spare_);
    split_ = true;
    return list_;
  }

  /// Room for as many rows as split() lists, to part them further with.
  index_t* spare() { return spare_; }

  /// Gives the children of the chosen rows' node, both leaves, their counts and
  /// sums, and lists no row: what split() and Tree::sumLeaves() would, to the
  /// bit.
  template <typename ResidT>
  void sumChildren(const ColumnStore& data, Tree& tree, const ResidT* y,
                   const double* weights) {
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
    assert(childHoldsItsRows(data, tree, false, y, weights));
    assert(childHoldsItsRows(data, tree, true, y, weights));
  }

  /// The sum of \p weights over the chosen rows, to the bit what their leaf's
  /// sum of the weights would be beside a response held in ResidT.
  template <typename ResidT>
  double sumOfWeights(const double* weights) const {
    return withLists([&](const auto& lists) {
      return sumRows<sumsPerNode<ResidT>>(weights, lists,
                                          RowWeights<LeafSum::response>{})
        .response;
    });
  }

  /// Puts the chosen rows where the tree now has them: as split() parted them,
  /// or, where it was not asked, by the rules, a block at a time.
  void keep(const ColumnStore& data, const Tree& tree) noexcept {
    assert(map_.holds(tree.nodes.size()));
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

  std::size_t numRows() const { return map_.numRows(); }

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

  /// Whether a child of the chosen rows' node has the count and, to the bit,
  /// the sums of the rows the rule sends it, asked row by row without a row
  /// test.
  template <typename ResidT>
  bool childHoldsItsRows(const ColumnStore& data, const Tree& tree,
                         bool onRight, const ResidT* y,
                         const double* weights) const {
    const Node& node(tree.at(node_));
    const Node& child(tree.at(node.leftChild + (onRight ? 1 : 0)));
    const std::size_t variable =
      static_cast<std::size_t>(node.rule.variableIndex);
    std::size_t numOnSide = 0;
    const auto itsRows = [&](const auto& take) {
      map_.withRows([&](auto rowsOf) {
        forEachBlockOf(
          rowsOf(t_), [&](index_t* rows, std::size_t count, index_t*) {
            index_t* const end =
              std::remove_if(rows, rows + count, [&](index_t i) {
                return tree.ruleSendsRight(data, node.rule,
                                           data.codeAt(variable, i)) != onRight;
              });
            numOnSide += static_cast<std::size_t>(end - rows);
            take(rows, static_cast<std::size_t>(end - rows));
          });
      });
    };
    const RowSums own = withRowWeights(weights, [&](auto rowWeights) {
      return sumRows(y, itsRows, rowWeights);
    });
    return child.numObservations == numOnSide && child.holdsSums(own);
  }

  LeafMap& map_;
  std::size_t t_;
  RowScratch& scratch_;
  // the scratch's two lists, whichever way round
  index_t* list_;
  index_t* spare_;
  std::int32_t node_ = invalidNode;
  bool split_ = false;  // whether list_ is what split() made
  // the one of the two that has the chosen rows ascending, if either does
  const index_t* inOrder_ = nullptr;
};

/// Puts lists of rows in ascending order, for StoredRows, whose leaves lie in
/// the order of the tree. Holds a bit a row.
class RowSorter {
public:
  /// Room for lists of the rows below \p numRows.
  explicit RowSorter(std::size_t numRows = 0) { resize(numRows); }

  /// Makes the room for lists of the rows below \p numRows instead.
  void resize(std::size_t numRows) { marks_.assign((numRows + 63) / 64, 0); }

  /// Writes \p count rows, no two the same, to \p out in ascending order. The
  /// two may be one list; otherwise \p rows is left as it is.
  void sort(const index_t* rows, std::size_t count, index_t* out) {
    if (sortsByMarks(count, marks_.size())) {
      sortByMarks(rows, count, out);
    } else {
      if (out != rows) std::copy_n(rows, count, out);
      std::sort(out, out + count);
    }
  }

private:
  friend struct TestPeer;

  /// Lists shorter than this sort by comparison.
  static constexpr std::size_t minMarkedRows = 16;
  /// Words of marks a row above which the walk over the words costs more than
  /// a comparison sort of the list.
  static constexpr std::size_t maxWordsPerRow = 6;

  /// Whether \p count rows sort by marking them in \p numWords words rather
  /// than by comparison: a choice of speed, the ascending order of distinct
  /// rows being one.
  static bool sortsByMarks(std::size_t count, std::size_t numWords) {
    return count >= minMarkedRows && numWords <= maxWordsPerRow * count;
  }

  /// sort() by marking each row and reading the marks back in order. Every
  /// word read is cleared, so the marks are zero on return as on entry.
  void sortByMarks(const index_t* rows, std::size_t count, index_t* out) {
    for (std::size_t m = 0; m < count; ++m) {
      assert(rows[m] / 64 < marks_.size());
      marks_[rows[m] / 64] |= std::uint64_t{1} << (rows[m] % 64);
    }
    [[maybe_unused]] const index_t* const end = out + count;
    for (std::size_t w = 0; w < marks_.size(); ++w)
      for (std::uint64_t word = std::exchange(marks_[w], 0); word != 0;
           word &= word - 1)
        *out++ = static_cast<index_t>(
          64 * w + static_cast<std::size_t>(std::countr_zero(word)));
    assert(out == end);
  }

  std::vector<std::uint64_t> marks_;
};

/// The rows of a tree of the variance forest, the one forest without a map, in
/// a list of its own, leaf after leaf, the left first and each leaf's
/// ascending. Made for the tree's turn and thrown away after.
class StoredRows {
public:
  /// \p rows is the tree's list of all \p numRows.
  StoredRows(index_t* rows, std::size_t numRows, RowScratch& scratch,
             RowSorter& sorter)
    : rows_(rows), numRows_(numRows), scratch_(scratch), sorter_(sorter) {
    assert(scratch.numRows() >= numRows);
  }

  /// Puts every row in the root.
  void reset() noexcept { std::iota(rows_, rows_ + numRows_, index_t{0}); }

  /// Puts every row in the leaf the tree takes it to and counts them, handing
  /// them on to \p atLeaf leaf by leaf. Allocates nothing.
  template <typename AtLeaf>
  void place(const ColumnStore& data, Tree& tree, const AtLeaf& atLeaf) {
    tree.giveRows(0, numRows_);
    if (tree.hasSingleNode()) reset();
    tree.partitionBelow(data, 0, rows_, scratch_.spare());
    tree.forEachLeaf(0, rows_, atLeaf);
  }
  void place(const ColumnStore& data, Tree& tree) {
    place(data, tree, [](std::int32_t, const index_t*, std::size_t) {});
  }

  /// Takes the rows under \p nodeIndex for the calls below.
  void choose(const Tree& tree, std::int32_t nodeIndex) {
    node_ = nodeIndex;
    count_ = tree.at(nodeIndex).numObservations;
    first_ = rows_ + numBefore(tree, nodeIndex);
  }

  /// The chosen rows leaf after leaf, as Tree::forEachLeaf() takes them, the
  /// tree being as it was when they were chosen.
  const index_t* listLeaves(const Tree&) const { return first_; }

  /// The chosen rows parted among the leaves now below their node, which get
  /// their counts (Tree::partitionBelow). The list stands until the next is
  /// asked for.
  index_t* split(const ColumnStore& data, Tree& tree) {
    index_t* const list = scratch_.list();
    if (node_ != 0 || tree.at(0).isBottom()) sorter_.sort(first_, count_, list);
    tree.partitionBelow(data, node_, list, scratch_.spare());
    return list;
  }

  /// Puts the chosen rows where the tree now has them, as split() parted them.
  void keep(const ColumnStore&, const Tree&) noexcept {
    std::copy_n(scratch_.list(), count_, first_);
  }

  /// The rows the list has in \p leaf, the counts of the nodes above it and
  /// beside them being as they were when it was made.
  OneList rowsOfLeaf(const Tree& tree, std::int32_t leaf) const {
    return {rows_ + numBefore(tree, leaf), tree.at(leaf).numObservations};
  }

private:
  /// How many rows lie before a node's: those of every left child whose sibling
  /// is on the way up.
  static std::size_t numBefore(const Tree& tree, std::int32_t nodeIndex) {
    std::size_t result = 0;
    for (std::int32_t i = nodeIndex; tree.at(i).parent != invalidNode;
         i = tree.at(i).parent) {
      const std::int32_t left = tree.at(tree.at(i).parent).leftChild;
      if (i != left) result += tree.at(left).numObservations;
    }
    return result;
  }

  index_t* rows_;
  std::size_t numRows_;
  RowScratch& scratch_;
  RowSorter& sorter_;
  std::int32_t node_ = invalidNode;
  std::size_t count_ = 0;
  index_t* first_ = nullptr;
};

/// What the moves and the installs ask of a tree's rows.
template <typename Rows>
concept TreeRows =
  requires(Rows rows, const ColumnStore& data, Tree& tree, std::int32_t node) {
    { rows.reset() } noexcept;
    { rows.place(data, tree) };
    { rows.choose(tree, node) };
    { rows.listLeaves(tree) } -> std::same_as<const index_t*>;
    { rows.split(data, tree) } -> std::same_as<index_t*>;
    { rows.keep(data, tree) } noexcept;
    { rows.rowsOfLeaf(tree, node) } -> std::same_as<OneList>;
  };
static_assert(TreeRows<MappedRows> && TreeRows<StoredRows>);

/// The weight a merge gives a leaf: the number of its rows, or, where weights
/// is not null, the sum of theirs.
template <TreeRows Rows>
struct WeightOfRows {
  const Tree& tree;
  Rows& rows;
  const double* weights;

  double operator()(std::int32_t leaf) const {
    if (weights == nullptr)
      return static_cast<double>(tree.at(leaf).numObservations);
    const OneList its = rows.rowsOfLeaf(tree, leaf);
    return misc_sumIndexedVectorElements(weights, its.rows, its.n);
  }
};

template <TreeRows Rows>
WeightOfRows(const Tree&, Rows&, const double*) -> WeightOfRows<Rows>;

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
