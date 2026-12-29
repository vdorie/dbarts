#ifndef TESTS_CPP_ROWED_TREE_HPP
#define TESTS_CPP_ROWED_TREE_HPP

// A tree built outside a sampler and a borrowed column read a row at a time,
// for the files that take the data and tree layers alone as well as those that
// take common.hpp.

#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>

#include <bartcore/tree_rows.hpp>

/// Row \p i of a borrowed column as a double, NaN where it is missing.
inline double cellOf(const bartcore::PredictorSourceColumnReader& column,
                     std::size_t i) {
  return bartcore::withColumnCells(column, [i](auto cells) {
    const auto cell = cells.at(i);
    return cells.missing(cell) ? std::nan("") : static_cast<double>(cell);
  });
}

/// Room for trees over \p numRows rows to move them in: one RowScratch, lent to
/// every tree a test builds.
inline bartcore::RowScratch& rowScratch(std::size_t numRows) {
  static bartcore::RowScratch scratch(numRows);
  if (scratch.numRows() < numRows) scratch.resize(numRows);
  return scratch;
}

/// The rows \p leafOf, a leaf for each row, has in the leaves of \p tree at or
/// below \p node, ascending.
inline std::vector<bartcore::index_t> rowsUnder(
  const bartcore::Tree& tree, const std::vector<std::int32_t>& leafOf,
  std::int32_t node) {
  std::vector<std::int32_t> leaves;
  tree.fillBottom(node, leaves);
  std::vector<bartcore::index_t> result;
  for (std::size_t i = 0; i < leafOf.size(); ++i)
    if (std::find(leaves.begin(), leaves.end(), leafOf[i]) != leaves.end())
      result.push_back(static_cast<bartcore::index_t>(i));
  return result;
}

/// A tree with its rows in a map of its own, as a chain has its mean trees.
class RowedTree : public bartcore::Tree {
public:
  /// A single leaf of \p numRows rows.
  void initialize(std::size_t numRows) {
    Tree::initialize(numRows);
    leafOf_.reset(numRows, 1);
  }

  /// Where its rows are, for a move, able to name one more pair of nodes than
  /// the tree has. Lives until the next is asked for.
  bartcore::MappedRows& rows() {
    leafOf_.provideFor(nodes.size() + 2);
    return rows_.emplace(leafOf_, 0, rowScratch(leafOf_.numRows()));
  }

  /// Puts the rows chosen in rows() where the tree now has them, however many
  /// nodes it has grown.
  void keep(const bartcore::ColumnStore& data) {
    leafOf_.provideFor(nodes.size());
    rows_->keep(data, *this);
  }

  /// The weight a merge gives a leaf by its rows (WeightOfRows).
  auto rowWeights(const double* weights) {
    return bartcore::WeightOfRows{*this, rows(), weights};
  }

  /// collapseEmptyNodes(), each leaf weighed by its rows, which are then where
  /// the tree has them.
  void collapse(const bartcore::ColumnStore& data, const double* weights,
                std::vector<double>& params, std::size_t stride = 1) {
    if (collapseEmptyNodes(data, rowWeights(weights), params, stride))
      place(data);
  }

  /// Splits a leaf by \p rule and moves its rows, both children's sums over
  /// \p y taken.
  template <typename ResidT>
  void birth(const bartcore::ColumnStore& data, std::int32_t node,
             const bartcore::Rule& rule, const ResidT* y,
             const double* weights) {
    bartcore::MappedRows& moved = rows();
    moved.choose(*this, node);
    splitLeaf(node, rule);
    moved.sumChildren(data, *this, y, weights);
    moved.keep(data, *this);
  }

  /// Makes the leaf \p node was before birth() of it again.
  void takeBack(std::int32_t node, const bartcore::ColumnStore& data) {
    unsplitLeaf(node);
    place(data);
  }

  /// Puts every row where the rules as they stand take it.
  void place(const bartcore::ColumnStore& data) { rows().place(data, *this); }

  /// place(), the leaves' sums over \p y taken.
  template <typename ResidT>
  void refresh(const bartcore::ColumnStore& data, const ResidT* y,
               const double* weights) {
    place(data);
    sumLeavesUnder(0, y, weights);
  }

  /// The leaf each row is in.
  std::vector<std::int32_t> leafOfRows() const {
    std::vector<std::int32_t> result(leafOf_.numRows());
    for (std::size_t i = 0; i < result.size(); ++i)
      result[i] = static_cast<std::int32_t>(leafOf_.at(0, i));
    return result;
  }

  /// The rows under \p node, ascending.
  std::vector<bartcore::index_t> rowsUnder(std::int32_t node) const {
    return ::rowsUnder(*this, leafOfRows(), node);
  }

  /// The rows under \p node leaf after leaf, as Tree::forEachLeaf() takes them,
  /// each leaf's ascending: a list that stands until the next is asked for.
  const bartcore::index_t* rowsAt(std::int32_t node) const {
    std::vector<std::int32_t> leaves;
    fillBottom(node, leaves);
    rowsAt_.clear();
    for (std::int32_t leaf : leaves)
      for (bartcore::index_t i : rowsUnder(leaf)) rowsAt_.push_back(i);
    return rowsAt_.data();
  }

  /// Takes the sums of the leaves at or below \p node.
  template <typename ResidT>
  void sumLeavesUnder(std::int32_t node, const ResidT* y,
                      const double* weights) {
    sumLeaves(node, rowsAt(node), y, weights);
  }

private:
  bartcore::LeafMap leafOf_;
  std::optional<bartcore::MappedRows> rows_;
  mutable std::vector<bartcore::index_t> rowsAt_;
};

#endif  // TESTS_CPP_ROWED_TREE_HPP
