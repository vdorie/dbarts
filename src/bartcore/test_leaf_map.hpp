#ifndef BARTCORE_TEST_LEAF_MAP_HPP
#define BARTCORE_TEST_LEAF_MAP_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "data.hpp"
#include "rowtest.hpp"
#include "tree.hpp"

/// \file
/// Which leaf each test row reaches in each tree of a forest, kept between
/// sweeps so that only a tree that changed routes its rows again.

namespace bartcore {

/// The leaves the test rows reach in the trees of one forest, 4 bytes a row a
/// tree, and a mark for each tree that says its rows are to be routed again.
///
/// The map is scratch: it follows from the trees and the test rows and is in no
/// saved state. Whatever changes where a test row falls in a tree - the tree's
/// structure or a rule of it, the test rows, or the codes they are read as -
/// must mark the tree. A tree changed and not marked predicts from the leaves
/// it used to have, and nothing says so. Leaf values may change freely: the map
/// holds leaf numbers alone.
class TestLeafMap {
public:
  /// Makes room for \p numRows test rows in each of \p numTrees trees and marks
  /// every tree. A map of that size already keeps its room and writes nothing to
  /// it, so new test rows may come before every draw. Otherwise the room held
  /// before is given back first, so the two are never held at once; a throw
  /// leaves a map of no rows.
  void resize(std::size_t numRows, std::size_t numTrees) {
    if (numRows == numRows_ && numTrees == stale_.size()) {
      markEveryTreeStale();
      return;
    }
    numRows_ = 0;
    std::vector<std::uint32_t>().swap(leafOf_);
    stale_.assign(numTrees, 1);
    leafOf_.resize(numRows * numTrees);
    numRows_ = numRows;
  }

  /// Marks tree \p t.
  void markStale(std::size_t t) noexcept { stale_[t] = 1; }

  /// Marks every tree.
  void markEveryTreeStale() noexcept {
    std::fill(stale_.begin(), stale_.end(), std::uint8_t(1));
  }

  /// Routes test rows [\p begin, \p end) of \p data through each marked tree of
  /// [\p first, \p last). Threads may each take a range of the rows at once, so
  /// the marks stay until clearMarks().
  void route(const ColumnStore& data, const std::vector<Tree>& trees,
             std::size_t first, std::size_t last, std::size_t begin,
             std::size_t end) {
    for (std::size_t t = first; t < last; ++t) {
      if (stale_[t] == 0) continue;
      const RecordLeaf record{leafOf_.data() + t * numRows_};
      forEachRowBlock(begin, end, [&](index_t* rows, std::size_t count,
                                      index_t* spare) {
        trees[t].routeRows(data, data.test, rows, count, spare, record);
      });
    }
  }

  /// Clears the marks of trees [\p first, \p last), every test row having been
  /// routed through those that were marked.
  void clearMarks(std::size_t first, std::size_t last) noexcept {
    std::fill(stale_.begin() + static_cast<std::ptrdiff_t>(first),
              stale_.begin() + static_cast<std::ptrdiff_t>(last),
              std::uint8_t(0));
  }

  /// Tree \p t's leaf by test row, an arena node number. Read only where the
  /// tree is not marked.
  const std::uint32_t* leafOf(std::size_t t) const {
    return leafOf_.data() + t * numRows_;
  }

#ifndef NDEBUG
  /// Whether every tree of \p trees that is not marked sends each test row of
  /// \p data to the leaf the map holds.
  bool matches(const ColumnStore& data, const std::vector<Tree>& trees) const {
    bool same = stale_.size() == trees.size() &&
                numRows_ == data.numTestObservations;
    for (std::size_t t = 0; t < trees.size() && same; ++t) {
      if (stale_[t] != 0) continue;
      const std::uint32_t* held = leafOf(t);
      forEachRowBlock(0, numRows_, [&](index_t* rows, std::size_t count,
                                       index_t* spare) {
        trees[t].routeRows(data, data.test, rows, count, spare,
                           [&](std::int32_t leaf, const index_t* reached,
                               std::size_t numReached) {
          for (std::size_t k = 0; k < numReached; ++k)
            same = same &&
                   held[reached[k]] == static_cast<std::uint32_t>(leaf);
        });
      });
    }
    return same;
  }
#endif

private:
  friend struct TestPeer;

  std::size_t numRows_ = 0;
  std::vector<std::uint32_t> leafOf_;  // tree-major: numRows_ entries a tree
  std::vector<std::uint8_t> stale_;
};

}  // namespace bartcore

#endif  // BARTCORE_TEST_LEAF_MAP_HPP
