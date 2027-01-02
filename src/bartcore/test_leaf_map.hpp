#ifndef BARTCORE_TEST_LEAF_MAP_HPP
#define BARTCORE_TEST_LEAF_MAP_HPP

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "data.hpp"
#include "leaf_map.hpp"
#include "paths.hpp"
#include "rowtest.hpp"
#include "test_settings.hpp"
#include "tree.hpp"

/// \file
/// Which leaf each test row reaches in each tree of a forest, kept between
/// sweeps so that only a tree that changed routes its rows again.

namespace bartcore {

/// The leaves the test rows reach in the trees of one forest, and a mark for
/// each tree that says its rows are to be routed again.
///
/// The map is scratch: it follows from the trees and the test rows and is in no
/// saved state. Whatever changes where a test row falls in a tree - the tree's
/// structure or a rule of it, the test rows, or the codes they are read as -
/// must mark the tree. A tree changed and not marked predicts from the leaves
/// it used to have, and nothing says so. Leaf values may change freely: the map
/// holds leaf numbers alone.
class TestLeafMap {
public:
  /// Marks every one of \p numTrees trees, for \p numRows new test rows. Takes
  /// no room for them, which provideFor() does. A map that has room for as many
  /// keeps it and writes nothing to it, so new test rows may come before every
  /// draw; any other room is given back.
  void resize(std::size_t numRows, std::size_t numTrees) {
    if (numRows != leafOf_.numRows() || numTrees != stale_.size())
      leafOf_.reset(0, 0);
    stale_.assign(numTrees, 1);
  }

  /// Marks tree \p t.
  void markStale(std::size_t t) noexcept { stale_[t] = 1; }

  /// Marks every tree.
  void markEveryTreeStale() noexcept {
    std::fill(stale_.begin(), stale_.end(), std::uint8_t(1));
  }

  /// Gives the map room for \p numRows test rows, where it has none, and makes
  /// it able to name every node of the marked trees, before any thread routes a
  /// row through one. A throw leaves every row where the map had it.
  void provideFor(std::size_t numRows, const std::vector<Tree>& trees) {
    // widened first, which costs a map without room nothing
    for (std::size_t t = 0; t < trees.size(); ++t)
      if (stale_[t] != 0) leafOf_.provideFor(trees[t].nodes.size());
    if (leafOf_.numRows() != numRows) leafOf_.reset(numRows, trees.size());
  }

  /// Routes test rows [\p begin, \p end) of \p data through each marked tree,
  /// which provideFor() has seen. Threads may each take a range of the rows at
  /// once, so the marks stay until clearMarks().
  void route(const ColumnStore& data, const std::vector<Tree>& trees,
             std::size_t begin, std::size_t end) {
    leafOf_.withRows([&](auto rowsOf) {
      for (std::size_t t = 0; t < trees.size(); ++t) {
        if (stale_[t] == 0) continue;
        BARTCORE_COUNT_PATH(TestLeafMap, Path::testTreeRouted);
        assert(leafOf_.holds(trees[t].nodes.size()));
        const RecordLeaf record{rowsOf(t)};
        forEachRowBlock(begin, end, [&](index_t* rows, std::size_t count,
                                        index_t* spare) {
          trees[t].routeRows(data, data.test, rows, count, spare, record);
        });
      }
    });
  }

  /// Finds for each marked tree which settings it tells apart.
  void part(const ColumnStore& data, const RowSettings& settings,
            const std::vector<Tree>& trees, SettingSums& sums) const {
    for (std::size_t t = 0; t < trees.size(); ++t)
      if (stale_[t] != 0) sums.part(data, settings, trees[t], t);
  }

  /// route() for rows [\p begin, \p end) of each setting that \p sums holds a
  /// marked tree's leaves for. The map's other rows hold nothing.
  void routeSettings(const ColumnStore& data, const std::vector<Tree>& trees,
                     const SettingSums& sums, std::size_t begin,
                     std::size_t end) {
    const std::size_t n = data.numObservations;
    leafOf_.withRows([&](auto rowsOf) {
      for (std::size_t t = 0; t < trees.size(); ++t) {
        if (stale_[t] == 0) continue;
        const RecordLeaf record{rowsOf(t)};
        sums.forEachHeld(t, [&](std::size_t s) {
          const std::size_t start = (s - 1) * n;
          forEachRowBlock(start + begin, start + end,
                          [&](index_t* rows, std::size_t count,
                              index_t* spare) {
            trees[t].routeRows(data, data.test, rows, count, spare, record);
          });
        });
      }
    });
  }

  /// Clears every mark, every test row having been routed through the trees
  /// that were marked.
  void clearMarks() noexcept {
    std::fill(stale_.begin(), stale_.end(), std::uint8_t(0));
  }

  /// The leaves by test row, read only for trees that are not marked.
  const LeafMap& leafOf() const { return leafOf_; }

#ifndef NDEBUG
  /// Whether every tree of \p trees that is not marked sends each test row of
  /// \p data to the leaf the map holds.
  bool matches(const ColumnStore& data, const std::vector<Tree>& trees) const {
    bool same = stale_.size() == trees.size();
    for (std::size_t t = 0; t < trees.size() && same; ++t) {
      if (stale_[t] != 0) continue;
      same = leafOf_.numRows() == data.numTestObservations;
      forEachRowBlock(0, leafOf_.numRows(), [&](index_t* rows,
                                                std::size_t count,
                                                index_t* spare) {
        trees[t].routeRows(data, data.test, rows, count, spare,
                           [&](std::int32_t leaf, const index_t* reached,
                               std::size_t numReached) {
          for (std::size_t k = 0; k < numReached; ++k)
            same = same && leafOf_.at(t, reached[k]) ==
                             static_cast<std::size_t>(leaf);
        });
      });
    }
    return same;
  }
#endif

private:
  friend struct TestPeer;

  LeafMap leafOf_;
  std::vector<std::uint8_t> stale_;
};

}  // namespace bartcore

#endif  // BARTCORE_TEST_LEAF_MAP_HPP
