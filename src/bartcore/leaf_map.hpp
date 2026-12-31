#ifndef BARTCORE_LEAF_MAP_HPP
#define BARTCORE_LEAF_MAP_HPP

#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <misc/byteScan.h>

#include "compiler.hpp"
#include "data.hpp"
#include "paths.hpp"
#include "rowpass.hpp"

/// \file
/// Which leaf each row is in, in each tree of a forest.

namespace bartcore {

/// A leaf's arena node number held in one byte. A type of its own, since an
/// unsigned char may alias anything: a pass that writes the residual between
/// two reads of the map would have to read it twice.
enum class ByteLeaf : std::uint8_t {};

/// A leaf's arena node number held in four bytes.
using WideLeaf = std::uint32_t;

/// The nodes of the rows of one batch, a byte each in one word, the first row's
/// lowest.
template <typename Word>
struct LeafOfBatchRow {
  Word leaves;
  std::size_t first;

  BARTCORE_ALWAYS_INLINE std::size_t operator()(std::size_t i) const {
    return static_cast<std::size_t>((leaves >> (8 * (i - first))) & 0xff);
  }
};

/// The node of a row in one tree, read from the tree's part of a LeafMap.
template <typename Leaf>
struct LeafOfRow {
  const Leaf* leafOf;

  BARTCORE_ALWAYS_INLINE std::size_t operator()(std::size_t i) const {
    return static_cast<std::size_t>(leafOf[i]);
  }

  /// The same for the \p Width rows from \p first on: one load for them all,
  /// where the machine's byte \p order puts the first row's leaf lowest.
  template <std::size_t Width, std::endian order = std::endian::native>
    requires(std::is_same_v<Leaf, ByteLeaf> && (Width == 4 || Width == 8))
  BARTCORE_ALWAYS_INLINE auto overBatch(std::size_t first) const {
    if constexpr (order == std::endian::little) {
      using Word =
        std::conditional_t<Width == 8, std::uint64_t, std::uint32_t>;
      Word leaves;
      std::memcpy(&leaves, leafOf + first, sizeof leaves);
      return LeafOfBatchRow<Word>{leaves, first};
    } else {
      return *this;
    }
  }
};
template <typename Leaf>
LeafOfRow(const Leaf*) -> LeafOfRow<Leaf>;

/// Some leaves of one tree, to find the rows of in its part of a LeafMap.
class LeafSet {
public:
  /// How many entries past those it finds find() may write.
  static constexpr std::size_t slack = MISC_FIND_BYTES_SLACK;

  /// Takes \p leaves, one at least and no two the same, of a tree of
  /// \p numNodes nodes whose rows are held as \p Leaf.
  template <typename Leaf>
  void assign(const std::vector<std::int32_t>& leaves, std::size_t numNodes) {
    assert(!leaves.empty());
    if constexpr (std::is_same_v<Leaf, ByteLeaf>) {
      wanted_.clear();
      for (const std::int32_t leaf : leaves)
        wanted_.push_back(static_cast<std::uint8_t>(leaf));
    } else {
      wanted_.assign(numNodes, 0);
      for (const std::int32_t leaf : leaves)
        wanted_[static_cast<std::size_t>(leaf)] = 1;
    }
  }

  /// Writes those of rows \p first to \p last - 1 that are in the leaves to
  /// \p rows, ascending, and returns how many there are. \p rows has room for
  /// them and slack more.
  std::size_t find(const ByteLeaf* leafOf, std::size_t first, std::size_t last,
                   index_t* rows) const {
    static_assert(sizeof(ByteLeaf) == 1 &&
                  sizeof(index_t) == sizeof(misc_index_t));
    return misc_findBytes(
      reinterpret_cast<const std::uint8_t*>(leafOf + first), last - first,
      wanted_.data(), wanted_.size(), static_cast<index_t>(first), rows);
  }
  std::size_t find(const WideLeaf* leafOf, std::size_t first, std::size_t last,
                   index_t* rows) const {
    std::size_t count = 0;
    for (std::size_t i = first; i < last; ++i) {
      rows[count] = static_cast<index_t>(i);
      count += wanted_[leafOf[i]];
    }
    return count;
  }

private:
  // the leaves' numbers, a byte each; or, for a map of wide leaves, a 0 or a 1
  // a node
  std::vector<std::uint8_t> wanted_;
};

/// The leaf of each row in each tree of a forest, tree by tree: one byte a row
/// a tree until a tree passes 256 nodes, and from then on four for them all.
///
/// Whoever is to write the leaves of a tree that may have grown asks
/// provideFor() first, while a failed allocation can still leave everything as
/// it was. The width is the map's and not a tree's, so a pass over several trees
/// looks it up once and is compiled for two widths, not for each mix of them.
class LeafMap {
  template <typename Leaf>
  struct RowsOf {
    Leaf* leaves;
    std::size_t numRows;

    BARTCORE_ALWAYS_INLINE Leaf* operator()(std::size_t t) const {
      return leaves + t * numRows;
    }
  };
  template <typename Leaf>
  RowsOf(Leaf*, std::size_t) -> RowsOf<Leaf>;

  template <typename Map, typename Use>
  BARTCORE_ALWAYS_INLINE static decltype(auto) withRowsOf(Map& map, Use& use) {
    if (auto* narrow = std::get_if<std::vector<ByteLeaf>>(&map.leaves_))
      return use(RowsOf{narrow->data(), map.numRows_});
    BARTCORE_COUNT_PATH(LeafMap, Path::leafMapWide);
    auto* wide = std::get_if<std::vector<WideLeaf>>(&map.leaves_);
    return use(RowsOf{wide->data(), map.numRows_});
  }

public:
  /// Puts every one of \p numRows rows in node 0 of each of \p numTrees trees,
  /// at the width the map has. Room that is too small is given back before more
  /// is asked for, so the two are never held at once, and none is kept for a map
  /// of no rows, which is what a throw leaves.
  void reset(std::size_t numRows, std::size_t numTrees) {
    numRows_ = 0;
    std::visit(
      [size = numRows * numTrees](auto& leaves) {
        using Leaves = std::remove_reference_t<decltype(leaves)>;
        if (size == 0 || size > leaves.capacity()) Leaves().swap(leaves);
        leaves.assign(size, typename Leaves::value_type{0});
      },
      leaves_);
    numRows_ = numRows;
  }

  std::size_t numRows() const { return numRows_; }

  /// Whether the map can name every node of a tree of \p numNodes.
  bool holds(std::size_t numNodes) const {
    return numNodes <= maxByteNodes_ ||
           std::holds_alternative<std::vector<WideLeaf>>(leaves_);
  }

  /// Makes the map able to name every node of a tree of \p numNodes, the rows'
  /// leaves staying what they are. A throw leaves the map as it was.
  void provideFor(std::size_t numNodes) {
    if (holds(numNodes)) return;
    const std::vector<ByteLeaf>& narrow =
      *std::get_if<std::vector<ByteLeaf>>(&leaves_);
    std::vector<WideLeaf> wide(narrow.size());
    for (std::size_t i = 0; i < narrow.size(); ++i)
      wide[i] = static_cast<WideLeaf>(narrow[i]);
    leaves_ = std::move(wide);
  }

  /// Returns use(rowsOf), rowsOf(t) being tree t's leaf by row as the map holds
  /// it, a ByteLeaf or a WideLeaf a row.
  template <typename Use>
  BARTCORE_ALWAYS_INLINE decltype(auto) withRows(Use&& use) const {
    return withRowsOf(*this, use);
  }
  /// The same, for a use that writes.
  template <typename Use>
  BARTCORE_ALWAYS_INLINE decltype(auto) withRows(Use&& use) {
    return withRowsOf(*this, use);
  }

  /// The leaf of row \p i in tree \p t, for a reader of few.
  std::size_t at(std::size_t t, std::size_t i) const {
    return withRows([&](auto rowsOf) {
      return static_cast<std::size_t>(rowsOf(t)[i]);
    });
  }

private:
  friend struct TestPeer;

  std::variant<std::vector<ByteLeaf>, std::vector<WideLeaf>> leaves_;
  std::size_t numRows_ = 0;
  /// The most nodes a tree may have while a leaf takes one byte; a test lowers
  /// it to see a small tree widen the map.
  std::size_t maxByteNodes_ = 256;
};

/// Calls use(fitOf), fitOf(t) being tree t's fit by row (GatheredFit) where
/// each leaf holds one value: \p valuesByTree has each tree's by node, and
/// \p map each row's leaf.
template <typename Use>
BARTCORE_ALWAYS_INLINE inline void
withGatheredFits(const LeafMap& map,
                 const std::vector<std::vector<double>>& valuesByTree,
                 const Use& use) {
  map.withRows([&](const auto& rowsOf) BARTCORE_ALWAYS_INLINE {
    use([&](std::size_t t) BARTCORE_ALWAYS_INLINE {
      return GatheredFit{valuesByTree[t].data(), LeafOfRow{rowsOf(t)},
                         valuesByTree[t].size()};
    });
  });
}

}  // namespace bartcore

#endif  // BARTCORE_LEAF_MAP_HPP
