#ifndef BARTCORE_LEAF_CACHE_HPP
#define BARTCORE_LEAF_CACHE_HPP

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "tree.hpp"

/// \file
/// What a leaf model keeps from one look at a leaf's rows to the next.

namespace bartcore {

/// One Held for each leaf of each tree a chain holds, good for as long as its
/// node has the rows it had when it was made, which the node's mark
/// (Node::rowsMark) says: a move that is taken, or a tree whose rows are placed
/// again, needs nothing dropped here. What else a Held was made from is the
/// owner's to watch, by clear().
///
/// A node has room for two, so that what was made for the rows a move proposes
/// stands beside what the node's leaf has, which is needed again if the move is
/// refused.
///
/// It spends a number of bytes and no more; a leaf past them is not kept, and
/// its owner makes its Held each time.
template <typename Held>
class LeafCache {
public:
  /// Empties the cache and gives it \p numBytes to spend.
  void setBudget(std::size_t numBytes) {
    clear();
    budget_ = numBytes;
  }

  void clear() {
    trees_.clear();
    lastFound_ = 0;
    numBytesUsed_ = 0;
  }

  /// What is kept for the rows node \p nodeIndex has, null where nothing is.
  /// Stands until the cache is next written.
  Held* find(const Tree& tree, std::int32_t nodeIndex) {
    const std::uint64_t rowsMark = tree.at(nodeIndex).rowsMark;
    assert(rowsMark != 0);
    std::vector<NodeEntries>& nodes = nodesOf(tree);
    const std::size_t index = static_cast<std::size_t>(nodeIndex);
    if (index >= nodes.size()) return nullptr;
    for (Entry& entry : nodes[index].entries)
      if (entry.rowsMark == rowsMark) return &entry.held;
    return nullptr;
  }

  /// Keeps for the rows node \p nodeIndex has what \p fill(held) makes of the
  /// Held that was there, \p numBytes of it, and returns it as find() would;
  /// null, nothing kept and \p fill not called, where the budget does not have
  /// them. An exception out of \p fill leaves nothing kept.
  ///
  /// It takes the place of what was kept for those rows, or else a free one, or
  /// else that of the one of the node's two kept last.
  template <typename Fill>
  Held* keep(const Tree& tree, std::int32_t nodeIndex, std::size_t numBytes,
             const Fill& fill) {
    std::vector<NodeEntries>& nodes = nodesOf(tree);
    const std::size_t index = static_cast<std::size_t>(nodeIndex);
    if (index >= nodes.size()) nodes.resize(index + 1);
    const std::uint64_t rowsMark = tree.at(nodeIndex).rowsMark;
    Entry& entry = nodes[index].entryFor(rowsMark);
    numBytesUsed_ -= entry.numBytes;
    entry.numBytes = 0;
    entry.rowsMark = 0;
    if (numBytesUsed_ + numBytes > budget_) {
      entry.held = Held();
      return nullptr;
    }
    fill(entry.held);
    entry.rowsMark = rowsMark;
    entry.numBytes = numBytes;
    numBytesUsed_ += numBytes;
    return &entry.held;
  }

  /// Drops what \p tree has that is not for the rows of one of its leaves, a
  /// proposed leaf's among it, so that the budget goes to the leaves there are.
  /// For a tree no move is under way in.
  void dropAllButLeaves(const Tree& tree) {
    std::vector<NodeEntries>& nodes = nodesOf(tree);
    for (std::size_t index = 0; index < nodes.size(); ++index) {
      const bool isLeaf =
        index < tree.nodes.size() && tree.nodes[index].isBottom();
      for (Entry& entry : nodes[index].entries) {
        if (entry.rowsMark == 0 ||
            (isLeaf && entry.rowsMark == tree.nodes[index].rowsMark))
          continue;
        numBytesUsed_ -= entry.numBytes;
        entry = Entry();
      }
    }
  }

  std::size_t numBytesUsed() const { return numBytesUsed_; }

private:
  struct Entry {
    std::uint64_t rowsMark = 0;  // 0 where nothing is kept
    std::size_t numBytes = 0;
    Held held;
  };
  struct NodeEntries {
    Entry entries[2];
    std::size_t keptLast = 0;

    Entry& entryFor(std::uint64_t rowsMark) {
      std::size_t place = keptLast;
      for (const std::uint64_t wanted : {std::uint64_t{0}, rowsMark})
        for (std::size_t e = 0; e < 2; ++e)
          if (entries[e].rowsMark == wanted) place = e;
      keptLast = place;
      return entries[place];
    }
  };
  struct TreeEntries {
    const Tree* tree;
    std::vector<NodeEntries> nodes;  // by node index
  };

  /// The search starts at the tree last found and goes round, a chain asking
  /// about one tree many times and then about the next.
  std::vector<NodeEntries>& nodesOf(const Tree& tree) {
    for (std::size_t k = 0; k < trees_.size(); ++k) {
      if (trees_[lastFound_].tree == &tree) return trees_[lastFound_].nodes;
      if (++lastFound_ == trees_.size()) lastFound_ = 0;
    }
    trees_.push_back({&tree, {}});
    lastFound_ = trees_.size() - 1;
    return trees_.back().nodes;
  }

  std::vector<TreeEntries> trees_;
  std::size_t lastFound_ = 0;  // below the number of trees, where there are any
  std::size_t numBytesUsed_ = 0;
  std::size_t budget_ = 0;
};

}  // namespace bartcore

#endif  // BARTCORE_LEAF_CACHE_HPP
