#ifndef BARTCORE_TREE_HPP
#define BARTCORE_TREE_HPP

#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <span>
#include <vector>

#include <external/io.h>
#include <external/random.h>
#include <misc/stats.h>
#include <misc/linearAlgebra.h>

#include "data.hpp"
#include "paths.hpp"
#include "rowpass.hpp"
#include "rowtest.hpp"

namespace bartcore {

using std::int32_t;
using std::size_t;

constexpr int32_t invalidVariable = -1;
constexpr int32_t invalidNode = -1;
/// The variable of a flattened split that a warm start's caller could not
/// place on this store's columns: one on a column the store lacks, or an
/// ordered split with no single place among its levels. Only cutBackFlatTree
/// reads it, replacing every such split with a leaf; no build accepts it, and
/// no stored state can carry it.
constexpr int32_t unplacedVariable = -2;

// Multi-word mask helpers for pooled categorical rules, beside maskTestBit
// (rowtest.hpp): position b lives at bit b % 64 of word b / 64.
inline void maskSetBit(std::uint64_t* words, std::uint32_t bit) {
  words[bit >> 6] |= 1ull << (bit & 63u);
}
inline void maskClearBit(std::uint64_t* words, std::uint32_t bit) {
  words[bit >> 6] &= ~(1ull << (bit & 63u));
}
inline size_t maskPopcount(const std::uint64_t* words, size_t numWords) {
  size_t result = 0;
  for (size_t w = 0; w < numWords; ++w)
    result += static_cast<size_t>(std::popcount(words[w]));
  return result;
}
inline bool maskIsZero(const std::uint64_t* words, size_t numWords) {
  for (size_t w = 0; w < numWords; ++w)
    if (words[w] != 0) return false;
  return true;
}
inline bool maskEquals(const std::uint64_t* a, const std::uint64_t* b,
                       size_t numWords) {
  for (size_t w = 0; w < numWords; ++w)
    if (a[w] != b[w]) return false;
  return true;
}
inline bool maskIsSubsetOf(const std::uint64_t* a, const std::uint64_t* b,
                           size_t numWords) {
  for (size_t w = 0; w < numWords; ++w)
    if ((a[w] & ~b[w]) != 0) return false;
  return true;
}
/// out = a & ~b, the left-branch reachable set below a rule.
inline void maskAndNot(const std::uint64_t* a, const std::uint64_t* b,
                       std::uint64_t* out, size_t numWords) {
  for (size_t w = 0; w < numWords; ++w) out[w] = a[w] & ~b[w];
}

/// Per-forest interaction constraint: a cap on the number of DISTINCT split
/// variables along any
/// root-to-leaf path (maxOrder) and/or a symmetric forbidden co-occurrence
/// adjacency (variable pairs that may not share a path). Borrowed by the trees
/// of a single forest through Tree::setInteractionConstraint; a null pointer -
/// or an inactive constraint - leaves the availability path byte-for-byte
/// unchanged. The predicate collapses to one admissibility test p(j | A) over
/// the ancestor split-variable set A: max-order is |distinct(A u {j})| <= K,
/// co-occurrence is "no forbidden (j, a) for a in A".
struct InteractionConstraint {
  size_t numPredictors = 0;
  size_t maxOrder = 0;   // 0 leaves the order uncapped
  size_t numWords = 0;   // 64-bit words per p-bitset row: (numPredictors + 63) / 64
  // numPredictors rows of numWords words; bit a of row j is set iff the pair
  // (j, a) may not co-occur. Empty leaves co-occurrence unrestricted.
  std::vector<std::uint64_t> forbidden;

  /// Materialize from a max-order K and a flat list of forbidden pairs (2 *
  /// numPairs column indices, each pair symmetric). Borrowed inputs; the
  /// forbidden adjacency is copied here.
  void build(size_t numPredictors_, size_t maxOrder_,
             const size_t* forbiddenPairs, size_t numPairs) {
    numPredictors = numPredictors_;
    maxOrder = maxOrder_;
    numWords = (numPredictors + 63) / 64;
    forbidden.clear();
    if (numPairs > 0) {
      forbidden.assign(numPredictors * numWords, 0);
      for (size_t k = 0; k < numPairs; ++k) {
        std::uint32_t a = static_cast<std::uint32_t>(forbiddenPairs[2 * k]);
        std::uint32_t b = static_cast<std::uint32_t>(forbiddenPairs[2 * k + 1]);
        maskSetBit(forbidden.data() + a * numWords, b);
        maskSetBit(forbidden.data() + b * numWords, a);
      }
    }
  }

  bool hasOrderCap() const {
    return maxOrder > 0 && maxOrder < numPredictors;
  }
  bool hasForbidden() const { return !forbidden.empty(); }
  bool active() const { return hasOrderCap() || hasForbidden(); }
  const std::uint64_t* forbiddenRow(size_t j) const {
    return forbidden.data() + j * numWords;
  }
};

/// A split rule: ordinal columns split by cut-point threshold (code >
/// splitIndex goes right), categorical columns by category subset (bit c of
/// categoryDirections set sends category c right); which is live is
/// determined by the column type of variableIndex. Both kinds share one
/// wide word - a categorical rule's full mask, an ordinal rule's split
/// index in the low half - so bit 63 (naCategory's position) holds the
/// missing direction for either kind: part of the mask arithmetic for
/// categorical rules, read explicitly for ordinal ones. Accessors keep the
/// packing endianness-independent, and equals() comparing the word makes
/// the missing direction part of rule identity.
struct Rule {
  int32_t variableIndex = invalidVariable;
  std::uint64_t bits = 0;

  static constexpr std::uint64_t missingDirectionBit = 1ull << naCategory;

  int32_t splitIndex() const {
    return static_cast<int32_t>(static_cast<std::uint32_t>(bits));
  }
  void setSplitIndex(int32_t index) {
    bits = (bits & missingDirectionBit) | static_cast<std::uint32_t>(index);
  }
  bool missingGoesRight() const { return (bits & missingDirectionBit) != 0; }
  void setMissingGoesRight(bool goesRight) {
    bits = goesRight ? (bits | missingDirectionBit)
                     : (bits & ~missingDirectionBit);
  }
  std::uint64_t categoryDirections() const { return bits; }
  void setCategoryDirections(std::uint64_t directions) { bits = directions; }

  // pooled categorical rules (a column of more than 63 categories) store an
  // offset into their tree's mask pool in place of the mask itself; the
  // word-based accessors and the missing bit are meaningless for them
  size_t maskOffset() const { return static_cast<size_t>(bits); }
  void setMaskOffset(size_t offset) {
    bits = static_cast<std::uint64_t>(offset);
  }

  bool categoryGoesRight(xint_t code) const {
    return ((bits >> code) & 1u) != 0;
  }
  bool sendsRight(const ColumnStore& data, xint_t code) const {
    if (data.splitsBySubset(static_cast<size_t>(variableIndex)))
      return categoryGoesRight(code);
    if (code == naCode) return missingGoesRight();
    return static_cast<int32_t>(code) > splitIndex();
  }

  bool equals(const Rule& other) const {
    return variableIndex == other.variableIndex && bits == other.bits;
  }
};

/// The split kind a FlatNode's payload carries; kept in flags so the replay
/// family routes raw predictors without the store that typed the columns. It
/// is the MECHANIC axis, so a column kind that splits by threshold tags
/// ordinal whatever its semantics; expectedFlatKind below derives it.
enum class FlatKind : std::uint8_t {
  leaf = 0,            // payload: the leaf parameter (an intercept)
  ordinal,             // payload: the cut point, as the double it was
  categoricalInline,   // payload: the direction mask, category bits only
  categoricalPooled    // payload: a word offset into the mask side channel
};

/// One node of a flattened tree, in pre-order (parent, left subtree, right
/// subtree). Internal nodes carry their split in a tagged payload - an
/// ordinal cut point or a categorical direction mask - so a flattened tree
/// replays against raw predictors without the store that quantized them;
/// leaves carry their parameter. The same format serves saved-tree storage,
/// external reporting, and state serialization: a cut value maps back to its
/// index exactly, a column's cut points being distinct and stored as the
/// doubles they were computed as. An inline mask (up to 63 categories) rides
/// in the payload word directly, category bits only; a pooled column's wider
/// mask keeps numMaskWords words at maskOffset in a per-tree side channel,
/// pre-order sequential. The missing direction lives in flags for either
/// kind.
struct FlatNode {
  int32_t variable = invalidVariable;  // invalidVariable for a leaf
  std::uint32_t numMaskWords = 0;      // categoricalPooled: words at maskOffset
  union {
    double value = 0.0;        // leaf parameter or ordinal cut point
    std::uint64_t mask;        // categoricalInline direction bits
    std::uint64_t maskOffset;  // categoricalPooled: word offset in the channel
  };
  std::uint8_t flags = 0;      // bit 0 missing-right; bits 1-2 hold FlatKind
};

constexpr std::uint8_t flatMissingGoesRight = 0x1u;
constexpr std::uint8_t flatKindMask = 0x6u;  // bits 1-2
constexpr std::uint8_t flatKindShift = 1u;

inline FlatKind flatKindOf(const FlatNode& node) {
  return static_cast<FlatKind>((node.flags & flatKindMask) >> flatKindShift);
}
inline void setFlatKind(FlatNode& node, FlatKind kind) {
  node.flags = static_cast<std::uint8_t>(
    (node.flags & ~flatKindMask) |
    (static_cast<std::uint8_t>(kind) << flatKindShift));
}

/// The tag an internal node splitting on \p variable must carry. The tag is
/// what lets the replay family route without a store, so it is written here
/// and checked against here rather than re-derived per ladder: one definition
/// for the flatten, the rebuild and the well-formedness check, each of which
/// then holds only its own payload arm.
inline FlatKind expectedFlatKind(const ColumnStore& data, size_t variable) {
  if (!data.splitsBySubset(variable)) return FlatKind::ordinal;
  return data.columnIsPooled(variable) ? FlatKind::categoricalPooled
                                       : FlatKind::categoricalInline;
}

/// Flat-arena node. Children are allocated as adjacent pairs, so
/// rightChild == leftChild + 1 always. Observation indices live in the tree's
/// external buffer; a node's subtree owns exactly [begin, end). A leaf's
/// ascend, so that its sums and its draws are functions of which they are.
struct Node {
  int32_t parent = invalidNode;
  int32_t leftChild = invalidNode;
  Rule rule;
  size_t begin = 0, end = 0;
  // Constant-leaf sufficient statistic (sum w, sum wz), each what sumRows()
  // gives for the leaf's rows; sumWeights is the effective count (n
  // unweighted). Raw sum wz^2 cancels in every MH ratio.
  double sumWeights = 0.0;
  double sumWeightedResponse = 0.0;

  bool isBottom() const { return leftChild == invalidNode; }
  size_t numObservations() const { return end - begin; }
  void setSums(const RowSums& sums) {
    sumWeights = sums.weight;
    sumWeightedResponse = sums.response;
  }
};

constexpr size_t minMaskPoolCompactionSize = 256;

/// How a collapse merges the leaf parameters of the subtree it replaces.
/// A policy maps a parameter into the space the weighted mean is taken in and
/// back; the merge itself (weights, the no-weight fallback) is common.
///
/// ArithmeticMerge is the additive rule every mean forest uses and the default
/// argument everywhere, so both merge sites compile to the code they carried
/// before the policy existed - a codegen or bitwise difference on a
/// homoscedastic path is a defect, not a tolerance.
struct ArithmeticMerge {
  static double toMergeSpace(double param) { return param; }
  static double fromMergeSpace(double merged) { return merged; }
};

/// The multiplicative analog, for the variance forest's scale leaves:
/// exp(sum_b w_b log h_b / sum_b w_b). Merging positive factors arithmetically
/// would average over GM-natural quantities and bias the merged s^2 high;
/// exp of a finite mean of logs is positive by construction, which is what
/// keeps stateIsValid's strict positivity and formMeanWeights' division safe
/// structurally. Every h_b a live tree holds is a drawn scale, hence positive.
struct GeometricMerge {
  static double toMergeSpace(double param) { return std::log(param); }
  static double fromMergeSpace(double merged) { return std::exp(merged); }
};

/// The merge every collapse shares: \p numLeaves leaves, leaf l weighing
/// weightOf(l) and holding paramOf(l, j) at coordinate j < \p paramStride,
/// merged per coordinate as the weighted mean in Merge's space, or the plain
/// mean where no weight reaches them. Written to \p merged, paramStride
/// doubles. weightOf is called once a leaf, in order.
template <typename Merge, typename WeightOf, typename ParamOf>
void mergeLeafParameters(size_t numLeaves, WeightOf&& weightOf,
                         ParamOf&& paramOf, size_t paramStride,
                         double* merged) {
  double weightTotal = 0.0;
  std::vector<double> paramTotals(paramStride, 0.0);
  std::vector<double> paramSums(paramStride, 0.0);
  for (size_t l = 0; l < numLeaves; ++l) {
    double weight = weightOf(l);
    weightTotal += weight;
    for (size_t j = 0; j < paramStride; ++j) {
      double param = Merge::toMergeSpace(paramOf(l, j));
      paramTotals[j] += weight * param;
      paramSums[j] += param;
    }
  }
  for (size_t j = 0; j < paramStride; ++j)
    merged[j] = Merge::fromMergeSpace(
      weightTotal > 0.0
        ? paramTotals[j] / weightTotal
        : paramSums[j] / static_cast<double>(numLeaves));
}

class Tree {
public:
  std::vector<Node> nodes;
  index_t* indices = nullptr;  // external buffer, length numObservations
  // Pooled categorical masks: rules on columns of more than 63 categories
  // store offsets into this pool. Entries are immutable once a rule
  // references them, so rule copies (snapshots, node restores) alias
  // freely; moves truncate to a mark on rejection and the chain compacts
  // between moves.
  std::vector<std::uint64_t> maskPool;

  /// Makes the tree a single leaf of \p numObservations rows, whose numbers it
  /// keeps in \p indexBuffer. \p scratch has room for as many and, like the
  /// buffer, must outlive the tree's use of it.
  void initialize(index_t* indexBuffer, size_t numObservations,
                  RowScratch& scratch) {
    assert(scratch.numRows() >= numObservations);
    indices = indexBuffer;
    rowScratch_ = &scratch;
    nodes.clear();
    freePairs.clear();
    maskPool.clear();
    maskPoolHighWater_ = minMaskPoolCompactionSize;
    Node root;
    root.begin = 0;
    root.end = numObservations;
    nodes.push_back(root);
    for (size_t i = 0; i < numObservations; ++i)
      indices[i] = static_cast<index_t>(i);
  }

  size_t maskPoolMark() const { return maskPool.size(); }
  void truncateMaskPool(size_t mark) { maskPool.resize(mark); }
  size_t allocateMask(size_t numWords) {
    size_t offset = maskPool.size();
    maskPool.resize(offset + numWords, 0);
    return offset;
  }
  const std::uint64_t* maskWordsFor(const Rule& rule) const {
    return maskPool.data() + rule.maskOffset();
  }
  std::uint64_t* mutableMaskWordsFor(size_t offset) {
    return maskPool.data() + offset;
  }

  /// Copy live pooled masks into a fresh pool once garbage from accepted
  /// changes and deaths accumulates past the high-water mark. Safe whenever
  /// no rule copies are held outside the tree (between moves); involves no
  /// generator, so draws are unaffected.
  void compactMaskPoolIfNeeded(const ColumnStore& data) {
    if (maskPool.size() <= maskPoolHighWater_) return;
    compactScratch_.clear();
    // sized before any rule is pointed into it: a reallocation part way
    // would throw with some rules already pointing into a pool never swapped
    // in
    compactScratch_.reserve(liveMaskWordsBelow(0, data));
    compactMaskPoolBelow(0, data, compactScratch_);
    maskPool.swap(compactScratch_);
    maskPoolHighWater_ = 4 * maskPool.size() > minMaskPoolCompactionSize
      ? 4 * maskPool.size() : minMaskPoolCompactionSize;
  }

  /// Rule dispatch for pooled columns; equality compares pool words (two
  /// offsets can hold equal masks).
  bool ruleSendsRight(const ColumnStore& data, const Rule& rule,
                      xint_t code) const {
    if (data.columnIsPooled(static_cast<size_t>(rule.variableIndex)))
      return maskTestBit(maskWordsFor(rule), code);
    return rule.sendsRight(data, code);
  }
  bool ruleMissingGoesRight(const ColumnStore& data, const Rule& rule) const {
    size_t j = static_cast<size_t>(rule.variableIndex);
    if (data.columnIsPooled(j))
      return maskTestBit(maskWordsFor(rule), data.categoryCounts[j]);
    return rule.missingGoesRight();
  }
  bool rulesAreEqual(const ColumnStore& data, const Rule& a,
                     const Rule& b) const {
    if (a.variableIndex != b.variableIndex) return false;
    if (a.variableIndex != invalidVariable &&
        data.columnIsPooled(static_cast<size_t>(a.variableIndex)))
      return maskEquals(
        maskWordsFor(a), maskWordsFor(b),
        maskWordsForCount(
          data.categoryCounts[static_cast<size_t>(a.variableIndex)]));
    return a.bits == b.bits;
  }

  Node& at(int32_t i) { return nodes[static_cast<size_t>(i)]; }
  const Node& at(int32_t i) const { return nodes[static_cast<size_t>(i)]; }

  /// Whether leaf i is empty: no row reaches it. The one definition every path
  /// that decides whether a branch is legal reads - the moves' branch score,
  /// the cut scans, the prior initializers and bottomNodesAreOccupied. It
  /// counts MEMBERS, whatever weight they carry: a row of zero weight, or one
  /// an active-row mask switches off, is in the design and occupies its leaf,
  /// so the set of legal trees is a function of the predictors alone and does
  /// not move when the weights or the mask do. A leaf of only such rows is
  /// legal; no likelihood term reaches it, so it scores 0 and its parameter
  /// is a draw from the prior.
  bool leafIsEmpty(int32_t i) const { return at(i).numObservations() == 0; }
  bool hasSingleNode() const { return at(0).isBottom(); }

  bool childrenAreBottom(int32_t i) const {
    const Node& node(at(i));
    return !node.isBottom() && at(node.leftChild).isBottom() &&
           at(node.leftChild + 1).isBottom();
  }

  size_t depthOf(int32_t i) const {
    size_t result = 0;
    while (at(i).parent != invalidNode) {
      ++result;
      i = at(i).parent;
    }
    return result;
  }

  // Node collectors walk left-first.
  void fillBottom(int32_t i, std::vector<int32_t>& out) const {
    if (at(i).isBottom()) { out.push_back(i); return; }
    fillBottom(at(i).leftChild, out);
    fillBottom(at(i).leftChild + 1, out);
  }
  void fillNotBottom(int32_t i, std::vector<int32_t>& out) const {
    if (at(i).isBottom()) return;
    out.push_back(i);
    fillNotBottom(at(i).leftChild, out);
    fillNotBottom(at(i).leftChild + 1, out);
  }
  void fillNoGrand(int32_t i, std::vector<int32_t>& out) const {
    if (at(i).isBottom()) return;
    if (childrenAreBottom(i)) { out.push_back(i); return; }
    fillNoGrand(at(i).leftChild, out);
    fillNoGrand(at(i).leftChild + 1, out);
  }
  // Swappable: internal node with at least one internal child.
  void fillSwappable(int32_t i, std::vector<int32_t>& out) const {
    if (at(i).isBottom() || childrenAreBottom(i)) return;
    out.push_back(i);
    fillSwappable(at(i).leftChild, out);
    fillSwappable(at(i).leftChild + 1, out);
  }
  void fillSubtree(int32_t i, std::vector<int32_t>& out) const {
    out.push_back(i);
    if (at(i).isBottom()) return;
    fillSubtree(at(i).leftChild, out);
    fillSubtree(at(i).leftChild + 1, out);
  }

  /// Ancestor-constrained cut interval for an ordinal variable at a node;
  /// the split nearest the node on each side wins.
  void splitInterval(const ColumnStore& data, int32_t nodeIndex,
                     int32_t variableIndex, int32_t* left, int32_t* right) const {
    *left = 0;
    *right = static_cast<int32_t>(data.numCuts[static_cast<size_t>(variableIndex)]) - 1;
    bool leftFound = false, rightFound = false;

    int32_t current = nodeIndex;
    while (at(current).parent != invalidNode && !(leftFound && rightFound)) {
      bool isRightChild = current == at(at(current).parent).leftChild + 1;
      current = at(current).parent;
      if (at(current).rule.variableIndex == variableIndex) {
        if (isRightChild && !leftFound) {
          leftFound = true;
          *left = at(current).rule.splitIndex() + 1;
        }
        if (!isRightChild && !rightFound) {
          rightFound = true;
          *right = at(current).rule.splitIndex() - 1;
        }
      }
    }
  }

  /// The categories of a categorical variable that can reach a node, as a
  /// bitmask: every ancestor rule on the variable filters by the side the
  /// path descends.
  std::uint64_t reachableCategories(const ColumnStore& data, int32_t nodeIndex,
                                    int32_t variableIndex) const {
    std::uint32_t numCategories =
      data.categoryCounts[static_cast<size_t>(variableIndex)];
    std::uint64_t mask = numCategories >= 64
      ? ~0ull
      : (1ull << numCategories) - 1ull;
    // a missing value is one more category the ancestor rules filter
    if (data.hasMissing[static_cast<size_t>(variableIndex)])
      mask |= Rule::missingDirectionBit;

    int32_t current = nodeIndex;
    while (at(current).parent != invalidNode) {
      bool isRightChild = current == at(at(current).parent).leftChild + 1;
      current = at(current).parent;
      if (at(current).rule.variableIndex == variableIndex) {
        mask &= isRightChild ? at(current).rule.categoryDirections()
                             : ~at(current).rule.categoryDirections();
      }
    }
    return mask;
  }

  /// The pooled-column analog of reachableCategories, writing
  /// maskWordsForCount(K) words into out: ones over the K category bits,
  /// the missing position K when the column can route one, then each
  /// ancestor rule's filter by the side the path descends.
  void reachableCategoriesWide(const ColumnStore& data, int32_t nodeIndex,
                               int32_t variableIndex,
                               std::uint64_t* out) const {
    size_t j = static_cast<size_t>(variableIndex);
    std::uint32_t numCategories = data.categoryCounts[j];
    size_t numWords = maskWordsForCount(numCategories);
    for (size_t w = 0; w < numWords; ++w) out[w] = ~0ull;
    for (std::uint32_t bit = numCategories;
         bit < static_cast<std::uint32_t>(64 * numWords); ++bit)
      out[bit >> 6] &= ~(1ull << (bit & 63u));
    if (data.hasMissing[j]) maskSetBit(out, numCategories);

    int32_t current = nodeIndex;
    while (at(current).parent != invalidNode) {
      bool isRightChild = current == at(at(current).parent).leftChild + 1;
      current = at(current).parent;
      if (at(current).rule.variableIndex == variableIndex) {
        const std::uint64_t* directions = maskWordsFor(at(current).rule);
        if (isRightChild) {
          for (size_t w = 0; w < numWords; ++w) out[w] &= directions[w];
        } else {
          for (size_t w = 0; w < numWords; ++w) out[w] &= ~directions[w];
        }
      }
    }
  }

  /// Fill `scratch` with variableIndex's reachable-category words at nodeIndex
  /// and return the word count. Pooled columns only; scratch is the caller's,
  /// so a query on a const tree writes no shared state.
  size_t reachableCategoryWords(const ColumnStore& data, int32_t nodeIndex,
                                int32_t variableIndex,
                                std::vector<std::uint64_t>& scratch) const {
    size_t numWords = maskWordsForCount(
      data.categoryCounts[static_cast<size_t>(variableIndex)]);
    scratch.resize(numWords);
    reachableCategoriesWide(data, nodeIndex, variableIndex, scratch.data());
    return numWords;
  }

  /// How many of variableIndex's categories reach nodeIndex, over either
  /// storage tier. `cachedInline` is an inline column's already-walked mask,
  /// for a caller holding one from collectAvailableVariables, or null to walk
  /// it here; a pooled column ignores it and fills `scratch` instead.
  size_t reachableCategoryCount(const ColumnStore& data, int32_t nodeIndex,
                                int32_t variableIndex,
                                std::vector<std::uint64_t>& scratch,
                                const std::uint64_t* cachedInline) const {
    if (data.columnIsPooled(static_cast<size_t>(variableIndex))) {
      size_t numWords =
        reachableCategoryWords(data, nodeIndex, variableIndex, scratch);
      return maskPopcount(scratch.data(), numWords);
    }
    return static_cast<size_t>(std::popcount(
      cachedInline != nullptr
        ? *cachedInline
        : reachableCategories(data, nodeIndex, variableIndex)));
  }

  /// The same set handed to the tier's action rather than counted:
  /// pooled(words, numWords) for a column with more than 63 categories,
  /// narrow(mask) for one the mask fits inline. Both must return the same
  /// type. Nothing here marks or truncates the mask pool - an action that
  /// allocates from it owns the rollback.
  template <typename Pooled, typename Narrow>
  auto withReachableMask(const ColumnStore& data, int32_t nodeIndex,
                         int32_t variableIndex,
                         std::vector<std::uint64_t>& scratch,
                         const std::uint64_t* cachedInline, Pooled pooled,
                         Narrow narrow) const {
    if (data.columnIsPooled(static_cast<size_t>(variableIndex))) {
      size_t numWords =
        reachableCategoryWords(data, nodeIndex, variableIndex, scratch);
      return pooled(scratch.data(), numWords);
    }
    return narrow(cachedInline != nullptr
                    ? *cachedInline
                    : reachableCategories(data, nodeIndex, variableIndex));
  }

  /// Install a per-forest split-variable restriction: a borrowed 0/1 byte per
  /// predictor (1 = splittable), or null to lift it. The availability queries
  /// short-circuit on the null before touching it, so an unrestricted tree
  /// runs the default path unchanged.
  void setColumnMask(const std::uint8_t* columnMask) { columnMask_ = columnMask; }

  /// Install a per-forest interaction constraint (or null to lift it). Only an
  /// ACTIVE constraint is retained, so an inactive one leaves the availability
  /// path byte-for-byte unchanged; the queries short-circuit on the null.
  void setInteractionConstraint(const InteractionConstraint* interaction) {
    interaction_ =
      (interaction != nullptr && interaction->active()) ? interaction : nullptr;
  }
  bool hasInteractionConstraint() const { return interaction_ != nullptr; }
  /// Whether this tree's restrictions are \p other's and leave a column's
  /// availability at a node to the rules on that column: one column mask or
  /// none, and no interaction constraint on either.
  bool sharesColumns(const Tree& other) const {
    return columnMask_ == other.columnMask_ && interaction_ == nullptr &&
           other.interaction_ == nullptr;
  }

  /// Whole-subtree, all-variables interaction feasibility: walk the subtree
  /// rooted at subtreeRoot carrying the running distinct-ancestor bitset
  /// (seeded from subtreeRoot's own ancestors) and reject if ANY node's split
  /// variable violates the order cap or a forbidden co-occurrence. Unlike the
  /// per-variable categoricalSubtreeIsValid / ordinalRuleIsValid, this couples
  /// DIFFERENT variables: a swap that re-checked only the swapped pair could
  /// miss a sibling-path violation, so every node must be tested. Trivially
  /// true when the constraint is inactive, so the change/swap moves may call
  /// it unconditionally.
  bool interactionSubtreeIsValid(int32_t subtreeRoot) const {
    if (interaction_ == nullptr) return true;
    interactionWalkScratch_.resize(interaction_->numWords);
    collectAncestorVariables(subtreeRoot, interactionWalkScratch_.data());
    return interactionSubtreeWalk(subtreeRoot, interactionWalkScratch_.data());
  }

  /// Whole-subtree column-mask feasibility: reject if ANY decision node in the
  /// subtree rooted at subtreeRoot splits on a variable this tree's column mask
  /// forbids. Unlike interactionSubtreeIsValid the test is per-node independent
  /// - no ancestor set, no order - so a flat scan of the decision nodes decides
  /// it. Trivially true for an unrestricted tree (columnMask_ null short-circuit),
  /// so the default availability path is byte-for-byte unchanged and a warm start
  /// may call it unconditionally.
  bool columnMaskSubtreeIsValid(int32_t subtreeRoot) const {
    if (columnMask_ == nullptr) return true;
    return columnMaskSubtreeWalk(subtreeRoot);
  }

  bool variableAvailable(const ColumnStore& data, int32_t nodeIndex,
                         int32_t variableIndex) const {
    if (!columnAllowed(static_cast<size_t>(variableIndex))) return false;
    bool cutAvailable;
    if (data.splitsBySubset(static_cast<size_t>(variableIndex))) {
      cutAvailable = reachableCategoryCount(data, nodeIndex, variableIndex,
                                            reachableScratch_, nullptr) >= 2;
    } else {
      int32_t left, right;
      splitInterval(data, nodeIndex, variableIndex, &left, &right);
      cutAvailable = right >= left;
    }
    if (!cutAvailable) return false;
    if (interaction_ != nullptr &&
        !interactionVariableAvailable(nodeIndex,
                                      static_cast<size_t>(variableIndex)))
      return false;
    return true;
  }

  /// Whether at least one predictor can still split at nodeIndex. Early-exits
  /// at the first available variable, so callers that only need the boolean
  /// skip the full O(p * depth) count.
  bool hasAnyAvailableVariable(const ColumnStore& data, int32_t nodeIndex) const {
    for (size_t j = 0; j < data.numPredictors; ++j)
      if (variableAvailable(data, nodeIndex, static_cast<int32_t>(j)))
        return true;
    return false;
  }

  /// Per-variable availability at nodeIndex in a SINGLE ancestor walk
  /// (O(p + depth)) rather than one walk per predictor (O(p * depth)). Ordinal
  /// variables narrow their [left, right] cut interval and inline categoricals
  /// their reachable mask along the one walk; pooled categoricals (rare, more
  /// than 63 levels) fall back to a direct variableAvailable check. Writes a
  /// 0/1 byte per predictor into `available` and returns the number available.
  /// The bounds are nested along a root path, so the extremum over every
  /// ancestor rule equals the nearest-wins bound of splitInterval /
  /// reachableCategories: availability is bitwise identical to p separate walks.
  size_t collectAvailableVariables(const ColumnStore& data, int32_t nodeIndex,
                                   std::uint8_t* available) const {
    const size_t p = data.numPredictors;
    availLeftScratch_.resize(p);
    availRightScratch_.resize(p);
    availMaskScratch_.resize(p);
    // interaction constraint: accumulate the distinct ancestor split-variable
    // set along the SAME walk, adding only O(p) rather than a separate pass.
    // Guarded so the unconstrained path never touches the scratch.
    const size_t interactionWords =
      interaction_ != nullptr ? interaction_->numWords : 0;
    if (interaction_ != nullptr) {
      availAncestorScratch_.resize(interactionWords);
      for (size_t w = 0; w < interactionWords; ++w) availAncestorScratch_[w] = 0;
    }
    for (size_t j = 0; j < p; ++j) {
      if (data.splitsBySubset(j)) {
        if (data.columnIsPooled(j)) continue;  // resolved after the walk
        std::uint32_t numCategories = data.categoryCounts[j];
        availMaskScratch_[j] =
          numCategories >= 64 ? ~0ull : (1ull << numCategories) - 1ull;
        if (data.hasMissing[j])
          availMaskScratch_[j] |= Rule::missingDirectionBit;
      } else {
        availLeftScratch_[j] = 0;
        availRightScratch_[j] = static_cast<int32_t>(data.numCuts[j]) - 1;
      }
    }

    int32_t current = nodeIndex;
    while (at(current).parent != invalidNode) {
      bool isRightChild = current == at(at(current).parent).leftChild + 1;
      current = at(current).parent;
      size_t j = static_cast<size_t>(at(current).rule.variableIndex);
      if (interaction_ != nullptr)
        maskSetBit(availAncestorScratch_.data(), static_cast<std::uint32_t>(j));
      if (data.splitsBySubset(j)) {
        if (data.columnIsPooled(j)) continue;
        availMaskScratch_[j] &= isRightChild
          ? at(current).rule.categoryDirections()
          : ~at(current).rule.categoryDirections();
      } else {
        int32_t split = at(current).rule.splitIndex();
        if (isRightChild) {
          if (split + 1 > availLeftScratch_[j]) availLeftScratch_[j] = split + 1;
        } else {
          if (split - 1 < availRightScratch_[j]) availRightScratch_[j] = split - 1;
        }
      }
    }

    const size_t order = interaction_ != nullptr
      ? maskPopcount(availAncestorScratch_.data(), interactionWords) : 0;
    size_t count = 0;
    for (size_t j = 0; j < p; ++j) {
      bool avail;
      if (data.splitsBySubset(j))
        avail = data.columnIsPooled(j)
          ? variableAvailable(data, nodeIndex, static_cast<int32_t>(j))
          : std::popcount(availMaskScratch_[j]) >= 2;
      else
        avail = availRightScratch_[j] >= availLeftScratch_[j];
      if (!columnAllowed(j)) avail = false;  // no-op when unrestricted
      // interaction: drop a variable the ancestor set forbids by order or
      // co-occurrence (idempotent for the pooled fallback above)
      if (avail && interaction_ != nullptr)
        avail = interactionAllows(j, availAncestorScratch_.data(), order);
      available[j] = avail ? 1 : 0;
      count += avail ? 1 : 0;
    }
    return count;
  }

  /// The columns of \p open that cannot split at nodeIndex, open being those,
  /// ascending, that can at the root of a tree without interaction constraint:
  /// writes their places in open to \p places, ascending, and returns how many.
  /// Only a rule on the column itself can use it up, so the node's ancestors
  /// are all there is to ask, in O(depth^2) whatever the number of columns.
  /// More than \p capacity ancestors are not walked: returns capacity + 1.
  size_t usedUpColumns(const ColumnStore& data, int32_t nodeIndex,
                       const std::vector<int32_t>& open, size_t* places,
                       size_t capacity) const {
    if (depthOf(nodeIndex) > capacity) return capacity + 1;
    size_t count = 0;
    for (int32_t i = at(nodeIndex).parent; i != invalidNode; i = at(i).parent) {
      const int32_t j = at(i).rule.variableIndex;
      const auto found = std::lower_bound(open.begin(), open.end(), j);
      if (found == open.end() || *found != j) continue;
      const size_t place = static_cast<size_t>(found - open.begin());
      size_t* const end = places + count;
      size_t* const slot = std::lower_bound(places, end, place);
      if ((slot != end && *slot == place) ||
          variableAvailable(data, nodeIndex, j))
        continue;
      std::copy_backward(slot, end, end + 1);
      *slot = place;
      ++count;
    }
    return count;
  }

  /// The reachable category masks collectAvailableVariables narrowed on its
  /// single walk, indexed by predictor. Valid for INLINE categorical columns
  /// only (the walk skips pooled ones, which need reachableCategoriesWide) and
  /// only until the next availability query on this tree, so a caller that
  /// already collected availability at a node reads R here instead of paying a
  /// second O(p * depth) walk for it.
  const std::uint64_t* inlineReachableMasks() const {
    return availMaskScratch_.data();
  }

  /// Leaf sufficient statistic (sum w, sum wz) in one pass, summed in double
  /// whatever the residual is held in. The root reads its rows in place, every
  /// other node through its span of indices.
  template <typename ResidT>
  void computeLeafStats(int32_t nodeIndex, const ResidT* y,
                        const double* weights) {
    Node& node(at(nodeIndex));
    node.setSums(withRowWeights(weights, [&](auto rowWeights) {
      return sumRows(y, leafRows(node), node.numObservations(), rowWeights);
    }));
  }

  /// Whether every leaf's sums are its rows', to the bit. For an assertion.
  template <typename ResidT, LeafSum kind>
  bool leafSumsMatchRows(const ResidT* y, RowWeights<kind> weights) const {
    const auto fresh = [&]() {
      if constexpr (kind == LeafSum::response) return weights;
      else return RowWeights<LeafSum::weightAndResponse>{weights.values};
    }();
    std::vector<int32_t> leaves;
    fillBottom(0, leaves);
    return std::all_of(leaves.begin(), leaves.end(), [&](int32_t i) {
      const Node& node(at(i));
      const RowSums own =
        sumRows(y, leafRows(node), node.numObservations(), fresh);
      return sameSum(node.sumWeights, own.weight) &&
             sameSum(node.sumWeightedResponse, own.response);
    });
  }

  /// Takes a leaf's sum w from its rows, to the bit what computeLeafStats()
  /// gives for a response held in ResidT, whose sums the weights are added
  /// over.
  template <typename ResidT>
  void sumLeafWeights(int32_t nodeIndex, const double* weights) {
    Node& node(at(nodeIndex));
    node.sumWeights =
      sumRows<sumsPerNode<ResidT>>(weights, leafRows(node),
                                   node.numObservations(),
                                   RowWeights<LeafSum::response>{})
        .response;
  }

  template <typename ResidT>
  void setNodeAverages(const ResidT* y, const double* weights) {
    bottomScratch.clear();
    fillBottom(0, bottomScratch);
    for (int32_t i : bottomScratch) computeLeafStats(i, y, weights);
  }

  /// Returns use(goesRight), goesRight being the row test (rowtest.hpp) that
  /// says of a row of \p block, the training or the test rows of \p data,
  /// whether \p rule sends it right. The one place a rule's kind is looked up
  /// for a loop over rows, withColumnCodes() being the one for its column's
  /// storage. The test reads the store and this tree's masks, so it is good only
  /// while both stand.
  ///
  /// A column no training row has been missing in takes the shorter test over
  /// the training rows. A test row can be missing there all the same, so the
  /// test rows always take the one that sends it where the rule says.
  template <typename Use>
  decltype(auto) withRowTest(const ColumnStore& data, const CodeBlock& block,
                             const Rule& rule, Use&& use) const {
    const size_t variable = static_cast<size_t>(rule.variableIndex);
    return withColumnCodes(block, variable, [&](auto codes) -> decltype(auto) {
      using Codes = decltype(codes);
      if (data.columnIsPooled(variable))
        return withListedTest(
          InPooledCategories<Codes>{codes, maskWordsFor(rule)}, use);
      if (data.splitsBySubset(variable))
        return withListedTest(
          InCategories<Codes>{codes, rule.categoryDirections()}, use);
      const xint_t cut = static_cast<xint_t>(rule.splitIndex());
      const bool mayBeMissing =
        &block != &data.train || data.hasMissing[variable] != 0;
      if (mayBeMissing && !rule.missingGoesRight())
        return withListedTest(AboveCutMissingLeft<Codes>{codes, cut}, use);
      return withListedTest(AboveCut<Codes>{codes, cut}, use);
    });
  }

  // The sums over a leaf's rows in src/misc take the index buffer as
  // misc_index_t: another width would misread it without a word.
  static_assert(sizeof(index_t) == sizeof(misc_index_t));

  /// Puts the rows under a node in ascending order, which they are not in
  /// where they were in two leaves or more: each leaf's ascend, one leaf after
  /// another. Leaves beneath it no longer hold their own rows after.
  void sortRows(int32_t nodeIndex) {
    const Node& node(at(nodeIndex));
    index_t* const rows = indices + node.begin;
    if (node.parent == invalidNode)
      std::iota(rows, rows + node.numObservations(), index_t{0});
    else
      rowScratch_->sort(rows, node.numObservations(), rows);
  }

  /// The rows under a node in ascending order: its own list where that
  /// ascends, as a leaf's does, and otherwise a copy, which stands until a tree
  /// that borrows the same RowScratch next moves or sorts rows.
  const index_t* rowsInOrder(int32_t nodeIndex) const {
    const Node& node(at(nodeIndex));
    const index_t* const rows = indices + node.begin;
    if (std::is_sorted(rows, rows + node.numObservations())) return rows;
    rowScratch_->sort(rows, node.numObservations(), rowScratch_->spare());
    return rowScratch_->spare();
  }

  /// Partition a node's observations between its children by its rule. Each
  /// child's ascend after. The node's own must ascend, but for the root's, which
  /// are all there are and are not read.
  void partitionChildren(const ColumnStore& data, int32_t nodeIndex) {
    const Node& node(at(nodeIndex));
    index_t* const rows = indices + node.begin;
    index_t* const spare = rowScratch_->spare();
    const size_t numRows = node.numObservations();
    const bool isRoot = node.parent == invalidNode;
    assert(isRoot || std::is_sorted(rows, rows + numRows));
    setChildSpans(
      node, withRowTest(data, data.train, node.rule, [&](auto goesRight) {
        return isRoot ? partitionAllRows(rows, numRows, goesRight, spare)
                      : partitionRows(rows, numRows, goesRight, spare);
      }));
  }

  /// Structure-only re-route of a subtree's observations, in whatever order
  /// they lie, for predictor mutation; leaf stats are left stale and refreshed
  /// by the next run().
  void repartitionSubtree(const ColumnStore& data, int32_t nodeIndex) {
    readyRows(nodeIndex);
    repartitionBelow(data, nodeIndex);
  }

  /// Gives the children of a node, both leaves, the counts and the sums its
  /// rule, a new one, sends them, and moves no row: a leaf scored from those
  /// alone is judged before its rows are its own. repartitionSubtree moves them
  /// where the rule is kept.
  template <typename ResidT>
  void refreshChildrenInPlace(const ColumnStore& data, int32_t nodeIndex,
                              const ResidT* y, const double* weights) {
    sumChildren(data, nodeIndex,
                at(nodeIndex).parent == invalidNode ? nullptr
                                                    : rowsInOrder(nodeIndex),
                y, weights);
  }

  /// Whether no bottom node is empty (leafIsEmpty): the set of trees the moves
  /// admit, the validity criterion after a predictor change and the test a
  /// state install merges on.
  bool bottomNodesAreOccupied() const {
    return bottomNodesAreOccupiedBelow(0);
  }

  /// Repartition a subtree after its rule changed, recomputing leaf stats.
  template <typename ResidT>
  void refreshSubtree(const ColumnStore& data, int32_t nodeIndex, const ResidT* y,
                      const double* weights) {
    BARTCORE_COUNT_PATH(Tree, Path::branchByMoving);
    readyRows(nodeIndex);
    refreshBelow(data, nodeIndex, y, weights);
  }

  /// Splits a leaf by \p rule. The two leaves it acquires hold neither rows nor
  /// sums yet.
  void splitLeaf(int32_t nodeIndex, const Rule& rule) {
    int32_t pair = acquirePair();
    Node& node(at(nodeIndex));  // acquirePair may reallocate; reference after
    node.rule = rule;
    node.leftChild = pair;
    at(pair).parent = nodeIndex;
    at(pair).leftChild = invalidNode;
    at(pair + 1).parent = nodeIndex;
    at(pair + 1).leftChild = invalidNode;
  }

  /// Splits a leaf, moves its rows and sums each side's.
  template <typename ResidT>
  void birth(const ColumnStore& data, int32_t nodeIndex, const Rule& rule,
             const ResidT* y, const double* weights) {
    BARTCORE_COUNT_PATH(Tree, Path::birthByMoving);
    splitLeaf(nodeIndex, rule);
    partitionChildren(data, nodeIndex);
    computeLeafStats(at(nodeIndex).leftChild, y, weights);
    computeLeafStats(at(nodeIndex).leftChild + 1, y, weights);
  }

  /// Splits a leaf and sums each side's rows where they lie.
  /// partitionChildren moves them where the split is kept, and unsplitLeaf
  /// undoes it where it is not.
  template <typename ResidT>
  void birthInPlace(const ColumnStore& data, int32_t nodeIndex,
                    const Rule& rule, const ResidT* y, const double* weights) {
    splitLeaf(nodeIndex, rule);
    sumChildren(data, nodeIndex, leafRows(at(nodeIndex)), y, weights);
  }

  /// Makes a leaf again of a node splitLeaf has just split. The structure goes
  /// back before the pair is released, so a release that cannot grow the free
  /// list leaves the tree whole.
  void unsplitLeaf(int32_t nodeIndex) {
    int32_t pair = at(nodeIndex).leftChild;
    at(nodeIndex).leftChild = invalidNode;
    at(nodeIndex).rule = Rule();
    releasePair(pair);
  }

  /// Undoes a birth: a leaf again, its rows in order.
  void undoBirth(int32_t nodeIndex) {
    sortRows(nodeIndex);
    unsplitLeaf(nodeIndex);
  }

  /// Merge children into their parent (death proposal). Does not free the
  /// pair, nor put the leaf's rows in order, so the move can be rejected; call
  /// sortRows and releasePair on acceptance. The leaf's sums are its children's
  /// added together, a last digit from those of its own rows.
  void orphanChildren(int32_t nodeIndex) {
    Node& node(at(nodeIndex));
    const Node& left(at(node.leftChild));
    const Node& right(at(node.leftChild + 1));
    node.sumWeights = left.sumWeights + right.sumWeights;
    node.sumWeightedResponse =
      left.sumWeightedResponse + right.sumWeightedResponse;
    node.leftChild = invalidNode;
  }

  int32_t acquirePair() {
    if (!freePairs.empty()) {
      int32_t result = freePairs.back();
      freePairs.pop_back();
      return result;
    }
    int32_t result = static_cast<int32_t>(nodes.size());
    nodes.emplace_back();
    nodes.emplace_back();
    return result;
  }

  void releasePair(int32_t pair) { freePairs.push_back(pair); }

  /// Room for one more released pair, so the release a rejected birth or an
  /// accepted death makes allocates nothing.
  void reserveReleasedPair() {
    if (freePairs.capacity() <= freePairs.size())
      freePairs.reserve(std::max<size_t>(4, 2 * freePairs.capacity()));
  }

  /// Snapshot/restore of a subtree for change/swap rollback: node structs
  /// plus, where the proposal moves rows, the index-segment content the
  /// repartition scrambles.
  struct SubtreeSnapshot {
    std::vector<int32_t> nodeIds;
    std::vector<Node> nodeCopies;
    std::vector<index_t> indexSegment;
    size_t begin = 0;
  };

  void snapshotSubtree(int32_t nodeIndex, SubtreeSnapshot& snapshot,
                       bool rowsMove = true) const {
    snapshot.nodeIds.clear();
    fillSubtree(nodeIndex, snapshot.nodeIds);
    snapshot.nodeCopies.clear();
    for (int32_t i : snapshot.nodeIds) snapshot.nodeCopies.push_back(at(i));
    const Node& node(at(nodeIndex));
    snapshot.begin = node.begin;
    snapshot.indexSegment.assign(
      indices + node.begin, indices + (rowsMove ? node.end : node.begin));
  }

  void restoreSubtree(const SubtreeSnapshot& snapshot) {
    for (size_t i = 0; i < snapshot.nodeIds.size(); ++i)
      at(snapshot.nodeIds[i]) = snapshot.nodeCopies[i];
    std::copy(snapshot.indexSegment.begin(), snapshot.indexSegment.end(),
              indices + snapshot.begin);
  }

  /// Takes \p count rows of \p block, the training or the test rows of
  /// \p data, to the leaves at or below \p nodeIndex and calls
  /// atLeaf(leaf, rows, count) at each leaf with those that reach it, none
  /// perhaps. \p rows holds their numbers and is reordered, \p spare being
  /// room for as many; the tree's own partition is neither read nor written.
  template <typename AtLeaf>
  void routeRows(const ColumnStore& data, const CodeBlock& block,
                 index_t* rows, size_t count, index_t* spare,
                 const AtLeaf& atLeaf, int32_t nodeIndex = 0) const {
    const Node& node(at(nodeIndex));
    if (node.isBottom()) {
      atLeaf(nodeIndex, static_cast<const index_t*>(rows), count);
      return;
    }
    const size_t numOnLeft =
      withRowTest(data, block, node.rule, [&](auto goesRight) {
        return partitionRows(rows, count, goesRight, spare);
      });
    routeRows(data, block, rows, numOnLeft, spare, atLeaf, node.leftChild);
    routeRows(data, block, rows + numOnLeft, count - numOnLeft, spare, atLeaf,
              node.leftChild + 1);
  }

  /// Descend by a training observation's column-major codes, independently of
  /// the current partitions, optionally overriding one variable's code.
  int32_t findBottomNodeForObservation(const ColumnStore& data, size_t i,
                                       int32_t overrideVariable = invalidVariable,
                                       xint_t overrideCode = 0) const {
    int32_t current = 0;
    while (!at(current).isBottom()) {
      const Rule& rule(at(current).rule);
      xint_t code = rule.variableIndex == overrideVariable
        ? overrideCode
        : data.codeAt(static_cast<size_t>(rule.variableIndex), i);
      current = ruleSendsRight(data, rule, code) ? at(current).leftChild + 1
                                                 : at(current).leftChild;
    }
    return current;
  }

  /// Collapse any node with an unoccupied child, an ordinal split the
  /// current grid can no longer address (the column's grid shrank below
  /// its index; missing values riding the right child keep both children
  /// occupied so the empty-child test alone would spare it), in a tree
  /// buildFromFlat marked, an ordinal split outside the interval its ancestors
  /// leave (splitIsOutsideInterval), or, in a tree stageFromFlat marked, a
  /// split the tree's column mask or interaction constraint forbids
  /// (splitIsForbidden), into a leaf whose
  /// parameter is the effective-observation-weighted mean of its subtree's
  /// leaf parameters, for forced predictor updates. The walk is pre-order and
  /// stops at the node it collapses, so on each path from the root the first
  /// such node goes with everything beneath it and the splits above it stay.
  /// paramByNode is indexed by
  /// arena id, paramStride doubles per node, merged per coordinate; a subtree
  /// with no observations at all gets the plain mean. Merge selects the space
  /// the mean is taken in (arithmetic for an additive leaf parameter,
  /// geometric for a multiplicative scale).
  template <typename Merge = ArithmeticMerge>
  void collapseEmptyNodes(const ColumnStore& data, const double* weights,
                          std::vector<double>& paramByNode,
                          size_t paramStride = 1) {
    collapseEmptyNodesBelow<Merge>(0, data, weights, paramByNode, paramStride);
    holdsSplitOutsideInterval_ = false;
    holdsForbiddenSplit_ = false;
  }

  /// The parameter node \p nodeIndex would hold were it and everything
  /// beneath it one leaf: the mean of its subtree's leaf parameters weighted
  /// by the rows each holds under \p weights (null for unit weights), per
  /// coordinate in Merge's space, and the plain mean where the subtree holds
  /// no weight. Written to \p merged, paramStride doubles; the tree is not
  /// changed.
  template <typename Merge = ArithmeticMerge>
  void subtreeMergedParameter(int32_t nodeIndex, const double* weights,
                              const std::vector<double>& paramByNode,
                              size_t paramStride, double* merged) const {
    std::vector<int32_t> bottoms;
    fillBottom(nodeIndex, bottoms);
    mergeLeafParameters<Merge>(
      bottoms.size(),
      [&](size_t l) {
        const Node& leaf(at(bottoms[l]));
        return weights == nullptr
          ? static_cast<double>(leaf.numObservations())
          : misc_sumIndexedVectorElements(weights, indices + leaf.begin,
                                          leaf.numObservations());
      },
      [&](size_t l, size_t j) {
        return paramByNode[static_cast<size_t>(bottoms[l]) * paramStride + j];
      },
      paramStride, merged);
  }

  /// Turns node \p nodeIndex and everything beneath it into one leaf at
  /// subtreeMergedParameter, written to the node's entry of \p paramByNode
  /// (indexed by arena id). The node keeps its rows.
  template <typename Merge = ArithmeticMerge>
  void mergeSubtreeToLeaf(int32_t nodeIndex, const double* weights,
                          std::vector<double>& paramByNode,
                          size_t paramStride = 1) {
    subtreeMergedParameter<Merge>(
      nodeIndex, weights, paramByNode, paramStride,
      paramByNode.data() + static_cast<size_t>(nodeIndex) * paramStride);
    sortRows(nodeIndex);
    collapseSubtreeToLeaf(nodeIndex);
  }

  /// Whether the last buildFromFlat placed an ordinal split outside the
  /// interval its ancestors leave it; cleared by collapseEmptyNodes, which
  /// merges every such split. Only a flat tree no sampler wrote can set it.
  bool holdsSplitOutsideInterval() const { return holdsSplitOutsideInterval_; }

  /// Whether the ordinal split at \p nodeIndex sits on a position its
  /// ancestors' splits on the same column exclude. Routing then sends the
  /// node's present rows to one side whatever their values, and only missing
  /// values can occupy the other.
  bool splitIsOutsideInterval(const ColumnStore& data, int32_t nodeIndex) const {
    const Rule& rule(at(nodeIndex).rule);
    if (!data.splitsByThreshold(static_cast<size_t>(rule.variableIndex)))
      return false;
    int32_t left, right;
    splitInterval(data, nodeIndex, rule.variableIndex, &left, &right);
    return rule.splitIndex() < left || rule.splitIndex() > right;
  }

  /// Whether the split at \p nodeIndex is on a column the tree's mask
  /// forbids or, taken with its ancestors' splits, breaks the tree's
  /// interaction constraint. False on an unrestricted tree.
  bool splitIsForbidden(int32_t nodeIndex) const {
    size_t j = static_cast<size_t>(at(nodeIndex).rule.variableIndex);
    return !columnAllowed(j) ||
           (interaction_ != nullptr &&
            !interactionVariableAvailable(nodeIndex, j));
  }

  /// An ordinal rule whose index no longer addresses a cut after the grid
  /// shrank; flatten would read past cutPoints[j]. Categorical masks stay
  /// representable (setCutPoints leaves category counts alone).
  bool ruleIsUnrepresentable(const ColumnStore& data, const Rule& rule) const {
    size_t j = static_cast<size_t>(rule.variableIndex);
    return data.splitsByThreshold(j) &&
           rule.splitIndex() >= static_cast<int32_t>(data.numCuts[j]);
  }

  /// Point the tree at a new observation buffer (whole-data replacement,
  /// possibly of a different size): every partition is stale until
  /// repartitionSubtree. The tree's RowScratch has room for as many rows.
  void resetObservations(index_t* indexBuffer, size_t numObservations) {
    assert(rowScratch_->numRows() >= numObservations);
    indices = indexBuffer;
    at(0).begin = 0;
    at(0).end = numObservations;
  }

  /// The rows a merge weighs leaves by where a tree's partition is still the
  /// one its fits were drawn on (mapOldCutPointsOntoNew).
  struct LiveRows {
    const double* weights;  // per observation, null for unit weights
  };

  /// After a column's cut grid is replaced, remap every rule's splitIndex
  /// onto the new grid: by value, the new cut nearest the old cut's value,
  /// or by position, the new position under the center of the old one's
  /// share of its grid (rescaledSplitIndex). Either is restricted to the
  /// ancestor-constrained interval; a subtree whose interval empties
  /// collapses to a leaf with the plain mean of its leaf parameters. A column
  /// whose entry of oldCutPoints is empty keeps its rules as they are, so a
  /// caller moves only the columns it names. paramByNode is indexed by arena
  /// id, paramStride doubles per node, merged per coordinate. Merge selects
  /// the space the mean is taken in, as for collapseEmptyNodes.
  ///
  /// The merge weighs each leaf by the node statistics the last sweep left
  /// (rowWeights null), which is all a whole-data replacement has, the rows
  /// being new; or, where the tree's partition is still the one its fits
  /// were drawn on (rowWeights non-null), by the rows each leaf holds, as
  /// collapseEmptyNodes weighs them, so the result does not depend on when
  /// the tree was last swept.
  template <typename Merge = ArithmeticMerge>
  void mapOldCutPointsOntoNew(const ColumnStore& data,
                              const std::vector<std::vector<double>>& oldCutPoints,
                              std::vector<double>& paramByNode,
                              size_t paramStride = 1,
                              SplitPlacement placement = SplitPlacement::byValue,
                              const LiveRows* rowWeights = nullptr) {
    std::vector<int32_t> minIndices(data.numPredictors, 0);
    std::vector<int32_t> maxIndices(data.numPredictors);
    for (size_t j = 0; j < data.numPredictors; ++j)
      maxIndices[j] = static_cast<int32_t>(data.numCuts[j]);
    mapCutPointsBelow<Merge>(0, data, oldCutPoints, paramByNode,
                             minIndices.data(), maxIndices.data(), paramStride,
                             placement, rowWeights);
  }

  /// One rule's position before a move that may be undone.
  struct SplitUndo {
    Tree* tree;
    int32_t nodeIndex;
    int32_t splitIndex;
  };

  /// mapOldCutPointsOntoNew for a transaction that may be put back: every
  /// rule moves as it does there, but nothing is merged, and each position
  /// changed is appended to \p undo first. False when some rule's interval
  /// is empty, with the moves made until then recorded.
  bool tryMapOldCutPointsOntoNew(
      const ColumnStore& data,
      const std::vector<std::vector<double>>& oldCutPoints,
      SplitPlacement placement, std::vector<SplitUndo>& undo) {
    std::vector<int32_t> minIndices(data.numPredictors, 0);
    std::vector<int32_t> maxIndices(data.numPredictors);
    for (size_t j = 0; j < data.numPredictors; ++j)
      maxIndices[j] = static_cast<int32_t>(data.numCuts[j]);
    return tryMapCutPointsBelow(0, data, oldCutPoints, minIndices.data(),
                                maxIndices.data(), placement, undo);
  }

  /// Where position \p oldIndex of a grid of \p oldCount points goes on one
  /// of \p newCount: the point under the center of its share of the old grid.
  /// The identity when the counts are equal, and never decreasing in
  /// oldIndex. 64 bits hold the product: both counts are at most
  /// maxNumCutsRepresentable.
  static int32_t rescaledSplitIndex(int32_t oldIndex, size_t oldCount,
                                    size_t newCount) {
    return static_cast<int32_t>(
      (2 * static_cast<std::uint64_t>(oldIndex) + 1) * newCount /
      (2 * static_cast<std::uint64_t>(oldCount)));
  }

  /// Draws, each with probability one half from \p rng, the missing direction
  /// of the rules on the columns \p raised marks (a byte per predictor): the
  /// columns whose flag has just gone up, on which every rule was drawn while
  /// no value could be missing and so holds no direction. A direction no row
  /// has reached has its prior for its conditional, and the prior is the coin
  /// the birth and change draws take. Nodes are visited in pre-order. A
  /// threshold rule draws wherever it sits, as its birth would. A subset rule
  /// draws only where a missing value reaches its node under the directions
  /// drawn above it, and is left sending it left elsewhere: its mask stays
  /// confined to what reaches it, the gauge every rule on the column is held
  /// to. A pooled rule whose bit moves takes fresh pool words, the old ones
  /// left for the next compaction, so no other holder of the old offset sees
  /// the change. \p blocked is numPredictors zeros of scratch, zero again on
  /// return. \p onChange is called as onChange(nodeIndex, bits) with the word
  /// a rule held before its direction moved; putting those words back and
  /// truncating the mask pool to its mark from before the call undoes the
  /// draw. Partitions are left stale wherever a missing row is held
  /// (repartitionSubtree).
  ///
  /// It allocates only pool words and what \p onChange does; with the room
  /// missingDirectionRoom counts there to begin with, nothing.
  template <typename OnChange>
  void drawMissingDirections(const ColumnStore& data,
                             const std::uint8_t* raised, ext_rng* rng,
                             std::uint32_t* blocked, OnChange onChange) {
    drawMissingDirectionsBelow(0, data, raised, rng, blocked, onChange);
  }

  /// The most a drawMissingDirections on \p raised can take: the rules whose
  /// direction may move, and the pool words the pooled ones among them would
  /// be given.
  struct MissingDirectionRoom {
    size_t numRules = 0, numPoolWords = 0;
  };
  MissingDirectionRoom missingDirectionRoom(const ColumnStore& data,
                                            const std::uint8_t* raised) const {
    MissingDirectionRoom room;
    countMissingDirectionRoomBelow(0, data, raised, room);
    return room;
  }
  /// Room in the mask pool for \p numWords more words.
  void reserveMaskWords(size_t numWords) {
    maskPool.reserve(maskPool.size() + numWords);
  }

  void countVariableUses(std::uint32_t* counts) const {
    countVariableUsesBelow(0, counts);
  }

  /// Info dump; the per-node output format is R-visible and pinned by tests.
  /// One line per node in pre-order, indented by depth, with occupancy,
  /// top/bottom flags, per-variable availability, and the rule or the leaf
  /// parameter (taken from paramByNode, indexed by arena id with paramStride
  /// doubles per node, on the internal scale); vector-parameter leaves append
  /// their slopes after the intercept.
  void print(const ColumnStore& data, const double* paramByNode,
             int indentation, int32_t nodeIndex = 0,
             size_t paramStride = 1) const {
    const Node& node(at(nodeIndex));
    ext_printf("%*s", indentation + static_cast<int>(depthOf(nodeIndex)), "");
    ext_printf("n: %lu ", static_cast<unsigned long>(node.numObservations()));
    ext_printf("TBN: %u%u%u ", node.parent == invalidNode ? 1u : 0u,
               node.isBottom() ? 1u : 0u,
               childrenAreBottom(nodeIndex) ? 1u : 0u);
    ext_printf("Avail: ");
    for (size_t j = 0; j < data.numPredictors; ++j)
      ext_printf("%u",
                 variableAvailable(data, nodeIndex, static_cast<int32_t>(j))
                   ? 1u : 0u);

    if (!node.isBottom()) {
      ext_printf(" var: %d ", node.rule.variableIndex + 1);
      size_t variableIndex = static_cast<size_t>(node.rule.variableIndex);
      if (data.splitsBySubset(variableIndex)) {
        ext_printf("CATRule: ");
        if (data.columnIsPooled(variableIndex)) {
          const std::uint64_t* directions = maskWordsFor(node.rule);
          for (std::uint32_t i = 0; i < data.categoryCounts[variableIndex];
               ++i)
            ext_printf(" %u", maskTestBit(directions, i) ? 1u : 0u);
        } else {
          for (std::uint32_t i = 0; i < data.categoryCounts[variableIndex];
               ++i)
            ext_printf(" %u", static_cast<unsigned int>(
                                (node.rule.categoryDirections() >> i) & 1));
        }
      } else {
        // an ordered factor's value counts its levels from 1, as getTrees'
        // does; its stored cut counts level codes from 0
        ext_printf("ORDRule: (%d)=%f", node.rule.splitIndex() + 1,
                   data.cutPoints[variableIndex]
                                 [static_cast<size_t>(node.rule.splitIndex())] +
                     (data.types[variableIndex] == ColumnKind::orderedFactor
                        ? 1.0 : 0.0));
      }
      if (data.hasMissing[variableIndex])
        ext_printf(" NA: %c", ruleMissingGoesRight(data, node.rule) ? 'R' : 'L');
    } else {
      const double* params =
        paramByNode + static_cast<size_t>(nodeIndex) * paramStride;
      ext_printf(" ave: %f", params[0]);
      if (paramStride > 1) {
        ext_printf(" b:");
        for (size_t j = 1; j < paramStride; ++j) ext_printf(" %f", params[j]);
      }
    }
    ext_printf("\n");

    if (!node.isBottom()) {
      print(data, paramByNode, indentation, node.leftChild, paramStride);
      print(data, paramByNode, indentation, node.leftChild + 1, paramStride);
    }
  }

  /// Flatten to pre-order value-encoded records, splits resolved against the
  /// store's cuts and leaf parameters taken from paramByNode (indexed by
  /// arena id, paramStride doubles per node). counts, when non-null,
  /// receives each node's current observation count in the same order. For
  /// vector-parameter leaves a leaf's record keeps its leading coordinate
  /// (the intercept) in value and appends the remaining paramStride - 1
  /// slopes per leaf, in pre-order, to slopes. masks receives pooled
  /// categorical rules' words (see FlatNode) and must be non-null when the
  /// store has any pooled categorical column.
  ///
  /// Every receiver has its room before any is cleared, so a throw leaves
  /// them all holding what they held.
  void flatten(const ColumnStore& data, const double* paramByNode,
               std::vector<FlatNode>& nodes,
               std::vector<std::uint32_t>* counts = nullptr,
               size_t paramStride = 1,
               std::vector<double>* slopes = nullptr,
               std::vector<std::uint64_t>* masks = nullptr) const {
    size_t numNodes = this->nodes.size() - 2 * freePairs.size();
    nodes.reserve(numNodes);
    if (counts != nullptr) counts->reserve(numNodes);
    if (slopes != nullptr)
      slopes->reserve((numNodes + 1) / 2 * (paramStride - 1));
    if (masks != nullptr && data.hasPooledCategorical)
      masks->reserve(liveMaskWordsBelow(0, data));
    nodes.clear();
    if (counts != nullptr) counts->clear();
    if (slopes != nullptr) slopes->clear();
    if (masks != nullptr) masks->clear();
    flattenBelow(0, data, paramByNode, nodes, counts, paramStride, slopes,
                 masks);
  }

  /// Rebuild structure from a flattened form into a freshly initialized
  /// (single-root) tree. Split values map back onto rules exactly: an
  /// ordinal value must equal one of its variable's cuts, a categorical mask
  /// must be a canonical-gauge assignment of the categories reachable at its
  /// node. The flat tree may come from a sampler whose column could hold a
  /// missing value where this store's never has, so the gauge counts the
  /// missing position reachable either way and the directions such a column
  /// cannot route are dropped once the tree is built: with the flag down the
  /// bit sits outside reachableCategories, and two rules that route alike
  /// would compare unequal on it. A pooled mask keeps its bit in the pool
  /// words, outside reachableCategoriesWide, where swap and change take the
  /// subtree holding it for invalid until the rule is pruned or redrawn;
  /// routing is unaffected. A rule that splits the missing value from every
  /// category reaching it, sending them all right or none, is built on
  /// either kind of column, and where no row is missing now it is left with
  /// a side nothing reaches, which the caller's collapse merges. On a column
  /// whose flag is down the inline form sending none right then holds no
  /// direction at all (categoryDirections() == 0) until that merge; only the
  /// partition, the occupancy and constraint walks and a staging's monotone
  /// check read it in between. Whether the column could hold a missing value
  /// where the tree was drawn, so that the rule split one off, is the
  /// caller's to judge (flatTreeContradictsMissingRecord). An ordinal
  /// split is placed on the position holding its value
  /// whether or not that position lies inside the interval the node's
  /// ancestors leave; one outside marks the tree (holdsSplitOutsideInterval)
  /// for the caller's collapse to merge. Partitions are left stale
  /// (repartitionSubtree) and paramByNode
  /// receives leaf parameters by arena id, paramStride doubles per node -
  /// the record's value leading, then that leaf's paramStride - 1 entries of
  /// slopes (pre-order by leaf; the caller validates its length). masks is
  /// the pooled categorical side channel, whose offsets must be pre-order
  /// sequential and fully consumed. Returns false - possibly half-built -
  /// on a malformed input; validate on a scratch tree before building into
  /// live state. directionDropped, when non-null, is set when a direction
  /// was dropped; it is never cleared here, so one flag gathers the builds of
  /// a forest.
  bool buildFromFlat(const ColumnStore& data, const FlatNode* flatNodes,
                     size_t numNodes, std::vector<double>& paramByNode,
                     size_t paramStride = 1, const double* slopes = nullptr,
                     const std::uint64_t* masks = nullptr,
                     size_t numMaskWords = 0,
                     bool* directionDropped = nullptr) {
    paramByNode.clear();
    size_t pos = 0, leafPos = 0, maskPos = 0;
    holdsSplitOutsideInterval_ = false;
    holdsForbiddenSplit_ = false;
    if (!buildFromFlatBelow(0, data, flatNodes, numNodes, pos, paramByNode,
                            paramStride, slopes, leafPos, masks, numMaskWords,
                            maskPos))
      return false;
    if (pos != numNodes) return false;
    if (maskPos != numMaskWords) return false;
    paramByNode.resize(nodes.size() * paramStride, 0.0);
    bool dropped = dropStaleMissingDirectionsBelow(0, data);
    if (dropped && directionDropped != nullptr) *directionDropped = true;
    return true;
  }

  /// buildFromFlat, then the partition over the store's rows, then the
  /// report of what keeps the tree from standing as its flat form holds it:
  /// the one staging a state's verdict runs on a scratch tree and its install
  /// on the live one, so the two cannot disagree. \p needsMerge is set to
  /// whether collapseEmptyNodes has a node to merge - a bottom no row
  /// reaches, a split outside its interval, or a split the tree's column mask
  /// or interaction constraint forbids, the last marking the tree for that
  /// collapse. The tree is initialized over the rows and carries its forest's
  /// mask and constraint. Returns and \p directionDropped as buildFromFlat.
  bool stageFromFlat(const ColumnStore& data, const FlatNode* flatNodes,
                     size_t numNodes, std::vector<double>& paramByNode,
                     size_t paramStride, const double* slopes,
                     const std::uint64_t* masks, size_t numMaskWords,
                     bool& needsMerge, bool* directionDropped = nullptr) {
    if (!buildFromFlat(data, flatNodes, numNodes, paramByNode, paramStride,
                       slopes, masks, numMaskWords, directionDropped))
      return false;
    repartitionSubtree(data, 0);
    holdsForbiddenSplit_ =
      !columnMaskSubtreeIsValid(0) || !interactionSubtreeIsValid(0);
    needsMerge = !bottomNodesAreOccupied() || holdsSplitOutsideInterval_ ||
                 holdsForbiddenSplit_;
    return true;
  }

  std::vector<int32_t> bottomScratch;  // reused across iterations

private:
  void countVariableUsesBelow(int32_t i, std::uint32_t* counts) const {
    if (at(i).isBottom()) return;
    ++counts[at(i).rule.variableIndex];
    countVariableUsesBelow(at(i).leftChild, counts);
    countVariableUsesBelow(at(i).leftChild + 1, counts);
  }

  bool bottomNodesAreOccupiedBelow(int32_t i) const {
    if (at(i).isBottom()) return !leafIsEmpty(i);
    return bottomNodesAreOccupiedBelow(at(i).leftChild) &&
           bottomNodesAreOccupiedBelow(at(i).leftChild + 1);
  }

  /// A leaf's rows as the sums take them: its list, or null for a root, whose
  /// rows are all there are.
  const index_t* leafRows(const Node& leaf) const {
    return leaf.parent == invalidNode ? nullptr : indices + leaf.begin;
  }

  /// Sets the spans and the sums of a node's children, both leaves, to what
  /// partitionChildren and computeLeafStats would, and moves no row. \p rows
  /// are the node's, ascending, or null for a root's.
  template <typename ResidT>
  void sumChildren(const ColumnStore& data, int32_t nodeIndex,
                   const index_t* rows, const ResidT* y,
                   const double* weights) {
    const Node& node(at(nodeIndex));
    const SplitSums sums = withRowWeights(weights, [&](auto rowWeights) {
      return withRowTest(data, data.train, node.rule, [&](auto goesRight) {
        return sumSplit(y, rows, node.numObservations(), rowWeights, goesRight);
      });
    });
    setChildSpans(node, sums.numOnLeft);
    at(node.leftChild).setSums(sums.left);
    at(node.leftChild + 1).setSums(sums.right);
    assert(childHoldsItsRows(data, nodeIndex, false, rows, y, weights));
    assert(childHoldsItsRows(data, nodeIndex, true, rows, y, weights));
  }

  /// The first \p numOnLeft of a node's rows are its left child's and the rest
  /// its right child's.
  void setChildSpans(const Node& node, size_t numOnLeft) {
    Node& left(at(node.leftChild));
    Node& right(at(node.leftChild + 1));
    left.begin = node.begin;
    left.end = right.begin = node.begin + numOnLeft;
    right.end = node.end;
  }

  /// Whether a child of nodeIndex has the count and, to the bit, the sums of
  /// the rows the rule sends it, asked row by row without a row test: what
  /// moving them would have given it. \p rows are as sumChildren takes them.
  template <typename ResidT>
  bool childHoldsItsRows(const ColumnStore& data, int32_t nodeIndex,
                         bool onRight, const index_t* rows, const ResidT* y,
                         const double* weights) const {
    const Node& node(at(nodeIndex));
    const Node& child(at(node.leftChild + (onRight ? 1 : 0)));
    const size_t variable = static_cast<size_t>(node.rule.variableIndex);
    return withRowWeights(weights, [&]<LeafSum kind>(RowWeights<kind> w) {
      NodeSums<kind, sumsPerNode<ResidT>, 1> sums;
      const AddToNode add{SameNode{}, w, sums};
      size_t count = 0;
      for (size_t m = 0; m < node.numObservations(); ++m) {
        const size_t i = rows == nullptr ? m : rows[m];
        if (ruleSendsRight(data, node.rule, data.codeAt(variable, i)) !=
            onRight)
          continue;
        add(i, i % sums.count, static_cast<double>(y[i]));
        ++count;
      }
      const RowSums own = rowSumsOf(sums, 0, count);
      return child.numObservations() == count &&
             sameSum(child.sumWeights, own.weight) &&
             sameSum(child.sumWeightedResponse, own.response);
    });
  }

  /// Whether two sums of the same rows agree: a response that is not finite
  /// sums to a NaN, which is no number's equal.
  static bool sameSum(double a, double b) {
    return a == b || (std::isnan(a) && std::isnan(b));
  }

  /// Puts a node's rows in ascending order where a loop is to read them: not
  /// those of a root that is split, which partitionChildren does not.
  void readyRows(int32_t nodeIndex) {
    const Node& node(at(nodeIndex));
    if (node.isBottom() || node.parent != invalidNode) sortRows(nodeIndex);
  }

  /// repartitionSubtree() over rows in order.
  void repartitionBelow(const ColumnStore& data, int32_t nodeIndex) {
    if (at(nodeIndex).isBottom()) return;
    partitionChildren(data, nodeIndex);
    repartitionBelow(data, at(nodeIndex).leftChild);
    repartitionBelow(data, at(nodeIndex).leftChild + 1);
  }

  /// refreshSubtree() over rows in order.
  template <typename ResidT>
  void refreshBelow(const ColumnStore& data, int32_t nodeIndex, const ResidT* y,
                    const double* weights) {
    if (at(nodeIndex).isBottom()) {
      computeLeafStats(nodeIndex, y, weights);
      return;
    }
    partitionChildren(data, nodeIndex);
    refreshBelow(data, at(nodeIndex).leftChild, y, weights);
    refreshBelow(data, at(nodeIndex).leftChild + 1, y, weights);
  }

  /// Makes a leaf of the node, its rows left in the order they lie.
  void collapseSubtreeToLeaf(int32_t nodeIndex) {
    Node& node(at(nodeIndex));
    if (node.isBottom()) return;
    collapseSubtreeToLeaf(node.leftChild);
    collapseSubtreeToLeaf(node.leftChild + 1);
    releasePair(node.leftChild);
    node.leftChild = invalidNode;
    node.rule = Rule();
  }

  /// Whether a missing value of variableIndex descends to nodeIndex: every
  /// ancestor rule on the variable sends it down the side the path takes.
  /// Reads the rules' own directions, whatever the store says the column
  /// holds.
  bool missingReaches(const ColumnStore& data, int32_t nodeIndex,
                      int32_t variableIndex) const {
    int32_t current = nodeIndex;
    while (at(current).parent != invalidNode) {
      bool isRightChild = current == at(at(current).parent).leftChild + 1;
      current = at(current).parent;
      if (at(current).rule.variableIndex == variableIndex &&
          ruleMissingGoesRight(data, at(current).rule) != isRightChild)
        return false;
    }
    return true;
  }

  /// Whether any rule at or below nodeIndex lost its direction.
  bool dropStaleMissingDirectionsBelow(int32_t nodeIndex,
                                       const ColumnStore& data) {
    Node& node(at(nodeIndex));
    if (node.isBottom()) return false;
    size_t j = static_cast<size_t>(node.rule.variableIndex);
    bool dropped = !data.hasMissing[j] && !data.columnIsPooled(j) &&
      node.rule.missingGoesRight();
    if (dropped) node.rule.setMissingGoesRight(false);
    dropped |= dropStaleMissingDirectionsBelow(node.leftChild, data);
    dropped |= dropStaleMissingDirectionsBelow(node.leftChild + 1, data);
    return dropped;
  }

  void countMissingDirectionRoomBelow(int32_t nodeIndex,
                                      const ColumnStore& data,
                                      const std::uint8_t* raised,
                                      MissingDirectionRoom& room) const {
    const Node& node(at(nodeIndex));
    if (node.isBottom()) return;
    size_t j = static_cast<size_t>(node.rule.variableIndex);
    if (raised[j] != 0) {
      ++room.numRules;
      if (data.columnIsPooled(j))
        room.numPoolWords += maskWordsForCount(data.categoryCounts[j]);
    }
    countMissingDirectionRoomBelow(node.leftChild, data, raised, room);
    countMissingDirectionRoomBelow(node.leftChild + 1, data, raised, room);
  }

  template <typename OnChange>
  void drawMissingDirectionsBelow(int32_t nodeIndex, const ColumnStore& data,
                                  const std::uint8_t* raised, ext_rng* rng,
                                  std::uint32_t* blocked, OnChange& onChange) {
    if (at(nodeIndex).isBottom()) return;
    size_t j = static_cast<size_t>(at(nodeIndex).rule.variableIndex);
    // a subset rule's children: the side a missing value does not take is out
    // of its reach for every rule on the column beneath
    bool filters = raised[j] != 0 && data.splitsBySubset(j);
    bool goesRight = false;
    if (raised[j] != 0) {
      if (!filters || blocked[j] == 0)
        goesRight = ext_rng_simulateBernoulli(rng, 0.5) == 1;
      Rule& rule = at(nodeIndex).rule;
      if (ruleMissingGoesRight(data, rule) != goesRight) {
        onChange(nodeIndex, rule.bits);
        if (data.columnIsPooled(j)) {
          std::uint32_t numCategories = data.categoryCounts[j];
          size_t numWords = maskWordsForCount(numCategories);
          size_t from = rule.maskOffset();
          // the pool may move under the allocation; the nodes do not
          size_t offset = allocateMask(numWords);
          std::uint64_t* words = mutableMaskWordsFor(offset);
          std::memcpy(words, maskPool.data() + from,
                      numWords * sizeof(std::uint64_t));
          if (goesRight) maskSetBit(words, numCategories);
          else maskClearBit(words, numCategories);
          rule.setMaskOffset(offset);
        } else {
          rule.setMissingGoesRight(goesRight);
        }
      }
    }
    int32_t leftChild = at(nodeIndex).leftChild;
    if (filters && goesRight) ++blocked[j];
    drawMissingDirectionsBelow(leftChild, data, raised, rng, blocked,
                               onChange);
    if (filters) blocked[j] += goesRight ? -1 : 1;
    drawMissingDirectionsBelow(leftChild + 1, data, raised, rng, blocked,
                               onChange);
    if (filters && !goesRight) --blocked[j];
  }

  /// The position the rule at \p nodeIndex takes on its column's new grid,
  /// inside [minIndex, maxIndex), which must not be empty.
  int32_t mappedSplitIndex(const ColumnStore& data, int32_t nodeIndex,
                           const std::vector<double>& oldCuts,
                           int32_t minIndex, int32_t maxIndex,
                           SplitPlacement placement) const {
    int32_t varIndex = at(nodeIndex).rule.variableIndex;
    int32_t oldIndex = at(nodeIndex).rule.splitIndex();
    if (placement == SplitPlacement::byPosition) {
      int32_t newIndex = rescaledSplitIndex(
        oldIndex, oldCuts.size(), data.numCuts[static_cast<size_t>(varIndex)]);
      if (newIndex < minIndex) return minIndex;
      return newIndex > maxIndex - 1 ? maxIndex - 1 : newIndex;
    }

    double oldCut = oldCuts[static_cast<size_t>(oldIndex)];
    const double* cuts = data.cutPoints[static_cast<size_t>(varIndex)].data();

    // the first new cut below the old cut's value, then the nearer neighbor
    int32_t firstLessThan = oldIndex < maxIndex ? oldIndex : maxIndex - 1;
    while (firstLessThan < maxIndex && cuts[firstLessThan] < oldCut)
      ++firstLessThan;
    if (firstLessThan < maxIndex)
      while (firstLessThan >= minIndex && cuts[firstLessThan] >= oldCut)
        --firstLessThan;

    if (firstLessThan >= maxIndex - 1) return maxIndex - 1;
    if (firstLessThan < minIndex) return minIndex;
    if (oldCut - cuts[firstLessThan] < cuts[firstLessThan + 1] - oldCut)
      return firstLessThan;
    return firstLessThan + 1;  // includes an exact value match
  }

  /// mapCutPointsBelow without the merge: false at the first empty interval.
  bool tryMapCutPointsBelow(int32_t nodeIndex, const ColumnStore& data,
                            const std::vector<std::vector<double>>& oldCutPoints,
                            int32_t* minIndices, int32_t* maxIndices,
                            SplitPlacement placement,
                            std::vector<SplitUndo>& undo) {
    if (at(nodeIndex).isBottom()) return true;
    int32_t varIndex = at(nodeIndex).rule.variableIndex;
    int32_t left = at(nodeIndex).leftChild;
    if (data.splitsBySubset(static_cast<size_t>(varIndex)) ||
        oldCutPoints[static_cast<size_t>(varIndex)].empty())
      return tryMapCutPointsBelow(left, data, oldCutPoints, minIndices,
                                  maxIndices, placement, undo) &&
             tryMapCutPointsBelow(left + 1, data, oldCutPoints, minIndices,
                                  maxIndices, placement, undo);

    int32_t minIndex = minIndices[varIndex];
    int32_t maxIndex = maxIndices[varIndex];
    if (minIndex > maxIndex - 1) return false;
    int32_t oldIndex = at(nodeIndex).rule.splitIndex();
    int32_t newIndex = mappedSplitIndex(
      data, nodeIndex, oldCutPoints[static_cast<size_t>(varIndex)], minIndex,
      maxIndex, placement);
    if (newIndex != oldIndex) {
      undo.push_back({this, nodeIndex, oldIndex});
      at(nodeIndex).rule.setSplitIndex(newIndex);
    }

    maxIndices[varIndex] = newIndex;
    bool held = tryMapCutPointsBelow(left, data, oldCutPoints, minIndices,
                                     maxIndices, placement, undo);
    maxIndices[varIndex] = maxIndex;
    if (!held) return false;
    minIndices[varIndex] = newIndex + 1;
    held = tryMapCutPointsBelow(left + 1, data, oldCutPoints, minIndices,
                                maxIndices, placement, undo);
    minIndices[varIndex] = minIndex;
    return held;
  }

  /// minIndices are inclusive, maxIndices exclusive; both are saved and
  /// restored around the recursion. Categorical rules have nothing to remap
  /// (category counts are fixed across data replacement) and pass through to
  /// their children, as do the rules of a column with no old grid.
  template <typename Merge>
  void mapCutPointsBelow(int32_t nodeIndex, const ColumnStore& data,
                         const std::vector<std::vector<double>>& oldCutPoints,
                         std::vector<double>& paramByNode,
                         int32_t* minIndices, int32_t* maxIndices,
                         size_t paramStride, SplitPlacement placement,
                         const LiveRows* rowWeights) {
    if (at(nodeIndex).isBottom()) return;

    int32_t varIndex = at(nodeIndex).rule.variableIndex;

    if (data.splitsBySubset(static_cast<size_t>(varIndex)) ||
        oldCutPoints[static_cast<size_t>(varIndex)].empty()) {
      mapCutPointsBelow<Merge>(at(nodeIndex).leftChild, data, oldCutPoints,
                               paramByNode, minIndices, maxIndices,
                               paramStride, placement, rowWeights);
      mapCutPointsBelow<Merge>(at(nodeIndex).leftChild + 1, data, oldCutPoints,
                               paramByNode, minIndices, maxIndices,
                               paramStride, placement, rowWeights);
      return;
    }

    int32_t minIndex = minIndices[varIndex];
    int32_t maxIndex = maxIndices[varIndex];

    if (minIndex > maxIndex - 1) {
      // no split of this variable remains below the ancestors: merge the
      // subtree's leaf parameters by effective observation count, matching
      // collapseEmptyNodesBelow; plain mean when the subtree holds no weight
      std::vector<int32_t> bottoms;
      fillBottom(nodeIndex, bottoms);
      mergeLeafParameters<Merge>(
        bottoms.size(),
        [&](size_t l) {
          const Node& leaf(at(bottoms[l]));
          return rowWeights == nullptr
            ? leaf.sumWeights
            : (rowWeights->weights == nullptr
                 ? static_cast<double>(leaf.numObservations())
                 : misc_sumIndexedVectorElements(rowWeights->weights,
                                                 indices + leaf.begin,
                                                 leaf.numObservations()));
        },
        [&](size_t l, size_t j) {
          return paramByNode[static_cast<size_t>(bottoms[l]) * paramStride +
                             j];
        },
        paramStride,
        paramByNode.data() + static_cast<size_t>(nodeIndex) * paramStride);
      collapseSubtreeToLeaf(nodeIndex);
      return;
    }

    int32_t newIndex = mappedSplitIndex(
      data, nodeIndex, oldCutPoints[static_cast<size_t>(varIndex)], minIndex,
      maxIndex, placement);
    at(nodeIndex).rule.setSplitIndex(newIndex);

    maxIndices[varIndex] = newIndex;
    mapCutPointsBelow<Merge>(at(nodeIndex).leftChild, data, oldCutPoints,
                             paramByNode, minIndices, maxIndices, paramStride,
                             placement, rowWeights);
    maxIndices[varIndex] = maxIndex;

    minIndices[varIndex] = newIndex + 1;
    mapCutPointsBelow<Merge>(at(nodeIndex).leftChild + 1, data, oldCutPoints,
                             paramByNode, minIndices, maxIndices, paramStride,
                             placement, rowWeights);
    minIndices[varIndex] = minIndex;
  }

  template <typename Merge>
  void collapseEmptyNodesBelow(int32_t nodeIndex, const ColumnStore& data,
                               const double* weights,
                               std::vector<double>& paramByNode,
                               size_t paramStride) {
    if (at(nodeIndex).isBottom()) return;

    if (at(at(nodeIndex).leftChild).numObservations() == 0 ||
        at(at(nodeIndex).leftChild + 1).numObservations() == 0 ||
        ruleIsUnrepresentable(data, at(nodeIndex).rule) ||
        (holdsSplitOutsideInterval_ &&
         splitIsOutsideInterval(data, nodeIndex)) ||
        (holdsForbiddenSplit_ && splitIsForbidden(nodeIndex))) {
      mergeSubtreeToLeaf<Merge>(nodeIndex, weights, paramByNode, paramStride);
    } else {
      collapseEmptyNodesBelow<Merge>(at(nodeIndex).leftChild, data, weights,
                                     paramByNode, paramStride);
      collapseEmptyNodesBelow<Merge>(at(nodeIndex).leftChild + 1, data, weights,
                                     paramByNode, paramStride);
    }
  }

  void flattenBelow(int32_t nodeIndex, const ColumnStore& data,
                    const double* paramByNode, std::vector<FlatNode>& out,
                    std::vector<std::uint32_t>* counts, size_t paramStride,
                    std::vector<double>* slopes,
                    std::vector<std::uint64_t>* masks) const {
    const Node& node(at(nodeIndex));
    if (counts != nullptr)
      counts->push_back(static_cast<std::uint32_t>(node.numObservations()));

    FlatNode flat;
    if (node.isBottom()) {
      const double* params =
        paramByNode + static_cast<size_t>(nodeIndex) * paramStride;
      flat.value = params[0];
      if (slopes != nullptr)
        for (size_t j = 1; j < paramStride; ++j) slopes->push_back(params[j]);
      out.push_back(flat);
      return;
    }

    flat.variable = node.rule.variableIndex;
    size_t j = static_cast<size_t>(flat.variable);
    FlatKind kind = expectedFlatKind(data, j);
    setFlatKind(flat, kind);
    if (kind == FlatKind::ordinal) {
      flat.value = data.cutPoints[j]
                                 [static_cast<size_t>(node.rule.splitIndex())];
    } else if (kind == FlatKind::categoricalPooled) {
      // side channel: maskOffset points at numMaskWords words of category
      // bits only; the missing direction stays in flags for either kind
      std::uint32_t numCategories = data.categoryCounts[j];
      size_t numWords = maskWordsForCount(numCategories);
      size_t offset = masks->size();
      flat.maskOffset = static_cast<std::uint64_t>(offset);
      flat.numMaskWords = static_cast<std::uint32_t>(numWords);
      masks->resize(offset + numWords, 0);
      std::uint64_t* words = masks->data() + offset;
      const std::uint64_t* pooled = maskWordsFor(node.rule);
      for (size_t w = 0; w < numWords; ++w) words[w] = pooled[w];
      words[numCategories >> 6] &= ~(1ull << (numCategories & 63u));
    } else {
      flat.mask = node.rule.categoryDirections() & ~Rule::missingDirectionBit;
    }
    if (ruleMissingGoesRight(data, node.rule))
      flat.flags |= flatMissingGoesRight;
    out.push_back(flat);
    flattenBelow(node.leftChild, data, paramByNode, out, counts, paramStride,
                 slopes, masks);
    flattenBelow(node.leftChild + 1, data, paramByNode, out, counts,
                 paramStride, slopes, masks);
  }

  bool buildFromFlatBelow(int32_t nodeIndex, const ColumnStore& data,
                          const FlatNode* flatNodes, size_t numNodes,
                          size_t& pos, std::vector<double>& paramByNode,
                          size_t paramStride, const double* slopes,
                          size_t& leafPos, const std::uint64_t* masks,
                          size_t numMaskWords, size_t& maskPos) {
    if (pos >= numNodes) return false;
    const FlatNode& flat(flatNodes[pos++]);

    if (flat.variable == invalidVariable) {
      if (flat.flags != 0) return false;
      size_t i = static_cast<size_t>(nodeIndex);
      if (paramByNode.size() <= (i + 1) * paramStride - 1)
        paramByNode.resize((i + 1) * paramStride, 0.0);
      paramByNode[i * paramStride] = flat.value;
      if (slopes != nullptr)
        for (size_t j = 1; j < paramStride; ++j)
          paramByNode[i * paramStride + j] =
            slopes[leafPos * (paramStride - 1) + (j - 1)];
      ++leafPos;
      return true;
    }

    if (flat.variable < 0 ||
        static_cast<size_t>(flat.variable) >= data.numPredictors ||
        (flat.flags & ~(flatMissingGoesRight | flatKindMask)) != 0)
      return false;

    Rule rule;
    rule.variableIndex = flat.variable;
    size_t variable = static_cast<size_t>(flat.variable);
    FlatKind kind = flatKindOf(flat);
    if (kind != expectedFlatKind(data, variable)) return false;
    if (kind == FlatKind::categoricalPooled) {
      // side channel: the offset must be the running pre-order word cursor,
      // the words category bits only, the assembled mask a canonical gauge
      std::uint32_t numCategories = data.categoryCounts[variable];
      size_t numWords = maskWordsForCount(numCategories);
      if (masks == nullptr || flat.maskOffset != maskPos ||
          maskPos + numWords > numMaskWords)
        return false;
      const std::uint64_t* words = masks + maskPos;
      maskPos += numWords;
      for (std::uint32_t bit = numCategories;
           bit < static_cast<std::uint32_t>(64 * numWords); ++bit)
        if (maskTestBit(words, bit)) return false;
      size_t offset = allocateMask(numWords);
      std::uint64_t* directions = mutableMaskWordsFor(offset);
      std::memcpy(directions, words, numWords * sizeof(std::uint64_t));
      if ((flat.flags & flatMissingGoesRight) != 0)
        maskSetBit(directions, numCategories);
      reachableCategoryWords(data, nodeIndex, flat.variable, reachableScratch_);
      // on a column that has never held a missing value, the gauge of the
      // sampler the tree was drawn in, whose column may have held one
      if (!data.hasMissing[variable] &&
          missingReaches(data, nodeIndex, flat.variable))
        maskSetBit(reachableScratch_.data(), numCategories);
      if (maskIsZero(directions, numWords) ||
          !maskIsSubsetOf(directions, reachableScratch_.data(), numWords) ||
          maskEquals(directions, reachableScratch_.data(), numWords))
        return false;
      rule.setMaskOffset(offset);
    } else if (kind == FlatKind::categoricalInline) {
      // an inline mask over the observed categories with no bit past them;
      // the missing direction arrives in flags
      std::uint32_t numCategories = data.categoryCounts[variable];
      if ((flat.mask >> numCategories) != 0) return false;
      std::uint64_t directions = flat.mask;
      if ((flat.flags & flatMissingGoesRight) != 0)
        directions |= Rule::missingDirectionBit;
      std::uint64_t reachable =
        reachableCategories(data, nodeIndex, flat.variable);
      // as for a pooled mask
      if (!data.hasMissing[variable] &&
          missingReaches(data, nodeIndex, flat.variable))
        reachable |= Rule::missingDirectionBit;
      // canonical gauge: bits confined to reachable, neither side empty
      if (directions == 0 || (directions & ~reachable) != 0 ||
          directions == reachable)
        return false;
      rule.setCategoryDirections(directions);
    } else {
      const std::vector<double>& cuts(
        data.cutPoints[static_cast<size_t>(flat.variable)]);
      std::uint32_t numCuts = data.numCuts[static_cast<size_t>(flat.variable)];
      std::uint32_t k = 0;
      while (k < numCuts && cuts[k] < flat.value) ++k;
      if (k >= numCuts || cuts[k] != flat.value) return false;
      rule.setSplitIndex(static_cast<int32_t>(k));
      // the ancestors are built, so the interval they leave is known
      int32_t left, right;
      splitInterval(data, nodeIndex, flat.variable, &left, &right);
      if (static_cast<int32_t>(k) < left || static_cast<int32_t>(k) > right)
        holdsSplitOutsideInterval_ = true;
      // a direction the column cannot route is dropped after the build
      if ((flat.flags & flatMissingGoesRight) != 0)
        rule.setMissingGoesRight(true);
    }

    int32_t pair = acquirePair();
    Node& node(at(nodeIndex));  // acquirePair may reallocate; reference after
    node.rule = rule;
    node.leftChild = pair;
    at(pair).parent = nodeIndex;
    at(pair).leftChild = invalidNode;
    at(pair + 1).parent = nodeIndex;
    at(pair + 1).leftChild = invalidNode;

    return buildFromFlatBelow(pair, data, flatNodes, numNodes, pos,
                              paramByNode, paramStride, slopes, leafPos,
                              masks, numMaskWords, maskPos) &&
           buildFromFlatBelow(pair + 1, data, flatNodes, numNodes, pos,
                              paramByNode, paramStride, slopes, leafPos,
                              masks, numMaskWords, maskPos);
  }

  /// The pool words the pooled rules of nodeIndex's subtree hold, the size
  /// compactMaskPoolBelow gives them.
  size_t liveMaskWordsBelow(int32_t nodeIndex, const ColumnStore& data) const {
    const Node& node(at(nodeIndex));
    if (node.isBottom()) return 0;
    size_t j = static_cast<size_t>(node.rule.variableIndex);
    size_t words = data.columnIsPooled(j)
      ? maskWordsForCount(data.categoryCounts[j]) : 0;
    return words + liveMaskWordsBelow(node.leftChild, data) +
           liveMaskWordsBelow(node.leftChild + 1, data);
  }

  void compactMaskPoolBelow(int32_t nodeIndex, const ColumnStore& data,
                            std::vector<std::uint64_t>& fresh) {
    Node& node(at(nodeIndex));
    if (node.isBottom()) return;
    size_t j = static_cast<size_t>(node.rule.variableIndex);
    if (data.columnIsPooled(j)) {
      size_t numWords = maskWordsForCount(data.categoryCounts[j]);
      const std::uint64_t* words = maskWordsFor(node.rule);
      size_t offset = fresh.size();
      fresh.insert(fresh.end(), words, words + numWords);
      node.rule.setMaskOffset(offset);
    }
    compactMaskPoolBelow(node.leftChild, data, fresh);
    compactMaskPoolBelow(node.leftChild + 1, data, fresh);
  }

  RowScratch* rowScratch_ = nullptr;  // borrowed, as the index buffer is
  std::vector<int32_t> freePairs;
  // set by a build from flat nodes, cleared by the collapse that merges
  bool holdsSplitOutsideInterval_ = false;
  // set by stageFromFlat, cleared by the collapse that merges
  bool holdsForbiddenSplit_ = false;
  size_t maskPoolHighWater_ = minMaskPoolCompactionSize;
  std::vector<std::uint64_t> compactScratch_;
  // wide-reachable scratch for the compute-check-discard call sites
  // (variableAvailable, buildFromFlat's gauge check); mutable because
  // availability queries are logically const
  mutable std::vector<std::uint64_t> reachableScratch_;
  // per-variable narrowing state for collectAvailableVariables' single walk
  mutable std::vector<int32_t> availLeftScratch_;
  mutable std::vector<int32_t> availRightScratch_;
  mutable std::vector<std::uint64_t> availMaskScratch_;

  // per-forest split-variable restriction (chain.hpp installs it); null (the
  // default) restricts nothing. The availability queries short-circuit on the
  // null, so the unrestricted path never touches the mask.
  const std::uint8_t* columnMask_ = nullptr;
  bool columnAllowed(size_t j) const {
    return columnMask_ == nullptr || columnMask_[j] != 0;
  }

  // per-forest interaction constraint (chain.hpp installs it, only when
  // active); null on the default path. availAncestorScratch_ carries the
  // ancestor variable-set along collectAvailableVariables' single walk;
  // interactionWalkScratch_ is the running bitset of the subtree-validity walk.
  const InteractionConstraint* interaction_ = nullptr;
  mutable std::vector<std::uint64_t> availAncestorScratch_;
  mutable std::vector<std::uint64_t> interactionWalkScratch_;

  /// The admissibility test p(j | A): a NEW variable j is barred once the
  /// distinct-ancestor order reaches K (max-order), and any variable is barred
  /// when a forbidden partner sits in the ancestor set (co-occurrence).
  bool interactionAllows(size_t j, const std::uint64_t* ancestors,
                         size_t order) const {
    if (interaction_->hasOrderCap()) {
      bool alreadyUsed = maskTestBit(ancestors, static_cast<std::uint32_t>(j));
      if (!alreadyUsed && order >= interaction_->maxOrder) return false;
    }
    if (interaction_->hasForbidden()) {
      const std::uint64_t* row = interaction_->forbiddenRow(j);
      for (size_t w = 0; w < interaction_->numWords; ++w)
        if ((row[w] & ancestors[w]) != 0) return false;
    }
    return true;
  }

  /// Distinct split variables STRICTLY above nodeIndex, written into ancestors
  /// (interaction_->numWords words); returns the count (the node's order).
  size_t collectAncestorVariables(int32_t nodeIndex,
                                  std::uint64_t* ancestors) const {
    size_t numWords = interaction_->numWords;
    for (size_t w = 0; w < numWords; ++w) ancestors[w] = 0;
    int32_t current = nodeIndex;
    while (at(current).parent != invalidNode) {
      current = at(current).parent;
      maskSetBit(ancestors,
                 static_cast<std::uint32_t>(at(current).rule.variableIndex));
    }
    return maskPopcount(ancestors, numWords);
  }

  /// Single-variable interaction feasibility at nodeIndex, computing the
  /// ancestor set on the fly (the per-call path variableAvailable /
  /// hasAnyAvailableVariable take).
  bool interactionVariableAvailable(int32_t nodeIndex, size_t j) const {
    interactionWalkScratch_.resize(interaction_->numWords);
    size_t order =
      collectAncestorVariables(nodeIndex, interactionWalkScratch_.data());
    return interactionAllows(j, interactionWalkScratch_.data(), order);
  }

  /// DFS of interactionSubtreeIsValid: test each internal node's variable
  /// against the running ancestor bitset, then recurse with the variable
  /// added, backtracking on the way out.
  bool interactionSubtreeWalk(int32_t nodeIndex,
                              std::uint64_t* ancestors) const {
    const Node& node(at(nodeIndex));
    if (node.isBottom()) return true;
    std::uint32_t j = static_cast<std::uint32_t>(node.rule.variableIndex);
    size_t order = maskPopcount(ancestors, interaction_->numWords);
    if (!interactionAllows(j, ancestors, order)) return false;
    bool wasSet = maskTestBit(ancestors, j);
    if (!wasSet) maskSetBit(ancestors, j);
    bool ok = interactionSubtreeWalk(node.leftChild, ancestors) &&
              interactionSubtreeWalk(node.leftChild + 1, ancestors);
    if (!wasSet) maskClearBit(ancestors, j);
    return ok;
  }

  /// DFS of columnMaskSubtreeIsValid: a decision node fails when its split
  /// variable lies outside the tree's column mask; leaves always pass. No
  /// ancestor bookkeeping - each node is judged on its own variable alone.
  bool columnMaskSubtreeWalk(int32_t nodeIndex) const {
    const Node& node(at(nodeIndex));
    if (node.isBottom()) return true;
    if (!columnAllowed(static_cast<size_t>(node.rule.variableIndex)))
      return false;
    return columnMaskSubtreeWalk(node.leftChild) &&
           columnMaskSubtreeWalk(node.leftChild + 1);
  }
};

/// A flattened tree as a replay reads it, borrowed. Its spans are built from a
/// pointer and a count: libc++ 14's std::span takes no container.
struct FlatTree {
  std::span<const FlatNode> nodes;
  /// The words of the pooled rules' masks; null where no rule is pooled.
  const std::uint64_t* masks = nullptr;
  /// What a leaf's record has no room for: a linear leaf's slopes, a
  /// function-valued one's block. Empty for a constant leaf.
  std::span<const double> sideChannel = {};
};

/// Returns use(goesRight), goesRight being the row test (rowtest.hpp) that says
/// of a row of \p x whether split \p node of \p tree sends it right: what
/// Tree::withRowTest() is for a live tree. The test reads the tree's masks.
template <typename Columns, typename Use>
decltype(auto) withFlatRowTest(const FlatTree& tree, const FlatNode& node,
                               const Columns& x, Use&& use) {
  BARTCORE_COUNT_PATH(FlatTree, Path::flatRowsParted);
  const bool missingGoesRight = (node.flags & flatMissingGoesRight) != 0;
  return withColumnCells(
    x.column(static_cast<size_t>(node.variable)),
    [&](auto cells) -> decltype(auto) {
      using Cells = decltype(cells);
      const FlatKind kind = flatKindOf(node);
      if (kind == FlatKind::categoricalPooled)
        return withListedTest(
          FlatInPooledCategories<Cells>{cells, tree.masks + node.maskOffset,
                                        64u * node.numMaskWords - 1u,
                                        missingGoesRight},
          use);
      if (kind == FlatKind::categoricalInline)
        return withListedTest(
          FlatInCategories<Cells>{cells, node.mask, missingGoesRight}, use);
      return withListedTest(
        FlatAboveCut<Cells>{cells, Cells::cutFrom(node.value),
                            missingGoesRight},
        use);
    });
}

/// A node of a flattened tree: its place among the nodes and how many leaves
/// come before it, both in pre-order.
struct FlatPlace {
  size_t node = 0;
  size_t leaf = 0;
};

/// Takes \p count rows of \p x down the subtree at \p place, calling
/// atNode(place, rows, count) at each node, leaves among them, with the rows
/// that reach it, none perhaps. \p rows holds their numbers and is reordered,
/// \p spare being room for as many. Returns the place after the subtree.
template <typename Columns, typename AtNode>
FlatPlace routeFlatRowsBelow(const FlatTree& tree, const Columns& x,
                             FlatPlace place, index_t* rows, size_t count,
                             index_t* spare, const AtNode& atNode) {
  const FlatNode& node(tree.nodes[place.node]);
  atNode(place, static_cast<const index_t*>(rows), count);
  if (node.variable == invalidVariable)
    return {place.node + 1, place.leaf + 1};
  const size_t numOnLeft =
    withFlatRowTest(tree, node, x, [&](auto goesRight) {
      return partitionRows(rows, count, goesRight, spare);
    });
  const FlatPlace right =
    routeFlatRowsBelow(tree, x, {place.node + 1, place.leaf}, rows, numOnLeft,
                       spare, atNode);
  return routeFlatRowsBelow(tree, x, right, rows + numOnLeft,
                            count - numOnLeft, spare, atNode);
}

/// Takes the first \p numRows rows of \p x to the leaves of a flattened tree,
/// calling atLeaf(place, rows, count) with those that reach each, a block of
/// rows at a time.
template <typename Columns, typename AtLeaf>
void routeFlatRows(const FlatTree& tree, const Columns& x, size_t numRows,
                   const AtLeaf& atLeaf) {
  forEachRowBlock(0, numRows, [&](index_t* rows, size_t count,
                                  index_t* spare) {
    routeFlatRowsBelow(
      tree, x, {}, rows, count, spare,
      [&](FlatPlace place, const index_t* atNode, size_t numAtNode) {
        if (tree.nodes[place.node].variable == invalidVariable)
          atLeaf(place, atNode, numAtNode);
      });
  });
}

/// Writes how many of the first \p numRows rows of \p x reach each node of a
/// flattened tree, in pre-order.
template <typename Columns>
void countFlatRows(const FlatTree& tree, const Columns& x, size_t numRows,
                   std::uint32_t* counts) {
  std::fill_n(counts, tree.nodes.size(), 0u);
  forEachRowBlock(0, numRows, [&](index_t* rows, size_t count,
                                  index_t* spare) {
    routeFlatRowsBelow(tree, x, {}, rows, count, spare,
                       [&](FlatPlace place, const index_t*, size_t numAtNode) {
      counts[place.node] += static_cast<std::uint32_t>(numAtNode);
    });
  });
}

/// Hands \p combine, one of rowtest.hpp's, each leaf of a flattened tree with
/// constant leaves: its value and the rows of \p x that reach it.
template <typename Columns, typename Combine>
void replayConstantLeaves(const FlatTree& tree, const Columns& x,
                          size_t numRows, const Combine& combine) {
  routeFlatRows(tree, x, numRows,
                [&](FlatPlace leaf, const index_t* rows, size_t count) {
    combine(ConstantFit{tree.nodes[leaf.node].value}, rows, count);
  });
}

/// The columns a leaf takes as covariates, read off a predictor source and
/// standardized by the training constants; a missing one is at the mean, zero.
template <typename Columns>
struct FlatCovariates {
  const Columns& x;
  const size_t* columns;
  const double* means;
  const double* sds;
  size_t count;

  double at(size_t row, size_t j) const {
    const double value = x.column(columns[j]).at(row);
    return isNA(value) ? 0.0 : (value - means[j]) / sds[j];
  }
};

/// replayConstantLeaves() for linear leaves: a row's fit is its leaf's
/// intercept, the record's value, plus the leaf's slopes, covariates.count of
/// them a leaf in pre-order in the side channel, dotted with its covariates.
template <typename Columns, typename Combine>
void replayLinearLeaves(const FlatTree& tree,
                        const FlatCovariates<Columns>& covariates,
                        size_t numRows, const Combine& combine) {
  const size_t numSlopes = covariates.count;
  routeFlatRows(tree, covariates.x, numRows,
                [&](FlatPlace leaf, const index_t* rows, size_t count) {
    const double intercept = tree.nodes[leaf.node].value;
    const double* slopes = tree.sideChannel.data() + leaf.leaf * numSlopes;
    combine([&](size_t row) {
      double fit = intercept;
      for (size_t j = 0; j < numSlopes; ++j)
        fit += slopes[j] * covariates.at(row, j);
      return fit;
    }, rows, count);
  });
}

/// Function-valued leaves' saved side channel holds one variable-length
/// block per leaf in pre-order: [count, constant] when count is zero
/// (over-cap and empty leaves replay a constant), otherwise [count,
/// alpha (count), standardized covariate rows (count x numCovariates,
/// row-major)]. Walks the channel computing each leaf's block offset;
/// false when the counts are malformed or the walk does not consume the
/// channel exactly.
inline bool computeFunctionBlockOffsets(const double* blocks,
                                        size_t blocksLength, size_t numLeaves,
                                        size_t numCovariates,
                                        std::vector<size_t>& offsets) {
  offsets.assign(numLeaves, 0);
  size_t cursor = 0;
  for (size_t b = 0; b < numLeaves; ++b) {
    if (cursor >= blocksLength) return false;
    offsets[b] = cursor;
    double count = blocks[cursor];
    if (!(count >= 0.0) || count != std::floor(count) || count > 1.0e8)
      return false;
    size_t width = count == 0.0
      ? 2
      : 1 + static_cast<size_t>(count) * (1 + numCovariates);
    if (cursor + width > blocksLength) return false;
    cursor += width;
  }
  return cursor == blocksLength;
}

/// replayConstantLeaves() for function-valued leaves: a row's fit is its leaf's
/// conditional mean c(x*)' alpha under the squared-exponential kernel, or the
/// constant of a block of count zero. The arithmetic is the live evaluation's
/// in its order, so a replay's bits are the recorded test fits'. blockOffsets
/// indexes the side channel by leaf (computeFunctionBlockOffsets) and uStar is
/// scratch of covariates.count doubles.
template <typename Columns, typename Combine>
void replayFunctionLeaves(const FlatTree& tree,
                          const FlatCovariates<Columns>& covariates,
                          const double* lengthscales,
                          const size_t* blockOffsets, double* uStar,
                          size_t numRows, const Combine& combine) {
  const size_t numCovariates = covariates.count;
  routeFlatRows(tree, covariates.x, numRows,
                [&](FlatPlace leaf, const index_t* rows, size_t count) {
    const double* block = tree.sideChannel.data() + blockOffsets[leaf.leaf];
    const size_t numMembers = static_cast<size_t>(block[0]);
    if (numMembers == 0) {
      combine(ConstantFit{block[1]}, rows, count);
      return;
    }
    const double* alpha = block + 1;
    const double* members = block + 1 + numMembers;
    combine([&](size_t row) {
      for (size_t j = 0; j < numCovariates; ++j)
        uStar[j] = covariates.at(row, j);
      double fit = 0.0;
      for (size_t r = 0; r < numMembers; ++r) {
        double distanceSq = 0.0;
        for (size_t j = 0; j < numCovariates; ++j) {
          double difference =
            (uStar[j] - members[r * numCovariates + j]) / lengthscales[j];
          distanceSq += difference * difference;
        }
        fit += std::exp(-0.5 * distanceSq) * alpha[r];
      }
      return fit;
    }, rows, count);
  });
}

/// The per-record half of flatSubtreeIsWellFormed: whether split record
/// \p flat names a column of \p data, carries no flag past its missing
/// direction and kind, is tagged as its column splits, and, pooled, holds its
/// words at \p maskCursor within \p numMaskWords, the cursor then moved past
/// them, or, inline, no bit past the column's levels. What its mask sends
/// where is the caller's to judge.
inline bool flatSplitRecordFits(const ColumnStore& data, const FlatNode& flat,
                                size_t numMaskWords, size_t& maskCursor) {
  if (flat.variable < 0 ||
      static_cast<size_t>(flat.variable) >= data.numPredictors ||
      (flat.flags & ~(flatMissingGoesRight | flatKindMask)) != 0)
    return false;
  size_t variable = static_cast<size_t>(flat.variable);
  FlatKind kind = flatKindOf(flat);
  if (kind != expectedFlatKind(data, variable)) return false;
  if (kind == FlatKind::categoricalPooled) {
    size_t numWords = maskWordsForCount(data.categoryCounts[variable]);
    if (flat.maskOffset != maskCursor || maskCursor + numWords > numMaskWords)
      return false;
    maskCursor += numWords;
  } else if (kind == FlatKind::categoricalInline) {
    if ((flat.mask >> data.categoryCounts[variable]) != 0) return false;
  }
  return true;
}

/// Whether a flattened subset rule's mask sends no level right, its words at
/// the record's offset in \p masks for a pooled rule; false for a rule of
/// any other kind.
inline bool flatRuleSendsNoLevel(const FlatNode& flat, const ColumnStore& data,
                                 const std::uint64_t* masks) {
  FlatKind kind = flatKindOf(flat);
  if (kind == FlatKind::categoricalPooled)
    return maskIsZero(masks + flat.maskOffset,
                      maskWordsForCount(data.categoryCounts[
                        static_cast<size_t>(flat.variable)]));
  return kind == FlatKind::categoricalInline && flat.mask == 0;
}

/// Structural well-formedness of a flattened subtree - complete pre-order,
/// variables in range, each node's tag matching its column, categorical
/// masks nonzero and confined to the categories, pooled masks' offsets
/// pre-order sequential within their channel - without the cut-correspondence
/// and gauge conditions live restoration demands (saved trees replay against
/// raw values, so any split value routes). Returns the number of nodes
/// consumed, 0 when malformed.
inline size_t flatSubtreeIsWellFormed(const ColumnStore& data,
                                      const FlatNode* flatNodes,
                                      size_t numNodes, size_t pos,
                                      const std::uint64_t* masks = nullptr,
                                      size_t numMaskWords = 0,
                                      size_t* maskCursor = nullptr) {
  if (pos >= numNodes) return 0;
  const FlatNode& flat(flatNodes[pos]);
  if (flat.variable == invalidVariable) return flat.flags == 0 ? 1 : 0;
  size_t noCursor = 0;
  bool hasChannel = masks != nullptr && maskCursor != nullptr;
  if (!flatSplitRecordFits(data, flat, hasChannel ? numMaskWords : 0,
                           hasChannel ? *maskCursor : noCursor))
    return 0;
  // the mask plus the missing direction must send something right
  if (flatRuleSendsNoLevel(flat, data, masks) &&
      (flat.flags & flatMissingGoesRight) == 0)
    return 0;
  size_t numOnLeft =
    flatSubtreeIsWellFormed(data, flatNodes, numNodes, pos + 1, masks,
                            numMaskWords, maskCursor);
  if (numOnLeft == 0) return 0;
  size_t numOnRight =
    flatSubtreeIsWellFormed(data, flatNodes, numNodes, pos + 1 + numOnLeft,
                            masks, numMaskWords, maskCursor);
  if (numOnRight == 0) return 0;
  return 1 + numOnLeft + numOnRight;
}

inline bool flatTreeIsWellFormed(const ColumnStore& data,
                                 const FlatNode* flatNodes, size_t numNodes,
                                 const std::uint64_t* masks = nullptr,
                                 size_t numMaskWords = 0) {
  size_t maskCursor = 0;
  return numNodes > 0 &&
         flatSubtreeIsWellFormed(data, flatNodes, numNodes, 0, masks,
                                 numMaskWords, &maskCursor) == numNodes &&
         maskCursor == numMaskWords;
}

/// Whether every ordinal split among \p numNodes flat records holds a point
/// of its column's entry in \p cutPoints, compared as the double it is; no
/// tree is built and no store is read. A record that names no column of
/// \p cutPoints or is not tagged ordinal is passed over: its form is
/// flatTreeIsWellFormed's to judge. An ordinal record on a column whose entry
/// is empty holds no point of it.
inline bool flatThresholdsAreOnGrid(
    const FlatNode* flatNodes, size_t numNodes,
    const std::vector<std::vector<double>>& cutPoints) {
  for (size_t i = 0; i < numNodes; ++i) {
    const FlatNode& flat(flatNodes[i]);
    if (flat.variable < 0 ||
        static_cast<size_t>(flat.variable) >= cutPoints.size() ||
        flatKindOf(flat) != FlatKind::ordinal)
      continue;
    const std::vector<double>& cuts(
      cutPoints[static_cast<size_t>(flat.variable)]);
    auto point = std::lower_bound(cuts.begin(), cuts.end(), flat.value);
    if (point == cuts.end() || *point != flat.value) return false;
  }
  return true;
}

/// Whether a flattened subset rule sends no category right and a missing
/// value right, so that the missing value alone is split off. Its direction
/// is its form: sent left the rule would send nothing right, which
/// flatSubtreeIsWellFormed refuses. \p masks is the tree's mask side channel,
/// read only for a pooled rule.
inline bool flatRuleSplitsMissingAlone(const FlatNode& flat,
                                       const ColumnStore& data,
                                       const std::uint64_t* masks) {
  return (flat.flags & flatMissingGoesRight) != 0 &&
         flatRuleSendsNoLevel(flat, data, masks);
}

/// The levels of a store's unordered factors that the grower of a flattened
/// tree never had, as a warm start's caller finds them: by predictor, the
/// codes in ascending order, empty for every other column. A rule on such a
/// column sends them left as it stands, its mask holding no bit for them.
using UnseenCategories = std::vector<std::vector<std::uint32_t>>;

/// What drawFlatMissingDirections draws the unseen levels from: \p levels,
/// and \p blocked, shaped as \p levels and zero on entry and on return,
/// counting by level the rules above a record that send it away.
struct UnseenDraw {
  const UnseenCategories& levels;
  UnseenCategories& blocked;
};

/// Whether bit \p code of a flattened subset rule's mask is set, its words
/// at the record's offset in \p masks for a pooled rule.
inline bool flatMaskTestBit(const FlatNode& flat, const std::uint64_t* masks,
                            std::uint32_t code) {
  if (flatKindOf(flat) == FlatKind::categoricalPooled)
    return maskTestBit(masks + flat.maskOffset, code);
  return ((flat.mask >> code) & 1u) != 0;
}

/// Tree::drawMissingDirections for a well-formed flattened subtree, a saved
/// draw's or a stored state's: the same coins in the same pre-order under the
/// same rule for a subset split out of a missing value's reach, the direction
/// written to the record's flag whatever the kind. A subset rule that splits
/// the missing value alone (flatRuleSplitsMissingAlone) keeps its direction,
/// in reach or out, and takes no coin; the rules beneath it read the
/// direction it holds. No live tree of a column whose flag is down holds
/// such a rule, none surviving an install's merge (Tree::buildFromFlat), so
/// the live draw has no such case.
/// \p masks is the tree's mask side channel, null where it has none.
/// \p onChange is called as onChange(record, flags) with the flags a record
/// held before its direction moved. Returns the number of records the
/// subtree occupies.
///
/// \p unseen, when non-null, names levels the tree was grown without, and
/// each takes its side the same way: after a record's missing side, each of
/// its column's unseen levels in code order that reaches the record under
/// the sides drawn above it goes right with probability one half, its bit
/// written to the record's mask; one that does not reach it is left. No
/// change of an unseen level's bit is reported to \p onChange.
template <typename OnChange>
size_t drawFlatMissingDirections(FlatNode* flatNodes, const ColumnStore& data,
                                 const std::uint8_t* raised, ext_rng* rng,
                                 std::uint32_t* blocked, std::uint64_t* masks,
                                 OnChange& onChange,
                                 UnseenDraw* unseen = nullptr) {
  FlatNode& flat(flatNodes[0]);
  if (flat.variable == invalidVariable) return 1;
  size_t j = static_cast<size_t>(flat.variable);
  bool filters = raised[j] != 0 && data.splitsBySubset(j);
  bool goesRight = false;
  if (filters && flatRuleSplitsMissingAlone(flat, data, masks)) {
    goesRight = true;
  } else if (raised[j] != 0) {
    if (!filters || blocked[j] == 0)
      goesRight = ext_rng_simulateBernoulli(rng, 0.5) == 1;
    if (((flat.flags & flatMissingGoesRight) != 0) != goesRight) {
      onChange(flat, flat.flags);
      flat.flags = static_cast<std::uint8_t>(flat.flags ^ flatMissingGoesRight);
    }
  }
  const std::vector<std::uint32_t>* levels =
    unseen != nullptr ? &unseen->levels[j] : nullptr;
  size_t numUnseen = levels != nullptr ? levels->size() : 0;
  for (size_t k = 0; k < numUnseen; ++k) {
    if (unseen->blocked[j][k] != 0) continue;
    std::uint32_t code = (*levels)[k];
    if (ext_rng_simulateBernoulli(rng, 0.5) != 1) continue;
    if (flatKindOf(flat) == FlatKind::categoricalPooled)
      maskSetBit(masks + flat.maskOffset, code);
    else
      flat.mask |= 1ull << code;
  }
  // entering a side, each unseen level the rule sends to the other is
  // blocked beneath it; leaving, unblocked
  auto block = [&](bool rightSide, bool entering) {
    for (size_t k = 0; k < numUnseen; ++k) {
      if (flatMaskTestBit(flat, masks, (*levels)[k]) == rightSide) continue;
      std::uint32_t& count = unseen->blocked[j][k];
      if (entering)
        ++count;
      else
        --count;
    }
  };
  if (filters && goesRight) ++blocked[j];
  block(false, true);
  size_t numOnLeft =
    drawFlatMissingDirections(flatNodes + 1, data, raised, rng, blocked,
                              masks, onChange, unseen);
  block(false, false);
  if (filters) blocked[j] += goesRight ? -1 : 1;
  block(true, true);
  size_t numOnRight =
    drawFlatMissingDirections(flatNodes + 1 + numOnLeft, data, raised, rng,
                              blocked, masks, onChange, unseen);
  block(true, false);
  if (filters && !goesRight) --blocked[j];
  return 1 + numOnLeft + numOnRight;
}

/// Number of records a well-formed flattened subtree occupies.
inline size_t flatSubtreeLength(const FlatNode* flatNodes) {
  if (flatNodes[0].variable == invalidVariable) return 1;
  size_t numOnLeft = flatSubtreeLength(flatNodes + 1);
  return 1 + numOnLeft + flatSubtreeLength(flatNodes + 1 + numOnLeft);
}

/// The walk over one flattened tree that cutBackFlatTree and
/// flatTreeContradictsMissingRecord read: where each record's subtree ends,
/// its parent, and how this store's rows route through the splits it can
/// read.
class FlatTreeCutBack {
public:
  FlatTreeCutBack(const ColumnStore& data, const std::vector<FlatNode>& tree,
                  const std::vector<std::uint64_t>* masks)
    : data_(data), tree_(tree),
      masks_(masks != nullptr ? masks->data() : nullptr),
      numMaskWords_(masks != nullptr ? masks->size() : 0),
      end_(tree.size(), 0), parent_(tree.size(), noParent),
      splitIndex_(tree.size(), 0), leaf_(tree.size(), 0) {}

  /// Whether the records form one tree whose every split is unplaced or
  /// passes flatSplitRecordFits, pooled words at the running pre-order
  /// offset and every word read.
  bool walk() {
    size_t maskCursor = 0;
    return !tree_.empty() && place(0, noParent, maskCursor) == tree_.size() &&
           maskCursor == numMaskWords_;
  }
  size_t numLeaves() const { return numLeaves_; }

  /// Whether the subset split at \p pos sends every level its grower could
  /// have routed to it one way, under the splits above it: the levels
  /// \p unseen (null for none) does not name, and the missing position where
  /// this store's column can hold a missing value whose side the grower
  /// drew, its column not one \p raised marks. A mask with a level outside
  /// that set is not one-sided: it is not the grower's, and the build
  /// refuses it. Nor is a rule on a column \p raised marks that splits the
  /// missing value alone, which keeps its direction
  /// (drawFlatMissingDirections). Requires walk() and placed splits above.
  bool isOneSided(size_t pos, const std::uint8_t* raised,
                  const UnseenCategories* unseen) const {
    const FlatNode& flat(tree_[pos]);
    size_t j = static_cast<size_t>(flat.variable);
    bool drawn = raised != nullptr && raised[j] != 0;
    if (drawn && flatRuleSplitsMissingAlone(flat, data_, masks_)) return false;
    std::uint32_t numLevels = data_.categoryCounts[j];
    size_t numWords = maskWordsForCount(numLevels);
    std::uint32_t missingBit = data_.columnIsPooled(j) ? numLevels
                                                       : naCategory;
    std::vector<std::uint64_t> reach(numWords, 0), sides(numWords);
    for (std::uint32_t c = 0; c < numLevels; ++c) maskSetBit(reach.data(), c);
    if (unseen != nullptr)
      for (std::uint32_t c : (*unseen)[j]) maskClearBit(reach.data(), c);
    if (data_.hasMissing[j] != 0 && !drawn)
      maskSetBit(reach.data(), missingBit);
    for (size_t child = pos, above = parent_[pos]; above != noParent;
         child = above, above = parent_[above]) {
      if (tree_[above].variable != flat.variable) continue;
      directions(above, sides.data());
      bool right = child != above + 1;
      for (size_t w = 0; w < numWords; ++w)
        reach[w] &= right ? sides[w] : ~sides[w];
    }
    directions(pos, sides.data());
    bool anyRight = false, allRight = true;
    for (size_t w = 0; w < numWords; ++w) {
      std::uint64_t levels = sides[w];
      if (w == missingBit / 64)
        levels &= ~(std::uint64_t(1) << (missingBit % 64));
      if ((levels & ~reach[w]) != 0) return false;
      anyRight = anyRight || (sides[w] & reach[w]) != 0;
      allRight = allRight && (reach[w] & ~sides[w]) == 0;
    }
    return !anyRight || allRight;
  }

  /// Adds row \p row's weight \p weight to \p leafWeights, by record, at the
  /// leaves it reaches from record \p pos: through a placed split by the
  /// side its code takes, through an unplaced one by halves to both.
  void spread(size_t pos, size_t row, double weight,
              std::vector<double>& leafWeights) const {
    while (tree_[pos].variable != invalidVariable) {
      if (tree_[pos].variable == unplacedVariable) {
        spread(pos + 1, row, 0.5 * weight, leafWeights);
        weight *= 0.5;
        pos = end_[pos + 1];
      } else {
        pos = goesRight(pos, row) ? end_[pos + 1] : pos + 1;
      }
    }
    leafWeights[pos] += weight;
  }

  /// The record row \p row reaches from the root before it meets a leaf or
  /// a record \p stop marks.
  size_t route(size_t row, const std::vector<std::uint8_t>& stop) const {
    size_t pos = 0;
    while (tree_[pos].variable != invalidVariable && stop[pos] == 0)
      pos = goesRight(pos, row) ? end_[pos + 1] : pos + 1;
    return pos;
  }

  size_t end(size_t pos) const { return end_[pos]; }
  size_t leaf(size_t pos) const { return leaf_[pos]; }

private:
  static constexpr size_t noParent = static_cast<size_t>(-1);

  size_t place(size_t pos, size_t parent, size_t& maskCursor) {
    if (pos >= tree_.size()) return 0;
    const FlatNode& flat(tree_[pos]);
    parent_[pos] = parent;
    if (flat.variable == invalidVariable) {
      leaf_[pos] = numLeaves_++;
      return end_[pos] = pos + 1;
    }
    if (flat.variable != unplacedVariable) {
      if (!flatSplitRecordFits(data_, flat, numMaskWords_, maskCursor))
        return 0;
      if (flatKindOf(flat) == FlatKind::ordinal) {
        // a value off the grid, a donor's recorded on other points, routes
        // the rows of the interval holding it left and every row left past
        // the last point: an approximation of the move the install makes
        const std::vector<double>& cuts(
          data_.cutPoints[static_cast<size_t>(flat.variable)]);
        splitIndex_[pos] = static_cast<std::uint32_t>(
          std::lower_bound(cuts.begin(), cuts.end(), flat.value) -
          cuts.begin());
      }
    }
    size_t middle = place(pos + 1, pos, maskCursor);
    if (middle == 0) return 0;
    size_t last = place(middle, pos, maskCursor);
    return end_[pos] = last;
  }

  /// The subset split at \p pos as a mask of its column's width, the missing
  /// position included.
  void directions(size_t pos, std::uint64_t* out) const {
    const FlatNode& flat(tree_[pos]);
    size_t j = static_cast<size_t>(flat.variable);
    std::uint32_t numLevels = data_.categoryCounts[j];
    if (flatKindOf(flat) == FlatKind::categoricalPooled) {
      std::memcpy(out, masks_ + flat.maskOffset,
                  maskWordsForCount(numLevels) * sizeof(std::uint64_t));
      if ((flat.flags & flatMissingGoesRight) != 0)
        maskSetBit(out, numLevels);
    } else {
      out[0] = flat.mask | ((flat.flags & flatMissingGoesRight) != 0
                              ? Rule::missingDirectionBit : 0);
    }
  }

  bool goesRight(size_t pos, size_t row) const {
    const FlatNode& flat(tree_[pos]);
    size_t j = static_cast<size_t>(flat.variable);
    xint_t code = data_.codeAt(j, row);
    bool missingRight = (flat.flags & flatMissingGoesRight) != 0;
    if (data_.splitsBySubset(j)) {
      std::uint32_t numLevels = data_.categoryCounts[j];
      return code == missingCategoryCode(numLevels)
        ? missingRight : flatMaskTestBit(flat, masks_, code);
    }
    return code == naCode ? missingRight : code > splitIndex_[pos];
  }

  const ColumnStore& data_;
  const std::vector<FlatNode>& tree_;
  const std::uint64_t* masks_;
  size_t numMaskWords_;
  std::vector<size_t> end_, parent_;
  std::vector<std::uint32_t> splitIndex_;
  std::vector<size_t> leaf_;
  size_t numLeaves_ = 0;
};

/// Whether flattened tree \p tree holds a subset split that sends every
/// level reaching it one way (FlatTreeCutBack::isOneSided, no side drawn and
/// no level unseen) on a column that has never held a missing value in
/// \p data and that \p missingColumns, a state's record by predictor
/// (SamplerStateData::missingColumns), says could hold none where the tree
/// was drawn. There the split has no missing value to have split off, and
/// the tree contradicts the record; where the record says the column could
/// hold one, the build takes the split and the caller's collapse merges it.
/// \p missingColumns holds an entry per predictor of \p data, which the
/// caller ensures (Sampler::setState checks the record's length first).
/// \p masks is the tree's mask channel, null where it has none. A tree
/// walk() cannot read is passed over, for the build to refuse.
inline bool flatTreeContradictsMissingRecord(
    const ColumnStore& data, const std::vector<FlatNode>& tree,
    const std::vector<std::uint64_t>* masks,
    const std::uint8_t* missingColumns) {
  FlatTreeCutBack walked(data, tree, masks);
  if (!walked.walk()) return false;
  for (size_t pos = 0; pos < tree.size(); ++pos) {
    if (tree[pos].variable < 0) continue;
    size_t j = static_cast<size_t>(tree[pos].variable);
    if (data.splitsBySubset(j) && data.hasMissing[j] == 0 &&
        missingColumns[j] == 0 && walked.isOneSided(pos, nullptr, nullptr))
      return true;
  }
  return false;
}

/// A warm start's cut back of a donor's flattened tree, as read or as its
/// caller relabeled it onto this store's columns: each topmost split that is
/// unplaced (unplacedVariable) or sends one way every level its grower could
/// have routed to it (FlatTreeCutBack::isOneSided) becomes one leaf, and
/// everything beneath it goes. The leaf holds mergeLeafParameters' mean of
/// the leaves beneath, each weighing the rows of this store that reach it, a
/// row taking both sides of an unplaced split at half its weight each and
/// the side its code takes of any other; \p weights holds a weight per row,
/// null for unit weights. The coordinates are the leaf's value and then,
/// where \p slopes is non-null, its \p numSlopes slopes, held in \p slopes
/// one block a leaf in pre-order. \p masks is the tree's pooled mask channel,
/// null where it has none; the words of the splits that go leave it and the
/// rest take the running offsets again. \p raised and \p unseen (null for
/// none) name the missing sides and the levels the grower never had, whose
/// sides are drawn later (drawFlatMissingDirections) and so judge no split
/// one-sided. Returns whether a split was cut; a tree that is not one walk()
/// reads, or whose slopes are not a block a leaf, is left as it was for the
/// build to refuse.
template <typename Merge = ArithmeticMerge>
bool cutBackFlatTree(const ColumnStore& data, const double* weights,
                     std::vector<FlatNode>& tree, std::vector<double>* slopes,
                     size_t numSlopes, std::vector<std::uint64_t>* masks,
                     const std::uint8_t* raised,
                     const UnseenCategories* unseen) {
  FlatTreeCutBack cutBack(data, tree, masks);
  if (!cutBack.walk()) return false;
  if (slopes != nullptr && slopes->size() != cutBack.numLeaves() * numSlopes)
    return false;
  size_t numNodes = tree.size();
  std::vector<std::uint8_t> top(numNodes, 0);
  bool any = false;
  for (size_t pos = 0; pos < numNodes;) {
    const FlatNode& flat(tree[pos]);
    if (flat.variable == unplacedVariable ||
        (flat.variable >= 0 &&
         data.splitsBySubset(static_cast<size_t>(flat.variable)) &&
         cutBack.isOneSided(pos, raised, unseen))) {
      top[pos] = 1;
      any = true;
      pos = cutBack.end(pos);
    } else {
      ++pos;
    }
  }
  if (!any) return false;

  std::vector<double> leafWeights(numNodes, 0.0);
  for (size_t row = 0; row < data.numObservations; ++row) {
    double weight = weights == nullptr ? 1.0 : weights[row];
    size_t pos = cutBack.route(row, top);
    if (top[pos] != 0) cutBack.spread(pos, row, weight, leafWeights);
  }

  size_t stride = slopes != nullptr ? 1 + numSlopes : 1;
  std::vector<FlatNode> cutTree;
  std::vector<double> cutSlopes;
  std::vector<std::uint64_t> cutMasks;
  std::vector<size_t> leaves;
  std::vector<double> merged(stride);
  auto coordinate = [&](size_t pos, size_t k) {
    return k == 0 ? tree[pos].value
                  : (*slopes)[cutBack.leaf(pos) * numSlopes + k - 1];
  };
  for (size_t pos = 0; pos < numNodes;) {
    FlatNode flat(tree[pos]);
    if (top[pos] == 0) {
      if (flat.variable == invalidVariable && slopes != nullptr)
        for (size_t k = 1; k < stride; ++k)
          cutSlopes.push_back(coordinate(pos, k));
      if (flatKindOf(flat) == FlatKind::categoricalPooled) {
        size_t numWords = maskWordsForCount(
          data.categoryCounts[static_cast<size_t>(flat.variable)]);
        const std::uint64_t* words = masks->data() + flat.maskOffset;
        flat.maskOffset = cutMasks.size();
        cutMasks.insert(cutMasks.end(), words, words + numWords);
      }
      cutTree.push_back(flat);
      ++pos;
      continue;
    }
    leaves.clear();
    for (size_t below = pos; below < cutBack.end(pos); ++below)
      if (tree[below].variable == invalidVariable) leaves.push_back(below);
    mergeLeafParameters<Merge>(
      leaves.size(), [&](size_t l) { return leafWeights[leaves[l]]; },
      [&](size_t l, size_t k) { return coordinate(leaves[l], k); }, stride,
      merged.data());
    FlatNode leaf;
    leaf.value = merged[0];
    cutSlopes.insert(cutSlopes.end(), merged.begin() + 1, merged.end());
    cutTree.push_back(leaf);
    pos = cutBack.end(pos);
  }
  tree.swap(cutTree);
  if (slopes != nullptr) slopes->swap(cutSlopes);
  if (masks != nullptr) masks->swap(cutMasks);
  return true;
}

/// Info dump of a flattened (saved) tree; the output format is R-visible and
/// pinned by tests: no occupancy or availability, ordinal splits by value,
/// leaf predictions on the internal scale. slopes, when non-null, holds
/// numSlopes per leaf in pre-order (vector-parameter leaves); leafOffset
/// counts the leaves consumed before this subtree.
inline void printFlatSubtree(const ColumnStore& data, const FlatNode* flatNodes,
                             int indentation, size_t depth = 0,
                             const double* slopes = nullptr,
                             size_t numSlopes = 0, size_t leafOffset = 0,
                             const std::uint64_t* masks = nullptr) {
  const FlatNode& flat(flatNodes[0]);
  bool isBottom = flat.variable == invalidVariable;

  size_t numOnLeft = 0;
  bool childrenAreBottom = false;
  if (!isBottom) {
    numOnLeft = flatSubtreeLength(flatNodes + 1);
    childrenAreBottom =
      flatNodes[1].variable == invalidVariable &&
      flatNodes[1 + numOnLeft].variable == invalidVariable;
  }

  ext_printf("%*s", indentation + static_cast<int>(depth), "");
  ext_printf("TBN: %u%u%u ", depth == 0 ? 1u : 0u, isBottom ? 1u : 0u,
             childrenAreBottom ? 1u : 0u);
  if (!isBottom) {
    ext_printf(" var: %d ", flat.variable + 1);
    if (data.splitsBySubset(static_cast<size_t>(flat.variable))) {
      ext_printf("CATRule: ");
      std::uint32_t numCats =
        data.categoryCounts[static_cast<size_t>(flat.variable)];
      if (flatKindOf(flat) == FlatKind::categoricalPooled) {
        const std::uint64_t* directions = masks + flat.maskOffset;
        for (std::uint32_t i = 0; i < numCats; ++i)
          ext_printf(" %u", maskTestBit(directions, i) ? 1u : 0u);
      } else {
        for (std::uint32_t i = 0; i < numCats; ++i)
          ext_printf(" %u", static_cast<unsigned int>((flat.mask >> i) & 1));
      }
    } else {
      ext_printf("ORDRule: %f",
                 flat.value +
                   (data.types[static_cast<size_t>(flat.variable)] ==
                        ColumnKind::orderedFactor
                      ? 1.0 : 0.0));
    }
    if (data.hasMissing[static_cast<size_t>(flat.variable)])
      ext_printf(" NA: %c",
                 (flat.flags & flatMissingGoesRight) != 0 ? 'R' : 'L');
    ext_printf("\n");
    printFlatSubtree(data, flatNodes + 1, indentation, depth + 1, slopes,
                     numSlopes, leafOffset, masks);
    printFlatSubtree(data, flatNodes + 1 + numOnLeft, indentation, depth + 1,
                     slopes, numSlopes, leafOffset + (numOnLeft + 1) / 2,
                     masks);
  } else {
    ext_printf(" pred: %f", flat.value);
    if (slopes != nullptr && numSlopes > 0) {
      ext_printf(" b:");
      for (size_t j = 0; j < numSlopes; ++j)
        ext_printf(" %f", slopes[leafOffset * numSlopes + j]);
    }
    ext_printf("\n");
  }
}

}  // namespace bartcore

#endif  // BARTCORE_TREE_HPP
