#ifndef BARTCORE_ROWTEST_HPP
#define BARTCORE_ROWTEST_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <utility>

#include "compiler.hpp"
#include "data.hpp"

/// \file
/// Which side of a split a row goes to, the loop that moves the rows there, and
/// what is done with the rows a tree has taken to a leaf.
///
/// A row test is a small object called with a row number that says whether its
/// rule sends the row right. There is one a kind of rule, over either storage
/// of a column's codes, so a loop over rows takes the test as a template
/// argument and is written once. Tree::withRowTest() makes the test of a rule
/// and withFlatRowTest() (tree.hpp) that of a flattened tree's node;
/// partitionRows() is the loop that moves rows, forEachRowBlock() hands a tree
/// the rows to route, and Add, Multiply and RecordLeaf take a leaf's.

namespace bartcore {

// ---- a column's codes ------------------------------------------------------

/// The codes of a densely stored column. Valid while the column is.
struct DenseCodes {
  /// Whether partitionRows() reads these a block at a time.
  static constexpr bool readInBlocks = true;

  const xint_t* codes;

  BARTCORE_ALWAYS_INLINE xint_t at(std::size_t i) const { return codes[i]; }
};

/// The codes of a rank-stored sparse column. Valid while the column is.
///
/// Nearly every row holds the column's one common code, so the side a row goes
/// to is seldom mispredicted and a block's notes cost more than they save.
struct RankedCodes {
  static constexpr bool readInBlocks = false;

  const SparseColumnData* column;

  BARTCORE_ALWAYS_INLINE xint_t at(std::size_t i) const {
    return column->at(i);
  }
};

/// Returns use(codes), codes being the object that reads \p variable's codes in
/// \p block, a store's training or test rows, as they are stored. The storage is
/// a type to use, so a loop inside it looks the storage up once and not once a
/// row.
template <typename Use>
decltype(auto) withColumnCodes(const CodeBlock& block, std::size_t variable,
                               Use&& use) {
  if (block.columnIsSparse(variable))
    return use(RankedCodes{&block.sparseColumn(variable)});
  return use(DenseCodes{block.column(variable)});
}

// ---- a column's raw cells --------------------------------------------------
//
// Three things are asked of a cell - whether it is missing, which category it
// is, whether it is at or under a cut - and each kind answers in the type the
// column is stored in, so no cell is converted to be compared.

/// The cells of a column of doubles, a category being its code and NaN missing.
template <typename Reader>
struct DoubleCells {
  static constexpr bool readInBlocks = Reader::readInBlocks;
  using Cut = double;

  Reader column;

  BARTCORE_ALWAYS_INLINE double at(std::size_t i) const {
    return column.at(i);
  }
  static bool missing(double cell) { return isNA(cell); }
  static std::uint32_t category(double cell) {
    return static_cast<std::uint32_t>(cell);
  }
  static Cut cutFrom(double value) { return value; }
  static bool atOrUnderCut(double cell, Cut cut) { return cell <= cut; }
};

/// The same over int32 level codes, naDenseCode missing. The cut is the largest
/// code the value admits.
struct CodeCells {
  static constexpr bool readInBlocks = true;
  using Cut = std::int64_t;

  const std::int32_t* codes;

  BARTCORE_ALWAYS_INLINE std::int32_t at(std::size_t i) const {
    return codes[i];
  }
  static bool missing(std::int32_t cell) { return cell == naDenseCode; }
  static std::uint32_t category(std::int32_t cell) {
    return static_cast<std::uint32_t>(cell);
  }
  static Cut cutFrom(double value) { return codeThresholdBelow(value); }
  static bool atOrUnderCut(std::int32_t cell, Cut cut) { return cell <= cut; }
};

/// Returns use(cells), cells being the object that reads \p column's cells as
/// they are stored: withColumnCodes() for predictors that are not in a store.
template <typename Use>
decltype(auto) withColumnCells(const DenseColumnReader& column, Use&& use) {
  return use(DoubleCells<DenseColumnReader>{column});
}
template <typename Use>
decltype(auto) withColumnCells(const PredictorSourceColumnReader& column,
                               Use&& use) {
  if (column.dense.codes != nullptr) return use(CodeCells{column.dense.codes});
  if (column.sparse != nullptr)
    return use(DoubleCells<SparseColumnReader>{{column.sparse}});
  return use(DoubleCells<DenseColumnReader>{{column.dense.values}});
}

// ---- the row tests of a tree -----------------------------------------------

/// Whether bit \p bit is set in a mask of several words, bit b being bit b % 64
/// of word b / 64.
inline bool maskTestBit(const std::uint64_t* words, std::uint32_t bit) {
  return ((words[bit >> 6] >> (bit & 63u)) & 1u) != 0;
}

/// Right of a cut, a missing row included: naCode is above every cut.
template <typename Codes>
struct AboveCut {
  static constexpr bool readInBlocks = Codes::readInBlocks;

  Codes codes;
  xint_t cut;

  BARTCORE_ALWAYS_INLINE bool operator()(std::size_t i) const {
    return codes.at(i) > cut;
  }
};

/// Right of a cut, a missing row left. One added to both sides wraps naCode to
/// 0 and keeps every other code's order, so the test is one comparison still.
template <typename Codes>
struct AboveCutMissingLeft {
  static constexpr bool readInBlocks = Codes::readInBlocks;

  Codes codes;
  xint_t cut;

  BARTCORE_ALWAYS_INLINE bool operator()(std::size_t i) const {
    return static_cast<xint_t>(codes.at(i) + 1) > static_cast<xint_t>(cut + 1);
  }
};

/// In the categories of a mask of one word, whose last bit is the missing
/// category's. For a column whose rules hold their mask inline
/// (ColumnStore::columnIsPooled): its codes are all below 64.
template <typename Codes>
struct InCategories {
  static constexpr bool readInBlocks = Codes::readInBlocks;

  Codes codes;
  std::uint64_t mask;

  BARTCORE_ALWAYS_INLINE bool operator()(std::size_t i) const {
    return ((mask >> codes.at(i)) & 1u) != 0;
  }
};

/// In the categories of a mask of several words, the missing category among
/// them. The words are the tree's and must outlive the test.
template <typename Codes>
struct InPooledCategories {
  static constexpr bool readInBlocks = Codes::readInBlocks;

  Codes codes;
  const std::uint64_t* mask;

  BARTCORE_ALWAYS_INLINE bool operator()(std::size_t i) const {
    return maskTestBit(mask, codes.at(i));
  }
};

// ---- the row tests of a flattened tree -------------------------------------
//
// A flattened tree is taken over rows it was not grown on, so its tests read
// raw cells and not codes: a missing cell is asked about first, NaN being above
// no cut, and goes where the node says.

/// Right of a cut, the cut being the value the grid held there.
template <typename Cells>
struct FlatAboveCut {
  static constexpr bool readInBlocks = Cells::readInBlocks;

  Cells cells;
  typename Cells::Cut cut;
  bool missingGoesRight;

  BARTCORE_ALWAYS_INLINE bool operator()(std::size_t i) const {
    const auto cell = cells.at(i);
    return Cells::missing(cell) ? missingGoesRight
                                : !Cells::atOrUnderCut(cell, cut);
  }
};

/// In the categories of a mask of one word. A code past the word is read modulo
/// its size, so any code has an answer.
template <typename Cells>
struct FlatInCategories {
  static constexpr bool readInBlocks = Cells::readInBlocks;

  Cells cells;
  std::uint64_t mask;
  bool missingGoesRight;

  BARTCORE_ALWAYS_INLINE bool operator()(std::size_t i) const {
    const auto cell = cells.at(i);
    return Cells::missing(cell)
      ? missingGoesRight
      : ((mask >> (Cells::category(cell) & 63u)) & 1u) != 0;
  }
};

/// In the categories of a mask of several words, lastCode being the last they
/// have a bit for. A code past it is read as it. The words are the tree's and
/// must outlive the test.
template <typename Cells>
struct FlatInPooledCategories {
  static constexpr bool readInBlocks = Cells::readInBlocks;

  Cells cells;
  const std::uint64_t* mask;
  std::uint32_t lastCode;
  bool missingGoesRight;

  BARTCORE_ALWAYS_INLINE bool operator()(std::size_t i) const {
    const auto cell = cells.at(i);
    return Cells::missing(cell)
      ? missingGoesRight
      : maskTestBit(mask, std::min(Cells::category(cell), lastCode));
  }
};

// ---- every row test --------------------------------------------------------

/// Every row test there is. withListedTest() passes no other, and the tests
/// hold partitionRows() to the plain loop for each of these.
using RowTests =
  std::tuple<AboveCut<DenseCodes>, AboveCut<RankedCodes>,
             AboveCutMissingLeft<DenseCodes>, AboveCutMissingLeft<RankedCodes>,
             InCategories<DenseCodes>, InCategories<RankedCodes>,
             InPooledCategories<DenseCodes>, InPooledCategories<RankedCodes>,
             FlatAboveCut<DoubleCells<DenseColumnReader>>,
             FlatAboveCut<DoubleCells<SparseColumnReader>>,
             FlatAboveCut<CodeCells>,
             FlatInCategories<DoubleCells<DenseColumnReader>>,
             FlatInCategories<DoubleCells<SparseColumnReader>>,
             FlatInCategories<CodeCells>,
             FlatInPooledCategories<DoubleCells<DenseColumnReader>>,
             FlatInPooledCategories<DoubleCells<SparseColumnReader>>,
             FlatInPooledCategories<CodeCells>>;

template <typename Test, typename Tests>
constexpr bool isOneOf = false;
template <typename Test, typename... Tests>
constexpr bool isOneOf<Test, std::tuple<Tests...>> =
  (std::is_same_v<Test, Tests> || ...);

/// Returns use(test). Whatever picks a rule's test passes it through here, so a
/// test RowTests does not list, which no test would cover, does not compile.
template <typename Test, typename Use>
decltype(auto) withListedTest(const Test& test, Use&& use) {
  static_assert(isOneOf<Test, RowTests>,
                "a row test must be listed in RowTests");
  return use(test);
}

// ---- the loop that moves rows ----------------------------------------------

/// The rows partitionRows() has read from one end of its span, and which of
/// them belong at the other end.
template <std::size_t Width>
struct MisplacedRows {
  static_assert(Width <= 256, "an offset is held in a byte");

  std::uint8_t offsets[Width];  ///< from the end, in the order met
  std::size_t next = 0;         ///< the first in offsets not yet swapped
  std::size_t count = 0;        ///< how many are not yet swapped
  std::size_t numRows = 0;      ///< the rows read; 0 once all are in place

  /// Reads \p n rows, isMisplaced(k) saying whether the k-th from the end is.
  /// Every offset is written and the count alone depends on the row, so there
  /// is no branch to mispredict.
  template <typename IsMisplaced>
  BARTCORE_ALWAYS_INLINE void read(std::size_t n,
                                   const IsMisplaced& isMisplaced) {
    std::size_t numMisplaced = 0;
    for (std::size_t k = 0; k < n; ++k) {
      offsets[numMisplaced] = static_cast<std::uint8_t>(k);
      numMisplaced += isMisplaced(k) ? 1 : 0;
    }
    next = 0;
    count = numMisplaced;
    numRows = n;
  }

  /// Takes \p n misplaced rows as swapped and returns how far the end moves:
  /// past the rows read, once none of them is misplaced.
  std::size_t release(std::size_t n) {
    next += n;
    count -= n;
    return count == 0 ? std::exchange(numRows, 0) : 0;
  }
};

/// The rows partitionRows() reads from an end at a time.
constexpr std::size_t partitionBlock = 64;

/// Moves the rows \p goesRight sends right behind those it sends left and
/// returns how many went left.
///
/// The k-th row from the left that belongs right changes places with the k-th
/// from the right that belongs left, up to where the two meet. The order the
/// rows are left in is the order a leaf's sums are taken in, so this pairing
/// is part of the draws: neither the block nor the choice between the two
/// loops below may move a row.
template <std::size_t Block = partitionBlock, typename Test>
std::size_t partitionRows(index_t* rows, std::size_t length,
                          const Test goesRight) {
  // rows outside [lo, hi) are in place
  std::size_t lo = 0, hi = length;

  if constexpr (Test::readInBlocks) {
    MisplacedRows<Block> left, right;
    // An end is read again once its rows are in place. The last rows are split
    // between the ends where both need some.
    while (std::size_t unread = hi - lo - left.numRows - right.numRows) {
      if (left.count == 0) {
        const bool bothEnds = right.count == 0 && unread < 2 * Block;
        const std::size_t n = std::min(Block, bothEnds ? unread / 2 : unread);
        left.read(n, [&](std::size_t k) BARTCORE_ALWAYS_INLINE {
          return goesRight(rows[lo + k]);
        });
        unread -= n;
      }
      if (right.count == 0)
        right.read(std::min(Block, unread),
                   [&](std::size_t k) BARTCORE_ALWAYS_INLINE {
                     return !goesRight(rows[hi - 1 - k]);
                   });
      const std::size_t numSwaps = std::min(left.count, right.count);
      for (std::size_t k = 0; k < numSwaps; ++k)
        std::swap(rows[lo + left.offsets[left.next + k]],
                  rows[hi - 1 - right.offsets[right.next + k]]);
      lo += left.release(numSwaps);
      hi -= right.release(numSwaps);
    }
    // One end may hold misplaced rows the other has none for. The rows before
    // the first of them are in place.
    if (left.count != 0) lo += left.offsets[left.next];
    if (right.count != 0) hi -= right.offsets[right.next];
  }

  while (true) {
    while (lo < hi && !goesRight(rows[lo])) ++lo;
    while (lo < hi && goesRight(rows[hi - 1])) --hi;
    if (hi - lo < 2) return lo;
    std::swap(rows[lo++], rows[--hi]);
  }
}

/// The rows forEachRowBlock() hands over at a time: enough that a block's rows
/// fill the leaves of a tree, few enough that their numbers and one column's
/// codes stay in the nearest cache.
constexpr std::size_t routeBlock = 4096;

/// Calls take(rows, count) for the rows of [begin, end) in order, a block at a
/// time, rows holding a block's row numbers for take to reorder as it likes.
template <typename Take>
void forEachRowBlock(std::size_t begin, std::size_t end, const Take& take) {
  index_t rows[routeBlock];
  while (begin < end) {
    const std::size_t count = std::min(routeBlock, end - begin);
    std::iota(rows, rows + count, static_cast<index_t>(begin));
    take(rows, count);
    begin += count;
  }
}

// ---- what is done with a leaf's rows ---------------------------------------

/// Adds a fit into the slot of each of a set of rows, as a replay hands a leaf's
/// over. The fit is called with a row, so a leaf's one value and a fit that
/// differs by row take the same loop. Rows are independent: any order and any
/// split of them give the same sums.
struct Add {
  double* out;

  template <typename Fit>
  void operator()(const Fit& fit, const index_t* rows,
                  std::size_t count) const {
    for (std::size_t k = 0; k < count; ++k) out[rows[k]] += fit(rows[k]);
  }
};

/// The same, the fit multiplied in: a variance factor.
struct Multiply {
  double* out;

  template <typename Fit>
  void operator()(const Fit& fit, const index_t* rows,
                  std::size_t count) const {
    for (std::size_t k = 0; k < count; ++k) out[rows[k]] *= fit(rows[k]);
  }
};

/// Writes the leaf each of a set of rows reached, as Tree::routeRows() hands a
/// leaf's over.
struct RecordLeaf {
  std::uint32_t* leafOf;

  void operator()(std::int32_t leaf, const index_t* rows,
                  std::size_t count) const {
    for (std::size_t k = 0; k < count; ++k)
      leafOf[rows[k]] = static_cast<std::uint32_t>(leaf);
  }
};

// ---- the order a move leaves its rows in -----------------------------------

/// Whether a split on \p variable that a move makes at the root starts from the
/// rows in ascending order, where every other split starts from the order its
/// node holds. The order the children are left in follows, and with it the
/// draws, so a kind of column cannot change sides without moving them.
inline bool rootSplitsInRowOrder(const ColumnStore& data,
                                 std::size_t variable) {
  return !data.columnIsSparse(variable) && !data.splitsBySubset(variable) &&
         !data.hasMissing[variable];
}

}  // namespace bartcore

#endif  // BARTCORE_ROWTEST_HPP
