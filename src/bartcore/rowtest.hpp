#ifndef BARTCORE_ROWTEST_HPP
#define BARTCORE_ROWTEST_HPP

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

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
  const xint_t* codes;

  BARTCORE_ALWAYS_INLINE xint_t at(std::size_t i) const { return codes[i]; }
};

/// The codes of a rank-stored sparse column. Valid while the column is.
struct RankedCodes {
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

namespace detail {

/// partitionRows() of rows rowAt(0) to rowAt(count - 1), which may lie in
/// \p rows.
///
/// Every row is written to both sides and the counts alone depend on where it
/// goes, so there is no branch to mispredict.
template <typename RowAt, typename Test>
BARTCORE_ALWAYS_INLINE inline std::size_t
partitionRowsAt(const RowAt& rowAt, index_t* rows, std::size_t count,
                const Test& goesRight, index_t* spare) {
  std::size_t numOnLeft = 0;
  for (std::size_t m = 0; m < count; ++m) {
    const index_t row = rowAt(m);
    rows[numOnLeft] = row;
    spare[m - numOnLeft] = row;
    numOnLeft += goesRight(row) ? 0 : 1;
  }
  std::copy_n(spare, count - numOnLeft, rows + numOnLeft);
  return numOnLeft;
}

}  // namespace detail

/// Moves the rows \p goesRight sends right behind those it sends left and
/// returns how many went left. Each side keeps the order it had, so rows that
/// ascend leave two lists that do. \p spare has room for \p count rows and
/// holds nothing after.
template <typename Test>
std::size_t partitionRows(index_t* rows, std::size_t count,
                          const Test goesRight, index_t* spare) {
  return detail::partitionRowsAt(
    [rows](std::size_t m) BARTCORE_ALWAYS_INLINE { return rows[m]; }, rows,
    count, goesRight, spare);
}

/// partitionRows() of rows 0 to \p count - 1 in order, whatever \p rows holds
/// before.
template <typename Test>
std::size_t partitionAllRows(index_t* rows, std::size_t count,
                             const Test goesRight, index_t* spare) {
  return detail::partitionRowsAt(
    [](std::size_t m) BARTCORE_ALWAYS_INLINE {
      return static_cast<index_t>(m);
    },
    rows, count, goesRight, spare);
}

/// What the trees of a chain lend one another to move their rows with: room for
/// a list of every row, and a bit a row. Neither holds anything between calls.
class RowScratch {
public:
  /// Room for trees over \p numRows rows.
  explicit RowScratch(std::size_t numRows) { resize(numRows); }

  /// Makes room for trees over \p numRows rows instead.
  void resize(std::size_t numRows) {
    spare_.resize(numRows);
    marks_.assign((numRows + 63) / 64, 0);
  }

  std::size_t numRows() const { return spare_.size(); }

  index_t* spare() { return spare_.data(); }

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
      assert(rows[m] < spare_.size());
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

  std::vector<index_t> spare_;
  std::vector<std::uint64_t> marks_;
};

/// The rows forEachRowBlock() hands over at a time: enough that a block's rows
/// fill the leaves of a tree, few enough that their numbers and one column's
/// codes stay in the nearest cache.
constexpr std::size_t routeBlock = 4096;

/// Calls take(rows, count, spare) for the rows of [begin, end) in order, a
/// block at a time, rows holding a block's row numbers and spare room for as
/// many, both for take to write as it likes.
template <typename Take>
void forEachRowBlock(std::size_t begin, std::size_t end, const Take& take) {
  index_t rows[routeBlock], spare[routeBlock];
  while (begin < end) {
    const std::size_t count = std::min(routeBlock, end - begin);
    std::iota(rows, rows + count, static_cast<index_t>(begin));
    take(rows, count, spare);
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

/// Writes the leaf each of a set of rows reached in one tree, at the width of
/// the LeafMap that holds them, as Tree::routeRows() hands a leaf's over.
template <typename Leaf>
struct RecordLeaf {
  Leaf* leafOf;

  void operator()(std::int32_t leaf, const index_t* rows,
                  std::size_t count) const {
    const Leaf held = static_cast<Leaf>(leaf);
    assert(static_cast<std::int32_t>(held) == leaf);
    for (std::size_t k = 0; k < count; ++k) leafOf[rows[k]] = held;
  }
};
template <typename Leaf>
RecordLeaf(Leaf*) -> RecordLeaf<Leaf>;

}  // namespace bartcore

#endif  // BARTCORE_ROWTEST_HPP
