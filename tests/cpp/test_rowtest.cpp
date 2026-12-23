// The row tests of rowtest.hpp and the loop that moves rows by them. Each test
// is held to a rule written out here, partitionRows() to the plain two-pointer
// loop, row for row, and Tree::withRowTest() to the test a rule needs.

#include "common.hpp"

#include <array>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <utility>

namespace {

constexpr std::size_t numRows = 1000;

/// The loop whose order partitionRows() keeps, over a side worked out by the
/// caller.
template <typename GoesRight>
std::size_t partitionPlainly(std::vector<index_t>& rows,
                             const GoesRight& goesRight) {
  std::size_t lo = 0, hi = rows.size();
  while (true) {
    while (lo < hi && !goesRight(rows[lo])) ++lo;
    while (lo < hi && goesRight(rows[hi - 1])) --hi;
    if (hi - lo < 2) return lo;
    std::swap(rows[lo++], rows[--hi]);
  }
}

/// One column's codes, held both ways, the first of them being the sparse
/// layout's common one.
struct Column {
  std::vector<xint_t> codes;
  SparseColumnData ranked;

  /// Draws every row's code from \p levels, a third of them the first.
  explicit Column(const std::vector<xint_t>& levels) : codes(numRows) {
    ranked.zeroCode = levels[0];
    ranked.bits.assign((numRows + 63) / 64, 0);
    for (std::size_t i = 0; i < numRows; ++i) {
      if (i % 64 == 0)
        ranked.wordRanks.push_back(
          static_cast<std::uint32_t>(ranked.nzCodes.size()));
      codes[i] = runif01() < 1.0 / 3.0
        ? levels[0]
        : levels[static_cast<std::size_t>(
            runif01() * static_cast<double>(levels.size()))];
      if (codes[i] == ranked.zeroCode) continue;
      ranked.bits[i / 64] |= std::uint64_t{1} << (i % 64);
      ranked.nzCodes.push_back(codes[i]);
    }
  }

  void read(DenseCodes& reader) const { reader = DenseCodes{codes.data()}; }
  void read(RankedCodes& reader) const { reader = RankedCodes{&ranked}; }
};

// The shares of rows sent right, from none to all.
constexpr std::size_t numShares = 40;

/// The codes a cut splits: numShares of them, up to the largest a store
/// gives, and the missing one. The common code sits in the middle.
std::vector<xint_t> orderedLevels() {
  std::vector<xint_t> levels{static_cast<xint_t>(20 * 1700)};
  for (std::size_t l = 0; l + 1 < numShares; ++l)
    if (l != 20) levels.push_back(static_cast<xint_t>(l * 1700));
  levels.push_back(65533);
  levels.push_back(naCode);
  return levels;
}
/// A cut that leaves about \p share of numShares levels above it.
xint_t cutFor(std::size_t share) {
  return share == 0 ? xint_t{65532}
                    : static_cast<xint_t>((numShares - share) * 1700);
}

/// The categories of a factor of \p K, the missing one last.
std::vector<xint_t> categories(std::uint32_t K) {
  std::vector<xint_t> levels;
  for (std::uint32_t c = 0; c < K; ++c)
    levels.push_back(static_cast<xint_t>(c));
  std::swap(levels[0], levels[K / 2]);
  levels.push_back(missingCategoryCode(K));
  return levels;
}
/// Which categories go right: each at a chance of share / numShares.
std::vector<bool> sidesFor(std::uint32_t K, std::size_t share) {
  std::vector<bool> goesRight(64 * maskWordsForCount(K));
  for (std::size_t c = 0; c < goesRight.size(); ++c)
    goesRight[c] = runif01() * static_cast<double>(numShares) <
                   static_cast<double>(share);
  return goesRight;
}
std::vector<std::uint64_t> wordsOf(const std::vector<bool>& goesRight) {
  std::vector<std::uint64_t> words(goesRight.size() / 64);
  for (std::size_t c = 0; c < goesRight.size(); ++c)
    if (goesRight[c]) words[c / 64] |= std::uint64_t{1} << (c % 64);
  return words;
}

// Calls run(test, side) for each share, side(code) being the rule written out.
// One a row test, so a test without one does not compile.
template <typename Codes, typename Run>
void eachShare(std::type_identity<AboveCut<Codes>>, const Run& run) {
  const Column column(orderedLevels());
  AboveCut<Codes> test{};
  column.read(test.codes);
  for (std::size_t share = 0; share <= numShares; ++share) {
    test.cut = cutFor(share);
    run(column, test, [&](xint_t code) {
      return code == naCode || code > test.cut;
    });
  }
}
template <typename Codes, typename Run>
void eachShare(std::type_identity<AboveCutMissingLeft<Codes>>, const Run& run) {
  const Column column(orderedLevels());
  AboveCutMissingLeft<Codes> test{};
  column.read(test.codes);
  for (std::size_t share = 0; share <= numShares; ++share) {
    test.cut = cutFor(share);
    run(column, test, [&](xint_t code) {
      return code != naCode && code > test.cut;
    });
  }
}
template <typename Codes, typename Run>
void eachShare(std::type_identity<InCategories<Codes>>, const Run& run) {
  const Column column(categories(63));
  InCategories<Codes> test{};
  column.read(test.codes);
  for (std::size_t share = 0; share <= numShares; ++share) {
    const std::vector<bool> sides = sidesFor(63, share);
    test.mask = wordsOf(sides)[0];
    run(column, test, [&](xint_t code) -> bool { return sides[code]; });
  }
}
template <typename Codes, typename Run>
void eachShare(std::type_identity<InPooledCategories<Codes>>, const Run& run) {
  const Column column(categories(180));
  InPooledCategories<Codes> test{};
  column.read(test.codes);
  for (std::size_t share = 0; share <= numShares; ++share) {
    const std::vector<bool> sides = sidesFor(180, share);
    const std::vector<std::uint64_t> words = wordsOf(sides);
    test.mask = words.data();
    run(column, test, [&](xint_t code) -> bool { return sides[code]; });
  }
}

/// A row test against its rule at every row, and partitionRows() by it against
/// the plain loop: every length to 400, every share, at the engine's block and
/// at one of 8, which meets the ends of a block fifty times as often.
template <typename Test>
void testRowTest() {
  bool sides = true, order = true, kernels = true;
  eachShare(std::type_identity<Test>{}, [&](const Column& column,
                                            const Test& test,
                                            const auto& sideOf) {
    const auto goesRight = [&](std::size_t i) {
      return sideOf(column.codes[i]);
    };
    for (std::size_t i = 0; i < numRows; ++i)
      sides &= test(i) == goesRight(i);

    std::vector<index_t> shuffled(numRows);
    std::iota(shuffled.begin(), shuffled.end(), index_t{0});
    for (std::size_t i = numRows - 1; i > 0; --i)
      std::swap(shuffled[i], shuffled[static_cast<std::size_t>(
                               runif01() * static_cast<double>(i + 1))]);
    for (std::size_t n = 0; n <= 400; ++n) {
      const auto first = shuffled.begin() +
        static_cast<std::ptrdiff_t>(runif01() *
                                    static_cast<double>(numRows - n));
      const std::vector<index_t> rows(first,
                                      first + static_cast<std::ptrdiff_t>(n));
      std::vector<index_t> expected(rows), moved(rows), movedBy8(rows);
      const std::size_t numLeft = partitionPlainly(expected, goesRight);
      order &= partitionRows(moved.data(), n, test) == numLeft &&
               moved == expected;
      order &= partitionRows<8>(movedBy8.data(), n, test) == numLeft &&
               movedBy8 == expected;

      if constexpr (std::is_same_v<Test, AboveCut<DenseCodes>>) {
        std::vector<index_t> byKernel(rows);
        kernels &= misc_partitionIndices(test.codes.codes, test.cut,
                                         byKernel.data(), n) == numLeft &&
                   byKernel == expected;
      } else if constexpr (std::is_same_v<Test, AboveCut<RankedCodes>>) {
        std::vector<index_t> byKernel(rows);
        const SparseColumnData& ranked = *test.codes.column;
        kernels &= misc_partitionIndicesSparse(
                     ranked.bits.data(), ranked.wordRanks.data(),
                     ranked.nzCodes.data(), ranked.zeroCode, test.cut,
                     byKernel.data(), n) == numLeft &&
                   byKernel == expected;
      }
    }
  });
  char what[200];
  std::snprintf(what, sizeof what, "%s sends each row where its rule does",
                __PRETTY_FUNCTION__);
  check(sides, what);
  std::snprintf(what, sizeof what, "%s leaves rows in the plain loop's order",
                __PRETTY_FUNCTION__);
  check(order, what);
  std::snprintf(what, sizeof what, "%s: the C kernel leaves the same order",
                __PRETTY_FUNCTION__);
  check(kernels, what);
}

template <typename... Test>
void testEachRowTest(std::type_identity<std::tuple<Test...>>) {
  (testRowTest<Test>(), ...);
}

template <typename Test, typename... Tests>
constexpr std::size_t indexIn(std::type_identity<std::tuple<Tests...>>) {
  std::size_t index = 0;
  (void) ((std::is_same_v<Test, Tests> || (++index, false)) || ...);
  return index;
}

/// Two numeric columns and two factors, 6 and 80 levels wide, with a missing
/// value in all but the first, stored densely or by rank.
struct Store {
  static constexpr std::size_t p = 4;
  std::vector<double> dense;
  std::vector<int> pointers{0}, rows;
  std::vector<double> values;
  std::array<std::int32_t, p> sources{~0, ~1, ~2, ~3};
  std::array<ColumnKind, p> types{ColumnKind::numeric, ColumnKind::numeric,
                                  ColumnKind::categorical,
                                  ColumnKind::categorical};
  std::array<std::uint32_t, p> counts{0, 0, 6, 80};
  std::array<xint_t, p> references{0, 0, 3, 40};
  ColumnStore data;

  explicit Store(bool sparse) : dense(numRows * p) {
    for (std::size_t j = 0; j < p; ++j) {
      for (std::size_t i = 0; i < numRows; ++i) {
        double& cell = dense[j * numRows + i];
        cell = static_cast<double>(references[j]);
        if (runif01() >= 0.15) continue;
        cell = counts[j] == 0
          ? runif01() - 0.5
          : std::floor(runif01() * static_cast<double>(counts[j]));
        if (j > 0 && runif01() < 0.2) cell = std::nan("");
        rows.push_back(static_cast<int>(i));
        values.push_back(cell);
      }
      pointers.push_back(static_cast<int>(rows.size()));
    }
    built(sparse ? data.build(mixedPredictorSource(
                                numRows, p, nullptr, pointers.data(),
                                rows.data(), values.data(), sources.data(),
                                types.data(), counts.data(), references.data()),
                              nullptr, 100, false)
                 : data.build(dense.data(), numRows, p, 100, false,
                              types.data(), nullptr, 0, counts.data()));
  }
};

/// Every rule a tree can hold gets the row test that agrees with the tree's
/// own descent, the rules here reach every row test, and a split at the root
/// starts from the rows in order for a dense numeric column that has never held
/// a missing value, and for no other.
void testRulesInATree() {
  std::array<bool, std::tuple_size_v<RowTests>> reached{};
  bool sides = true, order = true;
  for (const bool sparse : {false, true}) {
    const Store store(sparse);
    const ColumnStore& data = store.data;
    for (std::size_t j = 0; j < Store::p; ++j) {
      check(data.columnIsSparse(j) == sparse && data.hasMissing[j] == (j > 0),
            "the column is stored as the test takes it to be");
      for (const bool missingGoesRight : {false, true}) {
        std::vector<index_t> rows(numRows);
        Tree tree;
        tree.initialize(rows.data(), numRows);
        Rule rule;
        rule.variableIndex = static_cast<int32_t>(j);
        if (data.columnIsPooled(j)) {
          rule.setMaskOffset(tree.allocateMask(2));
          std::uint64_t* words = tree.mutableMaskWordsFor(rule.maskOffset());
          for (std::uint32_t c = 1; c < store.counts[j]; c += 3)
            maskSetBit(words, c);
          if (missingGoesRight) maskSetBit(words, store.counts[j]);
        } else {
          if (data.splitsBySubset(j)) rule.setCategoryDirections(0x15u);
          else rule.setSplitIndex(static_cast<int32_t>(data.numCuts[j] / 2));
          rule.setMissingGoesRight(missingGoesRight);
        }
        const auto goesRight = [&](std::size_t i) {
          return tree.ruleSendsRight(data, rule, data.codeAt(j, i));
        };
        tree.withRowTest(data, rule, [&](auto test) {
          reached[indexIn<decltype(test)>(std::type_identity<RowTests>{})] =
            true;
          for (std::size_t i = 0; i < numRows; ++i)
            sides &= test(i) == goesRight(i);
        });

        // the first split takes the rows as they lie; the second meets them
        // as the first left them
        const std::vector<double> y(numRows);
        std::vector<index_t> inOrder(rows);
        const std::size_t numLeft = partitionPlainly(inOrder, goesRight);
        std::reverse(rows.begin(), rows.end());
        std::vector<index_t> reversed(rows), asHeld(rows);
        partitionPlainly(asHeld, goesRight);
        tree.birth(data, 0, rule, y.data(), nullptr);
        const bool startsInOrder = !sparse && j == 0;
        order &= rows == (startsInOrder ? inOrder : asHeld) &&
                 tree.at(tree.at(0).leftChild).end == numLeft;
        rows = reversed;
        tree.repartitionSubtree(data, 0);
        order &= rows == asHeld && inOrder != asHeld;
      }
    }
  }
  check(sides, "a rule's row test agrees with the tree's descent");
  check(std::find(reached.begin(), reached.end(), false) == reached.end(),
        "the rules of a tree reach every row test");
  check(order, "the root starts in row order for a plain numeric column alone");
}

}  // namespace

void runRowTestTests() {
  const std::uint64_t savedRngState = rngState;
  rngState = 20261222u;
  testEachRowTest(std::type_identity<RowTests>{});
  testRulesInATree();
  rngState = savedRngState;
  printf("ok: row tests and the loop that moves rows\n");
}
