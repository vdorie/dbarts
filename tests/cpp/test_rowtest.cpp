// The row tests of rowtest.hpp and the loops that move rows. Each test is held
// to a rule written out here, partitionRows() to std::stable_partition, row for
// row, RowScratch::sort() to std::sort, and Tree::withRowTest() and
// withFlatRowTest() to the test a rule needs.

#include "common.hpp"

#include <array>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <utility>

namespace {

constexpr std::size_t numRows = 1000;

/// The order partitionRows() leaves, over a side worked out by the caller.
template <typename GoesRight>
std::size_t partitionPlainly(std::vector<index_t>& rows,
                             const GoesRight& goesRight) {
  const auto middle = std::stable_partition(
    rows.begin(), rows.end(), [&](index_t row) { return !goesRight(row); });
  return static_cast<std::size_t>(middle - rows.begin());
}

/// One column's codes, held both ways, the first of them being the sparse
/// layout's common one, and the raw cells they stand for, held the three ways
/// a predictor source may.
struct Column {
  std::vector<xint_t> codes;
  SparseColumnData ranked;
  std::vector<double> values, stored;
  std::vector<std::int32_t> levelCodes;
  SparseRawColumn raw;

  /// Draws every row's code from \p levels, a third of them the first. The last
  /// is the missing one.
  explicit Column(const std::vector<xint_t>& levels) : codes(numRows) {
    std::vector<int> storedRows;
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
    for (std::size_t i = 0; i < numRows; ++i) {
      const bool missing = codes[i] == levels.back();
      values.push_back(missing ? std::nan("") : codes[i]);
      levelCodes.push_back(missing ? naDenseCode : codes[i]);
      if (codes[i] == levels[0]) continue;
      storedRows.push_back(static_cast<int>(i));
      stored.push_back(values[i]);
    }
    raw.build(storedRows.data(), stored.data(), stored.size(), numRows,
              levels[0]);
  }

  void read(DenseCodes& reader) const { reader = DenseCodes{codes.data()}; }
  void read(RankedCodes& reader) const { reader = RankedCodes{&ranked}; }
  void read(DoubleCells<DenseColumnReader>& cells) const {
    cells.column.values = values.data();
  }
  void read(DoubleCells<SparseColumnReader>& cells) const {
    cells.column.column = &raw;
  }
  void read(CodeCells& cells) const { cells.codes = levelCodes.data(); }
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

// A flattened tree's tests, whose missing rows go either way. A cut lies on a
// level or between two, and some codes are past the words of the mask.
template <typename Cells, typename Run>
void eachShare(std::type_identity<FlatAboveCut<Cells>>, const Run& run) {
  const Column column(orderedLevels());
  FlatAboveCut<Cells> test{};
  column.read(test.cells);
  for (std::size_t share = 0; share <= numShares; ++share) {
    const double cut = cutFor(share) + (share % 2 == 0 ? 0.0 : 0.5);
    test.cut = Cells::cutFrom(cut);
    for (const bool missingGoesRight : {false, true}) {
      test.missingGoesRight = missingGoesRight;
      run(column, test, [&](xint_t code) {
        return code == naCode ? missingGoesRight : code > cut;
      });
    }
  }
}
template <typename Cells, typename Run>
void eachShare(std::type_identity<FlatInCategories<Cells>>, const Run& run) {
  std::vector<xint_t> levels = categories(63);
  levels.insert(levels.begin() + 1, xint_t{64 + 9});
  const xint_t missing = levels.back() = 500;
  const Column column(levels);
  FlatInCategories<Cells> test{};
  column.read(test.cells);
  for (std::size_t share = 0; share <= numShares; ++share) {
    const std::vector<bool> sides = sidesFor(63, share);
    test.mask = wordsOf(sides)[0];
    for (const bool missingGoesRight : {false, true}) {
      test.missingGoesRight = missingGoesRight;
      run(column, test, [&](xint_t code) -> bool {
        return code == missing ? missingGoesRight : sides[code % 64];
      });
    }
  }
}
template <typename Cells, typename Run>
void eachShare(std::type_identity<FlatInPooledCategories<Cells>>,
               const Run& run) {
  std::vector<xint_t> levels = categories(180);
  levels.insert(levels.begin() + 1, xint_t{400});
  const xint_t missing = levels.back() = 500;
  const Column column(levels);
  FlatInPooledCategories<Cells> test{};
  column.read(test.cells);
  test.lastCode = 191;
  for (std::size_t share = 0; share <= numShares; ++share) {
    const std::vector<bool> sides = sidesFor(180, share);
    const std::vector<std::uint64_t> words = wordsOf(sides);
    test.mask = words.data();
    for (const bool missingGoesRight : {false, true}) {
      test.missingGoesRight = missingGoesRight;
      run(column, test, [&](xint_t code) -> bool {
        return code == missing ? missingGoesRight
                               : sides[std::min<xint_t>(code, 191)];
      });
    }
  }
}

/// A row test against its rule at every row, and partitionRows() and
/// partitionAllRows() by it against the plain one: every length to 400 and
/// every share.
template <typename Test>
void testRowTest() {
  bool sides = true, order = true, all = true;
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
      std::vector<index_t> expected(rows), moved(rows), spare(n);
      const std::size_t numLeft = partitionPlainly(expected, goesRight);
      order &= partitionRows(moved.data(), n, test, spare.data()) == numLeft &&
               moved == expected;

      std::iota(expected.begin(), expected.end(), index_t{0});
      const std::size_t numFirst = partitionPlainly(expected, goesRight);
      all &= partitionAllRows(moved.data(), n, test, spare.data()) ==
               numFirst &&
             moved == expected;
    }
  });
  char what[200];
  std::snprintf(what, sizeof what, "%s sends each row where its rule does",
                __PRETTY_FUNCTION__);
  check(sides, what);
  std::snprintf(what, sizeof what, "%s leaves each side in the order it had",
                __PRETTY_FUNCTION__);
  check(order, what);
  std::snprintf(what, sizeof what, "%s splits the first rows from no list",
                __PRETTY_FUNCTION__);
  check(all, what);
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

/// Two numeric columns, two factors, 6 and 80 levels wide, and an ordered one,
/// with a missing value in all but the first, stored densely or by rank. The
/// test rows are the same cells but for some of the first column's, missing.
/// They are what dense and the sparse layout hold once this is made.
struct Store {
  static constexpr std::size_t p = 5;
  std::vector<double> dense;
  std::vector<int> pointers{0}, rows;
  std::vector<double> values;
  std::array<std::int32_t, p> sources{~0, ~1, ~2, ~3, ~4};
  std::array<ColumnKind, p> types{ColumnKind::numeric, ColumnKind::numeric,
                                  ColumnKind::categorical,
                                  ColumnKind::categorical,
                                  ColumnKind::orderedFactor};
  std::array<std::uint32_t, p> counts{0, 0, 6, 80, 9};
  std::array<xint_t, p> references{0, 0, 3, 40, 0};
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
    built(sparse ? data.build(sparseSource(), nullptr, 100, false)
                 : data.build(dense.data(), numRows, p, 100, false,
                              types.data(), nullptr, 0, counts.data()));
    for (std::size_t k = 0; k < static_cast<std::size_t>(pointers[1]); k += 7)
      dense[static_cast<std::size_t>(rows[k])] = values[k] = std::nan("");
    built(sparse ? data.buildTest(sparseSource())
                 : data.buildTest(dense.data(), numRows));
  }

  PredictorSource sparseSource() const {
    return mixedPredictorSource(numRows, p, nullptr, pointers.data(),
                                rows.data(), values.data(), sources.data(),
                                types.data(), counts.data(),
                                references.data());
  }
};

/// A source whose every column is one held in level codes.
struct CodedColumn {
  const std::int32_t* codes;
  PredictorSourceColumnReader column(std::size_t) const {
    return {DenseColumnValues(codes), nullptr};
  }
};

/// Whether a row test is a cut's that looks for a missing row to send left.
template <typename Test>
constexpr bool looksForMissing = false;
template <typename Codes>
constexpr bool looksForMissing<AboveCutMissingLeft<Codes>> = true;

/// Every rule a tree can hold gets the row test that agrees with the tree's
/// own descent, live over a store's codes and flattened over the raw cells
/// however those are held; the rules here reach every row test; the training
/// rows of a column that has never held a missing value are not asked for one;
/// a split leaves each child's rows ascending, however a re-route finds them;
/// and one scored where the rows lie, a birth's or a new rule's over the
/// children of an old one, has to the bit the counts and sums of one that moves
/// them, and moves none.
void testRulesInATree() {
  std::array<bool, std::tuple_size_v<RowTests>> reached{};
  bool sides = true, flatSides = true, order = true, inPlace = true;
  std::vector<double> y(numRows), weights(numRows);
  for (std::size_t i = 0; i < numRows; ++i) {
    y[i] = runif01() - 0.5;
    weights[i] = 0.05 + runif01();
  }
  for (const bool sparse : {false, true}) {
    const Store store(sparse);
    const ColumnStore& data = store.data;
    const PredictorSourceColumns inCsc(store.sparseSource(), store.types.data());
    std::vector<std::int32_t> levelCodes(numRows);
    for (std::size_t j = 0; j < Store::p; ++j) {
      check(data.columnIsSparse(j) == sparse && data.hasMissing[j] == (j > 0),
            "the column is stored as the test takes it to be");
      for (const bool missingGoesRight : {false, true}) {
        std::vector<index_t> rows(numRows);
        Tree tree;
        tree.initialize(rows.data(), numRows, rowScratch(numRows));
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
        for (const CodeBlock* block : {&data.train, &data.test}) {
          std::size_t numMissing = 0;
          tree.withRowTest(data, *block, rule, [&](auto test) {
            reached[indexIn<decltype(test)>(std::type_identity<RowTests>{})] =
              true;
            const bool mayBeMissing = j > 0 || block == &data.test;
            check(looksForMissing<decltype(test)> ==
                    (mayBeMissing && !data.splitsBySubset(j) &&
                     !missingGoesRight),
                  "a missing row is looked for where there can be one");
            for (std::size_t i = 0; i < numRows; ++i) {
              const xint_t code = block->codeAt(j, i);
              sides &= test(i) == tree.ruleSendsRight(data, rule, code);
              numMissing += code == (data.splitsBySubset(j)
                                       ? missingCategoryCode(store.counts[j])
                                       : naCode);
            }
          });
          check((numMissing > 0) == (j > 0 || block == &data.test),
                "the test rows alone are missing in the first column");
        }

        std::vector<index_t> inOrder(rows);
        const std::size_t numLeft = partitionPlainly(inOrder, goesRight);
        const auto childrenAre = [&](const std::array<Node, 2>& moved) {
          bool same = true;
          for (int32_t c = 0; c < 2; ++c) {
            const Node& child(tree.at(tree.at(0).leftChild + c));
            const Node& other(moved[static_cast<std::size_t>(c)]);
            same &= child.begin == other.begin && child.end == other.end &&
                    child.sumWeights == other.sumWeights &&
                    child.sumWeightedResponse == other.sumWeightedResponse;
          }
          return same;
        };
        const double* const weightings[] = {weights.data(), nullptr};
        for (const double* w : weightings) {
          const std::vector<index_t> before(rows);
          tree.birthInPlace(data, 0, rule, y.data(), w);
          const std::array<Node, 2> scored{tree.at(tree.at(0).leftChild),
                                           tree.at(tree.at(0).leftChild + 1)};
          inPlace &= rows == before;
          tree.unsplitLeaf(0);
          tree.birth(data, 0, rule, y.data(), w);
          inPlace &= childrenAre(scored) && rows == inOrder;
          tree.refreshChildrenInPlace(data, 0, y.data(), w);
          inPlace &= childrenAre(scored) && rows == inOrder;
          if (w != nullptr) tree.undoBirth(0);
        }
        std::vector<FlatNode> nodes;
        std::vector<std::uint64_t> masks;
        const std::vector<double> values(tree.nodes.size());
        tree.flatten(data, values.data(), nodes, nullptr, 1, nullptr, &masks);
        const auto checkFlat = [&](const auto& columns) {
          const FlatTree flat{{nodes.data(), nodes.size()}, masks.data()};
          withFlatRowTest(flat, nodes[0], columns, [&](auto test) {
            reached[indexIn<decltype(test)>(std::type_identity<RowTests>{})] =
              true;
            for (std::size_t i = 0; i < numRows; ++i)
              flatSides &= test(i) ==
                tree.ruleSendsRight(data, rule, data.test.codeAt(j, i));
          });
        };
        checkFlat(DenseColumns{store.dense.data(), numRows});
        checkFlat(inCsc);
        if (store.counts[j] > 0) {
          for (std::size_t i = 0; i < numRows; ++i) {
            const double cell = store.dense[j * numRows + i];
            levelCodes[i] =
              isNA(cell) ? naDenseCode : static_cast<std::int32_t>(cell);
          }
          checkFlat(CodedColumn{levelCodes.data()});
        }

        order &= rows == inOrder &&
                 tree.at(tree.at(0).leftChild).end == numLeft;
        std::reverse(rows.begin(), rows.end());
        tree.repartitionSubtree(data, 0);
        order &= rows == inOrder &&
                 std::is_sorted(rows.begin(), rows.begin() + numLeft) &&
                 std::is_sorted(rows.begin() + numLeft, rows.end());
      }
    }
  }
  check(sides, "a rule's row test agrees with the tree's descent");
  check(flatSides, "a flattened rule's row test agrees with the live one's");
  check(std::find(reached.begin(), reached.end(), false) == reached.end(),
        "the rules of a tree reach every row test");
  check(order, "a split leaves the rows of each child ascending");
  check(inPlace, "a split scored in place agrees with one that moves the rows");
}

/// Every range of rows comes over whole, in order and a block at a time,
/// whatever the block does with the numbers it is handed.
void testRowBlocks() {
  bool covered = true;
  for (const std::size_t begin : {std::size_t{0}, std::size_t{7}})
    for (const std::size_t n : {std::size_t{0}, std::size_t{1}, routeBlock - 1,
                                routeBlock, routeBlock + 1, 2 * routeBlock + 9}) {
      std::size_t next = begin, numBlocks = 0;
      forEachRowBlock(begin, begin + n, [&](index_t* rows, std::size_t count,
                                            index_t* spare) {
        ++numBlocks;
        for (std::size_t k = 0; k < count; ++k) {
          covered &= rows[k] == next++;
          rows[k] = spare[k] = 0;
        }
      });
      covered &= next == begin + n &&
                 numBlocks == (n + routeBlock - 1) / routeBlock;
    }
  check(covered, "a range of rows is routed whole, a block at a time");
}

/// A RowScratch sorts a list by marking its rows or by comparison, as
/// sortsByMarks() rules. Rows are distinct, so both give the one ascending
/// order: each is called directly at every size against std::sort, then
/// through sort(), in place and to another list, and through
/// Tree::rowsInOrder(). A row's mark left set beforehand says which way ran:
/// only the walk over the marks clears it. A list holds rows 0 and n - 1 and,
/// from three rows and n = 64, one in the upper half of a word.
void testRowScratch() {
  const auto below = [](std::size_t bound) {
    return std::min(bound - 1, static_cast<std::size_t>(
                                 runif01() * static_cast<double>(bound)));
  };
  const auto drawRows = [&](std::size_t n, std::size_t count) {
    std::vector<index_t> rows(n);
    std::iota(rows.begin(), rows.end(), index_t{0});
    std::swap(rows[1], rows[n - 1]);
    std::size_t numFixed = 2;
    if (count > 2 && n >= 64)
      std::swap(rows[numFixed++], rows[32 + count % 31]);
    for (std::size_t i = numFixed; i < count; ++i)
      std::swap(rows[i], rows[i + below(n - i)]);
    for (std::size_t i = count - 1; i > 0; --i)
      std::swap(rows[i], rows[below(i + 1)]);
    rows.resize(count);
    return rows;
  };

  // rows and the words that mark them; at 6145 rows the 97 words are one past
  // 6 a row at 16 rows, where 6145 / 64 is not
  struct Case { std::size_t n, numWords; };
  bool sized = true, sorts = true, followsRule = true, dispatches = true,
       leftZero = true;
  RowScratch scratch(1);
  for (const Case& c : {Case{12, 1}, Case{64, 1}, Case{110, 2}, Case{500, 8},
                        Case{4097, 65}, Case{6145, 97}, Case{30000, 469},
                        Case{100, 2}}) {
    const std::size_t n = c.n;
    scratch.resize(n);
    std::vector<std::uint64_t>& marks = TestPeer::marks(scratch);
    sized &= scratch.numRows() == n && marks.size() == c.numWords;
    std::vector<index_t> indices(n);
    Tree tree;
    tree.initialize(indices.data(), n, scratch);
    std::vector<std::size_t> counts;
    for (std::size_t m = 2; m <= std::min(n, std::size_t{64}); ++m)
      counts.push_back(m);
    if (n >= 500) counts.insert(counts.end(), {65, 128, 200});
    for (const std::size_t m : counts) {
      const std::vector<index_t> rows = drawRows(n, m);
      std::vector<index_t> sorted(rows), out(m), inPlace(rows);
      std::sort(sorted.begin(), sorted.end());
      TestPeer::sortByMarks(scratch, rows.data(), m, out.data());
      sorts &= out == sorted;

      std::uint64_t& word = marks[rows[0] / 64];
      const std::uint64_t mark = std::uint64_t{1} << (rows[0] % 64);
      const auto walks = [&](const auto& sort) {
        word |= mark;
        sort();
        const bool walked = (word & mark) == 0;
        word &= ~mark;
        return walked;
      };
      const bool byMarks = TestPeer::sortsByMarks(m, c.numWords);
      followsRule &= walks([&] {
        scratch.sort(rows.data(), m, out.data());
      }) == byMarks && out == sorted;
      followsRule &= walks([&] {
        scratch.sort(inPlace.data(), m, inPlace.data());
      }) == byMarks && inPlace == sorted;

      std::copy(rows.begin(), rows.end(), indices.begin());
      tree.at(0).end = m;
      const index_t* ordered = tree.rowsInOrder(0);
      dispatches &= std::equal(sorted.begin(), sorted.end(), ordered) &&
                    (ordered == indices.data()) == (rows == sorted) &&
                    std::equal(rows.begin(), rows.end(), indices.begin());
      std::copy(sorted.begin(), sorted.end(), indices.begin());
      dispatches &= tree.rowsInOrder(0) == indices.data();
    }
    for (const std::uint64_t word : marks) leftZero &= word == 0;
  }
  check(sized, "a row scratch has a mark for each row it is sized to");
  check(sorts, "the walk over the marks orders a list of rows");
  check(followsRule, "a list sorts by the way its rule names");
  check(dispatches, "a node's rows in order are its list, or a sorted copy");
  check(leftZero, "a sort leaves every mark clear");
  // the rule: from 16 rows, at most 6 words a row
  check(!TestPeer::sortsByMarks(15, 1) && TestPeer::sortsByMarks(16, 1) &&
          !TestPeer::sortsByMarks(15, 90) && TestPeer::sortsByMarks(16, 96) &&
          !TestPeer::sortsByMarks(16, 97) && TestPeer::sortsByMarks(17, 102) &&
          !TestPeer::sortsByMarks(17, 103) &&
          TestPeer::sortsByMarks(64, 384) && !TestPeer::sortsByMarks(64, 385),
        "marks serve lists of 16 rows up to 6 words a row");
}

}  // namespace

void runRowTestTests() {
  const std::uint64_t savedRngState = rngState;
  rngState = 20261222u;
  testEachRowTest(std::type_identity<RowTests>{});
  testRulesInATree();
  testRowBlocks();
  testRowScratch();
  rngState = savedRngState;
  printf("ok: row tests and the loop that moves rows\n");
}
