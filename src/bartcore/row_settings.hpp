#ifndef BARTCORE_ROW_SETTINGS_HPP
#define BARTCORE_ROW_SETTINGS_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <set>
#include <vector>

#include "data.hpp"
#include "rowtest.hpp"

/// \file
/// New rows that are several settings of the same rows, and what each setting
/// changes, so that a prediction takes the rows down a tree once for the
/// settings that the tree does not tell apart.

namespace bartcore {

/// The rows of a prediction as settings of one set of rows: setting s has rows
/// s * rowsPerSetting() on, each a row of the set with some columns changed.
///
/// What a setting changes is read from the cells. Rows that are no settings of
/// anything are described as truly as any, only as settings that change every
/// column, so the number of settings given decides how long a prediction takes
/// and not what it is. Written once and then read, by any number of threads.
class RowSettings {
public:
  /// A column that is not the same in every setting.
  struct ChangedColumn {
    /// By setting, the first row of the earliest setting that has its cells:
    /// the same number for two settings exactly where the column is the same in
    /// both.
    std::vector<index_t> firstRow;
    /// By setting, whether the column has more than one value in it.
    std::vector<std::uint8_t> differsByRow;
  };

  /// \p numRows rows of no settings: one, that changes nothing.
  explicit RowSettings(std::size_t numRows) : rowsPerSetting_(numRows) {}

  /// \p numRows rows of \p x, whose columns are \p numColumns, as
  /// \p numSettings settings; as one where the rows do not divide into so many.
  template <typename Columns>
  RowSettings(const Columns& x, std::size_t numRows, std::size_t numColumns,
              std::size_t numSettings)
    : RowSettings(numRows) {
    if (numSettings <= 1 || numRows % numSettings != 0) return;
    rowsPerSetting_ = numRows / numSettings;
    numSettings_ = numSettings;
    columns_.resize(numColumns);
    for (std::size_t j = 0; j < numColumns; ++j)
      withColumnCells(x.column(j),
                      [&](auto cells) { compareSettings(cells, columns_[j]); });
  }

  std::size_t numSettings() const { return numSettings_; }
  std::size_t rowsPerSetting() const { return rowsPerSetting_; }
  std::size_t numRows() const { return numSettings_ * rowsPerSetting_; }

  /// What the settings have in column \p j, null where that is the same in all.
  const ChangedColumn* changed(std::size_t j) const {
    return columns_.empty() || columns_[j].firstRow.empty() ? nullptr
                                                            : &columns_[j];
  }

private:
  /// Fills \p column, whose cells \p cells reads, and leaves it empty where no
  /// setting changes it. Two missing cells are the same.
  template <typename Cells>
  void compareSettings(const Cells& cells, ChangedColumn& column) const {
    const std::size_t n = rowsPerSetting_;
    const auto same = [&](std::size_t a, std::size_t b) {
      const auto one = cells.at(a), other = cells.at(b);
      return one == other || (Cells::missing(one) && Cells::missing(other));
    };
    const auto isFirst = [&](std::size_t s) {
      std::size_t i = 0;
      while (i < n && same(i, s * n + i)) ++i;
      return i == n;
    };
    std::size_t numAlike = 1;
    while (numAlike < numSettings_ && isFirst(numAlike)) ++numAlike;
    if (numAlike == numSettings_) return;

    // the settings that start at rows a and b, in the order of the first cell
    // they differ in, a missing one before any other
    const auto precedes = [&](index_t a, index_t b) {
      std::size_t i = 0;
      while (i < n && same(a + i, b + i)) ++i;
      if (i == n) return false;
      const auto one = cells.at(a + i), other = cells.at(b + i);
      return Cells::missing(one) || (!Cells::missing(other) && one < other);
    };
    std::set<index_t, decltype(precedes)> distinct(precedes);
    column.firstRow.resize(numSettings_);
    column.differsByRow.resize(numSettings_);
    for (std::size_t s = 0; s < numSettings_; ++s) {
      const std::size_t start = s * n;
      const auto [first, isNew] =
        distinct.insert(static_cast<index_t>(start));
      column.firstRow[s] = *first;
      if (!isNew) {
        column.differsByRow[s] = column.differsByRow[*first / n];
        continue;
      }
      std::size_t i = 1;
      while (i < n && same(start, start + i)) ++i;
      column.differsByRow[s] = i < n;
    }
  }

  std::size_t rowsPerSetting_;
  std::size_t numSettings_ = 1;
  /// By column, and none of them where there is one setting.
  std::vector<ChangedColumn> columns_;
};

}  // namespace bartcore

#endif  // BARTCORE_ROW_SETTINGS_HPP
