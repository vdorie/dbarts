#ifndef BARTCORE_TEST_SETTINGS_HPP
#define BARTCORE_TEST_SETTINGS_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <numeric>
#include <utility>
#include <vector>

#include "data.hpp"
#include "leaf_map.hpp"
#include "row_settings.hpp"
#include "rowpass.hpp"
#include "rowtest.hpp"
#include "tree.hpp"

/// \file
/// A prototype, to be timed: test rows that are settings of the training rows,
/// whose fits are made from the leaves the training rows are in and those of the
/// few trees that split on what a setting changes.

namespace bartcore {

/// One column of a store's training rows followed by its test rows, by code.
struct StoredColumn {
  const ColumnStore* data;
  std::size_t j;
};

/// The codes of a StoredColumn. A missing value's is a code like any other.
template <typename Train, typename Test>
struct StoredCells {
  Train train;
  Test test;
  std::size_t numTraining;

  BARTCORE_ALWAYS_INLINE xint_t at(std::size_t i) const {
    return i < numTraining ? train.at(i) : test.at(i - numTraining);
  }
  static bool missing(xint_t) { return false; }
};

template <typename Use>
decltype(auto) withColumnCells(const StoredColumn& column, Use&& use) {
  const ColumnStore& data = *column.data;
  return withColumnCodes(data.train, column.j, [&](auto train) {
    return withColumnCodes(data.test, column.j, [&](auto test) {
      return use(StoredCells<decltype(train), decltype(test)>{
        train, test, data.numObservations});
    });
  });
}

/// The columns of a store as RowSettings reads them.
struct StoredColumns {
  const ColumnStore* data;

  StoredColumn column(std::size_t j) const { return {data, j}; }
};

/// The training rows and the test rows of \p data as settings of one set of
/// rows, the training rows first.
inline RowSettings settingsOfTrainingRows(const ColumnStore& data) {
  const std::size_t n = data.numObservations;
  return RowSettings(StoredColumns{&data}, n + data.numTestObservations,
                     data.numPredictors, 1 + data.numTestObservations / n);
}

/// How the fits of the trees of one forest are summed in each setting.
///
/// The settings of a tree that none of its splits tells apart reach the same
/// leaves, which are held once, for the first of them; where that is the
/// training rows, number 0, the forest holds them already. The fits in a
/// setting then start from those of the trees that no setting changes, or from
/// those in the setting before it, whichever leaves fewer trees to read.
class SettingSums {
public:
  /// A tree, and the setting its leaves are held for.
  struct Term {
    std::size_t tree, setting;
  };
  struct Sum {
    bool fromPrevious;
    std::vector<Term> added, removed;
  };

  void resize(std::size_t numTrees, std::size_t numSettings) {
    numTrees_ = numTrees;
    numSettings_ = numSettings;
    heldFor_.assign(numTrees * numSettings, 0);
    sums_.resize(numSettings);
  }

  /// Finds which settings \p tree, number \p t, tells apart.
  void part(const ColumnStore& data, const RowSettings& settings,
            const Tree& tree, std::size_t t) {
    std::size_t* const heldFor = heldFor_.data() + t * numSettings_;
    std::fill_n(heldFor, numSettings_, std::size_t(0));
    partBelow(data, settings, tree, 0, heldFor);
  }

  /// Calls use(s) for each setting but the training rows that tree \p t's
  /// leaves are held for.
  template <typename Use>
  void forEachHeld(std::size_t t, const Use& use) const {
    for (std::size_t s = 1; s < numSettings_; ++s)
      if (heldFor(t, s) == s) use(s);
  }

  /// Plans the sums, each tree having been parted. Returns how many fits a row
  /// takes, over every setting.
  std::size_t plan() {
    unchanged_.clear();
    changed_.clear();
    for (std::size_t t = 0; t < numTrees_; ++t) {
      bool same = true;
      for (std::size_t s = 1; s < numSettings_; ++s)
        same = same && heldFor(t, s) == 0;
      (same ? unchanged_ : changed_).push_back({t, 0});
    }
    std::size_t numFits = unchanged_.size();
    for (std::size_t s = 1; s < numSettings_; ++s) {
      Sum& sum = sums_[s];
      sum.added.clear();
      sum.removed.clear();
      std::size_t numParted = 0;
      if (s > 1)
        for (const Term& term : changed_)
          numParted += heldFor(term.tree, s) != heldFor(term.tree, s - 1);
      sum.fromPrevious = s > 1 && 2 * numParted < changed_.size();
      for (const Term& term : changed_) {
        const std::size_t held = heldFor(term.tree, s);
        if (!sum.fromPrevious) {
          sum.added.push_back({term.tree, held});
        } else if (const std::size_t before = heldFor(term.tree, s - 1);
                   held != before) {
          sum.added.push_back({term.tree, held});
          sum.removed.push_back({term.tree, before});
        }
      }
      // those held with the training rows first: the two maps are read apart
      const auto ofTraining = [](const Term& term) {
        return term.setting == 0;
      };
      std::stable_partition(sum.added.begin(), sum.added.end(), ofTraining);
      std::stable_partition(sum.removed.begin(), sum.removed.end(), ofTraining);
      numFits += sum.added.size() + sum.removed.size();
    }
    return numFits;
  }

  /// The trees that no setting changes, each at the training rows.
  const std::vector<Term>& unchanged() const { return unchanged_; }
  const Sum& sum(std::size_t s) const { return sums_[s]; }

private:
  std::size_t heldFor(std::size_t t, std::size_t s) const {
    return heldFor_[t * numSettings_ + s];
  }

  void partBelow(const ColumnStore& data, const RowSettings& settings,
                 const Tree& tree, std::int32_t nodeIndex,
                 std::size_t* heldFor) {
    const Node& node(tree.at(nodeIndex));
    if (node.isBottom()) return;
    const std::size_t j = static_cast<std::size_t>(node.rule.variableIndex);
    if (const RowSettings::ChangedColumn* column = settings.changed(j)) {
      const std::size_t n = data.numObservations;
      // the side of a setting of one value, else which rows' cells it has
      const auto sideOf = [&](std::size_t s) -> std::size_t {
        const std::size_t row = column->firstRow[s];
        if (column->differsByRow[s] != 0) return 2 + row;
        const xint_t code = row < n ? data.train.codeAt(j, row)
                                    : data.test.codeAt(j, row - n);
        return tree.ruleSendsRight(data, node.rule, code) ? 1 : 0;
      };
      parts_.clear();
      for (std::size_t s = 0; s < numSettings_; ++s) {
        const std::pair<std::size_t, std::size_t> key{heldFor[s], sideOf(s)};
        const auto found =
          std::find_if(parts_.begin(), parts_.end(),
                       [&](const Part& part) { return part.key == key; });
        heldFor[s] = found == parts_.end() ? s : found->first;
        if (found == parts_.end()) parts_.push_back({key, s});
      }
    }
    partBelow(data, settings, tree, node.leftChild, heldFor);
    partBelow(data, settings, tree, node.leftChild + 1, heldFor);
  }

  struct Part {
    std::pair<std::size_t, std::size_t> key;
    std::size_t first;
  };

  std::size_t numTrees_ = 0, numSettings_ = 0;
  /// By tree and then setting, the setting whose leaves it shares.
  std::vector<std::size_t> heldFor_;
  std::vector<Term> unchanged_, changed_;
  std::vector<Sum> sums_;
  std::vector<Part> parts_;
};

/// Folds into \p held the fits of \p terms at rows \p begin to \p end of each
/// one's setting, those held with the training rows first. \p values has each
/// tree's leaf values by node.
template <typename Op>
void foldSettingFits(const std::vector<SettingSums::Term>& terms,
                     const LeafMap& training, const LeafMap& test,
                     const std::vector<std::vector<double>>& values,
                     std::size_t begin, std::size_t end, double* held) {
  const std::size_t numOfTraining = static_cast<std::size_t>(
    std::partition_point(
      terms.begin(), terms.end(),
      [](const SettingSums::Term& term) { return term.setting == 0; }) -
    terms.begin());
  const auto fold = [&](const LeafMap& map, std::size_t first,
                        std::size_t last, std::size_t rowsPerSetting) {
    if (first == last) return;
    map.withRows([&](auto rowsOf) {
      foldFits<Op>(
        last - first, end - begin,
        [&](std::size_t k) {
          const SettingSums::Term& term = terms[first + k];
          const std::size_t start =
            term.setting == 0 ? 0 : (term.setting - 1) * rowsPerSetting;
          return GatheredFit{values[term.tree].data(),
                             LeafOfRow{rowsOf(term.tree) + start + begin},
                             values[term.tree].size()};
        },
        held);
    });
  };
  fold(training, 0, numOfTraining, 0);
  fold(test, numOfTraining, terms.size(), training.numRows());
}

}  // namespace bartcore

#endif  // BARTCORE_TEST_SETTINGS_HPP
