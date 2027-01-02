// Predictions of rows that are several settings of the same rows
// (RowSettings): what is read of the settings, where a descent takes each row
// in each, and the values of every kind of replay, each against the same rows
// taken as no settings at all.

#include "common.hpp"

#include <array>
#include <numeric>
#include <utility>

namespace {

// ---- rows ------------------------------------------------------------------

/// The columns the rows here have: one of each way a cell is read, and last one
/// that is a covariate of every linear leaf.
enum Which : std::size_t {
  number,
  numberOrMissing,
  factor,
  pooledFactor,
  sparseNumber,
  sparseFactor,
  covariate,
  numColumns
};
constexpr std::uint32_t numLevels[numColumns] = {0, 0, 5, 100, 0, 4, 0};
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

/// Draws \p n rows, column after column. Most cells of the sparse columns are
/// zero.
std::vector<double> drawRows(std::size_t n) {
  std::vector<double> x;
  for (std::size_t j = 0; j < numColumns; ++j)
    for (std::size_t i = 0; i < n; ++i) {
      const double u = runif01(), v = runif01();
      const bool isSparse = j == sparseNumber || j == sparseFactor;
      const bool mayMiss = j == numberOrMissing || j == pooledFactor;
      x.push_back(mayMiss && u < 0.2     ? missing
                  : isSparse && u < 0.6  ? 0.0
                  : numLevels[j] != 0    ? std::floor(v * numLevels[j])
                                         : v);
    }
  return x;
}

/// How a prediction's rows may be handed over.
enum class Layout { values, valuesAndCodes, sparse };
constexpr std::pair<Layout, const char*> layouts[] = {
  {Layout::values, "values"},
  {Layout::valuesAndCodes, "values and codes"},
  {Layout::sparse, "sparse columns"}};

/// Rows held in a layout, the covariate dense in each.
class Held {
public:
  Held(const std::vector<double>& x, Layout layout)
    : numRows_(x.size() / numColumns), layout_(layout), references_(numColumns),
      values_(x) {
    for (std::size_t j = 0; j < numColumns; ++j)
      kinds_[j] = numLevels[j] != 0 ? ColumnKind::categorical
                                    : ColumnKind::numeric;
    if (layout == Layout::values) return;
    values_.clear();
    for (std::size_t j = 0; j < numColumns; ++j) {
      const double* const column = x.data() + j * numRows_;
      if (layout == Layout::valuesAndCodes && numLevels[j] != 0) {
        places_.push_back(
          ~static_cast<std::int32_t>(codes_.size() / numRows_));
        for (std::size_t i = 0; i < numRows_; ++i)
          codes_.push_back(isNA(column[i])
                             ? naDenseCode
                             : static_cast<std::int32_t>(column[i]));
      } else if (layout == Layout::valuesAndCodes || j == covariate) {
        places_.push_back(
          static_cast<std::int32_t>(values_.size() / numRows_));
        values_.insert(values_.end(), column, column + numRows_);
      } else {
        places_.push_back(~static_cast<std::int32_t>(j));
        for (std::size_t i = 0; i < numRows_; ++i) {
          if (column[i] == 0.0) continue;
          rows_.push_back(static_cast<int>(i));
          nonzeros_.push_back(column[i]);
        }
        pointers_.push_back(static_cast<int>(rows_.size()));
      }
    }
  }

  PredictorSource source(std::size_t numSettings) const {
    PredictorSource source = densePredictorSource(
      values_.data(), numRows_, numColumns, kinds_.data(), numLevels);
    if (layout_ == Layout::valuesAndCodes) {
      source.denseCodes = codes_.data();
      source.denseChannels = places_.data();
    } else if (layout_ == Layout::sparse) {
      source.cscColumnPointers = pointers_.data();
      source.cscRowIndices = rows_.data();
      source.cscValues = nonzeros_.data();
      source.columnSources = places_.data();
      source.referenceCodes = references_.data();
    }
    source.numSettings = numSettings;
    return source;
  }

private:
  std::size_t numRows_;
  Layout layout_;
  std::array<ColumnKind, numColumns> kinds_;
  std::vector<xint_t> references_;
  std::vector<double> values_, nonzeros_;
  std::vector<std::int32_t> codes_, places_;
  std::vector<int> pointers_ = {0}, rows_;
};

/// Settings of some rows: what setting \c s has in column \c j at a row that
/// has \c base there.
struct Settings {
  const char* name;
  std::size_t count;
  double (*cell)(std::size_t s, std::size_t j, double base);

  std::vector<double> stack(const std::vector<double>& x) const {
    const std::size_t n = x.size() / numColumns;
    std::vector<double> rows;
    for (std::size_t j = 0; j < numColumns; ++j)
      for (std::size_t s = 0; s < count; ++s)
        for (std::size_t i = 0; i < n; ++i)
          rows.push_back(cell(s, j, x[j * n + i]));
    return rows;
  }
};

constexpr Settings everySettings[] = {
  {"one value a setting", 3,
   [](std::size_t s, std::size_t j, double base) {
     return j == number ? 0.2 + 0.3 * static_cast<double>(s) : base;
   }},
  {"settings that differ by row", 3,
   [](std::size_t s, std::size_t j, double base) {
     return j == number ? base / static_cast<double>(s + 1) : base;
   }},
  {"both in one column, some of them equal", 6,
   [](std::size_t s, std::size_t j, double base) {
     if (j != number) return base;
     const double cells[] = {base, 0.3, 0.5 * base, 0.3, base, 0.8};
     return cells[s];
   }},
  {"missing cells", 4,
   [](std::size_t s, std::size_t j, double base) {
     if (j == numberOrMissing) {
       const double cells[] = {missing, 0.4, base, missing};
       return cells[s];
     }
     if (j == pooledFactor) {
       const double cells[] = {7.0, missing, base, 70.0};
       return cells[s];
     }
     return base;
   }},
  {"sparse columns crossed with a factor", 12,
   [](std::size_t s, std::size_t j, double base) {
     if (j == factor) return static_cast<double>(s % 3);
     if (j == sparseNumber) return s / 3 % 2 == 0 ? 0.0 : 0.7;
     if (j == sparseFactor) return s < 6 ? base : 3.0 - base;
     return base;
   }},
  {"a changed covariate", 2,
   [](std::size_t s, std::size_t j, double base) {
     return j == covariate || j == number ? base + static_cast<double>(s)
                                          : base;
   }},
  {"a changed covariate crossed with a factor", 6,
   [](std::size_t s, std::size_t j, double base) {
     if (j == covariate) return 0.1 + 0.4 * static_cast<double>(s % 3);
     if (j == factor) return s < 3 ? 1.0 : 4.0;
     return base;
   }},
  {"nothing changed", 3,
   [](std::size_t, std::size_t, double base) { return base; }},
};

// ---- what is read of the settings ------------------------------------------

void testReadsSettings() {
  // four settings of two rows, in a column each
  const std::vector<double> x = {
    1,       2, 1,       2, 1, 2,       1, 2,        // the same
    3,       3, 1,       2, 3, 3,       5, 5,        // one value, and by row
    missing, 1, missing, 1, 1, missing, 1, 1,        // missing cells compared
    0,       4, 0,       5, 0, 4,       0, 5,        // alike but for a last row
  };
  const RowSettings settings(DenseColumns{x.data(), 8}, 8, 4, 4);
  check(settings.numSettings() == 4 && settings.rowsPerSetting() == 2 &&
          settings.numRows() == 8,
        "the settings and their rows are counted");
  check(settings.changed(0) == nullptr, "a column no setting changes is none");
  const auto holds = [&](std::size_t j, const std::vector<index_t>& firstRow,
                         const std::vector<std::uint8_t>& differsByRow) {
    const RowSettings::ChangedColumn* const column = settings.changed(j);
    return column != nullptr && column->firstRow == firstRow &&
           column->differsByRow == differsByRow;
  };
  check(holds(1, {0, 2, 0, 6}, {0, 1, 0, 0}),
        "settings of one value and by row are told apart");
  check(holds(2, {0, 0, 4, 6}, {1, 1, 1, 0}),
        "two missing cells are the same and a missing one is no other");
  check(holds(3, {0, 2, 0, 2}, {1, 1, 1, 1}),
        "settings are compared to their last row");

  const RowSettings undivided(DenseColumns{x.data(), 8}, 8, 4, 3);
  check(undivided.numSettings() == 1 && undivided.numRows() == 8 &&
          undivided.changed(1) == nullptr,
        "rows that do not divide into the settings are one");

  SettingCovariates covariates;
  check(covariates.count() == 0, "no covariate is changed before a start");
  covariates.start(settings, {2, 0, 1});
  check(covariates.count() == 2 && covariates.index(0) == 0 &&
          covariates.index(1) == 2,
        "the changed covariates are found, by their place among the leaf's");
  // columns 2 and 1, the settings' values two rows each
  const std::ptrdiff_t places[2][4] = {{0, 0, 2, 4}, {6, 8, 6, 10}};
  bool inPlace = true;
  for (std::size_t c = 0; c < 2; ++c)
    for (std::size_t s = 0; s < 4; ++s)
      inPlace = inPlace && covariates.values(c, s) - covariates.values(0, 0) ==
                             places[c][s];
  check(inPlace, "settings with the same cells share the room for them");
}

// ---- a tree by hand --------------------------------------------------------

FlatNode splitAt(std::size_t variable, double cut) {
  FlatNode node;
  node.variable = static_cast<std::int32_t>(variable);
  node.value = cut;
  setFlatKind(node, FlatKind::ordinal);
  return node;
}
FlatNode leafOf(double value) {
  FlatNode node;
  node.value = value;
  return node;
}

/// The one split on the changed column is the last, right of two others, and
/// the leaves after it follow a subtree that no setting reaches.
void testTreeByHand() {
  const std::size_t n = 4;
  // x1 <= 0.5 to leaf 0; else x2 <= 0.5 to leaf 1; else x3 <= 0 to a split of
  // leaves 2 and 3; else leaf 4
  const std::vector<FlatNode> nodes = {
    splitAt(0, 0.5), leafOf(1),       splitAt(1, 0.5), leafOf(10),
    splitAt(2, 0.0), splitAt(0, 0.7), leafOf(100),     leafOf(1000),
    leafOf(10000)};
  const double x1[] = {0.1, 0.6, 0.6, 0.9}, x2[] = {0.9, 0.1, 0.9, 0.9};
  const auto run = [&](const std::vector<double>& x3) {
    const std::size_t numSettings = x3.size();
    std::vector<double> x;
    for (std::size_t s = 0; s < numSettings; ++s) x.insert(x.end(), x1, x1 + n);
    for (std::size_t s = 0; s < numSettings; ++s) x.insert(x.end(), x2, x2 + n);
    for (double value : x3) x.insert(x.end(), n, value);
    const DenseColumns columns{x.data(), n * numSettings};
    const RowSettings settings(columns, n * numSettings, 3, numSettings);
    std::vector<index_t> rows(n), spareRows(n), which(numSettings),
      spareSettings(numSettings);
    const RouteList block{rows.data(), n, spareRows.data()};
    const RouteList every{which.data(), numSettings, spareSettings.data()};
    block.restart();
    every.restart();
    std::vector<double> out(n * numSettings);
    std::vector<std::size_t> leaves(n * numSettings);
    std::size_t numShared = 0;
    const FlatPlace end = routeSettingsBelow(
      FlatTree{{nodes.data(), nodes.size()}}, columns, settings, 0, {}, block,
      every, [&](FlatPlace leaf, RouteList at, RouteList of) {
        numShared += of.count == numSettings ? at.count : 0;
        for (std::size_t k = 0; k < of.count; ++k)
          for (std::size_t m = 0; m < at.count; ++m) {
            out[of.numbers[k] * n + at.numbers[m]] += nodes[leaf.node].value;
            leaves[of.numbers[k] * n + at.numbers[m]] = leaf.leaf;
          }
      });
    check(end.node == nodes.size() && end.leaf == 5,
          "the descent ends past the last leaf");
    return std::tuple(out, leaves, numShared);
  };
  using Values = std::vector<double>;
  using Leaves = std::vector<std::size_t>;
  {
    const auto [out, leaves, numShared] = run({-1, 1});
    check(out == Values({1, 10, 100, 1000, 1, 10, 10000, 10000}),
          "the values of a tree whose last split alone parts the settings");
    check(leaves == Leaves({0, 1, 2, 3, 0, 1, 4, 4}), "and its leaves");
    check(numShared == 2, "rows that no changed split parts are taken once");
  }
  {
    const auto [out, leaves, numShared] = run({2, 1, 3});
    check(out == Values({1, 10, 10000, 10000, 1, 10, 10000, 10000, 1, 10,
                         10000, 10000}) &&
            leaves == Leaves({0, 1, 4, 4, 0, 1, 4, 4, 0, 1, 4, 4}),
          "a leaf's number counts those of a subtree no setting reaches");
    check(numShared == 4, "settings sent one way stay together");
  }
}

// ---- where a descent takes the rows ----------------------------------------

/// A tree with a rule of every kind, on columns drawn at random, its masks
/// drawn too.
struct DrawnTree {
  std::vector<FlatNode> nodes;
  std::vector<std::uint64_t> masks;

  explicit DrawnTree(int depth) { draw(depth); }

private:
  void draw(int depth) {
    if (depth == 0 || runif01() < 0.1) {
      nodes.push_back(leafOf(0.0));
      return;
    }
    const std::size_t j =
      static_cast<std::size_t>(runif01() * static_cast<double>(numColumns));
    FlatNode node = splitAt(j, runif01());
    const auto word = [] {
      return static_cast<std::uint64_t>(runif01() * 4294967296.0) |
             static_cast<std::uint64_t>(runif01() * 4294967296.0) << 32;
    };
    if (numLevels[j] > 63) {
      setFlatKind(node, FlatKind::categoricalPooled);
      node.maskOffset = static_cast<std::uint32_t>(masks.size());
      node.numMaskWords = 2;
      masks.push_back(word());
      masks.push_back(word());
    } else if (numLevels[j] != 0) {
      setFlatKind(node, FlatKind::categoricalInline);
      node.mask = word();
    }
    if (runif01() < 0.5) node.flags |= flatMissingGoesRight;
    nodes.push_back(node);
    draw(depth - 1);
    draw(depth - 1);
  }
};

/// Whether each row reaches once, in each setting, the leaf it reaches by
/// itself.
bool routesAlike(const DrawnTree& drawn, const PredictorSourceColumns& x,
                 const RowSettings& settings) {
  const FlatTree tree{{drawn.nodes.data(), drawn.nodes.size()},
                      drawn.masks.data()};
  const std::size_t n = settings.rowsPerSetting();
  const std::size_t numSettings = settings.numSettings();
  using Reached = std::pair<std::size_t, std::size_t>;
  std::vector<Reached> alone(settings.numRows()), together(settings.numRows());
  routeFlatRows(tree, x, 0, settings.numRows(),
                [&](FlatPlace leaf, const index_t* rows, std::size_t count) {
    for (std::size_t k = 0; k < count; ++k)
      alone[rows[k]] = {leaf.node, leaf.leaf};
  });
  std::vector<index_t> which(numSettings), spareSettings(numSettings);
  const RouteList every{which.data(), numSettings, spareSettings.data()};
  bool once = true;
  std::vector<bool> isReached(settings.numRows());
  forEachRowBlock(0, n, [&](index_t* held, std::size_t count, index_t* spare) {
    const std::size_t begin = held[0];
    const RouteList block{held, count, spare};
    block.restart();
    every.restart();
    routeSettingsBelow(
      tree, x, settings, begin, {}, block, every,
      [&](FlatPlace leaf, RouteList rows, RouteList of) {
        for (std::size_t k = 0; k < of.count; ++k)
          for (std::size_t m = 0; m < rows.count; ++m) {
            const std::size_t row = of.numbers[k] * n + begin + rows.numbers[m];
            once = once && !isReached[row];
            isReached[row] = true;
            together[row] = {leaf.node, leaf.leaf};
          }
      });
  });
  return once && together == alone;
}

void testRoutesAlike() {
  for (std::size_t n : {1, 200, 4097}) {
    const std::vector<double> x = drawRows(n);
    for (const Settings& settings : everySettings) {
      const std::vector<double> stacked = settings.stack(x);
      for (const auto& [layout, name] : layouts) {
        const Held held(stacked, layout);
        const PredictorSource source = held.source(settings.count);
        const PredictorSourceColumns columns(source, source.columnTypes);
        const RowSettings read(columns, source.numRows, numColumns,
                               settings.count);
        bool alike = true;
        for (int k = 0; k < 30 && alike; ++k)
          alike = routesAlike(DrawnTree(6), columns, read);
        check(alike, (std::string("the leaves of ") + std::to_string(n) +
                      " rows, " + settings.name + ", from " + name)
                       .c_str());
      }
    }
  }
}

// ---- the values of every replay --------------------------------------------

enum class Model {
  constant,
  constantWithVariance,
  monotone,
  linear,
  linearOfThree,
  amplitudes,
  categories
};
constexpr std::pair<Model, const char*> models[] = {
  {Model::constant, "constant leaves"},
  {Model::constantWithVariance, "constant leaves and a variance forest"},
  {Model::monotone, "monotone leaves"},
  {Model::linear, "linear leaves"},
  {Model::linearOfThree, "linear leaves of three covariates"},
  {Model::amplitudes, "the forests of an amplitude model"},
  {Model::categories, "a multinomial"}};

constexpr std::size_t numTrain = 300, numTrees = 20, numChains = 2,
                      numDraws = 4, numCategories = 3;

/// Every term of a prediction is in this, as its absolute value.
struct AddAbsolute {
  double* out;

  template <typename Fit>
  void operator()(const Fit& fit, const index_t* rows,
                  std::size_t count) const {
    for (std::size_t k = 0; k < count; ++k)
      out[rows[k]] += std::fabs(fit(rows[k]));
  }
};

/// The columns that the leaves of a model read, none but for linear ones.
std::vector<std::size_t> leafColumnsOf(Model model) {
  switch (model) {
  case Model::linear:
    return {covariate};
  case Model::linearOfThree:
    return {number, covariate, numberOrMissing};
  default:
    return {};
  }
}

/// A fitted sampler and what it was fitted to, whose response spans 1 about 0,
/// so that its fits are the sums of its trees.
class Fitted {
public:
  Fitted(Model model, bool keepTrees)
    : model_(model), keepTrees_(keepTrees),
      leafColumns_(leafColumnsOf(model)), x_(drawRows(numTrain)),
      held_(x_, Layout::values) {
    for (std::size_t i = 0; i < numTrain; ++i) {
      const auto at = [&](std::size_t j) { return x_[j * numTrain + i]; };
      y_.push_back(2.0 * at(number) + at(covariate) + at(sparseNumber) +
                   (at(factor) > 2.0 ? 1.0 : 0.0) +
                   (at(sparseFactor) > 1.0 ? 1.0 : 0.0) +
                   (isNA(at(numberOrMissing)) ? 1.0 : 0.0) +
                   (at(pooledFactor) > 50.0 ? 1.0 : 0.0) + 0.3 * runif01());
      basis_.push_back(runif01() < 0.5 ? -1.0 : 1.0);
      trials_.push_back(1.0);
    }
    const auto [least, most] = std::minmax_element(y_.begin(), y_.end());
    const double low = *least, range = *most - *least;
    for (double& value : y_) value = (value - low) / range - 0.5;
    for (std::size_t k = 0; k < numCategories; ++k)
      for (double value : y_)
        counts_.push_back(
          k == static_cast<std::size_t>((value + 0.5) * 0.999 * numCategories));
    rngs_ = makeRngs();
    sampler_ = make();
    Results none;
    sampler_->run(30, numDraws, none);
  }
  ~Fitted() {
    sampler_.reset();
    for (ext_rng* rng : rngs_) ext_rng_destroy(rng);
  }
  Fitted(const Fitted&) = delete;
  Fitted& operator=(const Fitted&) = delete;

  std::size_t numSlabs() const {
    return numChains * (keepTrees_ ? numDraws : 1);
  }
  /// The values of a row in a draw.
  std::size_t numValues() const {
    return model_ == Model::categories   ? numCategories
           : model_ == Model::amplitudes ? 2
                                         : 1;
  }
  bool hasVariance() const { return model_ == Model::constantWithVariance; }

  /// The fits, or those of each forest, and then the variances.
  std::vector<double> predict(const PredictorSource& source,
                              std::size_t numThreads) const {
    const std::size_t numFits = source.numRows * numValues() * numSlabs();
    std::vector<double> out(
      numFits + (hasVariance() ? source.numRows * numSlabs() : 0));
    const SamplerCapabilities can = sampler_->capabilities();
    if (model_ == Model::amplitudes)
      can.amplitudeCoupling->predictPerForest(source, source.numRows,
                                              numThreads, out.data());
    else
      sampler_->predict(source, source.numRows, nullptr, numThreads,
                        out.data());
    if (hasVariance())
      can.varianceForest->predictVariance(source, source.numRows, numThreads,
                                          out.data() + numFits);
    return out;
  }

  /// The sum of the absolute values of each fit's terms, laid out as the fits:
  /// for a category's probability that of all the categories, which bounds how
  /// far rounding moves it.
  std::vector<double> sizeOfTerms(const PredictorSource& source) const {
    SamplerStateData state;
    sampler_->getState(state);
    const PredictorSourceColumns columns(source, source.columnTypes);
    const std::vector<double> standardized = covariates(source);
    const std::size_t q = leafColumns_.size();
    std::vector<double> sizes;
    for (const ChainStateData& chain : state.chains)
      for (std::size_t d = 0; d < numSlabs() / numChains; ++d) {
        std::vector<double> ofDraw(source.numRows * numValues());
        for (std::size_t f = 0; f < chain.forests.size(); ++f) {
          const ForestStateData& forest = chain.forests[f];
          const auto& trees = keepTrees_ ? forest.savedTrees : forest.trees;
          const auto& masks =
            keepTrees_ ? forest.savedTreeMasks : forest.treeMasks;
          const auto& slopes =
            keepTrees_ ? forest.savedTreeParams : forest.treeParams;
          const std::size_t numInForest =
            trees.size() / (keepTrees_ ? numDraws : 1);
          const AddAbsolute add{ofDraw.data() + f * source.numRows};
          for (std::size_t t = 0; t < numInForest; ++t) {
            const std::size_t at = d * numInForest + t;
            FlatTree tree{{trees[at].data(), trees[at].size()},
                          masks[at].data()};
            if (q == 0) {
              replayConstantLeaves(tree, columns, source.numRows, add);
              continue;
            }
            tree.sideChannel = {slopes[at].data(), slopes[at].size()};
            routeFlatRows(tree, columns, 0, source.numRows,
                          [&](FlatPlace leaf, const index_t* rows,
                              std::size_t count) {
              add(constantFitAt(tree, leaf), rows, count);
              const double* const ofLeaf = slopesAt(tree, leaf, q);
              for (std::size_t j = 0; j < q; ++j)
                add([&](std::size_t i) {
                      return ofLeaf[j] * standardized[i * q + j];
                    },
                    rows, count);
            });
          }
        }
        if (model_ == Model::categories)
          for (std::size_t i = 0; i < source.numRows; ++i) {
            double all = 1.0;
            for (std::size_t k = 0; k < numCategories; ++k)
              all += ofDraw[k * source.numRows + i];
            for (std::size_t k = 0; k < numCategories; ++k)
              ofDraw[k * source.numRows + i] = all;
          }
        sizes.insert(sizes.end(), ofDraw.begin(), ofDraw.end());
      }
    return sizes;
  }

private:
  static std::vector<ext_rng*> makeRngs() {
    std::vector<ext_rng*> rngs;
    for (std::size_t c = 0; c < numChains; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), static_cast<std::uint32_t>(77 + c));
    }
    return rngs;
  }

  std::unique_ptr<SamplerBase> make() const {
    constexpr double sigma = 0.1, df = 3.0, rawScale = 0.378;
    SamplerOptions options;
    options.numTrees = numTrees;
    options.numChains = numChains;
    options.keepTrees = keepTrees_;
    options.numSamplesToStore = numDraws;
    options.numVarianceTrees = hasVariance() ? 10 : 0;
    options.predictors = held_.source(1);
    std::vector<std::int8_t> directions(numColumns);
    if (model_ == Model::monotone) {
      directions[number] = 1;
      options.monotoneDirections = directions.data();
    } else if (!leafColumns_.empty()) {
      options.leafCovariateColumns = leafColumns_.data();
      options.numLeafCovariates = leafColumns_.size();
    }
    if (model_ == Model::amplitudes) {
      AmplitudeSpec spec;
      spec.forests.resize(2);
      for (ForestSpec& forest : spec.forests) forest.forest.numTrees = numTrees;
      spec.forests[1].kind = ForestKind::numeric;
      spec.forests[1].basis = basis_.data();
      return createAmplitudeSampler(x_.data(), y_.data(), numTrain, numColumns,
                                    nullptr, nullptr, sigma, df, rawScale,
                                    options, spec, rngs_.data());
    }
    if (model_ == Model::categories) {
      MultinomialSpec spec;
      spec.forest.numTrees = numTrees;
      spec.numCategories = numCategories;
      spec.counts = counts_.data();
      spec.trials = trials_.data();
      return createMultinomialSampler(x_.data(), numTrain, numColumns, options,
                                      spec, rngs_.data());
    }
    return createSampler(x_.data(), y_.data(), numTrain, numColumns, nullptr,
                         nullptr, ResponseFamily::gaussian, sigma, df, rawScale,
                         options, rngs_.data());
  }

  /// The leaves' covariates at \p source's rows, row after row, standardized
  /// near enough for a size: a missing one is zero.
  std::vector<double> covariates(const PredictorSource& source) const {
    const std::size_t q = leafColumns_.size();
    const PredictorSourceColumns columns(source, source.columnTypes);
    std::vector<double> u(source.numRows * q);
    for (std::size_t j = 0; j < q; ++j) {
      double sum = 0.0, squares = 0.0, count = 0.0;
      for (std::size_t i = 0; i < numTrain; ++i) {
        const double value = x_[leafColumns_[j] * numTrain + i];
        if (isNA(value)) continue;
        sum += value;
        squares += value * value;
        count += 1.0;
      }
      const double mean = sum / count;
      standardizeColumn(columns.column(leafColumns_[j]), 0, source.numRows,
                        mean, std::sqrt(squares / count - mean * mean), q,
                        u.data() + j);
    }
    return u;
  }

  Model model_;
  bool keepTrees_;
  std::vector<std::size_t> leafColumns_;
  std::vector<double> x_, y_, basis_, trials_;
  std::vector<int> counts_;
  Held held_;
  std::vector<ext_rng*> rngs_;
  std::unique_ptr<SamplerBase> sampler_;
};

void testValues() {
  for (const auto& [model, name] : models)
    for (bool keepTrees : {true, false}) {
      const Fitted fitted(model, keepTrees);
      for (std::size_t n : {1, 200, 4097}) {
        const std::vector<double> x = drawRows(n);
        for (const Settings& settings : everySettings) {
          // the layouts are the routes' above, so here they take turns
          const auto& [layout, layoutName] =
            layouts[(n + settings.count) % std::size(layouts)];
          const std::string label =
            std::string(name) + (keepTrees ? ", kept" : ", current") +
            " trees, " + std::to_string(n) + " rows, " + settings.name +
            ", from " + layoutName;
          const Held held(settings.stack(x), layout);
          const PredictorSource source = held.source(settings.count);
          const std::vector<double> plain = fitted.predict(held.source(1), 1);
          const std::vector<double> together = fitted.predict(source, 1);
          const std::vector<double> sizes = fitted.sizeOfTerms(source);
          bool near = true;
          for (std::size_t i = 0; i < plain.size(); ++i)
            near = near && std::fabs(together[i] - plain[i]) <=
                             1e-12 * (i < sizes.size() ? sizes[i] : plain[i]);
          check(near, (label + ": the plain values to rounding").c_str());
          for (std::size_t numThreads : {2, 7}) {
            check(sameBits(fitted.predict(source, numThreads), together),
                  (label + ": the same at any number of threads").c_str());
            if (n > 4096 && keepTrees)
              check(predictPartition().numWorkers == numThreads,
                    (label + ": the threads are used").c_str());
          }
        }
      }
    }
}

/// Settings that the rows are not change no value.
void testWrongNumber() {
  const Fitted fitted(Model::constantWithVariance, true);
  const std::vector<double> x = drawRows(200);
  const Held held(x, Layout::values);
  const std::vector<double> plain = fitted.predict(held.source(1), 1);
  const std::vector<double> halves = fitted.predict(held.source(2), 1);
  bool near = true;
  for (std::size_t i = 0; i < plain.size(); ++i)
    near = near && std::fabs(halves[i] - plain[i]) <= 1e-12;
  check(near, "rows that are no settings have their values all the same");
  check(sameBits(fitted.predict(held.source(7), 1), plain),
        "and so have rows that do not divide into the settings");
}

}  // namespace

void runRowSettingsTests() {
  const std::uint64_t savedRngState = rngState;
  rngState = 20270101u;
  testReadsSettings();
  testTreeByHand();
  testRoutesAlike();
  testValues();
  testWrongNumber();
  rngState = savedRngState;
  printf("ok: row settings\n");
}
