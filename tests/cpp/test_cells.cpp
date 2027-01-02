// Which way the sweeps and the predictions go in each composition of a grid, by
// the counts of paths.hpp: every cell takes the quick way, but for the slow
// ones listed here with what would end each, or what keeps it. A program of its
// own, all of it compiled with the counters on and the asserts off, since
// theirs look codes up a row at a time to check the quick way:
// ./test_bartcore cells.
//
// The base grid is every combination of storage, kind of rule, weights,
// precision, variance forest and test rows, with one forest of constant leaves.
// The other cells each cross one thing more with storage and kind of rule, and
// with weights where they change a way: another kind of leaf, several forests,
// columns of unlike numbers of cuts or levels. Every cell predicts, a weighted
// one from the trees it keeps and the others from those in force, by each
// layout its predictors can come in.
//
// Left out, as no choice the engine makes depends on it or as it is tested
// elsewhere:
// - pairs of the added things. The leaf is a type the moves are compiled for
//   and the number of forests is not asked below the forest loop, so neither
//   changes what the other does. Several forests take constant leaves alone.
// - another leaf, or several forests, with no test rows: the base grid shows
//   that those change nothing of the sweep.
// - one-byte codes: a code takes two bytes in every column, however few its
//   cuts. A factor past 63 levels has rules of its own, which are a kind here.
// - a tree past 256 nodes, whose map of leaves takes four bytes a row for good:
//   the leafmap suite holds the wide map to the narrow one. That no small tree
//   has one is asked of every cell.
// - the families of response, which write the weights and the response a sweep
//   reads and choose no loop below that. Whether a tree's weights are summed
//   again each sweep does follow from who writes them; the variance forest and
//   the several forests are the cells where a draw does.
// - the other way a sampler is made, over a store that was built already: the
//   sweep is handed a store in both.
// - the moves off by default that score from a scan of one column (rule_gibbs,
//   growing a tree from its root), threads, and what runs between sweeps: a
//   setter, a restore, a warm start, trees read out node by node.

#include "common.hpp"

#include <algorithm>
#include <array>
#include <set>
#include <utility>

#include <bartcore/paths.hpp>

#ifndef BARTCORE_PATH_COUNTERS
#  error "the counts are compiled in only under BARTCORE_PATH_COUNTERS"
#endif

namespace {

constexpr std::size_t numRows = 150;
/// The columns of a cell's kind. A leaf that reads columns of its own has them
/// after these.
constexpr std::size_t numColumns = 2;
constexpr std::size_t numTrees = 5, numSweeps = 10, numCategories = 3;

/// What a cell's columns are, and so which rules its trees hold. In the two
/// with missing rows, those look like the rows on the side they are named for.
enum class RuleKind { cut, missingLeft, missingRight, factor, pooledFactor };
constexpr RuleKind ruleKinds[] = {RuleKind::cut, RuleKind::missingLeft,
                                  RuleKind::missingRight, RuleKind::factor,
                                  RuleKind::pooledFactor};

enum class LeafKind { constant, monotone, linear };

/// One forest, two that are added with amplitudes, or one a category.
enum class Forests { one, amplitudes, categories };

struct Cell {
  bool sparse = false;
  RuleKind kind = RuleKind::cut;
  bool weighted = false;
  bool single = false;
  bool withVariance = false;
  bool withTest = false;
  LeafKind leaf = LeafKind::constant;
  /// The columns the leaf reads: a linear leaf's covariates, or one the fit is
  /// to increase in.
  std::size_t numLeafColumns = 0;
  Forests forests = Forests::one;
  /// Whether the first column has few cuts or levels and the second more than a
  /// byte counts, where they otherwise have the same number.
  bool unlikeColumns = false;

  std::string name() const {
    static const char* const kinds[] = {"cut", "missing left", "missing right",
                                        "factor", "pooled factor"};
    static const char* const leaves[] = {"", ", monotone leaves",
                                         ", linear leaves"};
    static const char* const couplings[] = {"", ", amplitudes", ", categories"};
    return std::string(sparse ? "sparse" : "dense") + ", " +
           kinds[static_cast<int>(kind)] +
           (unlikeColumns ? ", unlike columns" : "") +
           (weighted ? ", weighted" : ", unweighted") +
           (single ? ", single" : ", double") +
           (withVariance ? ", variance forest" : "") +
           (withTest ? ", test rows" : "") + leaves[static_cast<int>(leaf)] +
           (numLeafColumns > 1
              ? " of " + std::to_string(numLeafColumns) + " columns"
              : "") +
           couplings[static_cast<int>(forests)];
  }

  bool isFactor() const {
    return kind == RuleKind::factor || kind == RuleKind::pooledFactor;
  }
  bool hasMissing() const {
    return kind == RuleKind::missingLeft || kind == RuleKind::missingRight;
  }
  /// The levels of column \p j, 0 for a numeric one.
  std::uint32_t numLevels(std::size_t j) const {
    if (!isFactor() || j >= numColumns) return 0;
    if (unlikeColumns) return j == 0 ? 3 : 300;
    return kind == RuleKind::pooledFactor ? 100 : 9;
  }
  /// The columns whose values a row's fit is formed from.
  std::size_t numCovariates() const {
    return leaf == LeafKind::linear ? numLeafColumns : 0;
  }
  std::size_t numForests() const {
    return forests == Forests::one          ? 1
           : forests == Forests::amplitudes ? 2
                                            : numCategories;
  }
  /// Whether the engine makes no such sampler: linear leaves and categories keep
  /// their residual in double.
  bool isRefused() const {
    return single &&
           (leaf == LeafKind::linear || forests == Forests::categories);
  }
};

/// The rows of a cell. Most cells of a column are zero, a factor's reference
/// level among them, so that it can be held sparse. Both columns move the mean,
/// the second by the sign of the basis where a forest has one, and the second
/// the spread too. A leaf's own columns are dense always, as a covariate must
/// be.
struct Rows {
  std::size_t numAllColumns;
  bool sparse;
  std::vector<double> dense, leafColumns;
  std::vector<int> pointers = {0}, rows;
  std::vector<double> values;
  std::vector<double> y, weights, basis;
  std::vector<int> counts;
  std::vector<double> trials;
  std::vector<std::int32_t> sources;
  std::vector<ColumnKind> kinds;
  std::vector<std::uint32_t> levels;
  std::vector<xint_t> references;
  // the dense columns with a factor's cells as its codes
  std::vector<double> valueCells;
  std::vector<std::int32_t> codeCells, cellChannels;

  explicit Rows(const Cell& cell)
    : numAllColumns(numColumns + cell.numLeafColumns), sparse(cell.sparse),
      references(numAllColumns, 0) {
    std::vector<double> isHigh;
    for (std::size_t j = 0; j < numColumns; ++j) {
      const std::uint32_t numLevels = cell.numLevels(j);
      for (std::size_t i = 0; i < numRows; ++i) {
        const double u = runif01(), v = runif01();
        double value = 0.0;
        if (cell.hasMissing() && u < 0.2) value = std::nan("");
        else if (u > 0.6 && cell.isFactor())
          value = 1.0 + std::floor(v * (numLevels - 1));
        else if (u > 0.6) value = 1.0 + v;
        dense.push_back(value);
        isHigh.push_back(std::isnan(value) ? cell.kind == RuleKind::missingRight
                         : cell.isFactor() ? std::fmod(value, 2.0)
                                           : value > 0.0);
        if (value == 0.0) continue;
        rows.push_back(static_cast<int>(i));
        values.push_back(value);
      }
      pointers.push_back(static_cast<int>(rows.size()));
      sources.push_back(~static_cast<std::int32_t>(j));
    }
    for (std::size_t j = 0; j < cell.numLeafColumns; ++j) {
      for (std::size_t i = 0; i < numRows; ++i)
        leafColumns.push_back(runif01());
      sources.push_back(static_cast<std::int32_t>(j));
    }
    dense.insert(dense.end(), leafColumns.begin(), leafColumns.end());

    for (std::size_t j = 0; j < numAllColumns; ++j) {
      levels.push_back(cell.numLevels(j));
      kinds.push_back(levels[j] != 0 ? ColumnKind::categorical
                                     : ColumnKind::numeric);
      const double* const column = dense.data() + j * numRows;
      if (levels[j] != 0) {
        cellChannels.push_back(
          ~static_cast<std::int32_t>(codeCells.size() / numRows));
        codeCells.insert(codeCells.end(), column, column + numRows);
      } else {
        cellChannels.push_back(
          static_cast<std::int32_t>(valueCells.size() / numRows));
        valueCells.insert(valueCells.end(), column, column + numRows);
      }
    }

    for (std::size_t i = 0; i < numRows; ++i) {
      const double first = isHigh[i], second = isHigh[numRows + i];
      basis.push_back(runif01() < 0.5 ? -1.0 : 1.0);
      const double ofSecond =
        cell.forests == Forests::amplitudes ? basis[i] : 1.0;
      y.push_back(3.0 * (first + ofSecond * second) +
                  (cell.numLeafColumns > 0 ? leafColumns[i] : 0.0) +
                  (0.2 + second) * (runif01() - 0.5));
      // a count where a weight has to be one
      weights.push_back(cell.forests == Forests::categories
                          ? std::floor(1.0 + 3.0 * runif01())
                          : 0.5 + runif01());
      trials.push_back(1);
    }
    for (std::size_t k = 0; k < numCategories; ++k)
      for (std::size_t i = 0; i < numRows; ++i)
        counts.push_back(k == static_cast<std::size_t>(
                                isHigh[i] + isHigh[numRows + i]));
  }

  /// The rows as the sampler is made of them and as its test rows, their
  /// columns in the storage of the cell.
  PredictorSource source() const {
    return mixedPredictorSource(
      numRows, numAllColumns, sparse ? leafColumns.data() : dense.data(),
      sparse ? pointers.data() : nullptr, sparse ? rows.data() : nullptr,
      sparse ? values.data() : nullptr, sparse ? sources.data() : nullptr,
      kinds.data(), levels.data(), references.data());
  }
  /// The same rows as columns of values and columns of codes, all dense, as the
  /// C interface may give them.
  PredictorSource valuesAndCodes() const {
    PredictorSource view = densePredictorSource(
      valueCells.data(), numRows, numAllColumns, kinds.data(), levels.data());
    view.denseCodes = codeCells.data();
    view.denseChannels = cellChannels.data();
    return view;
  }
};

/// Whether \p node is a rule of the kind the cell is there for, on one of its
/// own columns.
bool isRuleOf(const Cell& cell, const FlatNode& node) {
  if (node.variable == invalidVariable ||
      static_cast<std::size_t>(node.variable) >= numColumns)
    return false;
  const bool missingGoesRight = (node.flags & flatMissingGoesRight) != 0;
  switch (cell.kind) {
    case RuleKind::cut: return flatKindOf(node) == FlatKind::ordinal;
    case RuleKind::missingLeft: return !missingGoesRight;
    case RuleKind::missingRight: return missingGoesRight;
    case RuleKind::factor:
    case RuleKind::pooledFactor:
      return flatKindOf(node) ==
             (cell.numLevels(static_cast<std::size_t>(node.variable)) > 63
                ? FlatKind::categoricalPooled
                : FlatKind::categoricalInline);
  }
  return false;
}
/// Whether \p trees hold a rule of the cell's kind, on each of its columns
/// where those are unlike.
bool holdRuleOf(const Cell& cell,
                const std::vector<std::vector<FlatNode>>& trees) {
  std::array<bool, numColumns> held{};
  for (const std::vector<FlatNode>& tree : trees)
    for (const FlatNode& node : tree)
      if (isRuleOf(cell, node))
        held[static_cast<std::size_t>(node.variable)] = true;
  return cell.unlikeColumns ? held[0] && held[1] : held[0] || held[1];
}

std::size_t numSplits(const std::vector<std::vector<FlatNode>>& trees) {
  std::size_t result = 0;
  for (const std::vector<FlatNode>& tree : trees)
    for (const FlatNode& node : tree)
      result += node.variable != invalidVariable ? 1 : 0;
  return result;
}

void noteSplitColumns(const std::vector<std::vector<FlatNode>>& trees,
                      std::set<std::int32_t>& columns) {
  for (const auto& tree : trees)
    for (const FlatNode& node : tree) columns.insert(node.variable);
}

// ---- the counts ------------------------------------------------------------

/// What takes the ways counted, and its counts.
struct Taker {
  const char* name;
  std::array<std::size_t, static_cast<std::size_t>(Path::count)>& counts;

  std::size_t taken(Path path) const {
    return counts[static_cast<std::size_t>(path)];
  }
};
const Taker constantLeaves{"constant leaves", pathCounts<ConstantGaussianLeaf>};
const Taker monotoneLeaves{"monotone leaves",
                           pathCounts<MonotoneConstantGaussianLeaf>};
const Taker linearLeaves{"linear leaves", pathCounts<LinearGaussianLeaf>};
const Taker varianceLeaves{"variance leaves", pathCounts<ConstantVarianceLeaf>};
const Taker leafMaps{"leaf maps", pathCounts<LeafMap>};
const Taker testRows{"test rows", pathCounts<TestLeafMap>};
const Taker codes{"codes", pathCounts<CodeBlock>};
const Taker flatTrees{"flattened trees", pathCounts<FlatTree>};

const Taker* const leafTakers[] = {&constantLeaves, &monotoneLeaves,
                                   &linearLeaves, &varianceLeaves};
const Taker* const otherTakers[] = {&leafMaps, &testRows, &codes,
                                    &flatTrees};

const Taker& leavesOf(const Cell& cell) {
  switch (cell.leaf) {
    case LeafKind::constant: break;
    case LeafKind::monotone: return monotoneLeaves;
    case LeafKind::linear: return linearLeaves;
  }
  return constantLeaves;
}

void clearCounts() {
  for (const Taker* taker : leafTakers) taker->counts.fill(0);
  for (const Taker* taker : otherTakers) taker->counts.fill(0);
}

// ---- the slow ways ---------------------------------------------------------

/// A slow way, what has to be built before the entry can go or what keeps it,
/// and the cells that may take it, where isFor is null each that has its taker.
struct SlowWay {
  const Taker& by;
  Path path;
  const char* why;
  bool (*isFor)(const Cell&) = nullptr;
  bool seen = false;
};
SlowWay slowWays[] = {
  {linearLeaves, Path::leafSumsByLeaf,
   "a linear leaf's U'WU is summed over its listed rows once, a pass over the "
   "rows of every leaf being the slower way to it"},
  {linearLeaves, Path::splitListed,
   "not built yet: a linear leaf's sums of a split taken where its rows lie"},
  {linearLeaves, Path::covariatesCountedByRow,
   "a loop that sums or fits a leaf's rows is compiled for each number of "
   "covariates, so they end at some one",
   [](const Cell& cell) { return cell.numCovariates() > 4; }},
};

/// Fails for each slow way that was taken and slowWays does not list for the
/// cell. \p name says what was run.
bool tookListedWaysAlone(const Cell& cell, const std::string& name) {
  constexpr std::pair<Path, const char*> slowPaths[] = {
    {Path::leafSumsByLeaf, "summed a tree a leaf at a time"},
    {Path::covariatesCountedByRow, "asked at a row how many covariates it has"},
    {Path::splitListed, "scored a split by listing its rows"},
    {Path::leafMapWide, "used a map of four bytes a row"},
    {Path::codeLookedUp, "looked up a row's code by itself"}};
  bool listedAlone = true;
  const auto ask = [&](const Taker& by) {
    for (const auto& [path, what] : slowPaths) {
      if (by.taken(path) == 0) continue;
      bool listed = false;
      for (SlowWay& way : slowWays)
        if (&way.by == &by && way.path == path &&
            (way.isFor == nullptr || way.isFor(cell)))
          way.seen = listed = true;
      if (listed) continue;
      listedAlone = false;
      std::printf("%s: the %s %s, %zu times\n", name.c_str(), by.name, what,
                  by.taken(path));
    }
  };
  for (const Taker* taker : leafTakers) ask(*taker);
  for (const Taker* taker : {&leafMaps, &codes}) ask(*taker);
  return listedAlone;
}

// ---- a cell ----------------------------------------------------------------

/// Sets the probability of each Metropolis move, of one forest's options.
template <typename Options>
void setMoves(Options& options) {
  options.numTrees = numTrees;
  options.birthOrDeathProbability = 0.5;
  options.swapProbability = 0.1;
  options.changeProbability = 0.3;
  options.perturbProbability = 0.1;
}

/// The sampler of a cell, null where the engine refuses it.
std::unique_ptr<SamplerBase> makeSampler(const Cell& cell, const Rows& rows,
                                         ext_rng* rng) {
  constexpr double sigma = 1.0, df = 3.0, rawScale = 0.378;
  const std::size_t p = rows.numAllColumns;
  const double* const x = cell.sparse ? nullptr : rows.dense.data();
  const double* const weights = cell.weighted ? rows.weights.data() : nullptr;

  SamplerOptions options;
  setMoves(options);
  options.fp32Residual = cell.single;
  options.numVarianceTrees = cell.withVariance ? numTrees : 0;
  options.sparseDensityThreshold = 1.0;
  options.predictors = rows.source();
  options.keepTrees = cell.weighted;
  options.numSamplesToStore = numSweeps;
  // the grid is given, since one made from the rows has fewer cuts than they
  // have values
  std::vector<std::vector<double>> cuts(p);
  if (cell.unlikeColumns) {
    cuts[0] = {0.5, 1.0, 1.5};
    for (int k = 1; k <= 1000; ++k) cuts[1].push_back(k / 500.5);
    options.suppliedCutGrid.points = &cuts;
  }
  std::vector<std::int8_t> directions(p, 0);
  std::vector<std::size_t> covariates;
  for (std::size_t j = numColumns; j < p; ++j) {
    directions[j] = 1;
    covariates.push_back(j);
  }
  if (cell.leaf == LeafKind::monotone) {
    if (!cell.isFactor()) directions[0] = 1;
    options.monotoneDirections = directions.data();
  } else if (cell.leaf == LeafKind::linear) {
    options.leafCovariateColumns = covariates.data();
    options.numLeafCovariates = covariates.size();
  }

  switch (cell.forests) {
    case Forests::one: break;
    case Forests::amplitudes: {
      AmplitudeSpec spec;
      spec.forests.resize(2);
      for (ForestSpec& forest : spec.forests) setMoves(forest.forest);
      spec.forests[1].kind = ForestKind::numeric;
      spec.forests[1].basis = rows.basis.data();
      return createAmplitudeSampler(x, rows.y.data(), numRows, p, weights,
                                    nullptr, sigma, df, rawScale, options, spec,
                                    &rng);
    }
    case Forests::categories: {
      MultinomialSpec spec;
      setMoves(spec.forest);
      spec.numCategories = numCategories;
      spec.counts = rows.counts.data();
      spec.trials = rows.trials.data();
      spec.weights = weights;
      return createMultinomialSampler(x, numRows, p, options, spec, &rng);
    }
  }
  return createSampler(x, rows.y.data(), numRows, p, weights, nullptr,
                       ResponseFamily::gaussian, sigma, df, rawScale, options,
                       &rng);
}

/// Whether every forest of \p state holds a rule of the cell's kind.
bool holdsRules(const Cell& cell, const SamplerStateData& state) {
  const ChainStateData& chain = state.chains[0];
  bool result = !cell.withVariance || holdRuleOf(cell, chain.varianceTrees);
  for (const ForestStateData& forest : chain.forests)
    result = result && holdRuleOf(cell, forest.trees);
  return result;
}

/// Predicts rows from one sampler and holds each tree it replays to parting
/// them once a split, all together, and where they are settings to parting the
/// settings in place of the rows.
class PredictionCheck {
public:
  PredictionCheck(const Cell& cell, SamplerBase& sampler,
                  const SamplerStateData& state)
    : cell_(cell), sampler_(sampler),
      fits_(3 * numRows * numCategories * numSweeps) {
    const ChainStateData& chain = state.chains[0];
    for (const ForestStateData& forest : chain.forests) {
      const auto& replayed = cell.weighted ? forest.savedTrees : forest.trees;
      numMeanSplits_ += numSplits(replayed);
      noteSplitColumns(replayed, meanColumns_);
    }
    const auto& replayed =
      cell.weighted ? chain.savedVarianceTrees : chain.varianceTrees;
    numVarianceSplits_ = numSplits(replayed);
    noteSplitColumns(replayed, varianceColumns_);
  }

  /// Predicts what the sampler has of \p source, \p layout being its name.
  void run(const PredictorSource& source, const char* layout) {
    predict(source, [&](bool ofVariance) {
      const std::size_t numReplayed =
        ofVariance ? numVarianceSplits_ : numMeanSplits_;
      expect(ofVariance, layout,
             numReplayed > 0 &&
               flatTrees.taken(Path::flatRowsParted) == numReplayed &&
               flatTrees.taken(Path::settingsParted) == 0,
             "the rows are parted once a split");
    });
  }

  /// Predicts \p dense, rows in a matrix, at two values of their first column,
  /// and with linear leaves of their first covariate too, which gives each leaf
  /// another fit in the two.
  void runSettings(const std::vector<double>& dense) {
    expectSettingsParted(dense, {0}, "two settings");
    if (cell_.leaf == LeafKind::linear)
      expectSettingsParted(dense, {0, numColumns},
                           "two settings of a leaf's covariate too");
  }

  /// Predicts \p dense with its first column as it is and turned around, and
  /// then as it is once more: settings of the same cells go down a tree
  /// together, so that the third takes no row test of its own.
  void runSettingsAlike(const std::vector<double>& dense) {
    const std::vector<double> given(dense.begin(), dense.begin() + numRows);
    const std::vector<double> turned(given.rbegin(), given.rend());
    std::size_t numParted[2];
    predictSettings(dense, {0}, {given, turned}, [&](bool ofVariance) {
      numParted[ofVariance] = flatTrees.taken(Path::flatRowsParted);
    });
    predictSettings(dense, {0}, {given, turned, given}, [&](bool ofVariance) {
      expect(ofVariance, "settings by row, two of them alike",
             flatTrees.taken(Path::flatRowsParted) == numParted[ofVariance],
             "those alike are parted once");
    });
  }

private:
  /// Predicts \p dense at two values of its columns \p changed, the first among
  /// them, and holds the trees to parting the settings there.
  void expectSettingsParted(const std::vector<double>& dense,
                            const std::vector<std::size_t>& changed,
                            const char* layout) {
    const std::vector<double> low(numRows, 0.0), high(numRows, 1.0);
    predictSettings(dense, changed, {low, high}, [&](bool ofVariance) {
      // every leaf of a tree has rows, so those of its uppermost splits on a
      // changed column do
      const auto& columns = ofVariance ? varianceColumns_ : meanColumns_;
      const bool splitsChanged =
        std::any_of(changed.begin(), changed.end(), [&](std::size_t j) {
          return columns.count(static_cast<std::int32_t>(j)) != 0;
        });
      expect(ofVariance, layout,
             flatTrees.taken(Path::flatRowsParted) <=
                 (ofVariance ? numVarianceSplits_ : numMeanSplits_) &&
               (flatTrees.taken(Path::settingsParted) > 0) == splitsChanged,
             "the settings are parted in place of the rows, once a split");
    });
  }

  /// predict() of \p dense at a setting for each of \p inPlace, which stand in
  /// place of each of its columns \p changed.
  template <typename Look>
  void predictSettings(const std::vector<double>& dense,
                       const std::vector<std::size_t>& changed,
                       const std::vector<std::vector<double>>& inPlace,
                       const Look& look) {
    const std::size_t numSettings = inPlace.size();
    std::vector<double> stacked;
    stacked.reserve(numSettings * dense.size());
    for (std::size_t j = 0; j < dense.size() / numRows; ++j)
      for (const std::vector<double>& values : inPlace) {
        const bool isChanged =
          std::find(changed.begin(), changed.end(), j) != changed.end();
        const double* const column =
          isChanged ? values.data() : dense.data() + j * numRows;
        stacked.insert(stacked.end(), column, column + numRows);
      }
    PredictorSource source = densePredictorSource(
      stacked.data(), numSettings * numRows, dense.size() / numRows);
    source.numSettings = numSettings;
    predict(source, look);
  }

  /// Predicts what the sampler has of \p source, calling look(ofVariance) after
  /// each part with the counts it left.
  template <typename Look>
  void predict(const PredictorSource& source, const Look& look) {
    const SamplerCapabilities can = sampler_.capabilities();
    clearCounts();
    if (can.amplitudeCoupling != nullptr)
      can.amplitudeCoupling->predictPerForest(source, source.numRows, 1,
                                              fits_.data());
    else
      sampler_.predict(source, source.numRows, nullptr, 1, fits_.data());
    look(false);
    if (can.varianceForest == nullptr) return;
    clearCounts();
    can.varianceForest->predictVariance(source, source.numRows, 1,
                                        fits_.data());
    look(true);
  }

  void expect(bool ofVariance, const char* layout, bool condition,
              const char* what) const {
    const std::string name =
      cell_.name() + (ofVariance ? ", variances" : ", fits") +
      " predicted from " + (cell_.weighted ? "kept" : "current") +
      " trees over " + layout;
    check(tookListedWaysAlone(cell_, name),
          (name + ": no slow way but those listed").c_str());
    check(condition, (name + ": " + what).c_str());
  }

  const Cell& cell_;
  SamplerBase& sampler_;
  std::vector<double> fits_;
  std::size_t numMeanSplits_ = 0, numVarianceSplits_ = 0;
  std::set<std::int32_t> meanColumns_, varianceColumns_;
};

/// Runs a cell and holds its sweeps and its predictions to the quick ways.
void runCell(const Cell& cell, ext_rng* rng) {
  const std::string name = cell.name();
  const auto expect = [&](bool condition, const char* what) {
    check(condition, (name + ": " + what).c_str());
  };

  const Rows rows(cell);
  auto sampler = makeSampler(cell, rows, rng);
  expect((sampler == nullptr) == cell.isRefused(),
         "it is made, or refused, as listed");
  if (sampler == nullptr) return;

  const std::size_t numLocations = sampler->shape().numReportedLocations;
  std::vector<double> testFits(numRows * numLocations * numSweeps);
  std::vector<double> varianceTestFits(numRows * numSweeps);
  Results results;
  results.numReportedLocations = numLocations;
  if (cell.withTest) {
    built(sampler->setTestData(rows.source()));
    if (cell.forests == Forests::amplitudes)
      sampler->capabilities().amplitudeCoupling->setTestBasis(
        1, rows.basis.data(), 1);
    results.testFits = testFits.data();
    if (cell.withVariance) results.varianceTestFits = varianceTestFits.data();
  }
  clearCounts();
  sampler->run(0, numSweeps, results);

  // each forest's trees, then the variance forest's
  const Taker& leaves = leavesOf(cell);
  const std::size_t numMeanTrees = cell.numForests() * numTrees;
  const std::size_t numAllTrees =
    numMeanTrees + (cell.withVariance ? numTrees : 0);
  expect(tookListedWaysAlone(cell, name), "no slow way but those listed");

  // no linear leaf has U'WU held in the first sweep
  const std::size_t numListed = cell.leaf == LeafKind::linear ? 1 : 0;
  expect(leaves.taken(Path::leafSumsInRoll) ==
           numMeanTrees * (numSweeps - numListed),
         "every tree's leaves are summed as its residual is formed");
  if (cell.leaf == LeafKind::constant || cell.leaf == LeafKind::monotone) {
    expect(leaves.taken(Path::splitInPlace) > 0,
           "splits are scored where their rows lie");
    expect((leaves.taken(Path::leafSumsManyRows) > 0) ==
             (leafLoops() != nullptr),
           "and summed many rows at a time where the processor can");
    // the few sweeps of a cell may have no such rule, and one over a node of 4
    // of a cell's rows or fewer, under 1 in 32 of them, is rightly listed: no
    // cell has one
    expect(leafLoops() == nullptr || cell.sparse || cell.isFactor() ||
             leaves.taken(Path::branchListed) == 0,
           "nor is a rule above another split scored by listing its rows, where "
           "the rules are cuts of dense columns");
    // a draw writes the weights a sweep reads beside a variance forest, and one
    // of several forests has its own multiplier or latents in them
    const bool weightsMove = cell.withVariance || cell.numForests() > 1;
    expect(leaves.taken(Path::leafWeightsSummed) ==
             (weightsMove     ? numMeanTrees * numSweeps
              : cell.weighted ? numMeanTrees
                              : 0),
           "weights that stand are summed in the first sweep alone");
  } else {
    expect(leaves.taken(Path::leafRowsKept) > 0,
           "a leaf whose rows are the same is not worked out again");
  }

  if (cell.withVariance)
    expect(varianceLeaves.taken(Path::leafSumsInRoll) == numTrees * numSweeps &&
             varianceLeaves.taken(Path::leafWeightsSummed) == 0 &&
             varianceLeaves.taken(Path::splitInPlace) > 0,
           "a variance tree's leaves are summed as its squares are formed and "
           "its splits scored where their rows lie");

  // Each forest's trees are all routed once, and then only those that change.
  const std::size_t numTested = cell.withTest ? numAllTrees : 0;
  const std::size_t routed = testRows.taken(Path::testTreeRouted);
  expect(leaves.taken(Path::testFitsGathered) ==
             (cell.withTest ? cell.numForests() * numSweeps : 0) &&
           varianceLeaves.taken(Path::testFitsGathered) ==
             (cell.withTest && cell.withVariance ? numSweeps : 0),
         "the test fits come from the map of the test rows' leaves");
  expect(numTested == 0
           ? routed == 0
           : routed >= numTested && routed < numTested * numSweeps,
         "test rows are routed only through trees that changed");

  if (cell.withTest && cell.forests == Forests::amplitudes) {
    // a basis is what a forest is multiplied by, and no tree reads it
    std::vector<double> basis(rows.basis);
    for (double& value : basis) value *= 0.5;
    AmplitudeCoupling& coupling = *sampler->capabilities().amplitudeCoupling;
    expect(coupling.setForestBasis(1, basis.data(), 1), "its basis changes");
    coupling.setTestBasis(1, basis.data(), 1);
    clearCounts();
    sampler->run(0, 1, results);
    expect(testRows.taken(Path::testTreeRouted) < numTested,
           "a changed basis routes no test row again");
    // the sampler borrows the test basis
    coupling.setTestBasis(1, rows.basis.data(), 1);
  }

  SamplerStateData state;
  sampler->getState(state);
  // a few cells end the sweeps without one of their rules, by the draws alone
  for (int extra = 0; extra < 20 && !holdsRules(cell, state); ++extra) {
    sampler->run(0, 1, results);
    sampler->getState(state);
  }
  expect(holdsRules(cell, state), "its trees hold its rules");
  const ColumnStore& data = sampler->data();
  bool holdsColumns = true;
  for (std::size_t j = 0; j < numColumns; ++j)
    holdsColumns = holdsColumns && data.columnIsSparse(j) == cell.sparse;
  if (cell.unlikeColumns && !cell.isFactor())
    holdsColumns =
      holdsColumns && data.numCuts[0] < 256 && data.numCuts[1] > 256;
  expect(holdsColumns, "its columns are stored and cut as it asks");

  PredictionCheck prediction(cell, *sampler, state);
  if (cell.sparse) {
    prediction.run(rows.source(), "sparse columns");
  } else {
    prediction.run(densePredictorSource(rows.dense.data(), numRows,
                                        rows.numAllColumns),
                   "a matrix");
    prediction.run(rows.valuesAndCodes(), "values and codes");
  }
  prediction.runSettings(rows.dense);
  prediction.runSettingsAlike(rows.dense);
}

/// The cells of every grid, each once.
std::vector<Cell> allCells() {
  std::vector<Cell> cells;
  for (int bits = 0; bits < 32; ++bits)
    for (RuleKind kind : ruleKinds)
      cells.push_back({.sparse = (bits & 1) != 0,
                       .kind = kind,
                       .weighted = (bits & 2) != 0,
                       .single = (bits & 4) != 0,
                       .withVariance = (bits & 8) != 0,
                       .withTest = (bits & 16) != 0});

  for (bool sparse : {false, true})
    for (RuleKind kind : ruleKinds) {
      // weights change the way of a leaf that is scored from sums, so the
      // monotone one has both; the rest have them with every second kind, the
      // other half in the other storage
      const bool weighted = sparse != (static_cast<int>(kind) % 2 == 0);
      const Cell plain{.sparse = sparse,
                       .kind = kind,
                       .weighted = weighted,
                       .withTest = true};
      Cell cell = plain;
      cell.leaf = LeafKind::monotone;
      cell.numLeafColumns = 1;
      cells.push_back(cell);
      cell.weighted = !weighted;
      cells.push_back(cell);
      cell = plain;
      cell.leaf = LeafKind::linear;
      cell.numLeafColumns = 2;
      cells.push_back(cell);
      for (Forests forests : {Forests::amplitudes, Forests::categories}) {
        cell = plain;
        cell.forests = forests;
        cells.push_back(cell);
      }
      // the unlike factors are one held in a word and one pooled already
      if (kind != RuleKind::pooledFactor) {
        cell = plain;
        cell.unlikeColumns = true;
        cells.push_back(cell);
      }
    }

  // the other loops over a linear leaf's rows, and the first number with none
  for (std::size_t numCovariates : {1, 3, 4, 5})
    cells.push_back({.withTest = true,
                     .leaf = LeafKind::linear,
                     .numLeafColumns = numCovariates});

  // single precision, which linear leaves and categories do not take
  cells.push_back(
    {.single = true, .leaf = LeafKind::linear, .numLeafColumns = 1});
  for (bool weighted : {false, true}) {
    cells.push_back({.weighted = weighted,
                     .single = true,
                     .leaf = LeafKind::monotone,
                     .numLeafColumns = 1});
    cells.push_back(
      {.weighted = weighted, .single = true, .forests = Forests::amplitudes});
  }
  cells.push_back({.single = true, .forests = Forests::categories});
  return cells;
}

}  // namespace

int main() {
  readyTestProcess();
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  check(rng != NULL && ext_rng_setSeed(rng, 42) == 0, "a generator is made");
  for (const Cell& cell : allCells()) runCell(cell, rng);
  ext_rng_destroy(rng);

  for (const SlowWay& way : slowWays)
    check(way.seen, (std::string("a listed slow way of the ") + way.by.name +
                     " is taken: " + way.why)
                      .c_str());

  if (failures > 0) {
    std::printf("%d failure(s)\n", failures);
    return 1;
  }
  std::printf("all tests passed\n");
  return 0;
}
