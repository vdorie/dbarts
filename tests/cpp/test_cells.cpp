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

#include <array>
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

enum class LeafKind { constant, monotone, linear, gp };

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
  /// The columns the leaf reads: a linear or gp leaf's covariates, or one the
  /// fit is to increase in.
  std::size_t numLeafColumns = 0;
  Forests forests = Forests::one;
  /// Whether the first column has few cuts or levels and the second more than a
  /// byte counts, where they otherwise have the same number.
  bool unlikeColumns = false;
  /// Whether every tenth row has weight zero.
  bool withZeroWeights = false;

  std::string name() const {
    static const char* const kinds[] = {"cut", "missing left", "missing right",
                                        "factor", "pooled factor"};
    static const char* const leaves[] = {"", ", monotone leaves",
                                         ", linear leaves", ", gp leaves"};
    static const char* const couplings[] = {"", ", amplitudes", ", categories"};
    return std::string(sparse ? "sparse" : "dense") + ", " +
           kinds[static_cast<int>(kind)] +
           (unlikeColumns ? ", unlike columns" : "") +
           (weighted ? ", weighted" : ", unweighted") +
           (withZeroWeights ? " with zeros" : "") +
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
    return leaf == LeafKind::linear || leaf == LeafKind::gp ? numLeafColumns
                                                            : 0;
  }
  std::size_t numForests() const {
    return forests == Forests::one          ? 1
           : forests == Forests::amplitudes ? 2
                                            : numCategories;
  }
  /// Whether the engine makes no such sampler. The residual is held in single
  /// where the weights are the data's own, for one forest of constant leaves.
  bool isRefused() const {
    return single && (withVariance || leaf != LeafKind::constant ||
                      forests != Forests::one);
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
  std::vector<int> counts, trials;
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
    if (cell.withZeroWeights)
      for (std::size_t i = 0; i < numRows; i += 10) weights[i] = 0.0;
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
const Taker gpLeaves{"gp leaves", pathCounts<GPGaussianLeaf>};
const Taker varianceLeaves{"variance leaves", pathCounts<ConstantVarianceLeaf>};
const Taker trees{"trees", pathCounts<Tree>};
const Taker leafMaps{"leaf maps", pathCounts<LeafMap>};
const Taker testRows{"test rows", pathCounts<TestLeafMap>};
const Taker codes{"codes", pathCounts<CodeBlock>};
const Taker flatTrees{"flattened trees", pathCounts<FlatTree>};
const Taker newRows{"new rows", pathCounts<PredictorSourceColumnReader>};

const Taker* const leafTakers[] = {&constantLeaves, &monotoneLeaves,
                                   &linearLeaves, &gpLeaves, &varianceLeaves};
const Taker* const otherTakers[] = {&trees,     &leafMaps,  &testRows,
                                    &codes,     &flatTrees, &newRows};

const Taker& leavesOf(const Cell& cell) {
  switch (cell.leaf) {
    case LeafKind::constant: break;
    case LeafKind::monotone: return monotoneLeaves;
    case LeafKind::linear: return linearLeaves;
    case LeafKind::gp: return gpLeaves;
  }
  return constantLeaves;
}

void clearCounts() {
  for (const Taker* taker : leafTakers) taker->counts.fill(0);
  for (const Taker* taker : otherTakers) taker->counts.fill(0);
}

/// \p path as every kind of leaf together took it.
std::size_t takenByLeaves(Path path) {
  std::size_t result = 0;
  for (const Taker* taker : leafTakers) result += taker->taken(path);
  return result;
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
  {constantLeaves, Path::branchByMoving,
   "not built yet: a branch scored without the lists of rows a tree stores"},
  {monotoneLeaves, Path::branchByMoving,
   "not built yet: a branch scored without the lists of rows a tree stores"},
  {varianceLeaves, Path::branchByMoving,
   "not built yet: a branch scored without the lists of rows a tree stores"},
  {varianceLeaves, Path::leafSumsByLeaf,
   "not built yet: a node that holds the sum of squares of a variance leaf"},
  {varianceLeaves, Path::birthByMoving,
   "not built yet: a node that holds the sum of squares of a variance leaf"},
  {varianceLeaves, Path::splitByMoving,
   "not built yet: a node that holds the sum of squares of a variance leaf"},
  {linearLeaves, Path::leafSumsByLeaf,
   "a linear leaf is scored and drawn from the covariates of its rows"},
  {linearLeaves, Path::birthByMoving,
   "a linear leaf is scored and drawn from the covariates of its rows"},
  {linearLeaves, Path::splitByMoving,
   "a linear leaf is scored and drawn from the covariates of its rows"},
  {linearLeaves, Path::branchByMoving,
   "a linear leaf is scored and drawn from the covariates of its rows"},
  {linearLeaves, Path::covariatesCountedByRow,
   "a loop that sums a leaf's rows is compiled for each number of covariates, "
   "so they end at some one",
   [](const Cell& cell) { return cell.numCovariates() > 4; }},
  {gpLeaves, Path::leafSumsByLeaf,
   "not built yet: sums taken for those gp leaves alone that read them, the "
   "ones too large for a kernel"},
  {gpLeaves, Path::birthByMoving,
   "a gp leaf is scored and drawn from the covariates of its rows"},
  {gpLeaves, Path::splitByMoving,
   "a gp leaf is scored and drawn from the covariates of its rows"},
  {gpLeaves, Path::branchByMoving,
   "a gp leaf is scored and drawn from the covariates of its rows"},
  {gpLeaves, Path::positiveRowsCopied,
   "a row of weight zero has infinite noise, so it is in no kernel that is "
   "scored",
   [](const Cell& cell) { return cell.withZeroWeights; }},
  {newRows, Path::flatCellLookedUp,
   "not built yet: covariates read by the storage of their columns where "
   "others are sparse or come as codes",
   [](const Cell& cell) { return cell.numCovariates() > 0; }},
};

/// Fails for each slow way that was taken and slowWays does not list for the
/// cell. \p name says what was run.
bool tookListedWaysAlone(const Cell& cell, const std::string& name) {
  constexpr std::pair<Path, const char*> slowPaths[] = {
    {Path::leafSumsByLeaf, "summed a tree a leaf at a time"},
    {Path::covariatesCountedByRow, "asked at a row how many covariates it has"},
    {Path::positiveRowsCopied, "copied the kernel of the rows with weight"},
    {Path::birthByMoving, "scored a birth by moving its rows"},
    {Path::splitByMoving, "scored a split by moving its rows"},
    {Path::branchByMoving, "scored a branch by moving its rows"},
    {Path::leafMapWide, "used a map of four bytes a row"},
    {Path::flatCellLookedUp, "read a cell of a prediction by itself"},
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
  for (const Taker* taker : {&leafMaps, &codes, &newRows}) ask(*taker);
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
  } else if (cell.leaf != LeafKind::constant) {
    options.leafCovariateColumns = covariates.data();
    options.numLeafCovariates = covariates.size();
    options.gpLeaves = cell.leaf == LeafKind::gp;
    // leaves on either side of it: a kernel's work grows as the cube
    options.gpMaxLeafSize = 64;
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
/// them once a split, all together, and to reading a covariate of a row once.
class PredictionCheck {
public:
  PredictionCheck(const Cell& cell, SamplerBase& sampler,
                  const SamplerStateData& state)
    : cell_(cell), sampler_(sampler),
      fits_(numRows * numCategories * numSweeps) {
    const ChainStateData& chain = state.chains[0];
    for (const ForestStateData& forest : chain.forests) {
      const auto& replayed = cell.weighted ? forest.savedTrees : forest.trees;
      numMeanSplits_ += numSplits(replayed);
      numCovariateCells_ += replayed.size() * numRows * cell.numCovariates();
    }
    numVarianceSplits_ =
      numSplits(cell.weighted ? chain.savedVarianceTrees : chain.varianceTrees);
  }

  /// Predicts what the sampler has of \p source, \p layout being its name.
  void run(const PredictorSource& source, const char* layout) {
    const SamplerCapabilities can = sampler_.capabilities();
    clearCounts();
    if (can.amplitudeCoupling != nullptr)
      can.amplitudeCoupling->predictPerForest(source, numRows, 1, fits_.data());
    else
      sampler_.predict(source, numRows, nullptr, 1, fits_.data());
    expectQuick(numMeanSplits_, "fits", layout);
    if (can.varianceForest == nullptr) return;
    clearCounts();
    can.varianceForest->predictVariance(source, numRows, 1, fits_.data());
    expectQuick(numVarianceSplits_, "variances", layout);
  }

private:
  void expectQuick(std::size_t numSplitsReplayed, const char* what,
                   const char* layout) const {
    const std::string name = cell_.name() + ", " + what + " predicted from " +
                             (cell_.weighted ? "kept" : "current") +
                             " trees over " + layout;
    check(tookListedWaysAlone(cell_, name),
          (name + ": no slow way but those listed").c_str());
    check(numSplitsReplayed > 0 &&
            flatTrees.taken(Path::flatRowsParted) == numSplitsReplayed,
          (name + ": the rows are parted once a split").c_str());
    check(newRows.taken(Path::flatCellLookedUp) <= numCovariateCells_,
          (name + ": no cell is read by itself but a covariate's").c_str());
  }

  const Cell& cell_;
  SamplerBase& sampler_;
  std::vector<double> fits_;
  std::size_t numMeanSplits_ = 0, numVarianceSplits_ = 0;
  std::size_t numCovariateCells_ = 0;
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
  expect(trees.taken(Path::birthByMoving) == takenByLeaves(Path::birthByMoving),
         "no birth moves its rows but where the move takes that way");
  expect(trees.taken(Path::branchByMoving) ==
           takenByLeaves(Path::splitByMoving) +
             takenByLeaves(Path::branchByMoving),
         "no new rule moves its rows but where the move takes that way");

  if (cell.leaf == LeafKind::constant || cell.leaf == LeafKind::monotone) {
    expect(leaves.taken(Path::leafSumsInRoll) == numMeanTrees * numSweeps,
           "every tree's leaves are summed as its residual is formed");
    expect(leaves.taken(Path::splitInPlace) > 0,
           "splits are scored where their rows lie");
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

  // Each forest's trees are all routed once, and then only those that change. A
  // gp leaf's fits at the test rows are read before the next tree's draw writes
  // over what they are formed from, so its trees come one at a time. Test fits
  // of forests with amplitudes are not built yet.
  const bool testsMean = cell.withTest && cell.forests != Forests::amplitudes;
  const std::size_t numGathers =
    cell.leaf == LeafKind::gp ? numTrees : cell.numForests();
  const std::size_t numTested = testsMean ? numAllTrees : 0;
  const std::size_t routed = testRows.taken(Path::testTreeRouted);
  expect(leaves.taken(Path::testFitsGathered) ==
             (testsMean ? numGathers * numSweeps : 0) &&
           varianceLeaves.taken(Path::testFitsGathered) ==
             (cell.withTest && cell.withVariance ? numSweeps : 0),
         "the test fits come from the map of the test rows' leaves");
  expect(numTested == 0
           ? routed == 0
           : routed >= numTested && routed < numTested * numSweeps,
         "test rows are routed only through trees that changed");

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
      for (LeafKind leaf : {LeafKind::linear, LeafKind::gp}) {
        cell = plain;
        cell.leaf = leaf;
        cell.numLeafColumns = leaf == LeafKind::linear ? 2 : 1;
        cells.push_back(cell);
      }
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

  // a gp leaf with rows of weight zero, which the other leaves multiply out
  cells.push_back({.weighted = true,
                   .withTest = true,
                   .leaf = LeafKind::gp,
                   .numLeafColumns = 1,
                   .withZeroWeights = true});

  // single precision, which only one forest of constant leaves has
  for (LeafKind leaf : {LeafKind::monotone, LeafKind::linear, LeafKind::gp})
    cells.push_back({.single = true, .leaf = leaf, .numLeafColumns = 1});
  for (Forests forests : {Forests::amplitudes, Forests::categories})
    cells.push_back({.single = true, .forests = forests});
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
