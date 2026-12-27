// Which way the sweeps go in each composition of a grid, by the counts of
// paths.hpp: every cell takes the quick way, but for the slow ones listed here
// with what would end each. A program of its own, all of it compiled with
// the counters on and the asserts off, since theirs look codes up a row at a
// time to check the quick way: ./test_bartcore cells.

#include "common.hpp"

#include <utility>

#include <bartcore/paths.hpp>

#ifndef BARTCORE_PATH_COUNTERS
#  error "the counts are compiled in only under BARTCORE_PATH_COUNTERS"
#endif

namespace {

constexpr std::size_t numRows = 300, numColumns = 2;
constexpr std::size_t numTrees = 5, numSweeps = 10;

/// What a cell's columns are, and so which rules its trees hold. In the two
/// with missing rows, those look like the rows on the side they are named for.
enum class RuleKind { cut, missingLeft, missingRight, factor, pooledFactor };

struct Cell {
  bool sparse;
  RuleKind kind;
  bool weighted;
  bool single;
  bool withVariance;
  bool withTest;

  std::string name() const {
    static const char* const kinds[] = {"cut", "missing left", "missing right",
                                        "factor", "pooled factor"};
    return std::string(sparse ? "sparse" : "dense") + ", " +
           kinds[static_cast<int>(kind)] +
           (weighted ? ", weighted" : ", unweighted") +
           (single ? ", single" : ", double") +
           (withVariance ? ", variance forest" : "") +
           (withTest ? ", test rows" : "");
  }

  bool isFactor() const {
    return kind == RuleKind::factor || kind == RuleKind::pooledFactor;
  }
  bool hasMissing() const {
    return kind == RuleKind::missingLeft || kind == RuleKind::missingRight;
  }
};

/// The rows of a cell. Most cells of a column are zero, a factor's reference
/// level among them, so that it can be held sparse; the first column moves the
/// mean and the second the spread.
struct Rows {
  std::vector<double> dense;
  std::vector<int> pointers = {0}, rows;
  std::vector<double> values;
  std::vector<double> y, weights;
  std::vector<std::int32_t> sources;
  std::vector<ColumnKind> kinds;
  std::vector<std::uint32_t> counts;
  std::vector<xint_t> references = std::vector<xint_t>(numColumns, 0);
  bool sparse;

  explicit Rows(const Cell& cell) : sparse(cell.sparse) {
    const std::uint32_t numLevels =
      cell.kind == RuleKind::pooledFactor ? 100u : cell.isFactor() ? 9u : 0u;
    std::vector<double> isHigh;
    for (std::size_t j = 0; j < numColumns; ++j) {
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
      kinds.push_back(cell.isFactor() ? ColumnKind::categorical
                                      : ColumnKind::numeric);
      counts.push_back(numLevels);
    }
    for (std::size_t i = 0; i < numRows; ++i) {
      y.push_back(3.0 * isHigh[i] +
                  (0.2 + isHigh[numRows + i]) * (runif01() - 0.5));
      weights.push_back(0.5 + runif01());
    }
  }

  PredictorSource source() const {
    return mixedPredictorSource(
      numRows, numColumns, sparse ? nullptr : dense.data(),
      sparse ? pointers.data() : nullptr, sparse ? rows.data() : nullptr,
      sparse ? values.data() : nullptr, sparse ? sources.data() : nullptr,
      kinds.data(), counts.data(), references.data());
  }
};

/// Whether \p node is a rule of the kind the cell is there for.
bool isRuleOf(const Cell& cell, const FlatNode& node) {
  if (node.variable == invalidVariable) return false;
  const bool missingGoesRight = (node.flags & flatMissingGoesRight) != 0;
  switch (cell.kind) {
    case RuleKind::cut: return flatKindOf(node) == FlatKind::ordinal;
    case RuleKind::missingLeft: return !missingGoesRight;
    case RuleKind::missingRight: return missingGoesRight;
    case RuleKind::factor:
      return flatKindOf(node) == FlatKind::categoricalInline;
    case RuleKind::pooledFactor:
      return flatKindOf(node) == FlatKind::categoricalPooled;
  }
  return false;
}
bool holdsRuleOf(const Cell& cell,
                 const std::vector<std::vector<FlatNode>>& trees) {
  for (const std::vector<FlatNode>& tree : trees)
    for (const FlatNode& node : tree)
      if (isRuleOf(cell, node)) return true;
  return false;
}

// ---- the slow ways ---------------------------------------------------------

/// The trees whose counts are read.
enum class TreesOf { mean, variance };

/// A slow way that the trees of a forest take in every cell that has one, and
/// what has to be built before the entry can go.
struct SlowWay {
  TreesOf forest;
  Path path;
  const char* until;
  bool seen = false;
};
SlowWay slowWays[] = {
  {TreesOf::mean, Path::branchByMoving,
   "not built yet: a branch scored without the lists of rows a tree stores"},
  {TreesOf::variance, Path::branchByMoving,
   "not built yet: a branch scored without the lists of rows a tree stores"},
  {TreesOf::variance, Path::leafSumsByLeaf,
   "not built yet: a node that holds the sum of squares of a variance leaf"},
  {TreesOf::variance, Path::birthByMoving,
   "not built yet: a node that holds the sum of squares of a variance leaf"},
  {TreesOf::variance, Path::splitByMoving,
   "not built yet: a node that holds the sum of squares of a variance leaf"},
};

template <typename Of>
std::size_t taken(Path path) {
  return pathCounts<Of>[static_cast<std::size_t>(path)];
}

/// Fails for each slow way the trees of leaf model \p L took and slowWays does
/// not list.
template <typename L>
bool tookListedWaysAlone(TreesOf forest, const std::string& name) {
  constexpr std::pair<Path, const char*> slowPaths[] = {
    {Path::leafSumsByLeaf, "summed a tree a leaf at a time"},
    {Path::birthByMoving, "scored a birth by moving its rows"},
    {Path::splitByMoving, "scored a split by moving its rows"},
    {Path::branchByMoving, "scored a branch by moving its rows"}};
  bool listedAlone = true;
  for (const auto& [path, what] : slowPaths) {
    if (taken<L>(path) == 0) continue;
    bool listed = false;
    for (SlowWay& way : slowWays)
      if (way.forest == forest && way.path == path) way.seen = listed = true;
    if (listed) continue;
    listedAlone = false;
    std::printf("%s: the %s forest %s, %zu times\n", name.c_str(),
                forest == TreesOf::mean ? "mean" : "variance", what,
                taken<L>(path));
  }
  return listedAlone;
}

// ---- a cell ----------------------------------------------------------------

void clearCounts() {
  pathCounts<ConstantGaussianLeaf>.fill(0);
  pathCounts<ConstantVarianceLeaf>.fill(0);
  pathCounts<TestLeafMap>.fill(0);
  pathCounts<Tree>.fill(0);
  pathCounts<CodeBlock>.fill(0);
}

/// Runs a cell and holds it to the quick ways.
void runCell(const Cell& cell, ext_rng* rng) {
  const std::string name = cell.name();
  const auto expect = [&](bool condition, const char* what) {
    check(condition, (name + ": " + what).c_str());
  };

  const Rows rows(cell);
  SamplerOptions options;
  options.numTrees = numTrees;
  // each Metropolis move
  options.birthOrDeathProbability = 0.5;
  options.swapProbability = 0.1;
  options.changeProbability = 0.3;
  options.perturbProbability = 0.1;
  options.fp32Residual = cell.single;
  options.numVarianceTrees = cell.withVariance ? numTrees : 0;
  options.sparseDensityThreshold = 1.0;
  options.predictors = rows.source();
  auto sampler = createSampler(
    cell.sparse ? nullptr : rows.dense.data(), rows.y.data(), numRows,
    numColumns, cell.weighted ? rows.weights.data() : nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.378, options, &rng);
  // the residual is held in double where the weights are the variance trees'
  const bool isRefused = cell.single && cell.withVariance;
  expect((sampler == nullptr) == isRefused, "it is made, or refused, as listed");
  if (sampler == nullptr) return;

  std::vector<double> testFits(numRows * numSweeps);
  std::vector<double> varianceTestFits(numRows * numSweeps);
  Results results;
  if (cell.withTest) {
    built(sampler->setTestData(rows.source()));
    results.testFits = testFits.data();
    if (cell.withVariance) results.varianceTestFits = varianceTestFits.data();
  }
  clearCounts();
  sampler->run(0, numSweeps, results);

  SamplerStateData state;
  sampler->getState(state);
  bool holdsRules = holdsRuleOf(cell, state.chains[0].forests[0].trees);
  if (cell.withVariance)
    holdsRules = holdsRules && holdsRuleOf(cell, state.chains[0].varianceTrees);
  for (std::size_t j = 0; j < numColumns; ++j)
    holdsRules =
      holdsRules && sampler->data().columnIsSparse(j) == cell.sparse;
  expect(holdsRules, "its trees hold its rules, over its storage");

  using Mean = ConstantGaussianLeaf;
  using Variance = ConstantVarianceLeaf;
  expect(taken<Mean>(Path::leafSumsInRoll) == numTrees * numSweeps,
         "every tree's leaves are summed as its residual is formed");
  expect(taken<Mean>(Path::splitInPlace) > 0,
         "splits are scored where their rows lie");
  bool listedAlone = tookListedWaysAlone<Mean>(TreesOf::mean, name);
  listedAlone =
    tookListedWaysAlone<Variance>(TreesOf::variance, name) && listedAlone;
  expect(listedAlone, "no slow way but those listed");
  expect(taken<Tree>(Path::birthByMoving) ==
           taken<Mean>(Path::birthByMoving) +
             taken<Variance>(Path::birthByMoving),
         "no birth moves its rows but where the move takes that way");
  expect(taken<Tree>(Path::branchByMoving) ==
           taken<Mean>(Path::splitByMoving) +
             taken<Mean>(Path::branchByMoving) +
             taken<Variance>(Path::splitByMoving) +
             taken<Variance>(Path::branchByMoving),
         "no new rule moves its rows but where the move takes that way");
  expect(taken<CodeBlock>(Path::codeLookedUp) == 0,
         "no row's code is looked up by itself");

  // each forest's trees are all routed once, and then only those that change
  const std::size_t numForests = cell.withVariance ? 2 : 1;
  const std::size_t gathered = cell.withTest ? numSweeps : 0;
  const std::size_t routed = taken<TestLeafMap>(Path::testTreeRouted);
  expect(taken<Mean>(Path::testFitsGathered) == gathered &&
           taken<Variance>(Path::testFitsGathered) ==
             (cell.withVariance ? gathered : 0),
         "the test fits come from the map of the test rows' leaves");
  expect(cell.withTest ? routed >= numForests * numTrees &&
                           routed < numForests * numTrees * numSweeps
                       : routed == 0,
         "test rows are routed only through trees that changed");
}

}  // namespace

int main() {
  readyTestProcess();
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  check(rng != NULL && ext_rng_setSeed(rng, 42) == 0, "a generator is made");

  for (int bits = 0; bits < 32; ++bits)
    for (RuleKind kind :
         {RuleKind::cut, RuleKind::missingLeft, RuleKind::missingRight,
          RuleKind::factor, RuleKind::pooledFactor}) {
      runCell({(bits & 1) != 0, kind, (bits & 2) != 0, (bits & 4) != 0,
               (bits & 8) != 0, (bits & 16) != 0},
              rng);
    }
  ext_rng_destroy(rng);

  for (const SlowWay& way : slowWays)
    check(way.seen, (std::string("a listed slow way is taken: ") + way.until)
                      .c_str());

  if (failures > 0) {
    std::printf("%d failure(s)\n", failures);
    return 1;
  }
  std::printf("all tests passed\n");
  return 0;
}
