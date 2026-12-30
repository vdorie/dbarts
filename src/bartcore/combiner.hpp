#ifndef BARTCORE_COMBINER_HPP
#define BARTCORE_COMBINER_HPP

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <external/random.h>
#include <external/stats.h>
#include <misc/linearAlgebra.h>

#include "data.hpp"
#include "leaf_map.hpp"
#include "model.hpp"
#include "moves.hpp"
#include "test_leaf_map.hpp"
#include "tree.hpp"

// The multi-forest coupling: the per-forest ensemble Forest<L, ResidT>, the (response,
// precision) pair a combiner forms per forest (ForestResponse), the
// ForestCombiner<L> base a multi-forest Chain delegates to, and its first
// instance AmplitudeForestCombiner<L>. The serializable per-forest and
// per-chain state (ForestStateData, ChainStateData) and the amplitude family's
// spec/glue structs live here too, so a combiner owns its wire format beside
// its logic.

namespace bartcore {

/// One forest's serializable tree channels: value-encoded flattened live and
/// saved trees, their slope/mask side channels, and the per-forest k. A
/// ChainStateData holds one-or-more (BCF's prognostic and treatment forests);
/// a single-forest state is a length-1 forest vector.
struct ForestStateData {
  std::vector<std::vector<FlatNode>> trees;
  std::vector<std::vector<FlatNode>> savedTrees;  // slot-major; empty unless kept
  // vector-parameter leaves only: each tree's slopes, numParams - 1 doubles
  // per leaf in pre-order (the intercept rides in the flattened value);
  // savedTreeParams parallels savedTrees. Empty for scalar leaf models.
  std::vector<std::vector<double>> treeParams;
  std::vector<std::vector<double>> savedTreeParams;
  // wide categorical columns only: each flat tree's mask side channel,
  // parallel to trees/savedTrees. Empty otherwise.
  std::vector<std::vector<std::uint64_t>> treeMasks;
  std::vector<std::vector<std::uint64_t>> savedTreeMasks;
  /// The leaf prior's k where the forest draws it; NaN, absent, where the
  /// forest holds it fixed. An install writes it only into a forest that
  /// draws k, and an absent one leaves the forest's own. The leaf scale k
  /// divides is the destination's and is never carried.
  double k = std::numeric_limits<double>::quiet_NaN();
  /// Linear leaves only: the standardization each designated column's raw
  /// values are read through, one entry per column. A predictor update keeps
  /// it (the calibration is sticky), so a re-created sampler recomputing it
  /// from the updated values would read the saved coefficients on another
  /// scale. OPTIONAL and append-only: empty means absent, and an
  /// absent block leaves the destination's own constants. A warm start never
  /// copies it; it reads the donor's trees on the destination's data.
  std::vector<double> leafCovariateCenters, leafCovariateScales;
};

/// A forest's kept draws where the sampler stores them, as the saved blocks of
/// its ForestStateData hold them; a variance forest's have no
/// params. Borrowed, until a call that writes the store.
struct SavedTreesView {
  const std::vector<std::vector<FlatNode>>& trees;
  const std::vector<std::vector<double>>* params;
  const std::vector<std::vector<std::uint64_t>>& masks;
};

/// What a chain's Polya-Gamma latents have been through since the chain, or
/// the one whose state it continues, was built
/// (SamplerOptions::freshLatentsAfterChange).
enum class LatentHistory {
  undrawn,   ///< no sweep has finished drawing them
  unchanged, ///< drawn, with no change to a row between two sweeps since
  changed    ///< a change has reached a row between two sweeps
};

/// Everything a chain's posterior state comprises, in host-exchangeable form:
/// one-or-more forests' trees, plus the chain-shared sigma (internal scale),
/// response latents, DART state, the serialized rng, and BCF's glue scalars.
/// It holds no prior parameter and no value the chain holds fixed: sigma, k,
/// the residual df, the shape and the DART concentration are each present
/// only where the chain draws them (NaN marks absent), and an install writes
/// each only into a chain that draws it, an absent one leaving the chain's
/// own.
/// Restore rebuilds the rest canonically - partitions from the tree structure
/// and cut points, totalFits by summing the tree fits, the variance prior by
/// re-anchoring through the transform - so a restored chain continues
/// equivalently, not bitwise: the last ulp of the dropped accumulation history
/// is not reproduced.
struct ChainStateData {
  std::vector<ForestStateData> forests;
  // the internal scale, as every leaf value is; NaN where the chain does not
  // draw it
  double sigma = std::numeric_limits<double>::quiet_NaN();
  // the response transform the chain was under when the state was read: a
  // record, which no install reads, every value going in as stored against
  // the recipient's own transform; (0, 0) on a scale-free family, and a
  // gaussian (c, c) a constant response's transform, the window
  // [c - 0.5, c + 0.5]
  double fitMin = 0.0, fitMax = 0.0;
  std::vector<double> latents;            // empty for gaussian; lambda under t
  // Student-t continuous errors (TResponse) only, and only where nu is drawn:
  // the residual df at capture. NaN marks absent.
  double residualDf = std::numeric_limits<double>::quiet_NaN();
  // ordinal (cumulative-probit) responses only: the length-(K-1) threshold
  // vector at capture. Empty marks absent, so every non-ordinal state carries
  // no threshold block and an ordinal sampler refuses a state lacking one.
  std::vector<double> ordinalThresholds;
  // negative-binomial counts (NBResponse) only, and only where r is drawn:
  // the shape at capture. NaN marks absent. omega rides the latents block
  // above; this is its companion scalar.
  double shape = std::numeric_limits<double>::quiet_NaN();
  // the logs of the split weights, -Inf at 0; empty when DART is off
  std::vector<double> dartLogWeights;
  // the DART concentration where it is drawn; NaN marks absent
  double dartAlpha = std::numeric_limits<double>::quiet_NaN();
  size_t dartNumUpdatesSkipped = 0;
  // logistic and nbinom responses only: what the latents had been through,
  // undrawn on every other family; and, where a row's shape can reach the
  // accept-or-keep step, the rows owed a fresh draw, in order. Read only
  // under a history past undrawn, before which every row is owed one.
  LatentHistory latentHistory = LatentHistory::undrawn;
  std::vector<std::size_t> markedRows;
  std::vector<unsigned char> rngState;
  // The amplitude glue a combining response carries; false off a coupling
  // that carries none. RAGGED, because a total is not a
  // layout: q = (1, 3) and q = (2, 2) both carry four amplitudes, so the
  // per-forest widths travel with them or a restore silently permutes the
  // blocks. amplitudes is forest-major, block f at the widths' prefix sum;
  // amplitudeVariances is one prior variance per forest. The layout is
  // positional, so every forest's entries are written; a restore reads a
  // forest's amplitudes only where the forest updates them and its variance
  // only where a scale mixture refreshes it.
  bool hasAmplitudes = false;
  std::vector<std::size_t> amplitudeWidths;
  std::vector<double> amplitudes;
  std::vector<double> amplitudeVariances;
  // bcf's (a, aVariance, b0, b1) reading of the same block - the K = 2,
  // q = (1, 2) instance, in the spelling the two-forest fixtures state their
  // glue in and serializeGlue fills alongside the ragged fields. The RAGGED
  // fields are authoritative: restoreGlue reads these four only when
  // amplitudeWidths is empty, which is exactly a state written by hand rather
  // than by a combiner.
  double a = 1.0, aVariance = 1.0, b0 = 0.0, b1 = 1.0;
  // heteroscedastic variance forest: the variance trees' flattened
  // structure, each leaf a POSITIVE scale value on
  // the working scale. Empty for every homoscedastic state; a NEW branch of
  // the flat format (the value semantics and validation differ from a Gaussian
  // leaf - it must be positive). Rebuild recomputes s^2(x) from the product.
  std::vector<std::vector<FlatNode>> varianceTrees;
  // the SAVED (keepTrees) variance trees, slot-major capacity x numTrees - the
  // replay targets predict routes new rows through. Carried so a re-created
  // sampler reports the recorded s(x) instead of its own identity fill; a
  // sibling field for the reason varianceTrees is one, and with no capacity
  // scalar, since the size against a construction-fixed tree count implies it.
  std::vector<std::vector<FlatNode>> savedVarianceTrees;
  // pooled categorical side channels, one per LIVE and one per SAVED variance
  // tree, empty off a pooled store. A wide rule's words live outside the flat
  // record, so a variance tree splitting on a >63-level column has no state
  // without them.
  std::vector<std::vector<std::uint64_t>> varianceTreeMasks;
  std::vector<std::vector<std::uint64_t>> savedVarianceTreeMasks;
};

/// How far a row's total fit may part from the sum of its trees' leaf values,
/// relative to the response: what the running residual's rounding, carried
/// from sweep to sweep through the total, has been seen to reach, and a margin.
/// One value a type ResidT may take, for Chain's debug check alone.
template <typename ResidT>
inline constexpr double forestCacheTolerance = 1.0e-8;
template <>
inline constexpr double forestCacheTolerance<float> = 1.0e-5;

/// The order in which a sweep goes over a forest's trees where it is a block
/// that may be refused (GammaRows): no sweep but the reverse of one undoes it,
/// so a refusal turns it round. By a fair coin at the first such sweep; any
/// other sweep goes forward and leaves it.
enum class SweepDirection : std::uint8_t { undrawn, forward, backward };

/// One ensemble of the backfitting sampler: its trees, their fits and working
/// residual, the leaf model, the split selector, and the per-forest prior and
/// options. A Chain holds one-or-more (BCF combines a prognostic and a
/// treatment forest); everything a Forest omits - the rng, the response model,
/// sigma, and the shared store - is chain-level and passed in by the methods
/// that drive it.
template <IntegrableLeafModel L, typename ResidT = double>
struct Forest {
  static_assert(std::is_same_v<ResidT, double> || std::is_same_v<ResidT, float>,
                "the residual storage type is fp64 (default) or opt-in fp32");
  // per-forest options: tree count, move settings (MoveSettings), the k
  // hyperprior, and whether the split selector is DART
  size_t numTrees = 200;
  double birthOrDeathProbability = 0.6;
  double swapProbability = 0.0;
  double changeProbability = 0.4;
  double perturbProbability = 0.0;
  int32_t perturbWidth = ::bartcore::perturbWidth;
  double ruleGibbsProbability = 0.0;
  double birthProbability = 0.5;
  // when this forest takes the level step; read every sweep
  LevelGibbsMode levelGibbs = LevelGibbsMode::automatic;
  bool updateK = false;
  KHyperprior kHyperprior;
  bool useDart = false;

  L leaf;
  CGMTreePrior treePrior;
  DartPrior dart;
  std::vector<double> fixedSplitProbabilities;
  DartSplits dartSplits;  // scratch of the draw of dart
  // per-forest split-variable restriction materialized as a 0/1 byte per
  // predictor (1 = splittable); empty leaves every column available and the
  // trees carry a null mask, so the default availability path is unchanged.
  // On a forest with fixed split probabilities it is allowedColumns
  // intersected with the columns of positive probability.
  std::vector<std::uint8_t> columnMask;
  // the columns the forest's own column list allows, 0/1 per predictor;
  // empty for every column. The base columnMask is rebuilt from when the
  // split probabilities change.
  std::vector<std::uint8_t> allowedColumns;
  // per-forest interaction constraint (max-order + forbidden co-occurrence);
  // inactive by default (build not called), leaving the trees' constraint null
  // and the availability path byte-for-byte unchanged. HEAP-allocated so
  // the address a tree's interaction_ borrows survives a forests_ vector
  // reallocation/move; a value member relocates with the Forest and dangles
  // every tree's pointer (the BCF multi-forest heap-use-after-free), whereas a
  // heap pointee stays put across the move, exactly as columnMask's data() does.
  std::unique_ptr<InteractionConstraint> interaction;
  // per-tree block-additive constraint (variant A): confine each WHOLE tree
  // to one declared group of predictors so the
  // ensemble is exactly f = sum_G f_G. blockMasks holds numBlocks group-membership
  // rows of numPredictors 0/1 bytes, group-major (row g intersected with any base
  // columnMask - the BCF tau case, where each tree's block row is ANDed with its
  // moderator restriction); blockOfTree[t] is tree t's 0-based group.
  // Each tree's columnMask_ points at its group's row. Both are PLAIN VALUE
  // vectors, NOT unique_ptr: a std::vector's data() heap pointer survives a Forest
  // move (exactly like columnMask above), so the trees' borrowed pointers stay
  // valid - unlike the interaction OBJECT address, which relocates with the Forest.
  // Empty leaves every tree unrestricted, byte-for-byte the default path.
  std::vector<std::uint8_t> blockMasks;
  std::vector<std::size_t> blockOfTree;
  /// Each group's factor on the forest's leaf scale, sqrt(m / (G m_g)) for G
  /// groups over m trees, m_g of them in group g, so each group holds 1 / G of
  /// the forest's prior variance whatever its tree count. Empty where the
  /// groups hold equal counts or there are none: every tree then reads the
  /// forest's scale and no factor is applied anywhere, so those forests run
  /// exactly as they would without the field.
  std::vector<double> blockScaleFactor;
  // each column's 0-based group, negative for a column in none; empty without
  // blocks. The rows are re-intersected from it when columnMask changes.
  std::vector<std::int32_t> blockOfColumn;

  // k is fixed unless updateK; the two accumulators gather the leaf sum of
  // squares and count over a sweep, feeding the k hyperprior draw
  double k = 2.0;
  // the leaf prior's named sd in response units, NaN where the prior is
  // written with k. Finite, a fixed k and a drawn k's hyperprior scale are
  // its statement against the data's scale and are restated whenever the
  // response's mapping moves (Chain::translateNamedSd); a drawn k is state
  // and is never restated
  double namedSd = std::numeric_limits<double>::quiet_NaN();
  double kSumSquaredParams = 0.0;
  double kNumLeaves = 0.0;

  SweepDirection direction = SweepDirection::undrawn;

  std::vector<Tree> trees;
  // the leaf each observation is in, in each tree, and nothing else says where
  // a tree's rows are (MappedRows). An accepted move writes to it, and so does
  // whatever else changes a tree, so it always names the leaves of the trees
  // held.
  LeafMap leafOf;
  // dense per-tree fit slab (numObservations x numTrees, tree-major); empty for
  // the constant leaf, which carries muByTree instead
  std::vector<double> treeFits;
  std::vector<double> totalFits, totalTestFits;
  // which leaf each test row reaches in each live tree
  TestLeafMap testLeaves;
  // the running per-tree residual; fp64 by default, fp32 under the opt-in
  // storage axis
  std::vector<ResidT> treeY;
  std::vector<double> paramByNode;
  // constant leaf only: each live tree's node-indexed leaf values, so tree t's
  // fit for observation i is muByTree[t][leafOf.at(t, i)]. Empty for vector
  // leaves, which keep the dense treeFits slab.
  std::vector<std::vector<double>> muByTree;
  // vector-parameter leaves: each live tree's parameter blocks, arena-
  // indexed with stride numParams and kept consistent with the tree's
  // structure between sweeps (fits are no longer constant per leaf, so
  // parameters persist instead of being recovered); savedTreeParams holds
  // the slopes of each saved tree, parallel to savedTrees. Both stay empty
  // for scalar leaf models.
  std::vector<std::vector<double>> paramsByTree;
  MoveScratch scratch;

  // Saved-tree (keepTrees) storage: a circular buffer of capacity slots,
  // each one kept sample's forest in flattened form (slot-major, capacity x
  // numTrees). The slot base is set by the sampler before every run so
  // chains write consistent slots without sharing mutable state.
  std::vector<std::vector<FlatNode>> savedTrees;
  std::vector<std::vector<double>> savedTreeParams;
  // pooled categorical columns (> 63 levels): each saved tree's flattened
  // mask words, parallel to savedTrees; empty otherwise
  std::vector<std::vector<std::uint64_t>> savedTreeMasks;
  size_t savedTreeCapacity = 0;
  size_t savedSlotBase = 0;
};

/// Tree \p t's factor on its forest's leaf scale: its group's where the
/// forest carries blockScaleFactor, 1 otherwise.
template <IntegrableLeafModel L, typename ResidT>
inline double treeScaleFactor(const Forest<L, ResidT>& forest, std::size_t t) {
  return forest.blockScaleFactor.empty()
           ? 1.0
           : forest.blockScaleFactor[forest.blockOfTree[t]];
}

/// Puts tree \p t's group scale on its forest's leaf for the life of the
/// object and restores the forest's scale on leaving, an exception included,
/// so every read inside one tree's update (the leaf model's draws and
/// integrated likelihood, the rule scan, a prior draw) sees the tree's own
/// scale. A forest with no blockScaleFactor is not written to at all.
/// Nothing may write the forest's leaf scale while one is alive.
template <IntegrableLeafModel L, typename ResidT>
class TreeLeafScale {
public:
  TreeLeafScale(Forest<L, ResidT>& forest, std::size_t t)
      : forest_(forest), scale_(forest.leaf.scale),
        applied_(!forest.blockScaleFactor.empty()) {
    if (applied_)
      forest.leaf.scale = scale_ * forest.blockScaleFactor[forest.blockOfTree[t]];
  }
  ~TreeLeafScale() {
    if (applied_) forest_.leaf.scale = scale_;
  }
  TreeLeafScale(const TreeLeafScale&) = delete;
  TreeLeafScale& operator=(const TreeLeafScale&) = delete;

private:
  Forest<L, ResidT>& forest_;
  double scale_;
  bool applied_;
};

/// Per-forest calibration for a BCF sampler: the prognostic (mu) and
/// treatment (tau) forests carry bcf's distinct tree counts and priors.
/// Node scales are not spec'd: the calibration map
/// (ForestSpec below) derives them from the family's own latent scale at
/// construction, and the adaptive magnitude lives in the glue (a for mu,
/// b0/b1 for tau).
struct ForestStructureSpec {
  std::size_t numTrees = 200;
  double base = 0.95, power = 2.0;
  double birthOrDeathProbability = 0.6, swapProbability = 0.0,
         changeProbability = 0.4, perturbProbability = 0.0,
         ruleGibbsProbability = 0.0, birthProbability = 0.5;
  int32_t perturbWidth = ::bartcore::perturbWidth;
  // optional split-variable restriction (borrowed 0-based column indices,
  // consumed at construction): the columns this forest may split on. Null or
  // count 0 leaves every column available - the default, byte-for-byte
  // unchanged. BCF's treatment forest carries its moderator subset here; the
  // prognostic forest leaves it empty and reads the full store.
  const std::size_t* columns = nullptr;
  std::size_t numColumns = 0;
  // optional per-forest interaction constraint: a max-order cap (0 =
  // uncapped) and a flat 0-based (a, b)
  // forbidden co-occurrence pair stream (2 per pair; borrowed, consumed at
  // construction). BCF's mu / tau forests carry independent constraints - the
  // calibrated-additivity causal use (an additive-or-low-order tau, a free mu).
  // Both defaults leave the availability path byte-for-byte unchanged.
  std::size_t interactionMaxOrder = 0;
  const std::size_t* interactionForbiddenPairs = nullptr;
  std::size_t interactionNumForbiddenPairs = 0;
  // optional per-forest block-additive constraint (variant A): mu / tau carry
  // independent partitions. blockOfColumn (length numPredictors, borrowed) gives
  // each column's 0-based group (negative = in no block); blockTreeCounts (length
  // numBlocks, borrowed) is the deterministic contiguous per-group tree capacity,
  // summing to numTrees. numBlocks 0 leaves the forest unrestricted; tau's block
  // rows intersect its moderator columnMask at install.
  std::size_t numBlocks = 0;
  const std::int32_t* blockOfColumn = nullptr;
  const std::size_t* blockTreeCounts = nullptr;
};

/// One forest's amplitude prior and the switch its block carries. The
/// prior is N(0, variance) on every coordinate of the block; a positive
/// mixtureScale c makes variance a LIVE inverse-gamma auxiliary v refreshed
/// after the block's draw, one v for the whole block, so the block is
/// marginally multivariate t with scale c, while a zero leaves it the fixed
/// variance bcf's (b0, b1) carry. mixtureDf is the t's degrees of freedom nu,
/// v ~ IG(nu / 2, nu c^2 / 2); NaN is bcf's half-Cauchy a, drawn by its own
/// expressions, which nu = 1 equals in value but not in operand order.
struct ForestAmplitudePrior {
  double variance = 1.0;
  double mixtureScale = 0.0;
  bool update = true;  // false holds the whole block at its value
  double mixtureDf = std::numeric_limits<double>::quiet_NaN();
};

/// What a forest multiplies: nothing, the levels of a factor (one indicator
/// column a level) or a numeric column. Stated to the engine at construction
/// and fixed for the sampler's life, since no swap changes it (dec-B452): the
/// map and the held values read it, never a block's width.
enum class ForestKind : std::uint8_t { none, levels, numeric };

/// What one forest of a combining chain states of its size, which the
/// calibration map (forestMapEntry) resolves; a chain keeps it for the life of
/// the forest.
struct ForestStatement {
  /// The forest's sd in the response's units (the latent index's under probit
  /// and logistic); not a number where none is stated, which takes the default
  /// (defaultForestSd).
  double sd = std::numeric_limits<double>::quiet_NaN();
  /// A multiple of the map's anchor in place of sd, read only where sd states
  /// none: the spelling of fixtures and of the two-forest adapter
  /// (expandForestSpecs). Nothing outside the engine and its tests sets it.
  double sdMultiple = std::numeric_limits<double>::quiet_NaN();
  /// false holds the forest's amplitudes at its kind's values: 1 for a
  /// forest with no basis, 0 and 1 for the two levels of a factor. A forest
  /// with no basis that states no df is held whatever this says.
  bool updateAmplitude = true;
  /// What a drawn coefficient's prior is. Finite and at least 1, the degrees of
  /// freedom of a Student-t; +inf, an internal code for the normal, on which no
  /// t is drawn, no auxiliary kept and no quantile taken, and which on a forest
  /// with a basis means what no df means; not a number where none is stated,
  /// which keeps the kind's default prior, and holds a forest with no basis. A
  /// held forest ignores it.
  double amplitudeDf = std::numeric_limits<double>::quiet_NaN();
};

/// One forest's entry in the K-length spec a general combining chain is built
/// from: its tree/structure configuration (ForestStructureSpec), what it states
/// of its size (ForestStatement), what it multiplies and the basis it enters
/// the combination through.
///
/// basis is an n x numBasisColumns ROW-major amplitude basis, borrowed and
/// COPIED at construction, and null exactly where kind is none: the combiner
/// then synthesizes the dense all-ones column whose contraction is the
/// amplitude itself. The two-forest adapter's treatment forest is the one
/// forest of levels handed none, its pair synthesized from the indicator.
///
/// basisScale is a numeric column's scale as a first creation took it
/// (basisColumnScale), handed back so that a re-creation builds on the same
/// prior whatever column is then in force; not a number takes it from the
/// basis. Read only for a numeric forest that states no sd.
///
/// share is a sharer's part of its group's prior variance as a first creation
/// set it (forestSharers), handed back so that a re-creation keeps it after
/// forests have left the group; not a number where none is handed. No caller
/// states it: it is not part of the statement.
struct ForestSpec : ForestStatement {
  ForestStructureSpec forest;
  ForestKind kind = ForestKind::none;
  const double* basis = nullptr;
  std::size_t numBasisColumns = 1;
  double basisScale = std::numeric_limits<double>::quiet_NaN();
  double share = std::numeric_limits<double>::quiet_NaN();
};

/// Thrown where a numeric column has no scale over the rows it is read from:
/// fewer than two rows, every value equal to the first, or a standard
/// deviation at most 2^-26 of the largest absolute value there. value is the
/// column's value where it is constant and ratio the standard deviation over
/// that largest value where it is constant to rounding, the other NaN; forest
/// is the forest's index where a chain names it, and fromAllRows whether the
/// rows read were every row because too few were in the likelihood. Under
/// frequency weights a column that varies over rows whose counts total at most
/// 1 has no scale either; there totalAtMostOne is set and both values are NaN.
struct BasisScaleError : std::domain_error {
  BasisScaleError(const char* what, double constantValue, double sdRatio,
                  bool totalCountAtMostOne = false)
    : std::domain_error(what), value(constantValue), ratio(sdRatio),
      totalAtMostOne(totalCountAtMostOne) {}
  double value;
  double ratio;
  bool totalAtMostOne;
  std::size_t forest = static_cast<std::size_t>(-1);
  bool fromAllRows = false;
};

/// basisColumnScale under frequency weights: row i read as \p counts[i]
/// identical rows, the sd that of the rows written out that many times; a row
/// of count 0 or less is not read.
///
/// \throws BasisScaleError for a column with no scale over those rows.
inline double countedBasisColumnScale(const double* column, std::size_t n,
                                      const unsigned char* rows,
                                      const double* counts) {
  auto read = [&](std::size_t i) {
    return (rows == nullptr || rows[i] != 0) && counts[i] > 0.0;
  };
  bool observed = false, varies = false;
  double first = std::numeric_limits<double>::quiet_NaN(), largest = 0.0,
         sum = 0.0, numRows = 0.0;
  std::size_t numRowsRead = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!read(i)) continue;
    double value = column[i];
    if (!observed) first = value;
    else if (value != first) varies = true;
    observed = true;
    largest = std::max(largest, std::fabs(value));
    sum += counts[i] * value;
    numRows += counts[i];
    ++numRowsRead;
  }
  if (!varies)
    throw BasisScaleError("a basis column is constant, so no default sd can "
                          "be taken from its standard deviation",
                          first, std::numeric_limits<double>::quiet_NaN());
  if (!countTotalIsAboveOne(numRows, numRowsRead))
    throw BasisScaleError("the rows a basis column is read over carry a total "
                          "count of at most 1, so no default sd can be taken "
                          "from its standard deviation",
                          std::numeric_limits<double>::quiet_NaN(),
                          std::numeric_limits<double>::quiet_NaN(), true);
  double mean = sum / numRows, correction = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    if (read(i)) correction += counts[i] * (column[i] - mean);
  mean += correction / numRows;
  double sumSquares = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!read(i)) continue;
    double deviation = column[i] - mean;
    sumSquares += counts[i] * (deviation * deviation);
  }
  double sd = std::sqrt(sumSquares / (numRows - 1.0));
  if (!(sd > 0x1p-26 * largest))
    throw BasisScaleError("a basis column is constant to rounding, so no "
                          "default sd can be taken from its standard "
                          "deviation",
                          std::numeric_limits<double>::quiet_NaN(),
                          sd / largest);
  return sd;
}

/// A numeric column's scale: its sample standard deviation over the rows
/// \p rows marks (a nonzero byte each; null for every row), one less than
/// their count in the divisor, with the mean taken first and corrected by the
/// mean of the deviations from it, and the squared deviations from that mean
/// summed, as R's sd() does. "Constant" is decided by comparing the values,
/// never by the computed standard deviation being zero. \p counts, where not
/// null, are frequency weights (countedBasisColumnScale).
///
/// \throws BasisScaleError for a column with no scale over those rows.
inline double basisColumnScale(const double* column, std::size_t n,
                               const unsigned char* rows,
                               const double* counts = nullptr) {
  if (counts != nullptr)
    return countedBasisColumnScale(column, n, rows, counts);
  std::size_t count = 0;
  double first = std::numeric_limits<double>::quiet_NaN(), largest = 0.0,
         sum = 0.0;
  bool varies = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (rows != nullptr && rows[i] == 0) continue;
    double value = column[i];
    if (count == 0) first = value;
    else if (value != first) varies = true;
    largest = std::max(largest, std::fabs(value));
    sum += value;
    ++count;
  }
  if (count < 2 || !varies)
    throw BasisScaleError("a basis column is constant, so no default sd can "
                          "be taken from its standard deviation",
                          first, std::numeric_limits<double>::quiet_NaN());
  double numRows = static_cast<double>(count);
  double mean = sum / numRows, correction = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    if (rows == nullptr || rows[i] != 0) correction += column[i] - mean;
  mean += correction / numRows;
  double sumSquares = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (rows != nullptr && rows[i] == 0) continue;
    double deviation = column[i] - mean;
    sumSquares += deviation * deviation;
  }
  double sd = std::sqrt(sumSquares / (numRows - 1.0));
  if (!(sd > 0x1p-26 * largest))
    throw BasisScaleError("a basis column is constant to rounding, so no "
                          "default sd can be taken from its standard "
                          "deviation",
                          std::numeric_limits<double>::quiet_NaN(),
                          sd / largest);
  return sd;
}

/// Thrown where a forest states an sd and the chain has no positive finite
/// unit to read it in: the response has no spread.
struct ForestSdUnitError : std::domain_error {
  using std::domain_error::domain_error;
};

/// The sd a forest takes where it states none, as a multiple of the
/// calibration map's anchor s. A factor takes one unit, however many forests
/// the model has (dec-B291), and a numeric column one unit for one standard
/// deviation of the column, 1 / \p basisScale per unit of it, held or
/// drawn. A forest with no basis takes \p leafPriorSize, the size the fitting
/// function's leaf prior gives one forest, in units of s: held, that is the
/// forest's size (dec-B290, dec-B509), and a drawn forest's trees take it too.
inline double defaultForestSd(ForestKind kind, double leafPriorSize,
                              double basisScale) {
  if (kind == ForestKind::numeric) return 1.0 / basisScale;
  if (kind == ForestKind::levels) return 1.0;
  return leafPriorSize;
}

/// A forest's sd in the response's units where it is \p multiple of the
/// anchor: the number a reader reports for a forest that states none, and the
/// number forestMapEntry reads back as that multiple.
inline double forestSdInForce(double multiple, double unit) {
  return multiple * unit;
}

/// What the calibration map resolves one forest's statement into.
///
/// The node scale is nodeScaleFactor * s, with s the map's anchor (the FAMILY'S OWN LATENT SCALE: the sample sd of the range-scaled
/// response under gaussian, 1 under probit, pi/sqrt(3) under logistic). A
/// numeric column multiplies the forest as it is given, never centered and
/// never divided, so its forest's scale is stated PER UNIT OF THE COLUMN.
struct ForestMapEntry {
  double nodeScaleFactor = 1.0;
  /// The forest's sd as a multiple of s, which the trees carry.
  double sdMultiple = 1.0;
  ForestAmplitudePrior amplitudePrior;
  /// What a drawn block's start is multiplied by at creation. Read once, by the
  /// chain that hands it to the combiner's constructor, and by nothing after:
  /// it is no part of the model, and a re-resolved entry's is ignored.
  double startScale = 1.0;
  /// A sharer's part of its group's prior variance (forestSharers), NaN on
  /// every other forest. A sharer's size is not stated on the anchor: its node
  /// scale is the single-forest chain's times nodeScaleFactor, sqrt(share), and
  /// its k is the group's, so nodeScale() does not apply to it.
  double share = std::numeric_limits<double>::quiet_NaN();

  /// The forest's node scale on anchor \p s, before its tree count divides
  /// it. A re-derivation from unchanged inputs is inert.
  double nodeScale(double s) const { return nodeScaleFactor * s; }
};

/// The CALIBRATION MAP, general in K: one forest's statement resolved into its
/// node scale and its coefficient's prior. \p kind is what the forest
/// multiplies, \p unit the response units in one s, \p leafPriorSize the size a
/// forest with no basis defaults to (defaultForestSd), and \p basisScale a
/// numeric column's scale, read only where its forest states no sd.
///
/// The trees carry the forest's sd on every forest but a sharer: the node scale
/// is the sd's multiple m of s, held or drawn. A coefficient is a multiplier,
/// and its prior does not read m. A HELD forest's coefficient is its kind's
/// value: 1, the levels' (0, 1) or 1 on a numeric column. A forest with NO
/// basis is held unless it states a df: read on the statement, isnan and not a
/// test of finiteness. A DRAWN forest's coefficient has prior median size 1,
/// exactly with no basis, where the normal has variance 1 / z_.75^2 and a t
/// mixture scale 1 / t_nu,.75 (1 at nu = 1, the half-Cauchy, mixtureDf NaN). With
/// a basis it is z_.75 / 0.674, bcf's rounding of the same quartile: the variance
/// is kappa / 0.674^2, kappa being 1/2 on a level and 1 on a numeric column, so
/// the difference of two levels has the numeric coefficient's prior, and a t's
/// mixture scale is sqrt(kappa) z_.75 / (t_nu,.75 0.674).
///
/// The scale between a coefficient and its trees is a gauge: (a / g, g F) is the
/// same model and each conditional is equivariant in g. startScale and a
/// mixture's starting variance set where in it a chain starts, 1 / 0.674 with a
/// basis and 1 / m with none, and every seeded chain with a drawn forest rests on
/// them. They read m once, for creation; a live write resolves the entry again
/// and the start scale never reaches the combiner, nor does the mixture's
/// starting variance: a release starts the block where it is held and the
/// variance at the normal's (Chain::setForestCoefficientPrior). Past 1e100
/// either way a start is held at 1e100, its square at 1e200: a sweep squares a
/// coefficient and its trees' fits, and a start is not a model, so an extreme m
/// runs where the arithmetic does.
///
/// A stated sd is in the response's units and is DIVIDED BY THE UNIT HERE, and
/// nowhere else: once for each construction and once for each restatement. A
/// default, and a fixture's multiple, are already in units of s and never
/// pass through the unit. A stated sd equal to the number its default comes
/// to (forestSdInForce) is that default's multiple, not the quotient, which
/// can differ from it in the last place: a default read and stated back then
/// resolves alike when it is written and at every later construction.
///
/// A SHARER, handed its finite \p share of the group's total, is held at 1
/// whatever it states of its amplitude, and its node scale is the
/// single-forest chain's times sqrt(share): no default, no stated sd and no
/// anchor enter it.
///
/// \throws std::invalid_argument on a stated sd that is not positive and
/// finite, on a stated df below 1 or not finite, and on a numeric forest that
/// states no sd with no scale that is, ForestSdUnitError on a stated sd
/// against a unit that is not.
inline ForestMapEntry forestMapEntry(
  const ForestStatement& statement, ForestKind kind, double unit,
  double leafPriorSize, double basisScale,
  double share = std::numeric_limits<double>::quiet_NaN()) {
  if (std::isfinite(share)) {
    ForestMapEntry entry;
    entry.share = share;
    entry.nodeScaleFactor = std::sqrt(share);
    entry.sdMultiple = std::numeric_limits<double>::quiet_NaN();
    entry.amplitudePrior.update = false;
    entry.amplitudePrior.variance = 1.0;
    entry.amplitudePrior.mixtureScale = 0.0;
    return entry;
  }
  double df = statement.amplitudeDf;
  bool normalStated = df == std::numeric_limits<double>::infinity();
  bool dfStated = !std::isnan(df) && !normalStated;
  bool held = !statement.updateAmplitude ||
              (kind == ForestKind::none && std::isnan(df));
  if (dfStated && !(df >= 1.0))
    throw std::invalid_argument("a coefficient's df must be at least 1, or "
                                "+inf for the normal");
  bool defaulted = std::isnan(statement.sd) && std::isnan(statement.sdMultiple);
  if (kind == ForestKind::numeric && defaulted &&
      (!(basisScale > 0.0) || !std::isfinite(basisScale)))
    throw std::invalid_argument("a numeric forest that states no sd needs "
                                "its column's scale");
  if (kind == ForestKind::none && defaulted &&
      (!(leafPriorSize > 0.0) || !std::isfinite(leafPriorSize)))
    throw std::invalid_argument("a forest with no basis that states no sd "
                                "needs a leaf prior with a positive finite "
                                "size");
  double multiple = defaultForestSd(kind, leafPriorSize, basisScale);
  if (!std::isnan(statement.sd)) {
    if (!(statement.sd > 0.0) || !std::isfinite(statement.sd))
      throw std::invalid_argument("a forest's sd must be positive and finite");
    if (!(unit > 0.0) || !std::isfinite(unit))
      throw ForestSdUnitError("a forest states an sd and the response has no "
                              "positive finite unit to read it in");
    if (statement.sd != forestSdInForce(multiple, unit))
      multiple = statement.sd / unit;
  } else if (!std::isnan(statement.sdMultiple)) {
    multiple = statement.sdMultiple;
  }

  ForestMapEntry entry;
  entry.sdMultiple = multiple;
  entry.amplitudePrior.update = !held;
  entry.nodeScaleFactor = multiple;
  double kappa = kind == ForestKind::levels ? 0.5 : 1.0;
  const double basisQuartile = 0.674;
  const double normalQuartile = 0.6744897501960817;
  if (held) {
    entry.amplitudePrior.variance = kappa;
    entry.amplitudePrior.mixtureScale = 0.0;
  } else if (kind != ForestKind::none) {
    entry.startScale = 1.0 / basisQuartile;
    entry.amplitudePrior.variance = kappa / (basisQuartile * basisQuartile);
    entry.amplitudePrior.mixtureScale = 0.0;
    if (dfStated) {
      entry.amplitudePrior.mixtureDf = df;
      entry.amplitudePrior.mixtureScale = std::sqrt(kappa) * normalQuartile /
                                          ext_quantileOfStudentT(0.75, df) /
                                          basisQuartile;
    }
  } else {
    const double startLimit = 1e100;
    entry.startScale =
      std::clamp(1.0 / multiple, 1.0 / startLimit, startLimit);
    if (normalStated) {
      entry.amplitudePrior.variance = 1.0 / (normalQuartile * normalQuartile);
      entry.amplitudePrior.mixtureScale = 0.0;
    } else {
      entry.amplitudePrior.variance =
        std::clamp(1.0 / (multiple * multiple), 1.0 / (startLimit * startLimit),
                   startLimit * startLimit);
      entry.amplitudePrior.mixtureScale = 1.0;
      if (df != 1.0) {
        entry.amplitudePrior.mixtureDf = df;
        entry.amplitudePrior.mixtureScale =
          1.0 / ext_quantileOfStudentT(0.75, df);
      }
    }
  }
  return entry;
}

/// The forests of a combining chain that share one prior total: those with no
/// basis that state no sd and no df, in index order; a stated df draws the
/// forest's own coefficient, which a sharer does not have. Each takes an equal
/// part of the total's variance whatever its tree count, the total being the
/// single-forest chain's leaf prior with one k for the group. A lone one is
/// all of it. Where any of those carries a handed share (ForestSpec::share)
/// the group is those that do, whatever their number, one included: what is
/// left of a group after forests stated their own sd.
inline std::vector<std::size_t>
forestSharers(const std::vector<ForestSpec>& forests) {
  std::vector<std::size_t> sharers, handed;
  for (std::size_t f = 0; f < forests.size(); ++f)
    if (forests[f].kind == ForestKind::none && std::isnan(forests[f].sd) &&
        std::isnan(forests[f].sdMultiple) &&
        std::isnan(forests[f].amplitudeDf)) {
      sharers.push_back(f);
      if (std::isfinite(forests[f].share)) handed.push_back(f);
    }
  return handed.empty() ? sharers : handed;
}

/// Whether a forest takes its size from the fitting function's leaf prior: one
/// with no basis stating no sd, as a sharer's total or a drawn forest's trees.
inline bool forestsTakeLeafPrior(const std::vector<ForestSpec>& forests) {
  for (const ForestSpec& forest : forests)
    if (forest.kind == ForestKind::none && std::isnan(forest.sd) &&
        std::isnan(forest.sdMultiple))
      return true;
  return false;
}

/// The spec a BCF chain is built from. Two readings of one object: the K = 2
/// mu/tau shape below, which is what every fixture and the shipped internal
/// route construct, and the K-LENGTH forests vector, which supersedes it
/// whenever it is non-empty. expandForestSpecs is the thin adapter between
/// them, so there is exactly one shape the chain and the combiner read.
struct AmplitudeSpec {
  ForestStructureSpec mu, tau;
  // The response family the K forests are combined under. gaussian, probit and
  // logistic are built; the rest are refused by the factory, which is where the
  // reason for each door lives. It rides the spec rather than the constructor's
  // parameter list so a fixture that names none keeps bcf's own family.
  ResponseFamily family = ResponseFamily::gaussian;
  const double* z = nullptr;    // borrowed 0/1 treatment indicator per obs
  // mu's multiple of s, the scale of its trees, not a mixture's. Deliberately NOT
  // family-aware, unlike the default it shadows (defaultForestSd, which is 1
  // under probit and logistic): this initializer is a FIXTURE default that no
  // consumer reaches - createAmplitudeSampler has no flat-C entry point, and
  // the bridge fills spec.forests unconditionally - and the two-forest
  // spelling it belongs to is gaussian bcf's, where 2 is correct. Branching
  // on the family here would put one inside expandForestSpecs, the one
  // adapter the "bcf as the K = 2 instance" contract requires to stay a pure
  // re-spelling.
  double aPriorScale = 2.0;
  double sdModerate = 1.0;  // treatment effect scale, in units of s above
  bool updateA = true, updateB = true;  // false fixes the matching glue block
  // The K-length reading. EMPTY leaves the mu/tau pair above authoritative and
  // the treatment forest's basis synthesized from z; non-empty supersedes both,
  // and z is then read by nothing.
  std::vector<ForestSpec> forests;
  // The calibration map's anchor s when finite, used in place of the family's
  // latent scale: a re-creation over a swapped response must rebuild on the
  // s its first creation computed, which that value reproduces bitwise. NaN
  // computes s from the data, as a first creation does.
  double anchor = std::numeric_limits<double>::quiet_NaN();
  // The response units in one s when finite, which a stated sd is divided
  // by: a re-creation is handed the unit its first creation derived, as it is
  // handed the anchor. NaN derives it from the data.
  double unit = std::numeric_limits<double>::quiet_NaN();
};

/// The thin adapter: bcf's two-forest spelling read as the K-length vector
/// every other layer works in. mu states aPriorScale and tau sdModerate, both
/// multiples of s, which the map carries in each forest's node scale, mu's df 1
/// where it draws; mu multiplies nothing and tau the
/// two levels of the treatment indicator, whose pair the combiner synthesizes.
/// A spec that
/// already carries its own forests vector is returned as it stands.
inline std::vector<ForestSpec> expandForestSpecs(const AmplitudeSpec& spec) {
  if (!spec.forests.empty()) return spec.forests;
  std::vector<ForestSpec> forests(2);
  forests[0].forest = spec.mu;
  forests[0].sdMultiple = spec.aPriorScale;
  forests[0].updateAmplitude = spec.updateA;
  if (spec.updateA) forests[0].amplitudeDf = 1.0;
  forests[1].forest = spec.tau;
  forests[1].sdMultiple = spec.sdModerate;
  forests[1].updateAmplitude = spec.updateB;
  forests[1].kind = ForestKind::levels;
  forests[1].numBasisColumns = 2;  // synthesized from z by the combiner
  return forests;
}

/// One category forest's calibration for a multinomial sampler; the K forests
/// are symmetric, so a single spec builds them all (mbart2's convention),
/// column, interaction and block constraints included. Node
/// scale is not spec'd here: the chain constructor sets every forest's leaf
/// scale from nodeScale (the pi*sqrt(3)/sqrt(2) anchor) and k.
struct MultinomialForestSpec {
  std::size_t numTrees = 200;
  double base = 0.95, power = 2.0;
  double birthOrDeathProbability = 0.6, swapProbability = 0.0,
         changeProbability = 0.4, perturbProbability = 0.0,
         ruleGibbsProbability = 0.0, birthProbability = 0.5;
  int32_t perturbWidth = ::bartcore::perturbWidth;
  // optional column, interaction and block-additive constraints, the same
  // fields with the same contracts as ForestStructureSpec's (borrowed, consumed
  // at construction), installed identically on every category forest. The
  // defaults leave each forest unconstrained, byte-for-byte.
  const std::size_t* columns = nullptr;
  std::size_t numColumns = 0;
  std::size_t interactionMaxOrder = 0;
  const std::size_t* interactionForbiddenPairs = nullptr;
  std::size_t interactionNumForbiddenPairs = 0;
  std::size_t numBlocks = 0;
  const std::int32_t* blockOfColumn = nullptr;
  const std::size_t* blockTreeCounts = nullptr;
};

/// The specification a multinomial (softmax) chain is built from: K symmetric
/// category forests over the shared design, the borrowed grouped-count response,
/// and the leaf-scale calibration. The K forests couple through a softmax
/// likelihood with an interleaved one-vs-rest Polya-Gamma augmentation.
/// counts is an n x K nonnegative integer matrix,
/// category-major (column k contiguous, at k*n) to match the combiner's omega_
/// layout; trials is the per-observation trial count n_i = sum_k counts[k*n + i]
/// (>= 0; a row with n_i = 0 enters no likelihood). Single-trial labels enter
/// as a one-hot counts matrix with every trial 1, the exact n_i = 1 reduction
/// the bridge builds.
struct MultinomialSpec {
  std::size_t numCategories = 0;      // K
  const int* counts = nullptr;        // borrowed n x K count matrix, category-major
  // borrowed per-observation trial count n_i, a double since a sum of ints may
  // pass an int
  const double* trials = nullptr;
  // borrowed n x K category offset in the same category-major layout, null for
  // none: the latent is f_ik + o_ik, so the offset enters the margins, the
  // working response and the reported softmax, never the leaf values
  const double* offset = nullptr;
  // borrowed per-observation whole counts, null for one row each: a row of
  // count w is w identical rows, PG(w n_i, .) with kappa w (y_ik - n_i/2), and
  // a count of 0 leaves the row out as a zero-trial row is
  const double* weights = nullptr;
  MultinomialForestSpec forest;       // shared across the K category forests
  // per-forest leaf scale anchor and k: the pairwise log-odds f_ik - f_ij is a
  // difference of two forests, so the per-forest node scale is the logistic
  // pi*sqrt(3) anchor divided by sqrt(2); tau = nodeScale / k is the per-forest
  // total-fit prior sd the level-centering move reads.
  double nodeScale = 3.847649490485592;  // pi*sqrt(3)/sqrt(2)
  double k = 2.0;
};

/// One forest's amplitude basis: the n x q matrix B_f whose row contracts with
/// the forest's amplitude vector a_f into the per-observation scalar the forest
/// enters the combination through, m_f(i) = dot(a_f, B_f(i, .)). Stored
/// ROW-major (row i at i * numColumns) because that contraction is the only
/// read: a row is contiguous and the multiplier costs one stream per forest.
///
/// q >= 1 always, and the width is uniform across rows, so there is no implicit
/// all-ones column to special-case - a forest whose multiplier is a plain
/// amplitude carries the ones column densely and reaches it by the same
/// contraction every other forest does. That is what leaves exactly one
/// multiplier path.
struct ForestBasis {
  std::vector<double> values;
  std::size_t numColumns = 0;
};

/// The scale one forest's constant leaf carries into the combination at each of
/// some rows: its amplitudes and the rows of its basis there, all borrowed, the
/// basis rows \c stride values apart.
struct ForestMultiplier {
  const double* amplitudes;
  const double* basis;
  std::size_t numColumns;
  std::size_t stride;

  /// The contraction of the amplitudes with row \p i of the basis, m_f(i) =
  /// dot(a_f, B_f(i, .)). One path, whatever K and whatever q_f - bcf reaches
  /// its two values through it rather than around it: the prognostic forest's
  /// column of ones contracts to a on every row, and the treatment forest's
  /// (control, treated) indicator pair contracts to b_{z_i}, both bitwise
  /// (a * 1 is a, and the zero-weighted term adds a zero).
  ///
  /// q >= 1 by construction, so the first product seeds the sum and no
  /// zero-initialized accumulator enters the arithmetic. The contraction runs
  /// FORWARD over the columns, which is a CONTRACT and not an implementation
  /// detail: at q > 2 a reassociation moves the multiplier by an ulp and every
  /// reader of it - the blend, the reparameterization, the amplitude
  /// conditional - with it.
  double at(std::size_t i) const {
    const double* row = basis + i * stride;
    double m = amplitudes[0] * row[0];
    for (std::size_t j = 1; j < numColumns; ++j) m += amplitudes[j] * row[j];
    return m;
  }
};

/// The combining response's glue: the per-forest amplitude
/// vectors and the bases they contract with, plus the sweep's per-forest
/// scratch. The combined location is a mu + b_z tau - the response mean under
/// gaussian (plus eps), the latent index under probit and logistic; a Chain
/// holds one only in BCF mode.
///
/// The amplitudes are ONE flat vector, forest f's block at amplitudeOffset[f]
/// and as wide as basis[f]: the general shape, of which bcf is the K = 2
/// instance (a) x (b0, b1). The named accessors below are that instance's
/// reading - the same three numbers, in their bcf spelling, for the glue
/// conditionals and the wire format that still speak it. They index THROUGH
/// amplitudeOffset rather than at 0/1/2: forest 1's block starts wherever
/// forest 0's ends, so a prognostic basis wider than one column moves it.
struct AmplitudeState {
  std::vector<ForestBasis> basis;
  std::vector<double> amplitudes{1.0, 0.0, 1.0};
  // length K + 1, prefix sums of q_f; seeded with bcf's shipped layout so the
  // accessors below read the constructed amplitudes before any install
  std::vector<std::size_t> amplitudeOffset{0, 1, 3};
  std::vector<ForestAmplitudePrior> prior;
  std::vector<double> combined, combinedTest, forestResponse, forestWeights;
  // each forest's multiplier and fits, refilled at every combination: the K
  // generalization of the pointers that blend hoisted out of its loop
  std::vector<ForestMultiplier> multipliers;
  std::vector<const double*> fitsByForest;
  // the q-variate conditional's scratch: the q x q crossproduct (factorized in
  // place), its q-vector of moments (the draw in place), and the row of the
  // weighted design the two accumulate from
  std::vector<double> crossproduct, moments, designRow;

  double* amplitudesOf(std::size_t f) {
    return amplitudes.data() + amplitudeOffset[f];
  }
  const double* amplitudesOf(std::size_t f) const {
    return amplitudes.data() + amplitudeOffset[f];
  }
  std::size_t numAmplitudes(std::size_t f) const {
    return amplitudeOffset[f + 1] - amplitudeOffset[f];
  }

  double& a() { return amplitudes[amplitudeOffset[0]]; }
  double a() const { return amplitudes[amplitudeOffset[0]]; }
  double& b0() { return amplitudes[amplitudeOffset[1]]; }
  double b0() const { return amplitudes[amplitudeOffset[1]]; }
  double& b1() { return amplitudes[amplitudeOffset[1] + 1]; }
  double b1() const { return amplitudes[amplitudeOffset[1] + 1]; }
  double& aVariance() { return prior[0].variance; }
  double aVariance() const { return prior[0].variance; }
};

/// Forest f's effective response and precision for its own leaf draws: the pair
/// a combiner forms so f's constant-leaf node sums reproduce the residual (y net
/// of the other forests' scaled contributions). Both pointers alias the
/// combiner's per-forest scratch and stay valid only until the next
/// formForestResponse call; a location forest routes into response, a variance
/// forest could later route into weights.
struct ForestResponse {
  const double* response;
  const double* weights;
};

/// The multi-forest coupling a Chain delegates to when it holds more than one
/// forest: per-forest residual formation and the combined per-observation
/// location the response model and sigma draw read. A Chain builds a combiner
/// only in a multi-forest mode (BCF today); a single-forest chain leaves
/// combiner_ null and never pays a virtual call. Templated on the leaf because
/// a combiner's post-combine move reaches Forest<L, ResidT>'s buffers.
///
/// The coupling draw (drawGlue), its post-combine move (afterCombine), the
/// reporting-channel map, and glue (de)serialization are declared here so a
/// subclass owns them without reshaping the base; the base leaves them inert so
/// a combiner that only forms an additive combination need not override them.
template <IntegrableLeafModel L, typename ResidT = double>
struct ForestCombiner {
  virtual ~ForestCombiner() = default;

  /// Forest f's (response, weights) against the residual; forests carries every
  /// forest's current fits, y/w the chain's working response and precisions.
  virtual ForestResponse formForestResponse(std::size_t f,
      const std::vector<Forest<L, ResidT>>& forests, const double* y,
      const double* w) = 0;

  /// The combined per-observation location over all forests; the pointer aliases
  /// combiner scratch, valid only until the next call.
  virtual const double* combinedFits(const std::vector<Forest<L, ResidT>>& forests) = 0;

  /// Whether combinedFits is finite wherever every forest's totals are, so that
  /// checking a sweep whose fits nobody reads need not form it.
  virtual bool finiteTotalsGiveFiniteFits() const { return false; }

  /// combinedFits' out-of-sample analog: the combined per-observation TEST
  /// location(s), formed from the forests' totalTestFits, aliasing combiner
  /// scratch valid only until the next call.
  virtual const double* combinedTestFits(
      const std::vector<Forest<L, ResidT>>& forests) = 0;

  /// Installs forest f's own n x numColumns amplitude basis, ROW-major, COPIED;
  /// false, installing nothing, off a coupling that carries no amplitudes or on
  /// a basis this one refuses. It is the SOLE basis-mutation route: synthesis
  /// is construction-only, so there is no second operation whose ordering
  /// against this one would have to be specified. Inert in the base.
  virtual bool setForestBasis(std::size_t, const double*, std::size_t) {
    return false;
  }
  /// Makes the room for a basis of \p numColumns columns on forest \p f, after
  /// which setForestBasis allocates nothing; changes nothing else.
  virtual void reserveForestBasis(std::size_t /*f*/,
                                  std::size_t /*numColumns*/) {}

  /// Replaces forest f's coefficient prior whole, as a creation resolving it
  /// gives it; false, writing nothing, off a coupling that carries no
  /// amplitudes. AmplitudeForestCombiner states what the block and a mixing
  /// variance become. Inert in the base.
  virtual bool setForestAmplitudePrior(std::size_t, const ForestAmplitudePrior&,
                                       ForestKind, double) {
    return false;
  }

  /// Whether this coupling OWNS its response as a count matrix that can be
  /// replaced on a live sampler at fixed K, n fixed between whole-data
  /// replacements (resizeRows). True only for a combiner whose response is
  /// the borrowed counts it reads directly - the chain's y is not that
  /// response, so the response-side conduit
  /// (supportsResponseMutation) cannot express the swap and must not be
  /// widened to it. Defaults false so a future coupling stays refused at the
  /// bridge until it is audited.
  virtual bool supportsCountsMutation() const { return false; }

  /// Swaps the borrowed n x K count matrix and its per-observation trials;
  /// inert unless a subclass carries them. Both are borrowed for the sampler's
  /// lifetime, as the constructed pair is, and both are re-read from scratch on
  /// the next sweep - the coupling caches nothing derived from either.
  virtual void setCounts(const int*, const double*) {}

  /// Sizes the per-row scratch to the store's observation count after a
  /// whole-data replacement and drops every borrowed per-row buffer and
  /// the mask, which describe the old rows; inert unless a subclass carries
  /// them. Composes nothing: the chain then installs the new rows' buffers
  /// through setCounts, setWeights, setCategoryOffset and
  /// setCategoryTestOffset, in that order, and the host the new rows' mask.
  /// Reached only where supportsCountsMutation holds.
  virtual void resizeRows() {}

  /// Swaps the borrowed n x K offset on the coupling's own linear predictor,
  /// clearing it at a null pointer; inert unless a subclass carries one. It is
  /// NOT the response model's offset, which every reported channel adds after
  /// the forests are combined: this one enters BEFORE the combination, which is
  /// the only place a per-category shift means anything under a softmax.
  virtual void setCategoryOffset(const double*) {}
  /// Makes the room setCategoryOffset needs, after which it allocates nothing;
  /// changes nothing else.
  virtual void reserveCategoryOffset() {}

  /// The test-side twin: swaps the borrowed nTest x K offset the combined TEST
  /// location reads, clearing it at a null pointer; inert unless a subclass
  /// carries one. It is a separate object from the train offset - the test rows
  /// are other rows, so neither can be derived from the other - and it enters
  /// the test blend at the same place the train offset enters combinedFits.
  virtual void setCategoryTestOffset(const double*) {}

  /// The amplitude channel on the combining response, for the per-forest
  /// reporting path. totalAmplitudes is the CAPABILITY probe as well as the
  /// length: 0 says this coupling carries no amplitudes at all, which is how
  /// the "no glue" answer reaches the caller, and a coupling that carries any
  /// carries at least one per forest. numForestAmplitudes(f) is forest f's own
  /// width q_f (the vector is ragged), and amplitudes writes all
  /// totalAmplitudes() coordinates forest-major, block f at the widths' prefix
  /// sum.
  virtual std::size_t totalAmplitudes() const { return 0; }
  virtual std::size_t numForestAmplitudes(std::size_t) const { return 0; }
  /// The totalAmplitudes() coordinates in that layout, borrowed until the next
  /// glue draw; null where there are none.
  virtual const double* amplitudeValues() const { return nullptr; }
  void amplitudes(double* out) const {
    std::copy_n(amplitudeValues(), totalAmplitudes(), out);
  }

  /// The coupling draw and its likelihood-invariant post-combine move, fired at
  /// the fixed sweep points; inert unless a subclass couples the forests.
  ///
  /// An afterCombine that writes leaf values owns every cache derived from
  /// them: a forest's totalFits may leave the sweep differing from its leaves
  /// by rounding only, so a move that adds to the leaves adds to the cache, and
  /// one that multiplies them multiplies it. Chain checks this under !NDEBUG at
  /// the end of every sweep, grow-from-root included.
  virtual void drawGlue(ext_rng*, double, const double*, const double*,
                        const std::vector<Forest<L, ResidT>>&) {}
  virtual void afterCombine(std::vector<Forest<L, ResidT>>&, bool, std::size_t,
                            ext_rng*) {}

  /// A per-forest pre-update hook, fired inside the sweep just before forest f's
  /// tree update, with the partially updated forests (0..f-1 new this sweep,
  /// f..K-1 old). An interleaved coupling draws forest f's latents here against
  /// the CURRENT margins, immediately before formForestResponse(f) reads them;
  /// the base no-op consumes no rng, so every additive combiner (BCF included)
  /// stays bitwise unchanged. Fired in both sweep loops (run and grow-from-root).
  virtual void drawForestGlue(std::size_t, ext_rng*,
                              const std::vector<Forest<L, ResidT>>&) {}

  /// The reporting map: which forest the scalar channels (variable counts, k,
  /// split probabilities) address, and whether the log-likelihood channel is
  /// defined. BCF reports forest 0 and leaves that channel undefined (no
  /// per-observation location the response model can see to score).
  virtual std::size_t reportedForest() const { return 0; }
  virtual bool logLikelihoodIsDefined() const { return true; }

  /// Whether the per-draw per-forest reporting channels are defined: every
  /// forest's own function values and the scalars that recombine them into the
  /// per-observation location. True only for a coupling that composes its
  /// forests through such scalars (BCF: a mu + b_z tau, reported as the fits of
  /// both forests plus (a, b0, b1)); false otherwise, so a run over any other
  /// model allocates and computes nothing for either channel. storeSample fills
  /// them from forestTotalFits and amplitudes, and the run bridge reads this
  /// predicate to decide whether the channels exist at all.
  virtual bool forestReportingIsDefined() const { return false; }

  /// How many per-observation channels combinedFits packs, one per reported
  /// location: 1 for every additive combiner (BCF's a mu + b_z tau is a single
  /// location), K for a model whose combined output is K per-observation values
  /// (softmax probabilities). storeSample loops its training/test writes over
  /// this count, and the run bridge sizes the fits arrays by it; L = 1 leaves
  /// the single-location byte layout every existing path relies on.
  virtual std::size_t numReportedLocations() const { return 1; }

  /// The variable-count reporting set: how many forests the per-sample split-
  /// usage channel CAN record, and which forest slot j addresses. A
  /// single-forest model reports the reported forest alone (count 1, slot 0 =
  /// reportedForest, this base); a model whose forests each carry their own
  /// splits reports all of them, slot j = forest j - multinomial's category
  /// forests and the multi-forest amplitude coupling's alike, so "additive"
  /// does not decide it. This is a CEILING, not the width a run writes:
  /// storeSample loops its varcount writes over the CALLER's declared
  /// Results::numVariableCountForests, which Sampler::run clamps to this count
  /// once and the run bridge sizes the varcount array by, so a caller
  /// declaring 1 (the flat C API, an embedded callback loop) still gets slot 0
  /// and the single-forest byte layout its buffer is sized for. Distinct from
  /// numReportedLocations (softmax output channels): a model's fits-location
  /// count may diverge from its forest count - the amplitude coupling reports
  /// one location and every forest - so the varcount axis is keyed on its own
  /// forest set.
  virtual std::size_t numVariableCountForests() const { return 1; }
  virtual std::size_t variableCountForest(std::size_t) const {
    return reportedForest();
  }

  /// Whether the response-side conduit is safe on this coupling: the bridge
  /// gates the whole response swap, the offset swap (both at
  /// updateScale = false) and the case-weight swap on this one predicate, not
  /// setResponse alone. True only for a combiner that caches NOTHING per-forest
  /// across sweeps and re-derives every per-forest residual and precision from
  /// the chain's working response and weights on every sweep. Defaults false so
  /// a future multi-forest model stays refused at the bridge until it is
  /// audited. Named for the swap it was introduced for; the name does not
  /// narrow it.
  virtual bool supportsResponseMutation() const { return false; }

  /// Whether this coupling admits a caller-supplied per-forest, per-observation
  /// weight; Chain::setForestWeights states the semantics and is the only
  /// consumer. True only for a combiner whose per-forest precisions are a plain
  /// multiplicative factor on forest f's own leaf conditionals, so a row factor
  /// composed into them cannot invalidate anything the coupling carries.
  /// Defaults false so a future multi-forest model stays refused until it is
  /// audited.
  virtual bool supportsForestWeights() const { return false; }

  /// Installs (or clears, at a null pointer) the validated 0/1 active-row mask
  /// on a coupling that owns its OWN per-observation precisions; inert unless a
  /// subclass carries them. An additive coupling needs no override: its
  /// per-forest precisions are formed from the chain's working weights, which
  /// the response model has already composed the mask into.
  ///
  /// GLOBAL by construction - there is no forest index. A row is in the data
  /// set for the sampler or it is not; a coupling whose forests share one
  /// likelihood cannot restrict it forest by forest (MultinomialForestCombiner
  /// states the model reason).
  ///
  /// Chain::setActiveRows owns the single validating and normalizing scan and
  /// calls this after the response model's own install, so the values here are
  /// exactly 0 or 1, the length is the constructed n, and a null pointer means
  /// every row is active. The values are COPIED.
  virtual void setActiveRows(const double*) {}

  /// ResponseModel::reserveRowsOut's part for a coupling that composes the
  /// mask and the weights itself; inert otherwise.
  virtual void reserveRowsOut() {}

  /// Installs the case weights, borrowed, or clears them at a null pointer, on
  /// a coupling that owns its own per-observation precisions; inert unless a
  /// subclass carries them, an additive coupling reading the weights the
  /// response model has composed into the chain's working weights. Nothing is
  /// drawn.
  virtual void setWeights(const double*) {}

  /// Glue (de)serialization into the ragged amplitude state fields; inert
  /// unless the combiner carries glue. glueIsValid is the LAYOUT check
  /// stateIsValid routes through: a state carrying the same total over
  /// different per-forest widths - q = (1, 3) against a live q = (2, 2) -
  /// would otherwise be written straight through the live offsets and silently
  /// permute the blocks. Accepting on a state that carries no glue keeps a
  /// mismatched restore a no-op rather than a refusal, as restoreGlue is.
  virtual void serializeGlue(ChainStateData&) const {}
  virtual void restoreGlue(const ChainStateData&) {}
  virtual bool glueIsValid(const ChainStateData&) const { return true; }

  /// What draws the Polya-Gamma rows of a coupling that owns them, its counts,
  /// method and test settings; null for one that leaves them to the response.
  virtual PolyaGammaRows* polyaGammaRows() { return nullptr; }

  /// ResponseModel::setRefreshCancel, for a Polya-Gamma glue draw.
  void setRefreshCancel(const std::function<bool()>* cancel) {
    refreshPoll_.set(cancel);
  }

protected:
  InterruptPoll refreshPoll_;
};

/// BCF's combiner: a prognostic forest mu (forest 0) and a
/// treatment forest tau (forest 1) combined into the location a mu + b_z tau,
/// which is the response mean under gaussian (plus eps) and the latent index
/// under probit and logistic. Holds the glue (the scalar a via its half-Cauchy
/// scale mixture aVariance, and the treatment scales b0/b1 over control/treated)
/// and the sweep's per-forest scratch. Constant leaf only, as the whole BCF
/// chain is.
template <IntegrableLeafModel L, typename ResidT = double>
struct AmplitudeForestCombiner : ForestCombiner<L, ResidT> {
  static_assert(!L::hasVectorParams,
                "an amplitude coupling is a constant-leaf model");

  /// numForests is the chain's own forest count, which sizes every per-forest
  /// array here. It defaults to bcf's two so a fixture need not state it.
  ///
  /// priors holds each forest's amplitude prior as the calibration map
  /// resolved it (forestMapEntry), which the chain does once for each
  /// construction; nothing is resolved here. A forest it does not reach
  /// enters with a plain amplitude and the default prior.
  ///
  /// Basis SYNTHESIS happens here and nowhere else. Under the K-length spec
  /// each forest takes the basis its entry carries, or the dense all-ones
  /// column when it multiplies nothing; under bcf's two-forest spelling
  /// forest 1 takes the (1 - z, z) indicator pair z implies. There is
  /// deliberately no mid-life synthesis route: setForestBasis is the only
  /// mutator, so the question of which of two operations wins does not arise.
  ///
  /// A held block is set here to its kind's value, as a live hold sets it
  /// (setForestAmplitudePrior), at any position, after the
  /// layout that keeps every drawn block's start: 1 for a forest with no
  /// basis, (0, 1) for the two levels of a factor, 1 for a numeric column
  /// (dec-B354). A drawn numeric coefficient starts at 1 wherever it stands.
  /// startScales multiplies each drawn block's start, once, and is not kept;
  /// where it does not reach a forest, as on a fixture's combiner, the block
  /// starts as it stands.
  ///
  /// \throws std::invalid_argument for a forest whose kind does not fit its
  /// basis (one with none handed a basis, one of levels or numbers handed
  /// none), for a numeric basis of several columns, which has no rule, and
  /// for a held block of levels of other than two columns, which has no
  /// value.
  AmplitudeForestCombiner(const ColumnStore& data, const AmplitudeSpec& spec,
                    const std::vector<ForestAmplitudePrior>& priors,
                    std::size_t numForests = 2,
                    const std::vector<double>& startScales = {})
      : data_(data), numForests_(numForests < 2 ? 2 : numForests) {
    std::size_t n = data_.numObservations;
    std::vector<ForestSpec> forests = expandForestSpecs(spec);
    bool synthesized = spec.forests.empty();
    glue_.basis.resize(numForests_);
    glue_.prior.resize(numForests_);
    for (std::size_t f = 0; f < numForests_; ++f) {
      bool handed = f < forests.size() && forests[f].basis != nullptr;
      if (f < forests.size()) {
        bool multiplies = forests[f].kind != ForestKind::none;
        if (!multiplies && handed)
          throw std::invalid_argument(
            "a forest with no basis takes none");
        if (multiplies && !handed && !(synthesized && f == 1))
          throw std::invalid_argument(
            "a forest of levels or of numbers needs its basis");
        if (forests[f].kind == ForestKind::numeric &&
            forests[f].numBasisColumns != 1)
          throw std::invalid_argument(
            "a numeric basis of several columns has no rule");
      }
      if (handed) {
        glue_.basis[f].numColumns = forests[f].numBasisColumns;
        glue_.basis[f].values.assign(
          forests[f].basis, forests[f].basis + n * forests[f].numBasisColumns);
      } else {
        glue_.basis[f].numColumns = 1;
        glue_.basis[f].values.assign(n, 1.0);
      }
      if (f < priors.size()) glue_.prior[f] = priors[f];
    }
    // bcf's two-forest spelling names its treatment basis by the indicator it
    // contrasts on rather than by the pair; the pair is that indicator's
    // two-level factor basis, whose amplitudes are exactly (b0, b1)
    if (synthesized && numForests_ > 1) synthesizeIndicatorBasis(1, spec.z);
    // the seeded layout is two forests', and the rest start with no block
    glue_.amplitudeOffset.resize(numForests_ + 1, glue_.amplitudeOffset.back());
    for (std::size_t f = 0; f < numForests_; ++f)
      setAmplitudeWidth(f, glue_.basis[f].numColumns);
    // where two or more forests have no basis, a drawn one starts at 1 rather
    // than at its position's seed, so none starts out of the model
    std::size_t numPlain = 0;
    for (std::size_t f = 0; f < numForests_ && f < forests.size(); ++f)
      if (forests[f].kind == ForestKind::none) ++numPlain;
    for (std::size_t f = 0; f < numForests_ && f < forests.size(); ++f) {
      if (!glue_.prior[f].update) holdAtKindValue(f, forests[f].kind);
      else if (forests[f].kind == ForestKind::numeric ||
               (numPlain > 1 && forests[f].kind == ForestKind::none))
        glue_.amplitudesOf(f)[0] = 1.0;
    }
    for (std::size_t f = 0; f < numForests_ && f < startScales.size(); ++f)
      if (glue_.prior[f].update)
        for (std::size_t j = 0; j < glue_.numAmplitudes(f); ++j)
          glue_.amplitudesOf(f)[j] *= startScales[f];
  }

  /// The SOLE basis-mutation route, at any forest and any width, and therefore
  /// the owner of the guards nothing else is left to apply: the index, a
  /// positive width, and finiteness. A refused install writes nothing.
  ///
  /// Ordering is LAST INSTALL WINS, per forest, and both orderings of a widen
  /// and a swap collapse to that one rule because there is only one operation:
  /// setAmplitudeWidth resizes the one block and carries every other by
  /// position, so a widen-then-swap leaves the widening standing and a
  /// swap-then-widen carries the swapped values to their new offsets.
  /// Amplitudes PRESERVE and remap; a width-preserving install is the bitwise
  /// identity on every one of them.
  bool setForestBasis(std::size_t f, const double* values,
                      std::size_t numColumns) override {
    std::size_t n = data_.numObservations;
    if (f >= glue_.basis.size() || numColumns == 0 || values == nullptr)
      return false;
    for (std::size_t i = 0; i < n * numColumns; ++i)
      if (!std::isfinite(values[i])) return false;
    reserveForestBasis(f, numColumns);
    glue_.basis[f].numColumns = numColumns;
    glue_.basis[f].values.assign(values, values + n * numColumns);
    setAmplitudeWidth(f, numColumns);
    return true;
  }
  void reserveForestBasis(std::size_t f, std::size_t numColumns) override {
    if (f >= glue_.basis.size()) return;
    glue_.basis[f].values.reserve(data_.numObservations * numColumns);
    glue_.amplitudes.reserve(glue_.amplitudes.size() + numColumns);
  }

  /// Forest f's coefficient prior replaced whole by \p prior, one write
  /// between sweeps. Held, the block is set to its kind's value at once
  /// (holdAtKindValue), so a reader sees it before the next sweep. Drawn, the
  /// block is left where it stands, its next draw starting from there; a
  /// mixing variance is the one in force where the old prior was drawn and
  /// mixing too, a df changed being no reason to move it, and otherwise
  /// \p normalVariance, the variance of the kind's normal; a fixed variance
  /// is the new prior's. The caller checks a held block has a value for
  /// \p kind; nothing is drawn.
  bool setForestAmplitudePrior(std::size_t f, const ForestAmplitudePrior& prior,
                               ForestKind kind,
                               double normalVariance) override {
    if (f >= glue_.prior.size()) return false;
    ForestAmplitudePrior& current = glue_.prior[f];
    const bool wasMixing = current.update && current.mixtureScale > 0.0;
    const double variance = current.variance;
    current = prior;
    if (!prior.update) {
      holdAtKindValue(f, kind);
    } else if (prior.mixtureScale > 0.0) {
      current.variance = wasMixing ? variance : normalVariance;
    }
    return true;
  }

  std::size_t totalAmplitudes() const override {
    return glue_.amplitudes.size();
  }
  std::size_t numForestAmplitudes(std::size_t f) const override {
    return f < glue_.basis.size() ? glue_.numAmplitudes(f) : 0;
  }
  const double* amplitudeValues() const override {
    return glue_.amplitudes.data();
  }

  /// A multiplier at most this fraction of the largest absolute multiplier its
  /// forest has over the rows is taken as exactly zero: sqrt(DBL_EPSILON) =
  /// 2^-26 = 1.4901161193847656e-08, which R's all.equal,
  /// tinytest::expect_equal and testthat all default to when asked whether two
  /// numbers are the same. Written as a hex literal because 2^-26 is exact.
  static constexpr double zeroMultiplierTolerance = 0x1p-26;

  /// Effective response and precision forest f's constant-leaf draws see so that
  /// m_f * f_f explains the residual (y minus the other forests' scaled
  /// contributions): response r_i / m_f, weight w_i m_f^2, which reproduce the
  /// leaf's node sums without touching the leaf math.
  ///
  /// A multiplier indistinguishable from zero at that tolerance, relative to
  /// the forest's largest absolute multiplier in this sweep, says row i
  /// carries no information about forest f, so the row leaves with exactly zero
  /// weight and exactly zero response. The bound is RELATIVE so that a basis
  /// in other units, a numeric column of values near 1e-9, is the same forest:
  /// scaling every multiplier by a power of two leaves the same rows in. The
  /// largest is taken over the rows of positive weight \p w, every row when
  /// \p w is null or none is positive, so a row out of the likelihood moves no
  /// other row in or out. A forest whose largest is zero loses every row. The zero RESPONSE is required rather than
  /// cosmetic: the chain reads this buffer arithmetically when it rolls the
  /// running residual and finalizes total fits, and the node sufficient-statistic
  /// kernels accumulate w * y, where a zero weight against an amplified response
  /// would be 0 * inf. The tolerance doubles as a condition-number cap: the
  /// division amplifies by at most 2^26 relative to the forest's largest
  /// multiplier, whatever the family, the weights and K. What the amplification does NOT reach is the arithmetic downstream,
  /// which cancels it exactly - the node kernels accumulate sumWeights =
  /// sum_i w_i m_i^2 and sumWeightedResponse = sum_i (w_i m_i^2)(r_i / m_i),
  /// whose exact value is sum_i w_i m_i r_i, and combinedFits and
  /// drawForestAmplitude keep the exact multiplier throughout. (An absolute
  /// precision claim would need a bounded numerator as well, which only
  /// gaussian supplies, by range-anchoring its working response to
  /// [-0.5, 0.5].)
  ///
  /// The snap belongs to this REPARAMETERIZATION, not to the model: combinedFits
  /// and drawGlue keep the exact multiplier, so a snapped row still receives
  /// m_f f_f(x_i) in the combination and still informs the glue draw.
  ///
  /// The residual accumulates FORWARD, subtracting the other forests in
  /// increasing index order from y. That is a CONTRACT once K > 2 - the
  /// direction is bitwise-visible there, as combinedFits' is at K = 2 - and it
  /// is deliberately NOT combinedFits' reverse: this sum has no two-term fused
  /// expression to reproduce, and the amplitude conditional forms the same
  /// residual the same way, so the two per-forest residuals agree by
  /// construction rather than by coincidence.
  ForestResponse formForestResponse(std::size_t f,
      const std::vector<Forest<L, ResidT>>& forests, const double* y,
      const double* w) override {
    std::size_t n = data_.numObservations;
    glue_.forestResponse.resize(n);
    glue_.forestWeights.resize(n);
    double largest = 0.0;
    bool anyIn = false;
    for (std::size_t i = 0; i < n; ++i) {
      if (w != nullptr && !(w[i] > 0.0)) continue;
      anyIn = true;
      largest = std::max(largest, std::fabs(forestMultiplier(f, i)));
    }
    if (!anyIn)
      for (std::size_t i = 0; i < n; ++i)
        largest = std::max(largest, std::fabs(forestMultiplier(f, i)));
    double bound = largest > 0.0 ? zeroMultiplierTolerance * largest
                                 : std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < n; ++i) {
      double m = forestMultiplier(f, i);
      if (std::fabs(m) <= bound) {
        glue_.forestResponse[i] = 0.0;
        glue_.forestWeights[i] = 0.0;
        continue;
      }
      double resid = y[i];
      for (std::size_t g = 0; g < forests.size(); ++g)
        if (g != f) resid -= forestMultiplier(g, i) * forests[g].totalFits[i];
      glue_.forestResponse[i] = resid / m;
      glue_.forestWeights[i] = (w == nullptr ? 1.0 : w[i]) * m * m;
    }
    return {glue_.forestResponse.data(), glue_.forestWeights.data()};
  }

  /// The combined location, sum_f m_f(i) f_f(x_i), accumulated WITHIN the row
  /// and from the LAST forest DOWN.
  ///
  /// The direction is load-bearing and measured, not stylistic. Under fused
  /// multiply-add contraction (clang's default for C++) exactly one product in
  /// a sum escapes its own rounding - the one the closing add absorbs - and the
  /// two-forest blend this replaces, `a mu + b_z tau` as a single expression,
  /// absorbed forest 0's. Seeding the accumulator with the LAST forest leaves
  /// forest 0's product as the only bare multiply in the closing add, so it is
  /// the one contracted and bcf's K = 2 instance stays bitwise. Accumulating
  /// FORWARD absorbs the last forest's product instead, flipping a sizable
  /// fraction of rows by one ulp, and that one-ulp difference walks into the
  /// whole trajectory - measured, every bcf-equivalence scenario turns red
  /// on mu, tau, glue, sigma and train.
  ///
  /// The multiplier here is the EXACT contraction: the reparameterization's
  /// near-zero snap belongs to formForestResponse and must not be shared with
  /// this reader, which still owes a snapped row its m_f f_f.
  const double* combinedFits(const std::vector<Forest<L, ResidT>>& forests) override {
    glue_.multipliers.resize(forests.size());
    glue_.fitsByForest.resize(forests.size());
    for (std::size_t f = 0; f < forests.size(); ++f) {
      glue_.multipliers[f] = multiplierOf(f);
      glue_.fitsByForest[f] = forests[f].totalFits.data();
    }
    return combineRows(data_.numObservations, glue_.combined);
  }

  /// The same at the test rows, over the bases the store holds for them
  /// (ColumnStore::testBases). Each is as wide as the forest's amplitude block,
  /// which the caller of setTestBasis keeps so.
  const double* combinedTestFits(
      const std::vector<Forest<L, ResidT>>& forests) override {
    static constexpr double one = 1.0;
    glue_.multipliers.resize(forests.size());
    glue_.fitsByForest.resize(forests.size());
    for (std::size_t f = 0; f < forests.size(); ++f) {
      const TestBasis basis =
        f < data_.testBases.size() ? data_.testBases[f] : TestBasis{};
      assert(basis.numColumns == glue_.numAmplitudes(f));
      const bool multiplies = basis.values != nullptr;
      // a forest with no basis reads one row of ones at every row
      glue_.multipliers[f] = {glue_.amplitudesOf(f),
                              multiplies ? basis.values : &one,
                              basis.numColumns,
                              multiplies ? basis.numColumns : 0};
      glue_.fitsByForest[f] = forests[f].totalTestFits.data();
    }
    return combineRows(data_.numTestObservations, glue_.combinedTest);
  }

  /// The amplitude conditionals, forest by forest in index order: each block is
  /// drawn jointly from its Gaussian full conditional given the other forests,
  /// and a scale-mixture prior's variance is refreshed immediately after its own
  /// block (a as the mu coefficient under the half-Cauchy mixture, b0/b1 as
  /// the tau coefficients over control/treated).
  ///
  /// ONE conditional serves every shape, and no branch selects among them.
  /// At q = 1 the square-root-free solve is the scalar draw
  /// n / P + e / sqrt(P); over an ORTHOGONAL basis - an indicator pair, any
  /// factor basis - the unit triangles are identity, so the block is q scalar
  /// draws in coordinate order, one standard normal each. A K = 2 indicator
  /// shape is therefore drawn by exactly the arithmetic a two-scalar
  /// conditional spells out, differing only in accumulation order.
  ///
  /// The block contracts the whole design ROW rather than keying group
  /// accumulators off an indicator column, so a continuous two-column basis is
  /// the same conditional rather than silently a different model. A
  /// scale-mixture prior is refreshed at ANY forest that declares one, not at
  /// forest 0 alone. Together those are why no basis-shape predicate is
  /// needed: there is no shape this conditional must be routed around, and
  /// none it reads as anything but a design matrix.
  void drawGlue(ext_rng* rng, double sigma, const double* y, const double* w,
                const std::vector<Forest<L, ResidT>>& forests) override {
    drawAmplitudes(rng, sigma, y, w, forests);
  }

  /// BCF reports the prognostic forest (forest 0, the base default) but leaves
  /// the log-likelihood channel undefined: the blended per-observation location
  /// is not visible to the response model to score.
  bool logLikelihoodIsDefined() const override { return false; }

  /// Both per-forest channels are defined here: mu and tau are the forests'
  /// own function values, and (a, b0, b1) is exactly the scalar set that
  /// recombines them, so a consumer reads both surfaces off one run.
  bool forestReportingIsDefined() const override { return true; }

  /// Each forest records its own splits, as the softmax coupling's do: the
  /// per-sample varcount channel is numForests_ wide, slot j addressing forest
  /// j, so the prognostic forest keeps slot 0 (the exact bytes a caller
  /// declaring one forest still gets) and the treatment forest follows it.
  /// Chain::numVariableCountForests clamps this to the chain's own forest
  /// count: the constructor rounds numForests_ UP to two, so a combiner built
  /// standalone below that would otherwise report a forest the chain has not
  /// got and storeSample would index past forests_.
  std::size_t numVariableCountForests() const override { return numForests_; }
  std::size_t variableCountForest(std::size_t j) const override { return j; }

  /// BCF admits the scale-pinned response and offset swaps on two conditions,
  /// both of which hold for every family the coupling is built with. FIRST,
  /// the response re-maps y and touches no forest, so every leaf calibration
  /// and the sigma prior stay put: under gaussian that is the re-map through
  /// the pinned (min_, range_), and under a latent family the transform is the
  /// identity and sigma pinned outright, the next sweep drawing the latents
  /// against the COMBINED location. SECOND, this combiner
  /// caches nothing per-forest across sweeps - formForestResponse re-derives
  /// every per-forest residual and precision from the chain's y and w each
  /// sweep, and the glue lives here rather than in the response, so it carries
  /// over; read as the WORKING y and w, which the response itself refreshes,
  /// that holds under a latent family unchanged. The same two conditions open
  /// the case-weight swap, which needs no pinned scale of its own: setWeights
  /// does not move the transform, and the map's anchor - the response sd under
  /// gaussian, the link's own error sd otherwise - is unweighted either way.
  bool supportsResponseMutation() const override { return true; }

  /// BCF's per-forest precision is w_i m_f^2, re-derived from y and w every
  /// sweep and read by nothing else, so a caller-supplied row factor composes
  /// into it exactly and carries nothing across sweeps.
  bool supportsForestWeights() const override { return true; }

  /// The amplitude block into and out of the ragged wire format: the per-forest
  /// widths, the flat amplitude vector, and each forest's prior variance.
  /// serializeGlue owns the hasAmplitudes flag (the "carries glue" marker);
  /// restoreGlue is a no-op on a state that carries none, so a mismatched
  /// restore leaves the glue at its constructed values, and glueIsValid has
  /// already refused a state whose LAYOUT differs - a total is not a layout,
  /// and restoreGlue writes through the live offsets.
  ///
  /// The bases themselves are NOT here. They are model configuration, carried
  /// by the host across a re-creation the way the design matrix is, and they
  /// arrive at CONSTRUCTION - so a widening applied after a restore preserves
  /// and remaps the RESTORED amplitudes rather than the constructed ones.
  ///
  /// restoreGlue installs what a forest draws and nothing it holds fixed: its
  /// amplitudes where the forest updates them, its prior variance where a
  /// scale mixture refreshes it. The rest are the destination's model.
  void serializeGlue(ChainStateData& state) const override {
    state.hasAmplitudes = true;
    std::size_t numForests = glue_.basis.size();
    state.amplitudeWidths.resize(numForests);
    state.amplitudeVariances.resize(numForests);
    for (std::size_t f = 0; f < numForests; ++f) {
      state.amplitudeWidths[f] = glue_.numAmplitudes(f);
      state.amplitudeVariances[f] = glue_.prior[f].variance;
    }
    state.amplitudes = glue_.amplitudes;
    if (numForests == 2 && state.amplitudeWidths[0] == 1 &&
        state.amplitudeWidths[1] == 2) {
      state.a = glue_.a();
      state.aVariance = glue_.aVariance();
      state.b0 = glue_.b0();
      state.b1 = glue_.b1();
    }
  }
  void restoreGlue(const ChainStateData& state) override {
    if (!state.hasAmplitudes) return;
    if (state.amplitudeWidths.empty()) {
      // a hand-written bcf-shaped state: the four named scalars are the whole
      // block, and only on the layout they name
      if (glue_.amplitudes.size() != 3 || glue_.numAmplitudes(0) != 1) return;
      if (glue_.prior[0].update) glue_.a() = state.a;
      if (glue_.prior[0].mixtureScale > 0.0)
        glue_.aVariance() = state.aVariance;
      if (glue_.prior[1].update) {
        glue_.b0() = state.b0;
        glue_.b1() = state.b1;
      }
      return;
    }
    if (!glueIsValid(state)) return;
    for (std::size_t f = 0; f < glue_.prior.size(); ++f) {
      ForestAmplitudePrior& prior = glue_.prior[f];
      if (prior.update)
        std::copy_n(state.amplitudes.data() + glue_.amplitudeOffset[f],
                    glue_.numAmplitudes(f), glue_.amplitudesOf(f));
      if (prior.mixtureScale > 0.0)
        prior.variance = state.amplitudeVariances[f];
    }
  }
  bool glueIsValid(const ChainStateData& state) const override {
    if (!state.hasAmplitudes || state.amplitudeWidths.empty()) return true;
    std::size_t numForests = glue_.basis.size();
    if (state.amplitudeWidths.size() != numForests ||
        state.amplitudeVariances.size() != numForests ||
        state.amplitudes.size() != glue_.amplitudes.size())
      return false;
    for (std::size_t f = 0; f < numForests; ++f)
      if (state.amplitudeWidths[f] != glue_.numAmplitudes(f)) return false;
    return true;
  }

private:
  friend struct TestPeer;

  /// The general sweep over the amplitude blocks: forest by forest in INDEX
  /// order, each block's q-variate conditional drawn given the current value of
  /// every other block, so the pass is a Gibbs scan and a block sees the blocks
  /// before it already updated. A scale-mixture prior's variance is refreshed
  /// straight after its own block, from the q-variate inverse-gamma
  /// conditional IG((1 + q)/2, (scale^2 + ||a_f||^2)/2), whose shape is 1.0 at
  /// q = 1 and grows by a half per amplitude coordinate, or, where a df nu is
  /// stated, IG((nu + q)/2, (nu scale^2 + ||a_f||^2)/2). The two are separate
  /// expressions so that a forest stating none draws bcf's bits under any
  /// contraction of multiply-adds.
  void drawAmplitudes(ext_rng* rng, double sigma, const double* y,
                      const double* w,
                      const std::vector<Forest<L, ResidT>>& forests) {
    double invSigmaSq = 1.0 / (sigma * sigma);
    for (std::size_t f = 0; f < forests.size(); ++f) {
      ForestAmplitudePrior& prior = glue_.prior[f];
      if (!prior.update) continue;
      drawForestAmplitude(f, rng, invSigmaSq, y, w, forests);
      if (!(prior.mixtureScale > 0.0)) continue;
      std::size_t q = glue_.numAmplitudes(f);
      const double* amplitude = glue_.amplitudesOf(f);
      double squaredNorm = amplitude[0] * amplitude[0];
      for (std::size_t j = 1; j < q; ++j)
        squaredNorm += amplitude[j] * amplitude[j];
      if (std::isnan(prior.mixtureDf)) {
        double rate = 0.5 * squaredNorm +
                      0.5 * prior.mixtureScale * prior.mixtureScale;
        prior.variance = 1.0 / ext_rng_simulateGamma(
          rng, 0.5 * (1.0 + static_cast<double>(q)), 1.0 / rate);
      } else {
        double nu = prior.mixtureDf;
        double rate = 0.5 * squaredNorm +
                      0.5 * nu * prior.mixtureScale * prior.mixtureScale;
        prior.variance = 1.0 / ext_rng_simulateGamma(
          rng, 0.5 * (nu + static_cast<double>(q)), 1.0 / rate);
      }
    }
  }

  /// Forest f's amplitude block, drawn jointly from its Gaussian full
  /// conditional. The block's design row is its basis row scaled by the
  /// forest's own fit, x_i = B_f(i,.) f_f(x_i), against the residual y net of
  /// every other forest's contribution, so the conditional's precision is
  /// P = I/priorVar + sum_i w_i x_i x_i' / sigma^2 and its first moment
  /// sum_i w_i x_i r_i / sigma^2. The prior term is what keeps P positive
  /// definite whatever the basis does, which is why the factorization below
  /// needs no failure path.
  ///
  /// ACCUMULATION CONVENTIONS, all three observable once q > 1 or K > 2, and
  /// all three FORWARD here. The residual subtracts the other forests in
  /// increasing index order (formForestResponse's convention, the one a
  /// per-forest residual has always used - and NOT combinedFits' reverse, which
  /// is load-bearing for a different reason: reproducing a two-term fused
  /// expression). The crossproduct and moment sums accumulate over rows in
  /// index order, and the design row contracts forward over columns, exactly as
  /// forestMultiplier does. Each is a bitwise-visible choice; changing any of
  /// them moves draws.
  ///
  /// The factorization is the square-root-free L D L' rather than the Cholesky
  /// the leaf models use, because only its solve reduces to one division per
  /// coordinate: over an ORTHOGONAL basis - bcf's indicator pair, any factor
  /// basis - the unit triangles are exactly identity, so the q-variate draw is
  /// q scalar draws bitwise, in coordinate order, one standard normal each.
  void drawForestAmplitude(std::size_t f, ext_rng* rng, double invSigmaSq,
                           const double* y, const double* w,
                           const std::vector<Forest<L, ResidT>>& forests) {
    std::size_t n = data_.numObservations;
    const ForestBasis& basis = glue_.basis[f];
    std::size_t q = basis.numColumns;
    const double* fits = forests[f].totalFits.data();

    std::vector<double>& crossproduct = glue_.crossproduct;
    std::vector<double>& moments = glue_.moments;
    std::vector<double>& row = glue_.designRow;
    crossproduct.assign(q * q, 0.0);
    moments.assign(q, 0.0);
    row.resize(q);
    double priorPrecision = 1.0 / glue_.prior[f].variance;
    for (std::size_t j = 0; j < q; ++j) crossproduct[j * q + j] = priorPrecision;

    for (std::size_t i = 0; i < n; ++i) {
      double wi = w == nullptr ? 1.0 : w[i];
      double resid = y[i];
      for (std::size_t g = 0; g < forests.size(); ++g)
        if (g != f) resid -= forestMultiplier(g, i) * forests[g].totalFits[i];
      const double* values = basis.values.data() + i * q;
      for (std::size_t j = 0; j < q; ++j) row[j] = values[j] * fits[i];
      for (std::size_t j = 0; j < q; ++j) {
        for (std::size_t k = 0; k <= j; ++k)
          crossproduct[j * q + k] += wi * row[j] * row[k] * invSigmaSq;
        moments[j] += wi * row[j] * resid * invSigmaSq;
      }
    }

    // the draw is L'^-1 (D^-1 L^-1 num + D^-1/2 e): the conditional mean and a
    // normal deviate with covariance P^-1, formed together so the pivot divides
    // the moment exactly once
    unitLowerDecompose(crossproduct.data(), q);
    solveUnitLowerTriangular(crossproduct.data(), q, moments.data());
    for (std::size_t j = 0; j < q; ++j) {
      double pivot = crossproduct[j * q + j];
      moments[j] = moments[j] / pivot +
                   ext_rng_simulateStandardNormal(rng) / std::sqrt(pivot);
    }
    solveUnitLowerTriangularTransposed(crossproduct.data(), q, moments.data());

    double* amplitude = glue_.amplitudesOf(f);
    for (std::size_t j = 0; j < q; ++j) amplitude[j] = moments[j];
  }

  /// Forest \p f's multiplier over the training rows.
  ForestMultiplier multiplierOf(std::size_t f) const {
    const ForestBasis& basis = glue_.basis[f];
    return {glue_.amplitudesOf(f), basis.values.data(), basis.numColumns,
            basis.numColumns};
  }
  double forestMultiplier(std::size_t f, std::size_t i) const {
    return multiplierOf(f).at(i);
  }

  /// The sum over the forests of glue_.multipliers times glue_.fitsByForest at
  /// each of \p numRows rows, into \p out and returned: the one place the
  /// forests are added, in the order combinedFits states.
  const double* combineRows(std::size_t numRows, std::vector<double>& out) {
    out.resize(numRows);
    const std::size_t last = glue_.multipliers.size() - 1;
    for (std::size_t i = 0; i < numRows; ++i) {
      double location =
        glue_.multipliers[last].at(i) * glue_.fitsByForest[last][i];
      for (std::size_t f = last; f-- > 0;)
        location += glue_.multipliers[f].at(i) * glue_.fitsByForest[f][i];
      out[i] = location;
    }
    return out.data();
  }

  /// SYNTHESIZES forest f's basis from a 0/1 indicator: the two-column
  /// (control, treated) pair, which is that indicator's two-level factor basis
  /// and whose amplitudes are exactly (b0, b1). Called from the CONSTRUCTOR
  /// only - basis synthesis is construction-only, so a widening
  /// cannot be silently reset by a later data swap. A null indicator installs
  /// the all-control basis, matching the constructed b0.
  ///
  /// EVERY per-forest array is sized by the chain's own forest count, not by
  /// bcf's two: combinedFits, the reparameterization and the amplitude
  /// conditional all index basis[f] over the forests they are handed, so a
  /// chain carrying more of them than the spec calibrates must still find a
  /// basis at each one. Those extra forests carry a plain amplitude - the dense
  /// all-ones column, whose contraction is the amplitude itself - and the
  /// default prior.
  void synthesizeIndicatorBasis(std::size_t f, const double* z) {
    std::size_t n = data_.numObservations;
    ForestBasis& basis = glue_.basis[f];
    basis.numColumns = 2;
    basis.values.resize(2 * n);
    for (std::size_t i = 0; i < n; ++i) {
      bool treated = z != nullptr && z[i] != 0.0;
      basis.values[2 * i] = treated ? 0.0 : 1.0;
      basis.values[2 * i + 1] = treated ? 1.0 : 0.0;
    }
  }

  /// Sets held forest f's block to its kind's value, which no draw then moves.
  void holdAtKindValue(std::size_t f, ForestKind kind) {
    double* amplitude = glue_.amplitudesOf(f);
    std::size_t width = glue_.numAmplitudes(f);
    switch (kind) {
    case ForestKind::none:
      amplitude[0] = 1.0;
      return;
    case ForestKind::levels:
      if (width != 2)
        throw std::invalid_argument(
          "a held coefficient block must be a forest's with no basis, a "
          "two-level block or one numeric column");
      amplitude[0] = 0.0;
      amplitude[1] = 1.0;
      return;
    case ForestKind::numeric:
      if (width != 1) break;
      amplitude[0] = 1.0;
      return;
    }
    throw std::invalid_argument(
      "a held coefficient block must be a forest's with no basis, a "
      "two-level block or one numeric column");
  }

  /// Gives forest f's amplitude block \p width coordinates: those it keeps
  /// hold their values, one it gains enters at the neutral amplitude 1.0, and
  /// every later block moves whole. A width it already has leaves every
  /// amplitude untouched (bcf's mid-life z swap, which must not disturb a live
  /// glue draw).
  void setAmplitudeWidth(std::size_t f, std::size_t width) {
    std::size_t held = glue_.numAmplitudes(f);
    auto end = glue_.amplitudes.begin() +
               static_cast<std::ptrdiff_t>(glue_.amplitudeOffset[f + 1]);
    if (width > held)
      glue_.amplitudes.insert(end, width - held, 1.0);
    else
      glue_.amplitudes.erase(end - static_cast<std::ptrdiff_t>(held - width),
                             end);
    for (std::size_t g = f + 1; g < glue_.amplitudeOffset.size(); ++g)
      glue_.amplitudeOffset[g] = glue_.amplitudeOffset[g] + width - held;
  }

  const ColumnStore& data_;
  const std::size_t numForests_;
  AmplitudeState glue_;
};

/// Softmax over K location-major raw fits (raw[k*n + i] is category k's value
/// for row i) into out in the same layout, log-sum-exp-safe. Shared by the
/// multinomial train/test blends and the K-forest predict replay so the three
/// numerics are one map, not three copies. Safe in place (out == raw): each
/// row's max and normalizer are formed before any of its K entries are
/// overwritten, and distinct rows touch disjoint storage.
inline void softmaxLocationMajor(const double* raw, std::size_t n,
                                 std::size_t K, double* out) {
  for (std::size_t i = 0; i < n; ++i) {
    double maxFit = raw[i];
    for (std::size_t k = 1; k < K; ++k)
      maxFit = std::max(maxFit, raw[k * n + i]);
    double sumExp = 0.0;
    for (std::size_t k = 0; k < K; ++k)
      sumExp += std::exp(raw[k * n + i] - maxFit);
    for (std::size_t k = 0; k < K; ++k)
      out[k * n + i] = std::exp(raw[k * n + i] - maxFit) / sumExp;
  }
}

/// The multinomial (softmax) combiner: K symmetric category forests coupled
/// through a log-linear likelihood, P(y_i = k) = softmax(f_i)_k, with an
/// INTERLEAVED one-vs-rest Polya-Gamma augmentation and a likelihood-invariant
/// level-centering move. Constant leaf only, as the whole chain is.
///
/// Category k's one-vs-rest conditional is a binomial(n_i, .) logistic with
/// linear predictor eta_ik = f_ik - C_ik, where C_ik = log sum_{j != k}
/// exp(f_ij) is the log-sum-exp margin: omega_ik ~ PG(n_i, eta_ik) and forest k
/// sees working response (y_ik - n_i/2)/omega_ik + C_ik under precision
/// omega_ik (the shipped logistic PG machinery, one binomial per category),
/// each omega_ik drawn by PolyaGammaRows' rule. The augmentation is
/// INTERLEAVED, not joint: omega_ik is a temporary latent valid only for
/// category k's conditional, so it is drawn against the CURRENT margins in
/// drawForestGlue(k) immediately before forest k's tree update, cycling the
/// categories (Held and Holmes 2006; Polson, Scott and Windle 2013 sec 4). A
/// single post-loop all-K draw would be an invalid Jacobi-style update.
///
/// For the same reason every draw is a FRESH one, as at a marked row, never the
/// accept-or-keep step from the last sweep's omega_ik. The step keeps
/// PG(n_i, eta_ik) only from a value that has that distribution given the
/// fits, and the other forests' updates since moved eta_ik without reading
/// omega_ik, so the last value has another one.
///
/// An optional n x K CATEGORY OFFSET makes the latent f_ik + o_ik. Everything
/// above reads it through rawFits: the margins become C_ik = log sum_{j != k}
/// exp(f_ij + o_ij), the working response gains a - o_if so forest f still
/// estimates its own part, and the reported softmax is taken over the offset
/// fits. It is not the response model's offset, which is added to every
/// reported channel AFTER the forests are combined - past the softmax that
/// would be the wrong side of the nonlinearity, and a flat per-observation
/// shift is the softmax's null direction in any case. The level-centering move
/// is unaffected: its shift is derived from the leaf prior alone, and a common
/// shift of all K is that same null direction. The test rows carry their own
/// nTest x K offset, entering the reported test blend where the train offset
/// enters the reported train blend; it is a separate object, since the test
/// rows are other rows.
///
/// A ZERO-TRIAL row (n_i = 0, so every y_ik = 0) has the constant likelihood
/// factor 1: PG(0, .) is the point mass at 0 and kappa = y_ik - n_i/2 = 0. It
/// is therefore exactly an inactive row of the global mask, and is composed
/// into it (effectiveRows_ = mask AND n_i > 0) rather than tested in the sweep
/// loops: its latents are skipped and its precision is zero in every category,
/// while it keeps its leaf occupancy - it counts toward the empty-leaf veto as
/// any member does - and its reported probabilities. A data set with no such
/// row serves the caller's mask, or none, exactly as without this composition.
template <IntegrableLeafModel L, typename ResidT = double>
struct MultinomialForestCombiner : ForestCombiner<L, ResidT> {
  static_assert(!L::hasVectorParams,
                "multinomial is a constant-leaf model");

  MultinomialForestCombiner(const ColumnStore& data, const MultinomialSpec& spec)
      : data_(data), numCategories_(spec.numCategories), counts_(spec.counts),
        trials_(spec.trials), offset_(spec.offset), weights_(spec.weights) {
    std::size_t n = data_.numObservations;
    // the raw slab exists only under an offset; off it every read resolves to
    // the forests' own totalFits and this stays empty
    if (offset_ != nullptr) raw_.resize(n * numCategories_);
    // n x K omega scratch, cold-started at PG(1, 0)'s mean 1/4 (the logistic
    // seed); drawForestGlue overwrites category k's column each sweep before it
    // is read, so the cold value is only a fallback.
    omega_.assign(n * numCategories_, 0.25);
    margins_.resize(n);
    shift_.resize(n);
    above_.resize(n * numCategories_);
    below_.resize(n);
    lastF_ = numCategories_; // the first glue call starts a sweep
    combined_.resize(n * numCategories_);
    forestResponse_.resize(n);
    forestWeights_.resize(n);
    composeEffectiveRows();
  }

  std::size_t numReportedLocations() const override { return numCategories_; }
  /// Each category forest reports its own splits: the per-sample varcount
  /// channel is K forests wide, slot k addressing category k's forest.
  std::size_t numVariableCountForests() const override { return numCategories_; }
  std::size_t variableCountForest(std::size_t j) const override { return j; }
  bool logLikelihoodIsDefined() const override { return false; }

  /// The response IS the count matrix here, so it is replaceable at fixed K,
  /// and at fixed n between whole-data replacements (resizeRows): every
  /// quantity derived from it (the margins, omega, the working
  /// response) is per-sweep scratch the next sweep rebuilds, and the leaf
  /// calibration is the data-independent pi*sqrt(3)/sqrt(2) anchor, so nothing
  /// carries an old count forward. The trees do carry over, fitted to the
  /// previous counts, exactly as a single-forest setResponse leaves them.
  bool supportsCountsMutation() const override { return true; }

  /// Installs a replacement count matrix and its per-observation trials, both
  /// borrowed and both sized to the current n and K (the host validates the
  /// shape; nothing here can grow a buffer). Not a pointer swap alone: the
  /// zero-trial rows are recomposed into the effective mask, an O(n) pass, so a
  /// row the new counts empty leaves the likelihood and one they fill
  /// re-enters it. The next sweep re-reads them: the
  /// trials are the shapes of the Polya-Gamma draws and the counts enter the
  /// working response, and no scratch is invalidated - a sweep's first category
  /// adds every category's exponential anew, and every omega column is written
  /// before it is read.
  /// omega_ is deliberately NOT re-seeded: it holds no count-derived value
  /// between sweeps. A later setState restores trees against WHATEVER counts
  /// the sampler holds then, as a single-forest restore does against the
  /// current y - the counts are data and ride no wire block.
  void setCounts(const int* counts, const double* trials) override {
    counts_ = counts;
    trials_ = trials;
    composeEffectiveRows();
  }

  /// The per-row scratch sized to the new n: omega at creation's 1/4 on every
  /// row, since formForestResponse divides by the omega of a row whose
  /// precision is 0, and the margins, their sums, the blend and the per-forest
  /// handoffs. The mask, the effective mask and the borrowed weights, offset
  /// and test offset go, as they name the old rows; setCounts installs the
  /// new trials before setWeights recomposes against them. raw_ is sized by
  /// setCategoryOffset, and the test slabs on first use.
  void resizeRows() override {
    std::size_t n = data_.numObservations;
    omega_.assign(n * numCategories_, 0.25);
    margins_.resize(n);
    shift_.resize(n);
    above_.resize(n * numCategories_);
    below_.resize(n);
    combined_.resize(n * numCategories_);
    forestResponse_.resize(n);
    forestWeights_.resize(n);
    activeRows_.clear();
    effectiveRows_.clear();
    weights_ = nullptr;
    offset_ = nullptr;
    testOffset_ = nullptr;
  }

  /// Installs a replacement n x K category offset, borrowed and sized to the
  /// current n and K, or clears it at a null pointer. The latent becomes
  /// f_ik + o_ik: the margins C_ik are formed over the OFFSET fits, the working
  /// response subtracts o_if back off (forest f estimates f_if, not the sum),
  /// and the reported softmax is taken over the offset fits, so the offset
  /// shifts the model without ever entering a leaf value. Nothing derived is
  /// cached across the call - the raw slab is rematerialized in full at every
  /// sweep entry and at every reporting point - so a mid-life install or clear
  /// takes effect on the next read with no refresh hook.
  void setCategoryOffset(const double* offset) override {
    // grows once and is kept: a caller clearing and reinstalling an offset
    // should not pay for the allocation twice, and an unused slab costs nK
    // doubles on a sampler that had one
    if (offset != nullptr)
      raw_.resize(data_.numObservations * numCategories_);
    offset_ = offset;
  }
  void reserveCategoryOffset() override {
    raw_.reserve(data_.numObservations * numCategories_);
  }

  /// Installs a replacement nTest x K test offset, borrowed and sized to the
  /// CURRENT test store, or clears it at a null pointer. It shifts the reported
  /// test probabilities to softmax(f_test + o_test) and nothing else: the test
  /// fits enter no likelihood, so this touches no draw and no working response,
  /// and a sampler that carries only this one is bitwise a sampler with none on
  /// every train channel.
  ///
  /// It is NOT the train offset restricted to the test rows: the test rows are
  /// other rows, and no shape coincidence between them makes one the other. The
  /// host must therefore not resize the test store under an installed offset -
  /// the two would silently stop describing the same rows - which is why the
  /// bridge refuses a test-predictor install while one is here.
  void setCategoryTestOffset(const double* offset) override {
    testOffset_ = offset;
  }

  /// Installs the GLOBAL active-row mask, or clears it at a null pointer. An
  /// inactive row leaves the softmax likelihood entirely: its K interleaved
  /// Polya-Gamma draws are SKIPPED in drawForestGlue and its composed precision
  /// is zero in every category's formForestResponse, so it enters no leaf
  /// sufficient statistic, no branch score and no leaf draw of any forest. It
  /// keeps its leaf occupancy and its reported softmax probabilities, as every
  /// other family's inactive rows keep their fits.
  ///
  /// PER-FOREST masking is refused, permanently and on model grounds rather
  /// than for want of an implementation: category f's margin C_if is a
  /// log-sum-exp over the OTHER K-1 forests, so a row absent from category f's
  /// forest is still in every other category's likelihood, and "row i is out of
  /// category f only" restricts no likelihood at all. Only the global mask is
  /// well-posed here, which is why this takes no forest index.
  ///
  /// The mask is length-n and n is fixed between whole-data replacements,
  /// which drop it (resizeRows), so an installed mask cannot go stale. A count
  /// or offset swap leaves it standing: it names rows, not responses.
  /// Clearing it does not re-admit a zero-trial row, which stays out through
  /// the composed effective mask.
  ///
  /// A row the mask switches back in needs no redraw here: omega is per-sweep
  /// scratch, each category's column drawn against the current margins by
  /// drawForestGlue immediately before that forest reads it, so no tree update
  /// ever sees a latent drawn while the row was out.
  void setActiveRows(const double* active) override {
    copyOrClear(activeRows_, active, data_.numObservations);
    composeEffectiveRows();
  }
  void reserveRowsOut() override {
    activeRows_.reserve(data_.numObservations);
    effectiveRows_.reserve(data_.numObservations);
  }

  /// Installs the whole counts, borrowed and sized to the current n, or
  /// clears them at a null pointer: the next sweep draws PG(w_i n_i, .) and
  /// forms kappa w_i (y_if - n_i/2), and a count of 0 is composed into the
  /// effective mask beside the zero-trial rows. omega is per-sweep scratch, so
  /// nothing else is rebuilt.
  void setWeights(const double* weights) override {
    weights_ = weights;
    composeEffectiveRows();
  }

  PolyaGammaRows* polyaGammaRows() override { return &polyaGammaRows_; }

  /// Interleaved PG draw for category f: form the current margin C_if and draw
  /// omega_if ~ PG(n_i, f_if - C_if) against it (PG(w_i n_i, .) under counts
  /// w_i) by PolyaGammaRows' rule for a row owed a fresh draw, storing both so
  /// formForestResponse(f), called immediately after, reads the SAME margin and
  /// precision. margins_ and omega_'s f-th column are the f-specific handoff.
  /// At n_i = 0 the distribution is PG(0, .), the point mass at 0, and the row
  /// is out of the effective mask, so the skip below is its exact draw and
  /// consumes no variate; the 0 itself lives in the composed precision, never
  /// in omega.
  ///
  /// A cancel polled inside the draws throws RefreshCanceled before forest
  /// f's tree update, leaving omega's f-th column part this sweep's draw and
  /// part the last, and margins_ category f's. Neither is state of the chain:
  /// formForestResponse(f), their only reader, is skipped, and the next sweep
  /// writes every column before it reads it. What stands is the tree updates of
  /// the categories before f, each a valid Gibbs step, as a cancel between
  /// sweeps leaves; lastF_ = f routes the next f == 0 call through the full
  /// rebuild.
  void drawForestGlue(std::size_t f, ext_rng* rng,
                      const std::vector<Forest<L, ResidT>>& forests) override {
    formMargins(f, forests);

    std::size_t n = data_.numObservations;
    const double* fFits = rawFits(f, forests);
    double* omega = omega_.data() + f * n;
    const double* active =
      effectiveRows_.empty() ? nullptr : effectiveRows_.data();
    for (std::size_t i = 0; i < n; ++i) {
      // An inactive row's K latents are SKIPPED, not drawn and discarded: the
      // Polya-Gamma sampler is a rejection sampler whose consumption depends on
      // psi, so a discard would desynchronize the stream from the compacted
      // model this channel is meant to reproduce. omega keeps its last drawn
      // (or cold-started) value, which is STALE and strictly positive -
      // formForestResponse divides by it, so the zero goes into the composed
      // precision and never in here.
      if (active != nullptr && active[i] == 0.0) continue;
      double shape = trials_[i];
      if (weights_ != nullptr)
        shape *= weights_[i];
      double draw;
      if (!polyaGammaRows_.drawFresh(
            i,
            shape,
            fFits[i] - margins_[i],
            rng,
            this->refreshPoll_,
            draw
          ))
        throw RefreshCanceled();
      omega[i] = draw;
    }
  }

  /// Category f's PG working response (y_if - n_i/2)/omega_if + C_if under weight
  /// omega_if, formed from the count matrix the combiner owns (the passed chain y
  /// is ignored). Reads the margin and omega drawForestGlue(f) just stored. At
  /// n_i = 1 the one-hot y_if is in {0, 1} and trials * 0.5 is exactly 0.5, so
  /// this is the byte-identical single-trial reduction. Under counts w_i the
  /// numerator is w_i (y_if - n_i/2), in loops of their own.
  ///
  /// INVARIANT: drawForestGlue(f) immediately precedes this call, for the same
  /// f, on the same fits. margins_ and omega_'s f-th column are that call's
  /// handoff, and nothing else writes them, so a caller that reordered the pair
  /// would form category f's response against another category's margin. Both
  /// sweep loops (Chain::run and growForestFromRoot) fire the pair adjacently.
  /// Not asserted: drawForestGlue sets lastF_ = f unconditionally, so a
  /// lastF_ == f check here is tautological.
  ///
  /// Under a category offset the response carries an extra - o_if: the latent
  /// is f_if + o_if, so the forest is asked for the residual part. This is the
  /// one train-side reader that cannot go through the offset fits, since it
  /// SUBTRACTS the offset rather than adding it. The branch is hoisted out of
  /// the loop, so INVARIANT: the offset-free arm carries neither a per-row test
  /// nor an offset term - its arithmetic is the plain PG reduction, with no
  /// residual dependence on offset_. The subtraction also keeps totalFits
  /// offset-free (finalizeTotalFits sums this response's own tree fits), which
  /// is the invariant the offset fits are built on.
  ForestResponse formForestResponse(std::size_t f,
      const std::vector<Forest<L, ResidT>>& forests, const double* /*y*/,
      const double* /*w*/) override {
    (void) forests;
    std::size_t n = data_.numObservations;
    const double* omega = omega_.data() + f * n;
    const double* w = weights_;
    if (w != nullptr && offset_ == nullptr) {
      for (std::size_t i = 0; i < n; ++i) {
        double yif = static_cast<double>(counts_[f * n + i]);
        forestResponse_[i] =
          w[i] * (yif - trials_[i] * 0.5) / omega[i] + margins_[i];
        forestWeights_[i] = omega[i];
      }
    } else if (w != nullptr) {
      const double* o = offset_ + f * n;
      for (std::size_t i = 0; i < n; ++i) {
        double yif = static_cast<double>(counts_[f * n + i]);
        forestResponse_[i] =
          w[i] * (yif - trials_[i] * 0.5) / omega[i] + margins_[i] - o[i];
        forestWeights_[i] = omega[i];
      }
    } else if (offset_ == nullptr) {
      for (std::size_t i = 0; i < n; ++i) {
        double yif = static_cast<double>(counts_[f * n + i]);
        forestResponse_[i] = (yif - trials_[i] * 0.5) / omega[i] + margins_[i];
        forestWeights_[i] = omega[i];
      }
    } else {
      const double* o = offset_ + f * n;
      for (std::size_t i = 0; i < n; ++i) {
        double yif = static_cast<double>(counts_[f * n + i]);
        forestResponse_[i] =
          (yif - trials_[i] * 0.5) / omega[i] + margins_[i] - o[i];
        forestWeights_[i] = omega[i];
      }
    }
    // The mask composes into the PRECISION, in a pass of its own so the
    // unmasked loops above stay the statement they were: a_i = 0 zeroes the
    // row's precision in every category, which is what drops it from every
    // leaf sufficient statistic, branch score and leaf draw of forest f. The
    // response is left at its stale-omega value rather than zeroed - nothing
    // reads a zero-precision row's response, and a NaN there would propagate.
    if (!effectiveRows_.empty())
      for (std::size_t i = 0; i < n; ++i)
        forestWeights_[i] *= effectiveRows_[i];
    return {forestResponse_.data(), forestWeights_.data()};
  }

  /// The K softmax probabilities per observation, location-major (channel k at
  /// combined_[k*n + i]); the reported training output. Log-sum-exp-safe.
  ///
  /// Under an offset the whole raw slab is rebuilt here, not refreshed
  /// per-column. This is a reporting point, and it is reached from three places
  /// per recorded sweep - after the forest loop, inside storeSample (which runs
  /// after the level-centering move has shifted every totalFits) and in
  /// grow-from-root - so a column left at the previous sweep's fit would be
  /// reported as though it were current. The full pass also absorbs any
  /// totalFits written between sweeps, outside the combiner entirely, by a
  /// predictor mutation's tree revalidation.
  const double* combinedFits(const std::vector<Forest<L, ResidT>>& forests) override {
    if (offset_ != nullptr) materializeRawFits(forests);
    return blendSoftmax(data_.numObservations,
        [&](std::size_t k) { return rawFits(k, forests); },
        combined_.data());
  }

  /// A softmax of finite values is finite. An offset is added first, and a
  /// finite total and a finite offset may add to a value that is not.
  bool finiteTotalsGiveFiniteFits() const override {
    return offset_ == nullptr;
  }

  /// The K softmax TEST probabilities per test observation, location-major
  /// (channel k at combinedTest_[k*nTest + i]); the reported test output, the
  /// totalTestFits analog of combinedFits. Log-sum-exp-safe. The level-centering
  /// grand shift c (afterCombine) is added uniformly to every totalFits but NOT
  /// to totalTestFits; softmax is invariant to a common shift, so this recovers
  /// the identified test probabilities without it, which is why afterCombine
  /// leaves totalTestFits alone. combinedTest_ is sized here, not at
  /// construction, because numTestObservations may be set
  /// after the combiner is built (setTestPredictors); off the sweep hot path.
  ///
  /// Under a TEST offset the blend reads the offset test fits instead, through
  /// the same rawTestFits/rawFits split the train side uses. INVARIANT: off a
  /// test offset the pointer the blend gathers IS forest k's own
  /// totalTestFits - rawTest_ is never sized or written, so the reported test
  /// channel is the forests' fits themselves rather than a copy of them.
  /// Rematerializing here rather than at the install is what keeps the two
  /// sides symmetric: totalTestFits is rewritten by every sweep that reports
  /// it, and this is the only point that does.
  const double* combinedTestFits(
      const std::vector<Forest<L, ResidT>>& forests) override {
    std::size_t nTest = data_.numTestObservations;
    combinedTest_.resize(nTest * numCategories_);
    if (testOffset_ != nullptr) {
      rawTest_.resize(nTest * numCategories_);
      materializeRawTestFits(forests);
    }
    return blendSoftmax(nTest,
        [&](std::size_t k) { return rawTestFits(k, forests); },
        combinedTest_.data());
  }

  /// The likelihood-invariant LEVEL-CENTERING move: the softmax is invariant
  /// to a common shift of all f_ik, a flat additive
  /// direction the prior pins only weakly, so it mixes as a slow random walk.
  /// This move is a single DATASET-WIDE shift c added to every f_ik at once,
  /// absorbed UNIFORMLY: c/m_k lands on every occupied leaf of every one of
  /// forest k's m_k trees. A dataset-wide shift is the one flat direction a
  /// piecewise-constant forest can represent EXACTLY (add c to every
  /// observation's fit uniformly): it moves only the grand level and leaves
  /// every identified log-odds f_ij - f_ik untouched. A per-observation shift,
  /// by contrast, is not representable by coarse (shared-leaf) trees - the next
  /// backfit projects it, leaking spurious variance into the identified log-odds
  /// and biasing the softmax probabilities (a Jensen bias, confirmed against the
  /// exact gate) - so it is deliberately NOT used.
  ///
  /// The prior lives on LEAF VALUES, not on the total fits: the per-leaf sd is
  /// s_k = leaf.scale_k / k_k, and leaf.scale ALREADY carries the 1/sqrt(m_k)
  /// (ConstantGaussianLeaf::scale is nodeScale/sqrt(numTrees)), so dividing by
  /// sqrt(m_k) again here would count that factor twice and draw the shift from
  /// a variance m_k too small. With L_k and S_k the count and value sum of
  /// forest k's OCCUPIED leaves over ALL its trees, the exact conditional of
  /// the uniformly absorbed shift is
  ///   prec = sum_k L_k / (m_k^2 s_k^2),  num = sum_k S_k / (m_k s_k^2),
  ///   c = -num/prec + N(0, 1)/sqrt(prec).
  /// Under blocks() of unequal counts a leaf of tree t has sd s_k f_t, f_t the
  /// tree's factor (treeScaleFactor), so its count and value enter L_k and S_k
  /// weighted by 1 / f_t^2.
  /// Empty leaves are skipped: they carry no fit (sampleNodeParametersFromPrior
  /// does draw values for them, inert here). Uniform absorption is also the
  /// better mixing device than loading the whole shift onto one tree, whose
  /// constant-leaf conditional then fights it; at the intercept-only
  /// configuration it reduces to an exact independence sampler drawing the level
  /// from its marginal N(0, tau^2/K).
  ///
  /// The shift enters totalFits (which the next sweep's margins read) and the
  /// leaf tables, keeping the residual roll's total = sum-of-tree-fits invariant
  /// TO ROUNDING (m_k * fl(c/m_k) is not exactly c). Shifting muByTree wholesale
  /// is well defined only because a multinomial chain is ConstantGaussianLeaf-
  /// only (a leaf value IS the fit). totalTestFits is deliberately untouched -
  /// the softmax blend is invariant to the common shift. keepTrees is out of
  /// scope here, so the saved (flattened) tree leaves are not touched.
  void afterCombine(std::vector<Forest<L, ResidT>>& forests, bool /*record*/,
                    std::size_t /*sampleNum*/, ext_rng* rng) override {
    std::size_t n = data_.numObservations;
    double prec = 0.0, num = 0.0;
    for (std::size_t k = 0; k < numCategories_; ++k) {
      Forest<L, ResidT>& forest = forests[k];
      double m = static_cast<double>(forest.numTrees);
      if (!(m > 0.0)) continue;
      double s = forest.leaf.scale / forest.k;
      double invV = s > 0.0 ? 1.0 / (s * s) : 0.0;
      double leafCount = 0.0, leafSum = 0.0;
      const bool factored = !forest.blockScaleFactor.empty();
      // the bottom lists are left in each tree's scratch for the apply pass
      for (std::size_t t = 0; t < numTreesOf(forest); ++t) {
        Tree& tree = forest.trees[t];
        const std::vector<double>& mu = forest.muByTree[t];
        tree.bottomScratch.clear();
        tree.fillBottom(0, tree.bottomScratch);
        if (factored) {
          const double factor = treeScaleFactor(forest, t);
          const double weight = 1.0 / (factor * factor);
          for (int32_t nodeIndex : tree.bottomScratch) {
            if (tree.at(nodeIndex).numObservations == 0) continue;
            leafCount += weight;
            leafSum += weight * mu[static_cast<std::size_t>(nodeIndex)];
          }
          continue;
        }
        for (int32_t nodeIndex : tree.bottomScratch) {
          if (tree.at(nodeIndex).numObservations == 0) continue;
          leafCount += 1.0;
          leafSum += mu[static_cast<std::size_t>(nodeIndex)];
        }
      }
      prec += leafCount * invV / (m * m);
      num += leafSum * invV / m;
    }
    if (!(prec > 0.0)) return;
    double c = -num / prec +
               ext_rng_simulateStandardNormal(rng) / std::sqrt(prec);

    for (std::size_t k = 0; k < numCategories_; ++k) {
      Forest<L, ResidT>& forest = forests[k];
      for (std::size_t i = 0; i < n; ++i) forest.totalFits[i] += c;
      if (forest.numTrees == 0) continue;
      double perTree = c / static_cast<double>(forest.numTrees);
      for (std::size_t t = 0; t < numTreesOf(forest); ++t) {
        Tree& tree = forest.trees[t];
        std::vector<double>& mu = forest.muByTree[t];
        for (int32_t nodeIndex : tree.bottomScratch) {
          if (tree.at(nodeIndex).numObservations == 0) continue;
          mu[static_cast<std::size_t>(nodeIndex)] += perTree;
        }
      }
    }
  }

private:
  /// Rebuilds effectiveRows_ from the caller's mask, the current trials and
  /// the counts: a copy of activeRows_, with 0 written at every zero-trial row
  /// and every row of count 0 (the mask materialized as ones first when none
  /// is installed). Without such a row it is exactly the caller's mask, empty
  /// when that is, so the sweep loops take the same path they did before the
  /// composition existed.
  void composeEffectiveRows() {
    std::size_t n = data_.numObservations;
    effectiveRows_ = activeRows_;
    auto out = [&](std::size_t i) {
      return trials_[i] == 0.0 || (weights_ != nullptr && weights_[i] == 0.0);
    };
    std::size_t i = 0;
    while (i < n && !out(i)) ++i;
    if (i == n) return;
    if (effectiveRows_.empty()) effectiveRows_.assign(n, 1.0);
    for (; i < n; ++i)
      if (out(i)) effectiveRows_[i] = 0.0;
  }

  /// The single definition of "the per-observation fit the softmax sees" for
  /// category k: forest k's own totalFits off an offset, and the offset column
  /// f_k + o_k under one. Every train-side reader goes through it - the
  /// margins' sums, the drawn category's own fits and the reported blend - so
  /// there is one place where the offset enters the latent. INVARIANT: off an
  /// offset this returns forest k's own totalFits buffer, so no train-side
  /// reader sees a copy and raw_ stays empty; the offset costs an offset-free
  /// run neither an allocation nor an addition.
  const double* rawFits(std::size_t k,
                        const std::vector<Forest<L, ResidT>>& forests) const {
    if (offset_ == nullptr) return forests[k].totalFits.data();
    return raw_.data() + k * data_.numObservations;
  }

  /// Rewrites category k's offset fits from the forest's current totalFits.
  /// Never called off an offset.
  void refreshRawColumn(std::size_t k,
                        const std::vector<Forest<L, ResidT>>& forests) {
    std::size_t n = data_.numObservations;
    const double* fits = forests[k].totalFits.data();
    const double* o = offset_ + k * n;
    double* out = raw_.data() + k * n;
    for (std::size_t i = 0; i < n; ++i) out[i] = fits[i] + o[i];
  }

  /// Rewrites all K columns. The two callers (a fresh sweep entry and the
  /// reported blend) are what make the in-sweep per-column refresh safe.
  void materializeRawFits(const std::vector<Forest<L, ResidT>>& forests) {
    for (std::size_t k = 0; k < numCategories_; ++k)
      refreshRawColumn(k, forests);
  }

  /// rawFits' test twin: forest k's own totalTestFits off a test offset, and
  /// the offset column f_test_k + o_test_k under one. The single definition of
  /// "the test fit the reported softmax sees", on rawFits' invariant: off a
  /// test offset it returns the forest's own buffer, never a copy of it.
  const double* rawTestFits(
      std::size_t k, const std::vector<Forest<L, ResidT>>& forests) const {
    if (testOffset_ == nullptr) return forests[k].totalTestFits.data();
    return rawTest_.data() + k * data_.numTestObservations;
  }

  /// Rewrites all K test columns from the forests' current totalTestFits. The
  /// one caller is the reported test blend, so nothing here is ever stale;
  /// never called off a test offset.
  void materializeRawTestFits(const std::vector<Forest<L, ResidT>>& forests) {
    std::size_t nTest = data_.numTestObservations;
    for (std::size_t k = 0; k < numCategories_; ++k) {
      const double* fits = forests[k].totalTestFits.data();
      const double* o = testOffset_ + k * nTest;
      double* out = rawTest_.data() + k * nTest;
      for (std::size_t i = 0; i < nTest; ++i) out[i] = fits[i] + o[i];
    }
  }

  /// The live tree count the level-centering passes may touch: numTrees clamped
  /// to the tree and leaf-table lengths, so a partially built forest (a
  /// component-test fixture, a forest mid-resize) walks only what exists.
  static std::size_t numTreesOf(const Forest<L, ResidT>& forest) {
    std::size_t count = forest.numTrees;
    if (count > forest.trees.size()) count = forest.trees.size();
    if (count > forest.muByTree.size()) count = forest.muByTree.size();
    return count;
  }

  /// The shared train/test blend: gather the K forests' per-observation fits
  /// (forest k's supplied by fitsOf(k)) into out in location-major order
  /// (channel k at out[k*count + i]), then softmax in place. combinedFits and
  /// combinedTestFits are this same map; only the source vector (totalFits vs
  /// totalTestFits) and length (n vs nTest) differ. The gather is a plain copy
  /// in the same k-outer, i-inner order the two direct loops used, and the
  /// in-place softmax is unchanged, so both callers stay byte-identical.
  template <typename FitsOf>
  const double* blendSoftmax(std::size_t count, FitsOf fitsOf, double* out) {
    for (std::size_t k = 0; k < numCategories_; ++k) {
      const double* fits = fitsOf(k);
      for (std::size_t i = 0; i < count; ++i)
        out[k * count + i] = fits[i];
    }
    softmaxLocationMajor(out, count, numCategories_, out);
    return out;
  }

  /// Writes category \p f's margin at every row, log sum_{j != f} exp(f_ij),
  /// from the fits as they stand: the new ones below f, the last sweep's above.
  ///
  /// The sums are of exp(f_ij - shift_i), shift_i the row's largest fit when
  /// the sweep began, so a margin costs one log and a sweep about two
  /// exponentials a fit. The sum above f is formed for every f as a sweep
  /// starts, and the sum below grows by a category at a time.
  ///
  /// A row whose others all lie far below the shift, or have risen far above
  /// it since, has a sum with no digits left, and its margin is formed from
  /// the fits instead. With two categories the margin is the other's fit.
  void
  formMargins(std::size_t f, const std::vector<Forest<L, ResidT>>& forests) {
    const std::size_t n = data_.numObservations;
    const std::size_t K = numCategories_;
    // the sampler's sweeps go through f in order from 0; any other entry
    // starts over too
    const bool starts = f == 0 || f != lastF_ + 1;
    lastF_ = f;
    // The offset fits are rebuilt whole as a sweep starts, since trees may have
    // been changed between sweeps. Within one, only the forest just updated has
    // moved.
    if (offset_ != nullptr) {
      if (starts)
        materializeRawFits(forests);
      else
        refreshRawColumn(f - 1, forests);
    }
    if (K == 2) {
      std::copy_n(rawFits(1 - f, forests), n, margins_.data());
      return;
    }

    if (starts) {
      std::copy_n(rawFits(0, forests), n, shift_.data());
      for (std::size_t g = 1; g < K; ++g) {
        const double* fits = rawFits(g, forests);
        for (std::size_t i = 0; i < n; ++i)
          shift_[i] = std::max(shift_[i], fits[i]);
      }
      std::fill_n(above_.data() + (K - 1) * n, n, 0.0);
      for (std::size_t g = K - 1; g > f; --g) {
        std::copy_n(above_.data() + g * n, n, above_.data() + (g - 1) * n);
        addExponentials(rawFits(g, forests), above_.data() + (g - 1) * n);
      }
      std::fill(below_.begin(), below_.end(), 0.0);
      for (std::size_t g = 0; g < f; ++g)
        addExponentials(rawFits(g, forests), below_.data());
    } else {
      addExponentials(rawFits(f - 1, forests), below_.data());
    }

    const double* above = above_.data() + f * n;
    for (std::size_t i = 0; i < n; ++i) {
      const double sum = below_[i] + above[i];
      margins_[i] = sum > 0x1p-960 && sum < HUGE_VAL
                      ? shift_[i] + std::log(sum)
                      : marginOfRow(i, f, forests);
    }
  }

  /// Adds exp(\p fits - shift_) to \p sums, row by row.
  void addExponentials(const double* fits, double* sums) const {
    const std::size_t n = data_.numObservations;
    for (std::size_t i = 0; i < n; ++i)
      sums[i] += std::exp(fits[i] - shift_[i]);
  }

  /// Row \p i's margin for category \p f, one pair of fits at a time.
  double marginOfRow(
    std::size_t i,
    std::size_t f,
    const std::vector<Forest<L, ResidT>>& forests
  ) const {
    double margin = -HUGE_VAL;
    for (std::size_t j = 0; j < numCategories_; ++j)
      if (j != f)
        margin = logSumExp2(margin, rawFits(j, forests)[i]);
    return margin;
  }

  /// Stable two-term log-sum-exp. An empty one is passed as -HUGE_VAL, and
  /// the other term is then returned as it is.
  static double logSumExp2(double a, double b) {
    if (a == -HUGE_VAL) return b;
    if (b == -HUGE_VAL) return a;
    double hi = a > b ? a : b;
    double lo = a > b ? b : a;
    return hi + std::log1p(std::exp(lo - hi));
  }

  const ColumnStore& data_;
  std::size_t numCategories_;
  const int* counts_;    // borrowed n x K count matrix, category-major (k*n + i)
  const double* trials_;  // borrowed per-observation trial count n_i (>= 0)
  const double* offset_; // borrowed n x K category offset, same layout; or null
  const double* weights_;  // borrowed whole counts w_i, or null for one each
  const double* testOffset_ = nullptr;  // borrowed nTest x K test one, or null
  std::vector<double> raw_;  // n x K fits + offset; empty and unread off one
  std::vector<double> rawTest_;  // nTest x K test fits + test offset; likewise
  PolyaGammaRows polyaGammaRows_;
  std::vector<double> omega_;          // n x K, category-major (column k at k*n)
  std::vector<double> margins_;        // n; the current forest's C_if handoff
  std::vector<double> shift_; // n; each row's largest fit as the sweep began
  // sums of exp(fit - shift_): over j > f, old fits, n x K; over j < f, new
  // fits, n
  std::vector<double> above_, below_;
  std::size_t lastF_;                  // prior glue category; detects a fresh sweep
  std::vector<double> combined_;       // n x K softmax probabilities
  std::vector<double> combinedTest_;   // nTest x K softmax test probabilities
  std::vector<double> forestResponse_, forestWeights_;  // n each
  std::vector<double> activeRows_;     // the global 0/1 mask; empty when none
  // activeRows_ with the zero-trial rows zeroed; empty when both are absent.
  // The only mask the sweep reads.
  std::vector<double> effectiveRows_;
};

}  // namespace bartcore

#endif  // BARTCORE_COMBINER_HPP
