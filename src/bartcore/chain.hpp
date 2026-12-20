#ifndef BARTCORE_CHAIN_HPP
#define BARTCORE_CHAIN_HPP

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <external/random.h>
#include <misc/linearAlgebra.h>
#include <misc/thread.h>

#include "combiner.hpp"
#include "data.hpp"
#include "grow.hpp"
#include "model.hpp"
#include "moves.hpp"
#include "scan.hpp"
#include "sweep_check.hpp"
#include "tree.hpp"

namespace bartcore {

/// Test-only channel for a test-fit routing decision: the row count the last
/// routing saw and the workers it resolved, written on whichever thread ran
/// the chain and read by a test after the run joins. Relaxed atomics because
/// concurrent chains all write it - nothing here orders anything, and none of
/// it can change an answer. With more than one chain the last writer wins, so
/// a test that reads it fixes numChains at 1.
struct TestFitPartitionChannel {
  std::atomic<std::size_t> numRows{0};
  std::atomic<std::size_t> numWorkers{0};
};
inline TestFitPartitionChannel testFitPartition;

#ifdef BARTCORE_TEST_INSTALL_FAULT
/// Test scaffolding, compiled only where BARTCORE_TEST_INSTALL_FAULT is
/// defined, which tests/cpp's Makefile does and the package build never does:
/// a warm start's install of one forest of one chain (Chain::installForest)
/// reports a failed rebuild at the armed count, after that forest is written,
/// so that a test can reach the warm start's restore of a half-written chain,
/// which no donor that passes the warm start's checks reaches. A countdown of
/// 0 never fires; set only between runs.
struct TestInstallFault {
  std::atomic<long> countdown{0};

  /// Whether this install is the armed one, which disarms it.
  bool fires() {
    return countdown.load(std::memory_order_relaxed) > 0 &&
           countdown.fetch_sub(1, std::memory_order_relaxed) == 1;
  }
};
inline TestInstallFault testInstallFault;
#endif

struct SamplerOptions {
  size_t numTrees = 200;
  size_t numChains = 1;
  // worker threads for running chains concurrently; only min(numThreads,
  // numChains) are used, and every chain needs its own non-R rng when > 1
  size_t numThreads = 1;
  // every numThin-th iteration is kept; numBurnIn and numSamples count at
  // the kept rate
  size_t numThin = 1;
  double k = 2.0;
  double nodeScale = 0.5;  // 3.0 for binary responses
  // the leaf prior's named sd, in RESPONSE units: the forest total's prior
  // sd, or the scale of the prior on it. Finite, the single-forest
  // constructor states it as k against the data's scale
  // (Chain::translateNamedSd) and starts a drawn k there, over .k and the
  // hyperprior's scale; NaN, the prior is written with k and both stand. The
  // two-forest (BCF) and multinomial constructors build from their own
  // calibration maps and never read it, so the bridge refuses a named value
  // there rather than dropping it.
  double namedSd = std::numeric_limits<double>::quiet_NaN();
  double base = 0.95, power = 2.0;
  double birthOrDeathProbability = 0.6;
  double swapProbability = 0.0;
  double changeProbability = 0.4;
  double perturbProbability = 0.0;
  // the perturb window half-width in grid positions, at most the cut cap
  int32_t perturbWidth = ::bartcore::perturbWidth;
  double ruleGibbsProbability = 0.0;
  double birthProbability = 0.5;
  // an exact Gibbs step on each forest's LEVEL fiber, taken once per sweep
  // ahead of the tree loop: c_t added to every occupied leaf of tree t with
  // sum_t c_t = 0 leaves the fitted function unchanged, so the conditional of
  // the shift is the leaf prior restricted to that subspace and is closed
  // form. Three modes: on, off, and automatic, which takes the step for a
  // forest exactly where that forest's structural mixture is frozen. This is
  // the mode every mean forest is built with (Forest::levelGibbs), which
  // Sampler::setMoveSettings may then replace forest by forest. The decision
  // is PER SWEEP and PER FOREST, since a forest's mixture and mode can move
  // between sweeps. Guarded before any generator call, so a mixture that
  // proposes structure leaves the default draw sequence byte-for-byte
  // unchanged. Constant-leaf forests only: a vector or function leaf keeps no
  // leaf table for the shift to write, and the variance forest's fiber is
  // multiplicative rather than additive, so both ignore it.
  LevelGibbsMode levelGibbs = LevelGibbsMode::automatic;
  // whether a binary fit takes its step along the scale orbit, multiplying
  // the occupied leaves by one factor and dividing k by it. Two steps, one
  // per link, never both on one chain. Probit's, taken once per sweep after
  // the level step, scales the active latents too and draws the factor by a
  // slice step from its exact conditional (Chain::forestRescaleApplies).
  // Logistic's collapsed move, taken with probability
  // collapsedRescaleProbability on a sweep ahead of the sweep's augmentation
  // draw, draws the factor from its conditional with the latents integrated
  // out, and the augmentation draw then draws the latents at the scaled fit
  // (Chain::collapsedRescaleApplies). Each is taken only on one plain
  // constant-leaf forest, or the forests of a combining chain that share one
  // total, with a drawn k (logistic's also under a finite prior scale), and
  // is guarded before any generator call, so every other fit, and every fit
  // with this off, draws byte-for-byte as with the step absent. Either value
  // keeps the posterior; Sampler::setRescaleTrees changes it between runs.
  bool rescaleTrees = true;
  // Once a chain has been changed between sweeps (a row marked after its
  // first sweep by anything but the sweep's own moves), every Polya-Gamma
  // latent of the rows in its fit is drawn fresh at every sweep from then on,
  // never by the accept-or-keep step. The step is exact only where the
  // choice between it and a fresh draw does not depend on the row's latent
  // given the state the sweep starts from; a larger sampler whose own update
  // reads the latents and so decides which rows it changes breaks that, and
  // the marks of a change cannot tell. Off, only the rows a change marked are
  // drawn fresh. A chain nothing changes between sweeps draws as with it off.
  bool freshLatentsAfterChange = true;
  std::uint32_t maxNumCuts = 100;
  // borrowed per-column override of maxNumCuts; copied during construction
  const std::uint32_t* maxNumCutsPerVariable = nullptr;
  bool useQuantiles = false;

  // The four engine limits a caller may move (dbartsControl's settings of the
  // same names). Only the first changes the proposal distribution: moving it
  // moves the draws, and the other three are time or memory against
  // byte-identical results.
  //
  // Present-category count above which grow-from-root's exact partition
  // enumeration gives way to the sorted prefixes; rides the scan scratch from
  // here. See categoricalExhaustiveCap in scan.hpp for what it protects.
  std::size_t categoricalExhaustiveCap = bartcore::categoricalExhaustiveCap;
  // Test rows below which a chain routes its test matrix on its own thread
  // rather than borrowing its share of the thread budget. The two paths are
  // byte-identical - routing draws no rng and each row writes its own slot -
  // so this buys time only. The default sits past the crossover: threading
  // already wins at the cutoff, so test sets somewhat below it run serial
  // where the pool would be faster.
  std::size_t testFitParallelCutoff = 65536;
  // Traversals below which an out-of-sample replay runs inline on the
  // caller's thread; 0 takes Sampler::predictParallelCutoff, the calibrated
  // default. Bitwise identical at any worker count, so this buys time only.
  std::size_t predictParallelCutoff = 0;
  // Nonzero fraction at or below which a CSC-built column takes rank-bitmap
  // storage instead of densified codes; the memory-against-time trade is
  // priced at sparseDensityThreshold in data.hpp. No PROPOSAL depends on it -
  // both layouts draw the same splits - but the fits are not bitwise across
  // it: the two root partitions leave a leaf's members in different orders and
  // the leaf sufficient statistic reassociates. Read at BUILD, so it fixes
  // each column's layout for the store's life.
  double sparseDensityThreshold = bartcore::sparseDensityThreshold;

  // Every predictor value the store ingests, in one borrowed view: the dense
  // block and/or the CSC (dgCMatrix-layout) triple, the per-column source map
  // that mixes them, and the typing channel (column types, declared level
  // counts, CSC reference codes). Unmapped, the x creation argument supplies
  // the dense block and the build retains nothing; mapped, the view's own
  // block is copied into the store and its CSC slices stay borrowed for the
  // store's lifetime. Consumed during construction, which clears it. See
  // PredictorSource (data.hpp).
  PredictorSource predictors;

  // per predictor, nonzero where the column can hold a missing value whatever
  // the creation data hold: the flags of the sampler this one re-creates (a
  // copy, a reload), whose column may have been filled since its first
  // missing value. ORed into the flags the build reads from the data, before
  // any chain exists, so the state that follows installs its directions and
  // the two samplers draw alike. Null leaves the data's own flags. Borrowed;
  // consumed during construction. A sampler over a pre-built store takes its
  // flags as the store arrives.
  const std::uint8_t* missingSeen = nullptr;

  // the cut grids and weights a host supplies for the numeric columns, as a
  // sampler re-created from its host's record takes them; an absent column
  // derives its grid (SuppliedCutGrid). Borrowed; consumed by the creation
  // build. A sampler over a pre-built store takes the store's grid.
  SuppliedCutGrid suppliedCutGrid;

  // linear leaves: the ordinal predictor columns entering every leaf's
  // regression (borrowed; consumed during construction). Empty designates
  // the constant leaf; the factory validates count, range, and type.
  const std::size_t* leafCovariateColumns = nullptr;
  std::size_t numLeafCovariates = 0;

  // monotone (mBART) constraints: a borrowed per-predictor direction in
  // {-1, 0, +1} (length numPredictors), consumed at construction. A nonzero
  // entry selects the constrained constant-leaf instantiation at the factory;
  // null - or all zero - keeps the unchanged constant-leaf path. Requires
  // the constant leaf; refused under a linear or gp node prior.
  const std::int8_t* monotoneDirections = nullptr;
  // the monotone prior (MonotonePrior): 0 "leaf", the constrained leaf prior
  // normalized per tree; 1 "joint", tree and leaves conditioned together.
  // Read only by the constrained instantiation.
  std::uint8_t monotonePrior = 0;

  // GP (function-valued) leaves share the leafCovariateColumns designation;
  // gpLeaves selects them over the linear leaf at the factory (the leaf
  // model type consumes the designation either way). gpLengthscales, when
  // non-null, fixes the kernel lengthscales per designated column on the
  // standardized scale (borrowed; consumed during construction); null
  // selects the median pairwise-distance heuristic. Leaves larger than
  // gpMaxLeafSize score and draw as constant leaves, confining the
  // O(n_leaf^3) kernel math below the cap.
  bool gpLeaves = false;
  const double* gpLengthscales = nullptr;
  std::size_t gpMaxLeafSize = 256;

  // the single forest's leaf standardization a host supplies, as a sampler
  // re-created from its host's record takes it (SuppliedStandardization),
  // one value per designated column; absent derives it. Borrowed; consumed
  // at construction. A sampler over a pre-built store derives its own.
  SuppliedStandardization suppliedStandardization;

  // the 0/1 active-row mask the host installs once the sampler is built, one
  // value per observation, null for none: the rows the response's scale or
  // center and a linear or gp leaf's standardization are derived over, beside
  // the weights. The response is made under it; the coupling and the
  // sampler's own record take it from that install, which must follow.
  // Borrowed; consumed at construction.
  const double* activeRows = nullptr;

  // set by a host that groups the observations into units, a discrete-time
  // hazard fit's subjects with one row per period at risk, where fewer than
  // two of its units are in the likelihood: a linear or gp leaf's
  // standardization is then derived over every row, however many rows the
  // units in hold, as where fewer than two rows are in. Consumed at
  // construction.
  bool tooFewUnitsIn = false;

  // AFT survival: per-observation status (1 = uncensored event, 0 = right-
  // censored) required when family is aft, ignored otherwise. Borrowed; the
  // response copies it during construction (see AFTResponse). The y creation
  // argument then holds the log survival/censoring times.
  const double* survivalStatus = nullptr;

  // a binomial response (logistic only): per-observation trials, whole and
  // borrowed for the sampler's lifetime, the y creation argument then holding
  // the successes in them; null for a binary response. Every other family
  // refuses it at the build.
  const double* trials = nullptr;

  // split-variable selection: fixed weights (borrowed; normalized over
  // available variables at each node) or DART; both null/false = uniform
  const double* splitProbabilities = nullptr;
  bool useDart = false;
  DartPrior dart;

  // per-forest interaction constraint: interactionMaxOrder caps the
  // DISTINCT split variables on any root-to-leaf path (0 = uncapped);
  // interactionForbiddenPairs lists
  // forbidden co-occurrence pairs as 2 * interactionNumForbiddenPairs column
  // indices (borrowed, consumed at construction). Both defaults leave every
  // path unconstrained - the availability path is byte-for-byte unchanged.
  // Applies per forest: a multi-forest sampler's forests each install and
  // enforce their own cap independently.
  std::size_t interactionMaxOrder = 0;
  const std::size_t* interactionForbiddenPairs = nullptr;
  std::size_t interactionNumForbiddenPairs = 0;

  // per-forest block-additive constraint: confine each WHOLE tree to one
  // declared group of predictors so the
  // ensemble is exactly f = sum_G f_G. blockOfColumn (length numPredictors,
  // borrowed) gives each column's 0-based group (negative = in no block, only for a
  // restricted forest); blockTreeCounts (length numBlocks, borrowed) is the
  // deterministic contiguous per-group tree capacity, summing to numTrees. numBlocks
  // 0 (default) leaves every tree unrestricted - byte-for-byte unchanged. Consumed
  // at construction.
  std::size_t numBlocks = 0;
  const std::int32_t* blockOfColumn = nullptr;
  const std::size_t* blockTreeCounts = nullptr;

  // optional split-variable restriction for the single mean forest (borrowed
  // 0-based column indices, consumed at construction): the columns it may
  // split on. Null or count 0 leaves every column available - byte-for-byte
  // unchanged. DART's Dirichlet is laid over the listed columns alone, and a
  // block row is intersected with them. A multi-forest sampler reads each
  // forest's own list off its spec and never this one.
  const std::size_t* forestColumns = nullptr;
  std::size_t numForestColumns = 0;

  // heteroscedastic variance forest (HBART): numVarianceTrees > 0 adds a
  // SECOND forest modeling s^2(x) as a product of
  // scaled-inverse-chi-squared leaves, coupled to the mean forest through the
  // precision (weight) channel w_i^mean = user_w_i / s^2(x_i). 0 (default) is
  // homoscedastic - byte-for-byte unchanged, no variance forest built. Gaussian
  // family + plain constant leaf only; the factory refuses the combination
  // otherwise. varianceBase/variancePower are the variance trees' CGM prior.
  std::size_t numVarianceTrees = 0;
  double varianceBase = 0.95, variancePower = 2.0;
  // optional split-variable restriction for the variance forest (borrowed
  // 0-based column indices, consumed at construction): the columns s^2(x) may
  // split on. Null or count 0 leaves every column available (all mean
  // predictors), the `variance = ~ x1 + x2` selector's default.
  const std::size_t* varianceForestColumns = nullptr;
  std::size_t numVarianceForestColumns = 0;

  // k is fixed at .k unless updateK, in which case .k is the starting value
  bool updateK = false;
  ChiKHyperprior kHyperprior;

  // gaussian responses only: sigma holds at the constructor's sigmaEstimate
  // and is never drawn (the R-level fixed() residual prior); binary families
  // are always sigma-fixed
  bool sigmaIsFixed = false;

  // how the gaussian family and its Student-t and heteroscedastic variants
  // read the weights (WeightsReading): precision, the default, or frequency,
  // which also reads the leaf covariates' standardization, a numeric forest
  // basis's default scale and the multi-forest anchor off the rows written out
  // w times. Fixed at creation.
  WeightsReading weightsReading = WeightsReading::precision;

  // continuous (gaussian family) responses only: a finite residualDf selects
  // Student-t errors via the scale-mixture augmentation (TResponse) - a
  // positive value fixes nu, <= 0 estimates it on the grid; NaN (default)
  // and +Inf keep Gaussian errors. Non-gaussian
  // families ignore it (the bridge refuses the combination host-side).
  double residualDf = std::numeric_limits<double>::quiet_NaN();

  // ordinal (cumulative-probit) responses only: the number of ordered
  // category levels K, selecting OrdinalResponse with a K-1 cutpoint
  // vector. 0 (default) is a non-ordinal response; the bridge sets it
  // from the ordered-factor level count and refuses K < 2.
  std::size_t numCategories = 0;

  // negative-binomial counts (nbinom family) only: the shape spec, the
  // residualDf sign convention - a positive value fixes r there (an
  // integer), a non-positive value estimates r on the capped grid. Only the
  // nbinom construction reads it;
  // NaN (default) is ignored by every other family.
  double shape = std::numeric_limits<double>::quiet_NaN();

  // when set, every kept sample's trees are flattened into a circular buffer
  // of numSamplesToStore slots (at least 1) per chain, for prediction and
  // reporting after the run
  bool keepTrees = false;
  size_t numSamplesToStore = 0;

  // progress reporting during runs: one "iteration: k (of N)" line every
  // printEvery kept iterations
  bool verbose = false;
  size_t printEvery = 100;

  // opt-in fp32 running residual: stores Forest::treeY in fp32 with
  // fp64-accumulated reductions,
  // halving the dominant suffstat gather's memory traffic at large n. The
  // factory mints the fp32 instantiation ONLY for the gaussian constant-leaf
  // path; the default (false) instantiation is byte-for-byte the fp64 engine.
  bool fp32Residual = false;
};

/// The prior sd of the one forest's fit in a single-forest chain at its
/// defaults, on the range-scaled response: its node scale over its k, a
/// quarter of the range the response is scaled by. A held forest with no
/// basis of a combining chain takes it as its default under a drawn sigma
/// (dec-B290), and it is what the one forest gets on a response with no
/// spread.
inline double singleForestDefaultSize() {
  const SamplerOptions defaults;
  return defaults.nodeScale / defaults.k;
}

/// A binomial response's per-row counts: \p trials times \p weights, the
/// trials alone where \p weights is null. The read-offs read a row at that
/// count, a row of n trials standing for n binary rows of its weight.
inline void composeTrialCounts(const double* trials, const double* weights,
                               std::size_t n, std::vector<double>& out) {
  out.resize(n);
  for (std::size_t i = 0; i < n; ++i)
    out[i] = weights != nullptr ? trials[i] * weights[i] : trials[i];
}

/// Receives chains' formatted progress lines during a run. Worker-thread runs
/// hand lines to a queue the main thread flushes (workers must never call into
/// R); inline runs print directly.
struct ProgressSink {
  virtual ~ProgressSink() = default;
  virtual void report(const char* line) = 0;
};

/// A between-run prior replacement: every field is applied unconditionally
/// except that DART samplers keep their Dirichlet split machinery (a
/// dbartsModel cannot express DART) and the fixed-sigma binary families
/// ignore the variance prior. The tree-move probabilities and the perturb
/// width install on a variance forest as well as on the mean forest; base and
/// power are the mean forest's alone. Installing a model before any run
/// matches creating with it.
struct ModelParameters {
  double base = 0.95, power = 2.0;
  double birthOrDeathProbability = 0.6;
  double swapProbability = 0.0;
  double changeProbability = 0.4;
  double perturbProbability = 0.0;
  // the perturb window half-width in grid positions, at most the cut cap
  int32_t perturbWidth = ::bartcore::perturbWidth;
  double ruleGibbsProbability = 0.0;
  double birthProbability = 0.5;
  double nodeScale = 0.5;
  // the named sd, matching SamplerOptions: finite, it is stated as k against
  // the data's scale under the transform in force when the model installs,
  // over .k or the hyperprior's scale; a drawn k is never moved by it
  double namedSd = std::numeric_limits<double>::quiet_NaN();
  // k is fixed at .k unless updateK, matching SamplerOptions
  double k = 2.0;
  bool updateK = false;
  ChiKHyperprior kHyperprior;
  // variance prior, anchored to the original-scale sigma estimate exactly
  // as construction is; rawScale is qchisq(1 - quantile, df) / df. With
  // sigmaIsFixed, sigmaEstimate is instead the fixed original-scale sd and
  // sigma is set to it and never drawn again
  bool sigmaIsFixed = false;
  double sigmaEstimate = 1.0;
  double sigmaDf = 3.0;
  double sigmaRawScale = 1.0;
  const double* splitProbabilities = nullptr;  // borrowed; copied on install
};

/// The fitting function's leaf prior on a chain of several forests, the one
/// the forests with no basis that state no sd share: k held at .k or drawn
/// under the chi prior, and a named sd, finite, stated as k against the
/// single-forest chain's prior scale, over .k or the chi prior's scale.
struct FittingLeafPrior {
  double k = 2.0;
  bool updateK = false;
  ChiKHyperprior kHyperprior;
  double namedSd = std::numeric_limits<double>::quiet_NaN();
};

/// One forest's leaf-prior calibration on ONE chain, in RESPONSE units (the
/// family's latent units where the response is not rescaled). priorScale is
/// the value k is relative to - the forest total's prior sd at k = 1 - and
/// is the data's: the family and the response transform fix it, and no
/// spelling of the prior moves it. priorSd is priorScale / k and moves every
/// sweep under kHasHyperprior while priorScale does not. What priorSd bounds
/// is leaf-model specific, exact only for the constant leaf.
///
/// The entries from amplitudePriorVariance on are the CALIBRATION MAP's, NaN
/// on any forest with no map entry - every single-forest and every
/// multinomial one - so a caller reads "not map-derived" rather than a
/// plausible 1.0.
struct ForestCalibration {
  double priorScale = 0.0;
  double priorSd = 0.0;
  double priorMean = 0.0;
  double k = 0.0;
  double responseScale = 0.0;
  double responseShift = 0.0;
  /// THIS forest's own k prior, not the sampler-wide option: a combiner pins
  /// its forests' k and the two disagree on BCF and multinomial.
  bool kHasHyperprior = false;
  /// The scale of the chi prior a drawn k runs under, infinite where it is
  /// improper; NaN where k is fixed.
  double kPriorScale = std::numeric_limits<double>::quiet_NaN();
  /// The sd the forest states, response units; NaN where it states none.
  /// Off the map it is the named sd of a prior not written with k, and a
  /// fixed k is then priorScale / namedSd and kPriorScale likewise, to the
  /// bit. On a map forest it is the stated sd as written.
  double namedSd = std::numeric_limits<double>::quiet_NaN();
  /// What the forest multiplies and whether its coefficient is held, as the
  /// chain was told at construction; none and false off the map.
  ForestKind kind = ForestKind::none;
  bool amplitudeHeld = false;
  /// The amplitude prior, the two spellings EXCLUSIVE (ForestAmplitudePrior's
  /// own pair) and never the mixture's LIVE variance auxiliary, which is state:
  /// the scale on any forest whose variance is that auxiliary.
  double amplitudePriorVariance = std::numeric_limits<double>::quiet_NaN();
  double amplitudePriorScale = std::numeric_limits<double>::quiet_NaN();
  /// The df a drawn forest states of its coefficient, as stated, including
  /// a 1 the map resolves to the unstated mixture; NaN where none is stated
  /// and on a held forest.
  double amplitudeDf = std::numeric_limits<double>::quiet_NaN();
  /// A numeric column's scale as the chain holds it, taken at a first
  /// creation or handed to a re-creation; NaN on every other forest and on a
  /// numeric one created stating its sd. A plain swap does not move it; a
  /// rescaling one takes it from the new column
  /// (Sampler::setForestBasisRescaled).
  double basisScale = std::numeric_limits<double>::quiet_NaN();
  /// Whether that scale was read from every row because too few were in the
  /// likelihood to read it from: the status a host warns on.
  bool basisScaleFromAllRows = false;
  /// The anchor s itself, the same double on every forest of a chain and NaN
  /// off the map; a caller records it so a re-creation rebuilds on it
  /// (AmplitudeSpec::anchor).
  double mapAnchor = std::numeric_limits<double>::quiet_NaN();
  /// The response units in one s, which a stated sd is divided by; recorded
  /// and handed back as the anchor is (AmplitudeSpec::unit).
  double mapUnit = std::numeric_limits<double>::quiet_NaN();
  /// The forest's sd in force, response units: namedSd itself where one is
  /// stated, else the default's multiple of s times mapUnit; on a sharer
  /// priorSd, at the group's k in force.
  double mapSd = std::numeric_limits<double>::quiet_NaN();
  /// A sharer's part of its group's prior variance (forestSharers), NaN on
  /// every other forest. A sharer's k is the group's, one value on each, and
  /// its namedSd the group's named sd.
  double share = std::numeric_limits<double>::quiet_NaN();
};

/// What a sampler derived from its data at creation and holds while the data
/// move, read together so a host can re-create the sampler on them: per
/// column the cut grid and its weights (ColumnStore::cutPoints and cutMass,
/// empty on an unordered factor and for equally likely points), the response
/// transform (Sampler::getAnchor), absent on a family that carries no units,
/// a calibration map's anchor and unit (AmplitudeSpec::anchor and unit),
/// NaN on a sampler without the map, and the leaf standardization of its one
/// forest of linear or gp leaves: a center and a scale per covariate, the
/// scale NaN for a column without spread, and the lengthscales of a gp leaf
/// whose model supplies none, each empty where there is none. Beside them,
/// not a record, leafFromAllRows marks a covariate whose center and scale the
/// last derivation read from every row because fewer than two rows were in
/// the likelihood, or fewer than two distinct response values were, the
/// status a host warns on.
struct DerivedRecords {
  /// Set false by the caller to leave cutPoints and cutMass empty, a read
  /// that costs nothing per predictor, for a call that moves no grid.
  bool withGrids = true;
  std::vector<std::vector<double>> cutPoints;
  std::vector<std::vector<double>> cutMass;
  bool hasRange = false;
  double rangeMin = 0.0;
  double rangeMax = 0.0;
  double forestAnchor = std::numeric_limits<double>::quiet_NaN();
  double forestUnit = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> leafCenters, leafScales, leafLengthscales;
  std::vector<std::uint8_t> leafFromAllRows;
};

/// Posterior draws on the original response scale; caller-owned storage.
/// With several chains the arrays hold one slab per chain, chain-major:
/// sigma and k are numSamples x numChains, fits and counts add their leading
/// dimension (e.g. trainingFits is numObservations x numSamples x numChains).
///
/// Under BCF (two forests) trainingFits carries the a * mu + b_z * tau blend,
/// but testFits is filled with NaN (no test treatment vector to blend), and
/// k and splitProbabilities report the PROGNOSTIC (mu) forest only;
/// variableCounts reports as many forests as the CALLER declared through
/// numVariableCountForests, prognostic first, so a caller leaving it at 1 gets
/// that same prognostic slab and nothing else. The treatment forest's own fit
/// is reached through the per-forest channels
/// (forestTotalFits + amplitudes). logLikelihood is likewise
/// NaN-filled under BCF (the blended per-observation location is not visible
/// to the response model).
struct Results {
  double* sigma = nullptr;          // numSamples
  double* trainingFits = nullptr;   // numObservations x numSamples, or null
  double* testFits = nullptr;       // numTestObservations x numSamples, or null
  // numPredictors x numVariableCountForests x numSamples, or null; the forest
  // dimension is 1 for a single-forest model (the exact numPredictors x
  // numSamples layout), numCategories for multinomial's per-category channels,
  // and the forest count for a multi-forest amplitude model (BCF), whose slab
  // 0 is the prognostic forest
  std::uint32_t* variableCounts = nullptr;
  double* k = nullptr;              // numSamples, or null; only when k sampled
  // numPredictors x numSamples, or null; filled only under DART
  double* splitProbabilities = nullptr;
  // per-draw training log-likelihood, numObservations x numSamples, or null;
  // gaussian and binary families, NaN under BCF
  double* logLikelihood = nullptr;
  // per-sample thresholds, numOrdinalThresholds x numSamples, or null; filled
  // only when the response family carriesOrdinalThresholds() (ordinal's K-1
  // thresholds). Every other family leaves it null and allocates nothing.
  double* ordinalThresholds = nullptr;
  // per-draw negative-binomial shape r, numSamples, or null; filled only
  // when the response family carriesShape() (nbinom alone). A pure read of
  // state the sweep already settled on - fixed r repeats the installed value,
  // grid-estimated r reports that sweep's draw - so the channel consumes no rng.
  // Every other family leaves it null and allocates nothing.
  double* shape = nullptr;
  // per-draw Student-t residual degrees of freedom nu, numSamples, or null;
  // filled only when the response family carriesResidualDf() (a Student-t error
  // distribution). A pure read of state the sweep already settled on - a fixed
  // nu repeats the installed value, an estimated nu reports that sweep's grid
  // draw - so the channel consumes no rng. Every other error distribution
  // leaves it null and allocates nothing.
  double* residualDf = nullptr;
  // heteroscedastic variance surface s^2(x), original response scale, or null:
  // varianceFits is numObservations x numSamples, varianceTestFits is
  // numTestObservations x numSamples. A SEPARATELY-typed-forest channel (not a
  // numReportedLocations widening of the response location); filled only when a
  // variance forest is present, left untouched otherwise.
  double* varianceFits = nullptr;
  double* varianceTestFits = nullptr;
  // per-draw per-forest reporting, both null unless the forest coupling defines
  // them (ForestCombiner::forestReportingIsDefined; BCF alone today), so every
  // other model allocates and computes nothing here: forestFits is
  // numObservations x numForests x numSamples, forest-major within a sample, on
  // the INTERNAL scale (the forests' own function values, as forestTotalFits
  // reports them); glue is 3 x numSamples, each column the (a, b0, b1) that
  // recombines them into that draw's location. A SEPARATELY-typed channel pair,
  // as the variance surface is, not a numReportedLocations widening.
  double* forestFits = nullptr;
  double* glue = nullptr;
  // per-observation channels the trainingFits/testFits arrays carry: 1 for
  // every additive model (the exact current layout), more for a multi-location
  // combiner. The run bridge sizes the fits buffers by it and Sampler strides
  // per chain by it; storeSample reads the count from the combiner directly.
  std::size_t numReportedLocations = 1;
  // per-sample forests the variableCounts array carries, and the CALLER's
  // authority over the channel's width: 1 for a single-forest model (the exact
  // current layout), and up to the model's own forest count for multinomial and
  // for a multi-forest amplitude model (BCF). The run bridge sizes
  // variableCounts by it, Sampler strides per chain by it, and storeSample
  // writes exactly this many slabs per sample, so a caller that leaves it at 1
  // - the flat C API, an embedded callback loop - keeps the single-slab layout
  // its buffer is sized for and reads the reported (prognostic) forest.
  // Sampler::run clamps it to the combiner's own count once, up front, so the
  // stride and the writes cannot disagree.
  std::size_t numVariableCountForests = 1;
  // per-sample thresholds the ordinalThresholds array carries: 0 for every
  // family but ordinal (K-1). The run bridge sizes ordinalThresholds by it and
  // Sampler strides per chain by it; storeSample reads the count from the
  // response directly.
  std::size_t numOrdinalThresholds = 0;

  /// Distance in elements between one draw's slot and the next WITHIN a chain,
  /// per per-draw array channel. naturalStride asks for the channel's own
  /// per-draw extent (the packed numSamples-deep layout every caller that keeps
  /// the channel wants); zero lands every draw of a chain in that chain's
  /// single one-draw buffer, which is what a caller keeping no fits allocates -
  /// C of them, contiguously, one per chain - and what Sampler::run hands a
  /// registered observer for a channel the caller does not store.
  ///
  /// These are FIELDS rather than a per-site computation because the readers
  /// must agree on the answer: Sampler::run's per-chain slab base, its copy
  /// into each chain's Results, storeSample's per-draw write and fillDraw's
  /// read. A stride recomputed at each site could be changed at one and not
  /// the others, and the resulting overlap is silent.
  static constexpr std::size_t naturalStride = static_cast<std::size_t>(-1);
  std::size_t trainingFitsStride = naturalStride;
  std::size_t testFitsStride = naturalStride;
  std::size_t varianceFitsStride = naturalStride;
  std::size_t varianceTestFitsStride = naturalStride;
  std::size_t forestFitsStride = naturalStride;
  std::size_t glueStride = naturalStride;
  std::size_t variableCountsStride = naturalStride;
  std::size_t splitProbabilitiesStride = naturalStride;
  std::size_t logLikelihoodStride = naturalStride;
  std::size_t ordinalThresholdsStride = naturalStride;

  /// Resolves one stride field against the channel's natural per-draw extent.
  static std::size_t strideOr(std::size_t stride, std::size_t natural) {
    return stride == naturalStride ? natural : stride;
  }
};

/// What ChainView::drawSharedLevelShift did: drew and moved (done), refused
/// on a property of the sampler fixed at creation (unsupported), or refused
/// its arguments (invalid). A refusal draws nothing and touches nothing.
enum class LevelShiftOutcome : std::uint8_t { done, unsupported, invalid };

/// One chain's conditioning state, as a sweep hook reaches it, on this chain
/// alone. The two writes a Gibbs step outside the sampler makes between
/// sweeps neither re-derive the response transform, draw from the generator,
/// allocate nor touch the shared tree store, so a write here and the same
/// write made between two runs leave the chain in the same state. The shared
/// level move draws from the chain's generator and exists only inside a run;
/// it too allocates nothing and leaves the shared store alone.
class ChainView {
public:
  /// Installs \p offset, numObservations values borrowed until the next
  /// install, with the response transform held. The caller has checked the
  /// values are finite and that the sampler's response conduit takes an
  /// offset at all.
  virtual void setOffsetHoldingScale(const double* offset) = 0;
  /// Holds the residual standard deviation at \p sigmaOriginalScale until the
  /// chain's next sigma draw. Unguarded: the caller refuses a family that pins
  /// sigma, and a variance forest drops the write.
  virtual void setSigma(double sigmaOriginalScale) = 0;
  /// Draws, from the chain's generator, the level the forest shares with a
  /// Gaussian level the caller holds, and moves the forest by it. \p precision
  /// (finite, nonnegative) and \p location (finite) are the caller's factor
  /// on the amount S its level falls by, on the original response scale. On
  /// done the chain has added S to the forest's fit on every training row,
  /// written its offset less S to \p offsetBuffer (numObservations values,
  /// the buffer the chain may already borrow) and installed that as
  /// setOffsetHoldingScale does, and written S to \p shift; S is 0, with
  /// nothing drawn, when no tree can move; invalid where the factor overflows
  /// on the forest's internal scale. The caller has refused a precision
  /// negative or not finite and a location not finite. A run with a sweep
  /// hook readies the chain before it starts (prepareSharedLevelShift), which
  /// is what lets the move allocate nothing inside it.
  virtual LevelShiftOutcome drawSharedLevelShift(double precision,
                                                 double location,
                                                 double* offsetBuffer,
                                                 double* shift) = 0;

protected:
  ~ChainView() = default;
};

/// A host's per-sweep conditioning hook, invoked before every sweep of every
/// chain on the thread that owns the chain - a worker whenever chains run on
/// workers - after the cancel check and before the augmentation draw, with a
/// view of that chain alone, its index, the 0-based sweep counter of this run
/// and whether the sweep is discarded burn-in. Nonzero stops the run exactly
/// as a draw callback's nonzero return does. Calls for different chains may
/// run concurrently and the engine takes no lock; a hook must not reach any
/// chain but the one it is handed, nor the sampler.
using SweepCallback = int (*)(void* context, ChainView& chain,
                              std::size_t chainIndex, std::size_t sweepIndex,
                              bool isBurnIn);

/// A sweep hook with the context handed back to it.
struct SweepHook {
  SweepCallback fn = nullptr;
  void* context = nullptr;
};

/// The per-draw array channels a chain's fit carries and its coupling defines
/// (Chain::carriedChannels): the predicates behind DrawInfo's null pointers,
/// and the channels Sampler::run gives a registered observer scratch for when
/// the caller does not store them. The training fits and the variable counts
/// are carried by every fit and have no flag.
struct CarriedChannels {
  bool test = false;                // test rows and a defined test blend
  bool varianceFits = false;        // a variance forest
  bool varianceTestFits = false;    // a variance forest and test rows
  bool forestReporting = false;     // forestFits and glue (BCF)
  bool splitProbabilities = false;  // DART on the reported forest
  bool logLikelihood = false;       // a location the response can score
  bool ordinalThresholds = false;   // ordinal's K - 1 thresholds
};

/// One saved draw, as const views into the Results slabs the caller owns.
/// Engine-internal and host-agnostic: it is a plain POD over plain arrays, and
/// the entry point that has a host converts it to whatever that host declares.
///
/// Every channel the fit carries is non-null when the caller stores it or the
/// observer names it (DrawHook::channels): Sampler::run gives an observer
/// one-draw scratch for each named one the caller's Results leaves null. A
/// channel pointer is null wherever the fit does not carry the channel AND
/// wherever the coupling declares it undefined (testFitsAreDefined,
/// logLikelihoodIsDefined), which the Results slab NaN-fills instead: the
/// observer has no other channel in which to tell absent from present-but-NaN.
/// A scalar is NaN where it is inapplicable to the fit: sigma on a sampler with
/// a variance forest, which has no single residual scale.
///
/// Pointer validity is the call and no longer. A kept channel points into the
/// caller's numSamples-deep slab and outlives the call, but a channel whose
/// stride is zero points at a one-draw scratch buffer this chain's NEXT draw
/// overwrites, and the observer cannot tell the two apart.
struct DrawInfo {
  std::size_t chainIndex = 0;
  // 0-based over the saved draws of THIS run call, not over the sampler's life
  std::size_t drawIndex = 0;
  std::size_t numObservations = 0;
  std::size_t numTestObservations = 0;
  std::size_t numPredictors = 0;
  // per-observation channels the fits carry: 1 for every additive model, K for
  // a multi-location combiner
  std::size_t numReportedLocations = 1;
  // varcount slabs per draw, the count Sampler::run clamped to what the
  // coupling can report; varcount is numPredictors * this, forest-major
  std::size_t numVariableCountForests = 1;
  std::size_t numForests = 1;
  std::size_t numAmplitudes = 0;
  std::size_t numOrdinalThresholds = 0;
  const double* train = nullptr;             // numObservations x L
  const double* test = nullptr;              // numTestObservations x L
  const double* varianceFits = nullptr;      // numObservations
  const double* varianceTestFits = nullptr;  // numTestObservations
  const double* forestFits = nullptr;        // numObservations x numForests
  const double* glue = nullptr;              // numAmplitudes, forest-major
  const double* splitProbabilities = nullptr;  // numPredictors
  const double* logLikelihood = nullptr;       // numObservations
  const double* ordinalThresholds = nullptr;   // numOrdinalThresholds
  // numPredictors x numVariableCountForests, forest-major within the draw
  const std::uint32_t* varcount = nullptr;
  // numObservations: the augmentation values this draw's trees were drawn
  // from, the chain's own (Chain::latents); null where the family augments
  // none
  const double* latents = nullptr;
  double sigma = 0.0;
  double k = 0.0;
  double shape = 0.0;
  double residualDf = 0.0;
};

/// A host's per-draw observer, invoked once per SAVED draw on the thread that
/// owns the chain, immediately after storeSample settles that draw; a sweep
/// discarded as burn-in never reaches it. Returning nonzero ABORTS the run:
/// every chain stops at its next sweep boundary, the caller discards the
/// results, and the run drops the saved trees it wrote, exactly as on the
/// cancellation path (Sampler::run).
///
/// It observes and must not mutate sampler state, and it must not re-enter a
/// host whose evaluator, allocator or error mechanism is single-threaded: it
/// runs on a worker thread whenever chains do.
using DrawCallback = int (*)(void* context, const DrawInfo* draw);

/// The pointer channels of DrawInfo an observer reads, one bit each, as
/// DrawHook::channels. drawVariance names the pair varianceFits and
/// varianceTestFits; the scalars are always filled. drawAllChannels is every
/// bit up to the last one.
enum DrawChannel : unsigned int {
  drawTrain = 1u << 0,
  drawTest = 1u << 1,
  drawVariance = 1u << 2,
  drawForestFits = 1u << 3,
  drawGlue = 1u << 4,
  drawSplitProbabilities = 1u << 5,
  drawLogLikelihood = 1u << 6,
  drawOrdinalThresholds = 1u << 7,
  drawVariableCounts = 1u << 8,
  drawLatents = 1u << 9,
  drawAllChannels = (drawLatents << 1) - 1
};

/// A draw observer with the context handed back to it. Calls for different
/// chains may run CONCURRENTLY and the engine takes no lock: a hook touching
/// shared state owns its own synchronization. A lock here would make every
/// chain wait on the slowest hook, which is the cost the whole mechanism
/// exists to avoid. Calls within a chain are ordered by drawIndex.
///
/// channels names the DrawChannel bits the observer reads. A run computes the
/// channels its Results store and the ones named; one neither stored nor named
/// is null in DrawInfo and not computed.
struct DrawHook {
  DrawCallback fn = nullptr;
  void* context = nullptr;
  unsigned int channels = drawAllChannels;
};

/// The heteroscedastic variance ensemble (HBART): a second forest of
/// ConstantVarianceLeaf trees whose product
/// s^2(x_i) = prod_j h_j(x_i) modulates the mean forest's precision through the
/// weight channel (w_i^mean = user_w_i / s^2(x_i)). It is distinctly typed from
/// the mean Forest<L, ResidT> - a scale leaf, and a MULTIPLICATIVE running residual
/// (divide by the OTHER trees' product s^2_{-j}, not the additive roll) - so a
/// Chain holds it as a nullable member, not another Forest<L, ResidT>. Gaussian only.
struct VarianceForest {
  std::size_t numTrees = 0;
  double birthOrDeathProbability = 0.6, swapProbability = 0.0,
         changeProbability = 0.4, perturbProbability = 0.0,
         ruleGibbsProbability = 0.0, birthProbability = 0.5;
  int32_t perturbWidth = ::bartcore::perturbWidth;
  ConstantVarianceLeaf leaf;
  CGMTreePrior treePrior;
  std::vector<Tree> trees;
  std::vector<index_t> indexBuffer;
  // per-tree multiplicative factor h_j(x_i), tree-major (numTrees x n); the
  // combined variance s^2(x_i) = prod_j factorByTree[j * n + i]
  std::vector<double> factorByTree;
  std::vector<double> combinedVariance;      // s^2(x_i), length n
  std::vector<double> combinedVarianceTest;  // s^2(x_test_i), length nTest
  std::vector<double> meanResidual;      // scratch e_i = y_i - f(x_i), per sweep
  std::vector<double> divisor;           // scratch s^2_{-j}(x_i), per tree
  std::vector<double> treeResidual;      // scratch e_i / sqrt(s^2_{-j}), per tree
  // per-forest split-variable restriction (0/1 byte per predictor, 1 =
  // splittable); empty leaves every column available - the default path
  std::vector<std::uint8_t> columnMask;
  // saved-sample flattened variance trees (keepTrees), a circular buffer of
  // capacity slots x numTrees, slot-major, for posterior predict on new data
  std::vector<std::vector<FlatNode>> savedTrees;
  // pooled categorical mask words, one channel per saved tree; empty off a
  // pooled store, as the mean forest's savedTreeMasks is
  std::vector<std::vector<std::uint64_t>> savedTreeMasks;
  std::size_t savedTreeCapacity = 0, savedSlotBase = 0;
  MoveScratch scratch;

  std::size_t numObservations() const { return combinedVariance.size(); }

  /// Build numTrees root trees over n observations and seed every leaf factor
  /// so the product equals initialVariance (each root h = initialVariance^(1/m')).
  void initialize(std::size_t numTrees_, std::size_t n, double initialVariance) {
    numTrees = numTrees_;
    indexBuffer.assign(n * numTrees, 0);
    trees.resize(numTrees);
    for (std::size_t t = 0; t < numTrees; ++t)
      trees[t].initialize(indexBuffer.data() + t * n, n);
    double rootFactor =
      std::pow(initialVariance, 1.0 / static_cast<double>(numTrees));
    factorByTree.assign(numTrees * n, rootFactor);
    combinedVariance.assign(n, initialVariance);
    meanResidual.assign(n, 0.0);
    divisor.assign(n, 1.0);
    treeResidual.assign(n, 0.0);
  }

  /// The multiplicative roll for tree j: divisor holds s^2_{-j}(x_i) =
  /// s^2(x_i) / h_j(x_i), the OTHER trees' product EXCLUDING tree j, and
  /// treeResidual holds the scaled mean residual e_i / sqrt(s^2_{-j}). Excluding
  /// h_j is the divisor guard: perturbing tree j's own leaf
  /// must not move its own suffstat, only another tree's leaf may.
  void formTreeResidual(std::size_t j, const double* meanResidualIn) {
    std::size_t n = numObservations();
    const double* __restrict factor = factorByTree.data() + j * n;
    for (std::size_t i = 0; i < n; ++i) {
      divisor[i] = combinedVariance[i] / factor[i];
      treeResidual[i] = meanResidualIn[i] / std::sqrt(divisor[i]);
    }
  }

  /// Scatter tree j leaf b's drawn factor h to every member observation and
  /// fold it back into the combined variance (s^2 = s^2_{-j} * h). divisor must
  /// hold this tree's current s^2_{-j} (from formTreeResidual).
  void applyLeafFactor(std::size_t j, std::int32_t node, double h) {
    std::size_t n = numObservations();
    double* __restrict factor = factorByTree.data() + j * n;
    const Tree& tree = trees[j];
    const Node& b = tree.at(node);
    for (std::size_t m = b.begin; m < b.end; ++m) {
      std::size_t i = tree.indices[m];
      factor[i] = h;
      combinedVariance[i] = divisor[i] * h;
    }
  }
};

/// Prefetch hint, guarded the way misc/intrinsic.h guards its builtins: gcc
/// and clang take the builtin, anything else gets nothing. Expanding to
/// nothing is correct, not a fallback - a hint moves no value, so its absence
/// costs locality and changes no result.
#if defined(__GNUC__) || defined(__clang__)
#  define BARTCORE_PREFETCH(_P_) __builtin_prefetch(_P_)
#else
#  define BARTCORE_PREFETCH(_P_) ((void) 0)
#endif

/// The probit rescaling step's slice interval: its initial width in log scale
/// and the most widths stepping out may add. Both fix the draw sequence, so
/// neither is a setting. At these values the limit never binds on the step's
/// conditional, whose sd in log scale is near 1 / sqrt(2 n).
constexpr double rescaleSliceWidth = 0.25;
constexpr int rescaleSliceStepLimit = 1000;

/// The collapsed rescaling move's schedule and slice interval: the
/// probability with which an eligible sweep takes the move, and the slice
/// step's initial width in log scale. Its step limit is
/// rescaleSliceStepLimit. Each fixes the draw sequence, so none is a setting.
/// The conditional's sd in log scale runs from about 0.1 to 0.9 with the size
/// of the fit, which the one width has to serve.
constexpr double collapsedRescaleProbability = 0.25;
constexpr double collapsedRescaleSliceWidth = 0.5;

/// The most a multiplicative bulk transform may scale a forest's totalFits in
/// place, either way, before the cache is re-derived from the leaves. A gap
/// the cache carries is then multiplied by at most the square of this, so it
/// stays within a few times the additive rounding the sweep leaves.
constexpr double totalFitsScaleBound = 2.0;

/// One slice-sampling update (Neal 2003, stepping out then shrinkage) of a
/// one-dimensional target from the current point v = 0, returning the new
/// point. logDensity is the log target up to a constant and must return a
/// finite value at 0; a non-finite value anywhere else is read as outside the
/// slice. The step limit is split at random into stepLimit - 1 widths to the
/// left and right, as reversibility requires; a fixed split does not leave the
/// target invariant. Shrinkage terminates because 0 is always in the slice.
/// This is a reversible kernel for the target, not an independent draw from
/// it: a test of it starts from a point drawn from the target.
template <typename LogDensity>
double sliceFromZero(ext_rng* rng, const LogDensity& logDensity, double width,
                     int stepLimit) {
  auto inSlice = [&](double v, double level) {
    double value = logDensity(v);
    return value == value && value >= level;
  };
  double level = logDensity(0.0) - ext_rng_simulateExponential(rng, 1.0);
  double lower = -width * ext_rng_simulateContinuousUniform(rng);
  double upper = lower + width;
  int stepsLeft = static_cast<int>(static_cast<double>(stepLimit) *
                                   ext_rng_simulateContinuousUniform(rng));
  int stepsRight = stepLimit - 1 - stepsLeft;
  while (stepsLeft > 0 && inSlice(lower, level)) {
    lower -= width;
    --stepsLeft;
  }
  while (stepsRight > 0 && inSlice(upper, level)) {
    upper += width;
    --stepsRight;
  }
  for (;;) {
    double v = lower + ext_rng_simulateContinuousUniform(rng) * (upper - lower);
    if (v == 0.0 || inSlice(v, level)) return v;
    if (v < 0.0) lower = v;
    else upper = v;
  }
}

/// Bank count of the fused roll + node-average suffstat pass. K fixes the
/// summation order and so is part of the draw rule: a knob here would mean the
/// package has no single rule, with every baseline and every bug report
/// conditional on it. Measured: K = 1 loses (the single-accumulator FP
/// dependency chain), K = 4 is green on both architectures.
constexpr std::size_t fusedSuffstatBanks = 4;

/// Fixed-order combine of one node's banks: ((b0 + b1) + b2) + b3, strictly
/// left to right, banks laid out bank-major with `stride` slots each. Any
/// regrouping (pairwise, SIMD reduce) is a different sum and a different draw.
inline double combineFusedSuffstatBanks(const double* acc, std::size_t slot,
                                        std::size_t stride) {
  double sum = acc[slot];
  for (std::size_t b = 1; b < fusedSuffstatBanks; ++b)
    sum += acc[b * stride + slot];
  return sum;
}

/// What Chain::checkFusedSuffstatAgainstStock reports.
/// Per-worker buffers for the out-of-sample replay entry points. Every vector
/// a replay would otherwise construct is held here instead, so a call
/// allocates once per worker rather than once per (chain, draw) slab. One
/// instance is touched by exactly one thread for the whole of a call, which is
/// what makes it safe to share across the slabs a worker owns.
struct PredictScratch {
  std::vector<std::size_t> indices;
  std::vector<std::size_t> blockOffsets;
  /// The multi-location (softmax) replay's location-major raw staging.
  std::vector<double> raw;
  /// The variance replay's per-tree factor, multiplied into the product.
  std::vector<double> treeFit;
  /// The live-tree flatten channels; unused by a saved-tree replay.
  std::vector<double> slopes;
  std::vector<std::uint32_t> counts;
  std::vector<FlatNode> flat;
  std::vector<std::uint64_t> maskBuffer;
  /// The function-leaf replay's standardized covariates for one row.
  std::vector<double> uStar;
};

struct FusedSuffstatCheck {
  /// Trees whose eligibility predicate accepted; the rest declined to stock.
  std::size_t numTreesFused = 0;
  /// The fused roll wrote treeY bit-for-bit as rollTreeResidual does.
  bool residualsAgreeBitwise = true;
  /// sumWeights agreed bitwise. Meaningful only unweighted, where both sides
  /// report the member count; a weighted sumWeights is itself a sum of the
  /// two associations and is reported below instead.
  bool countsAgreeBitwise = true;
  /// Worst gap in sumWeightedResponse, relative to max(|stock|, 1): the two
  /// legitimately differ there, since the fused banks and the stock
  /// unroll-by-5 associate differently, and a well-fit leaf's sum passes
  /// through zero, where a purely relative measure is meaningless.
  double worstRelativeError = 0.0;
  /// The same measure on sumWeights, which the weighted pass accumulates
  /// rather than counts. Stays 0 unweighted.
  double worstWeightRelativeError = 0.0;
};

/// What a warm start did with the trees it gave one chain, summed over that
/// chain's mean forests or counted for its variance forest: how many were
/// offered and taken, and of those taken how many went in changed, each
/// counted once under the first that holds - cutBack, a tree that lost a
/// split, a monotone tree collapsed into order included; moved, one that kept
/// every split and holds one on another point; sideDropped, one whose rules
/// stand but for a missing-value side. offered is the donor's tree count and
/// taken the number of its trees installed, every one where this sampler
/// holds as many or more and as many as it holds otherwise; singleLeaves
/// counts the single leaves that fill a forest of more trees, which are no
/// change.
struct WarmStartTreeCounts {
  std::size_t offered = 0, taken = 0, moved = 0, cutBack = 0, sideDropped = 0,
              singleLeaves = 0;
  bool changed() const {
    return moved + cutBack + sideDropped > 0 || taken != offered;
  }
};

/// The trees a warm start cut back before building them
/// (Chain::cutBackDonorTrees), a byte a tree, by mean forest and then the
/// variance forest, slot for slot with the trees an install holds for one
/// chain; empty where none was cut. The install's own bookkeeping: no state
/// carries it.
struct DonorCutBack {
  std::vector<std::vector<std::uint8_t>> forests;
  std::vector<std::uint8_t> variance;
};

/// The slots of a chain's saved-tree ring that hold recorded draws: count of
/// them from first, wrapping at the store's capacity. The chain writes the
/// ring but only the sampler knows how much of it the runs have filled, so a
/// call that rewrites the kept draws is handed this; the default names none.
struct SavedDrawSlots {
  std::size_t first = 0, count = 0;
};

/// What Chain::sampleHyperparametersFromPrior drew: whether it drew the
/// trees too (the DART joint draw, accepted) and how many whole-forest draws
/// that took, then the values in force after it - each forest's k, the first
/// forest's DART split weights (empty off DART), the Student-t df and the
/// negative-binomial shape (NaN off a family carrying one) and the ordinal
/// cutpoints (empty off ordinal), drawn or fixed.
struct PriorHyperparameterDraw {
  bool forestsDrawn = false;
  std::size_t forestAttempts = 0;
  std::vector<double> k;
  std::vector<double> splitProbabilities;
  double residualDf = std::numeric_limits<double>::quiet_NaN();
  double shape = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> thresholds;
};

/// What one chain's first-sight direction draw (Chain::drawMissingDirections)
/// moved, held so that the draw can be taken back and put on again: for each
/// live rule and each saved record whose direction moved, the value on the
/// other side of the draw from the one it holds now, and likewise the
/// generator's serialized state. Chain::swapMissingDirections exchanges the
/// two sides. The pointers are into the chain's trees and saved-tree store,
/// so the record lives no longer than both stay where they are: no sweep, no
/// install and no store resize while it is held.
struct MissingDirectionDraw {
  struct LiveRule {
    Tree* tree;
    std::int32_t node;
    std::uint64_t bits;
  };
  struct PoolMark {
    Tree* tree;
    std::size_t mark;
  };
  struct SavedRule {
    FlatNode* node;
    std::uint8_t flags;
  };
  std::vector<LiveRule> live;
  /// each tree whose draw took pool words, with its pool's size before
  std::vector<PoolMark> pools;
  std::vector<SavedRule> saved;
  std::vector<unsigned char> rngState;
};

/// Rewrites a flattened linear-leaf tree - each leaf's intercept in its
/// record, its slopes in \p slopes, one block per leaf in pre-order - from one
/// standardization to another (convertLinearCoefficients). False, with
/// nothing written, where the slopes do not hold one block per leaf.
inline bool convertFlatLinearTree(std::vector<FlatNode>& tree,
                                  std::vector<double>& slopes,
                                  const LeafStandardization& from,
                                  const LeafStandardization& to,
                                  bool keepWithoutSpread) {
  std::size_t numSlopes = from.centers.size();
  std::size_t numLeaves = 0;
  for (const FlatNode& node : tree)
    if (flatKindOf(node) == FlatKind::leaf) ++numLeaves;
  if (slopes.size() != numLeaves * numSlopes) return false;
  double* leafSlopes = slopes.data();
  for (FlatNode& node : tree) {
    if (flatKindOf(node) != FlatKind::leaf) continue;
    convertLinearCoefficients(node.value, leafSlopes, from, to,
                              keepWithoutSpread);
    leafSlopes += numSlopes;
  }
  return true;
}

/// One MCMC chain of the conjugate backfitting sampler: one-or-more forests
/// (trees, fits, per-forest prior), and its own response state and rng, over
/// a shared read-only ColumnStore. Data mutation is orchestrated one level up
/// (Sampler), which calls the tree-refresh methods here; a chain never writes
/// to the store.
///
/// The three leaf shapes (scalar, vector, function-valued parameters) each
/// discriminate in exactly one method per concern. Adding a leaf shape
/// touches: the constructor's leaf initialization, resizeTestStorage,
/// leafTracksNodeAverages, storeSavedTreeRecord, sampleParametersAndSetFits,
/// sampleNodeParametersFromPrior, recoverLeafParameters, setTreeFits,
/// rebuildFitsFromParameters, applyNewData, forceRefreshTrees,
/// initializeSavedTrees, flattenTree, printTree, printSavedTree,
/// addFlatPredictions, getState, setState, and stateIsValid.
template <IntegrableLeafModel L, typename ResidT = double>
class Chain final : public ChainView {
public:
  static_assert(std::is_same_v<ResidT, double> || std::is_same_v<ResidT, float>,
                "the residual storage type is fp64 (default) or opt-in fp32");
  // ResidT is the running-residual (treeY) element type: double by default,
  // byte-identical to the fp64 engine; float only for the opt-in gaussian
  // constant-leaf path the factory mints.

  /// Scalar and function-valued leaves read per-node weighted means
  /// (function leaves because their over-cap nodes delegate to the constant
  /// leaf); vector leaves accumulate their own statistics.
  static constexpr bool leafTracksNodeAverages = !L::hasVectorParams;

  /// The constant leaf stores compact node-indexed mu tables plus a per-tree
  /// obs-to-leaf map in place of the dense per-tree fit slab; vector and
  /// function leaves keep the slab.
  static constexpr bool leafIsConstant =
    !L::hasVectorParams && !L::hasFunctionParams;

  /// Only the plain constant leaf ever builds a variance forest - the
  /// constructor's own guard - so the re-anchoring paths below are compiled
  /// out of every other instantiation rather than branching on a pointer that
  /// is null by construction, and no other leaf model's code moves for them.
  static constexpr bool leafSupportsVarianceForest =
    std::is_same_v<L, ConstantGaussianLeaf>;

  /// \p leafRows are the rows a linear or gp leaf derives its
  /// standardization over, the same bytes for every chain (Sampler).
  Chain(const ColumnStore& data, const double* y, const double* weights,
        const double* offset, ResponseFamily family, double sigmaEstimate,
        double sigmaDf, double sigmaRawScale, const SamplerOptions& options,
        ext_rng* rng, const LeafRows& leafRows = {})
    : options_(options), data_(data), weights_(weights), rng_(rng) {
    size_t numObservations = data.numObservations;
    options_.maxNumCutsPerVariable = nullptr;  // consumed by the store build
    options_.predictors = {};

    forests_.emplace_back();
    Forest<L, ResidT>& forest = forests_.back();
    forest.numTrees = options.numTrees;
    forest.birthOrDeathProbability = options.birthOrDeathProbability;
    forest.swapProbability = options.swapProbability;
    forest.changeProbability = options.changeProbability;
    forest.perturbProbability = options.perturbProbability;
    forest.perturbWidth = options.perturbWidth;
    forest.ruleGibbsProbability = options.ruleGibbsProbability;
    forest.birthProbability = options.birthProbability;
    forest.levelGibbs = options.levelGibbs;
    forest.updateK = options.updateK;
    forest.kHyperprior = options.kHyperprior;
    forest.useDart = options.useDart;

    if constexpr (L::hasVectorParams)
      forest.leaf.initialize(data, options.leafCovariateColumns,
                             options.numLeafCovariates, options.numChains,
                             options.suppliedStandardization, leafRows);
    else if constexpr (L::hasFunctionParams)
      forest.leaf.initialize(data, options.leafCovariateColumns,
                             options.numLeafCovariates, options.gpLengthscales,
                             options.gpMaxLeafSize, options.numChains,
                             options.suppliedStandardization, leafRows);
    (void) leafRows;
    options_.leafCovariateColumns = nullptr;  // consumed above
    options_.gpLengthscales = nullptr;
    options_.suppliedStandardization = {};
    options_.activeRows = nullptr;

    switch (family) {
    case ResponseFamily::probit:
      response_ = std::make_unique<ProbitResponse>(y, offset, numObservations,
                                                   weights);
      break;
    case ResponseFamily::logistic:
      response_ = std::make_unique<LogisticResponse>(
        y, offset, weights, numObservations, options.trials);
      break;
    case ResponseFamily::gaussian:
      // a finite residualDf selects the Student-t scale-mixture error
      // distribution (TResponse: > 0 fixes nu, <= 0 estimates it on the grid);
      // NaN and Inf keep the Gaussian distribution
      if (std::isfinite(options.residualDf))
        response_ = std::make_unique<TResponse>(
          y, offset, weights, numObservations, sigmaEstimate, sigmaDf,
          sigmaRawScale, options.residualDf, options.weightsReading,
          options.activeRows);
      else
        response_ = std::make_unique<GaussianResponse>(
          y, offset, weights, numObservations, sigmaEstimate, sigmaDf,
          sigmaRawScale, options.weightsReading, options.activeRows);
      break;
    case ResponseFamily::aft:
      // y holds the log survival/censoring times; status marks the censored
      response_ = std::make_unique<AFTResponse>(
        y, options.survivalStatus, offset, numObservations, sigmaEstimate,
        sigmaDf, sigmaRawScale, options.activeRows);
      break;
    case ResponseFamily::ordinal:
      // y holds one-based category indices in {1..K}; a ConstantGaussianLeaf
      // single-forest model like probit, sigma fixed at 1
      response_ = std::make_unique<OrdinalResponse>(y, offset, numObservations,
                                                    options.numCategories,
                                                    weights);
      break;
    case ResponseFamily::nbinom:
      // y holds non-negative counts; the forest fits the log-odds latent under
      // the Polya-Gamma augmentation, sigma fixed at 1, with shape r fixed
      // (options.shape > 0) or grid-estimated; the weights are counts
      response_ = std::make_unique<NBResponse>(y, offset, numObservations,
                                               options.shape, weights,
                                               options.activeRows);
      break;
    }
    options_.survivalStatus = nullptr;  // consumed above
    adoptTrials(options.trials);

    forest.leaf.scale = options.nodeScale /
                        std::sqrt(static_cast<double>(forest.numTrees));
    // the constrained constant leaf reads box geometry from the store and its
    // per-column directions from the borrowed spec; the c-inflation matches a
    // constrained leaf's post-truncation variance to the unconstrained prior
    if constexpr (TreeDrawLeafModel<L>) {
      forest.leaf.data = &data_;
      forest.leaf.directions.assign(
        options.monotoneDirections,
        options.monotoneDirections + data.numPredictors);
      forest.leaf.cInflation =
        std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
      forest.leaf.prior = options.monotonePrior == 1 ? MonotonePrior::joint
                                                     : MonotonePrior::leaf;
    }
    forest.treePrior.base = options.base;
    forest.treePrior.power = options.power;
    family_ = family;
    // aft draws sigma conjugately like gaussian; only the binary families fix it
    sigmaIsFixed_ = (family != ResponseFamily::gaussian &&
                     family != ResponseFamily::aft) ||
                    options.sigmaIsFixed;

    // A restricted forest clears the availability of every unlisted column,
    // and a column of split probability zero is cleared as an unlisted one
    // is. The mask is built ahead of the split-variable prior, which DART lays
    // over the allowed columns alone, and ahead of the block rows, which
    // intersect it; no list and no zero leave the mask empty and every tree
    // unrestricted (the default availability path, byte-for-byte).
    if (options.forestColumns != nullptr && options.numForestColumns > 0) {
      forest.allowedColumns.assign(data.numPredictors, 0);
      for (size_t c = 0; c < options.numForestColumns; ++c)
        forest.allowedColumns[options.forestColumns[c]] = 1;
    }
    options_.forestColumns = nullptr;  // consumed above
    buildColumnMask(forest, data.numPredictors,
                    options.useDart ? nullptr : options.splitProbabilities);

    if (options.useDart) {
      forest.dart = options.dart;
      forest.dart.initialize(data.numPredictors, forest.columnMask.empty()
                               ? nullptr : forest.columnMask.data());
      forest.treePrior.splitProbabilities = forest.dart.probabilities.data();
      forest.splitCounts.resize(data.numPredictors);
    } else if (options.splitProbabilities != nullptr) {
      forest.fixedSplitProbabilities.assign(
        options.splitProbabilities,
        options.splitProbabilities + data.numPredictors);
      forest.treePrior.splitProbabilities = forest.fixedSplitProbabilities.data();
    }

    sigma_ = response_->initialSigma();
    forest.k = options.k;
    // a named sd is stated as k against the data's scale, and a drawn k
    // starts at that statement, so the chain starts at the named sd
    forest.namedSd = options.namedSd;
    translateNamedSd(forest);
    if (forest.updateK && std::isfinite(forest.namedSd))
      forest.k = forest.kHyperprior.scale;

    forest.indexBuffer.resize(numObservations * forest.numTrees);
    forest.trees.resize(forest.numTrees);
    for (size_t t = 0; t < forest.numTrees; ++t)
      forest.trees[t].initialize(forest.indexBuffer.data() + t * numObservations,
                                 numObservations);
    if (!forest.columnMask.empty())
      for (size_t t = 0; t < forest.numTrees; ++t)
        forest.trees[t].setColumnMask(forest.columnMask.data());

    // Per-forest interaction constraint, installed like the column mask: an
    // unset (or inactive) constraint leaves every tree's pointer null and the
    // availability path byte-for-byte unchanged.
    installInteraction(forest, data.numPredictors, options.interactionMaxOrder,
                       options.interactionForbiddenPairs,
                       options.interactionNumForbiddenPairs);
    options_.interactionForbiddenPairs = nullptr;  // consumed above

    // Block-additive constraint: confine each tree to one group. Each block
    // row is the group membership intersected with the forest's columnMask,
    // when it carries one; numBlocks 0 leaves every tree as it is.
    installBlockMasks(forest, data.numPredictors, options.numBlocks,
                      options.blockOfColumn, options.blockTreeCounts);
    options_.blockOfColumn = nullptr;    // consumed above
    options_.blockTreeCounts = nullptr;  // consumed above

    initForestFitStorage(forest, numObservations);
    forest.totalFits.assign(numObservations, 0.0);
    forest.treeY.resize(numObservations);
    forest.paramByNode.clear();
    if constexpr (L::hasVectorParams)
      forest.paramsByTree.assign(forest.numTrees,
                                 std::vector<double>(forest.leaf.numParams(), 0.0));

    // heteroscedastic: a second, distinctly typed variance forest coupled to
    // this constant-leaf mean forest through the weight channel. Built only for
    // the plain constant leaf and the two families whose weight channel is free
    // - gaussian, and aft, whose contained Gaussian carries no latent precision
    // of its own (the factory refuses every other combination); homoscedastic
    // leaves varianceForest_ null and this whole path compiled/branched out, so
    // the mean sweep is byte-identical.
    if constexpr (std::is_same_v<L, ConstantGaussianLeaf>)
      if ((family == ResponseFamily::gaussian ||
           family == ResponseFamily::aft) &&
          options.numVarianceTrees > 0)
        buildVarianceForest(options, sigmaEstimate, sigmaDf, sigmaRawScale);

    resizeTestStorage();
  }

  /// K-forest combining chain: forests combined into the location
  /// sum_f dot(a_f, B_f(i,.)) f_f(x_i), of which bcf's a mu + b_z tau
  /// is the K = 2 instance. Under gaussian that location is the response mean
  /// and eps carries a drawn sigma; under probit and logistic it is the latent
  /// index, on the link's own fixed scale. Constant leaves only; each forest
  /// reads the full store unless its spec carries a column subset in
  /// ForestStructureSpec.columns (the default, no list, restricts nothing).
  Chain(const ColumnStore& data, const double* y, const double* weights,
        const double* offset, double sigmaEstimate, double sigmaDf,
        double sigmaRawScale, const SamplerOptions& options,
        const AmplitudeSpec& spec, ext_rng* rng)
    : options_(options), data_(data), weights_(weights), rng_(rng) {
    static_assert(!L::hasVectorParams && !L::hasFunctionParams,
                  "an amplitude coupling is a constant-leaf model");
    options_.maxNumCutsPerVariable = nullptr;
    options_.predictors = {};
    // The families the coupling is built for, EVERY enumerator listed and no
    // default arm: a family added without an arm here must fail the build
    // rather than silently acquire the gaussian arm. aft, ordinal and nbinom
    // cannot arrive - every creation route refuses them ahead of this - and
    // share gaussian's arm only because there is no response of theirs to
    // build. Not lifted out of the single-forest constructor's six-arm switch:
    // three of those arms are unreachable here and four of the option channels
    // they read (residualDf, survivalStatus, numCategories, shape) are
    // ones this path does not carry.
    switch (spec.family) {
    case ResponseFamily::probit:
      response_ =
        std::make_unique<ProbitResponse>(y, offset, data.numObservations,
                                         weights);
      break;
    case ResponseFamily::logistic:
      response_ = std::make_unique<LogisticResponse>(
        y, offset, weights, data.numObservations, options.trials);
      break;
    case ResponseFamily::gaussian:
    case ResponseFamily::aft:
    case ResponseFamily::ordinal:
    case ResponseFamily::nbinom:
      response_ = std::make_unique<GaussianResponse>(
        y, offset, weights, data.numObservations, sigmaEstimate, sigmaDf,
        sigmaRawScale, options.weightsReading, spec.activeRows);
      break;
    }
    family_ = spec.family;
    adoptTrials(options.trials);
    // the single-forest rule, verbatim: only the binary families fix sigma by
    // construction. Left at options.sigmaIsFixed a probit K-forest would enter
    // run() advertising a drawn sigma and call drawSigma every sweep - the
    // value is harmless, the semantic gate is not
    sigmaIsFixed_ = (spec.family != ResponseFamily::gaussian &&
                     spec.family != ResponseFamily::aft) ||
                    options.sigmaIsFixed;
    sigma_ = response_->initialSigma();

    // The calibration map (forestMapEntry) is stated on the anchor s, the
    // family's own latent scale (latentScaleAnchor): the sample sd of the
    // range-scaled response under gaussian, the link's fixed error sd under a
    // latent family. The map fixes k at 1 and overrides the node prior the
    // options carry for every forest.
    //
    // A finite spec.anchor replaces s and a finite spec.unit the unit: those
    // are what a first creation derived, carried so a re-creation over a
    // swapped response keeps both. A unit not handed is derived from the
    // response in force, whether or not the anchor was.
    bool anchorIsHanded = std::isfinite(spec.anchor);
    double s = anchorIsHanded ? spec.anchor : latentScaleAnchor(spec.family);
    nodeScaleAnchor_ = s;
    forestSdUnit_ =
      std::isfinite(spec.unit)
        ? spec.unit
        : derivedForestSdUnit(spec.family,
                              anchorIsHanded ? latentScaleAnchor(spec.family)
                                             : s);
    std::vector<ForestSpec> forestSpecs = expandForestSpecs(spec);
    forestMap_.resize(forestSpecs.size());
    std::vector<ForestAmplitudePrior> amplitudePriors(forestSpecs.size());
    std::vector<double> startScales(forestSpecs.size(), 1.0);
    // the forests sharing one total, each an equal part of its variance or
    // the part a first creation handed back
    sharers_ = forestSharers(forestSpecs);
    for (std::size_t f : sharers_)
      if (std::isfinite(forestSpecs[f].share) &&
          !(forestSpecs[f].share > 0.0 && forestSpecs[f].share <= 1.0))
        throw std::invalid_argument("a sharer's share must be in (0, 1]");
    const double equalShare =
      sharers_.empty() ? std::numeric_limits<double>::quiet_NaN()
                       : 1.0 / static_cast<double>(sharers_.size());
    auto shareOf = [&](std::size_t f) {
      return std::isfinite(forestSpecs[f].share) ? forestSpecs[f].share
                                                 : equalShare;
    };
    // a lone sharer holding the whole total at a held k of the default keeps
    // the map's held entry, one spelling of that size, so that a held fit
    // keeps its draws; it reads as the sharer it is (forestCalibration). One
    // left of a group keeps its part on the k path.
    const bool heldAtDefaultK = sharers_.size() == 1 &&
                                shareOf(sharers_.front()) == 1.0 &&
                                leafPriorKeepsHeldEntry();
    if (heldAtDefaultK) {
      forestMap_[sharers_.front()].heldAtDefaultK = true;
      sharers_.clear();
    }
    ScaleRows scaleRows;
    for (std::size_t f = 0; f < forestSpecs.size(); ++f) {
      const ForestSpec& forestSpec = forestSpecs[f];
      MapForest& mapped = forestMap_[f];
      mapped.statement = forestSpec;
      mapped.kind = forestSpec.kind;
      if (mapped.kind == ForestKind::numeric && forestSpec.numBasisColumns != 1)
        throw std::invalid_argument(
          "a numeric basis of several columns has no rule");
      // a numeric column that states no sd takes its default from its scale:
      // the one handed, or taken here, once, over the rows the response's
      // scale was read from (dec-B303)
      if (mapped.kind == ForestKind::numeric && std::isnan(forestSpec.sd) &&
          std::isnan(forestSpec.sdMultiple) && forestSpec.basis != nullptr) {
        if (std::isfinite(forestSpec.basisScale)) {
          mapped.basisScale = forestSpec.basisScale;
        } else {
          if (!scaleRows.read) scaleRows = rowsForBasisScale(spec, y);
          try {
            mapped.basisScale = basisColumnScale(
              forestSpec.basis, data.numObservations,
              scaleRows.rows.empty() ? nullptr : scaleRows.rows.data(),
              scaleRows.countsRead());
          } catch (BasisScaleError& error) {
            error.forest = f;
            error.fromAllRows = scaleRows.fellBack;
            throw;
          }
          mapped.basisScaleFromAllRows = scaleRows.fellBack;
        }
      }
      // each forest is resolved ONCE here and the combiner is handed the
      // result
      const bool sharer =
        std::find(sharers_.begin(), sharers_.end(), f) != sharers_.end();
      mapped.entry = forestMapEntry(
        mapped.statement, mapped.kind, forestSdUnit_, leafPriorSize(),
        mapped.basisScale,
        sharer ? shareOf(f) : std::numeric_limits<double>::quiet_NaN());
      amplitudePriors[f] = mapped.entry.amplitudePrior;
      startScales[f] = mapped.entry.startScale;
      buildSpecifiedForest(forestSpec.forest);
      forests_[f].leaf.scale = mapLeafScale(f);
      if (sharer) installSharedLeafPrior(forests_[f]);
    }

    combiner_ = std::make_unique<AmplitudeForestCombiner<L, ResidT>>(
      data, spec, amplitudePriors, forests_.size(), startScales);
    resizeTestStorage();
  }

  /// K-forest multinomial (softmax) chain: K symmetric constant-leaf
  /// category forests coupled through a softmax
  /// likelihood with an interleaved one-vs-rest Polya-Gamma augmentation and a
  /// likelihood-invariant level-centering move, all owned by
  /// MultinomialForestCombiner. The grouped-count response (an n x K count matrix
  /// and per-observation trials n_i, single-trial labels entering as one-hot with
  /// n_i = 1) rides the spec; there is no sigma (fixed, like the binary families).
  Chain(const ColumnStore& data, const SamplerOptions& options,
        const MultinomialSpec& spec, ext_rng* rng)
    : options_(options), data_(data), weights_(spec.weights), rng_(rng) {
    static_assert(!L::hasVectorParams && !L::hasFunctionParams,
                  "multinomial is a constant-leaf model");
    options_.maxNumCutsPerVariable = nullptr;
    options_.predictors = {};
    // the constraints ride spec.forest; these borrowed copies are read by nothing
    options_.forestColumns = nullptr;
    options_.interactionForbiddenPairs = nullptr;
    options_.blockOfColumn = nullptr;
    options_.blockTreeCounts = nullptr;
    response_ = std::make_unique<MultinomialResponse>(data.numObservations);
    // logistic marks the binary-family sigma semantics (fixed at 1); the
    // softmax has no sigma of its own. The shared level move's and the
    // collapsed rescaling move's predicates read family_ and would admit a
    // logistic chain; their combiner checks are what refuse this one.
    family_ = ResponseFamily::logistic;
    sigmaIsFixed_ = true;
    sigma_ = response_->initialSigma();

    for (std::size_t k = 0; k < spec.numCategories; ++k)
      buildMultinomialForest(spec.forest, spec.nodeScale, spec.k);

    combiner_ =
      std::make_unique<MultinomialForestCombiner<L, ResidT>>(data, spec);
    resizeTestStorage();
  }

  ~Chain() {
    if (testFitPool_ != nullptr) misc_mt_destroy(testFitPool_);
  }

  std::size_t numForests() const { return forests_.size(); }
  std::size_t numTreesInForest(std::size_t f) const {
    return forests_[f].numTrees;
  }
  /// The current variance surface s^2(x) on the ORIGINAL response scale - the
  /// working product times sigmaScale^2 - over the training rows (test false,
  /// numObservations doubles) or the test rows (test true,
  /// numTestObservations doubles). That is exactly what a recorded sweep's
  /// variance channel carries, read mid-sweep and without serializing state.
  /// False, writing nothing, off a variance forest and at a test read with no
  /// test rows: those are the states in which the channels report nothing
  /// either. The test read REBUILDS the test surface first, because it is
  /// maintained only at a recorded sweep - a state reached any other way, a
  /// prior draw or a test-predictor swap, leaves the stored product stale.
  /// Non-const for that rebuild; the training surface is maintained
  /// continuously and is a straight read.
  bool currentVarianceFits(bool test, double* out) {
    if (!varianceForest_) return false;
    const VarianceForest& vf = *varianceForest_;
    double varScale = varianceScale();
    if (!test) {
      for (std::size_t i = 0; i < data_.numObservations; ++i)
        out[i] = varScale * vf.combinedVariance[i];
      return true;
    }
    std::size_t nTest = data_.numTestObservations;
    if (nTest == 0) return false;
    refreshVarianceTestFits();
    for (std::size_t i = 0; i < nTest; ++i)
      out[i] = varScale * vf.combinedVarianceTest[i];
    return true;
  }
  bool hasVarianceForest() const { return varianceForest_ != nullptr; }
  std::size_t numVarianceTrees() const {
    return varianceForest_ ? varianceForest_->numTrees : 0;
  }

  /// s^2(x) on the ORIGINAL scale for new rows of a Columns predictor source
  /// from one saved sample's variance trees; the per-tree factors MULTIPLY
  /// into the product.
  template <typename Columns>
  void predictVarianceFromSavedSample(std::size_t slot, const Columns& columns,
                                      std::size_t numTest,
                                      PredictScratch& scratch,
                                      double* out) const {
    const VarianceForest& vf = *varianceForest_;
    for (std::size_t i = 0; i < numTest; ++i) out[i] = 1.0;
    scratch.indices.resize(numTest);
    scratch.treeFit.resize(numTest);
    double* treeFit = scratch.treeFit.data();
    for (std::size_t j = 0; j < vf.numTrees; ++j) {
      const std::uint64_t* masks = data_.hasPooledCategorical
        ? vf.savedTreeMasks[slot * vf.numTrees + j].data() : nullptr;
      misc_setVectorToConstant(treeFit, numTest, 0.0);
      addFlatPredictions(vf.savedTrees[slot * vf.numTrees + j], nullptr,
                         masks, columns, numTest, scratch.indices,
                         scratch.blockOffsets, scratch.uStar, treeFit);
      for (std::size_t i = 0; i < numTest; ++i) out[i] *= treeFit[i];
    }
    double s = response_->sigmaScale();
    for (std::size_t i = 0; i < numTest; ++i) out[i] *= s * s;
  }
  /// The response's original-scale factor (range for gaussian); a variance is
  /// reported on the original scale as the working s^2 times its square.
  double sigmaScale() const { return response_->sigmaScale(); }

  /// The variance surface s^2(x) on the ORIGINAL response scale for new rows
  /// of a Columns predictor source, from the current variance trees; null-safe
  /// no-op off a variance forest. Each tree is flattened and replayed like the
  /// mean forest's predict, but the per-tree factors MULTIPLY into the product.
  template <typename Columns>
  void predictVariance(const Columns& columns, std::size_t numTest,
                       double* out) {
    if (!varianceForest_) return;
    VarianceForest& vf = *varianceForest_;
    for (std::size_t i = 0; i < numTest; ++i) out[i] = 1.0;
    std::vector<std::size_t> indices(numTest);
    std::vector<std::size_t> blockOffsets;
    std::vector<double> leafValues, treeFit(numTest), uStar;
    std::vector<FlatNode> flat;
    // a pooled categorical rule keeps its words outside the record, so flatten
    // must be handed a channel or it dereferences a null one
    std::vector<std::uint64_t> masks;
    bool pooled = data_.hasPooledCategorical;
    for (std::size_t j = 0; j < vf.numTrees; ++j) {
      recoverVarianceLeafValues(vf, j, leafValues);
      vf.trees[j].flatten(data_, leafValues.data(), flat, nullptr, 1, nullptr,
                          pooled ? &masks : nullptr);
      misc_setVectorToConstant(treeFit.data(), numTest, 0.0);
      addFlatPredictions(flat, nullptr, pooled ? masks.data() : nullptr,
                         columns, numTest, indices,
                         blockOffsets, uStar, treeFit.data());
      for (std::size_t i = 0; i < numTest; ++i) out[i] *= treeFit[i];
    }
    double s = response_->sigmaScale();
    for (std::size_t i = 0; i < numTest; ++i) out[i] *= s * s;
  }
  /// Per-observation channels the recorded fits carry: the combiner's location
  /// count (1 for every additive combiner, BCF included), 1 off any combiner.
  std::size_t numReportedLocations() const {
    return combiner_ ? combiner_->numReportedLocations() : 1;
  }
  /// Per-sample forests the recorded split-usage channel carries: the
  /// combiner's forest count (1 for a single-forest model, K for multinomial
  /// and for a multi-forest amplitude model), 1 off any combiner, CLAMPED to
  /// this chain's own forest count. The clamp is the one guard the count owes:
  /// AmplitudeForestCombiner rounds its forest count up to two, so a combiner
  /// handed fewer would otherwise report a forest forests_ has not got and
  /// storeSample's forestVariableCounts would index past it. The run bridge
  /// reads this to size the varcount array.
  std::size_t numVariableCountForests() const {
    std::size_t count = combiner_ ? combiner_->numVariableCountForests() : 1;
    return count > forests_.size() ? forests_.size() : count;
  }
  /// Per-sample cutpoints the recorded cutpoint channel carries: the response's
  /// K-1 for a cutpoint-carrying family (ordinal), 0 for every other.
  std::size_t numOrdinalThresholds() const {
    return response_->numOrdinalThresholds();
  }
  /// Whether the response family carries a shape r (nbinom alone) - the
  /// gate the recorded shape channel and the mid-sweep read share.
  bool carriesShape() const { return response_->carriesShape(); }
  bool drawsShape() const { return response_->drawsShape(); }
  /// The shape r in force, 0 off a family carrying one. Fixed at creation
  /// (options.shape > 0) or redrawn on the grid every sweep.
  double shape() const { return response_->shape(); }
  /// Whether the response family carries a residual df nu (a Student-t error
  /// distribution) - the gate the recorded df channel and the serialized state
  /// share.
  bool carriesResidualDf() const { return response_->carriesResidualDf(); }
  /// Whether the recorded test-fit channel carries a defined value: true off any
  /// combiner (single forest) and for a combiner that blends a test surface
  /// (multinomial softmax), false for BCF (no test treatment vector). The bridge
  /// gates its test-surface refusal on this so BCF stays refused while
  /// multinomial and single-forest samplers are allowed.
  bool testFitsAreDefined() const {
    return combiner_ ? combiner_->testFitsAreDefined() : true;
  }
  /// Whether the recorded per-forest fits and glue channels carry defined
  /// values: the coupling's own answer (true for BCF), false off any combiner.
  /// The run bridge reads it to decide whether to allocate them at all.
  bool forestReportingIsDefined() const {
    return combiner_ != nullptr && combiner_->forestReportingIsDefined();
  }
  bool usesDart() const { return forests_[0].useDart; }
  /// The per-draw array channels this fit carries, the one statement of the
  /// predicates fillDraw hands null pointers by and Sampler::run sizes an
  /// observer's scratch by, so the two cannot disagree.
  CarriedChannels carriedChannels() const {
    CarriedChannels carried;
    bool hasTest = data_.numTestObservations > 0;
    std::size_t reportedIndex = combiner_ ? combiner_->reportedForest() : 0;
    carried.test = hasTest && testFitsAreDefined();
    carried.varianceFits = varianceForest_ != nullptr;
    carried.varianceTestFits = carried.varianceFits && hasTest;
    carried.forestReporting = forestReportingIsDefined();
    carried.splitProbabilities = forests_[reportedIndex].useDart;
    carried.logLikelihood = !combiner_ || combiner_->logLikelihoodIsDefined();
    carried.ordinalThresholds = response_->carriesOrdinalThresholds();
    return carried;
  }
  /// ResponseModel::installResidualDf, every row marked.
  void setResidualDf(double residualDf) {
    response_->markEveryRow();
    response_->installResidualDf(residualDf);
  }
  /// ResponseModel::installShape, every row marked.
  void setNegativeBinomialShape(double shape) {
    response_->markEveryRow();
    response_->installShape(shape);
  }
  /// GPGaussianLeaf::setLengthscales on the first forest; does nothing off a
  /// gp leaf.
  void setLeafLengthscales(const double* lengthscales) {
    if constexpr (L::hasFunctionParams)
      forests_[0].leaf.setLengthscales(lengthscales);
  }
  /// Installs DART's settings on the first forest (DartPrior::reconfigure),
  /// the split weights and the count of skipped updates kept. A held alpha
  /// takes \p stated's; a drawn one keeps the value in force, except that one
  /// drawn before restarts at a stated start other than the last one. Requires
  /// DART.
  void setDart(const DartPrior& stated) {
    DartPrior& dart = forests_[0].dart;
    double alpha = dart.alpha;
    if (!stated.updateAlpha ||
        (dart.updateAlpha && stated.alpha != options_.dart.alpha))
      alpha = stated.alpha;
    dart.reconfigure(stated);
    dart.alpha = alpha;
    options_.dart = stated;
  }
  /// Installs forest f's n x numColumns amplitude basis, ROW-major and COPIED;
  /// false, installing nothing, off a coupling that carries amplitudes or on a
  /// basis it refuses. The sole basis-mutation route; every multiplier, the
  /// per-forest reparameterization and the amplitude conditional re-read it on
  /// the next sweep.
  ///
  /// A swap moves the basis and nothing else: no scale, no sd in force, no
  /// coefficient, no tree and never the kind (dec-B452), so a numeric forest
  /// keeps the prior its column's scale gave it at creation. False, installing
  /// nothing, on a numeric forest handed other than one column, whose kind
  /// has no rule there. An installed basis marks every row.
  bool setForestBasis(std::size_t f, const double* values,
                      std::size_t numColumns) {
    if (!combiner_ ||
        (f < forestMap_.size() && forestMap_[f].kind == ForestKind::numeric &&
         numColumns != 1))
      return false;
    if (!combiner_->setForestBasis(f, values, numColumns)) return false;
    response_->markEveryRow();
    return true;
  }
  /// The size the options' leaf prior gives one forest, as a multiple of the
  /// map's anchor: a named sd, or its node scale over its k, at the chi prior's
  /// median where k is drawn, the size being monotone in k. A named sd under a
  /// drawn k is the scale of an inverse chi prior, sd = namedSd / chi, so its
  /// median is the scale over the chi's median, the chi prior's scale not
  /// entering. At the defaults under a drawn sigma that is the one forest of a
  /// single-forest chain's (singleForestDefaultSize). Read at creation, and at
  /// a restatement only as the number a statement equal to it resolves to.
  double leafPriorSize() const {
    FittingLeafPrior prior;
    prior.k = options_.k;
    prior.updateK = options_.updateK;
    prior.kHyperprior = options_.kHyperprior;
    prior.namedSd = options_.namedSd;
    return leafPriorSize(prior);
  }
  /// The size \p prior would give one forest, against the node scale
  /// creation set; nothing is read from the data.
  double leafPriorSize(const FittingLeafPrior& prior) const {
    if (std::isfinite(prior.namedSd))
      return prior.namedSd / forestSdUnit_ /
             (prior.updateK ? prior.kHyperprior.medianOfChi() : 1.0);
    const double k = prior.updateK ? prior.kHyperprior.median() : prior.k;
    return options_.nodeScale / k / nodeScaleAnchor_;
  }
  /// Forest f's leaf scale as the map derives it from the retained entry and
  /// anchor: the one expression the constructor and every restatement call,
  /// so a re-derivation from unchanged inputs is bitwise the constructed
  /// scale.
  double mapLeafScale(std::size_t f) const {
    const ForestMapEntry& entry = forestMap_[f].entry;
    double nodeScale = std::isfinite(entry.share)
                         ? options_.nodeScale * entry.nodeScaleFactor
                         : entry.nodeScale(nodeScaleAnchor_);
    return nodeScale / std::sqrt(static_cast<double>(forests_[f].numTrees));
  }
  /// Whether forest f shares the group's total (forestSharers).
  bool isSharer(std::size_t f) const {
    return f < forestMap_.size() && std::isfinite(forestMap_[f].entry.share);
  }
  /// The forests sharing one total, in index order, empty where none does or
  /// where the one that does keeps the map's held entry.
  const std::vector<std::size_t>& sharers() const { return sharers_; }
  /// Whether this chain's forest coupling permits the response-side conduit -
  /// setResponse and setOffset at updateScale = false, and setWeights, which
  /// has no scale to pin at all; false off any combiner, since a single-forest
  /// chain never consults it. The coupling's own answer is the whole answer:
  /// the family conjunct that used to stand beside it was there because
  /// setResponse handed the response forest 0's bare totals as though they
  /// were the combined location, so a latent family would have refreshed its
  /// latents against the prognostic forest alone. setResponse now passes
  /// combinedFits(), so the reason is removed rather than suppressed.
  bool supportsResponseMutation() const {
    return combiner_ && combiner_->supportsResponseMutation();
  }
  /// Whether this chain admits a caller-supplied per-forest weight. The
  /// setter's refusal and SamplerShape::supportsForestWeights both read this
  /// one predicate, so the advertised capability and the refusal cannot
  /// disagree.
  bool supportsForestWeights() const {
    return combiner_ != nullptr && combiner_->supportsForestWeights();
  }

  /// Whether this chain's response is a replaceable count matrix (the softmax
  /// coupling's). Distinct from supportsResponseMutation, whose contract is
  /// that the coupling re-derives everything from the chain's y and w: a
  /// counts-owning combiner names those out, so the two capabilities are
  /// independent and neither implies the other.
  bool supportsCountsMutation() const {
    return combiner_ != nullptr && combiner_->supportsCountsMutation();
  }

  /// Installs a BORROWED replacement count matrix (n x K, category-major) and
  /// its per-observation trials; false, installing nothing, when the coupling
  /// owns no counts. K is fixed at creation and n between whole-data
  /// replacements - every combiner buffer and every forest allocation is sized
  /// by them - so the host validates the shape and this swaps two pointers
  /// and recomposes the coupling's zero-trial rows into its effective mask,
  /// an O(n) pass. The trees carry over, fitted to the previous counts; the
  /// next sweep forms every per-forest response against the new ones. Every
  /// row is marked.
  bool setCounts(const int* counts, const int* trials) {
    if (!supportsCountsMutation()) return false;
    response_->markEveryRow();
    combiner_->setCounts(counts, trials);
    return true;
  }

  /// Whether the response is a binomial one, successes out of per-row trials.
  bool holdsTrials() const { return response_->trials() != nullptr; }
  /// A binomial response's trials times the weights, the counts its read-offs
  /// read each row at; null for every other response.
  const double* trialCounts() const {
    return trialCounts_.empty() ? nullptr : trialCounts_.data();
  }

  /// Installs a binomial response's BORROWED successes and trials, one per
  /// row; false, installing nothing, where the response holds no trials.
  /// Nothing is drawn: the response rebuilds its working response from the
  /// latents in force, and the next sweep draws them under the new trials
  /// first. The read-offs' counts follow; a linear leaf's statistics, which
  /// read the working weights, are rebuilt on next use. Every row is marked.
  bool setBinomialCounts(const double* successes, const double* trials) {
    if (!response_->setBinomialCounts(successes, trials)) return false;
    response_->markEveryRow();
    composeTrialCounts(trials, weights_, data_.numObservations, trialCounts_);
    if constexpr (L::hasVectorParams)
      forests_[0].leaf.invalidateStatistics();
    return true;
  }

  /// Installs a BORROWED n x K category offset (category-major, like the
  /// counts) on the coupling's linear predictor, or clears it at a null
  /// pointer; false, installing nothing, when the coupling owns no such
  /// predictor. K is fixed at creation and n between whole-data replacements,
  /// so the host validates the shape.
  ///
  /// The capability is the counts one: a coupling whose response is an n x K
  /// count matrix is exactly a coupling with an n x K linear predictor to
  /// shift, and the two halves arrived together. Should a coupling ever own one
  /// without the other, split the predicate then rather than pre-emptively -
  /// the field the bridge probes would have to split with it.
  ///
  /// This is NOT setOffset: that one goes to the response model, which adds it
  /// to every reported channel after the forests are combined. On a softmax
  /// coupling an offset only means anything before the blend, which is where
  /// this one lands. Every row is marked.
  bool setCategoryOffset(const double* offset) {
    if (!supportsCountsMutation()) return false;
    response_->markEveryRow();
    combiner_->setCategoryOffset(offset);
    return true;
  }

  /// Installs a BORROWED nTest x K test offset (category-major) on the reported
  /// test blend, or clears it at a null pointer; false, installing nothing,
  /// when the coupling owns no such blend. Sized to the CURRENT test store, so
  /// the host validates the shape and must not resize that store underneath it.
  ///
  /// The test fits enter no likelihood, so this shifts the reported test
  /// probabilities and nothing else - no draw, no working response, no train
  /// channel. It is not the train offset: the test rows are other rows, and
  /// only the caller knows their offsets.
  ///
  /// The capability is the counts one, as setCategoryOffset's is: what makes a
  /// per-category test shift meaningful is the softmax blend the coupling
  /// reports, and that arrived with the count response.
  bool setCategoryTestOffset(const double* offset) {
    if (!supportsCountsMutation()) return false;
    combiner_->setCategoryTestOffset(offset);
    return true;
  }

  /// Installs a BORROWED per-observation weight s on forest f, clearing it at a
  /// null pointer; returns false, installing nothing, when the coupling admits
  /// no such weight or f names no forest.
  ///
  /// s is a multiplicative PRECISION factor on forest f's own leaf
  /// conditionals, composing with the observation weight so that forest f's
  /// draws see w_i m_f^2 s_i. It does NOT remove the row from occupancy, from
  /// the combination (the row still receives m_f f_f(x_i)), or from the
  /// residual sigma degrees of freedom, which count positive OBSERVATION
  /// weights; s_i = 0 says only that row i carries no information about forest
  /// f, and its leaves stay well-defined prior draws. Nor does it reach forest
  /// f's empty-leaf veto, which counts members: forest f may hold a leaf whose
  /// every member has s_i = 0, which no likelihood term of that forest reaches
  /// and whose value is a draw from the prior.
  ///
  /// It is a WORKING precision under every family, which is what keeps it off
  /// the observation weight's family-specific meaning: by the time the
  /// per-forest response is formed a logistic chain's w is the Polya-Gamma
  /// omega_i and the caller's copy count has already been spent as that draw's
  /// shape, so this factor cannot move it. It reaches forest f's LEAF
  /// conditionals only - not the amplitude draw, which reads the response's
  /// own weights - so m_f and f_f, the two factors of one product, are drawn
  /// under two precision vectors.
  ///
  /// Two edges a consumer is misled without: at s_i = 0 with a nonzero
  /// multiplier only the WEIGHT is zeroed - the response stays the
  /// reparameterized residual r_i / m_f - so the reported-fit exactness an
  /// exactly zero multiplier buys does NOT follow this channel; and the weight
  /// lives on the chain rather than in the serialized state, so a pipeline that
  /// REBUILDS a sampler and restores its state silently drops the weight and
  /// draws a different model while the states still agree.
  bool setForestWeights(std::size_t f, const double* s) {
    if (!supportsForestWeights() || f >= forests_.size()) return false;
    if (forestWeights_.empty()) forestWeights_.assign(forests_.size(), nullptr);
    forestWeights_[f] = s;
    return true;
  }

  /// Forest f's leaf-prior calibration in response units. Total over forests
  /// and over leaf models: every leaf model carries the one scale field, and
  /// the transform is one virtual call, so there is no family switch here -
  /// the per-family units are a documentation table, not a branch. The
  /// authoritative reader of what is IN FORCE, which a re-anchoring channel
  /// (setResponse/setOffset at updateScale = true, setData) moves without
  /// touching the model's recorded intent.
  ForestCalibration forestCalibration(std::size_t f) const {
    // the one bounds check on this surface, because the reader has no refusal
    // channel of its own: a default-constructed calibration is what a host
    // turns into "no such forest", and the alternative is a read past the last
    // forest (setForestNamedSd answers the same question with false)
    if (f >= forests_.size()) return ForestCalibration{};
    const Forest<L, ResidT>& forest = forests_[f];
    ForestCalibration calibration;
    calibration.responseScale = response_->fitScale();
    calibration.responseShift = response_->fitShift();
    calibration.priorScale = forest.leaf.scale * priorScaleFactor(forest);
    calibration.k = forest.k;
    calibration.priorSd = calibration.priorScale / calibration.k;
    calibration.priorMean = calibration.responseShift;
    calibration.kHasHyperprior = forest.updateK;
    if (forest.updateK) calibration.kPriorScale = forest.kHyperprior.scale;
    calibration.namedSd = forest.namedSd;
    // the map's own decomposition, sized only by the K-forest constructor, so
    // every other sampler leaves these at their NaN
    if (f < forestMap_.size()) {
      const MapForest& mapped = forestMap_[f];
      calibration.kind = mapped.kind;
      calibration.amplitudeHeld = !mapped.entry.amplitudePrior.update;
      const ForestAmplitudePrior& prior = mapped.entry.amplitudePrior;
      bool scaleMixture = prior.mixtureScale > 0.0;
      double notMapped = std::numeric_limits<double>::quiet_NaN();
      calibration.amplitudePriorVariance =
        scaleMixture ? notMapped : prior.variance;
      calibration.amplitudePriorScale =
        scaleMixture ? prior.mixtureScale : notMapped;
      if (mapped.statement.updateAmplitude)
        calibration.amplitudeDf = mapped.statement.amplitudeDf;
      calibration.basisScale = mapped.basisScale;
      calibration.basisScaleFromAllRows = mapped.basisScaleFromAllRows;
      calibration.mapAnchor = nodeScaleAnchor_;
      calibration.mapUnit = forestSdUnit_;
      calibration.namedSd = mapped.statement.sd;
      // the stated number itself, never the quotient multiplied back
      calibration.mapSd =
        std::isnan(mapped.statement.sd)
          ? forestSdInForce(mapped.entry.sdMultiple, forestSdUnit_)
          : mapped.statement.sd;
      // a sharer's size is the group's leaf prior, not the map's: its sd in
      // force at the group's k, and the group's named sd
      if (std::isfinite(mapped.entry.share)) {
        calibration.share = mapped.entry.share;
        calibration.namedSd = forest.namedSd;
        calibration.mapSd = calibration.priorSd;
      }
      // the k that size is the group's at, on the scale it is relative to
      if (mapped.heldAtDefaultK) {
        calibration.share = 1.0;
        calibration.k = options_.k;
        calibration.priorScale *= options_.k;
      }
    }
    return calibration;
  }

  /// Names forest f's leaf-prior sd, response units: a fixed k becomes the
  /// data's scale over it and a drawn k's hyperprior takes that scale, the
  /// forest holding the sd so each is restated when the response's mapping
  /// moves (translateNamedSd). Touches nothing else - not a drawn k, which is
  /// state, not the leaf scale, the transform, sigma or the tree prior - and
  /// takes effect on the next sweep, reinterpreting no leaf value already
  /// drawn. False, writing nothing, when f names no forest or a combiner owns
  /// the calibration (BCF and multinomial derive both halves from their own
  /// maps). A write of the sd the forest holds is SKIPPED, which is what
  /// makes a write-back of the named sd inert.
  bool setForestNamedSd(std::size_t f, double namedSd) {
    if (f >= forests_.size() || combiner_ != nullptr) return false;
    Forest<L, ResidT>& forest = forests_[f];
    if (namedSd == forest.namedSd) return true;
    forest.namedSd = namedSd;
    translateNamedSd(forest);
    return true;
  }

  /// Restates forest f's fixed k, leaving its leaf scale, so the spread in
  /// force becomes leaf scale / k from the next sweep; k may be infinite. False,
  /// writing nothing, when f names no forest, the forest draws its k, or a
  /// calibration map pins it (every map forest's k is 1). Nothing caches k, so
  /// the write is the whole of it; an equal k is skipped.
  bool setForestFixedK(std::size_t f, double k) {
    if (f >= forests_.size() || forests_[f].updateK ||
        f < forestMap_.size())
      return false;
    if (k != forests_[f].k) forests_[f].k = k;
    return true;
  }

  /// States map forest f's sd, response units, as a creation stating it does:
  /// the map resolves the statement again (forestMapEntry, which divides by
  /// the unit), keeping its df, and the forest re-derives its leaf scale. No
  /// leaf, coefficient or auxiliary moves, and no prior on a coefficient does
  /// since none reads the sd. The forest is a stated one from then on.
  /// Where \p sd is the sd in force (ForestCalibration::mapSd) the prior does
  /// not move: no bit of it on a forest with a map entry to keep, and to
  /// rounding on a sharer, whose entry is re-derived, bitwise at a held k of
  /// 2 on a lone one.
  ///
  /// A sharer leaves the group for it, its k pinned as a stated forest's is:
  /// its entry is resolved again with no share, a held entry whose
  /// coefficient's prior is the one a sharer has, so the combiner is not
  /// written. The forests still sharing keep their shares, leaf scales and k;
  /// a group of one stays a group. Where the leaver drew the group's k first,
  /// the next sharer draws it. False, writing nothing, where
  /// takesForestMapSd does not hold.
  bool setForestMapSd(std::size_t f, double sd) {
    if (!takesForestMapSd(f, sd)) return false;
    MapForest& mapped = forestMap_[f];
    ForestStatement statement = mapped.statement;
    statement.sd = sd;
    statement.sdMultiple = std::numeric_limits<double>::quiet_NaN();
    ForestMapEntry entry = mapped.entry;
    // the sd in force keeps the multiple it has, which a fixture's own
    // multiple is not recovered from by the map; a sharer has none to keep
    const bool sharer = isSharer(f);
    if (sharer || sd != forestCalibration(f).mapSd)
      entry = forestMapEntry(statement, mapped.kind, forestSdUnit_,
                             leafPriorSize(), mapped.basisScale);
    mapped.statement = statement;
    mapped.entry = entry;
    mapped.heldAtDefaultK = false;
    if (sharer) {
      Forest<L, ResidT>& forest = forests_[f];
      forest.updateK = false;
      forest.k = 1.0;
      forest.namedSd = std::numeric_limits<double>::quiet_NaN();
      sharers_.erase(std::find(sharers_.begin(), sharers_.end(), f));
    }
    forests_[f].leaf.scale = mapLeafScale(f);
    return true;
  }

  /// Whether setForestMapSd can state \p sd on forest f: a map forest, an sd
  /// positive and finite, and a unit that is too.
  bool takesForestMapSd(std::size_t f, double sd) const {
    return f < forestMap_.size() && sd > 0.0 && std::isfinite(sd) &&
           forestSdUnit_ > 0.0 && std::isfinite(forestSdUnit_);
  }

  /// States map forest f's coefficient as a creation stating it does, from
  /// the next sweep: \p held holds it at its kind's value, otherwise \p df is
  /// what it is drawn from (ForestStatement::amplitudeDf; NaN on a forest
  /// with no basis holds it), and a finite \p sd is stated first as
  /// setForestMapSd states it, a sharer leaving its group. The statement is
  /// written before any entry is resolved, so every later write reads it.
  ///
  /// No leaf moves, and the trees' scale moves only where the fitting
  /// function's leaf prior gave it: a forest holding the whole of that prior,
  /// released, takes the size the prior gives (leafPriorSize), its k pinned
  /// at 1, off the k path; one stating a df and no sd, held again, is placed
  /// as creation places a lone sharer (resolveLoneSharer), a drawn k starting
  /// at the spread in force; the last forest left of a group, released,
  /// states its part in force as its sd, sqrt(share) times the prior's size,
  /// which a share set once keeps. Every other forest keeps its node factor.
  ///
  /// The combiner takes the new prior whole (ForestCombiner's
  /// setForestAmplitudePrior): a hold sets the block at once, a release
  /// leaves it to be drawn from where it stands, and a t's variance starts at
  /// the normal's where it did not mix before. Nothing is drawn. False,
  /// writing nothing, where takesForestCoefficientPrior does not hold.
  bool setForestCoefficientPrior(std::size_t f, bool held, double df,
                                 double sd) {
    if (!takesForestCoefficientPrior(f, held, df, sd)) return false;
    // a hold moves the coefficient, and with it every row's fit
    response_->markEveryRow();
    MapForest& mapped = forestMap_[f];
    const CoefficientRoute route =
      coefficientRoute(f, held, df, !std::isnan(sd));
    const double sdWas = forestCalibration(f).mapSd;
    if (route == CoefficientRoute::statePart)
      sd = std::sqrt(mapped.entry.share) * leafPriorSize() * forestSdUnit_;
    mapped.statement.updateAmplitude = !held;
    mapped.statement.amplitudeDf =
      held ? std::numeric_limits<double>::quiet_NaN() : df;
    if (!std::isnan(sd)) setForestMapSd(f, sd);
    switch (route) {
    case CoefficientRoute::joinLeafPrior:
      resolveLoneSharer(f, options_.k, sdWas);
      break;
    case CoefficientRoute::ownEntry:
    case CoefficientRoute::leaveLeafPrior:
    case CoefficientRoute::statePart:
      takeOwnEntry(f);
      break;
    default:
      break;
    }
    const ForestAmplitudePrior& prior = mapped.entry.amplitudePrior;
    double normalVariance = std::numeric_limits<double>::quiet_NaN();
    if (prior.update && prior.mixtureScale > 0.0) {
      ForestStatement normal = mapped.statement;
      normal.amplitudeDf = std::numeric_limits<double>::infinity();
      normalVariance = forestMapEntry(normal, mapped.kind, forestSdUnit_,
                                      leafPriorSize(), mapped.basisScale)
                         .amplitudePrior.variance;
    }
    combiner_->setForestAmplitudePrior(f, prior, mapped.kind, normalVariance);
    return true;
  }

  /// Whether setForestCoefficientPrior can write (\p held, \p df, \p sd) on
  /// forest f: a map forest; a df that is NaN, +inf or at least 1; an sd
  /// that is NaN or one setForestMapSd takes; a held block with a value for
  /// its kind; and, on a forest with no basis stating no sd and given none, a
  /// release only of a forest that is not one of two or more sharing a total,
  /// under a leaf prior with a positive finite size, and a hold of one
  /// stating a df only where no other forest takes the leaf prior.
  bool takesForestCoefficientPrior(std::size_t f, bool held, double df,
                                   double sd) const {
    if (!combiner_ || f >= forestMap_.size()) return false;
    if (!(std::isnan(df) || df >= 1.0)) return false;
    if (!std::isnan(sd) && !takesForestMapSd(f, sd)) return false;
    return coefficientRoute(f, held, df, !std::isnan(sd)) !=
           CoefficientRoute::refused;
  }

  /// Whether installFittingLeafPrior can write \p prior on this chain: a
  /// combining chain with one forest with no basis, or several of which one or
  /// more share the total. The one stating a coefficient's df takes its size
  /// from the prior, which must then give one that is positive and finite.
  bool takesFittingLeafPrior(const FittingLeafPrior& prior) const {
    std::size_t numCandidates = 0, candidate = 0;
    bool anyShares = false;
    for (std::size_t f = 0; f < forestMap_.size(); ++f) {
      if (forestMap_[f].kind != ForestKind::none) continue;
      ++numCandidates;
      candidate = f;
      anyShares = anyShares || isSharer(f) || forestMap_[f].heldAtDefaultK;
    }
    if (numCandidates == 1 &&
        !std::isnan(forestMap_[candidate].statement.amplitudeDf)) {
      double size = leafPriorSize(prior);
      return size > 0.0 && std::isfinite(size);
    }
    return numCandidates == 1 || (numCandidates > 1 && anyShares);
  }

  /// Installs the fitting function's leaf prior, which the chain's options
  /// then hold, on the forests it reaches, as creation under it would give
  /// them, from the next sweep. Where one forest has no basis it is the one
  /// reached, whatever it states: its sd statement is cleared and it is
  /// resolved again, so it shares the total alone, or keeps the map's held
  /// entry at a held k of the default, or, where it states a coefficient's
  /// df, takes its trees' scale from the prior's size (leafPriorSize), no k
  /// being drawn on it; no leaf, coefficient or auxiliary moves. Where several
  /// have none, the forests sharing the total take it and the rest keep their
  /// own; a lone one holding the whole total moves between the map's held
  /// entry and the group's k both ways, and one left of a group after the
  /// others stated their own sd keeps its share on the k path, the total
  /// reaching it at that share and not divided again. On a sharer a held k is written, a drawn k is not: from a held
  /// one it starts at the k in force (the spread in force, on a forest that
  /// stated its sd), and a named sd is stated against the prior scale. Each
  /// sharer keeps its own leaf scale. Requires takesFittingLeafPrior.
  void installFittingLeafPrior(const FittingLeafPrior& prior) {
    const double kWas = options_.k;
    options_.k = prior.k;
    options_.updateK = prior.updateK;
    options_.kHyperprior = prior.kHyperprior;
    options_.namedSd = prior.namedSd;
    std::vector<std::size_t> candidates;
    for (std::size_t f = 0; f < forestMap_.size(); ++f)
      if (forestMap_[f].kind == ForestKind::none) candidates.push_back(f);
    if (candidates.size() == 1) {
      std::size_t f = candidates.front();
      MapForest& mapped = forestMap_[f];
      const bool shared = isSharer(f);
      double kInForce = shared ? forests_[f].k : kWas;
      double sdWas = std::numeric_limits<double>::quiet_NaN();
      if (!shared && !mapped.heldAtDefaultK) sdWas = forestCalibration(f).mapSd;
      mapped.statement.sd = std::numeric_limits<double>::quiet_NaN();
      mapped.statement.sdMultiple = std::numeric_limits<double>::quiet_NaN();
      if (!std::isnan(mapped.statement.amplitudeDf)) {
        // its own coefficient, which the prior does not reach: the trees'
        // scale alone is resolved again, as creation resolves a df forest
        // stating no sd
        takeOwnEntry(f);
        return;
      }
      resolveLoneSharer(f, kInForce, sdWas);
      return;
    }
    std::vector<std::size_t> group = sharers_;
    if (group.empty())
      for (std::size_t f : candidates)
        if (forestMap_[f].heldAtDefaultK) group.push_back(f);
    // a lone sharer holding the whole total moves between the map's held
    // entry and the k path; one left of a group keeps its part on the k path
    if (group.size() == 1 && (!isSharer(group.front()) ||
                              forestMap_[group.front()].entry.share == 1.0)) {
      std::size_t f = group.front();
      resolveLoneSharer(f, isSharer(f) ? forests_[f].k : kWas,
                        std::numeric_limits<double>::quiet_NaN());
      return;
    }
    for (std::size_t f : group) writeSharedLeafPrior(forests_[f], forests_[f].k);
  }

  /// Whether map forest f takes its default scale from its column: a numeric
  /// forest that states neither an sd nor a multiple, by creation's predicate.
  bool restatesForestBasisScale(std::size_t f) const {
    return f < forestMap_.size() &&
           forestMap_[f].kind == ForestKind::numeric &&
           std::isnan(forestMap_[f].statement.sd) &&
           std::isnan(forestMap_[f].statement.sdMultiple);
  }

  /// Takes \p scale as numeric forest f's column scale, as creation takes the
  /// one it reads: the map resolves the forest's own default statement again
  /// (forestMapEntry) and its leaf scale is derived from the result
  /// (mapLeafScale), so a chain made on a column of that scale holds the same
  /// bits. The scale is then not one read from every row. No coefficient's
  /// prior reads the scale, so no amplitude prior moves; nor does a tree, a
  /// coefficient or another forest. False, writing
  /// nothing, where the forest does not take its default from its column
  /// (restatesForestBasisScale) and on a scale that is not positive and
  /// finite.
  bool restateForestBasisScale(std::size_t f, double scale) {
    if (!restatesForestBasisScale(f) || !(scale > 0.0) ||
        !std::isfinite(scale))
      return false;
    MapForest& mapped = forestMap_[f];
    ForestMapEntry entry =
      forestMapEntry(mapped.statement, mapped.kind, forestSdUnit_,
                     leafPriorSize(), scale);
    mapped.basisScale = scale;
    mapped.basisScaleFromAllRows = false;
    mapped.entry = entry;
    forests_[f].leaf.scale = mapLeafScale(f);
    return true;
  }

  /// The amplitude channel on the combining response. totalAmplitudes is the
  /// capability probe as well as the length - 0 off a chain whose forests carry
  /// none - numForestAmplitudes(f) is forest f's ragged width, and amplitudes
  /// writes the whole vector forest-major.
  std::size_t totalAmplitudes() const {
    return combiner_ ? combiner_->totalAmplitudes() : 0;
  }
  std::size_t numForestAmplitudes(std::size_t f) const {
    return combiner_ ? combiner_->numForestAmplitudes(f) : 0;
  }
  bool amplitudes(double* out) const {
    if (combiner_ == nullptr || combiner_->totalAmplitudes() == 0) return false;
    combiner_->amplitudes(out);
    return true;
  }
  /// The forest's constant-leaf function values on the internal scale (mu for
  /// forest 0, tau for forest 1); numObservations doubles.
  void forestTotalFits(std::size_t f, double* out) const {
    std::memcpy(out, forests_[f].totalFits.data(),
                data_.numObservations * sizeof(double));
  }

  /// The chain's combined per-observation location on the RESPONSE scale and
  /// WITHOUT the offset - fitScale * combinedFits + fitShift, numObservations
  /// doubles - which is what a draw's training fits report before the offset
  /// add (formReportedFits), and the quantity code running this sampler inside
  /// a larger sampler needs offset-free. False, writing nothing, on a coupling
  /// reporting more than one location (multinomial softmax): its channels are
  /// per-category probabilities rather than one additive location, so nothing
  /// offset-free is defined. This is the SOLE refusal site; the bridge maps
  /// false to its own message rather than re-testing the shape.
  ///
  /// Non-const by CHOICE, not by compulsion: the read refills the combiner's
  /// scratch buffer, so a const signature would lie about observable state.
  /// forestTotalFits can stay const only because it is a memcpy of a resident
  /// vector.
  bool fitsWithoutOffset(double* out) {
    if (numReportedLocations() > 1) return false;
    scaleAndShift(combinedFits(), data_.numObservations, response_->fitScale(),
                  response_->fitShift(), out);
    return true;
  }

  /// Forest f's per-predictor split usage, accumulated across its trees into
  /// out (numPredictors entries, zeroed here); the per-forest analog of the
  /// reported-forest variable-count channel storeSample records, addressing an
  /// arbitrary forest so a multi-forest model can report each forest's splits.
  void forestVariableCounts(std::size_t f, std::uint32_t* out) const {
    const Forest<L, ResidT>& forest = forests_[f];
    std::memset(out, 0, data_.numPredictors * sizeof(std::uint32_t));
    for (std::size_t t = 0; t < forest.numTrees; ++t)
      forest.trees[t].countVariableUses(out);
  }

  /// Between-run reconfiguration; the test-fit pool is rebuilt lazily to
  /// the new share of the budget on the next routing.
  void setNumThreads(size_t numThreads) { options_.numThreads = numThreads; }

  /// Called after the shared store's test data changes.
  void resizeTestStorage() {
    for (Forest<L, ResidT>& forest : forests_) {
      forest.totalTestFits.assign(data_.numTestObservations, 0.0);
      forest.currTestFits.resize(data_.numTestObservations);
      if constexpr (L::hasVectorParams || L::hasFunctionParams)
        forest.leaf.rebuildTestCovariates(data_);
    }
    if (varianceForest_)
      varianceForest_->combinedVarianceTest.assign(data_.numTestObservations,
                                                   1.0);
  }

  /// One run of (numBurnIn + numSamples) * numThin sweeps, recording the
  /// numSamples post-burn-in kept draws; results slots may be null to skip
  /// recording.
  /// Touches only chain state and the read-only store: safe to run chains
  /// concurrently as long as each has its own rng that never calls into R.
  /// progress, when non-null under verbose, receives one formatted line per
  /// printEvery kept iterations.
  /// Runs the chain, returning true if it stopped early because shouldCancel
  /// (polled once per sweep, called only on the thread that owns this chain),
  /// onSweep or onDraw asked it to. None of the three draws from the
  /// generator, and only onSweep changes state, through this chain's view, so
  /// a run with none set is bitwise identical to one without them.
  ///
  /// A normalized leaf's order count also polls shouldCancel, every few
  /// down-sets, and can stop the run in the middle of a sweep: the move puts
  /// its tree back at T0, and the fits are rebuilt from the trees, so the
  /// state is valid though the sweep's earlier trees keep their new draws. A
  /// cancel returns true. An allocation failure anywhere in a sweep is
  /// rethrown after settleAfterAllocationFailure has made the totals those
  /// of the trees. The sweep check's NonFiniteSweep (checkSweep) leaves with
  /// the chain as the sweep left it.
  ///
  /// A Polya-Gamma latent refresh polls it too, inside its draws, and stops
  /// the sweep there: the refresh opens the sweep, so no tree of it is drawn,
  /// the fits are the previous sweep's, and each latent is this sweep's draw
  /// or the previous one (a sampled negative-binomial shape's refresh put
  /// back whole, and on a sweep the collapsed rescaling move opened, the move
  /// and the refresh put back whole), a valid state of the chain (the
  /// response model says why);
  /// the rest of the sweep is skipped as a cancel between sweeps skips the
  /// whole of the next one. A
  /// multinomial glue draw stops the same way ahead of its forest's tree
  /// update, its latents being per-sweep scratch (the combiner says why).
  bool run(size_t numBurnIn, size_t numSamples, Results& results,
           ProgressSink* progress = nullptr, size_t chainIndex = 0,
           const std::function<bool()>* shouldCancel = nullptr,
           const SweepHook* onSweep = nullptr,
           const DrawHook* onDraw = nullptr) {
    // the cancel function lives in the caller's frame, so it is cleared on
    // every way out
    struct CancelScope {
      Chain& chain;
      ~CancelScope() { chain.setCancel(nullptr); }
    } scope{*this};
    setCancel(shouldCancel);
    clearRebuildMarks();
    try {
      return runSweeps(numBurnIn, numSamples, results, progress, chainIndex,
                       shouldCancel, onSweep, onDraw);
    } catch (const RefreshCanceled&) {
      // rows already redrawn carry new precisions, which the vector leaf's
      // cross-sweep U'WU cache is stated against; the draw's own invalidation
      // after the refresh was skipped
      if constexpr (L::hasVectorParams)
        if (response_->workingWeightsVaryPerSweep())
          for (Forest<L, ResidT>& forest : forests_)
            forest.leaf.invalidateStatistics();
      return true;
    } catch (const CountCanceled&) {
      rebuildTotalFitsFromTrees();
      return true;
    } catch (const std::bad_alloc&) {
      settleAfterAllocationFailure();
      throw;
    }
  }

  /// What an exception out of a sweep, a grow from the root, a prior tree
  /// draw, a state's install or a re-route over moved data leaves, made
  /// consistent without allocating, so the chain is the one its state
  /// describes. The mean tree in flight, whose structure an accepted move
  /// may have changed without its obs-to-leaf map, leaf table or fits
  /// following, keeps its structure and has its table cover its nodes,
  /// inside the room reserveForMove made, a new leaf at 0; a tree being
  /// regrown, installed or re-routed, or one whose table cannot cover it,
  /// goes back to a single leaf at 0. The tree's map is then rewritten from
  /// its partition and its fits from its table, the monotone leaf's block
  /// restarting at the all-equal zero. A variance tree being drawn,
  /// installed or re-routed goes back to a single factor of 1, and the
  /// variance surface is the product of the factors again. Under
  /// restUnreached_ every tree a rebuild of them all had not reached goes
  /// back to a single leaf too: after a mean tree, the rest of its forest,
  /// every later forest and every variance tree; after a variance tree, the
  /// later variance trees. Every forest's totalFits is then re-summed from
  /// its trees, and every row marked.
  void settleAfterAllocationFailure() noexcept {
    response_->markEveryRow();
    if (treeInFlight_ != noTreeInFlight) {
      size_t f = forestInFlight_;
      settleMeanTree(f, treeInFlight_, treeInFlightRegrown_);
      if (restUnreached_) {
        for (size_t t = treeInFlight_ + 1; t < forests_[f].numTrees; ++t)
          settleMeanTree(f, t, true);
        for (size_t g = f + 1; g < forests_.size(); ++g)
          for (size_t t = 0; t < forests_[g].numTrees; ++t)
            settleMeanTree(g, t, true);
        varianceTreeInFlight_ = 0;
      }
      treeInFlight_ = noTreeInFlight;
    }
    treeInFlightRegrown_ = false;
    if (varianceForest_ && varianceTreeInFlight_ != noTreeInFlight) {
      VarianceForest& vf = *varianceForest_;
      size_t n = data_.numObservations;
      size_t last = restUnreached_ ? vf.numTrees : varianceTreeInFlight_ + 1;
      for (size_t j = varianceTreeInFlight_; j < last; ++j) {
        vf.trees[j].initialize(vf.indexBuffer.data() + j * n, n);
        misc_setVectorToConstant(vf.factorByTree.data() + j * n, n, 1.0);
      }
      for (size_t i = 0; i < n; ++i) {
        double product = 1.0;
        for (size_t k = 0; k < vf.numTrees; ++k)
          product *= vf.factorByTree[k * n + i];
        vf.combinedVariance[i] = product;
      }
    }
    varianceTreeInFlight_ = noTreeInFlight;
    restUnreached_ = false;
    rebuildTotalFitsFromTrees();
  }

  /// settleAfterAllocationFailure's step for forest f's tree t, \p reset
  /// sending it back to a single leaf at 0 and \p restartMonotone sending
  /// the monotone leaf's block back to the all-equal zero.
  void settleMeanTree(size_t f, size_t t, bool reset,
                      bool restartMonotone = true) noexcept {
    size_t n = data_.numObservations;
    Forest<L, ResidT>& forest = forests_[f];
    Tree& tree = forest.trees[t];
    size_t stride = 1;
    std::vector<double>* table = nullptr;
    if constexpr (leafIsConstant) {
      table = &forest.muByTree[t];
    } else if constexpr (L::hasVectorParams) {
      table = &forest.paramsByTree[t];
      stride = forest.leaf.numParams();
    }
    reset = reset || (table != nullptr &&
                      table->capacity() < tree.nodes.size() * stride);
    if (reset) tree.initialize(forest.indexBuffer.data() + t * n, n);
    if (table != nullptr) {
      if (table->size() < tree.nodes.size() * stride)
        table->resize(tree.nodes.size() * stride, 0.0);
      if (reset) std::fill(table->begin(), table->begin() + stride, 0.0);
    }
    if constexpr (leafIsConstant) {
      if constexpr (TreeDrawLeafModel<L>)
        if (restartMonotone) std::fill(table->begin(), table->end(), 0.0);
      writeLeafOfBelow(tree, 0, forest.leafOf.data() + t * n);
      forest.leafOfStale[t] = 0;
    } else if constexpr (L::hasVectorParams) {
      writeParameterFitsBelow(forest, tree, 0, table->data(),
                              forest.treeFits.data() + t * n);
    } else {
      if (reset) misc_setVectorToConstant(forest.treeFits.data() + t * n,
                                          n, 0.0);
    }
  }

  /// What an exception out of a transaction's re-route leaves where the
  /// store is not put back, made consistent without allocating: every mean
  /// tree, re-routed against the store first when \p reroute, keeps its
  /// structure and leaf values, its map and fits rewritten from its
  /// partition and the leaf's covariates gathered again; every variance
  /// tree, whose factors a re-route leaves behind its rows, goes back to a
  /// single factor of 1 when \p resetVariance; and the totals are re-summed.
  void settleEveryTreeInPlace(bool reroute, bool resetVariance = true) noexcept {
    clearRebuildMarks();
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      if constexpr (L::hasVectorParams || L::hasFunctionParams)
        forest.leaf.regatherTrainingCovariates(data_);
      for (size_t t = 0; t < forest.numTrees; ++t) {
        if (reroute) forest.trees[t].repartitionSubtree(data_, 0);
        settleMeanTree(f, t, false, false);
      }
    }
    if (varianceForest_ && resetVariance) markVarianceRebuildAt(0);
    settleAfterAllocationFailure();
  }

  /// Marks forest f's tree t as the one a rebuild of every tree, in order,
  /// is at, so a throw sends it and every tree after it back to a single
  /// leaf (settleAfterAllocationFailure).
  void markRebuildAt(size_t f, size_t t) noexcept {
    forestInFlight_ = f;
    treeInFlight_ = t;
    treeInFlightRegrown_ = true;
    restUnreached_ = true;
  }
  /// markRebuildAt for variance tree j.
  void markVarianceRebuildAt(size_t j) noexcept {
    treeInFlight_ = noTreeInFlight;
    treeInFlightRegrown_ = false;
    varianceTreeInFlight_ = j;
    restUnreached_ = true;
  }
  /// Clears a rebuild's marks once every tree is through.
  void clearRebuildMarks() noexcept {
    treeInFlight_ = noTreeInFlight;
    treeInFlightRegrown_ = false;
    varianceTreeInFlight_ = noTreeInFlight;
    restUnreached_ = false;
  }

  /// Every tree of every forest, the variance forest's included, back to a
  /// single leaf, the leaf covariates gathered again from the store and the
  /// totals re-summed: what a chain a rebuild over moved data never reached
  /// gets when a throw stops the rebuild in an earlier chain. The store must
  /// hold the row count the chain is sized for. Allocates nothing.
  void resetEveryTree() noexcept {
    if (forests_.empty()) return;
    if constexpr (L::hasVectorParams || L::hasFunctionParams)
      for (Forest<L, ResidT>& forest : forests_)
        forest.leaf.regatherTrainingCovariates(data_);
    markRebuildAt(0, 0);
    settleAfterAllocationFailure();
  }

  /// Points every member row of node \p i's subtree at its bottom, read from
  /// the partition alone, so it allocates nothing.
  static void writeLeafOfBelow(const Tree& tree, int32_t i,
                               std::uint32_t* leafOf) noexcept {
    const Node& node(tree.at(i));
    if (node.isBottom()) {
      for (size_t m = node.begin; m < node.end; ++m)
        leafOf[tree.indices[m]] = static_cast<std::uint32_t>(i);
      return;
    }
    writeLeafOfBelow(tree, node.leftChild, leafOf);
    writeLeafOfBelow(tree, node.leftChild + 1, leafOf);
  }

  /// setTreeFitsFromParameterBlocks for node \p i's subtree, read from the
  /// partition alone, so it allocates nothing.
  void writeParameterFitsBelow(const Forest<L, ResidT>& forest,
                               const Tree& tree, int32_t i,
                               const double* paramByNode,
                               double* treeFits) const noexcept {
    if constexpr (L::hasVectorParams) {
      const Node& node(tree.at(i));
      if (node.isBottom()) {
        const double* params =
          paramByNode + static_cast<size_t>(i) * forest.leaf.numParams();
        for (size_t m = node.begin; m < node.end; ++m) {
          size_t obs = tree.indices[m];
          treeFits[obs] = forest.leaf.fitForObservation(params, obs);
        }
        return;
      }
      writeParameterFitsBelow(forest, tree, node.leftChild, paramByNode,
                              treeFits);
      writeParameterFitsBelow(forest, tree, node.leftChild + 1, paramByNode,
                              treeFits);
    } else {
      (void) forest; (void) tree; (void) i; (void) paramByNode;
      (void) treeFits;
    }
  }

  /// Room, ahead of tree t's move, for the one child pair a birth adds, in
  /// the tree's nodes, its leaf table and the scratch its leaves are listed
  /// in, and for the pair a rejected birth or an accepted death frees, so
  /// that nothing from an accepted move to the end of the tree's draw
  /// reallocates any of them, nor a move's undo. A vector grows at least geometrically, so the
  /// check costs a compare where the room is there.
  void reserveForMove(Forest<L, ResidT>& forest, size_t t) {
    Tree& tree(forest.trees[t]);
    size_t numNodes = tree.nodes.size() + 2;
    reserveAtLeast(tree.nodes, numNodes);
    reserveAtLeast(tree.bottomScratch, numNodes);
    tree.reserveReleasedPair();
    if constexpr (leafIsConstant)
      reserveAtLeast(forest.muByTree[t], numNodes);
    else if constexpr (L::hasVectorParams)
      reserveAtLeast(forest.paramsByTree[t],
                     numNodes * forest.leaf.numParams());
  }
  template <typename T>
  static void reserveAtLeast(std::vector<T>& vector, size_t size) {
    if (vector.capacity() < size)
      vector.reserve(std::max(size, 2 * vector.capacity()));
  }

  /// Installs the run's cancel function where a sweep polls it inside a
  /// block - a normalized leaf's order count for the whole run, and the
  /// response's latent refresh and a combiner's glue draw only while the
  /// sweep itself draws them (armRefreshCancel); null clears it.
  void setCancel(const std::function<bool()>* cancel) {
    refreshCancel_ = cancel;
    armRefreshCancel(false);
    if constexpr (NormalizedLeafModel<L>)
      for (Forest<L, ResidT>& forest : forests_)
        forest.leaf.setCountCancel(cancel);
  }

  /// Arms or disarms the refresh poll. It is armed only around the sweep's
  /// own Polya-Gamma draws, which Chain::run catches the stop of: the same
  /// draws reached from a host hook's setResponse or setWeights mid-run have
  /// no catch between them and the host's frames, and must not throw.
  void armRefreshCancel(bool armed) {
    const std::function<bool()>* cancel = armed ? refreshCancel_ : nullptr;
    response_->setRefreshCancel(cancel);
    if (combiner_) combiner_->setRefreshCancel(cancel);
  }

  /// The family's augmentation draw (the ordinal cutpoints then z, the
  /// negative-binomial shape then omega, the Student-t lambda then nu, ...)
  /// against the combined fits, sigma and glue as they stand, and the vector
  /// leaf's U'WU cache dropped where the draw moves the weights it is stated
  /// against. The fits are formed only for a family that holds latents; one
  /// that holds none draws nothing here (the multinomial draws its own inside
  /// the tree loop). polled arms the run's cancel for the draw alone. A
  /// completed draw clears the response's marksSet(), so what the sweep
  /// itself marked does not read as a change at the next sweep's start.
  void drawAugmentation(bool polled) {
    if (response_->latents() != nullptr) {
      const double* fits = combinedFits();
      if (polled) armRefreshCancel(true);
      response_->refreshLatents(rng_, fits, sigma_);
      if (polled) armRefreshCancel(false);
    }
    if constexpr (L::hasVectorParams)
      if (response_->workingWeightsVaryPerSweep())
        for (Forest<L, ResidT>& forest : forests_)
          forest.leaf.invalidateStatistics();
    response_->clearMarksSet();
    hasDrawnLatents_ = true;
    if (latentHistory_ == LatentHistory::undrawn)
      latentHistory_ = LatentHistory::unchanged;
  }

  /// latentHistory_ with a change made since the last sweep counted: what the
  /// next sweep acts on, and what a state records.
  LatentHistory latentHistoryNow() const {
    return latentHistory_ == LatentHistory::unchanged &&
        response_->marksSet() ? LatentHistory::changed : latentHistory_;
  }

  /// SamplerOptions::freshLatentsAfterChange, at a sweep's start: a row
  /// marked since the last augmentation draw, once there has been one, is a
  /// change between sweeps, and from the first such change on every row is
  /// marked ahead of every sweep while the setting is on. Called before
  /// anything the sweep marks itself (the collapsed rescaling move); a family
  /// without Polya-Gamma latents has no step to turn off.
  void markRowsAfterChange() {
    if (!holdsPolyaGammaLatents()) return;
    latentHistory_ = latentHistoryNow();
    if (latentHistory_ == LatentHistory::changed &&
        options_.freshLatentsAfterChange)
      response_->markEveryRow();
  }

  /// Turns SamplerOptions::freshLatentsAfterChange on or off for the sweeps
  /// to come; a change already made counts once it is on again.
  void setFreshLatentsAfterChange(bool fresh) {
    options_.freshLatentsAfterChange = fresh;
  }

  /// Whether the response holds Polya-Gamma latents (logistic and nbinom).
  bool holdsPolyaGammaLatents() const {
    return response_->polyaGammaRows() != nullptr;
  }

  /// How this chain's Polya-Gamma rows were drawn since it started; zeros for
  /// a family without such latents.
  LatentStepCounts latentStepCounts() const {
    const PolyaGammaRows* rows = response_->polyaGammaRows();
    return rows != nullptr ? rows->counts() : LatentStepCounts{};
  }

  /// Forces the method every Polya-Gamma row of this chain is drawn by, or
  /// restores the rule; nothing for a family without such latents.
  void setLatentMethod(LatentMethod method) {
    if (PolyaGammaRows* rows = response_->polyaGammaRows())
      rows->setMethod(method);
  }

  /// PolyaGammaRows::setTestSettings on this chain's rows; nothing for a
  /// family without such latents.
  void setLatentTestSettings(const LatentTestSettings& settings) {
    if (PolyaGammaRows* rows = response_->polyaGammaRows())
      rows->setTestSettings(settings);
  }

  /// This chain's slow-count tally since its last run began, summed over
  /// its forests; empty off a normalized leaf.
  SlowCountTally slowCountTally() const {
    SlowCountTally total;
    if constexpr (NormalizedLeafModel<L>)
      for (const Forest<L, ResidT>& forest : forests_)
        total.add(forest.leaf.slowCountTally());
    return total;
  }
  void resetSlowCountTally() {
    if constexpr (NormalizedLeafModel<L>)
      for (Forest<L, ResidT>& forest : forests_)
        forest.leaf.resetSlowCountTally();
  }

  /// Whether a sweep of the current or last run left a forest's k with no
  /// finite draw while its leaves were counted: under a k prior of infinite
  /// scale, every leaf exactly 0 (ChiKHyperprior::hasNoFiniteDraw). The df is
  /// that forest's prior's, read only where kDiverged holds.
  bool kDiverged() const { return kDiverged_; }
  double kDivergedDf() const { return kDivergedDf_; }
  void clearKDivergence() { kDiverged_ = false; }

  /// Each forest's k prior as a sweep reads it, appended to \p out in forest
  /// order: whether k is drawn, and the df and scale it is drawn under.
  void appendKPriors(std::vector<KPriorInForce>& out) const {
    for (const Forest<L, ResidT>& forest : forests_)
      out.push_back(KPriorInForce{forest.updateK,
                                  forest.kHyperprior.degreesOfFreedom,
                                  forest.kHyperprior.scale});
  }

  /// totalFits of every forest re-summed from its trees' cached fits, in
  /// tree order - a constant leaf's through its obs-to-leaf map, a vector or
  /// function leaf's from its dense slab - which leaves the state a sweep
  /// stopped part way consistent. The running residual needs nothing, since
  /// each sweep's first roll rewrites it whole from totalFits, and the test
  /// totals are rebuilt by every recorded sweep before they are read.
  void rebuildTotalFitsFromTrees() noexcept {
    for (Forest<L, ResidT>& forest : forests_) {
      if constexpr (leafIsConstant) {
        rebuildForestTotalFits(forest);
      } else {
        forest.totalFitsScale = 1.0;
        const size_t n = data_.numObservations;
        double* __restrict total = forest.totalFits.data();
        std::fill(total, total + n, 0.0);
        for (size_t t = 0; t < forest.numTrees; ++t) {
          const double* __restrict fits = forest.treeFits.data() + t * n;
          for (size_t i = 0; i < n; ++i) total[i] += fits[i];
        }
      }
    }
  }

  /// One constant-leaf forest's totalFits re-summed in tree order,
  /// ((0 + mu_0) + mu_1) + ..., per row, which clears any factor a
  /// multiplicative transform applied in place. Four trees are added per pass
  /// over the rows, which keeps that order exactly and reads and writes the
  /// total a quarter as often.
  void rebuildForestTotalFits(Forest<L, ResidT>& forest) {
    if constexpr (leafIsConstant) {
      forest.totalFitsScale = 1.0;
      const size_t n = data_.numObservations;
      double* __restrict total = forest.totalFits.data();
      std::fill(total, total + n, 0.0);
      const std::uint32_t* leafOf = forest.leafOf.data();
      size_t t = 0;
      for ( ; t + 4 <= forest.numTrees; t += 4) {
        const double* __restrict mu0 = forest.muByTree[t].data();
        const double* __restrict mu1 = forest.muByTree[t + 1].data();
        const double* __restrict mu2 = forest.muByTree[t + 2].data();
        const double* __restrict mu3 = forest.muByTree[t + 3].data();
        const std::uint32_t* __restrict leaf0 = leafOf + t * n;
        const std::uint32_t* __restrict leaf1 = leaf0 + n;
        const std::uint32_t* __restrict leaf2 = leaf1 + n;
        const std::uint32_t* __restrict leaf3 = leaf2 + n;
        for (size_t i = 0; i < n; ++i)
          total[i] = (((total[i] + mu0[leaf0[i]]) + mu1[leaf1[i]]) +
                      mu2[leaf2[i]]) + mu3[leaf3[i]];
      }
      for ( ; t < forest.numTrees; ++t) {
        const double* __restrict mu = forest.muByTree[t].data();
        const std::uint32_t* __restrict leaf = leafOf + t * n;
        for (size_t i = 0; i < n; ++i) total[i] += mu[leaf[i]];
      }
    }
  }

  bool runSweeps(size_t numBurnIn, size_t numSamples, Results& results,
                 ProgressSink* progress, size_t chainIndex,
                 const std::function<bool()>* shouldCancel,
                 const SweepHook* onSweep, const DrawHook* onDraw) {
    size_t n = data_.numObservations;
    size_t numThin = options_.numThin;

    size_t totalIterations = (numBurnIn + numSamples) * numThin;
    for (size_t iteration = 0; iteration < totalIterations; ++iteration) {
      // cooperative cancellation: stop between sweeps so no draw is left
      // half-applied. The results filled so far are discarded by the caller.
      if (shouldCancel != nullptr && (*shouldCancel)()) return true;
      // the host's conditioning hook fires unthrottled before the sweep it
      // conditions; nonzero stops as shouldCancel does
      if (onSweep != nullptr &&
          onSweep->fn(onSweep->context, *this, chainIndex, iteration,
                      iteration / numThin < numBurnIn) != 0)
        return true;

      bool record = (iteration + 1) % numThin == 0 &&
                    iteration / numThin >= numBurnIn;
      size_t sampleNum = record ? iteration / numThin - numBurnIn : 0;
      // the test rows are predicted only for a draw that stores them or shows
      // them to an observer, whose named channels Sampler::run has given
      // buffers by now; a coupling with no test surface predicts none
      const bool predictTest = record && data_.numTestObservations > 0 &&
                               results.testFits != nullptr &&
                               testFitsAreDefined();
      const bool predictVarianceTest = record &&
                                       data_.numTestObservations > 0 &&
                                       results.varianceTestFits != nullptr;
      // counted before the sweep's first draw, so a sweep that stops part way
      // counts the ring slot it may have begun to overwrite
      if (record && savedTreeCapacity() > 0) keptDrawsThisRun_ = sampleNum + 1;

      if (options_.verbose && progress != nullptr &&
          (iteration + 1) % numThin == 0 &&
          (iteration / numThin + 1) % options_.printEvery == 0) {
        char line[128];
        if (options_.numChains > 1) {
          std::snprintf(line, sizeof(line),
                        "[%lu] iteration: %lu (of %lu)\n",
                        static_cast<unsigned long>(chainIndex + 1),
                        static_cast<unsigned long>(iteration + 1),
                        static_cast<unsigned long>(totalIterations));
        } else {
          std::snprintf(line, sizeof(line), "iteration: %lu (of %lu)\n",
                        static_cast<unsigned long>(iteration + 1),
                        static_cast<unsigned long>(totalIterations));
        }
        progress->report(line);
      }

      // the collapsed rescaling move, after the hook and ahead of the
      // augmentation draw: it reads the fits, the response, the offset, the
      // counts and the mask in force and never a latent, and the draw below,
      // at the scaled fits, draws the latents from their conditional, which
      // completes it: the move marks every row, so none is stepped from a
      // latent it drew with the latents integrated out. A cancel or a forced
      // draw's refusal inside that draw puts the move back with it, so a
      // stopped run never leaves the leaves scaled against latents drawn at
      // the fits before it. It declines before any generator call wherever
      // it does not apply.
      markRowsAfterChange();
      const bool rescaled = maybeDrawCollapsedRescale();
      if (rescaled) response_->markEveryRow();
      // the augmentation draw follows, after the hook and before anything
      // reads a latent, so a change made between sweeps or inside the hook
      // reaches the trees this sweep fits: drawn after the trees, they would
      // fit values drawn before it, exact only for an outer step that
      // conditions on them
      try {
        drawAugmentation(true);
      } catch (...) {
        if (rescaled) undoCollapsedRescale();
        // what this sweep marked is no change between sweeps
        response_->clearMarksSet();
        throw;
      }
      // the working pointers are read after it every sweep, since a setter in
      // the hook can change which buffer the family serves (a mask installed)
      double* y = response_->workingResponse();
      // per-sweep precisions: user weights for gaussian, the Polya-Gamma
      // draws just made for logistic
      const double* weights = response_->workingWeights();

      // heteroscedastic: the mean forest backfits against precisions divided by
      // the current variance surface, w_i^mean = user_w_i / s^2(x_i), with the
      // global sigma fixed at 1 (the variance forest IS the residual variance).
      // Homoscedastic skips this and the mean sweep sees the shared weights.
      // The glue draw after the trees still reads the working weights.
      const double* treeWeights = weights;
      if (varianceForest_) {
        formMeanWeights();
        treeWeights = meanWeights_.data();
      }

      // each forest's structural mixture, read ONCE per forest per sweep: it
      // is what the automatic level step below and the tree loop's frozen
      // skip each decide on, and setModel can move it between sweeps, so the
      // two must read the same sweep's mixture and not read it twice.
      structureFrozenByForest_.resize(forests_.size());
      for (size_t f = 0; f < forests_.size(); ++f) {
        const Forest<L, ResidT>& forest = forests_[f];
        structureFrozenByForest_[f] = structureIsFrozen(
          forest.birthOrDeathProbability, forest.swapProbability,
          forest.changeProbability, forest.perturbProbability,
          forest.ruleGibbsProbability);
      }

      // the level-fiber draw, ahead of the forest loop and so ahead of every
      // channel the sweep writes: kSumSquaredParams is zeroed below and
      // re-accumulated against the shifted leaves, the roll rebuilds tree 0's
      // residual from totalFits (which the zero-sum shift leaves correct), and
      // any keepTrees record is flattened after the shift rather than around
      // it. Per forest, each forest's own shift leaving its own fits invariant
      // whatever multiplier a combiner applies, each forest under its own mode
      // and, automatic, deciding on its own mixture. Guarded here, before any
      // generator call, so a forest that skips consumes nothing.
      for (size_t f = 0; f < forests_.size(); ++f) {
        const LevelGibbsMode mode = forests_[f].levelGibbs;
        if (mode == LevelGibbsMode::on ||
            (mode == LevelGibbsMode::automatic && structureFrozenByForest_[f]))
          drawLevelShift(forests_[f]);
      }

      // the probit rescaling step, after the level step and so equally ahead
      // of every channel the sweep writes: k, the leaves the test fits and
      // saved trees read, and totalFits, which it scales or re-derives before
      // the roll reads it. It declines before any generator call wherever it
      // does not apply.
      drawForestRescale();

      for (size_t f = 0; f < forests_.size(); ++f) {
        Forest<L, ResidT>& forest = forests_[f];
        // single-forest samplers backfit against the shared working response
        // and weights unchanged; a BCF forest sees its residual net of the
        // other forest's scaled contribution, divided by its own multiplier
        const double* forestY = y;
        const double* forestWeights = treeWeights;
        if (combiner_) {
          // the interleaved coupling draws forest f's latents against the
          // current margins here, immediately before formForestResponse reads
          // them (a no-op for BCF); base no-op keeps every additive path bitwise
          armRefreshCancel(true);
          combiner_->drawForestGlue(f, rng_, forests_);
          armRefreshCancel(false);
          ForestResponse fr = combiner_->formForestResponse(f, forests_, y,
                                                            treeWeights);
          forestY = fr.response;
          forestWeights = composeForestWeights(f, fr.weights);
        }
#ifndef NDEBUG
        noteForestResponseScale(f, forestY);
#endif
        MoveContext ctx{data_,
                        forest.treePrior,
                        forest.birthOrDeathProbability,
                        forest.swapProbability,
                        forest.perturbProbability,
                        forest.ruleGibbsProbability,
                        forest.birthProbability,
                        forestWeights,
                        forest.k,
                        forest.scratch};
        ctx.perturbWidth = forest.perturbWidth;
        // an all-zero mixture freezes the structures: no move is proposed and
        // no draw is taken for one, so the leaf, sigma and latent draws below
        // sit at the stream positions they would under any other sweep. Read
        // above the level step, ahead of the tree loop, so every mixture that
        // DOES propose keeps its draw sequence exactly.
        const bool structureFrozen = structureFrozenByForest_[f] != 0;

        forest.kSumSquaredParams = 0.0;
        forest.kNumLeaves = 0.0;
        // the sweep check reads this sweep's linear-leaf draws alone
        if constexpr (L::hasVectorParams) forest.leaf.clearInaccurateLeaves();

        if (predictTest)
          misc_setVectorToConstant(forest.totalTestFits.data(),
                                   data_.numTestObservations, 0.0);

        // treeY carries a running residual across the sweep: entering tree
        // t's body it holds y minus every other tree's current fits (new for
        // trees already drawn, old for the rest) - exactly the residual tree
        // t owns - so the draw can overwrite the slab in place. One fused
        // pass per tree retires the previous tree's new fits and admits this
        // tree's old ones; totalFits is stale until rebuilt after the loop.
        for (size_t t = 0; t < forest.numTrees; ++t) {
          // the tree's group scale under blocks() of unequal counts, for its
          // moves and its draw
          TreeLeafScale<L, ResidT> treeScale(forest, t);
          double* treeFits = nullptr;
          if constexpr (!leafIsConstant)
            treeFits = forest.treeFits.data() + t * n;

          // the roll and the node-average suffstat go in one obs-order pass
          // where the fusion is eligible; everywhere else the stock pair runs
          if (!rollAndSetNodeAveragesFused(forest, t, forestY, forestWeights)) {
            rollTreeResidual(forest, t, forestY);

            // constant-leaf node means, recomputed against this sweep's residual
            if constexpr (leafTracksNodeAverages)
              forest.trees[t].setNodeAverages(forest.treeY.data(),
                                              forestWeights);
          }

          bool stepTaken = false;
          StepType stepType = StepType::change;
          int32_t changedNode = invalidNode;
          // an allocation failure from here to the end of the tree's draw
          // is settled for this tree (settleAfterAllocationFailure)
          forestInFlight_ = f;
          treeInFlight_ = t;
          if (!structureFrozen) {
            reserveForMove(forest, t);
            // move-census scaffolding: the record's location, nothing else
            BARTCORE_CENSUS_LOCATION(static_cast<long>(iteration),
                                     static_cast<int>(f), static_cast<int>(t));
            // hand a constrained-conjugate leaf its persistent mu block so a
            // branch score can read frozen neighbor values; compiled out for
            // the conjugate leaves, which read no leaf parameters
            if constexpr (leafIsConstant && ParamScoringLeafModel<L>)
              ctx.leafParams = forest.muByTree[t].data();
            metropolisJumpForTree(ctx, forest.leaf, rng_, forest.trees[t],
                                  forest.treeY.data(), sigma_, &stepTaken,
                                  &stepType, &changedNode);
            // move-census scaffolding: the settled shape, nothing else
            BARTCORE_CENSUS_TREE(forest.trees[t]);
            // accepted changes and deaths strand pooled mask words; no rule
            // copies are live here, so this is a safe point to reclaim them
            if (data_.hasPooledCategorical)
              forest.trees[t].compactMaskPoolIfNeeded(data_);
          }

          // leafOf catches up with the settled move: rejections restore the
          // partition exactly and write nothing, an accepted move patches only
          // its repartitioned subtree, and a tree marked stale (wholesale
          // structure reset with fits left cached) rebuilds in full
          if constexpr (leafIsConstant) {
            bool wasStale = forest.leafOfStale[t] != 0;
            if (wasStale) {
              rebuildLeafOf(forest, t);
            } else if (stepTaken) {
              updateLeafOfBelow(forest, t, changedNode);
            }
            // the constrained leaf reads muByTree through the move phase (frozen
            // neighbors) and its draw updates the surviving block in place, so it
            // must stay sized and feasible across an accepted birth/death rather
            // than be zeroed and refilled. A birth draws its two children and a
            // death its merged leaf from their exact constrained conditionals;
            // the draw then redraws every leaf.
            if constexpr (TreeDrawLeafModel<L>)
              maintainMonotoneLeafStore(forest, t, wasStale, stepTaken, stepType,
                                        changedNode);
          }

          // the draw writes this tree's new leaf values: the constant leaf's mu
          // table, or the dense slab
          sampleParametersAndSetFits(forest, t, treeFits, predictTest);
          treeInFlight_ = noTreeInFlight;

          // flatten while the freshly drawn parameters are live
          if (record && forest.savedTreeCapacity > 0)
            storeSavedTreeRecord(
              forest, t,
              (forest.savedSlotBase + sampleNum) % forest.savedTreeCapacity,
              treeFits);

          if (predictTest)
            misc_addVectorsInPlace(forest.currTestFits.data(),
                                   data_.numTestObservations,
                                   forest.totalTestFits.data());
        }

        // rebuild the running total for the latent/sigma updates and recording;
        // the last tree's new fits retire here instead of in a pass of their own
        finalizeTotalFits(forest, forestY);
      }

      // a single forest reports its own fits; BCF the a mu + b_z tau blend,
      // formed again against the trees just drawn: the draw's pointer above
      // aliases the same combiner scratch and held the pre-tree blend. Formed
      // only for the sigma draw and the variance forest, which read it; the
      // check forms the fits a draw reports itself
      const double* combined =
        sigmaIsFixed_ && !varianceForest_ ? nullptr : combinedFits();

      if (!sigmaIsFixed_)
        sigma_ = response_->drawSigma(rng_, combined, sigma_);

      if (combiner_) {
        combiner_->drawGlue(rng_, sigma_, y, weights, forests_);
        combiner_->afterCombine(forests_, record, sampleNum, rng_);
      }

      // heteroscedastic: after the mean forest settles (sigma stays fixed at 1),
      // backfit the variance forest against the mean residual and refresh the
      // combined s^2(x) that next sweep's mean weights divide by.
      if (varianceForest_) {
        sweepVarianceForest(y, combined);
        if (predictVarianceTest) refreshVarianceTestFits();
        if (record && varianceForest_->savedTreeCapacity > 0)
          storeVarianceSavedTrees(sampleNum);
      }

      // every value the sweep draws but k and the DART weights is settled,
      // k's statistic included, and nothing of the sweep is stored or shown
      checkSweep(chainIndex, ++sweepCount_, false);

      for (std::size_t f = 0; f < forests_.size(); ++f) {
        Forest<L, ResidT>& forest = forests_[f];
        drawForestK(f);

        if (forest.useDart) {
          std::memset(forest.splitCounts.data(), 0,
                      forest.splitCounts.size() * sizeof(std::uint32_t));
          for (size_t t = 0; t < forest.numTrees; ++t)
            forest.trees[t].countVariableUses(forest.splitCounts.data());
          forest.dart.update(rng_, forest.splitCounts.data());
        }
      }

#ifndef NDEBUG
      // the forest cache rule, at the end of every sampling sweep
      assertForestCachesMatchLeaves();
#endif

      if (record) {
        storeSample(results, sampleNum);
        // the observer fires only here, so it sees exactly the draws the
        // caller kept and never a sweep discarded as burn-in; the draw is
        // settled before the call, so every channel it views is this draw's
        if (onDraw != nullptr && onDraw->fn != nullptr) {
          DrawInfo draw;
          fillDraw(draw, results, sampleNum, chainIndex, onDraw->channels);
          if (onDraw->fn(onDraw->context, &draw) != 0) return true;
        }
      }
    }
    return false;
  }

  // Between-sample mutation; new-vector lifetimes are the caller's problem.
  // Each setter marks the rows whose conditional it may move; a borrowed
  // vector may arrive in the buffer its predecessor was read from, so a
  // setter that cannot tell which rows changed marks every one.
  /// kept names the saved draws a re-anchor restates (restateSavedDraws).
  void setOffset(const double* offset, bool updateScale,
                 SavedDrawSlots kept = SavedDrawSlots()) {
    response_->markEveryRow();
    double previousSigmaScale = varianceScaleAnchor();
    double previousScale = response_->fitScale();
    double previousShift = response_->fitShift();
    response_->setOffset(offset, updateScale, &sigma_);
    // an offset moves the gaussian transform, so the variance forest's prior
    // and surface are restated on the new working scale
    if constexpr (leafSupportsVarianceForest)
      if (varianceForest_) reanchorVarianceForest(previousSigmaScale);
    // and a named leaf-prior sd against the data's new scale
    if (updateScale) translateNamedSds();
    restateSavedDraws(previousScale, previousShift, kept);
  }
  /// The sweep hook's offset write: setOffset with the transform held and no
  /// saved slot named, so neither the variance forest's anchor nor a saved
  /// draw moves and the shared tree store is not touched.
  void setOffsetHoldingScale(const double* offset) override {
    setOffset(offset, false);
  }

  /// Readies the chain for a run whose sweep hook may call
  /// drawSharedLevelShift; Sampler::run calls it on every chain, on its own
  /// thread before any worker starts, whenever a sweep hook is set. One
  /// pass of the factor accumulation, drawing nothing and writing no state,
  /// sizes the per-tree buffers to the forest and warms the leaf model's
  /// scratch for the trees as they stand. Every tree's bottom list is
  /// reserved before the tree grows (reserveForMove) and the monotone
  /// geometry by the sweep's own leaf draw of that tree, so no call inside
  /// the run allocates.
  void prepareSharedLevelShift() {
    if constexpr (leafIsConstant)
      if (sharedLevelShiftApplies()) accumulateLevelFactors(forests_[0]);
  }

  /// The ChainView move, on the forest's internal scale with rho = fitScale:
  /// the caller's factor becomes precision rho^2 on S_int = S / rho with
  /// linear term rho precision location, and S_int's conditional along the
  /// orbit is N(M, V) times that factor, M and V the sums of the per-tree
  /// m_t and v_t (accumulateLevelFactors). One normal draws S_int, then
  /// drawLevelSplit splits it across the trees. totalFits rises by the
  /// applied sum s and S = rho s is what the offset falls by and the caller
  /// is handed, so both sides move by the same number to rounding. Test fits,
  /// the k statistic, node statistics and saved trees are left to the sweep,
  /// which rewrites or re-derives each before any reader, and the latents
  /// are drawn after the hook from totalFits plus the offset, which the move
  /// holds.
  LevelShiftOutcome drawSharedLevelShift(double precision, double location,
                                         double* offsetBuffer,
                                         double* shift) override {
    if constexpr (!leafIsConstant) {
      (void) precision;
      (void) location;
      (void) offsetBuffer;
      (void) shift;
      return LevelShiftOutcome::unsupported;
    } else {
      if (!sharedLevelShiftApplies()) return LevelShiftOutcome::unsupported;
      Forest<L, ResidT>& forest = forests_[0];
      LevelFactors factors = accumulateLevelFactors(forest);
      if (factors.numEligible == 0) {
        *shift = 0.0;
        return LevelShiftOutcome::done;
      }
      // a finite factor can still overflow here: a precision near DBL_MAX
      // times rho^2
      double rho = response_->fitScale();
      double orbitPrecision =
        1.0 / factors.sumVariance + precision * rho * rho;
      double orbitMean = (factors.sumMean / factors.sumVariance +
                          rho * precision * location) /
                         orbitPrecision;
      if (!std::isfinite(orbitPrecision) || !std::isfinite(orbitMean))
        return LevelShiftOutcome::invalid;

      double target = orbitMean + ext_rng_simulateStandardNormal(rng_) /
                                    std::sqrt(orbitPrecision);
      double applied = drawLevelSplit(forest, factors, target, nullptr);
      size_t n = data_.numObservations;
      misc_addScalarToVectorInPlace(forest.totalFits.data(), n, applied);
      *shift = rho * applied;

      const double* offset = response_->offset();
      for (size_t i = 0; i < n; ++i)
        offsetBuffer[i] = (offset != nullptr ? offset[i] : 0.0) - *shift;
      setOffsetHoldingScale(offsetBuffer);
      return LevelShiftOutcome::done;
    }
  }

  /// A vector zeroing rows a GROWN forest already split on can leave leaves
  /// that hold only zero-weight rows. That is a legal state under every vector:
  /// emptiness is membership, so such a leaf enters no likelihood term, scores
  /// 0 and draws its value from the prior. No check here refuses it. Nothing
  /// is drawn: a family that states its latents against the weights rebuilds
  /// what it derives from them, and the next sweep draws the latents first.
  /// \p previous holds the values of the weights in force, null for none; a
  /// row whose weight differs from it is marked.
  void setWeights(const double* weights, const double* previous) {
    for (size_t i = 0; i < data_.numObservations; ++i)
      if ((weights != nullptr ? weights[i] : 1.0) !=
          (previous != nullptr ? previous[i] : 1.0))
        response_->markRow(i);
    weights_ = weights;
    response_->setWeights(weights);
    if (!trialCounts_.empty())
      composeTrialCounts(response_->trials(), weights, data_.numObservations,
                         trialCounts_);
    // a coupling that owns its per-observation precisions takes the counts
    // here, as it takes the mask (the multinomial softmax); inert for the
    // additive couplings, which read the response's
    if (combiner_) combiner_->setWeights(weights);
    if constexpr (L::hasVectorParams)
      forests_[0].leaf.invalidateStatistics();
  }
  /// Installs a new per-observation censoring status. Nothing is drawn and
  /// the working response does not move: the setResponse the host issues next
  /// rebuilds it once for both changes, which is why the status goes first.
  /// Families that carry no censoring take the base class's no-op. Every row
  /// is marked.
  void setSurvivalStatus(const double* status) {
    response_->markEveryRow();
    response_->setSurvivalStatus(status);
  }
  /// Whether this chain's response family implements the active-row channel.
  /// setActiveRows refuses on this same predicate, so the advertised
  /// capability and the refusal cannot disagree.
  bool supportsActiveRows() const { return response_->supportsActiveRows(); }

  /// Installs (or clears, at a null pointer) a per-observation 0/1 mask saying
  /// which rows are in the data set this sweep; false, installing nothing,
  /// when the family implements none or any element is not exactly 0 or 1
  /// (NaN fails both tests, so it refuses too). Absolute and INDEPENDENT of
  /// setWeights: the family holds both and serves w * a in either call order.
  ///
  /// One O(n) pass validates and normalizes: an all-ones mask reports success
  /// and installs NOTHING, restoring the pre-mask weight pointer by identity,
  /// so a mask returning to all ones is the same object as no mask at all
  /// (the opposite of setWeights, where an all-ones vector installs and
  /// measurably leaves the fused path - one channel is membership, the other
  /// precision). An all-ZEROS mask is accepted and runs: the forest sits at
  /// its prior and every row still receives a fit. Literally so, on a grown
  /// forest as on a fresh one - every leaf scores 0 there, so the structure
  /// moves under the CGM prior x the transition at constant likelihood, over
  /// the same set of trees it moves over under any other mask.
  ///
  /// Nothing is drawn, for a row the mask switches back in either: the next
  /// sweep draws every active row's latent from its conditional before the
  /// trees read it, so a host that redraws the mask from the fit with the
  /// latents integrated out draws (mask, latent) jointly.
  ///
  /// The scan lives here rather than in a host because the engine is the only
  /// site under every surface; a flat caller inherits it.
  ///
  /// The rows the mask leaves out are marked. A row it brings back in is
  /// marked already: it was marked when it went out, at creation or by the
  /// mask that left it out, and no sweep draws a row out of the likelihood.
  bool setActiveRows(const double* active) {
    if (!supportsActiveRows()) return false;
    size_t n = data_.numObservations;
    if (active != nullptr) {
      size_t numInactive = 0;
      for (size_t i = 0; i < n; ++i) {
        if (active[i] != 0.0 && active[i] != 1.0) return false;
        if (active[i] == 0.0) ++numInactive;
      }
      if (numInactive == 0) active = nullptr;  // all ones is no mask
    }
    if (!response_->setActiveRows(active)) return false;
    if (active != nullptr)
      for (size_t i = 0; i < n; ++i)
        if (active[i] == 0.0) response_->markRow(i);
    // a coupling that owns its own per-observation precisions takes the mask
    // here, since the response has none to compose it into (the multinomial
    // softmax); inert for an additive coupling, whose per-forest precisions are
    // formed from the working weights the response has already composed
    if (combiner_) combiner_->setActiveRows(active);
    // the linear leaf's U'WU cache re-validates on the ordered member list
    // alone, so a mask toggle that moves no membership is invisible to it;
    // a served value is bitwise the fresh scan's, so the clear moves no draw
    if constexpr (L::hasVectorParams)
      forests_[0].leaf.invalidateStatistics();
    return true;
  }
  /// Nothing is drawn: a latent family keeps its latents and rebuilds its
  /// working response from them, and the next sweep draws them first. kept
  /// names the saved draws a re-anchor restates (restateSavedDraws).
  void setResponse(const double* y, bool updateScale,
                   SavedDrawSlots kept = SavedDrawSlots()) {
    response_->markEveryRow();
    double previousSigmaScale = varianceScaleAnchor();
    double previousScale = response_->fitScale();
    double previousShift = response_->fitShift();
    response_->setResponse(y, updateScale, &sigma_);
    // see setOffset: the same re-anchoring under the other pointer
    if constexpr (leafSupportsVarianceForest)
      if (varianceForest_) reanchorVarianceForest(previousSigmaScale);
    if (updateScale) translateNamedSds();
    restateSavedDraws(previousScale, previousShift, kept);
  }
  /// Unguarded for the structurally pinned binary families: the user-facing
  /// change is refused at the bridge (refusePinnedSigmaChange), and no
  /// install comes through here (installDrawnScalars). Under a variance
  /// forest sigma is
  /// not a parameter at all - buildVarianceForest pins it at 1 on the working
  /// scale and the variance surface carries the residual scale from there - so
  /// every write is dropped, which is what closes the internal callers that
  /// have no error channel. A write taken marks every row.
  void setSigma(double sigmaOriginalScale) override {
    if (varianceForest_) return;
    response_->markEveryRow();
    sigma_ = sigmaOriginalScale / response_->sigmaScale();
  }
  const double* latents() const { return response_->latents(); }

  void setNumThin(size_t numThin) { options_.numThin = numThin; }
  void setVerbose(bool verbose, size_t printEvery) {
    options_.verbose = verbose;
    options_.printEvery = printEvery;
  }
  /// Turns the rescaling step on or off (SamplerOptions::rescaleTrees). A
  /// sweep reads it afresh, and the step carries no state, so it takes
  /// effect from the next sweep.
  void setRescaleTrees(bool rescaleTrees) {
    options_.rescaleTrees = rescaleTrees;
  }
  /// The multiplier taking internal-scale fits to the original response
  /// scale: the response range for gaussian, 1 for the binary families.
  double fitScale() const { return response_->fitScale(); }
  /// The response transform the chain's numbers are stored in, as a state
  /// records it: (min, max), nbinom's (c, c + 1), (0, 0) when scale-free.
  void getScale(double& min, double& max) const {
    response_->getScale(min, max);
  }
  /// The training offset in force (borrowed), or null.
  const double* offset() const { return response_->offset(); }
  /// The response model's answer to whether a re-derivation of the transform
  /// against \p values would find too little to read.
  bool lacksDistinctRowsIn(IncomingVector which, const double* values) const {
    return response_->lacksDistinctRowsIn(which, values);
  }
  /// Whether this chain draws sigma, as opposed to holding it fixed, having
  /// its family pin it, or carrying the residual scale in a variance forest.
  bool drawsSigma() const { return !sigmaIsFixed_; }

  /// Whether (min, max) names response units this chain can hold its numbers
  /// in: any pair on a gaussian-style family, where (c, c) is a constant
  /// response's transform, the window [c - 0.5, c + 0.5], and an increasing
  /// one on the count family,
  /// whose state always carries one. Never on a scale-free family, which
  /// reports (0, 0).
  bool carriesUnits(double min, double max) const {
    if (family_ == ResponseFamily::nbinom) return max > min;
    return family_ == ResponseFamily::gaussian ||
           family_ == ResponseFamily::aft;
  }

  /// Moves the chain's transform to (min, max) while its trees are still
  /// creation's: sigma, its prior, a variance forest and a named leaf-prior
  /// sd keep their original-scale values, as at a re-anchoring response
  /// swap, and no leaf value is converted, none having been drawn. A pair
  /// equal to the one in force is the caller's to skip. Every row is
  /// marked, a negative-binomial row's location moving with the transform.
  void moveScale(double min, double max) {
    response_->markEveryRow();
    double sigmaOriginal = sigma();
    double previousSigmaScale = varianceScaleAnchor();
    response_->restoreScale(min, max);
    setSigma(sigmaOriginal);
    if constexpr (leafSupportsVarianceForest)
      if (varianceForest_) reanchorVarianceForest(previousSigmaScale);
    translateNamedSds();
  }

  /// Rewrites the saved draws in \p kept from the response transform that was
  /// in force - multiplier previousScale, shift previousShift - into the one
  /// in force now, so that a replay returns what it returned before a
  /// re-anchor. With r the ratio of the two multipliers and d the shift
  /// difference over the new multiplier, every saved mean leaf value becomes
  /// r v + d / m (m the forest's tree count): a linear leaf's intercept that
  /// way and its slopes by r, a gp leaf's saved kernel weights by r, each
  /// variance factor by r^(2 / m'). The result agrees with the stored
  /// function to rounding, not bitwise. The live trees are left, a re-anchor
  /// keeping their internal values. Where the shift moved and cannot be
  /// carried - a gp leaf's saved draw has no mean term, and under amplitudes
  /// no forest owns one - the store is left as it is. A transform that did
  /// not move, or no draw kept, costs the comparison.
  void restateSavedDraws(double previousScale, double previousShift,
                         SavedDrawSlots kept) {
    if (kept.count == 0) return;
    double scale = response_->fitScale();
    double ratio = previousScale / scale;
    double shift = (previousShift - response_->fitShift()) / scale;
    if (ratio == 1.0 && shift == 0.0) return;
    bool carriesShift = !L::hasFunctionParams &&
                        !(combiner_ && combiner_->totalAmplitudes() > 0);
    if (shift != 0.0 && !carriesShift) return;
    std::size_t capacity = savedTreeCapacity();
    std::size_t count = std::min(kept.count, capacity);
    std::vector<std::size_t> offsets;
    for (std::size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      double perTree = shift / static_cast<double>(forest.numTrees);
      for (std::size_t i = 0; i < count; ++i) {
        std::size_t base = ((kept.first + i) % capacity) * forest.numTrees;
        for (std::size_t t = base; t < base + forest.numTrees; ++t) {
          convertLeafValueUnits(forest.savedTrees[t], ratio, perTree);
          if constexpr (L::hasVectorParams || L::hasFunctionParams)
            convertSavedParamUnits(f, forest.savedTrees[t],
                                   forest.savedTreeParams[t], ratio, offsets);
        }
      }
    }
    if (varianceForest_ && ratio != 1.0) {
      VarianceForest& vf = *varianceForest_;
      double factor = varianceFactorRatio(ratio);
      for (std::size_t i = 0; i < count; ++i) {
        std::size_t base = ((kept.first + i) % capacity) * vf.numTrees;
        for (std::size_t j = base; j < base + vf.numTrees; ++j)
          scaleVarianceLeaves(vf.savedTrees[j], factor);
      }
    }
  }

  /// Whether a state's saved gp draws can be replayed here: a saved draw
  /// replays only under the center, scale and lengthscale it was drawn with,
  /// and an install keeps this sampler's own, so saved draws recorded under
  /// another of any are refused. Centers and scales compare as the leaf
  /// divides by them, a scale recorded without spread as 1. True off a gp
  /// leaf, without saved draws, and on a record that does not fit the leaf,
  /// which stateIsValid refuses.
  bool lengthscaleStateFeasible(const ChainStateData& state,
                                bool hasSavedDraws) const {
    if constexpr (L::hasFunctionParams) {
      if (!hasSavedDraws || state.forests.size() != forests_.size())
        return true;
      for (std::size_t f = 0; f < forests_.size(); ++f) {
        const ForestStateData& fs = state.forests[f];
        const L& leaf = forests_[f].leaf;
        if (fs.savedTrees.empty() || !leafCalibrationIsValid(forests_[f], fs))
          continue;
        if (!fs.leafLengthscales.empty() &&
            fs.leafLengthscales != leaf.lengthscales())
          return false;
        // a state without the blocks is read under the sampler's own
        if (!fs.leafCovariateCenters.empty() &&
            !standardizationIsHeld(fs.leafCovariateCenters,
                                   fs.leafCovariateScales,
                                   leaf.covariateMeans(), leaf.covariateSds()))
          return false;
      }
    } else {
      (void) state;
      (void) hasSavedDraws;
    }
    return true;
  }

  /// Install a replacement prior; see ModelParameters for the semantics.
  void setModel(const ModelParameters& model) {
    Forest<L, ResidT>& forest = forests_[0];
    forest.treePrior.base = model.base;
    forest.treePrior.power = model.power;
    forest.birthOrDeathProbability = model.birthOrDeathProbability;
    forest.swapProbability = model.swapProbability;
    forest.changeProbability = model.changeProbability;
    forest.perturbProbability = model.perturbProbability;
    forest.perturbWidth = model.perturbWidth;
    forest.ruleGibbsProbability = model.ruleGibbsProbability;
    forest.birthProbability = model.birthProbability;
    forest.leaf.scale = model.nodeScale /
                        std::sqrt(static_cast<double>(forest.numTrees));

    forest.updateK = model.updateK;
    if (model.updateK) {
      forest.kHyperprior = model.kHyperprior;
    } else {
      forest.k = model.k;
    }
    // a named sd restates the fixed k or the hyperprior's scale just
    // installed, against the transform in force; a drawn k is state and
    // stays, so the spread in force is kept across a change of prior
    forest.namedSd = model.namedSd;
    translateNamedSd(forest);

    setResidualPrior(model);

    // Under a variance forest the residual prior calibrates the scale leaf
    // rather than sigma - the same numbers buildVarianceForest consumed,
    // through the same conversion to the working scale. The incoming triple
    // REPLACES the retained one, so a later re-anchoring swap restates this
    // prior rather than creation's. The next sweep redraws every factor under
    // the new prior; the current surface is left alone, as a homoscedastic
    // setSigmaPrior leaves the current sigma.
    //
    // The variance forest takes the model's mixture and perturb width, as
    // buildVarianceForest takes the options', so both are written here too;
    // a host giving it settings of its own installs them after, through
    // setMoveSettings. Its tree prior is its own and stays.
    if constexpr (leafSupportsVarianceForest)
      if (varianceForest_) {
        VarianceForest& vf = *varianceForest_;
        vf.birthOrDeathProbability = model.birthOrDeathProbability;
        vf.swapProbability = model.swapProbability;
        vf.changeProbability = model.changeProbability;
        vf.perturbProbability = model.perturbProbability;
        vf.perturbWidth = model.perturbWidth;
        vf.ruleGibbsProbability = model.ruleGibbsProbability;
        vf.birthProbability = model.birthProbability;
        varianceSigmaEstimate_ = model.sigmaEstimate;
        varianceSigmaDf_ = model.sigmaDf;
        varianceSigmaRawScale_ = model.sigmaRawScale;
        calibrateVarianceLeaf();
      }

    if (!forest.useDart) {
      if (model.splitProbabilities == nullptr) {
        forest.fixedSplitProbabilities.clear();
        forest.treePrior.splitProbabilities = nullptr;
      } else {
        forest.fixedSplitProbabilities.assign(
          model.splitProbabilities,
          model.splitProbabilities + data_.numPredictors);
        forest.treePrior.splitProbabilities =
          forest.fixedSplitProbabilities.data();
      }
      // the caller has refused a zero on a column a live tree splits on
      buildColumnMask(forest, data_.numPredictors,
                      forest.treePrior.splitProbabilities);
      pointTreesAtColumnMask(forest, data_.numPredictors);
    }
  }

  /// Installs the residual prior half of \p model: a held sigma or sigma's
  /// prior, on a family that draws sigma with no variance forest. Both arms
  /// move a variance forest's pin - the fixed one by installing an estimate
  /// over the working-scale 1, the other by re-prioring and unpinning - so
  /// there the incoming residual prior addresses the scale leaf instead
  /// (setModel). Nothing else moves.
  void setResidualPrior(const ModelParameters& model) {
    if (!varianceForest_ &&
        (family_ == ResponseFamily::gaussian ||
         family_ == ResponseFamily::aft)) {
      sigmaIsFixed_ = model.sigmaIsFixed;
      if (model.sigmaIsFixed)
        setSigma(model.sigmaEstimate);
      else
        response_->setSigmaPrior(model.sigmaEstimate, model.sigmaDf,
                                 model.sigmaRawScale);
    }
  }

  /// Sets \p used[j] to 1 for every column a live tree of the first forest
  /// splits on, leaving the other entries as they are. \p used holds one
  /// entry per predictor. Kept draws are not read.
  void markLiveSplitColumns(std::uint8_t* used) const {
    std::vector<int32_t> decisionNodes;
    for (const Tree& tree : forests_[0].trees) {
      decisionNodes.clear();
      tree.fillNotBottom(0, decisionNodes);
      for (int32_t node : decisionNodes)
        used[tree.at(node).rule.variableIndex] = 1;
    }
  }

  /// Writes mean forest \p forestIndex's tree prior depth parameters. The
  /// caller checks the index and the values; nothing else moves.
  void setForestTreePrior(std::size_t forestIndex, double base, double power) {
    forests_[forestIndex].treePrior.base = base;
    forests_[forestIndex].treePrior.power = power;
  }

  /// Writes the variance forest's tree prior depth parameters. The caller
  /// checks that there is one and the values; nothing else moves.
  void setVarianceTreePrior(double base, double power) {
    varianceForest_->treePrior.base = base;
    varianceForest_->treePrior.power = power;
  }

  /// Writes each mean forest's move settings, forestSettings holding one per
  /// forest in forest order, and the variance forest's where
  /// varianceSettings is non-null. The caller checks the counts; nothing here
  /// can fail, and nothing else moves: no prior, tree or draw.
  void setMoveSettings(const MoveSettings* forestSettings,
                       const MoveSettings* varianceSettings) {
    for (std::size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      const MoveSettings& settings = forestSettings[f];
      forest.birthOrDeathProbability = settings.birthOrDeathProbability;
      forest.swapProbability = settings.swapProbability;
      forest.changeProbability = settings.changeProbability;
      forest.perturbProbability = settings.perturbProbability;
      forest.perturbWidth = settings.perturbWidth;
      forest.ruleGibbsProbability = settings.ruleGibbsProbability;
      forest.birthProbability = settings.birthProbability;
      forest.levelGibbs = settings.levelGibbs;
    }
    if constexpr (leafSupportsVarianceForest)
      if (varianceForest_ && varianceSettings != nullptr) {
        VarianceForest& vf = *varianceForest_;
        vf.birthOrDeathProbability = varianceSettings->birthOrDeathProbability;
        vf.swapProbability = varianceSettings->swapProbability;
        vf.changeProbability = varianceSettings->changeProbability;
        vf.perturbProbability = varianceSettings->perturbProbability;
        vf.perturbWidth = varianceSettings->perturbWidth;
        vf.ruleGibbsProbability = varianceSettings->ruleGibbsProbability;
        vf.birthProbability = varianceSettings->birthProbability;
      }
  }

  /// Sum of squared working residuals, descaled to the original response
  /// scale (binary families report on the latent scale).
  ///
  /// The fit is the COMBINED location, sum_f m_f(i) f_f(x_i): on a coupling
  /// forest 0's own totals are not the fitted value the contract names, and
  /// the reported train channel already routes through this same combinedFits.
  /// Off any combiner it is a literal identity on those totals.
  ///
  /// GUARDED, not substituted blindly: a multi-location coupling (the softmax)
  /// reports a K x n probability slab rather than a location and its working
  /// response is n zeros, so no residual sum of squares is defined there. NaN
  /// says so, where a bare substitution would quietly report the sum of
  /// squared category probabilities instead.
  double sumOfSquaredResiduals() {
    if (combiner_ != nullptr && combiner_->numReportedLocations() != 1)
      return std::numeric_limits<double>::quiet_NaN();
    double result = misc_computeSumOfSquaredResiduals(
      response_->workingResponse(), data_.numObservations, combinedFits());
    return result * response_->sigmaScale() * response_->sigmaScale();
  }

  /// Attempt cap for sampleTreesFromPrior's per-tree rejection draw.
  /// Acceptance is bounded below by the probability of the bare root, 1 - base,
  /// positive on every legal prior (base lies in (0, 1)); even at base = 0.99
  /// exhausting the cap has probability 4e-44, so exhaustion never reports an
  /// unlucky run. The bare root holds every row, so the conditioning event is
  /// never empty and reaching the cap is a bug worth faulting on.
  static constexpr int priorTreeDrawMaxAttempts = 10000;

  /// Replace every tree's structure with a draw from the tree prior over the
  /// current cut grid - the distribution the move kernels price, so the CGM
  /// prior CONDITIONED on carrying no empty leaf - and return the forest to the
  /// zero-fit state a freshly constructed chain carries: every tree's leaf
  /// parameters are zero, hence every tree's fit is identically zero,
  /// totalFits and totalTestFits are zero, and the constant leaf's obs-to-leaf
  /// map is all-root. The cached-fits evaluator the next sweep's residual roll
  /// reads - mu[leafOf] for the constant leaf, the dense treeFits row
  /// otherwise - therefore agrees with totalFits, and every map entry is in
  /// bounds for the reset arena. Leaving the pre-reset fits behind instead is
  /// what broke once: zeroing mu alone left totalFits summing fits the cache
  /// could no longer reproduce, and the displacement that injects is carried
  /// forward by every later sweep rather than healing.
  ///
  /// The reset is FOREST-ONLY. sigma, k, the DART probabilities, the BCF /
  /// multinomial glue, the variance forest, the saved-tree buffers and the
  /// response's latent block (z, omega, cutpoints, shape) are untouched,
  /// exactly as sampleNodeParametersFromPrior leaves them; the next sweep
  /// draws the latents from the new trees before anything reads them.
  ///
  /// Two deviations from a freshly constructed chain are deliberate, and both
  /// are load-bearing: leafOfStale[t] is left at 1 where a fresh chain has 0,
  /// and muByTree[t] is sized to the drawn tree where a fresh chain holds a
  /// single root.
  ///
  /// Do NOT rebuild the map with rebuildLeafOf (or installLeafOfAndAddToTotal)
  /// here. Either clears leafOfStale, which makes the fused roll+suffstat pass
  /// eligible on the first post-reset sweep; that pass is bitwise-identical on
  /// the residual but deliberately NOT on the suffstat association, so it
  /// would move the draws of every call site - bart2's default init is this
  /// entry with no parameter draw after it, so its sweep 1 depends on the
  /// decline. The all-root memset keeps the decline and is in bounds for every
  /// tree while gathering mu[0] == 0, so the roll's cached term is exactly
  /// zero against the zeroed totalFits.
  ///
  /// An exception part way, an allocation failure or the attempt cap, leaves
  /// the trees drawn before it drawn, the tree being drawn a single leaf at 0
  /// and the rest as they were (settleAfterAllocationFailure).
  void sampleTreesFromPrior() {
    response_->markEveryRow();
    try {
      drawTreesFromPrior();
    } catch (...) {
      settleAfterAllocationFailure();
      throw;
    }
  }

  /// sampleTreesFromPrior's draws.
  void drawTreesFromPrior() {
    const double* y = response_->workingResponse();
    const double* weights = response_->workingWeights();
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      for (size_t t = 0; t < forest.numTrees; ++t) {
        // Rejection, not projection: the moves price the CGM prior restricted
        // and renormalized to the trees carrying no empty leaf
        // (logLikelihoodForBranch's veto), and collapsing the empty leaves
        // out of an unrestricted draw is a
        // different distribution - it maps the rejected mass onto smaller trees
        // instead of removing it. The retry is WHOLE-TREE because the
        // conditioning tilts every draw the recursion made, the parent's rule
        // included; regrowing only the offending subtree would leave that rule
        // at its unconditioned distribution. The predicate is the veto's own,
        // membership: the conditioning event reads the predictors alone, so
        // it is the same for every forest and under every weight vector and
        // mask, an all-zero one included.
        // y and weights stay the chain's working ones under a coupling: no
        // structural draw reads either, only the node statistics birth caches,
        // which the next sweep recomputes against the per-forest residual and
        // precisions.
        // Under the monotone "joint" prior the tree marginal is p_CGM(T) Z_T,
        // so the same rejection also keeps a tree only when iid leaves drawn
        // for it land in its cone (acceptance the prior mean of Z_T; the bare
        // root always lands), and the leaves are then discarded, as this
        // entry returns trees without leaf values.
        int rejected = 0, outsideCone = 0;
        forestInFlight_ = f;
        treeInFlight_ = t;
        treeInFlightRegrown_ = true;
        while (true) {
          PriorTreeDraw drawn = drawTreeFromPriorOnce(forest, t, y, weights);
          if (drawn == PriorTreeDraw::accepted) break;
          if (drawn == PriorTreeDraw::outsideCone) ++outsideCone;
          // a C++ throw, never a raise into R: the engine is R-agnostic, and
          // a longjmp from here would abandon every frame between this
          // recursion and the entry point. The bridge converts it.
          if (++rejected == priorTreeDrawMaxAttempts)
            throw std::runtime_error(
              "tree prior draw: all " +
              std::to_string(priorTreeDrawMaxAttempts) +
              " draws were rejected (" +
              std::to_string(rejected - outsideCone) +
              " left an empty leaf, " + std::to_string(outsideCone) +
              " drew leaves outside the monotone prior's cone)");
        }
        resetPriorTreeParameters(forest, t);
        treeInFlight_ = noTreeInFlight;
        treeInFlightRegrown_ = false;
      }
      resetPriorForestTotals(forest);
    }
  }

  /// What one draw of a tree from the unconditioned prior came to: a tree
  /// the sampler holds, or one it refuses for an empty leaf, or, under the
  /// monotone "joint" prior, one whose iid leaves landed outside its cone.
  enum class PriorTreeDraw { accepted, emptyLeaf, outsideCone };

  /// Draws forest's tree t once from the CGM prior over the current cut grid
  /// and the forest's split weights, and says whether the sampler would hold
  /// it: every leaf reached by a row (the moves' veto, on membership) and,
  /// under the monotone "joint" prior, iid leaves drawn for it inside its
  /// cone. Every prior draw that conditions on that event rejects on this
  /// one predicate. The tree is left as drawn either way, its leaf table
  /// untouched; resetPriorTreeParameters makes an accepted one a chain state.
  PriorTreeDraw drawTreeFromPriorOnce(Forest<L, ResidT>& forest, size_t t,
                                      const double* y, const double* weights) {
    size_t n = data_.numObservations;
    Tree& tree(forest.trees[t]);
    tree.initialize(forest.indexBuffer.data() + t * n, n);
    growSubtreeFromPrior(forest, tree, 0, y, weights);
    if (!tree.bottomNodesAreOccupied()) return PriorTreeDraw::emptyLeaf;
    if constexpr (TreeDrawLeafModel<L>)
      if (forest.leaf.prior == MonotonePrior::joint &&
          !forest.leaf.jointPriorAccepts(rng_, tree, forest.k))
        return PriorTreeDraw::outsideCone;
    return PriorTreeDraw::accepted;
  }

  /// Gives a freshly drawn tree t the zero leaves, map and fits a freshly
  /// constructed chain carries (sampleTreesFromPrior's contract).
  void resetPriorTreeParameters(Forest<L, ResidT>& forest, size_t t) {
    size_t n = data_.numObservations;
    // fresh structures carry zero parameter blocks until the next draw
    if constexpr (L::hasVectorParams)
      forest.paramsByTree[t].assign(
        forest.trees[t].nodes.size() * forest.leaf.numParams(), 0.0);
    if constexpr (leafIsConstant) {
      // mu must be resized to the grown tree here: a ParamScoringLeafModel
      // (monotone) reads muByTree for frozen neighbors DURING the first
      // move, before the stale rebuild in maintainMonotoneLeafStore runs,
      // so a block left at its size-1 root would be read out of bounds.
      // The all-equal zero seed is monotone-feasible (every neighbor bound
      // holds with equality) and is exactly what the first draw reassigns,
      // so the conjugate constant leaf - which never reads mu in the move
      // - is byte-unchanged.
      forest.muByTree[t].assign(forest.trees[t].nodes.size(), 0.0);
      // the map is the evaluator's other half and moves with the values:
      // assign never shrinks capacity, so a draw that SHRINKS the arena
      // would leave leafOf naming node ids past mu's .size() and the
      // gather would read stale bytes rather than fault. All-root is in
      // bounds for every tree (nodes.size() >= 1) and gathers mu[0] == 0.
      std::memset(forest.leafOf.data() + t * n, 0,
                  n * sizeof(std::uint32_t));
      // still marked for rebuild at the tree's own draw, which is also
      // what declines the fused suffstat pass for this sweep
      forest.leafOfStale[t] = 1;
    } else if constexpr (L::hasVectorParams || L::hasFunctionParams) {
      // vector and function leaves carry the dense slab in place of the
      // (mu, leafOf) pair; for the function leaf the row IS the parameters
      misc_setVectorToConstant(forest.treeFits.data() + t * n, n, 0.0);
    }
  }

  /// Zeroes forest's training and test totals, which its freshly drawn
  /// trees' zero leaves sum to.
  void resetPriorForestTotals(Forest<L, ResidT>& forest) {
    misc_setVectorToConstant(forest.totalFits.data(), data_.numObservations,
                             0.0);
    forest.totalFitsScale = 1.0;
    if (data_.numTestObservations > 0)
      misc_setVectorToConstant(forest.totalTestFits.data(),
                               data_.numTestObservations, 0.0);
  }

  /// Draws every hyperparameter the chain draws from its prior and installs
  /// it, so that with the forest and leaf prior draws after it the chain is
  /// one independent draw of the prior the sampler runs:
  ///
  /// - each forest's k where it carries a chi hyperprior, from that prior
  ///   (ChiKHyperprior::draw with no leaves);
  /// - a Student-t df where it is drawn, from ResidualDfPrior's grid weights;
  ///   a negative-binomial shape where it is drawn, from NBShapePrior's; an
  ///   ordinal family's cutpoints, gamma_1 = 0 and each gap log-normal
  ///   (OrdinalResponse's gap prior); each through the path a state's install
  ///   takes, the latents left for the next sweep to draw against them;
  /// - under DART, when \p maxForestAttempts is positive, the split weights
  ///   jointly with every tree: alpha and the weights from their stated prior
  ///   (DartPrior::drawFromPrior), then each tree once from the tree prior
  ///   given them, the whole draw rejected and redrawn, weights included,
  ///   while any tree is one the sampler refuses (drawTreeFromPriorOnce).
  ///   The prior the sampler runs is the stated one times the probability
  ///   that every tree passes, which a per-tree retry at fixed weights would
  ///   leave out. An accepted forest is left as sampleTreesFromPrior leaves
  ///   its trees. After \p maxForestAttempts refused draws the trees are drawn
  ///   by sampleTreesFromPrior's per-tree rejection under the last weights,
  ///   so the chain is a valid state but not that prior's draw, and
  ///   forestsDrawn is false. Zero attempts leaves the weights and the trees
  ///   as they are.
  ///
  /// A forest with none of these draws nothing and consumes no variate; the
  /// sigma prior, the leaves, the variance forest and every other forest's
  /// trees are the other entries'. Refuses, before drawing anything, an
  /// amplitude-combined chain, whose glue no prior draw serves, and a k prior
  /// with an infinite scale, which is improper. An allocation failure part
  /// way leaves the trees as sampleTreesFromPrior's does.
  PriorHyperparameterDraw sampleHyperparametersFromPrior(
      std::size_t maxForestAttempts) {
    if (combiner_ != nullptr && combiner_->numReportedLocations() == 1)
      throw std::invalid_argument(
        "the prior draw of a model of several forests is not built");
    for (const Forest<L, ResidT>& forest : forests_)
      if (forest.updateK && !(std::fabs(forest.kHyperprior.scale) <= DBL_MAX))
        throw std::invalid_argument(
          "a k prior with an infinite scale has no prior draws");
    // a drawn negative-binomial shape or DART's trees move the rows'
    // conditionals
    response_->markEveryRow();

    PriorHyperparameterDraw result;
    for (Forest<L, ResidT>& forest : forests_)
      if (forest.updateK)
        forest.k = forest.kHyperprior.draw(rng_, 0.0, 0.0, forest.leaf.scale);

    if (response_->drawsResidualDf()) {
      std::array<double, ResidualDfPrior::gridSize> weights =
        ResidualDfPrior().logPriorWeights();
      response_->restoreResidualDf(ResidualDfPrior::grid[drawFromLogWeights(
        rng_, weights.data(), ResidualDfPrior::gridSize)]);
    }
    if (response_->drawsShape()) {
      std::array<double, NBShapePrior::gridSize> weights =
        NBShapePrior().logPriorWeights();
      response_->restoreShape(NBShapePrior::grid[drawFromLogWeights(
        rng_, weights.data(), NBShapePrior::gridSize)]);
    }
    if (response_->carriesOrdinalThresholds()) {
      std::vector<double> gamma(response_->numOrdinalThresholds());
      gamma[0] = 0.0;
      for (std::size_t s = 1; s < gamma.size(); ++s)
        gamma[s] = gamma[s - 1] +
                   std::exp(ext_rng_simulateNormal(
                     rng_, OrdinalResponse::priorLogGapMean_,
                     OrdinalResponse::priorLogGapSd_));
      response_->restoreOrdinalThresholds(gamma.data());
    }

    bool drawsWeights = false;
    for (const Forest<L, ResidT>& forest : forests_)
      drawsWeights = drawsWeights || forest.useDart;
    if (drawsWeights && maxForestAttempts > 0) {
      try {
        result.forestsDrawn =
          drawForestsWithSplitWeights(maxForestAttempts, result.forestAttempts);
      } catch (...) {
        settleAfterAllocationFailure();
        throw;
      }
    }

    for (const Forest<L, ResidT>& forest : forests_)
      result.k.push_back(forest.k);
    if (forests_[0].useDart)
      result.splitProbabilities = forests_[0].dart.probabilities;
    if (response_->carriesResidualDf())
      result.residualDf = response_->residualDf();
    if (response_->carriesShape()) result.shape = response_->shape();
    if (response_->carriesOrdinalThresholds())
      result.thresholds.assign(response_->ordinalThresholds(),
                               response_->ordinalThresholds() +
                                 response_->numOrdinalThresholds());
    return result;
  }

  /// sampleHyperparametersFromPrior's joint draw of the DART weights and the
  /// trees, at most \p maxAttempts times; true once one is accepted, with
  /// \p attempts the draws made. Each attempt stops at its first refused
  /// tree. Every tree accepted inside an attempt is made a chain state at
  /// once, so a throw finds the trees before the one in flight consistent.
  bool drawForestsWithSplitWeights(std::size_t maxAttempts,
                                   std::size_t& attempts) {
    const double* y = response_->workingResponse();
    const double* weights = response_->workingWeights();
    for (attempts = 1; attempts <= maxAttempts; ++attempts) {
      for (Forest<L, ResidT>& forest : forests_)
        if (forest.useDart) forest.dart.drawFromPrior(rng_);
      bool accepted = true;
      for (size_t f = 0; f < forests_.size() && accepted; ++f) {
        Forest<L, ResidT>& forest = forests_[f];
        for (size_t t = 0; t < forest.numTrees; ++t) {
          forestInFlight_ = f;
          treeInFlight_ = t;
          treeInFlightRegrown_ = true;
          bool held = drawTreeFromPriorOnce(forest, t, y, weights) ==
                      PriorTreeDraw::accepted;
          // a refused tree goes back to the bare root, which every chain
          // holds, so no tree outside the one in flight is ever refused
          if (!held)
            forest.trees[t].initialize(
              forest.indexBuffer.data() + t * data_.numObservations,
              data_.numObservations);
          resetPriorTreeParameters(forest, t);
          treeInFlight_ = noTreeInFlight;
          treeInFlightRegrown_ = false;
          if (!held) {
            accepted = false;
            break;
          }
        }
      }
      if (accepted) {
        for (Forest<L, ResidT>& forest : forests_)
          resetPriorForestTotals(forest);
        return true;
      }
    }
    attempts = maxAttempts;
    drawTreesFromPrior();
    return false;
  }

  /// Warm-start producer: run numSweeps of XBART-style grow-from-root in place
  /// of the MH move, leaving a legal forest the exact sweeps then own. This is
  /// a SEPARATE sweep loop that DUPLICATES run()'s per-iteration body (the
  /// residual roll, node averages, sampleParametersAndSetFits, and the
  /// latent/sigma/k/DART updates) rather than branching inside it, so the
  /// default run path stays byte-identical; the only substitution is the
  /// per-tree step, where growTreeFromRoot rebuilds the tree from a fresh root
  /// against the tree's residual. Constant leaf only (the scan's marginal);
  /// vector and function leaves are refused on the R surface and no-op here.
  /// An exception part way leaves the tree being grown a single leaf
  /// (settleAfterAllocationFailure); the sweep check's, thrown with no tree in
  /// flight, leaves every tree as grown.
  void growForestFromRoot(size_t numSweeps, size_t chainIndex = 0) {
    if constexpr (L::hasVectorParams || L::hasFunctionParams) {
      // non-constant leaves fall back to prior-grown init
      (void) numSweeps;
      (void) chainIndex;
      return;
    } else {
      try {
        growForestFromRootSweeps(numSweeps, chainIndex);
      } catch (...) {
        settleAfterAllocationFailure();
        throw;
      }
    }
  }

  /// The sweeps growForestFromRoot runs, the constant leaf's, each checked as
  /// a run's sweep is (checkSweep), counted from 1 within the call.
  void growForestFromRootSweeps(size_t numSweeps, size_t chainIndex) {
    (void) numSweeps;
    (void) chainIndex;
    if constexpr (!L::hasVectorParams && !L::hasFunctionParams) {
      size_t n = data_.numObservations;
      GrowScratch growScratch;
      growScratch.categoryScan.exhaustiveCap =
        options_.categoricalExhaustiveCap;

      for (size_t sweep = 0; sweep < numSweeps; ++sweep) {
        // the sweep's own order: the latents first, against the fits the
        // grown trees start from, then the working pointers. The draw arms no
        // cancel: a grow sweep is no run's sweep, even inside a run's hook
        markRowsAfterChange();
        drawAugmentation(false);
        double* y = response_->workingResponse();
        const double* weights = response_->workingWeights();

        // heteroscedastic: the scan reads precisions, and under a variance
        // forest the global sigma is pinned at 1 on the working scale, so it
        // must see w_i / s^2(x_i) - run()'s own pre-step. Scanning against unit
        // precisions instead would price every split against a residual
        // variance of 1 where the data's is s^2(x_i). The variance forest is
        // NOT swept here: grow-from-root initializes the mean forest, and the
        // following run's first sweep fits the variance surface against it.
        const double* treeWeights = weights;
        if (varianceForest_) {
          formMeanWeights();
          treeWeights = meanWeights_.data();
        }

        for (size_t f = 0; f < forests_.size(); ++f) {
          Forest<L, ResidT>& forest = forests_[f];
          const double* forestY = y;
          const double* forestWeights = treeWeights;
          if (combiner_) {
            combiner_->drawForestGlue(f, rng_, forests_);
            ForestResponse fr = combiner_->formForestResponse(f, forests_, y,
                                                              treeWeights);
            forestY = fr.response;
            forestWeights = composeForestWeights(f, fr.weights);
          }
#ifndef NDEBUG
          noteForestResponseScale(f, forestY);
#endif

          forest.kSumSquaredParams = 0.0;
          forest.kNumLeaves = 0.0;

          for (size_t t = 0; t < forest.numTrees; ++t) {
            TreeLeafScale<L, ResidT> treeScale(forest, t);
            rollTreeResidual(forest, t, forestY);

            // grow a fresh tree from the root against tree t's residual, in
            // place of metropolisJumpForTree; the reset returns it to a single
            // root over the full index buffer, then setNodeAverages primes the
            // root statistic the scan's no-split term reads
            forestInFlight_ = f;
            treeInFlight_ = t;
            treeInFlightRegrown_ = true;
            forest.trees[t].initialize(forest.indexBuffer.data() + t * n, n);
            forest.trees[t].setNodeAverages(forest.treeY.data(), forestWeights);
            growTreeFromRoot(data_, forest.treePrior, forest.leaf, rng_,
                             forest.trees[t], 0, forest.treeY.data(),
                             forestWeights, forest.k, sigma_, growScratch);
            if (data_.hasPooledCategorical)
              forest.trees[t].compactMaskPoolIfNeeded(data_);

            // regrowth replaces the partition wholesale
            rebuildLeafOf(forest, t);
            // the constrained draw reads its frozen neighbors from mu, which
            // still holds the old tree's values at recycled node ids; the
            // all-zero seed satisfies every constraint of the new tree
            if constexpr (TreeDrawLeafModel<L>)
              forest.muByTree[t].assign(forest.trees[t].nodes.size(), 0.0);
            sampleParametersAndSetFits(forest, t, nullptr, false);
            treeInFlight_ = noTreeInFlight;
            treeInFlightRegrown_ = false;
          }

          finalizeTotalFits(forest, forestY);
        }

        if (!sigmaIsFixed_)
          sigma_ = response_->drawSigma(rng_, combinedFits(), sigma_);

        if (combiner_) {
          combiner_->drawGlue(rng_, sigma_, y, weights, forests_);
          combiner_->afterCombine(forests_, false, 0, rng_);
        }

        checkSweep(chainIndex, sweep + 1, true);

        for (std::size_t f = 0; f < forests_.size(); ++f) {
          Forest<L, ResidT>& forest = forests_[f];
          drawForestK(f);
          if (forest.useDart) {
            std::memset(forest.splitCounts.data(), 0,
                        forest.splitCounts.size() * sizeof(std::uint32_t));
            for (size_t t = 0; t < forest.numTrees; ++t)
              forest.trees[t].countVariableUses(forest.splitCounts.data());
            forest.dart.update(rng_, forest.splitCounts.data());
          }
        }
#ifndef NDEBUG
        // the forest cache rule, at the end of every grow-from-root sweep
        assertForestCachesMatchLeaves();
#endif
      }
    }
  }

  /// Replace the VARIANCE forest's structures and leaf factors with draws from
  /// their own priors, and rebuild the surface those two determine. The third
  /// prior-draw entry: sampleTreesFromPrior and sampleNodeParametersFromPrior
  /// are forest-only by contract and leave the variance forest exactly as they
  /// find it, so before this there was no path to a prior-drawn s(x) at all.
  /// A homoscedastic chain has nothing to draw and returns.
  ///
  /// Both halves are the sweep's own distributions. The structure is the CGM
  /// prior CONDITIONED on carrying no empty leaf, drawn by whole-tree
  /// rejection on membership - the same predicate the variance moves veto on -
  /// under sampleTreesFromPrior's attempt cap. The leaf factors are
  /// ConstantVarianceLeaf's prior draw, the chi^-2(nu', lambda'^2) the
  /// per-tree calibration states, one per bottom.
  ///
  /// The rebuild is what Chain::setState's validation demands of live variance
  /// state: every leaf a positive scale and every bottom occupied. factorByTree
  /// is scattered through the fresh partition and combinedVariance recomputed
  /// as the product over trees - refreshVarianceForest's own order and
  /// arithmetic - so the maintained surface equals the reporting recompute
  /// exactly. combinedVariance is reused in place, so the pointer the response
  /// model borrows stays live and needs no reinstall.
  ///
  /// Untouched, as the two forest entries leave them: the mean forests, sigma
  /// (pinned at 1 under a variance forest), k, the glue, the saved-tree buffers
  /// and the response's latent block. A caller wanting the whole chain at its
  /// prior calls all three.
  ///
  /// An exception part way leaves the tree being drawn a single factor of 1
  /// (settleAfterAllocationFailure). Every row is marked.
  void sampleVarianceForestFromPrior() {
    if (!varianceForest_) return;
    response_->markEveryRow();
    try {
      drawVarianceForestFromPrior();
    } catch (...) {
      settleAfterAllocationFailure();
      throw;
    }
  }

  /// sampleVarianceForestFromPrior's draws.
  void drawVarianceForestFromPrior() {
    VarianceForest& vf = *varianceForest_;
    size_t n = data_.numObservations;
    const double* weights = response_->workingWeights();
    for (size_t j = 0; j < vf.numTrees; ++j) {
      Tree& tree = vf.trees[j];
      int rejected = 0;
      varianceTreeInFlight_ = j;
      while (true) {
        tree.initialize(vf.indexBuffer.data() + j * n, n);
        // treeResidual is the sweep's own per-tree scratch and is refilled by
        // formTreeResidual before anything reads it again; birth caches node
        // statistics off it, which no structural draw reads.
        growSubtreeFromPrior(vf.treePrior, tree, 0, vf.treeResidual.data(),
                             weights);
        if (tree.bottomNodesAreOccupied()) break;
        if (++rejected == priorTreeDrawMaxAttempts)
          throw std::runtime_error(
            "variance tree prior draw: every one of " +
            std::to_string(priorTreeDrawMaxAttempts) +
            " draws left an empty leaf");
      }
      double* factor = vf.factorByTree.data() + j * n;
      tree.bottomScratch.clear();
      tree.fillBottom(0, tree.bottomScratch);
      for (int32_t b : tree.bottomScratch) {
        double h = vf.leaf.drawFromPrior(rng_);
        const Node& node = tree.at(b);
        for (size_t m = node.begin; m < node.end; ++m)
          factor[tree.indices[m]] = h;
      }
      varianceTreeInFlight_ = noTreeInFlight;
    }
    for (size_t i = 0; i < n; ++i) {
      double product = 1.0;
      for (size_t j = 0; j < vf.numTrees; ++j)
        product *= vf.factorByTree[j * n + i];
      vf.combinedVariance[i] = product;
    }
    if (data_.numTestObservations > 0) refreshVarianceTestFits();
  }

  /// Replace every leaf parameter with a draw from the node prior and
  /// rebuild the tree, total, and test fits to match. An allocation failure
  /// part way leaves each tree's fits as its leaf table or slab then holds
  /// them - a constrained leaf's draw counts its tree's order before writing
  /// any leaf - and the totals are re-summed from those before the exception
  /// goes on.
  void sampleNodeParametersFromPrior() {
    response_->markEveryRow();
    try {
      drawNodeParametersFromPrior();
    } catch (const std::bad_alloc&) {
      rebuildTotalFitsFromTrees();
      throw;
    }
  }

  void drawNodeParametersFromPrior() {
    size_t n = data_.numObservations;
    for (Forest<L, ResidT>& forest : forests_) {
      misc_setVectorToConstant(forest.totalFits.data(), n, 0.0);
      forest.totalFitsScale = 1.0;
      if (data_.numTestObservations > 0)
        misc_setVectorToConstant(forest.totalTestFits.data(),
                                 data_.numTestObservations, 0.0);

      for (size_t t = 0; t < forest.numTrees; ++t) {
        TreeLeafScale<L, ResidT> treeScale(forest, t);
        Tree& tree(forest.trees[t]);
        tree.bottomScratch.clear();
        tree.fillBottom(0, tree.bottomScratch);
        if constexpr (!L::hasVectorParams && !L::hasFunctionParams) {
          forest.paramByNode.assign(tree.nodes.size(), 0.0);
          // the draws become the live leaf block, so under a constraint they
          // must come from the prior truncated to the monotone cone - drawn
          // per tree, since the cone couples a tree's leaves
          if constexpr (TreeDrawLeafModel<L>) {
            forest.leaf.drawFromPriorForTree(rng_, tree, forest.k,
                                             forest.paramByNode.data());
          } else {
            for (int32_t i : tree.bottomScratch)
              forest.paramByNode[static_cast<size_t>(i)] =
                forest.leaf.drawFromPrior(rng_, forest.k);
          }

          setTreeFitsFromParameters(forest, t, forest.paramByNode);
          if (forest.leafOfStale[t] != 0) rebuildLeafOf(forest, t);
          addTreeFitsToTotal(forest, t);
          routeTestRows(data_.numTestObservations, [&](size_t i) {
            int32_t leafIndex = tree.findBottomNodeForRow(data_, i);
            forest.totalTestFits[i] +=
              forest.paramByNode[static_cast<size_t>(leafIndex)];
          });
        } else if constexpr (L::hasFunctionParams) {
          // prior fits land directly in the tree's fit slab; the per-node
          // prediction cache serves the routed test rows
          double* treeFits = forest.treeFits.data() + t * n;
          forest.leaf.beginTreeDraw(tree);
          for (int32_t i : tree.bottomScratch)
            forest.leaf.drawFromPriorForNode(rng_, tree, forest.k, i, treeFits);
          misc_addVectorsInPlace(treeFits, n, forest.totalFits.data());
          routeTestRows(data_.numTestObservations, [&](size_t i) {
            int32_t leafIndex = tree.findBottomNodeForRow(data_, i);
            forest.totalTestFits[i] +=
              forest.leaf.fitForTestObservationForNode(tree, leafIndex, i);
          });
        } else {
          size_t numParams = forest.leaf.numParams();
          std::vector<double>& treeParams(forest.paramsByTree[t]);
          treeParams.assign(tree.nodes.size() * numParams, 0.0);
          for (int32_t i : tree.bottomScratch)
            forest.leaf.drawFromPrior(rng_, forest.k,
                                      treeParams.data() +
                                        static_cast<size_t>(i) * numParams);

          setTreeFitsFromParameterBlocks(forest, t, treeParams);
          misc_addVectorsInPlace(forest.treeFits.data() + t * n, n,
                                 forest.totalFits.data());
          routeTestRows(data_.numTestObservations, [&](size_t i) {
            int32_t leafIndex = tree.findBottomNodeForRow(data_, i);
            forest.totalTestFits[i] += forest.leaf.fitForTestObservation(
              treeParams.data() + static_cast<size_t>(leafIndex) * numParams,
              i);
          });
        }
      }
    }
  }

  // Tree refreshes after the shared store changed, driven by the sampler.
  // The validate and rebuild phases are split so a transaction can check
  // every chain before any chain's fits are overwritten.

  using TreeParameters = std::vector<std::vector<double>>;
  /// One entry per forest of forests_, in forest order.
  using ForestParameters = std::vector<TreeParameters>;

  /// What the validate phase of a predictor transaction hands the rebuild
  /// phase: every forest's recovered leaf parameters, plus the per-forest list
  /// of trees the two phases agree to visit. Forest 0's list is always every
  /// tree in order - its subtract-then-add round trip is the recorded
  /// single-forest arithmetic, and (T - f) + f != T at the ULP, so pruning it
  /// would move a baseline - while a forest past it lists only the trees that
  /// split on a column the transaction touched. Skipping the rest is exact,
  /// not approximate: an untouched tree's partition, parameters and fits are
  /// unchanged, and leaving its contribution to forest.totalFits alone
  /// preserves it bitwise where a round trip would perturb it. An empty
  /// params[f][t] is NOT a legal skip marker - a function-valued leaf
  /// legitimately produces one - so the list is explicit and shared.
  ///
  /// The variance forest rides the same handoff in its own pair of members: it
  /// lives outside forests_, carries node-indexed leaf FACTORS rather than mean
  /// parameters, and prunes on the same predicate a forest past the first does.
  struct ForestRevalidation {
    ForestParameters params;
    std::vector<std::vector<std::size_t>> survivors;
    TreeParameters varianceParams;
    std::vector<std::size_t> varianceSurvivors;
    // every split position phase one moved, mean and variance, in the order
    // moved; a failed transaction puts them back (undoSplitMoves)
    std::vector<Tree::SplitUndo> splitUndo;
  };

  /// Puts back every split position a failed revalidation moved, last first.
  static void undoSplitMoves(ForestRevalidation& state) {
    for (std::size_t k = state.splitUndo.size(); k-- > 0;) {
      const Tree::SplitUndo& move = state.splitUndo[k];
      move.tree->at(move.nodeIndex).rule.setSplitIndex(move.splitIndex);
    }
    state.splitUndo.clear();
  }

  /// Leaf parameters of tree t in transferable form: recovered from the
  /// fits for scalar leaves, copied from the persisted blocks for vector
  /// ones; function-valued leaves keep their per-observation fits in place,
  /// so nothing is recovered.
  void recoverLeafParameters(Forest<L, ResidT>& forest, size_t t,
                             std::vector<double>& params) {
    if constexpr (!L::hasVectorParams && !L::hasFunctionParams)
      recoverParametersFromFits(forest, t, params);
    else if constexpr (L::hasVectorParams)
      params = forest.paramsByTree[t];
    else
      params.clear();
  }

  /// Rewrites tree t's fit slab from recovered parameters, persisting them
  /// for vector leaves; not a function-leaf flow (their fits ARE the
  /// parameters and every caller handles them separately).
  void setTreeFits(Forest<L, ResidT>& forest, size_t t,
                   const std::vector<double>& params) {
    static_assert(!L::hasFunctionParams);
    if constexpr (!L::hasVectorParams) {
      setTreeFitsFromParameters(forest, t, params);
    } else {
      forest.paramsByTree[t] = params;
      setTreeFitsFromParameterBlocks(forest, t, params);
    }
  }

  /// THE pruning predicate: forest's trees that split on at least one of the
  /// numTouched columns, in tree order. Both consumers share it - the
  /// transaction's revalidate/rebuild pair through collectSurvivors, which
  /// exempts forest 0, and the per-observation session's cell guard through
  /// treesSplittingOnColumn, which does not. scratch is a numPredictors-sized
  /// census buffer the caller owns so the census does not allocate per tree.
  /// Templated on the ensemble so the variance forest, which is not a
  /// Forest<L, ResidT>, prunes on the same predicate rather than a copy of it.
  template <typename Ensemble>
  void collectSplittingTrees(const Ensemble& forest,
                             const std::size_t* touched, std::size_t numTouched,
                             std::vector<std::uint32_t>& scratch,
                             std::vector<std::size_t>& out) const {
    out.clear();
    scratch.resize(data_.numPredictors);
    for (size_t t = 0; t < forest.numTrees; ++t) {
      std::memset(scratch.data(), 0,
                  data_.numPredictors * sizeof(std::uint32_t));
      forest.trees[t].countVariableUses(scratch.data());
      for (size_t k = 0; k < numTouched; ++k)
        if (scratch[touched[k]] != 0) {
          out.push_back(t);
          break;
        }
    }
  }

  /// Forest f's survivor list for a transaction touching numTouched columns
  /// (a null list means every column, where the predicate is vacuous):
  /// forest 0 keeps every tree, a forest past it keeps the trees that split on
  /// a touched column.
  void collectSurvivors(const Forest<L, ResidT>& forest, std::size_t f,
                        const std::size_t* touched, std::size_t numTouched,
                        std::vector<std::uint32_t>& scratch,
                        std::vector<std::size_t>& out) const {
    if (f == 0 || touched == nullptr) {
      out.clear();
      out.resize(forest.numTrees);
      for (size_t t = 0; t < forest.numTrees; ++t) out[t] = t;
      return;
    }
    collectSplittingTrees(forest, touched, numTouched, scratch, out);
  }

  /// Forest f's trees that split on column: what a per-observation session
  /// caches for that forest. The same predicate the rebuild prunes with,
  /// WITHOUT forest 0's exemption - that exemption preserves forest 0's
  /// recorded subtract-then-add arithmetic and is no part of the predicate.
  /// So the guarded set is a subset of the revalidated set in every forest,
  /// and a tree in the difference is one whose partition the revalidation
  /// reproduces unchanged from an occupied pre-state: that is why the session's
  /// finalize cannot fail. Dropping a tree from the cache cannot move the
  /// returned mask either: with no node splitting on column the override never
  /// fires during the descent, so the new leaf is the old one and no move is
  /// ever staged.
  void treesSplittingOnColumn(std::size_t f, std::size_t column,
                              std::vector<std::uint32_t>& scratch,
                              std::vector<std::size_t>& out) const {
    collectSplittingTrees(forests_[f], &column, 1, scratch, out);
  }

  /// The variance forest's own pair. It sits outside forests_ and has no
  /// numTreesInForest entry, so it is addressed by numVarianceTrees() and
  /// reached through these rather than through a forest index. The pruning is
  /// the f >= 1 rule (no forest-0 exemption): the variance path carries no
  /// recorded subtract-then-add arithmetic to preserve, so skipping a tree no
  /// touched column reaches is the exact implementation, not an optimization.
  void varianceSurvivors(const std::size_t* touched, std::size_t numTouched,
                         std::vector<std::uint32_t>& scratch,
                         std::vector<std::size_t>& out) const {
    const VarianceForest& vf = *varianceForest_;
    if (touched == nullptr) {
      out.clear();
      out.resize(vf.numTrees);
      for (std::size_t j = 0; j < vf.numTrees; ++j) out[j] = j;
      return;
    }
    collectSplittingTrees(vf, touched, numTouched, scratch, out);
  }
  void varianceTreesSplittingOnColumn(std::size_t column,
                                      std::vector<std::uint32_t>& scratch,
                                      std::vector<std::size_t>& out) const {
    collectSplittingTrees(*varianceForest_, &column, 1, scratch, out);
  }

  /// Recover leaf parameters (from fits for scalar leaves, from the
  /// persisted blocks for vector ones; function-valued leaves keep their
  /// per-observation fits in place, so nothing is recovered), re-route every
  /// tree of every forest against the store's current codes, and report
  /// whether all leaves stay occupied and, on the monotone leaf, every tree's
  /// recovered values stay in order as the store now stands. touched names
  /// the columns the transaction moved (null for a whole-matrix swap); it
  /// drives the j-split pruning of forests past the first, which forest 0
  /// does not take. A single-forest chain therefore runs exactly the loop it
  /// always ran.
  ///
  /// movedCutPoints, when non-null, is the old grid of each column whose
  /// splits move onto the grid the store now holds, empty for every other
  /// column: each surviving tree's splits are moved first, by placement, with
  /// nothing merged, and a split whose interval is empty fails the tree.
  ///
  /// Writes no fit and no leaf value, and no rule but the positions it
  /// records in state, so undoSplitMoves and a repartition against the
  /// restored store undo it. The order is judged here for that reason: the
  /// rebuild phase is not undone.
  bool revalidateTrees(
      ForestRevalidation& state, const std::size_t* touched,
      std::size_t numTouched,
      const std::vector<std::vector<double>>* movedCutPoints = nullptr,
      SplitPlacement placement = SplitPlacement::byPosition) {
    state.params.resize(forests_.size());
    state.survivors.resize(forests_.size());
    std::vector<std::uint32_t> census;
    bool allValid = true;
    for (size_t f = 0; f < forests_.size() && allValid; ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      collectSurvivors(forest, f, touched, numTouched, census,
                       state.survivors[f]);
      TreeParameters& params = state.params[f];
      params.resize(forest.numTrees);
      const std::vector<std::size_t>& survivors = state.survivors[f];
      for (size_t k = 0; k < survivors.size() && allValid; ++k) {
        size_t t = survivors[k];
        recoverLeafParameters(forest, t, params[t]);
        if (movedCutPoints != nullptr &&
            !forest.trees[t].tryMapOldCutPointsOntoNew(
              data_, *movedCutPoints, placement, state.splitUndo)) {
          allValid = false;
          break;
        }
        forest.trees[t].repartitionSubtree(data_, 0);
        // a factor column's first missing value gives its axis a position
        // that can relate leaves the order did not
        allValid = forest.trees[t].bottomNodesAreOccupied() &&
                   monotoneLeavesInOrder(forest, t, params[t].data());
      }
    }
    // the variance forest, appended after the forests_ body: a homoscedastic
    // chain never takes the branch, so its path is the one it always ran
    if (allValid && varianceForest_ != nullptr)
      allValid = revalidateVarianceTrees(state, touched, numTouched, census,
                                         movedCutPoints, placement);
    return allValid;
  }

  /// The variance forest's validate phase: recover each surviving tree's
  /// node-indexed leaf factors through its LIVE partition FIRST, then
  /// repartition against the store's current codes and report occupancy. The
  /// order is the one refreshVarianceForest documents - the recovery reads the
  /// per-observation slab through each leaf's current members, so recovering
  /// after the repartition would read the new partition's members out of the
  /// old leaves' slots.
  ///
  /// Collapses nothing and scatters nothing: this
  /// half must be undoable by undoSplitMoves and a repartition alone, and
  /// factorByTree and combinedVariance stay untouched so a rollback restores
  /// the state exactly. movedCutPoints and placement are revalidateTrees'.
  bool revalidateVarianceTrees(
      ForestRevalidation& state, const std::size_t* touched,
      std::size_t numTouched, std::vector<std::uint32_t>& census,
      const std::vector<std::vector<double>>* movedCutPoints,
      SplitPlacement placement) {
    VarianceForest& vf = *varianceForest_;
    varianceSurvivors(touched, numTouched, census, state.varianceSurvivors);
    TreeParameters& params = state.varianceParams;
    params.resize(vf.numTrees);
    bool allValid = true;
    const std::vector<std::size_t>& survivors = state.varianceSurvivors;
    for (std::size_t k = 0; k < survivors.size() && allValid; ++k) {
      std::size_t j = survivors[k];
      recoverVarianceLeafValues(vf, j, params[j]);
      if (movedCutPoints != nullptr &&
          !vf.trees[j].tryMapOldCutPointsOntoNew(data_, *movedCutPoints,
                                                 placement, state.splitUndo))
        return false;
      vf.trees[j].repartitionSubtree(data_, 0);
      allValid = vf.trees[j].bottomNodesAreOccupied();
    }
    return allValid;
  }

  /// Second phase of a successful transaction: rewrite tree fits from the
  /// parameters revalidateTrees recovered, over the same survivor lists.
  /// Those parameters are installed as recovered: revalidateTrees has found
  /// every monotone tree in order at them, and nothing here is put back.
  /// Node averages are left stale; run() recomputes them from current
  /// residuals before any use. Function-valued leaves only refresh the
  /// covariate gather: their per-observation fits are the parameters and stay
  /// in place (the next sweep's draws replace them under the new values).
  /// The rows whose total the rebuild moves in any forest, by rounding
  /// included, are marked.
  void rebuildFitsFromParameters(ForestRevalidation& state) {
    std::vector<double> previousTotals;
    for (const Forest<L, ResidT>& forest : forests_)
      previousTotals.insert(previousTotals.end(), forest.totalFits.begin(),
                            forest.totalFits.end());
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      TreeParameters& params = state.params[f];
      const std::vector<std::size_t>& survivors = state.survivors[f];
      if constexpr (L::hasFunctionParams) {
        (void) params;
        (void) survivors;
        forest.leaf.regatherTrainingCovariates(data_);
      } else {
        // vector leaves read raw covariate values: pick up the installed ones
        if constexpr (L::hasVectorParams)
          forest.leaf.regatherTrainingCovariates(data_);
        for (size_t k = 0; k < survivors.size(); ++k) {
          size_t t = survivors[k];
          // the subtract reads the pre-reroute (mu, leafOf) pair, exactly the
          // cached fits totalFits still sums; the map then tracks the
          // repartition revalidateTrees performed
          subtractTreeFitsFromTotal(forest, t);
          setTreeFits(forest, t, params[t]);
          if constexpr (leafIsConstant) {
            installLeafOfAndAddToTotal(forest, t);
          } else {
            addTreeFitsToTotal(forest, t);
          }
        }
      }
    }
    const double* previous = previousTotals.data();
    for (const Forest<L, ResidT>& forest : forests_) {
      for (size_t i = 0; i < forest.totalFits.size(); ++i)
        if (forest.totalFits[i] != previous[i]) response_->markRow(i);
      previous += forest.totalFits.size();
    }
    if (varianceForest_) rebuildVarianceFactors(state);
  }

  /// The variance forest's rebuild phase: scatter each surviving tree's
  /// recovered factors through the partition the validate phase installed,
  /// and recompute s^2(x) as the fresh product. A pruned tree keeps its slab
  /// entries, which its unchanged partition still describes, so the product is
  /// the same one it would have been round tripped to. A row whose product
  /// moves is marked.
  void rebuildVarianceFactors(const ForestRevalidation& state) {
    VarianceForest& vf = *varianceForest_;
    std::size_t n = data_.numObservations;
    for (std::size_t k = 0; k < state.varianceSurvivors.size(); ++k) {
      std::size_t j = state.varianceSurvivors[k];
      Tree& tree = vf.trees[j];
      const std::vector<double>& leafValues = state.varianceParams[j];
      double* factor = vf.factorByTree.data() + j * n;
      tree.bottomScratch.clear();
      tree.fillBottom(0, tree.bottomScratch);
      for (std::int32_t b : tree.bottomScratch) {
        double h = leafValues[static_cast<std::size_t>(b)];
        const Node& node = tree.at(b);
        for (std::size_t m = node.begin; m < node.end; ++m)
          factor[tree.indices[m]] = h;
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      double product = 1.0;
      for (std::size_t j = 0; j < vf.numTrees; ++j)
        product *= vf.factorByTree[j * n + i];
      if (product != vf.combinedVariance[i]) response_->markRow(i);
      vf.combinedVariance[i] = product;
    }
  }

  /// Rollback re-route: restore partitions consistent with the store after
  /// the sampler has restored its old codes.
  void repartitionTrees() {
    for (Forest<L, ResidT>& forest : forests_) {
      // the restored raw values re-gather to exactly the old covariates
      if constexpr (L::hasVectorParams || L::hasFunctionParams)
        forest.leaf.regatherTrainingCovariates(data_);
      for (size_t t = 0; t < forest.numTrees; ++t)
        forest.trees[t].repartitionSubtree(data_, 0);
    }
    // the variance trees the validate phase re-routed. Load-bearing: without
    // it a rejected transaction leaves s^2(x) routed by the proposal. Nothing
    // else has to be put back - the validate phase leaves factorByTree and
    // combinedVariance alone, so restoring the partition restores the state.
    if (varianceForest_)
      for (Tree& tree : varianceForest_->trees)
        tree.repartitionSubtree(data_, 0);
  }

  /// First phase of a whole-data replacement: recover every forest's leaf
  /// parameters, one set per forest in forest order, against the current
  /// fits and partitions, before the store or any per-observation storage
  /// moves.
  ///
  /// Not for a coupling that carries amplitudes, as applyNewData is not: each
  /// forest's amplitude basis is held at the observation count it was
  /// installed at, so a replacement that moves n would over-read every basis
  /// and a fixed-n one would re-pair old bases with new rows. The bases would
  /// have to arrive in the same call, so the caller refuses the shape.
  void recoverTreeParameters(ForestParameters& params) {
    assert(combiner_ == nullptr || combiner_->totalAmplitudes() == 0);
    params.resize(forests_.size());
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      params[f].resize(forest.numTrees);
      for (size_t t = 0; t < forest.numTrees; ++t)
        recoverLeafParameters(forest, t, params[f][t]);
    }
  }

  /// Companion first phase for the variance forest: the node-indexed leaf
  /// factors of every variance tree, read through the LIVE partition. The
  /// recovery strides the per-observation slab by data_.numObservations, so it
  /// cannot wait until applyNewData - by then the store carries the
  /// replacement count and the stride is wrong. Left empty (and unread) off a
  /// variance forest.
  void recoverVarianceParameters(TreeParameters& params) {
    if (varianceForest_ == nullptr) return;
    VarianceForest& vf = *varianceForest_;
    params.resize(vf.numTrees);
    for (std::size_t j = 0; j < vf.numTrees; ++j)
      recoverVarianceLeafValues(vf, j, params[j]);
  }

  /// Second phase, after the shared store holds the new predictors and
  /// freshly rebuilt cuts: swap the response state (sigma is preserved on
  /// the original scale), resize per-observation storage, remap split
  /// indices onto the new cut grid, re-route, and collapse anything left
  /// invalid or empty, in every forest. Node averages are left stale; run()
  /// recomputes them. \p params holds recoverTreeParameters' sets, one per
  /// forest. varianceParams carries recoverVarianceParameters' factors and is
  /// read only under a variance forest. Not for a coupling that carries
  /// amplitudes (recoverTreeParameters). A coupling that owns its counts
  /// takes the new rows' counts, weights and category offsets from
  /// replacement.categoryCounts and the weights (ForestCombiner::resizeRows).
  ///
  /// A whole-data replacement ALWAYS re-anchors the gaussian transform - there
  /// is no updateScale to pin it with - so a variance forest is re-anchored
  /// with it, at the end, exactly as a re-anchoring response or offset swap
  /// does it.
  ///
  /// The saved draws in \p kept stay the functions they were: a linear
  /// leaf's are rewritten into the re-derived standardization, and every
  /// leaf's into the re-derived transform (restateSavedDraws). A gp leaf's
  /// saved draws replay only under the standardization they were drawn with
  /// and are not rewritten into another.
  ///
  /// \p raisedMissing, when non-null, marks the columns the replacement first
  /// gave a missing value: their rules draw their directions, live and saved
  /// (drawMissingDirections), before the trees are remapped and collapsed, so
  /// a collapse merges under the directions the rows are routed by.
  ///
  /// \p replacement says whether the transform and the standardization are
  /// derived, kept or supplied, and how the splits of oldCutPoints' columns
  /// move; a transform or standardization equal to the one in force moves no
  /// saved draw and no coefficient. A derived standardization is read over
  /// \p leafRows.derive, which the caller has found to hold enough of every
  /// covariate it derives; the mark of the one in force over the old rows in
  /// and of the one taken over the new (ReplacementLeafRows).
  ///
  /// The per-row storage of the trees and their fits is sized first. Where
  /// the row count is unchanged nothing is sized, and an exception leaves the
  /// trees re-routed before it re-routed, and the tree being re-routed and
  /// every one after it a single leaf (settleAfterAllocationFailure), the
  /// leaf covariates gathered again from the store. Where it changed, that
  /// storage, the response's and the leaf covariates are sized in turn, and
  /// an exception between them is not settled; nor is one out of a
  /// coupling's per-row buffers, which can allocate at either count.
  void applyNewData(const double* y, const double* weights,
                    const double* offset,
                    const std::vector<std::vector<double>>& oldCutPoints,
                    ForestParameters& params,
                    const TreeParameters& varianceParams,
                    SavedDrawSlots kept = SavedDrawSlots(),
                    const std::uint8_t* raisedMissing = nullptr,
                    const DataReplacement& replacement = {},
                    const ReplacementLeafRows& leafRows = {}) {
    assert(combiner_ == nullptr || combiner_->totalAmplitudes() == 0);
    size_t n = data_.numObservations;
    // every forest's totals are sized to the chain's rows, a forest of no
    // trees included
    bool numObservationsChanged = forests_[0].totalFits.size() != n;
    bool varianceCountChanged =
      varianceForest_ && varianceForest_->numObservations() != n;
    if (numObservationsChanged) {
      for (Forest<L, ResidT>& forest : forests_) {
        forest.indexBuffer.resize(n * forest.numTrees);
        if constexpr (leafIsConstant)
          forest.leafOf.assign(n * forest.numTrees, 0);
        else
          forest.treeFits.resize(n * forest.numTrees);
        forest.totalFits.resize(n);
        forest.treeY.resize(n);
      }
    }
    // the variance forest lives outside forests_ and pins seven n-sized
    // allocations at the creation count, so a replacement data set of a
    // different length overruns them (meanWeights_ first, in formMeanWeights)
    if (varianceCountChanged) resizeVarianceStorage(n);
    try {
      replaceData(y, weights, offset, oldCutPoints, params, varianceParams,
                  kept, raisedMissing, replacement, leafRows,
                  numObservationsChanged, varianceCountChanged);
    } catch (...) {
      // the store holds the replacement's values, which covariates gathered
      // before the leaf was reinitialized do not
      if constexpr (L::hasVectorParams || L::hasFunctionParams)
        if (!numObservationsChanged)
          for (Forest<L, ResidT>& forest : forests_)
            forest.leaf.regatherTrainingCovariates(data_);
      settleAfterAllocationFailure();
      throw;
    }
    clearRebuildMarks();
  }

  /// applyNewData past its sizing; \p numObservationsChanged and
  /// \p varianceCountChanged say the storage moved.
  void replaceData(const double* y, const double* weights,
                   const double* offset,
                   const std::vector<std::vector<double>>& oldCutPoints,
                   ForestParameters& params,
                   const TreeParameters& varianceParams, SavedDrawSlots kept,
                   const std::uint8_t* raisedMissing,
                   const DataReplacement& replacement,
                   const ReplacementLeafRows& leafRows,
                   bool numObservationsChanged, bool varianceCountChanged) {
    size_t n = data_.numObservations;
    // every tree indexes rows the store no longer holds until it is re-routed
    markRebuildAt(0, 0);

    // each forest's old standardization, its mark read at the old rows in
    std::vector<LeafStandardization> previousStandardizations;
    if constexpr (L::hasVectorParams)
      for (Forest<L, ResidT>& forest : forests_)
        previousStandardizations.push_back(
          forest.leaf.standardization(leafRows.before));

    weights_ = weights;
    double previousSigmaScale = varianceScaleAnchor();
    double previousScale = response_->fitScale();
    double previousShift = response_->fitShift();
    // a binomial response reads its new trials over the new rows, and the
    // read-offs its new trials times the weights
    if (replacement.trials != nullptr)
      composeTrialCounts(replacement.trials, weights, n, trialCounts_);
    if (replacement.range == DerivedValueChoice::derive) {
      response_->setData(y, offset, weights, replacement.trials, n, &sigma_);
    } else {
      double min = replacement.rangeMin, max = replacement.rangeMax;
      if (replacement.range == DerivedValueChoice::keep)
        response_->getScale(min, max);
      response_->setDataInScale(y, offset, weights, replacement.trials, n,
                                &sigma_, min, max);
    }
    // the data's scale moved with the transform
    translateNamedSds();

    // a coupling that owns its counts takes the new rows' buffers; the host
    // installs their mask afterward, as on every family
    if (const CategoryCounts* rows = replacement.categoryCounts) {
      combiner_->resizeRows();
      combiner_->setCounts(rows->counts, rows->trials);
      combiner_->setWeights(weights);
      combiner_->setCategoryOffset(rows->offset);
      combiner_->setCategoryTestOffset(rows->testOffset);
    }

    // standardization constants derived over the replacement data, kept or
    // taken, as the grid is, and the covariates gathered for its rows under
    // them. A linear leaf's coefficients, live and saved, are
    // rewritten into them, so each leaf stays the function of the raw
    // covariates it was; equal constants move nothing. Function-valued
    // parameters are per-observation fits over the OLD data, so they
    // cold-start at zero instead (the next sweep's draws replace them);
    // structures still carry through the split remap.
    std::vector<double> held;
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      misc_setVectorToConstant(forest.totalFits.data(), n, 0.0);
      forest.totalFitsScale = 1.0;
      if constexpr (L::hasVectorParams) {
        forest.leaf.reinitialize(
          data_, replacementStandardization(forest.leaf, replacement, held),
          leafRows.derive);
        convertLinearForest(forest, params[f], previousStandardizations[f],
                            kept, leafRows.after);
      } else if constexpr (L::hasFunctionParams) {
        forest.leaf.reinitialize(
          data_, replacementStandardization(forest.leaf, replacement, held),
          leafRows.derive);
        for (size_t t = 0; t < forest.numTrees; ++t)
          params[f][t].assign(forest.trees[t].nodes.size(), 0.0);
      }
    }
    (void) leafRows;

    // once over every forest and saved draw, so the generator advances as a
    // single draw over them all
    if (raisedMissing != nullptr) drawMissingDirections(raisedMissing, kept);
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      size_t paramStride = 1;
      if constexpr (L::hasVectorParams) paramStride = forest.leaf.numParams();
      for (size_t t = 0; t < forest.numTrees; ++t) {
        markRebuildAt(f, t);
        forest.trees[t].mapOldCutPointsOntoNew(data_, oldCutPoints,
                                               params[f][t], paramStride,
                                               replacement.placement);
        if (numObservationsChanged)
          forest.trees[t].resetObservations(forest.indexBuffer.data() + t * n,
                                            n);
        forest.trees[t].repartitionSubtree(data_, 0);
        forest.trees[t].collapseEmptyNodes(data_, response_->workingWeights(),
                                           params[f][t], paramStride);
        repairInfeasibleMonotoneTree(forest, t, params[f][t]);
        if constexpr (!L::hasVectorParams) {
          setTreeFitsFromParameters(forest, t, params[f][t]);
        } else {
          forest.paramsByTree[t] = params[f][t];
          setTreeFitsFromParameterBlocks(forest, t, params[f][t]);
        }
        if constexpr (leafIsConstant) rebuildLeafOf(forest, t);
        addTreeFitsToTotal(forest, t);
      }
    }
    // the variance trees still index rows the store no longer holds
    if (varianceForest_)
      markVarianceRebuildAt(0);
    else
      clearRebuildMarks();

    resizeTestStorage();

    // re-anchor the variance forest, sized above, through the rebuilt grid
    // with the factors recovered before the store moved. Appended after the
    // mean forests: nothing above it moves, so a homoscedastic chain draws
    // what it drew.
    if (varianceForest_) {
      refreshVarianceForest(&oldCutPoints, &varianceParams,
                            varianceCountChanged, replacement.placement);
      clearRebuildMarks();
      // the refresh re-routes the recovered factors through the new partition,
      // which is scale-free: they are still in the ABANDONED working units and
      // the prior is still stated against them, while response_->setData has
      // rewritten the pinned sigma as a ratio of the two transforms. The one
      // re-anchor restates all three. It runs LAST because the carry
      // multiplies the routed factors, which the refresh has to have written.
      // The test surface is deliberately not carried: resizeTestStorage has
      // already reset it to the identity the next recorded sweep rebuilds from
      // the factors, which is what creation on the replacement data leaves.
      reanchorVarianceForest(previousSigmaScale, /*carryTestSurface=*/false);
    }
    restateSavedDraws(previousScale, previousShift, kept);
  }

  /// The standardization a whole-data replacement hands \p leaf to
  /// reinitialize: none, which derives it; the one in force
  /// (heldStandardization); or the host's.
  static SuppliedStandardization replacementStandardization(
      const L& leaf, const DataReplacement& replacement,
      std::vector<double>& held) {
    if (replacement.standardization == DerivedValueChoice::supply)
      return replacement.suppliedStandardization;
    if (replacement.standardization == DerivedValueChoice::derive) return {};
    return heldStandardization(leaf, held, nullptr);
  }

  /// The standardization \p leaf holds, copied into \p held, since
  /// reinitialize overwrites the leaf's own before it reads what it is
  /// handed, with a center and lengthscale that are not a number, which
  /// derive, at each covariate whose predictor column \p derive marks (a
  /// byte per predictor; null marks none).
  static SuppliedStandardization heldStandardization(
      const L& leaf, std::vector<double>& held, const std::uint8_t* derive) {
    std::size_t q = leaf.numCovariates();
    held.assign(leaf.covariateMeans().begin(), leaf.covariateMeans().end());
    held.insert(held.end(), leaf.covariateSds().begin(),
                leaf.covariateSds().end());
    if constexpr (L::hasFunctionParams)
      held.insert(held.end(), leaf.lengthscales().begin(),
                  leaf.lengthscales().end());
    for (std::size_t j = 0; derive != nullptr && j < q; ++j) {
      if (derive[leaf.covariateColumns()[j]] == 0) continue;
      held[j] = std::numeric_limits<double>::quiet_NaN();
      if constexpr (L::hasFunctionParams) held[2 * q + j] = held[j];
    }
    SuppliedStandardization result{held.data(), held.data() + q, nullptr};
    if constexpr (L::hasFunctionParams) result.lengthscales = held.data() + 2 * q;
    return result;
  }

  /// Rewrites \p forest's linear coefficients from the standardization
  /// \p previous into the one its leaf holds now, its mark read at the rows
  /// \p rows reads, the live \p blocks (per tree, indexed by node, intercept
  /// first) and the saved draws in \p kept, so that each leaf stays the
  /// function of the raw covariates it was. Equal standardizations move
  /// nothing.
  void convertLinearForest(Forest<L, ResidT>& forest, TreeParameters& blocks,
                           const LeafStandardization& previous,
                           SavedDrawSlots kept, const LeafRows& rows) {
    LeafStandardization current = forest.leaf.standardization(rows);
    if (previous == current) return;
    size_t numParams = forest.leaf.numParams();
    for (size_t t = 0; t < forest.numTrees; ++t)
      for (size_t b = 0; b + numParams <= blocks[t].size(); b += numParams)
        convertLinearCoefficients(blocks[t][b], blocks[t].data() + b + 1,
                                  previous, current,
                                  /*keepWithoutSpread=*/true);
    size_t capacity = savedTreeCapacity();
    size_t count = std::min(kept.count, capacity);
    for (size_t i = 0; i < count; ++i) {
      size_t base = ((kept.first + i) % capacity) * forest.numTrees;
      for (size_t t = base; t < base + forest.numTrees; ++t)
        convertFlatLinearTree(forest.savedTrees[t], forest.savedTreeParams[t],
                              previous, current,
                              /*keepWithoutSpread=*/false);
    }
  }

  /// Derives every forest's leaf covariate standardization again over the
  /// covariates the store holds at the rows \p rows reads, its mark read
  /// before and after at the same rows, a gp leaf's
  /// lengthscales with it where its model supplies none, at the covariates
  /// whose predictor column \p replaced marks (a byte per predictor; null
  /// marks every one), the others held, and rewrites a linear leaf's
  /// coefficients, live and the saved draws in \p kept, into it
  /// (convertLinearForest), the fits rebuilt from them. A marked covariate
  /// must hold two distinct values over those rows; the caller holds one
  /// that does not by leaving it unmarked (Sampler::rederiveStandardization).
  /// A gp leaf's per-observation fits stay as they are; its saved draws,
  /// which replay only under the kernel they were drawn with, are the
  /// caller's to refuse.
  ///
  /// A throw part way can leave a leaf's constants partly derived and its
  /// live coefficients partly rewritten; the covariates, test ones too, are
  /// then gathered again under the constants the leaf holds and every
  /// tree's fits rewritten from its blocks, so each tree is the function its
  /// blocks give there. A saved draw the rewrite had not reached keeps its
  /// old basis. Every row is marked, the fits moving by rounding.
  void rederiveStandardization(SavedDrawSlots kept,
                               const std::uint8_t* replaced,
                               const LeafRows& rows) {
    static_assert(L::hasVectorParams || L::hasFunctionParams,
                  "only a leaf that takes covariates has constants to derive");
    response_->markEveryRow();
    try {
      rederiveEveryStandardization(kept, replaced, rows);
    } catch (...) {
      // the test covariates keep their count, so this allocates nothing
      for (Forest<L, ResidT>& forest : forests_)
        forest.leaf.rebuildTestCovariates(data_);
      settleEveryTreeInPlace(false, false);
      throw;
    }
  }

  /// rederiveStandardization's body, outside its settle; a leaf that takes
  /// covariates only.
  void rederiveEveryStandardization(SavedDrawSlots kept,
                                    const std::uint8_t* replaced,
                                    const LeafRows& rows) {
    std::vector<double> held;
    for (Forest<L, ResidT>& forest : forests_) {
      SuppliedStandardization supplied =
        replaced == nullptr
          ? SuppliedStandardization{}
          : heldStandardization(forest.leaf, held, replaced);
      if constexpr (L::hasVectorParams) {
        size_t n = data_.numObservations;
        LeafStandardization previous = forest.leaf.standardization(rows);
        forest.leaf.reinitialize(data_, supplied, rows);
        convertLinearForest(forest, forest.paramsByTree, previous, kept, rows);
        misc_setVectorToConstant(forest.totalFits.data(), n, 0.0);
        forest.totalFitsScale = 1.0;
        for (size_t t = 0; t < forest.numTrees; ++t) {
          setTreeFitsFromParameterBlocks(forest, t, forest.paramsByTree[t]);
          addTreeFitsToTotal(forest, t);
        }
      } else {
        forest.leaf.reinitialize(data_, supplied, rows);
      }
    }
  }

  /// The first-sight draw: the store has just raised the missing-value flag
  /// of the columns \p raised marks (a byte per predictor), and every rule
  /// already on one of them, drawn while no value could be missing there,
  /// takes a direction with probability one half from this chain's generator
  /// (Tree::drawMissingDirections). The live trees draw first - forests in
  /// order, trees in order, then the variance forest's - and then the saved
  /// draws in \p kept, oldest first, each draw's forests and then its variance
  /// trees: a saved draw was made given data under which no row reached a
  /// direction, so its conditional there is the prior too, and predict routes
  /// a missing value through every saved draw. A saved rule that splits the
  /// missing value alone, which only another sampler's state can have put
  /// there, keeps its direction (drawFlatMissingDirections). A column whose
  /// flag was already up must not be marked: its directions are the chain's
  /// state.
  /// Partitions and fits are left to the caller's refresh. \p record, when
  /// non-null, receives what swapMissingDirections needs to take the draw
  /// back.
  void drawMissingDirections(const std::uint8_t* raised, SavedDrawSlots kept,
                             MissingDirectionDraw* record = nullptr) {
    if (record != nullptr) {
      record->live.clear();
      record->pools.clear();
      record->saved.clear();
      record->rngState.resize(ext_rng_getSerializedStateLength(rng_));
      if (!record->rngState.empty())
        ext_rng_writeSerializedState(rng_, record->rngState.data());
    }
    std::vector<std::uint32_t> blocked(data_.numPredictors, 0);
    auto drawLive = [&](Tree& tree) {
      std::size_t mark = tree.maskPoolMark();
      tree.drawMissingDirections(
        data_, raised, rng_, blocked.data(),
        [&](std::int32_t node, std::uint64_t bits) {
          if (record != nullptr) record->live.push_back({&tree, node, bits});
        });
      if (record != nullptr && tree.maskPoolMark() != mark)
        record->pools.push_back({&tree, mark});
    };
    auto onSavedChange = [&](FlatNode& node, std::uint8_t flags) {
      if (record != nullptr) record->saved.push_back({&node, flags});
    };
    for (Forest<L, ResidT>& forest : forests_)
      for (std::size_t t = 0; t < forest.numTrees; ++t)
        drawLive(forest.trees[t]);
    if (varianceForest_)
      for (Tree& tree : varianceForest_->trees) drawLive(tree);

    std::size_t capacity = savedTreeCapacity();
    std::size_t count = std::min(kept.count, capacity);
    bool pooled = data_.hasPooledCategorical;
    for (std::size_t i = 0; i < count; ++i) {
      std::size_t slot = (kept.first + i) % capacity;
      for (Forest<L, ResidT>& forest : forests_)
        for (std::size_t t = 0; t < forest.numTrees; ++t) {
          std::size_t s = slot * forest.numTrees + t;
          drawFlatMissingDirections(
            forest.savedTrees[s].data(), data_, raised, rng_, blocked.data(),
            pooled ? forest.savedTreeMasks[s].data() : nullptr, onSavedChange);
        }
      if (varianceForest_) {
        VarianceForest& vf = *varianceForest_;
        for (std::size_t j = 0; j < vf.numTrees; ++j) {
          std::size_t s = slot * vf.numTrees + j;
          drawFlatMissingDirections(
            vf.savedTrees[s].data(), data_, raised, rng_, blocked.data(),
            pooled ? vf.savedTreeMasks[s].data() : nullptr, onSavedChange);
        }
      }
    }
  }

  /// Whether drawFlatMissingDirections can walk every flat tree of \p state,
  /// live and saved, mean and variance: each well formed, with a mask channel
  /// where its block has one. It recurses by the records alone, with no
  /// bound. A state that fails here fails stateIsValid, but for one case:
  /// of a chain with no variance forest stateIsValid asks that the variance
  /// tree blocks be empty and reads no variance mask block, so a state that
  /// holds a variance mask block and no variance tree fails here alone.
  bool flatTreesAreWalkable(const ChainStateData& state) const {
    auto walkable = [&](const std::vector<std::vector<FlatNode>>& trees,
                        const std::vector<std::vector<std::uint64_t>>& masks) {
      if (!masks.empty() && masks.size() != trees.size()) return false;
      for (std::size_t t = 0; t < trees.size(); ++t)
        if (!flatTreeIsWellFormed(data_, trees[t].data(), trees[t].size(),
                                  masks.empty() ? nullptr : masks[t].data(),
                                  masks.empty() ? 0 : masks[t].size()))
          return false;
      return true;
    };
    for (const ForestStateData& fs : state.forests)
      if (!walkable(fs.trees, fs.treeMasks) ||
          !walkable(fs.savedTrees, fs.savedTreeMasks))
        return false;
    return walkable(state.varianceTrees, state.varianceTreeMasks) &&
           walkable(state.savedVarianceTrees, state.savedVarianceTreeMasks);
  }

  /// drawFlatMissingDirections over trees [first, first + count) of a flat
  /// block and its mask channels, the coins this chain's generator's, with
  /// the sides of \p unseen's levels where it is non-null.
  void drawFlatDirections(std::vector<std::vector<FlatNode>>& trees,
                          std::vector<std::vector<std::uint64_t>>& masks,
                          std::size_t first, std::size_t count,
                          const std::uint8_t* raised, std::uint32_t* blocked,
                          const UnseenCategories* unseen = nullptr) {
    auto unrecorded = [](FlatNode&, std::uint8_t) {};
    UnseenCategories unseenBlocked;
    if (unseen != nullptr)
      for (const std::vector<std::uint32_t>& levels : *unseen)
        unseenBlocked.emplace_back(levels.size(), 0);
    UnseenDraw draw{unseen != nullptr ? *unseen : unseenBlocked,
                    unseenBlocked};
    for (std::size_t t = first; t < first + count; ++t)
      drawFlatMissingDirections(trees[t].data(), data_, raised, rng_, blocked,
                                masks.empty() ? nullptr : masks[t].data(),
                                unrecorded, unseen != nullptr ? &draw : nullptr);
  }

  /// The warm start's draw: \p state holds the trees a donor gives this
  /// chain, grown where the columns \p raised marks could hold no missing
  /// value, as this sampler's can, and, where \p unseen is non-null, without
  /// the levels it names. Every rule on such a column takes a direction with
  /// probability one half from this chain's own generator, and each such
  /// level reaching a rule on its column a side the same way, after the
  /// missing direction (drawFlatMissingDirections): the mean trees by forest
  /// and then the variance trees, so chains given one donor draw take their
  /// own sides. Requires flatTreesAreWalkable. The generator is left past the
  /// coins: a caller that then refuses the start puts it back. A state's
  /// completion draws its live trees through here too, naming no level.
  void drawDonorMissingDirections(ChainStateData& state,
                                  const std::uint8_t* raised,
                                  const UnseenCategories* unseen = nullptr) {
    std::vector<std::uint32_t> blocked(data_.numPredictors, 0);
    for (ForestStateData& fs : state.forests)
      drawFlatDirections(fs.trees, fs.treeMasks, 0, fs.trees.size(), raised,
                         blocked.data(), unseen);
    drawFlatDirections(state.varianceTrees, state.varianceTreeMasks, 0,
                       state.varianceTrees.size(), raised, blocked.data(),
                       unseen);
  }

  /// A warm start's cut back (cutBackFlatTree) of the live trees in \p state,
  /// a donor's trees as read or relabeled onto this store's columns: each
  /// mean tree, a linear leaf's slopes merged beside its intercept, and each
  /// variance tree, its factors merged geometrically, the rows weighed by
  /// their working weights as a forced install's collapse weighs them.
  /// \p raised and \p unseen (null for none) are what
  /// drawDonorMissingDirections draws afterwards. \p cut receives the trees
  /// cut. Returns whether it cut any.
  bool cutBackDonorTrees(ChainStateData& state, const std::uint8_t* raised,
                         const UnseenCategories* unseen,
                         DonorCutBack& cut) const {
    const double* weights = response_->workingWeights();
    bool any = false;
    cut.forests.assign(state.forests.size(), {});
    for (std::size_t f = 0; f < state.forests.size(); ++f) {
      ForestStateData& fs = state.forests[f];
      std::size_t numSlopes = 0;
      if constexpr (L::hasVectorParams) numSlopes = singleLeafParams(f);
      cut.forests[f].assign(fs.trees.size(), 0);
      for (std::size_t t = 0; t < fs.trees.size(); ++t) {
        std::vector<double>* slopes =
          numSlopes > 0 && t < fs.treeParams.size() ? &fs.treeParams[t]
                                                    : nullptr;
        std::vector<std::uint64_t>* masks =
          t < fs.treeMasks.size() ? &fs.treeMasks[t] : nullptr;
        cut.forests[f][t] = cutBackFlatTree(data_, weights, fs.trees[t],
                                            slopes, numSlopes, masks, raised,
                                            unseen);
        any = any || cut.forests[f][t] != 0;
      }
    }
    cut.variance.assign(state.varianceTrees.size(), 0);
    for (std::size_t j = 0; j < state.varianceTrees.size(); ++j) {
      std::vector<std::uint64_t>* masks = j < state.varianceTreeMasks.size()
        ? &state.varianceTreeMasks[j] : nullptr;
      cut.variance[j] = cutBackFlatTree<GeometricMerge>(
        data_, weights, state.varianceTrees[j], nullptr, 0, masks, raised,
        unseen);
      any = any || cut.variance[j] != 0;
    }
    return any;
  }

  /// Completes \p state, a copy of a state about to be installed, with the
  /// directions it was stored without: \p raised marks the columns that
  /// could hold no missing value where it was stored and can here, and every
  /// rule on one takes a direction with probability one half, as the first
  /// missing value would have given it (drawMissingDirections) and in that
  /// order - the live trees by forest, the variance trees, then the draws
  /// \p kept names in the state's own ring, oldest first. The coins are the
  /// state's: its generator is read where its bytes are this chain's kind,
  /// this chain's own position standing in where they are not, and \p state
  /// leaves holding the bytes past the coins, which its install puts in
  /// place. This chain's generator, and all else of it, is as it was on
  /// every exit. Requires flatTreesAreWalkable and a state whose saved
  /// blocks name one capacity (savedStateCapacity).
  void completeMissingDirections(ChainStateData& state,
                                 const std::uint8_t* raised,
                                 SavedDrawSlots kept) {
    struct GeneratorGuard {
      ext_rng* rng;
      std::vector<unsigned char> bytes;
      explicit GeneratorGuard(ext_rng* rng)
        : rng(rng), bytes(ext_rng_getSerializedStateLength(rng)) {
        if (!bytes.empty()) ext_rng_writeSerializedState(rng, bytes.data());
      }
      ~GeneratorGuard() {
        if (!bytes.empty()) ext_rng_readSerializedState(rng, bytes.data());
      }
    } own(rng_);
    if (!own.bytes.empty() && state.rngState.size() == own.bytes.size())
      ext_rng_readSerializedState(rng_, state.rngState.data());

    drawDonorMissingDirections(state, raised);
    std::vector<std::uint32_t> blocked(data_.numPredictors, 0);
    std::size_t capacity = forests_[0].numTrees == 0
      ? 0 : state.forests[0].savedTrees.size() / forests_[0].numTrees;
    for (std::size_t i = 0; i < kept.count; ++i) {
      std::size_t slot = (kept.first + i) % capacity;
      for (std::size_t f = 0; f < forests_.size(); ++f)
        drawFlatDirections(state.forests[f].savedTrees,
                           state.forests[f].savedTreeMasks,
                           slot * forests_[f].numTrees, forests_[f].numTrees,
                           raised, blocked.data());
      if (varianceForest_)
        drawFlatDirections(state.savedVarianceTrees,
                           state.savedVarianceTreeMasks,
                           slot * varianceForest_->numTrees,
                           varianceForest_->numTrees, raised, blocked.data());
    }
    state.rngState.resize(own.bytes.size());
    if (!own.bytes.empty())
      ext_rng_writeSerializedState(rng_, state.rngState.data());
  }

  /// Exchanges the two sides of a first-sight draw: taken back when the draw
  /// is in force, every direction and the generator bit for bit as they were
  /// before it, and put on again when it is not. Requires the trees' rules
  /// and the saved-tree store untouched since the record was written or last
  /// swapped.
  void swapMissingDirections(MissingDirectionDraw& record) {
    for (MissingDirectionDraw::LiveRule& rule : record.live)
      std::swap(rule.tree->at(rule.node).rule.bits, rule.bits);
    for (MissingDirectionDraw::SavedRule& rule : record.saved)
      std::swap(rule.node->flags, rule.flags);
    if (record.rngState.empty()) return;
    std::vector<unsigned char> current(record.rngState.size());
    ext_rng_writeSerializedState(rng_, current.data());
    ext_rng_readSerializedState(rng_, record.rngState.data());
    record.rngState.swap(current);
  }

  /// Gives back the pool words a first-sight draw took, for a draw that has
  /// been taken back and will not be put on again; the record is spent.
  void releaseMissingDirections(MissingDirectionDraw& record) {
    for (const MissingDirectionDraw::PoolMark& pool : record.pools)
      pool.tree->truncateMaskPool(pool.mark);
    record = MissingDirectionDraw();
  }

  /// Unconditional refresh: re-route and collapse any node an empty leaf
  /// leaves behind, merging leaf parameters into the collapsed node.
  /// Function-valued leaves keep their per-observation fits (they remain a
  /// coherent state under any partition) and collapse structure only. Every
  /// row is marked.
  ///
  /// movedCutPoints, when non-null, is the old grid of each column whose
  /// splits move onto the grid the store now holds, empty for every other
  /// column; each tree's splits are moved by placement before it is
  /// re-routed, a split whose interval is empty merging there
  /// (Tree::mapOldCutPointsOntoNew). A monotone tree the refresh leaves out
  /// of order is merged where the order breaks (repairInfeasibleMonotoneTree).
  ///
  /// An exception part way leaves the trees refreshed before it refreshed,
  /// and the tree being refreshed and every one after it a single leaf
  /// (settleAfterAllocationFailure).
  void forceRefreshTrees(
      const std::vector<std::vector<double>>* movedCutPoints = nullptr,
      SplitPlacement placement = SplitPlacement::byPosition) {
    response_->markEveryRow();
    try {
      refreshEveryTree(movedCutPoints, placement);
    } catch (...) {
      settleAfterAllocationFailure();
      throw;
    }
    clearRebuildMarks();
  }

  /// forceRefreshTrees' re-route, tree by tree.
  void refreshEveryTree(
      const std::vector<std::vector<double>>* movedCutPoints,
      SplitPlacement placement) {
    size_t n = data_.numObservations;
    // every tree still holds the partition its fits were drawn on, so a
    // merge at the move weighs leaves by their rows, as the collapse does
    const Tree::LiveRows liveRows{response_->workingWeights()};

    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      markRebuildAt(f, 0);
      misc_setVectorToConstant(forest.totalFits.data(), n, 0.0);
      forest.totalFitsScale = 1.0;

      if constexpr (L::hasFunctionParams) {
        forest.leaf.regatherTrainingCovariates(data_);
        std::vector<double> dummyParams;
        for (size_t t = 0; t < forest.numTrees; ++t) {
          markRebuildAt(f, t);
          dummyParams.assign(forest.trees[t].nodes.size(), 0.0);
          if (movedCutPoints != nullptr)
            forest.trees[t].mapOldCutPointsOntoNew(
              data_, *movedCutPoints, dummyParams, 1, placement, &liveRows);
          forest.trees[t].repartitionSubtree(data_, 0);
          forest.trees[t].collapseEmptyNodes(data_, response_->workingWeights(),
                                             dummyParams);
          addTreeFitsToTotal(forest, t);
        }
      } else if constexpr (!L::hasVectorParams) {
        std::vector<double> paramByNode;
        for (size_t t = 0; t < forest.numTrees; ++t) {
          markRebuildAt(f, t);
          recoverParametersFromFits(forest, t, paramByNode);
          if (movedCutPoints != nullptr)
            forest.trees[t].mapOldCutPointsOntoNew(
              data_, *movedCutPoints, paramByNode, 1, placement, &liveRows);
          forest.trees[t].repartitionSubtree(data_, 0);
          forest.trees[t].collapseEmptyNodes(data_, response_->workingWeights(),
                                             paramByNode);
          repairInfeasibleMonotoneTree(forest, t, paramByNode);
          setTreeFitsFromParameters(forest, t, paramByNode);
          if constexpr (leafIsConstant) rebuildLeafOf(forest, t);
          addTreeFitsToTotal(forest, t);
        }
      } else {
        forest.leaf.regatherTrainingCovariates(data_);
        size_t numParams = forest.leaf.numParams();
        for (size_t t = 0; t < forest.numTrees; ++t) {
          markRebuildAt(f, t);
          if (movedCutPoints != nullptr)
            forest.trees[t].mapOldCutPointsOntoNew(
              data_, *movedCutPoints, forest.paramsByTree[t], numParams,
              placement, &liveRows);
          forest.trees[t].repartitionSubtree(data_, 0);
          forest.trees[t].collapseEmptyNodes(data_, response_->workingWeights(),
                                             forest.paramsByTree[t], numParams);
          setTreeFitsFromParameterBlocks(forest, t, forest.paramsByTree[t]);
          addTreeFitsToTotal(forest, t);
        }
      }
    }

    // the variance forest lives outside forests_ and needs the same re-route
    // and the same move
    if (varianceForest_)
      refreshVarianceForest(movedCutPoints, nullptr, false, placement,
                            &liveRows);
  }

  // Saved-tree (keepTrees) storage: a circular buffer of capacity slots,
  // each one kept sample's forest in flattened form. The slot base is set by
  // the sampler before every run so chains write consistent slots without
  // sharing mutable state.

  /// One chain's saved-tree buffers built aside: a resize either lands whole
  /// or leaves the live store, and the draws it records, untouched.
  struct SavedTreeStore {
    std::size_t capacity = 0;
    std::vector<std::vector<std::vector<FlatNode>>> trees;
    std::vector<std::vector<std::vector<double>>> params;
    std::vector<std::vector<std::vector<std::uint64_t>>> masks;
    std::vector<std::vector<FlatNode>> varianceTrees;
    std::vector<std::vector<std::uint64_t>> varianceMasks;
  };

  /// Builds every forest's store at capacity slots without touching the live
  /// one. A capacity whose slot count overflows the store's size type throws
  /// std::length_error before anything is allocated, rather than wrapping to a
  /// short store the run would then write past; an allocation failure throws
  /// with nothing live changed.
  SavedTreeStore prepareSavedTrees(size_t capacity) const {
    for (const Forest<L, ResidT>& forest : forests_)
      if (forest.numTrees != 0 &&
          capacity > forest.savedTrees.max_size() / forest.numTrees)
        throw std::length_error("saved-tree storage of this many samples "
                                "exceeds the addressable size");
    if (varianceForest_ && varianceForest_->numTrees != 0 &&
        capacity >
          varianceForest_->savedTrees.max_size() / varianceForest_->numTrees)
      throw std::length_error("saved-tree storage of this many samples "
                              "exceeds the addressable size");
    SavedTreeStore store;
    store.capacity = capacity;
    if (varianceForest_) {
      // a scale leaf's default is the MULTIPLICATIVE identity 1.0, not the
      // mean side's additive 0.0: predictVarianceFromSavedSample forms s^2 as
      // a product, so a 0-valued unwritten slot annihilates it and reports
      // s(x) == 0 - and a 0 leaf fails the positivity rule state validation
      // applies to every saved variance tree
      FlatNode identity;
      identity.value = 1.0;
      store.varianceTrees.assign(capacity * varianceForest_->numTrees,
                                 std::vector<FlatNode>(1, identity));
      if (data_.hasPooledCategorical)
        store.varianceMasks.assign(capacity * varianceForest_->numTrees,
                                   std::vector<std::uint64_t>());
    }
    store.trees.resize(forests_.size());
    store.params.resize(forests_.size());
    store.masks.resize(forests_.size());
    for (size_t f = 0; f < forests_.size(); ++f) {
      const Forest<L, ResidT>& forest = forests_[f];
      store.trees[f].assign(capacity * forest.numTrees,
                            std::vector<FlatNode>(1));
      // the default slot is a single zero leaf; its slopes are zero too, and
      // a function-valued slot holds one zero-constant block
      if constexpr (L::hasVectorParams)
        store.params[f].assign(
          capacity * forest.numTrees,
          std::vector<double>(forest.leaf.numParams() - 1, 0.0));
      else if constexpr (L::hasFunctionParams)
        store.params[f].assign(capacity * forest.numTrees,
                               std::vector<double>{0.0, 0.0});
      if (data_.hasPooledCategorical)
        store.masks[f].assign(capacity * forest.numTrees,
                              std::vector<std::uint64_t>());
    }
    return store;
  }

  /// Swaps a prepared store in; the old buffers leave with \p store.
  void installSavedTrees(SavedTreeStore& store) noexcept {
    if (varianceForest_) {
      varianceForest_->savedTreeCapacity = store.capacity;
      varianceForest_->savedTrees.swap(store.varianceTrees);
      varianceForest_->savedTreeMasks.swap(store.varianceMasks);
    }
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      forest.savedTreeCapacity = store.capacity;
      forest.savedTrees.swap(store.trees[f]);
      forest.savedTreeParams.swap(store.params[f]);
      forest.savedTreeMasks.swap(store.masks[f]);
    }
  }

  void initializeSavedTrees(size_t capacity) {
    SavedTreeStore store = prepareSavedTrees(capacity);
    installSavedTrees(store);
  }
  /// Points this run's saved-tree writes at the ring slot \p base and zeroes
  /// keptDrawsThisRun; called once at the start of every run.
  void setSavedSlotBase(size_t base) {
    for (Forest<L, ResidT>& forest : forests_) forest.savedSlotBase = base;
    if (varianceForest_) varianceForest_->savedSlotBase = base;
    keptDrawsThisRun_ = 0;
  }
  /// The ring slots the current or last run has begun to write, counted from
  /// its slot base: a kept sweep counts its slot before its first draw, so a
  /// run that stops part way through a kept sweep counts that slot too.
  size_t keptDrawsThisRun() const { return keptDrawsThisRun_; }
  size_t savedTreeCapacity() const { return forests_[0].savedTreeCapacity; }
  const std::vector<FlatNode>& savedTree(size_t slot, size_t t,
                                         size_t forestIndex = 0) const {
    const Forest<L, ResidT>& forest = forests_[forestIndex];
    return forest.savedTrees[slot * forest.numTrees + t];
  }
  /// Slopes of one saved tree (vector-parameter leaves), parallel to
  /// savedTree's pre-order leaves.
  const std::vector<double>& savedTreeSlopes(size_t slot, size_t t,
                                             size_t forestIndex = 0) const {
    const Forest<L, ResidT>& forest = forests_[forestIndex];
    return forest.savedTreeParams[slot * forest.numTrees + t];
  }
  /// Flattened mask words of one saved tree (wide categorical columns).
  const std::vector<std::uint64_t>& savedTreeMasks(
    size_t slot, size_t t, size_t forestIndex = 0) const {
    const Forest<L, ResidT>& forest = forests_[forestIndex];
    return forest.savedTreeMasks[slot * forest.numTrees + t];
  }

  /// Flatten live tree t into saved slot `slot` while its freshly drawn
  /// parameters are live; treeFits is the tree's slab. Function-valued
  /// leaves' records carry per-leaf mean fits for reporting, and their side
  /// channel the draw cache's alpha weights plus covariate rows - the exact
  /// values the recorded test fits used, so saved replays bit-match them.
  void storeSavedTreeRecord(Forest<L, ResidT>& forest, size_t t, size_t slot,
                            const double* treeFits) {
    std::vector<std::uint64_t>* masks = data_.hasPooledCategorical
      ? &forest.savedTreeMasks[slot * forest.numTrees + t] : nullptr;
    if constexpr (!L::hasVectorParams && !L::hasFunctionParams) {
      forest.trees[t].flatten(data_, forest.muByTree[t].data(),
                              forest.savedTrees[slot * forest.numTrees + t],
                              nullptr, 1, nullptr, masks);
    } else if constexpr (L::hasVectorParams) {
      forest.trees[t].flatten(data_, forest.paramsByTree[t].data(),
                              forest.savedTrees[slot * forest.numTrees + t],
                              nullptr, forest.leaf.numParams(),
                              &forest.savedTreeParams[slot * forest.numTrees + t],
                              masks);
    } else {
      functionLeafValues(forest.trees[t], treeFits, forest.paramByNode);
      forest.trees[t].flatten(data_, forest.paramByNode.data(),
                              forest.savedTrees[slot * forest.numTrees + t],
                              nullptr, 1, nullptr, masks);
      std::vector<double>& blocks(
        forest.savedTreeParams[slot * forest.numTrees + t]);
      blocks.clear();
      for (int32_t i : forest.trees[t].bottomScratch)
        forest.leaf.appendLeafBlockFromCache(forest.trees[t], i, blocks);
    }
  }

  /// Flatten live tree t; counts receive the current partition sizes.
  /// Scalar leaves recover parameters from the fits; vector leaves emit
  /// their persisted blocks, the slopes (numParams - 1 per leaf, pre-order)
  /// into slopes when non-null.
  void flattenTree(size_t t, std::vector<FlatNode>& nodes,
                   std::vector<std::uint32_t>& counts,
                   std::vector<double>* slopes = nullptr,
                   std::vector<std::uint64_t>* masks = nullptr,
                   size_t forestIndex = 0) {
    Forest<L, ResidT>& forest = forests_[forestIndex];
    if constexpr (L::hasFunctionParams) {
      // records carry per-leaf mean fits; slopes, when requested, receives
      // the saved-format side-channel blocks recomputed from the fits
      size_t n = data_.numObservations;
      std::vector<double> values;
      functionLeafValues(forest.trees[t], forest.treeFits.data() + t * n,
                         values);
      forest.trees[t].flatten(data_, values.data(), nodes, &counts, 1, nullptr,
                              masks);
      if (slopes != nullptr) {
        slopes->clear();
        for (int32_t i : forest.trees[t].bottomScratch)
          forest.leaf.appendLeafBlock(forest.trees[t], i,
                                      forest.treeFits.data() + t * n, *slopes);
      }
    } else if constexpr (!L::hasVectorParams) {
      if (slopes != nullptr) slopes->clear();
      std::vector<double> params;
      recoverParametersFromFits(forest, t, params);
      forest.trees[t].flatten(data_, params.data(), nodes, &counts, 1, nullptr,
                              masks);
    } else {
      forest.trees[t].flatten(data_, forest.paramsByTree[t].data(), nodes,
                              &counts, forest.leaf.numParams(), slopes, masks);
    }
  }

  /// Info dump of live tree t of forest forestIndex; function-valued leaves
  /// print their per-leaf mean fits. The index is undefaulted so a
  /// single-forest caller states the 0 rather than inheriting it.
  void printTree(size_t t, int indentation, size_t forestIndex) {
    Forest<L, ResidT>& forest = forests_[forestIndex];
    if constexpr (L::hasFunctionParams) {
      std::vector<double> values;
      functionLeafValues(forest.trees[t],
                         forest.treeFits.data() + t * data_.numObservations,
                         values);
      forest.trees[t].print(data_, values.data(), indentation);
    } else if constexpr (!L::hasVectorParams) {
      std::vector<double> params;
      recoverParametersFromFits(forest, t, params);
      forest.trees[t].print(data_, params.data(), indentation);
    } else {
      forest.trees[t].print(data_, forest.paramsByTree[t].data(), indentation, 0,
                            forest.leaf.numParams());
    }
  }

  /// The same for one saved tree; function-valued leaves print their
  /// recorded mean values.
  void printSavedTree(size_t slot, size_t t, int indentation,
                      size_t forestIndex) const {
    const Forest<L, ResidT>& forest = forests_[forestIndex];
    const std::vector<FlatNode>& flat(
      forest.savedTrees[slot * forest.numTrees + t]);
    const std::uint64_t* masks = data_.hasPooledCategorical
      ? forest.savedTreeMasks[slot * forest.numTrees + t].data() : nullptr;
    if constexpr (!L::hasVectorParams) {
      printFlatSubtree(data_, flat.data(), indentation, 0, nullptr, 0, 0,
                       masks);
    } else {
      const std::vector<double>& slopes(
        forest.savedTreeParams[slot * forest.numTrees + t]);
      printFlatSubtree(data_, flat.data(), indentation, 0, slopes.data(),
                       forest.leaf.numParams() - 1, 0, masks);
    }
  }

  /// Adds one flattened tree's predictions for numTestObservations rows of a
  /// Columns predictor source to out, dispatching on the leaf shape's record
  /// format: plain leaf values, slope blocks, or function blocks (whose
  /// offsets are valid by construction or by stateIsValid). sideChannel is
  /// null for scalar leaves; indices, blockOffsets and uStar are caller
  /// scratch.
  template <typename Columns>
  void addFlatPredictions(const std::vector<FlatNode>& flat,
                          const std::vector<double>* sideChannel,
                          const std::uint64_t* masks, const Columns& x_test,
                          size_t numTestObservations,
                          std::vector<size_t>& indices,
                          std::vector<size_t>& blockOffsets,
                          std::vector<double>& uStar, double* out) const {
    const L& leaf = forests_[0].leaf;
    for (size_t i = 0; i < numTestObservations; ++i) indices[i] = i;
    if constexpr (!L::hasVectorParams && !L::hasFunctionParams) {
      addFlatPredictionsBelow(flat.data(), x_test, indices.data(), 0,
                              numTestObservations, out, masks);
    } else if constexpr (L::hasVectorParams) {
      addFlatLinearPredictionsBelow(
        flat.data(), x_test,
        indices.data(), 0, numTestObservations, out,
        leaf.covariateColumns().data(), leaf.covariateMeans().data(),
        leaf.covariateSds().data(), leaf.numParams() - 1,
        sideChannel->data(), 0, masks);
    } else {
      computeFunctionBlockOffsets(sideChannel->data(), sideChannel->size(),
                                  (flat.size() + 1) / 2,
                                  leaf.numCovariates(), blockOffsets);
      uStar.resize(leaf.numCovariates());
      addFlatFunctionPredictionsBelow(
        flat.data(), x_test,
        indices.data(), 0, numTestObservations, out,
        leaf.covariateColumns().data(), leaf.covariateMeans().data(),
        leaf.covariateSds().data(), leaf.lengthscales().data(),
        leaf.numCovariates(), sideChannel->data(), blockOffsets.data(),
        uStar.data(), 0, masks);
    }
  }

  /// Fits for the test rows of a Columns predictor source from one saved
  /// sample's trees, on the original response scale; offsets are the caller's
  /// problem.
  template <typename Columns>
  void predictFromSavedSample(size_t slot, const Columns& columns,
                              size_t numTestObservations,
                              PredictScratch& scratch, double* out) const {
    const Forest<L, ResidT>& forest = forests_[0];
    misc_setVectorToConstant(out, numTestObservations, 0.0);
    scratch.indices.resize(numTestObservations);
    for (size_t t = 0; t < forest.numTrees; ++t) {
      const std::uint64_t* masks = data_.hasPooledCategorical
        ? forest.savedTreeMasks[slot * forest.numTrees + t].data() : nullptr;
      const std::vector<double>* sideChannel = forest.savedTreeParams.empty()
        ? nullptr : &forest.savedTreeParams[slot * forest.numTrees + t];
      addFlatPredictions(forest.savedTrees[slot * forest.numTrees + t],
                         sideChannel, masks, columns, numTestObservations,
                         scratch.indices, scratch.blockOffsets, scratch.uStar,
                         out);
    }
    double scale = response_->fitScale();
    double shift = response_->fitShift();
    for (size_t i = 0; i < numTestObservations; ++i)
      out[i] = scale * out[i] + shift;
  }

  /// The same from the live trees, flattened on the fly; function-valued
  /// leaves recompute their blocks from the persisted fits against the
  /// current covariates (no draw cache is fresh between runs).
  template <typename Columns>
  void predictFromCurrentTrees(const Columns& columns,
                               size_t numTestObservations,
                               PredictScratch& scratch, double* out) {
    misc_setVectorToConstant(out, numTestObservations, 0.0);
    scratch.indices.resize(numTestObservations);
    std::vector<std::uint64_t>* masks =
      data_.hasPooledCategorical ? &scratch.maskBuffer : nullptr;
    for (size_t t = 0; t < forests_[0].numTrees; ++t) {
      flattenTree(t, scratch.flat, scratch.counts, &scratch.slopes, masks);
      addFlatPredictions(scratch.flat, &scratch.slopes,
                         scratch.maskBuffer.data(), columns,
                         numTestObservations, scratch.indices,
                         scratch.blockOffsets, scratch.uStar, out);
    }
    double scale = response_->fitScale();
    double shift = response_->fitShift();
    for (size_t i = 0; i < numTestObservations; ++i)
      out[i] = scale * out[i] + shift;
  }

  /// K-forest softmax replay of one saved sample (multinomial): sum every one
  /// of the K forests' saved trees at the new rows into a location-major raw
  /// slab, then softmax per row into out (nTest x K, out[k*nTest + i]) through
  /// the same map storeSample's test channel applies to totalTestFits. The
  /// level-centering grand shift is absent from the saved (flattened) leaves,
  /// but softmax is invariant to a shift common to all K categories, so the
  /// replayed probabilities are the identified ones.
  /// The per-forest total is on the internal (softmax log-odds) scale, not the
  /// fitScale-shifted response scale, exactly as totalTestFits is - fitScale is
  /// the identity for the multinomial response, so no conversion applies.
  ///
  /// categoryOffset, when non-null, is a PER-CALL numNew x K offset (same
  /// category-major layout as the slab) added to the raw fits BEFORE the
  /// softmax, where a per-category shift is the only thing it can mean. It is
  /// the caller's, never the sampler's resident test offset: these rows are the
  /// caller's rows, and a row-count coincidence with the test store is not
  /// consent. Off one the loop is unchanged.
  template <typename Columns>
  void predictFromSavedSampleMulti(size_t slot, const Columns& columns,
                                   size_t numTestObservations,
                                   const double* categoryOffset,
                                   PredictScratch& scratch,
                                   double* out) const {
    size_t K = forests_.size();
    scratch.raw.resize(numTestObservations * K);
    scratch.indices.resize(numTestObservations);
    double* raw = scratch.raw.data();
    for (size_t f = 0; f < K; ++f) {
      const Forest<L, ResidT>& forest = forests_[f];
      double* forestRaw = raw + f * numTestObservations;
      misc_setVectorToConstant(forestRaw, numTestObservations, 0.0);
      for (size_t t = 0; t < forest.numTrees; ++t) {
        const std::uint64_t* masks = data_.hasPooledCategorical
          ? forest.savedTreeMasks[slot * forest.numTrees + t].data() : nullptr;
        const std::vector<double>* sideChannel = forest.savedTreeParams.empty()
          ? nullptr : &forest.savedTreeParams[slot * forest.numTrees + t];
        addFlatPredictions(forest.savedTrees[slot * forest.numTrees + t],
                           sideChannel, masks, columns, numTestObservations,
                           scratch.indices, scratch.blockOffsets,
                           scratch.uStar, forestRaw);
      }
    }
    if (categoryOffset != nullptr)
      misc_addVectorsInPlace(categoryOffset, numTestObservations * K, raw);
    softmaxLocationMajor(raw, numTestObservations, K, out);
  }

  /// The same K-forest softmax replay from the live trees, flattened on the
  /// fly; reached only when keepTrees is off, which the R surface refuses for a
  /// multinomial predict, so it exists for completeness and the engine tests.
  /// categoryOffset is the saved-sample replay's, with the same contract.
  template <typename Columns>
  void predictFromCurrentTreesMulti(const Columns& columns,
                                    size_t numTestObservations,
                                    const double* categoryOffset,
                                    PredictScratch& scratch, double* out) {
    size_t K = forests_.size();
    scratch.raw.resize(numTestObservations * K);
    scratch.indices.resize(numTestObservations);
    double* raw = scratch.raw.data();
    std::vector<std::uint64_t>* masks =
      data_.hasPooledCategorical ? &scratch.maskBuffer : nullptr;
    for (size_t f = 0; f < K; ++f) {
      double* forestRaw = raw + f * numTestObservations;
      misc_setVectorToConstant(forestRaw, numTestObservations, 0.0);
      for (size_t t = 0; t < forests_[f].numTrees; ++t) {
        flattenTree(t, scratch.flat, scratch.counts, &scratch.slopes, masks, f);
        addFlatPredictions(scratch.flat, &scratch.slopes,
                           scratch.maskBuffer.data(), columns,
                           numTestObservations, scratch.indices,
                           scratch.blockOffsets, scratch.uStar, forestRaw);
      }
    }
    if (categoryOffset != nullptr)
      misc_addVectorsInPlace(categoryOffset, numTestObservations * K, raw);
    softmaxLocationMajor(raw, numTestObservations, K, out);
  }

  /// Per-forest RAW replay of one saved sample: forest f's own total at the new
  /// rows into out + f * numTestObservations, forest-major. On the forests'
  /// INTERNAL scale, with NO fitScale, NO fitShift and no offset - the
  /// combination carries all three, and off the training rows the bases it
  /// contracts against are the caller's, not the sampler's. This is the
  /// off-sample twin of forestTotalFits: a caller recombines as
  /// shift + sum_f dot(a_f, B_f(i, .)) * (scale * f_f(x_i)).
  ///
  /// Per-forest tree counts may differ, so each forest's own numTrees drives
  /// its loop rather than the chain's first.
  template <typename Columns>
  void predictPerForestFromSavedSample(size_t slot, const Columns& columns,
                                       size_t numTestObservations,
                                       PredictScratch& scratch,
                                       double* out) const {
    scratch.indices.resize(numTestObservations);
    for (size_t f = 0; f < forests_.size(); ++f) {
      const Forest<L, ResidT>& forest = forests_[f];
      double* forestRaw = out + f * numTestObservations;
      misc_setVectorToConstant(forestRaw, numTestObservations, 0.0);
      for (size_t t = 0; t < forest.numTrees; ++t) {
        const std::uint64_t* masks = data_.hasPooledCategorical
          ? forest.savedTreeMasks[slot * forest.numTrees + t].data() : nullptr;
        const std::vector<double>* sideChannel = forest.savedTreeParams.empty()
          ? nullptr : &forest.savedTreeParams[slot * forest.numTrees + t];
        addFlatPredictions(forest.savedTrees[slot * forest.numTrees + t],
                           sideChannel, masks, columns, numTestObservations,
                           scratch.indices, scratch.blockOffsets,
                           scratch.uStar, forestRaw);
      }
    }
  }

  /// The same per-forest raw replay from the live trees, flattened on the fly;
  /// reached when keepTrees is off, where the current position is all there is.
  template <typename Columns>
  void predictPerForestFromCurrentTrees(const Columns& columns,
                                        size_t numTestObservations,
                                        PredictScratch& scratch, double* out) {
    scratch.indices.resize(numTestObservations);
    std::vector<std::uint64_t>* masks =
      data_.hasPooledCategorical ? &scratch.maskBuffer : nullptr;
    for (size_t f = 0; f < forests_.size(); ++f) {
      double* forestRaw = out + f * numTestObservations;
      misc_setVectorToConstant(forestRaw, numTestObservations, 0.0);
      for (size_t t = 0; t < forests_[f].numTrees; ++t) {
        flattenTree(t, scratch.flat, scratch.counts, &scratch.slopes, masks, f);
        addFlatPredictions(scratch.flat, &scratch.slopes,
                           scratch.maskBuffer.data(), columns,
                           numTestObservations, scratch.indices,
                           scratch.blockOffsets, scratch.uStar, forestRaw);
      }
    }
  }

  // Chain state serialization. getState captures everything the posterior
  // state comprises; stateIsValid checks a candidate against the store's
  // current cuts without mutating anything, so a multi-chain restore can be
  // all-or-none; setState trusts that check. Vector-parameter leaves carry
  // their slopes in treeParams/savedTreeParams alongside the flat trees.

  /// includeSavedTrees false leaves every saved-tree block empty, which
  /// setState reads as "keep the store as it is": the snapshot a warm start
  /// takes to undo a refused install, without copying the store. A scalar
  /// the chain holds fixed is written as absent (NaN): it is model, and an
  /// install leaves the destination's own. The standardization's mark is
  /// read at the rows \p markRows reads (standardizedColumnHasSpread).
  void getState(ChainStateData& state, bool includeSavedTrees,
                const LeafRows& markRows) {
    const double absent = std::numeric_limits<double>::quiet_NaN();
    state.forests.resize(forests_.size());
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      ForestStateData& fs = state.forests[f];
      fs.trees.resize(forest.numTrees);
      if (data_.hasPooledCategorical) {
        fs.treeMasks.resize(forest.numTrees);
        if (includeSavedTrees) fs.savedTreeMasks = forest.savedTreeMasks;
      } else {
        fs.treeMasks.clear();
        fs.savedTreeMasks.clear();
      }
      if constexpr (!L::hasVectorParams && !L::hasFunctionParams) {
        std::vector<double> params;
        for (size_t t = 0; t < forest.numTrees; ++t) {
          recoverParametersFromFits(forest, t, params);
          forest.trees[t].flatten(data_, params.data(), fs.trees[t], nullptr, 1,
                                  nullptr,
                                  data_.hasPooledCategorical ? &fs.treeMasks[t]
                                                           : nullptr);
        }
        fs.treeParams.clear();
        fs.savedTreeParams.clear();
      } else if constexpr (L::hasVectorParams) {
        fs.treeParams.resize(forest.numTrees);
        for (size_t t = 0; t < forest.numTrees; ++t)
          forest.trees[t].flatten(data_, forest.paramsByTree[t].data(),
                                  fs.trees[t], nullptr, forest.leaf.numParams(),
                                  &fs.treeParams[t],
                                  data_.hasPooledCategorical ? &fs.treeMasks[t]
                                                           : nullptr);
        if (includeSavedTrees) fs.savedTreeParams = forest.savedTreeParams;
      } else {
        // function-valued leaves: records carry reporting means, and each
        // live tree's parameters ARE its fits - one slab per tree in
        // observation order, restored by copy
        size_t n = data_.numObservations;
        std::vector<double> values;
        fs.treeParams.resize(forest.numTrees);
        for (size_t t = 0; t < forest.numTrees; ++t) {
          functionLeafValues(forest.trees[t], forest.treeFits.data() + t * n,
                             values);
          forest.trees[t].flatten(data_, values.data(), fs.trees[t], nullptr, 1,
                                  nullptr,
                                  data_.hasPooledCategorical ? &fs.treeMasks[t]
                                                           : nullptr);
          fs.treeParams[t].assign(forest.treeFits.data() + t * n,
                                  forest.treeFits.data() + (t + 1) * n);
        }
        if (includeSavedTrees) fs.savedTreeParams = forest.savedTreeParams;
      }
      if (includeSavedTrees) {
        fs.savedTrees = forest.savedTrees;
      } else {
        fs.savedTrees.clear();
        fs.savedTreeParams.clear();
        fs.savedTreeMasks.clear();
      }
      fs.k = forest.updateK ? forest.k : absent;
      fs.leafCovariateCenters.clear();
      fs.leafCovariateScales.clear();
      fs.leafLengthscales.clear();
      if constexpr (L::hasVectorParams || L::hasFunctionParams) {
        // a column without spread is written as absent rather than as the
        // placeholder 1 the leaf divides by
        LeafStandardization standardization =
          forest.leaf.standardization(markRows);
        fs.leafCovariateCenters = standardization.centers;
        fs.leafCovariateScales = standardization.recordedScales();
      }
      if constexpr (L::hasFunctionParams)
        fs.leafLengthscales = forest.leaf.lengthscales();
    }
    Forest<L, ResidT>& forest = forests_[0];
    state.sigma = drawsSigma() ? sigma_ : absent;
    response_->getScale(state.fitMin, state.fitMax);
    if (response_->latents() != nullptr) {
      state.latents.assign(response_->latents(),
                           response_->latents() + data_.numObservations);
    } else {
      state.latents.clear();
    }
    state.latentHistory = LatentHistory::undrawn;
    state.markedRows.clear();
    if (holdsPolyaGammaLatents()) {
      state.latentHistory = latentHistoryNow();
      if (state.latentHistory != LatentHistory::undrawn &&
          response_->latentsCanStep())
        state.markedRows = response_->markedRows();
    }
    // a t response's lambda rides latents above; its nu, where drawn, is the
    // companion scalar block
    state.residualDf =
      response_->drawsResidualDf() ? response_->residualDf() : absent;
    // the ordinal-only cutpoint vector (length K-1); z rides latents above. A
    // non-ordinal chain carries none and writes no block.
    if (response_->carriesOrdinalThresholds()) {
      state.ordinalThresholds.assign(
        response_->ordinalThresholds(),
        response_->ordinalThresholds() + response_->numOrdinalThresholds());
    } else {
      state.ordinalThresholds.clear();
    }
    // an NB response's shape r, where drawn, is a companion scalar block (the
    // resid.df pattern); omega rides latents above
    state.shape = response_->drawsShape() ? response_->shape() : absent;
    if (forest.useDart) {
      state.dartProbabilities = forest.dart.probabilities;
      state.dartAlpha = forest.dart.updateAlpha ? forest.dart.alpha : absent;
      state.dartNumUpdatesSkipped = forest.dart.numUpdatesSkipped();
    } else {
      state.dartProbabilities.clear();
    }
    state.rngState.resize(ext_rng_getSerializedStateLength(rng_));
    if (!state.rngState.empty())
      ext_rng_writeSerializedState(rng_, state.rngState.data());
    // the combiner fills the amplitude glue wire format (hasAmplitudes
    // included); a single-forest chain carries no combiner and leaves it off
    state.hasAmplitudes = false;
    if (combiner_) combiner_->serializeGlue(state);

    // heteroscedastic: flatten every variance tree with its recovered positive
    // leaf factors (working scale); empty off a variance forest
    if (varianceForest_) {
      VarianceForest& vf = *varianceForest_;
      bool pooled = data_.hasPooledCategorical;
      state.varianceTrees.resize(vf.numTrees);
      state.varianceTreeMasks.resize(pooled ? vf.numTrees : 0);
      std::vector<double> leafValues;
      for (std::size_t j = 0; j < vf.numTrees; ++j) {
        recoverVarianceLeafValues(vf, j, leafValues);
        vf.trees[j].flatten(data_, leafValues.data(), state.varianceTrees[j],
                            nullptr, 1, nullptr,
                            pooled ? &state.varianceTreeMasks[j] : nullptr);
      }
      // the SAVED buffer rides along verbatim, as the mean side's does: it is
      // the only record of the kept samples' scale surface, and a re-created
      // sampler that rebuilds only the live trees predicts off its identity
      // fill instead
      if (includeSavedTrees) {
        state.savedVarianceTrees = vf.savedTrees;
        state.savedVarianceTreeMasks = vf.savedTreeMasks;
      } else {
        state.savedVarianceTrees.clear();
        state.savedVarianceTreeMasks.clear();
      }
    } else {
      state.varianceTrees.clear();
      state.varianceTreeMasks.clear();
      state.savedVarianceTrees.clear();
      state.savedVarianceTreeMasks.clear();
    }
  }

  /// The number of kept draws a state's saved-tree blocks have slots for,
  /// 0 for a state carrying none. False where a block is not a whole number
  /// of draws or two blocks, the variance forest's among them, name different
  /// counts. The count need not be this chain's own (Sampler::setState).
  bool savedStateCapacity(const ChainStateData& state, size_t& capacity) const {
    capacity = 0;
    if (state.forests.size() != forests_.size()) return false;
    for (size_t f = 0; f < forests_.size(); ++f) {
      size_t numTrees = forests_[f].numTrees;
      size_t numSaved = state.forests[f].savedTrees.size();
      if (numTrees == 0 ? numSaved != 0 : numSaved % numTrees != 0)
        return false;
      if (f == 0)
        capacity = numTrees == 0 ? 0 : numSaved / numTrees;
      else if (numSaved != capacity * numTrees)
        return false;
    }
    // SIZE, not presence, pairs the variance block with the mean blocks:
    // initializeSavedTrees allocates the whole buffer up front, so a keepTrees
    // sampler's block is full even before a sweep records into it. Accepting
    // an empty block beside kept mean draws would restore the destination's
    // own identity fill and report a plausible constant s(x) - strictly harder
    // to notice than the zero it replaces.
    return !varianceForest_ || state.savedVarianceTrees.size() ==
                                 capacity * varianceForest_->numTrees;
  }

  /// Whether every ordinal threshold of \p state's live trees, mean and
  /// variance, is a point of its column's entry in \p cutPoints
  /// (flatThresholdsAreOnGrid). The kept draws are not read: they replay by
  /// value and are held to no grid.
  static bool liveThresholdsAreOnGrid(
      const ChainStateData& state,
      const std::vector<std::vector<double>>& cutPoints) {
    for (const ForestStateData& fs : state.forests)
      for (const std::vector<FlatNode>& tree : fs.trees)
        if (!flatThresholdsAreOnGrid(tree.data(), tree.size(), cutPoints))
          return false;
    for (const std::vector<FlatNode>& tree : state.varianceTrees)
      if (!flatThresholdsAreOnGrid(tree.data(), tree.size(), cutPoints))
        return false;
    return true;
  }

  /// Whether a live tree of \p state, a mean tree of any forest or a
  /// variance tree, contradicts \p missingColumns, the state's record of the
  /// columns that could hold a missing value
  /// (flatTreeContradictsMissingRecord), an entry per predictor of the store,
  /// which the caller ensures. The kept draws are not read.
  bool liveTreesContradictMissingRecord(
      const ChainStateData& state, const std::uint8_t* missingColumns) const {
    auto contradicts =
      [&](const std::vector<std::vector<FlatNode>>& trees,
          const std::vector<std::vector<std::uint64_t>>& masks) {
        for (std::size_t t = 0; t < trees.size(); ++t)
          if (flatTreeContradictsMissingRecord(
                data_, trees[t], t < masks.size() ? &masks[t] : nullptr,
                missingColumns))
            return true;
        return false;
      };
    for (const ForestStateData& fs : state.forests)
      if (contradicts(fs.trees, fs.treeMasks)) return true;
    return contradicts(state.varianceTrees, state.varianceTreeMasks);
  }

  /// One live mean tree of a state as stateIsValid judges it: tree \p t of
  /// \p fs built on \p scratch, which is initialized over \p scratchIndices
  /// (one index per row) and given forest \p forest's interaction constraint
  /// and the column mask of slot \p slot, which a warm start's donor tree
  /// may be tried in other than its own (Sampler::installForests). False
  /// where the flat tree does not build.
  /// With \p notClean non-null and down the tree is staged as the install
  /// stages it (Tree::stageFromFlat) and the flag set where it would not be
  /// installed as stored; otherwise it is only built.
  bool stageLiveTree(const Forest<L, ResidT>& forest, const ForestStateData& fs,
                     size_t t, size_t slot, Tree& scratch,
                     index_t* scratchIndices,
                     std::vector<double>& params, bool* notClean) const {
    scratch.initialize(scratchIndices, data_.numObservations);
    // carry this forest's interaction constraint and column mask (both null
    // when unrestricted, so the walks short-circuit and the default path is
    // unchanged)
    scratch.setInteractionConstraint(forest.interaction.get());
    // the effective per-tree mask: a block row (already intersected with any
    // base mask at install) when blocks() is active, else the shared columnMask
    scratch.setColumnMask(
      !forest.blockMasks.empty()
        ? forest.blockMasks.data() +
            forest.blockOfTree[slot] * data_.numPredictors
        : (forest.columnMask.empty() ? nullptr : forest.columnMask.data()));
    const std::uint64_t* masks =
      fs.treeMasks.empty() ? nullptr : fs.treeMasks[t].data();
    size_t numMaskWords = fs.treeMasks.empty() ? 0 : fs.treeMasks[t].size();
    // a tree the install would merge or collapse is not a refusal
    // (rebuildLiveForest); it is what the verdict reports
    if (notClean == nullptr || *notClean)
      return scratch.buildFromFlat(data_, fs.trees[t].data(),
                                   fs.trees[t].size(), params, 1, nullptr,
                                   masks, numMaskWords);
    bool needsMerge = false, directionDropped = false;
    if (!scratch.stageFromFlat(data_, fs.trees[t].data(), fs.trees[t].size(),
                               params, 1, nullptr, masks, numMaskWords,
                               needsMerge, &directionDropped))
      return false;
    bool inCone = true;
    if constexpr (TreeDrawLeafModel<L>)
      inCone = monotoneTreeIsFeasible(
        scratch, data_, forest.leaf.directions.data(), params.data());
    if (needsMerge || directionDropped || !inCone) *notClean = true;
    return true;
  }

  /// The variance forest's twin, over live variance tree \p j of \p state:
  /// false also where the flat tree is not well formed or holds a leaf that
  /// is not a positive, finite scale. Requires a variance forest.
  bool stageLiveVarianceTree(const ChainStateData& state, size_t j,
                             Tree& scratch, index_t* scratchIndices,
                             std::vector<double>& params,
                             bool* notClean) const {
    const std::vector<FlatNode>& tree(state.varianceTrees[j]);
    const std::uint64_t* masks = state.varianceTreeMasks.empty()
      ? nullptr : state.varianceTreeMasks[j].data();
    size_t numMaskWords = state.varianceTreeMasks.empty()
      ? 0 : state.varianceTreeMasks[j].size();
    if (!flatTreeIsWellFormed(data_, tree.data(), tree.size(), masks,
                              numMaskWords))
      return false;
    for (const FlatNode& node : tree)
      if (flatKindOf(node) == FlatKind::leaf &&
          !(node.value > 0.0 && std::isfinite(node.value)))
        return false;
    scratch.initialize(scratchIndices, data_.numObservations);
    // the variance forest carries no interaction constraint; clear the mean
    // trees', which a shared scratch would otherwise still hold
    scratch.setInteractionConstraint(nullptr);
    scratch.setColumnMask(varianceForest_->columnMask.empty()
                            ? nullptr : varianceForest_->columnMask.data());
    if (notClean == nullptr || *notClean)
      return scratch.buildFromFlat(data_, tree.data(), tree.size(), params, 1,
                                   nullptr, masks, numMaskWords);
    bool needsMerge = false, directionDropped = false;
    if (!scratch.stageFromFlat(data_, tree.data(), tree.size(), params, 1,
                               nullptr, masks, numMaskWords, needsMerge,
                               &directionDropped))
      return false;
    if (needsMerge || directionDropped) *notClean = true;
    return true;
  }

  /// Whether the live trees a warm start has assembled for this chain build,
  /// mean and then variance, each by the routine stateIsValid judges a
  /// state's by, against the store's cut points as they stand: the store's
  /// own, or a donor's the caller has swapped in. False where one does not,
  /// \p varianceFailed saying whether it was a variance tree. \p notClean is
  /// stateIsValid's: non-null, the trees are staged over the store's rows and
  /// the flag is set, never cleared, where the install would change one;
  /// null, they are only built, as they must be over a swapped grid, which
  /// the rows' codes do not belong to. A forest may give more trees than
  /// this chain's, each staged in the slot it is tried in (stageLiveTree),
  /// and none fewer: a smaller donor forest is filled with single leaves
  /// first (appendSingleLeaves). Nothing of the chain is touched.
  bool donorTreesStage(const ChainStateData& state, bool* notClean,
                       bool& varianceFailed) const {
    varianceFailed = false;
    if (state.forests.size() != forests_.size()) return false;
    Tree scratch;
    std::vector<index_t> scratchIndices(data_.numObservations);
    std::vector<double> params;
    for (size_t f = 0; f < forests_.size(); ++f) {
      const ForestStateData& fs = state.forests[f];
      if (fs.trees.size() < forests_[f].numTrees ||
          (!fs.treeMasks.empty() && fs.treeMasks.size() != fs.trees.size()))
        return false;
      for (size_t t = 0; t < fs.trees.size(); ++t)
        if (!stageLiveTree(forests_[f], fs, t, t % forests_[f].numTrees,
                           scratch, scratchIndices.data(), params, notClean))
          return false;
    }
    if (!varianceForest_) return true;
    varianceFailed = true;
    if (state.varianceTrees.size() < varianceForest_->numTrees ||
        (!state.varianceTreeMasks.empty() &&
         state.varianceTreeMasks.size() != state.varianceTrees.size()))
      return false;
    for (size_t j = 0; j < state.varianceTrees.size(); ++j)
      if (!stageLiveVarianceTree(state, j, scratch, scratchIndices.data(),
                                 params, notClean))
        return false;
    varianceFailed = false;
    return true;
  }

  /// Sets every live tree's per-row fits in \p state, a warm start's
  /// assembled scratch, to 0: a function leaf's fits are values by row, and a
  /// donor recorded on other cut points gives no sign that its rows are this
  /// chain's. Compiled out off function leaves.
  void coldStartFunctionFits(ChainStateData& state) const {
    if constexpr (L::hasFunctionParams) {
      for (ForestStateData& fs : state.forests)
        for (std::vector<double>& fits : fs.treeParams)
          std::fill(fits.begin(), fits.end(), 0.0);
    } else {
      (void) state;
    }
  }

  /// Whether \p weights, one per predictor, could be a DART forest's split
  /// weights: every one finite and not negative, and not all zero.
  static bool dartWeightsAreWellFormed(const std::vector<double>& weights) {
    bool anyPositive = false;
    for (double weight : weights) {
      if (!(weight >= 0.0 && std::isfinite(weight))) return false;
      anyPositive = anyPositive || weight > 0.0;
    }
    return anyPositive;
  }

  /// Whether \p weights, one per predictor, are positive on every column
  /// this chain's DART forest may split on: a zero there leaves a node whose
  /// only splittable columns weigh nothing without a split variable to draw.
  /// The columns its mask forbids may hold anything.
  bool dartWeightsCoverSplits(const std::vector<double>& weights) const {
    const std::vector<std::uint8_t>& mask = forests_[0].columnMask;
    if (weights.size() != data_.numPredictors) return false;
    for (size_t j = 0; j < weights.size(); ++j)
      if ((mask.empty() || mask[j] != 0) && !(weights[j] > 0.0)) return false;
    return true;
  }

  /// Whether \p state holds well-formed DART weights of which one is 0 on a
  /// column this chain's forest may split on: such a state is not installed
  /// as it stands, since a node whose only splittable columns weigh nothing
  /// has no split variable to draw, and a forced install starts the weights
  /// fresh (startDartFresh).
  bool dartWeightsStartFresh(const ChainStateData& state) const {
    return forests_[0].useDart && !state.dartProbabilities.empty() &&
      state.dartProbabilities.size() == data_.numPredictors &&
      dartWeightsAreWellFormed(state.dartProbabilities) &&
      !dartWeightsCoverSplits(state.dartProbabilities);
  }

  /// Whether the scalars of \p state that an install writes into this chain
  /// are values it can run from, judged only where it draws them and the
  /// state holds one (NaN is absent): sigma positive and finite; each
  /// forest's k not negative, 0 and +Inf included under any prior: a draw
  /// writes 0 once k^2 underflows (as leaves fit to a huge offset make it) and
  /// +Inf under an infinite scale, and the sweep draws k afresh from either
  /// wherever its conditional is proper (ChiKHyperprior::update); the DART
  /// split weights well formed and positive on every column the forest may
  /// split on, and the concentration positive and finite; weights that are 0
  /// on a column the forest may split on are not a refusal here
  /// (dartWeightsStartFresh). The response transform it records is finite. A
  /// state this package writes fails none of these: each refusal is a value
  /// no draw of this chain's priors reaches.
  bool drawnScalarsAreValid(const ChainStateData& state) const {
    if (drawsSigma() && !std::isnan(state.sigma) &&
        !(state.sigma > 0.0 && std::isfinite(state.sigma)))
      return false;
    for (size_t f = 0; f < forests_.size() && f < state.forests.size(); ++f) {
      double k = state.forests[f].k;
      if (!forests_[f].updateK || std::isnan(k)) continue;
      if (!(k >= 0.0)) return false;
    }
    const Forest<L, ResidT>& forest = forests_[0];
    if (forest.useDart && !state.dartProbabilities.empty()) {
      if (!dartWeightsAreWellFormed(state.dartProbabilities)) return false;
      if (forest.dart.updateAlpha && !std::isnan(state.dartAlpha) &&
          !(state.dartAlpha > 0.0 && std::isfinite(state.dartAlpha)))
        return false;
    }
    return std::isfinite(state.fitMin) && std::isfinite(state.fitMax);
  }

  /// Whether \p state's serialized generator is one this chain's generator
  /// can run from (ext_rng_serializedStateIsValid), judged where it is of
  /// this chain's kind; a block of another size is not installed and is not
  /// judged.
  bool generatorStateIsValid(const ChainStateData& state) const {
    return state.rngState.empty() ||
      state.rngState.size() != ext_rng_getSerializedStateLength(rng_) ||
      ext_rng_serializedStateIsValid(rng_, state.rngState.data());
  }

  /// Whether \p state can be installed in this chain, touching nothing: its
  /// shape, its values and every tree's form, live trees built on a scratch
  /// tree against the store's current cuts.
  ///
  /// notClean, when non-null, asks for the verdict as well: each live tree,
  /// mean and variance, is staged as the install stages it
  /// (Tree::stageFromFlat) and the flag is set, never cleared, where one
  /// would not be installed as stored - a bottom no row reaches, a split
  /// outside its interval, a missing direction its column cannot route, a
  /// split its forest's column mask or interaction constraint forbids, or
  /// monotone leaf values outside the cone. None of those is a refusal. With
  /// the flag already set the remaining trees are only built.
  bool stateIsValid(const ChainStateData& state,
                    bool* notClean = nullptr) const {
    if (state.forests.size() != forests_.size()) return false;
    size_t savedCapacity;
    if (!savedStateCapacity(state, savedCapacity)) return false;
    // the amplitude block's LAYOUT, not just its total: a state carrying
    // q = (1, 3) into a live q = (2, 2) has the same four amplitudes and would
    // be written straight through the live offsets, permuting the blocks
    if (combiner_ && !combiner_->glueIsValid(state)) return false;
    size_t n = data_.numObservations;
    Tree scratch;
    std::vector<index_t> scratchIndices(n);
    std::vector<double> params;
    for (size_t f = 0; f < forests_.size(); ++f) {
      const Forest<L, ResidT>& forest = forests_[f];
      const ForestStateData& fs = state.forests[f];
      if (fs.trees.size() != forest.numTrees) return false;
      if (!leafCalibrationIsValid(forest, fs)) return false;
      // mask channels pair with their flat trees when present; trees holding
      // wide rules without a channel fail the rebuild below
      if (!fs.treeMasks.empty() && fs.treeMasks.size() != forest.numTrees)
        return false;
      if (!fs.savedTreeMasks.empty() &&
          fs.savedTreeMasks.size() != fs.savedTrees.size())
        return false;
      if constexpr (L::hasVectorParams) {
        // the slope arrays must pair one-to-one with each flat tree's leaves
        // (a well-formed flat tree of m records has (m + 1) / 2 of them)
        size_t numSlopes = forest.leaf.numParams() - 1;
        if (fs.treeParams.size() != forest.numTrees) return false;
        for (size_t t = 0; t < forest.numTrees; ++t)
          if (fs.treeParams[t].size() !=
              ((fs.trees[t].size() + 1) / 2) * numSlopes)
            return false;
        if (!fs.savedTrees.empty()) {
          if (fs.savedTreeParams.size() != fs.savedTrees.size()) return false;
          for (size_t s = 0; s < fs.savedTrees.size(); ++s)
            if (fs.savedTreeParams[s].size() !=
                ((fs.savedTrees[s].size() + 1) / 2) * numSlopes)
              return false;
        }
      }
      if constexpr (L::hasFunctionParams) {
        // one fits slab per live tree; saved side channels must walk cleanly
        // against their trees' leaf counts
        if (fs.treeParams.size() != forest.numTrees) return false;
        for (size_t t = 0; t < forest.numTrees; ++t)
          if (fs.treeParams[t].size() != n) return false;
        if (!fs.savedTrees.empty()) {
          if (fs.savedTreeParams.size() != fs.savedTrees.size()) return false;
          std::vector<size_t> blockOffsets;
          for (size_t s = 0; s < fs.savedTrees.size(); ++s)
            if (!computeFunctionBlockOffsets(
                  fs.savedTreeParams[s].data(), fs.savedTreeParams[s].size(),
                  (fs.savedTrees[s].size() + 1) / 2, forest.leaf.numCovariates(),
                  blockOffsets))
              return false;
        }
      }
      for (size_t s = 0; s < fs.savedTrees.size(); ++s) {
        const std::vector<FlatNode>& saved(fs.savedTrees[s]);
        const std::uint64_t* masks = fs.savedTreeMasks.empty()
          ? nullptr : fs.savedTreeMasks[s].data();
        size_t numMaskWords =
          fs.savedTreeMasks.empty() ? 0 : fs.savedTreeMasks[s].size();
        if (!flatTreeIsWellFormed(data_, saved.data(), saved.size(), masks,
                                  numMaskWords))
          return false;
      }
      for (size_t t = 0; t < forest.numTrees; ++t)
        if (!stageLiveTree(forest, fs, t, t, scratch, scratchIndices.data(),
                           params, notClean))
          return false;
    }
    if (!state.latents.empty() &&
        (response_->latents() == nullptr || state.latents.size() != n))
      return false;
    // and holds values the family's latents can take: a block of precisions
    // with one that is not positive and finite leaves a sweep that returns
    // fits that are not finite, or does not return
    if (!state.latents.empty() &&
        !response_->canHoldLatents(state.latents.data(), n))
      return false;
    for (size_t row : state.markedRows)
      if (row >= n) return false;
    // a t sampler needs its mixing precisions (lambda, in latents); a state
    // from a gaussian sampler carries none and cannot continue the mixture.
    // The df is judged only where this sampler draws it and the state holds
    // one: absent leaves the sampler's own.
    if (response_->carriesResidualDf() && state.latents.size() != n)
      return false;
    if (response_->drawsResidualDf() && !std::isnan(state.residualDf) &&
        !(state.residualDf > 0.0))
      return false;
    // an ordinal sampler needs its full length-(K-1) cutpoint vector; an old
    // state, or one from another family, carries none and cannot continue.
    // Its values are the only kind the sampler holds: finite, the first
    // pinned at exactly 0 and each above the one before, since the cutpoint
    // update never proposes the first and rejects a proposal that meets a
    // neighbor
    if (response_->carriesOrdinalThresholds()) {
      const std::vector<double>& gamma = state.ordinalThresholds;
      if (gamma.size() != response_->numOrdinalThresholds()) return false;
      if (!gamma.empty() && gamma[0] != 0.0) return false;
      for (size_t s = 0; s < gamma.size(); ++s)
        if (!std::isfinite(gamma[s]) || (s > 0 && !(gamma[s] > gamma[s - 1])))
          return false;
    }
    // an NB sampler needs its omega latents (in latents); a state from
    // another family carries none and cannot continue. The shape is judged
    // only where this sampler draws it and the state holds one - finite,
    // positive and whole, the only kind the augmentation draws, and no larger
    // than maximumCount, since a y swap draws omega at it without first
    // redrawing it - and absent leaves the sampler's own.
    if (response_->carriesShape() && state.latents.size() != n) return false;
    if (response_->drawsShape() && !std::isnan(state.shape) &&
        (!(state.shape > 0.0) || !std::isfinite(state.shape) ||
         state.shape != std::round(state.shape) ||
         state.shape > maximumCount))
      return false;
    if (forests_[0].useDart && !state.dartProbabilities.empty() &&
        state.dartProbabilities.size() != data_.numPredictors)
      return false;
    if (!drawnScalarsAreValid(state) || !generatorStateIsValid(state))
      return false;
    if (state.fitMax < state.fitMin) return false;
    // an nbinom state always carries its log-mean shift as an increasing pair;
    // an equal one is from no state this model writes
    if (response_->carriesShape() && !(state.fitMax > state.fitMin))
      return false;
    // heteroscedastic: a variance state must carry one flat tree per variance
    // tree, each well-formed AND with every leaf a positive, finite scale (a
    // variance, unlike a Gaussian mean leaf) - the scale-leaf validation. A
    // tree the install would merge or collapse (rebuildVarianceForest) is the
    // verdict's, as on the mean side. The SAVED buffer is held to form and
    // positivity only (see below); its size is savedStateCapacity's.
    if (varianceForest_) {
      if (state.varianceTrees.size() != varianceForest_->numTrees) return false;
      // mask channels pair one-to-one with their flat trees when present;
      // trees holding wide rules without a channel fail the builds below
      if (!state.varianceTreeMasks.empty() &&
          state.varianceTreeMasks.size() != state.varianceTrees.size())
        return false;
      if (!state.savedVarianceTreeMasks.empty() &&
          state.savedVarianceTreeMasks.size() !=
            state.savedVarianceTrees.size())
        return false;
      for (size_t j = 0; j < state.varianceTrees.size(); ++j)
        if (!stageLiveVarianceTree(state, j, scratch, scratchIndices.data(),
                                   params, notClean))
          return false;
      // the saved trees: form and the scale-leaf rule. A saved slot
      // is a historical replay target routed over NEW rows, never over this
      // sampler's partition.
      for (size_t s = 0; s < state.savedVarianceTrees.size(); ++s) {
        const std::vector<FlatNode>& saved(state.savedVarianceTrees[s]);
        const std::uint64_t* masks = state.savedVarianceTreeMasks.empty()
          ? nullptr : state.savedVarianceTreeMasks[s].data();
        size_t numMaskWords = state.savedVarianceTreeMasks.empty()
          ? 0 : state.savedVarianceTreeMasks[s].size();
        if (!flatTreeIsWellFormed(data_, saved.data(), saved.size(), masks,
                                  numMaskWords))
          return false;
        for (const FlatNode& node : saved)
          if (flatKindOf(node) == FlatKind::leaf &&
              !(node.value > 0.0 && std::isfinite(node.value)))
            return false;
      }
    } else if (!state.varianceTrees.empty() ||
               !state.savedVarianceTrees.empty()) {
      return false;
    }
    return true;
  }

  /// Whether every live tree's leaf values lie in the monotone order as the
  /// store stands, has-missing flags included. Trivially true off the
  /// monotone leaf.
  bool monotoneLeavesInOrder() const {
    if constexpr (TreeDrawLeafModel<L>) {
      for (const Forest<L, ResidT>& forest : forests_)
        for (size_t t = 0; t < forest.numTrees; ++t)
          if (!monotoneLeavesInOrder(forest, t, forest.muByTree[t].data()))
            return false;
    }
    return true;
  }

  /// Whether tree t's leaf values, indexed by arena id and read at its bottom
  /// nodes alone, lie in the monotone order as the store stands. Reads the
  /// rules, the values, the cut and level counts and the has-missing flags,
  /// never the partition, so it holds for a tree mid-repartition. Trivially
  /// true off the monotone leaf.
  bool monotoneLeavesInOrder(const Forest<L, ResidT>& forest, size_t t,
                             const double* paramByNode) const {
    if constexpr (TreeDrawLeafModel<L>) {
      return monotoneTreeIsFeasible(forest.trees[t], data_,
                                    forest.leaf.directions.data(), paramByNode);
    } else {
      (void) forest;
      (void) t;
      (void) paramByNode;
      return true;
    }
  }

  /// Tree t, whose leaf values, indexed by arena id, leave the monotone order
  /// - a state or a warm-start donor holding them so, or leaves a collapse or
  /// a remap merged or newly related - is merged where the order breaks
  /// (collapseMonotoneTree), each merged leaf at the mean of the leaves it
  /// replaces weighted by their rows under the working weights; no leaf is
  /// set to 0. The tree's rows must be routed. A tree in order keeps its
  /// values. Returns whether the tree was changed. Compiled out off the
  /// monotone leaf.
  bool repairInfeasibleMonotoneTree(Forest<L, ResidT>& forest, size_t t,
                                    std::vector<double>& paramByNode) {
    if constexpr (TreeDrawLeafModel<L>) {
      if (paramByNode.size() < forest.trees[t].nodes.size())
        paramByNode.resize(forest.trees[t].nodes.size(), 0.0);
      if (!monotoneLeavesInOrder(forest, t, paramByNode.data()))
        return collapseMonotoneTree(forest.trees[t], data_,
                                    forest.leaf.directions.data(),
                                    response_->workingWeights(), paramByNode);
    } else {
      (void) forest;
      (void) t;
      (void) paramByNode;
    }
    return false;
  }

  /// Rebuilds forest f's live trees, partitions, and fits from a flat state's
  /// live channel against the current cut grid, zeroing and re-accumulating
  /// totalFits. False if a flat tree fails to rebuild. Shared by setState and
  /// the warm-start installForest.
  ///
  /// A tree that routes no row of the current data to some bottom node (its
  /// predictors changed after it was drawn) is merged as forceRefreshTrees
  /// merges it: constant and vector leaves take the weighted mean of the
  /// subtree they replace, function leaves keep their per-observation fits,
  /// and a monotone tree the merge takes out of the cone is merged where its
  /// order breaks (repairInfeasibleMonotoneTree). A split
  /// the flat tree holds outside the interval its ancestors leave (two splits
  /// stacked on one value, which no sampler writes) is merged by the same
  /// pass, whether or not missing values keep both its sides occupied, and so
  /// is a split this forest's column mask or interaction constraint forbids:
  /// the first such split on each path from the root becomes one leaf with
  /// everything beneath it. A monotone tree whose leaf values leave the cone
  /// as stored is merged likewise. Any other tree is installed exactly.
  ///
  /// altered, when non-null, is set if any tree was installed other than as
  /// its flat form holds it - a bottom, a split outside its interval or a
  /// forbidden split merged, a missing direction dropped, a monotone tree
  /// merged - and is never cleared. It is set for exactly the trees
  /// stateIsValid's verdict reports, both staging a tree by the one routine.
  ///
  /// An exception or a false part way leaves the trees installed before it
  /// installed, the tree being installed a single leaf at 0 and the rest as
  /// they were (settleAfterAllocationFailure).
  bool rebuildLiveForest(size_t f, const ForestStateData& fs,
                         std::vector<double>& params,
                         bool* altered = nullptr) {
    bool installed = false;
    try {
      installed = installLiveForestTrees(f, fs, params, altered);
    } catch (...) {
      settleAfterAllocationFailure();
      throw;
    }
    if (!installed && treeInFlight_ != noTreeInFlight)
      settleAfterAllocationFailure();
    return installed;
  }

  /// rebuildLiveForest's installs, tree by tree.
  bool installLiveForestTrees(size_t f, const ForestStateData& fs,
                              std::vector<double>& params, bool* altered) {
    Forest<L, ResidT>& forest = forests_[f];
    size_t n = data_.numObservations;
    misc_setVectorToConstant(forest.totalFits.data(), n, 0.0);
    forest.totalFitsScale = 1.0;
    size_t paramStride = 1;
    if constexpr (L::hasVectorParams) paramStride = forest.leaf.numParams();
    for (size_t t = 0; t < forest.numTrees; ++t) {
      forestInFlight_ = f;
      treeInFlight_ = t;
      treeInFlightRegrown_ = true;
      forest.trees[t].initialize(forest.indexBuffer.data() + t * n, n);
      const std::uint64_t* masks =
        fs.treeMasks.empty() ? nullptr : fs.treeMasks[t].data();
      size_t numMaskWords =
        fs.treeMasks.empty() ? 0 : fs.treeMasks[t].size();
      bool needsMerge = false;
      if constexpr (!L::hasVectorParams) {
        if (!forest.trees[t].stageFromFlat(data_, fs.trees[t].data(),
                                           fs.trees[t].size(), params, 1,
                                           nullptr, masks, numMaskWords,
                                           needsMerge, altered))
          return false;
      } else {
        if (!forest.trees[t].stageFromFlat(data_, fs.trees[t].data(),
                                           fs.trees[t].size(), params,
                                           forest.leaf.numParams(),
                                           fs.treeParams[t].data(), masks,
                                           numMaskWords, needsMerge, altered))
          return false;
      }
      if (needsMerge) {
        forest.trees[t].collapseEmptyNodes(data_, response_->workingWeights(),
                                           params, paramStride);
        if (altered != nullptr) *altered = true;
      }
      // containment backstop (design): the live tree carries this forest's
      // constraint and column mask, and the collapse above took out every
      // split either forbids, so nothing treeLogProbability would mis-score
      // is left on any live-install path. Trivially passes for an
      // unrestricted forest (null short-circuit).
      if (!forest.trees[t].interactionSubtreeIsValid(0)) return false;
      if (!forest.trees[t].columnMaskSubtreeIsValid(0)) return false;
      if constexpr (L::hasFunctionParams) {
        // the recorded slab IS the tree's parameters; copy restores bitwise
        std::memcpy(forest.treeFits.data() + t * n, fs.treeParams[t].data(),
                    n * sizeof(double));
      } else {
        // a state or a warm start's donor may hold leaf values outside the
        // cone as stored, and a merge above can leave it
        if (repairInfeasibleMonotoneTree(forest, t, params) &&
            altered != nullptr)
          *altered = true;
        setTreeFits(forest, t, params);
      }
      if constexpr (leafIsConstant) rebuildLeafOf(forest, t);
      addTreeFitsToTotal(forest, t);
      treeInFlight_ = noTreeInFlight;
      treeInFlightRegrown_ = false;
    }
    return true;
  }

  /// Warm start: seed the live forest(s) from a donor's flat trees, and
  /// sigma, k, the DART concentration and the amplitudes where this chain
  /// draws them, leaving its rng, latents, and saved-tree buffer untouched -
  /// the donor supplies a starting position, not a continuation, and never a
  /// model value. The trees are built against the store's cut points as they
  /// stand, by the routine a state's install builds them by
  /// (rebuildLiveForest), whose \p altered this is, a monotone tree out of
  /// order merged where the order breaks, and every row is marked. Callers
  /// guarantee shape compatibility; false signals only a flat tree that
  /// failed to rebuild.
  bool installForest(const ChainStateData& state, bool* altered = nullptr) {
    if (state.forests.size() != forests_.size()) return false;
    response_->markEveryRow();
    std::vector<double> params;
    for (size_t f = 0; f < forests_.size(); ++f) {
      const ForestStateData& fs = state.forests[f];
      if (fs.trees.size() != forests_[f].numTrees) return false;
      if (!rebuildLiveForest(f, fs, params, altered))
        return false;
#ifdef BARTCORE_TEST_INSTALL_FAULT
      if (testInstallFault.fires()) return false;
#endif
      if (forests_[f].updateK && !std::isnan(fs.k)) forests_[f].k = fs.k;
    }
    installDrawnScalars(state);
    if (combiner_) combiner_->restoreGlue(state);
    return true;
  }

  /// The warm start's variance half, run by installForests right after
  /// installForest so a refusal can name the variance forest rather than the
  /// shape: the donor's flat trees, built against the store's cut points as
  /// they stand, as setState installs them (rebuildVarianceForest), whose
  /// \p altered this is. False when a flat tree fails to rebuild.
  bool installVarianceForest(
      const std::vector<std::vector<FlatNode>>& trees,
      const std::vector<std::vector<std::uint64_t>>& masks,
      bool* altered = nullptr) {
    return rebuildVarianceForest(trees, masks, altered);
  }

  /// Fills \p fs, forest \p f of a warm start's assembled donor, with single
  /// leaves up to this forest's tree count: each a leaf at 0, with slopes or
  /// fits of 0 where the leaf carries them and an empty mask where the
  /// forest has a mask channel, the tree a new fit's forest starts as.
  void appendSingleLeaves(ForestStateData& fs, size_t f) const {
    bool params =
      L::hasVectorParams || L::hasFunctionParams || !fs.treeParams.empty();
    while (fs.trees.size() < forests_[f].numTrees) {
      fs.trees.emplace_back(1);
      if (params) fs.treeParams.emplace_back(singleLeafParams(f), 0.0);
      if (!fs.treeMasks.empty()) fs.treeMasks.emplace_back();
    }
  }

  /// The slopes or fits a single leaf of forest \p f carries: one per slope
  /// of a linear leaf, one per row of a function leaf, none otherwise.
  size_t singleLeafParams(size_t f) const {
    if constexpr (L::hasVectorParams)
      return forests_[f].leaf.numParams() - 1;
    else if constexpr (L::hasFunctionParams)
      return data_.numObservations;
    (void) f;
    return 0;
  }

  /// Forest \p f's slots by blocks() block, in block order; without blocks,
  /// one list of every slot. Every block holds at least one tree (the
  /// bridge refuses a count of 0).
  std::vector<std::vector<size_t>> slotsByBlock(size_t f) const {
    const Forest<L, ResidT>& forest = forests_[f];
    std::vector<std::vector<size_t>> out(forest.blockMasks.empty() ? 1 : 0);
    for (size_t t = 0; t < forest.numTrees; ++t) {
      size_t b = forest.blockMasks.empty() ? 0 : forest.blockOfTree[t];
      if (b >= out.size()) out.resize(b + 1);
      out[b].push_back(t);
    }
    return out;
  }

  /// The index donorTreesOf reads as a single leaf.
  static constexpr size_t singleLeaf = static_cast<size_t>(-1);

  bool hasBlocks(size_t f) const { return !forests_[f].blockMasks.empty(); }
  bool liveTreeIsLeaf(size_t f, size_t t) const {
    return forests_[f].trees[t].at(0).isBottom();
  }

  /// A warm start's clean placement under blocks(): each of forest \p f's
  /// blocks in turn takes, in the donor's order, up to its count of the
  /// first \p given trees of \p fs that no earlier block took and that its
  /// slots hold as stored (stageLiveTree). Where a tree is left out, the
  /// trees that split are offered first once more and the single leaves
  /// after them, each block's then in the donor's order: with disjoint
  /// blocks only a single leaf fits two. \p slots receives the donor index
  /// by slot, singleLeaf where none. True where all are placed.
  bool placeDonorTrees(size_t f, const ForestStateData& fs, size_t given,
                       std::vector<size_t>& slots) const {
    Tree scratch;
    std::vector<index_t> scratchIndices(data_.numObservations);
    std::vector<double> params;
    std::vector<size_t> order(given), kept;
    for (size_t t = 0; t < given; ++t) order[t] = t;
    for (int pass = 0; pass < 2; ++pass) {
      std::vector<bool> taken(given, false);
      size_t placed = 0;
      slots.assign(forests_[f].numTrees, singleLeaf);
      for (const std::vector<size_t>& block : slotsByBlock(f)) {
        kept.clear();
        for (size_t i = 0; i < given && kept.size() < block.size(); ++i) {
          size_t t = order[i];
          bool notClean = false;
          if (taken[t] ||
              !stageLiveTree(forests_[f], fs, t, block[0], scratch,
                             scratchIndices.data(), params, &notClean) ||
              notClean)
            continue;
          taken[t] = true;
          kept.push_back(t);
        }
        std::sort(kept.begin(), kept.end());
        for (size_t k = 0; k < kept.size(); ++k) slots[block[k]] = kept[k];
        placed += kept.size();
      }
      if (placed == given) return true;
      std::stable_partition(order.begin(), order.end(), [&](size_t t) {
        return fs.trees[t].size() > 1;
      });
    }
    return false;
  }

  /// The variance forest's twin: single leaves at 1 up to its tree count.
  /// Requires a variance forest.
  void appendSingleVarianceLeaves(ChainStateData& state) const {
    FlatNode one;
    one.value = 1.0;
    while (state.varianceTrees.size() < varianceForest_->numTrees) {
      state.varianceTrees.push_back({one});
      if (!state.varianceTreeMasks.empty())
        state.varianceTreeMasks.emplace_back();
    }
  }

  /// \p from, a warm start's assembled donor, with each mean forest holding
  /// the trees \p mean names of it and the variance forest those \p variance
  /// names, in that order, with their slopes, fits and masks, a single leaf
  /// where one names singleLeaf, then single leaves to this chain's counts.
  /// An empty list takes that forest as it is. \p cut, where non-null, holds
  /// \p from's cut-back marks and receives those of the trees picked.
  ChainStateData donorTreesOf(const ChainStateData& from,
                              const std::vector<std::vector<size_t>>& mean,
                              const std::vector<size_t>& variance,
                              DonorCutBack* cut = nullptr) const {
    ChainStateData out = from;
    auto pick = [](auto& to, const auto& source,
                   const std::vector<size_t>& indices, const auto& leaf) {
      if (source.empty()) return;
      to.clear();
      for (size_t i : indices) to.push_back(i == singleLeaf ? leaf : source[i]);
    };
    // a pick reads the marks it replaces, so it fills a list of its own
    auto pickMarks = [&](std::vector<std::uint8_t>& marks,
                         const std::vector<size_t>& indices) {
      std::vector<std::uint8_t> picked;
      pick(picked, marks, indices, std::uint8_t(0));
      marks.swap(picked);
    };
    const std::vector<std::uint64_t> noMask;
    for (size_t f = 0; f < forests_.size(); ++f) {
      if (mean[f].empty()) continue;
      const ForestStateData& source = from.forests[f];
      ForestStateData& fs = out.forests[f];
      pick(fs.trees, source.trees, mean[f], std::vector<FlatNode>(1));
      pick(fs.treeParams, source.treeParams, mean[f],
           std::vector<double>(singleLeafParams(f), 0.0));
      pick(fs.treeMasks, source.treeMasks, mean[f], noMask);
      if (cut != nullptr && f < cut->forests.size())
        pickMarks(cut->forests[f], mean[f]);
      appendSingleLeaves(fs, f);
    }
    if (!variance.empty()) {
      FlatNode one;
      one.value = 1.0;
      pick(out.varianceTrees, from.varianceTrees, variance,
           std::vector<FlatNode>{one});
      pick(out.varianceTreeMasks, from.varianceTreeMasks, variance, noMask);
      if (cut != nullptr) pickMarks(cut->variance, variance);
      appendSingleVarianceLeaves(out);
    }
    return out;
  }

  /// The variance over the rows of each live tree's fits as installed, in
  /// forest \p f's slot order: what a warm start into fewer trees ranks the
  /// donor's trees by. A row weighs by its case weight and a row out of the
  /// likelihood not at all (ResponseModel::caseWeight), the working weights
  /// not being read, so no latent draw moves the ranking.
  void liveTreeVariation(size_t f, std::vector<double>& out) const {
    const Forest<L, ResidT>& forest = forests_[f];
    size_t n = data_.numObservations;
    out.resize(forest.numTrees);
    for (size_t t = 0; t < forest.numTrees; ++t) {
      if constexpr (leafIsConstant) {
        const double* mu = forest.muByTree[t].data();
        const std::uint32_t* leaf = forest.leafOf.data() + t * n;
        out[t] = rowVariance([&](size_t i) { return mu[leaf[i]]; });
      } else {
        const double* fits = forest.treeFits.data() + t * n;
        out[t] = rowVariance([&](size_t i) { return fits[i]; });
      }
    }
  }

  /// The variance forest's twin, of the log of each tree's factors. Requires
  /// a variance forest.
  void liveVarianceTreeVariation(std::vector<double>& out) const {
    const VarianceForest& vf = *varianceForest_;
    size_t n = data_.numObservations;
    out.resize(vf.numTrees);
    for (size_t j = 0; j < vf.numTrees; ++j) {
      const double* factor = vf.factorByTree.data() + j * n;
      out[j] = rowVariance([&](size_t i) { return std::log(factor[i]); });
    }
  }

  /// The variance of \p value over the rows, each weighted by its case
  /// weight; 0 where no row is in the likelihood. Values are taken from the
  /// first row's, so that a tree cut back to one leaf varies by exactly 0 and
  /// ties with every other.
  template <typename Value>
  double rowVariance(Value&& value) const {
    size_t n = data_.numObservations;
    double total = 0.0, sum = 0.0, origin = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double w = response_->caseWeight(i);
      if (!(w > 0.0)) continue;
      if (!(total > 0.0)) origin = value(i);
      total += w;
      sum += w * (value(i) - origin);
    }
    if (!(total > 0.0)) return 0.0;
    double mean = sum / total, squares = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double w = response_->caseWeight(i);
      if (!(w > 0.0)) continue;
      double d = value(i) - origin - mean;
      squares += w * d * d;
    }
    return squares / total;
  }

  /// Counts what the warm start just installed changed in the trees it was
  /// given: this chain's live trees, flattened, against \p assembled, the
  /// scratch the install read, slot for slot. That scratch holds the sides
  /// drawn and the coefficients restated, so neither is counted, and the
  /// single leaves that fill a larger forest, which are not either; a tree
  /// \p cut marks, cut back before the build, counts as cut back. \p offered
  /// and \p taken hold, by mean forest, the donor's count and how many of
  /// its trees went in, \p varianceOffered the variance forest's count.
  /// \p mean gathers the mean forests and \p variance the variance forest,
  /// each adding to what it holds. Requires the install of \p assembled to
  /// have just succeeded.
  void countDonorTrees(const ChainStateData& assembled,
                       const DonorCutBack& cut,
                       const std::vector<size_t>& offered,
                       const std::vector<size_t>& taken,
                       size_t varianceOffered, WarmStartTreeCounts& mean,
                       WarmStartTreeCounts& variance) {
    using Trees = std::vector<std::vector<FlatNode>>;
    // the trees alone are read, so the mark's rows are immaterial: every row
    ChainStateData live;
    getState(live, false, LeafRows{});
    auto count = [&](const Trees& given, const std::vector<std::uint8_t>& marks,
                     const Trees& got, size_t donorCount, size_t taken,
                     WarmStartTreeCounts& counts) {
      counts.offered += donorCount;
      counts.taken += taken;
      counts.singleLeaves += got.size() - taken;
      for (size_t t = 0; t < got.size(); ++t) {
        const std::vector<FlatNode>& before(given[t]);
        const std::vector<FlatNode>& after(got[t]);
        if ((t < marks.size() && marks[t] != 0) ||
            after.size() < before.size()) {
          ++counts.cutBack;
        } else {
          // node for node the tree the donor gave: a split's payload or its
          // side for missing values is all that can differ
          bool moved = false, dropped = false;
          for (size_t i = 0; i < after.size(); ++i) {
            FlatKind kind = flatKindOf(before[i]);
            if (kind == FlatKind::leaf) continue;
            moved = moved || (kind == FlatKind::ordinal &&
                              before[i].value != after[i].value);
            dropped = dropped || ((before[i].flags ^ after[i].flags) &
                                  flatMissingGoesRight) != 0;
          }
          if (moved)
            ++counts.moved;
          else if (dropped)
            ++counts.sideDropped;
        }
      }
    };
    const std::vector<std::uint8_t> none;
    for (size_t f = 0; f < forests_.size(); ++f)
      count(assembled.forests[f].trees,
            f < cut.forests.size() ? cut.forests[f] : none,
            live.forests[f].trees, offered[f], taken[f], mean);
    count(assembled.varianceTrees, cut.variance, live.varianceTrees,
          varianceOffered,
          std::min(varianceOffered, live.varianceTrees.size()), variance);
  }

  /// Whether a state's leaf-covariate calibration block fits this forest's
  /// leaf: absent, or one finite center and one scale per designated column,
  /// the scale finite and positive or, for a column without spread, not a
  /// number; and under gp absent or, beside the centers, one finite positive
  /// lengthscale per column. A leaf without covariates takes no block.
  static bool leafCalibrationIsValid(const Forest<L, ResidT>& forest,
                                     const ForestStateData& fs) {
    std::size_t q = 0;
    if constexpr (L::hasVectorParams || L::hasFunctionParams)
      q = forest.leaf.numCovariates();
    else
      (void) forest;
    const bool haveCenters = !fs.leafCovariateCenters.empty();
    if (haveCenters != !fs.leafCovariateScales.empty()) return false;
    if (haveCenters) {
      if (q == 0 || fs.leafCovariateCenters.size() != q ||
          fs.leafCovariateScales.size() != q)
        return false;
      for (std::size_t j = 0; j < q; ++j) {
        double scale = fs.leafCovariateScales[j];
        if (!std::isfinite(fs.leafCovariateCenters[j]) ||
            !(std::isnan(scale) || (std::isfinite(scale) && scale > 0.0)))
          return false;
      }
    }
    if (!fs.leafLengthscales.empty()) {
      if (!L::hasFunctionParams || !haveCenters ||
          fs.leafLengthscales.size() != q)
        return false;
      for (double l : fs.leafLengthscales)
        if (!std::isfinite(l) || !(l > 0.0)) return false;
    }
    return true;
  }

  /// What both installs do with the chain-level scalars: sigma and the DART
  /// concentration go in only where this chain draws them and the state holds
  /// one, sigma as stored, on the internal scale. A sigma the chain holds
  /// fixed is model and is not touched. The DART split weights and delay
  /// counter are state whatever the concentration is. The forests sharing a
  /// total take one k, the first the state holds among them, so that a state
  /// captured where some of them had left the group leaves the group's k one
  /// number.
  void installDrawnScalars(const ChainStateData& state) {
    if (drawsSigma() && !std::isnan(state.sigma)) sigma_ = state.sigma;
    for (std::size_t f : sharers_) {
      if (f >= state.forests.size() || std::isnan(state.forests[f].k)) continue;
      for (std::size_t g : sharers_)
        if (forests_[g].updateK) forests_[g].k = state.forests[f].k;
      break;
    }
    Forest<L, ResidT>& forest = forests_[0];
    if (forest.useDart && !state.dartProbabilities.empty()) {
      // the tree prior points at this vector's storage; overwrite in place
      std::memcpy(forest.dart.probabilities.data(),
                  state.dartProbabilities.data(),
                  state.dartProbabilities.size() * sizeof(double));
      if (forest.dart.updateAlpha && !std::isnan(state.dartAlpha))
        forest.dart.alpha = state.dartAlpha;
      forest.dart.setNumUpdatesSkipped(state.dartNumUpdatesSkipped);
    }
  }

  /// Starts DART as a new fit does, for a warm start whose donor has none:
  /// the split weights equal over the columns the forest may use and the
  /// concentration at the options' value, as DartPrior::initialize leaves
  /// them, but the delay counter at its end, so that the next sweep's update
  /// draws the weights from the trees installed. Requires DART.
  void startDartFresh() {
    Forest<L, ResidT>& forest = forests_[0];
    std::vector<double>& probabilities = forest.dart.probabilities;
    double allowed = 0.0;
    for (size_t j = 0; j < probabilities.size(); ++j)
      allowed += forest.columnMask.empty() || forest.columnMask[j] != 0
                   ? 1.0 : 0.0;
    // in place: the tree prior points at this storage
    for (size_t j = 0; j < probabilities.size(); ++j)
      probabilities[j] = forest.columnMask.empty() || forest.columnMask[j] != 0
                           ? 1.0 / allowed : 0.0;
    forest.dart.alpha = options_.dart.alpha;
    forest.dart.setNumUpdatesSkipped(forest.dart.updateDelay);
  }

  /// Starts the variance forest as a new fit does, for a warm start whose
  /// donor has none: every tree a root at the m-th root of the starting
  /// variance and every row's variance the starting variance, as
  /// VarianceForest::initialize leaves them, the starting variance being the
  /// retained residual prior's estimate on the transform in force. The trees
  /// keep the forest's column restriction. Requires a variance forest.
  void startVarianceForestFresh() {
    VarianceForest& vf = *varianceForest_;
    size_t n = data_.numObservations;
    double sigma = varianceSigmaEstimate_ / response_->sigmaScale();
    double initialVariance = sigma * sigma;
    for (size_t j = 0; j < vf.numTrees; ++j)
      vf.trees[j].initialize(vf.indexBuffer.data() + j * n, n);
    std::fill(vf.factorByTree.begin(), vf.factorByTree.end(),
              std::pow(initialVariance, 1.0 / static_cast<double>(vf.numTrees)));
    std::fill(vf.combinedVariance.begin(), vf.combinedVariance.end(),
              initialVariance);
  }

  /// Installs a state stateIsValid accepted; false only on the invariant
  /// violation of a validated tree failing to rebuild. The model is this
  /// chain's and stays: the response transform, the leaf scale, a supplied
  /// gp lengthscale, and every scalar, amplitude and amplitude variance the
  /// chain holds fixed; so does the leaf covariates' standardization, which
  /// is data, with a gp leaf's heuristic lengthscales. Every value goes in as
  /// stored, a number on the internal scale read against this chain's
  /// transform and standardization; neither the transform nor the
  /// standardization the state records is read, so a state from another one
  /// is not converted: a linear leaf's slopes go in as stored. A chain that
  /// has drawn no latents goes on from the state's (continueLatents); any
  /// other marks every row, the install a change like a setter's.
  ///
  /// altered, when non-null, is set if a live tree, mean or variance, was
  /// installed other than as stored (rebuildLiveForest,
  /// rebuildVarianceForest) and is never cleared. A value the chain keeps as
  /// its own, a generator it does not take and the saved draws, which are
  /// copied, leave it alone.
  ///
  /// A saved-tree block the size of this chain's store is copied slot for
  /// slot, so the ring goes on as the state held it, and an empty one leaves
  /// the store alone. From a block of any other size the draws \p newest
  /// names - ring slots of the state's own store, oldest first - go to slots
  /// 0 on with their parameters, masks and variance trees, the rest of this
  /// store staying as it is; the caller holds newest.count to both stores.
  bool setState(const ChainStateData& state, bool* altered = nullptr,
                SavedDrawSlots newest = SavedDrawSlots()) {
    if (state.forests.size() != forests_.size()) return false;
    response_->markEveryRow();
    // RESTORE CONTRACT: the response's own state goes in BEFORE the trees, so
    // a merge of a leaf no row reaches weighs its subtree under the state's
    // working weights (omega, lambda) rather than the destination's. Each
    // restore below is fit-free - a copy plus a working-response or weight
    // rebuild that reads no tree, sigma or surface - which is what makes that
    // order admissible; keep them so.
    // An NB response's restoreLatents rebuilds the working response from omega
    // AND r, so a drawn shape MUST be reinstalled before the latents - a
    // restore that installs omega first would rebuild working against the
    // stale r. stateIsValid guaranteed a finite positive r where one is
    // present.
    if (response_->drawsShape() && !std::isnan(state.shape))
      response_->restoreShape(state.shape);
    if (!state.latents.empty())
      response_->restoreLatents(state.latents.data());
    // estimated mode reinstalls its last grid draw, which stateIsValid found
    // positive; fixed mode keeps its own constant
    if (response_->drawsResidualDf() && !std::isnan(state.residualDf))
      response_->restoreResidualDf(state.residualDf);
    // stateIsValid guaranteed a full length-(K-1) cutpoint vector for an
    // ordinal sampler; z was restored above under these same cutpoints
    if (response_->carriesOrdinalThresholds())
      response_->restoreOrdinalThresholds(state.ordinalThresholds.data());
    bool moved = false;
    std::vector<double> params;
    for (size_t f = 0; f < forests_.size(); ++f) {
      Forest<L, ResidT>& forest = forests_[f];
      const ForestStateData& fs = state.forests[f];
      if (!rebuildLiveForest(f, fs, params, &moved)) return false;
      if (fs.savedTrees.size() != forest.savedTrees.size()) {
        size_t stateCapacity = fs.savedTrees.size() / forest.numTrees;
        for (size_t i = 0; i < newest.count; ++i) {
          size_t from = ((newest.first + i) % stateCapacity) * forest.numTrees;
          size_t to = i * forest.numTrees;
          for (size_t t = 0; t < forest.numTrees; ++t) {
            forest.savedTrees[to + t] = fs.savedTrees[from + t];
            if constexpr (L::hasVectorParams || L::hasFunctionParams)
              forest.savedTreeParams[to + t] = fs.savedTreeParams[from + t];
            if (data_.hasPooledCategorical) {
              if (fs.savedTreeMasks.empty())
                forest.savedTreeMasks[to + t].clear();
              else
                forest.savedTreeMasks[to + t] = fs.savedTreeMasks[from + t];
            }
          }
        }
      } else if (!fs.savedTrees.empty()) {
        forest.savedTrees = fs.savedTrees;
        if constexpr (L::hasVectorParams || L::hasFunctionParams)
          forest.savedTreeParams = fs.savedTreeParams;
        if (data_.hasPooledCategorical) {
          if (fs.savedTreeMasks.empty())
            forest.savedTreeMasks.assign(forest.savedTrees.size(),
                                         std::vector<std::uint64_t>());
          else
            forest.savedTreeMasks = fs.savedTreeMasks;
        }
      }
      if (forest.updateK && !std::isnan(fs.k)) forest.k = fs.k;
    }
    installDrawnScalars(state);
    if (combiner_) combiner_->restoreGlue(state);
    // heteroscedastic: rebuild the variance trees and recompute s^2(x) from the
    // restored positive factors (stateIsValid checked count, form, positivity)
    if (varianceForest_) {
      if (!rebuildVarianceForest(state.varianceTrees, state.varianceTreeMasks,
                                 &moved))
        return false;
      // the mean side's shape: an empty block carries nothing, which off
      // keepTrees is the only thing there is to carry, and a block of another
      // size gives its newest draws
      VarianceForest& vf = *varianceForest_;
      if (state.savedVarianceTrees.size() != vf.savedTrees.size()) {
        size_t stateCapacity = state.savedVarianceTrees.size() / vf.numTrees;
        for (size_t i = 0; i < newest.count; ++i) {
          size_t from = ((newest.first + i) % stateCapacity) * vf.numTrees;
          size_t to = i * vf.numTrees;
          for (size_t j = 0; j < vf.numTrees; ++j) {
            vf.savedTrees[to + j] = state.savedVarianceTrees[from + j];
            if (data_.hasPooledCategorical) {
              if (state.savedVarianceTreeMasks.empty())
                vf.savedTreeMasks[to + j].clear();
              else
                vf.savedTreeMasks[to + j] =
                  state.savedVarianceTreeMasks[from + j];
            }
          }
        }
      } else if (!state.savedVarianceTrees.empty()) {
        vf.savedTrees = state.savedVarianceTrees;
        if (data_.hasPooledCategorical) {
          if (state.savedVarianceTreeMasks.empty())
            vf.savedTreeMasks.assign(vf.savedTrees.size(),
                                     std::vector<std::uint64_t>());
          else
            vf.savedTreeMasks = state.savedVarianceTreeMasks;
        }
      }
    }
    // a serialized generator of a different kind (a single-chain state
    // riding R's stream restored into a dedicated-generator chain, say)
    // cannot be installed; the destination keeps its own stream, which
    // only forfeits bitwise continuation across generator kinds
    if (!state.rngState.empty() &&
        state.rngState.size() == ext_rng_getSerializedStateLength(rng_))
      ext_rng_readSerializedState(rng_, state.rngState.data());
    if (!hasDrawnLatents_) continueLatents(state, moved);
    if (altered != nullptr && moved) *altered = true;
    sweepCount_ = 0;
    return true;
  }

  ext_rng* rng() const { return rng_; }
  const L& leaf() const { return forests_[0].leaf; }
  /// The first forest's leaf standardization, its mark read at the rows
  /// \p markRows reads.
  LeafStandardization leafStandardization(const LeafRows& markRows) const {
    return forests_[0].leaf.standardization(markRows);
  }
  /// The case weights in force, the host's, which every chain shares.
  const double* weights() const { return weights_; }

  /// This chain's GP fallback census, summed over its forests. Zero for every
  /// leaf model without a size cap, which is every one but the GP leaf.
  GPFallbackTally gpFallbackTally() const {
    GPFallbackTally total;
    if constexpr (L::hasFunctionParams)
      for (const Forest<L, ResidT>& forest : forests_)
        total.add(forest.leaf.fallbackTally());
    return total;
  }
  void resetGPFallbackTally() {
    if constexpr (L::hasFunctionParams)
      for (Forest<L, ResidT>& forest : forests_)
        forest.leaf.resetFallbackTally();
  }
  /// On the original response scale, symmetric with setSigma.
  double sigma() const { return sigma_ * response_->sigmaScale(); }
  /// What the variance surface is multiplied by to read on the original
  /// response scale, sigmaScale squared.
  double varianceScale() const {
    return response_->sigmaScale() * response_->sigmaScale();
  }
  double k() const { return forests_[0].k; }
  size_t numTrees() const { return forests_[0].numTrees; }
  const Tree& tree(size_t t) const { return forests_[0].trees[t]; }
  /// Forest f's tree t. Chain::tree reaches forest 0 alone and keeps that
  /// meaning for its own callers; this is what a whole-sampler walk resolves
  /// through - the per-observation session's survivor table, and the
  /// structural checks (routing agreement) that must see a BCF or multinomial
  /// forest at all.
  const Tree& treeInForest(std::size_t f, std::size_t t) const {
    return forests_[f].trees[t];
  }
  /// Variance tree j. The scale twin of treeInForest: the variance forest sits
  /// outside forests_ and has no numTreesInForest entry, so a whole-sampler
  /// walk - the per-observation session's survivor table, the structural
  /// checks - reaches its trees through this and counts them with
  /// numVarianceTrees(). Dereferences the forest; a caller gates on
  /// hasVarianceForest().
  const Tree& varianceTree(std::size_t j) const {
    return varianceForest_->trees[j];
  }

private:
  friend struct TestPeer;

  /// Takes over the history of the latents \p state installed in a chain that
  /// has drawn none, and with it the state's own marks in place of every
  /// row's, so the chain goes on as the stored one does. Where the install
  /// \p moved a tree, the latents were drawn at other fits: every row stays
  /// marked, which the next sweep counts as a change. A state whose history
  /// is undrawn, as one stored without it is, leaves every row marked.
  void continueLatents(const ChainStateData& state, bool moved) {
    latentHistory_ = state.latentHistory;
    if (latentHistory_ == LatentHistory::undrawn || moved) return;
    response_->restoreMarkedRows(state.markedRows);
  }

  /// Forest f's per-tree fit slabs, tree-major (numObservations x numTrees); a
  /// consistency read of the cached fits for tests.
  void forestTreeFits(std::size_t f, double* out) const {
    const Forest<L, ResidT>& forest = forests_[f];
    size_t n = data_.numObservations;
    if constexpr (leafIsConstant) {
      // materialize the compact fits by gather (identical bytes to the slab)
      for (size_t t = 0; t < forest.numTrees; ++t) {
        const double* mu = forest.muByTree[t].data();
        const std::uint32_t* leaf = forest.leafOf.data() + t * n;
        double* o = out + t * n;
        for (size_t i = 0; i < n; ++i) o[i] = mu[leaf[i]];
      }
    } else {
      std::memcpy(out, forest.treeFits.data(),
                  n * forest.numTrees * sizeof(double));
    }
  }

  /// Test hook: split forest 0's tree 0 at (variableIndex, splitIndex) and
  /// strand its right child empty, then run tree 0's parameter draw exactly
  /// as a sweep does (updateK forced on) and report the k accounting the
  /// chi-k draw consumes. The stranded empty leaf must contribute nothing to
  /// the leaf count or the sum of squares, matching the function-leaf path.
  /// No public mutation strands an empty leaf, so this fabricates one.
  FunctionLeafDrawStats accountStrandedLeafKStats(int32_t variableIndex,
                                                  int32_t splitIndex) {
    Forest<L, ResidT>& forest = forests_[0];
    Tree& tree = forest.trees[0];
    const double* residual = response_->workingResponse();
    const double* weights = response_->workingWeights();
    size_t n = data_.numObservations;

    Rule rule;
    rule.variableIndex = variableIndex;
    rule.setSplitIndex(splitIndex);
    tree.birth(data_, 0, rule, residual, weights);
    int32_t rightChild = tree.at(0).leftChild + 1;
    tree.at(rightChild).begin = tree.at(rightChild).end;
    if constexpr (leafIsConstant) rebuildLeafOf(forest, 0);

    forest.updateK = true;
    forest.kSumSquaredParams = 0.0;
    forest.kNumLeaves = 0.0;
    if constexpr (leafTracksNodeAverages)
      tree.setNodeAverages(residual, weights);
    if constexpr (L::hasVectorParams || L::hasFunctionParams)
      std::copy(residual, residual + n, forest.treeY.begin());

    std::vector<double> fits(n, 0.0);
    sampleParametersAndSetFits(forest, 0, fits.data(), false);
    return FunctionLeafDrawStats{forest.kSumSquaredParams, forest.kNumLeaves};
  }

  /// Test hook: for each of forest 0's trees, run the stock
  /// rollTreeResidual + setNodeAverages pair and the fused pass over the SAME
  /// entering residual, and report whether they agree. The two are specified
  /// to differ in exactly one way - the suffstat's summation association - and
  /// nothing else pins that; in particular the bitwise residual identity is
  /// what keeps this landing out of the shifting class on treeY.
  ///
  /// Drives forest 0 against the response model's own working response and
  /// weights, so it is meaningful only for a single-forest chain with no
  /// variance forest (elsewhere run() supplies combiner or mean weights).
  /// Draws no rng and makes no move, so the chain's draw sequence is
  /// untouched; it does advance the fused run counter, and it leaves treeY
  /// and the node statistics where a roll-only sweep would - both are
  /// recomputed at the top of every tree body.
  FusedSuffstatCheck checkFusedSuffstatAgainstStock() {
    FusedSuffstatCheck result;
    if constexpr (!leafIsConstant) {
      return result;
    } else {
      Forest<L, ResidT>& forest = forests_[0];
      const double* forestY = response_->workingResponse();
      const double* forestWeights = response_->workingWeights();
      size_t n = data_.numObservations;
      std::vector<ResidT> entering, stockResid;
      std::vector<double> stockSumWeights, stockSumResponse;

      for (size_t t = 0; t < forest.numTrees; ++t) {
        Tree& tree(forest.trees[t]);
        entering.assign(forest.treeY.begin(), forest.treeY.end());

        rollTreeResidual(forest, t, forestY);
        tree.setNodeAverages(forest.treeY.data(), forestWeights);
        stockResid.assign(forest.treeY.begin(), forest.treeY.end());
        stockSumWeights.clear();
        stockSumResponse.clear();
        tree.bottomScratch.clear();
        tree.fillBottom(0, tree.bottomScratch);
        for (int32_t b : tree.bottomScratch) {
          stockSumWeights.push_back(tree.at(b).sumWeights);
          stockSumResponse.push_back(tree.at(b).sumWeightedResponse);
        }

        std::copy(entering.begin(), entering.end(), forest.treeY.begin());
        if (!rollAndSetNodeAveragesFused(forest, t, forestY, forestWeights)) {
          std::copy(stockResid.begin(), stockResid.end(),
                    forest.treeY.begin());
          continue;
        }
        ++result.numTreesFused;
        for (size_t i = 0; i < n; ++i)
          if (forest.treeY[i] != stockResid[i])
            result.residualsAgreeBitwise = false;
        size_t b = 0;
        for (int32_t nodeIndex : tree.bottomScratch) {
          const Node& node(tree.at(nodeIndex));
          if (forestWeights == nullptr) {
            if (node.sumWeights != stockSumWeights[b])
              result.countsAgreeBitwise = false;
          } else {
            double wRef = stockSumWeights[b];
            result.worstWeightRelativeError =
              std::max(result.worstWeightRelativeError,
                       std::fabs(node.sumWeights - wRef) /
                         std::max(std::fabs(wRef), 1.0));
          }
          double reference = stockSumResponse[b];
          double scale = std::max(std::fabs(reference), 1.0);
          result.worstRelativeError =
            std::max(result.worstRelativeError,
                     std::fabs(node.sumWeightedResponse - reference) / scale);
          ++b;
        }
      }
      return result;
    }
  }

  /// One flattened mean tree's leaf values, a linear leaf's intercepts among
  /// them, into other response units: r v + d / m (restateSavedDraws).
  static void convertLeafValueUnits(std::vector<FlatNode>& tree, double ratio,
                                    double perTree) {
    for (FlatNode& node : tree)
      if (flatKindOf(node) == FlatKind::leaf)
        node.value = node.value * ratio + perTree;
  }

  /// One saved tree's side channel into other response units: a linear
  /// leaf's slopes by the ratio; on a gp leaf each block's constant or
  /// kernel weights by it, the block being [0, constant] or [count, alpha,
  /// rows], and a channel that does not walk left untouched. offsets is
  /// scratch.
  void convertSavedParamUnits(std::size_t f, const std::vector<FlatNode>& tree,
                              std::vector<double>& params, double ratio,
                              std::vector<std::size_t>& offsets) const {
    if constexpr (L::hasVectorParams) {
      (void) f;
      (void) tree;
      (void) offsets;
      for (double& slope : params) slope *= ratio;
    } else if constexpr (L::hasFunctionParams) {
      if (!computeFunctionBlockOffsets(params.data(), params.size(),
                                       (tree.size() + 1) / 2,
                                       forests_[f].leaf.numCovariates(),
                                       offsets))
        return;
      for (std::size_t offset : offsets) {
        std::size_t count = static_cast<std::size_t>(params[offset]);
        std::size_t width = count == 0 ? 1 : count;
        for (std::size_t j = 1; j <= width; ++j) params[offset + j] *= ratio;
      }
    } else {
      (void) f;
      (void) tree;
      (void) params;
      (void) ratio;
      (void) offsets;
    }
  }

  /// What each variance tree's leaf factor is multiplied by when the response
  /// multiplier changes by \p ratio (old over new): the product over the
  /// forest's trees then moves by its square.
  double varianceFactorRatio(double ratio) const {
    return std::pow(ratio * ratio,
                    1.0 / static_cast<double>(varianceForest_->numTrees));
  }

  static void scaleVarianceLeaves(std::vector<FlatNode>& tree, double factor) {
    for (FlatNode& node : tree)
      if (flatKindOf(node) == FlatKind::leaf) node.value *= factor;
  }

  /// The factor between a forest's internal leaf scale and its response-unit
  /// prior scale: the per-tree leaf scale times sqrt(m) is the forest total's
  /// internal-unit sd at k = 1, and the transform's multiplier carries it into
  /// response units. Shared by the reader and the named sd's translation so
  /// the two are the same conversion, never two spellings of it.
  double priorScaleFactor(const Forest<L, ResidT>& forest) const {
    return response_->fitScale() *
           std::sqrt(static_cast<double>(forest.numTrees));
  }

  /// States a forest's named sd as k against the data's scale, the value
  /// forestCalibration reports as priorScale: a fixed k becomes that scale
  /// over the sd, and a drawn k's hyperprior takes that as its scale, so the
  /// named sd keeps its value and its prior in response units. A drawn k is
  /// state and is never written, so at a re-anchor it lags with the leaves
  /// until its next draw. Nothing where the prior is written with k. The
  /// quotient is formed from the reader's own product, so the reader's
  /// priorScale over the named sd is the k written here to the bit. MUST run
  /// after every change of the response transform and of the leaf scale.
  ///
  /// A sharer's named sd is the group's total: k is the single-forest chain's
  /// prior scale over it, the one number every sharer takes.
  void translateNamedSd(Forest<L, ResidT>& forest) {
    if (!std::isfinite(forest.namedSd)) return;
    if (isSharer(static_cast<std::size_t>(&forest - forests_.data()))) {
      double k = options_.nodeScale * response_->fitScale() / forest.namedSd;
      if (forest.updateK)
        forest.kHyperprior.scale = k;
      else
        forest.k = k;
      return;
    }
    double k = forest.leaf.scale * priorScaleFactor(forest) / forest.namedSd;
    if (forest.updateK)
      forest.kHyperprior.scale = k;
    else
      forest.k = k;
  }
  void translateNamedSds() {
    for (Forest<L, ResidT>& forest : forests_) translateNamedSd(forest);
  }

  /// Gives a sharer the group's leaf prior, the single-forest chain's from the
  /// options in place of the map's k of 1: its k, whether k is drawn and its
  /// chi prior, and a named sd, stated as the single-forest constructor states
  /// one, a drawn k starting at the statement. The leaf scale is set already
  /// (mapLeafScale).
  void installSharedLeafPrior(Forest<L, ResidT>& forest) {
    forest.updateK = options_.updateK;
    forest.kHyperprior = options_.kHyperprior;
    forest.k = options_.k;
    forest.namedSd = options_.namedSd;
    translateNamedSd(forest);
    if (forest.updateK && std::isfinite(forest.namedSd))
      forest.k = forest.kHyperprior.scale;
  }

  /// Writes the options' leaf prior on sharer \p forest after creation: a
  /// held k as stated, a drawn k left at \p kInForce, and a named sd stated
  /// against the prior scale.
  void writeSharedLeafPrior(Forest<L, ResidT>& forest, double kInForce) {
    forest.updateK = options_.updateK;
    forest.kHyperprior = options_.kHyperprior;
    forest.k = options_.updateK ? kInForce : options_.k;
    forest.namedSd = options_.namedSd;
    translateNamedSd(forest);
  }

  /// Whether a forest holding the whole of the options' leaf prior alone
  /// keeps the map's held entry rather than sharing the total by itself: a
  /// held k of the default and no named sd. The one test creation and every
  /// later placement read, so each places such a forest alike.
  bool leafPriorKeepsHeldEntry() const {
    return !options_.updateK && options_.k == SamplerOptions{}.k &&
           !std::isfinite(options_.namedSd);
  }

  /// What setForestCoefficientPrior does on forest f. refused: nothing it
  /// can do; inert: the statement alone, the entry being the one creation
  /// gives the statement already (a hold of a forest on the leaf prior);
  /// ownEntry: the entry resolved again with no share; leaveLeafPrior: the
  /// same for a forest holding the whole of the leaf prior, released;
  /// joinLeafPrior: a forest stating a df and no sd, held, placed on the
  /// leaf prior; statePart: the last left of a group, released, stating its
  /// part first.
  enum class CoefficientRoute {
    refused, inert, ownEntry, leaveLeafPrior, joinLeafPrior, statePart
  };
  CoefficientRoute coefficientRoute(std::size_t f, bool held, double df,
                                    bool statesSd) const {
    const MapForest& mapped = forestMap_[f];
    const bool plain = mapped.kind == ForestKind::none;
    const bool drawn = !held && !(plain && std::isnan(df));
    if (!drawn) {
      std::size_t width = combiner_->numForestAmplitudes(f);
      if ((mapped.kind == ForestKind::levels && width != 2) ||
          (mapped.kind == ForestKind::numeric && width != 1))
        return CoefficientRoute::refused;
    }
    if (statesSd || !plain || !std::isnan(mapped.statement.sd) ||
        !std::isnan(mapped.statement.sdMultiple))
      return CoefficientRoute::ownEntry;
    if (!std::isnan(mapped.statement.amplitudeDf)) {
      if (drawn) return CoefficientRoute::ownEntry;
      if (!sharers_.empty()) return CoefficientRoute::refused;
      for (std::size_t g = 0; g < forestMap_.size(); ++g)
        if (forestMap_[g].heldAtDefaultK) return CoefficientRoute::refused;
      return CoefficientRoute::joinLeafPrior;
    }
    if (!drawn) return CoefficientRoute::inert;
    const bool sharer = isSharer(f);
    const double size = leafPriorSize();
    if ((sharer && sharers_.size() > 1) || !(size > 0.0) ||
        !std::isfinite(size))
      return CoefficientRoute::refused;
    if (!sharer || mapped.entry.share == 1.0)
      return CoefficientRoute::leaveLeafPrior;
    return takesForestMapSd(f, std::sqrt(mapped.entry.share) * size *
                                 forestSdUnit_)
             ? CoefficientRoute::statePart
             : CoefficientRoute::refused;
  }

  /// Gives map forest f an entry of its own, resolved from its statement
  /// with no share, as creation resolves a forest outside every group: out of
  /// the group if it shared one, k pinned at 1, no named sd, off the held
  /// entry, its leaf scale from the map. A forest already outside keeps its
  /// k, which the map pins at 1 already.
  void takeOwnEntry(std::size_t f) {
    MapForest& mapped = forestMap_[f];
    Forest<L, ResidT>& forest = forests_[f];
    mapped.entry = forestMapEntry(mapped.statement, mapped.kind, forestSdUnit_,
                                  leafPriorSize(), mapped.basisScale);
    mapped.heldAtDefaultK = false;
    auto sharer = std::find(sharers_.begin(), sharers_.end(), f);
    if (sharer != sharers_.end()) {
      sharers_.erase(sharer);
      forest.updateK = false;
      forest.k = 1.0;
      forest.namedSd = std::numeric_limits<double>::quiet_NaN();
    }
    forest.leaf.scale = mapLeafScale(f);
  }

  /// Resolves forest \p f, the one forest of the chain that can share the
  /// total and stating no sd, as creation under the options' leaf prior does:
  /// the map's held entry at a held k of the default, or the total alone. A
  /// drawn k starts at \p kInForce, or, where \p sdWas is the sd the forest
  /// stated, at the k that is that spread.
  void resolveLoneSharer(std::size_t f, double kInForce, double sdWas) {
    MapForest& mapped = forestMap_[f];
    Forest<L, ResidT>& forest = forests_[f];
    const bool heldAtDefaultK = leafPriorKeepsHeldEntry();
    const double share =
      heldAtDefaultK ? std::numeric_limits<double>::quiet_NaN() : 1.0;
    mapped.entry = forestMapEntry(mapped.statement, mapped.kind, forestSdUnit_,
                                  leafPriorSize(), mapped.basisScale, share);
    mapped.heldAtDefaultK = heldAtDefaultK;
    sharers_.clear();
    forest.leaf.scale = mapLeafScale(f);
    if (heldAtDefaultK) {
      forest.updateK = false;
      forest.k = 1.0;
      forest.namedSd = std::numeric_limits<double>::quiet_NaN();
      return;
    }
    sharers_.push_back(f);
    if (std::isfinite(sdWas))
      kInForce = forest.leaf.scale * priorScaleFactor(forest) / sdWas;
    writeSharedLeafPrior(forest, kInForce);
  }

  /// The statistic k's draw reads at the end of a sweep, the leaves' sum of
  /// squares over their count, and the leaf scale it is read against.
  struct KStatistic {
    double sumSquares = 0.0;
    double numLeaves = 0.0;
    double leafScale = 1.0;
  };

  /// The statistic forest \p f's k draw reads, false where forest f draws no
  /// k of its own: a fixed k, a monotone forest's (its constrained draw
  /// gathers no statistic, sampleParametersAndSetFits), or a sharer other than
  /// the group's first. The first sharer reads the group's: every sharer's sum
  /// of squares standardized by its own leaf scale, so the draw stands on unit
  /// scale.
  bool kStatisticOf(std::size_t f, KStatistic& statistic) const {
    if constexpr (TreeDrawLeafModel<L>) {
      (void) f;
      (void) statistic;
      return false;
    } else {
      const Forest<L, ResidT>& forest = forests_[f];
      if (!forest.updateK) return false;
      if (sharers_.empty() || !isSharer(f)) {
        statistic = KStatistic{forest.kSumSquaredParams, forest.kNumLeaves,
                               forest.leaf.scale};
        return true;
      }
      if (f != sharers_.front()) return false;
      statistic = KStatistic{};
      for (std::size_t g : sharers_) {
        const Forest<L, ResidT>& sharer = forests_[g];
        statistic.sumSquares +=
          sharer.kSumSquaredParams / (sharer.leaf.scale * sharer.leaf.scale);
        statistic.numLeaves += sharer.kNumLeaves;
      }
      return true;
    }
  }

  /// Forest f's k draw at the end of a sweep, from the leaves the sweep just
  /// drew (ChiKHyperprior::update) and the statistic kStatisticOf reads: the
  /// sharers draw one k, at the first of them, and write it to every sharer.
  /// A draw left with no finite value under an infinite scale with leaves
  /// counted marks the chain's k as diverged for the run.
  void drawForestK(std::size_t f) {
    KStatistic statistic;
    if (!kStatisticOf(f, statistic)) return;
    Forest<L, ResidT>& forest = forests_[f];
    if (statistic.numLeaves > 0.0 &&
        forest.kHyperprior.hasNoFiniteDraw(statistic.sumSquares) &&
        !kDiverged_) {
      kDiverged_ = true;
      kDivergedDf_ = forest.kHyperprior.degreesOfFreedom;
    }
    double k = forest.kHyperprior.update(rng_, forest.k, statistic.sumSquares,
                                         statistic.numLeaves,
                                         statistic.leafScale);
    if (sharers_.empty() || !isSharer(f)) {
      forest.k = k;
      return;
    }
    for (std::size_t g : sharers_) forests_[g].k = k;
  }

  /// The first value a sweep's check finds not finite, and the forest it
  /// belongs to.
  struct NonFiniteValue {
    NonFiniteQuantity quantity = NonFiniteQuantity::none;
    std::size_t forest = 0;
  };

  /// Whether every one of \p count values, each times \p scale, is finite,
  /// in one pass with no early exit and no branch, which the compiler
  /// vectorizes: a NaN fails the comparison as an infinity does. A product is
  /// rounded once, so it is the value a write of \p scale times each value
  /// stores.
  static bool allFinite(const double* values, std::size_t count,
                        double scale = 1.0) {
    bool finite = true;
    for (std::size_t i = 0; i < count; ++i)
      finite &= std::fabs(scale * values[i]) <= DBL_MAX;
    return finite;
  }

  /// Writes \p scale times each of \p count values plus \p shift to \p out
  /// and returns whether every value written is finite, tested as written.
  static bool scaleAndShift(const double* values, std::size_t count,
                            double scale, double shift, double* out) {
    bool finite = true;
    for (std::size_t i = 0; i < count; ++i) {
      out[i] = scale * values[i] + shift;
      finite &= std::fabs(out[i]) <= DBL_MAX;
    }
    return finite;
  }

  /// Adds each of \p count values to \p out and returns whether every sum
  /// is finite, tested as written.
  static bool addInPlace(const double* values, std::size_t count,
                         double* out) {
    bool finite = true;
    for (std::size_t i = 0; i < count; ++i) {
      out[i] += values[i];
      finite &= std::fabs(out[i]) <= DBL_MAX;
    }
    return finite;
  }

  /// Forms the training fits a draw reports in reportedFits_, one channel per
  /// reported location, location-major: each channel of the combined fits
  /// under the response's scale and shift, as fitsWithoutOffset writes the
  /// one, plus any offset; and returns whether every value is finite, tested
  /// as the last pass writes it. checkSweep forms them every sweep no
  /// linear-leaf mark stops and passes the result to firstNonFinite;
  /// storeSample copies the values, so a draw stores exactly the values the
  /// check passed.
  bool formReportedFits() {
    const std::size_t n = data_.numObservations;
    const std::size_t numLocations = numReportedLocations();
    reportedFits_.resize(n * numLocations);
    const double* combined = combinedFits();
    const double scale = response_->fitScale();
    const double shift = response_->fitShift();
    // any offset is part of the fit, as in the test fits; its add stays a
    // SEPARATE pass over the whole vector, never fused into the scale/shift
    // loop: fusing would move the draws off their recorded bitwise class. A
    // softmax's probability channels would take no per-observation offset,
    // but multinomial creation carries none and the pointer stays null.
    const double* offset = response_->offset();
    bool finite = true;
    for (std::size_t loc = 0; loc < numLocations; ++loc) {
      double* out = reportedFits_.data() + loc * n;
      bool written = scaleAndShift(combined + loc * n, n, scale, shift, out);
      // under an offset the add's test alone answers for both passes: a value
      // the scale pass left infinite or NaN stays so whatever is added to it,
      // and an infinite offset makes the sum not finite
      finite &= offset != nullptr ? addInPlace(offset, n, out) : written;
    }
    return finite;
  }

  /// The first value the sweep just drew, or a draw would report, that is not
  /// finite, in the order none, fitted values, sigma, fitted variances, leaf
  /// values: each forest's totalFits, a coupling's amplitudes, the training
  /// fits as reported (\p reportedFitsFinite, formReportedFits' result), sigma
  /// as reported where the chain draws it, the variance surface as reported,
  /// and k's statistic wherever a k draw reads one (kStatisticOf). The totals
  /// are read beside the reported fits, which need not carry a bad total: a
  /// softmax gives a category whose total is -Inf a probability of 0.
  NonFiniteValue firstNonFinite(bool reportedFitsFinite) const {
    const std::size_t n = data_.numObservations;
    for (std::size_t f = 0; f < forests_.size(); ++f)
      if (!allFinite(forests_[f].totalFits.data(), n))
        return {NonFiniteQuantity::fittedValues, f};
    if (combiner_) {
      const double* amplitudes = combiner_->amplitudeValues();
      std::size_t first = 0;
      for (std::size_t f = 0; f < forests_.size(); ++f) {
        std::size_t width = combiner_->numForestAmplitudes(f);
        if (!allFinite(amplitudes + first, width))
          return {NonFiniteQuantity::fittedValues, f};
        first += width;
      }
    }
    if (!reportedFitsFinite) return {NonFiniteQuantity::fittedValues, 0};
    if (!sigmaIsFixed_ && !std::isfinite(sigma()))
      return {NonFiniteQuantity::sigma, 0};
    if (varianceForest_ && !allFinite(varianceForest_->combinedVariance.data(),
                                      n, varianceScale()))
      return {NonFiniteQuantity::fittedVariances, 0};
    for (std::size_t f = 0; f < forests_.size(); ++f) {
      KStatistic statistic;
      if (kStatisticOf(f, statistic) && !std::isfinite(statistic.sumSquares))
        return {NonFiniteQuantity::leafValues, f};
    }
    return {};
  }

  /// The first forest whose sweep drew a linear leaf set by rounding
  /// (LinearGaussianLeaf::isSetByRounding), as a NonFiniteValue naming
  /// linear leaves; none elsewhere. Such a leaf's values may still be
  /// finite, so it is looked for ahead of firstNonFinite, as their cause.
  NonFiniteValue firstInaccurateLinearLeaf() const {
    if constexpr (L::hasVectorParams)
      for (std::size_t f = 0; f < forests_.size(); ++f)
        if (forests_[f].leaf.drewInaccurateLeaf())
          return {NonFiniteQuantity::linearLeaves, f};
    return {};
  }

  /// The end-of-sweep check, after every value the sweep draws but k and the
  /// DART weights is settled and before either is drawn or anything is
  /// stored: throws NonFiniteSweep naming chain \p chainIndex's sweep
  /// \p sweep (its grow sweep where \p grow) where firstInaccurateLinearLeaf
  /// or firstNonFinite finds one, or where the test knob (sweepCheckHooks)
  /// names that sweep. Short of a linear-leaf stop, forms the sweep's
  /// reported training fits first, which storeSample copies. The chain is
  /// left as the sweep left it; the check writes only scratch.
  void checkSweep(std::size_t chainIndex, std::size_t sweep, bool grow) {
    NonFiniteValue found = firstInaccurateLinearLeaf();
    if (found.quantity == NonFiniteQuantity::none)
      found = firstNonFinite(formReportedFits());
    if (found.quantity == NonFiniteQuantity::none) {
      found.quantity = sweepCheckHooks().take(chainIndex, sweep, grow);
      if (found.quantity == NonFiniteQuantity::none) return;
    }
    std::vector<double> k(forests_.size());
    bool kIsDrawn = false;
    for (std::size_t f = 0; f < forests_.size(); ++f) {
      KStatistic statistic;
      k[f] = forests_[f].k;
      kIsDrawn = kIsDrawn || kStatisticOf(f, statistic);
    }
    throw NonFiniteSweep(chainIndex, sweep, grow, found.quantity, found.forest,
                         k, kIsDrawn);
  }

  /// Composes forest f's installed per-observation weight into the precisions
  /// the combiner just formed, returning a chain-owned scratch pointer; the
  /// combiner's own pointer passes through with no allocation, no copy and no
  /// arithmetic when forest f carries no weight, which is the whole cost of the
  /// channel on every configuration that installs none. Called the moment
  /// formForestResponse returns, before the tree loop reads the precisions -
  /// grow-from-root consumes them immediately, in setNodeAverages. The
  /// combiner's weights are never null, so neither is the composed vector.
  const double* composeForestWeights(std::size_t f, const double* weights) {
    if (forestWeights_.empty() || forestWeights_[f] == nullptr) return weights;
    std::size_t n = data_.numObservations;
    forestWeightScratch_.resize(n);
    const double* s = forestWeights_[f];
    for (std::size_t i = 0; i < n; ++i)
      forestWeightScratch_[i] = weights[i] * s[i];
    return forestWeightScratch_.data();
  }

  template <typename F> struct TestFitRange { size_t begin, end; F* fn; };
  template <typename F> static void runTestFitRange(void* data) {
    TestFitRange<F>* r = static_cast<TestFitRange<F>*>(data);
    for (size_t i = r->begin; i < r->end; ++i) (*r->fn)(i);
  }

  /// Apply fn to each test row. Routing draws no rng and each row writes its
  /// own output slot, so splitting the range across this chain's share of the
  /// thread budget yields byte-identical results at any thread count. Serial
  /// below the cutoff, where dispatch outweighs the routing it saves.
  template <typename F>
  void routeTestRows(size_t numTest, F fn) {
    size_t chains = options_.numChains > 0 ? options_.numChains : 1;
    size_t budget = options_.numThreads / chains;
    size_t cutoff = options_.testFitParallelCutoff;
    testFitPartition.numRows.store(numTest, std::memory_order_relaxed);
    testFitPartition.numWorkers.store(1, std::memory_order_relaxed);
    if (budget >= 2 && numTest >= cutoff) {
      if (testFitPool_ == nullptr ||
          misc_mt_getNumThreads(testFitPool_) != budget) {
        if (testFitPool_ != nullptr) misc_mt_destroy(testFitPool_);
        misc_mt_create(&testFitPool_, budget);
      }
      size_t numThreads, perThread, offByOne;
      misc_mt_getNumThreadsForJob(testFitPool_, numTest, cutoff / 2,
                                  &numThreads, &perThread, &offByOne);
      testFitPartition.numWorkers.store(numThreads,
                                        std::memory_order_relaxed);
      if (numThreads > 1) {
        std::vector<TestFitRange<F>> ranges(numThreads);
        std::vector<void*> ptrs(numThreads);
        for (size_t w = 0, start = 0; w < numThreads; ++w) {
          size_t count = perThread - (w < offByOne ? 0 : 1);
          ranges[w] = TestFitRange<F>{start, start + count, &fn};
          ptrs[w] = &ranges[w];
          start += count;
        }
        misc_mt_runTasks(testFitPool_, &runTestFitRange<F>, ptrs.data(),
                         numThreads);
        return;
      }
    }
    for (size_t i = 0; i < numTest; ++i) fn(i);
  }

  /// Recursive growth from the UNRESTRICTED prior: growth is Bernoulli in the
  /// depth-decayed prior probability, rules come from the prior, and empty
  /// children keep growing (availability is rule-based). The caller owns the
  /// no-empty-leaf conditioning and applies it by rejecting the whole draw.
  void growSubtreeFromPrior(Forest<L, ResidT>& forest, Tree& tree, int32_t nodeIndex,
                            const double* y, const double* weights) {
    growSubtreeFromPrior(forest.treePrior, tree, nodeIndex, y, weights);
  }

  /// The recursion itself, over a bare tree prior: the mean forests reach it
  /// through the overload above and the variance forest - which owns a
  /// CGMTreePrior but no Forest<L, ResidT> - directly. Draw for draw the same
  /// call sequence either way, so the mean path is unmoved.
  void growSubtreeFromPrior(const CGMTreePrior& treePrior, Tree& tree,
                            int32_t nodeIndex, const double* y,
                            const double* weights) {
    double growthProbability =
      treePrior.growthProbability(tree, data_, nodeIndex);
    if (growthProbability <= 0.0 ||
        ext_rng_simulateBernoulli(rng_, growthProbability) == 0)
      return;

    Rule rule = treePrior.drawRuleAndVariable(tree, data_, rng_, nodeIndex);
    tree.birth(data_, nodeIndex, rule, y, weights);
    int32_t leftChild = tree.at(nodeIndex).leftChild;
    growSubtreeFromPrior(treePrior, tree, leftChild, y, weights);
    growSubtreeFromPrior(treePrior, tree, leftChild + 1, y, weights);
  }

  /// Constant-leaf fit storage sizing: node-indexed mu tables (one zero-value
  /// root per tree) and the tree-major obs-to-leaf map (all-root is all zeros).
  /// Vector and function leaves size the dense slab instead.
  void initForestFitStorage(Forest<L, ResidT>& forest, size_t n) {
    if constexpr (leafIsConstant) {
      forest.muByTree.assign(forest.numTrees, std::vector<double>(1, 0.0));
      forest.leafOf.assign(n * forest.numTrees, 0);
      forest.leafOfStale.assign(forest.numTrees, 0);
    } else {
      forest.treeFits.assign(n * forest.numTrees, 0.0);
    }
  }

  /// Rewrite tree t's obs-to-leaf entries for the members of nodeIndex's
  /// subtree (constant leaf): every member of a bottom node points at that
  /// node. Entries outside the subtree's segment are untouched, so an accepted
  /// move's patch costs its repartitioned members, not n.
  void updateLeafOfBelow(Forest<L, ResidT>& forest, size_t t, int32_t nodeIndex) {
    Tree& tree(forest.trees[t]);
    std::uint32_t* leaf = forest.leafOf.data() + t * data_.numObservations;
    tree.bottomScratch.clear();
    tree.fillBottom(nodeIndex, tree.bottomScratch);
    for (int32_t i : tree.bottomScratch) {
      const Node& node(tree.at(i));
      for (size_t m = node.begin; m < node.end; ++m)
        leaf[tree.indices[m]] = static_cast<std::uint32_t>(i);
    }
  }

  /// Full obs-to-leaf rebuild for a wholesale partition change; clears the
  /// tree's staleness mark.
  void rebuildLeafOf(Forest<L, ResidT>& forest, size_t t) {
    updateLeafOfBelow(forest, t, 0);
    forest.leafOfStale[t] = 0;
  }

  /// rebuildLeafOf + addTreeFitsToTotal in one walk over the new bottoms
  /// (each observation receives one map write and one add either way, so the
  /// fusion is value-identical); the data-mutation transaction runs this per
  /// tree, where the separate passes measurably cost.
  void installLeafOfAndAddToTotal(Forest<L, ResidT>& forest, size_t t) {
    Tree& tree(forest.trees[t]);
    const std::vector<double>& mu(forest.muByTree[t]);
    std::uint32_t* leaf = forest.leafOf.data() + t * data_.numObservations;
    double* total = forest.totalFits.data();
    tree.bottomScratch.clear();
    tree.fillBottom(0, tree.bottomScratch);
    for (int32_t i : tree.bottomScratch) {
      const Node& node(tree.at(i));
      double value = mu[static_cast<size_t>(i)];
      for (size_t m = node.begin; m < node.end; ++m) {
        size_t obs = tree.indices[m];
        leaf[obs] = static_cast<std::uint32_t>(i);
        total[obs] += value;
      }
    }
    forest.leafOfStale[t] = 0;
  }

  /// Build the nullable variance forest (heteroscedastic): calibrate its scale
  /// leaf from THIS chain's homoscedastic sigma prior on the working scale
  /// (df = sigmaDf, scale = initialSigma^2 * rawScale, the GaussianResponse
  /// derivation), seed s^2(x) at the initial variance, then fix the global
  /// sigma at 1 - the variance forest carries the residual variance from here.
  /// At numVarianceTrees == 1 the calibration reproduces the sigma prior exactly.
  ///
  /// The triple is RETAINED (calibrateVarianceLeaf), which is what lets a later
  /// re-anchoring of the response transform restate the calibration on the new
  /// working scale.
  void buildVarianceForest(const SamplerOptions& options, double sigmaEstimate,
                           double sigmaDf, double sigmaRawScale) {
    std::size_t n = data_.numObservations;
    double initialVariance = sigma_ * sigma_;  // sigma_ still holds initialSigma
    varianceSigmaEstimate_ = sigmaEstimate;
    varianceSigmaDf_ = sigmaDf;
    varianceSigmaRawScale_ = sigmaRawScale;
    varianceForest_ = std::make_unique<VarianceForest>();
    VarianceForest& vf = *varianceForest_;
    vf.birthOrDeathProbability = options.birthOrDeathProbability;
    vf.swapProbability = options.swapProbability;
    vf.changeProbability = options.changeProbability;
    vf.perturbProbability = options.perturbProbability;
    vf.perturbWidth = options.perturbWidth;
    vf.ruleGibbsProbability = options.ruleGibbsProbability;
    vf.birthProbability = options.birthProbability;
    vf.treePrior.base = options.varianceBase;
    vf.treePrior.power = options.variancePower;
    vf.initialize(options.numVarianceTrees, n, initialVariance);
    calibrateVarianceLeaf();
    // restrict the variance trees to the `variance = ~ subset` columns; empty
    // leaves every column available, byte-for-byte the unrestricted path
    if (options.varianceForestColumns != nullptr &&
        options.numVarianceForestColumns > 0) {
      vf.columnMask.assign(data_.numPredictors, 0);
      for (std::size_t c = 0; c < options.numVarianceForestColumns; ++c)
        vf.columnMask[options.varianceForestColumns[c]] = 1;
      for (std::size_t t = 0; t < vf.numTrees; ++t)
        vf.trees[t].setColumnMask(vf.columnMask.data());
    }
    sigmaIsFixed_ = true;
    sigma_ = 1.0;
    meanWeights_.assign(n, 0.0);
    installVarianceSurface();
  }

  /// The working scale a re-anchoring mutation compares against, read only
  /// where a variance forest can exist; every other instantiation takes the
  /// compile-time 0 and pays no call, which is what keeps those builds
  /// byte-identical to one with no heteroscedastic path at all.
  double varianceScaleAnchor() const {
    if constexpr (leafSupportsVarianceForest)
      return response_->sigmaScale();
    else
      return 0.0;
  }

  /// The one scale-leaf calibration expression: the retained residual prior
  /// converted to the transform IN FORCE (workingSigma = sigmaEstimate /
  /// sigmaScale(), prior scale workingSigma^2 * rawScale) and split over the
  /// forest's trees. Creation, setModel and a re-anchoring response or offset
  /// swap all run it, so no two of them can state a different prior and a swap
  /// lands on exactly the calibration creation on the new response would have
  /// produced. A state install does not run it: the transform moves only
  /// through moveScale, which does. Requires
  /// the forest, with its tree count set, and, with two or more trees, a
  /// residual df of 2 or above: below it the split is NaN.
  void calibrateVarianceLeaf() {
    double workingSigma = varianceSigmaEstimate_ / response_->sigmaScale();
    varianceForest_->leaf = ConstantVarianceLeaf::calibrated(
      varianceSigmaDf_, workingSigma * workingSigma * varianceSigmaRawScale_,
      varianceForest_->numTrees);
    assert(std::isfinite(varianceForest_->leaf.degreesOfFreedom));
    varianceForest_->leaf.weightsCount =
      options_.weightsReading == WeightsReading::frequency;
  }

  /// Re-anchor the variance forest after the response model moved the working
  /// scale (setResponse and setOffset at updateScale = true, and setData,
  /// which re-anchors unconditionally): the residual prior and the drawn
  /// surface are ORIGINAL-scale quantities, so both are restated in the new
  /// working units, exactly as the response re-anchors sigma and its own sigma
  /// prior in the same call.
  ///
  /// The prior is re-derived rather than scaled (calibrateVarianceLeaf). The
  /// surface can only be scaled: s^2(x) holds its original-scale value when the
  /// working product takes f = (previousScale / scale)^2 and each tree's factor
  /// h_j takes f^(1/m'), which is the same split the calibration makes of the
  /// prior scale. sigma is re-pinned at the working-scale 1 the forest fixed it
  /// at, since the response wrote a rescaled sigma through the same call.
  ///
  /// carryTestSurface must be false for a caller that has already REPLACED the
  /// test surface - applyNewData, through resizeTestStorage - and true for one
  /// whose maintained test rows still hold the old units; scaling a surface
  /// just reset to the identity would install the ratio as a fictional s^2.
  ///
  /// A transform that did not move (updateScale = false pins it) leaves every
  /// value untouched, so the supported pinned swap stays byte-identical.
  void reanchorVarianceForest(double previousSigmaScale,
                              bool carryTestSurface = true) {
    sigma_ = 1.0;  // the forest owns the residual scale; see buildVarianceForest
    double scale = response_->sigmaScale();
    if (scale == previousSigmaScale) return;
    VarianceForest& vf = *varianceForest_;
    double ratio = previousSigmaScale / scale;
    double f = ratio * ratio;
    double g = std::pow(f, 1.0 / static_cast<double>(vf.numTrees));
    for (double& h : vf.factorByTree) h *= g;
    for (double& s : vf.combinedVariance) s *= f;
    // the maintained test surface is the same quantity over the test rows; a
    // recorded sweep rebuilds it from the factors, a reader before one sees it
    if (carryTestSurface)
      for (double& s : vf.combinedVarianceTest) s *= f;
    calibrateVarianceLeaf();
  }

  /// Hand the response model the combined-variance vector it reads the
  /// residual scale from (aft's censored redraw and both log-likelihoods),
  /// pinned to the TRAIN surface. Called from the two - and only two - places
  /// that allocate that storage, so the borrowed pointer cannot outlive its
  /// buffer: initialize() here at creation, and resizeVarianceStorage under a
  /// whole-data replacement. combinedVarianceTest is deliberately not
  /// installed: resizeTestStorage reallocates it, and no latent draw or
  /// training density reads a test row.
  void installVarianceSurface() {
    response_->setVarianceSurface(varianceForest_->combinedVariance.data());
  }

  /// Divide the user precisions by the current variance surface for the mean
  /// forest's next sweep: meanWeights_[i] = user_w_i / s^2(x_i) (unit weight
  /// where the user supplied none). One of the two heteroscedastic n-scratch
  /// vectors (the other is the variance forest's per-tree divisor s^2_{-j}).
  void formMeanWeights() {
    const VarianceForest& vf = *varianceForest_;
    std::size_t n = data_.numObservations;
    const double* userWeights = response_->workingWeights();
    for (std::size_t i = 0; i < n; ++i)
      meanWeights_[i] =
        (userWeights == nullptr ? 1.0 : userWeights[i]) / vf.combinedVariance[i];
  }

  /// One variance-forest sweep: backfit each variance tree against the mean
  /// residual scaled by the OTHER trees' product s^2_{-j} (the multiplicative
  /// roll), score/move it with the existing conjugate machinery over the scale
  /// leaf, redraw its leaf factors, and fold them into s^2(x). The scale leaf's
  /// suffstat carries the user case weights (sum_i w_i e_i^2 / s^2_{-j}).
  void sweepVarianceForest(const double* y, const double* meanFits) {
    VarianceForest& vf = *varianceForest_;
    std::size_t n = data_.numObservations;
    const double* userWeights = response_->workingWeights();
    for (std::size_t i = 0; i < n; ++i) vf.meanResidual[i] = y[i] - meanFits[i];

    // an all-zero mixture freezes the variance trees; their leaf factors
    // keep being drawn
    const bool structureFrozen = structureIsFrozen(
      vf.birthOrDeathProbability, vf.swapProbability, vf.changeProbability,
      vf.perturbProbability, vf.ruleGibbsProbability);

    for (std::size_t j = 0; j < vf.numTrees; ++j) {
      vf.formTreeResidual(j, vf.meanResidual.data());
      MoveContext ctx{data_,
                      vf.treePrior,
                      vf.birthOrDeathProbability,
                      vf.swapProbability,
                      vf.perturbProbability,
                      vf.ruleGibbsProbability,
                      vf.birthProbability,
                      userWeights,
                      1.0,  // k: unread by the scale leaf's marginal
                      vf.scratch};
      ctx.perturbWidth = vf.perturbWidth;
      bool stepTaken = false;
      StepType stepType = StepType::change;
      int32_t changedNode = invalidNode;
      if (!structureFrozen) {
        // the variance forest takes forest index -1 in the census
        BARTCORE_CENSUS_LOCATION(census::state().sweep, -1,
                                 static_cast<int>(j));
        metropolisJumpForTree(ctx, vf.leaf, rng_, vf.trees[j],
                              vf.treeResidual.data(), 1.0, &stepTaken,
                              &stepType, &changedNode);
        // move-census scaffolding: the settled shape, nothing else
        BARTCORE_CENSUS_TREE(vf.trees[j]);
        if (data_.hasPooledCategorical)
          vf.trees[j].compactMaskPoolIfNeeded(data_);
      }

      std::vector<int32_t>& bottoms(vf.trees[j].bottomScratch);
      bottoms.clear();
      vf.trees[j].fillBottom(0, bottoms);
      for (int32_t b : bottoms) {
        double h = vf.leaf.drawFromPosteriorForNode(
          rng_, vf.trees[j], vf.treeResidual.data(), userWeights, 1.0, 1.0, b);
        vf.applyLeafFactor(j, b, h);
      }
    }
    // recompute s^2(x) as the fresh product (drift reset, so it equals the
    // reporting/predict recompute exactly); the running per-tree update above
    // stays correct within the sweep, this only retires its accumulated rounding
    for (std::size_t i = 0; i < n; ++i) {
      double product = 1.0;
      for (std::size_t j = 0; j < vf.numTrees; ++j)
        product *= vf.factorByTree[j * n + i];
      vf.combinedVariance[i] = product;
    }
  }

  /// Node-indexed (arena id) leaf factors for variance tree j, recovered from
  /// the per-observation slab (every member of a leaf carries its value): the
  /// scale analog of recoverParametersFromFits, for flattening and predict.
  ///
  /// A bottom with no members carries no drawn factor and reads the
  /// multiplicative identity 1.0 - that tree abstains where it has no training
  /// support - so an unsupported test row reads the product over the trees that
  /// DO have support instead of zero, and a flattened state stays inside its
  /// own strict-positivity check. The empty-leaf veto keeps a live tree's
  /// bottoms occupied, and every public route that can install a variance
  /// state - setState and a warm start through installForests - merges an
  /// unoccupied bottom into its parent, so the fallback is unreachable from
  /// any public route; it remains a defensive floor for a recover call over a
  /// tree admitted some other way. refreshVarianceForest asserts the live invariant
  /// at its recover step.
  /// Internal slots are never read - flatten and the merges take bottoms only.
  void recoverVarianceLeafValues(const VarianceForest& vf, std::size_t j,
                                 std::vector<double>& out) const {
    const Tree& tree = vf.trees[j];
    const double* factor = vf.factorByTree.data() + j * data_.numObservations;
    out.assign(tree.nodes.size(), 1.0);
    recoverVarianceLeafValuesBelow(tree, 0, factor, out);
  }

  /// The recursion, over the LIVE tree rather than the node arena: a released
  /// pair stays in `nodes` on the free list, reads as a bottom, and keeps the
  /// index range it held when it was live - which a setData that SHRINKS n
  /// puts past the end of the resized index buffer. Walking from the root is
  /// also what the mean side's functionLeafValues does.
  void recoverVarianceLeafValuesBelow(const Tree& tree, std::int32_t nodeIndex,
                                      const double* factor,
                                      std::vector<double>& out) const {
    const Node& node = tree.at(nodeIndex);
    if (node.isBottom()) {
      if (node.numObservations() > 0)
        out[static_cast<std::size_t>(nodeIndex)] =
          factor[tree.indices[node.begin]];
      return;
    }
    recoverVarianceLeafValuesBelow(tree, node.leftChild, factor, out);
    recoverVarianceLeafValuesBelow(tree, node.leftChild + 1, factor, out);
  }

  /// Flatten every variance tree into saved slot `slot` for this kept sample,
  /// so predict can replay the posterior variance surface on new data.
  void storeVarianceSavedTrees(std::size_t sampleNum) {
    VarianceForest& vf = *varianceForest_;
    std::size_t slot =
      (vf.savedSlotBase + sampleNum) % vf.savedTreeCapacity;
    std::vector<double> leafValues;
    for (std::size_t j = 0; j < vf.numTrees; ++j) {
      recoverVarianceLeafValues(vf, j, leafValues);
      vf.trees[j].flatten(data_, leafValues.data(),
                          vf.savedTrees[slot * vf.numTrees + j], nullptr, 1,
                          nullptr,
                          data_.hasPooledCategorical
                            ? &vf.savedTreeMasks[slot * vf.numTrees + j]
                            : nullptr);
    }
  }

  /// Route the test rows through every variance tree and multiply their leaf
  /// factors into s^2(x_test), the test analog of the maintained combined
  /// variance; called only when a recorded sweep needs the test channel.
  void refreshVarianceTestFits() {
    VarianceForest& vf = *varianceForest_;
    std::size_t nTest = data_.numTestObservations;
    for (std::size_t i = 0; i < nTest; ++i) vf.combinedVarianceTest[i] = 1.0;
    std::vector<double> leafValues;
    for (std::size_t j = 0; j < vf.numTrees; ++j) {
      recoverVarianceLeafValues(vf, j, leafValues);
      const Tree& tree = vf.trees[j];
      routeTestRows(nTest, [&](std::size_t i) {
        int32_t leaf = tree.findBottomNodeForRow(data_, i);
        vf.combinedVarianceTest[i] *=
          leafValues[static_cast<std::size_t>(leaf)];
      });
    }
  }

  /// Rebuild the variance forest from a flat state's variance trees: rebuild
  /// each tree, scatter its positive leaf factors to the per-observation slab
  /// through the restored partition, then recompute s^2(x) as the product. A
  /// bottom no row of the current data reaches is merged into its parent with
  /// the geometric mean, as refreshVarianceForest merges it, and so are a
  /// split outside its interval and the first split on each path that the
  /// forest's column mask forbids; any other tree is installed exactly.
  /// altered is rebuildLiveForest's, and so is what an exception or a false
  /// part way leaves, the tree being installed a single factor of 1.
  bool rebuildVarianceForest(
      const std::vector<std::vector<FlatNode>>& trees,
      const std::vector<std::vector<std::uint64_t>>& masks,
      bool* altered = nullptr) {
    bool installed = false;
    try {
      installed = installVarianceTrees(trees, masks, altered);
    } catch (...) {
      settleAfterAllocationFailure();
      throw;
    }
    if (!installed && varianceTreeInFlight_ != noTreeInFlight)
      settleAfterAllocationFailure();
    return installed;
  }

  /// rebuildVarianceForest's installs, tree by tree.
  bool installVarianceTrees(
      const std::vector<std::vector<FlatNode>>& trees,
      const std::vector<std::vector<std::uint64_t>>& masks, bool* altered) {
    VarianceForest& vf = *varianceForest_;
    std::size_t n = data_.numObservations;
    if (trees.size() != vf.numTrees) return false;
    std::vector<double> leafValues;
    for (std::size_t i = 0; i < n; ++i) vf.combinedVariance[i] = 1.0;
    for (std::size_t j = 0; j < vf.numTrees; ++j) {
      Tree& tree = vf.trees[j];
      varianceTreeInFlight_ = j;
      tree.initialize(vf.indexBuffer.data() + j * n, n);
      const std::uint64_t* maskWords =
        masks.empty() ? nullptr : masks[j].data();
      std::size_t numMaskWords = masks.empty() ? 0 : masks[j].size();
      bool needsMerge = false;
      if (!tree.stageFromFlat(data_, trees[j].data(), trees[j].size(),
                              leafValues, 1, nullptr, maskWords, numMaskWords,
                              needsMerge, altered))
        return false;
      if (needsMerge) {
        tree.collapseEmptyNodes<GeometricMerge>(
          data_, response_->workingWeights(), leafValues);
        if (altered != nullptr) *altered = true;
      }
      // containment backstop, the variance analog of rebuildLiveForest's:
      // the live tree carries this forest's column mask and the collapse took
      // out every split it forbids, so none reaches the sweep by any
      // live-install path. Trivially passes for an unrestricted variance
      // forest.
      if (!tree.columnMaskSubtreeIsValid(0)) return false;
      double* factor = vf.factorByTree.data() + j * n;
      tree.bottomScratch.clear();
      tree.fillBottom(0, tree.bottomScratch);
      for (int32_t b : tree.bottomScratch) {
        double h = leafValues[static_cast<std::size_t>(b)];
        const Node& node = tree.at(b);
        for (std::size_t m = node.begin; m < node.end; ++m) {
          std::size_t i = tree.indices[m];
          factor[i] = h;
          vf.combinedVariance[i] *= h;
        }
      }
      varianceTreeInFlight_ = noTreeInFlight;
    }
    return true;
  }

  /// Re-length the seven n-sized allocations a variance forest pins at the
  /// creation count - meanWeights_ and the forest's indexBuffer, factorByTree,
  /// combinedVariance, meanResidual, divisor, treeResidual - for a replacement
  /// data set. Every one is scratch or re-derived: refreshVarianceForest,
  /// which the caller must run next, scatters factorByTree through the new
  /// partition and rebuilds combinedVariance from it, and each sweep fills the
  /// other four before reading them. combinedVarianceTest belongs to
  /// resizeTestStorage.
  void resizeVarianceStorage(std::size_t n) {
    VarianceForest& vf = *varianceForest_;
    vf.indexBuffer.assign(n * vf.numTrees, 0);
    vf.factorByTree.assign(n * vf.numTrees, 1.0);
    vf.combinedVariance.assign(n, 1.0);
    vf.meanResidual.assign(n, 0.0);
    vf.divisor.assign(n, 1.0);
    vf.treeResidual.assign(n, 0.0);
    meanWeights_.assign(n, 0.0);
    installVarianceSurface();  // combinedVariance just moved
  }

  /// Re-anchor the variance forest to the store after a mutation moved the
  /// predictors, the cut grid, or the observation count: the scale analog of
  /// the forests_ body of forceRefreshTrees and applyNewData, which loop
  /// forests_ and so never reach it. oldCutPoints remaps split indices onto a
  /// rebuilt grid (null when the grid is installed rather than rebuilt, as
  /// setCutPoints and a forced predictor swap leave it).
  ///
  /// The order is load-bearing. Recovery reads the per-observation slab through
  /// each leaf's CURRENT members, so it must precede every partition change;
  /// recovering afterwards reads the new partition's members out of the old
  /// leaves' slots. Everything downstream then works on node-indexed factors,
  /// exactly as the mean forest's parameters do.
  ///
  /// recoveredFactors supplies those node-indexed factors from an EARLIER
  /// recovery, which is what a whole-data replacement needs: the slab's stride
  /// is the old observation count and the store no longer reports it. Null
  /// recovers here instead. numObservationsChanged says the caller has already
  /// resized the storage (resizeVarianceStorage), so the trees must be
  /// re-pointed at the moved index buffer; the paths that install a grid over
  /// unchanged data leave it false.
  ///
  /// placement is the rule the splits of oldCutPoints' columns move by and
  /// liveRows how a merge at that move weighs leaves
  /// (Tree::mapOldCutPointsOntoNew).
  void refreshVarianceForest(
      const std::vector<std::vector<double>>* oldCutPoints,
      const TreeParameters* recoveredFactors = nullptr,
      bool numObservationsChanged = false,
      SplitPlacement placement = SplitPlacement::byValue,
      const Tree::LiveRows* liveRows = nullptr) {
    VarianceForest& vf = *varianceForest_;
    std::size_t n = data_.numObservations;
    std::vector<double> leafValues;
    for (std::size_t j = 0; j < vf.numTrees; ++j) {
      Tree& tree = vf.trees[j];
      markVarianceRebuildAt(j);
      // the empty-leaf veto admits no unoccupied bottom into live state, so
      // every factor recovered HERE is a drawn (positive) scale. A
      // caller supplying recoveredFactors read them itself and owns that
      // invariant, as setData does from its own live partition.
      assert(recoveredFactors != nullptr || tree.bottomNodesAreOccupied());
      if (recoveredFactors != nullptr)
        leafValues = (*recoveredFactors)[j];
      else
        recoverVarianceLeafValues(vf, j, leafValues);
      if (oldCutPoints != nullptr)
        tree.mapOldCutPointsOntoNew<GeometricMerge>(data_, *oldCutPoints,
                                                    leafValues, 1, placement,
                                                    liveRows);
      if (numObservationsChanged)
        tree.resetObservations(vf.indexBuffer.data() + j * n, n);
      tree.repartitionSubtree(data_, 0);
      tree.collapseEmptyNodes<GeometricMerge>(
        data_, response_->workingWeights(), leafValues);
      // scatter the surviving factors back through the new partition
      double* factor = vf.factorByTree.data() + j * n;
      tree.bottomScratch.clear();
      tree.fillBottom(0, tree.bottomScratch);
      for (int32_t b : tree.bottomScratch) {
        double h = leafValues[static_cast<std::size_t>(b)];
        const Node& node = tree.at(b);
        for (std::size_t m = node.begin; m < node.end; ++m)
          factor[tree.indices[m]] = h;
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      double product = 1.0;
      for (std::size_t j = 0; j < vf.numTrees; ++j)
        product *= vf.factorByTree[j * n + i];
      vf.combinedVariance[i] = product;
    }
  }

  /// treeY <- the residual tree t owns, admitting tree t's old fits and (t > 0)
  /// retiring tree t-1's new fits in observation order. The constant leaf
  /// gathers each tree's fit through mu[leafOf]; the dense slab reads it direct.
  ///
  /// The constant-leaf gathers are unrolled by 4 (n % 4 prologue first) for
  /// ResidT = double and MUST STAY THAT WAY: at -O2 the rolled loop compiles
  /// scalar on every ISA - no compiler emits a hardware gather at any flag
  /// level - and the unroll is what lets gcc assemble a 128-bit (256-bit under
  /// -mavx) software gather plus a packed add, and lets clang pair the index
  /// loads. On x86 the t > 0 body vectorizes only its add; its subtractions
  /// stay scalar. Unrolling reorders iterations, not the operations within an
  /// iteration, so every element is bit-for-bit what the rolled form writes.
  /// ResidT = float deliberately keeps the rolled loop: clang already
  /// vectorizes it with NEON lane-insert gathers, and the unroll would only
  /// bolt a scalar prologue onto that.
  ///
  /// leaf and leafPrev are two rows of one allocation; __restrict is sound on
  /// them because both are read-only through the block, not because the rows
  /// are disjoint.
  void rollTreeResidual(Forest<L, ResidT>& forest, size_t t, const double* forestY) {
    size_t n = data_.numObservations;
    // the delta/total is formed in double from double inputs (mu, y, total);
    // the fp32 rounding, when ResidT = float, happens ONLY on the store here -
    // static_cast<double> is the identity default path (byte-identical)
    ResidT* __restrict resid = forest.treeY.data();
    if constexpr (leafIsConstant) {
      const double* __restrict mu = forest.muByTree[t].data();
      const std::uint32_t* __restrict leaf = forest.leafOf.data() + t * n;
#ifndef NDEBUG
      // mu and leafOf are two halves of one cached-fits evaluator; resizing
      // one without the other reads past mu's .size() but inside its capacity,
      // which returns stale values instead of faulting and which the local
      // ASAN build cannot see (detect_container_overflow is off). Mirrors the
      // fused pass's map assert. R's build defines NDEBUG, so this is live
      // only in tests/cpp.
      for (size_t j = 0; j < n; ++j)
        assert(leaf[j] < forest.muByTree[t].size());
#endif
      if (t == 0) {
        const double* __restrict y_ = forestY;
        const double* __restrict total = forest.totalFits.data();
        if constexpr (std::is_same_v<ResidT, double>) {
          size_t i = 0, nMod4 = n % 4;
          for ( ; i < nMod4; ++i)
            resid[i] = static_cast<ResidT>(y_[i] - total[i] + mu[leaf[i]]);
          for ( ; i < n; i += 4) {
            resid[i] = static_cast<ResidT>(y_[i] - total[i] + mu[leaf[i]]);
            resid[i + 1] =
              static_cast<ResidT>(y_[i + 1] - total[i + 1] + mu[leaf[i + 1]]);
            resid[i + 2] =
              static_cast<ResidT>(y_[i + 2] - total[i + 2] + mu[leaf[i + 2]]);
            resid[i + 3] =
              static_cast<ResidT>(y_[i + 3] - total[i + 3] + mu[leaf[i + 3]]);
          }
        } else {
          for (size_t i = 0; i < n; ++i)
            resid[i] = static_cast<ResidT>(y_[i] - total[i] + mu[leaf[i]]);
        }
      } else {
        const double* __restrict muPrev = forest.muByTree[t - 1].data();
        const std::uint32_t* __restrict leafPrev =
          forest.leafOf.data() + (t - 1) * n;
#ifndef NDEBUG
        for (size_t j = 0; j < n; ++j)
          assert(leafPrev[j] < forest.muByTree[t - 1].size());
#endif
        if constexpr (std::is_same_v<ResidT, double>) {
          size_t i = 0, nMod4 = n % 4;
          for ( ; i < nMod4; ++i)
            resid[i] = static_cast<ResidT>(static_cast<double>(resid[i]) +
                                           (mu[leaf[i]] - muPrev[leafPrev[i]]));
          for ( ; i < n; i += 4) {
            resid[i] = static_cast<ResidT>(static_cast<double>(resid[i]) +
                                           (mu[leaf[i]] - muPrev[leafPrev[i]]));
            resid[i + 1] =
              static_cast<ResidT>(static_cast<double>(resid[i + 1]) +
                                  (mu[leaf[i + 1]] - muPrev[leafPrev[i + 1]]));
            resid[i + 2] =
              static_cast<ResidT>(static_cast<double>(resid[i + 2]) +
                                  (mu[leaf[i + 2]] - muPrev[leafPrev[i + 2]]));
            resid[i + 3] =
              static_cast<ResidT>(static_cast<double>(resid[i + 3]) +
                                  (mu[leaf[i + 3]] - muPrev[leafPrev[i + 3]]));
          }
        } else {
          for (size_t i = 0; i < n; ++i)
            resid[i] = static_cast<ResidT>(static_cast<double>(resid[i]) +
                                           (mu[leaf[i]] - muPrev[leafPrev[i]]));
        }
      }
    } else {
      const double* __restrict treeFits = forest.treeFits.data() + t * n;
      if (t == 0) {
        const double* __restrict y_ = forestY;
        const double* __restrict total = forest.totalFits.data();
        for (size_t i = 0; i < n; ++i)
          resid[i] = static_cast<ResidT>(y_[i] - total[i] + treeFits[i]);
      } else {
        const double* __restrict prevFits = treeFits - n;
        for (size_t i = 0; i < n; ++i)
          resid[i] = static_cast<ResidT>(static_cast<double>(resid[i]) +
                                         (treeFits[i] - prevFits[i]));
      }
    }
  }

  /// The observation-order body of the fused pass, templated on whether a
  /// weight vector is in play so the unweighted arithmetic below is literally
  /// the same expressions it always was and the weighted branch costs it no
  /// runtime test. `acc` holds the sum w r banks (bank-major, `numNodes`
  /// slots each) and, when Weighted, `acc + numNodes * fusedSuffstatBanks`
  /// holds the sum w banks at the SAME positional assignment, so both
  /// statistics of a node associate identically.
  ///
  /// The product w[i] * r is named before it is added. An unnamed product
  /// inside the accumulate would let a contracting compiler fuse it into an
  /// FMA, which rounds once instead of twice and would make the statistic
  /// depend on the ISA and the flag level - the one thing the exactness
  /// contract forbids.
  template <bool Weighted>
  void fusedRollPass(Forest<L, ResidT>& forest, size_t t, const double* forestY,
                     const double* forestWeights, double* __restrict acc,
                     size_t numNodes) {
    if constexpr (leafIsConstant && std::is_same_v<ResidT, double>) {
      size_t n = data_.numObservations;
      double* __restrict resid = forest.treeY.data();
      const double* __restrict mu = forest.muByTree[t].data();
      const std::uint32_t* __restrict leaf = forest.leafOf.data() + t * n;
      const double* __restrict w = forestWeights;
      // The stock node-average gather walked this tree's whole indices[]
      // permutation, which the move phase then partitions; the fused pass
      // does not, so the move phase pays cache misses the suffstat used to
      // absorb. Warm it here instead. index_t is 32 bits, so 16 elements are
      // one 64-byte line and the hint below is issued once per line as the
      // pass sweeps: a WARM-UP in step with the pass, not a lookahead running
      // in front of it - by the time the move phase reads, the whole array
      // has been touched. Hints move no value and are outside the exactness
      // contract.
      const index_t* __restrict warm = forest.trees[t].indices;
      double* __restrict accW = acc + numNodes * fusedSuffstatBanks;
      size_t i = 0, nMod4 = n % 4;

      // one element's scatter: bank is its positional bank, fixed by i alone
      auto scatter = [&](size_t idx, size_t bank, double r) {
        size_t slot = bank * numNodes + leaf[idx];
        if constexpr (Weighted) {
          double wi = w[idx];
          double wr = wi * r;
          acc[slot] += wr;
          accW[slot] += wi;
        } else {
          acc[slot] += r;
        }
      };

      if (t == 0) {
        const double* __restrict y_ = forestY;
        const double* __restrict total = forest.totalFits.data();
        for ( ; i < nMod4; ++i) {
          double r = y_[i] - total[i] + mu[leaf[i]];
          resid[i] = r;
          scatter(i, 0, r);
        }
        for ( ; i < n; i += 4) {
          // i advances by 4 from nMod4, so this fires every fourth pass
          if (((i - nMod4) & 15u) == 0) BARTCORE_PREFETCH(warm + i);
          double r0 = y_[i] - total[i] + mu[leaf[i]];
          double r1 = y_[i + 1] - total[i + 1] + mu[leaf[i + 1]];
          double r2 = y_[i + 2] - total[i + 2] + mu[leaf[i + 2]];
          double r3 = y_[i + 3] - total[i + 3] + mu[leaf[i + 3]];
          resid[i] = r0;
          resid[i + 1] = r1;
          resid[i + 2] = r2;
          resid[i + 3] = r3;
          scatter(i, 0, r0);
          scatter(i + 1, 1, r1);
          scatter(i + 2, 2, r2);
          scatter(i + 3, 3, r3);
        }
      } else {
        const double* __restrict muPrev = forest.muByTree[t - 1].data();
        const std::uint32_t* __restrict leafPrev =
          forest.leafOf.data() + (t - 1) * n;
        for ( ; i < nMod4; ++i) {
          double r = resid[i] + (mu[leaf[i]] - muPrev[leafPrev[i]]);
          resid[i] = r;
          scatter(i, 0, r);
        }
        for ( ; i < n; i += 4) {
          if (((i - nMod4) & 15u) == 0) BARTCORE_PREFETCH(warm + i);
          double r0 = resid[i] + (mu[leaf[i]] - muPrev[leafPrev[i]]);
          double r1 =
            resid[i + 1] + (mu[leaf[i + 1]] - muPrev[leafPrev[i + 1]]);
          double r2 =
            resid[i + 2] + (mu[leaf[i + 2]] - muPrev[leafPrev[i + 2]]);
          double r3 =
            resid[i + 3] + (mu[leaf[i + 3]] - muPrev[leafPrev[i + 3]]);
          resid[i] = r0;
          resid[i + 1] = r1;
          resid[i + 2] = r2;
          resid[i + 3] = r3;
          scatter(i, 0, r0);
          scatter(i + 1, 1, r1);
          scatter(i + 2, 2, r2);
          scatter(i + 3, 3, r3);
        }
      }
    } else {
      (void) forest; (void) t; (void) forestY; (void) forestWeights;
      (void) acc; (void) numNodes;
    }
  }

  /// The residual roll and the pre-move node-average suffstat in ONE
  /// observation-order pass: roll resid[i] exactly as rollTreeResidual does,
  /// then scatter-add it into acc[leafOf[i]], a node-indexed accumulator small
  /// enough to stay L1-resident, so setNodeAverages' random gather over
  /// indices[] never runs. That gather is the largest single pass in a
  /// sweep, which is what the fusion removes.
  ///
  /// Weighted families ride the same pass with a SECOND bank set: sum w
  /// alongside sum w r, four-banked at the same positional assignment and
  /// combined in the same order, so the pair is exactly what the stock
  /// weighted kernel delivers, one association apart. Unweighted keeps
  /// sumWeights as the member count and allocates no second set.
  ///
  /// Returns false, having written nothing, when the fusion is not eligible;
  /// the caller then runs the stock rollTreeResidual + Tree::setNodeAverages
  /// pair, which stays the only path for every other caller of either.
  /// Eligible iff every clause holds, each compile-time or O(1):
  ///   leafIsConstant     - the scatter is into acc[leafOf[i]], and only the
  ///                        constant leaf keeps a leafOf map
  ///   ResidT == double   - the fp32 roll is deliberately left rolled, for the
  ///                        codegen reason rollTreeResidual documents
  ///   !leafOfStale[t]    - a stale map still describes the PREVIOUS
  ///                        partition, so acc would be indexed by node ids the
  ///                        current tree need not have
  ///
  /// Exactness contract. resid[i] is formed with the SAME expressions in the
  /// SAME order as rollTreeResidual, so treeY comes out bit-for-bit identical
  /// and the suffstat association is the only draw change anywhere - do not
  /// "simplify" the arithmetic below. The association itself is: bank
  /// assignment positional (the n % 4 prologue accumulates into bank 0, and
  /// thereafter element i goes to bank (i - n % 4) mod 4), the combine
  /// ((b0 + b1) + b2) + b3 left to right always, and the pass scalar
  /// throughout - no SIMD reduce, no reassociation, and no FMA contraction,
  /// which the weighted branch keeps out by naming w * r before the add.
  /// The order therefore depends only on n and the partition, not on ISA,
  /// lane width, or worker count: within a host, draws stay bitwise identical
  /// across every SIMD dispatch level and thread count.
  bool rollAndSetNodeAveragesFused(Forest<L, ResidT>& forest, size_t t,
                                   const double* forestY,
                                   const double* forestWeights) {
    if constexpr (!leafIsConstant || !std::is_same_v<ResidT, double>) {
      (void) forest; (void) t; (void) forestY; (void) forestWeights;
      return false;
    } else {
      if (forest.leafOfStale[t] != 0) return false;

      static_assert(fusedSuffstatBanks == 4,
                    "the unrolled body below assigns four banks by hand");
      bool weighted = forestWeights != nullptr;
      Tree& tree(forest.trees[t]);
      size_t numNodes = tree.nodes.size();
      size_t bankSlots = numNodes * fusedSuffstatBanks;
      fusedAcc_.assign(weighted ? 2 * bankSlots : bankSlots, 0.0);
      double* __restrict acc = fusedAcc_.data();

#ifndef NDEBUG
      // The map addresses acc and then the bottoms; a map that is fresh but
      // wrong scatters into arena slots no bottom reads back. R's build
      // defines NDEBUG, so this is live only in tests/cpp.
      {
        size_t n = data_.numObservations;
        const std::uint32_t* leafCheck = forest.leafOf.data() + t * n;
        for (size_t j = 0; j < n; ++j)
          assert(leafCheck[j] < numNodes &&
                 tree.at(static_cast<int32_t>(leafCheck[j])).isBottom());
      }
#endif

      if (weighted)
        fusedRollPass<true>(forest, t, forestY, forestWeights, acc, numNodes);
      else
        fusedRollPass<false>(forest, t, forestY, forestWeights, acc, numNodes);

      // the bottoms take the accumulated sums in place of the gather;
      // unweighted, sumWeights is the count the partition already knows -
      // which is what misc_computeIndexedSufficientStatisticsFast reports too
      tree.bottomScratch.clear();
      tree.fillBottom(0, tree.bottomScratch);
      for (int32_t b : tree.bottomScratch) {
        Node& node(tree.at(b));
        size_t slot = static_cast<size_t>(b);
        node.sumWeights =
          weighted ? combineFusedSuffstatBanks(acc + bankSlots, slot, numNodes)
                   : static_cast<double>(node.numObservations());
        node.sumWeightedResponse =
          combineFusedSuffstatBanks(acc, slot, numNodes);
      }
      ++fusedSuffstatRuns_;
      return true;
    }
  }

  /// Rebuild totalFits after the sweep loop: the last tree's new fits retire
  /// here instead of in a pass of their own.
  ///
  /// The constant-leaf gather is unrolled by 4 (n % 4 prologue first) for
  /// ResidT = double for the reason rollTreeResidual documents at length: the
  /// rolled form never vectorizes at -O2 on any ISA, the unroll is what buys
  /// the packed software gather, and it is elementwise so it stays
  /// bit-for-bit identical to the rolled form. Do not roll it back up.
  /// ResidT = float keeps the rolled loop so clang's own codegen there is
  /// left exactly as it is.
  void finalizeTotalFits(Forest<L, ResidT>& forest, const double* forestY) {
    if (forest.numTrees == 0) return;
    size_t n = data_.numObservations;
    const size_t last = forest.numTrees - 1;
    const double* __restrict y_ = forestY;
    const ResidT* __restrict resid = forest.treeY.data();
    double* __restrict total = forest.totalFits.data();
    if constexpr (leafIsConstant) {
      const double* __restrict mu = forest.muByTree[last].data();
      const std::uint32_t* __restrict leaf = forest.leafOf.data() + last * n;
      if constexpr (std::is_same_v<ResidT, double>) {
        size_t i = 0, nMod4 = n % 4;
        for ( ; i < nMod4; ++i) total[i] = y_[i] - resid[i] + mu[leaf[i]];
        for ( ; i < n; i += 4) {
          total[i] = y_[i] - resid[i] + mu[leaf[i]];
          total[i + 1] = y_[i + 1] - resid[i + 1] + mu[leaf[i + 1]];
          total[i + 2] = y_[i + 2] - resid[i + 2] + mu[leaf[i + 2]];
          total[i + 3] = y_[i + 3] - resid[i + 3] + mu[leaf[i + 3]];
        }
      } else {
        for (size_t i = 0; i < n; ++i) total[i] = y_[i] - resid[i] + mu[leaf[i]];
      }
    } else {
      const double* __restrict lastFits = forest.treeFits.data() + last * n;
      for (size_t i = 0; i < n; ++i)
        total[i] = y_[i] - resid[i] + lastFits[i];
    }
  }

#ifndef NDEBUG
  /// Folds forest f's working response for this sweep into its running
  /// maximum of max_i |forestY_i|, the scale its cache's rounding grows with.
  /// A combiner's response divides by the forest's multiplier, which the
  /// amplitude snap lets reach 2^26 times the data's scale.
  void noteForestResponseScale(size_t f, const double* forestY) {
    if (forestResponseScale_.size() < forests_.size())
      forestResponseScale_.resize(forests_.size(), 0.0);
    double scale = forestResponseScale_[f];
    for (size_t i = 0; i < data_.numObservations; ++i)
      scale = std::max(scale, std::fabs(forestY[i]));
    forestResponseScale_[f] = scale;
  }

  /// Whether a constant-leaf forest's cached totalFits is within additive
  /// rounding of its leaves gathered in tree order:
  /// 1e-8 (1 + |totalFits_i| + scale) on every row, where scale is the
  /// forest's running maximum of |forestY|. The sweep's difference updates
  /// round at that scale, so the bound is far above what they accumulate
  /// and far below any gap a transform has multiplied.
  bool totalFitsMatchLeaves(const Forest<L, ResidT>& forest,
                            double scale) const {
    size_t n = data_.numObservations;
    if (forest.totalFits.size() < n || forest.muByTree.size() < forest.numTrees ||
        forest.leafOf.size() < n * forest.numTrees)
      return true;
    for (size_t i = 0; i < n; ++i) {
      double gather = 0.0;
      for (size_t t = 0; t < forest.numTrees; ++t)
        gather += forest.muByTree[t][forest.leafOf[t * n + i]];
      double total = forest.totalFits[i];
      if (!(std::fabs(total - gather) <=
            1.0e-8 * (1.0 + std::fabs(total) + scale)))
        return false;
    }
    return true;
  }

  /// The forest cache rule ForestCombiner::afterCombine states, asserted at
  /// the end of every sweep run() and growForestFromRoot() take. A float
  /// chain's residual is stored in fp32 and carries larger gaps by design, so
  /// it is exempt. R's build defines NDEBUG, so this is live only in
  /// tests/cpp.
  void assertForestCachesMatchLeaves() const {
    if constexpr (leafIsConstant && std::is_same_v<ResidT, double>)
      for (size_t f = 0; f < forests_.size(); ++f) {
        assert(totalFitsMatchLeaves(
          forests_[f],
          f < forestResponseScale_.size() ? forestResponseScale_[f] : 0.0));
        assert(forests_[f].totalFitsScale >= 1.0 / totalFitsScaleBound &&
               forests_[f].totalFitsScale <= totalFitsScaleBound);
      }
  }
#endif

  /// totalFits += tree t's fits (constant: gathered through mu[leafOf]).
  void addTreeFitsToTotal(Forest<L, ResidT>& forest, size_t t) {
    size_t n = data_.numObservations;
    if constexpr (leafIsConstant) {
      const double* mu = forest.muByTree[t].data();
      const std::uint32_t* leaf = forest.leafOf.data() + t * n;
      double* total = forest.totalFits.data();
      for (size_t i = 0; i < n; ++i) total[i] += mu[leaf[i]];
    } else {
      misc_addVectorsInPlace(forest.treeFits.data() + t * n, n,
                             forest.totalFits.data());
    }
  }

  /// totalFits -= tree t's current fits, the inverse of addTreeFitsToTotal.
  void subtractTreeFitsFromTotal(Forest<L, ResidT>& forest, size_t t) {
    size_t n = data_.numObservations;
    if constexpr (leafIsConstant) {
      const double* mu = forest.muByTree[t].data();
      const std::uint32_t* leaf = forest.leafOf.data() + t * n;
      double* total = forest.totalFits.data();
      for (size_t i = 0; i < n; ++i) total[i] -= mu[leaf[i]];
    } else {
      misc_subtractVectorsInPlace(forest.treeFits.data() + t * n, n,
                                  forest.totalFits.data());
    }
  }

  /// Leaf parameters recovered for tree t, indexed by arena node id. The
  /// constant leaf's persistent mu table already holds them; the resize is a
  /// no-op fit that keeps the arena-length invariant callers rely on.
  void recoverParametersFromFits(Forest<L, ResidT>& forest, size_t t,
                                 std::vector<double>& paramByNode) {
    paramByNode = forest.muByTree[t];
    paramByNode.resize(forest.trees[t].nodes.size(), 0.0);
  }

  /// Function-valued leaves' per-leaf reporting values, indexed by arena
  /// node id: the mean of the leaf's fits (fits indexed by observation),
  /// zero for empty leaves. FlatNode.value carries this for reporting; the
  /// saved side channel serves prediction.
  void functionLeafValues(Tree& tree, const double* fits,
                          std::vector<double>& valueByNode) {
    valueByNode.assign(tree.nodes.size(), 0.0);
    tree.bottomScratch.clear();
    tree.fillBottom(0, tree.bottomScratch);
    for (int32_t i : tree.bottomScratch) {
      const Node& node(tree.at(i));
      if (node.numObservations() == 0) continue;
      double total = 0.0;
      for (size_t m = node.begin; m < node.end; ++m)
        total += fits[tree.indices[m]];
      valueByNode[static_cast<size_t>(i)] =
        total / static_cast<double>(node.numObservations());
    }
  }

  /// Constant leaves install the mu table only: callers whose partitions
  /// changed rebuild leafOf themselves, and the rest keep the current map.
  void setTreeFitsFromParameters(Forest<L, ResidT>& forest, size_t t,
                                 const std::vector<double>& paramByNode) {
    if constexpr (leafIsConstant) {
      forest.muByTree[t] = paramByNode;
    } else {
      // function-leaf cold-start over a fresh partition: scatter the per-node
      // value into the dense slab
      Tree& tree(forest.trees[t]);
      double* treeFits = forest.treeFits.data() + t * data_.numObservations;
      tree.bottomScratch.clear();
      tree.fillBottom(0, tree.bottomScratch);
      for (int32_t i : tree.bottomScratch) {
        const Node& node(tree.at(i));
        double param = paramByNode[static_cast<size_t>(i)];
        if (node.parent == invalidNode) {
          misc_setVectorToConstant(treeFits, node.numObservations(), param);
        } else {
          misc_setIndexedVectorToConstant(treeFits, tree.indices + node.begin,
                                          node.numObservations(), param);
        }
      }
    }
  }

  /// The vector-parameter sibling of setTreeFitsFromParameters: each member
  /// observation's fit evaluates its leaf's block against the leaf model's
  /// current covariates.
  void setTreeFitsFromParameterBlocks(Forest<L, ResidT>& forest, size_t t,
                                      const std::vector<double>& paramByNode) {
    Tree& tree(forest.trees[t]);
    double* treeFits = forest.treeFits.data() + t * data_.numObservations;
    size_t numParams = forest.leaf.numParams();

    tree.bottomScratch.clear();
    tree.fillBottom(0, tree.bottomScratch);
    for (int32_t i : tree.bottomScratch) {
      const Node& node(tree.at(i));
      const double* params =
        paramByNode.data() + static_cast<size_t>(i) * numParams;
      for (size_t m = node.begin; m < node.end; ++m) {
        size_t obs = tree.indices[m];
        treeFits[obs] = forest.leaf.fitForObservation(params, obs);
      }
    }
  }

  /// Keep the constrained leaf's mu block consistent with an accepted move so
  /// the following draw sweeps a feasible, correctly sized state. A stale tree
  /// resets to the all-equal (feasible) zero vector; an accepted birth grows
  /// the block and draws the two children from their exact constrained
  /// conditional, never reading their slots, which a recycled node id leaves
  /// stale; an accepted death draws the merged leaf inside its neighbor
  /// bounds. Rejections leave the block, which still matches the restored
  /// structure.
  void maintainMonotoneLeafStore(Forest<L, ResidT>& forest, size_t t, bool wasStale,
                                 bool stepTaken, StepType stepType,
                                 int32_t changedNode) {
    Tree& tree(forest.trees[t]);
    std::vector<double>& mu(forest.muByTree[t]);
    if (wasStale) {
      mu.assign(tree.nodes.size(), 0.0);
      return;
    }
    if (!stepTaken) return;
    if (stepType == StepType::birth) {
      // grow the block to the new node count, then draw the two children
      // from their exact constrained conditional, which writes both slots
      // before reading either
      mu.resize(tree.nodes.size(), 0.0);
      forest.leaf.redrawAfterBirth(rng_, tree, changedNode, forest.k,
                                   sigma_ * sigma_, mu.data());
    } else if (stepType == StepType::death) {
      mu.resize(tree.nodes.size(), 0.0);
      forest.leaf.redrawAfterDeath(rng_, tree, changedNode, forest.k,
                                   sigma_ * sigma_, mu.data());
    }
  }

  /// One exact Gibbs draw on this forest's LEVEL fiber: add c_t to every
  /// OCCUPIED leaf of tree t, the c_t summing to zero across the forest's
  /// trees. The fitted function is then unchanged exactly, so the likelihood
  /// is constant along the fiber and the conditional of the shift is the leaf
  /// prior restricted to it.
  ///
  /// Over tree t's occupied leaves, with the leaf prior's per-leaf sd tau_l
  /// (tree t's own, its group's under blocks() of unequal counts),
  /// P_t = sum_l 1/tau_l^2 and Q_t = sum_l mu_l/tau_l^2. The log prior in c is
  /// -0.5 sum_t (P_t c_t^2 + 2 Q_t c_t) and factorizes, so the unconstrained
  /// conditional is independent per tree, u_t ~ N(-Q_t/P_t, 1/P_t), and
  /// conditioning it on 1'u = 0 gives c = u - v (1'u)/(1'v) componentwise in
  /// v_t = 1/P_t. The draw is m - 1 dimensional: the intercept directions
  /// alone, which are a subspace of ker(Z) chosen by the CONDITIONED
  /// variables, so the target is left invariant whether or not they are all
  /// of it.
  ///
  /// Occupied leaves only, and the reason is the pin rather than the test
  /// rows: sampleParametersAndSetFits pins an empty leaf at zero instead of
  /// drawing it, so a shifted empty leaf would sit outside the target's
  /// support. Ahead of the tree loop, every leaf - an empty one back to zero
  /// - is reassigned before any test fit is written, and training rows route
  /// only to occupied leaves, so nothing reported reads a shifted empty leaf.
  /// The constrained leaf draws its empty leaves instead, and a tree carrying
  /// one sits out (below).
  ///
  /// muByTree is the only thing written. totalFits is the cached sum of tree
  /// fits and is stale by sum_t c_t, which is zero, so it already describes
  /// the shifted state; the roll then rebuilds tree 0's residual from it and
  /// carries the shift into the next sweep's structural scores with no
  /// bookkeeping of its own. f is exact in the algebra and holds to rounding
  /// in the arithmetic, sum_t c_t being zero only to the projection's accuracy,
  /// and that residual rides in totalFits for the rest of the run rather than
  /// clearing at the next sweep. All of it holds only where tree t's
  /// obs-to-leaf map is current, which is what accumulateLevelFactors'
  /// decline of a stale tree is for.
  ///
  /// A no-op consuming no rng below two eligible trees. shiftOut, when
  /// non-null, receives numTrees shifts, zero for a tree that declined.
  bool drawLevelShift(Forest<L, ResidT>& forest, double* shiftOut = nullptr) {
    if constexpr (!leafIsConstant) {
      // a vector or function leaf keeps its fits in the dense slab, which the
      // residual roll and the totalFits rebuild both read, so a shift written
      // to the parameter block alone would cancel itself: out of scope here
      (void) forest;
      (void) shiftOut;
      return false;
    } else {
      size_t m = forest.numTrees;
      if (shiftOut != nullptr) misc_setVectorToConstant(shiftOut, m, 0.0);
      // m = 1 is a zero-dimensional fiber
      if (m < 2) return false;

      LevelFactors factors = accumulateLevelFactors(forest);
      if (factors.numEligible < 2) return false;
      drawLevelSplit(forest, factors, 0.0, shiftOut);
      return true;
    }
  }

  /// Whether drawSharedLevelShift can apply, on properties fixed at creation:
  /// one plain constant-leaf mean forest (the monotone leaf included) with no
  /// combiner and no variance forest, double residual storage, and a
  /// gaussian response with normal errors, a probit one or a logistic one,
  /// binary or binomial, with counts and the mask - the families whose rows
  /// read the forest and the offset only through their sum, with no latent
  /// rebuilt from them at an offset write. A logistic row's augmented term
  /// reads that sum and its held Polya-Gamma latent only, and an offset write
  /// rebuilds the working response from the held latents and draws none, so
  /// the latents stay a draw from their conditional across the move. A
  /// multinomial chain also carries the logistic family, and the combiner and
  /// forest-count checks refuse it.
  bool sharedLevelShiftApplies() const {
    if constexpr (!leafIsConstant || !std::is_same_v<ResidT, double>) {
      return false;
    } else {
      return !combiner_ && forests_.size() == 1 && !hasVarianceForest() &&
             (family_ == ResponseFamily::probit ||
              family_ == ResponseFamily::logistic ||
              (family_ == ResponseFamily::gaussian &&
               !response_->carriesResidualDf()));
    }
  }

  /// What accumulateLevelFactors found over the trees that can move: their
  /// number, M = sum_t m_t and V = sum_t v_t, each summed in tree order.
  struct LevelFactors {
    std::size_t numEligible;
    double sumMean;
    double sumVariance;
  };

  /// Each tree's factor on the forest's level, over its occupied leaves: tree
  /// t's leaves move together by c_t, and their prior gives c_t the
  /// independent factor N(m_t, v_t) with v_t = 1 / P_t, P_t = sum_l 1/tau_l^2
  /// and m_t = -(sum_l mu_l/tau_l^2) / P_t, tau_l the leaf's prior sd (its
  /// tree's, its group's under blocks() of unequal counts). Writes v_t to
  /// levelVariance_ and m_t to levelDraw_, v_t = 0 marking a tree that sits
  /// out, and leaves each visited tree's bottom list in its scratch for
  /// drawLevelSplit. Returns the count of trees that can move and the sums of
  /// their factors. Draws nothing and writes no state: the warm pass runs it
  /// for the scratch it sizes alone.
  ///
  /// A tree sits out when its obs-to-leaf map is marked for rebuild, when a
  /// leaf's prior sd is not positive or so small that the sum of its leaves'
  /// precisions overflows (k at +Inf, or finite past about 1e154 leaf scales:
  /// the prior pins the leaves), when their precision-weighted sum overflows,
  /// and, for a constrained leaf, when it has an empty leaf
  /// (ConstrainedLeafModel). The first, because a move is
  /// fit-preserving only where the roll reads tree t's cached old fits as
  /// mu[leafOf], and a stale map does not name this tree's leaves at all: it
  /// is all-root, which the roll reads as a cached zero, so shifting the
  /// leaves under it would leave a constant in the residual that totalFits
  /// then carries for the rest of the run. Rebuilding here instead is refused
  /// - it clears the mark, which makes the fused suffstat pass eligible a
  /// sweep early and moves every draw after it.
  LevelFactors accumulateLevelFactors(Forest<L, ResidT>& forest) {
    size_t m = forest.numTrees;
    levelVariance_.assign(m, 0.0);
    levelDraw_.assign(m, 0.0);
    LevelFactors factors{0, 0.0, 0.0};
    for (size_t t = 0; t < m; ++t) {
      if (forest.leafOfStale[t] != 0) continue;
      TreeLeafScale<L, ResidT> treeScale(forest, t);
      Tree& tree(forest.trees[t]);
      const std::vector<double>& mu(forest.muByTree[t]);
      assert(mu.size() >= tree.nodes.size());
      tree.bottomScratch.clear();
      tree.fillBottom(0, tree.bottomScratch);
      double precisionSum = 0.0, weightedSum = 0.0;
      bool eligible = true;
      auto accumulate = [&](int32_t nodeIndex, double sd) {
        if (!eligible || tree.leafIsEmpty(nodeIndex)) return;
        if (!(sd > 0.0)) {
          eligible = false;
          return;
        }
        double precision = 1.0 / (sd * sd);
        precisionSum += precision;
        weightedSum += mu[static_cast<size_t>(nodeIndex)] * precision;
      };
      if constexpr (ConstrainedLeafModel<L>) {
        for (int32_t nodeIndex : tree.bottomScratch)
          if (tree.leafIsEmpty(nodeIndex)) eligible = false;
        if (eligible)
          forest.leaf.priorSdsForTree(tree, tree.bottomScratch, mu.data(),
                                      forest.k, accumulate);
      } else {
        for (int32_t nodeIndex : tree.bottomScratch)
          accumulate(nodeIndex, forest.leaf.scale / forest.k);
      }
      // The precision sum reads only k and the leaf counts, which the move
      // keeps. The weighted sum overflows only where some leaf of the tree's
      // L lies at least sqrt(DBL_MAX) / L prior sds from 0, each term mu p
      // being |mu| / sd times sqrt(p), p <= precisionSum <= DBL_MAX: a decline
      // not constant along the move, on states of prior mass about
      // exp(-9e307 / L^2).
      if (!eligible || !(precisionSum > 0.0 && precisionSum <= DBL_MAX) ||
          !std::isfinite(weightedSum))
        continue;
      levelVariance_[t] = 1.0 / precisionSum;
      levelDraw_[t] = -weightedSum / precisionSum;
      ++factors.numEligible;
      factors.sumMean += levelDraw_[t];
      factors.sumVariance += levelVariance_[t];
    }
    return factors;
  }

  /// The split across trees of a level move whose total is \p target, after
  /// accumulateLevelFactors returned \p factors: X_t ~ N(m_t, v_t) for each
  /// tree that can move, one normal each in tree order, then
  /// c = X - v (1'X - target) / V with V = 1'v, the conditional of c given
  /// 1'c = target. Adds c_t to every
  /// occupied leaf of tree t and returns the c_t applied, summed in tree
  /// order. shiftOut, when non-null, receives c (numTrees values, 0 for a
  /// tree that sat out). Leaves totalFits to the caller.
  double drawLevelSplit(Forest<L, ResidT>& forest, const LevelFactors& factors,
                        double target, double* shiftOut) {
    size_t m = forest.numTrees;
    double sumDraw = 0.0;
    for (size_t t = 0; t < m; ++t) {
      if (!(levelVariance_[t] > 0.0)) continue;
      levelDraw_[t] += std::sqrt(levelVariance_[t]) *
                       ext_rng_simulateStandardNormal(rng_);
      sumDraw += levelDraw_[t];
    }

    double ratio = (sumDraw - target) / factors.sumVariance;
    double applied = 0.0;
    for (size_t t = 0; t < m; ++t) {
      if (!(levelVariance_[t] > 0.0)) continue;
      double shift = levelDraw_[t] - levelVariance_[t] * ratio;
      if (shiftOut != nullptr) shiftOut[t] = shift;
      applied += shift;
      Tree& tree(forest.trees[t]);
      std::vector<double>& mu(forest.muByTree[t]);
      for (int32_t nodeIndex : tree.bottomScratch)
        if (!tree.leafIsEmpty(nodeIndex))
          mu[static_cast<size_t>(nodeIndex)] += shift;
    }
    return applied;
  }

  /// The forests a move along the scale orbit (mu, k) -> (r mu, k / r) acts
  /// on: the sharers of a combining chain (forestSharers), else forest 0.
  /// They hold one k and one k prior, the group's or the single forest's.
  std::span<const std::size_t> orbitForests() const {
    static constexpr std::size_t single[] = {0};
    if (sharers_.empty()) return single;
    return {sharers_.data(), sharers_.size()};
  }

  /// Whether a move along the scale orbit of orbitForests can apply this
  /// sweep, on what the chain holds alone and whatever the family: one plain
  /// constant-leaf forest with no combiner, or the sharers of a combining
  /// chain; no variance forest; k drawn and finite and positive; and every
  /// scaled tree's obs-to-leaf map current. A stale map (the sweep after a
  /// prior draw or a wholesale reset) does not name the leaves the cached fits
  /// were gathered from. Every move on the orbit tests these here, so no two
  /// of them can disagree on one. Reads no generator.
  bool forestScaleOrbitApplies() const {
    if constexpr (!std::is_same_v<L, ConstantGaussianLeaf>) {
      return false;
    } else {
      if (varianceForest_ ||
          (sharers_.empty() && (forests_.size() != 1 || combiner_)))
        return false;
      for (std::size_t f : orbitForests()) {
        const Forest<L, ResidT>& forest = forests_[f];
        if (!forest.updateK || !(forest.k > 0.0 && forest.k <= DBL_MAX))
          return false;
        for (size_t t = 0; t < forest.numTrees; ++t)
          if (forest.leafOfStale[t] != 0) return false;
      }
      return true;
    }
  }

  /// Whether the probit rescaling step can apply this sweep: the rescaling
  /// toggle on, the probit family and forestScaleOrbitApplies. Reads no
  /// generator.
  bool forestRescaleApplies() const {
    return options_.rescaleTrees && family_ == ResponseFamily::probit &&
           forestScaleOrbitApplies();
  }

  /// Splits a combining chain's location, row by row, into the sharers'
  /// summed fit, into orbitFits_, and every other forest's current
  /// contribution, the combined location less that sum, into orbitOthers_:
  /// the part a move along the orbit scales and the part it holds. Each
  /// sharer is held at 1 with no basis, so the scaled part is the sum of
  /// their totalFits. Draws nothing.
  void gatherSharedOrbitFits() {
    const size_t n = data_.numObservations;
    orbitFits_.resize(n);
    orbitOthers_.resize(n);
    const double* combined = combiner_->combinedFits(forests_);
    for (size_t i = 0; i < n; ++i) {
      double scaled = 0.0;
      for (std::size_t f : sharers_) scaled += forests_[f].totalFits[i];
      orbitFits_[i] = scaled;
      orbitOthers_[i] = combined[i] - scaled;
    }
  }

  /// Moves orbitForests along the scale orbit: every occupied leaf of every
  /// tree multiplied by \p factor, the group's k divided by it, and each
  /// forest's totalFits brought along. An empty leaf sits at zero and stays
  /// there. totalFits is multiplied in place while the forest's accumulated
  /// factor stays within [1 / totalFitsScaleBound, totalFitsScaleBound], and
  /// re-derived from the scaled leaves in tree order when it would leave that
  /// range: a cache gap a factor multiplies compounds across sweeps, so the
  /// factor is what bounds it, and every move on the orbit multiplies into the
  /// one accumulated factor. Draws nothing and reads nothing of the response.
  void scaleOrbitForests(double factor) {
    if constexpr (std::is_same_v<L, ConstantGaussianLeaf>) {
      const size_t n = data_.numObservations;
      const double scaledK = forests_[orbitForests().front()].k / factor;
      for (std::size_t f : orbitForests()) {
        Forest<L, ResidT>& forest = forests_[f];
        for (size_t t = 0; t < forest.numTrees; ++t) {
          Tree& tree(forest.trees[t]);
          std::vector<double>& mu(forest.muByTree[t]);
          tree.bottomScratch.clear();
          tree.fillBottom(0, tree.bottomScratch);
          for (int32_t nodeIndex : tree.bottomScratch)
            if (tree.at(nodeIndex).numObservations() != 0)
              mu[static_cast<size_t>(nodeIndex)] *= factor;
        }
        forest.k = scaledK;
        double scale = forest.totalFitsScale * factor;
        if (scale >= 1.0 / totalFitsScaleBound && scale <= totalFitsScaleBound) {
          double* total = forest.totalFits.data();
          for (size_t i = 0; i < n; ++i) total[i] *= factor;
          forest.totalFitsScale = scale;
        } else {
          rebuildForestTotalFits(forest);
        }
      }
    } else {
      (void) factor;
    }
  }

  /// The probit rescaling step: a draw of the group alpha > 0 acting as
  /// (z, mu, k) -> (alpha z, alpha mu, k / alpha) on the active latents, the
  /// occupied leaves and k, from its exact conditional (Liu and Sabatti
  /// 2000). With n active rows, R = sum (z_i - f_i)^2 and
  /// Q = sum o_i (z_i - f_i) over them, nu and s the k prior's degrees of
  /// freedom and scale, and C = k^2 / (2 s^2) (zero under an infinite scale),
  /// the log density of v = log alpha is
  ///
  ///   (n - nu) v - (R / 2) e^(2v) + Q e^v - C e^(-2v),
  ///
  /// the Jacobian alpha^(n + M - 1) against the leaf prior's alpha^-M and the
  /// k prior's alpha^-(nu - 1). v is moved by one slice step from 0. The
  /// truncation of z is invariant for alpha > 0; an empty leaf sits at zero
  /// and stays there; an inactive row is not in the model, so its latent is
  /// neither counted nor scaled.
  ///
  /// On a combining chain the step scales the sharers alone (orbitForests):
  /// f is their summed fit, M their pooled leaf count, k the group's, and o
  /// the offset plus every other forest's current contribution, which no
  /// alpha moves (gatherSharedOrbitFits). The density reads no leaf scale,
  /// (mu, k) -> (alpha mu, k / alpha) leaving every standardized leaf
  /// invariant whatever each sharer's scale, so it is the one above.
  ///
  /// Declines, consuming no generator draw, where forestRescaleApplies does
  /// not hold, where R is not positive, and where C is zero and n <= nu, the
  /// conditional then being improper. Every decline reads only quantities the
  /// group leaves invariant, so mixing the step with the identity keeps the
  /// posterior. The leaves, k and totalFits move by scaleOrbitForests.
  /// alphaOut, when non-null, receives the factor applied, 1 on a decline.
  bool drawForestRescale(double* alphaOut = nullptr) {
    if (alphaOut != nullptr) *alphaOut = 1.0;
    if constexpr (!std::is_same_v<L, ConstantGaussianLeaf>) {
      return false;
    } else {
      if (!forestRescaleApplies()) return false;
      const size_t n = data_.numObservations;
      const double* z = response_->latents();
      const double* offset = response_->offset();
      // the 0/1 active-row mask under probit, null when none is installed
      const double* active = response_->workingWeights();
      double numActive = 0.0, residualSquares = 0.0, offsetCross = 0.0;
      if (sharers_.empty()) {
        const double* fits = forests_[0].totalFits.data();
        for (size_t i = 0; i < n; ++i) {
          if (active != nullptr && active[i] == 0.0) continue;
          double residual = z[i] - fits[i];
          numActive += 1.0;
          residualSquares += residual * residual;
          if (offset != nullptr) offsetCross += offset[i] * residual;
        }
      } else {
        // every other forest's current contribution joins the offset the step
        // leaves unscaled
        gatherSharedOrbitFits();
        for (size_t i = 0; i < n; ++i) {
          if (active != nullptr && active[i] == 0.0) continue;
          double unscaled = orbitOthers_[i];
          if (offset != nullptr) unscaled += offset[i];
          double residual = z[i] - orbitFits_[i];
          numActive += 1.0;
          residualSquares += residual * residual;
          offsetCross += unscaled * residual;
        }
      }
      if (!(residualSquares > 0.0 && residualSquares <= DBL_MAX)) return false;
      const Forest<L, ResidT>& kForest = forests_[orbitForests().front()];
      const double k = kForest.k;
      const double priorScale = kForest.kHyperprior.scale;
      const double power = numActive - kForest.kHyperprior.degreesOfFreedom;
      const double kTerm = std::fabs(priorScale) <= DBL_MAX
                             ? k * k / (2.0 * priorScale * priorScale)
                             : 0.0;
      if (kTerm == 0.0 && !(power > 0.0)) return false;

      auto logDensity = [=](double v) {
        double e = std::exp(v);
        double value = power * v - 0.5 * residualSquares * e * e;
        if (offsetCross != 0.0) value += offsetCross * e;
        if (kTerm != 0.0) value -= kTerm / (e * e);
        return value;
      };
      double alpha = std::exp(sliceFromZero(rng_, logDensity, rescaleSliceWidth,
                                            rescaleSliceStepLimit));
      if (alphaOut != nullptr) *alphaOut = alpha;

      scaleOrbitForests(alpha);
      bool scaled = response_->scaleLatents(alpha);
      assert(scaled);
      (void) scaled;
      return true;
    }
  }

  /// Whether the collapsed rescaling move can apply this sweep: the rescaling
  /// toggle on, the logistic family, forestScaleOrbitApplies, and a finite
  /// scale on the k prior. Under an infinite scale the move's conditional is
  /// improper, k running to infinity with the fit to zero. The scale is tested
  /// itself and never through a term that carries k, which the move changes.
  /// Reads no generator.
  bool collapsedRescaleApplies() const {
    if constexpr (!std::is_same_v<L, ConstantGaussianLeaf>) {
      return false;
    } else {
      return options_.rescaleTrees &&
             family_ == ResponseFamily::logistic && forestScaleOrbitApplies() &&
             std::fabs(forests_[orbitForests().front()].kHyperprior.scale) <=
               DBL_MAX;
    }
  }

  /// The collapsed rescaling move on its schedule: where
  /// collapsedRescaleApplies holds, one uniform decides whether this sweep
  /// takes drawCollapsedRescale, with probability
  /// collapsedRescaleProbability. The coin is independent of the state and
  /// rides the chain's generator, so the schedule needs no state of its own
  /// and a restored chain takes the move on the sweeps the uninterrupted one
  /// would. Consumes no draw where the move does not apply. Returns whether
  /// the move was taken, the sweep's augmentation draw then completing it.
  bool maybeDrawCollapsedRescale() {
    if (!collapsedRescaleApplies()) return false;
    if (!(ext_rng_simulateContinuousUniform(rng_) < collapsedRescaleProbability))
      return false;
    return drawCollapsedRescale();
  }

  /// The collapsed rescaling move: a draw of the group r > 0 acting as
  /// (mu, k) -> (r mu, k / r) on the occupied leaves of orbitForests and
  /// their k, from its conditional with the latents integrated out (the
  /// generalized Gibbs step of Liu and Sabatti 2000 on Haar measure dr / r).
  /// With f_i the fit the orbit scales, u_i every other forest's current
  /// contribution (none on a single forest; gatherSharedOrbitFits), o_i the
  /// offset, l_i the row's log-likelihood, the sum over the rows in the
  /// likelihood, and nu and s the k prior's degrees of freedom and scale, the
  /// log density of v = log r is
  ///
  ///   -nu v - (k e^-v / s)^2 / 2 + sum_i l_i(e^v f_i + u_i + o_i),
  ///
  /// the Jacobian r^(M - 1) of the M scaled leaves and k against the leaf
  /// prior's r^-M and the k prior's r^-(nu - 1). The density reads no leaf
  /// scale, the group leaving every standardized leaf invariant whatever its
  /// tree's or its sharer's scale. The k term is evaluated in that form,
  /// k e^-v / s squared, so that a small k cannot underflow it to zero and
  /// leave the conditional improper. v is moved by one slice step from 0, a
  /// reversible kernel on the marginal of the trees, leaves and k that never
  /// reads a latent; the sweep's augmentation draw, which follows, draws the
  /// latents from their conditional at the scaled fit before anything reads
  /// them, which restores the joint. An empty leaf sits at zero and stays
  /// there; a row out of the likelihood contributes no term and leaves its
  /// leaf to be scaled with the rest; the offset and the other forests'
  /// contributions are not scaled. With every row out the conditional is k's
  /// prior along the orbit, which is proper, and the move runs.
  ///
  /// Declines, consuming no generator draw, where collapsedRescaleApplies
  /// does not hold, which reads only quantities the group leaves invariant,
  /// so that mixing the move with the identity keeps the posterior, and where
  /// the log density at v = 0 is not finite: in real arithmetic only at zero
  /// prior density, but in floating point also where (k / s)^2 overflows, a
  /// decline not constant along the orbit, on states of prior mass about
  /// exp(-9e307). The leaves, k and totalFits move by
  /// scaleOrbitForests, kept first with the latents for undoCollapsedRescale.
  /// factorOut, when non-null, receives r, 1 on a decline.
  bool drawCollapsedRescale(double* factorOut = nullptr) {
    if (factorOut != nullptr) *factorOut = 1.0;
    if constexpr (!std::is_same_v<L, ConstantGaussianLeaf>) {
      return false;
    } else {
      if (!collapsedRescaleApplies()) return false;
      const Forest<L, ResidT>& kForest = forests_[orbitForests().front()];
      const double* fits = kForest.totalFits.data();
      const double* others = nullptr;
      if (!sharers_.empty()) {
        gatherSharedOrbitFits();
        fits = orbitFits_.data();
        others = orbitOthers_.data();
      }
      const ResponseModel& response = *response_;
      const double degreesOfFreedom = kForest.kHyperprior.degreesOfFreedom;
      const double standardizedK = kForest.k / kForest.kHyperprior.scale;
      auto logDensityAt = [=, &response](double v) {
        double e = std::exp(v);
        double kTerm = standardizedK / e;
        return -degreesOfFreedom * v - 0.5 * kTerm * kTerm +
               response.logLikelihoodAtScaledFits(fits, others, e);
      };
      // one pass over the rows serves the decline and the slice level both
      const double atZero = logDensityAt(0.0);
      if (!(std::fabs(atZero) <= DBL_MAX)) return false;
      auto logDensity = [&](double v) {
        return v == 0.0 ? atZero : logDensityAt(v);
      };
      double factor = std::exp(sliceFromZero(
        rng_, logDensity, collapsedRescaleSliceWidth, rescaleSliceStepLimit));
      if (factorOut != nullptr) *factorOut = factor;

      keepCollapsedUndo();
      scaleOrbitForests(factor);
      return true;
    }
  }

  /// Keeps what the collapsed move is about to change and what the
  /// augmentation draw that completes it will, in collapsedUndo_.
  void keepCollapsedUndo() {
    CollapsedUndo& undo = collapsedUndo_;
    undo.leaves.clear();
    undo.totalFits.clear();
    undo.totalFitsScales.clear();
    undo.ks.clear();
    for (std::size_t f : orbitForests()) {
      const Forest<L, ResidT>& forest = forests_[f];
      for (size_t t = 0; t < forest.numTrees; ++t)
        undo.leaves.insert(undo.leaves.end(), forest.muByTree[t].begin(),
                           forest.muByTree[t].end());
      undo.totalFits.insert(undo.totalFits.end(), forest.totalFits.begin(),
                            forest.totalFits.end());
      undo.totalFitsScales.push_back(forest.totalFitsScale);
      undo.ks.push_back(forest.k);
    }
    const double* latents = response_->latents();
    undo.latents.assign(latents, latents + data_.numObservations);
    undo.rowMarks = response_->rowMarks();
  }

  /// Puts back, bit for bit, what keepCollapsedUndo kept: the orbit
  /// forests' leaves, totalFits, accumulated factors and k, and the latents,
  /// the working response rebuilt from them, with their row marks. Called
  /// only on a sweep the move took; between the two, only the move and the
  /// augmentation draw may run, so every tree keeps its nodes.
  void undoCollapsedRescale() {
    const CollapsedUndo& undo = collapsedUndo_;
    assert(undo.ks.size() == orbitForests().size() &&
           undo.latents.size() == data_.numObservations);
    const double* leaves = undo.leaves.data();
    const double* totals = undo.totalFits.data();
    std::size_t g = 0;
    for (std::size_t f : orbitForests()) {
      Forest<L, ResidT>& forest = forests_[f];
      for (size_t t = 0; t < forest.numTrees; ++t) {
        std::vector<double>& mu = forest.muByTree[t];
        std::copy(leaves, leaves + mu.size(), mu.begin());
        leaves += mu.size();
      }
      std::copy(totals, totals + forest.totalFits.size(),
                forest.totalFits.begin());
      totals += forest.totalFits.size();
      forest.totalFitsScale = undo.totalFitsScales[g];
      forest.k = undo.ks[g++];
    }
    assert(leaves == undo.leaves.data() + undo.leaves.size());
    response_->restoreLatents(undo.latents.data());
    response_->restoreRowMarks(undo.rowMarks);
  }

  /// Draws tree t's leaf parameters and writes its fits. Where k is drawn each
  /// occupied leaf's square enters the k statistic over its tree's factor
  /// squared (treeScaleFactor), so the statistic stands on the forest's leaf
  /// scale, the one the k draw divides by.
  void sampleParametersAndSetFits(Forest<L, ResidT>& forest, size_t t, double* fits,
                                  bool updateTestFits) {
    Tree& tree(forest.trees[t]);
    const bool factored = !forest.blockScaleFactor.empty();
    const double factor = treeScaleFactor(forest, t);
    std::vector<int32_t>& bottoms(tree.bottomScratch);
    bottoms.clear();
    tree.fillBottom(0, bottoms);

    if constexpr (L::hasFunctionParams) {
      // function-valued draws land one value per member observation directly
      // in `fits` (the fits ARE the parameters); the per-node prediction cache
      // filled by the draws serves the routed test rows while this tree's
      // partitions are unchanged
      forest.leaf.beginTreeDraw(tree);
      for (int32_t i : bottoms) {
        FunctionLeafDrawStats stats = forest.leaf.drawFromPosteriorForNode(
          rng_, tree, forest.treeY.data(), response_->workingWeights(),
          forest.k, sigma_ * sigma_, i, fits);
        if (forest.updateK) {
          if (factored)
            forest.kSumSquaredParams += stats.sumSquaredParams / (factor * factor);
          else
            forest.kSumSquaredParams += stats.sumSquaredParams;
          forest.kNumLeaves += stats.numParams;
        }
      }

      if (updateTestFits && data_.numTestObservations > 0)
        routeTestRows(data_.numTestObservations, [&](size_t i) {
          int32_t leafIndex = tree.findBottomNodeForRow(data_, i);
          forest.currTestFits[i] =
            forest.leaf.fitForTestObservationForNode(tree, leafIndex, i);
        });
    } else if constexpr (!L::hasVectorParams) {
      // the constant leaf fills its mu table only; leafOf is already current
      // (patched at move acceptance, or rebuilt when marked stale)
      (void) fits;
      std::vector<double>& mu(forest.muByTree[t]);
      if constexpr (TreeDrawLeafModel<L>) {
        // the surviving block carries the previous sweep's feasible draw (the
        // move phase kept it sized and feasible); grow it for any node the tree
        // gained without disturbing existing leaves, then the coupled Gibbs
        // sweep updates every leaf in place. Fixed k only, the truncated draw
        // carries no clean chi-k statistic
        mu.resize(tree.nodes.size(), 0.0);
        forest.leaf.drawParametersForTree(rng_, tree, bottoms, forest.k,
                                          sigma_ * sigma_, mu.data());
      } else {
        mu.assign(tree.nodes.size(), 0.0);
        for (int32_t i : bottoms) {
          const Node& node(tree.at(i));
          double param = node.numObservations() == 0
            ? 0.0
            : forest.leaf.drawFromPosteriorForNode(rng_, tree, forest.k,
                                                   sigma_ * sigma_, i);
          mu[static_cast<size_t>(i)] = param;

          // a forced-zero empty leaf is not a draw from the k-scaled prior, so
          // it carries no information about k; skip it as the function path does
          if (forest.updateK && node.numObservations() > 0) {
            if (factored) {
              double standardized = param / factor;
              forest.kSumSquaredParams += standardized * standardized;
            } else {
              forest.kSumSquaredParams += param * param;
            }
            forest.kNumLeaves += 1.0;
          }
        }
      }

      if (updateTestFits && data_.numTestObservations > 0)
        routeTestRows(data_.numTestObservations, [&](size_t i) {
          int32_t leafIndex = tree.findBottomNodeForRow(data_, i);
          forest.currTestFits[i] = mu[static_cast<size_t>(leafIndex)];
        });
    } else {
      size_t numParams = forest.leaf.numParams();
      // draws land in the tree's persistent blocks: they are the source of
      // truth for flatten, state, prediction, and the mutation flows
      std::vector<double>& treeParams(forest.paramsByTree[t]);
      treeParams.assign(tree.nodes.size() * numParams, 0.0);
      for (int32_t i : bottoms) {
        const Node& node(tree.at(i));
        double* params = treeParams.data() +
                         static_cast<size_t>(i) * numParams;
        // empty leaves keep the zero block without consuming draws, matching
        // the scalar path's zero parameter
        if (node.numObservations() > 0)
          forest.leaf.drawFromPosteriorForNode(rng_, tree, forest.treeY.data(),
                                               response_->workingWeights(),
                                               forest.k, sigma_ * sigma_, i,
                                               params);

        // a forced-zero empty leaf is not a draw from the k-scaled prior, so
        // it carries no information about k; skip it as the function path does
        if (forest.updateK && node.numObservations() > 0) {
          // every coordinate shares the scale / k prior sd, so the scaled-chi
          // posterior accumulates them all, the leaf count scaled to match
          if (factored) {
            for (size_t j = 0; j < numParams; ++j) {
              double standardized = params[j] / factor;
              forest.kSumSquaredParams += standardized * standardized;
            }
          } else {
            for (size_t j = 0; j < numParams; ++j)
              forest.kSumSquaredParams += params[j] * params[j];
          }
          forest.kNumLeaves += static_cast<double>(numParams);
        }

        for (size_t m = node.begin; m < node.end; ++m) {
          size_t obs = tree.indices[m];
          fits[obs] = forest.leaf.fitForObservation(params, obs);
        }
      }

      if (updateTestFits && data_.numTestObservations > 0)
        routeTestRows(data_.numTestObservations, [&](size_t i) {
          int32_t leafIndex = tree.findBottomNodeForRow(data_, i);
          forest.currTestFits[i] = forest.leaf.fitForTestObservation(
            treeParams.data() + static_cast<size_t>(leafIndex) * numParams,
            i);
        });
    }
  }

  /// Sample sd of the range-scaled working response, the anchor the BCF
  /// calibration map states its per-forest leaf scales against.
  double scaledResponseSd() const {
    std::size_t n = data_.numObservations;
    const double* yScaled = response_->workingResponse();
    double mean = 0.0;
    for (std::size_t i = 0; i < n; ++i) mean += yScaled[i];
    mean /= static_cast<double>(n);
    double sumSquares = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      double d = yScaled[i] - mean;
      sumSquares += d * d;
    }
    return std::sqrt(sumSquares / static_cast<double>(n - 1));
  }

  /// scaledResponseSd under frequency weights \p counts over the rows \p rows
  /// marks (null for every row), a row of count 0 or less not read: the sd of
  /// the rows written out that many times, the total count less one its
  /// divisor. Rows read holding one value give 0 exactly: a weighted mean of
  /// equal values can miss the value by a rounding, which would leave a
  /// spread of that rounding in place of none. So does a total count not
  /// above 1 (countTotalIsAboveOne), whose divisor is not positive.
  double countedScaledResponseSd(const unsigned char* rows,
                                 const double* counts) const {
    std::size_t n = data_.numObservations;
    const double* yScaled = response_->workingResponse();
    auto read = [&](std::size_t i) {
      return (rows == nullptr || rows[i] != 0) && counts[i] > 0.0;
    };
    double mean = 0.0, total = 0.0, sumSquares = 0.0, first = 0.0;
    std::size_t numRowsRead = 0;
    bool observed = false, varies = false;
    for (std::size_t i = 0; i < n; ++i) {
      if (!read(i)) continue;
      if (!observed) first = yScaled[i];
      else if (yScaled[i] != first) varies = true;
      observed = true;
      mean += counts[i] * yScaled[i];
      total += counts[i];
      ++numRowsRead;
    }
    if (!varies || !countTotalIsAboveOne(total, numRowsRead)) return 0.0;
    mean /= total;
    for (std::size_t i = 0; i < n; ++i) {
      if (!read(i)) continue;
      double d = yScaled[i] - mean;
      sumSquares += counts[i] * (d * d);
    }
    return std::sqrt(sumSquares / (total - 1.0));
  }

  /// scaledResponseSd over the rows \p rows marks (a nonzero byte each), one
  /// less than their count in the divisor: the anchor where the response
  /// model read its range from the rows in the likelihood alone.
  double scaledResponseSdOver(const unsigned char* rows) const {
    std::size_t n = data_.numObservations, numRows = 0;
    const double* yScaled = response_->workingResponse();
    double mean = 0.0, sumSquares = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      if (rows[i] == 0) continue;
      mean += yScaled[i];
      ++numRows;
    }
    mean /= static_cast<double>(numRows);
    for (std::size_t i = 0; i < n; ++i) {
      if (rows[i] == 0) continue;
      double d = yScaled[i] - mean;
      sumSquares += d * d;
    }
    return std::sqrt(sumSquares / static_cast<double>(numRows - 1));
  }

  /// The scale the K-forest calibration map states every forest's node scale
  /// against: the family's own latent scale, so that `forest(sd = )` names one
  /// unit of the scale the combined index actually lives on.
  ///
  ///   gaussian - the sample sd of the range-scaled working response, over
  ///              the rows the response model read its range from, and a
  ///              quarter of the window of width one a response with no
  ///              spread there is scaled by
  ///   probit   - 1, the standard normal link's error sd
  ///   logistic - pi/sqrt(3), the logistic distribution's standard deviation
  ///
  /// A latent family's anchor is a CONSTANT rather than a statistic of y. The
  /// empirical alternative - the sample sd of the cold-start working response -
  /// is a base-rate artifact, 2 sqrt(p(1-p)) under probit and twice that under
  /// logistic, so the prior would narrow fivefold between a balanced response
  /// and one at p = 0.01, withdrawing support from the region such data
  /// demands. It also agrees with 1.0 at p = 0.5 up to a Bessel factor, which
  /// is why a balanced fixture cannot see it.
  ///
  /// The logistic constant is the LOGISTIC DISTRIBUTION's sd, not a
  /// property of the augmentation: the engine samples that family through
  /// Polya-Gamma, whose working residual sd at psi = 0 is 2 (omega = 1/4), not
  /// 1.8138. pi/sqrt(3) is the sd of the distribution the log-odds index is
  /// stated against, and is what makes the single-forest default node scale
  /// three of these units in both binary families.
  double latentScaleAnchor(ResponseFamily family) const {
    switch (family) {
    case ResponseFamily::probit: return 1.0;
    case ResponseFamily::logistic: return std::numbers::pi / std::sqrt(3.0);
    // gaussian takes the empirical anchor below; the three families the
    // coupling refuses ahead of the map never arrive. Every enumerator is
    // listed and there is no default arm, so a family added without one must
    // fail the build rather than inherit gaussian's anchor.
    case ResponseFamily::gaussian:
    case ResponseFamily::aft:
    case ResponseFamily::ordinal:
    case ResponseFamily::nbinom:
      break;
    }
    // written as its own call rather than as a factor multiplying a shared
    // value: the map's expressions are bitwise-sensitive to reassociation, and
    // the O(n) scan must not run on a family that does not use it, where a
    // later reader would mistake it for the anchor
    const unsigned char* rows = response_->scaleRows();
    // no rows named with a count of 0 among them is the read falling back to
    // every row, where a 0 is read as 1 (fallbackCounts)
    std::vector<double> liftedCounts;
    const double* counts =
      fallbackCounts(frequencyCounts(), rows == nullptr,
                     data_.numObservations, liftedCounts);
    double sd = counts != nullptr ? countedScaledResponseSd(rows, counts)
              : rows != nullptr  ? scaledResponseSdOver(rows)
                                 : scaledResponseSd();
    // a response with one value over the rows read has no spread, and the
    // response model scales it by a window of width one: the anchor is then
    // what the one forest of a single-forest chain gets on that window, a
    // quarter of it
    return sd > 0.0 ? sd : singleForestDefaultSize();
  }

  /// The response units in one \p anchor, where \p anchor is
  /// latentScaleAnchor's value for the response in force: what a forest's
  /// stated sd is divided by. Under gaussian the anchor is the sd of the
  /// range-scaled response over the rows its range was read from, so the unit
  /// is that times the transform's scale, the sd of the response itself over
  /// those rows; a latent family's index is not rescaled and its unit is the
  /// anchor.
  double derivedForestSdUnit(ResponseFamily family, double anchor) const {
    switch (family) {
    case ResponseFamily::probit:
    case ResponseFamily::logistic:
      return anchor;
    // as latentScaleAnchor: every enumerator listed and no default arm
    case ResponseFamily::gaussian:
    case ResponseFamily::aft:
    case ResponseFamily::ordinal:
    case ResponseFamily::nbinom:
      break;
    }
    return anchor * response_->fitScale();
  }

  /// The rows a numeric column's scale is read from, as rule 3 of the
  /// forest prior has them: a nonzero byte per row, empty for every row.
  struct ScaleRows {
    std::vector<unsigned char> rows;
    bool fellBack = false;  // every row read because too few were in
    bool read = false;
    // under frequency weights the rows' counts, borrowed, read where every
    // row is read in place of the rows in as well, a count of 0 then read as
    // 1 (fallbackCounts); null under precision
    const double* counts = nullptr;
    // counts with each 0 read as 1, where every row is read and one is 0
    std::vector<double> liftedCounts;
    // the counts each row is read at
    const double* countsRead() const {
      return liftedCounts.empty() ? counts : liftedCounts.data();
    }
  };
  /// Under gaussian the rows the response's range was read from, every row
  /// where it read them all; that is a fallback where a row is out and the
  /// rows in hold fewer than two distinct values (dec-B302, dec-B309). Under
  /// probit and logistic, which read no rows of their own, the rows of
  /// positive weight the active-row mask \p spec hands keeps in, every row
  /// where those are fewer than two of more than one, as a leaf covariate
  /// reads them
  /// (Sampler::leafRowsFrom). Under precision nothing reads the weights'
  /// sizes; under frequency every row read is read at its count, with or
  /// without a mask.
  ScaleRows rowsForBasisScale(const AmplitudeSpec& spec, const double* y) const {
    ScaleRows result;
    result.read = true;
    std::size_t n = data_.numObservations;
    switch (spec.family) {
    case ResponseFamily::probit:
    case ResponseFamily::logistic: {
      result.counts = frequencyCounts();
      // a binomial row of no trials is out of the likelihood, as a masked one
      const double* trialCounts =
        trialCounts_.empty() ? nullptr : trialCounts_.data();
      bool weightLeavesOut = false;
      for (std::size_t i = 0; weights_ != nullptr && i < n; ++i)
        weightLeavesOut = weightLeavesOut || !(weights_[i] > 0.0);
      if (spec.activeRows == nullptr && trialCounts == nullptr &&
          !weightLeavesOut)
        return result;
      result.rows.resize(n);
      std::size_t numIn = 0;
      for (std::size_t i = 0; i < n; ++i) {
        result.rows[i] =
          (spec.activeRows == nullptr || spec.activeRows[i] != 0.0) &&
          (trialCounts == nullptr || trialCounts[i] > 0.0) &&
          (weights_ == nullptr || weights_[i] > 0.0);
        numIn += result.rows[i] != 0 ? 1 : 0;
      }
      if (numIn == 0 || (numIn == 1 && n > 1)) {
        result.rows.clear();
        result.fellBack = true;
        fallbackCounts(result.counts, true, n, result.liftedCounts);
      }
      return result;
    }
    // as latentScaleAnchor: every enumerator listed and no default arm
    case ResponseFamily::gaussian:
    case ResponseFamily::aft:
    case ResponseFamily::ordinal:
    case ResponseFamily::nbinom:
      break;
    }
    const unsigned char* rows = response_->scaleRows();
    if (rows != nullptr) {
      result.rows.assign(rows, rows + n);
    } else {
      result.fellBack =
        response_->lacksDistinctRowsIn(IncomingVector::response, y);
    }
    result.counts = frequencyCounts();
    fallbackCounts(result.counts, result.fellBack, n, result.liftedCounts);
    return result;
  }

  /// The counts every scale a creation reads off the rows reads each row at,
  /// the rows in or every row in their place: under a binomial response a
  /// row's trials times its weight under either reading, as the row stands
  /// for that many binary rows; else the user weights where the chain reads
  /// them as frequencies, and null.
  const double* frequencyCounts() const {
    if (!trialCounts_.empty()) return trialCounts_.data();
    return options_.weightsReading == WeightsReading::frequency ? weights_
                                                                : nullptr;
  }

  /// Takes a binomial response's \p trials, borrowed and already handed to the
  /// response, into the per-row counts the read-offs read (frequencyCounts).
  void adoptTrials(const double* trials) {
    options_.trials = nullptr;  // borrowed; held by the response
    trialCounts_.clear();
    if (trials != nullptr)
      composeTrialCounts(trials, weights_, data_.numObservations,
                         trialCounts_);
  }

  /// Variant A block-additive install: confine each whole tree to one
  /// declared group of predictors so the ensemble
  /// is exactly f = sum_G f_G. Build the numBlocks group-membership rows (each
  /// intersected with any base columnMask already on the forest - the BCF-tau
  /// case, so the moderator restriction is never lost), assign trees to groups by
  /// the deterministic contiguous capacity (trees [0, c0) -> group 0, [c0, c0+c1)
  /// -> group 1, ...; NO rng), and point every tree's column mask at its group's
  /// row. A no-op when numBlocks is 0, so the default path is byte-for-byte
  /// unchanged. blockOfColumn[j] < 0 marks a column in no block (masked out).
  static void installBlockMasks(Forest<L, ResidT>& forest,
                                std::size_t numPredictors, std::size_t numBlocks,
                                const std::int32_t* blockOfColumn,
                                const std::size_t* blockTreeCounts) {
    if (numBlocks == 0) return;
    forest.blockOfColumn.assign(blockOfColumn, blockOfColumn + numPredictors);
    forest.blockMasks.assign(numBlocks * numPredictors, 0);
    intersectBlockRows(forest, numPredictors);
    forest.blockOfTree.assign(forest.numTrees, 0);
    std::size_t t = 0;
    for (std::size_t g = 0; g < numBlocks && t < forest.numTrees; ++g)
      for (std::size_t c = 0; c < blockTreeCounts[g] && t < forest.numTrees; ++c)
        forest.blockOfTree[t++] = g;
    for (std::size_t tt = 0; tt < forest.numTrees; ++tt)
      forest.trees[tt].setColumnMask(
        forest.blockMasks.data() + forest.blockOfTree[tt] * numPredictors);
    installBlockScaleFactors(forest, numBlocks);
  }

  /// Gives each of the forest's numBlocks groups 1 / numBlocks of its prior
  /// variance: a group of m_g of the m trees takes the factor
  /// sqrt(m / (numBlocks m_g)) on the forest's leaf scale. The counts are the
  /// trees blockOfTree assigns. Where every group holds the same count each
  /// factor is 1 and none is stored, so the forest takes the unfactored code
  /// throughout. A group assigned no tree has no tree to read its factor and
  /// stores 1.
  static void installBlockScaleFactors(Forest<L, ResidT>& forest,
                                       std::size_t numBlocks) {
    forest.blockScaleFactor.clear();
    std::vector<std::size_t> counts(numBlocks, 0);
    for (std::size_t t = 0; t < forest.numTrees; ++t)
      ++counts[forest.blockOfTree[t]];
    bool equal = true;
    for (std::size_t g = 1; g < numBlocks; ++g) equal &= counts[g] == counts[0];
    if (equal) return;
    const double m = static_cast<double>(forest.numTrees);
    const double numGroups = static_cast<double>(numBlocks);
    forest.blockScaleFactor.assign(numBlocks, 1.0);
    for (std::size_t g = 0; g < numBlocks; ++g)
      if (counts[g] > 0)
        forest.blockScaleFactor[g] =
          std::sqrt(m / (numGroups * static_cast<double>(counts[g])));
  }

  /// Writes every block row as its group's columns intersected with the
  /// forest's columnMask, when it carries one. The rows keep their storage, so
  /// the trees' pointers into them stay valid. Requires blockOfColumn and
  /// blockMasks sized for the forest's groups.
  static void intersectBlockRows(Forest<L, ResidT>& forest,
                                 std::size_t numPredictors) {
    const bool haveBase = !forest.columnMask.empty();
    std::size_t numBlocks = forest.blockMasks.size() / numPredictors;
    for (std::size_t g = 0; g < numBlocks; ++g)
      for (std::size_t j = 0; j < numPredictors; ++j) {
        const bool inGroup = forest.blockOfColumn[j] >= 0 &&
          static_cast<std::size_t>(forest.blockOfColumn[j]) == g;
        const bool baseAllows = !haveBase || forest.columnMask[j] != 0;
        forest.blockMasks[g * numPredictors + j] =
          (inGroup && baseAllows) ? 1 : 0;
      }
  }

  /// Builds the forest's columnMask as its allowedColumns intersected with
  /// the columns \p splitProbabilities gives a positive probability, null
  /// giving every column one. Left empty where that allows every column, so
  /// a forest with no column list and no zero keeps the unrestricted path.
  /// Does not touch the trees; see pointTreesAtColumnMask.
  static void buildColumnMask(Forest<L, ResidT>& forest,
                              std::size_t numPredictors,
                              const double* splitProbabilities) {
    const bool listed = !forest.allowedColumns.empty();
    bool restricts = listed;
    if (splitProbabilities != nullptr)
      for (std::size_t j = 0; j < numPredictors && !restricts; ++j)
        restricts = !(splitProbabilities[j] > 0.0);
    if (!restricts) {
      forest.columnMask.clear();
      return;
    }
    forest.columnMask.assign(numPredictors, 1);
    for (std::size_t j = 0; j < numPredictors; ++j)
      forest.columnMask[j] =
        (!listed || forest.allowedColumns[j] != 0) &&
            (splitProbabilities == nullptr || splitProbabilities[j] > 0.0)
          ? 1 : 0;
  }

  /// Points every tree of the forest at the mask columnMask now implies: its
  /// block row, re-intersected, under blocks, else columnMask itself, or null
  /// where columnMask is empty.
  static void pointTreesAtColumnMask(Forest<L, ResidT>& forest,
                                     std::size_t numPredictors) {
    if (!forest.blockMasks.empty()) {
      intersectBlockRows(forest, numPredictors);
      return;
    }
    const std::uint8_t* mask =
      forest.columnMask.empty() ? nullptr : forest.columnMask.data();
    for (Tree& tree : forest.trees) tree.setColumnMask(mask);
  }

  /// Installs a forest's optional interaction constraint on every tree: a
  /// max-order cap (0 = uncapped) and numPairs borrowed 0-based (a, b)
  /// forbidden pairs. An unset or inactive constraint leaves every tree's
  /// pointer null and the availability path byte-for-byte unchanged.
  static void installInteraction(Forest<L, ResidT>& forest,
                                 std::size_t numPredictors,
                                 std::size_t maxOrder,
                                 const std::size_t* forbiddenPairs,
                                 std::size_t numPairs) {
    if (maxOrder == 0 && numPairs == 0) return;
    forest.interaction = std::make_unique<InteractionConstraint>();
    forest.interaction->build(numPredictors, maxOrder, forbiddenPairs,
                              numPairs);
    if (forest.interaction->active())
      for (std::size_t t = 0; t < forest.numTrees; ++t)
        forest.trees[t].setInteractionConstraint(forest.interaction.get());
    else
      forest.interaction.reset();
  }

  /// A BCF forest, built self-contained so the single-forest constructor
  /// (covered by the draw-for-draw equivalence benchmark) is untouched:
  /// constant leaf, fixed k = 1 (the map's convention), no DART. Its leaf
  /// scale is the map's (mapLeafScale), which the caller sets.
  void buildSpecifiedForest(const ForestStructureSpec& spec) {
    std::size_t n = data_.numObservations;
    forests_.emplace_back();
    Forest<L, ResidT>& forest = forests_.back();
    forest.numTrees = spec.numTrees;
    forest.birthOrDeathProbability = spec.birthOrDeathProbability;
    forest.swapProbability = spec.swapProbability;
    forest.changeProbability = spec.changeProbability;
    forest.perturbProbability = spec.perturbProbability;
    forest.perturbWidth = spec.perturbWidth;
    forest.ruleGibbsProbability = spec.ruleGibbsProbability;
    forest.birthProbability = spec.birthProbability;
    forest.levelGibbs = options_.levelGibbs;
    forest.updateK = false;
    forest.useDart = false;
    forest.k = 1.0;
    forest.treePrior.base = spec.base;
    forest.treePrior.power = spec.power;
    forest.indexBuffer.resize(n * spec.numTrees);
    forest.trees.resize(spec.numTrees);
    for (std::size_t t = 0; t < spec.numTrees; ++t)
      forest.trees[t].initialize(forest.indexBuffer.data() + t * n, n);

    // A restricted forest clears the availability of every unlisted column,
    // installed on its trees exactly as the single-forest ctor does; an empty
    // list leaves the mask empty and the trees unrestricted (the default
    // availability path, byte-for-byte). Only tau carries a list; mu reads the
    // full store.
    if (spec.columns != nullptr && spec.numColumns > 0) {
      forest.columnMask.assign(data_.numPredictors, 0);
      for (std::size_t c = 0; c < spec.numColumns; ++c)
        forest.columnMask[spec.columns[c]] = 1;
      forest.allowedColumns = forest.columnMask;
      for (std::size_t t = 0; t < spec.numTrees; ++t)
        forest.trees[t].setColumnMask(forest.columnMask.data());
    }

    // this forest's optional interaction constraint: mu and tau carry
    // independent caps
    installInteraction(forest, data_.numPredictors, spec.interactionMaxOrder,
                       spec.interactionForbiddenPairs,
                       spec.interactionNumForbiddenPairs);

    // Variant A block-additive constraint (mu / tau independent): the block rows
    // intersect tau's moderator columnMask installed above, so a restricted
    // tau's per-tree mask is group AND moderators. numBlocks 0 leaves it unchanged.
    installBlockMasks(forest, data_.numPredictors, spec.numBlocks,
                      spec.blockOfColumn, spec.blockTreeCounts);

    initForestFitStorage(forest, n);
    forest.totalFits.assign(n, 0.0);
    forest.treeY.resize(n);
  }

  /// One symmetric category forest for a multinomial chain: constant leaf, no
  /// DART, fixed k, leaf scale nodeScale/sqrt(numTrees) (the pi*sqrt(3)/sqrt(2)
  /// anchor), and the spec's column, interaction and block constraints. Every
  /// category forest is identical.
  void buildMultinomialForest(const MultinomialForestSpec& spec,
                              double nodeScale, double k) {
    std::size_t n = data_.numObservations;
    forests_.emplace_back();
    Forest<L, ResidT>& forest = forests_.back();
    forest.numTrees = spec.numTrees;
    forest.birthOrDeathProbability = spec.birthOrDeathProbability;
    forest.swapProbability = spec.swapProbability;
    forest.changeProbability = spec.changeProbability;
    forest.perturbProbability = spec.perturbProbability;
    forest.perturbWidth = spec.perturbWidth;
    forest.ruleGibbsProbability = spec.ruleGibbsProbability;
    forest.birthProbability = spec.birthProbability;
    forest.levelGibbs = options_.levelGibbs;
    forest.updateK = false;
    forest.useDart = false;
    forest.k = k;
    forest.leaf.scale =
      nodeScale / std::sqrt(static_cast<double>(spec.numTrees));
    forest.treePrior.base = spec.base;
    forest.treePrior.power = spec.power;
    forest.indexBuffer.resize(n * spec.numTrees);
    forest.trees.resize(spec.numTrees);
    for (std::size_t t = 0; t < spec.numTrees; ++t)
      forest.trees[t].initialize(forest.indexBuffer.data() + t * n, n);
    // the spec's column list, as buildSpecifiedForest installs one; the block
    // rows below intersect it
    if (spec.columns != nullptr && spec.numColumns > 0) {
      forest.columnMask.assign(data_.numPredictors, 0);
      for (std::size_t c = 0; c < spec.numColumns; ++c)
        forest.columnMask[spec.columns[c]] = 1;
      forest.allowedColumns = forest.columnMask;
      for (std::size_t t = 0; t < spec.numTrees; ++t)
        forest.trees[t].setColumnMask(forest.columnMask.data());
    }
    installInteraction(forest, data_.numPredictors, spec.interactionMaxOrder,
                       spec.interactionForbiddenPairs,
                       spec.interactionNumForbiddenPairs);
    installBlockMasks(forest, data_.numPredictors, spec.numBlocks,
                      spec.blockOfColumn, spec.blockTreeCounts);
    initForestFitStorage(forest, n);
    forest.totalFits.assign(n, 0.0);
    forest.treeY.resize(n);
  }

  /// A single forest reports its own total fits directly; a multi-forest chain
  /// asks the combiner for the blended per-observation location. The null test
  /// stays chain-side so the single-forest path returns a bare pointer with no
  /// virtual call and no copy.
  const double* combinedFits() {
    return combiner_ ? combiner_->combinedFits(forests_)
                     : forests_[0].totalFits.data();
  }

  /// Views of the draw storeSample just settled, one field per channel it
  /// settles - the whole of it, not a selection. A channel this fit does not
  /// carry, and a channel the coupling declares undefined, is handed over as a
  /// NULL pointer rather than the NaN buffer the Results slab keeps, the slab's
  /// shape being part of the caller's returned object while the observer has
  /// only the pointer to read absence from. Every offset reads the same stride
  /// field storeSample's write did, so the two cannot address different slots.
  /// The latents, which no slab holds, are handed over when channels names
  /// them.
  void fillDraw(DrawInfo& draw, const Results& results, size_t sampleNum,
                size_t chainIndex, unsigned int channels) {
    size_t n = data_.numObservations;
    size_t nTest = data_.numTestObservations;
    size_t numLocations = combiner_ ? combiner_->numReportedLocations() : 1;
    size_t numVCForests = results.numVariableCountForests;
    std::size_t reportedIndex = combiner_ ? combiner_->reportedForest() : 0;
    const Forest<L, ResidT>& forest = forests_[reportedIndex];

    draw.chainIndex = chainIndex;
    draw.drawIndex = sampleNum;
    draw.numObservations = n;
    draw.numTestObservations = nTest;
    draw.numPredictors = data_.numPredictors;
    draw.numReportedLocations = numLocations;
    draw.numVariableCountForests = numVCForests;
    draw.numForests = forests_.size();
    draw.numAmplitudes = combiner_ ? combiner_->totalAmplitudes() : 0;
    draw.numOrdinalThresholds = response_->carriesOrdinalThresholds()
      ? response_->numOrdinalThresholds() : 0;

    // a coupling with no test blend to report (BCF, which carries no test
    // treatment vector) or no location the response can score NaN-fills the
    // slab; the observer gets null
    const CarriedChannels carried = carriedChannels();
    auto at = [sampleNum](auto* base, bool present, std::size_t stride,
                          std::size_t natural) {
      using Pointer = decltype(base);
      return (base == nullptr || !present)
        ? static_cast<Pointer>(nullptr)
        : base + sampleNum * Results::strideOr(stride, natural);
    };
    draw.train = at(results.trainingFits, true, results.trainingFitsStride,
                    n * numLocations);
    draw.test = at(results.testFits, carried.test, results.testFitsStride,
                   nTest * numLocations);
    draw.varianceFits = at(results.varianceFits, carried.varianceFits,
                           results.varianceFitsStride, n);
    draw.varianceTestFits =
      at(results.varianceTestFits, carried.varianceTestFits,
         results.varianceTestFitsStride, nTest);
    draw.forestFits = at(results.forestFits, carried.forestReporting,
                         results.forestFitsStride, n * forests_.size());
    draw.glue = at(results.glue, carried.forestReporting, results.glueStride,
                   combiner_ ? combiner_->totalAmplitudes() : 0);
    draw.splitProbabilities =
      at(results.splitProbabilities, carried.splitProbabilities,
         results.splitProbabilitiesStride, data_.numPredictors);
    draw.logLikelihood = at(results.logLikelihood, carried.logLikelihood,
                            results.logLikelihoodStride, n);
    draw.ordinalThresholds =
      at(results.ordinalThresholds, carried.ordinalThresholds,
         results.ordinalThresholdsStride, response_->numOrdinalThresholds());
    // forest-major within the draw, at the count Sampler::run clamped: one
    // slab for a single-forest model, K for multinomial and for a multi-forest
    // amplitude model
    draw.varcount = at(results.variableCounts, true,
                       results.variableCountsStride,
                       numVCForests * data_.numPredictors);

    // the scalars come from the state the sweep settled rather than from the
    // slabs, so they are readable whether or not the caller kept the channel;
    // a variance forest leaves no single residual scale to report
    draw.sigma =
      varianceForest_ ? std::numeric_limits<double>::quiet_NaN() : sigma();
    draw.k = sharers_.empty() ? forest.k : forests_[sharers_.front()].k;
    draw.shape = response_->carriesShape()
      ? response_->shape() : std::numeric_limits<double>::quiet_NaN();
    draw.residualDf = response_->carriesResidualDf()
      ? response_->residualDf() : std::numeric_limits<double>::quiet_NaN();
    // the chain's own buffer rather than a slab, so the observer's naming
    // alone decides it
    draw.latents =
      (channels & drawLatents) != 0 ? response_->latents() : nullptr;
  }

  void storeSample(Results& results, size_t sampleNum) {
    // the scalar channels (k, variable counts, split probabilities) and the
    // single-forest fit paths address the reported forest; the combiner names
    // it (BCF: the prognostic mu, forest 0), a single-forest chain is forest 0
    std::size_t reportedIndex = combiner_ ? combiner_->reportedForest() : 0;
    Forest<L, ResidT>& forest = forests_[reportedIndex];
    size_t n = data_.numObservations;
    double scale = response_->fitScale();
    double shift = response_->fitShift();

    // a variance forest owns the residual scale row by row, so there is no
    // single sigma to record
    if (results.sigma != nullptr)
      results.sigma[sampleNum] =
        varianceForest_ ? std::numeric_limits<double>::quiet_NaN() : sigma();

    // a model whose forests share one total records the group's k
    if (results.k != nullptr)
      results.k[sampleNum] =
        sharers_.empty() ? forest.k : forests_[sharers_.front()].k;

    // heteroscedastic: the variance surface s^2(x) on the original scale (the
    // working product times sigmaScale^2), train and test, its own channel
    if (varianceForest_) {
      double varScale = varianceScale();
      const VarianceForest& vf = *varianceForest_;
      if (results.varianceFits != nullptr) {
        double* out = results.varianceFits +
          sampleNum * Results::strideOr(results.varianceFitsStride, n);
        for (size_t i = 0; i < n; ++i) out[i] = varScale * vf.combinedVariance[i];
      }
      if (results.varianceTestFits != nullptr && data_.numTestObservations > 0) {
        size_t nTest = data_.numTestObservations;
        double* out = results.varianceTestFits +
          sampleNum * Results::strideOr(results.varianceTestFitsStride, nTest);
        for (size_t i = 0; i < nTest; ++i)
          out[i] = varScale * vf.combinedVarianceTest[i];
      }
    }

    // the combined output carries one per-observation channel per reported
    // location (one everywhere but a multi-location combiner); the writes stride
    // location-major within a sample so L = 1 is the exact current byte layout
    size_t numLocations = combiner_ ? combiner_->numReportedLocations() : 1;

    // checkSweep formed the training fits (formReportedFits) against the
    // post-glue scalars this sweep settled on, after every value they read
    // was drawn
    if (results.trainingFits != nullptr)
      std::memcpy(results.trainingFits +
                    sampleNum * Results::strideOr(results.trainingFitsStride,
                                                  n * numLocations),
                  reportedFits_.data(), n * numLocations * sizeof(double));

    if (results.testFits != nullptr && data_.numTestObservations > 0) {
      size_t nTest = data_.numTestObservations;
      double* out = results.testFits +
        sampleNum * Results::strideOr(results.testFitsStride,
                                      nTest * numLocations);
      if (combiner_ && !combiner_->testFitsAreDefined()) {
        // A BCF test blend a * mu + b_z * tau is ill-defined here: the API
        // carries no test treatment vector, so only the bare prognostic
        // forest could be recorded, which silently misreports the fit.
        // Flag the channel as unusable; BCF consumers recombine per forest
        // via forestTotalFits + the amplitudes.
        for (size_t i = 0; i < nTest * numLocations; ++i)
          out[i] = std::numeric_limits<double>::quiet_NaN();
      } else {
        // A single forest (or single-location combiner) reports its own test
        // fits directly; a multi-location combiner (multinomial) asks it to
        // blend the K forests' totalTestFits into the K softmax test
        // probabilities. The level-centering grand shift is common to all K
        // forests and absent from totalTestFits, but softmax invariance to a
        // common shift makes the blend correct without it (afterCombine
        // leaves totalTestFits untouched). At L = 1 testSrc is the bare
        // totalTestFits and the write is byte-identical.
        const double* testSrc = (combiner_ && numLocations > 1)
          ? combiner_->combinedTestFits(forests_)
          : forest.totalTestFits.data();
        for (size_t loc = 0; loc < numLocations; ++loc) {
          double* dst = out + loc * nTest;
          for (size_t i = 0; i < nTest; ++i)
            dst[i] = scale * testSrc[loc * nTest + i] + shift;
          if (data_.testOffset != nullptr)
            misc_addVectorsInPlace(data_.testOffset, nTest, dst);
        }
      }
    }

    // per-forest reporting, for a coupling that defines it (BCF): each forest's
    // own internal-scale function values, forest-major within a sample, and the
    // scalars that recombine them. Both are reads of state this sweep already
    // settled on - the same values forestTotalFits and amplitudes hand a caller
    // that drives one sweep at a time - so the channels consume no rng and
    // mutate no state.
    if (combiner_ && combiner_->forestReportingIsDefined()) {
      if (results.forestFits != nullptr) {
        double* out = results.forestFits +
          sampleNum * Results::strideOr(results.forestFitsStride,
                                        n * forests_.size());
        for (std::size_t f = 0; f < forests_.size(); ++f)
          std::memcpy(out + f * n, forests_[f].totalFits.data(),
                      n * sizeof(double));
      }
      if (results.glue != nullptr)
        combiner_->amplitudes(
          results.glue +
          sampleNum * Results::strideOr(results.glueStride,
                                        combiner_->totalAmplitudes()));
    }

    if (results.variableCounts != nullptr) {
      // one varcount slab per DECLARED forest, forest-major within a sample, so
      // count 1 is the exact single-slab byte layout and slot j takes forest
      // variableCountForest(j) - the reported (prognostic) forest at j = 0 for
      // every coupling, each category's own forest for multinomial, each
      // forest's own for a multi-forest amplitude model. The count is the
      // CALLER's, not the combiner's: it is what sized the buffer and what
      // Sampler::run strides per chain by, and Sampler::run has already clamped
      // it to the combiner's count.
      std::size_t numVCForests = results.numVariableCountForests;
      std::uint32_t* out = results.variableCounts +
        sampleNum * Results::strideOr(results.variableCountsStride,
                                      numVCForests * data_.numPredictors);
      for (std::size_t j = 0; j < numVCForests; ++j) {
        std::size_t f =
          combiner_ ? combiner_->variableCountForest(j) : reportedIndex;
        forestVariableCounts(f, out + j * data_.numPredictors);
      }
    }

    if (results.splitProbabilities != nullptr && forest.useDart) {
      double* out = results.splitProbabilities +
        sampleNum * Results::strideOr(results.splitProbabilitiesStride,
                                      data_.numPredictors);
      std::memcpy(out, forest.dart.probabilities.data(),
                  data_.numPredictors * sizeof(double));
    }

    // the K-1 ordinal thresholds, aligned with this sweep's latent draw; the
    // marginal cutpoint MH ran inside refreshLatents before this store, so
    // gamma is the accepted value the drawn latents are consistent with
    if (results.ordinalThresholds != nullptr &&
        response_->carriesOrdinalThresholds()) {
      std::size_t numOrdinalThresholds = response_->numOrdinalThresholds();
      std::memcpy(results.ordinalThresholds +
                    sampleNum * Results::strideOr(
                                  results.ordinalThresholdsStride,
                                  numOrdinalThresholds),
                  response_->ordinalThresholds(),
                  numOrdinalThresholds * sizeof(double));
    }

    // the shape r this draw is conditioned on, the count analog of sigma;
    // the grid draw ran inside refreshLatents before this store, so r is the
    // value the recorded latents and fits are consistent with
    if (results.shape != nullptr && response_->carriesShape())
      results.shape[sampleNum] = response_->shape();

    // the residual df nu this draw is conditioned on, the t analog of the
    // shape r; the grid draw ran inside refreshLatents before this store,
    // so nu is the value the recorded latents and fits are consistent with
    if (results.residualDf != nullptr && response_->carriesResidualDf())
      results.residualDf[sampleNum] = response_->residualDf();

    if (results.logLikelihood != nullptr) {
      double* out = results.logLikelihood +
        sampleNum * Results::strideOr(results.logLikelihoodStride, n);
      if (combiner_ && !combiner_->logLikelihoodIsDefined()) {
        // The BCF per-observation location blends two forests through the
        // glue coefficients, which the response model cannot see; scoring
        // forest 0 alone would misreport it. NaN-flag as testFits does.
        for (size_t i = 0; i < n; ++i)
          out[i] = std::numeric_limits<double>::quiet_NaN();
      } else {
        response_->computeLogLikelihood(forest.totalFits.data(), sigma_, n,
                                        out);
      }
    }
  }

  SamplerOptions options_;
  const ColumnStore& data_;
  // user weights, held only to forward to the response model; the engine's
  // per-iteration precisions come from response_->workingWeights()
  const double* weights_;
  // a binomial response's trials times the weights (1 absent), the counts
  // its read-offs read (frequencyCounts); empty for every other response
  std::vector<double> trialCounts_;
  ext_rng* rng_;

  std::unique_ptr<ResponseModel> response_;
  ResponseFamily family_ = ResponseFamily::gaussian;
  bool sigmaIsFixed_ = false;
  double sigma_ = 1.0;
  // the training fits as the sweep's draw reports them (formReportedFits),
  // formed by every sweep's check and copied by storeSample; scratch, not
  // state
  std::vector<double> reportedFits_;

  // one-or-more forests (size 1 for every non-BCF sampler); the sweep,
  // mutation fan-out, and prediction loop over them
  std::vector<Forest<L, ResidT>> forests_;

  // the multi-forest coupling (BCF today); null for every single-forest
  // sampler, so the sweep, reporting, and state paths collapse to the direct
  // forest-0 path when so and pay no virtual call
  std::unique_ptr<ForestCombiner<L, ResidT>> combiner_;
  // the run's cancel function, null outside a run; armRefreshCancel hands it
  // to the response and the combiner for the sweep's own draws alone
  const std::function<bool()>* refreshCancel_ = nullptr;
  // keptDrawsThisRun's count, which Sampler::run reads to drop the slots a
  // stopped run overwrote
  size_t keptDrawsThisRun_ = 0;
  // moved on from undrawn by the first augmentation draw and to changed by a
  // row marked since the last one; state, installed by continueLatents
  LatentHistory latentHistory_ = LatentHistory::undrawn;
  // whether this chain has itself finished an augmentation draw, whatever the
  // history an installed state gave it: until then an install goes on from its
  // state, however many there are. Not state
  bool hasDrawnLatents_ = false;
  // the sampling sweeps this chain has finished since it was built or its
  // state set, which the sweep check's report counts by; diagnostic only, so
  // no state carries it
  size_t sweepCount_ = 0;
  // whether a sweep of the current run left a forest's k with no finite draw
  // with leaves counted (drawForestK), and that forest's prior df; cleared by
  // Sampler::run, written and read on the chain's own thread or after the join
  bool kDiverged_ = false;
  double kDivergedDf_ = 0.0;
  // the tree a sweep is moving and drawing, or a grow, a prior draw, an
  // install or a re-route is building, noTreeInFlight outside that stretch;
  // settleAfterAllocationFailure reads it
  static constexpr size_t noTreeInFlight = static_cast<size_t>(-1);
  size_t forestInFlight_ = 0, treeInFlight_ = noTreeInFlight;
  // whether the tree in flight was reset to be regrown, installed or
  // re-routed, which the settle then leaves a single leaf; and the variance
  // tree a prior draw, an install or a re-route is building
  bool treeInFlightRegrown_ = false;
  size_t varianceTreeInFlight_ = noTreeInFlight;
  // whether every tree after the one in flight, mean or variance, is one a
  // rebuild of them all, in order, had not reached
  bool restUnreached_ = false;

  // One map forest: what it states, what it multiplies, a numeric column's
  // scale (NaN where none is held) with whether it was read from every row,
  // and the entry the map resolved it into, which setForestMapSd resolves
  // again.
  struct MapForest {
    ForestStatement statement;
    ForestKind kind = ForestKind::none;
    double basisScale = std::numeric_limits<double>::quiet_NaN();
    bool basisScaleFromAllRows = false;
    ForestMapEntry entry;
    // a lone sharer at a held k of the default, carried on the map's entry
    bool heldAtDefaultK = false;
  };
  // empty off the K-forest constructor, which is the guard every reader and
  // writer of the map takes
  std::vector<MapForest> forestMap_;
  // the forests sharing one total (forestSharers), in index order, which is
  // the guard every sharer path takes; empty where none does and where a lone
  // one keeps the map's held entry
  std::vector<std::size_t> sharers_;
  // a combining chain's location split by gatherSharedOrbitFits into the
  // sharers' summed fit and the rest; scratch, rewritten by every move along
  // the orbit that reads it
  std::vector<double> orbitFits_, orbitOthers_;
  // what the collapsed move and the augmentation draw that completes it
  // change, as keepCollapsedUndo found them: per orbit forest, in
  // orbitForests order, every tree's leaves, totalFits, the accumulated
  // factor and k; and the latents with their row marks. Written by every
  // collapsed move; read only by undoCollapsedRescale
  struct CollapsedUndo {
    std::vector<double> leaves, totalFits, totalFitsScales, ks, latents;
    std::vector<std::uint8_t> rowMarks;
  } collapsedUndo_;
  // the map's anchor s, and the response units in one s, which a stated sd is
  // divided by; both are creation's and no mutation moves either
  double nodeScaleAnchor_ = 1.0;
  double forestSdUnit_ = std::numeric_limits<double>::quiet_NaN();

  // caller-supplied per-forest observation weights, one BORROWED pointer per
  // forest (null = none). Left EMPTY until the first install, which is the
  // pass-through gate every configuration that installs none takes. The scratch
  // holds the composed precisions of whichever forest is being formed, so one
  // buffer serves them all: nothing reads a forest's precisions past its own
  // tree loop.
  std::vector<const double*> forestWeights_;
  std::vector<double> forestWeightScratch_;

  // heteroscedastic variance forest; null for every homoscedastic sampler,
  // so its sweep and the weight division are
  // branched out and the mean path is byte-identical. meanWeights_ is the mean
  // forest's per-sweep divided precisions user_w_i / s^2(x_i), sized only when
  // the variance forest is built.
  std::unique_ptr<VarianceForest> varianceForest_;
  std::vector<double> meanWeights_;
  // The residual prior the scale leaf is calibrated from, on the ORIGINAL
  // response scale: creation's triple until setModel replaces it. Retained
  // because the calibration is stated on the WORKING scale, so every path that
  // re-anchors the response transform has to re-derive it rather than rescale
  // the old one. Unset (and unread) off a variance forest.
  double varianceSigmaEstimate_ = 0.0, varianceSigmaDf_ = 0.0,
         varianceSigmaRawScale_ = 0.0;

  // Persistent pool for parallel test-fit routing, sized to this chain's
  // share of the thread budget; created lazily, never below the cutoff. The
  // forests borrow it through routeTestRows.
  misc_mt_manager_t testFitPool_ = nullptr;

  // Node-indexed scatter-add accumulator for the fused roll, fusedSuffstatBanks
  // copies laid out bank-major, doubled for a weighted pass, which banks sum w
  // in the upper half. Sized per tree (a handful of nodes), so it
  // stays L1-resident; it grows to the largest tree this chain has swept and
  // then stops reallocating. Chain-owned mutable scratch: it is safe only
  // because a chain's sweep is sequential, and any future in-chain parallelism
  // has to privatize it.
  std::vector<double> fusedAcc_;
  // Level-fiber scratch, one entry per tree of whichever forest is being
  // shifted: the per-tree conditional variance v_t (zero marks a tree that
  // declined, which is what the projection and the apply pass skip on) and
  // the per-tree mean m_t, then the unconstrained draw X_t. Chain-owned so
  // neither level move allocates once sized: the zero-sum step after its
  // first sweep, the shared move after prepareSharedLevelShift.
  std::vector<double> levelVariance_, levelDraw_;
  // Whether each forest's structural mixture proposes nothing, refreshed once
  // per sweep before the level step. Chain-owned so the sweep allocates
  // nothing after the first one; a mixture is mutable between sweeps, so this
  // is state of the sweep rather than of the chain.
  std::vector<unsigned char> structureFrozenByForest_;
#ifndef NDEBUG
  // The debug cache check's scale: per forest, the running maximum of
  // max_i |forestY_i| over every sweep this chain has taken.
  std::vector<double> forestResponseScale_;
#endif
  // Diagnostic only, never read by the sampler: how many (tree, sweep) bodies
  // took the fused pass. Every eligibility clause is otherwise a silent
  // decline, which would let a refactor give back the gather unnoticed.
  size_t fusedSuffstatRuns_ = 0;
};

}  // namespace bartcore

#endif  // BARTCORE_CHAIN_HPP
