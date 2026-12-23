#ifndef BARTCORE_FACADE_HPP
#define BARTCORE_FACADE_HPP

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <type_traits>
#include <vector>

#include "chain.hpp"

namespace bartcore {

/// Outcome of a transactional predictor change. invalidCutPoints reports a
/// quantile-mode cut refresh whose new column would induce fewer cuts than
/// existing splits require; unlike the pre-1.0 engine, which errored midway
/// through installation, nothing has been modified.
enum class PredictorUpdateResult { accepted, rolledBack, invalidCutPoints };

/// Outcome of a response or offset swap. scaleKept: the swap asked for the
/// response transform to be re-derived while a row was out of the likelihood
/// and the rows in held fewer than two distinct values of what it is derived
/// from, so the transform in force was kept and the swap made as with
/// updateScale false. Nothing is raised: the caller decides what to say.
enum class ResponseUpdateResult { accepted, scaleKept };

/// Outcome of a basis install that takes a numeric forest's default scale
/// again from the column it installs (Sampler::setForestBasisRescaled).
/// refused: nothing was installed and no prior moved. rescaled: the column
/// was installed and the forest's default restated from its scale.
/// keptTooFewRows, keptConstant and keptTotalAtMostOne: the column was
/// installed and the scale in force kept, fewer than two rows being in the
/// likelihood, the column having no scale over the rows in
/// (basisColumnScale), or, under frequency weights, the counts over the rows
/// in totaling at most 1 (BasisScaleError::totalAtMostOne). Nothing is raised:
/// the caller decides what to say.
enum class BasisRescaleResult : std::uint8_t {
  refused,
  rescaled,
  keptTooFewRows,
  keptConstant,
  keptTotalAtMostOne
};

/// A whole sampler's serializable state: per-chain states, the cut grid they
/// were read on, the saved-tree write position, and the draw count that
/// position is read against.
struct SamplerStateData {
  std::vector<ChainStateData> chains;
  /// The store's cut points when the state was read, an empty vector per
  /// column that splits by subset: the grid every live threshold of the
  /// chains is a point of. A record of where the trees were stored, which an
  /// install compares with the store's grid or, asked to adopt it, makes the
  /// store's (Sampler::setState).
  std::vector<std::vector<double>> cutPoints;
  /// That grid's weights (ColumnStore::cutMass), empty per unweighted column;
  /// the whole vector empty where none is weighted, as a state stored without
  /// weights reads. Written to the store only by an install that adopts the
  /// grid.
  std::vector<std::vector<double>> cutMass;
  size_t currentSampleNum = 0;
  /// Recorded draws the store retains, capped at its capacity. Required: it
  /// cannot be inferred from the buffer, whose unwritten slots hold zero-leaf
  /// trees that read as legitimate draws.
  size_t recordedDraws = 0;
  /// A byte per predictor: whether the column could hold a missing value when
  /// the state was read (ColumnStore::hasMissing), whatever it then held.
  /// Empty where the state carries no record, which does not say that none
  /// could.
  std::vector<std::uint8_t> missingColumns;
};

/// What a warm start (installForests) did: ok for a donor installed, declined
/// for one an unforced call did not install because a tree or a leaf value
/// would have had to change, and otherwise why it was refused. A single donor
/// forest can seed several chains, so the donor's chain count need not match.
/// gridMismatch: another number of columns, a column that splits by subset on
/// one side only, a donor grid that repeats a point, or, on a column the
/// store holds as an ordered factor, a donor grid other than the store's.
/// rebuildFailed: a donor tree does not build, on the grid the donor records
/// or on the store's; found on scratch before anything is written, and
/// undone where an install fails all the same. leafKindMismatch: gp leaves
/// on one side only; leafRowsMismatch: gp leaves fit to another number of
/// rows; leafBlockMismatch: a tree's leaf block not of the size the donor's
/// own leaves give; valueMismatch: a sigma, k, DART weight or concentration,
/// or response transform no chain could run from
/// (Chain::drawnScalarsAreValid), refused with and without force.
enum class WarmStartResult {
  ok, declined, shapeMismatch, gridMismatch, varianceMismatch,
  varianceSlotMismatch, rebuildFailed, leafKindMismatch, leafRowsMismatch,
  leafBlockMismatch, valueMismatch
};

/// A warm-start donor's leaves as its own blocks give them: constant with
/// none, linear with numCovariates slopes a leaf, gp with numObservations
/// fits a tree.
struct DonorLeafShape {
  enum class Kind { constant, linear, gp } kind = Kind::constant;
  std::size_t numCovariates = 0, numObservations = 0;
};

/// What a warm start's caller did to put a donor's trees on this sampler's
/// columns, which a donor read as it stands lacks: the splits it could not
/// place are unplacedVariable in the trees, and the rest is said here.
/// unseenCategories holds, by predictor, this store's codes of an unordered
/// factor's levels the donor never had, ascending, whose sides are drawn
/// (drawFlatMissingDirections). slopesLeftBehind: a linear donor's slopes on
/// covariates this sampler lacks were left out of the blocks given;
/// slopesStartedAtZero: this sampler's covariates the donor lacks hold 0.
struct DonorRelabeling {
  UnseenCategories unseenCategories;
  bool slopesLeftBehind = false, slopesStartedAtZero = false;
};

/// What a warm start installed, filled by installForests for a donor that
/// went in: a chain's counts for its mean forests and for its variance
/// forest, and the two ways the leaves it holds are not the donor's -
/// function fits started at 0 for a donor recorded on other cut points, and
/// a linear donor's slopes left behind. An install is altered exactly when a
/// count names a change or one of those is up. The rest say
/// what the donor is read as and change nothing of it: slopes of 0 under a
/// constant donor, and DART or a variance forest on one side only, the
/// sampler's own started as a new fit's or the donor's left behind.
struct WarmStartReport {
  std::vector<WarmStartTreeCounts> mean, variance;
  bool fitsCold = false, slopesLeftBehind = false;
  bool slopesStartedAtZero = false, dartStartedFresh = false,
       dartLeftBehind = false, varianceStartedFresh = false,
       varianceLeftBehind = false;
  bool changed() const {
    bool any = fitsCold || slopesLeftBehind;
    for (const WarmStartTreeCounts& counts : mean) any = any || counts.changed();
    for (const WarmStartTreeCounts& counts : variance)
      any = any || counts.changed();
    return any;
  }
};

/// A sequential per-observation predictor update: stage one observation's
/// leaf moves, test that no leaf empties, then commit or skip, with a single
/// fits rebuild at the end. Type-erased so several samplers sharing an
/// index-aligned column can be swept jointly, committing all-or-none.
class PredictorUpdateSession {
public:
  virtual ~PredictorUpdateSession() = default;
  /// Stages observation i's leaf moves against the running occupancy counts;
  /// true unless some tree's leaf would be left empty or, the value being the
  /// column's first missing one, some monotone tree's leaf values would be
  /// left out of order. A first missing value is judged with the column's
  /// rules holding the directions its arrival draws; they stay on, with the
  /// column's flag, only if the observation is then committed, and are taken
  /// back, generators included, by the next call here or by finalize
  /// otherwise. A false stages nothing the caller has to undo.
  virtual bool observationWouldRemainValid(size_t i) = 0;
  /// Installs observation i's staged value and occupancy moves.
  virtual void commitObservation(size_t i) = 0;
  /// Re-routes all observations and rebuilds fits. The sequential guard
  /// admits no empty leaf and no tree out of order, so false is an internal
  /// invariant violation.
  virtual bool finalize() = 0;
};

/// Sampler::setState's adoptCapacity default: judge a state's saved trees
/// against the live store and leave its capacity alone.
inline constexpr std::size_t keepStoreCapacity = static_cast<std::size_t>(-1);

/// The forest index Sampler::setForestTreePrior reads as the variance forest.
inline constexpr std::size_t varianceForestIndex =
  static_cast<std::size_t>(-1);

/// Every nullary count and capability of a sampler in one by-value POD, so a
/// new one costs a field and a fill line rather than a declaration, a forward,
/// and an override. Read through SamplerBase::shape(), which fills it on
/// demand: a cached copy would go stale behind any mutator.
///
/// Live state (the rng, the data store, sigma, the latents, the current sample
/// number, the fit scale) stays on its own accessor; only quantities fixed
/// between mutations belong here.
struct SamplerShape {
  std::size_t numObservations;
  std::size_t numPredictors;
  std::size_t numTestObservations;
  std::size_t numChains;
  std::size_t numThreads;
  std::size_t numTrees;
  /// Forest count: 1 for single-forest samplers, 2 for BCF (prognostic +
  /// treatment), K for a K-category multinomial.
  std::size_t numForests;
  /// The leaf covariate designation (linear and GP leaves); 0/null for
  /// scalar leaf models. The columns are borrowed from the leaf model and
  /// stay valid for the sampler's lifetime.
  std::size_t numLeafCovariates;
  const std::size_t* leafCovariateColumns;
  /// Per-observation channels the recorded fits carry: 1 for every additive
  /// model (BCF included), more for a multi-location combiner. The run bridge
  /// reads it to size trainingFits/testFits; internal, invisible to dbarts.h.
  std::size_t numReportedLocations;
  /// Per-sample forests the recorded variable-count channel carries: 1 for
  /// every additive model (BCF included), numCategories for multinomial. The
  /// run bridge reads it to size the varcount array; internal, invisible to
  /// dbarts.h.
  std::size_t numVariableCountForests;
  /// Amplitude coordinates the forests carry in total, sum_f q_f: 0 for a
  /// coupling carrying none (and every single-forest sampler), 3 for bcf's
  /// K = 2, q = (1, 2). RAGGED, so this is a total and not a layout - the run
  /// bridge sizes the glue channel by it, and numForestAmplitudes reads the
  /// per-forest widths. Internal, invisible to dbarts.h.
  std::size_t numAmplitudes;
  /// Per-sample thresholds the recorded threshold channel carries: 0 for every
  /// family but ordinal (K-1). The run bridge reads it to size and name the
  /// "thresholds" channel, present only when nonzero; internal, invisible to
  /// dbarts.h.
  std::size_t numOrdinalThresholds;
  /// Whether an nbinom shape is drawn on its grid rather than fixed, so that
  /// the grid's largest point bounds it; internal, invisible to dbarts.h.
  bool drawsShape;
  /// Saved samples the tree store holds, 0 when keepTrees is off.
  std::size_t savedTreeCapacity;
  /// Recorded draws the store retains, capped at savedTreeCapacity and 0
  /// before the first recorded run. The extent of every saved-tree read, and
  /// the range its draw indices are checked against; internal, though
  /// dbarts_sampler_numSavedSamples reports it.
  std::size_t numSavedDraws;
  /// Which kind of response; facts() holds what is fixed for it.
  ResponseKind responseKind;
  const ResponseFacts& facts() const { return responseFacts(responseKind); }
  /// The leaf model the forests carry, which qualifies what the calibration
  /// surface's reported prior sd means (equality for the constant leaf, a
  /// stated bound otherwise). A property of the sampler's type.
  LeafModelKind leafModel;
  /// The monotone leaf's directions (numPredictors, borrowed for the
  /// sampler's lifetime) and prior (MonotonePrior), fixed at creation; null
  /// and 0 on every other leaf model.
  const std::int8_t* monotoneDirections;
  std::uint8_t monotonePrior;
  /// Whether a heteroscedastic variance forest is present; the s^2(x)
  /// channels of run and predictVariance gate on it.
  bool hasVarianceForest;
  /// True for function-valued (GP) leaf models, whose state and reporting
  /// layouts differ from the vector-parameter ones.
  bool usesFunctionLeaves;
  bool kIsSampled;
  bool usesDart;
  /// Whether the forest coupling permits the response-side conduit -
  /// setResponse and setOffset at updateScale = false, and setWeights; false
  /// off any combiner, and the coupling's own answer otherwise, at every
  /// response family it was built with. The bridge gates its multi-forest
  /// refusals on it.
  bool supportsResponseMutation;
  /// Whether the forest coupling admits a caller-supplied per-forest,
  /// per-observation weight (BCF alone today). Derived from the same predicate
  /// Chain::setForestWeights refuses on, so the bridge's capability probe and
  /// the engine's refusal cannot disagree. Internal, invisible to dbarts.h.
  bool supportsForestWeights;
  /// Whether the forest coupling owns a count-matrix response that setCounts
  /// can replace (the multinomial softmax alone today). The category count K
  /// rides numReportedLocations, which already is K for that coupling and 1 for
  /// every additive model, so the bridge reads the pair rather than a second
  /// name for the same number.
  bool supportsCountsMutation;
  /// Whether the response is a binomial one, successes out of per-row trials
  /// (logistic built with SamplerOptions::trials), which setBinomialCounts
  /// replaces. Internal, invisible to dbarts.h.
  bool holdsTrials;
  /// Whether the recorded test-fit channel carries a defined value: false only
  /// for BCF (no test treatment vector to blend off-sample). The bridge's
  /// test-surface refusal gates on it, so multinomial and single-forest
  /// samplers are allowed while BCF stays refused. Internal, invisible to
  /// dbarts.h.
  bool testFitsAreDefined;
  /// Whether the recorded per-forest fits and glue channels carry defined
  /// values: true only for a coupling that composes its forests through scalar
  /// glue (BCF today), so a run over any other model allocates neither. The run
  /// bridge reads it to decide whether the two channels exist; internal,
  /// invisible to dbarts.h.
  bool forestReportingIsDefined;
};

// Bridge entry points longjmp out of Rf_error past every destructor, so no
// shape field may own storage.
static_assert(std::is_trivially_destructible_v<SamplerShape>,
              "SamplerShape must not own storage: Rf_error skips its dtor");

/// The type-erased boundary for hosts (the R bridge), which Sampler<L, ResidT>
/// implements: all type information is resolved once, in the factory; every
/// later call is one virtual hop into fully typed code.
///
/// No virtual here carries a default argument, which would bind from the static
/// type of the caller. The shorter spellings of a call are non-virtual
/// overloads that state what they leave out.
class SamplerBase {
public:
  virtual ~SamplerBase() = default;

  /// The sampler's counts and capabilities, assembled on every call. Fetch it
  /// once at the top of an entry point rather than per use.
  virtual SamplerShape shape() const = 0;

  virtual bool run(std::size_t numBurnIn, std::size_t numSamples,
                   Results& results,
                   const std::function<bool()>& pollInterrupt,
                   const SweepHook& onSweep, const DrawHook& onDraw,
                   bool* stoppedByCallback) = 0;
  /// A run nothing interrupts, watches or conditions but what is named.
  bool run(std::size_t numBurnIn, std::size_t numSamples, Results& results,
           const std::function<bool()>& pollInterrupt = {},
           const SweepHook& onSweep = SweepHook(),
           const DrawHook& onDraw = DrawHook()) {
    return run(numBurnIn, numSamples, results, pollInterrupt, onSweep, onDraw,
               nullptr);
  }
  /// Whether a run is in flight (Sampler::isRunning).
  virtual bool isRunning() const = 0;
  /// The two response-side swaps report whether a transform they were asked
  /// to re-derive was kept instead (ResponseUpdateResult).
  virtual ResponseUpdateResult setOffset(const double* offset,
                                         bool updateScale) = 0;
  virtual ResponseUpdateResult setResponse(const double* y,
                                           bool updateScale) = 0;
  /// Whether a chain holds an offset its sweep hook wrote
  /// (Sampler::chainsHoldOwnOffsets).
  virtual bool chainsHoldOwnOffsets() const = 0;
  /// Puts every chain back on the sampler-wide offset
  /// (Sampler::restoreSharedOffset).
  virtual void restoreSharedOffset() = 0;
  /// The sampler-wide offset in force, borrowed, null for none, whatever
  /// offset of its own a chain holds (Sampler::offset).
  virtual const double* offset() const = 0;
  virtual void setWeights(const double* weights) = 0;
  /// The case weights in force, borrowed, null for none.
  virtual const double* weights() const = 0;
  /// Install a new per-observation right-censoring status (1 an event, 0 a
  /// right-censored observation), length numObservations, on a family that
  /// carries one; every other family drops it, the host having refused it by
  /// family first. Nothing is drawn and no fit moves: call it BEFORE
  /// setResponse, whose rebuild then serves the pair once, and whose memcpy
  /// supersedes the rebuilt bounds when the response moves too. The values are
  /// read, not retained.
  virtual void setSurvivalStatus(const double* status) = 0;
  virtual void setSigma(double sigmaOriginalScale) = 0;
  /// Build the typed test store from a borrowed predictor view against the
  /// training cut grid, owning its raw. Returns false without touching the
  /// test store when a designated leaf covariate column would be CSC-backed.
  virtual bool setTestData(const PredictorSource& source) = 0;
  /// Dense convenience spelling (the dbarts.h shape): a plain column-major
  /// test matrix. Every column is dense, so the CSC-backed leaf-covariate
  /// refusal cannot fire.
  void setTestPredictors(const double* x_test,
                         std::size_t numTestObservations) {
    setTestData(densePredictorSource(x_test, numTestObservations,
                                     data().numPredictors));
  }
  virtual void setTestOffset(const double* testOffset) = 0;
  /// Replace the whole data set, deriving, keeping or taking the supplied
  /// grid, leaf standardization and transform as \p replacement says.
  /// Returns false without touching the sampler when a factor cell on either
  /// side is not a level code of its column's table; both sides are checked
  /// before anything moves.
  [[nodiscard]] virtual bool setData(
    const double* x, const double* y, std::size_t numObservations,
    const double* weights, const double* offset, const double* x_test,
    std::size_t numTestObservations, const double* testOffset,
    const DataReplacement& replacement) = 0;
  /// A replacement that derives everything again, as a creation would.
  [[nodiscard]] bool setData(const double* x, const double* y,
                             std::size_t numObservations,
                             const double* weights, const double* offset,
                             const double* x_test,
                             std::size_t numTestObservations,
                             const double* testOffset = nullptr) {
    return setData(x, y, numObservations, weights, offset, x_test,
                   numTestObservations, testOffset, DataReplacement{});
  }
  /// Derive the leaf covariate standardization again over the covariates in
  /// force at the rows now in the likelihood, at the covariates whose
  /// predictor column \p replaced marks (a byte per predictor; null marks
  /// every one), a linear leaf's coefficients, live and saved, rewritten into
  /// it; a marked covariate those rows hold at one value, or none, keeps its
  /// numbers, as every marked one does where \p tooFewUnitsIn says too few
  /// of the host's units are in. Returns a byte per leaf covariate, nonzero
  /// where it was kept (Sampler::rederiveStandardization).
  virtual std::vector<std::uint8_t> rederiveStandardization(
    const std::uint8_t* replaced, bool tooFewUnitsIn) = 0;
  /// The same with enough of the host's units in.
  std::vector<std::uint8_t> rederiveStandardization(
      const std::uint8_t* replaced = nullptr) {
    return rederiveStandardization(replaced, false);
  }
  /// Replace the predictors from a borrowed view of any shape - dense,
  /// mapped, CSC or mixed, either dense channel - consumed column by column:
  /// a CSC column onto a CSC-backed store column is read as its entries and
  /// never densified. Preconditions, shared with updatePredictor:
  /// numRows is the store's row count; the CSC triple is canonical as
  /// PredictorSource states; columnSources, denseChannels and referenceCodes
  /// are indexed by argument column k, while columnTypes and categoryCounts
  /// are not read - the STORE's type decides what an absent row reads (the
  /// argument's reference code on a categorical column, 0 otherwise). An
  /// invalid level code, or a reference past the level count when any row is
  /// absent, returns invalidCutPoints with nothing written. placement says
  /// where the splits on a column go when updateCutPoints replaces its grid.
  /// A leaf covariate's new values that do not gather to a finite value on
  /// every row under the constants \p standardization says the update leaves
  /// in force are refused, a LeafStandardizationError thrown with nothing
  /// written.
  virtual PredictorUpdateResult setPredictor(
    const PredictorSource& newX, bool forceUpdate, bool updateCutPoints,
    SplitPlacement placement,
    const StandardizationUpdate& standardization) = 0;
  /// Overwrite store columns columns[0..numColumns) from argument columns
  /// 0..numColumns of the view, under setPredictor's preconditions. A column
  /// named twice is applied in order and, on a reject, restored exactly.
  virtual PredictorUpdateResult updatePredictor(
    const PredictorSource& newColumns, const std::size_t* columns,
    std::size_t numColumns, bool forceUpdate, bool updateCutPoints,
    SplitPlacement placement,
    const StandardizationUpdate& standardization) = 0;
  /// The two under the leaf standardization in force, splits staying at their
  /// cut positions unless placement says otherwise.
  PredictorUpdateResult setPredictor(
      const PredictorSource& newX, bool forceUpdate, bool updateCutPoints,
      SplitPlacement placement = SplitPlacement::byPosition) {
    return setPredictor(newX, forceUpdate, updateCutPoints, placement,
                        StandardizationUpdate{});
  }
  PredictorUpdateResult updatePredictor(
      const PredictorSource& newColumns, const std::size_t* columns,
      std::size_t numColumns, bool forceUpdate, bool updateCutPoints,
      SplitPlacement placement = SplitPlacement::byPosition) {
    return updatePredictor(newColumns, columns, numColumns, forceUpdate,
                           updateCutPoints, placement, StandardizationUpdate{});
  }
  /// Dense convenience spellings (the dbarts.h shape): plain column-major
  /// blocks over the store's own row count.
  PredictorUpdateResult setPredictor(
      const double* newX, bool forceUpdate, bool updateCutPoints,
      SplitPlacement placement = SplitPlacement::byPosition) {
    const ColumnStore& store = data();
    return setPredictor(densePredictorSource(newX, store.numObservations,
                                             store.numPredictors),
                        forceUpdate, updateCutPoints, placement);
  }
  PredictorUpdateResult updatePredictor(
      const double* newColumns, const std::size_t* columns,
      std::size_t numColumns, bool forceUpdate, bool updateCutPoints,
      SplitPlacement placement = SplitPlacement::byPosition) {
    return updatePredictor(
      densePredictorSource(newColumns, data().numObservations, numColumns),
      columns, numColumns, forceUpdate, updateCutPoints, placement);
  }
  virtual void setCutPoints(
    const double* const* newCutPoints, const std::uint32_t* numCutPoints,
    const std::size_t* columns, std::size_t numColumns,
    const double* currentPredictors, SplitPlacement placement) = 0;
  void setCutPoints(const double* const* newCutPoints,
                    const std::uint32_t* numCutPoints,
                    const std::size_t* columns, std::size_t numColumns,
                    const double* currentPredictors) {
    setCutPoints(newCutPoints, numCutPoints, columns, numColumns,
                 currentPredictors, SplitPlacement::byPosition);
  }
  virtual bool updatePredictorPerObservation(const double* newColumn,
                                             std::size_t column,
                                             bool* installed) = 0;
  virtual std::unique_ptr<PredictorUpdateSession> beginPredictorUpdate(
    const double* newColumn, std::size_t column) = 0;
  /// Refuses \p newColumn, the values for predictor \p column, where a leaf
  /// takes the column as a covariate and they do not gather to a finite value
  /// on every row under the constants in force; nothing for a column no leaf
  /// takes. The per-observation updates test with it before they draw a
  /// scan order (updatePredictorPerObservationJointly).
  ///
  /// \throws LeafStandardizationError for the covariate.
  virtual void refuseLeafCovariateColumn(const double* newColumn,
                                         std::size_t column) const = 0;
  virtual std::size_t currentSampleNum() const = 0;
  /// The store slot holding output draw drawIndex, in [0,
  /// shape().numSavedDraws): the retained draws oldest first, ending at the
  /// slot before the write cursor. Every saved-tree reader maps through this,
  /// so no caller reproduces the ring arithmetic.
  virtual std::size_t savedSlotForDraw(std::size_t drawIndex) const = 0;
  /// forestIndex selects the forest to read (0 for every non-BCF sampler,
  /// 1 for the BCF treatment forest).
  virtual const std::vector<FlatNode>& savedTree(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex) const = 0;
  /// Slopes of one saved tree, parallel to savedTree's pre-order leaves;
  /// meaningful only for vector-parameter leaf models.
  virtual const std::vector<double>& savedTreeSlopes(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex) const = 0;
  /// Flattened mask words of one saved tree; meaningful only when the store
  /// has wide categorical columns.
  virtual const std::vector<std::uint64_t>& savedTreeMasks(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex) const = 0;
  /// slopes, when non-null, receives a vector-parameter tree's slopes
  /// (one block per leaf in pre-order); cleared for scalar leaf models.
  /// masks, when non-null, receives the wide categorical side channel.
  virtual void flattenTree(std::size_t chainNum, std::size_t treeNum,
                           std::vector<FlatNode>& nodes,
                           std::vector<std::uint32_t>& counts,
                           std::vector<double>* slopes,
                           std::vector<std::uint64_t>* masks,
                           std::size_t forestIndex) = 0;
  /// The first forest's trees, for a sampler that has one.
  const std::vector<FlatNode>& savedTree(std::size_t chainNum,
                                         std::size_t slot,
                                         std::size_t treeNum) const {
    return savedTree(chainNum, slot, treeNum, 0);
  }
  void flattenTree(std::size_t chainNum, std::size_t treeNum,
                   std::vector<FlatNode>& nodes,
                   std::vector<std::uint32_t>& counts,
                   std::vector<double>* slopes = nullptr,
                   std::vector<std::uint64_t>* masks = nullptr) {
    flattenTree(chainNum, treeNum, nodes, counts, slopes, masks, 0);
  }
  /// Fits for new rows of a borrowed predictor view; a CSC-backed view routes
  /// its rows resident, without a dense n x p materialization. categoryOffset,
  /// when non-null, is the caller's numTestObservations x K offset for a
  /// multi-location (multinomial softmax) surface, entering the raw fits before
  /// the blend; the sampler's own resident offsets are never substituted for
  /// it, since these rows are the caller's.
  ///
  /// numThreads is the per-call worker count: 0 means the sampler's own, and a
  /// resolved count below 1 is treated as 1.
  virtual void predict(const PredictorSource& source,
                       std::size_t numTestObservations,
                       const double* categoryOffset, std::size_t numThreads,
                       double* out) = 0;
  /// Per-forest RAW fits for new rows of a borrowed predictor view: forest f's
  /// own internal-scale total into out + f * numTestObservations, with no
  /// amplitude glue, no response transform and no offset folded in - all three
  /// belong to the combination, which off the training rows is the caller's.
  /// out is numTestObservations x numForests x savedTreeCapacity x numChains.
  /// SamplerShape::forestReportingIsDefined gates it.
  virtual void predictPerForest(const PredictorSource& source,
                                std::size_t numTestObservations,
                                std::size_t numThreads, double* out) = 0;
  /// Heteroscedastic variance surface s^2(x) on new rows (original scale);
  /// SamplerShape::hasVarianceForest gates it.
  virtual void predictVariance(const PredictorSource& source,
                               std::size_t numTestObservations,
                               std::size_t numThreads, double* out) = 0;
  /// Dense convenience spelling (the dbarts.h shape): a plain column-major
  /// block of new rows, as setTestPredictors takes. It takes numThreads too:
  /// without it every dbarts.h-shaped call would silently stay serial.
  void predict(const double* x_test, std::size_t numTestObservations,
               std::size_t numThreads, double* out) {
    predict(densePredictorSource(x_test, numTestObservations,
                                 data().numPredictors),
            numTestObservations, nullptr, numThreads, out);
  }
  virtual void getState(SamplerStateData& state) = 0;
  /// currentPredictors supplies raw for a cross-grid restore's re-quantization
  /// (null for a same-spec continuation, which re-quantizes nothing).
  /// lengthscaleRefused, when non-null, reports Sampler::setState's refusal
  /// of saved gp draws made under another standardization or lengthscale.
  /// altered, when non-null, reports whether an accepted state was installed
  /// other than as stored (Sampler::setState).
  /// adoptCapacity is Sampler::setState's: a store capacity the store takes
  /// once the state is accepted.
  /// force installs a state whose live trees need repair, repairing them;
  /// without it such a state is left uninstalled, false returned and
  /// notClean, when non-null, set, which a refusal leaves down.
  /// The store's grid and weights are never written: the state's trees go
  /// onto them, moved where a forced call finds a threshold the grid lacks.
  /// gridDiffers, when non-null, reports an install onto points or weights
  /// other than the state records.
  virtual bool setState(const SamplerStateData& state,
                        const double* currentPredictors,
                        bool* lengthscaleRefused, bool* altered,
                        std::size_t adoptCapacity, bool force, bool* notClean,
                        bool* gridDiffers) = 0;
  /// The same without word of a grid that differs; a call that names no more
  /// than the state forces it onto the store at the capacity it has.
  bool setState(const SamplerStateData& state,
                const double* currentPredictors,
                bool* lengthscaleRefused = nullptr, bool* altered = nullptr,
                std::size_t adoptCapacity = keepStoreCapacity,
                bool force = true, bool* notClean = nullptr) {
    return setState(state, currentPredictors, lengthscaleRefused, altered,
                    adoptCapacity, force, notClean, nullptr);
  }
  /// The sampler's response transform, Sampler::setAnchor's: written by a
  /// host re-creating a sampler from its record, read back to keep one.
  virtual void setAnchor(double min, double max) = 0;
  virtual void getAnchor(double& min, double& max) const = 0;
  /// Sampler::derivedRecords: the grids, weights, range, anchor, unit and
  /// leaf standardization a host records so a re-creation takes them.
  virtual void derivedRecords(DerivedRecords& records) const = 0;
  /// Sampler::installForests: force installs a donor that is not clean with
  /// the changes it needs, where an unforced call declines it; altered, when
  /// non-null, reports an install of such a donor, and report what it
  /// changed; donorLeaves is the donor's leaf kind, null for this sampler's;
  /// relabeling, what the caller did to put the donor on these columns, null
  /// for a donor read as it stands.
  virtual WarmStartResult installForests(
      const SamplerStateData& donor,
      const std::vector<std::pair<std::size_t, int>>& sampleMap,
      const double* currentPredictors, bool force, bool* altered,
      WarmStartReport* report, const DonorLeafShape* donorLeaves,
      const DonorRelabeling* relabeling) = 0;
  /// The same for a donor read as it stands, forced unless told otherwise.
  WarmStartResult installForests(
      const SamplerStateData& donor,
      const std::vector<std::pair<std::size_t, int>>& sampleMap,
      const double* currentPredictors, bool force = true,
      bool* altered = nullptr, WarmStartReport* report = nullptr,
      const DonorLeafShape* donorLeaves = nullptr) {
    return installForests(donor, sampleMap, currentPredictors, force, altered,
                          report, donorLeaves, nullptr);
  }
  virtual void sampleTreesFromPrior() = 0;
  virtual void sampleNodeParametersFromPrior() = 0;
  virtual void sampleVarianceForestFromPrior() = 0;
  /// Sampler::sampleHyperparametersFromPrior: k, the response's drawn
  /// hyperparameters and, under DART with attempts to spend, the split
  /// weights jointly with the trees, from their prior.
  virtual PriorHyperparameterDraw sampleHyperparametersFromPrior(
      std::size_t maxForestAttempts) = 0;
  virtual void growFromRoot(std::size_t numSweeps) = 0;
  virtual void setNumThreads(std::size_t numThreads) = 0;
  virtual void setNumThin(std::size_t numThin) = 0;
  virtual void setVerbose(bool verbose, std::size_t printEvery) = 0;
  /// Sampler::setRescaleTrees.
  virtual void setRescaleTrees(bool rescaleTrees) = 0;
  virtual double fitScale() const = 0;
  /// The last run's Gaussian-process fallback census; {0, 0} on every other
  /// leaf model. Read after run() to say which regime a GP fit landed in.
  virtual GPFallbackTally gpFallbackTally() const = 0;
  /// The last run's slow order counts; empty off the monotone leaf's "leaf"
  /// prior. Read after run() to warn that a fit's counts were slow.
  virtual SlowCountTally slowCountTally() const = 0;
  /// The last run's diverged chains (Sampler::kDivergence). Read after run()
  /// to warn that k grew without bound under an improper prior.
  virtual KDivergenceReport kDivergence() const = 0;
  /// Sampler::latentStepCounts.
  virtual LatentStepCounts latentStepCounts(std::size_t chainNum) const = 0;
  /// Sampler::setLatentMethod.
  virtual void setLatentMethod(LatentMethod method) = 0;
  /// Sampler::setLatentTestSettings.
  virtual void setLatentTestSettings(const LatentTestSettings& settings) = 0;
  /// Sampler::setFreshLatentsAfterChange.
  virtual void setFreshLatentsAfterChange(bool fresh) = 0;
  virtual void setTreeStorage(bool keepTrees, std::size_t numSamplesToStore) = 0;
  virtual void setModel(const ModelParameters& model) = 0;
  /// Sampler::setForestTreePrior.
  virtual bool setForestTreePrior(std::size_t forestIndex, double base,
                                  double power) = 0;
  /// Sampler::liveSplitOnZeroProbability.
  virtual std::int32_t liveSplitOnZeroProbability(
    const double* splitProbabilities) const = 0;
  /// Sampler::setResidualPrior.
  virtual void setResidualPrior(const ModelParameters& model) = 0;
  /// Sampler::setFittingLeafPrior.
  virtual bool setFittingLeafPrior(const FittingLeafPrior& prior) = 0;
  /// Sampler::setResidualDf.
  virtual bool setResidualDf(double residualDf) = 0;
  /// Sampler::setNegativeBinomialShape.
  virtual bool setNegativeBinomialShape(double shape) = 0;
  /// Sampler::setLeafLengthscales.
  virtual bool setLeafLengthscales(const double* lengthscales,
                                   std::size_t count,
                                   bool* heldBySavedDraws) = 0;
  /// Sampler::setDart.
  virtual bool setDart(const DartPrior& stated) = 0;
  /// Sampler::setMoveSettings.
  virtual bool setMoveSettings(const std::vector<MoveSettings>& forestSettings,
                               const MoveSettings* varianceSettings) = 0;
  virtual double sumOfSquaredResiduals(std::size_t chainNum) = 0;
  /// Info dump of forest forestIndex; treeIndices are read against that
  /// forest's own tree count (numTreesInForest), so a multi-forest caller
  /// names both. Unchecked, like the rest of this surface.
  virtual void printTrees(const std::size_t* chainIndices,
                          std::size_t numChainIndices,
                          const std::size_t* sampleIndices,
                          std::size_t numSampleIndices,
                          const std::size_t* treeIndices,
                          std::size_t numTreeIndices,
                          std::size_t forestIndex,
                          bool useLiveTrees) = 0;

  virtual ext_rng* rng() const = 0;
  virtual const ColumnStore& data() const = 0;
  virtual const double* latents(std::size_t chainNum) const = 0;
  virtual double sigma(std::size_t chainNum) const = 0;
  /// Chain chainNum's shape r in force - the same scalar the recorded
  /// shape channel stores once per kept draw, read mid-sweep and without
  /// serializing state. 0 off a family carrying one, so a caller gates on
  /// ResponseFacts::carriesShape rather than on the value.
  virtual double shapeParameter(std::size_t chainNum) const = 0;
  /// The per-forest amplitude basis: installs forest
  /// forestIndex's n x numColumns ROW-major basis, COPIED, in every chain;
  /// false, installing nothing, off a coupling that carries amplitudes, on an
  /// index naming no forest, or on a basis it refuses (a zero width, a
  /// non-finite value). The SOLE basis-mutation route.
  virtual bool setForestBasis(std::size_t forestIndex, const double* values,
                              std::size_t numColumns) = 0;
  /// Installs forest forestIndex's one-column numeric basis as setForestBasis
  /// does and takes the forest's default scale again from it, over the rows
  /// then in the likelihood; the outcome says whether it was refused, restated
  /// or installed with the scale in force kept.
  /// Sampler::setForestBasisRescaled states the semantics.
  virtual BasisRescaleResult setForestBasisRescaled(
      std::size_t forestIndex, const double* values,
      std::size_t numColumns) = 0;
  /// Installs (or clears, at a null vector) a borrowed per-observation weight
  /// on forest forestIndex in every chain; false, installing nothing, when the
  /// coupling admits none or the index names no forest. Chain::setForestWeights
  /// states the semantics.
  virtual bool setForestWeights(std::size_t forestIndex,
                                const double* weights) = 0;
  /// Forest forestIndex's leaf-prior calibration on chain chainNum, response
  /// units; the authoritative reader of what is in force.
  /// Chain::forestCalibration states the semantics.
  virtual ForestCalibration forestCalibration(
      std::size_t chainNum, std::size_t forestIndex) const = 0;
  /// Names forest forestIndex's leaf-prior sd on every chain, response
  /// units, stated as k against the data's scale and held so a re-anchor
  /// restates it; false, writing nothing, when the index names no forest or
  /// a combiner owns the calibration. A drawn k is not moved, and a write of
  /// the sd the forest holds is skipped. Chain::setForestNamedSd states the
  /// semantics.
  virtual bool setForestNamedSd(std::size_t forestIndex, double namedSd) = 0;
  /// Restates forest forestIndex's fixed k on every chain, leaving its leaf
  /// scale; false, writing nothing, when the index names no forest, the forest
  /// draws its k, or a calibration map pins it. Chain::setForestFixedK states
  /// the semantics.
  virtual bool setForestFixedK(std::size_t forestIndex, double k) = 0;
  /// Restates a calibration-map forest's spread on every chain: the trees'
  /// leaf scale, which no coefficient's prior reads; false, writing nothing,
  /// off a map forest. Chain::setForestMapSd states
  /// the semantics.
  virtual bool setForestMapSd(std::size_t forestIndex, double sd) = 0;
  /// States a calibration-map forest's coefficient on every chain: held, or
  /// drawn from df (NaN none, +inf the normal), with a finite sd stated first;
  /// false, writing nothing, where any chain refuses it.
  /// Chain::setForestCoefficientPrior states the semantics.
  virtual bool setForestCoefficientPrior(std::size_t forestIndex, bool held,
                                         double df, double sd) = 0;
  /// Installs (or clears, at a null pointer) a per-observation 0/1 active-row
  /// mask in every chain; false, installing nothing, when an element is not
  /// exactly 0 or 1. The values are
  /// COPIED - the entry retains no pointer. Chain::setActiveRows states the
  /// semantics, including the all-ones normalization.
  virtual bool setActiveRows(const double* active) = 0;
  /// Re-derives the response transform from the response and the offset in
  /// force over the rows now in the likelihood, for a caller that has just
  /// installed weights or a mask; scaleKept, the transform left as it was,
  /// where those rows have too little to read. Sampler::rederiveScale states
  /// the semantics.
  virtual ResponseUpdateResult rederiveScale() = 0;
  /// Installs a borrowed replacement count matrix (n x K, category-major) and
  /// its per-observation trials in every chain; false, installing nothing, off
  /// a counts-owning coupling. n and K are fixed at creation, so the host
  /// validates the shape. Chain::setCounts states the semantics.
  virtual bool setCounts(const int* counts, const int* trials) = 0;
  /// Installs a binomial response's borrowed successes and trials, one per
  /// row, in every chain, drawing nothing; false, installing nothing, where
  /// the response holds no trials. Chain::setBinomialCounts states the
  /// semantics.
  virtual bool setBinomialCounts(const double* successes,
                                 const double* trials) = 0;
  /// Installs a borrowed n x K category offset (category-major) on the forest
  /// coupling's linear predictor in every chain, clearing it at a null pointer;
  /// false, installing nothing, off a counts-owning coupling. Distinct from
  /// setOffset, which the response model adds after the forests are combined.
  /// Chain::setCategoryOffset states the semantics.
  virtual bool setCategoryOffset(const double* offset) = 0;
  /// Installs a borrowed nTest x K test offset (category-major) on the reported
  /// test blend in every chain, clearing it at a null pointer; false,
  /// installing nothing, off a counts-owning coupling. Sized to the current
  /// test store. Chain::setCategoryTestOffset states the semantics.
  virtual bool setCategoryTestOffset(const double* offset) = 0;
  /// The amplitude channel. totalAmplitudes is the capability probe as well as
  /// the length (0 off a coupling that carries none); numForestAmplitudes is
  /// forest forestIndex's ragged width; amplitudes writes totalAmplitudes()
  /// values forest-major on chain chainNum, false writing nothing off glue.
  virtual std::size_t totalAmplitudes() const = 0;
  virtual std::size_t numForestAmplitudes(std::size_t forestIndex) const = 0;
  virtual bool amplitudes(std::size_t chainNum, double* out) const = 0;
  virtual void forestTotalFits(std::size_t chainNum, std::size_t forestIndex,
                               double* out) const = 0;
  /// Chain chainNum's combined per-observation location on the RESPONSE scale
  /// and WITHOUT the offset (numObservations doubles) - the quantity the
  /// recorded training channel carries with the offset folded in. False,
  /// writing nothing, on a coupling reporting more than one location
  /// (multinomial softmax), which defines no single additive location; that
  /// is the only refusal, and it lives in the engine. Non-const because the
  /// read refills the combiner's scratch buffer.
  virtual bool fitsWithoutOffset(std::size_t chainNum, double* out) = 0;
  /// Chain chainNum's CURRENT variance surface s^2(x) on the ORIGINAL response
  /// scale over the training rows (test false, numObservations doubles) or the
  /// test rows (test true, numTestObservations doubles) - the quantity a
  /// recorded sweep's variance channel carries, read without a run. False,
  /// writing nothing, off a variance forest and at a test read with no test
  /// rows, which are the two states in which those channels report nothing;
  /// both refusals live in the engine. Non-const because the test read
  /// rebuilds a surface only a recorded sweep maintains.
  virtual bool currentVarianceFits(std::size_t chainNum, bool test,
                                   double* out) = 0;
  /// Forest forestIndex's per-predictor split usage into out (numPredictors
  /// entries); the per-forest analog of the recorded variable-count channel.
  virtual void forestVariableCounts(std::size_t chainNum,
                                    std::size_t forestIndex,
                                    std::uint32_t* out) const = 0;
  /// Tree count of forest forestIndex; equals SamplerShape::numTrees for
  /// forest 0.
  virtual std::size_t numTreesInForest(std::size_t forestIndex) const = 0;
};

/// One sequential sweep over samplers sharing an index-aligned predictor
/// column: each observation is installed in every sampler or in none, so the
/// fits never diverge. An observation is declined when any sampler's session
/// declines it: its move would empty a leaf there, or its value is that
/// sampler's column's first missing one and would leave a monotone tree's
/// leaf values out of order. A first missing value draws the directions of
/// the rules on its column in each sampler that has not seen one; a sampler
/// whose session accepted an observation another declined takes its draw
/// back before its next observation is judged, so the two samplers' flags
/// and directions move together. installed receives one flag per
/// observation.
/// Returns the conjunction of the finalize() validities, true by construction
/// of the guard.
///
/// \throws JointLeafStandardizationError naming the first sampler, in the
/// order given, whose leaf takes its column where the values break under the
/// constants in force (SamplerBase::refuseLeafCovariateColumn), before any
/// session begins or the scan order is drawn.
inline bool updatePredictorPerObservationJointly(
  SamplerBase* const* samplers, std::size_t numSamplers,
  const double* newColumn, const std::size_t* columns, bool* installed) {
  if (numSamplers == 0) return true;

  std::size_t numObservations = samplers[0]->shape().numObservations;
  for (std::size_t k = 0; k < numSamplers; ++k) {
    try {
      samplers[k]->refuseLeafCovariateColumn(newColumn, columns[k]);
    } catch (const LeafStandardizationError& error) {
      throw JointLeafStandardizationError(error, k);
    }
  }

  std::vector<std::unique_ptr<PredictorUpdateSession>> sessions;
  sessions.reserve(numSamplers);
  for (std::size_t k = 0; k < numSamplers; ++k)
    sessions.push_back(samplers[k]->beginPredictorUpdate(newColumn, columns[k]));

  std::vector<std::size_t> scanOrder(numObservations);
  ext_rng_drawPermutation(samplers[0]->rng(), scanOrder.data(), numObservations);

  for (std::size_t i = 0; i < numObservations; ++i) {
    std::size_t j = scanOrder[i];
    bool valid = true;
    for (std::size_t k = 0; k < numSamplers && valid; ++k)
      valid = sessions[k]->observationWouldRemainValid(j);
    installed[j] = valid;
    if (valid)
      for (std::size_t k = 0; k < numSamplers; ++k)
        sessions[k]->commitObservation(j);
  }

  bool allValid = true;
  for (std::size_t k = 0; k < numSamplers; ++k)
    allValid &= sessions[k]->finalize();
  return allValid;
}

}  // namespace bartcore

#endif  // BARTCORE_FACADE_HPP
