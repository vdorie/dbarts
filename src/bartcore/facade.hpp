#ifndef BARTCORE_FACADE_HPP
#define BARTCORE_FACADE_HPP

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <type_traits>
#include <vector>

#include "capabilities.hpp"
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
/// undone where an install fails all the same. leafBlockMismatch: a tree's leaf
/// block not of the size the donor's own leaves give; valueMismatch: a sigma,
/// k, DART weight or concentration, or response transform no chain could run
/// from (Chain::drawnScalarsAreValid), refused with and without force.
enum class WarmStartResult {
  ok, declined, shapeMismatch, gridMismatch, varianceMismatch,
  varianceSlotMismatch, rebuildFailed, leafBlockMismatch, valueMismatch
};

/// A warm-start donor's leaves as its own blocks give them: constant with
/// none, linear with numCovariates slopes a leaf.
struct DonorLeafShape {
  enum class Kind { constant, linear } kind = Kind::constant;
  std::size_t numCovariates = 0;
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
/// forest, and whether a linear donor's slopes were left behind. An install
/// is altered exactly when a count names a change or that is up. The rest say
/// what the donor is read as and change nothing of it: slopes of 0 under a
/// constant donor, and DART or a variance forest on one side only, the
/// sampler's own started as a new fit's or the donor's left behind.
struct WarmStartReport {
  std::vector<WarmStartTreeCounts> mean, variance;
  bool slopesLeftBehind = false;
  bool slopesStartedAtZero = false, dartStartedFresh = false,
       dartLeftBehind = false, varianceStartedFresh = false,
       varianceLeftBehind = false;
  bool changed() const {
    bool any = slopesLeftBehind;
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
///
/// Beginning a session makes every allocation the update needs and changes
/// nothing; no call on one throws, so rows once committed are always carried
/// through to the fits. An observation is committed at most once and not judged
/// again after: its old leaves are read as they were when the session began.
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
  virtual bool observationWouldRemainValid(size_t i) noexcept = 0;
  /// Installs observation i's staged value and occupancy moves.
  virtual void commitObservation(size_t i) noexcept = 0;
  /// Re-routes all observations and rebuilds fits. The sequential guard
  /// admits no empty leaf and no tree out of order, so false is an internal
  /// invariant violation.
  virtual bool finalize() noexcept = 0;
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
  /// The leaf covariate designation (linear leaves); 0/null for scalar leaf
  /// models. The columns are borrowed from the leaf model and stay valid for
  /// the sampler's lifetime.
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
  /// Whether an nbinom shape is drawn rather than fixed; internal, invisible to
  /// dbarts.h.
  bool drawsShape;
  /// Saved samples the tree store holds, 0 when keepTrees is off.
  std::size_t savedTreeCapacity;
  /// Recorded draws the store retains, capped at savedTreeCapacity and 0
  /// before the first recorded run. The extent of every saved-tree read, and
  /// the range its draw indices are checked against.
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
  bool kIsSampled;
  bool usesDart;
  /// Whether the forest coupling permits the response-side conduit -
  /// setResponse and setOffset at updateScale = false, and setWeights; false
  /// off any combiner, and the coupling's own answer otherwise, at every
  /// response family it was built with. The bridge gates its multi-forest
  /// refusals on it.
  bool supportsResponseMutation;
};

// Bridge entry points longjmp out of Rf_error past every destructor, so no
// shape field may own storage.
static_assert(std::is_trivially_destructible_v<SamplerShape>,
              "SamplerShape must not own storage: Rf_error skips its dtor");

/// Which callback ended a run early, on which chain and by what return, read
/// once every chain has joined. A failure outranks a stop and the lowest
/// failing chain is the one kept, so what a caller reports of chains that fail
/// in one sweep does not turn on thread timing.
struct CallbackStop {
  enum class Kind { none, stop, failure };
  enum class Source { sweepHook, drawCallback };
  Kind kind = Kind::none;
  Source source = Source::sweepHook;
  std::size_t chainIndex = 0;
  int value = 0;

  /// Takes \p returned, nonzero, from \p chain where it outranks what is held.
  void record(Source from, std::size_t chain, int returned) {
    const Kind reported = returned < 0 ? Kind::failure : Kind::stop;
    if (reported < kind || (reported == kind && chain >= chainIndex)) return;
    kind = reported;
    source = from;
    chainIndex = chain;
    value = returned;
  }
};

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

  /// The sampler's counts, kinds and settings, assembled on every call. Fetch
  /// it once at the top of an entry point rather than per use.
  virtual SamplerShape shape() const = 0;

  /// The facets this sampler has, assembled on every call. Which are present
  /// never changes.
  virtual SamplerCapabilities capabilities() = 0;
  virtual ConstSamplerCapabilities capabilities() const = 0;

  virtual bool run(std::size_t numBurnIn, std::size_t numSamples,
                   Results& results,
                   const std::function<bool()>& pollInterrupt,
                   const SweepHook& onSweep, const DrawHook& onDraw,
                   CallbackStop* callbackStop) = 0;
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
  /// Build the typed test store from a borrowed predictor view against the
  /// training cut grid, owning its raw. Returns false without touching the
  /// test store when a factor cell is not a level code of its column's table.
  virtual bool setTestData(const PredictorSource& source) = 0;
  /// Dense convenience spelling (the dbarts.h shape): a plain column-major
  /// test matrix, no rows leaving no test data. Every column is dense, so
  /// false says that a factor column holds a value that is no level code.
  bool setTestPredictors(const double* x_test,
                         std::size_t numTestObservations) {
    return setTestData(densePredictorSource(x_test, numTestObservations,
                                            data().numPredictors));
  }
  virtual void setTestOffset(const double* testOffset) = 0;
  /// Has the test rows' offset follow the training rows'
  /// (Sampler::linkTestOffset).
  virtual void linkTestOffset(const double* change) = 0;
  /// Replace the whole data set, the predictors read as a creation reads them,
  /// each column in the storage \p x gives it, deriving, keeping or taking the
  /// supplied grid, leaf standardization and transform as \p replacement says;
  /// an \p xTest of no rows leaves no test rows. The values of \p x that its
  /// CSC triple holds stay borrowed as a creation's do, and nothing of
  /// \p xTest is. Returns false without touching the sampler when a factor
  /// cell on either side is not a level code of its column's table; both sides
  /// are checked before anything moves.
  [[nodiscard]] virtual bool setData(const PredictorSource& x, const double* y,
                                     const double* weights,
                                     const double* offset,
                                     const PredictorSource& xTest,
                                     const double* testOffset,
                                     const DataReplacement& replacement) = 0;
  /// Dense convenience spelling: plain column-major matrices.
  [[nodiscard]] bool setData(const double* x, const double* y,
                             std::size_t numObservations,
                             const double* weights, const double* offset,
                             const double* x_test,
                             std::size_t numTestObservations,
                             const double* testOffset = nullptr,
                             const DataReplacement& replacement = {}) {
    const std::size_t p = data().numPredictors;
    return setData(densePredictorSource(x, numObservations, p), y, weights,
                   offset,
                   x_test == nullptr
                     ? PredictorSource{}
                     : densePredictorSource(x_test, numTestObservations, p),
                   testOffset, replacement);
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
  /// its rows resident, without a dense n x p materialization. offset, when
  /// non-null, is the caller's: numTestObservations values added to the fits,
  /// or, for a multi-location (multinomial softmax) surface,
  /// numTestObservations x K entering the raw fits before the blend; the
  /// sampler's own resident offsets are never substituted for it, since these
  /// rows are the caller's.
  ///
  /// From every kept draw, or, where the sampler keeps none or current is true,
  /// from the current trees.
  ///
  /// numThreads is the per-call worker count: 0 means the sampler's own, and a
  /// resolved count below 1 is treated as 1.
  ///
  /// pollInterrupt, if set, is called on the caller's thread alone, and where it
  /// answers true the call throws Interrupted, the sampler as it was. So it is
  /// in every call below that takes one, but for what each says a stop leaves.
  ///
  /// layout says how the draws lie in out.
  virtual void predict(const PredictorSource& source,
                       std::size_t numTestObservations,
                       const double* offset, bool current,
                       std::size_t numThreads,
                       const std::function<bool()>& pollInterrupt,
                       DrawLayout layout, double* out) = 0;
  /// One nothing interrupts, from the kept draws where there are any, a draw's
  /// values side by side.
  void predict(const PredictorSource& source, std::size_t numTestObservations,
               const double* offset, std::size_t numThreads,
               double* out) {
    predict(source, numTestObservations, offset, false, numThreads, {},
            DrawLayout::byDraw, out);
  }
  /// Dense convenience spelling (the dbarts.h shape): a plain column-major
  /// block of new rows, as setTestPredictors takes. It takes numThreads too:
  /// without it every dbarts.h-shaped call would silently stay serial.
  void predict(const double* x_test, std::size_t numTestObservations,
               std::size_t numThreads, double* out) {
    predict(densePredictorSource(x_test, numTestObservations,
                                 data().numPredictors),
            numTestObservations, nullptr, numThreads, out);
  }
  /// includeSavedTrees false leaves the saved-tree blocks empty, for a caller
  /// that writes the kept draws out from where savedTrees() finds them.
  virtual void getState(SamplerStateData& state, bool includeSavedTrees) = 0;
  void getState(SamplerStateData& state) { getState(state, true); }
  /// The kept draws of one forest of one chain; no trees where none are kept.
  virtual SavedTreesView savedTrees(std::size_t chain,
                                    std::size_t forest) const = 0;
  /// The variance forest's, on a sampler that has one.
  virtual SavedTreesView savedVarianceTrees(std::size_t chain) const = 0;
  /// currentPredictors supplies raw for a cross-grid restore's re-quantization
  /// (null for a same-spec continuation, which re-quantizes nothing).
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
                        const double* currentPredictors, bool* altered,
                        std::size_t adoptCapacity, bool force, bool* notClean,
                        bool* gridDiffers) = 0;
  /// The same without word of a grid that differs; a call that names no more
  /// than the state forces it onto the store at the capacity it has.
  bool setState(const SamplerStateData& state,
                const double* currentPredictors, bool* altered = nullptr,
                std::size_t adoptCapacity = keepStoreCapacity,
                bool force = true, bool* notClean = nullptr) {
    return setState(state, currentPredictors, altered, adoptCapacity, force,
                    notClean, nullptr);
  }
  /// The sampler's response transform, Sampler::setAnchor's: written by a
  /// host that states it or re-creates a sampler from its record, read back to
  /// keep one.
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
  /// The prior draws (Sampler::sampleTreesFromPrior), a stop leaving every
  /// chain drawn, drawn in part or as it was, and valid to run.
  virtual void sampleTreesFromPrior(
      const std::function<bool()>& pollInterrupt) = 0;
  virtual void sampleNodeParametersFromPrior(
      const std::function<bool()>& pollInterrupt) = 0;
  virtual void sampleVarianceForestFromPrior(
      const std::function<bool()>& pollInterrupt) = 0;
  /// Ones nothing interrupts.
  void sampleTreesFromPrior() { sampleTreesFromPrior({}); }
  void sampleNodeParametersFromPrior() { sampleNodeParametersFromPrior({}); }
  void sampleVarianceForestFromPrior() { sampleVarianceForestFromPrior({}); }
  /// Sampler::sampleHyperparametersFromPrior: k, the response's drawn
  /// hyperparameters and, under DART with attempts to spend, the split
  /// weights jointly with the trees, from their prior.
  virtual PriorHyperparameterDraw sampleHyperparametersFromPrior(
      std::size_t maxForestAttempts) = 0;
  /// Sampler::growFromRoot, a stop leaving each chain grown in part or to its
  /// end, and valid to run.
  virtual void growFromRoot(std::size_t numSweeps,
                            const std::function<bool()>& pollInterrupt) = 0;
  /// One nothing interrupts.
  void growFromRoot(std::size_t numSweeps) { growFromRoot(numSweeps, {}); }
  virtual void setNumThreads(std::size_t numThreads) = 0;
  /// Sampler::releaseThreads.
  virtual std::size_t releaseThreads() = 0;
  virtual void setNumThin(std::size_t numThin) = 0;
  virtual void setVerbose(bool verbose, std::size_t printEvery) = 0;
  /// Sampler::setRescaleTrees.
  virtual void setRescaleTrees(bool rescaleTrees) = 0;
  virtual double fitScale() const = 0;
  /// The last run's slow order counts; empty off the monotone leaf's "leaf"
  /// prior. Read after run() to warn that a fit's counts were slow.
  virtual SlowCountTally slowCountTally() const noexcept = 0;
  /// The last run's divergence of k (Sampler::kDivergence). Read after run()
  /// to warn that k grew without bound under an improper prior.
  virtual KDivergenceReport kDivergence() const noexcept = 0;
  /// Sampler::kDiverged.
  virtual bool kDiverged(std::size_t chainNum) const noexcept = 0;
  /// Sampler::closeCalls.
  virtual std::uint64_t closeCalls() const noexcept = 0;
  /// Sampler::setLatentMethod.
  virtual void setLatentMethod(LatentMethod method) = 0;
  /// Sampler::setLatentTestWidening.
  virtual void setLatentTestWidening(double widen) = 0;
  /// Sampler::setGammaRowTestSettings.
  virtual void setGammaRowTestSettings(
    const GammaRowTestSettings& settings) = 0;
  /// Sampler::gammaBlockCounts.
  virtual GammaBlockCounts gammaBlockCounts(std::size_t chainNum) const
    noexcept = 0;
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
  /// Sampler::setDart.
  virtual bool setDart(const DartPrior& stated) = 0;
  /// Sampler::setMoveSettings.
  virtual bool setMoveSettings(const std::vector<MoveSettings>& forestSettings,
                               const MoveSettings* varianceSettings) = 0;
  /// Chain::sumOfSquaredResiduals.
  virtual double sumOfSquaredResiduals(
    std::size_t chainNum,
    const std::function<bool()>& pollInterrupt = {}) = 0;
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
  /// Chain::latents.
  virtual const double* latents(
    std::size_t chainNum,
    const std::function<bool()>& pollInterrupt = {}) const = 0;
  virtual double sigma(std::size_t chainNum) const = 0;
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
  /// The width of forest forestIndex's amplitude block, 0 off a coupling whose
  /// forests carry amplitudes; the widths sum to SamplerShape::numAmplitudes.
  virtual std::size_t numForestAmplitudes(std::size_t forestIndex) const = 0;
  virtual void forestTotalFits(std::size_t chainNum, std::size_t forestIndex,
                               double* out) const = 0;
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
/// observation. The samplers must be distinct: a session counts the rows of its
/// sampler's leaves as if it alone moved them.
/// Returns the conjunction of the finalize() validities, true by construction
/// of the guard.
///
/// All that can throw comes before the scan order is drawn, so a throw leaves
/// every sampler, its generators included, as it was.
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
