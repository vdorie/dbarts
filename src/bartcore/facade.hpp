#ifndef BARTCORE_FACADE_HPP
#define BARTCORE_FACADE_HPP

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <type_traits>
#include <vector>

#include "sampler.hpp"

namespace bartcore {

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
  /// Whether the response family carries a shape r (nbinom alone). The run
  /// bridge reads it to decide whether the shape channel exists and the
  /// mid-sweep read to decide whether it answers at all; internal, invisible to
  /// dbarts.h.
  bool carriesShape;
  /// Whether that shape is drawn on its grid rather than fixed, so that the
  /// grid's largest point bounds it; internal, invisible to dbarts.h.
  bool drawsShape;
  /// Whether the response family carries a residual df nu (a Student-t error
  /// distribution). The run bridge reads it to decide whether the per-draw df
  /// channel exists; internal, invisible to dbarts.h.
  bool carriesResidualDf;
  /// Saved samples the tree store holds, 0 when keepTrees is off.
  std::size_t savedTreeCapacity;
  /// Recorded draws the store retains, capped at savedTreeCapacity and 0
  /// before the first recorded run. The extent of every saved-tree read, and
  /// the range its draw indices are checked against; internal, though
  /// dbarts_sampler_numSavedSamples reports it.
  std::size_t numSavedDraws;
  ResponseFamily family;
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
  /// Whether the response family accepts a per-observation 0/1 active-row
  /// mask. Derived from the same predicate Chain::setActiveRows refuses on,
  /// so the bridge's capability probe and the engine's refusal cannot
  /// disagree. A probe rather than a family test on purpose: family reports
  /// gaussian for a Student-t sampler, which does accept one.
  bool supportsActiveRows;
  /// Whether the forest coupling owns a count-matrix response that setCounts
  /// can replace (the multinomial softmax alone today). The category count K
  /// rides numReportedLocations, which already is K for that coupling and 1 for
  /// every additive model, so the bridge reads the pair rather than a second
  /// name for the same number. dbarts_sampler_family reads it to report
  /// DBARTS_FAMILY_MULTINOMIAL.
  bool supportsCountsMutation;
  /// Whether the response is a binomial one, successes out of per-row trials
  /// (logistic built with SamplerOptions::trials), which setBinomialCounts
  /// replaces. Internal, invisible to dbarts.h.
  bool holdsTrials;
  /// Whether the response holds Polya-Gamma latents (logistic and nbinom),
  /// which the latent step counts report on. Internal, invisible to dbarts.h.
  bool holdsPolyaGammaLatents;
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

/// Type-erased boundary for hosts (the R bridge): all type information is
/// resolved once, in the factory; every later call is one virtual hop into
/// fully typed code.
class SamplerBase {
public:
  virtual ~SamplerBase() = default;

  /// The sampler's counts and capabilities, assembled on every call. Fetch it
  /// once at the top of an entry point rather than per use.
  virtual SamplerShape shape() const = 0;

  virtual bool run(std::size_t numBurnIn, std::size_t numSamples,
                   Results& results,
                   const std::function<bool()>& pollInterrupt = {},
                   const SweepHook& onSweep = SweepHook(),
                   const DrawHook& onDraw = DrawHook(),
                   bool* stoppedByCallback = nullptr) = 0;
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
    const DataReplacement& replacement = {}) = 0;
  /// Derive the leaf covariate standardization again over the covariates in
  /// force at the rows now in the likelihood, at the covariates whose
  /// predictor column \p replaced marks (a byte per predictor; null marks
  /// every one), a linear leaf's coefficients, live and saved, rewritten into
  /// it; a marked covariate those rows hold at one value, or none, keeps its
  /// numbers, as every marked one does where \p tooFewUnitsIn says too few
  /// of the host's units are in. Returns a byte per leaf covariate, nonzero
  /// where it was kept (Sampler::rederiveStandardization).
  virtual std::vector<std::uint8_t> rederiveStandardization(
    const std::uint8_t* replaced = nullptr, bool tooFewUnitsIn = false) = 0;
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
    SplitPlacement placement = SplitPlacement::byPosition,
    const StandardizationUpdate& standardization = {}) = 0;
  /// Overwrite store columns columns[0..numColumns) from argument columns
  /// 0..numColumns of the view, under setPredictor's preconditions. A column
  /// named twice is applied in order and, on a reject, restored exactly.
  virtual PredictorUpdateResult updatePredictor(
    const PredictorSource& newColumns, const std::size_t* columns,
    std::size_t numColumns, bool forceUpdate, bool updateCutPoints,
    SplitPlacement placement = SplitPlacement::byPosition,
    const StandardizationUpdate& standardization = {}) = 0;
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
    const double* currentPredictors,
    SplitPlacement placement = SplitPlacement::byPosition) = 0;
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
    std::size_t forestIndex = 0) const = 0;
  /// Slopes of one saved tree, parallel to savedTree's pre-order leaves;
  /// meaningful only for vector-parameter leaf models.
  virtual const std::vector<double>& savedTreeSlopes(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex = 0) const = 0;
  /// Flattened mask words of one saved tree; meaningful only when the store
  /// has wide categorical columns.
  virtual const std::vector<std::uint64_t>& savedTreeMasks(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex = 0) const = 0;
  /// slopes, when non-null, receives a vector-parameter tree's slopes
  /// (one block per leaf in pre-order); cleared for scalar leaf models.
  /// masks, when non-null, receives the wide categorical side channel.
  virtual void flattenTree(std::size_t chainNum, std::size_t treeNum,
                           std::vector<FlatNode>& nodes,
                           std::vector<std::uint32_t>& counts,
                           std::vector<double>* slopes = nullptr,
                           std::vector<std::uint64_t>* masks = nullptr,
                           std::size_t forestIndex = 0) = 0;
  /// Fits for new rows of a borrowed predictor view; a CSC-backed view routes
  /// its rows resident, without a dense n x p materialization. categoryOffset,
  /// when non-null, is the caller's numTestObservations x K offset for a
  /// multi-location (multinomial softmax) surface, entering the raw fits before
  /// the blend; the sampler's own resident offsets are never substituted for
  /// it, since these rows are the caller's.
  ///
  /// numThreads is the per-call worker count: 0 means the sampler's own, and a
  /// resolved count below 1 is treated as 1. It is undefaulted here because a
  /// default argument on a virtual binds from the STATIC type, and every real
  /// call arrives through a SamplerBase reference.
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
  /// Dense convenience spellings (the dbarts.h shape): a plain column-major
  /// block of new rows, as setTestPredictors takes.
  /// They take numThreads too: without it every dbarts.h-shaped call would
  /// silently stay serial.
  void predict(const double* x_test, std::size_t numTestObservations,
               std::size_t numThreads, double* out) {
    predict(densePredictorSource(x_test, numTestObservations,
                                 data().numPredictors),
            numTestObservations, nullptr, numThreads, out);
  }
  void predictVariance(const double* x_test, std::size_t numTestObservations,
                       std::size_t numThreads, double* out) {
    predictVariance(densePredictorSource(x_test, numTestObservations,
                                         data().numPredictors),
                    numTestObservations, numThreads, out);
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
                        bool* lengthscaleRefused = nullptr,
                        bool* altered = nullptr,
                        std::size_t adoptCapacity = keepStoreCapacity,
                        bool force = true,
                        bool* notClean = nullptr,
                        bool* gridDiffers = nullptr) = 0;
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
      const double* currentPredictors, bool force = true,
      bool* altered = nullptr, WarmStartReport* report = nullptr,
      const DonorLeafShape* donorLeaves = nullptr,
      const DonorRelabeling* relabeling = nullptr) = 0;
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
  /// SamplerShape::carriesShape rather than on the value.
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
  /// mask in every chain; false, installing nothing, when the family
  /// implements none or an element is not exactly 0 or 1. The values are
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

template <IntegrableLeafModel L, typename ResidT = double>
class SamplerFacade final : public SamplerBase {
public:
  template <typename... Args>
  explicit SamplerFacade(Args&&... args) : impl_(std::forward<Args>(args)...) {}

  SamplerShape shape() const override {
    SamplerShape s;
    s.numObservations = impl_.numObservations();
    s.numPredictors = impl_.numPredictors();
    s.numTestObservations = impl_.numTestObservations();
    s.numChains = impl_.numChains();
    s.numThreads = impl_.numThreads();
    s.numTrees = impl_.numTrees();
    s.numForests = impl_.numForests();
    s.numLeafCovariates = impl_.numLeafCovariates();
    s.leafCovariateColumns = impl_.leafCovariateColumns();
    s.numReportedLocations = impl_.numReportedLocations();
    s.numVariableCountForests = impl_.numVariableCountForests();
    s.numAmplitudes = impl_.totalAmplitudes();
    s.numOrdinalThresholds = impl_.numOrdinalThresholds();
    s.carriesShape = impl_.carriesShape();
    s.drawsShape = impl_.drawsShape();
    s.carriesResidualDf = impl_.carriesResidualDf();
    s.savedTreeCapacity = impl_.savedTreeCapacity();
    s.numSavedDraws = impl_.filledSavedDraws();
    s.family = impl_.family();
    s.responseKind = impl_.responseKind();
    s.leafModel = Sampler<L, ResidT>::leafModel();
    s.monotoneDirections = impl_.monotoneDirections();
    s.monotonePrior = impl_.monotonePrior();
    s.hasVarianceForest = impl_.hasVarianceForest();
    s.usesFunctionLeaves = Sampler<L, ResidT>::usesFunctionLeaves();
    s.kIsSampled = impl_.kIsSampled();
    s.usesDart = impl_.usesDart();
    s.supportsResponseMutation = impl_.supportsResponseMutation();
    s.supportsForestWeights = impl_.supportsForestWeights();
    s.supportsActiveRows = impl_.supportsActiveRows();
    s.supportsCountsMutation = impl_.supportsCountsMutation();
    s.holdsTrials = impl_.holdsTrials();
    s.holdsPolyaGammaLatents = impl_.holdsPolyaGammaLatents();
    s.testFitsAreDefined = impl_.testFitsAreDefined();
    s.forestReportingIsDefined = impl_.forestReportingIsDefined();
    return s;
  }

  bool run(std::size_t numBurnIn, std::size_t numSamples, Results& results,
           const std::function<bool()>& pollInterrupt = {},
           const SweepHook& onSweep = SweepHook(),
           const DrawHook& onDraw = DrawHook(),
           bool* stoppedByCallback = nullptr) override {
    return impl_.run(numBurnIn, numSamples, results, pollInterrupt, onSweep,
                     onDraw, stoppedByCallback);
  }
  bool isRunning() const override { return impl_.isRunning(); }
  ResponseUpdateResult setOffset(const double* offset,
                                 bool updateScale) override {
    return impl_.setOffset(offset, updateScale);
  }
  ResponseUpdateResult setResponse(const double* y,
                                   bool updateScale) override {
    return impl_.setResponse(y, updateScale);
  }
  bool chainsHoldOwnOffsets() const override {
    return impl_.chainsHoldOwnOffsets();
  }
  void restoreSharedOffset() override { impl_.restoreSharedOffset(); }
  const double* offset() const override { return impl_.offset(); }
  void setWeights(const double* weights) override {
    impl_.setWeights(weights);
  }
  const double* weights() const override { return impl_.weights(); }
  void setSurvivalStatus(const double* status) override {
    impl_.setSurvivalStatus(status);
  }
  void setSigma(double sigmaOriginalScale) override {
    impl_.setSigma(sigmaOriginalScale);
  }
  bool setTestData(const PredictorSource& source) override {
    return impl_.setTestData(source);
  }
  void setTestOffset(const double* testOffset) override {
    impl_.setTestOffset(testOffset);
  }
  bool setData(const double* x, const double* y, std::size_t numObservations,
               const double* weights, const double* offset,
               const double* x_test, std::size_t numTestObservations,
               const double* testOffset,
               const DataReplacement& replacement = {}) override {
    return impl_.setData(x, y, numObservations, weights, offset, x_test,
                         numTestObservations, testOffset, replacement);
  }
  std::vector<std::uint8_t> rederiveStandardization(
    const std::uint8_t* replaced = nullptr,
    bool tooFewUnitsIn = false) override {
    return impl_.rederiveStandardization(replaced, tooFewUnitsIn);
  }
  // the view-taking overrides hide the base's dense convenience spellings;
  // re-expose them so a dense caller still resolves
  using SamplerBase::setPredictor;
  using SamplerBase::updatePredictor;
  PredictorUpdateResult setPredictor(
      const PredictorSource& newX, bool forceUpdate, bool updateCutPoints,
      SplitPlacement placement = SplitPlacement::byPosition,
      const StandardizationUpdate& standardization = {}) override {
    return impl_.setPredictor(newX, forceUpdate, updateCutPoints, placement,
                              standardization);
  }
  PredictorUpdateResult updatePredictor(
      const PredictorSource& newColumns, const std::size_t* columns,
      std::size_t numColumns, bool forceUpdate, bool updateCutPoints,
      SplitPlacement placement = SplitPlacement::byPosition,
      const StandardizationUpdate& standardization = {}) override {
    return impl_.updatePredictor(newColumns, columns, numColumns, forceUpdate,
                                 updateCutPoints, placement, standardization);
  }
  void setCutPoints(
      const double* const* newCutPoints, const std::uint32_t* numCutPoints,
      const std::size_t* columns, std::size_t numColumns,
      const double* currentPredictors,
      SplitPlacement placement = SplitPlacement::byPosition) override {
    impl_.setCutPoints(newCutPoints, numCutPoints, columns, numColumns,
                       currentPredictors, placement);
  }
  bool updatePredictorPerObservation(const double* newColumn,
                                     std::size_t column,
                                     bool* installed) override {
    return impl_.updatePredictorPerObservation(newColumn, column, installed);
  }
  std::unique_ptr<PredictorUpdateSession> beginPredictorUpdate(
    const double* newColumn, std::size_t column) override {
    return impl_.beginPredictorUpdate(newColumn, column);
  }
  void refuseLeafCovariateColumn(const double* newColumn,
                                 std::size_t column) const override {
    impl_.refuseLeafCovariateColumn(newColumn, column);
  }
  std::size_t currentSampleNum() const override {
    return impl_.currentSampleNum();
  }
  std::size_t savedSlotForDraw(std::size_t drawIndex) const override {
    return impl_.savedSlotForDraw(drawIndex);
  }
  const std::vector<FlatNode>& savedTree(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex) const override {
    return impl_.savedTree(chainNum, slot, treeNum, forestIndex);
  }
  const std::vector<double>& savedTreeSlopes(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex) const override {
    return impl_.savedTreeSlopes(chainNum, slot, treeNum, forestIndex);
  }
  const std::vector<std::uint64_t>& savedTreeMasks(
    std::size_t chainNum, std::size_t slot, std::size_t treeNum,
    std::size_t forestIndex) const override {
    return impl_.savedTreeMasks(chainNum, slot, treeNum, forestIndex);
  }
  void flattenTree(std::size_t chainNum, std::size_t treeNum,
                   std::vector<FlatNode>& nodes,
                   std::vector<std::uint32_t>& counts,
                   std::vector<double>* slopes,
                   std::vector<std::uint64_t>* masks,
                   std::size_t forestIndex) override {
    impl_.flattenTree(chainNum, treeNum, nodes, counts, slopes, masks,
                      forestIndex);
  }
  // as for setPredictor: the view-taking overrides hide the base's dense
  // convenience spellings, so re-expose them
  using SamplerBase::predict;
  using SamplerBase::predictVariance;
  void predict(const PredictorSource& source, std::size_t numTestObservations,
               const double* categoryOffset, std::size_t numThreads,
               double* out) override {
    impl_.predict(source, numTestObservations, categoryOffset, numThreads,
                  out);
  }
  void predictPerForest(const PredictorSource& source,
                        std::size_t numTestObservations,
                        std::size_t numThreads, double* out) override {
    impl_.predictPerForest(source, numTestObservations, numThreads, out);
  }
  void predictVariance(const PredictorSource& source,
                       std::size_t numTestObservations,
                       std::size_t numThreads, double* out) override {
    impl_.predictVariance(source, numTestObservations, numThreads, out);
  }
  void getState(SamplerStateData& state) override { impl_.getState(state); }
  bool setState(const SamplerStateData& state,
                const double* currentPredictors, bool* lengthscaleRefused,
                bool* altered, std::size_t adoptCapacity, bool force,
                bool* notClean, bool* gridDiffers) override {
    return impl_.setState(state, currentPredictors, lengthscaleRefused,
                          altered, adoptCapacity, force, notClean,
                          gridDiffers);
  }
  void setAnchor(double min, double max) override {
    impl_.setAnchor(min, max);
  }
  void getAnchor(double& min, double& max) const override {
    impl_.getAnchor(min, max);
  }
  void derivedRecords(DerivedRecords& records) const override {
    impl_.derivedRecords(records);
  }
  WarmStartResult installForests(
      const SamplerStateData& donor,
      const std::vector<std::pair<std::size_t, int>>& sampleMap,
      const double* currentPredictors, bool force = true,
      bool* altered = nullptr, WarmStartReport* report = nullptr,
      const DonorLeafShape* donorLeaves = nullptr,
      const DonorRelabeling* relabeling = nullptr) override {
    return impl_.installForests(donor, sampleMap, currentPredictors, force,
                                altered, report, donorLeaves, relabeling);
  }
  void sampleTreesFromPrior() override { impl_.sampleTreesFromPrior(); }
  void sampleNodeParametersFromPrior() override {
    impl_.sampleNodeParametersFromPrior();
  }
  void sampleVarianceForestFromPrior() override {
    impl_.sampleVarianceForestFromPrior();
  }
  PriorHyperparameterDraw sampleHyperparametersFromPrior(
      std::size_t maxForestAttempts) override {
    return impl_.sampleHyperparametersFromPrior(maxForestAttempts);
  }
  void growFromRoot(std::size_t numSweeps) override {
    impl_.growFromRoot(numSweeps);
  }
  void setNumThreads(std::size_t numThreads) override {
    impl_.setNumThreads(numThreads);
  }
  void setNumThin(std::size_t numThin) override { impl_.setNumThin(numThin); }
  void setVerbose(bool verbose, std::size_t printEvery) override {
    impl_.setVerbose(verbose, printEvery);
  }
  void setRescaleTrees(bool rescaleTrees) override {
    impl_.setRescaleTrees(rescaleTrees);
  }
  double fitScale() const override { return impl_.fitScale(); }
  GPFallbackTally gpFallbackTally() const override {
    return impl_.gpFallbackTally();
  }
  SlowCountTally slowCountTally() const override {
    return impl_.slowCountTally();
  }
  KDivergenceReport kDivergence() const override {
    return impl_.kDivergence();
  }
  LatentStepCounts latentStepCounts(std::size_t chainNum) const override {
    return impl_.latentStepCounts(chainNum);
  }
  void setLatentMethod(LatentMethod method) override {
    impl_.setLatentMethod(method);
  }
  void setLatentTestSettings(const LatentTestSettings& settings) override {
    impl_.setLatentTestSettings(settings);
  }
  void setFreshLatentsAfterChange(bool fresh) override {
    impl_.setFreshLatentsAfterChange(fresh);
  }
  void setTreeStorage(bool keepTrees, std::size_t numSamplesToStore) override {
    impl_.setTreeStorage(keepTrees, numSamplesToStore);
  }
  void setModel(const ModelParameters& model) override {
    impl_.setModel(model);
  }
  bool setForestTreePrior(std::size_t forestIndex, double base,
                          double power) override {
    return impl_.setForestTreePrior(forestIndex, base, power);
  }
  std::int32_t liveSplitOnZeroProbability(
    const double* splitProbabilities) const override {
    return impl_.liveSplitOnZeroProbability(splitProbabilities);
  }
  void setResidualPrior(const ModelParameters& model) override {
    impl_.setResidualPrior(model);
  }
  bool setFittingLeafPrior(const FittingLeafPrior& prior) override {
    return impl_.setFittingLeafPrior(prior);
  }
  bool setResidualDf(double residualDf) override {
    return impl_.setResidualDf(residualDf);
  }
  bool setNegativeBinomialShape(double shape) override {
    return impl_.setNegativeBinomialShape(shape);
  }
  bool setLeafLengthscales(const double* lengthscales, std::size_t count,
                           bool* heldBySavedDraws) override {
    return impl_.setLeafLengthscales(lengthscales, count, heldBySavedDraws);
  }
  bool setDart(const DartPrior& stated) override {
    return impl_.setDart(stated);
  }
  bool setMoveSettings(const std::vector<MoveSettings>& forestSettings,
                       const MoveSettings* varianceSettings) override {
    return impl_.setMoveSettings(forestSettings, varianceSettings);
  }
  double sumOfSquaredResiduals(std::size_t chainNum) override {
    return impl_.sumOfSquaredResiduals(chainNum);
  }
  void printTrees(const std::size_t* chainIndices,
                  std::size_t numChainIndices,
                  const std::size_t* sampleIndices,
                  std::size_t numSampleIndices, const std::size_t* treeIndices,
                  std::size_t numTreeIndices,
                  std::size_t forestIndex, bool useLiveTrees) override {
    impl_.printTrees(chainIndices, numChainIndices, sampleIndices,
                     numSampleIndices, treeIndices, numTreeIndices,
                     forestIndex, useLiveTrees);
  }

  ext_rng* rng() const override { return impl_.rng(); }
  const ColumnStore& data() const override { return impl_.data(); }
  const double* latents(std::size_t chainNum) const override {
    return impl_.latents(chainNum);
  }
  double sigma(std::size_t chainNum) const override {
    return impl_.sigma(chainNum);
  }
  double shapeParameter(std::size_t chainNum) const override {
    return impl_.shape(chainNum);
  }
  bool setForestBasis(std::size_t forestIndex, const double* values,
                      std::size_t numColumns) override {
    return impl_.setForestBasis(forestIndex, values, numColumns);
  }
  BasisRescaleResult setForestBasisRescaled(std::size_t forestIndex,
                                            const double* values,
                                            std::size_t numColumns) override {
    return impl_.setForestBasisRescaled(forestIndex, values, numColumns);
  }
  bool setForestWeights(std::size_t forestIndex,
                        const double* weights) override {
    return impl_.setForestWeights(forestIndex, weights);
  }
  ForestCalibration forestCalibration(
      std::size_t chainNum, std::size_t forestIndex) const override {
    return impl_.forestCalibration(chainNum, forestIndex);
  }
  bool setForestNamedSd(std::size_t forestIndex, double namedSd) override {
    return impl_.setForestNamedSd(forestIndex, namedSd);
  }
  bool setForestFixedK(std::size_t forestIndex, double k) override {
    return impl_.setForestFixedK(forestIndex, k);
  }
  bool setForestMapSd(std::size_t forestIndex, double sd) override {
    return impl_.setForestMapSd(forestIndex, sd);
  }
  bool setForestCoefficientPrior(std::size_t forestIndex, bool held, double df,
                                 double sd) override {
    return impl_.setForestCoefficientPrior(forestIndex, held, df, sd);
  }
  bool setActiveRows(const double* active) override {
    return impl_.setActiveRows(active);
  }
  ResponseUpdateResult rederiveScale() override {
    return impl_.rederiveScale();
  }
  bool setCounts(const int* counts, const int* trials) override {
    return impl_.setCounts(counts, trials);
  }
  bool setBinomialCounts(const double* successes,
                         const double* trials) override {
    return impl_.setBinomialCounts(successes, trials);
  }
  bool setCategoryOffset(const double* offset) override {
    return impl_.setCategoryOffset(offset);
  }
  bool setCategoryTestOffset(const double* offset) override {
    return impl_.setCategoryTestOffset(offset);
  }
  std::size_t totalAmplitudes() const override {
    return impl_.totalAmplitudes();
  }
  std::size_t numForestAmplitudes(std::size_t forestIndex) const override {
    return impl_.numForestAmplitudes(forestIndex);
  }
  bool amplitudes(std::size_t chainNum, double* out) const override {
    return impl_.amplitudes(chainNum, out);
  }
  void forestTotalFits(std::size_t chainNum, std::size_t forestIndex,
                       double* out) const override {
    impl_.forestTotalFits(chainNum, forestIndex, out);
  }
  bool fitsWithoutOffset(std::size_t chainNum, double* out) override {
    return impl_.fitsWithoutOffset(chainNum, out);
  }
  bool currentVarianceFits(std::size_t chainNum, bool test,
                           double* out) override {
    return impl_.currentVarianceFits(chainNum, test, out);
  }
  void forestVariableCounts(std::size_t chainNum, std::size_t forestIndex,
                            std::uint32_t* out) const override {
    impl_.forestVariableCounts(chainNum, forestIndex, out);
  }
  std::size_t numTreesInForest(std::size_t forestIndex) const override {
    return impl_.numTreesInForest(forestIndex);
  }

  Sampler<L, ResidT>& impl() { return impl_; }
  const Sampler<L, ResidT>& impl() const { return impl_; }

private:
  Sampler<L, ResidT> impl_;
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

/// A facade over leaf model L, or null when its creation build refused a
/// predictor cell the store cannot represent. Every factory that INGESTS
/// values mints its facade here, so the engine's own ingestion check reaches a
/// host through the null return the factories already use for a refusal - not
/// through an exception, which the hosts that raise on it cannot carry across
/// their C boundary. A factory over a pre-built store ingests nothing and
/// constructs directly.
template <IntegrableLeafModel L, typename ResidT = double, typename... Args>
inline std::unique_ptr<SamplerBase> makeIngestingFacade(Args&&... args) {
  auto sampler =
    std::make_unique<SamplerFacade<L, ResidT>>(std::forward<Args>(args)...);
  if (sampler->impl().ingestionRefused()) return nullptr;
  return sampler;
}

namespace detail {

/// createSampler's constant-leaf branch over the response families, reached
/// only after its refusals and its monotone dispatch, so it reads no
/// direction; not a factory of its own. rngs supplies one generator per
/// chain (options.numChains of them).
///
/// The opt-in fp32 running residual (options.fp32Residual) mints ONE extra
/// instantiation - the gaussian constant leaf with ResidT = float - and only
/// on that branch; every other family/leaf keeps the fp64 engine. The R bridge
/// validates the gaussian-constant-leaf gate before setting the flag; a
/// non-gaussian request never reaches the float branch.
inline std::unique_ptr<SamplerBase> createConstantLeafSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  ResponseFamily family, double sigmaEstimate, double sigmaDf,
  double sigmaRawScale, const SamplerOptions& options, ext_rng* const* rngs) {
  if (options.fp32Residual &&
      responseFacts(responseKindFor(family, options.residualDf))
        .admitsSinglePrecision)
    return makeIngestingFacade<ConstantGaussianLeaf, float>(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
  return makeIngestingFacade<ConstantGaussianLeaf>(
    x, y, numObservations, numPredictors, weights, offset, family,
    sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
}

}  // namespace detail

/// Shared designation check for the leaf-covariate dispatchers: every
/// designated column must be in range, non-categorical, and able to serve
/// contiguous raw values - the callers differ only in how they answer those
/// last two questions.
template <typename IsCategorical, typename ServesRawValues>
inline bool leafCovariateDesignationIsValid(const SamplerOptions& options,
                                            std::size_t numPredictors,
                                            IsCategorical isCategorical,
                                            ServesRawValues servesRawValues) {
  if (options.leafCovariateColumns == nullptr) return false;
  for (std::size_t k = 0; k < options.numLeafCovariates; ++k) {
    std::size_t j = options.leafCovariateColumns[k];
    if (j >= numPredictors || isCategorical(j) || !servesRawValues(j))
      return false;
  }
  return true;
}

/// Whether any predictor carries a nonzero monotone direction (the constrained
/// leaf's construction-time selector); a null spec or an all-zero vector keeps
/// the unchanged constant-leaf path. A factory that cannot honor an active
/// constraint refuses it rather than build a sampler without it.
inline bool monotoneConstraintIsActive(const SamplerOptions& options,
                                       std::size_t numPredictors) {
  if (options.monotoneDirections == nullptr) return false;
  for (std::size_t j = 0; j < numPredictors; ++j)
    if (options.monotoneDirections[j] != 0) return true;
  return false;
}

/// Whether createSampler refuses the monotone directions: a nonzero direction
/// on a subset-splitting column, whose category codes are unordered, so that
/// monotonicity is undefined on them (an ordered factor takes one, its level
/// codes being ordered); or any nonzero direction beside leaf covariates, as
/// the monotone leaf is the constant one alone.
inline bool monotoneDirectionsAreRefused(const SamplerOptions& options,
                                         std::size_t numPredictors) {
  if (!monotoneConstraintIsActive(options, numPredictors)) return false;
  if (options.numLeafCovariates != 0) return true;
  for (std::size_t j = 0; j < numPredictors; ++j)
    if (options.monotoneDirections[j] != 0 &&
        options.predictors.splitsBySubset(j))
      return true;
  return false;
}

/// Whether a heteroscedastic variance forest is refused for this model. The
/// forest routes through the per-observation weight channel, so it is admitted
/// exactly where that channel is free (ResponseFacts::precisionChannelFree):
/// gaussian, and aft, whose contained Gaussian carries a null weight pointer
/// and whose censored latents are drawn at the row's own scale rather than a
/// shared sigma. Refused for a non-constant mean leaf too, the monotone
/// instantiation included, and for a residual df stated for a kind that has
/// none, which would otherwise be dropped without a word. Every sampler factory
/// that can build one asks here, so the two cannot drift. False off a variance
/// forest, which short-circuits the monotone scan.
inline bool varianceForestIsRefused(const SamplerOptions& options,
                                    ResponseFamily family,
                                    std::size_t numPredictors) {
  if (options.numVarianceTrees == 0) return false;
  const ResponseFacts& facts =
    responseFacts(responseKindFor(family, options.residualDf));
  return !facts.precisionChannelFree ||
         (std::isfinite(options.residualDf) && !facts.carriesResidualDf) ||
         options.numLeafCovariates != 0 ||
         monotoneConstraintIsActive(options, numPredictors);
}

/// Trials are a binomial response's, refused under a kind that takes none.
inline bool trialsAreRefused(const SamplerOptions& options,
                             ResponseFamily family) {
  return options.trials != nullptr &&
         !responseFacts(responseKindFor(family, options.residualDf))
            .takesTrials;
}

/// Dispatch on the leaf model: designated leaf covariates select the
/// linear-leaf instantiation - or the GP one under options.gpLeaves - an
/// active monotone constraint the monotone constant leaf, and anything else
/// the constant leaf. Returns null on an invalid designation - a column out of
/// range, or a subset-splitting column (its category codes are unordered;
/// interact through splits instead) - which the host turns into its own
/// error. An ordered factor is admissible, entering as its standardized level
/// codes, i.e. as equally-spaced interval data. Null also on refused monotone
/// directions (monotoneDirectionsAreRefused), a refused variance forest or
/// trials, and a refused ingestion: a factor cell the store cannot represent
/// (see makeIngestingFacade).
inline std::unique_ptr<SamplerBase> createSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  ResponseFamily family, double sigmaEstimate, double sigmaDf,
  double sigmaRawScale, const SamplerOptions& options, ext_rng* const* rngs) {
  // refused before any Chain is built
  if (varianceForestIsRefused(options, family, numPredictors) ||
      trialsAreRefused(options, family) ||
      monotoneDirectionsAreRefused(options, numPredictors))
    return nullptr;
  if (monotoneConstraintIsActive(options, numPredictors))
    return makeIngestingFacade<MonotoneConstantGaussianLeaf>(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
  if (options.numLeafCovariates == 0)
    return detail::createConstantLeafSampler(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);

  // CSC-backed columns hold no contiguous raw values for a leaf model: a
  // design whose every column is CSC-backed is refused outright, a mixed one
  // per designated column
  if (predictorSourceIsAllCsc(options.predictors, numPredictors))
    return nullptr;
  if (!leafCovariateDesignationIsValid(
        options, numPredictors,
        [&](std::size_t j) { return options.predictors.splitsBySubset(j); },
        [&](std::size_t j) { return options.predictors.sourceOf(j) >= 0; }))
    return nullptr;
  if (options.gpLeaves)
    return makeIngestingFacade<GPGaussianLeaf>(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
  return makeIngestingFacade<LinearGaussianLeaf>(
    x, y, numObservations, numPredictors, weights, offset, family,
    sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
}

/// As createSampler, but over a pre-built store - typically a row-subset
/// view (ColumnStore::buildFromParent) sharing a parent's cut grid.
/// y/weights/offset match the store's observations and stay alive for the
/// sampler's lifetime; the raw-x mutation surface must not be called on the
/// result when the store holds no raw values. Designated leaf covariates
/// select the linear-leaf instantiation exactly as createSampler does, with
/// one extra requirement: the store must serve raw values for every
/// designated column (a view gathers them when built with the designation).
/// Returns null on an invalid designation, on a refused variance forest or
/// trials, and on any active monotone constraint, which no instantiation here
/// honors.
inline std::unique_ptr<SamplerBase> createSamplerOverStore(
  ColumnStore&& store, const double* y, const double* weights,
  const double* offset, ResponseFamily family, double sigmaEstimate,
  double sigmaDf, double sigmaRawScale, const SamplerOptions& options,
  ext_rng* const* rngs) {
  // as createSampler: the same refusal, so a view cannot build a composition
  // the full-data factory declines
  if (varianceForestIsRefused(options, family, store.numPredictors) ||
      trialsAreRefused(options, family) ||
      monotoneConstraintIsActive(options, store.numPredictors))
    return nullptr;
  if (options.numLeafCovariates == 0)
    return std::make_unique<SamplerFacade<ConstantGaussianLeaf>>(
      std::move(store), y, weights, offset, family, sigmaEstimate, sigmaDf,
      sigmaRawScale, options, rngs);

  if (!leafCovariateDesignationIsValid(
        options, store.numPredictors,
        [&](std::size_t j) { return store.splitsBySubset(j); },
        [&](std::size_t j) { return store.rawColumn(j) != nullptr; }))
    return nullptr;
  if (options.gpLeaves)
    return std::make_unique<SamplerFacade<GPGaussianLeaf>>(
      std::move(store), y, weights, offset, family, sigmaEstimate, sigmaDf,
      sigmaRawScale, options, rngs);
  return std::make_unique<SamplerFacade<LinearGaussianLeaf>>(
    std::move(store), y, weights, offset, family, sigmaEstimate, sigmaDf,
    sigmaRawScale, options, rngs);
}

/// A K-forest combining sampler, bcf's two-forest shape
/// being its K = 2 instance: constant-leaf only, so the single instantiation -
/// the family rides the spec and selects a runtime response model, exactly as
/// it does on the single-forest path. rngs supplies one generator per chain.
/// Returns null on any active monotone constraint, which the instantiation
/// does not honor, and on a kind of response the coupling does not take
/// (ResponseFacts::admittedByAmplitudeCoupling).
inline std::unique_ptr<SamplerBase> createAmplitudeSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  double sigmaEstimate, double sigmaDf, double sigmaRawScale,
  const SamplerOptions& options, const AmplitudeSpec& spec,
  ext_rng* const* rngs) {
  // only the single-forest chain builds a variance forest and only
  // createSampler a monotone leaf, so accepting either at these two factories
  // would drop it silently
  if (options.numVarianceTrees > 0 ||
      monotoneConstraintIsActive(options, numPredictors))
    return nullptr;
  // the doors: Student-t errors need their df block, ordinal its threshold
  // block and nbinom its shape block shown to interleave with the amplitude
  // block, and aft, which draws sigma, its censoring status threaded here. Each
  // is refused rather than built as a gaussian response
  if (!responseFacts(responseKindFor(spec.family, options.residualDf))
         .admittedByAmplitudeCoupling)
    return nullptr;
  if (trialsAreRefused(options, spec.family)) return nullptr;
  return makeIngestingFacade<ConstantGaussianLeaf>(
    x, y, numObservations, numPredictors, weights, offset, sigmaEstimate,
    sigmaDf, sigmaRawScale, options, spec, rngs);
}

/// A K-forest multinomial (softmax) sampler: constant-leaf only, so the
/// single instantiation. rngs supplies one generator per chain. Returns null
/// on any active monotone constraint, as createAmplitudeSampler does.
inline std::unique_ptr<SamplerBase> createMultinomialSampler(
  const double* x, std::size_t numObservations, std::size_t numPredictors,
  const SamplerOptions& options, const MultinomialSpec& spec,
  ext_rng* const* rngs) {
  // as createAmplitudeSampler; its counts ride the spec, never trials
  if (options.numVarianceTrees > 0 || options.trials != nullptr ||
      monotoneConstraintIsActive(options, numPredictors))
    return nullptr;
  return makeIngestingFacade<ConstantGaussianLeaf>(
    x, numObservations, numPredictors, options, spec, rngs);
}

}  // namespace bartcore

#endif  // BARTCORE_FACADE_HPP
