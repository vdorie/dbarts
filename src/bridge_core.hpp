#ifndef BRIDGE_CORE_HPP
#define BRIDGE_CORE_HPP

// What every surface over the engine shares - the sampler's holder and its
// registered hooks, the refusals, the predictor description's translation -
// with no R in it: no R header, no R call, so it compiles where there is no R.
// The half that takes and returns R objects is R_interface_bartcore_common.hpp.
// Definitions live in bridge_core.cpp.

#include <algorithm>  // copy
#include <cmath>      // isfinite
#include <cstddef>    // size_t
#include <cstdint>    // int32_t, uint64_t
#include <exception>  // exception_ptr
#include <functional> // function
#include <limits>     // numeric_limits
#include <memory>     // unique_ptr
#include <string>
#include <thread>     // this_thread, thread::id
#include <utility>    // move
#include <vector>

#include <external/random.h> // ext_rng

#include <dbarts/dbarts.h> // dbarts_draw, dbarts_draw_callback

#include "bartcore/bartcore.hpp"

#include "host.hpp"
#include "kept_draws.hpp"
#include "refusal.hpp"

namespace bartcore_bridge {

/// Copies the engine's per-draw struct into the SHIPPED one, field for field.
/// The engine never sees dbarts.h and the shipped layout is frozen, so this is
/// the one place the two meet: a channel added to one and not the other leaves
/// a stale value here, and nothing downstream would say so. structSize is the
/// LIBRARY's sizeof, which is how a consumer built against a newer header
/// learns that a field it knows is not filled.
inline void fillShippedDraw(dbarts_draw& draw, const bartcore::DrawInfo& info) {
  draw.structSize = sizeof(dbarts_draw);
  draw.chainIndex = info.chainIndex;
  draw.drawIndex = info.drawIndex;
  draw.numObservations = info.numObservations;
  draw.numTestObservations = info.numTestObservations;
  draw.numPredictors = info.numPredictors;
  draw.numFittedValuesPerObservation = info.numReportedLocations;
  draw.numVariableCountForests = info.numVariableCountForests;
  draw.numForests = info.numForests;
  draw.numAmplitudes = info.numAmplitudes;
  draw.numOrdinalThresholds = info.numOrdinalThresholds;
  draw.train = info.train;
  draw.test = info.test;
  draw.varianceFits = info.varianceFits;
  draw.varianceTestFits = info.varianceTestFits;
  draw.forestFits = info.forestFits;
  draw.glue = info.glue;
  draw.splitProbabilities = info.splitProbabilities;
  draw.logLikelihood = info.logLikelihood;
  draw.ordinalThresholds = info.ordinalThresholds;
  draw.varcount = info.varcount;
  draw.latents = info.latents;
  draw.sigma = info.sigma;
  draw.k = info.k;
  draw.shape = info.shape;
  draw.residualDf = info.residualDf;
}

/// What one run puts between a chain and the callback registered on it. A C++
/// exception out of the callback is caught at the call, on every thread, and
/// kept for its chain, the call then answering -1, a failure. A jump of the
/// surrounding language's (bartcore_host::PendingJump) is caught there too, on
/// the run's own thread alone: a worker has no jump that can be caught, so
/// there the callback must not make one.
class CallbackGuard {
public:
  /// Readies the guard for a run of \p numChains chains entered on this thread,
  /// before any worker starts. With \p protectJumps the run's caller promises
  /// to resume a PendingJump that leaves it.
  void prepareRun(std::size_t numChains, bool protectJumps) {
    thrown_.assign(numChains, nullptr);
    jumpThread_ = protectJumps ? std::this_thread::get_id() : std::thread::id();
  }

  /// The value \p callback() returns, called for \p chain on whichever thread
  /// runs it. Allocates nothing where the callback throws nothing.
  template <typename Callback>
  int call(std::size_t chain, Callback&& callback) {
    struct Frame {
      Callback& callback;
      std::exception_ptr& thrown;
      int result;
    } frame{callback, thrown_[chain], -1};
    void (*const body)(void*) = [](void* data) {
      Frame& held = *static_cast<Frame*>(data);
      try {
        held.result = held.callback();
      } catch (...) {
        held.thrown = std::current_exception();
      }
    };
    // the id of no thread where the run protects none
    if (std::this_thread::get_id() == jumpThread_)
      bartcore_host::callProtected(body, &frame);
    else
      body(&frame);
    return frame.result;
  }

  /// What the callback threw on \p chain, null where it threw nothing.
  std::exception_ptr thrown(std::size_t chain) const { return thrown_[chain]; }

  /// Lets go of every exception kept, whose type may be another library's.
  void release() {
    for (std::exception_ptr& held : thrown_) held = nullptr;
  }

private:
  std::vector<std::exception_ptr> thrown_;
  std::thread::id jumpThread_{};
};

/// A registered flat-C draw callback and the context handed back to it: what
/// dbarts_sampler_setDrawCallback copies into the sampler, and what the R run
/// entry builds for the length of one run around a compiled fit callback's
/// wrapper. BOTH routes go through it, so a callback sees one layout however
/// it was registered.
struct ShippedDrawHook {
  dbarts_draw_callback fn = nullptr;
  void* context = nullptr;
  /// The dbarts_draw_channel flags the callback reads.
  unsigned int channels = 0;
  CallbackGuard guard{};

  /// The setter's whole semantics: a null function CLEARS, dropping the
  /// context and channels with it so nothing cleared still holds a caller's
  /// pointer, and a second registration REPLACES all three. Nothing is called
  /// through fn here, so a wrong pointer crashes at the first draw of the next
  /// run.
  void set(dbarts_draw_callback function, void* callerContext,
           unsigned int readChannels) {
    fn = function;
    context = function == nullptr ? nullptr : callerContext;
    channels = function == nullptr ? 0 : readChannels;
  }

  /// Readies the registration for one run, on the run's own thread before it
  /// starts, and returns the engine-facing hook, empty while nothing is
  /// registered. The hook borrows THIS object, so it must not outlive it.
  /// \p protectJumps is CallbackGuard::prepareRun's.
  bartcore::DrawHook prepareRun(std::size_t numChains, bool protectJumps);
};

/// The engine hook's body: one per-draw stack copy into the shipped layout,
/// which is what keeps the engine header-agnostic. It takes no lock - it runs
/// on whichever thread owns the chain - and hands the callback's return
/// straight back to the engine, which reads its sign.
inline int shippedDrawTrampoline(void* context,
                                 const bartcore::DrawInfo* info) {
  ShippedDrawHook& hook = *static_cast<ShippedDrawHook*>(context);
  dbarts_draw draw;
  fillShippedDraw(draw, *info);
  return hook.guard.call(info->chainIndex, [&hook, &draw]() {
    return hook.fn(hook.context, &draw);
  });
}

inline bartcore::DrawHook ShippedDrawHook::prepareRun(std::size_t numChains,
                                                      bool protectJumps) {
  if (fn == nullptr) return bartcore::DrawHook();
  guard.prepareRun(numChains, protectJumps);
  return bartcore::DrawHook{shippedDrawTrampoline, this, channels};
}

// the engine's channel bits are the header's flags, so a registration's
// channels pass through unconverted
#define DBARTS_ASSERT_DRAW_CHANNEL(flag, engineBit) \
  static_assert(static_cast<unsigned int>(flag) == bartcore::engineBit, \
                #flag " is not its engine bit");
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_TRAIN, drawTrain)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_TEST, drawTest)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_VARIANCE, drawVariance)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_FOREST_FITS, drawForestFits)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_GLUE, drawGlue)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_SPLIT_PROBABILITIES,
                           drawSplitProbabilities)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_LOG_LIKELIHOOD, drawLogLikelihood)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_ORDINAL_THRESHOLDS,
                           drawOrdinalThresholds)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_VARCOUNT, drawVariableCounts)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_LATENTS, drawLatents)
DBARTS_ASSERT_DRAW_CHANNEL(DBARTS_DRAW_ALL, drawAllChannels)
#undef DBARTS_ASSERT_DRAW_CHANNEL

/// What a chain view's internal pointer names for the length of one hook call:
/// the engine's chain, the offset buffer it borrows once the hook writes one,
/// and the run's answer to whether sigma is pinned.
struct ChainViewTarget {
  bartcore::ChainView& chain;
  double* offset;
  std::size_t numObservations;
  bool sigmaIsPinned;
};

/// dbarts_chain_view's setOffset: a copy into the chain's own buffer, which the
/// chain then borrows, the transform held. The buffer may be the one the chain
/// already reads, which every response's offset install admits.
inline dbarts_status chainViewSetOffset(dbarts_chain_view* view,
                                        const double* offset) {
  ChainViewTarget& target = *static_cast<ChainViewTarget*>(view->internal);
  for (std::size_t i = 0; i < target.numObservations; ++i)
    if (!std::isfinite(offset[i])) return DBARTS_INVALID_ARGUMENT;
  std::copy(offset, offset + target.numObservations, target.offset);
  target.chain.setOffsetHoldingScale(target.offset);
  return DBARTS_OK;
}

/// dbarts_chain_view's setSigma, on dbarts_sampler_setSigma's rule for one
/// chain: the pinned answer first, then the value.
inline dbarts_status chainViewSetSigma(dbarts_chain_view* view,
                                       double sigma) {
  ChainViewTarget& target = *static_cast<ChainViewTarget*>(view->internal);
  if (target.sigmaIsPinned) return DBARTS_UNSUPPORTED;
  if (!std::isfinite(sigma) || sigma <= 0.0) return DBARTS_INVALID_ARGUMENT;
  target.chain.setSigma(sigma);
  return DBARTS_OK;
}

/// dbarts_chain_view's drawSharedLevelShift: the caller's factor refused
/// before anything is touched where it is not a factor at all, an infinite
/// precision included; then the move on the chain, which writes the lowered
/// offset into the buffer setOffset writes and installs it. The shift is
/// written only on success.
inline dbarts_status chainViewDrawSharedLevelShift(dbarts_chain_view* view,
                                                   double precision,
                                                   double location,
                                                   double* shift) {
  ChainViewTarget& target = *static_cast<ChainViewTarget*>(view->internal);
  if (!std::isfinite(precision) || precision < 0.0 ||
      !std::isfinite(location))
    return DBARTS_INVALID_ARGUMENT;
  double drawn;
  switch (target.chain.drawSharedLevelShift(precision, location,
                                            target.offset, &drawn)) {
  case bartcore::LevelShiftOutcome::done:
    *shift = drawn;
    return DBARTS_OK;
  case bartcore::LevelShiftOutcome::unsupported:
    return DBARTS_UNSUPPORTED;
  case bartcore::LevelShiftOutcome::invalid:
    return DBARTS_INVALID_ARGUMENT;
  }
  return DBARTS_INVALID_ARGUMENT;
}

/// A registered flat-C sweep hook, its context, and the per-chain offset
/// buffers its chain views write. Nothing here calls R: the hook and the
/// view's operations run on whichever thread owns the chain.
struct ShippedSweepHook {
  dbarts_sweep_hook fn = nullptr;
  void* context = nullptr;
  /// One numObservations buffer per chain, which the chain borrows once its
  /// hook writes an offset; empty while nothing is registered. Nested, so a
  /// borrowed pointer survives the outer vector's growth.
  std::vector<std::vector<double>> chainOffsets;
  /// The run's row count and pinned-sigma answer, read by every view.
  std::size_t numObservations = 0;
  bool sigmaIsPinned = false;
  CallbackGuard guard{};

  /// ShippedDrawHook::set's semantics, with a buffer per chain: a null
  /// function CLEARS, dropping the context and the buffers, and the caller
  /// first puts every chain back on the sampler-wide offset, since a chain may
  /// borrow one; a registration sizes the buffers before it takes \p function
  /// and \p callerContext, so an allocation that fails registers nothing new.
  void set(dbarts_sweep_hook function, void* callerContext,
           std::size_t numChains, std::size_t rows) {
    if (function == nullptr) {
      fn = nullptr;
      context = nullptr;
      std::vector<std::vector<double>>().swap(chainOffsets);
      return;
    }
    resize(numChains, rows);
    fn = function;
    context = callerContext;
  }

  /// Readies the registration for one run and returns the engine-facing hook,
  /// empty while nothing is registered: sizes each chain's buffer to \p rows
  /// and pins the run's answer to whether sigma is fixed. The run's caller
  /// resumes a PendingJump that leaves it. Called on the run's
  /// own thread before it starts, so no view allocates: a buffer is resized
  /// only where the row count moved, which only a sampler-wide install does,
  /// one that leaves no chain borrowing a buffer. The hook borrows THIS
  /// object, so it must not outlive it.
  bartcore::SweepHook prepareRun(std::size_t numChains, std::size_t rows,
                                 bool pinned);

private:
  void resize(std::size_t numChains, std::size_t rows) {
    chainOffsets.resize(numChains);
    for (std::vector<double>& buffer : chainOffsets) buffer.resize(rows);
    numObservations = rows;
  }
};

/// The engine hook's body: a view of the chain on this thread's stack, handed
/// to the registered function.
inline int shippedSweepTrampoline(void* context, bartcore::ChainView& chain,
                                  std::size_t chainIndex,
                                  std::size_t sweepIndex, bool isBurnIn) {
  ShippedSweepHook& hook = *static_cast<ShippedSweepHook*>(context);
  ChainViewTarget target{chain, hook.chainOffsets[chainIndex].data(),
                         hook.numObservations, hook.sigmaIsPinned};
  dbarts_chain_view view;
  view.structSize = sizeof(dbarts_chain_view);
  view.chainIndex = chainIndex;
  view.numObservations = hook.numObservations;
  view.internal = &target;
  view.setOffset = &chainViewSetOffset;
  view.setSigma = &chainViewSetSigma;
  view.drawSharedLevelShift = &chainViewDrawSharedLevelShift;
  return hook.guard.call(chainIndex, [&hook, &view, sweepIndex, isBurnIn]() {
    return hook.fn(hook.context, &view, sweepIndex, isBurnIn ? 1 : 0);
  });
}

inline bartcore::SweepHook ShippedSweepHook::prepareRun(std::size_t numChains,
                                                        std::size_t rows,
                                                        bool pinned) {
  if (fn == nullptr) return bartcore::SweepHook();
  resize(numChains, rows);
  sigmaIsPinned = pinned;
  guard.prepareRun(numChains, true);
  return bartcore::SweepHook{shippedSweepTrampoline, this};
}

/// The per-chain generators a sampler borrows, owned: each one is destroyed
/// with its owner, however the owner ends. A creation route keeps one in its
/// unwind-protected closure from the moment the first generator exists, so an
/// R error or an exception on the way to a published holder frees them, and
/// the holder takes them over by move. Move-only; a moved-from owner holds no
/// chains.
class ChainRngs {
public:
  ChainRngs() = default;
  /// \p numChains empty slots, each to be filled by the caller.
  explicit ChainRngs(std::size_t numChains) : rngs_(numChains, nullptr) {}
  ~ChainRngs() { reset(); }

  ChainRngs(ChainRngs&& other) noexcept : rngs_(std::move(other.rngs_)) {
    other.rngs_.clear();
  }
  ChainRngs& operator=(ChainRngs&& other) noexcept {
    if (this != &other) {
      reset();
      rngs_.swap(other.rngs_);
    }
    return *this;
  }
  ChainRngs(const ChainRngs&) = delete;
  ChainRngs& operator=(const ChainRngs&) = delete;

  /// The array the engine's factories borrow, one generator per chain.
  ext_rng** data() { return rngs_.data(); }
  ext_rng*& operator[](std::size_t chain) { return rngs_[chain]; }

  /// Destroys every generator, last chain first, and releases the storage.
  void reset() {
    for (std::size_t c = rngs_.size(); c > 0; --c)
      if (rngs_[c - 1] != nullptr) ext_rng_destroy(rngs_[c - 1]);
    std::vector<ext_rng*>().swap(rngs_);
  }

private:
  std::vector<ext_rng*> rngs_;
};

/// What the flat entries have set on a sampler since the R object last copied
/// it in, so a set allocates nothing. The response and the two offsets are
/// marks, read into the R object's data (bartcore_flatSets): the values are the
/// ones in force when they are copied, so a set from R in between, which writes
/// the R data itself, needs no mark and clears none. The sigma is read into its
/// model (bartcore_flatSigma) and cleared apart, since the two are read at
/// different times; it is the value itself, 0 for none, as a sweep hook may
/// have moved a chain's own sigma off it by the time it is read.
struct FlatSets {
  bool response = false, offset = false, testOffset = false;
  double sigma = 0.0;
};

/// What dbarts_sampler_getInfo says of a sampler, in the shipped structs: the
/// fields a caller sets are left 0 here, and the forests' elements lie beside.
struct SamplerFacts {
  dbarts_sampler_info info{};
  std::vector<dbarts_forest_info> forests{};

  /// Reads them from \p sampler as it stands, on its own thread and outside
  /// its run. Allocates only for more forests than it has held.
  void read(const bartcore::SamplerBase& sampler);
};

} // namespace bartcore_bridge

/// The bridge's per-sampler holder, and - under this exact name - the opaque
/// handle the flat C API declares (inst/include/dbarts/dbarts.h), so the
/// address in a dbartsSampler object's external pointer IS what a consumer
/// passes to the flat entries. It is named at global scope for that reason
/// alone; the bridge spells it BartcoreHolder throughout.
///
/// \c sampler is null on exactly one state: dbarts_sampler_destroy has
/// released the engine early. Every R entrance reads that as a dead pointer,
/// which is the state the R5 object re-creates from a stored state or refuses
/// in.
struct dbarts_sampler_t {
  std::unique_ptr<bartcore::SamplerBase> sampler;
  // one per chain, borrowed by the sampler; members are destroyed in reverse
  // order, so these go before it, which is safe because the sampler's
  // teardown draws nothing
  bartcore_bridge::ChainRngs rngs;
  bool keepTrainingFits;

  // The flat C API's registered per-draw observer
  // (dbarts_sampler_setDrawCallback), in force for every run through the
  // handle until it is cleared or replaced.
  // Empty by default, so a sampler nobody registered against installs no hook
  // and runs exactly as it did before the entry existed. It is NOT part of a
  // saved state: a re-created engine starts with nothing registered.
  bartcore_bridge::ShippedDrawHook drawHook{};
  // The flat C API's registered per-sweep hook (dbarts_sampler_setSweepHook)
  // and the per-chain offsets its views write, on the draw hook's rule: not
  // part of a saved state, a copy or the R object's data.
  bartcore_bridge::ShippedSweepHook sweepHook{};
  // The sets made through the flat C API that the R object does not show yet.
  bartcore_bridge::FlatSets flatSets{};
  // What the draws whose trees the sampler keeps hold beside them.
  bartcore_bridge::KeptDraws keptDraws{};

  // What the sampler was as the run in flight began, which
  // dbarts_sampler_getInfo answers with until it is over: the live facts read
  // what chain 0 writes as it runs. Its storage is kept for the next run.
  bartcore_bridge::SamplerFacts runFacts{};

  /// Runs the sampler, as SamplerBase::run does with the same arguments, having
  /// noted its facts first and keeping what keptDraws holds of each draw.
  /// Every run of a held sampler goes through here.
  bool run(std::size_t numBurnIn, std::size_t numSamples,
           bartcore::Results& results,
           const std::function<bool()>& pollInterrupt,
           const bartcore::SweepHook& onSweep = {},
           const bartcore::DrawHook& onDraw = {},
           bartcore::CallbackStop* callbackStop = nullptr) {
    // a run inside a run is the engine's to refuse, touching nothing here
    bartcore::DrawHook drawHook = onDraw;
    if (!isRunning()) {
      runFacts.read(*sampler);
      if (numSamples > 0)
        drawHook = keptDraws.prepareRun(sampler->shape(),
                                        sampler->currentSampleNum(), onDraw);
    }
    return sampler->run(numBurnIn, numSamples, results, pollInterrupt, onSweep,
                        drawHook, callbackStop);
  }

  /// Whether a run of this sampler is in flight, on any thread, false once the
  /// engine was released. One relaxed load.
  bool isRunning() const { return sampler != nullptr && sampler->isRunning(); }

  // COPY-ON-SET: the four value vectors the engine borrows for the sampler's
  // lifetime. No R vector and no flat caller's array is ever retained. Every
  // creation sizes all four, whether the specification fills them or not, so a
  // later set is a copy into storage that already exists (see adoptVector); a
  // multinomial one, which takes no y and no flat offset, sizes the weights
  // alone. Default-initialized so the creation site lists only the three fields
  // above and every owned buffer defaults to empty (no partial-aggregate
  // hazard).
  std::vector<double> ownedResponse{}, ownedWeights{}, ownedOffset{},
                      ownedTestOffset{};

  // one owned per-forest observation weight vector per forest, borrowed by the
  // chains. The NESTING is load-bearing: a flat numForests * n buffer would
  // dangle every installed pointer the moment it were resized, whereas growing
  // the outer vector MOVES the inner vectors without relocating their heap
  // storage, so an already-installed pointer survives.
  std::vector<std::vector<double>> ownedForestWeights{};

  // multinomial holds an owned copy of the category-major n x K count matrix
  // and the per-observation trials the combiner borrows for the sampler's
  // lifetime (the single-trial label entry builds a one-hot counts matrix)
  std::vector<int> ownedCounts{}, ownedTrials{};

  // a binomial (logistic) sampler's per-row trials, borrowed by the response
  // beside its successes in ownedResponse; empty for every other sampler
  std::vector<double> ownedBinomialTrials{};

  // and, when one is installed, an owned copy of the n x K category offset the
  // combiner borrows in the same layout. Empty means none: the bridge reads
  // emptiness as the sampler's "carries a category offset" answer, since the
  // engine's own probe is a capability rather than a state.
  std::vector<double> ownedCategoryOffset{};

  // the test-side twin, nTest x K over the CURRENT test rows, likewise borrowed
  // and likewise empty for none. A separate buffer because it describes
  // different rows: nothing derives one from the other, which is why replacing
  // the test rows under one is refused rather than reinterpreted.
  std::vector<double> ownedCategoryTestOffset{};

  // whether the flat run has raised its slow-count warning on this holder,
  // which lives as long as the engine handle. The flags are LAST, because
  // the creation site and the tests build the holder by positional aggregate
  // initialization: a member placed anywhere else would shift every
  // initializer after it.
  bool slowCountWarned = false;
  // whether a run has reported a k that grew without bound, and the engine's
  // k-prior revision it reported under: a later change to k's prior re-arms
  // the report. Both routes read them, since they share the holder.
  bool kDivergenceWarned = false;
  std::size_t kDivergenceRevision = 0;
  // whether the R setters have said that a re-derivation kept a scale in
  // force (the response's, a leaf covariate's or a numeric basis's), which
  // they say once per holder. Only the R entries read or set
  // it: a flat entry returns its status and spends nothing.
  bool scaleKeptWarned = false;
  // whether the flat run has warned that a Polya-Gamma draw kept its value
  // on a close call, which it does once per holder
  bool closeCallsWarned = false;
  // whether dbarts_sampler_create made this holder, whose caller then frees it
  // whole; an R object's finalizer frees every other
  bool ownedByCaller = false;
};

namespace bartcore_bridge {

using BartcoreHolder = ::dbarts_sampler_t;

/// Throws the failure \p stop holds, a registered callback's of \p holder's
/// sampler, as a Refusal of DBARTS_CALLBACK_FAILED in the words the header
/// states: which callback, its chain counted from 1, and what it returned or
/// threw. Lets go of the exceptions the run kept.
[[noreturn]] void refuseCallbackFailure(BartcoreHolder& holder,
                                        const bartcore::CallbackStop& stop);

// The warnings a finished run leaves are read outside the entry's guard, one
// at a time, each marked given just before it is: R may turn one into an error,
// and those after it are then still due at the next run. So nothing here
// throws, and what is written owns nothing.

/// Whether the flat run is to warn of slow leaf-order counts, which it does
/// once per holder and marks done here; the counts are written to \p tally.
bool slowCountWarningDue(BartcoreHolder& holder,
                         bartcore::SlowCountTally& tally) noexcept;

/// Whether a run is to report chains whose k grew without bound, which it does
/// once per holder under the k priors in force and marks done here; they are
/// written to \p report.
bool kDivergenceWarningDue(BartcoreHolder& holder,
                           bartcore::KDivergenceReport& report) noexcept;

/// Whether the flat run is to warn of close calls, which it does once per
/// holder and marks done here; the sampler's since it started, every chain's,
/// are written to \p closeCalls.
bool closeCallWarningDue(BartcoreHolder& holder,
                         std::uint64_t& closeCalls) noexcept;

/// The close calls of every chain of \p sampler since it started, summed.
std::uint64_t totalCloseCalls(const bartcore::SamplerBase& sampler) noexcept;

/// Copies \p count values into \p owned and returns the pointer the engine
/// borrows, resizing only where the buffer is not already that wide: a creation
/// sizes every buffer a later set can fill, so an ordinary set allocates
/// nothing, which is the no-allocation-after-creation guarantee the flat C
/// header states. An R conduit that MOVES a count sizes the buffers to it,
/// whether or not it brings values for them.
/// A null \p values installs nothing and returns null, which is the removal
/// the offset conduits admit. Any other returns an address that is not null,
/// a \p count of zero included: an offset over no rows is not one removed.
const double* adoptVector(std::vector<double>& owned, const double* values,
                          std::size_t count);

/// Errors unless every replacement value for a categorical column is an
/// existing category code; ordinal columns pass through.
void validateColumnValues(const bartcore::ColumnStore& store,
                          std::size_t column,
                          bartcore::DenseColumnValues values,
                          std::size_t numValues);

/// True on a multi-forest sampler (BCF, numForests >= 2), the condition
/// refuseMultiForestMutation raises on. Stated apart from the raiser because
/// the flat C API answers this refusal through a return value rather than a
/// longjmp; one predicate, two channels.
bool isMultiForest(const bartcore::SamplerBase& sampler);

/// Errors on a multi-forest sampler (BCF, numForests >= 2) asked for a
/// whole-data or whole-model mutation (setData, setModel), which would leave
/// its forests on another data set's bases or an uncalibrated prior.
/// setResponse and setWeights are governed by
/// refuseMultiForestResponseMutation below, not this guard. caller labels
/// the error.
void refuseMultiForestMutation(const bartcore::SamplerBase& sampler,
                               const char* caller);

/// Errors on a multi-forest sampler (numForests >= 2) asked to seed its
/// forests from a DONOR (installForests), which would ANSWER rather than raise,
/// with a miscalibrated fit and not a word. The other initialization,
/// grow-from-root, is not refused. The R5 method raises its own wording ahead
/// of this guard. caller labels the error.
void refuseMultiForestWarmStart(const bartcore::SamplerBase& sampler,
                                const char* caller);

/// The response-side conduits refuseMultiForestResponseMutation covers. They
/// carry one rule and differ only in what a refusal names and in whether the
/// conduit has a scale to pin: weights have none unless the call asks for the
/// transform to be re-derived over the rows they leave in. activeRows is the
/// mask, which no coupling fixes: it is named here for that request alone.
enum class ResponseConduit { response, offset, weights, activeRows };

/// True where a coupling fixes every response-side conduit at creation, which
/// is refuseMultiForestResponseMutation's first arm alone: the sampler caches
/// something per forest across sweeps rather than re-deriving it. Takes the
/// shape rather than the sampler so a caller reading it for other reasons pays
/// for one shape(), and the flat C API answers this arm through its return
/// value. The second arm - a scale update against a pinned transform - is NOT
/// covered here: it depends on the conduit and on updateScale, and it stays a
/// raise on both surfaces.
bool responseConduitIsFixed(const bartcore::SamplerShape& shape);

/// Errors on a multi-forest sampler (numForests >= 2) that either fixes
/// conduit at creation - its coupling caches something per forest across
/// sweeps rather than re-deriving it (!supportsResponseMutation) - or was asked
/// to move the response transform its per-forest leaf calibrations are stated
/// against (any updateScale but FALSE, which a weight or mask call that asks
/// for no re-derivation passes). The mask conduit is held to that second
/// condition alone, and a coupling that owns its counts takes even that
/// request on the mask, having no transform to move. The one multi-forest
/// mutation family that is opt-in rather than refused; both the R bridge and
/// the flat C API guard with this, so the two surfaces cannot state different
/// rules. A coupling whose response is its own
/// count matrix (bartcore::CountsCoupling) is still refused here -
/// no conduit of this shape can express that response - but the refusal names
/// the channel that can. caller labels the error.
void refuseMultiForestResponseMutation(const bartcore::SamplerBase& sampler,
                                       const char* caller,
                                       ResponseConduit conduit,
                                       int updateScale);

/// True for a sampler with Gaussian-process leaves whose store holds at least
/// one saved draw. Such a draw is a set of kernel weights with no mean term:
/// it replays only under the covariate standardization and response range it
/// was drawn with, and nothing can restate it under another. A store that
/// keeps trees and has recorded none, or one a warm start emptied, is not
/// such a sampler.
bool holdsSavedGPDraws(const bartcore::SamplerShape& shape);

/// Errors on a sampler that holdsSavedGPDraws, of a family with a response
/// scale (gaussian, Student-t, aft, nbinom), asked to re-derive its response
/// range (any updateScale but an explicit FALSE), whatever the new response or
/// offset: a refusal that read the values would pass one call and stop the
/// next identical one a sweep later. A family with no scale (probit, logistic,
/// ordinal) has none to re-derive, so it is not refused. Raised before a value
/// is read, so the sampler and its saved draws are untouched. Both the R
/// bridge and the flat C API guard with this, beside
/// refuseMultiForestResponseMutation. caller labels the error.
void refuseSavedGPDrawReanchor(const bartcore::SamplerBase& sampler,
                               const char* caller, int updateScale);

/// Errors on a sampler of a family with a response scale whose chains hold
/// offsets a sweep hook wrote (SamplerBase::chainsHoldOwnOffsets), asked to
/// re-derive the response transform (any updateScale but an explicit FALSE),
/// since no one response transform fits chains on their own offsets. Raised
/// before anything is installed. A sampler-wide offset swap at updateScale true
/// is not refused: it hands every chain one offset. caller labels the error.
void refuseChainOffsetRederivation(const bartcore::SamplerBase& sampler,
                                   const char* caller, int updateScale);

/// The header's dbarts_family for \p kind, Student-t errors as STUDENT, which
/// is what a dbarts_sampler_spec calls them.
int familyCodeOf(bartcore::ResponseKind kind);

/// Errors on a weight vector its family cannot carry: probit and ordinal on
/// any element other than 0 and 1, which are membership composed with the
/// active-row mask (a weighted truncated-normal latent likelihood is not a
/// coherent model), logistic on any element that is not finite, non-negative and
/// no larger than bartcore::maximumCount, a 0 a row out, since its weights are
/// observation counts, whole or not (a count multiplies the shape of its
/// PG(w, psi) latent), nbinom on any element that is not a finite non-negative
/// whole number, its weights also counts and a 0 a row out, and gaussian on any
/// element that is not finite and non-negative, since a case weight is a
/// precision multiplier there and a negative one subtracts information from a
/// leaf's sufficient statistics. numObservations sizes the per-family scan, and
/// caller names the entry in the cap's refusal; a null weights pointer is a
/// no-op. Called at creation and on every conduit that installs weights
/// afterwards, so one text states the rule wherever it is enforced. The R layer
/// states it first; these errors stand behind it.
void enforceBinaryWeightPolicy(bartcore::ResponseKind kind,
                               const double* weights,
                               std::size_t numObservations, const char* caller);

/// Errors on a count past bartcore::maximumCount in the one phrasing every
/// such refusal shares: "<caller>: family "<family>" requires <what> no larger
/// than 1000000; <reason>".
[[noreturn]] void refuseCountOverCap(const char* caller, const char* family,
                                     const char* what, const char* reason);

/// refuseCountOverCap for a caller held to the bound of \p other, which
/// states the reason: "...no larger than 1000000, as <other> does".
[[noreturn]] void refuseCountOverCapAs(const char* caller, const char* family,
                                       const char* what, const char* other);

/// Errors where a row of count w > 1 would draw more than
/// bartcore::maximumCount Polya-Gamma units per sweep: w (y + r) on nbinom,
/// \p shape the fixed r, NBShapePrior::costBound() read instead where
/// \p drawsShape.
/// At w = 1 today's caps on y and r stand. Null weights or y are a no-op.
void refuseWeightedCountsOverCap(const char* caller, const double* weights,
                                 const double* y, std::size_t numObservations,
                                 double shape, bool drawsShape);

/// Errors where a binomial row has more than bartcore::maximumCount trials.
void refuseTrialsOverCap(const char* caller, const double* trials,
                         std::size_t numObservations);

/// Errors where a binomial row of weight w > 1 would draw more than
/// bartcore::maximumCount Polya-Gamma units per sweep, w times its trials;
/// at w = 1 the trials' own cap stands. Null weights or trials are a no-op.
void refuseWeightedTrialsOverCap(const char* caller, const double* weights,
                                 const double* trials,
                                 std::size_t numObservations);

/// Errors on a post-creation case-weight change under the family that carries
/// no weights at all, aft. gaussian, logistic and nbinom are accepted - a
/// count swap is a model change with a defined meaning, since the counts are
/// the Polya-Gamma shape and the engine redraws the latents against them -
/// and probit and ordinal a change of their 0/1 membership; each is held to
/// the creation policy by enforceBinaryWeightPolicy above. The flat C API has
/// no weight entry, so the R bridge's weight conduits are its only callers.
void refuseBinaryWeightChange(const bartcore::SamplerBase& sampler);

/// Errors on a response value outside the family's support, the post-creation
/// half of the rule the R surface (R/spec.R) enforces when the sampler is
/// built: 0/1 for probit and logistic, a logistic response's successes whole
/// and from 0 to its \p trials where it is binomial, an integer category
/// index in [1, K] for ordinal, a finite non-negative integer count no larger
/// than 1e6 for nbinom, whose sweep can cost a draw a unit of each count.
/// gaussian and aft (log survival times) constrain nothing, so they pass
/// through. numCategories is K for ordinal and ignored otherwise; a null y is a
/// no-op. Called at creation (so the flat C API, which has no R surface ahead
/// of it, states the same rule) and on every conduit that swaps y. caller
/// labels the error.
void validateResponseSupport(bartcore::ResponseKind kind,
                             std::size_t numCategories, const double* y,
                             std::size_t numObservations, const char* caller,
                             const double* trials = NULL);

/// Errors on a binomial response's swap through a flat response vector, which
/// cannot state its successes and failures. A no-op off a binomial sampler.
/// caller labels the error.
void refuseBinomialResponseSwap(const bartcore::SamplerBase& sampler,
                                const char* caller);

/// Whether every one of the \p count doubles at \p values is from \p lower to
/// \p upper, both included; a NaN is not.
bool allWithin(const double* values, std::size_t count, double lower,
               double upper);

/// Errors with "<caller>: <what> contains non-finite values" when any of the
/// count values is NaN or infinite; a null values is a no-op. The swap
/// conduits' half of the finiteness rule creation states in R: one infinite
/// response or offset leaves sigma and every fit NaN for good, even after the
/// value is put back.
void refuseNonFinite(const double* values, std::size_t count,
                     const char* caller, const char* what);

/// Errors with "<caller>: <what> contains NaN values" when any of the count
/// values is NaN; a null values is a no-op. The rule for a test offset of one
/// value a row, which is added to its own row's reported fits and to nothing a
/// sweep reads, so that an infinite one has a meaning (a count row with no
/// exposure, an expected count of 0) and no draw to spoil.
void refuseNaN(const double* values, std::size_t count, const char* caller,
               const char* what);

/// The checks a swapped response's values meet on both swap conduits, the R
/// setter and the flat one, so the two cannot drift apart: finite, within the
/// family's support (validateResponseSupport), and under the weighted count
/// cap against the sampler's own weights and shape where they are nbinom
/// counts (refuseWeightedCountsOverCap). \p y holds one value per
/// observation; \p caller labels the error.
void refuseSwappedResponse(const bartcore::SamplerBase& sampler,
                           const double* y, const char* caller);

/// The two refusals a multi-location (multinomial) predict offset meets, worded
/// once for the R and the flat route. The first: the sampler carries a train or
/// test category offset set from R, and a predict naming none cannot infer the
/// predicted rows' offset. The second: an offset entry that is not finite.
extern const char* const categoryOffsetRequiredMessage;
extern const char* const categoryOffsetNotFiniteMessage;

/// Errors on a multi-forest sampler (numForests >= 2) whose test fits are
/// undefined, its amplitudes having no off-sample basis to multiply: the
/// combined location is ill-defined off the training rows, so the engine would
/// fall back to the bare first forest and silently misreport. Gated on
/// testFitsAreDefined rather than the forest count, so a multi-forest model
/// whose test blend IS defined (the multinomial softmax) passes through.
/// caller labels the error.
void refuseUndefinedTestFits(const bartcore::SamplerBase& sampler,
                             const char* caller);

/// True where that blend is undefined, the condition the raiser above states.
/// The flat C API's test-side entries answer it through their return value
/// instead of unwinding, so a host that did not build the sampler can probe it.
bool testFitsAreUndefined(const bartcore::SamplerBase& sampler);

/// Errors on a saved-tree read against a store holding no RECORDED draws -
/// keepTrees on, nothing run since the last reset (creation, setTreeStorage,
/// a warm-start install). Its slots hold zero-leaf trees, which replay as a
/// legitimate constant surface, so the read is refused rather than answered.
/// A sampler without tree storage passes through: it replays its live trees.
/// caller labels the error.
void refuseEmptyTreeStore(const bartcore::SamplerBase& sampler,
                          const char* caller);

/// Errors on a sampler whose residual sd is structurally pinned - a family
/// that fixes it by definition (probit, logistic, multinomial, ordinal,
/// nbinom) or a heteroscedastic variance forest - where a change would
/// silently rescale every leaf posterior precision. caller labels the error.
void refusePinnedSigmaChange(const bartcore::SamplerBase& sampler,
                             const char* caller);

/// True where that residual sd is structurally pinned, the disjunction the
/// raiser above states. A heteroscedastic sampler answers gaussian, so this is
/// the only thing that predicts the refusal without attempting the write.
bool sigmaIsPinned(const bartcore::SamplerBase& sampler);

/// Errors when an active-row mask carries an element that is neither 0 nor 1,
/// a fractional value being a weighted likelihood the latent families have no
/// coherent form for. Recoverable - a different mask would have worked - so it
/// is an error on both surfaces rather than the engine's capability false,
/// which every surface reads as "this family implements no mask". A null
/// pointer (the clear) passes through.
void refuseNonBinaryMask(const double* active, std::size_t numObservations);

/// The stored codes of a CSC-backed column, found through its engine-convention
/// source (the complement of the sparse column's position).
struct ParsedCscCodes {
  const double* values = nullptr;
  std::size_t numValues = 0;
};
ParsedCscCodes parsedCscCodes(const int* columnPointers, const double* values,
                              std::int32_t source);

/// How far from 1 the total of a vector of probabilities may be:
/// sqrt(DBL_EPSILON) = 2^-26 = 1.4901161193847656e-08, which R's all.equal,
/// tinytest::expect_equal and testthat all default to when asked whether two
/// numbers are the same; shares combiner.hpp's zeroMultiplierTolerance
/// derivation. Written as a hex literal because 2^-26 is exact.
inline constexpr double sumToOneTolerance = 0x1p-26;

/// Errors with \p message on a level code outside [0, \p bound): a code must be
/// integral, and only the reserved missing value is exempt. Every entrance that
/// takes a factor column calls it, each with its own words.
void refuseInvalidCategoryCodes(bartcore::DenseColumnValues values,
                                std::size_t numValues, double bound,
                                const char* message);

/// The words for a test code that is not one of the training levels, by kind,
/// one pair for creation and every later test entrance.
extern const char* const categoricalTestMessage;
extern const char* const orderedFactorTestMessage;

/// What a sparse column that declares no reference level holds in its place,
/// the value R's NA_INTEGER has.
constexpr int undeclaredReference = std::numeric_limits<int>::min();

/// Errors on a level count past what the column's kind can hold. The ceilings
/// are the store's own, read from it rather than restated, so a refusal names
/// the limit where the build would answer a bare status: a declared count is
/// the one channel that reaches the store without passing a sweep of the codes.
void refuseLevelCountPastCeiling(bartcore::ColumnKind kind, double count);

/// Errors when a CSC-backed column declares a reference level against a
/// store-ORDINAL column: a reference is the code the column's IMPLICIT rows
/// take, which only a categorical column has, so the engine would read those
/// rows as the quantized zero while the caller's own densification read them
/// as the declared level. columnSources is the view's source map (a negative
/// entry names CSC column ~v) and storeTypes is indexed by SOURCE column, so a
/// subset mutation passes the types of the columns it names. referenceMeta
/// holds a code or undeclaredReference per CSC column; null, nothing declared,
/// passes through.
void refuseCscReferenceAgainstStore(const bartcore::ColumnKind* storeTypes,
                                    const std::int32_t* columnSources,
                                    std::size_t numColumns,
                                    const int* referenceMeta,
                                    std::size_t numSparseColumns);

/// A predictor set as a caller describes it, before any of it is checked: the
/// borrowed blocks and, beside each, the width the caller says it has, so that
/// an index into it is bounded rather than trusted. Every surface fills one,
/// the flat C API from its caller's struct and the R parse from the R object,
/// and translateSource turns it into the engine's view. Absent parts are null
/// and zero.
struct PredictorDescription {
  std::size_t numRows = 0;
  std::size_t numColumns = 0;

  const double* denseValues = nullptr; ///< column-major, numRows per column
  std::size_t numDenseColumns = 0;     ///< the columns denseValues holds
  /// Int32 level codes, column-major, bartcore::naDenseCode for a missing one.
  const std::int32_t* denseCodes = nullptr;
  std::size_t numDenseCodeColumns = 0; ///< the columns denseCodes holds
  /// Per column, where a dense-backed one lies: k >= 0 is column k of
  /// denseValues, k < 0 column ~k of denseCodes. Null puts every one in
  /// denseValues, at its own columnSources entry.
  const std::int32_t* denseChannels = nullptr;

  std::size_t numCscColumns = 0; ///< the columns the CSC triple holds
  const std::int32_t* cscColumnPointers = nullptr;
  const std::int32_t* cscRowIndices = nullptr;
  const double* cscValues = nullptr;

  /// Per column, v >= 0 for a dense-backed one and v < 0 for CSC column ~v;
  /// null is the dense identity.
  const std::int32_t* columnSources = nullptr;

  const std::int32_t* columnTypes = nullptr;     ///< dbarts_column_type values
  const std::uint32_t* categoryCounts = nullptr; ///< 0 for none declared
  /// Per column, the level code a CSC-backed categorical one's absent rows
  /// take; negative for none declared.
  const std::int32_t* referenceCodes = nullptr;
};

/// A struct of dbarts.h that its structSize leads, so that a caller compiled
/// against another release's header says how much of it there is.
struct SizedStruct {
  const char* type;        ///< its name in C
  const char* initializer; ///< the macro that fills one
  bool hasInitEntry;       ///< whether the entry named type_init does too
  std::size_t knownSize;   ///< its size in this build
  std::size_t firstSize;   ///< its size at its first release
};

#define DBARTS_SIZED_STRUCT(type, initializer, hasInitEntry, lastField) \
  { #type, #initializer, hasInitEntry, sizeof(type), \
    offsetof(type, lastField) + sizeof(type::lastField) }
inline constexpr SizedStruct specStruct =
  DBARTS_SIZED_STRUCT(dbarts_sampler_spec, DBARTS_SAMPLER_SPEC_INIT, true,
                      sparseDensityThreshold);
inline constexpr SizedStruct sourceStruct =
  DBARTS_SIZED_STRUCT(dbarts_predictor_source, DBARTS_PREDICTOR_SOURCE_INIT,
                      false, denseChannels);
inline constexpr SizedStruct resultsStruct =
  DBARTS_SIZED_STRUCT(dbarts_results, DBARTS_RESULTS_INIT, false, residualDf);
inline constexpr SizedStruct infoStruct =
  DBARTS_SIZED_STRUCT(dbarts_sampler_info, DBARTS_SAMPLER_INFO_INIT, true,
                      usesStudentResidual);
#undef DBARTS_SIZED_STRUCT

/// The structSize of the caller's \p type at \p given. Errors on a null
/// \p given, on a size of 0, naming what sets it, and on one below the first
/// release's. \p name is the caller's word for the struct; \p caller labels
/// the errors.
std::size_t readStructSize(const SizedStruct& type, const void* given,
                           const char* name, const char* caller);

/// Copies the caller's \p type at \p given into \p known, a \p type of this
/// build's size: every field past the caller's size is zero, every byte past
/// this build's is left unread, and the size returned is the caller's. Errors
/// as readStructSize does.
std::size_t readKnownFields(void* known, const SizedStruct& type,
                            const void* given, const char* name,
                            const char* caller);

/// readKnownFields of a struct whose every field asks for something: errors
/// also where a byte past this build's size is not zero, naming the first.
void readSizedStruct(void* known, const SizedStruct& type, const void* given,
                     const char* name, const char* caller);

/// Writes a caller's \p type afresh, for the entry \p caller that stands in for
/// its initializer: \p initial, one of this build's size, cut or followed by
/// zeros to \p givenSize, the caller's size of it, which becomes its
/// structSize. Errors, writing nothing, on a null \p given and on a size below
/// the first release's, 0 included.
void initializeSizedStruct(void* given, std::size_t givenSize,
                           const SizedStruct& type, const void* initial,
                           const char* name, const char* caller);

/// What a caller's struct says of its predictors, by readSizedStruct's rule;
/// the CSC triple's structure is trusted.
PredictorDescription describeSource(const dbarts_predictor_source* source,
                                    const char* caller);

/// The engine's view of \p source, over the caller's own blocks: the one place
/// a described predictor set becomes one the engine reads. Errors on a width
/// other than \p numColumns, on a column that names a block it lacks or lies
/// past the block's width, on a malformed typing entry, and on a reference code
/// declared for a column \p storeTypes does not hold categorical. The rows are
/// the source's own. \p storeTypes is indexed by the source's columns. The CSC
/// triple's structure is trusted, not read, and a triple no column names is
/// left out of the view. \p referenceCodes receives the codes in the engine's
/// width and must outlive the view. The view carries the declared category
/// counts and no column types, which are the store's to fix.
/// \p caller labels the errors.
bartcore::PredictorSource
translateSource(const PredictorDescription& source,
                const bartcore::ColumnKind* storeTypes, std::size_t numColumns,
                const char* caller,
                std::vector<bartcore::xint_t>& referenceCodes);

/// Errors on an ordinal response that is not a whole number in [0, \p numLevels
/// - 1], as the flat C API counts its levels; R's count from 1, as the engine's
/// do (validateResponseSupport). \p advice ends the sentence.
void refuseBadLevelIndices(const double* y, std::size_t numLevels,
                           std::size_t numObservations, const char* caller,
                           const char* advice);

/// Errors when a designated leaf covariate column arrives CSC-backed in a test
/// view: a leaf covariate reads contiguous raw values, which CSC storage does
/// not serve. The store entrances answer this with setTestData's false return;
/// a read-only replay builds no store, so it checks the view itself and raises
/// the same text.
void refuseSparseLeafCovariate(const bartcore::SamplerShape& shape,
                               const bartcore::PredictorSource& source);

/// Errors on a test view's categorical code outside the STORE's fixed
/// category counts - the training-side bound the view's author cannot see,
/// since its own declared K is the caller's, not the sampler's. Covers a
/// dense-backed column's slice, a CSC-backed column's stored codes, and the
/// reference code its implicit rows read. Run after the view is assembled and
/// before any store change: creation-time validation is long past by then, and
/// setTestData would otherwise quantize an unbounded code into the test store.
void validateTestContainerAgainstStore(const bartcore::ColumnStore& store,
                                       const bartcore::PredictorSource& view);

/// Errors on a missing test value in a column \p trainingHadMissing is false
/// of: such a value takes a rule's learned missing direction, and a rule learns
/// one only where the training column had some, so it would take one fixed
/// branch at every split. The R surface refuses first and names the column;
/// this has only the index.
void refuseTestMissingness(
  const bartcore::PredictorSource& source,
  const bartcore::ColumnKind* columnTypes,
  const std::function<bool(std::size_t)>& trainingHadMissing,
  const char* caller);

/// Errors on a survival status that is neither 1, an event, nor 0, a
/// right-censored observation; a NaN is neither.
void refuseInvalidSurvivalStatus(const double* status,
                                 std::size_t numObservations);

/// Whether weights that are all 1 run as no weights: under probit, ordinal,
/// nbinom and multinomial, where they are the unweighted model. Logistic and
/// gaussian keep them as weights.
bool dropsUnitWeights(bartcore::ResponseKind kind);
bool allOnes(const double* weights, std::size_t numObservations);

/// Errors where a multinomial row of weight w > 1 would draw more than
/// bartcore::maximumCount Polya-Gamma units a category per sweep, w times its
/// trials; at w = 1 the row totals' own cap stands. Null weights or trials are
/// a no-op.
void refuseMultinomialWeightsOverCap(const double* weights,
                                     std::size_t numObservations,
                                     const int* trials, const char* caller);

/// Errors on a multinomial weight that is not a finite non-negative whole
/// number, a row of count w being w identical rows and one of 0 out of the
/// likelihood, and on one past the cap above. Null weights are a no-op; null
/// \p trials checks the values alone.
void enforceMultinomialWeightPolicy(const double* weights,
                                    std::size_t numObservations,
                                    const int* trials, const char* caller);

/// Whether a forest of \p kind leaves cannot run \p settings: a monotone
/// sampler proposes birth and death only, since swap, change, perturb and
/// rule_gibbs would each score a constrained integral over more than two
/// leaves. A mixture of zeros proposes nothing and is allowed.
bool proposalMixIsRefused(bartcore::LeafModelKind kind,
                          const bartcore::MoveSettings& settings);

/// The words for that refusal.
extern const char* const monotoneProposalMixMessage;

} // namespace bartcore_bridge

#endif // BRIDGE_CORE_HPP
