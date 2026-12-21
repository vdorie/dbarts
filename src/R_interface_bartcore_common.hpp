#ifndef R_INTERFACE_BARTCORE_COMMON_HPP
#define R_INTERFACE_BARTCORE_COMMON_HPP

// bartcore bridge internals shared between the R interface
// (R_interface_bartcore.cpp) and the flat C API (C_interface.cpp);
// definitions live in R_interface_bartcore.cpp

#include <algorithm>  // copy
#include <atomic>     // atomic
#include <cmath>      // isfinite
#include <cstddef>    // size_t
#include <cstdint>    // int32_t, int64_t, uint64_t
#include <exception>  // exception
#include <functional> // function
#include <memory>     // unique_ptr
#include <stdexcept>  // logic_error
#include <string>
#include <thread>     // thread::id
#include <utility>    // move
#include <vector>

#include <external/Rinternals.h> // SEXP
#include <external/random.h>     // ext_rng

#include <dbarts/dbarts.h> // dbarts_draw, dbarts_draw_callback

#include "bartcore/bartcore.hpp"

#include "R_interface_exceptions.hpp"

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

  /// The thread a run entered on, for as long as that run lasts (see
  /// DrawCallbackProtection). Only that thread may install an unwind context:
  /// R's context stack is its own, and a worker pushing onto it would corrupt
  /// R, so a worker's call goes through unprotected and must not raise - which
  /// is what dbarts_draw_callback's contract states. The default id matches no
  /// running thread, so an unarmed hook protects nothing.
  std::thread::id protectedThread{};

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

  /// One call into the host under R_UnwindProtect: the LEAF, and the only
  /// place a jump out of a callback can still be turned into a C++ unwind.
  /// Costs one setjmp per saved draw and allocates nothing (the continuation
  /// is the process's own), which is why it is installed only where a callback
  /// is registered and the call is on the run's own thread.
  int callProtected(const dbarts_draw* draw) {
    struct Frame {
      ShippedDrawHook* hook;
      const dbarts_draw* draw;
      int result;
      std::exception_ptr thrown;
    } frame{this, draw, 0, {}};
    R_UnwindProtect(
      [](void* p) -> SEXP {
        Frame& held = *static_cast<Frame*>(p);
        // A C++ exception out of the callback - a host using Rcpp::stop, say -
        // must not cross R_UnwindProtect's own frame: R runs no destructor
        // there, so its unwind context would be abandoned on R_GlobalContext
        // pointing into a dead stack frame. Held here and rethrown once that
        // frame has returned, where the entry converts it to an R error.
        try {
          held.result = held.hook->fn(held.hook->context, held.draw);
        } catch (...) {
          held.thrown = std::current_exception();
        }
        return R_NilValue;
      }, &frame,
      [](void*, Rboolean jumped) {
        if (jumped) throw UnwindJump{unwindContinuation()};
      }, &frame,
      unwindContinuation());
    if (frame.thrown) std::rethrow_exception(frame.thrown);
    return frame.result;
  }

  /// The engine-facing hook, empty while nothing is registered. It borrows
  /// THIS object, so it must not outlive it: the sampler owns the flat-C
  /// route's, and the run call's own frame owns the R route's.
  bartcore::DrawHook engineHook();
};

/// Arms a hook's unwind protection for the length of one run, and disarms it
/// however the run ends. An entry point that constructs this promises to catch
/// UnwindJump and resume the jump with R_ContinueUnwind; one that does not
/// leaves its callbacks unprotected, which is the behavior a registered
/// callback had before this existed.
///
/// It does not nest: a run entered on the same sampler from inside its run is
/// refused, and never arms this hook, only one of its own.
class DrawCallbackProtection {
public:
  explicit DrawCallbackProtection(ShippedDrawHook& hook) : hook_(hook) {
    hook_.protectedThread = std::this_thread::get_id();
  }
  ~DrawCallbackProtection() { hook_.protectedThread = std::thread::id(); }
  DrawCallbackProtection(const DrawCallbackProtection&) = delete;
  DrawCallbackProtection& operator=(const DrawCallbackProtection&) = delete;

private:
  ShippedDrawHook& hook_;
};

/// The adapter itself: one per-draw stack copy into the shipped layout, which
/// is what keeps the engine header-agnostic. It allocates nothing and takes no
/// lock - it runs on whichever worker thread owns the chain - and hands the
/// callback's return straight back to the engine, where nonzero aborts. It is
/// also where an error raised by the callback is caught, on the one thread
/// that may catch it (callProtected).
inline int shippedDrawTrampoline(void* context,
                                 const bartcore::DrawInfo* info) {
  ShippedDrawHook& hook = *static_cast<ShippedDrawHook*>(context);
  dbarts_draw draw;
  fillShippedDraw(draw, *info);
  // one predictable comparison on the hot path, and the protected arm only
  // where an entry armed this hook and the call is on that entry's own thread
  if (std::this_thread::get_id() != hook.protectedThread)
    return hook.fn(hook.context, &draw);
  return hook.callProtected(&draw);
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

inline bartcore::DrawHook ShippedDrawHook::engineHook() {
  if (fn == nullptr) return bartcore::DrawHook();
  return bartcore::DrawHook{shippedDrawTrampoline, this, channels};
}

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
inline int chainViewSetOffset(dbarts_chain_view* view, const double* offset) {
  ChainViewTarget& target = *static_cast<ChainViewTarget*>(view->internal);
  for (std::size_t i = 0; i < target.numObservations; ++i)
    if (!std::isfinite(offset[i])) return DBARTS_INVALID_ARGUMENT;
  std::copy(offset, offset + target.numObservations, target.offset);
  target.chain.setOffsetHoldingScale(target.offset);
  return DBARTS_OK;
}

/// dbarts_chain_view's setSigma, on dbarts_sampler_setSigma's rule for one
/// chain: the pinned answer first, then the value.
inline int chainViewSetSigma(dbarts_chain_view* view, double sigma) {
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
inline int chainViewDrawSharedLevelShift(dbarts_chain_view* view,
                                         double precision, double location,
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
  /// and pins the run's answer to whether sigma is fixed. Called on the run's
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
  return hook.fn(hook.context, &view, sweepIndex, isBurnIn ? 1 : 0);
}

inline bartcore::SweepHook ShippedSweepHook::prepareRun(std::size_t numChains,
                                                        std::size_t rows,
                                                        bool pinned) {
  if (fn == nullptr) return bartcore::SweepHook();
  resize(numChains, rows);
  sigmaIsPinned = pinned;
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
/// it in, so a set allocates nothing. The response and offset are marks, read
/// into the R object's data (bartcore_flatSets): the values are the ones in
/// force when they are copied, so a set from R in between, which writes the R
/// data itself, needs no mark and clears none. The sigma is read into its model
/// (bartcore_flatSigma) and cleared apart, since the two are read at different
/// times; it is the value itself, 0 for none, as a sweep hook may have moved a
/// chain's own sigma off it by the time it is read.
struct FlatSets {
  bool response = false, offset = false;
  double sigma = 0.0;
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

  /// The first flat entry without a status called on this sampler during the
  /// run in flight, null for none: written by the refused call, on whichever
  /// thread made it, and raised by the run (runHolder).
  mutable std::atomic<const char*> refusedEntry{nullptr};

  /// Refuses an entry called on this sampler while a run of it is in flight,
  /// returning whether it did, and unless \p recordAs is null records it under
  /// that name, which outlives the call. One relaxed load where no run is.
  bool refuseIfRunning(const char* recordAs) const {
    if (sampler == nullptr || !sampler->isRunning()) return false;
    const char* none = nullptr;
    if (recordAs != nullptr)
      refusedEntry.compare_exchange_strong(none, recordAs,
                                           std::memory_order_relaxed);
    return true;
  }

  // COPY-ON-SET: the four value vectors the engine borrows for the sampler's
  // lifetime. No R vector and no flat caller's array is ever retained. Every
  // route a dbartsSampler object's pointer can come from - and so every handle
  // the flat C API can be given - sizes all four at creation, whether the
  // specification fills them or not, so a later set is a copy into storage
  // that already exists (see adoptVector). bartcore_createFromHandle is the
  // exception and is allowed to be: it sizes ownedResponse alone, leaving the
  // three optional buffers empty unless the view carries them, and its holder
  // is xbart-internal - it lives in a plain environment and never becomes an
  // R5 object's pointer, so no handle names it. Default-initialized so a
  // creation site lists only the three fields above and every owned buffer
  // defaults to empty (no partial-aggregate hazard).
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
  // the creation sites build the holder by positional aggregate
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
};

namespace bartcore_bridge {

using BartcoreHolder = ::dbarts_sampler_t;

/// One run of a holder's sampler (Sampler::run), every route's: throws, after
/// the chains have joined, when a flat entry without a status was called on the
/// sampler during it, unless the run was interrupted, which the caller reports
/// instead. A run entered from inside this sampler's own leaves the record to
/// the one in flight, the engine refusing it.
inline bool runHolder(BartcoreHolder& holder, std::size_t numBurnIn,
                      std::size_t numSamples, bartcore::Results& results,
                      const std::function<bool()>& pollInterrupt,
                      const bartcore::SweepHook& onSweep,
                      const bartcore::DrawHook& onDraw,
                      bool& stoppedByCallback) {
  if (!holder.sampler->isRunning())
    holder.refusedEntry.store(nullptr, std::memory_order_relaxed);
  bool canceled = holder.sampler->run(numBurnIn, numSamples, results,
                                      pollInterrupt, onSweep, onDraw,
                                      &stoppedByCallback);
  const char* refused = holder.refusedEntry.load(std::memory_order_relaxed);
  if (refused != nullptr && (!canceled || stoppedByCallback))
    throw std::logic_error(std::string(refused) +
                           " was called on the sampler during its own run, "
                           "which refuses every entry; the call did nothing");
  return canceled;
}

/// Copies \p count values into \p owned and returns the pointer the engine
/// borrows, resizing only where the buffer is not already that wide: every
/// creation route a flat C handle can name sizes all four buffers, so an
/// ordinary set there allocates nothing, which is the
/// no-allocation-after-creation guarantee the flat C header states. The resize
/// is what the two R conduits that MOVE a count go through, and what covers
/// the R-only route (bartcore_createFromHandle) that sizes the response alone.
/// A null \p values installs nothing and returns null, which is the removal
/// the offset conduits admit.
const double* adoptVector(std::vector<double>& owned, const double* values,
                          std::size_t count);

/// Parses the R specification objects, builds the per-chain rngs (drawing
/// through R's stream when unseeded), and creates the sampler; prints the
/// initial summary under a verbose control. Raises R errors on invalid
/// specifications after cleaning up. \p activeExpr is the active-row mask the
/// caller installs once the sampler is built, R_NilValue for none, read only
/// for the rows a numeric column's scale is taken over; \p tooFewUnits is
/// SamplerOptions::tooFewUnitsIn, the host having counted its units.
BartcoreHolder* createHolder(SEXP controlExpr, SEXP modelExpr, SEXP dataExpr,
                             const char* familyName, SEXP activeExpr,
                             bool tooFewUnits = false);

/// The complete sampler state as a serializable R object of class
/// "bartcoreState"; unprotected on return.
SEXP storeState(bartcore::SamplerBase& sampler);

/// Restores a state object into a sampler of matching shape; raises R
/// errors on malformed or inconsistent states. currentPredictors is the
/// call-time predictor matrix a column whose grid is replaced re-quantizes
/// from (data@x, or the retained creation spec's @x); null for CSC/mixed
/// stores and for an install that replaces no grid. adoptStoreCapacity
/// lets the state's saved-tree capacity replace the sampler's once the state
/// is accepted, the re-creation path's need. force and gridDiffers are
/// Sampler::setState's: gridDiffers, which must not be null, reports an
/// install onto points or weights other than the state records.
/// levelOrderExpr reorders each forest's coefficients before the install:
/// NULL, or a list with, per forest, NULL or the stored position, from one, of
/// the coefficient each of the forest's positions takes.
/// Returns whether the state was installed: false only without force, for a
/// state a tree of which would have to be changed, the sampler untouched.
bool setState(bartcore::SamplerBase& sampler, SEXP stateExpr,
              const double* currentPredictors, bool adoptStoreCapacity,
              bool force, bool* gridDiffers, SEXP levelOrderExpr);

/// A data.frame of tree structure over 0-based index arrays; unprotected on
/// return. Reads saved trees unless useLiveTrees (sample indices are then
/// ignored); newdata, when non-null, is a borrowed predictor view - dense or
/// CSC-backed - whose newdataNumRows rows replay for the n column. Only the
/// dense flavor is materialized, and its caller already had it.
/// trainingReplay supplies the training predictors the saved
/// trees replay when no newdata is given (the engine keeps no matrix): the
/// caller passes the current data@x, or null to leave saved-tree counts
/// unpopulated. caller labels range errors.
SEXP getTrees(bartcore::SamplerBase& sampler, const std::size_t* chainIndices,
              std::size_t numChainIndices, const std::size_t* sampleIndices,
              std::size_t numSampleIndices, const std::size_t* treeIndices,
              std::size_t numTreeIndices, bool useLiveTrees,
              const bartcore::PredictorSource* newdata,
              std::size_t newdataNumRows, const double* trainingReplay,
              std::size_t trainingReplayNumRows, std::size_t forestIndex,
              const char* caller);

/// Errors unless every replacement value for a categorical column is an
/// existing category code; ordinal columns pass through.
void validateColumnValues(const bartcore::ColumnStore& store,
                          std::size_t column, const double* values,
                          std::size_t numValues);

/// True on a multi-forest sampler (BCF, numForests >= 2), the condition
/// refuseMultiForestMutation raises on. Stated apart from the raiser because
/// the flat C API answers this refusal through a return value rather than a
/// longjmp; one predicate, two channels.
bool isMultiForest(const bartcore::SamplerBase& sampler);

/// Errors on a multi-forest sampler (BCF, numForests >= 2): a whole-data or
/// whole-model mutation (setData, setModel) rebuilds or reprices only
/// forest 0, leaving the rest against stale data or an uncalibrated prior.
/// setResponse and setWeights are governed by
/// refuseMultiForestResponseMutation below, not this guard. caller labels
/// the error.
void refuseMultiForestMutation(const bartcore::SamplerBase& sampler,
                               const char* caller);

/// Errors on a multi-forest sampler (numForests >= 2) asked to seed its
/// forests from a DONOR (installForests). It would ANSWER rather than raise:
/// the trees come from a saved slot while the amplitudes come off the donor's
/// LIVE chain state, so a slot-sourced multi-forest install pairs one draw's
/// forests with another's glue and returns a miscalibrated fit without a word.
/// Nothing covers the result - no R test, no component pin above one forest,
/// no equivalence scenario and no calibration evidence. The other
/// initialization, grow-from-root, is NOT covered here: it composes through
/// the combiner every sweep and is exercised at two forests both from R and in
/// tests/cpp. The R5 method raises its own wording ahead of this guard. caller
/// labels the error.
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
/// for one shape(). The second arm - a scale update against a pinned transform
/// - is NOT covered here: it depends on the conduit and on updateScale, and it
/// stays a raise on both surfaces.
bool responseConduitIsFixed(const bartcore::SamplerShape& shape);

/// Errors on a multi-forest sampler (numForests >= 2) that either fixes
/// conduit at creation - its coupling caches something per forest across
/// sweeps rather than re-deriving it (!supportsResponseMutation) - or was asked
/// to move the response transform its per-forest leaf calibrations are stated
/// against (any updateScale but FALSE, which a weight or mask call that asks
/// for no re-derivation passes). The mask conduit is held to that second
/// condition alone, and a coupling that owns its counts takes even that
/// request on the mask, having no transform to move. The one multi-forest mutation family that is opt-in
/// rather than
/// refused; both the R bridge and the flat C API guard with this, so the two
/// surfaces cannot state different rules. A coupling whose response is its own
/// count matrix (SamplerShape::supportsCountsMutation) is still refused here -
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

/// Errors on a weight vector its family cannot carry: probit and ordinal on
/// any element other than 0 and 1, which are membership composed with the
/// active-row mask (a weighted truncated-normal latent likelihood is not a
/// coherent model), logistic on any element that is not a finite
/// non-negative whole number no larger than bartcore::maximumCount, a 0 a
/// row out, since its weights are observation counts and
/// PG(w, psi) is the sum of w PG(1, psi) draws, nbinom on any element that
/// is not a finite non-negative whole number, its weights also counts and a 0
/// a row out, and
/// gaussian on any element that is not finite and non-negative, since a case
/// weight is a precision multiplier there and a negative one subtracts
/// information from a leaf's sufficient statistics. numObservations sizes the
/// per-family scan, and caller names the entry in the cap's refusal; a null
/// weights pointer is a no-op. Called at creation and
/// on every conduit that installs weights afterwards, so one text states the
/// rule wherever it is enforced, and no caller repeats it.
void enforceBinaryWeightPolicy(bartcore::ResponseFamily family,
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
/// \p shape the fixed r or, where \p drawsShape, the grid's largest point.
/// At w = 1 today's caps on y and r stand. Null weights or y are a no-op.
void refuseWeightedCountsOverCap(const char* caller, const double* weights,
                                 const double* y, std::size_t numObservations,
                                 double shape, bool drawsShape);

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
/// index in [1, K] for ordinal, a finite non-negative integer count no larger than 1e6 for nbinom.
/// gaussian and aft (log survival times) constrain nothing, so they pass
/// through. Memory safety, not only modeling: NBShapePrior::computeKernel
/// sizes its count histogram from lround(max y), which a negative element
/// underflows into a ~1.8e19 allocation and an unbounded positive one grows
/// linearly out of memory. numCategories is K for ordinal and ignored
/// otherwise; a null y is a no-op. Called at creation (so the flat C API, which
/// has no R surface ahead of it, states the same rule) and on every conduit
/// that swaps y. caller labels the error.
void validateResponseSupport(bartcore::ResponseFamily family,
                             std::size_t numCategories, const double* y,
                             std::size_t numObservations, const char* caller,
                             const double* trials = NULL);

/// Errors on a binomial response's swap through a flat response vector,
/// which cannot state its successes and failures: "<caller>: its response is
/// the n x 2 count pair of successes and failures, which a flat vector cannot
/// express; pass the pair to the R sampler's $setResponse, or make a new
/// sampler". A no-op off a binomial sampler.
void refuseBinomialResponseSwap(const bartcore::SamplerShape& shape,
                                const char* caller);

/// Errors with "<caller>: <what> contains non-finite values" when any of the
/// count values is NaN or infinite; a null values is a no-op. The swap
/// conduits' half of the finiteness rule creation states in R: one infinite
/// response or offset leaves sigma and every fit NaN for good, even after the
/// value is put back.
void refuseNonFinite(const double* values, std::size_t count,
                     const char* caller, const char* what);

/// The checks a swapped response's values meet on both swap conduits, the R
/// setter and the flat one, so the two cannot drift apart: finite, within the
/// family's support (validateResponseSupport), and under the weighted count
/// cap against the sampler's own weights and shape where they are nbinom
/// counts (refuseWeightedCountsOverCap). \p y holds one value per
/// observation; \p caller labels the error.
void refuseSwappedResponse(const bartcore::SamplerBase& sampler,
                           const double* y, const char* caller);

/// The interrupt poll both run routes hand the engine: R_CheckUserInterrupt
/// under R_ToplevelExec, so a pending interrupt is reported rather than
/// longjmped and the sampler can join its workers before it is raised. An
/// error that check raises (a time limit) is kept and re-raised by
/// raiseInterrupt as an error, with its own message.
/// Main R thread only. While interruptAfterPolls is armed at N > 0 the Nth poll
/// reports an interrupt without touching R's signal state and disarms it.
bool userInterrupted();

/// Raises R's interrupt condition after a run the poll canceled, by
/// evaluating the namespace's signalInterrupt, which signals a condition of
/// class c("interrupt", "condition") and, if no handler takes it, does what an
/// unhandled interrupt does and takes the first restart among "browser",
/// "tryRestart" and "abort". When the poll's jump was an error instead, raises
/// that error. Does not return. Like Rf_error it jumps, so the caller
/// has joined every worker and left no object with a destructor in its frame.
[[noreturn]] void raiseInterrupt();

/// The test hook userInterrupted counts down; process-wide, so a test that
/// arms it resets it to 0 whatever the arm's outcome.
extern std::atomic<int> interruptAfterPolls;

/// Attaches the last run's slow order counts to \p target as a named double
/// vector on its "slow.count" attribute, absent when no count was slow; R
/// warns from it (warnOnSlowCount).
void attachSlowCountTally(SEXP target, const bartcore::SamplerBase& sampler);

/// The close calls of every chain of \p sampler since it started, summed.
std::uint64_t totalCloseCalls(const bartcore::SamplerBase& sampler);

/// Attaches \p closeCalls to \p target as its "close.calls" attribute,
/// absent when there were none; R warns from it (warnOnCloseCalls).
void attachCloseCalls(SEXP target, std::uint64_t closeCalls);

/// Attaches the last run's chains whose k grew without bound to \p target as
/// its "k.diverged" attribute, a list of the chains counted from 1, the number
/// of chains and the degrees of freedom of k's prior, where any chain did and
/// \p holder has not reported them under the k priors in force; marks them
/// reported. Returns whether it attached them; R warns from them
/// (warnOnKDivergence).
bool attachKDivergence(SEXP target, BartcoreHolder& holder);

/// What the sweep check reported, carried by \p error (captureExceptions), as
/// an empty list whose "nonfinite.sweep" attribute holds the message, the
/// chain counted from 1, the sweep, whether it was a grow sweep and the
/// quantity's name; the R entries return it and R raises from it
/// (stopNonFiniteSweep), with the call of the function the user called.
SEXP nonFiniteSweepCarrier(const CapturedError& error);

/// The same report raised as R's classed condition with no call, by
/// evaluating stopNonFiniteSweep in the dbarts namespace. Does not return;
/// like Rf_error it jumps, so the caller has left nothing live in its frame.
[[noreturn]] void raiseNonFiniteSweep(const CapturedError& error);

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

/// Errors when a CSC-backed column declares a reference level against a
/// store-ORDINAL column: a reference is the code the column's IMPLICIT rows
/// take, which only a categorical column has, so the engine would read those
/// rows as the quantized zero while the caller's own densification read them
/// as the declared level. columnSources is the view's source map (a negative
/// entry names CSC column ~v) and storeTypes is indexed by SOURCE column, so a
/// subset mutation passes the types of the columns it names; a null
/// referenceMeta (nothing declared) passes through.
void refuseCscReferenceAgainstStore(const bartcore::ColumnKind* storeTypes,
                                    const std::int32_t* columnSources,
                                    std::size_t numColumns,
                                    const int* referenceMeta,
                                    std::size_t numSparseColumns);

/// Errors when a designated leaf covariate column arrives CSC-backed in a test
/// view: a leaf covariate reads contiguous raw values, which CSC storage does
/// not serve. The store entrances answer this with setTestData's false return;
/// a read-only replay builds no store, so it checks the view itself.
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

/// The augmentation distribution an entry point selects, and the ONLY thing
/// the augmentation dispatch keys on. Deliberately not ResponseFamily: a
/// Student-t residual distribution rides the gaussian family, so it has no
/// family of its own and inside a family-keyed switch would be
/// indistinguishable from a plain gaussian response - which draws no
/// augmentation variable at all. TOTAL over the distributions
/// drawAugmentation and computeWorkingResponse implement, and every switch
/// over it names every enumerator with NO default arm, so a distribution
/// added without one fails the build rather than taking some other
/// distribution's reading silently.
#define BARTCORE_AUGMENTATION_DISTRIBUTION_LIST(X) \
  X(probit) X(logistic) X(ordinal) X(aft) X(nbinom) X(studentT)
enum class AugmentationDistribution {
#define BARTCORE_AUGMENTATION_DISTRIBUTION_ENUMERATOR(name) name,
  BARTCORE_AUGMENTATION_DISTRIBUTION_LIST(
    BARTCORE_AUGMENTATION_DISTRIBUTION_ENUMERATOR)
#undef BARTCORE_AUGMENTATION_DISTRIBUTION_ENUMERATOR
};

/// Derived from the list above, so it cannot drift from it: every site that
/// enumerates the distributions asserts on this count, which is what turns
/// adding one into a build failure at each site rather than a warning or
/// nothing at all.
#define BARTCORE_AUGMENTATION_DISTRIBUTION_COUNT(name) +1
inline constexpr int numAugmentationDistributions =
  0 BARTCORE_AUGMENTATION_DISTRIBUTION_LIST(
    BARTCORE_AUGMENTATION_DISTRIBUTION_COUNT);
#undef BARTCORE_AUGMENTATION_DISTRIBUTION_COUNT

/// What one per-observation augmentation step reads, from either surface. fit
/// is the location WITHOUT the offset - the engine's own totalFits convention -
/// so the linear predictor psi = fit + offset is formed inside and a null
/// offset is zero; a working response reads its latent through the same member.
/// For nbinom fit + offset is the log mean, so its distribution reads psi - log
/// shape and its working response adds log shape back.
/// weights are the logistic counts (null is unit, 0 a row with no weight),
/// ordinalThresholds the ordinal's K - 1, and the three scalars are read only
/// by the distribution that names them.
struct AugmentationInputs {
  std::size_t numObservations;
  const double* fit;
  const double* y;
  const double* weights;
  const double* offset;
  const double* ordinalThresholds;
  std::size_t numOrdinalThresholds;
  double sigma;
  double shape;
  double df;
};

/// The R surface's boundary into the enum: the distribution a family name
/// selects, one of "probit", "logistic", "ordinal", "aft", "nbinom" and
/// "student". Errors on any other name, naming it. The flat C API has its
/// own boundary, mapping its family tokens straight onto distributions, so
/// no surface reaches a dispatch through a family value.
AugmentationDistribution augmentationDistribution(const char* name);

/// The family arm validateResponseSupport states a distribution's response
/// support with. Only a support statement - never a dispatch key: studentT
/// answers gaussian because a Student-t response is unconstrained, exactly
/// as a gaussian one is, not because the two share a distribution.
bartcore::ResponseFamily supportFamily(AugmentationDistribution distribution);

/// True where the drawn latent is a PRECISION weighting its row rather than a
/// location standing in for the response, which is what dbarts_sampler_
/// getLatents reports per family and what the R helper stamps its result with.
bool distributionDrawsPrecision(AugmentationDistribution distribution);

/// True where the drawn latent is Polya-Gamma: the rows drawn by the rule a
/// sampler draws a marked row by (PolyaGammaRows).
bool distributionDrawsPolyaGamma(AugmentationDistribution distribution);

/// One draw per observation into result, each the distribution its engine site
/// draws, a logistic row of weight 0 taking 0 with no draw: main R thread
/// only, and R's stream is read and written back here rather than by the
/// caller. The generator of a Polya-Gamma draw
/// (distributionDrawsPolyaGamma) must be a Mersenne Twister whatever R's kind,
/// so one is made for the call and seeded by one number of R's stream; every
/// other distribution draws R's stream itself. caller labels the error a
/// generator that cannot be created raises; every argument the distribution
/// reads is the caller's to have validated. widen, 0 but in tests, provokes
/// close calls (LatentTestSettings). Returns the Polya-Gamma close calls, each
/// drawn again. Raises R's interrupt when one lands in a Polya-Gamma draw, with
/// R's stream already written back.
std::uint64_t drawAugmentation(AugmentationDistribution distribution,
                               const AugmentationInputs& in, double widen,
                               double* result, const char* caller);

/// The quantity a host regresses on given the drawn latent, read off the same
/// engine sites: a Polya-Gamma distribution divides its kappa by the drawn
/// precision, Student-t regresses on y (its latent weights the row instead),
/// and a location distribution on the latent - each less the offset. A logistic
/// row of weight 0, whose kappa and latent are both 0, gives minus the offset.
/// Draws nothing.
void computeWorkingResponse(AugmentationDistribution distribution,
                            const AugmentationInputs& in, const double* latent,
                            double* result);

} // namespace bartcore_bridge

#endif // R_INTERFACE_BARTCORE_COMMON_HPP
