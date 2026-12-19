// The flat C API's per-draw and per-sweep surface: the shipped dbarts_draw
// against the engine's DrawInfo, the registration semantics
// dbarts_sampler_setDrawCallback and dbarts_sampler_setSweepHook have, the
// chain view's operations, and the refusal of an entry called on a sampler
// during its own run. The entry point itself speaks SEXP and is linked
// only by the package build, so what runs here is the state and the adapter it
// delegates to - one line apiece there, and all of the behavior.

#include "common.hpp"

#include <chrono>
#include <stdexcept>
#include <thread>

#include "R_interface_bartcore_common.hpp"

using bartcore_bridge::engineHook;
using bartcore_bridge::fillShippedDraw;
using bartcore_bridge::ShippedDrawHook;
using bartcore_bridge::ShippedSweepHook;

namespace {

struct CallLog {
  int calls = 0;
  void* context = nullptr;
  std::size_t structSize = 0;
  std::size_t chainIndex = 0;
  int returnValue = 0;
};

int logCall(void* context, const dbarts_draw* draw) {
  CallLog& log = *static_cast<CallLog*>(context);
  ++log.calls;
  log.context = context;
  log.structSize = draw->structSize;
  log.chainIndex = draw->chainIndex;
  return log.returnValue;
}

int refuseCall(void*, const dbarts_draw*) {
  check(false, "capi draw: a cleared hook must not be called");
  return 0;
}

// Every channel the engine fills reaches the callback, at the library's own
// structSize: a field the adapter forgets keeps the value the stack copy found.
void testAdapterCopiesEveryField() {
  double values[9] = { 0, 1, 2, 3, 4, 5, 6, 7, 8 };
  std::uint32_t counts[2] = { 11, 12 };
  DrawInfo info;
  info.chainIndex = 3;
  info.drawIndex = 5;
  info.numObservations = 7;
  info.numTestObservations = 9;
  info.numPredictors = 11;
  info.numReportedLocations = 2;
  info.numVariableCountForests = 4;
  info.numForests = 6;
  info.numAmplitudes = 8;
  info.numOrdinalThresholds = 10;
  info.train = values + 0;
  info.test = values + 1;
  info.varianceFits = values + 2;
  info.varianceTestFits = values + 3;
  info.forestFits = values + 4;
  info.glue = values + 5;
  info.splitProbabilities = values + 6;
  info.logLikelihood = values + 7;
  info.ordinalThresholds = nullptr;  // an absent channel stays null
  info.varcount = counts;
  info.latents = values + 8;
  info.sigma = 0.25;
  info.k = 2.5;
  info.shape = std::numeric_limits<double>::quiet_NaN();
  info.residualDf = 4.5;

  dbarts_draw draw;
  std::memset(&draw, 0xa5, sizeof draw);
  fillShippedDraw(draw, info);

  bool copied = draw.structSize == sizeof(dbarts_draw) &&
    draw.chainIndex == 3 && draw.drawIndex == 5 && draw.numObservations == 7 &&
    draw.numTestObservations == 9 && draw.numPredictors == 11 &&
    draw.numFittedValuesPerObservation == 2 &&
    draw.numVariableCountForests == 4 &&
    draw.numForests == 6 && draw.numAmplitudes == 8 &&
    draw.numOrdinalThresholds == 10 &&
    draw.train == values + 0 && draw.test == values + 1 &&
    draw.varianceFits == values + 2 && draw.varianceTestFits == values + 3 &&
    draw.forestFits == values + 4 && draw.glue == values + 5 &&
    draw.splitProbabilities == values + 6 && draw.logLikelihood == values + 7 &&
    draw.ordinalThresholds == nullptr && draw.varcount == counts &&
    draw.latents == values + 8 &&
    draw.sigma == 0.25 && draw.k == 2.5 && std::isnan(draw.shape) &&
    draw.residualDf == 4.5;
  check(copied, "capi draw: the adapter copies every channel and scalar");
}

// register, clear, re-register: the whole of the setter.
void testRegistration() {
  ShippedDrawHook hook;
  check(engineHook(hook).fn == nullptr,
        "capi draw: nothing is registered by default");

  CallLog first;
  hook.set(&logCall, &first, DBARTS_DRAW_TRAIN | DBARTS_DRAW_LATENTS);
  DrawHook engine = engineHook(hook);
  check(engine.fn != nullptr &&
          engine.channels == (bartcore::drawTrain | bartcore::drawLatents),
        "capi draw: a registration installs a hook for the channels named");
  DrawInfo info;
  info.chainIndex = 2;
  check(engine.fn(engine.context, &info) == 0 && first.calls == 1 &&
          first.context == &first && first.chainIndex == 2 &&
          first.structSize == sizeof(dbarts_draw),
        "capi draw: the hook calls the registered function with its context");

  // a second registration REPLACES both halves
  CallLog second;
  second.returnValue = 1;
  hook.set(&logCall, &second, DBARTS_DRAW_ALL);
  engine = engineHook(hook);
  check(engine.fn(engine.context, &info) == 1 && second.calls == 1 &&
          first.calls == 1 && engine.channels == bartcore::drawAllChannels,
        "capi draw: a second registration replaces the function, context and "
        "channels");

  // a null function clears, and drops the context with it
  hook.set(nullptr, &second, DBARTS_DRAW_ALL);
  check(hook.fn == nullptr && hook.context == nullptr && hook.channels == 0 &&
          engineHook(hook).fn == nullptr,
        "capi draw: a null function clears the hook, its context and channels");
  // and a cleared hook installs nothing, so refuseCall is unreachable
  hook.set(&refuseCall, nullptr, DBARTS_DRAW_ALL);
  hook.set(nullptr, nullptr, 0);
  DrawHook cleared = engineHook(hook);
  check(cleared.fn == nullptr && cleared.context == nullptr,
        "capi draw: a cleared hook is empty on both halves");
}

/// The engine's side of a chain, recording what a view's operations hand it.
struct ChainSpy final : ChainView {
  const double* offset = nullptr;
  int offsetWrites = 0, sigmaWrites = 0;
  double sigma = 0.0;
  void setOffsetHoldingScale(const double* values) override {
    offset = values;
    ++offsetWrites;
  }
  void setSigma(double value) override {
    sigma = value;
    ++sigmaWrites;
  }
  /// Records the factor it is handed and answers outcome, writing levelShift
  /// and naming the offset buffer only where that is done.
  LevelShiftOutcome outcome = LevelShiftOutcome::done;
  double levelShift = 0.0, precision = 0.0, location = 0.0;
  int levelCalls = 0;
  LevelShiftOutcome drawSharedLevelShift(double factorPrecision,
                                         double factorLocation, double* buffer,
                                         double* shift) override {
    ++levelCalls;
    precision = factorPrecision;
    location = factorLocation;
    if (outcome != LevelShiftOutcome::done) return outcome;
    offset = buffer;
    *shift = levelShift;
    return outcome;
  }
};

/// What a probing hook saw, and each operation's status in call order.
struct ViewProbe {
  dbarts_chain_view seen;
  std::size_t sweepIndex = 0;
  int isBurnIn = -1;
  std::vector<int> statuses;
};

int probeSweep(void* context, dbarts_chain_view* view, std::size_t sweepIndex,
               int isBurnIn) {
  ViewProbe& probe = *static_cast<ViewProbe*>(context);
  probe.seen = *view;
  probe.sweepIndex = sweepIndex;
  probe.isBurnIn = isBurnIn;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double bad[4] = { 1.0, nan, 3.0, 4.0 };
  const double badLast[4] = { 1.0, 2.0, 3.0, nan };
  const double good[4] = { 1.0, 2.0, 3.0, 4.0 };
  probe.statuses = { view->setOffset(view, bad), view->setOffset(view, badLast),
                     view->setOffset(view, good), view->setSigma(view, 0.0),
                     view->setSigma(view, inf), view->setSigma(view, 2.0) };
  return 7;
}

/// The shared level call a probing hook makes, and what it got back.
struct LevelProbe {
  double precision = 1.0, location = 0.0, shift = -7.0;
  int status = 1;
};

int callLevelShift(void* context, dbarts_chain_view* view, std::size_t, int) {
  LevelProbe& probe = *static_cast<LevelProbe*>(context);
  probe.status = view->drawSharedLevelShift(view, probe.precision,
                                            probe.location, &probe.shift);
  return 0;
}

// The view a registered hook is handed: its chain, its own buffer, and each
// operation's status, a refused value reaching nothing.
void testSweepHookView() {
  ShippedSweepHook hook;
  check(hook.prepareRun(3, 4, false).fn == nullptr,
        "capi sweep: nothing is registered by default");

  ViewProbe probe;
  hook.set(&probeSweep, &probe, 3, 4);
  ChainSpy chain;
  SweepHook engine = hook.prepareRun(3, 4, false);
  int result = engine.fn(engine.context, chain, 2, 7, true);
  const double* own = hook.chainOffsets[2].data();
  check(result == 7 && probe.seen.structSize == sizeof(dbarts_chain_view) &&
          probe.seen.chainIndex == 2 && probe.seen.numObservations == 4 &&
          probe.sweepIndex == 7 && probe.isBurnIn == 1,
        "capi sweep: the hook sees its chain, sweep and burn-in flag, and its "
        "return goes back to the engine");
  check(probe.statuses == std::vector<int>{ DBARTS_INVALID_ARGUMENT,
                                            DBARTS_INVALID_ARGUMENT,
                                            DBARTS_OK,
                                            DBARTS_INVALID_ARGUMENT,
                                            DBARTS_INVALID_ARGUMENT,
                                            DBARTS_OK } &&
          chain.offsetWrites == 1 && chain.offset == own && own[1] == 2.0 &&
          own[3] == 4.0 && chain.sigmaWrites == 1 && chain.sigma == 2.0,
        "capi sweep: a non-finite offset, in any row, or a sigma not finite "
        "and positive is refused untouched; a write lands in the chain's own "
        "buffer");

  ChainSpy pinned;
  engine = hook.prepareRun(3, 4, true);
  engine.fn(engine.context, pinned, 0, 0, false);
  check(probe.statuses.back() == DBARTS_UNSUPPORTED &&
          pinned.sigmaWrites == 0 && probe.isBurnIn == 0 &&
          pinned.offset == hook.chainOffsets[0].data(),
        "capi sweep: a pinned sigma answers unsupported and writes nothing");

  // the shared level move: a refused factor never reaches the chain, the
  // chain's own refusals map to their statuses with the shift untouched, and
  // a move hands the chain this chain's buffer and the caller its shift
  {
    LevelProbe level;
    hook.set(&callLevelShift, &level, 3, 4);
    engine = hook.prepareRun(3, 4, false);
    ChainSpy mover;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const double refusedFactors[][2] = {
      { -1.0, 0.0 }, { nan, 0.0 }, { inf, 0.0 }, { 1.0, nan }, { 1.0, inf }
    };
    bool refused = true;
    for (const auto& factor : refusedFactors) {
      level.precision = factor[0];
      level.location = factor[1];
      engine.fn(engine.context, mover, 1, 0, false);
      refused = refused && level.status == DBARTS_INVALID_ARGUMENT &&
                level.shift == -7.0;
    }
    check(refused && mover.levelCalls == 0 && mover.offset == nullptr,
          "capi sweep, shared level: a precision negative or not finite or a "
          "location not finite answers invalid and never reaches the chain");

    level.precision = 2.5;
    level.location = -0.5;
    mover.outcome = LevelShiftOutcome::unsupported;
    engine.fn(engine.context, mover, 1, 0, false);
    int unsupported = level.status;
    mover.outcome = LevelShiftOutcome::invalid;
    engine.fn(engine.context, mover, 1, 0, false);
    check(unsupported == DBARTS_UNSUPPORTED &&
            level.status == DBARTS_INVALID_ARGUMENT && level.shift == -7.0 &&
            mover.levelCalls == 2 && mover.offset == nullptr,
          "capi sweep, shared level: the chain's unsupported and invalid "
          "answer -1 and -2 with the shift untouched");

    mover.outcome = LevelShiftOutcome::done;
    mover.levelShift = 0.25;
    engine.fn(engine.context, mover, 1, 0, false);
    check(level.status == DBARTS_OK && level.shift == 0.25 &&
            mover.levelCalls == 3 && mover.precision == 2.5 &&
            mover.location == -0.5 &&
            mover.offset == hook.chainOffsets[1].data(),
          "capi sweep, shared level: a move hands the chain the factor as "
          "passed and the chain's own buffer, and the caller its shift");
  }

  // a run after the sampler's rows grew sizes every chain's buffer to them
  hook.prepareRun(3, 44, false);
  bool grown = hook.chainOffsets.size() == 3;
  for (const std::vector<double>& buffer : hook.chainOffsets)
    grown = grown && buffer.size() == 44;
  check(grown,
        "capi sweep: a run after the rows changed sizes every chain's buffer "
        "to the new count");

  hook.set(nullptr, &probe, 3, 4);
  check(hook.fn == nullptr && hook.context == nullptr &&
          hook.chainOffsets.empty() &&
          hook.prepareRun(3, 4, false).fn == nullptr,
        "capi sweep: a null function clears the hook, its context and the "
        "buffers");
}

/// What a run's hook saw asking, from inside the run, whether an entry called
/// on its sampler is refused: one with no status, which is recorded, then one
/// with a status, which is not. Each chain writes its own slots.
struct EntryCalls {
  const dbarts_sampler_t* holder;
  const char* recordAs = nullptr;
  bool refused[2] = { false, false };
};

int callEntries(void* context, ChainView&, std::size_t chainIndex, std::size_t,
                bool) {
  EntryCalls& calls = *static_cast<EntryCalls*>(context);
  calls.refused[chainIndex] = calls.holder->refuseIfRunning(calls.recordAs) &&
                              calls.holder->refuseIfRunning(nullptr);
  return 0;
}

// An entry is refused during its sampler's own run and at no other time; the
// run throws the recorded name once its chains have joined, whatever stopped it
// but an interrupt, which it leaves to its caller, or an exception of the
// hook's own, which comes before it; and the next run starts with nothing
// recorded.
void testEntriesRefusedDuringRun() {
  const std::size_t n = 60, p = 2;
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n * p; ++i) x[i] = runif01();
  for (std::size_t i = 0; i < n; ++i) y[i] = x[i] + 0.1 * runif01();
  SamplerOptions options;
  options.numTrees = 5;
  options.numChains = 2;
  bartcore_bridge::ChainRngs rngs(2);
  for (std::uint_least32_t c = 0; c < 2; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 811u + c);
  }
  dbarts_sampler_t holder{
    createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                  ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542,
                  options, rngs.data()),
    std::move(rngs), true};

  Results results;
  bool stopped = false;
  auto outcome = [&](const bartcore::SweepHook& hook,
                     const std::function<bool()>& poll = {}) -> std::string {
    try {
      return bartcore_bridge::runHolder(holder, 0, 2, results, poll, hook,
                                        DrawHook(), stopped)
        ? "canceled" : "done";
    } catch (const std::exception& error) {
      return error.what();
    }
  };
  const std::string misuse =
    "an_entry was called on the sampler during its own run, which refuses "
    "every entry; the call did nothing";

  auto recordAndThrow = [&](ChainView&, std::size_t, std::size_t,
                            bool) -> bool {
    holder.refuseIfRunning("an_entry");
    throw std::runtime_error("the hook threw");
  };

  for (std::size_t threads = 1; threads <= 2; ++threads) {
    holder.sampler->setNumThreads(threads);
    EntryCalls silent{&holder};
    check(!holder.refuseIfRunning("an_entry") &&
            outcome({&callEntries, &silent}) == "done" && silent.refused[0] &&
            silent.refused[1] && !holder.refuseIfRunning("an_entry"),
          "capi in-run: an entry is refused during the run, one with a status "
          "unrecorded, and at no other time");
    EntryCalls recorded{&holder, "an_entry"};
    check(outcome({&callEntries, &recorded}) == misuse &&
            recorded.refused[0] && recorded.refused[1] &&
            !holder.sampler->isRunning(),
          "capi in-run: the run throws the recorded entry's name");
    check(outcome(bartcore::SweepHook()) == "done",
          "capi in-run: the next run starts with nothing recorded");
    check(outcome(sweepHookOf(recordAndThrow)) == "the hook threw",
          "capi in-run: a hook's exception comes before the record");
    check(outcome(bartcore::SweepHook()) == "done",
          "capi in-run: the run after one an exception left starts with "
          "nothing recorded");
  }

  // inline, so each case meets the run at a known sweep
  holder.sampler->setNumThreads(1);
  auto record = [&](ChainView&, std::size_t, std::size_t, bool) {
    holder.refuseIfRunning("an_entry");
    holder.refuseIfRunning("a_later_entry");
    return true;
  };
  check(outcome(sweepHookOf(record)) == misuse && stopped,
        "capi in-run: a stopped run throws the first recorded entry's name");
  auto recordAndRunOn = [&](ChainView&, std::size_t, std::size_t, bool) {
    holder.refuseIfRunning("an_entry");
    return false;
  };
  int polls = 0;
  auto interruptSecondPoll = [&polls]() { return ++polls > 1; };
  auto slowRecord = [&](ChainView& view, std::size_t chain, std::size_t sweep,
                        bool isBurnIn) {
    recordAndRunOn(view, chain, sweep, isBurnIn);
    std::this_thread::sleep_for(std::chrono::milliseconds(120));
    return false;
  };
  check(outcome(sweepHookOf(slowRecord), interruptSecondPoll) == "canceled" &&
          !stopped,
        "capi in-run: an interrupted run leaves the interrupt to its caller");

  // a run entered from inside this one is the engine's to refuse, and leaves
  // the outer run's record
  auto nested = [&](ChainView&, std::size_t, std::size_t, bool) {
    holder.refuseIfRunning("an_entry");
    Results inner;
    bool innerStopped = false;
    try {
      bartcore_bridge::runHolder(holder, 0, 1, inner, {},
                                 bartcore::SweepHook(), DrawHook(),
                                 innerStopped);
    } catch (const std::logic_error&) {
    }
    return false;
  };
  check(outcome(sweepHookOf(nested)) == misuse,
        "capi in-run: a nested run leaves the outer run's record");

  holder.sampler.reset();
  check(!holder.refuseIfRunning("an_entry"),
        "capi in-run: a released engine refuses nothing");
}

}  // namespace

void runCapiTests() {
  testAdapterCopiesEveryField();
  testRegistration();
  testSweepHookView();
  testEntriesRefusedDuringRun();
  printf("ok: flat C API per-draw struct, adapter and registration\n");
  printf("ok: flat C API sweep hook registration and chain view\n");
  printf("ok: flat C API entries refused during the sampler's own run\n");
}
