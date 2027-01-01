// The flat C API without R: the shipped dbarts_draw against the engine's
// DrawInfo, the registration semantics dbarts_sampler_setDrawCallback and
// dbarts_sampler_setSweepHook have, the chain view's operations, and the
// entries themselves - their statuses, the thread's message, the refusal of a
// call during a run, and how a callback ends one. What needs R (its errors,
// interrupts and warnings) is test-capi.R's.

#include "common.hpp"

#include <atomic>
#include <new>
#include <stdexcept>
#include <string>
#include <thread>

#include "bridge_core.hpp"
#include "captured_error.hpp"
#include "sampler_build.hpp"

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
  check(hook.prepareRun(3, false).fn == nullptr,
        "capi draw: nothing is registered by default");

  CallLog first;
  hook.set(&logCall, &first, DBARTS_DRAW_TRAIN | DBARTS_DRAW_LATENTS);
  DrawHook engine = hook.prepareRun(3, false);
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
  engine = hook.prepareRun(3, false);
  check(engine.fn(engine.context, &info) == 1 && second.calls == 1 &&
          first.calls == 1 && engine.channels == bartcore::drawAllChannels,
        "capi draw: a second registration replaces the function, context and "
        "channels");

  // a null function clears, and drops the context with it
  hook.set(nullptr, &second, DBARTS_DRAW_ALL);
  check(hook.fn == nullptr && hook.context == nullptr && hook.channels == 0 &&
          hook.prepareRun(3, false).fn == nullptr,
        "capi draw: a null function clears the hook, its context and channels");
  // and a cleared hook installs nothing, so refuseCall is unreachable
  hook.set(&refuseCall, nullptr, DBARTS_DRAW_ALL);
  hook.set(nullptr, nullptr, 0);
  DrawHook cleared = hook.prepareRun(3, false);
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

/// A gaussian holder of \p numChains chains on a small data set, as a creation
/// route leaves one: the same sampler at every call.
dbarts_sampler_t makeHolder(std::size_t numChains) {
  const std::size_t n = 60, p = 2;
  const std::uint64_t shared = rngState;
  rngState = 4021;
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n * p; ++i) x[i] = runif01();
  for (std::size_t i = 0; i < n; ++i) y[i] = x[i] + 0.1 * runif01();
  rngState = shared;
  SamplerOptions options;
  options.numTrees = 5;
  options.numChains = numChains;
  bartcore_bridge::ChainRngs rngs(numChains);
  for (std::size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], static_cast<std::uint_least32_t>(811 + c));
  }
  dbarts_sampler_t holder{
    createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                  ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542,
                  options, rngs.data()),
    std::move(rngs), true};
  holder.ownedResponse = std::move(y);  // which the engine borrows
  return holder;
}

/// A status against this thread's message, printed where they are not
/// \p expected and \p message.
bool failedWith(dbarts_status status, dbarts_status expected,
                const std::string& message) {
  const bool matches =
    status == expected && message == dbarts_lastErrorMessage();
  if (!matches)
    printf("  status %d, message '%s'\n", status, dbarts_lastErrorMessage());
  return matches;
}

// Every exception's category, and which messages are the C++ library's own.
void testExceptionStatuses() {
  using bartcore_bridge::CapturedError;
  struct EngineAllocation : std::bad_alloc {
    const char* what() const noexcept override { return "engine words"; }
  };
  struct EngineLength : std::length_error {
    EngineLength() : std::length_error("engine words") {}
  };
  auto captured = [](auto&& body) {
    CapturedError error;
    error.refused = error.libraryWords = error.pollError = true;
    check(!bartcore_bridge::captureExceptions(error, body),
          "capi capture: an exception is reported");
    return error;
  };
  auto is = [](const CapturedError& error, dbarts_status status,
               const char* message, bool refused, bool libraryWords) {
    return error.status == status && error.failed() &&
           (message == nullptr || std::string(message) == error.message) &&
           error.refused == refused && error.libraryWords == libraryWords &&
           !error.pollError;
  };
  bool refused = true;
  for (dbarts_status status :
       {DBARTS_UNSUPPORTED, DBARTS_INVALID_ARGUMENT, DBARTS_CALLBACK_FAILED})
    refused = refused &&
      is(captured([&] { bartcore_bridge::refuse(status, "words"); }), status,
         "words", true, false);
  check(refused, "capi capture: a refusal keeps its status and its words");
  check(is(captured([] { throw std::invalid_argument("x"); }),
           DBARTS_INVALID_ARGUMENT, "x", false, false) &&
          is(captured([] { throw std::logic_error("x"); }),
             DBARTS_INVALID_ARGUMENT, "x", false, false) &&
          is(captured([] { throw std::runtime_error("x"); }), DBARTS_FAILED,
             "x", false, false) &&
          is(captured([] { throw 3; }), DBARTS_FAILED, "unknown C++ exception",
             false, false),
        "capi capture: a logic error is the call's fault, anything else a "
        "failure");
  check(is(captured([] { throw std::bad_alloc(); }), DBARTS_OUT_OF_MEMORY,
           nullptr, false, true) &&
          is(captured([] { throw std::bad_array_new_length(); }),
             DBARTS_OUT_OF_MEMORY, nullptr, false, true) &&
          is(captured([] { throw std::length_error("vector"); }),
             DBARTS_OUT_OF_MEMORY, "vector", false, true) &&
          is(captured([] { throw EngineAllocation(); }), DBARTS_OUT_OF_MEMORY,
             "engine words", false, false) &&
          is(captured([] { throw EngineLength(); }), DBARTS_OUT_OF_MEMORY,
             "engine words", false, false),
        "capi capture: an allocation failure, its words the library's or the "
        "engine's");
  bartcore::NonFiniteSweep sweep(
    1, 7, true, bartcore::NonFiniteQuantity::linearLeaves, 0, {2.0}, true);
  const CapturedError notFinite = captured([&] { throw sweep; });
  check(is(notFinite, DBARTS_NOT_FINITE, sweep.what(), false, false) &&
          notFinite.chainIndex == 1 && notFinite.sweep == 7 &&
          notFinite.grow &&
          notFinite.quantity == bartcore::NonFiniteQuantity::linearLeaves,
        "capi capture: a sweep that was not finite keeps its fields, whatever "
        "the quantity");
  CapturedError untouched;
  bool jumped = false;
  try {
    bartcore_bridge::captureExceptions(
      untouched, [] { throw bartcore_host::PendingJump{nullptr}; });
  } catch (const bartcore_host::PendingJump&) {
    jumped = true;
  }
  check(jumped && !untouched.failed() &&
          bartcore_bridge::captureExceptions(untouched, [] {}) &&
          !untouched.failed(),
        "capi capture: a pending jump passes through, and a success records "
        "nothing");
}

void testStatusWords() {
  const struct { int status; const char* words; } table[] = {
    {0, "success"},
    {1, "success; the response transform was kept"},
    {2, "stopped by a callback"},
    {-1, "not supported by this sampler"},
    {-2, "invalid argument"},
    {-3, "out of memory"},
    {-4, "interrupted"},
    {-5, "a callback failed"},
    {-6, "the sampler could not complete the call"},
    {-7, "a sweep left values that are not finite or not accurate"},
    {-8, "unknown status"},
    {3, "unknown status"}};
  bool matches = true;
  for (const auto& row : table)
    matches = matches && std::string(row.words) == dbarts_statusString(row.status);
  check(matches, "capi status: each status has its words");
}

// A failure is a status and a message naming the entry; a success leaves the
// message; and each thread has its own.
void testMessages() {
  std::string fresh = "unread", elsewhere;
  dbarts_sampler_t holder = makeHolder(1);
  std::thread([&] {
    fresh = dbarts_lastErrorMessage();
    dbarts_sampler_setVerbose(&holder, 1, 0);
    elsewhere = dbarts_lastErrorMessage();
  }).join();
  check(fresh.empty(), "capi message: empty where no call has failed");
  const std::string badSigma =
    "dbarts_sampler_setSigma: sigma must be finite and positive";
  check(failedWith(dbarts_sampler_setSigma(&holder, -1.0),
                   DBARTS_INVALID_ARGUMENT, badSigma) &&
          elsewhere ==
            "dbarts_sampler_setVerbose: printEvery must be at least 1",
        "capi message: a failure names its entry, on its own thread");
  check(dbarts_sampler_setSigma(&holder, 0.5) == DBARTS_OK &&
          badSigma == dbarts_lastErrorMessage(),
        "capi message: a success leaves the last failure's");

  std::vector<double> values(60);
  check(failedWith(dbarts_sampler_getLatents(&holder, values.data()),
                   DBARTS_UNSUPPORTED,
                   "dbarts_sampler_getLatents: this sampler's family has no "
                   "latent values"),
        "capi message: what the sampler can never do is unsupported");
  dbarts_results results;
  std::memset(&results, 0, sizeof results);
  check(failedWith(dbarts_sampler_run(&holder, 0, 1, &results),
                   DBARTS_INVALID_ARGUMENT,
                   "dbarts_sampler_run: results.structSize is 0 - set it to "
                   "sizeof(dbarts_results) (e.g. dbarts_results s = "
                   "DBARTS_RESULTS_INIT)"),
        "capi message: a results struct of no size is refused");
  check(failedWith(dbarts_sampler_setTreeStorage(&holder, 1, 0),
                   DBARTS_INVALID_ARGUMENT,
                   "dbarts_sampler_setTreeStorage: keepTrees needs a "
                   "numSamplesToStore of at least 1") &&
          dbarts_sampler_setTreeStorage(&holder, 0, 0) == DBARTS_OK,
        "capi message: a tree store with no draws to keep is refused");
  const std::size_t zero = 0, two = 2, nine = 9;
  check(failedWith(dbarts_sampler_printTrees(&holder, 1, &zero, 1, &zero, 1,
                                             &zero, 1, 1),
                   DBARTS_INVALID_ARGUMENT,
                   "dbarts_sampler_printTrees: forest index 1 is out of range; "
                   "the sampler has 1") &&
          failedWith(dbarts_sampler_printTrees(&holder, 0, &two, 1, &zero, 1,
                                               &zero, 1, 1),
                     DBARTS_INVALID_ARGUMENT,
                     "dbarts_sampler_printTrees: chain index 2 is out of "
                     "range; the sampler has 1") &&
          failedWith(dbarts_sampler_printTrees(&holder, 0, &zero, 1, &zero, 1,
                                               &nine, 1, 1),
                     DBARTS_INVALID_ARGUMENT,
                     "dbarts_sampler_printTrees: tree index 9 is out of range; "
                     "the forest has 5"),
        "capi message: an index past its range is named, from 0");
  check(dbarts_sampler_destroy(&holder) == DBARTS_OK &&
          dbarts_sampler_destroy(&holder) == DBARTS_OK &&
          dbarts_sampler_destroy(nullptr) == DBARTS_OK,
        "capi destroy: a second one, and one of nothing, do nothing");
}

/// Each chain's hook calls entries on the sampler that is running it.
struct EntriesFromHook {
  dbarts_sampler_t* holder;
  std::vector<double> offset = std::vector<double>(60, 0.25);
  std::atomic<int> refused{0};
  std::atomic<int> calls{0};
};

int callEntries(void* context, dbarts_chain_view*, std::size_t, int) {
  EntriesFromHook& calls = *static_cast<EntriesFromHook*>(context);
  auto count = [&calls](dbarts_status status, const char* entry) {
    const std::string message =
      std::string(entry) + ": called during this sampler's run; a sweep hook "
                           "changes its chain through the chain view";
    ++calls.calls;
    if (status == DBARTS_INVALID_ARGUMENT &&
        message == dbarts_lastErrorMessage())
      ++calls.refused;
  };
  std::vector<double> latents(60);
  count(dbarts_sampler_setOffset(calls.holder, calls.offset.data(), 0),
        "dbarts_sampler_setOffset");
  count(dbarts_sampler_setSweepHook(calls.holder, nullptr, nullptr),
        "dbarts_sampler_setSweepHook");
  count(dbarts_sampler_getLatents(calls.holder, latents.data()),
        "dbarts_sampler_getLatents");
  count(dbarts_sampler_run(calls.holder, 0, 1, nullptr), "dbarts_sampler_run");
  // rows enough for two threads, which could be those the run is on
  const std::size_t numRows = 30000;
  const std::vector<double> xNew(2 * numRows, 1.0);
  std::vector<double> fits(2 * numRows);
  dbarts_predictor_source source = DBARTS_PREDICTOR_SOURCE_INIT;
  source.numRows = numRows;
  source.numColumns = 2;
  source.denseValues = xNew.data();
  count(dbarts_sampler_predict(calls.holder, &source, nullptr, 2, fits.data()),
        "dbarts_sampler_predict");
  count(dbarts_sampler_destroy(calls.holder), "dbarts_sampler_destroy");
  return 0;
}

// An entry is refused during its sampler's own run, on every thread, having
// touched nothing, and at no other time. The run itself goes on.
void testEntriesRefusedDuringRun() {
  for (std::size_t threads = 1; threads <= 2; ++threads) {
    dbarts_sampler_t holder = makeHolder(2);
    dbarts_sampler_t alone = makeHolder(2);
    holder.sampler->setNumThreads(threads);
    alone.sampler->setNumThreads(threads);
    EntriesFromHook calls;
    calls.holder = &holder;
    check(dbarts_sampler_setSweepHook(&holder, &callEntries, &calls) ==
            DBARTS_OK,
          "capi in-run: the hook registers");
    std::vector<double> hooked(6), plain(6);
    dbarts_results results = DBARTS_RESULTS_INIT;
    results.sigma = hooked.data();
    const dbarts_status status = dbarts_sampler_run(&holder, 1, 3, &results);
    results.sigma = plain.data();
    dbarts_sampler_run(&alone, 1, 3, &results);
    check(status == DBARTS_OK && calls.calls == 48 && calls.refused == 48 &&
            hooked == plain,
          "capi in-run: every entry is refused in the running sampler's hook, "
          "and the draws are those of a run that asked for nothing");
    check(dbarts_sampler_setOffset(&holder, calls.offset.data(), 0) ==
              DBARTS_OK && !holder.isRunning(),
          "capi in-run: the same call is taken once the run is over");
    dbarts_sampler_destroy(&holder);
    check(!holder.isRunning(),
          "capi in-run: a released engine is not running");
  }
}

/// How one chain's callback ends its run; every other chain waits, in its own
/// first call, until that chain has.
struct Ending {
  enum class How { returns, throws, throwsOther } how = How::returns;
  int value = 0;
  std::size_t chain = 0;
  bool everyChain = false;
  int answer(std::size_t chainIndex) const {
    if (!everyChain && chainIndex != chain) return 0;
    if (how == How::throws)
      throw std::runtime_error("chain " + std::to_string(chainIndex + 1) +
                               " gave up");
    if (how == How::throwsOther) throw 3;
    return value;
  }
};
int endDraw(void* context, const dbarts_draw* draw) {
  return static_cast<const Ending*>(context)->answer(draw->chainIndex);
}
int endSweep(void* context, dbarts_chain_view* view, std::size_t, int) {
  return static_cast<const Ending*>(context)->answer(view->chainIndex);
}

// A callback's sign rule, for both callbacks, inline and on workers.
void testCallbackEndings() {
  using How = Ending::How;
  for (std::size_t threads = 1; threads <= 2; ++threads)
    for (bool sweep : {true, false}) {
      dbarts_sampler_t holder = makeHolder(2);
      holder.sampler->setNumThreads(threads);
      const std::string who = sweep ? "the sweep hook" : "the draw callback";
      auto runWith = [&](Ending& ending) {
        if (sweep) dbarts_sampler_setSweepHook(&holder, &endSweep, &ending);
        else dbarts_sampler_setDrawCallback(&holder, &endDraw, &ending, 0);
        return dbarts_sampler_run(&holder, 0, 3, nullptr);
      };
      Ending stop{How::returns, 5, 1};
      check(runWith(stop) == DBARTS_STOPPED,
            "capi ending: a positive return is a stop");
      Ending fails{How::returns, -4, 1};
      check(failedWith(runWith(fails), DBARTS_CALLBACK_FAILED,
                       who + " for chain 2 returned -4"),
            "capi ending: a negative return is the callback's failure, its "
            "chain counted from 1 and no entry named");
      Ending throws{How::throws, 0, 1};
      check(failedWith(runWith(throws), DBARTS_CALLBACK_FAILED,
                       who + " for chain 2 threw: chain 2 gave up"),
            "capi ending: an exception is a failure in its own words");
      Ending throwsOther{How::throwsOther, 0, 0};
      check(failedWith(runWith(throwsOther), DBARTS_CALLBACK_FAILED,
                       who + " for chain 1 threw: an exception not derived "
                             "from std::exception"),
            "capi ending: so is one of any other type");
      check(!(sweep ? holder.sweepHook.guard
                    : holder.drawHook.guard).thrown(0),
            "capi ending: the exception is let go with the run");
      Ending none;
      check(runWith(none) == DBARTS_OK,
            "capi ending: the sampler runs on afterwards");
    }
}

// Which report a run keeps: a failure over a stop, then the lowest chain,
// whatever order they came in.
void testCallbackStopOrder() {
  using bartcore::CallbackStop;
  const auto draw = CallbackStop::Source::drawCallback;
  const auto sweep = CallbackStop::Source::sweepHook;
  const struct { std::size_t chain; int value; } reports[] = {
    {2, 1}, {0, 4}, {3, -1}, {1, -2}};
  int order[] = {0, 1, 2, 3};
  bool lowestFailure = true;
  do {
    CallbackStop stop;
    for (int which : order)
      stop.record(which == 3 ? draw : sweep, reports[which].chain,
                  reports[which].value);
    lowestFailure = lowestFailure && stop.kind == CallbackStop::Kind::failure &&
                    stop.chainIndex == 1 && stop.value == -2 &&
                    stop.source == draw;
  } while (std::next_permutation(order, order + 4));
  CallbackStop stops;
  stops.record(sweep, 2, 1);
  stops.record(sweep, 0, 4);
  stops.record(sweep, 1, 9);
  check(lowestFailure && stops.kind == CallbackStop::Kind::stop &&
          stops.chainIndex == 0 && stops.value == 4,
        "capi ending: the lowest failing chain is kept, and no stop hides it");
}

/// A small gaussian description, its arrays held beside it.
struct SmallSpec {
  static constexpr std::size_t n = 30, p = 2;
  std::vector<double> x, y;
  dbarts_predictor_source source = DBARTS_PREDICTOR_SOURCE_INIT;
  dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;

  SmallSpec() : x(n * p), y(n) {
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = static_cast<double>((7 * i) % n);
      x[i + n] = static_cast<double>((11 * i) % n);
      y[i] = 0.1 * x[i] + std::sin(static_cast<double>(i));
    }
    source.numRows = n;
    source.numColumns = p;
    source.denseValues = x.data();
    spec.x = &source;
    spec.y = y.data();
    spec.sigmaEstimate = 1.0;
    spec.numTrees = 5;
    spec.numChains = 2;
    spec.hasSeed = 1;
    spec.seed = 7;
  }
};

/// The sigma and fits of a short run, through the entry.
std::vector<double> flatDraws(dbarts_sampler* sampler) {
  constexpr std::size_t draws = 2 * 3;
  std::vector<double> values(draws * (1 + SmallSpec::n));
  dbarts_results results = DBARTS_RESULTS_INIT;
  results.sigma = values.data();
  results.train = values.data() + draws;
  check(dbarts_sampler_run(sampler, 2, 3, &results) == DBARTS_OK,
        "capi create: a created sampler runs");
  return values;
}

// The creation entry: what it makes is what the shared build makes of the same
// description, its handle is the caller's whole, and a failure leaves NULL and
// a message that names the entry even where the engine's words do not.
void testCreate() {
  SmallSpec given;
  dbarts_sampler* created = nullptr;
  check(dbarts_sampler_create(&given.spec, &created) == DBARTS_OK &&
          created != nullptr && created->ownedByCaller,
        "capi create: a handle its caller owns");
  std::unique_ptr<dbarts_sampler_t> built =
    bartcore_bridge::buildSampler(&given.spec, {}, "e");
  check(!built->ownedByCaller && flatDraws(created) == flatDraws(built.get()),
        "capi create: the draws are the shared build's");
  check(dbarts_sampler_destroy(created) == DBARTS_OK,
        "capi destroy: a created sampler is freed");
  check(dbarts_sampler_destroy(built.get()) == DBARTS_OK &&
          built->sampler == nullptr &&
          dbarts_sampler_destroy(built.get()) == DBARTS_OK &&
          dbarts_sampler_destroy(nullptr) == DBARTS_OK,
        "capi destroy: an R object's keeps its holder, a second one and NULL "
        "do nothing");

  auto refuses = [](const dbarts_sampler_spec* spec, dbarts_status status,
                    const std::string& text) {
    dbarts_sampler_t held{nullptr, bartcore_bridge::ChainRngs{}, true};
    dbarts_sampler* handle = &held;
    dbarts_status answer = dbarts_sampler_create(spec, &handle);
    std::string message = dbarts_lastErrorMessage();
    if (answer != status || message != text)
      printf("  status %d, message '%s'\n", answer, message.c_str());
    check(answer == status && handle == nullptr && message == text,
          ("capi create: " + text).c_str());
  };
  refuses(nullptr, DBARTS_INVALID_ARGUMENT,
          "dbarts_sampler_create: spec is NULL");
  dbarts_sampler_spec spec = given.spec;
  spec.structSize = 0;
  refuses(&spec, DBARTS_INVALID_ARGUMENT,
          "dbarts_sampler_create: spec.structSize is 0 - set it to "
          "sizeof(dbarts_sampler_spec) (e.g. dbarts_sampler_spec s = "
          "DBARTS_SAMPLER_SPEC_INIT, or dbarts_sampler_spec_init(&s, "
          "sizeof s))");
  spec = given.spec;
  spec.hasSeed = 0;
  refuses(&spec, DBARTS_INVALID_ARGUMENT,
          "dbarts_sampler_create: no seed: set spec.hasSeed and spec.seed, or "
          "spec.chainSeeds");
  spec = given.spec;
  spec.family = DBARTS_FAMILY_MULTINOMIAL;
  refuses(&spec, DBARTS_UNSUPPORTED,
          "dbarts_sampler_create: this build creates no multinomial sampler "
          "from C");
  spec = given.spec;
  spec.family = DBARTS_FAMILY_AFT;
  refuses(&spec, DBARTS_INVALID_ARGUMENT,
          "dbarts_sampler_create: aft (survival) models require a status "
          "vector");
}

// The initializer as an entry: the macro's bytes at the library's own size, cut
// short for an older caller and zeros past it for a newer one.
void testSpecInit() {
  struct Newer {
    dbarts_sampler_spec known;
    double appended[2];
  };
  const dbarts_sampler_spec initial = DBARTS_SAMPLER_SPEC_INIT;
  // The macro states every member and no padding, so the fields are compared,
  // here through what a creation reads of them.
  Newer newer;
  std::memset(&newer, 0xa5, sizeof newer);
  check(dbarts_sampler_spec_init(&newer.known, sizeof newer) == DBARTS_OK &&
          newer.known.structSize == sizeof newer && newer.known.x == nullptr &&
          newer.known.numTrees == initial.numTrees &&
          newer.known.sigmaPriorScale == initial.sigmaPriorScale &&
          newer.known.weightsType == DBARTS_WEIGHTS_PRECISION &&
          newer.known.sparseDensityThreshold ==
            initial.sparseDensityThreshold &&
          newer.appended[0] == 0.0 && newer.appended[1] == 0.0,
        "capi spec init: a larger struct is initialized and zeroed past it");
  SmallSpec given;
  newer.known.x = &given.source;
  newer.known.y = given.y.data();
  newer.known.sigmaEstimate = 1.0;
  newer.known.hasSeed = 1;
  dbarts_sampler* created = nullptr;
  check(dbarts_sampler_create(&newer.known, &created) == DBARTS_OK,
        "capi spec init: and creates a sampler as it stands");
  dbarts_sampler_destroy(created);
  newer.appended[1] = 1.0;
  check(dbarts_sampler_create(&newer.known, &created) == DBARTS_UNSUPPORTED,
        "capi spec init: until it asks for what this library does not know");

  dbarts_sampler_spec small;
  std::memset(&small, 0xa5, sizeof small);
  const dbarts_sampler_spec before = small;
  check(dbarts_sampler_spec_init(&small, sizeof small - 1) ==
            DBARTS_INVALID_ARGUMENT &&
          std::memcmp(&small, &before, sizeof small) == 0 &&
          dbarts_sampler_spec_init(&small, 0) == DBARTS_INVALID_ARGUMENT &&
          std::string(dbarts_lastErrorMessage()) ==
            "dbarts_sampler_spec_init: structSize 0 is smaller than any "
            "dbarts_sampler_spec",
        "capi spec init: a size below the first release's writes nothing");
}

// The caller's results struct at another size than the library's: a longer one,
// a later release's, is filled in what this one knows and keeps the rest as it
// was, whatever that is; a shorter one than any release's is refused, with
// nothing written and nothing drawn.
void testResultsSizes() {
  struct Newer {
    dbarts_results known = DBARTS_RESULTS_INIT;
    double* appended;
  };
  SmallSpec given;
  dbarts_sampler *sampler = nullptr, *alone = nullptr;
  check(dbarts_sampler_create(&given.spec, &sampler) == DBARTS_OK &&
          dbarts_sampler_create(&given.spec, &alone) == DBARTS_OK,
        "capi results: two samplers of one description");
  double sigma[6], untouched = 2.5;
  std::fill(sigma, sigma + 6, -1.0);
  dbarts_results shorter = DBARTS_RESULTS_INIT;
  shorter.structSize = sizeof(dbarts_results) - 1;
  shorter.sigma = sigma;
  check(failedWith(dbarts_sampler_run(sampler, 0, 3, &shorter),
                   DBARTS_INVALID_ARGUMENT,
                   "dbarts_sampler_run: structSize " +
                     std::to_string(sizeof(dbarts_results) - 1) +
                     " is smaller than any dbarts_results") &&
          std::all_of(sigma, sigma + 6, [](double s) { return s == -1.0; }),
        "capi results: a size below the first release's is refused");

  Newer newer;
  newer.known.structSize = sizeof newer;
  newer.known.sigma = sigma;
  newer.appended = &untouched;
  double expected[6];
  dbarts_results own = DBARTS_RESULTS_INIT;
  own.sigma = expected;
  check(dbarts_sampler_run(sampler, 2, 3, &newer.known) == DBARTS_OK &&
          dbarts_sampler_run(alone, 2, 3, &own) == DBARTS_OK &&
          std::equal(sigma, sigma + 6, expected) &&
          newer.known.structSize == sizeof newer &&
          newer.appended == &untouched && untouched == 2.5,
        "capi results: a longer struct is filled, its unknown field left");
  dbarts_sampler_destroy(sampler);
  dbarts_sampler_destroy(alone);
}

// What predict refuses: an offset that is NaN, a source longer than the
// library's that asks for something, a sampler that keeps trees and has none.
void testPredictRefusals() {
  SmallSpec given;
  given.spec.keepTrees = 1;
  given.spec.numSamplesToStore = 2;
  dbarts_sampler* sampler = nullptr;
  check(dbarts_sampler_create(&given.spec, &sampler) == DBARTS_OK,
        "capi predict: a sampler that keeps trees");
  std::vector<double> fits(SmallSpec::n * 2 * 2, -1.0);
  check(failedWith(
          dbarts_sampler_predict(sampler, &given.source, nullptr, 1,
                                 fits.data()),
          DBARTS_INVALID_ARGUMENT,
          "dbarts_sampler_predict: the saved-tree store holds no recorded "
          "draws; run the sampler with keepTrees on before reading from it"),
        "capi predict: an empty tree store is refused");
  check(dbarts_sampler_run(sampler, 0, 2, nullptr) == DBARTS_OK,
        "capi predict: two draws kept");
  std::vector<double> offset(SmallSpec::n, 0.5);
  offset[SmallSpec::n - 1] = std::nan("");
  check(failedWith(dbarts_sampler_predict(sampler, &given.source,
                                          offset.data(), 1, fits.data()),
                   DBARTS_INVALID_ARGUMENT,
                   "dbarts_sampler_predict: offsetTest contains NaN values"),
        "capi predict: a NaN offset is refused");
  struct Newer {
    dbarts_predictor_source known;
    const double* appended;
  } newer{given.source, nullptr};
  newer.known.structSize = sizeof newer;
  check(std::all_of(fits.begin(), fits.end(),
                    [](double fit) { return fit == -1.0; }) &&
          dbarts_sampler_predict(sampler, &newer.known, nullptr, 1,
                                 fits.data()) == DBARTS_OK,
        "capi predict: a longer source with nothing in its unknown field");
  newer.appended = fits.data();
  check(dbarts_sampler_predict(sampler, &newer.known, nullptr, 1,
                               fits.data()) == DBARTS_UNSUPPORTED,
        "capi predict: and with something there, refused");
  dbarts_sampler_destroy(sampler);
}

/// Sets chain sigma where the family has one to set.
int setSigmaFromHook(void*, dbarts_chain_view* view, std::size_t, int) {
  return view->setSigma(view, 0.5) == DBARTS_INVALID_ARGUMENT;
}

int readInfoFromDraw(void* context, const dbarts_draw*) {
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  return dbarts_sampler_getInfo(static_cast<dbarts_sampler*>(context), &info) ==
             DBARTS_OK &&
           info.numSavedSamples == 0
           ? 0
           : -1;
}

/// A sampler's life through the entries, on the calling thread: every number it
/// gave, and in \p whole whether each call did what it does alone.
std::vector<double> lifeOnOneThread(int family, bool& whole) {
  constexpr std::size_t draws = 2 * 3, n = SmallSpec::n;
  SmallSpec given;
  for (std::size_t i = 0; i < n; ++i) {
    if (family == DBARTS_FAMILY_PROBIT) given.y[i] = given.x[i] > 14.0;
    if (family == DBARTS_FAMILY_ORDINAL) given.y[i] = double(i % 3);
    if (family == DBARTS_FAMILY_NBINOM) given.y[i] = double((5 * i) % 4);
  }
  given.spec.family = family;
  given.spec.numCategories = 3;
  given.spec.kIsDrawn = 1;
  given.spec.numThreads = 2;
  given.spec.seed = 7 + static_cast<unsigned int>(family);
  given.spec.keepTrees = 1;
  given.spec.numSamplesToStore = 3;
  // so many that a predict of the few rows is worth two threads
  given.spec.numTrees = 360;
  std::vector<double> values(2 * draws * n + 2);
  double* fits = values.data() + draws * n;
  dbarts_results results = DBARTS_RESULTS_INIT;
  results.train = values.data();
  dbarts_sampler* sampler = nullptr;
  whole = dbarts_sampler_create(&given.spec, &sampler) == DBARTS_OK &&
          dbarts_sampler_setSweepHook(sampler, &setSigmaFromHook, nullptr) ==
            DBARTS_OK &&
          dbarts_sampler_setDrawCallback(sampler, &readInfoFromDraw, sampler,
                                         DBARTS_DRAW_ALL) == DBARTS_OK &&
          dbarts_sampler_run(sampler, 5, 3, &results) == DBARTS_OK;
  if (!whole) return values;
  const std::string message =
    "dbarts_sampler_setVerbose: printEvery must be at least 1";
  whole = failedWith(dbarts_sampler_setVerbose(sampler, 1, 0),
                     DBARTS_INVALID_ARGUMENT, message);
  for (int i = 0; i < 20; ++i)
    whole = dbarts_sampler_predict(sampler, &given.source, nullptr, 2, fits) ==
              DBARTS_OK &&
            whole;
  whole = message == dbarts_lastErrorMessage() &&
          dbarts_sampler_getSigmas(sampler, fits + draws * n) == DBARTS_OK &&
          dbarts_sampler_destroy(sampler) == DBARTS_OK && whole;
  return values;
}

// Test rows linked to the training rows' offset follow
// dbarts_sampler_setOffset, and dbarts_sampler_setTestOffset ends that.
void testLinkedOffsetEntries() {
  constexpr std::size_t n = SmallSpec::n, draws = 2;
  SmallSpec given;
  given.spec.xTest = &given.source;  // the training rows themselves
  std::vector<double> offset(n), later(n);
  for (std::size_t i = 0; i < n; ++i) {
    offset[i] = std::sin(static_cast<double>(i));
    later[i] = 0.5 - offset[i];
  }
  dbarts_sampler *linked = nullptr, *plain = nullptr;
  bool whole = dbarts_sampler_create(&given.spec, &linked) == DBARTS_OK &&
               dbarts_sampler_create(&given.spec, &plain) == DBARTS_OK;
  if (!whole) {
    check(whole, "capi linked offset: the samplers are created");
    return;
  }
  // the entry set to both, then one draw a chain, with byHand added to the
  // plain sampler's test fits
  auto follows = [&](const double* trainingOffset, const double* byHand) {
    std::vector<double> a(draws * n), b(draws * n);
    dbarts_results results = DBARTS_RESULTS_INIT;
    results.test = a.data();
    bool same =
      dbarts_sampler_setOffset(linked, trainingOffset, 0) == DBARTS_OK &&
      dbarts_sampler_run(linked, 0, 1, &results) == DBARTS_OK;
    results.test = b.data();
    same = dbarts_sampler_setOffset(plain, trainingOffset, 0) == DBARTS_OK &&
           dbarts_sampler_run(plain, 0, 1, &results) == DBARTS_OK && same;
    for (std::size_t k = 0; k < b.size(); ++k) b[k] += byHand[k % n];
    return same && a == b;
  };
  linked->sampler->linkTestOffset(nullptr);
  whole = follows(offset.data(), offset.data());
  whole = follows(later.data(), later.data()) && whole;
  check(whole, "capi linked offset: the test rows follow each set of the "
               "training offset");
  whole = dbarts_sampler_setTestOffset(linked, offset.data()) == DBARTS_OK;
  check(follows(later.data(), offset.data()) && whole,
        "capi linked offset: until they are given one of their own");
  dbarts_sampler_destroy(plain);
  dbarts_sampler_destroy(linked);
}

// Different samplers at once on different threads, which the header allows:
// each draws, predicts and reports what it does alone.
void testSamplersOnThreads() {
  const int families[] = {DBARTS_FAMILY_GAUSSIAN, DBARTS_FAMILY_PROBIT,
                          DBARTS_FAMILY_ORDINAL, DBARTS_FAMILY_NBINOM};
  constexpr std::size_t count = std::size(families);
  std::vector<double> together[count];
  bool whole[count] = {};
  std::vector<std::thread> threads;
  for (std::size_t t = 0; t < count; ++t)
    threads.emplace_back(
      [&, t] { together[t] = lifeOnOneThread(families[t], whole[t]); });
  for (std::thread& thread : threads) thread.join();
  for (std::size_t t = 0; t < count; ++t) {
    bool wholeAlone = false;
    const std::vector<double> alone = lifeOnOneThread(families[t], wholeAlone);
    check(whole[t] && wholeAlone && together[t] == alone,
          ("capi threads: a sampler of family " + std::to_string(families[t]) +
           " beside three others does what it does alone")
            .c_str());
  }
}

/// Every member of two infos but the caller's four, which the binding below
/// also holds to being all there are.
bool sameFacts(const dbarts_sampler_info& a, const dbarts_sampler_info& b) {
  auto facts = [](const dbarts_sampler_info& info) {
    const auto& [structSize, forestsLength, forestStride, forests,
                 numObservations, numPredictors, numTestObservations, numChains,
                 numForests, numSavedSamples, numFittedValuesPerObservation,
                 numVariableCountForests, family, kIsSampled, usesDart,
                 usesVarianceForest, usesStudentResidual] = info;
    return std::vector<std::size_t>{
      numObservations, numPredictors, numTestObservations, numChains,
      numForests, numSavedSamples, numFittedValuesPerObservation,
      numVariableCountForests, static_cast<std::size_t>(family),
      static_cast<std::size_t>(kIsSampled), static_cast<std::size_t>(usesDart),
      static_cast<std::size_t>(usesVarianceForest),
      static_cast<std::size_t>(usesStudentResidual)};
  };
  return facts(a) == facts(b);
}

/// The facts each chain's hook reads, at every sweep, against those before.
struct FactsFromHook {
  dbarts_sampler* sampler;
  dbarts_sampler_info before;
  std::atomic<int> same{0};
};

int readFacts(void* context, dbarts_chain_view*, std::size_t, int) {
  FactsFromHook& reads = *static_cast<FactsFromHook*>(context);
  dbarts_forest_info forest = DBARTS_FOREST_INFO_INIT;
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  info.forests = &forest;
  info.forestsLength = 1;
  if (dbarts_sampler_getInfo(reads.sampler, &info) == DBARTS_OK &&
      sameFacts(info, reads.before) && forest.numTrees == 5)
    ++reads.same;
  return 0;
}

// The facts read from every chain's hook, while chain 0 draws the k that one of
// them is read from, are those of before the run; the run's own draws are
// counted after it.
void testInfoDuringRun() {
  for (std::size_t threads = 1; threads <= 2; ++threads) {
    SmallSpec given;
    given.spec.kIsDrawn = 1;
    given.spec.keepTrees = 1;
    given.spec.numSamplesToStore = 9;
    given.spec.numThreads = threads;
    FactsFromHook reads;
    check(dbarts_sampler_create(&given.spec, &reads.sampler) == DBARTS_OK &&
            dbarts_sampler_run(reads.sampler, 0, 2, nullptr) == DBARTS_OK,
          "capi info: a sampler that has drawn");
    reads.before = DBARTS_SAMPLER_INFO_INIT;
    dbarts_sampler_getInfo(reads.sampler, &reads.before);
    check(reads.before.numSavedSamples == 2 && reads.before.kIsSampled == 1 &&
            reads.before.numObservations == SmallSpec::n &&
            reads.before.family == DBARTS_FAMILY_GAUSSIAN,
          "capi info: the facts as they stand");
    dbarts_sampler_setSweepHook(reads.sampler, &readFacts, &reads);
    check(dbarts_sampler_run(reads.sampler, 10, 3, nullptr) == DBARTS_OK &&
            reads.same == 26,
          "capi info: a hook reads the facts of before the run");
    dbarts_sampler_info after = DBARTS_SAMPLER_INFO_INIT;
    dbarts_sampler_getInfo(reads.sampler, &after);
    reads.before.numSavedSamples = 5;
    check(sameFacts(after, reads.before),
          "capi info: the run's draws are counted after it");
    dbarts_sampler_destroy(reads.sampler);
  }
}

}  // namespace

void runCapiTests() {
  testInfoDuringRun();
  testCreate();
  testSpecInit();
  testResultsSizes();
  testPredictRefusals();
  testSamplersOnThreads();
  testLinkedOffsetEntries();
  testAdapterCopiesEveryField();
  testRegistration();
  testSweepHookView();
  testExceptionStatuses();
  testStatusWords();
  testMessages();
  testEntriesRefusedDuringRun();
  testCallbackStopOrder();
  testCallbackEndings();
  printf("ok: flat C API per-draw struct, adapter and registration\n");
  printf("ok: flat C API sweep hook registration and chain view\n");
  printf("ok: flat C API statuses, messages and endings of a run\n");
  printf("ok: flat C API creation, its initializer and destroy\n");
  printf("ok: flat C API structs of another size\n");
  printf("ok: flat C API samplers on threads of their own\n");
  printf("ok: flat C API facts, during a run and after\n");
  printf("ok: flat C API entries refused during the sampler's own run\n");
}
