// The observer that writes a run's draws in the order an R fit stores them
// (fit_draws.hpp): every value of every channel lands in its place, and only
// there, whatever the number of draws beside a block's, the order the chains'
// draws come in and the order of the fit's draws. The draws are made here, so
// what each place should hold is written out; test-packaging-copies.R holds
// the same against the engine's own run. And the store of what a sampler's kept
// draws hold beside their trees (kept_draws.hpp), where it cannot be allocated.

#include "common.hpp"

#include <exception>
#include <limits>
#include <thread>

#include "fit_draws.hpp"
#include "kept_draws.hpp"

using bartcore::DrawOrder;
using bartcore_bridge::FitDraws;

namespace {

/// What no entry holds: neither a square, nor half of one, nor a count here.
constexpr double untouched = 7777.0;

/// A channel's array, two values longer than its draws so that a write past
/// its end shows.
template <typename Value> struct Array {
  explicit Array(std::size_t length)
    : values(length + 2, static_cast<Value>(untouched)) {}
  std::vector<Value> values;
};

/// The value a channel's entry has at one draw: a square, so that its root is
/// exact.
double valueAt(std::size_t chain, std::size_t sample, std::size_t entry) {
  const double root = static_cast<double>(chain * 100000 + sample * 100 + entry);
  return root * root;
}

/// Whether \p array holds \p expected(chain, sample, entry) at every draw's
/// place and is untouched after its end. The place is written out here, not
/// asked of DrawOrder.
template <typename Value, typename Expected>
bool holds(const Array<Value>& array, const DrawOrder& order,
           std::size_t extent, const Expected& expected) {
  const std::size_t draws = order.numSamples * order.numChains;
  for (std::size_t c = 0; c < order.numChains; ++c)
    for (std::size_t s = 0; s < order.numSamples; ++s)
      for (std::size_t i = 0; i < extent; ++i) {
        const std::size_t row = order.mergesChains
          ? c * order.numSamples + s
          : s * order.numChains + c;
        const Value value = array.values[i * draws + row];
        const Value target = static_cast<Value>(expected(c, s, i));
        if (!(value == target || (value != value && target != target)))
          return false;
      }
  return array.values[extent * draws] == static_cast<Value>(untouched) &&
         array.values[extent * draws + 1] == static_cast<Value>(untouched);
}

struct Observed {
  std::size_t numCalls = 0;
  std::size_t stopAt = SIZE_MAX;
  std::vector<double>* values = nullptr;
};

/// Counts its calls, writes two values a chain and stops at the call asked.
int observe(void* context, const DrawInfo* draw) {
  Observed& observed = *static_cast<Observed*>(context);
  if (observed.numCalls++ == observed.stopAt) return 1;
  for (std::size_t i = 0; i < 2; ++i)
    (*observed.values)[draw->chainIndex * 2 + i] =
      valueAt(draw->chainIndex, draw->drawIndex, i);
  return 0;
}

constexpr std::size_t n = 5, nTest = 3, p = 4, numForests = 2;

/// One draw's channels.
struct Draw {
  Draw(std::size_t chain, std::size_t sample)
    : values(n * numForests), counts(p * numForests) {
    for (std::size_t i = 0; i < values.size(); ++i)
      values[i] = valueAt(chain, sample, i);
    for (std::size_t i = 0; i < counts.size(); ++i)
      counts[i] = static_cast<std::uint32_t>(sample * 10 + chain + i);
    info.chainIndex = chain;
    info.drawIndex = sample;
    info.train = values.data();
    info.varianceFits = values.data();
    info.forestFits = values.data();
    info.forestTestFits = values.data() + 1;
    info.varcount = counts.data();
    info.sigma = valueAt(chain, sample, 1);
  }
  std::vector<double> values;
  std::vector<std::uint32_t> counts;
  DrawInfo info;
};

void testOrder(const DrawOrder& order, bool chainsTakeTurns) {
  const std::size_t draws = order.numSamples * order.numChains;
  Array<double> sigma(draws), train(n * draws), test(nTest * draws),
    variance(n * draws), forestFits(n * numForests * draws),
    forestTestFits(nTest * numForests * draws), observed(2 * draws);
  Array<std::uint32_t> counts(p * numForests * draws);

  SamplerShape shape{};
  shape.numObservations = n;
  shape.numTestObservations = nTest;
  shape.numPredictors = p;
  shape.numForests = numForests;
  Results results;
  results.numVariableCountForests = numForests;
  results.sigma = sigma.values.data();
  results.trainingFits = train.values.data();
  results.testFits = test.values.data();
  results.varianceFits = variance.values.data();
  results.forestFits = forestFits.values.data();
  results.forestTestFits = forestTestFits.values.data();
  results.variableCounts = counts.values.data();

  FitDraws fitDraws(order);
  fitDraws.takeChannels(results, shape, 0.5);
  check(results.sigma == nullptr && results.trainingFits == nullptr &&
          results.testFits == nullptr && results.varianceFits == nullptr &&
          results.forestFits == nullptr && results.forestTestFits == nullptr &&
          results.variableCounts == nullptr,
        "every channel stored is taken from the engine");
  check(results.numVariableCountForests == numForests,
        "the channels' widths stay for the engine");

  std::vector<double> current(2 * order.numChains);
  Observed observer;
  observer.values = &current;
  fitDraws.takeObserved(observed.values.data(), 2, current.data());
  const DrawHook hook =
    fitDraws.prepareRun(DrawHook{&observe, &observer, drawGlue});
  check(hook.channels == (drawTrain | drawTest | drawVariance | drawForestFits |
                          drawForestTestFits | drawVariableCounts | drawGlue),
        "the hook asks for the channels stored and the observer's");

  int status = 0;
  const auto give = [&](std::size_t c, std::size_t s) {
    // the test channel is null, as a coupling that defines none gives it
    const Draw draw(c, s);
    status |= hook.fn(hook.context, &draw.info);
  };
  if (chainsTakeTurns) {
    for (std::size_t s = 0; s < order.numSamples; ++s)
      for (std::size_t c = order.numChains; c-- > 0;) give(c, s);
  } else {
    for (std::size_t c = 0; c < order.numChains; ++c)
      for (std::size_t s = 0; s < order.numSamples; ++s) give(c, s);
  }
  check(status == 0 && observer.numCalls == draws,
        "the observer sees every draw");

  check(holds(sigma, order, 1,
              [](std::size_t c, std::size_t s, std::size_t) {
                return valueAt(c, s, 1);
              }),
        "a scalar per draw is in the fit's order");
  check(holds(train, order, n, valueAt), "the fits are in the fit's order");
  check(holds(test, order, nTest,
              [](std::size_t, std::size_t, std::size_t) {
                return std::numeric_limits<double>::quiet_NaN();
              }),
        "a channel the coupling defines no value of is NaN");
  check(holds(variance, order, n,
              [](std::size_t c, std::size_t s, std::size_t i) {
                return std::sqrt(valueAt(c, s, i));
              }),
        "a variance is stored as a standard deviation");
  check(holds(forestFits, order, n * numForests,
              [](std::size_t c, std::size_t s, std::size_t i) {
                return 0.5 * valueAt(c, s, i);
              }),
        "the forests' fits are scaled");
  check(holds(forestTestFits, order, nTest * numForests,
              [](std::size_t c, std::size_t s, std::size_t i) {
                return 0.5 * valueAt(c, s, i + 1);
              }),
        "the forests' fits at the test rows are scaled");
  check(holds(counts, order, p * numForests,
              [](std::size_t c, std::size_t s, std::size_t i) {
                return s * 10 + c + i;
              }),
        "the counts are in the fit's order");
  check(holds(observed, order, 2, valueAt),
        "the observer's values are in the fit's order");
}

/// Chains on threads of their own, whose places in a column are neighbors where
/// the chains are kept apart; the thread sanitizer reads the writes.
void testThreads(bool mergesChains) {
  const DrawOrder order{40, 5, mergesChains};
  Array<double> train(n * order.columnLength());
  SamplerShape shape{};
  shape.numObservations = n;
  Results results;
  results.trainingFits = train.values.data();
  FitDraws fitDraws(order);
  fitDraws.takeChannels(results, shape, 1.0);
  const DrawHook hook = fitDraws.prepareRun(DrawHook());
  std::vector<std::thread> chains;
  for (std::size_t c = 0; c < order.numChains; ++c)
    chains.emplace_back([&hook, &order, c]() {
      for (std::size_t s = 0; s < order.numSamples; ++s) {
        const Draw draw(c, s);
        hook.fn(hook.context, &draw.info);
      }
    });
  for (std::thread& chain : chains) chain.join();
  check(holds(train, order, n, valueAt),
        "chains on threads of their own fill one array");
}

void testStop() {
  const DrawOrder order{4, 1, true};
  Array<double> train(n * 4);
  SamplerShape shape{};
  shape.numObservations = n;
  Results results;
  results.trainingFits = train.values.data();
  FitDraws fitDraws(order);
  fitDraws.takeChannels(results, shape, 1.0);
  std::vector<double> current(2);
  Observed observer;
  observer.values = &current;
  observer.stopAt = 2;
  const DrawHook hook =
    fitDraws.prepareRun(DrawHook{&observe, &observer, 0u});
  std::vector<int> statuses;
  for (std::size_t s = 0; s < 3; ++s) {
    const Draw draw(0, s);
    statuses.push_back(hook.fn(hook.context, &draw.info));
  }
  check(statuses == std::vector<int>({0, 0, 1}),
        "the observer's status goes to the engine");
  // four draws are written one at a time
  check(train.values[1] == valueAt(0, 1, 0) && train.values[2] == untouched,
        "a draw the observer stops at is not written");
}

void testNoObserver() {
  FitDraws fitDraws(DrawOrder{1, 1, true});
  const DrawHook hook = fitDraws.prepareRun(DrawHook());
  check(hook.channels == 0u, "a fit storing nothing asks for no channel");
  const Draw draw(0, 0);
  check(hook.fn(hook.context, &draw.info) == 0, "no observer is no stop");
}

void testBlockLength() {
  const auto blockLength = [](std::size_t numSamples) {
    return DrawOrder{numSamples, 3, true}.blockLength(3);
  };
  check(blockLength(1) == 1 && blockLength(8) == 1 && blockLength(9) == 2 &&
          blockLength(120) == 15 && blockLength(100000) == 16,
        "a chain keeps an eighth of its draws, from one to sixteen");
  check(DrawOrder{40, 1, true}.blockLength(4) == 2,
        "writers share a chain's eighth");
}

/// A run whose store cannot be allocated throws, the next of the same shape
/// again, and neither takes the draws of the store there was.
void testKeptDrawsTooLarge() {
  SamplerShape shape{};
  shape.numChains = 1;
  shape.savedTreeCapacity = 2;
  bartcore_bridge::KeptDraws kept;
  DrawHook hook = kept.prepareRun(shape, 1, DrawHook());
  const Draw draw(0, 0);
  hook.fn(hook.context, &draw.info);

  SamplerShape tooLarge = shape;
  tooLarge.savedTreeCapacity = std::numeric_limits<std::size_t>::max() / 32;
  for (int run = 0; run < 2; ++run) {
    bool threw = false;
    try {
      kept.prepareRun(tooLarge, 0, DrawHook());
    } catch (const std::exception&) {
      threw = true;
    }
    check(threw, "a store too large to allocate fails at every run");
  }
  kept.fit(shape);
  check(*kept.draw(1) == draw.info.sigma,
        "a store that could not be allocated leaves the draws there were");
}

}  // namespace

void runFitDrawsTests() {
  for (std::size_t numChains : {1, 2, 5})
    for (std::size_t numSamples : {1, 7, 8, 9, 40, 128, 131})
      for (bool mergesChains : {true, false})
        for (bool chainsTakeTurns : {true, false})
          testOrder(DrawOrder{numSamples, numChains, mergesChains},
                    chainsTakeTurns);
  testThreads(true);
  testThreads(false);
  testStop();
  testNoObserver();
  testBlockLength();
  testKeptDrawsTooLarge();
}
