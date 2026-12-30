#ifndef FIT_DRAWS_HPP
#define FIT_DRAWS_HPP

// A run's draws written in the order an R fit stores them, as the run makes
// them. The engine's own Results hold a draw's values side by side, and an R
// fit a value's draws, so turning a finished run holds every fitted value
// twice. Here each chain turns a few draws at a time instead. Names nothing of
// R's.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "bartcore/bartcore.hpp"

namespace bartcore_bridge {

using bartcore::DrawOrder;

/// The draw observer that fills a fit's arrays. Each chain writes its own
/// blocks and its own places in the columns, so concurrent chains need no lock.
/// The arrays are borrowed for the run and hold every draw once it completes;
/// a run stopped part way leaves them part filled.
class FitDraws {
public:
  explicit FitDraws(const DrawOrder& order) : order_(order) {}
  FitDraws(const FitDraws&) = delete;
  FitDraws& operator=(const FitDraws&) = delete;

  /// Takes over every channel \p results stores but the log likelihoods, which
  /// no fit keeps, leaving it null there, so the engine hands the channel to the
  /// observer a draw at a time. Each array
  /// has a column per value of the channel's draw. Two channels are written in
  /// the units a fit reports: the variances as standard deviations and the
  /// forests' fits times \p forestFitsScale. A channel the coupling declares
  /// undefined is filled with NaN, as the engine fills it.
  void takeChannels(bartcore::Results& results,
                    const bartcore::SamplerShape& shape,
                    double forestFitsScale) {
    using bartcore::DrawInfo;
    const std::size_t n = shape.numObservations;
    const std::size_t nTest = shape.numTestObservations;
    const std::size_t p = shape.numPredictors;
    const auto asIs = [](auto value) { return value; };
    const auto standardDeviation = [](double value) {
      return std::sqrt(value);
    };
    const auto scaled = [forestFitsScale](double value) {
      return value * forestFitsScale;
    };
    const auto take = [this](auto*& values, std::size_t extent,
                             unsigned int channel, auto read, auto finish) {
      if (values != nullptr) add(values, extent, channel, read, finish);
      values = nullptr;
    };

    take(results.sigma, 1, 0, [](const DrawInfo& d) { return &d.sigma; }, asIs);
    take(results.k, 1, 0, [](const DrawInfo& d) { return &d.k; }, asIs);
    take(results.shape, 1, 0, [](const DrawInfo& d) { return &d.shape; }, asIs);
    take(results.residualDf, 1, 0,
         [](const DrawInfo& d) { return &d.residualDf; }, asIs);
    take(results.trainingFits, n * results.numReportedLocations,
         bartcore::drawTrain, [](const DrawInfo& d) { return d.train; }, asIs);
    take(results.testFits, nTest * results.numReportedLocations,
         bartcore::drawTest, [](const DrawInfo& d) { return d.test; }, asIs);
    take(results.variableCounts, p * results.numVariableCountForests,
         bartcore::drawVariableCounts,
         [](const DrawInfo& d) { return d.varcount; }, asIs);
    take(results.splitProbabilities, p, bartcore::drawSplitProbabilities,
         [](const DrawInfo& d) { return d.splitProbabilities; }, asIs);
    take(results.ordinalThresholds, results.numOrdinalThresholds,
         bartcore::drawOrdinalThresholds,
         [](const DrawInfo& d) { return d.ordinalThresholds; }, asIs);
    take(results.varianceFits, n, bartcore::drawVariance,
         [](const DrawInfo& d) { return d.varianceFits; }, standardDeviation);
    take(results.varianceTestFits, nTest, bartcore::drawVariance,
         [](const DrawInfo& d) { return d.varianceTestFits; },
         standardDeviation);
    take(results.forestFits, n * shape.numForests, bartcore::drawForestFits,
         [](const DrawInfo& d) { return d.forestFits; }, scaled);
    take(results.forestTestFits, nTest * shape.numForests,
         bartcore::drawForestTestFits,
         [](const DrawInfo& d) { return d.forestTestFits; }, scaled);
    take(results.glue, shape.numAmplitudes, bartcore::drawGlue,
         [](const DrawInfo& d) { return d.glue; }, asIs);
  }

  /// Fills \p values, \p extent columns, with what \p observer leaves for each
  /// draw in its chain's part of \p draws, extent values a chain.
  void takeObserved(double* values, std::size_t extent, const double* draws) {
    add(values, extent, 0,
        [draws, extent](const bartcore::DrawInfo& d) {
          return draws + d.chainIndex * extent;
        },
        [](double value) { return value; });
  }

  /// The engine hook that calls \p observer, where it has a function, and then
  /// writes the draw; a draw the observer stops at is not written. The hook
  /// borrows this object.
  bartcore::DrawHook prepareRun(const bartcore::DrawHook& observer) {
    observer_ = observer;
    return bartcore::DrawHook{
      &FitDraws::observe, this,
      channelsRead_ | (observer.fn != nullptr ? observer.channels : 0u)};
  }

private:
  /// One array being filled.
  struct Channel {
    virtual ~Channel() = default;
    virtual void write(const DrawOrder& order,
                       const bartcore::DrawInfo& draw) noexcept = 0;
  };

  template <typename Value, typename Read, typename Finish>
  struct TurnedChannel final : Channel {
    TurnedChannel(const DrawOrder& order, Value* values, std::size_t extent,
                  Read read, Finish finish)
      : values(values), extent(extent),
        length(order.blockLength(order.numChains)),
        blocks(new Value[order.numChains * length * extent]), read(read),
        finish(finish) {}

    void write(const DrawOrder& order,
               const bartcore::DrawInfo& draw) noexcept override {
      const std::size_t last = draw.drawIndex % length;
      Value* const block = blocks.get() + draw.chainIndex * length * extent;
      Value* const kept = block + last * extent;
      if (const Value* source = read(draw); source != nullptr)
        std::transform(source, source + extent, kept, finish);
      else
        std::fill_n(kept, extent, std::numeric_limits<Value>::quiet_NaN());
      if (last + 1 < length && draw.drawIndex + 1 < order.numSamples) return;
      bartcore::writeDraws(order, draw.chainIndex, draw.drawIndex - last,
                           last + 1, extent, block, values);
    }

    Value* values;
    std::size_t extent;
    std::size_t length;
    // a block a chain, draw after draw; each is written before it is read
    std::unique_ptr<Value[]> blocks;
    Read read;
    Finish finish;
  };

  template <typename Value, typename Read, typename Finish>
  void add(Value* values, std::size_t extent, unsigned int channel, Read read,
           Finish finish) {
    channels_.push_back(std::make_unique<TurnedChannel<Value, Read, Finish>>(
      order_, values, extent, read, finish));
    channelsRead_ |= channel;
  }

  static int observe(void* context, const bartcore::DrawInfo* draw) {
    FitDraws& fit = *static_cast<FitDraws*>(context);
    if (fit.observer_.fn != nullptr) {
      const int status = fit.observer_.fn(fit.observer_.context, draw);
      if (status != 0) return status;
    }
    for (const std::unique_ptr<Channel>& channel : fit.channels_)
      channel->write(fit.order_, *draw);
    return 0;
  }

  DrawOrder order_;
  std::vector<std::unique_ptr<Channel>> channels_;
  // the DrawChannel bits channels_ read
  unsigned int channelsRead_ = 0;
  bartcore::DrawHook observer_;
};

} // namespace bartcore_bridge

#endif // FIT_DRAWS_HPP
