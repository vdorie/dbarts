#ifndef BARTCORE_SWEEP_CHECK_HPP
#define BARTCORE_SWEEP_CHECK_HPP

// What a chain's end-of-sweep check reports: the quantity it found not finite,
// or the linear leaves it found set by rounding, the exception that stops the
// run, and the test knob that places a report at a chosen chain and sweep.
// Standard library only, so the bridge's exception conversion can name the
// type without compiling the engine.

#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace bartcore {

/// What a sweep's check reports, the first it finds: linear leaves drawn
/// where k is too small for double precision to hold their values
/// (LinearGaussianLeaf::isSetByRounding), then the values it reads, in the
/// order it reads them, the first not finite.
enum class NonFiniteQuantity : int {
  none = 0,
  fittedValues = 1,
  sigma = 2,
  fittedVariances = 3,
  leafValues = 4,
  linearLeaves = 5
};

/// The quantity's name, as the error's \c quantity field carries it.
inline const char* nonFiniteQuantityName(NonFiniteQuantity quantity) {
  switch (quantity) {
  case NonFiniteQuantity::none:
    return "none";
  case NonFiniteQuantity::fittedValues:
    return "fitted values";
  case NonFiniteQuantity::sigma:
    return "sigma";
  case NonFiniteQuantity::fittedVariances:
    return "fitted variances";
  case NonFiniteQuantity::leafValues:
    return "leaf values";
  case NonFiniteQuantity::linearLeaves:
    return "linear leaves";
  }
  return "none";
}

/// A chain's sweep that left a value not finite, or drew a linear leaf set by
/// rounding: thrown at the end of the sweep, before k is drawn and before
/// anything is stored or shown to an observer. The fields say where; what() is
/// the sentence a user reads, formed here so the engine needs nothing of a
/// host to raise it.
class NonFiniteSweep : public std::runtime_error {
public:
  /// \p chainIndex counts from 0 and \p sweep from 1; \p grow marks a
  /// grow-from-root sweep, which has its own count. \p k holds every forest's
  /// k in forest order and \p kIsDrawn whether any forest draws it. Throws
  /// std::invalid_argument where \p quantity is none, which names no failure.
  NonFiniteSweep(std::size_t chainIndex, std::size_t sweep, bool grow,
                 NonFiniteQuantity quantity, std::size_t forest,
                 const std::vector<double>& k, bool kIsDrawn)
    : std::runtime_error(describe(chainIndex, sweep, grow, quantity, k,
                                  kIsDrawn)),
      chainIndex(chainIndex), sweep(sweep), grow(grow), quantity(quantity),
      forest(forest) {}

  const std::size_t chainIndex;
  const std::size_t sweep;
  const bool grow;
  const NonFiniteQuantity quantity;
  const std::size_t forest;

private:
  static void appendNumber(std::string& out, double value) {
    char buffer[32];
    if (std::isnan(value))
      std::snprintf(buffer, sizeof(buffer), "NaN");
    else if (std::isinf(value))
      std::snprintf(buffer, sizeof(buffer), value > 0.0 ? "Inf" : "-Inf");
    else
      std::snprintf(buffer, sizeof(buffer), "%.2g", value);
    out += buffer;
  }

  static std::string describe(std::size_t chainIndex, std::size_t sweep,
                              bool grow, NonFiniteQuantity quantity,
                              const std::vector<double>& k, bool kIsDrawn) {
    char head[96];
    std::snprintf(head, sizeof(head), "the fit stopped at chain %lu, %ssweep %lu: ",
                  static_cast<unsigned long>(chainIndex + 1),
                  grow ? "grow " : "", static_cast<unsigned long>(sweep));
    std::string out(head);
    switch (quantity) {
    case NonFiniteQuantity::none:
      throw std::invalid_argument("a NonFiniteSweep names the quantity found");
    case NonFiniteQuantity::fittedValues:
      out += "the fitted values are no longer finite";
      break;
    case NonFiniteQuantity::sigma:
      out += "sigma is no longer finite";
      break;
    case NonFiniteQuantity::fittedVariances:
      out += "the fitted variances are no longer finite";
      break;
    case NonFiniteQuantity::leafValues:
      out += "k cannot be drawn, because the leaf values are too large or are "
             "not numbers";
      break;
    case NonFiniteQuantity::linearLeaves:
      out += "k is too small for the linear leaves to be computed accurately";
      break;
    }
    out += " (k = ";
    for (std::size_t f = 0; f < k.size(); ++f) {
      if (f > 0) out += f + 1 == k.size() ? " and " : ", ";
      appendNumber(out, k[f]);
    }
    out += kIsDrawn ? ")" : ", fixed)";
    out += ". A very large response or offset can cause this.";
    out += kIsDrawn ? " So can a very small scale in k's prior."
                    : " So can a very small k.";
    // leaf values also grow with neither, where the data pull the fit far out
    if (quantity == NonFiniteQuantity::leafValues)
      out += " There can be other causes.";
    return out;
  }
};

/// Process-wide test knob, set only between runs: a one-shot report of
/// \c quantity by chain \c chainIndex at its sweep \c sweep (a grow sweep where
/// \c grow), as if the check had found it, so a test can place a failure where
/// no input would. The check pays one relaxed load of \c armed per sweep.
struct SweepCheckHooks {
  std::atomic<bool> armed{false};
  std::atomic<int> quantity{0};
  std::atomic<std::size_t> chainIndex{0};
  std::atomic<std::size_t> sweep{0};
  std::atomic<bool> grow{false};

  /// The armed quantity where it names this chain and sweep, disarming it;
  /// none elsewhere. Of several chains reaching it at once one takes it.
  NonFiniteQuantity take(std::size_t chain, std::size_t sweepNumber,
                         bool growSweep) {
    if (!armed.load(std::memory_order_relaxed)) return NonFiniteQuantity::none;
    if (chainIndex.load(std::memory_order_relaxed) != chain ||
        sweep.load(std::memory_order_relaxed) != sweepNumber ||
        grow.load(std::memory_order_relaxed) != growSweep)
      return NonFiniteQuantity::none;
    bool expected = true;
    if (!armed.compare_exchange_strong(expected, false))
      return NonFiniteQuantity::none;
    return static_cast<NonFiniteQuantity>(
      quantity.load(std::memory_order_relaxed));
  }
};
inline SweepCheckHooks& sweepCheckHooks() {
  static SweepCheckHooks hooks;
  return hooks;
}

} // namespace bartcore

#endif // BARTCORE_SWEEP_CHECK_HPP
