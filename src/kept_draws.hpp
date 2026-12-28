#ifndef KEPT_DRAWS_HPP
#define KEPT_DRAWS_HPP

// What a sampler's kept draws hold beside their trees. The engine keeps the
// trees; a prediction from them also needs the numbers the same draws scaled,
// cut or combined them with. Names nothing of R's.

#include <algorithm>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

#include "bartcore/bartcore.hpp"

namespace bartcore_bridge {

/// The scalars, thresholds and amplitudes of each draw whose trees a sampler
/// keeps, chain by chain, in the slot that holds the draw's trees. Slots move
/// with the engine's, so a run that stops, a store that starts over and one
/// that wraps need nothing here: a slot is read only while the engine counts
/// its draw as kept (SamplerBase::savedSlotForDraw). A value not known, as of
/// a draw from a state that does not say, is NaN.
class KeptDraws {
public:
  /// The values of one draw of one chain.
  enum Scalar : std::size_t { sigma, residualDf, shape, numScalars };

  std::size_t numThresholds() const { return numThresholds_; }
  std::size_t numAmplitudes() const { return numAmplitudes_; }
  /// The forests a flag is kept for: those of a model with amplitudes.
  std::size_t numForests() const { return numForests_; }

  double* scalars(std::size_t slot, std::size_t chain) {
    return values_.data() + (slot * numChains_ + chain) * width();
  }
  double* thresholds(std::size_t slot, std::size_t chain) {
    return scalars(slot, chain) + numScalars;
  }
  double* amplitudes(std::size_t slot, std::size_t chain) {
    return thresholds(slot, chain) + numThresholds_;
  }
  /// Whether each forest multiplied another basis than its model's own.
  unsigned char* basisReplaced(std::size_t slot) {
    return replaced_.data() + slot * numForests_;
  }

  /// Marks the forests whose basis is now another than the model's own, for
  /// the draws made from here on. None are marked until this is called.
  void markBases(std::vector<unsigned char> replacedNow) {
    replacedNow_ = std::move(replacedNow);
  }

  /// Sizes the store for a sampler of \p shape, forgetting what it held where
  /// that changes its size.
  void fit(const bartcore::SamplerShape& shape) {
    const std::size_t numForests =
      shape.numAmplitudes > 0 ? shape.numForests : 0;
    if (capacity_ == shape.savedTreeCapacity &&
        numChains_ == shape.numChains &&
        numThresholds_ == shape.numOrdinalThresholds &&
        numAmplitudes_ == shape.numAmplitudes && numForests_ == numForests)
      return;
    capacity_ = shape.savedTreeCapacity;
    numChains_ = shape.numChains;
    numThresholds_ = shape.numOrdinalThresholds;
    numAmplitudes_ = shape.numAmplitudes;
    numForests_ = numForests;
    values_.assign(capacity_ * numChains_ * width(),
                   std::numeric_limits<double>::quiet_NaN());
    replaced_.assign(capacity_ * numForests_, 0);
  }

  /// The hook for a run of a sampler of \p shape whose first kept draw goes to
  /// \p firstSlot: it calls \p observer, where it has a function, and then
  /// writes the draw. It borrows this object, and is \p observer itself where
  /// the sampler keeps no trees. Chains write apart, so they need no lock.
  bartcore::DrawHook prepareRun(const bartcore::SamplerShape& shape,
                                std::size_t firstSlot,
                                const bartcore::DrawHook& observer) {
    if (shape.savedTreeCapacity == 0) return observer;
    fit(shape);
    firstSlot_ = firstSlot;
    observer_ = observer;
    unsigned int channels = observer.fn != nullptr ? observer.channels : 0u;
    if (numThresholds_ > 0) channels |= bartcore::drawOrdinalThresholds;
    if (numAmplitudes_ > 0) channels |= bartcore::drawGlue;
    return bartcore::DrawHook{&KeptDraws::observe, this, channels};
  }

private:
  std::size_t width() const {
    return numScalars + numThresholds_ + numAmplitudes_;
  }

  static int observe(void* context, const bartcore::DrawInfo* draw) {
    KeptDraws& kept = *static_cast<KeptDraws*>(context);
    if (kept.observer_.fn != nullptr) {
      const int status = kept.observer_.fn(kept.observer_.context, draw);
      if (status != 0) return status;
    }
    kept.write(*draw);
    return 0;
  }

  void write(const bartcore::DrawInfo& draw) {
    const std::size_t slot = (firstSlot_ + draw.drawIndex) % capacity_;
    double* const values = scalars(slot, draw.chainIndex);
    values[sigma] = draw.sigma;
    values[residualDf] = draw.residualDf;
    values[shape] = draw.shape;
    if (draw.ordinalThresholds != nullptr)
      std::copy_n(draw.ordinalThresholds, numThresholds_,
                  thresholds(slot, draw.chainIndex));
    if (draw.glue != nullptr)
      std::copy_n(draw.glue, numAmplitudes_,
                  amplitudes(slot, draw.chainIndex));
    // one flag for the draw of every chain, so one chain writes it
    if (draw.chainIndex == 0 && numForests_ > 0) {
      std::fill_n(basisReplaced(slot), numForests_, 0);
      std::copy_n(replacedNow_.data(),
                  std::min(numForests_, replacedNow_.size()),
                  basisReplaced(slot));
    }
  }

  std::size_t capacity_ = 0, numChains_ = 0, numThresholds_ = 0,
              numAmplitudes_ = 0, numForests_ = 0;
  std::vector<double> values_;
  std::vector<unsigned char> replaced_, replacedNow_;
  // the run in flight
  std::size_t firstSlot_ = 0;
  bartcore::DrawHook observer_;
};

} // namespace bartcore_bridge

#endif // KEPT_DRAWS_HPP
