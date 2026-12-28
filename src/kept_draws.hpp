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

/// The values of each draw whose trees a sampler keeps, one array of numValues()
/// a chain and the chains one after another, in the slot that holds the draw's
/// trees. In order: sigma, the residual degrees of freedom and the shape; the
/// thresholds; the forests' amplitudes; and, of a model with amplitudes, 1 for
/// each forest that then multiplied another basis than its model's own and 0
/// for each other. Sigma is 1 where the family fixes it; another value the model
/// does not have, or one not known, is NaN.
/// Slots move with the engine's, so a run that stops, a store that starts over
/// and one that wraps need nothing here: a slot is read only while the engine
/// counts its draw as kept (SamplerBase::savedSlotForDraw).
class KeptDraws {
public:
  static constexpr std::size_t numScalars = 3;

  std::size_t numThresholds() const { return numThresholds_; }
  std::size_t numAmplitudes() const { return numAmplitudes_; }
  /// The forests of a model with amplitudes, 0 for every other.
  std::size_t numForests() const { return numForests_; }
  std::size_t numValues() const {
    return numScalars + numThresholds_ + numAmplitudes_ + numForests_;
  }

  /// Every chain's values of the draw in \p slot.
  double* draw(std::size_t slot) {
    return values_.data() + slot * numChains_ * numValues();
  }

  /// Marks the forests whose basis is now another than the model's own, for
  /// the draws made from here on. None are marked until this is called.
  void markBases(std::vector<double> replaced) {
    replaced_ = std::move(replaced);
  }

  /// Sizes the store for a sampler of \p shape, forgetting what it held where
  /// that changes its size. One that cannot be allocated throws and leaves the
  /// store as it was.
  void fit(const bartcore::SamplerShape& shape) {
    KeptDraws sized;
    sized.capacity_ = shape.savedTreeCapacity;
    sized.numChains_ = shape.numChains;
    sized.numThresholds_ = shape.numOrdinalThresholds;
    sized.numAmplitudes_ = shape.numAmplitudes;
    sized.numForests_ = shape.numAmplitudes > 0 ? shape.numForests : 0;
    if (capacity_ == sized.capacity_ && numChains_ == sized.numChains_ &&
        numThresholds_ == sized.numThresholds_ &&
        numAmplitudes_ == sized.numAmplitudes_ &&
        numForests_ == sized.numForests_)
      return;
    sized.values_.assign(
      sized.capacity_ * sized.numChains_ * sized.numValues(),
      std::numeric_limits<double>::quiet_NaN());
    sized.replaced_ = std::move(replaced_);
    *this = std::move(sized);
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
    // asked for by name, since the caller of a run need not store them
    if (numThresholds_ > 0) channels |= bartcore::drawOrdinalThresholds;
    if (numAmplitudes_ > 0) channels |= bartcore::drawGlue;
    return bartcore::DrawHook{&KeptDraws::observe, this, channels};
  }

private:
  static int observe(void* context, const bartcore::DrawInfo* draw) {
    KeptDraws& kept = *static_cast<KeptDraws*>(context);
    if (kept.observer_.fn != nullptr) {
      const int status = kept.observer_.fn(kept.observer_.context, draw);
      if (status != 0) return status;
    }
    kept.write(*draw);
    return 0;
  }

  void write(const bartcore::DrawInfo& info) {
    double* values = draw((firstSlot_ + info.drawIndex) % capacity_) +
      info.chainIndex * numValues();
    *values++ = info.sigma;
    *values++ = info.residualDf;
    *values++ = info.shape;
    if (info.ordinalThresholds != nullptr)
      std::copy_n(info.ordinalThresholds, numThresholds_, values);
    values += numThresholds_;
    if (info.glue != nullptr) std::copy_n(info.glue, numAmplitudes_, values);
    values += numAmplitudes_;
    for (std::size_t f = 0; f < numForests_; ++f)
      values[f] = f < replaced_.size() ? replaced_[f] : 0.0;
  }

  std::size_t capacity_ = 0, numChains_ = 0, numThresholds_ = 0,
              numAmplitudes_ = 0, numForests_ = 0;
  std::vector<double> values_, replaced_;
  // the run in flight
  std::size_t firstSlot_ = 0;
  bartcore::DrawHook observer_;
};

} // namespace bartcore_bridge

#endif // KEPT_DRAWS_HPP
