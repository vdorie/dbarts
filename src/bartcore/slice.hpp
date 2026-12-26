#ifndef BARTCORE_SLICE_HPP
#define BARTCORE_SLICE_HPP

// The slice-sampling step of the one-dimensional draws with no closed form.

#include <external/random.h>

namespace bartcore {

/// One slice-sampling update (Neal 2003, stepping out then shrinkage) of a
/// one-dimensional target from the current point v = 0, returning the new
/// point. logDensity is the log target up to a constant and must return a
/// finite value at 0; a non-finite value anywhere else is read as outside the
/// slice. The step limit is split at random into stepLimit - 1 widths to the
/// left and right, as reversibility requires; a fixed split does not leave the
/// target invariant. Shrinkage terminates because 0 is always in the slice.
/// This is a reversible kernel for the target, not an independent draw from
/// it: a test of it starts from a point drawn from the target.
template <typename LogDensity>
double sliceFromZero(ext_rng* rng, const LogDensity& logDensity, double width,
                     int stepLimit) {
  auto inSlice = [&](double v, double level) {
    double value = logDensity(v);
    return value == value && value >= level;
  };
  double level = logDensity(0.0) - ext_rng_simulateExponential(rng, 1.0);
  double lower = -width * ext_rng_simulateContinuousUniform(rng);
  double upper = lower + width;
  int stepsLeft = static_cast<int>(static_cast<double>(stepLimit) *
                                   ext_rng_simulateContinuousUniform(rng));
  int stepsRight = stepLimit - 1 - stepsLeft;
  while (stepsLeft > 0 && inSlice(lower, level)) {
    lower -= width;
    --stepsLeft;
  }
  while (stepsRight > 0 && inSlice(upper, level)) {
    upper += width;
    --stepsRight;
  }
  for (;;) {
    double v = lower + ext_rng_simulateContinuousUniform(rng) * (upper - lower);
    if (v == 0.0 || inSlice(v, level)) return v;
    if (v < 0.0) lower = v;
    else upper = v;
  }
}

} // namespace bartcore

#endif // BARTCORE_SLICE_HPP
