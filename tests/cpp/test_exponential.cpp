// The standard exponential and the draws that take it, each against its own
// distribution function:
//
// - the exponential itself, and that it is finite and above 0 whatever number
//   the generator returns;
// - normals past a bound and between two, the latter where the interval is so
//   far out that its draw proposes from an exponential;
// - gammas of shapes below 1, at 1 and above it;
// - the slice step (sliceFromZero), whose level is an exponential below the log
//   density at the current point.
//
// The fifth draw that takes one, the Polya-Gamma unit's, is the pgunit suite's.
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <vector>

#include <Rmath.h>

#include <external/random.h>

namespace {

/// Holds what \p draw gives to be uniform on (0, 1), as a draw sent through its
/// own distribution function is, by a chi-square test over 100 cells of a
/// million draws. Seen nine times in ten: a gap of 0.005 in the distribution
/// function that is spread over the cells, or one cell's share wrong by a tenth
/// of itself.
template <typename Draw>
void checkUniform(const char* what, Draw draw) {
  const int numDraws = 1000000;
  std::vector<double> counts(100, 0.0);
  bool inside = true;
  for (int i = 0; i < numDraws; ++i) {
    const double p = draw();
    // so written that NaN is outside
    if (!(p >= 0.0 && p <= 1.0)) {
      inside = false;
      continue;
    }
    counts[std::min(static_cast<std::size_t>(100.0 * p), counts.size() - 1)] +=
      1.0;
  }
  const double p = equalCellsPValue(counts);
  printf("exponential: %s, chi-square p %.3g\n", what, p);
  check(inside, "exponential: every draw is in its range");
  check(p >= 1e-4, "exponential: the draws have their distribution");
}

/// A standard normal's chance past \p x relative to that past \p from, at most
/// x, from logs, which hold their digits where the chances do not.
double relativeUpperTail(double x, double from) {
  return std::exp(Rf_pnorm5(x, 0.0, 1.0, 0, 1) -
                  Rf_pnorm5(from, 0.0, 1.0, 0, 1));
}

/// One uniform a draw, and its log: so a number from a generator that returns
/// 0, 1 or the least double makes an exponential that is finite and above 0.
void testInversion() {
  ScriptedUniforms uniforms;
  bool inverts = true, inRange = true;
  for (double u : {0x1p-32, 1e-3, 0.5, 0.75, 1.0 - 0x1p-32}) {
    const ScriptedDraw draw =
      uniforms.draw(ext_rng_simulateExponential, 2.0, {u});
    inverts = inverts && draw.numRead == 1 &&
              std::fabs(draw.value + 2.0 * std::log(u)) <= 1e-15 * draw.value;
  }
  for (double u :
       {0.0, 1.0, -1.0, 2.0, std::numeric_limits<double>::denorm_min(),
        std::nextafter(1.0, 0.0)}) {
    const double value =
      uniforms.draw(ext_rng_simulateExponential, 1.0, {u}).value;
    inRange = inRange && value > 0.0 && value < 746.0;
  }
  check(inverts, "exponential: the scale times a uniform's negative log");
  check(inRange, "exponential: finite and above 0 at a uniform of 0 or 1");
  printf("ok: the exponential from its uniform\n");
}

void testDistributions() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 43);
  char what[64];

  checkUniform("exponential, scale 2.5", [&] {
    return -std::expm1(-ext_rng_simulateExponential(rng, 2.5) / 2.5);
  });

  for (double bound : {0.0, 0.5, 2.0, 6.0}) {
    std::snprintf(what, sizeof what, "normal past %g", bound);
    checkUniform(what, [&] {
      return relativeUpperTail(
        ext_rng_simulateLowerTruncatedStandardNormal(rng, bound), bound);
    });
  }
  // a bound 1.5 sd below the mean
  checkUniform("normal below a bound, mean 1 and sd 2", [&] {
    const double x = ext_rng_simulateUpperTruncatedNormal(rng, 1.0, 2.0, -2.0);
    return relativeUpperTail((1.0 - x) / 2.0, 1.5);
  });
  // the interval's own chance is not a double's, on either side of the mean;
  // wide enough that the proposal is the exponential's
  const double low = 38.5, high = 38.55;
  const double inside = 1.0 - relativeUpperTail(high, low);
  checkUniform("normal between two far bounds", [&] {
    const double x =
      ext_rng_simulateTruncatedNormalScale1(rng, 0.0, low, high);
    return (1.0 - relativeUpperTail(x, low)) / inside;
  });
  checkUniform("normal between two far bounds, below", [&] {
    const double x =
      ext_rng_simulateTruncatedNormalScale1(rng, 0.0, -high, -low);
    return (1.0 - relativeUpperTail(-x, low)) / inside;
  });

  for (double shape : {0.02, 0.3, 0.75, 1.0, 1.5, 3.0}) {
    std::snprintf(what, sizeof what, "gamma, shape %g", shape);
    checkUniform(what, [&] {
      return Rf_pgamma(ext_rng_simulateGamma(rng, shape, 2.0), shape, 2.0, 1,
                       0);
    });
  }

  // The density 1 / max(1, |v|) from the point 0. An exponential E puts the
  // slice at |v| <= exp(E), on which the step is uniform where its interval
  // holds the slice, as one this wide does but for about 1 time in 10^8. So |v|
  // has the density E(exp(-E); exp(E) > |v|): 1 / 2 up to 1 and 1 / (2 v^2) past
  // it.
  checkUniform("the slice step", [&] {
    const double v = std::fabs(sliceFromZero(
      rng, [](double at) { return -std::log(std::max(1.0, std::fabs(at))); },
      1e10, 1));
    return v <= 1.0 ? 0.5 * v : 1.0 - 0.5 / v;
  });

  ext_rng_destroy(rng);
  printf("ok: the exponential and the draws that take it\n");
}

}  // namespace

void runExponentialTests() {
  testInversion();
  testDistributions();
}
