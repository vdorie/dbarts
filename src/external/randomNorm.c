/// \file
/// The standard normal, by the ziggurat of Marsaglia and Tsang (2000), "The
/// ziggurat method for generating random variables", Journal of Statistical
/// Software 5(8).

#include <external/random.h>

#include <math.h> // copysign, exp, log, NAN
#include <stdint.h>
#include <stdlib.h> // llabs

#include <external/io.h>

#include "normalZiggurat.h"
#include "rng_internal.h" // struct ext_rng layout

/// A standard normal past zigguratTailStart, by Marsaglia (1964), "Generating a
/// variable from the tail of the normal distribution", Technometrics 6(1): an
/// exponential past it, at the rate zigguratTailStart, kept with probability
/// exp(-x^2 / 2).
static double simulateNormalTail(ext_rng* generator)
{
  double x, y;
  do {
    x = -log(ext_rng_nextFineUniform(generator)) / zigguratTailStart;
    y = -log(ext_rng_nextFineUniform(generator));
  } while (2.0 * y <= x * x);
  return zigguratTailStart + x;
}

/// A standard normal by rejection from a uniform point of the ziggurat, of
/// which one draw of 64 bits gives the layer, by the lowest 8, and the place in
/// it, by the highest 54 as a signed number. The two share no bit, as Doornik
/// (2005), "An improved ziggurat method to generate normal random samples",
/// requires: a place that does is not uniform given its layer.
static double simulateZiggurat(ext_rng* generator)
{
  for ( ; ; ) {
    const uint_least64_t bits = ext_rng_nextTwoWords(generator);
    const unsigned int layer = bits & 0xff;
    const int64_t place = (int64_t) bits >> 10;
    const double x = (double) place * zigguratLayers[layer].scale;

    // nearer to 0 than this the layer is under the density: 98.5 draws in 100
    if (llabs(place) < zigguratLayers[layer].numInside) return x;

    if (layer == 0) return copysign(simulateNormalTail(generator), x);

    const double bottom = zigguratHeights[layer], top = zigguratHeights[layer - 1];
    if (bottom + ext_rng_nextFineUniform(generator) * (top - bottom) <
        exp(-0.5 * x * x))
      return x;
  }
}

double ext_rng_simulateStandardNormal(ext_rng* generator)
{
  switch (generator->standardNormalAlgorithm) {
    case EXT_RNG_STANDARD_NORMAL_ZIGGURAT:
    return simulateZiggurat(generator);
    case EXT_RNG_STANDARD_NORMAL_USER_NORM:
    return (generator->normalState.state == NULL ? generator->normalState.f.stateless() :
              generator->normalState.f.stateful(generator->normalState.state));
    case EXT_RNG_STANDARD_NORMAL_INVALID:
    ext_throwError("unsupported standard normal generator type");
  }

  return NAN;
}
