/*
 *  R : A Computer Language for Statistical Data Analysis
 *  Copyright (C) 1995, 1996  Robert Gentleman and Ross Ihaka
 *  Copyright (C) 1997--2019  The R Core Team
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, a copy is available at
 *  https://www.R-project.org/Licenses/
 */

/*
 * drawFromDiscreteDistribution and below are original to this project
 * and inherit its copyright, also GPL-2.
 */

#include <external/random.h>
#include <external/nmath.h> // ext_pnorm, ext_qnorm, without the rest of Rmath

#include <float.h> // DBL_MIN
#include <math.h> // exp, log, expm1, fabs, nan
#include <stdbool.h>

#if (defined(__clang__) && (__clang_major__ > 3 || (__clang_major__ == 3 &&    \
                                                    __clang_minor__ >= 7))) || \
  (defined(__GNUC__) &&                                                        \
   (__GNUC__ > 4 || (__GNUC__ == 4 && __GNUC_MINOR__ >= 6)))
#  define SUPPRESS_DIAGNOSTIC 1
#endif

#include "normalStrips.h"   // the strips a truncated normal is drawn from
#include "poissonHat.h"     // the Poisson draw's proposal
#include "polyaGammaTail.h" // the Polya-Gamma draw's tail probability
#include "rng_internal.h" // struct ext_rng layout

/// A standard exponential by inversion, from one uniform. It is finite and
/// above 0 only because ext_rng_simulateContinuousUniform keeps every number
/// inside (0, 1), a user's generator's too. A caller that needs the value twice
/// keeps it: a second call is another draw.
static double simulateStandardExponential(ext_rng* generator) {
  return -log(ext_rng_simulateContinuousUniform(generator));
}

double ext_rng_simulateExponential(ext_rng* generator, double scale) {
  if (!isfinite(scale) || scale <= 0.0) {
    return (scale == 0.0) ? 0.0 : NAN;
  }

  return simulateStandardExponential(generator) * scale;
}

#if defined(__GNUC__) || defined(__clang__)
#  define GAMMA_NOINLINE __attribute__((noinline))
#else
#  define GAMMA_NOINLINE
#endif

/* GD algorithm constants the shape alone fixes.
 * Coefficients q[k] - for q0 = sum(q[k]*a^(-k))
 */
static const double sqrt32 = 5.656854;
static const double q1 = 0.04166669;
static const double q2 = 0.02083148;
static const double q3 = 0.00801191;
static const double q4 = 0.00144121;
static const double q5 = -7.388e-5;
static const double q6 = 2.4511e-4;
static const double q7 = 2.424e-4;

/// GD step 1's constants for \p shape, at least 1: s2 = shape - 0.5,
/// s = sqrt(s2) and d = sqrt(32) - 12 s, into slots 3, 2 and 4 of \p memo,
/// laid out as ext_rng's gammaState. Out of line, so that the sampler and
/// ext_rng_rederiveGammaMemo run the same instructions and agree to the bit.
static GAMMA_NOINLINE void computeGammaStepOneConstants(double* memo,
                                                        double shape)
{
  memo[3] = shape - 0.5;
  memo[2] = sqrt(memo[3]);
  memo[4] = sqrt32 - memo[2] * 12.0;
}

/// GD step 4's constants for \p shape, at least 1, from step 1's \p s and
/// \p s2 for the same shape: q0, b, si and c, into slots 5 to 8 of \p memo.
/// Out of line for the reason computeGammaStepOneConstants is.
static GAMMA_NOINLINE void computeGammaStepFourConstants(double* memo,
                                                         double shape,
                                                         double s, double s2)
{
  double r = 1.0 / shape;
  memo[5] =
    ((((((q7 * r + q6) * r + q5) * r + q4) * r + q3) * r + q2) * r + q1) * r;

  /* Approximation depending on size of parameter a */
  /* The constants in the expressions for b, si and c */
  /* were established by numerical experiments */

  if (shape <= 3.686) {
    memo[6] = 0.463 + s + 0.178 * s2;
    memo[7] = 1.235;
    memo[8] = 0.195 / s - 0.079 + 0.16 * s;
  } else if (shape <= 13.022) {
    memo[6] = 1.654 + 0.0076 * s2;
    memo[7] = 1.68 / s + 0.275;
    memo[8] = 0.062 / s + 0.024;
  } else {
    memo[6] = 1.77;
    memo[7] = 0.75;
    memo[8] = 0.1515 / s;
  }
}

void ext_rng_rederiveGammaMemo(double* memo)
{
  // a key that is not finite or is below 1 is never matched, since no shape
  // that reaches the GD steps is either, so its constants are never read
  if (memo[0] >= 1.0 && memo[0] <= DBL_MAX)
    computeGammaStepOneConstants(memo, memo[0]);
  if (memo[1] >= 1.0 && memo[1] <= DBL_MAX) {
    double stepOne[9];
    computeGammaStepOneConstants(stepOne, memo[1]);
    computeGammaStepFourConstants(memo, memo[1], stepOne[2], stepOne[3]);
  }
}

double ext_rng_simulateGamma(ext_rng* generator, double shape, double scale) {
  static const double exp_m1 = 0.36787944117144232159; /* exp(-1) = 1/e */

  /* Coefficients a[k] - for q = q0+(t*t/2)*sum(a[k]*v^k)
   * Coefficients e[k] - for exp(q)-1 = sum(e[k]*q^k)
   */
  static const double a1 = 0.3333333;
  static const double a2 = -0.250003;
  static const double a3 = 0.2000062;
  static const double a4 = -0.1662921;
  static const double a5 = 0.1423657;
  static const double a6 = -0.1367177;
  static const double a7 = 0.1233795;

// Cached GD-algorithm constants, recomputed only when the shape changes.
#define oldShape (generator->gammaState[0])  // shape at last step-1 recompute
#define oldShape2 (generator->gammaState[1]) // shape at last step-4 recompute
#define s (generator->gammaState[2])         // step 1: s = sqrt(s2)
#define s2 (generator->gammaState[3])         // step 1: s2 = shape - 0.5
#define d (generator->gammaState[4])         // step 1: d = sqrt(32) - 12 s
#define q0 (generator->gammaState[5])        // step 4: series sum q0(1/shape)
#define b (generator->gammaState[6])         // step 4: squeeze constant b
#define si (generator->gammaState[7])        // step 4: squeeze constant si
#define c (generator->gammaState[8])         // step 4: squeeze constant c

  double e, p, q, t, u, v, w, x, ret_val;

  if (!isfinite(shape) || !isfinite(scale) || shape < 0.0 || scale <= 0.0)
    return (scale == 0.0) ? 0.0 : NAN;

  if (shape < 1.0) { /* GS algorithm for parameters a < 1 */
    if (shape == 0.0)
      return 0.0;
    e = 1.0 + exp_m1 * shape;
    do {
      p = e * ext_rng_simulateContinuousUniform(generator);
      if (p >= 1.0) {
        x = -log((e - p) / shape);
        if (simulateStandardExponential(generator) >= (1.0 - shape) * log(x))
          break;
      } else {
        x = exp(log(p) / shape);
        if (simulateStandardExponential(generator) >= x)
          break;
      }
    } while (true);

    return scale * x;
  }

  /* --- a >= 1 : GD algorithm --- */

  /* Step 1: Recalculations of s2, s, d if a has changed */
#ifdef SUPPRESS_DIAGNOSTIC
#  ifdef __clang__
#    pragma clang diagnostic push
#    pragma clang diagnostic ignored "-Wfloat-equal"
#  else
#    pragma GCC diagnostic push
#    pragma GCC diagnostic ignored "-Wfloat-equal"
#  endif
#endif
  if (shape != oldShape) {
#ifdef SUPPRESS_DIAGNOSTIC
#  ifdef __clang__
#    pragma clang diagnostic pop
#  else
#    pragma GCC diagnostic pop
#  endif
#endif
    oldShape = shape;
    computeGammaStepOneConstants(generator->gammaState, shape);
  }
  /* Step 2: t = standard normal deviate,
             x = (s,1/2) -normal deviate. */

  /* immediate acceptance (i) */
  t = ext_rng_simulateStandardNormal(generator);
  x = s + 0.5 * t;
  ret_val = x * x;
  if (t >= 0.0)
    return scale * ret_val;

  /* Step 3: u = 0,1 - uniform sample. squeeze acceptance (s) */
  u = ext_rng_simulateContinuousUniform(generator);
  if (d * u <= t * t * t)
    return scale * ret_val;

  /* Step 4: recalculations of q0, b, si, c if necessary */
#ifdef SUPPRESS_DIAGNOSTIC
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wfloat-equal"
#endif
  if (shape != oldShape2) {
#ifdef SUPPRESS_DIAGNOSTIC
#  pragma GCC diagnostic pop
#endif
    oldShape2 = shape;
    computeGammaStepFourConstants(generator->gammaState, shape, s, s2);
  }

  /* Step 5: no quotient test if x not positive */
  if (x > 0.0) {

    /* Step 6: calculation of v and quotient q */
    v = t / (s + s);
    if (fabs(v) <= 0.25)
      q =
        q0 +
        0.5 * t * t *
          ((((((a7 * v + a6) * v + a5) * v + a4) * v + a3) * v + a2) * v + a1) *
          v;
    else
      q = q0 - s * t + 0.25 * t * t + (s2 + s2) * log(1.0 + v);

    /* Step 7: quotient acceptance (q) */
    if (log(1.0 - u) <= q)
      return scale * ret_val;
  }

  do {
    /* Step 8: e = standard exponential deviate
     *	u =  0,1 -uniform deviate
     *	t = (b,si)-double exponential (laplace) sample */
    e = simulateStandardExponential(generator);
    u = ext_rng_simulateContinuousUniform(generator);
    u = u + u - 1.0;
    if (u < 0.0)
      t = b - si * e;
    else
      t = b + si * e;
    /* Step	 9:  rejection if t < tau(1) = -0.71874483771719 */
    if (t >= -0.71874483771719) {
      /* Step 10:	 calculation of v and quotient q */
      v = t / (s + s);
      if (fabs(v) <= 0.25)
        q = q0 +
            0.5 * t * t *
              ((((((a7 * v + a6) * v + a5) * v + a4) * v + a3) * v + a2) * v +
               a1) *
              v;
      else
        q = q0 - s * t + 0.25 * t * t + (s2 + s2) * log(1.0 + v);
      /* Step 11:	 hat acceptance (h) */
      /* (if q not positive go to step 8) */
      if (q > 0.0) {
        w = expm1(q);
        /*  ^^^^^ original code had approximation with rel.err < 2e-7 */
        /* if t is rejected sample again at step 8 */
        if (c * fabs(u) <= w * exp(e - 0.5 * t * t))
          break;
      }
    }
  } while (true);
  x = s + 0.5 * t;
  return scale * x * x;
}

#undef oldShape
#undef oldShape2
#undef s
#undef s2
#undef d
#undef q0
#undef b
#undef si
#undef c

double ext_rng_simulatePoisson(ext_rng* generator, double mean) {
  if (!(mean >= 0.0) || isinf(mean)) return NAN;
  if (mean < 10.0) {
    // by inversion; the counts' probabilities as rounded may add up to less than
    // a uniform next to 1, which takes the last count that has one
    double left = ext_rng_simulateContinuousUniform(generator);
    double probability = exp(-mean);
    double k = 0.0;
    while (left > probability && probability > 0.0) {
      left -= probability;
      k += 1.0;
      probability *= mean / k;
    }
    return k;
  }
  PoissonHat hat = poissonHatAt(mean);
  for ( ; ; ) {
    double u = ext_rng_simulateContinuousUniform(generator) - 0.5;
    double v = ext_rng_simulateContinuousUniform(generator);
    double us = 0.5 - fabs(u);
    double k = poissonHatCount(&hat, mean, u, us);
    if (us >= poissonSureFrom && v <= hat.sureHeight) return k;
    if (k < 0.0 || (us < poissonRefusedBelow && v > us)) continue;
    if (log(v * hat.height / (hat.a / (us * us) + hat.b)) <=
        poissonLogProbability(k, mean))
      return k;
  }
}

size_t ext_rng_drawFromDiscreteDistribution(
  ext_rng* generator,
  const double* probabilities,
  size_t length
) {
  if (length == 0)
    return EXT_DISCRETE_DRAW_FAILURE;

  double u = ext_rng_simulateContinuousUniform(generator);

  size_t result = 0;
  double sum = probabilities[0];

  while (sum < u && result < length - 1) {
    sum += probabilities[++result];
  }

  if (result == length - 1 && sum < u)
    return EXT_DISCRETE_DRAW_FAILURE;
  return result;
}

int64_t ext_rng_simulateIntegerUniformInRange(
  ext_rng* generator,
  int64_t min_inclusive,
  int64_t max_exclusive
) {
  double range = fabs((double)(max_exclusive - min_inclusive));
  int64_t actualMin =
    (min_inclusive < max_exclusive ? min_inclusive : max_exclusive);

  double u = ext_rng_simulateContinuousUniform(generator);

  return actualMin + (int64_t)(u * range);
}

uint64_t ext_rng_simulateUnsignedIntegerUniformInRange(
  ext_rng* generator,
  uint64_t min_inclusive,
  uint64_t max_exclusive
) {
  uint64_t actualMin, actualMax;
  if (min_inclusive < max_exclusive) {
    actualMin = min_inclusive;
    actualMax = max_exclusive;
  } else {
    actualMin = max_exclusive;
    actualMax = min_inclusive;
  }

  double range = (double)(actualMax - actualMin);

  double u = ext_rng_simulateContinuousUniform(generator);

  return actualMin + (uint64_t)(u * range);
}

void ext_rng_drawPermutation(ext_rng* generator, size_t* x, size_t length) {
  for (size_t i = 0; i < length; ++i)
    x[i] = i;
  for (size_t i = 0; i + 1 < length; ++i) {
    size_t swapPos = (size_t)
      ext_rng_simulateUnsignedIntegerUniformInRange(generator, i, length);
    size_t temp = x[i];
    x[i] = x[swapPos];
    x[swapPos] = temp;
  }
}

#define MAX_ITER 1000
// Each draw below makes at most MAX_ITER + 1 proposals and is nan when none is
// accepted. Every acceptance probability is above 1/3, so that is the sign of a
// uniform generator that has failed, not of a draw.

/// X ~ N(0, 1) | X >= \p lowerBound, at least 0, by Robert (1995): an
/// exponential past the bound, accepted with probability above 3/4. Nan at a
/// bound of nan.
static double simulateNormalByExponential(ext_rng* generator,
                                          double lowerBound) {
  double a = 0.5 * (lowerBound + sqrt(lowerBound * lowerBound + 4.0));
  double x, u, r;
  int iter = 0;

  do {
    x = ext_rng_simulateExponential(generator, 1.0 / a) + lowerBound;
    u = ext_rng_simulateContinuousUniform(generator);
    double diff = x - a;
    r = exp(-0.5 * diff * diff);
  } while (u > r && iter++ < MAX_ITER);
  return u > r ? nan("") : x;
}

/// X ~ N(0, 1) | X >= \p lowerBound, in [normalStripsStart, normalStripsEnd),
/// by Chopin (2011), "Fast simulation of truncated Gaussian distributions",
/// Statistics and Computing 21(2): rejection from a uniform point of the strips
/// from the bound's own up, or of the tail past them, which has a strip's area.
static double simulateNormalByStrips(ext_rng* generator, double lowerBound) {
  const size_t cell =
    (size_t) ((lowerBound - normalStripsStart) * normalStripCellsPerUnit);
  // the bound is in this strip or the next
  const uint32_t first = normalStripOfCell[cell];
  const uint32_t numChoices = numNormalStrips + 1 - first;

  for (int iter = 0; iter <= MAX_ITER; ++iter) {
    // 64 random bits as a fraction of 1, times numChoices: the whole part is
    // the strip and the rest, 55 bits of it random, the point's height over the
    // strip's
    const uint64_t bits = ext_rng_nextTwoWords(generator);
    const uint64_t lower = (bits & 0xffffffff) * numChoices;
    const uint64_t product = (bits >> 32) * numChoices + (lower >> 32);
    const uint32_t i = first + (uint32_t) (product >> 32);
    if (i == numNormalStrips)
      return simulateNormalByExponential(generator, normalStripsEnd);

    const NormalStrip* strip = normalStrips + i;
    const uint64_t rest = product << 32 | (lower & 0xffffffff);
    const double height = (double) (int64_t) (rest >> 11) * 0x1p-53;
    // a point under the density all along its strip needs no second uniform:
    // given that, its height over the ratio is uniform on (0, 1)
    const bool isUnder = height < strip->ratio;
    if (isUnder && i > first + 1)
      return strip->left + height * strip->spread;

    const double x = strip->left + ext_rng_nextFineUniform(generator) *
                                     (strip->spread * strip->ratio);
    if (x < lowerBound)
      continue;
    // the strip is as high as the density at its edge nearer 0
    const double nearer =
      i < numNormalStripsBelow0 ? strip[1].left : strip->left;
    if (isUnder || height < exp(-0.5 * (x - nearer) * (x + nearer)))
      return x;
  }
  return nan("");
}

double ext_rng_simulateLowerTruncatedStandardNormal(
  ext_rng* generator,
  double lowerBound
) {
  if (lowerBound < normalStripsStart) {
    // 49 normals in 50 are past the bound
    double x;
    int iter = 0;
    do {
      x = ext_rng_simulateStandardNormal(generator);
    } while (x < lowerBound && iter++ < MAX_ITER);
    return x < lowerBound ? nan("") : x;
  }
  return lowerBound < normalStripsEnd
    ? simulateNormalByStrips(generator, lowerBound)
    : simulateNormalByExponential(generator, lowerBound);
}

// X ~ mu + N(0, 1) | X >= lb - mean
// X ~ N(mu, 1) | X >= lb
double ext_rng_simulateLowerTruncatedNormalScale1(
  ext_rng* generator,
  double mean,
  double bound
) {
  return mean +
         ext_rng_simulateLowerTruncatedStandardNormal(generator, bound - mean);
}

double ext_rng_simulateLowerTruncatedNormal(
  ext_rng* generator,
  double mean,
  double sd,
  double bound
) {
  return mean + sd * ext_rng_simulateLowerTruncatedStandardNormal(
                       generator,
                       (bound - mean) / sd
                     );
}

double ext_rng_simulateUpperTruncatedNormalScale1(
  ext_rng* generator,
  double mean,
  double bound
) {
  return mean -
         ext_rng_simulateLowerTruncatedStandardNormal(generator, mean - bound);
}
double ext_rng_simulateUpperTruncatedNormal(
  ext_rng* generator,
  double mean,
  double sd,
  double bound
) {
  return mean - sd * ext_rng_simulateLowerTruncatedStandardNormal(
                       generator,
                       (mean - bound) / sd
                     );
}

double ext_rng_simulateTruncatedNormalScale1(
  ext_rng* generator,
  double mean,
  double lower,
  double upper
) {
  return ext_rng_simulateTruncatedNormalGivenTails(
    generator,
    mean,
    lower,
    upper,
    ext_signedNormalTail(lower - mean),
    ext_signedNormalTail(upper - mean)
  );
}

// X ~ N(mean, 1) | lower < X <= upper. In the bulk the inverse-CDF transform
// X = mean + qnorm(Phi(lower - mean) + U (Phi(upper - mean) - Phi(lower - mean)))
// draws exactly; an interval above the mean is drawn reflected below it,
// X = mean - qnorm(Phi(mean - upper) + U (Phi(mean - lower) - Phi(mean - upper))),
// since lower-tail CDFs near 1 cancel (7.5 sd above the mean they collapse the
// draw onto a few hundred values, biased) and near 0 keep full relative
// precision. Deep in a tail the probabilities turn subnormal (lose precision,
// about 37.5 sd out) or the gap underflows to zero, so fall back to Robert
// (1995) two-sided rejection, reflecting the interval into the
// right tail first: a uniform proposal on a narrow interval, accepted with
// exp(-(x^2 - lo^2) / 2) (at least 1/e when (hi^2 - lo^2) / 2 <= 1), and an
// exponential one otherwise, rejecting proposals past the upper bound. A
// narrow far-tail interval under the exponential proposal alone accepted about
// once in a thousand tries. Returns nan when MAX_ITER proposals are all
// rejected.
double ext_rng_simulateTruncatedNormalGivenTails(
  ext_rng* generator,
  double mean,
  double lower,
  double upper,
  double lowerTail,
  double upperTail
) {
  bool above = signbit(lowerTail); // the interval lies above the mean
  double pLower = above ? -upperTail : lowerTail;
  double gap = ext_normalIntervalProbability(lowerTail, upperTail);
  if (gap > 0.0 && pLower + gap >= DBL_MIN) {
    double u = ext_rng_simulateContinuousUniform(generator);
    double z = ext_qnorm(pLower + u * gap, 0.0, 1.0, 1, 0);
    double x = above ? mean - z : mean + z;
    return x < lower ? lower : (x > upper ? upper : x);
  }
  double a = lower - mean, b = upper - mean;
  bool reflect = a < 0.0;              // interval sits in the left tail
  double lo = reflect ? -b : a;        // folded right-tail lower bound (>= 0)
  double hi = reflect ? -a : b;
  double x, u, r;
  int iter = 0;
  if (0.5 * (hi - lo) * (hi + lo) <= 1.0) {
    do {
      x = lo + (hi - lo) * ext_rng_simulateContinuousUniform(generator);
      r = exp(-0.5 * (x - lo) * (x + lo));
      u = ext_rng_simulateContinuousUniform(generator);
    } while (u > r && iter++ < MAX_ITER);
    if (u > r)
      return nan("");
  } else {
    double alpha = 0.5 * (lo + sqrt(lo * lo + 4.0));
    do {
      x = ext_rng_simulateExponential(generator, 1.0 / alpha) + lo;
      double diff = x - alpha;
      r = exp(-0.5 * diff * diff);
      u = ext_rng_simulateContinuousUniform(generator);
    } while ((x > hi || u > r) && iter++ < MAX_ITER);
    if (x > hi || u > r)
      return nan("");
  }
  return mean + (reflect ? -x : x);
}

// nth coefficient of the alternating-series density representation of J*
static double pgSeriesCoefficient(size_t n, double x) {
  double nPlusHalf = (double) n + 0.5;
  return x <= pgTruncationPoint
    ? M_PI * nPlusHalf * pow(2.0 / (M_PI * x), 1.5) *
        exp(-2.0 * nPlusHalf * nPlusHalf / x)
    : M_PI * nPlusHalf * exp(-0.5 * nPlusHalf * nPlusHalf * M_PI * M_PI * x);
}

/// A uniform up to this accepts any proposal x. The series' second term over
/// its first is 3 exp(-4 / x) up to the truncation point and 3 exp(-pi^2 x)
/// past it, so at most 0.0058, and the first less the second, which bounds the
/// density from below, is at least 0.994 of the first. Where the first
/// underflows the second is exactly 0, and any uniform accepts. The bound is
/// for this pgTruncationPoint, at which both exponentials are largest.
static const double pgSureAcceptance = 0.99;

/// Whether \p u, a uniform, is below pgTailProbability(z). That is formed only
/// for a uniform the bounds of polyaGammaTail.h leave open: about 2 in 10^6
/// below z = 4, and past it the 1.3 percent up to pgTailBound.
static bool isTailProposal(double u, double z) {
  if (z < pgTailApproximationEnd) {
    double approximation = pgTailApproximation(z);
    if (fabs(u - approximation) > pgTailMargin)
      return u < approximation;
  } else if (u > pgTailBound) {
    return false;
  }
  return u < pgTailProbability(z);
}

/// 1 / sqrt(pgTruncationPoint): 1 / n^2 is in (0, pgTruncationPoint] just when
/// n is at least this.
static const double pgNormalBound = 1.25;

/// The rate of the exponential from which a normal past pgNormalBound is
/// proposed. Any positive value gives the same distribution, so long as the
/// proposal and its test use the one value; this is Robert's (1995), which
/// accepts most often: (b + sqrt(b^2 + 4)) / 2 at the bound b.
static const double pgNormalRate = 1.8042472;

/// Whether \p u, a uniform, is at most exp(-v), for \p v at least 0. As
/// 1 - v <= exp(-v) <= 1 - v + v^2 / 2, most comparisons need no exp. The
/// margin is outward on both sides, and above what rounding moves a bound by.
static bool isAtMostExpOfMinus(double u, double v) {
  static const double margin = 1e-12;
  double lower = 1.0 - v;
  if (u <= lower - margin)
    return true;
  if (u > lower + 0.5 * v * v + margin)
    return false;
  return u <= exp(-v);
}

/// An inverse-Gaussian(1 / z, 1) draw truncated to (0, pgTruncationPoint]: its
/// density there is proportional to x^(-3/2) exp(-1 / (2 x) - z^2 x / 2).
static double simulateTruncatedInverseGaussian(ext_rng* generator, double z) {
  double t = pgTruncationPoint;
  double result;
  if (z < 1.0 / t) {
    // The mean exceeds the truncation point. At z = 0 the draw is 1 / n^2 for a
    // normal n past pgNormalBound, proposed as the bound plus an exponential
    // and accepted with probability exp(-(n - rate)^2 / 2). The mean term,
    // exp(-z^2 x / 2) at the same proposal's x, multiplies that probability, so
    // one uniform decides both.
    double v;
    do {
      double n =
        pgNormalBound + simulateStandardExponential(generator) / pgNormalRate;
      double d = n - pgNormalRate;
      result = 1.0 / (n * n);
      v = 0.5 * (d * d + z * z * result);
    } while (
      !isAtMostExpOfMinus(ext_rng_simulateContinuousUniform(generator), v));
  } else {
    // standard Michael-Schucany-Haas draws until one lands in (0, t]; a normal
    // of +Inf, which a user's generator may give, makes NaN and is drawn again
    double mean = 1.0 / z;
    do {
      double y = ext_rng_simulateStandardNormal(generator);
      y *= y;
      double meanY = mean * y;
      result = mean + 0.5 * mean * meanY -
               0.5 * mean * sqrt(4.0 * meanY + meanY * meanY);
      if (ext_rng_simulateContinuousUniform(generator) >
          mean / (mean + result))
        result = mean * mean / result;
    } while (!(result > 0.0 && result <= t));
  }
  return result;
}

double ext_rng_simulatePolyaGamma(ext_rng* generator, double psi) {
  // a non-finite psi makes every proposal NaN or 0, which is drawn again, so
  // the proposal's loop would never end
  if (!isfinite(psi)) return NAN;
  // from |psi| = 2^512, about 1.34e154, the proposal's reflection underflows,
  // so the draws go wrong, and from about 4e205 the series' second term is NaN,
  // on which the squeeze never ends; past 1e154 PG(1, psi)'s relative sd,
  // sqrt(2 / |psi|), is below 1e-76, so its mean, 0.5 / |psi|, is the draw in
  // double precision
  if (fabs(psi) > 1e154) return 0.5 / fabs(psi);
  double z = 0.5 * fabs(psi);
  double rate = 0.125 * M_PI * M_PI + 0.5 * z * z;

  // a refused proposal goes back to the choice of the piece: another from the
  // same piece would leave the two pieces in the wrong proportion
  for ( ; ; ) {
    double x = isTailProposal(ext_rng_simulateContinuousUniform(generator), z)
      ? pgTruncationPoint + simulateStandardExponential(generator) / rate
      : simulateTruncatedInverseGaussian(generator, z);

    // squeeze on the partial sums: odd partial sums bound the density from
    // below (accept), even ones from above (reject and redraw). One uniform
    // decides, whether the series is formed or not
    double u = ext_rng_simulateContinuousUniform(generator);
    if (u <= pgSureAcceptance) return 0.25 * x;
    double bound = pgSeriesCoefficient(0, x);
    u *= bound;
    for (size_t n = 1; ; ++n) {
      if (n % 2 == 1) {
        bound -= pgSeriesCoefficient(n, x);
        if (u <= bound) return 0.25 * x;
      } else {
        bound += pgSeriesCoefficient(n, x);
        if (u > bound) break;
      }
    }
  }
}
