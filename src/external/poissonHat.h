#ifndef EXTERNAL_POISSON_HAT_H
#define EXTERNAL_POISSON_HAT_H

/// \file
/// The transformed rejection of a Poisson draw of mean 10 or more. A point u of
/// (-1/2, 1/2), us = 1/2 - |u| from its nearer end, goes to the count
///
///   k = floor((2 a / us + b) u + mean + 0.43),   (poissonHatCount)
///
/// which is kept with probability
///
///   A(u) = P(k) (a / us^2 + b) / height.
///
/// Counts so kept are exact draws if A is nowhere above 1. Two shortcuts save
/// most of the logs: a uniform v up to sureHeight keeps the count where us is
/// at least poissonSureFrom, which needs A >= sureHeight there; and one above
/// us refuses it where us is below poissonRefusedBelow, which needs A <= us
/// there.
///
/// The method is Hoermann's (1993, doi 10.1016/0167-6687(93)90997-4) with the
/// constants of NumPy's random_poisson_ptrs, but for height and sureHeight. As
/// NumPy has them A goes up to 1.0056 and falls 0.0035 short of sureHeight, at
/// means of 10 to 30; here both are moved past that. The three conditions are
/// held to in the C++ tests.
///
/// Included by random.c and the C++ tests only.

#include <math.h>

typedef struct {
  double a;
  double b;
  double height;
  double sureHeight;
} PoissonHat;

static const double poissonSureFrom = 0.07;
static const double poissonRefusedBelow = 0.013;

static inline PoissonHat poissonHatAt(double mean) {
  PoissonHat hat;
  hat.b = 0.931 + 2.53 * sqrt(mean);
  hat.a = -0.059 + 0.02483 * hat.b;
  hat.height = 1.01 * (1.1239 + 1.1328 / (hat.b - 3.4));
  hat.sureHeight = 0.9137 - 3.6224 / (hat.b - 2.0);
  return hat;
}

static inline double
poissonHatCount(const PoissonHat* hat, double mean, double u, double us) {
  return floor((2.0 * hat->a / us + hat->b) * u + mean + 0.43);
}

/// The log of mean^k exp(-mean) / k! for a whole \p k from 0 up. From 10 up it
/// is Stirling's, with the terms that cancel near the mean taken together; the
/// first left out is under 1e-12.
static inline double poissonLogProbability(double k, double mean) {
  static const double logFactorials[10] = {
    0.0,
    0.0,
    0.6931471805599453,
    1.791759469228055,
    3.1780538303479458,
    4.787491742782046,
    6.579251212010101,
    8.525161361065415,
    10.60460290274525,
    12.801827480081469
  };
  static const double log2Pi = 1.8378770664093453;
  if (k < 10.0) return k * log(mean) - mean - logFactorials[(int) k];
  double distance = (k - mean) / mean;
  double inverse = 1.0 / k;
  double square = inverse * inverse;
  double correction =
    inverse *
    (1.0 / 12.0 -
     square * (1.0 / 360.0 - square * (1.0 / 1260.0 - square / 1680.0)));
  return -mean * ((1.0 + distance) * log1p(distance) - distance) -
         0.5 * (log2Pi + log(k)) - correction;
}

#endif // EXTERNAL_POISSON_HAT_H
