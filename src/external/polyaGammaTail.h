#ifndef EXTERNAL_POLYA_GAMMA_TAIL_H
#define EXTERNAL_POLYA_GAMMA_TAIL_H

/// \file
/// The probability that the Polya-Gamma unit draw (random.c) proposes from its
/// exponential tail, and the cheap bounds that settle most comparisons of a
/// uniform with it. Included by random.c and the C++ tests only.
///
/// Below, z = |psi| / 2, t is the truncation point and p(z) is
/// pgTailProbability(z).

#include <external/nmath.h> // ext_pnorm

#include <math.h> // exp, log, sqrt, M_PI

/// Where the draw's proposal passes from the truncated inverse Gaussian to the
/// exponential tail, and its series from one form to the other. A change to it
/// needs new values of pgTailApproximation()'s coefficients and pgTailBound,
/// below, and of pgNormalBound and pgSureAcceptance, in random.c.
static const double pgTruncationPoint = 0.64;

/// pgTailApproximation() stands in for p below this z only.
static const double pgTailApproximationEnd = 4.0;

/// A uniform further than this from pgTailApproximation(z) is on the same side
/// of p(z). The two are within 1.4015e-7 of each other on all of [0, 4], a
/// bound taken in interval arithmetic, and rounding adds less than 1e-12.
static const double pgTailMargin = 1e-6;

/// Above p(z) at every z from pgTailApproximationEnd on: p(4) = 0.012603, and
/// p falls in z, its headToTailRatio being 4 / pi times the rate times an
/// integral over (0, t) whose integrand has the factor exp(z^2 (t - x) / 2).
/// Rounding does not reach the bound: to z = 4.01 p is at least 9.6e-5 below
/// it, and from there the first of the ratio's two terms, neither negative, is
/// alone at least 78.9, where p = 0.0127 takes 77.74.
static const double pgTailBound = 0.0127;

/// The probability that the proposal comes from the exponential tail piece.
static inline double pgTailProbability(double z) {
  double t = pgTruncationPoint;
  double rate = 0.125 * M_PI * M_PI + 0.5 * z * z;
  double b = sqrt(1.0 / t) * (t * z - 1.0);
  double a = -sqrt(1.0 / t) * (t * z + 1.0);
  double logMass = log(rate) + rate * t;
  double logTailB = logMass - z + ext_pnorm(b, 0.0, 1.0, 1, 1);
  double logTailA = logMass + z + ext_pnorm(a, 0.0, 1.0, 1, 1);
  double headToTailRatio = (4.0 / M_PI) * (exp(logTailB) + exp(logTailA));
  return 1.0 / (1.0 + headToTailRatio);
}

/// p(z) to within pgTailMargin, for z in [0, pgTailApproximationEnd]: a
/// polynomial in z^2 / 8 - 1, which runs over [-1, 1] there.
static inline double pgTailApproximation(double z) {
  static const double coefficients[] = {
    0.089383451025642824,
    -0.17156478980686871,
    0.16060384545229592,
    -0.096965896397964213,
    0.041932728627999356,
    -0.013568221274101958,
    0.0032359123543702906,
    -0.00044821774410918881,
    -5.6800676937884823e-06
  };
  double x = 0.125 * z * z - 1.0;
  double result = coefficients[8];
  for (int j = 7; j >= 0; --j)
    result = result * x + coefficients[j];
  return result;
}

#endif // EXTERNAL_POLYA_GAMMA_TAIL_H
