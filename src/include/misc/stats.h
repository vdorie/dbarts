#ifndef MISC_STATS_H
#define MISC_STATS_H

#include <misc/stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/// The sum of (x - x_hat)^2 over the elements, 0 for none.
double misc_computeSumOfSquaredResiduals(const double* restrict x, misc_size_t length, const double* restrict x_hat);
/// The sum of w (x - x_hat)^2 over the elements, 0 for none.
double misc_computeWeightedSumOfSquaredResiduals(const double* restrict x, misc_size_t length, const double* restrict w, const double* restrict x_hat);

/// log |Gamma(x)|, bit for bit the C library's lgamma(x), and safe to call
/// from concurrent threads, which lgamma is not: it writes the process-wide
/// signgam. Every log-gamma the engine takes goes through here.
double misc_logGamma(double x);

#ifdef __cplusplus
}
#endif

#endif // MISC_STATS_H

