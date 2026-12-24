#ifndef EXTERNAL_NMATH_H
#define EXTERNAL_NMATH_H

// The six math routines the engine and the support library call, each with
// every flag spelled. pnorm is the package's own in every build (pnorm.c, R's
// with cheaper scalings and R's values). For the other five the implementation
// is fixed when the code is compiled: R's own math library in the R package,
// so every draw is what R computes, and a copy of R's routines, renamed with a
// dbarts_nmath_ prefix, when DBARTS_HOST_STANDALONE is defined. After them, two
// functions built on pnorm: a normal tail that keeps its precision on either
// side of 0, and an interval's probability from two. Nothing here includes
// Rmath.h.

#include <math.h> // signbit

#ifdef __cplusplus
extern "C" {
#endif

extern double dbarts_pnorm5(double, double, double, int, int);

#define ext_pnorm(_X_, _MU_, _SD_, _LOWER_TAIL_, _LOG_P_) \
  dbarts_pnorm5((_X_), (_MU_), (_SD_), (_LOWER_TAIL_), (_LOG_P_))

#ifdef DBARTS_HOST_STANDALONE

extern double dbarts_nmath_dnorm4(double, double, double, int);
extern double dbarts_nmath_qnorm5(double, double, double, int, int);
extern double dbarts_nmath_qt(double, double, int, int);
extern double dbarts_nmath_qchisq(double, double, int, int);
extern double dbarts_nmath_lchoose(double, double);

#  define ext_dnorm(_X_, _MU_, _SD_, _LOG_P_) dbarts_nmath_dnorm4((_X_), (_MU_), (_SD_), (_LOG_P_))
#  define ext_qnorm(_P_, _MU_, _SD_, _LOWER_TAIL_, _LOG_P_) \
     dbarts_nmath_qnorm5((_P_), (_MU_), (_SD_), (_LOWER_TAIL_), (_LOG_P_))
#  define ext_qt(_P_, _DF_, _LOWER_TAIL_, _LOG_P_) dbarts_nmath_qt((_P_), (_DF_), (_LOWER_TAIL_), (_LOG_P_))
#  define ext_qchisq(_P_, _DF_, _LOWER_TAIL_, _LOG_P_) \
     dbarts_nmath_qchisq((_P_), (_DF_), (_LOWER_TAIL_), (_LOG_P_))
#  define ext_lchoose(_N_, _K_) dbarts_nmath_lchoose((_N_), (_K_))

#else

extern double Rf_dnorm4(double, double, double, int);
extern double Rf_qnorm5(double, double, double, int, int);
extern double Rf_qt(double, double, int, int);
extern double Rf_qchisq(double, double, int, int);
extern double Rf_lchoose(double, double);

#  define ext_dnorm(_X_, _MU_, _SD_, _LOG_P_) Rf_dnorm4((_X_), (_MU_), (_SD_), (_LOG_P_))
#  define ext_qnorm(_P_, _MU_, _SD_, _LOWER_TAIL_, _LOG_P_) \
     Rf_qnorm5((_P_), (_MU_), (_SD_), (_LOWER_TAIL_), (_LOG_P_))
#  define ext_qt(_P_, _DF_, _LOWER_TAIL_, _LOG_P_) Rf_qt((_P_), (_DF_), (_LOWER_TAIL_), (_LOG_P_))
#  define ext_qchisq(_P_, _DF_, _LOWER_TAIL_, _LOG_P_) Rf_qchisq((_P_), (_DF_), (_LOWER_TAIL_), (_LOG_P_))
#  define ext_lchoose(_N_, _K_) Rf_lchoose((_N_), (_K_))

#endif

/// The tail of the standard normal that lies beyond \p x on its side of 0,
/// with the side in the sign bit: Phi(x) at \p x up to 0 and -Phi(-x) past it,
/// -0 where that underflows. Either is a probability of at most a half, kept to
/// full relative precision, as Phi(x) is not where it nears 1.
static inline double ext_signedNormalTail(double x) {
  return x <= 0.0 ? ext_pnorm(x, 0.0, 1.0, 1, 0)
                  : -ext_pnorm(-x, 0.0, 1.0, 1, 0);
}

/// The probability of (a, b] under the standard normal, a <= b, from
/// ext_signedNormalTail at a and at b: their difference where a and b lie on
/// one side of 0, and 1 less both tails where 0 lies between.
static inline double
ext_normalIntervalProbability(double lowerTail, double upperTail) {
  const double difference = upperTail - lowerTail;
  return signbit(upperTail) && !signbit(lowerTail) ? 1.0 + difference
                                                   : difference;
}

#ifdef __cplusplus
}
#endif

#endif // EXTERNAL_NMATH_H
