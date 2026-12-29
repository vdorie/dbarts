#ifndef EXTERNAL_RANDOM_H
#define EXTERNAL_RANDOM_H

// create an RNG and then seed it, or create it using a state constructed from
// somewhere else

// this is largely a thread-safe duplication of R's random number generator code

#include <misc/stddef.h>
#include <stdbool.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ext_rng ext_rng;

typedef enum {
  EXT_RNG_ALGORITHM_MERSENNE_TWISTER = 0,
  EXT_RNG_ALGORITHM_USER_UNIFORM,
  EXT_RNG_ALGORITHM_INVALID // must be last
} ext_rng_algorithm_t;

typedef enum {
  EXT_RNG_STANDARD_NORMAL_USER_NORM = 0,
  EXT_RNG_STANDARD_NORMAL_ZIGGURAT,
  EXT_RNG_STANDARD_NORMAL_INVALID // must be last
} ext_rng_standardNormal_t;

// state can be null; size is determined by algorithm; see below for a few state
// structs
ext_rng* ext_rng_create(ext_rng_algorithm_t algorithm, const void* state);
void ext_rng_destroy(ext_rng* generator);

void ext_rng_setState(ext_rng* generator, const void* state);

#ifndef DBARTS_HOST_STANDALONE
// a generator that draws from R's own stream, unif_rand and norm_rand, so R's
// main thread only, between GetRNGstate and PutRNGstate. R only, as is
// ext_rng_usesNativeRNG below.
ext_rng* ext_rng_createDefault(void);
#endif

const char* ext_rng_getAlgorithmName(ext_rng_algorithm_t algorithm);

bool ext_rng_seedsAreEqual(const ext_rng* rng1, const ext_rng* rng2);
unsigned int ext_rng_getState0(const ext_rng* rng);

// state can be null; for USER_NORM, it should be a userFunction outlined below
int ext_rng_setStandardNormalAlgorithm(
  ext_rng* generator,
  ext_rng_standardNormal_t standardNormalAlgorithm,
  const void* state
);
int ext_rng_setSeed(ext_rng* generator, uint_least32_t seed);
int ext_rng_setSeedFromClock(ext_rng* generator);

// not the same as "state" above, since it also includes the status of the
// standard normal algorithm and gamma simulation;
// guarantees that the result is aligned to sizeof(int), however the length is
// in characters user is responsible for seralizing user functions in algorithm
// or standardNormalAlgorithm
misc_size_t ext_rng_getSerializedStateLength(const ext_rng* generator);
void ext_rng_writeSerializedState(const ext_rng* generator, void* state);
void ext_rng_readSerializedState(ext_rng* generator, const void* state);
// whether state, a block of ext_rng_getSerializedStateLength(generator)
// bytes, is one generator can run from: for the Mersenne Twister, an index
// in [0, N] and not every essential bit of the state zero (the generator's
// only stuck state). The gamma memo is not judged; a read recomputes it.
bool ext_rng_serializedStateIsValid(const ext_rng* generator,
                                    const void* state);

#ifndef DBARTS_HOST_STANDALONE
bool ext_rng_usesNativeRNG(const ext_rng* generator);
#endif

double ext_rng_simulateContinuousUniform(ext_rng* generator); // randomBase.c
double ext_rng_simulateStandardNormal(ext_rng* generator);    // randomNorm.c

// standard normal truncated below at lowerBound: by strips that cover the
// density, Chopin (2011), and past them by Robert (1995); nan at a bound of nan
double ext_rng_simulateLowerTruncatedStandardNormal(
  ext_rng* generator,
  double lowerBound
);
// use the previous to generate truncated normals with sd 1 and nonzero mean
double ext_rng_simulateLowerTruncatedNormalScale1(
  ext_rng* generator,
  double mean,
  double bound
);
double ext_rng_simulateUpperTruncatedNormalScale1(
  ext_rng* generator,
  double mean,
  double bound
);
double ext_rng_simulateLowerTruncatedNormal(
  ext_rng* generator,
  double mean,
  double sd,
  double bound
);
double ext_rng_simulateUpperTruncatedNormal(
  ext_rng* generator,
  double mean,
  double sd,
  double bound
);
// standard normal (sd 1) with mean, truncated to the interval (lower, upper]:
// inverse-CDF in the bulk (reflected below the mean when the interval sits
// above it), Robert (1995) rejection when the tail probability
// gap underflows
double ext_rng_simulateTruncatedNormalScale1(
  ext_rng* generator,
  double mean,
  double lower,
  double upper
);
// the same draw where the caller holds ext_signedNormalTail (nmath.h) at
// lower - mean and at upper - mean
double ext_rng_simulateTruncatedNormalGivenTails(
  ext_rng* generator,
  double mean,
  double lower,
  double upper,
  double lowerTail,
  double upperTail
);

// subsequent in random.c
double ext_rng_simulateExponential(ext_rng* generator, double scale);
double ext_rng_simulateGamma(ext_rng* generator, double shape, double scale);
// a whole number; past 2^53, where not every whole number is a double, one of
// those beside it
double ext_rng_simulatePoisson(ext_rng* generator, double mean);

// Polya-Gamma PG(1, psi), using the exact alternating-series method of
// Devroye (2009) as adapted by Polson, Scott, and Windle (2013). Draws nothing
// for a non-finite psi, returning NaN, or past |psi| = 1e154, returning the
// limit 0.5 / |psi|, exact in double precision there
double ext_rng_simulatePolyaGamma(ext_rng* generator, double psi);

#define ext_rng_simulateChiSquared(_GENERATOR_, _DF_)                          \
  ext_rng_simulateGamma(_GENERATOR_, (_DF_) / 2.0, 2.0)
#define ext_rng_simulateBernoulli(_GENERATOR_, _P_)                            \
  (ext_rng_simulateContinuousUniform(_GENERATOR_) < (_P_) ? 1u : 0u)
#define ext_rng_simulateNormal(_GENERATOR_, _MU_, _SIGMA_)                     \
  (ext_rng_simulateStandardNormal(_GENERATOR_) * (_SIGMA_) + (_MU_))

#define EXT_DISCRETE_DRAW_FAILURE ((misc_size_t) - 1)
misc_size_t ext_rng_drawFromDiscreteDistribution(
  ext_rng* generator,
  const double* probabilities,
  misc_size_t length
);

// random in [min, min + 1, ..., max - 1, max)
int64_t ext_rng_simulateIntegerUniformInRange(
  ext_rng* generator,
  int64_t min_inclusive,
  int64_t max_exclusive
);
uint64_t ext_rng_simulateUnsignedIntegerUniformInRange(
  ext_rng* generator,
  uint64_t min_inclusive,
  uint64_t max_exclusive
);

void ext_rng_drawPermutation(
  ext_rng* generator,
  misc_size_t* x,
  misc_size_t length
);

#define EXT_RNG_MERSENNE_TWISTER_NUM_RANDOM 624

typedef struct {
  int_least32_t info;
  uint_least32_t state[EXT_RNG_MERSENNE_TWISTER_NUM_RANDOM];
} ext_rng_mersenneTwisterState;

// used for EXT_RNG_ALGORITHM_USER_UNIFORM and EXT_RNG_STANDARD_NORMAL_USER_NORM.
// A uniform is on [0, 1], and its leading 32 bits must all be random:
// EXT_RNG_STANDARD_NORMAL_ZIGGURAT takes its layer from the last 8 of them, so
// a uniform on a coarser grid, as R's 30-bit Knuth generators are, reaches only
// some of the layers and must be paired with a USER_NORM, as
// ext_rng_createDefault pairs unif_rand with norm_rand. The truncated normal
// draws from the uniform whatever the normal is; there a coarser grid costs
// only resolution.
typedef struct {
  union {
    double (*stateless)(
      void
    ); // used if state is NULL to avoid a pointless function call
    double (*stateful)(void*);
  } f;

  void* state;
} ext_rng_userFunction;

#ifdef __cplusplus
}
#endif

#endif // EXTERNAL_RANDOM_H
