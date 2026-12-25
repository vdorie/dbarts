#ifndef EXTERNAL_RNG_INTERNAL_H
#define EXTERNAL_RNG_INTERNAL_H

// Private layout of the opaque ext_rng type, shared by the RNG translation
// units (random.c, randomBase.c, randomNorm.c). It is deliberately not exposed
// in the public <external/random.h>. The gammaState[9] / normalState layout is
// load-bearing: it is serialized verbatim by ext_rng_writeSerializedState.
#include <external/random.h>

struct ext_rng {
  ext_rng_algorithm_t algorithm;
  ext_rng_standardNormal_t standardNormalAlgorithm;
  void* state;

  ext_rng_userFunction normalState;
  double gammaState[9];
};

/// Recomputes the constants of \p memo, a gammaState, from the shapes it
/// records them for, leaving a shape the gamma sampler never matches and its
/// constants as they are. The memo is a cache of those shapes, so a memo the
/// sampler wrote comes back bit for bit and one read from elsewhere is made
/// whole (random.c).
void ext_rng_rederiveGammaMemo(double* memo);

/// Makes the Twister's next EXT_RNG_MERSENNE_TWISTER_NUM_RANDOM words
/// (randomBase.c).
void ext_rng_refillMersenneTwister(ext_rng_mersenneTwisterState* mt);

/// The Twister's next word, 32 bits, all of them random.
static inline uint_least32_t
ext_rng_nextTwisterWord(ext_rng_mersenneTwisterState* mt) {
  if (mt->info >= EXT_RNG_MERSENNE_TWISTER_NUM_RANDOM)
    ext_rng_refillMersenneTwister(mt);

  uint_least32_t y = mt->state[mt->info++];
  y ^= y >> 11;
  y ^= (y << 7) & 0x9d2c5680;
  y ^= (y << 15) & 0xefc60000;
  y ^= y >> 18;
  return y;
}

/// 32 random bits: the Twister's next word, or the leading bits of a user's
/// uniform, which ext_rng_simulateContinuousUniform keeps below 1. Of a user's
/// uniform they are as random as it makes them; see ext_rng_userFunction.
static inline uint_least32_t ext_rng_nextWord(ext_rng* generator) {
  return generator->algorithm == EXT_RNG_ALGORITHM_MERSENNE_TWISTER
    ? ext_rng_nextTwisterWord((ext_rng_mersenneTwisterState*) generator->state)
    : (uint_least32_t) (ext_rng_simulateContinuousUniform(generator) *
                        4294967296.0);
}

/// 64 random bits, the first of two words the upper half.
static inline uint_least64_t ext_rng_nextTwoWords(ext_rng* generator) {
  const uint_least64_t upper = ext_rng_nextWord(generator);
  return upper << 32 | ext_rng_nextWord(generator);
}

/// A uniform on the odd multiples of 2^-53, so never 0 or 1, from two words.
static inline double ext_rng_nextFineUniform(ext_rng* generator) {
  return ((double) (ext_rng_nextTwoWords(generator) >> 12) + 0.5) * 0x1p-52;
}

#endif // EXTERNAL_RNG_INTERNAL_H
