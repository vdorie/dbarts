#include <misc/leafLoops.h>

#include <stddef.h>

// The one file compiled for AVX2, and called only where the processor has it. Where the build does not
// compile it so, it holds no loops and says that.
#ifndef __AVX2__

const misc_leafLoopTable* const misc_leafLoops_avx2 = NULL;

#else

#include <immintrin.h>
#include <math.h>
#include <string.h>

// The loops over the leaves below are written once and compiled for each constant they are called with:
// their sums stay in registers only where the inner loop is gone.
#define INLINE static inline __attribute__((always_inline))
#define UNROLL _Pragma("GCC unroll 4")

static inline __m256i load(const void* from)
{
  return _mm256_loadu_si256((const __m256i*) from);
}

// 16 bytes of a table, in both halves
static inline __m256i loadTwice(const uint8_t* from)
{
  return _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*) from));
}

static void mergeNodes(const uint8_t* nodeOf, size_t length, const uint8_t* isMerged, uint8_t node, uint8_t* out)
{
  // A byte of 128 or more looks up 0. Adding 112, and stopping at 255, makes that of every node but 0 to
  // 15, and once 16 is flipped of every node but 16 to 31.
  const __m256i isMergedLow = loadTwice(isMerged), isMergedHigh = loadTwice(isMerged + 16);
  const __m256i offset = _mm256_set1_epi8(112), flip = _mm256_set1_epi8(16);
  const __m256i merged = _mm256_set1_epi8((char) node);

  size_t i = 0;
  for ( ; length - i >= 32; i += 32) {
    const __m256i at = load(nodeOf + i);
    const __m256i isIn = _mm256_or_si256(
      _mm256_shuffle_epi8(isMergedLow, _mm256_adds_epu8(at, offset)),
      _mm256_shuffle_epi8(isMergedHigh, _mm256_adds_epu8(_mm256_xor_si256(at, flip), offset)));
    _mm256_storeu_si256((__m256i*) (out + i),
                        _mm256_or_si256(_mm256_and_si256(isIn, merged), _mm256_andnot_si256(isIn, at)));
  }
  for ( ; i < length; ++i)
    out[i] = nodeOf[i] < MISC_LEAF_LOOP_NODES && isMerged[nodeOf[i]] ? node : nodeOf[i];
}

static size_t splitNode(uint8_t* restrict nodeOf, const uint16_t* restrict codes, size_t length, uint8_t node,
                        uint16_t cut, bool missingGoesLeft, uint8_t leftChild)
{
  // one added to both sides makes a missing code 0 and keeps the order of the others
  const uint16_t shift = missingGoesLeft ? 1 : 0, shiftedCut = (uint16_t) (cut + shift);
  const __m256i shifts = _mm256_set1_epi16((short) shift), cuts = _mm256_set1_epi16((short) shiftedCut);
  const __m256i nodes = _mm256_set1_epi8((char) node), rightChildren = _mm256_set1_epi8((char) (leftChild + 1));

  size_t numOnRight = 0, i = 0;
  for ( ; length - i >= 32; i += 32) {
    const __m256i at = load(nodeOf + i);
    const __m256i low = _mm256_add_epi16(load(codes + i), shifts);
    const __m256i high = _mm256_add_epi16(load(codes + i + 16), shifts);
    // packing takes the halves of its operands in turn, which the permutation puts back in order
    const __m256i goesLeft = _mm256_permute4x64_epi64(
      _mm256_packs_epi16(_mm256_cmpeq_epi16(_mm256_min_epu16(low, cuts), low),
                         _mm256_cmpeq_epi16(_mm256_min_epu16(high, cuts), high)),
      _MM_SHUFFLE(3, 1, 2, 0));
    const __m256i isIn = _mm256_cmpeq_epi8(at, nodes);
    const __m256i children = _mm256_add_epi8(rightChildren, goesLeft); // goesLeft is 0 or -1
    _mm256_storeu_si256((__m256i*) (nodeOf + i),
                        _mm256_or_si256(_mm256_and_si256(isIn, children), _mm256_andnot_si256(isIn, at)));
    numOnRight +=
      (size_t) __builtin_popcount((unsigned int) _mm256_movemask_epi8(_mm256_andnot_si256(goesLeft, isIn)));
  }
  for ( ; i < length; ++i) {
    if (nodeOf[i] != node) continue;
    const bool goesRight = (uint16_t) (codes[i] + shift) > shiftedCut;
    nodeOf[i] = (uint8_t) (leftChild + goesRight);
    numOnRight += goesRight;
  }
  return numOnRight;
}

// sum + w * z, rounded as the plain loops round it
static inline double addProduct(double sum, double w, double z)
{
#ifdef __FMA__
  return fma(w, z, sum);
#else
  return sum + w * z;
#endif
}

// the same of the rows whose mask is set, the others adding nothing
static inline __m256d addProducts(__m256d sum, __m256d w, __m256d z, __m256d mask)
{
#ifdef __FMA__
  return _mm256_blendv_pd(sum, _mm256_fmadd_pd(w, z, sum), mask);
#else
  return _mm256_add_pd(sum, _mm256_and_pd(_mm256_mul_pd(w, z), mask));
#endif
}

// the four rows of z, or of w z, that are in a leaf added to its sums
INLINE __m256d addFour(__m256d sums, __m256d z, __m256d w, __m256i isIn, bool weighted)
{
  const __m256d mask = _mm256_castsi256_pd(isIn);
  return weighted ? addProducts(sums, w, z, mask) : _mm256_add_pd(sums, _mm256_and_pd(z, mask));
}

// the leaves of four rows, one to each lane of 64 bits
static inline __m256i fourLeaves(const uint8_t* leafOf)
{
  int32_t leaves;
  memcpy(&leaves, leafOf, sizeof leaves);
  return _mm256_cvtepu8_epi64(_mm_cvtsi32_si128(leaves));
}

// The sums of four rows that are kept together, for each of some leaves: of z, or of w z and of w.
typedef struct {
  __m256d response[4], weight[4];
} FourSums;

INLINE void addToBoth(FourSums* sums, int k, __m256d z, __m256d w, __m256i isIn, bool weighted)
{
  sums->response[k] = addFour(sums->response[k], z, w, isIn, weighted);
  if (weighted) sums->weight[k] = addFour(sums->weight[k], w, w, isIn, false);
}

INLINE FourSums loadSums(const double* sums, const double* weightSums, int numLeaves, int stride, bool weighted)
{
  FourSums result;
  UNROLL for (int k = 0; k < numLeaves; ++k) {
    result.response[k] = _mm256_loadu_pd(sums + stride * k);
    if (weighted) result.weight[k] = _mm256_loadu_pd(weightSums + stride * k);
  }
  return result;
}

INLINE void storeSums(const FourSums* from, double* sums, double* weightSums, int numLeaves, int stride,
                      bool weighted)
{
  UNROLL for (int k = 0; k < numLeaves; ++k) {
    _mm256_storeu_pd(sums + stride * k, from->response[k]);
    if (weighted) _mm256_storeu_pd(weightSums + stride * k, from->weight[k]);
  }
}

// adds one row to sum number s of its leaf, if that is one of them
INLINE void addRow(double z, const double* w, size_t i, uint8_t leaf, const uint8_t* leaves, int numLeaves,
                   size_t s, size_t stride, double* restrict sums, double* restrict weightSums)
{
  for (int k = 0; k < numLeaves; ++k) {
    if (leaf != leaves[k]) continue;
    double* const sum = sums + stride * (size_t) k + s;
    *sum = w == NULL ? *sum + z : addProduct(*sum, w[i], z);
    if (weightSums != NULL) weightSums[stride * (size_t) k + s] += w[i];
  }
}

INLINE void sumDoubleOver(const double* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                          size_t length, const uint8_t* restrict leaves, int numLeaves, double* restrict sums,
                          double* restrict weightSums, bool weighted)
{
  FourSums s = loadSums(sums, weightSums, numLeaves, 4, weighted);
  size_t i = 0;
  for ( ; length - i >= 4; i += 4) {
    const __m256i at = fourLeaves(leafOf + i);
    const __m256d zs = _mm256_loadu_pd(z + i), ws = weighted ? _mm256_loadu_pd(w + i) : zs;
    UNROLL for (int k = 0; k < numLeaves; ++k)
      addToBoth(&s, k, zs, ws, _mm256_cmpeq_epi64(at, _mm256_set1_epi64x(leaves[k])), weighted);
  }
  storeSums(&s, sums, weightSums, numLeaves, 4, weighted);
  for ( ; i < length; ++i) addRow(z[i], w, i, leafOf[i], leaves, numLeaves, i % 4, 4, sums, weightSums);
}

INLINE void sumFloatOver(const float* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                         size_t length, const uint8_t* restrict leaves, int numLeaves, double* restrict sums,
                         double* restrict weightSums, bool weighted)
{
  FourSums low = loadSums(sums, weightSums, numLeaves, 8, weighted);
  FourSums high = loadSums(sums + 4, weighted ? weightSums + 4 : NULL, numLeaves, 8, weighted);
  size_t i = 0;
  for ( ; length - i >= 8; i += 8) {
    const __m256i at = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*) (leafOf + i)));
    const __m256d zLow = _mm256_cvtps_pd(_mm_loadu_ps(z + i)), zHigh = _mm256_cvtps_pd(_mm_loadu_ps(z + i + 4));
    const __m256d wLow = weighted ? _mm256_loadu_pd(w + i) : zLow;
    const __m256d wHigh = weighted ? _mm256_loadu_pd(w + i + 4) : zHigh;
    UNROLL for (int k = 0; k < numLeaves; ++k) {
      const __m256i isIn = _mm256_cmpeq_epi32(at, _mm256_set1_epi32(leaves[k]));
      addToBoth(&low, k, zLow, wLow, _mm256_cvtepi32_epi64(_mm256_castsi256_si128(isIn)), weighted);
      addToBoth(&high, k, zHigh, wHigh, _mm256_cvtepi32_epi64(_mm256_extracti128_si256(isIn, 1)), weighted);
    }
  }
  storeSums(&low, sums, weightSums, numLeaves, 8, weighted);
  storeSums(&high, sums + 4, weighted ? weightSums + 4 : NULL, numLeaves, 8, weighted);
  for ( ; i < length; ++i) addRow(z[i], w, i, leafOf[i], leaves, numLeaves, i % 8, 8, sums, weightSums);
}

// The cases of a switch over how many leaves are taken at once, no more than have sums that fit the
// registers.
#define UP_TO_4(_X_) _X_(1) _X_(2) _X_(3) _X_(4)

INLINE size_t atMost(size_t n, size_t most)
{
  return n < most ? n : most;
}

static void sumDouble(const double* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                      size_t length, const uint8_t* restrict leaves, size_t numLeaves, double* restrict sums,
                      double* restrict weightSums)
{
#define SUM(_K_)                                                                                       \
  case _K_:                                                                                            \
    if (w == NULL) sumDoubleOver(z, w, leafOf, length, leaves + k, _K_, sums + 4 * k, NULL, false);    \
    else sumDoubleOver(z, w, leafOf, length, leaves + k, _K_, sums + 4 * k, weightSums + 4 * k, true); \
    break;
  for (size_t k = 0; k < numLeaves; k += 4)
    switch (atMost(numLeaves - k, 4)) { UP_TO_4(SUM) }
#undef SUM
}

static void sumFloat(const float* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                     size_t length, const uint8_t* restrict leaves, size_t numLeaves, double* restrict sums,
                     double* restrict weightSums)
{
#define SUM(_K_)                                                                                       \
  case _K_:                                                                                            \
    if (w == NULL) sumFloatOver(z, w, leafOf, length, leaves + k, _K_, sums + 8 * k, NULL, false);     \
    else sumFloatOver(z, w, leafOf, length, leaves + k, _K_, sums + 8 * k, weightSums + 8 * k, true);  \
    break;
  for (size_t k = 0; k < numLeaves; k += 4)
    switch (atMost(numLeaves - k, 4)) { UP_TO_4(SUM) }
#undef SUM
}

static const misc_leafLoopTable loops = { mergeNodes, splitNode, sumFloat, sumDouble };

const misc_leafLoopTable* const misc_leafLoops_avx2 = &loops;

#endif // __AVX2__
