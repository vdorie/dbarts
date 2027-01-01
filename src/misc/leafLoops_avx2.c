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
#define UNROLL _Pragma("GCC unroll 8")

#define FLOAT_SUMS MISC_LEAF_LOOP_FLOAT_SUMS
#define DOUBLE_SUMS MISC_LEAF_LOOP_DOUBLE_SUMS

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

// adds row i to its leaf's sums, if that is one of the leaves, each having numSums of them
INLINE void addRow(double z, const double* w, size_t i, uint8_t leaf, const uint8_t* leaves, int numLeaves,
                   size_t numSums, double* restrict sums, double* restrict weightSums)
{
  for (int k = 0; k < numLeaves; ++k) {
    if (leaf != leaves[k]) continue;
    const size_t at = numSums * (size_t) k + i % numSums;
    double* const sum = sums + at;
    *sum = w == NULL ? *sum + z : addProduct(*sum, w[i], z);
    if (weightSums != NULL) weightSums[at] += w[i];
  }
}

INLINE void sumDoubleOver(const double* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                          size_t length, const uint8_t* restrict leaves, int numLeaves, double* restrict sums,
                          double* restrict weightSums, bool weighted)
{
  FourSums s = loadSums(sums, weightSums, numLeaves, DOUBLE_SUMS, weighted);
  size_t i = 0;
  for ( ; length - i >= 4; i += 4) {
    const __m256i at = fourLeaves(leafOf + i);
    const __m256d zs = _mm256_loadu_pd(z + i), ws = weighted ? _mm256_loadu_pd(w + i) : zs;
    UNROLL for (int k = 0; k < numLeaves; ++k)
      addToBoth(&s, k, zs, ws, _mm256_cmpeq_epi64(at, _mm256_set1_epi64x(leaves[k])), weighted);
  }
  storeSums(&s, sums, weightSums, numLeaves, DOUBLE_SUMS, weighted);
  for ( ; i < length; ++i) addRow(z[i], w, i, leafOf[i], leaves, numLeaves, DOUBLE_SUMS, sums, weightSums);
}

INLINE void sumFloatOver(const float* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                         size_t length, const uint8_t* restrict leaves, int numLeaves, double* restrict sums,
                         double* restrict weightSums, bool weighted)
{
  FourSums low = loadSums(sums, weightSums, numLeaves, FLOAT_SUMS, weighted);
  FourSums high = loadSums(sums + 4, weighted ? weightSums + 4 : NULL, numLeaves, FLOAT_SUMS, weighted);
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
  storeSums(&low, sums, weightSums, numLeaves, FLOAT_SUMS, weighted);
  storeSums(&high, sums + 4, weighted ? weightSums + 4 : NULL, numLeaves, FLOAT_SUMS, weighted);
  for ( ; i < length; ++i) addRow(z[i], w, i, leafOf[i], leaves, numLeaves, FLOAT_SUMS, sums, weightSums);
}

// The cases of a switch over how many leaves are taken at once: as many as have sums that fit the
// registers, which is four of FourSums and up to eight of a register each.
#define UP_TO_4(_X_) _X_(1) _X_(2) _X_(3) _X_(4)
#define UP_TO_8(_X_) UP_TO_4(_X_) _X_(5) _X_(6) _X_(7) _X_(8)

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
    if (w == NULL) sumDoubleOver(z, w, leafOf, length, leaves + k, _K_, sums + at, NULL, false);       \
    else sumDoubleOver(z, w, leafOf, length, leaves + k, _K_, sums + at, weightSums + at, true);       \
    break;
  for (size_t k = 0, at = 0; k < numLeaves; k += 4, at = DOUBLE_SUMS * k)
    switch (atMost(numLeaves - k, 4)) { UP_TO_4(SUM) }
#undef SUM
}

static void sumFloat(const float* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                     size_t length, const uint8_t* restrict leaves, size_t numLeaves, double* restrict sums,
                     double* restrict weightSums)
{
#define SUM(_K_)                                                                                       \
  case _K_:                                                                                            \
    if (w == NULL) sumFloatOver(z, w, leafOf, length, leaves + k, _K_, sums + at, NULL, false);        \
    else sumFloatOver(z, w, leafOf, length, leaves + k, _K_, sums + at, weightSums + at, true);        \
    break;
  for (size_t k = 0, at = 0; k < numLeaves; k += 4, at = FLOAT_SUMS * k)
    switch (atMost(numLeaves - k, 4)) { UP_TO_4(SUM) }
#undef SUM
}

// ---- the pass over the rows, in single precision ----

// addProduct() and addProducts() in float
static inline float addProductInSingle(float sum, float w, float z)
{
#ifdef __FMA__
  return fmaf(w, z, sum);
#else
  return sum + w * z;
#endif
}
static inline __m256 addProductsInSingle(__m256 sum, __m256 w, __m256 z, __m256 mask)
{
#ifdef __FMA__
  return _mm256_blendv_ps(sum, _mm256_fmadd_ps(w, z, sum), mask);
#else
  return _mm256_add_ps(sum, _mm256_and_ps(_mm256_mul_ps(w, z), mask));
#endif
}

// the eight rows of z, or of w z, that are in a leaf added to its sums
INLINE __m256 addEight(__m256 sums, __m256 z, __m256 w, __m256i isIn, bool weighted)
{
  const __m256 mask = _mm256_castsi256_ps(isIn);
  return weighted ? addProductsInSingle(sums, w, z, mask) : _mm256_add_ps(sums, _mm256_and_ps(z, mask));
}

// A tree's leaves by their place among them: that of each node that is one, and the value at each.
typedef struct {
  uint8_t placeOf[MISC_LEAF_LOOP_NODES];
  float values[MISC_LEAF_LOOP_LEAVES];
  bool isWide; // whether a place takes the second half of either
} PlacedLeaves;

static PlacedLeaves placeLeaves(const misc_leafValues* from)
{
  PlacedLeaves result;
  memset(&result, 0, sizeof result);
  result.isWide = from->numLeaves > 8;
  for (size_t k = 0; k < from->numLeaves; ++k) {
    result.placeOf[from->leaves[k]] = (uint8_t) k;
    result.values[k] = (float) from->values[from->leaves[k]];
    result.isWide = result.isWide || from->leaves[k] >= 16;
  }
  return result;
}

INLINE __m256i placesOf(const uint8_t* leafOf, const PlacedLeaves* leaves, bool isWide)
{
  const __m128i at = _mm_loadl_epi64((const __m128i*) leafOf);
  const __m128i low = _mm_loadu_si128((const __m128i*) leaves->placeOf);
  if (!isWide) return _mm256_cvtepu8_epi32(_mm_shuffle_epi8(low, at));
  // as in mergeNodes(), a byte of 128 or more looks up 0
  const __m128i high = _mm_loadu_si128((const __m128i*) (leaves->placeOf + 16));
  return _mm256_cvtepu8_epi32(_mm_or_si128(_mm_shuffle_epi8(low, _mm_add_epi8(at, _mm_set1_epi8(112))),
                                           _mm_shuffle_epi8(high, _mm_sub_epi8(at, _mm_set1_epi8(16)))));
}

INLINE __m256 valuesAt(__m256i places, const PlacedLeaves* leaves, bool isWide)
{
  const __m256 low = _mm256_permutevar8x32_ps(_mm256_loadu_ps(leaves->values), places);
  if (!isWide) return low;
  const __m256 high = _mm256_permutevar8x32_ps(_mm256_loadu_ps(leaves->values + 8), places);
  return _mm256_blendv_ps(low, high, _mm256_castsi256_ps(_mm256_slli_epi32(places, 28))); // by the bit for 8
}

// rolls the residual on and adds it to the sums of the first numLeaves leaves
INLINE void rollFloatOver(float* restrict resid, const float* restrict w, const uint8_t* restrict leafOf,
                          const uint8_t* restrict previousLeafOf, size_t length, const PlacedLeaves* fit,
                          const PlacedLeaves* previousFit, int numLeaves, float* restrict sums, bool weighted,
                          bool isWide)
{
  __m256 s[8];
  UNROLL for (int k = 0; k < numLeaves; ++k) s[k] = _mm256_loadu_ps(sums + FLOAT_SUMS * k);

  size_t i = 0;
  for ( ; length - i >= 8; i += 8) {
    const __m256i at = placesOf(leafOf + i, fit, isWide);
    const __m256i previousAt = placesOf(previousLeafOf + i, previousFit, isWide);
    const __m256 change = _mm256_sub_ps(valuesAt(at, fit, isWide), valuesAt(previousAt, previousFit, isWide));
    const __m256 z = _mm256_add_ps(_mm256_loadu_ps(resid + i), change), ws = weighted ? _mm256_loadu_ps(w + i) : z;
    _mm256_storeu_ps(resid + i, z);
    UNROLL for (int k = 0; k < numLeaves; ++k)
      s[k] = addEight(s[k], z, ws, _mm256_cmpeq_epi32(at, _mm256_set1_epi32(k)), weighted);
  }
  UNROLL for (int k = 0; k < numLeaves; ++k) _mm256_storeu_ps(sums + FLOAT_SUMS * k, s[k]);

  for ( ; i < length; ++i) {
    const int at = fit->placeOf[leafOf[i]];
    resid[i] += fit->values[at] - previousFit->values[previousFit->placeOf[previousLeafOf[i]]];
    if (at >= numLeaves) continue;
    float* const sum = sums + FLOAT_SUMS * at + i % FLOAT_SUMS;
    *sum = weighted ? addProductInSingle(*sum, w[i], resid[i]) : *sum + resid[i];
  }
}

// adds z, or w z, to the sums of numLeaves leaves
INLINE void addFloatOver(const float* restrict z, const float* restrict w, const uint8_t* restrict leafOf,
                         size_t length, const uint8_t* restrict leaves, int numLeaves, float* restrict sums,
                         bool weighted)
{
  __m256 s[8];
  UNROLL for (int k = 0; k < numLeaves; ++k) s[k] = _mm256_loadu_ps(sums + FLOAT_SUMS * k);

  size_t i = 0;
  for ( ; length - i >= 8; i += 8) {
    const __m256i at = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*) (leafOf + i)));
    const __m256 zs = _mm256_loadu_ps(z + i), ws = weighted ? _mm256_loadu_ps(w + i) : zs;
    UNROLL for (int k = 0; k < numLeaves; ++k)
      s[k] = addEight(s[k], zs, ws, _mm256_cmpeq_epi32(at, _mm256_set1_epi32(leaves[k])), weighted);
  }
  UNROLL for (int k = 0; k < numLeaves; ++k) _mm256_storeu_ps(sums + FLOAT_SUMS * k, s[k]);

  for ( ; i < length; ++i)
    for (int k = 0; k < numLeaves; ++k) {
      if (leafOf[i] != leaves[k]) continue;
      float* const sum = sums + FLOAT_SUMS * k + i % FLOAT_SUMS;
      *sum = weighted ? addProductInSingle(*sum, w[i], z[i]) : *sum + z[i];
    }
}

static void addFloat(const float* restrict z, const float* restrict w, const uint8_t* restrict leafOf,
                     size_t length, const uint8_t* restrict leaves, size_t numLeaves, float* restrict sums)
{
#define ADD(_K_)                                                                                     \
  case _K_:                                                                                          \
    if (w == NULL) addFloatOver(z, w, leafOf, length, leaves + k, _K_, sums + at, false);            \
    else addFloatOver(z, w, leafOf, length, leaves + k, _K_, sums + at, true);                       \
    break;
  for (size_t k = 0, at = 0; k < numLeaves; k += 8, at = FLOAT_SUMS * k)
    switch (atMost(numLeaves - k, 8)) { UP_TO_8(ADD) }
#undef ADD
}

static void rollFloat(float* restrict resid, const float* restrict w, const uint8_t* restrict leafOf,
                      const uint8_t* restrict previousLeafOf, size_t length, const misc_leafValues* fit,
                      const misc_leafValues* previousFit, float* restrict sums, float* restrict weightSums)
{
  const PlacedLeaves f = placeLeaves(fit), p = placeLeaves(previousFit);
#define ROLL_AS(_K_, _WEIGHTED_, _IS_WIDE_)                                                          \
  rollFloatOver(resid, w, leafOf, previousLeafOf, length, &f, &p, _K_, sums, _WEIGHTED_, _IS_WIDE_)
#define ROLL(_K_)                                                                                    \
  case _K_:                                                                                          \
    if (f.isWide || p.isWide) {                                                                      \
      if (w == NULL) ROLL_AS(_K_, false, true);                                                      \
      else ROLL_AS(_K_, true, true);                                                                 \
    } else {                                                                                         \
      if (w == NULL) ROLL_AS(_K_, false, false);                                                     \
      else ROLL_AS(_K_, true, false);                                                                \
    }                                                                                                \
    break;
  switch (atMost(fit->numLeaves, 8)) { UP_TO_8(ROLL) }
#undef ROLL
#undef ROLL_AS
  if (fit->numLeaves > 8)
    addFloat(resid, w, leafOf, length, fit->leaves + 8, fit->numLeaves - 8, sums + FLOAT_SUMS * 8);
  if (weightSums != NULL) addFloat(w, NULL, leafOf, length, fit->leaves, fit->numLeaves, weightSums);
}

// ---- the pass over the rows, in double precision ----

// Places and permutes, as in single precision, take longer here than a change of value read for each
// row, from a table by the row's two nodes: 16 times that in fit, and that in previousFit. So neither
// may be over 15, and up to ROLL_DOUBLE_LEAVES leaves the sums fit the registers beside it.
#define ROLL_DOUBLE_LEAVES 6
#define ROLL_DOUBLE_NODES 16

INLINE __m256d changesAt(const double* changes, uint32_t nodePairs)
{
#define CHANGE(_ROW_) (changes + (nodePairs >> 8 * (_ROW_) & 0xff))
  const __m128d low = _mm_loadh_pd(_mm_load_sd(CHANGE(0)), CHANGE(1));
  const __m128d high = _mm_loadh_pd(_mm_load_sd(CHANGE(2)), CHANGE(3));
#undef CHANGE
  return _mm256_insertf128_pd(_mm256_castpd128_pd256(low), high, 1);
}

INLINE void rollDoubleOver(double* restrict resid, const double* restrict w, const uint8_t* restrict leafOf,
                           const uint8_t* restrict previousLeafOf, size_t length, const uint8_t* restrict leaves,
                           const double* restrict changes, int numLeaves, double* restrict sums, bool weighted)
{
  __m256d s[ROLL_DOUBLE_LEAVES];
  UNROLL for (int k = 0; k < numLeaves; ++k) s[k] = _mm256_loadu_pd(sums + DOUBLE_SUMS * k);

  size_t i = 0;
  for ( ; length - i >= 8; i += 8) {
    uint64_t nodes, previousNodes;
    memcpy(&nodes, leafOf + i, sizeof nodes);
    memcpy(&previousNodes, previousLeafOf + i, sizeof previousNodes);
    const uint64_t nodePairs = nodes << 4 | previousNodes;
    UNROLL for (size_t half = 0; half < 2; ++half) {
      const size_t at = i + 4 * half;
      const __m256d z = _mm256_add_pd(_mm256_loadu_pd(resid + at),
                                      changesAt(changes, (uint32_t) (nodePairs >> 32 * half)));
      const __m256d ws = weighted ? _mm256_loadu_pd(w + at) : z;
      const __m256i leaf = fourLeaves(leafOf + at);
      _mm256_storeu_pd(resid + at, z);
      UNROLL for (int k = 0; k < numLeaves; ++k)
        s[k] = addFour(s[k], z, ws, _mm256_cmpeq_epi64(leaf, _mm256_set1_epi64x(leaves[k])), weighted);
    }
  }
  UNROLL for (int k = 0; k < numLeaves; ++k) _mm256_storeu_pd(sums + DOUBLE_SUMS * k, s[k]);

  for ( ; i < length; ++i) {
    resid[i] += changes[ROLL_DOUBLE_NODES * leafOf[i] + previousLeafOf[i]];
    addRow(resid[i], w, i, leafOf[i], leaves, numLeaves, DOUBLE_SUMS, sums, NULL);
  }
}

static void rollDouble(double* restrict resid, const double* restrict w, const uint8_t* restrict leafOf,
                       const uint8_t* restrict previousLeafOf, size_t length, const misc_leafValues* fit,
                       const misc_leafValues* previousFit, double* restrict sums, double* restrict weightSums)
{
  double changes[ROLL_DOUBLE_NODES * ROLL_DOUBLE_NODES];
  for (size_t k = 0; k < fit->numLeaves; ++k)
    for (size_t j = 0; j < previousFit->numLeaves; ++j)
      changes[ROLL_DOUBLE_NODES * fit->leaves[k] + previousFit->leaves[j]] =
        fit->values[fit->leaves[k]] - previousFit->values[previousFit->leaves[j]];

#define ROLL_AS(_K_, _WEIGHTED_)                                                                     \
  rollDoubleOver(resid, w, leafOf, previousLeafOf, length, fit->leaves, changes, _K_, sums, _WEIGHTED_)
#define ROLL(_K_)                                                                                    \
  case _K_:                                                                                          \
    if (w == NULL) ROLL_AS(_K_, false);                                                              \
    else ROLL_AS(_K_, true);                                                                         \
    break;
  switch (fit->numLeaves) { UP_TO_4(ROLL) ROLL(5) ROLL(6) }
#undef ROLL
#undef ROLL_AS
  if (weightSums != NULL) sumDouble(w, NULL, leafOf, length, fit->leaves, fit->numLeaves, weightSums, NULL);
}

static const misc_leafLoopTable loops = {
  mergeNodes, splitNode, sumFloat, sumDouble,
  rollFloat, { MISC_LEAF_LOOP_LEAVES, MISC_LEAF_LOOP_NODES },
  rollDouble, { ROLL_DOUBLE_LEAVES, ROLL_DOUBLE_NODES }
};

const misc_leafLoopTable* const misc_leafLoops_avx2 = &loops;

#endif // __AVX2__
