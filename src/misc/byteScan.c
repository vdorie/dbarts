#include <misc/byteScan.h>

// SSE2 belongs to x86-64 and NEON to 64-bit arm, so neither is asked for by a flag nor looked for as
// the code runs. Elsewhere every byte takes the loop that otherwise takes the last ones.
#if defined(__SSE2__) || defined(_M_X64)
#  define BLOCK_SSE2
#  include <emmintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
#  define BLOCK_NEON
#  if defined(_MSC_VER) && !defined(__clang__)
#    include <arm64_neon.h> // the name MSVC's own compiler gives it
#  else
#    include <arm_neon.h>
#  endif
#endif

#if defined(BLOCK_SSE2) || defined(BLOCK_NEON)

// For each value of a byte, how many of its bits are set, and which, ascending, the first in the lowest
// byte of a word.
#define BIT(_B_, _K_) (((_B_) >> (_K_)) & 1)
#define BITS_BELOW_4(_B_, _K_) \
  (((_K_) > 0 ? BIT(_B_, 0) : 0) + ((_K_) > 1 ? BIT(_B_, 1) : 0) + \
   ((_K_) > 2 ? BIT(_B_, 2) : 0) + ((_K_) > 3 ? BIT(_B_, 3) : 0))
#define BITS_BELOW(_B_, _K_) (BITS_BELOW_4(_B_, _K_) + BITS_BELOW_4((_B_) >> 4, (_K_) - 4))
#define PLACE(_B_, _K_) ((uint64_t) (BIT(_B_, _K_) * (_K_)) << (8 * (BITS_BELOW(_B_, _K_) % 8)))
#define PLACES(_B_) \
  (PLACE(_B_, 0) | PLACE(_B_, 1) | PLACE(_B_, 2) | PLACE(_B_, 3) | PLACE(_B_, 4) | PLACE(_B_, 5) | \
   PLACE(_B_, 6) | PLACE(_B_, 7))
#define COUNT(_B_) BITS_BELOW(_B_, 8)
#define FOR_4(_F_, _B_) _F_(_B_), _F_((_B_) + 1), _F_((_B_) + 2), _F_((_B_) + 3)
#define FOR_16(_F_, _B_) \
  FOR_4(_F_, _B_), FOR_4(_F_, (_B_) + 4), FOR_4(_F_, (_B_) + 8), FOR_4(_F_, (_B_) + 12)
#define FOR_64(_F_, _B_) \
  FOR_16(_F_, _B_), FOR_16(_F_, (_B_) + 16), FOR_16(_F_, (_B_) + 32), FOR_16(_F_, (_B_) + 48)
#define FOR_256(_F_) FOR_64(_F_, 0), FOR_64(_F_, 64), FOR_64(_F_, 128), FOR_64(_F_, 192)

static const uint64_t placesOfBits[256] = { FOR_256(PLACES) };
static const uint8_t numBits[256] = { FOR_256(COUNT) };

#endif

#if defined(BLOCK_SSE2)

typedef __m128i Block;

static inline Block repeat(uint8_t byte)
{
  return _mm_set1_epi8((char) byte);
}

// a bit for each of the 16 bytes from bytes on, the first lowest: whether it is one of the numWanted
static inline unsigned int matches(const uint8_t* bytes, const Block* wanted, size_t numWanted)
{
  const __m128i block = _mm_loadu_si128((const __m128i*) bytes);
  __m128i isWanted = _mm_cmpeq_epi8(block, wanted[0]);
  for (size_t k = 1; k < numWanted; ++k)
    isWanted = _mm_or_si128(isWanted, _mm_cmpeq_epi8(block, wanted[k]));
  return (unsigned int) _mm_movemask_epi8(isWanted);
}

// writes first + k for each bit k set in bits, and whatever else into the rest of eight entries;
// returns how many are set
static inline size_t writePlaces(unsigned int bits, misc_index_t first, misc_index_t* places)
{
  const __m128i zero = _mm_setzero_si128();
  const __m128i base = _mm_set1_epi32((int) first);
  const __m128i offsets =
    _mm_unpacklo_epi8(_mm_loadl_epi64((const __m128i*) (placesOfBits + bits)), zero);
  _mm_storeu_si128((__m128i*) places, _mm_add_epi32(base, _mm_unpacklo_epi16(offsets, zero)));
  _mm_storeu_si128((__m128i*) (places + 4), _mm_add_epi32(base, _mm_unpackhi_epi16(offsets, zero)));
  return numBits[bits];
}

#elif defined(BLOCK_NEON)

typedef uint8x16_t Block;

static inline Block repeat(uint8_t byte)
{
  return vdupq_n_u8(byte);
}

// as above
static inline unsigned int matches(const uint8_t* bytes, const Block* wanted, size_t numWanted)
{
  static const uint8_t bitOfByte[16] = { 1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128 };
  const uint8x16_t block = vld1q_u8(bytes);
  uint8x16_t isWanted = vceqq_u8(block, wanted[0]);
  for (size_t k = 1; k < numWanted; ++k)
    isWanted = vorrq_u8(isWanted, vceqq_u8(block, wanted[k]));
  // each half's bits lie in bytes of their own, so adding its bytes puts them together
  uint8x16_t sums = vandq_u8(isWanted, vld1q_u8(bitOfByte));
  sums = vpaddq_u8(sums, sums);
  sums = vpaddq_u8(sums, sums);
  sums = vpaddq_u8(sums, sums);
  return vgetq_lane_u16(vreinterpretq_u16_u8(sums), 0);
}

static inline size_t writePlaces(unsigned int bits, misc_index_t first, misc_index_t* places)
{
  const uint32x4_t base = vdupq_n_u32(first);
  const uint16x8_t offsets = vmovl_u8(vcreate_u8(placesOfBits[bits]));
  vst1q_u32(places, vaddw_u16(base, vget_low_u16(offsets)));
  vst1q_u32(places + 4, vaddw_u16(base, vget_high_u16(offsets)));
  return numBits[bits];
}

#endif

#if defined(BLOCK_SSE2) || defined(BLOCK_NEON)

// misc_findBytes over the whole blocks of 16 bytes; how many bytes those hold goes to numScanned.
// Compiled once for each numWanted it is called with as a constant.
static inline size_t findInBlocks(const uint8_t* restrict bytes, size_t length, const Block* wanted,
                                  size_t numWanted, misc_index_t first, misc_index_t* restrict places,
                                  size_t* numScanned)
{
  size_t numFound = 0, i = 0;
  for ( ; length - i >= 16; i += 16) {
    const unsigned int bits = matches(bytes + i, wanted, numWanted);
    if (bits == 0) continue;
    const misc_index_t at = first + (misc_index_t) i;
    numFound += writePlaces(bits & 0xffu, at, places + numFound);
    numFound += writePlaces(bits >> 8, at + 8, places + numFound);
  }
  *numScanned = i;
  return numFound;
}

#endif

size_t misc_findBytes(const uint8_t* restrict bytes, size_t length, const uint8_t* restrict wanted,
                      size_t numWanted, misc_index_t first, misc_index_t* restrict places)
{
  size_t numFound = 0, i = 0;

#if defined(BLOCK_SSE2) || defined(BLOCK_NEON)
  Block blocks[256];
  for (size_t k = 0; k < numWanted; ++k) blocks[k] = repeat(wanted[k]);
  if (numWanted == 1)
    numFound = findInBlocks(bytes, length, blocks, 1, first, places, &i);
  else if (numWanted == 2)
    numFound = findInBlocks(bytes, length, blocks, 2, first, places, &i);
  else
    numFound = findInBlocks(bytes, length, blocks, numWanted, first, places, &i);
#endif

  for ( ; i < length; ++i) {
    unsigned int isWanted = 0;
    for (size_t k = 0; k < numWanted; ++k) isWanted |= bytes[i] == wanted[k];
    places[numFound] = first + (misc_index_t) i;
    numFound += isWanted;
  }
  return numFound;
}
