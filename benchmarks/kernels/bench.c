// Microbenchmarks for the misc kernel vocabulary (docs/design/kernel-vocabulary.md).
//
// Links against the in-tree static library; build the package first so that
// src/misc.a exists (R CMD INSTALL . leaves it behind), then `make && ./bench`.
//
// Times each dispatched kernel at the scalar level and at the host's best, in
// rounds that take one level after the other so that the load on the machine
// falls on both, and prints each level's fastest round as CSV on stdout:
// kernel,inst,n,offset,ns_per_elem, after one '#' comment line. The offset is
// of the vector written, in elements past a cache line: 0, and 1 for a vector
// off the 16 bytes a vector register wants, as every second column of a matrix
// with an odd number of rows is.

#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <time.h>

#include <misc/stddef.h>
#include <misc/simd.h>
#include <misc/linearAlgebra.h>

static const size_t sizes[] = { 200, 1000, 100000 };
#define NUM_SIZES (sizeof(sizes) / sizeof(sizes[0]))
#define MAX_N 100000
#define NUM_ROUNDS 21
#define ELEMS_PER_ROUND 4000000

static volatile double sink_d;

static uint64_t rngState = 0x243F6A8885A308D3ull;
static uint64_t nextRand(void) {
  rngState ^= rngState << 13;
  rngState ^= rngState >> 7;
  rngState ^= rngState << 17;
  return rngState;
}
static double nextUniform(void) {
  return (double) (nextRand() >> 11) * 0x1.0p-53;
}

static uint64_t nsecNow(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (uint64_t) ts.tv_sec * 1000000000ull + (uint64_t) ts.tv_nsec;
}

static const char* instName(misc_simd_instructionSet i) {
#if defined(__i386) || defined(_X86_) || defined(__x86_64__) || defined(_M_AMD64) || defined(_M_X64)
  static const char* const names[] = {
    "C", "SSE", "SSE2", "SSE3", "SSSE3", "SSE4_1", "SSE4_2",
    "AVX", "AVX2", "AVX512F", "AVX512VL", "AVX512BW"
  };
#elif defined(__arm__) || defined(__aarch64__) || defined(_ARM) || defined(_M_ARM)
  static const char* const names[] = { "C", "NEON", "SVE", "SVE2" };
#else
  static const char* const names[] = { "C" };
#endif
  return i < MISC_INST_INVALID ? names[i] : "?";
}

// Shared buffers, sized once: x starts on a cache line, y the offset past one.
static _Alignas(64) double x[MAX_N], yBuffer[MAX_N + 1];
static double* y = yBuffer;

static void fillInputs(void) {
  for (size_t i = 0; i < MAX_N; ++i) {
    x[i] = nextUniform() - 0.5;
    yBuffer[i] = nextUniform();
  }
}

static void addVectors(size_t n) { misc_addVectorsInPlace(x, n, y); }
static void subtractVectors(size_t n) { misc_subtractVectorsInPlace(x, n, y); }
static void addMultiple(size_t n) {
  misc_addVectorsInPlaceWithMultiplier(x, n, 2.0, y);
}
static void addScalar(size_t n) { misc_addScalarToVectorInPlace(y, n, -0.5); }
static void setConstant(size_t n) { misc_setVectorToConstant(y, n, 0.5); }

static const struct {
  const char* name;
  void (*run)(size_t n);
} kernels[] = {
  { "addVectorsInPlace", addVectors },
  { "subtractVectorsInPlace", subtractVectors },
  { "addVectorsInPlaceWithMultiplier", addMultiple },
  { "addScalarToVectorInPlace", addScalar },
  { "setVectorToConstant", setConstant }
};
#define NUM_KERNELS (sizeof(kernels) / sizeof(kernels[0]))

// Nanoseconds an element of one round of a kernel at a level.
static double timeKernel(size_t kernel, misc_simd_instructionSet level,
                         size_t n) {
  misc_simd_setSIMDInstructionSet(level);
  size_t reps = ELEMS_PER_ROUND / n;
  uint64_t start = nsecNow();
  for (size_t r = 0; r < reps; ++r) kernels[kernel].run(n);
  uint64_t elapsed = nsecNow() - start;
  sink_d = y[n - 1];
  return (double) elapsed / ((double) reps * (double) n);
}

int main(void) {
  misc_simd_init();
  fillInputs();

  misc_simd_instructionSet levels[] = {
    MISC_INST_C, misc_simd_getMaxSIMDInstructionSet()
  };
  size_t numLevels = levels[1] > MISC_INST_C ? 2 : 1;
  printf("# max instruction set: %s\n", instName(levels[1]));
  printf("kernel,inst,n,offset,ns_per_elem\n");

  for (size_t k = 0; k < NUM_KERNELS; ++k) {
    for (size_t s = 0; s < 2 * NUM_SIZES; ++s) {
      size_t n = sizes[s / 2], offset = s % 2;
      y = yBuffer + offset;
      double fastest[2] = { HUGE_VAL, HUGE_VAL };
      for (size_t round = 0; round < NUM_ROUNDS; ++round)
        for (size_t l = 0; l < numLevels; ++l)
          fastest[l] = fmin(fastest[l], timeKernel(k, levels[l], n));
      for (size_t l = 0; l < numLevels; ++l)
        printf("%s,%s,%zu,%zu,%.4f\n", kernels[k].name, instName(levels[l]), n,
               offset, fastest[l]);
    }
  }
  return 0;
}
