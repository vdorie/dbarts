/* What the programs of the standalone-consumer and spec-append targets share:
 * the made-up data they fit, and how they print a vector. No type of dbarts.h
 * is named here, since the two targets' files see two versions of it. */

#ifndef TESTS_CPP_STANDALONE_CONSUMER_H
#define TESTS_CPP_STANDALONE_CONSUMER_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum {
  NUM_ROWS = 60, NUM_COLUMNS = 3, NUM_TEST_ROWS = 7, NUM_CHAINS = 2,
  NUM_BURN_IN = 3, NUM_SAMPLES = 4, NUM_TREES = 12, SEED = 31
};

typedef struct {
  double x[NUM_ROWS * NUM_COLUMNS];
  double xTest[NUM_TEST_ROWS * NUM_COLUMNS];
  double y[NUM_ROWS];
  double yBinary[NUM_ROWS];
  double basis[NUM_ROWS * 2]; /* a 0/1 factor's two indicator columns */
} problem;

/* Every value is a small multiple of a power of 2, so each compiler makes the
 * same data. */
static inline double nextUniform(uint32_t* state) {
  *state = *state * 1664525u + 1013904223u;
  return (double) (*state >> 20) / 4096.0;
}

static inline void makeProblem(problem* made) {
  uint32_t state = 1;
  for (size_t i = 0; i < NUM_ROWS * NUM_COLUMNS; ++i)
    made->x[i] = nextUniform(&state);
  for (size_t i = 0; i < NUM_TEST_ROWS * NUM_COLUMNS; ++i)
    made->xTest[i] = nextUniform(&state);
  for (size_t i = 0; i < NUM_ROWS; ++i) {
    const int treated = nextUniform(&state) < 0.5;
    made->basis[i] = !treated;
    made->basis[NUM_ROWS + i] = treated;
    made->y[i] = 4.0 * made->x[i] + treated * (1.0 + made->x[NUM_ROWS + i]) +
                 nextUniform(&state) - 2.0;
    made->yBinary[i] = made->y[i] > 0.5;
  }
}

/* One line, the values in hexadecimal and so exact. */
static inline void printVector(const char* sampler, const char* name,
                               const double* values, size_t length) {
  printf("%s.%s", sampler, name);
  for (size_t i = 0; i < length; ++i) printf(" %a", values[i]);
  printf("\n");
}

static inline void require(int condition, const char* what) {
  if (condition) return;
  fprintf(stderr, "FAIL: %s\n", what);
  exit(1);
}

#endif
