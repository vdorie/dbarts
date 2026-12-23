/* Compiled against the shipped dbarts.h, beside spec_append.c, which is not:
 * the two versions of a struct never meet in one file. */

#include <dbarts/dbarts.h>

#include <string.h>

#include "spec_append_released.h"
#include "standalone_consumer.h"

void readReleasedForests(struct dbarts_sampler_t* sampler, size_t numTrees,
                         size_t numTreatmentTrees) {
  const size_t unwritten = (size_t) -1;
  dbarts_forest_info forests[3];
  /* a library with a longer struct would write into what follows this one */
  struct {
    dbarts_sampler_info info;
    size_t after;
  } read = { DBARTS_SAMPLER_INFO_INIT, unwritten };
  for (size_t f = 0; f < 3; ++f) forests[f].numTrees = unwritten;
  read.info.forests = forests;
  read.info.forestsLength = 2;
  require(dbarts_sampler_getInfo(sampler, &read.info) == DBARTS_OK &&
            read.info.numForests == 2 && read.after == unwritten,
          "an older program reads the facts it knows");
  require(forests[0].numTrees == numTrees &&
            forests[1].numTrees == numTreatmentTrees &&
            forests[2].numTrees == unwritten,
          "and each element at its own size, with nothing past them written");
}

void useReleasedStructs(struct dbarts_sampler_t* sampler) {
  enum { NUM_FITS = NUM_TEST_ROWS * NUM_SAMPLES * NUM_CHAINS };
  static problem data;
  double after = -1.0, sigma[NUM_SAMPLES * NUM_CHAINS];
  double expected[NUM_FITS], fits[NUM_FITS];
  /* a library with longer structs would take what follows these for a field */
  struct {
    dbarts_results results;
    double* after;
  } run = { DBARTS_RESULTS_INIT, NULL };
  struct {
    dbarts_predictor_source source;
    const double* after;
  } read = { DBARTS_PREDICTOR_SOURCE_INIT, NULL };

  makeProblem(&data);
  run.results.sigma = sigma;
  run.after = &after;
  require(dbarts_sampler_run(sampler, 0, NUM_SAMPLES, &run.results) ==
            DBARTS_OK && sigma[0] > 0.0 && after == -1.0,
          "an older program's results are written to their own size");
  read.source =
    dbarts_dense_predictor_source(data.xTest, NUM_TEST_ROWS, NUM_COLUMNS);
  require(dbarts_sampler_predict(sampler, &read.source, NULL, 1, expected) ==
            DBARTS_OK, "an older program's source is taken");
  read.after = data.x;
  require(dbarts_sampler_predict(sampler, &read.source, NULL, 1, fits) ==
              DBARTS_OK && memcmp(fits, expected, sizeof fits) == 0,
          "and read to its own size");
}
