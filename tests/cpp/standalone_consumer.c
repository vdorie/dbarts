/* A C program that makes samplers, runs them and reads them through dbarts.h
 * alone, built and linked with no R: what a binding for another language is.
 * It prints the data it fitted and the draws, which standalone_draws.R compares
 * with those of the samplers R makes, and spec-append with those of a library
 * whose structs have grown. Exit code 0 on success. */

#include <dbarts/dbarts.h>

#include <string.h>

#include "standalone_consumer.h"

static void requireOK(dbarts_status status, const char* what) {
  if (status == DBARTS_OK) return;
  fprintf(stderr, "%s: %s\n", dbarts_statusString(status),
          dbarts_lastErrorMessage());
  require(0, what);
}

static void useSampler(const char* name, const problem* data,
                       const dbarts_sampler_spec* spec) {
  static double train[NUM_ROWS * NUM_SAMPLES * NUM_CHAINS];
  static double test[NUM_TEST_ROWS * NUM_SAMPLES * NUM_CHAINS];
  static double predicted[NUM_TEST_ROWS * NUM_SAMPLES * NUM_CHAINS];
  double sigma[NUM_SAMPLES * NUM_CHAINS], k[NUM_SAMPLES * NUM_CHAINS];
  double residualDf[NUM_SAMPLES * NUM_CHAINS], sigmas[NUM_CHAINS];
  dbarts_predictor_source rows =
    dbarts_dense_predictor_source(data->xTest, NUM_TEST_ROWS, NUM_COLUMNS);
  dbarts_results results = DBARTS_RESULTS_INIT;
  dbarts_forest_info forest = DBARTS_FOREST_INFO_INIT;
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  dbarts_sampler* sampler;

  requireOK(dbarts_sampler_create(spec, &sampler), "a sampler is made");
  results.train = train;
  results.test = test;
  results.sigma = sigma;
  results.k = k;
  results.residualDf = residualDf;
  requireOK(dbarts_sampler_run(sampler, NUM_BURN_IN, NUM_SAMPLES, &results),
            "it runs");
  requireOK(dbarts_sampler_predict(sampler, &rows, NULL, 0, predicted),
            "it predicts");
  requireOK(dbarts_sampler_getSigmas(sampler, sigmas), "its sigmas are read");
  info.forests = &forest;
  info.forestsLength = 1;
  requireOK(dbarts_sampler_getInfo(sampler, &info), "its facts are read");

  for (size_t c = 0; c < NUM_CHAINS; ++c)
    require(sigmas[c] == sigma[c * NUM_SAMPLES + NUM_SAMPLES - 1],
            "each chain's sigma is its last draw");
  require(info.numObservations == NUM_ROWS && info.numChains == NUM_CHAINS &&
            info.numSavedSamples == NUM_SAMPLES && info.numForests == 1 &&
            info.kIsSampled == spec->kIsDrawn && forest.numTrees == NUM_TREES,
          "the facts are what the description asked for");

  require(dbarts_sampler_setVerbose(sampler, 1, 0) == DBARTS_INVALID_ARGUMENT &&
            strncmp(dbarts_lastErrorMessage(), "dbarts_sampler_setVerbose: ",
                    27) == 0,
          "a bad argument is refused, and the message names the entry");
  requireOK(dbarts_sampler_destroy(sampler), "it is destroyed");

  printVector(name, "train", train, sizeof train / sizeof *train);
  printVector(name, "test", test, sizeof test / sizeof *test);
  printVector(name, "predicted", predicted, sizeof predicted / sizeof *test);
  printVector(name, "sigma", sigma, NUM_SAMPLES * NUM_CHAINS);
  if (info.kIsSampled) printVector(name, "k", k, NUM_SAMPLES * NUM_CHAINS);
  if (info.usesStudentResidual)
    printVector(name, "residualDf", residualDf, NUM_SAMPLES * NUM_CHAINS);
}

int main(void) {
  static problem data;
  dbarts_predictor_source x, xTest;
  dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;
  dbarts_sampler* none = NULL;

  makeProblem(&data);
  x = dbarts_dense_predictor_source(data.x, NUM_ROWS, NUM_COLUMNS);
  xTest = dbarts_dense_predictor_source(data.xTest, NUM_TEST_ROWS, NUM_COLUMNS);
  spec.x = &x;
  spec.xTest = &xTest;
  spec.y = data.y;
  spec.sigmaEstimate = 1.0;
  spec.numTrees = NUM_TREES;
  spec.numChains = NUM_CHAINS;
  spec.numThreads = 2;
  spec.keepTrees = 1;
  spec.numSamplesToStore = NUM_SAMPLES;
  spec.hasSeed = 1;
  spec.seed = SEED;
  printVector("data", "x", data.x, NUM_ROWS * NUM_COLUMNS);
  printVector("data", "xTest", data.xTest, NUM_TEST_ROWS * NUM_COLUMNS);
  printVector("data", "y", data.y, NUM_ROWS);
  printVector("data", "yBinary", data.yBinary, NUM_ROWS);

  useSampler("gaussian", &data, &spec);

  /* the sd of the fit under an inverse chi prior */
  spec.namedSd = 1.5;
  spec.kIsDrawn = 1;
  useSampler("drawnSd", &data, &spec);
  spec.namedSd = 0.0;
  spec.kIsDrawn = 0;

  spec.family = DBARTS_FAMILY_STUDENT;
  useSampler("student", &data, &spec);

  spec.family = DBARTS_FAMILY_PROBIT;
  spec.y = data.yBinary;
  spec.nodeScale = 3.0;
  spec.kIsDrawn = 1;
  useSampler("probit", &data, &spec);

  spec.family = DBARTS_FAMILY_MULTINOMIAL;
  require(dbarts_sampler_create(&spec, &none) == DBARTS_UNSUPPORTED &&
            none == NULL && *dbarts_lastErrorMessage() != '\0',
          "a family that C cannot make is refused, in words");
  return 0;
}
