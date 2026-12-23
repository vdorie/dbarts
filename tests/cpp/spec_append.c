/* A C program compiled against the dbarts.h append_spec.awk makes, whose
 * description may hold several forests. Linked with the library of that header
 * and run with no argument, it makes a sampler of two, reads its facts at both
 * element sizes and prints its draws; linked with the library of the shipped
 * header and run with "refused", it is told that its forests are not
 * understood. Either way it also runs and predicts with the structs a caller
 * hands those two calls, theirs grown and as they shipped. Exit code 0 on
 * success. */

#include <dbarts/dbarts.h>

#include <string.h>

#include "spec_append_released.h"
#include "standalone_consumer.h"

static void makeForests(dbarts_forest_spec* forests, const problem* data) {
  memset(forests, 0, 2 * sizeof *forests);
  /* each with the tree prior R gives a forest of its kind */
  forests[0].numTrees = NUM_TREES;
  forests[0].base = 0.95;
  forests[0].power = 2.0;
  forests[0].sd = 3.0;
  forests[0].amplitudeDf = 1.0;
  forests[1].numTrees = 5;
  forests[1].base = 0.25;
  forests[1].power = 3.0;
  forests[1].kind = 1; /* the levels of a factor */
  forests[1].basis = data->basis;
  forests[1].numBasisColumns = 2;
  forests[0].updateAmplitude = forests[1].updateAmplitude = 1;
}

static void useTwoForests(dbarts_sampler* sampler) {
  static double train[NUM_ROWS * NUM_SAMPLES * NUM_CHAINS];
  double sigma[NUM_SAMPLES * NUM_CHAINS];
  dbarts_results results = DBARTS_RESULTS_INIT;
  dbarts_forest_info facts[2] = { DBARTS_FOREST_INFO_INIT,
                                  DBARTS_FOREST_INFO_INIT };
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;

  results.train = train;
  results.sigma = sigma;
  require(dbarts_sampler_run(sampler, NUM_BURN_IN, NUM_SAMPLES, &results) ==
            DBARTS_OK, "the sampler of two forests runs");
  info.forests = facts;
  info.forestsLength = 2;
  require(dbarts_sampler_getInfo(sampler, &info) == DBARTS_OK &&
            info.numForests == 2 && facts[0].numTrees == NUM_TREES &&
            facts[1].numTrees == 5 && facts[0].testForestIndex == 1 &&
            facts[1].testForestIndex == 2 && info.testNumChains == NUM_CHAINS,
          "every field of the facts and of an element is written");
  readReleasedForests(sampler, NUM_TREES, 5);
  printVector("treated", "train", train, sizeof train / sizeof *train);
  printVector("treated", "sigma", sigma, NUM_SAMPLES * NUM_CHAINS);
}

/* A sampler of one forest whose description asks for nothing the shipped
 * library lacks, and a run and a prediction that do: a library without a field
 * of the results leaves it as it was, and one without a field of a source that
 * is used refuses the source. */
static void useGrownStructs(const dbarts_sampler_spec* spec,
                            const problem* data, int isRefused) {
  enum { NUM_FITS = NUM_TEST_ROWS * NUM_SAMPLES * NUM_CHAINS };
  double numDraws = -1.0, sigma[NUM_SAMPLES * NUM_CHAINS];
  double expected[NUM_FITS], fits[NUM_FITS];
  dbarts_results results = DBARTS_RESULTS_INIT;
  dbarts_predictor_source plain =
    dbarts_dense_predictor_source(data->xTest, NUM_TEST_ROWS, NUM_COLUMNS);
  dbarts_predictor_source grown =
    dbarts_dense_predictor_source(data->x, NUM_TEST_ROWS, NUM_COLUMNS);
  dbarts_sampler* sampler = NULL;
  dbarts_status status;

  require(dbarts_sampler_create(spec, &sampler) == DBARTS_OK,
          "a newer program that asks for nothing new makes a sampler");
  results.sigma = sigma;
  results.testNumDraws = &numDraws;
  require(dbarts_sampler_run(sampler, NUM_BURN_IN, NUM_SAMPLES, &results) ==
            DBARTS_OK && sigma[0] > 0.0,
          "a newer program's results are taken");
  require(numDraws == (isRefused ? -1.0 : (double) NUM_SAMPLES),
          "their last field is written by the library that knows it alone");

  require(dbarts_sampler_predict(sampler, &plain, NULL, 1, expected) ==
            DBARTS_OK, "a newer program's source is taken");
  grown.testDenseValues = data->xTest;
  status = dbarts_sampler_predict(sampler, &grown, NULL, 1, fits);
  if (isRefused)
    require(status == DBARTS_UNSUPPORTED &&
              strstr(dbarts_lastErrorMessage(),
                     "source is larger than this build knows") != NULL,
            "a library without its last field refuses a source that uses it");
  else
    require(status == DBARTS_OK && memcmp(fits, expected, sizeof fits) == 0,
            "a library with its last field reads it");
  useReleasedStructs(sampler);
  require(dbarts_sampler_destroy(sampler) == DBARTS_OK, "it is destroyed");
}

int main(int argc, char** argv) {
  static problem data;
  const int isRefused = argc > 1 && strcmp(argv[1], "refused") == 0;
  dbarts_forest_spec forests[2];
  dbarts_predictor_source x;
  dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;
  dbarts_sampler* sampler = NULL;
  dbarts_status status;

  makeProblem(&data);
  makeForests(forests, &data);
  x = dbarts_dense_predictor_source(data.x, NUM_ROWS, NUM_COLUMNS);
  spec.x = &x;
  spec.y = data.y;
  spec.sigmaEstimate = 1.0;
  spec.numChains = NUM_CHAINS;
  spec.hasSeed = 1;
  spec.seed = SEED;
  spec.keepTrees = 1;
  spec.numSamplesToStore = NUM_SAMPLES;
  useGrownStructs(&spec, &data, isRefused);
  spec.keepTrees = 0;
  spec.numSamplesToStore = 0;
  spec.numForests = 2;
  spec.forestStride = sizeof *forests;
  spec.forests = forests;

  status = dbarts_sampler_create(&spec, &sampler);
  if (isRefused) {
    char message[128];
    /* numForests' first nonzero byte, its lowest */
    snprintf(message, sizeof message,
             "dbarts_sampler_create: spec is larger than this build knows and "
             "byte 0 past its end is not zero");
    require(status == DBARTS_UNSUPPORTED && sampler == NULL &&
              strcmp(dbarts_lastErrorMessage(), message) == 0,
            "a library without the fields refuses a description that uses them");
    return 0;
  }
  if (status != DBARTS_OK) fprintf(stderr, "%s\n", dbarts_lastErrorMessage());
  require(status == DBARTS_OK, "a sampler of two forests is made");
  printVector("data", "basis", data.basis, NUM_ROWS * 2);
  useTwoForests(sampler);
  require(dbarts_sampler_destroy(sampler) == DBARTS_OK, "it is destroyed");
  return 0;
}
