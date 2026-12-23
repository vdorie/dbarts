/* Compiled against the shipped dbarts.h, beside spec_append.c, which is not:
 * the two versions of a struct never meet in one file. */

#include <dbarts/dbarts.h>

#include "spec_append_released.h"
#include "standalone_consumer.h"

void readReleasedForests(struct dbarts_sampler_t* sampler, size_t numTrees,
                         size_t numTreatmentTrees) {
  const size_t unwritten = (size_t) -1;
  dbarts_forest_info forests[3];
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  for (size_t f = 0; f < 3; ++f) forests[f].numTrees = unwritten;
  info.forests = forests;
  info.forestsLength = 2;
  require(dbarts_sampler_getInfo(sampler, &info) == DBARTS_OK &&
            info.numForests == 2, "an older program reads the facts");
  require(forests[0].numTrees == numTrees &&
            forests[1].numTrees == numTreatmentTrees &&
            forests[2].numTrees == unwritten,
          "and each element at its own size, with nothing past them written");
}
