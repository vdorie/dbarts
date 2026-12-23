/* A program that looks at one status and ignores another, for the Makefile's
 * header-compiles: through the header's stubs the second must be a warning, and
 * its only one, in C and in C++. */

#define DBARTS_USE_STUBS
#include <dbarts/dbarts.h>

int changesThreads(dbarts_sampler* sampler);

int changesThreads(dbarts_sampler* sampler) {
  dbarts_sampler_setNumThreads(sampler, 2);
  if (dbarts_sampler_setVerbose(sampler, 0, 100) < 0) return 1;
  /* these two return no status */
  dbarts_apiHash();
  dbarts_lastErrorMessage();
  return 0;
}
