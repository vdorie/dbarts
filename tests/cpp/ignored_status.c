/* For the Makefile's header-compiles, which entries' results a caller may
 * ignore through the header's stubs, in C and in C++. As it stands the program
 * ignores only those it may, and there is no warning. With IGNORE_EVERY_RESULT
 * it ignores each entry's in turn, and there is one warning for every entry that
 * returns a status but dbarts_sampler_destroy. */

#define DBARTS_USE_STUBS
#include <dbarts/dbarts.h>

int endsSampler(dbarts_sampler* sampler);

int endsSampler(dbarts_sampler* sampler) {
  if (dbarts_sampler_setVerbose(sampler, 0, 100) < 0) return 1;
  /* these two return no status */
  dbarts_apiHash();
  dbarts_lastErrorMessage();
  dbarts_sampler_destroy(sampler);
  return 0;
}

#ifdef IGNORE_EVERY_RESULT
#  define IGNORE_RESULT(ret, name, params, args) \
     void ignores_##name params; \
     void ignores_##name params { name args; }
DBARTS_C_API_LIST(IGNORE_RESULT)
#endif
