/* One arm of the C API handshake tests in test-capi.R. Each arm is its own
 * translation unit, which defines its forcing macros and HANDSHAKE_ARM and
 * then includes this file, as a consumer's own source would include dbarts.h.
 * The handshake state the stubs keep is static, so each arm has its own. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#define DBARTS_USE_STUBS
#include <dbarts/dbarts.h>

#define HANDSHAKE_PASTE_(a, b) a##_##b
#define HANDSHAKE_PASTE(a, b) HANDSHAKE_PASTE_(a, b)
#define HANDSHAKE_NAME(name) HANDSHAKE_PASTE(name, HANDSHAKE_ARM)

/* versions_<arm>: the handshake without a sampler */
SEXP HANDSHAKE_NAME(versions)(void) {
  SEXP result = PROTECT(Rf_allocVector(INTSXP, 2));
  int* v = INTEGER(result);
  v[0] = dbarts_apiMajorVersion();
  v[1] = dbarts_apiMinorVersion();
  UNPROTECT(1);
  return result;
}

/* rows_<arm>: the handshake on the way to a sampler's handle */
SEXP HANDSHAKE_NAME(rows)(SEXP ptrExpr) {
  dbarts_sampler* sampler = (dbarts_sampler*) R_ExternalPtrAddr(ptrExpr);
  if (sampler == NULL) Rf_error("consumer called on NULL sampler");
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  DBARTS_R_CHECK(dbarts_sampler_getInfo(sampler, &info));
  return Rf_ScalarInteger((int) info.numObservations);
}
