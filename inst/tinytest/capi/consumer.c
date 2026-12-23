/* A minimal consumer of the flat C API (dbarts/dbarts.h), compiled by
 * test-capi.R with R CMD SHLIB against the installed package headers. It drives
 * the entry points through the header's DBARTS_USE_STUBS stubs - the supported
 * LinkingTo path, where each dbarts_sampler_* call binds to a cached
 * R_GetCCallable pointer generated inside dbarts.h - and exposes .Call wrappers
 * for the R-side assertions. One entry point is still resolved by hand as a
 * deliberate canary (see p_apiHash_raw). */

/* dbarts.h's prototype view is plain C and brings no R header with it, so a
 * consumer that speaks SEXP - as every .Call wrapper below does - includes R's
 * own headers itself, in whatever order it likes. R_NO_REMAP is this file's
 * choice, not the header's. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#define DBARTS_USE_STUBS
#include <dbarts/dbarts.h>

#include <limits.h> /* INT_MAX */
#include <math.h>   /* fabs */
#include <stdio.h>  /* snprintf */
#include <stddef.h> /* offsetof */
#include <stdlib.h> /* malloc, free */
#include <string.h> /* memcpy, memcmp, strcmp */

#include <R_ext/Rdynload.h> /* R_GetCCallable, for the raw canary below */

/* Deliberate canary: dbarts_apiHash is ALSO resolved the old way, by hand
 * through R_GetCCallable with a hand-written cast - the un-stubbed per-symbol
 * path a consumer that declines DBARTS_USE_STUBS (or a diagnostic tool) still
 * relies on. Everything else goes through the stubs, so this one raw path
 * guards that plain R_RegisterCCallable registration keeps working on its own.
 * It guards the signature token specifically because that token is the only
 * runtime signal a stale consumer binary trips while the version constants
 * stay put. */
static uint64_t (*p_apiHash_raw)(void);

static void initCanary(void) {
  if (p_apiHash_raw == NULL)
    p_apiHash_raw =
      (uint64_t (*)(void)) R_GetCCallable("dbarts", "dbarts_apiHash");
}

/* THE HANDLE: ptrExpr is the external pointer an R dbartsSampler object hands
 * out (its getPointer method), and the address inside it IS the
 * dbarts_sampler* the flat entries take. Nothing here owns it: the R object
 * does, so this file registers no finalizer and frees nothing. capi_create's
 * pointer is the exception: its sampler is this consumer's, and capi_free ends
 * it. */
static dbarts_sampler* samplerFromExpr(SEXP ptrExpr) {
  dbarts_sampler* sampler = (dbarts_sampler*) R_ExternalPtrAddr(ptrExpr);
  if (sampler == NULL) Rf_error("consumer called on NULL sampler");
  return sampler;
}

/* The status a wrapper hands R: a failure raises, except where the sampler can
 * never do what was asked, which the R side reads as DBARTS_UNSUPPORTED. */
static int settled(dbarts_status status) {
  if (status != DBARTS_UNSUPPORTED) DBARTS_R_CHECK(status);
  return (int) status;
}

/* the calling thread's message, and a status's words */
SEXP capi_last_message(void) {
  return Rf_mkString(dbarts_lastErrorMessage());
}
SEXP capi_status_string(SEXP statusExpr) {
  return Rf_mkString(dbarts_statusString(Rf_asInteger(statusExpr)));
}

/* raises status as DBARTS_R_CHECK does, whatever call left it */
SEXP capi_raise_status(SEXP statusExpr) {
  dbarts_R_raiseStatus((dbarts_status) Rf_asInteger(statusExpr));
  return R_NilValue;
}

/* the signature token as text (it does not fit an R integer), plus whether the
 * raw canary path and the stubs agree on it, plus whether the installed
 * library's token equals the one this consumer compiled against */
SEXP capi_hash(void) {
  char text[32];
  uint64_t stubbed = dbarts_apiHash();
  initCanary();
  snprintf(text, sizeof(text), "0x%016llx", (unsigned long long) stubbed);

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(result, 0, Rf_mkString(text));
  SET_VECTOR_ELT(result, 1, Rf_ScalarLogical(p_apiHash_raw() == stubbed));
  SET_VECTOR_ELT(result, 2, Rf_ScalarLogical(stubbed == DBARTS_C_API_HASH));
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("text"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("raw.agrees"));
  SET_STRING_ELT(namesExpr, 2, Rf_mkChar("matches.header"));
  Rf_setAttrib(result, R_NamesSymbol, namesExpr);
  UNPROTECT(2);
  return result;
}

/* the two version components, through the stubs; the R side checks they agree
 * with the header macros */
SEXP capi_versions(void) {
  SEXP result = PROTECT(Rf_allocVector(INTSXP, 2));
  int* v = INTEGER(result);
  v[0] = dbarts_apiMajorVersion();
  v[1] = dbarts_apiMinorVersion();
  UNPROTECT(1);
  return result;
}

/* An R-built dbarts_predictor_source: the list's elements map onto the
 * struct's members one for one, so the R side can hand the entries a dense
 * block, a CSC triple, a mixed map, or a deliberately malformed argument. The
 * source borrows every array from the list, which stays protected by the
 * caller for the duration of the entry-point call. */
static SEXP getElement(SEXP list, const char* name) {
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  if (Rf_isNull(names)) return R_NilValue;
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i)
    if (strcmp(CHAR(STRING_ELT(names, i)), name) == 0)
      return VECTOR_ELT(list, i);
  return R_NilValue;
}

static dbarts_predictor_source sourceFromList(SEXP spec) {
  dbarts_predictor_source source = DBARTS_PREDICTOR_SOURCE_INIT;
  SEXP element;

  /* a caller who skips DBARTS_PREDICTOR_SOURCE_INIT leaves structSize 0 */
  element = getElement(spec, "structSize");
  if (!Rf_isNull(element))
    source.structSize = (size_t) Rf_asInteger(element);

  source.numRows = (size_t) Rf_asInteger(getElement(spec, "numRows"));
  source.numColumns = (size_t) Rf_asInteger(getElement(spec, "numColumns"));

  element = getElement(spec, "dense");
  if (!Rf_isNull(element)) source.denseValues = REAL(element);

  element = getElement(spec, "cscColumnPointers");
  if (!Rf_isNull(element)) {
    source.numCscColumns = (size_t) (Rf_xlength(element) - 1);
    source.cscColumnPointers = INTEGER(element);
    source.cscRowIndices = INTEGER(getElement(spec, "cscRowIndices"));
    source.cscValues = REAL(getElement(spec, "cscValues"));
  }
  /* a caller may declare fewer CSC columns than its pointer array carries,
   * which is how the out-of-range decode is driven */
  element = getElement(spec, "numCscColumns");
  if (!Rf_isNull(element))
    source.numCscColumns = (size_t) Rf_asInteger(element);

  element = getElement(spec, "columnSources");
  if (!Rf_isNull(element)) source.columnSources = (const int32_t*) INTEGER(element);
  element = getElement(spec, "columnTypes");
  if (!Rf_isNull(element)) source.columnTypes = (const int32_t*) INTEGER(element);
  element = getElement(spec, "categoryCounts");
  if (!Rf_isNull(element))
    source.categoryCounts = (const uint32_t*) INTEGER(element);
  element = getElement(spec, "referenceCodes");
  if (!Rf_isNull(element))
    source.referenceCodes = (const int32_t*) INTEGER(element);
  /* the code channel and its declared width, which a caller may understate to
   * drive the out-of-range refusal exactly as numCscColumns does */
  element = getElement(spec, "denseCodes");
  if (!Rf_isNull(element)) {
    source.denseCodes = (const int32_t*) INTEGER(element);
    source.numDenseCodeColumns =
      (size_t) (Rf_xlength(element) / (R_xlen_t) source.numRows);
  }
  element = getElement(spec, "numDenseCodeColumns");
  if (!Rf_isNull(element))
    source.numDenseCodeColumns = (size_t) Rf_asInteger(element);
  element = getElement(spec, "denseChannels");
  if (!Rf_isNull(element))
    source.denseChannels = (const int32_t*) INTEGER(element);
  return source;
}

/* The members of a dbarts_sampler_spec an R list may name, with how each is
 * read; a pointer member borrows its vector from the list. */
typedef enum { SPEC_INT, SPEC_SIZE, SPEC_UINT32, SPEC_DOUBLE, SPEC_VECTOR }
  specKind;
#define SPEC_MEMBER(name, kind) { #name, offsetof(dbarts_sampler_spec, name), kind }
static const struct {
  const char* name;
  size_t offset;
  specKind kind;
} specMembers[] = {
  SPEC_MEMBER(structSize, SPEC_SIZE),
  SPEC_MEMBER(y, SPEC_VECTOR),
  SPEC_MEMBER(trials, SPEC_VECTOR),
  SPEC_MEMBER(weights, SPEC_VECTOR),
  SPEC_MEMBER(weightsType, SPEC_INT),
  SPEC_MEMBER(offset, SPEC_VECTOR),
  SPEC_MEMBER(survivalStatus, SPEC_VECTOR),
  SPEC_MEMBER(testOffset, SPEC_VECTOR),
  SPEC_MEMBER(family, SPEC_INT),
  SPEC_MEMBER(sigmaEstimate, SPEC_DOUBLE),
  SPEC_MEMBER(residualDf, SPEC_DOUBLE),
  SPEC_MEMBER(numCategories, SPEC_SIZE),
  SPEC_MEMBER(shape, SPEC_DOUBLE),
  SPEC_MEMBER(nodeScale, SPEC_DOUBLE),
  SPEC_MEMBER(kIsDrawn, SPEC_INT),
  SPEC_MEMBER(kPriorScale, SPEC_DOUBLE),
  SPEC_MEMBER(numTrees, SPEC_SIZE),
  SPEC_MEMBER(useDart, SPEC_INT),
  SPEC_MEMBER(numChains, SPEC_SIZE),
  SPEC_MEMBER(numThreads, SPEC_SIZE),
  SPEC_MEMBER(keepTrees, SPEC_INT),
  SPEC_MEMBER(numSamplesToStore, SPEC_SIZE),
  SPEC_MEMBER(hasSeed, SPEC_INT),
  SPEC_MEMBER(seed, SPEC_UINT32),
  SPEC_MEMBER(chainSeeds, SPEC_VECTOR)
};

static void fillSpec(dbarts_sampler_spec* spec, SEXP list) {
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i) {
    const char* name = CHAR(STRING_ELT(names, i));
    SEXP value = VECTOR_ELT(list, i);
    size_t m = 0, numMembers = sizeof(specMembers) / sizeof(specMembers[0]);
    if (strcmp(name, "x") == 0 || strcmp(name, "xTest") == 0) continue;
    while (m < numMembers && strcmp(name, specMembers[m].name) != 0) ++m;
    if (m == numMembers) Rf_error("capi_create reads no member '%s'", name);
    char* member = (char*) spec + specMembers[m].offset;
    switch (specMembers[m].kind) {
    case SPEC_INT: *(int*) member = Rf_asInteger(value); break;
    case SPEC_SIZE: *(size_t*) member = (size_t) Rf_asInteger(value); break;
    case SPEC_UINT32: *(uint32_t*) member = (uint32_t) Rf_asInteger(value); break;
    case SPEC_DOUBLE: *(double*) member = Rf_asReal(value); break;
    case SPEC_VECTOR:
      if (TYPEOF(value) == INTSXP)
        *(const uint32_t**) member = (const uint32_t*) INTEGER(value);
      else
        *(const double**) member = REAL(value);
      break;
    }
  }
}

/* A sampler made here, with no R object behind it: the list's members over the
 * initializer, the macro's or the entry's. A failure raises, having written NULL
 * over the handle. */
SEXP capi_create(SEXP listExpr, SEXP useEntryExpr) {
  dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;
  dbarts_predictor_source x, xTest;
  dbarts_sampler* sampler = (dbarts_sampler*) &spec;
  dbarts_status status;
  SEXP element;

  if (Rf_asLogical(useEntryExpr))
    DBARTS_R_CHECK(dbarts_sampler_spec_init(&spec, sizeof(spec)));
  element = getElement(listExpr, "x");
  if (!Rf_isNull(element)) {
    x = sourceFromList(element);
    spec.x = &x;
  }
  element = getElement(listExpr, "xTest");
  if (!Rf_isNull(element)) {
    xTest = sourceFromList(element);
    spec.xTest = &xTest;
  }
  fillSpec(&spec, listExpr);
  status = dbarts_sampler_create(&spec, &sampler);
  if (status != DBARTS_OK && sampler != NULL)
    Rf_error("a failed creation left a handle");
  DBARTS_R_CHECK(status);
  return R_MakeExternalPtr(sampler, R_NilValue, R_NilValue);
}

SEXP capi_free(SEXP ptrExpr) {
  DBARTS_R_CHECK(dbarts_sampler_destroy(samplerFromExpr(ptrExpr)));
  R_ClearExternalPtr(ptrExpr);
  return R_NilValue;
}

/* every dbarts_family value, in header order, so the R side can check that
 * this consumer's compiled-in numbering agrees with the installed header's */
SEXP capi_family_constants(void) {
  static const char* const names[9] = {
    "auto", "gaussian", "probit", "logistic", "aft",
    "ordinal", "nbinom", "student", "multinomial"
  };
  int values[9] = {
    DBARTS_FAMILY_AUTO, DBARTS_FAMILY_GAUSSIAN, DBARTS_FAMILY_PROBIT,
    DBARTS_FAMILY_LOGISTIC, DBARTS_FAMILY_AFT, DBARTS_FAMILY_ORDINAL,
    DBARTS_FAMILY_NBINOM, DBARTS_FAMILY_STUDENT, DBARTS_FAMILY_MULTINOMIAL
  };
  SEXP result = PROTECT(Rf_allocVector(INTSXP, 9));
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 9));
  for (int i = 0; i < 9; ++i) {
    INTEGER(result)[i] = values[i];
    SET_STRING_ELT(namesExpr, i, Rf_mkChar(names[i]));
  }
  Rf_setAttrib(result, R_NamesSymbol, namesExpr);
  UNPROTECT(2);
  return result;
}

/* the sampler's facts, no forest's among them */
static dbarts_sampler_info infoOf(const dbarts_sampler* sampler) {
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  DBARTS_R_CHECK(dbarts_sampler_getInfo(sampler, &info));
  return info;
}

/* those an R list names, the numbers of trees in forests' */
static SEXP infoList(const dbarts_sampler_info* info,
                     const dbarts_forest_info* forests) {
  const char* names[] = {
    "numObservations", "numPredictors", "numTestObservations", "numChains",
    "numForests", "numSavedSamples", "numFittedValuesPerObservation",
    "numVariableCountForests", "family", "kIsSampled", "usesDart",
    "usesVarianceForest", "usesStudentResidual", "numTrees", ""
  };
  const int values[] = {
    (int) info->numObservations, (int) info->numPredictors,
    (int) info->numTestObservations, (int) info->numChains,
    (int) info->numForests, (int) info->numSavedSamples,
    (int) info->numFittedValuesPerObservation,
    (int) info->numVariableCountForests, info->family, info->kIsSampled,
    info->usesDart, info->usesVarianceForest, info->usesStudentResidual
  };
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SEXP numTrees = Rf_allocVector(INTSXP, (R_xlen_t) info->numForests);
  SET_VECTOR_ELT(result, 13, numTrees);
  for (size_t f = 0; f < info->numForests; ++f)
    INTEGER(numTrees)[f] = (int) forests[f].numTrees;
  for (int i = 0; i < 13; ++i)
    SET_VECTOR_ELT(result, i, Rf_ScalarInteger(values[i]));
  UNPROTECT(1);
  return result;
}

#define CAPI_INFO_FORESTS 8

/* every fact, the forests' read in the same call */
SEXP capi_info(SEXP ptrExpr) {
  dbarts_forest_info forests[CAPI_INFO_FORESTS];
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  memset(forests, 0, sizeof(forests));
  info.forests = forests;
  info.forestsLength = CAPI_INFO_FORESTS;
  DBARTS_R_CHECK(dbarts_sampler_getInfo(samplerFromExpr(ptrExpr), &info));
  if (info.numForests > CAPI_INFO_FORESTS)
    Rf_error("capi_info: past this consumer's forest cap");
  return infoList(&info, forests);
}

/* What a read wrote, byte by byte. The struct, given structSize, and an array
 * of numSlots elements of forestStride bytes start as 0xa5 but for the caller's
 * four fields. initializer: 0 the macro's values, 1 dbarts_sampler_info_init's,
 * forestStride NULL leaving the stride either gave. The result is the status,
 * the first struct byte past the caller's fields that changed and the last,
 * counted from 0 and NA for none, and for each slot its first size_t and
 * whether its later bytes are as they were. */
SEXP capi_info_bytes(SEXP ptrExpr, SEXP initializerExpr, SEXP structSizeExpr,
                     SEXP forestsLengthExpr, SEXP forestStrideExpr,
                     SEXP numSlotsExpr) {
  const char* names[] = { "status", "written", "numTrees", "tail.intact", "" };
  const size_t head = offsetof(dbarts_sampler_info, numObservations);
  const size_t numSlots = (size_t) Rf_asInteger(numSlotsExpr);
  dbarts_sampler_info info;
  unsigned char before[sizeof(dbarts_sampler_info)];
  unsigned char slots[256];
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SEXP written = Rf_allocVector(INTSXP, 2), numTrees, intact;
  int fromEntry = Rf_asInteger(initializerExpr) == 1;
  size_t stride;

  SET_VECTOR_ELT(result, 1, written);
  numTrees = Rf_allocVector(REALSXP, (R_xlen_t) numSlots);
  SET_VECTOR_ELT(result, 2, numTrees);
  intact = Rf_allocVector(LGLSXP, (R_xlen_t) numSlots);
  SET_VECTOR_ELT(result, 3, intact);

  memset(&info, 0xa5, sizeof(info));
  if (fromEntry) {
    DBARTS_R_CHECK(dbarts_sampler_info_init(&info, sizeof(info)));
  } else {
    dbarts_sampler_info initial = DBARTS_SAMPLER_INFO_INIT;
    info = initial;
  }
  memset((unsigned char*) &info + head, 0xa5, sizeof(info) - head);
  if (!Rf_isNull(structSizeExpr))
    info.structSize = (size_t) Rf_asInteger(structSizeExpr);
  if (!Rf_isNull(forestStrideExpr))
    info.forestStride = (size_t) Rf_asInteger(forestStrideExpr);
  info.forestsLength = (size_t) Rf_asInteger(forestsLengthExpr);
  stride = info.forestStride > 0 ? info.forestStride : sizeof(size_t);
  if (numSlots * stride + sizeof(size_t) > sizeof(slots))
    Rf_error("capi_info_bytes: past this consumer's byte cap");
  memset(slots, 0xa5, sizeof(slots));
  info.forests = numSlots > 0 ? (dbarts_forest_info*) slots : NULL;
  memcpy(before, &info, sizeof(info));

  SET_VECTOR_ELT(result, 0,
                 Rf_ScalarInteger((int) dbarts_sampler_getInfo(
                   samplerFromExpr(ptrExpr), &info)));
  if (memcmp(before, &info, head) != 0)
    Rf_error("capi_info_bytes: a caller's field was written");
  INTEGER(written)[0] = INTEGER(written)[1] = NA_INTEGER;
  for (size_t b = head; b < sizeof(info); ++b) {
    if (((unsigned char*) &info)[b] == before[b]) continue;
    if (INTEGER(written)[0] == NA_INTEGER) INTEGER(written)[0] = (int) b;
    INTEGER(written)[1] = (int) b;
  }
  for (size_t f = 0; f < numSlots; ++f) {
    size_t trees;
    memcpy(&trees, slots + f * stride, sizeof(trees));
    REAL(numTrees)[f] = trees > 100000 ? NA_REAL : (double) trees;
    LOGICAL(intact)[f] = TRUE;
    for (size_t b = f * stride + sizeof(size_t); b < (f + 1) * stride; ++b)
      if (slots[b] != 0xa5) LOGICAL(intact)[f] = FALSE;
  }
  for (size_t b = numSlots * stride; b < sizeof(slots); ++b)
    if (slots[b] != 0xa5) Rf_error("capi_info_bytes: written past the array");
  UNPROTECT(1);
  return result;
}

/* the sizes a caller states, for the arms that shrink and grow them */
SEXP capi_info_sizes(void) {
  const char* names[] = { "info", "forest", "last.end", "usesDart.end", "" };
  const size_t sizes[] = {
    sizeof(dbarts_sampler_info), sizeof(dbarts_forest_info),
    offsetof(dbarts_sampler_info, usesStudentResidual) + sizeof(int),
    offsetof(dbarts_sampler_info, usesDart) + sizeof(int)
  };
  SEXP result = PROTECT(Rf_mkNamed(INTSXP, names));
  for (int i = 0; i < 4; ++i) INTEGER(result)[i] = (int) sizes[i];
  UNPROTECT(1);
  return result;
}

SEXP capi_sample_trees_from_prior(SEXP ptrExpr) {
  DBARTS_R_CHECK(dbarts_sampler_sampleTreesFromPrior(samplerFromExpr(ptrExpr)));
  return R_NilValue;
}

/* run with caller-owned buffers; keepTrain/keepTest exercise the
 * null-means-skip contract */
SEXP capi_run(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr,
              SEXP keepTrainExpr, SEXP keepTestExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  int keepTrain = Rf_asLogical(keepTrainExpr) == TRUE;
  int keepTest = Rf_asLogical(keepTestExpr) == TRUE;

  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t p = info.numPredictors;
  size_t nTest = info.numTestObservations;
  size_t chains = info.numChains;

  SEXP sigmaExpr = PROTECT(
    Rf_allocVector(REALSXP, (R_xlen_t) (numSamples * chains)));
  SEXP trainExpr = keepTrain
    ? PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) (n * numSamples * chains)))
    : PROTECT(R_NilValue);
  SEXP testExpr = keepTest && nTest > 0
    ? PROTECT(
        Rf_allocVector(REALSXP, (R_xlen_t) (nTest * numSamples * chains)))
    : PROTECT(R_NilValue);
  SEXP varcountExpr = PROTECT(
    Rf_allocVector(INTSXP, (R_xlen_t) (p * numSamples * chains)));

  uint32_t* varcount =
    (uint32_t*) R_alloc(p * numSamples * chains, sizeof(uint32_t));

  dbarts_results results = DBARTS_RESULTS_INIT;
  results.sigma = REAL(sigmaExpr);
  results.train = keepTrain ? REAL(trainExpr) : NULL;
  results.test = keepTest && nTest > 0 ? REAL(testExpr) : NULL;
  results.varcount = varcount;
  results.k = NULL;
  results.varprobs = NULL;

  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &results));

  int* varcountOut = INTEGER(varcountExpr);
  for (size_t i = 0; i < p * numSamples * chains; ++i)
    varcountOut[i] = (int) varcount[i];

  SEXP resultExpr = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(resultExpr, 0, sigmaExpr);
  SET_VECTOR_ELT(resultExpr, 1, trainExpr);
  SET_VECTOR_ELT(resultExpr, 2, testExpr);
  SET_VECTOR_ELT(resultExpr, 3, varcountExpr);
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("sigma"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("train"));
  SET_STRING_ELT(namesExpr, 2, Rf_mkChar("test"));
  SET_STRING_ELT(namesExpr, 3, Rf_mkChar("varcount"));
  Rf_setAttrib(resultExpr, R_NamesSymbol, namesExpr);

  UNPROTECT(6);
  return resultExpr;
}

/* ------------------------------------------------------------------------
 * Canaried buffers. Every buffer is a body of the size the header documents,
 * sized from the F (fitted values per observation) and V (split-count sets per
 * draw) the R side hands in - never from the accessors, so a wrong accessor
 * cannot also size the buffer that would expose it - plus a tail tailFactor
 * bodies long. Body and tail start as a canary distinct from anything the
 * library writes: a quiet NaN with payload 0x7FF8DEADBEEF0001 for doubles, and
 * 0xDEADBEEF for the split counts. tailFactor 0 mallocs each body at exactly
 * its size, which is the AddressSanitizer case: a write past the body is a
 * heap-buffer-overflow there, not a canary hit.
 * ------------------------------------------------------------------------ */

static dbarts_predictor_source denseSource(SEXP xExpr);

static const uint64_t capi_canaryBits = 0x7FF8DEADBEEF0001ULL;
static const uint32_t capi_canaryCount = 0xDEADBEEFU;

typedef struct {
  void* data;
  size_t body;      /* elements the header documents */
  size_t total;     /* body plus tail */
  size_t width;     /* sizeof an element: 8 or 4 */
} capi_canaried;

static void capi_canaryFree(SEXP owner) {
  free(R_ExternalPtrAddr(owner));
  R_ClearExternalPtr(owner);
}

/* The body is malloc'd, not R_alloc'd, so tailFactor 0 is an exact-size heap
 * block. An external pointer owns it, so a run or predict that raises frees it
 * at the next collection (or at exit) rather than leaking it; the caller
 * protects the returned owner and frees early with capi_canaryFree. */
static SEXP capi_canaryFill(capi_canaried* buffer, size_t body,
                            size_t tailFactor, size_t width) {
  size_t i;
  SEXP owner = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(owner, capi_canaryFree, TRUE);
  buffer->body = body;
  buffer->total = body + body * tailFactor;
  buffer->width = width;
  /* at least one byte, so a zero-length body is still a distinct pointer */
  buffer->data = malloc(buffer->total > 0 ? buffer->total * width : 1);
  if (buffer->data == NULL) Rf_error("capi consumer: out of memory");
  R_SetExternalPtrAddr(owner, buffer->data);
  for (i = 0; i < buffer->total; ++i) {
    if (width == sizeof(uint64_t))
      memcpy((char*) buffer->data + i * width, &capi_canaryBits, width);
    else
      memcpy((char*) buffer->data + i * width, &capi_canaryCount, width);
  }
  UNPROTECT(1);
  return owner;
}

static int capi_isCanary(const capi_canaried* buffer, size_t i) {
  const char* at = (const char*) buffer->data + i * buffer->width;
  return buffer->width == sizeof(uint64_t)
    ? memcmp(at, &capi_canaryBits, sizeof(uint64_t)) == 0
    : memcmp(at, &capi_canaryCount, sizeof(uint32_t)) == 0;
}

/* one channel's report: the body as R reads it, whether the tail is intact,
 * whether the body is untouched or fully written, and (doubles) whether every
 * body word is bitwise the quiet NaN std::numeric_limits gives */
static SEXP capi_canaryReport(const capi_canaried* buffer) {
  const char* names[] = { "body", "tail.intact", "body.untouched",
                          "body.written", "all.quiet.nan", "" };
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SEXP body;
  size_t i;
  int tailIntact = 1, untouched = 1, written = 1, quietNaN = 1;
  const uint64_t quietNaNBits = 0x7FF8000000000000ULL;
  for (i = buffer->body; i < buffer->total; ++i)
    if (!capi_isCanary(buffer, i)) tailIntact = 0;
  for (i = 0; i < buffer->body; ++i) {
    if (capi_isCanary(buffer, i)) written = 0; else untouched = 0;
    if (buffer->width == sizeof(uint64_t) &&
        memcmp((const char*) buffer->data + i * sizeof(uint64_t),
               &quietNaNBits, sizeof(uint64_t)) != 0)
      quietNaN = 0;
  }
  if (buffer->width == sizeof(uint64_t)) {
    body = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) buffer->body));
    if (buffer->body > 0)
      memcpy(REAL(body), buffer->data, buffer->body * sizeof(double));
  } else {
    body = PROTECT(Rf_allocVector(INTSXP, (R_xlen_t) buffer->body));
    for (i = 0; i < buffer->body; ++i) {
      uint32_t count = ((const uint32_t*) buffer->data)[i];
      INTEGER(body)[i] = count > (uint32_t) INT_MAX ? NA_INTEGER : (int) count;
    }
    quietNaN = 0;
  }
  SET_VECTOR_ELT(result, 0, body);
  SET_VECTOR_ELT(result, 1, Rf_ScalarLogical(tailIntact));
  SET_VECTOR_ELT(result, 2, Rf_ScalarLogical(buffer->body > 0 && untouched));
  SET_VECTOR_ELT(result, 3, Rf_ScalarLogical(buffer->body > 0 && written));
  SET_VECTOR_ELT(result, 4, Rf_ScalarLogical(buffer->body > 0 && quietNaN));
  UNPROTECT(2);
  return result;
}

/* a run passing all nine dbarts_results pointers, each canaried */
SEXP capi_run_canaried(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr,
                       SEXP fExpr, SEXP vExpr, SEXP tailFactorExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t S = (size_t) Rf_asInteger(numSamplesExpr);
  size_t F = (size_t) Rf_asInteger(fExpr);
  size_t V = (size_t) Rf_asInteger(vExpr);
  size_t tail = (size_t) Rf_asInteger(tailFactorExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t p = info.numPredictors;
  size_t nTest = info.numTestObservations;
  size_t C = info.numChains;
  const char* names[] = { "sigma", "train", "test", "varcount", "k",
                          "varprobs", "logLikelihood", "shape",
                          "residualDf", "" };
  const size_t bodies[9] = { S * C, n * F * S * C, nTest * F * S * C,
                             p * V * S * C, S * C, p * S * C, n * S * C,
                             S * C, S * C };
  capi_canaried buffers[9];
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP owners = PROTECT(Rf_allocVector(VECSXP, 9));
  SEXP result;
  int i;

  for (i = 0; i < 9; ++i)
    SET_VECTOR_ELT(owners, i,
                   capi_canaryFill(&buffers[i], bodies[i], tail,
                                   i == 3 ? sizeof(uint32_t) : sizeof(double)));
  results.sigma = (double*) buffers[0].data;
  results.train = (double*) buffers[1].data;
  results.test = (double*) buffers[2].data;
  results.varcount = (uint32_t*) buffers[3].data;
  results.k = (double*) buffers[4].data;
  results.varprobs = (double*) buffers[5].data;
  results.logLikelihood = (double*) buffers[6].data;
  results.shape = (double*) buffers[7].data;
  results.residualDf = (double*) buffers[8].data;

  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, S, &results));

  result = PROTECT(Rf_mkNamed(VECSXP, names));
  for (i = 0; i < 9; ++i) {
    SET_VECTOR_ELT(result, i, capi_canaryReport(&buffers[i]));
    capi_canaryFree(VECTOR_ELT(owners, i));
  }
  UNPROTECT(2);
  return result;
}

/* a canaried predict: out is numRows x F x S' x numChains, S' the saved draw
 * count or 1, and offsetExpr (NULL or a double vector) passes through as is */
SEXP capi_predict_canaried(SEXP ptrExpr, SEXP xTestExpr, SEXP offsetExpr,
                           SEXP fExpr, SEXP tailFactorExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  dbarts_predictor_source source = denseSource(xTestExpr);
  size_t F = (size_t) Rf_asInteger(fExpr);
  size_t tail = (size_t) Rf_asInteger(tailFactorExpr);
  size_t saved = infoOf(sampler).numSavedSamples;
  size_t numSamples = saved > 0 ? saved : 1;
  const char* names[] = { "status", "out", "" };
  capi_canaried out;
  SEXP owner, result;
  int status;

  owner = PROTECT(capi_canaryFill(&out,
                                  source.numRows * F * numSamples *
                                    infoOf(sampler).numChains,
                                  tail, sizeof(double)));
  status = settled(
    dbarts_sampler_predict(sampler, &source,
                           Rf_isNull(offsetExpr) ? NULL : REAL(offsetExpr), 0,
                           (double*) out.data));
  result = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(result, 0, Rf_ScalarInteger(status));
  SET_VECTOR_ELT(result, 1, capi_canaryReport(&out));
  capi_canaryFree(owner);
  UNPROTECT(2);
  return result;
}

/* a run with no result buffers at all: the sweeps run and the chains
 * advance, which is what the interrupt and slow-count arms drive. The run's
 * status comes back, a deliberate stop's among them. */
SEXP capi_run_plain(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr) {
  return Rf_ScalarInteger(settled(
    dbarts_sampler_run(samplerFromExpr(ptrExpr),
                       (size_t) Rf_asInteger(numBurnInExpr),
                       (size_t) Rf_asInteger(numSamplesExpr), NULL)));
}

/* the write-guard canary: simulate an OLD, smaller caller by pinning
 * structSize to the offset of `test`, so only sigma and train are present-by-
 * size. Every field past that boundary is set to a poisoned pointer; the
 * gaussian sampler would produce varcount (and test), so a guard that wrote
 * through those slots by size-blindly trusting the pointers would dereference
 * the poison and crash. Returns TRUE iff the run completed (guard skipped the
 * out-of-bounds fields) with sigma still filled. */
SEXP capi_run_guard(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t chains = info.numChains;

  double* sigma = (double*) R_alloc(numSamples * chains, sizeof(double));
  double* train = (double*) R_alloc(n * numSamples * chains, sizeof(double));
  double* poison = (double*) (uintptr_t) 0x1;

  dbarts_results results = {0};
  results.structSize = offsetof(dbarts_results, test);
  results.sigma = sigma;
  results.train = train;
  results.test = poison;
  results.varcount = (uint32_t*) poison;
  results.k = poison;
  results.varprobs = poison;

  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &results));

  int ok = 1;
  for (size_t i = 0; i < numSamples * chains; ++i)
    if (!(sigma[i] > 0.0) || sigma[i] != sigma[i]) ok = 0;
  return Rf_ScalarLogical(ok);
}

/* the zero-structSize guard: a caller that value-inits dbarts_results but
 * forgets to set structSize (rather than using DBARTS_RESULTS_INIT) must be
 * rejected outright - never silently handed an all-skip no-op with an
 * uninitialized buffer. The run fails, which reaches R as an error; reaching
 * the return would mean the guard failed to fire. */
SEXP capi_run_zero_structsize(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t chains = info.numChains;

  double* sigma = (double*) R_alloc(numSamples * chains, sizeof(double));
  double* train = (double*) R_alloc(n * numSamples * chains, sizeof(double));

  dbarts_results results = {0}; /* structSize deliberately left 0 */
  results.sigma = sigma;
  results.train = train;

  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &results));
  return Rf_ScalarLogical(1); /* unreachable: the guard must have errored */
}

/* runs with the logLikelihood channel set alongside sigma and train, and
 * returns all three, so the R side can check the per-draw log-likelihood
 * against a density recomputed on the same sigma/train draws */
SEXP capi_run_loglik(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t chains = info.numChains;

  SEXP sigmaExpr = PROTECT(
    Rf_allocVector(REALSXP, (R_xlen_t) (numSamples * chains)));
  SEXP trainExpr = PROTECT(
    Rf_allocVector(REALSXP, (R_xlen_t) (n * numSamples * chains)));
  SEXP loglikExpr = PROTECT(
    Rf_allocVector(REALSXP, (R_xlen_t) (n * numSamples * chains)));

  dbarts_results results = DBARTS_RESULTS_INIT;
  results.sigma = REAL(sigmaExpr);
  results.train = REAL(trainExpr);
  results.logLikelihood = REAL(loglikExpr);

  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &results));

  SEXP resultExpr = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(resultExpr, 0, sigmaExpr);
  SET_VECTOR_ELT(resultExpr, 1, trainExpr);
  SET_VECTOR_ELT(resultExpr, 2, loglikExpr);
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("sigma"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("train"));
  SET_STRING_ELT(namesExpr, 2, Rf_mkChar("loglik"));
  Rf_setAttrib(resultExpr, R_NamesSymbol, namesExpr);

  UNPROTECT(5);
  return resultExpr;
}

/* every dbarts_status value by name, in header order, as this consumer
 * compiled them in */
SEXP capi_status_constants(void) {
#define CAPI_STATUS_NAME(name, value, words) #name,
#define CAPI_STATUS_VALUE(name, value, words) (int) name,
  const char* names[] = { DBARTS_STATUS_LIST(CAPI_STATUS_NAME) "" };
  const int values[] = { DBARTS_STATUS_LIST(CAPI_STATUS_VALUE) 0 };
#undef CAPI_STATUS_VALUE
#undef CAPI_STATUS_NAME
  SEXP result = PROTECT(Rf_mkNamed(INTSXP, names));
  memcpy(INTEGER(result), values,
         (size_t) Rf_xlength(result) * sizeof(int));
  UNPROTECT(1);
  return result;
}

/* the conditioning setters' statuses, which the R side reads as integers: 0
 * on a mutation, 1 on one that kept the scale it was asked to re-derive, and -1
 * where the sampler carries no such channel at all and nothing was touched */
SEXP capi_set_response(SEXP ptrExpr, SEXP yExpr, SEXP updateScaleExpr) {
  return Rf_ScalarInteger(settled(
    dbarts_sampler_setResponse(samplerFromExpr(ptrExpr), REAL(yExpr),
                               Rf_asLogical(updateScaleExpr) == TRUE)));
}

/* prints the first tree of the first chain of the named forest, exercising the
 * entry point; the R side captures the console output. useLiveTrees forwards
 * unchanged: the saved-sample count only matters when it is FALSE. */
SEXP capi_print_trees(SEXP ptrExpr, SEXP useLiveTreesExpr, SEXP forestExpr) {
  size_t chainIndex = 0, treeIndex = 0, sampleIndex = 0;
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  int useLiveTrees = Rf_asLogical(useLiveTreesExpr) == TRUE;
  size_t numSamples =
    !useLiveTrees && infoOf(sampler).numSavedSamples > 0 ? 1 : 0;
  DBARTS_R_CHECK(
    dbarts_sampler_printTrees(sampler, (size_t) Rf_asInteger(forestExpr),
                              &chainIndex, 1, &sampleIndex, numSamples,
                              &treeIndex, 1, useLiveTrees));
  return R_NilValue;
}

/* printEvery gets its own entrance: the run-control setter below always hands
 * over a legal one, so the entry point's refusal at 0 is otherwise unreachable
 * from here */
SEXP capi_set_verbose(SEXP ptrExpr, SEXP verboseExpr, SEXP printEveryExpr) {
  DBARTS_R_CHECK(
    dbarts_sampler_setVerbose(samplerFromExpr(ptrExpr),
                              Rf_asLogical(verboseExpr) == TRUE,
                              (size_t) Rf_asInteger(printEveryExpr)));
  return R_NilValue;
}

SEXP capi_set_run_controls(SEXP ptrExpr, SEXP numThreadsExpr,
                           SEXP verboseExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  DBARTS_R_CHECK(
    dbarts_sampler_setNumThreads(sampler,
                                 (size_t) Rf_asInteger(numThreadsExpr)));
  DBARTS_R_CHECK(
    dbarts_sampler_setVerbose(sampler, Rf_asLogical(verboseExpr) == TRUE, 100));
  return R_NilValue;
}

SEXP capi_set_offset(SEXP ptrExpr, SEXP offsetExpr, SEXP updateScaleExpr) {
  return Rf_ScalarInteger(settled(
    dbarts_sampler_setOffset(samplerFromExpr(ptrExpr),
                             Rf_isNull(offsetExpr) ? NULL : REAL(offsetExpr),
                             Rf_asLogical(updateScaleExpr) == TRUE)));
}

SEXP capi_set_sigma(SEXP ptrExpr, SEXP sigmaExpr) {
  return Rf_ScalarInteger(settled(
    dbarts_sampler_setSigma(samplerFromExpr(ptrExpr), Rf_asReal(sigmaExpr))));
}

/* the same through DBARTS_R_CHECK alone, so UNSUPPORTED raises too */
SEXP capi_check_sigma(SEXP ptrExpr, SEXP sigmaExpr) {
  DBARTS_R_CHECK(
    dbarts_sampler_setSigma(samplerFromExpr(ptrExpr), Rf_asReal(sigmaExpr)));
  return R_NilValue;
}

/* each chain's sd, or NULL where the sampler has none to report, having checked
 * that the buffer was then left alone */
SEXP capi_get_sigmas(SEXP ptrExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numChains = infoOf(sampler).numChains;
  SEXP result = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) numChains));
  for (size_t c = 0; c < numChains; ++c) REAL(result)[c] = -1.0;
  if (settled(dbarts_sampler_getSigmas(sampler, REAL(result))) != DBARTS_OK) {
    for (size_t c = 0; c < numChains; ++c)
      if (REAL(result)[c] != -1.0) Rf_error("a refused read wrote a value");
    result = R_NilValue;
  }
  UNPROTECT(1);
  return result;
}

SEXP capi_get_latents(SEXP ptrExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t length =
    infoOf(sampler).numObservations * infoOf(sampler).numChains;
  SEXP result = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) length));
  int status = settled(dbarts_sampler_getLatents(sampler, REAL(result)));
  UNPROTECT(1);
  return status == DBARTS_OK ? result : R_NilValue;
}

/* the shape channel a count host reads, both spellings. The recorded slot
 * is NA-poisoned before the run, so a library that never fills it reads back as
 * NA rather than as a plausible number, and the second run pins structSize
 * below the appended field over a poisoned pointer: a size-blind write would
 * dereference it on the one family that HAS a shape to write. */
SEXP capi_run_shape(SEXP ptrExpr, SEXP numBurnInExpr,
                    SEXP numSamplesExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  size_t length = numSamples * infoOf(sampler).numChains;

  SEXP recorded = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) length));
  for (size_t i = 0; i < length; ++i) REAL(recorded)[i] = NA_REAL;
  double* sigma = (double*) R_alloc(length, sizeof(double));

  dbarts_results older = DBARTS_RESULTS_INIT;
  older.structSize = offsetof(dbarts_results, shape);
  older.sigma = sigma;
  older.shape = (double*) (uintptr_t) 0x1;
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &older));

  /* second, so the state the getter reads afterwards is this run's last draw */
  dbarts_results results = DBARTS_RESULTS_INIT;
  results.sigma = sigma;
  results.shape = REAL(recorded);
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, 0, numSamples, &results));

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(result, 0, recorded);
  SET_VECTOR_ELT(
    result, 1, Rf_ScalarLogical(DBARTS_RESULTS_HAS(&results, shape)));
  SET_VECTOR_ELT(result, 2, Rf_ScalarLogical(1));
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("recorded"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("present"));
  SET_STRING_ELT(namesExpr, 2, Rf_mkChar("guarded"));
  Rf_setAttrib(result, R_NamesSymbol, namesExpr);
  UNPROTECT(3);
  return result;
}

/* the Student-t df channel a robust host reads: the results slot appended to
 * dbarts_results after the shape one. Same discipline as the shape
 * shim above - the recorded slot is NA-poisoned before the run, so an error
 * distribution that never fills it reads back as NA rather than as a plausible
 * number, and the first run pins structSize below the appended field over a
 * poisoned pointer, which a size-blind write would dereference. */
SEXP capi_run_residual_df(SEXP ptrExpr, SEXP numBurnInExpr,
                          SEXP numSamplesExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  size_t length = numSamples * infoOf(sampler).numChains;

  SEXP recorded = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) length));
  for (size_t i = 0; i < length; ++i) REAL(recorded)[i] = NA_REAL;
  double* sigma = (double*) R_alloc(length, sizeof(double));

  dbarts_results older = DBARTS_RESULTS_INIT;
  older.structSize = offsetof(dbarts_results, residualDf);
  older.sigma = sigma;
  older.residualDf = (double*) (uintptr_t) 0x1;
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &older));

  dbarts_results results = DBARTS_RESULTS_INIT;
  results.sigma = sigma;
  results.residualDf = REAL(recorded);
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, 0, numSamples, &results));

  SEXP result = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(result, 0, recorded);
  SET_VECTOR_ELT(
    result, 1, Rf_ScalarLogical(DBARTS_RESULTS_HAS(&results, residualDf)));
  SET_VECTOR_ELT(result, 2, Rf_ScalarLogical(1));
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("recorded"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("present"));
  SET_STRING_ELT(namesExpr, 2, Rf_mkChar("guarded"));
  Rf_setAttrib(result, R_NamesSymbol, namesExpr);
  UNPROTECT(3);
  return result;
}

/* the dense spelling every wrapper below hands the entries: the header's own
 * constructor over an R matrix */
static dbarts_predictor_source denseSource(SEXP xExpr) {
  SEXP dims = Rf_getAttrib(xExpr, R_DimSymbol);
  return dbarts_dense_predictor_source(
    REAL(xExpr), (size_t) INTEGER(dims)[0], (size_t) INTEGER(dims)[1]);
}

/* the predict wrappers hand back NULL on DBARTS_UNSUPPORTED, the shape
 * capi_get_latents already has: the buffer is untouched there, so returning it
 * would report uninitialized memory as fits. A NULL spec is a NULL source,
 * which the entry must refuse before it reads one. */
SEXP capi_predict_source(SEXP ptrExpr, SEXP specExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  int isGiven = !Rf_isNull(specExpr);
  dbarts_predictor_source source = DBARTS_PREDICTOR_SOURCE_INIT;
  if (isGiven) source = sourceFromList(specExpr);
  size_t saved = infoOf(sampler).numSavedSamples;
  size_t numSamples = saved > 0 ? saved : 1;
  size_t length =
    source.numRows * numSamples * infoOf(sampler).numChains;

  SEXP result = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) length));
  int status = settled(
    dbarts_sampler_predict(sampler, isGiven ? &source : NULL, NULL, 0,
                           REAL(result)));
  UNPROTECT(1);
  return status == DBARTS_OK ? result : R_NilValue;
}

/* the input-side write guard, inverted for a READ: an old, smaller caller
 * pins structSize below columnTypes and poisons every field past that
 * boundary, so an entry that read a member it was not handed would fault on
 * the unmapped page. Returns the fits, which must equal the dense answer. */
SEXP capi_predict_truncated(SEXP ptrExpr, SEXP xTestExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  SEXP dims = Rf_getAttrib(xTestExpr, R_DimSymbol);
  void* poison = (void*) (uintptr_t) 0x1;

  dbarts_predictor_source source;
  memset(&source, 0, sizeof(source));
  source.structSize = offsetof(dbarts_predictor_source, columnTypes);
  source.numRows = (size_t) INTEGER(dims)[0];
  source.numColumns = (size_t) INTEGER(dims)[1];
  source.denseValues = REAL(xTestExpr);
  source.columnTypes = (const int32_t*) poison;
  source.categoryCounts = (const uint32_t*) poison;
  source.referenceCodes = (const int32_t*) poison;

  size_t saved = infoOf(sampler).numSavedSamples;
  size_t numSamples = saved > 0 ? saved : 1;
  size_t length =
    source.numRows * numSamples * infoOf(sampler).numChains;
  SEXP result = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) length));
  int status = settled(
    dbarts_sampler_predict(sampler, &source, NULL, 0, REAL(result)));
  UNPROTECT(1);
  return status == DBARTS_OK ? result : R_NilValue;
}

SEXP capi_set_tree_storage(SEXP ptrExpr, SEXP keepTreesExpr,
                           SEXP numSamplesExpr) {
  DBARTS_R_CHECK(
    dbarts_sampler_setTreeStorage(samplerFromExpr(ptrExpr),
                                  Rf_asLogical(keepTreesExpr) == TRUE,
                                  (size_t) Rf_asInteger(numSamplesExpr)));
  return R_NilValue;
}

SEXP capi_predict(SEXP ptrExpr, SEXP xTestExpr, SEXP offsetExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  dbarts_predictor_source source = denseSource(xTestExpr);
  size_t saved = infoOf(sampler).numSavedSamples;
  size_t numSamples = saved > 0 ? saved : 1;
  size_t length =
    source.numRows * numSamples * infoOf(sampler).numChains;

  SEXP result = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) length));
  /* 0 is the header's "the sampler's own count", so every assertion that
   * runs through here covers that resolution as well */
  int status = settled(
    dbarts_sampler_predict(sampler, &source,
                           Rf_isNull(offsetExpr) ? NULL : REAL(offsetExpr), 0,
                           REAL(result)));
  UNPROTECT(1);
  return status == DBARTS_OK ? result : R_NilValue;
}

/* the same replay at an explicit per-call count. The count does not persist
 * and cannot move a value, so the answer must equal capi_predict's at every
 * one of them. */
SEXP capi_predict_threads(SEXP ptrExpr, SEXP xTestExpr, SEXP nThreadsExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  dbarts_predictor_source source = denseSource(xTestExpr);
  size_t saved = infoOf(sampler).numSavedSamples;
  size_t numSamples = saved > 0 ? saved : 1;
  size_t length =
    source.numRows * numSamples * infoOf(sampler).numChains;

  SEXP result = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) length));
  int status = settled(
    dbarts_sampler_predict(sampler, &source, NULL,
                           (size_t) Rf_asInteger(nThreadsExpr), REAL(result)));
  UNPROTECT(1);
  return status == DBARTS_OK ? result : R_NilValue;
}


/* COPY-ON-SET: the entry is handed a buffer THIS consumer owns, and that
 * buffer is overwritten with clobber before returning. A setter that retained
 * the pointer would leave the sampler conditioned on the clobber values; one
 * that copied leaves it conditioned on y, which is what the R side's two runs
 * compare. R_alloc is the right storage: it outlives the entry call and is
 * released when this .Call returns, by which point the sampler holds its own
 * copy and nothing points here. */
SEXP capi_set_response_clobber(SEXP ptrExpr, SEXP yExpr, SEXP clobberExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t n = infoOf(sampler).numObservations;
  double* buffer = (double*) R_alloc(n, sizeof(double));
  int status;
  memcpy(buffer, REAL(yExpr), n * sizeof(double));
  status = settled(dbarts_sampler_setResponse(sampler, buffer, FALSE));
  memcpy(buffer, REAL(clobberExpr), n * sizeof(double));
  return Rf_ScalarInteger(status);
}

/* the offset twin, on the same contract */
SEXP capi_set_offset_clobber(SEXP ptrExpr, SEXP offsetExpr, SEXP clobberExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t n = infoOf(sampler).numObservations;
  double* buffer = (double*) R_alloc(n, sizeof(double));
  int status;
  memcpy(buffer, REAL(offsetExpr), n * sizeof(double));
  status = settled(dbarts_sampler_setOffset(sampler, buffer, FALSE));
  memcpy(buffer, REAL(clobberExpr), n * sizeof(double));
  return Rf_ScalarInteger(status);
}

/* the early release: the engine goes, the R object keeps the pointer and
 * reads dead through its own methods. Called twice by the R side, since a
 * second destroy is the one call a destroyed handle still takes. */
SEXP capi_destroy(SEXP ptrExpr) {
  DBARTS_R_CHECK(dbarts_sampler_destroy(samplerFromExpr(ptrExpr)));
  return R_NilValue;
}

/* ------------------------------------------------------------------------
 * The per-draw callback. A counting observer in the shape the R side reads:
 * one call counter and one last-seen draw index per chain, a per-chain status
 * word for anything that looked wrong, and the shape and last sigma of the
 * draws that arrived. Every per-chain slot is written by ONE chain, so
 * concurrent calls need no synchronization here - the discipline the header
 * names, a write addressed by chainIndex.
 * ------------------------------------------------------------------------ */

#define CAPI_DRAW_MAX_CHAINS 8

/* status bits, ORed into the calling chain's own word */
#define CAPI_DRAW_BAD_CHAIN 1  /* a chain index past this counter */
#define CAPI_DRAW_BAD_ORDER 2  /* draw indices not 0, 1, 2, ... within a chain */
#define CAPI_DRAW_BAD_SIZE 4   /* a library older than this consumer's header */
#define CAPI_DRAW_BAD_TRAIN 8  /* the training channel absent under keepFits */

typedef struct {
  size_t calls[CAPI_DRAW_MAX_CHAINS];
  size_t lastDrawIndex[CAPI_DRAW_MAX_CHAINS];
  double lastSigma[CAPI_DRAW_MAX_CHAINS];
  int status[CAPI_DRAW_MAX_CHAINS];
  size_t structSize;
  size_t numObservations;
  size_t numPredictors;
  size_t numFittedValuesPerObservation;
  size_t numVariableCountForests;
  long stopAfter; /* -1 never; else return nonzero once drawIndex reaches it */
  int stopStatus; /* what the stop returns: 1 deliberate, -1 a failure */
} capi_draw_counter;

static capi_draw_counter capi_counter;

/* NO R API IN HERE - no allocation, no PROTECT, no Rf_error, no longjmp of any
 * kind: this runs on whichever worker thread owns the chain, where R's
 * evaluator, allocator and protection stack are not ours to touch. A
 * disagreement with a draw is RECORDED in status and returns 0; nonzero is
 * reserved for the deliberate abort the R side drives through stopAfter. */
static int capi_countingDraw(void* context, const dbarts_draw* draw)
{
  capi_draw_counter* counter = (capi_draw_counter*) context;
  size_t chain = draw->chainIndex;
  if (chain >= CAPI_DRAW_MAX_CHAINS) return 0;

  if (counter->calls[chain] > 0 &&
      draw->drawIndex != counter->lastDrawIndex[chain] + 1)
    counter->status[chain] |= CAPI_DRAW_BAD_ORDER;
  if (counter->calls[chain] == 0 && draw->drawIndex != 0)
    counter->status[chain] |= CAPI_DRAW_BAD_ORDER;
  /* the library fills structSize with ITS sizeof, so a smaller one means the
   * installed dbarts predates a field this consumer knows */
  if (draw->structSize < sizeof(dbarts_draw))
    counter->status[chain] |= CAPI_DRAW_BAD_SIZE;
  if (draw->train == NULL) counter->status[chain] |= CAPI_DRAW_BAD_TRAIN;

  counter->lastDrawIndex[chain] = draw->drawIndex;
  counter->lastSigma[chain] = draw->sigma;
  counter->calls[chain] += 1;
  /* the shape is chain-invariant, so one chain answers for all */
  if (chain == 0) {
    counter->structSize = draw->structSize;
    counter->numObservations = draw->numObservations;
    counter->numPredictors = draw->numPredictors;
    counter->numFittedValuesPerObservation =
      draw->numFittedValuesPerObservation;
    counter->numVariableCountForests = draw->numVariableCountForests;
  }
  if (counter->stopAfter >= 0 &&
      draw->drawIndex >= (size_t) counter->stopAfter)
    return counter->stopStatus;
  return 0;
}

/* the two halves as external pointers, which is what the R run argument takes:
 * the FUNCTION through R_MakeExternalPtrFn, since casting a function pointer
 * to void* is what -Wpedantic flags, and the context through the object form */
SEXP capi_draw_function(void) {
  return R_MakeExternalPtrFn((DL_FUNC) capi_countingDraw, R_NilValue,
                             R_NilValue);
}

SEXP capi_draw_context(void) {
  return R_MakeExternalPtr(&capi_counter, R_NilValue, R_NilValue);
}

/* zeroes the counter and arms (or disarms, at a negative value) the abort */
SEXP capi_draw_reset(SEXP stopAfterExpr) {
  memset(&capi_counter, 0, sizeof(capi_draw_counter));
  capi_counter.stopAfter = (long) Rf_asInteger(stopAfterExpr);
  capi_counter.stopStatus = 1;
  return R_NilValue;
}

/* what the armed stop returns, by the sign rule: 1 or -1 */
SEXP capi_draw_stop_status(SEXP statusExpr) {
  capi_counter.stopStatus = Rf_asInteger(statusExpr);
  return R_NilValue;
}

/* registers the counting callback against a sampler, or clears with a null
 * function - the entry's whole surface */
SEXP capi_set_draw_callback(SEXP ptrExpr, SEXP registerExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  if (Rf_asLogical(registerExpr) == TRUE)
    DBARTS_R_CHECK(
      dbarts_sampler_setDrawCallback(sampler, &capi_countingDraw, &capi_counter,
                                     DBARTS_DRAW_TRAIN));
  else
    DBARTS_R_CHECK(dbarts_sampler_setDrawCallback(sampler, NULL, NULL, 0));
  return R_NilValue;
}

/* what the callback accumulated, plus the sizeof this consumer compiled
 * against so the R side can see the two structSizes agree */
SEXP capi_draw_report(void) {
  const char* names[] = { "calls", "last.draw.index", "last.sigma", "status",
                          "struct.size", "expected.struct.size",
                          "num.observations", "num.predictors",
                          "num.fitted.values.per.observation",
                          "num.variable.count.forests", "" };
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SEXP calls = PROTECT(Rf_allocVector(INTSXP, CAPI_DRAW_MAX_CHAINS));
  SEXP last = PROTECT(Rf_allocVector(INTSXP, CAPI_DRAW_MAX_CHAINS));
  SEXP sigma = PROTECT(Rf_allocVector(REALSXP, CAPI_DRAW_MAX_CHAINS));
  SEXP status = PROTECT(Rf_allocVector(INTSXP, CAPI_DRAW_MAX_CHAINS));
  size_t i;
  for (i = 0; i < CAPI_DRAW_MAX_CHAINS; ++i) {
    INTEGER(calls)[i] = (int) capi_counter.calls[i];
    INTEGER(last)[i] = capi_counter.calls[i] == 0
      ? NA_INTEGER : (int) capi_counter.lastDrawIndex[i];
    REAL(sigma)[i] = capi_counter.calls[i] == 0
      ? NA_REAL : capi_counter.lastSigma[i];
    INTEGER(status)[i] = capi_counter.status[i];
  }
  SET_VECTOR_ELT(result, 0, calls);
  SET_VECTOR_ELT(result, 1, last);
  SET_VECTOR_ELT(result, 2, sigma);
  SET_VECTOR_ELT(result, 3, status);
  SET_VECTOR_ELT(result, 4, Rf_ScalarReal((double) capi_counter.structSize));
  SET_VECTOR_ELT(result, 5, Rf_ScalarReal((double) sizeof(dbarts_draw)));
  SET_VECTOR_ELT(result, 6,
                 Rf_ScalarInteger((int) capi_counter.numObservations));
  SET_VECTOR_ELT(result, 7, Rf_ScalarInteger((int) capi_counter.numPredictors));
  SET_VECTOR_ELT(
    result, 8,
    Rf_ScalarInteger((int) capi_counter.numFittedValuesPerObservation));
  SET_VECTOR_ELT(result, 9,
                 Rf_ScalarInteger((int) capi_counter.numVariableCountForests));
  UNPROTECT(5);
  return result;
}

/* ------------------------------------------------------------------------
 * The RAISING callback: dbarts_draw_callback's clause that a callback may
 * raise an R error on an INLINE run - one chain, or one thread - where the
 * call reaches the calling thread rather than a worker. Rf_error longjmps out
 * of the middle of the engine's sweep loop; dbarts_sampler_run catches the
 * jump at its own boundary and hands the error back to R, so capi_run_raising
 * below does not return and the condition surfaces in R unchanged.
 * ------------------------------------------------------------------------ */

typedef struct {
  long raiseAt;   /* draw index to raise at; negative never raises */
  size_t calls;   /* draws that arrived, so the R side can see the run stopped
                   * AT that draw rather than after the rest of them */
  int returned;   /* set after dbarts_sampler_run returns; a raise must leave
                   * it 0, since the entry must not return at all */
} capi_raise_context;

static capi_raise_context capi_raiseCtx;

static int capi_raisingDraw(void* context, const dbarts_draw* draw)
{
  capi_raise_context* ctx = (capi_raise_context*) context;
  ctx->calls += 1;
  if (ctx->raiseAt >= 0 && draw->drawIndex >= (size_t) ctx->raiseAt)
    Rf_error("capi consumer: callback refused draw %d",
             (int) draw->drawIndex);
  return 0;
}

/* arms the raising callback at a draw index (negative: registered but never
 * raising, which is how the R side proves the plumbing itself is inert) */
SEXP capi_set_raising_callback(SEXP ptrExpr, SEXP raiseAtExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  capi_raiseCtx.raiseAt = (long) Rf_asInteger(raiseAtExpr);
  capi_raiseCtx.calls = 0;
  capi_raiseCtx.returned = 0;
  DBARTS_R_CHECK(
    dbarts_sampler_setDrawCallback(sampler, &capi_raisingDraw, &capi_raiseCtx,
                                   DBARTS_DRAW_ALL));
  return R_NilValue;
}

/* a run with the raising callback armed. sigma rides R's transient storage,
 * which the error jump releases along with everything the entry held. */
SEXP capi_run_raising(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  size_t chains = infoOf(sampler).numChains;
  double* sigma =
    (double*) R_alloc(numSamples * chains, sizeof(double));

  dbarts_results results = DBARTS_RESULTS_INIT;
  results.sigma = sigma;

  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &results));
  capi_raiseCtx.returned = 1;
  return Rf_ScalarLogical(1);
}

/* a sweep hook that raises, against the header's rule: the jump is caught at
 * the call on an inline run, as the draw callback's is */
static int capi_raisingSweep(void* context, dbarts_chain_view* view,
                             size_t sweepIndex, int isBurnIn) {
  (void) context;
  (void) view;
  (void) isBurnIn;
  if (sweepIndex == 1) Rf_error("capi consumer: hook refused sweep 1");
  return 0;
}
SEXP capi_set_raising_hook(SEXP ptrExpr, SEXP registerExpr) {
  dbarts_sweep_hook hook =
    Rf_asLogical(registerExpr) == TRUE ? &capi_raisingSweep : NULL;
  DBARTS_R_CHECK(
    dbarts_sampler_setSweepHook(samplerFromExpr(ptrExpr), hook, NULL));
  return R_NilValue;
}

SEXP capi_raise_report(void) {
  const char* names[] = { "calls", "returned", "" };
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(result, 0, Rf_ScalarInteger((int) capi_raiseCtx.calls));
  SET_VECTOR_ELT(result, 1, Rf_ScalarLogical(capi_raiseCtx.returned));
  UNPROTECT(1);
  return result;
}

/* ------------------------------------------------------------------------
 * The RECORDING callback: which channels a draw hands over and a copy of each
 * at one (chain, draw), so the R side can hold them against the arrays a run
 * stores. A copy is made with malloc, which any thread may call; the R API is
 * not touched here, for the reasons capi_countingDraw states. Only the target
 * chain writes the copies, and each chain writes only its own counters.
 * ------------------------------------------------------------------------ */

#define CAPI_REC_MAX_CHAINS 4
#define CAPI_REC_MAX_DRAWS 32
#define CAPI_REC_NUM_CHANNELS 11

static const char* const capi_recChannelNames[CAPI_REC_NUM_CHANNELS] = {
  "train", "test", "variance", "varianceTest", "forestFits", "glue",
  "varprobs", "logLikelihood", "thresholds", "varcount", "latents" };

typedef struct {
  size_t calls[CAPI_REC_MAX_CHAINS];
  int mask[CAPI_REC_MAX_CHAINS];    /* channels non-null on the first call */
  int steady[CAPI_REC_MAX_CHAINS];  /* 0 once a later call's mask differs */
  double sigma[CAPI_REC_MAX_CHAINS][CAPI_REC_MAX_DRAWS];
  size_t targetChain, targetDraw;
  size_t numOrdinalThresholds;
  double* copy[CAPI_REC_NUM_CHANNELS];
  size_t length[CAPI_REC_NUM_CHANNELS];
} capi_recording;

static capi_recording capi_rec;

static void capi_recTake(int channel, const double* from, size_t length) {
  size_t i;
  if (from == NULL) return;
  capi_rec.copy[channel] = (double*) malloc(length * sizeof(double) + 1);
  if (capi_rec.copy[channel] == NULL) return;
  for (i = 0; i < length; ++i) capi_rec.copy[channel][i] = from[i];
  capi_rec.length[channel] = length;
}

static int capi_recordingDraw(void* context, const dbarts_draw* draw)
{
  capi_recording* rec = (capi_recording*) context;
  size_t chain = draw->chainIndex, n = draw->numObservations,
         nTest = draw->numTestObservations,
         fitted = draw->numFittedValuesPerObservation;
  const void* channels[CAPI_REC_NUM_CHANNELS];
  int mask = 0, k;
  if (chain >= CAPI_REC_MAX_CHAINS) return 0;
  channels[0] = draw->train;
  channels[1] = draw->test;
  channels[2] = draw->varianceFits;
  channels[3] = draw->varianceTestFits;
  channels[4] = draw->forestFits;
  channels[5] = draw->glue;
  channels[6] = draw->splitProbabilities;
  channels[7] = draw->logLikelihood;
  channels[8] = draw->ordinalThresholds;
  channels[9] = draw->varcount;
  channels[10] = draw->latents;
  for (k = 0; k < CAPI_REC_NUM_CHANNELS; ++k)
    if (channels[k] != NULL) mask |= 1 << k;
  if (rec->calls[chain] == 0) rec->mask[chain] = mask;
  else if (rec->mask[chain] != mask) rec->steady[chain] = 0;
  if (draw->drawIndex < CAPI_REC_MAX_DRAWS)
    rec->sigma[chain][draw->drawIndex] = draw->sigma;
  rec->calls[chain] += 1;
  if (chain == 0) rec->numOrdinalThresholds = draw->numOrdinalThresholds;
  if (chain != rec->targetChain || draw->drawIndex != rec->targetDraw)
    return 0;
  capi_recTake(0, draw->train, n * fitted);
  capi_recTake(1, draw->test, nTest * fitted);
  capi_recTake(2, draw->varianceFits, n);
  capi_recTake(3, draw->varianceTestFits, nTest);
  capi_recTake(4, draw->forestFits, n * draw->numForests);
  capi_recTake(5, draw->glue, draw->numAmplitudes);
  capi_recTake(6, draw->splitProbabilities, draw->numPredictors);
  capi_recTake(7, draw->logLikelihood, n);
  capi_recTake(8, draw->ordinalThresholds, draw->numOrdinalThresholds);
  capi_recTake(10, draw->latents, n);
  if (draw->varcount != NULL) {
    size_t length = draw->numPredictors * draw->numVariableCountForests, i;
    capi_rec.copy[9] = (double*) malloc(length * sizeof(double) + 1);
    if (capi_rec.copy[9] != NULL) {
      for (i = 0; i < length; ++i)
        capi_rec.copy[9][i] = (double) draw->varcount[i];
      capi_rec.length[9] = length;
    }
  }
  return 0;
}

SEXP capi_recording_function(void) {
  return R_MakeExternalPtrFn((DL_FUNC) capi_recordingDraw, R_NilValue,
                             R_NilValue);
}

SEXP capi_recording_context(void) {
  return R_MakeExternalPtr(&capi_rec, R_NilValue, R_NilValue);
}

/* frees the copies, zeroes the counters, and names the (chain, draw) to copy,
 * both 0-based */
SEXP capi_recording_reset(SEXP targetChainExpr, SEXP targetDrawExpr) {
  int k, c;
  for (k = 0; k < CAPI_REC_NUM_CHANNELS; ++k) free(capi_rec.copy[k]);
  memset(&capi_rec, 0, sizeof(capi_recording));
  for (c = 0; c < CAPI_REC_MAX_CHAINS; ++c) capi_rec.steady[c] = 1;
  capi_rec.targetChain = (size_t) Rf_asInteger(targetChainExpr);
  capi_rec.targetDraw = (size_t) Rf_asInteger(targetDrawExpr);
  return R_NilValue;
}

/* registers the recording callback for the channels named (NA: every
 * channel, DBARTS_DRAW_ALL), or clears it at register FALSE */
SEXP capi_set_recording_callback(SEXP ptrExpr, SEXP registerExpr,
                                 SEXP channelsExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  int channels = Rf_asInteger(channelsExpr);
  if (Rf_asLogical(registerExpr) == TRUE)
    DBARTS_R_CHECK(dbarts_sampler_setDrawCallback(
      sampler, &capi_recordingDraw, &capi_rec,
      channels == NA_INTEGER ? DBARTS_DRAW_ALL : (unsigned int) channels));
  else
    DBARTS_R_CHECK(dbarts_sampler_setDrawCallback(sampler, NULL, NULL, 0));
  return R_NilValue;
}

/* the channel flags by name, in the recording's own channel order */
SEXP capi_draw_channel_flags(void) {
  const char* names[] = { "train", "test", "variance", "forestFits", "glue",
                          "varprobs", "logLikelihood", "thresholds",
                          "varcount", "latents", "" };
  const int flags[] = { DBARTS_DRAW_TRAIN, DBARTS_DRAW_TEST,
                        DBARTS_DRAW_VARIANCE, DBARTS_DRAW_FOREST_FITS,
                        DBARTS_DRAW_GLUE, DBARTS_DRAW_SPLIT_PROBABILITIES,
                        DBARTS_DRAW_LOG_LIKELIHOOD,
                        DBARTS_DRAW_ORDINAL_THRESHOLDS, DBARTS_DRAW_VARCOUNT,
                        DBARTS_DRAW_LATENTS };
  SEXP result = PROTECT(Rf_allocVector(INTSXP, 10));
  SEXP resultNames = PROTECT(Rf_allocVector(STRSXP, 10));
  int k;
  for (k = 0; k < 10; ++k) {
    INTEGER(result)[k] = flags[k];
    SET_STRING_ELT(resultNames, k, Rf_mkChar(names[k]));
  }
  Rf_setAttrib(result, R_NamesSymbol, resultNames);
  UNPROTECT(2);
  return result;
}

SEXP capi_draw_all(void) {
  return Rf_ScalarInteger((int) DBARTS_DRAW_ALL);
}

/* calls and masks per chain (the mask as the names of the channels non-null on
 * the first call), whether every call's mask was the first one's, sigma per
 * draw per chain, the threshold count, and the copies */
SEXP capi_recording_report(SEXP numChainsExpr, SEXP numDrawsExpr) {
  const char* names[] = { "calls", "channels", "steady", "sigma",
                          "num.ordinal.thresholds", "copies", "" };
  size_t numChains = (size_t) Rf_asInteger(numChainsExpr),
         numDraws = (size_t) Rf_asInteger(numDrawsExpr), c, d;
  int k, steady = 1;
  SEXP result, calls, channels, sigma, copies, copyNames;
  if (numChains > CAPI_REC_MAX_CHAINS || numDraws > CAPI_REC_MAX_DRAWS)
    Rf_error("past the recording callback's capacity");
  result = PROTECT(Rf_mkNamed(VECSXP, names));
  calls = PROTECT(Rf_allocVector(INTSXP, (R_xlen_t) numChains));
  channels = PROTECT(Rf_allocVector(VECSXP, (R_xlen_t) numChains));
  sigma = PROTECT(Rf_allocMatrix(REALSXP, (int) numDraws, (int) numChains));
  for (c = 0; c < numChains; ++c) {
    int count = 0, j = 0;
    SEXP present;
    INTEGER(calls)[c] = (int) capi_rec.calls[c];
    steady = steady && capi_rec.steady[c];
    for (k = 0; k < CAPI_REC_NUM_CHANNELS; ++k)
      if (capi_rec.mask[c] & (1 << k)) ++count;
    present = Rf_allocVector(STRSXP, count);
    SET_VECTOR_ELT(channels, (R_xlen_t) c, present);
    for (k = 0; k < CAPI_REC_NUM_CHANNELS; ++k)
      if (capi_rec.mask[c] & (1 << k))
        SET_STRING_ELT(present, j++, Rf_mkChar(capi_recChannelNames[k]));
    for (d = 0; d < numDraws; ++d)
      REAL(sigma)[d + c * numDraws] = capi_rec.sigma[c][d];
  }
  copies = PROTECT(Rf_allocVector(VECSXP, CAPI_REC_NUM_CHANNELS));
  copyNames = PROTECT(Rf_allocVector(STRSXP, CAPI_REC_NUM_CHANNELS));
  for (k = 0; k < CAPI_REC_NUM_CHANNELS; ++k) {
    SET_STRING_ELT(copyNames, k, Rf_mkChar(capi_recChannelNames[k]));
    if (capi_rec.copy[k] != NULL) {
      SEXP copy = Rf_allocVector(REALSXP, (R_xlen_t) capi_rec.length[k]);
      SET_VECTOR_ELT(copies, k, copy);
      memcpy(REAL(copy), capi_rec.copy[k],
             capi_rec.length[k] * sizeof(double));
    }
  }
  Rf_setAttrib(copies, R_NamesSymbol, copyNames);
  SET_VECTOR_ELT(result, 0, calls);
  SET_VECTOR_ELT(result, 1, channels);
  SET_VECTOR_ELT(result, 2, Rf_ScalarLogical(steady));
  SET_VECTOR_ELT(result, 3, sigma);
  SET_VECTOR_ELT(result, 4,
                 Rf_ScalarInteger((int) capi_rec.numOrdinalThresholds));
  SET_VECTOR_ELT(result, 5, copies);
  UNPROTECT(6);
  return result;
}

/* a run with results NULL (every = FALSE), returning NULL, or with every
 * dbarts_results field given, returning each: k prefilled with -1 and varprobs
 * with -2, so a field the run leaves untouched reads as its sentinel */
SEXP capi_run_every(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr,
                    SEXP everyExpr) {
  const char* names[] = { "sigma", "train", "test", "varcount", "k",
                          "varprobs", "logLikelihood", "shape", "residualDf",
                          "" };
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numBurnIn = (size_t) Rf_asInteger(numBurnInExpr);
  size_t numSamples = (size_t) Rf_asInteger(numSamplesExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t p = info.numPredictors;
  size_t nTest = info.numTestObservations;
  size_t draws = numSamples * info.numChains;
  size_t fitted = info.numFittedValuesPerObservation;
  size_t forests = info.numVariableCountForests, i;
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP result, varcountExpr;
  uint32_t* varcount;
  if (Rf_asLogical(everyExpr) != TRUE) {
    DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, NULL));
    return R_NilValue;
  }
  result = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(result, 0, Rf_allocVector(REALSXP, (R_xlen_t) draws));
  SET_VECTOR_ELT(result, 1,
                 Rf_allocVector(REALSXP, (R_xlen_t) (n * fitted * draws)));
  SET_VECTOR_ELT(result, 2,
                 Rf_allocVector(REALSXP, (R_xlen_t) (nTest * fitted * draws)));
  varcountExpr = Rf_allocVector(INTSXP, (R_xlen_t) (p * forests * draws));
  SET_VECTOR_ELT(result, 3, varcountExpr);
  SET_VECTOR_ELT(result, 4, Rf_allocVector(REALSXP, (R_xlen_t) draws));
  SET_VECTOR_ELT(result, 5, Rf_allocVector(REALSXP, (R_xlen_t) (p * draws)));
  SET_VECTOR_ELT(result, 6, Rf_allocVector(REALSXP, (R_xlen_t) (n * draws)));
  SET_VECTOR_ELT(result, 7, Rf_allocVector(REALSXP, (R_xlen_t) draws));
  SET_VECTOR_ELT(result, 8, Rf_allocVector(REALSXP, (R_xlen_t) draws));
  for (i = 0; i < draws; ++i) REAL(VECTOR_ELT(result, 4))[i] = -1.0;
  for (i = 0; i < p * draws; ++i) REAL(VECTOR_ELT(result, 5))[i] = -2.0;
  varcount = (uint32_t*) R_alloc(p * forests * draws + 1, sizeof(uint32_t));
  results.sigma = REAL(VECTOR_ELT(result, 0));
  results.train = REAL(VECTOR_ELT(result, 1));
  results.test = nTest > 0 ? REAL(VECTOR_ELT(result, 2)) : NULL;
  results.varcount = varcount;
  results.k = REAL(VECTOR_ELT(result, 4));
  results.varprobs = REAL(VECTOR_ELT(result, 5));
  results.logLikelihood = REAL(VECTOR_ELT(result, 6));
  results.shape = REAL(VECTOR_ELT(result, 7));
  results.residualDf = REAL(VECTOR_ELT(result, 8));
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, numBurnIn, numSamples, &results));
  for (i = 0; i < p * forests * draws; ++i)
    INTEGER(varcountExpr)[i] = (int) varcount[i];
  UNPROTECT(1);
  return result;
}

/* ------------------------------------------------------------------------
 * The sweep hook: a toy Gibbs step outside the sampler, each chain's next
 * offset and sigma a fixed function of its own last draw, which the draw
 * callback records on the chain's own thread and the hook hands back through
 * the chain view. Chunked, the same step is made between one-sweep runs
 * through the sampler-wide setters, which is the same model at one chain.
 * NO R API in either callback: they run on whichever thread owns the chain.
 * ------------------------------------------------------------------------ */

typedef struct {
  size_t n, numChains;
  double* lastTrain; /* n x numChains */
  double* lastSigma;
  int* hasDraw;
  double* offset; /* n x numChains, each chain's next offset */
  int* unexpected; /* per chain: a view status the step did not expect */
  int setsSigma;
  long stopChain, stopSweep; /* the hook returns stopStatus there; -1 never */
  int stopStatus;
  int stopped;
} capi_gibbs;

static capi_gibbs capi_gibbsCtx;

static double capi_gibbsStep(capi_gibbs* gibbs, size_t c) {
  const double* train = gibbs->lastTrain + c * gibbs->n;
  double* offset = gibbs->offset + c * gibbs->n;
  for (size_t i = 0; i < gibbs->n; ++i)
    offset[i] = 0.3 * train[i] - 0.05 * (double) (c + 1);
  return 0.5 * gibbs->lastSigma[c] + 0.2;
}

static int capi_gibbsDraw(void* context, const dbarts_draw* draw) {
  capi_gibbs* gibbs = (capi_gibbs*) context;
  size_t c = draw->chainIndex;
  memcpy(gibbs->lastTrain + c * gibbs->n, draw->train,
         gibbs->n * sizeof(double));
  gibbs->lastSigma[c] = draw->sigma;
  gibbs->hasDraw[c] = 1;
  return 0;
}

static int capi_gibbsSweep(void* context, dbarts_chain_view* view,
                           size_t sweepIndex, int isBurnIn) {
  capi_gibbs* gibbs = (capi_gibbs*) context;
  size_t c = view->chainIndex;
  double sigma;
  (void) isBurnIn;
  if ((long) c == gibbs->stopChain && (long) sweepIndex == gibbs->stopSweep) {
    gibbs->stopped = 1;
    return gibbs->stopStatus;
  }
  if (!gibbs->hasDraw[c]) return 0;
  sigma = capi_gibbsStep(gibbs, c);
  if (view->setOffset(view, gibbs->offset + c * gibbs->n) != DBARTS_OK)
    gibbs->unexpected[c] = 1;
  if (gibbs->setsSigma && view->setSigma(view, sigma) != DBARTS_OK)
    gibbs->unexpected[c] = 1;
  return 0;
}

static void capi_gibbsFree(void) {
  free(capi_gibbsCtx.lastTrain);
  free(capi_gibbsCtx.lastSigma);
  free(capi_gibbsCtx.hasDraw);
  free(capi_gibbsCtx.offset);
  free(capi_gibbsCtx.unexpected);
  memset(&capi_gibbsCtx, 0, sizeof(capi_gibbs));
}

/* sizes the step for a sampler and arms the hook's stop */
SEXP capi_gibbs_reset(SEXP ptrExpr, SEXP setsSigmaExpr, SEXP stopChainExpr,
                      SEXP stopSweepExpr, SEXP stopStatusExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t chains = info.numChains;
  capi_gibbsFree();
  capi_gibbsCtx.n = n;
  capi_gibbsCtx.numChains = chains;
  capi_gibbsCtx.lastTrain = (double*) calloc(n * chains, sizeof(double));
  capi_gibbsCtx.lastSigma = (double*) calloc(chains, sizeof(double));
  capi_gibbsCtx.hasDraw = (int*) calloc(chains, sizeof(int));
  capi_gibbsCtx.offset = (double*) calloc(n * chains, sizeof(double));
  capi_gibbsCtx.unexpected = (int*) calloc(chains, sizeof(int));
  if (capi_gibbsCtx.lastTrain == NULL || capi_gibbsCtx.lastSigma == NULL ||
      capi_gibbsCtx.hasDraw == NULL || capi_gibbsCtx.offset == NULL ||
      capi_gibbsCtx.unexpected == NULL) {
    capi_gibbsFree();
    Rf_error("capi_gibbs_reset: out of memory");
  }
  capi_gibbsCtx.setsSigma = Rf_asLogical(setsSigmaExpr) == TRUE;
  capi_gibbsCtx.stopChain = (long) Rf_asInteger(stopChainExpr);
  capi_gibbsCtx.stopSweep = (long) Rf_asInteger(stopSweepExpr);
  capi_gibbsCtx.stopStatus = Rf_asInteger(stopStatusExpr);
  return R_NilValue;
}

/* mode 0 clears both callbacks, 1 registers the draw callback alone, 2 the
 * sweep hook too; the sweep hook registration's status */
SEXP capi_set_gibbs_hooks(SEXP ptrExpr, SEXP modeExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  int mode = Rf_asInteger(modeExpr);
  int status = dbarts_sampler_setSweepHook(
    sampler, mode == 2 ? &capi_gibbsSweep : NULL, &capi_gibbsCtx);
  DBARTS_R_CHECK(
    dbarts_sampler_setDrawCallback(sampler, mode >= 1 ? &capi_gibbsDraw : NULL,
                                   &capi_gibbsCtx, DBARTS_DRAW_TRAIN));
  return Rf_ScalarInteger(status);
}

/* numSweeps draws per chain, in one run or, chunked, one run per sweep with
 * the step made between them through the sampler-wide setters; sigma and
 * train come back */
SEXP capi_gibbs_run(SEXP ptrExpr, SEXP numSweepsExpr, SEXP chunkedExpr) {
  const char* names[] = { "sigma", "train", "" };
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numSweeps = (size_t) Rf_asInteger(numSweepsExpr);
  size_t n = capi_gibbsCtx.n, chains = capi_gibbsCtx.numChains;
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(result, 0,
                 Rf_allocVector(REALSXP, (R_xlen_t) (numSweeps * chains)));
  SET_VECTOR_ELT(result, 1,
                 Rf_allocVector(REALSXP, (R_xlen_t) (n * numSweeps * chains)));
  if (Rf_asLogical(chunkedExpr) != TRUE) {
    results.sigma = REAL(VECTOR_ELT(result, 0));
    results.train = REAL(VECTOR_ELT(result, 1));
    DBARTS_R_CHECK(dbarts_sampler_run(sampler, 0, numSweeps, &results));
  } else {
    if (chains != 1) Rf_error("capi_gibbs_run: chunked runs take one chain");
    for (size_t s = 0; s < numSweeps; ++s) {
      if (capi_gibbsCtx.hasDraw[0]) {
        double sigma = capi_gibbsStep(&capi_gibbsCtx, 0);
        DBARTS_R_CHECK(
          dbarts_sampler_setOffset(sampler, capi_gibbsCtx.offset, 0));
        if (capi_gibbsCtx.setsSigma)
          DBARTS_R_CHECK(dbarts_sampler_setSigma(sampler, sigma));
      }
      results.sigma = REAL(VECTOR_ELT(result, 0)) + s;
      results.train = REAL(VECTOR_ELT(result, 1)) + s * n;
      DBARTS_R_CHECK(dbarts_sampler_run(sampler, 0, 1, &results));
    }
  }
  UNPROTECT(1);
  return result;
}

SEXP capi_gibbs_report(void) {
  const char* names[] = { "stopped", "unexpected", "" };
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  int any = 0;
  for (size_t c = 0; c < capi_gibbsCtx.numChains; ++c)
    any = any || capi_gibbsCtx.unexpected[c];
  SET_VECTOR_ELT(result, 0, Rf_ScalarLogical(capi_gibbsCtx.stopped));
  SET_VECTOR_ELT(result, 1, Rf_ScalarLogical(any));
  UNPROTECT(1);
  return result;
}

/* ------------------------------------------------------------------------
 * An entry called on the sampler during its own run, from either callback, on
 * the last chain's second sweep or first draw: every entry of the API that
 * returns a status, by its place in capi_inRunNames, with arguments that would
 * fail otherwise, crash or change something were the call not refused. The
 * answer is the status.
 * ------------------------------------------------------------------------ */

#define CAPI_IN_RUN_ROWS 256

#define CAPI_ENTRY_NAME(ret, name, params, args) #name,
static const char* const capi_entryNames[] = {
  DBARTS_C_API_LIST(CAPI_ENTRY_NAME) NULL
};

static const char* const capi_inRunNames[] = {
  "dbarts_sampler_setSweepHook", "dbarts_sampler_setResponse",
  "dbarts_sampler_setOffset", "dbarts_sampler_setSigma",
  "dbarts_sampler_getLatents", "dbarts_sampler_predict",
  "dbarts_sampler_destroy", "dbarts_sampler_run",
  "dbarts_sampler_sampleTreesFromPrior", "dbarts_sampler_setDrawCallback",
  "dbarts_sampler_setTreeStorage", "dbarts_sampler_printTrees",
  "dbarts_sampler_setNumThreads", "dbarts_sampler_setVerbose",
  "dbarts_sampler_getSigmas", NULL
};

typedef struct {
  dbarts_sampler* sampler;
  size_t lastChain;
  int entry;
  int called;
  dbarts_status answer;
} capi_inRun;

static capi_inRun capi_inRunCtx;
/* the facts read there */
static dbarts_sampler_info capi_inRunInfo;
static dbarts_forest_info capi_inRunForests[CAPI_INFO_FORESTS];

static dbarts_status capi_callEntry(dbarts_sampler* s, int entry) {
  static const double zeros[CAPI_IN_RUN_ROWS] = { 0.0 };
  dbarts_results unset;
  memset(&unset, 0, sizeof(unset));
  switch (entry) {
  case 0: return dbarts_sampler_setSweepHook(s, NULL, NULL);
  case 1: return dbarts_sampler_setResponse(s, zeros, 1);
  case 2: return dbarts_sampler_setOffset(s, zeros, 1);
  case 3: return dbarts_sampler_setSigma(s, -1.0);
  case 4: return dbarts_sampler_getLatents(s, NULL);
  case 5: return dbarts_sampler_predict(s, NULL, NULL, 0, NULL);
  case 6: return dbarts_sampler_destroy(s);
  case 7: return dbarts_sampler_run(s, 0, 1, &unset);
  case 8: return dbarts_sampler_sampleTreesFromPrior(s);
  case 9: return dbarts_sampler_setDrawCallback(s, NULL, NULL, 0);
  case 10: return dbarts_sampler_setTreeStorage(s, 1, 2);
  case 11:
    return dbarts_sampler_printTrees(s, 99, NULL, 0, NULL, 0, NULL, 0, 1);
  case 12: return dbarts_sampler_setNumThreads(s, 7);
  case 13: return dbarts_sampler_setVerbose(s, 1, 0);
  case 14: return dbarts_sampler_getSigmas(s, NULL);
  /* past the names, the one that answers */
  default: return dbarts_sampler_getInfo(s, &capi_inRunInfo);
  }
}

static int capi_inRunSweep(void* context, dbarts_chain_view* view,
                           size_t sweepIndex, int isBurnIn) {
  capi_inRun* calls = (capi_inRun*) context;
  (void) isBurnIn;
  if (view->chainIndex == calls->lastChain && sweepIndex == 1) {
    calls->answer = capi_callEntry(calls->sampler, calls->entry);
    calls->called = 1;
  }
  return 0;
}

static int capi_inRunDraw(void* context, const dbarts_draw* draw) {
  capi_inRun* calls = (capi_inRun*) context;
  if (draw->chainIndex == calls->lastChain && draw->drawIndex == 0) {
    calls->answer = capi_callEntry(calls->sampler, calls->entry);
    calls->called = 1;
  }
  return 0;
}

/* the entries a hook calls, and every entry of the API */
SEXP capi_entry_names(void) {
  const char* names[] = { "in.run", "all", "" };
  const char* const* lists[2];
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  lists[0] = capi_inRunNames;
  lists[1] = capi_entryNames;
  for (int l = 0; l < 2; ++l) {
    R_xlen_t length = 0;
    SEXP list;
    while (lists[l][length] != NULL) ++length;
    list = Rf_allocVector(STRSXP, length);
    SET_VECTOR_ELT(result, l, list);
    for (R_xlen_t i = 0; i < length; ++i)
      SET_STRING_ELT(list, i, Rf_mkChar(lists[l][i]));
  }
  UNPROTECT(1);
  return result;
}

/* arms the call of entry number entry from the sweep hook (which 1) or the draw
 * callback (which 2), or clears both (which 0) */
SEXP capi_set_in_run(SEXP ptrExpr, SEXP entryExpr, SEXP whichExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  int which = Rf_asInteger(whichExpr);
  if (infoOf(sampler).numObservations > CAPI_IN_RUN_ROWS)
    Rf_error("capi_set_in_run: past this consumer's row cap");
  capi_inRunCtx.sampler = sampler;
  capi_inRunCtx.lastChain = infoOf(sampler).numChains - 1;
  capi_inRunCtx.entry = Rf_asInteger(entryExpr);
  capi_inRunCtx.called = 0;
  capi_inRunCtx.answer = DBARTS_OK;
  {
    dbarts_sampler_info unread = DBARTS_SAMPLER_INFO_INIT;
    capi_inRunInfo = unread;
    memset(capi_inRunForests, 0, sizeof(capi_inRunForests));
    capi_inRunInfo.forests = capi_inRunForests;
    capi_inRunInfo.forestsLength = CAPI_INFO_FORESTS;
  }
  DBARTS_R_CHECK(
    dbarts_sampler_setSweepHook(sampler, which == 1 ? &capi_inRunSweep : NULL,
                                &capi_inRunCtx));
  DBARTS_R_CHECK(
    dbarts_sampler_setDrawCallback(sampler, which == 2 ? &capi_inRunDraw : NULL,
                                   &capi_inRunCtx, DBARTS_DRAW_TRAIN));
  return R_NilValue;
}

/* the armed call as an R run's draw callback */
SEXP capi_in_run_function(void) {
  return R_MakeExternalPtrFn((DL_FUNC) capi_inRunDraw, R_NilValue, R_NilValue);
}
SEXP capi_in_run_context(void) {
  return R_MakeExternalPtr(&capi_inRunCtx, R_NilValue, R_NilValue);
}

/* the answer, NA where the hook made no call */
SEXP capi_in_run_answer(void) {
  return Rf_ScalarInteger(
    capi_inRunCtx.called ? (int) capi_inRunCtx.answer : NA_INTEGER);
}

/* the facts the armed call read, all zero where it was another entry's */
SEXP capi_in_run_info(void) {
  return infoList(&capi_inRunInfo, capi_inRunForests);
}

/* Each refusal a view answers, on chain 0's first sweep: a non-finite offset,
 * a sigma of 0, then a sigma of 1, which a pinned family refuses. */
static int capi_viewStatuses[4];

static int capi_probeSweep(void* context, dbarts_chain_view* view,
                           size_t sweepIndex, int isBurnIn) {
  /* two offsets end to end: one non-finite in its second row, one in its
   * last */
  double* offsets = (double*) context;
  (void) isBurnIn;
  if (view->chainIndex != 0 || sweepIndex != 0) return 0;
  capi_viewStatuses[0] = view->setOffset(view, offsets);
  capi_viewStatuses[1] =
    view->setOffset(view, offsets + view->numObservations);
  capi_viewStatuses[2] = view->setSigma(view, 0.0);
  capi_viewStatuses[3] = view->setSigma(view, 1.0);
  return 0;
}

/* the registration's status, then the four statuses (NA where the hook
 * never ran), from a run of numSweeps sweeps whose train comes back */
SEXP capi_view_probe(SEXP ptrExpr, SEXP numSweepsExpr) {
  const char* names[] = { "status", "train", "" };
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numSweeps = (size_t) Rf_asInteger(numSweepsExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t chains = info.numChains;
  size_t fitted = info.numFittedValuesPerObservation;
  double* offsets = (double*) R_alloc(2 * n, sizeof(double));
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SEXP status = Rf_allocVector(INTSXP, 5);
  SET_VECTOR_ELT(result, 0, status);
  SET_VECTOR_ELT(
    result, 1,
    Rf_allocVector(REALSXP, (R_xlen_t) (n * fitted * numSweeps * chains)));
  for (size_t i = 0; i < 2 * n; ++i)
    offsets[i] = i == 1 || i == 2 * n - 1 ? R_NaN : 0.5;
  for (int i = 0; i < 4; ++i) capi_viewStatuses[i] = NA_INTEGER;
  INTEGER(status)[0] =
    dbarts_sampler_setSweepHook(sampler, &capi_probeSweep, offsets);
  results.train = REAL(VECTOR_ELT(result, 1));
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, 0, numSweeps, &results));
  settled(dbarts_sampler_setSweepHook(sampler, NULL, NULL));
  for (int i = 0; i < 4; ++i) INTEGER(status)[i + 1] = capi_viewStatuses[i];
  UNPROTECT(1);
  return result;
}

/* ------------------------------------------------------------------------
 * The shared level move from a compiled hook. On chain 0's first sweep the
 * hook asks whether its view carries the member, calls the move once with a
 * factor it refuses (precision -1), then once at precision 2 and location
 * 0.3, and stops the run before that sweep, so the caller reads the move
 * alone off the trees. The shifts start at a sentinel no draw takes.
 * ------------------------------------------------------------------------ */

typedef struct {
  int carries;
  int status[2];
  double shift[2];
} capi_level;

static capi_level capi_levelCtx;

static int capi_levelSweep(void* context, dbarts_chain_view* view,
                           size_t sweepIndex, int isBurnIn) {
  capi_level* level = (capi_level*) context;
  (void) sweepIndex;
  (void) isBurnIn;
  if (view->chainIndex != 0) return 0;
  level->carries =
    DBARTS_HAS_FIELD(dbarts_chain_view, view, drawSharedLevelShift);
  if (!level->carries) return 1;
  level->status[0] =
    view->drawSharedLevelShift(view, -1.0, 0.3, &level->shift[0]);
  level->status[1] =
    view->drawSharedLevelShift(view, 2.0, 0.3, &level->shift[1]);
  return 1;
}

/* the registration's status, whether the view carries the member, the two
 * statuses and the two shifts, from a run stopped at its first sweep */
SEXP capi_level_shift(SEXP ptrExpr) {
  const char* names[] = { "registered", "carries", "status", "shift", "" };
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  int registered;
  capi_levelCtx.carries = NA_INTEGER;
  for (int i = 0; i < 2; ++i) {
    capi_levelCtx.status[i] = NA_INTEGER;
    capi_levelCtx.shift[i] = -7.0;
  }
  registered =
    dbarts_sampler_setSweepHook(sampler, &capi_levelSweep, &capi_levelCtx);
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, 0, 1, &results));
  DBARTS_R_CHECK(dbarts_sampler_setSweepHook(sampler, NULL, NULL));
  SET_VECTOR_ELT(result, 0, Rf_ScalarInteger(registered));
  SET_VECTOR_ELT(result, 1, Rf_ScalarInteger(capi_levelCtx.carries));
  SET_VECTOR_ELT(result, 2, Rf_allocVector(INTSXP, 2));
  SET_VECTOR_ELT(result, 3, Rf_allocVector(REALSXP, 2));
  for (int i = 0; i < 2; ++i) {
    INTEGER(VECTOR_ELT(result, 2))[i] = capi_levelCtx.status[i];
    REAL(VECTOR_ELT(result, 3))[i] = capi_levelCtx.shift[i];
  }
  UNPROTECT(1);
  return result;
}

static int capi_idleSweep(void* context, dbarts_chain_view* view,
                          size_t sweepIndex, int isBurnIn) {
  (void) context;
  (void) view;
  (void) sweepIndex;
  (void) isBurnIn;
  return 0;
}

/* train from a run of numSweeps sweeps under a hook that never calls the
 * view: a registered hook alone prepares the move's buffers, which must leave
 * the draws as they are */
SEXP capi_idle_hook_run(SEXP ptrExpr, SEXP numSweepsExpr) {
  dbarts_sampler* sampler = samplerFromExpr(ptrExpr);
  size_t numSweeps = (size_t) Rf_asInteger(numSweepsExpr);
  dbarts_sampler_info info = infoOf(sampler);
  size_t n = info.numObservations;
  size_t chains = info.numChains;
  size_t fitted = info.numFittedValuesPerObservation;
  dbarts_results results = DBARTS_RESULTS_INIT;
  SEXP train = PROTECT(
    Rf_allocVector(REALSXP, (R_xlen_t) (n * fitted * numSweeps * chains)));
  results.train = REAL(train);
  DBARTS_R_CHECK(dbarts_sampler_setSweepHook(sampler, &capi_idleSweep, NULL));
  DBARTS_R_CHECK(dbarts_sampler_run(sampler, 0, numSweeps, &results));
  DBARTS_R_CHECK(dbarts_sampler_setSweepHook(sampler, NULL, NULL));
  UNPROTECT(1);
  return train;
}
