#include "config.hpp"
// The compiled instruction-set macros buildInfo reports have to come from the
// header the kernels themselves compile against: config.hpp does not carry
// them on Windows, where SIMD support is decided by src/misc/config.h.win's
// own preprocessor tests rather than by a configure probe. Quoted include, so
// this resolves beside this file (src/misc/config.h), not through -Iinclude.
#include "misc/config.h"

#include <cmath>   // the library functions mathLibrary calls
#include <cstddef> // size_t
#include <cstdint> // uint32_t
#include <cstring> // memcpy, strcmp

#include <external/R.h> // Rprintf, R_FlushConsole
#include <external/Rinternals.h>
#include <external/nmath.h> // ext_pnorm
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

#include <rc/bounds.h>
#include <rc/util.h>

#include <misc/simd.h>

#include <dbarts/dbarts.h>

#include "guessNumCores.hpp"
#include "physicalMemory.hpp"
#include "makeModelMatrixFromDataFrame.h"

#include "R_interface_bartcore.hpp"
#include "R_interface_exceptions.hpp"
#include "R_interface_fitCallback.hpp"
#include "R_interface_linearModel.hpp"

using std::size_t;
using std::uint32_t;

extern "C" {
void R_init_dbarts(DllInfo* info);
}

extern "C" {

/// Bounds-check R-supplied 1-based array indices against the target's
/// dimensions. assignInPlace runs once per Gibbs sweep, so this is a short
/// integer loop with no allocation and no R API call on the valid path.
static void assertIndicesInRange(
  const int* indices, const int* dims, R_xlen_t numIndices)
{
  for (R_xlen_t i = 0; i < numIndices; ++i)
    if (indices[i] < 1 || indices[i] > dims[i])
      Rf_error("assignInPlace: array index out of bounds");
}

} // extern "C" -- a function template cannot have C language linkage

/// Shared body of assignInPlace for a single element type. The dims/offset/
/// stride/bounds arithmetic is identical for REAL and INTEGER targets; only the
/// element type and the (already dereferenced) data pointers differ, so the
/// caller passes the target/source pointers obtained from REAL()/INTEGER().
template <typename T>
static void assignInPlaceTyped(
  SEXP targetExpr, SEXP indexExpr, SEXP sourceExpr, T* target, const T* source)
{
  if (!Rf_isNull(Rf_getAttrib(targetExpr, R_DimSymbol))) {
    SEXP dimsExpr = Rf_getAttrib(targetExpr, R_DimSymbol);
    R_xlen_t numDims = XLENGTH(dimsExpr);

    int* dims = INTEGER(dimsExpr);
    int* indices = INTEGER(indexExpr);

    size_t length = rc_getLength(sourceExpr);

    if (XLENGTH(indexExpr) == numDims) {
      if (length != 1)
        Rf_error(
          "source must be a scalar when all array dimensions are specified"
        );

      assertIndicesInRange(indices, dims, numDims);

      size_t offset = 0;
      size_t stride = 1;
      for (R_xlen_t i = 0; i < numDims; ++i) {
        offset += (indices[i] - 1) * stride;
        stride *= dims[i];
      }

      target[offset] = source[0];

      return;
    }

    if (XLENGTH(indexExpr) != numDims - 1)
      Rf_error("all but the first array dimension must be specified");

    assertIndicesInRange(indices, dims + 1, numDims - 1);
    if (length != static_cast<size_t>(dims[0]))
      Rf_error(
        "assignInPlace: 'source' length must equal the target's leading dimension"
      );

    size_t offset = 0;
    size_t stride = dims[0];
    for (R_xlen_t i = 0; i < numDims - 1; ++i) {
      offset += (indices[i] - 1) * stride;
      stride *= dims[i + 1];
    }

    std::memcpy(target + offset, source, length * sizeof(T));
  } else {
    int index = INTEGER(indexExpr)[0];
    if (index < 1 || static_cast<R_xlen_t>(index) > XLENGTH(targetExpr))
      Rf_error("assignInPlace: index out of bounds");
    if (rc_getLength(sourceExpr) < 1)
      Rf_error("assignInPlace: 'source' must be non-empty");
    target[index - 1] = source[0];
  }
}

extern "C" {

static SEXP assignInPlace(SEXP targetExpr, SEXP indexExpr, SEXP sourceExpr) {
  if (!Rf_isInteger(indexExpr))
    Rf_error("assignInPlace: 'index' must be integer");
  // every arm below reads at least the leading index element, and the flat
  // arm's bounds test would admit whatever a read past the end yielded
  if (XLENGTH(indexExpr) < 1)
    Rf_error("assignInPlace: 'index' must be non-empty");

  if (Rf_isReal(targetExpr)) {
    if (!Rf_isReal(sourceExpr))
      Rf_error("assignInPlace: 'source' must be double for a double target");
    assignInPlaceTyped<double>(
      targetExpr, indexExpr, sourceExpr, REAL(targetExpr), REAL(sourceExpr));
  } else if (Rf_isInteger(targetExpr)) {
    if (!Rf_isInteger(sourceExpr))
      Rf_error("assignInPlace: 'source' must be integer for an integer target");
    assignInPlaceTyped<int>(
      targetExpr, indexExpr, sourceExpr, INTEGER(targetExpr), INTEGER(sourceExpr));
  }

  return R_NilValue;
}

static SEXP guessNumCores() {
  uint32_t numPhysicalProcessors, numLogicalProcessors;
  dbarts::guessNumCores(&numPhysicalProcessors, &numLogicalProcessors);

  SEXP resultExpr = Rf_allocVector(INTSXP, 2);
  PROTECT(resultExpr);
  int* result = INTEGER(resultExpr);

  result[0] = numPhysicalProcessors <= 0
                ? NA_INTEGER
                : static_cast<int>(numPhysicalProcessors);
  result[1] = numLogicalProcessors <= 0
                ? NA_INTEGER
                : static_cast<int>(numLogicalProcessors);

  UNPROTECT(1);

  return resultExpr;
}

/// The machine's physical memory in bytes, as a double, which holds any real
/// machine's byte count exactly; NA where the operating system does not report
/// it.
static SEXP physicalMemory() {
  const std::uint64_t numBytes = dbarts::physicalMemory();
  return Rf_ScalarReal(numBytes == 0 ? NA_REAL : static_cast<double>(numBytes));
}

// samplers release their resources through per-pointer R finalizers; the
// unload hook has nothing left to do
static SEXP finalize(void) { return R_NilValue; }

static SEXP deepCopy(SEXP obj) { return Rf_duplicate(obj); }

/// Whether every one of the doubles \p xExpr holds is from \p lowerExpr to
/// \p upperExpr, both included; a missing value is not. The setters of a value
/// a row ask it in one pass over the values and without copying them. Numbers
/// held as integers are read as doubles.
static SEXP allWithin(SEXP xExpr, SEXP lowerExpr, SEXP upperExpr) {
  if (!Rf_isReal(xExpr)) {
    SEXP asReal = PROTECT(Rf_coerceVector(xExpr, REALSXP));
    SEXP answer = allWithin(asReal, lowerExpr, upperExpr);
    UNPROTECT(1);
    return answer;
  }
  const double* x = REAL(xExpr);
  const R_xlen_t length = XLENGTH(xExpr);
  const double lower = Rf_asReal(lowerExpr), upper = Rf_asReal(upperExpr);

  // four at a time without a branch among them, which gcc vectorizes at -O2
  R_xlen_t i = 0;
  for (; i + 4 <= length; i += 4) {
    int outside = 0;
    for (int k = 0; k < 4; ++k)
      outside |= !((x[i + k] >= lower) & (x[i + k] <= upper));
    if (outside) return Rf_ScalarLogical(FALSE);
  }
  for (; i < length; ++i)
    if (!(x[i] >= lower && x[i] <= upper)) return Rf_ScalarLogical(FALSE);
  return Rf_ScalarLogical(TRUE);
}

static SEXP setSIMDInstructionSet(SEXP i) {
  misc_simd_setSIMDInstructionSet(
    static_cast<misc_simd_instructionSet>(INTEGER(i)[0])
  );
  return R_NilValue;
}

/// The C library's function name at each x, or atan2(y, x), as the Polya-Gamma
/// bounds call it, for the test of the accuracy those bounds assume. name is
/// one of exp, expm1, log, log1p, sinh, cosh, tanh, atan2, sin, cos and tan.
static SEXP mathLibrary(SEXP nameExpr, SEXP xExpr, SEXP yExpr) {
  const char* name = CHAR(STRING_ELT(nameExpr, 0));
  static const struct {
    const char* name;
    double (*f)(double);
  } functions[] = {
    {"exp", [](double v) { return std::exp(v); }},
    {"expm1", [](double v) { return std::expm1(v); }},
    {"log", [](double v) { return std::log(v); }},
    {"log1p", [](double v) { return std::log1p(v); }},
    {"sinh", [](double v) { return std::sinh(v); }},
    {"cosh", [](double v) { return std::cosh(v); }},
    {"tanh", [](double v) { return std::tanh(v); }},
    {"sin", [](double v) { return std::sin(v); }},
    {"cos", [](double v) { return std::cos(v); }},
    {"tan", [](double v) { return std::tan(v); }}
  };
  const R_xlen_t n = XLENGTH(xExpr);
  const double* x = REAL(xExpr);
  SEXP result = PROTECT(Rf_allocVector(REALSXP, n));
  double* r = REAL(result);
  if (std::strcmp(name, "atan2") == 0) {
    if (XLENGTH(yExpr) != n) Rf_error("mathLibrary: x and y differ in length");
    const double* y = REAL(yExpr);
    for (R_xlen_t i = 0; i < n; ++i) r[i] = std::atan2(y[i], x[i]);
    UNPROTECT(1);
    return result;
  }
  for (const auto& entry : functions) {
    if (std::strcmp(name, entry.name) != 0) continue;
    for (R_xlen_t i = 0; i < n; ++i) r[i] = entry.f(x[i]);
    UNPROTECT(1);
    return result;
  }
  UNPROTECT(1);
  Rf_error("mathLibrary: unknown function '%s'", name);
}

/// The engine's standard normal distribution function at each x, for the test
/// that compares it with R's.
static SEXP normalCdf(SEXP xExpr, SEXP lowerTailExpr, SEXP logPExpr) {
  const R_xlen_t n = XLENGTH(xExpr);
  const double* x = REAL(xExpr);
  const int lowerTail = Rf_asLogical(lowerTailExpr);
  const int logP = Rf_asLogical(logPExpr);
  SEXP result = PROTECT(Rf_allocVector(REALSXP, n));
  double* r = REAL(result);
  for (R_xlen_t i = 0; i < n; ++i)
    r[i] = ext_pnorm(x[i], 0.0, 1.0, lowerTail, logP);
  UNPROTECT(1);
  return result;
}

/// Checks x, an integer or double vector, against a bound of rc/bounds.h, for
/// the test of each: the bound's name there without its prefix, and its limit,
/// on the values or, where ofLength, on their number. An error where x fails
/// it, and NULL otherwise.
static SEXP assertBound(SEXP xExpr, SEXP boundExpr, SEXP limitExpr,
                        SEXP ofLengthExpr) {
  static const struct {
    const char* name;
    int bound;
  } bounds[] = {{"GT", RC_GT},   {"LT", RC_LT}, {"GEQ", RC_GEQ},
                {"LEQ", RC_LEQ}, {"EQ", RC_EQ}, {"NE", RC_NE}};
  const char* name = CHAR(STRING_ELT(boundExpr, 0));
  const bool isInteger = Rf_isInteger(xExpr);
  auto check = isInteger ? rc_assertIntConstraints : rc_assertDoubleConstraints;
  for (const auto& entry : bounds) {
    if (std::strcmp(name, entry.name) != 0) continue;
    if (Rf_asLogical(ofLengthExpr) == TRUE)
      check(xExpr, "x", RC_LENGTH | entry.bound,
            rc_asRLength(Rf_asInteger(limitExpr)), RC_NA | RC_YES, RC_END);
    else if (isInteger)
      check(xExpr, "x", RC_VALUE | entry.bound, Rf_asInteger(limitExpr),
            RC_END);
    else
      check(xExpr, "x", RC_VALUE | entry.bound, Rf_asReal(limitExpr), RC_END);
    return R_NilValue;
  }
  Rf_error("assertBound: unknown bound '%s'", name);
}

static SEXP getMaxSIMDInstructionSet() {
  misc_simd_instructionSet result = misc_simd_getMaxSIMDInstructionSet();

  return Rf_ScalarInteger(static_cast<int>(result));
}

/// list(mode, compiled.isa, simd.level) describing the loaded shared object.
///
/// mode is "reference" when DBARTS_REFERENCE_BUILD was defined at compile
/// time and "shipped" otherwise. Recorded bitwise baselines and seed-locked
/// snapshot values are pinned to the reference build, so this string is what
/// decides whether such a test may run at all; it must never be derived from
/// anything but the macro. simd.level is misc_simd_getMaxSIMDInstructionSet(),
/// the level of the processor, which the R-level SIMD tests read too. The object
/// may carry nothing for it: misc_simd_init() installs what it does carry at or
/// below it.
/// fp.contract is the multiply-add contraction this file's C++ compile ran
/// under: "on" (within one expression only) for the reference build, which
/// configure refuses without -ffp-contract=on, and for clang at its default
/// contraction, which that is; "off" when the target has no fused
/// multiply-add; "fast" otherwise (GCC's default, across statements and per
/// copy of an inline function), where two code paths sharing arithmetic may
/// differ in the last bit. -ffast-math rules out "on" even in the reference
/// build: R places the package's flags before the user's, so the user's
/// -ffast-math wins. An explicit -ffp-contract=fast under clang (or icx,
/// which defines __clang__) defines no macro and still reads "on".
static SEXP buildInfo(void) {
  const char* isaNames[3];
  int numISA = 0;
#ifdef COMPILER_SUPPORTS_AVX
  isaNames[numISA++] = "avx";
#endif
#ifdef COMPILER_SUPPORTS_AVX2
  isaNames[numISA++] = "avx2";
#endif
#ifdef COMPILER_SUPPORTS_NEON
  isaNames[numISA++] = "neon";
#endif

#ifdef DBARTS_REFERENCE_BUILD
  const char* mode = "reference";
#else
  const char* mode = "shipped";
#endif

#if (defined(DBARTS_REFERENCE_BUILD) || defined(__clang__)) && \
  !defined(__FAST_MATH__)
  const char* fpContract = "on";
#elif !defined(__FP_FAST_FMA)
  const char* fpContract = "off";
#else
  const char* fpContract = "fast";
#endif

  SEXP resultExpr = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(resultExpr, 0, Rf_mkString(mode));

  SEXP isaExpr = PROTECT(Rf_allocVector(STRSXP, numISA));
  for (int i = 0; i < numISA; ++i)
    SET_STRING_ELT(isaExpr, i, Rf_mkChar(isaNames[i]));
  SET_VECTOR_ELT(resultExpr, 1, isaExpr);

  SET_VECTOR_ELT(resultExpr, 2,
                 Rf_ScalarInteger(
                   static_cast<int>(misc_simd_getMaxSIMDInstructionSet())));

  SET_VECTOR_ELT(resultExpr, 3, Rf_mkString(fpContract));

  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("mode"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("compiled.isa"));
  SET_STRING_ELT(namesExpr, 2, Rf_mkChar("simd.level"));
  SET_STRING_ELT(namesExpr, 3, Rf_mkChar("fp.contract"));
  Rf_setAttrib(resultExpr, R_NamesSymbol, namesExpr);

  UNPROTECT(3);
  return resultExpr;
}

}

extern "C" {
// every entry is registered through its guard, so no C++ exception leaves a
// .Call entry, whichever file defines it (GuardedEntry)
#define DEF_FUNC(_N_, _F_, _A_) \
  {_N_, (DL_FUNC) &bartcore_bridge::GuardedEntry<&(_F_)>::call, _A_}

static R_CallMethodDef R_callMethods[] = {
  DEF_FUNC("dbarts_bartcore_create", bartcore_create, 6),
  DEF_FUNC("dbarts_bartcore_createDataHandle", bartcore_createDataHandle, 3),
  DEF_FUNC("dbarts_bartcore_createFromHandle", bartcore_createFromHandle, 8),
  DEF_FUNC("dbarts_bartcore_setCounts", bartcore_setCounts, 2),
  DEF_FUNC("dbarts_bartcore_setCategoryOffset", bartcore_setCategoryOffset, 2),
  DEF_FUNC("dbarts_bartcore_setCategoryTestOffset",
           bartcore_setCategoryTestOffset, 2),
  DEF_FUNC("dbarts_bartcore_setForestBasis", bartcore_setForestBasis, 4),
  DEF_FUNC("dbarts_bartcore_setForestWeights", bartcore_setForestWeights, 3),
  DEF_FUNC("dbarts_bartcore_setActiveRows", bartcore_setActiveRows, 5),
  DEF_FUNC("dbarts_bartcore_numForests", bartcore_numForests, 1),
  DEF_FUNC("dbarts_bartcore_categoryCounts", bartcore_categoryCounts, 1),
  DEF_FUNC("dbarts_bartcore_numTestObservations",
           bartcore_numTestObservations, 1),
  DEF_FUNC("dbarts_bartcore_numTreesInForest", bartcore_numTreesInForest, 2),
  DEF_FUNC("dbarts_bartcore_getForestAmplitudes", bartcore_getForestAmplitudes, 2),
  DEF_FUNC("dbarts_bartcore_getForestFits", bartcore_getForestFits, 2),
  DEF_FUNC("dbarts_bartcore_getFitsWithoutOffset",
           bartcore_getFitsWithoutOffset, 1),
  DEF_FUNC("dbarts_bartcore_getVariance", bartcore_getVariance, 2),
  DEF_FUNC("dbarts_bartcore_getLeafPrior", bartcore_getLeafPrior, 2),
  DEF_FUNC("dbarts_bartcore_setLeafPrior", bartcore_setLeafPrior, 3),
  DEF_FUNC("dbarts_bartcore_setForestK", bartcore_setForestK, 2),
  DEF_FUNC("dbarts_bartcore_setForestSd", bartcore_setForestSd, 3),
  DEF_FUNC("dbarts_bartcore_setForestCoefficient", bartcore_setForestCoefficient,
           5),
  DEF_FUNC("dbarts_bartcore_setForestTreePrior", bartcore_setForestTreePrior,
           4),
  DEF_FUNC("dbarts_bartcore_getForestVariableCounts",
           bartcore_getForestVariableCounts, 2),
  DEF_FUNC("dbarts_bartcore_run", bartcore_run, 8),
  DEF_FUNC("dbarts_checkFitCallback", bartcore_checkFitCallback, 2),
  DEF_FUNC("dbarts_testFitCallback", bartcore_testFitCallback, 1),
  DEF_FUNC("dbarts_testFitCallbackFailure", bartcore_testFitCallbackFailure, 0),
  DEF_FUNC("dbarts_bartcore_runWithCallback", bartcore_runWithCallback, 6),
  DEF_FUNC("dbarts_bartcore_setMonotoneCountHooks",
           bartcore_setMonotoneCountHooks, 3),
  DEF_FUNC("dbarts_bartcore_setOffset", bartcore_setOffset, 3),
  DEF_FUNC("dbarts_bartcore_setResponse", bartcore_setResponse, 4),
  DEF_FUNC("dbarts_bartcore_setSigma", bartcore_setSigma, 2),
  DEF_FUNC("dbarts_bartcore_setData", bartcore_setData, 7),
  DEF_FUNC("dbarts_bartcore_getMissingSeen", bartcore_getMissingSeen, 1),
  DEF_FUNC("dbarts_bartcore_setTestPredictor", bartcore_setTestPredictor, 2),
  DEF_FUNC("dbarts_bartcore_setTestOffset", bartcore_setTestOffset, 2),
  DEF_FUNC("dbarts_bartcore_setTestPredictorAndOffset",
           bartcore_setTestPredictorAndOffset, 3),
  DEF_FUNC("dbarts_bartcore_setWeights", bartcore_setWeights, 5),
  DEF_FUNC("dbarts_bartcore_setPredictor", bartcore_setPredictor, 7),
  DEF_FUNC("dbarts_bartcore_updatePredictor", bartcore_updatePredictor, 8),
  DEF_FUNC("dbarts_bartcore_updatePredictorPerObservation",
           bartcore_updatePredictorPerObservation, 4),
  DEF_FUNC("dbarts_bartcore_updatePredictorPerObservationJointly",
           bartcore_updatePredictorPerObservationJointly, 4),
  DEF_FUNC("dbarts_bartcore_setCutPoints", bartcore_setCutPoints, 5),
  DEF_FUNC("dbarts_bartcore_getSigmas", bartcore_getSigmas, 1),
  DEF_FUNC("dbarts_bartcore_getShape", bartcore_getShape, 1),
  DEF_FUNC("dbarts_bartcore_getLatentStepCounts",
           bartcore_getLatentStepCounts, 1),
  DEF_FUNC("dbarts_bartcore_setLatentMethod", bartcore_setLatentMethod, 2),
  DEF_FUNC("dbarts_bartcore_setLatentTestSettings",
           bartcore_setLatentTestSettings, 4),
  DEF_FUNC("dbarts_bartcore_leafCovariateInfiniteMessage",
           bartcore_leafCovariateInfiniteMessage, 4),
  DEF_FUNC("dbarts_bartcore_isValidPointer", bartcore_isValidPointer, 1),
  DEF_FUNC("dbarts_bartcore_flatSets", bartcore_flatSets, 1),
  DEF_FUNC("dbarts_bartcore_clearFlatSets", bartcore_clearFlatSets, 1),
  DEF_FUNC("dbarts_bartcore_flatSigma", bartcore_flatSigma, 1),
  DEF_FUNC("dbarts_bartcore_clearFlatSigma", bartcore_clearFlatSigma, 1),
  DEF_FUNC("dbarts_bartcore_getLatents", bartcore_getLatents, 2),
  DEF_FUNC("dbarts_bartcore_drawLatents", bartcore_drawLatents, 10),
  DEF_FUNC("dbarts_bartcore_workingResponse", bartcore_workingResponse, 6),
  DEF_FUNC("dbarts_bartcore_predict", bartcore_predict, 4),
  DEF_FUNC("dbarts_bartcore_predictPerForest", bartcore_predictPerForest, 4),
  DEF_FUNC("dbarts_bartcore_getTrees", bartcore_getTrees, 8),
  DEF_FUNC("dbarts_bartcore_storeState", bartcore_storeState, 1),
  DEF_FUNC("dbarts_bartcore_setState", bartcore_setState, 6),
  DEF_FUNC("dbarts_bartcore_installForests", bartcore_installForests, 6),
  DEF_FUNC("dbarts_bartcore_anchor", bartcore_anchor, 2),
  DEF_FUNC("dbarts_bartcore_derivedRecords", bartcore_derivedRecords, 2),
  DEF_FUNC("dbarts_bartcore_sampleTreesFromPrior",
           bartcore_sampleTreesFromPrior, 1),
  DEF_FUNC("dbarts_bartcore_sampleLeafParametersFromPrior",
           bartcore_sampleLeafParametersFromPrior, 1),
  DEF_FUNC("dbarts_bartcore_sampleVarianceForestFromPrior",
           bartcore_sampleVarianceForestFromPrior, 1),
  DEF_FUNC("dbarts_bartcore_sampleHyperparametersFromPrior",
           bartcore_sampleHyperparametersFromPrior, 2),
  DEF_FUNC("dbarts_bartcore_growFromRoot", bartcore_growFromRoot, 2),
  DEF_FUNC("dbarts_bartcore_printTrees", bartcore_printTrees, 4),
  DEF_FUNC("dbarts_bartcore_setControl", bartcore_setControl, 2),
  DEF_FUNC("dbarts_bartcore_setModel", bartcore_setModel, 4),
  DEF_FUNC("dbarts_bartcore_setModelForests", bartcore_setModelForests, 7),
  DEF_FUNC("dbarts_bartcore_setFittingLeafPrior",
           bartcore_setFittingLeafPrior, 2),
  DEF_FUNC("dbarts_bartcore_setMoveSettings", bartcore_setMoveSettings, 3),
  DEF_FUNC("dbarts_bartcore_getSumsOfSquaredResiduals",
           bartcore_getSumsOfSquaredResiduals, 1),
  DEF_FUNC("dbarts_finalize", finalize, 0),
  DEF_FUNC("dbarts_deepCopy", deepCopy, 1),
  DEF_FUNC("dbarts_allWithin", allWithin, 3),
  DEF_FUNC(
    "dbarts_makeModelMatrixFromDataFrame",
    dbarts_makeModelMatrixFromDataFrame,
    2
  ),
  DEF_FUNC("dbarts_linearModelSumOfSquares", dbarts_linearModelSumOfSquares, 4),
  DEF_FUNC("dbarts_guessNumCores", ::guessNumCores, 0),
  DEF_FUNC("dbarts_physicalMemory", ::physicalMemory, 0),
  // experimental
  DEF_FUNC("dbarts_assignInPlace", assignInPlace, 3),
  // below: testing
  DEF_FUNC("dbarts_bartcore_lastPredictPartition",
           bartcore_lastPredictPartition, 0),
  DEF_FUNC("dbarts_bartcore_setPredictParallelCutoff",
           bartcore_setPredictParallelCutoff, 1),
  DEF_FUNC("dbarts_bartcore_lastTestFitPartition",
           bartcore_lastTestFitPartition, 0),
  DEF_FUNC("dbarts_bartcore_columnStorageIsSparse",
           bartcore_columnStorageIsSparse, 1),
  DEF_FUNC("dbarts_bartcore_setTestStoreHooks", bartcore_setTestStoreHooks, 1),
  DEF_FUNC("dbarts_bartcore_setSweepCheckHook", bartcore_setSweepCheckHook,
           4),
  DEF_FUNC("dbarts_setSIMDInstructionSet", setSIMDInstructionSet, 1),
  DEF_FUNC("dbarts_getMaxSIMDInstructionSet", getMaxSIMDInstructionSet, 0),
  DEF_FUNC("dbarts_buildInfo", buildInfo, 0),
  DEF_FUNC("dbarts_mathLibrary", mathLibrary, 3),
  DEF_FUNC("dbarts_normalCdf", normalCdf, 3),
  DEF_FUNC("dbarts_assertBound", assertBound, 4),

  {NULL, NULL, 0}
};

#undef DEF_FUNC

typedef struct {
  const char* name;
  DL_FUNC function;
} C_CallMethodDef;

// One {name, &function} row per DBARTS_C_API_LIST entry; the header's stubs and
// dbarts's binding asserts expand the same list, so this table cannot drift from
// the declared surface. The exported symbol is itself the guarded entry
// (C_interface.cpp), so nothing is wrapped here. DBARTS_C_API_R_LIST's entries
// have no prototype in the header.
#define DBARTS_API_REGISTER(_R_, _N_, _P_, _A_) {#_N_, (DL_FUNC) &_N_},
extern "C" {
#define DBARTS_R_ENTRY_PROTOTYPE(_R_, _N_, _P_, _A_) _R_ _N_ _P_;
DBARTS_C_API_R_LIST(DBARTS_R_ENTRY_PROTOTYPE)
#undef DBARTS_R_ENTRY_PROTOTYPE
}

static C_CallMethodDef C_callMethods[] = {
  // the flat C API (inst/include/dbarts/dbarts.h), registered under the
  // symbol names themselves
  DBARTS_C_API_LIST(DBARTS_API_REGISTER)
  DBARTS_C_API_R_LIST(DBARTS_API_REGISTER)

  {NULL, 0}
};

#undef DBARTS_API_REGISTER

void attribute_visible R_init_dbarts(DllInfo* info) {
  R_registerRoutines(info, NULL, R_callMethods, NULL, NULL);
  R_useDynamicSymbols(info, static_cast<Rboolean>(FALSE));

  C_CallMethodDef* method = C_callMethods;
  while (method->name != NULL) {
    R_RegisterCCallable("dbarts", method->name, method->function);
    ++method;
  }

  misc_simd_init();
}
}
