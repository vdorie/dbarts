/// \file callbackTest.cpp
/// Compiled fit callbacks for dbarts' own tests, built through dbarts.h as a
/// user's are, and pointers to them of each kind the check of a callback
/// meets, so that no test compiles code.

#include "config.hpp"

#include <atomic>    // atomic
#include <chrono>    // steady_clock, seconds
#include <cmath>     // nan
#include <cstdio>    // snprintf
#include <cstring>   // memcpy, strcmp
#include <stdexcept> // runtime_error
#include <thread>    // yield

#include <external/Rinternals.h>

#include <dbarts/dbarts.h>

#include "R_interface_fitCallback.hpp"

namespace {

/// What the mean callback's context points to.
const double contextValue = 42.0;

/// The chain and draw, from 0 in the fit, at which the failing callbacks fail.
const std::size_t failureChain = 1;
const std::size_t failureDraw = 2;

/// The chains that have reached their failure in the both-chains callback;
/// reset when its pointer is made.
std::atomic<int> numArrived(0);

/// Writes, while the result has room: the mean of the draw's training fits,
/// the value the context points to (NaN without one), and whether the
/// result's structSize is this header's sizeof. A longer result's rest is left
/// unwritten.
int writeMean(const dbarts_draw& draw, dbarts_draw_result& result) noexcept {
  const std::size_t numFits =
    draw.numObservations * draw.numFittedValuesPerObservation;
  double sum = 0.0;
  for (std::size_t i = 0; i < numFits; ++i) sum += draw.train[i];
  const double values[] = {
    sum / static_cast<double>(numFits),
    result.context != NULL ? *static_cast<const double*>(result.context)
                           : std::nan(""),
    static_cast<double>(result.structSize == sizeof(dbarts_draw_result))};
  for (std::size_t i = 0; i < result.length && i < 3; ++i)
    result.values[i] = values[i];
  return 0;
}

/// Writes the draw's chain and draw indices, while the result has room.
int writeIndex(const dbarts_draw& draw, dbarts_draw_result& result) noexcept {
  const double values[] = {static_cast<double>(draw.chainIndex),
                           static_cast<double>(draw.drawIndex)};
  for (std::size_t i = 0; i < result.length && i < 2; ++i)
    result.values[i] = values[i];
  return 0;
}

/// Writes whether the draw carries the log-likelihood.
int writeHasLogLikelihood(const dbarts_draw& draw,
                          dbarts_draw_result& result) noexcept {
  result.values[0] = draw.logLikelihood != NULL;
  return 0;
}

/// Writes, for each of the draw's eleven channel fields in the header's order,
/// whether it is non-NULL, while the result has room.
int writeChannels(const dbarts_draw& draw,
                  dbarts_draw_result& result) noexcept {
  const void* const fields[] = {
    draw.train,        draw.test,      draw.varianceFits,
    draw.varianceTestFits, draw.forestFits, draw.glue,
    draw.splitProbabilities, draw.logLikelihood, draw.ordinalThresholds,
    draw.varcount,     draw.latents};
  for (std::size_t i = 0; i < result.length && i < 11; ++i)
    result.values[i] = fields[i] != NULL;
  return 0;
}

/// Writes nothing, so that only the call is timed.
int doNothing(const dbarts_draw&, dbarts_draw_result&) noexcept { return 0; }

bool failsAt(const dbarts_draw& draw) {
  return draw.chainIndex == failureChain && draw.drawIndex == failureDraw;
}

/// writeIndex, returning -1, the header's failure, at the failure's draw.
int failAtFailure(const dbarts_draw& draw,
                  dbarts_draw_result& result) noexcept {
  writeIndex(draw, result);
  return failsAt(draw) ? -1 : 0;
}

/// writeIndex, returning 3, a value the header reserves, at the failure's
/// draw.
int returnAtFailure(const dbarts_draw& draw,
                    dbarts_draw_result& result) noexcept {
  writeIndex(draw, result);
  return failsAt(draw) ? 3 : 0;
}

/// writeIndex, throwing at the failure's draw, as a callback that breaks the
/// contract does.
int throwAtFailure(const dbarts_draw& draw, dbarts_draw_result& result) {
  writeIndex(draw, result);
  if (failsAt(draw)) throw std::runtime_error("a failure thrown for testing");
  return 0;
}

/// writeIndex, returning -1 on the first chain at draw 3 and on the second at
/// draw 2 (from 1). Each waits there, up to two seconds, for the other to
/// arrive, so both fail when the chains run at once; run one after the other,
/// the first fails alone.
int failOnBothChains(const dbarts_draw& draw,
                     dbarts_draw_result& result) noexcept {
  writeIndex(draw, result);
  if (draw.drawIndex != (draw.chainIndex == 0 ? 2 : 1)) return 0;
  ++numArrived;
  const auto deadline =
    std::chrono::steady_clock::now() + std::chrono::seconds(2);
  while (numArrived.load() < 2 && std::chrono::steady_clock::now() < deadline)
    std::this_thread::yield();
  return -1;
}

/// A pointer to writeMean tagged \p tag, holding the function's address as
/// dbarts_makeFitCallbackPointer's pointer does, or untagged for a NULL \p tag.
SEXP makeTaggedPointer(const char* tag) {
  const dbarts_fit_callback function = writeMean;
  SEXP address = PROTECT(Rf_allocVector(RAWSXP, sizeof function));
  std::memcpy(RAW(address), &function, sizeof function);
  SEXP result = R_MakeExternalPtr(
    RAW(address), tag == NULL ? R_NilValue : Rf_install(tag), address);
  UNPROTECT(1);
  return result;
}

/// The untagged pointer to writeMean, shaped as RcppXPtrUtils::cppXPtr()
/// builds one: the return type and arguments recorded as text, \p type and
/// the \p numArguments of \p arguments.
SEXP makeRecordedPointer(const char* type, const char* const* arguments,
                         std::size_t numArguments) {
  SEXP result = PROTECT(makeTaggedPointer(NULL));
  Rf_setAttrib(result, R_ClassSymbol, Rf_mkString("XPtr"));
  Rf_setAttrib(result, Rf_install("type"), Rf_mkString(type));
  Rf_setAttrib(result, Rf_install("fname"), Rf_mkString("writeMean"));
  SEXP argumentsExpr =
    PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(numArguments)));
  for (std::size_t i = 0; i < numArguments; ++i)
    SET_STRING_ELT(argumentsExpr, static_cast<R_xlen_t>(i),
                   Rf_mkChar(arguments[i]));
  Rf_setAttrib(result, Rf_install("args"), argumentsExpr);
  UNPROTECT(2);
  return result;
}

/// The kinds dbarts_makeFitCallbackPointer builds with no context.
struct HelperKind {
  const char* name;
  dbarts_fit_callback function;
};

const HelperKind helperKinds[] = {
  {"index", writeIndex},       {"loglik", writeHasLogLikelihood},
  {"channels", writeChannels}, {"noop", doNothing},
  {"negative", failAtFailure}, {"positive", returnAtFailure},
  {"throw", throwAtFailure},   {"both", failOnBothChains}};

} // namespace

/// The pointer to the test callback \p kindExpr names. "mean", with a context,
/// from dbarts_makeFitCallbackPointer; "recorded", "recorded-after" and
/// "recorded-unnamed", mean shaped as cppXPtr's pointer, its arguments recorded
/// as cppXPtr records them, the second with "T const&" and the third with no
/// parameter names and a leading "::"; "index", "loglik", "channels" and
/// "noop"; "negative", "positive" and "throw", which fail at chain 2, draw 3;
/// and "both", which fails on both chains. And pointers dbarts refuses:
/// "text", recording the arguments of the flat API's draw callback;
/// "recorded-double", recording the return type double; "recorded-three",
/// recording a third argument after the two expected; "major", mean tagged
/// with a major one past this header's; "foreign", tagged as stan4bart's
/// compiled callback; and "bare", with no tag and no attributes.
extern "C" SEXP bartcore_testFitCallback(SEXP kindExpr) {
  if (!Rf_isString(kindExpr) || XLENGTH(kindExpr) != 1)
    Rf_error("internal error: kind must be a string");
  const char* kind = CHAR(STRING_ELT(kindExpr, 0));

  for (const HelperKind& helperKind : helperKinds) {
    if (std::strcmp(kind, helperKind.name) == 0) {
      if (helperKind.function == failOnBothChains) numArrived = 0;
      return dbarts_makeFitCallbackPointer(helperKind.function, R_NilValue);
    }
  }
  if (std::strcmp(kind, "mean") == 0) {
    SEXP context = PROTECT(R_MakeExternalPtr(
      const_cast<double*>(&contextValue), R_NilValue, R_NilValue));
    SEXP result = dbarts_makeFitCallbackPointer(writeMean, context);
    UNPROTECT(1);
    return result;
  }

  const char* const expected[] = {"const dbarts_draw& draw",
                                  "dbarts_draw_result& result", "int extra"};
  if (std::strcmp(kind, "recorded") == 0)
    return makeRecordedPointer("int", expected, 2);
  if (std::strcmp(kind, "recorded-double") == 0)
    return makeRecordedPointer("double", expected, 2);
  if (std::strcmp(kind, "recorded-three") == 0)
    return makeRecordedPointer("int", expected, 3);
  if (std::strcmp(kind, "recorded-after") == 0) {
    const char* const arguments[] = {"dbarts_draw const& d",
                                     "dbarts_draw_result& r"};
    return makeRecordedPointer("int", arguments, 2);
  }
  if (std::strcmp(kind, "recorded-unnamed") == 0) {
    const char* const arguments[] = {"const ::dbarts_draw&",
                                     "::dbarts_draw_result&"};
    return makeRecordedPointer("int", arguments, 2);
  }
  if (std::strcmp(kind, "text") == 0) {
    const char* const arguments[] = {"void* context",
                                     "const dbarts_draw* draw"};
    return makeRecordedPointer("int", arguments, 2);
  }
  if (std::strcmp(kind, "major") == 0) {
    char tag[64];
    std::snprintf(tag, sizeof tag, "%s%d", DBARTS_FIT_CALLBACK_TAG_PREFIX,
                  DBARTS_C_API_MAJOR + 1);
    return makeTaggedPointer(tag);
  }
  if (std::strcmp(kind, "foreign") == 0)
    return makeTaggedPointer("stan4bart_callback 1");
  if (std::strcmp(kind, "bare") == 0) return makeTaggedPointer(NULL);
  Rf_error("internal error: no test callback '%s'", kind);
  return R_NilValue; // not reached
}
