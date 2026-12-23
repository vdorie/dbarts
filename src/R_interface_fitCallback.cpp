#include "config.hpp"
#include "R_interface_fitCallback.hpp"

#include <algorithm> // find_if_not, remove_if
#include <cctype>    // isalnum, isspace
#include <cstdio>    // snprintf
#include <cstring>   // memcpy, strcmp, strlen, strncmp
#include <exception> // exception
#include <string>

using std::size_t;

namespace {

/// A channel's name, as its field in dbarts_draw, and its flag.
struct ChannelName {
  const char* name;
  unsigned int flag;
};

constexpr ChannelName channelNames[] = {
  {"train", DBARTS_DRAW_TRAIN},
  {"test", DBARTS_DRAW_TEST},
  {"varianceFits", DBARTS_DRAW_VARIANCE},
  {"varianceTestFits", DBARTS_DRAW_VARIANCE},
  {"forestFits", DBARTS_DRAW_FOREST_FITS},
  {"glue", DBARTS_DRAW_GLUE},
  {"splitProbabilities", DBARTS_DRAW_SPLIT_PROBABILITIES},
  {"logLikelihood", DBARTS_DRAW_LOG_LIKELIHOOD},
  {"ordinalThresholds", DBARTS_DRAW_ORDINAL_THRESHOLDS},
  {"varcount", DBARTS_DRAW_VARCOUNT},
  {"latents", DBARTS_DRAW_LATENTS}};

constexpr unsigned int namedChannels() {
  unsigned int flags = 0;
  for (const ChannelName& channel : channelNames) flags |= channel.flag;
  return flags;
}
static_assert(namedChannels() == DBARTS_DRAW_ALL,
              "a channel of DBARTS_DRAW_CHANNEL_LIST has no name in R");

/// The signature a cppXPtr pointer must record, as its refusal quotes it.
constexpr const char* expectedSignature =
  "int f(const dbarts_draw& draw, dbarts_draw_result& result)";

/// The argument text cppXPtr records, \p text, read as a type: up to and
/// including its last '&' (dropping the parameter name, present or not), a
/// trailing const moved to the front, a leading "::" on the type name dropped,
/// and white space removed. Text with no '&' is kept whole, which no expected
/// argument then matches.
std::string normalizeRecordedArgument(const char* text) {
  std::string type(text);
  const size_t ampersand = type.rfind('&');
  const bool isReference = ampersand != std::string::npos;
  if (isReference) type.erase(ampersand);

  const auto isSpace = [](char c) {
    return std::isspace(static_cast<unsigned char>(c)) != 0;
  };
  const auto isIdentifier = [](char c) {
    return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_';
  };
  const auto trim = [&isSpace](std::string& s) {
    s.erase(s.begin(), std::find_if_not(s.begin(), s.end(), isSpace));
    s.erase(std::find_if_not(s.rbegin(), s.rend(), isSpace).base(), s.end());
  };
  trim(type);
  bool isConst = false;
  if (type.compare(0, 5, "const") == 0 &&
      (type.size() == 5 || !isIdentifier(type[5]))) {
    isConst = true;
    type.erase(0, 5);
  } else if (type.size() > 5 &&
             type.compare(type.size() - 5, 5, "const") == 0 &&
             !isIdentifier(type[type.size() - 6])) {
    isConst = true;
    type.erase(type.size() - 5);
  }
  trim(type);
  if (type.compare(0, 2, "::") == 0) type.erase(0, 2);
  type.erase(std::remove_if(type.begin(), type.end(), isSpace), type.end());
  return (isConst ? "const " : "") + type + (isReference ? "&" : "");
}

/// Whether the type and argument texts cppXPtr records, \p typeExpr and
/// \p argsExpr, name dbarts_fit_callback's type, up to the spellings
/// normalizeRecordedArgument reads alike. cppXPtr records the return type's
/// words one space apart and cannot compile one with "static" or "inline".
/// Writes the signature as recorded to \p recorded.
bool recordedTypeMatches(SEXP typeExpr, SEXP argsExpr, std::string& recorded) {
  static const char* const expectedArguments[] = {"const dbarts_draw&",
                                                  "dbarts_draw_result&"};
  const size_t numExpected =
    sizeof expectedArguments / sizeof expectedArguments[0];
  const char* type = CHAR(STRING_ELT(typeExpr, 0));
  const size_t numArguments = static_cast<size_t>(XLENGTH(argsExpr));
  recorded.assign(type).append(" f(");
  bool matches = std::strcmp(type, "int") == 0 && numArguments == numExpected;
  for (size_t i = 0; i < numArguments; ++i) {
    const char* argument = CHAR(STRING_ELT(argsExpr, static_cast<R_xlen_t>(i)));
    if (i > 0) recorded.append(", ");
    recorded.append(argument);
    if (i < numExpected)
      matches = matches &&
        normalizeRecordedArgument(argument) == expectedArguments[i];
  }
  recorded.append(")");
  return matches;
}

/// The context held by a pointer from dbarts_makeFitCallbackPointer, which
/// holds the function's address and the context; cppXPtr's holds nothing, and
/// has R_NilValue for a context.
SEXP heldContext(SEXP pointerExpr) {
  SEXP heldExpr = R_ExternalPtrProtected(pointerExpr);
  return TYPEOF(heldExpr) == VECSXP && XLENGTH(heldExpr) == 2
           ? VECTOR_ELT(heldExpr, 1)
           : R_NilValue;
}

/// What \p expr is, in the words of an R user and with its article.
const char* describeType(SEXP expr) {
  switch (TYPEOF(expr)) {
  case LGLSXP: return "a logical vector";
  case INTSXP:
  case REALSXP: return "a numeric vector";
  case CPLXSXP: return "a complex vector";
  case STRSXP: return "a character vector";
  case RAWSXP: return "a raw vector";
  case VECSXP:
    return Rf_inherits(expr, "data.frame") ? "a data frame" : "a list";
  case CLOSXP:
  case BUILTINSXP:
  case SPECIALSXP: return "a function";
  case ENVSXP: return "an environment";
  case SYMSXP: return "a name";
  case LANGSXP: return "a call";
  case S4SXP: return "an S4 object";
  default: return "an object of another kind";
  }
}

/// Raises the refusal of \p pointerExpr unless it is a fit callback pointer
/// this dbarts can call. Every refusal is raised with no call, so it reads as
/// the refusal of the function the argument was given to.
void checkFitCallbackPointer(SEXP pointerExpr) {
  if (TYPEOF(pointerExpr) != EXTPTRSXP)
    Rf_errorcall(R_NilValue, "'callback' must be an external pointer to a "
                 "compiled function; see ?bart");
  if (R_ExternalPtrAddr(pointerExpr) == NULL)
    Rf_errorcall(R_NilValue, "'callback' points to no function, as a pointer "
                 "restored from a saved session does; create it again in "
                 "this session");

  SEXP tagExpr = R_ExternalPtrTag(pointerExpr);
  const char* tag = TYPEOF(tagExpr) == SYMSXP ? CHAR(PRINTNAME(tagExpr)) : NULL;
  const size_t prefixLength = std::strlen(DBARTS_FIT_CALLBACK_TAG_PREFIX);
  if (tag != NULL &&
      std::strncmp(tag, DBARTS_FIT_CALLBACK_TAG_PREFIX, prefixLength) == 0) {
    if (std::strcmp(tag, DBARTS_FIT_CALLBACK_TAG) != 0)
      Rf_errorcall(R_NilValue, "'callback' was built against version %s of "
                   "dbarts.h, and this dbarts takes version %d; rebuild it "
                   "against the installed dbarts", tag + prefixLength,
                   DBARTS_C_API_MAJOR);
    SEXP contextExpr = heldContext(pointerExpr);
    if (contextExpr != R_NilValue && TYPEOF(contextExpr) != EXTPTRSXP)
      Rf_errorcall(R_NilValue, "the context of 'callback' must be an external "
                   "pointer or NULL; it is %s", describeType(contextExpr));
    return;
  }

  // cppXPtr leaves no tag and records the types as text
  SEXP typeExpr = PROTECT(Rf_getAttrib(pointerExpr, Rf_install("type")));
  SEXP argsExpr = PROTECT(Rf_getAttrib(pointerExpr, Rf_install("args")));
  if (tagExpr == R_NilValue && Rf_isString(typeExpr) &&
      XLENGTH(typeExpr) == 1 && Rf_isString(argsExpr)) {
    // copied out of the string, whose destructor a raise would skip
    char recordedText[1024];
    bool matches;
    {
      std::string recorded;
      matches = recordedTypeMatches(typeExpr, argsExpr, recorded);
      std::snprintf(recordedText, sizeof recordedText, "%s", recorded.c_str());
    }
    UNPROTECT(2);
    if (!matches)
      Rf_errorcall(R_NilValue, "'callback' was compiled as '%s', and dbarts "
                   "calls '%s'", recordedText, expectedSignature);
    return;
  }

  Rf_errorcall(R_NilValue, "'callback' is an external pointer that dbarts "
               "cannot call; build one with RcppXPtrUtils::cppXPtr() or with "
               "dbarts_makeFitCallbackPointer() from dbarts/dbarts.h");
}

} // namespace

namespace bartcore_bridge {

unsigned int fitCallbackChannels(SEXP namesExpr) {
  if (Rf_isNull(namesExpr)) return DBARTS_DRAW_ALL;
  if (!Rf_isString(namesExpr))
    Rf_errorcall(R_NilValue, "'callback.channels' must be NULL or a character "
                 "vector of channel names");
  unsigned int flags = 0;
  for (R_xlen_t i = 0; i < XLENGTH(namesExpr); ++i) {
    SEXP nameExpr = STRING_ELT(namesExpr, i);
    const char* name = nameExpr == NA_STRING ? NULL : CHAR(nameExpr);
    const ChannelName* found = NULL;
    for (const ChannelName& channel : channelNames)
      if (name != NULL && std::strcmp(name, channel.name) == 0) found = &channel;
    if (found == NULL) {
      char known[512] = "";
      size_t used = 0;
      for (const ChannelName& channel : channelNames)
        if (used < sizeof known)
          used += static_cast<size_t>(std::snprintf(
            known + used, sizeof known - used, "%s%s", used == 0 ? "" : ", ",
            channel.name));
      Rf_errorcall(R_NilValue, "'callback.channels' has '%s', which is not a "
                   "channel; the channels are %s",
                   name == NULL ? "NA" : name, known);
    }
    flags |= found->flag;
  }
  return flags;
}

FitCallbackRun::FitCallbackRun(SEXP pointerExpr, size_t length, double* values,
                               size_t numSamples, size_t numChains,
                               size_t firstDraw)
  : function_(NULL), context_(NULL), length_(length), values_(values),
    numSamples_(numSamples), firstDraw_(firstDraw), failures_(numChains) {
  // the address holds the function's, in R's memory or on cppXPtr's heap
  std::memcpy(&function_, R_ExternalPtrAddr(pointerExpr), sizeof function_);
  // the check has left the context NULL or an external pointer
  SEXP contextExpr = heldContext(pointerExpr);
  if (contextExpr != R_NilValue) context_ = R_ExternalPtrAddr(contextExpr);
}

int FitCallbackRun::call(void* context, const dbarts_draw* draw) noexcept {
  FitCallbackRun& run = *static_cast<FitCallbackRun*>(context);
  dbarts_draw fitDraw = *draw;
  fitDraw.drawIndex += run.firstDraw_;
  dbarts_draw_result result;
  result.structSize = sizeof(dbarts_draw_result);
  result.length = run.length_;
  result.values = run.values_ +
    (draw->chainIndex * run.numSamples_ + draw->drawIndex) * run.length_;
  result.context = run.context_;

  int status;
  try {
    status = run.function_(fitDraw, result);
  } catch (const std::exception& error) {
    return run.recordFailure(fitDraw, 0, error.what());
  } catch (...) {
    return run.recordFailure(fitDraw, 0, "an unknown exception");
  }
  return status == 0 ? 0 : run.recordFailure(fitDraw, status, NULL);
}

int FitCallbackRun::recordFailure(const dbarts_draw& draw, int status,
                                  const char* what) noexcept {
  CapturedError& failure = failures_[draw.chainIndex];
  if (failure.failed()) return -1;
  if (what != NULL)
    std::snprintf(failure.message, sizeof failure.message,
                  "the compiled callback threw at chain %zu, draw %zu: %s",
                  draw.chainIndex + 1, draw.drawIndex + 1, what);
  else
    std::snprintf(failure.message, sizeof failure.message,
                  "the compiled callback returned %d at chain %zu, draw %zu%s",
                  status, draw.chainIndex + 1, draw.drawIndex + 1,
                  status > 0 ? " (positive values are reserved)" : "");
  failure.status = DBARTS_CALLBACK_FAILED;
  return -1;
}

void FitCallbackRun::takeFailure(CapturedError& into) {
  for (const CapturedError& failure : failures_) {
    if (failure.failed()) {
      into = failure;
      break;
    }
  }
  std::vector<CapturedError>().swap(failures_);
}

} // namespace bartcore_bridge

extern "C" SEXP bartcore_checkFitCallback(SEXP callback, SEXP channels) {
  checkFitCallbackPointer(callback);
  bartcore_bridge::fitCallbackChannels(channels);
  return R_NilValue;
}
