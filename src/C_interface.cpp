// Implementation of the flat C API (inst/include/dbarts/dbarts.h) over the
// bartcore engine, with no R in it: what an entry needs of the program around
// it goes through host.hpp. Under R the entries are registered with
// R_RegisterCCallable in R_interface.cpp. Argument validation is minimal -
// consumers are compiled packages - except where an engine invariant is at
// stake (categorical category codes, column ranges).

#include <dbarts/dbarts.h>

#include <algorithm> // min
#include <cmath> // isfinite
#include <cstddef> // size_t
#include <cstdint> // uint64_t
#include <cstdio> // snprintf
#include <cstring> // memcpy, memmove, strlen
#include <iterator> // size
#include <memory> // unique_ptr
#include <tuple> // tie
#include <type_traits> // is_same
#include <vector>

#include <misc/linearAlgebra.h> // misc_addVectorsInPlace

#include "bridge_core.hpp"
#include "captured_error.hpp"
#include "host.hpp"
#include "sampler_build.hpp"

using std::size_t;
using bartcore_bridge::adoptVector;
using bartcore_bridge::CapturedError;
using bartcore_bridge::isMultiForest;
using bartcore_bridge::lastFailure;
using bartcore_bridge::refuse;
using bartcore_bridge::refuseChainOffsetRederivation;
using bartcore_bridge::refuseEmptyTreeStore;
using bartcore_bridge::refuseMultiForestResponseMutation;
using bartcore_bridge::refuseSavedGPDrawReanchor;
using bartcore_bridge::refuseSparseLeafCovariate;
using bartcore_bridge::refuseTestMissingness;
using bartcore_bridge::responseConduitIsFixed;
using bartcore_bridge::ResponseConduit;
using bartcore_bridge::sigmaIsPinned;
using bartcore_bridge::testFitsAreUndefined;
using bartcore_bridge::refuseNaN;
using bartcore_bridge::refuseNonFinite;
using bartcore_bridge::refuseSwappedResponse;
using bartcore_bridge::validateTestContainerAgainstStore;

namespace {

// dbarts_sampler_t IS the bridge's holder (bridge_core.hpp), so
// the address in an R sampler object's external pointer is the handle dbarts.h
// declares. Nothing is wrapped and nothing is owned here.
inline bartcore::SamplerBase& samplerOf(dbarts_sampler* sampler) {
  return *sampler->sampler;
}
inline const bartcore::SamplerBase& samplerOf(const dbarts_sampler* sampler) {
  return *sampler->sampler;
}

// The test-side entries' shared refusals, in the order the R bridge runs them:
// a designated leaf covariate must be dense (CSC serves no contiguous raw),
// every categorical code is bounded against the STORE's counts, which the
// view's author cannot see, and a test NA is refused wherever the training
// column carried none.
void validateTestSource(const bartcore::SamplerBase& engine,
                        const bartcore::PredictorSource& source,
                        const char* caller) {
  refuseSparseLeafCovariate(engine.shape(), source);
  validateTestContainerAgainstStore(engine.data(), source);
  const bartcore::ColumnStore& store = engine.data();
  refuseTestMissingness(
    source, store.types.data(),
    [&store](size_t j) { return store.hasMissing[j] != 0; }, caller);
}

} // namespace

// Layout lock for dbarts_results (dbarts.h): the growable ABI. Fields append
// monotonically and never reorder, so the library's offsetof matches every
// caller's. Every field's exact offset is pinned (all trailing members are
// pointer-sized), so a mid-struct insertion shifts a downstream offset and
// fails here, a reorder fails at the swapped pair, and the size assert forces
// an author who appends a field to update it (and, once 1.0-0 has shipped,
// bump DBARTS_C_API_MINOR).
static_assert(offsetof(dbarts_results, structSize) == 0);
static_assert(offsetof(dbarts_results, sigma) == sizeof(size_t) + 0 * sizeof(double*));
static_assert(offsetof(dbarts_results, train) == sizeof(size_t) + 1 * sizeof(double*));
static_assert(offsetof(dbarts_results, test) == sizeof(size_t) + 2 * sizeof(double*));
static_assert(offsetof(dbarts_results, varcount) == sizeof(size_t) + 3 * sizeof(double*));
static_assert(offsetof(dbarts_results, k) == sizeof(size_t) + 4 * sizeof(double*));
static_assert(offsetof(dbarts_results, varprobs) == sizeof(size_t) + 5 * sizeof(double*));
static_assert(offsetof(dbarts_results, logLikelihood) == sizeof(size_t) + 6 * sizeof(double*));
static_assert(offsetof(dbarts_results, shape) == sizeof(size_t) + 7 * sizeof(double*));
static_assert(offsetof(dbarts_results, residualDf) == sizeof(size_t) + 8 * sizeof(double*));
static_assert(sizeof(dbarts_results) == sizeof(size_t) + 9 * sizeof(double*),
              "dbarts_results layout changed; update these offsets, and bump "
              "DBARTS_C_API_MINOR if a field was appended after 1.0-0");

// The same lock for the two structs a CALLER fills, whose structSize is read
// against the library's offsets rather than written to the caller's. These
// asserts state the layout a reader can check by eye; the token fold below
// carries the same offsets to the consumer's runtime handshake.
static_assert(offsetof(dbarts_predictor_source, structSize) == 0);
static_assert(offsetof(dbarts_predictor_source, numRows) == 1 * sizeof(size_t));
static_assert(offsetof(dbarts_predictor_source, numColumns) == 2 * sizeof(size_t));
static_assert(offsetof(dbarts_predictor_source, denseValues) == 3 * sizeof(size_t));
static_assert(offsetof(dbarts_predictor_source, numCscColumns) ==
              3 * sizeof(size_t) + 1 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, cscColumnPointers) ==
              4 * sizeof(size_t) + 1 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, cscRowIndices) ==
              4 * sizeof(size_t) + 2 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, cscValues) ==
              4 * sizeof(size_t) + 3 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, columnSources) ==
              4 * sizeof(size_t) + 4 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, columnTypes) ==
              4 * sizeof(size_t) + 5 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, categoryCounts) ==
              4 * sizeof(size_t) + 6 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, referenceCodes) ==
              4 * sizeof(size_t) + 7 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, denseCodes) ==
              4 * sizeof(size_t) + 8 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, numDenseCodeColumns) ==
              4 * sizeof(size_t) + 9 * sizeof(double*));
static_assert(offsetof(dbarts_predictor_source, denseChannels) ==
              5 * sizeof(size_t) + 9 * sizeof(double*));
static_assert(sizeof(dbarts_predictor_source) ==
                5 * sizeof(size_t) + 10 * sizeof(double*),
              "dbarts_predictor_source layout changed; update these offsets");

// The description a creation reads and the facts a sampler reports, whose ints
// and doubles make their offsets no round number: that each is the listed
// fields in the listed order, with nothing between them, is asserted beside its
// fold below. The description ends on a double, so no tail padding can hide an
// appended field from a size test.

// The same lock for the struct the library fills PER DRAW and the callback
// only reads. Only the boundaries are pinned here, since the token fold below
// carries every field's own name and offset and so fails on a reorder or an
// insertion by itself: what these add is the PORTABILITY of the layout. The
// eleven counts and eleven channel pointers are one width and pack without
// padding; the four trailing scalars are pinned against sigma rather than
// against the prefix, because a host that aligns a double more strictly than a
// pointer pads before it - the one thing about this layout that is not the
// same everywhere, and the reason the fold does not carry their offsets.
static_assert(offsetof(dbarts_draw, structSize) == 0);
static_assert(offsetof(dbarts_draw, numOrdinalThresholds) ==
              10 * sizeof(size_t));
static_assert(offsetof(dbarts_draw, train) == 11 * sizeof(size_t));
static_assert(offsetof(dbarts_draw, varcount) ==
              11 * sizeof(size_t) + 9 * sizeof(double*));
static_assert(offsetof(dbarts_draw, latents) ==
              11 * sizeof(size_t) + 10 * sizeof(double*));
static_assert(offsetof(dbarts_draw, k) ==
              offsetof(dbarts_draw, sigma) + 1 * sizeof(double));
static_assert(offsetof(dbarts_draw, shape) ==
              offsetof(dbarts_draw, sigma) + 2 * sizeof(double));
static_assert(offsetof(dbarts_draw, residualDf) ==
              offsetof(dbarts_draw, sigma) + 3 * sizeof(double));
static_assert(sizeof(dbarts_draw) ==
                offsetof(dbarts_draw, sigma) + 4 * sizeof(double),
              "dbarts_draw layout changed; update these offsets, and bump "
              "DBARTS_C_API_MINOR if a field was appended after 1.0-0");

// The chain view the library fills per sweep: three counts, the library's
// pointer and one function pointer per operation, all one width.
static_assert(offsetof(dbarts_chain_view, internal) == 3 * sizeof(size_t));
static_assert(offsetof(dbarts_chain_view, setOffset) ==
              3 * sizeof(size_t) + sizeof(void*));

// The result a compiled fit callback writes through: two counts and two
// pointers, all one width, ending on a pointer so no tail padding can hide an
// appended field from a size test.
static_assert(offsetof(dbarts_draw_result, values) == 2 * sizeof(size_t));
static_assert(sizeof(dbarts_draw_result) ==
                offsetof(dbarts_draw_result, context) + sizeof(void*),
              "dbarts_draw_result layout changed; update these offsets, and "
              "bump DBARTS_C_API_MINOR if a field was appended after 1.0-0");

// Compile-time ABI token, checked against the baked DBARTS_C_API_HASH: FNV-1a
// over the stringized signatures of the two entry lists, then the ABI enums'
// enumerator lists, then the stringized callback types and chain view
// operations, then the layout the compiler gives the structs that cross the
// ABI. Anything it covers moving fails this assert until DBARTS_C_API_HASH is
// re-baked - the mechanical acknowledgment that the ABI changed - and the
// consumer stubs raise on the mismatch at runtime until the consumer is
// rebuilt.
//
// To re-check that the assert still bites: flip one digit of
// DBARTS_C_API_HASH in inst/include/dbarts/dbarts.h and rebuild; the build
// must stop here.
namespace {
constexpr std::uint64_t dbarts_fnv1aPrime = 0x100000001b3ULL;
constexpr std::uint64_t dbarts_fnv1aBasis = 0xcbf29ce484222325ULL;

constexpr std::uint64_t dbarts_fnv1a(std::uint64_t hash, const char* text) {
  while (*text != '\0') {
    hash ^= static_cast<std::uint64_t>(static_cast<unsigned char>(*text));
    hash *= dbarts_fnv1aPrime;
    ++text;
  }
  return hash;
}
constexpr std::uint64_t dbarts_fnv1a(const char* text) {
  return dbarts_fnv1a(dbarts_fnv1aBasis, text);
}
// Integers enter the state a byte at a time, low byte first, extracted by
// SHIFTING and never by reading the object representation: the token is one
// number across hosts, so a big-endian one must fold the same bytes in the
// same order as a little-endian one.
constexpr std::uint64_t dbarts_fnv1aValue(std::uint64_t hash,
                                          std::uint64_t value) {
  for (int i = 0; i != 8; ++i) {
    hash ^= (value >> (8 * i)) & 0xffULL;
    hash *= dbarts_fnv1aPrime;
  }
  return hash;
}

// The ABI structs' fields, in declaration order, for the layout fold. Each
// field's NAME and OFFSET are folded from one token, so the two cannot drift
// apart and a rename moves the token as surely as a reorder does; offsets and
// sizes fold in POINTER UNITS, identical on ILP32, LP64 and LLP64, which is
// what keeps a platform out of the token. Every member, dbarts_draw's scalars
// aside, is pointer-width, which the alignment asserts hold a future author to.
#define DBARTS_RESULTS_FIELDS(X) \
  X(structSize) X(sigma) X(train) X(test) X(varcount) X(k) X(varprobs) \
  X(logLikelihood) X(shape) X(residualDf)
#define DBARTS_PREDICTOR_SOURCE_FIELDS(X) \
  X(structSize) X(numRows) X(numColumns) X(denseValues) X(numCscColumns) \
  X(cscColumnPointers) X(cscRowIndices) X(cscValues) X(columnSources) \
  X(columnTypes) X(categoryCounts) X(referenceCodes) X(denseCodes) \
  X(numDenseCodeColumns) X(denseChannels)
// dbarts_draw splits in two. Its counts and channel pointers fold like the
// other structs' fields, being one width; its four by-value doubles fold by
// NAME, DECLARATION POSITION and sizeof instead, because a double is two
// pointer units on ILP32 and one on LP64 - an offset fold would make the token
// a different number per platform, and the header bakes ONE literal. Position
// plus sizeof still moves the token on a rename, a reorder, an insertion and a
// retype, which is what the offsets buy for the fields above.
#define DBARTS_DRAW_POINTER_FIELDS(X) \
  X(structSize) X(chainIndex) X(drawIndex) X(numObservations) \
  X(numTestObservations) X(numPredictors) X(numFittedValuesPerObservation) \
  X(numVariableCountForests) X(numForests) X(numAmplitudes) \
  X(numOrdinalThresholds) X(train) X(test) X(varianceFits) \
  X(varianceTestFits) X(forestFits) X(glue) X(splitProbabilities) \
  X(logLikelihood) X(ordinalThresholds) X(varcount) X(latents)
// dbarts_sampler_spec, its fields in order: W one of a pointer's width, which
// folds by name and position alone, V an int or a double, which folds its width
// too. Its offsets fold nowhere, so isPacked below holds the list to them.
#define DBARTS_SAMPLER_SPEC_FIELDS(W, V) \
  W(structSize) W(x) W(y) W(trials) W(weights) V(weightsType) W(offset) \
  W(survivalStatus) W(xTest) W(testOffset) V(numCuts) W(maxNumCuts) \
  V(useQuantiles) V(family) V(sigmaEstimate) V(sigmaIsFixed) V(sigmaPriorDf) \
  V(sigmaPriorScale) V(residualDf) W(numCategories) V(shape) V(k) \
  V(nodeScale) V(namedSd) V(kIsDrawn) V(kPriorDf) V(kPriorScale) W(numTrees) \
  V(base) V(power) W(splitProbabilities) V(useDart) V(dartA) V(dartB) \
  V(dartRho) V(dartAlpha) V(dartUpdateAlpha) W(dartUpdateDelay) W(numChains) \
  W(numThreads) W(numThin) V(keepTrees) W(numSamplesToStore) V(verbose) \
  W(printEvery) V(singlePrecisionResidual) V(hasSeed) V(seed) W(chainSeeds) \
  W(categoricalExhaustiveCap) W(testFitParallelCutoff) \
  W(predictParallelCutoff) V(sparseDensityThreshold)
// dbarts_sampler_info: C the caller's fields and W the library's, each of a
// pointer's width, V its ints. The library writes exactly the W and V ones.
#define DBARTS_SAMPLER_INFO_FIELDS(C, W, V) \
  C(structSize) C(forestsLength) C(forestStride) C(forests) \
  W(numObservations) W(numPredictors) W(numTestObservations) W(numChains) \
  W(numForests) W(numSavedSamples) W(numFittedValuesPerObservation) \
  W(numVariableCountForests) V(family) V(kIsSampled) V(usesDart) \
  V(usesVarianceForest) V(usesStudentResidual)
#define DBARTS_FOREST_INFO_FIELDS(X) X(numTrees)
// the chain view's members: its counts and pointer, then one per operation
#define DBARTS_CHAIN_VIEW_OP_FIELD(ret, name, params) X(name)
#define DBARTS_CHAIN_VIEW_FIELDS(X) \
  X(structSize) X(chainIndex) X(numObservations) X(internal) \
  DBARTS_CHAIN_VIEW_OPS(DBARTS_CHAIN_VIEW_OP_FIELD)
#define DBARTS_DRAW_SCALAR_FIELDS(X) \
  X(sigma, 0) X(k, 1) X(shape, 2) X(residualDf, 3)
#define DBARTS_DRAW_RESULT_FIELDS(X) \
  X(structSize) X(length) X(values) X(context)
#define DBARTS_ALIGN_ASSERT(type, field) \
  static_assert(offsetof(type, field) % sizeof(void*) == 0, \
                "flat C API field is not pointer-aligned; the token folds " \
                "offsets in pointer units and would divide it away");
#define X(field) DBARTS_ALIGN_ASSERT(dbarts_results, field)
DBARTS_RESULTS_FIELDS(X)
#undef X
#define X(field) DBARTS_ALIGN_ASSERT(dbarts_predictor_source, field)
DBARTS_PREDICTOR_SOURCE_FIELDS(X)
#undef X
#define X(field) DBARTS_ALIGN_ASSERT(dbarts_draw, field)
DBARTS_DRAW_POINTER_FIELDS(X)
#undef X
#define X(field) DBARTS_ALIGN_ASSERT(dbarts_chain_view, field)
DBARTS_CHAIN_VIEW_FIELDS(X)
#undef X
#define X(field) DBARTS_ALIGN_ASSERT(dbarts_draw_result, field)
DBARTS_DRAW_RESULT_FIELDS(X)
#undef X
#define DBARTS_FOLD_STRUCT(hash, type) \
  dbarts_fnv1aValue(dbarts_fnv1a(hash, #type), sizeof(type) / sizeof(void*))
#define DBARTS_FOLD_FIELD(hash, type, field) \
  dbarts_fnv1aValue(dbarts_fnv1a(hash, #field), \
                    offsetof(type, field) / sizeof(void*))
// name, declaration position, width in bytes: the platform-free fold, for a
// member whose offset is not the same number of pointer units everywhere.
#define DBARTS_FOLD_SCALAR(hash, type, field, position) \
  dbarts_fnv1aValue( \
    dbarts_fnv1aValue(dbarts_fnv1a(hash, #field), position), \
    sizeof(((type*) nullptr)->field))

constexpr std::uint64_t dbarts_drawNumFields = 0
#define X(field) + 1
  DBARTS_DRAW_POINTER_FIELDS(X)
#undef X
#define X(field, position) + 1
  DBARTS_DRAW_SCALAR_FIELDS(X)
#undef X
  ;

/// Where a struct's field lies.
struct FieldPlace {
  size_t offset, size, alignment;
};
#define DBARTS_FIELD_PLACE(type, field) \
  { offsetof(type, field), sizeof(type::field), alignof(decltype(type::field)) },

/// Whether \p fields are, in order, all there is of a struct of \p structSize
/// bytes: each at the first place its alignment allows past the one before, and
/// the last ending the struct, but for the padding that aligns the next one of
/// an array.
template <size_t N>
constexpr bool isPacked(const FieldPlace (&fields)[N], size_t structSize) {
  auto aligned = [](size_t end, size_t alignment) {
    return (end + alignment - 1) / alignment * alignment;
  };
  size_t end = 0, widest = 1;
  for (const FieldPlace& field : fields) {
    if (field.offset != aligned(end, field.alignment)) return false;
    end = field.offset + field.size;
    if (field.alignment > widest) widest = field.alignment;
  }
  return aligned(end, widest) == structSize;
}

#define X(field) DBARTS_FIELD_PLACE(dbarts_sampler_spec, field)
constexpr FieldPlace dbarts_specPlaces[] = { DBARTS_SAMPLER_SPEC_FIELDS(X, X) };
#undef X
static_assert(isPacked(dbarts_specPlaces, sizeof(dbarts_sampler_spec)),
              "dbarts_sampler_spec layout changed; update "
              "DBARTS_SAMPLER_SPEC_FIELDS, and bump DBARTS_C_API_MINOR if a "
              "field was appended after 1.0-0");
#define X(field) DBARTS_FIELD_PLACE(dbarts_sampler_info, field)
constexpr FieldPlace dbarts_infoPlaces[] = {
  DBARTS_SAMPLER_INFO_FIELDS(X, X, X) };
#undef X
static_assert(isPacked(dbarts_infoPlaces, sizeof(dbarts_sampler_info)),
              "dbarts_sampler_info layout changed; update "
              "DBARTS_SAMPLER_INFO_FIELDS, and bump DBARTS_C_API_MINOR if a "
              "field was appended after 1.0-0");
#define X(field) DBARTS_FIELD_PLACE(dbarts_forest_info, field)
constexpr FieldPlace dbarts_forestInfoPlaces[] = { DBARTS_FOREST_INFO_FIELDS(X) };
#undef X
static_assert(isPacked(dbarts_forestInfoPlaces, sizeof(dbarts_forest_info)),
              "dbarts_forest_info layout changed; update "
              "DBARTS_FOREST_INFO_FIELDS, and bump DBARTS_C_API_MINOR if a "
              "field was appended after 1.0-0");
#define DBARTS_WIDTH_ASSERT(type, field) \
  static_assert(sizeof(type::field) == sizeof(void*), \
                #field " is listed as of a pointer's width and is not");
#define X(field) DBARTS_WIDTH_ASSERT(dbarts_sampler_spec, field)
#define Y(field)
DBARTS_SAMPLER_SPEC_FIELDS(X, Y)
#undef X
#define X(field) DBARTS_WIDTH_ASSERT(dbarts_sampler_info, field)
DBARTS_SAMPLER_INFO_FIELDS(X, X, Y)
#undef X
#undef Y

constexpr std::uint64_t dbarts_foldLayout(std::uint64_t hash) {
  hash = DBARTS_FOLD_STRUCT(hash, dbarts_results);
#define X(field) hash = DBARTS_FOLD_FIELD(hash, dbarts_results, field);
  DBARTS_RESULTS_FIELDS(X)
#undef X
  hash = DBARTS_FOLD_STRUCT(hash, dbarts_predictor_source);
#define X(field) hash = DBARTS_FOLD_FIELD(hash, dbarts_predictor_source, field);
  DBARTS_PREDICTOR_SOURCE_FIELDS(X)
#undef X
  // the description of a sampler: its name and field count, and each field's
  // name, position and, for an int or a double, width
  hash = dbarts_fnv1aValue(dbarts_fnv1a(hash, "dbarts_sampler_spec"),
                           std::size(dbarts_specPlaces));
  std::uint64_t position = 0;
#define X(field) \
  hash = dbarts_fnv1aValue(dbarts_fnv1a(hash, #field), position++);
#define Y(field) \
  hash = DBARTS_FOLD_SCALAR(hash, dbarts_sampler_spec, field, position++);
  DBARTS_SAMPLER_SPEC_FIELDS(X, Y)
#undef Y
  // a sampler's facts and a forest's, on the same terms
  hash = dbarts_fnv1aValue(dbarts_fnv1a(hash, "dbarts_sampler_info"),
                           std::size(dbarts_infoPlaces));
  position = 0;
#define Y(field) \
  hash = DBARTS_FOLD_SCALAR(hash, dbarts_sampler_info, field, position++);
  DBARTS_SAMPLER_INFO_FIELDS(X, X, Y)
#undef Y
  hash = dbarts_fnv1aValue(dbarts_fnv1a(hash, "dbarts_forest_info"),
                           std::size(dbarts_forestInfoPlaces));
  position = 0;
  DBARTS_FOREST_INFO_FIELDS(X)
#undef X
  // the per-draw struct: its name and FIELD COUNT rather than its sizeof, for
  // the same reason its scalars fold by position - the size is not one number
  // of pointer units across platforms once a by-value double is in it
  hash = dbarts_fnv1aValue(dbarts_fnv1a(hash, "dbarts_draw"),
                           dbarts_drawNumFields);
#define X(field) hash = DBARTS_FOLD_FIELD(hash, dbarts_draw, field);
  DBARTS_DRAW_POINTER_FIELDS(X)
#undef X
#define X(field, position) \
  hash = DBARTS_FOLD_SCALAR(hash, dbarts_draw, field, position);
  DBARTS_DRAW_SCALAR_FIELDS(X)
#undef X
  hash = DBARTS_FOLD_STRUCT(hash, dbarts_chain_view);
#define X(field) hash = DBARTS_FOLD_FIELD(hash, dbarts_chain_view, field);
  DBARTS_CHAIN_VIEW_FIELDS(X)
#undef X
  hash = DBARTS_FOLD_STRUCT(hash, dbarts_draw_result);
#define X(field) hash = DBARTS_FOLD_FIELD(hash, dbarts_draw_result, field);
  DBARTS_DRAW_RESULT_FIELDS(X)
#undef X
  return hash;
}

// "NAME=VALUE;" per enumerator.
#define DBARTS_ENUMERATOR_TEXT(name, value) #name "=" #value ";"
// "NAME=VALUE:words;" per status, the words being part of what a status is
#define DBARTS_STATUS_TEXT(name, value, words) #name "=" #value ":" words ";"
// "returnType (*name)(parameterList);" per callback type or view operation,
// so a parameter retyped at the same width moves the token as a signature in
// DBARTS_C_API_LIST does.
#define DBARTS_FUNCTION_TYPE_TEXT(ret, name, params) \
  #ret " (*" #name ")" #params ";"

// The signature half alone, baked privately so a failed build says WHICH half
// moved: both asserts firing means the entry-point list changed, the combined
// one alone means the ABI moved underneath unchanged signatures (a struct's
// layout, an enumerator, a callback type or view operation).
constexpr std::uint64_t dbarts_apiSignatureToken =
  dbarts_fnv1a(DBARTS_C_API_DECLS);

constexpr std::uint64_t dbarts_apiToken() {
  std::uint64_t hash = dbarts_apiSignatureToken;
  hash = dbarts_fnv1a(hash, DBARTS_COLUMN_TYPE_LIST(DBARTS_ENUMERATOR_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_LEAF_MODEL_LIST(DBARTS_ENUMERATOR_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_FAMILY_LIST(DBARTS_ENUMERATOR_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_STATUS_LIST(DBARTS_STATUS_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_WEIGHTS_TYPE_LIST(DBARTS_ENUMERATOR_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_DRAW_CHANNEL_LIST(DBARTS_ENUMERATOR_TEXT));
  hash = dbarts_fnv1aValue(dbarts_fnv1a(hash, "DBARTS_DRAW_ALL="),
                           DBARTS_DRAW_ALL);
  hash =
    dbarts_fnv1a(hash, DBARTS_DRAW_CALLBACK_TYPE(DBARTS_FUNCTION_TYPE_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_SWEEP_HOOK_TYPE(DBARTS_FUNCTION_TYPE_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_CHAIN_VIEW_OPS(DBARTS_FUNCTION_TYPE_TEXT));
  hash = dbarts_fnv1a(hash, DBARTS_FIT_CALLBACK_TYPE(DBARTS_FUNCTION_TYPE_TEXT));
  return dbarts_foldLayout(hash);
}
} // namespace
static_assert(dbarts_apiSignatureToken == 0x4b0ce5fe3cbddf9bULL,
              "dbarts.h C API signatures moved (the entry-point list, not the "
              "layout fold); re-bake this literal here and DBARTS_C_API_HASH "
              "with it");
static_assert(dbarts_apiToken() == DBARTS_C_API_HASH,
              "dbarts.h C ABI changed - a signature, a struct's layout, or an "
              "ABI enumerator; re-bake DBARTS_C_API_HASH in "
              "inst/include/dbarts/dbarts.h (and bump DBARTS_C_API_MAJOR or "
              "DBARTS_C_API_MINOR as the change warrants)");

namespace {

// ---------------------------------------------------------------------------
// The guard. Every exported entry is generated from DBARTS_C_API_LIST as a call
// of its body, below, through Guarded, so none can be added without it.
// ---------------------------------------------------------------------------

/// What an entry is called on and what the guard owes it.
enum class EntryKind {
  value,   ///< returns its value and cannot fail
  setup,   ///< returns a status and takes no sampler
  sampler, ///< takes a sampler, and refuses during that sampler's own run
  run,     ///< as sampler, and the warnings a finished run left due follow it
  facts    ///< takes a sampler, and answers during that sampler's own run too
};

/// An entry's kind and name, by its body. The primary has no definition, so an
/// entry added to the list without a line in the table below fails the build.
template <auto Body>
struct EntryTraits;

/// Settles this thread's record for a caller once an exception out of entry
/// \p name was caught in it, and returns the status it holds. A message that
/// says the call was wrong names the entry, by its own words or by a prefix
/// here; one that tells how the work ended is a user's to read and names none;
/// and an allocation failure in the C++ library's words is left to the status's
/// own.
dbarts_status settleFailure(const char* name) {
  CapturedError& failure = lastFailure();
  if (failure.libraryWords) failure.message[0] = '\0';
  const size_t nameLength = std::strlen(name);
  const bool isTheCallers = failure.status == DBARTS_INVALID_ARGUMENT ||
                            failure.status == DBARTS_UNSUPPORTED;
  if (isTheCallers && std::strncmp(failure.message, name, nameLength) != 0) {
    const size_t prefixLength = nameLength + 2;
    const size_t kept = sizeof failure.message - prefixLength - 1;
    std::memmove(failure.message + prefixLength, failure.message, kept);
    failure.message[sizeof failure.message - 1] = '\0';
    std::memcpy(failure.message, name, nameLength);
    std::memcpy(failure.message + nameLength, ": ", 2);
  }
  return failure.status;
}

/// The exported form of an entry whose body is \p Body: the same signature, no
/// C++ exception leaving it. A failure is written to the thread's record and
/// its status returned. A caught jump is resumed, and a run's warnings given,
/// only once the try block has closed, since either may leave this frame by a
/// longjmp, which must find nothing in it to destroy.
template <auto Body, typename Signature = decltype(Body)>
struct Guarded;

template <auto Body, typename Result, typename... Args>
struct Guarded<Body, Result (*)(Args...)> {
  static Result call(Args... args) {
    constexpr EntryKind kind = EntryTraits<Body>::kind;
    constexpr const char* name = EntryTraits<Body>::name;
    if constexpr (kind == EntryKind::value) {
      return Body(args...);
    } else {
      static_assert(std::is_same_v<Result, dbarts_status>,
                    "an entry that can fail returns a status");
      const dbarts_sampler* sampler = nullptr;
      if constexpr (kind != EntryKind::setup)
        sampler = std::get<0>(std::tie(args...));
      dbarts_status status = DBARTS_OK;
      void* jump = nullptr;
      try {
        const bool completed =
          bartcore_bridge::captureExceptions(lastFailure(), [&]() {
            if (kind != EntryKind::facts && sampler != nullptr &&
                sampler->isRunning())
              refuse(DBARTS_INVALID_ARGUMENT,
                     "%s: called during this sampler's run; a sweep hook "
                     "changes its chain through the chain view", name);
            status = Body(args...);
          });
        if (!completed) status = settleFailure(name);
      } catch (const bartcore_host::PendingJump& pending) {
        jump = pending.token;
      }
      if (jump != nullptr) bartcore_host::resumeJump(jump);
      if constexpr (kind == EntryKind::run)
        if (status >= 0)
          bartcore_host::warnAfterRun(*std::get<0>(std::tie(args...)));
      return status;
    }
  }
};

/// Records a run the poll stopped, and returns its status.
dbarts_status interrupted() {
  const char* const pollError = bartcore_host::pollError();
  CapturedError& failure = lastFailure();
  failure = CapturedError();
  failure.status = DBARTS_INTERRUPTED;
  failure.pollError = pollError != nullptr;
  std::snprintf(failure.message, sizeof failure.message, "%s",
                pollError != nullptr ? pollError : "the run was interrupted");
  return failure.status;
}

/// A swap's status. A kept scale is a value and nothing else here: no warning,
/// and the R setters' once is not spent.
dbarts_status swapStatus(bartcore::ResponseUpdateResult result) {
  return result == bartcore::ResponseUpdateResult::scaleKept
           ? DBARTS_SCALE_KEPT
           : DBARTS_OK;
}

/// Refuses \p sampler where nothing a caller passes could make its response or
/// offset change, naming what the sampler cannot take.
void refuseFixedConduit(const dbarts_sampler* sampler, const char* caller,
                        const char* what) {
  if (responseConduitIsFixed(samplerOf(sampler).shape()))
    refuse(DBARTS_UNSUPPORTED,
           "%s: this sampler's %s cannot be changed after it is created",
           caller, what);
}

/// The size of an element of the facts at its first release.
constexpr size_t firstForestInfoSize =
  offsetof(dbarts_forest_info, numTrees) + sizeof(dbarts_forest_info::numTrees);

} // namespace

CapturedError& bartcore_bridge::lastFailure() {
  static thread_local CapturedError failure;
  return failure;
}

// ---------------------------------------------------------------------------
// The entries' bodies, declared from the list so that none is missing one.
// ---------------------------------------------------------------------------
namespace entries {

#define DBARTS_DECLARE_BODY(ret, name, params, args) static ret name params;
DBARTS_C_API_LIST(DBARTS_DECLARE_BODY)
#undef DBARTS_DECLARE_BODY

int dbarts_apiMajorVersion(void) { return DBARTS_C_API_MAJOR; }
int dbarts_apiMinorVersion(void) { return DBARTS_C_API_MINOR; }
uint64_t dbarts_apiHash(void) { return DBARTS_C_API_HASH; }

const char* dbarts_lastErrorMessage(void) { return lastFailure().message; }

const char* dbarts_statusString(int status) {
  switch (status) {
#define DBARTS_STATUS_WORDS(name, value, words) case value: return words;
    DBARTS_STATUS_LIST(DBARTS_STATUS_WORDS)
#undef DBARTS_STATUS_WORDS
  }
  return "unknown status";
}

dbarts_status dbarts_sampler_spec_init(dbarts_sampler_spec* spec,
                                       size_t structSize) {
  const dbarts_sampler_spec initial = DBARTS_SAMPLER_SPEC_INIT;
  bartcore_bridge::initializeSizedStruct(
    spec, structSize, bartcore_bridge::specStruct, &initial, "spec",
    "dbarts_sampler_spec_init");
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_create(const dbarts_sampler_spec* spec,
                                    dbarts_sampler** sampler) {
  *sampler = nullptr;
  std::unique_ptr<dbarts_sampler_t> built = bartcore_bridge::buildSampler(
    spec, bartcore_bridge::SpecExtension{}, "dbarts_sampler_create");
  built->ownedByCaller = true;
  *sampler = built.release();
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_destroy(dbarts_sampler* sampler) {
  if (sampler == nullptr) return DBARTS_OK;
  // An R object frees its holder from its own finalizer, so only the engine
  // goes here: the holder stays addressable and reads as dead
  // (bartcore_isValidPointer), which is the state the R object's own methods
  // re-create from a stored state or refuse in, and a second destroy finds
  // nothing left to release.
  if (sampler->ownedByCaller) delete sampler;
  else sampler->sampler.reset();
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_run(dbarts_sampler* sampler, size_t numBurnIn,
                                 size_t numSamples, dbarts_results* results) {
  // the buffers asked for: null where the caller's struct is too short to hold
  // the field, and one past this library's last field is left as it is
  dbarts_results asked = {};
  if (results != nullptr)
    bartcore_bridge::readKnownFields(&asked, bartcore_bridge::resultsStruct,
                                     results, "results", "dbarts_sampler_run");

  bartcore::SamplerBase& engine(samplerOf(sampler));
  const bartcore::SamplerShape shape = engine.shape();
  bartcore::Results engineResults;
  // the two widths dbarts_sampler_info states: F fitted values per observation
  // (K on multinomial, 1 elsewhere) for train and test, and V split-count sets
  // per draw for varcount, exactly as the R run sets them, so a caller sizing
  // by them gets R's layout
  engineResults.numReportedLocations = shape.numReportedLocations;
  engineResults.numVariableCountForests = shape.numVariableCountForests;

  if (numSamples > 0) {
    engineResults.sigma = asked.sigma;
    engineResults.trainingFits = asked.train;
    engineResults.testFits = asked.test;
    engineResults.variableCounts = asked.varcount;
    // the header leaves k untouched where no forest draws it under the model as
    // it now stands; the engine writes k wherever the pointer is non-null
    engineResults.k = shape.kIsSampled ? asked.k : nullptr;
    engineResults.splitProbabilities = asked.varprobs;
    engineResults.logLikelihood = asked.logLikelihood;
    engineResults.shape = asked.shape;
    engineResults.residualDf = asked.residualDf;
  }

  // The engine samples only from each chain's own generator, never from R's
  // stream, so no bracket around that stream is needed here. Both registered
  // callbacks are readied on this thread, whose guard resumes a jump out of
  // either; each is an empty hook when nothing is registered.
  const bartcore::SweepHook onSweep = sampler->sweepHook.prepareRun(
    shape.numChains, shape.numObservations, sigmaIsPinned(engine));
  const bartcore::DrawHook onDraw =
    sampler->drawHook.prepareRun(shape.numChains, true);
  bartcore::CallbackStop stop;
  const bool canceled =
    sampler->run(numBurnIn, numSamples, engineResults,
                 bartcore_host::userInterrupted, onSweep, onDraw, &stop);
  switch (stop.kind) {
  case bartcore::CallbackStop::Kind::failure:
    bartcore_bridge::refuseCallbackFailure(*sampler, stop);
  case bartcore::CallbackStop::Kind::stop:
    return DBARTS_STOPPED;
  case bartcore::CallbackStop::Kind::none:
    break;
  }
  return canceled ? interrupted() : DBARTS_OK;
}

/// The setter copies the registration into the sampler and nothing else: no
/// call is made through fn here, and the sampler neither reads nor frees the
/// context. A null fn clears, dropping the context with it.
dbarts_status dbarts_sampler_setDrawCallback(dbarts_sampler* sampler,
                                             dbarts_draw_callback fn,
                                             void* context,
                                             unsigned int channels) {
  sampler->drawHook.set(fn, context, channels);
  return DBARTS_OK;
}

/// The capability answer comes first, so a sampler that could never take a
/// chain's offset is left with nothing registered or cleared. A clear puts
/// each chain back on the sampler-wide offset before the buffers it may
/// borrow go.
dbarts_status dbarts_sampler_setSweepHook(dbarts_sampler* sampler,
                                          dbarts_sweep_hook fn,
                                          void* context) {
  refuseFixedConduit(sampler, "dbarts_sampler_setSweepHook", "offset");
  bartcore::SamplerBase& engine(samplerOf(sampler));
  const bartcore::SamplerShape shape = engine.shape();
  if (fn == NULL) engine.restoreSharedOffset();
  sampler->sweepHook.set(fn, context, shape.numChains, shape.numObservations);
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_sampleTreesFromPrior(dbarts_sampler* sampler) {
  // draws from the chain RNG only, not R's stream (see dbarts_sampler_run)
  samplerOf(sampler).sampleTreesFromPrior();
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_setResponse(dbarts_sampler* sampler,
                                         const double* y, int updateScale) {
  refuseFixedConduit(sampler, "dbarts_sampler_setResponse", "response");
  // the shared conduit guard, not the whole-data refusal: a two-forest
  // sampler's response swap is opt-in and scale-pinned rather than refused -
  // the same rule bartcore_setResponse applies
  refuseMultiForestResponseMutation(samplerOf(sampler),
                                    "dbarts_sampler_setResponse",
                                    ResponseConduit::response, updateScale);
  refuseSavedGPDrawReanchor(samplerOf(sampler), "dbarts_sampler_setResponse",
                            updateScale);
  refuseChainOffsetRederivation(samplerOf(sampler),
                                "dbarts_sampler_setResponse", updateScale);
  bartcore_bridge::refuseBinomialResponseSwap(samplerOf(sampler),
                                              "dbarts_sampler_setResponse");
  const bartcore::SamplerShape shape = samplerOf(sampler).shape();
  const double* owned;
  if (shape.facts().support == bartcore::ResponseSupport::categoryIndex) {
    // an ordinal sampler holds its categories from 1, as R codes them; this
    // door counts them from 0, as every category code here does. The range
    // its caller sees is checked in place, then the owned response, already
    // sized for the swap, takes the codes shifted. Finiteness and support are
    // all refuseSwappedResponse asks of an ordinal response.
    bartcore_bridge::refuseBadLevelIndices(
      y, shape.numOrdinalThresholds + 1, shape.numObservations,
      "dbarts_sampler_setResponse",
      ", the coding fixed when the sampler was created; make a new sampler to "
      "change the category set");
    owned = adoptVector(sampler->ownedResponse, y, shape.numObservations);
    for (double& code : sampler->ownedResponse) code += 1.0;
  } else {
    // the one place minimal validation is not enough: an out-of-support y is a
    // silently garbage latent draw for probit/ordinal and, for nbinom, an
    // uncatchable crash inside the count histogram (see
    // validateResponseSupport) or, past the weighted count cap, a sweep that
    // never ends
    refuseSwappedResponse(samplerOf(sampler), y, "dbarts_sampler_setResponse");
    owned = adoptVector(sampler->ownedResponse, y, shape.numObservations);
  }
  sampler->flatSets.response = true;
  return swapStatus(samplerOf(sampler).setResponse(owned, updateScale != 0));
}

dbarts_status dbarts_sampler_setOffset(dbarts_sampler* sampler,
                                       const double* offset, int updateScale) {
  // the offset is the response-side swap under a different pointer, so it
  // carries the same conditions; see dbarts_sampler_setResponse
  refuseFixedConduit(sampler, "dbarts_sampler_setOffset", "offset");
  refuseMultiForestResponseMutation(samplerOf(sampler),
                                    "dbarts_sampler_setOffset",
                                    ResponseConduit::offset, updateScale);
  refuseSavedGPDrawReanchor(samplerOf(sampler), "dbarts_sampler_setOffset",
                            updateScale);
  refuseNonFinite(offset, samplerOf(sampler).shape().numObservations,
                  "dbarts_sampler_setOffset", "offset");
  sampler->flatSets.offset = true;
  return swapStatus(samplerOf(sampler).setOffset(
    adoptVector(sampler->ownedOffset, offset,
                samplerOf(sampler).shape().numObservations),
    updateScale != 0));
}

dbarts_status dbarts_sampler_setTestOffset(dbarts_sampler* sampler,
                                           const double* testOffset) {
  bartcore::SamplerBase& engine(samplerOf(sampler));
  // $setTestOffset's two refusals of several forests, amplitudes with no
  // combined fit off the training rows and the softmax, are one here
  if (isMultiForest(engine))
    refuse(DBARTS_UNSUPPORTED,
           "dbarts_sampler_setTestOffset: a sampler of several forests takes "
           "no test offset of one value per row");
  const size_t numTestObservations = engine.shape().numTestObservations;
  if (testOffset != nullptr && numTestObservations == 0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "dbarts_sampler_setTestOffset: the sampler has no test rows");
  refuseNaN(testOffset, numTestObservations, "dbarts_sampler_setTestOffset",
            "testOffset");
  engine.setTestOffset(
    adoptVector(sampler->ownedTestOffset, testOffset, numTestObservations));
  sampler->flatSets.testOffset = true;
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_setSigma(dbarts_sampler* sampler, double sigma) {
  // reachable here: a handle can name any sampler R builds, the pinned
  // families (probit, logistic, ordinal, nbinom, multinomial) and the
  // heteroscedastic gaussian dbartsSpec(variance = ) builds included
  bartcore::ResidualScaleControl* control =
    samplerOf(sampler).capabilities().residualScale;
  if (control == nullptr)
    refuse(DBARTS_UNSUPPORTED,
           "dbarts_sampler_setSigma: this sampler has no single sigma to set");
  // a non-finite or non-positive sd poisons every later draw, as a
  // non-finite response does
  if (!std::isfinite(sigma) || sigma <= 0.0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "dbarts_sampler_setSigma: sigma must be finite and positive");
  control->setSigma(sigma);
  sampler->flatSets.sigma = sigma;
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_getSigmas(const dbarts_sampler* sampler,
                                       double* out) {
  const bartcore::SamplerBase& engine(samplerOf(sampler));
  if (engine.capabilities().varianceForest != nullptr)
    refuse(DBARTS_UNSUPPORTED,
           "dbarts_sampler_getSigmas: this sampler's variance forest gives each "
           "row a residual standard deviation of its own");
  const size_t numChains = engine.shape().numChains;
  for (size_t c = 0; c < numChains; ++c) out[c] = engine.sigma(c);
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_getLatents(const dbarts_sampler* sampler,
                                        double* out) {
  const bartcore::SamplerBase& engine(samplerOf(sampler));
  bartcore::SamplerShape shape = engine.shape();
  if (shape.facts().latent == bartcore::Augmentation::none)
    refuse(DBARTS_UNSUPPORTED,
           "dbarts_sampler_getLatents: this sampler's family has no latent "
           "values");

  size_t numObservations = shape.numObservations;
  for (size_t c = 0; c < shape.numChains; ++c)
    std::memcpy(out + c * numObservations, engine.latents(c),
                numObservations * sizeof(double));
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_predict(dbarts_sampler* sampler,
                                     const dbarts_predictor_source* xTest,
                                     const double* offsetTest,
                                     size_t numThreads, double* out) {
  bartcore::SamplerBase& engine(samplerOf(sampler));
  // predictColumns opens forests_[0] alone, so a caller would receive the
  // first forest's fit labeled as the whole
  if (testFitsAreUndefined(engine))
    refuse(DBARTS_UNSUPPORTED,
           "dbarts_sampler_predict: this sampler's forests have no combined "
           "fit for new rows");
  const bartcore_bridge::PredictorDescription described =
    bartcore_bridge::describeSource(xTest, "dbarts_sampler_predict");
  // A multi-location (multinomial) surface reads its offset as numRows x F,
  // before the softmax, under R's two refusals; any other adds one value a row.
  size_t numLocations = engine.shape().numReportedLocations;
  if (numLocations == 1) {
    refuseNaN(offsetTest, described.numRows, "dbarts_sampler_predict",
              "offsetTest");
  } else if (offsetTest == NULL) {
    if (!sampler->ownedCategoryOffset.empty() ||
        !sampler->ownedCategoryTestOffset.empty())
      refuse(DBARTS_INVALID_ARGUMENT, "dbarts_sampler_predict: %s",
             bartcore_bridge::categoryOffsetRequiredMessage);
  } else {
    size_t numOffsets = described.numRows * numLocations;
    for (size_t i = 0; i < numOffsets; ++i)
      if (!std::isfinite(offsetTest[i]))
        refuse(DBARTS_INVALID_ARGUMENT, "dbarts_sampler_predict: offset %s",
               bartcore_bridge::categoryOffsetNotFiniteMessage);
  }
  // The replay builds the CSC rank bitmaps a sparse view reads through and
  // fans across threads, so a worker failure arrives as a C++ exception whose
  // unwind frees both before the entry's guard reports it.
  refuseEmptyTreeStore(engine, "dbarts_sampler_predict");
  bartcore::SamplerShape shape = engine.shape();
  std::vector<bartcore::xint_t> referenceCodes;
  bartcore::PredictorSource source = bartcore_bridge::translateSource(
    described, engine.data().types.data(), engine.data().numPredictors,
    "dbarts_sampler_predict", referenceCodes);
  // a read-only replay builds no store, so the leaf-covariate rule is
  // checked on the view itself rather than answered by a store build
  validateTestSource(engine, source, "dbarts_sampler_predict");
  size_t numTestObservations = source.numRows;

  // F > 1: the offset is the per-category matrix the replay adds to each
  // category's raw fits; F = 1: a vector added to the fits after
  engine.predict(source, numTestObservations,
                 numLocations > 1 ? offsetTest : NULL, numThreads, out);

  if (offsetTest != NULL && numLocations == 1) {
    size_t capacity = shape.savedTreeCapacity;
    size_t numSamples = capacity > 0 ? shape.numSavedDraws : 1;
    for (size_t slab = 0; slab < numSamples * shape.numChains; ++slab)
      misc_addVectorsInPlace(offsetTest, numTestObservations,
                             out + slab * numTestObservations);
  }
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_setTreeStorage(dbarts_sampler* sampler,
                                            int keepTrees,
                                            size_t numSamplesToStore) {
  if (keepTrees != 0 && numSamplesToStore == 0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "dbarts_sampler_setTreeStorage: keepTrees needs a "
           "numSamplesToStore of at least 1");
  // the store resize allocates; a capacity too large to hold leaves here by an
  // exception, with the store and its draws as they were
  samplerOf(sampler).setTreeStorage(keepTrees != 0, numSamplesToStore);
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_printTrees(dbarts_sampler* sampler, size_t forest,
                                        const size_t* chainIndices,
                                        size_t numChainIndices,
                                        const size_t* sampleIndices,
                                        size_t numSampleIndices,
                                        const size_t* treeIndices,
                                        size_t numTreeIndices,
                                        int useLiveTrees) {
  bartcore::SamplerBase& engine(samplerOf(sampler));
  bartcore::SamplerShape shape = engine.shape();
  // the engine's printers index forests_[forest] unchecked, by design (fast
  // over safe), so this is the only thing between a caller's index and a read
  // past the last forest
  if (forest >= shape.numForests)
    refuse(DBARTS_INVALID_ARGUMENT,
           "dbarts_sampler_printTrees: forest index %lu is out of range; the "
           "sampler has %lu", static_cast<unsigned long>(forest),
           static_cast<unsigned long>(shape.numForests));
  // mirrors bartcore_bridge::getTrees: printing live trees needs no saved
  // store, so the empty-store refusal and the saved-draw range check below
  // apply only when the saved store actually serves this call
  bool useSaved = shape.savedTreeCapacity > 0 && useLiveTrees == 0;
  if (useSaved) refuseEmptyTreeStore(engine, "dbarts_sampler_printTrees");
  for (size_t i = 0; i < numChainIndices; ++i) {
    if (chainIndices[i] >= shape.numChains)
      refuse(DBARTS_INVALID_ARGUMENT,
             "dbarts_sampler_printTrees: chain index %lu is out of range; the "
             "sampler has %lu", static_cast<unsigned long>(chainIndices[i]),
             static_cast<unsigned long>(shape.numChains));
  }
  // sample numbers address RECORDED DRAWS, oldest first, as getTrees does
  if (useSaved) {
    for (size_t i = 0; i < numSampleIndices; ++i) {
      if (sampleIndices[i] >= shape.numSavedDraws)
        refuse(DBARTS_INVALID_ARGUMENT,
               "dbarts_sampler_printTrees: sample index %lu is out of range; "
               "the sampler holds %lu saved draws",
               static_cast<unsigned long>(sampleIndices[i]),
               static_cast<unsigned long>(shape.numSavedDraws));
    }
  }
  // against the NAMED forest's own count, which a multi-forest sampler states
  // per forest (shape.numTrees is forest 0's)
  for (size_t i = 0; i < numTreeIndices; ++i) {
    if (treeIndices[i] >= engine.numTreesInForest(forest))
      refuse(DBARTS_INVALID_ARGUMENT,
             "dbarts_sampler_printTrees: tree index %lu is out of range; the "
             "forest has %lu", static_cast<unsigned long>(treeIndices[i]),
             static_cast<unsigned long>(engine.numTreesInForest(forest)));
  }
  engine.printTrees(chainIndices, numChainIndices, sampleIndices,
                    numSampleIndices, treeIndices, numTreeIndices, forest,
                    useLiveTrees != 0);
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_setNumThreads(dbarts_sampler* sampler,
                                           size_t numThreads) {
  samplerOf(sampler).setNumThreads(numThreads);
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_setVerbose(dbarts_sampler* sampler, int verbose,
                                        size_t printEvery) {
  // the print condition is a modulo by printEvery, so 0 is a division by zero
  // rather than "never print"; refuse it here as the R bridge does, since a
  // flat-C caller has no R layer ahead of it
  if (printEvery == 0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "dbarts_sampler_setVerbose: printEvery must be at least 1");
  samplerOf(sampler).setVerbose(verbose != 0, printEvery);
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_info_init(dbarts_sampler_info* info,
                                       size_t structSize) {
  // all zeros, the stride included: the size this library compiled the element
  // at is not the caller's
  const dbarts_sampler_info initial{};
  bartcore_bridge::initializeSizedStruct(
    info, structSize, bartcore_bridge::infoStruct, &initial, "info",
    "dbarts_sampler_info_init");
  return DBARTS_OK;
}

dbarts_status dbarts_sampler_getInfo(const dbarts_sampler* sampler,
                                     dbarts_sampler_info* info) {
  bartcore_bridge::readStructSize(bartcore_bridge::infoStruct, info, "info",
                                  "dbarts_sampler_getInfo");
  const bool writesForests = info->forests != nullptr && info->forestsLength > 0;
  if (writesForests && info->forestStride == 0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "dbarts_sampler_getInfo: info.forestStride is 0 - set it to "
           "sizeof(dbarts_forest_info)");
  if (writesForests && info->forestStride < firstForestInfoSize)
    refuse(DBARTS_INVALID_ARGUMENT,
           "dbarts_sampler_getInfo: info.forestStride %lu is smaller than any "
           "dbarts_forest_info",
           static_cast<unsigned long>(info->forestStride));

  bartcore_bridge::SamplerFacts live;
  const bool isRunning = sampler->isRunning();
  if (!isRunning) live.read(samplerOf(sampler));
  const bartcore_bridge::SamplerFacts& facts =
    isRunning ? sampler->runFacts : live;
#define DBARTS_LEAVE_FIELD(field)
#define DBARTS_WRITE_FIELD(field) \
  if (DBARTS_HAS_FIELD(dbarts_sampler_info, info, field)) \
    info->field = facts.info.field;
  DBARTS_SAMPLER_INFO_FIELDS(DBARTS_LEAVE_FIELD, DBARTS_WRITE_FIELD,
                             DBARTS_WRITE_FIELD)
#undef DBARTS_WRITE_FIELD
#undef DBARTS_LEAVE_FIELD
  if (!writesForests) return DBARTS_OK;

  // by bytes: a stride need not align an element, and what lies past the fields
  // this library knows is the caller's
  unsigned char* const elements =
    reinterpret_cast<unsigned char*>(info->forests);
  const size_t numElements = std::min(info->forestsLength, facts.forests.size());
  for (size_t f = 0; f < numElements; ++f) {
    const dbarts_forest_info& forest = facts.forests[f];
    unsigned char* const element = elements + f * info->forestStride;
#define DBARTS_WRITE_FIELD(field) \
    if (offsetof(dbarts_forest_info, field) + sizeof forest.field <= \
        info->forestStride) \
      std::memcpy(element + offsetof(dbarts_forest_info, field), \
                  &forest.field, sizeof forest.field);
    DBARTS_FOREST_INFO_FIELDS(DBARTS_WRITE_FIELD)
#undef DBARTS_WRITE_FIELD
  }
  return DBARTS_OK;
}

} // namespace entries

namespace {

#define DBARTS_ENTRY_KIND(entry, entryKind) \
  template <> \
  struct EntryTraits<&entries::entry> { \
    static constexpr EntryKind kind = EntryKind::entryKind; \
    static constexpr const char* name = #entry; \
  };
DBARTS_ENTRY_KIND(dbarts_apiMajorVersion, value)
DBARTS_ENTRY_KIND(dbarts_apiMinorVersion, value)
DBARTS_ENTRY_KIND(dbarts_apiHash, value)
DBARTS_ENTRY_KIND(dbarts_lastErrorMessage, value)
DBARTS_ENTRY_KIND(dbarts_statusString, value)
DBARTS_ENTRY_KIND(dbarts_sampler_spec_init, setup)
DBARTS_ENTRY_KIND(dbarts_sampler_create, setup)
DBARTS_ENTRY_KIND(dbarts_sampler_destroy, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_run, run)
DBARTS_ENTRY_KIND(dbarts_sampler_sampleTreesFromPrior, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setDrawCallback, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setSweepHook, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setResponse, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setOffset, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setTestOffset, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setSigma, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_getSigmas, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_getLatents, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_predict, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setTreeStorage, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_printTrees, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setNumThreads, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_setVerbose, sampler)
DBARTS_ENTRY_KIND(dbarts_sampler_info_init, setup)
DBARTS_ENTRY_KIND(dbarts_sampler_getInfo, facts)
#undef DBARTS_ENTRY_KIND

} // namespace

extern "C" {

// Provider-side binding: each readable prototype in dbarts.h must have exactly
// the type the single-source DBARTS_C_API_LIST ascribes to it, so a prototype
// that is missing or has drifted from the list fails dbarts's own compile.
// Before the definitions, which would supply a missing one, and inside
// extern "C" so the list-formed pointer type has the prototype's linkage.
#define DBARTS_BIND_ASSERT(ret, name, params, args) \
  static_assert(std::is_same<decltype(&name), ret (*) params>::value, \
                #name " signature drifted from DBARTS_C_API_LIST");
DBARTS_C_API_LIST(DBARTS_BIND_ASSERT)
#undef DBARTS_BIND_ASSERT

#define DBARTS_DEFINE_ENTRY(ret, name, params, args) \
  ret name params { return Guarded<&entries::name>::call args; }
DBARTS_C_API_LIST(DBARTS_DEFINE_ENTRY)
#undef DBARTS_DEFINE_ENTRY

} // extern "C"
